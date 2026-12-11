"""FEniCSx nonlinear statics (runs INSIDE WSL, imported by fenicsx_wsl.py).

* nlgeom, elastic: Saint Venant-Kirchhoff, total Lagrangian, Newton per load increment.
* plastic, small strain: J2 (von Mises) with linear isotropic hardening; radial return at the
  quadrature points with the consistent tangent (Simo & Hughes 1998, box 3.2), Newton per increment.
Loads (force tractions, gravity) are ramped linearly over `increments` steps.
"""
import numpy as np


def solve_nonlinear(st, msh, tags, dsum, area, bcs, bdofs, V, out, X, to_nodes):
    import ufl
    import basix.ufl
    from dolfinx import fem
    from dolfinx.fem.petsc import assemble_matrix, assemble_vector, apply_lifting, set_bc
    from petsc4py import PETSc

    E = st["material"]["E"] * 1000.0
    nu = st["material"]["nu"]
    rho = st["material"]["density"] * 1e-12
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    K = lam + 2 * mu / 3
    n_inc = max(int(st.get("increments", 20)), 1)
    lf = fem.Constant(msh, 0.0)                     # load factor
    v = ufl.TestFunction(V)
    du = ufl.TrialFunction(V)
    u = fem.Function(V)
    qdeg = 2
    dx = ufl.dx(metadata={"quadrature_degree": qdeg})
    fext = ufl.inner(fem.Constant(msh, np.zeros(3)), v) * dx
    for ld in st["loads"]:
        if ld["kind"] == "gravity":
            g = np.asarray(ld["direction"], float)
            g = g / np.linalg.norm(g) * ld["value"] * 1000.0
            fext = fext + rho * ufl.inner(fem.Constant(msh, g), v) * dx
        elif ld["kind"] == "force":
            d = np.asarray(ld["direction"], float)
            tr = d / np.linalg.norm(d) * ld["value"] / area(ld["faces"])
            fext = fext + ufl.inner(fem.Constant(msh, tr), v) * dsum(ld["faces"])
    I = ufl.Identity(3)

    def eps(w):
        return ufl.sym(ufl.grad(w))

    hyper = st.get("_hyper")
    cauchy = None
    plastic = bool(st.get("plastic")) and not st.get("nlgeom") and not hyper
    if hyper:
        # rubber-like: W = C10 (I1bar - 3) + C01 (I2bar - 3) + (J - 1)^2 / D1, total Lagrangian, exact tangent
        c10, c01, d1 = [float(x) for x in hyper]
        Fg = ufl.variable(I + ufl.grad(u))
        Cg = Fg.T * Fg
        Jd = ufl.det(Fg)
        I1 = ufl.tr(Cg)
        I2 = 0.5 * (I1 ** 2 - ufl.tr(Cg * Cg))
        psi = c10 * (Jd ** (-2.0 / 3.0) * I1 - 3) + c01 * (Jd ** (-4.0 / 3.0) * I2 - 3) + (Jd - 1) ** 2 / d1
        Pk = ufl.diff(psi, Fg)                                   # first Piola-Kirchhoff stress
        fint = ufl.inner(Pk, ufl.grad(v)) * ufl.dx(metadata={"quadrature_degree": 4})
        R = fint - lf * fext
        J = ufl.derivative(R, u, du)
        constitutive = None
        cauchy = Pk * Fg.T / Jd
    elif plastic:
        sy = float(st["_sy"])
        H = float(st["_H"])
        qe = basix.ufl.quadrature_element(msh.basix_cell(), value_shape=(3, 3), degree=qdeg)
        qe4 = basix.ufl.quadrature_element(msh.basix_cell(), value_shape=(3, 3, 3, 3), degree=qdeg)
        qs = basix.ufl.quadrature_element(msh.basix_cell(), value_shape=(), degree=qdeg)
        W, W4, Ws = fem.functionspace(msh, qe), fem.functionspace(msh, qe4), fem.functionspace(msh, qs)
        sig = fem.Function(W)
        Ct = fem.Function(W4)
        pts = basix.make_quadrature(basix.CellType.tetrahedron, qdeg)[0]
        eps_expr = fem.Expression(eps(u), pts)
        ncell = msh.topology.index_map(3).size_local
        cells = np.arange(ncell, dtype=np.int32)
        nq = len(pts)
        ep_c = np.zeros((ncell * nq, 3, 3))            # committed plastic strain
        al_c = np.zeros(ncell * nq)                    # committed equivalent plastic strain
        Id = np.eye(3)
        IxI = np.einsum("ij,kl->ijkl", Id, Id)
        Isym = 0.5 * (np.einsum("ik,jl->ijkl", Id, Id) + np.einsum("il,jk->ijkl", Id, Id))
        Idev = Isym - IxI / 3

        def constitutive(commit=False):
            e = eps_expr.eval(msh, cells).reshape(ncell * nq, 3, 3)
            ee = e - ep_c
            tr = np.trace(ee, axis1=1, axis2=2)
            s_tr = 2 * mu * (ee - tr[:, None, None] * Id / 3)
            q = np.sqrt(1.5 * np.einsum("aij,aij->a", s_tr, s_tr))
            f = q - (sy + H * al_c)
            yld = f > 0
            dg = np.where(yld, f / (3 * mu + H), 0.0)
            fac = np.where(yld, 1 - 3 * mu * dg / np.maximum(q, 1e-300), 1.0)
            s = s_tr * fac[:, None, None]
            sigma = s + K * tr[:, None, None] * Id
            nrm = np.sqrt(np.einsum("aij,aij->a", s_tr, s_tr))
            n = s_tr / np.maximum(nrm, 1e-300)[:, None, None]
            theta = fac
            thetab = np.where(yld, 1.0 / (1 + H / (3 * mu)) - (1 - theta), 0.0)
            C = (K * IxI[None] + 2 * mu * theta[:, None, None, None, None] * Idev[None]
                 - 2 * mu * thetab[:, None, None, None, None] * np.einsum("aij,akl->aijkl", n, n))
            sig.x.array[:] = sigma.ravel()
            Ct.x.array[:] = C.ravel()
            if commit:
                np_ = np.where(yld[:, None, None], 1.5 * s_tr / np.maximum(q, 1e-300)[:, None, None], 0.0)
                ep_c[:] = ep_c + dg[:, None, None] * np_
                al_c[:] = al_c + dg
            return sigma

        fint = ufl.inner(sig, eps(v)) * dx
        R = fint - lf * fext
        i, j, k, l = ufl.indices(4)
        J = ufl.inner(ufl.as_tensor(Ct[i, j, k, l] * eps(du)[k, l], (i, j)), eps(v)) * dx
    else:
        Fg = I + ufl.grad(u)
        Eg = 0.5 * (Fg.T * Fg - I)
        S = lam * ufl.tr(Eg) * I + 2 * mu * Eg
        fint = ufl.inner(Fg * S, ufl.grad(v)) * dx
        R = fint - lf * fext
        J = ufl.derivative(R, u, du)
        constitutive = None
    Rf, Jf = fem.form(R), fem.form(J)
    ksp = PETSc.KSP().create(msh.comm)
    ksp.setType("preonly")
    ksp.getPC().setType("lu")
    dU = fem.Function(V)
    fnorm = None
    for inc in range(1, n_inc + 1):
        lf.value = inc / n_inc
        for it in range(50):
            if constitutive:
                constitutive(False)
            A = assemble_matrix(Jf, bcs=bcs)
            A.assemble()
            b = assemble_vector(Rf)
            b.scale(-1.0)
            apply_lifting(b, [Jf], bcs=[bcs], x0=[u.x.petsc_vec], alpha=1.0)
            b.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
            set_bc(b, bcs, u.x.petsc_vec, 1.0)
            res = b.norm()
            if fnorm is None:
                fnorm = max(res, 1e-30)
            if it > 0 and res < 1e-9 * fnorm:
                break
            ksp.setOperators(A)
            ksp.solve(b, dU.x.petsc_vec)
            dU.x.scatter_forward()
            u.x.array[:] += dU.x.array
            if dU.x.petsc_vec.norm() < 1e-12 * max(u.x.petsc_vec.norm(), 1e-30):
                if constitutive:
                    constitutive(False)
                break
        else:
            raise SystemExit(f"Newton did not converge in increment {inc}")
        if constitutive:
            constitutive(True)
    # reactions = internal nodal forces at the constrained dofs, at full load
    if constitutive:
        constitutive(False)
    r = assemble_vector(fem.form(fint)).array
    Rsum = np.zeros(3)
    seen = set()
    for c, dofs in bdofs:
        for d in np.asarray(dofs).ravel():
            if (c, int(d)) not in seen:
                seen.add((c, int(d)))
                Rsum[c] += r[int(d)]
    out["disp"] = to_nodes(V, u.x.array, 3, X)
    out["reaction"] = Rsum
    if cauchy is not None:
        # von Mises of the Cauchy (true) stress at the cell centres -> node average
        from scipy.spatial import cKDTree
        dev = cauchy - ufl.tr(cauchy) / 3 * I
        ncell = msh.topology.index_map(3).size_local
        ex = fem.Expression(ufl.sqrt(1.5 * ufl.inner(dev, dev)), np.array([[0.25, 0.25, 0.25]]))
        vm_c = np.asarray(ex.eval(msh, np.arange(ncell, dtype=np.int32))).ravel()
        geo = msh.geometry.dofmap[:ncell]
        xg = msh.geometry.x
        acc, cnt = np.zeros(len(xg)), np.zeros(len(xg))
        for k in range(geo.shape[1]):
            np.add.at(acc, geo[:, k], vm_c)
            np.add.at(cnt, geo[:, k], 1)
        cnt[cnt == 0] = 1
        out["vm"] = (acc / cnt)[cKDTree(xg).query(X)[1]]
    if plastic:
        # cell values (mean over quadrature points) -> node average
        sg = sig.x.array.reshape(-1, nq, 3, 3).mean(1)
        s_dev = sg - np.trace(sg, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        vm_c = np.sqrt(1.5 * np.einsum("aij,aij->a", s_dev, s_dev))
        pe_c = al_c.reshape(-1, nq).mean(1)
        geo = msh.geometry.dofmap
        xg = msh.geometry.x
        from scipy.spatial import cKDTree
        d, idx = cKDTree(xg).query(X)
        acc_v = np.zeros(len(xg))
        acc_p = np.zeros(len(xg))
        cnt = np.zeros(len(xg))
        for k in range(geo.shape[1]):
            np.add.at(acc_v, geo[:, k], vm_c)
            np.add.at(acc_p, geo[:, k], pe_c)
            np.add.at(cnt, geo[:, k], 1)
        cnt[cnt == 0] = 1
        out["vm"] = (acc_v / cnt)[idx]
        out["peeq"] = (acc_p / cnt)[idx]
