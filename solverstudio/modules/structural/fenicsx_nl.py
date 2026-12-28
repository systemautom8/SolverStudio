"""FEniCSx nonlinear statics (imported by fenicsx_wsl.py, in WSL or with the Windows solver pack's Python).

* nlgeom, elastic: Saint Venant-Kirchhoff, total Lagrangian, Newton per load increment.
* plastic, small strain: J2 (von Mises) with linear isotropic hardening; radial return at the
  quadrature points with the consistent tangent (Simo & Hughes 1998, box 3.2), Newton per increment.
* plastic + nlgeom: finite-strain J2 (multiplicative F = Fe Fp, Hencky elastic strain, Kirchhoff stress,
  exponential-map return), total Lagrangian; stress output = Cauchy, plastic strain = logarithmic.
Loads (force tractions, gravity) are ramped linearly over `increments` steps.
The finite-strain J2 material is the class FiniteStrainJ2 below; the springback process of the Manufacturing study
(modules/manufacturing/springback_fenicsx.py) uses the same class with its own boundary conditions.
"""
import numpy as np


def _node_geo(msh, X):
    """The geometry node (row of msh.geometry.x) of every node of our mesh (row of X), by the mesh's own input
    numbering (msh.geometry.input_global_indices): two nodes at one place - the faces of a crack, the sides of a split
    interface - keep their own values; the nearest-coordinate search used before merged them (review 2026-12-24)."""
    igi = np.asarray(msh.geometry.input_global_indices, np.int64)
    g = np.full(len(X), -1, np.int64)
    g[igi] = np.arange(len(igi))
    if (g < 0).any():                                # a node on no cell (none in our meshes): the one at its place
        from scipy.spatial import cKDTree
        g[g < 0] = cKDTree(msh.geometry.x).query(np.asarray(X)[g < 0])[1]
    return g


def fupdate(F, Cpi, al, mu, K, sy, H, ftol=0.0):
    """Finite-strain J2 at a batch of points: deformation gradients F (n, 3, 3), committed inverse plastic right
    Cauchy-Green tensors Cpi (n, 3, 3) and equivalent plastic log strains al (n,) -> (P first Piola-Kirchhoff, tau
    Kirchhoff, F^-1, principal directions Q, principal elastic log strains after the return ee, plastic increment dg,
    J). Hencky elasticity tau = K tr(e) I + 2 mu dev(e), von Mises on the true stress tau / J with linear hardening
    sy + H al, exponential-map return (the small-strain radial return in principal log strains). A point flows only
    where its trial true von Mises exceeds the yield stress by more than ftol (MPa; 0 = the plain return)."""
    Fi = np.linalg.inv(F)
    be = F @ Cpi @ np.swapaxes(F, 1, 2)
    be = 0.5 * (be + np.swapaxes(be, 1, 2))
    w, Q = np.linalg.eigh(be)
    e = 0.5 * np.log(w)                               # principal trial logarithmic elastic strains
    tr = e.sum(1)
    Je = np.exp(tr)                                   # = det F (the plastic flow keeps the volume)
    dev = e - tr[:, None] / 3
    q = np.sqrt(1.5) * 2 * mu * np.sqrt((dev * dev).sum(1))      # von Mises of the trial Kirchhoff stress
    f = q / Je - (sy + H * al)
    yld = f > ftol
    dg = np.where(yld, f / (3 * mu / Je + H), 0.0)
    fac = np.where(yld, 1 - 3 * mu * dg / np.maximum(q, 1e-300), 1.0)
    tau_p = 2 * mu * dev * fac[:, None] + K * tr[:, None]
    ee = dev * fac[:, None] + tr[:, None] / 3          # principal elastic logarithmic strains after return
    tau = np.einsum("aik,ak,ajk->aij", Q, tau_p, Q)
    P = tau @ np.swapaxes(Fi, 1, 2)
    return P, tau, Fi, Q, ee, dg, Je


class FiniteStrainJ2:
    """Finite-strain J2 (multiplicative F = Fe Fp, Hencky elastic strain, Kirchhoff stress, exponential-map return) at
    the quadrature points of a DOLFINx mesh, total Lagrangian. update() evaluates F = I + grad u, returns P and fills
    the quadrature functions Pq (first Piola-Kirchhoff stress) and Aq (tangent dP/dF by forward differences of the
    same update, all nine perturbations in one vectorised call); update(commit=True) also stores the state (Cp^-1,
    alpha). forms() gives the internal virtual work and its Jacobian."""

    def __init__(self, msh, u, mu, K, sy, H, qdeg=2):
        import basix
        import basix.ufl
        import ufl
        from dolfinx import fem
        self.mu, self.K, self.sy, self.H, self.qdeg = float(mu), float(K), float(sy), float(H), int(qdeg)
        qe = basix.ufl.quadrature_element(msh.basix_cell(), value_shape=(3, 3), degree=qdeg)
        qe4 = basix.ufl.quadrature_element(msh.basix_cell(), value_shape=(3, 3, 3, 3), degree=qdeg)
        W, W4 = fem.functionspace(msh, qe), fem.functionspace(msh, qe4)
        self.Pq = fem.Function(W)
        self.Aq = fem.Function(W4)
        self.pts = basix.make_quadrature(msh.basix_cell(), qdeg)[0]
        self.F_expr = fem.Expression(ufl.Identity(3) + ufl.grad(u), self.pts)
        self.msh = msh
        self.ncell = msh.topology.index_map(3).size_local
        self.cells = np.arange(self.ncell, dtype=np.int32)
        self.nq = len(self.pts)
        self.npt = self.ncell * self.nq
        self.Cpi = np.tile(np.eye(3), (self.npt, 1, 1))     # committed inverse plastic right Cauchy-Green tensor
        self.alpha = np.zeros(self.npt)                      # committed equivalent plastic (logarithmic) strain
        self.tau = np.zeros((self.npt, 3, 3))                # Kirchhoff stress of the last update
        self.J = np.ones(self.npt)

    def update(self, commit=False, tangent_ftol=0.0):
        """tangent_ftol > 0 (MPa): the tangent treats a point whose trial stress is above the yield surface by at most
        that much as elastic - a point just ON the surface (a committed state) then unloads with the elastic slope (an
        unloading step, e.g. a springback release; the forward differences otherwise mix plastic and elastic slopes
        there). The stress itself is always the plain return."""
        F = self.F_expr.eval(self.msh, self.cells).reshape(self.npt, 3, 3)
        args = (self.mu, self.K, self.sy, self.H)
        P, tau, Fi, Q, ee, dg, Je = fupdate(F, self.Cpi, self.alpha, *args)
        P0 = P if tangent_ftol <= 0 else fupdate(F, self.Cpi, self.alpha, *args, ftol=tangent_ftol)[0]
        h = 1e-7
        Fs = np.repeat(F[None], 9, axis=0)
        for c_ in range(9):
            Fs[c_, :, c_ // 3, c_ % 3] += h
        Ps = fupdate(Fs.reshape(9 * self.npt, 3, 3), np.tile(self.Cpi, (9, 1, 1)), np.tile(self.alpha, 9), *args,
                     ftol=tangent_ftol)[0]
        A = np.moveaxis(((Ps.reshape(9, self.npt, 3, 3) - P0[None]) / h).reshape(3, 3, self.npt, 3, 3), (0, 1), (3, 4))
        self.Pq.x.array[:] = P.ravel()
        self.Aq.x.array[:] = A.ravel()
        self.tau, self.J = tau, Je
        self.n_yield = int((dg > 0).sum())                   # points flowing plastically in this update
        if commit:
            be = np.einsum("aik,ak,ajk->aij", Q, np.exp(2 * ee), Q)
            self.Cpi[:] = Fi @ be @ np.swapaxes(Fi, 1, 2)
            self.alpha[:] = self.alpha + dg
        return P

    def cauchy(self):
        """Cauchy stress (npt, 3, 3) of the last update."""
        return self.tau / self.J[:, None, None]

    def forms(self, v, du, dx):
        import ufl
        fint = ufl.inner(self.Pq, ufl.grad(v)) * dx
        i, j, k, l = ufl.indices(4)
        Jac = ufl.inner(ufl.as_tensor(self.Aq[i, j, k, l] * ufl.grad(du)[k, l], (i, j)), ufl.grad(v)) * dx
        return fint, Jac


def solve_nonlinear(st, msh, tags, dsum, area, bcs, bdofs, V, out, X, to_nodes):
    import ufl
    import basix.ufl
    from dolfinx import fem
    from fenicsx_la import assemble_matrix, assemble_vector, apply_lifting, set_bc, PETSc, xvec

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
    fplastic = bool(st.get("plastic")) and bool(st.get("nlgeom")) and not hyper     # finite-strain J2
    if fplastic:
        # Finite-strain J2: multiplicative split F = Fe Fp, Hencky (logarithmic) elastic strain
        # eps_e = 1/2 ln(be), be = Fe Fe^T, Kirchhoff stress tau = K tr(eps_e) I + 2 mu dev(eps_e); von Mises yield on
        # the true (Cauchy) stress sigma = tau / J (as CalculiX's and Abaqus' *PLASTIC tables: true stress against
        # equivalent plastic logarithmic strain) with linear isotropic hardening; return map by the exponential map
        # (Eterovic & Bathe 1990; Simo 1992; Simo & Hughes 1998 ch. 9): the small-strain radial return in principal
        # logarithmic strains, J unchanged by the isochoric return. Total Lagrangian: first Piola-Kirchhoff
        # P = tau F^-T, state Cp^-1 and alpha per quadrature point; tangent dP/dF by forward differences of the same
        # update (all nine perturbations in one vectorised call) - class FiniteStrainJ2 above.
        fmat = FiniteStrainJ2(msh, u, mu, K, float(st["_sy"]), float(st["_H"]), qdeg)
        constitutive = fmat.update
        fint, J = fmat.forms(v, du, dx)
        R = fint - lf * fext
    elif hyper:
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
    import time as _time
    t_mat = t_asm = t_lin = 0.0
    t_start = _time.time()
    for inc in range(1, n_inc + 1):
        lf.value = inc / n_inc
        for it in range(50):
            t0 = _time.time()
            if constitutive:
                constitutive(False)
            t1 = _time.time()
            t_mat += t1 - t0
            A = assemble_matrix(Jf, bcs=bcs)
            A.assemble()
            b = assemble_vector(Rf)
            b.scale(-1.0)
            apply_lifting(b, [Jf], bcs=[bcs], x0=[xvec(u)], alpha=1.0)
            b.ghostUpdate(addv=PETSc.InsertMode.ADD, mode=PETSc.ScatterMode.REVERSE)
            set_bc(b, bcs, xvec(u), 1.0)
            res = b.norm()
            t2 = _time.time()
            t_asm += t2 - t1
            if fnorm is None:
                fnorm = max(res, 1e-30)
            if it > 0 and res < 1e-9 * fnorm:
                break
            ksp.setOperators(A)
            ksp.solve(b, xvec(dU))
            dU.x.scatter_forward()
            t_lin += _time.time() - t2
            u.x.array[:] += dU.x.array
            if xvec(dU).norm() < 1e-12 * max(xvec(u).norm(), 1e-30):
                if constitutive:
                    constitutive(False)
                break
        else:
            raise SystemExit(f"Newton did not converge in increment {inc}")
        print(f"increment {inc}/{n_inc}: {it} Newton iterations, residual {res / fnorm:.2e}", flush=True)
        if constitutive:
            constitutive(True)
    print(f"Newton total {_time.time() - t_start:.1f} s (material {t_mat:.1f}, assembly {t_asm:.1f}, "
          f"linear solves {t_lin:.1f})", flush=True)
    # reactions = residual (internal minus external nodal forces) at the constrained dofs, at full load: a load that
    # sits on held nodes (a loaded face meeting a fixed one, self-weight) goes straight into the support, as in the
    # linear path K u - f (review 2026-12-24: fint alone left it out of the reaction)
    if constitutive:
        constitutive(False)
    lf.value = 1.0
    r = assemble_vector(Rf).array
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
        out["vm"] = (acc / cnt)[_node_geo(msh, X)]
    if fplastic:
        # von Mises of the Cauchy stress sigma = tau / J and the equivalent plastic logarithmic strain,
        # cell means over the quadrature points -> node average
        tau, Jd, nq, ncell = fmat.tau, fmat.J, fmat.nq, fmat.ncell
        s_dev = tau - np.trace(tau, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        vm_q = np.sqrt(1.5 * np.einsum("aij,aij->a", s_dev, s_dev)) / Jd
        vm_c = vm_q.reshape(-1, nq).mean(1)
        pe_c = fmat.alpha.reshape(-1, nq).mean(1)
        geo = msh.geometry.dofmap[:ncell]
        xg = msh.geometry.x
        idx = _node_geo(msh, X)
        acc_v, acc_p, cnt = np.zeros(len(xg)), np.zeros(len(xg)), np.zeros(len(xg))
        for k in range(geo.shape[1]):
            np.add.at(acc_v, geo[:, k], vm_c)
            np.add.at(acc_p, geo[:, k], pe_c)
            np.add.at(cnt, geo[:, k], 1)
        cnt[cnt == 0] = 1
        out["vm"] = (acc_v / cnt)[idx]
        out["peeq"] = (acc_p / cnt)[idx]
    if plastic:
        # cell values (mean over quadrature points) -> node average
        sg = sig.x.array.reshape(-1, nq, 3, 3).mean(1)
        s_dev = sg - np.trace(sg, axis1=1, axis2=2)[:, None, None] * np.eye(3) / 3
        vm_c = np.sqrt(1.5 * np.einsum("aij,aij->a", s_dev, s_dev))
        pe_c = al_c.reshape(-1, nq).mean(1)
        geo = msh.geometry.dofmap
        xg = msh.geometry.x
        idx = _node_geo(msh, X)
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
