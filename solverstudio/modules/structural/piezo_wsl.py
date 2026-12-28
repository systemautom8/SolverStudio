"""FEniCSx piezoelectric / pyroelectric solver (static), mixed P2 (u) x P2 (phi) - in WSL or with the Windows solver
pack's Python.
Called from fenicsx_wsl.main for study type "piezo" (same mesh / facet tags). Independent of the scikit-fem
implementation: one monolithic mixed variational form assembled by UFL / PETSc.
    int [C eps(u) + e^T grad(phi) - s0] : eps(v) dx  -  int [e : eps(u) - kappa grad(phi) + d0] . grad(q) dx  =  int t . v ds
"""
import numpy as np


def solve(st, msh, tags, dsum, area, deg, X, out, to_nodes):
    """to_nodes: fenicsx_wsl._to_nodes (V, dof values, components, X) -> values at our mesh nodes, by connectivity."""
    import basix.ufl
    import ufl
    from dolfinx import fem
    from fenicsx_la import LinearProblem, assemble_vector, PETSc
    tdim = 3
    T = st["piezo_t"]
    C = fem.Constant(msh, np.array(T["C"], float))
    E3 = fem.Constant(msh, np.array(T["e"], float))
    KP = fem.Constant(msh, np.array(T["kappa"], float))
    S0 = fem.Constant(msh, np.array(T["s0"], float))
    D0 = fem.Constant(msh, np.array(T["d0"], float))
    cell = msh.basix_cell()
    W = fem.functionspace(msh, basix.ufl.mixed_element([basix.ufl.element("Lagrange", cell, deg, shape=(3,)),
                                                         basix.ufl.element("Lagrange", cell, deg)]))
    (u, p) = ufl.TrialFunctions(W)
    (v, q) = ufl.TestFunctions(W)
    i, j, k, l = ufl.indices(4)

    def eps(w):
        return ufl.sym(ufl.grad(w))
    sig = ufl.as_tensor(C[i, j, k, l] * eps(u)[k, l] + E3[k, i, j] * ufl.grad(p)[k], (i, j))
    Dv = ufl.as_vector(E3[k, i, j] * eps(u)[i, j] - KP[k, l] * ufl.grad(p)[l], k)
    a = ufl.inner(sig, eps(v)) * ufl.dx + ufl.inner(Dv, ufl.grad(q)) * ufl.dx
    L = ufl.inner(S0, eps(v)) * ufl.dx - ufl.inner(D0, ufl.grad(q)) * ufl.dx
    n = ufl.FacetNormal(msh)
    for ld in st["loads"]:
        if ld["kind"] == "force":
            d = np.asarray(ld["direction"], float)
            tr = d / np.linalg.norm(d) * ld["value"] / area(ld["faces"])
            L = L + ufl.inner(fem.Constant(msh, tr), v) * dsum(ld["faces"])
        elif ld["kind"] == "pressure":
            L = L - ld["value"] * ufl.inner(n, v) * dsum(ld["faces"])
        elif ld["kind"] != "voltage":
            raise SystemExit(f"piezo study: load {ld['kind']} is not supported")
    V0, _ = W.sub(0).collapse()
    Q0, _ = W.sub(1).collapse()
    bcs, ubc = [], []
    for fx in st["fixtures"]:
        fac = np.concatenate([tags.find(f) for f in fx["faces"]])
        if fx["kind"] == "fixed":
            comps = (0, 1, 2)
        elif fx["kind"] == "roller":
            # review 2026-12-24: a Roller stopped this solver while scikit-fem took it - its axis from the facets'
            # own corners, sign-free as common.roller_axis (flat and normal to X, Y or Z)
            from dolfinx import mesh as dmesh
            Pf = msh.geometry.x[dmesh.entities_to_geometry(msh, tdim - 1, fac)[:, :3]]
            nv = np.cross(Pf[:, 1] - Pf[:, 0], Pf[:, 2] - Pf[:, 0])
            na = np.linalg.norm(nv, axis=1)
            each = nv / np.maximum(na, 1e-300)[:, None]
            nn = np.linalg.eigh(np.einsum("i,ij,ik->jk", na, each, each))[1][:, -1]
            ax = int(np.argmax(np.abs(nn)))
            if abs(nn[ax]) < 0.999 or float(np.abs(each @ nn).min()) < 0.999:
                raise SystemExit("Roller fixtures are supported on flat axis-aligned faces only")
            comps = (ax,)
        else:
            comps = ("xyz".index(fx["kind"][-1]),)
        for c in comps:
            Vc, _ = W.sub(0).sub(c).collapse()
            dofs = fem.locate_dofs_topological((W.sub(0).sub(c), Vc), tdim - 1, fac)
            z = fem.Function(Vc)
            bcs.append(fem.dirichletbc(z, dofs, W.sub(0).sub(c)))
            ubc.append((c, np.asarray(dofs[0])))
    groups = []
    for ld in st["loads"]:
        if ld["kind"] == "voltage":
            fac = np.concatenate([tags.find(f) for f in ld["faces"]])
            dofs = fem.locate_dofs_topological((W.sub(1), Q0), tdim - 1, fac)
            val = fem.Function(Q0)
            val.x.array[:] = ld["value"]
            bcs.append(fem.dirichletbc(val, dofs, W.sub(1)))
            groups.append(np.asarray(dofs[0]))
    wh = LinearProblem(a, L, bcs=bcs, petsc_options_prefix="pz",
                       petsc_options={"ksp_type": "preonly", "pc_type": "lu", "pc_factor_mat_solver_type": "mumps"}).solve()
    wh = wh[0] if isinstance(wh, tuple) else wh
    r = assemble_vector(fem.form(ufl.action(a, wh) - L)).array
    # the residual of the electric equation summed over the electrode = the integral of D . n_out there; the free
    # charge on the electrode is its negative (review 2026-12-24: the +V electrode of a capacitor showed -C V)
    charges = [-float(r[g].sum()) * 1e-3 for g in groups]
    R = np.zeros(3)
    seen = set()
    for c, dofs in ubc:
        for d_ in dofs:
            if (c, int(d_)) not in seen:
                seen.add((c, int(d_)))
                R[c] += r[int(d_)]
    uh = wh.sub(0).collapse()
    ph = wh.sub(1).collapse()

    # by the cell connectivity, not by the nearest dof: the two sides of a Free interface lie at one place, and both
    # showed one side's displacement and potential (found 2026-12-25, repaired 2026-12-27)
    def nodes(fn, comps):
        return to_nodes(fn.function_space, fn.x.array, comps, X)
    out.update(disp=nodes(uh, 3), temp=nodes(ph, 1), reaction=R, charges=np.array(charges))
    out["solver"] = str(out["solver"]) + " (u, phi)"
