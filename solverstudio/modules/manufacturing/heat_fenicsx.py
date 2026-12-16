"""FEniCSx (DOLFINx) transient heat solver of the Manufacturing study - written independently of heat_skfem.py.

    python heat_fenicsx.py job.json        (the Python of the Windows solver pack, DOLFINx 0.11 without PETSc)

Same physics, own discretisation choices and code: the residual and its Jacobian come from UFL (automatic
differentiation), capacity and latent heat lumped by a vertex quadrature rule, liquid fraction the smooth step
x^2 (3 - 2 x) from the solidus to the liquidus, backward Euler, Newton's method with a backtracking line search and
step halving (down to 1/64). Differences from the scikit-fem solver, on purpose:
  * the moving source is the Goldak density written as a UFL expression of the spatial coordinate (its centre and
    frame as Constants updated every step), integrated against the test functions with a degree-4 rule - the exact
    Galerkin load up to quadrature (until 2026-12-14 a P1 interpolant of the density: with the Goldak sigma = a / sqrt 6
    only two elements wide that lost up to 6 % of the peak temperature against scikit-fem at the W3 bench mesh); the
    mean over three instants of the step, scaled so that its integral over the active part is exactly Q;
  * the interface heat transfer coefficient is lumped at the interface nodes (nodal areas of side a by the vertex
    rule, h a_i (T_a - T_b) at each node pair) instead of the consistent facet mass;
  * element activation enters the forms as a cell indicator (DG0) multiplying conductivity, capacity and latent heat;
  * the linear algebra is SciPy's on the matrices DOLFINx assembles (MatrixCSR.to_scipy).
Nodes are mapped to dofs through the cell dof lists (never by position: the two sides of a split interface share
positions).
"""
import json
import os
import sys
import time

import numpy as np


def spd_solve(A, rhs):
    """A x = rhs, A symmetric positive definite and dominated by the heat capacity (a time step): conjugate gradients
    with the diagonal as the preconditioner, to 1e-11 of the right-hand side - checked on the true residual; a direct
    factorisation when that is not reached. Weld plate, 26,482 nodes, 384 Newton iterations: the same temperatures as
    with the factorisation within 5e-13 degC; 1917 s -> 265 s with the source load assembled once per step as well."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    A = sp.csr_matrix(A)
    d = A.diagonal()
    nr = float(np.linalg.norm(rhs))
    if nr == 0.0:
        return np.zeros(len(rhs))
    if np.all(d > 0):
        x, info = spla.cg(A, rhs, rtol=1e-11, atol=0.0, maxiter=1000, M=sp.diags(1.0 / d))
        if info == 0 and float(np.linalg.norm(A @ x - rhs)) <= 1e-10 * nr:
            return x
    return spla.splu(A.tocsc()).solve(rhs)


def _setup():
    here = os.path.dirname(os.path.abspath(__file__))
    sd = os.path.join(os.path.dirname(here), "structural")
    if sd not in sys.path:
        sys.path.insert(0, sd)
    if sys.platform == "win32":
        import ss_jit
        ss_jit.install()


def goldak_frame(src, t):
    """(on, centre, travel direction, side direction, depth direction) of the Goldak source at time t."""
    path = np.asarray(src["path"], float)
    lengths = np.linalg.norm(path[1:] - path[:-1], axis=1)
    travelled = float(src["v"]) * (t - float(src.get("t0", 0.0)))
    if travelled < 0.0 or travelled > lengths.sum() + 1e-12:
        return 0.0, np.zeros(3), np.array([1.0, 0, 0]), np.array([0, 1.0, 0]), np.array([0, 0, 1.0])
    k = 0
    while k < len(lengths) - 1 and travelled > lengths[:k + 1].sum():
        k += 1
    tang = (path[k + 1] - path[k]) / lengths[k]
    centre = path[k] + tang * (travelled - lengths[:k].sum())
    dn = np.asarray(src.get("depth_dir", [0.0, 0.0, -1.0]), float)
    dn = dn - tang * dn.dot(tang)
    dn = dn / np.linalg.norm(dn)
    return 1.0, centre, tang, np.cross(dn, tang), dn


def main(job_path):
    _setup()
    import scipy.sparse as sps
    import scipy.sparse.linalg as spla
    from mpi4py import MPI
    import basix.ufl
    import ufl
    from dolfinx import fem, mesh as dmesh
    from scipy.spatial import cKDTree
    t_start = time.time()
    with open(job_path, encoding="utf-8") as fh:
        job = json.load(fh)
    z = np.load(job["npz"])
    X = np.asarray(z["X"], float)
    T4 = np.asarray(z["T4"], np.int64).copy()
    parent = np.asarray(z["parent"], np.int64)
    t3, f3 = np.asarray(z["t3"], np.int64), np.asarray(z["f3"], np.int64)
    Xc = X[T4]
    neg = np.einsum("mi,mi->m", Xc[:, 1] - Xc[:, 0], np.cross(Xc[:, 2] - Xc[:, 0], Xc[:, 3] - Xc[:, 0])) < 0
    T4[neg] = T4[neg][:, [0, 2, 1, 3]]
    msh = dmesh.create_mesh(MPI.COMM_SELF, T4, basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,)), X)
    tdim = 3
    ncell = msh.topology.index_map(tdim).size_local
    oci = np.asarray(msh.topology.original_cell_index)[:ncell]          # dolfinx cell -> row of T4
    igi = np.asarray(msh.geometry.input_global_indices)                  # geometry node -> input node
    gdm = np.asarray(msh.geometry.dofmaps[0] if hasattr(msh.geometry, "dofmaps") else msh.geometry.dofmap)
    V = fem.functionspace(msh, ("Lagrange", 1))
    vdm = np.asarray(V.dofmap.list)
    ndof = V.dofmap.index_map.size_local
    node_dof = np.full(len(X), -1, np.int64)
    node_dof[igi[gdm].ravel()] = vdm.ravel()                             # same local vertex order (P1 on P1)
    if (node_dof < 0).any():
        raise SystemExit("FEniCSx: a mesh node has no dof")
    # facet tags from the boundary triangles, matched by their three input node numbers
    msh.topology.create_connectivity(tdim - 1, tdim)
    bfac = dmesh.exterior_facet_indices(msh.topology)
    fgeo = dmesh.entities_to_geometry(msh, tdim - 1, bfac)
    tri_id = {tuple(sorted(t)): int(f) for t, f in zip(t3, f3)}
    ftag = np.array([tri_id.get(tuple(sorted(igi[g])), -1) for g in fgeo], np.int32)
    keep = ftag >= 0
    order = np.argsort(bfac[keep])
    tags = dmesh.meshtags(msh, tdim - 1, bfac[keep][order], ftag[keep][order])
    ds = ufl.Measure("ds", domain=msh, subdomain_data=tags)
    dx = ufl.Measure("dx", domain=msh)
    dxv = ufl.Measure("dx", domain=msh, metadata={"quadrature_rule": "vertex", "quadrature_degree": 1})
    V0 = fem.functionspace(msh, ("DG", 0))
    cd0 = np.asarray(V0.dofmap.list).reshape(-1)[:ncell]

    def cellfun(values):
        fn = fem.Function(V0)
        fn.x.array[cd0] = np.asarray(values, float)[parent[oci]]
        return fn
    k, rc, rl = (cellfun(z[c]) for c in ("k", "rc", "rl"))
    has = np.asarray(z["has"], bool)
    Ts = cellfun(np.where(has, z["Ts"], 0.0))
    Tl = cellfun(np.where(has, z["Tl"], 1.0))
    t_on_el = np.asarray(z["t_on"], float) if "t_on" in z.files else np.full(len(has), -np.inf)
    act = fem.Function(V0)

    def set_active(t1):
        a = (t_on_el < t1 - 1e-12).astype(float)
        act.x.array[cd0] = a[parent[oci]]
        return a
    T, T0, w = fem.Function(V), fem.Function(V), ufl.TestFunction(V)

    def frac(u):
        x = ufl.max_value(0.0, ufl.min_value(1.0, (u - Ts) / ufl.max_value(Tl - Ts, 1e-9)))
        return x * x * (3.0 - 2.0 * x)
    dtc = fem.Constant(msh, 1.0)
    src = job.get("source")
    xs = ufl.SpatialCoordinate(msh)
    dxq = ufl.Measure("dx", domain=msh, metadata={"quadrature_degree": 4})
    inst = []                                       # per instant of the step: on, centre, d, e, n (Constants)
    q_expr = 0.0
    if src:
        a_, b_ = float(src["a"]), float(src.get("b", 0.0))
        cf_, cr_ = float(src["cf"]), float(src.get("cr", src["cf"]))
        ff_, fr_ = float(src.get("ff", 1.0)), float(src.get("fr", 1.0))
        for _i in range(3):
            c_ = [fem.Constant(msh, 0.0)] + [fem.Constant(msh, np.zeros(3)) for _ in range(4)]
            inst.append(c_)
            on_, cen, d_, e_, n_ = c_
            rel = xs - cen
            x1, x2, x3 = ufl.dot(rel, d_), ufl.dot(rel, e_), ufl.dot(rel, n_)
            g = ufl.conditional(ufl.ge(x1, 0.0), ff_ / cf_ * ufl.exp(-3.0 * x1 ** 2 / cf_ ** 2),
                                fr_ / cr_ * ufl.exp(-3.0 * x1 ** 2 / cr_ ** 2)) * ufl.exp(-3.0 * x2 ** 2 / a_ ** 2)
            if b_ > 0.0:
                g = g * ufl.exp(-3.0 * x3 ** 2 / b_ ** 2)
            q_expr = q_expr + on_ * g / 3.0
    R = (act * (rc * (T - T0) + rl * (frac(T) - frac(T0))) / dtc * w * dxv
         + act * k * ufl.inner(ufl.grad(T), ufl.grad(w)) * dx)
    held_faces, held_val = [], []
    for ld in job.get("loads", []):
        faces = [int(f) for f in ld["faces"]]
        dsf = sum((ds(f) for f in faces[1:]), ds(faces[0]))
        if ld["kind"] == "temperature":
            fac = np.concatenate([tags.find(f) for f in faces])
            held_faces.append(fem.locate_dofs_topological(V, tdim - 1, fac))
            held_val.append(float(ld["value"]))
        elif ld["kind"] == "heat_flux":
            area = fem.assemble_scalar(fem.form(1.0 * dsf))
            R = R - act * (float(ld["value"]) / area) * w * dsf
        elif ld["kind"] == "convection":
            R = R + act * float(ld["value"]) * 1e-6 * (T - float(ld["value2"])) * w * dsf
    Rf = fem.form(R)
    Jf = fem.form(ufl.derivative(R, T, ufl.TrialFunction(V)))
    one_v = fem.form(act * w * dxv)
    q_tot = fem.form(act * q_expr * dxq) if src else None
    # the moving source does not depend on T: its load is assembled once per time step, not in every residual (its
    # exponentials at the degree-4 points were most of the run time)
    q_form = fem.form(act * q_expr * w * dxq) if src else None
    q_load = np.zeros(ndof)
    cap_form = fem.form(act * rc * w * dxv)
    # interface heat transfer coefficient, lumped at the nodes
    pairs = []                                      # (dofs a, dofs b, h * nodal area)
    for tc in job.get("tcr", []):
        fa = [int(f) for f in tc["a"]]
        dsa = sum((ds(f) for f in fa[1:]), ds(fa[0]))
        area_a = fem.assemble_vector(fem.form(w * dsa)).array[:ndof]
        na = np.unique(t3[np.isin(f3, tc["a"])])
        nb = np.unique(t3[np.isin(f3, tc["b"])])
        dist, jj = cKDTree(X[nb]).query(X[na])
        if len(na) != len(nb) or dist.max() > 1e-6 * max(float(np.ptp(X, axis=0).max()), 1.0):
            raise SystemExit("interface heat transfer: the two sides of the interface do not match")
        da, db = node_dof[na], node_dof[nb[jj]]
        pairs.append((da, db, float(tc["h"]) * area_a[da]))
    if pairs:
        ia = np.concatenate([p[0] for p in pairs])
        ib = np.concatenate([p[1] for p in pairs])
        ha = np.concatenate([p[2] for p in pairs])
        Kint = sps.csr_matrix((np.r_[ha, ha, -ha, -ha], (np.r_[ia, ib, ia, ib], np.r_[ia, ib, ib, ia])),
                              shape=(ndof, ndof))
    else:
        Kint = None
    has_latent = bool(np.any(has & (np.asarray(z["rl"], float) > 0)))
    actj = job.get("act")
    T_dep = float(actj["T_dep"]) if actj else 0.0
    n = max(int(job["n_steps"]), 1)
    dt = float(job["t_end"]) / n
    dtc.value = dt
    T0.x.array[node_dof] = np.asarray(z["T0"], float)
    el_act = set_active(0.0)
    held_load = np.unique(np.concatenate(held_faces)) if held_faces else np.array([], np.int64)
    Tload = np.zeros(ndof)
    for dofs, val in zip(held_faces, held_val):
        Tload[dofs] = val

    def volumes():
        return fem.assemble_vector(one_v).array[:ndof]
    vol = volumes()
    idle = vol <= 1e-300
    T0.x.array[held_load] = Tload[held_load]

    # nodal solidus for the solidification time (lumped mean over the melting cells around the node)
    hasf = cellfun(has.astype(float))
    wts = fem.assemble_vector(fem.form(hasf * w * dxv)).array[:ndof]
    on = wts > 1e-300
    ts_n = np.where(on, fem.assemble_vector(fem.form(hasf * Ts * w * dxv)).array[:ndof] / np.where(on, wts, 1), 0.0)

    def resid_jac(need_J=True):
        b = fem.assemble_vector(Rf).array[:ndof] - q_load
        A = fem.assemble_matrix(Jf).to_scipy()[:ndof, :ndof] if need_J else None
        if Kint is not None:
            b += Kint @ T.x.array[:ndof]
            if need_J:
                A = A + Kint
        return b, A

    def frac_nodes():
        lump = fem.assemble_vector(fem.form(w * dxv)).array[:ndof]
        fl = fem.assemble_vector(fem.form(frac(T) * w * dxv)).array[:ndof] / np.maximum(lump, 1e-300)
        return fl[node_dof]

    newton = [0]
    cache = {}

    def solve_step(dt_, held, Tval, depth=0):
        """Backward-Euler step from T0 over dt_ into T (T0 unchanged)."""
        dtc.value = dt_
        free = np.setdiff1d(np.arange(ndof), held)
        T.x.array[:ndof] = T0.x.array[:ndof]
        T.x.array[held] = Tval[held]
        if not has_latent:
            key = (dt_, held.tobytes())
            b, A = resid_jac(need_J=key not in cache)
            if key not in cache:
                cache.clear()
                cache[key] = spla.splu(A[free][:, free].tocsc())
            T.x.array[free] -= cache[key].solve(b[free])
            newton[0] += 1
            return
        b, _A = resid_jac(need_J=False)
        r_ref = max(float(np.linalg.norm(b[free])), 1e-30)
        for _it in range(30):
            _b, A = resid_jac()
            du = spd_solve(A[free][:, free], -b[free])
            base = T.x.array[free].copy()
            r0 = float(np.linalg.norm(b[free]))
            a = 1.0
            for _ls in range(25):
                T.x.array[free] = base + a * du
                b, _A = resid_jac(need_J=False)
                if float(np.linalg.norm(b[free])) <= (1.0 - 1e-4 * a) * r0:
                    break
                a *= 0.5
            newton[0] += 1
            if float(np.max(np.abs(a * du))) < 1e-6 and float(np.linalg.norm(b[free])) < 1e-6 * r_ref:
                return
        if depth >= 6:
            raise SystemExit("FEniCSx: the melting iterations did not converge, even in 1/64 steps")
        keep = T0.x.array.copy()
        solve_step(dt_ / 2, held, Tval, depth + 1)
        T0.x.array[:] = T.x.array
        solve_step(dt_ / 2, held, Tval, depth + 1)
        T0.x.array[:] = keep

    probes = np.asarray(job.get("probes", []), np.int64)
    pdofs = node_dof[probes]
    every = max(n // int(job.get("n_frames", 60)), 1)
    T.x.array[:] = T0.x.array
    fr, lf, tm = [T.x.array[node_dof].copy()], [frac_nodes()], [0.0]
    pt, pT = [0.0], [T.x.array[pdofs].copy()]
    Tpeak = T.x.array[:ndof].copy()
    t_sol = np.full(ndof, np.nan)
    was_liq = on & (T.x.array[:ndof] >= ts_n)
    n_act = 0
    for kk in range(1, n + 1):
        t1 = kk * dt
        a_new = (t_on_el < t1 - 1e-12).astype(float)
        if np.any(a_new != el_act):
            cap_old = fem.assemble_vector(cap_form).array[:ndof].copy()
            el_act = a_new
            set_active(t1)
            vol_new = volumes()
            cap_new = fem.assemble_vector(cap_form).array[:ndof]
            # energy-conserving birth: the added capacity comes in at T_dep (a shared node: the weighted mean)
            gain = cap_new - cap_old
            g_ = gain > 1e-12 * max(float(cap_new.max()), 1e-300)
            T0.x.array[np.nonzero(g_)[0]] = (cap_old[g_] * T0.x.array[:ndof][g_] + gain[g_] * T_dep) / cap_new[g_]
            Tpeak[g_] = np.maximum(Tpeak[g_], T0.x.array[:ndof][g_])
            vol, idle = vol_new, vol_new <= 1e-300
            n_act += 1
            cache.clear()
        if src:
            for c_, f_ in zip(inst, (1 / 6, 0.5, 5 / 6)):
                fr_ = goldak_frame(src, t1 - dt + f_ * dt)
                c_[0].value = fr_[0]
                for cc, vv in zip(c_[1:], fr_[1:]):
                    cc.value[:] = vv
            tot = fem.assemble_scalar(q_tot)
            q_load[:] = fem.assemble_vector(q_form).array[:ndof] * (float(src["Q"]) / tot if tot > 0 else 0.0)
        held = np.union1d(held_load, np.nonzero(idle)[0])
        Tval = T0.x.array[:ndof].copy()
        Tval[held_load] = Tload[held_load]
        T_prev = T0.x.array[:ndof].copy()
        solve_step(dt, held, Tval)
        Tn = T.x.array[:ndof]
        down = on & (T_prev >= ts_n) & (Tn < ts_n)
        if np.any(down):
            t_sol[down] = t1 - dt + (T_prev[down] - ts_n[down]) / np.maximum(T_prev[down] - Tn[down], 1e-30) * dt
        up = on & (Tn >= ts_n)
        t_sol[up] = np.nan
        was_liq |= up
        Tpeak = np.maximum(Tpeak, Tn)
        T0.x.array[:] = T.x.array
        pt.append(t1)
        pT.append(Tn[pdofs].copy())
        if kk % every == 0 or kk == n:
            fr.append(Tn[node_dof].copy())
            lf.append(frac_nodes())
            tm.append(t1)
    t_sol[~was_liq] = np.nan
    note = (f"FEniCSx enthalpy solver (DOLFINx, UFL Jacobian): {n} steps of {dt:.4g} s, {newton[0]} Newton iterations"
            + (f", {n_act} activation events" if n_act else ""))
    print(note, flush=True)
    np.savez_compressed(job["out"], solver="FEniCSx", times=np.array(tm), frames=np.array(fr),
                        liquid_frames=np.array(lf), temp=fr[-1], liquid=lf[-1], t_solid=t_sol[node_dof],
                        Tpeak=Tpeak[node_dof], was_liquid=was_liq[node_dof], probe_t=np.array(pt),
                        probe_T=np.array(pT), notes=np.array([note]), seconds=time.time() - t_start)


if __name__ == "__main__":
    main(sys.argv[1])
