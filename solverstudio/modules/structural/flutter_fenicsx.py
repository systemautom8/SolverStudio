"""FEniCSx solver of the flutter study (structural/flutter.py): monolithic ALE fluid-structure interaction in 2-D.
Self-contained (no SolverStudio imports): runs with the Python of the Windows solver pack (DOLFINx 0.11, forms compiled
by the pack's GCC through ss_jit.py; SciPy's SuperLU does the linear algebra).

    python flutter_fenicsx.py job.json

ONE system on ONE mesh (second-order triangles, cell tags 1 fluid / 2 solid) for
    v  velocity (P2): the fluid's velocity in the fluid, the structure's velocity in the solid,
    u  displacement (P2): the mesh motion in the fluid, the structure's displacement in the solid,
    p  pressure (P1): the fluid's; dofs inside the solid are held at 0 (no equation of the solid uses them).
Fluid: incompressible Navier-Stokes in ALE form on the reference mesh (F = I + grad u, J = det F, mesh velocity
w = du/dt):  rho J dv/dt + rho J (grad v F^-1 (v - w)) - div(J sigma F^-T) = 0,  div(J F^-1 v) = 0,
sigma = -p I + rho nu (grad v F^-1 + F^-T grad v^T). Structure: St. Venant-Kirchhoff, total Lagrangian,
rho_s dv/dt - div(F S) = rho_s g,  du/dt = v,  S = lambda tr(E) I + 2 mu E (plane strain).
Mesh motion: harmonic extension  div(alpha grad u) = 0  with alpha = 1/J (stiffer where cells are squeezed), its rows
taken out at the wetted interface - there u is the structure's (its kinematic equation), and the test functions of
the velocity are continuous, so the interface tractions balance in the weak form by themselves (the monolithic
coupling). Time: theta scheme on the first-order system, theta = 1/2 + dt (time-shifted Crank-Nicolson), pressure
fully implicit. Newton with the exact Jacobian (UFL derivative); a factorisation is reused while Newton still
contracts fast (simplified Newton), and renewed when it does not.
Steady (FSI1 / CFD1 / CSM1): the same system without time derivatives (v = 0 in the solid), the inflow (or gravity)
raised in steps, Newton to convergence at each.
Forces on cylinder + flap: the fluid momentum residual at the wetted velocity dofs (the reaction of the boundary on
the fluid: F = - sum of R_fluid over those dofs), at the new time level.
"""
import json
import math
import os
import sys
import time

import numpy as np


def log(msg):
    print(msg, flush=True)


def factorize(A):
    """SuperLU of the coupled matrix -> solve(b): rows and columns scaled to a unit diagonal (|a_ii|, 1 for a zero
    diagonal), minimum degree on A + A^T, diagonal pivots preferred (threshold 1e-3), one refinement step."""
    import scipy.sparse as sps
    import scipy.sparse.linalg as spla
    A = A.tocsc()
    d = np.abs(A.diagonal())
    d[d == 0] = 1.0
    s = 1.0 / np.sqrt(d)
    S = sps.diags(s)
    lu = spla.splu((S @ A @ S).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=1e-3,
                   options=dict(SymmetricMode=True))

    def solve(b):
        x = s * lu.solve(s * b)
        return x + s * lu.solve(s * (b - A @ x))
    solve.nnz = lu.L.nnz + lu.U.nnz
    return solve


def main(job_path):
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    if sys.platform == "win32":
        import ss_jit
        ss_jit.install()
    from mpi4py import MPI
    import basix.ufl
    import ufl
    from dolfinx import fem, mesh as dmesh, cpp
    import scipy.sparse as sps
    from scipy.spatial import cKDTree

    t_start = time.time()
    job = json.load(open(job_path, encoding="utf-8"))
    P = job["params"]
    mode = job.get("mode", "fsi")                       # fsi | cfd (rigid flap) | csm (structure alone)
    steady = P["kind"] == "steady"
    z = np.load(job["mesh"])
    X, tri, tri_tag = z["X"], z["tri"].astype(np.int64), z["tri_tag"]
    edges, edge_tag, A_node = z["edges"].astype(np.int64), z["edge_tag"], int(z["A"])
    Lc = float(np.ptp(X[:, 0]))

    # ---- mesh (P2 geometry: the cylinder is curved), cell and facet tags
    perm = cpp.io.perm_gmsh(dmesh.CellType.triangle, 6)
    msh = dmesh.create_mesh(MPI.COMM_SELF, tri[:, perm], basix.ufl.element("Lagrange", "triangle", 2, shape=(2,)), X)
    tdim, fdim = 2, 1
    ncell = msh.topology.index_map(tdim).size_local
    orig = np.asarray(msh.topology.original_cell_index)[:ncell]
    ctag = tri_tag[orig].astype(np.int32)
    ct = dmesh.meshtags(msh, tdim, np.arange(ncell, dtype=np.int32), ctag)
    msh.topology.create_entities(fdim)
    msh.topology.create_connectivity(fdim, tdim)
    msh.topology.create_connectivity(tdim, tdim)
    msh.topology.create_connectivity(0, tdim)
    nfac = msh.topology.index_map(fdim).size_local
    f2g = dmesh.entities_to_geometry(msh, fdim, np.arange(nfac, dtype=np.int32))
    fmid = 0.5 * (msh.geometry.x[f2g[:, 0], :2] + msh.geometry.x[f2g[:, 1], :2])
    emid = 0.5 * (X[edges[:, 0]] + X[edges[:, 1]])
    dist, fidx = cKDTree(fmid).query(emid)
    if dist.max() > 1e-8 * Lc:
        raise SystemExit(f"facet matching failed (largest distance {dist.max():.3g})")
    order = np.argsort(fidx)
    ft = dmesh.meshtags(msh, fdim, fidx[order].astype(np.int32), edge_tag[order].astype(np.int32))
    dx = ufl.Measure("dx", domain=msh, subdomain_data=ct, metadata={"quadrature_degree": 4})
    dxf, dxs = dx(1), dx(2)

    def facets(*tags):
        return np.unique(np.concatenate([ft.find(t) for t in tags])).astype(np.int32)

    # ---- spaces: v (P2 vector), u (P2 vector), p (P1)
    P2 = basix.ufl.element("Lagrange", "triangle", 2, shape=(2,))
    P1 = basix.ufl.element("Lagrange", "triangle", 1)
    W = fem.functionspace(msh, basix.ufl.mixed_element([P2, P2, P1]))
    Vv, map_v = W.sub(0).collapse()
    Vu, map_u = W.sub(1).collapse()
    Vp, map_p = W.sub(2).collapse()
    map_v, map_u, map_p = (np.asarray(m_, np.int64).ravel() for m_ in (map_v, map_u, map_p))
    if len(map_v) != Vv.dofmap.index_map.size_local * Vv.dofmap.index_map_bs:
        raise SystemExit(f"collapse map: {len(map_v)} entries for "
                         f"{Vv.dofmap.index_map.size_local * Vv.dofmap.index_map_bs} velocity dofs")
    w, w0 = fem.Function(W), fem.Function(W)
    dw = ufl.TrialFunction(W)
    v, u, p = ufl.split(w)
    v0, u0, _p0 = ufl.split(w0)
    phi, psi, q = ufl.TestFunctions(W)
    ndof = W.dofmap.index_map.size_local * W.dofmap.index_map_bs

    # ---- parameters
    rho_f, nu_f = float(P["rho_f"]), float(P["nu_f"])
    mu_f = rho_f * nu_f
    rho_s, mu_s, nu_s = float(P["rho_s"]), float(P["mu_s"]), float(P["nu_s"])
    lam_s = 2.0 * mu_s * nu_s / (1.0 - 2.0 * nu_s)
    U, H = float(P["U"]), float(P["H"])
    g = float(P.get("g", 0.0))
    dt = float(P.get("dt", 0.0) or 0.0)
    theta = float(job.get("theta", 0.5 + dt)) if not steady else 1.0
    k = fem.Constant(msh, dt if dt > 0 else 1.0)
    th = fem.Constant(msh, theta)
    gvec = fem.Constant(msh, np.array([0.0, -g]))

    I2 = ufl.Identity(2)

    def kin(uu):
        F_ = I2 + ufl.grad(uu)
        return F_, ufl.det(F_), ufl.inv(F_)

    F, J, Fi = kin(u)
    F0, J0, F0i = kin(u0)

    def sig_v(vv, Fi_):
        """viscous part of the Cauchy stress, gradients through the ALE map"""
        G = ufl.grad(vv) * Fi_
        return mu_f * (G + G.T)

    def S_svk(F_):
        E_ = 0.5 * (F_.T * F_ - I2)
        return lam_s * ufl.tr(E_) * I2 + 2.0 * mu_s * E_

    wmesh = (u - u0) / k
    fluid = mode in ("fsi", "cfd")
    solid = mode in ("fsi", "csm")
    R = 0
    if fluid:
        if steady:
            Rf = (rho_f * J * ufl.dot(ufl.grad(v) * Fi * v, phi) + ufl.inner(J * sig_v(v, Fi) * Fi.T, ufl.grad(phi))
                  - ufl.inner(J * p * Fi.T, ufl.grad(phi))) * dxf
        else:
            Rf = (rho_f / k * (th * J + (1 - th) * J0) * ufl.dot(v - v0, phi)
                  + th * (rho_f * J * ufl.dot(ufl.grad(v) * Fi * (v - wmesh), phi)
                          + ufl.inner(J * sig_v(v, Fi) * Fi.T, ufl.grad(phi)))
                  + (1 - th) * (rho_f * J0 * ufl.dot(ufl.grad(v0) * F0i * (v0 - wmesh), phi)
                                + ufl.inner(J0 * sig_v(v0, F0i) * F0i.T, ufl.grad(phi)))
                  - ufl.inner(J * p * Fi.T, ufl.grad(phi))) * dxf
        Rc = J * ufl.tr(ufl.grad(v) * Fi) * q * dxf
        R = R + Rf + Rc
        # the force evaluation: the fluid momentum at the new time level alone
        if steady:
            Rforce = Rf
        else:
            Rforce = (rho_f / k * J * ufl.dot(v - v0, phi) + rho_f * J * ufl.dot(ufl.grad(v) * Fi * (v - wmesh), phi)
                      + ufl.inner(J * sig_v(v, Fi) * Fi.T, ufl.grad(phi)) - ufl.inner(J * p * Fi.T, ufl.grad(phi))) * dxf
    if solid:
        if steady:
            Rs = (ufl.inner(F * S_svk(F), ufl.grad(phi)) - rho_s * ufl.dot(gvec, phi)) * dxs
            Rk = ufl.dot(v, psi) * dxs                                   # the structure is at rest
        else:
            Rs = (rho_s / k * ufl.dot(v - v0, phi) + th * ufl.inner(F * S_svk(F), ufl.grad(phi))
                  + (1 - th) * ufl.inner(F0 * S_svk(F0), ufl.grad(phi)) - rho_s * ufl.dot(gvec, phi)) * dxs
            Rk = ufl.dot((u - u0) / k - (th * v + (1 - th) * v0), psi) * dxs
        R = R + Rs + Rk
    Jac = ufl.derivative(R, w, dw)
    Rf_form, Jf_form = fem.form(R), fem.form(Jac)
    ext = mode == "fsi"
    if ext:
        Rext = (1.0 / J) * ufl.inner(ufl.grad(u), ufl.grad(psi)) * dxf
        Rext_form = fem.form(Rext)
        Jext_form = fem.form(ufl.derivative(Rext, w, dw))
    force_form = fem.form(Rforce) if fluid else None

    # ---- dofs of the parts
    fl_cells = ct.find(1)
    so_cells = ct.find(2)

    def dofs_cells(sub, cells):
        return np.unique(np.asarray(fem.locate_dofs_topological(sub, tdim, cells), np.int64))

    def dofs_fac(sub, fac):
        return np.unique(np.asarray(fem.locate_dofs_topological(sub, fdim, fac), np.int64))

    v_all, u_all, p_all = np.arange(ndof)[map_v], np.arange(ndof)[map_u], np.arange(ndof)[map_p]
    held = {}                                             # dof -> value function of t (0 when None)

    def hold(d, val=None):
        for i in np.asarray(d, np.int64):
            held[int(i)] = val
    inlet, outlet, walls, cyl, itf, root = (facets(t) for t in (1, 2, 3, 4, 5, 6))
    p_solid_only = np.setdiff1d(dofs_cells(W.sub(2), so_cells), dofs_cells(W.sub(2), fl_cells))
    # inflow profile at the inlet's x-velocity dofs (values from the dof coordinates)
    vx_in = dofs_fac(W.sub(0).sub(0), inlet)
    if mode == "fsi":
        hold(dofs_fac(W.sub(0), np.concatenate([walls, cyl, root])))
        hold(dofs_fac(W.sub(0).sub(1), inlet))
        hold(dofs_fac(W.sub(1), np.concatenate([inlet, outlet, walls, cyl, root])))
        hold(p_solid_only)
    elif mode == "cfd":
        hold(dofs_fac(W.sub(0), np.concatenate([walls, cyl, root])))
        hold(dofs_fac(W.sub(0).sub(1), inlet))
        hold(dofs_cells(W.sub(0), so_cells))                         # the flap is rigid: v = 0 on it
        hold(u_all)                                                   # nothing moves
        hold(p_solid_only)
    else:                                                             # csm: the structure alone
        keep = np.concatenate([dofs_cells(W.sub(0), so_cells), dofs_cells(W.sub(1), so_cells)])
        hold(np.setdiff1d(np.concatenate([v_all, u_all, p_all]), keep))
        hold(dofs_fac(W.sub(0), root))
        hold(dofs_fac(W.sub(1), root))
    # coordinates of velocity dofs: through the collapsed velocity space (block j holds unrolled dofs 2j, 2j + 1)
    Xv = Vv.tabulate_dof_coordinates()[:, :2]
    inv_v = -np.ones(ndof, np.int64)
    inv_v[map_v] = np.arange(len(map_v))
    yin = Xv[inv_v[vx_in] // 2, 1]
    prof = 1.5 * U * 4.0 / (H * H) * yin * (H - yin)
    if fluid:
        for i in vx_in:
            held.pop(int(i), None)
    held_idx = np.array(sorted(held), np.int64)
    in_idx = vx_in if fluid else np.zeros(0, np.int64)
    bc_idx = np.union1d(held_idx, in_idx)
    free = np.ones(ndof, bool)
    free[bc_idx] = False
    # rows of the mesh-motion extension that count: fluid u dofs off the wetted interface (and not held)
    if ext:
        u_itf = dofs_fac(W.sub(1), itf)
        emask = np.zeros(ndof)
        emask[dofs_cells(W.sub(1), fl_cells)] = 1.0
        emask[u_itf] = 0.0
        emask[bc_idx] = 0.0
        Dmask = sps.diags(emask)
    # point A and the wetted velocity dofs (force)
    vtx = dmesh.locate_entities(msh, 0, lambda x: np.isclose(x[0], X[A_node, 0], atol=1e-9 * Lc) &
                                np.isclose(x[1], X[A_node, 1], atol=1e-9 * Lc))
    if len(vtx) != 1:
        raise SystemExit("point A is not a vertex of the mesh")
    uxA = int(np.asarray(fem.locate_dofs_topological(W.sub(1).sub(0), 0, vtx))[0])
    uyA = int(np.asarray(fem.locate_dofs_topological(W.sub(1).sub(1), 0, vtx))[0])
    wet = np.concatenate([cyl, itf])
    fx_dofs = dofs_fac(W.sub(0).sub(0), wet)
    fy_dofs = dofs_fac(W.sub(0).sub(1), wet)
    Dfree = sps.diags(free.astype(float))
    Dheld = sps.diags((~free).astype(float))
    # Steady: in the structure the u-rows say "v = 0" and the v-rows hold the equilibrium (in u) - both have a zero
    # diagonal, so SuperLU's diagonal pivoting fails there and its fill grows ~30 x (measured: 17 s instead of 0.5 s
    # a factorisation). Swapping the v-row and the u-row of each structure node (same component) puts the nonzeros
    # on the diagonal; a row permutation does not change the solution.
    row_perm = None
    if steady and solid:
        sv = dofs_cells(W.sub(0), so_cells)
        on = np.zeros(ndof, bool)
        on[sv] = True
        j = np.nonzero(on[map_v] & free[map_v] & free[map_u])[0]     # structure nodes, neither dof held
        row_perm = np.arange(ndof)
        row_perm[map_v[j]] = map_u[j]
        row_perm[map_u[j]] = map_v[j]
    # Over time: the structure's kinematic rows ((u - u0)/k - theta v - ...) are tiny next to the stiffness its
    # momentum rows put on u (theta (lambda + 2 mu) against (mass / k)), and SuperLU then pivots off the diagonal:
    # 14 s and 29 M factor entries a factorisation on the coarse FSI2 mesh. Scaling those rows by
    # c = 2 theta (lambda + 2 mu) / (their median diagonal) balances them: 0.4 s, 5.8 M (row scaling does not change
    # the solution; measured 2026-12-14 on the dumped Jacobian: c 1e4 - 1e8 slow, 3e9 - 1e12 fast).
    row_scale = None
    kin_rows = None
    if not steady and solid:
        su = dofs_cells(W.sub(1), so_cells)
        kin_rows = su[free[su]]

    # ---- output nodes: the input nodes (P2 geometry nodes = P2 dof points), for the frames
    dd, node_of = cKDTree(Xv).query(X)
    if dd.max() > 1e-8 * Lc:
        raise SystemExit("node / dof matching failed")
    vxi, vyi = map_v[2 * node_of], map_v[2 * node_of + 1]
    uxi, uyi = map_u[2 * node_of], map_u[2 * node_of + 1]

    log(f"mesh: {ncell} triangles ({len(fl_cells)} fluid, {len(so_cells)} flap), {len(X)} nodes; {ndof} unknowns; "
        f"mode {mode}, {'steady' if steady else f'dt {dt:g} s, theta {theta:.4g}'}")

    stats = dict(factorizations=0, newton=0, t_factor=0.0, t_asm=0.0, t_solve=0.0, nnz_lu=0)
    lu = {"solve": None, "age": 0}

    def assemble(need_matrix):
        t0 = time.time()
        r = fem.assemble_vector(Rf_form).array.copy()
        if ext:
            r += emask * fem.assemble_vector(Rext_form).array
        r[bc_idx] = 0.0
        Am = None
        if need_matrix:
            Am = fem.assemble_matrix(Jf_form).to_scipy().tocsr()
            if ext:
                Am = Am + Dmask @ fem.assemble_matrix(Jext_form).to_scipy().tocsr()
            Am = (Dfree @ Am + Dheld).tocsr()
            if row_perm is not None:
                Am = Am[row_perm]
            if kin_rows is not None and len(kin_rows):
                nonlocal_scale(Am)
                Am = (sps.diags(row_scale) @ Am).tocsr()
        stats["t_asm"] += time.time() - t0
        return r, Am

    def nonlocal_scale(Am):
        """the row scale of the kinematic rows (set once, from the first matrix)"""
        nonlocal row_scale
        if row_scale is None:
            dg = np.abs(Am.diagonal()[kin_rows])
            c = 2.0 * theta * (lam_s + 2.0 * mu_s) / max(float(np.median(dg)), 1e-300)
            row_scale = np.ones(ndof)
            row_scale[kin_rows] = c
            log(f"kinematic rows scaled by {c:.3g}")

    def rhs(r):
        if row_perm is not None:
            r = r[row_perm]
        if row_scale is not None:
            r = row_scale * r
        return r

    def newton(tag, tol=1e-9, max_it=25):
        """Solve R(w) = 0 for the current held values; returns the iteration count."""
        r, _ = assemble(False)
        r0 = max(np.linalg.norm(r), 1e-300)
        rn = r0
        fresh = False
        for it in range(1, max_it + 1):
            if lu["solve"] is None or lu.get("bad"):
                _r, Am = assemble(True)
                if os.environ.get("FLUTTER_DUMP"):              # development: the matrix of the first step
                    sps.save_npz(os.environ["FLUTTER_DUMP"], Am.tocsr())
                    np.savez(os.environ["FLUTTER_DUMP"] + ".info.npz", r=r, free=free, map_v=map_v, map_u=map_u,
                             map_p=map_p, so_v=dofs_cells(W.sub(0), so_cells), so_u=dofs_cells(W.sub(1), so_cells),
                             fl_u=dofs_cells(W.sub(1), fl_cells))
                    raise SystemExit("matrix dumped")
                t0 = time.time()
                lu["solve"] = factorize(Am)
                stats["t_factor"] += time.time() - t0
                stats["factorizations"] += 1
                stats["nnz_lu"] = max(stats["nnz_lu"], lu["solve"].nnz)
                lu["bad"] = False
                fresh = True
            t0 = time.time()
            dx_ = lu["solve"](-rhs(r))
            stats["t_solve"] += time.time() - t0
            dx_[bc_idx] = 0.0
            w.x.array[:] += dx_
            stats["newton"] += 1
            r_new, _ = assemble(False)
            rn_new = np.linalg.norm(r_new)
            if not np.isfinite(rn_new):
                raise SystemExit(f"{tag}: Newton diverged (residual not finite)")
            ratio = rn_new / max(rn, 1e-300)
            r, rn = r_new, rn_new
            step = np.abs(dx_).max()
            scale = max(np.abs(w.x.array).max(), 1e-300)
            if rn <= tol * r0 or rn < 1e-12 or step <= 1e-11 * scale:
                return it
            if ratio > 0.2:                        # contracting slowly: a fresh Jacobian next
                lu["bad"] = True
        raise SystemExit(f"{tag}: Newton did not converge in {max_it} iterations (residual {rn / r0:.2e} of its start)")

    def set_held(t):
        """put the held values into w: zeros, and the inflow profile x the smooth start factor"""
        w.x.array[held_idx] = 0.0
        if fluid:
            ramp = float(P.get("ramp", 2.0))
            fac = 1.0 if steady or ramp <= 0 or t >= ramp else 0.5 * (1.0 - math.cos(math.pi * t / ramp))
            w.x.array[in_idx] = prof * fac * job.get("_scale", 1.0)

    def forces():
        if not fluid:
            return 0.0, 0.0
        b = fem.assemble_vector(force_form).array
        return -float(b[fx_dofs].sum()), -float(b[fy_dofs].sum())

    def record(t):
        fd, fl = forces()
        return dict(t=t, ux=float(w.x.array[uxA]), uy=float(w.x.array[uyA]), drag=fd, lift=fl)

    frames = {"t": [], "u": [], "vmag": []}

    def frame(t):
        a = w.x.array
        frames["t"].append(t)
        frames["u"].append(np.c_[a[uxi], a[uyi]].astype(np.float32))
        frames["vmag"].append(np.hypot(a[vxi], a[vyi]).astype(np.float32))

    series = []
    out_path = job["out"]
    csv_path = os.path.splitext(out_path)[0] + "_series.csv"
    with open(csv_path, "w", encoding="utf-8") as fh:
        fh.write("t,ux,uy,drag,lift,newton\n")

    def emit(rec, nit):
        series.append(rec)
        with open(csv_path, "a", encoding="utf-8") as fh:
            fh.write(f"{rec['t']:.8g},{rec['ux']:.10g},{rec['uy']:.10g},{rec['drag']:.10g},{rec['lift']:.10g},{nit}\n")

    if steady:
        steps = [0.25, 0.5, 0.75, 1.0] if mode != "cfd" else [0.5, 1.0]
        for s_ in steps:
            job["_scale"] = s_
            gvec.value = np.array([0.0, -g * s_])
            set_held(0.0)
            nit = newton(f"load {s_:g}")
            log(f"PROGRESS load {s_:g}: {nit} Newton iterations")
        rec = record(0.0)
        emit(rec, nit)
        frame(0.0)
    else:
        t_end = float(P["t_end"])
        n_steps = int(round(t_end / dt))
        n_frames = int(job.get("frames", 60))
        frame_from = float(job.get("frames_from", max(0.0, t_end - 3.0 / max(float(job.get("f_guess", 2.0)), 1e-3))))
        frame_every = max(1, int(round((t_end - frame_from) / dt / max(n_frames, 1))))
        w0.x.array[:] = w.x.array
        report = max(1, n_steps // 200)
        t_wall = time.time()
        for n in range(1, n_steps + 1):
            t = n * dt
            # predictor: the last two steps extrapolated
            if n > 2:
                w.x.array[:] = 2.0 * w0.x.array - w_prev
            w_prev = w0.x.array.copy()
            set_held(t)
            nit = newton(f"t = {t:.5g} s")
            rec = record(t)
            emit(rec, nit)
            w0.x.array[:] = w.x.array
            if t >= frame_from - 1e-12 and (n % frame_every == 0 or n == n_steps):
                frame(t)
            if n % report == 0 or n == n_steps:
                el = time.time() - t_wall
                log(f"PROGRESS t={t:.5g} of {t_end:g} s ({n}/{n_steps}) ux={rec['ux']:.4e} uy={rec['uy']:.4e} "
                    f"drag={rec['drag']:.5g} lift={rec['lift']:.5g} newton={nit} factorizations="
                    f"{stats['factorizations']} elapsed={el:.0f}s eta={el / n * (n_steps - n):.0f}s")
    np.savez_compressed(os.path.splitext(out_path)[0] + "_frames.npz", t=np.asarray(frames["t"]),
                        u=np.asarray(frames["u"]), vmag=np.asarray(frames["vmag"]))
    wall = time.time() - t_start
    info = dict(cells=int(ncell), fluid_cells=int(len(fl_cells)), flap_cells=int(len(so_cells)), nodes=int(len(X)),
                unknowns=int(ndof), steps=len(series), theta=theta, wall_s=wall, **stats)
    out = {k: [s[k] for s in series] for k in ("t", "ux", "uy", "drag", "lift")}
    out["info"] = info
    out["frames"] = os.path.splitext(out_path)[0] + "_frames.npz"
    with open(out_path, "w", encoding="utf-8") as fh:
        json.dump(out, fh)
    log(f"done: {len(series)} records, {stats['newton']} Newton iterations, {stats['factorizations']} factorisations "
        f"({stats['t_factor']:.1f} s), assembly {stats['t_asm']:.1f} s, solves {stats['t_solve']:.1f} s, "
        f"wall {wall:.1f} s")


if __name__ == "__main__":
    main(sys.argv[1])
