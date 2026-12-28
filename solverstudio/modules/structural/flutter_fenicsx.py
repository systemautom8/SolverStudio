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
coupling). Time: theta scheme on the first-order system, theta a little over 1/2 (time-shifted Crank-Nicolson; the job
gives it, flutter.time_weight), pressure fully implicit. Newton with the exact Jacobian (UFL derivative); a
factorisation is reused while Newton still contracts fast (simplified Newton), and renewed when it does not.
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


def stop(msg):
    """End the run with a sentence for the user (flutter.run_fenicsx looks for the word STOP)."""
    print("STOP " + msg, flush=True)
    raise SystemExit(1)


def check_mesh(jmin, when):
    """The flow's mesh follows the flap; a cell that has turned inside out (det F <= 0) makes every later number
    worthless. Newton still converges on such a mesh, and until 2026-12-25 the value was only written to the log."""
    if not jmin > 0:
        stop(f"The flow mesh folded over next to the flap at {when}: the flap moves too far for this study. Make it "
             "stiffer or the flow slower.")


def factorize(A):
    """SuperLU of the coupled matrix -> solve(b): rows and columns scaled to a unit diagonal (|a_ii|, 1 for a zero
    diagonal), COLAMD column order with ordinary partial pivoting, one refinement step. (SuperLU's symmetric mode -
    minimum degree on A + A^T, diagonal pivots - was 2x cheaper on some of these matrices but fragile: a 10 x
    stricter pivot threshold, or the biharmonic mesh-motion rows, took it from 0.6 s / 9 M factor entries to
    40-60 s / 65 M; COLAMD with partial pivoting stayed at 0.9-2 s / 12-20 M on every matrix tried, measured on
    matrices dumped from FSI1 and from FSI2 at t = 8.55 s, 2026-12-14.)"""
    import scipy.sparse as sps
    import scipy.sparse.linalg as spla
    A = A.tocsc()
    d = np.abs(A.diagonal())
    d[d == 0] = 1.0
    s = 1.0 / np.sqrt(d)
    S = sps.diags(s)
    lu = spla.splu((S @ A @ S).tocsc(), permc_spec="COLAMD", diag_pivot_thresh=1.0)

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
    # mesh motion: steady runs (FSI1: a 0.8 mm deflection) the harmonic extension with 1/J; over time the
    # biharmonic one (the harmonic one folds the cells at the flap's tip corners at FSI2's deflections - research file
    # section 8)
    ext_kind = str(job.get("ext", "inv_j" if steady else "biharmonic")) if mode == "fsi" else "none"
    bih = ext_kind == "biharmonic"
    # biharmonic mesh motion: a fourth field eta = -Laplace(u) in the fluid (mixed form, P2 vector)
    W = fem.functionspace(msh, basix.ufl.mixed_element([P2, P2, P1] + ([P2] if bih else [])))
    Vv, map_v = W.sub(0).collapse()
    Vu, map_u = W.sub(1).collapse()
    Vp, map_p = W.sub(2).collapse()
    map_v, map_u, map_p = (np.asarray(m_, np.int64).ravel() for m_ in (map_v, map_u, map_p))
    map_e = np.asarray(W.sub(3).collapse()[1], np.int64).ravel() if bih else None
    if len(map_v) != Vv.dofmap.index_map.size_local * Vv.dofmap.index_map_bs:
        raise SystemExit(f"collapse map: {len(map_v)} entries for "
                         f"{Vv.dofmap.index_map.size_local * Vv.dofmap.index_map_bs} velocity dofs")
    w, w0 = fem.Function(W), fem.Function(W)
    dw = ufl.TrialFunction(W)
    if bih:
        v, u, p, eta = ufl.split(w)
        v0, u0, _p0, _e0 = ufl.split(w0)
        phi, psi, q, zeta = ufl.TestFunctions(W)
    else:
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
    theta = float(job.get("theta", 0.5 + min(dt, 0.01))) if not steady else 1.0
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

    fluid = mode in ("fsi", "cfd")
    solid = mode in ("fsi", "csm")

    def fluid_forms(uu):
        """(momentum + continuity, momentum at the new level for the forces) with the mesh displacement uu"""
        F_, J_, Fi_ = kin(uu)
        wm = (uu - u0) / k
        if steady:
            Rf_ = (rho_f * J_ * ufl.dot(ufl.grad(v) * Fi_ * v, phi) + ufl.inner(J_ * sig_v(v, Fi_) * Fi_.T, ufl.grad(phi))
                   - ufl.inner(J_ * p * Fi_.T, ufl.grad(phi))) * dxf
        else:
            Rf_ = (rho_f / k * (th * J_ + (1 - th) * J0) * ufl.dot(v - v0, phi)
                   + th * (rho_f * J_ * ufl.dot(ufl.grad(v) * Fi_ * (v - wm), phi)
                           + ufl.inner(J_ * sig_v(v, Fi_) * Fi_.T, ufl.grad(phi)))
                   + (1 - th) * (rho_f * J0 * ufl.dot(ufl.grad(v0) * F0i * (v0 - wm), phi)
                                 + ufl.inner(J0 * sig_v(v0, F0i) * F0i.T, ufl.grad(phi)))
                   - ufl.inner(J_ * p * Fi_.T, ufl.grad(phi))) * dxf
        Rc_ = J_ * ufl.tr(ufl.grad(v) * Fi_) * q * dxf
        if steady:
            Rforce_ = Rf_
        else:
            Rforce_ = (rho_f / k * J_ * ufl.dot(v - v0, phi) + rho_f * J_ * ufl.dot(ufl.grad(v) * Fi_ * (v - wm), phi)
                       + ufl.inner(J_ * sig_v(v, Fi_) * Fi_.T, ufl.grad(phi))
                       - ufl.inner(J_ * p * Fi_.T, ufl.grad(phi))) * dxf
        return Rf_ + Rc_, Rforce_

    # Jacobian: "full" = the exact derivative; "no_shape" = the fluid rows linearised on the mesh as it stands (their
    # derivative with respect to the mesh displacement left out - the residual stays exact, so the converged solution
    # is the same; Newton may need a few more iterations, but the mesh-motion block no longer couples into the flow
    # block of the factorisation)
    jac_kind = str(job.get("jacobian", "no_shape" if bih else "full")) if mode == "fsi" else "full"
    u_fr = fem.Function(Vu) if jac_kind == "no_shape" else None
    R = 0
    Rjac = 0
    if fluid:
        Rfl, Rforce = fluid_forms(u)
        R = R + Rfl
        Rjac = Rjac + (fluid_forms(u_fr)[0] if u_fr is not None else Rfl)
    if solid:
        if steady:
            Rs = (ufl.inner(F * S_svk(F), ufl.grad(phi)) - rho_s * ufl.dot(gvec, phi)) * dxs
            Rk = ufl.dot(v, psi) * dxs                                   # the structure is at rest
        else:
            Rs = (rho_s / k * ufl.dot(v - v0, phi) + th * ufl.inner(F * S_svk(F), ufl.grad(phi))
                  + (1 - th) * ufl.inner(F0 * S_svk(F0), ufl.grad(phi)) - rho_s * ufl.dot(gvec, phi)) * dxs
            Rk = ufl.dot((u - u0) / k - (th * v + (1 - th) * v0), psi) * dxs
        R = R + Rs + Rk
        Rjac = Rjac + Rs + Rk
    if bih:
        # eta = -Laplace(u) weakly; no boundary term: d u / d n = 0 on every fluid boundary (the mesh is "clamped" to
        # the walls and to the flap, so the cells next to the flap move with it) - Wick 2011 / turtleFSI's
        # biharmonic lifting; its corner behaviour is mild where the harmonic one is singular (the flap's tip corners)
        Re_ = (ufl.inner(eta, zeta) - ufl.inner(ufl.grad(u), ufl.grad(zeta))) * dxf
        R = R + Re_
        Rjac = Rjac + Re_
    Jac = ufl.derivative(Rjac, w, dw)
    Rf_form, Jf_form = fem.form(R), fem.form(Jac)
    ext = mode == "fsi"
    if ext and bih:
        Rext = ufl.inner(ufl.grad(eta), ufl.grad(psi)) * dxf             # Laplace(eta) = 0: Laplace^2 u = 0
    elif ext and ext_kind == "size":
        # linear harmonic extension stiffened by the reference cell size: alpha = (largest fluid cell area / own
        # area)^chi - the small cells at the flap move almost rigidly with it, the large ones far away take the strain
        # (Jacobian-based stiffening on the reference mesh; a constant operator, no 1/J derivative terms)
        chi = float(job.get("ext_chi", 1.0))
        geo = msh.geometry.dofmap[:ncell, :3]
        xg = msh.geometry.x[:, :2]
        a_, b_, c_ = xg[geo[:, 0]], xg[geo[:, 1]], xg[geo[:, 2]]
        area = 0.5 * np.abs((b_[:, 0] - a_[:, 0]) * (c_[:, 1] - a_[:, 1]) - (c_[:, 0] - a_[:, 0]) * (b_[:, 1] - a_[:, 1]))
        Q0 = fem.functionspace(msh, ("DG", 0))
        alpha0 = fem.Function(Q0)
        amax = float(area[ctag == 1].max())
        alpha0.x.array[np.asarray(Q0.dofmap.list).reshape(-1)[:ncell]] = (amax / area) ** chi
        Rext = alpha0 * ufl.inner(ufl.grad(u), ufl.grad(psi)) * dxf
    elif ext and ext_kind == "neohooke":
        # pseudo-solid mesh motion: a compressible neo-Hookean "material" in the fluid, P = mu (F - F^-T) + lambda
        # ln(J) F^-T (lambda = mu); its energy grows without bound as J -> 0, so a cell cannot fold - the harmonic
        # extension folded the cells at the flap's tip corners (re-entrant 270 degree corners of the fluid, where a
        # harmonic field's gradient is singular) at FSI2's tip deflection of ~6 cm
        chi = float(job.get("ext_chi", 0.0))
        Fm, Jm, Fmi = kin(u)
        Pm = (Fm - Fmi.T) + ufl.ln(Jm) * Fmi.T
        if chi > 0:
            geo = msh.geometry.dofmap[:ncell, :3]
            xg = msh.geometry.x[:, :2]
            a_, b_, c_ = xg[geo[:, 0]], xg[geo[:, 1]], xg[geo[:, 2]]
            area = 0.5 * np.abs((b_[:, 0] - a_[:, 0]) * (c_[:, 1] - a_[:, 1]) - (c_[:, 0] - a_[:, 0]) * (b_[:, 1] - a_[:, 1]))
            Q0 = fem.functionspace(msh, ("DG", 0))
            alpha0 = fem.Function(Q0)
            alpha0.x.array[np.asarray(Q0.dofmap.list).reshape(-1)[:ncell]] = (float(area[ctag == 1].max()) / area) ** chi
            Pm = alpha0 * Pm
        Rext = ufl.inner(Pm, ufl.grad(psi)) * dxf
    elif ext:                                                            # "inv_j": harmonic, stiffened by 1/J^q
        qj = float(job.get("ext_q", 1.0))
        Rext = J ** (-qj) * ufl.inner(ufl.grad(u), ufl.grad(psi)) * dxf
    if ext:
        Rext_form = fem.form(Rext)
        Jext_form = fem.form(ufl.derivative(Rext, w, dw))
    force_form = fem.form(Rforce) if fluid else None
    # smallest det F of the fluid mesh (at the cell corners and centre): the mesh motion's health (0 = a folded cell)
    J_expr = fem.Expression(J, np.array([[0.0, 0.0], [1.0, 0.0], [0.0, 1.0], [1 / 3, 1 / 3]]))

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
        if bih:
            hold(np.setdiff1d(dofs_cells(W.sub(3), so_cells), dofs_cells(W.sub(3), fl_cells)))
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
    row_perm = np.arange(ndof)
    if steady and solid:
        sv = dofs_cells(W.sub(0), so_cells)
        on = np.zeros(ndof, bool)
        on[sv] = True
        j = np.nonzero(on[map_v] & free[map_v] & free[map_u])[0]     # structure nodes, neither dof held
        row_perm[map_v[j]] = map_u[j]
        row_perm[map_u[j]] = map_v[j]
    eta_rows = stiff_rows = None
    if bih:
        # the same for the biharmonic pair in the fluid: the u-rows (test psi) hold Laplace(eta) - nothing on u's own
        # diagonal - and the eta-rows (test zeta) hold eta - Laplace(u): swapped, both diagonals are the stiffness
        # (only where the u-row is the extension's: fluid nodes off the interface, neither dof held)
        j = np.nonzero((emask[map_u] > 0) & free[map_u] & free[map_e])[0]
        row_perm[map_u[j]] = map_e[j]
        row_perm[map_e[j]] = map_u[j]
        stiff_rows = map_u[j]
    if np.array_equal(row_perm, np.arange(ndof)):
        row_perm = None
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

    stats = dict(factorizations=0, newton=0, t_factor=0.0, t_asm=0.0, t_solve=0.0, nnz_lu=0, last_nnz=0, last_tf=0.0)
    state = {"t": 0.0}
    lu = {"solve": None, "age": 0}

    def assemble(need_matrix):
        t0 = time.time()
        r = fem.assemble_vector(Rf_form).array.copy()
        if ext:
            r += emask * fem.assemble_vector(Rext_form).array
        r[bc_idx] = 0.0
        Am = None
        if need_matrix:
            if u_fr is not None:
                u_fr.x.array[:] = w.x.array[map_u]
            Am = fem.assemble_matrix(Jf_form).to_scipy().tocsr()
            if ext:
                Am = Am + Dmask @ fem.assemble_matrix(Jext_form).to_scipy().tocsr()
            # held dofs: row AND column out (their correction is zero), 1 on the diagonal - a held column that keeps
            # its stiffness / ALE entries under an identity row invites SuperLU to pivot off the diagonal (found on
            # the FSI2 matrix at t = 8.55 s: diagonal / column max down to 6e-7 on held columns)
            Am = (Dfree @ Am @ Dfree + Dheld).tocsr()
            if row_perm is not None:
                Am = Am[row_perm]
            if (kin_rows is not None and len(kin_rows)) or (eta_rows is not None and len(eta_rows)):
                nonlocal_scale(Am)
                Am = (sps.diags(row_scale) @ Am).tocsr()
        stats["t_asm"] += time.time() - t0
        return r, Am

    def nonlocal_scale(Am):
        """the row scale of the kinematic rows (set once, from the first matrix)"""
        nonlocal row_scale
        if row_scale is None:
            row_scale = np.ones(ndof)
            dgall = np.abs(Am.diagonal())
            if kin_rows is not None and len(kin_rows):
                c = 2.0 * theta * (lam_s + 2.0 * mu_s) / max(float(np.median(dgall[kin_rows])), 1e-300)
                row_scale[kin_rows] = c
                log(f"kinematic rows scaled by {c:.3g}")
            if eta_rows is not None and len(eta_rows):
                c2 = float(np.median(dgall[stiff_rows])) / max(float(np.median(dgall[eta_rows])), 1e-300)
                row_scale[eta_rows] = c2
                log(f"{len(eta_rows)} mesh-motion rows on the boundaries scaled by {c2:.3g}")

    def rhs(r):
        if row_perm is not None:
            r = r[row_perm]
        if row_scale is not None:
            r = row_scale * r
        return r

    def no_solution(tag):
        return f"FEniCSx found no solution at {tag}. " + (
            "The flow or the load is too strong for a steady state: choose Over time." if steady else
            "Halve the Time step; if that does not help, the flap moves too far for this study.")

    def newton(tag, tol=1e-9, max_it=40):
        """Solve R(w) = 0 for the current held values; returns the iteration count."""
        r, _ = assemble(False)
        r0 = max(np.linalg.norm(r), 1e-300)
        rn = r0
        fresh = False
        for it in range(1, max_it + 1):
            if lu["solve"] is None or lu.get("bad"):
                _r, Am = assemble(True)
                if os.environ.get("FLUTTER_DUMP") and state["t"] >= float(os.environ.get("FLUTTER_DUMP_AT", "0")) and \
                        stats["factorizations"] + 1 >= int(os.environ.get("FLUTTER_DUMP_N", "1")):
                    # development: the matrix (of the first factorisation at or after FLUTTER_DUMP_AT s)
                    sps.save_npz(os.environ["FLUTTER_DUMP"], Am.tocsr())
                    np.savez(os.environ["FLUTTER_DUMP"] + ".info.npz", r=r, free=free, map_v=map_v, map_u=map_u,
                             map_p=map_p, so_v=dofs_cells(W.sub(0), so_cells), so_u=dofs_cells(W.sub(1), so_cells),
                             fl_u=dofs_cells(W.sub(1), fl_cells),
                             map_e=map_e if map_e is not None else np.zeros(0, np.int64),
                             row_perm=row_perm if row_perm is not None else np.arange(ndof),
                             row_scale=row_scale if row_scale is not None else np.ones(ndof))
                    raise SystemExit("matrix dumped")
                t0 = time.time()
                lu["solve"] = None                              # the old factors go before the new are made
                lu["solve"] = factorize(Am)
                tf = time.time() - t0
                stats["t_factor"] += tf
                stats["factorizations"] += 1
                stats["nnz_lu"] = max(stats["nnz_lu"], lu["solve"].nnz)
                stats["last_nnz"], stats["last_tf"] = lu["solve"].nnz, tf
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
                log(f"{tag}: Newton diverged (residual not finite)")
                stop(no_solution(tag))
            ratio = rn_new / max(rn, 1e-300)
            r, rn = r_new, rn_new
            step = np.abs(dx_).max()
            scale = max(np.abs(w.x.array).max(), 1e-300)
            if rn <= tol * r0 or rn < 1e-12 or step <= 1e-11 * scale:
                return it
            # contracting slowly: a fresh Jacobian next. A factorisation costs as much as ~10 iterations with the
            # old one (level 1: 0.5 s against 0.05 s), so an old Jacobian that still halves the residual is kept.
            if ratio > 0.5 or (it >= 8 and ratio > 0.2):
                lu["bad"] = True
        log(f"{tag}: Newton did not converge in {max_it} iterations (residual {rn / r0:.2e} of its start)")
        stop(no_solution(tag))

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

    def squeezed():
        """(smallest det F of the flow mesh, where): 1 = its cells as they were, 0 = one folded flat"""
        jv = np.asarray(J_expr.eval(msh, fl_cells)).reshape(len(fl_cells), -1).min(axis=1)
        i = int(np.argmin(jv))
        cg = msh.geometry.x[msh.geometry.dofmap[fl_cells[i], :3], :2].mean(axis=0)
        return float(jv[i]), f"@({cg[0]:.3f},{cg[1]:.3f}) "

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
            nit = newton(f"{100 * s_:g} % of the load")
            log(f"PROGRESS load {s_:g}: {nit} Newton iterations, {stats['factorizations']} factorisations "
                f"(last {stats['last_nnz'] / 1e6:.1f} M entries, {stats['last_tf']:.1f} s)")
        if mode == "fsi":
            check_mesh(squeezed()[0], "the full flow")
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
        ck_path = os.path.splitext(out_path)[0] + "_checkpoint.npz"
        ck_every = int(job.get("checkpoint_every", 100))
        n_first, w_prev = 1, w0.x.array.copy()
        if job.get("restart") and os.path.isfile(ck_path):
            # go on from the last checkpoint (a long run that was interrupted): its state and its records
            ck = np.load(ck_path)
            w.x.array[:], w0.x.array[:], w_prev = ck["w"], ck["w0"], ck["w_prev"].copy()
            n_first = int(ck["n"]) + 1
            rows = np.atleast_2d(ck["series"])
            with open(csv_path, "w", encoding="utf-8") as fh:
                fh.write("t,ux,uy,drag,lift,newton\n")
            for row in rows:
                emit(dict(t=row[0], ux=row[1], uy=row[2], drag=row[3], lift=row[4]), int(row[5]))
            log(f"PROGRESS restarted at t={(n_first - 1) * dt:.5g} s from {os.path.basename(ck_path)}")
        n_done, jleast = 0, 1.0
        nits = [s_.get("nit", 0) for s_ in series]
        for n in range(n_first, n_steps + 1):
            t = n * dt
            state["t"] = t
            # predictor: the last two steps extrapolated
            if n > 2:
                w.x.array[:] = 2.0 * w0.x.array - w_prev
            w_prev = w0.x.array.copy()
            set_held(t)
            nit = newton(f"t = {t:.5g} s")
            rec = record(t)
            emit(rec, nit)
            nits.append(nit)
            w0.x.array[:] = w.x.array
            n_done += 1
            jmin, jwhere = squeezed() if mode == "fsi" else (1.0, "")
            jleast = min(jleast, jmin)
            check_mesh(jmin, f"t = {t:.4g} s")
            if t >= frame_from - 1e-12 and (n % frame_every == 0 or n == n_steps):
                frame(t)
            if ck_every > 0 and n % ck_every == 0:
                arr = np.array([[s_["t"], s_["ux"], s_["uy"], s_["drag"], s_["lift"], k_]
                                for s_, k_ in zip(series, nits)])
                np.savez(ck_path + ".tmp.npz", w=w.x.array, w0=w0.x.array, w_prev=w_prev, n=n, series=arr)
                os.replace(ck_path + ".tmp.npz", ck_path)
            if n % report == 0 or n == n_steps:
                el = time.time() - t_wall
                log(f"PROGRESS t={t:.5g} of {t_end:g} s ({n}/{n_steps}) ux={rec['ux']:.4e} uy={rec['uy']:.4e} "
                    f"drag={rec['drag']:.5g} lift={rec['lift']:.5g} newton={nit} factorizations="
                    f"{stats['factorizations']} (last {stats['last_nnz'] / 1e6:.1f} M entries, {stats['last_tf']:.1f} s) "
                    f"minJ={jmin:.3f} {jwhere}"
                    f"elapsed={el:.0f}s eta={el / n_done * (n_steps - n):.0f}s")
    np.savez_compressed(os.path.splitext(out_path)[0] + "_frames.npz", t=np.asarray(frames["t"]),
                        u=np.asarray(frames["u"]), vmag=np.asarray(frames["vmag"]))
    wall = time.time() - t_start
    info = dict(cells=int(ncell), fluid_cells=int(len(fl_cells)), flap_cells=int(len(so_cells)), nodes=int(len(X)),
                unknowns=int(ndof), steps=len(series), theta=theta, wall_s=wall, **stats)
    if not steady:
        info["smallest_cell"] = jleast               # smallest det F of the flow mesh over the run (1 = not squeezed)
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
