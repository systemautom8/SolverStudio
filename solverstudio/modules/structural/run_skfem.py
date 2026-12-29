"""scikit-fem adapter: static, frequency, linear buckling, steady thermal (quadratic tetrahedra).

Independent of the other adapters: scikit-fem builds its own P2 element on the corner nodes of the
mesh, with curved edges through the mesh's mid-side nodes (curved, below), assembles with its own
quadrature and applies loads with its own facet integration. Mid-node results are taken from
scikit-fem's edge degrees of freedom.

    python -m solverstudio.modules.structural.run_skfem job.json
"""
from __future__ import annotations

import os
import sys

import numpy as np

from .common import load_job, throughput
from .model import mm_units, element_materials

# Above this many free unknowns the static solve uses conjugate gradients instead of SciPy's SuperLU: SuperLU's
# fill-in on 3D quadratic meshes grows far faster than the model (a 240,000-unknown box needed more than 17 GB and the
# curved-crack benchmark was stopped by the PC for memory, 2026-12-09). CG with a 3 x 3 nodal block-Jacobi
# preconditioner gave the same answer to 1e-10 on a 57,000-unknown test in 3 s with 0.06 GB (SuperLU: 74 s, 2 GB).
CG_ABOVE = 60000
CG_RTOL = 1e-10
# Iterations before multigrid takes over: fine elements around a small feature in a large part need tens of thousands
# (143,000 unknowns: 818 s; 325,000: not solved in 50,000 iterations, tests/bench_auto_mesh.py SMALL, 2026-12-28).
CG_FIRST = 3000


def _block_jacobi(A, groups):
    """Inverse of the 3 x 3 diagonal blocks of A (one block per node: the dofs sharing a group id)."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    order = np.argsort(groups, kind="stable")
    n = len(order)
    if n % 3 or not (np.bincount(np.unique(groups[order], return_inverse=True)[1]) == 3).all():
        d = A.diagonal()
        return spla.LinearOperator(A.shape, matvec=lambda r: r / d)
    P = sp.csr_matrix((np.ones(n), (np.arange(n), order)), shape=(n, n))
    Ap = (P @ A @ P.T).tocsr()
    i = np.arange(0, n, 3)
    blocks = np.zeros((len(i), 3, 3))
    for a in range(3):
        for c in range(3):
            blocks[:, a, c] = np.asarray(Ap[i + a, i + c]).ravel()
    Binv = sp.block_diag([sp.csr_matrix(x) for x in np.linalg.inv(blocks)], format="csr")
    return spla.LinearOperator(A.shape, matvec=lambda r: P.T @ (Binv @ (P @ r)))


def _multigrid_cg(b, K, f, I, x0=None, maxiter=3000):
    """(u, converged) of K u = f with only the dofs I free: conjugate gradients with pyamg's smoothed aggregation, which is
    given the six movements of a rigid body (without the rotations a slender part needs 50 times the iterations). The
    held dofs stay in the matrix as rows of their own, so that every node keeps its 3 x 3 block."""
    import pyamg
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    dofs = [np.atleast_2d(a) for a in (getattr(b, "nodal_dofs", None), getattr(b, "edge_dofs", None))
            if a is not None and np.size(a)]
    if any(a.shape[0] != 3 for a in dofs) or sum(a.size for a in dofs) != b.N:
        return None, False
    order = np.concatenate([a.T.ravel() for a in dofs])                      # node by node: x, y, z
    free = np.zeros(b.N)
    free[I] = 1.0
    S = sp.diags(free)
    A = S @ K @ S + sp.diags((1.0 - free) * float(np.mean(np.abs(K.diagonal()))))
    A = sp.csr_matrix(A)[order][:, order]
    X = b.doflocs[:, order[0::3]]
    X = (X - X.mean(axis=1, keepdims=True)) / max(float(np.ptp(X, axis=1).max()), 1e-300)
    B = np.zeros((b.N, 6))
    for c in range(3):
        B[c::3, c] = 1.0
    B[1::3, 3], B[2::3, 3] = -X[2], X[1]
    B[0::3, 4], B[2::3, 4] = X[2], -X[0]
    B[0::3, 5], B[1::3, 5] = -X[1], X[0]
    B *= free[order][:, None]
    rhs = (f * free)[order]
    ml = pyamg.smoothed_aggregation_solver(A.tobsr((3, 3)), B=B, max_coarse=300)
    x, info = spla.cg(A, rhs, x0=None if x0 is None else (x0 * free)[order], rtol=CG_RTOL, maxiter=maxiter, M=ml.aspreconditioner())
    u = np.zeros(b.N)
    u[order] = x * free[order]
    return u, info == 0 and bool(np.linalg.norm(A @ x - rhs) <= 10 * CG_RTOL * np.linalg.norm(rhs))


def solve_static(fe, b, K, f, D):
    """K u = f with the dofs D held at zero. Direct solve for small models; above CG_ABOVE free unknowns preconditioned CG,
    then multigrid where that is slow, then (not too large a model) the direct solve."""
    import scipy.sparse.linalg as spla
    I = b.complement_dofs(D)
    if len(I) <= CG_ABOVE:
        return fe.solve(*fe.condense(K, f, D=D))
    A = K[I][:, I].tocsr()
    rhs = f[I]
    grp = np.full(b.N, -1)
    for arr in (getattr(b, "nodal_dofs", None), getattr(b, "edge_dofs", None)):
        if arr is not None and np.size(arr):
            arr = np.atleast_2d(arr)
            for j in range(arr.shape[1]):
                grp[arr[:, j]] = arr[0, j]
    u = np.zeros(b.N)
    if not np.any(rhs):
        return u
    x, info = spla.cg(A, rhs, rtol=CG_RTOL, maxiter=CG_FIRST, M=_block_jacobi(A, grp[I]))
    if info != 0 or np.linalg.norm(A @ x - rhs) > 10 * CG_RTOL * np.linalg.norm(rhs):
        u[I] = x
        try:
            um, good = _multigrid_cg(b, K, f, I, u)
        except (ImportError, MemoryError, ValueError, ArithmeticError) as e:
            um, good = None, False
            print(f"scikit-fem: no multigrid ({type(e).__name__}: {e})", flush=True)
        if good:
            print(f"scikit-fem: solved by multigrid ({len(I):,} unknowns)", flush=True)
            return um
        if len(I) > 4 * CG_ABOVE:
            raise RuntimeError(f"scikit-fem: the iterative solve did not converge ({info}) and the model is too "
                               f"large for the direct solver ({len(I):,} unknowns)")
        print(f"scikit-fem: CG did not converge ({info}); direct solve", flush=True)
        return fe.solve(*fe.condense(K, f, D=D))
    u[I] = x
    return u


def smooth_fraction(T, ts, rng, on):
    """Liquid fraction and its slope: a smooth (C1) step from the solidus to the liquidus, x^2 (3 - 2 x) with
    x = (T - Ts) / (Tl - Ts) - its integral is exactly 1, so the whole latent heat is taken across the range (COMSOL
    smooths its phase-change step the same way; a kinked step made Newton stall)."""
    x = np.clip((T - ts) / rng, 0.0, 1.0)
    F = np.where(on, x * x * (3.0 - 2.0 * x), 0.0)
    dF = np.where(on, 6.0 * x * (1.0 - x) / rng, 0.0)
    return F, dF


def _spd_heat_solve(A, rhs):
    """A x = rhs, A symmetric positive definite and dominated by the heat capacity (a time step): conjugate gradients
    with the diagonal as the preconditioner, to 1e-11 of the right-hand side - checked on the true residual; a direct
    factorisation when that is not reached. Same answer as the factorisation (weld plate, 26,482 nodes, 384 Newton
    iterations: temperatures within 2e-12 degC), 878 s -> 105 s for the whole history."""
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


def _newton_heat_step(C, lat, ts, rng, on, Kt, f, D, Tval, T_old, dt, step, its, depth=0):
    """One backward-Euler step of  C (T - T_old) / dt + lat (F(T) - F(T_old)) / dt + Kt T = f  by Newton's method
    on T (symmetric Jacobian C / dt + lat F'(T) / dt + Kt) with a backtracking line search; when it does not
    converge in 30 iterations the step is split in two (down to 1/64 of it). At convergence the latent heat taken is
    exactly lat (F(T) - F(T_old)): energy is conserved. Returns T."""
    import scipy.sparse as sp
    N = len(C)
    held = np.asarray(D, np.int64)
    free = np.setdiff1d(np.arange(N), held)
    F0, _ = smooth_fraction(T_old, ts, rng, on)
    Kff = Kt[free][:, free].tocsr()

    def resid(T):
        F, dF = smooth_fraction(T, ts, rng, on)
        return (C * (T - T_old) / dt + lat * (F - F0) / dt + Kt @ T - f)[free], dF
    T = T_old.copy()
    T[held] = Tval[held]
    R, dF = resid(T)
    r_ref = max(float(np.linalg.norm(R)), 1e-30)
    ok = False
    for it in range(30):
        J = (sp.diags((C[free] + lat[free] * dF[free]) / dt) + Kff).tocsc()
        dT = _spd_heat_solve(J, -R)
        a, r0 = 1.0, float(np.linalg.norm(R))
        for _ls in range(25):
            Tn = T.copy()
            Tn[free] = T[free] + a * dT
            Rn, dFn = resid(Tn)
            if float(np.linalg.norm(Rn)) <= (1.0 - 1e-4 * a) * r0:
                break
            a *= 0.5
        T, R, dF = Tn, Rn, dFn
        its.append(1)
        if float(np.max(np.abs(a * dT))) < 1e-6 and float(np.linalg.norm(R)) < 1e-6 * r_ref:
            ok = True
            break
    if ok:
        return T
    if depth >= 6:
        raise RuntimeError(f"scikit-fem: the melting iterations did not converge in time step {step}, even in "
                           f"1/64 steps (residual {float(np.linalg.norm(R)):.2e} W)")
    half = _newton_heat_step(C, lat, ts, rng, on, Kt, f, D, Tval, T_old, dt / 2, step, its, depth + 1)
    return _newton_heat_step(C, lat, ts, rng, on, Kt, f, D, Tval, half, dt / 2, step, its, depth + 1)


_SUB8 = ((0, 4, 6, 7), (1, 5, 4, 8), (2, 6, 5, 9), (3, 7, 8, 9),            # corner tets
         (4, 9, 5, 6), (4, 9, 6, 7), (4, 9, 7, 8), (4, 9, 8, 5))            # the inner octahedron, cut on 4-9
_SUB4 = ((0, 3, 5), (1, 4, 3), (2, 5, 4), (3, 4, 5))                         # a 6-node triangle as 4


def thermal_phase_change(fe, st, mesh, mat_e):
    """Transient conduction with melting / solidification on LINEAR tetrahedra with lumped capacity and latent heat:
    each 10-node tet is cut into 8 linear ones through its mid-side nodes (the same nodes - no loss of resolution).
    Linear elements with lumped capacity give a monotone system, which the enthalpy iteration needs: on quadratic
    tets (not monotone) the liquid fraction oscillated at the front (2026-12-10). Returns the result arrays at every
    node of `mesh`: temp, frames, times, liquid, liquid_frames, heat."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    from skfem.helpers import dot, grad
    from .common import face_tri6
    P = np.asarray(mesh.nodes, float)
    if mesh.tets.shape[1] == 10:
        T4 = np.concatenate([mesh.tets[:, list(s)] for s in _SUB8])
        parent = np.tile(np.arange(len(mesh.tets)), len(_SUB8))
    else:
        T4, parent = mesh.tets[:, :4].copy(), np.arange(len(mesh.tets))
    X = P[T4]
    neg = np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0])) < 0
    T4[neg] = T4[neg][:, [0, 2, 1, 3]]
    mr = fe.MeshTet(np.ascontiguousarray(P.T), np.ascontiguousarray(T4.T))
    b = fe.Basis(mr, fe.ElementTetP1())
    b0 = b.with_element(fe.ElementTetP0())
    N = len(P)

    @fe.BilinearForm
    def cond(u, v, w):
        return w["k"] * dot(grad(u), grad(v))

    @fe.LinearForm
    def lumped(v, w):                                    # row sums of the P1 mass matrix: int c phi_i  (> 0)
        return w["c"] * v
    K = cond.assemble(b, k=b0.interpolate(mat_e["k"][parent]))
    C = lumped.assemble(b, c=b0.interpolate(mat_e["dens"][parent] * mat_e["cp"][parent] * 1e-9))        # J / K per node
    has = np.isfinite(mat_e["L"][parent])
    lat = lumped.assemble(b, c=b0.interpolate(np.where(has, mat_e["dens"][parent] * np.nan_to_num(
        mat_e["L"][parent]) * 1e-9, 0.0)))                                                 # J per unit fraction
    w = lumped.assemble(b, c=b0.interpolate(has.astype(float)))
    on = w > 1e-300
    ts = np.where(on, lumped.assemble(b, c=b0.interpolate(np.where(has, np.nan_to_num(mat_e["Ts"][parent]), 0.0)))
                  / np.where(on, w, 1.0), 0.0)
    tl = np.where(on, lumped.assemble(b, c=b0.interpolate(np.where(has, np.nan_to_num(mat_e["Tl"][parent]), 0.0)))
                  / np.where(on, w, 1.0), 1.0)
    rng = np.maximum(tl - ts, 1e-9)

    def F(T):
        return smooth_fraction(T, ts, rng, on)[0]
    f = np.zeros(N)
    rob = sp.csr_matrix((N, N))
    D, Tval, groups = [], np.zeros(N), []
    for ld in st.loads:
        tri = face_tri6(mesh, ld.faces)
        t3 = np.concatenate([tri[:, list(s)] for s in _SUB4]) if tri.shape[1] == 6 else tri
        a = 0.5 * np.linalg.norm(np.cross(P[t3[:, 1]] - P[t3[:, 0]], P[t3[:, 2]] - P[t3[:, 0]]), axis=1)
        if ld.kind == "temperature":
            ids = np.unique(tri)
            D.append(ids)
            groups.append(ids)
            Tval[ids] = ld.value
        elif ld.kind == "heat_flux":
            q = ld.value / a.sum()                                         # W / mm^2
            np.add.at(f, t3.ravel(), np.repeat(q * a / 3.0, 3))
        elif ld.kind == "convection":
            h = ld.value * 1e-6                                            # W / (mm^2 K)
            loc = np.array([[2, 1, 1], [1, 2, 1], [1, 1, 2]], float) / 12.0
            rows = np.repeat(t3, 3, axis=1).ravel()
            cols = np.tile(t3, (1, 3)).ravel()
            vals = (h * a)[:, None] * loc.ravel()[None, :]
            rob = rob + sp.csr_matrix((vals.ravel(), (rows, cols)), shape=(N, N))
            np.add.at(f, t3.ravel(), np.repeat(h * ld.value2 * a / 3.0, 3))
    if st.heat_source:                                     # nodal volumetric source W / mm^3
        f += np.asarray(st.heat_source, float) * lumped.assemble(b, c=b0.interpolate(np.ones(len(T4))))
    D = np.unique(np.concatenate(D)) if D else np.array([], np.int64)
    Kt = (K + rob).tocsr()
    n = max(int(st.n_steps), 1)
    dt = st.t_end / n
    # (each step's Newton iteration factorises its own Jacobian: no factorisation of C/dt + K here)
    T = np.full(N, float(st.t_init))
    T[D] = Tval[D]
    fl = F(T)
    its = []
    every = max(n // 60, 1)
    frames, lfr, times = [T.copy()], [fl.copy()], [0.0]
    for k in range(1, n + 1):
        T = _newton_heat_step(C, lat, ts, rng, on, Kt, f, D, Tval, T, dt, k, its)
        fl = F(T)
        if k % every == 0 or k == n:
            frames.append(T.copy())
            lfr.append(fl.copy())
            times.append(k * dt)
    print(f"phase change (linear tets, lumped capacity, Newton on T): {n} steps, {len(its)} Newton iterations "
          f"({len(its) / n:.1f} per step, steps split when needed)", flush=True)
    out = {"temp": T, "frames": np.array(frames), "times": np.array(times), "liquid": fl,
           "liquid_frames": np.array(lfr)}
    if len(D):
        r = Kt @ T - f
        flows = [float(r[g].sum()) for g in groups]
        out["heat"] = throughput(flows)         # (entering, or leaving when every held face is a sink)
    return out


def creep_steps(fe, st, b, K, f, D, lam_e, mu_e, to_nodes):
    """Norton creep under a load held from t = 0: creep strain rate (3/2) A q^n t^m s / q (q = von Mises stress,
    s = deviatoric stress; A per hour with MPa, time in hours). Written independently of CalculiX:
      * per quadrature point an implicit (backward Euler) update: q + 3 G A dt' q^n = q_trial, dt' = the exact
        time-hardening increment (t1^(m+1) - t0^(m+1)) / (m + 1);
      * equilibrium by Newton's method with the update's consistent tangent
        K 1x1 + 2 G theta 1_dev - 2 G (theta - dq/dq_trial) N x N   (theta = q / q_trial, N the unit deviator);
      * time steps set for accuracy: the von Mises stress may change by at most 5 % of its largest value per step
        (steps double while it changes by less than 1.25 %), at most 1/20 of the time asked. Halved 2026-12-25: a
        creeping beam's deflection was up to 1.0 % low on its way at n 11.8 with 10 %, 0.6 % with 5 %;
      * the element matrices are products of the shape functions' gradients, set up once (2026-12-25; scikit-fem's
        form assembler built all 900 entries of every element anew at each Newton pass), and the equations are solved
        by conjugate gradients with an earlier tangent's factors, factored anew when that takes more than 30 rounds.
    Returns the frames (displacements at up to ~60 times), times (h), the final von Mises stress and equivalent creep
    strain at the nodes, and the von Mises stress as the loads go on (vm0, elastic)."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    from .creep import step_factor
    A, n, m = float(st.creep_A), float(st.creep_n), float(getattr(st, "creep_m", 0.0))
    t_end = float(st.creep_hours)
    most = 0.05 * step_factor()                                         # change of the stress per step
    nel, nq = b.nelems, len(b.W)
    G = np.repeat(mu_e[:, None], nq, axis=1)
    kb = np.repeat((lam_e + 2.0 * mu_e / 3.0)[:, None], nq, axis=1)
    I = b.complement_dofs(D)
    E3 = np.eye(3)[:, :, None, None]
    # gradients of the shape functions (element, point, function, direction); a vector element's local unknown 3 a + i
    # is component i of function a
    nb = b.Nbfun // 3
    grad_ = np.empty((nel, nq, nb, 3))
    for a in range(nb):
        grad_[:, :, a, :] = np.moveaxis(np.asarray(b.basis[3 * a][0].grad)[0], 0, -1)
    wq, ed = np.asarray(b.dx), np.asarray(b.element_dofs).T                 # weights; (element, local unknown)
    nI = len(I)
    free = np.full(b.N, -1)
    free[I] = np.arange(nI)
    blocks = [slice(k, k + 2048) for k in range(0, nel, 2048)]              # elements at a time: keeps the memory small

    def entries(e):
        loc = free[ed[e]].astype(np.int64)
        r_, c_ = np.broadcast_arrays(loc[:, :, None], loc[:, None, :])
        return c_ * nI + r_, (r_ >= 0) & (c_ >= 0)
    key = np.unique(np.concatenate([np.unique(k_[ok_]) for k_, ok_ in map(entries, blocks)]))
    ptr = np.searchsorted(key, np.arange(nI + 1, dtype=np.int64) * nI).astype(np.int32)
    row = (key % nI).astype(np.int32)
    slots = []                                                        # where each element entry goes in the matrix
    for e in blocks:
        k_, ok_ = entries(e)
        slots.append((np.searchsorted(key, k_[ok_]).astype(np.int32), ok_))

    def tangent(th1, th2, N):
        """Tangent stiffness of the free unknowns: lam v_k,k u_l,l + mu (u_i,j + u_j,i) v_i,j - c (N:e(u)) (N:e(v))."""
        data = np.zeros(len(key))
        for e, (slot, ok_) in zip(blocks, slots):
            ge, we = grad_[e], wq[e]
            ne = len(ge)
            X, mu = ge.reshape(ne, nq, 3 * nb), G[e] * th1[e] * we
            Ke = np.matmul(X.transpose(0, 2, 1), X * ((kb[e] * we - 2.0 * mu / 3.0)[:, :, None]))
            M = np.matmul(X.transpose(0, 2, 1), X * mu[:, :, None]).reshape(ne, nb, 3, nb, 3)
            Ke += M.transpose(0, 1, 4, 3, 2).reshape(ne, 3 * nb, 3 * nb)
            tr = np.einsum("eakbk->eab", M)
            for i in range(3):
                Ke[:, i::3, i::3] += tr
            H = np.matmul(ge, np.moveaxis(N[:, :, e], (0, 1), (2, 3))).reshape(ne, nq, 3 * nb)
            Ke -= np.matmul(H.transpose(0, 2, 1), H * ((2.0 * G[e] * th2[e] * we)[:, :, None]))
            data += np.bincount(slot, weights=Ke[ok_], minlength=len(key))
        return sp.csc_matrix((data, row, ptr), shape=(nI, nI))

    def fint(sig):
        re = np.matmul(grad_, np.moveaxis(sig * wq, (0, 1), (3, 2))).sum(axis=1).reshape(nel, 3 * nb)
        return np.bincount(ed.ravel(), weights=re.ravel(), minlength=b.N)

    def factor(M_):
        return spla.splu(M_, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))

    def strain(u):
        g = np.matmul(u[ed].reshape(nel, 1, nb, 3).transpose(0, 1, 3, 2), grad_)     # (element, point, 3, 3)
        g = np.moveaxis(g, (2, 3), (0, 1))
        return 0.5 * (g + np.swapaxes(g, 0, 1))

    def local(eps, ec, dtp):
        """The implicit update at every point: stress, new creep strain, creep strain increment, tangent fields."""
        ee = eps - ec
        tr = ee[0, 0] + ee[1, 1] + ee[2, 2]
        s_tr = 2.0 * G * (ee - E3 * (tr / 3.0))
        q_tr = np.sqrt(1.5 * np.einsum("ijen,ijen->en", s_tr, s_tr))
        c = 3.0 * G * A * dtp
        q = q_tr.copy()
        for _ in range(60):                                             # q + c q^n = q_trial (monotone, Newton)
            fq = q + c * q ** n - q_tr
            dq = fq / (1.0 + c * n * np.maximum(q, 1e-300) ** (n - 1.0))
            q = np.maximum(q - dq, 0.5 * q)
            if np.max(np.abs(dq)) <= 1e-13 * max(float(np.max(q_tr)), 1e-30):
                break
        safe = np.maximum(q_tr, 1e-300)
        theta = np.where(q_tr > 0, q / safe, 1.0)
        dqdq = 1.0 / (1.0 + c * n * np.maximum(q, 1e-300) ** (n - 1.0))
        dg = A * dtp * q ** n
        sig = s_tr * theta + E3 * (kb * tr)
        N = s_tr / np.sqrt(np.maximum(np.einsum("ijen,ijen->en", s_tr, s_tr), 1e-300))
        ec_new = ec + s_tr * np.where(q_tr > 0, 1.5 * dg / safe, 0.0)
        return sig, ec_new, dg, theta, theta - dqdq, N, q

    fn = float(np.linalg.norm(f[I])) or 1.0
    ec = np.zeros((3, 3, nel, nq))
    eeq = np.zeros((nel, nq))
    u = np.zeros(b.N)
    lu = factor(K[I][:, I].tocsc())
    u[I] = lu.solve(f[I])                                               # the load goes on: elastic
    _sg, _e, _d, _t1, _t2, _N, q_old = local(strain(u), ec, 0.0)
    q_start = q_old
    t, steps, its_total, facts = 0.0, 0, 0, 1
    frames, times = [to_nodes(b, u, 3)], [0.0]
    out_t = list(np.linspace(t_end / 60.0, t_end, 60))
    q0 = float(np.max(q_old)) or 1.0
    beta = 3.0 * float(np.max(G)) * A * n * q0 ** (n - 1.0)
    dt = min(t_end / 100.0, most / max(beta, 1e-300))
    if m != 0:                                                          # rate ~ t^m: start well inside the run
        dt = min(dt, t_end * 1e-4)
    while t < t_end * (1 - 1e-12):
        dt = min(dt, t_end - t)
        t1 = t + dt
        dtp = (t1 ** (m + 1) - t ** (m + 1)) / (m + 1)
        u_it = u.copy()
        ok = False
        for it in range(40):
            sig, ec_new, dg, th1, th2, N, q = local(strain(u_it), ec, dtp)
            r = f - fint(sig)
            rn = float(np.linalg.norm(r[I]))
            if rn <= 1e-10 * fn:
                ok = True
                break
            Kt = tangent(th1, th2, N)
            du, short = spla.cg(Kt, r[I], rtol=1e-6, atol=0.0, maxiter=30,
                                M=spla.LinearOperator(Kt.shape, matvec=lu.solve))
            if short:
                lu = factor(Kt)
                facts += 1
                du = lu.solve(r[I])
            u_it[I] += du
            if float(np.linalg.norm(du)) <= 1e-12 * max(float(np.linalg.norm(u_it)), 1e-300):
                sig, ec_new, dg, th1, th2, N, q = local(strain(u_it), ec, dtp)
                ok = True
                break
        its_total += it + 1
        change = float(np.max(np.abs(q - q_old))) / max(float(np.max(q_old)), 1e-300)
        if not ok or change > most:                                     # redo the step at half the size
            dt *= 0.5
            if dt < t_end * 1e-14:
                raise SystemExit("creep: the time step became too small")
            continue
        u, ec, t, q_old = u_it, ec_new, t1, q
        eeq += dg
        steps += 1
        if t >= out_t[0] * (1 - 1e-9) or t >= t_end * (1 - 1e-12):
            frames.append(to_nodes(b, u, 3))
            times.append(t)
            while out_t and out_t[0] <= t * (1 + 1e-9):
                out_t.pop(0)
        grow = 2.0 if change < most / 4 else (1.0 if change < most / 2 else 0.6)
        dt = min(dt * grow, t_end / 20.0)
    print(f"creep: {steps} steps, {its_total} Newton passes, {facts} factorisations")
    bs = b.with_element(fe.ElementTetP2())
    vm, ce, v0 = (np.ravel(to_nodes(bs, x, 1)) for x in p2_projection(fe, bs, q_old, eeq, q_start))
    return dict(disp=frames[-1], frames=np.array(frames), times=np.array(times), vm=vm, ceeq=ce, vm0=v0)


def p2_projection(fe, bs, *fields_q):
    """Values at the quadrature points of the scalar P2 basis bs -> P2 dof vectors, one per field: L2 projection with
    the consistent mass matrix (exact for quadratic fields). The row-sum quotient int g phi_i / int phi_i used before
    is no average for P2 - the corner functions integrate to a negative number - and the values came out low at the
    surface (review 2026-12-24: 0.83 - 0.96 instead of 1 for g = x on a unit cube). The mass matrix is well
    conditioned: conjugate gradients with its diagonal, a factorisation if they do not converge."""
    import scipy.sparse as sps
    import scipy.sparse.linalg as spla

    @fe.LinearForm
    def proj(v, w):
        return w["g"] * v

    @fe.BilinearForm
    def pmass(u, v, w):
        return u * v
    Mp = pmass.assemble(bs).tocsr()
    pre = sps.diags(1.0 / Mp.diagonal())
    out, lu = [], None
    for g in fields_q:
        rhs = proj.assemble(bs, g=g)
        x, info = spla.cg(Mp, rhs, rtol=1e-12, atol=0.0, maxiter=5000, M=pre)
        if info != 0 or float(np.linalg.norm(Mp @ x - rhs)) > 1e-10 * max(float(np.linalg.norm(rhs)), 1e-300):
            if lu is None:
                lu = spla.splu(Mp.tocsc())
            x = lu.solve(rhs)
        out.append(x)
    return out


def harmonic_response(fe, st, mesh, b, K, f, D, rhof, to_nodes, cmap):
    """Steady-state harmonic response by modal superposition with modal damping (structural/harmonic.py), from
    scikit-fem's own modes: shift-invert Lanczos (ARPACK, K factorised once) on K, M with the fixtures' dofs removed,
    every mode scaled to phi^T M phi = 1, generalised forces phi^T f, and
        u(Omega) = sum_i phi_i (phi_i^T f) / (w_i^2 - Omega^2 + 2 i zeta w_i Omega)
    at every sweep point, the peak refined on that sum, the whole field at the peak; the random response integrates
    the same transfer function. Returns the result arrays (harmonic.RESULT_KEYS and freqs)."""
    import scipy.sparse.linalg as spla
    from skfem.helpers import dot
    from . import harmonic as hm
    from .model import dyn_probe_node

    @fe.BilinearForm
    def mass(u, v, w):
        return w["rho"] * dot(u, v)
    M = mass.assemble(b, rho=rhof)
    I = b.complement_dofs(D)
    Kc, Mc = K[I][:, I].tocsc(), M[I][:, I].tocsc()
    try:
        lu = spla.splu(Kc)
    except RuntimeError as e:
        raise SystemExit("scikit-fem: the stiffness matrix is singular - the fixtures must stop every rigid-body "
                         "motion of the part") from e
    opinv = spla.LinearOperator(Kc.shape, matvec=lu.solve, dtype=float)
    fixed, _cut, _lo, hi = hm.mode_rule(st)
    k = fixed or 20
    while True:
        k = max(1, min(k, len(I) - 2))
        lam, V = spla.eigsh(Kc, k=k, M=Mc, sigma=0.0, which="LM", OPinv=opinv)
        o = np.argsort(lam)
        lam, V = lam[o], V[:, o]
        fr = np.sqrt(np.maximum(lam, 0.0)) / (2 * np.pi)
        n, more = hm.modes_to_use(fr, st)
        if not more or k >= min(fixed or hi, len(I) - 2):
            break
        k = min(2 * k, hi)
    lam, V, fr = lam[:n], V[:, :n], fr[:n]
    V = V / np.sqrt(np.einsum("ij,ij->j", V, Mc @ V))              # mass-normalised: phi^T M phi = 1
    w = np.sqrt(np.maximum(lam, 0.0))
    gam = V.T @ f[I]                                                 # generalised forces
    probe = dyn_probe_node(st, mesh)                                 # a corner node: scikit-fem vertex dofs
    row = -np.ones(b.N, np.int64)
    row[I] = np.arange(len(I))
    php = np.zeros((n, 3))
    for c in range(3):
        j = row[b.nodal_dofs[c][cmap[probe]]]
        if j >= 0:
            php[:, c] = V[j, :]
    z = float(st.harm_zeta)

    def H(fq):
        om = 2 * np.pi * np.asarray(fq, float)[:, None]
        return (gam[None, :] / (w[None, :] ** 2 - om ** 2 + 2j * z * w[None, :] * om)) @ php

    g = hm.grid(st, fr)
    fpk, apk = hm.peak_refine(H, g, hm.amplitude(H(g)))
    g = np.unique(np.append(g, fpk))
    om = 2 * np.pi * fpk
    x = np.zeros(b.N, complex)
    x[I] = V @ (gam / (w ** 2 - om ** 2 + 2j * z * w * om))
    field = to_nodes(b, x.real, 3) + 1j * to_nodes(b, x.imag, 3)
    out = dict(freqs=fr, h_f=g, h_u=H(g), h_peak=np.array([fpk, apk]), h_field=field, h_probe=np.array([probe]),
               h_nat=fr)
    if hm.psd_table(st) is not None:
        out.update(hm.random_response(st, H, fr))
    out["notes"] = np.array([f"scikit-fem: {n} modes ({fr[0]:.5g} to {fr[-1]:.5g} Hz), damping ratio {z:g} in every "
                             "mode, modal superposition."])
    return out


def spectrum_modes(fe, st, b, K, D, rhof, to_nodes):
    """Response spectrum (structural/spectrum.py), scikit-fem's own side: shift-invert Lanczos modes on K, M with the
    fixtures removed (as harmonic_response), each scaled to phi^T M phi = 1; participation factors along X, Y, Z
    Gamma = phi^T (M r)_I with the FULL consistent mass matrix (r = 1 in every dof of that component, the fixtures
    included: the free dofs' coupling to the moving base); effective masses Gamma^2; total mass r^T M r; the support
    reaction of every mode shape (sum of K phi over the held dofs, per component); and the static field under a unit
    base acceleration along X, Y, Z (K_II u = (M r)_I) with its support reaction - for the missing mass."""
    import scipy.sparse.linalg as spla
    from skfem.helpers import dot
    from . import spectrum as sp

    @fe.BilinearForm
    def mass(u, v, w):
        return w["rho"] * dot(u, v)
    M = mass.assemble(b, rho=rhof)
    I = b.complement_dofs(D)
    Kc, Mc = K[I][:, I].tocsc(), M[I][:, I].tocsc()
    try:
        lu = spla.splu(Kc)
    except RuntimeError as e:
        raise SystemExit("scikit-fem: the stiffness matrix is singular - the fixtures must stop every rigid-body "
                         "motion of the part") from e
    opinv = spla.LinearOperator(Kc.shape, matvec=lu.solve, dtype=float)
    fixed, _cut, _lo, hi = sp.mode_rule(st)
    k = fixed or 20
    while True:
        k = max(1, min(k, len(I) - 2))
        lam, V = spla.eigsh(Kc, k=k, M=Mc, sigma=0.0, which="LM", OPinv=opinv)
        o = np.argsort(lam)
        lam, V = lam[o], V[:, o]
        fr = np.sqrt(np.maximum(lam, 0.0)) / (2 * np.pi)
        n, more = sp.modes_to_use(fr, st)
        if not more or k >= min(fixed or hi, len(I) - 2):
            break
        k = min(2 * k, hi)
    lam, V, fr = lam[:n], V[:, :n], fr[:n]
    V = V / np.sqrt(np.einsum("ij,ij->j", V, Mc @ V))              # mass-normalised: phi^T M phi = 1
    Dm = np.zeros(b.N, bool)
    Dm[D] = True
    rv = np.zeros((3, b.N))
    for c in range(3):                                              # rigid translation along X, Y, Z
        rv[c, np.concatenate([b.nodal_dofs[c], b.edge_dofs[c]])] = 1.0
    Mr = np.array([M @ rv[c] for c in range(3)])                    # (3, N): full mass x rigid motion
    gam = V.T @ Mr[:, I].T                                          # (n, 3)
    mtot = np.array([float(rv[c] @ Mr[c]) for c in range(3)])
    held = [np.intersect1d(np.concatenate([b.nodal_dofs[c], b.edge_dofs[c]]), D) for c in range(3)]

    def reaction(x_full):
        kr = K @ x_full
        return np.array([kr[held[c]].sum() for c in range(3)])
    phis, react = [], []
    x = np.zeros(b.N)
    for i in range(n):
        x[:] = 0.0
        x[I] = V[:, i]
        phis.append(to_nodes(b, x, 3))
        react.append(reaction(x))
    stat, sreact = [], []
    for c in range(3):
        x = np.zeros(b.N)
        x[I] = lu.solve(Mr[c, I])
        stat.append(to_nodes(b, x, 3))
        sreact.append(reaction(x))
    out = dict(freqs=fr, rs_f=fr, rs_phi=np.array(phis), rs_gam=gam, rs_meff=gam ** 2, rs_mtot=mtot,
               rs_react=np.array(react), rs_static=np.array(stat), rs_sreact=np.array(sreact))
    out["notes"] = np.array([f"scikit-fem: {n} modes ({fr[0]:.5g} to {fr[-1]:.5g} Hz, shift-invert Lanczos); "
                             "participation factors phi^T M r with its consistent mass matrix."])
    return out


def laminate_is_dome(o) -> bool:
    from .laminate import is_dome
    return is_dome(o)


def assembly_threads() -> int:
    """Threads for scikit-fem's assembly: half the logical CPUs, at most 8 (measured 2026-12-10 on 104 445 dofs of P2
    elasticity: 51.7 s on 1 thread, 20.1 s on 4, 15.4 s on 8, 14.3 s on 12 - the same matrix to the last bit). The
    app runs its solvers one after another, so this one has the machine to itself."""
    env = os.environ.get("SOLVERSTUDIO_ASM_THREADS")
    if env and env.isdigit():
        return max(1, int(env))
    return max(1, min(8, (os.cpu_count() or 2) // 2))


def curved(m1, P, corners, mids):
    """The straight-edged mesh m1 (its vertices: the nodes `corners` of P) with every edge through its own mid-side node;
    mids: rows (node, edge of m1). m1 itself where no edge is curved: the mapping of a straight element is constant and
    quicker. Until 2026-12-28 this solver worked on the straight edges everywhere, but the stress is read from its
    movement on the curved part: at a hole of 10 mm (tests/gui_smoke_cadmap.py, K1) that made 116 MPa where the four
    other solvers have 54.6."""
    import skfem as fe
    if not len(mids):
        return m1
    at = np.full(m1.edges.shape[1], -1, np.int64)
    at[mids[:, 1]] = mids[:, 0]
    if (at < 0).any():
        raise SystemExit("internal: an edge of the mesh has no mid-side node")
    X, M = P[corners], P[at]
    if np.abs(M - 0.5 * (X[m1.edges[0]] + X[m1.edges[1]])).max() <= 1e-9 * float(np.ptp(P, axis=0).max()):
        return m1
    m = fe.MeshTet2(np.ascontiguousarray(np.vstack([X, M]).T), np.ascontiguousarray(m1.t))
    if not (np.array_equal(m.edges, m1.edges) and np.array_equal(m.facets, m1.facets)):
        raise SystemExit("internal: the curved mesh numbers its edges or faces differently")
    return m


def main(job_path):
    import functools
    import skfem as fe
    from skfem.helpers import dot, ddot, grad, sym_grad, trace, eye, mul
    from skfem.models.elasticity import linear_elasticity, lame_parameters
    # every form of this run assembles on several threads (this is the solver's own child process)
    nt = assembly_threads()
    fe.BilinearForm = functools.partial(fe.BilinearForm, nthreads=nt)
    fe.LinearForm = functools.partial(fe.LinearForm, nthreads=nt)

    st, mesh, out = load_job(job_path)
    if st.type == "piezo":
        from .piezo_skfem import run as run_piezo
        run_piezo(st, mesh, out)
        return
    P = mesh.nodes
    corners = np.unique(mesh.tets[:, :4].ravel())
    cmap = -np.ones(len(P), np.int64)
    cmap[corners] = np.arange(len(corners))
    m = fe.MeshTet(P[corners].T.copy(), cmap[mesh.tets[:, :4]].T.copy())
    # map our boundary triangles to scikit-fem facets
    fkey = {tuple(c): i for i, c in enumerate(np.sort(m.facets, axis=0).T)}

    def facets_of(faces):
        tris = np.sort(cmap[mesh.face_tris(faces)], axis=1)
        return np.array([fkey[tuple(t)] for t in tris], np.int64)

    # full-node result arrays: corners from vertex dofs, mid nodes from edge dofs
    ekey = {tuple(sorted(e)): i for i, e in enumerate(m.edges.T)}
    mids = []
    if mesh.quadratic:
        from ...core.mesher import TET10_EDGES
        for k, (a, b) in enumerate(TET10_EDGES):
            for ca, cb, mn in zip(cmap[mesh.tets[:, a]], cmap[mesh.tets[:, b]], mesh.tets[:, 4 + k]):
                mids.append((mn, ekey[tuple(sorted((ca, cb)))]))
    mids = np.unique(np.array(mids, np.int64).reshape(-1, 2), axis=0)
    m1, m = m, m if st.type == "em_cavity" else curved(m, P, corners, mids)     # (edge elements: straight, as before)

    def to_nodes(basis, x, comps):
        """Field values at every node of our mesh from a P2 solution vector."""
        res = np.zeros((len(P), comps))
        nd = basis.nodal_dofs if comps > 1 else basis.nodal_dofs
        ed = basis.edge_dofs
        for c in range(comps):
            res[corners, c] = x[nd[c]]
            if len(mids):
                res[mids[:, 0], c] = x[ed[c][mids[:, 1]]]
        return res if comps > 1 else res[:, 0]

    res = {"solver": "scikit-fem P2 tetra", "nodes": P}
    if st.type == "em_cavity":
        from skfem.helpers import curl
        from .model import em_shift, C0_MM
        import scipy.sparse.linalg as sla
        e = fe.ElementTetN1()
        # Lower-order edge element than FEniCSx's degree-2 N1curl: within ~1 % on the E1 mesh (FEniCSx 0.02 %).
        # (A once-refined mesh brings it closer but took > 25 min in the marching eigen-solve - not practical.)
        b = fe.Basis(m, e)

        @fe.BilinearForm
        def kk(u, v, w):
            return dot(curl(u), curl(v)) / st.mu_r

        @fe.BilinearForm
        def mm(u, v, w):
            return st.eps_r * dot(u, v)
        K, M = kk.assemble(b), mm.assemble(b)
        D = b.get_dofs().all()                            # PEC: tangential E = 0 on every boundary facet
        I = b.complement_dofs(D)
        Kc, Mc = K[I][:, I].tocsc(), M[I][:, I].tocsc()
        sig0 = em_shift(P, st.eps_r, st.mu_r)
        n = int(st.n_modes)
        # March the shift upward: near sig0 the huge null space of gradient fields (lambda = 0) competes
        # with the physical modes; each pass keeps the physical modes above the last one found.
        found, sig, last = [], sig0, 0.0
        for _ in range(4 * n + 4):
            try:
                lam_, _V = sla.eigsh(Kc, k=12, M=Mc, sigma=sig, which="LM", maxiter=5000)
            except sla.ArpackNoConvergence as ex:      # keep the pairs that did converge
                lam_ = ex.eigenvalues
            new = sorted(x for x in lam_ if x > 0.05 * sig0 and x > last * (1 + 1e-7))
            found += new
            if len(found) >= n:
                break
            last = max(found) if found else last
            sig = max(sig * 1.25, last * 1.02) if found else sig * 1.25
        lam_ = np.array(sorted(found)[:n])
        res["freqs"] = C0_MM * np.sqrt(lam_) / (2 * np.pi)        # lambda = k0^2: eps_r / mu_r are in K and M already
        res["solver"] = "scikit-fem Nedelec N1 (lower order)"
        np.savez_compressed(out, **res)
        return
    if st.type == "acoustic_harm":
        # Helmholtz, e^{iwt}: int grad p.grad q - k^2 p q + ik int_abs p q = iw rho int_drive v_n q
        # (lengths in mm, p in Pa: the drive term carries 1e-3 for d/dn in 1/mm)
        import scipy.sparse.linalg as spla
        c = st.sound_speed * 1000.0
        el = fe.ElementTetP2()
        b = fe.Basis(m, el)

        @fe.BilinearForm
        def kk(u, v, w):
            return dot(grad(u), grad(v))

        @fe.BilinearForm
        def mm(u, v, w):
            return u * v

        @fe.LinearForm
        def one(v, w):
            return v
        K, M = kk.assemble(b), mm.assemble(b)
        Ma = 0 * M
        absf = [f for fx in st.fixtures if fx.kind == "absorbing" for f in fx.faces]
        if absf:
            Ma = mm.assemble(fe.FacetBasis(m, el, facets=facets_of(absf)))
        F = np.zeros(b.N)
        for ld in st.loads:
            if ld.kind == "velocity":
                F += ld.value * one.assemble(fe.FacetBasis(m, el, facets=facets_of(ld.faces)))
        D = [b.get_dofs(facets=facets_of(fx.faces)).all() for fx in st.fixtures if fx.kind == "open"]
        D = np.unique(np.concatenate(D)) if D else np.array([], np.int64)
        free = np.setdiff1d(np.arange(b.N), D)
        # (found on the straight edges: scikit-fem's search for a point does not converge in curved elements)
        Pm = fe.Basis(m1, el).probes(np.asarray(st.probe, float).reshape(3, 1))
        freqs = np.linspace(st.f_start, st.f_end, int(st.n_freq)) if int(st.n_freq) > 1 else np.array([st.f_start])
        pp, fields = [], []
        for f in freqs:
            w = 2 * np.pi * f
            k = w / c
            A = (K - k ** 2 * M + 1j * k * Ma).tocsr()
            rhs = 1j * w * st.fluid_density * 1e-3 * F
            x = np.zeros(b.N, complex)
            x[free] = spla.spsolve(A[free][:, free].tocsc(), rhs[free])
            pp.append(float(abs((Pm @ x)[0])))
            fr = np.zeros((len(P), 3))
            fr[:, 0] = to_nodes(b, x.real, 1)
            fr[:, 1] = to_nodes(b, x.imag, 1)
            fr[:, 2] = np.hypot(fr[:, 0], fr[:, 1])
            fields.append(fr)
        res.update(freqs=freqs, pprobe=np.array(pp), modes=np.array(fields))
        np.savez_compressed(out, **res)
        return
    if st.type == "acoustic":
        c = st.sound_speed * 1000.0                      # mm/s
        b = fe.Basis(m, fe.ElementTetP2())

        @fe.BilinearForm
        def kk(u, v, w):
            return dot(grad(u), grad(v))

        @fe.BilinearForm
        def mm(u, v, w):
            return u * v / c ** 2
        K, M = kk.assemble(b), mm.assemble(b)
        D = [b.get_dofs(facets=facets_of(fx.faces)).all() for fx in st.fixtures if fx.kind == "open"]
        D = np.unique(np.concatenate(D)) if D else np.array([], np.int64)
        n = int(st.n_modes)
        nz = 0 if len(D) else 1                       # all-rigid cavity: one zero (uniform pressure) mode
        lam_, X = fe.solve(*fe.condense(K, M, D=D), solver=fe.solver_eigen_scipy_sym(k=n + nz, sigma=-1.0))
        order = np.argsort(lam_)[nz:]
        lam_, X = lam_[order], X[:, order]
        res["freqs"] = np.sqrt(np.maximum(lam_, 0)) / (2 * np.pi)
        modes = []
        for i in range(len(lam_)):
            x = X[:, i] if X.shape[0] == b.N else None
            if x is None:
                x = np.zeros(b.N)
                x[b.complement_dofs(D)] = X[:, i]
            pn = to_nodes(b, x, 1)
            mm_ = np.zeros((len(P), 3))
            mm_[:, 0] = pn / (np.abs(pn).max() or 1)
            modes.append(mm_)
        res["modes"] = np.array(modes)
        np.savez_compressed(out, **res)
        return
    if st.type == "thermal":
        # conductivity per element: each body its own material's (else the study's), W/(mm K)
        mat_e = element_materials(st, mesh)
        if st.transient and getattr(st, "phase_change", False):
            res.update(thermal_phase_change(fe, st, mesh, mat_e))
            np.savez_compressed(out, **res)
            return
        b = fe.Basis(m, fe.ElementTetP2())
        b0 = b.with_element(fe.ElementTetP0())

        @fe.BilinearForm
        def cond(u, v, w):
            return w["k"] * dot(grad(u), grad(v))
        K = cond.assemble(b, k=b0.interpolate(mat_e["k"]))
        f = np.zeros(b.N)
        if st.heat_source:                               # volumetric source (Joule heating), nodal W/mm^3
            qn = np.asarray(st.heat_source, float)
            qv = np.zeros(b.N)
            qv[b.nodal_dofs[0]] = qn[corners]
            if len(mids):
                qv[b.edge_dofs[0][mids[:, 1]]] = qn[mids[:, 0]]
            else:
                qv[b.edge_dofs[0]] = 0.5 * (qn[corners][m.edges[0]] + qn[corners][m.edges[1]])

            @fe.LinearForm
            def src(v, w):
                return w["q"] * v
            f += src.assemble(b, q=b.interpolate(qv))
        D, Tval, groups = [], np.zeros(b.N), []
        for ld in st.loads:
            fac = facets_of(ld.faces)
            fb = fe.FacetBasis(m, fe.ElementTetP2(), facets=fac)
            if ld.kind == "temperature":
                dofs = b.get_dofs(facets=fac).all()
                D.append(dofs)
                groups.append(dofs)
                Tval[dofs] = ld.value
            elif ld.kind == "heat_flux":
                q = ld.value / float(np.sum(fb.dx))                      # W/mm^2

                @fe.LinearForm
                def flux(v, w, q=q):
                    return q * v
                f += flux.assemble(fb)
            elif ld.kind == "convection":
                h = ld.value * 1e-6                      # W/(mm^2 K)

                @fe.BilinearForm
                def rob(u, v, w, h=h):
                    return h * u * v

                @fe.LinearForm
                def amb(v, w, h=h, T=ld.value2):
                    return h * T * v
                K = K + rob.assemble(fb)
                f += amb.assemble(fb)
        for tc in (getattr(st, "tcr", None) or []):
            # thermal contact resistance between the two sides a, b of a split interface: q = h (T_a - T_b), added
            # as  + int_Gamma h (T_a - T_b)(v_a - v_b) dGamma  on side a's facets; every dof of side a is paired with
            # the dof of side b at the same place (the split keeps both sides' triangulations identical)
            import scipy.sparse as sps
            from scipy.spatial import cKDTree
            fa, fbf = facets_of(tc["a"]), facets_of(tc["b"])
            hh = float(tc["h"])

            @fe.BilinearForm
            def gapc(u, v, w, hh=hh):
                return hh * u * v
            Mg = gapc.assemble(fe.FacetBasis(m, fe.ElementTetP2(), facets=fa)).tocsr()
            da = np.unique(b.get_dofs(facets=fa).all())
            db = np.unique(b.get_dofs(facets=fbf).all())
            dist, jj = cKDTree(b.doflocs[:, db].T).query(b.doflocs[:, da].T)
            if len(da) != len(db) or dist.max() > 1e-6 * max(float(np.ptp(P, axis=0).max()), 1.0):
                raise SystemExit("thermal contact resistance: the two sides of the interface do not match")
            n_a = len(da)
            J = sps.csr_matrix((np.r_[np.ones(n_a), -np.ones(n_a)],
                                (np.r_[np.arange(n_a), np.arange(n_a)], np.r_[da, db[jj]])), shape=(n_a, b.N))
            K = K + (J.T @ Mg[da][:, da] @ J)
        D = np.unique(np.concatenate(D)) if D else np.array([], np.int64)
        if st.transient:
            # backward Euler:  (M / dt + K) T_new = M / dt T_old + f,  M = int rho cp u v  (J / (mm^3 K))
            import scipy.sparse.linalg as spla
            @fe.BilinearForm
            def cap(u, v, w):
                return w["rc"] * u * v
            Mc = cap.assemble(b, rc=b0.interpolate(mat_e["dens"] * mat_e["cp"] * 1e-9))
            n = max(int(st.n_steps), 1)
            dt = st.t_end / n
            A = (Mc / dt + K).tocsr()
            free = np.setdiff1d(np.arange(b.N), D)
            lu = spla.splu(A[free][:, free].tocsc())
            T = np.full(b.N, float(st.t_init))
            T[D] = Tval[D]
            every = max(n // 60, 1)
            frames, times = [to_nodes(b, T, 1)], [0.0]
            # (melting with latent heat returned above through thermal_phase_change)
            for k in range(1, n + 1):
                rhs = Mc @ T / dt + f
                T_new = T.copy()
                T_new[free] = lu.solve(rhs[free] - A[free][:, D] @ T[D])
                T_prev, T = T, T_new
                if k % every == 0 or k == n:
                    frames.append(to_nodes(b, T, 1))
                    times.append(k * dt)
            res.update(frames=np.array(frames), times=np.array(times))
        else:
            T = fe.solve(*fe.condense(K, f, x=Tval, D=D)) if len(D) else fe.solve(K, f)
        res["temp"] = to_nodes(b, T, 1)
        if len(D):
            r = K @ T - f                             # = heat leaving the body through each held dof
            if st.transient:                          # + the heat stored over the last step (consistent capacity)
                r = r + Mc @ (T - T_prev) / dt
            flows = [float(r[g].sum()) for g in groups]
            res["heat"] = throughput(flows)       # W passing through (entering at hot faces, or leaving at sinks)
        np.savez_compressed(out, **res)
        return

    E, nu, rho = mm_units(st.material)
    lam, mu = lame_parameters(E, nu)
    e = fe.ElementVector(fe.ElementTetP2())
    b = fe.Basis(m, e)
    # material per element (each body its own, else the study's): piecewise-constant fields for every form
    mat_e = element_materials(st, mesh)
    lam_e = mat_e["E"] * mat_e["nu"] / ((1 + mat_e["nu"]) * (1 - 2 * mat_e["nu"]))
    mu_e = mat_e["E"] / (2 * (1 + mat_e["nu"]))
    b0 = b.with_element(fe.ElementTetP0())
    lamf, muf, rhof = b0.interpolate(lam_e), b0.interpolate(mu_e), b0.interpolate(mat_e["rho"])
    if st.ortho:
        from .ortho import C_tensor

        def aniso_form(Ct):
            @fe.BilinearForm
            def aniso(u, v, w):
                eu, ev = sym_grad(u), sym_grad(v)
                return sum(Ct[i, j, k, l] * eu[k, l] * ev[i, j] for i in range(3) for j in range(3)
                           for k in range(3) for l in range(3) if Ct[i, j, k, l] != 0)
            return aniso
        if st.ortho.get("layup") and laminate_is_dome(st.ortho):
            # laid on a dome (B16): one global stiffness tensor per element (normal, hoop and meridian at its
            # centroid - as CalculiX's *DISTRIBUTION)
            # The element matrices are formed directly, K_e = sum_q B^T C_e B w |J|, from scikit-fem's basis-function
            # gradients and quadrature (a per-element tensor through a BilinearForm took minutes on 60 k elements).
            import scipy.sparse as _sps
            from . import laminate
            Ce = laminate.element_tensors(mesh, st.ortho)                        # (M, 3, 3, 3, 3), global
            vo = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
            C6 = np.empty((len(Ce), 6, 6))
            for a_, (i_, j_) in enumerate(vo):
                for b_, (k_, l_) in enumerate(vo):
                    C6[:, a_, b_] = Ce[:, i_, j_, k_, l_]
            cols = []
            for phi in b.basis:
                G = np.asarray(phi[0].grad)                                      # (3, 3, nel, nq)
                cols.append(np.stack([G[0, 0], G[1, 1], G[2, 2], G[1, 2] + G[2, 1], G[0, 2] + G[2, 0],
                                      G[0, 1] + G[1, 0]], axis=-1))
            Bm = np.stack(cols, axis=-1)                                         # (nel, nq, 6, nloc)
            Ke = np.einsum("eqai,eab,eqbj,eq->eij", Bm, C6, Bm, np.asarray(b.dx), optimize=True)
            ed = np.asarray(b.element_dofs)
            nloc = ed.shape[0]
            K = _sps.coo_matrix((Ke.ravel(), (np.repeat(ed.T, nloc, axis=1).ravel(), np.tile(ed.T, (1, nloc)).ravel())),
                                shape=(b.N, b.N)).tocsr()
        elif st.ortho.get("layup") and st.ortho.get("layup_kind") in ("cylinder", "sphere"):
            # plies wound on a cylinder: the stiffness differs from element to element (it follows the hoop
            # direction) - passed to the form as one piecewise-constant field per tensor component
            from . import laminate
            # The stiffness is given per element in local (radial, hoop, axial) axes, where it is constant within a
            # ply; the strains are turned into those axes at every integration point (the hoop direction turns
            # within an element - freezing it per element cost up to 3 % in the tube benchmark).
            # The global stiffness tensor is built once at every integration point (Q rows = radial, hoop, axial
            # unit vectors there) and used by the form as a ready array.
            Ce = laminate.element_tensors_rtz(mesh, st.ortho)                    # (M, 3, 3, 3, 3)
            Xq = np.asarray(b.global_coordinates().value)                        # (3, nel, nqp)
            _r, rh_, th_, zz_ = laminate.cyl_frames(st.ortho, Xq.reshape(3, -1).T)  # (cylinder or sphere)
            zz_ = np.broadcast_to(zz_, th_.shape)
            sh = Xq.shape[1:]
            Q = np.stack([f.T.reshape((3,) + sh) for f in (rh_, th_, zz_)])     # (local axis, component, nel, nqp)
            t1 = np.einsum("dsen,eabcd->abcsen", Q, Ce)
            t1 = np.einsum("cren,abcsen->abrsen", Q, t1)
            t1 = np.einsum("bqen,abrsen->aqrsen", Q, t1)
            Cq = np.einsum("apen,aqrsen->pqrsen", Q, t1)                         # (3, 3, 3, 3, nel, nqp), global
            del t1

            @fe.BilinearForm
            def aniso_e(u, v, w):
                return np.einsum("ijklen,klen,ijen->en", Cq, sym_grad(u), sym_grad(v), optimize=True)
            K = aniso_e.assemble(b)
        elif st.ortho.get("layup"):
            # laminate: the stiffness form assembled ply by ply, each ply with its own rotated stiffness
            from . import laminate
            tp = laminate.tet_ply(mesh, st.ortho)
            K = None
            for k_ply, Ct in enumerate(laminate.ply_tensors(st.ortho)):
                Kp = aniso_form(Ct).assemble(fe.Basis(m, e, elements=np.nonzero(tp == k_ply)[0]))
                K = Kp if K is None else K + Kp
        else:
            K = aniso_form(C_tensor(st.ortho)).assemble(b)
    else:
        @fe.BilinearForm
        def elast(u, v, w):
            eu, ev = sym_grad(u), sym_grad(v)
            return w["lam"] * trace(eu) * trace(ev) + 2.0 * w["mu"] * ddot(eu, ev)
        K = elast.assemble(b, lam=lamf, mu=muf)
    # Dirichlet dofs
    D = []
    for fx in st.fixtures:
        fac = facets_of(fx.faces)
        dofs = b.get_dofs(facets=fac)
        if fx.kind == "fixed":
            D.append(dofs.all())
        else:
            if fx.kind == "roller":
                from .common import roller_axis
                ax = roller_axis(mesh, fx.faces)
            else:
                ax = "xyz".index(fx.kind[-1])
            D.append(dofs.all(f"u^{ax + 1}"))
    D = np.unique(np.concatenate(D)) if D else np.array([], np.int64)
    # loads
    f = np.zeros(b.N)
    for ld in st.loads:
        if ld.kind == "gravity":
            g = np.asarray(ld.direction, float)
            g = g / np.linalg.norm(g) * ld.value * 1000.0

            @fe.LinearForm
            def body(v, w, g=g):
                return w["rho"] * (g[0] * v[0] + g[1] * v[1] + g[2] * v[2])
            f += body.assemble(b, rho=rhof)
            continue
        fac = facets_of(ld.faces)
        fb = fe.FacetBasis(m, e, facets=fac)
        if ld.kind == "pressure_field":
            # nodal pressure field (MPa) -> P2 interpolation on the loaded facets, pushing into the face
            pn = np.asarray(st.pfield, float) * ld.value
            if mesh.quadratic:
                # over the part's own curved faces, as the other solvers do: on the flat faces of straight-edged
                # elements (all of them, until 2026-12-28) the push of still water on half a ball (radius 10 mm, elements of 2.5 mm) came out 1.0 % and
                # its lift 1.6 % too small (tests/bench_flow_pressure.py "ball", until 2026-12-25)
                from .common import face_tri6
                from ...core.mesher import tri6_integrals
                t6, fn = face_tri6(mesh, ld.faces), np.zeros((len(P), 3))
                np.add.at(fn, t6, -tri6_integrals(P, t6, values=pn, normal=True))
                for c in range(3):
                    f[b.nodal_dofs[c]] += fn[corners, c]
                    f[b.edge_dofs[c][mids[:, 1]]] += fn[mids[:, 0], c]
                continue
            fbs = fe.FacetBasis(m, fe.ElementTetP2(), facets=fac)
            pv_ = np.zeros(fbs.N)
            pv_[fbs.nodal_dofs[0]] = pn[corners]
            pv_[fbs.edge_dofs[0]] = 0.5 * (pn[corners][m.edges[0]] + pn[corners][m.edges[1]])

            @fe.LinearForm
            def presf(v, w):
                return -w["p"] * dot(w.n, v)
            f += presf.assemble(fb, p=fbs.interpolate(pv_))
            continue
        if ld.kind == "force":
            d = np.asarray(ld.direction, float)
            tr = d / np.linalg.norm(d) * ld.value / float(np.sum(fb.dx))

            @fe.LinearForm
            def trac(v, w, tr=tr):
                return tr[0] * v[0] + tr[1] * v[1] + tr[2] * v[2]
            f += trac.assemble(fb)
        elif ld.kind == "pressure":
            # FacetBasis normals point out of the domain on boundary facets; pressure pushes inward
            @fe.LinearForm
            def pres(v, w, p=ld.value):
                return -p * dot(w.n, v)
            f += pres.assemble(fb)

    if st.temp_field and st.type == "static":
        # thermal expansion: f_i = int (3 lam + 2 mu) alpha (T - T_ref) div(v) dx, T as a P2 field from the nodes
        bs = b.with_element(fe.ElementTetP2())
        Tn = np.asarray(st.temp_field, float) - st.t_ref
        Tv = np.zeros(bs.N)
        Tv[bs.nodal_dofs[0]] = Tn[corners]
        if len(mids):
            Tv[bs.edge_dofs[0][mids[:, 1]]] = Tn[mids[:, 0]]
        else:                                   # linear mesh: mid-edge values = mean of the two ends
            Tv[bs.edge_dofs[0]] = 0.5 * (Tn[corners][m.edges[0]] + Tn[corners][m.edges[1]])
        kth = b0.interpolate((3 * lam_e + 2 * mu_e) * mat_e["alpha"])          # each body its own expansion

        @fe.LinearForm
        def thermal(v, w):
            return w["kth"] * w["dT"] * (grad(v)[0, 0] + grad(v)[1, 1] + grad(v)[2, 2])
        f += thermal.assemble(b, dT=bs.interpolate(Tv), kth=kth)
    if st.type == "static":
        u = solve_static(fe, b, K, f, D)
        r = K @ u - f
        R = np.zeros(3)
        for c in range(3):
            comp = b.nodal_dofs[c]
            allc = np.concatenate([b.nodal_dofs[c], b.edge_dofs[c]])
            sel = np.intersect1d(allc, D)
            R[c] = r[sel].sum()
        res.update(disp=to_nodes(b, u, 3), reaction=R)
    elif st.type == "frequency":
        @fe.BilinearForm
        def mass(u, v, w):
            return w["rho"] * dot(u, v)
        M = mass.assemble(b, rho=rhof)
        n = int(st.n_modes)
        if st.prestress and np.abs(f).sum() > 0:
            # stress stiffening: static solution under the loads -> geometric stiffness K_g(sigma0); modes of K + K_g
            u0 = solve_static(fe, b, K, f, D)

            C0 = C_tensor(st.ortho) if st.ortho else None      # composite: the pre-stress is C : eps(u0)
            # (found 2026-12-13: an isotropic stress from E, nu was used on the orthotropic strain)

            @fe.BilinearForm
            def geo_pre(u, v, w):
                E0 = sym_grad(w["u0"])
                if C0 is not None:
                    S = np.einsum("ijkl,kl...->ij...", C0, np.asarray(E0))
                else:
                    S = w["lam"] * eye(trace(E0), 3) + 2 * w["mu"] * E0
                gu, gv = grad(u), grad(v)
                return sum(dot(mul(S, gu[i]), gv[i]) for i in range(3))
            K = K + geo_pre.assemble(b, u0=b.interpolate(u0), lam=lamf, mu=muf)
        lam_, X = fe.solve(*fe.condense(K, M, D=D), solver=fe.solver_eigen_scipy_sym(k=n, sigma=0.0))
        res["freqs"] = np.sqrt(np.maximum(lam_, 0)) / (2 * np.pi)
        res["modes"] = np.array([to_nodes(b, X[:, i], 3) / (np.abs(X[:, i]).max() or 1) for i in range(n)])
    elif st.type == "dynamic":
        # M a + C v + K u = g(t) f, from rest. Newmark average acceleration (beta 1/4, gamma 1/2): unconditionally
        # stable, second order, no numerical damping. The start acceleration satisfies M a0 = g(0) f.
        import scipy.sparse.linalg as spla
        from .model import dyn_amplitude, dyn_times, dyn_probe_node

        @fe.BilinearForm
        def mass(u, v, w):
            return w["rho"] * dot(u, v)
        Mm = mass.assemble(b, rho=rhof)
        tt = dyn_times(st)
        g = dyn_amplitude(st, tt)
        n, dt = len(tt) - 1, float(tt[1] - tt[0])
        I = b.complement_dofs(D)
        Kc, Mc = K[I][:, I].tocsc(), Mm[I][:, I].tocsc()
        Cc = st.damp_alpha * Mc + st.damp_beta * Kc
        fc = f[I]
        be, ga = 0.25, 0.5
        a0, a1, a2, a3 = 1 / (be * dt ** 2), ga / (be * dt), 1 / (be * dt), 1 / (2 * be) - 1
        a4, a5 = ga / be - 1, dt / 2 * (ga / be - 2)
        lu = spla.splu((Kc + a0 * Mc + a1 * Cc).tocsc())
        u, v = np.zeros(len(I)), np.zeros(len(I))
        acc = spla.spsolve(Mc, fc * g[0]) if g[0] != 0 else np.zeros(len(I))
        probe = dyn_probe_node(st, mesh)
        full = np.zeros(b.N)
        every = max(n // 60, 1)
        nd = np.zeros((len(P), 3))
        hist, frames, times = [nd[probe].copy()], [nd.copy()], [0.0]
        for k in range(1, n + 1):
            rhs = fc * g[k] + Mc @ (a0 * u + a2 * v + a3 * acc) + Cc @ (a1 * u + a4 * v + a5 * acc)
            un = lu.solve(rhs)
            an = a0 * (un - u) - a2 * v - a3 * acc
            v = v + dt * ((1 - ga) * acc + ga * an)
            u, acc = un, an
            full[I] = u
            nd = to_nodes(b, full, 3)
            hist.append(nd[probe].copy())
            if k % every == 0 or k == n:
                frames.append(nd.copy())
                times.append(float(tt[k]))
        res.update(disp=nd, frames=np.array(frames), times=np.array(times), hist_t=tt, hist_u=np.array(hist))
    elif st.type == "harmonic":
        res.update(harmonic_response(fe, st, mesh, b, K, f, D, rhof, to_nodes, cmap))
    elif st.type == "shock":
        res.update(spectrum_modes(fe, st, b, K, D, rhof, to_nodes))
    elif st.type == "creep":
        res.update(creep_steps(fe, st, b, K, f, D, lam_e, mu_e, to_nodes))
    elif st.type == "buckling":
        u0 = solve_static(fe, b, K, f, D)
        u0i = b.interpolate(u0)

        @fe.BilinearForm
        def geo(u, v, w):
            E0 = sym_grad(w["u0"])
            S = w["lam"] * eye(trace(E0), 3) + 2 * w["mu"] * E0
            gu, gv = grad(u), grad(v)
            return sum(dot(mul(S, gu[i]), gv[i]) for i in range(3))
        Kg = geo.assemble(b, u0=u0i, lam=lamf, mu=muf)
        import scipy.sparse.linalg as sla
        I = b.complement_dofs(D)
        Kc, Gc = K[I][:, I].tocsc(), Kg[I][:, I].tocsc()
        n = int(st.n_buckling)
        # (K + lambda Kg) phi = 0  ->  -Kg phi = (1/lambda) K phi ; largest positive 1/lambda first
        mu_, V = sla.eigsh(-Gc, k=n + 2, M=Kc, which="LA")
        order = np.argsort(-mu_)
        pos = [j for j in order if mu_[j] > 1e-14][:n]           # the modes go with their own factors
        facs = [1.0 / mu_[j] for j in pos]
        res["factors"] = np.array(facs)
        modes = []
        for j in pos:
            x = np.zeros(b.N)
            x[I] = V[:, j]
            modes.append(to_nodes(b, x, 3) / (np.abs(x).max() or 1))
        res["modes"] = np.array(modes)
    np.savez_compressed(out, **res)


if __name__ == "__main__":
    main(sys.argv[1])
