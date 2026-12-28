"""scikit-fem thermo-elastic-plastic stage of the Manufacturing study (SolverStudio's own; the other is CalculiX,
mech_calculix.py).

    python -m solverstudio.modules.manufacturing.mech_skfem job.json

Small strain, quadratic tetrahedra (P2 on the corner mesh, mid-side values from the edge dofs, the 4-point rule as
C3D10), the temperature history of the thermal stage as the load (one load step per saved temperature frame, each in 4
equal increments with the temperature ramped linearly - as CalculiX's increments), thermal strain alpha (T - T_ref), J2
plasticity with linear kinematic hardening (Prager: the yield surface of radius sy moves with the back stress X,
dX = 2/3 H dep; until 2026-12-25 it grew instead, sy + H ep: mech.py), properties per element (each body its own
material); sy and H are scaled at every quadrature point with its temperature (hot.py). Per quadrature point the radial
return on s - X; equilibrium by Newton's method with the consistent
tangent  K 1x1 + 2 G theta 1_dev - 2 G theta_bar N x N,  theta = 1 - 3 G dep / q_trial, theta_bar = 3 G / (3 G + H)
- (1 - theta) (checked against finite differences of the residual), with a backtracking line search; the tangent and
the internal forces are contracted from the basis functions' strains kept per element. An element that melted starts
again free of stress, plastic strain and back stress at the end of the load step mech.prepare gives it. Element birth (additive
manufacturing): an element joins at the end of the load step it is due in, strain-free at the temperature it then has
(its strain and temperature become its references); before that it has 1e-6 of its stiffness; its nodes that no built
element holds yet start from zero displacement (the layer is laid at its nominal place, not where the soft unbuilt
elements dragged them - the CalculiX chain does the same; tests/bench_manufacturing.py A4, A3). Nodal stresses: the
4 point values extrapolated to the corners, mid-side nodes the mean of their corners, averaged over the elements
around a node (the usual C3D10 recovery). Outputs: the displacement (distortion) and von Mises stress at the end
(residual), the equivalent plastic strain, the displacement at every frame.
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np


def solve(job):
    import scipy.sparse.linalg as spla
    import skfem as fe
    from ...core.mesher import TET10_EDGES
    t_start = time.time()
    z = np.load(job["npz"])
    P = np.asarray(z["X"], float)
    tets = np.asarray(z["tets"], np.int64)
    frames = np.asarray(z["frames"], float)            # (K, N) temperatures
    times = np.asarray(z["times"], float)
    E, nu, al, sy, H = (np.asarray(z[k], float) for k in ("E", "nu", "alpha", "sy", "H"))
    t_on = np.asarray(z["t_on"], float)
    k_re = np.asarray(z["k_re"], np.int64) if "k_re" in z.files else np.zeros(len(tets), np.int64)
    T_ref = float(job["T_ref"])
    corners = np.unique(tets[:, :4].ravel())
    cmap = -np.ones(len(P), np.int64)
    cmap[corners] = np.arange(len(corners))
    m = fe.MeshTet(P[corners].T.copy(), cmap[tets[:, :4]].T.copy())
    # (element order of m = tets order; scikit-fem keeps the given t, only orients it)
    # 4-point rule (as C3D10): the plastic state lives at the same points in both solvers
    b = fe.Basis(m, fe.ElementVector(fe.ElementTetP2()), intorder=2)
    bs = b.with_element(fe.ElementTetP2())
    ekey = {tuple(sorted(e)): i for i, e in enumerate(m.edges.T)}
    mids = []
    if tets.shape[1] == 10:
        for k, (a, c) in enumerate(TET10_EDGES):
            for ca, cb, mn in zip(cmap[tets[:, a]], cmap[tets[:, c]], tets[:, 4 + k]):
                mids.append((mn, ekey[tuple(sorted((ca, cb)))]))
    mids = np.unique(np.array(mids, np.int64).reshape(-1, 2), axis=0)

    def node_dofs(basis, comp):
        """dof of every mesh node for component comp (-1 where none)."""
        out = -np.ones(len(P), np.int64)
        out[corners] = basis.nodal_dofs[comp][np.arange(len(corners))]
        if len(mids):
            out[mids[:, 0]] = basis.edge_dofs[comp][mids[:, 1]]
        return out
    ndv = [node_dofs(b, c) for c in range(3)]
    nds = node_dofs(bs, 0)

    def to_nodes(x):
        return np.stack([x[ndv[c]] for c in range(3)], axis=1)

    def scal(Tn):
        x = np.zeros(bs.N)
        x[nds] = Tn
        if not len(mids):
            # a 4-node mesh (Mesh: draft) has no mid-side temperatures: each P2 edge dof takes the mean of its two
            # corners, so the temperature is the linear interpolant of the nodal values (as in CalculiX's C3D4).
            # (review 2026-12-24: the edge dofs stayed 0 - the P2 corner functions alone sum to -0.2 at the 4 points,
            # so a uniform 100 degC was read as -20 degC)
            Tc = np.asarray(Tn, float)[corners]
            x[bs.edge_dofs[0]] = 0.5 * (Tc[m.edges[0]] + Tc[m.edges[1]])
        return np.asarray(bs.interpolate(x)).reshape(b.nelems, -1)
    nel, nq = b.nelems, len(b.W)
    lam = E * nu / ((1 + nu) * (1 - 2 * nu))
    mu = E / (2 * (1 + nu))
    G0 = np.repeat(mu[:, None], nq, axis=1)
    K0 = np.repeat((lam + 2 * mu / 3)[:, None], nq, axis=1)
    alq = np.repeat(al[:, None], nq, axis=1)
    sy0 = np.repeat(sy[:, None], nq, axis=1)
    H0 = np.repeat(H[:, None], nq, axis=1)
    syq, Hq = sy0, H0                                   # those at the temperature of the increment being solved
    tabs = [(np.asarray(t["T"], float), np.asarray(t["k"], float), np.asarray(t["kh"], float))
            for t in job.get("hot") or []]              # temperature, share of the yield, share of the hardening slope
    hid = np.asarray(z["hot_id"], np.int64) if "hot_id" in z.files else -np.ones(len(tets), np.int64)

    def strength(Tq):
        """Yield strength and hardening slope at the temperatures Tq."""
        sy_, H_ = sy0, H0
        for i, (T_, k_, kh_) in enumerate(tabs):
            e = hid == i
            if e.any():
                if sy_ is sy0:
                    sy_, H_ = sy0.copy(), H0.copy()
                sy_[e] = sy0[e] * np.interp(Tq[e], T_, k_)
                H_[e] = H0[e] * np.interp(Tq[e], T_, kh_)
        return sy_, H_
    E3 = np.eye(3)[:, :, None, None]
    # fixtures
    D = []
    for fx in job.get("fixtures", []):
        ids = np.asarray(fx["nodes"], np.int64)
        comps = {"fixed": (0, 1, 2), "fix_x": (0,), "fix_y": (1,), "fix_z": (2,)}.get(fx["kind"], tuple(fx.get("comps", ())))
        held_e = np.zeros(0, np.int64)
        if not len(mids) and fx.get("tris"):
            # a 4-node mesh: the P2 edge dofs on the fixture's triangles are held too - with its corners alone the
            # held face could still bend between them (review 2026-12-24); a 10-node mesh lists its mid-side nodes
            tc = cmap[np.asarray(fx["tris"], np.int64).reshape(-1, 3)]
            held_e = np.unique([ekey[tuple(sorted((int(p), int(q))))] for t in tc
                                for p, q in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0]))]).astype(np.int64)
        for c in comps:
            D.append(ndv[c][ids])
            if len(held_e):
                D.append(np.asarray(b.edge_dofs[c])[held_e])
    D = np.unique(np.concatenate(D)) if D else np.array([], np.int64)
    I = b.complement_dofs(D)

    # every element's 30 basis functions: their symmetric gradients at the quadrature points, kept (the tangent and
    # the internal forces are then two einsum contractions - scikit-fem's form kernels took 14 s per tangent here)
    import scipy.sparse as sps
    EPS = np.stack([0.5 * (np.asarray(f[0].grad) + np.swapaxes(np.asarray(f[0].grad), 0, 1)) for f in b.basis])
    TR = EPS[:, 0, 0] + EPS[:, 1, 1] + EPS[:, 2, 2]                   # (30, nel, nq)
    dX = np.asarray(b.dx)                                           # (nel, nq) quadrature weight x |J|
    edofs = np.asarray(b.element_dofs)                              # (30, nel)
    rows = np.repeat(edofs[:, None, :], edofs.shape[0], axis=1)
    cols = np.repeat(edofs[None, :, :], edofs.shape[0], axis=0)

    def tangent_assemble(Kb, G, th, tb, N):
        """K 1x1 + 2 G theta 1_dev - 2 G theta_bar N x N, assembled from the kept basis strains."""
        w1 = 2.0 * G * th * dX
        Ke = np.einsum("aijeq,eq,bijeq->eab", EPS, w1, EPS, optimize=True)
        Ke += np.einsum("aeq,eq,beq->eab", TR, (Kb - w1 / dX / 3.0) * dX, TR, optimize=True)
        NE = np.einsum("ijeq,aijeq->aeq", N, EPS, optimize=True)
        Ke -= np.einsum("aeq,eq,beq->eab", NE, 2.0 * G * tb * dX, NE, optimize=True)
        return sps.csr_matrix((np.transpose(Ke, (1, 2, 0)).ravel(), (rows.ravel(), cols.ravel())),
                              shape=(b.N, b.N))

    def fint_assemble(sig):
        fe_ = np.einsum("ijeq,aijeq,eq->ae", sig, EPS, dX, optimize=True)
        out = np.zeros(b.N)
        np.add.at(out, edofs.ravel(), fe_.ravel())
        return out

    def strain(u):
        return np.einsum("aijeq,ae->ijeq", EPS, u[edofs], optimize=True)

    ep = np.zeros((3, 3, nel, nq))
    eq = np.zeros((nel, nq))
    X = np.zeros((3, 3, nel, nq))                       # back stress
    e_birth = np.zeros((3, 3, nel, nq))
    T_birth = np.full((nel, nq), T_ref)
    alive = t_on < 0.0
    u = np.zeros(b.N)

    def local(eps, Tq, stiff):
        G, Kb = G0 * stiff, K0 * stiff
        ee = eps - e_birth - ep - E3 * (alq * (Tq - T_birth))
        tr = ee[0, 0] + ee[1, 1] + ee[2, 2]
        s_tr = 2.0 * G * (ee - E3 * (tr / 3.0))
        s_rel = s_tr - X                                     # measured from the centre of the yield surface
        q_tr = np.sqrt(1.5 * np.einsum("ijen,ijen->en", s_rel, s_rel))
        f = q_tr - syq
        pl = (f > 0) & (stiff > 0.5)
        dep = np.where(pl, f / (3 * G + Hq), 0.0)
        safe = np.maximum(q_tr, 1e-300)
        theta = np.where(pl, 1.0 - 3 * G * dep / safe, 1.0)
        tbar = np.where(pl, 3 * G / (3 * G + Hq) - (1.0 - theta), 0.0)
        N = s_rel / np.sqrt(np.maximum(np.einsum("ijen,ijen->en", s_rel, s_rel), 1e-300))
        dpl = N * np.sqrt(1.5) * dep                         # plastic strain increment (3/2) dep (s - X) / q
        sig = s_tr - 2.0 * G * dpl + E3 * (Kb * tr)
        return sig, dep, dpl, theta, tbar, N, G, Kb

    # Linear solves: conjugate gradients on the consistent tangent (symmetric, positive definite: associated J2 with
    # hardening >= 0), preconditioned by the last factorisation made; a new one only when CG needs too many passes.
    # One factorisation costs as much as some 300 passes (77,583 unknowns: 79 s against 0.24 s), and the tangent only
    # changes where the material yields. The equilibrium test of the Newton iteration is the same, so is the answer.
    CG_MAX = 120
    lu, n_fact, n_cg = None, 0, 0

    def factor(Kii):
        nonlocal n_fact
        n_fact += 1
        return spla.splu(Kii.tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                         options=dict(SymmetricMode=True))

    def lin_solve(Kii, rhs, eta):
        """Kii x = rhs to the relative residual eta."""
        nonlocal lu, n_cg
        if lu is not None:
            cnt = [0]

            def count(_x):
                cnt[0] += 1
            x, info = spla.cg(Kii, rhs, rtol=eta, atol=0.0, maxiter=CG_MAX, callback=count,
                              M=spla.LinearOperator(Kii.shape, matvec=lu.solve, dtype=float))
            n_cg += cnt[0]
            if info == 0 and np.all(np.isfinite(x)):
                return x
            lu = None                                     # (the old factors are freed before the new ones are made)
        lu = factor(Kii)
        return lu.solve(rhs)

    out_u, n_newton = [np.zeros((len(P), 3))], 0
    N_SUB = 4                      # each load step in 4 equal increments, the temperature ramped linearly (as CalculiX)
    steps = [(k, j) for k in range(1, len(times)) for j in range(1, N_SUB + 1)]
    for k, j in steps:
        Tq = scal(frames[k - 1] + (frames[k] - frames[k - 1]) * (j / N_SUB))
        syq, Hq = strength(Tq)
        stiff = np.where(alive, 1.0, 1e-6)[:, None] * np.ones((1, nq))
        u_it = u.copy()
        ok = False
        ref = None
        for it in range(60):
            sig, dep, dpl, th, tb, N, G, Kb = local(strain(u_it), Tq, stiff)
            r = -fint_assemble(sig)
            rn = float(np.linalg.norm(r[I]))
            if ref is None:
                ref = max(rn, float(np.linalg.norm(fint_assemble(np.abs(sig))[I])) * 1e-3, 1e-12)
            if it % 5 == 0 and it:
                print(f"    step {k} iteration {it}: residual {rn:.3e} (reference {ref:.3e})", flush=True)
            if rn <= 1e-9 * ref or rn < 1e-10:
                ok = True
                break
            # full Newton (consistent tangent every iteration); the linear solve is as exact as this iteration can use
            Kt = tangent_assemble(Kb, G, th, tb, N)
            du = lin_solve(Kt[I][:, I], r[I], max(min(1e-3, rn / ref), 1e-10 * ref / rn))
            # backtracking line search on the residual norm (large thermal increments at the weld: plain Newton
            # can cycle between elastic and plastic states)
            a_ = 1.0
            for _ls in range(8):
                u_try = u_it.copy()
                u_try[I] += a_ * du
                r_try = -fint_assemble(local(strain(u_try), Tq, stiff)[0])
                if float(np.linalg.norm(r_try[I])) < (1.0 - 1e-4 * a_) * rn:
                    break
                a_ *= 0.5
            u_it = u_try
            n_newton += 1
            if float(np.max(np.abs(a_ * du))) < 1e-12 * max(float(np.max(np.abs(u_it))), 1e-9):
                # the update is at round-off: an answer only if the equations are met there too (a stalled line
                # search is not one; review 2026-12-24 - it was counted as converged whatever the residual)
                rn = float(np.linalg.norm(r_try[I]))
                if rn <= 1e-6 * ref:
                    print(f"    step {k}: the update is at round-off, residual {rn:.3e} (reference {ref:.3e}): "
                          "accepted", flush=True)
                    sig, dep, dpl, th, tb, N, G, Kb = local(strain(u_it), Tq, stiff)
                    ok = True
                break
        if not ok:
            raise SystemExit(f"scikit-fem plasticity: no convergence in load step {k} (residual {rn:.3e}, reference "
                             f"{ref:.3e})")
        u = u_it
        ep = ep + dpl
        eq = eq + dep
        X = X + dpl * (2.0 / 3.0 * Hq)
        if j < N_SUB:
            continue
        again = alive & (k_re == k)
        if again.any():
            # molten (or fully annealed) metal that cools from here on: no stress, no hardening, its strain and
            # temperature of now are its references - what an element born now would have
            e_birth[:, :, again] = strain(u)[:, :, again]
            T_birth[again] = Tq[again]
            ep[:, :, again] = X[:, :, again] = 0.0
            eq[again] = 0.0
        born = (~alive) & (t_on < times[k] - 1e-12)
        if born.any():
            # the new material is laid at its NOMINAL place (the machine deposits each layer at its programmed
            # height): a node that no built element holds yet starts from zero displacement - it does not ride on
            # the soft not-yet-built elements' drag; a node it shares with the part keeps the part's displacement
            old = np.unique(edofs[:, alive])
            fresh = np.setdiff1d(np.unique(edofs[:, born]), old)
            fresh = np.setdiff1d(fresh, D)
            u[fresh] = 0.0
            # strain-free birth at the end of the step it is due in: the strain and temperature then become the
            # element's references (CalculiX: *MODEL CHANGE ADD in a step of its own at constant temperature)
            e_birth[:, :, born] = strain(u)[:, :, born]
            T_birth[born] = Tq[born]
            alive |= born
            lu = None
        out_u.append(to_nodes(u))
        if k % max(len(times) // 10, 1) == 0:
            print(f"  step {k} / {len(times) - 1}: {n_newton} Newton iterations, {n_fact} factorisations, {n_cg} "
                  f"CG passes, {time.time() - t_start:.1f} s", flush=True)

    # nodal values: the 4 quadrature-point values of each element extrapolated linearly to its corners, a mid-side
    # node the mean of its two corners, every node the mean over the elements around it (the usual C3D10 recovery)
    xq = np.asarray(b.quadrature[0])                                     # (3, 4) reference points
    A = np.vstack([1.0 - xq.sum(0), xq[0], xq[1], xq[2]]).T             # (4 points, 4 corners) barycentric
    Ainv = np.linalg.inv(A)
    tcorn = corners[np.asarray(m.t)]                                     # (4, nel) global corner nodes
    from ...core.mesher import TET10_EDGES as _E

    def nodal(gq):
        vc = Ainv @ gq.T                                                 # (4 corners, nel)
        acc, cnt = np.zeros(len(P)), np.zeros(len(P))
        np.add.at(acc, tcorn.ravel(), vc.ravel())
        np.add.at(cnt, tcorn.ravel(), 1.0)
        if tets.shape[1] == 10:
            # mid-side node k of tets row e sits between tets[e, a] and tets[e, c]
            for kk, (a, c) in enumerate(_E):
                ia = np.argmax(tcorn == tets[:, a][None, :], axis=0)
                ic = np.argmax(tcorn == tets[:, c][None, :], axis=0)
                val = 0.5 * (vc[ia, np.arange(nel)] + vc[ic, np.arange(nel)])
                np.add.at(acc, tets[:, 4 + kk], val)
                np.add.at(cnt, tets[:, 4 + kk], 1.0)
        return acc / np.maximum(cnt, 1.0)
    dev = sig - E3 * ((sig[0, 0] + sig[1, 1] + sig[2, 2]) / 3)
    sn = np.stack([nodal(sig[a, c]) for a, c in ((0, 0), (1, 1), (2, 2), (0, 1), (1, 2), (2, 0))], axis=1)
    vm = np.sqrt(0.5 * ((sn[:, 0] - sn[:, 1]) ** 2 + (sn[:, 1] - sn[:, 2]) ** 2 + (sn[:, 2] - sn[:, 0]) ** 2)
                 + 3 * (sn[:, 3] ** 2 + sn[:, 4] ** 2 + sn[:, 5] ** 2))
    pe = nodal(eq)
    del dev
    note = (f"scikit-fem J2 thermo-plastic (P2, kinematic hardening): {len(times) - 1} load steps x {N_SUB} increments, "
            f"{int((k_re > 0).sum())} elements set free of stress when they last solidified, {n_newton} Newton iterations, "
            f"{n_fact} factorisations, {n_cg} CG passes")
    print(note, flush=True)
    np.savez_compressed(job["out"], solver="scikit-fem", disp=out_u[-1], frames=np.array(out_u), vm=vm,
                        peeq=pe, stress=sn, notes=np.array([note]), seconds=time.time() - t_start)


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf-8") as fh:
        solve(json.load(fh))
