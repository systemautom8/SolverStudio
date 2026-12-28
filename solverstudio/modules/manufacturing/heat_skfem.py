"""scikit-fem transient heat solver of the Manufacturing study (SolverStudio's own; the FEniCSx one is heat_fenicsx.py).

    python -m solverstudio.modules.manufacturing.heat_skfem job.json

Built on the Thermal study's melting solver (structural/run_skfem.py): the same enthalpy formulation and the same
Newton step (`_newton_heat_step`, `smooth_fraction` are imported, not copied) - linear tetrahedra (each 10-node tet cut
in 8 through its mid-side nodes), lumped capacity and latent heat, the liquid fraction a smooth step x^2 (3 - 2 x) from
the solidus to the liquidus, backward Euler. Added here for manufacturing processes:
  * a different initial temperature per body (pour temperature of the casting, mould temperature);
  * interface heat transfer coefficient between two bodies (the two sides of a split interface, q = h (T_a - T_b),
    consistent P1 facet mass on side a, the dofs of side b paired by position);
  * a moving volumetric heat source (Goldak double ellipsoid along a polyline path at a given speed): the Galerkin load
    vector int q phi_i dx of the Goldak density itself, integrated with a degree-4 rule per linear tetrahedron (not
    the density sampled at the nodes: that lumped load, used until 2026-12-14, put up to 6 % more peak temperature
    under the source than FEniCSx's at the W3 bench mesh - the two loads differ by O(h^2 / sigma^2) and the Goldak
    sigma = a / sqrt 6 was only two elements); the mean over three instants of the step, scaled so that its integral
    is exactly Q;
  * element activation (additive manufacturing): each element joins the model at its activation time, its new nodes at
    the deposition temperature; nodes of no active element are held until then;
  * conductivity and specific heat that change with temperature (job["heat"], since 2026-12-25): the heat of a node is its
    capacity x the integral of the specific heat's share, so energy is kept exactly; the conductivity of an element is
    that at the mean of its corners, taken anew in every Newton iteration;
  * tracked at every step: the solidification time of every node (where the temperature falls through the solidus,
    interpolated in the step), the peak temperature of every node, the cooling curves at the probe nodes.
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np


def goldak_centre(src, t):
    """Centre of the Goldak source at time t, None when it is off."""
    P = np.asarray(src["path"], float)
    seg = np.diff(P, axis=0)
    ls = np.linalg.norm(seg, axis=1)
    s = float(src["v"]) * (t - float(src.get("t0", 0.0)))
    if s < 0 or s > ls.sum() + 1e-12 or ls.sum() <= 0:
        return None
    cum = np.concatenate([[0.0], np.cumsum(ls)])
    i = min(int(np.searchsorted(cum, s, side="right")) - 1, len(ls) - 1)
    return P[i] + seg[i] / ls[i] * (s - cum[i])


def goldak_shape(Xn, src, t):
    """Unnormalised Goldak double-ellipsoid source shape at the nodes Xn (N, 3) at time t (0 when the source is off).
    Local frame: d = travel direction (path tangent), n = depth direction (into the part), e = n x d."""
    P = np.asarray(src["path"], float)
    seg = np.diff(P, axis=0)
    ls = np.linalg.norm(seg, axis=1)
    s = float(src["v"]) * (t - float(src.get("t0", 0.0)))
    if s < 0 or s > ls.sum() + 1e-12 or ls.sum() <= 0:
        return np.zeros(len(Xn))
    cum = np.concatenate([[0.0], np.cumsum(ls)])
    i = min(int(np.searchsorted(cum, s, side="right")) - 1, len(ls) - 1)
    d = seg[i] / ls[i]
    p = P[i] + d * (s - cum[i])
    n = np.asarray(src.get("depth_dir", [0.0, 0.0, -1.0]), float)
    n = n - d * (n @ d)
    n /= np.linalg.norm(n)
    e = np.cross(n, d)
    r = Xn - p
    xi, eta, zeta = r @ d, r @ e, r @ n
    a, b = float(src["a"]), float(src.get("b", 0.0))
    cf, cr = float(src["cf"]), float(src.get("cr", src["cf"]))
    ff, fr = float(src.get("ff", 1.0)), float(src.get("fr", 1.0))
    front = xi >= 0
    g = np.where(front, ff / cf * np.exp(-3 * xi ** 2 / cf ** 2), fr / cr * np.exp(-3 * xi ** 2 / cr ** 2))
    g = g * np.exp(-3 * eta ** 2 / a ** 2)
    if b > 0:
        g = g * np.exp(-3 * zeta ** 2 / b ** 2)
    return g


def table_step(S, tabs, stiff, f, Tval, T_old, dt, step, its, depth=0):
    """One backward-Euler step like structural/run_skfem._newton_heat_step where the specific heat and the conductivity
    change with temperature: (H(T) - H(T_old)) / dt + lat (F(T) - F(T_old)) / dt + K(T) T = f with H = C T + sum of the
    tables' Ct h(T). Newton's method on the heat, the conductivity of the last iterate; at the end the equations are met
    with the conductivity of the answer itself. Returns T."""
    import scipy.sparse as sp
    from ..structural.run_skfem import _spd_heat_solve, smooth_fraction
    free = np.setdiff1d(np.arange(len(T_old)), S["D"])
    F0, H0 = smooth_fraction(T_old, S["ts"], S["rng"], S["on"])[0], sensible(S, tabs, T_old)

    def resid(T, K):
        F, dF = smooth_fraction(T, S["ts"], S["rng"], S["on"])
        return ((sensible(S, tabs, T) - H0) / dt + S["lat"] * (F - F0) / dt + K @ T - f)[free], dF
    T = T_old.copy()
    T[S["D"]] = Tval[S["D"]]
    K = stiff(T)
    R, dF = resid(T, K)
    r_ref = max(float(np.linalg.norm(R)), 1e-30)
    for _it in range(40):
        cap = S["C"] + sum((c_ * t_.c(T) for c_, t_ in zip(S["Ct"], tabs)), 0.0)
        dT = _spd_heat_solve((sp.diags((cap + S["lat"] * dF)[free] / dt) + K[free][:, free]).tocsc(), -R)
        a, r0 = 1.0, float(np.linalg.norm(R))
        for _ls in range(25):
            Tn = T.copy()
            Tn[free] = T[free] + a * dT
            Rn = resid(Tn, K)[0]
            if float(np.linalg.norm(Rn)) <= (1.0 - 1e-4 * a) * r0:
                break
            a *= 0.5
        T, K = Tn, stiff(Tn)
        R, dF = resid(T, K)
        its.append(1)
        if float(np.max(np.abs(a * dT))) < 1e-4 and float(np.linalg.norm(R)) < 1e-6 * r_ref:
            return T
    if depth >= 6:
        raise RuntimeError(f"scikit-fem: the heat iterations did not converge in time step {step}, even in 1/64 steps "
                           f"(residual {float(np.linalg.norm(R)):.2e} W)")
    half = table_step(S, tabs, stiff, f, Tval, T_old, dt / 2, step, its, depth + 1)
    return table_step(S, tabs, stiff, f, Tval, half, dt / 2, step, its, depth + 1)


def sensible(S, tabs, T):
    """Sensible heat of every node at the temperatures T."""
    return S["C"] * T + sum((c_ * t_.h(T) for c_, t_ in zip(S["Ct"], tabs)), 0.0)


def _tri_mass(P, t3):
    """Consistent P1 mass of triangles: (rows, cols, vals) for int u v."""
    a = 0.5 * np.linalg.norm(np.cross(P[t3[:, 1]] - P[t3[:, 0]], P[t3[:, 2]] - P[t3[:, 0]]), axis=1)
    loc = np.array([[2, 1, 1], [1, 2, 1], [1, 1, 2]], float) / 12.0
    rows = np.repeat(t3, 3, axis=1).ravel()
    cols = np.tile(t3, (1, 3)).ravel()
    vals = (a[:, None] * loc.ravel()[None, :]).ravel()
    return rows, cols, vals, a


def solve(job):
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    from scipy.spatial import cKDTree
    import skfem as fe
    from skfem.helpers import dot, grad
    from ..structural.run_skfem import _newton_heat_step, smooth_fraction
    from .hot import Share
    t_start = time.time()
    z = np.load(job["npz"])
    P = np.asarray(z["X"], float)
    T4 = np.asarray(z["T4"], np.int64).copy()
    parent = np.asarray(z["parent"], np.int64)
    t3, f3 = np.asarray(z["t3"], np.int64), np.asarray(z["f3"], np.int64)
    kE, rcE, rlE = (np.asarray(z[c], float)[parent] for c in ("k", "rc", "rl"))
    TsE, TlE, hasE = np.asarray(z["Ts"], float)[parent], np.asarray(z["Tl"], float)[parent], \
        np.asarray(z["has"], bool)[parent]
    t_on = np.asarray(z["t_on"], float)[parent] if "t_on" in z.files else np.full(len(T4), -np.inf)
    tabs = [Share(t) for t in job.get("heat") or []]
    hid = np.asarray(z["heat_id"], np.int64)[parent] if tabs else np.full(len(T4), -1)
    N = len(P)
    X = P[T4]
    neg = np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0])) < 0
    T4[neg] = T4[neg][:, [0, 2, 1, 3]]
    mr = fe.MeshTet(np.ascontiguousarray(P.T), np.ascontiguousarray(T4.T))
    b = fe.Basis(mr, fe.ElementTetP1())
    b0 = b.with_element(fe.ElementTetP0())
    # the moving source: the Galerkin load int q phi_i dx with a degree-4 rule (11 points per tet), evaluated only on
    # the elements within 4 source lengths of the source (beyond, the Goldak factor is below exp(-48)); a source
    # through the thickness (b = 0) on every element
    src = job.get("source")
    if src:
        bq = fe.Basis(mr, fe.ElementTetP1(), intorder=4)
        XQ = np.moveaxis(np.asarray(bq.mapping.F(bq.X)), 0, -1)          # (nel, nq, 3) quadrature points
        WQ = np.asarray(bq.dx)                                          # (nel, nq) weights x |J|
        PHI = np.stack([np.asarray(bq.basis[a][0].value) for a in range(4)])   # (4, nel, nq)
        EDOF = np.asarray(bq.element_dofs)                              # (4, nel)
        CEN = X.mean(axis=1)
        HEL = np.max(np.linalg.norm(X - CEN[:, None, :], axis=2), axis=1)
        R_CUT = 4.0 * max(float(src["a"]), float(src.get("b", 0.0)), float(src["cf"]),
                          float(src.get("cr", src["cf"])))
        from scipy.spatial import cKDTree as _KD
        cen_tree = _KD(CEN)

    def src_load(times_, active_):
        """Galerkin load of the Goldak density averaged over the instants times_ (unscaled)."""
        out = np.zeros(N)
        sel = set()
        for tq in times_:
            c = goldak_centre(src, tq)
            if c is not None:
                sel.update(cen_tree.query_ball_point(c, R_CUT + float(HEL.max())) if float(src.get("b", 0.0)) > 0
                           else range(len(CEN)))
        sel = np.array(sorted(sel), np.int64)
        sel = sel[active_[sel] > 0] if len(sel) else sel
        if not len(sel):
            return out
        Xs = XQ[sel].reshape(-1, 3)
        g = (sum(goldak_shape(Xs, src, tq) for tq in times_) / len(times_)).reshape(len(sel), -1)
        for a in range(4):
            np.add.at(out, EDOF[a, sel], (g * PHI[a, sel] * WQ[sel]).sum(axis=1))
        return out

    @fe.BilinearForm
    def cond(u, v, w):
        return w["k"] * dot(grad(u), grad(v))

    @fe.LinearForm
    def lumped(v, w):
        return w["c"] * v

    # boundary triangles -> their element (for activation: a face of an inactive element carries no load)
    fkey = {}
    for e_, tt in enumerate(T4):
        for q in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
            fkey[tuple(sorted(tt[list(q)]))] = e_
    tri_el = np.array([fkey.get(tuple(sorted(t)), -1) for t in t3], np.int64)

    loads = job.get("loads", [])
    # the whole area of each load's faces: a heat power is spread over a face as it is when built, and the part of it
    # not built yet takes none - the built part gets the finished face's flux density. (Review 2026-12-24: the whole
    # power went to the part built so far, FEniCSx spread it over the whole face; one rule now in both solvers - a
    # face exists only once it is built.)
    load_area = [float(_tri_mass(P, t3[np.isin(f3, ld["faces"])])[3].sum()) for ld in loads]
    src = job.get("source")
    act = job.get("act")
    T_dep = float(act["T_dep"]) if act else 0.0
    tcr_mats = []
    for tc in job.get("tcr", []):
        sa = np.isin(f3, tc["a"])
        sb = np.isin(f3, tc["b"])
        rows, cols, vals, _a = _tri_mass(P, t3[sa])
        Mg = sp.csr_matrix((vals * float(tc["h"]), (rows, cols)), shape=(N, N))
        da = np.unique(t3[sa])
        db = np.unique(t3[sb])
        dist, jj = cKDTree(P[db]).query(P[da])
        if len(da) != len(db) or dist.max() > 1e-6 * max(float(np.ptp(P, axis=0).max()), 1.0):
            raise SystemExit("interface heat transfer: the two sides of the interface do not match")
        Jm = sp.csr_matrix((np.r_[np.ones(len(da)), -np.ones(len(da))],
                            (np.r_[da, da], np.r_[da, db[jj]])), shape=(N, N))
        # Jm maps T to (T_a - T_b) on the rows of side a; K_int = Jm^T Mg Jm
        tcr_mats.append((Jm.T @ Mg @ Jm).tocsr())

    if tabs:
        # the elements whose conductivity changes: their matrices for a conductivity of 1 and where each entry goes, so that
        # a new conductivity is a sum, not an assembly
        et = np.nonzero(hid >= 0)[0]
        A3 = np.linalg.inv(np.concatenate([np.ones((len(et), 4, 1)), P[T4[et]]], axis=2))      # columns: 1, x, y, z
        gr = np.swapaxes(A3[:, 1:, :], 1, 2)                                              # (element, corner, xyz)
        v6 = np.abs(np.linalg.det(P[T4[et]][:, 1:] - P[T4[et]][:, :1])) / 6.0
        KE1 = np.einsum("e,eix,ejx->eij", v6, gr, gr).reshape(len(et), 16)
        key = (np.repeat(T4[et], 4, axis=1).ravel() * N + np.tile(T4[et], (1, 4)).ravel())
        key, where = np.unique(key, return_inverse=True)
        rowp, colj = np.searchsorted(key // N, np.arange(N + 1)), key % N
        del A3, gr

    def conducting(Kc, active):
        """The matrix K(T): the constant part and the elements whose conductivity changes, at the mean of their corners."""
        def stiff(T):
            Tm, kk = T[T4[et]].mean(axis=1), kE[et] * active[et]
            for i, t_ in enumerate(tabs):
                on_ = hid[et] == i
                kk[on_] *= t_.k(Tm[on_])
            return Kc + sp.csr_matrix((np.bincount(where.ravel(), weights=(kk[:, None] * KE1).ravel(), minlength=len(key)),
                                       colj, rowp), shape=(N, N))
        return stiff

    def build(active):
        """Matrices for the set of active elements."""
        K = cond.assemble(b, k=b0.interpolate(kE * active * (hid < 0)))
        C = lumped.assemble(b, c=b0.interpolate(rcE * active * (hid < 0)))
        Ct = [lumped.assemble(b, c=b0.interpolate(rcE * active * (hid == i))) for i in range(len(tabs))]
        lat = lumped.assemble(b, c=b0.interpolate(np.where(hasE, rlE, 0.0) * active))
        w = lumped.assemble(b, c=b0.interpolate((hasE & (active > 0)).astype(float)))
        on = w > 1e-300
        ts = np.where(on, lumped.assemble(b, c=b0.interpolate(np.where(hasE, TsE, 0.0) * active)) / np.where(on, w, 1), 0.0)
        tl = np.where(on, lumped.assemble(b, c=b0.interpolate(np.where(hasE, TlE, 0.0) * active)) / np.where(on, w, 1), 1.0)
        vol = lumped.assemble(b, c=b0.interpolate(active.astype(float)))
        f = np.zeros(N)
        rob = sp.csr_matrix((N, N))
        D, Tval = [], np.zeros(N)
        live = (tri_el < 0) | (active[np.maximum(tri_el, 0)] > 0)
        for ld, a_face in zip(loads, load_area):
            sel = np.isin(f3, ld["faces"]) & live
            tt = t3[sel]
            if not len(tt):
                continue
            rows, cols, vals, a = _tri_mass(P, tt)
            if ld["kind"] == "temperature":
                ids = np.unique(tt)
                D.append(ids)
                Tval[ids] = float(ld["value"])
            elif ld["kind"] == "heat_flux":
                q = float(ld["value"]) / a_face
                np.add.at(f, tt.ravel(), np.repeat(q * a / 3.0, 3))
            elif ld["kind"] == "convection":
                h = float(ld["value"]) * 1e-6
                rob = rob + sp.csr_matrix((h * vals, (rows, cols)), shape=(N, N))
                np.add.at(f, tt.ravel(), np.repeat(h * float(ld["value2"]) * a / 3.0, 3))
        idle = vol <= 1e-300                       # nodes of no active element: held until they are activated
        D.append(np.nonzero(idle)[0])
        D = np.unique(np.concatenate(D)) if D else np.array([], np.int64)
        Kt = (K + rob + sum(tcr_mats, sp.csr_matrix((N, N)))).tocsr()
        return dict(Kt=Kt, C=C, Ct=Ct, all=C + sum(Ct, 0.0), lat=lat, on=on, ts=ts, rng=np.maximum(tl - ts, 1e-9), f=f, D=D,
                    Tval=Tval, vol=vol, idle=idle, linear=not bool(np.any(on)) and not tabs,
                    stiff=conducting(Kt, active) if tabs else None)

    t_ends = np.asarray(job["t_steps"], float)      # the end of every time step (process.time_grid)
    n = len(t_ends)
    dts = [float(f"{d:.10g}") for d in np.diff(np.r_[0.0, t_ends])]           # (equal steps get one and the same length)
    T = np.asarray(z["T0"], float).copy()
    active = (t_on < 0.0).astype(float)             # (a layer due at t = 0 is born in the first step)
    S = build(active)
    held = S["D"][~S["idle"][S["D"]]]
    T[held] = S["Tval"][held]
    probes = np.asarray(job.get("probes", []), np.int64)
    keep = set(job["frame_steps"])
    F0 = smooth_fraction(T, S["ts"], S["rng"], S["on"])[0]
    frames, lfr, times = [T.copy()], [F0.copy()], [0.0]
    ptimes, pT = [0.0], [T[probes].copy()]
    Tpeak = T.copy()
    t_solid = np.full(N, np.nan)
    was_liq = S["on"] & (T >= S["ts"])
    its, n_act, lu, lu_dt = [], 0, None, 0.0
    for kstep in range(1, n + 1):
        t1, dt = float(t_ends[kstep - 1]), dts[kstep - 1]
        new_act = (t_on < t1 - 1e-12).astype(float)
        if np.any(new_act != active):
            S_old, born = S, (new_act > 0) & (active <= 0)
            active = new_act
            S = build(active)
            # the new elements bring their heat at T_dep, sensible AND latent: a node they reach holds afterwards what
            # it held plus what they bring, C T + lat F(T) = C_old T_old + lat_old F_old(T_old) + add T_dep +
            # lat_add F_add(T_dep) (bisection where there is latent heat, as process.interface_start for a casting);
            # a new node gets T_dep. Where the specific heat changes with temperature C T is the integral of it. (Review 2026-12-24: the capacity-weighted mean kept the sensible heat only - a
            # layer laid molten on cooler material lost the latent heat it brought to the shared nodes; four molten
            # layers on a bar, tests/check_review_1224_mfg.py M4: 13 K of the mean temperature. FEniCSx: the same rule.)
            add = S["all"] - S_old["all"]
            grow = add > 1e-12 * max(float(S["all"].max()), 1e-300)
            Tn_ = T.copy()
            Tn_[grow] = (S_old["all"][grow] * T[grow] + add[grow] * T_dep) / S["all"][grow]
            hot = grow & ((S["lat"] > 0) | (sum(S["Ct"], np.zeros(N)) > 0))
            if np.any(hot):
                hb = (hasE & born).astype(float)
                wa = lumped.assemble(b, c=b0.interpolate(hb))
                on_a = wa > 1e-300
                ts_a = np.where(on_a, lumped.assemble(b, c=b0.interpolate(hb * TsE)) / np.where(on_a, wa, 1), 0.0)
                tl_a = np.where(on_a, lumped.assemble(b, c=b0.interpolate(hb * TlE)) / np.where(on_a, wa, 1), 1.0)
                F_add = smooth_fraction(np.full(N, T_dep), ts_a, np.maximum(tl_a - ts_a, 1e-9), on_a)[0]
                F_old = smooth_fraction(T, S_old["ts"], S_old["rng"], S_old["on"])[0]
                full = np.full(N, T_dep)
                target = (sensible(S_old, tabs, T) + S_old["lat"] * F_old + sensible(S, tabs, full)
                          - sensible(S_old, tabs, full) + (S["lat"] - S_old["lat"]) * F_add)[hot]
                Sn = dict(C=S["C"][hot], Ct=[c_[hot] for c_ in S["Ct"]])
                Cn, Ln, tsn, rgn, onn = (S[k_][hot] for k_ in ("all", "lat", "ts", "rng", "on"))
                Cn = Cn * min([1.0] + [float(t_.C.min()) for t_ in tabs])
                lo = np.minimum(T[hot], T_dep) - Ln / Cn         # C T + lat F(T) rises with T and the root lies
                hi = np.maximum(T[hot], T_dep) + Ln / Cn         # within lat / C of the two temperatures
                for _ in range(80):
                    mid = 0.5 * (lo + hi)
                    up = sensible(Sn, tabs, mid) + Ln * smooth_fraction(mid, tsn, rgn, onn)[0] < target
                    lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
                Tn_[hot] = 0.5 * (lo + hi)
            T = Tn_
            Tpeak[grow] = np.maximum(Tpeak[grow], T[grow])
            n_act += 1
            lu = None
            if job.get("birth_frames"):                 # the layer as it is laid, before any of its heat has gone
                t_b = max(t1 - dt, float(t_on[born].max()))
                frames.append(T.copy())
                lfr.append(smooth_fraction(T, S["ts"], S["rng"], S["on"])[0])
                times.append(t_b + 1e-3 * (t1 - t_b))
        f = S["f"]
        if src:
            tq = [t1 - dt + c_ * dt for c_ in (1 / 6, 0.5, 5 / 6)]
            ld = src_load(tq, active)
            tot = float(ld.sum())                        # = int q dx over the active part (the P1 functions sum to 1)
            if tot > 0:
                # the power, for the share of the step in which the source is on (until 2026-12-25 for the whole step)
                f = f + float(src["Q"]) * sum(goldak_centre(src, t_) is not None for t_ in tq) / len(tq) * ld / tot
        Tval = S["Tval"].copy()
        Tval[S["idle"]] = T[S["idle"]]
        if S["linear"]:
            # no latent heat anywhere: (C / dt + K) T = C / dt T_old + f - one factorisation per active set and step length
            if lu is None or lu_dt != dt:
                lu_dt = dt
                free = np.setdiff1d(np.arange(N), S["D"])
                A = (sp.diags(S["C"] / dt) + S["Kt"]).tocsr()
                lu = (free, spla.splu(A[free][:, free].tocsc()), A[free][:, S["D"]].tocsr())
            free, fac, Afd = lu
            Tn = T.copy()
            Tn[S["D"]] = Tval[S["D"]]
            rhs = (S["C"] / dt * T + f)[free] - Afd @ Tn[S["D"]]
            Tn[free] = fac.solve(rhs)
            its.append(1)
        elif tabs:
            Tn = table_step(S, tabs, S["stiff"], f, Tval, T, dt, kstep, its)
        else:
            Tn = _newton_heat_step(S["C"], S["lat"], S["ts"], S["rng"], S["on"], S["Kt"], f, S["D"], Tval, T, dt,
                                   kstep, its)
        # solidification time: the last fall through the solidus, interpolated in the step
        down = S["on"] & (T >= S["ts"]) & (Tn < S["ts"])
        if np.any(down):
            fr_ = (T[down] - S["ts"][down]) / np.maximum(T[down] - Tn[down], 1e-30)
            t_solid[down] = t1 - dt + fr_ * dt
        up = S["on"] & (Tn >= S["ts"])
        t_solid[up] = np.nan                       # molten again (welding passes): not solid yet
        was_liq |= up
        T = Tn
        Tpeak = np.maximum(Tpeak, T)
        if kstep % max(n // 10, 1) == 0:
            print(f"  step {kstep} / {n} (t {t1:.4g} s): {len(its)} Newton iterations so far, "
                  f"{time.time() - t_start:.1f} s", flush=True)
        ptimes.append(t1)
        pT.append(T[probes].copy())
        if kstep in keep:
            frames.append(T.copy())
            lfr.append(smooth_fraction(T, S["ts"], S["rng"], S["on"])[0])
            times.append(t1)
    notes = [f"scikit-fem enthalpy solver: {n} steps of {min(dts):.4g} to {max(dts):.4g} s, {len(its)} Newton iterations"
             + (f", {n_act} activation events" if n_act else "")]
    t_solid[~was_liq] = np.nan
    out = dict(solver="scikit-fem", times=np.array(times), frames=np.array(frames), liquid_frames=np.array(lfr),
               temp=T, liquid=lfr[-1], t_solid=t_solid, Tpeak=Tpeak, was_liquid=was_liq,
               probe_t=np.array(ptimes), probe_T=np.array(pT), notes=np.array(notes),
               seconds=time.time() - t_start)
    np.savez_compressed(job["out"], **out)
    print(notes[0], flush=True)


if __name__ == "__main__":
    with open(sys.argv[1], encoding="utf-8") as fh:
        solve(json.load(fh))
