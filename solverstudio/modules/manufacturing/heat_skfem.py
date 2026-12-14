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

    def build(active):
        """Matrices for the set of active elements."""
        K = cond.assemble(b, k=b0.interpolate(kE * active))
        C = lumped.assemble(b, c=b0.interpolate(rcE * active))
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
        for ld in loads:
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
                q = float(ld["value"]) / a.sum()
                np.add.at(f, tt.ravel(), np.repeat(q * a / 3.0, 3))
            elif ld["kind"] == "convection":
                h = float(ld["value"]) * 1e-6
                rob = rob + sp.csr_matrix((h * vals, (rows, cols)), shape=(N, N))
                np.add.at(f, tt.ravel(), np.repeat(h * float(ld["value2"]) * a / 3.0, 3))
        idle = vol <= 1e-300                       # nodes of no active element: held until they are activated
        D.append(np.nonzero(idle)[0])
        D = np.unique(np.concatenate(D)) if D else np.array([], np.int64)
        Kt = (K + rob + sum(tcr_mats, sp.csr_matrix((N, N)))).tocsr()
        return dict(Kt=Kt, C=C, lat=lat, on=on, ts=ts, rng=np.maximum(tl - ts, 1e-9), f=f, D=D, Tval=Tval, vol=vol,
                    idle=idle, linear=not bool(np.any(on)))

    n = max(int(job["n_steps"]), 1)
    dt = float(job["t_end"]) / n
    T = np.asarray(z["T0"], float).copy()
    active = (t_on < 0.0).astype(float)             # (a layer due at t = 0 is born in the first step)
    S = build(active)
    held = S["D"][~S["idle"][S["D"]]]
    T[held] = S["Tval"][held]
    probes = np.asarray(job.get("probes", []), np.int64)
    every = max(n // int(job.get("n_frames", 60)), 1)
    F0 = smooth_fraction(T, S["ts"], S["rng"], S["on"])[0]
    frames, lfr, times = [T.copy()], [F0.copy()], [0.0]
    ptimes, pT = [0.0], [T[probes].copy()]
    Tpeak = T.copy()
    t_solid = np.full(N, np.nan)
    was_liq = S["on"] & (T >= S["ts"])
    its, n_act, lu = [], 0, None
    for kstep in range(1, n + 1):
        t1 = kstep * dt
        new_act = (t_on < t1 - 1e-12).astype(float)
        if np.any(new_act != active):
            C_old = S["C"]
            active = new_act
            S = build(active)
            # the new elements bring their heat at T_dep: a node they share with the part so far takes the
            # capacity-weighted mean (energy conserved exactly), a new node T_dep
            add = S["C"] - C_old
            grow = add > 1e-12 * max(float(S["C"].max()), 1e-300)
            T[grow] = (C_old[grow] * T[grow] + add[grow] * T_dep) / S["C"][grow]
            Tpeak[grow] = np.maximum(Tpeak[grow], T[grow])
            n_act += 1
            lu = None
        f = S["f"]
        if src:
            ld = src_load([t1 - dt + c_ * dt for c_ in (1 / 6, 0.5, 5 / 6)], active)
            tot = float(ld.sum())                        # = int q dx over the active part (the P1 functions sum to 1)
            if tot > 0:
                f = f + float(src["Q"]) * ld / tot
        Tval = S["Tval"].copy()
        Tval[S["idle"]] = T[S["idle"]]
        if S["linear"]:
            # no latent heat anywhere: (C / dt + K) T = C / dt T_old + f - one factorisation per active set
            if lu is None:
                free = np.setdiff1d(np.arange(N), S["D"])
                A = (sp.diags(S["C"] / dt) + S["Kt"]).tocsr()
                lu = (free, spla.splu(A[free][:, free].tocsc()), A[free][:, S["D"]].tocsr())
            free, fac, Afd = lu
            Tn = T.copy()
            Tn[S["D"]] = Tval[S["D"]]
            rhs = (S["C"] / dt * T + f)[free] - Afd @ Tn[S["D"]]
            Tn[free] = fac.solve(rhs)
            its.append(1)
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
        if kstep % every == 0 or kstep == n:
            frames.append(T.copy())
            lfr.append(smooth_fraction(T, S["ts"], S["rng"], S["on"])[0])
            times.append(t1)
    notes = [f"scikit-fem enthalpy solver: {n} steps of {dt:.4g} s, {len(its)} Newton iterations"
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
