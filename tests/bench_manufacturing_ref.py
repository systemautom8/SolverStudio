"""Manufacturing study (casting, welding, additive) against published solutions and measured data, each case on two or more
meshes or time steps, through the study's own path (mesher, process.run / mech.prepare + mech.run, both solver chains).

    python tests/bench_manufacturing_ref.py [R1 R2 R3 R3b R4 R5 R7]

Every limit below was written down, with its reason, before the first run of its case (2026-12-25). Where nothing else is said
a result may be off by the verdict's own band (3 % for temperatures, times and fusion sizes, 5 % for stress): a result the
window calls verified must not be farther from the truth than two solvers may be from each other.

R1 a slab of metal at its melting point freezing from both sides, the walls at two temperatures: Neumann's one-phase solution
   from each wall until the fronts meet - total solidification time, the last point to freeze, solidification times and
   temperatures inside, the share still liquid half way
     E. Ozcan, S. Kollmannsberger, J. Jomo, E. Rank, arXiv:1809.07663, eqs 22-24 (front X = 2 lambda sqrt(alpha t))
R2 a wall cooled by convection on one side, insulated on the other (Biot number 1): the series solution
     J. H. Lienhard V, J. H. Lienhard IV, A Heat Transfer Textbook, 6th edition, Phlogiston Press (2024), eq. (5.36) page 207
     with Table 5.1 (page 206) and Table 5.2 (page 219), https://ahtt.mit.edu/wp-content/uploads/2024/04/AHTTv600.pdf
R3 Goldak's double ellipsoid moving over a thick block: exact temperatures at five points over the whole pass, the largest
   temperature, width and depth of the zone above a given peak temperature; time steps from 0.08 to 1 source length of travel;
   R3b a path with a corner on a side face, preheated, starting late
     V. D. Fachinotti, A. Cardona, Semi-analytical solution of the thermal field induced by a moving double-ellipsoidal
     welding heat source in a semi-infinite body, Mecanica Computacional XXVII (2008) 1519-1530, eqs 1 and 15-17,
     https://amcaonline.org.ar/ojs/index.php/mc/article/download/1502/1467
R4 a 316L bar held at both ends and heated four times (Satoh test): MEASURED residual stress after every cooling
     L. Depradeux, thesis INSA Lyon (2004), in code_aster V7.22.140 (HSNV140) pages 3-8,
     https://ericca.uqtr.ca/fr14.4/man_v/v7/v7.22.140.pdf
R5 a column built in three layers on a cooled plate, rollers on its sides: temperature, residual stress, plastic strain and
   distortion against the one-dimensional solution (series for the temperature; at every height the elastic-plastic answer of
   metal that cannot shrink sideways). Own derivation, checked in the case itself against two closed forms.
R7 how many load steps a moving weld needs: the same temperatures handed over in 4 to 32 load steps
"""
import copy
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
from scipy.special import erf  # noqa: E402

from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model  # noqa: E402
from solverstudio.modules.manufacturing import exact, process  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "manufacturing_ref")
RESULTS = {}


def report(tag, ok, text):
    print(f"{tag} {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    RESULTS.setdefault(tag, []).append(bool(ok))
    return ok


def metal(name, rho, k, c, melt=None, latent=0.0, **kw):
    """Material dict; melt = (solidus, liquidus)."""
    m = materials.Material(name, rho, 200.0, 0.3, 0, 0, 0).to_dict()
    m.update(k_wmk=k, cp=c, **kw)
    if melt:
        m.update(latent_heat=latent, t_solidus=melt[0], t_liquidus=melt[1])
    return m


def study(tag, mat, t_end, n, mfg, quadratic=True, t_init=20.0):
    st = model.StructStudy(name=tag, type="manufacturing", material=mat, quadratic=quadratic)
    st.conductivity, st.cp, st.t_end, st.n_steps, st.t_init = mat["k_wmk"], mat["cp"], t_end, n, t_init
    st.mfg = mfg
    return st


def runs(st, m, tag, solvers):
    out = {}
    for n in solvers:
        t0 = time.time()
        try:
            out[n] = process.run(n, st, m, os.path.join(OUT, tag, n.replace(" ", "_")))
            print(f"  {tag} {n}: {time.time() - t0:.0f} s", flush=True)
        except Exception as e:  # noqa: BLE001
            report(tag.split("_")[0], False, f"{n} failed: {e}")
    return out


def box(tag, dims, size, mode="mesh2", p0=None, refine=None, curv=0.3):
    if p0 is None:
        geo = {"kind": "box", "path": "", "dims": dict(zip("xyz", dims)), "scale_to_mm": 1.0}
    else:
        geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0,
               "dims": {"parts": [{"kind": "box", "p0": list(p0), "size": list(dims), "name": "Block"}]}}
    if refine:
        geo["refine"] = refine
    return mesher.run_mesher(geo, mode, size, curv, os.path.join(OUT, tag, "mesh"))


def trend(tag, what, errs, enough):
    """errs: {solver: [error on the coarse, ..., on the fine set-up]}: the error falls, or is already below `enough`."""
    for n, e in errs.items():
        ok = len(e) > 1 and (abs(e[-1]) < abs(e[0]) or abs(e[-1]) < enough)
        report(tag, ok, f"{n}: {what} coarse to fine " + " -> ".join(f"{v * 100:+.2f} %" for v in e)
               + f" [falls, or below {enough * 100:g} %]")


# -------------------------------------------------------------------------------------------------------- R1 casting
def r1(solvers):
    """One-phase Neumann from two walls. Limits: solidification times 3 % (the verdict's band), the last point within one edge of
    the linear elements (the program names a mesh node), temperatures inside the solid 1 % of melting - wall, the share still
    liquid 3 % of the casting. Set-ups: 4 mm and 60 steps, 2 mm and 120 steps (10-node), 1 mm 4-node and 120 steps."""
    RHO, K, C, LAT, TM, T1, T2, L = 2700.0, 100.0, 1000.0, 390e3, 660.0, 20.0, 340.0, 40.0
    kap = K / (RHO * C) * 1e6                                         # mm^2 / s
    lam1, lam2 = (brentq(lambda x: x * math.exp(x * x) * math.erf(x) - C * (TM - Tw) / LAT / math.sqrt(math.pi), 1e-6, 3.0)
                  for Tw in (T1, T2))
    t_ex = (L / (2 * math.sqrt(kap) * (lam1 + lam2))) ** 2
    x_ex = L * lam1 / (lam1 + lam2)
    mat = metal("R1 metal", RHO, K, C, (TM - 0.5, TM + 0.5), LAT)
    pr = [[-L / 2 + 8, 0, 2], [L / 2 - 8, 0, 2]]
    errs, share = {}, {}
    for lab, size, mode, n, edge in (("4 mm, 60 steps", 4.0, "mesh2", 60, 2.0), ("2 mm, 120 steps", 2.0, "mesh2", 120, 1.0),
                                     ("4-node 1 mm, 120 steps", 1.0, "mesh", 120, 1.0)):
        m = box(f"R1_{size:g}{mode}", (L, 4, 4), size, mode)
        st = study("r1", mat, 1.1 * t_ex, n, {"process": "casting", "t_pour": TM + 0.5, "t_mould": 20.0, "probes": pr}, mode == "mesh2")
        st.loads = [model.Load("temperature", [m.find_face([-L / 2, 0, 2])], T1),
                    model.Load("temperature", [m.find_face([L / 2, 0, 2])], T2)]
        for s, r in runs(st, m, f"R1_{size:g}{mode}", solvers).items():
            g = r.mfg
            tt = g.get("t_total", float("nan"))
            x_last = g.get("last_xyz", [float("nan")] * 3)[0] + L / 2
            X = m.nodes[g["probe_nodes"]][:, 0] + L / 2
            t_pr = np.asarray(g["t_solid"])[g["probe_nodes"]]
            t_p_ex = np.array([(X[0] / (2 * lam1)) ** 2 / kap, ((L - X[1]) / (2 * lam2)) ** 2 / kap])
            it = int(np.argmin(np.abs(np.asarray(g["probe_t"]) - 0.9 * t_ex)))
            tq = float(g["probe_t"][it])
            T_ex = np.array([Tw + (TM - Tw) * math.erf(d / (2 * math.sqrt(kap * tq))) / math.erf(l_)
                             for Tw, d, l_ in ((T1, X[0], lam1), (T2, L - X[1], lam2))])
            eT = (np.asarray(g["probe_T"])[it] - T_ex) / np.array([TM - T1, TM - T2])
            report("R1", abs(tt / t_ex - 1) < 0.03 and abs(x_last - x_ex) <= edge and np.abs(t_pr / t_p_ex - 1).max() < 0.03
                   and np.abs(eT).max() < 0.01, f"{s}, {lab}: solid after {tt:.4f} s (exact {t_ex:.4f}, {(tt / t_ex - 1) * 100:+.2f} %), "
                   f"last point at x {x_last:.2f} mm (exact {x_ex:.2f}), 8 mm from the walls solid after {t_pr[0]:.4f} / {t_pr[1]:.4f} s "
                   f"({t_p_ex[0]:.4f} / {t_p_ex[1]:.4f}), temperature there at {tq:.2f} s off by {eT[0] * 100:+.2f} / {eT[1] * 100:+.2f} % "
                   f"[3 % on times, {edge:g} mm on the place, 1 % on temperatures]")
            if mode == "mesh2":
                errs.setdefault(s, []).append(tt / t_ex - 1)
        if size == 2.0:
            st.t_end, st.n_steps = 0.5 * t_ex, n // 2
            ex = 1.0 - math.sqrt(0.5)
            for s, r in runs(st, m, "R1_half", solvers).items():
                share[s] = r.mfg["still_liquid"]
                report("R1", abs(share[s] - ex) < 0.03 and "t_total" not in r.mfg, f"{s}: half way in time {share[s] * 100:.2f} % of the "
                       f"casting still liquid (exact {ex * 100:.2f}) [3 % of the casting]; no solidification time is claimed")
    trend("R1", "total solidification time", errs, 0.005)
    # long time steps: both solvers use the same backward Euler rule and agree with each other whatever its error is
    m = box("R1_steps", (L, 4, 4), 2.0)
    few = {}
    for n in (5, 10, 20, 40):
        st = study("r1", mat, 1.1 * t_ex, n, {"process": "casting", "t_pour": TM + 0.5, "t_mould": 20.0, "probes": pr})
        st.loads = [model.Load("temperature", [m.find_face([-L / 2, 0, 2])], T1),
                    model.Load("temperature", [m.find_face([L / 2, 0, 2])], T2)]
        for s, r in runs(st, m, "R1_steps", solvers).items():
            few.setdefault(s, []).append((n / 1.1, r.mfg.get("t_total", float("nan")) / t_ex - 1))
    for s, rows in few.items():
        print(f"  R1 {s}: error of the total solidification time by time steps until it is solid: "
              + ", ".join(f"{n:.0f}: {e * 100:+.2f} %" for n, e in rows), flush=True)
        report("R1", all(abs(e) < 0.03 for n, e in rows if n >= process.FREEZE_STEPS), f"{s}: from {process.FREEZE_STEPS} time steps on "
               "(the program asks for them) the total time is within 3 %")


# -------------------------------------------------------------------------------------------------- R2 convection
def wall_series(xi, Fo, Bi, n=60):
    """(T - Ta) / (Ti - Ta) in a wall of half-thickness L, xi = x / L from the insulated middle: eq. (5.36), Table 5.1."""
    lam = np.array([brentq(lambda z: z * math.tan(z) - Bi, i * math.pi + 1e-12, (i + 0.5) * math.pi - 1e-12) for i in range(n)])
    A = 2 * np.sin(lam) / (lam + np.sin(lam) * np.cos(lam))
    return float((A * np.exp(-lam ** 2 * Fo) * np.cos(lam * xi)).sum()), lam[0], A[0]


def r2(solvers):
    """Limit 1 % of the starting difference to the room (a third of the verdict's band, as for the other exact temperature
    fields), at the insulated middle, half way and at the cooled face, from Fourier number 0.05 on (before it the coarse mesh
    has no more than one element in the cooled layer). Set-ups: 5 mm and 50 steps, 2.5 mm and 100 steps - the second with a
    metal that has melting data (the other solution path of both solvers), then 4-node 2.5 mm."""
    RHO, K, C, L, TI, TA = 7800.0, 50.0, 500.0, 20.0, 500.0, 20.0
    H = K / (L * 1e-3)                                                # Biot number 1
    kap = K / (RHO * C) * 1e6
    t_end = L ** 2 / kap
    _v, l1, a1 = wall_series(0.0, 1.0, 1.0)
    report("R2", abs(l1 - 0.86033) < 1e-5 and abs(a1 - 1.1191) < 1e-4, f"the series itself: first root {l1:.5f}, coefficient {a1:.4f} "
           "(Table 5.2 at Biot 1: 0.86033, 1.1191)")
    errs = {}
    for lab, size, mode, n, mat in (
            ("5 mm, 50 steps", 5.0, "mesh2", 50, metal("R2 steel", RHO, K, C)),
            ("2.5 mm, 100 steps, metal with melting data", 2.5, "mesh2", 100, metal("R2 steel", RHO, K, C, (1400.0, 1450.0), 2.7e5)),
            ("4-node 2.5 mm, 100 steps", 2.5, "mesh", 100, metal("R2 steel", RHO, K, C))):
        m = box(f"R2_{size:g}{mode}", (L, 5, 5), size, mode)
        st = study("r2", mat, t_end, n, {"process": "casting", "t_pour": TI, "t_mould": 20.0,
                                         "probes": [[-L / 2, 0, 2.5], [0, 0, 2.5], [L / 2, 0, 2.5]]}, mode == "mesh2")
        st.loads = [model.Load("convection", [m.find_face([L / 2, 0, 2.5])], H, value2=TA)]
        for s, r in runs(st, m, f"R2_{size:g}{mode}", solvers).items():
            xi = (m.nodes[r.mfg["probe_nodes"]][:, 0] + L / 2) / L
            tt, TT = np.asarray(r.mfg["probe_t"]), np.asarray(r.mfg["probe_T"])
            sel = np.nonzero(tt * kap / L ** 2 >= 0.05)[0]
            ex = np.array([[TA + (TI - TA) * wall_series(x, tt[i] * kap / L ** 2, 1.0)[0] for x in xi] for i in sel])
            e = np.abs(TT[sel] - ex).max(axis=0) / (TI - TA)
            report("R2", e.max() < 0.01, f"{s}, {lab}: wall cooled by convection (Biot 1), largest error over Fourier 0.05 to 1 at x / L = "
                   + ", ".join(f"{x:.2f}: {v * 100:.2f} %" for x, v in zip(xi, e)) + f"; at the end {TT[-1][0]:.2f} / {TT[-1][-1]:.2f} degC "
                   f"middle / face (exact {ex[-1][0]:.2f} / {ex[-1][-1]:.2f}) [1 % of start - room]")
            if mode == "mesh2":
                errs.setdefault(s, []).append(float(e.max()))
    trend("R2", "largest temperature error", errs, 0.002)


# ------------------------------------------------------------------------------------------------ R3 moving source
def double_ellipsoid_T(P, t, Q, rho, c, k, v, a, b, cf, cr, ff, fr, t0=0.0, t1=None, n=16):
    """Temperature rise (K) at the points P (x along the travel, y across, z into the part; mm) at time t (s) of Goldak's double
    ellipsoid of power Q (W, all of it in the half space z >= 0) that runs from x = 0 with speed v (mm/s) from t0 to t1
    (None: still on): eqs 15 to 17 of Fachinotti and Cardona, integrated over the source's time t' by Gauss-Legendre in
    u = sqrt(t - t')."""
    P = np.atleast_2d(np.asarray(P, float))
    kap = k / (rho * c) * 1e6                                         # mm^2 / s
    out = np.zeros(len(P))
    if t <= t0:
        return out
    lo_ = math.sqrt(max(t - (t if t1 is None else min(t, t1)), 0.0))
    hi_ = math.sqrt(t - t0)
    xg, wg = np.polynomial.legendre.leggauss(n)
    edges = lo_ + (hi_ - lo_) * np.concatenate([[0.0], np.geomspace(1e-3, 1.0, 24)])
    u = np.concatenate([0.5 * (q - p) * xg + 0.5 * (q + p) for p, q in zip(edges[:-1], edges[1:])])
    w = np.concatenate([0.5 * (q - p) * wg for p, q in zip(edges[:-1], edges[1:])]) * 2 * u
    x, y, z = P.T
    for ui, wi in zip(u, w):
        tau = max(ui * ui, 1e-14)
        s = x - v * (t - tau - t0)
        D = 12 * kap * tau
        g = np.exp(-3 * y ** 2 / (D + a * a) - 3 * z ** 2 / (D + b * b)) / np.sqrt((D + a * a) * (D + b * b))
        for ci, f_, sg in ((cf, ff, 1.0), (cr, fr, -1.0)):
            out += wi * g * f_ * np.exp(-3 * s ** 2 / (D + ci * ci)) / np.sqrt(D + ci * ci) * (
                1 + sg * erf(ci * s / (2 * np.sqrt(kap * tau) * np.sqrt(D + ci * ci))))
    return 3 * math.sqrt(3) * Q / (rho * c * 1e-9 * math.pi * math.sqrt(math.pi)) * out


R3 = dict(Q=400.0, rho=8000.0, c=500.0, k=15.0, v=5.0, a=3.6, b=3.0, cf=3.0, cr=6.0, ff=2 / 3, fr=4 / 3)      # 316-like
R3_PATH = (10.0, 22.0)


def r3_mesh(size):
    x0, x1 = R3_PATH
    ref = [{"center": [x, 0, 0], "radius": 4.5, "thickness": 5.0, "size": size} for x in np.arange(x0 - 4.0, x1 + 4.1, 2.0)]
    return box(f"R3_{size:g}", (33, 11, 11), 4.0, p0=(0, 0, -11), refine=ref)


def r3_study(n, mat):
    x0, x1 = R3_PATH
    mfg = {"process": "welding", "power": R3["Q"] / 2, "speed": R3["v"], "path": [[x0, 0, 0], [x1, 0, 0]],
           "depth_dir": [0, 0, -1], "probes": [[16, 0, 0], [16, 2.5, 0], [16, 0, -2.5], [20, 1, 0], [12, 0, 0]]}
    mfg.update({q: R3[q] for q in ("a", "b", "cf", "cr", "ff", "fr")})
    st = study("r3", mat, (x1 - x0) / R3["v"], n, mfg)
    return st


def r3(solvers):
    """Half a block (y >= 0) with half the power; no latent heat (the solution is linear), sides far enough away: the mirror image
    of the source in the nearest side adds less than 1e-5 of its peak. Limits: every point at every time step, and the
    largest temperature, within 3 % of the largest rise (the verdict's band); width and depth of the zone above a peak
    temperature 5 % (the verdict's band for sizes in mm). The program's own rule for the mesh along a weld path is 0.7 of the
    Gaussian width (0.86 mm here); the step rule of process.issues is taken from this case's own table."""
    k3 = {q: R3[q] for q in ("Q", "rho", "c", "k", "v", "a", "b", "cf", "cr", "ff", "fr")}
    x0, x1 = R3_PATH
    t_end = (x1 - x0) / R3["v"]
    # the published formula against the repository's Gaussian kernel for equal front and rear lengths
    P = np.array([[6.0, 0, 0], [10, 2, 0], [12, 0, 2], [13, 0, 0]])
    one = dict(k3, cf=3.0, cr=3.0, ff=1.0, fr=1.0)
    A_ = double_ellipsoid_T(P, t_end, **one)
    B_ = exact.gauss_source_T(P * [1e-3, 1e-3, -1e-3], t_end, one["Q"], one["rho"], one["c"], one["k"], one["v"] * 1e-3, one["a"] * 1e-3,
                              one["b"] * 1e-3, one["cf"] * 1e-3)
    report("R3", np.abs(A_ / B_ - 1).max() < 1e-6, f"eq. 15 with equal front and rear lengths against the Gaussian heat kernel of W1: "
           f"{np.abs(A_ / B_ - 1).max():.1e} [1e-6]")

    def T_ex(X, t):
        X = np.atleast_2d(X)
        return 20.0 + double_ellipsoid_T(np.column_stack([X[:, 0] - x0, X[:, 1], -X[:, 2]]), t, **k3)
    xs = np.linspace(x0, x1 + 2, 141)
    top = max(float(T_ex(np.column_stack([xs, xs * 0, xs * 0]), t).max()) for t in np.linspace(0.6, 1.0, 5) * t_end)
    mat = metal("R3 steel, no latent heat", R3["rho"], R3["k"], R3["c"])
    table = {}
    for size, steps in ((1.22, (24,)), (0.86, (4, 8, 16, 48))):
        m = r3_mesh(size)
        print(f"  R3 mesh {size:g} mm: {len(m.nodes)} nodes", flush=True)
        for n in steps:
            st = r3_study(n, mat)
            st.loads = [model.Load("convection", [m.find_face([33, 5.5, -5.5])], 1e-9, value2=20.0)]
            for s, r in runs(st, m, f"R3_{size:g}", solvers).items():
                X = m.nodes[r.mfg["probe_nodes"]]
                tt, TT = np.asarray(r.mfg["probe_t"]), np.asarray(r.mfg["probe_T"])
                ex = np.array([T_ex(X, t) if t > 0 else np.full(len(X), 20.0) for t in tt])
                e = float(np.abs(TT - ex).max()) / (top - 20.0)
                ep = (float(r.mfg["Tmax"]) - top) / (top - 20.0)
                table.setdefault(s, []).append((size, n, e, ep))
                line = (f"{s}, {size:g} mm ({size / (R3['cf'] / math.sqrt(6)):.2f} Gaussian widths), {(x1 - x0) / n:.2f} mm of travel per step "
                        f"({(x1 - x0) / n / R3['cf']:.2f} cf): five points over the pass within {e * 100:.2f} %, largest temperature "
                        f"{r.mfg['Tmax']:.1f} degC (exact {top:.1f}, {ep * 100:+.2f} %)")
                if n >= 16:
                    report("R3", e < 0.03 and abs(ep) < 0.03, line + " [3 % of the largest rise]")
                else:
                    print("  R3 " + line + " (long steps: shown, not judged)", flush=True)
    for s, rows in table.items():
        fine = [r_ for r_ in rows if r_[0] == 0.86]
        report("R3", abs(fine[-1][2]) < abs(fine[0][2]), f"{s}: error of the five points falls with the step, " + " -> ".join(
            f"{(x1 - x0) / n / R3['cf']:.2f} cf {e * 100:.2f} %" for _h, n, e, _p in fine))
    # width and depth of the zone above a peak temperature (the fusion zone's own route: a metal that melts there, with next to
    # no latent heat, 1 J/kg)
    T_liq = 20.0 + 0.45 * (top - 20.0)
    tq = np.linspace(0.2, 1.0, 33) * t_end

    def reach(ax):
        d = np.linspace(0.2, 6.0, 30)
        pk = []
        for q in d:
            X = np.zeros((len(xs[::4]), 3))
            X[:, 0], X[:, ax] = xs[::4], q if ax == 1 else -q
            pk.append(max(float(T_ex(X, t).max()) for t in tq))
        return float(np.interp(-T_liq, -np.array(pk), d))
    w_ex, d_ex = reach(1), reach(2)
    mat2 = metal("R3 steel, 1 J/kg", R3["rho"], R3["k"], R3["c"], (T_liq - 1.0, T_liq), 1.0)
    m = r3_mesh(0.86)
    st = r3_study(24, mat2)
    st.loads = [model.Load("convection", [m.find_face([33, 5.5, -5.5])], 1e-9, value2=20.0)]
    for s, r in runs(st, m, "R3_fusion", solvers).items():
        g = r.mfg
        ew, ed = g["fz_width"] / w_ex - 1, g["fz_depth"] / d_ex - 1
        report("R3", abs(ew) < 0.05 and abs(ed) < 0.05 and g["fz_one_side"], f"{s}: zone above {T_liq:.0f} degC reaches {g['fz_width']:.3f} mm to the "
               f"side (exact {w_ex:.3f}, {ew * 100:+.2f} %) and {g['fz_depth']:.3f} mm deep (exact {d_ex:.3f}, {ed * 100:+.2f} %), half model "
               f"recognised: {g['fz_one_side']} [5 %]")


def r3b(solvers):
    """The same source with Goldak's usual fractions 0.6 / 1.4 on the side face x = 0 of a block (depth direction +x), along y and
    then, around a corner, along z; preheated to 200 degC, starting after 0.5 s. Exact: the sum of the two legs. Limit 3 % of
    the largest rise. Mesh 1.22 mm (one Gaussian width) near the path, 0.5 mm of travel per step; no second mesh (R3 has it)."""
    k3 = dict({q: R3[q] for q in ("Q", "rho", "c", "k", "v", "a", "b", "cf", "cr")}, ff=0.6, fr=1.4)
    P0, P1, P2 = np.array([0.0, 9, 9]), np.array([0.0, 19, 9]), np.array([0.0, 19, 19])
    ta, tb, tc = 0.5, 2.5, 4.5
    pts = [p for a_, b_ in ((P0 + [0, -4, 0], P1), (P1, P2 + [0, 0, 3])) for p in np.linspace(a_, b_, 7)]
    ref = [{"center": [float(v) for v in p], "radius": 4.0, "thickness": 5.0, "size": 1.22} for p in pts]
    m = box("R3b", (11, 29, 29), 4.5, p0=(0, 0, 0), refine=ref)
    print(f"  R3b mesh: {len(m.nodes)} nodes", flush=True)
    mat = metal("R3 steel, no latent heat", R3["rho"], R3["k"], R3["c"])
    mfg = {"process": "welding", "power": R3["Q"], "speed": R3["v"], "path": [list(map(float, p)) for p in (P0, P1, P2)],
           "depth_dir": [1, 0, 0], "t_weld0": ta, "probes": [[0, 14, 9], [0, 14, 11.5], [2.5, 14, 9], [0, 19, 14], [0, 17, 11], [0, 19, 9]]}
    mfg.update({q: k3[q] for q in ("a", "b", "cf", "cr", "ff", "fr")})
    st = study("r3b", mat, tc, 40, mfg, t_init=200.0)
    st.loads = [model.Load("convection", [m.find_face([11, 14.5, 14.5])], 1e-9, value2=200.0)]

    def T_ex(X, t):
        X = np.atleast_2d(X)
        one = np.column_stack([X[:, 1] - 9.0, X[:, 2] - 9.0, X[:, 0]])
        two = np.column_stack([X[:, 2] - 9.0, X[:, 1] - 19.0, X[:, 0]])
        return 200.0 + double_ellipsoid_T(one, t, t0=ta, t1=tb, **k3) + double_ellipsoid_T(two, t, t0=tb, t1=tc, **k3)
    ys = np.linspace(9, 19, 101)
    top = max(float(T_ex(np.column_stack([ys * 0, ys * 0 + 19, ys]), t).max()) for t in (3.5, 4.0, 4.5))
    top = max(top, float(T_ex(np.column_stack([ys * 0, ys, ys * 0 + 9]), tb).max()))
    for s, r in runs(st, m, "R3b", solvers).items():
        X = m.nodes[r.mfg["probe_nodes"]]
        tt, TT = np.asarray(r.mfg["probe_t"]), np.asarray(r.mfg["probe_T"])
        ex = np.array([T_ex(X, t) if t > ta else np.full(len(X), 200.0) for t in tt])
        e = np.abs(TT - ex).max(axis=0) / (top - 200.0)
        report("R3b", e.max() < 0.03, f"{s}: path with a corner on a side face, preheated to 200 degC, source on from 0.5 s: six points over "
               f"the whole pass within {e.max() * 100:.2f} % of the largest rise ({top - 200:.0f} K); before the start "
               f"{TT[int(np.searchsorted(tt, 0.45)) - 1].max():.3f} degC; largest temperature {r.mfg['Tmax']:.1f} (exact {top:.1f}) [3 %]")


# ------------------------------------------------------------------------------------------ R4 measured residual stress
def r4(_solvers):
    """MEASURED: 303, 316, 325 and 327 MPa after the four coolings. The study gets what a user has: the steel's tensile test at
    room temperature (yield 286 MPa, slope 2400 MPa, E 195.6 GPa) and the expansion; how the strength falls with temperature
    is the program's own table for 316 (SCI P413), not this steel's. Limit 10 %, the source's own tolerance on the measured
    values. Set-ups: 4 and 12 load steps for every heating and every cooling; the finer one also against the program's 1-D
    solution of the same model within 1 % of the yield strength (are the solvers solving what mech.py says they do?)."""
    from solverstudio.modules.manufacturing import hot, mech
    import check_review_1224_mfg as cr
    cr.OUT = OUT
    m, fx = cr.held_bar("R4")
    st = cr.satoh_study(fx)
    em = mech.element_mech(st, m)
    H = float(em["H"][0])
    table = em["hot"][0]
    got = {}
    for n in (4, 12):
        for cyc in (1, 2, 3, 4):
            if n == 4 and cyc in (2, 3):
                continue
            path = cr.satoh_path(cyc, n)
            again = [i for i, t in enumerate(path) if t >= hot.anneal(st.material, 1370.0)[0]]
            one = mech.uniaxial_constrained(195600.0, st.alpha, 286.0, H, [t - 20.0 for t in path], hot=table, T_ref=20.0,
                                            again=again[-1:])[-1]
            for s in ("scikit-fem", "CalculiX"):
                try:
                    v = cr.bar_stress(st, m, path, f"R4_{n}_{cyc}", s)[0]
                except Exception as e:  # noqa: BLE001
                    report("R4", False, f"{s} failed: {e}")
                    continue
                got[s, n, cyc] = v
                want = cr.SATOH["measured"][cyc - 1]
                ok = abs(v / want - 1) < 0.10 and (n < 12 or abs(v - one) < 0.01 * 286.0)
                report("R4", ok, f"{s}, {n} load steps per heating: after heating {cyc} ({cr.SATOH['peaks'][cyc - 1]:g} degC) and cooling "
                       f"{v:.1f} MPa (measured {want:g}, {(v / want - 1) * 100:+.1f} %; the model in 1-D {one:.1f}) [10 % measured"
                       + (", 1 % of yield to 1-D]" if n >= 12 else "]"))
    for s in ("scikit-fem", "CalculiX"):
        if (s, 4, 4) in got and (s, 12, 4) in got:
            d = abs(got[s, 12, 4] - got[s, 4, 4]) / 286.0
            report("R4", d < 0.02, f"{s}: 4 to 12 load steps change the last value by {d * 100:.2f} % of the yield strength [2 %]")


# ---------------------------------------------------------------------------------------------------- R5 additive column
def build_1d(L0, d, n_lay, TL, t_end, T0, Td, kap, E, nu, al, sy, H, hot, n_t=80, n_sub=12, n_modes=400, n_z=24):
    """A column built layer by layer on a plate whose bottom x = 0 is held at T0, kept from widening (rollers on its sides),
    free along the build direction: exact temperature (series), then at every height the biaxial elastic-plastic answer.
      T(x, t) = T0 + sum b_n sin(l_n x) exp(-kap l_n^2 (t - t_k)),  l_n = (n + 1/2) pi / L,  after layer k was laid at t_k
      stress in the plane of the layers  s = -E / (1 - nu) (al (T - Tb) + p / 2),  yield |s - X| = sy k(T),  dX = H k(T) dp
      strain along the build direction   e = -2 nu s / E + al (T - Tb) - p
    (Tb: temperature at which the metal was laid, T0 for the plate.) Returns dict: x, T, s, eq (sum of |dp|), u at t_end,
    and T_at(x, t)."""
    xg, wg = np.polynomial.legendre.leggauss(n_z)
    # every body in panels that get finer towards both ends (a new layer changes the temperature at its foot at once)
    cut = 0.5 * np.r_[0.0, 0.5 ** np.arange(8, -1, -1)]
    cut = np.r_[cut, 1 - cut[-2::-1]]
    def points(a, b):
        e = a + (b - a) * cut
        return (np.concatenate([0.5 * (q - p) * xg + 0.5 * (q + p) for p, q in zip(e[:-1], e[1:])]),
                np.concatenate([0.5 * (q - p) * wg for p, q in zip(e[:-1], e[1:])]))
    n = np.arange(n_modes)
    X, W = points(0.0, L0)
    T, Tb = np.full(len(X), float(T0)), np.full(len(X), float(T0))
    p, eq, back, s = (np.zeros(len(X)) for _ in range(4))
    body = np.zeros(len(X), int)
    u_birth = [0.0]                                     # displacement of the foot of body j when it was laid
    series = []
    kT = lambda v: np.interp(v, hot[0], hot[1])
    Eb = E / (1 - nu)

    def feet(e):
        """Displacement of the foot of every body, and at every point."""
        u, foot, f = np.zeros(len(X)), [], 0.0
        for j in range(body.max() + 1):
            q = body == j
            foot.append(f)
            base = f - u_birth[j]
            o = np.cumsum(W[q] * e[q])
            u[q] = base + o - 0.5 * W[q] * e[q]          # (to the middle of each point's own weight)
            f = base + o[-1]
        return u, foot, f
    for k in range(n_lay):
        t0 = k * TL
        t1 = (k + 1) * TL if k < n_lay - 1 else t_end
        xs, ws = points(L0 + k * d, L0 + (k + 1) * d)
        e = -2 * nu * s / E + al * (T - Tb) - p
        _u, _f, top = feet(e)
        u_birth.append(top)
        X, W = np.r_[X, xs], np.r_[W, ws]
        T, Tb = np.r_[T, np.full(len(xs), float(Td))], np.r_[Tb, np.full(len(xs), float(Td))]
        p, eq, back, s = (np.r_[v, np.zeros(len(xs))] for v in (p, eq, back, s))
        body = np.r_[body, np.full(len(xs), k + 1)]
        L = L0 + (k + 1) * d
        lam = (n + 0.5) * np.pi / L
        S = np.sin(np.outer(X, lam))
        b = 2 / L * (S * (W * (T - T0))[:, None]).sum(0)
        series.append((t0, L, lam, b))
        for tau in (t1 - t0) * np.geomspace(1e-5, 1.0, n_t):
            Tn = T0 + S @ (b * np.exp(-kap * lam ** 2 * tau))
            for q in range(1, n_sub + 1):
                Ti = T + (Tn - T) * q / n_sub
                rel = -Eb * (al * (Ti - Tb) + p / 2) - back
                f = np.maximum(np.abs(rel) - sy * kT(Ti), 0.0)
                h = H * kT(Ti)
                dp = np.sign(rel) * f / (Eb / 2 + h)
                p, back, eq = p + dp, back + h * dp, eq + np.abs(dp)
            T = Tn
            s = -Eb * (al * (T - Tb) + p / 2)
    e = -2 * nu * s / E + al * (T - Tb) - p
    u, foot, top = feet(e)

    def T_at(x, t):
        t0, L, lam, b = [q for q in series if q[0] <= t + 1e-9][-1]
        return np.where(np.asarray(x) <= L + 1e-9, T0 + np.sin(np.outer(np.atleast_1d(x), lam)) @ (b * np.exp(-kap * lam ** 2 * (t - t0))), np.nan)
    return dict(x=X, T=T, s=s, eq=eq, p=p, u=u, body=body, foot=foot, top=top, T_at=T_at)



def r5(solvers):
    """Limits: residual stress at mid-height of every body within 5 % of the yield strength, displacements within 5 % of the
    largest one, plastic strain within 5 % of the largest one (the verdict's own bands), temperatures 0.4 s after every layer
    was laid and at the end within 2 % of deposition - plate temperature (as A1). Three set-ups: elements of 2, 1 and 0.5 mm
    (a layer is 2 mm) with 60 / 120 / 240 time steps and 12 / 24 / 48 load steps; the finest is judged, the others show the
    trend: the metal laid takes the temperature of the older metal at the nodes they share, over half an element."""
    RHO, K, C, E, NU, AL, SY, H = 7800.0, 30.0, 500.0, 200e3, 0.3, 12e-6, 250.0, 2000.0
    L0, D, NL, TL, T_END, T0, TD = 4.0, 2.0, 3, 2.0, 40.0, 20.0, 1000.0
    hot_ = ([20.0, 1000.0], [1.0, 0.1])
    kap = K / (RHO * C) * 1e6
    q = dict(L0=L0, d=D, n_lay=NL, TL=TL, T0=T0, Td=TD, kap=kap, E=E, nu=NU, al=AL, H=H)
    el = build_1d(sy=1e9, hot=hot_, t_end=400.0, **q)
    one = build_1d(sy=SY, hot=([20.0, 1000.0], [1.0, 1.0]), t_end=400.0, **dict(q, n_lay=1))
    p1 = (E / (1 - NU) * AL * (TD - T0) - SY) / (E / (1 - NU) / 2 + H)           # one layer, constant strength, only cooling
    report("R5", abs(el["s"][-1] / (E / (1 - NU) * AL * (TD - T0)) - 1) < 1e-6 and abs(one["s"][-1] / (SY + H * p1) - 1) < 1e-6,
           f"the reference itself: elastic layers {el['s'][-1]:.2f} MPa (E al dT / (1 - nu) = {E / (1 - NU) * AL * (TD - T0):.2f}), one "
           f"layer of constant strength {one['s'][-1]:.3f} MPa (closed form {SY + H * p1:.3f})")
    ex = build_1d(sy=SY, hot=hot_, t_end=T_END, **q)
    mat = metal("R5 metal", RHO, K, C, yield_mpa=SY, eps_u=0.1, uts_mpa=2 * SY, alpha=AL, hot_yield=[[20, 1.0], [1000, 0.1]])
    parts = [{"kind": "box", "p0": [0, -1, -1], "size": [L0, 2, 2], "name": "Build plate"}]
    parts += [{"kind": "box", "p0": [L0 + j * D, -1, -1], "size": [D, 2, 2], "name": "Wall"} for j in range(NL)]
    mids = [L0 / 2] + [L0 + (j + 0.5) * D for j in range(NL)]
    errs, S_END = {}, L0 + NL * D
    sets = ((2.0, 60, 12), (1.0, 120, 24), (0.5, 240, 48))
    for size, n, steps in sets:
        m = mesher.run_mesher({"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "dims": {"parts": parts}}, "mesh2", size, 0.3,
                              os.path.join(OUT, f"R5_{size:g}", "mesh"))
        st = study("r5", mat, T_END, n, {"process": "am", "plate_bodies": [b for b, nm in zip(m.bodies, m.body_names) if "plate" in nm.lower()],
                                         "layer": D, "layer_time": TL, "t_dep": TD, "build_dir": [1, 0, 0], "mech": True, "mech_steps": steps,
                                         "probes": [[x, 0, 0] for x in mids]}, t_init=T0)
        st.alpha, st.tangent_mpa = AL, E * H / (E + H)
        foot = m.find_face([0, 0, 0])
        st.fixtures = [model.Fixture("roller", [foot])] + [
            model.Fixture("roller", [m.find_face([x, y, z]) for x in mids for y, z in ((s_ * a, s_ * b) for s_ in (-1, 1))])
            for a, b in ((1, 0), (0, 1))]
        st.loads = [model.Load("temperature", [foot], T0)]
        em = mech_numbers(st, m)
        report("R5", abs(em[0] - SY) < 1e-9 and abs(em[1] / H - 1) < 1e-6, f"the program takes from the material: yield {em[0]:g} MPa, "
               f"hardening slope {em[1]:.4g} MPa (meant: {SY:g}, {H:g})") if size == 2.0 else None
        for s, r in runs(st, m, f"R5_{size:g}", solvers).items():
            g = r.mfg
            X = m.nodes[g["probe_nodes"]][:, 0]
            i = [int(np.argmin(np.abs(ex["x"] - x))) for x in X]
            sx = np.asarray(r.vm)[g["probe_nodes"]]
            u = np.linalg.norm(r.disp, axis=1)
            top = float(u.max())
            tp = np.asarray(g["probe_t"])
            eT = 0.0
            for t in [j * TL + 0.4 for j in range(NL)] + [T_END]:
                it = int(np.argmin(np.abs(tp - t)))
                want = ex["T_at"](X, tp[it])
                eT = max(eT, float(np.nanmax(np.abs(np.asarray(g["probe_T"])[it] - want))) / (TD - T0))
            es = float(np.abs(sx - np.abs(ex["s"][i])).max()) / SY
            eu = float(np.abs(u[g["probe_nodes"]] - np.abs(ex["u"][i])).max()) / abs(ex["top"])
            et = top / abs(ex["top"]) - 1
            ep = float(np.abs(np.asarray(r.peeq)[g["probe_nodes"]] - ex["eq"][i]).max()) / float(ex["eq"].max())
            errs.setdefault(s, []).append((es, abs(et), ep))
            line = (f"{s}, elements {size:g} mm, {n} time steps, {len(g['u_frames']) - 1} load steps: residual stress "
                    + " / ".join(f"{v:.1f}" for v in sx) + " MPa (exact " + " / ".join(f"{abs(v):.1f}" for v in ex["s"][i])
                    + f", within {es * 100:.2f} % of yield), top moved {top * 1000:.2f} um (exact {abs(ex['top']) * 1000:.2f}, {et * 100:+.2f} %), "
                    f"probes within {eu * 100:.2f} %, plastic strain within {ep * 100:.2f} % of the largest ({100 * ex['eq'].max():.2f} %), "
                    f"temperatures within {eT * 100:.2f} %")
            if size == sets[-1][0]:
                report("R5", es < 0.05 and abs(et) < 0.05 and eu < 0.05 and ep < 0.05 and eT < 0.02, line + " [5 %, temperatures 2 %]")
            else:
                print("  R5 " + line, flush=True)
    for s, rows in errs.items():
        for j, what in enumerate(("residual stress", "distortion", "plastic strain")):
            e = [r_[j] for r_ in rows]
            report("R5", len(e) == 3 and (e[2] < e[0] or e[2] < 0.01), f"{s}: error of the {what} coarse to fine "
                   + " -> ".join(f"{v * 100:.2f} %" for v in e) + " [falls, or below 1 %]")


def mech_numbers(st, m):
    """(yield strength, hardening slope) the stress stage takes for the first element."""
    from solverstudio.modules.manufacturing import mech
    em = mech.element_mech(st, m)
    return float(em["sy"][0]), float(em["H"][0])


# --------------------------------------------------------------------------------------- R7 load steps of a moving weld
def r7(solvers):
    """A bead on a clamped 316 plate (20 x 12 x 3 mm, 500 W, 5 mm/s, source 2.5 / 5 mm long). One temperature history, handed to
    the stress stage in 4, 8, 16 and 32 load steps as the program picks them. No outside reference: the finest is it. Limit:
    from the number of load steps the program asks for on (process.LOAD_TRAVEL) every compared stress and displacement within
    5 % of the largest one of the finest run (the verdict's band)."""
    from solverstudio.modules.manufacturing import mech
    ss = materials.get("AISI 316 Stainless, annealed").to_dict()
    ref = [{"center": [float(x), 0, 3], "radius": 3.0, "size": 1.0} for x in np.arange(-7, 7.5, 1.0)]
    m = box("R7", (20, 12, 3), 2.5, refine=ref)
    print(f"  R7 mesh: {len(m.nodes)} nodes", flush=True)
    st = model.StructStudy(name="r7", type="manufacturing", material=ss, quadratic=True, conductivity=float(ss["k_wmk"]), cp=float(ss["cp"]))
    st.t_init, st.t_end, st.n_steps = 20.0, 12.0, 96
    st.mfg = {"process": "welding", "power": 500.0, "speed": 5.0, "path": [[-6, 0, 3], [6, 0, 3]], "depth_dir": [0, 0, -1], "a": 2.5, "b": 2.5,
              "cf": 2.5, "cr": 5.0, "ff": 2 / 3, "fr": 4 / 3, "probes": [[0, 3, 3], [0, -4, 0], [9, 5, 3]], "mech": True, "mech_steps": 96}
    st.fixtures = [model.Fixture("fixed", [m.find_face([-10, 0, 1.5])])]
    st.loads = [model.Load("convection", [m.find_face([0, 0, 0])], 3000.0, value2=20.0)]
    wd = os.path.join(OUT, "R7")
    h = process.run_heat("scikit-fem", process.prepare_heat(st, m, wd), wd)
    F, tt = np.asarray(h["frames"]), np.asarray(h["times"])
    pn = process.nearest_nodes(m, st.mfg["probes"])
    for s in ("scikit-fem", "CalculiX"):
        rows = []
        for M in (4, 8, 16, 32):
            s2 = copy.deepcopy(st)
            s2.mfg["mech_steps"] = M
            keep = np.r_[0, process.time_grid(s2, M)[1]]
            d = os.path.join(wd, f"{s}_{M}")
            t0 = time.time()
            try:
                r = mech.run(s, mech.prepare(st, m, F[keep], tt[keep], np.full(len(m.tets), -np.inf), d), d)
            except Exception as e:  # noqa: BLE001
                report("R7", False, f"{s} with {M} load steps failed: {e}")
                continue
            u = np.linalg.norm(r["disp"], axis=1)
            rows.append((M, process.travel(s2)[1], np.r_[u.max(), u[pn]], np.r_[r["vm"].max(), np.asarray(r["vm"])[pn]], time.time() - t0))
        if len(rows) < 4:
            continue
        uf, vf = rows[-1][2], rows[-1][3]
        for M, tr, u, v, sec in rows:
            eu, ev = np.abs(u - uf).max() / uf.max(), np.abs(v - vf).max() / vf.max()
            line = (f"{s}, {M} load steps ({tr:.2f} mm of travel in one, {tr / 2.5:.2f} cf): largest distortion {u[0] * 1000:.2f} um, von Mises "
                    + " / ".join(f"{x:.0f}" for x in v) + f" MPa (largest, probes); against {rows[-1][0]} steps {eu * 100:.2f} % / {ev * 100:.2f} % "
                    f"({sec:.0f} s)")
            if tr <= process.LOAD_TRAVEL * 2.5 * (1 + 1e-9):
                report("R7", eu < 0.05 and ev < 0.05, line + " [5 % of the largest]")
            else:
                print("  R7 " + line + " (fewer than the program asks for)", flush=True)


CASES = {"R1": r1, "R2": r2, "R3": r3, "R3b": r3b, "R4": r4, "R5": r5, "R7": r7}


def main(args):
    which = [a for a in args if a in CASES] or list(CASES)
    solvers = [n for n in process.SOLVERS if n in process.available()]
    report("solvers", len(solvers) == 2, f"thermal solvers {solvers}")
    for c in which:
        t0 = time.time()
        try:
            CASES[c](solvers)
        except Exception as e:  # noqa: BLE001 - one broken case must not hide the others
            import traceback
            traceback.print_exc()
            report(c, False, f"stopped: {type(e).__name__}: {e}")
        print(f"  {c}: {time.time() - t0:.0f} s", flush=True)
    bad = [k for k, v in RESULTS.items() if not all(v)]
    print("ALL PASS" if not bad else f"SOME FAIL: {bad}")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    sys.exit(main(sys.argv[1:]))
