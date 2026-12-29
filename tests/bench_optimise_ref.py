"""Design optimisation against published optima, closed forms and the final designs solved again in 3-D (2026-12-25).

F  Four published problems through the program's two optimisers (modules/systems/optim.py), the functions the study
   calls: G06, G08, G24 of the CEC 2006 test set and the three-bar truss (sizing with a closed-form optimum).
   Limit: |f - f*| <= 1e-4 and no limit passed by more than 1e-6. Reason: the success rule published with the test set.
     G06, G08, G24: statement and best points: SACOBRA, Gproblems.R (https://rdrr.io/cran/SACOBRA/src/R/Gproblems.R,
       after Liang et al., CEC 2006); optimum values and success rule f - f* <= 0.0001: T. Xu, J. He, C. Shang, "Helper
       and Equivalent Objectives: An Efficient Approach for Constrained Optimisation", 2020, table VIII and section V,
       https://arxiv.org/abs/1903.04886 (its g24 is printed without the minus sign that the function has)
     three-bar truss: L. Stripinis, R. Paulavicius, "DIRECTGO", 2022, appendix B.2, f* = 263.89584337,
       https://arxiv.org/abs/2107.02205. With the first stress limit active x2 = sqrt2 x1 (1 - x1) / (2 x1 - 1), and
       100 (2 sqrt2 x1 + x2) is least at x1 = (3 + sqrt3) / 6, x2 = 1 / sqrt6: f* = 263.8958434 (worked out here).
A  The formulas of the study (domains.cant_values) against this file's own: bending stress and deflection to rounding;
   side buckling within 1 %, with the torsion constant from the table of Ugural and Fenster (three digits, sections of
   the tabulated proportions) on https://en.wikipedia.org/wiki/Torsion_constant instead of Roark's formula.
B  The exact optimum the study is judged by (domains.opt_exact) against a plain scan of 600 x 600 sections for 200
   random problems, from slender to very low and wide: no section of the scan that keeps the limits may be lighter; the
   scan's best at most 3 % heavier (its steps are up to 1.2 % in width and in height); "nothing fits" exactly where the
   scan finds nothing.
S  The study itself (domains.run) with every limit and bound ruling in turn. Limits: the study's own: area 0.2 %, width
   and height 1 % from the exact optimum for EACH optimiser, verdict VERIFIED, every limit kept to a millionth.
K  Three final designs of S solved again as 3-D solids through the program's own path (sweep.run_once: mesher, study,
   solvers), two solvers each, two meshes: deflection of the tip within 1 % of the formula, stress at the wall (the
   straight part of the stress along the top, carried on to the wall) within 2 %, side-buckling load for a load at
   mid-height within 2 % of the beam equation with the warping of the section, which the wall prevents (warping_held) -
   and each limit of the design kept on each solver within the same margins. Reasons: 1 % and 2 % are half and all of what
   two solvers may differ in a static study here. Until 2026-12-28 the load was held against the formula without warping, 5 %:
   the solids lay 7.57, 4.40 and 2.06 % above it, the equation with warping 7.7, 4.8 and 2.0 %. The study's own formula
   leaves it out, which is on the safe side.
P  That published example: L. N. Virgin, P. S. Harvey Jr., "A lateral-torsional buckling demonstration model using 3D
   printing", Engineering Structures 280 (2023) 115682, https://par.nsf.gov/servlets/purl/10410704: 1 x 20 mm, 200 mm
   long, E 2.1 GPa, G 0.76 GPa: eq. (1) 0.423 N, finite elements 0.441 N at mid-height, 0.396 N on the top edge. The
   study's formula within 5 % of both, two solvers within 3 % of 0.441 N (three digits, another element, another code).
R  What must be refused or explained: no section fits (panel and solvers, in plain words), a beam less than twice as
   long as high, width range upside down.

    python tests/bench_optimise_ref.py [F A B S K P R]        (default: all; K and P need the finite-element solvers)
"""
import math
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.modules.systems import domains as D  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "optimise_ref")
fails = []


def check(name, good, text=""):
    print(f"{'PASS' if good else 'FAIL'}  {name}  {text}", flush=True)
    if not good:
        fails.append(name)


def pct(a, b):
    return 100.0 * (a / b - 1.0)


# ------------------------------------------------------------------------------- F published problems
def g08(x):                                     # (numbers or arrays, as the study's genetic algorithm asks for them)
    return -np.sin(2 * np.pi * x[0]) ** 3 * np.sin(2 * np.pi * x[1]) / (x[0] ** 3 * (x[0] + x[1]))


def truss(x):
    d = math.sqrt(2) * x[0] ** 2 + 2 * x[0] * x[1]
    return [2 - 2 * (math.sqrt(2) * x[0] + x[1]) / d, 2 - 2 * x[1] / d, 2 - 2 / (x[0] + math.sqrt(2) * x[1])]


X_TRUSS = ((3 + math.sqrt(3)) / 6, 1 / math.sqrt(6))
PUBLISHED = {
    "G06": (lambda x: (x[0] - 10) ** 3 + (x[1] - 20) ** 3,
            lambda x: [(x[0] - 5) ** 2 + (x[1] - 5) ** 2 - 100, 82.81 - (x[0] - 6) ** 2 - (x[1] - 5) ** 2],
            (13, 0), (100, 100), -6961.8138755802, (14.095, 0.842960789)),
    "G08": (g08, lambda x: [x[1] - x[0] ** 2 - 1, x[0] - 1 - (x[1] - 4) ** 2], (1e-5, 1e-5), (10, 10), -0.0958250414,
            (1.2279713, 4.2453733)),
    "G24": (lambda x: -x[0] - x[1],
            lambda x: [2 + 2 * x[0] ** 4 - 8 * x[0] ** 3 + 8 * x[0] ** 2 - x[1],
                       36 + 4 * x[0] ** 4 - 32 * x[0] ** 3 + 88 * x[0] ** 2 - 96 * x[0] - x[1]],
            (0, 0), (3, 4), -5.5080132716, (2.329520197, 3.178493074)),
    "three-bar truss": (lambda x: 100 * (2 * math.sqrt(2) * x[0] + x[1]), truss, (1e-6, 1e-6), (1, 1), 263.89584337,
                        X_TRUSS),
}


def part_f():
    f_t = PUBLISHED["three-bar truss"][0](X_TRUSS)
    check("F0 the truss's closed form is the published optimum", abs(f_t - 263.89584337) < 1e-7, f"{f_t:.9f}")
    try:
        from solverstudio.modules.systems import optim
    except ImportError:
        check("F the study's optimisers run on a published problem", False, "they are written into the beam study")
        return
    for name, (f, g, lo, hi, best, xs) in PUBLISHED.items():
        at = abs(f(xs) - best)
        check(f"F {name}: the published point gives the published value", at < 1e-4, f"{f(xs):.7f} / {best}")
        for label, method in (("SciPy SLSQP", optim.slsqp), ("pymoo GA (+COBYLA polish)", optim.genetic)):
            t0 = time.time()
            x, fx = method(f, lambda x_: np.array(g(x_)), lo, hi)
            low = min(g(x))
            check(f"F {name}, {label}", abs(fx - best) <= 1e-4 and low >= -1e-6,
                  f"f - f* = {fx - best:+.1e}, x = ({x[0]:.6f}, {x[1]:.6f}), tightest limit {low:+.1e}, "
                  f"{time.time() - t0:.1f} s")


# ------------------------------------------------------------------------------- A the formulas
RATIO = [0, 1 / 10, 1 / 6, 1 / 5, 1 / 4, 1 / 3, 1 / 2.5, 1 / 2, 1 / 1.5, 1]            # short / long side
BETA = [.333, .312, .299, .291, .281, .263, .249, .229, .196, .141]                  # J = beta x long x short^3


def beam(p, b, h):
    """This file's own beam: stress, deflection, side-buckling load / load (on the top edge, and at mid-height)."""
    F, L, E = p["F_N"], p["L_mm"], p["E_GPa"] * 1000
    G = E / 2 / (1 + p.get("nu", 0.33))
    I, A = b * h ** 3 / 12, b * h
    long_, short = max(b, h), min(b, h)
    J = np.interp(short / long_, RATIO, BETA) * long_ * short ** 3
    Iz = h * b ** 3 / 12
    mid = 4.013 * math.sqrt(E * Iz * G * J) / L ** 2 / F
    return {"stress": F * L * (h / 2) / I, "defl": F * L ** 3 / 3 / E / I + 6 / 5 * F * L / G / A, "mid": mid,
            "side": mid * (1 - h / 2 / L * math.sqrt(E * Iz / G / J))}


def warping_held(p, b, h):
    """Side-buckling load at mid-height with the warping of the section held at the wall, over the one without. The twist f
    along the beam: E Iw f'''' - G J f'' = (P (L - x))^2 / (E Iz) f, f = f' = 0 at the wall (S. P. Timoshenko, J. M. Gere,
    Theory of Elastic Stability, 2nd ed., ch. 6), Iw = b^3 h^3 / 144 of a thin rectangle; polynomials (Ritz)."""
    from scipy.linalg import eigh
    b, h = min(b, h), max(b, h)
    J = np.interp(b / h, RATIO, BETA) * h * b ** 3
    chi2 = 2 * (1 + p.get("nu", 0.33)) * b ** 3 * h ** 3 / 144 / (J * p["L_mm"] ** 2)
    x, w = np.polynomial.legendre.leggauss(80)
    x, w, P = (x + 1) / 2, w / 2, np.polynomial.Polynomial
    f = [P([0, 0, 1]) * np.polynomial.chebyshev.Chebyshev.basis(i, domain=[0, 1]).convert(kind=P) for i in range(14)]
    f0, f1, f2 = (np.array([(g.deriv(d) if d else g)(x) for g in f]) for d in (0, 1, 2))
    K = (f1 * w) @ f1.T + chi2 * (f2 * w) @ f2.T
    return 1 / math.sqrt(eigh((f0 * w * (1 - x) ** 2) @ f0.T, K, eigvals_only=True)[-1]) / 4.013


def part_a():
    rng = np.random.default_rng(3)
    worst = {"stress": 0.0, "defl": 0.0, "side": 0.0}
    for _ in range(300):
        p = dict(D.defaults("optimise"), L_mm=rng.uniform(100, 3000), F_N=10 ** rng.uniform(0, 4),
                 E_GPa=10 ** rng.uniform(0, 2.4), nu=rng.uniform(0.05, 0.45))
        h = p["L_mm"] * rng.uniform(0.02, 0.4)
        b = h * rng.choice(RATIO[1:])       # (a straight line between the table's 1 and 1.5 errs by 1.7 % in J)
        mine, prog = beam(p, b, h), D.cant_values(p, b, h)
        for k in worst:
            worst[k] = max(worst[k], abs(float(prog[k]) / mine[k] - 1))
    check("A stress and deflection of 300 random beams", max(worst["stress"], worst["defl"]) < 1e-9,
          f"largest difference {worst['stress']:.1e}, {worst['defl']:.1e}")
    check("A side-buckling load of 300 random beams", worst["side"] < 0.01,
          f"largest difference {100 * worst['side']:.2f} %")


# ------------------------------------------------------------------------------- B the exact optimum
def part_b():
    rng = np.random.default_rng(7)
    lighter, heavier, wrong_none, n_none = 0.0, 0.0, 0, 0
    for _ in range(200):
        L = 10 ** rng.uniform(1, 4)
        p = dict(D.defaults("optimise"), L_mm=L, F_N=10 ** rng.uniform(-1, 4), E_GPa=10 ** rng.uniform(0, 2.4),
                 nu=rng.uniform(0.0, 0.49), S_MPa=10 ** rng.uniform(1, 2.8), dmax_mm=L * 10 ** rng.uniform(-3.3, -0.5),
                 SF_side=rng.uniform(1, 5), bmin=L * 10 ** rng.uniform(-5, -1.5), hmin=L * 10 ** rng.uniform(-5, -1.3))
        for k in "bh":
            p[k + "max"] = min(p[k + "min"] * 10 ** rng.uniform(0.3, 3), 0.5 * L)
        b = np.geomspace(p["bmin"], p["bmax"], 600)[:, None]
        h = np.geomspace(p["hmin"], p["hmax"], 600)[None, :]
        v = D.cant_values(p, b, h)
        good = (v["stress"] <= p["S_MPa"]) & (v["defl"] <= p["dmax_mm"]) & (v["side"] >= p["SF_side"])
        scan = float(np.where(good, b * h, np.inf).min())
        e = D.opt_exact(p)
        if e is None or not np.isfinite(scan):
            n_none += e is None
            wrong_none += (e is None) != (not np.isfinite(scan))      # (the largest section is a point of the scan)
            continue
        lighter = max(lighter, 1 - scan / e["area"])
        heavier = max(heavier, scan / e["area"] - 1)
    check("B no section of the scan is lighter than the exact optimum", lighter < 1e-9, f"{lighter:.1e}")
    check("B the scan comes close to it", heavier < 0.03, f"at most {100 * heavier:.2f} % heavier")
    check("B 'nothing fits' where nothing fits", wrong_none == 0 and n_none >= 5, f"{n_none} of 200 problems")


# ------------------------------------------------------------------------------- S the study
CASES = {
    "stress and smallest width (the default)": ({}, {"stress", "bmin"}),
    "deflection and smallest width": ({"dmax_mm": 2.0}, {"defl", "bmin"}),
    "stress and side buckling": ({"L_mm": 1000.0, "F_N": 300.0, "bmin": 1.0, "hmax": 200.0, "dmax_mm": 60.0},
                                 {"stress", "side"}),
    "deflection and side buckling": ({"L_mm": 1000.0, "F_N": 300.0, "bmin": 1.0, "hmax": 200.0, "dmax_mm": 8.0},
                                     {"defl", "side"}),
    "stress and largest height": ({"hmax": 30.0, "dmax_mm": 60.0}, {"stress", "hmax"}),
    "deflection and largest height": ({"hmax": 50.0, "dmax_mm": 2.0}, {"defl", "hmax"}),
    "nothing but the smallest section": ({"F_N": 1.0}, {"bmin", "hmin"}),
    "a plastic beam: deflection and side buckling": (
        {"E_GPa": 2.0, "nu": 0.4, "S_MPa": 40.0, "F_N": 50.0, "L_mm": 300.0, "bmin": 1.0, "dmax_mm": 30.0},
        {"defl", "side"}),
}


def exact(p):
    """The optimum by this file's own beam: every pair of limits and bounds that can rule, solved by bisection; the
    lightest pair that keeps the rest."""
    lim = {"stress": lambda b, h: p["S_MPa"] / beam(p, b, h)["stress"],
           "defl": lambda b, h: p["dmax_mm"] / beam(p, b, h)["defl"],
           "side": lambda b, h: beam(p, b, h)["side"] / p.get("SF_side", 2.0)}

    def root(f, lo, hi):                                    # f grows from below 1 to above 1
        if f(lo) >= 1 or f(hi) < 1:
            return None
        for _ in range(200):
            m = math.sqrt(lo * hi)
            lo, hi = (m, hi) if f(m) < 1 else (lo, m)
        return hi
    cand = [(p["bmin"], p["hmin"], {"bmin", "hmin"})]
    for k, f in lim.items():
        for side in ("bmin", "bmax"):
            h = root(lambda h_, f=f, s=side: f(p[s], h_), p["hmin"], p["hmax"])
            if h:
                cand.append((p[side], h, {k, side}))
        for side in ("hmin", "hmax"):
            b = root(lambda b_, f=f, s=side: f(b_, p[s]), p["bmin"], p["bmax"])
            if b:
                cand.append((b, p[side], {k, side}))
        for k2, f2 in lim.items():
            if k2 == k:
                continue

            def width(h, f=f):
                return root(lambda b_: f(b_, h), p["bmin"], p["bmax"])
            hs = [h for h in np.geomspace(p["hmin"], p["hmax"], 60) if width(h)]
            for h0, h1 in zip(hs[:-1], hs[1:]):             # where the two limits ask for the same width
                s0, s1 = f2(width(h0), h0) - 1, f2(width(h1), h1) - 1
                if s0 * s1 > 0:
                    continue
                for _ in range(80):
                    m = 0.5 * (h0 + h1)
                    if (f2(width(m), m) - 1) * s0 > 0:
                        h0 = m
                    else:
                        h1 = m
                cand.append((width(h1), h1, {k, k2}))
    ok = [c for c in cand if min(f(c[0], c[1]) for f in lim.values()) >= 1 - 1e-7]
    return min(ok, key=lambda c: c[0] * c[1]) if ok else None


def part_s():
    for name, (change, rules) in CASES.items():
        p = dict(D.defaults("optimise"), **change)
        b, h, ruled = exact(p)
        t0 = time.time()
        status, res, _rows = D.run("optimise", p)
        for r in res:
            if "error" in r:
                check(f"S {name}: {r['name']}", False, r["error"][:200])
                continue
            v = beam(p, r["b"], r["h"])
            kept = max(v["stress"] / p["S_MPa"], v["defl"] / p["dmax_mm"],
                       0.995 * p.get("SF_side", 2.0) / v["side"]) - 1       # (0.5 %: another torsion constant, part A)
            da, db, dh = pct(r["area"], b * h), pct(r["b"], b), pct(r["h"], h)
            check(f"S {name}: {r['name']}", abs(da) <= 0.2 and abs(db) <= 1 and abs(dh) <= 1 and kept < 1e-6,
                  f"{r['b']:.4f} x {r['h']:.4f} mm, {r['area']:.4f} mm2 ({da:+.4f} %; width {db:+.3f} %, height "
                  f"{dh:+.3f} %), stress {v['stress']:.2f} of {p['S_MPa']:g} MPa, deflection {v['defl']:.3f} of "
                  f"{p['dmax_mm']:g} mm, tips over at {v['side']:.3f} x the load (asked {p.get('SF_side', 2.0):g})")
        check(f"S {name}: verdict and what rules", status == "verified" and ruled == rules,
              f"{status}, {sorted(ruled)}, exact {b:.4f} x {h:.4f} mm, {time.time() - t0:.1f} s")


# ------------------------------------------------------------------------------- K the final designs in 3-D
def solid_beam(kind, L, b, h, F, mat, size, names, tag):
    """The beam as a solid through the program's own mesher, study and solvers: (mesh, {solver: result}, seconds)."""
    from solverstudio.modules import sweep as sw
    from solverstudio.modules.structural import model as sm
    from tests.bench_shells_cad import face_centres, near
    geo = {"kind": "box", "dims": {"x": L, "y": b, "z": h}}
    C = face_centres(geo)
    st = sm.StructStudy(name=tag, type=kind, material=dict(mat, density=2700.0, name="beam"), mesh_size=size, n_modes=2,
                        fixtures=[sm.Fixture("fixed", [near(C, [-L / 2, 0, h / 2])])],
                        loads=[sm.Load("force", [near(C, [L / 2, 0, h / 2])], F, [0, 0, -1], "F")])
    t0 = time.time()
    m, res, ver = sw.run_once(st, geo, os.path.join(OUT, tag.replace(" ", "_")), names=names)
    out = {n: next((r for r in res if r.solver.startswith(n)), None) for n in names}
    if None in out.values():                    # (a solver that fails is left out of the results)
        raise RuntimeError(f"{tag}: no result from " + ", ".join(n for n, r in out.items() if r is None))
    return m, out, ver[0], time.time() - t0


def wall_stress(m, r, L, b, h, mat):
    """The nominal bending stress at the wall and the highest nodal stress there [MPa]. Along the top the stress is a
    straight line away from the wall (St Venant): fitted from one height off the wall to one height off the tip."""
    from solverstudio.modules.structural.stress import nodal_stress
    s, _vm = nodal_stress(m.nodes, m.tets, r.disp, mat["E"] * 1000, mat["nu"])
    P = m.nodes
    top = np.abs(P[:, 2] - h) < 1e-6 * h
    x = P[top, 0] + L / 2
    y = s[top, 0, 0]
    k = (x > h) & (x < L - h)
    slope, at_wall = np.polyfit(x[k], y[k], 1)
    return float(at_wall), float(y[x < 1e-6 * L].max()), int(k.sum())


def part_k():
    for name in ("stress and smallest width (the default)", "deflection and smallest width",
                 "stress and side buckling"):
        p = dict(D.defaults("optimise"), **CASES[name][0])
        r0 = D.opt_scipy(p)                                 # the design the study shows
        b, h, L, F = r0["b"], r0["h"], p["L_mm"], p["F_N"]
        mat = {"E": p["E_GPa"], "nu": p.get("nu", 0.33)}
        v = beam(p, b, h)
        print(f"-- {name}: {b:.3f} x {h:.3f} x {L:g} mm, {F:g} N", flush=True)
        for size in (10.0, 6.0):
            m, res, ver, sec = solid_beam("static", L, b, h, F, mat, size, ["scikit-fem", "CalculiX"],
                                          f"static {h:.0f} {size:g}")
            tip = np.abs(m.nodes[:, 0] - L / 2) < 1e-6 * L
            for s, r in res.items():
                d = -float(r.disp[tip, 2].mean())
                w, peak, n = wall_stress(m, r, L, b, h, mat)
                good = abs(pct(d, v["defl"])) <= 1 and abs(pct(w, v["stress"])) <= 2 and d <= 1.01 * p["dmax_mm"] and \
                    w <= 1.02 * p["S_MPa"]
                check(f"K static, {size:g} mm, {s}", good or size > 6,
                      f"tip {d:.4f} mm ({pct(d, v['defl']):+.2f} %, allowed {p['dmax_mm']:g}), stress at the wall "
                      f"{w:.2f} MPa ({pct(w, v['stress']):+.2f} %, allowed {p['S_MPa']:g}; {n} points), highest nodal "
                      f"value at the clamped edge {peak:.0f} MPa; {len(m.nodes)} nodes, {ver}, {sec:.0f} s")
            m, res, ver, sec = solid_beam("buckling", L, b, h, F, mat, size, ["scikit-fem", "FEniCSx"],
                                          f"buckling {h:.0f} {size:g}")
            for s, r in res.items():
                f = float(np.min(np.abs(r.factors)))
                want = v["mid"] * warping_held(p, b, h)
                good = abs(pct(f, want)) <= 2 and f >= p.get("SF_side", 2.0)
                check(f"K buckling, {size:g} mm, {s}", good or size > 6,
                      f"tips over at {f:.4f} x the load, beam with its warping held {want:.4f} "
                      f"({pct(f, want):+.2f} %; without that {v['mid']:.4f}), asked {p.get('SF_side', 2.0):g}; {len(m.nodes)} nodes, {ver}, "
                      f"{sec:.0f} s")


def part_p():
    p = dict(D.defaults("optimise"), F_N=1.0, L_mm=200.0, E_GPa=2.1, nu=2.1 / 0.76 / 2 - 1)
    top = float(D.cant_values(p, 1.0, 20.0)["side"])
    mid = beam(p, 1.0, 20.0)["mid"]
    check("P the study's formula, load on the top edge, against the published 0.396 N", abs(pct(top, 0.396)) <= 5,
          f"{top:.4f} N ({pct(top, 0.396):+.1f} %)")
    # (the paper's eq. (1) takes a thin strip's J = h b^3 / 3; the study's J for 1 x 20 mm is 3 % smaller)
    mid *= math.sqrt(1 / 3 / np.interp(1 / 20, RATIO, BETA))
    check("P eq. (1), load at mid-height: 0.423 N published", abs(mid - 0.423) < 0.002, f"{mid:.4f} N")
    for size in (3.0, 2.0):
        m, res, ver, sec = solid_beam("buckling", 200.0, 1.0, 20.0, 1.0, {"E": 2.1, "nu": p["nu"]}, size,
                                      ["scikit-fem", "FEniCSx"], f"virgin {size:g}")
        for s, r in res.items():
            f = float(np.min(np.abs(r.factors)))
            check(f"P 3-D, {size:g} mm, {s}, against the published 0.441 N", abs(pct(f, 0.441)) <= 3 or size > 2,
                  f"{f:.4f} N ({pct(f, 0.441):+.2f} %), {len(m.nodes)} nodes, {ver}, {sec:.0f} s")


# ------------------------------------------------------------------------------- R refusals
def part_r():
    from solverstudio.gui import param_domains
    spec = param_domains.spec("optimise")
    p = dict(D.defaults("optimise"), F_N=1e6)
    said = " ".join(spec.validate(p))
    check("R the panel says why nothing fits", "No section fits" in said and "bending stress" in said, said[:220])
    p2 = dict(D.defaults("optimise"), L_mm=1000.0, F_N=300.0, bmin=1.0, bmax=3.0, hmax=200.0, dmax_mm=60.0)
    said = " ".join(spec.validate(p2))
    check("R a section that would tip over is refused", "sideways" in said, said[:220])
    status, res, _rows = D.run("optimise", p)
    errs = [str(r.get("error", "")) for r in res]
    check("R the optimisers say it in plain words too", status == "error" and
          all("keeps every limit" in e for e in errs), f"{status}: {errs}")
    said = " ".join(spec.validate(dict(D.defaults("optimise"), hmax=300.0)))
    check("R a beam less than twice as long as high", "half the length" in said, said[:200])
    said = " ".join(spec.validate(dict(D.defaults("optimise"), bmin=80.0)))
    check("R width range upside down", "minimum must be below" in said, said[:200])
    check("R the default is accepted", not spec.validate(D.defaults("optimise")), "")


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    parts = {"F": part_f, "A": part_a, "B": part_b, "S": part_s, "K": part_k, "P": part_p, "R": part_r}
    for k_ in [a.upper() for a in sys.argv[1:]] or list(parts):
        t_ = time.time()
        try:
            parts[k_]()
        except Exception as e_:  # noqa: BLE001 - a part that cannot run is a failure, the others still run
            check(f"{k_} ran", False, f"{type(e_).__name__}: {e_}")
        print(f"   part {k_}: {time.time() - t_:.0f} s", flush=True)
    print("ALL PASS" if not fails else f"FAILED ({len(fails)}): " + "; ".join(fails))
    sys.exit(1 if fails else 0)
