"""Benchmarks of the 3-D free-surface study on CAD against exact answers and measurements: DualSPHysics 6.0 (graphics
card, unofficial build) and SPlisHSPlasH 3.0, each engine judged on its own, through the program's own path (CAD
parts, mesher, study, engine, verdict). The older cases F1 - F4 are in tests/bench_sph3d.py.

The cases, the limits and their reasons were written on 2026-12-25, before the first run. dp: the particle spacing.
The limit "half a spacing" for every position, level and depth: a particle stands for a cube of water one spacing
wide, so a surface made of particles is not known better than to half of it; the verdict of the study
(modules/sph3d/known.py) uses the same limit. This file measures with its own few lines, not with known.py, which is
under test here as well. The level of water at rest is read by weight: what stands above a height 2 to 3 dp below it
is the particles there times their volume (the highest particle of every column reads disordered water low, by up to
0.45 dp: tests/check_sph3d.py, C9).

R1 Flat box, 120 x 120 x 60 mm, of 250, 500 and 750 kg/m3 (exact): let go 10 mm above its place in a tank of 300 x
   300 mm it comes to rest 15, 30 and 45 mm deep and level (metacentric height +57.5, +25 and +19.2 mm: it is stable;
   the cube of F1 is not). Limits: depth 0.5 dp; tilt so small that its farthest corner is within 0.5 dp; at 500
   kg/m3 the error at 6 mm must be smaller than at 12 mm, or both below 1 mm; and the study's verdict on the pair
   must be VERIFIED. Source: fraction under water = density of the body / density of the fluid - OpenStax, University
   Physics vol. 1, sec. 14.4
   (openstax.org/books/university-physics-volume-1/pages/14-4-archimedes-principle-and-buoyancy, opened 2026-12-25);
   GM = KB + I / V - KG, and that a cube of half the density of water is unstable upright - S. Bogner and U. Ruede,
   Liquid-gas-solid flows with lattice Boltzmann: Simulation of floating bodies, sec. 3.3 and fig. 7, 12
   (arxiv.org/abs/1201.0351, opened 2026-12-25).
R2 The same box of 2700 kg/m3 (exact): it sinks and lies on the floor. Limits: at the end its lowest point is within
   1.5 dp of the floor (both engines keep solids about one spacing apart) and it has stopped (0.5 dp over the last 20
   %); verdict VERIFIED. Source: as R1 (a body denser than the fluid sinks).
R3 Moving bodies (exact kinematics):
   a) a plate across a channel moves at 0.1 m/s for 1 s: every corner on x0 + v t within 0.1 dp at every frame. The
      water in front of it keeps its volume: its mean depth grows as the free length shrinks, from 0.3 s to 1 s by
      370 / 300 = 1.233; limit 5 % on that ratio (row load.move_translate; a level read from particles of a tenth of
      the depth is known to about half of that) and at most 1 % of the water behind the plate (known.py: LOST_WATER).
   b) a blade turns once about its own centre at 60 rpm, half under water: every corner on the circle within 0.1 dp
      at every frame, right-handed about the axis given (written out here: x' = xc + (x - xc) cos + (z - zc) sin, z'
      = zc - (x - xc) sin + (z - zc) cos for the axis +y). 0.1 dp: the motion is given, nothing is resolved.
R4 A cylinder of water, 220 mm across and 250 mm high, falls apart in a tank whose walls are just 4 dp thick; 5 s
   (exact): the particles at the start hold pi r^2 h within 2 % (a row of particles at the rim is 1 % of the water);
   none is outside the walls or below the floor at the end; the water stands at V / A within 0.5 dp; its centre of
   mass at half of that within 0.5 dp. Volume of a cylinder, conservation of volume: no source needed.
R5 Sphere of 300 mm, half as dense as water, let go 90 mm (0.3 D) above its rest position (measured): M. B. Kramer et
   al., Highly Accurate Experimental Heave Decay Tests with a Floating Sphere, Energies 14 (2021) 269,
   doi.org/10.3390/en14020269; data file from ocean-energy-systems.org (datafile 55575, opened 2026-12-25; mean of 4
   repeats, scatter below 0.3 % of the drop): first lowest point at 0.398 s, -0.848 of the drop; next highest point
   at 0.782 s, +0.640. Limits: 10 % of the drop for both heights and 5 % for both times at the finer spacing, and the
   larger of the two height errors must shrink from the coarse to the fine spacing. Reason: 10 % of the drop (9 mm)
   is half a spacing at the 20 mm that a processor manages, 5 % of the time is what F4 allows between the engines.
   The tank here is 1.2 x 1.2 m and 0.6 m deep (13 x 8.4 x 0.9 m there): waves of this period (0.76 s, 0.9 m long,
   energy at 0.59 m/s) need 1.5 s to the wall and back, so the first 0.8 s do not see it.
R6 Dam break against a box (measured): SPHERIC test 2, R. Issa and D. Violeau, 3D dambreaking, ERCOFTAC SPHERIC SIG
   test case 2, release 1.1 (2006), after K. M. T. Kleefsman et al., J. Comput. Phys. 206 (2005) 363-393; opened
   2026-12-25 from DualSPHysics' official examples (examples/benchmarks/02_Dambreak/reference). Tank 3.22 x 1 x 1 m,
   water 1.228 x 1 x 0.55 m, box 0.161 x 0.403 x 0.161 m; the depth of the water at four probes on the centre line
   for 6 s (GAUGES below: mean of the measured signal over +-0.02 s every 0.25 s). Limit: root mean square difference
   10 % of the 0.55 m at every probe at the finer spacing. Reason: the band F4 uses for the front; after the hit the
   flow breaks and splashes, and 55 mm is about two spacings of 25 mm.
R7 Free fall (exact): a block of water and a box fall side by side; the centre of each is at z0 - g t^2 / 2 (g =
   9.81) within 0.5 dp at every frame until 0.15 s (110 mm). Source: W. Moebs, S. J. Ling, J. Sanny, University
   Physics vol. 1, OpenStax 2016, sec. 3.5, eq. 3.16
   (openstax.org/books/university-physics-volume-1/pages/3-5-free-fall, opened 2026-12-25).

R8 Two flat boxes, 120 x 120 x 30 mm, 250 kg/m3 each; the upper one is let go 15 mm above the lower one, which starts
   where it floats alone, 7.5 mm deep (exact): it lands on it and both come to rest, together 15 mm deep (as R1, 250
   kg/m3: the pair is the same body cut in two). Limits: the depth of the lower one 0.5 dp; the gap between the boxes
   at the end -0.5 to 1.5 dp, as in R2 (contact is a force at a distance of about one spacing in both engines, but the
   boxes must not run into each other).

    python tests/bench_sph3d_ref.py [R1] ... [R8] [--engines=dsph,splish] [--coarse]      (--coarse: one spacing only)
"""
import math
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.modules.sph3d import compare, dsph, geom, splish  # noqa: E402
from solverstudio.modules.sph3d.model import Sph3dStudy, issues  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "sph3d_ref")
RUN = {"dsph": dsph.run, "splish": splish.run}
G = 9.81
BAD, TESS = [], {}

# SPHERIC test 2, depth (m) every 0.25 s from 0 to 6 s, by the probe's distance (m) from the wall behind the water
GAUGES = {
    0.582: [0.548, 0.500, 0.427, 0.347, 0.279, 0.224, 0.182, 0.153, 0.130, 0.115, 0.104, 0.168, 0.202,
            0.209, 0.198, 0.324, 0.332, 0.257, 0.260, 0.269, 0.233, 0.218, 0.218, 0.195, 0.186],
    1.732: [0.000, 0.049, 0.097, 0.130, 0.155, 0.157, 0.144, 0.131, 0.144, 0.295, 0.270, 0.235, 0.236,
            0.210, 0.186, 0.168, 0.174, 0.165, 0.270, 0.249, 0.205, 0.214, 0.219, 0.212, 0.185],
    2.228: [0.001, 0.001, 0.098, 0.140, 0.180, 0.202, 0.238, 0.325, 0.286, 0.291, 0.281, 0.231, 0.203,
            0.199, 0.202, 0.178, 0.137, 0.161, 0.145, 0.254, 0.251, 0.221, 0.219, 0.226, 0.214],
    2.724: [0.000, 0.001, 0.001, 0.002, 0.140, 0.268, 0.338, 0.323, 0.290, 0.296, 0.323, 0.252, 0.229,
            0.222, 0.208, 0.176, 0.162, 0.154, 0.153, 0.133, 0.171, 0.182, 0.188, 0.278, 0.309]}


def report(tag, ok, text):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)
    return ok


def box(p0, size, name):
    return {"kind": "box", "p0": [float(x) for x in p0], "size": [float(x) for x in size], "name": name}


def tank(L, W, H, t):
    return [box((-t, -t, -t), (L + 2 * t, W + 2 * t, t), "Floor"), box((-t, -t, 0), (t, W + 2 * t, H), "Wall x0"),
            box((L, -t, 0), (t, W + 2 * t, H), "Wall x1"), box((0, -t, 0), (L, t, H), "Wall y0"),
            box((0, W, 0), (L, t, H), "Wall y1")]


def solve(case, parts, dp, t_end, out_dt, engine, **role):
    """One engine on one case. role: body name -> its role (a dict); the others are walls, "Water" is the water.
    Returns (study, tessellation, result, {name: tag})."""
    if case not in TESS:
        geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": False, "dims": {"parts": parts}}
        TESS[case] = geom.load(geo, os.path.join(OUT, case, "tess"))                      # (as the window loads it)
    tess = TESS[case]
    tag = {n: b for b, n in zip(tess.bodies, tess.body_names)}
    st = Sph3dStudy(name=case, dp=dp, t_end=t_end, out_dt=out_dt)
    for n, b in tag.items():
        st.bodies[str(b)] = dict(role.get(n) or {"role": "fluid" if n.startswith("Water") else "wall"})
    bad = issues(st, tess)
    if bad:
        raise RuntimeError("the study refuses the case: " + "; ".join(bad))
    r = RUN[engine](st, tess, os.path.join(OUT, case, f"{engine}_{dp:g}"), log=None)
    return st, tess, r, tag


def about(r):
    return f"{r['n_fluid']:,} water particles, {r['device']}, {r['seconds']:.0f} s"


def move(r, tag, X):
    """The points X (mm, as drawn) of a body at every frame: (frames, points, 3)."""
    R, tr = (np.asarray(x, float) for x in r["poses"][tag])
    return np.einsum("fij,pj->fpi", R, np.atleast_2d(X)) + tr[:, None, :]


def corners(p0, size):
    p0, size = np.array(p0, float), np.array(size, float)
    return np.array([p0 + size * [i, j, k] for i in (0, 1) for j in (0, 1) for k in (0, 1)])


def tail(r):
    t = np.asarray(r["t"])
    return np.nonzero(t >= 0.8 * t[-1] - 1e-9)[0]


def surface(F, dp, L, m=(0.0, 0.0), a=0.0):
    """Height (mm) of the water F (mm) in the tank of L x L, by weight. A box of half width a at m is left out, and so
    is the water within 1.5 dp of it and of the walls; over the next spacing it counts from 0 to 1 (it stands in layers
    there: so it does not matter where the edge cuts them)."""
    def weight(x, y):
        d = np.minimum(np.minimum(x, L - x), np.minimum(y, L - y))
        if a:
            d = np.minimum(d, np.maximum(abs(x - m[0]), abs(y - m[1])) - a)
        return np.clip(d / dp - 1.5, 0, 1)
    g = (np.arange(600) + 0.5) * L / 600
    area, w, z = weight(g[:, None], g[None]).mean() * L * L, weight(F[:, 0], F[:, 1]), F[:, 2]
    top = lambda z0: z0 + w[z > z0].sum() * dp ** 3 / area                              # noqa: E731
    z1 = top(np.median(z))
    return float(np.mean([top(z1 - dp * (2 + (i + 0.5) / 16)) for i in range(16)]))


def level(F, dp, keep):
    """Mean height (mm) of the water surface: the top particle of every dp column of F[keep] (mm), + dp / 2."""
    s = F[keep]
    key = np.floor(s[:, 0] / dp).astype(np.int64) * 1000003 + np.floor(s[:, 1] / dp).astype(np.int64)
    o = np.lexsort((s[:, 2], key))
    k = key[o]
    return float(s[o][np.r_[k[1:] != k[:-1], True], 2].mean()) + dp / 2


def agree(tag, st, tess, res, want="verified"):
    """The study's own verdict on the two results."""
    if len(res) == 2:
        v = compare.verdict(st, tess, res)
        report(tag, v[0] == want, f"the study says {v[0]}" + (f": {v[2][0]}" if v[2] else ""))


# -------------------------------------------------------------------------------------------------- floating, sinking
def r1(engines, coarse):
    a, c, L, h = 120.0, 60.0, 300.0, 150.0
    st = tess = None
    for rho in (250.0, 500.0, 750.0):
        d = c * rho / 1000.0                                               # Archimedes
        p0 = (90.0, 90.0, h - d + 10.0)
        parts = tank(L, L, 300, 50) + [box((0, 0, 0), (L, L, h), "Water"), box(p0, (a, a, c), "Box")]
        err = {e: [] for e in engines}
        for dp in ((12.0, 6.0) if rho == 500 and not coarse else (12.0,)):
            res = []
            for e in engines:
                try:
                    st, tess, r, tag = solve(f"R1_{rho:g}", parts, dp, 3.0, 0.05, e,
                                             Box={"role": "floating", "density": rho})
                except Exception as ex:  # noqa: BLE001
                    report(f"R1 {rho:g} kg/m3 {e}", False, f"failed: {ex}")
                    continue
                res.append(r)
                X = move(r, tag["Box"], corners(p0, (a, a, c)))
                deep = []
                for k in tail(r):
                    F = np.asarray(r["fluid"][k], float) * 1e3
                    m = X[k].mean(0)
                    deep.append(surface(F, dp, L, m, a / 2) - X[k][[0, 2, 4, 6], 2].mean())     # (its lower corners)
                got, swing = float(np.mean(deep)), float(np.ptp(deep))
                up = np.asarray(r["poses"][tag["Box"]][0])[tail(r)][:, :, 2].mean(0)
                tilt = math.degrees(math.atan2(math.hypot(up[0], up[1]), up[2]))
                lim = math.degrees(0.5 * dp / math.sqrt(2 * (a / 2) ** 2 + (c / 2) ** 2))
                err[e].append(abs(got - d))
                report(f"R1 {rho:g} kg/m3, dp {dp:g} mm, {r['engine']}", abs(got - d) <= 0.5 * dp and tilt <= lim,
                       f"{got:.2f} mm deep (swing {swing:.2f}), exact {d:.2f}: {(got - d) / dp:+.2f} dp (limit 0.5); "
                       f"tilt {tilt:.2f} degrees (limit {lim:.1f}); {about(r)}")
            agree(f"R1 {rho:g} kg/m3, dp {dp:g} mm, verdict", st, tess, res)
        for e, q in err.items():
            if len(q) == 2:
                report(f"R1 finer spacing, {e}", q[1] < q[0] or max(q) < 1.0,
                       f"error {q[0]:.2f} mm at 12 mm, {q[1]:.2f} mm at 6 mm "
                       f"(order {math.log2(max(q[0], 1e-9) / max(q[1], 1e-9)):.1f})")


def r2(engines, _coarse):
    a, c, L, h, dp = 120.0, 60.0, 300.0, 150.0, 12.0
    p0 = (90.0, 90.0, 40.0)
    parts = tank(L, L, 300, 50) + [box((0, 0, 0), (L, L, h), "Water"), box(p0, (a, a, c), "Box")]
    res, st, tess = [], None, None
    for e in engines:
        try:
            st, tess, r, tag = solve("R2", parts, dp, 1.5, 0.05, e, Box={"role": "floating", "density": 2700.0})
        except Exception as ex:  # noqa: BLE001
            report(f"R2 {e}", False, f"failed: {ex}")
            continue
        res.append(r)
        z = move(r, tag["Box"], corners(p0, (a, a, c)))[tail(r)][:, :, 2]
        low, swing = float(z[-1].min()), float(np.ptp(z, axis=0).max())
        report(f"R2 {r['engine']}", -0.5 * dp <= low <= 1.5 * dp and swing <= 0.5 * dp,
               f"lowest corner {low:.2f} mm above the floor at the end (limit {1.5 * dp:g}, not below {-0.5 * dp:g}), "
               f"moving by {swing:.2f} mm over the last 20 % (limit {0.5 * dp:g}); {about(r)}")
    agree("R2 verdict", st, tess, res)


def r8(engines, _coarse):
    a, c, L, h, rho, dp = 120.0, 30.0, 300.0, 150.0, 250.0, 12.0
    d = 2 * c * rho / 1000.0
    p1, p2 = (90.0, 90.0, h - d / 2), (90.0, 90.0, h - d / 2 + c + 15.0)
    parts = tank(L, L, 300, 50) + [box((0, 0, 0), (L, L, h), "Water"), box(p1, (a, a, c), "Lower box"),
                                   box(p2, (a, a, c), "Upper box")]
    light = {"role": "floating", "density": rho}
    for e in engines:
        try:
            _st, _tess, r, tag = solve("R8", parts, dp, 3.0, 0.05, e, **{"Lower box": light, "Upper box": light})
        except Exception as ex:  # noqa: BLE001
            report(f"R8 {e}", False, f"failed: {ex}")
            continue
        X, Y = (move(r, tag[n], corners(q, (a, a, c))) for n, q in (("Lower box", p1), ("Upper box", p2)))
        deep, gap = [], []
        for k in tail(r):
            F = np.asarray(r["fluid"][k], float) * 1e3
            deep.append(surface(F, dp, L, X[k].mean(0), a / 2) - X[k][[0, 2, 4, 6], 2].mean())
            gap.append(Y[k][[0, 2, 4, 6], 2].mean() - X[k][[1, 3, 5, 7], 2].mean())
        d1, g1 = float(np.mean(deep)), float(np.mean(gap))
        report(f"R8 {r['engine']}", abs(d1 - d) <= 0.5 * dp and -0.5 * dp <= g1 <= 1.5 * dp,
               f"the pair {d1:.2f} mm deep, exact {d:.2f} ({(d1 - d) / dp:+.2f} dp, limit 0.5); the upper box "
               f"{g1:+.2f} mm above the lower one (limits {-0.5 * dp:g} to {1.5 * dp:g}); {about(r)}")


# ------------------------------------------------------------------------------------------------------ moving bodies
def r3(engines, _coarse):
    dp, W = 10.0, 100.0
    p0, size, v = (0, 0, 0), (50, W, 250), 100.0                                                       # plate, mm/s
    parts = tank(450, W, 300, 50) + [box(p0, size, "Plate"), box((50, 0, 0), (400, W, 100), "Water")]
    for e in engines:
        try:
            _st, _tess, r, tag = solve("R3a", parts, dp, 1.0, 0.02, e,
                                       Plate={"role": "moving", "motion": "translate", "velocity": [v / 1000, 0, 0]})
        except Exception as ex:  # noqa: BLE001
            report(f"R3a {e}", False, f"failed: {ex}")
            continue
        t, X0 = np.asarray(r["t"]), corners(p0, size)
        want = X0[None] + np.outer(v * t, [1, 0, 0])[:, None, :]
        off = np.linalg.norm(move(r, tag["Plate"], X0) - want, axis=2).max()

        def depth(t0, t1):
            q = []
            for k in np.nonzero((t >= t0) & (t <= t1))[0]:
                F = np.asarray(r["fluid"][k], float) * 1e3
                q.append(level(F, dp, F[:, 0] > 50 + v * t[k]))
            return float(np.mean(q))
        F = np.asarray(r["fluid"][-1], float) * 1e3
        behind = float((F[:, 0] < v * t[-1] + 25).mean())
        lost = 1 - len(F) / len(r["fluid"][0])
        d1, d2 = depth(0.25, 0.35), depth(0.92, 1.0)
        want = (400 - v * 0.30) / (400 - v * 0.96)
        e2 = d2 / d1 / want - 1
        report(f"R3a plate, {r['engine']}", off <= 0.1 * dp and abs(e2) <= 0.05 and behind + lost <= 0.01,
               f"corners off x0 + v t by {off:.3g} mm at most (limit {0.1 * dp:g}); water in front {d1:.1f} -> "
               f"{d2:.1f} mm, x {d2 / d1:.3f}, exact x {want:.3f} ({100 * e2:+.1f} %, limit 5 %); behind the plate "
               f"{100 * behind:.2f} %, lost {100 * lost:.2f} % (limit 1 %); {about(r)}")
    p0, size, c = (70, 20, 100), (160, 60, 40), np.array([150.0, 50.0, 120.0])
    parts = tank(300, W, 300, 50) + [box((0, 0, 0), (300, W, 120), "Water"), box(p0, size, "Blade")]
    for e in engines:
        try:
            _st, _tess, r, tag = solve("R3b", parts, dp, 1.0, 0.02, e,
                                       Blade={"role": "moving", "motion": "rotate", "rpm": 60.0,
                                              "axis_point": c.tolist(), "axis_dir": [0, 1, 0]})
        except Exception as ex:  # noqa: BLE001
            report(f"R3b {e}", False, f"failed: {ex}")
            continue
        t, X0 = np.asarray(r["t"]), corners(p0, size)
        th, dx, dz = 2 * np.pi * t[:, None], (X0[:, 0] - c[0])[None], (X0[:, 2] - c[2])[None]
        want = np.stack([c[0] + dx * np.cos(th) + dz * np.sin(th), np.broadcast_to(X0[:, 1], (len(t), 8)),
                         c[2] - dx * np.sin(th) + dz * np.cos(th)], axis=2)
        off = np.linalg.norm(move(r, tag["Blade"], X0) - want, axis=2)
        wx = [float(np.asarray(r["fluid"][k], float)[:, 0].mean() * 1e3) for k in (0, int(np.argmin(abs(t - 0.25))))]
        report(f"R3b blade, one turn, {r['engine']}", off.max() <= 0.1 * dp,
               f"corners off the circle by {off.max():.3g} mm at most (limit {0.1 * dp:g}; the wrong way round it "
               f"would be {2 * np.hypot(80, 20):.0f}); a quarter turn moved the water's centre by "
               f"{wx[1] - wx[0]:+.1f} mm along x (the lower half of the blade goes to -x; for information); {about(r)}")


# -------------------------------------------------------------------------------------------------------- water alone
def r4(engines, _coarse):
    dp, L, ra, h = 12.5, 300.0, 110.0, 250.0
    parts = tank(L, L, 400, 4 * dp) + [{"kind": "cylinder", "p0": [L / 2, L / 2, 0], "axis": [0, 0, h], "r": ra,
                                        "name": "Water"}]
    V = math.pi * ra ** 2 * h
    res, st, tess = [], None, None
    for e in engines:
        try:
            st, tess, r, _tag = solve("R4", parts, dp, 5.0, 0.05, e)
        except Exception as ex:  # noqa: BLE001
            report(f"R4 {e}", False, f"failed: {ex}")
            continue
        res.append(r)
        v0 = r["n_fluid"] * dp ** 3 / V - 1
        F = np.asarray(r["fluid"][-1], float) * 1e3
        out = int(((F[:, :2] < 0) | (F[:, :2] > L)).any(1).sum() + (F[:, 2] < 0).sum()) + r["n_fluid"] - len(F)
        lev, mid = [], []
        for k in tail(r):
            F = np.asarray(r["fluid"][k], float) * 1e3
            lev.append(surface(F, dp, L))
            mid.append(float(F[:, 2].mean()))
        z = V / L ** 2
        el, em = np.mean(lev) - z, np.mean(mid) - z / 2
        report(f"R4 {r['engine']}", abs(v0) <= 0.02 and out == 0 and abs(el) <= 0.5 * dp and abs(em) <= 0.5 * dp,
               f"water at the start {100 * v0:+.2f} % off pi r2 h (limit 2 %); {out} of {r['n_fluid']} particles "
               f"outside after 5 s (limit 0); level {np.mean(lev):.2f} mm, exact {z:.2f} ({el / dp:+.2f} dp, limit "
               f"0.5); centre {np.mean(mid):.2f} mm, exact {z / 2:.2f} ({em / dp:+.2f} dp, limit 0.5); {about(r)}")
    agree("R4 verdict", st, tess, res)


def r7(engines, _coarse):
    dp = 10.0
    parts = tank(300, 200, 400, 50) + [box((30, 50, 250), (100, 100, 100), "Water"),
                                       box((190, 60, 260), (60, 60, 60), "Box")]
    for e in engines:
        try:
            _st, _tess, r, tag = solve("R7", parts, dp, 0.15, 0.01, e, Box={"role": "floating", "density": 500.0})
        except Exception as ex:  # noqa: BLE001
            report(f"R7 {e}", False, f"failed: {ex}")
            continue
        t = np.asarray(r["t"])
        zw = np.array([np.asarray(F, float)[:, 2].mean() * 1e3 for F in r["fluid"]])
        zb = move(r, tag["Box"], [220.0, 90.0, 290.0])[:, 0, 2]
        s = 0.5 * G * t ** 2 * 1e3
        ew, eb = zw - zw[0] + s, zb - 290.0 + s
        k = int(np.argmax(s))
        report(f"R7 free fall, {r['engine']}", max(abs(ew).max(), abs(eb).max()) <= 0.5 * dp and t[-1] >= 0.149,
               f"after {t[k]:.3f} s and {s[k]:.1f} mm the water is {ew[k]:+.2f} mm and the box {eb[k]:+.2f} mm off "
               f"g t^2 / 2; at most {abs(ew).max():.2f} / {abs(eb).max():.2f} mm on the way (limit {0.5 * dp:g}); "
               f"{about(r)}")


# ----------------------------------------------------------------------------------------------------------- measured
def extremum(t, x, k):
    """(time, value) of the extremum next to sample k: a parabola through three samples."""
    k = min(max(k, 1), len(t) - 2)
    c = np.polyfit(t[k - 1:k + 2] - t[k], x[k - 1:k + 2], 2)
    s = -c[1] / (2 * c[0]) if c[0] else 0.0
    return float(t[k] + s), float(np.polyval(c, s))


def r5(engines, coarse):
    D, L, h, H0 = 300.0, 1200.0, 600.0, 90.0
    parts = [{"kind": "sphere", "c": [L / 2, L / 2, h + H0], "r": D / 2, "name": "Box"}]
    parts = tank(L, L, 1000, 120) + [box((0, 0, 0), (L, L, h), "Water")] + parts
    want = ((0.398, -0.848), (0.782, 0.640))
    for e in engines:
        err = []
        for dp in (30.0,) if coarse else (30.0, 20.0):
            try:
                _st, _tess, r, tag = solve("R5", parts, dp, 0.95, 0.01, e, Box={"role": "floating", "density": 500.0})
            except Exception as ex:  # noqa: BLE001
                report(f"R5 {e}, dp {dp:g}", False, f"failed: {ex}")
                break
            t = np.asarray(r["t"])
            x = (move(r, tag["Box"], [L / 2, L / 2, h + H0])[:, 0, 2] - h) / H0
            i = int(np.argmin(np.where(t < 0.6, x, np.inf)))
            a = extremum(t, x, i)
            b = extremum(t, x, int(np.argmax(np.where(t > t[i], x, -np.inf))))
            err.append(max(abs(a[1] - want[0][1]), abs(b[1] - want[1][1])))
            good = err[-1] <= 0.10 and max(abs(a[0] / want[0][0] - 1), abs(b[0] / want[1][0] - 1)) <= 0.05
            text = (f"lowest {a[1]:+.3f} of the drop at {a[0]:.3f} s (measured {want[0][1]:+.3f} at {want[0][0]} s), "
                    f"next highest {b[1]:+.3f} at {b[0]:.3f} s (measured {want[1][1]:+.3f} at {want[1][0]} s); "
                    f"{about(r)}")
            if dp == 20.0 or coarse:
                report(f"R5 sphere, dp {dp:g} mm, {r['engine']}", good,
                       text + " (limits 0.10 of the drop, 5 % of the time)")
            else:
                print(f"  R5 sphere, dp {dp:g} mm, {r['engine']}: {text}", flush=True)
        if len(err) == 2:
            report(f"R5 finer spacing, {e}", err[1] < err[0],
                   f"larger height error {err[0]:.3f} -> {err[1]:.3f} of the drop")


def r6(engines, coarse):
    parts = tank(3220, 1000, 1000, 160) + [box((0, 0, 0), (1228, 1000, 550), "Water"),
                                           box((2395.5, 298.5, 0), (161, 403, 161), "Obstacle")]
    te = np.arange(25) * 0.25
    for e in engines:
        for dp in (40.0,) if coarse else (40.0, 25.0):
            try:
                _st, _tess, r, _tag = solve("R6", parts, dp, 6.0, 0.05, e)
            except Exception as ex:  # noqa: BLE001
                report(f"R6 {e}, dp {dp:g}", False, f"failed: {ex}")
                break
            t = np.asarray(r["t"])
            said, worst = [], 0.0
            for x, m in GAUGES.items():
                # the depth at a probe: the water in the 3 x 3 dp around it, spread over that area
                w = np.array([(np.abs(np.asarray(F, float)[:, :2] - [x, 0.5]) < 1.5e-3 * dp).all(1).sum()
                              for F in r["fluid"]])
                z = np.interp(te, t, w * dp * 1e-3 / 9.0)
                rms = float(np.sqrt(np.mean((z - m) ** 2)))
                worst = max(worst, rms)
                said.append(f"{x:g} m: {1e3 * rms:.0f} mm")
            lost = 1 - len(r["fluid"][-1]) / r["n_fluid"]
            text = (f"depth over 6 s, root mean square difference to the measurement at the probes {'; '.join(said)}; "
                    f"water lost {100 * lost:.1f} %; {about(r)}")
            if dp == 25.0 or coarse:
                report(f"R6 dam break against a box, dp {dp:g} mm, {r['engine']}", worst <= 0.055,
                       text + " (limit 55 mm)")
            else:
                print(f"  R6 dp {dp:g} mm, {r['engine']}: {text}", flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    opt = {k[2:]: v for k, _, v in (x.partition("=") for x in a if x.startswith("--"))}
    eng = opt.get("engines", "dsph,splish").split(",")
    which = [x for x in a if not x.startswith("--")] or ["R1", "R2", "R3", "R4", "R5", "R6", "R7", "R8"]
    t0 = time.time()
    for name, f in (("R1", r1), ("R2", r2), ("R3", r3), ("R4", r4), ("R5", r5), ("R6", r6), ("R7", r7),
                    ("R8", r8)):
        if name in which:
            f(eng, "coarse" in opt)
    print(f"{'ALL PASS' if not BAD else f'SOME FAIL: {BAD}'} ({time.time() - t0:.0f} s)")
    sys.exit(1 if BAD else 0)
