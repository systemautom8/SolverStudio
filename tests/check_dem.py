"""Quick checks of the granular study: what it reports, the container and the particles it hands over, what it refuses.
K5 and K6 run the program's two engines for a fraction of a second, the others none.

K1  centre-of-mass height: a known stack of balls on the floor of a box that sits away from the CAD origin, with gravity
    along -Z, +X and -Y. The height is that of the stack above the box's lowest point along the direction opposite to
    gravity, known exactly. (Validation inventory 2026-12-25: it was measured from the lowest START particle, near the
    top: a settled bed read -52.9 mm.)
K2  round openings and round containers as the engines get them: a 12 mm hole and a 40 mm silo, area within 1 % of the
    circle's (36 sides or more: 0.5 %). (Until 2026-12-25 the hole was a heptagon with 13 % less area, about 23 % less
    flow by Beverloo's formula.) A box has at most 16 triangles: more edges mean more places where a ball touches two.
K3  the container's lowest point travels with the inputs of a run, and an older saved result still gives a height.
K4  no particle starts in a wall: every start position is at least a radius away from the walls the engines get. (Until
    2026-12-25 the positions were chosen with the finer surface of the picture: the 36 sides of a round wall lie up to
    0.38 % of its radius inside the circle, and in a container of 240 mm one of 2500 balls of 4 mm started 0.07 mm deep
    in it.) A container less than two diameters wide takes a row in its middle; balls that do not fit are refused as
    such. (Until 2026-12-25 "Particles are larger than the container" also for a 4 mm ball in a box 7 mm wide.)
K5  balls falling freely through an open floor, both engines, with the program's time step and half of it: the number
    still inside at every stored time, the balls' mean height and speed and the half time are known exactly (h = g t^2 /
    2, v = g t: W. Moebs, S. J. Ling, J. Sanny, University Physics Volume 1 (OpenStax), section 3.5, eqs. 3.15, 3.16,
    https://openstax.org/books/university-physics-volume-1/pages/3-5-free-fall). Limits: every ball counted right, 1 %
    of height and speed, 1.5 frames. (Until 2026-12-25 a ball counted as inside until it had fallen another third of the
    container's height.)
K6  a ball outside a CLOSED container (as after breaking through its wall) must end in an error, not in a result. (Until
    2026-12-25 both engines "agreed" and the study was VERIFIED.)
K7  an outcome that is not a number must never be verified.
K8  1000 balls leaving at a constant rate of 1000 per second, seen in 9 frames only: half time 0.6 s and rate 83.78 g/s,
    1 %. (Until 2026-12-25 the half time was the next frame's, 0.65 s, and no rate was given.)
K9  contacts so soft that a falling ball would be pressed more than half its radius into the floor, and a result too
    large for the memory: refused before the run, with what to do.
K10 size spread: 10,000 particles of 4 mm +/- 20 % as handed to the engines. Every diameter from 3.2 to 4.8 mm is
    equally likely: mean 4 mm, mean mass 1 + 0.2^2 = 1.04 times that of the 4 mm ball (exact), limits 4 standard errors.
K11 every remark under the result appears when it must and only then (made-up results, no engine).
K12 a hopper drawn as two solids that touch (a box standing on its outlet pipe): balls falling freely pass from one into
    the other and out as if it were one, exactly (as in K5), both engines. A study made before 2026-12-25 does not know
    that its solids belong together: it must be refused, not run with a wall between them.

    python tests/check_dem.py [k4 k5 ...]
"""
import copy
import math
import os
import sys

import numpy as np

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")        # (K6, K7 ask the window's verdict; no window is opened)
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.dem import model as dm, run_dem  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "check_dem")
BAD = []


def report(tag, ok, text):
    print(f"{tag} {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)
    return ok


def area(wm, faces):
    P, t = wm.nodes, wm.tris[np.isin(wm.tri_face, faces)]
    return 0.5 * float(np.linalg.norm(np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]]), axis=1).sum())


def stack(axis, sign, d=0.004, n=(5, 5, 4)):
    """A simple cubic stack of n[2] layers on the floor of the box x, y -30..30, z 40..100 mm, 'up' = sign * axis; the
    same balls start 20 mm higher. -> (positions of the 2 frames, radii, the stack's centre above the floor in mm)."""
    lo, hi = np.array([-0.03, -0.03, 0.04]), np.array([0.03, 0.03, 0.10])
    side = [k for k in range(3) if k != axis]
    P = []
    for i in range(n[0]):
        for j in range(n[1]):
            for k in range(n[2]):
                p = np.zeros(3)
                p[side[0]] = lo[side[0]] + 0.01 + i * d
                p[side[1]] = lo[side[1]] + 0.01 + j * d
                p[axis] = (lo[axis] + d / 2 + k * d) if sign > 0 else (hi[axis] - d / 2 - k * d)
                P.append(p)
    end = np.array(P)
    start = end.copy()
    start[:, axis] += sign * 0.02
    return np.array([start, end]), np.full(len(end), d / 2), n[2] * d / 2 * 1000


def k1():
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0,
           "dims": {"parts": [{"kind": "box", "p0": [-30, -30, 40], "size": [60, 60, 60], "name": "Box"}]}}
    for g, axis, sign in (([0, 0, -9.81], 2, 1), ([9.81, 0, 0], 0, -1), ([0, -9.81, 0], 1, 1)):
        pos, rad, want = stack(axis, sign)
        st = dm.DemStudy(name="k1", geometry=geo, count=len(rad), diameter_mm=4.0, gravity=g)
        wm = run_dem.wall_mesh(st, os.path.join(OUT, "K1"))
        r = dm.DemResult("test", np.array([0.0, 1.0]), pos, np.zeros_like(pos), rad)
        r.floor = run_dem.lowest_point(st, wm.nodes / 1000.0)
        got = dm.key_outputs(st, r)["centre of mass height (mm)"]
        report("K1", abs(got - want) < 1e-6 * want, f"gravity {g}: centre of mass {got:.4f} mm above the container's "
                                                   f"lowest point (the stack's: {want:.4f}, exact)")


def k2():
    import bench_dem_wall as b
    os.makedirs(OUT, exist_ok=True)
    step = os.path.join(OUT, "silo.step")
    b.silo_step(step)
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
    st = dm.DemStudy(name="k2", geometry=geo)
    wm = run_dem.wall_mesh(st, os.path.join(OUT, "K2"))
    for what, p, r in (("12 mm hole", [0, 0, 0], 6.0), ("40 mm silo", [0, 0, 65], 20.0)):
        a, ex = area(wm, [wm.find_face(p)]), math.pi * r * r
        report("K2", abs(a - ex) / ex < 0.01, f"{what} as the engines get it: {a:.2f} mm2 (circle {ex:.2f}, "
                                              f"{(a - ex) / ex * 100:+.2f} %) [limit 1 %]")
    for kind, dims, faces in (("cylinder", {"r": 25.0, "h": 60.0}, ([0, 0, 0], [0, 0, 60])),):
        st = dm.DemStudy(name="k2c", geometry={"kind": kind, "path": "", "dims": dims, "scale_to_mm": 1.0})
        wm = run_dem.wall_mesh(st, os.path.join(OUT, "K2c"))
        for p in faces:
            a, ex = area(wm, [wm.find_face(p)]), math.pi * dims["r"] ** 2
            report("K2", abs(a - ex) / ex < 0.01, f"built-in cylinder, end at z = {p[2]}: {(a / ex - 1) * 100:+.2f} % of "
                                                  "the circle's area [limit 1 %]")
        print(f"   ({len(wm.tris)} wall triangles)")
    st = dm.DemStudy(name="k2b", geometry={"kind": "box", "path": "", "dims": {"x": 30, "y": 30, "z": 120},
                                           "scale_to_mm": 1.0})
    wm = run_dem.wall_mesh(st, os.path.join(OUT, "K2b"))
    report("K2", len(wm.tris) <= 16, f"a box has {len(wm.tris)} wall triangles [limit 16; 162 until 2026-12-25]")


def k3():
    geo = {"kind": "box", "path": "", "dims": {"x": 30, "y": 30, "z": 120}, "scale_to_mm": 1.0}
    st = dm.DemStudy(name="k3", geometry=geo, count=50, diameter_mm=3.0)
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "K3", "geo"))
    wd = os.path.join(OUT, "K3")
    pos, rad = run_dem.write_inputs(st, surf, wd)
    fl = float(np.load(os.path.join(wd, "floor.npy")))
    report("K3", abs(fl) < 1e-9, f"the box's lowest point stored with the inputs: {fl * 1000:.6f} mm (0)")
    # a result saved before the floor was kept: from the lowest point any ball ever reached
    P = np.array([pos, pos - [0, 0, pos[:, 2].min() - rad[0]]])
    r = dm.DemResult("old", np.array([0.0, 1.0]), P, np.zeros_like(P), rad)
    k = dm.key_outputs(st, r)["centre of mass height (mm)"]
    want = float(P[1][:, 2].mean() * 1000)
    report("K3", r.floor is None and abs(k - want) < 1e-6, f"an older saved result: {k:.4f} mm (from its lowest ball, "
                                                          f"{want:.4f})")


def box_geo(x, y, z):
    return {"kind": "box", "path": "", "dims": {"x": x, "y": y, "z": z}, "scale_to_mm": 1.0}


def k4():
    import pyvista as pv
    geo = {"kind": "cylinder", "path": "", "dims": {"r": 120.0, "h": 30.0}, "scale_to_mm": 1.0}
    st = dm.DemStudy(name="k4", geometry=geo, count=2500, diameter_mm=4.0)      # a full layer: up to the rim
    wd = os.path.join(OUT, "K4")
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(wd, "geo"))
    pos, rad = run_dem.write_inputs(st, surf, wd)
    v = np.array([[float(x) for x in l.split()[1:]] for l in open(os.path.join(wd, "walls.stl")) if "vertex" in l])
    walls = pv.PolyData(v, np.c_[np.full(len(v) // 3, 3), np.arange(len(v)).reshape(-1, 3)].ravel())
    # (to the triangles themselves: the meshed cylinder is not convex, 142 of its 146 side triangles are tilted)
    near = walls.find_closest_cell(pos, return_closest_point=True)[1]
    free = np.linalg.norm(pos - near, axis=1) - rad
    report("K4", len(pos) == 2500 and free.min() >= 0, f"{len(pos)} balls in a round container of 240 mm: the closest "
           f"starts {free.min() * 1000:+.3f} mm from the engines' wall ({int((free < 0).sum())} start inside it) "
           "[limit 0]")
    wd = os.path.join(OUT, "K4b")
    geo = box_geo(7, 7, 20)
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(wd, "geo"))
    for d, fits in ((4.0, True), (8.0, False)):
        try:
            p = run_dem.write_inputs(dm.DemStudy(name="k4", geometry=geo, count=2, diameter_mm=d), surf, wd)[0] * 1000
            off = np.abs(p[:, :2]).max()
            good, says = fits and off < 1.5, f"accepted, at most {off:.2f} mm off the middle"
        except ValueError as e:
            good, says = not fits, f"refused - {e}"
        report("K4", good, f"balls of {d:g} mm in a box 7 mm wide: {says}")


def verdict(st, results):
    from solverstudio.gui import dem_ws
    return dem_ws.verdict(st, results)


def k5():
    h = 0.005 + 0.003 * np.arange(20)                    # heights above the open floor; 7 mm apart: they never touch
    s = np.array([[(i % 5 - 2) * 7.0, (i // 5 - 1.5) * 7.0] for i in range(20)]) / 1000.0
    fall_out("K5", "gravity -Z", box_geo(40, 40, 80), [0, 0, 0], [0.0, 0.0, -9.81], h, np.c_[s[:, 0], s[:, 1], h], 0.08)
    # the same lying down, as in a part drawn with Y up (the box's own middle is at y = 0: its floor at -40 mm)
    fall_out("K5", "gravity -Y", box_geo(40, 80, 40), [0, -40, 20], [0.0, -9.81, 0.0], h,
             np.c_[s[:, 0], h - 0.040, 0.020 + s[:, 1]], 0.08)


def fall_out(name, tag, geo, floor, g, h, pos, end):
    """20 balls start at rest at pos (m), h above the open floor, and fall without touching anything."""
    wd = os.path.join(OUT, name + tag.replace(" ", ""))
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(wd, "geo"))
    st = dm.DemStudy(name=name, geometry=geo, outlets=[surf.find_face(floor)], count=20, diameter_mm=4.0, end_time=end,
                     frames=80, gravity=g)
    run_dem.write_inputs(st, surf, wd)
    np.save(os.path.join(wd, "pos0.npy"), pos)
    t0 = st.timestep()
    for f in (1.0, 0.5):
        st.timestep = lambda f=f: t0 * f                          # the program's own time step, and half of it
        for eng in run_dem.engines():
            r = run_dem.run(eng, st, wd)
            k = dm.key_outputs(st, r)
            fall = 0.5 * 9.81 * r.times ** 2
            off = max(abs(int(a) - int((h > s).sum())) for a, s in zip(r.retained(), fall)
                      if np.abs(h - s).min() > 2e-5)              # (not at the instant one passes)
            inside = h > fall[-1]
            com = (h[inside] - fall[-1]).mean() * 1000
            half = math.sqrt(2 * h[4] / 9.81)                     # (9 leave: half of them when the fifth does)
            got = k.get("centre of mass height (mm)", float("nan"))
            t = k.get("time to discharge half of the outflow (s)", float("nan"))
            v, fast = k.get("mean speed at end (mm/s)", float("nan")), 9.81 * r.times[-1] * 1000
            good = (off == 0 and abs(got - com) < 0.01 * com and abs(t - half) < 1.5 * st.end_time / st.frames
                    and abs(v / fast - 1) < 0.01)
            report(name, good, f"{eng}, {tag}, time step x {f:g}: {k['particles retained at end']:.0f} of 20 falling "
                   f"balls inside at the end (exact {int(inside.sum())}; worst frame off by {off}), their mean height "
                   f"{got:.3f} mm (exact {com:.3f}, 1 %) and speed {v:.1f} mm/s (exact {fast:.1f}, 1 %), half out after "
                   f"{t * 1000:.2f} ms (exact {half * 1000:.2f}, 1.5 frames)")


def k6():
    geo = box_geo(40, 40, 80)
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "K6", "geo"))
    st = dm.DemStudy(name="k6", geometry=geo, count=6, diameter_mm=4.0, end_time=0.02, frames=10)
    wd = os.path.join(OUT, "K6")
    run_dem.write_inputs(st, surf, wd)
    p = np.array([[(i - 2.5) * 0.006, 0.003, 0.0021] for i in range(6)])
    p[5, 2] = -0.004                                              # one ball just below the closed floor
    np.save(os.path.join(wd, "pos0.npy"), p)
    got, res = [], []
    for eng in run_dem.engines():
        try:
            res.append(run_dem.run(eng, st, wd))
        except RuntimeError as e:
            got.append((eng, str(e)))
    if res:
        report("K6", False, f"a ball outside the closed box: {len(res)} engine(s) return a result, verdict "
                            f"{verdict(st, res)[0].upper()}")
    for eng, m in got:
        report("K6", "1 of 6" in m and "wall" in m, f"{eng} refuses the result: {m[:150]}")


def k7():
    st = dm.DemStudy(name="k7", geometry=box_geo(40, 40, 80), count=8, diameter_mm=4.0)
    P = np.array([[[0.005 * i, 0.0, 0.002] for i in range(8)]] * 2)
    a = dm.DemResult("LAMMPS", np.array([0.0, 1.0]), P, np.zeros_like(P), np.full(8, 0.002))
    a.floor = 0.0
    b = copy.copy(a)
    b.engine, b.floor = "Kratos DEM", float("nan")
    s = verdict(st, [a, b])[0]
    report("K7", s == "disagree", f"a height of 2 mm against 'not a number': verdict {s!r} [must be 'disagree']")


def k8():
    st = dm.DemStudy(name="k8", geometry=box_geo(40, 40, 80), count=1000, diameter_mm=4.0, outlets=[1])
    t = np.linspace(0.0, 1.3, 9)
    P = np.zeros((9, 1000, 3))
    P[:, :, 2] = 0.01
    P[t[:, None] >= 0.1 + (np.arange(1000) + 0.5)[None, :] / 1000.0] = np.nan      # out at 1000 per second from t = 0.1
    r = dm.DemResult("LAMMPS", t, P, np.zeros_like(P), np.full(1000, 0.002), floor=0.0)
    k = dm.key_outputs(st, r)
    half, rate = k["time to discharge half of the outflow (s)"], k.get("discharge rate (g/s)", float("nan"))
    ex = 1000 * 2500 * math.pi / 6 * 0.004 ** 3 * 1000
    report("K8", abs(half - 0.6) < 0.006, f"half time {half:.4f} s from 9 frames (exact 0.6000) [limit 1 %]")
    report("K8", abs(rate - ex) < 0.01 * ex, f"discharge rate {rate:.2f} g/s (exact {ex:.2f}) [limit 1 %]")


def k9():
    geo = box_geo(60, 60, 200)
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "K9", "geo"))
    for what, kw, words in (("0.1 MPa and a fall of 200 mm", {"soften_to": 1e5}, ("stiffness", "MPa")),
                            ("200000 particles in 2000 frames", {"count": 200000, "frames": 2000, "diameter_mm": 1.2},
                             ("frames", "GB"))):
        st = dm.DemStudy(name="k9", geometry=geo, **dict(dict(count=20, diameter_mm=4.0), **kw))
        try:
            run_dem.write_inputs(st, surf, os.path.join(OUT, "K9"))
            report("K9", False, f"{what}: accepted without a word")
        except ValueError as e:
            report("K9", all(w in str(e) for w in words), f"{what}: refused - {e}")


def k10():
    geo = box_geo(120, 120, 120)
    st = dm.DemStudy(name="k10", geometry=geo, count=10000, diameter_mm=4.0, size_spread=0.2)
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "K10", "geo"))
    _, rad = run_dem.write_inputs(st, surf, os.path.join(OUT, "K10"))
    D = 2000.0 * rad
    m = (D / 4.0) ** 3
    sd, sm = 1.6 / math.sqrt(12.0) / 100.0, float(m.std()) / 100.0        # standard errors of the means, 10,000 balls
    report("K10", len(D) == 10000 and 3.2 <= D.min() < 3.21 and 4.79 < D.max() <= 4.8 and abs(D.mean() - 4.0) < 4 * sd
           and abs(m.mean() - 1.04) < 4 * sm, f"4 mm +/- 20 %: {D.min():.3f} to {D.max():.3f} mm (3.2 to 4.8), "
           f"mean {D.mean():.4f} mm "
           f"(4, limit {4 * sd:.4f}), mean mass {m.mean():.4f} (1.04, limit {4 * sm:.4f})")


def k11():
    n = 200
    rng = np.random.default_rng(5)
    rest = np.c_[(rng.random((n, 2)) - 0.5) * 0.03, 0.002 + 0.02 * rng.random(n)]
    t = np.linspace(0.0, 1.0, 21)

    def result(v=0.0, leave=None, depth=1.0, **kw):
        P = np.repeat((rest * [1, 1, depth])[None], len(t), 0)
        V = np.zeros_like(P)
        V[-1, :, 2] = v
        if leave is not None:                                     # one particle after the other, the last at `leave` (s)
            P[t[:, None] >= leave * (np.arange(n) + 1)[None, :] / n] = np.nan
            P[:, :5] = rest[:5]                                   # (five stay)
        return dm.DemResult("LAMMPS", t, P, V, np.full(n, 0.002), floor=0.0, **kw)
    out = dict(outlets=[1])
    says = {"still move": (dict(), dict(v=0.05)), "still flowing out": (out, dict(leave=1.0)),
            "can block it": (out, dict(leave=0.5, opening=0.018)),
            "too soft for a bed": (dict(soften_to=1e6), dict(depth=8.0)),
            "other than through an opening": (out, dict(leave=0.5, strays=2)),
            "no air in this study": (dict(diameter_mm=0.4), dict()),
            "Contact stiffness used: 50 MPa": (dict(), dict())}
    always = ("no wall pressure", "without rolling resistance")
    for what, (kw, res) in says.items():
        st = dm.DemStudy(name="k11", count=n, **dict(dict(diameter_mm=4.0), **kw))
        text = " ".join(dm.remarks(st, [result(**res)]))
        others = [w for w in says if w != what and w in text and not w.startswith("Contact stiffness used")]
        report("K11", what in text and not others and all(a in text for a in always),
               f"'{what}' is said when it must{', but also ' + str(others) if others else ''}")
    text = " ".join(dm.remarks(dm.DemStudy(name="k11", count=n, diameter_mm=4.0, soften_to=0.0), [result()]))
    report("K11", not [w for w in says if w in text] and all(a in text for a in always),
           "a bed at rest with the material's own modulus: only what always holds is said")


def k12():
    two = {"kind": "parts", "path": "", "scale_to_mm": 1.0,
           "dims": {"parts": [{"kind": "box", "p0": [-20, -20, 40], "size": [40, 40, 40], "name": "Hopper"},
                              {"kind": "box", "p0": [-10, -10, 0], "size": [20, 20, 40], "name": "Pipe"}]}}
    h = 0.045 + 0.0017 * np.arange(20)                            # all start in the upper box, above the pipe
    s = np.array([[(i % 5 - 2) * 3.7, (i // 5 - 1.5) * 4.8] for i in range(20)]) / 1000.0
    fall_out("K12", "two solids as one", dict(two, fuse=True), [0, 0, 0], [0.0, 0.0, -9.81], h,
             np.c_[s[:, 0], s[:, 1], h], 0.11)
    wd = os.path.join(OUT, "K12old")
    surf = mesher.run_mesher(two, "tess", 1.0, 0.3, os.path.join(wd, "geo"))
    try:
        run_dem.write_inputs(dm.DemStudy(name="k12", geometry=two, count=20, diameter_mm=4.0), surf, wd)
        report("K12", False, "an older study of two touching solids: accepted without a word, with a wall between them")
    except ValueError as e:
        report("K12", "2 solids" in str(e), f"an older study of two touching solids: refused - {e}")


def main():
    for k in ([a for a in sys.argv[1:] if a.startswith("k")] or [f"k{i}" for i in range(1, 13)]):
        globals()[k]()
    print("ALL PASS" if not BAD else f"SOME FAIL: {sorted(set(BAD))}")
    return 0 if not BAD else 1


if __name__ == "__main__":
    sys.exit(main())
