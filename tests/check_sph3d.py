"""Quick checks of the 3-D free-surface study (solverstudio/modules/sph3d), about a minute.

C1 study rules: a missing water body, a solid thinner than 4 particle spacings, a moving body without its motion and a
   floating body with an impossible density are refused; a good study passes
C2 verdict rules (compare.py), on made-up results (a tank of water with a flat box in it): two right engines ->
   verified; a floating body 2 dp apart -> disagree; one engine -> single; a moving body off its given motion ->
   disagree, with a note
C6 what two engines that agree with each other must not hide (compare.py, known.py; all of it was VERIFIED until
   2026-12-25): both hold the box 1.6 spacings too high (as they did in bench F1), lean it 8 degrees, start with 80 % of
   the water, lose 5 % of it on the way, let the water stand one spacing too high; a wheel that turns the wrong way
   round about its own centre; a cube that stands upright although it would turn over -> disagree, each with its reason
C7 a box that still bobs at the end, or that touches the tank -> partial, with the reason; a box heavier than water that
   lies on the floor -> verified, one that hangs above it -> disagree
C8 the numbers behind these checks against formulas: draft and metacentric height B + I / V - G of a floating cube and a
   flat box at 250, 500 and 750 kg/m3 within 0.1 % of the body's height; mass, centre and all nine terms of the inertia
   of a box and a cylinder turned by 30 degrees about x and then y within 0.1 % (from the triangles alone, as for an STL
   file, within 1 %); the water in a round pool with a turned block in it within 0.5 %. Sources (opened 2026-12-25):
   fraction under water = density of the body / density of the fluid - OpenStax, University Physics vol. 1, sec. 14.4
   (openstax.org/books/university-physics-volume-1/pages/14-4-archimedes-principle-and-buoyancy); KM = KB + BM, BM =
   I / V, KG = KM - GM - Wikipedia, Metacentric height; m (b^2 + c^2) / 12, m r^2 / 2 and m (3 r^2 + h^2) / 12 -
   Wikipedia, List of moments of inertia (after Serway, Physics for Scientists and Engineers, 2nd ed. 1986, p. 202)
C9 the level read off the particles (known.py), on made-up water whose level is known because its particles are as many
   as its volume asks for: in layers 0.5, 0.7 and 1 spacing off the walls, in order and scattered by 0.3 spacings, over
   the whole tank and in a ring round a body: within 0.1 spacings, a fifth of what the verdict allows a result
C10 the particles a study starts from (particles.py), the same for both engines: half a spacing off every face on both
   sides of it, as many as the CAD water has volume - also where the tank is no multiple of the spacing -, none inside
   a solid, and a round water body within 0.5 %
C11 a model from a CAD file, loaded as the window loads it: the tank of C2 as a STEP file and two blocks as an STL
   file in metres: every body there, its volume as drawn within 0.1 %, and from the STEP file as many water particles
   as from the model itself; bodies that touch in an STL file are refused with what to do instead
C3 the graphics card failing (simulated) -> DualSPHysics solves on the processor instead and says so
C4 a study survives to_dict / from_dict unchanged
C5 DualSPHysics' particle files are deleted once read; a run that would not fit on the disk is refused first
"""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.sph3d import compare, dsph  # noqa: E402
from solverstudio.modules.sph3d.model import Sph3dStudy, issues  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "check_sph3d")
BAD = []


def check(tag, ok, text=""):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)


def model(box=((60, 60, 60), (80, 80, 40))):
    """A tank with 200 x 200 mm of water, 80 mm deep, and a flat box in it: at half the density of water it floats 20 mm
    deep, just as it is drawn (3.072 litres of water + 0.128 displaced = 80 mm over 200 x 200)."""
    t = 50.0
    parts = [{"kind": "box", "p0": [-t, -t, -t], "size": [300, 300, t], "name": "Floor"},
             {"kind": "box", "p0": [-t, -t, 0], "size": [t, 300, 200], "name": "Wall x0"},
             {"kind": "box", "p0": [200, -t, 0], "size": [t, 300, 200], "name": "Wall x1"},
             {"kind": "box", "p0": [0, -t, 0], "size": [200, t, 200], "name": "Wall y0"},
             {"kind": "box", "p0": [0, 200, 0], "size": [200, t, 200], "name": "Wall y1"},
             {"kind": "box", "p0": [0, 0, 0], "size": [200, 200, 80], "name": "Water"},
             {"kind": "box", "p0": list(box[0]), "size": list(box[1]), "name": "Box"}]
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": False, "dims": {"parts": parts}}
    return mesher.run_mesher(geo, "tess", 10.0, 0.3, os.path.join(OUT, "tess"))


def study(tess, dp=10.0):
    st = Sph3dStudy(name="chk", dp=dp, t_end=0.1, out_dt=0.05)
    for b, n in zip(tess.bodies, tess.body_names):
        st.bodies[str(b)] = {"role": "fluid" if n == "Water" else "floating" if n == "Box" else "wall",
                             "density": 500.0}
    return st


def rot(deg):
    """Rotation matrix of a turn by the vector deg (degrees)."""
    a = np.radians(np.asarray(deg, float))
    th = np.linalg.norm(a)
    if th == 0:
        return np.eye(3)
    k = a / th
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K


def textbook():
    """C8: hydrostatics, mass, inertia and water volume of simple bodies against their formulas."""
    from solverstudio.modules.sph3d import geom, known
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": False, "dims": {"parts": [
        {"kind": "box", "p0": [0, 0, 0], "size": [100, 100, 100], "name": "Cube"},
        {"kind": "box", "p0": [200, 0, 0], "size": [120, 100, 60], "name": "Flat"},
        {"kind": "cylinder", "p0": [400, 0, 0], "axis": [0, 0, 120], "r": 40, "name": "Rod"},
        {"kind": "cylinder", "p0": [100, 200, 0], "axis": [0, 0, 100], "r": 60, "name": "Pool"}]}}
    tess = geom.load(geo, os.path.join(OUT, "tess_book"))                    # as the window loads a model
    tag = {n: b for b, n in zip(tess.bodies, tess.body_names)}
    T = {n: geom.body_tris(tess, b) for n, b in tag.items()}
    said, worst = [], 0.0
    for n, a, b, c in (("Cube", 100, 100, 100), ("Flat", 120, 100, 60)):
        for rho in (250.0, 500.0, 750.0):
            d = c * rho / 1000.0                                         # draft
            want = d / 2 + b ** 2 / (12 * d) - c / 2                     # B + I / V - G above the keel (b: short side)
            h = known.hydrostatics(T[n], rho * a * b * c * 1e-9)
            worst = max(worst, abs(h["gm"] - want) / c, abs(h["level"] - d) / c)
            said.append(f"{n} {rho:g}: {h['gm']:.2f} ({want:.2f})")
    Q = rot((0, 30, 0)) @ rot((30, 0, 0))
    m = {"Flat": 500e-9 * 120 * 100 * 60, "Rod": 500e-9 * np.pi * 40 ** 2 * 120}
    I0 = {"Flat": m["Flat"] / 12 * np.diag([100 ** 2 + 60 ** 2, 120 ** 2 + 60 ** 2, 120 ** 2 + 100 ** 2]) * 1e-6,
          "Rod": m["Rod"] * np.diag([(3 * 40 ** 2 + 120 ** 2) / 12] * 2 + [40 ** 2 / 2]) * 1e-6}
    c0 = {"Flat": np.array([260.0, 50, 30]), "Rod": np.array([400.0, 0, 60])}
    off, facets = {}, {}
    for n in m:
        w = Q @ I0[n] @ Q.T
        # as the CAD kernel gives them (what the engines get), and from the triangles of the turned body (an STL file)
        a = geom.solid(tess, tag[n], 500.0)
        for d, got in ((off, (a[0], Q @ a[1], Q @ a[2] @ Q.T)), (facets, geom.mass_props(T[n] @ Q.T, 500.0))):
            d[n] = max(abs(got[0] / m[n] - 1), np.abs(got[1] * 1e3 - Q @ c0[n]).max() / 100,
                       np.abs(got[2] - w).max() / np.abs(w).max())
    block = (T["Cube"] - 50) @ Q.T * 0.4 + [100, 200, 50]                # 40 mm, turned, in the middle of the pool
    _l, a, b = known.Lines(tess).spans([block], [T["Pool"]])
    vol, want = float((b - a).sum() * known.Lines(tess).area), np.pi * 60 ** 2 * 100 - 40 ** 3
    good = worst < 1e-3 and max(off.values()) < 1e-3 and max(facets.values()) < 1e-2 and abs(vol / want - 1) < 5e-3
    check("C8", good, f"metacentric height mm (formula): {'; '.join(said)}; turned by 30 degrees twice, mass, centre "
                      f"and inertia are off by {100 * off['Flat']:.2g} % (box) and {100 * off['Rod']:.2g} % (cylinder), "
                      f"from the triangles alone by {100 * facets['Flat']:.2g} and {100 * facets['Rod']:.2g} %; water "
                      f"in the pool {vol * 1e-6:.4f} litres ({want * 1e-6:.4f})")


def reading():
    """C9: the level of made-up water."""
    from solverstudio.modules.sph3d import known
    rng, dp, L, H, worst, tops = np.random.default_rng(1), 10.0, 300.0, 150.0, 0.0, 0.0
    for first in (0.5, 0.7, 1.0):                                        # x dp: from the wall to the first layer
        n = int(round(L / dp - 2 * first)) + 1
        a = np.linspace(first * dp, L - first * dp, n)
        step = a[1] - a[0]
        dz = dp ** 3 / step ** 2                                         # so that it is as dense as water
        for scatter in (0.0, 0.3):
            F = np.stack(np.meshgrid(a, a, (np.arange(round(H / dz)) + 0.5) * dz, indexing="ij"), -1).reshape(-1, 3)
            exact = len(F) * dp ** 3 / (n * step) ** 2
            F = F + rng.normal(0, max(scatter, 0.01) * dp, F.shape)
            F[:, :2] = np.clip(F[:, :2], 0.3 * dp, L - 0.3 * dp)
            c = known.Columns(np.column_stack([F[:, :2], abs(F[:, 2])]), dp)
            for use in (c.full, c.full & (abs(c.xy - L / 2).max(1) > 65)):
                worst = max(worst, abs(c.level(use)[0] - exact) / dp)
                tops = max(tops, abs(c.top[use].mean() + dp / 2 - exact) / dp)
    check("C9", worst < 0.1, f"level of made-up water read within {worst:.3f} dp of the volume it holds (limit 0.1; "
                             f"the highest particle of every column would be up to {tops:.2f} dp off)")


def start():
    """C10: the start particles of three tanks."""
    from scipy.spatial import cKDTree
    from solverstudio.modules.sph3d import geom, particles
    said, good = [], True
    for L, H, dp, round_ in ((300.0, 150.0, 10.0, False), (307.0, 151.0, 11.3, False), (300.0, 200.0, 10.0, True)):
        t = 50.0
        parts = [{"kind": "box", "p0": [-t, -t, -t], "size": [L + 2 * t, L + 2 * t, t], "name": "Floor"},
                 {"kind": "box", "p0": [-t, -t, 0], "size": [t, L + 2 * t, 300], "name": "Wall x0"},
                 {"kind": "box", "p0": [L, -t, 0], "size": [t, L + 2 * t, 300], "name": "Wall x1"},
                 {"kind": "box", "p0": [0, -t, 0], "size": [L, t, 300], "name": "Wall y0"},
                 {"kind": "box", "p0": [0, L, 0], "size": [L, t, 300], "name": "Wall y1"}]
        if round_:
            parts.append({"kind": "cylinder", "p0": [150, 150, 0], "axis": [0, 0, H], "r": 100, "name": "Water"})
            V = np.pi * 100 ** 2 * H
        else:
            parts += [{"kind": "box", "p0": [0, 0, 0], "size": [L, L, H], "name": "Water"},
                      {"kind": "box", "p0": [90, 90, H - 20], "size": [120, 120, 60], "name": "Box"}]
            V = L * L * H - 120 * 120 * 20
        geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": False, "dims": {"parts": parts}}
        tess = geom.load(geo, os.path.join(OUT, "tess_start"))
        W, B = particles.fill(study(tess, dp), tess)
        near = cKDTree(np.vstack(list(B.values()))).query(W)[0].min() / dp
        within = sum(int(geom.contains(geom.body_tris(tess, b), W).sum()) for b in B)
        water = len(W) * dp ** 3 / V - 1
        fits = L % dp == 0
        gap = W.min(0) / dp if not round_ else np.array([0.5, 0.5, W[:, 2].min() / dp])
        off = max(abs(gap - 0.5).max(), abs(near - 1)) if fits else 0.0
        good &= abs(water) < 5e-3 and within == 0 and near > 0.9 and off < 0.01
        said.append(f"{'round water' if round_ else f'{L:g} mm tank'} at {dp:g} mm: {len(W)} particles, "
                    f"{100 * water:+.2f} % of the volume, nearest solid particle {near:.2f} dp, {within} inside a solid"
                    + (f", first layer {gap.min():.2f} dp off the faces" if fits else ""))
    check("C10", good, "; ".join(said))


def files():
    """C11: the study's model from STEP and STL files."""
    import gmsh
    from solverstudio.modules.sph3d import geom, particles
    tess = model()
    boxes = [((-50, -50, -50), (300, 300, 50)), ((-50, -50, 0), (50, 300, 200)), ((200, -50, 0), (50, 300, 200)),
             ((0, -50, 0), (200, 50, 200)), ((0, 200, 0), (200, 50, 200)), ((0, 0, 0), (200, 200, 80)),
             ((60, 60, 60), (80, 80, 40))]
    step, stl, touch = (os.path.join(OUT, n) for n in ("tank.step", "tank_m.stl", "touching.stl"))
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    for p, s in boxes:
        gmsh.model.occ.addBox(*p, *s)
    gmsh.model.occ.synchronize()
    gmsh.write(step)
    gmsh.finalize()

    def read(path, scale=1.0):
        return geom.load({"kind": "file", "path": path, "dims": {}, "scale_to_mm": scale, "source": path},
                         os.path.join(OUT, "tess_file"))

    def volumes(t):
        return np.sort([geom.signed_volume(geom.body_tris(t, b)) for b in t.bodies])
    t = read(step)
    want = np.sort([np.prod(s) for _p, s in boxes])
    off = abs(volumes(t) / want - 1).max() if len(t.bodies) == len(boxes) else 1.0
    st = Sph3dStudy(name="file", dp=10.0, t_end=0.05, out_dt=0.01)
    for b in t.bodies:                                                   # (the roles by where the bodies are)
        P = geom.body_tris(t, b).reshape(-1, 3)
        role = "fluid" if np.allclose(P.max(0), (200, 200, 80)) else \
            "floating" if np.allclose(P.max(0), (140, 140, 100)) else "wall"
        st.bodies[str(b)] = {"role": role, "density": 500.0}
    n = [len(particles.fill(*q)[0]) for q in ((study(tess), tess), (st, t))]
    # two blocks clear of each other in one STL, and two that touch; the file in metres
    unit = geom.body_tris(tess, dict(zip(tess.body_names, tess.bodies))["Water"]) / [200.0, 200.0, 80.0]
    geom.write_stl(stl, np.vstack([unit * [196, 196, 78], unit * [80, 80, 40] + [60, 60, 90]]))
    s = read(stl, 1000.0)
    want = np.sort([196 * 196 * 78, 80 * 80 * 40])
    off_stl = abs(volumes(s) / want - 1).max() if len(s.bodies) == 2 else 1.0
    geom.write_stl(touch, np.vstack([unit * [200, 200, 50], unit * [200, 200, 80] + [0, 0, 50]]))
    try:
        read(touch, 1000.0)
        said = "not refused"
    except Exception as e:  # noqa: BLE001
        said = str(e)
    check("C11", off < 1e-3 and off_stl < 1e-3 and n[0] == n[1] and "STEP" in said,
          f"STEP: {len(t.bodies)} bodies, volumes off by {off:.1e}, {n[1]} water particles ({n[0]} from the model); "
          f"STL in metres: {len(s.bodies)} bodies, off by {off_stl:.1e}; bodies that touch in an STL: {said[:200]}")


def main():
    os.makedirs(OUT, exist_ok=True)
    tess = model()
    names = dict(zip(tess.body_names, tess.bodies))
    st = study(tess)
    good = issues(st, tess)
    st2 = study(tess)
    st2.bodies[str(names["Water"])]["role"] = "wall"
    no_water = issues(st2, tess)
    st3 = study(tess, dp=20.0)                                   # 50 mm walls < 4 x 20 mm
    thin = issues(st3, tess)
    st4 = study(tess)
    st4.bodies[str(names["Box"])] = {"role": "moving", "motion": "rotate", "rpm": 0.0}
    no_motion = issues(st4, tess)
    st5 = study(tess)
    st5.bodies[str(names["Box"])]["density"] = 1.0
    bad_rho = issues(st5, tess)
    check("C1", not good and no_water and thin and no_motion and bad_rho,
          f"good {good}; no water {no_water[:1]}; thin {thin[:1]}; no motion {no_motion[:1]}; density {bad_rho[:1]}")

    box = names["Box"]
    t = np.linspace(0, 1, 51)
    dp = st.dp
    g = [np.arange(dp / 2, x, dp) for x in (200, 200, 80)]
    W = np.stack(np.meshgrid(*g, indexing="ij"), -1).reshape(-1, 3)                  # a particle in every cube of dp

    def fake(name, dz=0.0, turn=(0, 0, 0), start=1.0, end=1.0, lift=0.0, bob=0.0, size=((60, 60, 60), (80, 80, 40))):
        """An engine's result made up: the box (`size`: corner, edges) dz mm above where it is drawn and turned by
        `turn` degrees about its centre (always, or as a function of time), with the water around it."""
        lo, hi = np.array(size[0], float), np.array(size[0], float) + np.array(size[1], float)
        F = W[~((W > lo) & (W < hi)).all(1)]
        F = F[:int(round(start * len(F)))] if start < 1 else F
        c = 0.5 * (lo + hi)
        G = (F[:int(round(end * len(F)))] + [0, 0, lift]).astype(np.float32) * 1e-3
        R = np.array([rot(turn(x) if callable(turn) else turn) for x in t])
        tr = np.array([c - Rk @ c + [0, 0, dz + bob * np.sin(2 * np.pi * x / 0.3)] for Rk, x in zip(R, t)])
        return dict(engine=name, device="test", t=t, fluid=[F.astype(np.float32) * 1e-3] + [G] * (len(t) - 1),
                    n_fluid=len(F), poses={box: (R, tr)})

    def both(s_=st, tess_=tess, **k):
        return compare.verdict(s_, tess_, [fake("A", **k), fake("B", **k)])
    s_ok = compare.verdict(st, tess, [fake("A"), fake("B", 0.3 * dp)])
    s_far = compare.verdict(st, tess, [fake("A"), fake("B", 2.0 * dp)])
    s_one = compare.verdict(st, tess, [fake("A")])
    stm = study(tess)
    stm.bodies[str(box)] = {"role": "moving", "motion": "translate", "velocity": [0.1, 0, 0]}
    s_mov = both(stm)                                                                # did not move: 100 mm off at 1 s
    check("C2", s_ok[0] == "verified" and s_far[0] == "disagree" and s_one[0] == "single" and
          s_mov[0] == "disagree" and s_mov[2], f"{s_ok[0]}, {s_far[0]}, {s_one[0]}, {s_mov[0]} {s_mov[2][:1]}")

    stw = study(tess)                                          # 60 rpm about the upright axis through its own centre
    stw.bodies[str(box)] = {"role": "moving", "motion": "rotate", "rpm": 60.0, "axis_point": [100, 100, 80],
                            "axis_dir": [0, 0, 1]}
    cube = ((70, 70, 50), (60, 60, 60))
    tcube = model(cube)
    cases = {"16 mm too high": (both(dz=1.6 * dp), "too high"), "8 degrees askew": (both(turn=(8, 0, 0)), "leans"),
             "80 % of the water": (both(start=0.8), "80 % of the water"),
             "5 % lost": (both(end=0.95), "left the model"),
             "water 10 mm too high": (both(lift=dp, dz=dp), "water stands"),
             "wheel the wrong way": (both(stw, turn=lambda x: (0, 0, -360.0 * x)), "off the motion given"),
             "cube that would turn over": (both(study(tcube), tcube, size=cube), "turns it over")}
    right = both(stw, turn=lambda x: (0, 0, 360.0 * x))
    bad = [k for k, (v, word) in cases.items() if v[0] != "disagree" or not any(word in n for n in v[2])]
    check("C6", not bad and right[0] == "verified", "both engines alike, but wrong: " + "; ".join(
        f"{k} -> {v[0]}" for k, (v, _w) in cases.items()) + f"; the wheel the right way round -> {right[0]}" +
        (f"; NOT CAUGHT: {bad}" if bad else ""))
    for k, (v, word) in cases.items():
        print("   ", k, "|", next((n for n in v[2] if word in n), "no reason given"), flush=True)

    sth = study(tess)
    sth.bodies[str(box)]["density"] = 2700.0
    stf = study(tess)
    s_bob, s_wall = both(bob=1.5 * dp), both(stf, dz=-55.0)
    s_lie, s_hang = both(sth, dz=-59.0), both(sth, dz=-20.0)
    check("C7", s_bob[0] == "partial" and "still moves" in " ".join(s_bob[2]) and s_wall[0] == "partial" and
          "touches" in " ".join(s_wall[2]) and s_lie[0] == "verified" and s_hang[0] == "disagree",
          f"bobs: {s_bob[0]}; touches the floor: {s_wall[0]}; heavy, on the floor: {s_lie[0]}; heavy, hanging: "
          f"{s_hang[0]}")
    for v in (s_bob, s_wall, s_hang):
        print("   ", v[2][:1], flush=True)
    textbook()
    reading()
    start()
    files()

    if dsph.home():
        real = dsph._run

        def failing(args, wd, log, what):
            if what == "solve" and "-gpu" in args:
                raise RuntimeError("CUDA error: no kernel image is available for execution on the device")
            return real(args, wd, log, what)
        dsph._run = failing
        dsph_has = dsph.has_gpu
        dsph.has_gpu = lambda: True
        try:
            st.gpu = True
            r = dsph.run(st, tess, os.path.join(OUT, "dsph"))
        finally:
            dsph._run, dsph.has_gpu = real, dsph_has
        check("C3", not r["gpu"] and "processor instead" in r["note"] and len(r["t"]) >= 2 and r["n_fluid"] > 0,
              f"gpu {r['gpu']}; note '{r['note'][:120]}'; {len(r['t'])} frames, {r['n_fluid']} particles")
        gone = not os.path.exists(os.path.join(OUT, "dsph", "Case_out", "data")) and \
            os.path.isfile(os.path.join(OUT, "dsph", "Case_out", "Run.out"))
        real_need = dsph.disk_needed
        dsph.disk_needed = lambda *_a: 1e15
        try:
            dsph.run(st, tess, os.path.join(OUT, "dsph_full"))
            refused = "not refused"
        except RuntimeError as e:
            refused = str(e)
        finally:
            dsph.disk_needed = real_need
        check("C5", gone and refused.startswith("Not enough free disk space"),
              f"particle files removed after reading, Run.out kept: {gone}; a run too big for the disk: {refused[:110]}")
    else:
        check("C3", False, "DualSPHysics is not installed")

    d = st.to_dict()
    check("C4", Sph3dStudy.from_dict(d).to_dict() == d, "to_dict / from_dict round trip")
    print("ALL PASS" if not BAD else f"SOME FAIL: {BAD}", flush=True)
    sys.exit(1 if BAD else 0)


if __name__ == "__main__":
    main()
