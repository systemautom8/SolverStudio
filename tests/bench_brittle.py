"""Brittle fracture on OpenRadioss and on the program's own explicit solver (request 2026-12-10, item 24 "brittle
shattering"; data: docs/research_rf_brittle.md B1, B2). An element of a brittle material breaks off when its largest
principal stress reaches the breaking stress (/FAIL/GENE1 SigP1_max; the own solver has the same rule since 2026-12-25).
Each solver is judged alone.
  B1 a glass cube (E 70 GPa, nu 0.22, strength 45 MPa = EN 572-1 characteristic bending strength via AGC) pulled
     slowly on symmetry rollers: the first element breaks when the stress E ln(1 + travel / 10 mm) is 45 MPa, +-3 %
     (exact: the stress is uniform; the bracket of 2026-12-10, now taken at the time of the break itself)
     B1b the same with a material of one's own, E 3.2 GPa, nu 0.38, breaking stress 30 MPa, under a name of its own
  B2 the same cube pushed to -90 MPa: nothing breaks (the criterion is tensile only: a brittle part never fails in
     compression here - the program says so in the material's panel)
  B3 Kalthoff-Winkler: half of the 100 x 200 x 9 mm maraging-steel plate (E 190 GPa, nu 0.3, 8000 kg/m3, strength
     1.733 GPa as Geelen et al.; half its thickness, with symmetry), a 50 mm notch 25 mm from the symmetry line,
     16.5 m/s on the edge between notch and symmetry line ramped over 1 us, 90 us; elements of 3 and 1.5 mm (0.75 mm
     with "fine"). The crack leaves the notch tip at about 70 deg to the notch (experiment; published simulations 56-76
     deg) - within 10 deg of 70 on the 1.5 mm mesh and the finer one. Its speed (straight line through the distance from
     the notch tip over the time of each break): at most 75 % of the Rayleigh speed 2803 m/s and at least half of the
     1658 to 1699 m/s of Ren et al. (arXiv:1703.05910: "All of them are within the limit of 75% of Rayleigh speed");
     reason: a crack that runs faster than sound along a surface, or creeps, is not a crack in this steel
  B4 a glass bar 5 x 5 x 50 mm, half of a beam on two supports 100 mm apart, under an even pressure on its top that rises
     slowly, with 1, 2, 3 and 5 elements through the 5 mm: the pressure at the first break against the beam (surface stress
     3 q L^2 / t^2 = 45 MPa in the middle, L = 50 mm). Limit: with 5 elements the pressure within 20 %, and the error falls
     with every finer mesh. Reason: the strength of a real pane is known no better - half of them break at 41 MPa, 8 in
     1000 already at 19 MPa (Pilkington ATS-129, 04/2025, p. 1). The pressure rises over three periods of the bar up to
     the break, which leaves at most 1 / (6 pi) = 5 % of vibration.
     Until 2026-12-28 the bar's middle section itself was moved. A section held in height and length is a clamped end: the
     stress in its corner grows without limit with a finer mesh (two-dimensional sum: 1.05, 1.16, 1.29 and 1.46 times
     6 M / t^3 with 5, 10, 20 and 40 elements through the thickness; under the even pressure 0.96, 0.98, 0.99, 1.00), so
     the beam's formula was no reference for the elements that show it.

  B5 the high-accuracy element in a steel bar that does not break (W1 of tests/bench_impact_materials.py: one end pushed
     sideways 0.5 mm and kept upright, the other held sideways): the elastic energy against the beam. Limit: with one element
     through the thickness within 10 % (the Mesh panel recommends this element for thin walls), as before 2026-12-28 (+8.4 %);
     it came out 27.6 % too stiff once sliding faces held their rotations (deck.flat_code), which the glass of B1 needs.
     Beside the program's own rule the other possible ones are shown: which faces hold their rotations.

Usage: bench_brittle.py [cube] [kalthoff] [bar] [steel] [fine]     (no argument: all but the 0.75 mm mesh)
"""
import math
import os
import re
import subprocess
import sys
import threading
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "bench_brittle")
KALTHOFF = r'''
import sys, gmsh
out = sys.argv[1]
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add("kalthoff")
occ = gmsh.model.occ
plate = occ.addBox(0, 0, 0, 100, 100, 4.5)                # half the thickness of 9 mm, symmetry at z = 0
slot = occ.addBox(-1, 24.5, -1, 51, 1.0, 11)          # the notch: x 0..50, 1 mm wide, centred on y = 25
occ.cut([(3, plate)], [(3, slot)])
occ.synchronize(); gmsh.write(out); gmsh.finalize()
'''


def _job(rw, t_run):
    from impactstudio import solver
    done, res = threading.Event(), {}
    job = solver.Job(solver.find_install(), rw, "model", t_run,
                     on_done=lambda ok, msg: (res.update(ok=ok, msg=msg), done.set()))
    job.start()
    if not done.wait(3600):
        job.cancel()
        raise RuntimeError("OpenRadioss did not finish in 60 min")
    if not res["ok"]:
        raise RuntimeError(res["msg"][:400])


def break_times(rw):
    """{element number: time (ms)} of every element OpenRadioss broke, from its listing."""
    out = {}
    rx = re.compile(r"FOR SOLID ELEMENT NUMBER \(GENE1\) el#\s*(\d+).*TIME:\s*([0-9.E+-]+)")
    with open(os.path.join(rw, "model_0001.out"), encoding="latin-1") as fh:
        for ln in fh:
            m = rx.search(ln)
            if m:
                out.setdefault(int(m.group(1)), float(m.group(2)))
    return out


def first_break(st, mesh, work, own):
    """(time of the first break or None, largest von Mises stress of the last frame in MPa, results)"""
    if own:
        from solverstudio.modules.impact import explicit
        r = explicit.run(st, mesh)
        tf = r["t_fail"][np.isfinite(r["t_fail"])]
        return (float(tf.min()) if len(tf) else None), float(r["frames"][-1][2].max()), r
    from impactstudio import deck, results
    rw = os.path.join(work, "radioss")
    _s, _e, t_run = deck.write(st, mesh, rw)
    txt = open(os.path.join(rw, "model_0000.rad")).read()
    assert "/FAIL/GENE1/" in txt, "no brittle card written"
    # the app's prescribed velocity drives only Z here: the pulled face is free sideways (one card)
    assert txt.count("/IMPVEL/") == sum(ld.kind == "velocity" for ld in st.loads), txt.count("/IMPVEL/")
    _job(rw, t_run)
    fr = results.Frames(rw)
    tb = break_times(rw)
    return (min(tb.values()) if tb else None), float(np.max(fr.values(len(fr) - 1, "vm")[0])), rw


def faces_by_plane(mesh):
    P = mesh.nodes
    lo, hi = P.min(0), P.max(0)
    out = {}
    for f in mesh.faces:
        c = P[np.unique(mesh.face_nodes([f]))]
        for ax in range(3):
            if np.all(np.abs(c[:, ax] - lo[ax]) < 1e-6):
                out.setdefault(("lo", ax), []).append(f)
            if np.all(np.abs(c[:, ax] - hi[ax]) < 1e-6):
                out.setdefault(("hi", ax), []).append(f)
    return out


def cube(tag, sign, v, t_end, glass, own=False, hq=False):
    from impactstudio import mesher as imesh
    work = os.path.join(OUT, tag)
    mesh = imesh.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 10}, "scale_to_mm": 1.0},
                            "mesh", 2.5, 0.5, os.path.join(work, "mesh"))
    st = cube_study(tag, mesh, sign, v, t_end, glass)
    st.mesh.quadratic = hq
    return first_break(st, mesh, work, own)


def cube_study(tag, mesh, sign, v, t_end, glass):
    from impactstudio import model as imod
    fb = faces_by_plane(mesh)
    st = imod.Study(name=tag, type="dynamic")
    st.geometry = imod.Geometry(kind="box", dims={"x": 10, "y": 10, "z": 10})
    st.bodies = [imod.BodySetup(tag=t, name=nm, material=dict(glass)) for t, nm in zip(mesh.bodies, mesh.body_names)]
    st.fixtures = [imod.Fixture(kind="roller", faces=fb[("lo", ax)], name=f"roller {ax}") for ax in range(3)]
    st.loads = [imod.Load(kind="velocity", faces=fb[("hi", 2)], value=v, direction=[0.0, 0.0, float(sign)],
                          curve="constant", name="pull")]
    st.run = imod.RunSettings(end_time_ms=t_end, frames=20, self_contact=False, auto_mass_scaling=False, debris=False)
    return st


def bent_bar(n, hq=False, own=False):
    """B4: pressure at the first break over the exact one (None: no break up to twice that), where the element is that broke
    first (its middle: mm from the middle of the beam, part of the thickness from the side in tension), elements, seconds."""
    import bench_impact_materials as B
    from bench_impact_b5 import box_faces
    from impactstudio import materials as im, mesher as imesh, model as imod
    glass = im.get("Glass (soda-lime), elastic")
    period = B.bar_rigidity(glass)[1] * 3.9266 ** 2 * 4 / math.pi ** 2     # of the beam on two supports (2 x BAR long)
    q_b = 45.0 * B.WALL ** 2 / (3 * B.BAR ** 2)                             # MPa
    share = 1.0 if n == 1 else 0.5
    mesh = imesh.run_mesher({"kind": "box", "path": "", "dims": {"x": B.BAR, "y": B.WALL * share, "z": B.WALL},
                             "scale_to_mm": 1.0}, "mesh", B.WALL / n, 0.5, os.path.join(OUT, f"bar_{n}"))
    st = B.bend_study(f"b4_{n}", mesh, glass, 1.0, 1.0, 0.0, hq)
    st.loads = [imod.Load(kind="pressure", faces=[box_faces(mesh)[(mesh.bodies[0], "hi", 2)]], value=2 * q_b,
                          curve="ramp", name="bend")]
    t_end = 6 * period
    st.run.end_time_ms = t_end
    if own:         # (the pressure goes on pushing the broken pieces, which this solver cannot follow for long)
        top = {1: 2.0, 2: 1.6, 3: 1.5}.get(n, 1.2)
        st.loads[0].value, st.run.end_time_ms = top * q_b, t_end * top / 2
    st.run.frames = 40
    work = os.path.join(OUT, f"b4_{n}{'_hq' if hq else ''}")
    t0 = time.time()
    tb, _vm, r = first_break(st, mesh, work, own)
    if tb is None:
        return None, "", len(mesh.tets), time.time() - t0
    if own:
        e = int(np.nanargmin(np.where(np.isfinite(r["t_fail"]), r["t_fail"], np.nan)))
    else:
        bt = break_times(r)
        e = min(bt, key=bt.get) - 1
    c = mesh.nodes[mesh.tets[e, :4]].mean(0) - mesh.nodes.min(0)
    return 2 * tb / t_end, f"{c[0]:.1f} mm, {c[2] / B.WALL:.2f}", len(mesh.tets), time.time() - t0


def steel_bar(n, rule=None):
    """B5: energy over the exact one - 1. rule(axis) -> does a sliding face with this normal hold its rotations (None: as
    the program has it)."""
    import bench_impact_materials as B
    from bench_impact_b5 import radioss
    from impactstudio import deck, materials as im, mesher as imesh, results
    steel = im.get("Rigid-ish steel (elastic)")
    k, t1 = B.bar_rigidity(steel)
    share, td = (1.0 if n == 1 else 0.5), 2.5 * t1
    mesh = imesh.run_mesher({"kind": "box", "path": "", "dims": {"x": B.BAR, "y": B.WALL * share, "z": B.WALL},
                             "scale_to_mm": 1.0}, "mesh", B.WALL / n, 0.5, os.path.join(OUT, f"steel_{n}"))
    st = B.bend_study(f"b5_{n}", mesh, steel, 0.5, td, t1, True)
    kept = deck.flat_code
    if rule is not None:
        deck.flat_code = lambda axis, rotations: kept(axis, rotations and rule(axis))
    try:
        work = os.path.join(OUT, f"b5_{n}_{'program' if rule is None else ''.join(str(int(rule(a))) for a in range(3))}")
        radioss(st, mesh, work)
    finally:
        deck.flat_code = kept
    th = results.TimeHistory.find(work)
    return float(np.mean(th.col("INTERNAL ENERGY")[th.t >= td])) / share / (0.5 * k * 0.5 ** 2) - 1


def kalthoff(size=1.5, own=False):
    """(angle in deg, speed of the crack in m/s, elements broken, end time in ms, elements, seconds)"""
    from impactstudio import materials as im, model as imod, mesher as imesh, deck
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "kalthoff.step")
    p = subprocess.run([sys.executable, "-c", KALTHOFF, path], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr[-600:])
    mesh = imesh.run_mesher({"kind": "file", "path": path, "dims": {}, "scale_to_mm": 1.0}, "mesh", size, 0.5,
                            os.path.join(OUT, f"kalthoff_mesh_{size:g}"))
    name = "Maraging steel (Kalthoff test: E 190 GPa, strength 1.733 GPa)"
    # (strength: Geelen et al., cohesive strength; E, nu, rho as Geelen / Zhou)
    mat = im.Material(name, 8000.0, 190.0, 0.3, 0.0, 0.0, 0.0, 0.0, brittle_mpa=1733.0)
    P = mesh.nodes
    impact, sym, mid = [], [], []
    for f in mesh.faces:
        c = P[np.unique(mesh.face_nodes([f]))]
        if np.all(np.abs(c[:, 0]) < 1e-6) and np.all(c[:, 1] <= 24.5 + 1e-6):
            impact.append(f)
        if np.all(np.abs(c[:, 1]) < 1e-6):
            sym.append(f)
        if np.all(np.abs(c[:, 2]) < 1e-6):
            mid.append(f)
    if not impact or not sym or not mid:
        raise RuntimeError(f"faces not found: impact {impact}, symmetry {sym}, middle of the thickness {mid}")
    st = imod.Study(name="kalthoff", type="dynamic")
    st.geometry = imod.Geometry(kind="file", path=path)
    st.bodies = [imod.BodySetup(tag=t, name=nm, material=mat.to_dict()) for t, nm in zip(mesh.bodies, mesh.body_names)]
    st.fixtures = [imod.Fixture(kind="roller", faces=sym, name="symmetry"),
                   imod.Fixture(kind="roller", faces=mid, name="middle of the thickness")]
    st.loads = [imod.Load(kind="velocity", faces=impact, value=16.5, direction=[1.0, 0.0, 0.0], curve="ramp_hold",
                          rise_ms=0.001, name="impact")]
    st.run = imod.RunSettings(end_time_ms=0.09, frames=3, self_contact=False, debris=False)
    t0 = time.time()
    if own:
        from solverstudio.modules.impact import explicit
        r = explicit.run(st, mesh)
        gone = np.nonzero(np.isfinite(r["t_fail"]))[0]
        when = r["t_fail"][gone]
        cen = r["nodes"][r["tets"][gone]].mean(axis=1)
    else:
        rw = os.path.join(OUT, f"kalthoff_radioss_{size:g}")
        _s, _e, t_run = deck.write(st, mesh, rw)
        _job(rw, t_run)
        tb = break_times(rw)
        gone = np.array(sorted(tb), int) - 1                          # (the deck numbers the elements from 1, one body)
        when = np.array([tb[g + 1] for g in gone])
        cen = P[mesh.tets[gone][:, :4]].mean(axis=1)
    secs = time.time() - t0
    t_end = st.run.end_time_ms
    if not len(gone):
        return None, None, 0, t_end, len(mesh.tets), secs
    tip = np.array([50.0, 25.0])
    # only the crack that grows from the notch tip: the broken elements connected (within 2 edges) to the one nearest
    # the tip - other damage (the impact corner, reflected waves at the far edges) is a separate cluster
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    pairs = cKDTree(cen).query_pairs(2.0 * size, output_type="ndarray")
    from scipy.sparse import coo_matrix
    adj = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(cen), len(cen))) \
        if len(pairs) else coo_matrix((len(cen), len(cen)))
    _n, lab = connected_components(adj, directed=False)
    k0 = int(np.argmin(np.linalg.norm(cen[:, :2] - tip, axis=1)))
    d = cen[lab == lab[k0], :2] - tip
    near = d[np.linalg.norm(d, axis=1) < 30.0]               # the first 30 mm: the propagation angle
    if len(near) < 5:
        return None, None, len(gone), t_end, len(mesh.tets), secs
    w_, v_ = np.linalg.eigh(near.T @ near)                    # the line through the tip that fits the broken elements
    dirv = v_[:, np.argmax(w_)]
    if dirv @ near.mean(axis=0) < 0:
        dirv = -dirv
    ang = math.degrees(math.atan2(dirv[1], dirv[0]))
    # speed: how far the crack has come at each break (the farthest so far), a line through it between 5 and 40 mm
    far = d @ dirv
    k = np.argsort(when[lab == lab[k0]])
    t_, x_ = when[lab == lab[k0]][k], np.maximum.accumulate(far[k])
    sel = (x_ > 5) & (x_ < 40)
    speed = float(np.polyfit(t_[sel], x_[sel], 1)[0]) if sel.sum() > 5 else None                     # mm/ms = m/s
    return ang, speed, len(gone), t_end, len(mesh.tets), secs


def main(args=()):
    from impactstudio import materials as im
    ok = True
    pick = [a for a in args if a in ("cube", "kalthoff", "bar", "steel")] or ["cube", "kalthoff", "bar", "steel"]
    both = (("OpenRadioss", False), ("own solver", True))

    def tell(name, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    if "cube" in pick:
        glass = im.get("Glass (soda-lime), elastic").to_dict()
        resin = im.Material("Casting resin of my own", 1200.0, 3.2, 0.38, 0.0, 0.0, 0.0, 0.0,
                            brittle_mpa=30.0).to_dict()
        for name, tag, mat, limit, v, t_end in (("B1 glass cube", "b1_tension", glass, 45.0, 0.02, 0.45),
                                                ("B1b cube of one's own material", "b1b_own", resin, 30.0, 0.1, 1.3)):
            for who, own in both:
                try:
                    tb, _vm, _r = cube(tag, +1, v, t_end, mat, own)
                    s = mat["E"] * 1e3 * math.log1p(v * tb / 10.0) if tb else None
                    tell(f"{name} pulled, {who}", s is not None and abs(s / limit - 1) <= 0.03,
                         f"first break at {s:.2f} MPa, entered {limit:g} ({(s / limit - 1) * 100:+.1f} %)" if s else
                         "nothing broke")
                except Exception as e:  # noqa: BLE001
                    tell(f"{name}, {who}", False, f"ERROR {e}")
        try:
            tb, _vm, _r = cube("b1_hq", +1, 0.02, 0.45, glass, False, True)
            s = glass["E"] * 1e3 * math.log1p(0.02 * tb / 10.0) if tb else float("nan")
            tell("B1 glass cube pulled, OpenRadioss, high accuracy", abs(s / 45.0 - 1) <= 0.03, f"first break at {s:.2f} MPa, entered 45")
        except Exception as e:  # noqa: BLE001
            tell("B1 high accuracy", False, f"ERROR {e}")
        for who, own in both:
            try:
                tb, vm, _r = cube("b2_compression", -1, 0.02, 0.9, glass, own)
                tell(f"B2 glass cube pushed, {who}", tb is None and vm > 80.0,
                     f"to {vm:.1f} MPa: {'nothing broke' if tb is None else 'broke'}")
            except Exception as e:  # noqa: BLE001
                tell(f"B2, {who}", False, f"ERROR {e}")
    if "kalthoff" in pick:
        for size in (3.0, 1.5) + ((0.75,) if "fine" in args else ()):
            for who, own in both:
                if own and size < 1.0:
                    continue                                       # (hours on the own solver)
                try:
                    ang, speed, n, t, ne, secs = kalthoff(size, own)
                    good = ang is not None and abs(ang - 70.0) <= 10.0 and speed is not None and 829 <= speed <= 2102
                    text = (f"{ne} elements of {size:g} mm, {n} broke by {t * 1e3:.0f} us; crack at "
                            f"{ang if ang is None else round(ang, 1)} deg to the notch (experiment about 70; published "
                            f"simulations 56-76), {speed if speed is None else round(speed)} m/s (Ren et al. "
                            f"1658-1699; 75 % of the Rayleigh speed is 2102), {secs:.0f} s")
                    if size > 2:
                        print(f"   B3 Kalthoff-Winkler, {who}: {text}", flush=True)
                    else:
                        tell(f"B3 Kalthoff-Winkler, {who}", good, text)
                except Exception as e:  # noqa: BLE001
                    tell(f"B3 {who}", False, f"ERROR {e}")
    if "bar" in pick:
        for who, own, hq in (("OpenRadioss, standard", False, False), ("OpenRadioss, high accuracy", False, True),
                             ("own solver, standard", True, False)):
            err = []
            for n in (1, 2, 3, 5):
                try:
                    f, where, ne, secs = bent_bar(n, hq, own)
                    err.append(f or float("inf"))
                    print(f"   B4 glass bar bent, {who}, {n} elements ({ne} in all): " + (
                        f"first break at {f:.2f} x the exact pressure (from the middle, height: {where})" if f else
                        "no break up to twice the exact pressure") + f", {secs:.0f} s", flush=True)
                except Exception as e:  # noqa: BLE001
                    err.append(float("nan"))
                    print(f"   B4 {who}, {n} elements: ERROR {e}", flush=True)
            falls = all(abs(a - 1) >= abs(b - 1) or abs(b - 1) < 0.05 for a, b in zip(err, err[1:]))
            tell(f"B4 glass bar bent, {who}", abs(err[-1] - 1) <= 0.20 and falls,
                 "pressure at the first break with 1, 2, 3, 5 elements " +
                 ", ".join(f"{(e - 1) * 100:+.0f} %" for e in err))
    if "steel" in pick:                       # (the bar's normals: x the pushed end, y the symmetry, z none)
        for what, rule in (("the program's rule", None), ("no face holds rotations", lambda a: False),
                           ("only the symmetry does", lambda a: a == 1), ("only the pushed end does", lambda a: a == 0)):
            try:
                e = [steel_bar(n, rule) for n in (1, 2, 3)]
                text = "energy with 1, 2, 3 elements " + ", ".join(f"{100 * v:+.1f} %" for v in e)
                if rule is None:
                    tell("B5 steel bar bent, high accuracy", abs(e[0]) <= 0.10, text)
                else:
                    print(f"   B5 {what}: {text}", flush=True)
            except Exception as e:  # noqa: BLE001
                tell(f"B5 {what}", False, f"ERROR {e}")
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main(sys.argv[1:]) else 1)
