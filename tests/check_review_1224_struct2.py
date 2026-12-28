"""Regression checks of the code review of 2026-12-24, structural part 2: composite damage (sign of a driven end value,
crack-band start of load control, a driven face touching a fixture, Roller), piezo charge sign and Roller, crack set-up
checks, two-way coupling without a heat path, vibro-acoustic Roller, full-model crack front, Paris integration at K = 0.
Small models (a 2-D strip of 160 triangles, coupons and a cantilever of a few hundred tetrahedra, a 10 x 10 x 2 mm
plate): both solvers where a run is needed, a few minutes in all.

T1  a driven end value below zero (a coupon strain into compression; here the end of a strip driven to -1 %): the
    plies fail in compression - ply discount and continuum damage, the first failure with its sign = CLT under -Nx
    (0.1 %), fibre compression of the 0 deg plies (2-D membrane strip, both solvers). Displacement control along a
    Force that points to -Z: see T3 (the driver, the load and the displacement are along the Force);
T2  load-controlled continuum damage of a [90]4 coupon whose elements are larger than the matrix crack band: the
    ultimate is the lowered strength sqrt(2 E2 Gmt / Lc) x thickness (0.5 %), not the full-strength first failure;
T3  displacement control along a Force pointing to -Z, the Force face sharing an edge with the fixture: the held nodes
    stay held, every other node of the face moves by the driver, the measured displacement = the driver, driver /
    load / first failure positive along the Force, the solvers agree, the result says so;
T4  piezo: the charge on the +100 V electrode of a plain capacitor is +C V, on the 0 V one -C V (both solvers);
T5  crack: a Fixed X / Y / Z on the ligament that is not along its normal is refused (picked and embedded crack);
T6  crack: the picking tessellation's triangles unoriented (every other one flipped): still one plane, the same front;
T7  two-way coupling, steady, Joule heat without a temperature / convection condition: refused by multiphysics.run
    before either solver starts (scikit-fem skipped the current, Elmer solved it);
T8  composite damage / vibro-acoustics: a Roller on faces that are not one flat axis-aligned plane -> ValueError with
    a message (a SystemExit escaped the run's worker thread and the run dialog hung);
Tx  piezo Roller taken by both solvers (stroke d33 V); full-model crack without a front in the mesh -> a clear
    message; Paris integration with K = 0 -> a clear message.
"""
import copy
import os
import sys
import types

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, clt, laminate, composite_damage as cdm  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "review_1224_struct2")
MAT = materials.Material("carrier", 1600.0, 100.0, 0.3, 0, 0, 0).to_dict()
STEEL = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
# WWFE T300/BSL914C (as bench_composite_damage.py)
T300 = dict(E1=138, E2=11, E3=11, nu12=0.28, nu13=0.28, nu23=0.4, G12=5.5, G13=5.5, G23=11 / 2.8,
            Xt=1500, Xc=900, Yt=27, Yc=200, S12=80)
G_CDM = dict(Gft=80.0, Gfc=80.0, Gmt=0.3, Gmc=0.8)
BAD = []


def check(tag, ok, text):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)


def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300)


def raised(fn):
    """The message of what fn() raises ('' when it returns); a SystemExit is reported as such."""
    try:
        fn()
    except SystemExit as e:
        return f"SystemExit: {e}"
    except Exception as e:  # noqa: BLE001
        return f"{type(e).__name__}: {e}"
    return ""


# ------------------------------------------------------------------------------------------ composite damage
def strip2d(L=10.0, W=2.0, nx=20, ny=4):
    """Structured triangles of an L x W strip (x 0..L, y -W/2..W/2): nodes, triangles, the end nodes, the left end's
    middle node."""
    xs, ys = np.linspace(0.0, L, nx + 1), np.linspace(-W / 2, W / 2, ny + 1)
    X = np.array([(x, y, 0.0) for y in ys for x in xs])

    def k(i, j):
        return j * (nx + 1) + i
    T = np.array([t for j in range(ny) for i in range(nx)
                  for t in ((k(i, j), k(i + 1, j), k(i + 1, j + 1)), (k(i, j), k(i + 1, j + 1), k(i, j + 1)))])
    left = np.nonzero(np.abs(X[:, 0]) < 1e-9)[0]
    right = np.nonzero(np.abs(X[:, 0] - L) < 1e-9)[0]
    return X, T, left, right, int(left[np.argmin(np.abs(X[left, 1]))])


def t1_negative_driver():
    """The right end of a [0/90]s strip driven to -1 % strain (x_max < 0, as a coupon strain into compression; the
    probe along -X): the solvers' driven path with a negative end."""
    L_, W_ = 10.0, 2.0
    X, T, left, right, mid = strip2d(L_, W_)
    lay = [(0.125, 0), (0.125, 90), (0.125, 90), (0.125, 0)]
    p = clt.ply_props(T300, G_CDM)
    ev, fpf, _lpf, _d = clt.Laminate(p, lay).discount_path([-1.0, 0.0, 0.0], "hashin")   # CLT under -Nx
    for method in ("discount", "cdm"):
        job = {"dim": 2, "mat": p, "method": method, "criterion": "hashin", "lc": 0.1, "plies": [list(x) for x in lay],
               "fix": [{"nodes": left.tolist(), "comps": [0]}, {"nodes": [mid], "comps": [1]}], "loads": [],
               "control": {"kind": "disp", "nodes": right.tolist(), "comp": 0},
               "probe": {"nodes": right.tolist(), "dir": [-1.0, 0.0, 0.0]}, "x_max": -0.01 * L_, "steps": 20,
               "batch": 0.01}
        job.update(cdm.thermal_job({}))
        for name in cdm.available():
            z = cdm.run_job(name, job, {"X": X, "cells": T}, os.path.join(OUT, f"T1_{method}", name))
            x_f = float(z["x_fpf"])
            n_f = x_f * float(z["P1"]) / W_                       # resultant at the first failure (N/mm)
            dmg = float(np.max(np.asarray(z["d_end"])[..., :2]))  # largest fibre damage at the end
            mode = clt.MODES[int(z["fpf_mode"])]
            good = x_f < 0 and rel(n_f, -fpf) < 1e-3 and mode == "fc" and (dmg >= 0.999 if method == "discount"
                                                                              else dmg > 0.0)
            check("T1", good, f"{method:8s} {name:10s}: first failure at the driver {x_f:.6g} mm, Nx {n_f:.6g} N/mm "
                  f"(CLT {-fpf:.6g} N/mm, {clt.MODES[ev[0][2]]}), mode {mode}, largest fibre damage at the end "
                  f"{dmg:.3g}")


def coupon(o, layup, tag, side=2.0):
    """A flat laminate coupon (side x side x thickness, linear tetrahedra), plies cut (as bench_composite_damage)."""
    h = sum(t for t, _a in layup)
    geo = {"kind": "box", "path": "", "dims": {"x": side, "y": side, "z": h}, "scale_to_mm": 1.0}
    oo = dict(o, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[list(x) for x in layup])
    d = os.path.join(OUT, tag)
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(d, "geometry"))
    m = mesher.run_mesher(laminate.geometry_with_layup(geo, oo, tess.nodes), "mesh", max(side / 2, 2 * h / len(layup)),
                          0.4, os.path.join(d, "mesh"))
    return oo, m


def t1_coupon_compression():
    """A [0/90]s coupon (3-D, through composite_damage.job_for), its Nx strain driven to -1 %: ply discount, the
    first-ply failure = CLT under -Nx (0.1 %), the 0 deg plies' fibres in compression, a ply failed."""
    lay = [(0.125, 0), (0.125, 90), (0.125, 90), (0.125, 0)]
    oo, m = coupon(T300, lay, "T1_coupon")
    st = model.StructStudy(name="coupon", type="composite_damage", material=MAT, ortho=oo,
                           damage=dict(method="discount", criterion="hashin", control="coupon", N=[1.0, 0.0, 0.0],
                                       coupon_ctrl=0, x_max=-0.01))
    _ev, fpf, _lpf, _d = clt.Laminate(clt.ply_props(oo, {}), lay).discount_path([-1.0, 0.0, 0.0], "hashin")
    for name in cdm.available():
        r = cdm.run(name, st, m, os.path.join(OUT, "T1_coupon", name))
        v = cdm.numbers(r)
        cd = r.cdamage
        mode = clt.MODES[int(cd["fpf_mode"])]
        failed = max(max(d[0], d[1]) for d in cd["plies_end"])
        check("T1", v["x_fpf"] < 0 and rel(v["P_fpf"], -fpf) < 1e-3 and mode == "fc" and failed >= 0.999,
              f"coupon {name:10s}: first-ply failure at the strain {v['x_fpf']:.5g}, Nx {v['P_fpf']:.6g} N/mm (CLT "
              f"{-fpf:.6g}), mode {mode}, largest fibre damage of a ply at the end {failed:.3g}")


def t2_crack_band_start():
    """[90]4 coupon under Nx (transverse tension), continuum damage, load control, Lc 2 mm above the matrix crack band
    2 E2 Gmt / Yt^2 = 1.44 mm: every element starts at the lowered strength r Yt, r = sqrt(1.44 / 2) - the laminate's
    peak. The run started at the full-strength first failure Yt and reported it as the ultimate (18 % high)."""
    o = dict(T300, E2=9, E3=9, G23=9 / 2.8, Yt=50)
    lay = [(0.25, 90)] * 4
    h = 1.0
    oo, m = coupon(o, lay, "T2")
    dmg = dict(method="cdm", criterion="hashin", control="coupon", N=[1.0, 0.0, 0.0], lc=2.0, steps=20,
               Gft=100.0, Gfc=100.0, Gmt=0.2, Gmc=1.0)
    st = model.StructStudy(name="coupon", type="composite_damage", material=MAT, ortho=oo, damage=dmg)
    r_mt = float(np.sqrt(clt.snap_limit(clt.ply_props(oo, dmg))[2] / 2.0))
    for name in cdm.available():
        r = cdm.run(name, st, m, os.path.join(OUT, "T2", name))
        v = cdm.numbers(r)
        good = v["reached"] and rel(v["P_ult"], r_mt * 50.0 * h) < 5e-3 and rel(v["P_fpf"], 50.0 * h) < 1e-3
        check("T2", good, f"{name:10s}: ultimate {v['P_ult']:.5g} N/mm (lowered strength x h {r_mt * 50.0 * h:.5g}, "
              f"r {r_mt:.4f}), first-ply failure {v['P_fpf']:.5g} N/mm (Yt h {50.0 * h:g})")


def cantilever(tag):
    """A 4 x 2 x 1 mm [0/90]s box (linear tetrahedra, plies cut) and a face finder (axis, coordinate)."""
    lay = [(0.25, 0), (0.25, 90), (0.25, 90), (0.25, 0)]
    geo = {"kind": "box", "path": "", "dims": {"x": 4.0, "y": 2.0, "z": 1.0}, "scale_to_mm": 1.0}
    o = dict(T300, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[list(x) for x in lay])
    d = os.path.join(OUT, tag)
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(d, "geometry"))
    m = mesher.run_mesher(laminate.geometry_with_layup(geo, o, tess.nodes), "mesh", 0.6, 0.4, os.path.join(d, "mesh"))
    lo, hi = m.nodes.min(0), m.nodes.max(0)

    def face(axis, high):
        at = hi[axis] if high else lo[axis]
        hit = [int(q) for q in m.faces if np.allclose(m.nodes[m.face_nodes([q])][:, axis], at)]
        assert len(hit) == 1, hit
        return hit[0]
    return o, m, face


def t3_driven_face_touches_fixture():
    """Cantilever fixed at its root, displacement control through a Force on the whole top face along -Z: the top face
    shares the root's top edge. Those nodes were driven although held (the solvers then drove another, unrelated
    unknown); now the fixture holds them and the rest of the face moves by the driver."""
    from solverstudio.modules.structural.common import face_node_ids
    o, m, face = cantilever("T3")
    root, top = face(0, False), face(2, True)
    st = model.StructStudy(name="cantilever", type="composite_damage", material=MAT, ortho=o,
                           fixtures=[model.Fixture("fixed", [root])],
                           loads=[model.Load("force", [top], 100.0, [0.0, 0.0, -1.0])],
                           damage=dict(G_CDM, method="cdm", criterion="hashin", control="disp", x_max=0.002, steps=2))
    job, _arrays = cdm.job_for(st, m, os.path.join(OUT, "T3"))
    held = set(face_node_ids(m, [root]).tolist())
    drv = [int(n) for n in job["control"]["nodes"]]
    shared = len(set(face_node_ids(m, [top]).tolist()) & held)
    check("T3", shared > 0 and not set(drv) & held and int(job["control"].get("held", 0)) == shared
          and set(job["probe"]["nodes"]) == set(drv),
          f"{shared} node(s) of the top face are held by the root fixture: left out of the driven set "
          f"({len(drv)} driven) and of the measured displacement")
    # the driver runs 0 .. x_max > 0 along the Force (-Z): the driven nodes move by -x_max in z
    check("T3", float(job["x_max"]) > 0 and float(job["control"].get("sign", 1.0)) == -1.0,
          f"displacement control along -Z: driver end {float(job['x_max']):g} mm along the Force, sign "
          f"{job['control'].get('sign')}")
    x = float(job["x_max"]) * float(job["control"].get("sign", 1.0))
    res = []
    for name in cdm.available():
        r = cdm.run(name, st, m, os.path.join(OUT, "T3", name))
        res.append(r)
        u = np.asarray(r.disp, float)
        cv = np.asarray(r.cdamage["curve"], float)
        e_drv = float(np.max(np.abs(u[drv, 2] - x))) / abs(x)
        e_fix = float(np.max(np.abs(u[sorted(held)]))) / abs(x)
        e_U = rel(float(cv[-1, 2]), abs(x))
        note = any("held by a fixture" in n for n in r.notes)
        x_f = float(r.cdamage["x_fpf"])
        check("T3", e_drv < 1e-9 and e_fix < 1e-12 and e_U < 1e-9 and x_f > 0 and float(cv[-1, 1]) > 0 and note,
              f"{name:10s}: driven nodes at {x:g} mm in z ({e_drv:.1e}), held nodes still ({e_fix:.1e}), measured "
              f"displacement {cv[-1, 2]:.6g} mm and load {cv[-1, 1]:.5g} N along the Force, first failure at "
              f"{x_f:.4g} mm along it, note {'given' if note else 'MISSING'}")
    if len(res) >= 2:
        a, b = (np.asarray(r.disp, float) for r in res[:2])
        d = float(np.max(np.abs(a - b))) / float(np.max(np.abs(a)))
        check("T3", d < 1e-6, f"the two solvers' displacement fields agree ({d:.1e})")


def t8_composite_roller():
    o, m, face = cantilever("T8")
    root, top, y0, z0 = face(0, False), face(2, True), face(1, False), face(2, False)
    st = model.StructStudy(name="cantilever", type="composite_damage", material=MAT, ortho=o,
                           fixtures=[model.Fixture("fixed", [root]), model.Fixture("roller", [y0, z0], "Bent roller")],
                           loads=[model.Load("force", [top], 100.0, [0.0, 0.0, -1.0])],
                           damage=dict(method="discount", criterion="hashin", control="load"))
    got = raised(lambda: cdm.job_for(st, m, os.path.join(OUT, "T8")))
    check("T8", got.startswith("ValueError") and "Bent roller" in got and "flat" in got,
          f"composite damage, a Roller on two perpendicular faces: {got or 'no error'}")


# ------------------------------------------------------------------------------------------ piezo
def t4_piezo():
    from solverstudio.modules.structural import piezo
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 2}, "scale_to_mm": 1.0},
                          "mesh2", 2.0, 0.5, os.path.join(OUT, "T4", "plate"))
    f = m.find_face
    bot, top, xm, ym = f([0, 0, 0]), f([0, 0, 2]), f([-5, 0, 1]), f([0, -5, 1])
    V = [model.Load("voltage", [bot], 0.0), model.Load("voltage", [top], 100.0)]
    # a plain capacitor (no piezoelectric coupling): the electrode at the higher potential carries + C V
    pz = dict(piezo.PRESETS[piezo.DEFAULT], e31=0.0, e33=0.0, e15=0.0, pyro=0.0)
    C = pz["eps33"] * piezo.EPS0 * 100e-6 / 2e-3                        # F (10 x 10 mm, 2 mm apart)
    fx = [model.Fixture("fix_z", [bot]), model.Fixture("fix_x", [xm]), model.Fixture("fix_y", [ym])]
    st = model.StructStudy(type="piezo", material=MAT, piezo=pz, pz_dir=[0, 0, 1], fixtures=fx, loads=V)
    for name in solvers.available_for(st):
        r = solvers.run(name, st, m, os.path.join(OUT, "T4", "cap_" + name.replace(" ", "_")))
        q0, q1 = (float(q) for q in r.charges)
        check("T4", rel(q1, C * 100) < 2e-3 and rel(q0, -C * 100) < 2e-3,
              f"{name:10s}: capacitor, charge on the +100 V electrode {q1 * 1e9:+.5g} nC, on the 0 V one "
              f"{q0 * 1e9:+.5g} nC (C V = {C * 100 * 1e9:.5g} nC)")
    # the actuator of bench_piezo P1 on a Roller instead of Fixed Z: stroke d33 V on both solvers
    pz = dict(piezo.PRESETS[piezo.DEFAULT])
    d33 = float(piezo.d_matrix(pz)[2, 2])
    st = model.StructStudy(type="piezo", material=MAT, piezo=pz, pz_dir=[0, 0, 1], loads=V,
                           fixtures=[model.Fixture("roller", [bot]), model.Fixture("fix_x", [xm]),
                                     model.Fixture("fix_y", [ym])])
    res = []
    for name in solvers.available_for(st):
        got = []
        msg = raised(lambda: got.append(solvers.run(name, st, m, os.path.join(OUT, "T4", "roller_" +
                                                                                 name.replace(" ", "_")))))
        if msg:
            check("Tx", False, f"{name}: piezo actuator on a Roller: {msg.splitlines()[0]}")
            continue
        r = got[0]
        res.append(r)
        uz = abs(float(r.disp[m.face_nodes([top]), 2].mean()))
        check("Tx", rel(uz, d33 * 100 * 1e3) < 2e-3, f"{name:10s}: piezo actuator on a Roller, stroke {uz:.5g} mm "
              f"(d33 V = {d33 * 100 * 1e3:.5g} mm)")
    check("Tx", len(res) >= 2 and solvers.verdict(st, res)[0] == "verified",
          f"piezo actuator on a Roller: {len(res)} solvers, verdict "
          f"{solvers.verdict(st, res)[0] if len(res) >= 2 else 'single'}")


# ------------------------------------------------------------------------------------------ fracture
def t5_t6_crack_checks():
    from solverstudio.modules.structural import fracture
    a, b, h, B = 6.0, 12.0, 10.0, 4.0
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True,
           "dims": {"parts": [{"kind": "box", "p0": [0, 0, 0], "size": [a, h, B]},
                              {"kind": "box", "p0": [a, 0, 0], "size": [b - a, h, B]}]}}
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "T5", "geometry"))
    f = tess.find_face
    cf, lig = f([a / 2, 0, B / 2]), f([(a + b) / 2, 0, B / 2])
    tops = [f([a / 2, h, B / 2]), f([(a + b) / 2, h, B / 2])]
    picked = {"faces": [cf], "ligament": [lig], "radius": 0.0, "state": "plane_strain"}
    emb = fracture.prepare(tess, {"model": "embedded", "plane": [cf, lig], "center": [(a + b) / 2, 0.0, B / 2],
                                  "dir": [1.0, 0.0, 0.0], "c": 0.8, "a": 0.8, "radius": 0.0, "state": "plane_strain"})
    for label, crack, held_faces in (("picked crack", picked, [lig]), ("embedded crack", emb, [cf, lig])):
        for kind, want in (("fix_y", True), ("roller", True), ("fix_x", False), ("fix_z", False)):
            st = model.StructStudy(type="static", material=STEEL, crack=crack,
                                   fixtures=[model.Fixture(kind, held_faces)], loads=[model.Load("pressure", tops, -100.0)])
            got = raised(lambda: fracture.check(st, tess))
            check("T5", (got == "") == want, f"{label}, {kind} on the crack plane (normal Y): "
                  f"{'accepted' if not got else got.splitlines()[0][:110]}")
    g0 = fracture.geometry(tess, picked)
    t2 = copy.copy(tess)
    t2.tris = tess.tris.copy()
    flip = np.nonzero(np.isin(t2.tri_face, [cf, lig]))[0][::2]
    t2.tris[flip] = t2.tris[flip][:, [0, 2, 1]]
    g = []
    got = raised(lambda: g.append(fracture.geometry(t2, picked)))
    same = bool(g) and np.allclose(g[0]["seg_l"], g0["seg_l"]) and abs(abs(float(g[0]["normal"][1])) - 1) < 1e-9
    check("T6", not got and same, f"{len(flip)} triangles of the crack plane flipped (unoriented tessellation): "
          f"{got or 'one plane, the same front and advance direction'}")


def tx_crack_small():
    from solverstudio.modules.structural import crack_path, fracture
    fake = types.SimpleNamespace(nodes=np.zeros((4, 3)), crack_front=None)
    got = raised(lambda: crack_path.fronts(fake, [[[0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]], [0.0, 0.0, 1.0]))
    check("Tx", got.startswith("RuntimeError") and "front was not found" in got,
          f"full-model crack, no front in the mesh: {got or 'no error'}")
    for K in ([0.0, 0.0, 0.0], [5.0, 0.0], [5.0, 6.0, 0.0]):
        a = np.linspace(1.0, 2.0, len(K))
        out = []
        got = raised(lambda: out.append(fracture.paris_cycles(a, K, 1e-11, 3.0, 0.0)))
        check("Tx", got.startswith("ValueError") and "K_I is zero" in got,
              f"Paris integration with K {K}: {got.splitlines()[0][:120] if got else f'cycles {out[0][0]}'}")
    N, _end, _why = fracture.paris_cycles([1.0, 2.0, 3.0], [5.0, 6.0, 7.0], 1e-11, 3.0, 0.0)
    check("Tx", np.all(np.isfinite(N)) and np.all(np.diff(N) > 0), f"Paris integration with K > 0: cycles {N}")


# ------------------------------------------------------------------------------------------ two-way coupling
def t7_joule_without_heat_path():
    """multiphysics.run refuses before a solver starts (the window's preflight says the same for every Coupled
    study); the child is replaced here, so an accepted set-up starts nothing."""
    from solverstudio.modules.structural import multiphysics, common
    el = [model.Load("voltage", [1], 0.0), model.Load("voltage", [2], 1.0)]
    started = []
    old = common.run_child
    common.run_child = lambda *a, **k: started.append(a[0]) or "started"
    try:
        for th, transient, want in (([], False, True), ([model.Load("heat_flux", [3], 1.0)], False, True),
                                    ([model.Load("convection", [3], 10.0, value2=20.0)], False, False),
                                    ([model.Load("temperature", [3], 20.0)], False, False), ([], True, False)):
            st = model.StructStudy(type="thermal_stress", material=MAT, loads=el + th, transient=transient,
                                   coupling={"on": True, "rho_beta": 0.004})
            for name in multiphysics.SOLVERS:
                n0 = len(started)
                got = raised(lambda: multiphysics.run(name, st, types.SimpleNamespace(path=""), OUT))
                refused = got.startswith("ValueError") and "Joule heating needs a temperature or convection" in got
                check("T7", refused == want and (len(started) == n0) == want,
                      f"two-way {name:10s} {'over time' if transient else 'steady'}, voltages + "
                      f"{', '.join(l.kind for l in th) or 'no thermal load'}: "
                      f"{'refused' if refused else 'started' if len(started) > n0 else got}")
    finally:
        common.run_child = old


# ------------------------------------------------------------------------------------------ vibro-acoustics
def t8_vibroacoustic_roller():
    from solverstudio.modules.structural import vibroacoustic as va
    geo = {"kind": "parts", "path": "", "fragment": True, "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [-10, -10, 0], "size": [20, 20, 100], "name": "Bar"},
        {"kind": "box", "p0": [-10, -10, 100], "size": [20, 20, 200], "name": "Fluid"}]}}
    m = mesher.run_mesher(geo, "mesh2", 20.0, 0.5, os.path.join(OUT, "T8va", "mesh"))
    bar = m.bodies[m.body_names.index("Bar")]
    side_x, side_y = m.find_face([-10, 0, 50], body=bar), m.find_face([0, -10, 50], body=bar)
    poly = {"name": "polymer", "density": 1200.0, "E": 5.0, "nu": 0.0, "yield_mpa": 0, "uts_mpa": 0, "eps_u": 0}
    st = model.StructStudy(type="vibroacoustic", material=poly, sound_speed=1500.0, fluid_density=1000.0, n_modes=4,
                           fixtures=[model.Fixture("fixed", [m.find_face([0, 0, 0])]),
                                     model.Fixture("roller", [side_x, side_y], "Side roller")])
    got = raised(lambda: va.prepare(st, m, os.path.join(OUT, "T8va", "job")))
    check("T8", got.startswith("ValueError") and "Side roller" in got and "flat" in got,
          f"vibro-acoustics, a Roller on two perpendicular faces: {got or 'no error'}")


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for fn in (t7_joule_without_heat_path, tx_crack_small, t5_t6_crack_checks, t8_composite_roller,
               t8_vibroacoustic_roller, t1_negative_driver, t1_coupon_compression, t2_crack_band_start,
               t3_driven_face_touches_fixture, t4_piezo):
        try:
            fn()
        except Exception as e:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            check(fn.__name__, False, f"raised {type(e).__name__}: {e}")
    print("ALL PASS" if not BAD else f"SOME FAIL: {sorted(set(BAD))}")
    sys.exit(1 if BAD else 0)
