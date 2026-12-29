"""Regression checks of the faults the ledger check of 2026-12-25 found, repaired 2026-12-27.

H1 CalculiX on bricks: 10 W on a side of a cube whose bottom is held -> 10 W through the bottom (0.01 %; the heat applied on
   the shared edge's nodes was left out: 9.583 W on 4 x 4 x 4 bricks). By energy balance, no other solver needed.
H2 CalculiX, transient heat with convection beside the held face, on tetrahedra, judged by energy: heat in through the held
   face = heat out to the air + heat stored in the last step, both integrated here from the printed temperatures (0.1 %, a
   tenth of the verdict's 1 %; h = 50 and 5000 W/(m^2 K)). With h = 50 also against scikit-fem (0.1 %). Not with h = 5000:
   there the flow at the edge between the air and the held face is not resolved by any mesh of this size, and the solvers'
   ways to integrate the convection differ by 12 % (2.5 mm) and 8 % (1.25 mm) while each one's own balance closes (measured
   2026-12-27; the first version of this check compared the solvers there and failed for that reason).
Z1 Piezo, two blocks with a Free interface at 0 V and 100 V: every coincident node pair keeps its own side's potential
   (exact: the electrodes' own values), FEniCSx and scikit-fem.
A1 Arrows on a cube given with inward triangles and on a scrambled one: all point out.
A2 The arrows of 96 held faces on 100,000 triangles take under 1.5 s of processor time (it was 6 s; the window waits).
M1 Weld on a 316 plate over a steel bar without melting data: taken when the bar is away from the path (the run says how hot the
   bar got), refused when the path runs along the bar.
O1 Lens at field angles +5 and -5 degrees: the image lands at +/- focal length x tan 5 (1 %: the lens is thick), same spot size.
Usage: python tests/check_review_1227.py [--quick]   (--quick: A1, A2, O1 only)."""
import os
import shutil
import sys
import tempfile
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
BAD = []


def check(tag, ok, text):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)


def cube(n, per_side=1):
    """Cube 0..1 with n x n squares a side, outward triangles; per_side^2 faces a side -> nodes, tris, tri_face, normals."""
    nodes, tris, face, out = [], [], [], []
    g = np.arange(n + 1) / n
    for ax in range(3):
        for s in (0, 1):
            u, v = [(1, 2), (2, 0), (0, 1)][ax]
            P = np.zeros(((n + 1) ** 2, 3))
            a, b = np.meshgrid(g, g, indexing="ij")
            P[:, ax], P[:, u], P[:, v] = s, a.ravel(), b.ravel()
            i, j = (x.ravel() for x in np.meshgrid(np.arange(n), np.arange(n), indexing="ij"))
            q = i * (n + 1) + j + sum(len(x) for x in nodes)
            t = np.stack([np.c_[q, q + n + 1, q + n + 2], np.c_[q, q + n + 2, q + 1]], 1).reshape(-1, 3)
            tris.append(t if s else t[:, ::-1])
            face.append(np.repeat(len(out) + (i * per_side // n) * per_side + j * per_side // n, 2))
            nv = np.zeros(3)
            nv[ax] = 2 * s - 1
            out += [nv] * per_side ** 2
            nodes.append(P)
    P = np.concatenate(nodes)
    X, inv = np.unique(np.round(P, 9), axis=0, return_inverse=True)          # one node where sides meet
    return X, inv.ravel()[np.concatenate(tris)], np.concatenate(face), np.array(out)


def arrows():
    from impactstudio.gui.symbols import face_arrows
    X, t, f, out = cube(6)
    mixed = t.copy()
    flip = np.random.default_rng(1).random(len(t)) < 0.5
    mixed[flip] = mixed[flip][:, ::-1]
    for name, tt in (("outward", t), ("inward", t[:, ::-1]), ("scrambled", mixed)):
        wrong = n = 0
        for k in range(6):
            _p, nv = face_arrows(X, tt, f, [k])
            wrong += int((nv @ out[k] < 0.999).sum())
            n += len(nv)
        check("A1", n >= 24 and wrong == 0, f"{name} triangles: {wrong} of {n} arrows not square outward")
    X, t, f, out = cube(92, 4)
    c0 = time.process_time()
    _p, nv = face_arrows(X, t[:, ::-1], f, list(range(96)))
    sec = time.process_time() - c0
    check("A2", sec < 1.5 and len(nv) >= 96 * 4, f"{len(t)} triangles, 96 faces, {len(nv)} arrows: {sec:.2f} s (1.5)")


def lens_sign():
    from solverstudio.modules.optics import core
    surf = [{"radius": 50.0, "thickness": 5.0, "material": "1.5"}, {"radius": -50.0, "thickness": 10.0, "material": "air"}]
    spot = []
    for th in (5.0, -5.0):
        r = core.run_optiland(core.OpticsStudy(surfaces=surf, stop=0, epd=5.0, field_deg=th, wavelength_nm=550.0))
        y, want = float(np.nanmean(np.asarray(r["fan_y"], float)[-1])), r["efl"] * np.tan(np.radians(th))
        spot.append(r["rms_spot_um"])
        check("O1", abs(y / want - 1) < 0.01, f"field {th:+g} deg: image at {y:+.4f} mm, f tan(field) {want:+.4f} mm")
    check("O1", abs(spot[0] / spot[1] - 1) < 1e-9, "the same spot size on both sides")


def brick_heat(tmp):
    from solverstudio.core import hexmesh, materials
    from solverstudio.modules.structural import model, solvers
    mat = materials.Material("k 50", 7850, 200.0, 0.3, 0, 0, 0, k_wmk=50.0).to_dict()
    m = hexmesh.run_hexmesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 10}, "scale_to_mm": 1.0}, 2.5,
                              0.4, os.path.join(tmp, "hex"))
    st = model.StructStudy(name="H1", type="thermal", element="hex", material=mat, conductivity=50.0, loads=[
        model.Load("heat_flux", [m.find_face([5, 0, 5])], 10.0), model.Load("temperature", [m.find_face([0, 0, 0])], 20.0)])
    r = solvers.run("CalculiX", st, m, os.path.join(tmp, "h1"))
    check("H1", abs(r.heat - 10.0) < 1e-3, f"bricks, 10 W beside the held face: {r.heat:.5f} W through it (10)")


def transient_film(tmp):
    from solverstudio.core import mesher, materials
    from solverstudio.modules.structural import model, solvers
    mat = materials.Material("plastic", 1200, 3.0, 0.35, 0, 0, 0, k_wmk=0.3).to_dict()
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 10}, "scale_to_mm": 1.0}, "mesh2",
                          2.5, 0.5, os.path.join(tmp, "tet"))
    L = model.Load
    P, T10 = m.nodes, m.tets
    X = P[T10[:, :4]]
    vol = np.abs(np.linalg.det(X[:, 1:] - X[:, :1])) / 6.0
    share = np.zeros(len(P))                              # int N_i dV of straight 10-node tetrahedra: -V/20 and V/5
    for j in range(10):
        np.add.at(share, T10[:, j], vol * (-0.05 if j < 4 else 0.2))
    from solverstudio.modules.structural.run_calculix import face_tri6
    face = m.find_face([5, 0, 5])
    t6 = face_tri6(m, [face])
    area = np.linalg.norm(np.cross(P[t6[:, 1]] - P[t6[:, 0]], P[t6[:, 2]] - P[t6[:, 0]]), axis=1) / 2.0
    fshare = np.zeros(len(P))                             # int N_i dA: a third on each mid-side node
    for j in (3, 4, 5):
        np.add.at(fshare, t6[:, j], area / 3.0)
    for h in (50.0, 5000.0):
        air = L("convection", [face], h)
        air.value2 = 20.0
        st = model.StructStudy(name="H2", type="thermal", material=mat, conductivity=0.3, transient=True, t_end=100.0,
                               n_steps=20, t_init=20.0, cp=1500.0,
                               loads=[air, L("temperature", [m.find_face([0, 0, 0])], 100.0)])
        heat = {}
        for n in ("CalculiX", "scikit-fem"):
            r = solvers.run(n, st, m, os.path.join(tmp, f"h2_{h:g}_{n}"))
            fr = np.asarray(r.frames, float)
            out = float(h * 1e-6 * (fshare @ (fr[-1] - 20.0)))
            stored = float(1200 * 1500 * 1e-9 * (share @ (fr[-1] - fr[-2])) / 5.0)
            heat[n] = r.heat
            off = abs(r.heat / (out + stored) - 1)
            check("H2", len(fr) == 21 and off < 1e-3, f"h {h:g}, {n:10s} {r.heat:.6f} W in, {out:.6f} W to the air + "
                  f"{stored:.6f} W stored: {off * 100:.4f} % (0.1)")
        if h == 50.0:
            off = abs(heat["CalculiX"] / heat["scikit-fem"] - 1)
            check("H2", off < 1e-3, f"h 50, CalculiX against scikit-fem: {off * 100:.4f} % (0.1)")


def piezo_interface(tmp):
    from solverstudio.core import mesher, materials
    from solverstudio.modules.structural import model, solvers, piezo
    g0 = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [-5, -5, 0], "size": [10, 10, 4]}, {"kind": "box", "p0": [-5, -5, 4], "size": [10, 10, 4]}]}}
    tess = mesher.run_mesher(dict(g0, fragment=True), "tess", 3.0, 0.5, os.path.join(tmp, "z_tess"))
    b1, b2 = tess.bodies[:2]
    iface = [int(r[0]) for r in tess.interfaces]
    mat = materials.Material("pzt", 7500, 60.0, 0.3, 0, 0, 0).to_dict()
    st = model.StructStudy(name="Z1", type="piezo", material=mat, piezo=dict(piezo.PRESETS[piezo.DEFAULT]), pz_dir=[0, 0, 1])
    st.connections = [{"face": f, "a": int(b1), "b": int(b2), "type": "free"} for f in iface]
    est, geo = model.effective_study(st, g0)
    m = mesher.run_mesher(geo, "mesh2", 3.0, 0.5, os.path.join(tmp, "z_mesh"))
    side = {m.body_of_face(f): f for f in (iface[0], iface[0] + mesher.SPLIT_OFFSET)}
    low, high = (b1, b2)
    ends = [m.find_face([0, 0, 0], body=low), m.find_face([0, 0, 8], body=high)]
    est.fixtures = [model.Fixture("fixed", [f]) for f in ends]
    want = {low: 0.0, high: 100.0}
    est.loads = [model.Load("voltage", [ends[0]], 50.0), model.Load("voltage", [ends[1]], 50.0)] + \
                [model.Load("voltage", [side[b]], v) for b, v in want.items()]
    for name in solvers.available_for(est):
        r = solvers.run(name, est, m, os.path.join(tmp, "z_" + name))
        phi = np.asarray(r.temp, float)
        off = {b: float(np.abs(phi[m.face_nodes([side[b]])] - v).max()) for b, v in want.items()}
        check("Z1", max(off.values()) < 1e-6, f"{name:10s} Free interface at 0 V / 100 V: largest error on the 0 V side "
              f"{off[low]:.2e} V, on the 100 V side {off[high]:.2e} V")
    check("Z1", {"FEniCSx", "scikit-fem"} <= set(solvers.available_for(est)), "both piezo solvers were run")


def weld_bar(tmp):
    from solverstudio.core import mesher, materials
    from solverstudio.modules.manufacturing import process
    from solverstudio.modules.structural import model
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "dims": {"parts": [
        {"kind": "box", "p0": [-10, -6, 0], "size": [20, 12, 6], "name": "Plate"},
        {"kind": "box", "p0": [-10, -6, -4], "size": [20, 12, 4], "name": "Bar"}]}}
    m = mesher.run_mesher(geo, "mesh2", 2.5, 0.5, os.path.join(tmp, "weld"))
    names = dict(zip(m.body_names, m.bodies))
    st = model.StructStudy(name="M1", type="manufacturing",
                           material=materials.get("AISI 316 Stainless, annealed").to_dict())
    st.body_materials = {str(names["Bar"]): materials.Material("Steel X", 7800, 200.0, 0.3, 250.0, 0, 0, k_wmk=30.0,
                                                               cp=500.0).to_dict()}
    st.t_end, st.n_steps = 6.0, 60
    st.loads = [model.Load("convection", [m.find_face([0, 0, -4])], 10.0, value2=20.0)]
    cfg = {"process": "welding", "power": 300.0, "speed": 5.0, "depth_dir": [0.0, 0.0, -1.0], "a": 1.5, "b": 1.5, "cf": 1.5,
           "cr": 3.0, "mech": False}
    st.mfg = dict(cfg, path=[[-6, 0, 6], [6, 0, 6]])
    far = process.issues(st, m)
    st.mfg = dict(cfg, path=[[-6, -6, 0], [6, -6, 0]], depth_dir=[0.0, 1.0, 0.0])
    near = [i for i in process.issues(st, m) if "Steel X" in i and "melting data" in i]
    check("M1", not far and near, f"bar 6 mm from the path: {far or 'taken'}; path along the bar: refused {bool(near)}")
    st.mfg = dict(cfg, path=[[-6, 0, 6], [6, 0, 6]])
    r = process.run("scikit-fem", st, m, os.path.join(tmp, "m1"))
    said = [x for x in r.mfg["said"] if "Steel X" in x]
    bar = float(r.mfg["Tpeak"][np.unique(m.tets[m.tet_body == names["Bar"]])].max())
    check("M1", len(said) == 1 and f"{bar:.0f} °C" in said[0] and 20 < bar < r.mfg["Tmax"],
          f"bar reached {bar:.0f} degC, plate {r.mfg['Tmax']:.0f} degC; said: {said}")


def grades():
    """M2 library steels find their melting data by grade; other materials get none; a material's own data goes first."""
    from solverstudio.core import materials
    want = {"1.0038 (S235JRG2)": (1517.4, 1535.5), "1.0045 (S355JR)": (1476.9, 1526.9), "ASTM A36 Steel": (1480, 1520),
            "AISI 304": (1400, 1455), "1.4404 (X2CrNiMo17-12-2)": (1370, 1400), "AISI 1020 Steel, Cold Rolled": (1480, 1520)}
    got = {n: materials.melting({"name": n}) or {} for n in want}
    check("M2", all((g.get("solidus"), g.get("liquidus")) == want[n] and g["src"] for n, g in got.items()) and
          all((materials.latent_heat({"name": n}) or (0, ""))[0] > 2e5 for n in want), str(got)[:200])
    none = ["AISI 1045 Steel, cold drawn", "Gray Cast Iron", "AISI 3160", "S2355", "1.4301x", "My A365", ""]
    check("M2", not any(materials.melting({"name": n}) or materials.latent_heat({"name": n}) for n in none),
          f"no data for {none}")
    own = {"name": "ASTM A36 Steel", "t_solidus": 1420.0, "t_liquidus": 1460.0, "latent_heat": 2.5e5}
    check("M2", materials.melting(own)["solidus"] == 1420.0 and materials.latent_heat(own)[0] == 2.5e5, "own data first")
    check("M2", "proxy" in got["ASTM A36 Steel"]["src"], got["ASTM A36 Steel"]["src"])


def main():
    arrows()
    grades()
    lens_sign()
    if "--quick" not in sys.argv:
        tmp = tempfile.mkdtemp(prefix="rv1227_")
        try:
            for fn in (weld_bar, brick_heat, transient_film, piezo_interface):
                try:
                    fn(tmp)
                except Exception as e:  # noqa: BLE001 - one broken check must not hide the others
                    check(fn.__name__, False, f"{type(e).__name__}: {str(e)[-400:]}")
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
    print("ALL PASS" if not BAD else f"FAIL: {sorted(set(BAD))}")
    return 0 if not BAD else 1


if __name__ == "__main__":
    sys.exit(main())
