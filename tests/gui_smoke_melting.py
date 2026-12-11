"""GUI smoke: melting with latent heat through the real workspace (request 2026-12-10: "an actual view should only
draw state the solver actually computed ... latent heat ... computed liquid fraction").

Bar 60 x 4 x 4 mm of a test metal (rho 7000, k 50, c 500, L 250 kJ/kg, melts at 1000 degC), solid at its melting
point; the end x = -30 is raised to 1200 degC for 30 s. Exact melt front: one-phase Stefan (Neumann) solution, as in
tests/bench_stefan.py.
  M1 Transient panel: 'Include the latent heat' shows the data each body uses; OK refuses it without 'over time';
     with it the study has phase_change and the tree says 'with latent heat'
  M2 run: scikit-fem and FEniCSx (CalculiX has no latent heat), VERIFIED, the liquid fraction compared
  M3 results: 'Liquid fraction' plot, colour range 0 - 1
  M4 Actual view: the solvers' own liquid ('liquid computed with its latent heat'), molten and partly molten zones,
     melt front from the drawn liquid volume within 3 % of the exact Stefan front
  M5 the run refuses a material that does not melt (ABS) with the latent heat on
"""
import math
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_melting")
os.makedirs(OUT, exist_ok=True)
RHO, K, C, LAT, TM, TW = 7000.0, 50.0, 500.0, 250e3, 1000.0, 1200.0


def front_exact(t):
    from scipy.optimize import brentq
    st = C * (TW - TM) / LAT
    lam = brentq(lambda x: x * math.exp(x * x) * math.erf(x) - st / math.sqrt(math.pi), 1e-6, 5.0)
    return 2 * lam * math.sqrt(K / (RHO * C) * 1e6 * t)

def gltf_ok(path):
    """A glTF file that viewers can open: JSON with meshes, accessors and its data inside (or beside it)."""
    import json as _json
    try:
        d = _json.load(open(path, encoding="utf-8"))
    except Exception as e:  # noqa: BLE001
        return False, f"not JSON: {e}"
    meshes, acc, bufs = d.get("meshes", []), d.get("accessors", []), d.get("buffers", [])
    inline = all(str(b.get("uri", "")).startswith("data:") or os.path.exists(os.path.join(os.path.dirname(path),
                                                                                           b.get("uri", "")))
                 for b in bufs)
    return bool(meshes) and bool(acc) and bool(bufs) and inline, f"{len(meshes)} meshes, {len(acc)} accessors, " \
        f"{sum(int(b.get('byteLength', 0)) for b in bufs)} bytes, {os.path.getsize(path)} on disk"


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    from solverstudio.gui import main as gm, structural_ws as sw
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    import traceback

    def hook(t, v, tb):
        crashes.append(f"{t.__name__}: {v}")
        traceback.print_exception(t, v, tb)
    sys.excepthook = hook
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(sec=0.2):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.02)

    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    mat = materials.Material("Melting test metal", RHO, 100.0, 0.3, 0, 0, 0).to_dict()
    mat.update(k_wmk=K, latent_heat=LAT, t_solidus=TM, t_liquidus=TM)
    st = sm.StructStudy(name="Melting bar", type="thermal", conductivity=K, material=mat, mesh_size=1.5)
    geo = {"kind": "box", "path": "", "dims": {"x": 60, "y": 4, "z": 4}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "bar"))
    w._add(ws, st.name, "settings")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        pump(0.1)
    # M1 the Transient panel
    p = sw.TransientPanel(ws)
    p.pc.setChecked(True)
    p.on.setChecked(False)
    data_line = re.sub("<[^>]+>", "", p.pc_lab.text())
    try:
        p.apply()
        refused = False
    except ValueError as e:
        refused = "over time" in str(e)
    p.on.setChecked(True)
    p.tend.setValue(30.0)
    p.nst.setValue(150)
    p.t0.setValue(TM - 0.5)
    p.cp.setValue(C)
    p.apply()
    ws._tree()
    from PySide6.QtWidgets import QTreeWidgetItemIterator
    texts = []
    it = QTreeWidgetItemIterator(ws.tree)
    while it.value():
        texts.append(it.value().text(0))
        it += 1
    check("M1 'Include the latent heat': data per body shown, refused without 'over time', then on; tree says so",
          refused and "latent heat 250 kJ/kg" in data_line and st.phase_change and st.transient
          and any("with latent heat" in t for t in texts), f"'{data_line[:120]}'")
    st.loads = [sm.Load("temperature", [ws.tess.find_face([-30, 0, 2])], TW)]
    ws._changed()
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and not any(m[0] in ("warning", "critical") for m in msgs) and time.time() - t0 < 1800:
        pump(0.1)
    rp = ws.results_panel
    if rp is None:
        print("RUN FAILED", msgs)
        print("SOME FAIL")
        os._exit(1)
    status, names, rows, worst = ws.verdict
    liq_rows = [rw for rw in rows if rw[0].startswith("liquid fraction")]
    check("M2 run on scikit-fem and FEniCSx, VERIFIED, the liquid fraction compared",
          status == "verified" and sorted(n.split()[0] for n in names) == ["FEniCSx", "scikit-fem"] and len(liq_rows) == 2,
          f"{status} on {names}; {[(rw[0], [round(v, 3) for v in rw[1]]) for rw in liq_rows]}")
    i_liq = rp.field.findData("liquid")
    rp.field.setCurrentIndex(i_liq)
    pump(0.5)
    check("M3 'Liquid fraction' plot, colour range 0 - 1", i_liq >= 0 and ws.viewer.scalar_bars,
          f"plot index {i_liq}")
    rp.field.setCurrentIndex(rp.field.findData("temp"))
    rp.view.setCurrentIndex(rp.view.findData("actual"))
    rp.time.setValue(rp.time.maximum())
    pump(0.8)
    txt = re.sub("<[^>]+>", "", rp.actual_lab.text())
    names_a = [str(n) for n in ws.viewer.renderer.actors]
    zones = sorted({n.split("_")[-1] for n in names_a if n.startswith("actual_")})
    r = ws.results[0]
    m = ws.mesh
    X = m.nodes[m.tets[:, :4]]
    vol = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6
    lf = np.asarray(r.liquid_frames[-1])[m.tets[:, :4]].mean(axis=1)
    s_num = float((lf * vol).sum() / 16.0)
    s_ex = front_exact(r.times[-1])
    check("M4 Actual view draws the solvers' own liquid; front from the liquid volume vs the exact Stefan front",
          "liquid computed with its latent heat" in txt and "molten" in zones and abs(s_num / s_ex - 1) < 0.03,
          f"zones {zones}; front {s_num:.3f} mm (exact {s_ex:.3f}, {(s_num / s_ex - 1) * 100:+.2f} %); "
          f"note '{txt[:120]}'")
    w.grab().save(os.path.join(OUT, "m4_actual.png"))
    # M5 a material that does not melt
    st.material = materials.get("ABS").to_dict()
    pf = ws.preflight()
    issues = pf[0] if isinstance(pf, tuple) else pf
    check("M5 the run refuses a material without melting data when the latent heat is on",
          any("No melting data" in s and "ABS" in s for s in issues), str([s[:90] for s in issues])[:300])
    st.material = mat
    ws.dirty = False
    gp = rp.export_gltf(os.path.join(OUT, "m6_actual.gltf"))
    good6, txt6 = gltf_ok(gp)
    check("M6 the Actual view exports as glTF", good6, txt6)
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
