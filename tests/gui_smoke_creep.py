"""GUI smoke: creep through the real workspace (request 2026-12-10, item 25 "ageing: creep ... with sourced rates").

A 10 x 10 x 50 mm bar on symmetry rollers under 200 MPa for 5 h, NAFEMS R0027 constants (A 3.125e-14 per hour, n 5,
E 200 GPa): exact stretch 50 (0.001 + 0.01 t) = 2.55 mm, creep strain 0.05.
  C1 Creep panel: 'Use the material's published creep law' fills 316 stainless at 550 degC (A 1.6e-34, n 11.8, its
     source) and warns outside the fitted temperature; entered constants are kept with 'entered by the user'
  C2 run: scikit-fem and CalculiX, VERIFIED; stretch and creep strain within 2 % of the closed form
  C3 results: 'Displacement over time' with an hour slider; creep strain field
  C4 Actual view: the part at true scale with its shape before loading as an outline; caption names the solver, the
     law and what is not modelled
"""
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_creep")
os.makedirs(OUT, exist_ok=True)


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
    # C1 the panel's library button, on a 316 study
    st316 = sm.StructStudy(name="Creep 316", type="creep", material=materials.get("AISI 316 Stainless, annealed").to_dict())
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 50}, "scale_to_mm": 1.0}
    ws1 = sw.StructuralWorkspace(st316, geo, os.path.join(OUT, "c316"))
    w._add(ws1, st316.name, "settings")
    pump(0.5)
    p = sw.CreepPanel(ws1)
    p.temp.setValue(550.0)
    p._library()
    filled = abs(float(p.A.text()) - 1.6e-34) < 1e-40 and abs(p.n.value() - 11.8) < 1e-9
    src_ok = "Mehmanparast" in p.src.text() and "Outside" not in p.src.text()
    p.temp.setValue(600.0)
    p._library()
    warns = "Outside the range" in p.src.text()
    p.apply()
    check("C1 Creep panel: the published 316 law at 550 C with its source; a warning at 600 C",
          filled and src_ok and warns and st316.creep_A == 1.6e-34 and "Mehmanparast" in st316.creep_src,
          f"A {p.A.text()}, n {p.n.value():g}; '{re.sub('<[^>]+>', ' ', p.src.text())[:150]}'")
    ws1.dirty = False
    # C2 the NAFEMS bar run through the workspace
    mat = materials.Material("NAFEMS creep steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    st = sm.StructStudy(name="Creep bar", type="creep", material=mat, mesh_size=3.0)
    st.creep_A, st.creep_n, st.creep_m, st.creep_hours, st.creep_T = 3.125e-14, 5.0, 0.0, 5.0, 550.0
    st.creep_src = "NAFEMS R0027 test constants"
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "bar"))
    w._add(ws, st.name, "settings")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        pump(0.1)
    T = ws.tess
    lo, hi = T.nodes.min(0), T.nodes.max(0)
    faces = {}
    for f in T.faces:
        c = T.nodes[T.face_tris([f])].reshape(-1, 3)
        for ax in range(3):
            if np.all(np.abs(c[:, ax] - lo[ax]) < 1e-6):
                faces[("lo", ax)] = f
        if np.all(np.abs(c[:, 2] - hi[2]) < 1e-6):
            faces["top"] = f
    ztop = float(hi[2])
    st.fixtures = [sm.Fixture("roller", [faces[("lo", ax)]]) for ax in range(3)]
    st.loads = [sm.Load("force", [faces["top"]], 200.0 * 100.0, [0, 0, 1])]
    ws._changed()
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and not any(m[0] in ("warning", "critical") for m in msgs) and time.time() - t0 < 2400:
        pump(0.2)
    rp = ws.results_panel
    if rp is None:
        print("RUN FAILED", msgs)
        print("SOME FAIL")
        os._exit(1)
    status, names, rows, _worst = ws.verdict
    m = ws.mesh
    top = np.nonzero(np.abs(m.nodes[:, 2] - ztop) < 1e-6)[0]
    stretch = [float(np.mean(r.disp[top, 2])) for r in ws.results]
    ce = [float(np.max(r.ceeq)) for r in ws.results]
    check("C2 run: scikit-fem and CalculiX, VERIFIED; stretch and creep strain within 2 % of the closed form",
          status == "verified" and sorted(n.split()[0] for n in names) == ["CalculiX", "scikit-fem"]
          and all(abs(s / 2.55 - 1) < 0.02 for s in stretch) and all(abs(c / 0.05 - 1) < 0.02 for c in ce),
          f"{status} on {names}; stretch {[round(s, 4) for s in stretch]} (2.55); creep strain {[round(c, 4) for c in ce]}")
    # C3 results
    rp.field.setCurrentIndex(rp.field.findData("creep_u"))
    rp.time.setValue(rp.time.maximum() // 2)
    pump(0.4)
    lab_mid = rp.time_lab.text()
    rp.field.setCurrentIndex(rp.field.findData("creep_e"))
    pump(0.4)
    check("C3 displacement over time with an hour slider; creep strain field", " h of " in lab_mid
          and rp.field.findData("creep_e") >= 0 and ws.viewer.scalar_bars, f"'{lab_mid}'")
    # C4 actual view
    rp.view.setCurrentIndex(rp.view.findData("actual"))
    rp.time.setValue(rp.time.maximum())
    pump(0.6)
    acts = [str(n) for n in ws.viewer.renderer.actors]
    cap = re.sub("<[^>]+>", "", rp.actual_lab.text())
    check("C4 Actual view: true scale with the outline before loading; caption names the solver and the law",
          "part" in acts and "before" in acts and "Computed by" in cap and "Not modelled" in cap and "NAFEMS" in cap,
          f"'{cap[:160]}'")
    w.grab().save(os.path.join(OUT, "c4_actual.png"))
    ws.dirty = False
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
