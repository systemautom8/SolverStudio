"""GUI smoke: SOLIDWORKS-style mesh controls (request 2026-12-09: "add back in the slider to allow for fine and coarse
adjustment to the mesh", mesh type drop-down like SOLIDWORKS). SOLIDWORKS (docs/research_ui_conventions.md 5.1):
Mesh Density slider Coarse = 2 x, Fine = 1/2 x the default size, Reset; mesher Standard / Curvature-based / Blended
curvature-based (default); max / min element size, min number of elements in a circle.
  M1 structural Mesh panel: defaults - slider in the middle, the Automatic size, Blended, min 0.4 x max, 12 per circle
  M2 the slider: Coarse end = 2 x, Fine end = 1/2 x the default (the minimum scales with it); Reset; typing a size
     moves the slider and the minimum follows until it is set by hand
  M3 Standard hides the minimum and the circle count; OK stores the mesher; an untouched panel stays Automatic
  M4 the mesher types change the mesh as described: a small sphere beside a plate gets the most elements with
     Curvature-based, fewer with Blended (clamped at the minimum size), the fewest with Standard (no curvature rule);
     the Fine end gives more elements than the Coarse end
  M5 Drop / Impact Mesh panel: the same controls; Create Mesh with each mesher type meshes the part
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QDialog  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "_out", "gui_mesh_controls")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    import traceback

    def hook(t, v, tb):
        crashes.append(f"{t.__name__}: {v}")
        traceback.print_exception(t, v, tb)
    sys.excepthook = hook
    from solverstudio.gui import structural_ws as sw
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials, mesher
    from impactstudio.gui.panels import MeshControls
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(sec):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.02)

    steel = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    geo = {"kind": "parts", "dims": {"parts": [{"kind": "box", "p0": [-25, -25, 0], "size": [50, 50, 10]},
                                              {"kind": "sphere", "c": [0, 0, 16], "r": 3.0}]}}
    st = sm.StructStudy(name="Mesh", type="static", material=dict(steel))
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "plate"))
    ws.resize(1300, 850)
    ws.show()
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 120:
        pump(0.2)
    auto = ws.auto_mesh_size()
    ws.show_panel(sw.MeshPanel(ws))
    pump(0.3)
    p = ws.panel
    mc = p.mc
    check("M1 structural defaults: slider in the middle, Automatic size, Blended, min 0.4 x, 12 per circle",
          mc.slider.value() == 50 and abs(mc.size.value() - auto) < 1e-3 and mc.kind.currentData() == "blended"
          and abs(mc.min.value() - 0.4 * auto) < 1e-3 and mc.circle.value() == 12,
          f"auto {auto:.4g} mm, size {mc.size.value():.4g}, min {mc.min.value():.4g}, {mc.kind.currentText()}")
    ws.grab().save(os.path.join(OUT, "m1_panel.png"))
    mc.slider.setValue(0)
    coarse = (mc.size.value(), mc.min.value())
    mc.slider.setValue(100)
    fine = (mc.size.value(), mc.min.value())
    mc.reset.click()
    back = mc.size.value()
    mc.size.setValue(auto * 1.5)
    typed = (mc.slider.value(), mc.min.value())
    mc.min.setValue(0.5)
    mc.size.setValue(auto * 1.2)
    kept_min = mc.min.value()
    check("M2 slider: Coarse = 2 x, Fine = 1/2 x (min scales), Reset, typed size moves the slider, min follows "
          "until set by hand",
          abs(coarse[0] - 2 * auto) < 1e-3 and abs(coarse[1] - 0.8 * auto) < 1e-3 and abs(fine[0] - 0.5 * auto) < 1e-3
          and abs(fine[1] - 0.2 * auto) < 1e-3 and abs(back - auto) < 1e-3 and typed[0] < 50
          and abs(typed[1] - 0.6 * auto) < 1e-3 and abs(kept_min - 0.5) < 1e-9,
          f"coarse {coarse[0]:.4g}/{coarse[1]:.4g}, fine {fine[0]:.4g}/{fine[1]:.4g}, reset {back:.4g}, typed -> slider "
          f"{typed[0]}, min {typed[1]:.4g}; min set by hand stays {kept_min:.4g}")
    mc.kind.setCurrentIndex(mc.kind.findData("standard"))
    pump(0.1)
    hidden = not mc.min.isVisible() and not mc.circle.isVisible() and mc.size_lab.text() == "Global element size"
    p._ok()
    pump(0.3)
    stored = (st.mesher, st.mesh_size)
    ws.show_panel(sw.MeshPanel(ws))
    pump(0.2)
    ws.panel.mc.kind.setCurrentIndex(ws.panel.mc.kind.findData("blended"))
    ws.panel.mc.reset.click()
    ws.panel.mc.min.setValue(0.4 * auto)
    ws.panel._ok()
    pump(0.2)
    check("M3 Standard hides min and circle; OK stores it; an untouched (default) panel stays Automatic",
          hidden and stored[0] == "standard" and abs(stored[1] - 1.2 * auto) < 1e-3 and st.mesher == "blended"
          and st.mesh_size == 0.0 and st.mesh_min == 0.0, f"stored {stored}, then {st.mesher} size {st.mesh_size}")
    # ---- M4 the mesh itself (one global size 5 mm, minimum 2 mm, 12 per circle; sphere r 3)
    counts = {}
    for kind in ("curvature", "blended", "standard"):
        mr, curv = MeshControls.gmsh_args(kind, 5.0, 2.0, 12, 0.4)
        m = mesher.run_mesher(geo, "mesh", 5.0, mr, os.path.join(OUT, "m4_" + kind), curvature=curv)
        sph = m.bodies[int(np.argmin([np.ptp(m.nodes[np.unique(m.tets[m.tet_body == b])], axis=0).max()
                                      for b in m.bodies]))]
        counts[kind] = int((m.tet_body == sph).sum())
    coarse_m = mesher.run_mesher(geo, "mesh", 10.0, 0.4, os.path.join(OUT, "m4_coarse"), curvature=12)
    fine_m = mesher.run_mesher(geo, "mesh", 2.5, 0.4, os.path.join(OUT, "m4_fine"), curvature=12)
    check("M4 the mesher types work as described (sphere elements: curvature > blended > standard; Fine > Coarse)",
          counts["curvature"] > counts["blended"] > counts["standard"] and len(fine_m.tets) > len(coarse_m.tets),
          f"sphere elements {counts}; whole part coarse {len(coarse_m.tets)} / fine {len(fine_m.tets)}")
    ws.close()
    # ---- M5 the Impact window
    from impactstudio.gui import main as im, panels as ip
    w = im.MainWindow()
    w.resize(1300, 850)
    w.show()

    def accept_box(self):
        self.src.setCurrentIndex(self.src.findData("box"))
        return QDialog.Accepted
    ip.NewStudyDialog.exec = accept_box
    w.new_study()
    t0 = time.time()
    while w.tess is None and time.time() - t0 < 120:
        pump(0.2)
    made = {}
    for kind in ("standard", "curvature", "blended"):
        w.edit_mesh()
        pump(0.3)
        pan = w.panel
        pan.mc.kind.setCurrentIndex(pan.mc.kind.findData(kind))
        pan.mc.slider.setValue(30)
        pan._ok()
        t0 = time.time()
        while (w.mesh is None or getattr(w, "_mesh_kind", None) == kind) and time.time() - t0 < 300:
            pump(0.3)
            if w.mesh is not None and w.study.mesh.mesher == kind:
                break
        import json
        job = json.load(open(os.path.join(w.workdir(), "mesh_job.json"), encoding="utf-8"))
        made[kind] = (w.study.mesh.mesher, len(w.mesh.tets) if w.mesh is not None else 0, job.get("curvature"))
        w.mesh = None
    # a box has no curved faces, so the three meshes are alike; what reaches the mesher is checked instead
    check("M5 Drop / Impact Mesh panel: the same controls; Create Mesh with each mesher type (Standard: no curvature "
          "rule, the others 12 per circle)",
          all(made[k][0] == k and made[k][1] > 0 for k in made) and made["standard"][2] == 0
          and made["curvature"][2] == 12 and made["blended"][2] == 12, str(made))
    w.dirty = False
    check("no warnings", not [m_ for m_ in msgs if m_[0] in ("warning", "critical")], str(msgs)[:300])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
