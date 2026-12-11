"""GUI smoke: flow 'Fluid region: inside the part' (the negative of a part, request 2026-12-10).

  F1 New Study: the Fluid region row shows only for internal flow from a STEP/IGES/BREP file (hidden for external
     flow, built-in shapes and STL files); choosing 'Inside the part' stores fluid_inside in the study
  F2 loading a flanged tube (STEP made by tests/bench_flow_negative.py) gives one fluid body of pi 5^2 200 mm^3,
     the tree and the status line say 'Fluid inside the part', the 2 lids, and that 8 bolt holes were left out;
     the lid faces can be picked (find_face) as inlet and outlet
  F3 a solid block with 'Inside the part' gives a clear warning, no crash
"""
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QTreeWidgetItemIterator  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_flow_negative")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from flowstudio.gui import main as gm
    from flowstudio.gui.panels import NewStudyDialog
    from flowstudio import model
    import bench_flow_negative as bn
    gm.apply_light_theme(app)
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a))),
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

    def pump(cond, timeout=300):
        t0 = time.time()
        while not cond() and time.time() - t0 < timeout:
            app.processEvents()
            time.sleep(0.05)
        return cond()

    tube, _ = bn.make_step("tube")
    block, _ = bn.make_step("block")
    w = gm.MainWindow()
    w.resize(1500, 920)
    w.show()

    # F1 the dialog row
    d = NewStudyDialog(w)
    d.show()
    app.processEvents()
    vis = {}
    for b in d.types.buttons():
        if b.property("key") == "internal":
            b.setChecked(True)
    d.shape.setCurrentIndex(d.shape.findData("file"))
    d.path.setText(tube)
    app.processEvents()
    vis["internal STEP"] = d.region.isVisible()
    d.path.setText(tube[:-5] + ".stl")
    app.processEvents()
    vis["internal STL"] = d.region.isVisible()
    d.path.setText(tube)
    for b in d.types.buttons():
        if b.property("key") == "external":
            b.setChecked(True)
    app.processEvents()
    vis["external STEP"] = d.region.isVisible()
    for b in d.types.buttons():
        if b.property("key") == "internal":
            b.setChecked(True)
    d.shape.setCurrentIndex(d.shape.findData("cylinder"))
    app.processEvents()
    vis["internal cylinder"] = d.region.isVisible()
    d.shape.setCurrentIndex(d.shape.findData("file"))
    d.region.setCurrentIndex(d.region.findData(True))
    d._ok()
    st = d.study
    check("F1 the Fluid region row shows only for internal flow from a CAD (not STL) file; the choice is stored",
          vis == {"internal STEP": True, "internal STL": False, "external STEP": False, "internal cylinder": False}
          and st is not None and st.geometry.fluid_inside is True, str(vis))

    # F2 load it
    w.study, w.project_path, w.dirty = st, os.path.join(OUT, "tube.flow"), False
    w.load_geometry()
    pump(lambda: w.tess is not None, 300)
    t = w.tess
    fi = getattr(t, "fluid_info", {}) if t is not None else {}
    texts = []
    it = QTreeWidgetItemIterator(w.tree)
    while it.value():
        texts.append(it.value().text(0))
        it += 1
    line = [x for x in texts if x.startswith("Fluid inside the part")]
    status = w.statusBar().currentMessage()
    exact = math.pi * 25 * 200
    f_in = t.find_face([0, 0, 0]) if t is not None else -1
    f_out = t.find_face([0, 0, 200]) if t is not None else -1
    # the picking tessellation is coarse (a 12-sided lid: -4.5 %); the exact lid areas are checked in the bench
    lids_ok = t is not None and all(abs(t.face_area([f]) / (math.pi * 25) - 1) < 0.06 for f in (f_in, f_out))
    ghost = w.viewer.renderer.actors.get("ghost")
    gb = ghost.GetBounds() if ghost is not None else None
    ghost_ok = gb is not None and abs(gb[1] - 16) < 0.5 and abs(gb[5] - 200) < 0.5 and not ghost.GetPickable()
    check("F2b the part is drawn see-through around the fluid (flanges r 16 included), not pickable", ghost_ok,
          f"ghost bounds {None if gb is None else [round(x, 2) for x in gb]}")
    check("F2 the fluid inside the flanged tube is loaded; tree and status say so; the lids are pickable faces",
          t is not None and len(t.bodies) == 1 and abs(fi.get("volume_mm3", 0) / exact - 1) < 1e-6 and line
          and "2 openings closed with lids" in line[0] and "Fluid inside the part" in status and "8 smaller" in status
          and lids_ok and f_in != f_out,
          f"tree '{line[0] if line else None}'; status '{status[:160]}'; lid faces {f_in}, {f_out} "
          f"(areas {t.face_area([f_in]):.2f}, {t.face_area([f_out]):.2f} mm2)" if t is not None else str(msgs))
    w.grab().save(os.path.join(OUT, "f2_tube_fluid.png"))

    # F3 a solid block
    msgs.clear()
    st2 = model.Study(name="block", type="internal")
    st2.geometry = model.Geometry(kind="file", path=block, fluid_inside=True)
    w.study, w.project_path, w.dirty = st2, os.path.join(OUT, "block.flow"), False
    w.load_geometry()
    pump(lambda: msgs, 300)
    check("F3 a solid block with 'Inside the part': a clear warning, no traceback", msgs and msgs[0][0] == "warning"
          and "encloses no space" in msgs[0][1] and "Traceback" not in msgs[0][1] and 'File "' not in msgs[0][1],
          str(msgs)[:300])
    w.dirty = False
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    main()
