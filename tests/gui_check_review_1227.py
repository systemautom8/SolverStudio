"""Window checks of the faults the ledger check of 2026-12-25 found, repaired 2026-12-27 (no solver runs).

W1 3-D magnetostatics, Materials: a linear body (mu_r 1000) stepped to B-H curve and on to magnet keeps the magnet's own
   recoil permeability (1.05); back to linear it has its 1000 again.
W2 Design Study left open while its load is deleted: opened again, and also when Run is pressed without that, it no longer
   offers the deleted load, and the run is held until a parameter is chosen again.
W3 A study whose CAD file cannot be read: Replace CAD File takes a good file.
W4 File > Exit with a running, never saved Flow study (a stand-in that saves only when it knows it is being closed): "No" to
   stopping keeps it running and asks nothing more; "Yes" lets it be saved, stops it and closes the window."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ.setdefault("SOLVERSTUDIO_SETTINGS", "SolverStudioTest")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_review_1227")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from solverstudio.core import materials
    from solverstudio.gui import main as gm, mag3d_ws as mws, structural_ws as sw
    from solverstudio.modules.structural import model as sm
    msgs, crashes, ok = [], [], True
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: (msgs.append(str(a[2])), QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    sys.excepthook = lambda t, v, tb: (crashes.append(f"{t.__name__}: {v}"), sys.__excepthook__(t, v, tb))

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def wait(cond, sec=120):
        t0 = time.time()
        while not cond() and time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.02)
        return cond()

    w = gm.MainWindow()
    w.show()
    box = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 50}, "scale_to_mm": 1.0}
    # ---- W1
    m3 = mws.Mag3dWorkspace(sm.StructStudy(name="M", type="mag3d"), dict(box), os.path.join(OUT, "m"))
    m3._quiet = True
    w._add(m3, "M", "magnet")
    wait(lambda: m3.tess is not None)
    p = mws.M3MaterialsPanel(m3)
    p._select(0)
    cb, tag = p.table.cellWidget(0, 1), p.tags[0]

    def kind(k):
        cb.setCurrentIndex(cb.findData(k))
        app.processEvents()
        p._store(0)
        return p.data[tag].get("mu_r")
    kind("linear")
    p.mu.setValue(1000.0)
    kind("nonlinear")
    mag = kind("magnet")
    kind("nonlinear")
    lin = kind("linear")
    check("W1 a kind keeps its own permeability", mag == 1.05 and lin == 1000.0, f"magnet {mag} (1.05), linear again {lin} (1000)")
    # ---- W2
    mat = materials.Material("Steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    st = sm.StructStudy(name="Two forces", type="static", material=mat, mesh_size=5.0)
    ws = sw.StructuralWorkspace(st, dict(box), os.path.join(OUT, "s"))
    w._add(ws, st.name, "load")
    wait(lambda: ws.tess is not None)
    fc = list(ws.tess.faces)

    def two():
        st.fixtures = [sm.Fixture("fixed", [fc[0]])]
        st.loads = [sm.Load("force", [fc[1]], 100.0, [1, 0, 0], "Force A"), sm.Load("force", [fc[1]], 7.0, [1, 0, 0], "Force B")]
        ws._changed()
    two()
    d = ws.design_study()
    d.param.setCurrentIndex(d.param.findData("load:0"))
    del st.loads[0]
    ws._changed()
    d = ws.design_study()
    texts = [d.param.itemText(i) for i in range(d.param.count())]
    check("W2 opened again: the deleted load is gone", not any("Force A" in t for t in texts) and "Force B" in texts[0]
          and d.lo.value() == 3.5, f"{texts[:2]}, from {d.lo.value():g}")
    d.close()
    app.processEvents()
    wait(lambda: False, 0.3)
    two()
    d = ws.design_study()
    d.param.setCurrentIndex(d.param.findData("load:0"))
    del st.loads[0]
    ws._changed()
    started = []
    from solverstudio.gui import sweep_gui

    class NoRun(sweep_gui.RunGuard):                 # (what would start is noted, no solver runs)
        running = False

        def start(self, work):
            started.append(d._ran["label"])
    sweep_gui.RunGuard = NoRun
    n0 = len(msgs)
    d.run()
    check("W2 Run with a deleted load chosen is held", not started and any("no longer" in m for m in msgs[n0:]),
          f"started {started}, said {msgs[n0:]}")
    # ---- W3
    bad = os.path.join(OUT, "bad.step")
    with open(bad, "w") as fh:
        fh.write("this is not a STEP file\n")
    good = os.path.join(OUT, "good.step")
    import gmsh
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.occ.addBox(0, 0, 0, 20, 10, 5)
    gmsh.model.occ.synchronize()
    gmsh.write(good)
    gmsh.finalize()
    s3 = sm.StructStudy(name="Unreadable", type="static", material=mat, mesh_size=5.0)
    w3 = sw.StructuralWorkspace(s3, {"kind": "file", "path": bad, "scale_to_mm": 1.0}, os.path.join(OUT, "u"))
    w._add(w3, s3.name, "load")
    failed = wait(lambda: bool(getattr(w3, "geo_error", None)))
    n0 = len(msgs)
    w3.replace_cad(good)
    loaded = wait(lambda: w3.tess is not None, 60)
    check("W3 Replace CAD File after a failed load", failed and loaded and w3.geometry["path"] == good,
          f"failed first {failed}, loaded {loaded}, said {[m[:80] for m in msgs[n0:]]}")
    # ---- W4
    from PySide6.QtWidgets import QWidget

    class Flow(QWidget):
        project_path, on, _closing, asked = None, True, False, 0

        def is_running(self):
            return self.on

        def _maybe_save(self):
            self.asked += 1
            if self.on and not self._closing:
                return False                            # as FlowStudio's Save As during a run
            self.project_path = "new.flow"
            return True

        def stop_run(self, reason=""):
            self.on = False
    while w.tabs.count():
        w.tabs.removeTab(0)
    fl = Flow()
    w.tabs.addTab(fl, "Flow 1")
    w._user_exit = True
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.No)
    no = w.close()
    check("W4 'No' to stopping: still running, not asked to save", not no and fl.on and fl.asked == 0,
          f"closed {no}, running {fl.on}, save asked {fl.asked}")
    fl.asked = 0
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)
    yes = w.close()
    check("W4 'Yes': saved, stopped, closed", yes and fl.project_path == "new.flow" and not fl.on and fl.asked == 1,
          f"closed {yes}, path {fl.project_path}, running {fl.on}")
    check("no crashes", not crashes, "; ".join(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
