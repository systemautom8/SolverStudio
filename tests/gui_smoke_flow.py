"""GUI smoke test: drives the real FlowStudio window through complete studies.

Pipe example (load, mouse-pick a face through VTK, run, results: cut / surface / trajectories, probe,
convergence, report) and the blood (Carreau) example. Screenshots go to tests/_out/gui.
Exit code 0 = every step worked.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QDialog  # noqa: E402

from flowstudio.gui import main as gm  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_flow")
os.makedirs(OUT, exist_ok=True)


def wait(app, cond, timeout=1800):
    t0 = time.time()
    while not cond():
        app.processEvents()
        time.sleep(0.05)
        if time.time() - t0 > timeout:
            raise TimeoutError("timed out")


def shot(w, name):
    QApplication.processEvents()
    w.viewer.render()
    w.grab().save(os.path.join(OUT, f"{name}.png"))
    print("shot", name, flush=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    gm.apply_light_theme(app)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, a[2] if len(a) > 2 else a)),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    gm.os.startfile = lambda p: print("would open", p)
    w = gm.MainWindow()
    w.resize(1500, 920)
    w.show()
    shot(w, "00_empty")

    for ex in ("pipe", "blood"):
        if w.is_running():
            # the SU2 check that follows the first example's run is still going: since close-out C3 a study is not
            # replaced under a run (a message says so) - stop it as a user would (Study > Stop This Study's Run)
            w.stop_run()
            wait(app, lambda: not w.is_running(), 120)
            print("the check of the previous example was stopped:", w.run_status)
        w.dirty = False
        w.load_example(ex)
        wait(app, lambda: w.tess is not None and len(w.study.boundaries) == 2, 300)
        shot(w, f"01_{ex}_setup")
        if ex == "pipe":
            # real mouse path: open a boundary panel, click the outlet face through VTK
            w.edit_boundary(None, "outlet_pressure")
            f = w.tess.find_face([0, 0, 150])
            c = w.tess.face_centroid(f)
            ren = w.viewer.renderer
            ren.SetWorldPoint(c[0], c[1], c[2], 1.0)
            ren.WorldToDisplay()
            x, y, _ = ren.GetDisplayPoint()
            iren = w.viewer.iren.interactor
            for ev in ("LeftButtonPressEvent", "LeftButtonReleaseEvent"):
                iren.SetEventInformation(int(x), int(y), 0, 0)
                iren.InvokeEvent(ev)
            QApplication.processEvents()
            picked = list(w.panel.faces.faces)
            print("mouse-picked faces:", picked, "expected", f)
            shot(w, "02_pipe_bc_panel")
            w.close_panel()
            if picked != [f]:
                print("PICK FAILED")
                return 1
            w.edit_mesh()
            shot(w, "03_pipe_mesh_panel")
            w.close_panel()
        w.run_study()
        wait(app, lambda: w.results_panel is not None or (w._job is None and any(m[0] == "warning" for m in msgs)
                                                           and w.res is None), 2400)
        if w.results_panel is None:
            print("RUN FAILED", msgs)
            return 1
        rp = w.results_panel
        shot(w, f"10_{ex}_cut_velocity")
        for mode, field in (("surface", "p"), ("traj", "U"), ("cut", "p")):
            for b in rp.mode.buttons():
                if b.property("key") == mode:
                    b.setChecked(True)
            rp.field.setCurrentIndex(rp.field.findData(field))
            rp.redraw()
            shot(w, f"11_{ex}_{mode}_{field}")
        rp.probe_btn.setChecked(True)
        rp._probe(w.res.mesh.center)
        print("probe:", rp.probe_lab.text().replace("<br>", " | "))
        goals = [(rp.table.item(r, 0).text(), rp.table.item(r, 1).text(), rp.table.item(r, 2).text())
                 for r in range(rp.table.rowCount())]
        print(ex, "goals:", goals)
        from flowstudio.gui.results_ui import ConvergenceDialog
        d = ConvergenceDialog(rp, w.res)
        d.show()
        QApplication.processEvents()
        d.grab().save(os.path.join(OUT, f"12_{ex}_convergence.png"))
        d.close()
        w.make_report()
        w.close_results()
    print("messages:", msgs)
    w.dirty = False
    w.close()
    print("GUI SMOKE OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
