"""GUI test: a flow run that its iteration limit ends before the results have settled says so, where the numbers are.

Real window, real OpenFOAM runs of the pipe example (coarse mesh). U1: a limit of 30 iterations -> the results panel shows
the red NOT SETTLED banner and the report carries it. U2: opened again from the study's folder the warning is still there.
U3: with the normal limit the run settles -> banner and note gone, report without it. Exit code 0 = all pass.
"""
import glob
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from flowstudio import results  # noqa: E402
from flowstudio.gui import main as gm  # noqa: E402
from gui_smoke_flow import wait  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_unsettled")
ok = True


def check(tag, good, text):
    global ok
    ok &= bool(good)
    print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)


def main():
    os.makedirs(OUT, exist_ok=True)
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    gm.apply_light_theme(app)
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: (print("message:", a[2:3]), QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    reports = []
    gm.os.startfile = reports.append
    w = gm.MainWindow()
    w.resize(1500, 920)
    w.show()
    w.load_example("pipe")
    wait(app, lambda: w.tess is not None and len(w.study.boundaries) == 2, 300)
    w.study.mesh.level = min(2, w.study.mesh.level)
    normal = w.study.solve.max_iterations

    def run(limit):
        if w.is_running():
            w.stop_run()                                  # the SU2 check of the run before
            wait(app, lambda: not w.is_running(), 120)
        w.close_results()
        w.study.solve.max_iterations = limit
        w.run_study()
        wait(app, lambda: w.results_panel is not None or w.run_status == "failed", 1800)
        lab = w.results_panel.settle_lab
        for _ in range(10):
            app.processEvents()
        w.grab().save(os.path.join(OUT, f"limit_{limit}.png"))
        w.make_report()
        return lab.isVisible(), lab.text(), open(reports[-1], encoding="utf-8").read()
    vis, txt, rep = run(30)
    check("U1", vis and "NOT SETTLED" in txt and "NOT SETTLED" in rep, f"limit 30: banner shown {vis}: {txt[:130]}...")
    again = results.Results(w.workdir(), w.study).unsettled
    check("U2", again == txt and again, "the warning is read back with the saved results")
    vis, txt, rep = run(max(normal, 1000))
    its = w.res.iterations
    check("U3", not vis and not txt and "NOT SETTLED" not in rep
          and not glob.glob(os.path.join(w.workdir(), "unsettled.txt")), f"limit {max(normal, 1000)}: settled after {its} "
          "iterations, no banner, no note")
    if w.is_running():
        w.stop_run()
        wait(app, lambda: not w.is_running(), 120)
    w.dirty = False
    w.close()
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
