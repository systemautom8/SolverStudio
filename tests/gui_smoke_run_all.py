"""GUI smoke: Study > Run All Studies (the job queue) through the real main window.
Four structural tabs: a static cantilever and a frequency study (must run and be VERIFIED), a static study without
a fixture (must be listed as 'not run' with the reason, without a pop-up), and a study whose solve is made to
fail (must be listed as 'failed' with the error, without a pop-up, and must not stop the queue). Also: the Study
menu holds the action, a tab cannot be closed while the queue runs, a second Run All while running is refused, and
with no structural tab open the user is told so. A fifth study passes the queue's check but its run refuses to start
(its open panel removes the fixture): listed 'not run' with the reason, no pop-up, the queue finishes (review
2026-12-24: Run All waited for good)."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm, solvers  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_run_all")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    crashes = []
    sys.excepthook = lambda t, v, tb: crashes.append(f"{t.__name__}: {v}")
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}")

    acts = [a.text() for m in w.menuBar().actions() if m.menu() for a in m.menu().actions()]
    check("menu action", any("Run All Studies" in a for a in acts))
    w.run_all()
    check("nothing to run is said", w._queue is None and any("No study that Run All can run" in m[1] for m in msgs), str(msgs[-1:]))
    msgs.clear()

    steel = materials.get(materials.DEFAULT).to_dict()
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 60}, "scale_to_mm": 1.0}
    wss = []
    for name, typ in (("Q static", "static"), ("Q no fixture", "static"), ("Q frequency", "frequency"), ("Q broken", "static"),
                      ("Q refuses", "static")):
        st = sm.StructStudy(name=name, type=typ, material=steel, n_modes=3)
        ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, name.replace(" ", "_")))
        w._add(ws, name, "load")
        wss.append(ws)
    t0 = time.time()
    while any(x.tess is None for x in wss) and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    for ws in wss:
        f = ws.tess.find_face
        if ws.study.name != "Q no fixture":
            ws.study.fixtures.append(sm.Fixture("fixed", [f([0, 0, 0])]))
        if ws.study.type == "static":
            ws.study.loads.append(sm.Load("force", [f([0, 0, 60])], 100.0, [0, -1, 0]))
        ws._changed()

    class Drop(sw.Panel):                       # an open panel whose values take the fixture away
        def __init__(self, main):
            super().__init__("Test", "load", main)

        def apply(self):
            self.main.study.fixtures.clear()
    wss[4].show_panel(Drop(wss[4]))
    real_run = solvers.run

    def run_or_break(name, study, mesh, workdir, log=None):
        if study.name == "Q broken":
            raise RuntimeError("deliberate failure for the queue test")
        return real_run(name, study, mesh, workdir, log=log)
    solvers.run = run_or_break
    w.run_all(show_summary=True)
    check("queue started", w._queue is not None)
    n_tabs = w.tabs.count()
    w.close_tab(0)
    w.run_all()
    check("busy queue protects itself", w.tabs.count() == n_tabs and sum("in progress" in m[1] for m in msgs) == 2,
          str([m[1][:40] for m in msgs]))
    msgs.clear()
    t0 = time.time()
    while w._queue is not None and time.time() - t0 < 1500:
        app.processEvents()
        time.sleep(0.05)
    solvers.run = real_run
    rows = {r[0]: r for r in w.queue_rows}
    for r in w.queue_rows:
        print(f"    {r[0]:14s} {r[1]:32s} {r[2][:90]}  [{r[3]:.0f} s]")
    check("queue finished", w._queue is None and len(w.queue_rows) == 5 and [r[0] for r in w.queue_rows] ==
          ["Q static", "Q no fixture", "Q frequency", "Q broken", "Q refuses"])
    check("static verified", rows["Q static"][1] == "VERIFIED" and "solver(s)" in rows["Q static"][2] and rows["Q static"][3] > 0)
    check("frequency verified", rows["Q frequency"][1] == "VERIFIED")
    check("unready study listed, not run", rows["Q no fixture"][1] == "not run" and "fixture" in rows["Q no fixture"][2].lower(),
          rows["Q no fixture"][2][:80])
    check("failure listed, queue went on", rows["Q broken"][1] == "failed" and "deliberate failure" in rows["Q broken"][2])
    check("a run that refuses to start is listed, not waited for", rows["Q refuses"][1] == "not run"
          and "fixture" in rows["Q refuses"][2].lower() and not getattr(wss[4], "_quiet", False)
          and not wss[4].is_running(), rows["Q refuses"][2][:80])
    check("no pop-ups during the queue", not [m for m in msgs if m[0] != "information"], str(msgs)[:300])
    check("results are open in the finished studies", wss[0].results_panel is not None and wss[2].results_panel is not None
          and wss[3].results_panel is None and not getattr(wss[3], "_quiet", False))
    d = getattr(w, "_queue_dialog", None)
    check("summary dialog", d is not None and d.isVisible())
    if d is not None:
        d.close()
    # the queue can be used again, and a failed study shows its pop-up again when run by hand
    wss[3].run()
    t0 = time.time()
    while not any(m[0] == "warning" for m in msgs) and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
