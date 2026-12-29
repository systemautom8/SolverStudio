"""GUI: the three examples of the impact window (Examples menu), loaded, meshed, solved and cross-checked through the
window exactly as they are shipped, each against the number that the window itself gives for it (added 2026-12-25;
until then only the drop example was solved by a test, shortened and turned flat, and no example said what its right
answer is).

  drop   a 60 x 40 x 15 mm aluminium block from 1.5 m on its edge: every point starts at sqrt(2 g h) = 5.424 m/s (free
         fall from rest: https://en.wikipedia.org/wiki/Equations_for_a_falling_body)
  ball   a steel ball, 20 mm, at 25 m/s on a clamped 3 mm aluminium plate: kinetic energy at the start m v^2 / 2, m from
         the CAD volume: 10.27 J
  crush  an aluminium cylinder, 20 x 30 mm, pressed at 2 m/s for 3 ms: its top ends 6 mm lower
Asked of each: the stated number within 0.5 % (a coarse ball has slightly less volume than the true one: 2 %), said in
the status line; no complaint from the run's own checks; the cross-check's answer VERIFIED - or, where the example
breaks pieces off with debris on (as shipped), "not cross-checked" with the first failure compared. Pictures:
tests/_out/gui_impact_examples (its own user folder: nothing is written to the owner's Documents).
Usage: gui_smoke_impact_examples.py [drop] [ball] [crush]     (no argument: all; about 10 to 30 minutes)
"""
import os
import re
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "_out", "gui_impact_examples")
os.makedirs(os.path.join(OUT, "home"), exist_ok=True)
os.environ["USERPROFILE"] = os.path.join(OUT, "home")           # (the examples are kept in the user's Documents folder)
os.environ.setdefault("SOLVERSTUDIO_SETTINGS", "SolverStudioTest")
os.environ.setdefault("QT_QPA_FONTDIR", os.path.join(os.environ.get("WINDIR", "C:/Windows"), "Fonts"))   # (else boxes)
sys.path.insert(0, os.path.dirname(HERE))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402


def main(args):
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    asked = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: (asked.append(str(a[2] if len(a) > 2 else a)),
                                                               QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: (asked.append(str(a[2])), QMessageBox.Yes)[1])
    from impactstudio.gui import main as im
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def wait(cond, limit):
        t0 = time.time()
        while not cond() and time.time() - t0 < limit:
            app.processEvents()
            time.sleep(0.05)
        return bool(cond())
    w = im.MainWindow()
    w.resize(1500, 1000)
    w.show()
    for kind in [a for a in args if a in ("drop", "ball", "crush")] or ["drop", "ball", "crush"]:
        w.dirty = False
        w.load_example(kind)
        if not wait(lambda: "loaded - press Run" in w.statusBar().currentMessage() and w.study.bodies, 300):
            check(kind, False, "not loaded: " + w.statusBar().currentMessage())
            continue
        said = w.statusBar().currentMessage()
        done, t0 = [], time.time()
        w._queue_cb = lambda *a: done.append(a)
        w.run_study()
        while not wait(lambda: done, 600) and time.time() - t0 < 12000:      # (GitHub's machines have 4 processors)
            d = w._run_dlg
            print(f"  {kind}: {time.time() - t0:.0f} s, {100 * d.f:.1f} %: {d.msg.text()} | {d.eta.text()}", flush=True)
        if not done:                                # stopped, so that the next example can still be loaded
            w.stop_run("the test's time is over")
            wait(lambda: done, 120)
            done = []
        w._queue_cb = None
        wait(lambda: False, 0.5)
        fr, th = w.frames, w.th
        if not done or fr is None or th is None:
            check(kind, False, f"no result: {done} {asked[-2:]}")
            continue
        first = np.linalg.norm(np.asarray(fr.mesh(0).point_data["Velocity"], float), axis=1)
        way = np.asarray(fr.mesh(len(fr) - 1).point_data["Displacement"], float)[:, 2]
        got, want, lim = {"drop": (first.mean(), (2 * 9.80665 * 1.5) ** 0.5, 0.005),
                          "ball": (th.col("KINETIC ENERGY")[0], 0.5 * 7850 * 4 / 3 * np.pi * 1e-6 * 25.0 ** 2, 0.02),
                          "crush": (float(way.min()), -6.0, 0.005)}[kind]
        spread = np.ptp(first) if kind == "drop" else 0.0
        print(f"  {kind}: {w.mesh.summary()}; {len(fr)} frames, broken {fr.broken(len(fr) - 1)}, "
              f"{time.time() - t0:.0f} s; {asked}", flush=True)
        check(f"{kind}: the number to check the result against", abs(got / want - 1) <= lim and spread < 0.005 * want,
              f"{got:.4f}, exact {want:.4f}")
        check(f"{kind}: the window says it", f"{abs(want):.3g}" in said, said)
        cross, rp = w.cross, w.results_panel
        rows = [f"{r[0]} {r[1]:.4g} / {r[2]:.4g}" + (f" ({r[3] * 100:.1f} % of {r[4] * 100:g} %)" if r[4] else
                                                     " (shown)") for r in (cross[1] if cross else [])]
        broke = fr.broken(len(fr) - 1)[0] > 0
        check(f"{kind}: cross-check", cross and (cross[0] == "verified" or (cross[0] == "unsupported" and broke and any(
            "First element deleted" in r[0] and r[4] for r in cross[1]))),
              f"{cross[0] if cross else None}; {'; '.join(rows)}; {cross[2] if cross else ''}".replace("\n", " | "))
        text = re.sub("<[^>]+>", " ", rp.checks_lab.text())
        from impactstudio.gui.results_ui import run_checks_of
        check(f"{kind}: the run's own checks", all(g for g, _s in run_checks_of(w)), text)
        rp.plot.setCurrentIndex(rp.plot.findData("vm"))
        wait(lambda: False, 0.5)
        w.grab().save(os.path.join(OUT, f"{kind}.png"))
        asked.clear()
        for f in os.listdir(w.workdir()):                        # (the frame files are large, the disk is small)
            if f.startswith("modelA"):
                try:
                    os.remove(os.path.join(w.workdir(), f))
                except OSError:
                    pass
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    sys.stdout.flush()
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main(sys.argv[1:])
