"""GUI smoke: Study > Run All Studies, Two at a Time (close-out B19, user 2026-12-10: "Running several studies at
once"). Tabs: a structural cantilever, two parametric studies (mechanism, optimisation), an illumination example
and a parametric study that is not ready (listed 'not run'). The queue runs with 2 side by side, then again one after
another; both must list every tab in tab order with the same outcomes, and the side-by-side run must really have
had two studies running at the same time. No pop-up may appear while the queue runs."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_run_all_parallel")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from solverstudio.gui import main as gm, structural_ws as sw, illum_ws as iw
    from solverstudio.modules.structural import model as sm
    from solverstudio.modules.optics import illum_model as IM
    from solverstudio.core import materials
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
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(cond, timeout):
        t0 = time.time()
        while not cond() and time.time() - t0 < timeout:
            app.processEvents()
            time.sleep(0.05)
        return cond()

    # ---- the studies
    steel = materials.get(materials.DEFAULT).to_dict()
    sst = sm.StructStudy(name="P static", type="static", material=steel)
    sws = sw.StructuralWorkspace(sst, {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 60}, "scale_to_mm": 1.0},
                                 os.path.join(OUT, "P_static"))
    w._add(sws, "P static", "load")
    check("structural geometry loaded", pump(lambda: sws.tess is not None, 300))
    sst.fixtures.append(sm.Fixture("fixed", [sws.tess.find_face([0, 0, 0])]))
    sst.loads.append(sm.Load("force", [sws.tess.find_face([0, 0, 60])], 100.0, [0, -1, 0]))
    sws._changed()
    w._new_param("multibody")
    w._new_param("optimise")
    ist = IM.IllumStudy(name="P light", geometry=__import__("solverstudio.modules.optics.illum_example",
                                                             fromlist=["x"]).geometry(), rays=1_000_000)
    ill = iw.IllumWorkspace(ist, os.path.join(OUT, "P_light"))
    ill.setWindowFlags(Qt.Widget)
    w._add(ill, "P light", "light")
    check("illumination example loaded", pump(lambda: ill.tess is not None and ist.targets, 300))
    bad = w._new_param("rotor")
    bad.p["disk_kg"] = 5.0
    bad.p["disk_d_mm"] = 1.0                      # smaller than the shaft: the study refuses to run
    names = [w.tabs.tabText(i) for i in range(w.tabs.count())]

    def run(par):
        msgs.clear()
        peak = [0]
        t0 = time.time()
        w.run_all(show_summary=False, parallel=par)

        def busy():
            if w._queue is not None:
                peak[0] = max(peak[0], w._queue["running"])
            return w._queue is None
        pump(busy, 3600)
        return list(w.queue_rows), peak[0], time.time() - t0

    rows2, peak2, t2 = run(2)
    for r in rows2:
        print("   2 at a time:", r[0], "|", r[1], "|", r[2][:80], f"| {r[3]:.0f} s")
    check("two at a time: every tab listed", len(rows2) == len(names), f"{len(rows2)} rows for {len(names)} tabs")
    check("two studies really ran side by side", peak2 == 2, f"most running at once: {peak2}, {t2:.0f} s")
    rows1, peak1, t1 = run(1)
    check("one at a time: never more than one running", peak1 == 1, f"{t1:.0f} s")
    check("both list the studies in the same (tab) order", [r[0] for r in rows1] == [r[0] for r in rows2],
          str([r[0] for r in rows1]))
    same = [(r[0], r[1]) for r in rows1] == [(r[0], r[1]) for r in rows2]
    check("same outcomes both ways", same, str([(r[0], r[1]) for r in rows1]))
    want = {"P static": "VERIFIED", "P light": "VERIFIED"}
    got = {r[0]: r[1] for r in rows2}
    check("the ready studies are VERIFIED, the broken one 'not run'",
          all(got.get(k) == v for k, v in want.items()) and sum(1 for r in rows2 if r[1] == "not run") == 1,
          str(got))
    check("no pop-ups, no crashes", not msgs and not crashes, f"{msgs} {crashes}")
    print("ALL PASS" if ok else "SOME FAIL")
    w.close()
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
