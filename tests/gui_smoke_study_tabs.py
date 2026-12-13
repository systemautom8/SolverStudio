"""GUI smoke: opening, cancelling, discarding and closing studies in the main window (bug report 2026-12-09: "after
discarding a study, the screen goes black and the user is unable to select a different study").

Cause found: for Drop/Impact and Flow the tab was added - and the Start page with its New Study button taken away -
BEFORE the study was chosen, so cancelling the study's New Study dialog left an empty tab with a black 3-D view and
no Start page.
Checked:
  T1 cancelling the Drop/Impact New Study dialog adds no tab and keeps the Start page
  T2 the same for Flow
  T3 accepting it adds the study's tab (and only then the Start page goes)
  T4 a second study (static) can be added and selected
  T5 closing a study with unsaved changes and answering Discard: the other study is shown, its 3-D view still renders,
     no 3-D view of the closed study is left behind
  T6 a study that is still running is not closed without asking: "Stop the run and close the study?" - answered
     anything but Yes, the study stays (Yes stops its run and closes it: tests/gui_smoke_robust.py R8)
  T7 closing the last study brings the Start page back
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QDialog  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_study_tabs")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: (msgs.append(("question", str(a[2] if len(a) > 2 else a)[:200])),
                                                         QMessageBox.Discard)[1])
    crashes = []
    sys.excepthook = lambda t, v, tb: crashes.append(f"{t.__name__}: {v}")
    from solverstudio.gui import main as gm, structural_ws as sw
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
    from impactstudio.gui import panels as ip
    from flowstudio.gui import main as fmain
    from pyvistaqt import QtInteractor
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

    def tabs(w):
        return [w.tabs.tabText(i) for i in range(w.tabs.count())]

    w = gm.MainWindow()
    w.resize(1300, 800)
    w.show()
    pump(1)
    # T1 / T2: cancel the study-type New Study dialogs
    real_exec = QDialog.exec
    ip.NewStudyDialog.exec = lambda self: QDialog.Rejected
    w._new_impact()
    pump(1)
    check("T1 cancelled Drop/Impact: no tab added, Start page kept", tabs(w) == ["Start"], str(tabs(w)))
    fmain.NewStudyDialog.exec = lambda self: QDialog.Rejected
    w._new_flow()
    pump(1)
    check("T2 cancelled Flow: no tab added, Start page kept", tabs(w) == ["Start"], str(tabs(w)))
    # T3: accept a drop test
    def accept_box(self):            # as a user would: a built-in box (the dialog refuses an empty CAD path)
        self.src.setCurrentIndex(self.src.findData("box"))
        return QDialog.Accepted
    ip.NewStudyDialog.exec = accept_box
    w._new_impact()
    pump(2)
    imp = w.tabs.currentWidget()
    inner = getattr(imp, "inner", imp)
    t0 = time.time()
    while getattr(inner, "tess", None) is None and time.time() - t0 < 120:
        pump(0.2)
    check("T3 accepted Drop/Impact: its tab is added and shown, Start page gone",
          tabs(w) == ["Impact"] and inner.study is not None and inner.study.type == "drop", f"{tabs(w)}, study "
          f"{getattr(inner.study, 'type', None)}")
    # T4: a second study
    st = sm.StructStudy(name="Plate", type="static",
                        material=materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict())
    ws = sw.StructuralWorkspace(st, {"kind": "box", "dims": {"x": 50, "y": 30, "z": 10}}, os.path.join(OUT, "plate"))
    ws.setWindowFlags(Qt.Widget)
    w._add(ws, "Plate", "load")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 120:
        pump(0.2)
    w.tabs.setCurrentIndex(0)
    pump(0.5)
    sel0 = w.tabs.tabText(w.tabs.currentIndex())
    w.tabs.setCurrentIndex(1)
    pump(0.5)
    check("T4 two studies open, each can be selected", tabs(w) == ["Impact", "Plate"] and sel0 == "Impact"
          and w.tabs.tabText(w.tabs.currentIndex()) == "Plate", str(tabs(w)))
    # T6 first (before the close): a running study is not closed without asking (close-out C3: the question offers
    # to stop the run; before, the close was refused with "still running")
    inner._job = ("busy", None)
    w.close_tab(w.tabs.indexOf(imp))
    pump(0.5)
    check("T6 a running study is not closed without asking (answer: not Yes - it stays)", "Impact" in tabs(w) and
          any(m[0] == "question" and "Stop the run and close the study?" in m[1] for m in msgs), str(tabs(w)))
    inner._job = None
    # T5: discard the drop test with unsaved changes
    inner.dirty = True
    views_closed = [v for v in inner.findChildren(QtInteractor)] + ([inner.viewer] if hasattr(inner, "viewer") else [])
    w.tabs.setCurrentIndex(w.tabs.indexOf(imp))
    pump(0.3)
    n_q = sum(1 for m in msgs if m[0] == "question")
    w.close_tab(w.tabs.indexOf(imp))
    pump(2)
    asked = sum(1 for m in msgs if m[0] == "question") == n_q + 1
    try:
        img = ws.viewer.screenshot(return_img=True)
        renders = float(img.mean()) > 5.0
    except Exception as e:  # noqa: BLE001
        renders, img = False, e
    gone = all(getattr(v, "_closed", True) for v in views_closed)
    check("T5 discard: asked once, the other study is shown and still renders, the closed study's views finalized",
          asked and tabs(w) == ["Plate"] and w.tabs.currentWidget() is ws and renders and gone,
          f"tabs {tabs(w)}, current is the static study: {w.tabs.currentWidget() is ws}, 3-D view mean "
          f"{float(img.mean()) if hasattr(img, 'mean') else img}")
    # T7: close the last study
    w.close_tab(0)
    pump(1)
    check("T7 closing the last study brings the Start page back", tabs(w) == ["Start"], str(tabs(w)))
    w.grab().save(os.path.join(OUT, "start_again.png"))
    QDialog.exec = real_exec
    check("no unexpected warnings", not [m for m in msgs if m[0] in ("warning", "critical")], str(msgs)[:300])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
