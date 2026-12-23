"""GUI smoke: every enabled entry of File > New Study opens its workspace (set-up dialogs driven through their
real OK handlers with a box / default geometry). Catches anything that only breaks when a study is created."""
import os
import sys
import traceback

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt, QTimer  # noqa: E402
from PySide6.QtWidgets import QApplication, QDialog, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm  # noqa: E402


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    errs = []
    sys.excepthook = lambda t, v, tb: errs.append("EXC " + "".join(traceback.format_exception(t, v, tb))[-500:])
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: (errs.append("BOX " + str(a[2] if len(a) > 2 else a)[:400]),
                                                                 QMessageBox.Ok)[1]))
    setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.No))
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    orig = gm.NewStudyDialog
    ok = True
    tries = [0]

    def drive():
        """Answer whatever set-up dialog is open the way a user would."""
        for d in app.topLevelWidgets():
            if not (isinstance(d, QDialog) and d.isVisible()):
                continue
            if hasattr(d, "_ok") and hasattr(d, "src"):          # SolverStudio set-up dialogs: Box geometry, OK
                k = d.src.findData("box")
                if k < 0:            # no box source (3-D free surface: CAD file or examples): its first example
                    k = next((i for i in range(d.src.count()) if d.src.itemData(i) != "file"), 0)
                d.src.setCurrentIndex(k)
                if hasattr(d, "dims"):
                    d.dims.setText("20, 20, 40")
                d._ok()
            elif hasattr(d, "_accept") and hasattr(d, "src"):    # Impact New Study (chosen before its tab exists)
                d.src.setCurrentIndex(max(d.src.findData("box"), 0))
                d._accept()
            elif hasattr(d, "_ok") and hasattr(d, "shape"):      # Flow New Study: its first built-in shape
                k = next((i for i in range(d.shape.count()) if d.shape.itemData(i) != "file"), 0)
                d.shape.setCurrentIndex(k)
                d._ok()
            else:                                                # anything else: close it
                d.reject()
            tries[0] += 1
            if tries[0] > 40:                                    # a dialog that OK does not close: give up on it
                errs.append("BOX a set-up dialog stayed open after 40 answers: " + d.windowTitle())
                tries[0] = 0
                d.reject()

    for cat, key, title, ic, reason in gm.CATALOG:
        if reason is not None:
            print(f"{key:14s} disabled ({reason[:60]})")
            continue
        n0, e0 = w.tabs.count(), len(errs)
        tries[0] = 0
        names0 = [w.tabs.tabText(i) for i in range(n0)]

        class D(orig):
            def exec(self_):
                self_.choice = key
                return QDialog.Accepted
        gm.NewStudyDialog = D
        t = QTimer()
        t.timeout.connect(drive)
        t.start(250)
        try:
            w.new_study()
        except Exception:  # noqa: BLE001
            errs.append("EXC " + traceback.format_exc()[-500:])
        t.stop()
        gm.NewStudyDialog = orig
        for _ in range(30):
            app.processEvents()
        names1 = [w.tabs.tabText(i) for i in range(w.tabs.count())]
        new = [n for n in names1 if n not in names0] or (names1[-1:] if len(names1) > len(names0) else [])
        good = len(errs) == e0 and (len(names1) > len(names0) or names1 != names0)
        ok &= good
        print(f"{key:14s} {'PASS' if good else 'FAIL'}  tab: {new[-1] if new else '-'}")
        for e in errs[e0:]:
            print("      !", e[:350].replace("\n", " | "))
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
