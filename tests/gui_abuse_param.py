"""GUI abuse test, parametric studies only (the same steps as the parametric part of tests/gui_abuse_panels.py,
quicker to run after a change to param_domains / param_ws): every property panel of every parametric study filled
four ways (every number at its minimum, at its maximum, every choice on its last entry, nonsense text) and OK
pressed; the pre-run check and Run must answer with a message, never raise.
    python tests/gui_abuse_param.py [key ...]
"""
import os
import sys
import traceback

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from PySide6.QtCore import Qt, QTimer  # noqa: E402
from PySide6.QtWidgets import QApplication, QDialog, QMessageBox  # noqa: E402

from gui_abuse_panels import fill, MODES, NONSENSE  # noqa: E402


def main(keys):
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    crashes, notes = [], []
    sys.excepthook = lambda t, v, tb: crashes.append("[hook] " + "".join(traceback.format_exception(t, v, tb))[-900:])
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: (notes.append(str(a[2] if len(a) > 2 else a)[:200]),
                                                                 QMessageBox.Ok)[1]))
    setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.No))
    from solverstudio.gui import main as gm, param_domains
    from solverstudio.gui.param_ws import ParamPanel
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()

    def close_dialogs():
        for d in app.topLevelWidgets():
            if isinstance(d, QDialog) and d.isVisible():
                d.reject()

    def guarded(label, fn):
        t = QTimer()
        t.timeout.connect(close_dialogs)
        t.start(250)
        try:
            fn()
            app.processEvents()
        except Exception:  # noqa: BLE001
            crashes.append(f"{label}: " + traceback.format_exc()[-900:])
        t.stop()
        close_dialogs()
        app.processEvents()

    ok = True
    for key in keys:
        c0 = len(crashes)
        pws = w._new_param(key)
        n = 0
        for g in pws.spec.groups:
            for mode in MODES:
                def one(g=g, mode=mode):
                    pws.edit_group(g)
                    app.processEvents()
                    pan = pws.panel
                    if not isinstance(pan, ParamPanel):
                        return
                    fill(pan, mode)
                    if pan.custom is not None and mode == "text":
                        from PySide6.QtWidgets import QTableWidget, QTableWidgetItem
                        for tb in pan.custom.findChildren(QTableWidget):
                            for r in range(tb.rowCount()):
                                for c in range(tb.columnCount()):
                                    tb.setItem(r, c, QTableWidgetItem(NONSENSE))
                    app.processEvents()
                    pan._ok()
                    app.processEvents()
                    if pws.panel is not None:
                        pws.panel.done.emit(False)
                    app.processEvents()
                    if pws.issues():
                        pws.run()
                    if pws._job is not None:
                        raise RuntimeError("a run started with invalid values")
                guarded(f"[{key}] {g.label} at {mode}", one)
                n += 1
            pws.p = pws.spec.defaults()
            pws._changed()
        guarded(f"[{key}] results without a run", pws.show_results)
        bad = crashes[c0:]
        ok &= not bad
        print(f"[{key}] {n + 1} interactions, {len(bad)} crashes  {'PASS' if not bad else 'FAIL'}", flush=True)
        for c in bad[:4]:
            print("   " + c.replace("\n", "\n   ")[:900], flush=True)
        w.close_tab(w.tabs.indexOf(pws))
        app.processEvents()
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    from solverstudio.gui import param_domains as _pd
    main([a for a in sys.argv[1:] if a in _pd.SPECS] or list(_pd.SPECS))
