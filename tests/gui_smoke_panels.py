"""GUI robustness: in every structural study type, open every toolbar panel (and every entry of the load menu),
press OK with what a user could plausibly have entered (faces picked where the panel wants faces), then Cancel a
second time. Any exception that is not the panel's own validation message is a crash and fails the test.
Also double-clicks every item of the study tree, and opens / closes the results.
"""
import os
import sys
import time
import traceback

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt, QTimer  # noqa: E402
from PySide6.QtWidgets import QApplication, QDialog, QMessageBox, QToolBar, QToolButton, QTreeWidgetItemIterator  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_panels")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    crashes, notes = [], []
    sys.excepthook = lambda t, v, tb: crashes.append("".join(traceback.format_exception(t, v, tb))[-700:])
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: (notes.append(str(a[2] if len(a) > 2 else a)[:200]),
                                                                 QMessageBox.Ok)[1]))
    setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.No))
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()

    def close_dialogs():
        for d in app.topLevelWidgets():
            if isinstance(d, QDialog) and d.isVisible():
                d.reject()
    geo_one = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 40}, "scale_to_mm": 1.0}
    geo_two = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [-5, -5, 0], "size": [10, 10, 10]}, {"kind": "box", "p0": [-5, -5, 10], "size": [10, 10, 10]}]}}
    total = 0
    ok = True
    for stype in sm.STUDY_TYPES:
        st = sm.StructStudy(name=f"p {stype}", type=stype, material=materials.get(materials.DEFAULT).to_dict())
        ws = sw.StructuralWorkspace(st, geo_two if stype == "contact" else geo_one, os.path.join(OUT, stype))
        w._add(ws, st.name, "load")
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 120:
            app.processEvents()
            time.sleep(0.05)
        c0 = len(crashes)
        acts = []
        for tb in ws.findChildren(QToolBar):
            for a in tb.actions():
                if a.text().strip() in ("Run", "Results", ""):
                    continue
                acts.append((a.text(), a.trigger))
            for b in tb.findChildren(QToolButton):
                if b.menu():
                    for a in b.menu().actions():
                        acts.append((f"{b.text()} > {a.text()[:30]}", a.trigger))
        n = 0
        for name, trig in acts:
            for mode in ("ok", "cancel"):
                t = QTimer()
                t.timeout.connect(close_dialogs)
                t.start(300)
                try:
                    trig()
                    app.processEvents()
                    p = ws.panel
                    if p is not None:
                        if getattr(p, "faces", None) is not None and mode == "ok":
                            p.faces.set_faces([ws.tess.faces[0]])
                        if mode == "ok":
                            p._ok() if hasattr(p, "_ok") else p.done.emit(True)
                        app.processEvents()
                        if ws.panel is not None:                 # validation refused the input: cancel
                            ws.close_panel()
                except Exception:  # noqa: BLE001
                    crashes.append(f"[{stype}] {name} ({mode}): " + traceback.format_exc()[-600:])
                t.stop()
                app.processEvents()
                n += 1
        # study tree: double-click everything
        it = QTreeWidgetItemIterator(ws.tree)
        while it.value():
            try:
                t = QTimer()
                t.timeout.connect(close_dialogs)
                t.start(300)
                ws.tree.itemDoubleClicked.emit(it.value(), 0)
                app.processEvents()
                if ws.panel is not None:
                    ws.close_panel()
                t.stop()
            except Exception:  # noqa: BLE001
                crashes.append(f"[{stype}] tree item {it.value().text(0)!r}: " + traceback.format_exc()[-600:])
            it += 1
            n += 1
        # (review 2026-12-24) the load panel's title is whole, a new gravity load is the earth's 9.81 m/s2, and the
        # default study name has no stray colon ("Shells: 1")
        lt = sw._load_panel_title(st)
        if lt.count("(") != lt.count(")") or lt.endswith(","):
            crashes.append(f"[{stype}] the load panel's title is cut: '{lt}'")
        if "gravity" in sw._load_types(st):
            gp = sw.LoadPanel(ws, None, "gravity")
            if abs(gp.value.value() - 9.81) > 1e-9:
                crashes.append(f"[{stype}] a new gravity load starts at {gp.value.value():g} m/s2, not 9.81")
            gp.deleteLater()
        nd = sw.NewStructDialog(w, stype)
        if ":" in nd.name.text():
            crashes.append(f"[{stype}] the default study name is '{nd.name.text()}'")
        nd.deleteLater()
        n += 3
        # preflight and results without a run must not crash either
        for fn in (ws.preflight, ws.show_results, ws.close_results):
            try:
                fn()
                app.processEvents()
            except Exception:  # noqa: BLE001
                crashes.append(f"[{stype}] {fn.__name__}: " + traceback.format_exc()[-600:])
            n += 1
        total += n
        good = len(crashes) == c0
        ok &= good
        print(f"{stype:14s} {n:3d} interactions  {'PASS' if good else 'FAIL'}")
        for c in crashes[c0:]:
            print("    !", c.replace("\n", " | ")[:600])
    print(f"{total} interactions, {len(crashes)} crashes, {len(notes)} validation messages")
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
