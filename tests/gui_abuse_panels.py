"""GUI abuse test: wrong and extreme input must be answered with a message, never with a crash.

In every structural study type and in the Granular (DEM), Free-surface (SPH), Flow and Impact tabs, every panel that
the toolbar opens is filled four ways - every number at its minimum, every number at its maximum, every choice box on
its last entry with every tick box flipped, every text box filled with nonsense - and OK is pressed each time. Then,
with whatever the study now holds, the pre-run check, Run (it must refuse or start, not raise), Results without
results and the study tree are exercised. A study left in a state the pre-run check accepts is NOT run here (the
runs are covered by the other tests); what is checked is that nothing raises.
Pass = no exception anywhere (a panel's own validation message, shown as a message box, is the correct answer).
"""
import os
import sys
import time
import traceback

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt, QTimer  # noqa: E402
from PySide6.QtWidgets import (QApplication, QDialog, QMessageBox, QToolBar, QToolButton, QTreeWidgetItemIterator,  # noqa: E402
                               QDoubleSpinBox, QSpinBox, QComboBox, QCheckBox, QPlainTextEdit, QLineEdit, QFileDialog,
                               QInputDialog)

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_abuse")
os.makedirs(OUT, exist_ok=True)
SKIP = ("run", "results", "solve", "report", "video", "open", "save", "example", "new", "exit", "folder", "export",
        "mesh convergence", "create mesh", "find openfoam", "solver location", "about", "help", "import", "close")
NONSENSE = "abc ;; -1e999 ,, 3 3 3\n\n??"
MODES = ("min", "max", "choices", "text")


def fill(root, mode):
    """Put the panel's inputs into one of the abuse states. Returns the number of widgets touched."""
    n = 0
    for sp in root.findChildren(QDoubleSpinBox) + root.findChildren(QSpinBox):
        if not sp.isEnabled():
            continue
        if mode == "min":
            sp.setValue(sp.minimum())
            n += 1
        elif mode == "max":
            sp.setValue(sp.maximum())
            n += 1
    if mode == "choices":
        for cb in root.findChildren(QComboBox):
            if cb.isEnabled() and cb.count():
                cb.setCurrentIndex(cb.count() - 1)
                n += 1
        for ck in root.findChildren(QCheckBox):
            if ck.isEnabled():
                ck.setChecked(not ck.isChecked())
                n += 1
    if mode == "text":
        for te in root.findChildren(QPlainTextEdit):
            if not te.isReadOnly():
                te.setPlainText(NONSENSE)
                n += 1
        for le in root.findChildren(QLineEdit):
            if not le.isReadOnly() and le.isEnabled() and not isinstance(le.parent(), (QDoubleSpinBox, QSpinBox)):
                le.setText(NONSENSE)
                n += 1
    return n


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    crashes, notes = [], []
    sys.excepthook = lambda t, v, tb: crashes.append("[hook] " + "".join(traceback.format_exception(t, v, tb))[-700:])
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: (notes.append(str(a[2] if len(a) > 2 else a)[:200]),
                                                                 QMessageBox.Ok)[1]))
    setattr(QMessageBox, "question", staticmethod(lambda *a, **k: QMessageBox.No))
    for fn in ("getOpenFileName", "getSaveFileName"):
        setattr(QFileDialog, fn, staticmethod(lambda *a, **k: ("", "")))
    setattr(QFileDialog, "getExistingDirectory", staticmethod(lambda *a, **k: ""))
    for fn in ("getText", "getDouble", "getInt", "getItem"):
        setattr(QInputDialog, fn, staticmethod(lambda *a, **k: ("", False)))
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()

    def close_dialogs():
        for d in app.topLevelWidgets():
            if isinstance(d, QDialog) and d.isVisible():
                d.reject()

    import faulthandler
    trace = open(os.path.join(OUT, "steps.log"), "w", encoding="utf-8")
    faulthandler.enable(trace)                      # a native crash leaves the Python stack in steps.log

    def guarded(label, fn):
        trace.write(label + "\n")                   # the last line names the step that was running
        trace.flush()
        t = QTimer()
        t.timeout.connect(close_dialogs)
        t.start(250)
        try:
            fn()
            app.processEvents()
        except Exception:  # noqa: BLE001
            crashes.append(f"{label}: " + traceback.format_exc()[-700:])
        t.stop()
        close_dialogs()
        app.processEvents()

    def actions_of(win):
        acts = []
        for tb in win.findChildren(QToolBar):
            for a in tb.actions():
                if a.text().strip() and not any(s in a.text().lower() for s in SKIP):
                    acts.append((a.text(), a.trigger))
            for b in tb.findChildren(QToolButton):
                if b.menu():
                    for a in b.menu().actions():
                        if a.text().strip() and not any(s in a.text().lower() for s in SKIP):
                            acts.append((f"{b.text()} > {a.text()[:30]}", a.trigger))
        return acts

    def abuse(tag, win, get_panel, ok_panel, cancel_panel, faces=None):
        n = 0
        for name, trig in actions_of(win):
            for mode in MODES:
                def one(trig=trig, mode=mode):
                    trig()
                    app.processEvents()
                    p = get_panel()
                    if p is None:
                        return
                    if faces and getattr(p, "faces", None) is not None:
                        p.faces.set_faces(faces(mode))
                    fill(p, mode)
                    app.processEvents()
                    ok_panel(p)
                    app.processEvents()
                    if get_panel() is not None:
                        cancel_panel()
                guarded(f"[{tag}] {name} ({mode})", one)
                n += 1
        return n

    total, ok = 0, True

    def report(tag, n, c0):
        nonlocal total, ok
        total += n
        good = len(crashes) == c0
        ok &= good
        print(f"{tag:16s} {n:4d} abuse steps  {'PASS' if good else 'FAIL'}", flush=True)
        for c in crashes[c0:]:
            print("    !", c.replace("\n", " | ")[:700], flush=True)

    # ---------------------------------------------------------------- structural study types
    geo_one = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 40}, "scale_to_mm": 1.0}
    geo_two = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [-5, -5, 0], "size": [10, 10, 10]}, {"kind": "box", "p0": [-5, -5, 10], "size": [10, 10, 10]}]}}
    for stype in sm.STUDY_TYPES:
        c0 = len(crashes)
        st = sm.StructStudy(name=f"a {stype}", type=stype, material=materials.get(materials.DEFAULT).to_dict())
        ws = sw.StructuralWorkspace(st, geo_two if stype == "contact" else geo_one, os.path.join(OUT, stype))
        w._add(ws, st.name, "load")
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 120:
            app.processEvents()
            time.sleep(0.05)
        fl = ws.tess.faces
        n = abuse(stype, ws, lambda ws=ws: ws.panel,
                  lambda p: p._ok() if hasattr(p, "_ok") else p.done.emit(True), ws.close_panel,
                  faces=lambda mode, fl=fl: [] if mode == "min" else (list(fl) if mode == "max" else [fl[0]]))
        # double-click every tree item. The tree is rebuilt by some panels, so items are addressed by their index
        # path and looked up again each time (a kept item object may have been deleted meanwhile).
        def paths(item, pre):
            out = [pre]
            for k in range(item.childCount()):
                out += paths(item.child(k), pre + (k,))
            return out
        all_paths = [q for k in range(ws.tree.topLevelItemCount()) for q in paths(ws.tree.topLevelItem(k), (k,))]
        for path in all_paths:
            def dbl(path=path, ws=ws):
                item = ws.tree.topLevelItem(path[0])
                for k in path[1:]:
                    if item is None or k >= item.childCount():
                        return
                    item = item.child(k)
                if item is None:
                    return
                ws.tree.itemDoubleClicked.emit(item, 0)
                app.processEvents()
                if ws.panel is not None:
                    ws.close_panel()
            guarded(f"[{stype}] tree item {path}", dbl)
            n += 1
        for fn in (ws.preflight, ws.show_results, ws.close_results):
            guarded(f"[{stype}] {fn.__name__}", fn)
            n += 1

        def run_if_refused(ws=ws):
            issues, _names = ws.preflight()
            if issues:                       # Run must answer with the list of issues
                ws.run()
        guarded(f"[{stype}] run with an unready study", run_if_refused)
        n += 1
        report(stype, n, c0)
        guarded(f"[{stype}] close tab", lambda: w.close_tab(w.tabs.currentIndex()))

    # ---------------------------------------------------------------- Granular (DEM)
    from solverstudio.gui import dem_ws as dw
    from solverstudio.modules.dem import model as dm
    c0 = len(crashes)
    rho, E, nu, _e, _mu = dm.MATERIALS["Glass beads"]
    dst = dm.DemStudy(name="a dem", geometry={"kind": "box", "path": "", "dims": {"x": 30, "y": 30, "z": 60}, "scale_to_mm": 1.0},
                      count=100, diameter_mm=3.0, density=rho, young=E, poisson=nu, restitution=0.6, friction=0.5,
                      end_time=0.2, frames=10)
    dws = dw.DemWorkspace(dst, os.path.join(OUT, "dem"))
    dws.setWindowFlags(Qt.Widget)
    w._add(dws, "a dem", "body")
    t0 = time.time()
    while dws.tess is None and time.time() - t0 < 120:
        app.processEvents()
        time.sleep(0.05)
    dfl = dws.tess.faces
    n = abuse("granular", dws, lambda: dws.panel, lambda p: p._ok() if hasattr(p, "_ok") else p.done.emit(True),
              dws.close_panel, faces=lambda mode: [] if mode == "min" else [dfl[0]])
    for fn in (dws.show_results, dws.close_results):
        guarded(f"[granular] {fn.__name__}", fn)
        n += 1
    report("granular", n, c0)

    # ---------------------------------------------------------------- parametric studies: every property panel
    from solverstudio.gui.param_ws import ParamPanel
    from solverstudio.gui import param_domains
    for key in param_domains.SPECS:
        c0 = len(crashes)
        pws = w._new_param(key)
        n = 0
        for g in pws.spec.groups:
            for mode in ("min", "max", "choices", "text"):
                def one(g=g, mode=mode):
                    pws.edit_group(g)
                    app.processEvents()
                    pan = pws.panel
                    if not isinstance(pan, ParamPanel):
                        return
                    fill(pan, mode)
                    if pan.custom is not None and mode == "text":     # the lens table: nonsense in every cell
                        from PySide6.QtWidgets import QTableWidget, QTableWidgetItem
                        for tb in pan.custom.findChildren(QTableWidget):
                            for r in range(tb.rowCount()):
                                for c in range(tb.columnCount()):
                                    tb.setItem(r, c, QTableWidgetItem(NONSENSE))
                    app.processEvents()
                    pan._ok()                       # valid: kept; invalid: a message, the panel stays open
                    app.processEvents()
                    if pws.panel is not None:
                        pws.panel.done.emit(False)
                    app.processEvents()
                    if pws.issues():
                        pws.run()                   # must refuse with a message, never start
                    if pws._job is not None:
                        raise RuntimeError("a run started with invalid values")
                guarded(f"[{key}] {g.label} at {mode}", one)
                n += 1
            pws.p = pws.spec.defaults()
            pws._changed()
        guarded(f"[{key}] results without a run", pws.show_results)
        report(key, n + 1, c0)
        w.close_tab(w.tabs.indexOf(pws))

    # ---------------------------------------------------------------- Flow and Impact windows
    from flowstudio.gui import main as fm
    from impactstudio.gui import main as im
    for tag, mod, example in (("flow", fm, "pipe"), ("impact", im, "drop")):
        c0 = len(crashes)
        win = mod.MainWindow()
        win.setWindowFlags(Qt.Widget)
        w._add(gm.Banner(win, f"{tag} (test)", "#2e7d32"), tag, "velocity")
        win.dirty = False
        n = 0
        # no study yet: every action must answer "create a study first", not raise
        for name, trig in actions_of(win):
            guarded(f"[{tag}] {name} without a study", trig)
            if getattr(win, "panel", None) is not None:
                guarded(f"[{tag}] close panel", (lambda win=win: win.close_panel(False)) if tag == "impact" else win.close_panel)
            n += 1
        for fn_name in ("run_study", "show_results", "make_report", "export_report"):
            if hasattr(win, fn_name):
                guarded(f"[{tag}] {fn_name} without a study", getattr(win, fn_name))
                n += 1
        win.dirty = False
        guarded(f"[{tag}] load example", lambda win=win, example=example: win.load_example(example))
        t0 = time.time()
        while getattr(win, "tess", None) is None and time.time() - t0 < 300:
            app.processEvents()
            time.sleep(0.05)
        app.processEvents()
        win.project_path = os.path.join(OUT, tag, f"{example}.{tag}")
        os.makedirs(os.path.dirname(win.project_path), exist_ok=True)
        tfaces = list(win.tess.faces) if getattr(win, "tess", None) is not None else []
        n += abuse(tag, win, lambda win=win: getattr(win, "panel", None),
                   lambda p: p._ok() if hasattr(p, "_ok") else p.done.emit(True),
                   (lambda win=win: win.close_panel(False)) if tag == "impact" else (lambda win=win: win.close_panel()),
                   faces=lambda mode, tfaces=tfaces: [] if mode == "min" or not tfaces else [tfaces[0]])
        for fn_name in ("_preflight", "show_results", "close_results", "_rebuild_tree"):
            if hasattr(win, fn_name):
                guarded(f"[{tag}] {fn_name}", getattr(win, fn_name))
                n += 1

        def run_if_refused(win=win):
            if win._preflight():
                win.run_study()              # must answer with the list of issues
        guarded(f"[{tag}] run with an unready study", run_if_refused)
        win.dirty = False
        report(tag, n + 1, c0)

    print(f"{total} abuse steps, {len(crashes)} crashes, {len(notes)} messages shown to the user")
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
