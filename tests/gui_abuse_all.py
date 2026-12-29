"""GUI abuse test: every study type of File > New Study (gui/main.py CATALOG), close-out C3 "Robust GUI".

For each type the study is created through the window's own New Study code - its set-up dialog is driven first
with empty / zero / negative / huge / nonsense values (each must be refused with a message), then with valid ones;
the Flow, Drop-test and Illumination examples where they exist - and then:
  1. loading  - while the geometry is still being loaded: every toolbar action;
  2. ready    - every panel from the toolbar, and every item of the study tree (double-click, and every entry of its
                right-click menu): each field set to empty, zero, negative, huge, the last entry of a list, nonsense
                text (where the widget takes text), faces none / all / one; OK, and Cancel. Modal dialogs (materials,
                fluid, New Study of a Flow / Drop-test window, ...) the same way. Then every toolbar action;
  3. running  - a small, valid run (one or two fast solvers, coarse settings); while it runs: every toolbar action,
                every tree item, Run again, the Tools menu;
  4. results  - every toolbar action and every control of the results panel (lists through every entry, sliders to
                both ends, buttons; file dialogs answer Cancel);
  5. closing  - a second run, and the tab closed while it is going (the question answered Yes): the run's own
                processes must be gone.
Checked throughout: no unhandled exception - a hook RECORDS AND PRINTS every one (and the program's own hook still
writes its report); no pause of the window over 2 s (a 50 ms heartbeat; the step that caused it is named); the
program still answers at the end.
    python tests/gui_abuse_all.py [key ...] [--no-run] [--limit=SECONDS]
"""
import glob
import os
import shutil
import sys
import threading
import time
import traceback

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_abuse_all")
shutil.rmtree(OUT, ignore_errors=True)
os.makedirs(OUT, exist_ok=True)
os.environ["SOLVERSTUDIO_REPORTS"] = os.path.join(OUT, "reports")

from PySide6.QtCore import Qt, QTimer, QPoint  # noqa: E402
from PySide6.QtWidgets import (  # noqa: E402
    QApplication, QDialog, QMessageBox, QFileDialog, QInputDialog, QMenu, QToolBar, QToolButton, QAbstractButton,
    QDoubleSpinBox, QSpinBox, QAbstractSpinBox, QComboBox, QCheckBox, QRadioButton, QPlainTextEdit, QTextEdit,
    QLineEdit, QTableWidget, QTableWidgetItem, QSlider, QDialogButtonBox, QPushButton, QWidget,
)

MODES = ("empty", "zero", "negative", "huge", "last", "text")
NONSENSE = "abc ;; -1e999 ,, 3 3 3\n\n??"
TEXT = {"empty": "", "zero": "0", "negative": "-1", "huge": "1e308", "text": NONSENSE}
# toolbar actions never triggered here: they leave the program (or start another test suite), or open a folder
SKIP = ("verification", "exit", "open results folder", "find openfoam", "about")
STRUCT = {"static": "static", "frequency": "frequency", "dynamic": "dynamic", "harmonic": "harmonic",
          "shock": "shock",
          "buckling": "buckling", "thermal": "thermal", "nonlinear": "nonlinear", "fatigue": "fatigue",
          "creep": "creep", "composite": "static", "electric": "electric", "em_cavity": "em_cavity", "piezo": "piezo",
          "acoustic": "acoustic", "acoustic_harm": "acoustic_harm", "thermal_stress": "thermal_stress",
          "prestress_frequency": "frequency", "vibroacoustic": "vibroacoustic",
          "composite_damage": "composite_damage",
          "manufacturing": "manufacturing", "fullwave": "fullwave", "mag3d": "mag3d"}
EXTRA = ["thermal_stress", "prestress_frequency"]          # the coupled chains of the New Study dialog


T_START = time.time()


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    no_run = "--no-run" in sys.argv
    profile_slow = "--profile-slow" in sys.argv
    limit = next((float(a.split("=", 1)[1]) for a in sys.argv if a.startswith("--limit=")), 420.0)
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from solverstudio.gui import main as gm, crash
    from solverstudio.core import runctl
    keys = [k for _g, k, _l, _i, st in gm.CATALOG if st is None] + EXTRA
    if args:
        keys = [k for k in keys if k in args]

    # ------------------------------------------------------------------ the user's side: answers, never real pop-ups
    msgs, opened = [], []
    answer = {"question": QMessageBox.No}
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(
            lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])), QMessageBox.Ok)[1]))
    setattr(QMessageBox, "question", staticmethod(lambda *a, **k: answer["question"]))
    setattr(QMessageBox, "about", staticmethod(lambda *a, **k: None))
    for fn in ("getOpenFileName", "getSaveFileName"):
        setattr(QFileDialog, fn, staticmethod(lambda *a, **k: ("", "")))
    setattr(QFileDialog, "getExistingDirectory", staticmethod(lambda *a, **k: ""))
    setattr(QInputDialog, "getText", staticmethod(lambda *a, **k: (NONSENSE, True)))
    setattr(QInputDialog, "getItem", staticmethod(lambda *a, **k: ("", False)))
    setattr(QInputDialog, "getDouble", staticmethod(lambda *a, **k: (0.0, False)))
    setattr(QInputDialog, "getInt", staticmethod(lambda *a, **k: (0, False)))
    os.startfile = lambda *a, **k: opened.append(a)             # reports / folders are not opened in other programs
    captured = []
    state = {"mode": "last", "dialog_log": []}

    def drive_dialog(dlg):
        """A modal dialog, answered here instead of by a person."""
        name = type(dlg).__name__
        if isinstance(dlg, QMessageBox):
            return QMessageBox.No
        dlg.show()
        app.processEvents()
        state["dialog_log"].append(name)
        try:
            if name in ("NewStructDialog", "NewDemDialog") and hasattr(dlg, "dims"):
                for bad in ("", "0", "0, 0, 0", "-1, -2, -3", "1e308, 1e308, 1e308", NONSENSE):
                    dlg.src.setCurrentIndex(max(dlg.src.findData("box"), 0))
                    dlg.dims.setText(bad)
                    n0 = len(msgs)
                    dlg._ok()
                    app.processEvents()
                    if dlg.result() == QDialog.Accepted:       # none of these is a size a part can have
                        raise AssertionError(f"{name}: the dimensions '{bad}' were accepted")
                    if len(msgs) == n0:
                        raise AssertionError(f"{name}: '{bad}' was neither accepted nor refused with a message")
                dlg.src.setCurrentIndex(max(dlg.src.findData("file"), 0))
                dlg.path.setText(NONSENSE)
                dlg._ok()                                       # a file that does not exist: refused
                dlg.path.setText("")                            # (a path left there means the file, not the box)
                dlg.src.setCurrentIndex(max(dlg.src.findData("box"), 0))
                dlg.dims.setText("10, 10, 40" if name == "NewStructDialog" else "30, 30, 60")
                dlg._ok()
            elif name == "NewSph3dDialog":
                dlg.src.setCurrentIndex(max(dlg.src.findData("file"), 0))
                for bad in ("", NONSENSE):                      # no file / a file that does not exist: refused
                    dlg.path.setText(bad)
                    n0 = len(msgs)
                    dlg._ok()
                    app.processEvents()
                    if dlg.result() != QDialog.Accepted and len(msgs) == n0:
                        raise AssertionError(f"{name}: file '{bad}' was neither accepted nor refused with a message")
                dlg.path.setText("")
                dlg.src.setCurrentIndex(max(dlg.src.findData("dambreak"), 0))
                dlg._ok()
            elif name == "NewIllumDialog":
                dlg.src.setCurrentIndex(max(dlg.src.findData("file"), 0))
                dlg.path.setText(NONSENSE)
                dlg._ok()                                       # refused
                dlg.src.setCurrentIndex(max(dlg.src.findData("example"), 0))
                dlg._ok()
            elif name == "NewStudyDialog" and "solverstudio" in type(dlg).__module__:
                dlg.reject()                                    # the catalog itself: tested by gui_smoke_new_study
            elif name == "NewStudyDialog":                     # a Flow / Drop-test window's own New Study: abused,
                for mode in MODES:                              # then cancelled (the example stays)
                    fill(dlg, mode)
                dlg.reject()
            else:                                               # anything else: fill with the step's mode, OK
                fill(dlg, state["mode"])
                bb = dlg.findChildren(QDialogButtonBox)
                okb = [b for x in bb for b in x.buttons() if x.buttonRole(b) == QDialogButtonBox.AcceptRole]
                if okb:
                    okb[0].click()
                app.processEvents()
                if dlg.isVisible():
                    dlg.reject()
        finally:
            if dlg.isVisible():
                dlg.reject()
            dlg.hide()
        return dlg.result()
    QDialog.exec = drive_dialog                                 # the program's own dialog classes (Python subclasses)

    # a plain QDialog / QMenu / QMessageBox made from the C++ class does not see a patched exec (PySide6 binds the
    # method on the C++ type), so the GUI modules get subclasses whose exec answers here instead of a real modal loop
    class TDialog(QDialog):
        def exec(self):
            return drive_dialog(self)

    class TMenu(QMenu):
        def exec(self, *a, **k):
            captured.append([x for x in self.actions() if x.text()])
            return None

    class TMessageBox(QMessageBox):
        def exec(self):
            state["dialog_log"].append("QMessageBox")
            self.reject()
            return QMessageBox.No
    import importlib
    for mn in ("solverstudio.gui.main", "solverstudio.gui.structural_ws", "solverstudio.gui.dem_ws",
               "solverstudio.gui.illum_ws", "solverstudio.gui.param_ws", "solverstudio.gui.param_domains",
               "solverstudio.gui.tools", "solverstudio.gui.export", "solverstudio.gui.recovery",
               "flowstudio.gui.main", "flowstudio.gui.panels", "flowstudio.gui.results_ui",
               "impactstudio.gui.main", "impactstudio.gui.panels", "impactstudio.gui.results_ui",
               "impactstudio.gui.viewer", "flowstudio.gui.viewer"):
        try:
            mod = importlib.import_module(mn)
        except ImportError:
            continue
        for name, orig, sub in (("QDialog", QDialog, TDialog), ("QMenu", QMenu, TMenu),
                                ("QMessageBox", QMessageBox, TMessageBox)):
            if getattr(mod, name, None) is orig:
                setattr(mod, name, sub)
    # fullwave_ws and mag3d_ws import QMenu inside _menu functions: without this a real menu opens and waits for a click
    import PySide6.QtWidgets
    PySide6.QtWidgets.QMenu = TMenu

    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    crash.install(w, app)
    app_hook = sys.excepthook
    crashes = []

    def hook(t, v, tb):                                         # RECORD AND PRINT, then the program's own hook
        txt = "".join(traceback.format_exception(t, v, tb))
        crashes.append(f"[{state.get('step', '?')}] {txt[-1500:]}")
        print(f"!! UNHANDLED during {state.get('step', '?')}:\n{txt[-1500:]}", flush=True)
        app_hook(t, v, tb)
    sys.excepthook = hook
    th_hook = threading.excepthook

    def thook(a):
        if a.exc_type.__name__ == "Stopped":
            return th_hook(a)
        txt = "".join(traceback.format_exception(a.exc_type, a.exc_value, a.exc_traceback))
        crashes.append(f"[thread {a.thread.name if a.thread else '?'} during {state.get('step', '?')}] {txt[-1500:]}")
        print(f"!! UNHANDLED in a thread during {state.get('step', '?')}:\n{txt[-1500:]}", flush=True)
        th_hook(a)
    threading.excepthook = thook

    # ------------------------------------------------------------------ heartbeat: pauses of the window
    beat = {"last": time.perf_counter(), "pauses": []}

    def tick():
        now = time.perf_counter()
        gap = now - beat["last"]
        beat["last"] = now
        if gap > 2.0:
            beat["pauses"].append((gap, state.get("step", "?")))
            print(f"!! the window paused {gap:.2f} s during {state.get('step', '?')}", flush=True)
    # Python's garbage collection stops the window's thread too: long ones are named (a pause's stack cannot show it)
    import gc
    gc_t = {"t": 0.0}

    def gc_note(phase, info):
        if phase == "start":
            gc_t["t"] = time.perf_counter()
        elif time.perf_counter() - gc_t["t"] > 0.3:
            print(f"   garbage collection {time.perf_counter() - gc_t['t']:.2f} s (generation {info['generation']}, "
                  f"{info['collected']} collected, {len(gc.get_objects())} objects) during {state.get('step', '?')}",
                  flush=True)
    gc.callbacks.append(gc_note)
    hb = QTimer()
    hb.setInterval(50)
    hb.timeout.connect(tick)
    hb.start()
    # a stall watcher (its own thread): while the window is stalled > 1.5 s, what the window's thread is doing - so
    # every pause names its cause (added 2026-12-13); with the host CPU load (starved by solvers, or busy itself)
    main_id = threading.get_ident()

    def watch():
        try:
            import psutil
            psutil.cpu_percent(None)
        except Exception:  # noqa: BLE001
            psutil = None
        noted = None
        while True:
            time.sleep(0.25)
            gap = time.perf_counter() - beat["last"]
            if gap > 1.5 and noted != beat["last"]:
                noted = beat["last"]
                fr = sys._current_frames().get(main_id)
                where = "".join(traceback.format_stack(fr)[-5:]) if fr is not None else "?"
                cpu = psutil.cpu_percent(None) if psutil is not None else -1
                print(f"!! stall > 1.5 s during {state.get('step', '?')} (host CPU {cpu:.0f} %); the window's thread:"
                      f"\n{where}", flush=True)
    threading.Thread(target=watch, name="stall-watch", daemon=True).start()

    def stall_watch():
        """During a pause (no heartbeat for 1.5 s): every thread's stack into steps.log, once per pause - what the
        window's thread is doing, and what holds it up."""
        import faulthandler as _fh
        dumped = None
        while True:
            time.sleep(0.25)
            last = beat["last"]
            if time.perf_counter() - last > 1.5 and dumped != last:
                dumped = last
                try:
                    trace.write(f"--- the window has not answered for 1.5 s during {state.get('step', '?')}; every "
                                f"thread:\n")
                    trace.flush()
                    _fh.dump_traceback(file=trace, all_threads=True)
                    trace.write("---\n")
                    trace.flush()
                except Exception:  # noqa: BLE001
                    pass

    from PySide6.QtCore import QEvent

    def pump(seconds=0.0, until=None, limit_s=600.0):
        t0 = time.time()
        while True:
            app.processEvents()
            # what the program's running event loop does: objects given to deleteLater() (a closed tab, a closed
            # panel) are deleted - processEvents() alone keeps them, and the test then grew to GBs and slowed down
            app.sendPostedEvents(None, QEvent.DeferredDelete)
            if until is not None and until():
                return True
            if time.time() - t0 >= (limit_s if until is not None else seconds):
                return until is None
            time.sleep(0.02)

    def close_stray(keep=()):
        for d in app.topLevelWidgets():
            if isinstance(d, QDialog) and d.isVisible() and d not in keep and not d.windowTitle().startswith(
                    ("Running", "Solver:", "Meshing")):
                d.reject()

    counts = {"steps": 0}
    import faulthandler
    trace = open(os.path.join(OUT, "steps.log"), "w", encoding="utf-8")
    faulthandler.enable(trace)                       # a native crash leaves the Python stack in steps.log
    threading.Thread(target=stall_watch, name="stall watch", daemon=True).start()

    def step(label, fn, keep=()):
        state["step"] = label
        counts["steps"] += 1
        trace.write(f"{time.strftime('%H:%M:%S')} {label}\n")   # the last line names the step that was running
        trace.flush()
        faulthandler.dump_traceback_later(240, repeat=False, file=trace)   # a step stuck for 4 min: every stack
        prof = None
        if profile_slow:                                # --profile-slow: where a slow step spent its time
            import cProfile
            prof = cProfile.Profile()
            prof.enable()
        t0 = time.perf_counter()
        try:
            fn()
        except Exception:  # noqa: BLE001 - an exception out of an action = a crash the user would see
            txt = traceback.format_exc()
            crashes.append(f"[{label}] {txt[-1500:]}")
            print(f"!! EXCEPTION in {label}:\n{txt[-1500:]}", flush=True)
        pump(0.05)
        close_stray(keep)
        pump(0.02)
        if prof is not None:
            prof.disable()
            if time.perf_counter() - t0 > 1.5:
                import io
                import pstats
                s = io.StringIO()
                pstats.Stats(prof, stream=s).sort_stats("cumulative").print_stats(16)
                trace.write(f"--- profile of the slow step {label} ({time.perf_counter() - t0:.2f} s):\n"
                            + s.getvalue() + "\n")
                trace.flush()
        faulthandler.cancel_dump_traceback_later()

    # ------------------------------------------------------------------ helpers over any study window
    def inner(tabw):
        return getattr(tabw, "inner", tabw)

    def panel_of(win):
        return getattr(win, "panel", None)

    def header_button(p, tip):
        h = getattr(p, "header", None)
        if h is None:
            return None
        return next((b for b in h.findChildren(QToolButton) if b.toolTip().startswith(tip)), None)

    def press_ok(p):
        b = header_button(p, "OK")
        if b is not None:
            b.click()
        elif hasattr(p, "_ok"):
            p._ok()

    def press_cancel(win, p):
        b = header_button(p, "Cancel")
        if b is not None:
            b.click()
        elif hasattr(p, "done"):
            p.done.emit(False)
        if panel_of(win) is p:                    # a panel without a Cancel: the window closes it
            f = getattr(win, "close_panel")
            f(False) if f.__code__.co_argcount > 1 else f()

    def tess_of(win):
        f = getattr(win, "mesh_for_picking", None)
        if callable(f):
            return f()
        return getattr(win, "tess", None)

    def set_faces(p, win, mode):
        fl = getattr(p, "faces", None)
        t = tess_of(win)
        if fl is None or t is None or not hasattr(fl, "set_faces"):
            return
        faces = list(getattr(t, "faces", []))
        fl.set_faces([] if mode in ("empty", "zero") else faces if mode == "huge" else faces[:1])

    def toolbar_actions(win):
        out = []
        for tb in win.findChildren(QToolBar):
            for a in tb.actions():
                if a.isSeparator() or not a.isVisible():
                    continue
                wd = tb.widgetForAction(a)
                if isinstance(wd, QToolButton) and wd.menu() is not None and not a.text().strip():
                    for sub in wd.menu().actions():
                        if sub.text().strip():
                            out.append((f"{wd.text().strip()} > {sub.text().strip()}", sub))
                elif a.text().strip():
                    out.append((a.text().strip().replace("\n", " "), a))
        return [(n, a) for n, a in out if not any(s in n.lower() for s in SKIP)]

    def is_run(name):
        return name.lower() in ("run", "stop")

    def valid(obj):
        from shiboken6 import isValid
        return obj is not None and isValid(obj)

    def tree_paths(win):
        tree = getattr(win, "tree", None)
        if tree is None:
            return []

        def walk(item, pre):
            out = [pre]
            for k in range(item.childCount()):
                out += walk(item.child(k), pre + (k,))
            return out
        return [q for k in range(tree.topLevelItemCount()) for q in walk(tree.topLevelItem(k), (k,))]

    def item_at(win, path):
        tree = win.tree
        it = tree.topLevelItem(path[0])
        for k in path[1:]:
            if it is None or k >= it.childCount():
                return None
            it = it.child(k)
        return it

    def running(win):
        f = getattr(win, "is_running", None)
        return bool(f()) if callable(f) else False

    def results_panel(win):
        return getattr(win, "results_panel", None)

    def has_results(win):
        for a in ("results", "out", "res", "frames"):
            v = getattr(win, a, None)
            if v is not None and (not hasattr(v, "__len__") or len(v)):
                return True
        return False

    # ------------------------------------------------------------------ the abuse of one window in one state
    def abuse_panels(tag, win):
        for name, act in toolbar_actions(win):
            if is_run(name) or name.lower().startswith(("results", "report", "new study", "open", "save")):
                continue
            for mode in MODES:
                def one(act=act, mode=mode):
                    state["mode"] = mode
                    act.trigger()
                    app.processEvents()
                    p = panel_of(win)
                    if p is None:
                        return
                    set_faces(p, win, mode)
                    fill(p, mode)
                    app.processEvents()
                    press_ok(p)
                    app.processEvents()
                    if panel_of(win) is p:
                        press_cancel(win, p)
                step(f"[{tag}] ready: {name} ({mode}, OK)", one)

            def cancel(act=act):
                state["mode"] = "text"
                act.trigger()
                app.processEvents()
                p = panel_of(win)
                if p is not None:
                    fill(p, "text")
                    press_cancel(win, p)
            step(f"[{tag}] ready: {name} (Cancel)", cancel)

    def abuse_tree(tag, win, modes=("last", "text"), menus=True, ok=True):
        for path in tree_paths(win):
            for mode in modes:
                def dbl(path=path, mode=mode):
                    state["mode"] = mode
                    it = item_at(win, path)
                    if it is None:
                        return
                    win.tree.itemDoubleClicked.emit(it, 0)
                    app.processEvents()
                    p = panel_of(win)
                    if p is not None and results_panel(win) is not p:
                        set_faces(p, win, mode)
                        fill(p, mode)
                        if ok:               # while a run goes: Cancel only (the run may end meanwhile, and an
                            press_ok(p)      # OK would then rightly clear its new results)
                            app.processEvents()
                        if panel_of(win) is p:
                            press_cancel(win, p)
                step(f"[{tag}] tree {path} double-click ({mode})", dbl)
            if not menus or not hasattr(win, "_tree_menu"):
                continue
            it = item_at(win, path)
            if it is None:
                continue
            captured.clear()
            pos = win.tree.visualItemRect(it).center()
            step(f"[{tag}] tree {path} right-click", lambda pos=pos: win._tree_menu(pos))
            names = [a.text() for a in (captured[-1] if captured else []) if a.text().lower() != "run"]
            for an in names:
                def menu_action(path=path, an=an):
                    it2 = item_at(win, path)
                    if it2 is None:
                        return
                    captured.clear()
                    win._tree_menu(win.tree.visualItemRect(it2).center())
                    acts = [a for a in (captured[-1] if captured else []) if a.text() == an]
                    if acts:
                        state["mode"] = "last"
                        acts[0].trigger()
                        app.processEvents()
                        p = panel_of(win)
                        if p is not None and results_panel(win) is not p:
                            fill(p, "last")
                            press_ok(p)
                            if panel_of(win) is p:
                                press_cancel(win, p)
                step(f"[{tag}] tree {path} menu '{an}'", menu_action)

    def trigger_all(tag, win, what, include_run=False):
        for name, act in toolbar_actions(win):
            if is_run(name) and not (include_run and name.lower() == "run"):
                continue

            def one(act=act):
                state["mode"] = "last"
                act.trigger()
                app.processEvents()
                p = panel_of(win)
                if p is not None and p is not results_panel(win):
                    press_cancel(win, p)
            step(f"[{tag}] {what}: {name}", one)
        for name, f in (("Tools > Measure", w.measure), ("Tools > Mass Properties", w.mass_properties)):
            step(f"[{tag}] {what}: {name}", lambda f=f: f())

    def abuse_results(tag, win):
        rp = results_panel(win)
        if rp is None:
            return
        for cb in rp.findChildren(QComboBox):
            for i in range(cb.count()):
                step(f"[{tag}] results: list '{cb.currentText()[:30]}' entry {i}",
                     lambda cb=cb, i=i: cb.setCurrentIndex(i) if valid(cb) and i < cb.count() else None)
        for sl in rp.findChildren(QSlider):
            for v in ("min", "max"):
                step(f"[{tag}] results: slider to {v}", lambda sl=sl, v=v: (
                    sl.setValue(sl.minimum() if v == "min" else sl.maximum()) if valid(sl) else None))
        for sp in rp.findChildren(QAbstractSpinBox):
            for mode in ("zero", "huge", "text"):
                step(f"[{tag}] results: number box ({mode})",
                     lambda sp=sp, mode=mode: fill_one_spin(sp, mode) if valid(sp) else None)
        for ck in rp.findChildren(QCheckBox) + rp.findChildren(QRadioButton):
            step(f"[{tag}] results: tick '{ck.text()[:30]}'", lambda ck=ck: ck.click() if valid(ck) else None)
        buttons = [b for b in rp.findChildren(QAbstractButton) if not isinstance(b, (QCheckBox, QRadioButton))
                   and b.isVisible() and b.isEnabled()]
        last = [b for b in buttons if "close" in (b.text() + b.toolTip()).lower() or
                b.toolTip().startswith(("OK", "Cancel"))]  # the ones that close the panel: at the end
        for b in [b for b in buttons if b not in last] + last:
            if not valid(b):                              # the panel was closed (or rebuilt) by an earlier button
                continue
            label = (b.text() or b.toolTip() or type(b).__name__).strip().replace("\n", " ")[:40]
            if any(s in label.lower() for s in ("video",)):
                continue                                         # a video needs a file name: Cancel = nothing
            step(f"[{tag}] results: button '{label}'", lambda b=b: b.click() if valid(b) and b.isVisible() else None)

    # ------------------------------------------------------------------ making each type runnable, small and quick
    from solverstudio.modules.structural import model as sm, solvers as ssol

    def struct_ready(ws, key):
        # a fresh study of the same type (the abuse above left values anywhere in their ranges), the default material
        from solverstudio.core import materials
        old = ws.study
        st = ws.study = sm.StructStudy(name=old.name, type=old.type, material=materials.get(
            materials.DEFAULT).to_dict())
        for k in ("conductivity", "alpha", "cp"):
            v = float(st.material.get({"conductivity": "k_wmk", "alpha": "alpha", "cp": "cp"}[k]) or 0)
            if v > 0:
                setattr(st, k, v)
        if ws.tess is not None and len(getattr(ws.tess, "interfaces", [])):
            sm.sync_connections(st, ws.tess.interfaces)
        t = ws.tess
        f = t.find_face
        top, bot = f([0, 0, 40]), f([0, 0, 0])
        st.fixtures, st.loads, st.contact_pairs = [], [], []
        st.crack, st.ortho, st.hyper, st.fsi = {}, {}, {}, {}
        st.mesh_size, st.element, st.adaptive, st.quadratic = 0.0, "tet", False, True
        typ = st.type
        if typ in ("manufacturing", "fullwave", "mag3d"):       # their own solver lists: both solvers run
            if typ == "manufacturing":                          # the bar cast in one piece, cooled by the air around it
                al = materials.get("Aluminum 6061-T6").to_dict()
                st.material, st.conductivity, st.cp = al, float(al["k_wmk"]), float(al["cp"])
                st.mfg = {"process": "casting", "t_pour": 700.0, "t_mould": 20.0,
                          "cast_bodies": [int(b_) for b_ in t.bodies]}
                st.transient, st.t_end, st.n_steps, st.t_init = True, 5.0, 10, 20.0
                st.loads = [sm.Load("convection", [top, bot], 1000.0, value2=20.0)]
            elif typ == "fullwave":                             # the box as a closed cavity: its first resonance
                st.fw = {"mode": "interior", "eigen": True, "n_modes": 1, "f_start": 15e9, "f_end": 16e9,
                         "n_freq": 1, "epw": 6}
            else:                                               # the box as a magnet along z
                st.mag3d = {"bodies": {str(int(b_)): {"kind": "magnet", "Br": 1.2, "mu_r": 1.05, "dir": [0, 0, 1]}
                                       for b_ in t.bodies}, "order": 1}
            ws.disabled = set()
            ws._changed()
            return
        if typ in ("static", "buckling", "nonlinear", "fatigue", "creep", "dynamic", "harmonic", "piezo",
                   "thermal_stress", "frequency", "shock"):
            st.fixtures = [sm.Fixture("fixed", [bot])]
        if typ in ("static", "nonlinear", "fatigue", "creep", "dynamic", "harmonic"):
            st.loads = [sm.Load("force", [top], 100.0, [0.0, -1.0, 0.0])]
        if typ == "buckling":
            st.loads = [sm.Load("force", [top], 1000.0, [0.0, 0.0, -1.0])]
        if typ == "nonlinear":
            st.increments = 4
        if typ == "creep":
            st.creep_A, st.creep_n, st.creep_m, st.creep_hours = 1e-16, 4.0, 0.0, 10.0
        if typ == "dynamic":
            st.t_end, st.n_steps = 0.002, 20
        if typ == "harmonic":
            st.f_start, st.f_end, st.n_freq, st.dyn_probe = 10.0, 2000.0, 20, None
        if typ == "shock":
            st.rs_table, st.rs_three, st.rs_modes = [[10.0, 1.0], [2000.0, 1.0]], False, 0
        if typ == "thermal":
            st.transient = False
            st.loads = [sm.Load("temperature", [bot], 100.0), sm.Load("convection", [top], 10.0, value2=20.0)]
        if typ == "electric":
            st.loads = [sm.Load("voltage", [bot], 0.0), sm.Load("voltage", [top], 1.0)]
        if typ == "piezo":
            st.loads = [sm.Load("voltage", [bot], 0.0), sm.Load("voltage", [top], 10.0)]
        if typ == "acoustic":
            st.fixtures = [sm.Fixture("open", [top])]
        if typ == "vibroacoustic":
            st.sound_speed, st.fluid_density, st.n_modes = 343.0, 1.204, 2
            if ws.geometry.get("enclose"):
                # the abuse above made a fluid sphere around the box: the steel box radiates, pushed on its top face
                st.vibro = {"enclose": True}
                st.loads = [sm.Load("force", [top], 1.0, [0.0, 0.0, 1.0])]
                st.f_start = st.f_end = 500.0
                st.n_freq = 1
                st.probe = [float(x) for x in t.face_centroid(top) + [0.0, 0.0, 5.0]]
            else:                                   # the box as an air cavity closed by a steel plate on top (C9)
                st.vibro = {"fluid_bodies": [int(b_) for b_ in t.bodies],
                            "plates": [{"faces": [top], "thickness": 1.0, "edge": "simply", "refine": 1}]}
        if typ == "acoustic_harm":
            st.loads = [sm.Load("velocity", [bot], 0.001)]
            st.probe, st.f_start, st.f_end, st.n_freq = [0.0, 0.0, 20.0], 100.0, 2000.0, 4
        if typ == "thermal_stress":
            st.loads = [sm.Load("temperature", [top], 80.0), sm.Load("convection", [bot], 10.0, value2=20.0)]
        if key == "prestress_frequency":
            st.prestress = True
            st.loads = [sm.Load("force", [top], 100.0, [0.0, 0.0, -1.0])]
        if key == "composite":
            from solverstudio.gui.structural_ws import CompositePanel
            p = CompositePanel(ws)
            p.on.setChecked(True)
            p.preset.setCurrentIndex(1)
            p.apply()
            p.deleteLater()
        if typ == "composite_damage":
            # the 10 x 10 x 40 box as a [0/90]s laminate stacked along z, a coupon under Nx (C6)
            from solverstudio.gui.structural_ws import CompositePanel
            p = CompositePanel(ws)
            p.on.setChecked(True)
            p.preset.setCurrentIndex(1)
            for k_, v_ in (("Xt", 1500.0), ("Xc", 900.0), ("Yt", 27.0), ("Yc", 200.0), ("S12", 80.0)):
                p.sw[k_].setValue(v_)
            for wd, v_ in zip(p.d1, (1, 0, 0)):
                wd.setValue(v_)
            for wd, v_ in zip(p.d2, (0, 1, 0)):
                wd.setValue(v_)
            p.layup.setPlainText("10 0\n10 90\n10 90\n10 0")
            p.apply()
            p.deleteLater()
            st.damage = {"method": "discount", "criterion": "hashin", "control": "coupon", "N": [100.0, 0.0, 0.0]}
            st.fixtures, st.loads = [], []
        if typ == "contact":
            b1, b2 = sorted({int(b) for b in t.face_body[:, 1]})
            fb = lambda q, b: t.find_face(q, body=b)  # noqa: E731
            st.contact_pairs = [{"slave": [fb([0, 0, 10], b2)], "master": [fb([0, 0, 10], b1)]}]
            st.fixtures = [sm.Fixture("fix_z", [fb([0, 0, 0], b1)]),
                           sm.Fixture("fix_x", [fb([-5, 0, 5], b1), fb([-5, 0, 15], b2)]),
                           sm.Fixture("fix_y", [fb([0, -5, 5], b1), fb([0, -5, 15], b2)])]
            st.loads = [sm.Load("pressure", [fb([0, 0, 20], b2)], 10.0)]
        # one or two quick Windows solvers: this tests the window, not the solvers (they have their benchmarks)
        names = ssol.available_for(sm.effective_study(st, ws.geometry)[0])
        quick = [n for n in ("scikit-fem", "Elmer", "Kratos") if n in names][:2] or names[:1]
        ws.disabled = {n for n in ssol.ADAPTERS if n not in quick}
        ws._changed()

    def param_ready(ws, key):
        p = ws.spec.defaults()
        quick = {"rotor": {"elements": 8}, "combustion": {"flame_speed": 0}, "radiation": {
            "particles": 2000, "n_particles": 2000}, "sph": {"dx": 0.1, "tf": 0.05, "out_dt": 0.01},
                 "magnet": {"level": 1}}
        p.update({k: v for k, v in quick.get(key, {}).items() if k in p})
        ws.p = p
        slow = {"antenna": {"Meep", "openEMS"}, "rf_wall": set()}
        ws.disabled = set(slow.get(key, set()))
        ws._changed()

    def ready_for_run(kind, win, key):
        if kind == "struct":
            struct_ready(win, key)
        elif kind in ("param", "sph"):
            param_ready(win, key)
        elif type(win).__name__ == "Sph3dWorkspace":          # (Run All's kind of it is "dem" too)
            from solverstudio.gui import sph3d_ws as s3
            win.study.bodies = {}                               # the roles the example starts with (the abuse of the
            s3.default_roles(win.study, win.tess)               # Bodies panel left others), a short time
            win.study.dp, win.study.t_end, win.study.out_dt = 10.0, 0.1, 0.02
            win._panel_done(True)
        elif kind == "dem":
            from solverstudio.modules.dem import model as dm
            old = win.study
            rho, E, nu, e, mu = dm.MATERIALS["Glass beads"]
            win.study = dm.DemStudy(name=old.name, geometry=old.geometry, count=60, diameter_mm=3.0, density=rho,
                                    young=E, poisson=nu, restitution=e, friction=mu, end_time=0.05, frames=5)
            win._panel_done(True)
        elif kind == "illum":
            from solverstudio.modules.optics import illum_example as EX
            st = win.study
            st.sources, st.mirrors, st.diffuse, st.lenses, st.targets = [], [], [], [], []
            st.polarized = st.colour = False
            EX.apply(st, win.tess)                              # the example's set-up again
            st.rays, st.cells, st.seed = 20000, 20, 1
            win._panel_done(True)
        elif kind == "flow":
            win.dirty = False
            win.load_example("pipe")                            # the example again, then coarse and short
            pump(until=lambda: win.tess is not None and win.study.boundaries, limit_s=300)
            win.study.mesh.level = 1
            win.study.solve.max_iterations = 40
            win.dirty = False
        elif kind == "impact":
            win.dirty = False
            win.load_example("drop")
            pump(until=lambda: win.tess is not None and win.study.bodies, limit_s=300)
            pump(0.5)
            win.study.mesh.size_mm = 8.0
            win.study.drop.time_after_impact_ms = 0.2
            win.mesh = None
            win.dirty = False

    def start_run(kind, win):
        if kind in ("flow", "impact"):
            win.run_study()
        else:
            win.run()

    # ------------------------------------------------------------------ creating each study the way the user does
    from flowstudio.gui import main as fm
    from impactstudio.gui import main as im

    def create(key):
        before = w.tabs.currentWidget()
        if key == "contact":
            from solverstudio.gui import structural_ws as sw
            from solverstudio.core import materials
            geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
                {"kind": "box", "p0": [-5, -5, 0], "size": [10, 10, 10]},
                {"kind": "box", "p0": [-5, -5, 10], "size": [10, 10, 10]}]}}
            st = sm.StructStudy(name="Contact 1", type="contact", material=materials.get(materials.DEFAULT).to_dict())
            ws = sw.StructuralWorkspace(st, geo, w._unique_workdir(st.name))
            w._add(ws, st.name, "contact")
        elif key in STRUCT:
            w._new_structural(STRUCT[key], prestress=(key == "prestress_frequency"))
        elif key == "impact":
            im.MainWindow._welcome = lambda self: None
            win = im.MainWindow()
            win.setWindowFlags(Qt.Widget)
            win.load_example("drop")
            w._add_impact_window(win)
        elif key == "flow":
            win = fm.MainWindow()
            win.setWindowFlags(Qt.Widget)
            win.load_example("pipe")
            w._add_flow_window(win)
        elif key == "dem":
            w._new_dem()
        elif key == "sph3d":
            w._new_sph3d()
        elif key == "illumination":
            w._new_illum()
        elif key == "shell":
            w._new_structural("shell")
        else:
            w._new_param(key)
        tabw = w.tabs.currentWidget()
        if tabw is before or tabw is None:
            raise AssertionError(f"no tab was opened for {key}")
        return tabw, inner(tabw)

    # ------------------------------------------------------------------ the pass
    state["step"] = "start: the window loads the study windows in the background"
    pump(until=lambda: not w._warm.is_alive(), limit_s=180)    # what a user's first seconds give it
    summary = []
    for key in keys:
        c0, p0, s0 = len(crashes), len(beat["pauses"]), counts["steps"]
        t_key = time.time()
        reached = []
        tag = key
        holder = {}
        step(f"[{tag}] create", lambda: holder.update(zip(("tabw", "win"), create(key))))
        if "win" not in holder:
            summary.append((key, counts["steps"] - s0, len(crashes) - c0, 0.0, "not created"))
            continue
        tabw, win = holder["tabw"], holder["win"]
        kind = gm.MainWindow._queue_kind(win)
        if tess_of(win) is None and kind not in ("param", "sph"):
            trigger_all(tag, win, "loading")
            reached.append("loading")
        pump(until=lambda: kind in ("param", "sph") or tess_of(win) is not None, limit_s=300)
        reached.append("ready")
        abuse_panels(tag, win)
        abuse_tree(tag, win)
        trigger_all(tag, win, "ready")
        if not no_run:
            if running(win):                                    # an action of the abuse above started a run
                pump(until=lambda: not running(win), limit_s=limit)
                if running(win):
                    win.stop_run("Stopped by the abuse test")
                    pump(until=lambda: not running(win), limit_s=120)
            step(f"[{tag}] make it runnable", lambda: ready_for_run(kind, win, key))
            step(f"[{tag}] Run", lambda: start_run(kind, win))
            if pump(until=lambda: running(win) or has_results(win), limit_s=60) and running(win):
                reached.append("running")
                trigger_all(tag, win, "running", include_run=True)
                abuse_tree(tag, win, modes=("last",), menus=False, ok=False)
                t0 = time.time()
                pump(until=lambda: not running(win), limit_s=limit)
                if running(win):
                    reached.append(f"stopped after {time.time() - t0:.0f} s")
                    step(f"[{tag}] Stop (time limit)", lambda: win.stop_run("Stopped by the abuse test (time limit)"))
                    pump(until=lambda: not running(win), limit_s=120)
            pump(1.0)
            if has_results(win):
                reached.append("results")
                if results_panel(win) is None and hasattr(win, "show_results"):
                    step(f"[{tag}] Results", lambda: win.show_results())
                trigger_all(tag, win, "results")
                if hasattr(win, "show_results"):
                    step(f"[{tag}] Results again", lambda: win.show_results())
                abuse_results(tag, win)
            else:
                ws_msgs = [m for m in msgs[-5:]]
                reached.append("no results (" + "; ".join(m[1][:80].replace("\n", " ") for m in ws_msgs) + ")")
                if not any(r.startswith("stopped after") for r in reached):
                    # a study that never ran is not a pass (2026-12-23: the granular one had not run for rounds)
                    crashes.append(f"[{tag}] made runnable and run, but no results")
                    print(f"!! [{tag}] made runnable and run, but no results", flush=True)
            if running(win):                                    # e.g. a cross-check still going: stop it
                step(f"[{tag}] Stop the cross-check", lambda: w.stop_current())
                pump(until=lambda: not running(win), limit_s=120)
            # 5. a second run, and the tab closed while it is going
            step(f"[{tag}] make it runnable again", lambda: ready_for_run(kind, win, key))
            step(f"[{tag}] Run (to be closed)", lambda: start_run(kind, win))
            if pump(until=lambda: running(win) or has_results(win), limit_s=60) and running(win):
                pump(2.0)
                run = (getattr(getattr(win, "_guard", None), "run", None) or getattr(getattr(win, "_job", None),
                                                                                      "run", None)
                       or getattr(win, "_run", None))
                procs = run.snapshot() if run is not None else []
                answer["question"] = QMessageBox.Yes
                step(f"[{tag}] close the tab while it runs", lambda: w.close_tab(w.tabs.indexOf(tabw)))
                answer["question"] = QMessageBox.No
                if run is not None:
                    pump(until=lambda: run.wait_stopped(0), limit_s=120)    # the window is watched meanwhile
                left = [p.pid for p in procs if p.is_running()]
                gone = not valid(tabw) or w.tabs.indexOf(tabw) < 0
                if left or not gone:
                    crashes.append(f"[{tag}] closing while running: tab gone {gone}, processes left {left}")
                    print(f"!! [{tag}] closing while running: tab gone {gone}, processes left {left}", flush=True)
                reached.append(f"closed while running ({len(procs)} processes ended)")
        if valid(tabw) and w.tabs.indexOf(tabw) >= 0:
            answer["question"] = QMessageBox.Yes
            step(f"[{tag}] close the tab", lambda: w.close_tab(w.tabs.indexOf(tabw)))
            answer["question"] = QMessageBox.No
        pump(0.5)
        n_crash, n_pause = len(crashes) - c0, len(beat["pauses"]) - p0
        worst = max([g for g, _s in beat["pauses"][p0:]], default=0.0)
        summary.append((key, counts["steps"] - s0, n_crash, worst, ", ".join(reached)))
        print(f"{key:20s} {counts['steps'] - s0:5d} steps  {n_crash} crashes  {n_pause} pauses > 2 s"
              f"{f' (worst {worst:.1f} s)' if n_pause else ''}  {time.time() - t_key:5.0f} s  "
              f"{'PASS' if not n_crash and not n_pause else 'FAIL'}  [{', '.join(reached)}]", flush=True)

    # ------------------------------------------------------------------ the program still answers
    alive = {"t": False}
    QTimer.singleShot(0, lambda: alive.update(t=True))
    pump(until=lambda: alive["t"], limit_s=10)
    end = {}
    step("end: a new study still opens", lambda: end.update(ws=w._new_param("corrosion")))
    answers = alive["t"] and end.get("ws") is not None and w.isVisible()
    hb.stop()
    # the rename abuse gave Flow / Drop-test studies a nonsense name, and those windows keep their results in a folder
    # named after the study: remove the folders this test made that way (nothing else is touched)
    junk = "".join(c if c.isalnum() or c in "-_" else "_" for c in NONSENSE)
    docs = os.path.join(os.path.expanduser("~"), "Documents")
    for root in ("FlowStudio Projects", "ImpactStudio Projects", "SolverStudio Projects"):
        for dirpath, dirnames, _files in os.walk(os.path.join(docs, root)):
            if dirpath.count(os.sep) - os.path.join(docs, root).count(os.sep) > 3:
                dirnames[:] = []
                continue
            for dn in list(dirnames):
                p = os.path.join(dirpath, dn)
                if dn.startswith(junk[:12]) and os.path.getmtime(p) >= T_START - 5:
                    shutil.rmtree(p, ignore_errors=True)
                    dirnames.remove(dn)
    unexpected = [f for f in glob.glob(os.path.join(os.environ["SOLVERSTUDIO_REPORTS"], "report_*.txt"))
                  if "unexpected error" in open(f, encoding="utf-8", errors="replace").readline()]
    print()
    print(f"{sum(s[1] for s in summary)} abuse steps over {len(summary)} study types; {len(crashes)} unhandled "
          f"exceptions; {len(beat['pauses'])} pauses over 2 s; {len(msgs)} messages shown; "
          f"{len(unexpected)} error reports; program answers at the end: {answers}")
    for g, s in sorted(beat["pauses"], reverse=True)[:15]:
        print(f"   pause {g:.2f} s  {s}")
    ok = not crashes and not beat["pauses"] and answers and not unexpected
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    os._exit(0 if ok else 1)


def fill_one_spin(sp, mode):
    if not sp.isEnabled():
        return
    if mode == "zero":
        sp.setValue(0) if isinstance(sp, (QSpinBox, QDoubleSpinBox)) else None
    elif mode == "negative":
        sp.setValue(-1e12 if isinstance(sp, QDoubleSpinBox) else -2 ** 30) if isinstance(
            sp, (QSpinBox, QDoubleSpinBox)) else None
    elif mode == "huge":
        sp.setValue(1e12 if isinstance(sp, QDoubleSpinBox) else 2 ** 30) if isinstance(
            sp, (QSpinBox, QDoubleSpinBox)) else None
    elif mode in ("empty", "text"):
        sp.lineEdit().setText(TEXT[mode])
        sp.interpretText()


def fill(root, mode):
    """Every input of a panel or dialog into one abuse state; returns how many inputs were touched."""
    n = 0
    for sp in root.findChildren(QAbstractSpinBox):
        if sp.isEnabled() and not sp.isReadOnly():
            fill_one_spin(sp, mode)
            n += 1
    for le in root.findChildren(QLineEdit):
        if mode in TEXT and le.isEnabled() and not le.isReadOnly() and \
                not isinstance(le.parent(), (QAbstractSpinBox, QComboBox)):
            le.setText(TEXT[mode])
            n += 1
    for te in root.findChildren(QPlainTextEdit) + root.findChildren(QTextEdit):
        if mode in TEXT and te.isEnabled() and not te.isReadOnly():
            te.setPlainText(TEXT[mode])
            n += 1
    for cb in root.findChildren(QComboBox):
        if not cb.isEnabled() or not cb.count():
            continue
        if mode == "last":
            cb.setCurrentIndex(cb.count() - 1)
        elif mode == "zero":
            cb.setCurrentIndex(0)
        elif mode == "text" and cb.isEditable():
            cb.setEditText(NONSENSE)
        n += 1
    if mode == "last":
        for ck in root.findChildren(QCheckBox):
            if ck.isEnabled():
                ck.setChecked(not ck.isChecked())
                n += 1
        groups = {}
        for rb in root.findChildren(QRadioButton):
            if rb.isEnabled():
                groups[id(rb.parent())] = rb
        for rb in groups.values():
            rb.setChecked(True)
            n += 1
    for tb in root.findChildren(QTableWidget):
        if mode not in TEXT or not tb.isEnabled() or tb.editTriggers() == tb.EditTrigger.NoEditTriggers:
            continue
        for r in range(tb.rowCount()):
            for c in range(tb.columnCount()):
                it = tb.item(r, c)
                if it is None or it.flags() & Qt.ItemIsEditable:
                    tb.setItem(r, c, QTableWidgetItem(TEXT[mode]))
                    n += 1
    for sl in root.findChildren(QSlider):
        if sl.isEnabled() and mode in ("zero", "huge"):
            sl.setValue(sl.minimum() if mode == "zero" else sl.maximum())
            n += 1
    return n


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    main()
