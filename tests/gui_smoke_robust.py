"""GUI smoke: the robust-GUI features (close-out C3), through the real main window.

R1 An exception in a slot: one report (traceback, version, studies, log lines) in the reports folder; the user sees
   only "Something went wrong in <action>; your studies are safe; a report was saved to <path>" - no traceback; the
   program keeps running.
R2 The same for an exception in a background thread (shown from the window's thread).
R3 A failed run is told in plain words (no traceback lines), the full text goes into a report.
R4 Stop in the run dialog of a structural study while CalculiX / FEniCSx run in WSL: the study shows "stopped" at
   once, every process of the run (Windows tree and the Linux processes with the run's tag) is ended, a process of
   the same kind started outside the run is untouched; the study then runs to the end and is VERIFIED.
R5 A solver that hangs (a silent, idle child; hang limit set to 6 s for the test) is stopped by the watchdog and the
   study is marked failed with the reason; the window keeps working.
R6 Autosave + recovery: a structural, a parametric, a Flow and a Drop-test study are autosaved; a session that did not
   end cleanly is offered back in a new window and every set-up comes back identical; a clean exit leaves no files.
R7 Run All, then Study > Stop All Runs: the running study is stopped, the next is listed "not run", no pop-up.
R8 Closing a tab while its study runs: asked, then the run is stopped (its processes ended) and the tab closed.
Throughout: no unhandled exception except the deliberate ones, no pause of the window over 2 s.
    python tests/gui_smoke_robust.py
"""
import glob
import json
import os
import shutil
import subprocess
import sys
import threading
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_robust")
shutil.rmtree(OUT, ignore_errors=True)
os.makedirs(OUT, exist_ok=True)
os.environ["SOLVERSTUDIO_REPORTS"] = os.path.join(OUT, "reports")
os.environ["SOLVERSTUDIO_RECOVERY"] = os.path.join(OUT, "recovery")

import psutil  # noqa: E402
from PySide6.QtCore import Qt, QTimer  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QPushButton, QPlainTextEdit  # noqa: E402

from solverstudio.core import runctl, materials  # noqa: E402
from solverstudio.gui import main as gm, structural_ws as sw, crash, recovery  # noqa: E402
from solverstudio.modules.structural import model as sm, solvers  # noqa: E402


class Deliberate(Exception):
    """The test's own errors (R1, R2)."""


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs, ok, crashes = [], True, []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(
            lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a))), QMessageBox.Ok)[1]))
    answer = {"q": QMessageBox.Yes}
    setattr(QMessageBox, "question", staticmethod(lambda *a, **k: answer["q"]))
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    t0 = time.time()
    while w._warm.is_alive() and time.time() - t0 < 180:     # the study windows load in the background at start
        app.processEvents()
        time.sleep(0.02)
    crash.install(w, app)
    app_hook = sys.excepthook

    def hook(t, v, tb):                        # record and print every unhandled exception, then the app's hook
        if not issubclass(t, Deliberate):
            crashes.append(f"{t.__name__}: {v}")
            print(f"!! unhandled {t.__name__}: {v}", flush=True)
        app_hook(t, v, tb)
    sys.excepthook = hook
    th_hook = __import__("threading").excepthook

    def thook(a):
        if not issubclass(a.exc_type, Deliberate):
            crashes.append(f"[thread] {a.exc_type.__name__}: {a.exc_value}")
            print(f"!! unhandled in a thread {a.exc_type.__name__}: {a.exc_value}", flush=True)
        th_hook(a)
    threading.excepthook = thook
    beat = {"last": time.perf_counter(), "worst": 0.0, "where": "", "step": "start"}

    def tick():
        now = time.perf_counter()
        gap = now - beat["last"]
        if gap > beat["worst"]:
            beat["worst"], beat["where"] = gap, beat["step"]
        beat["last"] = now
    hb = QTimer()
    hb.setInterval(50)
    hb.timeout.connect(tick)
    hb.start()
    import faulthandler
    trace = open(os.path.join(OUT, "stall.log"), "w", encoding="utf-8")

    def stall_watch():
        """During a pause (no heartbeat for 1.5 s): every thread's stack into stall.log, once per pause - what the
        window's thread is doing, and what holds it up."""
        dumped = None
        while True:
            time.sleep(0.25)
            last = beat["last"]
            if time.perf_counter() - last > 1.5 and dumped != last:
                dumped = last
                try:
                    trace.write(f"--- {time.strftime('%H:%M:%S')} the window has not answered for 1.5 s during "
                                f"{beat['step']}; every thread:\n")
                    trace.flush()
                    faulthandler.dump_traceback(file=trace, all_threads=True)
                    trace.write("---\n")
                    trace.flush()
                except Exception:  # noqa: BLE001
                    pass
    threading.Thread(target=stall_watch, name="stall watch", daemon=True).start()

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{'PASS' if good else 'FAIL'}  {name}" + (f"  ({text})" if text else ""), flush=True)

    from PySide6.QtCore import QEvent

    def pump(seconds=0.3, until=None, limit=600):
        t0 = time.time()
        while time.time() - t0 < limit:
            app.processEvents()
            app.sendPostedEvents(None, QEvent.DeferredDelete)    # as the program's event loop does (deleteLater)
            if until is not None and until():
                return True
            if until is None and time.time() - t0 >= seconds:
                return True
            time.sleep(0.02)
        return False

    def reports():
        return sorted(glob.glob(os.path.join(os.environ["SOLVERSTUDIO_REPORTS"], "report_*.txt")))

    # ------------------------------------------------------------------ R1 exception in a slot
    beat["step"] = "R1"
    n0 = len(reports())
    crash.set_action("Results")

    def boom():
        raise Deliberate("deliberate error in a slot")
    QTimer.singleShot(0, boom)
    pump(until=lambda: any("Something went wrong" in m[1] for m in msgs), limit=10)
    rs = reports()
    m1 = [m for m in msgs if "Something went wrong" in m[1]]
    txt = open(rs[-1], encoding="utf-8").read() if len(rs) > n0 else ""
    check("R1 one report with the traceback, version and log", len(rs) == n0 + 1 and "Traceback" in txt and
          "Deliberate" in txt and "SolverStudio" in txt.splitlines()[0], rs[-1] if rs else "no report")
    check("R1 plain message, no traceback", bool(m1) and m1[0][1].startswith("Something went wrong in Results;") and
          "your studies are safe" in m1[0][1] and rs[-1] in m1[0][1] and "Traceback" not in m1[0][1] and
          'File "' not in m1[0][1], m1[0][1] if m1 else "none")
    check("R1 the program keeps running", w.isVisible() and pump(0.3))
    msgs.clear()

    # ------------------------------------------------------------------ R2 exception in a thread
    beat["step"] = "R2"
    n0 = len(reports())

    def boom_thread():
        raise Deliberate("deliberate error in a thread")
    threading.Thread(target=boom_thread, name="test thread").start()
    pump(until=lambda: any("Something went wrong" in m[1] for m in msgs), limit=10)
    rs = reports()
    m2 = [m for m in msgs if "Something went wrong" in m[1]]
    check("R2 thread: report and plain message", len(rs) == n0 + 1 and bool(m2) and "Traceback" not in m2[0][1] and
          "test thread" in open(rs[-1], encoding="utf-8").read(), m2[0][1][:120] if m2 else "none")
    msgs.clear()

    # ------------------------------------------------------------------ R3 a failed run in plain words
    beat["step"] = "R3"
    fail_text = ("run_skfem failed:\nTraceback (most recent call last):\n  File \"C:\\x\\run_skfem.py\", line 12, in "
                 "<module>\n    main()\n    ^^^^^^\nValueError: the mesh has no elements\n\nTraceback (most recent "
                 "call last):\n  File \"C:\\x\\common.py\", line 5, in run_child\n    raise RuntimeError(x)\n"
                 "RuntimeError: run_skfem failed")
    reason, path = crash.run_failed(w, "Static R3", fail_text)
    m3 = [m for m in msgs if "Static R3" in m[1]]
    check("R3 plain reason", [x for x in reason.splitlines() if x.strip()] ==
          ["run_skfem failed:", "ValueError: the mesh has no elements", "RuntimeError: run_skfem failed"], repr(reason))
    check("R3 message without traceback, report with it", bool(m3) and "Traceback" not in m3[0][1] and 'File "' not in
          m3[0][1] and path in m3[0][1] and "Traceback" in open(path, encoding="utf-8").read())
    msgs.clear()

    # ------------------------------------------------------------------ structural studies
    steel = materials.get(materials.DEFAULT).to_dict()
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 60}, "scale_to_mm": 1.0}

    def struct(name):
        st = sm.StructStudy(name=name, type="static", material=steel)
        ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, name.replace(" ", "_")))
        w._add(ws, name, "load")
        pump(until=lambda: ws.tess is not None, limit=300)
        f = ws.tess.find_face
        st.fixtures.append(sm.Fixture("fixed", [f([0, 0, 0])]))
        st.loads.append(sm.Load("force", [f([0, 0, 60])], 100.0, [0, -1, 0]))
        ws._changed()
        return ws

    def results_label(ws):
        root = ws.tree.topLevelItem(0)
        return next((root.child(k).text(0) for k in range(root.childCount())
                     if root.child(k).text(0).startswith("Results")), "")

    def log_text(ws):
        d = ws._dlg
        if d is None:
            return ""
        return "\n".join(e.toPlainText() for e in d.findChildren(QPlainTextEdit))

    def wsl_tagged(run):
        """The run's Linux processes (asked in a thread: the window - and its heartbeat - go on meanwhile)."""
        found, over = [], []

        def ask():
            try:
                for d in runctl.distros_of(run.tag) | run.distros:
                    r = subprocess.run(runctl._wsl_cmd(
                        d, "for p in /proc/[0-9]*; do tr '\\0' '\\n' < $p/environ 2>/dev/null "
                           f"| grep -qx '{runctl.WSL_TAG}={run.tag}' && echo $p; done"),
                        capture_output=True, text=True, creationflags=runctl.NOWIN)
                    found.extend(r.stdout.split())
            finally:
                over.append(1)
        threading.Thread(target=ask, name="test: wsl processes", daemon=True).start()
        pump(until=lambda: bool(over), limit=120)
        return found

    # ------------------------------------------------------------------ R4 Stop while WSL solvers run
    beat["step"] = "R4 set-up"
    ws4 = struct("Robust stop")
    beat["step"] = "R4 run"
    outside = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(120)"], creationflags=runctl.NOWIN)
    ws4.run()
    g = ws4._guard
    run = g.run if g is not None else None
    # Linux processes exist only when CalculiX / FEniCSx run in WSL; with the Windows solver pack (close-out C1) they
    # run on Windows and the Windows-tree check covers them (check_runctl R3 covers Stop of tagged WSL processes).
    from solverstudio.core import native as _native
    from solverstudio.modules.structural import run_fenicsx as _rfx
    _avail = solvers.available_for(ws4.study)
    wsl_solver = (("CalculiX" in _avail and not _native.has("calculix")) or
                  ("FEniCSx" in _avail and not _rfx.use_native()))
    if not wsl_solver:
        print("NOTE  R4 Linux-process check not applicable: CalculiX and FEniCSx run on Windows (solver pack)")
    target = "Solving with CalculiX" if "CalculiX" in solvers.available_for(ws4.study) else "Solving with"
    pump(until=lambda: target in log_text(ws4) or not ws4.is_running(), limit=600)
    pump(3.0)
    seen_wsl = wsl_tagged(run) if (run is not None and wsl_solver) else []
    procs = run.snapshot() if run is not None else []
    beat["step"] = "R4 stop"
    stop = next((b for b in (ws4._dlg.findChildren(QPushButton) if ws4._dlg else []) if "Stop" in b.text()), None)
    t_click = time.perf_counter()
    if stop is not None:
        stop.click()
    pump(until=lambda: ws4.run_status == "stopped", limit=5)
    t_stop = time.perf_counter() - t_click
    check("R4 the study shows stopped at once", ws4.run_status == "stopped" and "stopped" in results_label(ws4) and
          not ws4.is_running() and t_stop < 2.0, f"{results_label(ws4)}, {t_stop:.2f} s")
    if run is not None:
        pump(until=lambda: run.wait_stopped(0), limit=120)   # (not a blocking wait: the window is watched)
    left = [p.pid for p in procs if p.is_running()]
    check("R4 every Windows process of the run ended", bool(procs) and not left, f"{len(procs)} processes, left {left}")
    if wsl_solver:
        check("R4 the run's Linux processes were seen, and are ended", bool(seen_wsl) and not wsl_tagged(run),
              f"seen {len(seen_wsl)}")
    check("R4 a process outside the run is untouched", outside.poll() is None)
    outside.kill()
    check("R4 no pop-up for a stop", not [m for m in msgs if m[0] == "warning"], str(msgs)[:200])
    beat["step"] = "R4 rerun"
    ws4.run()
    pump(until=lambda: not ws4.is_running(), limit=1800)
    check("R4 the study runs again to the end and is VERIFIED", ws4.verdict is not None and ws4.verdict[0] == "verified",
          str(ws4.verdict[:2] if ws4.verdict else None))
    if ws4._dlg is not None:
        ws4._dlg.close()
    msgs.clear()

    # ------------------------------------------------------------------ R5 a hung solver
    beat["step"] = "R5"
    ws5 = struct("Robust hang")
    old_limits = dict(runctl.HANG_LIMITS)
    for k in runctl.HANG_LIMITS:
        runctl.HANG_LIMITS[k] = 6.0
    runctl.WATCH_EVERY = 1.0
    real_run = solvers.run

    def silent(name, study, mesh, workdir, log=None):
        if study.name == "Robust hang":
            runctl.run([sys.executable, "-c", "import time; time.sleep(600)"], capture_output=True)
        return real_run(name, study, mesh, workdir, log=log)
    solvers.run = silent
    ws5.run()
    t0 = time.time()
    pump(until=lambda: not ws5.is_running(), limit=120)
    solvers.run = real_run
    runctl.HANG_LIMITS.clear()
    runctl.HANG_LIMITS.update(old_limits)
    runctl.WATCH_EVERY = 5.0
    m5 = [m for m in msgs if "Robust hang" in m[1]]
    check("R5 the hung solver was stopped and the study marked failed with the reason",
          ws5.run_status == "failed" and "run failed" in results_label(ws5) and bool(m5) and "no sign of life" in m5[0][1]
          and "Traceback" not in m5[0][1], f"{time.time() - t0:.0f} s, {m5[0][1][:160] if m5 else 'no message'}")
    msgs.clear()

    # ------------------------------------------------------------------ R7 Run All, then Stop All Runs
    beat["step"] = "R7"
    ws7a, ws7b = struct("Robust queue A"), struct("Robust queue B")
    w.run_all(show_summary=False)
    pump(until=lambda: ws4.is_running() or ws7a.is_running(), limit=60)
    pump(4.0)
    w.stop_all()
    pump(until=lambda: w._queue is None, limit=120)
    rows = {r[0]: r for r in w.queue_rows}
    print("    " + "\n    ".join(f"{r[0]:16s} {r[1]:12s} {r[2][:70]}" for r in w.queue_rows))
    check("R7 the running study stopped, the rest not run", any(r[1] == "stopped" for r in w.queue_rows) and
          any(r[1] == "not run" and "Run All was stopped" in r[2] for r in w.queue_rows) and
          not any(x.is_running() for x in (ws4, ws5, ws7a, ws7b)), str(list(rows))[:200])
    check("R7 no pop-ups", not [m for m in msgs if m[0] != "information"], str(msgs)[:200])
    msgs.clear()

    # ------------------------------------------------------------------ R8 closing a tab while it runs
    beat["step"] = "R8"
    ws7b.run()
    pump(until=lambda: "Solving with" in log_text(ws7b), limit=300)
    run8 = ws7b._guard.run if ws7b._guard is not None else None
    procs8 = run8.snapshot() if run8 is not None else []
    n_tabs = w.tabs.count()
    answer["q"] = QMessageBox.Yes
    w.close_tab(w.tabs.indexOf(ws7b))
    pump(1.0)
    if run8 is not None:
        pump(until=lambda: run8.wait_stopped(0), limit=120)
    check("R8 asked, stopped and closed", w.tabs.count() == n_tabs - 1 and run8 is not None and run8.stopped and
          not [p.pid for p in procs8 if p.is_running()], f"{len(procs8)} processes")

    # ------------------------------------------------------------------ R6 autosave and recovery
    beat["step"] = "R6"
    rec = recovery.Recovery()
    w.enable_recovery(rec)
    beat["step"] = "R6 new rotor study"
    ws6p = w._new_param("rotor")
    ws6p.p[next(k for k in ws6p.p if isinstance(ws6p.p[k], float))] *= 1.5
    pump(0.3)
    from flowstudio.gui import main as fm
    from impactstudio.gui import main as im
    beat["step"] = "R6 new flow window"
    fw = fm.MainWindow()
    fw.setWindowFlags(Qt.Widget)
    fw.dirty = False
    pump(0.3)
    beat["step"] = "R6 flow example"
    fw.load_example("pipe")
    w._add_flow_window(fw)
    pump(0.3)
    beat["step"] = "R6 new impact window"
    im.MainWindow._welcome = lambda self: None
    iw = im.MainWindow()
    iw.setWindowFlags(Qt.Widget)
    iw.dirty = False
    pump(0.3)
    beat["step"] = "R6 impact example"
    iw.load_example("drop")
    w._add_impact_window(iw)
    pump(until=lambda: fw.tess is not None and iw.tess is not None, limit=300)
    beat["step"] = "R6 autosave"
    w.autosave()
    files = sorted(glob.glob(os.path.join(rec.dir, "study_*.json")))
    check("R6 every open study autosaved", len(files) == w.tabs.count(), f"{len(files)} files, {w.tabs.count()} tabs")
    before = {json.load(open(f, encoding="utf-8"))["title"]: json.load(open(f, encoding="utf-8")) for f in files}
    # the program 'crashes': its session folder stays behind under a process id that is not running
    dead = 4_000_000
    while psutil.pid_exists(dead):
        dead += 1
    ghost = os.path.join(rec.root, f"{dead}-1")
    shutil.copytree(rec.dir, ghost)
    beat["step"] = "R6 second window"
    w2 = gm.MainWindow()
    w2.resize(1400, 850)
    w2.show()
    pump(0.3)
    beat["step"] = "R6 restore"
    rec2 = recovery.Recovery()
    offered = []
    n = rec2.offer(w2, ask=lambda lines: offered.extend(lines) or True)
    pump(until=lambda: all(getattr(getattr(w2.tabs.widget(i), "inner", w2.tabs.widget(i)), "tess", 1) is not None
                           for i in range(w2.tabs.count())), limit=300)
    check("R6 only the dead session was offered (not the running one)", len(offered) == len(before) and n == len(before),
          f"{len(offered)} offered, {n} restored")
    after = {}
    for i in range(w2.tabs.count()):
        ws = getattr(w2.tabs.widget(i), "inner", w2.tabs.widget(i))
        r = recovery.to_record(ws, w2.tabs.tabText(i))
        if r is not None:
            after[r["title"]] = r
    same = [t for t in before if t in after and
            json.dumps({k: v for k, v in before[t].items() if k not in ("order", "workdir")}, sort_keys=True,
                       default=str) ==
            json.dumps({k: v for k, v in after[t].items() if k not in ("order", "workdir")}, sort_keys=True,
                       default=str)]
    check("R6 every set-up came back identical", len(same) == len(before), f"{sorted(before)} vs {sorted(after)}")
    check("R6 the dead session's folder is gone", not os.path.exists(ghost))
    rec2.clean_exit()
    rec.clean_exit()
    check("R6 a clean exit leaves no recovery files", not os.path.exists(rec2.dir) and not os.path.exists(rec.dir))
    w2.close()

    # ------------------------------------------------------------------ throughout
    hb.stop()
    check("no unhandled exception (besides the deliberate ones)", not crashes, str(crashes)[:300])
    check("no pause of the window over 2 s", beat["worst"] < 2.0, f"longest {beat['worst']:.2f} s in {beat['where']}")
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
