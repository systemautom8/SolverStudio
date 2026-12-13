"""Stop on a flow run of the Windows-native OpenFOAM (close-out C1 + C3, merged 2026-12-13).

With WSL hidden (SOLVERSTUDIO_NO_WSL=1, set here) the pipe example runs on OpenFOAM v2412 for Windows from the
Windows solver pack, one program after another. The test waits until one of those programs is running as a child of
this process, presses Stop as the user does (Study > Stop This Study's Run), and checks:

S1 the native OpenFOAM program was found running (else the test proves nothing - SKIPPED without the pack)
S2 Stop ended it, and no OpenFOAM program of this process is left
S3 the study is marked "stopped", the window answers, and no next OpenFOAM program starts afterwards
S4 a process this test started outside the run is still alive (Stop ends only the run's own processes)
    python tests/check_stop_native_flow.py
"""
import os
import subprocess
import sys
import time

os.environ["SOLVERSTUDIO_NO_WSL"] = "1"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import psutil  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from flowstudio import foam  # noqa: E402
from flowstudio.gui import main as gm  # noqa: E402

FOAM = {"surfacefeatureextract.exe", "blockmesh.exe", "snappyhexmesh.exe", "checkmesh.exe", "potentialfoam.exe",
        "simplefoam.exe", "foamtovtk.exe"}
LONG = {"snappyhexmesh.exe", "simplefoam.exe"}   # seconds to minutes each on the pipe
results = []


def check(name, ok, detail=""):
    results.append(ok)
    print(f"{name}: {detail}  {'PASS' if ok else 'FAIL'}", flush=True)


def foam_children():
    out = []
    for p in psutil.Process(os.getpid()).children(recursive=True):
        try:
            if p.name().lower() in FOAM:
                out.append(p)
        except psutil.NoSuchProcess:
            pass
    return out


def pump(app, seconds):
    t0 = time.time()
    while time.time() - t0 < seconds:
        app.processEvents()
        time.sleep(0.05)


def main():
    inst = foam.find_install()
    if not inst or not inst.get("native"):
        print("SKIPPED: the Windows solver pack's OpenFOAM was not found")
        return 0
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, a[2] if len(a) > 2 else a)),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Yes)
    bystander = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(600)"],
                                 creationflags=subprocess.CREATE_NO_WINDOW)
    w = gm.MainWindow()
    w.resize(1200, 800)
    w.show()
    w.load_example("pipe")
    t0 = time.time()
    while not (w.tess is not None and len(w.study.boundaries) == 2) and time.time() - t0 < 300:
        pump(app, 0.2)
    w.run_study()
    running, t0 = [], time.time()
    while time.time() - t0 < 600:               # until one of the long programs runs (a short one, e.g.
        pump(app, 0.5)                          # surfaceFeatureExtract, would end by itself and prove nothing)
        running = [p for p in foam_children() if p.name().lower() in LONG]
        if running or not w.is_running():
            break
    names = [p.name() for p in running]
    check("S1 a native OpenFOAM program of this run is running", bool(running), f"{names}, {time.time() - t0:.0f} s")
    if not running:
        print("messages:", msgs)
        bystander.kill()
        return 1
    pids = [p.pid for p in running]
    pump(app, 1.0)
    alive = [pid for pid in pids if psutil.pid_exists(pid)]
    check("S1b it is still running just before Stop", alive == pids, f"{alive}")
    t_stop = time.time()
    w.stop_run()
    t0 = time.time()
    while w.is_running() and time.time() - t0 < 120:
        pump(app, 0.2)
    gone = [pid for pid in pids if not psutil.pid_exists(pid)]
    pump(app, 5.0)                               # nothing new may start after Stop
    left = [p.name() for p in foam_children()]
    check("S2 Stop ended the OpenFOAM program, none left", len(gone) == len(pids) and not left,
          f"stopped {names} in {time.time() - t_stop:.1f} s; left {left}")
    status = getattr(w, "run_status", None)
    t_ans = time.time()
    app.processEvents()
    check("S3 study marked stopped, window answers, no program started after Stop",
          status == "stopped" and not w.is_running() and time.time() - t_ans < 1.0 and not left,
          f"run_status {status!r}, running {w.is_running()}")
    check("S4 a process outside the run is still alive", bystander.poll() is None)
    bystander.kill()
    w.dirty = False
    w.close()
    print("ALL PASS" if all(results) else "SOME FAIL")
    return 0 if all(results) else 1


if __name__ == "__main__":
    sys.exit(main())
