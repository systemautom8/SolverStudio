"""GUI smoke: Help > Install the Windows solver pack (2026-12-14), as a dry run (nothing downloaded):
W1 the Help menu has the item
W2 the builder runs as a child process of the run (core/packbuild --dry-run), its lines reach the log window, it ends
   'done', and no pack folder is written
W3 packaging/build_windows_pack.py (the old command) still runs the same builder
W4 (2026-12-14, B7) the full build lists Julia + BattMo.jl as a step; adding BattMo alone to an installed pack
   (only="battmo") runs packbuild --only battmo in place, as a dry run: one step, no 7-Zip needed, nothing written"""
import os
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append(_fn), QMessageBox.Ok)[1]))
    from solverstudio.gui import main as gm
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    w = gm.MainWindow()
    w.show()
    items = [a.text() for m in w.menuBar().actions() for a in m.menu().actions()] if w.menuBar() else []
    check("W1 Help menu item", any("Install the Windows solver pack" in t for t in items),
          str([t for t in items if "pack" in t.lower()]))
    dest = os.path.join(tempfile.mkdtemp(prefix="ss_wpack_"), "native")
    out = {}
    dlg = w.windows_pack(dest=dest, dry_run=True, done=lambda s, m: out.update(status=s, msg=m))
    t0 = time.time()
    while "status" not in out and time.time() - t0 < 120:
        app.processEvents()
        time.sleep(0.05)
    for _ in range(10):
        app.processEvents()
    log = dlg.findChildren(__import__("PySide6.QtWidgets", fromlist=["QPlainTextEdit"]).QPlainTextEdit)[0].toPlainText()
    check("W2 dry run through run control: steps logged, done, nothing written",
          out.get("status") == "done" and "step 1/" in log and "7-Zip" in log and not os.path.exists(dest),
          f"status {out.get('status')}, {log.count('step ')} steps logged")
    p = subprocess.run([sys.executable, os.path.join(ROOT, "packaging", "build_windows_pack.py"), dest, "--dry-run"],
                       capture_output=True, text=True, timeout=120)
    check("W3 the old command still runs the builder", p.returncode == 0 and "dry run" in p.stdout,
          p.stdout.strip().splitlines()[-1] if p.stdout.strip() else p.stderr[-200:])
    # W4: BattMo in the full build, and added alone to an installed pack (in place)
    full_lists = "BattMo.jl" in log and "Julia" in log
    out4 = {}
    dlg4 = w.windows_pack(dest=dest, dry_run=True, done=lambda s, m: out4.update(status=s, msg=m), only="battmo")
    t0 = time.time()
    while "status" not in out4 and time.time() - t0 < 120:
        app.processEvents()
        time.sleep(0.05)
    for _ in range(10):
        app.processEvents()
    log4 = dlg4.findChildren(__import__("PySide6.QtWidgets", fromlist=["QPlainTextEdit"]).QPlainTextEdit)[0].toPlainText()
    check("W4 BattMo: a step of the full build; added alone in place (--only battmo): one step, no 7-Zip, nothing "
          "written", full_lists and out4.get("status") == "done" and "step 1/1: Julia" in log4 and "BattMo" in log4
          and "7-Zip" not in log4 and not os.path.exists(dest) and not os.path.exists(dest + ".new"),
          f"full build lists BattMo: {full_lists}; status {out4.get('status')}; {log4.strip().splitlines()[1:2]}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    code = main()
    sys.stdout.flush()
    os._exit(code)
