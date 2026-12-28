"""Finding the solvers, stopping a run and writing files - checks for the second look (2026-12-25) at the review fixes of
2026-12-24. No solver, no WSL: what WSL answers is played here, and the shell texts run in Git's bash.

  W1  one `wsl -l -q` that fails does not leave CalculiX and FEniCSx "not installed": they are found when WSL answers again
  W2  the same for a check of a program that ran into its time-out (core/wsl.remembered)
  W3  a WSL that hangs is waited for once, not again every minute
  W4  Help > Solvers asks a WSL that hangs once, not for each of its rows
  W5  the folder of the user's own FEniCSx scripts in Linux is left alone; a leftover of this program's is removed
  F1  one search for OpenFOAM that ran into its time-out is not remembered as "there is none"
  F2  Stop (several signals, 0.1 s apart) does not cut off the removal of a flow run's copy in Linux
  F3  Stop between two programs of the Windows OpenFOAM removes the run folder, and the logs are in the study folder
  F4  results that cannot be copied into the study folder (full disk) are kept, and the message says where
  N1  of two runs that waited for the same abandoned FEniCSx form, the second one tries again as well
  N2  ... but not while that form still blocks it
  B1  a cut-off stamp file does not stop packaging/build_dualsphysics.py, with and without --force
  E1  a PDF report on a folder whose clock is behind is not called "not written"; a cut-off one is

    python tests/check_review_1224_core.py [case ...]
"""
import os
import shutil
import subprocess
import sys
import tempfile
import threading
import time
import types

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
for _k in ("SOLVERSTUDIO_NO_WSL", "SOLVERSTUDIO_WSL_DISTRO"):       # the switches of other tests: this one plays WSL itself
    os.environ.pop(_k, None)

fails = []


def check(name, good, text):
    print(f"{name}: {'PASS' if good else 'FAIL'}  {text}", flush=True)
    if not good:
        fails.append(name)


def until(f, limit=8.0):
    """f() as soon as it is true, else its last answer after `limit` s."""
    t0 = time.time()
    while True:
        v = f()
        if v or time.time() - t0 > limit:
            return v
        time.sleep(0.05)


class FakeWsl:
    """What core/wsl.py asks of the operating system, answered here. `listing` and `command` are functions that return a
    CompletedProcess or raise; the config file of the user is neither read nor written."""

    def __init__(self, listing, command, retry=0.3):
        from solverstudio.core import wsl
        self.wsl, self.listing, self.command, self.retry = wsl, listing, command, retry

    def __enter__(self):
        w = self.wsl
        self.old = {k: getattr(w, k) for k in ("subprocess", "run", "_cfg", "_save", "LIST_RETRY")}
        cfg = {}
        w.subprocess = types.SimpleNamespace(run=lambda *a, **k: self.listing(), TimeoutExpired=subprocess.TimeoutExpired)
        w.run = lambda d, script, timeout=None: self.command(script)
        w._cfg, w._save, w.LIST_RETRY = (lambda: dict(cfg)), cfg.update, self.retry
        w.forget()
        if hasattr(w, "_list_failed"):                    # (the source before 2026-12-25)
            w._list_failed[0] = 0.0
        return w

    def __exit__(self, *e):
        for k, v in self.old.items():
            setattr(self.wsl, k, v)
        self.wsl.forget()


def answer(rc=0, out=""):
    return subprocess.CompletedProcess([], rc, out, "")


def hang(seconds=0.0):
    time.sleep(seconds)
    raise subprocess.TimeoutExpired("wsl.exe", seconds)


def w1():
    from solverstudio.modules.structural import solvers
    up = [False]
    with FakeWsl(lambda: answer(0, b"Ubuntu\n") if up[0] else hang(), lambda s: answer(0, "/usr/bin/ccx")) as wsl:
        solvers._wsl_cache.clear()
        first = solvers._wsl_has("ccx"), solvers._wsl_py("dolfinx")
        up[0] = True
        core = until(lambda: wsl.has("ccx"))
        now = until(lambda: solvers._wsl_has("ccx") and solvers._wsl_py("dolfinx"), 3.0)
        solvers._wsl_cache.clear()
    check("W1", first == (False, False) and core and now, f"listing fails: CalculiX, FEniCSx {first}; WSL answers again: core/wsl "
          f"{bool(core)}, structural solvers {bool(now)}")


def w2():
    n = [0]

    def probe(script):
        if "command -v" in script:
            return answer(0, "/usr/bin/ccx")
        n[0] += 1
        return hang() if n[0] == 1 else answer(0)
    with FakeWsl(lambda: answer(0, b"Ubuntu\n"), probe) as wsl:
        def ask():
            return wsl.remembered("Ubuntu:test", lambda: wsl.run("Ubuntu", "python3 -c 'import x'").returncode == 0)
        first = ask()
        then = until(ask, 3.0)
        # a real "no" is remembered: it is not asked a second time
        m = [0]

        def no():
            m[0] += 1
            return False
        for _ in range(5):
            wsl.remembered("Ubuntu:none", no)
            time.sleep(0.1)
    check("W2", not first and then and m[0] == 1, f"a check that ran into its time-out: {first}, asked again: {bool(then)}; a check "
          f"that says no is asked {m[0]} time")


def w3():
    with FakeWsl(lambda: hang(1.0), lambda s: answer(0, "")) as wsl:
        waited, t0 = [], time.time()
        while time.time() - t0 < 6.0:
            t = time.time()
            wsl.distro_for("ccx")
            waited.append(time.time() - t)
            time.sleep(0.1)
    held = [w for w in waited if w > 0.5]
    check("W3", len(held) == 1, f"a listing that hangs for 1 s each time, asked for over 6 s: the caller was held up {len(held)} "
          f"times ({sum(waited):.1f} s in all)")


def w4():
    from solverstudio.core import solver_table
    solver_table._CACHE.clear()
    with FakeWsl(lambda: answer(0, b"Ubuntu\n"), lambda s: answer(0, "/usr/bin/ccx") if "command -v ccx" == s else hang(1.0),
                 retry=60.0):
        t0 = time.time()
        got = [solver_table._where(None, k) for k in ("meep", "getdp", "liggghts", "yade", "dualsphysics", "pysph", "openmc")]
        took = time.time() - t0
        said = solver_table.header()[1]
    solver_table._CACHE.clear()
    check("W4", took < 2.0 and all(g.startswith("not installed") for g in got) and "did not answer" in said,
          f"7 rows with a WSL that hangs 1 s a time: {took:.1f} s; {said}")


def bash():
    """Git's bash (never the one of WSL in System32), or None."""
    git = shutil.which("git")
    for up in (2, 3) if git else ():
        d = git
        for _ in range(up):
            d = os.path.dirname(d)
        p = os.path.join(d, "bin", "bash.exe")
        if os.path.isfile(p):
            return p
    return None


def posix(p):
    d, rest = os.path.splitdrive(os.path.abspath(p))
    return f"/{d[0].lower()}" + rest.replace("\\", "/")


def sh(tmp, name, text, limit=60, **env):
    """A shell text run in a file of its own by Git's bash; returns (exit code, output)."""
    f = os.path.join(tmp, name)
    with open(f, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text)
    r = subprocess.run([bash(), posix(f)], capture_output=True, text=True, timeout=limit, cwd=tmp, errors="replace",
                       env=dict(os.environ, **env))
    return r.returncode, r.stdout + r.stderr


def w5(tmp):
    from solverstudio.core import wsl
    home = os.path.join(tmp, "home")
    theirs, ours = os.path.join(home, ".cache", "fenics"), os.path.join(home, ".cache", "solverstudio", "fenics")
    for d in (theirs, ours):
        os.makedirs(d)
        open(os.path.join(d, "form.c"), "w").close()
    text = wsl.fenicsx_ready(tmp)
    # (Git's bash has no pgrep: played, "no solver of this program is at work")
    rc, out = sh(tmp, "w5.sh", f"export HOME={posix(home)}; unset XDG_CACHE_HOME; pgrep() {{ return 1; }}\n{text}"
                               'echo "forms in $XDG_CACHE_HOME/fenics"\n')
    left = [os.path.exists(os.path.join(d, "form.c")) for d in (theirs, ours)]
    check("W5", rc == 0 and left == [True, False] and "/.cache/solverstudio/fenics" in out,
          f"unfinished form of another FEniCSx script kept: {left[0]}; a leftover of this program removed: {not left[1]}; "
          f"{out.strip()[-120:]}")


# ------------------------------------------------------------------------------------------------------- OpenFOAM
def f1():
    from flowstudio import foam
    old = {k: getattr(foam, k) for k in ("list_distros", "_wsl", "load_config", "save_config", "native_install")}
    cfg, n = {}, [0]

    def ask(distro, cmd, timeout=60):
        n[0] += 1
        return hang() if n[0] == 1 else answer(0, "/opt/openfoam13/etc/bashrc\n8\n")
    foam.list_distros, foam._wsl, foam.native_install = (lambda: ["Ubuntu"]), ask, (lambda refresh=False: None)
    foam.load_config, foam.save_config = (lambda: dict(cfg)), cfg.update
    again, foam.ASK_AGAIN = getattr(foam, "ASK_AGAIN", None), 0.3
    try:
        foam._NO_FOAM.clear()
        first = foam.find_install()
        found = until(foam.find_install, 3.0)
        cfg.clear()                                            # and where every distro did answer: it is asked once
        foam._NO_FOAM.clear()
        n[0] = 0
        foam._wsl = lambda *a, **k: (n.__setitem__(0, n[0] + 1), answer(0, "8\n"))[1]
        for _ in range(6):
            foam.find_install()
            time.sleep(0.1)
    finally:
        for k, v in old.items():
            setattr(foam, k, v)
        foam._NO_FOAM.clear()
        if again is not None:
            foam.ASK_AGAIN = again
    check("F1", first is None and (found or {}).get("version") == 13 and n[0] == 1, f"first search ran into its time-out: {first}; "
          f"later: {found and found['version']}; a distro that says it has none is asked {n[0]} time")


def linux_job(tmp, name):
    """A FlowStudio job for OpenFOAM in WSL (not started) and the lines of its script."""
    from flowstudio import foam
    wd = os.path.join(tmp, name)
    os.makedirs(os.path.join(wd, "case"))
    old, foam.load_config = foam.load_config, dict               # (no OpenFOAM of this PC)
    foam._NO_ESI["none"] = True
    try:
        j = foam.Job({"distro": "none", "bashrc": "/dev/null", "version": 13, "cores": 2}, wd, 1, 10)
        return j, wd, j.script().splitlines()
    finally:
        foam.load_config = old
        foam._NO_ESI.pop("none")


def f2(tmp):
    j, wd, lines = linux_job(tmp, "f2")
    home, fake = os.path.join(tmp, "f2home"), os.path.join(tmp, "f2bin")
    os.makedirs(fake)
    # an rm that takes a second (a run's copy is thousands of files)
    with open(os.path.join(fake, "rm"), "w", newline="\n") as fh:
        fh.write('#!/bin/bash\nsleep 1\nexec /usr/bin/rm "$@"\n')
    a = next(i for i, l in enumerate(lines) if l.startswith("R="))
    b = next(i for i, l in enumerate(lines) if l.startswith("trap "))
    copy = os.path.join(home, ".flowstudio", "runs", j.run_id)
    with open(os.path.join(tmp, "f2_job.sh"), "w", newline="\n") as fh:
        fh.write("\n".join(lines[a:b + 1]) + '\nmkdir -p "$R"; touch "$R/U"\necho $$ > "$HOME/pid"\nsleep 30\n')
    os.makedirs(home)
    rc, out = sh(tmp, "f2.sh", f"""export HOME={posix(home)} PATH={posix(fake)}:$PATH
set -m
bash {posix(os.path.join(tmp, 'f2_job.sh'))} &
for k in $(seq 100); do [ -s "$HOME/pid" ] && break; sleep 0.05; done
pid=$(cat "$HOME/pid")
[ -e {posix(copy)}/U ] && echo there
kill -TERM -- -$pid; sleep 0.1; kill -TERM -- -$pid; sleep 0.1; kill -TERM -- -$pid
sleep 3
""")
    check("F2", "there" in out and not os.path.exists(copy), f"copy made: {'there' in out}; left after a Stop of three signals: "
          f"{os.path.exists(copy)}")


def f3(tmp):
    from flowstudio import foam
    from solverstudio.core import runctl
    wd = os.path.join(tmp, "f3")
    os.makedirs(os.path.join(wd, "case", "esi_case", "system"))
    with open(os.path.join(wd, "case", "esi_case", "system", "controlDict"), "w") as fh:
        fh.write("// test\n")
    old = foam.native_exe, foam.native_env
    foam.native_exe, foam.native_env = (lambda inst, prog: sys.executable), (lambda inst: dict(os.environ))
    run, ended = runctl.Run("F3", "flow"), []

    def line(s):
        if s == "##STEP two":                    # the first program has ended, the second one is about to start
            run.stop("Stopped by the user")
    try:
        with runctl.active(run):
            j = foam.Job({"native": True, "bin": "", "project": tmp, "version": "v2412"}, wd, 1, 10, on_line=line,
                         on_done=lambda ok, msg: ended.append((ok, msg)))
            j._native_steps = lambda: [("one", ["x", "-c", "print('first program')"]), ("two", ["x", "-c", "print('second')"])]
            j._run()
    finally:
        foam.native_exe, foam.native_env = old
        run.end()
    log = os.path.join(wd, "log.one")
    txt = open(log).read() if os.path.exists(log) else ""
    left = os.path.exists(os.path.join(wd, "native"))
    check("F3", ended and ended[0][0] is False and not left and "first program" in txt and not os.path.exists(
        os.path.join(wd, "second")), f"{ended}; run folder left: {left}; the first program's log in the study folder: {bool(txt)}")


def f4(tmp):
    j, wd, lines = linux_job(tmp, "f4")
    home = os.path.join(tmp, "f4home")
    os.makedirs(home)
    a = next(i for i, l in enumerate(lines) if l.startswith("R="))
    b = next(i for i, l in enumerate(lines) if l.startswith("trap "))
    c = next(i for i, l in enumerate(lines) if l.startswith('echo "##STEP fetch"'))
    nowhere = os.path.join(tmp, "f4_full")                       # a file where the study folder should be: cp fails
    open(nowhere, "w").close()
    rc, out = sh(tmp, "f4.sh", "\n".join([f"export HOME={posix(home)}", f"W={posix(nowhere)}", *lines[a:b + 1],
                                          'mkdir -p "$R/VTK" && cd "$R" && echo result > VTK/a.vtk', *lines[c:]]) + "\n")
    copy = os.path.join(home, ".flowstudio", "runs", j.run_id)
    kept = os.path.exists(os.path.join(copy, "VTK", "a.vtk"))
    said = [l for l in out.splitlines() if l.startswith("##FAILED")]
    check("F4", rc == 6 and kept and said and j.run_id in said[0], f"exit {rc}; computed results kept: {kept}; {said}")


# ------------------------------------------------------------------------------------------------------- FEniCSx forms
def n12(tmp):
    from solverstudio.core import native
    old = {k: getattr(native, k) for k in ("python", "run", "clear_stale_jit")}
    form = os.path.join(tmp, "libffcx_forms_1.c")
    said = ("TimeoutError: JIT compilation timed out, probably due to a failed previous compile. Try cleaning cache (e.g. "
            f"remove {form}) or increase timeout option.")
    calls = [0]

    def run(cmd, **k):
        calls[0] += 1
        return answer(1, said) if calls[0] == 1 else answer(0, "solved")
    native.python, native.run, native.clear_stale_jit = (lambda: sys.executable), run, (lambda: [])
    try:
        r = native.run_python("x.py")                # the other run has taken the leftover away: nothing to remove here
        first = r.returncode, calls[0]
        open(form, "w").close()
        os.utime(form, (time.time() - 600, time.time() - 600))
        calls[0] = 0
        r = native.run_python("x.py")                # it is still there: another wait of five minutes would end the same way
        still = r.returncode, calls[0]
        os.utime(form)                               # the other run is compiling it now
        calls[0] = 0
        r = native.run_python("x.py")
        busy = r.returncode, calls[0]
    finally:
        for k, v in old.items():
            setattr(native, k, v)
    check("N1", first == (0, 2) and busy == (0, 2), f"form gone: exit {first[0]} after {first[1]} runs; being compiled by the other "
          f"run: exit {busy[0]} after {busy[1]}")
    check("N2", still == (1, 1), f"form still blocks: exit {still[0]} after {still[1]} run")
    p = os.path.join(native.root() or "", "env", "Lib", "site-packages", "ffcx", "codegeneration", "jit.py")
    if os.path.isfile(p):                            # the sentence as the installed form compiler writes it
        src = open(p, encoding="utf-8").read()
        check("N1", "JIT compilation timed out" in src and "(e.g. remove {c_filename})" in src, "the form compiler's sentence is the "
              "one that is looked for")


# ------------------------------------------------------------------------------------------------------- files
def b1(tmp):
    import importlib.util
    spec = importlib.util.spec_from_file_location("build_dualsphysics", os.path.join(ROOT, "packaging", "build_dualsphysics.py"))
    b = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(b)
    from pathlib import Path

    class Configure(Exception):
        pass

    def run(*a, **k):
        raise Configure
    b.WORK_DIR, b.SRC_DIR, b.run = Path(tmp) / "dsph", Path(tmp) / "src", run
    b.nvcc_path = lambda: Path(tmp) / "nvcc.exe"
    got = {}
    for force in (False, True):
        d = b.WORK_DIR / "build_gpu"
        d.mkdir(parents=True, exist_ok=True)
        (d / "solverstudio_stamp.json").write_text('{"kind": "gpu", "cud')
        args = types.SimpleNamespace(force=force, cuda_arch="75", jobs=1, min_free_gb=1.0, wait_min=1, max_stops=1)
        try:
            b.build_variant("gpu", {}, args, {"kind": "gpu"})
            got[force] = "?"
        except Configure:
            got[force] = "configure"
        except Exception as e:  # noqa: BLE001
            got[force] = type(e).__name__
    check("B1", got == {False: "configure", True: "configure"}, f"with a cut-off stamp the script reaches: {got[False]}; with --force: "
          f"{got[True]}")


def e1(tmp):
    import numpy as np
    from PySide6.QtWidgets import QApplication
    _app = QApplication.instance() or QApplication(sys.argv)
    from solverstudio.gui import export
    combo = types.SimpleNamespace(currentIndex=lambda: 0, count=lambda: 1, setCurrentIndex=lambda i: None,
                                  itemText=lambda i: "von Mises stress", currentText=lambda: "CalculiX")
    view = types.SimpleNamespace(screenshot=lambda return_img=True: np.zeros((40, 60, 3), np.uint8))
    panel = types.SimpleNamespace(ws=types.SimpleNamespace(viewer=view), field=combo, solver=combo, redraw=lambda: None)
    old, clock = export.report_html, time.time
    export.report_html = lambda p, shots: "<html><body><h1>Report</h1><p>Text of the report.</p></body></html>"
    out = os.path.join(tmp, "report.pdf")
    try:
        time.time = lambda: clock() + 3600.0         # the folder's clock is an hour behind this PC's
        try:
            path, why = export.export_report(panel, out), ""
        except OSError as e:
            path, why = None, str(e)
    finally:
        export.report_html, time.time = old, clock
    good = path == out and open(out, "rb").read(5) == b"%PDF-"
    check("E1", good and os.listdir(tmp) and not os.path.exists(out + ".part"), f"clock of the folder an hour behind: "
          f"{'written' if good else 'refused: ' + why[-90:]}")
    if not hasattr(export, "write_pdf"):
        check("E1", False, "a PDF that ends in the middle is not looked for")
        return
    before = open(out, "rb").read()

    class Full:                                      # a writer on a full disk: the file ends in the middle
        def __init__(self, path):
            self.path = path

        def setPageLayout(self, layout):
            pass
    doc = types.SimpleNamespace(print_=lambda pdf: open(pdf.path, "wb").write(b"%PDF-1.4 half a page"))
    try:
        export.write_pdf(doc, out, Full, None)
        why = ""
    except OSError as e:
        why = str(e)
    check("E1", "could not be written" in why and open(out, "rb").read() == before and not os.path.exists(out + ".part"),
          f"a PDF cut off by a full disk: {why[-60:]!r}, the earlier report is still there")


def main():
    want = [a.upper() for a in sys.argv[1:]]
    tmp = tempfile.mkdtemp(prefix="ss_core_")
    cases = [("W1", w1), ("W2", w2), ("W3", w3), ("W4", w4), ("W5", w5), ("F1", f1), ("F2", f2), ("F3", f3), ("F4", f4),
             ("N1", n12), ("B1", b1), ("E1", e1)]
    try:
        for name, f in cases:
            if want and name not in want:
                continue
            if name in ("W5", "F2", "F4") and not bash():
                print(f"{name}: SKIPPED - Git's bash was not found")
                continue
            d = os.path.join(tmp, name)
            os.makedirs(d)
            try:
                f(d) if f.__code__.co_argcount else f()
            except Exception as e:  # noqa: BLE001 - the other cases are still checked
                check(name, False, f"{type(e).__name__}: {e}")
        for t in threading.enumerate():              # questions still being asked again in the background
            if t.name.startswith("WSL asked again"):
                t.join(3.0)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("ALL PASS" if not fails else "SOME FAIL: " + ", ".join(sorted(set(fails))))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
