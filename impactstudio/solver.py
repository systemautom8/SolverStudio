"""Locate and drive the OpenCourant (OpenRadioss) executables."""
from __future__ import annotations

import glob
import hashlib
import json
import os
import re
import subprocess
import sys
import threading

CONFIG = os.path.join(os.path.expanduser("~"), ".impactstudio.json")
CANDIDATES = [
    os.path.join(os.path.expanduser("~"), "OpenCourant", "OpenCourant"),
    r"C:\OpenCourant", r"C:\OpenRadioss",
    os.path.join(os.path.expanduser("~"), "OpenRadioss"),
]


def _runctl():
    """SolverStudio's run control (core/runctl.py), or None when ImpactStudio runs on its own."""
    try:
        from solverstudio.core import runctl
        return runctl
    except ImportError:
        return None


def load_config() -> dict:
    try:
        with open(CONFIG, encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return {}


def save_config(cfg: dict):
    with open(CONFIG, "w", encoding="utf-8") as fh:
        json.dump(cfg, fh, indent=2)


def is_install(path: str) -> bool:
    return bool(path) and os.path.isfile(os.path.join(path, "exec", "starter_win64.exe")) \
        and os.path.isfile(os.path.join(path, "exec", "engine_win64.exe"))


def bundled_install() -> str | None:
    """Solver shipped inside the single-exe build: <unpack dir>\\solver next to <unpack dir>\\app."""
    b = os.environ.get("SOLVERSTUDIO_BUNDLE", "")       # SolverStudio all-in-one package: solvers\OpenCourant
    if b and is_install(os.path.join(b, "solvers", "OpenCourant")):
        return os.path.join(b, "solvers", "OpenCourant")
    if getattr(sys, "frozen", False):
        p = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(sys.executable))), "solver")
        if is_install(p):
            return p
    return None


# SHA-256 of the two programs that the benchmarks ran on (dated 2026-10-11; their listings carry no build number). After
# an update of the solver: run the impact benchmarks on it first, then enter its values here.
TESTED_BUILD = {"starter_win64.exe": "606b8d9785bb79305ede5e1467fff6e07331678ae619fe9d4e118df6c5c1309e",
                "engine_win64.exe": "7530cba04c5e73fa93167496d5e11476318084c84fff9c6b0dfccc35267a81a9"}
BUILD_FILE = "solver_build.json"          # beside the results: were they computed by the tested build?
_hashes = {}


def is_tested_build(root: str) -> bool:
    """Is the solver in this folder the one the benchmarks ran on? (0.2 s once, then remembered.)"""
    for name, want in TESTED_BUILD.items():
        p = os.path.join(root, "exec", name)
        try:
            st = os.stat(p)
            key = (p, st.st_size, st.st_mtime_ns)
            if key not in _hashes:
                with open(p, "rb") as fh:
                    _hashes[key] = hashlib.file_digest(fh, "sha256").hexdigest()
        except OSError:
            return False
        if _hashes[key] != want:
            return False
    return True


def other_build(workdir: str) -> bool:
    """Do the results in this folder come from another build than the tested one? False when nothing is recorded
    (results from before 2026-12-25, when any folder with the two program files was used without a word)."""
    try:
        with open(os.path.join(workdir, BUILD_FILE), encoding="utf-8") as fh:
            return json.load(fh).get("tested") is False
    except (OSError, ValueError, AttributeError):
        return False


def find_install() -> str | None:
    b = bundled_install()                               # a packaged solver always wins: it is the tested one
    if b:
        return b
    p = load_config().get("solver_path")
    if p and is_install(p):
        return p
    for c in CANDIDATES:
        if is_install(c):
            return c
    return None


def environment(root: str, threads: int) -> dict:
    env = os.environ.copy()
    env["OPENRADIOSS_PATH"] = root
    env["RAD_CFG_PATH"] = os.path.join(root, "hm_cfg_files")
    env["RAD_H3D_PATH"] = os.path.join(root, "extlib", "h3d", "lib", "win64")
    env["KMP_STACKSIZE"] = "400m"
    env["KMP_AFFINITY"] = "disabled"
    env["OMP_NUM_THREADS"] = str(threads)
    env["PATH"] = os.pathsep.join([
        os.path.join(root, "extlib", "hm_reader", "win64"),
        os.path.join(root, "extlib", "intelOneAPI_runtime", "win64"),
        env.get("PATH", "")])
    return env


LARGE_MODEL = 60_000             # elements


def default_threads(n_elements: int = 0) -> int:
    """The automatic thread count: 4, or 8 for a large model, at most half the logical processors.

    It was half the logical processors (11 of 22). The engine's threads spin while they wait for each other; on a
    processor with fast and slow cores 11 of them made the whole PC stutter (every program stopped for up to 4 s at
    about 40 % load) and were slower too. Measured 2026-12-23: small drop test 4.7 s on 4 threads, 10-18 s
    on 11; 32,000 elements 90-98 cycles/s on 4, 79 on 11; 132,000 elements 19-25 on 4, 39 on 8, 29 on 11. The results
    do not depend on it (/PARITH/ON; checked: 4 and 11 threads agree to rounding)."""
    return max(1, min(8 if n_elements > LARGE_MODEL else 4, (os.cpu_count() or 2) // 2))


def _elements_in_deck(path: str) -> int:
    """About how many elements a model file holds, from its size (66-75 bytes per element measured)."""
    try:
        return os.path.getsize(path) // 70
    except OSError:
        return 0


# engine console lines with /PRINT/-n:   "NC=   24800 T= 1.8310E-03 DT= 7.3831E-08 ERR= -0.4% ..."
#                                        "ELAPSED TIME=   379.14 s  REMAINING TIME=   413754.60 s"
# (the .out file uses a table: "   200  0.3413E-02  0.1706E-04 NODE ...")
_CYCLE = re.compile(r"^\s*NC=\s*(\d+)\s+T=\s*([-+0-9.Ee]+)\s+DT=\s*([-+0-9.Ee]+)")
_CYCLE_TABLE = re.compile(r"^\s*(\d+)\s+([-+0-9.Ee]+)\s+([-+0-9.Ee]+)\s+")
_REMAIN = re.compile(r"REMAINING TIME=\s*([-+0-9.Ee]+)\s*s")


class Job:
    """Runs starter -> engine -> converters. Callbacks run in a worker thread."""

    def __init__(self, root, workdir, job, t_end, threads=0, on_line=None, on_progress=None, on_done=None,
                 on_remaining=None):
        self.root, self.workdir, self.job, self.t_end = root, workdir, job, t_end
        self.threads = threads or default_threads(_elements_in_deck(os.path.join(workdir, f"{job}_0000.rad")))
        self.on_line = on_line or (lambda s: None)
        self.on_progress = on_progress or (lambda f, msg: None)
        self.on_done = on_done or (lambda ok, msg: None)
        self.on_remaining = on_remaining or (lambda s: None)
        self._proc = None
        self._cancel = False
        self.thread = None

    def start(self):
        rc = _runctl()
        if rc is not None:                  # the caller's run (if any) stays active in the job's thread
            run = rc.current()
            if run is not None:
                run.cancels.append(self.cancel)
                run.stage = "OpenRadioss"   # the hang watchdog's limit
            self.thread = rc.thread(self._run)
            return
        self.thread = threading.Thread(target=self._run, daemon=True)
        self.thread.start()

    def cancel(self):
        self._cancel = True
        p = self._proc
        if p and p.poll() is None:
            rc = _runctl()
            if rc is not None:
                rc._kill_tree(p)            # the solver and anything it started (by PID)
            else:
                p.kill()

    # ------------------------------------------------------------------
    def _exe(self, name):
        return os.path.join(self.root, "exec", name)

    def _stream(self, cmd, phase):
        flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
        env = environment(self.root, self.threads)
        rc_ = _runctl()
        self._proc = (rc_.popen if rc_ is not None else subprocess.Popen)(
            cmd, cwd=self.workdir, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
            errors="replace", creationflags=flags, stdin=subprocess.DEVNULL)
        if self._cancel:
            # Stop came between two programs (after the starter, before the engine was there to be ended): this one
            # ends at once (review 2026-12-24: the engine then ran to its end time)
            self.cancel()
        errors = []
        for line in self._proc.stdout:
            line = line.rstrip()
            if rc_ is not None:
                rc_.touch()                 # a sign of life for the hang watchdog
            self.on_line(line)
            if line.strip().startswith("ERROR ID"):
                errors.append(line.strip())
            if phase == "engine":
                m = _CYCLE.match(line) or _CYCLE_TABLE.match(line)
                if m:
                    try:
                        t = float(m.group(2))
                        self.on_progress(min(t / self.t_end, 1.0),
                                         f"Solving: t = {t:.4g} ms of {self.t_end:.4g} ms (cycle {int(m.group(1)):,})")
                    except ValueError:
                        pass
                r = _REMAIN.search(line)
                if r:
                    try:
                        self.on_remaining(float(r.group(1)))
                    except ValueError:
                        pass
        rc = self._proc.wait()
        return rc, errors

    def _run(self):
        if self._cancel:                     # stopped before it began
            return self.on_done(False, "Stopped by user")
        try:
            # the previous run's logs and restart files go too: a starter that dies before writing its own must not
            # pass on the old ones (the engine would then run the previous model - found 2026-12-13)
            for f in glob.glob(os.path.join(self.workdir, f"{self.job}A[0-9][0-9][0-9]*")) + \
                    glob.glob(os.path.join(self.workdir, f"{self.job}T01*")) + \
                    glob.glob(os.path.join(self.workdir, "*.vtk")) + \
                    glob.glob(os.path.join(self.workdir, f"{self.job}_0000_*.rst")) + \
                    [os.path.join(self.workdir, f"{self.job}_0000.out"), os.path.join(self.workdir, f"{self.job}_0001.out")]:
                try:
                    os.remove(f)
                except OSError:
                    pass
            with open(os.path.join(self.workdir, BUILD_FILE), "w", encoding="utf-8") as fh:
                json.dump({"tested": is_tested_build(self.root)}, fh)
            self.on_progress(0.0, "Checking model (starter)...")
            rc, errs = self._stream([self._exe("starter_win64.exe"), "-i", f"{self.job}_0000.rad",
                                     "-nt", str(self.threads), "-np", "1"], "starter")
            out = os.path.join(self.workdir, f"{self.job}_0000.out")
            if self._cancel:
                return self.on_done(False, "Stopped by user")
            if rc != 0 or not starter_ok(out, self.workdir, self.job):
                return self.on_done(False, "The solver rejected the model.\n" + starter_errors(out, errs))
            self.on_progress(0.0, "Solving (engine)...")
            rc, errs = self._stream([self._exe("engine_win64.exe"), "-i", f"{self.job}_0001.rad",
                                     "-nt", str(self.threads)], "engine")
            if self._cancel:
                return self.on_done(False, "Stopped by user")
            eng_out = os.path.join(self.workdir, f"{self.job}_0001.out")
            status = engine_status(eng_out)
            self.on_progress(1.0, "Converting results...")
            n = convert_results(self.root, self.workdir, self.job, self.threads)
            if n == 0:
                return self.on_done(False, "The engine produced no result frames.\n" + status)
            if status != "Normal termination.":
                # a run that ended before its end time is not a finished study (found 2026-12-13: it was reported
                # as one and the cross-check then compared it with a full-length run)
                return self.on_done(False, f"The solver did not reach the end time - {status} "
                                           f"({n} result frames were written before it stopped).")
            self.on_done(True, f"{n} result frames. {status}")
        except Exception as e:  # report, never crash the GUI thread
            self.on_done(False, f"{type(e).__name__}: {e}")
        except BaseException as e:          # SolverStudio's run control: the run was stopped
            if type(e).__name__ != "Stopped":
                raise
            self.on_done(False, "Stopped by user")


def starter_ok(out_path, workdir, job) -> bool:
    try:
        with open(out_path, errors="replace") as fh:
            txt = fh.read()
    except OSError:
        return False
    return ("NORMAL TERMINATION" in txt or "TERMINATION WITH WARNING" in txt) and bool(
        glob.glob(os.path.join(workdir, f"{job}_0000_*.rst")))


def starter_errors(out_path: str, extra) -> str:
    lines = []
    try:
        with open(out_path, errors="replace") as fh:
            txt = fh.read().splitlines()
        for i, l in enumerate(txt):
            if re.match(r"\s*ERROR ID", l):
                lines.extend(txt[i:i + 8])
    except OSError:
        pass
    lines = lines or list(extra)
    return "\n".join(lines[:40]) or "(no details - see the solver log)"


def engine_status(out_path: str) -> str:
    try:
        with open(out_path, errors="replace") as fh:
            txt = fh.read()
    except OSError:
        return "engine log missing"
    if "NORMAL TERMINATION" in txt:
        return "Normal termination."
    m = re.findall(r"(ERROR TERMINATION.*|.*TIME STEP.*TOO SMALL.*)", txt)
    return ("Solver stopped early: " + m[-1].strip()) if m else "Run ended (see log)."


def convert_results(root, workdir, job, threads=1) -> int:
    rc_ = _runctl()
    _sub = rc_.run if rc_ is not None else subprocess.run        # inside a run: Stop ends the converters too
    env = environment(root, threads)
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    # A001 ... A999, then A1000, A1001 (review 2026-12-24, seen on the solver: 1000 result frames are 1001 files, and
    # the last two - the one at the end time too - were left out)
    anims = sorted(f for f in glob.glob(os.path.join(workdir, f"{job}A[0-9][0-9][0-9]*"))
                   if re.search(r"A\d{3,}$", f))
    n = 0
    for a in anims:
        vtk = a + ".vtk"
        with open(vtk, "w") as fh:
            _sub([os.path.join(root, "exec", "anim_to_vtk_win64.exe"), os.path.basename(a)],
                 cwd=workdir, env=env, stdout=fh, stderr=subprocess.DEVNULL, creationflags=flags)
        if os.path.getsize(vtk) > 0:
            n += 1
    th = os.path.join(workdir, f"{job}T01")
    if os.path.exists(th):
        _sub([os.path.join(root, "exec", "th_to_csv_win64.exe"), os.path.basename(th)],
             cwd=workdir, env=env, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL,
             creationflags=flags)
    return n
