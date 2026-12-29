"""Run control: the processes a study run starts, Stop, and the hang watchdog.

Every solver process a run starts goes through popen() / run() here and is recorded with the run (the Run object
that is active in the run's worker thread, or - in a solver's own child process - the run tag it inherited). So a
run can be stopped without touching anything else on the PC:

* Windows: the process trees this run started, by PID - each recorded process and its descendants, taken from
  psutil's parent links (snapshots are kept while the run goes, so a grandchild whose parent has already ended is
  still found); psutil refuses a PID that has been reused by another program. Never by image name. The venv's
  python.exe is a launcher stub whose child is the real interpreter: both are in the tree.
* WSL: a command started through wsl.exe gets the run's tag in its Linux environment (env SOLVERSTUDIO_JOB=<tag>),
  which every process it starts inherits. Stop ends the wsl.exe tree on Windows (that ends the Linux session) and
  then, in each distro the run used, kills the Linux processes that carry the tag (a `setsid` child survives the
  end of its session - checked 2026-12-11). Never `wsl --shutdown` / `--terminate`.

The watchdog marks a run hung when none of its processes has printed anything and none has used processor time for
the limit of the solver that is running (HANG_LIMITS - generous: a big direct solve can be silent for many minutes).
Output is read as it comes (child Pythons run unbuffered); the Linux side's processor time is read from /proc of the
tagged processes, only once a run has been silent that long.

Numerics are not touched: only how the processes are started, watched and ended.
"""
from __future__ import annotations

import contextlib
import locale
import os
import subprocess
import sys
import tempfile
import threading
import time
import uuid

TAG_ENV = "SOLVERSTUDIO_RUN_TAG"            # a run's child processes inherit it (their own solver calls use it)
WSL_TAG = "SOLVERSTUDIO_JOB"                # the Linux processes of a run carry it in their environment
RUNS_DIR = os.path.join(tempfile.gettempdir(), "solverstudio_runs")      # <tag>.wsl: the distros a run used
NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
# a solver that names no thread count of its own got a thread per logical processor from its maths library (OpenBLAS /
# OpenMP); they wait for each other by spinning: a Yagi antenna took 53-59 s and stopped the whole PC for 2.6-3.1 s;
# on 4 threads 35 s, no stop, the same results to 6e-14; scikit-fem is as fast on 4 (2026-12-23)
MATH_THREADS = str(max(1, min(4, (os.cpu_count() or 2) // 2)))
# a run's solvers have normal priority, and the thread that draws the window goes before them (window_first). From
# 2026-12-14 to 12-25 they were started below normal priority instead, so that the window got its turn. On a processor
# with fast and slow cores Windows then left them on a few cores and parked the others: with other programs busy, 200
# steps of LAMMPS took 75-125 s instead of 1.4-2.4 s, and Kratos over 10 minutes instead of 20 s (Core Ultra 9 185H).
# Turning a model with every processor busy: 95 % of the pictures within 18 ms, the longest 0.1 s; before 84 ms and 0.5 s
SOLVER_PRIORITY = 0

# seconds without output AND without processor time before the solver counts as hung (per solver; the key is the
# run's current stage, matched as a prefix, case-insensitive; "" = default). Generous on purpose.
HANG_LIMITS = {
    "": 30 * 60,
    "meshing": 30 * 60,
    "calculix": 60 * 60, "fenicsx": 60 * 60, "elmer": 60 * 60, "kratos": 60 * 60, "scikit-fem": 60 * 60,
    "openfoam": 60 * 60, "su2": 60 * 60, "openradioss": 60 * 60,
    "liggghts": 60 * 60, "yade": 60 * 60, "dualsphysics": 60 * 60, "pysph": 60 * 60,
    "openmc": 90 * 60, "geant4": 90 * 60, "meep": 90 * 60, "openems": 90 * 60, "nec": 30 * 60,
    "mitsuba": 30 * 60,
    "solver pack": 3 * 60 * 60,             # (downloads of up to 2 GB: little output, little processor time)
}


class Stopped(BaseException):
    """Raised in a run's worker when the run was stopped - by the user, or by the watchdog because a solver hung.
    A BaseException, so a solver's own `except Exception` (which records one solver's failure and goes on to the
    next) does not swallow it."""


_local = threading.local()
_active = set()                     # runs not yet ended (the watchdog's list)
_stopping = set()                   # runs whose processes are being ended (the program waits for them at exit)
_active_lock = threading.Lock()
on_start = []                       # callables(run) called when a run is created (the GUI's autosave before a run)


def _psutil():
    try:
        import psutil
        return psutil
    except ImportError:             # pragma: no cover - the program's environment has it
        return None


class Run:
    """One run of a study: its processes, its stop flag, its last sign of life."""

    def __init__(self, name="", kind=""):
        self.tag = "ss" + uuid.uuid4().hex[:14]
        self.name, self.kind = name, kind
        self.state = "running"              # running | stopped | hung | done
        self.reason = ""
        self.started = time.time()
        self.last_active = self.started
        # the solvers now running (pick the hang limit): a stack per thread - solvers may run side by side, each in
        # its own thread; the innermost stage of each thread applies (2026-12-14, C2)
        self._stages = {}
        self._event = threading.Event()
        self._lock = threading.RLock()       # (re-entrant: the stage is read while it may be held)
        self._procs = []                    # psutil.Process of every process started for this run (top level)
        self._seen = {}                     # pid -> psutil.Process: every descendant seen in a snapshot
        self._popen = []                    # (Popen, psutil.Process or None) - for the no-psutil fallback
        self.distros = set()
        self.cancels = []                   # callables run on stop (a solver driver's own cancel)
        self._cpu = 0.0                     # processor seconds of the run's processes at the last look
        self._wsl_cpu = None
        self._checked = 0.0                 # when the watchdog last looked at a silent run
        self._threads = {}                  # native id -> count: this program's threads working for the run
        with _active_lock:
            _active.add(self)
        _start_watchdog()
        for f in list(on_start):
            try:
                f(self)
            except Exception:  # noqa: BLE001 - a hook must never stop a run from starting
                pass

    # ------------------------------------------------------------------ state
    @property
    def stopped(self):
        return self._event.is_set()

    def touch(self):
        """A sign of life: a line of output, a progress report."""
        self.last_active = time.time()

    def check(self):
        """Cooperative stop point for work done in this process (raises Stopped once the run is stopped)."""
        if self._event.is_set():
            raise Stopped(self.reason or "Stopped by the user")

    @contextlib.contextmanager
    def staged(self, name):
        """The solver `name` is running (its hang limit applies) for the duration of the block."""
        tid = threading.get_ident()
        with self._lock:
            self._stages.setdefault(tid, []).append(str(name))
        self.touch()
        try:
            yield self
        finally:
            with self._lock:
                st = self._stages.get(tid, [])
                if st:
                    st.pop()
                if not st:
                    self._stages.pop(tid, None)

    def _current_stages(self):
        with self._lock:
            return [st[-1] for st in self._stages.values() if st]

    @property
    def stage(self):
        """The solver(s) running now ("" between solvers): every thread's innermost stage."""
        return " + ".join(self._current_stages())

    @stage.setter
    def stage(self, name):
        """Set this thread's stage (until changed): the solver it runs from now on ("" = none)."""
        tid = threading.get_ident()
        with self._lock:
            if name:
                self._stages[tid] = [str(name)]
            else:
                self._stages.pop(tid, None)

    @staticmethod
    def _limit_of(name):
        s = (name or "").lower()
        best = HANG_LIMITS[""]
        for k, v in HANG_LIMITS.items():
            if k and s.startswith(k):
                best = v
        return best

    def hang_limit(self):
        # side by side: the most generous of the running solvers' limits
        return max([self._limit_of(n) for n in self._current_stages()] or [self._limit_of("")])

    # ------------------------------------------------------------------ processes
    def add_process(self, popen):
        ps = _psutil()
        pp = None
        if ps is not None:
            try:
                pp = ps.Process(popen.pid)
            except Exception:  # noqa: BLE001 - it has already ended
                pp = None
        with self._lock:
            self._popen.append((popen, pp))
            if pp is not None:
                self._procs.append(pp)
                self._seen[pp.pid] = pp
        if self._event.is_set():            # stopped while it was being started
            self._kill_windows()

    def snapshot(self):
        """Remember every live descendant of this run's processes (a grandchild outlives its parent's link)."""
        ps = _psutil()
        if ps is None:
            return []
        with self._lock:
            tops = list(self._procs)
        live = []
        for p in tops:
            try:
                if not p.is_running():
                    continue
                live.append(p)
                for c in p.children(recursive=True):
                    live.append(c)
            except Exception:  # noqa: BLE001 - ended meanwhile
                continue
        with self._lock:
            for p in live:
                old = self._seen.get(p.pid)
                if old is None or not _alive(old):       # a reused PID: the live process replaces the ended one
                    self._seen[p.pid] = p
            return [p for p in self._seen.values() if _alive(p)]

    def cpu_seconds(self):
        """Processor seconds used so far by the run's processes and by this program's threads that work for it."""
        tot = 0.0
        for p in self.snapshot():
            try:
                t = p.cpu_times()
                tot += t.user + t.system
            except Exception:  # noqa: BLE001
                pass
        ps = _psutil()
        if ps is not None and self._threads:
            try:
                ids = set(self._threads)
                for th in ps.Process().threads():
                    if th.id in ids:
                        tot += th.user_time + th.system_time
            except Exception:  # noqa: BLE001
                pass
        return tot

    def _kill_windows(self):
        ps = _psutil()
        if ps is None:                       # fallback: taskkill by PID with its tree (never by image name)
            with self._lock:
                pops = [p for p, _ in self._popen]
            for p in pops:
                if p.poll() is None:
                    subprocess.run(["taskkill", "/PID", str(p.pid), "/T", "/F"], capture_output=True,
                                   creationflags=NOWIN)
            return
        for _round in range(3):              # a process may start a child while the tree is being ended
            procs = self.snapshot()
            if not procs:
                break
            for p in procs:
                try:
                    p.kill()                 # psutil checks that the PID still belongs to the same process
                except Exception:  # noqa: BLE001 - ended already
                    pass
            ps.wait_procs(procs, timeout=3)

    # ------------------------------------------------------------------ stop / end
    def stop(self, reason="Stopped by the user", hung=False, wait=False):
        """Stop the run: its own processes only. Returns at once - the processes are ended in a thread, so the
        window never waits for them - unless wait=True."""
        with self._lock:
            if self.state not in ("running",):
                return
            self.state = "hung" if hung else "stopped"
            self.reason = reason
        self._event.set()
        t = threading.Thread(target=self._end_processes, name=f"stop-{self.tag}", daemon=True)
        self._stopper = t
        with _active_lock:
            _stopping.add(self)
        t.start()
        if wait:
            t.join(90)

    def _end_processes(self):
        for c in list(self.cancels):
            try:
                c()
            except Exception:  # noqa: BLE001 - the process kill below still happens
                pass
        self._kill_windows()
        for d in sorted(self.distros | distros_of(self.tag)):
            kill_wsl_tag(d, self.tag)
        self._kill_windows()                 # anything a cancel started meanwhile
        for d in sorted(self.distros | distros_of(self.tag)):
            # again: a wsl.exe that passed its stop check just before Stop may have noted its distro only now
            # (found 2026-12-13: its Linux child could survive the first pass)
            kill_wsl_tag(d, self.tag)
        _forget(self.tag)
        with _active_lock:
            _stopping.discard(self)
            _active.discard(self)            # nothing left for the watchdog (also when no window ends it: tab closed)

    def wait_stopped(self, timeout=90):
        """Wait until the processes of a stopped run have been ended (tests)."""
        t = getattr(self, "_stopper", None)
        if t is not None:
            t.join(timeout)
        return not (t is not None and t.is_alive())

    def end(self):
        """The run is over (finished, failed or stopped): leave the watchdog's list."""
        with self._lock:
            if self.state == "running":
                self.state = "done"
        with _active_lock:
            _active.discard(self)
        if not self._event.is_set():
            _forget(self.tag)


def wait_all_stopped(timeout=20.0):
    """Wait (at most `timeout` s in all) until every stopped run's processes have been ended - the program calls this
    before it exits, so a solver is not left running behind it."""
    t_end = time.time() + timeout
    with _active_lock:
        runs = list(_stopping)
    for r in runs:
        t = getattr(r, "_stopper", None)
        if t is not None:
            t.join(max(0.0, t_end - time.time()))
    with _active_lock:
        return not _stopping


def _alive(p):
    try:
        return p.is_running()
    except Exception:  # noqa: BLE001
        return False


# ---------------------------------------------------------------------------------- the active run of a thread
def current():
    """The run active in this thread (None outside a run)."""
    return getattr(_local, "run", None)


@contextlib.contextmanager
def active(run):
    """Make `run` this thread's run (its processes, its stop points, its processor time) inside the block."""
    old = current()
    _local.run = run
    tid = threading.get_native_id()
    if run is not None:
        run._threads[tid] = run._threads.get(tid, 0) + 1
    try:
        yield run
    finally:
        _local.run = old
        if run is not None:
            n = run._threads.get(tid, 1) - 1
            if n > 0:
                run._threads[tid] = n
            else:
                run._threads.pop(tid, None)


def thread(target, run=None, name=None, args=()):
    """Start a daemon thread with `run` (default: this thread's run) active in it."""
    run = run if run is not None else current()

    def body():
        with active(run):
            target(*args)
    t = threading.Thread(target=body, name=name, daemon=True)
    t.start()
    return t


def tag():
    run = current()
    return run.tag if run is not None else os.environ.get(TAG_ENV, "")


def checkpoint():
    """Raise Stopped if this thread's run has been stopped."""
    run = current()
    if run is not None:
        run.check()


def touch():
    run = current()
    if run is not None:
        run.touch()


@contextlib.contextmanager
def stage(name):
    run = current()
    if run is None:
        yield None
        return
    with run.staged(name):
        yield run


def logger(fn=None, run=None):
    """A log callback for solver code: each line is a sign of life and a stop point, then goes to fn."""
    run = run if run is not None else current()

    def log(line):
        if run is not None:
            run.touch()
            run.check()
        if fn is not None:
            fn(line)
    return log


# ---------------------------------------------------------------------------------- WSL
def _note_distro(t, distro):
    if not t or not distro:
        return
    try:
        os.makedirs(RUNS_DIR, exist_ok=True)
        with open(os.path.join(RUNS_DIR, t + ".wsl"), "a", encoding="utf-8") as fh:
            fh.write(distro + "\n")
    except OSError:
        pass


def distros_of(t):
    try:
        with open(os.path.join(RUNS_DIR, t + ".wsl"), encoding="utf-8") as fh:
            return {l.strip() for l in fh if l.strip()}
    except OSError:
        return set()


def _forget(t):
    try:
        os.remove(os.path.join(RUNS_DIR, t + ".wsl"))
    except OSError:
        pass


def _is_wsl(args):
    return bool(args) and isinstance(args, (list, tuple)) and \
        os.path.basename(str(args[0])).lower() in ("wsl.exe", "wsl")


def tag_wsl(args, t):
    """wsl.exe ... --exec CMD -> wsl.exe ... --exec env SOLVERSTUDIO_JOB=<t> CMD (and note the distro)."""
    if not t or not _is_wsl(args):
        return args
    args = list(args)
    distro = args[args.index("-d") + 1] if "-d" in args[:-1] else ""
    if "--exec" in args:
        i = args.index("--exec") + 1
        if args[i:i + 2] != ["env", f"{WSL_TAG}={t}"]:
            args[i:i] = ["env", f"{WSL_TAG}={t}"]
        _note_distro(t, distro or _default_distro())
        run = current()
        if run is not None and run.tag == t:
            run.distros.add(distro or _default_distro())
    return args


def _default_distro():
    return "__default__"


_KILL = ("me=$$; for d in /proc/[0-9]*; do p=${d#/proc/}; [ \"$p\" = \"$me\" ] && continue; "
         "if tr '\\0' '\\n' < $d/environ 2>/dev/null | grep -qx '%s=%s'; then kill -%s $p 2>/dev/null; fi; done; true")
_CPU = ("for d in /proc/[0-9]*; do if tr '\\0' '\\n' < $d/environ 2>/dev/null | grep -qx '%s=%s'; then "
        "awk '{print $14+$15}' $d/stat 2>/dev/null; fi; done | awk '{s+=$1} END {print s+0}'")


def _wsl_cmd(distro, script):
    base = ["wsl.exe"] + ([] if distro == _default_distro() else ["-d", distro])
    return base + ["--exec", "sh", "-c", script]


def kill_wsl_tag(distro, t):
    """In one distro: end every Linux process whose environment carries this run's tag (TERM, then KILL)."""
    if not t or not t.startswith("ss"):
        return
    for sig, pause in (("TERM", 1.5), ("KILL", 0.0)):
        try:
            subprocess.run(_wsl_cmd(distro, _KILL % (WSL_TAG, t, sig)), capture_output=True, timeout=60,
                           creationflags=NOWIN)
        except (OSError, subprocess.TimeoutExpired):
            return
        time.sleep(pause)


def wsl_cpu(distro, t):
    """Processor time (clock ticks) of the tagged Linux processes of a run, or None."""
    try:
        r = subprocess.run(_wsl_cmd(distro, _CPU % (WSL_TAG, t)), capture_output=True, text=True, timeout=60,
                           creationflags=NOWIN)
        return float((r.stdout or "0").strip().splitlines()[-1])
    except (OSError, subprocess.TimeoutExpired, ValueError, IndexError):
        return None


# ---------------------------------------------------------------------------------- the program's job object
_JOB = None


def _job():
    """A Windows job object that ends every process in it when SolverStudio's own process ends - however it ends
    (closed, crashed, killed from the Task Manager): a solver never outlives the program that started it (found
    2026-12-14: an ElmerSolver kept running after its parent Python was killed). Processes a solver starts join the job
    by themselves. None elsewhere or when Windows refuses (then the old behaviour)."""
    global _JOB
    if _JOB is not None or sys.platform != "win32":
        return _JOB or None
    try:
        import ctypes
        from ctypes import wintypes
        k32 = ctypes.WinDLL("kernel32", use_last_error=True)
        k32.CreateJobObjectW.restype = wintypes.HANDLE
        k32.CreateJobObjectW.argtypes = (wintypes.LPVOID, wintypes.LPCWSTR)
        k32.SetInformationJobObject.argtypes = (wintypes.HANDLE, ctypes.c_int, wintypes.LPVOID, wintypes.DWORD)
        k32.AssignProcessToJobObject.argtypes = (wintypes.HANDLE, wintypes.HANDLE)

        class _BASIC(ctypes.Structure):
            _fields_ = [("PerProcessUserTimeLimit", ctypes.c_int64), ("PerJobUserTimeLimit", ctypes.c_int64),
                        ("LimitFlags", wintypes.DWORD), ("MinimumWorkingSetSize", ctypes.c_size_t),
                        ("MaximumWorkingSetSize", ctypes.c_size_t), ("ActiveProcessLimit", wintypes.DWORD),
                        ("Affinity", ctypes.c_size_t), ("PriorityClass", wintypes.DWORD),
                        ("SchedulingClass", wintypes.DWORD)]

        class _IO(ctypes.Structure):
            _fields_ = [(n, ctypes.c_uint64) for n in ("r", "w", "o", "rb", "wb", "ob")]

        class _EXT(ctypes.Structure):
            _fields_ = [("Basic", _BASIC), ("Io", _IO), ("ProcessMemoryLimit", ctypes.c_size_t),
                        ("JobMemoryLimit", ctypes.c_size_t), ("PeakProcessMemoryUsed", ctypes.c_size_t),
                        ("PeakJobMemoryUsed", ctypes.c_size_t)]
        h = k32.CreateJobObjectW(None, None)
        if not h:
            _JOB = False
            return None
        info = _EXT()
        info.Basic.LimitFlags = 0x2000          # JOB_OBJECT_LIMIT_KILL_ON_JOB_CLOSE
        if not k32.SetInformationJobObject(h, 9, ctypes.byref(info), ctypes.sizeof(info)):   # extended limits
            _JOB = False
            return None
        _JOB = (k32, h)                          # the handle stays open for the program's lifetime
        return _JOB
    except Exception:  # noqa: BLE001
        _JOB = False
        return None


def _join_job(p):
    j = _job()
    if not j:
        return
    try:
        k32, h = j
        k32.AssignProcessToJobObject(h, int(p._handle))
    except Exception:  # noqa: BLE001 - not in the job: it behaves as before
        pass


def _start(args, kw):
    """subprocess.Popen, but the process is in the program's job object before its first instruction: it is created
    suspended, put into the job and then set going, as Microsoft describes it. Until 2026-12-25 it was put into the job when
    it ran already, and what it had started by then stayed outside the job: such a process outlived a program that was killed
    (tests/check_runctl.py R10)."""
    if not _job():
        return subprocess.Popen(args, **kw)
    p = subprocess.Popen(args, **dict(kw, creationflags=kw.get("creationflags", 0) | 0x4))      # CREATE_SUSPENDED
    try:
        _join_job(p)
    finally:
        _set_going(p)
    return p


def _set_going(p):
    """Resume a process created suspended (Popen has closed the handle of its thread, so the process as a whole)."""
    import ctypes
    try:
        resume = ctypes.WinDLL("ntdll").NtResumeProcess
        resume.argtypes = (ctypes.c_void_p,)
        if resume(int(p._handle)) == 0:
            return
        _psutil().Process(p.pid).resume()
    except Exception as e:  # noqa: BLE001 - it would stand still for ever
        p.kill()
        raise OSError(f"Windows did not let the program start: {e}") from e


def window_first():
    """The calling thread, the one that draws the window, goes one step before the solvers: the window answers while they
    use every processor. Each window program calls it once, at its start."""
    if sys.platform != "win32":
        return False
    import ctypes
    k = ctypes.WinDLL("kernel32")
    k.GetCurrentThread.restype = ctypes.c_void_p
    return bool(k.SetThreadPriority(ctypes.c_void_p(k.GetCurrentThread()), 1))       # THREAD_PRIORITY_ABOVE_NORMAL


# ---------------------------------------------------------------------------------- starting processes
def popen(args, run=None, **kw):
    """subprocess.Popen for a run's process: recorded with the run, tagged for WSL, refused once stopped."""
    run = run if run is not None else current()
    if run is not None:
        run.check()
    t = run.tag if run is not None else os.environ.get(TAG_ENV, "")
    env = dict(kw.pop("env", None) or os.environ)
    env.setdefault("OMP_NUM_THREADS", MATH_THREADS)
    kw["env"] = env
    if t:
        env[TAG_ENV] = t
        env.setdefault("PYTHONUNBUFFERED", "1")      # progress lines arrive as they are printed (watchdog)
        args = tag_wsl(args, t)
    kw.setdefault("creationflags", NOWIN)
    if run is not None:
        kw["creationflags"] |= SOLVER_PRIORITY
    p = _start(args, kw)
    if run is not None:
        run.add_process(p)
    return p


def _decode(b, text, encoding, errors):
    if b is None or not text:
        return b
    # Without a named encoding: UTF-8 if it is UTF-8, else the code page of this Windows. (errors="replace" by default: a
    # program printing UTF-8 - Gmsh with a CAD path like "Łożysko.step" - must not turn a finished run into a
    # UnicodeDecodeError; found 2026-12-13)
    s = None
    if encoding is None:
        with contextlib.suppress(UnicodeDecodeError):
            s = b.decode("utf-8")
    if s is None:
        s = b.decode(encoding or locale.getencoding(), errors or "replace")
    return s.replace("\r\n", "\n").replace("\r", "\n")


def _own_python(args):
    """Is it a Python program of this installation?"""
    a = args[0] if isinstance(args, (list, tuple)) and args else args
    return os.path.normcase(str(a)) == os.path.normcase(sys.executable)


def run(args, input=None, capture_output=False, timeout=None, check=False, text=None, universal_newlines=None,
        encoding=None, errors=None, run=None, **kw):
    """subprocess.run for a run's process, with the same results, plus: output is read as it comes (signs of life
    for the watchdog), Stop ends the whole process tree and raises Stopped, a timeout ends the whole tree (not just
    the top process) and raises subprocess.TimeoutExpired."""
    the_run = run if run is not None else current()
    text = bool(text or universal_newlines or encoding or errors)
    if capture_output:
        kw["stdout"] = kw["stderr"] = subprocess.PIPE
    if input is not None:
        kw["stdin"] = subprocess.PIPE
    if text and encoding is None and _own_python(args):
        # its messages come as UTF-8: the code page of Windows has no "³" in Poland or China and no "Ł" in the west, and
        # such a sign was lost in the message box ("volumes 1, 0.125 cm\ufffd", 2026-12-25)
        kw["env"] = dict(kw.get("env") or os.environ)
        kw["env"].setdefault("PYTHONIOENCODING", "utf-8")
    p = popen(args, run=the_run, **kw)
    chunks = {"out": [], "err": []}

    def reader(stream, key):
        try:
            fd = stream.fileno()
            while True:
                b = os.read(fd, 65536)
                if not b:
                    break
                chunks[key].append(b)
                if the_run is not None:
                    the_run.touch()
        except (OSError, ValueError):
            pass
    readers = []                            # (pipe, its reader thread)
    if p.stdout is not None:
        readers.append((p.stdout, threading.Thread(target=reader, args=(p.stdout, "out"), daemon=True)))
    if p.stderr is not None:
        readers.append((p.stderr, threading.Thread(target=reader, args=(p.stderr, "err"), daemon=True)))
    for _s, r in readers:
        r.start()
    if input is not None:
        data = input.encode(encoding or locale.getpreferredencoding(False)) if isinstance(input, str) else input

        def feed():
            try:
                p.stdin.write(data)
                p.stdin.close()
            except OSError:
                pass
        threading.Thread(target=feed, daemon=True).start()
    t0 = time.time()
    try:
        while p.poll() is None:
            if the_run is not None and the_run.stopped:
                the_run._kill_windows()
                raise Stopped(the_run.reason or "Stopped by the user")
            if timeout is not None and time.time() - t0 > timeout:
                _kill_tree(p, the_run)
                raise subprocess.TimeoutExpired(args, timeout)
            try:
                p.wait(0.2)
            except subprocess.TimeoutExpired:
                pass
    except BaseException:
        if p.poll() is None:
            _kill_tree(p, the_run)
        raise
    # the pipes end with the process - unless a descendant that inherited them still holds them open: then wait 10 s in
    # all and leave its reader be (a daemon thread, it ends with the pipe). Closing a pipe that another thread is still
    # reading blocks on Windows until that read returns: run() waited as long as the descendant lived, the 10 s limit
    # notwithstanding (review 2026-12-24: 40 s for a grandchild that slept 40 s)
    t_end = time.time() + 10
    for _s, r in readers:
        r.join(max(0.0, t_end - time.time()))
    for s, r in readers:
        if r.is_alive():
            continue
        try:
            s.close()
        except OSError:
            pass
    out = b"".join(chunks["out"]) if p.stdout is not None else None
    err = b"".join(chunks["err"]) if p.stderr is not None else None
    cp = subprocess.CompletedProcess(args, p.returncode, _decode(out, text, encoding, errors),
                                     _decode(err, text, encoding, errors))
    if the_run is not None and the_run.stopped:
        raise Stopped(the_run.reason or "Stopped by the user")
    if check:
        cp.check_returncode()
    return cp


def _kill_tree(p, the_run=None):
    """End one process and its descendants (by PID; psutil refuses a reused PID)."""
    ps = _psutil()
    if ps is None:
        subprocess.run(["taskkill", "/PID", str(p.pid), "/T", "/F"], capture_output=True, creationflags=NOWIN)
        return
    try:
        top = ps.Process(p.pid)
        procs = [top] + top.children(recursive=True)
    except Exception:  # noqa: BLE001
        procs = []
    for q in procs:
        try:
            q.kill()
        except Exception:  # noqa: BLE001
            pass
    if procs:
        ps.wait_procs(procs, timeout=3)


# ---------------------------------------------------------------------------------- watchdog
_wd = None


def _start_watchdog():
    global _wd
    if _wd is not None and _wd.is_alive():
        return
    _wd = threading.Thread(target=_watch, name="solverstudio-watchdog", daemon=True)
    _wd.start()


WATCH_EVERY = 5.0


def _watch():
    while True:
        time.sleep(WATCH_EVERY)
        with _active_lock:
            runs = list(_active)
        for r in runs:
            try:
                look(r)
            except Exception:  # noqa: BLE001 - the watchdog must never die
                pass


def look(r, now=None):
    """One watchdog look at a run: a sign of life from its processor time, or the verdict 'hung'."""
    if r.state != "running":
        return
    now = now or time.time()
    looked, r._looked = getattr(r, "_looked", now), now
    if now - looked > 120:                    # the PC slept (looks come every few seconds): that time is not silence
        r.touch()
        return
    cpu = r.cpu_seconds()                    # keeps the descendant snapshots fresh as well
    if cpu < r._cpu:
        # a process that had used processor time has ended (the total counts live processes only): the baseline
        # follows it down, so the next stage's own computing counts again (found 2026-12-13: a quiet stage after a
        # long one stayed below the old total and was stopped as hung)
        r._cpu = cpu
    if cpu > r._cpu + 0.5:                    # its Windows processes are computing (quietly)
        r._cpu = cpu
        r.touch()
        return
    limit = r.hang_limit()
    if now - r.last_active < limit:
        return
    # silent that long: is the Linux side computing? (asked at most every quarter of the limit)
    if now - r._checked < limit / 4.0:
        return
    r._checked = now
    ds = r.distros | distros_of(r.tag)
    if ds:
        tot, known = 0.0, False
        for d in ds:
            c = wsl_cpu(d, r.tag)
            if c is not None:
                tot += c
                known = True
        if not known:                         # the question itself failed: no evidence either way, ask later
            return
        if r._wsl_cpu is not None and tot < r._wsl_cpu:      # an earlier Linux process ended (as above)
            r._wsl_cpu = tot
            return                            # measure the new baseline's progress at the next look
        if r._wsl_cpu is not None and tot > r._wsl_cpu + 1:
            r._wsl_cpu = tot
            r.touch()
            return
        if r._wsl_cpu is None:
            r._wsl_cpu = tot
            if tot > 0:                       # first look: give it one more quarter to show progress
                return
    who = r.stage or "the solver"
    span = f"{limit / 60:.0f} min" if limit >= 120 else f"{limit:.0f} s"
    r.stop(f"{who} gave no sign of life (no output, no processor time) for {span} - it was stopped as hung",
           hung=True)
