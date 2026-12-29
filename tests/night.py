"""The long tests, overnight on this PC. The short ones run on GitHub, the night has the other cases of run_all.py:
recorded above 5 minutes, never timed, or with a part that needs WSL or the graphics card.

    python tests/night.py [--until 07:00] [--now]           work until then (tests/night_task.ps1 starts it at 23:30)
    python tests/night.py --plan [--at 23:30] [--free 20]   print what a night would do; nothing is run

* At most 2 cases at once, of them 1 window test and 1 flow or graphics-card test. A test that judges speed (a window
  that must not pause, a watchdog of 3 s) runs alone.
* A case starts when its memory (the recorded peak, else 4 GB) plus 4 GB is free, 12 GB is free on the disk, the PC is
  on mains power, other programs leave it a processor and - without --now - nobody has touched the keyboard or the
  mouse for 10 minutes. Else it waits.
* It starts only when it can finish by --until. Cases of more than half a night never fit two to a night, so they start
  first, one per night, in turn; those of more than 5 hours may use the two hours after --until as well.
* Order: interrupted last time, then never run or failed, then the oldest result. A case runs once a night.
* From --until on nothing starts. What still runs two hours later is ended, with everything it started: INTERRUPTED,
  neither pass nor fail. So is what a crash of this program or of the PC cut short, a case that met its own time limit
  while other programs kept the processor busy, and one that failed after the PC had slept in the middle of it.
* A case is taken back, and waits, when the PC runs out of memory or disk space while it runs.

Results go to test_results.json, as from run_all.py. To read: tests/_out/NIGHT_REPORT.md. In tests/_out/night/:
state.json (survives a crash or restart), night.log (what happened when), logs/ (each case's last output) and, put there
by hand, NO_WSL (an empty file: keep out of WSL, for example while its disk image is copied).
Exit code: 0 nothing failed, 1 a case failed, 2 could not work, 3 another copy is running.
"""
import argparse
import collections
import contextlib
import ctypes
import datetime
import functools
import json
import os
import re
import shutil
import subprocess
import sys
import time
import traceback

import psutil

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_all as R  # noqa: E402

DIR = os.path.join(R.OUT, "night")
STORE = R.STORE
REPORT = os.path.join(R.OUT, "NIGHT_REPORT.md")
SPLIT = os.path.join(HERE, "ci", "short_tests.json")         # which cases run on GitHub
PY = re.sub(r"pythonw(?=\.exe$)", "python", sys.executable, flags=re.I)     # (the hidden task runs on pythonw.exe)

AT_ONCE = 2
PRIORITY = subprocess.NORMAL_PRIORITY_CLASS     # below normal was the plan, but Windows then kept the work from idle
#                             processors (2026-12-25: a study took 608 s instead of 23 s, a program 29 s to start)
NEED = 4.0                  # GB a case is given while its peak memory is not known
RESERVE = 4.0               # GB that stay free on top of what the cases need
DISK = 12.0                 # GB
IDLE = 600.0                # s without a key or mouse movement
ROOM = 0.5                  # share of a processor that work of our priority must get. On a PC that others kept busy it
#                             got 0.12 to 0.42 (2026-12-25): a test would only have met its time limit
SHORT = 300.0               # s: recorded above it, a case is not for GitHub
NIGHT = 7.5 * 3600          # s, 23:30 to 07:00
BIG = NIGHT / 2             # s: longer cases take turns, one per night. All of them use the flow / graphics-card slot
#                             today: behind one of them verify_flow_plate (4.1 h) would never find a night of its own
LONG = 5 * 3600             # s: these may run on after --until
GRACE = 2 * 3600            # s from --until to the hard stop
LOOK, REST = 2.0, 30.0      # s between two looks, while a case runs / while nothing runs
LOW = 5                     # looks in a row with too little memory or disk space before a case is taken back
BACK = 2                    # times a case is taken back in one night

WINDOW = re.compile(r"\bQApplication\(")                      # in a test's source: it opens windows
FLOW = re.compile(r"openfoam|\bsu2\b|flowstudio|sph3d|mitsuba|illum", re.I)      # flow solvers or the graphics card
# tests with a part that runs nowhere else (read in the tests, 2026-12-24); GitHub has neither
NEEDS_WSL = {"perf_dem_threads", "check_runctl", "bench_antennas", "bench_rf_wall", "bench_systems",
             "bench_radiation_b9", "gui_smoke_radiation_b9", "gui_smoke_antenna_types", "gui_smoke_param",
             "check_jit_cache"}
NEEDS_CARD = {"bench_sph3d", "gui_smoke_sph3d", "bench_illumination --mitsuba=gpu"}
# tests that judge how fast the program answers: beside other tests they judge the load as well (2026-12-24:
# check_runctl R6 failed on the busy PC and passed on a rerun; gui_smoke_electronics met a pause of 2.33 s beside two
# tests, 0.10 s two days before, 2 s allowed). Together they take 67 min.
ALONE = {"check_runctl", "check_stop_native_flow", "gui_abuse_all", "gui_smoke_antenna_types", "gui_smoke_electronics",
         "gui_smoke_param", "gui_smoke_results_motion", "gui_smoke_robust"}


# ---------------------------------------------------------------------------------- the PC
@functools.lru_cache(None)
def _k32():
    k, h, p, d = ctypes.WinDLL("kernel32", use_last_error=True), ctypes.c_void_p, ctypes.c_void_p, ctypes.c_uint32
    k.CreateJobObjectW.restype, k.CreateJobObjectW.argtypes = h, (p, p)
    k.SetInformationJobObject.argtypes = (h, d, p, d)
    k.QueryInformationJobObject.argtypes = (h, d, p, d, p)
    k.AssignProcessToJobObject.argtypes = (h, h)
    k.TerminateJobObject.argtypes = (h, d)
    k.CloseHandle.argtypes = (h,)
    k.GlobalMemoryStatusEx.argtypes = (p,)
    k.SetThreadExecutionState.argtypes = (d,)
    k.QueryUnbiasedInterruptTime.argtypes = (p,)
    k.GetTickCount.restype = d
    return k


class _JobLimits(ctypes.Structure):         # JOBOBJECT_EXTENDED_LIMIT_INFORMATION (all we set is `flags`)
    _fields_ = [("times", ctypes.c_int64 * 2), ("flags", ctypes.c_uint32), ("sets", ctypes.c_size_t * 2),
                ("count", ctypes.c_uint32), ("affinity", ctypes.c_size_t), ("classes", ctypes.c_uint32 * 2),
                ("io", ctypes.c_uint64 * 6), ("memory", ctypes.c_size_t * 4)]


class _JobPids(ctypes.Structure):           # JOBOBJECT_BASIC_PROCESS_ID_LIST
    _fields_ = [("assigned", ctypes.c_uint32), ("listed", ctypes.c_uint32), ("pid", ctypes.c_size_t * 4096)]


class _Memory(ctypes.Structure):            # MEMORYSTATUSEX
    _fields_ = [("size", ctypes.c_uint32), ("load", ctypes.c_uint32), ("ram", ctypes.c_uint64),
                ("ram_free", ctypes.c_uint64), ("commit", ctypes.c_uint64), ("commit_free", ctypes.c_uint64),
                ("virtual", ctypes.c_uint64 * 3)]


class _LastInput(ctypes.Structure):
    _fields_ = [("size", ctypes.c_uint32), ("tick", ctypes.c_uint32)]


class Job:
    """A running case with everything it starts, in a job object of Windows: what the case leaves behind ends with it,
    and all of it ends with this program, however that ends."""

    def __init__(self, case, log, env):
        self.log, self.peak, k = log, 0.0, _k32()
        self.job = k.CreateJobObjectW(None, None)
        limits, self.p = _JobLimits(flags=0x2000), None                         # KILL_ON_JOB_CLOSE
        try:
            if not k.SetInformationJobObject(self.job, 9, ctypes.byref(limits), ctypes.sizeof(limits)):
                raise ctypes.WinError(ctypes.get_last_error())
            # started suspended (0x4): the first thing the venv's python.exe does is to start the real Python,
            # which must find itself in the job already
            with open(log + ".out", "wb") as out, open(log + ".err", "wb") as err:
                self.p = subprocess.Popen(R.case_cmd(case, PY), cwd=case[3], env=env, stdin=subprocess.DEVNULL,
                                          stdout=out, stderr=err,
                                          creationflags=0x4 | subprocess.CREATE_NO_WINDOW | PRIORITY)
            if not k.AssignProcessToJobObject(self.job, int(self.p._handle)):
                raise ctypes.WinError(ctypes.get_last_error())
            top = psutil.Process(self.p.pid)
            self.pid, self.born = top.pid, top.create_time()
            top.resume()
        except BaseException:
            if self.p:
                self.p.kill()
            self.end()
            raise

    def poll(self):
        """The case's exit code, None while it runs."""
        return self.p.poll()

    def pids(self):
        got = _JobPids()
        _k32().QueryInformationJobObject(self.job, 3, ctypes.byref(got), ctypes.sizeof(got), None)
        return list(got.pid[:got.listed])

    def memory(self):
        """GB the whole tree holds now; `peak` keeps the most seen (also a single program's peak between two looks)."""
        now = 0
        for pid in self.pids():
            try:
                m = psutil.Process(pid).memory_info()
            except psutil.Error:
                continue
            now += m.rss
            self.peak = max(self.peak, m.peak_wset / 1e9)
        self.peak = max(self.peak, now / 1e9)
        return now / 1e9

    def end(self):
        """End what is left of the tree."""
        if self.job:
            _k32().TerminateJobObject(self.job, 1)
            t0 = time.time()
            while self.pids() and time.time() - t0 < 30:
                time.sleep(0.05)
            _k32().CloseHandle(self.job)
            self.job = None

    def output(self):
        """What run_all.run_case returns: the output, then the error output."""
        txt = []
        for ext in (".out", ".err"):
            try:
                with open(self.log + ext, errors="replace") as fh:
                    txt.append(fh.read())
            except OSError as e:                               # (what nobody has read cannot count as a pass)
                txt.append(f"FAIL: the output could not be read: {e}")
        return "\n".join(txt)


def scripts(p):
    """The Python scripts in the command line of a program (psutil.Process), in small letters."""
    if not p.name().lower().startswith("python"):
        return ()
    return [os.path.basename(a).lower() for a in p.cmdline() if a.lower().endswith(".py")]


class World:
    """All the runner asks of this PC and does to it. --plan and tests/check_night.py put a made-up PC in its place."""

    def __init__(self):
        self._others = (0.0, {})            # time of the last look, {program: its scripts}

    def now(self):
        return time.time()

    def clock(self):
        """Seconds the PC has been awake. This clock of Windows stands still while the PC sleeps (by 3.00 h in a standby
        of 3 h 04 min, 2026-12-25); Python's go on."""
        t = ctypes.c_uint64()
        _k32().QueryUnbiasedInterruptTime(ctypes.byref(t))
        return t.value / 1e7

    def sleep(self, seconds):
        time.sleep(seconds)

    def free_gb(self):
        """Memory a program can still get: free RAM, or what Windows can still promise (RAM + page file) if that is
        less; with either used up programs fail."""
        m = _Memory(size=ctypes.sizeof(_Memory))
        if not _k32().GlobalMemoryStatusEx(ctypes.byref(m)):
            return 0.0
        return min(m.ram_free, m.commit_free) / 1e9

    def disk_gb(self):
        return shutil.disk_usage(HERE).free / 1e9

    def mains(self):
        b = psutil.sensors_battery()
        return b is None or bool(b.power_plugged)

    def idle(self):
        """Seconds since the last key or mouse movement (0 when Windows does not say)."""
        i = _LastInput(size=ctypes.sizeof(_LastInput))
        if not ctypes.windll.user32.GetLastInputInfo(ctypes.byref(i)):
            return 0.0
        return ((_k32().GetTickCount() - i.tick) & 0xFFFFFFFF) / 1000

    def room(self):
        """The share of a processor that work of this program's priority gets now, 1 for all it asks for: the worst of
        three tries. Measured, because Windows' own figure does not tell: 51 % busy, with 15 to 64 threads waiting for
        a processor (2026-12-25)."""
        worst = 1.0
        for k in range(3):
            time.sleep(bool(k))
            t, c = time.perf_counter(), time.process_time()
            while time.process_time() - c < 0.1 and time.perf_counter() - t < 2:
                pass
            worst = min(worst, (time.process_time() - c) / (time.perf_counter() - t))
        return worst

    def awake(self, on):
        """Keep the PC, not the screen, from going to sleep. Windows drops the request when this program ends."""
        _k32().SetThreadExecutionState(0x80000000 | bool(on))         # ES_CONTINUOUS | ES_SYSTEM_REQUIRED

    def no_wsl(self):
        return (os.environ.get("SOLVERSTUDIO_NO_WSL", "") not in ("", "0")
                or os.path.exists(os.path.join(DIR, "NO_WSL")))

    def others(self):
        """The Python scripts that programs on this PC are running, or waiting to run, now: two copies of one test write
        into the same folder."""
        t, known = self._others
        if time.time() - t > 20:
            # A psutil.Process is a number and a start time. The number alone will not do: Windows soon gives it to
            # another program (9 times in 150 s, 2026-12-25), and psutil.process_iter goes on with the old one's name
            now = {}
            for pid in psutil.pids():
                with contextlib.suppress(psutil.Error):
                    p = psutil.Process(pid)
                    now[p] = known[p] if p in known else scripts(p)
            self._others = time.time(), now
        return {s for got in self._others[1].values() for s in got}

    def commit(self):
        return R.code_state()

    def start(self, c, log):
        env = R.case_env()
        env.setdefault("SOLVERSTUDIO_SETTINGS", "SolverStudioTest")        # never the owner's own settings
        if self.no_wsl():
            env["SOLVERSTUDIO_NO_WSL"] = "1"
        return Job(c.case, log, env)

    def end_old(self, pid, born):
        """End a case that outlived a crashed runner (the job object prevents it), if that pid is still the case."""
        with contextlib.suppress(psutil.Error):
            if abs(psutil.Process(pid).create_time() - born) < 1:
                R.kill_tree(pid)


# ---------------------------------------------------------------------------------- the cases
class Case:
    """A case of run_all.CASES and what the rules need to know about it."""

    def __init__(self, case):
        self.case, self.name, self.limit = case, case[0], float(case[4])
        self.script = os.path.basename(case[1]).lower()
        self.label = " ".join([os.path.splitext(os.path.basename(case[1]))[0], *case[2]])
        self.log = re.sub(r"[^\w.=+-]+", "_", self.label)[:100]
        try:
            with open(R.case_cmd(case)[1], encoding="utf-8", errors="replace") as fh:
                src = fh.read()
        except OSError:
            src = ""
        self.window, self.flow = bool(WINDOW.search(src)), bool(FLOW.search(src))
        mine = {self.label, self.label.split(" ")[0]}
        self.wsl, self.card, self.alone = bool(mine & NEEDS_WSL), bool(mine & NEEDS_CARD), bool(mine & ALONE)


def recorded(entry):
    """Seconds a case takes by its record, None if it was never timed. The last pass counts too: a run that failed may
    have ended early."""
    return max(entry["dt"], (entry.get("passed") or {}).get("dt", 0.0)) if entry else None


def on_github(path):
    """The cases the short test run on GitHub covers, as the split file lists them: {"run": [...]}, each a case's name
    or its script and arguments, as text or as {"name": ..} / {"script": .., "args": [..]}. None without the file."""
    try:
        with open(path, encoding="utf-8") as fh:
            rows = json.load(fh)["run"]
    except FileNotFoundError:
        return None
    got = set()
    for row in rows:
        if isinstance(row, dict):
            row = row.get("name") or " ".join([row["script"], *row.get("args", [])])
        got |= {row, re.sub(r"^(?:.*/)?(\w+)\.py\b", r"\1", row.replace("\\", "/"))}
    return got


def night_cases(store, cases=None, split=None):
    """(the night's cases, how they were chosen)."""
    cases = [Case(c) for c in (R.CASES if cases is None else cases)]
    rule = "recorded above 5 minutes, never timed, or needing WSL or the graphics card"
    split = SPLIT if split is None else split
    try:
        short = on_github(split)
        if short is not None and not any({c.name, c.label} & short for c in cases):
            raise ValueError("it names no case of run_all.py")
    except (ValueError, KeyError, TypeError, AttributeError, OSError) as e:
        short, rule = None, f"{rule} ({os.path.basename(split)} could not be used: {e})"
    if short is not None:
        return ([c for c in cases if c.wsl or c.card or not {c.name, c.label} & short],
                f"not in the run list of {os.path.basename(split)}, or needing WSL or the graphics card")
    return [c for c in cases if c.wsl or c.card or (recorded(store.get(c.name)) or 1e9) > SHORT], rule


# ---------------------------------------------------------------------------------- texts
def hm(t):
    return time.strftime("%H:%M", time.localtime(t))


def stamp(t):
    return time.strftime("%Y-%m-%d %H:%M", time.localtime(t))


@functools.lru_cache(None)
def epoch(when):
    """The time of a result ('2026-12-24 13:53'), 0 for none."""
    return time.mktime(time.strptime(when, "%Y-%m-%d %H:%M")) if when else 0.0


def span(s):
    m = round(s / 60)
    return f"{s:.0f} s" if s < 90 else f"{m} min" if m < 120 else f"{m // 60} h {m % 60:02d} min"


def next_time(text, after):
    """The next HH:MM after the time `after` (local time, also across a clock change)."""
    h, m = (int(x) for x in text.split(":"))
    d = datetime.datetime.fromtimestamp(after)
    t = datetime.datetime.combine(d.date(), datetime.time(h, m))
    return (t if t.timestamp() > after else t + datetime.timedelta(days=1)).timestamp()


# ---------------------------------------------------------------------------------- the night
class Running:
    """A case that runs. start, clock: World.now and World.clock at its start; gb: the memory it holds now."""

    def __init__(self, c, job, start, clock, commit, need):
        self.c, self.job, self.start, self.clock, self.commit, self.need = c, job, start, clock, commit, need
        self.gb = 0.0


class Night:
    def __init__(self, cases, until, world=None, any_time=False, folder=None, store=None, report=None, rule=""):
        self.world, self.any_time, self.rule = world or World(), any_time, rule
        self.folder, self.store_path, self.report_path = folder or DIR, store or STORE, report or REPORT
        self.cases, self.until, self.hard = cases, until, until + GRACE
        self.running, self.waits, self.low, self.closing, self.stuck, self._said = [], {}, 0, "", "", ""
        self.store, self._read, self.damaged, self.again = {}, None, False, 0.0
        # done: ran tonight; big: tonight's case of more than half a night; off / back: not again tonight / taken back;
        # ran: tonight's results; idle: seconds without a running case, by reason. Kept over the nights: memo
        # (interruptions, memory needs), unrecorded (results), running (what a crash leaves)
        self.state = {"until": until, "begun": self.world.now(), "done": [], "big": None, "off": {}, "back": {},
                      "ran": [], "idle": {}, "memo": {}, "unrecorded": {}, "running": {}}
        self.load()

    def file(self, name):
        return os.path.join(self.folder, name)

    # -------------------------------------------------------------- what is written (PlannedNight: nothing)
    def prepare(self):
        os.makedirs(self.file("logs"), exist_ok=True)
        with contextlib.suppress(OSError):
            if os.path.getsize(self.file("night.log")) > 1e6:
                os.replace(self.file("night.log"), self.file("night.old.log"))
        if self.damaged:
            with contextlib.suppress(OSError):
                os.replace(self.file("state.json"), self.file("state.damaged.json"))
            self.say("state.json was damaged (kept as state.damaged.json): earlier interruptions are forgotten")

    def say(self, text):
        line = f"{stamp(self.world.now())}  {text}"
        print(line, flush=True)
        with contextlib.suppress(OSError):
            with open(self.file("night.log"), "a", encoding="utf-8") as fh:
                fh.write(line + "\n")

    def save(self):
        try:
            R.write_whole(self.file("state.json"), json.dumps(self.state, indent=1))
        except OSError as e:
            self.say(f"state.json could not be written: {e}")

    def record(self):
        """Hand the results to test_results.json. One that cannot be written now stays in the state for the next try."""
        for name, entry in list(self.state["unrecorded"].items()):
            try:
                self.store = R.record(name, entry, self.store_path, wait=20)
                del self.state["unrecorded"][name]
            except (OSError, ValueError) as e:
                self.say(f"not recorded yet, kept for the next try: {name[:60]} - {e}")

    def report(self):
        try:
            R.write_whole(self.report_path, "\n".join(self.report_lines()) + "\n")
        except Exception as e:  # noqa: BLE001 - a report is not worth ending the night and its running cases
            self.say(f"the report could not be written: {type(e).__name__}: {e}")

    def summary(self):
        """run_all.py's report, with tonight's results in it."""
        try:
            R.write_report(datetime.datetime.fromtimestamp(self.state["begun"]), self.store_path,
                           os.path.join(os.path.dirname(self.report_path), "TEST_REPORT.md"))
        except (OSError, ValueError) as e:
            self.say(f"TEST_REPORT.md could not be written: {e}")

    # -------------------------------------------------------------- what is read
    def load(self):
        old = {}
        try:
            with open(self.file("state.json"), encoding="utf-8") as fh:
                old = json.load(fh)
        except FileNotFoundError:
            pass
        except ValueError:
            self.damaged = True
        always = ("memo", "unrecorded", "running")             # (the rest only when the same night goes on)
        same = old.get("until") == self.until
        self.state.update({k: old[k] for k in self.state if k in old and (same or k in always)})
        self.read_store()

    def read_store(self):
        """Take in what other runners have recorded since the last look."""
        with contextlib.suppress(FileNotFoundError):
            t = os.stat(self.store_path).st_mtime_ns
            if t != self._read:
                self.store, self._read = R.load_results(self.store_path), t

    # -------------------------------------------------------------- what is known of a case
    def entry(self, c):
        return self.state["unrecorded"].get(c.name) or self.store.get(c.name)

    def cut_since(self, name):
        """What is kept of the interruptions since the case's last result (whoever got that): {} for none."""
        m, e = self.state["memo"].get(name, {}), self.state["unrecorded"].get(name) or self.store.get(name)
        return m if m.get("cut_at", 0) > (epoch(e["when"]) if e else 0) else {}

    def seconds(self, c):
        """Seconds the case takes, None if never timed. Cut short after more than its record, it takes at least that."""
        s, ran = recorded(self.entry(c)), self.cut_since(c.name).get("ran", 0.0)
        return max(s, ran) if s is not None else ran if ran > SHORT else None

    def estimate(self, c):
        return min(c.limit, self.seconds(c) or c.limit)

    def need(self, c):
        """GB to keep free for a case. The Linux side of one that uses WSL is not in the measured peak."""
        peak, back = (self.entry(c) or {}).get("peak_gb"), self.state["memo"].get(c.name, {}).get("need", 0.0)
        return max(peak or NEED, back, NEED if c.wsl else 0.0)

    def rank(self, c):
        """(group, time of the last try): interrupted since its last result, then never run or failed, then passed. One
        interrupted twice in a row goes back into its group: otherwise it would take the first place every night."""
        e, m = self.entry(c), self.cut_since(c.name)
        return (0 if m.get("cut") == 1 else 2 if e and e["ok"] else 1,
                m["cut_at"] if m else epoch(e["when"]) if e else 0.0)

    def ran(self, r):
        """Seconds a running case has had; those the PC slept do not count."""
        return self.world.clock() - r.clock

    def fits(self, c):
        s = self.estimate(c)
        return self.world.now() + s <= (self.hard if s > LONG else self.until)

    # -------------------------------------------------------------- what starts next
    def waiting(self):
        gone = {r.c.name for r in self.running} | set(self.state["done"])
        return sorted((c for c in self.cases if c.name not in gone), key=self.rank)

    def queue(self):
        """The cases that may still run tonight, in order."""
        big, rest, first = self.state["big"], [], []
        for c in self.waiting():
            if c.name in self.state["off"]:
                continue
            if self.estimate(c) <= BIG:
                rest.append(c)
            elif big in (None, c.name):
                first.append(c)
            else:
                self.waits[c.name] = "cases of more than half a night take turns, one per night"
        # (in turn, whether they passed or not: one that fails would keep the others out for good)
        first.sort(key=lambda c: (self.rank(c)[0] > 0, self.rank(c)[1]))
        return first + rest

    def halted(self):
        """Why nothing at all may start now."""
        if not self.world.mains():
            return "the PC runs on battery"
        if not self.any_time and self.world.idle() < IDLE:
            return "somebody uses the PC"
        disk = self.world.disk_gb()
        return f"disk: {disk:.1f} GB free, {DISK:.0f} needed" if disk < DISK else ""

    def blocked(self, c):
        """(why the case cannot start now, whether the end of our own running cases is all it waits for)."""
        for r in self.running:
            if c.alone or r.c.alone:
                return f"a test that judges speed runs alone ({r.c.label} ran)", c.alone
            for same, what in ((c.script == r.c.script, "two cases of the same script never run side by side"),
                               (c.window and r.c.window, "one window test at a time"),
                               (c.flow and r.c.flow, "one flow or graphics-card test at a time")):
                if same:
                    return f"{what} ({r.c.label} ran)", False
        if c.wsl and self.world.no_wsl():
            return "it needs WSL, which is switched off for tests now", False
        # what the running cases have not taken yet is not free
        free = self.world.free_gb() - sum(max(0.0, r.need - r.gb) for r in self.running)
        want = self.need(c) + RESERVE
        if free < want:
            return (f"memory: {free:.1f} GB free, {want - RESERVE:.1f} + {RESERVE:.0f} needed",
                    free + sum(max(r.need, r.gb) for r in self.running) >= want)
        if c.script in self.world.others():
            return "another program is running this test", False
        return "", False

    def pick(self):
        """The case to start now, or None; `waits` gets the reasons, `stuck` that of the first in line."""
        self.stuck = ""
        if len(self.running) >= AT_ONCE:
            return None
        now, halted, hold = self.world.now(), self.halted(), None
        for c in self.queue():
            before, s = self.waits.get(c.name, ""), self.estimate(c)
            if not self.fits(c):
                if "no time" not in before:
                    takes = "takes" if self.seconds(c) else "never timed, up to"
                    why = (f"no time: {span(s)} do not fit into a night, run it by hand" if s > NIGHT + GRACE else
                           f"no time from {hm(now)} on ({takes} {span(s)})")
                    self.waits[c.name] = why + (f"; before that: {before}" if before else "")
                continue
            why, ours = (halted, False) if halted else self.blocked(c)
            if not why and hold and now + s > hold[0]:
                why = f"it would delay the next in line ({hold[1]})"
            if not why:
                # (asked last, and once in half a minute: it takes a moment of work. It holds for every case)
                if now >= self.again and self.world.room() < ROOM:
                    self.again = now + REST
                if now >= self.again:
                    return c
                self.waits[c.name] = self.stuck = "the processor is busy"
                return None
            if ours and hold is None:
                # it gets the memory when one of our running cases ends, or the PC to itself when all have: until then
                # only what is finished by then goes ahead, or smaller cases would keep it waiting for ever
                ends = [now + max(0.0, self.estimate(r.c) - self.ran(r)) for r in self.running]
                hold = (max if c.alone else min)(ends), c.label
            self.waits[c.name] = why
            self.stuck = self.stuck or why
        return None

    def start(self, c):
        commit, now, clock = self.world.commit(), self.world.now(), self.world.clock()
        try:
            job = self.world.start(c, self.file(os.path.join("logs", c.log)))
        except (OSError, psutil.Error) as e:
            self.state["off"][c.name] = f"could not be started: {e}"
            self.say(f"{c.label}: could not be started: {e}")
            return self.save()
        r = Running(c, job, now, clock, commit, self.need(c))
        self.running.append(r)
        self.waits.pop(c.name, None)
        self.state["running"][c.name] = {"pid": job.pid, "born": job.born, "start": now, "commit": commit}
        if self.estimate(c) > BIG:
            self.state["big"] = c.name
        self.say(f"start  {c.label} ({span(self.seconds(c)) if self.seconds(c) else 'never timed'}, {r.need:.1f} GB)")
        self.save()
        self.report()

    # -------------------------------------------------------------- while they run
    def look(self):
        """Which running cases have ended, reached their time limit or met the hard stop?"""
        now = self.world.now()
        for r in list(self.running):
            code, r.gb, ran = r.job.poll(), r.job.memory(), self.ran(r)
            if code is None and ran < r.c.limit and now < self.hard:
                continue
            r.job.end()
            if code is None and ran < r.c.limit:
                self.cut(r, f"still running at {hm(self.hard)}, two hours after the end of the night", ran)
            elif code is None and self.world.room() < ROOM:    # (asked after its end: its own work does not count)
                why = f"not finished within its limit of {span(r.c.limit)}, on a PC that other programs kept busy"
                self.state["off"][r.c.name] = why              # (not again tonight, but first in the next night)
                self.cut(r, why, ran)
            else:
                self.finish(r, code, ran)

    def close(self, r, verdict, ran, **more):
        """A case has left the PC: into tonight's list."""
        self.running.remove(r)
        self.state["running"].pop(r.c.name, None)
        self.state["ran"].append(dict(name=r.c.name, verdict=verdict, start=r.start, end=self.world.now(), dt=ran,
                                      peak=round(r.job.peak, 2), commit=r.commit, **more))
        why = f" - {more['why']}" if "why" in more else ""
        self.say(f"{verdict}  {r.c.label}, {span(ran)}, peak {r.job.peak:.1f} GB{why}")
        self.save()
        self.report()

    def finish(self, r, code, ran):
        txt = r.job.output()
        if code is None:                                       # (as run_all.run_case does at the time limit)
            code, txt = -9, txt + "\nTIMEOUT"
        entry, bad = R.case_entry(r.c.case, code, txt, ran, when=stamp(self.world.now()), commit=r.commit,
                                  peak_gb=round(r.job.peak, 2))
        slept = self.world.now() - r.start - ran
        if slept > 60 and not entry["ok"]:
            # (a test's own time limits go on while the PC sleeps: on 2026-12-25 a run of minutes met its limit of 1 h)
            return self.cut(r, f"{entry['verdict']}, but the PC slept for {span(slept)} meanwhile", ran)
        self.state["unrecorded"][r.c.name] = entry
        self.state["done"].append(r.c.name)
        self.state["memo"].pop(r.c.name, None)
        self.save()                                            # (on disk before anything else can go wrong)
        self.record()
        last = [l for l in txt.splitlines() if l.strip()][-15:]
        self.close(r, entry["verdict"], ran, ok=entry["ok"],
                   tail=[] if entry["ok"] else [l[:200] for l in [*bad[:5], "--- last lines ---", *last]])

    def cut(self, r, why, ran):
        """INTERRUPTED says nothing about the case, so its last result stays in test_results.json."""
        self.mark_cut(r.c.name, ran)
        self.close(r, "INTERRUPTED", ran, why=why)

    def mark_cut(self, name, ran):
        before = self.cut_since(name)
        self.state["memo"].setdefault(name, {}).update(cut=before.get("cut", 0) + 1, cut_at=self.world.now(),
                                                       ran=max(ran, before.get("ran", 0.0)))

    def guard(self):
        """Too little memory or disk space left, whoever took it: our cases give theirs back before the PC suffers - the
        one furthest above what it was given, else the one started last."""
        free, disk = self.world.free_gb(), self.world.disk_gb()
        self.low = self.low + 1 if free < RESERVE / 2 or disk < DISK / 4 else 0
        if self.low < LOW or not self.running:
            return
        r = max(self.running, key=lambda r: (max(0.0, r.gb - r.need), r.start))
        r.job.end()
        n = self.state["back"][r.c.name] = self.state["back"].get(r.c.name, 0) + 1
        self.state["memo"].setdefault(r.c.name, {})["need"] = round(max(r.need, 1.25 * r.job.peak), 2)
        why = f"taken back at {hm(self.world.now())}: only {free:.1f} GB memory and {disk:.0f} GB disk space were free"
        self.waits[r.c.name] = why
        if n >= BACK:
            self.state["off"][r.c.name] = f"{why}, for the {n}. time tonight"
        self.low = 0
        self.close(r, "TAKEN BACK", self.ran(r), why=why)

    def recover(self):
        """The cases a runner that no longer exists had started."""
        for name, old in list(self.state["running"].items()):
            self.world.end_old(old["pid"], old["born"])
            del self.state["running"][name]
            self.mark_cut(name, 0.0)
            self.state["ran"].append(dict(name=name, verdict="INTERRUPTED", start=old["start"], end=None, dt=None,
                                          peak=None, commit=old["commit"],
                                          why="the night runner or the PC stopped in the middle"))
            self.say(f"INTERRUPTED  {name[:60]}: the night runner or the PC stopped in the middle")

    def nap(self):
        s = LOOK if self.running else REST
        self.world.sleep(s)
        why = "" if self.running else self.stuck.split(":")[0]
        if why:
            self.state["idle"][why] = self.state["idle"].get(why, 0) + s
            if why != self._said:
                self.say(f"nothing starts: {self.stuck}")
                self.report()
        self._said = why

    def run(self):
        w = self.world
        self.prepare()
        self.say(f"night until {stamp(self.until)}, {len(self.cases)} cases")
        try:
            self.recover()
            self.record()
            self.save()
            while True:
                self.look()
                self.guard()
                with contextlib.suppress(ValueError, OSError):  # (a damaged store: the last good copy still counts)
                    self.read_store()
                while w.now() < self.until and (c := self.pick()):
                    self.start(c)
                if not self.running and (w.now() >= self.until or not any(self.fits(c) for c in self.queue())):
                    break
                w.awake(bool(self.running) and w.mains())
                self.nap()
            self.closing = f"finished {stamp(w.now())}"
        except BaseException as e:                             # nothing may be left running behind an error or Ctrl+C
            for r in list(self.running):
                r.job.end()
                self.cut(r, f"the night runner stopped ({type(e).__name__})", 0.0)
            self.closing = f"STOPPED {stamp(w.now())} by {type(e).__name__}: {e}"
            self.say(traceback.format_exc())
            raise
        finally:
            w.awake(False)
            self.record()
            self.save()
            self.report()
            self.say(f"{self.closing}: {self.score()}")
        self.summary()
        return 1 if any(x.get("ok") is False for x in self.state["ran"]) else 0

    # -------------------------------------------------------------- the report
    def score(self):
        n = collections.Counter(x["verdict"].split(" ")[0].strip(":") for x in self.state["ran"])
        words = (("PASS", "passed"), ("FAIL", "failed"), ("SKIPPED", "skipped"), ("INTERRUPTED", "interrupted"),
                 ("TAKEN", "taken back"))
        return (", ".join(f"{n[k]} {w}" for k, w in words if n[k] or k in ("PASS", "FAIL"))
                + f"; {len(self.waiting())} of the {len(self.cases)} night cases wait")

    def report_lines(self):
        by, ran = {c.name: c for c in self.cases}, self.state["ran"]
        what = lambda name: f"`{by[name].label}` {name}" if name in by else name          # noqa: E731
        cell = lambda t: str(t).replace("|", "/").replace("\n", " ")                      # noqa: E731
        out = [f"# Night tests, {stamp(self.state['begun'])} to {stamp(self.until)}", "",
               f"**{self.score()}** - {self.closing or 'running, state of ' + stamp(self.world.now())}", "",
               f"The night's cases: {self.rule}." if self.rule else ""]
        if self.state["idle"]:
            idle = sorted(self.state["idle"].items(), key=lambda kv: -kv[1])
            out += ["", f"No case ran for {span(sum(t for _, t in idle))}: "
                        + "; ".join(f"{why} ({span(t)})" for why, t in idle) + "."]
        out += ["", "## What ran", ""]
        if ran or self.running:
            out += ["| Case | Result | Time | From - to | Peak memory | Code |", "|---|---|---|---|---|---|"]
            for x in ran:
                bold = "**" if x["verdict"] != "PASS" else ""
                wsl = " + WSL" if x["name"] in by and by[x["name"]].wsl else ""
                dt, end, peak = (("?",) * 3 if x["end"] is None else
                                 (span(x["dt"]), hm(x["end"]), f"{x['peak']:.1f} GB{wsl}"))    # (?: a crash, unknown)
                out.append(f"| {cell(what(x['name']))} | {bold}{cell(x['verdict'])}{bold} | {dt} | "
                           f"{hm(x['start'])} - {end} | {peak} | {x['commit'] or '?'} |")
            out += [f"| {cell(what(r.c.name))} | running | | {hm(r.start)} - | | {r.commit or '?'} |"
                    for r in self.running]
        else:
            out.append("Nothing.")
        for title, group in (("Failed", [x for x in ran if x.get("ok") is False]),
                             ("Interrupted or taken back (neither pass nor fail)", [x for x in ran if "why" in x])):
            if group:
                out += ["", f"## {title}"]
            for x in group:
                out += ["", f"### {what(x['name'])}", "", x.get("why") or f"{x['verdict']} after {span(x['dt'])}"]
                if x.get("tail"):
                    out += ["", "```", *x["tail"], "```"]
        if wait := self.waiting():
            out += ["", "## What waits", "", "| Case | Takes | Memory | Why it did not run |", "|---|---|---|---|"]
            for c in wait:
                s = self.seconds(c)
                why = self.state["off"].get(c.name) or self.waits.get(c.name) or "its turn has not come"
                out.append(f"| {cell(what(c.name))} | {span(s) if s else 'never timed'} | {self.need(c):.1f} GB | "
                           f"{cell(why)} |")
        out += ["", "## Last verified", "", "The oldest first. Results from before 2026-12-24 do not say which code "
                "they tested.", "", "| Case | Last passed | With | Last result |", "|---|---|---|---|"]
        rows = []
        for c in self.cases:
            e, m = self.entry(c), self.cut_since(c.name)
            p = R.last_pass(e) if e else None
            last = f"{e['verdict']}, {e['when']}" if e else "never run"
            if m:
                last += f"; INTERRUPTED {stamp(m['cut_at'])}"
            rows.append((p["when"] if p else "", f"| {cell(what(c.name))} | {p['when'] if p else '**never**'} | "
                                                 f"{(p['commit'] or 'not recorded') if p else ''} | {cell(last)} |"))
        return out + [r for _, r in sorted(rows)]


# ---------------------------------------------------------------------------------- --plan
class Planned(World):
    """A quiet PC on a clock that runs by itself: every case takes its recorded time and memory, and passes."""

    def __init__(self, start, free):
        super().__init__()
        self.t, self.free, self.jobs, self.night = start, free, [], None

    def now(self):
        return self.t

    clock = now

    def sleep(self, seconds):
        self.t += max(seconds, 30)

    def free_gb(self):
        return self.free - sum(j.peak for j in self.jobs)

    def mains(self):
        return True

    def idle(self):
        return 1e9

    def room(self):
        return 1.0

    def awake(self, on):
        pass

    def others(self):
        return ()

    def commit(self):
        return ""

    def start(self, c, log):
        self.jobs.append(PlannedJob(self, self.t + self.night.estimate(c), self.night.need(c)))
        return self.jobs[-1]


class PlannedJob:
    pid = born = 0

    def __init__(self, world, end, gb):
        self.world, self.t1, self.peak = world, end, gb

    def poll(self):
        return 0 if self.world.t >= self.t1 else None

    def memory(self):
        return self.peak

    def end(self):
        self.world.jobs.remove(self)

    def output(self):
        return ""


class PlannedNight(Night):
    """Decides like a night, writes nothing."""

    def prepare(self):
        pass

    say = lambda self, text: None                                                        # noqa: E731
    save = record = report = summary = prepare


def plan(until, at=None, free=None, any_time=False):
    """What a night would do, as text. Without --at: the next night from 23:30, or from now if it has begun."""
    now = time.time()
    start = next_time(at, now) if at else max(now, next_time("23:30", next_time(until, now) - 86400))
    world = Planned(start, World().free_gb() if free is None else free)
    store = R.load_results(STORE)
    cases, rule = night_cases(store)
    n = world.night = PlannedNight(cases, next_time(until, start), world, any_time, rule=rule)
    n.state["done"] += n.state["running"]                      # (a night that goes on right now: only what is left)
    n.state.update(running={}, ran=[])
    # (as it is known before the night: the made-up results of the plan go into the same records)
    row = {}
    for c in cases:
        s, group = n.seconds(c), n.rank(c)[0]
        known = "" if (n.entry(c) or {}).get("peak_gb") else "?"
        turn = ("interrupted", "failed" if n.entry(c) else "never run", "oldest")[group]
        takes = span(s) if s else "max. " + span(c.limit)
        row[c.name] = (f"{c.label[:56]:56s} {takes:>13s} {n.need(c):5.1f}{known:1s} GB",
                       "in turn" if n.estimate(c) > BIG else turn)
    timed = [n.seconds(c) for c in cases if n.seconds(c)]
    n.run()
    ran = sorted(n.state["ran"], key=lambda x: x["start"])
    return "\n".join([
        f"Plan for {stamp(start)} to {stamp(n.until)} (hard stop {hm(n.hard)}), nothing is run. Taken for granted: "
        f"{world.free:.1f} GB memory free, mains power, a free processor, nobody at the keyboard.",
        f"{len(cases)} night cases: {rule}.",
        f"{len(timed)} of them timed, {sum(timed) / 3600:.1f} h together; {len(cases) - len(timed)} never timed, "
        "planned with their time limit.",
        f"Memory: the recorded peak, or {NEED:.0f} GB (?) while it is not known; {RESERVE:.0f} GB more must be free.",
        "", f"{len(ran)} would run:",
        *[f"  {hm(x['start'])}-{hm(x['end'])}  {row[x['name']][0]}  {row[x['name']][1]}" for x in ran],
        "", f"{len(n.waiting())} would wait:",
        *[f"  {row[c.name][0]}  {n.waits.get(c.name, 'its turn does not come')}" for c in n.waiting()]])


def main(argv=None):
    ap = argparse.ArgumentParser(description="The long tests, overnight on this PC (see the top of tests/night.py).")
    ap.add_argument("--until", default="07:00", metavar="HH:MM", help="nothing starts after it (default 07:00)")
    ap.add_argument("--now", action="store_true", help="start also while somebody uses the PC")
    ap.add_argument("--plan", action="store_true", help="print what a night would do; nothing is run")
    ap.add_argument("--at", metavar="HH:MM", help="with --plan: the start (default 23:30, or now in a night)")
    ap.add_argument("--free", type=float, metavar="GB", help="with --plan: free memory (default: as now)")
    a = ap.parse_args(argv)
    if sys.stdout:
        sys.stdout.reconfigure(errors="replace")               # (a message must never end the night)
    for t in filter(None, (a.until, a.at)):
        if not re.fullmatch(r"([01]?\d|2[0-3]):[0-5]\d", t):
            ap.error(f"{t!r} is not a time of day like 07:00")
    if a.plan:
        print(plan(a.until, a.at, a.free, a.now))
        return 0
    os.makedirs(DIR, exist_ok=True)
    with contextlib.ExitStack() as held:
        try:
            held.enter_context(R.only_one(os.path.join(DIR, "night"), wait=0))
        except TimeoutError:
            print("tests/night.py is already running; this copy does nothing.")
            return 3
        psutil.Process().nice(PRIORITY)                        # (as its cases: World.room measures for them)
        try:
            cases, rule = night_cases(R.load_results(STORE))
            return Night(cases, next_time(a.until, time.time()), any_time=a.now, rule=rule).run()
        except Exception as e:  # noqa: BLE001 - nobody watches the hidden task: the reason goes into the report
            text = f"{stamp(time.time())}  tests/night.py could not work: {e}"
            with contextlib.suppress(OSError):
                with open(os.path.join(DIR, "night.log"), "a", encoding="utf-8") as fh:
                    fh.write(f"{text}\n{traceback.format_exc()}\n")
                R.write_whole(REPORT, f"# Night tests\n\n**{text}**\n\n```\n{traceback.format_exc()}```\n")
            print(text)
            return 2


if __name__ == "__main__":
    sys.exit(main())
