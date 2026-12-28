"""Run control (solverstudio/core/runctl.py): Stop ends exactly the processes a run started, the hang watchdog
notices a silent solver and leaves a busy one alone.

R1 Windows: a run starts python (the venv's python.exe is a launcher stub whose child is the interpreter), which
   starts a grandchild; Stop ends all three, and a process this test started OUTSIDE the run is still alive.
R2 runctl.run: output read as it comes (signs of life), the same CompletedProcess as subprocess.run (text, input,
   return code), a timeout ends the whole tree (subprocess.run ends only the top process).
R3 WSL: a run's Linux processes (one in its own session via setsid, which outlives the end of wsl.exe) are ended
   by the run's tag; a Linux process of the same test without the tag is left alone. Skipped without WSL.
R4 Watchdog: a silent, idle child is stopped as hung (limit 3 s here); a child that computes without printing and a
   child that prints are not.
R5 A stopped run refuses to start a new process (Stopped), and its worker's log calls raise Stopped.
R6 Watchdog after a long stage: a child computes silently for 5 s and ends, then a second child computes silently -
   it is not stopped as hung (the processor-time baseline follows the ended child down; 2026-12-13 it stayed at the
   first child's total, so the second looked idle until it had used as much).
    python tests/check_runctl.py
  (R10: every sign of a program's messages arrives, whatever the code page of this Windows)
"""
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import psutil  # noqa: E402

from solverstudio.core import runctl  # noqa: E402

PY = sys.executable
fails = []


def check(name, ok, info=""):
    print(f"{'PASS' if ok else 'FAIL'}  {name}" + (f"  ({info})" if info else ""), flush=True)
    if not ok:
        fails.append(name)


def alive(pid):
    try:
        return psutil.Process(pid).is_running() and psutil.Process(pid).status() != psutil.STATUS_ZOMBIE
    except psutil.Error:
        return False


GRAND = ("import subprocess, sys, time; "
         "p = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(120)']); "
         "print(p.pid, flush=True); time.sleep(120)")

# ---------------------------------------------------------------- R1
outside = subprocess.Popen([PY, "-c", "import time; time.sleep(60)"], creationflags=runctl.NOWIN)
run = runctl.Run("R1", "test")
with runctl.active(run):
    p = runctl.popen([PY, "-c", GRAND], stdout=subprocess.PIPE, text=True)
gpid = int(p.stdout.readline().strip())
tree = [p.pid] + [c.pid for c in psutil.Process(p.pid).children(recursive=True)]
check("R1 the run's tree was seen (stub, interpreter, grandchild)", gpid in tree and len(tree) >= 2, f"{tree}")
t0 = time.time()
run.stop("test stop")
run.wait_stopped(30)
left = [x for x in tree if alive(x)]
check("R1 Stop ended every process of the run", not left, f"left {left}, {time.time() - t0:.1f} s")
check("R1 a process outside the run is untouched", alive(outside.pid))
check("R1 the run says stopped", run.state == "stopped" and run.stopped)
outside.kill()
run.end()

# ---------------------------------------------------------------- R2
run = runctl.Run("R2", "test")
CODE = ("import sys,time; d=sys.stdin.read(); print(d.upper()); time.sleep(1.5); print('end'); "
        "sys.stderr.write('e\\r\\nf\\rg\\n'); sys.stdout.flush(); sys.stdout.buffer.write(bytes([233])); sys.exit(3)")
ref = subprocess.run([PY, "-c", CODE], input="abc", capture_output=True, text=True, errors="replace")
refb = subprocess.run([PY, "-c", CODE], input=b"abc", capture_output=True)
with runctl.active(run):
    t_before = run.last_active
    r = runctl.run([PY, "-c", CODE], input="abc", capture_output=True, text=True, errors="replace")
    rb = runctl.run([PY, "-c", CODE], input=b"abc", capture_output=True)
check("R2 same result as subprocess.run (text)", (r.returncode, r.stdout, r.stderr) ==
      (ref.returncode, ref.stdout, ref.stderr), repr((r.stdout, r.stderr, ref.stdout, ref.stderr)))
check("R2 same result as subprocess.run (bytes)", (rb.returncode, rb.stdout, rb.stderr) ==
      (refb.returncode, refb.stdout, refb.stderr), repr((rb.stdout, refb.stdout)))
check("R2 output counted as a sign of life", run.last_active > t_before)
import tempfile  # noqa: E402
pidfile = os.path.join(tempfile.gettempdir(), f"check_runctl_{os.getpid()}.txt")
GRAND_F = ("import os, subprocess, sys, time; "
           "p = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(120)']); "
           f"open({pidfile!r}, 'w').write(str(os.getpid()) + ' ' + str(p.pid)); time.sleep(120)")
with runctl.active(run):
    t0 = time.time()
    try:
        runctl.run([PY, "-c", GRAND_F], capture_output=True, text=True, timeout=4)
        timed = False
    except subprocess.TimeoutExpired:
        timed = True
time.sleep(1)
pids = [int(x) for x in open(pidfile).read().split()] if os.path.exists(pidfile) else []
left = [x for x in pids if alive(x)]
check("R2 a timeout raises TimeoutExpired and ends the whole tree", timed and len(pids) == 2 and not left,
      f"{time.time() - t0:.1f} s, interpreter + grandchild {pids}, left {left}")
try:
    os.remove(pidfile)
except OSError:
    pass
run.end()

# ---------------------------------------------------------------- R3 (WSL)
from solverstudio.core import wsl  # noqa: E402
distro = wsl.distro_for("ccx")
if not distro:
    print("SKIPPED R3: no WSL distro with the solvers")
else:
    FIND = ("for d in /proc/[0-9]*; do if tr '\\0' '\\n' < $d/environ 2>/dev/null | grep -qx '%s'; then "
            "echo ${d#/proc/}; fi; done")
    other = "SSCHECK_OTHER_%d" % os.getpid()
    # a Linux process of this test that does NOT belong to the run (its own marker), with its wsl.exe kept open: a
    # Windows process outside the run's tree too. (It used to be `setsid sleep 90`: started without a console,
    # wsl.exe ended its session before setsid had detached the sleep, so on a loaded PC there was no bystander at all
    # and this check failed with [] - 2026-12-13.)
    bystander = subprocess.Popen(["wsl.exe", "-d", distro, "--exec", "env", f"SSCHECK={other}", "sleep", "300"],
                                 creationflags=runctl.NOWIN)
    run = runctl.Run("R3", "test")
    done = {}

    def body():
        try:
            wsl.run(distro, "sleep 300 & setsid sleep 301 & sleep 302; wait")
        except runctl.Stopped:
            done["stopped"] = True
    th = runctl.thread(body, run)
    t0, before = time.time(), []
    while len(before) < 4 and time.time() - t0 < 300:      # the job's shell takes a few seconds to fork them; it reads its
        # profile first, and with every processor busy that took more than the 60 s allowed before (2026-12-25: 1 of 4 found)
        time.sleep(2)
        before = subprocess.run(["wsl.exe", "-d", distro, "--exec", "sh", "-c",
                                 FIND % f"{runctl.WSL_TAG}={run.tag}"], capture_output=True, text=True,
                                creationflags=runctl.NOWIN).stdout.split()
    other_before = subprocess.run(["wsl.exe", "-d", distro, "--exec", "sh", "-c", FIND % f"SSCHECK={other}"],
                                  capture_output=True, text=True, creationflags=runctl.NOWIN).stdout.split()
    check("R3 the bystander (no tag) is running before Stop", len(other_before) >= 1, f"{other_before}")
    run.stop("test stop")
    th.join(30)
    run.wait_stopped(90)
    after = subprocess.run(["wsl.exe", "-d", distro, "--exec", "sh", "-c", FIND % f"{runctl.WSL_TAG}={run.tag}"],
                           capture_output=True, text=True, creationflags=runctl.NOWIN).stdout.split()
    other_alive = subprocess.run(["wsl.exe", "-d", distro, "--exec", "sh", "-c", FIND % f"SSCHECK={other}"],
                                 capture_output=True, text=True, creationflags=runctl.NOWIN).stdout.split()
    check("R3 the run's Linux processes were found by their tag (shell + 3)", len(before) >= 4, f"{before}")
    check("R3 Stop ended all of them (also the setsid one)", not after, f"left {after}")
    check("R3 the worker saw Stopped", done.get("stopped", False))
    check("R3 a Linux process without the tag is untouched (and its wsl.exe)",
          len(other_alive) >= 1 and bystander.poll() is None, f"{other_alive}, wsl.exe alive {bystander.poll() is None}")
    # clean up the bystander (this test's own process, found by its own marker)
    subprocess.run(["wsl.exe", "-d", distro, "--exec", "sh", "-c",
                    (FIND % f"SSCHECK={other}") + " | xargs -r kill -9"], capture_output=True,
                   creationflags=runctl.NOWIN)
    try:
        bystander.kill()
    except OSError:
        pass
    run.end()

# ---------------------------------------------------------------- R4 watchdog
old_limits, old_every = dict(runctl.HANG_LIMITS), runctl.WATCH_EVERY
runctl.HANG_LIMITS.clear()
runctl.HANG_LIMITS[""] = 3.0


def watched(code, seconds):
    run = runctl.Run("R4", "test")
    res = {}

    def body():
        try:
            res["r"] = runctl.run([PY, "-c", code], capture_output=True, text=True, timeout=seconds + 30)
        except runctl.Stopped as e:
            res["stopped"] = str(e)
    th = runctl.thread(body, run)
    t0 = time.time()
    while th.is_alive() and time.time() - t0 < seconds:
        runctl.look(run)                 # what the watchdog thread does every few seconds
        time.sleep(0.5)
    st = run.state
    if th.is_alive():
        run.stop("test end")
        th.join(30)
    run.end()
    return st, res


st, res = watched("import time; time.sleep(30)", 10)
check("R4 a silent idle child is stopped as hung", st == "hung" and "no sign of life" in res.get("stopped", ""),
      f"{st}, {res.get('stopped', '')[:80]}")
st, res = watched("import time\nt=time.time()\nx=0\nwhile time.time()-t<8: x+=1", 7)
check("R4 a child that computes without printing is not hung", st == "running", st)
st, res = watched("import time\nfor i in range(16): print(i, flush=True); time.sleep(0.5)", 7)
check("R4 a child that prints is not hung", st == "running", st)
burn = "import time\nt=time.time()\nx=0\nwhile time.time()-t<{}: x+=1"
run6 = runctl.Run("R6", "test")
res6 = {}


def two_stages():
    try:
        runctl.run([PY, "-c", burn.format(5)], capture_output=True, text=True, timeout=60)
        res6["second"] = runctl.run([PY, "-c", burn.format(8)], capture_output=True, text=True, timeout=60).returncode
    except runctl.Stopped as e:
        res6["stopped"] = str(e)
th6 = runctl.thread(two_stages, run6)
while th6.is_alive():
    runctl.look(run6)
    time.sleep(0.5)
check("R6 a silent second stage after a long first one is not hung", res6.get("second") == 0 and run6.state == "running",
      f"{run6.state}, {res6}")
run6.end()
runctl.HANG_LIMITS.clear()
runctl.HANG_LIMITS.update(old_limits)

# ---------------------------------------------------------------- R5
run = runctl.Run("R5", "test")
run.stop("test stop")
with runctl.active(run):
    try:
        runctl.popen([PY, "-c", "pass"])
        refused = False
    except runctl.Stopped:
        refused = True
    log = runctl.logger(lambda s: None)
    try:
        log("a line")
        raised = False
    except runctl.Stopped:
        raised = True
check("R5 a stopped run starts no new process", refused)
check("R5 a stopped run's log call raises Stopped", raised)
run.end()

# ---------------------------------------------------------------- R7 solvers at normal priority, the window's thread first
# (until 2026-12-25 they had to start below normal: Windows then kept them on a few cores, up to 50 times slower)
if sys.platform == "win32":
    run = runctl.Run("R7", "test")
    with runctl.active(run):
        p = runctl.popen([PY, "-c", "import time; time.sleep(3)"])
        time.sleep(0.5)
        pc = psutil.Process(p.pid).nice()
        # a process the solver starts in turn inherits it
        g = runctl.popen([PY, "-c", "import subprocess,sys,time; c = subprocess.Popen([sys.executable, '-c', "
                          "'import time; time.sleep(3)']); print(c.pid, flush=True); time.sleep(3)"],
                         stdout=subprocess.PIPE, text=True)
        cpid = int(g.stdout.readline().strip())
        cc = psutil.Process(cpid).nice()
    p.wait(); g.wait()
    run.end()
    q = subprocess.Popen([PY, "-c", "import time; time.sleep(2)"])
    time.sleep(0.3)
    qn = psutil.Process(q.pid).nice()
    q.wait()
    check("R7 a run's solver process and its own child have the priority of any other program",
          pc == qn and cc == qn, f"solver {pc}, its child {cc}, outside a run {qn} (normal {psutil.NORMAL_PRIORITY_CLASS})")
    r = subprocess.run([PY, "-c", "import ctypes, sys, threading; sys.path.insert(0, sys.argv[1])\n"
                        "from solverstudio.core import runctl\n"
                        "k = ctypes.WinDLL('kernel32'); k.GetCurrentThread.restype = ctypes.c_void_p\n"
                        "at = lambda: k.GetThreadPriority(ctypes.c_void_p(k.GetCurrentThread()))\n"
                        "a, ok, b, c = at(), runctl.window_first(), at(), []\n"
                        "t = threading.Thread(target=lambda: c.append(at())); t.start(); t.join()\n"
                        "print(a, ok, b, c[0])", os.path.dirname(os.path.dirname(os.path.abspath(__file__)))],
                       capture_output=True, text=True)
    check("R7 window_first: the window's thread goes one step before them, its worker threads do not",
          r.stdout.split() == ["0", "True", "1", "0"], f"before, set, after, a worker thread: {r.stdout.strip()} {r.stderr[-200:]}")

# ---------------------------------------------------------------- R8 a solver never outlives a killed program
if sys.platform == "win32":
    ROOT_ = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    code = ("import sys, time; sys.path.insert(0, sys.argv[1]); from solverstudio.core import runctl; "
            "r = runctl.Run('R8', 'test'); "
            "import contextlib; ctx = runctl.active(r); ctx.__enter__(); "
            "p = runctl.popen([sys.executable, '-c', 'import time; time.sleep(120)']); "
            "q = __import__('subprocess').Popen([sys.executable, '-c', 'import time; time.sleep(8)']); "
            "print(p.pid, q.pid, flush=True); time.sleep(120)")
    parent = subprocess.Popen([PY, "-c", code, ROOT_], stdout=subprocess.PIPE, text=True)
    spid, opid = (int(x) for x in parent.stdout.readline().split())
    time.sleep(0.5)
    before = alive(spid)
    psutil.Process(parent.pid).kill()          # TerminateProcess: the parent ends without any cleanup of its own
    t0 = time.time()
    while alive(spid) and time.time() - t0 < 10:
        time.sleep(0.2)
    gone = not alive(spid)
    other = alive(opid)                          # a process outside runctl is not in the job
    if alive(spid):
        psutil.Process(spid).kill()
    check("R8 a solver process ends with the program that started it, even when that program is killed",
          before and gone and other, f"solver alive before {before}, gone after the kill {gone}, plain child left alone {other}")

# ---------------------------------------------------------------- R9 maths-library threads of a solver process
code = ("import os, time, numpy as np, scipy.linalg as sl, psutil; a = np.random.rand(1500, 1500); np.linalg.solve(a, a); "
        "sl.lu_factor(a); print(os.environ['OMP_NUM_THREADS'], psutil.Process().num_threads())")
clean = {k_: v_ for k_, v_ in os.environ.items() if k_ != "OMP_NUM_THREADS"}
lim, n_thr = (int(x) for x in runctl.run([PY, "-c", code], capture_output=True, text=True, env=clean).stdout.split())
own = runctl.run([PY, "-c", "import os; print(os.environ['OMP_NUM_THREADS'])"], capture_output=True, text=True,
                 env=dict(clean, OMP_NUM_THREADS="7")).stdout.strip()
check("R9 a solver's maths library takes at most 4 threads (NumPy's and SciPy's copy each), unless a number is given",
      1 <= lim <= 4 and n_thr <= 2 * lim + 8 and own == "7", f"limit {lim}, threads {n_thr}, given 7 -> {own}")

# ---------------------------------------------------------------- R10 signs outside the code page of Windows
SIGNS = "cm³ Łożysko 日本 é"
code = ("import sys; t = 'cm' + chr(179) + ' ' + ''.join(map(chr, (321, 111, 380, 121, 115, 107, 111, 32, 26085, 26412, 32, 233))); "
        "print(t); print(t, file=sys.stderr)")
cp_ = runctl.run([PY, "-c", code], capture_output=True, text=True)
old_page = runctl.run([PY, "-c", "import sys; sys.stdout.buffer.write('cm³ é'.encode('" + __import__("locale").getencoding() + "'))"],
                      capture_output=True, text=True).stdout
check("R10 every sign of a program's messages arrives, whatever the code page of this Windows",
      (cp_.stdout.strip(), cp_.stderr.strip(), old_page) == (SIGNS, SIGNS, "cm³ é"),
      ascii((cp_.stdout.strip(), cp_.stderr.strip(), old_page)))

# ---------------------------------------------------------------- R10 ... nor does what a solver starts at once
if sys.platform == "win32":
    # joining the job is slowed down to 1.5 s: until 2026-12-25 the process ran meanwhile, and its own child stayed outside
    grand = "import time; time.sleep(60)"
    child = ("import subprocess, sys, time; c = subprocess.Popen([sys.executable, '-c', " + repr(grand) + "]); "
             "print(c.pid, flush=True); time.sleep(60)")
    code = ("import subprocess, sys, time; sys.path.insert(0, sys.argv[1]); from solverstudio.core import runctl; "
            "join = runctl._join_job; runctl._join_job = lambda p: (time.sleep(1.5), join(p)); "
            "p = runctl.popen([sys.executable, '-c', " + repr(child) + "], stdout=subprocess.PIPE, text=True); "
            "print(p.pid, p.stdout.readline().strip(), flush=True); time.sleep(60)")
    parent = subprocess.Popen([PY, "-c", code, ROOT_], stdout=subprocess.PIPE, text=True)
    spid, gpid = (int(x) for x in parent.stdout.readline().split())
    before = alive(spid) and alive(gpid)
    psutil.Process(parent.pid).kill()
    t0 = time.time()
    while (alive(spid) or alive(gpid)) and time.time() - t0 < 10:
        time.sleep(0.2)
    left = [q for q in (spid, gpid) if alive(q)]
    for q in left:
        psutil.Process(q).kill()
    check("R10 a program that a solver starts in its first moment ends with it too", before and not left,
          f"both alive before {before}, left after the kill: {len(left)}")

print("ALL PASS" if not fails else "SOME FAIL: " + ", ".join(fails))
sys.exit(0 if not fails else 1)
