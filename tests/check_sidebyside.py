"""Check (close-out C2): core/sidebyside.run_all - solvers side by side as memory allows.

P1 results come back in the order of the names, and the work really overlaps (three 1 s solvers in about 1 s)
P2 a solver that fails is left out and named in the others' notes; when all fail, the first error by the order of the
   names reaches the caller (2026-12-21: before, one failure threw away the finished results)
P3 Stop while solvers wait for a slot: Stopped reaches the caller, no further solver starts, and no solver is still at work
   then (2026-12-25: the caller had Stopped 2.5 s before the last of them ended)
P4 a tight memory budget runs them one after another; SOLVERSTUDIO_SERIAL=1 likewise
P5 each solver's watchdog stage is its own (the run shows both while two run, the larger hang limit applies)
P6 named=True: (name, result) pairs of the solvers that finished - a failed solver in the middle does not shift the
   others (review 2026-12-24: crack growth zipped the names with the shorter list), side by side and one at a time
"""
import os
import sys
import threading
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import runctl, sidebyside  # noqa: E402

fails = []


def check(name, good, info=""):
    print(f"{'PASS' if good else 'FAIL'}  {name}" + (f"  ({info})" if info else ""), flush=True)
    if not good:
        fails.append(name)


def slow(n):
    with runctl.stage(n):
        time.sleep(1.0)
    return n.upper()


# P1
run = runctl.Run("P1", "test")
with runctl.active(run):
    t = time.time()
    out = sidebyside.run_all(["a", "b", "c"], slow, 1.0)
    dt = time.time() - t
run.end()
check("P1 order kept, work overlaps", out == ["A", "B", "C"] and dt < 2.0, f"{out}, {dt:.2f} s")

# P2
def bad(n):
    time.sleep(0.3 if n == "b" else 0.6)
    if n in ("b", "c"):
        raise ValueError(f"solver {n} failed")
    return n


class Res:
    def __init__(self, name):
        self.name, self.notes = name, []


run = runctl.Run("P2", "test")
with runctl.active(run):
    kept = sidebyside.run_all(["a", "b", "c"], lambda n: Res(bad(n)), 1.0)
    try:
        sidebyside.run_all(["b", "c"], bad, 1.0)
        err = None
    except ValueError as e:
        err = str(e)
run.end()
check("P2 the finished solver's result is kept, the failed ones are named in its notes",
      [r.name for r in kept] == ["a"] and len(kept[0].notes) == 2 and "solver b failed" in kept[0].notes[0], kept[0].notes)
check("P2 when every solver fails, the first error by name order", err == "solver b failed", err)

# P3
run = runctl.Run("P3", "test")
started = []


def stoppable(n):
    started.append(n)
    for _ in range(30):
        runctl.checkpoint()
        time.sleep(0.1)
    return n


threading.Timer(0.5, lambda: run.stop("test stop")).start()
with runctl.active(run):
    try:
        sidebyside.run_all(["a", "b", "c", "d"], stoppable, 1.0, max_parallel=2)
        stopped = False
    except runctl.Stopped:
        stopped = True
run.end()
check("P3 Stop: Stopped reaches the caller, the waiting solvers never start", stopped and started == ["a", "b"],
      f"started {started}")
run = runctl.Run("P3b", "test")
at_work = set()


def ends_late(n):                     # a solver that needs two seconds more to end after Stop
    at_work.add(n)
    try:
        time.sleep(2.5)
    finally:
        at_work.discard(n)
    return n


threading.Timer(0.5, lambda: run.stop("test stop")).start()
left = None
with runctl.active(run):
    try:
        sidebyside.run_all(["a", "b", "c"], ends_late, 1.0, max_parallel=2)
    except runctl.Stopped:
        left = sorted(at_work)
run.end()
time.sleep(0.1)
check("P3 Stopped reaches the caller when the last solver has ended", left == [], f"still at work: {left}")

# P4
run = runctl.Run("P4", "test")
with runctl.active(run):
    t = time.time()
    out = sidebyside.run_all(["a", "b"], slow, 1e18)           # needs more than any PC has: one at a time
    dt = time.time() - t
    os.environ["SOLVERSTUDIO_SERIAL"] = "1"
    t2 = time.time()
    out2 = sidebyside.run_all(["a", "b"], slow, 1.0)
    dt2 = time.time() - t2
    del os.environ["SOLVERSTUDIO_SERIAL"]
run.end()
check("P4 too little memory / SOLVERSTUDIO_SERIAL: one after another", out == out2 == ["A", "B"] and dt > 1.9 and dt2 > 1.9,
      f"{dt:.2f} s, {dt2:.2f} s")

# P5
run = runctl.Run("P5", "test")
seen = []


def staged(n):
    with runctl.stage(n):
        time.sleep(0.4)
        seen.append((run.stage, run.hang_limit()))
    return n


with runctl.active(run):
    sidebyside.run_all(["CalculiX", "scikit-fem"], staged, 1.0)
run.end()
both = [s for s, _ in seen if "CalculiX" in s and "scikit-fem" in s]
lim = max(runctl.Run._limit_of("CalculiX"), runctl.Run._limit_of("scikit-fem"))
check("P5 both stages shown while both run, the larger hang limit", bool(both) and all(l_ == lim for _s, l_ in seen),
      f"{seen}")

# P6
run = runctl.Run("P6", "test")
with runctl.active(run):
    par = sidebyside.run_all(["a", "b", "c"], lambda n: Res(bad(n) if n != "c" else n), 1.0, named=True)
    ser = sidebyside.run_all(["a", "b", "c"], lambda n: Res(bad(n) if n != "c" else n), 1.0, named=True, max_parallel=1)
    one = sidebyside.run_all(["a"], lambda n: Res(n), 1.0, named=True)
    plain = sidebyside.run_all(["a", "b", "c"], lambda n: Res(bad(n) if n != "c" else n), 1.0)
run.end()
check("P6 named pairs stay with their solvers when one in the middle fails",
      [(n, r.name) for n, r in par] == [("a", "a"), ("c", "c")] and [(n, r.name) for n, r in ser] == [("a", "a"), ("c", "c")]
      and [(n, r.name) for n, r in one] == [("a", "a")] and [r.name for r in plain] == ["a", "c"]
      and "b did not finish" in par[1][1].notes[0], f"{[(n, r.name) for n, r in par]}, {[(n, r.name) for n, r in ser]}")

print("ALL PASS" if not fails else "SOME FAIL: " + ", ".join(fails))
sys.exit(0 if not fails else 1)
