"""The night runner (tests/night.py) and the shared recording (tests/run_all.py) keep their rules. No solver runs.

A: nights on a made-up PC. The test sets its clock, free memory, disk space, mains power and keyboard, and how long each
made-up case takes; the PC checks every start against the rules once more, in its own words.
  A1  many random nights: never more than 2 cases, 1 window test, 1 flow or graphics-card test, nothing beside a test
      that judges speed; always the memory, the disk space, mains power, the free keyboard and the time a start needs;
      awake only while a case runs on mains power
  A2  order: interrupted, never run, failed, then the oldest result
  A3  cases of more than half a night: first, one per night, in turn; nothing else is kept waiting for ever
  A4  no start that cannot end by --until
  A5  memory: recorded peak, else 4 GB; a case waits, is not dropped, and is not overtaken for ever by smaller ones
  A6  a case is taken back when the PC runs short of memory or disk space, and waits
  A7  disk    A8  mains power    A9  keyboard, --now
  A10 the hard stop: INTERRUPTED, first the next night, in turn after a second time
  A11 a PC that slept: that time does not count, a failure after it is not believed    A12 the time limit is a failure
  A13 which cases the night has, with and without the split file for GitHub
  A14 --plan writes nothing    A15 --until on days when the clock changes
  A16 no test runs twice at a time (two cases of one script, somebody else's copy); none needs WSL while it is off
  A17 a test that judges speed runs alone, and is not kept waiting for ever by others
  A18 other programs keep the processor busy: no start; a case that meets its time limit then is INTERRUPTED, not failed
  A19 the tests that other programs run, also when Windows gives a program the number of one that has ended
B: real programs of a second or two, started by a real tests/night.py.
  B1  results, peak memory, priority, report, without a console as in the scheduled task; a hanging case and what a
      case leaves behind are ended, nothing else is
  B2  two copies started together: one works
  B3  the runner is killed in the middle: its cases end with it, the next start runs them first; so does ending only the
      program that the scheduled task starts (tests/night_task.ps1 -Remove)
  B4  the hard stop
  B5  many writers of test_results.json at once, one of them killed; what a later failure must not wipe out
  B6  a results file held by another program, or damaged; a damaged state file
  B7  what the PC itself reports: memory, disk, mains, keyboard, tests run by somebody else"""
import contextlib
import io
import json
import os
import random
import shutil
import subprocess
import sys
import time
import types

import psutil

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import night as N  # noqa: E402
import run_all as R  # noqa: E402

OUT = os.path.join(HERE, "_out", "check_night")
T0 = time.mktime((2026, 12, 24, 23, 30, 0, 0, 0, -1))
H, DAY = 3600.0, 86400.0
UNTIL = T0 + 7.5 * H
fails = []
pace = 1.0          # part B: how much longer than usual a program takes to start now; the made-up cases' times follow


def check(name, ok, text=""):
    if ok:                                  # (the verdicts it quotes are not its own: run_all.py looks for these words)
        text = R.BAD.sub(lambda m: m.group().lower(), text)
    print(f"{name} {text}   {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        fails.append(name)


def result(dt=60.0, when="2026-12-01 10:00", ok=True, **more):
    """An entry of test_results.json."""
    return dict({"i": 1, "ok": ok, "verdict": "PASS" if ok else "FAIL (exit 1)", "dt": dt, "detail": [], "when": when},
                **more)


# ============================================================================ A: a made-up PC
class PC(N.World):
    """Its properties are numbers or functions of the clock. `cases`: {label: how the case behaves (Fake)}."""

    def __init__(self, cases, t=T0, until=UNTIL, now=False, asleep=None, **more):
        super().__init__()
        self.t, self.worked, self.cases, self.until, self.any_time = t, 0.0, cases, until, now
        self.set = dict(dict(free=64.0, disk=500.0, mains=True, idle=1e9, no_wsl=False, others=(), room=1.0), **more)
        self.asleep, self.on, self.live, self.log, self.bad = asleep, False, [], [], []

    def get(self, what):
        v = self.set[what]
        return v(self.t) if callable(v) else v

    def now(self):
        return self.t

    def clock(self):
        return self.worked

    def sleep(self, seconds):
        if self.on != (bool(self.live) and self.get("mains")):
            self.bad.append(f"awake {self.on} with {len(self.live)} running")
        self.t += seconds
        self.worked += seconds
        if self.asleep and self.asleep[0] <= self.t < self.asleep[1]:
            self.t = self.asleep[1]

    def free_gb(self):
        return self.get("free") - sum(j.memory() for j in self.live)

    def disk_gb(self):
        return self.get("disk")

    def mains(self):
        return self.get("mains")

    def idle(self):
        return self.get("idle")

    def room(self):
        return self.get("room")

    def awake(self, on):
        self.on = on

    def no_wsl(self):
        return self.get("no_wsl")

    def others(self):
        return self.get("others")

    def commit(self):
        return "abc1234"

    def start(self, c, log):
        """Every rule once more, from what this PC knows."""
        new = Fake(self, c, **self.cases[c.label])
        live = [j.c for j in self.live] + [c]
        left = self.free_gb() - sum(max(0.0, j.known - j.memory()) for j in self.live)
        lasts = new.record or c.limit
        for broken, rule in (
                (len(live) > 2, "3 at once"),
                (sum(x.window for x in live) > 1, "2 window tests"),
                (sum(x.flow for x in live) > 1, "2 flow tests"),
                (c.script in {x.script for x in live[:-1]} | set(self.get("others")), "the same test twice"),
                (c.wsl and self.get("no_wsl"), "WSL"),
                (len(live) > 1 and any(x.alone for x in live), "a speed test beside another"),
                (left < new.known + 4 - 1e-9, "memory"),
                (self.get("disk") < 12, "disk"),
                (not self.get("mains"), "battery"),
                (self.get("room") < 0.5, "processor"),
                (not self.any_time and self.get("idle") < 600, "keyboard"),
                (self.t >= self.until, "after the night"),
                (self.t + lasts > self.until + 2 * H * (lasts > 5 * H), "cannot end in time")):
            if broken:
                self.bad.append(f"{rule} at the start of {c.label}, {N.hm(self.t)}")
        self.live.append(new)
        self.log.append((c.label, self.t))
        return new


class Fake:
    """A made-up case: `s` seconds, `gb` of memory (reached after `ramp` s), exit `code`. `record` and `known`: what is
    recorded of it (None: never timed; 4 GB: not measured)."""
    pid = born = 0

    def __init__(self, pc, c, s=60.0, gb=1.0, code=0, record=None, known=4.0, ramp=0.0, **_):
        self.pc, self.c, self.s, self.gb, self.code = pc, c, s, gb, code
        self.record, self.known, self.ramp = record, known, ramp
        self.w0, self.peak = pc.worked, 0.0

    def poll(self):
        return self.code if self.pc.worked - self.w0 >= self.s else None

    def memory(self):
        t = self.pc.worked - self.w0
        gb = self.gb if t >= self.ramp else self.gb * t / self.ramp
        self.peak = max(self.peak, gb)
        return gb

    def end(self):
        self.pc.live.remove(self)

    def output(self):
        return "ok PASS" if self.code == 0 else "T1 off by 7 %   FAIL"


def job(hours, age, **more):
    """A case that takes the time recorded for it `age` days before the first night."""
    return dict(dict(s=hours * H, record=hours * H, age=age), **more)


def make(label, kind="", limit=24 * H, age=None, ok=True, record=None, known=None, **_):
    """(the case, its entry in the results). label: script and arguments; kind: w window, f flow, l needs WSL, a judges
    speed."""
    script, *args = label.split(" ")
    c = N.Case((label + " made up", f"tests/_none/{script}.py", args, ROOT, limit))
    c.window, c.flow, c.wsl, c.alone = (x in kind for x in "wfla")
    e = result(record or 60.0, N.stamp(T0 - (age or 0) * DAY), ok, **({"peak_gb": known} if known else {}))
    return c, None if age is None else e


def night(cases, k=0, before=None, **pc):
    """One made-up night, the k-th: (night, PC). cases: {label: dict for make and Fake}; before: the night before."""
    made = {n: make(n, **d) for n, d in cases.items()}
    w = PC(cases, **dict(dict(t=T0 + k * DAY, until=UNTIL + k * DAY), **pc))
    n = N.PlannedNight([c for c, _ in made.values()], w.until, w, w.any_time, folder=os.path.join(OUT, "none"),
                       store=os.path.join(OUT, "none.json"))
    n.store = {c.name: e for c, e in made.values() if e}
    if before:                              # (through JSON, as on the disk: two nights must not share a dictionary)
        n.state.update(json.loads(json.dumps({x: before.state[x] for x in ("memo", "unrecorded")})))
    n.run()
    if w.bad:
        check("A rules", False, "; ".join(w.bad[:4]))
    return n, w


def order(w):
    return " ".join(n for n, _ in w.log)


def verdicts(n, label):
    return [x["verdict"].split(" ")[0] for x in n.state["ran"] if x["name"].startswith(label + " ")]


def jumps(rnd, lo, hi):
    """A quantity that takes a new value every 10 to 90 minutes of the night."""
    t, at = T0 - 1, []
    while t < T0 + 10 * H:
        at.append((t, rnd.uniform(lo, hi)))
        t += rnd.uniform(600, 5400)
    return lambda now: next(v for t, v in reversed(at) if t <= now)


def a1_random():
    rnd, bad, n_start, n_back, n_wait = random.Random(1), [], 0, 0, 0
    for k in range(30):
        cases = {}
        for i in range(30):
            s = rnd.choice((rnd.uniform(20, 900), rnd.uniform(900, 9000), rnd.uniform(9000, 30000)))
            gb, timed = rnd.uniform(0.3, 9), rnd.random() < 0.8
            cases[f"c{i}"] = dict(
                kind=rnd.choice(("", "", "", "w", "w", "f", "f", "wf", "a", "wa")), s=s * rnd.uniform(0.5, 1.4), gb=gb,
                ramp=rnd.uniform(0, 600),
                code=int(rnd.random() < 0.2), age=rnd.uniform(1, 20) if timed else None, ok=rnd.random() < 0.8,
                record=s if timed else None, limit=max(1.5 * s, 600),
                known=gb * rnd.uniform(0.9, 1.2) if timed and rnd.random() < 0.7 else 4.0)
        mains = jumps(rnd, 0, 1)
        n, w = night(cases, free=jumps(rnd, 3, 40), disk=jumps(rnd, 8, 60), idle=jumps(rnd, 0, 3000), now=k % 3 == 0,
                     room=jumps(rnd, 0.35, 1), mains=lambda t, m=mains: m(t) > 0.15)
        ran = n.state["ran"]
        names = [x["name"] for x in ran if x["verdict"][:4] in ("PASS", "FAIL")]
        for broken, what in ((w.bad, w.bad[:1]), (len(names) != len(set(names)), "a case ran twice"),
                             (len(set(names)) + len(n.waiting()) != len(cases), "a case got lost"),
                             (any(x["end"] > n.hard + 60 for x in ran), "a case outlived the hard stop"),
                             (w.live or w.on, "left running or awake")):
            if broken:
                bad.append(f"night {k}: {what}")
        n_start, n_wait = n_start + len(w.log), n_wait + len(n.waiting())
        n_back += sum(x["verdict"] == "TAKEN BACK" for x in ran)
    check("A1", not bad and n_start > 100 and n_back, f"{k + 1} random nights, {n_start} starts, {n_back} taken back, "
          f"{n_wait} left waiting: {'; '.join(bad[:4]) or 'every start within the rules'}")


def a2_a4_order():
    cases = {"old_pass": job(1 / 6, 9), "new_pass": job(1 / 6, 2), "new_fail": job(1 / 6, 1, ok=False),
             "old_fail": job(1 / 6, 3, ok=False), "never": dict(limit=900), "cut": job(1 / 6, 1)}
    none = os.path.join(OUT, "none")
    before = N.PlannedNight([], UNTIL - DAY, PC({}), folder=none, store=none)
    before.state["memo"]["cut made up"] = dict(cut=1, cut_at=T0 - 0.5 * DAY, ran=60)
    n, w = night({x: dict(d, kind="w") for x, d in cases.items()}, before=before)
    check("A2", order(w) == "cut never old_fail new_fail old_pass new_pass", order(w))

    cases = {"b41": job(4.1, 1, kind="f"), "b55": job(5.5, 4, kind="f"), "b69": job(6.9, 3, kind="f"),
             "b81": job(8.1, 2, kind="f")}
    big = set(cases)
    for i, h in enumerate((1.6, 1.3, 1.3, 1.1, 1.1, 0.9, 0.6, 0.4, 0.3, 0.3)):
        cases[f"f{i}"] = job(h, 10 + i, kind="f")
    for i in range(40):
        cases[f"s{i}"] = job(0.1 + i % 6 * 0.2, 10 + i, kind="" if i % 4 else "w")
    n, first, most, seen, cut = None, [], 0, {}, 0
    for k in range(12):
        n, w = night(cases, k, n)
        ran = [x["name"].split(" ")[0] for x in n.state["ran"]]
        first.append(w.log[0][0])
        most, cut = max(most, len(big & set(ran))), cut + sum(x["verdict"] != "PASS" for x in n.state["ran"])
        for x in ran:
            seen.setdefault(x, k + 1)
    check("A3", first == ["b55", "b69", "b81", "b41"] * 3 and most == 1 and not cut and len(seen) == len(cases),
          f"12 nights begin with {' '.join(first[:5])} ..; {most} of them a night; all {len(cases)} cases have run "
          f"after {max(seen.values())} nights; {cut} cut short")

    cases = {"a3h": job(3, 9), "b3h": job(3, 8), "c2h": job(2, 7), "d1h": job(1, 6), "e40m": job(2 / 3, 5),
             "never2h": dict(limit=2 * H)}
    n, w = night({x: dict(d, kind="f") for x, d in cases.items()})
    _, w2 = night({"never2h": cases["never2h"]}, t=UNTIL - 1.9 * H)
    _, w3 = night({"b81": job(8.1, 2), "b55": job(5.5, 1)}, t=T0 + 2 * H)
    n4, w4 = night({"day": job(10, 1)})
    late, hand = n.waits.get("e40m made up", ""), n4.waits.get("day made up", "")
    check("A4", order(w) == "never2h a3h b3h d1h" and not w2.log and order(w3) == "b55" and not w4.log
          and "no time" in late and "by hand" in hand,
          f"ran {order(w)}; e40m: {late}; two hours late {order(w3)} instead of b81; a case of 10 h: {hand}")


def a5_a6_memory():
    n, w = night({"a": job(2, 9, known=6.0, gb=6, ramp=1200), "b": job(1 / 6, 8, gb=2), "c": job(1, 7, known=1.0),
                  "d": job(3, 6, known=1.0)}, free=13)
    at = {x: round((t - T0) / H, 2) for x, t in w.log}
    check("A5a", list(at) == ["a", "c", "b", "d"] and at["c"] == 0 and 2 <= at["b"] < 2.02 and 2 <= at["d"] < 2.02,
          "13 GB free: a (6 + 4) starts, b (unknown: 4 + 4) waits for its end, the short c goes ahead, the long d does "
          f"not; started after {at} h")
    a = {"a": job(1 / 6, 9, gb=2)}
    n, w = night(a, free=lambda t: 7.9 if t < T0 + 3 * H else 8.1)
    check("A5b", len(w.log) == 1 and 0 <= w.log[0][1] - T0 - 3 * H < 60,
          f"7.9 GB free: it waits; 8.1 GB from 02:30 on: it starts at {N.hm(w.log[0][1])}")
    n, w = night(a, free=6.2)
    _, w2 = night(a, 1, n)
    check("A5c", not w.log and "6.2 GB free, 4.0 + 4 needed" in n.waits["a made up"] and order(w2) == "a",
          f"short of memory all night: {n.waits['a made up']}; the next night it runs")

    n, w = night({"grows": job(1, 9, known=2.0, gb=11, ramp=1800), "calm": job(1, 8, known=2.0, gb=2)},
                 free=lambda t: 14 if t < T0 + 2 * H else 40)
    why = next((x["why"] for x in n.state["ran"] if x["verdict"] == "TAKEN BACK"), "")
    check("A6a", verdicts(n, "grows") == ["TAKEN", "PASS"] and verdicts(n, "calm") == ["PASS"]
          and w.log[-1][0] == "grows" and w.log[-1][1] >= T0 + 2 * H,
          f"a case grows past its 2 GB: {why}; it ran at {N.hm(w.log[-1][1])}, when there was room")
    n, w = night({"a": job(1, 9, known=2.0, gb=2)}, free=lambda t: 3 if 0 < t - T0 - 0.5 * H < 60 else 20)
    check("A6b", verdicts(n, "a") == ["PASS"], f"a dip of a minute leaves it alone: {verdicts(n, 'a')}")
    n, w = night({"a": job(2, 9, known=2.0, gb=2)}, free=lambda t: 3 if (t - T0 - 0.5 * H) % H < 600 else 30)
    off = n.state["off"].get("a made up", "")
    check("A6c", verdicts(n, "a") == ["TAKEN", "TAKEN"] and len(n.waiting()) == 1 and "2. time" in off,
          f"twice in a night is enough: {off}")
    n, w = night({"a": job(1, 9)}, disk=lambda t: 2.9 if 0 <= t - T0 - 0.5 * H < 600 else 12.1)
    why = next((x["why"] for x in n.state["ran"] if x["verdict"] == "TAKEN BACK"), "")
    check("A6d", verdicts(n, "a") == ["TAKEN", "PASS"] and 0 <= w.log[-1][1] - T0 - 0.5 * H - 600 < 60,
          f"the disk fills up: {why}; it ran at {N.hm(w.log[-1][1])}, when there was room")


def a7_a12_pc():
    one = {"a": job(1 / 6, 9)}
    n, w = night(one, disk=lambda t: 11.9 if t < T0 + H else 12.1)
    check("A7", 0 <= w.log[0][1] - T0 - H < 60,
          f"11.9 GB free on the disk: it waits; 12.1 GB from 00:30 on: it starts at {N.hm(w.log[0][1])}")
    n, w = night({"a": job(2, 9, kind="w"), "b": job(1 / 6, 8, kind="w")}, mains=lambda t: not T0 + H < t < T0 + 4 * H)
    check("A8", w.log[0][1] == T0 and 0 <= w.log[1][1] - T0 - 4 * H < 60 and verdicts(n, "a") == ["PASS"],
          f"on battery from 00:30 to 03:30: the running case goes on, the next one starts at {N.hm(w.log[1][1])}")
    use = dict(idle=lambda t: 5.0 if t < T0 + H else t - T0 - H)
    (_, w), (_, w2) = night(one, **use), night(one, now=True, **use)
    check("A9", 600 <= w.log[0][1] - T0 - H < 660 and w2.log[0][1] == T0,
          f"last key at 00:30: it starts at {N.hm(w.log[0][1])}; with --now at {N.hm(w2.log[0][1])}")

    cases = {"x": dict(kind="f", age=2, record=H, s=20 * H), "b": job(5, 9, kind="f"), "c": job(1 / 60, 1, kind="f")}
    n, w = night(cases)
    x = next(x for x in n.state["ran"] if x["name"].startswith("x "))
    check("A10a", x["verdict"] == "INTERRUPTED" and 0 <= x["end"] - UNTIL - 2 * H < 60 and "ok" not in x
          and "x made up" not in n.state["unrecorded"],
          f"a case that hangs is ended at {N.hm(x['end'])}: {x['verdict']}, no result recorded")
    n2, w2 = night(cases, 1, n)
    _, w3 = night(cases, 2, n2)
    check("A10b", order(w2).split()[0] == "x" and order(w3).split()[0] != "x",
          f"the next night begins with it ({order(w2)}); the one after its second time does not ({order(w3)})")

    n, w = night({"a": job(2, 9, limit=2.5 * H)}, asleep=(T0 + H, T0 + 4 * H))
    x = n.state["ran"][0]
    n2, _ = night({"a": job(2, 9, code=1)}, asleep=(T0 + H, T0 + 4 * H))
    x2 = n2.state["ran"][0]
    check("A11", verdicts(n, "a") == ["PASS"] and abs(x["dt"] - 2 * H) < 60 and x["end"] > T0 + 5 * H - 60
          and verdicts(n2, "a") == ["INTERRUPTED", "FAIL"] and "slept" in x2["why"],
          f"the PC sleeps from 00:30 to 03:30, limit 2.5 h: {x['verdict']} at {N.hm(x['end'])} after {N.span(x['dt'])}; "
          f"one that fails: {x2['verdict']} ({x2['why']}), then once more: {verdicts(n2, 'a')[1:]}")
    n, w = night({"a": dict(age=9, record=600, s=20 * H, limit=H)})
    e = n.state["unrecorded"]["a made up"]
    check("A12", e["verdict"] == "FAIL (exit -9)" and "TIMEOUT" in e["detail"] and abs(e["dt"] - H) < 60,
          f"longer than its limit of 1 h: {e['verdict']}, TIMEOUT, {e['dt']:.0f} s")


def a13_a19_rest():
    raw = [("Short", "tests/a.py", [], ROOT, 60), ("Long", "tests/b.py", ["X", "Y"], ROOT, 60),
           ("New", "tests/c.py", [], ROOT, 60), ("Linux", "tests/check_runctl.py", [], ROOT, 60)]
    store, got = {"Short": result(299), "Long": result(301), "Linux": result(5)}, []
    split = os.path.join(OUT, "short_tests.json")
    for text in (None, json.dumps({"run": [{"script": "tests/b.py", "args": ["X", "Y"], "seconds": 5},
                                           "tests/check_runctl.py"], "long": ["tests/a.py"]}),
                 json.dumps({"run": ["Short", "New"]}), json.dumps({"other": 1}), "[broken"):
        if text is not None:
            with open(split, "w", encoding="utf-8") as fh:
                fh.write(text)
        cases, rule = N.night_cases(store, raw, split)
        got.append(" ".join(c.name for c in cases) + " (rule)" * ("could not be used" in rule))
    want = ["Long New Linux", "Short New Linux", "Long Linux", "Long New Linux (rule)", "Long New Linux (rule)"]
    check("A13", got == want, f"no split file, two forms of it, two broken ones: {got}")

    d = os.path.join(OUT, "plan")
    os.makedirs(d)
    R.record("Night runner made up", result(900.0), os.path.join(d, "results.json"))
    keep = N.DIR, N.STORE, N.REPORT, N.SPLIT, R.CASES
    N.DIR, N.STORE, N.REPORT = d, os.path.join(d, "results.json"), os.path.join(d, "NIGHT_REPORT.md")
    N.SPLIT, R.CASES = os.path.join(d, "none.json"), [("Night runner made up", "tests/a.py", ["K"], ROOT, 1000)]
    was, text = [(x.name, x.stat().st_size, x.stat().st_mtime_ns) for x in os.scandir(d)], io.StringIO()
    text.reconfigure = lambda **k: None
    with contextlib.redirect_stdout(text):
        code = N.main(["--plan", "--at", "23:30", "--free", "20"])
    N.DIR, N.STORE, N.REPORT, N.SPLIT, R.CASES = keep
    line = " ".join(next((x for x in text.getvalue().splitlines() if "a K" in x), "").split())
    same = was == [(x.name, x.stat().st_size, x.stat().st_mtime_ns) for x in os.scandir(d)]
    check("A14", code == 0 and same and line.startswith("23:30-23:45 a K 15 min"),
          f"--plan prints '{line}'; no file written or changed: {same}")

    odd = [N.stamp(t) for t in (T0 + k * DAY - 11 * H for k in range(400))
           if N.hm(N.next_time("07:00", t)) != "07:00" or not 0 < N.next_time("07:00", t) - t < 26 * H]
    check("A15", not odd, f"--until 07:00 is 07:00 on all of 400 days {odd[:2]}")

    n, w = night({"s X": job(1, 9), "s Y": job(1, 8), "t": job(1, 7), "l": job(1, 6, kind="l")},
                 others=lambda t: {"t.py"} if t < T0 + 3 * H else (), no_wsl=lambda t: t < T0 + 5 * H)
    at = {x: round((t - T0) / H, 2) for x, t in w.log}
    check("A16", list(at) == ["s X", "s Y", "t", "l"] and all(0 <= at[x] - h < 0.02 for x, h in zip(at, (0, 1, 3, 5))),
          f"two cases of one script, a test somebody else runs until 02:30, one for WSL, switched off until 04:30: "
          f"started after {at} h")
    n, w = night({"long": job(3, 9), "speed": job(0.25, 8, kind="a"), "short": job(1, 7), "mid": job(3.5, 6)})
    at = {x: round((t - T0) / H, 2) for x, t in w.log}
    check("A17", list(at) == ["long", "short", "speed", "mid"]
          and all(0 <= at[x] - h < 0.03 for x, h in zip(at, (0, 0, 3, 3.25))),
          f"a speed test waits for the end of the 3 h case, the 1 h case goes ahead, the one of 3.5 h does not: {at} h")

    n, w = night({"a": job(1 / 6, 9)}, room=lambda t: 0.4 if t < T0 + H else 0.6)
    hang = {"a": dict(age=9, record=600, s=20 * H, limit=H)}
    n2, w2 = night(hang, room=lambda t: 1.0 if t < T0 + 0.5 * H else 0.1)
    n3, w3 = night(hang, 1, n2)
    why = n2.state["off"].get("a made up", "")
    check("A18", 0 <= w.log[0][1] - T0 - H < 60 and verdicts(n2, "a") == ["INTERRUPTED"] and len(w2.log) == 1
          and not n2.state["unrecorded"] and "kept busy" in why and verdicts(n3, "a") == ["FAIL"],
          f"busy until 00:30: it starts at {N.hm(w.log[0][1])}. A case that hangs is {why}: {verdicts(n2, 'a')}; the "
          f"next night, on a quiet PC: {verdicts(n3, 'a')}")

    class Prog(tuple):                                         # (number, start time): compared as psutil does it
        name, cmdline = lambda self: here[1], lambda self: here[2]
    w, got, real = N.World(), [], N.psutil
    N.psutil = types.SimpleNamespace(pids=lambda: [7], Process=lambda pid: Prog((pid, here[0])), Error=psutil.Error)
    try:
        for here in ((1, "bash.exe", ["x.py"]), (2, "python.exe", ["python", "C:\\a\\T.py", "b"]), (3, "cmd.exe", [])):
            w._others = 0.0, w._others[1]                      # (as after 20 s: it looks again)
            got.append(w.others())
    finally:
        N.psutil = real
    check("A19", got == [set(), {"t.py"}, set()], f"program 7 is bash.exe, then python.exe with a test, then cmd.exe: "
          f"the tests seen are {got}")


def part_a():
    old, N.LOOK = N.LOOK, 30.0
    try:
        for part in (a1_random, a2_a4_order, a5_a6_memory, a7_a12_pc, a13_a19_rest):
            part()
    finally:
        N.LOOK = old


# ============================================================================ B: real programs
SLEEPER = "import time; time.sleep(3600)  # check_night"      # (longer than all of B takes, also on a slow day)
CHILD = (f"p = subprocess.Popen([sys.executable, '-c', {SLEEPER!r}])\n"
         "open(sys.argv[1] + '/pids.txt', 'a').write(f'{p.pid}\\n'); print('started', flush=True)\n")
SCRIPTS = {
    "quick": "import time; x = bytearray(150_000_000); time.sleep(1.5); print('F1 exact', len(x), 'PASS')",
    "fails": "import sys; print('T1 7 % off   FAIL'); print('the last line'); sys.exit(1)",
    "words": "print('study NOT VERIFIED')",
    "skips": "print('SKIPPED: nothing to test here')",
    "nice": "import os, psutil  # QApplication()\np = psutil.Process().nice() == psutil.NORMAL_PRIORITY_CLASS\n"
            "s = os.environ.get('SOLVERSTUDIO_SETTINGS'); print('priority', p, s, 'PASS' if p and s else 'FAIL')",
    "waits": "import os, sys, time\nwhile not os.path.exists(sys.argv[1] + '/go'): time.sleep(0.05)\nprint('PASS')",
    # these start a program of their own, as a test does with its solver; "leaves" does not wait for it
    "slow": "import subprocess, sys, os, time  # QApplication()\n"
            f"if os.path.exists(sys.argv[1] + '/go'): print('PASS'); sys.exit(0)\n{CHILD}time.sleep(600)",
    "hang": f"import subprocess, sys, time\n{CHILD}time.sleep(600)",
    "leaves": f"import subprocess, sys, time\n{CHILD}print('done PASS')",
}
DRIVER = """import json, os, sys, time
sys.path.insert(0, sys.argv[1])
import night as N, run_all as R
d = sys.argv[2]
cfg = json.load(open(os.path.join(d, "cfg.json")))
R.CASES[:] = [tuple(c) for c in cfg["cases"]]
N.DIR, N.STORE = os.path.join(d, "night"), os.path.join(d, "test_results.json")
N.REPORT, N.SPLIT = os.path.join(d, "NIGHT_REPORT.md"), os.path.join(d, "none.json")
N.LOOK, N.REST, N.GRACE, N.SHORT = 0.1, 0.1, cfg["grace"], 0
until = cfg["until"] if cfg["until"] > 1e9 else time.time() + cfg["until"]
N.next_time = lambda text, after: until
class PC(N.World):
    free_gb = lambda self: 64.0
    disk_gb = lambda self: 500.0
    mains = lambda self: True
    room = lambda self: 1.0
    commit = lambda self: "abc1234"
N.World = PC
open(os.path.join(d, "runner.txt"), "a").write(f"{os.getpid()}\\n")
sys.exit(N.main(["--now"]))
"""
WRITER = """import sys; sys.path.insert(0, sys.argv[1]); import run_all as R
who, path, n = sys.argv[2], sys.argv[3], int(sys.argv[4])
for k in range(n):
    e = dict(i=k, ok=k % 3 > 0, verdict="PASS" if k % 3 else "FAIL (exit 1)", dt=1.0, detail=["x" * 400],
             when="2026-12-24 23:30", commit=who)
    R.record(f"{who} {k}", dict(e, peak_gb=1.0 + k), path)
    R.record("shared", dict(e, ok=True, verdict="PASS"), path)
"""


def setup(name, cases, until=600.0, grace=60.0):
    """A folder with made-up test scripts and the settings of its night. cases: (script, time limit); until: a time, or
    seconds from the start of the runner (both times `pace`)."""
    until, grace = until if until > 1e9 else until * pace, grace * pace
    cases = [(f, limit * pace) for f, limit in cases]
    d = os.path.join(OUT, name)
    os.makedirs(d, exist_ok=True)
    rows = [(f"{f} {name}", os.path.join(d, f"{name}_{f}.py"), [d], ROOT, limit) for f, limit in cases]
    files = {f"{name}_{f}.py": f"{text}\nopen({os.path.join(d, 'ran.txt')!r}, 'a').write('{f}\\n')\n"
             for f, text in SCRIPTS.items()}
    files |= {"cfg.json": json.dumps(dict(cases=rows, until=until, grace=grace)), "driver.py": DRIVER}
    for f, text in files.items():
        with open(os.path.join(d, f), "w") as fh:
            fh.write(text)
    return d


def text_of(*path):
    try:
        with open(os.path.join(*path), encoding="utf-8", errors="replace") as fh:
            return fh.read()
    except OSError:
        return ""


def wait(what, seconds=60):
    t0 = time.time()
    while time.time() - t0 < seconds * pace:
        if x := what():
            return x
        time.sleep(0.1)
    return None


def programs(numbers):
    """The programs with these numbers (text, with blanks) that run now. Each knows its start time as well: a number
    soon belongs to another program."""
    got = []
    for x in numbers.split():
        with contextlib.suppress(psutil.Error):
            got.append(psutil.Process(int(x)))
    return got


asleep = {}         # {program: has a made-up case started it?}, read once: all command lines at every look took minutes


def sleepers():
    """Every program on this PC that a made-up case has started (also the real Python behind the venv's python.exe)."""
    got = set()
    for pid in psutil.pids():
        with contextlib.suppress(psutil.Error):
            p = psutil.Process(pid)
            if p not in asleep:
                asleep[p] = p.name().lower().startswith("python") and SLEEPER in p.cmdline()
            got |= {p} if asleep[p] else set()
    return got


def part_b():
    global pace
    took = []
    for _ in range(3):
        t0 = time.time()
        subprocess.run([sys.executable, "-c", "import subprocess"])
        took.append(time.time() - t0)
    pace = max(1.0, 2 * max(took))          # (0.1 s on a quiet PC; up to 29 s on an overloaded one, 2026-12-25)
    print(f"a program starts in {max(took):.1f} s now: the times below x {pace:.1f}", flush=True)
    # the same program as those the cases start, but started by nobody the night knows: it must survive all of this
    other, mine = subprocess.Popen([sys.executable, "-c", SLEEPER]), []
    wait(lambda: len(sleepers()) == (2 if sys.prefix != sys.base_prefix else 1))
    bystander = sleepers()

    def start(d, exe="python.exe"):
        cmd = [os.path.join(os.path.dirname(sys.executable), exe), os.path.join(d, "driver.py"), HERE, d]
        with open(os.path.join(d, "console.txt"), "a") as fh:
            # (pythonw.exe, as in the scheduled task: no window, nowhere to print to, and below normal priority, which
            # its cases must not take over)
            out = (dict(creationflags=subprocess.BELOW_NORMAL_PRIORITY_CLASS) if exe == "pythonw.exe" else
                   dict(stdout=fh, stderr=subprocess.STDOUT))
            mine.append(subprocess.Popen(cmd, **out))
        return mine[-1]

    try:
        b1_night(start, bystander)
        b2_two(start)
        b3_killed(start, bystander)
        b4_hard_stop(start, bystander)
    finally:
        for p in [*mine, other]:
            if p.poll() is None:
                R.kill_tree(p.pid)


def b1_night(start, bystander):
    d = setup("b1", [(f, 4 if f == "hang" else 60) for f in SCRIPTS if f not in ("waits", "slow")])
    code = start(d, "pythonw.exe").wait(300 * pace)
    store = R.load_results(os.path.join(d, "test_results.json"))
    got = {k.split(" ")[0]: v["verdict"] for k, v in store.items()}
    want = {"quick": "PASS", "fails": "FAIL (exit 1)", "words": "FAIL (exit 0)", "nice": "PASS", "leaves": "PASS",
            "hang": "FAIL (exit -9)", "skips": "SKIPPED: nothing to test here"}
    check("B1a", got == want and code == 1, f"verdicts {got}, exit {code}")
    if got != want:
        print(text_of(d, "night", "night.log")[-3000:])
        return
    q, h = store["quick b1"], store["hang b1"]
    check("B1b", 0.15 < q["peak_gb"] < 0.4 and 1.4 < q["dt"] < 60 * pace and "passed" not in store["skips b1"]
          and q["commit"] == q["passed"]["commit"] == "abc1234",
          f"recorded: peak {q['peak_gb']} GB (150 MB and Python), {q['dt']:.1f} s, commit {q['commit']}; a skipped "
          "case does not count as verified")
    n, left = len(text_of(d, "pids.txt").split()), sleepers()
    check("B1c", n == 2 and left == bystander and 0 <= h["dt"] - 4 * pace < 5 * pace and "TIMEOUT" in h["detail"],
          f"the hanging case was ended at its limit of {4 * pace:.0f} s ({h['dt']:.1f} s); of the {n} programs it and "
          f"another case had started, {len(left - bystander)} still run; that of somebody else runs on: "
          f"{bystander <= left}")
    rep, full = text_of(d, "NIGHT_REPORT.md"), text_of(d, "TEST_REPORT.md")
    lacks = [x for x in ("**3 passed, 3 failed, 1 skipped; 0 of the 7", "## Failed", "the last line", "| abc1234 |",
                         "## Last verified", "**never**") if x not in rep]
    check("B1d", not lacks and "4 of 7 passed" in full,
          f"NIGHT_REPORT.md lacks {lacks}; TEST_REPORT.md: {'4 of 7 passed' in full}")


def b2_two(start):
    d = setup("b2", [("waits", 300), ("nice", 60)])
    two = [start(d), start(d)]
    wait(lambda: any(p.poll() is not None for p in two))
    open(os.path.join(d, "go"), "w").close()                   # (the first case runs until one of the copies has ended)
    codes, ran = sorted(p.wait(300 * pace) for p in two), sorted(text_of(d, "ran.txt").split())
    check("B2", codes == [0, 3] and ran == ["nice", "waits"],
          f"two copies started together: exit codes {codes}, cases run {ran}")


def b3_killed(start, bystander):
    until = time.time() + 1200 * pace
    d = setup("b3", [("slow", 600)], until)
    start(d)
    state = lambda: json.loads(text_of(d, "night", "state.json") or "{}")                # noqa: E731
    up = lambda: text_of(d, "pids.txt") and state().get("running")                       # noqa: E731
    case = programs(str((wait(up) or {}).get("slow b3", {}).get("pid", "")))
    was = len(sleepers() - bystander)
    for p in programs(text_of(d, "runner.txt")):
        p.kill()
    gone = wait(lambda: sleepers() == bystander and not any(p.is_running() for p in case))
    check("B3a", case and was and gone,
          f"killed while a case runs: the case and the program it had started ended with the runner: {bool(gone)}")
    open(os.path.join(d, "go"), "w").close()                   # (now the slow one is quick)
    setup("b3", [("nice", 60), ("slow", 600)], until)          # another case that never ran, and stands before it
    code = start(d).wait(300 * pace)
    log = [x.split("  ", 1)[1] for x in text_of(d, "night", "night.log").splitlines() if "  " in x]
    log = log[max((i for i, x in enumerate(log) if x.startswith("night until")), default=0):] + [""] * 3
    res = R.load_results(os.path.join(d, "test_results.json"))
    check("B3b", code == 0 and log[1].startswith("INTERRUPTED  slow b3") and log[2].startswith("start  b3_slow")
          and [res.get(k, {}).get("verdict") for k in ("slow b3", "nice b3")] == ["PASS"] * 2
          and "stopped in the middle" in text_of(d, "NIGHT_REPORT.md"),
          f"started again: '{log[1][:80]}', then '{log[2][:14]}' before the other one; exit {code}")

    d = setup("b3c", [("slow", 300)])                          # (half the night: a longer one would not start)
    task, was = start(d, "pythonw.exe"), wait(up)
    night_py = programs(text_of(d, "runner.txt"))
    task.kill()                                                # (the venv's pythonw.exe; night.py is a child of it)
    gone = wait(lambda: sleepers() == bystander and not any(p.is_running() for p in night_py))
    check("B3c", was and night_py and gone, f"the scheduled task is ended: night.py, its case and the program that had "
          f"started end with it: {bool(gone)}")


def b4_hard_stop(start, bystander):
    d = setup("b4", [("slow", 600)], until=4, grace=2)
    R.record("slow b4", result(2.0, "2020-01-01 10:00"), os.path.join(d, "test_results.json"))
    t0 = time.time()
    code, took = start(d).wait(300 * pace), time.time() - t0
    now = R.load_results(os.path.join(d, "test_results.json"))["slow b4"]
    check("B4", code == 0 and took > 6 * pace and text_of(d, "pids.txt") and sleepers() == bystander
          and "INTERRUPTED" in text_of(d, "NIGHT_REPORT.md") and now["ok"] and now["when"] == "2020-01-01 10:00",
          f"still running at the hard stop after {4 * pace:.0f} + {2 * pace:.0f} s: ended ({took:.0f} s with the "
          f"start), INTERRUPTED, exit {code}; its last result stays: {now['verdict']} of {now['when']}")


def b5_writers():
    d = os.path.join(OUT, "b5")
    os.makedirs(d)
    path, n, who = os.path.join(d, "test_results.json"), 8, [f"w{k}" for k in range(5)]
    ps = [subprocess.Popen([sys.executable, "-c", WRITER, HERE, w, path, str(k)], stdout=subprocess.DEVNULL,
                           stderr=subprocess.PIPE, text=True) for w, k in [("victim", 10 ** 6)] + [(w, n) for w in who]]
    victim, ps = ps[0], ps[1:]
    looks, broken, most, killed = 0, 0, 0, False
    try:
        while any(p.poll() is None for p in ps):
            time.sleep(0.005)
            try:
                got = R.load_results(path)
            except ValueError:
                got = {}
            looks, broken, most = looks + 1, broken + (len(got) < most), max(most, len(got))        # (it only grows)
            if not killed and sum(x.startswith("victim") for x in got) > 5:
                R.kill_tree(victim.pid)                        # one writer dies wherever it is just now
                killed = True
        errors = "".join(p.communicate()[1][-200:] for p in ps)
    finally:
        for p in [*ps, victim]:
            if p.poll() is None:
                R.kill_tree(p.pid)
    s = R.load_results(path)
    lost = [f"{w} {k}" for w in who for k in range(n) if f"{w} {k}" not in s]
    check("B5a", killed and looks > 10 and not (lost or broken or errors) and "shared" in s,
          f"{len(who)} programs recorded {2 * n} results each while another was killed: {len(lost)} lost; {broken} of "
          f"{looks} looks at the file met a broken or a shorter one {errors}")
    never, ok = s["w0 3"], s["w0 4"]
    R.record("w0 4", dict(ok, ok=False, verdict="FAIL (exit 1)", when="2026-12-25 01:00", peak_gb=0.2), path)
    x = R.load_results(path)["w0 4"]
    check("B5b", "passed" not in never and x["passed"] == dict(when="2026-12-24 23:30", dt=1.0, commit="w0")
          and x["peak_gb"] == 5.0 and not x["ok"],
          f"after a failure the last pass {x.get('passed')} and the larger peak ({x['peak_gb']} GB) are still there")


def b6_files():
    d = os.path.join(OUT, "b6")
    os.makedirs(d)
    path, report = os.path.join(d, "test_results.json"), os.path.join(d, "NIGHT_REPORT.md")
    R.record("first", result(), path)
    code = "import sys, time; f = open(sys.argv[1]); print('held', flush=True); time.sleep(2)"
    hold = subprocess.Popen([sys.executable, "-c", code, path], stdout=subprocess.PIPE, text=True)
    hold.stdout.readline()
    t0 = time.time()
    R.record("second", result(), path)
    took = time.time() - t0
    check("B6a", set(R.load_results(path)) == {"first", "second"} and hold.wait(60 * pace) == 0,
          f"another program holds the file open for 2 s: recorded after {took:.1f} s, nothing lost")

    c, _ = make("late", age=1, record=60)
    new = lambda: N.Night([c], UNTIL, PC({"late": dict(s=60)}), folder=d, store=path, report=report)  # noqa: E731
    n, good, quiet = new(), text_of(path), io.StringIO()
    n.prepare()
    n.state["unrecorded"][c.name] = result()
    half = good[:len(good) // 2]
    with open(path, "w") as fh:
        fh.write(half)
    with contextlib.redirect_stdout(quiet):
        n.record()
    kept = c.name in n.state["unrecorded"] and text_of(path) == half
    with open(path, "w") as fh:
        fh.write(good)
    n.record()
    check("B6b", kept and not n.state["unrecorded"] and set(R.load_results(path)) == {"first", "second", c.name},
          "a damaged results file is not overwritten; the result waits in state.json and is stored later")
    with open(os.path.join(d, "state.json"), "w") as fh:
        fh.write('{"until": 1, "memo"')
    with contextlib.redirect_stdout(quiet):
        code = new().run()
    check("B6c", code == 0 and os.path.exists(os.path.join(d, "state.damaged.json"))
          and json.loads(text_of(d, "state.json"))["done"] == [c.name],
          "a damaged state.json is put aside, the night goes on")


def b7_world():
    w, ram = N.World(), psutil.virtual_memory().available / 1e9
    t0, c0 = time.time(), w.clock()
    free, disk, idle, mains = w.free_gb(), w.disk_gb(), w.idle(), w.mains()

    def seen():
        w._others = 0.0, w._others[1]                          # (as after 20 s: it looks again)
        return "some_test_of_somebody.py" in w.others()
    before = seen()
    p = subprocess.Popen([sys.executable, "-c", SLEEPER, "tests/some_test_of_somebody.py"])
    try:
        during = wait(seen)
    finally:
        R.kill_tree(p.pid)
    other = not before and during and wait(lambda: not seen())
    states = []
    for on in (True, False):
        w.awake(on)
        states.append(N._k32().SetThreadExecutionState(0x80000000) & 0xFFFFFFFF)         # (returns the state before)
        w.awake(False)
    git = subprocess.run(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, capture_output=True, text=True)
    head = git.stdout.strip()
    room, went = w.room(), w.clock() - c0
    check("B7", 0 < free <= ram + 2 and disk > 0 and isinstance(mains, bool) and idle >= 0 and 0 <= room <= 1
          and other and states == [0x80000001, 0x80000000] and head and w.commit().startswith(head)
          and 0 < went < time.time() - t0 + 1,
          f"free memory {free:.1f} GB (RAM {ram:.1f}); somebody else's test is seen while it runs: {bool(other)}; "
          f"sleep is held off and allowed again ({states[0]:#x}, {states[1]:#x}); share of a processor {room:.2f}; "
          f"code {w.commit()}")


def main():
    if sys.platform != "win32":
        print("SKIPPED: the night runner is for Windows")
        return 0
    shutil.rmtree(OUT, ignore_errors=True)
    os.makedirs(OUT)
    for part in (part_a, part_b, b5_writers, b6_files, b7_world):
        part()
    if not fails:
        shutil.rmtree(OUT, ignore_errors=True)
    print("ALL PASS" if not fails else "FAILED: " + ", ".join(fails))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
