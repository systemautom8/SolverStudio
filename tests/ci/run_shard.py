"""Run one job's share of the short tests (tests/ci/split.py) on a machine that tests/ci/prepare.py has set up.

    <bundle>\\python\\python.exe tests\\ci\\run_shard.py --job 3 --bundle <bundle> --pack <pack> --out <folder>
        --only tests/bench_corrosion.py     this case instead of a job's share (may be given several times)
        --minutes 100                       time for the whole job. What it does not reach has not run - which is not a
                                            pass, and not a failure of the test either

The cases run by the functions of tests/run_all.py: the same commands, the same time limits, the same verdicts. Nothing
here makes a test easier: what these machines cannot judge is on the list "skip" of short_tests.json and is not started.

<folder> gets results.json (as tests/_out/test_results.json, saved after every case), job.json (what was planned and
how far it came), logs\\ (the whole output of every case) and pictures\\ (what a failed case had drawn).
Exit code 0: every case has passed."""
import argparse
import ctypes
import glob
import json
import os
import re
import shutil
import sys
import tempfile
import time
import traceback

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import split as S  # noqa: E402

R = S.R
NOT_RUN = "DID NOT RUN: "


def environment(bundle, pack):
    """What the tests find: the release's Python and solvers, the solver pack, no WSL, a software OpenGL - and nothing
    of what else is installed on GitHub's machines (they have a GCC, a Julia, a Perl of their own; users have not)."""
    root = os.environ.get("SystemRoot", r"C:\Windows")
    path = [os.path.join(root, "System32"), root, os.path.join(root, "System32", "Wbem"),
            os.path.join(root, "System32", "WindowsPowerShell", "v1.0"),
            os.path.join(os.environ.get("ProgramFiles", r"C:\Program Files"), "Git", "cmd")]
    env = {
        "PATH": os.pathsep.join(path),
        "PYTHONPATH": R.ROOT, "PYTHONNOUSERSITE": "1",
        "SOLVERSTUDIO_BUNDLE": bundle, "SOLVERSTUDIO_NATIVE_PACK": pack, "SOLVERSTUDIO_NO_WSL": "1",
        "SOLVERSTUDIO_SETTINGS": "SolverStudioTest", "SOLVERSTUDIO_NO_PACK_PROMPT": "1",
        "SOLVERSTUDIO_SAY_WHY": "1",           # the log says which numbers made a verdict "disagree"
        # Mesa draws with the processor. One sample for each pixel instead of PyVista's 8, and Mesa's own threads: 25 ms
        # a picture instead of 440 (1200 x 700, 4 processors, 2026-12-25). The 3-D view draws itself 5 times a second:
        # with slower pictures than that a window test did nothing else, and ran into its time limit.
        "GALLIUM_DRIVER": "llvmpipe", "PYVISTA_MULTI_SAMPLES": "0",
    }
    # the full name of the temporary folder: GitHub's machines give its short form (RUNNER~1), and a path that a
    # program reports back in full would then look like another one
    env["TEMP"] = env["TMP"] = os.path.realpath(tempfile.gettempdir())
    # Mitsuba's light loop on the processor compiles with LLVM, which neither the release nor the pack has: GitHub's own
    llvm = os.path.join(os.environ.get("ProgramFiles", ""), "LLVM", "bin", "LLVM-C.dll")
    if os.path.isfile(llvm):
        env["DRJIT_LIBLLVM_PATH"] = llvm
    return env


def is_window_test(case):
    with open(R.case_cmd(case)[1], encoding="utf-8-sig") as fh:
        return "QApplication" in fh.read()


def not_run(case, why, dt=0.0, txt=""):
    """The entry of a case without a verdict of its own; for the merger this is no pass."""
    entry, _bad = R.case_entry(case, 1, txt, dt)
    return dict(entry, verdict=NOT_RUN + why)


def file_name(k):
    return re.sub(r"[^A-Za-z0-9]+", "_", k.removeprefix("tests/").replace(".py", ""))[:90].strip("_")


def write_json(path, data):
    R.write_whole(path, json.dumps(data, indent=1))


def keep_pictures(since, folder):
    """Copy what was drawn since then below tests/_out: the newest 12 pictures, up to 20 MB. Only on GitHub's machines,
    which are thrown away afterwards: on the project's PC the pictures stay where they are, and the search through its
    tests/_out took 8 minutes (2026-12-25)."""
    if not os.environ.get("GITHUB_ACTIONS"):
        return
    new = [f for f in glob.glob(os.path.join(R.OUT, "**", "*.png"), recursive=True) if os.path.getmtime(f) >= since]
    size = 0
    for f in sorted(new, key=os.path.getmtime)[-12:]:
        size += os.path.getsize(f)
        if size < 20e6:
            os.makedirs(folder, exist_ok=True)
            shutil.copy2(f, os.path.join(folder, os.path.relpath(f, R.OUT).replace(os.sep, "_")))


def show(text, lines):
    """The end of an output in the job's log. The bar in front keeps GitHub from taking a line for a command to it."""
    for l in [l for l in text.splitlines() if l.strip()][-lines:]:
        print("    |", l[:220])
    sys.stdout.flush()


def run(k, case, left, no_windows, commit):
    """(entry, output) of one case."""
    if no_windows and is_window_test(case):
        return not_run(case, no_windows), ""
    if left < 60:
        return not_run(case, "the time of the job was used up before it"), ""
    limit, t0 = case[4], time.time()
    rc, txt = R.run_case(R.case_cmd(case), case[3], R.case_env(), min(limit, left))
    dt = time.time() - t0
    if rc == -9 and left < limit:              # (stopped by the job's time, not by the limit of the test)
        return not_run(case, f"the time of the job was used up after {dt / 60:.0f} min of it", dt, txt), txt
    entry, bad = R.case_entry(case, rc, txt, dt, commit=commit)
    return dict(entry, bad=[l.strip()[:300] for l in bad[:3]]), txt


def main():
    ap = argparse.ArgumentParser(description="Run one job's share of the short tests: see the top of this file.")
    ap.add_argument("--job", type=int, default=1)
    ap.add_argument("--only", action="append", default=[])
    ap.add_argument("--minutes", type=float, default=100.0)
    for o in ("--bundle", "--pack", "--out"):
        ap.add_argument(o, required=True)
    a = ap.parse_args()
    # (a test's output can hold characters that the code page of a pipe does not have: they must not end the job)
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    t_end = time.time() + a.minutes * 60
    out = os.path.abspath(a.out)
    results, logs = os.path.join(out, "results.json"), os.path.join(out, "logs")
    os.makedirs(logs, exist_ok=True)
    commit = R.code_state()
    os.environ.update(environment(os.path.abspath(a.bundle), os.path.abspath(a.pack)))
    if os.name == "nt":                        # a crash ends a test at once: nobody is here to close a message box
        ctypes.windll.kernel32.SetErrorMode(0x0001 | 0x0002 | 0x8000)
    import long as L                           # (here: it is only needed for the names of the long tests)
    cases = L.cases()
    todo = a.only or [S.row_key(r) for r in S.jobs(S.load())[a.job - 1]]
    unknown = [k for k in todo if k not in cases]
    if unknown:
        raise SystemExit(f"neither a case of tests/run_all.py nor a test file: {', '.join(unknown)}")

    no_windows = desktop = ""
    if any(is_window_test(cases[k]) for k in todo):
        rc, txt = R.run_case([R.PY, os.path.join(HERE, "desktop.py")], R.ROOT, R.case_env(), 300)
        said = [l.strip() for l in txt.splitlines() if l.strip()] or ["(no output)"]
        desktop = next((l for l in said if l.startswith("screen ")), "")
        print("Window tests:", *said[-2:], sep="\n    ", flush=True)
        if rc != 0:
            no_windows = "no window tests on this machine - " + (
                "a process that has drawn a window does not end" if rc == -9 and desktop else said[-1][:200])
            show(txt, 40)
    job = {"job": a.job, "planned": todo, "running": "", "finished": False, "commit": commit, "desktop": desktop,
           "machine": f"{os.environ.get('ImageOS', '')} {os.environ.get('ImageVersion', '')}".strip(),
           "processors": os.cpu_count()}
    failed = 0
    for n, k in enumerate(todo, 1):
        write_json(os.path.join(out, "job.json"), dict(job, running=k))
        print(f"[{n}/{len(todo)}] {k}", flush=True)
        t0 = time.time()
        try:
            entry, txt = run(k, cases[k], t_end - t0, no_windows, commit)
        except Exception as e:  # noqa: BLE001 - the cases after it still have to run
            txt = traceback.format_exc()
            entry = not_run(cases[k], f"{type(e).__name__}: {e}"[:300], time.time() - t0)
        R.record(cases[k][0], entry, path=results)
        name = file_name(k)
        with open(os.path.join(logs, name + ".log"), "w", encoding="utf-8", errors="replace") as fh:
            fh.write(f"{k}\n{entry['verdict']}, {entry['dt']:.1f} s, time limit {cases[k][4]} s\n\n{txt}\n")
        passed = entry["verdict"] == "PASS"
        print(f"    {entry['verdict']}, {entry['dt']:.0f} s; {shutil.disk_usage(out).free / 1e9:.0f} GB of disk free",
              flush=True)
        if not passed:
            failed += 1
            show(txt, 60)
            keep_pictures(t0, os.path.join(out, "pictures", name))
    write_json(os.path.join(out, "job.json"), dict(job, finished=True))
    print(f"{len(todo) - failed} of {len(todo)} passed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
