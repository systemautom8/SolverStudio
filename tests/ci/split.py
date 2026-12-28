"""Which cases of tests/run_all.py run on GitHub (.github/workflows/short-tests.yml), which are shown there as SKIPPED,
and which are for the project's own PC. The answer is tests/ci/short_tests.json, made by this script:

    python tests/ci/split.py --write [--runner-times FILE]
        On the PC that holds the recorded times (tests/_out/test_results.json), after a case was added, renamed or
        timed; commit the file it writes. A case is short when it was recorded at 5 minutes or less; the rules below
        say which short ones GitHub's machines cannot judge. FILE is runner_times.json from the "summary" artifact of a
        finished run on GitHub: the jobs are then balanced by the times measured there.
    python tests/ci/split.py --check     exit code 1 if a case is in no list or in two, a listed case does not exist any
                                         more, or the file is not what the rules give. The workflow starts with this.
    python tests/ci/split.py --matrix    the jobs of the workflow, as JSON
    python tests/ci/split.py --show      the jobs with their cases and times

The file: "run" (on GitHub; tests/night.py reads this list too - what GitHub does not run, the night does), "skip"
(short, but not for GitHub: with the reason) and "home" (longer, or never timed). Plain Python, any system.
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import run_all as R  # noqa: E402

DATA = os.path.join(HERE, "short_tests.json")
SHORT = 300.0               # s, as in tests/night.py
JOBS = 20                   # GitHub runs 20 jobs of a free account at once

# ---- the rules, read in the tests on 2026-12-24. A new case is to be read for them before it goes to GitHub: --write
# names the new ones. A case is its script and arguments, as run_all.py has them.
SPEED = "judges speed, and a virtual machine shared with others cannot: "
SKIP = {
    "tests/gui_smoke_results_motion.py":
        SPEED + "a slider step within 0.15 s, an animation that starts within 0.5 s and shows 10 pictures a second",
    "tests/gui_smoke_antenna_types.py": SPEED + "the window never pauses for 2 s during a run",
    "tests/gui_smoke_electronics.py": SPEED + "the window never pauses for 2 s during a run",
    "tests/gui_smoke_robust.py": SPEED + "Stop is shown within 2 s and the window never pauses for 2 s",
    "tests/check_stop_native_flow.py": SPEED + "the window answers within 1 s after Stop",
    "tests/check_runctl.py":
        SPEED + "a watchdog shortened to 3 s must not take a working process for a hung one (on a busy PC it did)",
    "tests/perf_dem_threads.py count=2000 cores=1,4 engines=LIGGGHTS,Yade": "needs LIGGGHTS and Yade, which run in WSL",
    "tests/bench_illumination.py --mitsuba=gpu": "needs an NVIDIA graphics card",
    "tests/bench_electric.py": "reads the material library of an installed SOLIDWORKS (licensed software)",
    "tests/gui_smoke_materials.py": "picks a material from the library of an installed SOLIDWORKS (licensed software)",
}
# large parts of the solver pack that few cases need: only the job that has these cases gets them
PARTS = {
    "geant4": ["tests/bench_radiation_own_mc.py", "tests/gui_smoke_radiation_actual.py",
               "tests/gui_smoke_radiation_b9.py", "tests/gui_smoke_solver_status.py"],   # (the last lists the pack)
    "battmo": ["tests/bench_battery_battmo.py"],
}
# cases that read what others leave in tests/_out or in the user's documents: in the same job, after them
AFTER = {
    "tests/gui_smoke_section.py": ["tests/bench_impact.py drop", "tests/gui_smoke_flow.py"],
    "tests/gui_smoke_drop_setup.py": ["tests/bench_impact.py drop"],
}
# longer than SHORT, but short cases need what they leave behind (19 minutes on the project's PC)
ALSO = ["tests/bench_impact.py drop"]
# shown beside the verdict: what GitHub cannot check of a case ...
_CPU = "Mitsuba on the processor, not on a graphics card"
NOTE = {
    "tests/bench_antennas.py": "without Meep (WSL): the program's own wire code is the second one for the monopole",
    "tests/bench_rf_wall.py": "without Meep (WSL): openEMS and the program's own FDTD",
    "tests/gui_smoke_radiation_b9.py": "neutrons on Geant4 alone, as OpenMC needs WSL",
    "tests/gui_smoke_radiation_actual.py": "Geant4 and the program's own Monte Carlo, as OpenMC needs WSL",
    "tests/gui_smoke_sph3d.py": "DualSPHysics on the processor, not on a graphics card",
    "tests/bench_illum_curved.py": _CPU,
    "tests/bench_illum_ies.py": _CPU,
    "tests/bench_illum_polarization.py": _CPU,
    "tests/bench_illum_spectral.py": _CPU,
    # ... and the time limits that stay, because they are far away (measured on the project's PC)
    "tests/check_sidebyside.py": "has a time limit: three waits of 1 s side by side end within 2 s (1.03 s)",
    "tests/check_mesh_cache.py": "has a time limit: a stored mesh takes less than half of meshing (0.016 s of 0.57 s)",
    "tests/gui_smoke_results_cache.py": "has a time limit: stored results open within 60 s (0.9 s)",
    "tests/check_vtk_threads.py": "has a time limit: no pause of 20 s (a deadlock)",
}


def key(case):
    """'tests/bench_x.py arg ...': what names a case here (its sentence in run_all.py is for people)."""
    script = os.path.relpath(case[1], R.ROOT) if os.path.isabs(case[1]) else case[1]
    return " ".join([script.replace("\\", "/"), *case[2]])


def row_key(row):
    return " ".join([row["script"], *row.get("args", [])])


def cases():
    """{key: case}, in the order of run_all.py."""
    return {key(c): c for c in R.CASES}


def load(path=DATA):
    with open(path, encoding="utf-8") as fh:
        return json.load(fh)


def make(seconds, runner=None):
    """The content of short_tests.json from {key: recorded seconds} and {key: seconds measured on GitHub}."""
    out = {"about": "Made by tests/ci/split.py --write, where the rules and reasons are: do not edit it by hand.",
           "run": [], "skip": [], "home": []}
    for k in cases():
        script, *args = k.split(" ")
        row = {"script": script, **({"args": args} if args else {})}
        s = seconds.get(k)
        if s is not None:
            row["seconds"] = round(s, 1)
        if s is None or s > SHORT and k not in ALSO:
            out["home"].append(row if s is not None else dict(row, why="no recorded time yet"))
        elif k in SKIP:
            out["skip"].append(dict(row, why=SKIP[k]))
        else:
            if (runner or {}).get(k) is not None:
                row["runner_seconds"] = round(runner[k], 1)
            row.update({f: v for f, v in (("needs", [p for p, ks in PARTS.items() if k in ks]), ("after", AFTER.get(k)),
                                          ("note", NOTE.get(k))) if v})
            out["run"].append(row)
    for part in ("run", "skip", "home"):
        out[part].sort(key=row_key)
    return out


def text(data):
    """JSON with one case per line, so that a change can be read in a diff."""
    lines = ["{", f' "about": {json.dumps(data["about"])},']
    for part in ("run", "skip", "home"):
        rows = ",\n".join("  " + json.dumps(r) for r in data[part])
        lines.append(f' "{part}": [\n{rows}\n ]' + ("" if part == "home" else ","))
    return "\n".join(lines + ["}"]) + "\n"


def seconds_of(data):
    """({key: seconds}, {key: seconds on GitHub}) as the file holds them."""
    rows = [r for part in ("run", "skip", "home") for r in data[part]]
    return ({row_key(r): r["seconds"] for r in rows if "seconds" in r},
            {row_key(r): r["runner_seconds"] for r in rows if "runner_seconds" in r})


def problems(data):
    """Every reason why the file does not fit run_all.py and the rules, in words ([]: it fits)."""
    now, listed, bad = cases(), [row_key(r) for part in ("run", "skip", "home") for r in data[part]], []
    if len(now) != len(R.CASES):
        bad.append("two cases of tests/run_all.py have the same script and arguments")
    bad += [f"{k} is in tests/run_all.py but in no list" for k in now if k not in listed]
    bad += [f"{k} is listed {listed.count(k)} times" for k in sorted(set(listed)) if listed.count(k) > 1]
    bad += [f"{k} is listed but not in tests/run_all.py any more" for k in sorted(set(listed)) if k not in now]
    # a renamed case would otherwise lose its reason, its part of the pack or its order without a word
    ruled = {k for d in (SKIP, NOTE, AFTER) for k in d} | {k for ks in (*PARTS.values(), *AFTER.values()) for k in ks}
    bad += [f"a rule of tests/ci/split.py names {k}, not a case of tests/run_all.py" for k in sorted(ruled - set(now))]
    order, run = list(now), {row_key(r) for r in data["run"]}
    for k, first in AFTER.items():
        for f in first:
            if k in run and f not in run:
                bad.append(f"{k} runs on GitHub but needs the output of {f}, which does not")
            elif k in now and f in now and order.index(f) > order.index(k):
                bad.append(f"{k} needs the output of {f}, which comes later in tests/run_all.py")
    if not bad and make(*seconds_of(data)) != data:
        bad.append("the file is not what the rules of tests/ci/split.py give")
    return bad


def weight(row, ratio):
    return row.get("runner_seconds") or row.get("seconds", 0.0) * ratio


def jobs(data, n=JOBS):
    """[[row, ...], ...]: the cases of each job. Cases that need each other's output or the same large part of the pack
    stay together; the biggest group goes first, each to the job with the least work so far. In a job the order is that
    of run_all.py."""
    rows = {row_key(r): r for r in data["run"]}
    both = [r for r in rows.values() if r.get("runner_seconds") and r.get("seconds")]
    ratio = sum(r["runner_seconds"] for r in both) / sum(r["seconds"] for r in both) if both else 1.0
    group = {k: k for k in rows}

    def top(k):
        while group[k] != k:
            k = group[k]
        return k
    first = {}
    for k, r in rows.items():
        for other in r.get("after", []) + [first.setdefault(p, k) for p in r.get("needs", [])]:
            group[top(k)] = top(other)
    groups = {}
    for k in rows:
        groups.setdefault(top(k), []).append(k)
    work = lambda ks: sum(weight(rows[k], ratio) for k in ks)  # noqa: E731
    out = [[] for _ in range(max(1, min(n, len(groups))))]
    for ks in sorted(groups.values(), key=lambda ks: (-work(ks), ks)):
        min(out, key=work).extend(ks)
    order = {k: i for i, k in enumerate(cases())}
    return [[rows[k] for k in sorted(ks, key=order.get)] for ks in out]


def matrix(data):
    """The workflow's jobs: number, parts of the pack to fetch, and the names of its artifacts."""
    js = jobs(data)
    return {"include": [{"job": i, "of": len(js), "id": f"{i:02d}",
                         **{p: any(p in r.get("needs", []) for r in rows) for p in PARTS}}
                        for i, rows in enumerate(js, 1)]}


def recorded(entry):
    """Seconds of a case by its record. The last pass counts too: a run that failed may have ended early."""
    return max(entry["dt"], (entry.get("passed") or {}).get("dt", 0.0))


def write(runner_file):
    store, name = R.load_results(), {c[0]: k for k, c in cases().items()}
    old = load() if os.path.isfile(DATA) else {"run": [], "skip": [], "home": []}
    known, runner = seconds_of(old)
    # (a PC without the recorded time of a case keeps the one in the file)
    seconds = {**known, **{name[n]: recorded(e) for n, e in store.items() if n in name}}
    if runner_file:
        with open(runner_file, encoding="utf-8") as fh:
            runner.update(json.load(fh))
    data = make(seconds, runner)
    bad = problems(data)
    if bad:
        print("not written:", *bad, sep="\n  ")
        return 1
    with open(DATA, "w", encoding="utf-8", newline="\n") as fh:
        fh.write(text(data))
    was = {row_key(r) for r in old["run"]}
    new = [row_key(r) for r in data["run"] if row_key(r) not in was]
    if was and new:
        print("New for GitHub. Read each for a limit on speed, a licensed program or a graphics card, and for output "
              "of another case that it needs (rules at the top of split.py):", *new, sep="\n  ")
    for r in data["home"]:
        if "seconds" not in r:
            print("no recorded time yet, so for the project's PC:", row_key(r))
    show(data, False)
    return 0


def show(data, every=True):
    js = jobs(data)
    s = lambda rows: sum(r.get("seconds", 0.0) for r in rows)  # noqa: E731
    if every:
        for i, rows in enumerate(js, 1):
            print(f"job {i:2d}: {s(rows) / 60:5.1f} min, {len(rows)} cases"
                  + "".join(f", {p}" for p in PARTS if any(p in r.get("needs", []) for r in rows)))
            for r in rows:
                print(f"        {r['seconds']:6.1f} s  {row_key(r)}")
    print(f"{len(R.CASES)} cases: {len(data['run'])} on GitHub ({s(data['run']) / 60:.0f} min on the project's PC, in "
          f"{len(js)} jobs of {min(map(s, js)) / 60:.1f} to {max(map(s, js)) / 60:.1f} min), {len(data['skip'])} short "
          f"but not for GitHub ({s(data['skip']) / 60:.0f} min), {len(data['home'])} for the project's PC "
          f"({s(data['home']) / 3600:.1f} h, {sum('seconds' not in r for r in data['home'])} of them never timed)")


def main():
    ap = argparse.ArgumentParser(description="Which tests run on GitHub: see the top of this file.")
    what = ap.add_mutually_exclusive_group(required=True)
    for o in ("write", "check", "matrix", "show"):
        what.add_argument("--" + o, action="store_true")
    ap.add_argument("--runner-times")
    a = ap.parse_args()
    if a.write:
        return write(a.runner_times)
    data = load()
    if a.matrix:
        print(json.dumps(matrix(data)))
        return 0
    if a.check:
        bad = problems(data)
        if bad:
            print(*(f"FAIL: {b}" for b in bad), sep="\n")
            print("On the PC with the recorded times: python tests/ci/split.py --write, then commit short_tests.json.")
            return 1
    show(data, a.show)
    return 0


if __name__ == "__main__":
    sys.exit(main())
