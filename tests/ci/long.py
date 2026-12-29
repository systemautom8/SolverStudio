"""The long tests on GitHub (.github/workflows/long-tests.yml): one machine for each, 5 1/2 hours at most.

    python tests/ci/long.py --matrix            the jobs of the workflow, as JSON
    python tests/ci/long.py --show              the same for people, and what stays on the project's own PC, with the reason
    python tests/ci/long.py --merge <folder> --out <folder>
                                                one table from the results of all jobs; exit code 1 unless all passed

Which: the list "home" of short_tests.json (longer than five minutes, or never timed), and every test file that is not in
tests/run_all.py yet (it is being worked on). Not those of HOME. Nothing is made easier: the time limits of run_all.py
stay, and what does not fit into the job's time DID NOT RUN, which is no pass. Plain Python, any system."""
import argparse
import glob
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import split as S  # noqa: E402

R = S.R
HOME = {                                        # case: why GitHub cannot run it
    "../ImpactStudio/tests/verify_all.py": "a test of another project, which is not in this repository",
    "tests/bench_sph3d.py": "needs an NVIDIA graphics card, and 8 hours with one",
    "tests/bench_gas_plate.py turbulent": "7 hours on the project's PC; GitHub ends a job after 6",
}
UNKNOWN = 3600.0                                # s, assumed for the order of the tests that were never timed
LIMIT = 19000                                   # s, for a test file that has no time limit in run_all.py yet
WORDS = {"geant4": re.compile("geant4|radiation", re.I), "battmo": re.compile("battmo|battery", re.I)}
SPLIT = {                                       # one file on several machines: together they take longer than one job may
    "tests/bench_flow_mesh.py": (["pipe", "duct", "micro"], ["bore"], ["stl", "halves", "layers", "goals"], ["beta"]),
}
EVERY = re.compile(r"no_wsl|run_all|abuse|param|validation|bench_systems")     # they go through all study types


def unlisted():
    """{key: case} of the test files that no case of run_all.py names. A test is a program: it has a __main__ part."""
    named, out = {k.split(" ")[0] for k in S.cases()}, {}
    for f in sorted(glob.glob(os.path.join(R.ROOT, "tests", "*.py"))):
        name = os.path.basename(f)
        k = "tests/" + name
        if k in named or not name.startswith(("bench_", "check_", "gui_", "verify_")):
            continue
        with open(f, encoding="utf-8-sig") as fh:
            if "__main__" in fh.read():
                for args in SPLIT.get(k, ([],)):
                    key = " ".join([k] + args)
                    out[key] = (" ".join([name] + args) + " (not in tests/run_all.py yet)", k, args, R.ROOT, LIMIT)
    return out


def cases():
    return {**S.cases(), **unlisted()}


def planned():
    """The keys of the long tests for GitHub, the longest first: it needs the most time."""
    home = {S.row_key(r): r.get("seconds", UNKNOWN) for r in S.load()["home"]}
    keys = {**home, **dict.fromkeys(unlisted(), UNKNOWN)}
    return sorted((k for k in keys if k not in HOME), key=lambda k: (-keys[k], k))


def parts(k):
    """The large parts of the solver pack that this test may ask for."""
    f = os.path.join(R.ROOT, k.split(" ")[0])
    with open(f, encoding="utf-8-sig") as fh:
        text = fh.read()
    return {p: bool(w.search(text) or EVERY.search(k)) for p, w in WORDS.items()}


def matrix():
    return {"include": [{"job": i, "id": f"{i:02d}", "case": k, **parts(k)} for i, k in enumerate(planned(), 1)]}


def merge(folder, out):
    import merge as M
    entries, jobs = M.collect(folder)
    sentence, rows, times = {k: c[0] for k, c in cases().items()}, [], {}
    for x in matrix()["include"]:
        e = entries.get(sentence[x["case"]])
        v, why = M.verdict({"script": x["case"]}, e, x["job"], jobs.get(x["job"]))
        rows.append((v, x["case"], e["dt"] if e else None, why))
        if v == M.PASSED:
            times[x["case"]] = round(e["dt"], 1)
    worst = {v: i for i, v in enumerate((M.FAILED, M.NOT_RUN, M.PASSED))}
    rows.sort(key=lambda r: (worst[r[0]], r[1]))
    n = {v: sum(r[0] == v for r in rows) for v in worst}
    text = [f"## Long tests: {n[M.PASSED]} of {len(rows)} passed", "",
            f"**{n[M.FAILED]} failed, {n[M.NOT_RUN]} did not run.** {sum(r[2] or 0 for r in rows) / 3600:.1f} h of tests.",
            "", "| Test | Verdict | Time | Reason |", "|---|---|---|---|"]
    text += [f"| {M.plain(k)} | {v if v == M.PASSED else f'**{v}**'} | {'' if s is None else f'{s / 60:.0f} min'} | "
             f"{M.plain(why)} |" for v, k, s, why in rows]
    text += ["", "Only on the project's own PC:", ""] + [f"- {M.plain(k)}: {why}" for k, why in HOME.items()] + [""]
    os.makedirs(out, exist_ok=True)
    for name, data in (("summary.md", "\n".join(text)), ("runner_times.json", json.dumps(times, indent=1))):
        with open(os.path.join(out, name), "w", encoding="utf-8") as fh:
            fh.write(data)
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as fh:
            fh.write("\n".join(text))
    for v, k, _s, why in rows:
        if v != M.PASSED:
            print(f"{v:12s} {k}: {why}")
    print(f"{n[M.PASSED]} of {len(rows)} planned tests passed")
    return 0 if n[M.PASSED] == len(rows) else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description="The long tests on GitHub: see the top of this file.")
    what = ap.add_mutually_exclusive_group(required=True)
    what.add_argument("--matrix", action="store_true")
    what.add_argument("--show", action="store_true")
    what.add_argument("--merge")
    ap.add_argument("--out", default="summary")
    a = ap.parse_args(argv)
    if a.merge:
        return merge(a.merge, a.out)
    m = matrix()
    if a.matrix:
        print(json.dumps(m))
        return 0
    for x in m["include"]:
        print(x["id"], x["case"], *(p for p in WORDS if x[p]))
    print(f"{len(m['include'])} on GitHub; on the project's PC:", *(f"{k}: {w}" for k, w in HOME.items()), sep="\n  ")
    return 0


if __name__ == "__main__":
    sys.exit(main())
