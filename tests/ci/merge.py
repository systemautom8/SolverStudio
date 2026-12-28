"""One table from the results of all jobs of the short tests: every test, its verdict, its time, and the reason.

    python tests/ci/merge.py <folder with the jobs' results> --out <folder>

The first folder holds one folder per job (job-01, job-02, ...; written by tests/ci/run_shard.py). The table goes to
<out>/summary.md and, on GitHub, to the summary page of the run; the times of the passed tests go to
<out>/runner_times.json (tests/ci/split.py --write --runner-times balances the jobs with them).

Exit code 1 if a test has failed or has not run. A test that was planned but reports itself as skipped, or whose result
is missing, has not run: it is never shown as passed. Plain Python, any system."""
import argparse
import glob
import json
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_shard as shard  # noqa: E402
import split as S  # noqa: E402

R = S.R
FAILED, NOT_RUN, SKIPPED, PASSED = "FAILED", "DID NOT RUN", "SKIPPED", "PASSED"       # in the order of the table


def collect(folder):
    """({sentence of a case: its entry}, {job number: its job.json})"""
    entries, jobs = {}, {}
    for f in sorted(glob.glob(os.path.join(folder, "**", "job.json"), recursive=True)):
        with open(f, encoding="utf-8") as fh:
            job = json.load(fh)
        jobs[job["job"]] = job
        entries.update(R.load_results(os.path.join(os.path.dirname(f), "results.json")))
    return entries, jobs


def verdict(row, entry, number, job):
    """(verdict, reason) of a planned test from what its job left behind."""
    k = S.row_key(row)
    if entry is None:
        return NOT_RUN, ("its job left no result" if job is None else "its job ended during this test"
                         if job["running"] == k else "its job ended before this test") + f" (job {number})"
    said, note = entry["verdict"], row.get("note", "")
    if said == "PASS":
        return PASSED, note
    log = f"; the whole output: job-{number:02d}, logs/{shard.file_name(k)}.log"
    if said.startswith(shard.NOT_RUN):
        return NOT_RUN, said[len(shard.NOT_RUN):] + log
    if entry["ok"]:                            # (it printed "SKIPPED: ..." itself)
        return NOT_RUN, f"it says: {said} - what cannot run here belongs on the list SKIP of tests/ci/split.py" + log
    return FAILED, " / ".join([said, *entry.get("bad", [])[:2]]) + log


def table(data, entries, jobs):
    """[(verdict, key, seconds or None, reason)] of all tests on the lists "run" and "skip", the worst first."""
    sentence, out = {k: c[0] for k, c in S.cases().items()}, []
    for number, rows in enumerate(S.jobs(data), 1):
        for row in rows:
            k = S.row_key(row)
            e = entries.get(sentence[k])
            out.append((*verdict(row, e, number, jobs.get(number)), k, e["dt"] if e else None))
    out += [(SKIPPED, r["why"], S.row_key(r), None) for r in data["skip"]]
    worst = {v: i for i, v in enumerate((FAILED, NOT_RUN, SKIPPED, PASSED))}
    return [(v, k, s, why) for v, why, k, s in sorted(out, key=lambda x: (worst[x[0]], x[2]))]


def plain(text, limit=400):
    """Text for a table cell: one line, and nothing in it is taken for markup."""
    text = re.sub(r"\s+", " ", text).strip()
    text = text if len(text) <= limit else text[:limit - 3] + "..."
    return re.sub(r"([\\`*_\[\]<>|~#@&!])", r"\\\1", text)


def page(data, rows, jobs):
    count = {v: sum(r[0] == v for r in rows) for v in (FAILED, NOT_RUN, SKIPPED, PASSED)}
    sentence, planned = {k: c[0] for k, c in S.cases().items()}, len(data["run"])
    spent = sum(r[2] or 0.0 for r in rows)
    known = {S.row_key(r): r["seconds"] for r in data["run"]}
    both = [(r[2], known[r[1]]) for r in rows if r[0] == PASSED]
    facts = [sorted({str(j[f]) for j in jobs.values() if j.get(f)}) for f in ("commit", "machine", "desktop")]
    out = [f"## Short tests: {count[PASSED]} of {planned} passed", "",
           f"**{count[FAILED]} failed, {count[NOT_RUN]} did not run.** {count[SKIPPED]} short tests cannot be judged "
           f"on these machines (below, with the reason); they and {len(data['home'])} longer ones run on the "
           "project's own PC (tests/night.py). What this means: docs/TESTING.md.", ""]
    if both:
        slower = sum(a for a, _ in both) / max(sum(b for _, b in both), 0.1)
        out += [f"{spent / 60:.0f} min of tests in {len(jobs)} job(s); the passed ones took {slower:.1f} times as long "
                "as on the project's PC.", ""]
    out += [f"{what}: {plain('; '.join(f))}  " for what, f in zip(("Tested", "Machines", "Windows"), facts) if f]
    out += ["", "| Test | Verdict | Time | Reason or remark |", "|---|---|---|---|"]
    for v, k, s, why in rows:
        shown = v if v == PASSED else f"**{v}**"
        out.append(f"| {plain(sentence[k], 150)}<br><sub>{plain(k)}</sub> | {shown} | "
                   f"{'' if s is None else f'{s:.0f} s'} | {plain(why)} |")
    out += ["", f"<details><summary>{len(data['home'])} tests for the project's own PC: recorded there at more than "
                f"{S.SHORT / 60:.0f} minutes, or not timed yet</summary>", ""]
    for r in data["home"]:
        time_there = f"{r['seconds'] / 60:.0f} min" if "seconds" in r else plain(r["why"])
        out.append(f"- {plain(S.row_key(r))} ({time_there})")
    return "\n".join(out + ["", "</details>", ""])


def main(argv=None):
    ap = argparse.ArgumentParser(description="Merge the results of all jobs: see the top of this file.")
    ap.add_argument("folder")
    ap.add_argument("--out", required=True)
    a = ap.parse_args(argv)
    data = S.load()
    entries, jobs = collect(a.folder)
    rows = table(data, entries, jobs)
    text = page(data, rows, jobs)
    os.makedirs(a.out, exist_ok=True)
    with open(os.path.join(a.out, "summary.md"), "w", encoding="utf-8") as fh:
        fh.write(text)
    with open(os.path.join(a.out, "runner_times.json"), "w", encoding="utf-8") as fh:
        json.dump({k: round(s, 1) for v, k, s, _why in rows if v == PASSED}, fh, indent=1)
    if os.environ.get("GITHUB_STEP_SUMMARY"):
        with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as fh:
            fh.write(text)
    bad = [r for r in rows if r[0] in (FAILED, NOT_RUN)]
    for v, k, s, why in rows:
        if v != PASSED:
            print(f"{v:12s} {k}: {why}")
    print(f"{sum(r[0] == PASSED for r in rows)} of {len(data['run'])} planned tests passed, {len(bad)} did not")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
