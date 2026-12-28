"""Check of the scripts in this folder and of the pack builder's options that they use. Plain Python, a few seconds, any
system: no solver, no window, no download. The workflow runs it before anything else.

    python tests/ci/check_ci.py

C1 split.py: a case of run_all.py that is on no list, on two lists, renamed, or put where the rules do not put it, is
   found; the jobs hold every planned case once, a case that needs another's output comes after it in the same job
C2 merge.py: on made-up results - passed, failed, over the time limit, reported as skipped, no result, a job that ended
   in the middle - only a complete set of passes is a success, and nothing else is ever shown as passed
C3 run_shard.py: a real child process that passes, fails, says SKIPPED, runs over the job's time
C4 packbuild.py: with and without --lock every step gets the right package list, and a damaged lock file is refused; an
   overloaded server is asked again after a pause
C5 prepare.py: a package that requirements.txt gained or changed since the release is found; a pack with a solver
   missing is refused before any test starts
C6 the workflow file: every action is pinned to a commit, no value reaches a command line unquoted, the files that name
   the stored parts exist, and each part is fetched from the folders it was stored from
"""
import contextlib
import copy
import glob
import io
import json
import os
import re
import shutil
import sys
import tempfile
import urllib.error
from unittest import mock

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import long as L  # noqa: E402
import merge as M  # noqa: E402
import prepare as P  # noqa: E402
import run_shard as J  # noqa: E402
import split as S  # noqa: E402

R, pb = S.R, P.pb
LISTS = ("run", "skip", "home")
bad = 0


def check(name, good, said=""):
    global bad
    bad += not good
    print(f"{name}  {'PASS' if good else 'FAIL'}{f' - {said}' if said and not good else ''}", flush=True)


def quiet(f, *a, **k):
    """(result or SystemExit, what it printed)"""
    text = io.StringIO()
    with contextlib.redirect_stdout(text):
        try:
            r = f(*a, **k)
        except SystemExit as e:
            r = e
    return r, text.getvalue()


def c1_split():
    data = S.load()
    check("C1 the list fits tests/run_all.py", not S.problems(data), S.problems(data))
    # the rest with the cases that the list and run_all.py both know: a list that is out of date is one failure, above
    now = S.cases()
    data.update({part: [r for r in data[part] if S.row_key(r) in now] for part in LISTS})
    known = {S.row_key(r) for part in LISTS for r in data[part]}
    with mock.patch.object(R, "CASES", [c for c in R.CASES if S.key(c) in known]):
        first = S.row_key(data["run"][0])

        def damaged(name, change, word):
            d = copy.deepcopy(data)
            change(d)
            said = S.problems(d)
            check(f"C1 found: {name}", any(word in x for x in said), said)
        damaged("a case on no list", lambda d: d["run"].pop(0), f"{first} is in tests/run_all.py but in no list")
        damaged("a case on two lists", lambda d: d["home"].append(dict(d["run"][0])), "is listed 2 times")
        damaged("a renamed case", lambda d: d["home"][0].update(script="tests/gone.py"),
                "not in tests/run_all.py any more")
        damaged("a case that judges speed, planned", lambda d: d["run"].append(d["skip"].pop(0)), "not what the rules")
        damaged("a long case, planned", lambda d: d["run"].append(d["home"].pop(0)), "not what the rules")
        damaged("a reason taken away", lambda d: d["skip"][0].update(why=""), "not what the rules")
        jobs = [[S.row_key(r) for r in rows] for rows in S.jobs(data)]
        flat = [k for ks in jobs for k in ks]
        check("C1 every planned case is in exactly one job", sorted(flat) == sorted(S.row_key(r) for r in data["run"]))
        order = [(k, f) for k, first in S.AFTER.items() for f in first if k in flat]
        check("C1 a case that needs another's output comes after it, in the same job",
              all(any(k in ks and f in ks and ks.index(f) < ks.index(k) for ks in jobs) for k, f in order), order)
        m = S.matrix(data)["include"]
        check("C1 the large parts of the pack go to one job each", all(sum(x[p] for x in m) == 1 for p in S.PARTS), m)


def c2_merge(tmp):
    data, sentence = S.load(), {k: c[0] for k, c in S.cases().items()}
    jobs = [[S.row_key(r) for r in rows] for rows in S.jobs(data)]

    def merged(name, spoil=lambda i, k: None, jobs_gone=(), stopped_at=None):
        """Made-up artifacts of all jobs, merged: (exit code, {key: verdict}, page, times). spoil(job, key) gives the
        output of a case that does not pass."""
        folder = os.path.join(tmp, name)
        for i, ks in enumerate(jobs, 1):
            if i in jobs_gone:
                continue
            d, running = os.path.join(folder, f"job-{i:02d}"), ""
            store = {}
            for k in ks:
                if k == stopped_at:
                    running = k
                    break
                rc, txt = spoil(i, k) or (0, "all fine  PASS")
                case = S.cases()[k]
                e, lines = R.case_entry(case, rc, txt, 12.0)
                store[sentence[k]] = J.not_run(case, txt, 1.0) if rc == "not run" else dict(e, bad=lines[:3])
            os.makedirs(d)
            J.write_json(os.path.join(d, "results.json"), store)
            J.write_json(os.path.join(d, "job.json"), {"job": i, "planned": ks, "running": running,
                                                       "finished": not running})
        rc, _said = quiet(M.main, [folder, "--out", os.path.join(folder, "summary")])
        rows = M.table(data, *M.collect(folder))
        with open(os.path.join(folder, "summary", "runner_times.json"), encoding="utf-8") as fh:
            times = json.load(fh)
        with open(os.path.join(folder, "summary", "summary.md"), encoding="utf-8") as fh:
            return rc, {k: (v, why) for v, k, _s, why in rows}, fh.read(), times
    n = len(data["run"])
    rc, got, text, times = merged("good")
    check("C2 all passed: success, and the skipped ones are shown with their reasons",
          rc == 0 and f"{n} of {n} passed" in text and len(times) == n
          and all(got[S.row_key(r)] == (M.SKIPPED, r["why"]) and r["why"] for r in data["skip"]), text[:300])
    a, b, c, d = jobs[0][0], jobs[1][0], jobs[2][0], jobs[3][0]
    outputs = {a: (1, "V1 stress 1.2 | limit 1.0 <b>  FAIL"), b: (-9, "half of it\nTIMEOUT"),
               c: (0, "SKIPPED: no graphics card"), d: ("not run", "the time of the job was used up before it")}
    rc, got, text, times = merged("spoilt", lambda i, k: outputs.get(k), jobs_gone=(6,), stopped_at=jobs[4][1])
    check("C2 a failed test is shown as failed, with its line",
          got[a][0] == M.FAILED and "V1 stress" in got[a][1], got[a])
    check("C2 so is one that ran into its time limit", got[b][0] == M.FAILED and "TIMEOUT" in got[b][1], got[b])
    check("C2 a planned test that reports itself as skipped did not run", got[c][0] == M.NOT_RUN, got[c])
    check("C2 one that the job had no time for did not run", got[d][0] == M.NOT_RUN and "used up" in got[d][1], got[d])
    check("C2 the test during which a job ended, and those after it, did not run",
          "ended during" in got[jobs[4][1]][1] and all(got[k][0] == M.NOT_RUN for k in jobs[4][1:])
          and got[jobs[4][0]][0] == M.PASSED, got[jobs[4][1]])
    check("C2 without the result of a job its tests did not run", all(got[k][0] == M.NOT_RUN for k in jobs[5]))
    lost = 4 + len(jobs[4]) - 1 + len(jobs[5])
    check("C2 such a run is no success, and the numbers are right", rc == 1 and f"{n - lost} of {n} passed" in text
          and len(times) == n - lost, text[:200])
    check("C2 the output of a test cannot change the table", "1.2 \\| limit 1.0 \\<b\\>" in text)
    rc, got, text, _t = merged("empty", jobs_gone=range(1, len(jobs) + 1))
    check("C2 no results at all: no success", rc == 1 and f"0 of {n} passed" in text, text[:200])


def c3_shard(tmp):
    def one(code, left=1e6, limit=60):
        f = os.path.join(tmp, "case.py")
        with open(f, "w", encoding="utf-8") as fh:
            fh.write(code)
        return J.run("case", ("made up", f, [], tmp, limit), left, "", "")[0]
    said = one("print('all fine  PASS')")
    check("C3 a test that passes", said["verdict"] == "PASS" and said["ok"], said)
    said = one("print('V1  FAIL')")
    check("C3 one that prints FAIL and ends with 0 has failed", not said["ok"] and said["bad"] == ["V1  FAIL"], said)
    check("C3 one that ends with 3 has failed", one("import sys; sys.exit(3)")["verdict"] == "FAIL (exit 3)")
    said = one("print('SKIPPED: no card')")["verdict"]
    check("C3 one that says SKIPPED is no pass", said == "SKIPPED: no card", said)
    said = one("print(1)", left=30)["verdict"]
    check("C3 without time for it a test is not started", said.startswith(J.NOT_RUN), said)
    window = os.path.join(tmp, "window.py")
    with open(window, "w", encoding="utf-8") as fh:
        fh.write("from PySide6.QtWidgets import QApplication\nprint('PASS')\n")
    said = J.run("w", ("made up", window, [], tmp, 60), 1e6, "no window tests on this machine", "")[0]["verdict"]
    check("C3 a window test on a machine that cannot show windows is not started", said.startswith(J.NOT_RUN), said)
    names = [J.file_name(k) for k in S.cases()]
    check("C3 every case has a log of its own", len(set(names)) == len(names))


def c4_packbuild(tmp):
    lock = os.path.join(P.ROOT, "packaging", "pack_lock_win64.txt")
    good = pb.read_lock(lock)
    check("C4 the lock file fits the pack builder",
          len(good["sha256"]) > 50 and len(good["wheels"]) == len(pb.PIP_WHEELS))
    with open(lock, encoding="utf-8") as fh:
        text = fh.read()
    check("C4 it names no folder of a PC", not any(w in text for w in (":\\", ":/U", "file:", "\\Users", "/home")))
    ccx = next(l for l in text.splitlines() if "/calculix-" in l)
    for name, wrong in (("a package missing", text.replace(ccx + "\n", "")),
                        ("another version", text.replace(ccx, ccx.replace("calculix-2.24", "calculix-2.23"))),
                        ("a checksum missing", text.replace(ccx, ccx.split("#")[0])),
                        ("another server", text.replace(ccx, ccx.replace("conda.anaconda.org", "example.org"))),
                        ("a wheel missing", "\n".join(l for l in text.splitlines() if not l.startswith("#pip PyNEC")))):
        f = os.path.join(tmp, "lock.txt")
        with open(f, "w", encoding="utf-8") as fh:
            fh.write(wrong)
        r, _said = quiet(pb.read_lock, f)
        check(f"C4 refused: {name}", wrong != text and isinstance(r, SystemExit), r)
    def server(codes):
        """A stand-in for urlopen: it answers with these errors first, then with the file."""
        def urlopen(url, **_k):
            if codes:
                raise urllib.error.HTTPError(url, codes.pop(0), "made up", {}, None)
            r = io.BytesIO(b"data")
            r.headers = {"Content-Length": "4"}
            return r
        return urlopen
    for name, codes, pauses, there in (("overloaded twice, then the file", [503, 503], [20, 40], True),
                                       ("overloaded three times", [503, 503, 503], [20, 40], False),
                                       ("no such file: no pause", [404, 404, 404], [], False)):
        f, slept = os.path.join(tmp, "download"), []
        with mock.patch.object(pb.urllib.request, "urlopen", server(codes)), \
                mock.patch.object(pb.time, "sleep", slept.append):
            r, _said = quiet(pb.download, "https://example.org/x", f)
        check(f"C4 a server {name}", slept == pauses and os.path.isfile(f) == there == (r == f), f"{r}, {slept}")
        if there:
            os.remove(f)
    # main() with every step replaced: until 2026-12-25 its own variable `lock` (the file that keeps a second builder
    # out) took the place of the package list, and every build - without --lock too - would have ended in make_env
    pack, got, old = os.path.join(tmp, "pack"), [], dict(vars(pb))
    parts = dict.fromkeys((*pb.EXPECTED, "openfoam", "battmo"), {})

    def step(name):
        return lambda *a, **k: got.append((name, *(x for x in a if not isinstance(x, str))))
    try:
        for f in ("make_env", "get_openems", "pip_wheels", "get_geant4_data", "get_lammps", "get_openfoam",
                  "get_battmo"):
            setattr(pb, f, step(f))
        pb.find_7zip, pb.write_manifest = lambda: "7z", lambda _pack: {"components": parts}
        pb.bundled_nucdata, pb.NEED_GB, pb.NEED_GB_G4 = lambda: None, 0.001, 0
        exact = {"make_env": (good,), "pip_wheels": (None, None, good)}
        plain = {"make_env": (None,), "pip_wheels": (None, None, None)}
        for name, opts, want, steps in (
                ("the default", [], plain, 7), ("--lock", ["--lock", lock], exact, 7),
                ("the options of prepare.py", ["--lock", lock, "--no-geant4-data", "--no-battmo"], exact, 5)):
            got.clear()
            r, said = quiet(pb.main, [pack, *opts])
            lists = {g[0]: g[1:] for g in got if g[0] in want}
            check(f"C4 {name}: every step, with the right package list",
                  not isinstance(r, SystemExit) and len(got) == steps and lists == want, f"{r} {got} {said}")
        for part, f in (("geant4-data", "get_geant4_data"), ("battmo", "get_battmo")):
            got.clear()
            quiet(pb.main, [pack, "--only", part])
            check(f"C4 --only {part}: that step alone", [g[0] for g in got] == [f], got)
    finally:
        vars(pb).update(old)


def c5_requirements(tmp):
    site, req = os.path.join(tmp, "site"), os.path.join(tmp, "requirements.txt")
    for name, ver in (("Py_Thing", "1.0"), ("other.one", "2.1")):
        d = os.path.join(site, f"{name}-{ver}.dist-info")
        os.makedirs(d)
        with open(os.path.join(d, "METADATA"), "w", encoding="utf-8") as fh:
            fh.write(f"Metadata-Version: 2.1\nName: {name}\nVersion: {ver}\n")

    def new(text):
        with open(req, "w", encoding="utf-8") as fh:
            fh.write(text)
        return quiet(P.new_packages, site, req)[0]
    check("C5 nothing new", new("# note\npy-thing==1.0\nother-one==2.1  # x\nPyMuPDF==9\n") == [])
    check("C5 a new and a changed package",
          new("py_thing==1.1\nother.one==2.1\nnew==3\n") == ["py_thing==1.1", "new==3"])
    check("C5 a line it cannot read is an error", isinstance(new("py-thing>=1.0\n"), SystemExit))
    real = os.path.join(P.ROOT, "requirements.txt")
    check("C5 requirements.txt can be read", isinstance(quiet(P.new_packages, site, real)[0], list))

    # empty files where the pack's manifest looks for its solvers
    pack, bundle, packages = (os.path.join(tmp, d) for d in ("pack", "bundle", "pack/env/Lib/site-packages"))
    for f in ("pack/env/python.exe", "pack/env/Library/bin/ccx.exe", "pack/env/Library/bin/gcc.exe",
              "pack/env/Lib/site-packages/dolfinx/__init__.py", "pack/lammps/bin/lmp.exe", "pack/openEMS/openEMS.exe",
              "pack/openfoam/bin/simpleFoam.exe", "bundle/solvers/nucdata/endfb-viii.0-hdf5/cross_sections.xml",
              *(f"pack/env/Lib/site-packages/{w.replace('==', '-')}.dist-info/METADATA" for w in pb.PIP_WHEELS)):
        os.makedirs(os.path.join(tmp, os.path.dirname(f)), exist_ok=True)
        with open(os.path.join(tmp, f), "w", encoding="utf-8"):
            pass
    r, said = quiet(P.finish, bundle, pack)
    with open(os.path.join(pack, "manifest.json"), encoding="utf-8") as fh:
        have = set(json.load(fh)["components"])
    check("C5 a complete pack gets its manifest, with the nuclear data of the release", r is None
          and have == {*pb.EXPECTED, "openfoam", "nucdata"} - {"geant4"}, f"{r} {have} {said}")
    os.makedirs(os.path.join(pack, "geant4-data", "G4EMLOW8.8"))
    r, said = quiet(P.finish, bundle, pack)
    check("C5 and Geant4 where its data sets are", r is None and "geant4" in said, f"{r} {said}")
    shutil.rmtree(os.path.join(packages, "dolfinx"))
    os.remove(os.path.join(pack, "lammps", "bin", "lmp.exe"))
    r, said = quiet(P.finish, bundle, pack)
    check("C5 an incomplete pack is refused, by name", isinstance(r, SystemExit) and "fenicsx, lammps" in str(r), r)


def c6_workflow():
    lists = r"^( *){}: *(?:\|\n((?:\1 +\S+\n)+)|(\S+)\n)"
    short, long_ = (workflow_rules(f) for f in ("short-tests.yml", "long-tests.yml"))
    made, _tests, fetched = short.partition("\n  tests:\n")
    made = {tuple((a or b).split()) for _indent, a, b in re.findall(lists.format("paths"), made, re.M)}
    for name, text in (("short", fetched), ("long", long_)):
        got = {tuple((a or b).split()) for _indent, a, b in re.findall(lists.format("path"), text, re.M)}
        check(f"C6 every part is fetched as it was stored ({name})", len(made) == 4 and made <= got, f"{made} {got}")
    names = [re.findall(r"^          ((?:BUNDLE|BASE|GEANT4|BATTMO):.*(?:\n {12,}.*)*)", t, re.M) for t in (short, long_)]
    check("C6 both workflows give the stored parts the same names", len(names[0]) == 4 and names[0] == names[1], names)


def c7_long():
    m = L.matrix()["include"]
    keys, home = [x["case"] for x in m], {S.row_key(r) for r in S.load()["home"]}
    check("C7 every long test is on GitHub, or stays at home with a reason",
          home <= {*keys, *L.HOME} and not set(keys) & set(L.HOME) and all(L.HOME.values()), home - {*keys, *L.HOME})
    check("C7 no rule names a test that is gone", set(L.HOME) <= set(L.cases()), set(L.HOME) - set(L.cases()))
    check("C7 one job each, 256 at most (GitHub's limit)", len(set(keys)) == len(keys) == len({x["id"] for x in m}) < 257)
    check("C7 none of them runs with the short tests too", not set(keys) & {S.row_key(r) for r in S.load()["run"]})
    files = {"tests/" + f for f in os.listdir(os.path.join(P.ROOT, "tests"))
             if f.startswith(("bench_", "check_", "gui_", "verify_")) and f.endswith(".py")}
    lost = sorted(f for f in files if f not in {k.split(" ")[0] for k in L.cases()})
    check("C7 no test file is forgotten", not lost, lost)
    names = [J.file_name(k) for k in L.cases()]
    check("C7 every test has a log of its own", len(set(names)) == len(names))


def workflow_rules(file):
    """The rules of every workflow; its text without the comments."""
    with open(os.path.join(P.ROOT, ".github", "workflows", file), encoding="utf-8") as fh:
        text = "\n".join(l.split(" #")[0].rstrip() for l in fh if not l.lstrip().startswith("#"))
    uses = re.findall(r"uses: *(\S+)", text)
    check("C6 every action is pinned to a commit", uses and all(re.search(r"@[0-9a-f]{40}$", u) for u in uses), uses)
    check("C6 read-only, no secrets, never pull_request_target", "permissions:\n  contents: read\n" in text and not
          re.search(r"secrets\.|pull_request_target|: *write\b|github\.token|GITHUB_TOKEN", text))
    # a command: what follows "run:", with the deeper lines below it
    runs = re.findall(r"^( *)(?:- )?run: *(.*\n(?:\1 +.*\n|\n)*)", text, re.M)
    check("C6 values reach commands through the environment only",
          len(runs) >= 5 and not any("${{" in r for _indent, r in runs), runs)
    files = [f for h in re.findall(r"hashFiles\(([^)]*)\)", text) for f in re.findall(r"'([^']*)'", h)]
    gone = [f for f in files if not glob.glob(os.path.join(P.ROOT, f), recursive=True)]
    check("C6 the files that name the stored parts exist", len(files) >= 8 and not gone, gone)
    return text


def main():
    os.makedirs(R.OUT, exist_ok=True)          # (on the repository's drive: run_all.py names a script relative to it)
    tmp = tempfile.mkdtemp(prefix="check_ci_", dir=R.OUT)
    try:
        c1_split()
        c6_workflow()
        c7_long()
        for f in (c2_merge, c3_shard, c4_packbuild, c5_requirements):
            d = os.path.join(tmp, f.__name__)
            os.makedirs(d)
            f(d)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    print("ALL PASS" if not bad else f"SOME FAIL ({bad})")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
