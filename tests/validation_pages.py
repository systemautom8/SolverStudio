"""The public validation pages (docs/validation/) and the test results they rest on (solverstudio/validation/status.json).

  python tests/validation_pages.py            takes over the last recorded results and writes the pages
  python tests/validation_pages.py --check    says what is wrong or out of date, writes nothing

The rows themselves (solverstudio/validation/<study>.json) are edited by hand: what the program offers, the evidence for
it, the range that evidence covers and what is missing. Their grades are worked out by solverstudio/core/validation.py.
problems() is the guard: a row cannot cite a test that is not in the suite, a line that no longer stands in that test (so
a limit cannot be loosened without someone looking at the row again), or a result that failed when it last ran."""
import ast
import collections
import glob
import html
import json
import os
import re
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.core import validation as va  # noqa: E402

PAGES = os.path.join(ROOT, "docs", "validation")
STORE = os.path.join(ROOT, "tests", "_out", "test_results.json")
KIND_WORDS = {"exact": "exact solution", "manufactured": "manufactured solution", "published": "published benchmark",
              "measured": "measurement", "independent": "independent code on its own mesh",
              "same_mesh": "solvers on the same mesh", "runs": "runs only"}
SAFETY = {"high": 0, "medium": 1, "low": 2}


def _read(path):
    with open(path, encoding="utf-8", errors="replace") as fh:
        return fh.read()


def cases():
    """{test file: [its case names in run_all.py]}"""
    import run_all
    out = collections.defaultdict(list)
    for name, script, *_ in run_all.CASES:
        out[script.replace("\\", "/")].append(name)
    return dict(out)


def recorded(tests, path=STORE):
    """{test file: {ok, when}} from the recorded results: ok only if every case of the file passed when it last ran.
    A case that was skipped (no graphics card, ...) has shown nothing: its last real pass counts, if there is one."""
    import run_all
    store, suite, out = run_all.load_results(path), cases(), {}
    for t in tests:
        got = [store.get(n) for n in suite.get(t, [])]
        if not got or any(g is None for g in got):
            continue
        real = [run_all.last_pass(g) if g["ok"] else None for g in got]
        when = min((r or g)["when"] for r, g in zip(real, got))
        out[t] = {"ok": all(r is not None for r in real), "when": when.split(" ")[0]}
    return out


# not in the New Study list as types of their own: what every study shares, tools, and the coupled study
MORE_NAMES = {va.COMMON: "Common to every study: CAD files, mesh, checks, results, reports",
              "parametric": "Studies without a mesh: table, graphs, files and reports they share",
              "thermal_stress": "Thermal stress (coupled: heat or current, then stress)"}
ELSEWHERE = {"composite": "static"}                    # the program runs it as this type: its rows are on that page


def names():
    """{study key: the program's own name for it} - read from the source, so no window library is needed."""
    out = {}
    for n in ast.parse(_read(os.path.join(ROOT, "solverstudio", "gui", "main.py"))).body:
        if isinstance(n, ast.Assign) and getattr(n.targets[0], "id", "") == "CATALOG":
            out.update({x[1]: x[2] for x in ast.literal_eval(n.value)})
    return {**out, **{k: v for k, v in MORE_NAMES.items() if k not in out}}


def default(key):
    """The settings of a new study of this kind, as nested dictionaries: what the conditions of a row can read."""
    from dataclasses import asdict
    if key == "flow":
        from flowstudio.model import Study
        return asdict(Study())
    if key == "impact":
        from impactstudio.model import Study
        return asdict(Study())
    if key == "dem":
        from solverstudio.modules.dem.model import DemStudy
        return asdict(DemStudy())
    if key == "sph3d":
        from solverstudio.modules.sph3d.model import Sph3dStudy
        return asdict(Sph3dStudy())
    if key == "illumination":
        from solverstudio.modules.optics.illum_model import IllumStudy
        return asdict(IllumStudy())
    from solverstudio.gui import param_domains
    if key in param_domains.SPECS:
        return param_domains.spec(key).defaults()
    from solverstudio.modules.structural.model import StructStudy
    return asdict(StructStudy(type=key))


FACTS = {"faces": [], "element": None, "bodies": None, "materials": None}                    # validation.facts()


def example(key, make, facts=None):
    """A made-up study: the program's own new study with some settings changed ({"loads": [{"kind": "force"}], ...})."""
    def merge(a, b):
        return {**a, **{k: merge(a[k], v) if isinstance(v, dict) and isinstance(a.get(k), dict) else v for k, v in b.items()}}
    d = default("static" if key in (va.COMMON, "parametric") else key)
    odd = [k for k in make if k not in d]
    if odd:
        raise KeyError(f"a {key} study has no setting called {', '.join(odd)}")
    return va.Seen(merge(d, make), {**FACTS, **(facts or {})})


# ------------------------------------------------------------------------------------------------------- the guard

def _symbols(path, memo={}):  # noqa: B006
    if path not in memo:
        tree = ast.parse(_read(os.path.join(ROOT, path)))
        memo[path] = {n.name for n in ast.walk(tree) if isinstance(n, (ast.FunctionDef, ast.ClassDef))} | {
            t.id for n in tree.body if isinstance(n, ast.Assign) for t in n.targets if isinstance(t, ast.Name)}
    return memo[path]


def _flat(text):
    return re.sub(r"\s+", " ", text)


def row_problems(r, m, suite, study_names):
    miss = [k for k in va.ROW_KEYS if k not in r]
    if miss:
        return [f"misses {', '.join(miss)}"]
    bad = []
    if not r["id"].startswith(r["study"] + "."):
        bad.append(f"its id does not start with {r['study']}.")
    if r["study"] not in study_names:
        bad.append(f"the program has no study called {r['study']}")
    if r["category"] not in va.CATEGORIES:
        bad.append(f"category {r['category']}")
    if r["safety"] not in SAFETY:
        bad.append(f"safety {r['safety']}")
    path, _, symbol = r["code"].partition("::")
    if not os.path.isfile(os.path.join(ROOT, path)):
        bad.append(f"{path} does not exist")
    elif symbol and symbol.split(".")[-1] not in _symbols(path):
        bad.append(f"{path} has no {symbol}")
    if m.grades[r["id"]] != "proven" and not (r["gap"].strip() or r["next_test"].strip()):
        bad.append("is not proven, but does not say what is missing")
    for c in r.get("applies", []) + r.get("limits", []):
        if "path" not in c or not {"is", "in", "min", "max", "set"} & set(c):
            bad.append(f"condition {c}")
    if any("text" not in c for c in r.get("limits", [])):
        bad.append("a limit without its text")
    for e in r["evidence"]:
        miss = [k for k in va.EVIDENCE_KEYS if k not in e]
        if miss:
            bad.append(f"evidence misses {', '.join(miss)}")
            continue
        who = f"{e['test']} {e['case']}"
        if e["kind"] not in va.KINDS:
            bad.append(f"{who}: kind {e['kind']}")
        if e["converged"] not in (True, False, "by construction"):
            bad.append(f"{who}: converged {e['converged']}")
        full = os.path.join(ROOT, e["test"])
        if not os.path.isfile(full):
            bad.append(f"{who}: the test does not exist")
            continue
        if e["test"] not in suite:
            bad.append(f"{who}: the test is not in run_all.py")
        if not e["where"].strip() or _flat(e["where"]) not in _flat(_read(full)):
            bad.append(f"{who}: the line it cites is no longer in the test: {e['where'][:70]!r}")
    return bad


def private(text):
    """Text that must not be published: a path on somebody's PC."""
    user = os.path.basename(os.path.expanduser("~"))
    hit = re.search(r"[A-Za-z]:[\\/]+Users[\\/]|/home/\w|/mnt/c/Users", text)
    return hit.group(0) if hit else (user if len(user) > 3 and re.search(rf"\b{re.escape(user)}\b", text, re.I) else "")


def problems(m, pages=True):
    """Everything that is wrong with the shipped rows, their recorded results and the pages made of them."""
    suite, study_names, bad = cases(), names(), []
    twice = [i for i, n in collections.Counter(r.get("id") for r in m.rows).items() if n > 1]
    bad += [f"{i}: this id is used twice" for i in twice]
    for r in m.rows:
        bad += [f"{r.get('id', '?')}: {b}" for b in row_problems(r, m, suite, study_names)]
    for p in glob.glob(os.path.join(va.DATA, "*.json")):
        hit = private(_read(p))
        if hit:
            bad.append(f"{os.path.basename(p)}: private text {hit!r}")
    if bad:                                              # pages from damaged rows would only repeat it
        return bad
    if os.path.isfile(STORE):                            # a failure on this PC must reach the shipped results
        now = recorded(tests_of(m))
        bad += [f"{t} failed when it last ran, but its shipped result says it passed" for t, s in now.items()
                if not s["ok"] and va.passed(m.status, t)]
    if pages:
        want = build(m)
        have = {os.path.basename(p): _read(p) for p in glob.glob(os.path.join(PAGES, "*.md"))}
        bad += [f"docs/validation/{f} is out of date: run tests/validation_pages.py" for f in want if have.get(f) != want[f]]
        bad += [f"docs/validation/{f} belongs to no study" for f in have if f not in want]
    return bad


def tests_of(m):
    return sorted({e["test"] for r in m.rows for e in r["evidence"]})


# ------------------------------------------------------------------------------------------------------- the pages

def md(text):
    """Text inside a table cell: no line breaks, no bars; a web address becomes a link."""
    text = html.escape(_flat(str(text)).strip(), quote=False).replace("|", "\\|")
    return re.sub(r"(?<![(<\"])\bhttps?://[^\s|)>\]]+[^\s|)>\].,;:]", lambda u: f"<{u.group(0)}>", text)


def count(rows, m):
    c = collections.Counter(m.grades[r["id"]] for r in rows)
    return [c[g] for g in reversed(va.GRADES)]


def order(m):
    """Weakest and most safety-relevant first: what is missing must not hide at the end."""
    return lambda r: (SAFETY[r["safety"]], va.GRADES.index(m.grades[r["id"]]), r["category"], r["capability"])


def build(m):
    """{file name: text} of the overview and one page per study type."""
    study_names = names()
    out = {"README.md": overview(m, study_names)}
    for key in sorted({r["study"] for r in m.rows}):
        out[key + ".md"] = page(m, key, study_names[key])
    return out


HOW = f"""Each row is one thing a user can choose or read: a result, load, fixture, element, material model or contact. Its grade is
worked out from its evidence by [solverstudio/core/validation.py](../../solverstudio/core/validation.py); nobody types it.

- **{va.LABEL['proven']}:** at least two different solvers each met an exact, manufactured, published or measured reference for
  this very thing. The reference names its source, the pass limit was fixed before the run, the answer was shown not to depend on
  the mesh or the step, and the test passed when it last ran.
- **{va.LABEL['partly']}:** such a reference, or an independent code on its own mesh, agrees, but one of those points is missing.
- **{va.LABEL['unproven']}:** only solvers that agree on the same mesh and loads, or no evidence at all.

Solvers that agree on the same mesh can still share one mistake, such as a wrong load or unit, so that never lifts a grade.

This is not a certification, and SolverStudio has none. Before a part is built on a result, check it by hand or by test."""


def overview(m, study_names):
    done = {r["study"] for r in m.rows}
    tot = count(m.rows, m)
    high = [r for r in m.rows if r["safety"] == "high"]
    hc = count(high, m)
    lines = ["# What is proven, and what is not", "",
             f"{sum(tot)} things a user can choose or read in {len(done)} kinds of study: **{tot[0]} proven, {tot[1]} partly proven, "
             f"{tot[2]} not proven yet**. Of the {len(high)} that matter for safety, {hc[0]} are proven, {hc[1]} partly and "
             f"{hc[2]} not yet.", "", HOW, "", "| Study | Proven | Partly | Not yet | Safety-relevant, not proven |",
             "|---|---|---|---|---|"]
    for key, name in study_names.items():
        rows = m.of(key)
        if not rows:
            continue
        c = count(rows, m)
        open_ = sum(m.grades[r["id"]] != "proven" for r in rows if r["safety"] == "high")
        lines.append(f"| [{md(name)}]({key}.md) | {c[0]} | {c[1]} | {c[2]} | {open_} |")
    lines += [f"| {md(study_names[k])} | see [{md(study_names[at])}]({at}.md) | | | |" for k, at in ELSEWHERE.items()
              if k in study_names and at in done and k not in done]
    rest = [n for k, n in study_names.items() if k not in done and k not in MORE_NAMES and k not in ELSEWHERE]
    if rest:
        lines += ["", "Not graded yet: " + "; ".join(md(n) for n in rest) + "."]
    failed = [t for t in tests_of(m) if va.passed(m.status, t) is not True]
    lines += ["", "## Tests without a pass on record", ""]
    lines += [f"- [{t}](../../{t}): " + ("failed when it last ran" if va.passed(m.status, t) is False else "no recorded result")
              for t in failed] or ["None."]
    lines += ["", "To repeat a benchmark: `python tests/run_all.py <part of its name>`. "
                  "Written by `tests/validation_pages.py`; do not edit these pages by hand.", ""]
    return "\n".join(lines)


def page(m, key, name):
    rows = sorted(m.of(key), key=order(m))
    c = count(rows, m)
    lines = [f"# {name}", "",
             f"**{c[0]} proven, {c[1]} partly proven, {c[2]} not proven yet.** What these words mean: "
             "[overview](README.md). This is not a certification.", ""]
    open_ = [r for r in rows if r["safety"] == "high" and m.grades[r["id"]] != "proven"]
    if open_:
        lines += ["## Matters for safety and is not proven", ""]
        lines += [f"- **{md(r['capability'])}** ({va.LABEL[m.grades[r['id']]].lower()}): {md(why(r, m))}" for r in open_] + [""]
    lines += ["## Everything this study offers", "", "| What | Grade | Safety | Solvers | Range the evidence covers |",
              "|---|---|---|---|---|"]
    lines += [f"| {md(r['capability'])} | {va.LABEL[m.grades[r['id']]]} | {r['safety']} | {md(', '.join(r['solvers']))} | "
              f"{md(r['range']) or '-'} |" for r in rows]
    lines += ["", "## Evidence", ""]
    for r in rows:
        lines += [f"### {md(r['capability'])}", "", f"{va.LABEL[m.grades[r['id']]]}. " + md(why(r, m)), ""]
        if r["not_covered"].strip():
            lines += [f"Accepted by the program, but not covered: {md(r['not_covered'])}", ""]
        if r["evidence"]:
            lines += ["| Compared with | Quantity | Solvers | Limit | Last result | Mesh or step shown | Test |",
                      "|---|---|---|---|---|---|---|"]
        for e in r["evidence"]:
            s = m.status.get(e["test"])
            state = "no result" if s is None else ("passed " if s["ok"] else "**failed** ") + s["when"]
            conv = {True: "yes", False: "no"}.get(e["converged"], "exact in the element")
            src = f": {md(e['source'])}" if e["source"].strip() else ("" if e["kind"] in ("same_mesh", "runs") else ": no source")
            lines.append(f"| {KIND_WORDS[e['kind']]}, {md(e['reference'])}{src} | {md(e['quantity'])} | {md(', '.join(e['solvers']))} | "
                         f"{md(e['limit']) or 'none'}{' (' + md(e['limit_reason']) + ')' if e['limit_reason'].strip() else ''} | "
                         f"{md(e['last']) or '-'} | {conv} | [{os.path.basename(e['test'])}](../../{e['test']}) {md(e['case'])}, {state} |")
        lines += [""] if r["evidence"] else []
    return "\n".join(lines).rstrip() + "\n"


def why(r, m):
    """What is missing, in the words of the rules, then in those of the row."""
    miss = va.missing(r, m.status)
    text = "" if not miss else "Missing: " + "; ".join(miss) + "."
    if miss and r["gap"].strip():
        text += " " + r["gap"].strip()
    if miss and r["next_test"].strip():
        text += " Next test: " + r["next_test"].strip()
    return text or "Nothing is missing within the range given."


def main():
    check = "--check" in sys.argv
    m = va.load()
    if not check:
        store = recorded(tests_of(m))
        with open(os.path.join(va.DATA, "status.json"), "w", encoding="utf-8", newline="\n") as fh:
            json.dump(store, fh, indent=1, sort_keys=True)
            fh.write("\n")
        va.load.cache_clear()
        m = va.load()
        os.makedirs(PAGES, exist_ok=True)
        pages = build(m)
        for p in glob.glob(os.path.join(PAGES, "*.md")):
            if os.path.basename(p) not in pages:
                os.remove(p)
        for name, text in pages.items():
            with open(os.path.join(PAGES, name), "w", encoding="utf-8", newline="\n") as fh:
                fh.write(text)
    bad = problems(m)
    print("\n".join(bad) or f"{len(m.rows)} rows, no problems")
    print(collections.Counter(va.LABEL[g] for g in m.grades.values()))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
