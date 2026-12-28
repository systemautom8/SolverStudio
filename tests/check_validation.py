"""The validation matrix (solverstudio/core/validation.py): its grades cannot be talked up, and what the program says about
a study follows from them.
  V1  every single point that keeps a row from "proven" does keep it (source, limit, refinement, second solver, a failed
      or never recorded test, solvers that only agree on the same mesh)
  V2  a row finds its place in a study: paths through lists, dictionaries and missing entries, and each kind of condition
  V3  the sentence for a study: the weakest safety-relevant row decides, a range that is left is named, no rows = no claim
  V4  the guard of the shipped rows (tests/validation_pages.py) catches what must not be published: a missing or
      unregistered test, a cited line that is no longer in the test, an unknown study or solver file, a row that is not
      proven and does not say why, a path on somebody's PC; a failed or skipped test never counts as passed
  V5  the shipped rows, their recorded results and the pages made of them are without such problems
  V6  what the mesh says about a study (flat or curved faces, element, bodies, materials) is read right on a made-up mesh
  V7  the shipped rows find their studies: every condition reads a setting the program has, and made-up studies
      (tests/validation_examples.json) use exactly the rows they should; every row with conditions is used by one of them"""
import copy
import os
import sys
from types import SimpleNamespace as NS

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.core import validation as va  # noqa: E402

ok = True


def check(name, good, text):
    global ok
    ok &= bool(good)
    print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)


def evidence(**kw):
    e = dict(test="tests/a.py", where="tests/a.py:1", case="A1", kind="exact", reference="beam", source="Book, eq. 1",
             quantity="deflection", solvers=["One", "Two"], limit="1 %", limit_reason="mesh", last="0.2 %", converged=True)
    e.update(kw)
    return e


def row(*ev, **kw):
    r = dict(id="r", study="static", category="load", capability="Force", code="x.py:1", solvers=["One", "Two"],
             safety="high", evidence=list(ev), range="", not_covered="", gap="", next_test="")
    r.update(kw)
    return r


PASSED = {"tests/a.py": {"ok": True}, "tests/b.py": {"ok": True}, "tests/bad.py": {"ok": False}}


def grades():
    cases = [
        ("complete evidence", row(evidence()), "proven", None),
        ("exact in the element's space", row(evidence(converged="by construction")), "proven", None),
        ("two cases, one solver each", row(evidence(solvers=["One"]), evidence(solvers=["Two"], case="A2")), "proven", None),
        ("no source", row(evidence(source=" ")), "partly", "source"),
        ("no limit", row(evidence(limit="")), "partly", "limit"),
        ("no refinement", row(evidence(converged=False)), "partly", "mesh"),
        ("one solver", row(evidence(solvers=["One"])), "partly", "only one solver"),
        ("the same solver twice", row(evidence(solvers=["One"]), evidence(solvers=["One"], case="A2")), "partly", "only one"),
        # the second solver has a reference without a source: it does not count as the second one
        ("second solver without a source", row(evidence(solvers=["One"]), evidence(solvers=["Two"], source="")), "partly",
         "only one solver"),
        ("failed test", row(evidence(test="tests/bad.py")), "unproven", "failed"),
        ("never recorded", row(evidence(test="tests/new.py")), "unproven", "no recorded result"),
        ("failed test beside a good one", row(evidence(test="tests/bad.py"), evidence()), "proven", None),
        ("same mesh only", row(evidence(kind="same_mesh")), "unproven", "no exact"),
        ("it runs", row(evidence(kind="runs")), "unproven", "no exact"),
        ("independent code only", row(evidence(kind="independent")), "partly", "no exact"),
        ("independent code, failed", row(evidence(kind="independent", test="tests/bad.py")), "unproven", "no exact"),
        ("nothing", row(), "unproven", "no exact"),
    ]
    wrong = []
    for name, r, want, word in cases:
        g, m = va.grade(r, PASSED), va.missing(r, PASSED)
        if g != want or (word is None) != (not m) or (word and not any(word in x for x in m)):
            wrong.append(f"{name}: {g} {m}")
    check("V1", not wrong, f"{len(cases)} made-up rows graded as the rules say" + ("" if not wrong else " EXCEPT " + "; ".join(wrong)))


def conditions():
    st = NS(material={"nu": 0.3, "name": "steel"}, loads=[NS(kind="force", faces=[3]), NS(kind="pressure", faces=[])],
            body_materials={2: {"nu": 0.49}, 3: {"nu": 0.2}}, crack=None, friction=0.0, text="abc", axis=[0.0, 0.0, 1.0],
            plies=[[0.125, 0], [0.125, 45]], empty=[], named={"2": {"nu": 0.4}})
    tests = [
        ("list", {"path": "loads.kind", "is": "pressure"}, True), ("list, absent", {"path": "loads.kind", "is": "gravity"}, False),
        ("one of", {"path": "loads.kind", "in": ["gravity", "force"]}, True),
        ("dictionary", {"path": "material.name", "is": "steel"}, True),
        ("every body", {"path": "body_materials.*.nu", "min": 0.45}, True),
        ("range", {"path": "material.nu", "min": 0.0, "max": 0.45}, True), ("above", {"path": "material.nu", "max": 0.2}, False),
        ("set", {"path": "crack", "set": True}, False), ("not set", {"path": "crack", "set": False}, True),
        ("zero is not set", {"path": "friction", "set": True}, False),
        ("no such entry", {"path": "nothing.here", "is": 1}, False), ("no such entry, not set", {"path": "nothing.here", "set": False}, True),
        ("text is no number", {"path": "text", "min": 0}, False),
        ("another value", {"path": "material.nu", "not": 0.2}, True), ("the same value", {"path": "material.nu", "not": 0.3}, False),
        ("another value, no entry", {"path": "nothing.here", "not": 1}, False),
        ("place in a list", {"path": "axis.2", "is": 1.0}, True), ("another place", {"path": "axis.0", "is": 1.0}, False),
        ("last place", {"path": "axis.-1", "is": 1.0}, True), ("past the end", {"path": "axis.3", "set": True}, False),
        ("how many", {"path": "loads.#", "min": 2}, True), ("how many faces of any load", {"path": "loads.faces.#", "is": 1}, True),
        ("how many entries", {"path": "body_materials.#", "is": 2}, True), ("none", {"path": "empty.#", "is": 0}, True),
        ("second number of each ply", {"path": "plies.*.1", "in": [45]}, True), ("first ply only", {"path": "plies.0.1", "is": 45}, False),
        ("a number as a dictionary's key", {"path": "named.2.nu", "is": 0.4}, True),
        ("either", {"any": [{"path": "loads.kind", "is": "gravity"}, {"path": "material.nu", "max": 0.4}]}, True),
        ("neither", {"any": [{"path": "loads.kind", "is": "gravity"}, {"path": "crack", "set": True}]}, False),
    ]
    wrong = [n for n, c, want in tests if va.holds(c, st) is not want]
    both = va.holds({"path": "body_materials.*.nu", "max": 0.45}, st, every=True), va.holds({"path": "body_materials.*.nu", "max": 0.5}, st, every=True)
    check("V2", not wrong and both == (False, True), f"{len(tests)} conditions read on a made-up study; all bodies within a range: {both}"
          + ("" if not wrong else " WRONG: " + ", ".join(wrong)))


def sentences():
    st = NS(material={"nu": 0.499}, loads=[NS(kind="pressure")])
    always, press, grav = [], [{"path": "loads.kind", "is": "pressure"}], [{"path": "loads.kind", "is": "gravity"}]
    nu = [{"path": "material.nu", "max": 0.45, "text": "Poisson's ratio up to 0.45"}]
    good = row(evidence(), id="stress", capability="Stress", applies=always, limits=nu)
    weak = row(evidence(kind="same_mesh"), id="press", capability="Pressure", applies=press)
    idle = row(id="grav", capability="Gravity", applies=grav)
    low = row(id="name", capability="Colour", applies=always, safety="low")
    loose = row(id="loose", capability="Not tied to the program")
    m = va.Matrix([good, weak, idle, low, loose], PASSED)
    g, text, used, left = va.statement(m, "static", st)
    a = g == "unproven" and "Pressure" in text and "Gravity" not in text and "Colour" not in text and len(used) == 3
    b = left == ["Stress: Poisson's ratio up to 0.45"] and "leaves the range" in text
    st2 = NS(material={"nu": 0.3}, loads=[])
    g2, text2, _, left2 = va.statement(m, "static", st2)
    c = g2 == "proven" and not left2 and "leaves" not in text2
    g3, text3, _, _ = va.statement(m, "buckling", st2)
    # what every kind of study shares (reading the CAD file) counts too, but is no reason to grade a study without rows
    shared = row(evidence(kind="same_mesh"), id="all.cad", study=va.COMMON, capability="CAD file", applies=always)
    m4 = va.Matrix([good, shared], PASSED)
    g4, text4, _, _ = va.statement(m4, "static", st2)
    d = g4 == "unproven" and "CAD file" in text4 and va.statement(m4, "buckling", st2)[0] is None
    check("V3", a and b and c and d and g3 is None, f"weakest row decides ({g}), range named ({left}), all proven ({g2}), a shared "
          f"row counts ({g4}), no rows ({g3}: {text3})")


def meshes():
    """A quarter pipe wall (face 7, 15 sides), its flat end (face 8) and a flat face off the axes, tilted (face 9)."""
    import numpy as np
    a = np.linspace(0.0, np.pi / 2, 16)
    ring = np.array([[np.cos(x), np.sin(x), z] for z in (0.0, 1.0) for x in a])
    wall = [t for i in range(15) for t in ((i, i + 1, i + 17), (i, i + 17, i + 16))]
    fan = [(32, i, i + 1) for i in range(15)]
    tilt = np.array([[1e4, 2.0, 3.0], [1e4 + 1, 2.3, 3.0], [1e4, 2.0, 4.7], [1e4 + 1, 2.3, 4.7]])
    p = np.vstack([ring, [[0.0, 0.0, 0.0]], tilt])
    m = NS(nodes=p, tris=np.array(wall + fan + [(33, 34, 35), (34, 36, 35)]), tri_face=np.array([7] * 30 + [8] * 15 + [9] * 2),
           is_hex=False, tets=np.zeros((4, 10), int), quadratic=True, bodies=[1, 2])
    st = NS(loads=[NS(kind="force", faces=[7]), NS(kind="pressure", faces=[8, 9]), NS(kind="gravity", faces=[])],
            fixtures=[NS(kind="fixed", faces=[9])], material={"E": 200}, body_materials={"2": {"E": 70}})
    f = va.facts(st, m)
    a_ = f == {"faces": ["force on curved", "pressure on flat", "fixed on flat"], "element": "tet10", "bodies": 2, "materials": 2}
    m.is_hex, m.structured = True, False
    b = va.facts(st, m)["element"] == "hex27 from split tetrahedra" and va.facts(st)["faces"] == []
    r = row(evidence(kind="same_mesh"), id="curved", capability="Force on a curved face",
            applies=[{"path": "facts.faces", "is": "force on curved"}, {"path": "loads.kind", "is": "force"}])
    mm = va.Matrix([r], PASSED)
    c = va.statement(mm, "static", st, m)[0] == "unproven" and va.statement(mm, "static", st)[0] is None
    d = va.holds({"path": "speed", "min": 1}, va.Seen({"speed": 3}, {})) and not va.holds({"path": "gone", "set": True}, va.Seen({}, {}))
    # a sheet is stored with both of its sides under one face number: flat 11, rolled 12; face 13 is not in the mesh
    flat, arc = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [1, 1, 0.0]]), np.linspace(0.0, 0.5, 9)
    roll = np.array([[np.cos(x), np.sin(x), z] for z in (0.0, 1.0) for x in arc])
    t1, t2 = [(0, 1, 2), (1, 3, 2)], [t for i in range(8) for t in ((4 + i, 5 + i, 14 + i), (4 + i, 14 + i, 13 + i))]
    both = t1 + [t[::-1] for t in t1] + t2 + [t[::-1] for t in t2]
    sheet = NS(nodes=np.vstack([flat, roll]), tris=np.array(both), tri_face=np.array([11] * 4 + [12] * 32), is_hex=False,
               tets=np.zeros((4, 4), int), quadratic=False, bodies=[1])
    e = va.facts(NS(loads=[NS(kind="pressure", faces=[11]), NS(kind="force", faces=[12]), NS(kind="force", faces=[13])],
                    fixtures=[], material={}), sheet)["faces"] == ["pressure on flat", "force on curved"]
    check("V6", a_ and b and c and d and e, f"{f}, both sides of a sheet {e}")


def modules():
    """What the module of a kind of study adds; a module that fails must never leave a study looking proven."""
    from solverstudio.core import facts as known
    seen = {}
    good = NS(__name__="x.good", facts=lambda key, st, mesh, res: {
        "faces": ["contact on flat"], "effective": {"fw": {"circle": 32}}, "solvers": list((res or {}).get("names", []))})

    def broken(*a):
        raise KeyError("E")
    bad, old = NS(__name__="x.bad", facts=broken), known.of
    r = row(evidence(), id="ok", capability="Stress", applies=[{"path": "fw.circle", "min": 20}, {"path": "facts.solvers", "is": "One"}],
            limits=[{"path": "facts.solvers.#", "min": 2, "text": "two solvers"}])
    m = va.Matrix([r], PASSED)
    try:
        known.of = lambda key: [good]
        a = va.statement(m, "static", NS(fw={}), None, {"names": ["One"]})
        b = va.statement(m, "static", NS(fw={}), None, {"names": ["Two"]})
        seen = va.facts(NS(fw={}), None, "static", {"names": ["One"]})
        known.of = lambda key: [good, bad]
        c = va.statement(m, "static", NS(fw={}), None, {"names": ["One"]})
    finally:
        known.of = old
    ok = a[0] == "proven" and a[3] == ["Stress: two solvers"] and b[0] is None and seen["faces"] == ["contact on flat"]
    ok &= c[0] == "unproven" and "bad: KeyError" in c[1]
    real = {k: [x.__name__.split(".")[-1] for x in known.of(k)] for k in ("static", "flow", "nothing")}
    check("V8", ok, f"defaults, results and words of a module reach the conditions; a module that fails: {c[0]}; modules now: {real}")


def guard():
    import run_all
    import validation_pages as vp
    test = "tests/check_validation.py"
    good = dict(test=test, where="PASSED = {", case="V1")
    study = {"static": "Static"}
    suite = {test: ["this test"]}

    def found(r, word):
        m = va.Matrix([r], {test: {"ok": True, "when": "2026-12-24"}})
        got = vp.row_problems(r, m, suite, study)
        return (not got) if word is None else any(word in g for g in got)
    base = dict(id="static.force", code="solverstudio/core/validation.py::grade")
    cases = [
        ("a sound row", row(evidence(**good), **base), None),
        ("a missing field", {k: v for k, v in row(evidence(**good), **base).items() if k != "gap"}, "misses gap"),
        ("a wrong id", row(evidence(**good), **dict(base, id="flow.force")), "does not start with"),
        ("an unknown study", row(evidence(**good), **dict(base, id="magic.force", study="magic")), "no study called"),
        ("a file that is gone", row(evidence(**good), **dict(base, code="solverstudio/core/gone.py")), "does not exist"),
        ("a function that is gone", row(evidence(**good), **dict(base, code="solverstudio/core/validation.py::gone")), "has no gone"),
        ("a test that is gone", row(evidence(**dict(good, test="tests/gone.py")), gap="x", **base), "the test does not exist"),
        ("a test outside the suite", row(evidence(**dict(good, test="tests/run_all.py", where="CASES = [")), gap="x", **base),
         "not in run_all.py"),
        ("a line that was changed", row(evidence(**dict(good, where="limit = 0.01  # changed" + " since")), **base), "no longer in the test"),
        ("no reason given", row(evidence(**dict(good, kind="same_mesh")), **base), "does not say what is missing"),
        ("a condition nobody can read", row(evidence(**good), applies=[{"path": "a.b"}], **base), "condition"),
        ("a limit without words", row(evidence(**good), limits=[{"path": "a.b", "max": 1}], **base), "without its text"),
    ]
    wrong = [n for n, r, word in cases if not found(r, word)]
    seen = [bool(vp.private(t)) for t in ("C:" + chr(92) + "Users" + chr(92) + "someone", "/home/someone/x", "tests/bench_a.py")]
    # results: every case of a file must have passed; a skipped case counts only with an earlier real pass
    names = list(vp.cases()["tests/bench_elmer.py"])[:1]
    import json
    import tempfile
    ran = {}
    with tempfile.TemporaryDirectory() as d:
        store = os.path.join(d, "r.json")
        for label, e in (("passed", {"ok": True, "verdict": "PASS"}), ("failed", {"ok": False, "verdict": "FAIL (exit 1)"}),
                         ("skipped", {"ok": True, "verdict": "SKIPPED: no graphics card"}),
                         ("skipped after a pass", {"ok": True, "verdict": "SKIPPED: no graphics card",
                                                   "passed": {"when": "2026-12-01 10:00", "dt": 1, "commit": ""}})):
            with open(store, "w", encoding="utf-8") as fh:
                json.dump({n: dict(e, i=1, dt=1.0, detail=[], when="2026-12-24 10:00") for n in names}, fh)
            ran[label] = vp.recorded(["tests/bench_elmer.py"], store).get("tests/bench_elmer.py")
        ran["never run"] = vp.recorded(["tests/bench_gmsh.py"], store).get("tests/bench_gmsh.py")
    want = {"passed": (True, "2026-12-24"), "failed": (False, "2026-12-24"), "skipped": (False, "2026-12-24"),
            "skipped after a pass": (True, "2026-12-01"), "never run": None}
    odd = [k for k, w in want.items() if (None if ran[k] is None else (ran[k]["ok"], ran[k]["when"])) != w]
    check("V4", not wrong and seen == [True, True, False] and not odd and len(run_all.CASES) > 100,
          f"{len(cases)} made-up rows, {len(want)} made-up results, 3 texts judged"
          + ("" if not wrong and not odd else " WRONG: " + ", ".join(wrong + odd)) + ("" if seen == [True, True, False] else f" {seen}"))


def shipped():
    m = va.load()
    if not m.rows:
        check("V5", False, "no rows are shipped (solverstudio/validation/*.json)")
        return
    import validation_pages as vp
    bad = vp.problems(m)
    check("V5", not bad, f"{len(m.rows)} rows of {len({r['study'] for r in m.rows})} study types, "
          + (", ".join(f"{sum(g == k for g in m.grades.values())} {va.LABEL[k].lower()}" for k in reversed(va.GRADES)))
          + ("" if not bad else f"; {len(bad)} problems: " + " | ".join(bad[:12])))


def tied(rows, examples):
    """What is wrong with the conditions of rows, tried on made-up studies: [text]."""
    import validation_pages as vp
    bad, used = [], set()
    m, ids = va.Matrix(rows, {}), {r["id"] for r in rows}
    known = {}
    for r in rows:
        key = "static" if r["study"] == va.COMMON else r["study"]
        for c in r.get("applies", []) + r.get("limits", []):
            first = c["path"].split(".")[0]
            if first == "facts":
                fine = c["path"].split(".")[1] in vp.FACTS
            else:
                known.setdefault(key, set(vp.default(key)))
                fine = first in known[key]
            if not fine:
                bad.append(f"{r['id']}: a {key} study has no {c['path']}")
    for e in examples:
        name = f"example {e['key']} {e.get('name', '')}".strip()
        try:
            st = vp.example(e["key"], e.get("make", {}), e.get("facts"))
        except KeyError as x:
            bad.append(f"{name}: {x}")
            continue
        got = {r["id"] for r in m.used(e["key"], st)}
        left = {r["id"] for r in m.used(e["key"], st) if m.outside(r, st)}
        used |= got
        bad += [f"{name}: {i} is no row" for k in ("uses", "not", "outside", "inside") for i in e.get(k, []) if i not in ids]
        bad += [f"{name}: does not use {i}" for i in e.get("uses", []) if i in ids and i not in got]
        bad += [f"{name}: uses {i}" for i in e.get("not", []) if i in got]
        bad += [f"{name}: is not told that it leaves the range of {i}" for i in e.get("outside", []) if i in ids and i not in left]
        bad += [f"{name}: is told that it leaves the range of {i}" for i in e.get("inside", []) if i in left]
    bad += [f"{r['id']}: no example uses it" for r in rows if "applies" in r and r["id"] not in used]
    return bad


def shipped_conditions():
    import json
    path = os.path.join(ROOT, "tests", "validation_examples.json")
    rows = va.load().rows
    if not rows or not os.path.isfile(path):
        check("V7", False, "no rows or no examples (tests/validation_examples.json)")
        return
    with open(path, encoding="utf-8") as fh:
        examples = json.load(fh)
    bad = tied(rows, examples)
    n = sum("applies" in r for r in rows)
    check("V7", not bad, f"{n} rows tied to the program, {len(examples)} made-up studies"
          + ("" if not bad else f"; {len(bad)} problems: " + " | ".join(bad[:12])))


if __name__ == "__main__":
    sys.path.insert(0, os.path.join(ROOT, "tests"))
    before = copy.deepcopy(PASSED)
    grades()
    conditions()
    sentences()
    meshes()
    guard()
    if "--core" not in sys.argv:
        shipped()
        shipped_conditions()
    assert PASSED == before
    print("ALL PASS" if ok else "SOME FAILED")
    sys.exit(0 if ok else 1)
