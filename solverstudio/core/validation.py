"""How far each kind of result can be trusted: the validation matrix, its grades, and what a given study uses of it.

One row is one thing a user can choose or read in a study type: a load, a fixture, an element, a material model, a
result. Its grade is worked out from its evidence by grade(); nobody types it:

  proven    two different solvers each met an exact, manufactured, published or measured reference for this very thing;
            the reference names its source, the answer was shown not to depend on the mesh or the step, and the test
            passed when it last ran
  partly    such a reference, or an independent code on its own mesh, agrees - but one of those points is missing
  unproven  only solvers that agree on the same mesh and loads, or nothing at all

Agreement on the same mesh is what VERIFIED means for a single run. It finds a mistake of one solver, not a mistake they
share (a wrong load integral, a wrong unit), so it never lifts a grade.

The rows are in solverstudio/validation/<study>.json, the last result of every test they cite in status.json beside them.
Both are written by tests/validation_pages.py and guarded by tests/check_validation.py."""
from __future__ import annotations

import functools
import glob
import json
import os

DATA = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "validation")
REFERENCE = ("exact", "manufactured", "published", "measured")
KINDS = REFERENCE + ("independent", "same_mesh", "runs")
GRADES = ("unproven", "partly", "proven")                          # from worst to best
LABEL = {"proven": "Proven", "partly": "Partly proven", "unproven": "Not proven yet"}
CATEGORIES = ("quantity", "element", "material", "load", "fixture", "contact", "option", "coupling")
COMMON = "all"                                                     # rows that belong to every kind of study (CAD, mesh, report)
ROW_KEYS = ("id", "study", "category", "capability", "code", "solvers", "safety", "evidence", "range", "not_covered", "gap",
            "next_test")
EVIDENCE_KEYS = ("test", "where", "case", "kind", "reference", "source", "quantity", "solvers", "limit", "limit_reason",
                 "last", "converged")


def missing(row, status):
    """What keeps a row from being proven, in plain words ([] = it is proven)."""
    ev = row["evidence"]
    ref = [e for e in ev if e["kind"] in REFERENCE]
    if not ref:
        return ["no exact, published or measured reference"]
    why = []
    good = [e for e in ref if passed(status, e["test"])]
    if not good:
        failed = sorted({e["test"] for e in ref if passed(status, e["test"]) is False})
        return ["its test failed when it last ran: " + ", ".join(failed) if failed else "its test has no recorded result"]
    checks = (("the reference has no source", lambda e: e["source"].strip()),
              ("the test states no pass limit", lambda e: e["limit"].strip()),
              ("not shown to be independent of the mesh or step", lambda e: e["converged"] in (True, "by construction")))
    left = good
    for text, ok in checks:
        keep = [e for e in left if ok(e)]
        if not keep:
            why.append(text)
        else:
            left = keep
    if len({s for e in left for s in e["solvers"]}) < 2:
        why.append("only one solver was compared with the reference")
    return why


def passed(status, test):
    """True / False: the last result of a test file; None: none recorded."""
    s = status.get(test)
    return None if s is None else bool(s["ok"])


def grade(row, status):
    if not missing(row, status):
        return "proven"
    alive = [e for e in row["evidence"] if e["kind"] in REFERENCE + ("independent",) and passed(status, e["test"])]
    return "partly" if alive else "unproven"


class Matrix:
    def __init__(self, rows, status):
        self.rows, self.status = rows, status
        self.grades = {r["id"]: grade(r, status) for r in rows}

    def of(self, study_key):
        return [r for r in self.rows if r["study"] == study_key]

    def used(self, study_key, study):
        """The rows a given study relies on, those every kind of study shares included. A row says itself when it applies
        ("applies": conditions that must all hold; an empty list: always). A row without that entry is not tied to the
        program yet and is left out."""
        return [r for r in self.of(study_key) + (self.of(COMMON) if self.of(study_key) else [])
                if "applies" in r and all(holds(c, study) for c in r["applies"])]

    def outside(self, row, study):
        """The proven range a study leaves: the texts of the row's "limits" that do not hold."""
        return [c["text"] for c in row.get("limits", []) if known(c, study) and not holds(c, study, every=True)]


class Seen:
    """A study together with facts(): the conditions of a row read both by name. facts["effective"] stands in for settings
    a study does not hold itself, because their panel was never opened."""

    def __init__(self, study, found):
        self.__dict__.update(found.get("effective") or {})
        self._study, self.facts = study, found

    def __getattr__(self, name):
        st = self.__dict__["_study"]
        if isinstance(st, dict):
            if name in st:
                return st[name]
            raise AttributeError(name)
        return getattr(st, name)


FLAT = 1e-3                          # the normals of a flat face differ by rounding only; a circle in 60 sides: by 0.1


def facts(study, mesh=None, key="", results=None):
    """What a study's settings do not say, but its mesh does:

      faces     "force on flat", "force on curved", "fixed on flat", ...: each load and fixture with the shape of its faces
      element   "tet4", "tet10", "hex27 in blocks" or "hex27 from split tetrahedra"
      bodies    how many parts were meshed; materials: how many different ones they use

    and what the module of its kind of study knows (core/facts). "unread" names what failed: then nothing is called proven."""
    out = _from_mesh(study, mesh)
    from . import facts as known
    for m in known.of(key) if key else []:
        try:
            for name, v in (m.facts(key, study, mesh, results) or {}).items():
                if name == "faces":
                    out["faces"] += [w for w in v if w not in out["faces"]]
                elif name == "effective":
                    out.setdefault("effective", {}).update(v)
                else:
                    out[name] = v
        except Exception as e:  # noqa: BLE001 - the results must open without it; statement() says so
            out.setdefault("unread", []).append(f"{m.__name__.split('.')[-1]}: {type(e).__name__}: {e}")
    return out


def _from_mesh(study, mesh):
    out = {"faces": [], "element": None, "bodies": None, "materials": None}
    if mesh is None or not hasattr(mesh, "tri_face"):
        return out
    import numpy as np
    shape = {}

    def bend(face):
        """"flat" or "curved"; None for a face this mesh does not show."""
        if face not in shape:
            t = mesh.tris[mesh.tri_face == face][:, :3]
            p = mesh.nodes
            n = np.cross(p[t[:, 1]] - p[t[:, 0]], p[t[:, 2]] - p[t[:, 0]])
            size = np.linalg.norm(n, axis=1)
            n = n[size > 1e-9 * size.max()] if len(size) else n
            shape[face] = None
            if len(n):                      # (a sheet is drawn from both sides under one number: "opposite" is not "curved")
                n = n / np.linalg.norm(n, axis=1)[:, None]
                off = np.minimum(np.linalg.norm(n - n[0], axis=1), np.linalg.norm(n + n[0], axis=1))
                shape[face] = "curved" if off.max() > FLAT else "flat"
        return shape[face]
    for x in list(getattr(study, "loads", None) or []) + list(getattr(study, "fixtures", None) or []):
        for f in getattr(x, "faces", None) or []:
            word = bend(int(f)) and f"{x.kind} on {bend(int(f))}"
            if word and word not in out["faces"]:
                out["faces"].append(word)
    if getattr(mesh, "is_hex", False):
        out["element"] = "hex27 in blocks" if mesh.structured else "hex27 from split tetrahedra"
    elif len(mesh.tets):
        out["element"] = "tet10" if getattr(mesh, "quadratic", False) else "tet4"
    out["bodies"] = len(mesh.bodies)
    own = getattr(study, "body_materials", None) or {}
    base = getattr(study, "material", None)
    seen = [own.get(str(b), own.get(b, base)) for b in mesh.bodies]
    out["materials"] = len({json.dumps(s, sort_keys=True, default=str) for s in seen})
    return out


def values(obj, path):
    """Every value a path leads to: names separated by dots, read as attributes or dictionary keys. A list on the way is
    followed item by item; a whole number takes the item at that place ("axis.2"), "#" how many items there are
    ("loads.#"), "*" every value of a dictionary or list ("ortho.layup.*.1": the second number of each ply)."""
    here = [obj]
    for name in path.split("."):
        step = []
        for o in here:
            inside = isinstance(o, (list, tuple))
            if name == "#":
                step += [len(o)] if inside or isinstance(o, dict) else []
            elif name == "*":
                step += list(o.values()) if isinstance(o, dict) else list(o) if inside else []
            elif inside and name.lstrip("-").isdigit():
                step += [o[int(name)]] if -len(o) <= int(name) < len(o) else []
            else:
                for x in o if inside else [o]:
                    step.append(x.get(name) if isinstance(x, dict) else getattr(x, name, None))
        here = [v for v in step if v is not None]
    return [x for v in here for x in (v if isinstance(v, (list, tuple)) else [v])]


def known(cond, study):
    """Does the study say anything about what this condition asks?"""
    if "any" in cond:
        return any(known(c, study) for c in cond["any"])
    return bool(values(study, cond["path"]))


def holds(cond, study, every=False):
    """One condition of a row: {"path": ..., "is": x | "not": x | "in": [...] | "min": a, "max": b | "set": true / false},
    or {"any": [conditions]}: one of them is enough. With several values (loads, bodies) one that fits is enough;
    every=True asks it of all of them."""
    if "any" in cond:
        return any(holds(c, study, every) for c in cond["any"])
    got = values(study, cond["path"])
    if "set" in cond:
        return any(bool(v) for v in got) == cond["set"]

    def fits(v):
        if "is" in cond:
            return v == cond["is"]
        if "not" in cond:
            return v != cond["not"]
        if "in" in cond:
            return v in cond["in"]
        try:
            v = float(v)
        except (TypeError, ValueError):
            return False
        return cond.get("min", float("-inf")) <= v <= cond.get("max", float("inf"))
    return bool(got) and (all if every else any)(fits(v) for v in got)


@functools.lru_cache(maxsize=4)
def load(folder=DATA):
    rows = []
    for p in sorted(glob.glob(os.path.join(folder, "*.json"))):
        if os.path.basename(p) != "status.json":
            with open(p, encoding="utf-8") as fh:
                rows += json.load(fh)
    try:
        with open(os.path.join(folder, "status.json"), encoding="utf-8") as fh:
            status = json.load(fh)
    except (OSError, ValueError):                 # without recorded results nothing counts as proven
        status = {}
    return Matrix(rows, status)


def statement(matrix, study_key, study, mesh=None, results=None):
    """What the program and its report say about a study: (grade, one sentence, rows used, texts of ranges left).

    The grade is that of the weakest row that matters for safety: a proven load does not help when the stress itself is
    not proven. None when this kind of study has no rows yet."""
    study = Seen(study, facts(study, mesh, study_key, results))
    used = matrix.used(study_key, study)
    if not used:
        return None, "This kind of study has not been graded yet.", [], []
    judged = [r for r in used if r["safety"] == "high"] or used
    worst = min((matrix.grades[r["id"]] for r in judged), key=GRADES.index)
    left = [f"{r['capability']}: {t}" for r in used for t in matrix.outside(r, study)]
    weak = [r for r in judged if matrix.grades[r["id"]] == worst]
    names = ", ".join(r["capability"] for r in weak[:3]) + (f" and {len(weak) - 3} more" if len(weak) > 3 else "")
    text = {"proven": "Everything this study relies on has passed benchmarks with at least two solvers.",
            "partly": f"Benchmarks cover this study only in part. Weakest: {names}.",
            "unproven": f"This study uses something no benchmark has proven yet: {names}."}[worst]
    if left:
        text += " It also leaves the range the benchmarks cover."
    if study.facts.get("unread"):                          # what was not read may be the very thing that is not proven
        worst = "unproven"
        text = f"Part of this study could not be compared with the evidence ({'; '.join(study.facts['unread'])}). " + text
    return worst, text, used, left
