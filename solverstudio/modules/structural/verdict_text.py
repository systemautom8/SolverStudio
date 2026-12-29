"""The words around the verdict of a structural study, in one place for the results panel, the report, the CSV file, the
tree and Run All: what the banner says, what was compared and what was not, what the solvers share, which solver stands
alone and where, and why each limit is what it is.

Until 2026-12-25 every place had words of its own: the tree wrote "single solver", Run All "not cross-checked", the CSV
file nothing, and the banner "independent solvers" without saying that they share the mesh, the loads and the material."""
from __future__ import annotations

import math

from .compare import (CARRIED, FOS, FOS_DYN, ROW_TOL, SHAPES, SHARED_STRESS, STRESS, VM, VM_DYN, VOLT)

WORD = {"verified": "VERIFIED", "disagree": "UNVERIFIED", "single": "NOT CROSS-CHECKED", "partial": "PARTLY CROSS-CHECKED",
        "unconverged": "NOT CONVERGED", "flow": "FLOW PRESSURE NOT VERIFIED"}
TREE = {"verified": "VERIFIED", "disagree": "UNVERIFIED (read why)", "single": "NOT CROSS-CHECKED (one solver)",
        "partial": "PARTLY CROSS-CHECKED", "unconverged": "NOT CONVERGED (no solution)",
        "flow": "flow pressure not verified"}
GREEN, AMBER, RED = "#1e7d32", "#b26a00", "#c62828"
COLOUR = {"verified": GREEN, "disagree": RED, "unconverged": RED}

# Why each study's limit is what it is (written 2026-12-25; where a number was measured, the test is named). A limit has to
# let pass what two sound solvers may differ by, and must be well below what a wrong load, support or material changes.
TOL_WHY = {
    "static": "Solvers on one mesh solve the same equations and usually agree to 0.01 %. What may differ is how a load is "
              "spread over a curved face: 0.9 % on a ring with 17 elements around its bore "
              "(tests/check_review_1224_struct.py). 2 % lets that pass; a wrong load, support or stiffness changes far more.",
    "contact": "The 2 % of a static study and 1 % for the contact: CalculiX holds the faces apart with stiff springs, Kratos "
               "with exact conditions. Measured: 0.15 % on two blocks, 0.5 % on a ball on a block (README, C1 and C2).",
    "thermal_stress": "The movement follows from the temperature, which every solver works out itself, and then the limit of a "
                      "static study holds. Temperatures are judged on the span between the coldest and the hottest one.",
    "nonlinear": "The 2 % of a static study and 1 % for the steps: every solver takes load steps of its own and stops each of "
                 "them at a small remainder. Four digits agree on a bar past yield and on a bent strip (README, N1 and N2).",
    "creep": "As in a nonlinear study: 2 % for the movement and 1 % because every solver takes time steps of its own.",
    "fatigue": "The stress is judged as in a static study (2 %). A life has no percentage: 1 % more stress can take a tenth of "
               "it, so the lives themselves are shown and the banner says when they are far apart.",
    "dynamic": "The movement as in a static study (2 %). A curve may run 1 % early or late: that is what a frequency study "
               "allows, and a slightly lower frequency is the same curve stretched.",
    "frequency": "A frequency goes with the root of stiffness over mass, so the 2 % that a static study allows are 1 % in a "
                 "frequency. Four solvers gave the same four digits on a clamped bar (README, Frequency).",
    "buckling": "The load factor weighs the part's stiffness against the stress of the load, both as in a static study: 2 %.",
    "thermal": "Judged on the span between the coldest and the hottest temperature. There is no bending in it, so 1 %: what is "
               "left is the area of a curved face with convection, 1.1 % between flat and curved elements at 12 per circle.",
    "electric": "The same equation as steady heat, so the same 1 %, judged on the span between the lowest and the highest "
                "potential. Copper bar and slab capacitor come out exactly in every solver (README, V1 to V3).",
    "piezo": "Two solvers set up the same coupled equations; uniform fields come out exactly in both (tests/bench_piezo.py, "
             "P1 to P3), so 1 % is ample and half of what a static study allows.",
    "acoustic": "As in a frequency study: 1 %. On a rectangular room the first eight frequencies are within 0.04 % of the exact "
                "ones (README, A1).",
    "acoustic_harm": "The pressure goes with the square of the frequency, so twice the 1 % of an acoustic modes study. Right at "
                     "a resonance without losses a small difference becomes a large one, and it is then shown as one.",
    "em_cavity": "scikit-fem uses a simpler element here: 1.1 % off the exact frequencies of the benchmark cavity, where "
                 "FEniCSx is 0.02 % off (README, E1). 1.5 % covers the simpler one.",
    "harmonic": "The height of a resonance carries the 2 % of a static study, the stress and the random values 1 % more: 3 %. "
                "The frequency of the peak is a natural frequency: 1 %.",
    "shock": "Movement, stress and support force are sums over each solver's own modes, so 3 % as in a harmonic study; "
             "frequencies and effective masses 1 %.",
    "vibroacoustic": "The two solvers use different plate elements that come close from either side, 0.7 % apart on the plate "
                     "with a cavity behind it (tests/bench_vibroacoustics.py): 3 % for movement and sound, 1 % for frequencies.",
    "composite_damage": "The load at which plies fail is found in steps of up to 1 % of the load; with the 2 % of a static study "
                        "that makes 3 %.",
    "manufacturing": "Temperatures and times 3 %, as other results over time. Residual stress and distortion 5 %: they carry the "
                     "differences of the melt pool with them. Air bending: punch force 10 %, because the two programs have a mesh "
                     "and a contact of their own (5 to 8 % apart, tests/bench_forming.py); angles 2 %.",
    "shell": "Three different shell elements on one mesh: 3 % for movement and stress (plates are 0.1 to 1.3 % apart, "
             "tests/bench_shells.py), 2 % for frequencies.",
    "fullwave": "Frequencies 1 % as in every modes study; |S| 0.02, for it always lies between 0 and 1; Q and radar cross-section "
                "5 % and gain 0.3 dB, because they are added up from the field at the edge of the model.",
    "mag3d": "Energy 2 %, because it carries twice the error of the field; |B| 3 % at single points and 5 % for forces, which are "
             "small differences of large pulls on the two sides of a body.",
}

_MOVE = [("max displacement", "the movement of every point"), ("max von Mises", "the largest stress of every body"),
         ("smallest factor", "the factor of safety"), ("reaction force", "the force at the supports")]
# What is compared: (beginning of a row of the table, words). Only what a run really compared is named (done()).
COMPARED = {
    "static": _MOVE + [("composite strength", "the load at the first failure"), ("K_I", "K at the crack"),
                       ("J-integral", "J at the crack")],
    "contact": _MOVE,
    "thermal_stress": [("max temperature", "the temperature of every point"), (VOLT, "the voltage of every point"),
                       ("voltage across", "the voltage of every point")] + _MOVE,
    "nonlinear": _MOVE + [("max plastic strain", "the largest plastic strain")],
    "fatigue": _MOVE[1:2] + _MOVE[:1] + _MOVE[3:] + [("minimum life", "the shortest life")],
    "creep": [("max displacement", "the movement of every point at the end"), ("max von Mises", "the largest stress at the end"),
              ("max creep strain", "the largest creep strain")],
    "shock": [("max displacement", "the movement of every point"), ("max von Mises", "the largest stress of every body"),
              ("base reaction", "the force at the supports"), ("mode 1", "the first frequency")],
    "harmonic": [("peak displacement", "the movement at the probe over the whole sweep and of every point at the peak"),
                 ("frequency of the peak", "the frequency of the peak"), ("max von Mises", "the largest stress at the peak"),
                 ("RMS", "the random vibration values")],
    "dynamic": [("peak displacement", "the movement at the probe over the whole time and of every point at its largest"),
                (VM_DYN, "the largest stress at that moment"), (FOS_DYN, "the factor of safety at that moment")],
    "frequency": [("mode ", "every frequency"), (SHAPES, "every mode shape")],
    "buckling": [("buckling factor", "every load factor"), (SHAPES, "every buckling shape")],
    "acoustic": [("mode ", "every frequency"), (SHAPES, "every pressure pattern")],
    "acoustic_harm": [("|p| at probe", "the sound pressure of every point at every frequency")],
    "em_cavity": [("mode ", "every frequency")],
    "thermal": [("max temperature", "the temperature of every point"), ("heat flow", "the heat flow"),
                ("liquid fraction", "the liquid share as a mean")],
    "electric": [("max potential", "the potential of every point"), ("current", "the current"), ("charge", "the charge"),
                 ("magnetic flux", "the magnetic flux")],
    "piezo": [("max displacement", "the movement of every point"), (VOLT, "the potential of every point"),
              ("charge on", "the charges")],
    "shell": [("max displacement", "the movement of every point"), ("max von Mises", "the largest stress"),
              ("mode ", "every frequency"), ("buckling factor", "every load factor"), (SHAPES, "every shape")],
}
# What the window shows and nobody compares. (Thermal, electric, piezoelectric, frequency, buckling and acoustic studies:
# everything that can be drawn is compared.)
_ELSEWHERE = "the stress away from the largest spots"
LEFT = {
    "static": _ELSEWHERE, "contact": _ELSEWHERE, "thermal_stress": _ELSEWHERE,
    "nonlinear": "where the plastic strain sits, and the stress away from the largest spots",
    "fatigue": "the life away from the weakest spot",
    "creep": "the movement on the way to the end, where the creep strain sits, and where the stress at the start sits",
    "shock": "the stress away from the largest spots and the values of single modes",
    "harmonic": "the phase of the movement (when in a cycle it is largest), and " + _ELSEWHERE,
    "dynamic": "the pictures at other moments",
    "em_cavity": "the field pictures",
    "vibroacoustic": "the pictures of the movement and of the sound away from the probe",
    "fullwave": "the phase of S and the field pictures",
    "composite_damage": "which ply fails where (the pictures of the damage)",
    "manufacturing": "what happens between the probes (the pictures of temperature, stress and distortion)",
    "mag3d": "the field away from the probes (the pictures)",
    "shell": _ELSEWHERE + ", and points where a solver gives no stress",
}


# ------------------------------------------------------------------ small helpers
def _look(v):
    return getattr(v, "look", None)


def _spreads(v):
    o = _look(v)
    return o.spreads if o else {k: sp for k, _x, sp in v[2] if sp is not None}


def name(row) -> str:
    """A row of the table in words."""
    for start, words in (("max displacement", "the movement"), ("peak displacement", "the movement"),
                         ("max von Mises", "the largest stress"), ("smallest factor of safety on yield", "the factor of safety"),
                         ("reaction force", "the force at the supports"), ("base reaction", "the force at the supports"),
                         (SHAPES, "the mode shapes"), ("max temperature", "the temperature"), ("min temperature", "the temperature"),
                         ("max potential", "the potential"), ("min potential", "the potential"), (VOLT, "the voltage")):
        if row.startswith(start):
            return words
    return row.rsplit(" (", 1)[0] if row.endswith(")") else row


def size(study, row, x) -> str:
    """A difference as text: in percent, or in the row's own unit where its limit is one (|S|, dB)."""
    if x is None:
        return ""
    if study.type == "fullwave":
        from ..fullwave.fullwave import tol_of
        if tol_of(row)[1]:
            return f"{x:.2g}" + (" dB" if "dB" in row else "") if math.isfinite(x) else "beyond measure"
    if not math.isfinite(x):
        return "beyond measure"
    return "more than 1000 %" if x > 10 else f"{x * 100:.2g} %" if x < 0.995 else f"{x * 100:.0f} %"


def _at(p) -> str:
    return "X {:.4g}, Y {:.4g}, Z {:.4g} mm".format(*(0.0 if abs(c) < 5e-7 else c for c in p))


def _list(words) -> str:
    words = list(words)
    return words[0] if len(words) == 1 else ", ".join(words[:-1]) + " and " + words[-1] if words else ""


def _short(solver) -> str:
    return solver.split(" ")[0]


def own_meshes(study) -> bool:
    """Studies in which every solver makes a mesh of its own."""
    return study.type == "manufacturing" and (study.mfg or {}).get("process") == "airbend"


# ------------------------------------------------------------------ what stands behind the verdict
def done(study, v=None) -> str:
    """What was compared, in words. Without a verdict: what is compared when every solver gives it."""
    items = COMPARED.get(study.type)
    if not items:
        return "the numbers in the table"
    have = None if v is None else [k for k, sp in _spreads(v).items() if sp is not None]
    words = [w for start, w in items if have is None or any(k.startswith(start) for k in have)]
    if study.type == "thermal" and getattr(study, "transient", False):
        words = [w.replace("of every point", "of every point at every saved time") for w in words]
    return _list(dict.fromkeys(words)) or "nothing"


def left(study, v, results) -> str:
    """What was not compared, in words ('' = everything the window can draw was)."""
    out, have = [], [k for k, sp in _spreads(v).items() if sp is not None] if v is not None else []

    def missing(*starts):
        return not any(k.startswith(s) for k in have for s in starts)
    several = len([r for r in results if _short(r.solver) not in map(_short, getattr(_look(v), "copies", None) or {})]) > 1
    if several and study.type in ("static", "contact", "thermal_stress", "nonlinear", "dynamic"):
        if missing("max von Mises"):
            out.append("the stress and the factor of safety")
        elif missing("smallest factor") and any((getattr(r, "check", None) or {}).get("fos") for r in results):
            out.append("the factor of safety")
    if several and study.type in ("frequency", "buckling", "acoustic") and missing(SHAPES):
        out.append("the shapes")
    if several and study.type in ("static", "fatigue", "contact", "nonlinear") and missing("reaction force"):
        out.append("the force at the supports (the loads balance each other, or no solver gave it)")
    if study.type == "thermal" and getattr(study, "phase_change", False) and getattr(study, "transient", False):
        out.append("how much is liquid at single points")
    if study.type in LEFT:
        out.append(LEFT[study.type])
    return _list(out)


def shared(study) -> str:
    """What all solvers have in common, so that their agreement does not check it."""
    if own_meshes(study):
        return ("The solvers are separate programs, each with its own mesh. They share the tool movement and the material values "
                "you entered: an error there looks the same in both.")
    also = []
    if study.type in SHARED_STRESS:
        also.append("the routine that reads the stress from the movement")
    if study.type == "fatigue":
        also.append("the S-N line")
    if study.type == "shock":
        also.append("the way the modes are added up")
    if any(l.kind == "pressure_field" for l in study.loads):
        also.append("the pressure from the Flow study" if (study.pfield_src or {}).get("kind") == "flow" else "the pressure field")
    if study.type in ("composite_damage",) or study.ortho:
        also.append("the ply data")
    return ("The solvers are separate programs, but they share " + _list(["the mesh", "the loads", "the supports",
                                                                          "the material values you entered"] + also) +
            ". An error there looks the same in all of them: check the size of one result by hand" +
            ("." if study.type == "shell" else ", and use the Mesh Convergence Check."))


def why(study) -> str:
    """The reason for this study's limits, with the ones that hold for every study of its kind."""
    text = TOL_WHY.get(study.type, "")
    if study.type in ("static", "contact", "thermal_stress", "nonlinear", "dynamic"):
        text += (f" Largest stress and factor of safety: {STRESS * 100:g} %, because a round face is a little different in every "
                 "solver. At a sharp corner the solvers must still agree on the same mesh; where they do not and the elements "
                 "that meet there differ even more, the mesh is at fault and the result says so.")
    if study.type in ("frequency", "buckling", "acoustic", "shell"):
        text += " Mode shapes: 10 % at any point, because neighbouring modes mix a little."
    return text


# ------------------------------------------------------------------ the sentences under the banner
def _alone(v, row, limit):
    """The one solver whose value of this row is away from all others while those agree with each other, or None."""
    o = _look(v)
    near = dict(o.near.get(row) or {})
    if not near:                                     # a single number: how far each value is from its closest other
        vals = next((dict(zip(v[1], x)) for k, x, _sp in v[2] if k == row), {})
        vals = {s: float(x) for s, x in vals.items() if x is not None and s not in o.copies}
        ref = max((abs(x) for x in vals.values() if math.isfinite(x)), default=0.0) or 1.0
        near = {s: min((abs(x - y) / ref for t, y in vals.items() if t != s and math.isfinite(x - y)), default=math.inf)
                for s, x in vals.items()}
    far = [s for s, d in near.items() if not d <= limit]
    return far[0] if len(near) > 2 and len(far) == 1 else None


def _row(study, v, row, results) -> str:
    """One row that is over its limit: how much, where and in which direction."""
    o = _look(v)
    g, diff, lim = o.gaps.get(row) or {}, o.spreads[row], o.limits[row]
    who = " and ".join(_short(s) for s in g.get("pair", ())) or "the solvers"
    if row == CARRIED:
        vals = next((dict(zip(v[1], x)) for k, x, _sp in v[2] if k == row), {})
        x = vals.get(g.get("pair", ("",))[0])
        if x is None or not math.isfinite(x):
            return "The forces at the supports are not numbers."
        return (f"The supports do not balance the load you entered: in its direction they carry {x:.0f} % of it ({who})" +
                (", and there is a force across it" if abs(x - 100) <= 100 * lim else "") + ".")
    what = name(row)
    if "mode" in g:
        what = f"the shape of mode {g['mode'] + 1}"
    what = what[0].upper() + what[1:]
    if g.get("why"):
        return f"{what}: {who} cannot be compared, {g['why']}."
    if not math.isfinite(diff):
        return f"{what}: one solver gave no number here."
    where = ""
    if "node" in g and results and getattr(results[0], "nodes", None) is not None and g["gap"] >= diff:
        where = f" at {_at(results[0].nodes[g['node']])}" + (f" in '{g['body']}'" if g.get("body") else "")
    along = f", along {'XYZ'[g['axis']]}" if g.get("axis") is not None and g["gap"] >= diff else ""
    return f"{what}: {who} differ by {size(study, row, diff)} (limit {size(study, row, lim)}){where}{along}."


def _stress_place(results, copies):
    """(result, its largest stress with the place) of the first solver that counts."""
    for r in results:
        c = getattr(r, "check", None) or {}
        if r.solver not in copies and c.get("top"):
            return c
    return None


def notes(study, v, results) -> list:
    """[(warning?, sentence)] under the banner, the most important first."""
    o, out = _look(v), []
    if o is None:
        return out
    status = v[0]
    for a, b in o.copies.items():
        out.append((True, f"{_short(a)} returned exactly the numbers of {_short(b)}, to the last digit. Two separate programs never "
                          f"do that: {_short(a)} is not counted."))
    if o.dead:
        out.append((True, "Nothing moves although the part is loaded: the load did not reach it. Check its size and its face."))
    if o.lost:
        out.append((True, f"No solver gave a number for {_list(name(k) for k in o.lost[:3])}: the runs failed."))
    worst = sorted(o.bad, key=lambda k: -o.spreads[k] / o.limits[k] if math.isfinite(o.spreads[k]) else -math.inf)
    for k in worst[:4]:
        out.append((True, _row(study, v, k, results)))
    if len(worst) > 4:
        out.append((True, f"{len(worst) - 4} more rows of the table are over their limits."))
    alone = {_alone(v, k, o.limits[k]) for k in worst if k != CARRIED}
    if len(alone) == 1 and None not in alone:
        out.append((True, f"{_short(alone.pop())} stands alone, the others agree with each other. Find out why before you use "
                          "either: read the solver notes below."))
    if worst and status == "disagree" and any(k != CARRIED for k in worst):
        out.append((False, "Make the mesh finer and run again: a difference that comes from the mesh gets smaller, a mistake stays."))
    top = _stress_place(results, o.copies)
    if o.soft:
        k = next((k for k in o.soft if k.startswith("max von Mises")), o.soft[0])
        g = o.gaps.get(k) or {}
        place = _at(results[0].nodes[g["node"]]) if "node" in g else ""
        out.append((True, f"Do not use the largest stress or the factor of safety: at {place} the solvers differ by "
                          f"{size(study, k, o.spreads[k])}, and in each of them the elements that meet there differ by "
                          f"{size(study, k, g.get('apart', 0.0))}. The corner is sharp or the mesh too coarse. Model the real radius of "
                          "the corner, or use smaller elements there."))
    elif top and status in ("verified", "partial", "single", "flow"):
        t = top["top"]
        if t.get("held"):
            far = (f" More than {t['reach']:.3g} mm away from the fixtures the largest stress is {t['far']:.4g} MPa "
                   f"({_at(t['far_at'])})." if "far" in t else "")
            out.append((True, f"The largest stress ({top['vm_max']:.4g} MPa) sits at the edge of a fixture. No real clamp is perfectly "
                              f"stiff, so this number depends on the mesh.{far}"))
        elif t["apart"] > STRESS:
            out.append((True, f"The mesh is coarse where the largest stress sits ({_at(t['at'])}): neighbouring elements differ by "
                              f"{size(study, VM, t['apart'])}, and agreement between solvers does not show that. Use smaller elements "
                              "there until this line is gone. If it stays, the corner is sharp: model its real radius."))
    if o.cut:
        out.append((False, f"The shape of mode {_list(str(i + 1) for i in o.cut)} is not compared: it lies next to modes that were not "
                           "computed and can be mixed with them. Ask for two modes more to have it checked."))
    if not o.meshes and not own_meshes(study):
        out.append((False, "Every solver has a mesh of its own here: only the numbers in the table are compared."))
    err = next((r.check["stress_error"] for r in results if (getattr(r, "check", None) or {}).get("stress_error")), None)
    if err:
        out.append((True, f"The stress could not be worked out and is not compared ({err})."))
    return out


def behind(study, v, results) -> str:
    """One quiet sentence group: compared, not compared, shared. For one solver: that nothing was compared."""
    if v[0] == "single":
        return ""
    rest = left(study, v, results)
    return (f"Compared: {done(study, v)}." + (f" Not compared: {rest}." if rest else "") + " " + shared(study))


# ------------------------------------------------------------------ the banner
def _others(study, names):
    """Solvers that could check this study and did not run."""
    try:
        from .solvers import available_for
        return [n for n in available_for(study) if _short(n) not in map(_short, names)]
    except Exception:  # noqa: BLE001 - only a hint
        return []


def banner(study, v, results) -> str:
    """The verdict in one or two sentences."""
    status, names, rows, worst = v
    o = _look(v)
    copies = o.copies if o else {}
    counted = [n for n in names if n not in copies]
    if status == "unconverged":
        from . import multiphysics
        if study.type == "composite_damage":
            head = "NOT CONVERGED: the damage solution was not found at every load increment"
        else:
            head = "NOT CONVERGED: the two-way coupled iteration found no solution"
        why_ = "; ".join(f"{_short(s)}: {m}" for s, m in multiphysics.not_converged(results))
        return head + (f" - {why_}" if why_ else "") + ". The fields are the last iterate, NOT a solution: do not use them."
    if status == "single":
        if copies:
            a, b = next(iter(copies.items()))
            return (f"NOT CROSS-CHECKED: {_short(a)} returned exactly the numbers of {_short(b)}, so there is only one result.")
        if len(names) > 1:
            return "NOT CROSS-CHECKED: the solvers gave no result in common to compare."
        more = _others(study, names)
        return (f"NOT CROSS-CHECKED: only {_short(names[0]) if names else 'one solver'} solved this study, nothing confirms these "
                "numbers. " + (f"Switch {_short(more[0])} on as well (Solvers in the tree) and run again." if more else
                               "No second solver here can solve it: check them by hand."))
    if o is None:
        return f"{WORD[status]}: largest difference {worst * 100:.2g} %."
    if status == "disagree":
        end = " Do not use these numbers until the cause is found."
        if o.dead:
            return "UNVERIFIED: nothing moves although the part is loaded." + end
        if o.lost:
            return f"UNVERIFIED: no solver gave a number for {name(o.lost[0])}." + end
        k = max(o.bad, key=lambda q: o.spreads[q] / o.limits[q])
        if k == CARRIED:
            return "UNVERIFIED: the supports do not balance the load you entered." + end
        if not math.isfinite(o.spreads[k]):
            return f"UNVERIFIED: the solvers cannot be compared in {name(k)}, one of them gave no usable number." + end
        return (f"UNVERIFIED: the solvers differ by {size(study, k, o.spreads[k])} in {name(k)} (limit "
                f"{size(study, k, o.limits[k])})." + end)
    judged = {k: sp for k, sp in o.spreads.items() if sp is not None and k not in o.soft}
    k = max(judged, key=lambda q: judged[q] / o.limits[q])
    close = f"{size(study, k, judged[k])} in {name(k)}, limit {size(study, k, o.limits[k])}"
    if status == "partial":
        why_ = []
        if any(sp is None and any(x is not None for x in vals) for _k, vals, sp in rows):
            why_.append("some results came from one solver only (see the table)")
        if o.soft:
            why_.append("the largest stress and the factor of safety cannot be judged on this mesh (read below)")
        return f"PARTLY CROSS-CHECKED: what could be compared agrees ({close}), but {_list(why_) or 'not everything was compared'}."
    mesh = "" if own_meshes(study) or not o.meshes else " on the same mesh"
    return f"VERIFIED by {len(counted)} solvers{mesh}. Closest to its limit: {close}."


def headline(study, v, results):
    """(text, colour) of the banner with everything that may stand above the plain verdict: a fatigue life, a creep load outside
    what the study covers, an unreliable pressure from a Flow study. The same in the window and in the report."""
    from .solvers import tol_text
    status, names, rows, worst = v
    o, tol = _look(v), tol_text(study.type)
    n = len(names) - len(o.copies if o else {})
    text, colour = banner(study, v, results), COLOUR.get(status, AMBER)
    if study.type == "fatigue" and not (o and o.soft):
        from . import fatigue
        text = fatigue.banner(study, status, rows, worst, tol, n) or text
    if study.type == "creep":
        from . import creep
        say = creep.banner(study, status, results, worst, tol)
        text, colour = (say, RED) if say else (text, colour)
    flow = next((r.flow for r in results if getattr(r, "flow", None)), None)
    if flow and (status == "flow" or flow["level"] == "unconverged"):
        from . import pfield
        text, colour = pfield.banner(flow, worst, tol), AMBER if flow["level"] == "open" else RED
    return text, colour


def limit(v, row):
    """The limit of a row of the table as it was used, or None."""
    o = _look(v)
    return o.limits.get(row) if o else ROW_TOL.get(row)


def how(study) -> str:
    """The report's "How to read this": what VERIFIED means here and why the limits are what they are."""
    return ("Every listed solver ran the study by itself; \"Difference\" is the largest difference between them, at any "
            "point of the part where the whole field is compared. VERIFIED means that everything compared agrees within its limit. "
            "It does not mean that the model is right: " + shared(study) + " Why these limits: " + why(study))


def is_yield_row(row) -> bool:
    return row in (FOS, FOS_DYN)
