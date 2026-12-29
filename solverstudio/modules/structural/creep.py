"""Creep study (Norton, load held at one temperature): what must be right before a run, what a result does not say, and
the units in which the problem is handed to CalculiX.

The law: creep strain rate A q^n t^m (q von Mises stress in MPa, t hours, A per hour). While the loads are held the
stress at a point changes only by creep itself, and time enters the law through t^m alone: with the hardening time
tau = t^(m + 1) / (m + 1) every law with m is the law with m = 0. The unit of stress is free as well.

Written 2026-12-25 for the faults found then (tests/bench_creep_ref.py and tests/bench_creep.py hold the proof):
  * CalculiX replaces A t^m below 1e-20 by 1e-20 (its incplas.f; no message). The library's own law for 316 has
    A = 1.6e-34 per hour: units() keeps the coefficient at 1e-3 whatever the material's units are.
  * CalculiX takes t^m at the end of each increment: units() hands it a law without t.
  * the library's laws were used at any temperature, stress and time (issues, remarks).
"""
from __future__ import annotations

import copy
import math

REF_STRAIN = 1e-3             # creep strain over the run at the unit stress handed to CalculiX
YIELD_ROOM = 100.0            # degC: from here on the room-temperature stiffness is remarked on
# How much coarser (above 1) or finer the time steps of both solvers are: only tests/bench_creep_ref.py sets it, to show
# that the answers do not hang on them. The solvers run in processes of their own, so it travels in the environment.
STEP_ENV = "SOLVERSTUDIO_CREEP_STEP"
STOP, NOTE = "Do not use these numbers to decide whether the part is safe", "Keep in mind"      # over the remarks


def step_factor() -> float:
    import os
    return float(os.environ.get(STEP_ENV) or 1.0)


def _name(study):
    return (study.material or {}).get("name") or "this material"


def _g(x):
    """1000 -> '1,000', 0.125 -> '0.125'"""
    return f"{x:,.0f}" if abs(x) >= 100 else f"{x:.3g}"


def _two(x):
    """A measured time with two digits: 769 -> '770', 1.109 -> '1.1'"""
    return _g(float(f"{x:.2g}"))


def library_law(study):
    """materials.creep_law of the study's metal at its temperature if the study says it uses it, else None."""
    from ...core import materials
    c = materials.creep_law((study.material or {}).get("name", ""), float(study.creep_T))
    return c if c and c["src"] == study.creep_src else None


def issues(study, mesh=None) -> list:
    """What must be changed before the run, in plain words; empty when the study can run."""
    from ...core import materials
    from .model import has_body_materials
    out = []
    A, n, m, h, T = (float(getattr(study, k)) for k in ("creep_A", "creep_n", "creep_m", "creep_hours", "creep_T"))
    if not (math.isfinite(A) and A > 0):
        out.append("Enter the creep law: Creep > A, n and m, or press 'Use the material's published creep law'.")
    if not (math.isfinite(n) and 1.0 <= n <= 30.0):
        out.append("The stress exponent n of the creep law must be between 1 and 30 (Creep). Metals have about 3 to "
                   "12.")
    if not (math.isfinite(m) and m > -1.0):
        out.append("The time exponent m of the creep law must be above -1 (Creep).")
    if not (math.isfinite(h) and h > 0):
        out.append("Say how long the loads are held (Creep > Hold the loads for).")
    E_hot = float(getattr(study, "creep_E", 0.0) or 0.0)
    E_cold = float((study.material or {}).get("E", 0) or 0)
    if not (math.isfinite(E_hot) and E_hot >= 0) or (E_cold > 0 and E_hot > E_cold):
        out.append(f"The stiffness entered in Creep ({E_hot:g} GPa) is above that of {_name(study)} at room "
                   f"temperature ({E_cold:g} GPa). Hot metal is softer: correct it, or set it to 0.")
    if not study.loads:
        out.append("Apply the load that is held during the creep.")
    if has_body_materials(study):
        out.append("Creep is solved with one metal for all bodies: apply one material to all bodies.")
    if not getattr(study, "quadratic", True) or (mesh is not None and not getattr(mesh, "quadratic", True)):
        out.append("Creep needs the 10-node elements: tick 'High quality' in Mesh. Metal keeps its volume while it "
                   "creeps, and the 4-node draft elements cannot follow that: they come out far too stiff.")
    name = _name(study)
    melt = materials.melting(study.material) or {}
    tm = melt.get("soften") or melt.get("solidus")
    if tm and T >= tm:
        out.append(f"{name} starts to {'soften' if melt.get('soften') else 'melt'} at about {tm:g} °C. Set a lower "
                   "temperature in Creep.")
    if study.creep_src in materials.CREEP_SRC.values():
        c = library_law(study)
        if c is None:
            out.append(f"The creep law in this study belongs to another metal than {name}. Open Creep and enter A, n "
                       f"and m for {name}, or press 'Use the material's published creep law' if there is one.")
        elif not c["inside"]:
            lo, hi = c["temps"]
            out.append(f"The library's creep law for {name} was measured at " +
                       (f"{lo:g} °C only" if lo == hi else f"{lo:g} to {hi:g} °C") + f", not at {T:g} °C. Change the "
                       f"temperature in Creep, or enter A, n and m from tests at yours. {c['elsewhere']}".rstrip())
        elif abs(A / c["A"] - 1) > 1e-3 or abs(n - c["n"]) > 2e-3 or abs(m - c["m"]) > 2e-3:
            out.append(f"The creep constants belong to another temperature than {T:g} °C. Open Creep and press 'Use "
                       "the material's published creep law' again.")
        elif h > c["hours"] * (1 + 1e-9):
            top = _g(c["hours"])
            out.append(f"The library's creep law for {name} comes from tests of up to {top} hours. Set 'Hold the loads "
                       f"for' to {top} h or less, or enter A, n and m from tests as long as yours.")
    return out


def loose(study, mesh) -> list:
    """Parts that the fixtures do not hold, in plain words ([] when all are held)."""
    from .common import free_motions
    try:
        free = free_motions(study, mesh)
    except SystemExit:                                   # a roller on a curved face: refused with its own words
        return []
    names = dict(zip(mesh.bodies, mesh.body_names))
    out = []
    for bodies, how in free:
        who = "The part" if len(bodies) == len(mesh.bodies) else f"The part '{names.get(bodies[0], bodies[0])}'"
        ways = how[0] if len(how) == 1 else ", ".join(how[:-1]) + " and " + how[-1]
        out.append(f"{who} is not held: it can still {ways}. Add fixtures that stop this, for example a Roller on a "
                   "side face.")
    return out


def thinning(n, strain):
    """How much more a bar under a constant force has really stretched than a study with the first cross-section shows.
    The stress grows with the true strain e as s0 exp(e) (constant volume), so de/dt = A s0^n exp(n e) and
    e = -ln(1 - n strain) / n with strain = A s0^n t, the study's answer; at strain = 1/n the bar tears.
    Returns the ratio e / strain, inf from there on."""
    x = float(n) * float(strain)
    if x <= 0:
        return 1.0
    return math.inf if x >= 1.0 else -math.log1p(-x) / x


def life(c, stress):
    """(shortest, longest) hours after which plain bars under this stress broke, by the tests behind the law c.
    Added 2026-12-25: 6061 held at 200 degC under 200 MPa for 3 hours came out with 1.3 % creep strain and no word of
    danger; the source's own three bars broke after 1.2 to 1.7 hours."""
    b = c["life"]
    t = b["B"] * stress ** -b["v"]
    return t * b["spread"][0], t * b["spread"][1]


def remarks(study, results) -> list:
    """What the numbers do not say: [(level, sentence)], level "stop" (do not use these numbers) or "note"."""
    import numpy as np
    note, stop = [], []
    rs = [r for r in results if getattr(r, "disp", None) is not None]
    if not rs:
        return []

    def top(k):
        return max((float(np.max(getattr(r, k))) for r in rs if getattr(r, k, None) is not None), default=None)
    eps, s_end, s_0 = top("ceeq"), top("vm"), top("vm0")
    n, T = float(study.creep_n), float(study.creep_T)
    c = library_law(study)
    thin = "A part gets thinner as it stretches, and this study leaves that out: a bar under a constant pull "
    if eps is not None and n * eps >= 0.5:
        stop.append(f"The creep strain reaches {eps * 100:.3g} %. {thin}tears when the study shows about "
                    f"{100 / n:.0f} %. Shorten the time or lower the load.")
    elif eps is not None and n * eps >= 0.1:
        note.append(f"The creep strain reaches {eps * 100:.3g} %. {thin}has really stretched "
                    f"{(thinning(n, eps) - 1) * 100:.0f} % more.")
    if c and s_end is not None:
        lo, hi = c["stress"]
        if s_end > 1.05 * hi:
            stop.append(f"The highest stress is {s_end:.3g} MPa. The creep law was measured up to {hi:.0f} MPa at "
                        f"{T:g} °C; above that the metal can creep many times faster than the law says.")
        elif s_end < 0.95 * lo:
            stop.append(f"The highest stress is only {s_end:.3g} MPa. The creep law was measured from {lo:.0f} to "
                        f"{hi:.0f} MPa at {T:g} °C; below that it is a guess, and the metal can creep many times "
                        "faster than it says.")
    if c and s_end is not None and s_end > c["sy"]:
        stop.append(f"The load makes the metal yield: the stress at the end is {s_end:.3g} MPa, the yield strength at "
                    f"{T:g} °C about {c['sy']:.0f} MPa. This study has no yielding in it, so the real part moves more "
                    "than shown.")
    elif c and s_0 is not None and s_0 > c["sy"]:
        note.append(f"As the loads go on, the stress peaks at {s_0:.3g} MPa, above the yield strength of about "
                    f"{c['sy']:.0f} MPa at {T:g} °C. The metal yields there at once; this study leaves that out.")
    cold = float((study.material or {}).get("yield_mpa", 0) or 0)
    if not c and s_end is not None and 0 < cold < s_end:
        stop.append(f"The load makes the metal yield: the stress at the end is {s_end:.3g} MPa, and {_name(study)} "
                    f"yields at {cold:g} MPa even at room temperature. This study has no yielding in it, so the real "
                    "part moves more than shown.")
    b = c["life"] if c and s_end and s_end <= 1.05 * c["stress"][1] else None
    if b:
        tested = b["stress"][0]
        first, last = life(c, s_end)
        more = (" " + b["more"]).rstrip()
        if first <= float(study.creep_hours):
            stop.insert(0, "The part can break before the time is over: your loads are held for "
                        f"{_g(study.creep_hours)} hours, and by the tests behind this law plain bars under "
                        f"{s_end:.0f} MPa break after {_two(first)} to {_two(last)} hours. Lower the load or shorten "
                        f"the time.{more}")
        else:
            first, last = life(c, max(s_end, tested))
            note.append(f"In the tests behind this law, plain bars held under {max(s_end, tested):.0f} MPa broke after "
                        f"{_two(first)} to {_two(last)} hours."
                        f"{' Under less stress they last longer.' if s_end < tested else ''}{more}")
    note.append("This study shows how far the part creeps. It does not say when the part " +
                ("buckles." if b else "breaks or buckles."))
    if c:
        a, b = c["spread"]
        if c["what"] == "rate":
            note.append("The law is the slowest stage of creep. The faster stages, at the start and before the metal "
                        "breaks, are not in it, so the real part creeps further.")
        note.append(f"In the {c['tests']} tests behind this law the metal crept {a:.1f} to {b:.1f} times as "
                    f"{'fast as' if c['what'] == 'rate' else 'far as'} the law says. A forecast cannot be closer than "
                    "that.")
    else:
        note.append("The creep constants were typed in. The program cannot check for which temperature, stress and "
                    "time they hold.")
    if float(getattr(study, "creep_E", 0.0) or 0.0) <= 0 and T > YIELD_ROOM:
        E = float((study.material or {}).get("E", 0))
        note.append(f"The stiffness is the one at room temperature (E = {E:g} GPa). Hot metal is softer: enter its "
                    "stiffness in Creep, or the first stretch comes out too small.")
    note.append("The solvers use the same mesh, so a mesh that is too coarse fools them all. Press 'Mesh Convergence "
                "Check' before you rely on the numbers.")
    return [("stop", t) for t in stop] + [("note", t) for t in note]


def banner(study, status, results, worst, tol):
    """The verdict in words when the solvers agree and the numbers must not be used all the same (a "stop" remark), else
    None (the usual words). A green VERIFIED stood right over the red box, and that is what people read first."""
    if status not in ("verified", "partial") or not any(lv == "stop" for lv, _t in remarks(study, results)):
        return None
    return (f"DO NOT USE YET: the solvers agree (largest difference {worst * 100:.2g} %, tolerance {tol}), but this "
            "load or this time is outside what the study covers. Read why below.")


def for_solvers(study):
    """The study as both solvers get it: with the stiffness at the creep temperature when one is given."""
    E = float(getattr(study, "creep_E", 0.0) or 0.0)
    if E <= 0:
        return study
    study = copy.deepcopy(study)
    study.material = dict(study.material, E=E)
    return study


class Units:
    """The way back from units(): stress in MPa, time in hours."""

    def __init__(self, stress, tau, m):
        self.stress, self.tau, self.m = stress, tau, m

    def hours(self, t):
        import numpy as np
        t = np.asarray(t, float) * self.tau * (self.m + 1.0)
        return np.maximum(t, 0.0) ** (1.0 / (self.m + 1.0))


def units(study):
    """(study, way back): the same problem with one unit of time for the whole run (in hardening time) and, as the unit
    of stress, the stress at which a bar creeps REF_STRAIN in that time: A becomes REF_STRAIN and m 0, the stiffness,
    the loads and the weight are divided by that stress. Displacements (mm) and strains stay what they are."""
    A, n, m, th = float(study.creep_A), float(study.creep_n), float(study.creep_m), float(study.creep_hours)
    tau = th ** (m + 1.0) / (m + 1.0)
    s = math.exp((math.log(REF_STRAIN) - math.log(A) - math.log(tau)) / n)
    st = copy.deepcopy(study)
    st.creep_A, st.creep_m, st.creep_hours = REF_STRAIN, 0.0, 1.0
    st.material = dict(st.material, E=st.material["E"] / s, density=st.material["density"] / s)
    for ld in st.loads:
        if ld.kind != "gravity":                       # the weight goes with the density
            ld.value = ld.value / s
    return st, Units(s, tau, m)
