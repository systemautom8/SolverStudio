"""What a liquid-flow set-up cannot give, and what a finished run shows about itself - in plain words.

refusals(study, plan)            the method does not cover this input: the run is not started (window and scripts)
cautions(study, plan)            the run is possible, but the user must know this before he uses its numbers
run_notes(study, plan, workdir)  read from the finished run's own files: what enters against what leaves (balance.py), the first
                                 cell at the wall (y+), wall layers that were not made, fluid volume missing from the mesh,
                                 laminar flow that is turbulent in a gap
write_notes / read_notes         both kept beside the results, so the window, a study opened again and the report say the same
wall_gaps, narrow                the distance across the fluid between walls, and which walls need smaller cells

A gas study has its own checks (flowstudio/gas.py); only the geometry's notes are common.
Added 2026-12-25: until then a turbulence model was accepted for a shear-thinning fluid and never tested, 'Laminar only' at
any Reynolds number, a passage one cell wide, and the wall distance of a wall-function run was nowhere to be seen.
"""
from __future__ import annotations

import glob
import json
import math
import os
import re
from dataclasses import replace

import numpy as np

from . import balance, fluids

NOTES = "run_notes.json"        # beside the results
RE_LAMINAR = 2300               # pipe flow of a Newtonian fluid: turbulent above (case.plan)
RE_SHEAR = 2100                 # shear-dependent fluids: laminar up to here (Metzner & Reed 1955; Dodge & Metzner 1959
#                                 measured the end of laminar flow at 2100 to 3100, rising as n falls)
RE_TURBULENT = 4000             # between RE_LAMINAR and here a real flow can be either
RE_OUTSIDE = 1000               # flow around a part: a turbulence model is used above (case.plan)
# Steady flow around a part ends here. A bar across the flow: vortex shedding from Re 47 on (Chu & Schmidt, Mesh-free hydrodynamic
# stability, arXiv:2308.06840); its steady drag coefficient is 1.058 at Re 100 (Fornberg, J. Fluid Mech. 98, 1980, p. 845), the
# measured mean 1.37 at Re 115 (Wieselsberger, in El Hasadi & Padding, arXiv:2308.05272, p. 32). A ball: steady and symmetric
# up to 220, steady but off the axis from 225 to 285, unsteady above (arXiv:2008.03074, section 3).
SWINGS_LONG, SWINGS_COMPACT = 47, 220
LONG = 3.0                      # length across the flow / width: a "bar" above
# An Ideal wall is right on flat faces. Where the flow turns along a curved one both solvers lose a part of the viscous force (a
# surface without friction still has normal viscous stress, and shear-free is not "no change of speed towards the wall" there):
# tests/bench_flow_results.py, elbow at Re 700: within 1.1 %; bubble, a ball at Re 100: drag 29 % (OpenFOAM) and 64 % (SU2) too low
RE_BENT = 500
MAX_GOAL_TOL = 0.01             # "goals converged when change <": larger values stop a run that is still moving
CELLS_WANTED = 10               # cells across a passage below which its pressure drop is not trustworthy
WIDE_WANTED = 12                # cells across the narrow side of a part in a flow, below which its drag is not
MAX_LOCAL_LEVEL = 3             # narrow passages: cells up to 2^3 times smaller than elsewhere
YPLUS = (30.0, 300.0)           # first cell centre at the wall, range of the wall functions
GAP_TEXT = "The narrowest passage between two walls"
# OpenFOAM 13 alone solved liquids behind a red banner until 2026-12-25, although it fails the benchmarks of flows with inertia
# (drag of a sphere at Re 100 14 % too high, the driven cavity 7 % off; README, 2026-12-07)
ONLY_13 = ("Only OpenFOAM 13 was found. It gives wrong friction and drag in flows with inertia (14 % too much on a sphere), so it "
           "makes meshes here but does not solve. Install OpenFOAM v2412 (Help > Solvers shows how).")


def _gas(study):
    return bool(getattr(study, "gas", None) and study.gas.enabled)


def friction_ratio(re: float) -> float:
    """Pressure drop of turbulent over that of laminar flow in a smooth pipe at the same Reynolds number: Colebrook's
    equation without roughness, 1 / sqrt(f) = -4.0 log10(4.67 / (Re sqrt(f))) + 2.28 (f: Fanning), against f = 16 / Re.
    (F. A. Morrison, Data Correlation for Friction Factor in Smooth Pipes, Michigan Technological University 2013, eq. 1.)"""
    x = 12.0                                    # 1 / sqrt(f)
    for _ in range(50):
        x = -4.0 * math.log10(4.67 * x / re) + 2.28
    return x ** -2 / (16.0 / re)


# ---------------------------------------------------------------------------------------------------- before the run
def refusals(study, plan=None) -> list:
    """Sentences that say what is not covered and what to do instead; an empty list lets the run start."""
    out = conditions_on_part(study)
    s = study.solve
    if not getattr(s, "steady", True):      # only a file can say so; it was solved as steady without a word (2026-12-25)
        out.append("This study file asks for a flow that changes with time. FlowStudio solves steady flows only: a wake that "
                   "swings, a pulsating inflow or a filling vessel cannot be computed here. Set \"steady\": true in the file.")
    if _gas(study):
        from . import gas_notes
        out += gas_notes.refusals(study, plan)
    if s.goal_tolerance > MAX_GOAL_TOL * (1 + 1e-9):
        out.append(f"Goals converged when change < {s.goal_tolerance * 100:g} %: that stops the run while the flow is still "
                   f"changing. Set {MAX_GOAL_TOL * 100:g} % or less (Calculation Control).")
    if _gas(study):
        return out
    fl = study.fluid_obj()
    wrong = fluids.problems(fl)
    if wrong:
        return out + [" ".join(wrong) + " Correct it in the Fluid dialog."]
    if not fl.newtonian:
        if s.turbulence == "turbulent":
            out.append("The turbulence models are made for fluids of constant viscosity; the viscosity of this fluid depends on "
                       "how fast it is sheared. Choose Flow type 'Automatic' or 'Laminar only' (Calculation Control), or a "
                       "Newtonian fluid.")
        else:
            limit = RE_SHEAR if study.type == "internal" else RE_OUTSIDE
            if s.turbulence == "auto" and plan and plan["Re"] > limit:
                out.append(f"At this speed the flow is turbulent (generalised Reynolds number {plan['Re']:,.0f}, laminar only up to "
                           f"about {limit}), and turbulent flow of a fluid whose viscosity depends on the shear rate is not covered: "
                           "pressure drop and drag would come out too low. Lower the speed, or use a Newtonian fluid.")
    return out


def conditions(study) -> tuple:
    """The kinds of boundary conditions this study can have: any for a flow through a part. On the faces of a part in a flow
    only an Ideal wall, and that in a gas only (its forces are pressures and shock waves; for liquids see RE_BENT)."""
    from .model import BC_TYPES
    if study is None or study.type != "external":
        return tuple(BC_TYPES)
    return ("slip_wall",) if _gas(study) else ()


def conditions_on_part(study) -> list:
    """Conditions on the faces of a part in a flow that no run can answer. Openings: OpenFOAM applied them, SU2 left them out,
    so two different problems were compared, and nothing said so (until 2026-12-25). Ideal walls in a liquid: RE_BENT."""
    if study.type != "external":
        return []
    from .model import bc_info
    can, out = conditions(study), []
    for i, b in enumerate(study.boundaries):
        if not b.faces or b.kind in can:
            continue
        out.append(f"'{b.name or f'Condition {i + 1}'}' ({bc_info(b.kind, study)[0]}) is set on a face of the part. In a flow "
                   "around a part " + (
                       "the drag on such a face comes out far too low: on a ball at Reynolds number 100 by 29 % in OpenFOAM and "
                       "by 64 % in SU2. Delete it in the study tree (right click): the faces then have friction, as those of a "
                       "real part." if b.kind == "slip_wall" else
                       "nothing can flow into or out of the part itself: the second solver knows no openings there, so nothing "
                       "could confirm the result. Delete it in the study tree (right click). A flow through the part is an "
                       "Internal flow study."))
    return out


def bent_ideal(study, plan) -> list:
    """An Ideal wall on a curved face in a slow flow with friction (a liquid, or a viscous gas: gas_notes.cautions)."""
    bent, re = plan.get("ideal_bent"), float(plan.get("Re") or 0.0)
    if study.type != "internal" or not bent or re >= RE_BENT:
        return []
    return [f"'{bent[0]}' is an Ideal wall on a curved face. Where the flow turns along such a face both solvers lose a part "
            "of the viscous force: 1 % in a bend at Reynolds number 700, but 29 and 64 % of the drag of a ball at 100. "
            f"Here it is {re:,.3g}: at so low a number use Ideal walls for flat faces only (a plane of symmetry)."]


def split_openings(plan) -> list:
    """A flat end of which only a part is the opening (case.split_openings)."""
    return [f"'{name}' covers only {100 * a / (a + rest):.0f} % of its flat end ({a:.4g} of {a + rest:.4g} mm²): the face beside "
            "it, in the same plane, has no condition and is a wall. An imported STL file can have its round ends cut in two. If "
            "the whole end is open, add that face to the condition (click it as well)."
            for name, a, rest in plan.get("split_openings") or []]


def cautions(study, plan) -> list:
    """What the user must know before he uses the numbers of this set-up."""
    out = list(plan.get("geo_notes") or []) + split_openings(plan)
    if _gas(study):
        from . import gas_notes
        return out + gas_notes.cautions(study, plan)
    out += regime_cautions(study, plan)
    gap = plan.get("gap_mm")
    if gap and plan.get("gap_cells", 99) < CELLS_WANTED * 0.95:
        x, y, z = plan["gap_at"]
        out.append(f"{GAP_TEXT} ({gap:.3g} mm, near x {x:.4g}, y {y:.4g}, z {z:.4g}) is only about {plan['gap_cells']:.2g} cells "
                   f"wide. If the flow passes there its pressure drop will be wrong: use at least {CELLS_WANTED} cells (Mesh: a "
                   f"higher level, or a cell size of {gap / CELLS_WANTED:.2g} mm).")
    out += bent_ideal(study, plan)
    wide = plan.get("wide_cells")
    if wide and wide < WIDE_WANTED * 0.95:
        out.append(f"The part is only about {wide:.2g} cells wide across the flow: drag and lift can be far off. Use a higher mesh "
                   f"level, or a cell size of {plan['Lw_mm'] / WIDE_WANTED:.2g} mm (Mesh).")
    return out + limit_cautions(study.fluid_obj(), plan)


def regime_cautions(study, plan) -> list:
    """A flow type that does not fit the Reynolds number."""
    out = []
    s, re, internal = study.solve, float(plan.get("Re") or 0.0), study.type == "internal"
    fl = study.fluid_obj()
    if internal:
        if s.turbulence == "laminar" and re > (RE_LAMINAR if fl.newtonian else RE_SHEAR):
            out.append(f"'Laminar only' at Reynolds number {re:,.0f}: a real flow is turbulent there. "
                       + (f"In a pipe its pressure drop is about {friction_ratio(re):.2g} times the laminar one. "
                          if fl.newtonian else "Its pressure drop is higher than the laminar one. ")
                       + "Set Flow type to 'Automatic' unless you know that this flow stays laminar.")
        elif fl.newtonian and s.turbulence != "laminar" and RE_LAMINAR <= re < RE_TURBULENT:
            out.append(f"Reynolds number {re:,.0f} lies between laminar and turbulent flow (about {RE_LAMINAR} to {RE_TURBULENT}). A "
                       f"real flow can be either, and the pressure drop differs by a factor of about {friction_ratio(re):.2g}. "
                       "Design for the worse case.")
        elif s.turbulence == "turbulent" and re < RE_LAMINAR:
            out.append(f"A turbulence model at Reynolds number {re:,.0f}: such a flow is laminar, and the model gives it too much "
                       "friction. Set Flow type to 'Automatic'.")
    elif s.turbulence == "turbulent" and re < RE_OUTSIDE:
        out.append(f"A turbulence model at Reynolds number {re:,.0f}: such a flow is laminar at the part, and the model gives it too "
                   "much friction. Set Flow type to 'Automatic'.")
    elif s.turbulence == "laminar" or re < RE_OUTSIDE:
        if float(plan.get("long") or 1.0) > LONG and re > SWINGS_LONG:
            out.append(f"Reynolds number {re:,.0f}: behind a part that is long across the flow the wake swings to and fro from about "
                       f"{SWINGS_LONG} on, and this study gives the steady flow only. The real mean drag is higher (a round bar "
                       "near 100: by 30 %), and a side force swings with the wake. Do not use these numbers for strength or "
                       "vibration without that margin.")
        elif float(plan.get("long") or 1.0) <= LONG and re > SWINGS_COMPACT:
            out.append(f"Reynolds number {re:,.0f}: the wake of a ball leaves the axis from about {SWINGS_COMPACT} on and swings from "
                       "about 285 on, that of a part with sharp edges earlier. This study gives the steady flow only: the side force "
                       "that swings with the wake is not in its numbers.")
    return out


def limit_cautions(fl, plan) -> list:
    """The user's own viscosity limits: of a power-law fluid, where they change the flow at the wall; the cap of a paste, where
    it lets the paste creep below its yield stress (10 Pa, cap 10 Pa s, 2 mm/s in a pipe of 10 mm: 30 % of the pressure drop
    gone without a word until 2026-12-25)."""
    rate = 8.0 * float(plan.get("U") or 0.0) / max(float(plan.get("lref_m") or 0.0), 1e-12)
    if rate <= 0:
        return []
    if fl.model == "HerschelBulkley" and fl.viscosity:
        free = replace(fl, viscosity=0.0)
        lost = 1.0 - fluids.wall_shear_stress(fl, rate) / fluids.wall_shear_stress(free, rate)
        if lost < 0.01:
            return []
        return [f"The viscosity cap of the fluid ({fl.viscosity:.3g} Pa·s) is too low for this slow flow: the paste creeps where it "
                f"should stand still, and in a pipe of this size its pressure drop comes out {lost * 100:.0f} % too low. Set the cap "
                "to 0 (automatic) in the Fluid dialog."]
    if fl.model != "powerLaw" or not (fl.mu_min or fl.mu_max):
        return []
    free = fl.K * rate ** (fl.n - 1)
    used = fl.apparent_viscosity(rate)
    if abs(used / free - 1) < 0.01:
        return []
    side, word = ("upper", "low") if used < free else ("lower", "high")
    return [f"The {side} viscosity limit ({used:.3g} Pa·s) is reached at the wall, where the power law gives {free:.3g} Pa·s: the "
            f"pressure drop comes out too {word} unless the real fluid has this limit. Set it to 0 (no limit) in the Fluid dialog "
            "if it has not."]


# ---------------------------------------------------------------------------------------------------- narrow passages
def wall_gaps(surf, openings=(), slip=(), inside=True, per_face=16, budget=3e7) -> dict:
    """{wall face: (gap mm, [x, y, z] halfway across)}: how far it is from points of each wall face straight across the fluid
    to the wall opposite (inside a fluid volume; inside=False: outside a part, between its walls). A line normal to the wall
    is cut with every triangle of the surface; the side on which it leaves the closed surface (an odd number of crossings) is
    the inside, so the triangles need no common orientation. Only a wall that faces the first one counts (within 60 degrees),
    an opening ends the line without a gap, a frictionless wall is a symmetry plane (the gap is twice the distance). Each
    face gets the value below which a tenth of its area lies: a passage that narrows is judged near its narrow end."""
    P = np.asarray(surf.nodes, float)
    T = np.asarray(surf.tris, np.int64)[:, :3]
    F = np.asarray(surf.tri_face)
    if not len(T):
        return {}
    a = P[T[:, 0]]
    e1, e2 = P[T[:, 1]] - a, P[T[:, 2]] - a
    n = np.cross(e1, e2)
    ln = np.linalg.norm(n, axis=1)
    good = ln > 1e-12 * max(ln.max(), 1e-300)
    a, e1, e2, F, n, ln = a[good], e1[good], e2[good], F[good], n[good], ln[good]
    n = n / ln[:, None]
    openings, slip = {int(f) for f in openings}, {int(f) for f in slip}
    walls = [int(f) for f in np.unique(F) if int(f) not in openings and int(f) not in slip]
    if not walls:
        return {}
    per_face = max(4, min(per_face, int(budget / max(len(F), 1) / len(walls))))
    src = []
    for f in walls:                                     # evenly by area
        idx = np.nonzero(F == f)[0]
        c = np.cumsum(ln[idx])
        k = min(per_face, 4 * len(idx))
        src.append(idx[np.searchsorted(c, (np.arange(k) + 0.5) / k * c[-1])])
    src = np.concatenate(src)
    # a point of the triangle off its centre and a direction a little off the normal: no line through an edge or a node
    rng = np.random.default_rng(5)
    w = rng.dirichlet((6, 6, 6), len(src))
    O = a[src] + w[:, 1:2] * e1[src] + w[:, 2:3] * e2[src]
    D = n[src] + 1e-3 * rng.standard_normal((len(src), 3))
    D /= np.linalg.norm(D, axis=1)[:, None]
    size = float(np.linalg.norm(P.max(0) - P.min(0)))
    is_open = np.isin(F, list(openings))
    is_slip = np.isin(F, list(slip))
    found = {}
    step = max(1, int(4e5 / len(F)))
    for i in range(0, len(src), step):
        o, d = O[i:i + step, None, :], D[i:i + step, None, :]
        h = np.cross(d, e2[None])
        det = (e1[None] * h).sum(-1)
        with np.errstate(divide="ignore", invalid="ignore"):
            s = o - a[None]
            u = (s * h).sum(-1) / det
            q = np.cross(s, e1[None])
            v = (d * q).sum(-1) / det
            t = (e2[None] * q).sum(-1) / det
        hit = (np.abs(det) > 1e-14 * ln[None]) & (u >= 0) & (v >= 0) & (u + v <= 1) & (np.abs(t) > 1e-7 * size)
        for k in range(len(hit)):
            j = np.nonzero(hit[k])[0]
            tj = t[k, j]
            ahead, back = tj > 0, tj < 0
            odd = (ahead.sum() % 2 == 1, back.sum() % 2 == 1)
            if odd[0] == odd[1]:
                continue                                # through an edge after all, or an open surface: no answer
            side = ahead if odd[0] == inside else back
            if not side.any():
                continue
            m = j[side][np.argmin(np.abs(tj[side]))]
            dist = abs(float(t[k, m]))
            if is_open[m] or abs(float(np.dot(n[src[i + k]], n[m]))) < 0.5:
                continue
            at = O[i + k] + 0.5 * float(t[k, m]) * D[i + k]
            found.setdefault(int(F[src[i + k]]), []).append((dist * (2.0 if is_slip[m] else 1.0), at))
    out = {}
    for f, g in found.items():
        g.sort(key=lambda e: e[0])
        out[f] = (g[int(0.1 * (len(g) - 1))][0], [float(c) for c in g[int(0.1 * (len(g) - 1))][1]])
    return out


def narrow(gaps: dict, cell_mm: float, wanted: float, areas: dict, room: float) -> dict:
    """Which walls need smaller cells than the rest: {level: {"faces": [...], "dist_mm": reach}}, cells 2^level times smaller
    along these walls so that at least `wanted` of them fit across. room: cells still allowed; when the smaller cells need
    more, the finest level is given up first. The second value is the number of cells they add (estimate)."""
    top = MAX_LOCAL_LEVEL
    while top > 0:
        lev, extra = {}, 0.0
        for f, (g, _at) in gaps.items():
            have = g / cell_mm
            if have >= wanted * 0.95:
                continue
            k = min(top, max(1, math.ceil(math.log2(wanted / have) - 0.07)))
            e = lev.setdefault(k, {"faces": [], "dist_mm": 0.0})
            e["faces"].append(int(f))
            e["dist_mm"] = max(e["dist_mm"], 0.6 * g)
        for k, e in lev.items():
            extra += sum(areas.get(f, 0.0) for f in e["faces"]) * e["dist_mm"] * (8 ** k - 1) / cell_mm ** 3
        if extra <= room or not lev:
            return lev, extra
        top -= 1
    return {}, 0.0


# ---------------------------------------------------------------------------------------------------- after the run
def _text(workdir, name):
    try:
        with open(os.path.join(workdir, name), encoding="utf-8", errors="replace") as fh:
            return fh.read()
    except OSError:
        return ""


def yplus(workdir) -> dict:
    """{patch: (min, max, average)} of y+ at the first cell of the walls, from the run's log; {} for laminar runs."""
    out = {}
    for m in re.finditer(r"patch (\S+) y\+ : min = ([-0-9.eE+]+), max = ([-0-9.eE+]+), average = ([-0-9.eE+]+)",
                         _text(workdir, "log.yplus") or _text(workdir, "log.solve")):
        out[m.group(1)] = tuple(float(m.group(k)) for k in (2, 3, 4))
    return out


def layers_made(workdir) -> dict:
    """{patch: (average number of layers, thickness made in % of the thickness asked for)}, the last table snappyHexMesh wrote:
    patch, faces, layers, thickness [m], [%]; v2412 has the layers twice, asked for and made. (The table of what was asked for,
    further up, has "avg thickness" in its head; its numbers were taken for the made ones for some hours of 2026-12-25.)"""
    table = _text(workdir, "log.snappy").rpartition("overall thickness")
    out = {}
    for line in table[2].splitlines()[1:] if table[1] else []:
        w = line.split()
        if not w and out:
            break
        if len(w) in (5, 6) and w[1].isdigit():
            out[w[0]] = (float(w[-3]), float(w[-1]))
    return out


def mesh_volume_mm3(workdir) -> float:
    m = re.search(r"Total volume = ([\d.eE+-]+?)\.?\s", _text(workdir, "log.check"))
    return float(m.group(1)) * 1e9 if m else float("nan")


def gap_speeds(workdir) -> list:
    """Speed (m/s) at the halfway points of the narrow passages, in the order of the plan's gap_points."""
    fs = glob.glob(os.path.join(workdir, "postProcessing", "gap_speed", "*", "U"))
    if not fs:
        return []
    with open(max(fs, key=os.path.getmtime), encoding="utf-8", errors="replace") as fh:
        rows = [l for l in fh.read().splitlines() if l.strip() and not l.startswith("#")]
    if not rows:
        return []
    out = []
    for v in re.findall(r"\(([^()]*)\)", rows[-1]):
        c = [float(x) for x in v.split()]
        # a point that no cell holds is written as -1e300: no speed there
        out.append(math.sqrt(sum(x * x for x in c)) if max(abs(x) for x in c) < 1e30 else 0.0)
    return out


def run_notes(study, plan, workdir) -> list:
    """What the finished run says about itself."""
    if _gas(study):
        from . import gas_notes
        out = gas_notes.run_notes(study, plan, workdir)
    else:
        out = balance.warnings(study, balance.read(study, workdir))
    vol, cad = mesh_volume_mm3(workdir), float(plan.get("volume_mm3") or 0.0)
    if cad > 0 and vol == vol and abs(vol / cad - 1) > 0.03:
        out.append(f"The mesh holds {vol / cad * 100:.1f} % of the fluid volume of the CAD model: "
                   + ("passages narrower than the cells were left out. " if vol < cad else "it bulges over the walls. ")
                   + "Use a higher mesh level before you rely on these numbers.")
    if plan.get("regime") == "turbulent":
        yp = {k: v for k, v in yplus(workdir).items() if v[2] > 0}
        if yp:
            lo, hi = min(v[2] for v in yp.values()), max(v[2] for v in yp.values())
            if lo < YPLUS[0]:
                out.append(f"The first cell at the walls is too thin for the turbulence model's wall law (y+ {lo:.0f} on average, it "
                           f"needs {YPLUS[0]:.0f} to {YPLUS[1]:.0f}): friction and pressure drop can be 10 % or more off. Use a "
                           "coarser mesh, or no wall layers.")
            elif hi > YPLUS[1]:
                out.append(f"The first cell at the walls is too thick for the turbulence model's wall law (y+ {hi:.0f} on average, it "
                           f"needs {YPLUS[0]:.0f} to {YPLUS[1]:.0f}): friction is not resolved well. Use a higher mesh level.")
    elif plan.get("regime") == "laminar" and study.type == "internal":
        fl, worst = study.fluid_obj(), (0.0, None, 0.0)
        for (x, y, z, g), sp in zip(plan.get("gap_points") or [], gap_speeds(workdir)):
            # the speed halfway across is 1.5 (slot) to 2 times (bore) the mean; a bore's width is its diameter: the lower
            # estimate of both, so what is reported is turbulent in any case
            mu = fl.apparent_viscosity(4.0 * sp / (g * 1e-3)) if sp > 0 else fl.viscosity
            r = fl.density * 0.5 * sp * g * 1e-3 / mu
            if r > worst[0]:
                worst = (r, (x, y, z), g)
        if worst[0] > RE_LAMINAR and float(plan.get("Re") or 0.0) < RE_LAMINAR and study.solve.turbulence != "laminar":
            x, y, z = worst[1]
            out.append(f"The flow is laminar at the inlet but not in the narrow passage near x {x:.4g}, y {y:.4g}, z {z:.4g} (Reynolds "
                       f"number about {worst[0]:,.0f} there): solved as laminar, its pressure drop is not reliable. Set Flow type to "
                       "'Turbulent' (Calculation Control) and compare.")
    n = int(getattr(study.mesh, "boundary_layers", 0) or 0)
    if n:
        made = {k: v for k, v in layers_made(workdir).items() if k in (plan.get("wall_patches") or list(layers_made(workdir)))}
        got = min((v[0] for v in made.values()), default=0.0)
        if got < 0.9 * n:
            out.append(f"Wall layers: {n} were asked for, the mesher made {got:.1f} on average (it leaves them out where cells would "
                       "become too distorted). The wall is resolved less finely than the setting suggests.")
    return out


# ---------------------------------------------------------------------------------------------------- kept with the results
def _plain(v):
    if isinstance(v, np.generic):
        return v.item()
    if isinstance(v, (list, tuple)):
        return [_plain(x) for x in v]
    return v


def save_plan(plan, workdir):
    """Before the run: what write_notes needs of the plan once the run has finished (written into the study's folder)."""
    keep = ("Re", "U", "regime", "volume_mm3", "cell_mm", "gap_mm", "gap_at", "gap_cells", "gap_points", "lref_m", "cautions",
            "wall_patches", "geo_notes")
    try:
        with open(os.path.join(workdir, NOTES), "w", encoding="utf-8") as fh:
            json.dump({"plan": {k: _plain(plan[k]) for k in keep if k in plan}, "notes": None}, fh)
    except OSError:
        pass


def write_notes(study, workdir):
    """After a finished run: cautions of the set-up and what the run's files show, kept beside the results. Never an error:
    the results stand without them."""
    p = os.path.join(workdir, NOTES)
    try:
        with open(p, encoding="utf-8") as fh:
            d = json.load(fh)
        d["notes"] = list(d["plan"].get("cautions") or [])
        try:
            d["notes"] += run_notes(study, d["plan"], workdir)
        except Exception as e:  # noqa: BLE001 - (one unreadable file took every caution with it)
            d["notes"].append(f"The files of this run could not be read for the usual checks ({type(e).__name__}).")
        with open(p, "w", encoding="utf-8") as fh:
            json.dump(d, fh)
        return d["notes"]
    except Exception:  # noqa: BLE001 - a missing or unreadable log: no notes
        return []


def read_notes(workdir) -> list:
    try:
        with open(os.path.join(workdir, NOTES), encoding="utf-8") as fh:
            return [str(s) for s in (json.load(fh).get("notes") or [])]
    except (OSError, ValueError, AttributeError):
        return []
