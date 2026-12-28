"""The compressible-gas half of the OpenFOAM / SU2 cross-check (crosscheck.py calls it for gas studies).

of_goals(study, res, plan), su2_goals(study, workdir, plan)
    the results a gas study is judged by, under the same names for both solvers: at the openings of a duct the pressure
    drop, mass flows, Mach number, pressure, temperature and total pressure and the force on the walls; around a part the
    drag, its two halves (faces that meet the flow, faces that look away from it) and the lift; with friction the friction
    force. Until 2026-12-25 only the inlet's mass flow, the outlet's Mach number, the drag and a given outlet pressure
    were compared, and lift, wall force and outlet pressure stood in the window under VERIFIED without a second value.
su2_moving(study, workdir, plan)
    how much SU2's results still changed at the end of its run. SU2 stops a gas run on the residual of the density, a
    target the shipped nozzle example never reaches: it stood still to six digits and was called unfinished, while a gas
    with friction ran a fixed number of iterations and nothing looked at whether its friction had settled - it had not on
    the flat plate (both found 2026-12-25). SU2's results are now held to the rule OpenFOAM's are held to: over the last
    tenth of the run they may change by no more than the study's own goal tolerance.
"""
from __future__ import annotations

import json
import os

import numpy as np

from .crosscheck import Val, _drag_lift, _inflow_given

FRONT, REAR = "Drag on the faces that meet the flow (N)", "Drag on the faces behind (N)"
FRICTION, FORCE = "Friction force on the walls (N)", "Force on the walls (N)"


def _openings(study, p, q, mach, t, pt) -> dict:
    """The results at the openings of a duct. p, q, mach, t, pt: value of opening i (Pa absolute, kg/s out positive, -, K,
    Pa absolute)."""
    from flowstudio import gas as fgas
    ops = [(i, b.kind, b.name or f"BC {i + 1}") for i, b in enumerate(study.boundaries) if b.kind != "slip_wall"]
    ins, outs = [o for o in ops if o[1].startswith("inlet")], [o for o in ops if not o[1].startswith("inlet")]
    if not ins or not outs:
        return {}
    # A pressure difference counts against the dynamic pressure where the gas is slow, against the pressure itself where it
    # is fast: a duct without a loss has a drop of rounding errors, and a slow gas a drop of a few Pa on top of 1 bar.
    head = max(0.5 * fgas.state(study)["gamma"] * p(i) * mach(i) ** 2 for i, *_ in ops)
    level = float(np.mean([p(i) for i, *_ in ops]))
    out = {"Pressure drop (Pa)": Val(np.mean([p(i) for i, *_ in ins]) - np.mean([p(i) for i, *_ in outs]),
                                     scale=min(head, level)),
           "Inlet mass flow (kg/s)": Val(-sum(q(i) for i, *_ in ins), given=_inflow_given(study))}
    total = sum(abs(q(i)) for i, *_ in ops) / 2
    for i, kind, name in outs:
        who = "Outlet" if len(outs) == 1 else name
        if len(outs) > 1:
            out[f"Flow through {name} (kg/s)"] = Val(q(i), scale=total)
        out[f"{who} Mach number"] = Val(mach(i))
        # (a pressure given at the outlet is the pressure there only while the gas leaves slower than sound)
        out[f"{who} pressure (Pa abs)"] = Val(p(i), given=kind == "outlet_pressure" and mach(i) < 1.0)
        out[f"{who} temperature (K)"] = Val(t(i))
        out[f"{who} total pressure (Pa abs)"] = Val(pt(i))
    return out


def _external(study, plan, force) -> dict:
    """Drag, its coefficient and the lift of a force vector (N). A lift near zero is a part of the drag, not of nothing."""
    from flowstudio import gas as fgas
    drag, lift = _drag_lift(study, force)
    out = {"Drag force (N)": Val(drag)}
    if plan and plan.get("Aref_mm2"):
        q = 0.5 * fgas.state(study)["rho"] * study.external.speed ** 2
        out["Drag coefficient"] = Val(drag / (q * plan["Aref_mm2"] * 1e-6))
    if lift is not None:
        out["Lift force (N)"] = Val(lift, scale=abs(drag))
    return out


def _wall_force(force, ops) -> Val:
    """The force on the walls with its direction. ops: [(pressure, area)] of the openings: a symmetric duct feels nothing,
    and what is left of the pressures then is compared with 2 % of what stands on its openings, not with nothing."""
    return Val(np.linalg.norm(force), vec=np.asarray(force, float), scale=0.02 * sum(abs(p * a) for p, a in ops))


# ------------------------------------------------------------------------------------------------- OpenFOAM
def of_goals(study, res, plan) -> dict:
    f = res.forces()
    if study.type == "external":
        parts = [x["total"] for x in (f, res.forces("forces_ideal")) if x is not None]
        out = _external(study, plan, np.sum(parts, axis=0)) if parts else {}
        split = res.drag_split()
    else:
        pt = lambda i: res.patch_average(f"bc{i}", "p_total")      # noqa: E731
        out = _openings(study, lambda i: res.patch_pressure(f"bc{i}"), lambda i: res.flow_rate(f"bc{i}"),
                        lambda i: res.patch_average(f"bc{i}", "Ma"), lambda i: res.patch_average(f"bc{i}", "T"), pt)
        split = None
        if f is not None:
            ops = [(res.patch_pressure(f"bc{i}"), res.patch_area(f"bc{i}")) for i, b in enumerate(study.boundaries)
                   if b.kind != "slip_wall"]
            out[FORCE] = _wall_force(f["total"], ops)
    if split:
        out[FRONT], out[REAR] = Val(split[0]), Val(split[1])
    if getattr(study.gas, "viscous", False) and f is not None:
        out[FRICTION] = Val(np.linalg.norm(f["viscous"]), vec=f["viscous"])
    return out


# ------------------------------------------------------------------------------------------------- SU2
def _su2_row(study, workdir, h, plan) -> dict:
    """The compared results out of one row of SU2's history (surface averages by area, forces from the reference pressure)."""
    try:
        f = np.array([h[f"CF{c}"] for c in "xyz"]) * h["RefForce"]
        if study.type == "external":
            return _external(study, plan, f)
        at = lambda name, i: h[f"Avg_{name}(bc{i})"]               # noqa: E731
        return _su2_duct(study, workdir, f, at)
    except KeyError:                       # a value this history has not: nothing of it is compared
        return {}


def _su2_duct(study, workdir, f, at) -> dict:
    from flowstudio import gas as fgas
    # SU2 counts what enters as positive
    out = _openings(study, lambda i: at("Press", i), lambda i: -at("Massflow", i), lambda i: at("Mach", i),
                    lambda i: at("Temp", i), lambda i: at("TotalPress", i))
    try:
        with open(os.path.join(workdir, "openings.json"), encoding="utf-8") as fh:
            faces = json.load(fh)
    except (OSError, ValueError):
        return out                         # (a run made before 2026-12-25)
    # SU2 counts its forces from the reference pressure, the window's are of the absolute pressure: the difference is the
    # reference pressure on the walls' own area, which is minus that of all the other faces (closed volume)
    walls = -np.sum([o["out_m2"] for o in faces.values()], axis=0)
    ops = [(at("Press", i), faces[f"bc{i}"]["area_m2"]) for i, b in enumerate(study.boundaries) if b.kind != "slip_wall"]
    out[FORCE] = _wall_force(f + fgas.state(study)["p"] * walls, ops)
    return out


def su2_goals(study, workdir, plan) -> dict:
    from . import su2
    from ...core.vtk_safe import off_thread           # (VTK reading: not in a worker thread, 2026-12-13)
    h, _it = su2.history(workdir)
    out = _su2_row(study, workdir, h, plan)
    if study.type == "external":
        split = off_thread(su2.drag_split, workdir, study)
        # (the split comes from another file than the drag: it is used only when the two agree, whatever way the faces of the
        # file are turned)
        drag = out.get("Drag force (N)")
        if split and drag is not None and not study.gas.viscous and abs(sum(split) - drag) < 0.02 * abs(drag):
            out[FRONT], out[REAR] = Val(split[0]), Val(split[1])
    if getattr(study.gas, "viscous", False):
        ff = off_thread(su2.friction_force, workdir, study)
        if ff is not None:
            out[FRICTION] = Val(np.linalg.norm(ff), vec=ff)
    return out


def _change(goals) -> tuple:
    """(largest change over a list of goal dicts, as a part of the size it is compared by; the name of that goal)."""
    worst, what = 0.0, ""
    for k, last in goals[-1].items():
        v = [g[k] for g in goals if k in g]
        if last.given or len(v) < 2:
            continue
        ref = max(abs(last), last.scale, 1e-300)
        d = (max(np.linalg.norm(x.vec - last.vec) for x in v) if last.vec is not None else max(v) - min(v)) / ref
        if d > worst:
            worst, what = float(d), k
    return worst, what


def su2_moving(study, workdir, plan=None) -> tuple:
    """(largest change of SU2's results over the last tenth of its run, which one, iterations done). (0, "", n) when the run
    ended on its own residual target, (None, "", 0) without a history."""
    from . import su2
    from ...core.vtk_safe import off_thread
    try:
        with open(os.path.join(workdir, "su2.cfg")) as fh:
            cfg = dict([x.strip() for x in ln.split("=", 1)] for ln in fh if "=" in ln and not ln.startswith("%"))
        names, a = su2.history_table(workdir)
        n, limit = len(a), int(cfg["ITER"])
    except (OSError, KeyError, ValueError, IndexError):
        return None, "", 0
    if n < limit - 1:                      # it stopped by itself: the residual target was reached
        return 0.0, "", n
    tail = a[-max(int(0.1 * n), min(30, n)):]
    rows = tail[np.unique(np.linspace(0, len(tail) - 1, 40).astype(int))]
    worst, what = _change([_su2_row(study, workdir, dict(zip(names, r)), plan) for r in rows])
    if getattr(study.gas, "viscous", False):       # SU2's history has no friction: from its wall files, an eighth of the run apart
        ff = [off_thread(su2.friction_force, workdir, study, p) for _i, p in su2.surface_files(workdir)[-2:]]
        if len(ff) < 2 or any(f is None for f in ff):
            return float("nan"), FRICTION, n       # (nobody can tell: that is no agreement either)
        d = float(np.linalg.norm(ff[1] - ff[0])) / max(float(np.linalg.norm(ff[1])), 1e-300)
        worst, what = (d, FRICTION) if d > worst else (worst, what)
    return worst, what, n


def unfinished(study, workdir) -> str:
    """Why the agreement with this SU2 run does not count ('' = it does)."""
    d, what, n = su2_moving(study, workdir)
    if d is None or d <= study.solve.goal_tolerance:
        return ""
    if d != d:
        return f"SU2 left no record of its {what.split(' (')[0].lower()}, so it cannot be seen whether that had settled."
    return f"SU2's results were still changing when it reached its limit of {n} iterations ({what.split(' (')[0]}: {d * 100:.2g} %)."
