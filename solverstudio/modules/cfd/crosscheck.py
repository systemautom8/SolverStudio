"""Second-solver cross-check for FlowStudio studies (OpenFOAM vs SU2).

compare(study, of_results, su2_dir, plan) -> (status, rows, worst)
status: "verified"     every compared result agrees within TOL and nothing speaks against counting that
        "unconverged"  they agree, but it does not count: unfinished() says why and what to do
        "disagree"     at least one compared result differs by more
        "unsupported"  no result that both solvers computed
rows: (result, OpenFOAM, SU2, difference). The difference is None where only one solver gives the value, and for a value
the user has set in both (the flow through a liquid's inlet): agreeing on what was typed in proves nothing. Until
2026-12-25 it counted, the pressure drop stood for all openings together, and the force on the walls, the division of the
flow between several outlets and the lift were not compared: a study could be VERIFIED with 20 % of the flow in the wrong
branch.
"""
from __future__ import annotations

import json
import os

import numpy as np

TOL = 0.05     # CFD agreement tolerance (5 %): two different discretisations on different meshes


class Val(float):
    """A result to compare. scale: a difference is measured against at least this much (a lift near zero: the drag; the
    flow through one of several outlets: all of it). vec: a force, compared with its direction. given: the user set it in
    both."""
    def __new__(cls, x, scale=0.0, vec=None, given=False):
        v = float.__new__(cls, x)
        v.scale, v.vec, v.given = abs(float(scale)), vec, given
        return v


def supported(study):
    fl = study.fluid_obj()
    if _gas(study):
        bad = [b.kind for b in study.boundaries if b.kind not in (
            "inlet_velocity", "inlet_total", "outlet_pressure", "outlet_supersonic", "slip_wall")]
        return (False, "boundary type not available in SU2") if bad else (True, "")
    if not fl.newtonian:
        return False, "SU2 has no non-Newtonian viscosity models"
    if any(b.kind not in ("inlet_velocity", "inlet_volume_flow", "inlet_mass_flow", "outlet_pressure", "slip_wall")
           for b in study.boundaries):
        return False, "boundary type not available in SU2"
    return True, ""


def _gas(study):
    return getattr(study, "gas", None) is not None and study.gas.enabled


def su2_goals(study, workdir, plan=None):
    if study is not None and _gas(study):
        from . import gas_check
        return gas_check.su2_goals(study, workdir, plan)
    from .su2 import history
    h, _ = history(workdir)
    out = {}
    if study.type == "external":
        if "CFx" in h and "RefForce" in h:
            # from the force's components: SU2 forms CD with atan(z / x) and atan(y / x) of the free stream
            # (CConfig.cpp), which is the same for +X and -X, so a flow along -X came out with a negative drag (found
            # 2026-12-25)
            f = np.array([h["CFx"], h["CFy"], h["CFz"]]) * h["RefForce"]
            out.update(_external(study, plan, *_drag_lift(study, f)))
    else:
        pin = [h.get(f"Avg_Press(bc{i})") for i, b in enumerate(study.boundaries) if b.kind.startswith("inlet")]
        pout = [h.get(f"Avg_Press(bc{i})") for i, b in enumerate(study.boundaries) if b.kind == "outlet_pressure"]
        if pin and pout and None not in pin + pout:
            out["Pressure drop (Pa)"] = float(np.mean(pin) - np.mean(pout))
        q = [abs(h.get(f"Avg_Massflow(bc{i})", np.nan)) for i, b in enumerate(study.boundaries)
             if b.kind.startswith("inlet")]
        if q:
            out["Inlet mass flow (kg/s)"] = Val(np.nansum(q), given=_inflow_given(study))
        # SU2 counts what enters as positive
        out.update(_openings(study, lambda i: h.get(f"Avg_Press(bc{i})"),
                             lambda i: -h.get(f"Avg_Massflow(bc{i})", np.nan), out.get("Pressure drop (Pa)", 0.0)))
        f = su2_wall_force(study, workdir, h)
        if f is not None:
            out["Force on the walls (N)"] = Val(np.linalg.norm(f), vec=f)
    return out


def _drag_lift(study, f):
    """(drag, lift) of a force vector in the study's own directions."""
    d = np.asarray(study.external.direction, float)
    d = d / np.linalg.norm(d)
    up = np.asarray(study.external.lift_direction, float)
    up = up - np.dot(up, d) * d
    n = np.linalg.norm(up)
    return float(np.dot(f, d)), (float(np.dot(f, up / n)) if n > 0 else None)


def _external(study, plan, drag, lift):
    out = {"Drag force (N)": drag}
    if plan and plan.get("Aref_mm2"):
        rho = study.fluid_obj().density
        out["Drag coefficient"] = drag / (0.5 * rho * study.external.speed ** 2 * plan["Aref_mm2"] * 1e-6)
    if lift is not None:
        out["Lift force (N)"] = Val(lift, scale=abs(drag))   # (no lift by symmetry: a part of the drag, not of nothing)
    return out


def _inflow_given(study):
    """The user sets how much flows in: every inlet of a liquid; of a gas the supersonic ones, not a total pressure."""
    return all(b.kind != "inlet_total" for b in study.boundaries)


def _openings(study, pressure, flow, drop) -> dict:
    """What the user did not set at the openings of a liquid study: the flow through each static-pressure opening when
    there are several (out positive, kg/s), and the pressure at each inlet when there are several and at every opening
    with a set outflow. pressure / flow: value of opening i or None."""
    out = {}
    st = list(enumerate(study.boundaries))
    name = lambda i, b: b.name or f"BC {i + 1}"      # noqa: E731
    free = [(i, b) for i, b in st if b.kind == "outlet_pressure"]
    if len(free) > 1:
        q = {i: flow(i) for i, _b in free}
        total = max(sum(abs(v) for v in q.values() if v is not None and np.isfinite(v)), 1e-300)
        out.update({f"Flow through {name(i, b)} (kg/s)": Val(q[i], scale=total) for i, b in free if q[i] is not None})
    ins = [(i, b) for i, b in st if b.kind.startswith("inlet")]
    for i, b in (ins if len(ins) > 1 else []) + [(i, b) for i, b in st if b.kind == "outlet_volume_flow"]:
        p = pressure(i)
        if p is not None:
            out[f"Pressure at {name(i, b)} (Pa)"] = Val(p, scale=abs(drop))
    return out


def su2_wall_force(study, workdir, h):
    """Force of a liquid on all walls together (N) from what enters and leaves in SU2's solution: pressure and momentum
    at its openings (openings.json, written with the set-up by su2.write_cfg); None for a run without that file.
    SU2's own sum over the walls is no measure of it: on tetrahedra its friction at the wall is too low - 14 % at 0.6 mm
    cells and 8 % at 0.4 mm in the pipe of tests/bench_su2.py, 24 % in the pipe example, against the pressure drop and
    the momentum of the very same runs (measured 2026-12-25)."""
    try:
        with open(os.path.join(workdir, "openings.json"), encoding="utf-8") as fh:
            ops = json.load(fh)
        rho, f = study.fluid_obj().density, np.zeros(3)
        for name, o in ops.items():
            push = h[f"Avg_Press({name})"] + rho * h[f"Uniformity({name})"] ** 2
            f -= push * o["area_m2"] * np.asarray(o["normal"])
        return f
    except (OSError, ValueError, KeyError, AttributeError):
        return None


def of_goals(study, res, plan):
    if study is not None and _gas(study):
        from . import gas_check
        return gas_check.of_goals(study, res, plan)
    g = {n: v for n, v, u in res.goal_table(plan)}
    out = {}
    if study.type == "external":
        if "Drag force" in g:
            out["Drag force (N)"] = g["Drag force"]
            if "Lift force" in g:
                out["Lift force (N)"] = Val(g["Lift force"], scale=abs(g["Drag force"]))
        cd = next((v for n, v in g.items() if n.startswith("Drag coefficient Cd") and "without" not in n), None)
        if cd is not None:
            out["Drag coefficient"] = cd
    else:
        if "Pressure drop (inlets - outlets, static)" in g:
            out["Pressure drop (Pa)"] = g["Pressure drop (inlets - outlets, static)"]
        # per patch (bc<i>), not by label: two inlets with the same (default) name counted once, an unnamed one not
        # at all (found 2026-12-13)
        mf = [abs(res.flow_rate(f"bc{i}")) * res.rho for i, b in enumerate(study.boundaries)
              if b.kind.startswith("inlet")]
        if mf:
            out["Inlet mass flow (kg/s)"] = Val(sum(mf), given=_inflow_given(study))
        out.update(_openings(study, lambda i: res.patch_pressure(f"bc{i}"), lambda i: res.flow_rate(f"bc{i}") * res.rho,
                             out.get("Pressure drop (Pa)", 0.0)))
        b = res.balance() if hasattr(res, "balance") else None
        if b and b["force"] is not None and not b["small"]:
            out["Force on the walls (N)"] = Val(np.linalg.norm(b["force"]), vec=b["force"])
    return out


from ...core.agree import clean as _clean, spread as _spread  # noqa: E402


def su2_at_limit(workdir):
    """SU2's iteration limit when the run stopped on it before reaching its residual target, else None. (Viscous gas
    runs all its iterations on purpose: its target is out of reach, -30.)"""
    from .su2 import history
    try:
        with open(os.path.join(workdir, "su2.cfg")) as fh:
            cfg = dict(l.split("=", 1) for l in fh.read().splitlines() if "=" in l and not l.startswith("%"))
        cfg = {k.strip(): v.strip() for k, v in cfg.items()}
        limit, target = int(cfg["ITER"]), float(cfg.get("CONV_RESIDUAL_MINVAL", "0"))
        _h, it = history(workdir)
    except (OSError, KeyError, ValueError, IndexError):
        return None
    return limit if target > -20 and it >= limit - 1 else None


def unfinished(of_res, su2_dir) -> str:
    """Why the agreement of the two runs does not count, and what to do ('' = it does)."""
    why = []
    more = " Raise Maximum iterations (Calculation Control) and run again."
    if getattr(of_res, "unsettled", ""):
        why.append("OpenFOAM stopped before its results had settled." + more)
    study = getattr(of_res, "study", None)
    lim = su2_at_limit(su2_dir)
    if study is not None and _gas(study):
        # a gas run is judged by its results, not by its residual (gas_check.su2_moving says why)
        from . import gas_check
        moving = gas_check.unfinished(study, su2_dir)
        if moving:
            why.append(moving + more)
    elif lim:
        why.append(f"SU2 stopped at its limit of {lim} iterations before it had converged. Try a coarser or finer mesh "
                   "level.")
    wd = getattr(of_res, "workdir", None)
    if wd:
        from flowstudio import balance, meshcheck
        # two solvers can agree on a mesh that is too coarse for both: the same study with cells twice as large tells
        m = meshcheck.load(wd)
        if m and m["status"] == "coarse":
            why.append(f"The results still change by {m['worst'] * 100:.2g} % with the cell size, more than the 5 % allowed "
                       "between the solvers. " + meshcheck.advice(m))
        b = of_res.balance() if hasattr(of_res, "balance") else None
        if b and (b["gap"] > balance.GAP or ((b["force_gap"] or 0.0) > balance.GAP and not b["small"])):
            why.append("What enters and leaves does not balance (see the notes)." + more)
    return " ".join(why)


def _apart(a, b) -> float:
    """Difference of two values as a part of the larger one (or of their scale); of two forces with their directions."""
    va, vb = getattr(a, "vec", None), getattr(b, "vec", None)
    ref = max(abs(a), abs(b), getattr(a, "scale", 0.0), getattr(b, "scale", 0.0), 1e-300)
    if va is not None and vb is not None:
        return _spread([0.0, float(np.linalg.norm(np.asarray(va) - np.asarray(vb)))], ref)
    return _spread([a, b], ref)


def compare(study, of_res, su2_dir, plan):
    a = of_goals(study, of_res, plan)
    b = su2_goals(study, su2_dir, plan)
    rows, worst = [], 0.0
    for k in sorted(set(a) | set(b)):
        va, vb = _clean([a.get(k), b.get(k)])          # (no number in either: the result does not exist in this run)
        sp = None
        if va is not None and vb is not None and not (getattr(va, "given", False) or getattr(vb, "given", False)):
            sp = _apart(va, vb)
            worst = max(worst, sp)
        rows.append((k, None if va is None else float(va), None if vb is None else float(vb), sp))
    # verified only on values BOTH solvers computed (found 2026-12-13: rows with one side only left worst at 0 and
    # gave 'verified' with nothing compared); none in common -> not cross-checked
    paired = [r for r in rows if r[3] is not None]
    status = ("verified" if worst <= TOL else "disagree") if paired else "unsupported"
    if status == "verified" and unfinished(of_res, su2_dir):
        # two runs that stopped before they settled can agree by chance (found 2026-12-21: shown as VERIFIED), and so can
        # two on meshes too coarse for either (2026-12-25: a banner said VERIFIED above another that said MESH TOO COARSE)
        status = "unconverged"
    return status, rows, worst
