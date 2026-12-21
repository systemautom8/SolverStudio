"""Second-solver cross-check for FlowStudio studies (OpenFOAM vs SU2).

compare(study, of_results, su2_dir, plan) -> (status, rows, worst, note)
status: "verified" | "disagree" | "unsupported"
"""
from __future__ import annotations

import os

import numpy as np

TOL = 0.05     # CFD agreement tolerance (5 %): two different discretisations on different meshes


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
    from .su2 import history
    h, _ = history(workdir)
    out = {}
    if study.type == "external" and _gas(study):
        if "CD" in h:
            out["Drag coefficient"] = h["CD"]
            if plan and plan.get("Aref_mm2"):
                from flowstudio import gas as fgas
                s = fgas.state(study)
                q = 0.5 * s["rho"] * study.external.speed ** 2
                out["Drag force (N)"] = h["CD"] * q * plan["Aref_mm2"] * 1e-6
    elif study.type == "external":
        if "CD" in h and "RefForce" in h:
            out["Drag force (N)"] = h["CD"] * h["RefForce"]
            out["Drag coefficient"] = h["CD"]
    else:
        pin = [h.get(f"Avg_Press(bc{i})") for i, b in enumerate(study.boundaries) if b.kind.startswith("inlet")]
        pout = [h.get(f"Avg_Press(bc{i})") for i, b in enumerate(study.boundaries) if b.kind == "outlet_pressure"]
        if pin and pout and None not in pin + pout:
            out["Pressure drop (Pa)"] = float(np.mean(pin) - np.mean(pout))
        q = [abs(h.get(f"Avg_Massflow(bc{i})", np.nan)) for i, b in enumerate(study.boundaries)
             if b.kind.startswith("inlet")]
        if q:
            out["Inlet mass flow (kg/s)"] = float(np.nansum(q))
        if _gas(study):
            m = [h.get(f"Avg_Mach(bc{i})") for i, b in enumerate(study.boundaries) if b.kind.startswith("outlet")]
            if m and None not in m:
                out["Outlet Mach number"] = float(np.mean(m))
    if _gas(study) and getattr(study.gas, "viscous", False):
        from .su2 import friction_force
        from ...core.vtk_safe import off_thread           # (VTK reading: not in a worker thread, 2026-12-13)
        ff = off_thread(friction_force, workdir, study)
        if ff is not None:
            out["Friction force on the walls (N)"] = float(np.linalg.norm(ff))
    return out


def of_goals(study, res, plan):
    g = {n: v for n, v, u in res.goal_table(plan)}
    out = {}
    if study.type == "external":
        if "Drag force" in g:
            out["Drag force (N)"] = g["Drag force"]
        if "Drag coefficient Cd (frontal area)" in g:
            out["Drag coefficient"] = g["Drag coefficient Cd (frontal area)"]
    else:
        if "Pressure drop (inlets - outlets, static)" in g:
            out["Pressure drop (Pa)"] = g["Pressure drop (inlets - outlets, static)"]
        # per patch (bc<i>), not by label: two inlets with the same (default) name counted once, an unnamed one not
        # at all (found 2026-12-13)
        gas = _gas(study)
        mf = [abs(res.flow_rate(f"bc{i}")) * (1.0 if gas else res.rho) for i, b in enumerate(study.boundaries)
              if b.kind.startswith("inlet")]
        if mf:
            out["Inlet mass flow (kg/s)"] = float(sum(mf))
        if gas:
            m = [res.patch_average(f"bc{i}", "Ma") for i, b in enumerate(study.boundaries) if b.kind.startswith("outlet")]
            if m and all(np.isfinite(m)):
                out["Outlet Mach number"] = float(np.mean(m))
    if _gas(study) and getattr(study.gas, "viscous", False):
        f = res.forces()
        if f is not None and "viscous" in f:
            out["Friction force on the walls (N)"] = float(np.linalg.norm(f["viscous"]))
    return out


from ...core.agree import spread as _spread  # noqa: E402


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
    """Why the agreement of the two runs does not count ('' = it does)."""
    why = []
    if getattr(of_res, "unsettled", ""):
        why.append("OpenFOAM stopped before its results had settled")
    lim = su2_at_limit(su2_dir)
    if lim:
        why.append(f"SU2 stopped at its limit of {lim} iterations before it had converged")
    return "; ".join(why)


def compare(study, of_res, su2_dir, plan):
    a = of_goals(study, of_res, plan)
    b = su2_goals(study, su2_dir, plan)
    rows, worst = [], 0.0
    for k in sorted(set(a) | set(b)):
        va, vb = a.get(k), b.get(k)
        sp = None
        if va is not None and vb is not None:
            sp = _spread([va, vb], max(abs(va), abs(vb), 1e-300))
            worst = max(worst, sp)
        rows.append((k, va, vb, sp))
    # verified only on values BOTH solvers computed (found 2026-12-13: rows with one side only left worst at 0 and
    # gave 'verified' with nothing compared); none in common -> not cross-checked
    paired = [r for r in rows if r[3] is not None]
    status = ("verified" if worst <= TOL else "disagree") if paired else "unsupported"
    if status == "verified" and unfinished(of_res, su2_dir):
        # two runs that stopped before they settled can agree by chance (found 2026-12-21: shown as VERIFIED)
        status = "unconverged"
    return status, rows, worst
