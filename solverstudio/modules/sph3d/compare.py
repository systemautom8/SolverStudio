"""Cross-check of the two SPH engines of a 3-D free-surface study (model.py).

Compared (each engine's own frames, interpolated to common times):
  * every floating body: its centre's mean position over the last 20 % of the run;
  * every moving body: its centre over the whole run against the motion given (both engines must follow it);
  * the water: the height of its centre of mass at the end, and its largest height reached (splash) - informative.
Tolerances follow the particle spacing (the resolution of both engines): floating bodies 1.5 dp between the engines,
moving bodies 0.1 dp from the motion given, the water's centre 1 dp.
"""
from __future__ import annotations

import numpy as np

from .model import Sph3dStudy


def body_centre(st, tess, tag):
    from .geom import body_tris, mass_props
    return mass_props(body_tris(tess, tag), 1000.0)[1] * 1e3            # mm


def outputs(st: Sph3dStudy, tess, r):
    """{label: (value, tolerance mm or None)} of one engine's result."""
    out = {}
    t = np.asarray(r["t"])
    tail = t >= t[-1] - 0.2 * (t[-1] - t[0]) if len(t) > 1 else np.ones(len(t), bool)
    for tag, (R, tr) in (r.get("poses") or {}).items():
        role = st.role(tag)
        c0 = body_centre(st, tess, tag)
        c = np.einsum("nij,j->ni", R, c0) + tr
        if role.role == "floating":
            m = c[tail].mean(0)
            for ax, v in zip("xyz", m):
                out[f"body {tag} (floating): centre {ax}, mean of the last 20 % (mm)"] = (float(v), 1.5 * st.dp)
    if r["fluid"]:
        F = np.asarray(r["fluid"][-1], float) * 1e3
        out["water: centre of mass height at the end (mm)"] = (float(F[:, 2].mean()), 1.0 * st.dp)
        top = max(float(np.asarray(f)[:, 2].max()) for f in r["fluid"]) * 1e3
        out["water: highest point reached (mm)"] = (top, None)
    return out


def motion_error(st, tess, r):
    """Largest distance (mm) of every moving body's centre from the motion given, over the run - each engine must
    follow the motion it was given (a check of the set-up, not of the physics)."""
    from .splish3d import motion_at
    worst = 0.0
    for tag, (R, tr) in (r.get("poses") or {}).items():
        role = st.role(tag)
        if role.role != "moving":
            continue
        c0 = body_centre(st, tess, tag)
        for k, tt in enumerate(np.asarray(r["t"])):
            Rm, d = motion_at(dict(motion=role.motion, velocity=role.velocity, rpm=role.rpm, axis_point=role.axis_point,
                                   axis_dir=role.axis_dir, amplitude=role.amplitude, frequency=role.frequency,
                                   direction=role.direction), float(tt))
            want = Rm @ (c0 * 1e-3) + d
            got = R[k] @ c0 + tr[k]
            worst = max(worst, float(np.linalg.norm(got - want * 1e3)))
    return worst


def verdict(st: Sph3dStudy, tess, results):
    """(status, rows [(label, [values], spread mm, tol mm)], notes). status: verified | disagree | single | error."""
    from ...core.agree import spread
    ok = [r for r in results if r is not None]
    notes = []
    if not ok:
        return "error", [], ["No engine gave a result."]
    for r in ok:
        e = motion_error(st, tess, r)
        if e > 0.1 * st.dp + 1e-6 and any(st.role(t).role == "moving" for t in r.get("poses", {})):
            notes.append(f"{r['engine']}: a moving body is {e:.3g} mm off the motion given (limit {0.1 * st.dp:g} mm).")
    outs = [outputs(st, tess, r) for r in ok]
    keys = list(dict.fromkeys(k for o in outs for k in o))
    rows, within = [], True
    for k in keys:
        vals = [o.get(k, (None, None))[0] for o in outs]
        tol = next((o[k][1] for o in outs if k in o), None)
        v = [x for x in vals if x is not None]
        sp = spread(v, 1.0) if len(v) >= 2 else None
        if sp is not None and tol is not None and not sp <= tol:
            within = False
        rows.append((k, vals, sp, tol))
    if len(ok) < 2:
        status = "single"
    elif notes or not within:
        status = "disagree"
    else:
        status = "verified"
    return status, rows, notes
