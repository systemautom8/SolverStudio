"""Cross-check of a 3-D free-surface study (model.py). VERIFIED takes both:

1. Each engine on its own is right wherever the answer is known without a simulation (known.py): how deep a body at rest
   floats and how it leans, the motion of a moving body, the amount of water, the level of still water. The two engines
   err in the same direction at a coarse spacing, so their agreement alone does not show it: until 2026-12-25 a box with
   a draft of 34 / 31 mm instead of 50 mm was called VERIFIED.
2. The engines agree with each other on the state at the end of the run:
   * every floating body: its centre and its tilt, mean of the last 20 % of the run;
   * the water: the height of its centre of mass.
   Tolerances follow the particle spacing (the resolution of both engines): floating bodies 1.5 dp - the centre, and the
   farthest corner by the tilt -, the water's centre 1 dp. For information, not judged: how high and how low a floating
   body's centre came, its turn about the vertical (nothing on still water sets either), the highest point of the water.
"""
from __future__ import annotations

import numpy as np

from . import known
from .model import Sph3dStudy


class Row(tuple):
    """One row of the results table: (label, [value per engine], difference, allowed difference) - the four Run All
    reads - and the answer known without a simulation (exact; None: the engines are only compared with each other)."""

    def __new__(cls, label, values, difference, allowed, exact=None):
        o = super().__new__(cls, (label, values, difference, allowed))
        o.exact = exact
        return o

    @property
    def ok(self):
        return self[2] is None or self[3] is None or bool(self[2] <= self[3])


def body_centre(st, tess, tag):
    from .geom import solid
    return np.asarray(solid(tess, tag, 1000.0)[1]) * 1e3                # mm


def outputs(st: Sph3dStudy, tess, r):
    """{label: (value, tolerance mm or None)} of one engine's result."""
    out = {}
    t, name = np.asarray(r["t"]), known.names(tess)
    tail = t >= t[-1] - 0.2 * (t[-1] - t[0]) if len(t) > 1 else np.ones(len(t), bool)
    for tag, (R, tr) in (r.get("poses") or {}).items():
        role = st.role(tag)
        c0 = body_centre(st, tess, tag)
        c = np.einsum("nij,j->ni", R, c0) + tr
        if role.role == "floating":
            m = c[tail].mean(0)
            for ax, v in zip("xyz", m):
                out[f"{name[tag]}: centre {ax}, mean of the last 20 % (mm)"] = (float(v), 1.5 * st.dp)
            out[f"{name[tag]}: highest its centre came (mm, information)"] = (float(c[:, 2].max()), None)
            out[f"{name[tag]}: lowest its centre came (mm, information)"] = (float(c[:, 2].min()), None)
            q = np.asarray(R)[tail].mean(0)
            out[f"{name[tag]}: turn about the vertical (degrees, information)"] = (
                float(np.degrees(np.arctan2(q[1, 0], q[0, 0]))), None)
    if r["fluid"]:
        F = np.asarray(r["fluid"][-1], float) * 1e3
        out["water: centre of mass height at the end (mm)"] = (float(F[:, 2].mean()), 1.0 * st.dp)
        top = max(highest(np.asarray(f, float) * 1e3, st.dp) for f in r["fluid"])
        out["water: highest point reached by 3 particles together (mm, information)"] = (top, None)
    return out


def highest(P, dp):
    """Height of the highest of the particles P (mm) that has two others within two spacings: a single drop that flew
    off is not the height of the splash (until 2026-12-25 one particle set the value)."""
    from scipy.spatial import cKDTree
    z = P[:, 2]
    while len(z):
        near = P[z > z.max() - 8 * dp]
        near = near[np.argsort(-near[:, 2])[:20000]]
        if len(near) >= 3:
            k = np.nonzero(cKDTree(near).query(near[:500], k=3)[0][:, 2] <= 2 * dp)[0]
            if len(k):
                return float(near[k[0], 2])
        P = P[z < near[:500, 2].min()]                    # none of these: single drops, look below them
        z = P[:, 2]
    return float("nan")


def tilt_row(st, tess, tag, results):
    """How far the floating body leans from the position drawn (degrees, mean of the last 20 %), and the angle between
    the engines' answers: two bodies that lean 10 degrees to opposite sides are 20 degrees apart."""
    from .geom import body_tris
    up = []
    for r in results:
        k = known.tail_frames(r["t"])
        u = np.asarray(r["poses"][tag][0], float)[k][:, :, 2].mean(0)
        up.append(u / np.linalg.norm(u))
    X = body_tris(tess, tag).reshape(-1, 3)
    arm = float(np.linalg.norm(X - body_centre(st, tess, tag), axis=1).max())
    apart = max(np.degrees(np.arctan2(np.linalg.norm(np.cross(a, b)), a @ b)) for a in up for b in up)
    return Row(f"{known.names(tess)[tag]}: tilt from the position drawn (degrees)",
               [float(np.degrees(np.arccos(np.clip(u[2], -1, 1)))) for u in up],
               float(apart) if len(up) > 1 else None, float(np.degrees(1.5 * st.dp / arm)))


def motion_error(st, tess, r):
    """Largest distance (mm) of any corner of any moving body from the motion given, over the run - each engine must
    follow the motion it was given (a check of the set-up, not of the physics)."""
    # (every corner: until 2026-12-25 only the centre was followed, which a wheel turning about it never leaves - at any
    # speed, either way round)
    return max([known.motion_error(st, tess, r, tag) for tag in (r.get("poses") or {})
                if st.role(tag).role == "moving"], default=0.0)


def verdict(st: Sph3dStudy, tess, results):
    """(status, rows [Row: (label, [values], difference, allowed)], notes in plain words). status:

    verified  every engine gives the known answers, and the engines agree with each other
    partial   as far as it could be checked; the notes say what could not (a floating body that still moves at the end)
    disagree  an engine misses a known answer, or the engines differ by more than allowed
    single    one engine only    error  none"""
    from ...core.agree import spread
    ok = [r for r in results if r is not None]
    if not ok:
        return "error", [], ["No engine gave a result."]
    lines, each = known.Lines(tess), []
    for r in ok:
        try:
            each.append(known.checks(st, tess, r, lines))
        except Exception as e:  # noqa: BLE001 - the hours of a run are not lost when a check of it breaks down: the
            # results are shown, with this reason and without VERIFIED
            each.append(([], [f"{r['engine'].split(' (')[0]}: the comparison with the known answers broke down "
                              f"({type(e).__name__}: {e}), so nothing of it could be checked."]))
    rows, notes = [], []
    for key in dict.fromkeys(c.key for cs, _q in each for c in cs):
        got = [next((c for c in cs if c.key == key), None) for cs, _q in each]
        have = [c for c in got if c is not None]
        off = [c.error if np.isfinite(c.error) else float("inf") for c in have]
        rows.append(Row(have[0].label, [None if c is None else c.value for c in got], max(off),
                        max(c.allowed for c in have), float(np.mean([c.exact for c in have]))))
        notes += [c.wrong for c in have if not c.ok]
    outs = [outputs(st, tess, r) for r in ok]
    for k in dict.fromkeys(k for o in outs for k in o):
        vals = [o.get(k, (None, None))[0] for o in outs]
        v = [x for x in vals if x is not None]
        rows.append(Row(k, vals, spread(v, 1.0) if len(v) >= 2 else None, next(o[k][1] for o in outs if k in o)))
    for tag in dict.fromkeys(t for r in ok for t in (r.get("poses") or {}) if st.role(t).role == "floating"):
        if all(tag in (r.get("poses") or {}) for r in ok):
            rows.append(tilt_row(st, tess, tag, ok))
    todo = [q for _cs, qs in each for q in qs]
    if not all(r.ok for r in rows):
        status = "disagree"
    elif len(ok) < 2:
        status = "single"
    else:
        status = "partial" if todo else "verified"
    return status, rows, notes + todo
