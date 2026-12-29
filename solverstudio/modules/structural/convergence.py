"""Mesh convergence check: the same study on successively finer meshes, Richardson extrapolation and the grid
convergence index (GCI).

Procedure of Celik et al., "Procedure for estimation and reporting of uncertainty due to discretization in CFD
applications", J. Fluids Eng. 130 (2008) 078001 (the ASME V&V 20 method, Roache's GCI with safety factor 1.25 for
three meshes), written for unequal refinement ratios:

    h1 < h2 < h3 (1 = finest), r21 = h2 / h1, r32 = h3 / h2, e21 = f2 - f1, e32 = f3 - f2, s = sign(e32 / e21)
    p = | ln|e32 / e21| + q(p) | / ln r21,     q(p) = ln((r21^p - s) / (r32^p - s))        (fixed-point iteration)
    f_ext = (r21^p f1 - f2) / (r21^p - 1)
    GCI_fine = 1.25 |(f1 - f2) / f1| / (r21^p - 1)

GCI_fine is the estimated relative discretisation error band of the finest-mesh value. The representative cell
size is h = (1 / number of cells)^(1/3) (same volume on every mesh).

Not every sequence is in the asymptotic range, and this module says so instead of reporting a nice number:
  * "oscillating": the two differences have opposite signs -> no extrapolation, error band 3 x the last change;
  * "not converging": the last change is not smaller than the one before (e.g. the peak stress at a sharp
    re-entrant corner, which grows without limit) -> no extrapolation, error band 3 x the last change;
  * "slowly converging": observed order below 1 -> the meshes are still too coarse for an extrapolation to be
    trusted; the band is reported (it is large), the extrapolated value is not;
  * the observed order is limited to 0.5 .. 4 when the band is computed (a huge apparent order would give a
    falsely small band).
"""
from __future__ import annotations

import math
import os
import time

import numpy as np

PREFERRED = ("scikit-fem", "CalculiX", "FEniCSx", "Kratos")
P_MIN, P_MAX = 0.5, 4.0
P_TRUST = 1.0                      # below this observed order no extrapolated value is offered


def richardson(values, cells):
    """values / cells: coarse -> fine (>= 3 meshes; the three finest are used).

    Returns dict(kind, order, extrapolated, gci, change): gci and change are fractions of the finest value."""
    f3, f2, f1 = (float(v) for v in values[-3:])              # 1 = finest
    h3, h2, h1 = (float(c) ** (-1.0 / 3.0) for c in cells[-3:])
    r21, r32 = h2 / h1, h3 / h2
    e21, e32 = f2 - f1, f3 - f2
    scale = abs(f1) or max(abs(f2), abs(f3)) or 1.0
    change = abs(e21) / scale
    out = dict(kind="monotonic", order=None, extrapolated=None, gci=3.0 * change, change=change)
    if r21 <= 1.0 + 1e-9 or r32 <= 1.0 + 1e-9:
        out["kind"] = "meshes not refined"
        return out
    if abs(e21) <= 1e-12 * scale:
        return dict(kind="converged", order=None, extrapolated=f1, gci=0.0, change=change)
    if e21 * e32 < 0:
        out["kind"] = "oscillating"
        return out
    if abs(e21) >= abs(e32):                                   # the last change is not smaller than the one before
        out["kind"] = "not converging"
        return out
    p = 2.0
    for _ in range(200):                                       # s = +1 here (monotonic)
        q = math.log((r21 ** p - 1.0) / (r32 ** p - 1.0))
        pn = abs(math.log(abs(e32 / e21)) + q) / math.log(r21)
        if not math.isfinite(pn) or pn <= 0:
            out["kind"] = "not converging"
            return out
        if abs(pn - p) < 1e-10:
            p = pn
            break
        p = 0.5 * (p + pn)                                     # damped: the plain iteration can cycle
    pe = min(max(p, P_MIN), P_MAX)
    out["order"] = p
    if p < P_TRUST - 1e-6:
        # far below any element's formal order: the meshes are too coarse to be in the asymptotic range, where an
        # extrapolated value can be worse than the finest mesh (linear tets in bending, 5 mm: order 0.2, the
        # extrapolation 47 % off against 14 % for the finest mesh). Keep the (large) band, give no extrapolation.
        out["kind"] = "slowly converging"
    else:
        out["extrapolated"] = (r21 ** pe * f1 - f2) / (r21 ** pe - 1.0)
    out["gci"] = 1.25 * change / (r21 ** pe - 1.0)
    return out


def check(study, geometry, workdir, base_size, solver=None, levels=3, ratio=1.5, log=None):
    """Solve `study` on `levels` meshes (element size base_size, base_size / ratio, ...) with ONE solver.

    Returns dict(solver, sizes, cells, nodes, seconds, rows) with rows = [(name, [values coarse -> fine], richardson)].
    """
    from ...core import mesher
    from . import composite_failure, model as sm, solvers, stress
    st, geo = sm.effective_study(study, geometry)
    names = solvers.available_for(st)
    if not names:
        raise RuntimeError("No solver installed for this study type.")
    solver = solver or next((n for n in PREFERRED if n in names), names[0])
    if solver not in names:
        raise RuntimeError(f"{solver} cannot run this study.")
    say = log or (lambda s: None)
    if st.type == "static" and st.crack and (st.crack or {}).get("model") != "embedded":
        # a crack's K / J need the run's own crack mesh (front refinement, the crack surface): these meshes would
        # not have them and the check would judge the displacement alone (found 2026-12-13)
        raise RuntimeError("The mesh convergence check does not cover crack studies: refine the crack front instead "
                           "(Crack > J-integral radius / front element size) and compare K between runs.")
    if (st.ortho or {}).get("layup"):
        # laminate: every mesh is cut at the ply interfaces (the picking tessellation gives the part's extent)
        from . import laminate
        tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(workdir, "geometry"))
        geo = laminate.geometry_with_layup(geo, st.ortho, tess.nodes)
    if st.type == "static" and (st.crack or {}).get("model") == "embedded":
        # an embedded crack given by its size exists only through the mesher's cut: every mesh gets it
        from . import fracture
        geo = dict(geo, crack_cut=fracture.imprint(st.crack))
    sizes = [base_size / ratio ** i for i in range(max(int(levels), 3))]
    outs, cells, nodes = [], [], []
    t0 = time.time()
    for i, h in enumerate(sizes):
        say(f"Mesh {i + 1} of {len(sizes)}: element size {h:.4g} mm ...")
        # the elements along a weld path get smaller with the rest (until 2026-12-25 all three meshes had the same ones: the
        # largest temperature and the fusion zone could not move, and were called mesh-converged)
        finer = {"refine": [dict(q, size=float(q["size"]) / ratio ** i) for q in geo["refine"]]} if geo.get("refine") else {}
        wd = os.path.join(workdir, f"level{i + 1}")
        if st.element == "hex":
            from ...core import hexmesh
            m = hexmesh.run_hexmesher(geo, h, 0.4, os.path.join(wd, "mesh"))
            ncell = len(m.hexes)
        else:
            m = mesher.run_mesher(dict(geo, **finer), "mesh2" if st.quadratic else "mesh", h, 0.4, os.path.join(wd, "mesh"))
            ncell = len(m.tets)
        say(f"  {m.summary()}; solving with {solver} ...")
        r = solvers.run(solver, st, m, os.path.join(wd, solver.replace(" ", "_")))
        o = dict(sm.key_outputs(st, r))
        if st.type == "static" and r.disp is not None and not st.ortho and not st.temp_field:
            o["max von Mises stress (MPa)"] = float(np.max(stress.study_stress(st, m, r.disp)[0]))
        outs.append(o)
        cells.append(ncell)
        nodes.append(len(m.nodes))
    rows = []
    for k in outs[0]:
        if all(k in o for o in outs):
            vals = [o[k] for o in outs]
            rows.append((k, vals, richardson(vals, cells)))
    note = ("Only the displacement was followed, not the stresses: enter the composite's strengths to follow its first "
            "failure too." if st.type == "static" and st.ortho and not composite_failure.has_strengths(st.ortho) else "")
    lost = ""
    if st.type == "composite_damage":
        # (2026-12-25: a run that ends before the ultimate load gives none, and that row dropped out of the table without
        # a word: "Mesh-converged" stood over a study whose ultimate load had not been followed)
        n = sum(any("ultimate" in k for k in o) for o in outs)
        if n < len(outs):
            lost = (f"The ultimate load was reached on {n} of the {len(outs)} meshes, so it could not be followed. Raise 'End "
                    "of the load' (Damage panel), or enter 0 = until failure where the panel offers it.")
    return dict(solver=solver, sizes=sizes, cells=cells, nodes=nodes, seconds=time.time() - t0, rows=rows, note=note,
                lost=lost)


def describe(r, tol=0.02):
    """Short wording of one result's behaviour for tables."""
    if r["kind"] in ("oscillating", "not converging") and r["gci"] <= tol:
        return "settled (changes only within the band)"
    return r["kind"] + ("" if r["order"] is None else f" (order {r['order']:.2g})")


def summary(res, tol=0.02):
    """(status, text). 'converged' when the error band of every result on the finest mesh is within tol.

    A sequence that is flagged (oscillating / not converging) carries the conservative band 3 x the last change, so
    a result that merely wobbles in the 4th digit still counts as converged, while one that keeps moving does not."""
    if not res["rows"]:                     # nothing comparable on all three meshes: no claim (found 2026-12-13)
        return "check", "No result was available on all three meshes - the convergence could not be judged."
    # a fatigue life moves about ten times as much as the stress it comes from: the stress is judged, the life named
    # (until 2026-12-25 the life had to hold 2 % too, which asks 0.2 % of the stress)
    life = next((r["gci"] for k, _, r in res["rows"] if k.startswith("minimum life")), None)
    also = "" if life is None else f" The life moves more than the stress: by up to {life * 100:.2g} %."
    also += f" {res['note']}" if res.get("note") else ""
    rows = [(k, r) for k, _, r in res["rows"] if not k.startswith("minimum life")]
    worst = max((r["gci"] for _, r in rows), default=0.0)
    bad = [(k, r) for k, r in rows if r["gci"] > tol]
    if res.get("lost"):
        also += f" {res['lost']}"
        if not bad:
            return "check", f"Only the other results have settled (within {worst * 100:.2g} %).{also}"
    if not bad:
        return "converged", (f"Mesh-converged: the estimated discretisation error of the finest mesh is at most "
                             f"{worst * 100:.2g} % (limit {tol * 100:g} %).{also}")
    names = ", ".join(f"{k} ({r['gci'] * 100:.2g} %)" for k, r in bad)
    text = f"Not mesh-converged (limit {tol * 100:g} %): {names}.{also}"
    if any(r["kind"] == "slowly converging" for _, r in bad):
        text += " The meshes are still too coarse for the trend to be extrapolated: use a much smaller element size."
    elif any(r["kind"] in ("oscillating", "not converging") for _, r in bad):
        text += (" A value that keeps changing instead of settling - typically a peak stress - usually sits at a "
                 "sharp corner, a clamped edge or a point load (a singularity, infinite in theory): read the stress a "
                 "little away from it, or model the real fillet.")
    else:
        text += " Use a smaller element size."
    return "check", text
