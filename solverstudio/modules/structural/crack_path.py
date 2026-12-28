"""Crack growth that changes direction (mixed mode): a through-thickness crack modelled in FULL, kinked step by step.

The crack is a path in the part: one polyline per tip (an edge crack has one tip, starting at the mouth on the
surface; a centre crack two, starting at its centre), extruded through the whole thickness along `axis`. Every step:
    1. the part is meshed with the crack embedded (core.mesher geometry["crack_surface"]: one planar quadrilateral
       per path segment, Gmsh Crack plugin) and refined around every tip;
    2. the study is solved;
    3. K_I, K_II, K_III at every tip from the interaction integral (mixed.interaction; front = the mesh's own front
       nodes at that tip, so its length is the real thickness), with the crack-face displacement jump as a check;
    4. every tip turns by the maximum-tangential-stress kink angle (mixed.kink_angle; Erdogan & Sih 1963) and
       advances: the tip with the largest equivalent K (mixed.k_equivalent) by the step length, the others by
       step x (K_eq / K_eq,max)^m (Paris; equal steps when no exponent is given).
The cycles follow the leading tip: Paris' law with K_eq, integrated over its path length (fracture.paris_cycles).

Limits: through-thickness fronts that stay straight (one kink angle per front, from the mean K along it - no
twisting, no curved fronts), isotropic linear elastic, constant-amplitude loading, no crack closure / contact of the
crack faces (a face pair that closes is reported), the crack must not reach another surface or itself.
"""
from __future__ import annotations

import math
import os

import numpy as np

from . import mixed

MARGIN = 1.0          # mm the crack quadrilaterals reach beyond the part along the axis (and behind an edge mouth)


def _unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def initial_paths(kind, start, direction, length, axis):
    """Paths of a new straight crack. kind "edge": from `start` (a point on the part's surface) along `direction`,
    one tip; "centre": `start` is the centre, two tips at +- length / 2. Points are projected onto the plane normal
    to `axis` through `start` (the crack runs through the whole thickness)."""
    ax = _unit(axis)
    d = np.asarray(direction, float)
    d = _unit(d - (d @ ax) * ax)
    p0 = np.asarray(start, float)
    if kind == "edge":
        return [[p0 - MARGIN * d, p0 + float(length) * d]]          # starts outside the part (the mouth opens)
    if kind == "centre":
        h = 0.5 * float(length)
        return [[p0, p0 + h * d], [p0, p0 - h * d]]
    raise ValueError(f"unknown crack kind {kind}")


def setup(crack, tess):
    """Everything the run needs from a study's full-model crack (study.crack with model "full"): dict(paths, axis,
    lo, hi (the part's extent along the axis), h_tip, polys, refine)."""
    ax = _unit(crack["axis"])
    paths = initial_paths(crack["kind"], crack["start"], crack["dir"], crack["length"], ax)
    s = tess.nodes @ ax
    lo, hi = float(s.min()), float(s.max())
    a = float(crack["length"]) * (1.0 if crack["kind"] == "edge" else 0.5)
    h_tip = float(crack.get("h_tip") or 0) or min(a / 20.0, (hi - lo) / 4.0)
    return dict(paths=paths, axis=ax, lo=lo, hi=hi, h_tip=h_tip, polys=polygons(paths, ax, lo, hi),
                refine=refinement(paths, ax, lo, hi, h_tip, 8 * h_tip))


def _chains(paths):
    """The crack surface as continuous polylines: a centre crack's two paths (both starting at the centre) become one
    chain from one tip to the other, so every quadrilateral of it faces the same way - the Gmsh Crack plugin decides
    the sides from the faces' orientation, and two halves facing opposite ways opened a gap inside the part around
    the centre line (found 2026-12-09)."""
    P = [[np.asarray(p, float) for p in path] for path in paths]
    if len(P) == 2 and np.linalg.norm(P[0][0] - P[1][0]) < 1e-9 * max(1.0, float(np.linalg.norm(P[0][0]))):
        return [list(reversed(P[1])) + P[0][1:]]
    return P


def polygons(paths, axis, lo, hi):
    """One quadrilateral per crack segment, from lo - MARGIN to hi + MARGIN along the axis (lo / hi: the part's extent
    along the axis); all of a chain's quadrilaterals face the same way."""
    ax = _unit(axis)
    out = []
    for P in _chains(paths):
        for p, q in zip(P[:-1], P[1:]):
            pl = [x + ((lo - MARGIN) - x @ ax) * ax for x in (p, q)]
            ph = [x + ((hi + MARGIN) - x @ ax) * ax for x in (p, q)]
            out.append([list(pl[0]), list(pl[1]), list(ph[1]), list(ph[0])])
    return out


def refinement(paths, axis, lo, hi, h_tip, radius):
    """Mesher refinement balls along every tip line."""
    ax = _unit(axis)
    out = []
    n = max(int(math.ceil((hi - lo) / max(radius, 1e-9))), 1) + 1
    for path in paths:
        tip = np.asarray(path[-1], float)
        for s in np.linspace(lo, hi, n):
            c = tip + (s - tip @ ax) * ax
            out.append({"center": [float(x) for x in c], "radius": float(radius), "thickness": float(radius),
                        "size": float(h_tip)})
    return out


def fronts(mesh, paths, axis):
    """front_geometry of every tip, from the mesh's front nodes nearest to that tip's line."""
    ax = _unit(axis)
    if getattr(mesh, "crack_front", None) is None or len(mesh.crack_front) < 2:
        # review 2026-12-24: (as mixed.disk_front) - a mesh without front nodes gave an IndexError
        raise RuntimeError("The crack front was not found in the mesh (the crack surface did not cut the part).")
    F = mesh.nodes[mesh.crack_front]
    tips = [np.asarray(p[-1], float) for p in paths]
    # distance of every front node to every tip line (the line through the tip along the axis)
    dist = []
    for t in tips:
        rel = F - t
        dist.append(np.linalg.norm(rel - np.outer(rel @ ax, ax), axis=1))
    owner = np.argmin(np.array(dist), axis=0)
    out = []
    for i, (path, t) in enumerate(zip(paths, tips)):
        Fi = F[owner == i]
        if len(Fi) < 2:
            raise RuntimeError(f"Crack tip {i + 1}: its front was not found in the mesh.")
        s = Fi @ ax
        a_pt, b_pt = Fi[np.argmin(s)], Fi[np.argmax(s)]
        l = _unit(np.asarray(path[-1], float) - np.asarray(path[-2], float))
        n = np.cross(ax, l)
        out.append(mixed.front_geometry([list(a_pt), list(b_pt)], n, l))
    return out


def evaluate(mesh, disp, frs, E, nu, h_tip, state="plane_strain"):
    """K (MPa sqrt(mm)) at every tip: interaction integral on two rings (the outer one reported, the inner one as a
    path-independence check) and the crack-face jump. List of dicts."""
    out = []
    for fr in frs:
        k1 = mixed.interaction(mesh, disp, fr, E, nu, 2 * h_tip, 5 * h_tip, state)
        k2 = mixed.interaction(mesh, disp, fr, E, nu, 1.2 * h_tip, 3 * h_tip, state)
        from ...core.mesher import CRACK_A_TAG, CRACK_B_TAG
        c = mixed.correlation(mesh, disp, fr, [CRACK_A_TAG], [CRACK_B_TAG], E, nu, 3 * h_tip, 8 * h_tip, state)
        KI, KII, KIII = k1["KI_mean"], k1["KII_mean"], k1["KIII_mean"]
        th = mixed.kink_angle(KI, KII)
        ref = max(abs(KI), abs(KII), 1e-30)
        out.append(dict(KI=KI, KII=KII, KIII=KIII, theta=th, Keq=mixed.k_equivalent(KI, KII, th),
                        ring_spread=max(abs(k1["KI_mean"] - k2["KI_mean"]), abs(k1["KII_mean"] - k2["KII_mean"])) / ref,
                        KI_jump=c["KI"], KII_jump=c["KII"], closing=bool(KI < 0), l=fr["seg_l"][0], n=fr["seg_n"][0]))
    return out


def advance(paths, ks, da, m_exp=None):
    """New paths: every tip turned by its kink angle and moved by da x (K_eq / K_eq,max)^m."""
    keq = np.array([max(k["Keq"], 0.0) for k in ks])
    kmax = float(keq.max()) if keq.size else 0.0
    new = []
    for path, k, ke in zip(paths, ks, keq):
        th = k["theta"]
        d = math.cos(th) * np.asarray(k["l"]) + math.sin(th) * np.asarray(k["n"])
        f = 1.0 if (not m_exp or kmax <= 0) else float((ke / kmax) ** m_exp)
        step = da * f
        new.append([list(p) for p in path] + ([list(np.asarray(path[-1], float) + step * _unit(d))] if step > 1e-9 * da else []))
    return new


def path_length(path, kind_edge=False):
    P = np.asarray(path, float)
    L = float(np.linalg.norm(np.diff(P, axis=0), axis=1).sum())
    return L - (MARGIN if kind_edge else 0.0)


def grow(study, geometry, paths, axis, kind, solver, size, h_tip, steps, da, workdir, paris=None, log=None):
    """Run the growth: returns dict(steps [dict(paths, K per tip, theta, Keq)], paths (final), cycles (per step, the
    leading tip), lengths (leading tip), stop reason). paris = dict(C, m, R, Kc) or None (no cycles, equal steps)."""
    from ...core import mesher
    from . import solvers, fracture
    say = log or (lambda t: None)
    E, nu = study.material["E"] * 1000.0, study.material["nu"]
    ax = _unit(axis)
    tess = mesher.run_mesher(geometry, "tess", 1.0, 0.3, os.path.join(workdir, "geometry"))
    s_all = tess.nodes @ ax
    lo, hi = float(s_all.min()), float(s_all.max())
    hist = []
    m_exp = float(paris["m"]) if paris and paris.get("m") else None
    reason = "steps"
    for k in range(int(steps) + 1):
        g = dict(geometry, crack_surface={"polys": polygons(paths, ax, lo, hi)},
                 refine=refinement(paths, ax, lo, hi, h_tip, 8 * h_tip))
        say(f"Crack step {k}: meshing ({sum(len(p) - 1 for p in paths)} crack segments) ...")
        m = mesher.run_mesher(g, "mesh2", size, max(h_tip / size, 0.01), os.path.join(workdir, f"step{k}", "mesh"))
        say(f"  {len(m.nodes):,} nodes; solving with {solver} ...")
        r = solvers.run(solver, study, m, os.path.join(workdir, f"step{k}", solver))
        frs = fronts(m, paths, ax)
        ks = evaluate(m, r.disp, frs, E, nu, h_tip, study.crack.get("state", "plane_strain") if study.crack else "plane_strain")
        hist.append(dict(step=k, paths=[[list(map(float, p)) for p in path] for path in paths], K=ks,
                         lengths=[path_length(p, kind == "edge") for p in paths]))
        for i, kk in enumerate(ks):
            say(f"  tip {i + 1}: K_I {kk['KI'] * mixed.MPA_SQRT_M:.4g}, K_II {kk['KII'] * mixed.MPA_SQRT_M:+.4g}, "
                f"K_III {kk['KIII'] * mixed.MPA_SQRT_M:+.3g} MPa sqrt(m); kink {math.degrees(kk['theta']):+.1f} deg")
        if any(kk["closing"] for kk in ks):
            reason = "closing"
            break
        if paris and paris.get("Kc") and max(kk["Keq"] for kk in ks) * mixed.MPA_SQRT_M >= float(paris["Kc"]):
            reason = "toughness"
            break
        if k == int(steps):
            break
        paths = advance(paths, ks, da, m_exp)
    lead = int(np.argmax([max(kk["Keq"], 0.0) for kk in hist[0]["K"]]))
    a = np.array([h["lengths"][lead] for h in hist])
    keq = np.array([max(h["K"][lead]["Keq"], 1e-30) * mixed.MPA_SQRT_M for h in hist])
    # the leading tip stops when its K_eq drops to 0 (its path then repeats its length): the life counts up to there
    # (found 2026-12-13: a repeated length made the Paris integration raise "x must be strictly increasing")
    grows = np.concatenate([[True], np.diff(a) > 1e-12])
    stop = int(np.argmin(grows)) if not grows.all() else len(a)
    a, keq = a[:stop], keq[:stop]
    cycles = None
    if paris and paris.get("C") and paris.get("m") and len(a) >= 2:
        cycles, _a_end, _why = fracture.paris_cycles(a, keq, float(paris["C"]), float(paris["m"]),
                                                     float(paris.get("R", 0.0)), float(paris.get("Kc", 0.0) or 0.0))
        cycles = [float(x) for x in cycles]
    return dict(steps=hist, paths=paths, lead=lead, lengths=[float(x) for x in a], Keq=[float(x) for x in keq],
                cycles=cycles, reason=reason)
