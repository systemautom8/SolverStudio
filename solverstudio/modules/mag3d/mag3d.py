"""3-D magnetostatics on any meshed CAD shape, with air (close-out item B10).

What a study has (StructStudy.type == "mag3d", the settings in StructStudy.mag3d - DEFAULTS below):
* the CAD bodies in an automatic air sphere (m3mesh.py; radius air_factor x the bodies' bounding radius);
* each body: air, linear magnetic material (mu_r), soft iron by a B-H curve (nonlinear), permanent magnet (remanence
  Br in T along a direction, recoil permeability mu_r), or coil (total ampere-turns NI or a current density J; the
  winding goes around an axis and follows the coil body: a circle or a rounded rectangle, found from the body's shape);
* an applied uniform field B0 (the outer sphere holds n x A = n x (B0 x r / 2); B0 = 0 keeps the flux inside);
* symmetry planes x / y / z = const (one per axis): only one side is meshed and solved. 'normal' = B normal to the
  plane (the currents are mirror images: a coil's mid-plane), 'tangential' = B along it (the currents reverse in the
  mirror: a plane through a coil's axis). Energy and forces are reported for the whole model, probes on the other
  side are mirrored;
* outputs: B and H on the model (and on a cut plane - the view's Section tool), B at probe points, the force on each
  body (Maxwell stress, eggshell volume form), the stored energy, the mean |B| in each body.

Two independent solvers on the same mesh, both A-formulations on edge elements but separate codes:
* FEniCSx (fx_mag3d.py): N1curl degree 2 (1 selectable), own Newton for B-H curves, SciPy LU;
* Elmer MagnetoDynamics (run_elmer_m3.py): WhitneyAVSolver (quadratic edge elements with Piola), Elmer's own B-H
  handling, MagnetoDynamicsCalcFields for B.
Both return B at the 10 nodes of every element (discontinuous across material faces); H, the probes, forces, energy
and the section fluxes are computed from it by the same code here.
"""
from __future__ import annotations

import copy
import json
import os
import time

import numpy as np

from .bh import BHCurve, MU0, PRESETS
from .m3mesh import AIR_TAG, OUTER_TAG, SYM_TAG

SOLVERS = ("FEniCSx", "Elmer")
DEFAULTS = {"bodies": {}, "B0": [0.0, 0.0, 0.0], "probes": [], "forces": None, "h": 0.0, "air_factor": 4.0,
            "circle": 24, "order": 2, "grow": 0.25, "far_div": 6.0, "symmetry": []}
SYM_FIELDS = {"normal": "B normal to the plane (currents mirror-symmetric, e.g. a coil's mid-plane)",
              "tangential": "B along the plane (currents reversed in the mirror, e.g. a plane through a coil's axis)"}
BODY_KINDS = {"air": "Air (mu_r = 1)", "linear": "Magnetic material (linear, mu_r)",
              "nonlinear": "Soft iron (B-H curve, nonlinear)", "magnet": "Permanent magnet (remanence, direction)",
              "coil": "Coil (ampere-turns or current density)"}
# verdict: key ending -> (relative tolerance, floor group); a difference below tol x the group's largest value passes
TOLS = {"(J)": 0.02, "(T)": 0.03, "(N)": 0.05}


# ------------------------------------------------------------------------------------------------- settings
def settings(st) -> dict:
    """The study's settings with the defaults filled in (a copy); ValueError for values it cannot solve."""
    m = copy.deepcopy(DEFAULTS)
    m.update(copy.deepcopy(getattr(st, "mag3d", None) or {}))
    m["bodies"] = {str(k): dict(v) for k, v in (m.get("bodies") or {}).items()}
    m["B0"] = [float(x) for x in (m.get("B0") or [0, 0, 0])]
    m["probes"] = [[float(c) for c in p] for p in (m.get("probes") or [])]
    if int(m["order"]) not in (1, 2):
        raise ValueError("Element order: 1 or 2.")
    if float(m["air_factor"]) < 1.5:
        raise ValueError("Air region: the sphere radius must be at least 1.5 x the bodies' bounding radius.")
    sy = []
    for s in (m.get("symmetry") or []):
        ax = str(s.get("axis", "")).lower()
        if ax not in ("x", "y", "z"):
            raise ValueError("Symmetry plane: the axis must be x, y or z.")
        fld = str(s.get("field", "normal"))
        if fld not in SYM_FIELDS:
            raise ValueError("Symmetry plane: the field is 'normal' or 'tangential' to it.")
        at = s.get("at")
        sy.append({"axis": ax, "at": None if at in (None, "") else float(at),
                   "keep": 1 if float(s.get("keep", 1)) >= 0 else -1, "field": fld})
    if len({s["axis"] for s in sy}) != len(sy):
        raise ValueError("Symmetry planes: at most one per axis.")
    m["symmetry"] = sy
    for b, k in m["bodies"].items():
        kind = k.get("kind", "air")
        if kind not in BODY_KINDS:
            raise ValueError(f"Body {b}: unknown kind {kind}.")
        if kind in ("linear", "magnet") and float(k.get("mu_r", 1.0)) <= 0:
            raise ValueError(f"Body {b}: the relative permeability must be above 0.")
        if kind == "magnet":
            if np.linalg.norm(np.asarray(k.get("dir", [0, 0, 1]), float)) == 0:
                raise ValueError(f"Body {b}: give the magnetisation direction.")
        if kind == "nonlinear":
            bh_points(k)
        if kind == "coil":
            if k.get("mode", "NI") == "NI" and float(k.get("NI", 0.0)) == 0 or \
                    k.get("mode") == "J" and float(k.get("J", 0.0)) == 0:
                raise ValueError(f"Body {b}: give the coil's ampere-turns (or current density).")
            if np.linalg.norm(np.asarray(k.get("axis", [0, 0, 1]), float)) == 0:
                raise ValueError(f"Body {b}: give the coil axis.")
    return m


def bh_points(kind):
    """(H, B) points of a nonlinear body: a preset name or the user's table."""
    src = kind.get("bh", "TEAM 13 steel (Nakata)")
    if isinstance(src, str):
        if src not in PRESETS:
            raise ValueError(f"Unknown B-H curve {src}.")
        return PRESETS[src]()
    pts = [(float(h), float(b)) for h, b in src]
    BHCurve(pts)                                      # raises for a curve that is not increasing
    return pts


def body_kind(m, tag):
    return (m["bodies"].get(str(int(tag))) or {"kind": "air"}).get("kind", "air")


def issues(st, tess=None) -> list:
    out = []
    try:
        m = settings(st)
    except ValueError as e:
        return [str(e)]
    kinds = [v.get("kind", "air") for v in m["bodies"].values()]
    if not any(k in ("magnet", "coil") for k in kinds) and np.linalg.norm(m["B0"]) == 0:
        out.append("There is no source of field: add a magnet or a coil (Materials), or an applied field.")
    if tess is not None:
        tags = {str(int(b)) for b in tess.bodies}
        for b in m["bodies"]:
            if b not in tags:
                out.append(f"Body {b} of the settings is not in the geometry (re-open Materials).")
        out += _symmetry_issues(m, tess)
    return out


def _symmetry_issues(m, tess):
    """Symmetry planes against the CAD (the picking tessellation): no body wholly on the removed side; a coil or magnet
    the plane cuts must have the symmetry the plane's field condition assumes."""
    out = []
    if not m["symmetry"]:
        return out
    fb = np.asarray(tess.face_body)
    P_all = np.asarray(tess.nodes, float)
    ctr = 0.5 * (P_all.max(0) + P_all.min(0))
    names = dict(zip([int(b) for b in tess.bodies], list(tess.body_names)))
    for s in m["symmetry"]:
        ax = "xyz".index(s["axis"])
        at = float(ctr[ax] if s.get("at") is None else s["at"])
        n = np.zeros(3)
        n[ax] = 1.0
        nm = f"{s['axis']} = {at:g} mm"
        for b in tess.bodies:
            faces = [int(f) for f in fb[fb[:, 1] == int(b), 0]]
            if not faces:
                continue
            P = P_all[tess.face_nodes(faces)]
            lo, hi = float(P[:, ax].min()), float(P[:, ax].max())
            tol = 1e-6 * max(float(np.ptp(P_all)), 1.0)
            if (hi < at - tol) if s["keep"] > 0 else (lo > at + tol):
                out.append(f"Symmetry plane {nm}: {names.get(int(b), b)} lies wholly on the side that is not solved.")
                continue
            if not (lo < at - tol and hi > at + tol):
                continue                                  # not cut by the plane: its mirror image is another body
            k = m["bodies"].get(str(int(b))) or {}
            if k.get("kind") == "coil":
                a = np.asarray(k.get("axis", [0, 0, 1]), float)
                na = abs(float(a @ n)) / max(np.linalg.norm(a), 1e-300)
                want = "normal" if na > 0.999 else ("tangential" if na < 1e-3 else None)
                if want != s["field"]:
                    out.append(f"Symmetry plane {nm} cuts the coil {names.get(int(b), b)}: " +
                               ("its axis must be along or across the plane." if want is None else
                                f"a plane {'across' if want == 'normal' else 'along'} a coil's axis needs 'B "
                                f"{'normal to' if want == 'normal' else 'along'} the plane'."))
            elif k.get("kind") == "magnet":
                d = np.asarray(k.get("dir", [0, 0, 1]), float)
                dn = abs(float(d @ n)) / max(np.linalg.norm(d), 1e-300)
                if s["field"] == "normal" and dn < 1 - 1e-9 or s["field"] == "tangential" and dn > 1e-9:
                    out.append(f"Symmetry plane {nm} cuts the magnet {names.get(int(b), b)}: its magnetisation "
                               f"must be {'normal to' if s['field'] == 'normal' else 'along'} the plane.")
    return out


# ------------------------------------------------------------------------------------------------- coils
def _winding_direction(d, a, e1):
    """In-plane direction of a coil's straight side: that of the smallest rectangle round its outline (found 2026-12-21:
    the global X was always taken, so a rectangular coil turned about its axis got its current turned off its legs).
    e1 is kept when it already fits (coils along the axes, circles)."""
    from scipy.spatial import ConvexHull
    e2 = np.cross(a, e1)
    q = np.stack([d @ e1, d @ e2], axis=1)
    h = q[ConvexHull(q).vertices]
    s = np.roll(h, -1, axis=0) - h
    ang = np.mod(np.arctan2(s[:, 1], s[:, 0]), np.pi / 2)

    def area(t):
        c, si = np.cos(t), np.sin(t)
        r = h @ np.array([[c, -si], [si, c]])
        return float(np.prod(np.ptp(r, axis=0)))
    ar = [area(t) for t in ang]
    i = int(np.argmin(ar))
    if ar[i] >= area(0.0) * (1 - 1e-3):               # (a faceted circle: every angle is as good)
        return e1
    return np.cos(ang[i]) * e1 + np.sin(ang[i]) * e2


def coil_frame(mesh, body, k):
    """The winding of a coil body: centre, axis, in-plane directions e1 / e2 and the straight half-lengths sx / sy
    of its rounded-rectangle path (0 / 0 = circular), from the body's nodes unless given."""
    a = np.asarray(k.get("axis", [0, 0, 1]), float)
    a /= np.linalg.norm(a)
    P = mesh.nodes[np.unique(mesh.tets[mesh.tet_body == int(body)][:, :4])]
    for s in sym_planes(mesh):                        # a body cut by a symmetry plane: its whole shape
        if _touches(mesh, s, P):
            P = np.vstack([P, _mirror(P, s)])
    c = k.get("center")
    if c is None:
        lo, hi = P.min(0), P.max(0)
        c = 0.5 * (lo + hi)
    c = np.asarray(c, float)
    e1 = np.asarray(k.get("e1") or ([1.0, 0, 0] if abs(a[0]) < 0.9 else [0, 1.0, 0]), float)
    e1 = e1 - a * (e1 @ a)
    e1 /= np.linalg.norm(e1)
    if not k.get("e1"):
        e1 = _winding_direction(P - c, a, e1)
    e2 = np.cross(a, e1)
    d = P - c
    u, w = d @ e1, d @ e2
    size = float(np.ptp(P))
    tol = 1e-6 * size
    if k.get("sx") is None or k.get("sy") is None:
        sx = float(np.max(np.abs(u[np.abs(w) >= np.abs(w).max() - tol])))
        sy = float(np.max(np.abs(w[np.abs(u) >= np.abs(u).max() - tol])))
        sx = 0.0 if sx < 1e-3 * size else sx
        sy = 0.0 if sy < 1e-3 * size else sy
        X, Y = float(np.abs(u).max()), float(np.abs(w).max())
        if sx > X * (1 - 1e-6) or sy > Y * (1 - 1e-6):
            # sharp outer corners: the flat side is the whole width and says nothing about the turn. The straight
            # lengths are the hole's: the build is the largest depth of a node below the outer rectangle
            build = float(np.minimum(X - np.abs(u), Y - np.abs(w)).max())
            if build >= min(X, Y) * (1 - 1e-6) or build <= 0:
                raise ValueError(f"Coil {body}: no hole for the winding to go round was found along its axis - check "
                                 "the winding axis, or model the coil as a ring.")
            sx, sy = (X - build) * (1 - 1e-3), (Y - build) * (1 - 1e-3)
    else:
        sx, sy = float(k["sx"]), float(k["sy"])
    return {"center": c.tolist(), "axis": a.tolist(), "e1": e1.tolist(), "e2": e2.tolist(), "sx": sx, "sy": sy}


def coil_direction(P, fr):
    """Unit current direction at points P (mm) of a coil frame (the definition both solvers use)."""
    a, e1, e2 = (np.asarray(fr[k], float) for k in ("axis", "e1", "e2"))
    d = P - np.asarray(fr["center"], float)
    u, w = d @ e1, d @ e2
    n = np.outer(u - np.clip(u, -fr["sx"], fr["sx"]), e1) + np.outer(w - np.clip(w, -fr["sy"], fr["sy"]), e2)
    t = np.cross(a, n)
    return t / np.maximum(np.linalg.norm(t, axis=1), 1e-300)[:, None]


def coil_section(mesh, body, fr):
    """Area (mm^2) of the coil's winding cross-section: the body cut by the half-plane through the axis along e1.
    With symmetry planes (the coil cut by them): a plane across the axis halves the section (x 2); planes along the
    axis turn the half-plane into the kept side."""
    c0 = np.asarray(fr["center"], float)
    a = np.asarray(fr["axis"], float)
    d, nrm, factor = np.asarray(fr["e1"], float), np.asarray(fr["e2"], float), 1.0
    inside = []
    for s in sym_planes(mesh):
        if not _touches(mesh, s, mesh.nodes[np.unique(mesh.tets[mesh.tet_body == int(body)][:, :4])]):
            continue
        na = abs(float(s["normal"] @ a))
        if na > 0.999:
            factor *= 2.0
        elif na < 1e-3:
            inside.append(s["keep"] * s["normal"])
        else:
            raise ValueError(f"Coil {body}: its axis is neither along nor across the symmetry plane.")
    if inside:
        d = np.sum(inside, axis=0)
        d /= np.linalg.norm(d)
        nrm = np.cross(a, d)
    tri, _tet, _lam = plane_section(mesh, c0, nrm, body=int(body))
    if not len(tri):
        return 0.0
    keep = (tri.mean(1) - c0) @ d > 0
    tri = tri[keep]
    return factor * float(0.5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1).sum())


# ------------------------------------------------------------------------------------------------- symmetry
def sym_planes(mesh):
    """The mesh's symmetry planes: dicts with axis / at (mm) / keep / field, ax (index), normal, point."""
    out = []
    for s in (getattr(mesh, "symmetry", None) or []):
        ax = "xyz".index(s["axis"])
        n = np.zeros(3)
        n[ax] = 1.0
        p = np.asarray(getattr(mesh, "center", np.zeros(3)), float).copy()
        p[ax] = float(s["at"])
        out.append(dict(s, ax=ax, normal=n, point=p))
    return out


def _mirror(P, s):
    Q = np.array(P, float, copy=True)
    Q[..., s["ax"]] = 2.0 * float(s["at"]) - Q[..., s["ax"]]
    return Q


def _touches(mesh, s, P):
    tol = 1e-6 * max(float(np.ptp(mesh.nodes)), 1.0)
    return len(P) > 0 and float(np.min(np.abs(P[:, s["ax"]] - float(s["at"])))) < tol


def _check_symmetry(mesh, regions, B0):
    """The sources must have the symmetry the planes assume (plain-words ValueError otherwise)."""
    B0 = np.asarray(B0, float)
    for s in sym_planes(mesh):
        n, nm = s["normal"], f"{s['axis']} = {float(s['at']):g} mm"
        if np.linalg.norm(B0) > 0:
            bn = abs(float(B0 @ n)) / np.linalg.norm(B0)
            if s["field"] == "normal" and bn < 1 - 1e-9 or s["field"] == "tangential" and bn > 1e-9:
                raise ValueError(f"Symmetry plane {nm}: the applied field must be "
                                 f"{'normal to' if s['field'] == 'normal' else 'along'} the plane.")
        for b, g in regions.items():
            if g["kind"] not in ("coil", "magnet"):
                continue
            P = mesh.nodes[np.unique(mesh.tets[mesh.tet_body == int(b)][:, :4])]
            if not _touches(mesh, s, P):
                continue
            if g["kind"] == "magnet":
                br = np.asarray(g["Br"], float)
                bn = abs(float(br @ n)) / max(np.linalg.norm(br), 1e-300)
                if s["field"] == "normal" and bn < 1 - 1e-9 or s["field"] == "tangential" and bn > 1e-9:
                    raise ValueError(f"Magnet {b} is cut by the symmetry plane {nm}: its magnetisation must be "
                                     f"{'normal to' if s['field'] == 'normal' else 'along'} the plane for "
                                     f"'{s['field']}' symmetry.")
            else:
                na = abs(float(np.asarray(g["coil"]["axis"], float) @ n))
                want = "normal" if na > 0.999 else ("tangential" if na < 1e-3 else None)
                if want != s["field"]:
                    raise ValueError(f"Coil {b} is cut by the symmetry plane {nm}: " +
                                     ("its axis must be along or across the plane." if want is None else
                                      f"a coil {'across' if want == 'normal' else 'along'} its axis needs the field "
                                      f"{'normal to' if want == 'normal' else 'along'} the plane."))


# ------------------------------------------------------------------------------------------------- problem
def build_problem(st, mesh):
    """The solve definition both solvers read (JSON-able): every region's material and sources (SI: Br in T, J0 in
    A/m^2, coil geometry in mm), the applied field B0, the element order."""
    m = settings(st)
    regions = {}
    for b in sorted(set(int(x) for x in mesh.tet_body)):
        k = {"kind": "air"} if b == AIR_TAG else (m["bodies"].get(str(b)) or {"kind": "air"})
        kind = k.get("kind", "air")
        reg = {"kind": kind, "mu_r": 1.0}
        if kind in ("linear", "magnet"):
            reg["mu_r"] = float(k.get("mu_r", 1.0))
        if kind == "magnet":
            d = np.asarray(k.get("dir", [0, 0, 1]), float)
            reg["Br"] = (float(k.get("Br", 1.2)) * d / np.linalg.norm(d)).tolist()
        if kind == "nonlinear":
            reg["bh"] = [list(p) for p in bh_points(k)]
        if kind == "coil":
            fr = coil_frame(mesh, b, k)
            if k.get("mode", "NI") == "J":
                j0 = float(k["J"]) * 1e6                      # A/mm^2 -> A/m^2
                area = coil_section(mesh, b, fr)
            else:
                area = coil_section(mesh, b, fr)
                if area <= 0:
                    raise ValueError(f"Coil {b}: its cross-section through the axis is empty - check the axis.")
                j0 = float(k["NI"]) / (area * 1e-6)
            fr["J0"] = j0
            fr["area_mm2"] = area
            reg["coil"] = fr
        regions[str(b)] = reg
    _check_symmetry(mesh, regions, m["B0"])
    sym = [{"point": s["point"].tolist(), "normal": s["normal"].tolist(), "field": s["field"], "tag": SYM_TAG + i}
           for i, s in enumerate(sym_planes(mesh))]
    return {"regions": regions, "B0": m["B0"], "order": int(m["order"]), "outer": OUTER_TAG, "symmetry": sym}


def available():
    out = []
    try:
        from ...core import native
        if native.has("fenicsx") and native.has("gcc"):
            out.append("FEniCSx")
    except Exception:  # noqa: BLE001
        pass
    try:
        from ..structural.run_elmer import available as ea
        if ea():
            out.append("Elmer")
    except Exception:  # noqa: BLE001
        pass
    return out


def mesh_study(st, geometry, workdir, log=None):
    from . import m3mesh
    m = settings(st)
    hb = {int(k): float(v["h"]) for k, v in m["bodies"].items() if float(v.get("h", 0) or 0) > 0}
    return m3mesh.run(geometry, os.path.join(workdir, "mesh"), h=float(m["h"]), h_body=hb,
                      air_factor=float(m["air_factor"]), circle=int(m["circle"]), grow=float(m["grow"]),
                      far_div=float(m["far_div"]), log=log, symmetry=m["symmetry"])


def run(name, st, mesh, workdir, log=None):
    """Solve with one solver; returns a StructResult with .mag (post-processed outputs)."""
    from ...core import runctl
    from ..structural.model import StructResult
    prob = build_problem(st, mesh)
    wd = os.path.join(workdir, name.replace(" ", "_"))
    os.makedirs(wd, exist_ok=True)
    t0 = time.time()
    with runctl.stage(name):
        if name == "FEniCSx":
            sol = _run_fenicsx(prob, mesh, wd, log)
        elif name == "Elmer":
            from .run_elmer_m3 import solve as elmer_solve
            sol = elmer_solve(prob, mesh, wd, log)
        else:
            raise ValueError(f"unknown magnetostatic solver {name}")
    res = evaluate(st, prob, mesh, sol)
    r = StructResult(solver=str(sol.get("solver", name)), nodes=mesh.nodes)
    r.mag = res
    r.seconds = time.time() - t0
    return r


def _run_fenicsx(prob, mesh, wd, log=None):
    from ...core import native
    job = dict(prob, mesh=os.path.abspath(mesh.path), out=os.path.abspath(os.path.join(wd, "fx_out.npz")))
    jp = os.path.join(wd, "fx_job.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(job, fh)
    if os.path.exists(job["out"]):
        os.remove(job["out"])
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "fx_mag3d.py")
    r = native.run_python(script, [jp], cwd=wd, extra_env={"OMP_NUM_THREADS": "4"})
    with open(os.path.join(wd, "fenicsx.log"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write((r.stdout or "") + (r.stderr or ""))
    if log:
        log((r.stdout or "")[-2000:])
    if r.returncode != 0 or not os.path.exists(job["out"]):
        tail = ((r.stdout or "") + (r.stderr or "")).strip().splitlines()[-12:]
        raise RuntimeError("FEniCSx (magnetostatics) failed:\n" + "\n".join(tail))
    with np.load(job["out"]) as z:
        return {k: (z[k] if z[k].shape else z[k].item()) for k in z.files}


# ------------------------------------------------------------------------------------------------- geometry helpers
def shape10(lam):
    """Quadratic tetrahedron shape functions at barycentric coordinates lam (..., 4), node order corners 0-3 then
    edges (0-1)(1-2)(2-0)(0-3)(1-3)(2-3) (core.mesher canonical order). Returns (..., 10)."""
    l0, l1, l2, l3 = lam[..., 0], lam[..., 1], lam[..., 2], lam[..., 3]
    return np.stack([l0 * (2 * l0 - 1), l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), l3 * (2 * l3 - 1),
                     4 * l0 * l1, 4 * l1 * l2, 4 * l2 * l0, 4 * l0 * l3, 4 * l1 * l3, 4 * l2 * l3], axis=-1)


def _tet_quad(n=3):
    """Conical-product (Duffy) Gauss rule on the reference tetrahedron: barycentric points (q, 4), weights summing
    to 1 (multiply by the element volume)."""
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = 0.5 * (g + 1), 0.5 * w
    pts, wts = [], []
    for i in range(n):
        for j in range(n):
            for k in range(n):
                u, v, s = g[i], g[j], g[k]
                x = u
                y = v * (1 - u)
                z = s * (1 - u) * (1 - v)
                pts.append([1 - x - y - z, x, y, z])
                wts.append(w[i] * w[j] * w[k] * (1 - u) ** 2 * (1 - v) * 6.0)
    return np.array(pts), np.array(wts)


QP, QW = _tet_quad(3)


def tet_volumes(mesh):
    X = mesh.nodes[mesh.tets[:, :4]]
    return np.abs(np.einsum("ij,ij->i", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6.0


def plane_section(mesh, origin, normal, body=None):
    """The mesh cut by a plane: triangles (K, 3, 3) mm, the element of each and the barycentric coordinates of its
    three corners in that element (K, 3, 4). body: only that body's elements."""
    n = np.asarray(normal, float)
    n /= np.linalg.norm(n)
    T = mesh.tets[:, :4]
    sel = np.arange(len(T)) if body is None else np.where(mesh.tet_body == int(body))[0]
    s = (mesh.nodes[T[sel]] - np.asarray(origin, float)) @ n          # (k, 4)
    cut = sel[(s.min(1) < 0) & (s.max(1) > 0)]
    s = (mesh.nodes[T[cut]] - np.asarray(origin, float)) @ n
    tris, tets, lams = [], [], []
    E = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
    for k, e in enumerate(cut):
        pts, lam = [], []
        for i, j in E:
            if (s[k, i] < 0) != (s[k, j] < 0):
                t = s[k, i] / (s[k, i] - s[k, j])
                l_ = np.zeros(4)
                l_[i], l_[j] = 1 - t, t
                lam.append(l_)
                pts.append(l_ @ mesh.nodes[T[e]])
        pts, lam = np.array(pts), np.array(lam)
        if len(pts) == 4:                              # quadrilateral: order around its centre, two triangles
            c = pts.mean(0)
            ax = pts[0] - c
            ay = np.cross(n, ax)
            o = np.argsort(np.arctan2((pts - c) @ ay, (pts - c) @ ax))
            pts, lam = pts[o], lam[o]
            for q in ((0, 1, 2), (0, 2, 3)):
                tris.append(pts[list(q)])
                lams.append(lam[list(q)])
                tets.append(e)
        elif len(pts) == 3:
            tris.append(pts)
            lams.append(lam)
            tets.append(e)
    if not tris:
        return np.zeros((0, 3, 3)), np.zeros(0, int), np.zeros((0, 3, 4))
    return np.array(tris), np.array(tets), np.array(lams)


def section_flux(mesh, B_el, origin, normal, body=None, keep=None):
    """Flux of B through a plane section (Wb) and its area (mm^2): body = only that body; keep(centroids) -> bool
    mask to restrict the section further. Quadratic B integrated with a 6-point rule on each triangle."""
    tri, tet, lam = plane_section(mesh, origin, normal, body)
    if keep is not None and len(tri):
        k = keep(tri.mean(1))
        tri, tet, lam = tri[k], tet[k], lam[k]
    n = np.asarray(normal, float)
    n /= np.linalg.norm(n)
    area = 0.5 * np.linalg.norm(np.cross(tri[:, 1] - tri[:, 0], tri[:, 2] - tri[:, 0]), axis=1)
    a, b_ = 0.445948490915965, 0.091576213509771
    w1, w2 = 0.223381589678011, 0.109951743655322
    bc = np.array([[a, a, 1 - 2 * a], [a, 1 - 2 * a, a], [1 - 2 * a, a, a], [b_, b_, 1 - 2 * b_],
                   [b_, 1 - 2 * b_, b_], [1 - 2 * b_, b_, b_]])
    wq = np.array([w1] * 3 + [w2] * 3)
    lq = np.einsum("qi,kij->kqj", bc, lam)                           # (K, 6, 4)
    N = shape10(lq)                                                  # (K, 6, 10)
    Bq = np.einsum("kqn,knc->kqc", N, B_el[tet])                     # (K, 6, 3)
    flux = float(np.sum(area[:, None] * wq[None, :] * (Bq @ n)) * 1e-6)
    return flux, float(area.sum())


def locate(mesh, pts, prefer=None):
    """Element and barycentric coordinates of points (mm); -1 where outside the mesh. prefer: body tag to choose when
    a point lies on a face between bodies."""
    from scipy.spatial import cKDTree
    T = mesh.tets[:, :4]
    X = mesh.nodes[T]
    c = X.mean(1)
    tree = getattr(mesh, "_m3_tree", None)
    if tree is None:
        tree = mesh._m3_tree = cKDTree(c)
    pts = np.atleast_2d(np.asarray(pts, float))
    el = np.full(len(pts), -1)
    lam = np.zeros((len(pts), 4))
    k = min(64, len(T))
    _d, cand = tree.query(pts, k=k)
    for i, p in enumerate(pts):
        best, bl = None, -np.inf
        for e in cand[i]:
            A = np.column_stack([X[e, 1] - X[e, 0], X[e, 2] - X[e, 0], X[e, 3] - X[e, 0]])
            try:
                l3 = np.linalg.solve(A, p - X[e, 0])
            except np.linalg.LinAlgError:
                continue
            l_ = np.concatenate([[1 - l3.sum()], l3])
            mn = float(l_.min())
            if mn > -1e-9 and (prefer is None or mesh.tet_body[e] == prefer):
                best, bl = (e, l_), mn
                break
            if mn > bl:
                best, bl = (e, l_), mn
        if best is not None and bl > -1e-6:
            el[i], lam[i] = best
    return el, lam


def B_at(mesh, B_el, pts, prefer=None):
    """B (T) at points (mm); points on the removed side of a symmetry plane are mirrored into the model and B
    mirrored back: B(sigma x) = -sigma B(x) for 'normal' planes, +sigma B(x) for 'tangential' ones."""
    pts = np.atleast_2d(np.asarray(pts, float)).copy()
    flips = []
    for s in sym_planes(mesh):
        m_ = (pts[:, s["ax"]] - float(s["at"])) * s["keep"] < 0
        pts[m_] = _mirror(pts[m_], s)
        flips.append((s, m_))
    el, lam = locate(mesh, pts, prefer)
    out = np.full((len(el), 3), np.nan)
    ok = el >= 0
    if ok.any():
        out[ok] = np.einsum("kn,knc->kc", shape10(lam[ok]), B_el[el[ok]])
    for s, m_ in reversed(flips):
        out[m_, s["ax"]] *= -1.0                                  # sigma B
        if s["field"] == "normal":
            out[m_] *= -1.0
    return out


# ------------------------------------------------------------------------------------------------- post-processing
def H_of_B(prob, mesh, B_el):
    """Element-nodal H (A/m) from B, region by region."""
    H = B_el / MU0
    for r, g in prob["regions"].items():
        m_ = mesh.tet_body == int(r)
        if g["kind"] in ("linear",):
            H[m_] = B_el[m_] / (MU0 * g["mu_r"])
        elif g["kind"] == "magnet":
            H[m_] = (B_el[m_] - np.asarray(g["Br"])[None, None, :]) / (MU0 * g["mu_r"])
        elif g["kind"] == "nonlinear":
            cv = BHCurve(g["bh"])
            b = np.linalg.norm(B_el[m_], axis=2)
            H[m_] = B_el[m_] * cv.nu(b)[..., None]
    return H


def energy(prob, mesh, B_el):
    """Stored energy (J): integral of w = integral_0^B H . dB (linear: |B|^2 / 2 mu; magnets: mu |H|^2 / 2, measured
    from H = 0; B-H curves: the curve's integral)."""
    vol = tet_volumes(mesh) * 1e-9
    N = shape10(QP)                                                   # (q, 10)
    Bq = np.einsum("qn,enc->eqc", N, B_el)                            # (E, q, 3)
    w = np.zeros(Bq.shape[:2])
    for r, g in prob["regions"].items():
        m_ = mesh.tet_body == int(r)
        if g["kind"] == "nonlinear":
            w[m_] = BHCurve(g["bh"]).energy(np.linalg.norm(Bq[m_], axis=2))
        elif g["kind"] == "magnet":
            d = Bq[m_] - np.asarray(g["Br"])[None, None, :]
            w[m_] = (d * d).sum(2) / (2 * MU0 * g["mu_r"])
        else:
            w[m_] = (Bq[m_] ** 2).sum(2) / (2 * MU0 * g.get("mu_r", 1.0))
    return float(np.sum(vol[:, None] * QW[None, :] * w))


def force(prob, mesh, B_el, body, shell=None):
    """Force (N) on a body: Maxwell stress T = (B B - |B|^2 I / 2) / mu0 in the air around it, in the volume
    ('eggshell') form F = -integral_air T . grad g dV with g = 1 on the body falling linearly to 0 at the distance
    `shell` (default: 0.45 x the gap to the nearest other body, at most half the body's size). Symmetry planes: a
    body cut by one gets the whole body's force F + sigma F (the mirror half's force is the mirror image); the shell
    of a body that does not reach a plane stays short of it (0.9 x the distance: its mirror image is another body)."""
    from scipy.spatial import cKDTree
    T4 = mesh.tets[:, :4]
    tb = mesh.tet_body
    P = mesh.nodes
    on = np.unique(T4[tb == int(body)])
    others = np.unique(T4[(tb != int(body)) & (tb != AIR_TAG)])
    others = np.setdiff1d(others, on)
    size = float(np.ptp(P[on], axis=0).max())
    sp = sym_planes(mesh)
    touched = [s for s in sp if _touches(mesh, s, P[on])]
    if shell is None:
        gap = float(cKDTree(P[on]).query(P[others])[0].min()) if len(others) else np.inf
        shell = min(0.45 * gap, 0.5 * size)
        for s in sp:
            if s not in touched:
                shell = min(shell, 0.9 * float(np.min(np.abs(P[on, s["ax"]] - float(s["at"])))))
    d, _ = cKDTree(P[on]).query(P)
    g = np.clip(1.0 - d / shell, 0.0, 1.0)
    g[on] = 1.0
    ge = g[T4]
    air = (tb == AIR_TAG) & (ge.max(1) > 0) & (ge.min(1) < 1)
    if np.any((tb != AIR_TAG) & (tb != int(body)) & (ge.max(1) > 0)):
        raise ValueError("force shell reaches another body")
    X = P[T4[air]]
    J = np.stack([X[:, 1] - X[:, 0], X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]], axis=2)   # columns
    Jinv = np.linalg.inv(J)
    dg = np.stack([ge[air, 1] - ge[air, 0], ge[air, 2] - ge[air, 0], ge[air, 3] - ge[air, 0]], axis=1)
    grad = np.einsum("eij,ei->ej", Jinv, dg)                          # (E, 3) 1/mm
    vol = np.abs(np.linalg.det(J)) / 6.0
    N = shape10(QP)
    Bq = np.einsum("qn,enc->eqc", N, B_el[air])
    b2 = (Bq * Bq).sum(2)
    TS = (Bq[..., :, None] * Bq[..., None, :] - 0.5 * b2[..., None, None] * np.eye(3)) / MU0   # (E, q, 3, 3) Pa
    Tg = np.einsum("eqij,ej->eqi", TS, grad)
    F = -np.einsum("e,q,eqi->i", vol, QW, Tg) * 1e-6                 # Pa * mm^2 -> N
    # elements across the shell (the force is only as good as B in it: fewer than two -> refine the mesh)
    h_loc = float(np.median(np.cbrt(6.0 * vol * np.sqrt(2.0))))      # edge of a regular tetrahedron of that volume
    force.last_layers = shell / max(h_loc, 1e-300)
    # the size of the stresses that cancel in F (integral |T| |grad g| dV): a difference of forces is measured
    # against max(|F|, 1e-2 of it) - a body in a uniform field has F = 0 out of stresses of thousands of newtons
    S = float(np.einsum("e,q,eq->", vol, QW, np.linalg.norm(TS, axis=(2, 3)) * np.linalg.norm(grad, axis=1)[:, None])
              * 1e-6)
    for s in touched:                                  # the mirror half: F + sigma F
        F = 2.0 * F
        F[s["ax"]] = 0.0
        S *= 2.0
    return F, shell, S


def nodal_by_body(mesh, F_el):
    """Per-body nodal average of an element-nodal field: (points, values, body of each point) with the nodes of each
    body repeated (fields jump between bodies)."""
    pts, vals, bods = [], [], []
    for b in mesh.bodies:
        m_ = mesh.tet_body == b
        T = mesh.tets[m_]
        nodes, inv = np.unique(T.ravel(), return_inverse=True)
        acc = np.zeros((len(nodes),) + F_el.shape[2:])
        cnt = np.zeros(len(nodes))
        np.add.at(acc, inv, F_el[m_].reshape((-1,) + F_el.shape[2:]))
        np.add.at(cnt, inv, 1.0)
        pts.append(nodes)
        vals.append(acc / cnt.reshape((-1,) + (1,) * (acc.ndim - 1)))
        bods.append(np.full(len(nodes), b))
    return np.concatenate(pts), np.concatenate(vals), np.concatenate(bods)


def evaluate(st, prob, mesh, sol):
    """Everything shown and compared, from a solver's element-nodal B (the same code for every solver)."""
    m = settings(st)
    B = np.asarray(sol["B_el"], float)
    out = {"solver": str(sol.get("solver", "")), "B_el": B.astype(np.float32)}
    H = H_of_B(prob, mesh, B)
    out["H_el"] = H.astype(np.float32)
    out["energy"] = energy(prob, mesh, B) * 2.0 ** len(sym_planes(mesh))      # the whole model
    out["symmetry"] = [{"axis": p["axis"], "at": float(p["at"]), "field": p["field"]} for p in sym_planes(mesh)]
    vol = tet_volumes(mesh)
    N = shape10(QP)
    names = dict(zip(mesh.bodies, mesh.body_names))
    mean_b, max_b = {}, {}
    for b in mesh.bodies:
        if b == AIR_TAG:
            continue
        mk = mesh.tet_body == b
        bq = np.linalg.norm(np.einsum("qn,enc->eqc", N, B[mk]), axis=2)
        mean_b[int(b)] = float(np.sum(vol[mk, None] * QW[None, :] * bq) / np.sum(vol[mk]))
        max_b[int(b)] = float(np.linalg.norm(B[mk], axis=2).max())
    out["mean_B"], out["max_B"] = mean_b, max_b
    out["names"] = {int(k): str(v) for k, v in names.items()}
    if m["probes"]:
        out["probe_pts"] = np.asarray(m["probes"], float)
        out["probe_B"] = B_at(mesh, B, m["probes"])
    fb = m["forces"]
    if fb is None:
        # every body that can feel a force: not the coils, and not a body of air (no magnetisation, no current - its
        # force is 0 and the Maxwell stress integral only noise, compared between the solvers; review 2026-12-24)
        fb = [int(b) for b in mesh.bodies if b != AIR_TAG and prob["regions"][str(b)]["kind"] not in ("coil", "air")]
    forces, bad = {}, {}
    for b in fb:
        try:
            F, sh, S = force(prob, mesh, B, int(b))
            forces[int(b)] = (F.tolist(), sh, S, float(force.last_layers))
        except ValueError as e:
            bad[int(b)] = str(e)
    out["forces"] = forces
    out["force_errors"] = bad                   # shown; a force the user asked for keeps the verdict from 'verified'
    out["forces_asked"] = m["forces"] is not None
    out["newton"] = int(sol.get("newton", 0) or 0)
    return out


# ------------------------------------------------------------------------------------------------- outputs
def key_outputs(st, r) -> dict:
    """The numbers compared between solvers (name -> value)."""
    res = getattr(r, "mag", None) or {}
    out = {}
    if res.get("energy") is not None:
        out["stored energy (J)"] = float(res["energy"])
    names = res.get("names", {})
    for b, v in (res.get("mean_B") or {}).items():
        out[f"mean |B| in {names.get(int(b), b)} (T)"] = v
    pb = res.get("probe_B")
    if pb is not None:
        for i, B in enumerate(pb):
            if np.all(np.isfinite(B)):
                out[f"|B| at probe {i + 1} (T)"] = float(np.linalg.norm(B))
    for b, fv in (res.get("forces") or {}).items():
        for c, ax in enumerate("xyz"):
            out[f"force on {names.get(int(b), b)}, F{ax} (N)"] = float(fv[0][c])
    return out


def force_scales(r) -> dict:
    """Body name -> 1e-2 x the Maxwell stress scale of its force (the floor of a force comparison)."""
    res = getattr(r, "mag", None) or {}
    names = res.get("names", {})
    return {str(names.get(int(b), b)): 1e-2 * float(fv[2]) for b, fv in (res.get("forces") or {}).items()}


def tol_of(key):
    for end, t in TOLS.items():
        if key.endswith(end):
            return t
    return 0.03


def _scale(key, outs, floors=None):
    """The size a difference is measured against: the largest |value| of the key's group (forces: the body's force
    magnitude; probes: the largest probe |B|; else the value itself)."""
    vals = []
    if key.startswith("force on "):
        stem = key.rsplit(", F", 1)[0]
        for o in outs.values():
            f = [o.get(f"{stem}, F{a} (N)") for a in "xyz"]
            if all(x is not None for x in f):
                vals.append(float(np.linalg.norm(f)))
        for fl in (floors or []):
            nm = stem[len("force on "):]
            if nm in fl:
                vals.append(fl[nm])
    elif key.startswith("|B| at probe"):
        for o in outs.values():
            vals += [abs(v) for k, v in o.items() if k.startswith("|B| at probe")]
    else:
        vals = [abs(o[key]) for o in outs.values() if o.get(key) is not None]
    return max(vals) if vals else 1.0


def _turned(results, i):
    """Largest difference (T) of the field vector at probe i between two solvers. Until 2026-12-27 its size alone was
    compared: a field to the opposite side passed as VERIFIED."""
    B = [np.asarray(r.mag["probe_B"][i], float) for r in results if (getattr(r, "mag", None) or {}).get("probe_B") is not None]
    B = [b for b in B if np.isfinite(b).all()]
    return max((float(np.linalg.norm(a - b)) for n, a in enumerate(B) for b in B[n + 1:]), default=0.0)


from ...core.agree import clean, spread as _spread  # noqa: E402


def verdict(st, results):
    """(status, names, rows, worst): each output within its tolerance (energy 2 %, |B| 3 %, forces 5 %) of the
    group's scale; worst = the largest difference as a fraction of its tolerance."""
    outs = {r.solver: key_outputs(st, r) for r in results}
    floors = [force_scales(r) for r in results]
    keys = list(dict.fromkeys(k for o in outs.values() for k in o))
    rows, worst, within = [], 0.0, True
    for k in keys:
        vals = clean([outs[s].get(k) for s in outs])
        v = [x for x in vals if x is not None]
        spread = None
        if len(v) >= 2:
            spread = _spread(v, _scale(k, outs, floors) or 1.0)
            if k.startswith("|B| at probe"):
                spread = max(spread, _turned(results, int(k.split()[3]) - 1) / (_scale(k, outs, floors) or 1.0))
            worst = max(worst, spread / tol_of(k))
            within = within and spread <= tol_of(k)
        rows.append((k, vals, spread))
    compared = [sp for _k, _v, sp in rows if sp is not None]
    lone = [k for k, v, sp in rows if sp is None and any(x is not None for x in v)]
    if len(results) < 2 or not compared:
        status = "single"
    elif not within:
        status = "disagree"
    elif lone or any((getattr(r, "mag", None) or {}).get("forces_asked") and
                     (getattr(r, "mag", None) or {}).get("force_errors") for r in results):
        status = "partial"
    else:
        status = "verified"
    return status, list(outs), rows, worst
