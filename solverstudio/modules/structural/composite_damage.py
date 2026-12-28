"""Composite damage study (close-out item C6): failure initiation and progressive ply damage of a layered laminate.

The part is the Composite panel's laminate (structural/laminate.py: plies cut into the mesh, each element in one ply
with that ply's material axes; flat, cylinder or sphere layups) with the five strengths Xt, Xc, Yt, Yc, S12.
st.damage holds the settings (DEFAULTS below):
  method     "discount"  ply discount: a ply mode that fails loses its stiffness at once (fibre failure: the whole
                         ply; matrix failure: transverse and shear stiffness);
             "cdm"       continuum damage: Matzenmiller-Lubliner-Taylor stiffness with four damage variables, each
                         softening after Hashin initiation, the fracture energies Gft, Gfc, Gmt, Gmc (N/mm)
                         regularised by the element's characteristic length (lc > 0: that length in mm; 0: what the
                         element measures across the crack - along the fibre for the fibre modes, across it for the
                         matrix modes; until 2026-12-25 the cube root of its volume, which gave off 1.8 to 3.6 G);
  softening  "linear" (Lapczyk-Hurtado / Abaqus) | "exponential" (Maimi et al., NASA/TM-2006-214282: the same
             energy, twice the initial softening slope) - continuum damage;
  crack_band "lower" an element too large for its fracture energy (one stress component: larger than 2 E G / X^2)
             starts at the lowered strength that energy allows (sqrt(2 E G / Lc), TM eq. 41) | "keep" it keeps its
             strength and fails at once when that is reached (more energy dissipated - for coarse elements away
             from the damage);
  dT, cte1, cte2  residual thermal stress (curing): the temperature change dT (degC) applied first with no load,
             the ply's expansion coefficients along / across the fibre in 1e-6 / degC (cte3 = cte2). The part cures
             free: only the supports square to a flat face (symmetry planes) act (cure_supports); clamps, grips
             and the load take hold of the cured shape;
  visc       viscous regularisation (Abaqus: d_v' = (d - d_v) / visc, the stiffness takes d_v) in units of the
             whole load ramp (pseudo-time = driver / end of the driver); 0 = none. A local unstable step (a matrix
             crack popping in) has no static solution next to the last one: with a small viscosity the halved
             steps converge, and visc -> 0 gives the rate-independent answer;
  criterion  "hashin" | "puck" (initiation; continuum damage always uses Hashin's modes);
  control    "load"      the study's loads times a load factor (up to the ultimate load: the peak);
             "disp"      the faces of the (one) Force load move along its axis direction, 0 .. x_max mm (the
                         curve goes past the peak; the reaction is the load);
             "coupon"    a flat laminate under uniform in-plane resultants N = (Nx, Ny, Nxy) N/mm grown in
                         proportion (strain control of one resultant's strain with coupon_ctrl): the in-plane
                         displacement of every node follows three macro strains of the whole part (the through-
                         thickness displacement is free), so the plies carry the uniform stresses of classical
                         lamination theory - the virtual coupon test (no free edges);
  x_max      end of the driver (load control: load factor, 0 = until failure; disp: mm; coupon strain control:
             strain), steps (increments of continuum damage; load control: per first-ply load).
Solvers (two independent implementations of the same equations, each assembling its own matrices from the mesh):
  scikit-fem (cd_skfem.py; the ply law from clt.py, shared with the exact CLT reference) and FEniCSx (cd_fenicsx.py,
  DOLFINx of the Windows solver pack, its own ply law, Bond-matrix rotation, UFL stiffness form).
Every damage point is one element (in 2-D membrane jobs one element and ply); its damage is evaluated from the strain
at the element centroid, but starts where the criterion is reached first: in a 10-node element at one of its corners.
Equilibrium: secant iterations (Anderson-accelerated); under a driven displacement / strain
a step that does not converge is halved (from the last converged state) up to 6 times, the ultimate load is the
largest load of the converged points. Limits: plane-stress ply criteria (the plies' true in-plane stresses, but no
through-thickness stress in the criteria), no delamination, small strains, no buckling, quasi-static (no dynamics after
an unstable failure: the curve past it is marked approximate).
"""
from __future__ import annotations

import json
import os
import time

import numpy as np

SOLVERS = ("scikit-fem", "FEniCSx")
DEFAULTS = {"method": "discount", "criterion": "hashin", "control": "load", "x_max": 0.0, "steps": 50, "lc": 0.0,
            "alpha": 0.0, "ST": 0.0, "Gft": 0.0, "Gfc": 0.0, "Gmt": 0.0, "Gmc": 0.0, "p_pl_t": 0.0, "p_pl_c": 0.0,
            "N": [100.0, 0.0, 0.0], "coupon_ctrl": None, "batch": 0.01, "softening": "linear",
            "crack_band": "lower", "dT": 0.0, "cte1": 0.0, "cte2": 0.0, "visc": 0.0}
METHODS = {"discount": "Ply discount (instant stiffness loss)",
           "cdm": "Continuum damage (energy-based softening, mesh-regularised)"}
SOFTENING = {"linear": "Linear (Abaqus)", "exponential": "Exponential (Maimí et al.)"}
CRACK_BAND = {"lower": "Lower its strength (energy kept)", "keep": "Keep its strength (fails at once)"}
CRITERIA = {"hashin": "Hashin (fibre / matrix, tension / compression)", "puck": "Puck (fibre fracture, IFF A / B / C)"}
VISC_MAX = 0.005     # largest viscous delay taken (a fraction of the load ramp): research 12e, an open hole's strength
#                       read 465.6 / 493.8 / 602.1 MPa with 0.001 / 0.003 / 0.01
VISC_SHARE = 0.05    # part of the ultimate load that the viscous delay may carry before the result is no solution
CONTROLS = {"load": "Load control: the study's loads x a load factor",
            "disp": "Displacement control: the Force load's faces move along its axis",
            "coupon": "Laminate coupon: uniform in-plane resultants Nx, Ny, Nxy"}


def settings(st) -> dict:
    c = dict(DEFAULTS)
    c.update({k: v for k, v in (getattr(st, "damage", None) or {}).items() if v is not None or k == "coupon_ctrl"})
    return c


def available():
    import importlib.util
    out = []
    if importlib.util.find_spec("skfem") is not None:
        out.append("scikit-fem")
    try:
        from ...core import native
        if native.has("fenicsx") and native.has("gcc"):
            out.append("FEniCSx")
    except Exception:  # noqa: BLE001
        pass
    return out


def _axis_of(v):
    v = np.asarray(v, float)
    n = np.linalg.norm(v)
    if n == 0:
        return None
    k = int(np.argmax(np.abs(v)))
    return k if abs(v[k]) / n > 0.9999 else None


def _outer_tris(mesh):
    """(K, 3) corner triangles of the part's outer surface (a mesh cut into plies also lists the plies' interfaces)."""
    T = np.asarray(mesh.tets)
    if not len(T):
        return np.asarray(mesh.tris)[:, :3]
    F = np.concatenate([T[:, [0, 2, 1]], T[:, [0, 1, 3]], T[:, [1, 2, 3]], T[:, [0, 3, 2]]])
    _u, first, count = np.unique(np.sort(F, axis=1), axis=0, return_index=True, return_counts=True)
    return F[first[count == 1]]


def plain_plate(mesh, o) -> bool:
    """True for a plain flat plate: constant thickness, no hole, notch or pocket, outline curving outwards only - the
    part whose plies all carry the uniform strain of the laminate coupon. Every triangle lies in the top or the bottom
    face, or all its corners are on the outline (a round rim's triangles lean a little: they need not be upright)."""
    from scipy.spatial import ConvexHull
    from .common import tri_area_normal
    from .ortho import axes
    e1, e2, n = axes(o)
    X, T = np.asarray(mesh.nodes, float), _outer_tris(mesh)
    size = float(np.ptp(X, axis=0).max())
    nv = tri_area_normal(X, T)
    area = np.linalg.norm(nv, axis=1)
    ok = area > 1e-14 * size ** 2
    T, tilt = T[ok], np.abs(nv @ n)[ok] / area[ok]
    z = X @ n
    zt = z[T]
    lid = (tilt > 1 - 1e-6) & ((np.abs(zt - z.min()) < 1e-6 * size).all(axis=1) |
                               (np.abs(zt - z.max()) < 1e-6 * size).all(axis=1))
    if lid.all() or not lid.any():
        return False
    xy = np.column_stack([X @ e1, X @ e2])
    hull = ConvexHull(xy[np.unique(T)]).equations
    # all the rest on the outline: the wall of a hole, the floor of a pocket or a step, a chamfer, a dome are not
    rim = xy[np.unique(T[~lid])]
    return bool(np.abs(rim @ hull[:, :2].T + hull[:, 2]).min(axis=1).max() < 1e-5 * size)


def bends(o, p) -> bool:
    """True when the laminate bends or twists under an in-plane load (its B matrix is not zero: plies not mirrored about
    the middle)."""
    from . import clt, laminate
    pl = laminate.plies(o)
    A, B, _D = clt.abd(pl, [clt.Q0(p)] * len(pl))
    return bool(np.abs(B).max() > 1e-6 * np.abs(A).max() * sum(t for t, _a in pl))


def edge_spread(o, p, mesh, faces, direction) -> float:
    """How unevenly a Force along `direction` meets the plies on these faces: 1 - (softest / stiffest ply along the force)
    where it pulls in the laminate's plane on a cut edge; 0 where it presses on a ply's surface, or the plies are
    equally stiff that way."""
    from . import clt, laminate
    from .common import tri_area_normal
    from .ortho import axes
    X, T = np.asarray(mesh.nodes, float), mesh.face_tris(faces)[:, :3]
    pl = laminate.plies(o)
    if not len(T) or len(pl) < 2:
        return 0.0
    nv, cen = tri_area_normal(X, T), X[T].mean(axis=1)
    nv = nv / np.maximum(np.linalg.norm(nv, axis=1), 1e-300)[:, None]
    if laminate.is_cyl(o):
        ax = [laminate.cyl_material_axes(o, cen, a) for _t, a in pl]
    else:
        ax = [np.broadcast_to(axes(q), (len(cen), 3, 3)) for q in laminate.ply_orthos(o)]
        n, b = laminate.stack(o, X)
        z = X[T] @ n
        ax = [a for k, a in enumerate(ax) if min(b[k + 1], z.max()) - max(b[k], z.min()) > 1e-3 * (b[k + 1] - b[k])]
        if len(ax) < 2:
            return 0.0
    a3 = ax[0][:, 2]
    d = np.asarray(direction, float) / np.linalg.norm(direction)
    di = d - (a3 @ d)[:, None] * a3
    size = np.linalg.norm(di, axis=1)
    on = (np.abs((nv * a3).sum(axis=1)) < 0.9) & (size > 0.05)          # a cut edge, pulled or sheared in its plane
    if not on.any():
        return 0.0
    Q = clt.Q0(p)
    c2 = np.array([((a[on, 0] * di[on]).sum(axis=1) / size[on]) ** 2 for a in ax])
    E = Q[0, 0] * c2 ** 2 + 2 * (Q[0, 1] + 2 * Q[2, 2]) * c2 * (1 - c2) + Q[1, 1] * (1 - c2) ** 2
    return float((1 - E.min(axis=0) / E.max(axis=0)).max())


def issues(st, mesh=None) -> list:
    """What stops a composite damage run (plain words)."""
    from . import laminate, clt, ortho
    out = []
    if st.type != "composite_damage":
        return out
    c = settings(st)
    o = st.ortho or {}
    if not o or not laminate.has_layup(o):
        out.append("Composite damage needs a layered laminate: switch on the Composite material and enter the plies.")
        return out
    p = clt.ply_props(o, c)
    try:             # (the Composite panel refuses these too; a study file or a script does not pass there)
        ortho.local_C({k: p[k] / (1.0 if k.startswith("nu") else 1e3)
                       for k in ("E1", "E2", "E3", "nu12", "nu13", "nu23", "G12", "G13", "G23")})
        ortho.axes(o)
    except ValueError as e:
        return [str(e)]
    if not clt.has_strengths(p):
        out.append("Enter the five strengths Xt, Xc, Yt, Yc and S12 (Composite panel).")
    if c["method"] not in METHODS:
        out.append("Damage model: ply discount or continuum damage.")
    if c["criterion"] not in CRITERIA:
        out.append("Initiation criterion: Hashin or Puck.")
    if c["method"] == "cdm":
        if c["criterion"] != "hashin":
            out.append("Continuum damage uses Hashin's four modes for initiation: choose Hashin (Puck works with ply "
                       "discount).")
        if any(float(c[k] or 0) <= 0 for k in ("Gft", "Gfc", "Gmt", "Gmc")):
            out.append("Continuum damage needs the four fracture energies Gft, Gfc, Gmt, Gmc (N/mm = kJ/m²).")
        if c["softening"] not in SOFTENING:
            out.append("Softening after initiation: linear or exponential.")
        if c["crack_band"] not in CRACK_BAND:
            out.append("Elements larger than the crack band: lower their strength or keep it.")
        try:
            if not 0 <= float(c["visc"] or 0) <= VISC_MAX:
                # (2026-12-25: up to 1 was taken; the delay carries load of its own)
                out.append(f"Viscous regularisation η: 0 to {VISC_MAX:g}. A longer delay makes the laminate look stronger: "
                           "an open-hole specimen gained 29 % from 0.001 to 0.01. Try 0.001 first.")
        except (TypeError, ValueError):
            out.append("Viscous regularisation: a number.")
    try:
        dT, a1, a2 = (float(c[k] or 0) for k in ("dT", "cte1", "cte2"))
    except (TypeError, ValueError):
        dT, a1, a2 = 1.0, 0.0, 0.0
    if dT != 0 and a1 == 0 and a2 == 0:
        out.append("Residual thermal stress: give the ply's thermal expansion along and across the fibre "
                   "(1e-6 / °C), or set the temperature change to 0.")
    if c["control"] not in CONTROLS:
        out.append("Loading: load, displacement or laminate coupon control.")
    if getattr(st, "element", "tet") == "hex":
        out.append("Composite damage runs on tetrahedra.")
    elif c["control"] != "coupon" and not getattr(st, "quadratic", True):
        # 2026-12-25: taken without a word; a bent plate then held XX times its first-ply load. The coupon's uniform strain
        # is exact in any element
        out.append("Composite damage of a part needs the 10-node elements (Mesh > High quality). The 4-node draft elements "
                   "are too stiff in bending: the part would seem to carry far more than it does.")
    mech = [l for l in st.loads if l.kind in ("force", "pressure", "gravity")]
    try:
        neg = float(c["x_max"] or 0) < 0
    except (TypeError, ValueError):
        neg = False
    if neg and (c["control"] == "load" or (c["control"] == "coupon" and c["coupon_ctrl"] is None)):
        # review 2026-12-24: a negative end of a load factor was taken and no ply ever failed (the solvers grow the
        # load factor from 0 upwards) - the opposite direction is the load's own
        out.append("Load control: the end of the load is a load factor - 0 (until failure) or above; for the opposite "
                   "direction turn the load (or the resultants) round.")
    if c["control"] == "load":
        if not [l for l in mech if l.kind in ("force", "pressure")]:
            out.append("Load control: add a Force or Pressure load (it is scaled by the load factor).")
        if not st.fixtures:
            out.append("Load control: add fixtures that hold the part.")
        # 2026-12-25: a Force is spread evenly over its face; on the cut edge of a laminate that gives the soft plies as
        # much stress as the stiff ones: a [0/90]s strip in tension failed at XX of its real first-ply load
        for l_ in mech if mesh is not None and clt.has_strengths(p) else []:
            try:
                uneven = edge_spread(o, p, mesh, l_.faces, l_.direction) if l_.kind == "force" else 0.0
            except ValueError as e:                        # the plies do not fill the part
                out.append(str(e))
                break
            if uneven > 0.05:
                out.append(f"Load control: the Force '{l_.name or 'Force'}' pulls on a cut edge of the laminate, where stiff "
                           "and soft plies lie side by side. Spread evenly it would overload the soft ones there, and the "
                           "part would seem to fail far too early. Choose displacement control (Damage panel): it moves "
                           "the edge like a grip and gives the same first-ply and ultimate load.")
    if c["control"] == "disp":
        f = [l for l in st.loads if l.kind == "force"]
        if len(f) != 1 or len(mech) != 1:
            out.append("Displacement control: give exactly one Force load - its faces are moved along its direction "
                       "(its value is not used).")
        elif _axis_of(f[0].direction) is None:
            out.append("Displacement control: the Force direction must be along X, Y or Z.")
        if neg or (c["method"] == "cdm" and float(c["x_max"] or 0) == 0):
            # (ply discount runs until failure with 0, as the field says - refused until 2026-12-25)
            out.append("Displacement control: give the largest displacement (mm, along the Force direction)."
                       + ("" if neg else " Not known yet: run ply discount with 0 (until failure) first and give about "
                          "1.5 times the displacement it finds."))
        if not st.fixtures:
            out.append("Displacement control: add fixtures that hold the part.")
    if c["control"] == "coupon":
        if laminate.is_cyl(o):
            # (2026-12-25: the two dome layups were let through and run as if they were flat)
            out.append("Laminate coupon: a flat layup is needed (not one wound on a cylinder, a sphere or a dome). For the "
                       "curved part itself use load control with its own fixtures and pressure.")
        else:
            from .ortho import axes
            if _axis_of(axes(o)[2]) is None:
                out.append("Laminate coupon: the stacking direction (axis 3 = 1 x 2) must be along X, Y or Z.")
            elif mesh is not None and not plain_plate(mesh, o):
                # 2026-12-25: the coupon's uniform strain passes over every hole; the plain laminate's strength came back
                # as VERIFIED for a plate with a hole
                out.append("Laminate coupon: this part is not a plain plate. It has a hole, a notch, a pocket, a chamfer or "
                           "an edge that curves inwards, and the coupon check would pass over it. For this part choose "
                           "displacement control; for the strength of the plain laminate use a rectangular block.")
            if bends(o, p):
                # 2026-12-25: the coupon keeps the laminate flat, which nothing said
                out.append("Laminate coupon: the plies are not mirrored about the middle, so this laminate bends when it is "
                           "pulled. The coupon check keeps it flat and would give too much strength. Make the layup "
                           "symmetric, or load the part itself with displacement control. (If the structure does keep it "
                           "flat: enter the plies followed by their mirror image, and twice the load.)")
        N = np.asarray(c["N"], float)
        if not np.any(N):
            out.append("Laminate coupon: give the resultants Nx, Ny, Nxy (N/mm).")
        if c["coupon_ctrl"] is not None and np.count_nonzero(N) != 1:
            out.append("Laminate coupon, strain control: give one non-zero resultant (its strain is driven).")
        if c["coupon_ctrl"] is not None and float(c["x_max"] or 0) == 0:
            out.append("Laminate coupon, strain control: give the end strain (negative for compression).")
    if any(l.kind == "gravity" for l in st.loads):
        out.append("Gravity is not scaled in a damage study: remove it.")
    if int(c["steps"]) < 1:
        out.append("Give at least one increment.")
    if mesh is not None and len(getattr(mesh, "tets", [])) and getattr(mesh, "tet_ply", None) is None and \
            len(laminate.plies(o)) > 1:
        out.append("Mesh the part again (the mesh was made without the layup).")
    return out


# ------------------------------------------------------------------------------------------ job
def material_axes(st, mesh) -> np.ndarray:
    """(M, 3, 3) rows = material axes 1, 2, 3 of every element in global coordinates (its ply's)."""
    from . import laminate
    from .ortho import axes
    o = st.ortho
    tp = laminate.tet_ply(mesh, o)
    R = np.zeros((len(mesh.tets), 3, 3))
    if laminate.is_cyl(o):
        cen = mesh.nodes[mesh.tets[:, :4]].mean(axis=1)
        for k, (_t, a) in enumerate(laminate.plies(o)):
            sel = tp == k
            R[sel] = laminate.cyl_material_axes(o, cen[sel], a)
        return R
    for k, q in enumerate(laminate.ply_orthos(o)):
        R[tp == k] = axes(q)
    return R


def cure_supports(mesh, held, ctl, flat_drive) -> dict:
    """The supports while the laminate cures (job "cure"): {"fix", "control"}. held [(faces, components)] = the study's
    fixtures: only the component square to a flat face stays (a symmetry plane stays plane, the rest of the face slides);
    the moved face stays plane too and goes along freely (flat_drive), any other grip lets go. What rigid motion is then
    left is taken by single pins - as many as there are motions, so they carry no force.
    2026-12-25: the study's fixtures held the part while it shrank: at a Fixed face the curing alone (IM7-8552, -155
    degC) put 36 MPa across the fibres where the part is said to cure free."""
    from .common import face_node_ids, roller_axis
    fix = []
    for faces, comps in held:
        for f in faces:
            k = roller_axis(mesh, [f], strict=False)
            if k is not None and int(k) in comps:
                fix.append({"nodes": face_node_ids(mesh, [f]).tolist(), "comps": [int(k)]})
    if ctl["kind"] == "coupon":
        return {"fix": [], "control": ctl}
    X = np.asarray(mesh.nodes, float)
    r = (X - X.mean(axis=0)) / float(np.ptp(X, axis=0).max())

    def moves(nodes, c):
        """(n, 6) displacement component c of the nodes in the six rigid motions."""
        out = np.zeros((len(nodes), 6))
        out[:, c] = 1.0
        a, b = (c + 1) % 3, (c + 2) % 3                     # (w x r)_c = w_a r_b - w_b r_a
        out[:, 3 + a], out[:, 3 + b] = r[nodes][:, b], -r[nodes][:, a]
        return out
    G = np.zeros((6, 6))
    for q in fix:
        for c in q["comps"]:
            A = moves(np.asarray(q["nodes"], np.int64), c)
            G += A.T @ A / len(A)
    driven = np.zeros(len(X), bool)
    if ctl["kind"] == "disp" and flat_drive:
        A = moves(np.asarray(ctl["nodes"], np.int64), ctl["comp"])
        A = A - A.mean(axis=0)
        G += A.T @ A / len(A)
        driven[np.asarray(ctl["nodes"], np.int64)] = True
    cand = np.unique(mesh.tets[:, :4])
    cand = cand[~driven[cand]]
    while True:
        w, V = np.linalg.eigh(G)
        left = V[:, w < 1e-9 * max(w.max(), 1.0)]           # the rigid motions still possible
        if not left.shape[1]:
            break
        gain = np.stack([np.linalg.norm(moves(cand, c) @ left, axis=1) for c in range(3)])
        c, k = np.unravel_index(int(np.argmax(gain)), gain.shape)
        fix.append({"nodes": [int(cand[k])], "comps": [int(c)]})
        A = moves(cand[[k]], int(c))
        G += A.T @ A
    return {"fix": fix, "control": ctl if ctl["kind"] == "disp" and flat_drive else {"kind": "load"}}


def _inward(mesh, faces):
    """Nodes of the faces and the unit vectors into the part there (the mean of the triangles around a node)."""
    from .common import face_tri6, tri_area_normal
    t = face_tri6(mesh, faces)
    n = tri_area_normal(mesh.nodes, t[:, :3])
    v = np.zeros((len(mesh.nodes), 3))
    for j in range(t.shape[1]):
        np.add.at(v, t[:, j], -n)
    nodes = np.unique(t.ravel())
    return nodes, v[nodes] / np.maximum(np.linalg.norm(v[nodes], axis=1), 1e-300)[:, None]


def job_for(st, mesh, workdir):
    """The solver-neutral job (dict) and its arrays (dict) of a 3-D composite damage study."""
    from . import clt, laminate
    from .common import face_node_ids, roller_axis
    from .ortho import axes
    probs = issues(st, mesh)
    if probs:
        raise ValueError("\n".join(probs))
    c = settings(st)
    p = clt.ply_props(st.ortho, c)
    fix, held = [], []
    for fx in st.fixtures:
        nodes = face_node_ids(mesh, fx.faces).tolist()
        if fx.kind == "fixed":
            comps = [0, 1, 2]
        elif fx.kind in ("fix_x", "fix_y", "fix_z"):
            comps = ["xyz".index(fx.kind[-1])]
        elif fx.kind == "roller":
            ax_r = roller_axis(mesh, fx.faces, strict=False)
            if ax_r is None:
                # review 2026-12-24: the strict form raised SystemExit here, in the run's worker thread (which catches
                # Exception only) - the run dialog hung
                raise ValueError(f"Roller/Slider '{fx.name or 'Roller'}': the solvers take a roller on a flat face "
                                 "normal to X, Y or Z only - pick flat faces, or use Fixed X / Y / Z.")
            comps = [int(ax_r)]
        else:
            continue
        fix.append({"nodes": nodes, "comps": comps})
        held.append((fx.faces, comps))
    loads = []
    probe = None
    ctl = {"kind": c["control"]}
    for ld in st.loads:
        if ld.kind == "force":
            d = np.asarray(ld.direction, float)
            d = d / np.linalg.norm(d)
            # (over the curved area the solvers integrate on: with the flat triangles' a force on a round face came out
            # 1.1 % too large at 12 elements per circle - 2026-12-25)
            loads.append({"kind": "traction", "tris": mesh.face_tris(ld.faces)[:, :3].tolist(),
                          "t": (float(ld.value) / mesh.face_area_curved(ld.faces) * d).tolist()})
            if probe is None:
                probe = {"nodes": face_node_ids(mesh, ld.faces).tolist(), "dir": d.tolist()}
        elif ld.kind == "pressure":
            loads.append({"kind": "pressure", "tris": mesh.face_tris(ld.faces)[:, :3].tolist(), "p": float(ld.value)})
            if probe is None:
                # the displacement the pressure pushes along, node by node (2026-12-25: along the sum of the normals,
                # which is nothing for the inside of a tube: its displacement was NaN or round-off)
                nodes, way = _inward(mesh, ld.faces)
                probe = {"nodes": nodes.tolist(), "dir": way.tolist()}
    if c["control"] == "disp":
        f = next(l for l in st.loads if l.kind == "force")
        ax = _axis_of(f.direction)
        sgn = float(np.sign(np.asarray(f.direction, float)[ax]))
        # review 2026-12-24: a node of the Force face that a fixture holds along the driven axis (the face shares an
        # edge with the fixture's) stays held - it is left out of the driven set and of the measured displacement.
        # It was driven as well, and the solvers then drove an unrelated unknown in its place (no unknown of its own)
        stay = {int(n) for fx_ in fix if ax in fx_["comps"] for n in fx_["nodes"]}
        face = face_node_ids(mesh, f.faces).tolist()
        moved = [int(n) for n in face if int(n) not in stay]
        if not moved:
            raise ValueError("Displacement control: every node of the Force face is held by a fixture along the Force "
                             "direction - nothing is left to move (take that fixture off the face).")
        # review 2026-12-24: the driven face moves along the Force's own direction (sign: the driven dofs move by
        # sign x along the axis), x from 0 to x_max > 0 - the driver, the measured displacement and the reaction (the
        # load) are all along the Force. Up to now x_max was made negative for a Force along -X / -Y / -Z, and the
        # solvers never failed a ply on a negative driver
        ctl.update(nodes=moved, comp=ax, held=len(face) - len(moved), sign=sgn)
        loads = []
        probe = {"nodes": ctl["nodes"], "dir": [sgn if i == ax else 0.0 for i in range(3)]}
        x_max = float(c["x_max"])
    elif c["control"] == "coupon":
        R = axes(st.ortho)
        e1, e2, n = R[0], R[1], R[2]
        nax = _axis_of(n)
        X = mesh.nodes
        # every node's in-plane displacement follows the three macro strains (the plies' uniform state of
        # lamination theory: no free edges, no localisation of the softening); only the through-thickness
        # displacement is free
        nodes = np.arange(len(X))
        x0 = X.mean(axis=0)
        _nn, b = laminate.stack(st.ortho, X)
        T4 = X[mesh.tets[:, :4]]
        vol = float(np.abs(np.einsum("mi,mi->m", T4[:, 1] - T4[:, 0],
                                     np.cross(T4[:, 2] - T4[:, 0], T4[:, 3] - T4[:, 0]))).sum() / 6.0)
        pin = int(np.argmin(np.linalg.norm(X - x0, axis=1)))
        ctl.update(nodes=nodes.tolist(), e1=e1.tolist(), e2=e2.tolist(), x0=x0.tolist(), normal=nax,
                   inplane=[i for i in range(3) if i != nax], pin=[pin], area=vol / float(b[-1] - b[0]),
                   N=[float(x) for x in c["N"]], ctrl=c["coupon_ctrl"])
        fix, loads = [], []
        probe = None
        x_max = float(c["x_max"] or 0)
    else:
        x_max = float(c["x_max"] or 0)
    job = {"dim": 3, "mat": p, "method": c["method"], "criterion": c["criterion"] if c["method"] == "discount"
           else "hashin", "lc": float(c["lc"] or 0), "fix": fix, "loads": loads, "control": ctl, "probe": probe,
           "x_max": x_max, "steps": int(c["steps"]), "batch": float(c["batch"]) if c["control"] != "coupon" else 1e-6}
    job.update(thermal_job(c))
    if job["dT"] and any(job["cte"]):
        flat = c["control"] == "disp" and all(roller_axis(mesh, [q], strict=False) == ctl["comp"] for q in f.faces)
        job["cure"] = cure_supports(mesh, held, ctl, flat)
    return job, {"X": mesh.nodes, "cells": mesh.tets, "R": material_axes(st, mesh)}


def thermal_job(c) -> dict:
    """The job keys of the softening law, the crack band choice and the residual thermal stress (both solvers)."""
    a1, a2 = float(c.get("cte1", 0) or 0) * 1e-6, float(c.get("cte2", 0) or 0) * 1e-6
    return {"softening": c.get("softening", "linear") or "linear", "crack_band": c.get("crack_band", "lower") or
            "lower", "dT": float(c.get("dT", 0) or 0), "cte": [a1, a2, a2], "visc": float(c.get("visc", 0) or 0)}


def run_job(name, job, arrays, workdir, log=None):
    """Run one solver on a job (dict) and its arrays -> the result dict (npz content)."""
    os.makedirs(workdir, exist_ok=True)
    npz = os.path.abspath(os.path.join(workdir, "cd_mesh.npz"))
    np.savez(npz, **arrays)
    job = dict(job, mesh=npz, out=os.path.abspath(os.path.join(workdir, "cd_result.npz")))
    jp = os.path.join(workdir, "cd_job.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(job, fh)
    if os.path.exists(job["out"]):
        os.remove(job["out"])
    here = os.path.dirname(os.path.abspath(__file__))
    if name == "scikit-fem":
        import subprocess
        import sys
        from ...core import runctl
        root = os.path.dirname(os.path.dirname(os.path.dirname(here)))
        flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
        pr = runctl.run([sys.executable, "-u", "-m", "solverstudio.modules.structural.cd_skfem", jp],
                        capture_output=True, text=True, cwd=workdir, creationflags=flags,
                        env={**os.environ, "PYTHONPATH": root})
    elif name == "FEniCSx":
        from ...core import native
        pr = native.run_python(os.path.join(here, "cd_fenicsx.py"), [jp], cwd=workdir,
                               extra_env={"OMP_NUM_THREADS": "4"})
    else:
        raise ValueError(f"unknown composite damage solver {name}")
    txt = (pr.stdout or "") + (pr.stderr or "")
    with open(os.path.join(workdir, "solver.log"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write(txt)
    if log:
        log(txt[-3000:])
    if pr.returncode != 0 or not os.path.exists(job["out"]):
        raise RuntimeError(f"{name} (composite damage) failed:\n" + "\n".join(txt.strip().splitlines()[-15:]))
    z = np.load(job["out"], allow_pickle=False)
    return {k: np.asarray(z[k]) for k in z.files}


def nodal_max(mesh, vals_elem):
    """Element values (M,) -> nodal (N,) as the largest value of the elements around a node."""
    out = np.zeros(len(mesh.nodes))
    np.maximum.at(out, mesh.tets.ravel(), np.repeat(vals_elem, mesh.tets.shape[1]))
    return out


def _clamped(st, mesh) -> set:
    """Nodes of the faces that are held or moved sideways as well as square to themselves: at the edge of such a clamp the
    stress has no fixed value (a symmetry plane or a roller has none of that)."""
    from .common import face_node_ids, roller_axis
    comps = {"fixed": (0, 1, 2), "fix_x": (0,), "fix_y": (1,), "fix_z": (2,)}
    grips = [(fx.faces, comps.get(fx.kind, ())) for fx in st.fixtures]
    if settings(st)["control"] == "disp":
        grips += [(l.faces, (_axis_of(l.direction),)) for l in st.loads if l.kind == "force"]
    return {int(n) for faces, cs in grips for f in faces if set(cs) - {roller_axis(mesh, [f], strict=False)}
            for n in face_node_ids(mesh, [f])}


def run(name, study, mesh, workdir, log=None):
    """One solver's damage run -> StructResult (disp: the field at the ultimate load; cdamage: the curve and damage)."""
    from .model import StructResult
    from . import laminate
    t0 = time.time()
    job, arrays = job_for(study, mesh, workdir)
    z = run_job(name, job, arrays, workdir, log)
    r = StructResult(solver=str(z["solver"]), nodes=mesh.nodes)
    r.disp = np.asarray(z["u_peak"], float)
    dpk, dend = z["d_peak"][:, 0, :], z["d_end"][:, 0, :]
    tp = laminate.tet_ply(mesh, study.ortho)
    cd = {k: np.asarray(z[k]) for k in ("curve", "x_fpf", "peak", "P1", "U1", "events", "converged", "fpf_mode")}
    k0 = int(z["fpf_elem"])
    cd["fpf_ply"] = int(tp[k0])
    cd["fpf_at"] = mesh.nodes[mesh.tets[k0, :4]].mean(axis=0).tolist()
    cd["fpf_clamp"] = job["control"]["kind"] != "coupon" and bool({int(n) for n in mesh.tets[k0]} & _clamped(study, mesh))
    cd["control"] = job["control"]["kind"]
    cd["x_max"] = float(job.get("x_max", 0) or 0)
    cd["reached"] = bool(z["reached"]) if "reached" in z else True
    cd["stopped"] = str(z["stopped"]) if "stopped" in z else ""
    cd["visc_share"] = float(z["visc_share"]) if "visc_share" in z else 0.0
    cd["coupon_ctrl"] = job["control"].get("ctrl")
    cd["method"] = job["method"]
    for tag, d in (("peak", dpk), ("end", dend)):
        cd[f"fibre_{tag}"] = nodal_max(mesh, np.maximum(d[:, 0], d[:, 1]))
        cd[f"matrix_{tag}"] = nodal_max(mesh, np.maximum(d[:, 2], d[:, 3]))
        cd[f"plies_{tag}"] = [[float(np.max(d[tp == k, j])) if np.any(tp == k) else 0.0 for j in range(4)]
                              for k in range(len(laminate.plies(study.ortho)))]
    r.cdamage = cd
    r.notes = [str(x) for x in z["notes"]]
    if int(job["control"].get("held", 0) or 0):
        r.notes.append(f"{int(job['control']['held'])} node(s) of the Force face are also held by a fixture along "
                       f"{'XYZ'[int(job['control']['comp'])]}: they stay held, the rest of the face is moved.")
    bad = np.asarray(z["bad"], float) if "bad" in z else np.zeros(0)
    x_pk = float(np.asarray(z["peak"])[0])
    if len(bad) and np.any(np.abs(bad) <= abs(x_pk) * (1 + 1e-12)):
        # an increment up to the ultimate load did not converge: the ultimate is not a solution (verdict: unconverged)
        r.coupling = {"converged": False, "message": f"{int((np.abs(bad) <= abs(x_pk)).sum())} increment(s) up to "
                      "the ultimate load did not converge (secant iterations, even at 1/64 of a step)"}
        r.notes.append(r.coupling["message"] + ".")
    elif len(bad):
        r.notes.append(f"{len(bad)} increment(s) after the ultimate load did not converge even at 1/64 of a step "
                       "(the equilibrium path turns back: an unstable failure): the curve past the peak is approximate "
                       "there; the first-ply and ultimate values come from converged points.")
    if cd["visc_share"] > VISC_SHARE:
        # 2026-12-25: the delay raises the strength in silence; its part of the peak load is now measured
        r.coupling = {"converged": False, "message": f"the viscous regularisation carries {100 * cd['visc_share']:.0f} % "
                      "of the ultimate load: that is not strength of the laminate - use a smaller η"}
        r.notes.append(r.coupling["message"] + ".")
    if "stats" in z and len(np.asarray(z["stats"])) == 3 and int(np.asarray(z["stats"])[0]):
        it, cut, forced = (int(x) for x in np.asarray(z["stats"]))
        r.notes.append(f"{it} secant iterations, {cut} step halving(s), {forced} unconverged step(s) taken.")
    r.seconds = time.time() - t0
    return r


# ------------------------------------------------------------------------------------------ outputs
def numbers(r) -> dict:
    """First-ply and ultimate values of one result: driver, load and displacement."""
    cd = r.cdamage or {}
    if not cd:
        return {}
    cv = np.asarray(cd["curve"], float)
    x_fpf = float(cd["x_fpf"])
    pk = np.asarray(cd["peak"], float)
    # the largest load is the END of the load the user gave: the laminate did not fail (found 2026-12-21: that end
    # point was reported as the ultimate load, and both solvers agree on it)
    xm = abs(float(cd.get("x_max", 0) or 0))
    reached = bool(cd.get("reached", True)) and not (xm > 0 and abs(float(pk[0])) >= xm * (1 - 1e-9))
    why = "" if reached else cd.get("stopped") or "end"
    if reached and (cd.get("control") == "disp" or cd.get("coupon_ctrl") is not None):
        # 2026-12-25: a load that only dipped when the first plies cracked and was rising again at the end of the run
        # (a [0/90]s strip stopped 2 % after its first ply) was reported as the ultimate, a third of the true one. A
        # driven laminate has failed when its load has fallen to half the peak, or its fibres are breaking and the load
        # has gone down by a tenth and is still falling
        P = np.abs(cv[:, 1])
        last, top = float(P[-1]), abs(float(pk[1]))
        fibre = any(max(d[0], d[1]) > 0 for d in cd.get("plies_end") or [])
        if not (last <= 0.5 * top or (fibre and last <= 0.9 * top and last <= P[int(np.argmax(P)):].min() * 1.001)):
            reached, why = False, "holding"
    return {"reached": reached, "why": why, "fpf_reached": not (xm > 0 and abs(x_fpf) > xm * (1 + 1e-9)),
            "x_fpf": x_fpf, "P_fpf": x_fpf * float(cd["P1"]), "U_fpf": x_fpf * float(cd["U1"]),
            "x_ult": float(pk[0]), "P_ult": float(pk[1]), "U_ult": float(pk[2]), "n": len(cv)}


def key_outputs(study, r) -> dict:
    cd = getattr(r, "cdamage", None) or {}
    if not cd:
        return {}
    v = numbers(r)
    ctl = cd.get("control")
    out = {}
    if ctl == "coupon":
        out["first-ply failure: resultant (N/mm)"] = v["P_fpf"]
        out["first-ply failure: strain"] = v["U_fpf"]
        out["ultimate (last-ply) failure: resultant (N/mm)"] = v["P_ult"]
        out["strain at the ultimate load"] = v["U_ult"]
    elif ctl == "disp":
        out["first-ply failure: displacement (mm)"] = v["x_fpf"]
        out["first-ply failure: load (N)"] = v["P_fpf"]
        out["ultimate load (N)"] = v["P_ult"]
        out["displacement at the ultimate load (mm)"] = v["U_ult"]
    else:
        out["first-ply failure: load factor"] = v["x_fpf"]
        out["ultimate (last-ply) failure: load factor"] = v["P_ult"]
        out["displacement at the ultimate load (mm)"] = v["U_ult"]
    if not v["reached"]:
        out = {k: x for k, x in out.items() if "ultimate" not in k}
    return out


def remarks(st, results) -> list:
    """What these results do not say by themselves: plain sentences for the results panel and the report (2026-12-25: the
    limits of the method stood in the panel's small print only, next to the results a green banner)."""
    cds = [r.cdamage for r in results if getattr(r, "cdamage", None)]
    if not cds:
        return []
    c, out = settings(st), []
    if c["control"] == "coupon":
        out.append("This is the strength of the plain flat laminate. Holes, edges and the study's own fixtures and loads play "
                   "no part in it.")
    else:
        at = next((d for d in cds if d.get("fpf_clamp")), None)
        if at:
            out.append("The first failure is at the edge of a clamped face, near (" + ", ".join(f"{x:.3g}" for x in at["fpf_at"])
                       + ") mm. The stress there grows with every finer mesh, so this first-ply load has no fixed value. Let "
                       "the face slide (Roller, or Fixed X / Y / Z square to it), or judge the part away from the clamp.")
        out.append("At a hole, a notch or a clamp both loads change with the element size"
                   + (" (ply discount: the ultimate load falls with every finer mesh)" if c["method"] == "discount" else "")
                   + ". Run the Mesh Convergence Check before you use them.")
    out.append("Not calculated: layers coming apart (delamination), cracks starting at free edges, buckling. The real part can "
               "fail earlier in one of these ways.")
    return out


def summary(st) -> str:
    c = settings(st)
    bits = [METHODS.get(c["method"], c["method"]).split(" (")[0],
            "Hashin" if c["method"] == "cdm" else CRITERIA.get(c["criterion"], "").split(" (")[0],
            f"{c['softening']} softening" if c["method"] == "cdm" else "",
            f"viscosity {float(c['visc'] or 0):g}" if c["method"] == "cdm" and float(c["visc"] or 0) else "",
            {"load": "load control", "disp": f"displacement control to {c['x_max']:g} mm",
             "coupon": "laminate coupon N = (" + ", ".join(f"{x:g}" for x in c["N"]) + ") N/mm"}.get(c["control"], ""),
            f"cured with ΔT {float(c['dT'] or 0):g} °C" if float(c["dT"] or 0) else ""]
    return "Damage: " + ", ".join(b for b in bits if b)
