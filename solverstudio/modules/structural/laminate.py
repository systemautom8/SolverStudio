"""Layered laminates on solid elements: a stack of plies, each with its own fibre angle.

The layup lives in the study's orthotropic dict:
    ortho["layup"] = [[thickness_mm, angle_deg], ...]      first entry = first ply
The plies are stacked along material axis 3 (= dir1 x dir2 of the orthotropic set-up), starting at the side of the
part with the smallest coordinate along that axis. A ply's angle turns its fibre direction about axis 3, from dir1
towards dir2. Every ply has the same nine elastic constants (one material; the angle is what changes).

The solid is cut at the ply interfaces by the mesher (core.mesher, geometry["slices"]), so every element lies in
exactly one ply and the mesh is conformal across the interfaces (perfectly bonded plies). Each solver then uses the
ply's own rotated stiffness for its elements:
    CalculiX    one element set, *ORIENTATION and *SOLID SECTION per ply
    scikit-fem  the stiffness form assembled ply by ply
    FEniCSx     a piecewise-constant (DG0) stiffness tensor
Stresses are recovered ply by ply (they jump at the interfaces: averaging across an interface would be wrong).

Shapes: flat plies (one stacking direction), plies wound on a cylinder (layup_kind "cylinder") and plies laid on a
sphere - domes, spherical shells (layup_kind "sphere") - and plies laid on ellipsoidal and torispherical domes
(layup_kind "ellipsoid" / "torisphere", B16: stacked along the normal of the dome's inner surface). Limits: perfectly
bonded, linear elastic; no delamination (progressive ply damage: composite_damage.py). The sum of the
ply thicknesses must equal the part's thickness.
"""
from __future__ import annotations

import numpy as np

from .ortho import axes, C_tensor

THICKNESS_TOL = 0.01          # relative mismatch allowed between sum of plies and the part thickness


def plies(o) -> list:
    """[(thickness mm, angle deg), ...] or [] when the part has no layup."""
    out = []
    for row in (o or {}).get("layup") or []:
        t, a = float(row[0]), float(row[1])
        if t <= 0:
            raise ValueError("Layup: every ply thickness must be positive.")
        out.append((t, a))
    return out


def has_layup(o) -> bool:
    return len(plies(o)) > 0


def ply_ortho(o, angle_deg):
    """The orthotropic dict of one ply: the same constants with dir1 / dir2 turned about axis 3."""
    R = axes(o)
    c, s = np.cos(np.radians(angle_deg)), np.sin(np.radians(angle_deg))
    q = {k: v for k, v in o.items() if k != "layup"}
    q["dir1"] = (c * R[0] + s * R[1]).tolist()
    q["dir2"] = (-s * R[0] + c * R[1]).tolist()
    return q


def ply_orthos(o) -> list:
    return [ply_ortho(o, a) for _t, a in plies(o)]


def ply_tensors(o) -> np.ndarray:
    """(n_plies, 3, 3, 3, 3) stiffness of every ply in global axes, MPa."""
    return np.array([C_tensor(q) for q in ply_orthos(o)])


# ------------------------------------------------------------------------------------------ cylindrical layups
# ortho["layup_kind"] = "cylinder": the plies are wound on a cylinder (tubes, pressure vessels' barrels, rolls).
# ortho["axis_point"], ortho["axis_dir"] give the axis; the first ply is the innermost; a ply's angle is measured
# from the axis direction towards the hoop direction (0 = fibres along the axis, 90 = hoop winding, +-55 = the
# usual filament-winding angle). Local material axes at a point: 1 = cos(a) z + sin(a) t, 2 = -sin(a) z + cos(a) t,
# 3 = 1 x 2, with z the axis direction, r the radial direction and t = z x r the hoop direction.
# dir1 / dir2 of the flat set-up are not used.

def is_cyl(o) -> bool:
    """Curved layup (cylinder, sphere or dome): stiffness given in local (radial / normal, hoop, axial / meridian)
    axes."""
    return (o or {}).get("layup_kind") in ("cylinder", "sphere") + DOME_KINDS


def is_sphere(o) -> bool:
    return (o or {}).get("layup_kind") == "sphere"


# ------------------------------------------------------------------------------------------ spherical layups
# ortho["layup_kind"] = "sphere": plies laid on a sphere (domes, spherical shells) about the centre axis_point; the
# first ply is the innermost. axis_dir is the POLE axis: at a point with radial unit vector r the hoop direction is
# t = (pole x r) / |pole x r| (around the pole axis) and the meridian direction is m = r x t. A ply's angle is measured
# from the meridian towards the hoop direction. On the equator m is the pole direction, so a sphere's local axes there
# are exactly a cylinder's (radial, hoop, axial). At the poles the hoop direction is not defined: the part must keep
# clear of the pole axis (a polar opening, as filament-wound domes have).


# ------------------------------------------------------------------------------------------ domes (B16)
# ortho["layup_kind"] = "ellipsoid" | "torisphere": plies laid on a dome of revolution about the pole axis
# (axis_point = the centre of the dome's base circle, axis_dir = the pole direction, from the base towards the crown).
# ortho["dome"] gives the INNER surface: ellipsoid {"a": base (equator) radius, "b": height}; torisphere {"a": base
# radius, "R": crown radius, "r": knuckle radius}. The plies are stacked along the outward normal of that surface,
# the first ply on it; local axes at a point: 3 = the surface normal there, hoop = around the pole axis, meridian =
# normal x hoop (as on a sphere: a ply's angle is measured from the meridian towards the hoop direction). The part must
# keep clear of the pole axis (a polar opening). The interfaces are the surfaces of revolution at the plies' distances
# from the inner surface (cut into the mesh by the mesher, "revolve" slices).
DOME_KINDS = ("ellipsoid", "torisphere")


def is_dome(o) -> bool:
    return (o or {}).get("layup_kind") in DOME_KINDS


def dome_profile(o, n=20001):
    """The inner meridian from the pole to the base: points (n, 2) as (rho, z) and outward unit normals (n, 2)."""
    d = (o or {}).get("dome") or {}
    kind = o.get("layup_kind")
    if kind == "ellipsoid":
        a, b = float(d.get("a", 0)), float(d.get("b", 0))
        if a <= 0 or b <= 0:
            raise ValueError("Ellipsoidal dome: give the base radius a and the height b of the inner surface.")
        t = np.linspace(0.0, np.pi / 2, n)
        P = np.stack([a * np.sin(t), b * np.cos(t)], 1)
        N = np.stack([P[:, 0] / a ** 2, P[:, 1] / b ** 2], 1)
        return P, N / np.linalg.norm(N, axis=1)[:, None]
    a, R, r = (float(d.get(k, 0)) for k in ("a", "R", "r"))
    if not (0 < r < a < R):
        raise ValueError("Torispherical dome: give base radius a, crown radius R and knuckle radius r with r < a < R.")
    zc = -np.sqrt((R - r) ** 2 - (a - r) ** 2)               # crown centre on the axis, below the base plane
    beta = np.arctan2(a - r, -zc)                           # angle of the crown / knuckle tangent line from the axis
    n1 = int(n * 0.6)
    tc = np.linspace(0.0, beta, n1)
    Pc = np.stack([R * np.sin(tc), zc + R * np.cos(tc)], 1)
    Nc = np.stack([np.sin(tc), np.cos(tc)], 1)
    tk = np.linspace(beta, np.pi / 2, n - n1 + 1)[1:]
    Pk = np.stack([(a - r) + r * np.sin(tk), r * np.cos(tk)], 1)
    Nk = np.stack([np.sin(tk), np.cos(tk)], 1)
    return np.vstack([Pc, Pk]), np.vstack([Nc, Nk])


def dome_radii(o, rho_z):
    """Principal radii of the INNER surface at the points of the profile nearest to (rho, z): (r1 meridional,
    r2 = distance along the normal to the axis) - the membrane theory's radii (research_composite_damage.md 8)."""
    d = o["dome"]
    P, N = dome_profile(o)
    from scipy.spatial import cKDTree
    _dist, i = cKDTree(P).query(np.atleast_2d(rho_z))
    rho = P[i, 0]
    sphi = np.maximum(N[i, 0], 1e-300)
    r2 = rho / sphi
    if o.get("layup_kind") == "ellipsoid":
        a, b = float(d["a"]), float(d["b"])
        cphi = N[i, 1]
        s = a * a * sphi ** 2 + b * b * cphi ** 2
        r1 = a * a * b * b / s ** 1.5
        r2 = a * a / np.sqrt(s)
    else:
        a, R, r = float(d["a"]), float(d["R"]), float(d["r"])
        zc = -np.sqrt((R - r) ** 2 - (a - r) ** 2)
        crown = np.arctan2(P[i, 0], P[i, 1] - zc) <= np.arctan2(a - r, -zc) + 1e-12
        r1 = np.where(crown, R, r)
    return r1, r2


def dome_coords(o, X):
    """(distance along the outward normal from the inner surface (N,), outward normal (N, 3), hoop (N, 3), meridian
    (N, 3)) at the points X."""
    from scipy.spatial import cKDTree
    p, z = cyl_axis(o)
    d = np.atleast_2d(np.asarray(X, float)) - p
    zz = d @ z
    rv = d - np.outer(zz, z)
    rho = np.linalg.norm(rv, axis=1)
    rh = rv / np.maximum(rho, 1e-300)[:, None]
    P, N = dome_profile(o)
    q = np.stack([rho, zz], 1)
    _dd, i = cKDTree(P).query(q)
    # refine on the two neighbouring segments: the foot of the perpendicular
    best_t = np.zeros(len(q))
    best_d = np.full(len(q), np.inf)
    best_n = N[i].copy()
    for j0 in (i - 1, i):
        j0 = np.clip(j0, 0, len(P) - 2)
        A, B = P[j0], P[j0 + 1]
        AB = B - A
        t = np.clip(np.einsum("ni,ni->n", q - A, AB) / np.einsum("ni,ni->n", AB, AB), 0.0, 1.0)
        F = A + t[:, None] * AB
        dist = np.linalg.norm(q - F, axis=1)
        nn = N[j0] * (1 - t[:, None]) + N[j0 + 1] * t[:, None]
        sel = dist < best_d
        best_d = np.where(sel, dist, best_d)
        best_n[sel] = nn[sel]
        best_t = np.where(sel, t, best_t)
    best_n /= np.linalg.norm(best_n, axis=1)[:, None]
    nrm = best_n[:, :1] * rh + best_n[:, 1:] * z
    hoop = np.cross(z, rh)
    hoop /= np.maximum(np.linalg.norm(hoop, axis=1), 1e-300)[:, None]
    return best_d, nrm, hoop, np.cross(nrm, hoop)


def dome_interfaces(o, offsets, n=400):
    """(rho, z) polylines of the ply interfaces: the inner profile moved out by each offset along its normal,
    continued straight down past the base plane (so that each cuts the whole wall)."""
    P, N = dome_profile(o)
    idx = np.unique(np.linspace(0, len(P) - 1, n).astype(int))
    out = []
    for off in offsets:
        Q = P[idx] + off * N[idx]
        tail = Q[-1] + np.array([0.0, -1.0]) * max(1.0, 0.5 * float(P[:, 0].max()))
        out.append(np.vstack([Q, tail]).tolist())
    return out


def cyl_axis(o):
    p = np.asarray(o.get("axis_point", [0.0, 0.0, 0.0]), float)
    n = np.asarray(o.get("axis_dir", [0.0, 0.0, 1.0]), float)
    if np.linalg.norm(n) < 1e-12:
        raise ValueError("Layup: the cylinder axis direction must not be zero.")
    return p, n / np.linalg.norm(n)


def cyl_frames(o, X):
    """Radius (N,), radial unit vectors (N, 3), hoop unit vectors (N, 3) and the axis direction at points X: (3,) for
    a cylinder, (N, 3) meridian directions for a sphere (radius = distance from the centre)."""
    if is_dome(o):
        return dome_coords(o, X)
    p, z = cyl_axis(o)
    d = np.atleast_2d(np.asarray(X, float)) - p
    if is_sphere(o):
        rad = np.linalg.norm(d, axis=1)
        rh = d / np.maximum(rad, 1e-300)[:, None]
        t = np.cross(z, rh)
        tn = np.linalg.norm(t, axis=1)
        t = t / np.maximum(tn, 1e-300)[:, None]
        return rad, rh, t, np.cross(rh, t)
    rv = d - np.outer(d @ z, z)
    rad = np.linalg.norm(rv, axis=1)
    rh = rv / np.maximum(rad, 1e-300)[:, None]
    return rad, rh, np.cross(z, rh), z


def pole_clearance(o, X):
    """Smallest sin(angle) between the pole axis and the points' radial directions (sphere layups)."""
    p, z = cyl_axis(o)
    d = np.atleast_2d(np.asarray(X, float)) - p
    return float((np.linalg.norm(np.cross(z, d), axis=1) / np.maximum(np.linalg.norm(d, axis=1), 1e-300)).min())


def _local_tensor(o):
    """Stiffness tensor in material axes (1 = fibre), MPa."""
    q = {k: v for k, v in o.items() if k not in ("layup", "dir1", "dir2")}
    return C_tensor(dict(q, dir1=[1, 0, 0], dir2=[0, 1, 0]))


def _rotate(Cl, R):
    """C_pqrs = R_ip R_jq R_kr R_ls Cl_ijkl for one R (3, 3) or one per element (M, 3, 3); rows of R = material
    axes in the target coordinates."""
    if R.ndim == 2:
        return np.einsum("ip,jq,kr,ls,ijkl->pqrs", R, R, R, R, Cl)
    t = np.einsum("mls,ijkl->mijks", R, Cl)
    t = np.einsum("mkr,mijks->mijrs", R, t)
    t = np.einsum("mjq,mijrs->miqrs", R, t)
    return np.einsum("mip,miqrs->mpqrs", R, t)


def cyl_material_axes(o, X, angle_deg):
    """(N, 3, 3): rows = material axes 1, 2, 3 in global coordinates at the points X for a ply angle."""
    _rad, rh, th, z = cyl_frames(o, X)
    z = np.broadcast_to(z, th.shape)
    c, s = np.cos(np.radians(angle_deg)), np.sin(np.radians(angle_deg))
    d1 = c * z + s * th
    d2 = -s * z + c * th
    return np.stack([d1, d2, np.cross(d1, d2)], axis=1)


def ply_tensors_rtz(o) -> np.ndarray:
    """(n_plies, 3, 3, 3, 3) stiffness of every ply of a cylindrical layup in local (radial, hoop, axial) axes -
    what a solver with its own cylindrical orientation needs (CalculiX)."""
    Cl = _local_tensor(o)
    out = []
    for _t, a in plies(o):
        c, s = np.cos(np.radians(a)), np.sin(np.radians(a))
        d1, d2 = np.array([0.0, s, c]), np.array([0.0, c, -s])
        out.append(_rotate(Cl, np.vstack([d1, d2, np.cross(d1, d2)])))
    return np.array(out)


def stack(o, points):
    """Stacking direction and the coordinates of the ply boundaries along it for a part whose points are given.
    Returns (normal (3,), bounds (n_plies + 1,)). Raises ValueError when the plies do not fill the part.
    Cylindrical layup: normal = the axis direction, bounds = radii."""
    if is_dome(o):
        dd, _n, _h, _m = dome_coords(o, points)
        d0, d1 = float(dd.min()), float(dd.max())
        th = np.array([t for t, _a in plies(o)])
        total, part = float(th.sum()), d1 - d0
        if pole_clearance(o, points) < 0.02:
            raise ValueError("Dome layup: the part reaches the pole axis, where the hoop direction is not defined. "
                             "Keep a polar opening (as filament-wound domes have).")
        if d0 > 0.05 * part + 1e-6:
            raise ValueError(f"Dome layup: the part starts {d0:.4g} mm off the given inner surface - check the dome's "
                             "dimensions, its base centre and the pole direction.")
        if abs(total - part) > THICKNESS_TOL * part:
            raise ValueError(f"Layup: the plies add up to {total:.4g} mm but the wall is {part:.4g} mm thick (from "
                             "the dome's inner surface). Change the ply thicknesses, or check the dome's dimensions.")
        return cyl_axis(o)[1], d0 + np.r_[0.0, np.cumsum(th)] * (part / total)
    if is_sphere(o):
        rad, _rh, _th, _m = cyl_frames(o, points)
        r0, r1 = float(rad.min()), float(rad.max())
        th = np.array([t for t, _a in plies(o)])
        total, part = float(th.sum()), r1 - r0
        if r0 < 1e-6 * r1:
            raise ValueError("Spherical layup: the part reaches the centre (a solid ball) - give the shell's centre "
                             "as the axis point.")
        if pole_clearance(o, points) < 0.02:
            raise ValueError("Spherical layup: the part reaches the pole axis, where the hoop direction is not "
                             "defined. Keep a polar opening (as filament-wound domes have), or give a pole axis "
                             "direction that misses the part.")
        if abs(total - part) > THICKNESS_TOL * part:
            raise ValueError(f"Layup: the plies add up to {total:.4g} mm but the wall is {part:.4g} mm thick (radius "
                             f"{r0:.4g} to {r1:.4g} mm from the given centre). Change the ply thicknesses, or check "
                             "the centre point.")
        return cyl_axis(o)[1], r0 + np.r_[0.0, np.cumsum(th)] * (part / total)
    if is_cyl(o):
        rad, _rh, _th, z = cyl_frames(o, points)
        r0, r1 = float(rad.min()), float(rad.max())
        th = np.array([t for t, _a in plies(o)])
        total, part = float(th.sum()), r1 - r0
        if r0 < 1e-6 * r1:
            raise ValueError("Cylindrical layup: the part reaches the axis (a solid bar) - the hoop direction is not "
                             "defined there. Use a tube, or check the axis point and direction.")
        if abs(total - part) > THICKNESS_TOL * part:
            raise ValueError(f"Layup: the plies add up to {total:.4g} mm but the wall is {part:.4g} mm thick (radius "
                             f"{r0:.4g} to {r1:.4g} mm about the given axis). Change the ply thicknesses, or check "
                             "the axis point and direction.")
        return z, r0 + np.r_[0.0, np.cumsum(th)] * (part / total)
    n = axes(o)[2]
    z = np.asarray(points, float) @ n
    z0, z1 = float(z.min()), float(z.max())
    th = np.array([t for t, _a in plies(o)])
    total, part = float(th.sum()), z1 - z0
    if abs(total - part) > THICKNESS_TOL * part:
        raise ValueError(f"Layup: the plies add up to {total:.4g} mm but the part is {part:.4g} mm thick along the "
                         f"stacking direction ({n[0]:.3g}, {n[1]:.3g}, {n[2]:.3g}). Change the ply thicknesses, the "
                         "part, or the material directions 1 and 2 (the plies are stacked along 1 x 2).")
    b = z0 + np.r_[0.0, np.cumsum(th)] * (part / total)       # absorbs the (small, checked) mismatch evenly
    return n, b


def slices(o, points) -> dict:
    """geometry["slices"] for the mesher: the planes of the ply interfaces."""
    n, b = stack(o, points)
    if is_dome(o):
        P, _N = dome_profile(o, 4001)
        return {"kind": "revolve", "normal": n.tolist(), "point": cyl_axis(o)[0].tolist(),
                "offsets": [float(x) for x in b[1:-1]], "profiles": dome_interfaces(o, b[1:-1]),
                "inner": P.tolist()}
    if is_cyl(o):
        return {"kind": "sphere" if is_sphere(o) else "cylinder", "normal": n.tolist(),
                "point": cyl_axis(o)[0].tolist(), "offsets": [float(x) for x in b[1:-1]]}
    return {"normal": n.tolist(), "offsets": [float(x) for x in b[1:-1]]}


def geometry_with_layup(geometry: dict, o, points) -> dict:
    """Copy of the geometry dict that makes the mesher cut the part at the ply interfaces (unchanged without a
    layup, or with a single ply)."""
    if not has_layup(o):
        return geometry
    g = dict(geometry)
    sl = slices(o, points)
    if sl["offsets"]:
        g["slices"] = sl
    return g


def tet_ply(mesh, o) -> np.ndarray:
    """Ply index of every tetrahedron. From the mesher when the part was sliced; for a one-ply layup all zeros."""
    tp = getattr(mesh, "tet_ply", None)
    n = len(plies(o))
    if tp is None:
        if n == 1:
            return np.zeros(len(mesh.tets), np.int64)
        raise ValueError("This mesh was made without the layup - mesh the part again.")
    tp = np.asarray(tp, np.int64)
    if len(tp) != len(mesh.tets) or tp.max() != n - 1:
        raise ValueError("The mesh does not match the layup (number of plies changed?) - mesh the part again.")
    return tp


def element_tensors(mesh, o) -> np.ndarray:
    """(M, 3, 3, 3, 3) stiffness of every tetrahedron in global axes (cylindrical layup: the material axes of the
    element's ply at the element's centroid)."""
    tp = tet_ply(mesh, o)
    if not is_cyl(o):
        return ply_tensors(o)[tp]
    Cl = _local_tensor(o)
    cen = mesh.nodes[mesh.tets[:, :4]].mean(axis=1)
    out = np.zeros((len(mesh.tets), 3, 3, 3, 3))
    for k, (_t, a) in enumerate(plies(o)):
        sel = tp == k
        out[sel] = _rotate(Cl, cyl_material_axes(o, cen[sel], a))
    return out


def ply_stresses(mesh, disp, o):
    """Stress recovered ply by ply: list over plies of (node ids, stress (n, 3, 3) global axes, von Mises (n,))."""
    from .stress import nodal_stress
    tp = tet_ply(mesh, o)
    out = []
    if is_cyl(o):
        # the strain is recovered at the nodes (unit tensor as "stiffness"), then every node gets the stiffness of
        # its ply in the material axes AT THAT NODE - the hoop direction turns within an element
        ident = 0.5 * (np.einsum("ik,jl->ijkl", np.eye(3), np.eye(3)) + np.einsum("il,jk->ijkl", np.eye(3), np.eye(3)))
        for k, (_t, a) in enumerate(plies(o)):
            t = mesh.tets[tp == k]
            ids = np.unique(t)
            eps, _ = nodal_stress(mesh.nodes, t, disp, 1.0, 0.3, ident)
            sig = np.einsum("nijkl,nkl->nij", tensors_at(o, a, mesh.nodes[ids]), eps[ids])
            s = sig
            vm = np.sqrt(0.5 * ((s[:, 0, 0] - s[:, 1, 1]) ** 2 + (s[:, 1, 1] - s[:, 2, 2]) ** 2 + (s[:, 2, 2] - s[:, 0, 0]) ** 2)
                         + 3 * (s[:, 0, 1] ** 2 + s[:, 1, 2] ** 2 + s[:, 2, 0] ** 2))
            out.append((ids, sig, vm))
        return out
    Cp = ply_tensors(o)
    for k in range(len(plies(o))):
        t = mesh.tets[tp == k]
        ids = np.unique(t)
        sig, vm = nodal_stress(mesh.nodes, t, disp, 1.0, 0.3, Cp[k])
        out.append((ids, sig[ids], vm[ids]))
    return out


def tensors_at(o, angle_deg, X) -> np.ndarray:
    """(N, 3, 3, 3, 3) global stiffness of a cylindrical-layup ply with the given angle at the points X."""
    return _rotate(_local_tensor(o), cyl_material_axes(o, np.atleast_2d(X), angle_deg))


def element_tensors_rtz(mesh, o) -> np.ndarray:
    """(M, 3, 3, 3, 3) stiffness of every tetrahedron of a cylindrical layup in local (radial, hoop, axial) axes -
    constant within a ply, so exact per element; the solvers turn it to global axes at each integration point."""
    return ply_tensors_rtz(o)[tet_ply(mesh, o)]


def nodal_von_mises(mesh, disp, o) -> np.ndarray:
    """Nodal von Mises for plotting: at a node on a ply interface the larger of the plies' values."""
    vm = np.zeros(len(mesh.nodes))
    for ids, _sig, v in ply_stresses(mesh, disp, o):
        vm[ids] = np.maximum(vm[ids], v)
    return vm


def failure_index(mesh, disp, o) -> np.ndarray:
    """Nodal failure index 1 / R (composite_failure), each ply judged in its own fibre axes; at an interface node
    the larger of the two plies' values."""
    from .composite_failure import material_stress, strength_ratio
    fi = np.zeros(len(mesh.nodes))
    if is_cyl(o):
        for (ids, sig, _v), (_t, a) in zip(ply_stresses(mesh, disp, o), plies(o)):
            R = cyl_material_axes(o, mesh.nodes[ids], a)
            sm = np.einsum("nip,npq,njq->nij", R, sig, R)
            fi[ids] = np.maximum(fi[ids], 1.0 / strength_ratio(sm, o))
        return fi
    for (ids, sig, _v), q in zip(ply_stresses(mesh, disp, o), ply_orthos(o)):
        fi[ids] = np.maximum(fi[ids], 1.0 / strength_ratio(material_stress(sig, q), q))
    return fi


AUTO_PLIES = 2.0              # automatic element size of a layup: this many times its thinnest ply


def auto_size(o, size) -> float:
    """The automatic element size (mm) of a layup, from the automatic size of a plain part."""
    try:
        lay = plies(o)
    except ValueError:                     # a ply without a thickness: issues() says so, before any mesh is made
        return size
    return min(size, AUTO_PLIES * min(t for t, _a in lay)) if lay else size


def estimate_tets(o, tess, size) -> float:
    """Rough number of tetrahedra of a part that is cut into its plies. However thin a ply is, it gets a layer of flat
    elements of its own, about 7 / size^2 per unit of area; mesher.estimate_tets counts volume only and missed them
    (100 x 100 x 2 mm, 16 plies, size 2 mm: 21,000 instead of about 280,000)."""
    from ...core import mesher
    p = plies(o)
    area = mesher.estimate_tets(tess, 1.0) / 8.5 / sum(t for t, _a in p)
    return sum(area * max(8.5 * t / size ** 3, 7.0 / size ** 2) for t, _a in p)


def issues(study, tess=None, size=0.0) -> list:
    """What stands in the way of a run with this composite, in plain words (checked before the run). size: the element
    size of the run, mm. (The study types a layup is solved in are checked in the window.)"""
    from . import composite_failure
    o, out, layered = study.ortho, [], False
    try:
        layered = has_layup(o)
        C_tensor(o)
    except ValueError as e:
        out.append(str(e))
    if not getattr(study, "quadratic", True) and getattr(study, "element", "tet") == "tet":
        out.append("A composite part needs the 10-node elements (Mesh > High quality). The 4-node draft elements make it "
                   "far too stiff in bending: deflection and stress would come out much too small.")
    if study.type == "static":
        out += composite_failure.issues(o)
    if layered and tess is not None and size > 0:
        from ...core import mesher
        n = estimate_tets(o, tess, size)
        if n > mesher.MAX_TETS:
            fit = size
            while estimate_tets(o, tess, fit) > mesher.MAX_TETS:
                fit *= 1.05
            out.append(f"Layup: every ply gets its own elements. With {len(plies(o))} plies and an element size of "
                       f"{size:.3g} mm that means about {n:,.0f} - more than this program will mesh and solve "
                       f"({mesher.MAX_TETS:,}). Use {fit:.3g} mm or larger (Mesh), or model a smaller piece of the part, "
                       "for example one half or a quarter of a symmetric one.")
    return out


def summary(study) -> str:
    """One line for the study tree."""
    from . import composite_failure as cf
    o = study.ortho
    try:
        txt = describe(o) if has_layup(o) else "fibres along (" + ", ".join(f"{x:.3g}" for x in axes(o)[0]) + ")"
    except ValueError:
        txt = "not complete"
    if study.type == "static":
        txt += f"; strength check: {cf.CRITERIA.get(o.get('criterion', 'tsai_wu'))}" if cf.has_strengths(o) else "; no strengths"
    return "Composite: " + txt


def describe(o) -> str:
    p = plies(o)
    return ("[" + " / ".join(f"{a:g}" for _t, a in p) + f"], {len(p)} plies, {sum(t for t, _a in p):.4g} mm"
            + ({"ellipsoid": ", on an ellipsoidal dome", "torisphere": ", on a torispherical dome"}.get(
                o.get("layup_kind"), "") + " (angles from the meridian)" if is_dome(o) else
               ", on a sphere (angles from the meridian)" if is_sphere(o) else
               ", wound on a cylinder (angles from the axis)" if is_cyl(o) else ""))
