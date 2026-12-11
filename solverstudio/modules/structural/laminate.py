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
sphere - domes, spherical shells (layup_kind "sphere"). Limits: perfectly bonded, linear elastic; no delamination, no
progressive failure; other doubly curved shapes (ellipsoidal or torispherical domes) are not covered. The sum of the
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
    """Curved layup (cylinder or sphere): stiffness given in local (radial, hoop, axial / meridian) axes."""
    return (o or {}).get("layup_kind") in ("cylinder", "sphere")


def is_sphere(o) -> bool:
    return (o or {}).get("layup_kind") == "sphere"


# ------------------------------------------------------------------------------------------ spherical layups
# ortho["layup_kind"] = "sphere": plies laid on a sphere (domes, spherical shells) about the centre axis_point; the
# first ply is the innermost. axis_dir is the POLE axis: at a point with radial unit vector r the hoop direction is
# t = (pole x r) / |pole x r| (around the pole axis) and the meridian direction is m = r x t. A ply's angle is measured
# from the meridian towards the hoop direction. On the equator m is the pole direction, so a sphere's local axes there
# are exactly a cylinder's (radial, hoop, axial). At the poles the hoop direction is not defined: the part must keep
# clear of the pole axis (a polar opening, as filament-wound domes have).


def cyl_axis(o):
    p = np.asarray(o.get("axis_point", [0.0, 0.0, 0.0]), float)
    n = np.asarray(o.get("axis_dir", [0.0, 0.0, 1.0]), float)
    if np.linalg.norm(n) < 1e-12:
        raise ValueError("Layup: the cylinder axis direction must not be zero.")
    return p, n / np.linalg.norm(n)


def cyl_frames(o, X):
    """Radius (N,), radial unit vectors (N, 3), hoop unit vectors (N, 3) and the axis direction at points X: (3,) for
    a cylinder, (N, 3) meridian directions for a sphere (radius = distance from the centre)."""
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


def describe(o) -> str:
    p = plies(o)
    return ("[" + " / ".join(f"{a:g}" for _t, a in p) + f"], {len(p)} plies, {sum(t for t, _a in p):.4g} mm"
            + (", on a sphere (angles from the meridian)" if is_sphere(o) else
               ", wound on a cylinder (angles from the axis)" if is_cyl(o) else ""))
