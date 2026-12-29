"""Geometry + meshing via Gmsh, run in a child process (Gmsh is not thread
safe and a crash in it must not take the GUI down).

    python -m solverstudio.core.mesher <job.json> <out.npz>

job.json: {"geometry": {...Geometry...}, "mode": "tess"|"mesh", "size": mm, "min_ratio": r}

out.npz holds:
    nodes      (N,3) float   coordinates, mm
    node_ids   (N,)  int     1-based ids used in the deck
    tets       (M,4) int     node ids (0-based row index into nodes)
    tet_body   (M,)  int     gmsh volume tag
    tris       (K,3) int     boundary triangles, outward oriented (0-based)
    tri_face   (K,)  int     gmsh surface tag
    face_body  (F,2) int     surface tag -> volume tag
    bodies     (B,)  int     volume tags
    body_names (B,)  str
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import numpy as np


# ---------------------------------------------------------------- child side
def _build(gmsh, geom: dict):
    """The geometry in millimetres. Returns sentences for the user about what the import of a file changed: loose faces
    joined into solids, hair-thin faces removed (the window shows them in the tree)."""
    from . import cadfile
    occ = gmsh.model.occ
    kind = geom.get("kind", "box")
    d = geom.get("dims", {})
    notes = []
    named = []                       # (volume tag, part name) of named parts
    if kind == "box":
        x, y, z = float(d.get("x", 50)), float(d.get("y", 50)), float(d.get("z", 50))
        occ.addBox(-x / 2, -y / 2, 0, x, y, z)
    elif kind == "cylinder":
        r, h = float(d.get("r", 25)), float(d.get("h", 50))
        occ.addCylinder(0, 0, 0, 0, 0, h, r)
    elif kind == "sphere":
        r = float(d.get("r", 25))
        occ.addSphere(0, 0, r, r)
    elif kind == "tube":
        ro, ri, h = float(d.get("ro", 25)), float(d.get("ri", 22)), float(d.get("h", 100))
        a = occ.addCylinder(0, 0, 0, 0, 0, h, ro)
        b = occ.addCylinder(0, 0, -1, 0, 0, h + 2, ri)
        occ.cut([(3, a)], [(3, b)])
    elif kind == "parts":
        # several separate solids (not fused: each body gets its own mesh -> contact between parts)
        for q in d.get("parts", []):
            before = {t for _d, t in occ.getEntities(3)}
            if q["kind"] == "box":
                occ.addBox(*q["p0"], *q["size"])
            elif q["kind"] == "sphere":
                occ.addSphere(*q["c"], q["r"])
            elif q["kind"] == "cylinder":
                occ.addCylinder(*q["p0"], *q["axis"], q["r"])
            elif q["kind"] == "shell_sphere":          # hollow sphere: radius r_in to r_out (vibro-acoustics, C9)
                s_ = occ.addSphere(*q["c"], q["r_out"])
                h_ = occ.addSphere(*q["c"], q["r_in"])
                occ.cut([(3, s_)], [(3, h_)])
            elif q["kind"] == "half_sphere":           # sphere cut flat at z = c_z (keeps the lower half)
                s_ = occ.addSphere(*q["c"], q["r"])
                b_ = occ.addBox(q["c"][0] - 2 * q["r"], q["c"][1] - 2 * q["r"], q["c"][2], 4 * q["r"], 4 * q["r"], 2 * q["r"])
                occ.cut([(3, s_)], [(3, b_)])
            elif q["kind"] == "paraboloid":
                # reflector shell on the z axis: mirror face z = zf + s (r^2 / (4 f) - f) (focus at (cx, cy, zf);
                # s = dir = +1 opens towards +z, -1 towards -z) from radius r1 to r2, `thick` behind it; the profile
                # is revolved a full turn
                cx, cy, zf = (float(v) for v in q["focus"])
                f_, r1, r2, th = float(q["f"]), float(q["r1"]), float(q["r2"]), float(q["thick"])
                s_ = 1.0 if float(q.get("dir", 1)) >= 0 else -1.0
                rs = np.linspace(r1, r2, 41)
                zz = zf + s_ * (rs * rs / (4 * f_) - f_)
                front = [occ.addPoint(cx + r, cy, z) for r, z in zip(rs, zz)]
                back = [occ.addPoint(cx + r, cy, z - s_ * th) for r, z in zip(rs, zz)]
                c_front = occ.addSpline(front)
                c_back = occ.addSpline(back)
                c_rim = occ.addLine(front[-1], back[-1])
                c_hole = occ.addLine(back[0], front[0])
                loop = occ.addCurveLoop([c_front, c_rim, -c_back, c_hole])
                surf = occ.addPlaneSurface([loop])
                occ.revolve([(2, surf)], cx, cy, 0.0, 0.0, 0.0, 1.0, 2 * np.pi)
                occ.remove([(2, surf)], recursive=True)
            elif q["kind"] == "lens_pcx":
                # plano-convex lens on the z axis: flat face at z_flat, spherical face (radius R) bulging towards
                # +z (dir = +1) or -z (dir = -1), centre thickness ct, diameter D
                cx, cy = (float(v) for v in q["axis_xy"])
                zf, R, ct, D, sg = (float(q["z_flat"]), float(q["R"]), float(q["ct"]), float(q["D"]),
                                    1.0 if float(q.get("dir", 1)) >= 0 else -1.0)
                sph = occ.addSphere(cx, cy, zf + sg * (ct - R), R)
                cyl = occ.addCylinder(cx, cy, zf, 0.0, 0.0, sg * ct, D / 2.0)
                occ.intersect([(3, sph)], [(3, cyl)])
            else:
                raise ValueError(f"unknown part kind {q['kind']}")
            if q.get("name"):
                new = sorted({t for _d, t in occ.getEntities(3)} - before)
                named += [(t, q["name"]) for t in new]
        if d.get("clip"):                              # keep only what lies inside this box (symmetry models)
            occ.synchronize()
            c = d["clip"]
            for (_, v) in gmsh.model.getEntities(3):
                bx = occ.addBox(*c["p0"], *c["size"])
                occ.intersect([(3, v)], [(3, bx)])
    elif kind == "file":
        path = geom["path"]
        ext = os.path.splitext(path)[1].lower()
        if ext in (".stl",):
            cadfile.merge_stl(gmsh, path, float(geom.get("scale_to_mm", 1.0) or 1.0))
            return cadfile.stl_solids(gmsh)
        notes = cadfile.load(gmsh, path, float(geom.get("scale_to_mm", 1.0) or 1.0))
    else:
        raise ValueError(f"unknown geometry kind {kind}")
    occ.synchronize()
    for t, nm in named:
        gmsh.model.setEntityName(3, t, nm)               # the part's name becomes the body name
    sc = float(geom.get("scale_to_mm", 1.0) or 1.0)
    if abs(sc - 1.0) > 1e-12:
        occ.dilate(gmsh.model.getEntities(3), 0, 0, 0, sc, sc, sc)
        occ.synchronize()
    if kind == "file":
        cadfile.remove_slivers(gmsh, notes)
    return notes


def _slice(gmsh, v0, sl):
    """Cut the solid v0 into layers by parallel planes (a laminate's ply interfaces), keeping one conformal mesh.

    sl = {"normal": [nx, ny, nz], "offsets": [d1, d2, ...]}: planes normal . x = d_i (mm).
    Returns (layer volumes, {volume: layer index, counted along the normal}, {new outer face: face of the uncut
    solid it is a piece of}). Faces between two layers are not in the last map.
    The pieces of the outer faces are matched to the original faces geometrically (a point of the piece must lie on
    the original face); a piece that cannot be matched to exactly one face is an error, never a guess."""
    occ = gmsh.model.occ
    sph = sl.get("kind") == "sphere"
    rev = sl.get("kind") == "revolve"                   # dome layups (B16): surfaces of revolution of given profiles
    cyl = sl.get("kind") == "cylinder" or sph or rev    # curved interfaces (cylinders, spheres, revolved profiles)
    n = np.asarray(sl["normal"], float)                 # stacking direction, or the cylinder axis
    n /= np.linalg.norm(n)
    offs = sorted(float(d) for d in sl["offsets"])      # plane offsets, or interface radii
    bb = gmsh.model.getBoundingBox(3, v0)
    lo, hi = np.array(bb[:3]), np.array(bb[3:])
    diag = float(np.linalg.norm(hi - lo))
    c = 0.5 * (lo + hi)
    orig = [int(f) for _, f in gmsh.model.getBoundary([(3, v0)], oriented=False)]
    ref = [int(t) for _, t in occ.copy([(2, f) for f in orig])]        # untouched copies, same order
    tools = []
    z = np.array([0.0, 0.0, 1.0])
    ax = np.cross(z, n)
    ang = float(np.arccos(np.clip(n[2], -1.0, 1.0)))
    if rev:
        # dome layup: each interface is its (rho, z) profile (the inner surface moved out along its normal, run on
        # past the base plane) as a spline revolved about the pole axis; built about the z axis at the origin, then
        # turned onto the pole axis and moved to the base centre
        p_c = np.asarray(sl["point"], float)
        for prof in sl["profiles"]:
            pts = [occ.addPoint(float(r_), 0.0, float(z_)) for r_, z_ in prof]
            cv = occ.addSpline(pts)
            out = occ.revolve([(1, cv)], 0, 0, 0, 0, 0, 1, 2 * np.pi)
            surf = [e for e in out if e[0] == 2]
            if np.linalg.norm(ax) > 1e-12:
                occ.rotate(surf, 0, 0, 0, *ax, ang)
            elif n[2] < 0:
                occ.rotate(surf, 0, 0, 0, 1, 0, 0, np.pi)
            occ.translate(surf, *p_c)
            tools += surf
        occ.synchronize()
    elif sph:
        # spherical layup: the interfaces are spheres about the centre; each tool is the surface of a solid sphere
        p_c = np.asarray(sl["point"], float)
        for rad in offs:
            sv = occ.addSphere(*p_c, rad)
            occ.synchronize()
            faces = [int(f) for _, f in gmsh.model.getBoundary([(3, sv)], oriented=False)]
            occ.remove([(3, sv)])
            tools += [(2, f) for f in faces]
        occ.synchronize()
    elif cyl:
        # cylindrical layup: the interfaces are cylinders about the axis; each tool is the side face of a long
        # solid cylinder (the solid itself and its end caps are removed again)
        p_ax = np.asarray(sl["point"], float)
        base = p_ax + (np.dot(c - p_ax, n) - 2 * diag) * n
        for rad in offs:
            cv = occ.addCylinder(*base, *(4 * diag * n), rad)
            occ.synchronize()
            faces = [int(f) for _, f in gmsh.model.getBoundary([(3, cv)], oriented=False)]
            side = [f for f in faces if gmsh.model.getType(2, f) == "Cylinder"]
            if len(side) != 1:
                raise RuntimeError("could not build a ply-interface cylinder")
            occ.remove([(3, cv)])
            occ.remove([(2, f) for f in faces if f != side[0]], recursive=True)
            tools.append((2, side[0]))
        occ.synchronize()
    for d in ([] if cyl else offs):
        r = occ.addRectangle(-2 * diag, -2 * diag, 0.0, 4 * diag, 4 * diag)
        if np.linalg.norm(ax) > 1e-12:
            occ.rotate([(2, r)], 0, 0, 0, *ax, ang)
        elif n[2] < 0:
            occ.rotate([(2, r)], 0, 0, 0, 1, 0, 0, np.pi)
        p = n * d + (c - np.dot(c, n) * n)
        occ.translate([(2, r)], *p)
        tools.append((2, r))
    occ.fragment([(3, v0)], tools)
    occ.synchronize()
    vols = [int(t) for _, t in gmsh.model.getEntities(3)]
    if len(vols) < len(offs) + 1 or (not cyl and len(vols) != len(offs) + 1):
        raise RuntimeError(f"The ply interfaces cut the part into {len(vols)} pieces instead of {len(offs) + 1} layers "
                           "(a ply interface misses the part, or a layer is not one piece).")
    owners = {}
    for v in vols:
        for _, f in gmsh.model.getBoundary([(3, v)], oriented=False):
            owners.setdefault(int(f), []).append(v)
    stray = [(2, f) for _, f in gmsh.model.getEntities(2) if int(f) not in owners and int(f) not in ref]
    if stray:                                           # the parts of the cutting planes outside the solid
        occ.remove(stray, recursive=True)
        occ.synchronize()
    if rev:
        # a revolved interface leaves its axis curve / pole point behind (they belong to no volume): remove every
        # curve and point that is not on a face of the layers, or they would become nodes without elements
        keep_f = [(2, f) for f in owners]
        keep_c = {int(c) for _, c in gmsh.model.getBoundary(keep_f, combined=False, oriented=False)}
        keep_p = {int(p_) for _, p_ in gmsh.model.getBoundary([(1, c) for c in keep_c], combined=False,
                                                              oriented=False)}
        loose = ([(1, int(c)) for _, c in gmsh.model.getEntities(1) if int(c) not in keep_c]
                 + [(0, int(p_)) for _, p_ in gmsh.model.getEntities(0) if int(p_) not in keep_p])
        if loose:
            occ.remove(loose)
            occ.synchronize()
    bounds = [-np.inf] + offs + [np.inf]
    ply = {}
    if not cyl:          # (cylindrical: a ring's centre of mass is on the axis - the plies are told apart later,
        for v in vols:   #  from the radius of every element's centroid)
            zc = float(np.dot(occ.getCenterOfMass(3, v), n))
            ply[v] = int(np.searchsorted(bounds, zc) - 1)
        if sorted(ply.values()) != list(range(len(vols))):
            raise RuntimeError("The layers of the layup could not be told apart.")
    parent = {}
    tol = 1e-6 * diag
    for f, vs in owners.items():
        if len(vs) != 1:
            continue                                    # between two layers
        (u0, v0_), (u1, v1_) = gmsh.model.getParametrizationBounds(2, f)
        hit = None
        seen = []                                       # (samples inside, best distance, candidates) for the message

        def samples():
            # a 7 x 7 grid of the face's parameter box first (as before); a narrow trimmed face (the rim strip of a
            # thin ply on a large dome: 0.2 mm wide) can have none of those inside it - then its centre of mass
            # brought onto the face, and a 25 x 25 grid (found 2026-12-14: R / t 100-180 domes failed to mesh)
            grid = (0.5, 0.31, 0.69, 0.17, 0.83, 0.05, 0.95)
            for a in grid:
                for b in grid:
                    yield [u0 + a * (u1 - u0), v0_ + b * (v1_ - v0_)]
            try:
                com = occ.getCenterOfMass(2, f)
                _q, uvc = gmsh.model.getClosestPoint(2, f, list(com))
                yield list(uvc)
            except Exception:  # noqa: BLE001
                pass
            for a in np.linspace(0.02, 0.98, 25):
                for b in np.linspace(0.02, 0.98, 25):
                    yield [u0 + a * (u1 - u0), v0_ + b * (v1_ - v0_)]
        for uv in samples():
                if not gmsh.model.isInside(2, f, uv, True):
                    continue
                pt = np.asarray(gmsh.model.getValue(2, f, uv), float)
                cand, best = [], np.inf
                for r, o in zip(ref, orig):
                    q, _uv = gmsh.model.getClosestPoint(2, r, pt.tolist())
                    d_ = float(np.linalg.norm(np.asarray(q) - pt))
                    best = min(best, d_)
                    if d_ < tol and gmsh.model.isInside(2, r, list(_uv), True):
                        cand.append(o)
                seen.append((best, len(cand)))
                if len(cand) == 1:
                    hit = cand[0]
                    break
        if hit is None:
            area = occ.getMass(2, f)
            info = (f"no sample point inside the face" if not seen else
                    f"closest distance to an original face {min(b_ for b_, _c in seen):.3g} mm (tolerance {tol:.3g}), "
                    f"candidates per sample {sorted(set(c for _b, c in seen))}")
            raise RuntimeError("A piece of the sliced part could not be matched to a face of the original part "
                               f"(face area {area:.4g} mm^2; {info}).")
        parent[f] = hit
    occ.remove([(2, r) for r in ref], recursive=True)
    occ.synchronize()
    return vols, ply, parent


GROW_OFFSET = 2000000       # face tag of the part of a face behind a crack-growth cut = tag + GROW_OFFSET


def _cut_plane(gmsh, vols, cut):
    """Crack growth: cut the solids by the plane through cut["point"] with normal cut["normal"] and give the pieces
    of the faces cut["faces"] that lie BEHIND the plane (normal . (x - point) < 0) the tag face + GROW_OFFSET.
    cut["kind"] "circle" / "curve" / "ellipse": the cut follows a circular / spline / elliptical front instead (the
    pieces inside it become tag + GROW_OFFSET); "ellipse" also makes an embedded crack given by its size.
    Everything else keeps the tags of the uncut model: the mesh is conformal across the cut and the output has the
    original bodies. Returns (volumes, {volume: original volume}, {face: output tag}); faces between two pieces of
    one body are not in the last map (they are inside the part)."""
    occ = gmsh.model.occ
    grow = {int(f) for f in cut["faces"]}
    bb = gmsh.model.getBoundingBox(-1, -1)
    diag = float(np.linalg.norm(np.array(bb[3:]) - np.array(bb[:3])))
    orig = sorted({int(f) for v in vols for _, f in gmsh.model.getBoundary([(3, v)], oriented=False)})
    ref = [int(t) for _, t in occ.copy([(2, f) for f in orig])]
    if cut.get("kind") == "circle":
        # a circular front (penny, corner, semicircular surface crack growing evenly): the cut is the exact
        # cylinder of the new radius about the circle's axis (normal to the crack plane)
        pn = np.asarray(cut["plane_normal"], float)
        pn /= np.linalg.norm(pn)
        cc = np.asarray(cut["center"], float)
        R = float(cut["radius"])
        # built from circular arcs swept along the normal (a full periodic cylinder face cannot be meshed once
        # its seam lies in the part - "Impossible to mesh periodic surface"); the arcs span the front's angles
        # plus a margin, or two half circles for a closed front
        e1 = np.asarray(cut["e1"], float)
        e1 = e1 - np.dot(e1, pn) * pn
        e1 /= np.linalg.norm(e1)
        a0, a1 = float(cut["angles"][0]), float(cut["angles"][1])
        if cut.get("closed") or a1 - a0 > 1.8 * np.pi:
            a0, a1 = -np.pi, np.pi
        # angles counted from the arc's start (beyond the front's end, outside the part): the circle's seam
        # (parameter 0) is then where the arc begins, never inside the part
        e2 = np.cross(pn, e1)
        xs = np.cos(a0) * e1 + np.sin(a0) * e2
        span = a1 - a0
        r_dims = []
        base = cc - 2 * diag * pn
        for b0, b1 in ((0.0, 0.5 * span), (0.5 * span, span)):
            arc = occ.addCircle(*base, R, -1, b0, b1, zAxis=list(pn), xAxis=list(xs))
            r_dims += [(d, t) for d, t in occ.extrude([(1, arc)], *(4 * diag * pn)) if d == 2]
        occ.synchronize()
        inside_is_crack = bool(cut.get("crack_inside", True))

        def behind(pt):
            v = pt - cc
            rr = float(np.linalg.norm(v - np.dot(v, pn) * pn))
            return (rr < R) == inside_is_crack
    elif cut.get("kind") == "ellipse":
        # an embedded penny-shaped or elliptical crack given by its size (structural/fracture.py imprint): the cut is
        # the elliptic cylinder through the crack's edge, normal to the crack plane - two arcs of the exact ellipse
        # (major axis e1, radii r1 >= r2) swept along the normal; the arcs span the front's parametric angles plus a
        # margin (their ends lie outside the part), or the whole ellipse in two halves for a closed front
        pn = np.asarray(cut["plane_normal"], float)
        pn /= np.linalg.norm(pn)
        cc = np.asarray(cut["center"], float)
        e1 = np.asarray(cut["e1"], float)
        e1 = e1 - np.dot(e1, pn) * pn
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(pn, e1)
        R1, R2 = float(cut["radius"]), float(cut["radius2"])
        if R2 > R1:
            raise RuntimeError("Ellipse cut: radius (along e1) must be the larger semi-axis.")
        lo, hi = float(cut["angles"][0]), float(cut["angles"][1])
        if cut.get("closed") or hi - lo > 1.8 * np.pi:
            lo, hi = -np.pi, np.pi
        a0 = lo % (2 * np.pi)                       # the arcs' parameters: from a0 in [0, 2 pi) on
        half = 0.5 * (hi - lo)
        r_dims = []
        base = cc - 2 * diag * pn
        for b0, b1 in ((a0, a0 + half), (a0 + half, a0 + 2 * half)):
            arc = occ.addEllipse(*base, R1, R2, -1, b0, b1, zAxis=list(pn), xAxis=list(e1))
            r_dims += [(d, t) for d, t in occ.extrude([(1, arc)], *(4 * diag * pn)) if d == 2]
        occ.synchronize()
        inside_is_crack = bool(cut.get("crack_inside", True))

        def behind(pt):
            v = pt - cc
            return ((float(v @ e1) / R1) ** 2 + (float(v @ e2) / R2) ** 2 < 1.0) == inside_is_crack
    elif cut.get("kind") == "curve":
        # curved front: the cut is the new front line (a spline through cut["points"], in the crack plane, with
        # its ends carried on straight beyond the part) swept along the crack-plane normal through the whole part
        pn = np.asarray(cut["plane_normal"], float)
        pn /= np.linalg.norm(pn)
        Q = np.asarray(cut["points"], float)
        Lq = np.asarray(cut["l"], float)
        closed = bool(cut.get("closed"))
        pts = list(Q)
        if not closed:
            t0, t1 = Q[0] - Q[1], Q[-1] - Q[-2]
            t0, t1 = t0 / np.linalg.norm(t0), t1 / np.linalg.norm(t1)
            # carried on straight: several points on the end tangent (spaced like the front's own points, then far
            # out) keep the spline from overshooting where it leaves the front
            h0, h1 = float(np.linalg.norm(Q[1] - Q[0])), float(np.linalg.norm(Q[-1] - Q[-2]))
            pre = [Q[0] + x * t0 for x in (2 * diag, diag, 3 * h0, 2 * h0, h0)]
            post = [Q[-1] + x * t1 for x in (h1, 2 * h1, 3 * h1, diag, 2 * diag)]
            pts = pre + pts + post
        tags = [occ.addPoint(*(p - 2 * diag * pn)) for p in pts]
        if closed:
            tags.append(tags[0])
        cv = occ.addSpline(tags)
        ex = occ.extrude([(1, cv)], *(4 * diag * pn))
        r_dims = [(d, t) for d, t in ex if d == 2]

        def behind(pt):
            d = np.linalg.norm(Q - pt, axis=1)
            k = int(np.argmin(d))
            return float(np.dot(pt - Q[k], Lq[k])) < 0.0
    else:
        n = np.asarray(cut["normal"], float)
        n /= np.linalg.norm(n)
        p0 = np.asarray(cut["point"], float)
        r = occ.addRectangle(-2 * diag, -2 * diag, 0.0, 4 * diag, 4 * diag)
        ax = np.cross([0.0, 0.0, 1.0], n)
        if np.linalg.norm(ax) > 1e-12:
            occ.rotate([(2, r)], 0, 0, 0, *ax, float(np.arccos(np.clip(n[2], -1.0, 1.0))))
        elif n[2] < 0:
            occ.rotate([(2, r)], 0, 0, 0, 1, 0, 0, np.pi)
        c = 0.5 * (np.array(bb[:3]) + np.array(bb[3:]))
        occ.translate([(2, r)], *(p0 + (c - p0) - np.dot(c - p0, n) * n))
        r_dims = [(2, r)]

        def behind(pt):
            return float(np.dot(pt - p0, n)) < 0.0
    _out, omap = occ.fragment([(3, v) for v in vols], r_dims)
    occ.synchronize()
    vparent = {}
    for v, pieces in zip(vols, omap[:len(vols)]):
        for d, t in pieces:
            if d == 3:
                vparent[int(t)] = int(v)
    new_vols = [int(t) for _, t in gmsh.model.getEntities(3)]
    if sorted(new_vols) != sorted(vparent):
        raise RuntimeError("The crack-growth cut could not be traced back to the original bodies.")
    owners = {}
    for v in new_vols:
        for _, f in gmsh.model.getBoundary([(3, v)], oriented=False):
            owners.setdefault(int(f), []).append(v)
    stray = [(2, f) for _, f in gmsh.model.getEntities(2) if int(f) not in owners and int(f) not in ref]
    if stray:
        occ.remove(stray, recursive=True)
        occ.synchronize()
    label = {}
    tol = 1e-6 * diag
    for f, vs in owners.items():
        if len(vs) == 2 and vparent[vs[0]] == vparent[vs[1]]:
            continue                                    # the cut itself: inside one body
        (u0, v0_), (u1, v1_) = gmsh.model.getParametrizationBounds(2, f)
        hit, pt = None, None
        for a in (0.5, 0.31, 0.69, 0.17, 0.83, 0.05, 0.95):
            for b in (0.5, 0.31, 0.69, 0.17, 0.83, 0.05, 0.95):
                uv = [u0 + a * (u1 - u0), v0_ + b * (v1_ - v0_)]
                if not gmsh.model.isInside(2, f, uv, True):
                    continue
                pt = np.asarray(gmsh.model.getValue(2, f, uv), float)
                cand = []
                for rf, o in zip(ref, orig):
                    q, _uv = gmsh.model.getClosestPoint(2, rf, pt.tolist())
                    if np.linalg.norm(np.asarray(q) - pt) < tol and gmsh.model.isInside(2, rf, list(_uv), True):
                        cand.append(o)
                if len(cand) == 1:
                    hit = cand[0]
                    break
            if hit is not None:
                break
        if hit is None:
            raise RuntimeError("A piece of the cut part could not be matched to a face of the original part.")
        label[f] = hit + GROW_OFFSET if (hit in grow and behind(pt)) else hit
    occ.remove([(2, rf) for rf in ref], recursive=True)
    occ.synchronize()
    if grow and not any(t >= GROW_OFFSET for t in label.values()):
        raise RuntimeError("The crack-growth cut does not cross the ligament face.")
    return new_vols, vparent, label


CRACK_A_TAG = 3000001      # face tag of the crack surface, first side (full-model crack, geometry["crack_surface"])
CRACK_B_TAG = 3000002      # face tag of the crack surface, second side (the duplicated nodes)


def _match_faces(gmsh, new_vols, ref, orig, tol):
    """Map every boundary face of new_vols to the original face (tag in orig, copy in ref) it lies on."""
    label = {}
    for v in new_vols:
        for _, f in gmsh.model.getBoundary([(3, v)], oriented=False):
            f = int(f)
            if f in label:
                continue
            (u0, v0_), (u1, v1_) = gmsh.model.getParametrizationBounds(2, f)
            hit = None
            for a in (0.5, 0.31, 0.69, 0.17, 0.83, 0.05, 0.95):
                for b in (0.5, 0.31, 0.69, 0.17, 0.83, 0.05, 0.95):
                    uv = [u0 + a * (u1 - u0), v0_ + b * (v1_ - v0_)]
                    if not gmsh.model.isInside(2, f, uv, True):
                        continue
                    pt = np.asarray(gmsh.model.getValue(2, f, uv), float)
                    cand = []
                    for rf, o in zip(ref, orig):
                        q, _uv = gmsh.model.getClosestPoint(2, rf, pt.tolist())
                        if np.linalg.norm(np.asarray(q) - pt) < tol and gmsh.model.isInside(2, rf, list(_uv), True):
                            cand.append(o)
                    if len(cand) == 1:
                        hit = cand[0]
                        break
                if hit is not None:
                    break
            if hit is None:
                raise RuntimeError("A face of the cracked part could not be matched to a face of the original part.")
            label[f] = hit
    return label


def _embed_crack(gmsh, vols, crack_def):
    """Full-model crack: the planar polygons crack_def["polys"] (each a list of points, mm; carried on beyond the
    part where the crack is open) and the flat elliptical disks crack_def["disks"] ({"center", "normal", "e1", "r1",
    "r2"}: a penny / elliptical crack, its edge a curved front) are embedded in the solid. Pieces outside the solid
    are deleted. Returns
    (volumes, {volume: original volume}, {boundary face: original face}, info) with info = dict(faces (the crack's
    surface entities), open (curves of the crack on the part's surface: its nodes are duplicated), front (curves bounded
    by one crack face only: the crack front, nodes shared), kink (curves between two crack faces))."""
    occ = gmsh.model.occ
    bb = gmsh.model.getBoundingBox(-1, -1)
    diag = float(np.linalg.norm(np.array(bb[3:]) - np.array(bb[:3])))
    orig = sorted({int(f) for v in vols for _, f in gmsh.model.getBoundary([(3, v)], oriented=False)})
    ref = [int(t) for _, t in occ.copy([(2, f) for f in orig])]
    surfs = []
    for poly in crack_def.get("polys") or []:
        P = [occ.addPoint(*[float(x) for x in p]) for p in poly]
        L = [occ.addLine(P[i], P[(i + 1) % len(P)]) for i in range(len(P))]
        surfs.append(occ.addPlaneSurface([occ.addCurveLoop(L)]))
    for dk in crack_def.get("disks") or []:
        # a flat elliptical (or circular) crack: centre, normal, major-axis direction e1, radii r1 >= r2 - its edge
        # inside the part is a curved front (a penny / elliptical crack modelled in full, mixed mode)
        n = np.asarray(dk["normal"], float)
        e1 = np.asarray(dk.get("e1") or np.cross(n, [1.0, 0.0, 0.0] if abs(n[0]) < 0.9 else [0.0, 1.0, 0.0]), float)
        e1 = e1 - (e1 @ n) * n
        r1, r2 = float(dk["r1"]), float(dk.get("r2") or dk["r1"])
        if r2 > r1:
            r1, r2, e1 = r2, r1, np.cross(n, e1)
        surfs.append(occ.addDisk(*[float(x) for x in dk["center"]], r1, r2, zAxis=[float(x) for x in n],
                                 xAxis=[float(x) for x in e1 / np.linalg.norm(e1)]))
    _out, omap = occ.fragment([(3, v) for v in vols], [(2, s) for s in surfs])
    occ.synchronize()
    vparent = {}
    for v, pieces in zip(vols, omap[:len(vols)]):
        for d, t in pieces:
            if d == 3:
                vparent[int(t)] = int(v)
    new_vols = [int(t) for _, t in gmsh.model.getEntities(3)]
    if sorted(new_vols) != sorted(vparent) or len(new_vols) != len(vols):
        raise RuntimeError("The crack surface cuts a body into separate pieces - a crack must end inside the part "
                           "(its front).")
    pieces = {int(t) for m in omap[len(vols):] for d, t in m if d == 2}
    emb = {int(t) for v in new_vols for d, t in gmsh.model.mesh.getEmbedded(3, v) if d == 2}
    crack = sorted(pieces & emb)
    gone = sorted(pieces - emb)
    if gone:
        occ.remove([(2, t) for t in gone], recursive=True)
        occ.synchronize()
    if not crack:
        raise RuntimeError("The crack surface does not lie inside the part.")
    label = _match_faces(gmsh, new_vols, ref, orig, 1e-6 * diag)
    occ.remove([(2, rf) for rf in ref], recursive=True)
    occ.synchronize()
    outer = [int(t) for _, t in gmsh.model.getEntities(2) if int(t) not in crack]
    # the crack's edges ON the part's surface: curves that bound an outer face, or are embedded in one (a dangling
    # edge on a top / bottom face does not split it)
    on_outer = {int(t) for f in outer for d, t in gmsh.model.mesh.getEmbedded(2, f) if d == 1}
    info = dict(faces=crack, open=[], front=[], kink=[])
    for c in sorted({int(x) for f in crack for x in gmsh.model.getAdjacencies(2, f)[1]}):
        up, _ = gmsh.model.getAdjacencies(1, c)
        n_crack = sum(1 for s in up if int(s) in crack)
        if any(int(s) in outer for s in up) or c in on_outer:
            info["open"].append(c)
        elif n_crack == 1:
            info["front"].append(c)
        else:
            info["kink"].append(c)
    if not info["front"]:
        raise RuntimeError("The crack has no front inside the part (it runs right through it).")
    return new_vols, vparent, label, info


def _reattach_to_tets(tris, tets, coords):
    """After the Crack plugin: a surface triangle that touches the crack can keep an original node while the
    tetrahedron under it was moved to the node's copy (seen 2026-12-09 where two crack pieces meet on the part's
    surface - the triangle's edge is then in no element and the solvers' face lookup fails). Every boundary triangle
    that is not a face of some tetrahedron gets the copies of its nodes that make it one."""
    corner = tets[:, :4]
    faces = set()
    for a, b, c, d in corner:
        for tri in ((a, b, c), (a, b, d), (a, c, d), (b, c, d)):
            faces.add(tuple(sorted((int(tri[0]), int(tri[1]), int(tri[2])))))
    bad = [i for i, t in enumerate(tris) if tuple(sorted(int(x) for x in t)) not in faces]
    if not bad:
        return tris
    used = np.unique(corner)
    key = np.round(coords[used] / max(float(np.ptp(coords)), 1e-300) * 1e9).astype(np.int64)
    groups = {}
    for n, k in zip(used, map(tuple, key)):
        groups.setdefault(k, []).append(int(n))
    scale = max(float(np.ptp(coords)), 1e-300)

    def twins(n):
        k = tuple(np.round(coords[n] / scale * 1e9).astype(np.int64))
        return groups.get(k, [int(n)])
    import itertools
    out = tris.copy()
    for i in bad:
        for combo in itertools.product(*(twins(int(x)) for x in tris[i])):
            if tuple(sorted(combo)) in faces:
                out[i] = combo
                break
        else:
            raise RuntimeError("Crack: a surface triangle next to the crack belongs to no element after the crack "
                               "surface was opened - the mesh is not valid.")
    return out


ENCLOSE_NAME = "Fluid (around the model)"


def _enclose(gmsh, vols, enc):
    """Vibro-acoustics (C9): a sphere of fluid around the model, imprinted on it (one conformal mesh, the model's outer
    faces become the wet interfaces). enc = {"radius": mm (0 = automatic: 1.5 x the half-diagonal of the model's
    bounding box), "center": [x, y, z] (None = the bounding box centre)}. The fluid body is named ENCLOSE_NAME."""
    occ = gmsh.model.occ
    bb = np.array(gmsh.model.getBoundingBox(-1, -1), float)
    c = np.asarray(enc.get("center") if enc.get("center") is not None else 0.5 * (bb[:3] + bb[3:]), float)
    half = 0.5 * float(np.linalg.norm(bb[3:] - bb[:3]))
    r = float(enc.get("radius") or 0.0) or 1.5 * half
    far = float(np.max(np.linalg.norm(np.array([[bb[i], bb[j], bb[k]] for i in (0, 3) for j in (1, 4)
                                                 for k in (2, 5)]) - c, axis=1)))
    if r <= far * 1.001:
        raise RuntimeError(f"The fluid sphere (radius {r:g} mm) must enclose the whole model (its farthest corner is "
                           f"{far:.4g} mm from the centre).")
    s = occ.addSphere(*c, r)
    _out, omap = occ.fragment([(3, s)], [(3, v) for v in vols])
    occ.synchronize()
    inner = {t for m_ in omap[1:] for (_d, t) in m_}
    fluid = [t for (_d, t) in omap[0] if t not in inner]
    for t in fluid:
        gmsh.model.setEntityName(3, t, ENCLOSE_NAME)


def _child(job_path: str, out_path: str):
    import gmsh
    with open(job_path, encoding="utf-8") as fh:
        job = json.load(fh)
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 1)
    gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    gmsh.model.add("m")
    notes = _build(gmsh, job["geometry"])

    vols = [t for (_, t) in gmsh.model.getEntities(3)]
    if not vols:
        raise RuntimeError("The geometry has no solid bodies (is the file a closed solid?)")
    if job["geometry"].get("enclose") and job.get("mode", "mesh") in ("mesh", "mesh2", "tess"):
        _enclose(gmsh, vols, job["geometry"]["enclose"])
        vols = [t for (_, t) in gmsh.model.getEntities(3)]
    if job["geometry"].get("fragment") and len(vols) > 1:
        # assembly: imprint the bodies on each other. Touching faces become ONE shared face (an "interface"), the
        # mesh is conformal across it (= bonded), and SPLIT_OFFSET-tagged copies are made later for the
        # interfaces the study marks as contact / free.
        gmsh.model.occ.fragment([(3, v) for v in vols], [])
        gmsh.model.occ.synchronize()
        vols = [t for (_, t) in gmsh.model.getEntities(3)]
    if job["geometry"].get("fuse") and len(vols) > 1:
        # granular study: the solids are the space the particles fill. Where they touch or overlap they are one space:
        # until 2026-12-25 the faces between them stood as walls inside the container (tests/check_dem.py K12)
        gmsh.model.occ.fuse([(3, vols[0])], [(3, v) for v in vols[1:]])
        gmsh.model.occ.synchronize()
        vols = [t for (_, t) in gmsh.model.getEntities(3)]
    names = []
    for v in vols:
        nm = (gmsh.model.getEntityName(3, v) or "").split("/")[-1].strip()
        if not nm or "open cascade" in nm.lower() or "translator" in nm.lower():
            nm = f"Body {len(names) + 1}"
        if nm in names:
            nm = f"{nm} ({len(names) + 1})"
        names.append(nm)

    # laminate: cut the solid at the ply interfaces (conformal mesh; the output keeps ONE body and the faces of
    # the uncut solid, plus the ply index of every element)
    sl = job["geometry"].get("slices") if job.get("mode", "mesh") in ("mesh", "mesh2") else None
    ply_of = parent = v_orig = None
    if sl and sl.get("offsets"):
        if len(vols) != 1:
            raise RuntimeError("A layup needs a part that is one solid body.")
        v_orig = vols[0]
        vols, ply_of, parent = _slice(gmsh, v_orig, sl)
    vparent = {int(v): int(v_orig) for v in vols} if parent is not None else None
    vols_out = [v_orig] if parent is not None else None
    cut = job["geometry"].get("crack_cut") if job.get("mode", "mesh") in ("mesh", "mesh2") else None
    if cut:
        if parent is not None:
            raise RuntimeError("Crack growth and a layup cannot be combined.")
        vols_out = [int(v) for v in vols]
        vols, vparent, parent = _cut_plane(gmsh, vols, cut)
    crack_def = job["geometry"].get("crack_surface") if job.get("mode", "mesh") in ("mesh", "mesh2") else None
    crack_info = None
    if crack_def:
        if parent is not None:
            raise RuntimeError("A crack in the full model cannot be combined with a layup or a symmetric crack cut.")
        vols_out = [int(v) for v in vols]
        vols, vparent, parent, crack_info = _embed_crack(gmsh, vols, crack_def)

    face_body = []
    for v in vols:
        _, down = gmsh.model.getAdjacencies(3, v)
        for f in down:
            face_body.append((int(f), int(v)))

    size = float(job.get("size", 5.0))
    mode = job.get("mode", "mesh")
    if mode in ("tess", "walls"):
        # tess: coarse surface triangulation for picking/display.  walls: as few triangles as possible on
        # flat faces (DEM walls - every triangle edge is a potential double contact: a box has 16), the round ones
        # by their curvature.
        bb = gmsh.model.getBoundingBox(-1, -1)
        diag = float(np.linalg.norm(np.array(bb[3:]) - np.array(bb[:3])))
        least = size
        size = max(diag / 40.0 if mode == "tess" else 2.0 * diag, 1e-3)
        if mode == "walls":
            # here the job's size is the smallest side a round wall may get (mm). A CAD point without a size of its own
            # means a tenth of the model to Gmsh (2026-12-25: a plain box had 162 triangles), so it is set
            job["min_ratio"] = min(1.0, least / size)
            gmsh.model.mesh.setSize(gmsh.model.getEntities(0), size)
    refine = job["geometry"].get("refine") or []
    if refine and mode in ("mesh", "mesh2"):
        # local refinement: element size grows from `size` inside the ball to the global size outside
        fids = []
        for r in refine:
            f = gmsh.model.mesh.field.add("Ball")
            gmsh.model.mesh.field.setNumber(f, "Radius", float(r["radius"]))
            gmsh.model.mesh.field.setNumber(f, "Thickness", float(r.get("thickness", r["radius"])))
            gmsh.model.mesh.field.setNumber(f, "VIn", float(r["size"]))
            gmsh.model.mesh.field.setNumber(f, "VOut", size)
            for k, c in zip(("XCenter", "YCenter", "ZCenter"), r["center"]):
                gmsh.model.mesh.field.setNumber(f, k, float(c))
            fids.append(f)
        fm = gmsh.model.mesh.field.add("Min")
        gmsh.model.mesh.field.setNumbers(fm, "FieldsList", fids)
        gmsh.model.mesh.field.setAsBackgroundMesh(fm)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        # the smaller of the caller's minimum and the balls' sizes (found 2026-12-13: the balls replaced it and a
        # 1 mm hole could no longer be meshed at a 2 mm ball size)
        job["min_ratio"] = min(float(job.get("min_ratio", 0.2)), min(float(r["size"]) for r in refine) / size)
    else:
        fm = None
    sfield = job.get("size_field") if mode in ("mesh", "mesh2") else None
    if sfield:
        # adaptive refinement: the wanted element size is given at the nodes of a previous (linear tetrahedra)
        # mesh; Gmsh interpolates it as a background field. `size` stays the upper limit.
        d = np.load(sfield)
        P, T, H = np.asarray(d["nodes"], float), np.asarray(d["tets"], np.int64)[:, :4], np.asarray(d["h"], float)
        # Gmsh's list data wants each element's x of all 4 nodes, then the y, then the z (then the values): the
        # interleaved x1 y1 z1 x2 ... put every node somewhere else and the refinement was lost (review 2026-12-24,
        # shown with gmsh.view.probe)
        data = np.hstack([P[T].transpose(0, 2, 1).reshape(len(T), 12), H[T]]).ravel()
        view = gmsh.view.add("size")
        gmsh.view.addListData(view, "SS", len(T), data.tolist())
        fpv = gmsh.model.mesh.field.add("PostView")
        gmsh.model.mesh.field.setNumber(fpv, "ViewTag", view)
        if fm is not None:                     # refinement balls as well: the finer of the two (they were dropped)
            fb = gmsh.model.mesh.field.add("Min")
            gmsh.model.mesh.field.setNumbers(fb, "FieldsList", [fm, fpv])
            gmsh.model.mesh.field.setAsBackgroundMesh(fb)
        else:
            gmsh.model.mesh.field.setAsBackgroundMesh(fpv)
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
        gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
        job["min_ratio"] = min(float(job.get("min_ratio", 1.0)), max(float(H.min()) / size, 1e-3))
        refine = True
    gmsh.option.setNumber("Mesh.MeshSizeMax", size)
    gmsh.option.setNumber("Mesh.MeshSizeMin", size * float(job.get("min_ratio", 0.2)))
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 0 if sfield else int(job.get("curvature", 12)))
    if not refine:
        gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 1)
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10)  # HXT, multithreaded
    gmsh.option.setNumber("Mesh.Optimize", 1)
    # Deterministic meshing: Gmsh's parallel meshers give a slightly different mesh on every run (found
    # 2026-12-06: the same box produced two different wall triangulations). One thread -> the same model always
    # gets the same mesh, so results are reproducible to the last digit.
    gmsh.option.setNumber("General.NumThreads", 1)
    for _k in ("Mesh.MaxNumThreads1D", "Mesh.MaxNumThreads2D", "Mesh.MaxNumThreads3D"):
        gmsh.option.setNumber(_k, 1)

    quad = mode == "mesh2"
    if quad:
        gmsh.option.setNumber("Mesh.ElementOrder", 2)
        gmsh.option.setNumber("Mesh.SecondOrderLinear", 0)      # mid-nodes on the curved CAD faces
    if mode in ("mesh", "mesh2") and not sfield and int(job.get("curvature", 12)) > 0:
        limit_growth(gmsh, size, background=fm)
    gmsh.model.mesh.generate(2 if mode in ("tess", "walls") else 3)
    if mode in ("mesh", "mesh2"):
        remove_flat_tets(gmsh, quad)
    crack_front_tags = []
    if crack_info:
        # Gmsh's Crack plugin: duplicate the nodes of the crack surface (the open edges on the part's surface and
        # the kinks included, the front not), re-attach the elements on one side to the copies, and put that side's
        # triangles on a new surface entity. Checked 2026-12-09: the crack then appears twice among the tets' free
        # faces and the front stays closed (docs/plan_mixed_mode_crack.md).
        for c in crack_info["front"]:
            crack_front_tags += [int(x) for x in gmsh.model.mesh.getNodes(1, c, includeBoundary=True)[0]]
        pg = gmsh.model.addPhysicalGroup(2, crack_info["faces"])
        before = {int(t) for _, t in gmsh.model.getEntities(2)}
        gmsh.plugin.setNumber("Crack", "Dimension", 2)
        gmsh.plugin.setNumber("Crack", "PhysicalGroup", pg)
        if crack_info["open"]:
            gmsh.plugin.setNumber("Crack", "OpenBoundaryPhysicalGroup",
                                  gmsh.model.addPhysicalGroup(1, crack_info["open"]))
        gmsh.plugin.run("Crack")
        side_b = sorted({int(t) for _, t in gmsh.model.getEntities(2)} - before)
        if not side_b:
            raise RuntimeError("The crack surface could not be opened (Gmsh Crack plugin made no second side).")
        host = {}
        for v in vols:
            for d, t in gmsh.model.mesh.getEmbedded(3, v):
                if d == 2:
                    host[int(t)] = int(v)
        v0 = host.get(crack_info["faces"][0], int(vols[0]))
        for f in crack_info["faces"]:
            face_body.append((int(f), host.get(int(f), v0)))
            parent[int(f)] = CRACK_A_TAG
        for f in side_b:
            face_body.append((int(f), v0))
            parent[int(f)] = CRACK_B_TAG

    ntags, coords, _ = gmsh.model.mesh.getNodes()
    ntags = ntags.astype(np.int64)
    coords = coords.reshape(-1, 3)
    order = np.argsort(ntags)
    ntags, coords = ntags[order], coords[order]
    lookup = {int(t): i for i, t in enumerate(ntags)}
    idx = np.vectorize(lambda t: lookup[int(t)], otypes=[np.int64])
    crack_front = np.array(sorted({lookup[t] for t in crack_front_tags}), np.int64) if crack_front_tags else None

    tets, tet_body = [], []
    if mode in ("mesh", "mesh2"):
        want, nn = (11, 10) if quad else (4, 4)
        for v in vols:
            etypes, _, enodes = gmsh.model.mesh.getElements(3, v)
            for et, en in zip(etypes, enodes):
                if et != want:
                    raise RuntimeError(f"unexpected element type {et} in volume {v}")
                t = idx(en).reshape(-1, nn)
                if quad:
                    t = canonical_tet10(t, coords)
                tets.append(t)
                tet_body.append(np.full(len(t), v, dtype=np.int64))
    tets = np.concatenate(tets) if tets else np.zeros((0, 4), np.int64)
    tet_body = np.concatenate(tet_body) if tet_body else np.zeros(0, np.int64)
    if quad and len(tets):
        n_fix = straighten_invalid_tet10(tets, coords)
        if n_fix:
            print(f"Straightened {n_fix} quadratic element(s) whose curved mid-side nodes made them inside out or "
                  f"flat (their edges are now straight)", flush=True)
    tet_ply = None
    if ply_of is not None and sl.get("kind") == "revolve":
        # dome: the distance of each element's centroid from the inner profile, against the interface offsets
        from scipy.spatial import cKDTree
        ax_n = np.asarray(sl["normal"], float) / np.linalg.norm(sl["normal"])
        d = coords[tets[:, :4]].mean(axis=1) - np.asarray(sl["point"], float)
        zz = d @ ax_n
        rho = np.linalg.norm(d - np.outer(zz, ax_n), axis=1)
        dist, _i = cKDTree(np.asarray(sl["inner"], float)).query(np.stack([rho, zz], 1))
        tet_ply = np.searchsorted(np.array(sorted(float(x) for x in sl["offsets"])), dist).astype(np.int64)
    elif ply_of is not None and sl.get("kind") == "sphere":
        d = coords[tets[:, :4]].mean(axis=1) - np.asarray(sl["point"], float)
        tet_ply = np.searchsorted(np.array(sorted(float(x) for x in sl["offsets"])),
                                  np.linalg.norm(d, axis=1)).astype(np.int64)
    elif ply_of is not None and sl.get("kind") == "cylinder":
        ax_n = np.asarray(sl["normal"], float) / np.linalg.norm(sl["normal"])
        d = coords[tets[:, :4]].mean(axis=1) - np.asarray(sl["point"], float)
        rad = np.linalg.norm(d - np.outer(d @ ax_n, ax_n), axis=1)
        tet_ply = np.searchsorted(np.array(sorted(float(x) for x in sl["offsets"])), rad).astype(np.int64)
    elif ply_of is not None:
        tet_ply = np.vectorize(lambda v: ply_of[int(v)], otypes=[np.int64])(tet_body)
    if vparent is not None and len(tet_body):
        tet_body = np.vectorize(lambda v: vparent[int(v)], otypes=[np.int64])(tet_body)

    # ---- interfaces: faces that belong to two bodies (only in imprinted assemblies)
    owners = {}
    for f, v in face_body:
        owners.setdefault(f, []).append(v)
    interfaces = [(f, vs[0], vs[1]) for f, vs in owners.items() if len(vs) == 2]
    split = [int(x) for x in (job["geometry"].get("split_faces") or [])] if mode in ("mesh", "mesh2") else []
    if split and parent is not None:
        # the split list holds the original face numbers; a crack cut or a layup renumbers the faces (found
        # 2026-12-13: the split could miss its face or hit another) - not combined
        raise RuntimeError("Contact or free interfaces between parts cannot be combined with a crack or a layup in "
                           "one study: bond the interfaces, or model the crack / layup in a study of its own.")
    split_copies = []          # (new face tag, body, triangles) for the second side of each split interface
    dup = {}                                                 # body -> {old node: new node}
    if split and len(tets):
        extra = []
        nxt = len(coords)
        for f, a, b in interfaces:
            if f not in split:
                continue
            etypes, _, enodes = gmsh.model.mesh.getElements(2, f)
            fn, ft = [], []
            for et, en in zip(etypes, enodes):
                if et in (2, 9):
                    e2 = idx(en).reshape(-1, 3 if et == 2 else 6)
                    fn.append(e2.ravel())
                    ft.append(e2[:, :3])
            if not fn:
                continue
            m = dup.setdefault(b, {})
            for n0 in np.unique(np.concatenate(fn)):
                if int(n0) not in m:
                    m[int(n0)] = nxt
                    extra.append(coords[n0])
                    nxt += 1
            split_copies.append((f + SPLIT_OFFSET, b, np.concatenate(ft)))      # (mapped once every copy exists)
            face_body = [(ff, vv) for (ff, vv) in face_body if not (ff == f and vv == b)] + [(f + SPLIT_OFFSET, b)]
        # a body bonded to a duplicated body across a face that holds duplicated nodes (the edge where three bodies
        # meet) takes the same copies there - or the bonded interface tears along that edge (found 2026-12-13:
        # an L of three blocks with one split interface lost 5 / 9 shared nodes on the bonded one)
        def face_nodes_of(ff):
            et_, _e, en_ = gmsh.model.mesh.getElements(2, ff)
            got = [idx(en).ravel() for t_, en in zip(et_, en_) if t_ in (2, 9)]
            return np.unique(np.concatenate(got)) if got else np.zeros(0, np.int64)
        bonded = [(f2, a2, b2) for f2, a2, b2 in interfaces if f2 not in split]
        bonded_nodes = {f2: face_nodes_of(f2) for f2, _a, _b in bonded}
        # two bodies split from each other never end up with the same copy: where three bodies meet (a|b split, b-c
        # and c-a bonded) one bond gives way along that edge instead - re-gluing the split there put the same nodes
        # in both contact surfaces (review 2026-12-13)
        split_pair = {frozenset((a2, b2)) for f2, a2, b2 in interfaces if f2 in split}
        changed = True
        while changed and bonded:
            changed = False
            for f2, a2, b2 in bonded:
                for x, y in ((a2, b2), (b2, a2)):
                    mx = dup.get(x)
                    if not mx:
                        continue
                    my = dup.setdefault(y, {})
                    for n0 in bonded_nodes[f2]:
                        n0 = int(n0)
                        if n0 in mx and n0 not in my:
                            if any(frozenset((y, z)) in split_pair and dup.get(z, {}).get(n0, n0) == mx[n0]
                                   for z in list(dup) + [z_ for pr in split_pair for z_ in pr]):
                                continue
                            my[n0] = mx[n0]
                            changed = True
        dup = {k: v for k, v in dup.items() if v}
        if extra:
            coords = np.vstack([coords, np.array(extra)])
            for b, m in dup.items():
                sel = np.nonzero(tet_body == b)[0]
                tb = tets[sel]
                keys = np.array(list(m.keys()), np.int64)
                vals = np.array(list(m.values()), np.int64)
                lut = np.arange(len(coords), dtype=np.int64)
                lut[keys] = vals
                tets[sel] = lut[tb]

    tris, tri_face = [], []
    for f in dict.fromkeys(f for f, _v in face_body if f < SPLIT_OFFSET):
        if parent is not None and f not in parent:
            continue                                         # face between two plies: inside the part
        etypes, _, enodes = gmsh.model.mesh.getElements(2, f)
        for et, en in zip(etypes, enodes):
            if et not in (2, 9):
                continue
            t = idx(en).reshape(-1, 3 if et == 2 else 6)[:, :3]      # corner triangles for display/picking
            own = owners.get(f, [])
            if len(own) == 2 and f in split and own[0] in dup:
                # the first side of a split face whose body has copies from another split face (two split interfaces
                # meeting at an edge): its triangles use that body's nodes
                mm = dup[own[0]]
                t = np.vectorize(lambda q, mm=mm: mm.get(int(q), int(q)), otypes=[np.int64])(t)
            elif len(own) == 2 and f not in split and (own[0] in dup or own[1] in dup):
                # a bonded interface next to a split one: both sides use the same (duplicated) nodes along the edge
                mm = {**dup.get(own[1], {}), **dup.get(own[0], {})}
                t = np.vectorize(lambda q, mm=mm: mm.get(int(q), int(q)), otypes=[np.int64])(t)
            elif len(own) == 1 and own[0] in dup:
                # an outer face of a body whose interface nodes were duplicated: its triangles along the split
                # edge must use that body's own (duplicated) nodes, or fixtures / loads there hit the other part
                mm = dup[own[0]]
                t = np.vectorize(lambda q, mm=mm: mm.get(int(q), int(q)), otypes=[np.int64])(t)
            tris.append(t)
            tri_face.append(np.full(len(t), f if parent is None else parent[f], dtype=np.int64))
    for ftag, b_, t in split_copies:
        mm = dup.get(b_, {})
        tris.append(np.vectorize(lambda q, mm=mm: mm.get(int(q), int(q)), otypes=[np.int64])(t))
        tri_face.append(np.full(len(t), ftag, dtype=np.int64))
    tris = np.concatenate(tris) if tris else np.zeros((0, 3), np.int64)
    tri_face = np.concatenate(tri_face) if tri_face else np.zeros(0, np.int64)
    if crack_info and len(tets):
        tris = _reattach_to_tets(tris, tets, coords)
        # the opened mesh must have no hidden gap: its free element faces are exactly the boundary triangles (outer
        # faces + both crack faces). A gap inside the part (seen 2026-12-09 with crack pieces facing opposite ways)
        # would make the solvers compute a different body.
        from collections import Counter
        fc = Counter()
        for a, b, c, d in tets[:, :4]:
            for tri in ((a, b, c), (a, b, d), (a, c, d), (b, c, d)):
                fc[tuple(sorted((int(tri[0]), int(tri[1]), int(tri[2]))))] += 1
        free = {k for k, v in fc.items() if v == 1}
        bt = {tuple(sorted(int(x) for x in t)) for t in tris}
        if free != bt:
            raise RuntimeError(f"Crack: the opened mesh has {len(free - bt)} element faces open inside the part and "
                               f"{len(bt - free)} surface triangles on no element - {_CRACK_GAP} "
                               "(are all crack segments one connected surface?).")

    # Orient boundary triangles outward (volume mesh only): find the tet that
    # owns each triangle and flip when its normal points toward that tet.
    if mode in ("mesh", "mesh2") and len(tets):
        owner = {}
        for k, (a, b, c, d) in enumerate(tets[:, :4]):
            for tri, opp in (((a, b, c), d), ((a, b, d), c), ((a, c, d), b), ((b, c, d), a)):
                owner.setdefault(tuple(sorted(tri)), opp)        # shared (bonded) faces keep their first owner
        flip = np.zeros(len(tris), bool)
        for i, (a, b, c) in enumerate(tris):
            opp = owner.get(tuple(sorted((a, b, c))))
            if opp is None:
                continue
            n = np.cross(coords[b] - coords[a], coords[c] - coords[a])
            if np.dot(n, coords[opp] - coords[a]) > 0:
                flip[i] = True
        tris[flip] = tris[flip][:, [0, 2, 1]]
    else:
        # tessellation: orient using the volume centroid as a cheap guess
        pass

    mprops = occ_mass_props(gmsh)                # exact volume, centre of mass, inertia, area of each solid
    gmsh.finalize()
    extra_out = {}
    if parent is not None:
        fb = sorted({(int(parent[f]), int(vparent[v])) for f, v in face_body if f in parent})
        own = {}
        for f, v in fb:
            own.setdefault(f, []).append(v)
        interfaces = [(f, vs[0], vs[1]) for f, vs in own.items() if len(vs) == 2]
        face_body, vols = fb, vols_out
        if tet_ply is not None:
            extra_out["tet_ply"] = tet_ply
    if crack_front is not None:
        extra_out["crack_front"] = crack_front
    if mprops:
        extra_out["mass_props"] = mass_props_array(mprops, vols, vparent if parent is not None else None)
    if notes:
        extra_out["notes"] = np.array(json.dumps(notes))
    np.savez_compressed(
        out_path,
        nodes=coords, node_ids=np.arange(1, len(coords) + 1),
        tets=tets, tet_body=tet_body, tris=tris, tri_face=tri_face,
        face_body=np.array(face_body, dtype=np.int64).reshape(-1, 2),
        bodies=np.array(vols, dtype=np.int64), body_names=np.array(names),
        interfaces=np.array(interfaces, dtype=np.int64).reshape(-1, 3),
        **extra_out,
    )


def occ_mass_props(gmsh):
    """{volume tag: (volume mm3, centre of mass (3,), inertia at the centre of mass for unit density (3, 3) mm^5,
    surface area mm2)} from the CAD kernel (exact); {} when the model is not an OpenCASCADE one (STL)."""
    import numpy as _np
    out = {}
    try:
        occ = gmsh.model.occ
        for _d, v in gmsh.model.getEntities(3):
            m = float(occ.getMass(3, v))
            c = _np.array(occ.getCenterOfMass(3, v), float)
            inertia = _np.array(occ.getMatrixOfInertia(3, v), float).reshape(3, 3)
            area = float(sum(occ.getMass(2, f) for _dd, f in gmsh.model.getBoundary([(3, v)], oriented=False)))
            out[int(v)] = (m, c, inertia, area)
    except Exception:  # noqa: BLE001 - discrete (STL) model: the GUI computes from the surface instead
        return {}
    return out


def combine_mass_props(parts):
    """(volume, centre, inertia at the centre, area) of several solids (unit density): parallel-axis theorem."""
    import numpy as _np
    M = sum(p[0] for p in parts)
    if M <= 0:
        return None
    c = sum(p[0] * p[1] for p in parts) / M
    inertia = _np.zeros((3, 3))
    for m, ci, Ii, _a in parts:
        d = ci - c
        inertia += Ii + m * (float(d @ d) * _np.eye(3) - _np.outer(d, d))
    return M, c, inertia, sum(p[3] for p in parts)


def mass_props_array(props, vols, vparent=None):
    """(B, 14) rows [volume, cx, cy, cz, I00 .. I22, area] in the order of the output bodies; NaN if unknown."""
    import numpy as _np
    rows = []
    for b in vols:
        parts = [props[v] for v in props if (vparent.get(v) if vparent else v) == b]
        cm = combine_mass_props(parts) if parts else None
        rows.append(_np.full(14, _np.nan) if cm is None else
                    _np.concatenate([[cm[0]], cm[1], cm[2].ravel(), [cm[3]]]))
    return _np.array(rows, float).reshape(-1, 14)


SPLIT_OFFSET = 1000000      # face tag of the second side of a split (contact / free) interface = tag + SPLIT_OFFSET

TET10_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))   # canonical (Abaqus/CalculiX C3D10) order

# 7-point Gauss rule on the triangle, exact to degree 5 (Dunavant 1985): barycentric points, weights summing to 1
_TA, _TB = (6.0 - 15.0 ** 0.5) / 21.0, (6.0 + 15.0 ** 0.5) / 21.0
_TRI7_L = np.array([[1 / 3, 1 / 3, 1 / 3], [_TA, _TA, 1 - 2 * _TA], [_TA, 1 - 2 * _TA, _TA], [1 - 2 * _TA, _TA, _TA],
                    [_TB, _TB, 1 - 2 * _TB], [_TB, 1 - 2 * _TB, _TB], [1 - 2 * _TB, _TB, _TB]])
_TRI7_W = np.array([9 / 40] + [(155 - 15 ** 0.5) / 1200] * 3 + [(155 + 15 ** 0.5) / 1200] * 3)


def tri6_integrals(P, tri, values=None, normal=False):
    """Integrals over boundary triangles on their own second-order (curved) shape - the face area and loads as Elmer,
    Kratos, CalculiX's *DLOAD and FEniCSx integrate them on a 10-node mesh. The flat corner triangle is short of a
    curved face: 1.1 % at 12 elements per circle, 4.6 % at 6 (review 2026-12-24). 7-point rule (degree 5; exact on
    flat triangles). tri (K, 6): corners a, b, c then the mid-side nodes ab, bc, ca; (K, 3): flat 3-node triangles.
    Returns per node of each triangle (K, n): int N_i dA (a row sums to the triangle's area); with `values` (a nodal
    field (N,), interpolated by the same functions) int N_i v dA; with normal=True (K, n, 3) int N_i n dA, or int N_i v n
    dA with `values` (n the unit normal of the node order a, b, c - outward for the mesher's triangles)."""
    P = np.asarray(P, float)
    tri = np.asarray(tri, np.int64)
    X = P[tri]                                                       # (K, n, 3)
    six = tri.shape[1] == 6
    out = np.zeros(tri.shape + ((3,) if normal else ()))
    for (l0, l1, l2), w in zip(_TRI7_L, _TRI7_W):
        if six:
            N = np.array([l0 * (2 * l0 - 1), l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), 4 * l0 * l1, 4 * l1 * l2, 4 * l2 * l0])
            dx = np.array([1 - 4 * l0, 4 * l1 - 1, 0.0, 4 * (l0 - l1), 4 * l2, -4 * l2])       # d / d l1 (l0 = 1 - l1 - l2)
            de = np.array([1 - 4 * l0, 0.0, 4 * l2 - 1, -4 * l1, 4 * l1, 4 * (l0 - l2)])       # d / d l2
        else:
            N, dx, de = np.array([l0, l1, l2]), np.array([-1.0, 1.0, 0.0]), np.array([-1.0, 0.0, 1.0])
        jn = np.cross(np.einsum("kia,i->ka", X, dx), np.einsum("kia,i->ka", X, de)) * (0.5 * w)    # area vector x weight
        if normal:
            v = 1.0 if values is None else (np.asarray(values, float)[tri] @ N)[:, None, None]
            out += N[None, :, None] * jn[:, None, :] * v
            continue
        ja = np.linalg.norm(jn, axis=1)
        out += ja[:, None] * N[None, :] * (1.0 if values is None else (np.asarray(values, float)[tri] @ N)[:, None])
    return out


FLAT_GAMMA = 1e-3     # a tet whose inscribed / circumscribed radius ratio (normalised) is below this is flat


def flat_tet_count(gmsh) -> int:
    """Tetrahedra of (almost) zero volume: Gmsh's 'gamma' quality below FLAT_GAMMA."""
    n = 0
    for _t, etags, _n in zip(*gmsh.model.mesh.getElements(3)):
        if len(etags):
            n += int((np.asarray(gmsh.model.mesh.getElementQualities(etags, "gamma")) < FLAT_GAMMA).sum())
    return n


def remove_flat_tets(gmsh, quad):
    """HXT can leave a flat 'sliver' whose four nodes all lie on the boundary, which the standard optimiser does not
    move (found 2026-12-10 on NAFEMS LE10: a 20 mm band face, one tet of volume 1.7e-9 mm3 - CalculiX 'nonpositive
    jacobian', Elmer 'degenerate element', Kratos element check; scikit-fem and FEniCSx ignore it). The volume is then
    meshed again with the Delaunay algorithm; meshes without one are left exactly as they were. Netgen's optimiser, used
    first until 2026-12-28, reads memory that is not its own when it meets such an element: the same LE10 mesh crashed in 7
    of 10 tries. It is only the last resort now. Raises if any remain."""
    n0 = flat_tet_count(gmsh)
    if not n0:
        return 0
    gmsh.model.mesh.clear()
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)
    gmsh.model.mesh.generate(3)
    n1 = flat_tet_count(gmsh)
    print(f"Meshed again with the Delaunay algorithm: {n0} flat element(s) from the first mesh, {n1} now", flush=True)
    if n1:
        if quad:
            gmsh.model.mesh.setOrder(1)
        gmsh.model.mesh.optimize("Netgen")
        if quad:
            gmsh.model.mesh.setOrder(2)
        n0, n1 = n1, flat_tet_count(gmsh)
        print(f"Netgen optimiser: {n0} flat (zero-volume) element(s) before, {n1} now", flush=True)
    if n1:
        raise RuntimeError(f"The mesh still has {n1} flat (zero-volume) element(s) after optimisation. Try another "
                           "element size, or a curvature-based mesh.")
    return n0


def straighten_invalid_tet10(tets, coords, ratio=0.02, passes=4):
    """Quadratic tets that a mid-side node pulled onto a curved CAD face turned inside out (or nearly flat) - CalculiX
    'nonpositive jacobian', Elmer 'degenerate 3D element', Kratos' element check (found 2026-12-10 on NAFEMS LE10):
    their mid-side nodes go back to the edge midpoints, which is always valid for a valid linear tet. The Jacobian
    determinant is checked at the 10 nodes and the 4 integration points of a C3D10; 'bad' = below `ratio` of the
    straight element's value or of the other sign. coords is changed in place; returns the number of elements fixed."""
    from ..modules.structural.stress import _dN10
    g1, g2 = 0.1381966011250105, 0.5854101966249685
    pts = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (.5, 0, 0), (.5, .5, 0), (0, .5, 0), (0, 0, .5), (.5, 0, .5),
           (0, .5, .5), (g1, g1, g1), (g2, g1, g1), (g1, g2, g1), (g1, g1, g2)]
    dN = [_dN10(*p) for p in pts]
    c = tets[:, :4]
    fixed = np.zeros(len(tets), bool)
    for _ in range(passes):
        X = coords[tets]
        lin = np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))
        sgn = np.sign(lin)
        bad = np.zeros(len(tets), bool)
        for d in dN:
            det = np.linalg.det(np.einsum("mia,ib->mab", X, d))
            bad |= det * sgn <= ratio * np.abs(lin)
        bad &= ~fixed
        if not bad.any():
            break
        for k, (a, b) in enumerate(TET10_EDGES):
            coords[tets[bad, 4 + k]] = 0.5 * (coords[c[bad, a]] + coords[c[bad, b]])
        fixed |= bad
    return int(fixed.sum())


def canonical_tet10(t, coords):
    """Reorder the 6 mid-edge nodes of each 10-node tet into TET10_EDGES order.

    Solvers disagree on mid-node numbering; instead of trusting a remembered convention,
    each mid node is matched to the corner pair whose midpoint it is closest to. Raises if a
    mid node cannot be matched uniquely (badly curved element)."""
    t = np.asarray(t)
    out = t.copy()
    P = coords
    c = t[:, :4]
    mids = t[:, 4:]
    mp = np.stack([(P[c[:, a]] + P[c[:, b]]) / 2 for a, b in TET10_EDGES], axis=1)     # (M, 6 edges, 3)
    d = np.linalg.norm(P[mids][:, :, None, :] - mp[:, None, :, :], axis=3)           # (M, 6 mids, 6 edges)
    pick = np.argmin(d, axis=1)                                                       # (M, 6): mid for each edge
    srt = np.sort(pick, axis=1)
    if not np.all(srt == np.arange(6)):
        bad = int(np.nonzero(~np.all(srt == np.arange(6), axis=1))[0][0])
        raise RuntimeError(f"cannot order mid-nodes of element {bad}")
    out[:, 4:] = np.take_along_axis(mids, pick, axis=1)
    return out


# ---------------------------------------------------------------- parent side
def unique_names(names):
    """Two parts of one name (an assembly with the same magnet twice) as 'magnet', 'magnet (2)': results are listed and
    compared by name (found 2026-12-21: the last part's values replaced the others')."""
    out, used = [], set()
    for n in names:
        k, i = n, 2
        while k in used:
            k, i = f"{n} ({i})", i + 1
        used.add(k)
        out.append(k)
    return out


class MeshData:
    def __init__(self, path: str):
        with np.load(path, allow_pickle=False) as _npz:      # read everything, then release the file
            z = {k: _npz[k] for k in _npz.files}
        self.nodes = z["nodes"]
        self.tets = z["tets"]
        self.tet_body = z["tet_body"]
        # interfaces of an imprinted assembly: rows (shared face, body A, body B)
        self.interfaces = z["interfaces"] if "interfaces" in z else np.zeros((0, 3), np.int64)
        self.tris = z["tris"]
        self.tri_face = z["tri_face"]
        self.face_body = z["face_body"]
        self.bodies = [int(b) for b in z["bodies"]]
        self.body_names = unique_names([str(s) for s in z["body_names"]])
        self.path = path
        # laminate: ply index (0 = first ply of the layup) of every tetrahedron; None = no layup
        self.tet_ply = z["tet_ply"] if "tet_ply" in z else None
        # full-model crack (geometry["crack_surface"]): node ids on the front (shared by both crack faces); the two
        # faces are the face tags CRACK_A_TAG / CRACK_B_TAG
        self.crack_front = z["crack_front"] if "crack_front" in z else None
        self.mass_props = z["mass_props"] if "mass_props" in z else None     # (B, 14), see mass_props_array
        self.notes = json.loads(str(z["notes"])) if "notes" in z else []     # what the import of the CAD file changed
        # hexahedral meshes (core.hexmesh): 27-node bricks + 9-node boundary quads; tets is then empty
        self.is_hex = "hexes" in z
        if self.is_hex:
            self.hexes, self.hex_body, self.hex_ref = z["hexes"], z["hex_body"], z["hex_ref"]
            self.quads, self.quad_face, self.quad_ref = z["quads"], z["quad_face"], z["quad_ref"]
            self.structured = bool(z["structured"])

    def face_quads(self, faces) -> np.ndarray:
        """(K, 9) boundary quadrilaterals of the faces (hex meshes)."""
        return self.quads[np.isin(self.quad_face, list(faces))]

    def face_all_nodes(self, faces) -> np.ndarray:
        """Every node on the faces: corners and, for second-order meshes, the mid-side / centre nodes."""
        if self.is_hex:
            return np.unique(self.face_quads(faces).ravel())
        return self.face_nodes(faces)

    @property
    def faces(self):
        return sorted(set(int(f) for f in self.face_body[:, 0]))

    def face_nodes(self, faces) -> np.ndarray:
        m = np.isin(self.tri_face, list(faces))
        return np.unique(self.tris[m].ravel())

    def face_tris(self, faces) -> np.ndarray:
        return self.tris[np.isin(self.tri_face, list(faces))]

    def face_area(self, faces) -> float:
        t = self.face_tris(faces)
        if len(t) == 0:
            return 0.0
        p = self.nodes
        return float(0.5 * np.linalg.norm(np.cross(p[t[:, 1]] - p[t[:, 0]], p[t[:, 2]] - p[t[:, 0]]), axis=1).sum())

    def face_area_curved(self, faces) -> float:
        """Area of the faces over their second-order (curved) triangles - what a solver integrating on the 6-node
        faces (Elmer, Kratos) spreads a uniform load over, so a total force / heat / current comes out exact (review
        2026-12-24: face_area, the flat corner triangles, made it 1.1 % high at 12 elements per circle). A 4-node or
        hexahedral mesh: face_area."""
        t = self.face_tris(faces)
        if len(t) == 0 or getattr(self, "is_hex", False) or not self.quadratic:
            return self.face_area(faces)
        # mid-side node of each triangle edge from the tetrahedra's edges: key = smaller node * N + larger node
        T, n = self.tets, len(self.nodes)
        ea = np.concatenate([T[:, a] for a, _b in TET10_EDGES]).astype(np.int64)
        eb = np.concatenate([T[:, b] for _a, b in TET10_EDGES]).astype(np.int64)
        em = np.concatenate([T[:, 4 + k] for k in range(6)])
        key = np.minimum(ea, eb) * n + np.maximum(ea, eb)
        o = np.argsort(key, kind="stable")
        key, em = key[o], em[o]
        t = t.astype(np.int64)
        mids = []
        for i, j in ((0, 1), (1, 2), (2, 0)):
            k = np.minimum(t[:, i], t[:, j]) * n + np.maximum(t[:, i], t[:, j])
            pos = np.minimum(np.searchsorted(key, k), len(key) - 1)
            if not np.array_equal(key[pos], k):
                raise ValueError("face_area_curved: a face edge is on no element")
            mids.append(em[pos])
        return float(tri6_integrals(self.nodes, np.column_stack([t] + mids)).sum())

    def face_centroid(self, f) -> np.ndarray:
        t = self.face_tris([f])
        return self.nodes[t].reshape(-1, 3).mean(axis=0)

    def find_face(self, point, body=None) -> int:
        """Face whose centroid is nearest to point (handy for scripts/tests)."""
        best, bd = -1, np.inf
        for f in self.faces:
            if body is not None and self.body_of_face(f) != body:
                continue
            d = np.linalg.norm(self.face_centroid(f) - np.asarray(point, float))
            if d < bd:
                best, bd = f, d
        return best

    def body_of_face(self, f) -> int:
        m = self.face_body[:, 0] == f
        return int(self.face_body[m, 1][0]) if m.any() else -1

    def body_nodes(self, body) -> np.ndarray:
        return np.unique(self.tets[self.tet_body == body].ravel())

    @property
    def quadratic(self):
        return self.tets.shape[1] == 10

    def summary(self):
        if getattr(self, "is_hex", False):
            return (f"{len(self.nodes):,} nodes, {len(self.hexes):,} hexahedra "
                    f"({'structured' if self.structured else 'subdivided'}), {len(self.bodies)} bodies")
        if len(self.tets) == 0:
            return f"{len(self.bodies)} bodies, {len(self.faces)} faces"
        return f"{len(self.nodes):,} nodes, {len(self.tets):,} elements, {len(self.bodies)} bodies"


MAX_TETS = 1_500_000        # more than this is refused before meshing (memory and hours on a workstation)


def estimate_tets(tess, size: float) -> float:
    """Rough number of tetrahedra a uniform mesh of element size `size` (mm) would have: volume / (size^3 / 8.5).
    The volume comes from the picking tessellation (divergence theorem); if its triangles are not consistently
    oriented the bounding box is used instead (an overestimate)."""
    P, T = np.asarray(tess.nodes, float), np.asarray(tess.tris)
    bb = float(np.prod(np.maximum(P.max(0) - P.min(0), 1e-12)))
    if len(T) == 0 or size <= 0:
        return 0.0
    a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    vol = abs(float(np.einsum("ij,ij->i", a - P.mean(0), np.cross(b - P.mean(0), c - P.mean(0))).sum()) / 6.0)
    if vol < 1e-3 * bb or vol > bb:
        vol = bb
    return 8.5 * vol / size ** 3


def size_for(tess, n_tets: float = MAX_TETS) -> float:
    """Smallest uniform element size (mm) that stays within n_tets tetrahedra."""
    return (estimate_tets(tess, 1.0) / n_tets) ** (1.0 / 3.0)


_CRACK_GAP = "the crack surface was not opened consistently"

GROWTH = 1.5                # an element is at most this many times as large as its neighbour nearer to a small feature


def limit_growth(gmsh, size, growth=GROWTH, background=None):
    """Element sizes that grow from the small round edges and faces into the part by at most `growth` from one element to
    the next (SOLIDWORKS: element size growth ratio). Gmsh makes the elements ALONG a small round edge small, but spaces
    the straight edges that leave it by their own ends: beside a 10 mm hole with 0.17 mm along its edge the first step
    into the plate was 0.44 mm, and the stress peak there came out 19 % low on every mesh (found 2026-12-28,
    tests/bench_laminate_hole.py). A first mesh of the edges and faces gives their sizes; distance fields carry them into the
    part. background: a size field already set (refinement balls); the smaller of the two counts. Returns whether anything
    had to be limited.
    Only what is round counts, and the first mesh is made without the refinement: straight thin edges (the plies of a laminate)
    and the refined place itself, with its own growth, had started it too - 2.3 times the elements in a flat laminate, 2.9
    times in a contact study, a crack study out of memory (2026-12-29)."""
    mesh, least = gmsh.model.mesh, gmsh.option.getNumber("Mesh.MeshSizeMin")
    if background is not None:
        even = mesh.field.add("MathEval")
        mesh.field.setString(even, "F", f"{size:.9g}")
        mesh.field.setAsBackgroundMesh(even)
    mesh.generate(2)
    if background is not None:
        mesh.field.setAsBackgroundMesh(background)
    tags, X, _ = mesh.getNodes()
    at = np.zeros(int(tags.max()) + 1, np.int64)
    at[tags.astype(np.int64)] = np.arange(len(tags))
    X = X.reshape(-1, 3)
    small = {}                                              # {dimension: [(tag, element size, edges along it)]}
    for dim in (1, 2):
        for _d, tag in gmsh.model.getEntities(dim):
            if gmsh.model.getType(dim, tag) in ("Line", "Plane"):
                continue
            L = []
            for et, _t, en in zip(*mesh.getElements(dim, tag)):
                per = gmsh.model.mesh.getElementProperties(et)[3]
                c = X[at[np.asarray(en, np.int64)].reshape(-1, per)[:, :dim + 1]]
                L += [np.linalg.norm(c[:, a] - c[:, b], axis=1) for a, b in ((0, 1), (1, 2), (2, 0))[:1 if dim == 1 else 3]]
            if not L:
                continue
            L = np.concatenate(L)
            h = max(float(L.mean()), least)
            if h * growth >= size:
                continue
            if dim == 2:
                edges = [abs(int(q)) for _k, q in gmsh.model.getBoundary([(2, tag)], oriented=False)]
                if edges and set(edges) <= {t for t, _h, _n in small.get(1, [])}:
                    continue                                # (its edges carry the size already)
            small.setdefault(dim, []).append((tag, h, max(len(L), 2)))
    mesh.clear()
    if not small:
        return False
    fields = [] if background is None else [background]
    for dim, found in small.items():
        level = np.floor(np.log(np.array([h for _t, h, _n in found]) / least) / np.log(1.25)).astype(int)
        for lv in np.unique(level):                         # features of about one size share a field
            some = [q for q, k in zip(found, level) if k == lv]
            h = min(q[1] for q in some)
            d = mesh.field.add("Distance")
            mesh.field.setNumbers(d, "CurvesList" if dim == 1 else "SurfacesList", [q[0] for q in some])
            n = max(q[2] for q in some)
            mesh.field.setNumber(d, "Sampling", int(np.clip(2 * n if dim == 1 else np.sqrt(n), 20, 1000)))
            t = mesh.field.add("Threshold")
            for k, v in (("InField", d), ("SizeMin", h), ("SizeMax", size), ("DistMin", 0.0),
                         ("DistMax", (size - h) / (growth - 1.0)), ("StopAtDistMax", 1)):
                mesh.field.setNumber(t, k, v)
            fields.append(t)
    fm = mesh.field.add("Min")
    mesh.field.setNumbers(fm, "FieldsList", fields)
    mesh.field.setAsBackgroundMesh(fm)
    return True


def run_mesher(geometry: dict, mode: str, size: float, min_ratio: float, out_dir: str,
               log=None, size_field: str | None = None, curvature: int = 12) -> MeshData:
    """size_field: path of an .npz with nodes (N, 3), tets (M, >= 4) and h (N,) = wanted element size at those
    nodes (adaptive refinement); `size` is then the upper limit. curvature: elements per full circle on curved
    faces (SOLIDWORKS 'min number of elements in a circle'); 0 = sizes not taken from curvature (Standard mesh)."""
    os.makedirs(out_dir, exist_ok=True)
    job = os.path.join(out_dir, f"{mode}_job.json")
    out = os.path.join(out_dir, f"{mode}.npz")
    spec = {"geometry": geometry, "mode": mode, "size": size, "min_ratio": min_ratio,
            "size_field": size_field, "curvature": int(curvature)}
    # mesh cache (close-out C2): the same geometry (file contents), settings and mesher code give the same mesh -
    # reuse it instead of meshing again (a run after a change of loads, a second solver set, a re-run)
    keyp = os.path.join(out_dir, f"{mode}.key")
    key = mesh_key(spec)
    if (key and os.path.exists(out) and os.path.exists(keyp) and os.environ.get("SOLVERSTUDIO_NO_MESH_CACHE") != "1"):
        try:
            if open(keyp, encoding="utf-8").read().strip() == key:
                m = MeshData(out)
                if log:
                    log("Mesh reused (same geometry and settings as the last mesh)")
                return m
        except Exception:  # noqa: BLE001 - an unreadable cached mesh: mesh again
            pass
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    from . import runctl                    # inside a run: Stop ends the mesher too
    # Whether Gmsh opens a crack cleanly depends on where the nodes happen to lie: the same growing crack was meshed in
    # one run and refused by the check of the opened mesh (_CRACK_GAP) in the next, its path a hair different (2026-12-28).
    # Such a mesh is made again with elements a little smaller; the check stays as strict.
    for finer in (1.0, 0.96, 0.92):
        with open(job, "w", encoding="utf-8") as fh:
            json.dump(dict(spec, size=spec["size"] * finer), fh)
        for f_ in (out, keyp):
            if os.path.exists(f_):
                os.remove(f_)
        with runctl.stage("meshing"):
            p = runctl.run([sys.executable, "-m", "solverstudio.core.mesher", job, out],
                           capture_output=True, text=True, creationflags=flags,
                           cwd=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
        if p.returncode == 0 or _CRACK_GAP not in (p.stderr or "") + (p.stdout or ""):
            break
        if log:
            log("The crack did not open cleanly in this mesh - meshing again with slightly smaller elements")
    if log:
        notes = [l for l in p.stdout.splitlines() if "sliver" in l]
        log("\n".join(notes + [p.stdout[-4000:]]))
    if p.returncode != 0 or not os.path.exists(out):
        from impactstudio.mesher import child_error
        raise RuntimeError(("" if mode == "tess" else "Meshing failed: ") + child_error(p.stderr or p.stdout))
    if key:
        with open(keyp, "w", encoding="utf-8") as fh:
            fh.write(key)
    return MeshData(out)


def _file_digest(path, h):
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)


def mesh_key(spec):
    """A content hash of everything that shapes a mesh: the job (geometry, mode, sizes), the bytes of every file it
    names (CAD files, a size field) and the meshers' own code. '' when a named file cannot be read (no reuse)."""
    import hashlib
    h = hashlib.sha256()
    h.update(json.dumps(spec, sort_keys=True, default=str).encode("utf-8"))
    paths = []

    def walk(o):
        if isinstance(o, dict):
            for k, v in o.items():
                if k in ("path", "size_field") and isinstance(v, str) and v:
                    paths.append(v)
                else:
                    walk(v)
        elif isinstance(o, (list, tuple)):
            for v in o:
                walk(v)
    walk(spec)
    try:
        for p_ in sorted(set(paths)):
            _file_digest(p_, h)
        here = os.path.dirname(os.path.abspath(__file__))
        for code in (os.path.join(here, "mesher.py"), os.path.join(here, "cadfile.py"),
                     os.path.join(os.path.dirname(here), "..", "impactstudio",
                                                                  "mesher.py"),
                     os.path.join(os.path.dirname(here), "modules", "structural", "stress.py")):
            if os.path.exists(code):
                _file_digest(code, h)
        try:                                   # a gmsh update can change the mesh too
            from importlib.metadata import version
            h.update(("gmsh " + version("gmsh")).encode())
        except Exception:  # noqa: BLE001
            h.update(b"gmsh ?")
    except OSError:
        return ""
    return h.hexdigest()


if __name__ == "__main__":
    _child(sys.argv[1], sys.argv[2])
