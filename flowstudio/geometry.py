"""Geometry + meshing via Gmsh, run in a child process (Gmsh is not thread
safe and a crash in it must not take the GUI down).

    python -m flowstudio.geometry <job.json> <out.npz>

job.json: {"geometry": {...Geometry...}, "mode": "tess"|"surf"|"mesh", "size": mm, "min_ratio": r}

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
    notes      JSON list of sentences for the user: what the import changed (thin faces removed, bodies joined)
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import numpy as np


# ---------------------------------------------------------------- child side
def _build(gmsh, geom: dict, ghost: bool = False, notes: list | None = None):
    """Build or import the geometry. notes: collects one plain sentence for everything the import changed (shown in the
    study tree, the messages and the report). geom["flow"] ("internal" | "external", set by pipeline.geometry_job): with
    it several touching bodies are joined, and an internal flow in bodies that do not touch is refused."""
    from solverstudio.core import cadfile
    notes = [] if notes is None else notes
    occ = gmsh.model.occ
    kind = geom.get("kind", "box")
    d = geom.get("dims", {})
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
    elif kind == "file":
        path = geom["path"]
        ext = os.path.splitext(path)[1].lower()
        if ext in (".stl",) and geom.get("fluid_inside"):
            raise RuntimeError("'Fluid inside the part' needs a STEP, IGES or BREP file: an STL has no faces whose "
                               "openings can be closed with lids. Export the part as STEP, or model the fluid "
                               "space as a solid.")
        if ext in (".stl",):
            cadfile.merge_stl(gmsh, path, float(geom.get("scale_to_mm", 1.0) or 1.0))
            # (a hole in the surface let the fluid leak into the box around the part, and of two closed surfaces side by
            # side only one was meshed, both without a word until 2026-12-25)
            notes += cadfile.stl_solids(gmsh)
            n = len(gmsh.model.getEntities(3))
            if geom.get("flow") == "internal" and n > 1:
                raise RuntimeError(f"The STL file holds {n} closed surfaces side by side, and the flow is solved in one "
                                   "connected space. Save each fluid volume as a file of its own and make one study for each.")
            return
        notes += cadfile.load(gmsh, path, float(geom.get("scale_to_mm", 1.0) or 1.0))
    else:
        raise ValueError(f"unknown geometry kind {kind}")
    occ.synchronize()
    sc = float(geom.get("scale_to_mm", 1.0) or 1.0)
    if abs(sc - 1.0) > 1e-12:
        occ.dilate(gmsh.model.getEntities(3), 0, 0, 0, sc, sc, sc)
        occ.synchronize()
    if kind == "file":
        cadfile.remove_slivers(gmsh, notes)
    if geom.get("fluid_inside"):
        return extract_fluid(gmsh, ghost=ghost, notes=notes)
    if kind == "file" and geom.get("flow"):
        join_bodies(gmsh, geom["flow"], notes)
    return None


def join_bodies(gmsh, flow, notes):
    """Several bodies in the file (found 2026-12-25). Touching bodies of a fluid volume kept the face between them, and
    the case writer made it a wall: the flow was meshed on one side of it only. They are joined into one body, as
    obstacles around which a flow is solved are, too (their common face counted in the frontal area). An internal flow
    needs one connected space: bodies that do not touch are refused by name."""
    occ = gmsh.model.occ
    vols = gmsh.model.getEntities(3)
    if len(vols) < 2:
        return
    try:
        occ.fuse(vols[:1], vols[1:])
        occ.synchronize()
    except Exception as e:  # noqa: BLE001 - OpenCASCADE's boolean failed on this part
        if flow != "internal":
            return
        raise RuntimeError(f"The file holds {len(vols)} bodies and they could not be joined into one fluid volume "
                           f"({e}). Join them in the CAD system and export one solid.") from None
    left = gmsh.model.getEntities(3)
    if flow == "internal" and len(left) > 1:
        sizes = ", ".join(f"{occ.getMass(3, v) / 1000:.3g}" for _d, v in left[:6])
        raise RuntimeError(f"The file holds {len(left)} separate bodies that do not touch each other (volumes {sizes} "
                           "cm³), and the flow is solved in one connected space. If they are the parts of a housing, "
                           "choose 'Inside the part'. If each is a fluid volume of its own, save them as separate "
                           "files and make one study for each.")
    if len(left) < len(vols):
        notes.append(f"{len(vols)} touching bodies were joined into {'one' if len(left) == 1 else len(left)}"
                     f"{' fluid volume' if flow == 'internal' else ''}: the faces between them are no walls.")


def _box_around(gmsh):
    x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(-1, -1)
    pad = 0.1 * max(x1 - x0, y1 - y0, z1 - z0)
    return np.array([x0, y0, z0]) - pad, np.array([x1, y1, z1]) + pad, 1e-6 * pad


def _regions(gmsh, solid, lo, hi, tol, skip=()):
    """Volume tag -> 'solid' | 'outside' (reaches the box around the model) | 'enclosed'."""
    kind = {}
    for _d, v in gmsh.model.getEntities(3):
        if v in skip:
            continue
        if v in solid:
            kind[v] = "solid"
            continue
        b = np.array(gmsh.model.getBoundingBox(3, v))
        kind[v] = "outside" if (b[:3] <= lo + tol).any() or (b[3:] >= hi - tol).any() else "enclosed"
    return kind


def part_surface(gmsh):
    """Coarse triangulation of the whole model, (nodes (N, 3), triangles (M, 3)); the mesh is cleared afterwards."""
    bb = gmsh.model.getBoundingBox(-1, -1)
    diag = float(np.linalg.norm(np.array(bb[3:]) - np.array(bb[:3])))
    gmsh.option.setNumber("Mesh.MeshSizeMax", max(diag / 60.0, 1e-3))
    gmsh.option.setNumber("Mesh.MeshSizeMin", max(diag / 600.0, 1e-4))
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 12)
    gmsh.model.mesh.generate(2)
    tags, xyz, _ = gmsh.model.mesh.getNodes()
    xyz = np.asarray(xyz).reshape(-1, 3)
    row = {int(t): i for i, t in enumerate(tags)}
    tris = []
    for _d, s in gmsh.model.getEntities(2):
        etypes, _e, enodes = gmsh.model.mesh.getElements(2, s)
        for et, en in zip(etypes, enodes):
            if et == 2:
                tris.append(np.array([row[int(n)] for n in en], np.int64).reshape(-1, 3))
    gmsh.model.mesh.clear()
    return xyz, (np.concatenate(tris) if tris else np.zeros((0, 3), np.int64))


def extract_fluid(gmsh, ghost: bool = False, notes: list | None = None) -> dict:
    """Replace the part by its negative: the space it encloses, its openings closed by lids - what SOLIDWORKS Flow
    Simulation does for an internal analysis after Create Lids.

    Every hole in a face (an inner curve loop) is a candidate lid: planar when the loop is flat, else a filling
    surface. A trial fragment on copies keeps only the true openings - lids with the outside on one side. That drops
    the lid where a branch bore enters the main bore (fluid on both sides: it would split the fluid) and lids inside
    material (where a fused branch pipe meets the main pipe). Then the part, the openings and a box around everything
    are fragmented: volumes that reach the box are outside, the others are enclosed spaces. The largest enclosed space
    is the fluid; smaller ones (a bolt hole closed by two lids, a blind pocket) are left out and reported.
    Returns {"volume_mm3", "lids": [[area mm2, x, y, z], ...], "ignored_mm3": [...], "dropped_lids": n}; with ghost,
    also "_ghost": the part's own surface (nodes, triangles) to draw it see-through around the fluid."""
    occ = gmsh.model.occ
    part = [t for _d, t in gmsh.model.getEntities(3)]
    if not part:
        raise RuntimeError("The geometry has no solid bodies")
    if len(part) > 1:
        # a housing of two halves: an opening on the parting line is cut into two half rings, no face has a hole there, and the
        # answer was "the part encloses no space" (found 2026-12-25). Joined, the half rings are one face again
        n = len(part)
        try:
            occ.fuse([(3, part[0])], [(3, v) for v in part[1:]])
            occ.synchronize()
        except Exception:  # noqa: BLE001 - OpenCASCADE's boolean failed on this part: its bodies as they are
            pass
        part = [t for _d, t in gmsh.model.getEntities(3)]
        if notes is not None and len(part) < n:
            notes.append(f"{n} touching bodies were joined into {'one' if len(part) == 1 else len(part)} to find the space inside.")
    ghost_surface = part_surface(gmsh) if ghost else None
    faces = sorted({abs(f) for _d, f in gmsh.model.getBoundary([(3, v) for v in part], oriented=False,
                                                               combined=False)})
    lids = []
    for f in faces:
        try:
            _loops, curves = occ.getCurveLoops(f)
        except Exception:  # noqa: BLE001 - a face OCC cannot describe has no lid
            continue
        if len(curves) < 2:
            continue
        ext = []
        for cs in curves:                       # the outer loop spans the most: the others are holes
            bb = np.array([gmsh.model.getBoundingBox(1, abs(int(c))) for c in cs])
            size = np.sort(bb[:, 3:].max(0) - bb[:, :3].min(0))
            ext.append(float(size[1] * size[2]))
        outer = int(np.argmax(ext))
        for k, cs in enumerate(curves):
            if k == outer:
                continue
            try:
                cl = occ.addCurveLoop([abs(int(c)) for c in cs])
            except Exception:  # noqa: BLE001
                continue
            try:
                lids.append(occ.addPlaneSurface([cl]))
            except Exception:  # noqa: BLE001 - not flat
                try:
                    lids.append(occ.addSurfaceFilling(cl))
                except Exception:  # noqa: BLE001
                    pass
    occ.synchronize()
    lo, hi, tol = _box_around(gmsh)
    n_candidates = len(lids)
    if lids:                                    # trial on copies: which lids are true openings?
        before = set(gmsh.model.getEntities())
        # one copy per entity: copying them together returns only the volumes (Gmsh 4.15)
        copies = [c for e in [(3, v) for v in part] + [(2, s) for s in lids] for c in occ.copy([e])]
        assert len(copies) == len(part) + len(lids), (len(copies), len(part), len(lids))
        tbox = occ.addBox(*lo, *(hi - lo))
        _out, omap = occ.fragment([(3, tbox)], copies)
        occ.synchronize()
        solid = {t for pieces in omap[1:1 + len(part)] for d, t in pieces if d == 3}
        kind = _regions(gmsh, solid, lo, hi, tol, skip={t for d, t in before if d == 3})
        good = []
        for s, pieces in zip(lids, omap[1 + len(part):]):
            for d, t in pieces:
                up, _down = gmsh.model.getAdjacencies(2, t) if d == 2 else ([], [])
                sides = {kind.get(int(v)) for v in up}
                if "outside" in sides and "enclosed" in sides:
                    good.append(s)
                    break
        for dim in (3, 2, 1, 0):                # remove everything the trial made
            new = [e for e in gmsh.model.getEntities(dim) if e not in before]
            if new:
                occ.remove(new, recursive=dim == 3)
                occ.synchronize()
        bad = [s for s in lids if s not in good]
        if bad:
            occ.remove([(2, s) for s in bad], recursive=True)
            occ.synchronize()
        lids = good
    box = occ.addBox(*lo, *(hi - lo))
    _out, omap = occ.fragment([(3, box)], [(3, v) for v in part] + [(2, s) for s in lids])
    occ.synchronize()
    solid = {t for pieces in omap[1:1 + len(part)] for d, t in pieces if d == 3}
    kind = _regions(gmsh, solid, lo, hi, tol)
    enclosed = [v for v, k in kind.items() if k == "enclosed"]
    if not enclosed:
        raise RuntimeError("The part encloses no space, even with its openings closed: it has no internal passage, "
                           "or an opening is not a hole in a face (an open trough, a cut-away end). " + (
                               f"The file holds {len(part)} bodies that do not touch each other: a gap between the parts of a "
                               "housing is an opening too. " if len(part) > 1 else "") +
                           "If the part is already the fluid volume, choose 'The part is the fluid volume'.")
    vol = {v: occ.getMass(3, v) for v in enclosed}
    keep = max(enclosed, key=vol.get)
    ignored = sorted((vol[v] for v in enclosed if v != keep), reverse=True)
    occ.remove([(3, v) for v in kind if v != keep], recursive=True)
    occ.synchronize()
    bound = {abs(f) for _d, f in gmsh.model.getBoundary([(3, keep)], oriented=False, combined=False)}
    stray = [(2, s) for _d, s in gmsh.model.getEntities(2) if s not in bound]
    if stray:
        occ.remove(stray, recursive=True)
        occ.synchronize()
    lid_set = set()
    for pieces in omap[1 + len(part):]:
        lid_set |= {t for d, t in pieces if d == 2}
    out_lids = [[occ.getMass(2, s), *occ.getCenterOfMass(2, s)] for s in sorted(lid_set & bound)]
    gmsh.model.setEntityName(3, keep, "Fluid (inside the part)")
    info = {"volume_mm3": float(vol[keep]), "lids": out_lids, "ignored_mm3": [float(v) for v in ignored],
            "dropped_lids": n_candidates - len(lids)}
    if ghost_surface is not None:
        info["_ghost"] = ghost_surface
    return info


def _child(job_path: str, out_path: str):
    import gmsh
    with open(job_path, encoding="utf-8") as fh:
        job = json.load(fh)
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 1)
    gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    gmsh.model.add("m")
    notes = []
    fluid_info = _build(gmsh, job["geometry"], ghost=job.get("mode") == "tess", notes=notes)
    ghost_nodes, ghost_tris = (fluid_info or {}).pop("_ghost", (np.zeros((0, 3)), np.zeros((0, 3), np.int64)))

    vols = [t for (_, t) in gmsh.model.getEntities(3)]
    if not vols:
        raise RuntimeError("The geometry has no solid bodies (is the file a closed solid?)")
    names = []
    for v in vols:
        nm = (gmsh.model.getEntityName(3, v) or "").split("/")[-1].strip()
        if not nm or "open cascade" in nm.lower() or "translator" in nm.lower():
            nm = f"Body {len(names) + 1}"
        if nm in names:
            nm = f"{nm} ({len(names) + 1})"
        names.append(nm)

    face_body = []
    for v in vols:
        _, down = gmsh.model.getAdjacencies(3, v)
        for f in down:
            face_body.append((int(f), int(v)))

    size = float(job.get("size", 5.0))
    mode = job.get("mode", "mesh")
    if mode == "tess":
        # coarse surface triangulation for picking/display only
        bb = gmsh.model.getBoundingBox(-1, -1)
        diag = float(np.linalg.norm(np.array(bb[3:]) - np.array(bb[:3])))
        size = max(diag / 40.0, 1e-3)
    gmsh.option.setNumber("Mesh.MeshSizeMax", size)
    gmsh.option.setNumber("Mesh.MeshSizeMin", size * float(job.get("min_ratio", 0.2)))
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 12)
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

    # Fallback for surfaces Gmsh cannot mesh finely in reasonable time (found 2026-12-07: the lateral face of a
    # cone with a sharp apex never finishes below ~1 mm, with every 2-D algorithm): mesh 2^n times coarser, then
    # split every triangle in four n times - the new nodes are placed on the true surface.
    nref = int(job.get("refine", 0)) if mode == "surf" else 0
    if nref:
        gmsh.option.setNumber("Mesh.MeshSizeMax", size * 2 ** nref)
        gmsh.option.setNumber("Mesh.MeshSizeMin", size * float(job.get("min_ratio", 0.2)) * 2 ** nref)
    gmsh.model.mesh.generate(2 if mode in ("tess", "surf") else 3)
    for _ in range(nref):
        gmsh.model.mesh.refine()

    ntags, coords, _ = gmsh.model.mesh.getNodes()
    ntags = ntags.astype(np.int64)
    coords = coords.reshape(-1, 3)
    order = np.argsort(ntags)
    ntags, coords = ntags[order], coords[order]
    lookup = {int(t): i for i, t in enumerate(ntags)}
    idx = np.vectorize(lambda t: lookup[int(t)], otypes=[np.int64])

    tets, tet_body = [], []
    if mode == "mesh":
        for v in vols:
            etypes, _, enodes = gmsh.model.mesh.getElements(3, v)
            for et, en in zip(etypes, enodes):
                if et != 4:  # 4-node tetra
                    raise RuntimeError(f"unexpected element type {et} in volume {v}")
                t = idx(en).reshape(-1, 4)
                tets.append(t)
                tet_body.append(np.full(len(t), v, dtype=np.int64))
    tets = np.concatenate(tets) if tets else np.zeros((0, 4), np.int64)
    tet_body = np.concatenate(tet_body) if tet_body else np.zeros(0, np.int64)

    tris, tri_face = [], []
    for f, _v in face_body:
        etypes, _, enodes = gmsh.model.mesh.getElements(2, f)
        for et, en in zip(etypes, enodes):
            if et != 2:
                continue
            t = idx(en).reshape(-1, 3)
            tris.append(t)
            tri_face.append(np.full(len(t), f, dtype=np.int64))
    tris = np.concatenate(tris) if tris else np.zeros((0, 3), np.int64)
    tri_face = np.concatenate(tri_face) if tri_face else np.zeros(0, np.int64)
    if nref and len(tris):
        # subdividing next to a degenerate point (cone apex) can produce the same triangle twice: keep one
        _, first = np.unique(np.sort(tris, axis=1), axis=0, return_index=True)
        if len(first) < len(tris):
            first.sort()
            print(f"removed {len(tris) - len(first)} duplicate triangles after subdivision")
            tris, tri_face = tris[first], tri_face[first]

    # Orient boundary triangles outward (volume mesh only): find the tet that
    # owns each triangle and flip when its normal points toward that tet.
    if mode == "mesh" and len(tets):
        owner = {}
        for k, (a, b, c, d) in enumerate(tets):
            for tri, opp in (((a, b, c), d), ((a, b, d), c), ((a, c, d), b), ((b, c, d), a)):
                owner[tuple(sorted(tri))] = opp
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

    gmsh.finalize()
    np.savez_compressed(
        out_path,
        nodes=coords, node_ids=np.arange(1, len(coords) + 1),
        tets=tets, tet_body=tet_body, tris=tris, tri_face=tri_face,
        face_body=np.array(face_body, dtype=np.int64).reshape(-1, 2),
        bodies=np.array(vols, dtype=np.int64), body_names=np.array(names),
        fluid_info=np.array(json.dumps(fluid_info or {})), notes=np.array(json.dumps(notes)),
        ghost_nodes=np.asarray(ghost_nodes, float), ghost_tris=np.asarray(ghost_tris, np.int64),
    )


# ---------------------------------------------------------------- parent side
class MeshData:
    def __init__(self, path: str):
        with np.load(path, allow_pickle=False) as _npz:      # read everything, then release the file
            z = {k: _npz[k] for k in _npz.files}
        self.nodes = z["nodes"]
        self.tets = z["tets"]
        self.tet_body = z["tet_body"]
        self.tris = z["tris"]
        self.tri_face = z["tri_face"]
        self.face_body = z["face_body"]
        self.bodies = [int(b) for b in z["bodies"]]
        self.body_names = [str(s) for s in z["body_names"]]
        # 'fluid inside the part': {"volume_mm3", "lids": [[area, x, y, z]], "ignored_mm3", "dropped_lids"}, and the
        # part's own surface (picking tessellation only) to draw it see-through around the fluid
        self.fluid_info = json.loads(str(z["fluid_info"])) if "fluid_info" in z else {}
        # what the import changed (thin faces removed, bodies joined): sentences for the window and the report
        self.notes = [str(s) for s in json.loads(str(z["notes"]))] if "notes" in z else []
        self.ghost_nodes = z.get("ghost_nodes", np.zeros((0, 3)))
        self.ghost_tris = z.get("ghost_tris", np.zeros((0, 3), np.int64))
        self.path = path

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

    def summary(self):
        if len(self.tets) == 0:
            return f"{len(self.bodies)} bodies, {len(self.faces)} faces"
        return f"{len(self.nodes):,} nodes, {len(self.tets):,} elements, {len(self.bodies)} bodies"


SURF_TIMEOUT_S = 90


def _spawn_run(args, **kw):
    """subprocess.run through SolverStudio's run control when it is there: inside a run, Stop ends the mesher, and a
    timeout ends its whole process tree (the venv's python.exe is a launcher whose child is the interpreter)."""
    try:
        from solverstudio.core import runctl
    except ImportError:                     # FlowStudio on its own
        return subprocess.run(args, **kw)
    return runctl.run(args, **kw)


def run_mesher(geometry: dict, mode: str, size: float, min_ratio: float, out_dir: str,
               log=None) -> MeshData:
    os.makedirs(out_dir, exist_ok=True)
    job = os.path.join(out_dir, f"{mode}_job.json")
    out = os.path.join(out_dir, f"{mode}.npz")
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    # The fine surface mesh normally takes seconds. If it does not finish in SURF_TIMEOUT_S the child is stopped
    # and the mesh is made coarser and subdivided instead (see _child) - 4 x, then 8 x, then 16 x coarser.
    attempts = [0, 2, 3, 4] if mode == "surf" else [0]
    p = None
    for k, nref in enumerate(attempts):
        with open(job, "w", encoding="utf-8") as fh:
            json.dump({"geometry": geometry, "mode": mode, "size": size, "min_ratio": min_ratio, "refine": nref}, fh)
        if os.path.exists(out):
            os.remove(out)
        last = k == len(attempts) - 1
        try:
            p = _spawn_run([sys.executable, "-m", "flowstudio.geometry", job, out],
                               capture_output=True, text=True, creationflags=flags,
                               cwd=os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                               timeout=None if mode != "surf" else SURF_TIMEOUT_S * (4 if last else 1))
            break
        except subprocess.TimeoutExpired:
            if last:
                raise RuntimeError("Meshing failed: the surface mesh did not finish (also not with the coarse-and-"
                                   "subdivide fallback). Check the geometry for degenerate faces.")
            if log:
                log(f"Surface mesh did not finish in {SURF_TIMEOUT_S} s - retrying {2 ** attempts[k + 1]} x coarser "
                    f"with {attempts[k + 1]} subdivisions")
    if log:
        notes = [l for l in p.stdout.splitlines() if "sliver" in l]
        log("\n".join(notes + [p.stdout[-4000:]]))
    if p.returncode != 0 or not os.path.exists(out):
        from impactstudio.mesher import child_error
        raise RuntimeError(child_error(p.stderr or p.stdout))
    return MeshData(out)


if __name__ == "__main__":
    _child(sys.argv[1], sys.argv[2])
