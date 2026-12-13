"""Geometry + meshing via Gmsh, run in a child process (Gmsh is not thread
safe and a crash in it must not take the GUI down).

    python -m impactstudio.mesher <job.json> <out.npz>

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
import re
import subprocess
import sys

import numpy as np


# ---------------------------------------------------------------- child side
def _build(gmsh, geom: dict):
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
        if ext in (".stl",):
            gmsh.merge(path)
            sc_ = float(geom.get("scale_to_mm", 1.0) or 1.0)
            if abs(sc_ - 1.0) > 1e-12:          # an STL in m / inch: scaled too (found 2026-12-13: it was not)
                gmsh.model.mesh.affineTransform([sc_, 0, 0, 0, 0, sc_, 0, 0, 0, 0, sc_, 0])
            gmsh.model.mesh.classifySurfaces(40 * 3.14159 / 180, True, True, 180 * 3.14159 / 180)
            gmsh.model.mesh.createGeometry()
            s = gmsh.model.getEntities(2)
            sl = gmsh.model.geo.addSurfaceLoop([e[1] for e in s])
            gmsh.model.geo.addVolume([sl])
            gmsh.model.geo.synchronize()
            return
        occ.importShapes(path)
    else:
        raise ValueError(f"unknown geometry kind {kind}")
    occ.synchronize()
    sc = float(geom.get("scale_to_mm", 1.0) or 1.0)
    if abs(sc - 1.0) > 1e-12:
        occ.dilate(gmsh.model.getEntities(3), 0, 0, 0, sc, sc, sc)
        occ.synchronize()
    if kind == "file":
        remove_sliver_faces(gmsh)


SLIVER_WIDTH_MM = 0.01   # CAD faces narrower than this are export artefacts, never real features


def remove_sliver_faces(gmsh, width=SLIVER_WIDTH_MM):
    """Delete hair-thin CAD faces (e.g. 0.0009 mm strips left by a STEP export).

    The mesher must put nodes on every CAD edge, so one 1-micron face makes a
    handful of 1-micron elements, and the explicit time step (set by the smallest
    element) drops ~1000x: a 2 ms event then takes days. OpenCascade defeaturing
    removes the faces and closes the gap. The threshold is absolute (not tied to the
    mesh size) so the picking tessellation and the analysis mesh keep the same faces.
    """
    occ = gmsh.model.occ
    thin = []
    for _, f in gmsh.model.getEntities(2):
        _, cs = gmsh.model.getAdjacencies(2, f)
        per = sum(occ.getMass(1, c) for c in cs)
        if per > 0 and 2.0 * occ.getMass(2, f) / per < width:   # strip width ~ 2A / perimeter
            thin.append(int(f))
    if not thin:
        return 0
    vols = [t for _, t in gmsh.model.getEntities(3)]
    v0 = sum(occ.getMass(3, v) for v in vols)
    names = [gmsh.model.getEntityName(3, v) for v in vols]
    try:
        occ.defeature(vols, thin)
        occ.synchronize()
        after = [t for _, t in gmsh.model.getEntities(3)]
        if len(after) == len(vols):            # keep the part names from the STEP file
            for v, nm in zip(after, names):
                if nm:
                    gmsh.model.setEntityName(3, v, nm)
    except Exception as e:  # keep the original geometry; the run-time check will warn
        print(f"Warning: could not remove {len(thin)} sliver face(s): {e}", flush=True)
        return 0
    v1 = sum(occ.getMass(3, v) for _, v in gmsh.model.getEntities(3))
    print(f"Removed {len(thin)} sliver face(s) narrower than {width} mm "
          f"(volume change {v1 - v0:+.3g} mm^3)", flush=True)
    return len(thin)


def _child(job_path: str, out_path: str):
    import gmsh
    with open(job_path, encoding="utf-8") as fh:
        job = json.load(fh)
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 1)
    gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    gmsh.model.add("m")
    _build(gmsh, job["geometry"])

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
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", 12 if mode == "tess" else int(job.get("curvature", 12)))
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

    gmsh.model.mesh.generate(2 if mode == "tess" else 3)
    if mode != "tess":
        # a flat (zero-volume) sliver would set a near-zero explicit time step: removed as in the structural mesher
        from solverstudio.core.mesher import remove_flat_tets
        remove_flat_tets(gmsh, False)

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

    from solverstudio.core.mesher import occ_mass_props, mass_props_array
    mprops = occ_mass_props(gmsh)                # exact volume, centre of mass, inertia, area of each solid
    gmsh.finalize()
    extra = {"mass_props": mass_props_array(mprops, vols)} if mprops else {}
    np.savez_compressed(
        out_path,
        nodes=coords, node_ids=np.arange(1, len(coords) + 1),
        tets=tets, tet_body=tet_body, tris=tris, tri_face=tri_face,
        face_body=np.array(face_body, dtype=np.int64).reshape(-1, 2),
        bodies=np.array(vols, dtype=np.int64), body_names=np.array(names), **extra,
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
        self.mass_props = z["mass_props"] if "mass_props" in z else None     # (B, 14): solverstudio mass_props_array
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


def run_mesher(geometry: dict, mode: str, size: float, min_ratio: float, out_dir: str,
               log=None, curvature: int = 12) -> MeshData:
    """curvature: elements per full circle on curved faces; 0 = not from curvature (Standard mesh)."""
    os.makedirs(out_dir, exist_ok=True)
    job = os.path.join(out_dir, f"{mode}_job.json")
    out = os.path.join(out_dir, f"{mode}.npz")
    with open(job, "w", encoding="utf-8") as fh:
        json.dump({"geometry": geometry, "mode": mode, "size": size, "min_ratio": min_ratio,
                   "curvature": int(curvature)}, fh)
    if os.path.exists(out):
        os.remove(out)
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    try:
        from solverstudio.core.runctl import run as _run        # inside a run: Stop ends the mesher too
    except ImportError:                     # ImpactStudio on its own
        _run = subprocess.run
    p = _run([sys.executable, "-m", "impactstudio.mesher", job, out],
                       capture_output=True, text=True, creationflags=flags,
                       cwd=os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    if log:
        notes = [l for l in p.stdout.splitlines() if "sliver" in l]
        log("\n".join(notes + [p.stdout[-4000:]]))
    if p.returncode != 0 or not os.path.exists(out):
        raise RuntimeError("Meshing failed: " + child_error(p.stderr or p.stdout))
    return MeshData(out)


def child_error(text: str) -> str:
    """What a failed mesher child process says: the message of the error that ended it (the last 'XError: message'
    of a Python traceback, with any lines it wraps onto), never the traceback itself; else its last lines."""
    lines = (text or "").strip().splitlines()
    for k in range(len(lines) - 1, -1, -1):
        m = re.match(r"^([A-Za-z_][\w.]*(?:Error|Exception)): ?(.*)$", lines[k])
        if m:
            msg = "\n".join([m.group(2)] + lines[k + 1:]).strip()
            return msg if m.group(1) in ("RuntimeError", "ValueError") else f"{m.group(1)}: {msg}"
    return "\n".join(lines[-12:])


if __name__ == "__main__":
    _child(sys.argv[1], sys.argv[2])
