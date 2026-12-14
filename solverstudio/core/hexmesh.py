"""Hexahedral meshing (second order, 27-node bricks) with Gmsh.

Two routes, chosen automatically per model:
  * structured ("mapped"): every body is a six-faced block whose faces have four edges -> transfinite mesh,
    undistorted bricks (boxes, extruded quadrilateral sections, stacked blocks)
  * subdivided: any other shape -> a tetrahedral mesh is split so that every tetrahedron becomes four
    hexahedra (all-hex on arbitrary CAD; the bricks are more distorted than mapped ones)
Output (.npz): nodes; hexes (M, 27) in Gmsh node order; hex_ref (27, 3) the reference coordinates of those 27
nodes (so no node-order convention is ever assumed); quads (K, 9) boundary faces, quad_face; tris / tri_face (two
corner triangles per quad, for display, picking and face look-ups); face_body, bodies, body_names, structured flag.

    python -m solverstudio.core.hexmesh job.json out.npz
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import numpy as np


def _child(job_path, out_path):
    import gmsh
    from .mesher import _build
    job = json.load(open(job_path, encoding="utf-8"))
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 1)
    gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    gmsh.model.add("m")
    _build(gmsh, job["geometry"])
    vols = [t for (_, t) in gmsh.model.getEntities(3)]
    if not vols:
        raise RuntimeError("The geometry has no solid bodies")
    if job["geometry"].get("fragment") and len(vols) > 1:
        gmsh.model.occ.fragment([(3, v) for v in vols], [])
        gmsh.model.occ.synchronize()
        vols = [t for (_, t) in gmsh.model.getEntities(3)]
    size = float(job.get("size", 5.0))

    def blocky():
        for v in vols:
            _, faces = gmsh.model.getAdjacencies(3, v)
            if len(faces) != 6:
                return False
            for f in faces:
                _, edges = gmsh.model.getAdjacencies(2, f)
                if len(edges) != 4:
                    return False
        return True
    structured = bool(job.get("allow_structured", True)) and blocky()
    gmsh.option.setNumber("Mesh.ElementOrder", 2)
    gmsh.option.setNumber("Mesh.SecondOrderIncomplete", 0)          # complete: 27-node bricks, 9-node faces
    gmsh.option.setNumber("Mesh.SecondOrderLinear", 0)
    # Deterministic meshing: Gmsh's parallel meshers give a slightly different mesh on every run (found
    # 2026-12-06: the same box produced two different wall triangulations). One thread -> the same model always
    # gets the same mesh, so results are reproducible to the last digit.
    gmsh.option.setNumber("General.NumThreads", 1)
    for _k in ("Mesh.MaxNumThreads1D", "Mesh.MaxNumThreads2D", "Mesh.MaxNumThreads3D"):
        gmsh.option.setNumber(_k, 1)
    if structured:
        for (_, c) in gmsh.model.getEntities(1):
            L = gmsh.model.occ.getMass(1, c)
            gmsh.model.mesh.setTransfiniteCurve(c, max(int(round(L / size)), 1) + 1)
        for (_, f) in gmsh.model.getEntities(2):
            gmsh.model.mesh.setTransfiniteSurface(f)
            gmsh.model.mesh.setRecombine(2, f)
        for v in vols:
            gmsh.model.mesh.setTransfiniteVolume(v)
        try:
            gmsh.model.mesh.generate(3)
        except Exception:  # noqa: BLE001
            # six faces with four edges each is not always a mappable block: opposite edges of different length
            # (a trapezoid prism) get different node counts and Gmsh refuses ("Incompatible surface ... in transfinite
            # volume"). Found 2026-12-13: the run failed; now the subdivided route meshes it instead.
            # Gmsh's model is not usable after the failed mapped mesh: start again from the geometry, subdivided
            gmsh.finalize()
            p2 = job_path + ".subdivided.json"
            with open(p2, "w", encoding="utf-8") as fh:
                json.dump(dict(job, allow_structured=False), fh)
            try:
                return _child(p2, out_path)
            finally:
                try:
                    os.remove(p2)                          # (left behind before; 2026-12-13)
                except OSError:
                    pass
    if not structured:
        gmsh.option.setNumber("Mesh.MeshSizeMax", 2.0 * size)        # subdivision halves the element size
        gmsh.option.setNumber("Mesh.MeshSizeMin", 2.0 * size * float(job.get("min_ratio", 0.2)))
        gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", int(job.get("curvature", 12)))
        gmsh.option.setNumber("Mesh.Algorithm", 6)
        gmsh.option.setNumber("Mesh.Algorithm3D", 1)
        gmsh.option.setNumber("Mesh.SubdivisionAlgorithm", 2)        # all hexahedra
        gmsh.model.mesh.generate(3)
    ntags, coords, _ = gmsh.model.mesh.getNodes()
    ntags = ntags.astype(np.int64)
    coords = coords.reshape(-1, 3)
    order = np.argsort(ntags)
    ntags, coords = ntags[order], coords[order]
    lut = np.full(int(ntags.max()) + 1, -1, np.int64)
    lut[ntags] = np.arange(len(ntags))
    hexes, hex_body = [], []
    for v in vols:
        etypes, _, enodes = gmsh.model.mesh.getElements(3, v)
        for et, en in zip(etypes, enodes):
            if et != 12:
                raise RuntimeError(f"hex meshing produced element type {et} (expected 27-node hexahedra)")
            h = lut[en.astype(np.int64)].reshape(-1, 27)
            hexes.append(h)
            hex_body.append(np.full(len(h), v, np.int64))
    if not hexes:
        raise RuntimeError("hex meshing produced no elements")
    # every element valid as a CURVED element: the scaled Jacobian (gmsh's minSJ, sampled over the 27-node element)
    # must stay positive - a curved hex folded at a concave edge gives wrong stiffness without any error (added
    # 2026-12-13, was a known limit)
    etags = np.concatenate([gmsh.model.mesh.getElements(3, v)[1][0] for v in vols])
    q = np.asarray(gmsh.model.mesh.getElementQualities(etags.astype(np.uint64).tolist(), "minSJ"), float)
    nbad = int((q <= 0).sum())
    if nbad:
        raise RuntimeError(f"hex meshing made {nbad} of {len(q)} curved elements invalid (folded, scaled Jacobian "
                           f"{q.min():.3g}) - use a smaller element size, or the tetrahedral mesher")
    hexes, hex_body = np.vstack(hexes), np.concatenate(hex_body)
    # (name, dim, order, numNodes, localNodeCoord, numPrimaryNodes): reference coordinates of the 27 nodes
    props = gmsh.model.mesh.getElementProperties(12)
    ref = np.array(props[4], float).reshape(27, 3)
    qref = np.array(gmsh.model.mesh.getElementProperties(10)[4], float).reshape(9, 2)
    names, face_body = [], []
    for v in vols:
        nm = (gmsh.model.getEntityName(3, v) or "").split("/")[-1].strip()
        if not nm or "open cascade" in nm.lower() or "translator" in nm.lower():
            nm = f"Body {len(names) + 1}"                # as mesher.py (found 2026-12-13: the STEP translator's name)
        names.append(nm if nm not in names else f"{nm} ({len(names) + 1})")
        _, down = gmsh.model.getAdjacencies(3, v)
        for f in down:
            face_body.append((int(f), int(v)))
    quads, quad_face = [], []
    for f in dict.fromkeys(f for f, _v in face_body):
        etypes, _, enodes = gmsh.model.mesh.getElements(2, f)
        for et, en in zip(etypes, enodes):
            if et != 10:
                raise RuntimeError(f"boundary element type {et} (expected 9-node quadrilaterals)")
            q = lut[en.astype(np.int64)].reshape(-1, 9)
            quads.append(q)
            quad_face.append(np.full(len(q), f, np.int64))
    quads, quad_face = np.vstack(quads), np.concatenate(quad_face)
    # keep only the nodes the bricks use
    used = np.unique(hexes)
    remap = -np.ones(len(coords), np.int64)
    remap[used] = np.arange(len(used))
    coords, hexes, quads = coords[used], remap[hexes], remap[quads]
    tris = np.vstack([quads[:, [0, 1, 2]], quads[:, [0, 2, 3]]])
    tri_face = np.concatenate([quad_face, quad_face])
    owners = {}
    for f, v in face_body:
        owners.setdefault(f, []).append(v)
    gmsh.finalize()
    np.savez_compressed(out_path, nodes=coords, hexes=hexes, hex_body=hex_body, hex_ref=ref, quad_ref=qref, quads=quads,
                        quad_face=quad_face, tris=tris, tri_face=tri_face, tets=np.zeros((0, 4), np.int64),
                        tet_body=np.zeros(0, np.int64), face_body=np.array(face_body, np.int64).reshape(-1, 2),
                        bodies=np.array(vols, np.int64), body_names=np.array(names),
                        interfaces=np.array([(f, v[0], v[1]) for f, v in owners.items() if len(v) == 2],
                                            np.int64).reshape(-1, 3),
                        structured=np.array(structured))


def run_hexmesher(geometry, size, min_ratio, out_dir, allow_structured=True):
    """Hex-mesh the geometry in a child process and return a MeshData (is_hex = True)."""
    from .mesher import MeshData
    os.makedirs(out_dir, exist_ok=True)
    job = os.path.join(out_dir, "hex_job.json")
    out = os.path.join(out_dir, "hex.npz")
    json.dump({"geometry": geometry, "size": size, "min_ratio": min_ratio, "allow_structured": allow_structured},
              open(job, "w", encoding="utf-8"))
    if os.path.exists(out):
        os.remove(out)
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    from . import runctl                    # inside a run: Stop ends the mesher too
    with runctl.stage("meshing"):
        p = runctl.run([sys.executable, "-m", "solverstudio.core.hexmesh", job, out], capture_output=True, text=True,
                       creationflags=flags, cwd=root)
    if p.returncode != 0 or not os.path.exists(out):
        tail = (p.stderr or p.stdout or "").strip().splitlines()[-10:]
        raise RuntimeError("Hex meshing failed:\n" + "\n".join(tail))
    return MeshData(out)


if __name__ == "__main__":
    _child(sys.argv[1], sys.argv[2])
