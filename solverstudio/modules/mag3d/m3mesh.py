"""Mesh of a 3-D magnetostatic study (Gmsh, OpenCASCADE), in a child process like core/mesher.py.

The CAD bodies (magnetic material, magnets, coils - every body is meshed) sit in an automatic air sphere: radius =
air_factor x the bodies' bounding radius (half the diagonal of their bounding box), centred on the box. The sphere's
surface (OUTER_TAG) is where the field is closed: B . n is held there (n x A given: zero, or the applied uniform field).

Element size: h in every body (the study's size, or each body's own), the air next to the bodies the size of the body
it touches, growing linearly to h_far = R / far_div at the sphere; curved CAD faces keep at least `circle` elements per
full circle. 10-node tetrahedra with straight mid-edge nodes (the geometry is linear in both solvers; the fields are
second-order). The CAD's own face numbers are kept (checked), so faces picked on the picking tessellation are the faces
of the solve mesh.

    python -m solverstudio.modules.mag3d.m3mesh job.json out.npz
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import numpy as np

AIR_TAG = 900000            # tet_body of the air region
OUTER_TAG = 9000001         # face tag of the outer air sphere


def _child(job_path, out_path):
    import gmsh
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
    from solverstudio.core.mesher import _build, remove_flat_tets, canonical_tet10
    job = json.load(open(job_path, encoding="utf-8"))
    geo = job["geometry"]
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 1)
    gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    gmsh.option.setNumber("Geometry.OCCBooleanPreserveNumbering", 1)
    gmsh.model.add("m3")
    _build(gmsh, geo)
    occ = gmsh.model.occ
    vols = [t for _d, t in gmsh.model.getEntities(3)]
    if not vols:
        raise RuntimeError("The geometry has no solid bodies.")
    if len(vols) > 1:                          # the picking tessellation does the same (fragment=True)
        occ.fragment([(3, v) for v in vols], [])
        occ.synchronize()
        vols = [t for _d, t in gmsh.model.getEntities(3)]
    names = []
    for v in vols:
        nm = (gmsh.model.getEntityName(3, v) or "").split("/")[-1].strip()
        if not nm or "open cascade" in nm.lower() or "translator" in nm.lower():
            nm = f"Body {len(names) + 1}"
        names.append(nm)
    cad_faces = sorted({int(f) for v in vols for _d, f in gmsh.model.getBoundary([(3, v)], oriented=False)})
    ref = {f: (float(occ.getMass(2, f)), np.array(occ.getCenterOfMass(2, f))) for f in cad_faces}
    bb = np.array(gmsh.model.getBoundingBox(-1, -1))
    center = 0.5 * (bb[:3] + bb[3:]) if job.get("center") is None else np.asarray(job["center"], float)
    lo, hi = bb[:3], bb[3:]
    rb = float(np.max(np.linalg.norm(np.array([[x, y, z] for x in (lo[0], hi[0]) for y in (lo[1], hi[1])
                                                 for z in (lo[2], hi[2])]) - center, axis=1)))
    radius = float(job.get("air_factor", 4.0)) * rb
    sphere = occ.addSphere(*center, radius)
    before = set(vols)
    occ.fragment([(3, sphere)], [(3, v) for v in vols])
    occ.synchronize()
    allv = [t for _d, t in gmsh.model.getEntities(3)]
    air = [v for v in allv if v not in before]
    if [v for v in vols if v not in allv]:
        raise RuntimeError("A body was changed by the air region.")
    for f, (a0, c0) in ref.items():
        a1, c1 = float(occ.getMass(2, f)), np.array(occ.getCenterOfMass(2, f))
        if abs(a1 - a0) > 1e-6 * max(a0, 1e-9) or np.linalg.norm(c1 - c0) > 1e-6 * max(np.sqrt(a0), 1e-9):
            raise RuntimeError(f"CAD face {f} was changed by the air region.")
    outer = []
    for _d, f in gmsh.model.getEntities(2):
        if f in ref:
            continue
        a = float(occ.getMass(2, f))
        c = np.array(occ.getCenterOfMass(2, f))
        if abs(a - 4 * np.pi * radius ** 2) < 1e-3 * a and np.linalg.norm(c - center) < 1e-6 * radius:
            outer.append(f)
    if len(outer) != 1:
        raise RuntimeError("The outer air sphere could not be identified.")
    # ---- sizes
    D = float(np.max(hi - lo))
    h0 = float(job.get("h", 0.0)) or D / 12.0
    hb = {int(k): float(v) for k, v in (job.get("h_body") or {}).items() if float(v) > 0}
    region = {v: hb.get(v, h0) for v in vols}
    h_far = max(radius / float(job.get("far_div", 6.0)), max(region.values()))
    fids = []
    for v, h in region.items():
        fc = gmsh.model.mesh.field.add("Constant")
        gmsh.model.mesh.field.setNumber(fc, "VIn", h)
        gmsh.model.mesh.field.setNumbers(fc, "VolumesList", [v])
        fids.append(fc)
    # air: the size of the body next to it, growing linearly with the distance to the far size at the sphere
    by_h = {}
    for v, h in region.items():
        by_h.setdefault(h, []).extend(int(f) for _d, f in gmsh.model.getBoundary([(3, v)], oriented=False))
    grow = float(job.get("grow", 0.25))        # size grows by this fraction of the distance (h = h_b + grow d)
    for h, faces in by_h.items():
        fd = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(fd, "SurfacesList", sorted(set(faces)))
        gmsh.model.mesh.field.setNumber(fd, "Sampling", 30)
        ft = gmsh.model.mesh.field.add("MathEval")
        gmsh.model.mesh.field.setString(ft, "F", f"{h:.9g} + {grow:.9g}*F{fd}")
        fr = gmsh.model.mesh.field.add("Restrict")
        gmsh.model.mesh.field.setNumber(fr, "InField", ft)
        gmsh.model.mesh.field.setNumbers(fr, "VolumesList", air)
        gmsh.model.mesh.field.setNumbers(fr, "SurfacesList", [outer[0]])
        fids.append(fr)
    fm = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(fm, "FieldsList", fids)
    gmsh.model.mesh.field.setAsBackgroundMesh(fm)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", int(job.get("circle", 24)))
    gmsh.option.setNumber("Mesh.MeshSizeMax", h_far)
    gmsh.option.setNumber("Mesh.MeshSizeMin", float(job.get("h_min", 0.0)) or 0.25 * min(region.values()))
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10)
    gmsh.option.setNumber("Mesh.Optimize", 1)
    gmsh.option.setNumber("General.NumThreads", 1)          # the same mesh on every run (as core/mesher.py)
    for _k in ("Mesh.MaxNumThreads1D", "Mesh.MaxNumThreads2D", "Mesh.MaxNumThreads3D"):
        gmsh.option.setNumber(_k, 1)
    gmsh.model.mesh.generate(3)
    remove_flat_tets(gmsh, False)
    gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
    gmsh.model.mesh.setOrder(2)
    ntags, coords, _ = gmsh.model.mesh.getNodes()
    ntags = ntags.astype(np.int64)
    coords = coords.reshape(-1, 3)
    lut = np.zeros(int(ntags.max()) + 1, np.int64)
    lut[ntags] = np.arange(len(ntags))
    tets, tb = [], []
    tags = [(v, v) for v in vols] + [(v, AIR_TAG) for v in air]
    for v, tag in tags:
        et, _, en = gmsh.model.mesh.getElements(3, v)
        for t_, e_ in zip(et, en):
            if t_ != 11:
                raise RuntimeError(f"unexpected element type {t_}")
            tets.append(canonical_tet10(lut[np.asarray(e_, np.int64)].reshape(-1, 10), coords))
            tb.append(np.full(len(tets[-1]), tag, np.int64))
    tets, tb = np.concatenate(tets), np.concatenate(tb)
    tris, tf, face_body = [], [], []
    allv_tag = dict(tags)
    for _d, f in gmsh.model.getEntities(2):
        tag = OUTER_TAG if f == outer[0] else (f if f in ref else None)
        if tag is None:
            continue
        adj, _ = gmsh.model.getAdjacencies(2, f)
        et, _, en = gmsh.model.mesh.getElements(2, f)
        for t_, e_ in zip(et, en):
            if t_ == 9:
                tris.append(lut[np.asarray(e_, np.int64)].reshape(-1, 6)[:, :3])
                tf.append(np.full(len(tris[-1]), tag, np.int64))
        for v in adj:
            if v in allv_tag:
                face_body.append((tag, allv_tag[v]))
    tris, tf = np.concatenate(tris), np.concatenate(tf)
    gmsh.finalize()
    bodies = sorted({int(t) for t in tb})
    bnames = [("Air" if b == AIR_TAG else names[vols.index(b)]) for b in bodies]
    np.savez_compressed(out_path, nodes=coords, node_ids=np.arange(1, len(coords) + 1), tets=tets, tet_body=tb,
                        tris=tris, tri_face=tf, face_body=np.array(sorted(set(face_body)), np.int64).reshape(-1, 2),
                        bodies=np.array(bodies, np.int64), body_names=np.array(bnames),
                        interfaces=np.zeros((0, 3), np.int64), center=np.asarray(center, float),
                        radius=float(radius))


def run(geometry, out_dir, h=0.0, h_body=None, air_factor=4.0, circle=24, grow=0.25, far_div=6.0, center=None,
        log=None):
    """Mesh the study (child process, through core.runctl: Stop ends it). Returns core.mesher.MeshData plus .center /
    .radius of the air sphere."""
    from ...core import runctl
    from ...core.mesher import MeshData
    os.makedirs(out_dir, exist_ok=True)
    job = os.path.join(out_dir, "m3_mesh_job.json")
    out = os.path.join(out_dir, "m3_mesh.npz")
    with open(job, "w", encoding="utf-8") as fh:
        json.dump({"geometry": geometry, "h": float(h), "h_body": {str(k): float(v) for k, v in (h_body or {}).items()},
                   "air_factor": float(air_factor), "circle": int(circle), "grow": float(grow),
                   "far_div": float(far_div), "center": None if center is None else [float(c) for c in center]}, fh)
    if os.path.exists(out):
        os.remove(out)
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    with runctl.stage("meshing"):
        p = runctl.run([sys.executable, "-m", "solverstudio.modules.mag3d.m3mesh", job, out],
                       capture_output=True, text=True, creationflags=flags, cwd=root)
    if log:
        log(p.stdout[-1500:])
    if p.returncode != 0 or not os.path.exists(out):
        from impactstudio.mesher import child_error
        raise RuntimeError("Meshing failed: " + child_error(p.stderr or p.stdout))
    m = MeshData(out)
    with np.load(out) as z:
        m.center, m.radius = np.asarray(z["center"], float), float(z["radius"])
    return m


if __name__ == "__main__":
    _child(sys.argv[1], sys.argv[2])
