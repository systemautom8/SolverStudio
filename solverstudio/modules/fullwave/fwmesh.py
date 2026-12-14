"""Mesh of a full-wave study (Gmsh, OpenCASCADE), in a child process like core/mesher.py:

* "interior" studies (cavities, waveguides, filters): the CAD solids ARE the field region (air or dielectric inside
  metal walls); every body is meshed;
* "open" studies (scattering, antennas): the CAD bodies sit in an automatic air sphere - radius = the bodies' bounding
  sphere + air_margin wavelengths - whose surface is the absorbing boundary (OUTER_TAG); a second, inner sphere surface
  (HUYGENS_TAG, half-way) is the surface the far field is integrated over. Perfectly conducting bodies are holes
  (their faces bound the air); dielectric bodies are meshed.

Element size (the rule shown in the study): h = lambda / (elements per wavelength) in every region, with lambda the
wavelength in that material at the highest frequency, lambda = c / (f_max sqrt(eps_r mu_r)); the port faces and the
Huygens sphere get half that (their fields are integrated); curved CAD faces keep at least `circle` elements per
full circle. The CAD's own face numbers are kept (OCC boolean numbering is preserved and checked), so the faces the
user picked on the picking tessellation are the faces of the solve mesh.

    python -m solverstudio.modules.fullwave.fwmesh job.json out.npz
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import numpy as np

AIR_TAG = 900000            # tet_body of the air region (open studies)
OUTER_TAG = 9000001         # face tag of the absorbing outer sphere
HUYGENS_TAG = 9000002       # face tag of the Huygens (far-field) sphere inside the air


def _child(job_path, out_path):
    import gmsh
    sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))))
    from solverstudio.core.mesher import _build, remove_flat_tets, canonical_tet10
    job = json.load(open(job_path, encoding="utf-8"))
    geo, fw = job["geometry"], job["fw"]
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 1)
    gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    gmsh.option.setNumber("Geometry.OCCBooleanPreserveNumbering", 1)
    gmsh.model.add("fw")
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
    body_bbs = [np.array(gmsh.model.getBoundingBox(3, v)) for v in vols]
    kinds = {int(k): v for k, v in (fw.get("bodies") or {}).items()}
    lam = float(job["lambda0"])                # free-space wavelength at the highest frequency, mm
    epw = float(job.get("epw", 8.0))
    open_ = fw.get("mode") == "open"
    region = {}                                # volume tag -> size
    center = radius = None
    pec = [v for v in vols if (kinds.get(v) or {}).get("kind") in ("pec", "metal")]
    if open_:
        bb = np.array(gmsh.model.getBoundingBox(-1, -1))
        center = 0.5 * (bb[:3] + bb[3:])
        if fw.get("center") is not None:
            center = np.asarray(fw["center"], float)
        rb = 0.5 * float(np.linalg.norm(bb[3:] - bb[:3]))
        margin = float(fw.get("air_margin", 0.6)) * lam
        radius = rb + margin
        r_h = rb + 0.5 * margin
        s_out = occ.addSphere(*center, radius)
        s_in = occ.addSphere(*center, r_h)
        before = set(vols)
        out, omap = occ.fragment([(3, s_out), (3, s_in)], [(3, v) for v in vols])
        occ.synchronize()
        allv = [t for _d, t in gmsh.model.getEntities(3)]
        # the body volumes kept their numbers (checked: their faces must be unchanged, below)
        air = [v for v in allv if v not in before]
        missing = [v for v in vols if v not in allv]
        if missing:
            raise RuntimeError("A body was changed by the air region (does it reach the air sphere?).")
        if pec:
            occ.remove([(3, v) for v in pec])           # perfect conductors: holes in the air (their faces stay)
            occ.synchronize()
        # outer / Huygens sphere faces: the spherical faces at radius and r_h
        sph = {}
        for _d, f in gmsh.model.getEntities(2):
            if f in ref:
                continue
            c = np.array(occ.getCenterOfMass(2, f))
            a = float(occ.getMass(2, f))
            if abs(a - 4 * np.pi * radius ** 2) < 1e-3 * a and np.linalg.norm(c - center) < 1e-6 * radius:
                sph[f] = OUTER_TAG
            elif abs(a - 4 * np.pi * r_h ** 2) < 1e-3 * a and np.linalg.norm(c - center) < 1e-6 * radius:
                sph[f] = HUYGENS_TAG
        if sorted(sph.values()) != [OUTER_TAG, HUYGENS_TAG]:
            raise RuntimeError("The air spheres could not be identified (a body cuts the Huygens sphere? "
                               "increase the air margin).")
        for v in air:
            region[v] = (AIR_TAG, lam / epw)
    for v in vols:
        if v in pec and open_:
            continue
        k = kinds.get(v) or {}
        er = float(k.get("eps_r", 1.0)) if k.get("kind") == "dielectric" else 1.0
        mr = float(k.get("mu_r", 1.0)) if k.get("kind") == "dielectric" else 1.0
        if not open_ and k.get("kind") == "vacuum":
            er = float(k.get("eps_r", 1.0))
        region[v] = (v, lam / (epw * np.sqrt(max(er * mr, 1.0))))
    # the CAD faces must be unchanged (their numbers are the user's picks)
    for f, (a0, c0) in ref.items():
        try:
            a1, c1 = float(occ.getMass(2, f)), np.array(occ.getCenterOfMass(2, f))
        except Exception:  # noqa: BLE001 - removed with a perfect conductor that touches nothing
            continue
        if abs(a1 - a0) > 1e-6 * max(a0, 1e-9) or np.linalg.norm(c1 - c0) > 1e-6 * max(np.sqrt(a0), 1e-9):
            raise RuntimeError(f"CAD face {f} was changed by the air region.")
    # ---- sizes: a constant per region, half on the port faces and the Huygens sphere, curvature on CAD faces
    fine = [int(f) for f in (job.get("fine_faces") or [])]
    fids = []
    for v, (_tag, h) in region.items():
        fc = gmsh.model.mesh.field.add("Constant")
        gmsh.model.mesh.field.setNumber(fc, "VIn", h)
        gmsh.model.mesh.field.setNumbers(fc, "VolumesList", [v])
        fids.append(fc)
    hmin_reg = min(h for _t, h in region.values())
    fine_s = [f for f in fine if f in ref] + ([f for f, t in sph.items() if t == HUYGENS_TAG] if open_ else [])
    for f in fine_s:
        adj, _ = gmsh.model.getAdjacencies(2, f)
        hs = [region[v][1] for v in adj if v in region] or [hmin_reg]
        fc = gmsh.model.mesh.field.add("Constant")
        gmsh.model.mesh.field.setNumber(fc, "VIn", 0.5 * min(hs))
        gmsh.model.mesh.field.setNumbers(fc, "SurfacesList", [f])
        fids.append(fc)
    if open_:
        # the scattered field varies on the scale of the object, not only of the wavelength: next to it the air
        # elements stay at the object's own scale (a fifth of its overall size D, the largest side of the bodies'
        # bounding box) and grow to the wavelength rule over two air elements (without it a ka = 1 sphere had
        # elements larger than its radius around it and its radar cross-section was 15-40 % off; 2026-12-13)
        have = {int(t) for _d, t in gmsh.model.getEntities(2)}
        body_faces = [f for f in cad_faces if f in have]
        lo = np.min([b[:3] for b in body_bbs], axis=0)
        hi = np.max([b[3:] for b in body_bbs], axis=0)
        dmin = float(np.max(hi - lo))                # D (named dmin below for the distances)
        h_air = lam / epw
        h_near = min(h_air, max(dmin / 5.0, lam / (epw * 16.0)))
        if h_near < h_air:
            fd = gmsh.model.mesh.field.add("Distance")
            gmsh.model.mesh.field.setNumbers(fd, "SurfacesList", body_faces)
            gmsh.model.mesh.field.setNumber(fd, "Sampling", 40)
            ft = gmsh.model.mesh.field.add("Threshold")
            gmsh.model.mesh.field.setNumber(ft, "InField", fd)
            gmsh.model.mesh.field.setNumber(ft, "SizeMin", h_near)
            gmsh.model.mesh.field.setNumber(ft, "SizeMax", h_air)
            gmsh.model.mesh.field.setNumber(ft, "DistMin", 0.5 * dmin)
            gmsh.model.mesh.field.setNumber(ft, "DistMax", 0.5 * dmin + 2 * h_air)
            fids.append(ft)
    fm = gmsh.model.mesh.field.add("Min")
    gmsh.model.mesh.field.setNumbers(fm, "FieldsList", fids)
    gmsh.model.mesh.field.setAsBackgroundMesh(fm)
    gmsh.option.setNumber("Mesh.MeshSizeExtendFromBoundary", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromPoints", 0)
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", int(job.get("circle", 16)))
    gmsh.option.setNumber("Mesh.MeshSizeMax", max(h for _t, h in region.values()))
    # a floor: thin wires and small fillets would otherwise get curvature-sized elements far below the wavelength rule
    # (32 per circle on a 1 mm wire = 0.2 mm everywhere along it); lambda / (16 epw) keeps >= 24 per circle on a 1.5 mm
    # coaxial conductor at 6 GHz (bench W3)
    gmsh.option.setNumber("Mesh.MeshSizeMin", float(job.get("h_min", 0.0)) or lam / (epw * 16.0))
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.Algorithm3D", 10)
    gmsh.option.setNumber("Mesh.Optimize", 1)
    gmsh.option.setNumber("General.NumThreads", 1)          # the same mesh on every run (as core/mesher.py)
    for _k in ("Mesh.MaxNumThreads1D", "Mesh.MaxNumThreads2D", "Mesh.MaxNumThreads3D"):
        gmsh.option.setNumber(_k, 1)
    gmsh.model.mesh.generate(3)
    remove_flat_tets(gmsh, False)
    # 10-node tetrahedra with STRAIGHT mid-edge nodes: the geometry stays linear (both solvers), the nodal fields the
    # solvers return are quadratic (P2) - their projection error is then far below the solution's (a P1 projection
    # put |S21| of a matched guide 1-3 % above 1, tests/bench_fullwave.py W1)
    gmsh.option.setNumber("Mesh.SecondOrderLinear", 1)
    gmsh.model.mesh.setOrder(2)
    ntags, coords, _ = gmsh.model.mesh.getNodes()
    ntags = ntags.astype(np.int64)
    coords = coords.reshape(-1, 3)
    lut = np.zeros(int(ntags.max()) + 1, np.int64)
    lut[ntags] = np.arange(len(ntags))
    tets, tb = [], []
    for v, (tag, _h) in region.items():
        et, _, en = gmsh.model.mesh.getElements(3, v)
        for t_, e_ in zip(et, en):
            if t_ != 11:
                raise RuntimeError(f"unexpected element type {t_}")
            t = canonical_tet10(lut[np.asarray(e_, np.int64)].reshape(-1, 10), coords)
            tets.append(t)
            tb.append(np.full(len(t), tag, np.int64))
    tets, tb = np.concatenate(tets), np.concatenate(tb)
    used = np.unique(tets)
    tris, tf = [], []
    face_body = []
    kept = set(region)
    for _d, f in gmsh.model.getEntities(2):
        adj, _ = gmsh.model.getAdjacencies(2, f)
        own = [v for v in adj if v in kept]
        tag = sph.get(f) if open_ else None
        if tag is None:
            if f not in ref:
                continue
            tag = f
        if not own:
            continue
        et, _, en = gmsh.model.mesh.getElements(2, f)
        for t_, e_ in zip(et, en):
            if t_ == 9:
                tris.append(lut[np.asarray(e_, np.int64)].reshape(-1, 6)[:, :3])
                tf.append(np.full(len(tris[-1]), tag, np.int64))
        for v in own:
            face_body.append((tag, region[v][0]))
    tris, tf = np.concatenate(tris), np.concatenate(tf)
    # orient every triangle outward of the field region where it is a boundary (one owning tet); interface
    # triangles keep the orientation away from the first owner
    owner = {}
    for k, (a, b, c, d) in enumerate(tets[:, :4]):
        for tri, opp in (((a, b, c), d), ((a, b, d), c), ((a, c, d), b), ((b, c, d), a)):
            owner.setdefault(tuple(sorted((int(tri[0]), int(tri[1]), int(tri[2])))), []).append(int(opp))
    flip = np.zeros(len(tris), bool)
    for i, (a, b, c) in enumerate(tris):
        opp = owner.get(tuple(sorted((int(a), int(b), int(c)))))
        if not opp:
            raise RuntimeError("A face triangle is on no element (mesh not conformal).")
        n = np.cross(coords[b] - coords[a], coords[c] - coords[a])
        if np.dot(n, coords[opp[0]] - coords[a]) > 0:
            flip[i] = True
    tris[flip] = tris[flip][:, [0, 2, 1]]
    gmsh.finalize()
    # keep only the nodes of the field region's elements: faces between two removed conductors (a wire touching the
    # cap of its outer conductor, bench A1) stay meshed as surfaces after the conductors are removed, and their nodes
    # belong to no element - the solvers' node matching then fails ("dof/node matching failed", 2026-12-14)
    if len(used) < len(coords):
        remap = np.full(len(coords), -1, np.int64)
        remap[used] = np.arange(len(used))
        coords, tets, tris = coords[used], remap[tets], remap[tris]
        if (tris < 0).any():
            raise RuntimeError("A face triangle has a node on no element (mesh not conformal).")
    bodies = sorted({int(t) for t in tb})
    bnames = [("Air" if b == AIR_TAG else names[vols.index(b)] if b in vols else f"Body {b}") for b in bodies]
    np.savez_compressed(out_path, nodes=coords, node_ids=np.arange(1, len(coords) + 1), tets=tets, tet_body=tb,
                        tris=tris, tri_face=tf, face_body=np.array(sorted(set(face_body)), np.int64).reshape(-1, 2),
                        bodies=np.array(bodies, np.int64), body_names=np.array(bnames),
                        interfaces=np.zeros((0, 3), np.int64),
                        center=np.asarray(center if center is not None else coords.mean(0), float),
                        radius=float(radius or 0.0), n_used=len(used))


def run(geometry, fw, lambda0, out_dir, epw=8.0, circle=16, fine_faces=(), log=None):
    """Mesh the study (child process, through core.runctl: Stop ends it). Returns core.mesher.MeshData plus
    .center / .radius of the air sphere (open studies)."""
    from ...core import runctl
    from ...core.mesher import MeshData
    os.makedirs(out_dir, exist_ok=True)
    job = os.path.join(out_dir, "fw_mesh_job.json")
    out = os.path.join(out_dir, "fw_mesh.npz")
    with open(job, "w", encoding="utf-8") as fh:
        json.dump({"geometry": geometry, "fw": fw, "lambda0": float(lambda0), "epw": float(epw),
                   "circle": int(circle), "fine_faces": [int(f) for f in fine_faces]}, fh)
    if os.path.exists(out):
        os.remove(out)
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    with runctl.stage("meshing"):
        p = runctl.run([sys.executable, "-m", "solverstudio.modules.fullwave.fwmesh", job, out],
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
