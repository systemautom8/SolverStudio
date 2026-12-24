"""Shell model from a CAD part: the picked faces of a thin solid (or of a surface part) become shell elements.

    python -m solverstudio.modules.shells.cad job.json out.npz      (child process: gmsh)

The user picks the faces of ONE side of a thin part (a sheet, a housing wall) and gives the thickness; "mid" moves
the mesh half the thickness into the part, onto the mid-surface ("surface": the faces already are the mid-surface).
Fixtures and loads are the ordinary face picks of the solid studies, carried over to the shell:
  * a fixture face or force face (an end face, an edge face of the sheet) holds / loads the shell nodes that lie on
    it (within a quarter of the thickness), or every node when it is one of the shell faces;
  * a pressure face that is a shell face loads those elements; the opposite face of the sheet (parallel, about one
    thickness away) loads the elements under it, with the sign from the two normals.
Element normals point out of the part, so "top" (+n) is the outside of the picked side.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

import numpy as np

DOFS = {"fixed": [1, 2, 3, 4, 5, 6], "hinge": [1, 2, 3], "fix_x": [1], "fix_y": [2], "fix_z": [3]}


def _pt_tri(p, a, b, c):
    """Distance from points p to triangles (a, b, c), row by row (all (n, 3)); Ericson, Real-Time Collision Detection
    5.1.5, vectorised: the regions are applied last-to-first so that the first true one of the book wins."""
    ab, ac = b - a, c - a
    ap, bp, cp = p - a, p - b, p - c
    d1, d2 = (ab * ap).sum(1), (ac * ap).sum(1)
    d3, d4 = (ab * bp).sum(1), (ac * bp).sum(1)
    d5, d6 = (ab * cp).sum(1), (ac * cp).sum(1)
    va, vb, vc = d3 * d6 - d5 * d4, d5 * d2 - d1 * d6, d1 * d4 - d3 * d2

    def safe(x):
        return np.where(np.abs(x) < 1e-300, 1e-300, x)
    den = safe(va + vb + vc)
    q = a + ab * (vb / den)[:, None] + ac * (vc / den)[:, None]                      # inside the triangle
    m = (va <= 0) & ((d4 - d3) >= 0) & ((d5 - d6) >= 0)                              # edge b-c
    w = (d4 - d3) / safe((d4 - d3) + (d5 - d6))
    q[m] = (b + (c - b) * w[:, None])[m]
    m = (vb <= 0) & (d2 >= 0) & (d6 <= 0)                                            # edge a-c
    q[m] = (a + ac * (d2 / safe(d2 - d6))[:, None])[m]
    m = (d6 >= 0) & (d5 <= d6)                                                       # vertex c
    q[m] = c[m]
    m = (vc <= 0) & (d1 >= 0) & (d3 <= 0)                                            # edge a-b
    q[m] = (a + ab * (d1 / safe(d1 - d3))[:, None])[m]
    m = (d3 >= 0) & (d4 <= d3)                                                       # vertex b
    q[m] = b[m]
    m = (d1 <= 0) & (d2 <= 0)                                                        # vertex a
    q[m] = a[m]
    return np.linalg.norm(p - q, axis=1)


def _face_dist(gmsh, f, P, X, pos):
    """Distance from the points P to face f itself - to its own surface mesh, so BOUNDED by the face's edges.
    gmsh's getClosestPoint projects onto the unbounded surface: a point beyond the face's edge "lay on" it at distance
    0, so a fixture or pressure on one plate also held / loaded a coplanar neighbour (review 2026-12-24, verified
    with two coplanar plates: the pressure on A loaded all of B as well)."""
    from scipy.spatial import cKDTree
    P = np.asarray(P, float).reshape(-1, 3)
    if len(P) == 0:
        return np.zeros(0)
    tris = []
    ets, _e, ens = gmsh.model.mesh.getElements(2, int(f))
    for ty, en in zip(ets, ens):
        k = {2: 3, 3: 4, 9: 6, 10: 9, 16: 8}.get(int(ty))
        if k is None:
            continue
        c = np.array([pos[int(x)] for x in en], int).reshape(-1, k)
        if k in (3, 6):
            tris.append(c[:, :3])
        else:                                     # quadrangles: two triangles each
            tris += [c[:, [0, 1, 2]], c[:, [0, 2, 3]]]
    if not tris:
        return np.full(len(P), np.inf)
    T = np.concatenate(tris)
    A, B, C = X[T[:, 0]], X[T[:, 1]], X[T[:, 2]]
    kq = min(12, len(T))
    _d, near = cKDTree((A + B + C) / 3.0).query(P, k=kq)
    near = np.asarray(near).reshape(len(P), kq)
    best = np.full(len(P), np.inf)
    for j in range(kq):
        t = near[:, j]
        best = np.minimum(best, _pt_tri(P, A[t], B[t], C[t]))
    return best


def _child(job_path, out_path):
    import gmsh
    from ...core.mesher import _build
    with open(job_path, encoding="utf-8") as fh:
        job = json.load(fh)
    t = float(job["t"])
    faces = [int(f) for f in job["faces"]]
    size = float(job["size"])
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    gmsh.model.add("s")
    _build(gmsh, job["geometry"])
    gmsh.model.occ.synchronize()
    allf = {int(tg) for _d, tg in gmsh.model.getEntities(2)}
    bad = [f for f in faces if f not in allf]
    if bad:
        raise SystemExit(f"Shell faces not in the part: {bad}")
    vols = [tg for _d, tg in gmsh.model.getEntities(3)]
    gmsh.option.setNumber("Mesh.MeshSizeMax", size)
    gmsh.option.setNumber("Mesh.MeshSizeMin", size * float(job.get("min_ratio", 0.3)))
    gmsh.option.setNumber("Mesh.MeshSizeFromCurvature", int(job.get("curvature", 12)))
    # Frontal-Delaunay (6) + blossom recombination. Frontal-Delaunay for quads (8) silently gave a few long strips on
    # cylindrical faces: a R100 x 300 tube face 112 elements and no interior node instead of ~2,500 (review
    # 2026-12-24, checked: algorithm 6 gives ~3,000 on the same face). Every face is checked below as well.
    gmsh.option.setNumber("Mesh.Algorithm", 6)
    gmsh.option.setNumber("Mesh.RecombinationAlgorithm", 1)  # blossom
    for f in faces:
        gmsh.model.mesh.setRecombine(2, f)
    gmsh.model.mesh.generate(2)
    tags, X, _ = gmsh.model.mesh.getNodes()
    X = np.asarray(X).reshape(-1, 3)
    pos = {int(tg): i for i, tg in enumerate(tags)}
    for f in faces:                                # a degenerate face mesh would be solved by every solver alike
        ets, _e, ens = gmsh.model.mesh.getElements(2, f)
        n_el = sum(len(e) for e in _e)
        area = float(gmsh.model.occ.getMass(2, f))
        longest = 0.0
        for ty, en in zip(ets, ens):
            k = {2: 3, 3: 4}.get(int(ty))
            if k:
                c = np.array([pos[int(x)] for x in en], int).reshape(-1, k)
                for j in range(k):
                    longest = max(longest, float(np.linalg.norm(X[c[:, j]] - X[c[:, (j + 1) % k]], axis=1).max()))
        if area > 20 * size * size and (n_el < 0.2 * area / (size * size) or longest > 4 * size):
            raise SystemExit(f"Shell face {f} could not be meshed properly ({n_el} elements, longest edge "
                             f"{longest:.3g} mm at element size {size:.3g} mm) - try another element size")
    groups, used = [], set()
    for f in faces:
        etypes, _et, enodes = gmsh.model.mesh.getElements(2, f)
        for ty, en in zip(etypes, enodes):
            k = {2: 3, 3: 4}.get(int(ty))
            if k is None:
                raise SystemExit(f"Unexpected surface element type {ty} on face {f}")
            c = np.array([pos[int(x)] for x in en], int).reshape(-1, k)
            groups.append({"face": f, "conn": c})
            used.update(c.ravel().tolist())
    used = np.array(sorted(used), int)
    new = -np.ones(len(X), int)
    new[used] = np.arange(len(used))
    P0 = X[used]                                            # on the picked faces
    for g in groups:
        g["conn"] = new[g["conn"]]
    # orient every face's elements out of the part (gmsh isInside a quarter thickness off the face). The test point
    # starts ON the face: from the flat element's centroid (on the chord) it was still inside the material when the
    # sag exceeded t/4 - every element of a R500 tube pointed inward (review 2026-12-24). Three elements vote.
    eps = max(t * 0.25, 1e-4 * size)
    for g in groups:
        c = g["conn"]
        a, b, d = P0[c[:, 0]], P0[c[:, 1]], P0[c[:, -1]]
        nrm = np.cross(b - a, d - a)
        votes = 0
        for k in np.argsort(-np.linalg.norm(nrm, axis=1))[:3]:
            n1 = nrm[k] / np.linalg.norm(nrm[k])
            q, _ = gmsh.model.getClosestPoint(2, g["face"], P0[c[k]].mean(axis=0).tolist())
            inside = any(gmsh.model.isInside(3, v, (np.asarray(q) + eps * n1).tolist()) for v in vols) \
                if vols else False
            votes += 1 if inside else -1
        if votes > 0:
            g["conn"] = c[:, ::-1].copy()
    # node normals (area weighted) and the mid-surface
    nn = np.zeros_like(P0)
    for g in groups:
        c = g["conn"]
        v = np.cross(P0[c[:, 1]] - P0[c[:, 0]], P0[c[:, -1]] - P0[c[:, 0]])
        for j in range(c.shape[1]):
            np.add.at(nn, c[:, j], v)
    nn /= np.maximum(np.linalg.norm(nn, axis=1), 1e-300)[:, None]
    # normal of every face at each of its nodes (a node on a fold belongs to two faces with different normals). Per
    # FACE, not per element group: a curved face meshed with triangles and quadrangles (two groups) otherwise had
    # two normals at their shared nodes and showed as a fold (review 2026-12-24)
    acc_f = {}
    for g in groups:
        c = g["conn"]
        v = np.cross(P0[c[:, 1]] - P0[c[:, 0]], P0[c[:, -1]] - P0[c[:, 0]])
        acc = acc_f.setdefault(g["face"], np.zeros_like(P0))
        for j in range(c.shape[1]):
            np.add.at(acc, c[:, j], v)
    fnorm = [acc_f[g["face"]] for g in groups]         # per group: its face's summed normals at every node
    fnorm_u = list(acc_f.values())                     # one per face (for the fold offsets)
    off = -nn * t / 2
    # on a fold the node moves so that EACH face's plane moves t/2 inward: n_i . d = -t/2 for every face normal n_i
    # (least squares; with one normal this is -n t/2). The averaged normal alone put the corner of a 90 deg bend
    # at 0.707 t/2 instead of t/2 from each face (bench_shells_cad C2, 2026-12-24)
    for k in range(len(P0)):
        ns = [f[k] / np.linalg.norm(f[k]) for f in fnorm_u if np.linalg.norm(f[k]) > 0]
        uniq = []
        for v in ns:
            if all(abs(v @ u) < 0.999 for u in uniq):
                uniq.append(v)
        if len(uniq) > 1:
            A = np.array(uniq)
            off[k] = np.linalg.lstsq(A, -np.full(len(A), t / 2), rcond=None)[0]
    P = P0 + off if job.get("ref", "mid") == "mid" else P0.copy()
    # per face director at its nodes (for solvers whose shell director may jump across a fold: Elmer)
    face_dir = [(f / np.maximum(np.linalg.norm(f, axis=1), 1e-300)[:, None]) for f in fnorm]
    # tributary area of every node (forces spread by it)
    trib = np.zeros(len(P0))
    for g in groups:
        c = g["conn"]
        ar = 0.5 * np.linalg.norm(np.cross(P0[c[:, 1]] - P0[c[:, 0]], P0[c[:, -1]] - P0[c[:, 0]]), axis=1)
        if c.shape[1] == 4:
            ar = ar + 0.5 * np.linalg.norm(np.cross(P0[c[:, 2]] - P0[c[:, 1]], P0[c[:, 3]] - P0[c[:, 1]]), axis=1)
        for j in range(c.shape[1]):
            np.add.at(trib, c[:, j], ar / c.shape[1])
    tol = max(t * 0.25, 1e-6 * size)

    def nodes_on(fs):
        hit = np.zeros(len(P0), bool)
        for f in fs:
            f = int(f)
            if f in faces:
                for g in groups:
                    if g["face"] == f:
                        hit[np.unique(g["conn"])] = True
            else:
                hit |= _face_dist(gmsh, f, P0, X, pos) < tol
        return np.flatnonzero(hit)

    def roller_dof(fs, name):
        tri = []
        for f in fs:
            ets, _e, en = gmsh.model.mesh.getElements(2, int(f))
            for ty, e in zip(ets, en):
                k = {2: 3, 3: 4}.get(int(ty))
                if k:
                    tri.append(X[np.array([pos[int(x)] for x in e]).reshape(-1, k)][:, :3])
        if not tri:
            raise SystemExit("roller face without mesh")
        T = np.concatenate(tri)
        v = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
        v /= np.maximum(np.linalg.norm(v, axis=1), 1e-300)[:, None]
        axis = int(np.argmax(np.abs(v).sum(axis=0)))
        # a roller holds the face's normal direction: on shells only a face square to X, Y or Z can be held that way
        # (holding the dominant axis of an inclined face blocked a sliding direction and let the normal move -
        # review 2026-12-24)
        if np.abs(v[:, axis]).min() < 0.999:
            raise SystemExit(f"Roller {name}: its faces are not all square to the {'XYZ'[axis]} axis - on shells a "
                             "roller needs flat faces normal to X, Y or Z (use Fixed X / Y / Z where that is meant)")
        return axis + 1

    bcs, notes = [], []
    for fx in job.get("fixtures", []):
        ids = nodes_on(fx["faces"])
        if not len(ids):
            raise SystemExit(f"Fixture {fx.get('name') or fx['faces']}: no shell node lies on its faces - pick faces "
                             "that touch the shell faces (an end face or edge face of the sheet)")
        d = [roller_dof(fx["faces"], fx.get("name") or fx["faces"])] if fx["kind"] == "roller" else DOFS[fx["kind"]]
        bcs.append({"nodes": ids.tolist(), "dofs": d})
    forces, pressures = [], []
    grav = [0.0, 0.0, 0.0]
    for ld in job.get("loads", []):
        if ld["kind"] == "gravity":
            dv = np.asarray(ld["direction"], float)
            grav = (dv / np.linalg.norm(dv) * float(ld["value"]) * 1000.0 + np.asarray(grav)).tolist()
            continue
        if ld["kind"] == "force":
            ids = nodes_on(ld["faces"])
            if not len(ids):
                raise SystemExit(f"Force {ld.get('name') or ld['faces']}: no shell node lies on its faces")
            dv = np.asarray(ld["direction"], float)
            dv = dv / np.linalg.norm(dv) * float(ld["value"])
            w = trib[ids] / trib[ids].sum()
            forces += [{"nodes": [int(i)], "F": [*(dv * wi).tolist(), 0.0, 0.0, 0.0]} for i, wi in zip(ids, w)]
            continue
        if ld["kind"] == "pressure":
            for f in ld["faces"]:
                f = int(f)
                hit = False
                if f in faces:            # a shell face loads its own elements only (it also loaded a coplanar
                    for gi, g in enumerate(groups):     # neighbour through the unbounded projection - review 2026-12-24)
                        if g["face"] == f:
                            pressures.append({"group": gi, "p": float(ld["value"])})
                            hit = True
                    continue
                for gi, g in enumerate(groups):
                    c = g["conn"]
                    cen = P0[c].mean(axis=1)
                    dist = _face_dist(gmsh, f, cen, X, pos) if len(cen) else np.zeros(0)
                    near = np.flatnonzero(dist < 1.5 * t)
                    if not len(near):
                        continue
                    q, _ = gmsh.model.getClosestPoint(2, f, cen[near].ravel().tolist())
                    q = np.asarray(q).reshape(-1, 3)
                    nf = []
                    for qi in q:
                        uv = gmsh.model.getParametrization(2, f, qi.tolist())
                        nv = np.asarray(gmsh.model.getNormal(f, uv))
                        out = not any(gmsh.model.isInside(3, v, (qi + eps * nv).tolist()) for v in vols)
                        nf.append(nv if out else -nv)
                    nf = np.array(nf)
                    ne = np.cross(P0[c[near, 1]] - P0[c[near, 0]], P0[c[near, -1]] - P0[c[near, 0]])
                    ne /= np.linalg.norm(ne, axis=1)[:, None]
                    dot = np.einsum("ij,ij->i", nf, ne)
                    # only elements parallel to the face lie under it (a wall square to it near its edge got the
                    # sign of ~0 - review 2026-12-24)
                    s = np.where(np.abs(dot) > 0.9, np.sign(dot), 0.0)
                    for sg in (1.0, -1.0):
                        el = near[s == sg]
                        if len(el):
                            pressures.append({"group": gi, "p": float(ld["value"]) * sg, "elems": el.tolist()})
                            hit = True
                if not hit:
                    raise SystemExit(f"Pressure {ld.get('name') or f}: face {f} is neither a shell face nor a face "
                                     "of the sheet over the shell faces")
            continue
        raise SystemExit(f"Load kind {ld['kind']} is not available on shells")
    gmsh.finalize()
    out = {"nodes": P, "nodes_surface": P0, "normals": nn, "trib": trib,
           "groups": json.dumps([{"face": g["face"], "conn": g["conn"].tolist(),
                                  "dir": face_dir[i][np.unique(g["conn"])].tolist(),
                                  "dir_nodes": np.unique(g["conn"]).tolist()} for i, g in enumerate(groups)]),
           "bcs": json.dumps(bcs), "forces": json.dumps(forces), "pressures": json.dumps(pressures),
           "gravity": np.asarray(grav, float), "t": t, "notes": json.dumps(notes)}
    np.savez(out_path, **out)


def build(geometry, faces, t, size, fixtures, loads, workdir, ref="mid", min_ratio=0.3, curvature=12):
    """Run the CAD shell mesher in a child process -> dict (nodes, groups, bcs, forces, pressures, gravity, ...)."""
    from ...core import runctl
    os.makedirs(workdir, exist_ok=True)
    job = os.path.join(workdir, "shell_mesh_job.json")
    out = os.path.join(workdir, "shell_mesh.npz")
    with open(job, "w", encoding="utf-8") as fh:
        json.dump({"geometry": geometry, "faces": list(faces), "t": t, "size": size, "fixtures": fixtures,
                   "loads": loads, "ref": ref, "min_ratio": min_ratio, "curvature": curvature}, fh)
    if os.path.exists(out):
        os.remove(out)
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    with runctl.stage("meshing"):
        p = runctl.run([sys.executable, "-m", "solverstudio.modules.shells.cad", job, out], capture_output=True,
                       text=True, cwd=root, creationflags=flags, env={**os.environ, "PYTHONPATH": root})
    if p.returncode != 0 or not os.path.exists(out):
        msg = ((p.stderr or "") + (p.stdout or "")).strip().splitlines()
        raise RuntimeError("Shell meshing failed: " + (msg[-1] if msg else "no output"))
    z = np.load(out, allow_pickle=False)
    d = {k: z[k] for k in z.files}
    for k in ("groups", "bcs", "forces", "pressures", "notes"):
        d[k] = json.loads(str(d[k]))
    for g in d["groups"]:
        g["conn"] = np.asarray(g["conn"], int)
    d["t"] = float(d["t"])
    return d


def to_model(d, material, analysis="static", n_modes=6):
    """ShellModel of a CAD shell mesh; material: the study's material dict (E GPa, nu, density kg/m^3)."""
    from .model import ShellModel
    return ShellModel(nodes=d["nodes"], shells=[{"conn": g["conn"], "t": d["t"], "name": f"face {g['face']}",
                                                 **({"dir": g["dir"], "dir_nodes": g["dir_nodes"]} if "dir" in g
                                                    else {})}
                                                for g in d["groups"]],
                      E=float(material["E"]) * 1000.0, nu=float(material["nu"]),
                      rho=float(material.get("density", 7850.0)) * 1e-12, bcs=d["bcs"], forces=d["forces"],
                      pressures=d["pressures"], gravity=d["gravity"].tolist(), analysis=analysis, n_modes=n_modes)


if __name__ == "__main__":
    _child(sys.argv[1], sys.argv[2])
