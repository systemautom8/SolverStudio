"""Mesh helpers shared by the structural solver adapters (geometry only - each adapter applies
loads and solves with its own code, so the cross-check stays independent)."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from dataclasses import asdict, fields

import numpy as np

from ...core.mesher import MeshData, TET10_EDGES


def face_tri6(mesh: MeshData, faces) -> np.ndarray:
    """(K,6) surface triangles of the faces: corners a,b,c then mid-nodes ab, bc, ca (quadratic mesh),
    or (K,3) for a linear mesh."""
    tris = mesh.face_tris(faces)
    if not mesh.quadratic:
        return tris
    edge_mid = {}
    for k, (a, b) in enumerate(TET10_EDGES):
        c0, c1, m = mesh.tets[:, a], mesh.tets[:, b], mesh.tets[:, 4 + k]
        for x, y, z in zip(c0, c1, m):
            edge_mid[(min(x, y), max(x, y))] = z
    out = np.zeros((len(tris), 6), np.int64)
    for i, (a, b, c) in enumerate(tris):
        out[i] = (a, b, c, edge_mid[(min(a, b), max(a, b))], edge_mid[(min(b, c), max(b, c))],
                  edge_mid[(min(c, a), max(c, a))])
    return out


def face_node_ids(mesh: MeshData, faces) -> np.ndarray:
    if getattr(mesh, "is_hex", False):          # hexahedral mesh: no triangles, every node of the boundary quads
        return mesh.face_all_nodes(faces)
    return np.unique(face_tri6(mesh, faces).ravel())


def face_corner_tris(mesh: MeshData, faces) -> np.ndarray:
    """(K,3) corner triangles of the faces; a hexahedral mesh's boundary quads are split in two."""
    if getattr(mesh, "is_hex", False):
        q = mesh.face_quads(faces)[:, :4]
        return np.concatenate([q[:, [0, 1, 2]], q[:, [0, 2, 3]]])
    return mesh.face_tris(faces)[:, :3]


def roller_axis(mesh: MeshData, faces, strict=True, tol=0.999):
    """The global axis (0/1/2) normal to a roller face. The faces must be flat (every triangle's normal within
    ~2.6 deg of the mean) and normal to an axis; a curved face whose summed normal happens to lie on an axis (a
    half-cylinder bore) is NOT a roller on that axis. strict: raise SystemExit otherwise; else return None."""
    P = mesh.nodes
    t = face_corner_tris(mesh, faces)
    nv = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])
    ok = len(t) > 0
    ax = 0
    if ok:
        # the direction from the area-weighted normal tensor (sign-free): two opposite parallel faces (a slab held on
        # both sides) or triangles of the picking tessellation that are not oriented count as one direction
        # (found 2026-12-13: a summed normal refused them, or cancelled to nothing)
        a = np.linalg.norm(nv, axis=1)
        each = nv / np.maximum(a, 1e-300)[:, None]
        Mn = np.einsum("i,ij,ik->jk", a, each, each)
        w_, V_ = np.linalg.eigh(Mn)
        u = V_[:, -1]
        ax = int(np.argmax(np.abs(u)))
        ok = abs(u[ax]) > tol and float(np.abs(each @ u).min()) > 0.999
    if ok:
        return ax
    if strict:
        raise SystemExit("Roller fixtures are supported on flat axis-aligned faces only")
    return None


def joined_parts(mesh: MeshData, cut=()) -> list:
    """Sets of bodies that hang together because they share a face, except over the faces in `cut` (a connection set to
    Contact or Free: the mesh is opened there)."""
    fb = np.asarray(mesh.face_body).reshape(-1, 2)
    piece = {int(b): {int(b)} for b in fb[:, 1]}
    face, times = np.unique(fb[:, 0], return_counts=True)      # a face between two bodies is listed for both
    for f in face[times > 1]:
        if int(f) not in cut:
            joined = set().union(*(piece[int(b)] for b in fb[fb[:, 0] == f, 1]))
            piece.update({b: joined for b in joined})
    return list({id(p): p for p in piece.values()}.values())


def rigid_rows(x, along, c, size) -> np.ndarray:
    """What the rigid motions of a part (3 shifts, 3 turns about c in units of 1 / size) move the points x (n, 3) along
    the directions `along` (n, 3): one row per point, scaled by 1 / sqrt(n)."""
    return np.hstack([along, np.cross((x - c) / size, along)]) / np.sqrt(max(len(x), 1))


def rigid_parts(st, mesh: MeshData) -> list:
    """The pieces of the model that move on their own, and what the fixtures hold of each: [(bodies, centre, size, rows)],
    rows = rigid_rows of every held point and direction."""
    P, fb = np.asarray(mesh.nodes, float), np.asarray(mesh.face_body).reshape(-1, 2)
    cut = {int(c["face"]) for c in (getattr(st, "connections", None) or []) if c.get("type", "bonded") != "bonded"}
    out = []
    for bodies in joined_parts(mesh, cut):
        mine = {int(f) for f, b in fb if int(b) in bodies}
        x = P[np.unique(mesh.face_tris(mine))]
        c, size = x.mean(axis=0), float(np.ptp(x, axis=0).max()) or 1.0
        rows = [np.zeros((1, 6))]
        for fx in st.fixtures:
            fs = mine & {int(f) for f in fx.faces}
            if not fs or fx.kind not in ("fixed", "roller", "fix_x", "fix_y", "fix_z"):
                continue
            axes = range(3) if fx.kind == "fixed" else [roller_axis(mesh, fx.faces) if fx.kind == "roller" else
                                                        "xyz".index(fx.kind[-1])]
            x = P[np.unique(mesh.face_tris(fs))]
            rows += [rigid_rows(x, np.tile(np.eye(3)[a], (len(x), 1)), c, size) for a in axes]
        out.append((bodies, c, size, np.concatenate(rows)))
    return out


def _ways(M) -> list:
    """The rigid motions spanned by the columns of M (3 shifts, 3 turns), in words."""
    def reach(rows, target):
        y = np.linalg.lstsq(M[rows], target, rcond=1e-8)[0]
        return np.linalg.norm(M[rows] @ y - target) < 1e-6
    how = [f"slide along {'XYZ'[a]}" for a in range(3) if reach(slice(0, 6), np.eye(6)[a])]
    if not how:                                                # a shift along no axis: two rollers at an angle ...
        _u, s, Vt = np.linalg.svd(M[3:])
        T = M[:3] @ Vt[int((s > 1e-8).sum()):].T
        u, s, _v = np.linalg.svd(T) if T.size else (None, np.zeros(1), None)
        if (s > 1e-6).sum() == 1:
            how = ["slide along (" + ", ".join(f"{v:.2g}" for v in u[:, 0]) + ")"]
    how += [f"turn about {'XYZ'[k]}" for k in range(3) if reach(slice(3, 6), np.eye(3)[k])]      # any axis along X, Y, Z
    return how or ["move as a whole"]


def free_motions(st, mesh: MeshData, touching=()) -> list:
    """The ways in which parts can still move as a whole with the study's fixtures: [(bodies, ["slide along X", "turn
    about Z", ...])], [] when all are held. Parts that share a face are one piece, unless that connection is Contact or
    Free. A solver does not notice by itself: it answers with a movement of 1e3 to 1e11 mm (found 2026-12-25: this
    program's own creep benchmark had held a bar in Z only since 2026-12-10, and compared nothing but Z).
    touching: parts that rest on each other, [(body, body, points, normals, sticks)]: they cannot move against each other
    along the normals, and with friction (sticks) not at all. (The null space against the stiffness matrix's own:
    tests/bench_before_run.py B1.)"""
    parts = rigid_parts(st, mesh)
    at = {b: i for i, p in enumerate(parts) for b in p[0]}
    group = [{i} for i in range(len(parts))]                   # parts that rest on each other are looked at together
    for a, b, *_ in touching:
        both = group[at[a]] | group[at[b]]
        for i in both:
            group[i] = both
    out = []
    for g in {id(s): sorted(s) for s in group}.values():
        rows = [np.hstack([parts[i][3] if i == j else np.zeros((len(parts[i][3]), 6)) for j in g]) for i in g]
        for a, b, x, n, sticks in touching:
            if at[a] in g and at[a] != at[b] and len(x):
                for along in ([np.tile(e, (len(x), 1)) for e in np.eye(3)] if sticks else [n]):
                    rows.append(np.hstack([(1 if j == at[a] else -1) * rigid_rows(x, along, *parts[j][1:3])
                                           if j in (at[a], at[b]) else np.zeros((len(x), 6)) for j in g]))
        R = np.concatenate(rows)
        w, V = np.linalg.eigh(R.T @ R)
        N = V[:, w <= 1e-12]                                   # the motions that nothing holds
        for k, i in enumerate(g):
            M = N[6 * k:6 * k + 6]
            if M.size and np.linalg.norm(M) > 1e-6:
                out.append((sorted(parts[i][0]), _ways(M)))
    return out


def tri_area_normal(P, tris):
    """Area-weighted outward normals (corner triangles), (K,3); outward because mesher orients them."""
    a, b, c = P[tris[:, 0]], P[tris[:, 1]], P[tris[:, 2]]
    return 0.5 * np.cross(b - a, c - a)


def throughput(flows) -> float:
    """Heat (current, charge) through the held faces from their net flows (+ = into the body, every adapter): what
    enters through them or, when none takes heat in - every held face a sink (a flux load in, one face held at a
    temperature) - what leaves through them; fenicsx_wsl._throughput is its self-contained twin. The entering sum
    alone read 0 W there (review 2026-12-24: 10 W in on one face, the other held at 20 degC). Not max(in, out): with a
    flux between a hot and a cold held face the heat entering at the hot face is meant (tests/bench_elmer.py E10)."""
    p = sum(x for x in flows if x > 0)
    n = -sum(x for x in flows if x < 0)
    return float(p if p > 1e-9 * max(p, n) else n)          # (an entering flow at round-off level is none)


def run_child(module: str, study, mesh_path: str, workdir: str, timeout=None, log=None):
    """Run an adapter in a child process: python -m <module> job.json -> result.npz."""
    from .model import StructResult
    os.makedirs(workdir, exist_ok=True)
    job = os.path.join(workdir, "job.json")
    out = os.path.join(workdir, "result.npz")
    with open(job, "w", encoding="utf-8") as fh:
        json.dump({"study": asdict(study), "mesh": mesh_path, "out": out}, fh)
    if os.path.exists(out):
        os.remove(out)
    t0 = time.time()
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    from ...core import runctl              # the run's process: Stop ends its tree, the watchdog reads its output
    env = {**os.environ, "PYTHONPATH": root}
    if module.endswith(".run_kratos"):
        # one thread: Kratos took a thread per logical processor and they mostly waited on each other. Three 60 s
        # studies at once: 68-69 s on 1 thread, 113-171 s without a limit; same results to 5e-14 (2026-12-23)
        env["OMP_NUM_THREADS"] = "1"
    p = runctl.run([sys.executable, "-m", module, job], capture_output=True, text=True, cwd=workdir,
                   creationflags=flags, timeout=timeout, env=env)
    with open(os.path.join(workdir, "solver.log"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write(p.stdout + "\n" + p.stderr)
    if log:
        log(p.stdout[-3000:])
    if p.returncode != 0 or not os.path.exists(out):
        tail = (p.stderr or p.stdout).strip().splitlines()[-15:]
        raise RuntimeError(f"{module.split('.')[-1]} failed:\n" + "\n".join(tail))
    z = np.load(out, allow_pickle=True)
    r = StructResult(solver=str(z["solver"]), nodes=z["nodes"])
    for k in ("disp", "vm", "vm0", "peeq", "ceeq", "reaction", "temp", "frames", "hist_u", "liquid", "liquid_frames"):
        if k in z.files:
            setattr(r, k, z[k])
    for k in ("freqs", "factors", "pprobe", "charges", "times", "hist_t"):
        if k in z.files:
            setattr(r, k, [float(x) for x in z[k]])
    if "modes" in z.files:
        r.modes = list(z["modes"])
    if "heat" in z.files:
        r.heat = float(z["heat"])
    if "volt" in z.files:                               # two-way coupled study (multiphysics.py)
        r.volt = z["volt"]
    for k in ("joule_w", "current_a"):
        if k in z.files:
            setattr(r, k, float(z[k]))
    if "coupling" in z.files:                           # a JSON text: history, converged, message
        r.coupling = json.loads(str(z["coupling"]))
    if "notes" in z.files:
        r.notes = [str(x) for x in z["notes"]]
    from .harmonic import RESULT_KEYS
    hk = [k for k in z.files if k in RESULT_KEYS]
    if hk:                                              # harmonic response (complex arrays, no pickles)
        r.harm = {k: np.asarray(z[k]) for k in hk}
    from .spectrum import SOLVER_KEYS
    sk = [k for k in z.files if k in SOLVER_KEYS]
    if sk:                                              # response spectrum: the solver's own modal data
        r.shock = {k: np.asarray(z[k]) for k in sk}
    r.seconds = time.time() - t0
    return r


def load_job(path):
    from ...core.mesher import MeshData
    from .model import StructStudy, Fixture, Load
    with open(path, encoding="utf-8") as fh:
        job = json.load(fh)
    d = job["study"]
    # the study's own fields only: a wrapper hands its solver script extra private keys in the job it rewrites (_dyn_t,
    # _probe, _C, _sy, _cellmat, ...), and loading such a job again raised TypeError (review 2026-12-24: dynamics or
    # melting with per-body materials, a body material left in an orthotropic / nonlinear / harmonic / shock study)
    own = {f.name for f in fields(StructStudy)} - {"fixtures", "loads"}
    st = StructStudy(**{k: v for k, v in d.items() if k in own})
    st.fixtures = [Fixture(**f) for f in d["fixtures"]]
    st.loads = [Load(**l) for l in d["loads"]]
    return st, MeshData(job["mesh"]), job["out"]
