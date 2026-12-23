"""Mesh helpers shared by the structural solver adapters (geometry only - each adapter applies
loads and solves with its own code, so the cross-check stays independent)."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import time
from dataclasses import asdict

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


def tri_area_normal(P, tris):
    """Area-weighted outward normals (corner triangles), (K,3); outward because mesher orients them."""
    a, b, c = P[tris[:, 0]], P[tris[:, 1]], P[tris[:, 2]]
    return 0.5 * np.cross(b - a, c - a)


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
    for k in ("disp", "vm", "peeq", "ceeq", "reaction", "temp", "frames", "hist_u", "liquid", "liquid_frames"):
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
    st = StructStudy(**{k: v for k, v in d.items() if k not in ("fixtures", "loads")})
    st.fixtures = [Fixture(**f) for f in d["fixtures"]]
    st.loads = [Load(**l) for l in d["loads"]]
    return st, MeshData(job["mesh"]), job["out"]
