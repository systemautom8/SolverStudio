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
    return np.unique(face_tri6(mesh, faces).ravel())


def tri_area_normal(P, tris):
    """Area-weighted outward normals (corner triangles), (K,3); outward because mesher orients them."""
    if getattr(mesh, "is_hex", False):
        return mesh.face_all_nodes(faces)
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
    p = runctl.run([sys.executable, "-m", module, job], capture_output=True, text=True, cwd=workdir,
                   creationflags=flags, timeout=timeout, env={**os.environ, "PYTHONPATH": root})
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
