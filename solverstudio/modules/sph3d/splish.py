"""The program side of the SPlisHSPlasH engine (splish3d.py runs in the solver pack's Python)."""
from __future__ import annotations

import json
import os
import shutil

import numpy as np

from . import geom
from .model import Sph3dStudy
from .splish3d import to_engine

LABEL = "SPlisHSPlasH 3.0"


def available():
    from ...core import native
    return native.python() is not None and native.has("splishsplash")


def run(st: Sph3dStudy, tess, wd, log=None):
    from ...core import native
    if not available():
        raise RuntimeError("SPlisHSPlasH is not installed (Help > Install the Windows solver pack).")
    out = os.path.join(wd, "splish")
    shutil.rmtree(out, ignore_errors=True)
    os.makedirs(out)
    P = np.asarray(tess.nodes, float) * 1e-3
    bodies, fluid_objs = [], []
    for b in tess.bodies:
        r = st.role(b)
        if r.role == "ignore":
            continue
        T = geom.body_tris(tess, b)
        f = os.path.join(out, f"body_{int(b)}.obj")
        geom.write_obj(f, T, to_engine)
        if r.role == "fluid":
            fluid_objs.append(f)
            continue
        d = dict(st.bodies.get(str(b)) or {}, tag=int(b), role=r.role, obj=f, density=r.density,
                 motion=r.motion, velocity=r.velocity, rpm=r.rpm, axis_point=r.axis_point, axis_dir=r.axis_dir,
                 amplitude=r.amplitude, frequency=r.frequency, direction=r.direction)
        if r.role == "moving":
            d["c0"] = (geom.mass_props(T, 1000.0)[1]).tolist()
        bodies.append(d)
    E = to_engine(P)                                  # (the y-up turn swaps an axis's sign: min / max after it)
    job = {"outdir": out, "dp": st.dp * 1e-3, "lo": E.min(0).tolist(), "hi": E.max(0).tolist(),
           "t_end": st.t_end, "out_dt": st.out_dt, "bodies": bodies, "fluid_objs": fluid_objs}
    jp = os.path.join(out, "job.json")
    json.dump(job, open(jp, "w", encoding="utf-8"))
    import time
    t0 = time.time()
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "splish3d.py")
    r = native.run_python(script, [jp], cwd=out)
    open(os.path.join(out, "run.log"), "w", encoding="utf-8", errors="replace").write((r.stdout or "") + (r.stderr or ""))
    fz = os.path.join(out, "frames.npz")
    if r.returncode != 0 or not os.path.exists(fz):
        tail = ((r.stdout or "") + (r.stderr or "")).strip().splitlines()[-6:]
        raise RuntimeError("SPlisHSPlasH failed: " + " | ".join(tail))
    z = np.load(fz, allow_pickle=True)
    poses = {}
    for tag in z["tags"]:
        tag = int(tag)
        if st.role(tag).role not in ("floating", "moving"):
            continue
        Rs, cs = np.asarray(z[f"R_{tag}"]), np.asarray(z[f"c_{tag}"])
        # the engine's position is the body's own origin moved: pose of the CAD = R x + (c - R c0)
        if st.role(tag).role == "moving":        # an animated body: the engine holds the turn and the displacement
            poses[tag] = (Rs, cs * 1e3)          # of the model's origin themselves (pose of the CAD = R x + c)
            continue
        c0 = cs[0]
        Rrel = np.einsum("nij,kj->nik", Rs, Rs[0])                    # R(t) R(0)^T: the turn since the start
        poses[tag] = (Rrel, (cs - np.einsum("nij,j->ni", Rrel, c0)) * 1e3)
    return dict(engine=LABEL, device="processor", gpu=False, seconds=time.time() - t0, t=np.asarray(z["t"]),
                fluid=list(z["fluid"]), poses=poses, n_fluid=int(len(z["fluid"][0])) if len(z["fluid"]) else 0)
