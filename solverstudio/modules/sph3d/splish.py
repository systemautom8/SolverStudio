"""The program side of the SPlisHSPlasH engine (splish3d.py runs in the solver pack's Python)."""
from __future__ import annotations

import json
import os
import shutil

import numpy as np

from . import geom, particles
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
    # a file another program holds open survives the delete: then os.makedirs(out) raised FileExistsError (review
    # 2026-12-24). The run overwrites what it writes (and fails if it cannot), so a leftover is only reported.
    left = [os.path.relpath(os.path.join(p, f), out) for p, _d, fs in os.walk(out) for f in fs]
    if left and log:
        log(f"  SPlisHSPlasH: {len(left)} file(s) of the last run could not be deleted (open in another program?): "
            + ", ".join(left[:5]) + (" ..." if len(left) > 5 else ""))
    os.makedirs(out, exist_ok=True)
    P = np.asarray(tess.nodes, float) * 1e-3
    W = particles.fill(st, tess)[0]
    if not len(W):
        raise RuntimeError("no water particle fits into the water body: use a smaller particle spacing (Settings)")
    water = os.path.join(out, "water.npy")
    np.save(water, to_engine(W * 1e-3))
    bodies = []
    for b in tess.bodies:
        r = st.role(b)
        if r.role not in ("wall", "moving", "floating"):
            continue
        T = geom.body_tris(tess, b)
        f = os.path.join(out, f"body_{int(b)}.obj")
        geom.write_obj(f, T, to_engine)
        d = dict(st.bodies.get(str(b)) or {}, tag=int(b), role=r.role, obj=f, density=r.density,
                 motion=r.motion, velocity=r.velocity, rpm=r.rpm, axis_point=r.axis_point, axis_dir=r.axis_dir,
                 amplitude=r.amplitude, frequency=r.frequency, direction=r.direction)
        if r.role == "floating":
            # SPlisHSPlasH works the mass out itself, density x volume of the triangles: so that it comes to the mass of
            # the CAD body, the density makes up for what the facets of a round face leave out
            d["density"] = float(geom.solid(tess, b, float(r.density))[0] / (geom.signed_volume(T) * 1e-9))
        bodies.append(d)
    E = to_engine(P)                                  # (the y-up turn swaps an axis's sign: min / max after it)
    job = {"outdir": out, "dp": st.dp * 1e-3, "lo": E.min(0).tolist(), "hi": E.max(0).tolist(),
           "t_end": st.t_end, "out_dt": st.out_dt, "bodies": bodies, "water": water}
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
    with np.load(fz, allow_pickle=True) as z:
        poses = {}
        for tag in z["tags"]:
            tag = int(tag)
            if st.role(tag).role not in ("floating", "moving"):
                continue
            Rs, cs = np.asarray(z[f"R_{tag}"]), np.asarray(z[f"c_{tag}"])
            # the engine's position is the body's own origin moved: pose of the CAD = R x + (c - R c0)
            if st.role(tag).role == "moving":    # an animated body: the engine holds the turn and the displacement
                poses[tag] = (Rs, cs * 1e3)      # of the model's origin themselves (pose of the CAD = R x + c)
                continue
            c0 = cs[0]
            Rrel = np.einsum("nij,kj->nik", Rs, Rs[0])                    # R(t) R(0)^T: the turn since the start
            poses[tag] = (Rrel, (cs - np.einsum("nij,j->ni", Rrel, c0)) * 1e3)
        tt, fluid = np.asarray(z["t"]), list(z["fluid"])
    # the frames are read (the results are held in memory; a reopened study runs again): delete them, as the
    # DualSPHysics side deletes its particle files - every fluid particle of every frame, 0.6 GB for bench F2 at 5 mm
    # (review 2026-12-24). run.log and the inputs stay.
    os.remove(fz)
    return dict(engine=LABEL, device="processor", gpu=False, seconds=time.time() - t0, t=tt,
                fluid=fluid, poses=poses, n_fluid=int(len(fluid[0])) if len(fluid) else 0)
