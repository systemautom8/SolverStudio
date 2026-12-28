"""SPlisHSPlasH 3.0 engine of the 3-D free-surface study (divergence-free SPH; dynamic bodies by its position-based
rigid-body solver). Runs in the Windows solver pack's Python:

    python splish3d.py job.json        job: written by splish_run() below; out: <outdir>/frames.npz

SPlisHSPlasH has y up: the model's (x, y, z) are (x, z, -y) here. Walls and bodies: volume maps (Bender et al. 2019).
The water: the program's own start particles (particles.py). Floating bodies: SPlisHSPlasH's PBD rigid
bodies with the density given (mass and inertia from the same closed mesh). Moving bodies: animated, their position set
before every step from the motion given. Imported only inside main(): the program's own Python compiles this file
without pysplishsplash."""
import json
import math
import os
import sys

import numpy as np


def to_engine(X):
    X = np.asarray(X, float)
    return np.stack([X[..., 0], X[..., 2], -X[..., 1]], axis=-1)


def from_engine(Y):
    Y = np.asarray(Y, float)
    return np.stack([Y[..., 0], -Y[..., 2], Y[..., 1]], axis=-1)


DEBUG = os.environ.get("SPLISH_DEBUG") == "1"
M_TO = np.array([[1.0, 0, 0], [0, 0, 1.0], [0, -1.0, 0]])        # model -> engine (to_engine as a matrix)


def motion_at(m, t):
    """(R (model axes), displacement (m)) of an animated body at time t (the same motions as DualSPHysics)."""
    if m["motion"] == "translate":
        return np.eye(3), np.asarray(m["velocity"], float) * t
    if m["motion"] == "oscillate":
        e = np.asarray(m["direction"], float)
        e = e / np.linalg.norm(e)
        return np.eye(3), e * float(m["amplitude"]) * 1e-3 * math.sin(2 * math.pi * float(m["frequency"]) * t)
    a = np.asarray(m["axis_dir"], float)
    a = a / np.linalg.norm(a)
    th = 2 * math.pi * float(m["rpm"]) / 60.0 * t
    K = np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])
    R = np.eye(3) + math.sin(th) * K + (1 - math.cos(th)) * K @ K
    p = np.asarray(m["axis_point"], float) * 1e-3
    return R, p - R @ p


# Where the wall of a volume map lies against the CAD surface, x the particle spacing: this far inside it. A flat map with
# its wall on the surface holds the first layer of water 1.2 spacings away instead of the 0.5 that a layer of particles
# takes: that is where the density of a full block of water reaches 1000 kg/m3 (kernel sum over the block's half space
# plus the map's share, Bender et al. 2019 eqs. as coded in SPlisHSPlasH 3.0). Until 2026-12-25 it was 0: every solid was
# 0.7 spacings too big for the water, and a box that floats 50 mm deep came to rest at 31 mm at 10 mm spacing.
MAP_THICKNESS = -0.7


def main(job_path):
    import time
    import pysplishsplash as sph
    job = json.load(open(job_path, encoding="utf-8"))
    out = job["outdir"]
    r = float(job["dp"]) / 2.0
    lo, hi = np.asarray(job["lo"], float), np.asarray(job["hi"], float)
    rigid = []
    for b in job["bodies"]:
        res = [int(max(20, min(160, s / (3 * r)))) for s in (hi - lo)]
        e = {"id": int(b["tag"]), "geometryFile": b["obj"].replace("\\", "/"), "translation": [0, 0, 0],
             "scale": [1, 1, 1], "isWall": b["role"] == "wall", "mapInvert": False,
             "mapThickness": MAP_THICKNESS * 2 * r,
             "mapResolution": res, "isDynamic": b["role"] == "floating",
             "isAnimated": b["role"] == "moving"}
        if b["role"] == "floating":
            e["density"] = float(b["density"])
        rigid.append(e)
    # the water, handed over as a point file (Houdini ASCII geometry, read by SPlisHSPlasH's Partio reader)
    W = np.load(job["water"])
    wf = os.path.join(out, "water.geo")
    with open(wf, "w") as fh:
        # (with an explicit zero velocity: without the attribute the reader left the velocities undefined - NaN at once)
        fh.write(f"PGEOMETRY V5\nNPoints {len(W)} NPrims 0\nNPointGroups 0 NPrimGroups 0\n"
                 "NPointAttrib 1 NVertexAttrib 0 NPrimAttrib 0 NAttrib 0\nPointAttrib\nv 3 vector 0 0 0\n")
        fh.write("".join(f"{a:.9g} {b:.9g} {c:.9g} 1 (0 0 0)\n" for a, b, c in W))
        fh.write("beginExtra\nendExtra\n")
    fluids = [{"id": "Fluid", "particleFile": wf.replace("\\", "/"), "translation": [0, 0, 0], "scale": [1, 1, 1]}]
    sc = {"Configuration": {"pause": False, "particleRadius": r, "simulationMethod": 4, "gravitation": [0, -9.81, 0],
                            "cflMethod": 1, "cflFactor": 0.5, "cflMaxTimeStepSize": min(0.005, float(job["out_dt"])),
                            "boundaryHandlingMethod": 2, "stopAt": float(job["t_end"]), "enableVTKExport": False,
                            "enablePartioExport": False,
                            "DFSPH": {"maxError": 0.05, "maxErrorV": 0.1, "enableDivergenceSolver": True}},
          "Materials": [{"id": "Fluid", "density0": 1000, "viscosityMethod": 1,
                         "Standard viscosity": {"viscosity": 1.0035e-6}}],
          "RigidBodies": rigid, "FluidModels": fluids}
    if any(b["role"] == "floating" for b in job["bodies"]):
        sc["Simulation"] = {"contactTolerance": 0.0, "contactStiffnessRigidBody": 1.0,
                            "contactStiffnessParticleRigidBody": 100.0}
    scf = os.path.join(out, "scene.json")
    json.dump(sc, open(scf, "w", encoding="utf-8"), indent=1)
    base = sph.Exec.SimulatorBase()
    base.init(sceneFile=scf, useGui=False, stopAt=float(job["t_end"]), outputDir=out, initialPause=False,
              useCache=False)
    base.initSimulation()
    fm = sph.Simulation.getCurrent().getFluidModel(0)
    if fm.numActiveParticles() != len(W):
        raise SystemExit(f"SPlisHSPlasH read {fm.numActiveParticles()} water particles, {len(W)} were written")
    dto = float(job["out_dt"])
    frames = {"t": [], "fluid": [], "R": {}, "c": {}}
    state = {"next": 0.0, "rb": None}
    moving = {int(b["tag"]): b for b in job["bodies"] if b["role"] == "moving"}

    def bodies():
        if state["rb"] is None:
            s = sph.Simulation.getCurrent()
            state["rb"] = {}
            for i in range(s.numberOfBoundaryModels()):
                rb = s.getBoundaryModel(i).getRigidBodyObject()
                state["rb"][i] = rb
        return state["rb"]
    tags = [int(b["tag"]) for b in job["bodies"]]

    def cb():
        t = float(sph.TimeManager.getCurrent().getTime())
        if DEBUG:
            print("cb", t, flush=True)
        rbs = bodies()
        dt = float(sph.TimeManager.getCurrent().getTimeStepSize())
        if t >= state["next"] - 1e-7 * dto:
            fm = sph.Simulation.getCurrent().getFluidModel(0)
            n = fm.numActiveParticles()
            frames["t"].append(t)
            frames["fluid"].append(from_engine(np.asarray(fm.getFieldBuffer("position"))[:n].copy()).astype(np.float32))
            for i, tag in enumerate(tags):
                if i in rbs:
                    if DEBUG and len(frames["t"]) <= 2:
                        rb = rbs[i]
                        print("body", i, tag, type(rb).__name__, "pos", np.round(np.asarray(rb.getPosition()), 5),
                              "wpos", np.round(np.asarray(rb.getWorldSpacePosition()), 5),
                              "rot", np.round(np.asarray(rb.getRotation()), 4).tolist(),
                              "wrot", np.round(np.asarray(rb.getWorldSpaceRotation()), 4).tolist(), flush=True)
                    # getPosition / getRotation: the centre of mass and the orientation of the body's inertia axes (a
                    # unit quaternion x, y, z, w); the world-space accessors of this binding gave no pose (2026-12-22)
                    frames["c"].setdefault(tag, []).append(from_engine(np.asarray(rbs[i].getPosition(), float)))
                    Rw = quat_matrix(np.asarray(rbs[i].getRotation(), float))
                    frames["R"].setdefault(tag, []).append(M_TO.T @ Rw @ M_TO)
            while state["next"] <= t + 1e-7 * dto:
                state["next"] += dto
        # (after the frame is kept: the bodies above are as they are at t, the pose below is the next step's)
        for i, tag in enumerate(tags):
            if tag in moving and i in rbs:                 # the next step's pose and velocity of an animated body
                # an animated body is a static one to SPlisHSPlasH: its position is the displacement of its own
                # origin (the model's origin, the mesh is in model coordinates) - not its centre of mass. Setting the
                # centre threw the paddle of bench F2 55 mm into the water and blew it apart (2026-12-22).
                R1, d1 = motion_at(moving[tag], t + dt)
                R0, d0 = motion_at(moving[tag], t)
                rb = rbs[i]
                rb.setPosition(to_engine(d1).tolist())
                rb.setVelocity(to_engine((d1 - d0) / max(dt, 1e-12)).tolist())
                if moving[tag]["motion"] == "rotate":
                    a = np.asarray(moving[tag]["axis_dir"], float)
                    w = a / np.linalg.norm(a) * 2 * math.pi * float(moving[tag]["rpm"]) / 60.0
                    rb.setAngularVelocity(to_engine(w).tolist())
                Re = M_TO @ R1 @ M_TO.T
                q = _quat(Re)
                rb.setRotation(q)
                if "qorder" not in state:                  # the binding's order, read back once: x, y, z, w or w first
                    back = quat_matrix(np.asarray(rb.getRotation(), float))
                    state["qorder"] = "xyzw" if np.abs(back - Re).max() < 1e-6 else "?"
                    if state["qorder"] == "?":
                        raise SystemExit("SPlisHSPlasH: a body's rotation read back differs from the one set")
                    print("animated body: rotation order", state["qorder"], "position",
                          np.round(np.asarray(rb.getPosition(), float), 6).tolist(), flush=True)
                rb.updateMeshTransformation()
    t0 = time.time()
    base.addTimeStepCB(cb)
    base.runSimulation()
    fl = np.empty(len(frames["fluid"]), object)
    fl[:] = frames["fluid"]
    np.savez(os.path.join(out, "frames.npz"), t=np.array(frames["t"]), fluid=fl,
             tags=np.array(sorted(frames["c"]), int),
             **{f"c_{k}": np.array(v) for k, v in frames["c"].items()},
             **{f"R_{k}": np.array(v) for k, v in frames["R"].items()})
    print(f"SPlisHSPlasH: {len(frames['t'])} frames, {len(frames['fluid'][0]) if frames['fluid'] else 0} fluid "
          f"particles, {time.time() - t0:.1f} s", flush=True)
    sys.stdout.flush()
    os._exit(0)


def quat_matrix(q):
    """Rotation matrix of a unit quaternion given as (x, y, z, w) - Eigen's coefficient order."""
    x, y, z, w = (float(v) for v in q)
    return np.array([[1 - 2 * (y * y + z * z), 2 * (x * y - z * w), 2 * (x * z + y * w)],
                     [2 * (x * y + z * w), 1 - 2 * (x * x + z * z), 2 * (y * z - x * w)],
                     [2 * (x * z - y * w), 2 * (y * z + x * w), 1 - 2 * (x * x + y * y)]])


def _quat(R):
    """Unit quaternion (x, y, z, w) of a rotation matrix - the order getRotation gives."""
    w = math.sqrt(max(0.0, 1 + R[0, 0] + R[1, 1] + R[2, 2])) / 2
    x = math.copysign(math.sqrt(max(0.0, 1 + R[0, 0] - R[1, 1] - R[2, 2])) / 2, R[2, 1] - R[1, 2])
    y = math.copysign(math.sqrt(max(0.0, 1 - R[0, 0] + R[1, 1] - R[2, 2])) / 2, R[0, 2] - R[2, 0])
    z = math.copysign(math.sqrt(max(0.0, 1 - R[0, 0] - R[1, 1] + R[2, 2])) / 2, R[1, 0] - R[0, 1])
    return [x, y, z, w]


if __name__ == "__main__":
    main(sys.argv[1])
