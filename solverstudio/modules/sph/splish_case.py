"""SPlisHSPlasH (pySPlisHSPlasH 3.0.0, divergence-free SPH) free-surface case - runs in the Windows solver pack's
Python (Python 3.13 environment, see solverstudio/core/native.py):

    python splish_case.py job.json [settle]   (job: see sph/core.run_splishsplash; settle: the rest phase only)

The tank of the study as a static wall (SPlisHSPlasH volume maps, Bender et al. 2019), the water column as a fluid
block of particles 2r = dx apart, gravity -9.81 m/s^2, and SPlisHSPlasH's own 2-D mode ("sim2D"). Pressure solver:
DFSPH (Bender & Koschier 2015/2017: a constant-density solver plus a divergence-free solver) - an incompressible
method, unlike the weakly compressible engines it is compared with. Viscosity: SPlisHSPlasH's standard (Morris /
Monaghan Laplacian) viscosity with water's kinematic viscosity. Every value and its source: docs/research_no_wsl.md,
section 9.

Start: SPlisHSPlasH's walls need the particles 3 radii away at the start (closer, the column blows apart), which leaves
the column hanging a radius off the floor and the walls. So the column first comes to rest in a closed box 3 radii
around it (a second SPlisHSPlasH run, `settle`, 1.2 s with extra viscosity), and the dam break starts from those
positions at rest - as the experiment's column stood behind its gate.

Output: <outdir>/frames.npz with t (s) and x / y (m) of the fluid particles per frame (object arrays), as the PySPH
case writes it. pysplishsplash is imported only inside main(): this file is also compiled and imported (without
running) by the program's own Python, which does not have it.
"""
import json
import os
import sys

import numpy as np

NU_WATER = 1.0035e-6        # m^2/s, kinematic viscosity of water at 20 degC (docs/research_no_wsl.md, section 9)


def scene(job, obj_path):
    """The SPlisHSPlasH scene (JSON) of the study: tank walls from obj_path, the water block, the solver settings."""
    dx, L, H = float(job["dx"]), float(job["tank_l"]), float(job["tank_h"])
    r = dx / 2.0
    x0, w, h = float(job["block_x0"]), float(job["block_w"]), float(job["block_h"])
    hb = 1.5 * H                                  # the side walls go on above the tank (its top is open)
    # volume-map grid: ~6 particle radii per cell (SPlisHSPlasH's own 2-D dam break: 7.5 at r = 0.025)
    res = [max(int(round((L + 1.0) / (6 * r))), 30), max(int(round((hb + 1.0) / (6 * r))), 30), 2]
    # the particles: (w / dx) x (h / dx) on a dx grid; SPlisHSPlasH's volume-map walls need a gap of 3 radii at the
    # start (its own scenes start the fluid there; 1 and 2 radii blow the column apart in the first steps - tried
    # 2026-12-11), so a block on the floor / against a side wall is moved one spacing away from it
    sl = dx if x0 < 1.5 * dx else 0.0
    sr = dx if x0 + w > L - 1.5 * dx else 0.0
    nx = max(int(round((w - (sl if sl and sr else 0.0)) / dx)), 1)
    xs = x0 + r + (sl if not sr else (dx if sl else -dx))
    nz = max(int(round(h / dx)), 1)
    zs = r + dx
    fb_start = [xs - dx, zs - dx, -0.5]                       # SPlisHSPlasH fills start + dx + k dx, k < steps,
    fb_end = [xs + nx * dx, zs + nz * dx, 0.5]                # steps = round((end - start) / dx) - 1
    return {
        "Configuration": {
            "pause": False, "sim2D": True, "particleRadius": r, "simulationMethod": 4,
            "gravitation": [0.0, -9.81, 0.0], "cflMethod": 1, "cflFactor": 0.5,
            "cflMaxTimeStepSize": min(0.001, float(job["out_dt"])), "boundaryHandlingMethod": 2,
            "stopAt": float(job["tf"]), "enableVTKExport": False, "enablePartioExport": False,
            "DFSPH": {"minIterations": 2, "maxIterations": 200, "maxError": 0.05, "maxIterationsV": 200,
                      "maxErrorV": 0.1, "enableDivergenceSolver": True},
        },
        "Materials": [{"id": "Fluid", "density0": 1000, "viscosityMethod": 1,
                       "Standard viscosity": {"viscosity": NU_WATER, "viscosityBoundary": 0.0}}],
        "RigidBodies": [{"geometryFile": obj_path.replace("\\", "/"), "translation": [0, 0, 0], "scale": [1, 1, 1],
                         "rotationAxis": [1, 0, 0], "rotationAngle": 0, "isDynamic": False, "isWall": True,
                         "mapInvert": True, "mapThickness": 0.0, "mapResolution": res}],
        "FluidBlocks": [{"denseMode": 0, "start": fb_start, "end": fb_end, "translation": [0, 0, 0],
                         "scale": [1, 1, 1]}],
    }


def write_box(path, a, b, c, hb):
    """Closed box x a..b, y c..hb, z -0.5..0.5 (OBJ, outward normals); mapInvert keeps the fluid inside."""
    v = [(a, c, -0.5), (b, c, -0.5), (b, hb, -0.5), (a, hb, -0.5), (a, c, 0.5), (b, c, 0.5), (b, hb, 0.5), (a, hb, 0.5)]
    f = [(1, 3, 2), (1, 4, 3), (5, 6, 7), (5, 7, 8), (1, 2, 6), (1, 6, 5), (2, 3, 7), (2, 7, 6), (3, 4, 8), (3, 8, 7),
         (4, 1, 5), (4, 5, 8)]
    with open(path, "w", encoding="ascii") as fh:
        for p in v:
            fh.write("v %.9g %.9g %.9g\n" % p)
        for t in f:
            fh.write("f %d %d %d\n" % t)


# the column comes to rest behind a gate first: 1.2 s with viscosity 0.05 m^2/s leaves a mean speed of 0.009 m/s (99 %
# of the particles below 0.034 m/s) at 0.05 m spacing; 0.4 s with 0.02 left 0.06 m/s (2026-12-11)
SETTLE_T = 1.2             # s
SETTLE_NU = 0.05           # m^2/s, during the rest phase only


def _overrides(s, job):
    for k, v in (job.get("_splish") or {}).items():      # experiments only: "Configuration.cflFactor": 0.5 ...
        _root, *path, last = ["root"] + k.split(".")
        d = s
        for p in path:
            d = d[int(p)] if isinstance(d, list) else d[p]
        d[last] = v
    return s


def _positions(sph):
    fm = sph.Simulation.getCurrent().getFluidModel(0)
    n = fm.numActiveParticles()
    return np.array(fm.getFieldBuffer("position"), copy=True)[:n, :2].astype(float)


def settle(job, out):
    """The water column held on all sides (a closed box 3 radii around its particles, as the walls are in the run)
    until it is at rest on SPlisHSPlasH's walls; writes settled.npy (x, y of every particle)."""
    import pysplishsplash as sph
    dx = float(job["dx"])
    r = dx / 2.0
    s = _overrides(scene(job, "-"), job)
    b0, b1 = s["FluidBlocks"][0]["start"], s["FluidBlocks"][0]["end"]
    xl, xr = b0[0] + dx - 3 * r, b1[0] - dx + 3 * r         # first / last particle -/+ 3 radii
    yl, yt = b0[1] + dx - 3 * r, b1[1] + 10 * dx
    obj = os.path.join(out, "gate.obj")
    write_box(obj, xl, xr, yl, yt)
    rb = s["RigidBodies"][0]
    rb["geometryFile"] = obj.replace("\\", "/")
    rb["mapResolution"] = [max(int(round((xr - xl + 1.0) / (6 * r))), 30), max(int(round((yt - yl + 1.0) / (6 * r))), 30),
                           2]
    s["Materials"][0]["Standard viscosity"]["viscosity"] = SETTLE_NU
    s["Configuration"]["stopAt"] = SETTLE_T
    sc = os.path.join(out, "settle.json")
    json.dump(s, open(sc, "w", encoding="utf-8"), indent=1)
    base = sph.Exec.SimulatorBase()
    base.init(sceneFile=sc, useGui=False, stopAt=SETTLE_T, outputDir=out, initialPause=False, useCache=False)
    last = {}

    def cb():
        if float(sph.TimeManager.getCurrent().getTime()) >= SETTLE_T - 1e-6:
            fm = sph.Simulation.getCurrent().getFluidModel(0)
            n = fm.numActiveParticles()
            v = np.sqrt((np.array(fm.getFieldBuffer("velocity"), copy=True)[:n, :2] ** 2).sum(1))
            last["p"] = _positions(sph)
            last["v"] = (float(v.mean()), float(np.percentile(v, 99)), float(v.max()))

    base.addTimeStepCB(cb)
    base.run()
    np.save(os.path.join(out, "settled.npy"), last["p"])
    print(f"settled {len(last['p'])} particles in {SETTLE_T:g} s, speed left: mean {last['v'][0]:.3g}, 99 % below "
          f"{last['v'][1]:.3g}, largest {last['v'][2]:.3g} m/s", flush=True)
    sys.stdout.flush()
    os._exit(0)


def main(job_path, mode="run"):
    import subprocess
    import time
    import pysplishsplash as sph
    job = json.load(open(job_path, encoding="utf-8"))
    out = job["outdir"]
    os.makedirs(out, exist_ok=True)
    if mode == "settle":
        settle(job, out)
    t0 = time.time()
    st_path = os.path.join(out, "settled.npy")
    if os.path.exists(st_path):
        os.remove(st_path)
    r = subprocess.run([sys.executable, "-E", "-s", os.path.abspath(__file__), job_path, "settle"], capture_output=True,
                       text=True, errors="replace")
    print((r.stdout or "").strip().splitlines()[-1] if (r.stdout or "").strip() else "", flush=True)
    if r.returncode != 0 or not os.path.exists(st_path):
        raise SystemExit("SPlisHSPlasH: the column could not be brought to rest:\n" + ((r.stdout or "") +
                                                                                     (r.stderr or ""))[-1500:])
    P0 = np.load(st_path)
    obj = os.path.join(out, "tank.obj")
    write_box(obj, 0.0, float(job["tank_l"]), 0.0, 1.5 * float(job["tank_h"]))
    sc = os.path.join(out, "scene.json")
    json.dump(_overrides(scene(job, obj), job), open(sc, "w", encoding="utf-8"), indent=1)
    tf, dto = float(job["tf"]), float(job["out_dt"])
    base = sph.Exec.SimulatorBase()
    base.init(sceneFile=sc, useGui=False, stopAt=tf, outputDir=out, initialPause=False, useCache=False)
    base.initSimulation()
    fm = sph.Simulation.getCurrent().getFluidModel(0)
    n = fm.numActiveParticles()
    if n != len(P0):
        raise SystemExit(f"SPlisHSPlasH: {n} particles in the run, {len(P0)} at rest")
    pos = np.asarray(fm.getFieldBuffer("position"))
    pos[:n, 0] = P0[:, 0]                             # the gate opens: start from the column at rest
    pos[:n, 1] = P0[:, 1]
    ts, xs, ys, state = [0.0], [P0[:, 0].copy()], [P0[:, 1].copy()], {"next": dto}

    def cb():
        t = float(sph.TimeManager.getCurrent().getTime())
        if t >= state["next"] - 1e-7 * dto:
            p = _positions(sph)
            ts.append(t)
            xs.append(p[:, 0])
            ys.append(p[:, 1])
            while state["next"] <= t + 1e-7 * dto:
                state["next"] += dto

    base.addTimeStepCB(cb)
    base.runSimulation()
    o = np.empty(len(xs), object)
    o2 = np.empty(len(ys), object)
    o[:], o2[:] = xs, ys
    # under a temporary name, then renamed: a run killed while writing left a frames.npz cut short that the next run
    # took for a finished one (review 2026-12-24)
    tmp = os.path.join(out, "frames.part.npz")
    np.savez(tmp, t=np.array(ts), x=o, y=o2, n_fluid=len(xs[0]) if xs else 0)
    os.replace(tmp, os.path.join(out, "frames.npz"))
    print(f"frames {len(ts)}, fluid particles {len(xs[0]) if xs else 0}, last t {ts[-1] if ts else 0:.4f} s, "
          f"{time.time() - t0:.1f} s", flush=True)
    sys.stdout.flush()
    os._exit(0)          # leave without SPlisHSPlasH's teardown (touching its model after run() can crash)


if __name__ == "__main__":
    main(*sys.argv[1:3])
