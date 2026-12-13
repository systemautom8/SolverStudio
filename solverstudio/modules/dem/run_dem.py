"""Run a DEM study on two independent engines from identical initial particles and walls.

Two engine slots, each filled by its Windows-native engine when the Windows solver pack has it, else by its WSL
engine (core/native.py: native whenever installed, WSL only as the fallback; SOLVERSTUDIO_NO_WSL=1 hides WSL):
    slot 1  LAMMPS (official Windows build, 30 Sep 2026 update 1: pair_style granular hertz/material + mindlin +
            damping coeff_restitution, the walls from the STL as fix surface/global - GRANULAR + GRANSURF)
            <- LIGGGHTS 3.8 (WSL)
    slot 2  Kratos DEMApplication 10.4.4 (the pack's Python: DEM_D_Hertz_viscous_Coulomb, walls as RigidFace3D3N)
            <- Yade (WSL)

    write_inputs(study, surf_mesh, workdir)  ->  particles.npy, walls.stl (open outlets removed)
    engines()                                ->  the engines a study runs on (two when both slots are filled)
    run(engine, study, workdir)              ->  DemResult
"""
from __future__ import annotations

import glob
import json
import os
import time

import numpy as np

from ...core import wsl
from .model import DemStudy, DemResult, initial_particles

WSL_ENGINES = ("LIGGGHTS", "Yade")
NATIVE_ENGINES = ("LAMMPS", "Kratos DEM")
FOLDER = {"LIGGGHTS": "LIGGGHTS", "Yade": "Yade", "LAMMPS": "LAMMPS", "Kratos DEM": "Kratos"}


def lammps_exe():
    """lmp.exe of the Windows solver pack (manifest entry 'lammps', else the pack's lammps\\bin folder), or None."""
    from ...core import native
    p = native.path("lammps")
    if p:
        return p
    r = native.root()
    q = os.path.join(r, "lammps", "bin", "lmp.exe") if r else ""
    return q if q and os.path.isfile(q) else None


def kratos_available():
    """Kratos DEMApplication in the Windows solver pack's Python."""
    from ...core import native
    return native.has("kratos_dem") and native.python() is not None


def engine_available(name):
    """Whether one engine can run on this PC (the WSL ones not while SOLVERSTUDIO_NO_WSL hides WSL)."""
    if name == "LAMMPS":
        return lammps_exe() is not None
    if name == "Kratos DEM":
        return kratos_available()
    if name in WSL_ENGINES:
        return wsl.has(name.lower())
    return False


def engines():
    """The engines a study runs on, one per slot: LAMMPS (else LIGGGHTS in WSL), Kratos DEM (else Yade in WSL)."""
    out = []
    if lammps_exe():
        out.append("LAMMPS")
    elif wsl.has("liggghts"):
        out.append("LIGGGHTS")
    if kratos_available():
        out.append("Kratos DEM")
    elif wsl.has("yade"):
        out.append("Yade")
    return out


def engines_text(names=None):
    """'LAMMPS + Kratos DEM (Windows-native)', 'LIGGGHTS + Yade (WSL)', ... - shown in the workspace."""
    names = engines() if names is None else list(names)
    if not names:
        return "none installed"
    where = ["Windows-native" if n in NATIVE_ENGINES else "WSL" for n in names]
    if len(set(where)) == 1:
        return " + ".join(names) + f" ({where[0]})"
    return " + ".join(f"{n} ({w})" for n, w in zip(names, where))


def surface_poly(mesh):
    import pyvista as pv
    cells = np.hstack([np.full((len(mesh.tris), 1), 3), mesh.tris]).ravel()
    return pv.PolyData(mesh.nodes, cells)


def start_positions(study, nodes, tris):
    """The particles' start positions and radii inside the container surface (nodes mm, triangles)."""
    import types
    return initial_particles(study, surface_poly(types.SimpleNamespace(nodes=nodes, tris=tris)))


def wall_mesh(study: DemStudy, workdir):
    """Coarse wall triangulation (same CAD face ids as the picking tessellation)."""
    from ...core import mesher
    return mesher.run_mesher(study.geometry, "walls", 1.0, 0.3, os.path.join(workdir, "walls_mesh"))


def write_inputs(study: DemStudy, surf, workdir):
    """surf: any triangulation of the container (used for the inside test); walls use wall_mesh()."""
    os.makedirs(workdir, exist_ok=True)
    from ...core.vtk_safe import off_thread       # VTK inside test: never in a worker thread (deadlock, 2026-12-13)
    pos, rad = off_thread(start_positions, study, np.asarray(surf.nodes, float), np.asarray(surf.tris))
    np.save(os.path.join(workdir, "pos0.npy"), pos)
    np.save(os.path.join(workdir, "rad.npy"), rad)
    wm = wall_mesh(study, workdir) if study.geometry else surf
    keep = ~np.isin(wm.tri_face, study.outlets)
    tris = wm.tris[keep]
    P = wm.nodes / 1000.0
    with open(os.path.join(workdir, "walls.stl"), "w") as fh:
        fh.write("solid walls\n")
        for a, b, c in tris:
            n = np.cross(P[b] - P[a], P[c] - P[a])
            n = n / (np.linalg.norm(n) or 1)
            fh.write(f" facet normal {n[0]:.6e} {n[1]:.6e} {n[2]:.6e}\n  outer loop\n")
            for v in (a, b, c):
                fh.write(f"   vertex {P[v, 0]:.9e} {P[v, 1]:.9e} {P[v, 2]:.9e}\n")
            fh.write("  endloop\n endfacet\n")
        fh.write("endsolid walls\n")
    lo, hi = P.min(0), P.max(0)
    span = hi - lo
    box_lo = lo - 0.05 * span - 2 * rad.max()
    box_hi = hi + 0.05 * span + 2 * rad.max()
    if study.outlets:
        box_lo = box_lo - 0.3 * span * (np.asarray(study.gravity) < 0)       # room to fall out below
    np.save(os.path.join(workdir, "box.npy"), np.r_[box_lo, box_hi])
    return pos, rad


LIGGGHTS = """atom_style granular
atom_modify map array
boundary f f f
newton off
communicate single vel yes
units si
read_data data.txt
neighbor {skin} bin
neigh_modify delay 0
thermo_modify lost ignore norm no
fix m1 all property/global youngsModulus peratomtype {E} {E}
fix m2 all property/global poissonsRatio peratomtype {nu} {nu}
fix m3 all property/global coefficientRestitution peratomtypepair 2 {e} {ew} {ew} {ew}
fix m4 all property/global coefficientFriction peratomtypepair 2 {mu} {muw} {muw} {muw}
pair_style gran model hertz tangential history
pair_coeff * *
timestep {dt}
fix cad all mesh/surface file walls.stl type 2
fix walls all wall/gran model hertz tangential history mesh n_meshes 1 meshes cad
fix grav all gravity {g} vector {gx} {gy} {gz}
fix integr all nve/sphere
dump d all custom {every} dump*.txt id x y z vx vy vz
dump_modify d sort id
run {steps}
"""

YADE = """
import numpy as np, math
from yade import O, utils, ymport
from yade.wrapper import *
pos0 = np.load("pos0.npy"); rad = np.load("rad.npy"); box = np.load("box.npy")
mat = O.materials.append(FrictMat(young={E}, poisson={nu}, density={rho}, frictionAngle=math.atan({mu})))
wmat = O.materials.append(FrictMat(young={E}, poisson={nu}, density={rho}, frictionAngle=math.atan({muw})))
O.bodies.append(ymport.stl("walls.stl", material=wmat, wire=True))
ids = [O.bodies.append(utils.sphere(tuple(p), float(r), material=mat)) for p, r in zip(pos0, rad)]
# particle-particle and particle-wall pairs each get their own restitution and friction (by material pair)
pair = lambda pp, pw: MatchMaker(matches=((mat, mat, pp), (mat, wmat, pw), (wmat, wmat, pw)))
O.engines = [ForceResetter(),
             InsertionSortCollider([Bo1_Sphere_Aabb(), Bo1_Facet_Aabb()]),
             InteractionLoop([Ig2_Sphere_Sphere_ScGeom(), Ig2_Facet_Sphere_ScGeom()],
                             [Ip2_FrictMat_FrictMat_MindlinPhys(en=pair({e}, {ew}), es=pair({e}, {ew}),
                                 frictAngle=pair(math.atan({mu}), math.atan({muw})))],
                             [Law2_ScGeom_MindlinPhys_Mindlin()]),
             NewtonIntegrator(damping=0.0, gravity=({gx}*{g}, {gy}*{g}, {gz}*{g}))]
O.dt = {dt}
alive = np.ones(len(ids), bool)
P, V, T = [], [], []
def snap():
    p = np.full((len(ids), 3), np.nan); v = np.full((len(ids), 3), np.nan)
    for k, i in enumerate(ids):
        if alive[k]:
            b = O.bodies[i]
            q = b.state.pos
            if any(q[j] < box[j] or q[j] > box[3 + j] for j in range(3)):
                O.bodies.erase(i); alive[k] = False; continue
            p[k] = (q[0], q[1], q[2]); u = b.state.vel; v[k] = (u[0], u[1], u[2])
    P.append(p); V.append(v); T.append(O.time)
snap()
for s in range({frames}):
    O.run({every}, True)
    snap()
np.savez("yade_out.npz", t=np.array(T), p=np.array(P), v=np.array(V))
"""


# LAMMPS (official Windows build): pair_style granular with the material form of Hertz (F = 4/3 E_eff R_eff^1/2 d^3/2),
# Mindlin no-slip tangential stiffness from the material (k_t NULL -> 8 G_eff a), Coulomb limit mu, damping from the
# restitution (coeff_restitution: eta_n = -2 sqrt(5/6) ln(e) / sqrt(pi^2 + ln(e)^2) sqrt(3/2 k_nd m_eff), the same law as
# LIGGGHTS' hertz model), tangential damping = normal (x_gamma,t 1); the walls are the STL's triangles as global surfaces
# (fix surface/global, GRANSURF; a wall contact is Hertz on a flat surface with R_eff = the particle radius) with their own
# restitution and friction. Every constant quoted in docs/research_no_wsl_dem.md.
LAMMPS = """# SolverStudio granular study - LAMMPS (GRANULAR + GRANSURF)
units si
atom_style sphere
atom_modify map array
boundary f f f
newton off
comm_modify vel yes
read_data data.txt
neighbor {skin} bin
neigh_modify delay 0
thermo_modify lost ignore norm no
pair_style granular
pair_coeff * * hertz/material {E} {e} {nu} tangential mindlin NULL 1.0 {mu} damping coeff_restitution
fix walls all surface/global input stl 1 1 walls.stl model 1 1 granular hertz/material {E} {ew} {nu} tangential mindlin NULL 1.0 {muw} damping coeff_restitution
{gravity}fix integr all nve/sphere
timestep {dt}
dump d all custom {every} dump*.txt id x y z vx vy vz
dump_modify d sort id
thermo {thermo}
run {steps}
"""


def _read_dumps(d, N, dt):
    """LIGGGHTS / LAMMPS custom dumps dump<step>.txt (id x y z vx vy vz) -> times, positions, velocities (NaN once a
    particle has left the box)."""
    files = sorted(glob.glob(os.path.join(d, "dump*.txt")), key=lambda f: int(os.path.basename(f)[4:-4]))
    T, Ps, Vs = [], [], []
    for f in files:
        step = int(os.path.basename(f)[4:-4])
        p = np.full((N, 3), np.nan)
        v = np.full((N, 3), np.nan)
        lines = open(f).read().split("ITEM: ATOMS")[1].splitlines()[1:]
        a = np.array([[float(x) for x in l.split()] for l in lines if l.strip()]).reshape(-1, 7)
        if len(a):
            idx = a[:, 0].astype(int) - 1
            p[idx], v[idx] = a[:, 1:4], a[:, 4:7]
        T.append(step * dt)
        Ps.append(p)
        Vs.append(v)
    return np.array(T), np.array(Ps), np.array(Vs)


YADE_THREADS_FROM = 1000    # beads; Yade gets several OpenMP threads from here (measured 2026-12-10, dem_threads)


def dem_threads(n_particles, engine="Yade", cores=None):
    """Cores for one DEM run, from tests/perf_dem_threads.py (bead box settle, 2026-12-10; the settled bed the same
    within 0.35 % on any core count):
      Yade (OpenMP threads)     1000 beads 11.9 -> 9.5 s on 4 cores (1.26x); 2000 beads 49.5 -> 20.9 s (2.37x);
                                8000 beads 1186 -> 744 s on 2 (1.60x) -> 309 s on 4 (3.83x)
      LIGGGHTS (MPI processes)  8000 beads 74 s on 1, 120 s on 2, 114 s on 4 - slower: stays on one core
    Up to 4: the other engine runs at the same time and Run All may run two studies side by side.
    Windows-native engines (2026-12-11): LAMMPS' Windows build has no MPI (one process); Kratos DEM's OpenMP threads made
    it slower (400 beads settling, 26,291 steps: 71 s on 1 thread, 78 s on 2; free fall 13 s on 1, 51 s on 4) - both run
    on one core."""
    if engine != "Yade" or n_particles < YADE_THREADS_FROM:
        return 1
    cores = cores or (os.cpu_count() or 2)
    return int(max(1, min(4, cores // 4)))


def run(engine, study: DemStudy, workdir, threads=None):
    """threads: cores for this engine (LIGGGHTS: MPI processes, Yade / Kratos DEM: OpenMP threads, LAMMPS: one - its
    Windows build has no MPI); None = dem_threads()."""
    t0 = time.time()
    if engine not in FOLDER:
        raise ValueError(f"unknown DEM engine {engine!r}")
    d = os.path.join(workdir, FOLDER[engine])
    os.makedirs(d, exist_ok=True)
    for f in ("pos0.npy", "rad.npy", "box.npy", "walls.stl"):
        with open(os.path.join(workdir, f), "rb") as a, open(os.path.join(d, f), "wb") as b:
            b.write(a.read())
    pos = np.load(os.path.join(d, "pos0.npy"))
    rad = np.load(os.path.join(d, "rad.npy"))
    box = np.load(os.path.join(d, "box.npy"))
    dt = study.timestep()
    steps = int(round(study.end_time / dt))
    every = max(1, steps // max(study.frames, 1))
    frames = steps // every
    g = float(np.linalg.norm(study.gravity))
    gd = np.asarray(study.gravity, float) / (g or 1)
    E = study.contact_E()
    nt = int(threads) if threads else dem_threads(len(pos), engine)
    if engine in NATIVE_ENGINES:
        res = _run_native(engine, study, d, pos, rad, box, dt, every, frames, g, gd, E, nt)
        res.seconds = time.time() - t0
        res.threads = nt
        return res
    # each WSL engine in the distro that has it (found 2026-12-13: Yade was run in the LIGGGHTS distro - None
    # without LIGGGHTS, "yade: command not found" when they live in different distros)
    distro = wsl.distro_for("liggghts" if engine == "LIGGGHTS" else "yade")
    if engine == "LIGGGHTS":
        for f in glob.glob(os.path.join(d, "dump*.txt")):
            os.remove(f)
        with open(os.path.join(d, "data.txt"), "w") as fh:
            fh.write(f"LIGGGHTS data\n\n{len(pos)} atoms\n2 atom types\n\n"     # type 2 = the walls
                     f"{box[0]:.9e} {box[3]:.9e} xlo xhi\n{box[1]:.9e} {box[4]:.9e} ylo yhi\n"
                     f"{box[2]:.9e} {box[5]:.9e} zlo zhi\n\nAtoms\n\n")
            for i, (p, r) in enumerate(zip(pos, rad)):
                fh.write(f"{i + 1} 1 {2 * r:.9e} {study.density:.6e} {p[0]:.9e} {p[1]:.9e} {p[2]:.9e}\n")
        with open(os.path.join(d, "in.dem"), "w") as fh:
            fh.write(LIGGGHTS.format(skin=rad.max(), E=E, nu=study.poisson, e=study.restitution, mu=study.friction,
                                     ew=study.e_wall(), muw=study.mu_wall(),
                                     dt=dt, g=g, gx=gd[0], gy=gd[1], gz=gd[2], every=every, steps=frames * every))
        # several cores = MPI processes on a split box (WSL runs as root: OpenMPI must be told that is fine)
        mpi = "" if nt == 1 else (f"OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1 "
                                  f"mpirun -np {nt} --oversubscribe ")
        cmd = f"cd {wsl.q(d)} && OMP_NUM_THREADS=1 {mpi}liggghts -in in.dem > log.txt 2>&1; echo rc=$?"
    else:
        with open(os.path.join(d, "run.py"), "w") as fh:
            fh.write(YADE.format(E=E, nu=study.poisson, rho=study.density, mu=study.friction, e=study.restitution,
                                 ew=study.e_wall(), muw=study.mu_wall(),
                                 dt=dt, g=g, gx=gd[0], gy=gd[1], gz=gd[2], every=every, frames=frames))
        cmd = f"cd {wsl.q(d)} && yade -n -j {nt} -x run.py > log.txt 2>&1; echo rc=$?"
    r = wsl.run(distro, cmd)
    if "rc=0" not in r.stdout:
        raise RuntimeError(f"{engine} failed:\n" + open(os.path.join(d, "log.txt"), errors="replace").read()[-2000:])
    N = len(pos)
    if engine == "LIGGGHTS":
        T, Ps, Vs = _read_dumps(d, N, dt)
        res = DemResult("LIGGGHTS 3.8", T, Ps, Vs, rad)
    else:
        z = np.load(os.path.join(d, "yade_out.npz"))
        res = DemResult("Yade 2026.1", z["t"], z["p"], z["v"], rad)
    res.seconds = time.time() - t0
    res.threads = nt
    return res


def _fail(engine, d, r, log):
    txt = ""
    p = os.path.join(d, log)
    if os.path.exists(p):
        txt = open(p, errors="replace").read()[-2000:]
    raise RuntimeError(f"{engine} failed (exit code {r.returncode}):\n" + (txt or (r.stdout + r.stderr)[-2000:]))


def _run_native(engine, study, d, pos, rad, box, dt, every, frames, g, gd, E, nt):
    """LAMMPS (lmp.exe of the pack) or Kratos DEM (the pack's Python) on the inputs copied into folder d."""
    from ...core import native
    N = len(pos)
    for f in glob.glob(os.path.join(d, "dump*.txt")) + [os.path.join(d, "kratos_out.npz")]:
        if os.path.exists(f):
            os.remove(f)
    if engine == "LAMMPS":
        exe = lammps_exe()
        if not exe:
            raise RuntimeError("LAMMPS is not in the Windows solver pack")
        with open(os.path.join(d, "data.txt"), "w") as fh:
            fh.write(f"LAMMPS data file (SolverStudio granular study)\n\n{N} atoms\n1 atom types\n\n"
                     f"{box[0]:.9e} {box[3]:.9e} xlo xhi\n{box[1]:.9e} {box[4]:.9e} ylo yhi\n"
                     f"{box[2]:.9e} {box[5]:.9e} zlo zhi\n\nAtoms # sphere\n\n")
            for i, (p, r) in enumerate(zip(pos, rad)):
                fh.write(f"{i + 1} 1 {2 * r:.9e} {study.density:.6e} {p[0]:.9e} {p[1]:.9e} {p[2]:.9e}\n")
        grav = (f"fix grav all gravity {float(g)!r} vector {float(gd[0])!r} {float(gd[1])!r} {float(gd[2])!r}\n"
                if g > 0 else "")
        steps = frames * every
        with open(os.path.join(d, "in.dem"), "w") as fh:
            fh.write(LAMMPS.format(skin=rad.max(), E=E, nu=study.poisson, e=study.restitution, mu=study.friction,
                                   ew=study.e_wall(), muw=study.mu_wall(), dt=dt, gravity=grav, every=every,
                                   steps=steps, thermo=max(steps // 20, 1)))
        r = native.run([exe, "-in", "in.dem", "-log", "log.txt", "-screen", "none", "-nocite"], cwd=d)
        if r.returncode != 0 or not os.path.exists(os.path.join(d, f"dump{steps}.txt")):
            _fail(engine, d, r, "log.txt")
        T, Ps, Vs = _read_dumps(d, N, dt)
        ver = native.version("lammps") or "30Sep2026"
        return DemResult(f"LAMMPS {ver.split('_')[0]}", T, Ps, Vs, rad)
    # Kratos DEM: the script runs in the pack's Python, the job is the study's numbers
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "kratos_dem.py")
    job = {"E": E, "nu": study.poisson, "rho": study.density, "e": study.restitution, "mu": study.friction,
           "ew": study.e_wall(), "muw": study.mu_wall(), "dt": dt, "g": [float(x) for x in g * gd],
           "every": every, "steps": frames * every, "threads": nt}
    with open(os.path.join(d, "job.json"), "w") as fh:
        json.dump(job, fh)
    r = native.run_python(script, ["job.json"], cwd=d, extra_env={"OMP_NUM_THREADS": nt})
    with open(os.path.join(d, "log.txt"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write((r.stdout or "") + (r.stderr or ""))
    if r.returncode != 0 or not os.path.exists(os.path.join(d, "kratos_out.npz")):
        _fail(engine, d, r, "log.txt")
    z = np.load(os.path.join(d, "kratos_out.npz"))
    return DemResult(f"Kratos DEM {native.version('kratos_dem') or '10.4'}", z["t"], z["p"], z["v"], rad)
