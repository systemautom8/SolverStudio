"""Run a DEM study on two independent engines from identical initial particles and walls.

Two engine slots, each filled by its Windows-native engine when the Windows solver pack has it, else by its WSL
engine (core/native.py: native whenever installed, WSL only as the fallback; SOLVERSTUDIO_NO_WSL=1 hides WSL):
    slot 1  LAMMPS (official Windows build, 30 Sep 2026 update 1: pair_style granular hertz/material + mindlin +
            damping coeff_restitution, the walls from the STL as fix surface/global - GRANULAR + GRANSURF)
            <- LIGGGHTS 3.8 (WSL)
    slot 2  Kratos DEMApplication 10.4.4 (the pack's Python: DEM_D_Hertz_viscous_Coulomb, walls as RigidFace3D3N)
            <- Yade (WSL)

    write_inputs(study, surf_mesh, workdir)  ->  pos0.npy, rad.npy, walls.stl (open outlets removed), container.npz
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
from .model import DemStudy, DemResult, SOFTEST, impact, initial_particles, mpa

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
    """The container's walls as the engines get them (same CAD face ids as the picking tessellation): flat faces in as few
    triangles as possible (every edge is a place where a ball can touch two of them), round ones in SIDES per circle but
    none smaller than a quarter of the smallest particle. An opening wide enough to flow (four diameters and more) so
    keeps all its sides: 0.5 % less area than the circle. Until 2026-12-25 a 12 mm hole in a 65 mm silo was a heptagon,
    13 % less area and about 23 % less flow (tests/check_dem.py K2, tests/bench_dem_wall.py D4)."""
    from ...core import mesher
    d = study.diameter_mm * (1 - study.size_spread)
    return mesher.run_mesher(study.geometry, "walls", 0.25 * d, 0.3, os.path.join(workdir, "walls_mesh"), curvature=SIDES)


SIDES = 36          # triangle sides per full circle of a round wall


def lowest_point(study: DemStudy, P) -> float:
    """The container's lowest point (m) along the direction against gravity; P: its wall nodes (m)."""
    return float((np.asarray(P, float) @ study.up()).min())


MAX_GB = 4.0        # largest result (positions and velocities of all frames, two engines) that is kept in memory


def refuse(study: DemStudy, height: float):
    """Why this study cannot be run, with what to do instead, or None. height: the container's, along gravity (m)."""
    gb = 2.0 * study.count * (study.frames + 1) * 48.0 / 1e9          # 3 coordinates, 3 speeds, 8 bytes each
    if gb > MAX_GB:
        return (f"{study.count} particles in {study.frames} frames need {gb:.0f} GB of memory. Choose at most "
                f"{int(MAX_GB * 1e9 / 96.0 / study.count) - 1} frames, or fewer particles.")
    deep, need = impact(study, height)
    if deep > SOFTEST:
        # (until 2026-12-25 such a study was started without a word, tests/check_dem.py K9)
        limited = study.contact_E() < study.young * (1 - 1e-9)
        return (f"The contacts are too soft: a particle that falls {height * 1000:.0f} mm would be pressed "
                f"{deep * 100:.0f} % of its radius into the floor and could go through it. "
                + (f"Set the contact stiffness limit to {mpa(need)} or more." if limited else
                   f"This model needs a Young's modulus of {mpa(need)} or more."))
    return None


def write_inputs(study: DemStudy, surf, workdir):
    """surf: the container's surface when the study has no geometry of its own; else the walls come from wall_mesh().
    The start positions are chosen inside the very walls the engines get."""
    os.makedirs(workdir, exist_ok=True)
    z = np.asarray(surf.nodes, float) @ study.up() / 1000.0
    why = refuse(study, float(z.max() - z.min()))
    if why:
        raise ValueError(why)
    from ...core.vtk_safe import off_thread       # VTK inside test: never in a worker thread (deadlock, 2026-12-13)
    wm = wall_mesh(study, workdir) if study.geometry else surf
    if walls_between(wm):
        raise ValueError(f"The container is drawn as {len(wm.bodies)} solids that touch or overlap, and this study "
                         "would put a wall between them. Create the study again from the same file (the solids are "
                         "then joined), or join them in your CAD program.")
    pos, rad = off_thread(start_positions, study, np.asarray(wm.nodes, float), np.asarray(wm.tris))
    np.save(os.path.join(workdir, "pos0.npy"), pos)
    np.save(os.path.join(workdir, "rad.npy"), rad)
    keep = ~np.isin(wm.tri_face, study.outlets)
    tris = wm.tris[keep]
    P = wm.nodes / 1000.0
    np.savez(os.path.join(workdir, "container.npz"), nodes=P, tris=np.asarray(wm.tris), is_open=~keep)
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
    np.save(os.path.join(workdir, "floor.npy"), lowest_point(study, P))
    lo, hi = P.min(0), P.max(0)
    span = hi - lo
    box_lo = lo - 0.05 * span - 2 * rad.max()
    box_hi = hi + 0.05 * span + 2 * rad.max()
    if study.outlets:
        box_lo = box_lo - 0.3 * span * (np.asarray(study.gravity) < 0)       # room to fall out below ...
        box_hi = box_hi + 0.3 * span * (np.asarray(study.gravity) > 0)       # ... whichever way that is
    np.save(os.path.join(workdir, "box.npy"), np.r_[box_lo, box_hi])
    return pos, rad


def walls_between(mesh):
    """The faces that separate two solids which touch or overlap: just outside one solid, yet inside another."""
    bodies = [int(b) for b in getattr(mesh, "bodies", [])]
    if len(bodies) < 2:
        return []
    P, T = np.asarray(mesh.nodes, float), np.asarray(mesh.tris)
    own = {b: np.isin(mesh.tri_face, mesh.face_body[mesh.face_body[:, 1] == b, 0]) for b in bodies}
    q = P[T]
    n = np.cross(q[:, 1] - q[:, 0], q[:, 2] - q[:, 0])
    size = np.sqrt(np.linalg.norm(n, axis=1))
    out = set()
    for b in bodies:
        some = []                                            # the eight largest triangles of every face of this solid
        for f in np.unique(mesh.tri_face[own[b]]):
            j = np.nonzero(mesh.tri_face == f)[0]
            some += list(j[np.argsort(-size[j])[:8]])
        some = np.array(some)
        step = n[some] / np.maximum(size[some], 1e-300)[:, None] ** 2 * size[some, None] * 1e-3
        for side in (1.0, -1.0):
            p = q[some].mean(1) + side * step
            free = ~_odd(P, T[own[b]], p)
            other = np.any([_odd(P, T[own[c]], p) for c in bodies if c != b], axis=0)
            out |= set(int(f) for f in mesh.tri_face[some[free & other]])
    return sorted(out)


def inside(nodes, tris, pos):
    """(F, N) bool: which of the positions (F, N, 3) lie in the closed surface (openings included). NaN: False. VTK
    decides by a few random rays and is wrong once in a great many points; where it says that a particle has left, a
    second count checks it: one wrong point would condemn a good run (judge)."""
    import pyvista as pv
    lo, hi = nodes[np.unique(tris)].min(0), nodes[np.unique(tris)].max(0)
    with np.errstate(invalid="ignore"):
        ok = ((pos >= lo) & (pos <= hi)).all(2)
    pts = pos[ok]
    surf = pv.PolyData(nodes, np.hstack([np.full((len(tris), 1), 3), tris]).ravel())
    sel = np.zeros(len(pts), bool)
    for a in range(0, len(pts), 500000):
        s = pv.PolyData(pts[a:a + 500000]).select_interior_points(surf, check_surface=False)
        sel[a:a + 500000] = s["selected_points"].astype(bool)
    out = np.zeros(ok.shape, bool)
    out[ok] = sel
    unsure = ok & ~out
    while True:
        k = np.argmin(out, axis=0)                               # each particle's first frame outside (0: none)
        i = np.nonzero(unsure[k, np.arange(len(k))])[0]
        k = k[i]
        unsure[k, i] = False
        back = _odd(nodes, tris, pos[k, i])
        if not back.any():
            return out
        out[k[back], i[back]] = True


def _odd(nodes, tris, pts):
    """Which points see the closed surface an odd number of times (= are inside), along two directions that must
    agree."""
    got = np.ones(len(pts), bool)
    a = nodes[tris[:, 0]]
    e1, e2 = nodes[tris[:, 1]] - a, nodes[tris[:, 2]] - a
    for ray in ((0.8230, 0.3911, 0.4120), (-0.2817, 0.6113, -0.7396)):       # (askew: along no edge of a drawn part)
        p = np.cross(ray, e2)
        det = (e1 * p).sum(1)
        with np.errstate(divide="ignore", invalid="ignore"):
            for m in range(0, len(pts), 500):
                j = m + np.nonzero(got[m:m + 500])[0]
                s = pts[j, None] - a[None]
                u = (s * p).sum(2) / det
                q = np.cross(s, e1[None])
                v = (q * ray).sum(2) / det
                t = (q * e2).sum(2) / det
                got[j] = ((u >= 0) & (v >= 0) & (u + v <= 1) & (t > 0)).sum(1) % 2 == 1
    return got


def opening_widths(nodes, tris):
    """Width (4 x area / rim: a circle's diameter, a square's side) of every connected opening made of these
    triangles."""
    if not len(tris):
        return []
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    E = np.sort(np.vstack([tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]]), axis=1)
    n = len(nodes)
    _, lab = connected_components(coo_matrix((np.ones(len(E)), (E[:, 0], E[:, 1])), shape=(n, n)), directed=False)
    U, cnt = np.unique(E, axis=0, return_counts=True)
    rim = U[cnt == 1]
    length = np.linalg.norm(nodes[rim[:, 0]] - nodes[rim[:, 1]], axis=1)
    a, b, c = (nodes[tris[:, i]] for i in range(3))
    area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
    one = lab[tris[:, 0]]
    return [4.0 * area[one == k].sum() / length[lab[rim[:, 0]] == k].sum() for k in np.unique(one)]


def strays(times, pos, vel, within, radii, gravity, nodes, tris_open, speed):
    """How many particles left the container other than through an opening. Closed container: all that are not inside
    any more. With openings: from where a particle is first seen outside its fall is followed back to the plane of every
    opening; one that crosses none of them within its own diameter of the opening broke through a wall. One that was
    gone from the engines' box by the next frame, further than it could get at `speed` (m/s, the fastest fall), did so
    too."""
    left = within[0] & ~within.all(0)
    if not left.any() or not len(tris_open):
        return int(left.sum())
    a, b, c = (nodes[tris_open[:, i]] for i in range(3))
    nrm = np.cross(b - a, c - a)
    nrm /= np.maximum(np.linalg.norm(nrm, axis=1), 1e-300)[:, None]
    g = np.asarray(gravity, float)
    bad = 0
    for i in np.nonzero(left)[0]:
        k = int(np.argmin(within[:, i]))                         # the first frame it is not inside
        dt = times[k] - times[k - 1]
        p, v = pos[k, i], vel[k, i]
        if np.isnan(p[0]):                                       # gone within one frame: can it have come that far?
            d = _to_triangles(pos[k - 1, i], a, b, c).min()
            bad += bool(d > speed * dt + 0.5 * np.linalg.norm(g) * dt ** 2 + 2.0 * radii[i])
            continue
        # back along the fall: p - v s + g s^2 / 2 meets the plane of triangle j at the smallest s >= 0
        A, B, C = 0.5 * nrm @ g, -(nrm @ v), ((p - a) * nrm).sum(1)
        with np.errstate(divide="ignore", invalid="ignore"):
            root = np.sqrt(B * B - 4.0 * A * C)
            s = np.stack([np.where(np.abs(A) > 1e-12, (-B - root) / (2.0 * A), -C / B),
                          np.where(np.abs(A) > 1e-12, (-B + root) / (2.0 * A), -C / B)])
        s = np.where(np.isfinite(s) & (s >= -1e-9) & (s <= 1.5 * dt + 1e-9), s, np.nan)
        hit = False
        for row in s:
            j = np.isfinite(row)
            if j.any():
                q = p - v * row[j, None] + 0.5 * g * row[j, None] ** 2
                hit |= bool((_to_triangles(q, a[j], b[j], c[j], pairs=True) < 2.0 * radii[i]).any())
        bad += not hit
    return bad


def _to_triangles(p, a, b, c, pairs=False):
    """Distance of the point p (or of point j to triangle j: pairs) from triangles a, b, c (n, 3)."""
    p = p if pairs else np.broadcast_to(p, a.shape)
    n = np.cross(b - a, c - a)
    n = n / np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    h = ((p - a) * n).sum(1)
    q = p - h[:, None] * n
    ins = np.ones(len(a), bool)
    d = np.full(len(a), np.inf)
    for u, w in ((a, b), (b, c), (c, a)):
        e = w - u
        ins &= (np.cross(e, q - u) * n).sum(1) >= 0
        t = np.clip(((p - u) * e).sum(1) / np.maximum((e * e).sum(1), 1e-300), 0, 1)
        d = np.minimum(d, np.linalg.norm(p - u - t[:, None] * e, axis=1))
    return np.where(ins, np.abs(h), d)


def judge(res: DemResult, study: DemStudy, workdir):
    """Put into the result which particles are in the container, how wide the openings are and whether any particle went
    through a wall - a closed container that lost one gives no result."""
    f = os.path.join(workdir, "container.npz")
    if not os.path.exists(f):
        return res
    from ...core.vtk_safe import off_thread
    with np.load(f) as z:
        nodes, tris, is_open = z["nodes"], z["tris"], z["is_open"]
    res.inside = off_thread(inside, nodes, tris, res.pos)
    res.opening = min(opening_widths(nodes, tris[is_open]), default=None)
    h = nodes @ study.up()
    g = float(np.linalg.norm(study.gravity))
    fast = float(np.sqrt(2.0 * g * (h.max() - h.min())))
    fast += float(np.nanmax(np.linalg.norm(res.vel[0], axis=1), initial=0.0))
    res.strays = strays(res.times, res.pos, res.vel, res.within(), res.radii, study.gravity, nodes, tris[is_open], fast)
    out0 = int((~res.within()[0]).sum())
    n = res.strays + out0
    if n and (not is_open.any() or n > 0.005 * len(res.radii)):
        # (until 2026-12-25 such particles were only missing from "retained": both engines lose the same ball, and the
        # study was VERIFIED - tests/check_dem.py K6)
        raise RuntimeError(f"{res.engine}: {n} of {len(res.radii)} particles went through the container's walls, so "
                           "this result is not used. Raise the contact stiffness limit (Particles) or look for gaps in "
                           "the container.")
    return res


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
dump d all custom {every} frames.txt id x y z vx vy vz
dump_modify d sort id
run {steps}
"""

YADE = """
import numpy as np, math
from yade import O, utils, ymport
from yade.wrapper import *
pos0 = np.load("pos0.npy"); rad = np.load("rad.npy"); box = np.load("box.npy")
mat = O.materials.append(FrictMat(young={E}, poisson={nu}, density={rho}, frictionAngle=math.atan({mu})))
# for a ball on a facet Yade takes half the ball's radius, as between two equal balls: a contact 1 / sqrt(2) as stiff as on
# a plane (until 2026-12-25: it lasted 14.9 % too long, the force was 12.9 % too low). A wall modulus of E / (sqrt(2) - 1)
# gives exactly Hertz and Mindlin on a plane, in both directions (tests/bench_dem_ref.py R1)
wmat = O.materials.append(FrictMat(young={E} / (math.sqrt(2) - 1), poisson={nu}, density={rho},
                                   frictionAngle=math.atan({muw})))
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
# restitution and friction. Every constant quoted in docs/research_no_wsl.md, section 11 "Granular (DEM)".
# All frames go into one file: one file per frame (until 2026-12-25) took 83 of 147 s for a single ball in 2700 frames.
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
dump d all custom {every} frames.txt id x y z vx vy vz
dump_modify d sort id
thermo {thermo}
run {steps}
"""


def _read_frames(d, N, dt):
    """The frames LIGGGHTS / LAMMPS wrote (frames.txt: id x y z vx vy vz of every particle still in the box) -> steps,
    times, positions, velocities (NaN once a particle has left the box). The file is deleted."""
    import itertools
    S, Ps, Vs = [], [], []
    f = os.path.join(d, "frames.txt")
    with open(f) as fh:
        for line in fh:
            if not line.startswith("ITEM: TIMESTEP"):
                continue
            S.append(int(next(fh)))
            next(fh)                                            # ITEM: NUMBER OF ATOMS
            n = int(next(fh))
            while not next(fh).startswith("ITEM: ATOMS"):       # the box
                pass
            a = np.array(" ".join(itertools.islice(fh, n)).split(), float).reshape(-1, 7)
            p = np.full((N, 3), np.nan)
            v = np.full((N, 3), np.nan)
            idx = a[:, 0].astype(int) - 1
            p[idx], v[idx] = a[:, 1:4], a[:, 4:7]
            Ps.append(p)
            Vs.append(v)
    os.remove(f)
    return S, np.array(S) * dt, np.array(Ps), np.array(Vs)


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


# seconds per particle and time step of runs on record: LAMMPS 0.6 (settling) to 1.0 us (silo), Kratos 6 to 7 us
# (docs/research_no_wsl.md, section 11); 8000 beads in 35,061 steps: LIGGGHTS 74 s, Yade 309 s on 4 cores (dem_threads).
# Good for "minutes or days", no better: a busy PC takes up to twice as long.
COST = {"LAMMPS": 1.0e-6, "LIGGGHTS": 0.3e-6, "Kratos DEM": 7.0e-6, "Yade": 1.1e-6}


def estimate(study: DemStudy, names=None):
    """(time steps, {engine: seconds}) a run will roughly take."""
    steps = int(round(study.end_time / study.timestep()))
    return steps, {e: steps * study.count * COST[e] for e in (engines() if names is None else names)}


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
    fl = os.path.join(workdir, "floor.npy")
    floor = float(np.load(fl)) if os.path.exists(fl) else None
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
        res.floor = floor
        return judge(res, study, workdir)
    # each WSL engine in the distro that has it (found 2026-12-13: Yade was run in the LIGGGHTS distro - None
    # without LIGGGHTS, "yade: command not found" when they live in different distros)
    distro = wsl.distro_for("liggghts" if engine == "LIGGGHTS" else "yade")
    if engine == "LIGGGHTS":
        for f in glob.glob(os.path.join(d, "dump*.txt")) + glob.glob(os.path.join(d, "frames.txt")):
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
    lp = os.path.join(d, "log.txt")
    if os.path.exists(lp):
        os.remove(lp)                       # (an older run's log is not this run's reason)
    r = wsl.run(distro, cmd)
    if "rc=0" not in r.stdout:
        # the command can die before it makes log.txt (no such distro, the folder not reachable): then what WSL said
        # - open(log.txt) raised FileNotFoundError over the real reason (review 2026-12-24)
        txt = (open(lp, errors="replace").read() if os.path.exists(lp) else
               (r.stdout or "") + (r.stderr or ""))
        raise RuntimeError(f"{engine} failed:\n" + txt[-2000:])
    N = len(pos)
    if engine == "LIGGGHTS":
        _, T, Ps, Vs = _read_frames(d, N, dt)
        res = DemResult("LIGGGHTS 3.8", T, Ps, Vs, rad)
    else:
        z = np.load(os.path.join(d, "yade_out.npz"))
        res = DemResult("Yade 2026.1", z["t"], z["p"], z["v"], rad)
    res.seconds = time.time() - t0
    res.threads = nt
    res.floor = floor
    return judge(res, study, workdir)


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
    for f in glob.glob(os.path.join(d, "dump*.txt")) + [os.path.join(d, x) for x in ("frames.txt", "kratos_out.npz")]:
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
        # (its threads only help styles with a /omp twin, which these are not; the program's setting of 4 made them wait
        # for each other in every step - 63 of 147 s for a single ball, 2026-12-25)
        r = native.run([exe, "-in", "in.dem", "-log", "log.txt", "-screen", "none", "-nocite"], cwd=d,
                       extra_env={"OMP_NUM_THREADS": "1"})
        if r.returncode != 0 or not os.path.exists(os.path.join(d, "frames.txt")):
            _fail(engine, d, r, "log.txt")
        S, T, Ps, Vs = _read_frames(d, N, dt)
        if not S or S[-1] != steps:
            _fail(engine, d, r, "log.txt")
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
