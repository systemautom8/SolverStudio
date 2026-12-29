"""Write an OpenFOAM 13 case (incompressibleFluid, steady SIMPLE) for a Study.

Mesh: blockMesh background + snappyHexMesh on STL surfaces exported from the CAD
tessellation (one STL per boundary group, so every boundary condition becomes its own
patch). Internal flow keeps the cells inside the fluid body; external flow keeps the
cells in a wind-tunnel box outside the part.

Units: geometry is mm in FlowStudio and m in the case. incompressibleFluid uses
kinematic pressure p/rho, so pressures are divided by density on the way in and
multiplied on the way out (results.py).
"""
from __future__ import annotations

import math
import os
import shutil

import numpy as np

from . import checks, fluids
from .geometry import MeshData
from .model import Study

HEADER = """/*--------------------------------*- C++ -*----------------------------------*\\
  Written by FlowStudio for OpenFOAM 13
\\*---------------------------------------------------------------------------*/
FoamFile
{{
    format      ascii;
    class       {cls};
    object      {obj};
}}
"""
NCROSS_INTERNAL = {1: 5, 2: 7, 3: 10, 4: 14, 5: 20, 6: 28, 7: 40}     # cells across the hydraulic diameter
NCROSS_EXTERNAL = {1: 8, 2: 12, 3: 16, 4: 24, 5: 32, 6: 48, 7: 64}    # cells across the part (frontal size)
MAX_CELLS = 4_000_000


class CaseError(Exception):
    pass


def _v(x):
    return "(" + " ".join(f"{float(c):.9g}" for c in x) + ")"


def _write(path, cls, obj, body):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write(HEADER.format(cls=cls, obj=obj) + body.strip() + "\n")


# ---------------------------------------------------------------- geometry analysis
def surface_polydata(surf: MeshData, faces=None):
    import pyvista as pv
    tris = surf.tris if faces is None else surf.tris[np.isin(surf.tri_face, list(faces))]
    cells = np.hstack([np.full((len(tris), 1), 3), tris]).ravel()
    return pv.PolyData(surf.nodes, cells).clean()


def closed_volume_area(surf: MeshData):
    """Volume (mm^3) and area (mm^2) of the closed body surface. With every edge used once in each direction (a
    closed, consistently oriented triangulation - the mesher's surfaces) by the divergence theorem in numpy, else
    with VTK's re-oriented normals as before - in a child process when called from a worker thread (VTK there
    deadlocked the window, 2026-12-13; prepare() runs in one)."""
    P = np.asarray(surf.nodes, float)
    T = np.asarray(surf.tris, np.int64)[:, :3]
    a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    area = float(0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1).sum())
    e = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    fwd = {(int(i), int(j)) for i, j in e}
    if len(fwd) == len(e) and all((j, i) in fwd for i, j in fwd):
        return abs(float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum()) / 6.0), area
    from solverstudio.core.vtk_safe import off_thread
    return off_thread(_volume_area_vtk, P, T)


def _volume_area_vtk(P, T):
    import types
    pd = surface_polydata(types.SimpleNamespace(nodes=P, tris=T))
    pd = pd.compute_normals(auto_orient_normals=True, consistent_normals=True, split_vertices=False)
    return float(abs(pd.volume)), float(pd.area)


def interior_point(surf: MeshData, rng=None):
    """A point well inside the closed body (largest distance to the surface among samples), mm."""
    rng = rng if rng is not None else np.random.default_rng(1)     # a fresh generator per call: the same point
    # every time (a default-argument generator kept its state between calls - 2026-12-13)
    lo, hi = surf.nodes.min(0), surf.nodes.max(0)
    pts = lo + (hi - lo) * rng.random((6000, 3))
    sel, d = _inside_distance(surf.nodes, surf.tris, pts)
    inside = pts[sel]
    if not len(inside):
        raise CaseError("Could not find a point inside the fluid body. Is the body a closed solid?")
    return inside[int(np.argmax(d))], float(d.max())


def _inside_distance_here(nodes, tris, pts):
    """(which points lie inside the closed surface, |distance| of those to it) - VTK's filters."""
    import pyvista as pv
    cells = np.hstack([np.full((len(tris), 1), 3), tris]).ravel()
    pd = pv.PolyData(np.asarray(nodes), cells).clean()          # = surface_polydata(surf)
    sel = pv.PolyData(pts).select_interior_points(pd, check_surface=False)["selected_points"].astype(bool)
    if not sel.any():
        return sel, np.zeros(0)
    return sel, np.abs(pv.PolyData(pts[sel]).compute_implicit_distance(pd)["implicit_distance"])


def _inside_distance(nodes, tris, pts):
    """_inside_distance_here, in a child process when called from a worker thread: VTK's filters hold Python's
    interpreter lock for their whole run (seconds on a fine surface), and the window froze while a Flow run was being
    prepared (tests/gui_abuse_all.py: 2.2 and 2.8 s). Same points, same filters: the same answer."""
    import threading
    if threading.current_thread() is threading.main_thread():
        return _inside_distance_here(nodes, tris, pts)
    import subprocess
    import sys
    import tempfile
    try:
        from solverstudio.core import runctl
        _run = runctl.run                     # inside a run: Stop ends the child too
    except ImportError:
        _run = subprocess.run
    d = tempfile.mkdtemp(prefix="flowstudio_inside_")
    try:
        job, out = os.path.join(d, "job.npz"), os.path.join(d, "out.npz")
        np.savez(job, nodes=np.asarray(nodes, float), tris=np.asarray(tris), pts=np.asarray(pts, float))
        p = _run([sys.executable, "-m", "flowstudio.case", job, out], capture_output=True, text=True,
                 cwd=os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                 creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
        if p.returncode != 0 or not os.path.exists(out):
            return _inside_distance_here(nodes, tris, pts)        # the child could not run: here, as before
        with np.load(out) as z:
            return z["sel"].astype(bool), np.asarray(z["d"], float)
    finally:
        shutil.rmtree(d, ignore_errors=True)


def _inside_child(job, out):
    """Child process of _inside_distance: python -m flowstudio.case job.npz out.npz"""
    with np.load(job) as z:
        sel, d = _inside_distance_here(z["nodes"], z["tris"], z["pts"])
    np.savez(out, sel=sel, d=d)


def face_area(surf: MeshData, faces) -> float:
    return float(sum(surf.face_area([f]) for f in faces))


def opening_areas(surf: MeshData, faces) -> list[float]:
    """Areas (mm^2) of the separate openings among `faces`: faces that share a node form one opening (a round inlet
    split into two CAD faces), faces apart are two (one condition on both inlets of a manifold)."""
    groups = []
    for f in (int(x) for x in faces):
        nodes = set(np.unique(surf.tris[surf.tri_face == f]).tolist())
        hit = [g for g in groups if g[1] & nodes]
        groups = [g for g in groups if not any(g is h for h in hit)] + [
            ([f] + [x for g in hit for x in g[0]], nodes.union(*[g[1] for g in hit]))]
    return [face_area(surf, g[0]) for g in groups]


def _is_inside(P, T, x) -> bool:
    """Point x lies inside the closed surface: a ray from it crosses the triangles an odd number of times (two of three rays,
    should one of them pass exactly through an edge)."""
    a, b, c = (P[T[:, i]] - x for i in range(3))
    bc, ca, ab = np.cross(b, c), np.cross(c, a), np.cross(a, b)
    votes = 0
    for d in ((0.4387, 0.3816, 0.8135), (-0.7655, 0.1869, 0.6157), (0.2760, -0.9598, -0.0513)):
        u, v, w = bc @ d, ca @ d, ab @ d
        hit = ((u > 0) & (v > 0) & (w > 0)) | ((u < 0) & (v < 0) & (w < 0))
        ahead = np.einsum("ij,ij->i", a, bc)[hit] / (u + v + w)[hit] > 0
        votes += int(ahead.sum()) % 2
    return votes >= 2


def _outward(surf: MeshData, face) -> int:
    """1: the triangles of this face are wound so that their normal points out of the body; -1: into it; 0: the surface does not
    tell (it is open). The mesher winds a part's faces outwards, those of fluid taken from inside a part inwards or mixed (seen
    in the surfaces of tests/bench_flow_negative.py, 2026-12-25)."""
    memo, f = surf.__dict__.setdefault("_outward", {}), int(face)
    if f not in memo:
        P, T = np.asarray(surf.nodes, float), np.asarray(surf.tris, np.int64)[:, :3]
        t = T[np.asarray(surf.tri_face) == f]
        memo[f] = 0
        if len(t):
            n = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])
            size = np.linalg.norm(n, axis=1)
            k = int(np.argmax(size))
            step = 1e-3 * n[k] / math.sqrt(max(size[k], 1e-300))
            front, behind = (_is_inside(P, T, P[t[k]].mean(0) + s * step) for s in (1, -1))
            memo[f] = 0 if front == behind else (-1 if front else 1)
    return memo[f]


def is_flat(surf: MeshData, faces) -> bool:
    """Every one of these faces is a plane: all its triangles within 3 degrees of the face's own direction."""
    P = np.asarray(surf.nodes, float)
    for f in faces:
        t = surf.tris[surf.tri_face == int(f)]
        n = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])
        size = np.linalg.norm(n, axis=1)
        k = size > 1e-4 * size.max(initial=0.0)                 # (the direction of a sliver is noise)
        whole = n.sum(0) / max(float(np.linalg.norm(n.sum(0))), 1e-300)
        if k.any() and (n[k] @ whole / size[k]).min() < math.cos(math.radians(3.0)):
            return False
    return True


def split_openings(study: Study, surf: MeshData) -> list:
    """[(name of the condition, its area, area of the rest)] of the flat openings that go on, in the same plane, into a face
    without a condition: a wall. An imported STL pipe has two half discs at each end (Gmsh cuts them); with one of them as the
    inlet half of the flow came in, and both solvers agreed on half the pressure drop (tests/bench_flow_mesh.py, 2026-12-29)."""
    P = np.asarray(surf.nodes, float)
    taken = {int(f) for b in study.boundaries for f in b.faces}
    near = 1e-4 * float(np.ptp(P, axis=0).max())
    out = []
    for b in study.boundaries:
        if not b.faces or not b.kind.startswith(("inlet", "outlet")) or not is_flat(surf, b.faces):
            continue
        rest, todo, n = [], [int(f) for f in b.faces], face_normal(surf, b.faces)
        while todo:                                     # from face to face: the rest of the end may itself be cut
            mine = np.unique(surf.tris[surf.tri_face == todo.pop()])
            for f in sorted(set(int(q) for q in np.unique(surf.tri_face)) - taken - set(rest)):
                its = np.unique(surf.tris[surf.tri_face == f])
                if (len(np.intersect1d(mine, its)) >= 2 and np.abs((P[its] - P[mine[0]]) @ n).max() < near):
                    rest.append(f)
                    todo.append(f)
        if rest:
            out.append((b.name, face_area(surf, b.faces), face_area(surf, rest)))
    return out


def area_vectors(surf: MeshData, faces) -> np.ndarray:
    """One vector per face, as long as its flat area (mm^2), pointing out of the body where the surface tells (_outward)."""
    P, out = np.asarray(surf.nodes, float), []
    for f in faces:
        t = surf.tris[surf.tri_face == int(f)]
        out.append((_outward(surf, f) or 1) * 0.5 * np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]]).sum(0))
    return np.array(out).reshape(-1, 3)


def face_normal(surf: MeshData, faces, inside_point=None) -> np.ndarray:
    """Area-weighted normal of the faces, pointing out of the fluid if inside_point is given. The point itself decides only when
    the surface is open: until 2026-12-25 it always did, and an opening that lies behind it (the short leg of a U-bend) got the
    opposite direction - SU2's inlet then sucked, and the gas started the wrong way."""
    t = surf.tris[np.isin(surf.tri_face, list(faces))]
    P = surf.nodes
    n = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]]).sum(0)
    known = inside_point is not None and all(_outward(surf, f) for f in faces)
    if known:
        n = area_vectors(surf, faces).sum(0)
    n = n / (np.linalg.norm(n) or 1.0)
    if inside_point is not None and not known:
        c = P[t].reshape(-1, 3).mean(0)
        if np.dot(c - inside_point, n) < 0:
            n = -n
    return n


TURB_IN = 0.05          # turbulence of the incoming flow: speed fluctuations / speed (eddies of 0.07 x the opening's diameter)


# ---------------------------------------------------------------- plan
def frontal_area(surf: MeshData, ax: int, lines: int = 800) -> float:
    """Area (mm2) of the shadow a part throws along axis ax. Half of the summed |projected| triangles is that area only where
    each line along the flow enters the part once: of two balls one behind the other it was both (Cd half of the true one,
    found 2026-12-25). So the shadow itself is measured, on `lines` parallel lines across it, and used where it is smaller."""
    t = np.asarray(surf.nodes, float)[np.asarray(surf.tris, np.int64)[:, :3]]
    half = 0.25 * float(np.abs(np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])[:, ax]).sum())
    if getattr(surf, "_shadow", (None,))[0] == (ax, half):      # (kept on the surface: the panels ask at every click)
        return surf._shadow[1]
    u, v = (t[:, :, i] for i in range(3) if i != ax)
    lo, hi = float(v.min()), float(v.max())
    dv = (hi - lo) / lines
    first = np.clip(np.ceil((v.min(1) - lo) / dv - 0.5), 0, lines).astype(int)
    last = np.clip(np.floor((v.max(1) - lo) / dv - 0.5), -1, lines - 1).astype(int)
    n = np.maximum(last - first + 1, 0)
    tri = np.repeat(np.arange(len(t)), n)                       # one entry per triangle and line that crosses it
    k = first[tri] + np.arange(len(tri)) - np.repeat(np.cumsum(n) - n, n)
    y = lo + (k + 0.5) * dv
    a, b = np.full(len(tri), np.inf), np.full(len(tri), -np.inf)
    for i, j in ((0, 1), (1, 2), (2, 0)):
        p, q = v[tri, i], v[tri, j]
        hit = ((p <= y) & (q > y)) | ((q <= y) & (p > y))
        with np.errstate(divide="ignore", invalid="ignore"):
            x = np.where(hit, u[tri, i] + (y - p) / (q - p) * (u[tri, j] - u[tri, i]), np.nan)
        a, b = np.fmin(a, x), np.fmax(b, x)
    ok = np.isfinite(a) & np.isfinite(b)
    k, a, b = k[ok], a[ok], b[ok]
    o = np.lexsort((a, k))                                      # on each line: the union of the triangles' pieces
    area, line, end = 0.0, -1, 0.0
    for kk, x0, x1 in zip(k[o].tolist(), a[o].tolist(), b[o].tolist()):
        if kk != line:
            line, end = kk, x0
        if x1 > end:
            area += x1 - max(x0, end)
            end = x1
    area *= dv
    # the lines miss a little of a round outline: the exact sum stands unless the shadow is clearly smaller
    surf._shadow = ((ax, half), half if area > 0.995 * half else area)
    return surf._shadow[1]


def _refined(size, ax, S, h, Lc, Lb, drop):
    """Cells in the refined regions around a part in a flow, region by region as _snappy makes them (S: its surface, mm2)."""
    def box(up, down, side):
        return float((size[ax] + (up + down) * Lb) * np.prod([size[i] + 2 * side * Lb for i in range(3) if i != ax]))
    return (S * (0.15 * Lc / h ** 3 + 0.35 * Lc / (2 * h) ** 3) + box(0.25, 0.8, 0.3) / (h * 2 ** (1 + drop)) ** 3
            + box(0.5, 2.5, 0.6) / (h * 2 ** (2 + drop)) ** 3)


def _slender(size, ax, typed, ncross, S):
    """Sizes that the mesh around a part follows: (Lc: the surface cells are Lc / ncross, Lb: size of the refined regions,
    drop: how many times (log2) coarser the regions "near" and "wake" are than usual, far: more levels for the far field).
    Compact parts: the frontal size, the longest side, 0, 0. A part that is long across the flow (bar, wing, plate on edge)
    gets at least half of the cells the level promises across its narrow side, as long as the count stays bearable, and one
    that is long along the flow no longer fills the domain with cells of its own length's regions. By the longest side alone a
    bar of 10 x 100 mm was 2.4 cells wide at level 4 and a 12 mm wing of 500 mm span less than one, without a word, and a body
    of 50 x 500 mm along the flow needed 1.4 million cells at level 3 (all found 2026-12-25)."""
    a, b = sorted(size[i] for i in range(3) if i != ax)
    L = float(max(size))
    if L <= 2 * b and b <= 2 * a:
        return b, L, 0, 0
    Lb = min(max(a, float(size[ax])), 2 * b)
    if typed:
        return min(b, 2 * a), Lb, 0, 0
    Lc = min(b, 2 * a)
    while True:
        drop = max(int(math.log2(max(min(Lb, b) / Lc, 1.0)) + 1e-9), 0)
        if Lc >= b or _refined(size, ax, S, Lc / ncross, Lc, Lb, drop) <= min(1e6 * (ncross / 16.0) ** 2, 0.8 * MAX_CELLS):
            return Lc, Lb, drop, min(max(int(math.log2(L / Lc) + 1e-9), 0), 6)
        Lc = min(1.15 * Lc, b)


def _passages(study, surf, h, coarsen, cells, wanted):
    """The narrowest passage between two walls, the cells across it, and smaller cells along the walls of narrow passages.
    One cell size from the part's mean hydraulic diameter left a slot a tenth as wide with one cell across, where nearly
    all of the pressure drop is, and nothing was said (found 2026-12-25). wanted: cells across every passage that the mesh
    level promises (None: the user typed a cell size, or the flow is around a part - reported, not changed). h: cell size
    before the mesh check's coarsening, which leaves these levels as they are."""
    slips = sorted({int(f) for b in study.boundaries if b.kind == "slip_wall" for f in b.faces})
    opens = sorted({int(f) for b in study.boundaries if b.kind != "slip_wall" for f in b.faces})
    inside = study.type == "internal"
    key = (opens, slips, inside, float(np.asarray(surf.nodes)[:, :3].sum()))
    if getattr(surf, "_gaps", (None,))[0] != key:               # (kept on the surface: the panels ask at every click)
        surf._gaps = (key, checks.wall_gaps(surf, opens, slips, inside=inside))
    gaps = surf._gaps[1]
    if not gaps:
        return {}, 0.0
    lev, extra = {}, 0.0
    if wanted:
        lev, extra = checks.narrow(gaps, h, wanted, {f: surf.face_area([f]) for f in gaps}, 0.8 * MAX_CELLS - cells)
    level = {f: k for k, e in lev.items() for f in e["faces"]}
    across = {f: g / (coarsen * h / 2 ** level.get(f, 0)) for f, (g, _at) in gaps.items()}
    f0 = min(across, key=across.get)
    pts = sorted(((g, at) for g, at in gaps.values()), key=lambda e: e[0])[:12]
    return {"narrow": lev, "gap_mm": float(gaps[f0][0]), "gap_at": [float(c) for c in gaps[f0][1]],
            "gap_cells": float(across[f0]), "gap_points": [[*map(float, at), float(g)] for g, at in pts]}, extra


def plan(study: Study, surf: MeshData) -> dict:
    """Everything derived from the geometry: sizes, domain, Reynolds number, flow regime."""
    fl = study.fluid_obj()
    gas_on = bool(getattr(study, "gas", None) and study.gas.enabled)
    if gas_on:
        from . import gas as _gas
        gs = _gas.state(study)
        # the gas itself (ideal-gas density at the reference state, its own viscosity) - found 2026-12-13: the
        # Reynolds number of a gas study was computed with the liquid's viscosity (water: ~50 x too small for air)
        from .fluids import Fluid
        fl = Fluid("gas", gs["rho"], float(getattr(study.gas, "mu", 1.81e-5)) or 1.81e-5)
    lo, hi = surf.nodes.min(0), surf.nodes.max(0)
    p: dict = {"bbox": (lo, hi)}
    lvl = int(min(max(study.mesh.level, 1), 7))
    coarsen = float(getattr(study.mesh, "_coarsen", 1.0))       # the mesh check solves with every cell larger (meshcheck.py)
    speed_known = True                          # False: reservoir (total-pressure) inlets, the flow sets the speed
    if study.type == "internal":
        vol, area = closed_volume_area(surf)
        dh = 4 * vol / area
        h = coarsen * (study.mesh.cell_size_mm or dh / NCROSS_INTERNAL[lvl])
        ip, depth = interior_point(surf)
        # velocity scale from the inlets
        Q, A_in, AD = 0.0, 0.0, 0.0
        for b in study.boundaries:
            if b.kind not in ("inlet_velocity", "inlet_volume_flow", "inlet_mass_flow"):
                continue
            ops = [x * 1e-6 for x in opening_areas(surf, b.faces)]
            a = sum(ops)
            AD += sum(x * math.sqrt(4 * x / math.pi) for x in ops)
            if b.kind == "inlet_velocity":
                Q += b.value * a
            elif b.kind == "inlet_volume_flow":
                Q += b.value / 60000.0
            else:
                Q += b.value / fl.density
            A_in += a
        U = Q / A_in if A_in else 0.0
        speed_known = U > 0
        if gas_on and U <= 0:
            U = gs["a"]                              # total-pressure inlet: speed scale = speed of sound
        # the inlet diameter: of each opening, area-weighted - from the summed area of all inlets, two inlets at Re 2000
        # each made Re 2828 (sqrt 2 too high), and "Automatic" chose a turbulence model (review 2026-12-24)
        D_in = AD / A_in if A_in else dh * 1e-3
        Re = fluids.reynolds(fl, U, D_in)            # (shear-dependent fluids: Metzner and Reed's, 64 / Re holds)
        cells = vol / h ** 3
        # (a gas: the narrowest passage is reported - it sets the mass flow - but gets no smaller cells of its own)
        gap, extra = _passages(study, surf, h / coarsen, coarsen, cells,
                               None if study.mesh.cell_size_mm or gas_on else NCROSS_INTERNAL[lvl])
        p.update(gap)
        cells += extra / coarsen ** 3
        p.update(volume_mm3=vol, area_mm2=area, dh_mm=dh, cell_mm=h, inside_mm=ip, depth_mm=depth,
                 U=U, Q=Q, D_in_m=D_in, Re=Re, est_cells=cells, lref_m=D_in)
        laminar_limit = 2300
    else:
        ext = study.external
        d = np.asarray(ext.direction, float)
        d = d / np.linalg.norm(d)
        ax = int(np.argmax(np.abs(d)))
        if abs(abs(d[ax]) - 1) > 1e-6:
            raise CaseError("External flow direction must be along X, Y or Z")
        size = hi - lo
        others = [i for i in range(3) if i != ax]
        Lf = max(size[others])                          # frontal size
        # The Reynolds number goes by the width of a part that is long across the flow, not by its length: a bar of
        # 10 x 100 mm at Re 150 was called Re 1500 and solved with a turbulence model (until 2026-12-25)
        Lw = min(size[others])
        L = max(size)
        k = int(os.environ.get("FLOWSTUDIO_BG_LEVELS", "4"))   # background = 2^k x surface cell
        Lc, Lb, drop, far = Lf, L, 0, 0
        if not gas_on:
            Lc, Lb, drop, far = _slender(size, ax, study.mesh.cell_size_mm, NCROSS_EXTERNAL[lvl], face_area(surf, surf.faces))
        h = coarsen * (study.mesh.cell_size_mm or Lc / NCROSS_EXTERNAL[lvl])
        k += far
        h0 = h * 2 ** k
        sgn = 1.0 if d[ax] > 0 else -1.0
        dlo, dhi = lo.copy() - ext.sides * L, hi.copy() + ext.sides * L
        if sgn > 0:
            dlo[ax], dhi[ax] = lo[ax] - ext.upstream * L, hi[ax] + ext.downstream * L
        else:
            dlo[ax], dhi[ax] = lo[ax] - ext.downstream * L, hi[ax] + ext.upstream * L
        n = np.maximum(np.ceil((dhi - dlo) / h0).astype(int), 4)
        dhi = dlo + n * h0
        if sgn < 0:     # keep the requested upstream length after rounding
            pass
        if ext.ref_area_mm2 > 0:
            Aref = ext.ref_area_mm2
        else:   # projected (frontal) area of the tessellation
            Aref = frontal_area(surf, ax)
        mu_eff = fl.apparent_viscosity(ext.speed / (Lw * 1e-3))
        Re = fl.density * ext.speed * Lw * 1e-3 / mu_eff
        # cells ~ near-body box at the surface level + background
        near = np.prod(size + 1.0 * L) / h ** 3 * 0.6
        cells = float(np.prod(n)) + near + np.prod(size + 3 * L) / (2 * h) ** 3 * 0.5
        if not gas_on:              # (the estimate above was 2.5 x the real count of a sphere)
            cells = float(np.prod(n)) + _refined(size, ax, face_area(surf, surf.faces), h, Lc, Lb, drop)
        out = dlo.copy()
        out[ax] = (dlo[ax] + 0.5 * h0) if sgn > 0 else (dhi[ax] - 0.5 * h0)
        for i in others:
            out[i] = dlo[i] + 0.37 * h0
        p.update(axis=ax, sign=sgn, domain=(dlo, dhi), n_blocks=n, cell_mm=h, h0_mm=h0, surf_level=k,
                 Lf_mm=Lf, L_mm=L, Aref_mm2=Aref, Re=Re, U=ext.speed, est_cells=cells, inside_mm=out,
                 lref_m=Lw * 1e-3, long=float(Lf / max(Lw, 1e-12)), Lc_mm=Lc, Lb_mm=Lb, box_drop=drop)
        if not gas_on:
            p["wide_cells"] = float(Lw / h)             # cells across the narrow side (checks.cautions)
            p["Lw_mm"] = float(Lw)
            p.update(_passages(study, surf, h / coarsen, coarsen, cells, None)[0])
        laminar_limit = 1000
    turb = study.solve.turbulence
    if turb == "auto":
        turb = "laminar" if (Re < laminar_limit or not fl.newtonian) else "turbulent"
    if gas_on:
        # a label only (shown in the plan and the results); the gas case is written by gas.py from study.gas
        if not getattr(study.gas, "viscous", False):
            turb = "inviscid"
        elif getattr(study.gas, "turbulence", "laminar") == "kOmegaSST":
            turb = "viscous gas, turbulent (k-omega SST)"
        else:
            turb = "viscous gas, laminar"
        p["gas"] = gs
        # not known in advance behind reservoir inlets: their speed scale is the speed of sound, and the report said
        # "Reference Mach number 1" for a subsonic nozzle (review 2026-12-24)
        p["mach"] = p["U"] / gs["a"] if speed_known else float("nan")
    p["regime"] = turb
    p["geo_notes"] = list(getattr(surf, "notes", None) or [])
    p["ideal_bent"] = [b.name for b in study.boundaries if b.kind == "slip_wall" and not is_flat(surf, b.faces)]
    p["split_openings"] = split_openings(study, surf)
    p["cautions"] = checks.cautions(study, p)
    return p


# ---------------------------------------------------------------- STL export
def _write_stl(path, nodes_mm, tris, name):
    P = nodes_mm * 1e-3
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write(f"solid {name}\n")
        for a, b, c in tris:
            n = np.cross(P[b] - P[a], P[c] - P[a])
            ln = np.linalg.norm(n) or 1.0
            n = n / ln
            fh.write(f" facet normal {n[0]:.6e} {n[1]:.6e} {n[2]:.6e}\n  outer loop\n")
            for v in (a, b, c):
                fh.write(f"   vertex {P[v, 0]:.9e} {P[v, 1]:.9e} {P[v, 2]:.9e}\n")
            fh.write("  endloop\n endfacet\n")
        fh.write(f"endsolid {name}\n")


def surface_groups(study: Study, surf: MeshData) -> dict[str, dict]:
    """Patch name -> {faces, kind}. Faces without a condition form 'walls' (internal) or 'body'."""
    groups, used = {}, set()
    for i, b in enumerate(study.boundaries):
        fs = [int(f) for f in b.faces if int(f) not in used]
        used.update(fs)
        if fs:
            groups[f"bc{i}"] = {"faces": fs, "kind": b.kind, "value": b.value, "label": b.name}
    rest = [int(f) for f in surf.faces if int(f) not in used]
    if rest:
        groups["walls" if study.type == "internal" else "body"] = {"faces": rest, "kind": "wall", "value": 0.0,
                                                                   "label": "Walls"}
    return groups


# ---------------------------------------------------------------- case writer
def write_case(study: Study, surf: MeshData, case_dir: str, threads: int) -> dict:
    fl = study.fluid_obj()
    gas_on = bool(getattr(study, "gas", None) and study.gas.enabled)
    if gas_on:
        from . import gas as _gas
        try:
            _gas.check(study)
        except ValueError as e:
            raise CaseError(str(e)) from None
        fl.density = _gas.state(study)["rho"]
    elif any(b.kind in ("inlet_total", "outlet_supersonic") for b in study.boundaries):
        raise CaseError("Total-pressure inlets and supersonic outlets need the compressible gas option "
                        "(Fluid > Compressible gas).")
    if study.type == "internal" and not gas_on:
        kinds = [b.kind for b in study.boundaries]
        if not any(k.startswith("inlet") for k in kinds):
            raise CaseError("Add an inlet (Boundary Conditions > Inlet velocity / volume flow / mass flow).")
        if "outlet_pressure" not in kinds:
            raise CaseError("Add at least one outlet with a static pressure (Boundary Conditions > "
                            "Static pressure). Without a pressure opening the pressure level is undefined.")
    wrong = [] if gas_on else fluids.problems(fl)     # before the plan, which divides by the viscosity
    if wrong:
        raise CaseError(" ".join(wrong) + " Correct it in the Fluid dialog.")
    pl = plan(study, surf)
    bad = checks.refusals(study, pl)
    if bad:
        raise CaseError(" ".join(bad))
    if pl["est_cells"] > MAX_CELLS:
        raise CaseError(f"About {pl['est_cells'] / 1e6:.1f} million cells at this mesh level: lower the "
                        f"mesh level or set a larger cell size (limit {MAX_CELLS / 1e6:.0f} M).")
    if os.path.isdir(case_dir):
        shutil.rmtree(case_dir)
    geo = os.path.join(case_dir, "constant", "geometry")
    os.makedirs(geo)
    groups = surface_groups(study, surf)
    for name, g in groups.items():
        _write_stl(os.path.join(geo, name + ".stl"), surf.nodes, surf.tris[np.isin(surf.tri_face, g["faces"])], name)
    for k, e in (pl.get("narrow") or {}).items():       # the walls of narrow passages once more: where smaller cells go
        _write_stl(os.path.join(geo, f"narrow{k}.stl"), surf.nodes, surf.tris[np.isin(surf.tri_face, e["faces"])],
                   f"narrow{k}")
    pl["groups"] = groups
    pl["wall_patches"] = [n for n, g in groups.items() if g["kind"] == "wall"]
    turb = pl["regime"] == "turbulent"

    _block_mesh(study, pl, case_dir)
    _snappy(study, pl, groups, case_dir)
    _write(os.path.join(case_dir, "system", "surfaceFeaturesDict"), "dictionary", "surfaceFeaturesDict",
           f"""surfaces ({" ".join(f'"{n}.stl"' for n in groups)});
includedAngle   150;
subsetFeatures
{{
    nonManifoldEdges no;
    openEdges       yes;
}}""")
    _write(os.path.join(case_dir, "system", "meshQualityDict"), "dictionary", "meshQualityDict",
           '#includeEtc "caseDicts/mesh/generation/meshQualityDict"')
    _write(os.path.join(case_dir, "system", "decomposeParDict"), "dictionary", "decomposeParDict",
           f"numberOfSubdomains {threads};\ndecomposer scotch;\ndistributor ptscotch;")
    _control(study, pl, groups, case_dir, fl)
    _schemes(case_dir, turb)
    _solution(study, case_dir, turb, not fl.newtonian)
    shear_ref = pl["shear_ref"] = shear_reference(study, pl)
    _physics(fl, case_dir, turb, shear_ref, _tmodel(study))
    _fields(study, pl, groups, case_dir, fl, turb)
    if gas_on:
        pl["gas_run"] = _gas.write_esi_case(study, pl, groups, case_dir, threads, surf)
    else:
        _esi_case(study, pl, groups, case_dir, fl, turb, threads, shear_ref)
    _esi_mesh(study, pl, groups, case_dir)
    return pl


def shear_reference(study, pl) -> float:
    """The shear rate (1/s) at 1 % of which the viscosity of a shear-dependent fluid is capped (fluids.viscosity_cap); both
    solvers of such a fluid take it (solverstudio/modules/cfd/elmer_flow.py)."""
    rate = max(pl["U"], 1e-9) / max(pl["lref_m"], 1e-9)
    if study.type == "internal" and pl.get("Q", 0) > 0 and pl.get("depth_mm"):
        # the least sheared part of the flow sets the viscosity cap: the widest place (the largest sphere that fits), not
        # the inlet. In a chamber ten times as wide as its inlet the shear rate is a thousandth, and the cap at 1 % of the
        # inlet's rate held the viscosity of the whole chamber down (2026-12-25)
        rate = min(rate, 4.0 * pl["Q"] / (math.pi * (2e-3 * pl["depth_mm"]) ** 3))
    return rate


def _esi_mesh(study, pl, groups, case_dir):
    """The meshing dictionaries of esi_case in OpenFOAM v2412's own dialect, for a run where v2412 also meshes (the
    Windows-native ESI build, flowstudio/foam.py): the same background block, snappyHexMesh settings and feature
    edges as the OpenFOAM 13 case; v2412 reads its surfaces from constant/triSurface, calls the feature extraction
    surfaceFeatureExtract, a surface 'triSurfaceMesh', a box 'searchableBox', the seed point 'locationInMesh' and the
    layer setting 'minMedialAxisAngle'. Its standard mesh-quality set is the same as OpenFOAM 13's except minVol
    (1e-13 against -1e30) and two entries it does not have (nSmoothScale, errorReduction), which are set to OpenFOAM
    13's values here. Unused by the WSL path (it meshes with 13)."""
    e = os.path.join(case_dir, "esi_case")
    tri = os.path.join(e, "constant", "triSurface")
    os.makedirs(tri, exist_ok=True)
    for name in list(groups) + [f"narrow{k}" for k in pl.get("narrow") or {}]:
        shutil.copyfile(os.path.join(case_dir, "constant", "geometry", name + ".stl"), os.path.join(tri, name + ".stl"))
    os.makedirs(os.path.join(e, "system"), exist_ok=True)
    with open(os.path.join(case_dir, "system", "blockMeshDict"), encoding="ascii") as fh:
        bm = fh.read()
    with open(os.path.join(e, "system", "blockMeshDict"), "w", encoding="ascii", newline="\n") as fh:
        fh.write(bm.replace("convertToMeters 1;", "scale 1;"))       # v2412's name (it warns on the old one)
    _snappy(study, pl, groups, e, esi=True)
    _write(os.path.join(e, "system", "surfaceFeatureExtractDict"), "dictionary", "surfaceFeatureExtractDict",
           "\n".join(f"""{n}.stl
{{
    extractionMethod    extractFromSurface;
    includedAngle       150;
    subsetFeatures
    {{
        nonManifoldEdges no;
        openEdges       yes;
    }}
    writeObj            no;
}}""" for n in groups))
    # v2412's set lacks the two snapping-relaxation entries (its templates put them in snappyHexMeshDict): OpenFOAM
    # 13's values, so both builds snap alike
    _write(os.path.join(e, "system", "meshQualityDict"), "dictionary", "meshQualityDict",
           '#includeEtc "caseDicts/meshQualityDict"\nminVol -1e30;\nnSmoothScale 4;\nerrorReduction 0.75;')


def _block_mesh(study, pl, case_dir):
    if study.type == "internal":
        lo, hi = pl["bbox"]
        h = pl["cell_mm"]
        lo = lo - 1.37 * h            # odd fraction: keeps block faces off the CAD faces
        n = np.maximum(np.ceil((hi + 1.37 * h - lo) / h).astype(int), 1)
        hi = lo + n * h
        patches = {"background": ["(0 4 7 3)", "(2 6 5 1)", "(1 5 4 0)", "(3 7 6 2)", "(0 3 2 1)", "(4 5 6 7)"]}
        types = {"background": "patch"}
    else:
        lo, hi = pl["domain"]
        n = pl["n_blocks"]
        ax, sgn = pl["axis"], pl["sign"]
        # faces of the hex (0 1 2 3 4 5 6 7) normal to -x,+x,-y,+y,-z,+z
        f = {(0, -1): "(0 4 7 3)", (0, 1): "(2 6 5 1)", (1, -1): "(1 5 4 0)", (1, 1): "(3 7 6 2)",
             (2, -1): "(0 3 2 1)", (2, 1): "(4 5 6 7)"}
        inlet, outlet = f[(ax, -int(sgn))], f[(ax, int(sgn))]
        sides = [v for k, v in f.items() if k[0] != ax]
        patches = {"inlet": [inlet], "outlet": [outlet], "farfield": sides}
        types = {"inlet": "patch", "outlet": "patch", "farfield": "patch"}
    lo, hi = np.asarray(lo) * 1e-3, np.asarray(hi) * 1e-3
    x0, y0, z0 = lo
    x1, y1, z1 = hi
    verts = [(x0, y0, z0), (x1, y0, z0), (x1, y1, z0), (x0, y1, z0), (x0, y0, z1), (x1, y0, z1), (x1, y1, z1), (x0, y1, z1)]
    bnd = "\n".join(f"    {k}\n    {{\n        type {types[k]};\n        faces ({' '.join(v)});\n    }}"
                    for k, v in patches.items())
    _write(os.path.join(case_dir, "system", "blockMeshDict"), "dictionary", "blockMeshDict", f"""
convertToMeters 1;
vertices
(
{chr(10).join('    ' + _v(p) for p in verts)}
);
blocks
(
    hex (0 1 2 3 4 5 6 7) ({n[0]} {n[1]} {n[2]}) simpleGrading (1 1 1)
);
boundary
(
{bnd}
);""")


def _snappy(study, pl, groups, case_dir, esi=False):
    """snappyHexMeshDict; esi=True: OpenFOAM v2412's names for the same settings (see _esi_mesh)."""
    ext = study.type == "external"
    lv = pl["surf_level"] if ext else 0
    geom, surfs, feats = [], [], []
    surf_type, box_type = ("triSurfaceMesh", "searchableBox") if esi else ("triSurface", "box")
    for name, g in groups.items():
        geom.append(f'    {name} {{ type {surf_type}; file "{name}.stl"; }}')
        # only no-slip walls are of type wall: the turbulence models take the distance to the nearest WALL-type
        # patch, and a frictionless (slip) wall has no boundary layer. With slip walls typed 'wall' the two sides
        # of a one-cell-thick slab put every cell 0.04 mm from a "wall" and k-omega SST blew up (2026-12-09).
        # The slip condition itself is set on the fields and works on a plain patch.
        ptype = "wall" if g["kind"] == "wall" else "patch"
        hi = lv if ext else 1
        surfs.append(f"        {name} {{ level ({lv} {hi}); patchInfo {{ type {ptype}; }} }}")
        feats.append(f'        {{ file "{name}.eMesh"; level {hi}; }}')
    regions = ""
    if ext:
        lo, hi_ = pl["bbox"]
        L, ax, sgn = pl["Lb_mm"], pl["axis"], pl["sign"]
        boxes, bv = [], lv - pl["box_drop"]
        for name, (up, down, side, level) in {"wake": (0.5, 2.5, 0.6, bv - 2), "near": (0.25, 0.8, 0.3, bv - 1)}.items():
            blo, bhi = lo - side * L, hi_ + side * L
            if sgn > 0:
                blo[ax], bhi[ax] = lo[ax] - up * L, hi_[ax] + down * L
            else:
                blo[ax], bhi[ax] = lo[ax] - down * L, hi_[ax] + up * L
            geom.append(f"    {name} {{ type {box_type}; min {_v(blo * 1e-3)}; max {_v(bhi * 1e-3)}; }}")
            # v2412 takes an inside region's level as a (distance level) list - its annotated snappyHexMeshDict:
            # "inside. 'levels' is only one entry and only the level is used", "levels ((1.0 4));" - where OpenFOAM
            # 13 takes "level 4;"
            boxes.append(f"        {name} {{ mode inside; levels ((1e15 {max(level, 0)})); }}" if esi else
                         f"        {name} {{ mode inside; level {max(level, 0)}; }}")
        # a skin of surface-size cells around the part, thick enough for the boundary layer (its Ideal faces too: the
        # flow turns as sharply around them)
        Lf = pl["Lc_mm"] * 1e-3
        for name, g in groups.items():
            if g["kind"] in ("wall", "slip_wall"):
                boxes.append(f"        {name} {{ mode distance; levels (({0.15 * Lf:.6g} {lv}) ({0.5 * Lf:.6g} {lv - 1})); }}")
        regions = "\n".join(boxes)
    else:
        boxes = []
        for k, e in sorted((pl.get("narrow") or {}).items()):       # smaller cells along the walls of narrow passages
            geom.append(f'    narrow{k} {{ type {surf_type}; file "narrow{k}.stl"; }}')
            boxes.append(f"        narrow{k} {{ mode distance; levels (({e['dist_mm'] * 1e-3:.6g} {k})); }}")
        regions = "\n".join(boxes)
    # Walls whose direction changes by more than this from one cell to the next get cells of half the size (level 1 of the flow
    # through a part). The mesh check's cells are twice as large and turn twice as far on the same wall: with one angle for both,
    # a round pipe at level 3 got the very same cells at the wall in the "coarser" mesh, and what they cost stayed hidden (2026-12-25)
    bend = min(30.0 * float(getattr(study.mesh, "_coarsen", 1.0)), 150.0)
    nl = int(study.mesh.boundary_layers)
    # layer sizes: relative to the wall cell (the user's setting), or - for a turbulent gas, whose layer must be
    # resolved down to y+ ~ 1 - absolute, from gas.layer_spec
    sizes = "\n".join(["    relativeSizes true;", "    expansionRatio 1.2;", "    finalLayerThickness 0.5;",
                       "    minThickness 0.1;"])
    if getattr(study, "gas", None) is not None and study.gas.enabled:
        from . import gas as _gas
        if not study.gas.viscous:
            nl = 0                     # no friction, no layer at the wall: thin cells there only make the time steps smaller
        spec = _gas.layer_spec(study, pl)
        if spec:
            nl = spec["n"]
            pl["layers"] = spec
            sizes = "\n".join(["    relativeSizes false;", f"    expansionRatio {_gas.LAYER_EXPANSION};",
                               f"    firstLayerThickness {spec['first_m']:.6g};",
                               f"    minThickness {0.05 * spec['first_m']:.6g};"])
    wall_groups = [n for n, g in groups.items() if g["kind"] == "wall"]
    layers = "\n".join(f"        {n} {{ nSurfaceLayers {nl}; }}" for n in wall_groups)
    _write(os.path.join(case_dir, "system", "snappyHexMeshDict"), "dictionary", "snappyHexMeshDict", f"""
castellatedMesh true;
snap            true;
addLayers       {"true" if nl > 0 else "false"};
geometry
{{
{chr(10).join(geom)}
}};
castellatedMeshControls
{{
    maxLocalCells 2000000;
    maxGlobalCells {MAX_CELLS * 2};
    minRefinementCells 10;
    maxLoadUnbalance 0.10;
    nCellsBetweenLevels 3;
    features
    (
{chr(10).join(feats)}
    );
    refinementSurfaces
    {{
{chr(10).join(surfs)}
    }}
    resolveFeatureAngle {bend:g};
    refinementRegions
    {{
{regions}
    }}
    {"locationInMesh" if esi else "insidePoint"} {_v(np.asarray(pl["inside_mm"]) * 1e-3)};
    allowFreeStandingZoneFaces true;
}}
snapControls
{{
    nSmoothPatch 3;
    tolerance 2.0;
    nSolveIter 50;
    nRelaxIter 5;
    nFeatureSnapIter 10;
    implicitFeatureSnap false;
    explicitFeatureSnap true;
    multiRegionFeatureSnap false;
}}
addLayersControls
{{
    layers
    {{
{layers}
    }}
{sizes}
    nGrow 0;
    featureAngle 120;
    slipFeatureAngle 30;
    nRelaxIter 3;
    nSmoothSurfaceNormals 1;
    nSmoothNormals 3;
    nSmoothThickness 10;
    maxFaceThicknessRatio 0.5;
    maxThicknessToMedialRatio 0.3;
    {"minMedialAxisAngle" if esi else "minMedianAxisAngle"} 90;
    nBufferCellsNoExtrude 0;
    nLayerIter 50;
}}
meshQualityControls
{{
    #include "meshQualityDict"
}}
mergeTolerance 1e-6;""")


def _control(study, pl, groups, case_dir, fl):
    s = study.solve
    funcs = []
    from .model import TURB_FIELDS
    fields = f"(p U {' '.join(TURB_FIELDS[_tmodel(study)])})" if pl["regime"] == "turbulent" else "(p U)"
    funcs.append(f"#includeFunc residuals(name=residuals, fields={fields})")
    for name, g in groups.items():
        if g["kind"] in ("wall", "slip_wall"):
            continue
        funcs.append(f"#includeFunc patchAverage(name=avg_{name}, patch={name}, fields=(p U), log=yes)")
        funcs.append(f"#includeFunc patchFlowRate(name=flow_{name}, patch={name}, log=yes)")
    walls = [n for n, g in groups.items() if g["kind"] == "wall"]
    if walls:
        cofr = _v((pl["bbox"][0] + pl["bbox"][1]) * 0.5e-3)
        funcs.append(f"#includeFunc forcesIncompressible(name=forces_walls, patches=({' '.join(walls)}), "
                     f"rhoInf={fl.density:.9g}, CofR={cofr}, pitchAxis=(0 1 0), log=yes)")
    funcs.append("#includeFunc stopAtFile(action=writeNow)")   # FlowStudio stops the run on converged goals
    _write(os.path.join(case_dir, "system", "functions"), "dictionary", "functions", "\n".join(funcs))
    every = max(s.max_iterations, 1)
    _write(os.path.join(case_dir, "system", "controlDict"), "dictionary", "controlDict", f"""
solver          incompressibleFluid;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {s.max_iterations};
deltaT          1;
writeControl    timeStep;
writeInterval   {every};
purgeWrite      1;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;""")


def _schemes(case_dir, turb):
    # The limited gradient of the convection term has a name of its own. The viscosity models of a laminar flow need the
    # plain gradient: the limited one is too small beside a wall (2026-12-28: pastes lost 11 to 26 % too much pressure in
    # tests/bench_flow_fluids.py). The turbulence models keep the limited one, with which their wall functions are checked:
    # with the plain one Spalart-Allmaras lost 12.3 instead of 2.5 % too much pressure (tests/verify_flow_turbpipe.py).
    models = " grad(U) cellLimited Gauss linear 1;" if turb else ""
    tk = ("".join(f"    div(phi,{q}) bounded Gauss limitedLinear 1;\n" for q in ("k", "omega", "epsilon", "nuTilda"))
          if turb else "")
    _write(os.path.join(case_dir, "system", "fvSchemes"), "dictionary", "fvSchemes", f"""
ddtSchemes      {{ default steadyState; }}
gradSchemes     {{ default Gauss linear; convected cellLimited Gauss linear 1;{models} }}
divSchemes
{{
    default         none;
    div(phi,U)      bounded Gauss linearUpwindV convected;
{tk}    div((nuEff*dev2(T(grad(U))))) Gauss linear;
}}
laplacianSchemes {{ default Gauss linear limited corrected 0.5; }}
interpolationSchemes {{ default linear; }}
snGradSchemes   {{ default limited corrected 0.5; }}
wallDist        {{ method meshWave; }}""")


def _solution(study, case_dir, turb, non_newtonian=False):
    c = study.solve.convergence
    # SIMPLEC (consistent) converges fastest for Newtonian flow; shear-dependent viscosity
    # needs classic SIMPLE with pressure relaxation.
    consistent, urel, prel = ("no", 0.7, "    fields { p 0.3; }\n") if non_newtonian else ("yes", 0.9, "")
    _write(os.path.join(case_dir, "system", "fvSolution"), "dictionary", "fvSolution", f"""
solvers
{{
    p {{ solver GAMG; smoother GaussSeidel; tolerance 1e-8; relTol 0.05; }}
    Phi {{ $p; }}
    "(U|k|omega|epsilon|nuTilda)" {{ solver smoothSolver; smoother symGaussSeidel; tolerance 1e-9; relTol 0.1; nSweeps 1; }}
}}
SIMPLE
{{
    nNonOrthogonalCorrectors 1;
    consistent      {consistent};
    residualControl
    {{
        p               {c:g};
        U               {c / 10:g};
        "(k|omega|epsilon|nuTilda)" {c / 10:g};
    }}
}}
potentialFlow {{ nNonOrthogonalCorrectors 5; }}
relaxationFactors
{{
{prel}    equations
    {{
        U               {urel};
        "(k|omega|epsilon|nuTilda)" 0.7;
    }}
}}""")


def _physics(fl, case_dir, turb, shear_ref=0.0, tm="kOmegaSST"):
    nu0, lam = fluids.foam_viscosity(fl, shear_ref)
    _write(os.path.join(case_dir, "constant", "physicalProperties"), "dictionary", "physicalProperties",
           f"viscosityModel  constant;\nnu              {nu0:.9g};")
    if turb:
        body = f"simulationType RAS;\nRAS\n{{\n    model {tm};\n    turbulence on;\n"
        if lam:
            body += "    viscosityModel generalisedNewtonian;\n" + "".join(
                f"    {k} {v};\n" if isinstance(v, str) else f"    {k} {v:.9g};\n" for k, v in lam.items())
        body += "}"
    elif lam:
        body = "simulationType laminar;\nlaminar\n{\n    model generalisedNewtonian;\n" + "".join(
            f"    {k} {v};\n" if isinstance(v, str) else f"    {k} {v:.9g};\n" for k, v in lam.items()) + "}"
    else:
        body = "simulationType laminar;"
    _write(os.path.join(case_dir, "constant", "momentumTransport"), "dictionary", "momentumTransport", body)


def _tmodel(study):
    from .model import TURBULENCE_MODELS
    tm = getattr(study.solve, "turbulence_model", "kOmegaSST")
    return tm if tm in TURBULENCE_MODELS else "kOmegaSST"


def _fields(study, pl, groups, case_dir, fl, turb):
    from .model import TURB_FIELDS
    tm = _tmodel(study)
    tf = TURB_FIELDS[tm] if turb else ()
    rho = fl.density
    I = TURB_IN
    U_ref = max(pl["U"], 1e-6)
    lm = 0.07 * pl["lref_m"]
    k0 = 1.5 * (I * U_ref) ** 2
    om0 = math.sqrt(k0) / (0.09 ** 0.25 * lm)
    eps0 = 0.09 ** 0.75 * k0 ** 1.5 / lm
    nu = fluids.foam_viscosity(fl, 0.0)[0]
    nt0 = 4.0 * nu                                   # Spalart-Allmaras free-stream value: 3-5 x nu
    U_int = "uniform (0 0 0)"
    if study.type == "external":
        d = np.zeros(3)
        d[pl["axis"]] = pl["sign"] * study.external.speed
        U_int = f"uniform {_v(d)}"
    names = ("U", "p", "k", "omega", "epsilon", "nuTilda", "nut")
    bc = {f: [] for f in names}

    def add(patch, **kw):
        for f in names:
            bc[f].append(f"    {patch}\n    {{\n{kw[f]}\n    }}")

    def fixed(v):
        return f"        type fixedValue;\n        value uniform {v:.6g};"

    def io(v):
        return f"        type inletOutlet;\n        inletValue uniform {v:.6g};\n        value uniform {v:.6g};"

    calc = "        type calculated;\n        value uniform 0;"
    zg = "        type zeroGradient;"
    slip = "        type slip;"
    inlet = dict(k=f"        type turbulentIntensityKineticEnergyInlet;\n        intensity {I};\n        value uniform {k0:.6g};",
                 omega=f"        type turbulentMixingLengthFrequencyInlet;\n        mixingLength {lm:.6g};\n"
                       f"        value uniform {om0:.6g};",
                 epsilon=f"        type turbulentMixingLengthDissipationRateInlet;\n        mixingLength {lm:.6g};\n"
                         f"        value uniform {eps0:.6g};",
                 nuTilda=fixed(nt0), nut=calc)
    outlet = dict(k=io(k0), omega=io(om0), epsilon=io(eps0), nuTilda=io(nt0), nut=calc)
    wall = dict(k=f"        type kqRWallFunction;\n        value uniform {k0:.6g};",
                omega=f"        type omegaWallFunction;\n        value uniform {om0:.6g};",
                epsilon=f"        type epsilonWallFunction;\n        value uniform {eps0:.6g};",
                nuTilda=fixed(0.0),
                nut=("        type nutUSpaldingWallFunction;\n        value uniform 0;" if tm == "SpalartAllmaras"
                     else "        type nutkWallFunction;\n        value uniform 0;"))
    allslip = {f: slip for f in names}
    for name, g in groups.items():
        kind, val = g["kind"], g["value"]
        if kind == "wall":
            add(name, U="        type noSlip;", p=zg, **wall)
        elif kind == "slip_wall":
            add(name, **allslip)
        elif kind == "inlet_velocity":
            add(name, U=f"        type surfaceNormalFixedValue;\n        refValue uniform {-abs(val):.9g};", p=zg, **inlet)
        elif kind in ("inlet_volume_flow", "inlet_mass_flow"):
            q = val / 60000.0 if kind == "inlet_volume_flow" else val / rho
            add(name, U=f"        type flowRateInletVelocity;\n        volumetricFlowRate {q:.9g};\n"
                        f"        value uniform (0 0 0);", p=zg, **inlet)
        elif kind == "outlet_volume_flow":
            add(name, U=f"        type flowRateOutletVelocity;\n        volumetricFlowRate {val / 60000.0:.9g};\n"
                        f"        value uniform (0 0 0);", p=zg, **outlet)
        elif kind == "outlet_pressure":
            add(name, U="        type pressureInletOutletVelocity;\n        value uniform (0 0 0);",
                p=f"        type fixedValue;\n        value uniform {val / rho:.9g};", **outlet)
        else:                                        # gas-only kinds: these files are placeholders for the mesher
            add(name, U=zg, p=zg, **outlet)
    if study.type == "external":
        add("inlet", U="        type fixedValue;\n        value $internalField;", p=zg,
            k=fixed(k0), omega=fixed(om0), epsilon=fixed(eps0), nuTilda=fixed(nt0), nut=calc)
        add("outlet", U="        type inletOutlet;\n        inletValue uniform (0 0 0);\n        value $internalField;",
            p="        type fixedValue;\n        value uniform 0;", **outlet)
        add("farfield", **allslip)
    dims = {"U": ("volVectorField", "[0 1 -1 0 0 0 0]", U_int), "p": ("volScalarField", "[0 2 -2 0 0 0 0]", "uniform 0"),
            "k": ("volScalarField", "[0 2 -2 0 0 0 0]", f"uniform {k0:.6g}"),
            "omega": ("volScalarField", "[0 0 -1 0 0 0 0]", f"uniform {om0:.6g}"),
            "epsilon": ("volScalarField", "[0 2 -3 0 0 0 0]", f"uniform {eps0:.6g}"),
            "nuTilda": ("volScalarField", "[0 2 -1 0 0 0 0]", f"uniform {nt0:.6g}"),
            "nut": ("volScalarField", "[0 2 -1 0 0 0 0]", "uniform 0")}
    for f in (("U", "p") + tf + ("nut",) if turb else ("U", "p")):
        cls, dim, internal = dims[f]
        _write(os.path.join(case_dir, "0", f), cls, f, f"""
dimensions      {dim};
internalField   {internal};
boundaryField
{{
    #includeEtc "caseDicts/setConstraintTypes"
{chr(10).join(bc[f])}
}}""")


def _esi_case(study, pl, groups, case_dir, fl, turb, threads, shear_ref):
    """A second case folder (case/esi_case) for OpenFOAM v2412 (ESI): same schemes, solver settings and boundary
    conditions as the OpenFOAM 13 case, v2412's own names for the model files and function objects. The mesh is
    copied in by the job after OpenFOAM 13 has made it."""
    e = os.path.join(case_dir, "esi_case")
    s = study.solve
    _schemes(e, turb)
    _solution(study, e, turb, not fl.newtonian)
    _fields(study, pl, groups, e, fl, turb)
    nu0, lam = fluids.foam_viscosity(fl, shear_ref)
    if lam:
        model = lam["viscosityModel"]
        co = {k: v for k, v in lam.items() if k != "viscosityModel"}
        if model in ("HerschelBulkley", "BirdCarreau"):
            co["nu0"] = nu0
        body = f"transportModel  {model};\nnu              {nu0:.9g};\n{model}Coeffs\n{{\n" + "".join(
            f"    {k} {v:.9g};\n" for k, v in co.items()) + "}"
    else:
        body = f"transportModel  Newtonian;\nnu              {nu0:.9g};"
    _write(os.path.join(e, "constant", "transportProperties"), "dictionary", "transportProperties", body)
    _write(os.path.join(e, "constant", "turbulenceProperties"), "dictionary", "turbulenceProperties",
           f"simulationType RAS;\nRAS\n{{\n    RASModel {_tmodel(study)};\n    turbulence on;\n    printCoeffs off;\n}}" if turb
           else "simulationType laminar;")
    _write(os.path.join(e, "system", "decomposeParDict"), "dictionary", "decomposeParDict",
           f"numberOfSubdomains {threads};\nmethod scotch;")
    fo = []
    for name, g in groups.items():
        if g["kind"] in ("wall", "slip_wall"):
            continue
        for tag, op, flds in (("avg", "areaAverage", "(p U)"), ("flow", "sum", "(phi)")):
            fo.append(f"""    {tag}_{name}
    {{
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        regionType      patch;
        name            {name};
        operation       {op};
        fields          {flds};
        writeFields     false;
        log             true;
    }}""")
    # The force on the no-slip walls, on the Ideal walls (left out until 2026-12-25: a part with an Ideal face showed too
    # little drag, an all-Ideal duct no force at all, and nothing said so), and on all openings together: with the
    # momentum the fluid carries through them it must give the force on the walls once more (balance.py).
    walls = [n for n, g in groups.items() if g["kind"] == "wall"]
    ideal = [n for n, g in groups.items() if g["kind"] == "slip_wall"]
    opens = (["inlet", "outlet", "farfield"] if study.type == "external" else
             [n for n, g in groups.items() if g["kind"] not in ("wall", "slip_wall")])
    cofr = _v((pl["bbox"][0] + pl["bbox"][1]) * 0.5e-3)
    for name, patches in (("forces_walls", walls), ("forces_ideal", ideal), ("balance_open", opens)):
        if patches:
            # one of them is the run's force goal: foam.GoalMonitor reads it from the log
            log = name == "forces_walls" or (name == "forces_ideal" and not walls)
            fo.append(f"""    {name}
    {{
        type            forces;
        libs            (forces);
        patches         ({' '.join(patches)});
        rho             rhoInf;
        rhoInf          {fl.density:.9g};
        CofR            {cofr};
        log             {"true" if log else "false"};
    }}""")
    for name in opens:
        if name == "farfield":                  # frictionless sides of the box: nothing crosses them
            continue
        sums = [("mom", "weightedSum;\n        weightField     phi", "U"), ("abs", "sumMag", "phi")]
        if study.type == "external":
            sums.append(("flow", "sum", "phi"))
        for tag, op, field in sums:
            fo.append(f"""    balance_{tag}_{name}
    {{
        type            surfaceFieldValue;
        libs            (fieldFunctionObjects);
        regionType      patch;
        name            {name};
        operation       {op};
        fields          ({field});
        writeFields     false;
        log             false;
    }}""")
    if pl.get("gap_points") and study.type == "internal" and not turb:      # is it still laminar there? (checks.run_notes)
        fo.append(f"""    gap_speed
    {{
        type            probes;
        libs            (sampling);
        fields          (U);
        interpolationScheme cell;
        probeLocations  ({" ".join(_v([1e-3 * c for c in q[:3]]) for q in pl["gap_points"])});
        writeControl    timeStep;
        writeInterval   1;
    }}""")
    # FlowStudio stops the run on converged goals by creating the file "stop" beside the case
    fo.append("""    stopAtFile
    {
        type            abort;
        libs            (utilityFunctionObjects);
        file            "$FOAM_CASE/../stop";
        action          writeNow;
    }""")
    every = max(s.max_iterations, 1)
    _write(os.path.join(e, "system", "controlDict"), "dictionary", "controlDict", f"""
application     simpleFoam;
startFrom       latestTime;
startTime       0;
stopAt          endTime;
endTime         {s.max_iterations};
deltaT          1;
writeControl    timeStep;
writeInterval   {every};
purgeWrite      1;
writeFormat     ascii;
writePrecision  10;
writeCompression off;
timeFormat      general;
timePrecision   8;
runTimeModifiable true;
functions
{{
""" + "\n".join(fo) + "\n}")


if __name__ == "__main__":
    import sys as _sys
    _inside_child(_sys.argv[1], _sys.argv[2])
