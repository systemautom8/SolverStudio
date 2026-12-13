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

from . import fluids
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


def face_normal(surf: MeshData, faces, inside_point=None) -> np.ndarray:
    """Area-weighted normal of the faces, pointing out of the fluid if inside_point is given."""
    t = surf.tris[np.isin(surf.tri_face, list(faces))]
    P = surf.nodes
    n = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]]).sum(0)
    n = n / (np.linalg.norm(n) or 1.0)
    if inside_point is not None:
        c = P[t].reshape(-1, 3).mean(0)
        if np.dot(c - inside_point, n) < 0:
            n = -n
    return n


# ---------------------------------------------------------------- plan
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
    if study.type == "internal":
        vol, area = closed_volume_area(surf)
        dh = 4 * vol / area
        h = study.mesh.cell_size_mm or dh / NCROSS_INTERNAL[lvl]
        ip, depth = interior_point(surf)
        # velocity scale from the inlets
        Q, A_in = 0.0, 0.0
        for b in study.boundaries:
            a = face_area(surf, b.faces) * 1e-6
            if b.kind == "inlet_velocity":
                Q += b.value * a
                A_in += a
            elif b.kind == "inlet_volume_flow":
                Q += b.value / 60000.0
                A_in += a
            elif b.kind == "inlet_mass_flow":
                Q += b.value / fl.density
                A_in += a
        U = Q / A_in if A_in else 0.0
        if gas_on and U <= 0:
            U = gs["a"]                              # total-pressure inlet: speed scale = speed of sound
        D_in = math.sqrt(4 * A_in / math.pi) if A_in else dh * 1e-3
        mu_eff = fl.apparent_viscosity(8 * U / D_in) if U > 0 else fl.viscosity   # wall shear rate 8U/D
        Re = fl.density * U * D_in / mu_eff if mu_eff else 0.0
        cells = vol / h ** 3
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
        L = max(size)
        h = study.mesh.cell_size_mm or Lf / NCROSS_EXTERNAL[lvl]
        k = int(os.environ.get("FLOWSTUDIO_BG_LEVELS", "4"))   # background = 2^k x surface cell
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
            t = surf.nodes[surf.tris]
            nrm = np.cross(t[:, 1] - t[:, 0], t[:, 2] - t[:, 0])
            Aref = 0.25 * np.abs(nrm[:, ax]).sum()      # half of the |projected| area of a closed surface
        mu_eff = fl.apparent_viscosity(ext.speed / (Lf * 1e-3))
        Re = fl.density * ext.speed * Lf * 1e-3 / mu_eff
        # cells ~ near-body box at the surface level + background
        near = np.prod(size + 1.0 * L) / h ** 3 * 0.6
        cells = float(np.prod(n)) + near + np.prod(size + 3 * L) / (2 * h) ** 3 * 0.5
        out = dlo.copy()
        out[ax] = (dlo[ax] + 0.5 * h0) if sgn > 0 else (dhi[ax] - 0.5 * h0)
        for i in others:
            out[i] = dlo[i] + 0.37 * h0
        p.update(axis=ax, sign=sgn, domain=(dlo, dhi), n_blocks=n, cell_mm=h, h0_mm=h0, surf_level=k,
                 Lf_mm=Lf, L_mm=L, Aref_mm2=Aref, Re=Re, U=ext.speed, est_cells=cells, inside_mm=out,
                 lref_m=Lf * 1e-3)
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
        p["mach"] = p["U"] / gs["a"]
    p["regime"] = turb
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
    pl = plan(study, surf)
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
    pl["groups"] = groups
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
    shear_ref = max(pl["U"], 1e-9) / max(pl["lref_m"], 1e-9)
    pl["shear_ref"] = shear_ref
    _physics(fl, case_dir, turb, shear_ref, _tmodel(study))
    _fields(study, pl, groups, case_dir, fl, turb)
    if gas_on:
        pl["gas_run"] = _gas.write_esi_case(study, pl, groups, case_dir, threads, surf)
    else:
        _esi_case(study, pl, groups, case_dir, fl, turb, threads, shear_ref)
    _esi_mesh(study, pl, groups, case_dir)
    return pl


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
    for name in groups:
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
        L, ax, sgn = pl["L_mm"], pl["axis"], pl["sign"]
        boxes = []
        for name, (up, down, side, level) in {"wake": (0.5, 2.5, 0.6, lv - 2), "near": (0.25, 0.8, 0.3, lv - 1)}.items():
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
        # a skin of surface-size cells around the part, thick enough for the boundary layer
        Lf = pl["Lf_mm"] * 1e-3
        for name, g in groups.items():
            if g["kind"] == "wall":
                boxes.append(f"        {name} {{ mode distance; levels (({0.15 * Lf:.6g} {lv}) ({0.5 * Lf:.6g} {lv - 1})); }}")
        regions = "\n".join(boxes)
    nl = int(study.mesh.boundary_layers)
    # layer sizes: relative to the wall cell (the user's setting), or - for a turbulent gas, whose layer must be
    # resolved down to y+ ~ 1 - absolute, from gas.layer_spec
    sizes = "\n".join(["    relativeSizes true;", "    expansionRatio 1.2;", "    finalLayerThickness 0.5;",
                       "    minThickness 0.1;"])
    if getattr(study, "gas", None) is not None and study.gas.enabled:
        from . import gas as _gas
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
    resolveFeatureAngle 30;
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
    tk = ("".join(f"    div(phi,{q}) bounded Gauss limitedLinear 1;\n" for q in ("k", "omega", "epsilon", "nuTilda"))
          if turb else "")
    _write(os.path.join(case_dir, "system", "fvSchemes"), "dictionary", "fvSchemes", f"""
ddtSchemes      {{ default steadyState; }}
gradSchemes     {{ default Gauss linear; grad(U) cellLimited Gauss linear 1; }}
divSchemes
{{
    default         none;
    div(phi,U)      bounded Gauss linearUpwindV grad(U);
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
    I = 0.05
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
    walls = [n for n, g in groups.items() if g["kind"] == "wall"]
    if walls:
        cofr = _v((pl["bbox"][0] + pl["bbox"][1]) * 0.5e-3)
        fo.append(f"""    forces_walls
    {{
        type            forces;
        libs            (forces);
        patches         ({' '.join(walls)});
        rho             rhoInf;
        rhoInf          {fl.density:.9g};
        CofR            {cofr};
        log             true;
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
