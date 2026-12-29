"""SU2 (v8, Windows build) as the independent second solver for FlowStudio studies.

Same study definition as FlowStudio (flowstudio.model.Study); body-fitted tetra mesh from Gmsh
(su2_mesh.py); incompressible Navier-Stokes (laminar) or RANS SST; outputs compared with OpenFOAM:
pressure drop (area-averaged static pressure on the openings), flow rates, wall force / drag.
"""
from __future__ import annotations

import csv
import glob
import json
import os
import subprocess
import sys
import time

import numpy as np

SU2_DIRS = [os.path.join(os.path.expanduser("~"), "SU2", "v8.6.0", "bin")]
NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0


def find_su2():
    bundle = os.environ.get("SOLVERSTUDIO_BUNDLE", "")          # all-in-one package: solvers\SU2\<version>\bin
    first = glob.glob(os.path.join(bundle, "solvers", "SU2", "*", "bin")) if bundle else []
    for d in first + SU2_DIRS + glob.glob(os.path.join(os.path.expanduser("~"), "SU2", "*", "bin")):
        exe = os.path.join(d, "SU2_CFD.exe")
        if os.path.isfile(exe):
            return exe
    return None


def crosscheck_size(study, plan):
    """Surface element size (mm) of SU2's mesh for the cross-check of a FlowStudio study.

    Viscous (incompressible) flow: SU2 is vertex-based - its wall nodes carry no velocity, so a layer of about half a
    near-wall cell carries no flow and the channel is effectively narrower; the pressure drop is then too high by an
    amount that shrinks with the cell (pipe study: +7.3 % at 0.6 mm, +2.5 % at 0.4 mm on a 10 mm pipe). At 0.55 x
    OpenFOAM's cell the pipe example (File > Examples, level 3) was 7.5 % apart (SU2 10.40 Pa, a near-parabolic profile
    by mid-pipe and dp/dz 1.8 x Hagen-Poiseuille there; OpenFOAM 9.67, Shah's developing-flow correlation 9.78);
    Weighted-least-squares gradients did not change it (58.9 against 56.8 Pa/m) and JST diverged. At 0.40 x it is
    0.24 % apart (SU2 9.646 Pa, 151,104 nodes = 2.4 x; 2026-12-14, plan item B3) -> 0.40 x.
    Inviscid gas flow has no wall shear to resolve: the same size as OpenFOAM's cells (the ramp benchmark agrees
    to 0.01 % at 1.2 x). At 0.55 x the Mach 2 cone needed 4.7 million tetrahedra and hours (2026-12-07)."""
    gas = getattr(study, "gas", None) is not None and study.gas.enabled
    return (1.0 if gas else 0.40) * plan["cell_mm"]


def surface_files(workdir) -> list:
    """[(iteration, path)] of SU2's wall files in the order they were written. A viscous gas run writes one every eighth of
    its iterations (surface_flow_00500.vtu ...; surface_flow.vtu is a copy of the last), every other run only the last."""
    out = []
    for p in glob.glob(os.path.join(workdir, "surface_flow*.vtu")):
        n = os.path.basename(p)[len("surface_flow"):-4].strip("_")
        out.append((int(n) if n.isdigit() else -1, p))
    return sorted(o for o in out if o[0] >= 0) or out


def friction_force(workdir, study, path=None):
    """Viscous (skin-friction) force vector on the plotted walls of a viscous gas run, N: the skin-friction
    coefficient of the last wall file (or of `path`) times the reference dynamic pressure, integrated over the wall
    triangles. None when the file or the field is missing."""
    import pyvista as pv
    from flowstudio import gas as fgas
    files = surface_files(workdir)
    p = path or (files[-1][1] if files else "")
    if not os.path.exists(p):
        return None
    m = pv.read(p).extract_surface().triangulate()
    names = [n for n in m.point_data.keys() if n.lower().startswith("skin_friction")]
    if not names:
        return None
    cf = np.asarray(m.point_data[names[0]], float)
    if cf.ndim != 2 or cf.shape[1] != 3:
        comp = sorted(n for n in names if n[-1].lower() in "xyz")
        if len(comp) != 3:
            return None
        cf = np.column_stack([np.asarray(m.point_data[n], float) for n in comp])
    s = fgas.state(study)
    mach = None
    with open(os.path.join(workdir, "su2.cfg")) as fh:
        for line in fh:
            if line.startswith("MACH_NUMBER="):
                mach = float(line.split("=")[1])
    if mach is None:
        return None
    q = 0.5 * s["rho"] * (mach * s["a"]) ** 2
    tri = np.asarray(m.faces).reshape(-1, 4)[:, 1:]
    P = np.asarray(m.points, float)
    area = 0.5 * np.linalg.norm(np.cross(P[tri[:, 1]] - P[tri[:, 0]], P[tri[:, 2]] - P[tri[:, 0]]), axis=1)
    return q * (cf[tri].mean(axis=1) * area[:, None]).sum(axis=0)


def drag_split(workdir, study):
    """(front, rear) pressure drag in N of a gas flow around a part, from SU2's wall file (gas.facing_drag); None without it."""
    import pyvista as pv
    from flowstudio import gas as fgas
    files = surface_files(workdir)
    if not files:
        return None
    m = pv.read(files[-1][1]).extract_surface().triangulate()
    if "Pressure" not in m.point_data:
        return None
    tri = np.asarray(m.faces).reshape(-1, 4)[:, 1:]
    return fgas.facing_drag(np.asarray(m.points, float), tri, np.asarray(m.point_data["Pressure"], float)[tri].mean(axis=1),
                            study.external.direction, fgas.state(study)["p"])


# Cell size along the rim of a liquid's velocity / flow-rate inlets, as a fraction of SU2's surface size (su2_mesh.py:
# the rim nodes are wall nodes without velocity; the finer the rim, the less the inlet plug has to be sped up).
# 0 = off (the mesh as before 2026-12-14).
# OFF: measured 2026-12-14 on the pipe example (verify_flow_pipe_example), 0.2 made it worse - pressure drop SU2
# 14.26 Pa vs OpenFOAM 9.67 (32 % apart; flow rates 0.21 % apart) where the old mesh gave 10.49 vs 9.81 (7 %).
# The dead-area ratio fell to 1.020 as intended, so the plug speed-up is not what sets SU2's pressure drop. The cause
# is the no-flow layer along EVERY wall of a vertex-based mesh, fixed by the smaller cross-check cell (crosscheck_size,
# 0.40 x: the pipe example 0.24 % apart, B3 closed 2026-12-14).
RIM_REFINE = 0.0


def make_mesh(study, plan, workdir, h_surf=None, log=None, also_msh=False):
    """Write mesh.su2 for the study. plan = flowstudio.case.plan(study, surf)."""
    os.makedirs(workdir, exist_ok=True)
    # the same geometry job as OpenFOAM's surface: fluid inside the part (found 2026-12-13: SU2 meshed the solid part, and
    # the patch face ids pointed at the wrong faces), bodies joined, thin faces removed by the same rule (2026-12-25)
    from flowstudio.pipeline import geometry_job
    job = {"geometry": geometry_job(study), "out": os.path.join(workdir, "mesh.su2"),
           "h_surf": h_surf or plan["cell_mm"], "also_msh": also_msh}
    if study.type == "internal":
        job.update(mode="internal", patches={f"bc{i}": [int(f) for f in b.faces] for i, b in enumerate(study.boundaries)},
                   h_far=job["h_surf"])
        gas = getattr(study, "gas", None) is not None and study.gas.enabled
        if not gas and RIM_REFINE > 0:      # velocity / flow-rate inlets of a liquid: fine cells along their rim
            job.update(rim_refine=RIM_REFINE, inlets=[int(f) for b in study.boundaries
                                                      if b.kind in ("inlet_velocity", "inlet_volume_flow",
                                                                    "inlet_mass_flow") for f in b.faces])
        # the walls of narrow passages get smaller cells here as in OpenFOAM's mesh (case._passages, 2026-12-25)
        job["narrow"] = [{"faces": e["faces"], "h": job["h_surf"] / 2 ** k, "dist": e["dist_mm"]}
                         for k, e in (plan.get("narrow") or {}).items()]
    else:
        lo, hi = plan["domain"]
        blo, bhi = plan["bbox"]
        job.update(mode="external", domain=[float(x) for x in np.r_[lo, hi]], axis=int(plan["axis"]),
                   sign=float(plan["sign"]), h_far=float(plan["h0_mm"]), L=float(plan.get("Lb_mm", plan["L_mm"])),
                   body_bbox=[float(x) for x in np.r_[blo, bhi]],
                   ideal=[int(f) for b in study.boundaries if b.kind == "slip_wall" for f in b.faces])
    jp = os.path.join(workdir, "mesh_job.json")
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    json.dump(job, open(jp, "w"))
    if os.path.exists(job["out"]):
        os.remove(job["out"])
    from ...core import runctl              # inside a run: Stop ends the mesher too
    with runctl.stage("meshing"):
        p = runctl.run([sys.executable, "-m", "solverstudio.modules.cfd.su2_mesh", jp], capture_output=True,
                       text=True, cwd=root, creationflags=NOWIN)
    if log:
        log(p.stdout[-2000:])
    if p.returncode != 0 or not os.path.exists(job["out"]):
        tail = (p.stderr or p.stdout)[-2000:]
        # Known limit (2026-12-07): a perfectly sharp tip (cone apex) cannot be body-fitted by Gmsh - its surface
        # mesh there always has invalid / overlapping triangles ("Impossible to mesh periodic surface", "HXT 3D mesh
        # failed", "overlapping facets"), also 4 - 16 x coarser, without curvature sizing, with either volume mesher.
        if any(k in tail for k in ("periodic surface", "HXT 3D mesh failed", "overlapping facets")):
            tail += ("\nThe body-fitted mesh for SU2 could not be made. A perfectly sharp tip (the apex of a cone) "
                     "is the usual cause: give the tip a small flat or radius in the CAD model.")
        raise RuntimeError("SU2 meshing failed:\n" + tail)
    return [l for l in p.stdout.splitlines() if l.startswith("SU2 mesh:")][-1]


def mesh_markers(workdir):
    """Names of the boundaries in mesh.su2; None when there is no mesh yet."""
    try:
        with open(os.path.join(workdir, "mesh.su2")) as fh:
            return [l.split("=")[1].strip() for l in fh if l.startswith("MARKER_TAG=")]
    except OSError:
        return None


def part_markers(workdir):
    """(no-slip, frictionless) boundaries of a part in the flow, as the mesh has them: SU2 stops when its set-up names
    one that is not there, or leaves one out. (In a mesh taken from OpenFOAM the frictionless ones are its bc<i>.)"""
    have = mesh_markers(workdir) or ["body"]
    return [m for m in have if m == "body"], [m for m in have if m == "ideal" or m.startswith("bc")]


def inlet_area_ratio(mesh_path, marker, wall_markers):
    """Full / effective area of a velocity-inlet marker in SU2's vertex-based scheme.

    Inlet nodes that also lie on a no-slip wall (the rim) carry zero velocity, so their median-dual share
    of the inlet area passes no flow (about perimeter x half a cell: ~12 % on a 16-cell pipe). Scaling the
    imposed speed by this ratio delivers the specified flow rate. Computed from the mesh itself."""
    tris, P, sec = {}, [], None
    with open(mesh_path) as fh:
        lines = fh.read().split("\n")
    i = 0
    npoin = 0
    while i < len(lines):
        l = lines[i].strip()
        if l.startswith("NPOIN="):
            npoin = int(l.split("=")[1].split()[0])
            P = np.array([[float(x) for x in lines[i + 1 + k].split()[:3]] for k in range(npoin)])
            i += npoin
        elif l.startswith("MARKER_TAG="):
            sec = l.split("=")[1].strip()
            n = int(lines[i + 1].split("=")[1])
            tris[sec] = np.array([[int(x) for x in lines[i + 2 + k].split()[1:4]] for k in range(n)])
            i += n + 1
        i += 1
    t = tris[marker]
    a = 0.5 * np.linalg.norm(np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]]), axis=1)
    rim = set()
    for w in wall_markers:
        if w in tris:
            rim |= set(np.unique(tris[w]).tolist())
    live = np.array([[v not in rim for v in row] for row in t], float).sum(1) / 3.0
    return float(a.sum() / max((a * live).sum(), 1e-300))


def _same_way(surf, faces) -> bool:
    """All these faces are flat and point in one direction (within 2.5 degrees): their area vectors add up to their
    area."""
    from flowstudio import case as fcase
    return bool(np.linalg.norm(fcase.area_vectors(surf, faces).sum(0)) > 0.999 * fcase.face_area(surf, faces))


def gas_iterations(study) -> int:
    """SU2's iteration limit for a gas study: 4000, and more in step with "Maximum iterations" when the user raised that
    above what a gas study starts with - so the advice under a run that has not settled helps this solver too."""
    from flowstudio import gas as fgas
    return int(4000 * min(max(study.solve.max_iterations / fgas.ITERATIONS[study.type], 1.0), 10.0))


def gas_residual_target(study, plan) -> float:
    """Where a gas run without friction stops: log10 of the mass (kg/s) that a cell still gains, over all cells. -9 for air at
    ambient density, shifted with the density (at 1 kPa a fixed -9 was "reached" after 11 iterations, 2026-12-08) - and,
    since 2026-12-25, a millionth of the flow through one cell where that is stricter: in cells of 0.1 mm the fixed number
    is a ten-thousandth of it, in cells of 0.02 mm a few thousandths (as residual_target for the liquids)."""
    from flowstudio import gas as fgas
    s = fgas.state(study)
    p = min([b.value for b in study.boundaries if b.kind == "inlet_total"] or [s["p"]]) if study.type == "internal" else s["p"]
    flow = p / (s["R"] * s["T"]) * s["a"] * (crosscheck_size(study, plan) * 1e-3) ** 2
    return float(max(min(-9.0 + np.log10(max(s["rho"], 1e-12) / 1.2), np.log10(max(flow, 1e-300)) - 6.0), -19.5))


def write_cfg_gas(study, plan, workdir, iters=4000, surf=None, structured=False):
    """Compressible Euler (inviscid ideal gas): same boundary conditions as flowstudio.gas, SU2's own numerics
    (steady, implicit, Roe upwind with MUSCL reconstruction and the Venkatakrishnan limiter).
    structured: the mesh is a structured, wall-resolved hexahedral grid (the flat-plate benchmarks) - viscous runs then
    use the Roe set-up with an adaptive CFL (see below)."""
    from flowstudio import gas as fgas, case as fcase
    s = fgas.state(study)
    g, Rg, T, p, a = s["gamma"], s["R"], s["T"], s["p"], s["a"]
    visc = bool(getattr(study.gas, "viscous", False))
    turb = visc and getattr(study.gas, "turbulence", "laminar") == "kOmegaSST"
    lines = [
        "SOLVER= " + (("RANS" if turb else "NAVIER_STOKES") if visc else "EULER"), "MATH_PROBLEM= DIRECT",
        "RESTART_SOL= NO",
        f"GAMMA_VALUE= {g:.9g}", f"GAS_CONSTANT= {Rg:.9g}", "FLUID_MODEL= IDEAL_GAS",
        "REF_DIMENSIONALIZATION= DIMENSIONAL",
    ]
    if visc:
        # laminar; constant viscosity and Prandtl number as in flowstudio.gas; the free stream is given by its
        # pressure and temperature (TD_CONDITIONS), not derived from a Reynolds number
        if turb:
            # k-omega SST as in flowstudio.gas: free-stream intensity and eddy-viscosity ratio 10, wall-resolved
            # (no wall function): the turbulent gas runs on OpenFOAM's own cells, whose prism layers reach y+ ~ 1
            # (gas.layer_spec; su2.mesh_from_foam). The standard wall function failed at Mach 2 (2026-12-09).
            lines += ["KIND_TURB_MODEL= SST", "PRANDTL_TURB= 0.85",
                      f"FREESTREAM_TURBULENCEINTENSITY= {float(getattr(study.gas, 'turb_intensity', 0.01)):.9g}",
                      "FREESTREAM_TURB2LAMVISCRATIO= 10.0"]
        lines += ["KIND_TURB_MODEL= NONE"] if not turb else []
        lines += ["INIT_OPTION= TD_CONDITIONS", "FREESTREAM_OPTION= TEMPERATURE_FS",
                  "VISCOSITY_MODEL= CONSTANT_VISCOSITY", f"MU_CONSTANT= {float(study.gas.mu):.9g}",
                  "CONDUCTIVITY_MODEL= CONSTANT_PRANDTL", f"PRANDTL_LAM= {float(study.gas.Pr):.9g}"]
    lines += [
        f"FREESTREAM_PRESSURE= {p:.9g}", f"FREESTREAM_TEMPERATURE= {T:.9g}",
        "MESH_FILENAME= mesh.su2", "MESH_FORMAT= SU2",
        "NUM_METHOD_GRAD= WEIGHTED_LEAST_SQUARES",
    ]
    if visc and structured:
        # A structured, wall-resolved hexahedral grid (flowstudio/plate2d.py, the flat-plate benchmarks B1 / B2):
        # Roe + MUSCL + Venkatakrishnan limiter with an adaptive CFL - on the laminar Mach 2 plate (coarse grid,
        # 2026-12-14) settled in about 150 iterations with c_f within 1-3 % of the similarity solution and the wall
        # temperature exact; the JST / CFL 2 set-up below had not settled after 1500 iterations. (On isotropic
        # tetrahedra the same Roe set-up smears the layer - see below - so it is used on such grids only.)
        lines += ["CONV_NUM_METHOD_FLOW= ROE", "MUSCL_FLOW= YES", "ENTROPY_FIX_COEFF= 0.0",
                  "SLOPE_LIMITER_FLOW= VENKATAKRISHNAN", "VENKAT_LIMITER_COEFF= 0.05",
                  "TIME_DISCRE_FLOW= EULER_IMPLICIT", "CFL_NUMBER= 5", "CFL_ADAPT= YES",
                  "CFL_ADAPT_PARAM= ( 0.5, 1.2, 5, 200 )",
                  "LINEAR_SOLVER= FGMRES", "LINEAR_SOLVER_PREC= ILU", "LINEAR_SOLVER_ERROR= 1e-6",
                  "LINEAR_SOLVER_ITER= 25"]
        if turb:
            lines += ["CONV_NUM_METHOD_TURB= SCALAR_UPWIND", "MUSCL_TURB= NO", "TIME_DISCRE_TURB= EULER_IMPLICIT"]
    elif visc:
        # Viscous set-up, from the Mach 2 flat-plate benchmark (2026-12-08, 721 000 tetrahedra of 0.05 mm, friction
        # force: OpenFOAM 152 uN, thin-layer theory 135 uN):
        #   Roe + MUSCL + limiter (the inviscid set-up)   69 uN, converged - the upwind dissipation, which scales
        #                                                 with the speed of sound, smears the boundary layer on
        #                                                 faces that are not aligned with the wall
        #   L2ROE, or Roe without limiter                 diverged
        #   JST, dissipation (0.5, 0.02), CFL 4           about 145 uN, but oscillating, residual rising
        #   JST, dissipation (0.5, 0.04), CFL 2           104 uN, converges steadily          <- used
        # The adaptive CFL of the inviscid set-up (up to 50) diverged after about 1000 iterations.
        # So SU2's wall friction depends on its numerical dissipation at this mesh size: it does NOT confirm
        # OpenFOAM's friction, and the cross-check says so (pressures and mass flows are compared as before).
        lines += ["CONV_NUM_METHOD_FLOW= JST", "MUSCL_FLOW= NO", "JST_SENSOR_COEFF= ( 0.5, 0.04 )",
                  "TIME_DISCRE_FLOW= EULER_IMPLICIT", "CFL_NUMBER= 2", "CFL_ADAPT= NO",
                  "LINEAR_SOLVER= FGMRES", "LINEAR_SOLVER_PREC= ILU", "LINEAR_SOLVER_ERROR= 1e-6",
                  "LINEAR_SOLVER_ITER= 25"]
    else:
        lines += ["CONV_NUM_METHOD_FLOW= ROE", "MUSCL_FLOW= YES",
                  "SLOPE_LIMITER_FLOW= VENKATAKRISHNAN", "VENKAT_LIMITER_COEFF= 0.05", "ENTROPY_FIX_COEFF= 0.1",
                  "TIME_DISCRE_FLOW= EULER_IMPLICIT", "CFL_NUMBER= 2", "CFL_ADAPT= YES",
                  "CFL_ADAPT_PARAM= ( 0.5, 1.2, 1.0, 50 )",
                  "LINEAR_SOLVER= FGMRES", "LINEAR_SOLVER_PREC= ILU", "LINEAR_SOLVER_ERROR= 1e-4",
                  "LINEAR_SOLVER_ITER= 10"]
    lines += [f"ITER= {iters}"]
    if visc:
        # Viscous runs are not stopped on the residual: SU2's CFL adaptation cuts the time step when the boundary
        # layer forms, the residual per step falls with it, and the run "converged" after 123 iterations with the
        # wall shear 40 % low (flat-plate benchmark, 2026-12-08). A test on the change of the drag coefficient
        # stopped it just as early (the coefficient refers to 1 m2, so its changes are tiny numbers). A viscous
        # run therefore always does all its iterations.
        lines += ["CONV_FIELD= RMS_DENSITY", "CONV_RESIDUAL_MINVAL= -30", "CONV_STARTITER= 10"]
    else:
        lines += ["CONV_FIELD= RMS_DENSITY", f"CONV_RESIDUAL_MINVAL= {gas_residual_target(study, plan):.3f}",
                  "CONV_STARTITER= 10"]
    lines += [
        # the walls: friction (viscous gas), and the drag of front and rear for flow around a part. SU2 lists no friction in
        # its history, so a viscous run writes the walls every eighth of its iterations: whether the friction had settled
        # was never looked at (gas_check.su2_moving; the plate's was still falling by 1.7 % - found 2026-12-25)
        "OUTPUT_FILES= ( RESTART_ASCII, PARAVIEW" + (", SURFACE_PARAVIEW )" if visc or study.type == "external" else " )"),
        "VOLUME_FILENAME= flow", "SURFACE_FILENAME= surface_flow",
        f"OUTPUT_WRT_FREQ= 100000, 100000, {max(iters // 8, 1)}" if visc else "OUTPUT_WRT_FREQ= 100000",
        "VOLUME_OUTPUT= ( COORDINATES, SOLUTION, PRIMITIVE )",
        "SCREEN_OUTPUT= ( INNER_ITER, RMS_DENSITY, RMS_ENERGY, DRAG, AVG_CFL )",
        "HISTORY_OUTPUT= ( ITER, RMS_RES, AERO_COEFF, FLOW_COEFF, FLOW_COEFF_SURF )",
        "CONV_FILENAME= history", "TABULAR_FORMAT= CSV",
    ]
    lines += ["WRT_SURFACE_OVERWRITE= NO"] if visc else []
    for p_old in glob.glob(os.path.join(workdir, "surface_flow*.vtu")):      # (an earlier run's walls are not this one's)
        os.remove(p_old)
    if study.type == "external":
        e = study.external
        ax, sg = int(plan["axis"]), float(plan["sign"])
        # SU2 free-stream direction: (cos(aoa) cos(beta), sin(beta), sin(aoa) cos(beta))
        aoa, beta = {(0, 1): (0, 0), (0, -1): (180, 0), (1, 1): (0, 90), (1, -1): (0, -90), (2, 1): (90, 0),
                     (2, -1): (-90, 0)}[(ax, int(sg))]
        body, ideal = part_markers(workdir)                 # (Ideal faces of the part: a boundary of their own)
        part = ", ".join(body + ideal)
        lines += [f"MACH_NUMBER= {e.speed / a:.9g}", f"AOA= {aoa}", f"SIDESLIP_ANGLE= {beta}",
                  "MARKER_FAR= ( inlet, outlet, farfield )",
                  f"MARKER_MONITORING= ( {part} )", f"MARKER_PLOTTING= ( {part} )",
                  f"REF_AREA= {plan['Aref_mm2'] * 1e-6:.9g}", "REF_LENGTH= 1.0"]
        # no-slip adiabatic walls in a viscous gas; without viscosity every face is frictionless
        lines += ["MARKER_HEATFLUX= ( body, 0.0 )"] if visc and body else []
        lines += [f"MARKER_EULER= ( {', '.join(ideal if visc else body + ideal)} )"] if ideal or not visc else []
    else:
        # a duct whose walls are all Ideal has no default wall
        walls = [m for m in ("walls",) if m in (mesh_markers(workdir) or ["walls"])]
        tot, sup_in, outl, sup_out, euler, faces = [], [], [], [], ([] if visc else list(walls)), {}
        m_init = 0.3
        ip = np.asarray(plan["inside_mm"])
        for i, b in enumerate(study.boundaries):
            name = f"bc{i}"
            # every face that is no wall of the part: with them the walls' own area, and so their absolute force, is known
            # (SU2 counts its forces from the reference pressure; gas_check._su2_duct)
            faces[name] = {"area_m2": fcase.face_area(surf, b.faces) * 1e-6,
                           "out_m2": [float(x) * 1e-6 for x in fcase.area_vectors(surf, b.faces).sum(0)]}
            if b.kind.startswith("inlet") and not _same_way(surf, b.faces):
                raise ValueError(f"the inlet '{b.name or name}' stands on faces that point in different directions, and SU2 takes "
                                 "one direction for an inlet. Give each of them its own inlet condition.")
            if b.kind == "inlet_total":
                n = -fcase.face_normal(surf, b.faces, ip)                # into the fluid
                tot.append(f"{name}, {T:.9g}, {b.value:.9g}, {n[0]:.9g}, {n[1]:.9g}, {n[2]:.9g}")
            elif b.kind == "inlet_velocity":
                v = -fcase.face_normal(surf, b.faces, ip) * abs(b.value)
                sup_in.append(f"{name}, {T:.9g}, {p:.9g}, {v[0]:.9g}, {v[1]:.9g}, {v[2]:.9g}")
                m_init = abs(b.value) / a
                d0 = v / np.linalg.norm(v)
            elif b.kind == "outlet_pressure":
                outl.append(f"{name}, {b.value:.9g}")
            elif b.kind == "outlet_supersonic" and visc and not any(bb.kind == "inlet_total" for bb in study.boundaries):
                # viscous: the boundary layer leaves subsonically, and extrapolating everything there (SU2's
                # supersonic outlet) let a disturbance grow until the flat-plate run diverged after ~1000
                # iterations at any CFL (2026-12-08). SU2's pressure outlet imposes the pressure only where the
                # outflow is subsonic and extrapolates where it is supersonic.
                outl.append(f"{name}, {p:.9g}")
            elif b.kind == "outlet_supersonic":
                sup_out.append(name)
                res = [bb.value for bb in study.boundaries if bb.kind == "inlet_total"]
                if res:              # reservoir-driven flow: a very low back pressure starts the nozzle; SU2's
                    sup_out.pop()    # outlet imposes nothing once the outflow is supersonic
                    outl.append(f"{name}, {fgas.START_VACUUM * max(res):.9g}")
            elif b.kind == "slip_wall":
                euler.append(name)
            else:
                raise ValueError(f"SU2 cross-check: boundary type {b.kind} not available for compressible gas flow")
        lines.append(f"MACH_NUMBER= {m_init:.9g}")
        if sup_in:                                     # start from the supersonic inlet state
            ax = int(np.argmax(np.abs(d0)))
            aoa, beta = {(0, 1): (0, 0), (0, -1): (180, 0), (1, 1): (0, 90), (1, -1): (0, -90), (2, 1): (90, 0),
                         (2, -1): (-90, 0)}[(ax, 1 if d0[ax] > 0 else -1)]
            lines += [f"AOA= {aoa}", f"SIDESLIP_ANGLE= {beta}",
                      "MARKER_SUPERSONIC_INLET= ( " + ", ".join(sup_in) + " )"]
        if tot:
            lines += ["INLET_TYPE= TOTAL_CONDITIONS", "MARKER_INLET= ( " + ", ".join(tot) + " )"]
        if outl:
            lines.append("MARKER_OUTLET= ( " + ", ".join(outl) + " )")
        if sup_out:
            lines.append("MARKER_SUPERSONIC_OUTLET= ( " + ", ".join(sup_out) + " )")
        if visc and walls:
            lines.append("MARKER_HEATFLUX= ( walls, 0.0 )")
        if euler:
            lines.append("MARKER_EULER= ( " + ", ".join(euler) + " )")
        with open(os.path.join(workdir, "openings.json"), "w", encoding="utf-8") as fh:
            json.dump(faces, fh)
        lines += [f"MARKER_MONITORING= ( {', '.join(walls) or 'NONE'} )",
                  f"MARKER_PLOTTING= ( {', '.join(walls) or 'NONE'} )",
                  "MARKER_ANALYZE= ( " + ", ".join(f"bc{i}" for i, b in enumerate(study.boundaries)
                                                   if b.kind != "slip_wall") + " )",
                  "MARKER_ANALYZE_AVERAGE= AREA", "REF_AREA= 1.0", "REF_LENGTH= 1.0"]
    open(os.path.join(workdir, "su2.cfg"), "w").write("\n".join(lines) + "\n")


def residual_target(study, plan) -> float:
    """Where a liquid's run stops: log10 of the mass (kg/s) that a cell still gains, over all cells. SU2 does not relate it to
    the flow. 1e-11, used for every study until 2026-12-25, is 1e-4 of the flow through one cell of a 10 mm pipe at 1 mm/s;
    in a channel of 0.1 mm that flow itself is 1e-11 kg/s, and the run ended at its tenth iteration as converged. Now a
    millionth of the flow through one cell, and never less strict than before (the lower end is the rounding of the numbers)."""
    flow = study.fluid_obj().density * abs(float(plan.get("U") or 0.0)) * (crosscheck_size(study, plan) * 1e-3) ** 2
    return float(max(min(-11.0, np.log10(max(flow, 1e-300)) - 6.0), -19.5))


def write_cfg(study, plan, workdir, iters=3000, surf=None, grad="GREEN_GAUSS"):
    """grad: SU2's gradient method of the incompressible solver. GREEN_GAUSS is what every flow benchmark was
    verified with; WEIGHTED_LEAST_SQUARES is for meshes moved onto a deformed wall (structural/fsi.py), where
    Green-Gauss with unlimited reconstruction can diverge - see run()."""
    if getattr(study, "gas", None) is not None and study.gas.enabled:
        return write_cfg_gas(study, plan, workdir, iters=max(iters, gas_iterations(study)), surf=surf)
    fl = study.fluid_obj()
    if not fl.newtonian:
        raise ValueError("SU2 cross-check supports Newtonian fluids only")
    turb = plan["regime"] == "turbulent"
    lines = [
        "SOLVER= " + ("INC_RANS" if turb else "INC_NAVIER_STOKES"),
        "KIND_TURB_MODEL= " + ("SST" if turb else "NONE"),
        "MATH_PROBLEM= DIRECT", "RESTART_SOL= NO",
        "INC_NONDIM= DIMENSIONAL", "INC_DENSITY_MODEL= CONSTANT", f"INC_DENSITY_INIT= {fl.density:.9g}",
        "INC_ENERGY_EQUATION= NO", "VISCOSITY_MODEL= CONSTANT_VISCOSITY", f"MU_CONSTANT= {fl.viscosity:.9g}",
        "MESH_FILENAME= mesh.su2", "MESH_FORMAT= SU2",
        f"NUM_METHOD_GRAD= {grad}", "CONV_NUM_METHOD_FLOW= FDS", "MUSCL_FLOW= YES", "SLOPE_LIMITER_FLOW= NONE",
        "TIME_DISCRE_FLOW= EULER_IMPLICIT", "CFL_NUMBER= 50", "CFL_ADAPT= YES", "CFL_ADAPT_PARAM= ( 0.5, 1.5, 10, 1e4 )",
        "LINEAR_SOLVER= FGMRES", "LINEAR_SOLVER_PREC= ILU", "LINEAR_SOLVER_ERROR= 1e-6", "LINEAR_SOLVER_ITER= 30",
        f"ITER= {iters}", "CONV_FIELD= RMS_PRESSURE", f"CONV_RESIDUAL_MINVAL= {residual_target(study, plan):.3f}",
        "CONV_STARTITER= 10",
        "OUTPUT_FILES= ( RESTART_ASCII, PARAVIEW )", "VOLUME_FILENAME= flow", "OUTPUT_WRT_FREQ= 100000",
        "SCREEN_OUTPUT= ( INNER_ITER, RMS_PRESSURE, RMS_VELOCITY-X, FORCE_X, FORCE_Y, FORCE_Z )",
        "HISTORY_OUTPUT= ( ITER, RMS_RES, AERO_COEFF, FLOW_COEFF, FLOW_COEFF_SURF )",
        "CONV_FILENAME= history", "TABULAR_FORMAT= CSV",
    ]
    if turb:
        lines += ["CONV_NUM_METHOD_TURB= SCALAR_UPWIND", "MUSCL_TURB= NO", "TIME_DISCRE_TURB= EULER_IMPLICIT"]
    if study.type == "external":
        e = study.external
        d = np.asarray(e.direction, float)
        d = d / np.linalg.norm(d)
        U = d * e.speed
        body, ideal = part_markers(workdir)
        lines += [f"INC_VELOCITY_INIT= ( {U[0]:.9g}, {U[1]:.9g}, {U[2]:.9g} )",
                  "INC_INLET_TYPE= VELOCITY_INLET",
                  f"MARKER_INLET= ( inlet, 0.0, {e.speed:.9g}, {d[0]:.9g}, {d[1]:.9g}, {d[2]:.9g} )",
                  "INC_OUTLET_TYPE= PRESSURE_OUTLET", "MARKER_OUTLET= ( outlet, 0.0 )",
                  "MARKER_EULER= ( " + ", ".join(["farfield"] + ideal) + " )",
                  f"MARKER_MONITORING= ( {', '.join(body + ideal)} )",
                  f"MARKER_PLOTTING= ( {', '.join(body + ideal)} )",
                  f"REF_AREA= {plan['Aref_mm2'] * 1e-6:.9g}", "REF_LENGTH= 1.0",
                  f"INC_DENSITY_REF= {fl.density:.9g}", f"INC_VELOCITY_REF= {e.speed:.9g}"]
        lines += [f"MARKER_HEATFLUX= ( {m}, 0.0 )" for m in body]
        if turb:
            lines += ["FREESTREAM_TURBULENCEINTENSITY= 0.05", "FREESTREAM_TURB2LAMVISCRATIO= 10"]
    else:
        from flowstudio import case as fcase
        inl, outl, kinds, slips, ops = [], [], [], [], {}
        # a duct whose walls are all Ideal has no no-slip wall
        walls = [m for m in ("walls",) if m in (mesh_markers(workdir) or ["walls"])]
        uin = plan.get("U", 0.0)
        whole = True                         # every condition stands on one flat opening
        for i, b in enumerate(study.boundaries):
            name = f"bc{i}"
            if b.kind != "slip_wall":        # for the force on the walls (crosscheck.su2_wall_force)
                nv = fcase.face_normal(surf, b.faces, np.asarray(plan["inside_mm"]))
                ops[name] = {"area_m2": fcase.face_area(surf, b.faces) * 1e-6, "normal": [float(x) for x in nv]}
                flat = _same_way(surf, b.faces)
                whole = whole and flat and len(fcase.opening_areas(surf, b.faces)) == 1
                if b.kind.startswith("inlet") and not flat:
                    # SU2 takes one direction for a whole inlet: it was given the average of all faces, for two inlets
                    # that face each other nearly nothing, and both solvers then "disagreed" (found 2026-12-25)
                    raise ValueError(f"the inlet '{b.name or name}' stands on faces that point in different directions, "
                                     "and SU2 takes one direction for an inlet. Give each of them its own inlet "
                                     "condition.")
            if b.kind.startswith("inlet"):
                # SU2 velocity inlet: magnitude normal to the face; flow-rate inlets -> mean velocity
                a = fcase.face_area(surf, b.faces) * 1e-6
                n = -fcase.face_normal(surf, b.faces, np.asarray(plan["inside_mm"]))      # into the fluid
                # (only walls with friction hold the fluid at the rim. The Ideal walls were counted too until 2026-12-25: a
                # tee between two of them started with 37 % too much flow, ran to the iteration limit without settling, and
                # was then solved once more with the right speed)
                ratio = inlet_area_ratio(os.path.join(workdir, "mesh.su2"), name, ["walls"])
                if b.kind == "inlet_velocity":
                    v = b.value
                elif b.kind == "inlet_volume_flow":
                    v = b.value / 60000.0 / a
                else:
                    v = b.value / fl.density / a
                inl.append(f"{name}, 0.0, {v * ratio:.9g}, {n[0]:.9g}, {n[1]:.9g}, {n[2]:.9g}")
            elif b.kind == "outlet_pressure":
                outl.append(f"{name}, {b.value:.9g}")
                kinds.append("PRESSURE_OUTLET")
            elif b.kind == "outlet_volume_flow":
                # SU2 raises or lowers the pressure of this opening until the wanted mass flow (kg/s) leaves through it
                outl.append(f"{name}, {b.value / 60000.0 * fl.density:.9g}")
                kinds.append("MASS_FLOW_OUTLET")
            elif b.kind == "slip_wall":
                slips.append(name)
            else:
                raise ValueError(f"SU2 cross-check: boundary type {b.kind} not supported")
        if slips:                  # one option line for all of them (two symmetry planes wrote the option twice)
            lines.append("MARKER_EULER= ( " + ", ".join(slips) + " )")
        lines += ["INC_VELOCITY_INIT= ( 0.0, 0.0, 0.0 )", "INC_INLET_TYPE= " + ", ".join(["VELOCITY_INLET"] * len(inl)),
                  "MARKER_INLET= ( " + ", ".join(inl) + " )",
                  "INC_OUTLET_TYPE= " + ", ".join(kinds),
                  "MARKER_OUTLET= ( " + ", ".join(outl) + " )",
                  f"MARKER_MONITORING= ( {', '.join(walls + slips)} )",
                  "MARKER_ANALYZE= ( " + ", ".join(ops) + " )",
                  "MARKER_ANALYZE_AVERAGE= AREA", f"INC_DENSITY_REF= {fl.density:.9g}",
                  f"INC_VELOCITY_REF= {max(uin, 1e-6):.9g}", "REF_AREA= 1.0"]
        lines += [f"MARKER_HEATFLUX= ( {m}, 0.0 )" for m in walls]
        op = os.path.join(workdir, "openings.json")
        if os.path.exists(op):               # (of an earlier run in this folder)
            os.remove(op)
        if whole:                            # an average over several openings gives no force on the walls
            with open(op, "w", encoding="utf-8") as fh:
                json.dump(ops, fh)
    open(os.path.join(workdir, "su2.cfg"), "w").write("\n".join(lines) + "\n")


def run(workdir, threads=8, on_line=None, _retry=0):
    exe = find_su2()
    if not exe:
        raise RuntimeError("SU2 not found (expected in %USERPROFILE%\\SU2\\v8.6.0\\bin)")
    t0 = time.time()
    env = dict(os.environ, OMP_NUM_THREADS=str(threads))
    from ...core import runctl              # inside a run: Stop ends SU2, its lines are signs of life
    with open(os.path.join(workdir, "su2.log"), "w") as log, runctl.stage("SU2"):
        p = runctl.popen([exe, "-t", str(threads), "su2.cfg"], cwd=workdir, stdout=subprocess.PIPE,
                         stderr=subprocess.STDOUT, text=True, env=env, creationflags=NOWIN, errors="replace")
        for line in p.stdout:
            log.write(line)
            runctl.touch()
            if on_line:
                on_line(line.rstrip())
        rc = p.wait()
        runctl.checkpoint()                 # a stopped run ends here, not with "SU2 failed"
    if rc != 0:
        tail = open(os.path.join(workdir, "su2.log"), errors="replace").read()[-2500:]
        cfg_path = os.path.join(workdir, "su2.cfg")
        cfg = open(cfg_path).read()
        if ("diverged" in tail and "SLOPE_LIMITER_FLOW= NONE" in cfg
                and "NUM_METHOD_GRAD= GREEN_GAUSS" in cfg and _retry < 1):
            # Unlimited second-order reconstruction with Green-Gauss gradients can run away on a distorted mesh (seen
            # 2026-12-09 on a pipe mesh moved onto a deformed wall: the residual stalls near 1e-8 and grows from
            # ~iteration 300, with any CFL cap; whether it does depends on the mesh to its last digit - the release
            # pass of 2026-12-11 diverged on a mesh whose size differed in the 10th digit from one that converged).
            # First retry: weighted-least-squares gradients, still unlimited. On the three deformed-tube meshes at
            # hand (one that had converged with Green-Gauss, two that had diverged) this converged to 1e-11 in 422-425
            # iterations (2026-12-12), where the limiter below stalled near 1e-8 with the inlet pressure still
            # creeping after 3000 iterations (and a limiter frozen after 300 iterations diverged).
            open(cfg_path, "w").write(cfg.replace("NUM_METHOD_GRAD= GREEN_GAUSS",
                                                  "NUM_METHOD_GRAD= WEIGHTED_LEAST_SQUARES"))
            if on_line:
                on_line("SU2 diverged - running again with least-squares gradients")
            return (time.time() - t0) + run(workdir, threads, on_line, _retry=1)
        if "diverged" in tail and "SLOPE_LIMITER_FLOW= NONE" in cfg and _retry < 2:
            # Last resort: the Venkatakrishnan limiter; the caller still judges the result (a run that stops on its
            # iteration limit is reported as not converged).
            open(cfg_path, "w").write(cfg.replace("SLOPE_LIMITER_FLOW= NONE",
                                                  "SLOPE_LIMITER_FLOW= VENKATAKRISHNAN\nVENKAT_LIMITER_COEFF= 0.05"))
            if on_line:
                on_line("SU2 diverged - running again with a slope limiter")
            return (time.time() - t0) + run(workdir, threads, on_line, _retry=2)
        raise RuntimeError(f"SU2 failed (rc {rc}):\n{tail}")
    return time.time() - t0


def run_calibrated(study, plan, workdir, surf, threads=8, iters=3000, on_line=None, tol=0.002,
                   grad="GREEN_GAUSS"):
    """Internal flow: run, compare the delivered inlet mass flow with the specified one, rescale the
    imposed inlet speeds and rerun until they agree within tol (SU2's vertex-based scheme loses the
    flow through the inlet rim nodes that also belong to the no-slip walls)."""
    fl = study.fluid_obj()
    targets = {}
    for i, b in enumerate(study.boundaries):
        if b.kind == "inlet_velocity":
            from flowstudio import case as fcase
            targets[f"bc{i}"] = b.value * fcase.face_area(surf, b.faces) * 1e-6 * fl.density
        elif b.kind == "inlet_volume_flow":
            targets[f"bc{i}"] = b.value / 60000.0 * fl.density
        elif b.kind == "inlet_mass_flow":
            targets[f"bc{i}"] = b.value
    write_cfg(study, plan, workdir, iters=iters, surf=surf, grad=grad)
    total = 0.0
    for attempt in range(4):
        total += run(workdir, threads, on_line)
        if not targets or study.type != "internal":
            return total
        h, it_done = history(workdir)
        if it_done >= iters - 1 and "SLOPE_LIMITER_FLOW= VENKATAKRISHNAN" in open(os.path.join(workdir, "su2.cfg")).read():
            # it diverged, was retried with the limiter (su2.run) and stopped on its iteration limit: not converged,
            # so its flow rate is no basis for a calibration (the caller reports the run as not converged)
            return total
        worst, scale = 0.0, {}
        for k, tgt in targets.items():
            got = abs(h.get(f"Avg_Massflow({k})", tgt))
            scale[k] = tgt / got if got > 0 else 1.0
            worst = max(worst, abs(scale[k] - 1))
        if worst <= tol:
            return total
        if attempt == 3:
            # the last run stands as run (its cfg unchanged); say it, do not rescale without a run (2026-12-13)
            if on_line:
                on_line(f"SU2 inlet flow calibration did not settle within {tol * 100:g} % after 4 runs "
                        f"(last mismatch {worst * 100:.2g} %)")
            return total
        cfg = open(os.path.join(workdir, "su2.cfg")).read().splitlines()
        for j, line in enumerate(cfg):
            if line.startswith("MARKER_INLET="):
                parts = [p.strip() for p in line.split("=", 1)[1].strip(" ()").split(",")]
                for q in range(0, len(parts), 6):
                    if parts[q] in scale:
                        parts[q + 2] = f"{float(parts[q + 2]) * scale[parts[q]]:.9g}"
                cfg[j] = "MARKER_INLET= ( " + ", ".join(parts) + " )"
        open(os.path.join(workdir, "su2.cfg"), "w").write("\n".join(cfg) + "\n")
        if on_line:
            on_line(f"SU2 inlet flow calibration: scaling inlet speeds by {scale}")
    return total


def history_table(workdir):
    """(names, rows of numbers) of SU2's whole history."""
    with open(os.path.join(workdir, "history.csv"), newline="") as fh:
        rows = list(csv.reader(fh))
    return [h.strip().strip('"') for h in rows[0]], np.array([[float(x) for x in r] for r in rows[1:]])


def history(workdir):
    path = os.path.join(workdir, "history.csv")
    with open(path, newline="") as fh:
        rows = list(csv.reader(fh))
    head = [h.strip().strip('"') for h in rows[0]]
    last = [float(x) for x in rows[-1]]
    return dict(zip(head, last)), len(rows) - 1


def morph(mesh_path, displacement_at, moving=("walls",)):
    """Move an SU2 mesh onto a deformed wall (two-way coupling): the nodes of the `moving` markers are displaced by
    displacement_at(points in mm) -> (n, 3) mm - the same field that moved OpenFOAM's walls - every other boundary node
    stays (as in OpenFOAM, where only wall nodes move), and the interior nodes follow by a harmonic extension (graph
    Laplacian over the tetrahedra's edges, boundary displacement held). Small wall movements only. Rewrites the file
    in place; returns the largest wall displacement (mm)."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    with open(mesh_path) as fh:
        lines = fh.read().splitlines()
    ip = next(i for i, l in enumerate(lines) if l.startswith("NPOIN="))
    n = int(lines[ip].split("=")[1].split()[0])
    P = np.array([[float(x) for x in lines[ip + 1 + k].split()[:3]] for k in range(n)])
    ie = next(i for i, l in enumerate(lines) if l.startswith("NELEM="))
    ne = int(lines[ie].split("=")[1].split()[0])
    E = np.array([[int(x) for x in lines[ie + 1 + k].split()[1:5]] for k in range(ne)
                  if lines[ie + 1 + k].split()[0] == "10"])
    bnd, mov = set(), set()
    i, tag = 0, None
    while i < len(lines):
        if lines[i].startswith("MARKER_TAG="):
            tag = lines[i].split("=")[1].strip()
        if lines[i].startswith("MARKER_ELEMS="):
            m = int(lines[i].split("=")[1])
            for k in range(m):
                ids = [int(x) for x in lines[i + 1 + k].split()[1:]]
                bnd.update(ids)
                if tag in moving:
                    mov.update(ids)
            i += m
        i += 1
    if not mov:
        raise RuntimeError(f"SU2 mesh morph: no marker {moving} in {mesh_path}")
    b = np.array(sorted(bnd))
    mv = np.isin(b, np.array(sorted(mov)))
    db = np.zeros((len(b), 3))
    db[mv] = np.asarray(displacement_at(P[b[mv]] * 1000.0), float) / 1000.0      # the file is in metres
    pairs = np.vstack([E[:, [a, c]] for a in range(4) for c in range(a + 1, 4)])
    pairs = np.vstack([pairs, pairs[:, ::-1]])
    A = sp.coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(n, n)).tocsr()
    A.data[:] = 1.0
    Lp = sp.diags(np.asarray(A.sum(1)).ravel()) - A
    free = np.setdiff1d(np.arange(n), b)
    D = np.zeros((n, 3))
    D[b] = db
    if len(free):
        Lff = Lp[free][:, free].tocsc()
        rhs = -Lp[free][:, b] @ db
        lu = spla.splu(Lff)
        D[free] = lu.solve(np.asarray(rhs))
    Q = P + D
    for k in range(n):
        parts = lines[ip + 1 + k].split()
        lines[ip + 1 + k] = f"{Q[k, 0]:.15e} {Q[k, 1]:.15e} {Q[k, 2]:.15e} " + " ".join(parts[3:])
    with open(mesh_path, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    return float(np.abs(db).max() * 1000.0)


def mesh_from_foam(vtk_dir, out_path):
    """SU2 mesh (metres) from OpenFOAM's own mesh as exported by foamToVTK (vtk_dir = the case's VTK folder: the
    volume file plus one folder per patch). The cells are OpenFOAM's (hexahedra, and the tetrahedra / pyramids /
    prisms foamToVTK makes of split polyhedra); the boundary faces are taken from the volume cells themselves (so
    markers and cells always match) and each is given the name of the nearest OpenFOAM patch face. Used for the gas
    cross-check of wall friction: on the same mesh the two codes are compared, not two meshes (SU2's own isotropic
    tetrahedra gave a friction that depended on the scheme's dissipation by a factor of two, 2026-12-08).
    Returns (n cells, {marker: n faces})."""
    import glob as _glob
    import pyvista as pv
    from scipy.spatial import cKDTree
    vols = [p for p in _glob.glob(os.path.join(vtk_dir, "*.vtk"))]
    if not vols:
        raise RuntimeError(f"no OpenFOAM volume export in {vtk_dir}")
    m = pv.read(max(vols, key=os.path.getsize))
    pts = np.asarray(m.points, float)
    cd = m.cells_dict
    allowed = {10: 4, 12: 8, 13: 6, 14: 5}
    if set(cd) - set(allowed):
        raise RuntimeError(f"cell types {sorted(set(cd) - set(allowed))} cannot be written for SU2")
    surf = m.extract_surface(pass_pointid=True, nonlinear_subdivision=0, algorithm="dataset_surface")
    oid = np.asarray(surf.point_data["vtkOriginalPointIds"], int)
    faces = []
    f = np.asarray(surf.faces)
    i = 0
    while i < len(f):
        n = int(f[i])
        faces.append(oid[f[i + 1:i + 1 + n]])
        i += n + 1
    cen = np.array([pts[q].mean(0) for q in faces])
    labels, centres = [], []
    for d in sorted(os.listdir(vtk_dir)):
        sub = os.path.join(vtk_dir, d)
        if not os.path.isdir(sub):
            continue
        fs = _glob.glob(os.path.join(sub, "*.vtk"))
        if not fs:
            continue
        s = pv.read(max(fs, key=os.path.getmtime))
        c = np.asarray(s.cell_centers().points, float)
        centres.append(c)
        labels += [d] * len(c)
    tree = cKDTree(np.vstack(centres))
    dist, idx = tree.query(cen)
    h = float(np.ptp(pts, axis=0).max())
    if dist.max() > 0.05 * h:
        raise RuntimeError("a boundary face of the OpenFOAM mesh is not on any patch")
    groups = {}
    for k, j in enumerate(idx):
        groups.setdefault(labels[j], []).append(k)
    L = ["NDIME= 3", f"NELEM= {sum(len(v) for v in cd.values())}"]
    e = 0
    for t, conn in cd.items():
        for row in conn:
            L.append(f"{t} " + " ".join(str(int(x)) for x in row) + f" {e}")
            e += 1
    L.append(f"NPOIN= {len(pts)}")
    L += [f"{p[0]:.15e} {p[1]:.15e} {p[2]:.15e} {k}" for k, p in enumerate(pts)]
    L.append(f"NMARK= {len(groups)}")
    for name, ks in groups.items():
        L += [f"MARKER_TAG= {name}", f"MARKER_ELEMS= {len(ks)}"]
        for k in ks:
            q = faces[k]
            L.append(("5 " if len(q) == 3 else "9 ") + " ".join(str(int(x)) for x in q))
    bad = [len(faces[k]) for k in range(len(faces)) if len(faces[k]) not in (3, 4)]
    if bad:
        raise RuntimeError(f"{len(bad)} boundary faces with {sorted(set(bad))} corners")
    with open(out_path, "w") as fh:
        fh.write("\n".join(L) + "\n")
    return e, {k: len(v) for k, v in groups.items()}


# Viscous gas: SU2 on OpenFOAM's own mesh (mesh_from_foam) instead of its own isotropic tetrahedra - set from the
# laminar flat-plate result (tests/verify_flow_plate.py); False = SU2's own mesh as before.
# Measured 2026-12-09 (Mach 2 laminar plate, OpenFOAM's 293,472 hex cells, 2000 iterations, density residual
# 1e-10.5): SU2 friction 170.0 uN against OpenFOAM's 152 uN on the SAME cells (+12 %; thin-layer theory 135 uN plus a
# few % for the leading-edge interaction). The identical mesh does not bring the two solvers together, so the
# switch stays off and viscous-gas friction stays UNVERIFIED in the app (it is judged against the benchmark instead).
FOAM_MESH_FOR_VISCOUS_GAS = False


def crosscheck_mesh(study, plan, workdir, foam_vtk_dir=None):
    """Make SU2's mesh for the cross-check of a Flow study: OpenFOAM's own cells for a viscous gas (when switched on
    and the OpenFOAM export exists), else SU2's own body-fitted tetrahedra. Returns a one-line description."""
    gas = getattr(study, "gas", None)
    # a turbulent gas needs the wall-resolved prism layers, which only OpenFOAM's mesh has
    turb = gas is not None and getattr(gas, "turbulence", "laminar") == "kOmegaSST"
    if ((FOAM_MESH_FOR_VISCOUS_GAS or turb) and gas is not None and gas.enabled and getattr(gas, "viscous", False)
            and foam_vtk_dir and os.path.isdir(foam_vtk_dir)):
        os.makedirs(workdir, exist_ok=True)
        from ...core.vtk_safe import off_thread           # (VTK reading: not in a worker thread, 2026-12-13)
        n, groups = off_thread(mesh_from_foam, foam_vtk_dir, os.path.join(workdir, "mesh.su2"))
        return f"SU2 mesh: OpenFOAM's own {n} cells, markers {sorted(groups)}"
    return make_mesh(study, plan, workdir, h_surf=crosscheck_size(study, plan))
