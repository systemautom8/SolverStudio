"""Elmer solver of the flutter study (structural/flutter.py): partitioned fluid-structure interaction in 2-D with
Elmer's own solvers (CSC, ElmerSolver 26.1 native Windows build) - written as an Elmer user would set the case up.

* FlowSolve: incompressible Navier-Stokes, stabilised equal-order elements, ALE (the convection uses the velocity
  relative to the mesh velocity, Elmer Models Manual 2.2.3); BDF2 in time; "Calculate Loads" gives the nodal forces.
* ElasticSolve: finite elasticity, Elmer's default law Sigma = lambda/2 tr(C - I) I + mu (C - I) (St. Venant-
  Kirchhoff, Models Manual (7.2)), plane strain; Bossak in time with Elmer's default alpha -0.05 (alpha 0, Newmark's
  average acceleration, keeps a step-to-step zigzag of the flap undamped: in FSI2 it grew with the flutter and blew
  the run up at t = 13.1 s; -0.05 damps it by ~5-10 % a step and the 1.9 Hz flutter mode by 1e-5 of critical, CSM3's
  1.1 Hz swing by 3e-7); loaded by the flow - over time with "FSI BC = True"
  (the flow solution's stress on the deformed surface), in a steady run with the flow's consistent nodal loads
  ("Displacement i Load = Opposes Flow Solution Loads i", Elmer's fsi_beam_nodalforce test).
* MeshSolve: the fluid mesh follows the flap (Mesh Update = Equals Displacement on the interface), linear-elastic
  mesh motion; it gives the Mesh Velocity, which is the fluid's wall velocity on the interface (Velocity =
  Equals Mesh Velocity) and the mesh velocity of FlowSolve's ALE convection. Its second-order formula
  ("Compute Mesh Velocity Order = 2", MeshSolve.F90) is (x(n+1) - 4/3 x(n) + 1/3 x(n-1)) / dt - two thirds of the
  BDF2 derivative (3 x(n+1) - 4 x(n) + x(n-1)) / (2 dt): the wall moved the fluid at 2/3 of the flap's speed (found
  2026-12-14 in the stopped FSI2 run: fluid velocity at A / BDF2 derivative of A's displacement = 0.6668 over
  t = 5 - 7.5 s; the flutter grew 1.6 times as fast as in FEniCSx and settled 45 % too high). MeshSolve is given
  the time step 2/3 dt ("Timestep Scale", MainUtils.F90 - dt appears in MeshSolve only in that formula), so the
  formula returns the BDF2 derivative.
The three are iterated inside every time step by Elmer's coupled-system loop ("Steady State Max Iterations") until
each changes by less than its tolerance; over time the FLOW is under-relaxed between those iterations ("Steady State
Relaxation Factor" of FlowSolve - the flap reads the relaxed flow). The flap's displacement is never relaxed: Elmer's
solvers move the mesh by their unrelaxed solution and undo the move with the relaxed one, so the difference stays in
the mesh (FSI1 with the displacement relaxed 0.5: uy -18 %; nothing relaxed: -0.1 %).
Steady cases (FSI1, CFD1, CSM1): Elmer's steady coupled loop the same way.

Outputs: SaveScalars after every step - the displacement at point A's node, the nodal flow loads summed once over
every node of the cylinder and the flap's wetted boundary (SaveScalars' "boundary sum ... over bc save scalars": the
force of the walls on the fluid; the force on the body is minus that); VTU files for the animation frames.
"""
from __future__ import annotations

import glob
import math
import os
import re

import numpy as np

from .run_elmer import find_elmer, read_vtu, elmer_threads

TAGS = dict(inlet=1, outlet=2, walls=3, cylinder=4, interface=5, root=6)


def _num(x):
    return f"{float(x):.12e}"


def submesh(m, mode):
    """The part of the mesh a mode solves: fsi everything; cfd the fluid (the flap's surface is a wall); csm the flap.
    Returns (dict X, tri, tri_tag, edges, edge_tag, A, corners in the part's own numbering, old -> new node map)."""
    X, tri, tt = np.asarray(m["X"]), np.asarray(m["tri"]), np.asarray(m["tri_tag"])
    E, et = np.asarray(m["edges"]), np.asarray(m["edge_tag"])
    if mode == "fsi":
        keep_t, keep_e = np.ones(len(tri), bool), np.ones(len(E), bool)
    elif mode == "cfd":
        keep_t, keep_e = tt == 1, et != TAGS["root"]
    else:
        keep_t, keep_e = tt == 2, np.isin(et, [TAGS["root"], TAGS["interface"]])
    tri, tt, E, et = tri[keep_t], tt[keep_t], E[keep_e], et[keep_e]
    used = np.unique(np.concatenate([tri.ravel(), E.ravel()]))
    new = -np.ones(len(X), np.int64)
    new[used] = np.arange(len(used))
    A = int(m["A"])
    if mode == "csm":
        tt = np.ones_like(tt)                    # the flap alone: body 1 (Elmer numbers its sections from 1)
    out = dict(X=X[used], tri=new[tri], tri_tag=tt, edges=new[E], edge_tag=et,
               A=int(new[A]) if new[A] >= 0 else -1,
               corners=np.array([new[c] for c in np.asarray(m["corners"]) if new[c] >= 0], np.int64))
    return out, new


def write_mesh(m, folder):
    """Elmer mesh files: 306 triangles (body 1 fluid, 2 flap), 203 boundary edges with their parent triangles (both
    parents on the interface - FSI BC reads the flow element there)."""
    os.makedirs(folder, exist_ok=True)
    X, tri, tt = np.asarray(m["X"]), np.asarray(m["tri"]), np.asarray(m["tri_tag"])
    E, et = np.asarray(m["edges"]), np.asarray(m["edge_tag"])
    with open(os.path.join(folder, "mesh.nodes"), "w") as fh:
        fh.write("".join(f"{i + 1} -1 {x:.15e} {y:.15e} 0.0\n" for i, (x, y) in enumerate(X)))
    with open(os.path.join(folder, "mesh.elements"), "w") as fh:
        fh.write("".join(f"{k + 1} {int(b)} 306 " + " ".join(str(int(n) + 1) for n in t) + "\n"
                         for k, (t, b) in enumerate(zip(tri, tt))))
    par = {}
    for k, t in enumerate(tri):
        for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            par.setdefault((min(a, b), max(a, b)), []).append(k + 1)
    rows = []
    for b, (e, tag) in enumerate(zip(E, et)):
        ps = par.get((min(e[0], e[1]), max(e[0], e[1])), [])
        if not ps:
            raise RuntimeError(f"Elmer mesh: boundary edge {b} has no parent triangle")
        p1, p2 = ps[0], (ps[1] if len(ps) > 1 else 0)
        rows.append(f"{b + 1} {int(tag)} {p1} {p2} 203 {e[0] + 1} {e[1] + 1} {e[2] + 1}\n")
    with open(os.path.join(folder, "mesh.boundary"), "w") as fh:
        fh.write("".join(rows))
    with open(os.path.join(folder, "mesh.header"), "w") as fh:
        fh.write(f"{len(X)} {len(tri)} {len(E)}\n2\n306 {len(tri)}\n203 {len(E)}\n")


def inflow_matc(p, steady):
    """Velocity 1 at the inlet: the parabolic profile x the smooth start (MATC; tx(0) time, tx(1) y)."""
    H, U = float(p["H"]), float(p["U"])
    a = 1.5 * U * 4.0 / (H * H)
    ramp = float(p.get("ramp", 2.0))
    if steady:
        return f'  Velocity 1 = Variable Coordinate 2\n    Real MATC "{_num(a)}*tx*({_num(H)}-tx)"\n'
    if ramp <= 0:
        return f'  Velocity 1 = Variable Coordinate 2\n    Real MATC "{_num(a)}*tx*({_num(H)}-tx)"\n'
    pi = "3.141592653589793"
    fac = (f"((tx(0)<{_num(ramp)})*0.5*(1-cos({pi}*tx(0)/{_num(ramp)}))+(tx(0)>={_num(ramp)}))")
    return (f'  Velocity 1 = Variable Time, Coordinate 2\n'
            f'    Real MATC "{_num(a)}*tx(1)*({_num(H)}-tx(1))*{fac}"\n')


def sif(p, m, mode, opts):
    """The solver input file. Solvers are numbered in the order they run inside a coupled iteration: flow, flap,
    mesh, then the outputs."""
    steady = p["kind"] == "steady"
    rho_f, mu_f = float(p["rho_f"]), float(p["rho_f"]) * float(p["nu_f"])
    rho_s, mu_s, nu_s = float(p["rho_s"]), float(p["mu_s"]), float(p["nu_s"])
    E_s = 2.0 * mu_s * (1.0 + nu_s)
    g = float(p.get("g", 0.0))
    fluid, solid = mode in ("fsi", "cfd"), mode in ("fsi", "csm")
    A = int(m["A"]) + 1
    corners = [int(c) + 1 for c in np.asarray(m["corners"])]
    L = ['Header', '  CHECK KEYWORDS Warn', '  Mesh DB "." "mesh"', '  Results Directory "out"', 'End', '',
         'Simulation', '  Max Output Level = 4', '  Coordinate System = Cartesian 2D']
    if steady:
        L += ['  Simulation Type = Steady State', f'  Steady State Max Iterations = {opts["ss_max"]}',
              '  Steady State Min Iterations = 2', '  Output Intervals = 1']
    else:
        n, n_last, every = opts["n_steps"], opts["n_last"], opts["every"]
        L += ['  Simulation Type = Transient', '  Timestepping Method = BDF', '  BDF Order = 2',
              f'  Timestep Intervals(2) = {n - n_last} {n_last}',
              f'  Timestep Sizes(2) = {_num(p["dt"])} {_num(p["dt"])}',
              f'  Output Intervals(2) = {n + 1} {every}', f'  Steady State Max Iterations = {opts["ss_max"]}',
              '  Steady State Min Iterations = 2']
    L += ['End', '', 'Constants', 'End', '']
    # solver numbers
    num, k = {}, 1
    for name, on in (("flow", fluid), ("flap", solid), ("mesh", mode == "fsi"), ("points", True),
                     ("forces", fluid), ("output", True)):
        if on:
            num[name] = k
            k += 1
    zones = opts.get("zones", []) if mode == "fsi" else []
    if fluid:
        L += ['Body 1', '  Name = "fluid"', '  Equation = 1', '  Material = 1', '  Initial Condition = 1', 'End', '']
        for k, _E in enumerate(zones):
            L += [f'Body {3 + k}', f'  Name = "fluid near the flap {k + 1}"', '  Equation = 1', f'  Material = {3 + k}',
                  '  Initial Condition = 1', 'End', '']
    sb = 2 if fluid else 1                      # the flap's Body / Equation / Material number
    if solid:
        L += [f'Body {sb}', '  Name = "flap"', f'  Equation = {sb}', f'  Material = {sb}', '  Initial Condition = 1'] + \
             (['  Body Force = 1'] if g else []) + ['End', '']
    L += ['Initial Condition 1', '  Velocity 1 = 0.0', '  Velocity 2 = 0.0', '  Pressure = 0.0',
          '  Displacement 1 = 0.0', '  Displacement 2 = 0.0', 'End', '']
    if fluid:
        L += ['Material 1', '  Name = "fluid"', f'  Density = {_num(rho_f)}', f'  Viscosity = {_num(mu_f)}',
              '  ! Youngs Modulus / Poisson Ratio: the mesh motion only (MeshSolve) - fictional, stiffer near the flap']
        L += ['  Youngs Modulus = 1.0', '  Poisson Ratio = 0.3', 'End', '']
    if solid:
        L += [f'Material {sb}', '  Name = "flap"', f'  Density = {_num(rho_s)}', f'  Youngs Modulus = {_num(E_s)}',
              f'  Poisson Ratio = {_num(nu_s)}', 'End', '']
    for k, E_k in enumerate(zones):
        L += [f'Material {3 + k}', f'  Name = "fluid, mesh stiffness {E_k:g}"', f'  Density = {_num(rho_f)}',
              f'  Viscosity = {_num(mu_f)}', f'  Youngs Modulus = {_num(E_k)}', '  Poisson Ratio = 0.3', 'End', '']
    if solid and g:
        L += ['Body Force 1', f'  Inertial Bodyforce 2 = Real {_num(-g)}', 'End', '']
    if fluid:
        act = [num["flow"]] + ([num["mesh"]] if "mesh" in num else [])
        L += ['Equation 1', f'  Active Solvers({len(act)}) = ' + " ".join(map(str, act)), 'End', '']
    if solid:
        L += [f'Equation {sb}', f'  Active Solvers(1) = {num["flap"]}', '  Plane Stress = False', 'End', '']
    direct = ['  Linear System Solver = Direct', '  Linear System Direct Method = UMFPack']
    if fluid:
        L += [f'Solver {num["flow"]}', '  Equation = Navier-Stokes', '  Procedure = "FlowSolve" "FlowSolver"',
              '  Variable = Flow Solution[Velocity:2 Pressure:1]', '  Stabilize = True',
              f'  Nonlinear System Max Iterations = {opts["flow_nl"]}',
              '  Nonlinear System Convergence Tolerance = 1.0e-8',
              '  Nonlinear System Newton After Iterations = 1', '  Nonlinear System Newton After Tolerance = 1.0e-1',
              f'  Steady State Convergence Tolerance = {_num(opts["ss_tol"])}', '  Calculate Loads = True'] + \
             ([f'  Steady State Relaxation Factor = {_num(opts["relax"])}'] if mode == "fsi" and opts["relax"] < 1
              else []) + (['  Steady State Aitken Relaxation = Logical True'] if opts.get("aitken") else []) + (direct if opts.get("flow_ls", "direct") == "direct" else
                          ['  Linear System Solver = Iterative', '  Linear System Iterative Method = BiCGStabl',
                           '  BiCGStabl Polynomial Degree = 4', '  Linear System Preconditioning = ILU1',
                           '  Linear System Max Iterations = 500', '  Linear System Convergence Tolerance = 1.0e-10',
                           '  Linear System Abort Not Converged = False']) + ['End', '']
    if solid:
        L += [f'Solver {num["flap"]}', '  Equation = "Nonlinear elasticity"',
              '  Procedure = "ElasticSolve" "ElasticSolver"', '  Variable = -dofs 2 Displacement'] + \
             ([] if steady else ['  Time Derivative Order = 2', f'  Bossak Alpha = {_num(opts["bossak"])}']) + \
             ['  Nonlinear System Max Iterations = 30', '  Nonlinear System Convergence Tolerance = 1.0e-9',
              '  Nonlinear System Newton After Iterations = 1', '  Nonlinear System Newton After Tolerance = 1.0',
              f'  Steady State Convergence Tolerance = {_num(opts["ss_tol"])}'] + \
             direct + ['End', '']
    if mode == "fsi":
        L += [f'Solver {num["mesh"]}', '  Equation = Mesh Update', '  Procedure = "MeshSolve" "MeshSolver"',
              '  Linear System Refactorize = Logical False',
              f'  Steady State Convergence Tolerance = {_num(opts["ss_tol"])}'] + \
             ([] if steady else ['  Compute Mesh Velocity Order = Integer 2'] +
              (['  Timestep Scale = Real 0.6666666666666666'] if opts.get("mv_fix", True) else [])) + \
             direct + ['End', '']
    when = "After All" if steady else "After Timestep"
    # the values at point A's node (displacement over time)
    L += [f'Solver {num["points"]}', f'  Exec Solver = {when}', '  Equation = "SaveA"',
          '  Procedure = "SaveData" "SaveScalars"', '  Filename = "points.dat"', '  Variable 1 = Time']
    kk = 2
    pts = [A] if A > 0 else corners[:1]                 # point A (on the flap's surface: in every part's mesh)
    if solid:
        L += [f'  Variable {kk} = Displacement 1', f'  Variable {kk + 1} = Displacement 2']
        kk += 2
    if fluid:
        L += [f'  Variable {kk} = Flow Solution Loads 1', f'  Variable {kk + 1} = Flow Solution Loads 2']
        kk += 2
    L += [f'  Save Points({len(pts)}) = ' + " ".join(map(str, pts)), 'End', '']
    if fluid:
        L += [f'Solver {num["forces"]}', f'  Exec Solver = {when}', '  Equation = "SaveForces"',
              '  Procedure = "SaveData" "SaveScalars"', '  Filename = "forces.dat"', '  Variable 1 = Time',
              '  Variable 2 = Flow Solution Loads 1', '  Operator 2 = boundary sum',
              '  Variable 3 = Flow Solution Loads 2', '  Operator 3 = boundary sum', 'End', '']
    L += [f'Solver {num["output"]}', '  Exec Solver = After Saving' if not steady else '  Exec Solver = After All',
          '  Equation = "ResultOutput"', '  Procedure = "ResultOutputSolve" "ResultOutputSolver"',
          '  Output File Name = "frame"', '  Vtu Format = True', '  Binary Output = True', '  Save Geometry Ids = True',
          'End', '']
    # boundary conditions (sections numbered 1.. in order, each naming its mesh boundary)
    bcs = []
    if fluid:
        bcs.append(['  Name = "inlet"', f'  Target Boundaries(1) = {TAGS["inlet"]}',
                    inflow_matc(p, steady).rstrip("\n"), '  Velocity 2 = 0.0'] +
                   (['  Mesh Update 1 = 0.0', '  Mesh Update 2 = 0.0'] if mode == "fsi" else []))
        bcs.append(['  Name = "outlet"', f'  Target Boundaries(1) = {TAGS["outlet"]}'] +
                   (['  Mesh Update 1 = 0.0', '  Mesh Update 2 = 0.0'] if mode == "fsi" else []))
        bcs.append(['  Name = "walls"', f'  Target Boundaries(1) = {TAGS["walls"]}', '  Velocity 1 = 0.0',
                    '  Velocity 2 = 0.0'] + (['  Mesh Update 1 = 0.0', '  Mesh Update 2 = 0.0'] if mode == "fsi" else []))
        bcs.append(['  Name = "cylinder"', f'  Target Boundaries(1) = {TAGS["cylinder"]}', '  Velocity 1 = 0.0',
                    '  Velocity 2 = 0.0'] + (['  Mesh Update 1 = 0.0', '  Mesh Update 2 = 0.0'] if mode == "fsi" else []) +
                   ['  Save Scalars = True'])
    if mode == "fsi":
        if opts.get("load", "nodal") == "nodal":
            # the flow's consistent nodal forces on the wetted nodes, handed to the flap with the opposite sign
            # (Elmer's fem/tests/fsi_beam_nodalforce: "This does the same thing as "Fsi BC" except on a discrete level")
            load = ['  Displacement 1 Load = Opposes "Flow Solution Loads 1"',
                    '  Displacement 2 Load = Opposes "Flow Solution Loads 2"', '  FSI BC = Logical False']
        else:
            load = ['  FSI BC = True']
        bcs.append(['  Name = "interface"', f'  Target Boundaries(1) = {TAGS["interface"]}'] + load +
                   ['  Mesh Update 1 = Equals Displacement 1', '  Mesh Update 2 = Equals Displacement 2'] +
                   (['  Velocity 1 = 0.0', '  Velocity 2 = 0.0'] if steady else
                    ['  Velocity 1 = Equals Mesh Velocity 1', '  Velocity 2 = Equals Mesh Velocity 2']) +
                   ['  Save Scalars = True'])
    elif mode == "cfd":
        bcs.append(['  Name = "flap surface (rigid)"', f'  Target Boundaries(1) = {TAGS["interface"]}',
                    '  Velocity 1 = 0.0', '  Velocity 2 = 0.0', '  Save Scalars = True'])
    if solid:
        bcs.append(['  Name = "root"', f'  Target Boundaries(1) = {TAGS["root"]}', '  Displacement 1 = 0.0',
                    '  Displacement 2 = 0.0'])
    for i, b in enumerate(bcs):
        L += [f'Boundary Condition {i + 1}'] + b + ['End', '']
    return "\n".join(L) + "\n"


# MeshSolve's (fictional) Young's modulus in the fluid, by zone: the cells near the flap are stiffer, so they keep
# their shape and the far cells take the strain. Zones are separate fluid bodies of the mesh (3, 4, ...), each with a
# constant modulus: a MATC expression of the coordinates gave the same kind of field but is evaluated at every
# assembly - 1.5 s a coupled iteration on the coarse FSI2 mesh.
ZONES = ((1.0, 100.0), (3.0, 10.0))           # (distance to the flap in flap thicknesses, modulus); beyond: 1.0


def zone_of(m, p):
    """Body id of every triangle: 2 flap, 1 far fluid, 3, 4, ... the fluid zones of ZONES (nearest first)."""
    X, tri, tt = np.asarray(m["X"]), np.asarray(m["tri"]), np.asarray(m["tri_tag"])
    c = X[tri[:, :3]].mean(axis=1)
    cx, cy, r, h = (float(p[k]) for k in ("cx", "cy", "r", "flap_h"))
    xa = cx + r + float(p["flap_l"])
    # distance to the flap's rectangle (x0 .. xa, cy - h/2 .. cy + h/2)
    x0 = cx
    dx = np.maximum.reduce([x0 - c[:, 0], np.zeros(len(c)), c[:, 0] - xa])
    dy = np.maximum(np.abs(c[:, 1] - cy) - h / 2, 0.0)
    d = np.hypot(dx, dy)
    body = np.where(tt == 2, 2, 1)
    for k, (dist, _E) in reversed(list(enumerate(ZONES))):
        body = np.where((tt == 1) & (d < dist * h), 3 + k, body)
    return body


def read_scalars(path):
    """SaveScalars output -> (column names, rows (k, n))."""
    names = []
    with open(path + ".names", encoding="utf-8", errors="replace") as fh:
        on = False
        for line in fh:
            if "Variables in columns" in line or "Data on different columns" in line:
                on = True
                continue
            if on:
                mm = re.match(r"\s*(\d+)\s*:\s*(.*)$", line)
                if mm:
                    names.append(mm.group(2).strip())
    rows = []
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.strip():
                rows.append([float(x) for x in line.split()])
    return names, np.asarray(rows, float)


MV_TOL = 0.02     # the mesh velocity at A must be the BDF2 derivative of A's displacement within 2 %


def mesh_velocity_ratio(workdir, node, dt, first=3):
    """Median over the recorded steps of (Elmer's mesh velocity at the node) / (BDF2 derivative of the node's
    displacement), in the direction the node moves most; None while there is too little motion to tell. Guards the
    2/3 correction of MeshSolve's formula (module docstring): a later Elmer with the formula fixed would show 1.5."""
    try:
        names, D = read_scalars(os.path.join(workdir, "out", "points.dat"))
    except (OSError, ValueError):
        return None
    D = np.atleast_2d(D)
    if len(D) < first + 3:
        return None
    col = {nm.lower(): i for i, nm in enumerate(names)}

    def c(word):
        key = next((k for k in col if k.endswith(f"{word} at node {node}")), None)
        return None if key is None else D[:, col[key]]
    best = None
    for comp in (1, 2):
        u, mv = c(f"displacement {comp}"), c(f"mesh velocity {comp}")
        if u is None or mv is None:
            return None
        u, mv = u[first - 1:], mv[first - 1:]
        bdf2 = (3 * u[2:] - 4 * u[1:-1] + u[:-2]) / (2 * dt)
        if best is None or np.abs(bdf2).max() > np.abs(best[0]).max():
            best = (bdf2, mv[2:])
    bdf2, mv = best
    s = np.abs(bdf2) > 1e-3 * np.abs(bdf2).max()
    if s.sum() < 5 or np.abs(bdf2).max() <= 0:
        return None
    return float(np.median(mv[s] / bdf2[s]))


def run(p, mesh_path, workdir, log=None, frames=60, f_guess=None, relax=None, flow_nl=None, ss_max=None,
        ss_tol=None, bossak=None, stiffen=True, load=None, flow_ls="direct", aitken=False, mv_fix=True):
    from . import flutter as F
    exe = find_elmer()
    if not exe:
        raise RuntimeError("ElmerSolver.exe not found (Elmer 26.1 in %USERPROFILE%\\ElmerFEM)")
    os.makedirs(workdir, exist_ok=True)
    full = dict(np.load(mesh_path))
    mode = F.mode_of(p)
    steady = p["kind"] == "steady"
    m, node_map = submesh(full, mode)                # the part this mode solves, in its own node numbering
    zones = []
    if mode == "fsi" and stiffen:
        m = dict(m)
        m["tri_tag"] = zone_of(m, p)
        zones = [E for _d, E in ZONES]
    write_mesh(m, os.path.join(workdir, "mesh"))
    # steady: the flow's consistent nodal loads on the flap, no relaxation (FSI1 within 0.35 % of every published
    # value); over time: "FSI BC" (the flap reads the flow's stress) with the FLOW under-relaxed between the coupled
    # iterations - the flap's own displacement must not be relaxed: Elmer's solvers move the mesh by their unrelaxed
    # solution and undo it with the relaxed one, so the difference stays in the mesh (found 2026-12-14: FSI1 with the
    # displacement relaxed 0.5 gave uy -18 % / -28 %, with nothing relaxed -0.1 %)
    if load is None:
        load = "nodal" if steady else "bc"
    # A flap about as light as the fluid moves so much fluid with it that every exchange overshoots the last one unless
    # the flow is relaxed strongly. FSI3 (density ratio 1), first steps, 2026-12-16: 0.5 and 0.2 (with or without
    # Aitken) diverge within 5 steps; 0.1 and 0.05 converge, 0.1 in half the iterations. FSI2 (ratio 10): 0.5.
    light = not steady and float(p["rho_s"]) < 5.0 * float(p["rho_f"])
    if relax is None:
        relax = 1.0 if steady else (0.1 if light else 0.5)
    opts = dict(relax=float(relax), flow_nl=int(flow_nl or (8 if steady else 1)),
                ss_max=ss_max or (300 if steady else 150 if light else 60), ss_tol=ss_tol or (1e-7 if steady else 1e-5),
                bossak=bossak if bossak is not None else -0.05, stiffen=stiffen, load=str(load), flow_ls=str(flow_ls),
                zones=zones, aitken=bool(aitken), mv_fix=bool(mv_fix))
    if not steady:
        dt, t_end = float(p["dt"]), float(p["t_end"])
        n = int(round(t_end / dt))
        span = 3.0 / f_guess if f_guess else 0.25 * t_end
        n_last = max(1, min(n - 1, int(round(span / dt))))
        opts.update(n_steps=n, n_last=n_last, every=max(1, int(round(n_last / max(frames, 1)))))
    for f in glob.glob(os.path.join(workdir, "out", "*")) + glob.glob(os.path.join(workdir, "*.dat*")):
        if os.path.isfile(f):
            os.remove(f)
    with open(os.path.join(workdir, "case.sif"), "w") as fh:
        fh.write(sif(p, m, mode, opts))
    with open(os.path.join(workdir, "ELMERSOLVER_STARTINFO"), "w") as fh:
        fh.write("case.sif\n1\n")
    env = dict(os.environ, ELMER_HOME=os.path.dirname(os.path.dirname(exe)), OMP_NUM_THREADS=str(elmer_threads()))
    env["PATH"] = os.path.dirname(exe) + os.pathsep + env.get("PATH", "")
    import time as _time
    t0 = _time.time()
    state = {"steps": 0, "ss": 0, "ss_step": 0, "max_ss": 0, "at_limit": 0, "last": _time.time()}
    n_total = opts.get("n_steps", 1)
    mv_guard = mode == "fsi" and not steady and opts.get("mv_fix", True)
    node_A = int(m["A"]) + 1

    def mv_check():
        """the fluid's wall velocity must be the flap's (BDF2) velocity - checked after 30 steps and at the end"""
        r = mesh_velocity_ratio(workdir, node_A, float(p["dt"]))
        if r is None:
            return None
        state["mv_ratio"] = r
        if abs(r - 1.0) > MV_TOL:
            raise RuntimeError(f"Elmer's mesh velocity is {r:.3f} times the flap's velocity (it must be 1): this "
                               f"Elmer's MeshSolve does not need the 2/3 time-step correction of flutter_elmer.py "
                               f"(mv_fix) - the run was stopped")
        return r

    def watch(line):
        if "ComputeChange: SS" in line and "navier-stokes" in line.lower() or \
                (mode == "csm" and "ComputeChange: SS" in line):
            state["ss"] += 1
            state["ss_step"] += 1
        mm = re.search(r"MAIN: Time:\s*(\d+)/(\d+):?\s+([0-9.Ee+-]+)", line)
        if mm:
            k = int(mm.group(1))
            if state["steps"]:
                state["max_ss"] = max(state["max_ss"], state["ss_step"])
            state["steps"] = k
            state["at_limit"] += int(state["ss_step"] >= int(opts["ss_max"]))
            state["ss_step"] = 0
            if mv_guard and "mv_ratio" not in state and k > 30:
                mv_check()
            if log is not None and (k % max(1, n_total // 200) == 0 or k == n_total):
                el = _time.time() - t0
                log(f"t={float(mm.group(3)):.5g} s ({k}/{mm.group(2)}) coupled iterations so far {state['ss']} "
                    f"elapsed={el:.0f}s eta={el / max(k, 1) * (n_total - k):.0f}s")

    rc, lines = _stream_watch([exe, "case.sif"], workdir, env, watch)
    with open(os.path.join(workdir, "elmer.log"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines[:300] + ["...", "(middle of the log left out)", "..."] + lines[-20000:]
                           if len(lines) > 20300 else lines))
    bad = [l for l in lines if (re.search(r"\bERROR\b|\bFatal\b", l, re.I) or re.search(r"\bNaN\b", l))
           and "ERROR CODE: 0" not in l.upper()]
    if rc != 0 or bad:
        raise RuntimeError("ElmerSolver failed: " + " | ".join((bad or lines)[-4:])[-900:])
    wall = _time.time() - t0

    def where(name):
        for d in (workdir, os.path.join(workdir, "out")):
            if os.path.isfile(os.path.join(d, name)):
                return os.path.join(d, name)
        raise RuntimeError(f"Elmer wrote no {name}: " + " | ".join(lines[-4:])[-600:])
    names, P_ = read_scalars(where("points.dat"))
    if not len(P_):
        raise RuntimeError("Elmer wrote no results (points.dat is empty)")
    P_ = np.atleast_2d(P_)
    col = {nm.lower(): i for i, nm in enumerate(names)}

    def pick(word, node):
        """the column "value: <word> at node <node>" (SaveScalars' Save Points saves every variable there)"""
        key = next((k for k in col if k.endswith(f"{word} at node {node}")), None)
        return P_[:, col[key]] if key is not None else None
    tkey = next((k for k in col if "time" in k.split(":")[-1].split()[:1]), None)
    if tkey is None:
        raise RuntimeError("Elmer: no time column in points.dat: " + "; ".join(names))
    t = P_[:, col[tkey]]
    A = int(m["A"]) + 1
    ux = pick("displacement 1", A)
    uy = pick("displacement 2", A)
    if ux is None:
        ux = np.zeros(len(t))
        uy = np.zeros(len(t))
    drag = np.zeros(len(t))
    lift = np.zeros(len(t))
    if mode != "csm":
        fn, Fr = read_scalars(where("forces.dat"))
        Fr = np.atleast_2d(Fr)
        fcol = [(nm.lower(), i) for i, nm in enumerate(fn)]
        sx = [i for nm, i in fcol if "loads 1" in nm and "sum" in nm]
        sy = [i for nm, i in fcol if "loads 2" in nm and "sum" in nm]
        if not sx or not sy:
            raise RuntimeError("Elmer: no boundary sums of the flow loads in forces.dat: " + "; ".join(fn))
        # "boundary sum ... over bc save scalars": the nodal loads summed once over every node of the flagged
        # boundaries (cylinder + flap; the two nodes they share count once) = the walls' force on the fluid;
        # minus that is the fluid's force on the body
        drag = -Fr[:, sx].sum(axis=1)
        lift = -Fr[:, sy].sum(axis=1)
    if mv_guard:
        mv_check()
    fr = read_frames(m, workdir, t, steady, p, opts.get("every", 1))
    # frames back on the full mesh's nodes (nodes outside the part: zero displacement, zero speed)
    keep = node_map >= 0
    u_full = np.zeros((len(fr["t"]), len(full["X"]), 2), np.float32)
    v_full = np.zeros((len(fr["t"]), len(full["X"])), np.float32)
    if len(fr["t"]):
        u_full[:, keep] = fr["u"][:, node_map[keep]]
        v_full[:, keep] = fr["vmag"][:, node_map[keep]]
    fr = dict(t=fr["t"], u=u_full, vmag=v_full)
    info = dict(cells=int(len(m["tri"])), nodes=int(len(m["X"])), steps=int(len(t)), wall_s=wall,
                coupled_iterations=int(state["ss"]), max_coupled_per_step=int(max(state["max_ss"], state["ss_step"])),
                steps_at_limit=int(state["at_limit"] + (state["ss_step"] >= int(opts["ss_max"]))),
                relax=opts["relax"], flow_nl=opts["flow_nl"], bossak=opts["bossak"])
    if "mv_ratio" in state:
        info["mesh_velocity_ratio"] = round(state["mv_ratio"], 5)
    info["summary"] = (f"{info['cells']} triangles, {info['nodes']} nodes, {info['steps']} records, "
                       f"{info['coupled_iterations']} coupled iterations (at most {info['max_coupled_per_step']} in a "
                       f"step), {wall:.0f} s" + (f", mesh velocity / flap velocity {info['mesh_velocity_ratio']:.4f}"
                                                 if "mesh_velocity_ratio" in info else ""))
    frames_path = os.path.join(workdir, "elmer_frames.npz")
    np.savez_compressed(frames_path, **fr)
    return dict(t=t.tolist(), ux=ux.tolist(), uy=uy.tolist(), drag=drag.tolist(), lift=lift.tolist(), info=info,
                frames=frames_path)


def _stream_watch(args, cwd, env, sink):
    """ElmerSolver through core.runctl, every output line to sink (progress); returns (rc, lines). The time-step and
    coupled-iteration lines also go to elmer_live.log as they come (a long run can be watched)."""
    import subprocess
    from ...core import runctl
    p = runctl.popen(args, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                     stdin=subprocess.DEVNULL)
    lines = []
    live = open(os.path.join(cwd, "elmer_live.log"), "w", encoding="utf-8")
    try:
        for raw in iter(p.stdout.readline, b""):
            line = raw.decode("utf-8", "replace").rstrip()
            lines.append(line)
            if "MAIN:" in line or "ComputeChange: SS" in line or "ERROR" in line or "WARNING" in line:
                live.write(line + "\n")
                live.flush()
            if len(lines) > 400000:                     # keep the log bounded on long runs
                del lines[:200000]
            runctl.touch()
            runctl.checkpoint()
            sink(line)
        p.wait()
    except BaseException:
        if p.poll() is None:
            runctl._kill_tree(p, runctl.current())
        raise
    finally:
        live.close()
        try:
            p.stdout.close()
        except OSError:
            pass
    runctl.checkpoint()
    return p.returncode, lines


def read_frames(m, workdir, t, steady, p, every=1):
    """The VTU frames -> dict(t, u (k, n, 2), vmag (k, n)) at the mesh's node order. The files are the run's last
    outputs, one every `every` steps, the last at the end time."""
    files = sorted(glob.glob(os.path.join(workdir, "out", "frame_t*.vtu")) or
                   glob.glob(os.path.join(workdir, "out", "frame*.vtu")),
                   key=lambda f: int(re.findall(r"(\d+)\.vtu$", f)[0]) if re.findall(r"(\d+)\.vtu$", f) else 0)
    X = np.asarray(m["X"])
    n = len(X)
    us, vs, ts = [], [], []
    for f in files:
        pts, arrs = read_vtu(f)
        low = {k.lower(): v for k, v in arrs.items()}
        gid = low.get("geometryids")
        idx = np.arange(len(pts)) if gid is None else np.asarray(gid, int).ravel() - 1
        u = np.zeros((n, 2))
        vm = np.zeros(n)
        for key in ("mesh update", "displacement"):
            a = low.get(key)
            if a is not None:
                a = np.asarray(a, float).reshape(len(pts), -1)
                sel = np.abs(a[:, :2]).sum(axis=1) > 0
                u[idx[sel]] = a[sel, :2]
        vel = low.get("velocity")
        if vel is not None:
            vel = np.asarray(vel, float).reshape(len(pts), -1)
            vm[idx] = np.hypot(vel[:, 0], vel[:, 1])
        us.append(u.astype(np.float32))
        vs.append(vm.astype(np.float32))
        num = re.findall(r"(\d+)\.vtu$", f)
        ts.append(float(num[0]) if num else 0.0)
    if not steady and len(files):
        dt = float(p["dt"])
        ts = list(float(np.asarray(t)[-1]) - dt * every * (len(files) - 1 - np.arange(len(files))))
    elif len(files):
        ts = [0.0] * len(files)
    for f in files:
        try:
            os.remove(f)
        except OSError:
            pass
    return dict(t=np.asarray(ts, float), u=np.asarray(us) if us else np.zeros((0, n, 2), np.float32),
                vmag=np.asarray(vs) if vs else np.zeros((0, n), np.float32))
