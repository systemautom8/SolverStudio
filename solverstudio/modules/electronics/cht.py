"""The conjugate option: the air around the parts solved as a flow, two-way coupled with the conduction in the parts.

Two independent codes on the same rectilinear grid:
  OpenFOAM v2412 (Windows build of the solver pack): chtMultiRegionSimpleFoam - finite volumes, one region per
      material (air, board, packages, pad, heat sink), split from cell zones by splitMeshRegions; the air laminar with
      Boussinesq buoyancy (equation of state "Boussinesq"); the regions joined by the coupled temperature condition
      (compressible::turbulentTemperatureCoupledBaffleMixed).
  Elmer: FlowSolve (stabilised Navier-Stokes, Boussinesq body force) in the air + HeatSolver (convection computed) in
      every body - finite elements, one mesh, the interfaces shared.
Benchmark: de Vahl Davis' differentially heated square cavity (tests/bench_electronics_thermal.py E7).

Units: SI (m, kg, s, W, K; temperatures in K inside the solvers).
"""
from __future__ import annotations

import glob
import math
import os
import re
import shutil
import subprocess
import sys

import numpy as np

from .grid import Grid, Box, SIDE_NODES
from . import foam_mesh as FM

G = 9.81
NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0


# ============================================================================== OpenFOAM plumbing
def foam_install():
    try:
        from flowstudio.foam import native_install
    except Exception:  # noqa: BLE001
        return None
    inst = native_install()
    if inst and os.path.isfile(os.path.join(inst["bin"], "chtMultiRegionSimpleFoam.exe")):
        return inst
    return None


def foam_run(inst, args, cwd, logname, timeout=None):
    """One OpenFOAM program (Windows build) through runctl (Stop / watchdog reach it). Returns its output."""
    from flowstudio.foam import native_env, native_exe
    from ...core import runctl
    r = runctl.run([native_exe(inst, args[0]), *[str(a) for a in args[1:]]], cwd=cwd, env=native_env(inst),
                   capture_output=True, text=True, errors="replace", timeout=timeout, creationflags=NOWIN,
                   stdin=subprocess.DEVNULL)
    out = (r.stdout or "") + (r.stderr or "")
    with open(os.path.join(cwd, logname), "w", encoding="utf-8", errors="replace") as fh:
        fh.write(out)
    if r.returncode != 0 or "FOAM FATAL" in out:
        tail = [l for l in out.splitlines() if l.strip()][-12:]
        raise RuntimeError(f"OpenFOAM {args[0]} failed: " + " | ".join(tail))
    return out


def _dict(entries, indent=0):
    """A nested Python dict as OpenFOAM dictionary text (values written as given)."""
    pad = " " * indent
    out = []
    for k, v in entries.items():
        if isinstance(v, dict):
            out.append(f"{pad}{k}\n{pad}{{\n{_dict(v, indent + 4)}{pad}}}\n")
        else:
            out.append(f"{pad}{k} {v};\n")
    return "".join(out)


def _write(path, cls, obj, body, loc=""):
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        fh.write(FM.header(cls, loc, obj) + body)


def fluid_thermo(ph):
    """The air: laminar, constant properties, Boussinesq density rho0 (1 - beta (T - T0))."""
    return _dict({"thermoType": {"type": "heRhoThermo", "mixture": "pureMixture", "transport": "const",
                                 "thermo": "hConst", "equationOfState": "Boussinesq", "specie": "specie",
                                 "energy": "sensibleEnthalpy"},
                  "dpdt": "no",
                  "mixture": {"specie": {"molWeight": "28.96"},
                              "equationOfState": {"rho0": f"{ph['rho']:.10g}", "T0": f"{ph['T0']:.10g}",
                                                  "beta": f"{ph['beta']:.10g}"},
                              "thermodynamics": {"Cp": f"{ph['cp']:.10g}", "Hf": "0"},
                              "transport": {"mu": f"{ph['mu']:.10g}", "Pr": f"{ph['Pr']:.10g}"}}})


def solid_thermo(k, rho=1000.0, cp=1000.0):
    """A solid region: constant properties; k a number (isotropic) or (kx, ky, kz) - anisotropic in the global axes."""
    if np.ndim(k) == 0 or len(set(np.round(np.asarray(k, float), 12))) == 1:
        kk = float(np.ravel(k)[0])
        return _dict({"thermoType": {"type": "heSolidThermo", "mixture": "pureMixture", "transport": "constIso",
                                     "thermo": "hConst", "equationOfState": "rhoConst", "specie": "specie",
                                     "energy": "sensibleEnthalpy"},
                      "mixture": {"specie": {"molWeight": "50"}, "transport": {"kappa": f"{kk:.10g}"},
                                  "thermodynamics": {"Hf": "0", "Cp": f"{cp:.10g}"},
                                  "equationOfState": {"rho": f"{rho:.10g}"}}})
    kx, ky, kz = (float(v) for v in k)
    return _dict({"thermoType": {"type": "heSolidThermo", "mixture": "pureMixture", "transport": "constAnIso",
                                 "thermo": "hConst", "equationOfState": "rhoConst", "specie": "specie",
                                 "energy": "sensibleEnthalpy"},
                  "mixture": {"specie": {"molWeight": "50"}, "transport": {"kappa": f"({kx:.10g} {ky:.10g} {kz:.10g})"},
                              "thermodynamics": {"Hf": "0", "Cp": f"{cp:.10g}"},
                              "equationOfState": {"rho": f"{rho:.10g}"}},
                  "coordinateSystem": {"type": "cartesian", "origin": "(0 0 0)",
                                       "rotation": {"type": "axes", "e1": "(1 0 0)", "e3": "(0 0 1)"}}})


FLUID_SCHEMES = _dict({"ddtSchemes": {"default": "steadyState"}, "gradSchemes": {"default": "Gauss linear"},
                       "divSchemes": {"default": "none", "div(phi,U)": "bounded Gauss linearUpwind grad(U)",
                                      "div(phi,K)": "bounded Gauss linear",
                                      "div(phi,h)": "bounded Gauss linearUpwind grad(h)",
                                      "div(phi,Ekp)": "bounded Gauss linear",
                                      "div(((rho*nuEff)*dev2(T(grad(U)))))": "Gauss linear"},
                       "laplacianSchemes": {"default": "Gauss linear corrected"},
                       "interpolationSchemes": {"default": "linear"}, "snGradSchemes": {"default": "corrected"}})
SOLID_SCHEMES = _dict({"ddtSchemes": {"default": "steadyState"}, "gradSchemes": {"default": "Gauss linear"},
                       "divSchemes": {"default": "none"}, "laplacianSchemes": {"default": "Gauss linear corrected"},
                       "interpolationSchemes": {"default": "linear"}, "snGradSchemes": {"default": "corrected"}})


def fluid_solution(tol, relax_u=0.3, relax_h=0.5, relax_p=0.7):
    return _dict({"solvers": {'"(rho|rhoFinal)"': {"solver": "PCG", "preconditioner": "DIC", "tolerance": "1e-9",
                                                    "relTol": "0"},
                              "p_rgh": {"solver": "GAMG", "smoother": "DIC", "tolerance": "1e-10", "relTol": "0.01"},
                              '"(U|h)"': {"solver": "PBiCGStab", "preconditioner": "DILU", "tolerance": "1e-10",
                                          "relTol": "0.05"}},
                  "SIMPLE": {"momentumPredictor": "yes", "nNonOrthogonalCorrectors": "0", "pRefCell": "0",
                             "pRefValue": "100000", "residualControl": {"p_rgh": f"{tol:g}", "U": f"{tol:g}",
                                                                         "h": f"{tol:g}"}},
                  "relaxationFactors": {"fields": {"rho": "1", "p_rgh": f"{relax_p:g}"},
                                        "equations": {"U": f"{relax_u:g}", "h": f"{relax_h:g}"}}})


def solid_solution(tol):
    return _dict({"solvers": {"h": {"solver": "PCG", "preconditioner": "DIC", "tolerance": "1e-10",
                                    "relTol": "0.05"}},
                  "SIMPLE": {"nNonOrthogonalCorrectors": "0", "residualControl": {"h": f"{tol:g}"}},
                  "relaxationFactors": {"equations": {"h": "0.9"}}})


def _field(path, cls, obj, dims, internal, patches, loc):
    bf = "".join(f"    {nm}\n    {{\n" + "".join(f"        {k} {v};\n" for k, v in d.items()) + "    }\n"
                 for nm, d in patches.items())
    _write(path, cls, obj, f"dimensions {dims};\n\ninternalField {internal};\n\nboundaryField\n{{\n{bf}}}\n", loc)


def _read_internal(path, n):
    """The cell values (internalField) of an ASCII OpenFOAM field file: (n,) scalar or (n, 3) vector."""
    txt = open(path, encoding="latin-1").read()
    m = re.search(r"internalField\s+uniform\s+([^;]+);", txt)
    if m:
        v = m.group(1).strip()
        if v.startswith("("):
            return np.tile(np.array(v.strip("()").split(), float), (n, 1))
        return np.full(n, float(v))
    m = re.search(r"internalField\s+nonuniform\s+List<(\w+)>\s*(\d+)\s*\((.*?)\)\s*;", txt, re.S)
    if not m:
        raise RuntimeError(f"cannot read {path}")
    body = m.group(3)
    if m.group(1) == "vector":
        return np.array(body.replace("(", " ").replace(")", " ").split(), float).reshape(-1, 3)
    return np.array(body.split(), float)


def _last_time(case):
    ts = []
    for d in os.listdir(case):
        try:
            if float(d) > 0:
                ts.append((float(d), d))
        except ValueError:
            pass
    return max(ts)[1] if ts else None


def _wall_heat(case, region, fo="whf"):
    """{patch: integral heat flow W} from the last line per patch of the wallHeatFlux function object."""
    files = glob.glob(os.path.join(case, "postProcessing", region, fo, "*", "wallHeatFlux.dat")) + \
        glob.glob(os.path.join(case, "postProcessing", fo, region, "*", "wallHeatFlux.dat")) + \
        glob.glob(os.path.join(case, "postProcessing", fo, "*", "wallHeatFlux.dat"))
    if not files:
        raise RuntimeError("OpenFOAM wrote no wall heat flux (postProcessing/.../wallHeatFlux.dat)")
    out = {}
    for line in open(sorted(files)[-1], encoding="latin-1"):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if len(f) >= 5:
            out[f[1]] = float(f[4])                 # Time patch min max integral
    return out


# ============================================================================== Elmer plumbing
def elmer_mesh(grid, folder, bnd_groups, scale=1e-3, body_of_cell=None):
    """Elmer mesh files of the grid: bodies = body_of_cell (1-based ids), boundaries = bnd_groups [(cells, sides,
    other cells or None)] - tag = index + 1; an interface face lists both parents."""
    os.makedirs(folder, exist_ok=True)
    P, H = grid.nodes * scale, grid.hexes
    bc = body_of_cell if body_of_cell is not None else np.ones(len(H), int)
    with open(os.path.join(folder, "mesh.nodes"), "w") as fh:
        fh.write("".join(f"{i + 1} -1 {p[0]:.12e} {p[1]:.12e} {p[2]:.12e}\n" for i, p in enumerate(P)))
    with open(os.path.join(folder, "mesh.elements"), "w") as fh:
        fh.write("".join(f"{e + 1} {int(bc[e])} 808 " + " ".join(str(int(n) + 1) for n in H[e]) + "\n"
                         for e in range(len(H))))
    rows, nb = [], 0
    for gi, (cells, sides, other) in enumerate(bnd_groups):
        quads = grid.quads(cells, sides)
        for j, (e, q) in enumerate(zip(cells, quads)):
            nb += 1
            p2 = int(other[j]) + 1 if other is not None else 0
            rows.append(f"{nb} {gi + 1} {int(e) + 1} {p2} 404 " + " ".join(str(int(n) + 1) for n in q) + "\n")
    with open(os.path.join(folder, "mesh.boundary"), "w") as fh:
        fh.write("".join(rows))
    with open(os.path.join(folder, "mesh.header"), "w") as fh:
        fh.write(f"{len(P)} {len(H)} {nb}\n2\n808 {len(H)}\n404 {nb}\n")


def elmer_run(workdir, sif, log="elmer.log"):
    from ..structural.run_elmer import find_elmer, elmer_threads
    from ...core import runctl
    exe = find_elmer()
    if not exe:
        raise RuntimeError("ElmerSolver.exe not found")
    with open(os.path.join(workdir, "case.sif"), "w") as fh:
        fh.write(sif)
    with open(os.path.join(workdir, "ELMERSOLVER_STARTINFO"), "w") as fh:
        fh.write("case.sif\n1\n")
    for f in glob.glob(os.path.join(workdir, "out", "*.vtu")):
        os.remove(f)
    env = dict(os.environ, ELMER_HOME=os.path.dirname(os.path.dirname(exe)), OMP_NUM_THREADS=str(elmer_threads()))
    env["PATH"] = os.path.dirname(exe) + os.pathsep + env.get("PATH", "")
    r = runctl.run([exe, "case.sif"], capture_output=True, text=True, cwd=workdir, env=env, errors="replace",
                   creationflags=NOWIN)
    out = (r.stdout or "") + "\n" + (r.stderr or "")
    with open(os.path.join(workdir, log), "w", encoding="utf-8") as fh:
        fh.write(out)
    if r.returncode != 0 or "ERROR" in out.upper().replace("ERROR CODE: 0", ""):
        bad = [l for l in out.splitlines() if "ERROR" in l.upper()][-5:]
        raise RuntimeError("ElmerSolver failed: " + " | ".join(bad or out.splitlines()[-5:]))
    vtus = sorted(glob.glob(os.path.join(workdir, "out", "*.vtu")))
    if not vtus:
        raise RuntimeError("Elmer wrote no results")
    return vtus[-1], out


def _vtu(path, name):
    from .solve import _vtu_point_array
    return _vtu_point_array(path, name)


def _vtu_vec(path, name):
    return _vtu(path, name).reshape(-1, 3)


# ============================================================================== de Vahl Davis cavity
def cavity_physics(Ra, Pr=0.71, L=0.1, dT=10.0, T0=300.0):
    """Air-like properties that give the Rayleigh number Ra in a cavity of side L (m) with wall difference dT:
    Ra = g beta dT L^3 / (nu alpha), beta = 1 / T0, Pr = nu / alpha, rho = 1."""
    beta = 1.0 / T0
    nu = math.sqrt(G * beta * dT * L ** 3 * Pr / Ra)
    cp = 1000.0
    rho = 1.0
    mu = rho * nu
    return {"Ra": Ra, "Pr": Pr, "L": L, "dT": dT, "T0": T0, "beta": beta, "nu": nu, "mu": mu, "cp": cp, "rho": rho,
            "k": mu * cp / Pr, "Th": T0 + dT / 2, "Tc": T0 - dT / 2}


def cavity_grid(n=64, grade=1.06, depth_mm=2.0):
    L = 100.0
    g = Grid([Box(0, (0, 0, 0), (L, L, depth_mm))], h=(L / n, L / n, depth_mm),
             grade=[{(0.0, L): grade}, {(0.0, L): grade}, None])
    return g


def _cavity_patch(cells, sides):
    return np.array([{0: "hot", 1: "cold", 2: "bottom", 3: "top", 4: "frontAndBack", 5: "frontAndBack"}[int(s)]
                     for s in sides])


def cavity_foam(Ra, workdir, n=64, grade=1.06, iters=6000, tol=1e-7, log=print):
    """de Vahl Davis on chtMultiRegionSimpleFoam (one fluid region): returns the hot wall's mean Nusselt number and
    the run's facts."""
    inst = foam_install()
    if inst is None:
        raise RuntimeError("OpenFOAM v2412 (Windows build, chtMultiRegionSimpleFoam) is not in the solver pack")
    ph = cavity_physics(Ra)
    case = os.path.join(workdir, f"foam_Ra{Ra:.0e}")
    shutil.rmtree(case, ignore_errors=True)
    g = cavity_grid(n, grade)
    FM.write(g, os.path.join(case, "constant", "fluid"), _cavity_patch)
    _write(os.path.join(case, "constant", "regionProperties"), "dictionary", "regionProperties",
           "regions\n(\n    fluid (fluid)\n    solid ()\n);\n", "constant")
    for loc in ("constant", "constant/fluid"):          # ESI's chtMultiRegion solvers read constant/g
        _write(os.path.join(case, *loc.split("/"), "g"), "uniformDimensionedVectorField", "g",
               f"dimensions [0 1 -2 0 0 0 0];\nvalue (0 {-G} 0);\n", loc)
    _write(os.path.join(case, "constant", "fluid", "thermophysicalProperties"), "dictionary",
           "thermophysicalProperties", fluid_thermo(ph), "constant/fluid")
    _write(os.path.join(case, "constant", "fluid", "turbulenceProperties"), "dictionary", "turbulenceProperties",
           "simulationType laminar;\n", "constant/fluid")
    _write(os.path.join(case, "constant", "fluid", "radiationProperties"), "dictionary", "radiationProperties",
           "radiation off;\nradiationModel none;\n", "constant/fluid")
    _write(os.path.join(case, "system", "controlDict"), "dictionary", "controlDict",
           _dict({"application": "chtMultiRegionSimpleFoam", "startFrom": "startTime", "startTime": "0",
                  "stopAt": "endTime", "endTime": str(iters), "deltaT": "1", "writeControl": "timeStep",
                  "writeInterval": str(iters), "purgeWrite": "1", "writeFormat": "ascii", "writePrecision": "12",
                  "runTimeModifiable": "false"}) +
           "functions\n{\n    whf\n    {\n        type wallHeatFlux;\n        libs (fieldFunctionObjects);\n"
           "        region fluid;\n        patches (hot cold);\n        writeControl writeTime;\n    }\n}\n", "system")
    for nm, body in (("fvSchemes", SOLID_SCHEMES), ("fvSolution", "")):
        _write(os.path.join(case, "system", nm), "dictionary", nm, body, "system")
    _write(os.path.join(case, "system", "fluid", "fvSchemes"), "dictionary", "fvSchemes", FLUID_SCHEMES, "system/fluid")
    _write(os.path.join(case, "system", "fluid", "fvSolution"), "dictionary", "fvSolution", fluid_solution(tol),
           "system/fluid")
    wall_T = {"hot": {"type": "fixedValue", "value": f"uniform {ph['Th']}"},
              "cold": {"type": "fixedValue", "value": f"uniform {ph['Tc']}"},
              "top": {"type": "zeroGradient"}, "bottom": {"type": "zeroGradient"}, "frontAndBack": {"type": "empty"}}
    walls = ("hot", "cold", "top", "bottom")
    z = os.path.join(case, "0", "fluid")
    _field(os.path.join(z, "T"), "volScalarField", "T", "[0 0 0 1 0 0 0]", f"uniform {ph['T0']}", wall_T, "0/fluid")
    _field(os.path.join(z, "U"), "volVectorField", "U", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
           dict({w: {"type": "noSlip"} for w in walls}, frontAndBack={"type": "empty"}), "0/fluid")
    _field(os.path.join(z, "p"), "volScalarField", "p", "[1 -1 -2 0 0 0 0]", "uniform 100000",
           dict({w: {"type": "calculated", "value": "uniform 100000"} for w in walls}, frontAndBack={"type": "empty"}),
           "0/fluid")
    _field(os.path.join(z, "p_rgh"), "volScalarField", "p_rgh", "[1 -1 -2 0 0 0 0]", "uniform 100000",
           dict({w: {"type": "fixedFluxPressure", "value": "uniform 100000"} for w in walls},
                frontAndBack={"type": "empty"}), "0/fluid")
    out = foam_run(inst, ["chtMultiRegionSimpleFoam"], case, "solver.log")
    it = [int(x) for x in re.findall(r"^Time = (\d+)", out, re.M)]
    conv = "converged in" in out or "reached convergence" in out.lower()
    q = _wall_heat(case, "fluid")
    depth = float(np.ptp(g.z)) * 1e-3
    Nu = abs(q["hot"]) / (depth * ph["k"] * ph["dT"])
    Nu_c = abs(q["cold"]) / (depth * ph["k"] * ph["dT"])
    log(f"OpenFOAM Ra {Ra:.0e}: {it[-1] if it else '?'} iterations, Nu hot {Nu:.5f}, cold {Nu_c:.5f}")
    return {"Nu": Nu, "Nu_cold": Nu_c, "iterations": it[-1] if it else 0, "converged": conv, "cells": len(g.hexes)}


def cavity_elmer(Ra, workdir, n=64, grade=1.06, log=print):
    """de Vahl Davis on Elmer: FlowSolve (Boussinesq) + HeatSolver on the same grid, front / back faces slip
    (Vz = 0); Nu from the heat loads at the hot wall's nodes."""
    ph = cavity_physics(Ra)
    wd = os.path.join(workdir, f"elmer_Ra{Ra:.0e}")
    shutil.rmtree(wd, ignore_errors=True)
    g = cavity_grid(n, grade)
    ec, es = g.exposed()
    groups = [(ec[es == s], es[es == s], None) for s in range(6)]
    elmer_mesh(g, os.path.join(wd, "mesh"), groups)
    big = len(g.nodes) > 20000
    S = ['Header', '  Mesh DB "." "mesh"', '  Results Directory "out"', 'End', '',
         'Simulation', '  Max Output Level = 3', '  Coordinate System = Cartesian 3D', '  Simulation Type = Steady State',
         '  Steady State Max Iterations = 400', '  Output Intervals = 0', 'End', '',
         'Constants', f'  Gravity(4) = 0 -1 0 {G}', 'End', '',
         'Body 1', '  Equation = 1', '  Material = 1', '  Body Force = 1', '  Initial Condition = 1', 'End', '',
         'Initial Condition 1', f'  Temperature = {ph["T0"]}', '  Velocity 1 = 0', '  Velocity 2 = 0',
         '  Velocity 3 = 0', '  Pressure = 0', 'End', '',
         'Material 1', f'  Density = {ph["rho"]}', f'  Viscosity = {ph["mu"]:.12e}',
         f'  Heat Conductivity = {ph["k"]:.12e}', f'  Heat Capacity = {ph["cp"]}',
         f'  Heat Expansion Coefficient = {ph["beta"]:.12e}', f'  Reference Temperature = {ph["T0"]}', 'End', '',
         'Body Force 1', '  Boussinesq = True', 'End', '',
         'Equation 1', '  Active Solvers(3) = 1 2 3', '  Convection = String "Computed"', 'End', '',
         'Solver 1', '  Equation = Navier-Stokes', '  Procedure = "FlowSolve" "FlowSolver"',
         '  Variable = Flow Solution[Velocity:3 Pressure:1]', '  Stabilization Method = Stabilized',
         '  Steady State Convergence Tolerance = 1.0e-8', '  Nonlinear System Max Iterations = 1',
         '  Nonlinear System Newton After Iterations = 3', '  Nonlinear System Newton After Tolerance = 1.0e-4',
         '  Nonlinear System Relaxation Factor = 0.8', '  Nonlinear System Convergence Tolerance = 1.0e-8'] + \
        (['  Linear System Solver = Iterative', '  Linear System Iterative Method = BiCGStabl',
          '  BiCGstabl polynomial degree = 4', '  Linear System Preconditioning = ILU1',
          '  Linear System Max Iterations = 5000', '  Linear System Convergence Tolerance = 1.0e-10'] if big else
         ['  Linear System Solver = Direct', '  Linear System Direct Method = UMFPack']) + \
        ['End', '',
         'Solver 2', '  Equation = Heat Equation', '  Procedure = "HeatSolve" "HeatSolver"', '  Variable = Temperature',
         '  Stabilize = True', '  Calculate Loads = True',
         '  Steady State Convergence Tolerance = 1.0e-8', '  Nonlinear System Max Iterations = 1',
         '  Linear System Solver = Direct', '  Linear System Direct Method = UMFPack', 'End', '',
         'Solver 3', '  Exec Solver = After All', '  Equation = "ResultOutput"',
         '  Procedure = "ResultOutputSolve" "ResultOutputSolver"', '  Output File Name = case', '  Vtu Format = True',
         '  Ascii Output = True', 'End', '']
    wall = ['  Velocity 1 = 0', '  Velocity 2 = 0', '  Velocity 3 = 0']
    for b, extra in ((1, [f'  Temperature = {ph["Th"]}'] + wall), (2, [f'  Temperature = {ph["Tc"]}'] + wall),
                     (3, wall), (4, wall), (5, ['  Velocity 3 = 0']), (6, ['  Velocity 3 = 0'])):
        S += [f'Boundary Condition {b}', f'  Target Boundaries(1) = {b}'] + extra + ['End', '']
    # the pressure level of a closed cavity: one node held at 0
    corner = int(np.argmin(np.linalg.norm(g.nodes - np.array([0.0, 100.0, 0.0]), axis=1))) + 1
    S += ['Boundary Condition 7', f'  Target Nodes(1) = {corner}', '  Pressure = 0', 'End', '']
    vtu, out = elmer_run(wd, "\n".join(S) + "\n")
    loads = _vtu(vtu, "temperature loads")
    hot = np.unique(g.quads(*groups[0][:2]).ravel())
    cold = np.unique(g.quads(*groups[1][:2]).ravel())
    depth = float(np.ptp(g.z)) * 1e-3
    Nu = abs(loads[hot].sum()) / (depth * ph["k"] * ph["dT"])
    Nu_c = abs(loads[cold].sum()) / (depth * ph["k"] * ph["dT"])
    its = re.findall(r"SteadyState iteration:\s*(\d+)|Steady state iteration:\s*(\d+)", out, re.I)
    n_it = max([int(a or b) for a, b in its] or [0])
    log(f"Elmer Ra {Ra:.0e}: {n_it} coupled iterations, Nu hot {Nu:.5f}, cold {Nu_c:.5f}")
    return {"Nu": Nu, "Nu_cold": Nu_c, "iterations": n_it, "cells": len(g.hexes)}
