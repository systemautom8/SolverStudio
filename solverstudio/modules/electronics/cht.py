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
    # p_rgh maxIter: near the steady state GAMG stalls at the round-off floor of the absolute pressure (~1e5 Pa
    # carrying sub-pascal buoyancy differences, final residual ~4e-8) and would spend its default 1000 iterations on
    # every step without changing the answer - E8 2026-12-14: 2134 of 4000 steps, 97 % of a 54 min run
    return _dict({"solvers": {'"(rho|rhoFinal)"': {"solver": "PCG", "preconditioner": "DIC", "tolerance": "1e-9",
                                                    "relTol": "0"},
                              "p_rgh": {"solver": "GAMG", "smoother": "DIC", "tolerance": "1e-10", "relTol": "0.01",
                                        "maxIter": "50"},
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
    def start(f):
        try:
            return float(os.path.basename(os.path.dirname(f)))
        except ValueError:
            return -1.0
    out = {}
    for line in open(max(files, key=start), encoding="latin-1"):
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
    # (a WARNING line that names a "Numerical Error" - e.g. a coupled iteration of a time step that stopped at its
    # limit - is not a failure; the caller judges the convergence itself)
    bad = [l for l in out.splitlines() if "ERROR" in l.upper() and "ERROR CODE: 0" not in l.upper()
           and not l.lstrip().upper().startswith("WARNING")][-5:]
    if r.returncode != 0 or bad:
        raise RuntimeError("ElmerSolver failed: " + " | ".join(bad or out.splitlines()[-5:]))
    vtus = sorted(glob.glob(os.path.join(workdir, "out", "*.vtu")))
    if not vtus:
        raise RuntimeError("Elmer wrote no results")
    return vtus[-1], out


STEADY_TOL = 1e-8        # converged: the relative change of velocity and temperature over the last pseudo time step


def _fnum(x):
    """A Fortran-printed number (a three-digit exponent drops the E: 0.99733104+105)."""
    try:
        return float(x)
    except ValueError:
        m = re.match(r"^([-+]?[\d.]+)([-+]\d+)$", x)
        return float(m.group(1) + "E" + m.group(2)) if m else float("inf")


def _step_changes(out):
    """{solver: relative change over the last time step} from Elmer's ComputeChange lines: in a transient run the
    first coupled iteration of a step compares with the previous step's solution."""
    ch = {}
    for m in re.finditer(r"ComputeChange: SS \(ITER=1\) \(NRM,RELC\): \(\s*(\S+)\s+(\S+)\s*\) :: (.+)", out):
        ch[m.group(3).strip()] = _fnum(m.group(2))
    return ch


def elmer_pseudo_steady(wd, make_sif, dt, log=print, chunk=100, max_steps=3000, tol=STEADY_TOL, coupled=3):
    """The steady state of a buoyant flow coupled to heat, reached by implicit pseudo time steps (BDF1). Elmer's
    steady segregated iteration (FlowSolve <-> HeatSolver, Picard or Newton, relaxation 0.3 - 0.8) cycles or diverges
    from Ra ~ 1e5 on (de Vahl Davis: -11.5 % / -20.5 % after 400 iterations, a board in a box: NaN; 2026-12-14);
    time steps of the order of the buoyancy time sqrt(L / (g beta dT)) converge to the same steady state.
    make_sif(simulation_lines) -> sif text. Runs `chunk` steps per Elmer call, restarting from the last one, until
    the relative change of every field over one step is below tol (the convergence test) or max_steps; a chunk that
    blows up is re-run from the last good state with half the step. Returns (vtu, out, info)."""
    files = ("state_a.result", "state_b.result")
    prev, steps, k, halvings = None, 0, 0, 0
    info = {"converged": False, "steps": 0, "dt": dt, "change": {}}
    vtu = out = None
    while steps < max_steps:
        cur = files[k % 2]
        sim = ['  Simulation Type = Transient', '  Timestepping Method = BDF', '  BDF Order = 1',
               f'  Timestep Sizes = {dt:.6g}', f'  Timestep Intervals = {chunk}', f'  Output Intervals = {chunk}',
               f'  Steady State Max Iterations = {coupled}', f'  Output File = "{cur}"']
        if prev:
            sim += [f'  Restart File = "{prev}"', '  Restart Position = 0', '  Restart Time = 0']
        try:
            vtu, out = elmer_run(wd, make_sif(sim), log=f"elmer_{k}.log")
        except RuntimeError as e:
            if re.search(r"NaN|diverged", str(e), re.I) and halvings < 4:
                dt *= 0.5
                halvings += 1
                log(f"Elmer: pseudo time step too large (the run blew up) - halved to {dt:.4g} s")
                continue
            raise
        ch = _step_changes(out)
        steps += chunk
        k += 1
        prev = cur
        info.update(steps=steps, dt=dt, change=ch)
        worst = max(ch.values()) if ch else float("inf")
        log(f"Elmer: {steps} pseudo time steps of {dt:.4g} s, largest change per step {worst:.2e}")
        if worst < tol:
            info["converged"] = True
            break
    return vtu, out, info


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
    q = _wall_heat(case, "fluid")
    depth = float(np.ptp(g.z)) * 1e-3
    Nu = abs(q["hot"]) / (depth * ph["k"] * ph["dT"])
    Nu_c = abs(q["cold"]) / (depth * ph["k"] * ph["dT"])
    # converged = the cavity's energy balance closed: the heat in through the hot wall equals the heat out through the
    # cold wall to 1e-3 (chtMultiRegionSimpleFoam v2412 prints no convergence message: it does not stop on
    # residualControl; E7 2026-12-14 at 6000 iterations: hot and cold wall within 1e-5 at every Ra)
    conv = abs(Nu - Nu_c) <= 1e-3 * max(Nu, 1e-12)
    log(f"OpenFOAM Ra {Ra:.0e}: {it[-1] if it else '?'} iterations, Nu hot {Nu:.5f}, cold {Nu_c:.5f}")
    return {"Nu": Nu, "Nu_cold": Nu_c, "iterations": it[-1] if it else 0, "converged": conv, "cells": len(g.hexes)}


def buoyancy_time(L, beta, dT):
    """sqrt(L / (g beta dT)) (s): the time a buoyant parcel takes to cross L - the pseudo time step's scale."""
    return math.sqrt(L / (G * beta * max(dT, 1e-9)))


DIRECT = ['  Linear System Solver = Direct', '  Linear System Direct Method = UMFPack']


def _lin_ns(direct=False):
    """FlowSolve's linear solver inside a pseudo time step: UMFPack for small / one-cell-deep grids (the cavity:
    0.3 s a solve on 32 x 32, where ILU1 + BiCGStab(l) took 0.5 s); BiCGStab(l) with ILU1 on 3-D grids (the mass
    term of the time step makes the system diagonally dominant; UMFPack took 30 s a solve on 6,384 nodes)."""
    if direct:
        return list(DIRECT)
    return ['  Linear System Solver = Iterative', '  Linear System Iterative Method = BiCGStabl',
            '  BiCGstabl polynomial degree = 4', '  Linear System Preconditioning = ILU1',
            '  Linear System Max Iterations = 2000', '  Linear System Convergence Tolerance = 1.0e-10',
            '  Linear System Abort Not Converged = True']


def _lin_heat(direct=False):
    if direct:
        return list(DIRECT)
    return ['  Linear System Solver = Iterative', '  Linear System Iterative Method = BiCGStabl',
            '  BiCGstabl polynomial degree = 2', '  Linear System Preconditioning = ILU0',
            '  Linear System Max Iterations = 2000', '  Linear System Convergence Tolerance = 1.0e-12',
            '  Linear System Abort Not Converged = True']


def cavity_elmer(Ra, workdir, n=64, grade=1.06, log=print):
    """de Vahl Davis on Elmer: FlowSolve (Boussinesq, Picard) + HeatSolver on the same grid, front / back faces slip
    (Vz = 0); the steady state by pseudo time steps of one buoyancy time (elmer_pseudo_steady - the steady
    segregated iteration does not converge from Ra 1e5 on); Nu from the heat loads at the hot wall's nodes. The
    result carries 'converged' (the change of velocity and temperature over the last step below STEADY_TOL)."""
    ph = cavity_physics(Ra)
    wd = os.path.join(workdir, f"elmer_Ra{Ra:.0e}")
    shutil.rmtree(wd, ignore_errors=True)
    g = cavity_grid(n, grade)
    ec, es = g.exposed()
    groups = [(ec[es == s], es[es == s], None) for s in range(6)]
    elmer_mesh(g, os.path.join(wd, "mesh"), groups)
    # the pressure level of a closed cavity: one node held at 0
    corner = int(np.argmin(np.linalg.norm(g.nodes - np.array([0.0, 100.0, 0.0]), axis=1))) + 1

    def make_sif(sim):
        S = ['Header', '  Mesh DB "." "mesh"', '  Results Directory "out"', 'End', '',
             'Simulation', '  Max Output Level = 3', '  Coordinate System = Cartesian 3D'] + sim + ['End', '',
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
             '  Steady State Convergence Tolerance = 1.0e-9', '  Nonlinear System Max Iterations = 1',
             '  Nonlinear System Newton After Iterations = 1000000', '  Nonlinear System Newton After Tolerance = 0',
             '  Nonlinear System Relaxation Factor = 1.0'] + _lin_ns(True) + ['End', '',
             'Solver 2', '  Equation = Heat Equation', '  Procedure = "HeatSolve" "HeatSolver"',
             '  Variable = Temperature', '  Stabilize = True', '  Calculate Loads = True',
             '  Steady State Convergence Tolerance = 1.0e-9', '  Nonlinear System Max Iterations = 1'] + \
            _lin_heat(True) + ['End', '',
             'Solver 3', '  Exec Solver = After All', '  Equation = "ResultOutput"',
             '  Procedure = "ResultOutputSolve" "ResultOutputSolver"', '  Output File Name = case',
             '  Vtu Format = True', '  Ascii Output = True', 'End', '']
        wall = ['  Velocity 1 = 0', '  Velocity 2 = 0', '  Velocity 3 = 0']
        for b, extra in ((1, [f'  Temperature = {ph["Th"]}'] + wall), (2, [f'  Temperature = {ph["Tc"]}'] + wall),
                         (3, wall), (4, wall), (5, ['  Velocity 3 = 0']), (6, ['  Velocity 3 = 0'])):
            S += [f'Boundary Condition {b}', f'  Target Boundaries(1) = {b}'] + extra + ['End', '']
        S += ['Boundary Condition 7', f'  Target Nodes(1) = {corner}', '  Pressure = 0', 'End', '']
        return "\n".join(S) + "\n"
    dt = buoyancy_time(ph["L"], ph["beta"], ph["dT"])
    vtu, out, info = elmer_pseudo_steady(wd, make_sif, dt, log=log)
    loads = _vtu(vtu, "temperature loads")
    hot = np.unique(g.quads(*groups[0][:2]).ravel())
    cold = np.unique(g.quads(*groups[1][:2]).ravel())
    depth = float(np.ptp(g.z)) * 1e-3
    Nu = abs(loads[hot].sum()) / (depth * ph["k"] * ph["dT"])
    Nu_c = abs(loads[cold].sum()) / (depth * ph["k"] * ph["dT"])
    log(f"Elmer Ra {Ra:.0e}: {info['steps']} pseudo time steps of {info['dt']:.4g} s, "
        f"{'converged' if info['converged'] else 'NOT converged'} (largest change per step "
        f"{max(info['change'].values() or [float('inf')]):.2e}), Nu hot {Nu:.5f}, cold {Nu_c:.5f}")
    return {"Nu": Nu, "Nu_cold": Nu_c, "iterations": info["steps"], "converged": info["converged"],
            "change": info["change"], "dt": info["dt"], "cells": len(g.hexes)}


# ============================================================================== the conjugate study
AIR_BODY = 900


def check_study(p):
    """Why the conjugate option cannot take these values ([] = it can)."""
    out = []
    if p.get("cooling") != "conjugate":
        return out
    if any(c["model"] == "2R" for c in p["comps"]):
        out.append("Conjugate cooling takes block packages only: the flow solvers have no network nodes for the "
                   "two-resistor model (set the packages to 'block', or use natural / forced convection).")
    if any(int(c.get("vias", 0) or 0) > 0 for c in p["comps"]):
        out.append("Conjugate cooling does not model thermal vias (the board has one conductivity there): set the vias "
                   "to 0, or use natural / forced convection, which includes them.")
    if p.get("board_model") == "layers":
        out.append("Conjugate cooling needs the board as one body: every layer meshed would give 35 µm cells in the "
                   "air. Set Board in the mesh to 'one body', or use natural or forced convection.")
    if int(p.get("edge_hold", 0)):
        out.append("Conjugate cooling: the board edges cannot be held at a temperature (the air box surrounds them).")
    return out


def air_box(p):
    """The air around the model (mm): a closed box whose walls are held at the ambient temperature - margins of
    0.3 x the board size around and below it, and above the tallest part 0.5 x the board size."""
    from . import model as M
    bx = M.boxes(p)
    lo = np.min([b.lo for b, _, _ in bx], axis=0)
    hi = np.max([b.hi for b, _, _ in bx], axis=0)
    s = max(float(p["board_L"]), float(p["board_W"]))
    m, up = max(0.3 * s, 10.0), max(0.5 * s, 15.0)
    if p.get("orientation") == "vertical":           # gravity -y: the plume rises along +y
        return Box(AIR_BODY, (lo[0] - m, lo[1] - m, lo[2] - m), (hi[0] + m, hi[1] + up, hi[2] + m), "air"), (lo, hi)
    return Box(AIR_BODY, (lo[0] - m, lo[1] - m, lo[2] - m), (hi[0] + m, hi[1] + m, hi[2] + up), "air"), (lo, hi)


CONJ_Z_CELLS = 8     # least cells through the board and through every package in the conjugate grid


def study_grid(p):
    """The conjugate grid: the air box and the parts. At least CONJ_Z_CELLS cells through the board and through every
    package: OpenFOAM keeps one temperature per cell, Elmer one per node, and with a few cells through the thin,
    strongly anisotropic board (k 20.9 in plane / 0.44 through) the two spread a package's heat into the board
    differently. Measured 2026-12-14 on the E8 solids (1 W 10 x 10 x 1.5 mm package on a 40 x 30 mm board, a film
    coefficient on every face; cell-centred finite volumes vs trilinear finite elements on the same grid): 2 cells
    through the board and the package - the package's junction / case rises 6.0 / 7.5 % apart (E8 itself: OpenFOAM vs
    Elmer 7.1 / 8.7 %); 2 through the board, 8 through the package 4.9 / 6.2 %; 8 and 2 2.0 / 2.8 %; 8 and 8
    0.9 / 1.6 %, both converging to the same answer (research_electronics_thermal.md section 15)."""
    from . import model as M
    ab, (lo, hi) = air_box(p)
    bx = [ab] + [b for b, _, _ in M.boxes(p)]
    hxy, hz = float(p["mesh_h"]), float(p["mesh_hz"])
    nmin = {M.BOARD: (1, 1, max(int(p["board_cells"]), CONJ_Z_CELLS))}
    nc = max(int(p["comp_cells"]), 1)
    for i in range(len(p["comps"])):
        nmin[M.COMP + i] = (nc, nc, CONJ_Z_CELLS)
    nmin[M.SINK] = (nc, 1, 1)
    return Grid(bx, h=(hxy, hxy, hz), nmin=nmin, near=(lo, hi), h_far=(4 * hxy, 4 * hxy, 4 * hz))


def _air_props(Ta_C):
    from . import closed
    T = Ta_C + 273.15
    a = closed.air(T)
    rho = 101325.0 / (287.05 * T)
    cp = 1005.0
    return {"rho": rho, "mu": a["nu"] * rho, "k": a["k"], "cp": cp, "Pr": a["nu"] * rho * cp / a["k"],
            "beta": 1.0 / T, "T0": T}


def _regions(p, g):
    """[(region name, body id)] of the grid's bodies (air first), and the conductivity (W/(m K), 3) of each."""
    from . import model as M
    info = M.body_info(p)
    out = [("air", AIR_BODY)]
    for b in sorted(set(int(x) for x in np.unique(g.body)) - {AIR_BODY}):
        nm = re.sub(r"[^A-Za-z0-9]", "", info[b][1].replace("heat sink", "sink").replace("interface pad", "pad"))
        out.append((nm if nm[:1].isalpha() else f"part{nm}", b))
    return out, {b: info[b][2] for b in info}


def _outputs(p, g, Tcell):
    """Outputs from cell temperatures (degC): junction = hottest cell of the package, case = mean of its top cell
    layer, board = mean of the board's top cell layer under it; highest solid-cell temperature."""
    from . import model as M
    o = {}
    zc = 0.5 * (g.z[g.ijk[:, 2]] + g.z[g.ijk[:, 2] + 1])
    xc = 0.5 * (g.x[g.ijk[:, 0]] + g.x[g.ijk[:, 0] + 1])
    yc = 0.5 * (g.y[g.ijk[:, 1]] + g.y[g.ijk[:, 1] + 1])
    a = g.cell_size[:, 0] * g.cell_size[:, 1]
    for i, c in enumerate(p["comps"]):
        sel = g.body == M.COMP + i
        o[f"c{i}_Tj"] = float(Tcell[sel].max())
        top = sel & (g.ijk[:, 2] == g.ijk[sel, 2].max())
        o[f"c{i}_Tc"] = float(np.sum(Tcell[top] * a[top]) / a[top].sum())
        (x0, x1), (y0, y1) = M._footprint(c)
        bs = (g.body == M.BOARD)
        bt = bs & (g.ijk[:, 2] == g.ijk[bs, 2].max()) & (xc > x0) & (xc < x1) & (yc > y0) & (yc < y1)
        o[f"c{i}_Tb"] = float(np.sum(Tcell[bt] * a[bt]) / a[bt].sum())
    o["Tmax"] = float(Tcell[g.body != AIR_BODY].max())
    return o


def output_list(p):
    out = {}
    for i, c in enumerate(p["comps"]):
        n = str(c["name"])
        out[f"c{i}_Tj"] = (f"{n} junction (hottest cell of the package)", "°C", 0.05)
        out[f"c{i}_Tc"] = (f"{n} case (top cell layer, mean)", "°C", 0.05)
        out[f"c{i}_Tb"] = (f"{n} board under it (top cell layer, mean)", "°C", 0.05)
    out["Tmax"] = ("Highest temperature (cells of the parts)", "°C", 0.05)
    out["Q_board"] = ("Heat to the air from the board (OpenFOAM only - information)", "W", None)
    out["Q_components"] = ("Heat to the air from the components (OpenFOAM only - information)", "W", None)
    out["Q_sink"] = ("Heat to the air from the heat sink (OpenFOAM only - information)", "W", None)
    return out


def _gvec(p):
    return (0.0, 0.0, -G) if p.get("orientation", "horizontal") == "horizontal" else (0.0, -G, 0.0)


def study_elmer(p, workdir, log=print):
    from . import model as M
    g = study_grid(p)
    regs, kmap = _regions(p, g)
    bid = {b: i + 1 for i, (_, b) in enumerate(regs)}
    body_of_cell = np.array([bid[int(b)] for b in g.body])
    ec, es = g.exposed()
    groups = [(ec, es, None)]                                # 1: the box walls
    # air / solid interfaces (no slip): the faces of air cells whose neighbour is a solid
    ijk, idx = g.ijk, g._cell_index
    air = g.body == AIR_BODY
    ic, isd, oth = [], [], []
    for side in range(6):
        ax, sg = side // 2, (1 if side % 2 else -1)
        nb = ijk.copy()
        nb[:, ax] += sg
        ok = air & (nb[:, ax] >= 0) & (nb[:, ax] < g.shape[ax])
        c = np.nonzero(ok)[0]
        n_ = idx[nb[c, 0], nb[c, 1], nb[c, 2]]
        solid = (n_ >= 0) & (g.body[np.maximum(n_, 0)] != AIR_BODY)
        ic.append(c[solid])
        isd.append(np.full(int(solid.sum()), side))
        oth.append(n_[solid])
    groups.append((np.concatenate(ic), np.concatenate(isd), np.concatenate(oth)))
    wd = os.path.join(workdir, "elmer")
    shutil.rmtree(wd, ignore_errors=True)
    elmer_mesh(g, os.path.join(wd, "mesh"), groups, body_of_cell=body_of_cell)
    ap = _air_props(float(p["Ta"]))
    Ta = float(p["Ta"]) + 273.15
    gv = np.asarray(_gvec(p))
    S0 = ['Constants', f'  Gravity(4) = {gv[0] / G:g} {gv[1] / G:g} {gv[2] / G:g} {G}', 'End', '']
    S = []
    for nm, b in regs:
        i = bid[b]
        S += [f'Body {i}', f'  Equation = {1 if b == AIR_BODY else 2}', f'  Material = {i}', f'  Initial Condition = 1']
        P = 0.0
        if M.COMP <= b < M.TIM:
            P = float(p["comps"][b - M.COMP]["P"])
        if b == AIR_BODY or P > 0:
            S += [f'  Body Force = {i}']
        S += ['End', '']
        if b == AIR_BODY:
            S += [f'Material {i}', f'  Density = {ap["rho"]:.10g}', f'  Viscosity = {ap["mu"]:.10g}',
                  f'  Heat Conductivity = {ap["k"]:.10g}', f'  Heat Capacity = {ap["cp"]:.10g}',
                  f'  Heat Expansion Coefficient = {ap["beta"]:.10g}', f'  Reference Temperature = {Ta:.10g}', 'End', '',
                  f'Body Force {i}', '  Boussinesq = True', 'End', '']
        else:
            # (density 1 and heat capacity 1: the parts' heat capacity only sets how fast the pseudo time reaches
            # the steady state, not the steady state; 'Heat Source' is per unit mass - per m3 with density 1)
            kx, ky, kz = kmap[b]
            V = float(g.volume[g.body == b].sum()) * 1e-9
            S += [f'Material {i}', '  Density = 1.0', '  Heat Capacity = 1.0',
                  f'  Heat Conductivity(3,3) = {kx:.10g} 0 0  0 {ky:.10g} 0  0 0 {kz:.10g}', 'End', '']
            if P > 0:
                S += [f'Body Force {i}', f'  Heat Source = {P / V:.10g}', 'End', '']
    direct = len(g.nodes) <= 3000
    S += ['Initial Condition 1', f'  Temperature = {Ta:.10g}', '  Velocity 1 = 0', '  Velocity 2 = 0',
          '  Velocity 3 = 0', '  Pressure = 0', 'End', '',
          'Equation 1', '  Active Solvers(2) = 1 2', '  Convection = String "Computed"', 'End', '',
          'Equation 2', '  Active Solvers(1) = 2', '  Convection = String "None"', 'End', '',
          'Solver 1', '  Equation = Navier-Stokes', '  Procedure = "FlowSolve" "FlowSolver"',
          '  Variable = Flow Solution[Velocity:3 Pressure:1]', '  Stabilization Method = Stabilized',
          '  Steady State Convergence Tolerance = 1.0e-9', '  Nonlinear System Max Iterations = 1',
          '  Nonlinear System Newton After Iterations = 1000000', '  Nonlinear System Newton After Tolerance = 0',
          '  Nonlinear System Relaxation Factor = 1.0'] + _lin_ns(direct) + ['End', '',
          'Solver 2', '  Equation = Heat Equation', '  Procedure = "HeatSolve" "HeatSolver"', '  Variable = Temperature',
          '  Stabilize = True', '  Steady State Convergence Tolerance = 1.0e-9', '  Nonlinear System Max Iterations = 1'
          ] + _lin_heat(direct) + ['End', '',
          'Solver 3', '  Exec Solver = After All', '  Equation = "ResultOutput"',
          '  Procedure = "ResultOutputSolve" "ResultOutputSolver"', '  Output File Name = case', '  Vtu Format = True',
          '  Ascii Output = True', 'End', '',
          'Boundary Condition 1', '  Target Boundaries(1) = 1', f'  Temperature = {Ta:.10g}', '  Velocity 1 = 0',
          '  Velocity 2 = 0', '  Velocity 3 = 0', 'End', '',
          'Boundary Condition 2', '  Target Boundaries(1) = 2', '  Velocity 1 = 0', '  Velocity 2 = 0',
          '  Velocity 3 = 0', 'End', '']
    corner = int(np.argmin(np.linalg.norm(g.nodes - g.nodes.max(0), axis=1))) + 1
    S += ['Boundary Condition 3', f'  Target Nodes(1) = {corner}', '  Pressure = 0', 'End', '']

    def make_sif(sim):
        return "\n".join(['Header', '  Mesh DB "." "mesh"', '  Results Directory "out"', 'End', '',
                          'Simulation', '  Max Output Level = 3', '  Coordinate System = Cartesian 3D'] + sim +
                         ['End', ''] + S0 + S) + "\n"
    # pseudo time step: the buoyancy time over the air box's smallest side with a 10 K plume (halved if a run blows up)
    ab, _ = air_box(p)
    Lb = float(min(np.subtract(ab.hi, ab.lo))) * 1e-3
    dt = buoyancy_time(Lb, ap["beta"], 10.0)
    vtu, out, info = elmer_pseudo_steady(wd, make_sif, dt, log=log)
    if not info["converged"]:
        raise RuntimeError(f"Elmer (conjugate) did not converge: after {info['steps']} pseudo time steps of "
                           f"{info['dt']:.3g} s the largest change per step is "
                           f"{max(info['change'].values() or [float('inf')]):.2e} (needs < {STEADY_TOL:g}) - no Elmer "
                           "result, the study is not cross-checked.")
    Tn = _vtu(vtu, "temperature") - 273.15
    Tcell = Tn[g.hexes].mean(1)
    o = _outputs(p, g, Tcell)
    o["name"] = "Elmer (Navier-Stokes + heat, conjugate)"
    o["_field"] = {"nodes": g.nodes, "hexes": g.hexes, "body": g.body, "T": Tn, "u": np.zeros(0), "flows": {},
                   "iterations": info["steps"], "conjugate": True}
    log(f"Elmer conjugate: {g.summary()}, steady after {info['steps']} pseudo time steps of {info['dt']:.3g} s")
    return o


SETTLE = 1e-4           # OpenFOAM conjugate: settled when the hottest solid moves < 1e-4 of its rise over 500 iterations
SETTLE_WINDOW = 500


def solid_tmax_history(text):
    """[(iteration, hottest solid temperature K)] from chtMultiRegionSimpleFoam's log: after each solid region's solve
    the solver prints 'Min/max T:<min> <max>'."""
    out, it, cur, solid = [], None, None, False
    for line in text.splitlines():
        if line.startswith("Time = "):
            if it is not None and cur is not None:
                out.append((it, cur))
            try:
                it = int(float(line.split("=", 1)[1]))
            except ValueError:
                it = None
            cur, solid = None, False
        elif line.startswith("Solving for solid region"):
            solid = True
        elif line.startswith("Solving for fluid region"):
            solid = False
        elif solid and line.startswith("Min/max T:"):
            try:
                v = float(line.split(":", 1)[1].split()[1])
            except (IndexError, ValueError):
                continue
            cur = v if cur is None else max(cur, v)
    if it is not None and cur is not None:
        out.append((it, cur))
    return out


def settled(hist, T_amb, window=SETTLE_WINDOW, tol=SETTLE):
    """(settled?, change of the hottest solid over the last `window` iterations / its rise over the ambient)."""
    if len(hist) < 2:
        return False, float("inf")
    it_end, t_end = hist[-1]
    before = [t for i, t in hist if i <= it_end - window]
    if not before:
        return False, float("inf")
    drift = abs(t_end - before[-1]) / max(abs(t_end - T_amb), 1e-9)
    return drift <= tol, drift


def study_foam(p, workdir, log=print, iters=4000, tol=1e-6, max_iters=None):
    """OpenFOAM's conjugate solve. chtMultiRegionSimpleFoam (ESI v2412) does not stop on residualControl, so the run
    goes in chunks of `iters` iterations until the hottest solid has settled (SETTLE over SETTLE_WINDOW iterations).
    E8 on the finer conjugate grid, 2026-12-15: after 4000 iterations the hottest solid still moved 1.6e-3 of its rise
    per 500 (0.1 K short); settled to 2.5e-6 at 8000, the heat into the air then 1.0000 W (0.9984 at 4000). Not
    settled after max_iters (4 x iters) -> an error, no OpenFOAM result (as Elmer's pseudo time steps)."""
    max_iters = int(max_iters or 4 * iters)
    from . import model as M
    inst = foam_install()
    if inst is None:
        raise RuntimeError("OpenFOAM v2412 (Windows build) is not in the solver pack")
    g = study_grid(p)
    regs, kmap = _regions(p, g)
    case = os.path.join(workdir, "foam")
    shutil.rmtree(case, ignore_errors=True)
    zones = {nm: np.nonzero(g.body == b)[0] for nm, b in regs}
    FM.write(g, os.path.join(case, "constant"), lambda c, s: np.full(len(c), "box"), zones=zones)
    _write(os.path.join(case, "system", "controlDict"), "dictionary", "controlDict",
           _dict({"application": "chtMultiRegionSimpleFoam", "startFrom": "startTime", "startTime": "0",
                  "stopAt": "endTime", "endTime": str(iters), "deltaT": "1", "writeControl": "timeStep",
                  "writeInterval": str(iters), "purgeWrite": "1", "writeFormat": "ascii", "writePrecision": "12",
                  "runTimeModifiable": "false"}) +
           "functions\n{\n    whf\n    {\n        type wallHeatFlux;\n        libs (fieldFunctionObjects);\n"
           "        region air;\n        writeControl writeTime;\n    }\n}\n", "system")
    for nm, body in (("fvSchemes", SOLID_SCHEMES), ("fvSolution", "")):
        _write(os.path.join(case, "system", nm), "dictionary", nm, body, "system")
    foam_run(inst, ["splitMeshRegions", "-cellZones", "-overwrite"], case, "split.log")
    solids = [nm for nm, _ in regs[1:]]
    _write(os.path.join(case, "constant", "regionProperties"), "dictionary", "regionProperties",
           f"regions\n(\n    fluid (air)\n    solid ({' '.join(solids)})\n);\n", "constant")
    gv = _gvec(p)
    ap = _air_props(float(p["Ta"]))
    Ta = float(p["Ta"]) + 273.15
    for loc in ("constant", "constant/air"):
        _write(os.path.join(case, *loc.split("/"), "g"), "uniformDimensionedVectorField", "g",
               f"dimensions [0 1 -2 0 0 0 0];\nvalue ({gv[0]} {gv[1]} {gv[2]});\n", loc)
    ph = {"rho": ap["rho"], "T0": Ta, "beta": ap["beta"], "cp": ap["cp"], "mu": ap["mu"], "Pr": ap["Pr"]}
    _write(os.path.join(case, "constant", "air", "thermophysicalProperties"), "dictionary",
           "thermophysicalProperties", fluid_thermo(ph), "constant/air")
    _write(os.path.join(case, "constant", "air", "turbulenceProperties"), "dictionary", "turbulenceProperties",
           "simulationType laminar;\n", "constant/air")
    _write(os.path.join(case, "constant", "air", "radiationProperties"), "dictionary", "radiationProperties",
           "radiation off;\nradiationModel none;\n", "constant/air")
    _write(os.path.join(case, "system", "air", "fvSchemes"), "dictionary", "fvSchemes", FLUID_SCHEMES, "system/air")
    _write(os.path.join(case, "system", "air", "fvSolution"), "dictionary", "fvSolution", fluid_solution(tol),
           "system/air")

    def patches(region):
        txt = open(os.path.join(case, "constant", region, "polyMesh", "boundary"), encoding="latin-1").read()
        return re.findall(r"^\s*(\w+)\s*\n\s*\{\s*\n\s*type", txt, re.M)
    for nm, b in regs[1:]:
        _write(os.path.join(case, "constant", nm, "thermophysicalProperties"), "dictionary",
               "thermophysicalProperties", solid_thermo(kmap[b]), f"constant/{nm}")
        _write(os.path.join(case, "system", nm, "fvSchemes"), "dictionary", "fvSchemes", SOLID_SCHEMES, f"system/{nm}")
        _write(os.path.join(case, "system", nm, "fvSolution"), "dictionary", "fvSolution", solid_solution(tol),
               f"system/{nm}")
        if M.COMP <= b < M.TIM and float(p["comps"][b - M.COMP]["P"]) > 0:
            P = float(p["comps"][b - M.COMP]["P"])
            _write(os.path.join(case, "constant", nm, "fvOptions"), "dictionary", "fvOptions",
                   "heater\n{\n    type scalarSemiImplicitSource;\n    selectionMode all;\n    volumeMode absolute;\n"
                   f"    sources\n    {{\n        h ({P:.10g} 0);\n    }}\n}}\n", f"constant/{nm}")
    for nm, b in regs:
        pt = patches(nm)
        meth = "fluidThermo" if b == AIR_BODY else ("directionalSolidThermo" if len(set(kmap.get(b, (1,)))) > 1
                                                    else "solidThermo")
        Tp = {}
        for q in pt:
            if q == "box":
                Tp[q] = {"type": "fixedValue", "value": f"uniform {Ta}"}
            else:
                Tp[q] = {"type": "compressible::turbulentTemperatureCoupledBaffleMixed", "Tnbr": "T",
                         "kappaMethod": meth, "value": f"uniform {Ta}"}
                if meth == "directionalSolidThermo":
                    # the orthotropic board: the conductivity tensor is the solid solver's own 'Anialpha' field
                    # (temperatureCoupledBase.H; without the entry the run stops, E8 2026-12-14)
                    Tp[q]["alphaAni"] = "Anialpha"
        z = os.path.join(case, "0", nm)
        _field(os.path.join(z, "T"), "volScalarField", "T", "[0 0 0 1 0 0 0]", f"uniform {Ta}", Tp, f"0/{nm}")
        _field(os.path.join(z, "p"), "volScalarField", "p", "[1 -1 -2 0 0 0 0]", "uniform 100000",
               {q: {"type": "calculated", "value": "uniform 100000"} for q in pt}, f"0/{nm}")
        if b == AIR_BODY:
            _field(os.path.join(z, "U"), "volVectorField", "U", "[0 1 -1 0 0 0 0]", "uniform (0 0 0)",
                   {q: {"type": "noSlip"} for q in pt}, f"0/{nm}")
            _field(os.path.join(z, "p_rgh"), "volScalarField", "p_rgh", "[1 -1 -2 0 0 0 0]", "uniform 100000",
                   {q: {"type": "fixedFluxPressure", "value": "uniform 100000"} for q in pt}, f"0/{nm}")
    outs, end, Ta_K = [], int(iters), float(p["Ta"]) + 273.15
    cd = os.path.join(case, "system", "controlDict")
    while True:
        outs.append(foam_run(inst, ["chtMultiRegionSimpleFoam"], case,
                             "solver.log" if not outs else f"solver_{len(outs) + 1}.log"))
        ok_, drift = settled(solid_tmax_history("\n".join(outs)), Ta_K)
        if ok_ or end >= max_iters:
            break
        end += int(iters)
        txt = open(cd, encoding="latin-1").read()
        txt = re.sub(r"startFrom\s+\w+;", "startFrom latestTime;", txt)
        txt = re.sub(r"endTime\s+\d+;", f"endTime {end};", txt)
        with open(cd, "w") as fh:
            fh.write(txt)
        log(f"OpenFOAM conjugate: not settled after {end - int(iters)} iterations (the hottest solid moved "
            f"{drift:.1e} of its rise over the last {SETTLE_WINDOW}) - continuing to {end}")
    if not ok_:
        raise RuntimeError(f"OpenFOAM (conjugate) did not settle: after {end} iterations the hottest solid still moves "
                           f"{drift:.2e} of its rise per {SETTLE_WINDOW} iterations (needs < {SETTLE:g}) - no OpenFOAM "
                           "result, the study is not cross-checked.")
    out = "\n".join(outs)
    last = _last_time(case)
    Tcell = np.full(len(g.hexes), np.nan)
    for nm, b in regs:
        addr = os.path.join(case, "constant", nm, "polyMesh", "cellRegionAddressing")
        txt = open(addr, encoding="latin-1").read()
        m = re.search(r"\n(\d+)\s*\n?\(\s*(.*?)\)", txt.split("}", 1)[-1], re.S)
        cells = np.array(m.group(2).split(), int)
        Tcell[cells] = _read_internal(os.path.join(case, last, nm, "T"), len(cells))
    if np.isnan(Tcell).any():
        raise RuntimeError("OpenFOAM: not every cell got a temperature back")
    Tcell -= 273.15
    o = _outputs(p, g, Tcell)
    q = _wall_heat(case, "air")
    roles = {"board": "Q_board", "sink": "Q_sink", "pad": "Q_sink"}
    for patch, Q in q.items():
        if patch.startswith("air_to_"):
            other = patch[len("air_to_"):]
            key = roles.get(other, "Q_components")
            o[key] = o.get(key, 0.0) + abs(Q)
    it = [int(x) for x in re.findall(r"^Time = (\d+)", out, re.M)]
    # nodal temperatures for the view: the mean of the cells around each node (the solver's own values are per cell)
    Tn = np.zeros(len(g.nodes))
    cnt = np.zeros(len(g.nodes))
    np.add.at(Tn, g.hexes.ravel(), np.repeat(Tcell, 8))
    np.add.at(cnt, g.hexes.ravel(), 1.0)
    o["name"] = "OpenFOAM (chtMultiRegionSimpleFoam, conjugate)"
    o["_field"] = {"nodes": g.nodes, "hexes": g.hexes, "body": g.body, "T": Tn / np.maximum(cnt, 1), "u": np.zeros(0),
                   "flows": {k: o[k] for k in ("Q_board", "Q_components", "Q_sink") if k in o},
                   "iterations": it[-1] if it else 0, "conjugate": True}
    log(f"OpenFOAM conjugate: {g.summary()}, {it[-1] if it else '?'} iterations, the hottest solid settled to "
        f"{drift:.1e} of its rise over the last {SETTLE_WINDOW}")
    return o


def run_study(p, solver, workdir):
    os.makedirs(workdir, exist_ok=True)
    return study_foam(p, workdir) if solver == "openfoam" else study_elmer(p, workdir)
