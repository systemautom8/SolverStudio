"""Elmer 3-D magnetostatic adapter: ElmerSolver's MagnetoDynamics module (WhitneyAVSolver: the vector potential on
edge elements, second-order with the Piola transform; CSC Elmer 26.1 Windows build, native) on the study's mesh.

Elmer is given what an Elmer user would write (keywords: Elmer Models Manual, chapter "Computation of Magnetic Fields
in 3D"; docs/research_mag3d.md): the mesh files (mm, 'Coordinate Scaling = 0.001' so Elmer works in metres), one
body per region with its Relative Permeability, or an 'H-B Curve' (a dense table of the study's curve, Elmer's own
cubic spline and Newton iteration); the magnets' Magnetization (Body Force, M = Br / (mu0 mu_r): B = mu (H + M)); the
coils' Current Density as Lua expressions of the coordinates ('Fix Input Current Density' makes it divergence-free -
Elmer's own Helmholtz projection); the outer sphere's tangential A (AV {e} j: zero, or B0 x r / 2 for an applied
field). MagnetoDynamicsCalcFields gives B element by element ('elemental' fields: discontinuous across material
faces), written as each element's own values ('Average Within Materials = False' in the result output - its default
averages them over the elements around each node within a body); the result file is read back as text (no VTK in a
worker thread).
"""
from __future__ import annotations

import glob
import os
import re
import subprocess
import sys

import numpy as np

from .bh import BHCurve, MU0

NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
# Elmer's linear solver for the AV system (symmetric positive semi-definite and consistent; the Newton tangent of an
# H-B curve too): conjugate gradients with the diagonal (Jacobi) preconditioner - on the coarse TEAM 13 about as fast
# per solve as the unpreconditioned BiCGStab(4) used before (22 against 24.7 s), ILU0 several times slower
LINSYS = [("Linear System Iterative Method", "CG"), ("Linear System Preconditioning", "Diagonal"),
          ("Linear System Convergence Tolerance", "1.0e-9")]


def _num(x):
    return f"{float(x):.15g}"


def _coil_lua(fr):
    """The same current density as Lua expressions (tx[0..2] the coordinates in metres): Elmer's MATC interpreter
    took minutes for a 12,000-element coil (it is evaluated at every node of every element), Lua milliseconds."""
    return [e.replace("tx(0)", "tx[0]").replace("tx(1)", "tx[1]").replace("tx(2)", "tx[2]")
            .replace("abs(", "math.abs(").replace("sqrt(", "math.sqrt(") for e in _coil_matc(fr)]


def _coil_matc(fr):
    """MATC expressions (coordinates tx(0..2) in metres) of the coil's current density J0 t (A/m^2), t the unit
    direction of mag3d.coil_direction: around the axis, tangent to the rounded rectangle's offsets."""
    a, e1, e2 = (np.asarray(fr[k], float) for k in ("axis", "e1", "e2"))
    c = np.asarray(fr["center"], float) * 1e-3
    sx, sy = float(fr["sx"]) * 1e-3, float(fr["sy"]) * 1e-3
    d = [f"(tx({i})-({_num(c[i])}))" for i in range(3)]
    u = "(" + "+".join(f"({_num(e1[i])})*{d[i]}" for i in range(3)) + ")"
    w = "(" + "+".join(f"({_num(e2[i])})*{d[i]}" for i in range(3)) + ")"
    # n = (u - clip(u, sx)) e1 + (w - clip(w, sy)) e2 ;  clip(s, h) = (abs(s + h) - abs(s - h)) / 2
    nu_ = f"({u}-0.5*(abs({u}+{_num(sx)})-abs({u}-{_num(sx)})))"
    nw = f"({w}-0.5*(abs({w}+{_num(sy)})-abs({w}-{_num(sy)})))"
    n = [f"({nu_}*({_num(e1[i])})+{nw}*({_num(e2[i])}))" for i in range(3)]
    t = [f"(({_num(a[1])})*{n[2]}-({_num(a[2])})*{n[1]})",
         f"(({_num(a[2])})*{n[0]}-({_num(a[0])})*{n[2]})",
         f"(({_num(a[0])})*{n[1]}-({_num(a[1])})*{n[0]})"]
    nrm = f"sqrt({t[0]}^2+{t[1]}^2+{t[2]}^2)"
    return [f"({_num(fr['J0'])})*{t[i]}/{nrm}" for i in range(3)]


def _sif(prob, mesh, name, quad=True):
    regs = prob["regions"]
    nonl = any(regs[str(int(b))]["kind"] == "nonlinear" for b in mesh.bodies)
    L = ['Header', '  Mesh DB "." "mesh"', f'  Results Directory "{name}"', 'End', '',
         'Simulation', '  Max Output Level = 5', '  Coordinate System = Cartesian 3D', '  Coordinate Scaling = 0.001',
         '  Simulation Type = Steady State', '  Steady State Max Iterations = 1', 'End', '',
         'Constants', f'  Permeability of Vacuum = Real {_num(MU0)}', 'End', '']
    forces = []
    for bi, b in enumerate(mesh.bodies):
        g = regs[str(int(b))]
        has_bf = g["kind"] in ("coil", "magnet")
        L += [f'Body {bi + 1}', '  Equation = 1', f'  Material = {bi + 1}'] + \
             ([f'  Body Force = {bi + 1}'] if has_bf else []) + ['End', '', f'Material {bi + 1}']
        if g["kind"] == "nonlinear":
            tab = BHCurve(g["bh"]).table(n=400)
            L += ['  H-B Curve = Variable dummy', '    Real Cubic'] + \
                 [f'      {_num(bb)} {_num(hh)}' for bb, hh in tab] + ['    End']
        else:
            L += [f'  Relative Permeability = Real {_num(g.get("mu_r", 1.0))}']
        L += ['End', '']
        if g["kind"] == "coil":
            ex = _coil_lua(g["coil"])
            bf = [f'Body Force {bi + 1}']
            for c in range(3):
                bf += [f'  Current Density {c + 1} = Variable Coordinate',
                       f'    Real LUA "{ex[c]}"']
            forces += bf + ['End', '']
        elif g["kind"] == "magnet":
            M = np.asarray(g["Br"], float) / (MU0 * float(g["mu_r"]))
            forces += [f'Body Force {bi + 1}'] + [f'  Magnetization {c + 1} = Real {_num(M[c])}' for c in range(3)] + \
                      ['End', '']
    L += forces
    L += ['Equation 1', '  Active Solvers(3) = 1 2 3', 'End', '',
          'Solver 1', '  Equation = "MGDynamics"', '  Procedure = "MagnetoDynamics" "WhitneyAVSolver"',
          '  Variable = "AV"', '  Fix Input Current Density = True', '  Use Piola Transform = True']
    if quad:
        L += ['  Quadratic Approximation = True']
    L += ['  Linear System Symmetric = True', '  Linear System Solver = Iterative'] + [f'  {k} = {v}' for k, v in LINSYS] + \
         ['  Linear System Max Iterations = 20000', '  Linear System Residual Output = 200',
          '  Linear System Abort Not Converged = False',
          '  Steady State Convergence Tolerance = 1e-9', '  Solver Timing = True']
    if nonl:
        # Newton with Elmer's line search: without it the TEAM 13 iteration stalled at a change of 1e-4 - 4e-4 and
        # never converged (30 iterations); with it, 10 iterations to 4e-10 (coarse half model, 2026-12-14)
        L += ['  Nonlinear System Max Iterations = 60', '  Nonlinear System Convergence Tolerance = 1.0e-8',
              '  Nonlinear System Newton After Iterations = 1', '  Nonlinear System Newton After Tolerance = 1.0e-3',
              '  Nonlinear System Relaxation Factor = 1', '  Nonlinear System Linesearch = True']
    L += ['End', '',
          'Solver 2', '  Equation = "CalcFields"', '  Procedure = "MagnetoDynamics" "MagnetoDynamicsCalcFields"',
          '  Potential Variable = String "AV"', '  Calculate Nodal Fields = False',
          '  Calculate Elemental Fields = True', '  Calculate Magnetic Field Strength = False']
    L += ['  Linear System Solver = Iterative', '  Linear System Iterative Method = CG',
          '  Linear System Preconditioning = Diagonal', '  Linear System Max Iterations = 5000',
          '  Linear System Convergence Tolerance = 1.0e-12', '  Steady State Convergence Tolerance = 1', 'End', '',
          'Solver 3', '  Equation = "result output"', '  Procedure = "ResultOutputSolve" "ResultOutputSolver"',
          '  Output File Name = case', '  Vtu Format = True', '  Ascii Output = True', '  Save Geometry Ids = True',
          # each element's own field: with Discontinuous Galerkin the VTU writer AVERAGES the elemental fields over
          # the elements sharing a node within a body unless told not to (VtuOutputSolver.F90: "IF(.NOT. GotIt)
          # DoAve = .TRUE."; found 2026-12-14 - the averaged B was 19 % low at TEAM 13's channel corners)
          '  Discontinuous Galerkin = True', '  Average Within Materials = False', 'End', '']
    B0 = np.asarray(prob.get("B0", [0, 0, 0]), float)
    L += ['Boundary Condition 1', '  Target Boundaries(1) = 1']
    if np.linalg.norm(B0) > 0:
        # A = B0 x r / 2 (r in metres after the coordinate scaling)
        comp = [f"0.5*(({_num(B0[1])})*tx[2]-({_num(B0[2])})*tx[1])",
                f"0.5*(({_num(B0[2])})*tx[0]-({_num(B0[0])})*tx[2])",
                f"0.5*(({_num(B0[0])})*tx[1]-({_num(B0[1])})*tx[0])"]
        for c in range(3):
            L += [f'  AV {{e}} {c + 1} = Variable Coordinate', f'    Real LUA "{comp[c]}"']
    else:
        L += ['  AV {e} = Real 0']
    L += ['End', '']
    return "\n".join(L) + "\n"


def _run(exe, sif_name, wd, log=None):
    from ...core import runctl
    from ..structural.run_elmer import elmer_threads
    env = dict(os.environ, ELMER_HOME=os.path.dirname(os.path.dirname(exe)), OMP_NUM_THREADS=str(elmer_threads()))
    env["PATH"] = os.path.dirname(exe) + os.pathsep + env.get("PATH", "")
    p = runctl.run([exe, sif_name], capture_output=True, text=True, creationflags=NOWIN, env=env, cwd=wd,
                   errors="replace")
    txt = (p.stdout or "") + "\n" + (p.stderr or "")
    with open(os.path.join(wd, sif_name.replace(".sif", ".log")), "w", encoding="utf-8") as fh:
        fh.write(txt)
    bad = [l for l in txt.splitlines() if "ERROR" in l.upper() and "ERROR CODE: 0" not in l.upper()]
    if p.returncode != 0 or bad:
        raise RuntimeError("ElmerSolver (MagnetoDynamics) failed: " + " | ".join((bad or txt.splitlines())[-4:]))
    if log:
        it = re.findall(r"(?:ComputeChange|CheckStepSize): NS \(ITER=\s*(\d+)\)", txt)
        log(f"  Elmer: solved{(' (' + it[-1] + ' nonlinear iterations)') if it else ''}")
    return txt


def _read_dg(mesh, folder):
    """Element-nodal B from Elmer's discontinuous (DG) VTU output: every element has its own points."""
    from ..fullwave.run_elmer_fw import read_vtu_ascii
    vt = sorted(glob.glob(os.path.join(folder, "case*.vtu")))
    if not vt:
        raise RuntimeError("Elmer wrote no results")
    txt = open(vt[-1], encoding="utf-8", errors="replace").read()
    pts, arr = read_vtu_ascii(vt[-1])
    con = re.search(r'<DataArray[^>]*Name="connectivity"[^>]*>(.*?)</DataArray>', txt, re.S)
    key = next((k for k in arr if k.lower().startswith("magnetic flux density e")), None)
    if key is None or con is None:
        raise RuntimeError(f"Elmer result has no elemental flux density (arrays: {sorted(arr)})")
    offs = re.search(r'<DataArray[^>]*Name="offsets"[^>]*>(.*?)</DataArray>', txt, re.S)
    typ = re.search(r'<DataArray[^>]*Name="types"[^>]*>(.*?)</DataArray>', txt, re.S)
    flat = np.array(con.group(1).split(), int)
    off = np.array(offs.group(1).split(), int)
    ty = np.array(typ.group(1).split(), int)
    start = np.concatenate([[0], off[:-1]])
    vol = np.where(ty == (24 if mesh.tets.shape[1] == 10 else 10))[0]       # the tetrahedra, in mesh order
    if len(vol) != len(mesh.tets):
        raise RuntimeError(f"Elmer result has {len(vol)} tetrahedra, the mesh {len(mesh.tets)}")
    conn = flat[start[vol][:, None] + np.arange(mesh.tets.shape[1])[None, :]]
    B = np.asarray(arr[key], float).reshape(-1, 3)[conn]                    # (E, 10, 3) in Elmer's node order
    P = pts[conn]
    # Elmer keeps the element order of mesh.elements; match each element's points to our node order
    ours = mesh.nodes[mesh.tets] * 1e-3 if np.ptp(pts) < 0.01 * np.ptp(mesh.nodes) else mesh.nodes[mesh.tets]
    # in blocks of 50,000 elements, as fx_mag3d.py (review 2026-12-24: the (E, 10, 10, 3) differences at once were
    # 1.2 GB at 500,000 elements)
    nn, tol = mesh.tets.shape[1], 1e-6 * np.ptp(ours)
    perm = np.zeros((len(ours), nn), np.int64)
    for s0 in range(0, len(ours), 50000):
        s1 = min(s0 + 50000, len(ours))
        dist = np.linalg.norm(ours[s0:s1, :, None, :] - P[s0:s1, None, :, :], axis=3)
        perm[s0:s1] = np.argmin(dist, axis=2)
        if np.take_along_axis(dist, perm[s0:s1, :, None], axis=2).max() > tol:
            raise RuntimeError("Elmer adapter: the result points do not match the mesh elements")
    return np.take_along_axis(B, perm[:, :, None], axis=1)


def check_converged(txt, nonlinear):
    """Raise when Elmer went on without a solution (it does not stop by itself: Abort Not Converged = False)."""
    lost = [l.strip() for l in txt.splitlines() if re.search(r"(did not|not) converge|failed convergence", l, re.I)]
    if lost:
        raise RuntimeError("Elmer: the equations were not solved to the tolerance (" + lost[-1][-160:] + ")")
    ch = re.findall(r"ComputeChange: NS \(ITER=\s*\d+\) \(NRM,RELC\): \(\s*\S+\s+(\S+)\s*\) :: mgdynamics", txt)
    if nonlinear and ch and not float(ch[-1]) < 1e-5:
        raise RuntimeError(f"Elmer: the B-H curve iteration did not settle (last change {float(ch[-1]):.2g} after "
                           f"{len(ch)} iterations): no result from Elmer")


def solve(prob, mesh, wd, log=None):
    from ..structural.run_elmer import find_elmer, write_mesh
    exe = find_elmer()
    if not exe:
        raise RuntimeError("ElmerSolver.exe not found")
    from .m3mesh import OUTER_TAG
    quad = int(prob.get("order", 2)) == 2
    em = mesh
    if not quad:
        # first-order edge elements: Elmer wants 4-node tetrahedra (its p-basis refuses the 10-node ones)
        import copy as _copy
        em = _copy.copy(mesh)
        em.tets = mesh.tets[:, :4]
    # held boundary (n x A given): the outer sphere and the 'tangential' symmetry planes; the 'normal' planes get no
    # boundary elements - Elmer's natural condition there is H x n = 0 (B normal to the plane)
    held = [OUTER_TAG] + [int(s["tag"]) for s in (prob.get("symmetry") or []) if s.get("field") == "tangential"]
    write_mesh(None, em, [held], os.path.join(wd, "mesh"), single=False)
    name = "m3"
    with open(os.path.join(wd, name + ".sif"), "w") as fh:
        fh.write(_sif(prob, mesh, name, quad=quad))
    for f in glob.glob(os.path.join(wd, name, "*.vtu")):
        os.remove(f)
    txt = _run(exe, name + ".sif", wd, log)
    it = re.findall(r"(?:ComputeChange|CheckStepSize): NS \(ITER=\s*(\d+)\)", txt)
    check_converged(txt, any(q["kind"] == "nonlinear" for q in prob["regions"].values()))
    B = _read_dg(em, os.path.join(wd, name))
    if not quad:                                   # (E, 4, 3) -> the 10 nodes (edge mid-points: the mean)
        from ...core.mesher import TET10_EDGES
        B = np.concatenate([B, np.stack([0.5 * (B[:, i] + B[:, j]) for i, j in TET10_EDGES], axis=1)], axis=1)
    return {"B_el": B,
            "solver": "Elmer WhitneyAV (" + ("quadratic" if int(prob.get("order", 2)) == 2 else "linear")
                      + " edge elements)", "newton": int(it[-1]) if it else 0}
