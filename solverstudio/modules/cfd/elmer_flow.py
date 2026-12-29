"""Second solver for liquids whose viscosity depends on the shear rate: Elmer's Navier-Stokes solver on body-fitted tetrahedra.

SU2 has no such fluids, so until 2026-12-25 a flow of blood or of a polymer was solved by OpenFOAM alone and could never be
confirmed. Elmer is independent of it in every part: finite elements instead of finite volumes, its own mesh (Gmsh tetrahedra,
su2_mesh.py), its own viscosity laws (fem/src/MaterialModels.F90, function EffectiveViscosity; s = square of the shear rate):
    power law   mu = K s^((n - 1) / 2), below 'Critical Shear Rate' its value there - the cap OpenFOAM's case has too
    Carreau     mu = mu_inf + (mu_0 - mu_inf) (1 + lambda^2 s)^((n - 1) / 2)
It has no yield stress: a Herschel-Bulkley fluid stays with OpenFOAM alone, and the window says so.
Proven on the exact pipe and duct flows of tests/bench_flow_fluids.py (case "second").

run() writes history.csv, the few numbers crosscheck.su2_goals reads of an SU2 run: pressure and mass flow of every opening.
"""
from __future__ import annotations

import csv
import json
import os
import re
import time

import numpy as np

SIZE = 0.5              # element size / OpenFOAM's cell
CHANGE = 1e-6           # the viscosity iteration has ended: relative change of the solution from one step to the next
STEPS = 200
KINDS = ("inlet_velocity", "inlet_volume_flow", "inlet_mass_flow", "outlet_pressure", "slip_wall")


def supported(study) -> tuple:
    """(Elmer can solve this study, why not)."""
    from ..structural.run_elmer import find_elmer
    fl = study.fluid_obj()
    if fl.model == "HerschelBulkley":
        return False, "neither SU2 nor Elmer has a fluid with a yield stress"
    if study.type != "internal":
        return False, "SU2 has no viscosity that depends on the shear rate, and Elmer is used here for flow through a part only"
    if fl.model == "powerLaw" and (fl.mu_min if fl.n < 1 else fl.mu_max):
        return False, "Elmer's power law has no viscosity limit where the fluid is sheared fast"
    if any(b.kind not in KINDS for b in study.boundaries):
        return False, "boundary type not available in Elmer's part of the check"
    if not find_elmer():
        return False, "Elmer is not installed"
    return True, ""


def read_mesh(path):
    """(points in m, tetrahedra, {marker: triangles}) of a mesh.su2 made of tetrahedra."""
    with open(path) as fh:
        lines = fh.read().split("\n")
    P, T, marks, i = None, None, {}, 0
    while i < len(lines):
        key, _, val = lines[i].partition("=")
        if key == "NELEM":
            n = int(val)
            T = np.array([l.split()[1:5] for l in lines[i + 1:i + 1 + n]], int)
            i += n
        elif key == "NPOIN":
            n = int(val.split()[0])
            P = np.array([l.split()[:3] for l in lines[i + 1:i + 1 + n]], float)
            i += n
        elif key == "MARKER_TAG":
            n = int(lines[i + 1].split("=")[1])
            marks[val.strip()] = np.array([l.split()[1:4] for l in lines[i + 2:i + 2 + n]], int)
            i += n + 1
        i += 1
    return P, T, marks


def _parents(T, tris):
    """The tetrahedron behind every boundary triangle."""
    faces = np.sort(np.concatenate([T[:, c] for c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))]), axis=1)
    n = int(T.max()) + 1
    key = lambda f: (f[:, 0] * n + f[:, 1]) * n + f[:, 2]       # noqa: E731
    k = key(faces)
    o = np.argsort(k)
    at = np.searchsorted(k[o], key(np.sort(tris, axis=1)))
    return o[at] % len(T)


def write_mesh(folder, P, T, marks):
    """Elmer's mesh files; the boundary of marks' i-th entry gets the number i + 1."""
    os.makedirs(folder, exist_ok=True)

    def table(name, *cols):
        with open(os.path.join(folder, name), "w") as fh:
            for row in zip(*cols):
                fh.write(" ".join(str(c) if not isinstance(c, np.ndarray) else " ".join(map(str, c)) for c in row) + "\n")
    with open(os.path.join(folder, "mesh.nodes"), "w") as fh:
        fh.write("".join(f"{i + 1} -1 {p[0]:.12e} {p[1]:.12e} {p[2]:.12e}\n" for i, p in enumerate(P)))
    # Elmer wants tetrahedra of positive volume
    v = np.einsum("ij,ij->i", np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]]), P[T[:, 3]] - P[T[:, 0]])
    T = np.where((v < 0)[:, None], T[:, [0, 2, 1, 3]], T)
    table("mesh.elements", range(1, len(T) + 1), ["1 504"] * len(T), T + 1)
    F = np.concatenate(list(marks.values()))
    tag = np.concatenate([np.full(len(t), i + 1) for i, t in enumerate(marks.values())])
    table("mesh.boundary", range(1, len(F) + 1), tag.tolist(), (_parents(T, F) + 1).tolist(), ["0 303"] * len(F), F + 1)
    with open(os.path.join(folder, "mesh.header"), "w") as fh:
        fh.write(f"{len(P)} {len(T)} {len(F)}\n2\n504 {len(T)}\n303 {len(F)}\n")


def viscosity(study, plan) -> list:
    """The Material lines of the fluid."""
    from flowstudio import case, fluids
    fl = study.fluid_obj()
    if fl.newtonian:
        return [f"  Viscosity = {fl.viscosity:.9g}"]
    if fl.model == "BirdCarreau":
        return [f"  Viscosity = {fl.mu_inf:.9g}", '  Viscosity Model = String "carreau"',
                f"  Viscosity Difference = {fl.viscosity - fl.mu_inf:.9g}", f"  Viscosity Exponent = {fl.n:.9g}",
                f"  Viscosity Transition = {fl.lam:.9g}"]
    # the value the fluid has at this shear rate holds below it: OpenFOAM's cap (n < 1) and floor (n > 1)
    ref = case.shear_reference(study, plan)
    slow = fluids.viscosity_cap(fl, ref) if fl.n < 1 else (fl.mu_min or fl.apparent_viscosity(fluids.CAP_RATE * ref))
    if fl.n < 1 and fl.mu_max:
        slow = min(slow, fl.mu_max)
    rate = (slow / fl.K) ** (1.0 / (fl.n - 1.0)) if abs(fl.n - 1.0) > 1e-9 else 0.0
    return [f"  Viscosity = {fl.K:.9g}", '  Viscosity Model = String "power law"', f"  Viscosity Exponent = {fl.n:.9g}",
            f"  Critical Shear Rate = {rate:.9g}"]


def _solver(relax) -> list:
    return ['  Equation = Navier-Stokes', '  Procedure = "FlowSolve" "FlowSolver"',
            '  Variable = Flow Solution[Velocity:3 Pressure:1]', '  Stabilization Method = Stabilized',
            f'  Nonlinear System Max Iterations = {STEPS}', f'  Nonlinear System Convergence Tolerance = {CHANGE:g}',
            '  Nonlinear System Newton After Iterations = 1000000', '  Nonlinear System Newton After Tolerance = 0',
            f'  Nonlinear System Relaxation Factor = {relax:.6g}', '  Steady State Convergence Tolerance = 1.0e-5',
            '  Linear System Solver = Iterative', '  Linear System Iterative Method = BiCGStabl',
            '  BiCGstabl polynomial degree = 4', '  Linear System Preconditioning = ILU1',
            '  Linear System Max Iterations = 3000', '  Linear System Convergence Tolerance = 1.0e-8',
            '  Linear System Abort Not Converged = True', '  Linear System Residual Output = 0']


def run(study, plan, workdir, surf, size=SIZE) -> float:
    """Mesh, solve and write history.csv; seconds. RuntimeError in plain words when there is no usable result."""
    from flowstudio import case
    from . import su2
    from ..electronics.cht import elmer_run
    t0 = time.time()
    su2.make_mesh(study, plan, workdir, h_surf=size * plan["cell_mm"])
    path = os.path.join(workdir, "mesh.su2")
    P, T, marks = read_mesh(path)
    marks = _flat_parts(study, P, marks)
    write_mesh(os.path.join(workdir, "mesh"), P, T, marks)
    fl, names = study.fluid_obj(), list(marks)
    walls = ["walls"] if "walls" in marks else []
    S = ['Header', '  Mesh DB "." "mesh"', '  Results Directory "out"', 'End', '', 'Simulation', '  Max Output Level = 5',
         '  Coordinate System = Cartesian 3D', '  Simulation Type = Steady State', '  Steady State Max Iterations = 1', 'End', '',
         'Body 1', '  Equation = 1', '  Material = 1', '  Initial Condition = 1', 'End', '',
         'Initial Condition 1', '  Velocity 1 = 0', '  Velocity 2 = 0', '  Velocity 3 = 0', '  Pressure = 0', 'End', '',
         'Material 1', f'  Density = {fl.density:.9g}'] + viscosity(study, plan) + ['End', '',
         'Equation 1', '  Active Solvers(2) = 1 2', 'End', '',
         # each step keeps the viscosity of the last one: it closes in by 1 - relaxation x n, so n = 2 needs half steps
         'Solver 1'] + _solver(min(1.0, 1.0 / fl.n) if not fl.newtonian else 1.0) + ['End', '',
         'Solver 2', '  Exec Solver = After All', '  Equation = "ResultOutput"', '  Procedure = "ResultOutputSolve" "ResultOutputSolver"',
         '  Output File Name = case', '  Vtu Format = True', '  Ascii Output = True', 'End', '']
    for i, name in enumerate(names):
        S += [f'Boundary Condition {i + 1}', f'  Target Boundaries(1) = {i + 1}'] + (
            [f'  Velocity {k} = 0' for k in (1, 2, 3)] if name in walls
            else [f'  Velocity {int(name.split(":")[1]) + 1} = 0'] if ":" in name          # an Ideal wall: no flow through it
            else _opening(study.boundaries[int(name[2:])], surf, plan, path, name, walls, fl)) + ['End', '']
    os.makedirs(os.path.join(workdir, "out"), exist_ok=True)
    vtu, log = elmer_run(workdir, "\n".join(S) + "\n")
    steps = re.findall(r"ComputeChange: NS \(ITER=\s*(\d+)\) \(NRM,RELC\): \(\s*(\S+)\s+(\S+)\s*\)", log)
    last = float(steps[-1][2]) if steps else float("nan")
    if not last <= CHANGE * 1.01:
        raise RuntimeError(f"Elmer's viscosity iteration did not settle in {len(steps)} steps (it still moved by {last:.1e}). "
                           "Try a finer mesh level.")
    U, p = _fields(vtu)
    row = {"Inner_Iter": float(len(steps))}
    for name in names:
        if name in walls or ":" in name:
            continue
        t = marks[name]
        a = 0.5 * np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])
        out = case.face_normal(surf, study.boundaries[int(name[2:])].faces, np.asarray(plan["inside_mm"]))
        a *= np.sign(a @ out)[:, None]
        size_a = np.linalg.norm(a, axis=1)
        row[f"Avg_Press({name})"] = float((p[t].mean(1) * size_a).sum() / size_a.sum())
        row[f"Avg_Massflow({name})"] = float(-fl.density * (U[t].mean(1) * a).sum())            # (what enters is positive, as SU2 has it)
    with open(os.path.join(workdir, "history.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerows([list(row), [repr(v) for v in row.values()]])
    with open(os.path.join(workdir, "elmer.json"), "w", encoding="utf-8") as fh:
        json.dump({"nodes": len(P), "tetrahedra": len(T), "steps": len(steps), "vtu": vtu}, fh)
    return time.time() - t0


def _flat_parts(study, P, marks) -> dict:
    """The boundary triangles with each Ideal wall split by the axis its faces look along: a quarter of a pipe has two cut
    planes that belong to one Ideal wall ("b_2" becomes "b_2:0" and "b_2:1"). (Until 2026-12-28 the mean direction of its
    faces was taken and such a wall refused.)"""
    out = {}
    for name, t in marks.items():
        if name == "walls" or study.boundaries[int(name[2:])].kind != "slip_wall":
            out[name] = t
            continue
        n = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])
        n = np.abs(n) / np.linalg.norm(n, axis=1)[:, None]
        ax = n.argmax(1)
        if n.max(1).min() < 0.99999:
            raise RuntimeError("Elmer's part of the check needs flat Ideal walls that face X, Y or Z.")
        for k in np.unique(ax):
            out[f"{name}:{k}"] = t[ax == k]
    return out


def _opening(b, surf, plan, mesh, name, walls, fl) -> list:
    """Boundary-condition lines of one opening."""
    from flowstudio import case
    from . import su2
    n = case.face_normal(surf, b.faces, np.asarray(plan["inside_mm"]))
    ax = int(np.argmax(np.abs(n)))
    square = abs(n[ax]) > 0.99999 and case.is_flat(surf, b.faces)
    if b.kind == "outlet_pressure":
        # the flow leaves straight; a normal traction of minus the pressure
        return [f"  Velocity {k + 1} = 0" for k in range(3) if square and k != ax] + [
            "  Flow Force BC = True", f"  External Pressure = {-b.value:.9g}"]
    if not case.is_flat(surf, b.faces):
        raise RuntimeError("Elmer's part of the check needs flat inlets.")
    area = case.face_area(surf, b.faces) * 1e-6
    v = {"inlet_velocity": b.value, "inlet_volume_flow": b.value / 60000.0 / area}.get(b.kind, b.value / fl.density / area)
    # the nodes of the rim belong to the wall and stand still: the others carry their share (linear elements: exactly this ratio)
    v *= su2.inlet_area_ratio(mesh, name, walls)
    return [f"  Velocity {k + 1} = {-v * n[k]:.9g}" for k in range(3)]


def _fields(vtu):
    """(velocity m/s, pressure Pa) at the nodes."""
    import pyvista as pv
    g = pv.read(vtu)
    names = {k.lower(): k for k in g.point_data.keys()}
    return np.asarray(g.point_data[names["velocity"]], float), np.asarray(g.point_data[names["pressure"]], float).ravel()


def solution(workdir):
    """(points in mm, velocity m/s, pressure Pa) of a finished run."""
    with open(os.path.join(workdir, "elmer.json"), encoding="utf-8") as fh:
        d = json.load(fh)
    P = read_mesh(os.path.join(workdir, "mesh.su2"))[0]
    return (P * 1000.0,) + _fields(d["vtu"])
