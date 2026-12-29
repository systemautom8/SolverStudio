"""Elmer adapter for shells: ShellSolver (CSC, M. Malinen), the third independent shell code.

Elmer's own formulation (Elmer Models Manual ch. 8): a 3-D-based shell model on 3/4-node elements with strain
reduction operators against locking; the mid-surface is reconstructed from the nodal director (mesh.director: the
true surface normal where the model gives one, else the averaged element normal). "Rotate DOFs = True" makes dofs
4-6 the Cartesian rotation components, so held rotations map one to one. Pressure: the Body Force "Normal
Pressure", a nodal force: "U i Load" at Target Nodes. Beams and self weight are not wired in (the adapter refuses
such models).

    python -m solverstudio.modules.shells.elmer_shell model.json result.npz
"""
from __future__ import annotations

import glob
import os
import subprocess
import sys

import numpy as np

from .model import ShellModel, ShellResult, save_result

NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0


def _n(x):
    return f"{float(x):.12e}"


def node_normals(m: ShellModel):
    P = np.asarray(m.nodes, float)
    if m.options.get("normals") is not None:
        nn = np.asarray(m.options["normals"], float)
        return nn / np.linalg.norm(nn, axis=1)[:, None]
    nn = np.zeros_like(P)
    for g in m.shells:
        c = np.asarray(g["conn"], int)
        v = np.cross(P[c[:, 1]] - P[c[:, 0]], P[c[:, -1]] - P[c[:, 0]])
        for j in range(c.shape[1]):
            np.add.at(nn, c[:, j], v)
    return nn / np.maximum(np.linalg.norm(nn, axis=1), 1e-300)[:, None]


def _has_folds(m: ShellModel) -> bool:
    """True when the model carries per-face directors that differ at a shared node (a fold of the sheet)."""
    if not all("dir" in g for g in m.shells) or len(m.shells) < 2:
        return False
    seen = {}
    for g in m.shells:
        for k, v in zip(g["dir_nodes"], g["dir"]):
            v = np.asarray(v, float)
            if int(k) in seen and abs(seen[int(k)] @ v) < 0.999:
                return True
            seen.setdefault(int(k), v)
    return False


def write_beam_case(m: ShellModel, folder):
    """Beam-only models: BeamSolver3D (Elmer Models Manual ch. 10, Timoshenko beams; section by A, I2, I3, JT and
    the principal direction e2 = the section's width direction y)."""
    from .model import section_props
    if np.linalg.norm(m.gravity) > 0:
        raise SystemExit("Elmer beam adapter: self weight is not wired in")
    mesh = os.path.join(folder, "mesh")
    os.makedirs(mesh, exist_ok=True)
    P = np.asarray(m.nodes, float)
    with open(os.path.join(mesh, "mesh.nodes"), "w") as fh:
        fh.write("".join(f"{i + 1} -1 {_n(p[0])} {_n(p[1])} {_n(p[2])}\n" for i, p in enumerate(P)))
    rows, eid = [], 0
    for bi, g in enumerate(m.beams):
        for row in np.asarray(g["conn"], int):
            eid += 1
            rows.append(f"{eid} {bi + 1} 202 {int(row[0]) + 1} {int(row[1]) + 1}\n")
    with open(os.path.join(mesh, "mesh.elements"), "w") as fh:
        fh.write("".join(rows))
    with open(os.path.join(mesh, "mesh.boundary"), "w") as fh:
        fh.write("")
    with open(os.path.join(mesh, "mesh.header"), "w") as fh:
        fh.write(f"{len(P)} {eid} 0\n1\n202 {eid}\n")
    G = m.E / (2 * (1 + m.nu))
    L = ['Header', '  Mesh DB "." "mesh"', '  Results Directory "out"', 'End', '',
         'Simulation', '  Max Output Level = 4', '  Coordinate System = Cartesian 3D',
         '  Simulation Type = Steady State', '  Steady State Max Iterations = 1', '  Output Intervals = 1', 'End', '']
    for bi, g in enumerate(m.beams):
        sp = section_props(g["section"])
        o = np.asarray(g.get("orient", [0, 0, 1]), float)
        c = np.asarray(g["conn"], int)
        ax = P[c[0, 1]] - P[c[0, 0]]
        ax = ax / np.linalg.norm(ax)
        e2 = o - ax * (o @ ax)
        e2 = e2 / np.linalg.norm(e2)
        L += [f'Body {bi + 1}', '  Equation = 1', f'  Material = {bi + 1}', 'End', '',
              f'Material {bi + 1}', f'  Youngs Modulus = {_n(m.E)}', f'  Shear Modulus = {_n(G)}',
              f'  Density = {_n(m.rho)}', f'  Cross Section Area = {_n(sp["A"])}',
              f'  Torsional Constant = {_n(sp["J"])}',
              # Elmer: I2 = int y3^2 dA (about e2 = our y) = our Iy; I3 = int y2^2 dA = our Iz
              f'  Second Moment of Area 2 = {_n(sp["Iy"])}', f'  Second Moment of Area 3 = {_n(sp["Iz"])}',
              f'  Principal Direction 2(3) = {_n(e2[0])} {_n(e2[1])} {_n(e2[2])}', 'End', '']
    eig = m.analysis == "frequency"
    if m.analysis == "buckling":
        raise SystemExit("Elmer beam adapter: buckling is not available in BeamSolver3D")
    L += ['Equation 1', '  Active Solvers(2) = 1 2', 'End', '',
          'Solver 1', '  Equation = Beams', '  Procedure = "BeamSolver3D" "TimoshenkoSolver"',
          '  Variable = Deflection[U:3 Theta:3]', '  Linear System Solver = Direct',
          '  Linear System Direct Method = Umfpack']
    if eig:
        L += ['  Eigen Analysis = True', f'  Eigen System Values = {2 * int(m.n_modes) + 2}',
              '  Eigen System Select = Smallest Magnitude', '  Eigen System Convergence Tolerance = 1.0e-9']
    L += ['End', '', 'Solver 2', '  Exec Solver = After Simulation', '  Equation = "result output"',
          '  Procedure = "ResultOutputSolve" "ResultOutputSolver"', '  Output File Name = "case"',
          '  Vtu Format = True', '  Ascii Output = True', '  Single Precision = False', '  Save Geometry Ids = True']
    L += (['  Eigen Analysis = True'] if eig else []) + ['End', '']
    L += _bc_lines(m, "Theta")
    with open(os.path.join(folder, "case.sif"), "w") as fh:
        fh.write("\n".join(L) + "\n")


def _bc_lines(m: ShellModel, rot):
    L, bc, held = [], 0, {}
    for b in m.bcs:
        for nd in b["nodes"]:
            held.setdefault(int(nd), set()).update(int(x) for x in b["dofs"])
    by_set = {}
    for nd, ds in held.items():
        by_set.setdefault(tuple(sorted(ds)), []).append(nd)
    for ds, nodes in by_set.items():
        bc += 1
        L += [f'Boundary Condition {bc}', f'  Target Nodes({len(nodes)}) = ' + " ".join(str(n + 1) for n in nodes)]
        L += [f'  {"U" if d <= 3 else rot} {(d - 1) % 3 + 1} = Real 0.0' for d in ds] + ['End', '']
    for f in m.forces:
        F = np.asarray(f["F"], float)
        if rot == "DNU" and np.any(F[3:]):
            raise SystemExit("Elmer shell adapter: nodal moments are not wired in")
        bc += 1
        L += [f'Boundary Condition {bc}', f'  Target Nodes({len(f["nodes"])}) = ' +
              " ".join(str(int(n) + 1) for n in f["nodes"])]
        L += [f'  U {i + 1} Load = Real {_n(F[i])}' for i in range(3) if F[i]]
        L += [f'  {rot} {i + 1} Load = Real {_n(F[3 + i])}' for i in range(3) if F[3 + i]] + ['End', '']
    return L


def write_case(m: ShellModel, folder):
    if m.beams and not m.shells:
        return write_beam_case(m, folder)
    if m.beams:
        raise SystemExit("Elmer shell adapter: shells and beams together are not wired in")
    if np.linalg.norm(m.gravity) > 0:
        raise SystemExit("Elmer shell adapter: self weight is not wired in")
    mesh = os.path.join(folder, "mesh")
    os.makedirs(mesh, exist_ok=True)
    P = np.asarray(m.nodes, float)
    with open(os.path.join(mesh, "mesh.nodes"), "w") as fh:
        fh.write("".join(f"{i + 1} -1 {_n(p[0])} {_n(p[1])} {_n(p[2])}\n" for i, p in enumerate(P)))
    nn = node_normals(m)
    with open(os.path.join(mesh, "mesh.director"), "w") as fh:
        fh.write("".join(f"{i + 1} {_n(d[0])} {_n(d[1])} {_n(d[2])}\n" for i, d in enumerate(nn)))
    rows, counts, eid = [], {}, 0
    # pressure: elements grouped by their TOTAL pressure, one body and Body Force per value - two pressures on one
    # element add up as in the other solvers (the last one silently replaced the first: review 2026-12-24)
    ptot = {gi: np.zeros(len(g["conn"])) for gi, g in enumerate(m.shells)}
    for pr in m.pressures:
        gi = int(pr["group"])
        el = np.arange(len(m.shells[gi]["conn"])) if pr.get("elems") is None else np.asarray(pr["elems"], int)
        np.add.at(ptot[gi], el, float(pr["p"]))
    pvals = sorted({float(v) for a in ptot.values() for v in a if v != 0.0})
    bodies = []
    for gi, g in enumerate(m.shells):
        c = np.asarray(g["conn"], int)
        et = {3: 303, 4: 404}[c.shape[1]]
        for row, pv in zip(c, ptot[gi]):
            key = (float(g["t"]), pvals.index(float(pv)) + 1 if pv != 0.0 else 0)
            if key not in bodies:
                bodies.append(key)
            eid += 1
            rows.append(f"{eid} {bodies.index(key) + 1} {et} " + " ".join(str(int(x) + 1) for x in row) + "\n")
            counts[et] = counts.get(et, 0) + 1
    with open(os.path.join(mesh, "mesh.elements"), "w") as fh:
        fh.write("".join(rows))
    # a fold (a node whose faces have different normals): the director must jump across it. Elmer Models Manual 8.3 /
    # 8.5: elementwise director data (mesh.elements.data, "may generally be discontinuous over adjacent finite
    # elements") with the drilling-dof formulation for a mid-surface that is not smooth
    folds = _has_folds(m)
    edata = os.path.join(mesh, "mesh.elements.data")
    if not folds and os.path.exists(edata):       # left by an earlier run with folds: ElmerSolver would read it
        os.remove(edata)
    if folds:
        lines, e = [], 0
        for g in m.shells:
            dmap = {int(k): np.asarray(v, float) for k, v in zip(g["dir_nodes"], g["dir"])}
            for row in np.asarray(g["conn"], int):
                e += 1
                vals = " ".join(" ".join(_n(x) for x in dmap[int(nd)]) for nd in row)
                lines.append(f"element: {e}\ndirector: {vals}\nend\n")
        with open(os.path.join(mesh, "mesh.elements.data"), "w") as fh:
            fh.write("".join(lines))
    with open(os.path.join(mesh, "mesh.boundary"), "w") as fh:
        fh.write("")
    with open(os.path.join(mesh, "mesh.header"), "w") as fh:
        fh.write(f"{len(P)} {eid} 0\n{len(counts)}\n" + "".join(f"{k} {v}\n" for k, v in counts.items()))
    L = ['Header', '  Mesh DB "." "mesh"', '  Results Directory "out"', 'End', '',
         'Simulation', '  Max Output Level = 4', '  Coordinate System = Cartesian 3D',
         '  Simulation Type = Steady State', '  Steady State Max Iterations = 1', '  Output Intervals = 1', 'End', '']
    for bi, (t, pk) in enumerate(bodies):
        L += [f'Body {bi + 1}', '  Equation = 1', f'  Material = {bi + 1}'] + \
             ([f'  Body Force = {pk}'] if pk else []) + ['End', '']
        L += [f'Material {bi + 1}', f'  Youngs Modulus = {_n(m.E)}', f'  Poisson Ratio = {_n(m.nu)}',
              f'  Density = {_n(m.rho)}', f'  Shell Thickness = {_n(t)}', 'End', '']
    for k, pv in enumerate(pvals):
        # Elmer: "the sum of normal tractions applied to the upper and lower faces", positive along the director
        # (+n); the model's positive p pushes along -n
        L += [f'Body Force {k + 1}', f'  Normal Pressure = {_n(-pv)}', 'End', '']
    eig = m.analysis == "frequency"
    if m.analysis == "buckling":
        raise SystemExit("Elmer shell adapter: buckling is not available in ShellSolver")
    L += ['Equation 1', '  Active Solvers(2) = 1 2', 'End', '',
          'Solver 1', '  Equation = Shell equations', '  Procedure = "ShellSolver" "ShellSolver"',
          '  Variable = Deflection[U:3 DNU:3]', '  Variable DOFs = 6', '  Rotate DOFs = True',
          '  Large Deflection = False', '  Displace Mesh = False'] + \
         (['  Drilling DOFs = True'] if folds else []) + [
          '  Linear System Solver = Direct', '  Linear System Direct Method = Umfpack']
    if eig:
        # twice the modes asked for, then the lowest ones: with exactly n values Arnoldi skipped one (a strip on a
        # fine mesh returned 903.9 Hz as mode 4, the other solvers 732.4 Hz; 2026-12-24)
        L += ['  Eigen Analysis = True', f'  Eigen System Values = {2 * int(m.n_modes) + 2}',
              '  Eigen System Select = Smallest Magnitude', '  Eigen System Convergence Tolerance = 1.0e-9']
    L += ['End', '', 'Solver 2', '  Exec Solver = After Simulation', '  Equation = "result output"',
          '  Procedure = "ResultOutputSolve" "ResultOutputSolver"', '  Output File Name = "case"',
          '  Vtu Format = True', '  Ascii Output = True', '  Single Precision = False', '  Save Geometry Ids = True']
    if eig:
        L += ['  Eigen Analysis = True']
    L += ['End', '']
    L += _bc_lines(m, "DNU")
    with open(os.path.join(folder, "case.sif"), "w") as fh:
        fh.write("\n".join(L) + "\n")


def run(m: ShellModel, workdir) -> ShellResult:
    from ..structural.run_elmer import find_elmer, read_vtu
    exe = find_elmer()
    if not exe:
        raise SystemExit("ElmerSolver.exe not found")
    os.makedirs(workdir, exist_ok=True)
    for f in glob.glob(os.path.join(workdir, "out", "*.vtu")):
        os.remove(f)
    write_case(m, workdir)
    with open(os.path.join(workdir, "ELMERSOLVER_STARTINFO"), "w") as fh:
        fh.write("case.sif\n1\n")
    env = dict(os.environ, ELMER_HOME=os.path.dirname(os.path.dirname(exe)), OMP_NUM_THREADS="1")
    env["PATH"] = os.path.dirname(exe) + os.pathsep + env.get("PATH", "")
    p = subprocess.run([exe, "case.sif"], capture_output=True, text=True, creationflags=NOWIN, env=env,
                       errors="replace", cwd=workdir)
    log = p.stdout + "\n" + p.stderr
    with open(os.path.join(workdir, "elmer.log"), "w", encoding="utf-8") as fh:
        fh.write(log)
    if p.returncode != 0 or "ERROR" in log.upper().replace("ERROR CODE: 0", ""):
        bad = [l for l in log.splitlines() if "ERROR" in l.upper()][-5:]
        raise SystemExit("ElmerSolver failed: " + " | ".join(bad or log.splitlines()[-5:]))
    vtus = sorted(glob.glob(os.path.join(workdir, "out", "case*.vtu")))
    if not vtus:
        raise SystemExit("ElmerSolver wrote no results")
    n = len(m.nodes)
    r = ShellResult(solver="Elmer BeamSolver3D" if m.beams else "Elmer ShellSolver")
    if m.analysis == "static":
        pts, arrs = read_vtu(vtus[-1])
        low = {k.lower(): k for k in arrs}
        u = np.asarray(arrs[low["u"]], float).reshape(len(pts), -1)
        d = np.zeros((n, 6))
        d[:, :3] = u[:n, :3]
        for rk in ("dnu", "theta"):
            if rk in low:
                d[:, 3:] = np.asarray(arrs[low[rk]], float).reshape(len(pts), -1)[:n, :3]
        r.disp = d
    else:
        import re
        ev = [float(x) for x in re.findall(r"EigenSolve:\s+\d+:\s+([-+0-9.Ee]+)", log)]
        if not ev:
            raise SystemExit("Elmer: no eigenvalues in the log")
        r.freqs = np.sort(np.sqrt(np.maximum(ev, 0)) / (2 * np.pi))[:m.n_modes]
    return r


if __name__ == "__main__":
    mdl = ShellModel.from_json(sys.argv[1])
    save_result(run(mdl, os.path.dirname(os.path.abspath(sys.argv[2]))), sys.argv[2])
