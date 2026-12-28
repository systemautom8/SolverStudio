"""Elmer FEM adapter (CSC, ElmerSolver 26.1 Windows build): static, frequency, steady thermal.

Runs natively on Windows - a second (with Kratos / scikit-fem a third) independent solver on a PC without WSL.
Writes Elmer's own mesh files (mesh.header/nodes/elements/boundary) and a solver input file (case.sif) exactly as an
Elmer user would, runs ElmerSolver, and reads the results back from its VTU output.

Units: mm, N, MPa, tonne/mm^3 (structural); W/(mm K), W/mm^2 (thermal) - Elmer itself has no units.

    python -m solverstudio.modules.structural.run_elmer job.json
"""
from __future__ import annotations

import glob
import os
import re
import subprocess
import sys

import numpy as np

from .common import load_job, face_tri6, face_node_ids, throughput
from .model import mm_units, body_material
from ...core.mesher import tri6_integrals

NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
TYPES = ("static", "frequency", "thermal")
ITERATIVE_ABOVE = 60000          # unknowns above which static / thermal solves use the iterative solver (see _sif)


def _n_eigen(st) -> int:
    """Eigenvalues Elmer computes for a frequency study of n modes: n plus spares (see _sif)."""
    n = max(int(st.n_modes), 1)
    return n + max(4, n // 2)


def find_elmer():
    """ElmerSolver.exe: the all-in-one package's copy first, then the usual install places."""
    roots = []
    if os.environ.get("SOLVERSTUDIO_BUNDLE"):
        roots.append(os.path.join(os.environ["SOLVERSTUDIO_BUNDLE"], "solvers", "Elmer"))
    home = os.path.expanduser("~")
    roots += [os.path.join(home, "ElmerFEM"), os.environ.get("ELMER_HOME", ""), r"C:\Program Files\Elmer 26.1",
              r"C:\Program Files\Elmer"]
    for r in roots:
        if not r or not os.path.isdir(r):
            continue
        for p in [os.path.join(r, "bin", "ElmerSolver.exe")] + glob.glob(os.path.join(r, "*", "bin", "ElmerSolver.exe")):
            if os.path.isfile(p):
                return p
    return None


def available():
    return find_elmer() is not None


def elmer_threads() -> int:
    """OpenMP threads for ElmerSolver: SOLVERSTUDIO_ELMER_THREADS, else 1 (the tested setting)."""
    env = os.environ.get("SOLVERSTUDIO_ELMER_THREADS", "")
    return max(1, int(env)) if env.isdigit() else 1


def _parents(mesh):
    """corner triple (sorted) -> 1-based tetra id, for the boundary elements' parent field."""
    T = mesh.tets[:, :4]
    d = {}
    for k, (a, b, c, e) in enumerate(T):
        for f in ((a, b, c), (a, b, e), (a, c, e), (b, c, e)):
            d.setdefault(tuple(sorted(f)), k + 1)
    return d


def write_mesh(st, mesh, groups, folder, single=False):
    """groups: list of face lists; boundary tag = index + 1. Bodies: 1-based position in mesh.bodies."""
    os.makedirs(folder, exist_ok=True)
    P, T = mesh.nodes, mesh.tets
    etype = 510 if mesh.quadratic else 504
    btype = 306 if mesh.quadratic else 303
    bidx = {b: i + 1 for i, b in enumerate(mesh.bodies)}
    with open(os.path.join(folder, "mesh.nodes"), "w") as fh:
        fh.write("".join(f"{i + 1} -1 {p[0]:.12e} {p[1]:.12e} {p[2]:.12e}\n" for i, p in enumerate(P)))
    # Elmer 510: corners, then edges (1-2)(2-3)(3-1)(1-4)(2-4)(3-4) = the mesher's canonical order
    with open(os.path.join(folder, "mesh.elements"), "w") as fh:
        fh.write("".join(f"{k + 1} {1 if single else bidx.get(int(b), 1)} {etype} " + " ".join(str(int(x) + 1) for x in t) + "\n"
                         for k, (t, b) in enumerate(zip(T, mesh.tet_body))))
    par = _parents(mesh)
    rows, nb = [], 0
    for g, faces in enumerate(groups):
        for t in face_tri6(mesh, faces):
            nb += 1
            p1 = par.get(tuple(sorted(int(x) for x in t[:3])), 0)
            rows.append(f"{nb} {g + 1} {p1} 0 {btype} " + " ".join(str(int(x) + 1) for x in t) + "\n")
    with open(os.path.join(folder, "mesh.boundary"), "w") as fh:
        fh.write("".join(rows))
    with open(os.path.join(folder, "mesh.header"), "w") as fh:
        fh.write(f"{len(P)} {len(T)} {nb}\n{2 if nb else 1}\n{etype} {len(T)}\n" + (f"{btype} {nb}\n" if nb else ""))


def _num(x):
    return f"{float(x):.12e}"


def _sif(st, mesh, groups, roles, n_bodies):
    L = ['Header', '  Mesh DB "." "mesh"', '  Results Directory "out"', 'End', '',
         'Simulation', '  Max Output Level = 4', '  Coordinate System = Cartesian 3D',
         '  Simulation Type = Steady State', '  Steady State Max Iterations = 1', '  Output Intervals = 1', 'End', '',
         'Constants', '  Stefan Boltzmann = 5.670374e-14', 'End', '']
    thermal = st.type == "thermal"
    grav = [l for l in st.loads if l.kind == "gravity"] if not thermal else []
    for b in range(1, n_bodies + 1):
        L += [f'Body {b}', '  Equation = 1', f'  Material = {b}'] + ([f'  Body Force = {b}'] if grav or
                                                                     (thermal and st.heat_source) else []) + ['End', '']
    from .model import body_conductivity
    for b in range(1, n_bodies + 1):
        mat = body_material(st, mesh.bodies[b - 1]) if n_bodies > 1 else st.material
        E, nu, rho = mm_units(mat)
        if thermal:                                     # each body its own conductivity (the study's for one body)
            L += [f'Material {b}', f'  Heat Conductivity = {_num(body_conductivity(st, mat) * 1e-3)}',
                  f'  Density = {_num(rho)}', 'End', '']
        else:
            L += [f'Material {b}', f'  Youngs Modulus = {_num(E)}', f'  Poisson Ratio = {_num(nu)}',
                  f'  Density = {_num(rho)}', 'End', '']
    if grav:
        g = np.zeros(3)
        for ld in grav:
            d = np.asarray(ld.direction, float)
            g += d / np.linalg.norm(d) * ld.value * 1000.0             # mm/s^2
        for b in range(1, n_bodies + 1):              # each body's own weight
            mat = body_material(st, mesh.bodies[b - 1]) if n_bodies > 1 else st.material
            _, _, rho = mm_units(mat)
            L += [f'Body Force {b}'] + [f'  Stress Bodyforce {i + 1} = {_num(rho * g[i])}' for i in range(3)] +                  ['End', '']
    if thermal and st.heat_source:
        raise SystemExit("Elmer adapter: volumetric heat sources are not wired in")
    L += ['Equation 1', '  Active Solvers(2) = 1 2', 'End', '']
    if thermal:
        L += ['Solver 1', '  Equation = Heat Equation', '  Procedure = "HeatSolve" "HeatSolver"',
              '  Variable = Temperature', '  Calculate Loads = True']
    else:
        L += ['Solver 1', '  Equation = Linear elasticity', '  Procedure = "StressSolve" "StressSolver"',
              '  Variable = -dofs 3 Displacement', '  Calculate Loads = True', '  Displace Mesh = False',
              f'  Calculate Stresses = {"False" if st.type == "frequency" else "True"}']
        if st.type == "frequency":
            # a few more values than asked for: ARPACK asked for exactly n can miss the n-th mode and return the
            # (n+1)-th (measured 2026-12-14, 20 x 10 x 100 mm cantilever: n = 6 gave 12876.8 Hz as mode 6, the other
            # four solvers 12652.2; n = 10 found 12652.2 as the 6th) - the lowest n are kept (frequency_results)
            L += ['  Eigen Analysis = True', f'  Eigen System Values = {_n_eigen(st)}',
                  '  Eigen System Select = Smallest Magnitude', '  Eigen System Convergence Tolerance = 1.0e-9',
                  '  Eigen System Max Iterations = 3000', '  Eigen System Shift = 0.0']
    n_unknowns = len(mesh.nodes) * (1 if thermal else 3)
    if n_unknowns > ITERATIVE_ABOVE and st.type != "frequency":
        # Elmer's UMFPack here is the 32-bit-index build: it stops with "umf4num: -1" (out of memory) on large
        # quadratic models (150,000 unknowns failed, 2026-12-09). Above this size: BiCGStab(l) with ILU1, converged
        # to a tight tolerance, and an error instead of an unconverged answer.
        L += ['  Linear System Solver = Iterative', '  Linear System Iterative Method = BiCGStabl',
              '  BiCGstabl polynomial degree = 4', '  Linear System Preconditioning = ILU1',
              '  Linear System Max Iterations = 20000', '  Linear System Convergence Tolerance = 1.0e-10',
              '  Linear System Abort Not Converged = True', '  Linear System Residual Output = 200']
    else:
        L += ['  Linear System Solver = Direct', '  Linear System Direct Method = UMFPack']
    L += ['  Steady State Convergence Tolerance = 1.0e-9', 'End', '',
          'Solver 2', '  Exec Solver = After All', '  Equation = "ResultOutput"',
          '  Procedure = "ResultOutputSolve" "ResultOutputSolver"', '  Output File Name = case',
          '  Vtu Format = True', '  Ascii Output = True', '  Save Geometry Ids = True', 'End', '']
    for g, (kind, item) in enumerate(roles):
        L += [f'Boundary Condition {g + 1}', f'  Target Boundaries(1) = {g + 1}']
        if kind == "fix":
            f = item
            if f.kind == "fixed":
                L += [f'  Displacement {i} = 0.0' for i in (1, 2, 3)]
            elif f.kind in ("fix_x", "fix_y", "fix_z"):
                L += [f'  Displacement {"xyz".index(f.kind[-1]) + 1} = 0.0']
            elif f.kind == "roller":
                ax = _roller_axis(mesh, f)
                L += [f'  Displacement {ax + 1} = 0.0'] if ax is not None else                     ['  Normal-Tangential Displacement = True', '  Displacement 1 = 0.0']
            else:
                raise SystemExit(f"Elmer adapter: fixture {f.kind} not supported")
        else:
            ld = item
            if ld.kind == "force":
                d = np.asarray(ld.direction, float)
                # over the faces' own (curved, 6-node) area, which Elmer integrates on: total F (review 2026-12-24:
                # the flat corner-triangle area made it 1.1 % high at 12 elements per circle)
                tr = d / np.linalg.norm(d) * ld.value / mesh.face_area_curved(ld.faces)     # uniform traction
                L += [f'  Force {i + 1} = {_num(tr[i])}' for i in range(3)]
            elif ld.kind == "pressure":
                L += [f'  Normal Force = {_num(-ld.value)}']                        # outward traction = -p
            elif ld.kind == "temperature":
                L += [f'  Temperature = {_num(ld.value)}']
            elif ld.kind == "heat_flux":
                L += [f'  Heat Flux = {_num(ld.value / mesh.face_area_curved(ld.faces))}']     # (as Force)
            elif ld.kind == "convection":
                L += [f'  Heat Transfer Coefficient = {_num(ld.value * 1e-6)}',
                      f'  External Temperature = {_num(ld.value2)}']
            else:
                raise SystemExit(f"Elmer adapter: load {ld.kind} not supported")
        L += ['End', '']
    return "\n".join(L) + "\n"


def _roller_axis(mesh, f):
    """Axis (0/1/2) normal to a flat axis-aligned roller face, else None (then Elmer's normal-tangential form)."""
    from .common import roller_axis
    return roller_axis(mesh, f.faces, strict=False, tol=0.999999)


def _face_nodal(mesh, faces, per_area):
    """Consistent nodal values of a uniform per-area quantity on the faces: int N_i dA of every node over the faces'
    own triangles, curved on a 10-node mesh, as Elmer integrates them (flat 6-node faces: a third on each mid-side
    node, none on the corners; 3-node faces: a third on each corner; review 2026-12-24: the flat thirds were used on
    curved faces too). per_area: scalar or (3,) vector."""
    P = mesh.nodes
    t6 = face_tri6(mesh, faces)
    v = np.asarray(per_area, float)
    out = np.zeros((len(P),) + v.shape)
    np.add.at(out, t6, np.multiply.outer(tri6_integrals(P, t6), v))
    return out


M6 = np.array([[6, -1, -1, 0, -4, 0], [-1, 6, -1, 0, 0, -4], [-1, -1, 6, -4, 0, 0],
               [0, 0, -4, 32, 16, 16], [-4, 0, 0, 16, 32, 16], [0, -4, 0, 16, 16, 32]], float) / 180.0
M3 = np.array([[2, 1, 1], [1, 2, 1], [1, 1, 2]], float) / 12.0


def _face_mass_times(mesh, faces, T):
    """Nodal vector  int N_i T dA  over the faces (T interpolated by the face's own shape functions, on the faces' own
    curved triangles as Elmer integrates them; on flat ones the same as the triangle mass matrices M6 / M3)."""
    P = mesh.nodes
    t6 = face_tri6(mesh, faces)
    out = np.zeros(len(P))
    np.add.at(out, t6, tri6_integrals(P, t6, values=np.asarray(T, float)))
    return out


def read_vtu(path):
    import vtk
    from vtk.util.numpy_support import vtk_to_numpy
    rd = vtk.vtkXMLUnstructuredGridReader()
    rd.SetFileName(path)
    rd.Update()
    g = rd.GetOutput()
    pts = vtk_to_numpy(g.GetPoints().GetData()).astype(float)
    pd = g.GetPointData()
    arrs = {pd.GetArrayName(i): vtk_to_numpy(pd.GetArray(i)) for i in range(pd.GetNumberOfArrays())}
    return pts, arrs


def _order(mesh, pts, arrs):
    """Index into the VTU points for every mesh node (by GeometryIds, checked against the coordinates)."""
    n = len(mesh.nodes)
    tol = 1e-6 * max(np.ptp(mesh.nodes), 1)
    # Elmer keeps the node order of its mesh files: the identity, if every point matches its node, is exact - also
    # where two nodes share a position (the two faces of a crack), which a nearest-point search would mix up
    # (found 2026-12-09: K_I off by 26 % on a cracked plate)
    if len(pts) == n and np.allclose(pts, mesh.nodes, atol=tol):
        return np.arange(n)
    gid = arrs.get("GeometryIds")
    if gid is not None and len(gid) == len(pts):
        idx = np.full(n, -1)
        idx[np.asarray(gid, int).ravel() - 1] = np.arange(len(pts))
        if (idx >= 0).all() and np.allclose(pts[idx], mesh.nodes, atol=1e-6 * max(np.ptp(mesh.nodes), 1)):
            return idx
    from scipy.spatial import cKDTree
    d, idx = cKDTree(pts).query(mesh.nodes)
    if d.max() > 1e-6 * max(np.ptp(mesh.nodes), 1):
        raise SystemExit("Elmer adapter: the result points do not match the mesh nodes")
    return idx


def main(job_path):
    st, mesh, out = load_job(job_path)
    if st.type not in TYPES:
        raise SystemExit(f"Elmer adapter: study type {st.type} not implemented")
    if mesh.is_hex or st.ortho or st.prestress or st.transient:
        raise SystemExit("Elmer adapter: hexahedra, orthotropic parts, pre-stress and transients are not wired in")
    exe = find_elmer()
    if not exe:
        raise SystemExit("ElmerSolver.exe not found")
    roles, groups = [], []
    if st.type != "thermal":
        for f in st.fixtures:
            roles.append(("fix", f))
            groups.append(list(f.faces))
    for ld in st.loads:
        if ld.kind == "gravity":
            continue
        roles.append(("load", ld))
        groups.append(list(ld.faces))
    from .model import has_body_materials
    nb = len(mesh.bodies) if (has_body_materials(st) and len(mesh.bodies) > 1) else 1
    write_mesh(st, mesh, groups, "mesh", single=nb == 1)
    with open("case.sif", "w") as fh:
        fh.write(_sif(st, mesh, groups, roles, nb))
    with open("ELMERSOLVER_STARTINFO", "w") as fh:
        fh.write("case.sif\n1\n")
    for f in glob.glob(os.path.join("out", "*.vtu")):
        os.remove(f)
    env = dict(os.environ, ELMER_HOME=os.path.dirname(os.path.dirname(exe)),
               OMP_NUM_THREADS=str(elmer_threads()))
    env["PATH"] = os.path.dirname(exe) + os.pathsep + env.get("PATH", "")
    p = subprocess.run([exe, "case.sif"], capture_output=True, text=True, creationflags=NOWIN, env=env,
                       errors="replace")
    log = p.stdout + "\n" + p.stderr
    with open("elmer.log", "w", encoding="utf-8") as fh:
        fh.write(log)
    print(log[-2500:])
    if p.returncode != 0 or "ERROR" in log.upper().replace("ERROR CODE: 0", ""):
        bad = [l for l in log.splitlines() if "ERROR" in l.upper()][-5:]
        raise SystemExit("ElmerSolver failed: " + " | ".join(bad or log.splitlines()[-5:]))
    vtus = sorted(glob.glob(os.path.join("out", "case*.vtu")))
    if not vtus:
        raise SystemExit("ElmerSolver wrote no results")
    pts, arrs = read_vtu(vtus[-1])
    idx = _order(mesh, pts, arrs)
    P = mesh.nodes
    res = {"solver": "Elmer " + ("10-node tetra" if mesh.quadratic else "4-node tetra"), "nodes": P}
    low = {k.lower(): k for k in arrs}

    def field(name):
        k = low.get(name.lower())
        return None if k is None else np.asarray(arrs[k], float)[idx]
    fix_nodes = [face_node_ids(mesh, g) for (kind, _), g in zip(roles, groups) if kind == "fix"]
    if st.type == "static":
        res["disp"] = field("displacement")
        vm = field("vonmises")
        if vm is not None:
            res["vm"] = vm.ravel()
        ld = field("displacement loads")
        held = np.zeros((len(P), 3), bool)
        exact = True
        for f in st.fixtures:
            ids = face_node_ids(mesh, f.faces)
            if f.kind == "fixed":
                held[ids] = True
            elif f.kind in ("fix_x", "fix_y", "fix_z"):
                held[ids, "xyz".index(f.kind[-1])] = True
            else:
                ax = _roller_axis(mesh, f)
                if ax is None:
                    exact = False          # normal-tangential: Elmer's loads are not in x, y, z there
                else:
                    held[ids, ax] = True
        if ld is not None and held.any() and exact:
            # Elmer's "Displacement Loads" are the internal forces K u: at a held dof the load applied there is
            # missing (Elmer replaces those rows), so the support reaction is K u minus the load that sits on held
            # dofs - the same correction as CalculiX's RF (run_calculix._load_on_held); measured: tests/bench_elmer.py
            from .run_calculix import _load_on_held
            nf = np.zeros((len(P), 3))
            for l_ in st.loads:
                if l_.kind == "force":
                    d = np.asarray(l_.direction, float)
                    nf += _face_nodal(mesh, l_.faces, d / np.linalg.norm(d) * l_.value /
                                      mesh.face_area_curved(l_.faces))          # (the traction of the sif)
            import copy
            bnd = copy.copy(st)           # body forces stay in Elmer's nodal loads (gravity: exact without correction)
            bnd.loads = [l_ for l_ in st.loads if l_.kind != "gravity"]
            res["reaction"] = np.where(held, ld, 0.0).sum(0) - _load_on_held(bnd, mesh, held, nf)
    elif st.type == "frequency":
        lam = {}
        for l in log.splitlines():
            m = re.match(r"\s*EigenSolve:\s+(\d+)\s*:\s*([-+0-9.Ee]+)", l)
            if m:
                lam[int(m.group(1))] = float(m.group(2))          # (the last solve's values if printed twice)
        if not lam:
            raise SystemExit("Elmer adapter: no eigenvalues in the log")
        keep = sorted(lam, key=lambda k: lam[k])[:int(st.n_modes)]  # the lowest n of the n + spare computed
        vals = np.array([lam[k] for k in keep])
        res["freqs"] = np.sqrt(np.maximum(vals, 0.0)) / (2 * np.pi)
        modes = []
        for k in keep:
            m = field(f"displacement EigenMode{k}")
            if m is None:
                break
            modes.append(m / (np.abs(m).max() or 1))
        if len(modes) == len(keep):
            res["modes"] = np.array(modes)
    else:
        T = field("temperature")
        res["temp"] = T.ravel()
        tl = field("temperature loads")
        tfaces = [ld.faces for ld in st.loads if ld.kind == "temperature"]
        if tl is not None and tfaces:
            # as for the reactions: Elmer's nodal heat loads hold the conduction part only - every boundary term at a
            # held node is missing (flux, and both parts of convection h (T_amb - T)), so they are added here with
            # the element's own integrals (6-node triangle mass matrix for h T); measured: tests/bench_elmer.py E9
            tl = tl.ravel()
            T = res["temp"]
            fq = np.zeros(len(P))
            for l_ in st.loads:
                if l_.kind == "heat_flux":
                    fq += _face_nodal(mesh, l_.faces, l_.value / mesh.face_area_curved(l_.faces))   # (as the sif)
                elif l_.kind == "convection":
                    h = l_.value * 1e-6
                    fq += _face_nodal(mesh, l_.faces, h * l_.value2) - h * _face_mass_times(mesh, l_.faces, T)
            flows = [float((tl - fq)[face_node_ids(mesh, f)].sum()) for f in tfaces]
            res["heat"] = throughput(flows)        # W through the held faces (entering, or leaving when all are sinks)
    np.savez_compressed(out, **res)


if __name__ == "__main__":
    main(sys.argv[1])
