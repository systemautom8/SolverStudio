"""Two-way coupled electric current + heat + structure on Elmer (CSC): Elmer's own coupled iteration.

Elmer's StatCurrentSolver (variable Potential), HeatSolver with "Joule Heat = True" (Elmer computes
sigma grad(phi).grad(phi) from the Potential itself) and StressSolver, iterated by Elmer's own steady-state
(coupled system) loop until every solver's relative change is below the tolerance ("Steady State Max Iterations",
"Steady State Convergence Tolerance", "Nonlinear System Relaxation Factor" - Elmer Solver Manual ch. 5). The
temperature-dependent properties are given to Elmer as functions of its Temperature variable:
  Electric Conductivity  MATC sigma0 / (1 + beta (tx - T0))
  Heat Conductivity      MATC k0 (1 + gamma (tx - T0))
  Youngs Modulus         table (the study's E(T) rows, held constant outside: Elmer's own table interpolation)
  Heat Expansion Coefficient  table of the SECANT coefficient eps_th(T) / (T - T_ref) every 1 K (Elmer's thermal
                         strain is alpha(T) (T - T_ref), docs/research_coupled_twoway.md 2.5)
Deformed shape fed back: StressSolver "Displace Mesh = True" (the next current and heat solves see the moved mesh).
Over time: BDF order 1 (= backward Euler, as scikit-fem), the coupled iteration within every step; the stress is
solved once after the last step.

Units: mm, N, MPa; W/(mm K), S/mm, J/(mm^3 K) - Elmer itself has no units.

    python -m solverstudio.modules.structural.mp_elmer job.json
"""
from __future__ import annotations

import glob
import json
import os
import re
import sys

import numpy as np

from .common import load_job, face_node_ids
from . import multiphysics as mp
from .run_elmer import find_elmer, write_mesh, read_vtu, _order, _num, _roller_axis, _face_nodal, elmer_threads


TABLE_LO, TABLE_HI, TABLE_STEP = -273.0, 4000.0, 0.5       # degC rows of the temperature tables
MASSLESS = 1e-20                  # Elmer "Density": no inertia in the quasi-static stress (see the Material section)


def _table(name, T, vals):
    return [f'  {name} = Variable Temperature', '    Real'] + \
        [f'      {_num(t)} {_num(v)}' for t, v in zip(T, vals)] + ['    End']


def sif(st, mesh, c, roles, every):
    n_steps = max(int(st.n_steps), 1)
    trans = bool(st.transient)
    has_el = any(l.kind in ("voltage", "current") for l in st.loads)
    has_th = any(l.kind in ("temperature", "heat_flux", "convection") for l in st.loads)
    L = ['Header', '  Mesh DB "." "mesh"', '  Results Directory "out"', 'End', '',
         'Simulation', '  Max Output Level = 5', '  Coordinate System = Cartesian 3D',
         f'  Simulation Type = {"Transient" if trans else "Steady State"}',
         f'  Steady State Max Iterations = {c["iterations"] if (has_th or trans) else 1}']
    if trans:
        L += ['  Timestepping Method = BDF', '  BDF Order = 1', f'  Timestep Sizes = {_num(st.t_end / n_steps)}',
              f'  Timestep Intervals = {n_steps}', f'  Output Intervals = {every}']
    else:
        L += ['  Output Intervals = 1']
    L += ['End', '', 'Body 1', '  Equation = 1', '  Material = 1', '  Body Force = 1', '  Initial Condition = 1', 'End',
          '']
    t_start = float(st.t_init if trans else (c["t0"] if has_th else st.t_uniform))
    L += ['Initial Condition 1', f'  Temperature = {_num(t_start)}'] + (['  Potential = 0.0'] if has_el else []) + ['End', '']
    E0, nu = float(st.material["E"]), float(st.material["nu"])
    s0 = float(st.sigma) * 1e-3
    k0 = float(st.conductivity) * 1e-3
    L += ['Material 1']
    # sigma(T), k(T): tables every TABLE_STEP K (Elmer's linear interpolation; a MATC expression gave the same numbers
    # but made every heat assembly ~20x slower, measured 2026-12-13). Rows only where the law is physical (factor >
    # 0.02): Elmer holds the end values beyond them - the run is judged on its temperatures anyway.
    tg = np.arange(TABLE_LO, TABLE_HI + 0.5 * TABLE_STEP, TABLE_STEP)
    if c["rho_beta"]:
        fr = mp.resist_factor(c, tg)
        ok = fr > 0.02
        L += _table("Electric Conductivity", tg[ok], s0 / fr[ok])
    else:
        L += [f'  Electric Conductivity = {_num(s0)}']
    if c["k_beta"]:
        fk = 1.0 + c["k_beta"] * (tg - c["t0"])
        ok = fk > 0.02
        L += _table("Heat Conductivity", tg[ok], k0 * fk[ok])
    else:
        L += [f'  Heat Conductivity = {_num(k0)}']
    # rho c (Elmer's heat equation multiplies Density x Heat Capacity). In a transient run Elmer's StressSolver adds
    # inertia from the same Density (measured 2026-12-13: the end displacement lagged the static value by 21 % with
    # rho c as density); the stress here is quasi-static, so the density is made negligible and the heat capacity
    # carries rho c (their product is what the heat equation uses). Gravity is a body force of its own (below).
    L += [f'  Density = {_num(MASSLESS)}',
          f'  Heat Capacity = {_num(float(st.material["density"]) * float(st.cp) * 1e-9 / MASSLESS)}']
    if c["E_table"]:
        t, e = np.array(c["E_table"], float).T
        tt = np.r_[min(t[0], -273.15) - 1.0, t, max(t[-1], 1e4) + 1.0]     # held constant outside the rows
        ee = np.r_[e[0], e, e[-1]] * 1000.0
        L += _table("Youngs Modulus", tt, ee)
    else:
        L += [f'  Youngs Modulus = {_num(E0 * 1000.0)}']
    L += [f'  Poisson Ratio = {_num(nu)}']
    if c["alpha_table"]:
        L += _table("Heat Expansion Coefficient", tg, mp.alpha_secant(c, st.alpha, st.t_ref, tg))
    else:
        L += [f'  Heat Expansion Coefficient = {_num(st.alpha)}']
    L += [f'  Reference Temperature = {_num(st.t_ref)}', 'End', '']
    L += ['Body Force 1', f'  Joule Heat = Logical {"True" if has_el else "False"}']
    g = np.zeros(3)
    for ld in st.loads:
        if ld.kind == "gravity":
            d = np.asarray(ld.direction, float)
            g += d / np.linalg.norm(d) * ld.value * 1000.0
    rho = float(st.material["density"]) * 1e-12
    if np.any(g):
        L += [f'  Stress Bodyforce {i + 1} = {_num(rho * g[i])}' for i in range(3)]
    L += ['End', '']
    active = [1, 2, 3, 4]
    L += ['Equation 1', f'  Active Solvers({len(active)}) = ' + " ".join(map(str, active)), 'End', '']
    direct = ['  Linear System Solver = Direct', '  Linear System Direct Method = UMFPack']
    ss = [f'  Steady State Convergence Tolerance = {_num(c["tol"])}', '  Nonlinear System Max Iterations = 1']
    L += ['Solver 1', '  Equation = Stat Current Solver', '  Procedure = "StatCurrentSolve" "StatCurrentSolver"',
          '  Variable = Potential', '  Variable DOFs = 1', '  Calculate Joule Heating = True',
          '  Calculate Loads = True'] + ([] if has_el else ['  Exec Solver = Never']) + direct + ss + ['End', '']
    L += ['Solver 2', '  Equation = Heat Equation', '  Procedure = "HeatSolve" "HeatSolver"',
          '  Variable = Temperature', '  Calculate Loads = True'] + ([] if (has_th or trans) else
                                                                    ['  Exec Solver = Never']) + [
          f'  Nonlinear System Relaxation Factor = {_num(c["relax"])}'] + direct + ss + ['End', '']
    stress_after = trans or not c["deform"]
    L += ['Solver 3', '  Equation = Linear elasticity', '  Procedure = "StressSolve" "StressSolver"',
          '  Variable = -dofs 3 Displacement', '  Calculate Stresses = True', '  Calculate Loads = True',
          f'  Displace Mesh = {"True" if c["deform"] and not trans else "False"}']
    if trans:
        # over time: the (quasi-static) stress of every step, after its coupled iteration, before its output
        L += ['  Exec Solver = After Timestep']
    elif stress_after:
        L += ['  Exec Solver = After All']
    L += direct + ss + ['End', '']
    L += ['Solver 4', '  Exec Solver = After Timestep' if trans else '  Exec Solver = After All',
          '  Equation = "ResultOutput"', '  Procedure = "ResultOutputSolve" "ResultOutputSolver"',
          '  Output File Name = case', '  Vtu Format = True', '  Ascii Output = True', '  Save Geometry Ids = True',
          'End', '']
    for gi, (kind, item) in enumerate(roles):
        L += [f'Boundary Condition {gi + 1}', f'  Target Boundaries(1) = {gi + 1}']
        if kind == "fix":
            f = item
            if f.kind == "fixed":
                L += [f'  Displacement {i} = 0.0' for i in (1, 2, 3)]
            elif f.kind in ("fix_x", "fix_y", "fix_z"):
                L += [f'  Displacement {"xyz".index(f.kind[-1]) + 1} = 0.0']
            elif f.kind == "roller":
                ax = _roller_axis(mesh, f)
                L += [f'  Displacement {ax + 1} = 0.0'] if ax is not None else \
                    ['  Normal-Tangential Displacement = True', '  Displacement 1 = 0.0']
            else:
                raise SystemExit(f"Elmer two-way adapter: fixture {f.kind} not supported")
        else:
            ld = item
            if ld.kind == "voltage":
                L += [f'  Potential = {_num(ld.value)}']
            elif ld.kind == "current":
                # per unit of the faces' own (curved, 6-node) area, which Elmer integrates on: the total comes out
                # exact (review 2026-12-24: the flat corner-triangle area made it 1.1 % high at 12 elements per circle)
                L += ['  Current Density BC = Logical True',
                      f'  Current Density = {_num(ld.value / mesh.face_area_curved(ld.faces))}']
            elif ld.kind == "temperature":
                L += [f'  Temperature = {_num(ld.value)}']
            elif ld.kind == "heat_flux":
                L += [f'  Heat Flux = {_num(ld.value / mesh.face_area_curved(ld.faces))}']     # (as Current Density)
            elif ld.kind == "convection":
                L += [f'  Heat Transfer Coefficient = {_num(ld.value * 1e-6)}',
                      f'  External Temperature = {_num(ld.value2)}']
            elif ld.kind == "force":
                d = np.asarray(ld.direction, float)
                tr = d / np.linalg.norm(d) * ld.value / mesh.face_area_curved(ld.faces)        # (as Current Density)
                L += [f'  Force {i + 1} = {_num(tr[i])}' for i in range(3)]
            elif ld.kind == "pressure":
                L += [f'  Normal Force = {_num(-ld.value)}']
            else:
                raise SystemExit(f"Elmer two-way adapter: load {ld.kind} not supported")
        L += ['End', '']
    return "\n".join(L) + "\n"


SS_RE = re.compile(r"ComputeChange:\s*SS\s*\(ITER=\s*(\d+)\)\s*\(NRM,RELC\):\s*\(\s*([-+0-9.EeNnAaIi]+)\s+"
                   r"([-+0-9.EeNnAaIi]+)\s*\)\s*::\s*(.+)$")
TIME_RE = re.compile(r"MAIN:\s*Time:\s*(\d+)\s*/\s*(\d+)")


def history(log, c, trans, dt):
    """Elmer's own steady-state relative change of the temperature per coupled iteration (steady), or per time
    step [t, last change, iterations]; converged?; message."""
    step, per = 0, {}
    for line in log.splitlines():
        mt = TIME_RE.search(line)
        if mt:
            step = int(mt.group(1))
            continue
        ms = SS_RE.search(line)
        if ms and "heat" in ms.group(4).lower():
            per.setdefault(step, []).append((int(ms.group(1)), float(ms.group(2)), float(ms.group(3))))
    tol, nmax = c["tol"], c["iterations"]
    if not trans:
        h = per.get(0) or per.get(1) or []
        hist = [[i, r] for i, _n, r in h]
        nrm = [n for _i, n, _r in h]
        conv = bool(hist) and bool(np.isfinite(hist[-1][1])) and hist[-1][1] < tol
        msg = ""
        if not conv:
            grow = len(nrm) >= 6 and all(b > a for a, b in zip(nrm[-6:], nrm[-5:]))
            if not hist:
                msg = "Elmer printed no coupled iteration"
            elif grow or not np.all(np.isfinite(nrm)):
                msg = ("the iteration diverges - the temperature grows at every iteration: no steady state (thermal "
                       "runaway: the Joule heat rises with the temperature faster than the heat can leave)")
            else:
                msg = f"not converged after {len(hist)} iterations (relative change {hist[-1][1]:.3g}, tolerance {tol:g})"
        return hist, conv, msg, len(hist)
    hist, conv, msg, its = [], True, "", 0
    for s in sorted(k for k in per if k > 0):
        h = per[s]
        its += len(h)
        hist.append([s * dt, h[-1][2], len(h)])
        if not (h[-1][2] < tol) and conv:
            conv = False
            msg = (f"the coupling did not converge within step {s} (t = {s * dt:.4g} s) after {len(h)} iterations "
                   f"(relative change {h[-1][2]:.3g}) - use more iterations or smaller time steps")
    if not hist:
        conv, msg = False, "Elmer printed no coupled iteration"
    return hist, conv, msg, its


def integrate_tet(mesh, f, nodes=None):
    """Volume integral of a nodal field with the element's own shape functions (10-node: corners -1/20, mid-edge
    nodes 1/5 of the volume each - exact for quadratic fields; 4-node: a quarter each)."""
    X = (mesh.nodes if nodes is None else nodes)[mesh.tets[:, :4]]
    vol = np.abs(np.einsum("ij,ij->i", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6.0
    if mesh.quadratic:
        w = -f[mesh.tets[:, :4]].sum(1) / 20.0 + f[mesh.tets[:, 4:]].sum(1) / 5.0
    else:
        w = f[mesh.tets].sum(1) / 4.0
    return float((vol * w).sum())


def main(job_path):
    st, mesh, out = load_job(job_path)
    c = mp.settings(st)
    exe = find_elmer()
    if not exe:
        raise SystemExit("ElmerSolver.exe not found")
    if mesh.is_hex:
        raise SystemExit("Elmer two-way adapter: tetrahedra only")
    roles, groups = [], []
    for f in st.fixtures:
        roles.append(("fix", f))
        groups.append(list(f.faces))
    for ld in st.loads:
        if ld.kind == "gravity":
            continue
        roles.append(("load", ld))
        groups.append(list(ld.faces))
    n = max(int(st.n_steps), 1)
    every = mp.frame_every(n)
    write_mesh(st, mesh, groups, "mesh", single=True)
    with open("case.sif", "w") as fh:
        fh.write(sif(st, mesh, c, roles, every))
    with open("ELMERSOLVER_STARTINFO", "w") as fh:
        fh.write("case.sif\n1\n")
    for f in glob.glob(os.path.join("out", "*.vtu")):
        os.remove(f)
    env = dict(os.environ, ELMER_HOME=os.path.dirname(os.path.dirname(exe)), OMP_NUM_THREADS=str(elmer_threads()))
    env["PATH"] = os.path.dirname(exe) + os.pathsep + env.get("PATH", "")
    from ...core import runctl                # Stop and the hang watchdog reach ElmerSolver
    p = runctl.run([exe, "case.sif"], capture_output=True, text=True, creationflags=runctl.NOWIN, env=env,
                   errors="replace")
    log = (p.stdout or "") + "\n" + (p.stderr or "")
    with open("elmer.log", "w", encoding="utf-8") as fh:
        fh.write(log)
    print(log[-2500:])
    trans = bool(st.transient)
    dt = float(st.t_end) / n
    hist, conv, msg, its = history(log, c, trans, dt)
    if not trans and not any(l.kind in ("temperature", "heat_flux", "convection") for l in st.loads):
        # no thermal loads: the part is at the uniform temperature - nothing to iterate (as scikit-fem)
        hist, conv, msg, its = [[1, 0.0]], True, "", 1
    vtus = sorted(glob.glob(os.path.join("out", "case*.vtu")))
    if p.returncode != 0 or "ERROR" in log.upper().replace("ERROR CODE: 0", ""):
        bad = [l for l in log.splitlines() if "ERROR" in l.upper()][-5:]
        if conv or not vtus:
            raise SystemExit("ElmerSolver failed: " + " | ".join(bad or log.splitlines()[-5:]))
        msg = msg + " (ElmerSolver stopped: " + " | ".join(bad)[:300] + ")"
    if not vtus:
        raise SystemExit("ElmerSolver wrote no results")
    res = {"solver": "Elmer " + ("10-node tetra" if mesh.quadratic else "4-node tetra") + " (two-way)",
           "nodes": mesh.nodes}
    pts, arrs = read_vtu(vtus[-1])
    if c["deform"] and not trans:
        # Displace Mesh: Elmer writes the moved points - the nodes are found from where they started
        dk = {k.lower(): k for k in arrs}.get("displacement")
        if dk is not None:
            pts = pts - np.asarray(arrs[dk], float).reshape(len(pts), 3)
    idx = _order(mesh, pts, arrs)
    low = {k.lower(): k for k in arrs}

    def field(a, name):
        k = {kk.lower(): kk for kk in a}.get(name.lower())
        return None if k is None else np.asarray(a[k], float)[idx]
    T = field(arrs, "temperature").ravel()
    res["temp"] = T
    if trans:
        frames, times = [np.full(len(mesh.nodes), float(st.t_init))], [0.0]
        for i, v in enumerate(vtus):
            _p, a = read_vtu(v)
            frames.append(field(a, "temperature").ravel())
            times.append(min((i + 1) * every, n) * dt)
        res.update(frames=np.array(frames), times=np.array(times))
    u = field(arrs, "displacement")
    if u is not None:
        res["disp"] = u
    vm = field(arrs, "vonmises")
    if vm is not None:
        res["vm"] = vm.ravel()
    ld_ = field(arrs, "displacement loads")
    if ld_ is not None and st.fixtures:
        held = np.zeros((len(mesh.nodes), 3), bool)
        for f in st.fixtures:
            ids = face_node_ids(mesh, f.faces)
            if f.kind == "fixed":
                held[ids] = True
            elif f.kind in ("fix_x", "fix_y", "fix_z"):
                held[ids, "xyz".index(f.kind[-1])] = True
            else:
                ax = _roller_axis(mesh, f)
                if ax is not None:
                    held[ids, ax] = True
        from .run_calculix import _load_on_held
        nf = np.zeros((len(mesh.nodes), 3))
        for l_ in st.loads:
            if l_.kind == "force":
                d = np.asarray(l_.direction, float)
                nf += _face_nodal(mesh, l_.faces, d / np.linalg.norm(d) * l_.value /
                                  mesh.face_area_curved(l_.faces))              # (the traction of the sif)
        import copy
        bnd = copy.copy(st)
        bnd.type = "static"
        bnd.loads = [l_ for l_ in st.loads if l_.kind in ("force", "pressure")]
        res["reaction"] = np.where(held, ld_, 0.0).sum(0) - _load_on_held(bnd, mesh, held, nf)
    V = field(arrs, "potential")
    if V is not None and any(l.kind in ("voltage", "current") for l in st.loads):
        V = V.ravel()
        res["volt"] = V
        pl = field(arrs, "potential loads")
        vfaces = [l.faces for l in st.loads if l.kind == "voltage"]
        if pl is not None:
            # Elmer's nodal "Potential Loads" (K phi) summed over each held face = the current through it; the
            # current through the part is half of everything passing the terminals (as scikit-fem)
            pl = pl.ravel()
            res["current_a"] = 0.5 * (sum(abs(float(pl[face_node_ids(mesh, f)].sum())) for f in vfaces)
                                      + sum(abs(l.value) for l in st.loads if l.kind == "current"))
        jh = field(arrs, "joule heating")
        if jh is not None:
            # (on the deformed shape when it is fed back: the heat density is per deformed volume)
            moved = mesh.nodes + u if (c["deform"] and not trans and u is not None) else None
            res["joule_w"] = integrate_tet(mesh, jh.ravel(), moved)
    res["coupling"] = json.dumps({"converged": bool(conv), "iterations": int(its), "history": hist,
                                  "transient": trans, "message": msg,
                                  "measure": "Elmer's steady-state relative change of the temperature"})
    np.savez_compressed(out, **res)


if __name__ == "__main__":
    main(sys.argv[1])
