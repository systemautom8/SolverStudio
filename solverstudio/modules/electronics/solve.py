"""One electronics-cooling problem on one solver: the outer loop over the temperature-dependent film coefficients
(natural convection, radiation) and the compact-model network (junction and case nodes), around a linear
steady-conduction solve with several load cases done by scikit-fem, CalculiX or Elmer.

The problem (model.build) is a dict:
  grid      grid.Grid                       kdiag (E, 3) W/(mm K)            q (E,) W/mm^3
  air       [{cells, sides, role, facing, L_mm, Lflow_mm, eps}]  faces cooled by the air (film coefficient computed)
  links     [{cells, sides, h, unknown}]    faces tied to a network node (amb = the node's temperature), h W/(mm^2 K)
  held      [{cells, sides, T}]             faces held at a temperature
  unknowns  [{name, P, G: {j: W/K}, air: None | {A_mm2, facing, L_mm, Lflow_mm, eps}}]   network nodes
  cooling   {mode: natural | forced | fixed, Ta, U, g_axis, g_sign, radiation, h_fixed}

Superposition: the field is linear in the network nodes' temperatures (they enter only as the ambient of the link
faces), so one solve with every node at 0 plus one solve per node at 1 give the field for any node temperatures; the
nodes' own heat balances are then a small linear system - exact for the linearised problem. Around it, the film
coefficients are recomputed from each cooled face's mean temperature until nothing changes (Picard iteration).

    python -m solverstudio.modules.electronics.solve problem.pkl solver out.npz
"""
from __future__ import annotations

import os
import pickle
import sys
import time

import numpy as np

from . import closed
from .grid import SIDE_NODES

SOLVERS = ("skfem", "ccx", "elmer")
CCX_FACE = {0: 6, 1: 4, 2: 3, 3: 5, 4: 1, 5: 2}       # side code -> CalculiX DC3D8 face label F1..F6
SKFEM_ORDER = [0, 3, 1, 4, 2, 7, 5, 6]                  # our (VTK) corner order -> scikit-fem's MeshHex order


# ============================================================================== linear solves (several load cases)
_SK = {}            # scikit-fem's assembled pieces of the last grid (the outer loop changes only h and the loads)


def _sk_setup(grid, kdiag, q):
    import skfem as fe
    key = (id(grid), kdiag.tobytes().__hash__(), q.tobytes().__hash__())
    if _SK.get("key") == key:
        return _SK
    P = grid.nodes
    m = fe.MeshHex(P.T.copy(), grid.hexes[:, SKFEM_ORDER].T.copy())
    el = fe.ElementHex1()
    b = fe.Basis(m, el)
    b0 = b.with_element(fe.ElementHex0())

    @fe.BilinearForm
    def cond(u, v, w):
        return w["kx"] * u.grad[0] * v.grad[0] + w["ky"] * u.grad[1] * v.grad[1] + w["kz"] * u.grad[2] * v.grad[2]

    @fe.LinearForm
    def src(v, w):
        return w["q"] * v
    K = cond.assemble(b, kx=b0.interpolate(kdiag[:, 0]), ky=b0.interpolate(kdiag[:, 1]),
                      kz=b0.interpolate(kdiag[:, 2]))
    Fq = src.assemble(b, q=b0.interpolate(q))
    fkey = {tuple(sorted(f)): i for i, f in enumerate(m.facets.T)}
    _SK.clear()
    _SK.update(key=key, m=m, el=el, K=K.tocsr(), Fq=Fq, fkey=fkey, faces={})
    return _SK


def _sk_face(sk, grid, cells, sides):
    """(face mass matrix, int v) of a set of faces, assembled once per grid by scikit-fem's facet basis."""
    import skfem as fe
    k = (np.asarray(cells).tobytes(), np.asarray(sides).tobytes())
    if k not in sk["faces"]:
        @fe.BilinearForm
        def mass(u, v, w):
            return u * v

        @fe.LinearForm
        def one(v, w):
            return v
        quads = grid.quads(cells, sides)
        fac = np.array([sk["fkey"][tuple(sorted(t))] for t in quads.tolist()], np.int64)
        fb = fe.FacetBasis(sk["m"], sk["el"], facets=fac)
        sk["faces"][k] = (mass.assemble(fb).tocsr(), one.assemble(fb))
    return sk["faces"][k]


def lin_skfem(grid, kdiag, q, robin, held, qscale, workdir, flux=()):
    import scipy.sparse.linalg as spla
    sk = _sk_setup(grid, kdiag, q)
    P = grid.nodes
    K = sk["K"]
    nC = len(qscale)
    F = np.outer(np.asarray(qscale, float), sk["Fq"])
    for g in robin:
        if not len(g["cells"]):
            continue
        Mg, f1 = _sk_face(sk, grid, g["cells"], g["sides"])
        K = K + g["h"] * Mg
        F += np.outer(g["h"] * np.asarray(g["amb"], float), f1)
    for g in flux:                                    # a uniform heat flux into the faces (W/mm^2, per case)
        _, f1 = _sk_face(sk, grid, g["cells"], g["sides"])
        F += np.outer(np.asarray(g["q"], float), f1)
    D, Dv = [], []
    for g in held:
        nodes = np.unique(grid.quads(g["cells"], g["sides"]).ravel())
        D.append(nodes)
        Dv.append(np.outer(np.asarray(g["T"], float), np.ones(len(nodes))))
    T = np.zeros((nC, len(P)))
    K = K.tocsr()
    if D:
        D_ = np.concatenate(D)
        Dval = np.concatenate(Dv, axis=1)
        D_, first = np.unique(D_, return_index=True)
        Dval = Dval[:, first]
        free = np.setdiff1d(np.arange(len(P)), D_)
        lu = spla.splu(K[free][:, free].tocsc())
        Kfd = K[free][:, D_]
        for c in range(nC):
            T[c, D_] = Dval[c]
            T[c, free] = lu.solve(F[c, free] - Kfd @ Dval[c])
    else:
        lu = spla.splu(K.tocsc())
        for c in range(nC):
            T[c] = lu.solve(F[c])
    return T


def _ccx_deck(grid, kdiag, q, robin, held, qscale, flux=()):
    L = ["*HEADING", "SolverStudio electronics thermal (mm, W)", "*NODE"]
    L += [f"{i + 1},{p[0]:.12g},{p[1]:.12g},{p[2]:.12g}" for i, p in enumerate(grid.nodes)]
    L += ["*NSET,NSET=NALL,GENERATE", f"1,{len(grid.nodes)},1"]
    # one element set per (conductivity, source) pair: its material and its body flux
    key = np.round(np.c_[kdiag, q], 15)
    uniq, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    for s in range(len(uniq)):
        L.append(f"*ELEMENT,TYPE=DC3D8,ELSET=S{s}")
        for e in np.nonzero(inv == s)[0]:
            L.append(f"{e + 1}," + ",".join(str(int(n) + 1) for n in grid.hexes[e]))
    for s, row in enumerate(uniq):
        L += [f"*MATERIAL,NAME=M{s}", "*CONDUCTIVITY,TYPE=ORTHO", f"{row[0]:.12g},{row[1]:.12g},{row[2]:.12g}",
              f"*SOLID SECTION,ELSET=S{s},MATERIAL=M{s}"]
    hn = []
    for g in held:
        hn.append(np.unique(grid.quads(g["cells"], g["sides"]).ravel()))
    for c, sc in enumerate(qscale):
        L += ["*STEP", "*HEAT TRANSFER,STEADY STATE", "1.,1."]
        L.append("*DFLUX,OP=NEW")
        for s, row in enumerate(uniq):
            if row[3] * sc != 0:
                L.append(f"S{s},BF,{row[3] * sc:.12g}")
        for g in flux:                                # surface flux into the element face (W/mm^2)
            for e, sd in zip(g["cells"], g["sides"]):
                if float(g["q"][c]) != 0:
                    L.append(f"{int(e) + 1},S{CCX_FACE[int(sd)]},{float(g['q'][c]):.12g}")
        L.append("*FILM,OP=NEW")
        for g in robin:
            amb = float(g["amb"][c])
            for e, sd in zip(g["cells"], g["sides"]):
                L.append(f"{int(e) + 1},F{CCX_FACE[int(sd)]},{amb:.12g},{g['h']:.12g}")
        if held:
            L.append("*BOUNDARY,OP=NEW")
            done = set()
            for g, nodes in zip(held, hn):
                for n in nodes:
                    if int(n) not in done:
                        done.add(int(n))
                        L.append(f"{int(n) + 1},11,11,{float(g['T'][c]):.12g}")
        # temperatures to the .dat (7 significant digits; the .frd has 6)
        L += ["*NODE PRINT,NSET=NALL", "NT", "*END STEP"]
    return "\n".join(L) + "\n"


def _dat_temps(path, n_nodes):
    """Every 'temperatures (NT)' block of a CalculiX .dat, in step order: (steps, n_nodes)."""
    out, cur = [], None
    with open(path, encoding="latin-1") as fh:
        for line in fh:
            if line.lstrip().startswith("temperatures"):
                if cur is not None:
                    out.append(cur)
                cur = np.full(n_nodes, np.nan)
                continue
            if cur is not None:
                f = line.split()
                if len(f) == 2:
                    try:
                        cur[int(f[0]) - 1] = float(f[1])
                    except ValueError:
                        pass
    if cur is not None:
        out.append(cur)
    return np.array(out)


def lin_ccx(grid, kdiag, q, robin, held, qscale, workdir, flux=()):
    from ..structural.run_calculix import run_ccx
    workdir = os.path.abspath(workdir)          # no os.chdir: the working folder is the whole window's (threads)
    os.makedirs(workdir, exist_ok=True)
    for f in ("elec.frd", "elec.dat"):
        if os.path.exists(os.path.join(workdir, f)):
            os.remove(os.path.join(workdir, f))
    with open(os.path.join(workdir, "elec.inp"), "w") as fh:
        fh.write(_ccx_deck(grid, kdiag, q, robin, held, qscale, flux))
    ok, log, _ = run_ccx("elec", cwd=workdir)
    if not ok or not os.path.exists(os.path.join(workdir, "elec.dat")):
        bad = [l for l in log.splitlines() if "ERROR" in l.upper()][-5:]
        raise RuntimeError("CalculiX failed: " + " | ".join(bad or log.splitlines()[-5:]))
    T = _dat_temps(os.path.join(workdir, "elec.dat"), len(grid.nodes))
    if T.shape[0] != len(qscale) or np.isnan(T).any():
        raise RuntimeError(f"CalculiX returned {T.shape[0]} of {len(qscale)} load cases")
    return T


def _elmer_table(vals):
    v = [float(x) for x in vals]
    if len(v) == 1 or all(x == v[0] for x in v):
        return f"{v[0]:.12e}"
    return "Variable Time\n    Real\n" + "".join(f"      {i + 1} {x:.12e}\n" for i, x in enumerate(v)) + "    End"


def _vtu_point_array(path, name):
    """A point array of an ASCII .vtu (Elmer's ResultOutputSolver) - read as text, no VTK needed."""
    import re
    txt = open(path, encoding="latin-1").read()
    m = re.search(r'<DataArray[^>]*Name="' + re.escape(name) + r'"[^>]*>(.*?)</DataArray>', txt, re.S | re.I)
    if m is None:
        raise RuntimeError(f"Elmer result {os.path.basename(path)} has no '{name}'")
    return np.array(m.group(1).split(), float)


def lin_elmer(grid, kdiag, q, robin, held, qscale, workdir, flux=()):
    import glob
    from ..structural.run_elmer import find_elmer, elmer_threads
    from ...core import runctl
    exe = find_elmer()
    if not exe:
        raise RuntimeError("ElmerSolver.exe not found")
    os.makedirs(os.path.join(workdir, "mesh"), exist_ok=True)
    P, H = grid.nodes, grid.hexes
    key = np.round(np.c_[kdiag, q], 15)
    uniq, inv = np.unique(key, axis=0, return_inverse=True)
    inv = inv.ravel()
    md = os.path.join(workdir, "mesh")
    with open(os.path.join(md, "mesh.nodes"), "w") as fh:
        fh.write("".join(f"{i + 1} -1 {p[0]:.12e} {p[1]:.12e} {p[2]:.12e}\n" for i, p in enumerate(P)))
    with open(os.path.join(md, "mesh.elements"), "w") as fh:
        fh.write("".join(f"{e + 1} {inv[e] + 1} 808 " + " ".join(str(int(n) + 1) for n in H[e]) + "\n"
                         for e in range(len(H))))
    rows, nb = [], 0
    groups = [(g["cells"], g["sides"]) for g in robin] + [(g["cells"], g["sides"]) for g in held] + \
        [(g["cells"], g["sides"]) for g in flux]
    for gi, (cells, sides) in enumerate(groups):
        if not len(cells):
            continue
        quads = grid.quads(cells, sides)
        for e, qd in zip(cells, quads):
            nb += 1
            rows.append(f"{nb} {gi + 1} {int(e) + 1} 0 404 " + " ".join(str(int(n) + 1) for n in qd) + "\n")
    with open(os.path.join(md, "mesh.boundary"), "w") as fh:
        fh.write("".join(rows))
    with open(os.path.join(md, "mesh.header"), "w") as fh:
        fh.write(f"{len(P)} {len(H)} {nb}\n{2 if nb else 1}\n808 {len(H)}\n" + (f"404 {nb}\n" if nb else ""))
    nC = len(qscale)
    S = ['Header', '  Mesh DB "." "mesh"', '  Results Directory "out"', 'End', '',
         'Simulation', '  Max Output Level = 3', '  Coordinate System = Cartesian 3D',
         '  Simulation Type = Scanning', f'  Timestep Intervals = {nC}', '  Timestep Sizes = 1',
         '  Steady State Max Iterations = 1', '  Output Intervals = 1', 'End', '']
    for s, row in enumerate(uniq):
        S += [f'Body {s + 1}', '  Equation = 1', f'  Material = {s + 1}'] + \
             ([f'  Body Force = {s + 1}'] if row[3] != 0 else []) + ['End', '']
        S += [f'Material {s + 1}', '  Density = 1.0',
              f'  Heat Conductivity(3,3) = {row[0]:.12e} 0 0  0 {row[1]:.12e} 0  0 0 {row[2]:.12e}', 'End', '']
        if row[3] != 0:
            # Elmer's heat source is per unit mass (density 1 here, so it is the source per unit volume)
            S += [f'Body Force {s + 1}', '  Heat Source = ' + _elmer_table([row[3] * x for x in qscale]), 'End', '']
    big = len(P) > 60000
    S += ['Equation 1', '  Active Solvers(2) = 1 2', 'End', '',
          'Solver 1', '  Equation = Heat Equation', '  Procedure = "HeatSolve" "HeatSolver"',
          '  Variable = Temperature', '  Steady State Convergence Tolerance = 1.0e-10',
          '  Nonlinear System Max Iterations = 1']
    if big:
        S += ['  Linear System Solver = Iterative', '  Linear System Iterative Method = CG',
              '  Linear System Preconditioning = ILU0', '  Linear System Max Iterations = 20000',
              '  Linear System Convergence Tolerance = 1.0e-12', '  Linear System Abort Not Converged = True']
    else:
        S += ['  Linear System Solver = Direct', '  Linear System Direct Method = UMFPack']
        if nC > 1:
            # every load case of this run has the same matrix (conductivities and film coefficients; only the
            # sources, ambient and held temperatures change): UMFPack keeps its first factorisation
            # (DirectSolve.F90 UMFPack_SolveSystem; 2026-12-14: bit-identical temperatures, 32 -> 15 s per run)
            S += ['  Linear System Refactorize = False']
    S += ['End', '', 'Solver 2', '  Exec Solver = After Timestep', '  Equation = "ResultOutput"',
          '  Procedure = "ResultOutputSolve" "ResultOutputSolver"', '  Output File Name = case',
          '  Vtu Format = True', '  Ascii Output = True', 'End', '']
    gi = 0
    for g in robin:
        gi += 1
        if not len(g["cells"]):
            continue
        S += [f'Boundary Condition {gi}', f'  Target Boundaries(1) = {gi}',
              f'  Heat Transfer Coefficient = {g["h"]:.12e}',
              '  External Temperature = ' + _elmer_table(g["amb"]), 'End', '']
    for g in held:
        gi += 1
        S += [f'Boundary Condition {gi}', f'  Target Boundaries(1) = {gi}',
              '  Temperature = ' + _elmer_table(g["T"]), 'End', '']
    for g in flux:
        gi += 1
        S += [f'Boundary Condition {gi}', f'  Target Boundaries(1) = {gi}',
              '  Heat Flux = ' + _elmer_table(g["q"]), 'End', '']
    with open(os.path.join(workdir, "case.sif"), "w") as fh:
        fh.write("\n".join(S) + "\n")
    with open(os.path.join(workdir, "ELMERSOLVER_STARTINFO"), "w") as fh:
        fh.write("case.sif\n1\n")
    for f in glob.glob(os.path.join(workdir, "out", "*.vtu")):
        os.remove(f)
    env = dict(os.environ, ELMER_HOME=os.path.dirname(os.path.dirname(exe)), OMP_NUM_THREADS=str(elmer_threads()))
    env["PATH"] = os.path.dirname(exe) + os.pathsep + env.get("PATH", "")
    r = runctl.run([exe, "case.sif"], capture_output=True, text=True, cwd=workdir, env=env, errors="replace",
                   creationflags=runctl.NOWIN)
    log = (r.stdout or "") + "\n" + (r.stderr or "")
    with open(os.path.join(workdir, "elmer.log"), "w", encoding="utf-8") as fh:
        fh.write(log)
    if r.returncode != 0 or "ERROR" in log.upper().replace("ERROR CODE: 0", ""):
        bad = [l for l in log.splitlines() if "ERROR" in l.upper()][-5:]
        raise RuntimeError("ElmerSolver failed: " + " | ".join(bad or log.splitlines()[-5:]))
    vtus = sorted(glob.glob(os.path.join(workdir, "out", "case_t*.vtu")))
    if len(vtus) < nC:
        vtus = sorted(glob.glob(os.path.join(workdir, "out", "case*.vtu")))
    if len(vtus) < nC:
        raise RuntimeError(f"Elmer wrote {len(vtus)} of {nC} load cases")
    T = np.array([_vtu_point_array(v, "temperature") for v in vtus[-nC:]])
    if T.shape[1] != len(P):
        raise RuntimeError("Elmer's result points do not match the grid")
    return T


LIN = {"skfem": lin_skfem, "ccx": lin_ccx, "elmer": lin_elmer}
NAMES = {"skfem": "scikit-fem (trilinear hexahedra)", "ccx": "CalculiX (DC3D8 heat-transfer bricks)",
         "elmer": "Elmer (808 bricks, HeatSolver)"}


# ============================================================================== film coefficients
def film(cool, Ts, facing, L_mm, Lflow_mm, eps):
    """Film coefficient W/(m^2 K) of a face at mean temperature Ts: convection (natural or forced) + radiation."""
    Ta = float(cool["Ta"])
    if cool["mode"] == "fixed":
        h = float(cool.get("h_fixed", 10.0))
    elif cool["mode"] == "forced":
        h = closed.h_forced(float(cool["U"]), Ts, Ta, Lflow_mm)
    else:
        h = closed.h_natural(Ts, Ta, L_mm, facing)
    if cool.get("radiation") and eps > 0:
        h += closed.h_radiation(eps, Ts, Ta)
    return h


# ============================================================================== the outer loop
def run(prob, solver, workdir, log=print, tol=1e-4, max_iter=60):
    """Solve the problem on one solver. Returns the per-solver result: the field T (N,), the network node
    temperatures, film coefficients, heat flows by role, iterations, seconds."""
    t0 = time.time()
    grid, kdiag, q = prob["grid"], prob["kdiag"], prob["q"]
    cool = prob["cooling"]
    Ta = float(cool["Ta"])
    air, links, held, unk = prob["air"], prob["links"], prob["held"], prob["unknowns"]
    nU = len(unk)
    drivers = sorted({g["unknown"] for g in links})          # nodes that are the ambient of some faces
    nC = 1 + len(drivers)
    qscale = [1.0] + [0.0] * len(drivers)
    # face integrals need the face areas once
    for g in air + links:
        g["A"] = float(grid.areas(g["cells"], g["sides"]).sum()) if len(g["cells"]) else 0.0
    # starting film coefficients: every face 20 K above the air
    Tm = {i: Ta + 20.0 for i in range(len(air))}
    Tu = np.full(nU, Ta + 20.0)
    h_air = np.array([film(cool, Tm[i], g["facing"], g["L_mm"], g["Lflow_mm"], g["eps"]) for i, g in enumerate(air)])
    hist = []
    omega = 1.0
    last_change = None
    for it in range(1, max_iter + 1):
        robin = []
        for i, g in enumerate(air):
            robin.append({"cells": g["cells"], "sides": g["sides"], "h": h_air[i] * 1e-6,
                          "amb": [Ta] + [0.0] * len(drivers)})
        for g in links:
            amb = [0.0] + [1.0 if g["unknown"] == d else 0.0 for d in drivers]
            robin.append({"cells": g["cells"], "sides": g["sides"], "h": float(g["h"]), "amb": amb})
        hld = [{"cells": g["cells"], "sides": g["sides"], "T": [float(g["T"])] + [0.0] * len(drivers)} for g in held]
        flx = [{"cells": g["cells"], "sides": g["sides"],
                "q": [float(g["W"]) / float(grid.areas(g["cells"], g["sides"]).sum())] + [0.0] * len(drivers)}
               for g in prob.get("fluxes", [])]
        Tc = LIN[solver](grid, kdiag, q, robin, hld, qscale, os.path.join(workdir, solver), flux=flx)
        # integrals of every link group's T in every case
        I = np.array([[grid.face_integral(Tc[c], g["cells"], g["sides"])[0] for c in range(nC)] for g in links]) \
            if links else np.zeros((0, nC))
        # network: for node i, sum_g in links(i) h (A u_i - I_g) + sum_j G_ij (u_i - u_j) + G_air,i (u_i - Ta) = P_i
        A = np.zeros((nU, nU))
        rhs = np.array([float(u["P"]) for u in unk])
        for i, u in enumerate(unk):
            for j, G in u.get("G", {}).items():
                A[i, i] += G
                A[i, int(j)] -= G
            if u.get("air"):
                a = u["air"]
                G = film(cool, Tu[i], a["facing"], a["L_mm"], a["Lflow_mm"], a["eps"]) * 1e-6 * a["A_mm2"]
                A[i, i] += G
                rhs[i] += G * Ta
        for gi, g in enumerate(links):
            i = int(g["unknown"])
            A[i, i] += g["h"] * g["A"]
            rhs[i] += g["h"] * I[gi, 0]
            for c, d in enumerate(drivers):
                A[i, d] -= g["h"] * I[gi, c + 1]
        u_new = np.linalg.solve(A, rhs) if nU else np.zeros(0)
        T = Tc[0] + sum(u_new[d] * Tc[c + 1] for c, d in enumerate(drivers)) if drivers else Tc[0]
        Tm_new = {i: grid.face_integral(T, g["cells"], g["sides"])[0] / max(g["A"], 1e-300) for i, g in enumerate(air)}
        change = max([abs(Tm_new[i] - Tm[i]) for i in Tm] + list(np.abs(u_new - Tu)) + [0.0])
        hist.append(change)
        log(f"{solver}: iteration {it}: largest change of a face / node temperature {change:.3g} K")
        if last_change is not None and change > 0.9 * last_change:
            omega = max(0.3, omega * 0.6)                # an oscillating Picard loop: relax the film update
        last_change = change
        Tm, Tu = Tm_new, u_new
        h_calc = np.array([film(cool, Tm[i], g["facing"], g["L_mm"], g["Lflow_mm"], g["eps"]) for i, g in enumerate(air)])
        converged = change < tol and np.allclose(h_calc, h_air, rtol=1e-6, atol=1e-9)
        h_air = h_air + omega * (h_calc - h_air)
        if converged or (cool["mode"] == "fixed" and not cool.get("radiation") and not any(u.get("air") for u in unk)):
            break
    else:
        raise RuntimeError(f"{solver}: the film coefficients did not settle in {max_iter} iterations "
                           f"(last change {hist[-1]:.3g} K)")
    # heat flows: out of every cooled face (to the air), out of every network node's own air path
    flows = {}
    h_used = []
    for i, g in enumerate(air):
        It, Ag = grid.face_integral(T, g["cells"], g["sides"])
        hh = film(cool, Tm[i], g["facing"], g["L_mm"], g["Lflow_mm"], g["eps"])   # = h_air at convergence
        h_used.append(hh)
        flows[g["role"]] = flows.get(g["role"], 0.0) + hh * 1e-6 * (It - Ta * Ag)
    for i, u in enumerate(unk):
        if u.get("air"):
            a = u["air"]
            G = film(cool, Tu[i], a["facing"], a["L_mm"], a["Lflow_mm"], a["eps"]) * 1e-6 * a["A_mm2"]
            role = a.get("role", "components")
            flows[role] = flows.get(role, 0.0) + G * (Tu[i] - Ta)
    P_tot = float(np.sum(q * grid.volume)) + sum(float(u["P"]) for u in unk) + \
        sum(float(g["W"]) for g in prob.get("fluxes", []))
    if held:
        flows["held"] = P_tot - sum(flows.values())
    return {"T": T, "u": Tu, "h_air": np.array(h_used), "flows": flows, "P_total": P_tot, "iterations": len(hist),
            "history": hist, "seconds": time.time() - t0, "solver": NAMES[solver]}


def run_child(prob, solver, workdir, log=None, timeout=None):
    """Run `run` in a child process (Stop reaches it and the solvers it starts; the window's thread is never busy
    with the solve). Returns its result dict."""
    import subprocess
    from ...core import runctl
    os.makedirs(workdir, exist_ok=True)
    pk = os.path.join(workdir, f"problem_{solver}.pkl")
    out = os.path.join(workdir, f"result_{solver}.pkl")
    with open(pk, "wb") as fh:
        pickle.dump(prob, fh, protocol=4)
    if os.path.exists(out):
        os.remove(out)
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    p = runctl.run([sys.executable, "-u", "-m", "solverstudio.modules.electronics.solve", pk, solver, out],
                   capture_output=True, text=True, cwd=workdir, timeout=timeout, errors="replace",
                   creationflags=subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0,
                   env={**os.environ, "PYTHONPATH": root})
    with open(os.path.join(workdir, f"{solver}.log"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write((p.stdout or "") + "\n" + (p.stderr or ""))
    if log and p.stdout:
        log(p.stdout.strip().splitlines()[-1])
    if p.returncode != 0 or not os.path.exists(out):
        tail = ((p.stderr or "") + (p.stdout or "")).strip().splitlines()[-6:]
        raise RuntimeError(f"{NAMES.get(solver, solver)} failed: " + " | ".join(tail))
    with open(out, "rb") as fh:
        return pickle.load(fh)


def _main(pk, solver, out):
    with open(pk, "rb") as fh:
        prob = pickle.load(fh)
    r = run(prob, solver, os.path.dirname(os.path.abspath(pk)))
    with open(out, "wb") as fh:
        pickle.dump(r, fh, protocol=4)


if __name__ == "__main__":
    _main(*sys.argv[1:4])
