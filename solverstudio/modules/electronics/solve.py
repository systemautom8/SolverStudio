"""One electronics-cooling problem on one solver: the outer loop over the temperature-dependent film coefficients
(natural convection, radiation) and the compact-model network (junction and case nodes), around a linear
steady-conduction solve with several load cases done by scikit-fem, CalculiX or Elmer.

The problem (model.build) is a dict:
  grid      grid.Grid                       kdiag (E, 3) W/(mm K)            q (E,) W/mm^3
  air       [{cells, sides, role, facing, L_mm, Lflow_mm, eps}]  faces cooled by the air (film coefficient computed;
            what else a face may say about itself - still, short_mm, wide, fins - is described at convection)
  links     [{cells, sides, h, unknown}]    faces tied to a network node (amb = the node's temperature), h W/(mm^2 K)
  held      [{cells, sides, T}]             faces held at a temperature
  unknowns  [{name, P, G: {j: W/K}, air: None | {A_mm2, facing, L_mm, Lflow_mm, eps} | a list of them}]   network nodes
  rad       None (every face sees only the room) | {G (n, n), room (n,)} mm^2   exchange areas of the n surfaces - the
            air groups, then the nodes' own faces in their order (radiate.exchange)
  gaps      [{a, b, A_mm2, d_mm, name}]      still air between two surfaces (numbered as in rad): conduction k_air / d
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


# The matrix is symmetric and positive definite, so SuperLU may number it as such and keep its pivots on the diagonal.
# Against SuperLU's default, which is made for any matrix, the temperatures are the same (8e-11 apart) for half the
# memory and a third of the time: 27 against 56 MB and 0.4 against 1.2 s with 4968 nodes (2026-12-25). The grids beside
# small packages have five to ten times as many nodes, and there the default took 2 GB.
SYMMETRIC = {"permc_spec": "MMD_AT_PLUS_A", "diag_pivot_thresh": 0.0, "options": {"SymmetricMode": True}}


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
        lu = spla.splu(K[free][:, free].tocsc(), **SYMMETRIC)
        Kfd = K[free][:, D_]
        for c in range(nC):
            T[c, D_] = Dval[c]
            T[c, free] = lu.solve(F[c, free] - Kfd @ Dval[c])
    else:
        lu = spla.splu(K.tocsc(), **SYMMETRIC)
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


def lin_elmer(grid, kdiag, q, robin, held, qscale, workdir, flux=(), direct=None):
    """direct: the exact linear solver (None: up to 60,000 nodes; above, the iterative one first, which needs less memory)."""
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
    big = len(P) > 60000 if direct is None else not direct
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
        if big and "Too many iterations" in log:
            # 1e-12 of the sources is below the round-off of some models (copper layers of 0.035 mm under large bricks,
            # 115,785 nodes in tests/bench_electronics_ref.py R1): solved exactly instead of with a coarser tolerance
            return lin_elmer(grid, kdiag, q, robin, held, qscale, workdir, flux, direct=True)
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
def convection(cool, Ts, g):
    """Convection film coefficient W/(m^2 K) of a cooled face at mean temperature Ts over the air at Ta. g: the face's
    facing, L_mm, Lflow_mm, and what the model knows besides:
      still     no air moves past it (0; its heat goes to the face across the gap)
      short_mm  the shorter side of a face that looks up or down
      wide      facing, L_mm, short_mm of the large face of the same part: a narrow side or a fin's tip lies in that
                face's air layer and is cooled no better
      fins      kind (flat: standing on a horizontal base; rise: upright channels; shelf: fins lying across the rising
                air), between (the face looks into the gap between two fins), n, t, S (gap), H, L (along), W (across)
                in mm. Until 2026-12-25 every fin was cooled like a plate alone in the room: up to 278 % above the film
                measured on six sinks (tests/bench_electronics_ref.py R7). The lowest of the formulas that apply counts:
                the mean over a whole sink (h_fins_up), what the gap can carry (Elenbaas), the plate alone."""
    Ta = float(cool["Ta"])
    if g.get("still"):
        return 0.0
    if cool["mode"] == "fixed":
        return float(cool.get("h_fixed", 10.0))
    f = g.get("fins")
    if cool["mode"] == "forced":
        U = float(cool["U"])
        h = closed.h_forced(U, Ts, Ta, g["Lflow_mm"])
        if f and f["between"]:
            h = min(h, closed.h_fins_forced(U, Ts, Ta, f["L"], f["W"], f["n"], f["t"], f["S"], f["H"]))
        return h
    h = closed.h_natural(Ts, Ta, g["L_mm"], g["facing"], g.get("short_mm"))
    if g.get("wide"):
        w = g["wide"]
        h = min(h, closed.h_natural(Ts, Ta, w["L_mm"], w["facing"], w.get("short_mm")))
    if f and f["kind"] == "flat":
        h = min(h, closed.h_fins_up(Ts, Ta, f["L"], f["W"], f["n"], f["S"], f["H"]))
        if f["between"]:
            h = min(h, closed.h_channel(Ts, Ta, f["S"], f["H"]))
    elif f and f["between"]:
        h = min(h, closed.h_channel(Ts, Ta, f["S"], f["L"])) if f["kind"] == "rise" else 0.0
    return h


def film(cool, Ts, facing, L_mm, Lflow_mm, eps):
    """Film coefficient W/(m^2 K) of a face that stands alone, at mean temperature Ts: convection (natural or forced) and
    radiation to the room."""
    h = convection(cool, Ts, {"facing": facing, "L_mm": L_mm, "Lflow_mm": Lflow_mm})
    if cool.get("radiation") and eps > 0:
        h += closed.h_radiation(eps, Ts, float(cool["Ta"]))
    return h


def exchange(prob, surf, area, Ts):
    """What the surfaces (area m^2) at their mean temperatures Ts give off, as W/K: (to the room (n,), between them
    (n, n)): heat i -> room = R_i (T_i - Ta), i -> j = C_ij (T_i - T_j), C symmetric - convection, radiation, still-air
    gaps."""
    cool, n = prob["cooling"], len(surf)
    Ta = float(cool["Ta"])
    R = np.array([convection(cool, Ts[i], g) for i, g in enumerate(surf)]) * area if n else np.zeros(0)
    C = np.zeros((n, n))
    rad = prob.get("rad")
    if cool.get("radiation") and n:
        if rad is None:
            R = R + np.array([closed.h_radiation(g["eps"], Ts[i], Ta) for i, g in enumerate(surf)]) * area
        else:
            K, a = np.asarray(Ts, float) + closed.T0K, Ta + closed.T0K
            R = R + closed.SIGMA * 1e-6 * rad["room"] * (K * K + a * a) * (K + a)
            C += closed.SIGMA * 1e-6 * rad["G"] * (K[:, None] ** 2 + K[None, :] ** 2) * (K[:, None] + K[None, :])
    for g in prob.get("gaps") or []:
        i, j = g["a"], g["b"]
        c = closed.air(0.5 * (Ts[i] + Ts[j]) + closed.T0K)["k"] * g["A_mm2"] * 1e-3 / g["d_mm"]
        C[i, j] += c
        C[j, i] += c
    return R, C


# ============================================================================== the heat balance of a solved field
_OFF = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]])
_FACE = np.array([[4, 2, 1, 2], [2, 4, 2, 1], [1, 2, 4, 2], [2, 1, 2, 4]]) / 36.0


def nodal_heat(grid, kdiag, q, T, robin, flux=()):
    """Net heat (W) that leaves the solid at every node of the solved field T - conduction towards it minus its sources
    minus what the cooled faces take there: 0 at a free node, and at a held node the heat that goes into its support.
    Computed here from the field alone (the brick's exact matrix), whichever solver made it."""
    same = _OFF[:, None, :] == _OFF[None, :, :]                              # (8, 8, 3)
    f = np.zeros((len(grid.hexes), 8))
    Te = T[grid.hexes]
    for ax in range(3):
        o = [a for a in range(3) if a != ax]
        m = np.where(same[..., o[0]], 1 / 3, 1 / 6) * np.where(same[..., o[1]], 1 / 3, 1 / 6) * \
            np.where(same[..., ax], 1.0, -1.0)
        f += (kdiag[:, ax] * grid.volume / grid.cell_size[:, ax] ** 2)[:, None] * (Te @ m.T)
    out = np.bincount(grid.hexes.ravel(), (-f + (q * grid.volume / 8.0)[:, None]).ravel(), len(grid.nodes))
    for g in robin:                                                          # h W/(mm^2 K), amb: one number here
        if len(g["cells"]):
            Q = grid.quads(g["cells"], g["sides"])
            w = g["h"] * grid.areas(g["cells"], g["sides"])[:, None] * (T[Q] @ _FACE.T - g["amb"] / 4.0)
            out -= np.bincount(Q.ravel(), w.ravel(), len(out))
    for g in flux:
        a = grid.areas(g["cells"], g["sides"])
        out += np.bincount(grid.quads(g["cells"], g["sides"]).ravel(),
                           np.repeat(float(g["W"]) * a / a.sum() / 4.0, 4), len(out))
    return out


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
    # every surface that gives off heat: the groups of cell faces, then the network nodes' own faces (a package's top)
    nA = len(air)
    tops = [(i, a) for i, u in enumerate(unk) if u.get("air")
            for a in (u["air"] if isinstance(u["air"], list) else [u["air"]])]
    surf = air + [a for _, a in tops]
    area = np.array([g["A"] for g in air] + [a["A_mm2"] for _, a in tops], float) * 1e-6

    def cooling(Ts):
        """Film coefficient (W/K) and the temperature it works against, per surface: the room and the surfaces it
        exchanges heat with, these at the temperatures of the last round."""
        R, C = exchange(prob, surf, area, Ts)
        H = R + C.sum(1)
        return H, np.where(H > 0, (R * Ta + C @ Ts) / np.where(H > 0, H, 1.0), Ta)
    # to start with: every face 20 K above the air
    Tm = np.full(nA, Ta + 20.0)
    Tu = np.full(nU, Ta + 20.0)
    H_s, T_s = cooling(np.full(len(surf), Ta + 20.0))
    alone = cool["mode"] == "fixed" and not cool.get("radiation") and not tops and not prob.get("gaps")
    hist = []
    omega = 1.0
    last_change = None
    for it in range(1, max_iter + 1):
        robin = []
        for i, g in enumerate(air):
            robin.append({"cells": g["cells"], "sides": g["sides"], "h": H_s[i] / max(g["A"], 1e-300),
                          "amb": [T_s[i]] + [0.0] * len(drivers)})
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
        for k, (i, _) in enumerate(tops):
            A[i, i] += H_s[nA + k]
            rhs[i] += H_s[nA + k] * T_s[nA + k]
        for gi, g in enumerate(links):
            i = int(g["unknown"])
            A[i, i] += g["h"] * g["A"]
            rhs[i] += g["h"] * I[gi, 0]
            for c, d in enumerate(drivers):
                A[i, d] -= g["h"] * I[gi, c + 1]
        u_new = np.linalg.solve(A, rhs) if nU else np.zeros(0)
        T = Tc[0] + sum(u_new[d] * Tc[c + 1] for c, d in enumerate(drivers)) if drivers else Tc[0]
        Tm_new = np.array([grid.face_integral(T, g["cells"], g["sides"])[0] / max(g["A"], 1e-300) for g in air])
        change = max([0.0] + np.abs(Tm_new - Tm).tolist() + np.abs(u_new - Tu).tolist())
        hist.append(change)
        log(f"{solver}: iteration {it}: largest change of a face / node temperature {change:.3g} K")
        if last_change is not None and change > 0.9 * last_change:
            omega = max(0.3, omega * 0.6)                # an oscillating Picard loop: relax the film update
        last_change = change
        Tm, Tu = Tm_new, u_new
        Ts = np.r_[Tm, Tu[[i for i, _ in tops]]]
        H_new, T_new = cooling(Ts)
        converged = change < tol and np.allclose(H_new, H_s, rtol=1e-6, atol=1e-15) and \
            np.allclose(T_new, T_s, rtol=0, atol=tol)
        H_s, T_s = H_s + omega * (H_new - H_s), T_s + omega * (T_new - T_s)
        if converged or alone:
            break
    else:
        raise RuntimeError(f"{solver}: the film coefficients did not settle in {max_iter} iterations "
                           f"(last change {hist[-1]:.3g} K)")
    # heat flows: what every surface gives to the air and the room (what they give each other stays in the model)
    flows, between = {}, {}
    R, C = exchange(prob, surf, area, Ts)
    for i, g in enumerate(surf):
        role = g.get("role", "components")
        flows[role] = flows.get(role, 0.0) + R[i] * (Ts[i] - Ta)
    for g in prob.get("gaps") or []:
        i, j = g["a"], g["b"]
        between[g["name"]] = between.get(g["name"], 0.0) + \
            closed.air(0.5 * (Ts[i] + Ts[j]) + closed.T0K)["k"] * g["A_mm2"] * 1e-3 / g["d_mm"] * (Ts[i] - Ts[j])
    P_tot = float(np.sum(q * grid.volume)) + sum(float(u["P"]) for u in unk) + \
        sum(float(g["W"]) for g in prob.get("fluxes", []))
    if held:
        # the heat into the held faces, from the field itself (until 2026-12-25 it was the rest of the balance, which
        # then closed whatever the solver had done)
        last = [{"cells": g["cells"], "sides": g["sides"], "h": H_s[i] / max(g["A"], 1e-300), "amb": T_s[i]}
                for i, g in enumerate(air)] + [dict(g, amb=Tu[int(g["unknown"])]) for g in links]
        nodes = np.unique(np.concatenate([grid.quads(g["cells"], g["sides"]).ravel() for g in held]))
        flows["held"] = float(nodal_heat(grid, kdiag, q, T, last, prob.get("fluxes", []))[nodes].sum())
    lost = P_tot - sum(flows.values())
    if abs(lost) > 0.005 * max(abs(P_tot), 0.5 * sum(abs(v) for v in flows.values()), 1e-12):
        raise RuntimeError(f"{solver}: the heat does not balance - {P_tot:.4g} W in, {sum(flows.values()):.4g} W out")
    return {"T": T, "u": Tu, "h_air": R[:nA] / np.maximum(area[:nA], 1e-300), "flows": flows, "gap_flows": between,
            "P_total": P_tot, "iterations": len(hist), "history": hist, "seconds": time.time() - t0,
            "solver": NAMES[solver]}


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
