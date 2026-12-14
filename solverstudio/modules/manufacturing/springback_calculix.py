"""CalculiX solver of the springback process (springback.py): C3D10 elements, *PLASTIC with NLGEOM (CalculiX's own
multiplicative finite-strain J2, Simo 1988 - docs/research_nl_plastic_large.md S1), its own Newton iterations and
equation solver. Independent of the FEniCSx solver (springback_fenicsx.py) except for the shared mesh.

Boundary conditions (springback.py explains the model):
  * the end section: a nonlinear PLANE multiple-point constraint (CalculiX manual, *MPC: "all nodes listed within this
    MPC card should stay in a plane", the first three nodes define the plane, "the plane can move during deformation,
    depending on the motion of the defining nodes") - the three defining nodes are auxiliary nodes without elements:
    A1 on the end's middle line C, A2 = C + l e_y, A3 = C + l e_z; A1 and A2 held, A3 moved along the circle
    C + l (-sin a, 0, cos a) by two *AMPLITUDE tables (one point per increment): the plane through C turns by a about y
    and the end nodes may slide in it;
  * the middle section: *EQUATION u_x(i) - u_x(master) = 0 (one plane, free to move); u_z = 0 on its mid-thickness
    line; u_y = 0 on the two cut faces (plane strain);
  * bending: step 1, at least 400 fixed increments (plasticity with NLGEOM: B4, commit b50a4ad);
  * release: step 2 removes the plane constraint (*EQUATION, REMOVE on the end nodes - "removes all equations whose
    dependent degree of freedom" is in the list, *MPC equations included) and freezes the middle plane where it is
    (*BOUNDARY, FIXED on the master's u_x).
The moment is the reaction of the defining nodes (their *NODE PRINT RF) about y. Outputs only at the end of each step
(FREQUENCY): the .frd stays small (the C: drive).
"""
from __future__ import annotations

import math
import os
import re
import time

import numpy as np

N_AMP = 4          # *AMPLITUDE points per increment of step 1 (the plane's turn is exact at every increment end)


def _set(L, name, ids, one_based=True):
    L.append(f"*NSET, NSET={name}")
    ids = [int(i) + (1 if one_based else 0) for i in ids]
    for k in range(0, len(ids), 12):
        L.append(", ".join(str(i) for i in ids[k:k + 12]))


def deck(md, sets, p, n_inc):
    """The input deck (list of lines) and the auxiliary node numbers (1-based)."""
    X, tets = md["nodes"], md["tets"]
    N = len(X)
    L2, t = md["L2"], md["t"]
    ell = t                                             # arm of the defining nodes
    A1, A2, A3 = N + 1, N + 2, N + 3
    the = p["theta_e"]
    L = ["*HEADING", "SolverStudio manufacturing - sheet-forming springback (pure bending, plane strain)", "*NODE"]
    L += [f"{i + 1}, {x:.12e}, {y:.12e}, {z:.12e}" for i, (x, y, z) in enumerate(X)]
    L += [f"{A1}, {L2:.12e}, 0.0, 0.0", f"{A2}, {L2:.12e}, {ell:.12e}, 0.0", f"{A3}, {L2:.12e}, 0.0, {ell:.12e}"]
    L.append("*ELEMENT, TYPE=C3D10, ELSET=EALL")
    L += [f"{e + 1}, " + ", ".join(str(int(n) + 1) for n in tt) for e, tt in enumerate(tets)]
    _set(L, "SIDE", sets["side"])
    _set(L, "ZSUP", sets["zsup"])
    _set(L, "ENDS", sets["end"])
    _set(L, "MASTER", [sets["master"]])
    L += ["*NSET, NSET=AUX", f"{A1}, {A2}, {A3}"]
    E, nu, sy, H = p["E"], p["nu"], p["sy"], p["H"]
    L += ["*MATERIAL, NAME=M1", "*ELASTIC", f"{E:.9e}, {nu:.9e}", "*PLASTIC", f"{sy:.9e}, 0.0"]
    if H > 0:
        L.append(f"{sy + H:.9e}, 1.0")                # linear: true stress sy + H x plastic log strain
    else:
        L.append(f"{sy:.9e}, 1.0")                    # perfectly plastic
    L += ["*SOLID SECTION, ELSET=EALL, MATERIAL=M1"]
    # the middle section: one plane x = const
    L.append("*EQUATION")
    m = int(sets["master"]) + 1
    for i in sets["mid"]:
        if int(i) + 1 != m:
            L += ["2", f"{int(i) + 1}, 1, 1.0, {m}, 1, -1.0"]
    # the end section: in the plane of A1, A2, A3
    ids = [A1, A2, A3] + [int(i) + 1 for i in sets["end"]]
    L.append("*MPC")
    first = ids[:15]
    L.append("PLANE, " + ", ".join(str(i) for i in first))
    for k in range(15, len(ids), 16):
        L.append(", ".join(str(i) for i in ids[k:k + 16]))
    # A3 on its circle: u = l (-sin a, 0, cos a - 1), a = theta_e * step time
    tt = np.linspace(0.0, 1.0, N_AMP * n_inc + 1)
    ax = np.sin(the * tt) / math.sin(the)
    az = (1.0 - np.cos(the * tt)) / (1.0 - math.cos(the))
    for name, vals in (("AX", ax), ("AZ", az)):
        L.append(f"*AMPLITUDE, NAME={name}")
        pairs = [f"{a:.12e}, {b:.12e}" for a, b in zip(tt, vals)]
        L += [", ".join(pairs[k:k + 4]) for k in range(0, len(pairs), 4)]
    L += ["*BOUNDARY", "SIDE, 2, 2", "ZSUP, 3, 3", f"{A1}, 1, 3", f"{A2}, 1, 3", f"{A3}, 2, 2",
          "*BOUNDARY, AMPLITUDE=AX", f"{A3}, 1, 1, {-ell * math.sin(the):.12e}",
          "*BOUNDARY, AMPLITUDE=AZ", f"{A3}, 3, 3, {ell * (math.cos(the) - 1.0):.12e}"]
    big = 10 ** 7
    dt = 1.0 / n_inc
    # CalculiX's divergence test (residual up twice in a row after I0 = 4 iterations) cut the increment to a quarter
    # in the middle of the bend although the iterations then converged (residuals 0.89, 0.91, 1.38, 0.002 % of the
    # mean force - development run 2026-12-14), and an increment only grows back after two of at most IG = 4
    # iterations (here 5-7 each): the bend took ~4 x the increments. Divergence checked after 12 iterations, at most 30,
    # growth back to the 1 / n_inc maximum after up to 8 (CalculiX manual, *CONTROLS; tolerances unchanged).
    L += ["*STEP, NLGEOM, INC=100000", "*STATIC", f"{dt:.12e}, 1.0, {dt * 1e-3:.6e}, {dt:.12e}",
          "*CONTROLS, PARAMETERS=TIME INCREMENTATION", "12, 14, 15, 30, 20, 8, 0, 5, 0, 0",
          f"*NODE FILE, FREQUENCY={big}", "U", f"*EL FILE, FREQUENCY={big}", "S, PEEQ",
          f"*NODE PRINT, NSET=AUX, FREQUENCY={big}", "U, RF", "*END STEP"]
    n_rel = max(int(p.get("rel", 10)), 1)
    L += ["*STEP, NLGEOM, INC=100000", "*STATIC", f"{1.0 / n_rel:.12e}, 1.0, {1e-4 / n_rel:.6e}, {1.0 / n_rel:.12e}",
          "*EQUATION, REMOVE", "ENDS, 1, 3",
          "*BOUNDARY, FIXED", "MASTER, 1, 1", f"{A3}, 1, 3",
          f"*NODE FILE, FREQUENCY={big}", "U", f"*EL FILE, FREQUENCY={big}", "S, PEEQ", "*END STEP"]
    return L, (A1, A2, A3)


def _blocks(frd, n_nodes, name, ncomp):
    """Every nodal block called `name` of the .frd, in order."""
    out, cur = [], None
    with open(frd, encoding="latin-1") as fh:
        for line in fh:
            if line.startswith(" -4  "):
                cur = np.zeros((n_nodes, ncomp)) if line[5:13].strip() == name else None
            elif cur is not None and line.startswith(" -1"):
                nid = int(line[3:13])
                if nid <= n_nodes:
                    cur[nid - 1] = [float(line[13 + 12 * k: 25 + 12 * k]) for k in range(ncomp)]
            elif cur is not None and line.startswith(" -3"):
                out.append(cur)
                cur = None
    return out


_NUM = r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?"


def _dat_block(dat, what, setname, time_):
    """Rows {node: (3,)} of the .dat block '<what> for set <setname> and time <time_>'."""
    txt = open(dat, encoding="latin-1").read()
    rows = {}
    for mt in re.finditer(what + r" for set " + setname + r" and time\s+(" + _NUM + r")\s*\n\s*\n(.*?)(?:\n\s*\n|\Z)",
                          txt, re.S):
        if abs(float(mt.group(1)) - time_) > 1e-6:
            continue
        rows = {}
        for line in mt.group(2).splitlines():
            v = re.findall(_NUM, line)
            if len(v) >= 4:
                rows[int(v[0])] = np.array([float(x) for x in v[1:4]])
    return rows


def run(md, sets, p, workdir, log=None):
    from ..structural.run_calculix import run_ccx
    from .springback import CCX_MIN_INC
    t0 = time.time()
    workdir = os.path.abspath(workdir)          # no os.chdir: solvers run side by side in threads
    os.makedirs(workdir, exist_ok=True)
    n_inc = max(int(p["inc"]), CCX_MIN_INC)
    L, aux = deck(md, sets, p, n_inc)
    inp = os.path.join(workdir, "springback.inp")
    with open(inp, "w", encoding="latin-1") as fh:
        fh.write("\n".join(L) + "\n")
    if log:
        log(f"CalculiX: {len(md['tets'])} C3D10 elements, {n_inc} bending increments, then the release")
    ok, txt, where = run_ccx("springback", cwd=workdir)
    frd, dat = os.path.join(workdir, "springback.frd"), os.path.join(workdir, "springback.dat")
    if not ok or not os.path.exists(frd):
        tail = "\n".join([ln for ln in txt.splitlines() if "ERROR" in ln][-5:] or txt.splitlines()[-12:])
        raise RuntimeError("CalculiX (springback) failed:\n" + tail)
    N = len(md["nodes"])
    U = _blocks(frd, N + 3, "DISP", 3)
    S = _blocks(frd, N + 3, "STRESS", 6)
    PE = _blocks(frd, N + 3, "PE", 1)
    if len(U) < 2 or len(S) < 2:
        raise RuntimeError(f"CalculiX (springback): expected the results of 2 steps, found {len(U)} displacement and "
                           f"{len(S)} stress blocks")
    rf = _dat_block(dat, r"forces \(fx,fy,fz\)", "AUX", 1.0)
    ua = _dat_block(dat, r"displacements \(vx,vy,vz\)", "AUX", 1.0)
    M = None
    if len(rf) == 3 and len(ua) == 3:
        Xa = {aux[0]: np.array([md["L2"], 0.0, 0.0]), aux[1]: np.array([md["L2"], md["t"], 0.0]),
              aux[2]: np.array([md["L2"], 0.0, md["t"]])}
        F = np.array([rf[a] for a in aux])
        xa = np.array([Xa[a] + ua[a] for a in aux])
        xc = (md["nodes"][sets["end"]] + U[0][sets["end"]]).mean(0)       # about the end section's centre
        M = float(((xa[:, 2] - xc[2]) * F[:, 0] - (xa[:, 0] - xc[0]) * F[:, 2]).sum())
        net = np.abs(F.sum(0)[[0, 2]]).max()
        note_m = f"; moment from the plane's reactions (net force {net:.2e} N)"
    else:
        note_m = "; the plane's reactions were not printed"
    for f in (inp, frd):                        # (the C: drive: nothing large kept)
        try:
            os.remove(f)
        except OSError:
            pass
    sta = _sta(os.path.join(workdir, "springback.sta"))
    inc = "; ".join(f"{nm}: {sta[s][0]} increments, {sta[s][1]} cut back" for s, nm in ((1, "bend"), (2, "release"))
                    if s in sta)
    return dict(solver="CalculiX", u_load=U[0][:N], u_end=U[-1][:N], s_load=S[0][:N], s_end=S[-1][:N],
                peeq=(PE[-1][:N, 0] if PE else np.zeros(N)), M_slice=M,
                notes=f"CalculiX C3D10 *PLASTIC NLGEOM ({where}): bent in at least {n_inc} increments, then released"
                      f"{note_m}" + (f"; {inc}" if inc else ""), seconds=time.time() - t0)


def _sta(path):
    """{step: (converged increments, cut-back attempts)} from CalculiX's .sta file (an attempt marked U did not
    converge and was cut back)."""
    out = {}
    try:
        with open(path, encoding="latin-1") as fh:
            for line in fh:
                v = line.split()
                if len(v) < 7 or not v[0].isdigit() or not v[1].isdigit():
                    continue
                ok, cut = out.get(int(v[0]), (0, 0))
                out[int(v[0])] = (ok, cut + 1) if v[2].endswith("U") else (ok + 1, cut)
    except OSError:
        pass
    return out
