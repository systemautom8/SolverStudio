"""CalculiX thermo-elastic-plastic stage of the Manufacturing study (independent of mech_skfem.py: CalculiX's own C3D10
elements, its own *PLASTIC return mapping and Newton iterations).

The temperature history is handed over as one *STEP per saved temperature frame with every node's temperature
(*TEMPERATURE); *INITIAL CONDITIONS TYPE=TEMPERATURE at T_ref; *EXPANSION ZERO = T_ref; *PLASTIC with linear isotropic
hardening (sy at 0, sy + H at a plastic strain of 1). Element birth (additive manufacturing): *MODEL CHANGE, TYPE=ELEMENT,
REMOVE in the first step for every element not yet built, ADD in the step it is built; CalculiX measures thermal strain
from each node's initial temperature, so a node that appears with a new element gets its birth temperature as its
initial one (a node shared with older material keeps the older reference - the one place the two solvers differ).
Results: U, S (von Mises from the six components) and PEEQ of the last step, U of every step.
"""
from __future__ import annotations

import os
import time

import numpy as np

N_SUB = 4          # increments per load step at most 1/4 (the temperature ramps linearly within a step)


def _set(L, kind, name, ids):
    L.append(f"*{kind}, {kind}={name}")
    ids = [int(i) + 1 for i in ids]
    for k in range(0, len(ids), 12):
        L.append(", ".join(str(i) for i in ids[k:k + 12]))


def solve(job, workdir):
    from ..structural.run_calculix import run_ccx, parse_frd_last, parse_frd_history
    t0 = time.time()
    z = np.load(job["npz"])
    P = np.asarray(z["X"], float)
    tets = np.asarray(z["tets"], np.int64)
    frames = np.asarray(z["frames"], float)
    times = np.asarray(z["times"], float)
    E, nu, al, sy, H = (np.asarray(z[k], float) for k in ("E", "nu", "alpha", "sy", "H"))
    t_on = np.asarray(z["t_on"], float)
    T_ref = float(job["T_ref"])
    N = len(P)
    quad = tets.shape[1] == 10
    L = ["*HEADING", "SolverStudio manufacturing - thermo-elastic-plastic stage", "*NODE"]
    L += [f"{i + 1}, {x:.12e}, {y:.12e}, {zz:.12e}" for i, (x, y, zz) in enumerate(P)]
    L.append(f"*ELEMENT, TYPE={'C3D10' if quad else 'C3D4'}, ELSET=EALL")
    L += [f"{e + 1}, " + ", ".join(str(int(n) + 1) for n in t) for e, t in enumerate(tets)]
    _set(L, "NSET", "NALL", range(N))
    keyv = np.stack([E, nu, al, sy, H], axis=1)
    uniq, inv = np.unique(np.round(keyv, 12), axis=0, return_inverse=True)
    for j, (e_, n_, a_, s_, h_) in enumerate(uniq):
        _set(L, "ELSET", f"EM{j}", np.nonzero(inv.ravel() == j)[0])
        L += [f"*MATERIAL, NAME=M{j}", "*ELASTIC", f"{e_:.9e}, {n_:.9e}", f"*EXPANSION, ZERO={T_ref:.9e}", f"{a_:.9e}"]
        if 0 < s_ < 1e29:                      # (no yield strength: elastic)
            L += ["*PLASTIC", f"{s_:.9e}, 0.0", f"{s_ + h_:.9e}, 1.0"]
        L += [f"*SOLID SECTION, ELSET=EM{j}, MATERIAL=M{j}"]
    bc = []
    for i, fx in enumerate(job.get("fixtures", [])):
        comps = {"fixed": (1, 2, 3), "fix_x": (1,), "fix_y": (2,), "fix_z": (3,)}.get(fx["kind"], ())
        _set(L, "NSET", f"FX{i}", fx["nodes"])
        bc += [f"FX{i}, {c}, {c}, 0.0" for c in comps]
    # CalculiX measures the thermal strain from each node's INITIAL temperature (and an element it adds keeps that
    # reference): a node that only exists from its element's birth starts at the temperature it is born with
    T_init = np.full(N, T_ref)
    nmin = np.full(N, np.inf)
    np.minimum.at(nmin, tets.ravel(), np.repeat(np.where(np.isfinite(t_on), t_on, -np.inf), tets.shape[1]))
    late_n = np.isfinite(nmin) & (nmin >= 0.0)
    for i in np.nonzero(late_n)[0]:
        kb = int(np.searchsorted(times, nmin[i], side="right"))
        T_init[i] = frames[min(kb, len(times) - 1)][i]
    L += ["*INITIAL CONDITIONS, TYPE=TEMPERATURE"] + [f"{i + 1}, {T:.9e}" for i, T in enumerate(T_init)]
    if bc:
        L += ["*BOUNDARY"] + bc
    late = np.isfinite(t_on) & (t_on >= 0.0)
    added = np.zeros(len(tets), bool)
    for k in range(1, len(times)):
        L += ["*STEP, INC=1000", "*STATIC", f"{1.0 / N_SUB}, 1.0, 1e-8, {1.0 / N_SUB}"]
        if k == 1 and late.any():
            _set(L, "ELSET", "ELATE", np.nonzero(late)[0])
            L += ["*MODEL CHANGE, TYPE=ELEMENT, REMOVE", "ELATE"]
        born = late & (~added) & (t_on < times[k] - 1e-12)
        if born.any():
            _set(L, "ELSET", f"EB{k}", np.nonzero(born)[0])
            L += ["*MODEL CHANGE, TYPE=ELEMENT, ADD", f"EB{k}"]
            added |= born
        L.append("*TEMPERATURE")
        L += [f"{i + 1}, {T:.9e}" for i, T in enumerate(frames[k])]
        L += ["*NODE FILE", "U"]
        if k == len(times) - 1:
            L += ["*EL FILE", "S, PEEQ"]
        L.append("*END STEP")
    cwd = os.getcwd()
    os.makedirs(workdir, exist_ok=True)
    os.chdir(workdir)
    try:
        with open("mfg.inp", "w", encoding="latin-1") as fh:
            fh.write("\n".join(L) + "\n")
        ok, log, _where = run_ccx("mfg")
        if not ok or not os.path.exists("mfg.frd"):
            tail = "\n".join([l for l in log.splitlines() if "ERROR" in l][-5:] or log.splitlines()[-12:])
            raise RuntimeError("CalculiX (manufacturing, thermo-plastic) failed:\n" + tail)
        fr, _tt = parse_frd_history("mfg.frd", N)
        S = parse_frd_last("mfg.frd", N, "STRESS", 6)
        pe = parse_frd_last("mfg.frd", N, "PE", 1)
        os.remove("mfg.inp")                         # (the C: drive: no large files kept)
    finally:
        os.chdir(cwd)
    s = S
    vm = np.sqrt(0.5 * ((s[:, 0] - s[:, 1]) ** 2 + (s[:, 1] - s[:, 2]) ** 2 + (s[:, 2] - s[:, 0]) ** 2)
                 + 3 * (s[:, 3] ** 2 + s[:, 4] ** 2 + s[:, 5] ** 2))
    note = f"CalculiX C3D10 *PLASTIC: {len(times) - 1} steps"
    return dict(solver="CalculiX", disp=fr[-1], frames=np.concatenate([np.zeros((1, N, 3)), fr]), vm=vm,
                peeq=pe[:, 0] if pe is not None else np.zeros(N), stress=S, notes=np.array([note]),
                seconds=time.time() - t0)
