"""CalculiX thermo-elastic-plastic stage of the Manufacturing study (independent of mech_skfem.py: CalculiX's own C3D10
elements, its own *PLASTIC return mapping and Newton iterations).

The temperature history is handed over as one *STEP per saved temperature frame with every node's temperature
(*TEMPERATURE); *INITIAL CONDITIONS TYPE=TEMPERATURE at T_ref; *EXPANSION ZERO = T_ref; *PLASTIC with linear isotropic
hardening (sy at 0, sy + H at a plastic strain of 1). Element birth (additive manufacturing): *MODEL CHANGE, TYPE=ELEMENT,
REMOVE in the first step for every element not yet built, ADD after the step it is due in - the element joins at the
END of the step whose time interval holds its birth time, as in the scikit-fem chain, at the temperature it then has -
in a step of its own in which the temperature does not change. CalculiX reactivates an element strain-free (its strain,
thermal part included, becomes its reference - the result does not change when the new nodes' initial temperature is
20 or 820 degC) but takes that reference at the end of the first increment after the ADD; an ADD in a step with a
temperature ramp loses that increment's thermal strain (A2 -0.45 %, now exact). Nodes of not-yet-built elements stay
at zero displacement: the layer is laid at its nominal place (the scikit-fem chain does the same). Checked with the
exact shared-node case A4 of tests/bench_manufacturing.py (an old bar heated free, a new bar born against it at 820
degC, both cooled held: 266.53 MPa everywhere). Until 2026-12-14 the element was added at the START of its step, i.e.
while the temperature still ramped up to the birth frame - the new layer was heated and stressed before it existed
(A3: von Mises 160 vs 43 MPa at the top of the wall; A4: 389 MPa next to the shared face against the exact 266.5).
Results: U, S (von Mises from the six components) and PEEQ of the last step, U at the end of every load step.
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
    L += ["*INITIAL CONDITIONS, TYPE=TEMPERATURE"] + [f"{i + 1}, {T_ref:.9e}" for i in range(N)]
    if bc:
        L += ["*BOUNDARY"] + bc
    late = np.isfinite(t_on) & (t_on >= 0.0)
    added = np.zeros(len(tets), bool)
    t_tot, keep_t = 0.0, []                    # total time at the end of every load step (its U block is kept)
    for k in range(1, len(times)):
        # born at the end of the step it is due in = added before the next one, in a step of its own in which the
        # temperature does not change: CalculiX takes the reactivated element's reference state at the end of the
        # FIRST increment after the ADD, so an ADD in a step with a temperature ramp would miss that increment's
        # thermal strain (A2: -0.45 %; A3: the top layer)
        born = late & (~added) & (t_on < times[k - 1] - 1e-12) if k > 1 else np.zeros(len(tets), bool)
        if born.any():
            _set(L, "ELSET", f"EB{k}", np.nonzero(born)[0])
            L += ["*STEP, INC=1000", "*STATIC", "1.0, 1.0", "*MODEL CHANGE, TYPE=ELEMENT, ADD", f"EB{k}",
                  "*TEMPERATURE"]
            L += [f"{i + 1}, {T:.9e}" for i, T in enumerate(frames[k - 1])]
            L += ["*NODE FILE", "U", "*END STEP"]
            added |= born
            t_tot += 1.0
        L += ["*STEP, INC=1000", "*STATIC", f"{1.0 / N_SUB}, 1.0, 1e-8, {1.0 / N_SUB}"]
        if k == 1 and late.any():
            _set(L, "ELSET", "ELATE", np.nonzero(late)[0])
            L += ["*MODEL CHANGE, TYPE=ELEMENT, REMOVE", "ELATE"]
        L.append("*TEMPERATURE")
        L += [f"{i + 1}, {T:.9e}" for i, T in enumerate(frames[k])]
        L += ["*NODE FILE", "U"]
        if k == len(times) - 1:
            L += ["*EL FILE", "S, PEEQ"]
        L.append("*END STEP")
        t_tot += 1.0
        keep_t.append(t_tot)
    workdir = os.path.abspath(workdir)          # no os.chdir: the working folder is the whole window's (threads)
    os.makedirs(workdir, exist_ok=True)
    frd = os.path.join(workdir, "mfg.frd")
    with open(os.path.join(workdir, "mfg.inp"), "w", encoding="latin-1") as fh:
        fh.write("\n".join(L) + "\n")
    ok, log, _where = run_ccx("mfg", cwd=workdir)
    if not ok or not os.path.exists(frd):
        tail = "\n".join([l for l in log.splitlines() if "ERROR" in l][-5:] or log.splitlines()[-12:])
        raise RuntimeError("CalculiX (manufacturing, thermo-plastic) failed:\n" + tail)
    fr_all, tt = parse_frd_history(frd, N)
    # the U of every load step's end (not the increments, not the birth steps)
    fr = np.array([fr_all[np.nonzero(np.abs(tt - t_) < 1e-6 * max(t_, 1.0))[0][-1]] for t_ in keep_t])
    S = parse_frd_last(frd, N, "STRESS", 6)
    pe = parse_frd_last(frd, N, "PE", 1)
    os.remove(os.path.join(workdir, "mfg.inp"))  # (the C: drive: no large files kept)
    s = S
    vm = np.sqrt(0.5 * ((s[:, 0] - s[:, 1]) ** 2 + (s[:, 1] - s[:, 2]) ** 2 + (s[:, 2] - s[:, 0]) ** 2)
                 + 3 * (s[:, 3] ** 2 + s[:, 4] ** 2 + s[:, 5] ** 2))
    note = f"CalculiX C3D10 *PLASTIC: {len(times) - 1} steps"
    return dict(solver="CalculiX", disp=fr[-1], frames=np.concatenate([np.zeros((1, N, 3)), fr]), vm=vm,
                peeq=pe[:, 0] if pe is not None else np.zeros(N), stress=S, notes=np.array([note]),
                seconds=time.time() - t0)
