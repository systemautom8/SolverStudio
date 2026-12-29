"""CalculiX thermo-elastic-plastic stage of the Manufacturing study (independent of mech_skfem.py: CalculiX's own C3D10
elements, its own *PLASTIC return mapping and Newton iterations).

The temperature history is handed over as one *STEP per saved temperature frame with every node's temperature
(*TEMPERATURE); *INITIAL CONDITIONS TYPE=TEMPERATURE at T_ref; *EXPANSION ZERO = T_ref; *PLASTIC, HARDENING=KINEMATIC with
a straight line (sy at 0, sy + H at a plastic strain of 1; isotropic until 2026-12-25: mech.py), the pair repeated for every
temperature of the material's hot strength table (hot.py). Metal that melted starts again free of stress and hardening
(mech.prepare says after which load step): each such element has a twin on the same nodes, removed in the first step; the
twin is added, and the old element removed, in the step of constant temperature described next - CalculiX has no card that
clears the hardening of an element. Element birth (additive manufacturing): *MODEL CHANGE, TYPE=ELEMENT,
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
# NLGEOM is there for the hardening, not for large movements: without it CalculiX 2.24 takes its small-strain plasticity,
# which moves the back stress of kinematic hardening the wrong way (one element in tension, exact 259.4 MPa: 259.4 in one
# increment, 246.5 in four, 240.7 in eighty). With it the finite-strain routine gives 259.4 at any number of increments
# (2026-12-27; tests/check_review_1224_mfg.py M15, M27).
STEP = "*STEP, INC=1000, NLGEOM"
# The study's theory is small strain (scikit-fem, the exact cases), and at 820 degC the finite-strain routine is off by the
# size of the thermal strain, 1 % (A4: 258 to 281 MPa against 266.5 next to a layer born hot). So the job is solved as a
# similar one: E / SMALL, H / SMALL, expansion x SMALL. Every stress stays the same, strains and movements come out SMALL
# times theirs and are divided by it again below; what is left of the finite strain is 1 % x SMALL. (A4 comes out the same
# to five digits from 1e-3 to 1e-5; at 0.01 the stress of a held bar was still 4e-5 off.)
SMALL = 1e-4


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
    E, H, al = E / SMALL, H / SMALL, al * SMALL
    t_on = np.asarray(z["t_on"], float)
    T_ref = float(job["T_ref"])
    N = len(P)
    quad = tets.shape[1] == 10
    ne = len(tets)
    hid = np.asarray(z["hot_id"], np.int64) if "hot_id" in z.files else -np.ones(ne, np.int64)
    k_re = np.asarray(z["k_re"], np.int64) if "k_re" in z.files else np.zeros(ne, np.int64)
    old = np.nonzero(k_re > 0)[0]                       # elements that melt; twin i of them has the number ne + i
    twin_k = k_re[old]
    L = ["*HEADING", "SolverStudio manufacturing - thermo-elastic-plastic stage", "*NODE"]
    L += [f"{i + 1}, {x:.12e}, {y:.12e}, {zz:.12e}" for i, (x, y, zz) in enumerate(P)]
    L.append(f"*ELEMENT, TYPE={'C3D10' if quad else 'C3D4'}, ELSET=EALL")
    L += [f"{e + 1}, " + ", ".join(str(int(n) + 1) for n in t) for e, t in enumerate(np.concatenate([tets, tets[old]]))]
    _set(L, "NSET", "NALL", range(N))
    keyv = np.stack([E, nu, al, sy, H, hid], axis=1)
    uniq, inv = np.unique(np.round(keyv, 15), axis=0, return_inverse=True)
    inv = np.concatenate([inv.ravel(), inv.ravel()[old]])
    for j, (e_, n_, a_, s_, h_, i_) in enumerate(uniq):
        _set(L, "ELSET", f"EM{j}", np.nonzero(inv == j)[0])
        L += [f"*MATERIAL, NAME=M{j}", "*ELASTIC", f"{e_:.9e}, {n_:.9e}", f"*EXPANSION, ZERO={T_ref:.9e}", f"{a_:.9e}"]
        if 0 < s_ < 1e29:                      # (no yield strength: elastic)
            L.append("*PLASTIC, HARDENING=KINEMATIC")
            t_ = (job.get("hot") or [])[int(i_)] if i_ >= 0 else None
            if t_ is None:
                L += [f"{s_:.9e}, 0.0", f"{s_ + h_:.9e}, 1.0"]
            else:
                for T, k, kh in zip(t_["T"], t_["k"], t_["kh"]):
                    L += [f"{s_ * k:.9e}, 0.0, {T:.9e}", f"{s_ * k + h_ * kh:.9e}, 1.0, {T:.9e}"]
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
        again = np.nonzero(twin_k == k - 1)[0] if k > 1 else np.zeros(0, np.int64)
        if born.any() or len(again):
            _set(L, "ELSET", f"EB{k}", np.concatenate([np.nonzero(born)[0], ne + again]))
            if len(again):
                _set(L, "ELSET", f"EX{k}", old[again])
            L += [STEP, "*STATIC", "1.0, 1.0", "*MODEL CHANGE, TYPE=ELEMENT, ADD", f"EB{k}"]
            if len(again):
                L += ["*MODEL CHANGE, TYPE=ELEMENT, REMOVE", f"EX{k}"]
            L.append("*TEMPERATURE")
            L += [f"{i + 1}, {T:.9e}" for i, T in enumerate(frames[k - 1])]
            L += ["*NODE FILE", "U", "*END STEP"]
            added |= born
            t_tot += 1.0
        L += [STEP, "*STATIC", f"{1.0 / N_SUB}, 1.0, 1e-8, {1.0 / N_SUB}"]
        if k == 1 and (late.any() or len(old)):
            _set(L, "ELSET", "ELATE", np.concatenate([np.nonzero(late)[0], ne + np.arange(len(old))]))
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
    fr = np.array([fr_all[np.nonzero(np.abs(tt - t_) < 1e-6 * max(t_, 1.0))[0][-1]] for t_ in keep_t]) / SMALL
    S = parse_frd_last(frd, N, "STRESS", 6)
    pe = parse_frd_last(frd, N, "PE", 1)
    pe = pe / SMALL if pe is not None else None
    os.remove(os.path.join(workdir, "mfg.inp"))  # (the C: drive: no large files kept)
    s = S
    vm = np.sqrt(0.5 * ((s[:, 0] - s[:, 1]) ** 2 + (s[:, 1] - s[:, 2]) ** 2 + (s[:, 2] - s[:, 0]) ** 2)
                 + 3 * (s[:, 3] ** 2 + s[:, 4] ** 2 + s[:, 5] ** 2))
    note = (f"CalculiX {'C3D10' if quad else 'C3D4'} *PLASTIC (kinematic hardening): {len(times) - 1} load steps, "
            f"{len(old)} elements set free of stress when they last solidified")
    return dict(solver="CalculiX", disp=fr[-1], frames=np.concatenate([np.zeros((1, N, 3)), fr]), vm=vm,
                peeq=pe[:, 0] if pe is not None else np.zeros(N), stress=S, notes=np.array([note]),
                seconds=time.time() - t0)
