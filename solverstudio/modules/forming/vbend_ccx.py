"""CalculiX solver of the air-bending model (vbend.py): implicit, NLGEOM, C3D8I sheet, rigid punch and die as
*RIGID BODY slabs, surface-to-surface penalty contact with Coulomb friction, *PLASTIC (isotropic J2, the flow table).

    step 1: the punch's reference node moves down by the stroke (punch force each increment)
    step 2: it moves back up until it has left the sheet (vbend.release_travel); one node where the sheet rests on the
            die is held where it is (*BOUNDARY, FIXED) -> springback
"""
from __future__ import annotations

import os
import re

import numpy as np

from .vbend import VBend, sheet_mesh, tool_profile, die_profile, punch_profile, bend_angle, release_travel

_NUM = r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?"
CONTACT_TYPE = os.environ.get("SS_VB_CONTACT", "NODE TO SURFACE")


def _nset(L, name, ids):
    L.append(f"*NSET, NSET={name}")
    ids = [int(i) for i in ids]
    for k in range(0, len(ids), 12):
        L.append(", ".join(str(i) for i in ids[k:k + 12]) + ",")


def _elset(L, name, ids):
    L.append(f"*ELSET, ELSET={name}")
    ids = [int(i) for i in ids]
    for k in range(0, len(ids), 12):
        L.append(", ".join(str(i) for i in ids[k:k + 12]) + ",")


def write(p: VBend, path, n_inc=200):
    Ps, Hs, (nx, ny, nz), idx = sheet_mesh(p)
    w = float(Ps[:, 1].max())
    Ns = len(Ps)
    # tools: punch centre above the sheet's top at x = 0, die shoulder centre below the bottom at x = W/2
    # both tools start in contact (an overlap of 1e-3 t): a sheet held only by contacts that do not touch yet is a
    # free body, and the first increments failed ("too many cutbacks", 2026-12-24)
    eps = 1e-3 * p.t
    Pp, Hp = tool_profile(punch_profile(p, eps), w, 0.2 * p.Rp)
    # the die: shoulder radius (a profile point exactly at its top, where the sheet rests) and the V's flank - with
    # the shoulder arc alone the sheet slid off its end near the full stroke (2026-12-24)
    Pd, Hd = tool_profile(die_profile(p, eps), w, 0.2 * p.Rd)
    off_p, off_d = Ns, Ns + len(Pp)
    RP, RD = Ns + len(Pp) + len(Pd) + 1, Ns + len(Pp) + len(Pd) + 2
    # CalculiX keeps a rigid body's rotations on a separate ROT NODE (its translations = the rotation angles); the
    # rotation dofs 4-6 of the REF NODE do nothing - held there, the tools spun freely (2026-12-24)
    QP, QD = RP + 2, RP + 3
    L = ["*HEADING", "SolverStudio forming - air bending (plane strain, half model)", "*NODE"]
    allP = np.r_[Ps, Pp, Pd]
    L += [f"{i + 1}, {x:.12e}, {y:.12e}, {z:.12e}" for i, (x, y, z) in enumerate(allP)]
    L += [f"{RP}, 0.0, 0.0, {p.t + p.Rp - eps:.12e}", f"{RD}, {p.W / 2:.12e}, 0.0, {-p.Rd + eps:.12e}",
          f"{QP}, 0.0, 0.0, {p.t + p.Rp - eps:.12e}", f"{QD}, {p.W / 2:.12e}, 0.0, {-p.Rd + eps:.12e}"]
    e = 0
    L.append(f"*ELEMENT, TYPE={os.environ.get('SS_VB_EL', 'C3D8I')}, ELSET=SHEET")
    for h in Hs:
        e += 1
        L.append(f"{e}, " + ", ".join(str(int(n) + 1) for n in h))
    L.append("*ELEMENT, TYPE=C3D8, ELSET=PUNCH")
    e_p0 = e + 1
    for h in Hp:
        e += 1
        L.append(f"{e}, " + ", ".join(str(int(n) + 1 + off_p) for n in h))
    L.append("*ELEMENT, TYPE=C3D8, ELSET=DIE")
    e_d0 = e + 1
    for h in Hd:
        e += 1
        L.append(f"{e}, " + ", ".join(str(int(n) + 1 + off_d) for n in h))
    _nset(L, "PUNN", range(off_p + 1, off_p + len(Pp) + 1))
    _nset(L, "DIEN", range(off_d + 1, off_d + len(Pd) + 1))
    _nset(L, "SHEETN", range(1, Ns + 1))
    sym = [idx(0, j, k) + 1 for j in range(ny) for k in range(nz)]
    _nset(L, "SYM", sym)
    kmid = (nz - 1) // 2
    # after the punch has left, the sheet rests on the die shoulder: its bottom node there is held where it is (one
    # point, so nothing is forced; holding the middle at its loaded depth kept the sheet bent against the die)
    i_sh = int(np.argmin(np.abs(Ps[[idx(i, 0, 0) for i in range(nx)], 0] - p.W / 2)))
    anchor = idx(i_sh, 0, 0) + 1
    mid = [idx(i, 0, kmid) + 1 for i in range(nx)]
    _nset(L, "MID", mid)
    L += ["*NSET, NSET=RPN", f"{RP},", "*NSET, NSET=RDN", f"{RD},", "*NSET, NSET=ANCHOR", f"{anchor},"]
    # surfaces: C3D8 face S1 = nodes 1-2-3-4 (the sheet's bottom, the tools' inner side), S2 = 5-8-7-6 (top / outer)
    bot = [i + 1 for i, h in enumerate(Hs) if abs(Ps[h[0], 2]) < 1e-12]
    top = [i + 1 for i, h in enumerate(Hs) if abs(Ps[h[4], 2] - p.t) < 1e-12]
    L += ["*SURFACE, NAME=SBOT, TYPE=ELEMENT"] + [f"{i}, S1" for i in bot]
    L += ["*SURFACE, NAME=STOP, TYPE=ELEMENT"] + [f"{i}, S2" for i in top]
    L += ["*SURFACE, NAME=PSURF, TYPE=ELEMENT"] + [f"{i}, S2" for i in range(e_p0, e_p0 + len(Hp))]
    L += ["*SURFACE, NAME=DSURF, TYPE=ELEMENT"] + [f"{i}, S2" for i in range(e_d0, e_d0 + len(Hd))]
    L += ["*MATERIAL, NAME=SHEET", "*ELASTIC", f"{p.E:.9e}, {p.nu:.9e}", "*DENSITY", f"{p.rho:.9e}"]
    if p.flow:
        L.append("*PLASTIC")
        L += [f"{s:.9e}, {ep:.9e}" for ep, s in p.flow]
    L += ["*MATERIAL, NAME=TOOL", "*ELASTIC", f"{p.E:.9e}, 0.3", "*DENSITY", f"{p.rho:.9e}",
          "*SOLID SECTION, ELSET=SHEET, MATERIAL=SHEET", "*SOLID SECTION, ELSET=PUNCH, MATERIAL=TOOL",
          "*SOLID SECTION, ELSET=DIE, MATERIAL=TOOL",
          f"*RIGID BODY, NSET=PUNN, REF NODE={RP}, ROT NODE={QP}",
          f"*RIGID BODY, NSET=DIEN, REF NODE={RD}, ROT NODE={QD}"]
    h = p.t / p.n_t
    # penalty 5 E / h: forming pressures (~ the yield stress) then penetrate ~1e-4 mm; 50 E / h (the contact studies'
    # value) chattered where the sheet slides over the faceted die shoulder (stopped at 47 % of a 4 mm stroke)
    K = 5.0 * p.E / h
    for nm, s, m in (("IP", "STOP", "PSURF"), ("ID", "SBOT", "DSURF")):
        L += [f"*CONTACT PAIR, INTERACTION={nm}, TYPE={CONTACT_TYPE}, ADJUST={h * 1e-2:.6e}", f"{s}, {m}",
              f"*SURFACE INTERACTION, NAME={nm}", "*SURFACE BEHAVIOR, PRESSURE-OVERCLOSURE=LINEAR",
              # (no c0: within c0 the linear law also pulls - with c0 = t/2 the retracting punch held the sheet bent)
              f"{K:.9e}, 0.0"]
        if p.mu > 0:
            # stick slope K / 100 (elastic slip ~ 1e-3 mm at forming pressures): with K / 10 the sheet chattered
            # in x where it slides over the die shoulder (node-to-surface, 2026-12-24)
            L += ["*FRICTION", f"{p.mu:.9e}, {K / float(os.environ.get('SS_VB_STICK', 100)):.9e}"]
    L += ["*NSET, NSET=ROTN", f"{QP}, {QD},"]
    L += ["*BOUNDARY", "SYM, 1, 1", "SHEETN, 2, 2", "RDN, 1, 3", "RPN, 1, 2", "ROTN, 1, 3"]
    dt0 = 1.0 / n_inc
    L += [f"*STEP, NLGEOM, INC={20 * n_inc}", "*STATIC", f"{dt0:.6e}, 1.0, {dt0 * 1e-7:.6e}, {dt0:.6e}",
          "*BOUNDARY", f"RPN, 3, 3, {-p.stroke:.9e}",
          "*NODE PRINT, NSET=RPN, FREQUENCY=1", "U, RF",
          "*NODE PRINT, NSET=MID", "U", "*END STEP"]
    # release: a small first increment (the contact with the punch opens; at full size the frictionless release
    # diverged in its first increment), then increments no longer than the loading's
    back = release_travel(p)
    dt2 = 1.0 / max(int(np.ceil(n_inc * back / p.stroke)), 40)
    L += [f"*STEP, NLGEOM, INC={20 * n_inc}", "*STATIC", f"{dt2 * 0.02:.6e}, 1.0, {dt2 * 1e-7:.6e}, {dt2:.6e}",
          "*BOUNDARY, FIXED", "ANCHOR, 3, 3",
          "*BOUNDARY", f"RPN, 3, 3, {back - p.stroke:.9e}",
          "*NODE PRINT, NSET=RPN, FREQUENCY=1", "U, RF",
          "*NODE PRINT, NSET=MID", "U", "*END STEP"]
    with open(path, "w", encoding="ascii") as fh:
        fh.write("\n".join(L) + "\n")
    return {"mid": np.array(mid) - 1, "Ps": Ps, "w": w, "RP": RP}


def _blocks(txt, what, setname):
    out = []
    for m in re.finditer(rf"{what} \(\w+,\w+,\w+\) for set {setname} and time\s+({_NUM})\s*\n\s*\n(.*?)(?:\n\s*\n|\Z)",
                         txt, re.S):
        rows = [[float(x) for x in re.findall(_NUM, l)] for l in m.group(2).splitlines() if l.strip()]
        out.append((float(m.group(1)), np.array(rows)))
    return out


def run(p: VBend, workdir, n_inc=200, timeout=None):
    from ..structural.run_calculix import run_ccx
    os.makedirs(workdir, exist_ok=True)
    info = write(p, os.path.join(workdir, "job.inp"), n_inc=n_inc)
    try:
        ok, log, _where = run_ccx("job", cwd=workdir, timeout=timeout)
    except SystemExit as e:              # "ccx not installed": a normal failure here (SystemExit slipped past the GUI
        raise RuntimeError(str(e)) from None    # worker's handler and hung the run - review 2026-12-24)
    if not ok:
        bad = [l for l in log.splitlines() if "ERROR" in l]
        raise RuntimeError("CalculiX failed: " + " | ".join(bad[-5:] or log.splitlines()[-5:]))
    txt = open(os.path.join(workdir, "job.dat"), encoding="latin-1").read()
    U = _blocks(txt, "displacements", "RPN")
    F = _blocks(txt, "forces", "RPN")
    M = _blocks(txt, "displacements", "MID")
    scale = 2.0 * p.width / info["w"]                       # both halves, the real width
    # step 1 increments: until the punch is at -stroke (step 2 restarts the time at 0 with u going back up)
    # step 1 = total time 0..1 (CalculiX's printed time goes on to 2 in step 2)
    n1 = sum(1 for u in U if u[0] <= 1.0 + 1e-9)
    stroke = np.array([-u[1][0, 3] for u in U[:n1]])
    force = np.array([-f[1][0, 3] for f in F[:n1]]) * scale
    mid_idx = info["mid"]
    X0 = info["Ps"][mid_idx]

    def shape(blk):
        u = blk[1][:, 1:4]
        return X0 + u
    # the punch must have left the sheet (an elastic sheet lies flat again when the punch is back at its start)
    left = abs(float(F[-1][1][0, 3])) * scale
    if left > 1e-3 * force.max():
        raise RuntimeError(f"the punch still pushes with {left:.3g} N after it was drawn back: the sheet was not "
                           "released")
    x_from = p.W / 2 + p.Rd                                  # the flange beyond the die shoulder
    sel = X0[:, 0] >= x_from
    # (CalculiX's print frequency is one setting for every print request: the shapes come every increment too)
    angle = np.array([bend_angle(shape(b)[sel][:, [0, 2]], x_from) for b in M[:n1]])
    loaded, released = shape(M[n1 - 1]), shape(M[-1])
    ang_l = float(angle[-1])
    ang_r = bend_angle(released[sel][:, [0, 2]], x_from)
    return {"stroke": stroke, "force": force, "angle": angle, "angle_loaded": ang_l, "angle_released": ang_r,
            "springback": ang_r - ang_l, "shape_loaded": loaded, "shape_released": released, "x0": X0[:, 0].copy(),
            "solver": "CalculiX (implicit, C3D8I, penalty contact)"}
