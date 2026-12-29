"""CalculiX adapter for shells and beams: S4 / S3 (S8R / S6 quadratic) shells, B31 (B32R) beams.

CalculiX expands shells and beams into 3-D solid elements internally (ccx manual 6.2.12, 6.2.33); rotations at the
nodes are handled by its own knot / rigid-body equations. Pressure is CalculiX's own *DLOAD P on the shell faces,
mass its own consistent mass of the expanded elements.

    python -m solverstudio.modules.shells.ccx_shell model.json result.npz
"""
from __future__ import annotations

import math
import os
import re
import sys

import numpy as np

from .model import ShellModel, ShellResult, save_result, section_props  # noqa: F401
from ..structural.run_calculix import run_ccx, parse_dat, _NUM

SHELL_EL = {(3, 1): "S3", (4, 1): "S4", (6, 2): "S6", (8, 2): "S8R"}
BEAM_EL = {(2, 1): "B31", (3, 2): "B32R"}


def _nums(*v):
    """Numbers for a CalculiX card. It reads 20 characters of each: a direction taken from the geometry can hold a
    rounding remainder like -2.7755575615628914e-17, which lost the end of its exponent there and stopped the run, on
    some meshes and not on others (found 2026-12-28)."""
    return ",".join(f"{float(x):.12e}" for x in v)


def _sec_line(sec):
    k = sec["shape"]
    if k == "rect":
        return "RECT", _nums(sec["b"], sec["h"])
    if k == "circ":
        return "CIRC", _nums(sec["d"] / 2, sec["d"] / 2)
    if k == "pipe":
        return "PIPE", _nums(sec["D"] / 2, sec["t"])
    if k == "box":
        t = sec["t"]
        return "BOX", _nums(sec["b"], sec["h"], t, t, t, t)
    raise ValueError(k)


def quadratic_shells(m: ShellModel):
    """Mid-side nodes for the shells of a linear model: S4 -> S8R, S3 -> S6 (CalculiX's own advice: its linear shells
    are stiff on coarse irregular meshes; measured 2026-12-24 on a CAD strip meshed at 2 x the thickness: S4 -2.8 %,
    S8R -0.01 % of beam theory). The original nodes keep their numbers; a mid-side node is held in the dofs held at
    both its corners. Returns (nodes, shell connectivities, extra bc lines' (node, dofs) list)."""
    P = np.asarray(m.nodes, float)
    newP, key = [], {}
    n0 = len(P)
    true_mid = {(min(int(r[0]), int(r[1])), max(int(r[0]), int(r[1]))): np.asarray(r[2:5], float) for r in m.midside}

    def mid(a, b):
        k = (min(a, b), max(a, b))
        if k not in key:
            key[k] = n0 + len(newP)
            newP.append(true_mid.get(k, (P[a] + P[b]) / 2))
        return key[k]
    conns = []
    for g in m.shells:
        c = np.asarray(g["conn"], int)
        k = c.shape[1]
        conns.append(np.array([list(r) + [mid(r[i], r[(i + 1) % k]) for i in range(k)] for r in c], int))
    held = {}
    for b in m.bcs:
        for nd in b["nodes"]:
            held.setdefault(int(nd), set()).update(int(x) for x in b["dofs"])
    extra = []
    for (a, b), mi in key.items():
        common = held.get(a, set()) & held.get(b, set())
        if common:
            extra.append((mi, sorted(common)))
    return np.vstack([P] + ([np.array(newP)] if newP else [])), conns, extra


def write_inp(m: ShellModel, path):
    P = np.asarray(m.nodes, float)
    quad = m.order == 1 and bool(m.shells) and m.options.get("ccx_quadratic", True)
    conns = [np.asarray(g["conn"], int) for g in m.shells]
    extra_bc = []
    if quad:
        P, conns, extra_bc = quadratic_shells(m)
    L = ["*HEADING", "SolverStudio shell / beam model", "*NODE, NSET=NALL", "@NODES@"]
    eid = 1
    L += ["*MATERIAL, NAME=M1", "*ELASTIC", f"{m.E:.12e},{m.nu:.12e}", "*DENSITY", f"{m.rho:.12e}"]
    sets, normals_cards = [], []
    for gi, g in enumerate(m.shells):
        c = conns[gi]
        et = SHELL_EL[(c.shape[1], 2)] if quad else SHELL_EL[(c.shape[1], m.order)]
        L.append(f"*ELEMENT, TYPE={et}, ELSET=SH{gi}")
        for row in c:
            L.append(f"{eid}," + ",".join(str(int(x) + 1) for x in row))
            eid += 1
        sets.append(f"*SHELL SECTION, ELSET=SH{gi}, MATERIAL=M1\n{float(g['t']):.12e}")
        if m.options.get("normals") is not None:
            nn = np.asarray(m.options["normals"], float)
            nn = nn / np.linalg.norm(nn, axis=1)[:, None]
            e0 = eid - len(c)
            lines = []
            for k, row in enumerate(c):
                cor = row[:c.shape[1] // 2 if quad else c.shape[1]]
                ne = np.cross(P[cor[1]] - P[cor[0]], P[cor[-1]] - P[cor[0]])     # the element's own normal side
                for nd in cor:
                    v = nn[int(nd)] * (1.0 if nn[int(nd)] @ ne >= 0 else -1.0)
                    lines.append(f"{e0 + k},{int(nd) + 1},{v[0]:.12e},{v[1]:.12e},{v[2]:.12e}")
            normals_cards.append("*NORMAL\n" + "\n".join(lines))
    # beams: B31, but pipes on B32R (CalculiX takes PIPE sections only on B32R) with the mid-node of each element
    # added here and held like both its ends
    beam_mid = {}
    for bi, g in enumerate(m.beams):
        c = np.asarray(g["conn"], int)
        sec0 = g["section"].get("as") if g["section"].get("shape") == "general" else g["section"]
        pipe = (sec0 or {}).get("shape") in ("pipe", "circ", "box")    # ccx: PIPE, CIRC and BOX on B32R only
        if c.shape[1] == 2 and pipe:
            rows = []
            for a, b in c:
                k = (min(a, b), max(a, b))
                if k not in beam_mid:
                    beam_mid[k] = len(P)
                    P = np.vstack([P, (P[a] + P[b]) / 2])
                rows.append([a, beam_mid[k], b])
            c = np.array(rows, int)
        # B31 where ccx allows it (more accurate on slender beams: -0.07 % vs -0.82 % for B32R, bench B1)
        et = "B32R" if c.shape[1] == 3 else "B31"
        L.append(f"*ELEMENT, TYPE={et}, ELSET=BM{bi}")
        for row in c:
            L.append(f"{eid}," + ",".join(str(int(x) + 1) for x in row))
            eid += 1
        sec = g["section"]
        if sec.get("shape") == "general":
            if not sec.get("as"):
                raise SystemExit("CalculiX: a general beam section (no standard profile) cannot be given to ccx 2.24")
            sec = sec["as"]
        kind, dims = _sec_line(sec)
        o = g.get("orient", [0, 0, 1])
        # ccx: line 2 = dimensions in the local 1 and 2 directions, line 3 = the local 1 direction
        sets.append(f"*BEAM SECTION, ELSET=BM{bi}, MATERIAL=M1, SECTION={kind}\n{dims}\n{_nums(*o[:3])}")
    L += sets + normals_cards
    L[L.index("@NODES@")] = "\n".join(f"{i + 1},{p[0]:.12e},{p[1]:.12e},{p[2]:.12e}" for i, p in enumerate(P))
    held_d = {}
    for b in m.bcs:
        for nd in b["nodes"]:
            held_d.setdefault(int(nd), set()).update(int(x) for x in b["dofs"])
    for (a, b), mi in beam_mid.items():
        common = held_d.get(a, set()) & held_d.get(b, set())
        if common:
            extra_bc.append((mi, sorted(common)))
    held = np.zeros((len(P), 3), bool)
    rot = np.zeros((len(P), 3), bool)
    for b in list(m.bcs) + [{"nodes": [mi], "dofs": d} for mi, d in extra_bc]:
        for n in b["nodes"]:
            for d in b["dofs"]:
                (held if d <= 3 else rot)[int(n), (d - 1) % 3] = True
    # CalculiX expands shells and beams into solids; a held translation holds every expanded node through the
    # thickness, which already gives the rotation conditions of a symmetry plane. A held rotation becomes a rigid
    # "knot": on the pinched hemisphere (symmetry edges u_n, two rotations) that made the shell 570 times too stiff
    # (1.65e-4 instead of 0.094; translations only: 0.0945). So rotations are written only at fully held nodes.
    full = held.all(axis=1)
    bc_lines = []
    for k in np.flatnonzero(held.any(axis=1) | rot.any(axis=1)):
        for d in range(3):
            if held[k, d]:
                bc_lines.append(f"{k + 1},{d + 1},{d + 1}")
        if full[k]:
            for d in range(3):
                if rot[k, d]:
                    bc_lines.append(f"{k + 1},{d + 4},{d + 4}")
    dropped = int((rot.any(axis=1) & ~full).sum())
    hn = np.flatnonzero(held.any(axis=1))
    if len(hn):
        L += ["*NSET, NSET=FALL"] + [f"{int(n) + 1}," for n in hn]
    L += ["*BOUNDARY"] + bc_lines if bc_lines else []
    step = {"static": "*STATIC", "frequency": f"*FREQUENCY\n{int(m.n_modes)}",
            "buckling": f"*BUCKLE\n{int(m.n_modes)},1e-8"}[m.analysis]
    L += ["*STEP", step]
    # loads on the same node / element face are summed here, one card each: whether CalculiX adds or replaces a
    # repeated *CLOAD / *DLOAD then does not matter (the other solvers add them - review 2026-12-24)
    tot = {}
    for f in m.forces:
        for n in f["nodes"]:
            for d, v in enumerate(f["F"]):
                if v:
                    tot[(int(n), d)] = tot.get((int(n), d), 0.0) + float(v)
    loads = [f"{n + 1},{d + 1},{v:.12e}" for (n, d), v in sorted(tot.items()) if v]
    if loads:
        L += ["*CLOAD"] + loads
    first = np.cumsum([0] + [len(g["conn"]) for g in m.shells])      # first element number of each group - 1
    ptot = {gi: np.zeros(len(g["conn"])) for gi, g in enumerate(m.shells)}
    for pr in m.pressures:
        gi = int(pr["group"])
        el = np.arange(len(m.shells[gi]["conn"])) if pr.get("elems") is None else np.asarray(pr["elems"], int)
        np.add.at(ptot[gi], el, float(pr["p"]))
    k = 0
    for gi, pt in ptot.items():
        for pv in sorted({float(v) for v in pt if v != 0.0}):
            # measured (2026-12-24, flat plate, normal +z): ccx 2.24 pushes a positive shell P ALONG the normal, so
            # the sign is flipped to the model's convention (positive p along -n)
            sel = np.flatnonzero(pt == pv)
            if len(sel) == len(pt):
                L += ["*DLOAD", f"SH{gi},P,{-pv:.12e}"]
            else:
                ids = first[gi] + 1 + sel
                L.insert(L.index("*STEP"), f"*ELSET, ELSET=PR{k}\n" + "\n".join(f"{int(e)}," for e in ids))
                L += ["*DLOAD", f"PR{k},P,{-pv:.12e}"]
                k += 1
    g = np.asarray(m.gravity, float)
    if np.linalg.norm(g) > 0:
        names = [f"SH{i}" for i in range(len(m.shells))] + [f"BM{i}" for i in range(len(m.beams))]
        L += ["*ELSET, ELSET=EALL"] + [n + "," for n in names]
        gn = np.linalg.norm(g)
        L += ["*DLOAD", f"EALL,GRAV,{gn:.12e},{g[0] / gn:.12e},{g[1] / gn:.12e},{g[2] / gn:.12e}"]
    L += ["*NODE PRINT, NSET=NALL", "U"]
    if len(hn) and m.analysis == "static":
        L += ["*NODE PRINT, NSET=FALL, TOTALS=YES", "RF"]
    if m.analysis == "static" and m.shells:
        L += ["*EL PRINT, ELSET=SHALL", "S"]
        L.insert(L.index("*STEP"), "*ELSET, ELSET=SHALL\n" + "\n".join(f"SH{i}," for i in range(len(m.shells))))
    L += ["*NODE FILE", "U", "*END STEP"]
    with open(path, "w", encoding="ascii") as fh:
        fh.write("\n".join(L) + "\n")
    write_inp.dropped = dropped
    write_inp.n_all = len(P)
    write_inp.quad = quad
    return held


def parse_modes(txt, n_nodes, k):
    """Mode shapes (translations) printed by *NODE PRINT in a *FREQUENCY / *BUCKLE step, one block per mode."""
    blocks = re.findall(r"displacements \(vx,vy,vz\) for set NALL and time.*?\n\s*\n(.*?)(?:\n\s*\n|\Z)", txt, re.S)
    out = np.zeros((min(k, len(blocks)), n_nodes, 3))
    for i, b in enumerate(blocks[:k]):
        for line in b.splitlines():
            v = re.findall(_NUM, line)
            if len(v) >= 4:
                out[i, int(v[0]) - 1] = [float(x) for x in v[1:4]]
    return out


def shell_surface_vm(txt, m: ShellModel):
    """Von Mises stress on both surfaces of the shells from *EL PRINT S of the expanded elements.

    An expanded S4 is a C3D8I whose third direction runs along the shell normal: integration points 1-4 lie at
    zeta = -1/sqrt(3), 5-8 at +1/sqrt(3) (ccx manual, C3D8 Gauss order). The stress is linear through a thin shell, so
    each surface (zeta = +-1) is the layer mean extrapolated by sqrt(3). Checked on the simply supported plate
    (bench_shells S7) against the exact bending stress."""
    from .model import nodal_average, von_mises
    i = txt.find("stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz)")
    rows = {}
    for line in txt[i:].splitlines()[2:]:
        v = line.split()[:8]           # each row ends in the expanded element's name (_shell_0000000001)
        if len(v) != 8 or not v[0].isdigit():
            if rows:
                break
            continue
        e, ip = int(v[0]), int(v[1])
        sx, sy, sz, sxy, sxz, syz = (float(x) for x in v[2:])
        rows.setdefault(e, {})[ip] = [sx, sy, sz, sxy, syz, sxz]
    top, bot = [], []
    eid = 1
    for g in m.shells:
        c = np.asarray(g["conn"], int)
        nip = 8                              # C3D8I (S4) and C3D20R (S8R, S6 -> C3D15) all have 2 x 2 x 2 points
        if c.shape[1] == 3:
            nip = None                       # wedges (S3, S6): not taken (other point layout)
        for _ in range(len(c)):
            d = rows.get(eid, {})
            eid += 1
            if nip != 8 or len(d) < 8:
                top.append(np.nan)
                bot.append(np.nan)
                continue
            lo = np.mean([d[k] for k in (1, 2, 3, 4)], axis=0)
            hi = np.mean([d[k] for k in (5, 6, 7, 8)], axis=0)
            mid, half = (lo + hi) / 2, (hi - lo) / 2 * math.sqrt(3)
            top.append(float(von_mises(mid + half)))
            bot.append(float(von_mises(mid - half)))
    conns = [g["conn"] for g in m.shells]
    n = len(m.nodes)
    return nodal_average(n, conns, top), nodal_average(n, conns, bot)


def run(m: ShellModel, workdir) -> ShellResult:
    os.makedirs(workdir, exist_ok=True)
    held = write_inp(m, os.path.join(workdir, "job.inp"))
    ok, log, where = run_ccx("job", cwd=workdir)
    if not ok:
        tail = "\n".join(l for l in log.splitlines() if "ERROR" in l)[-2000:]
        raise RuntimeError("CalculiX failed:\n" + (tail or log[-2000:]))
    n = len(m.nodes)
    d = parse_dat(os.path.join(workdir, "job.dat"), write_inp.n_all, held=held)
    if "disp" in d:
        d["disp"] = d["disp"][:n]                    # the model's own nodes (mid-side nodes are CalculiX's)
    txt = open(os.path.join(workdir, "job.dat"), encoding="latin-1").read()
    el = sorted({SHELL_EL[(np.asarray(g["conn"]).shape[1] * (2 if write_inp.quad else 1),
                           2 if write_inp.quad else m.order)] for g in m.shells} |
                ({"B31/B32R"} if m.beams else set()))
    r = ShellResult(solver="CalculiX " + "/".join(el))
    if write_inp.dropped:
        r.extra["note"] = (f"{write_inp.dropped} nodes: held rotations without held translations are not written "
                           "for CalculiX (its expanded shells take them from the held translations)")
    if m.analysis == "static":
        u = np.zeros((n, 6))
        u[:, :3] = d["disp"]
        r.disp = u
        # not taken: ccx's RF of expanded shells misses part of the reaction (9.38 of 10 N on the uniformly loaded
        # plate whose deflection is exact to 0.1 %); the total is checked against the applied loads instead
        r.reaction = None
        if m.shells:
            r.vm_top, r.vm_bot = shell_surface_vm(txt, m)
    elif m.analysis == "frequency":
        r.freqs = d["freqs"]
        r.modes = parse_modes(txt, write_inp.n_all, len(r.freqs))[:, :n]
    else:
        i = txt.find("B U C K L I N G   F A C T O R   O U T P U T")
        fac = []
        for line in txt[i:].splitlines()[1:]:
            v = re.findall(_NUM, line)
            if len(v) == 2 and v[0].isdigit():
                fac.append(float(v[1]))
            elif fac:
                break                 # the table ends at the first other line (parse_dat ran into the mode tables)
        r.factors = np.array(fac)
        # the movement printed before the table of factors is the static one under the load itself, not a mode (until
        # 2026-12-28 it was shown as the first mode and every mode as the next one)
        r.modes = parse_modes(txt[max(i, 0):], write_inp.n_all, len(r.factors))[:, :n]
    return r


if __name__ == "__main__":
    mdl = ShellModel.from_json(sys.argv[1])
    save_result(run(mdl, os.path.dirname(os.path.abspath(sys.argv[2]))), sys.argv[2])
