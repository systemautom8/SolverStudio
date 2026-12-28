"""CalculiX on hexahedral meshes: 20-node bricks (C3D20 / DC3D20) built from the mesher's 27-node bricks.

The 20 nodes (corners + mid-edges) are picked by their reference coordinates (mesh.hex_ref), so no node-order
convention is assumed. Surface loads are applied as consistent nodal loads integrated with the 8-node serendipity
shape functions of the brick faces (3 x 3 Gauss), which is what the element itself uses. Face-centre and
body-centre nodes of the 27-node mesh get interpolated values so every mesh node has a result.
Study types: static, frequency, thermal (temperatures and heat power; no convection).
"""
from __future__ import annotations

import os
import re

import numpy as np

from .model import mm_units

# Abaqus / CalculiX C3D20 reference positions, in element node order
_REF20 = np.array([[-1, -1, -1], [1, -1, -1], [1, 1, -1], [-1, 1, -1], [-1, -1, 1], [1, -1, 1], [1, 1, 1], [-1, 1, 1],
                   [0, -1, -1], [1, 0, -1], [0, 1, -1], [-1, 0, -1], [0, -1, 1], [1, 0, 1], [0, 1, 1], [-1, 0, 1],
                   [-1, -1, 0], [1, -1, 0], [1, 1, 0], [-1, 1, 0]], float)
_REF8 = np.array([[-1, -1], [1, -1], [1, 1], [-1, 1], [0, -1], [1, 0], [0, 1], [-1, 0]], float)
_G3 = [(-np.sqrt(0.6), 5 / 9), (0.0, 8 / 9), (np.sqrt(0.6), 5 / 9)]


def _pick(ref, wanted):
    out = []
    for w in wanted:
        d = np.abs(ref - w).sum(axis=1)
        k = int(np.argmin(d))
        if d[k] > 1e-9:
            raise SystemExit("hex mesh: reference node not found")
        out.append(k)
    return np.array(out)


def n20(p):
    """Serendipity shape functions of the 20-node brick at reference point p -> (20,)."""
    x, y, z = p
    N = np.zeros(20)
    for a, (xi, yi, zi) in enumerate(_REF20):
        if a < 8:
            N[a] = 0.125 * (1 + x * xi) * (1 + y * yi) * (1 + z * zi) * (x * xi + y * yi + z * zi - 2)
        elif xi == 0:
            N[a] = 0.25 * (1 - x * x) * (1 + y * yi) * (1 + z * zi)
        elif yi == 0:
            N[a] = 0.25 * (1 + x * xi) * (1 - y * y) * (1 + z * zi)
        else:
            N[a] = 0.25 * (1 + x * xi) * (1 + y * yi) * (1 - z * z)
    return N


def _n8(x, y):
    """Serendipity shape functions and derivatives of the 8-node quadrilateral -> (8,), (8, 2)."""
    N, d = np.zeros(8), np.zeros((8, 2))
    for a, (xi, yi) in enumerate(_REF8):
        if a < 4:
            N[a] = 0.25 * (1 + x * xi) * (1 + y * yi) * (x * xi + y * yi - 1)
            d[a] = (0.25 * xi * (1 + y * yi) * (2 * x * xi + y * yi), 0.25 * yi * (1 + x * xi) * (x * xi + 2 * y * yi))
        elif xi == 0:
            N[a] = 0.5 * (1 - x * x) * (1 + y * yi)
            d[a] = (-x * (1 + y * yi), 0.5 * yi * (1 - x * x))
        else:
            N[a] = 0.5 * (1 + x * xi) * (1 - y * y)
            d[a] = (0.5 * xi * (1 - y * y), -y * (1 + x * xi))
    return N, d


def body_load_nodal(X20, rho, g):
    """Consistent nodal forces of a body force rho g on 20-node bricks (3 x 3 x 3 Gauss on the 20-node geometry, as
    the element integrates): (K, 20, 3)."""
    h = 1e-6
    out = np.zeros(X20.shape[:2] + (3,))
    for gx, wx in _G3:
        for gy, wy in _G3:
            for gz, wz in _G3:
                p = np.array([gx, gy, gz])
                N = n20(p)
                dN = np.stack([(n20(p + h * e) - n20(p - h * e)) / (2 * h) for e in np.eye(3)], axis=1)   # (20, 3)
                J = np.einsum("kai,aj->kij", X20, dN)
                det = np.abs(np.linalg.det(J))
                out += (wx * wy * wz * det)[:, None, None] * N[None, :, None] * (rho * g)[None, None, :]
    return out


def capacity(X20, H, n, rc):
    """Function(dT) -> J taken up by each of n nodes when their temperatures rise by dT: int rho c N_i (sum N_j dT_j) dV
    over 20-node bricks (3 x 3 x 3 Gauss, as the element). H (K, 20): node numbers from 0, X20 (K, 20, 3)."""
    h = 1e-6
    N, dV = [], []
    for gx, wx in _G3:
        for gy, wy in _G3:
            for gz, wz in _G3:
                p = np.array([gx, gy, gz])
                N.append(n20(p))
                dN = np.stack([(n20(p + h * e) - n20(p - h * e)) / (2 * h) for e in np.eye(3)], axis=1)
                dV.append(wx * wy * wz * np.abs(np.linalg.det(np.einsum("kai,aj->kij", X20, dN))) * rc)
    N, dV = np.array(N), np.array(dV).T                                # (27, 20), (K, 27)

    def stored(dT):
        out = np.zeros(n)
        np.add.at(out, H, np.einsum("kq,qa->ka", dV * (dT[H] @ N.T), N))
        return out
    return stored


def face_integrals(mesh, faces):
    """For the boundary quads of `faces`: 8-node connectivity (K, 8), per-node area weights (K, 8) and per-node
    integrals of N * outward-area-vector (K, 8, 3). Sum of the weights = face area."""
    q8 = mesh.face_quads(faces)[:, _pick(np.c_[mesh.quad_ref, np.zeros(9)], np.c_[_REF8, np.zeros(8)])]
    X = mesh.nodes[q8]                                     # (K, 8, 3)
    w = np.zeros((len(q8), 8))
    nv = np.zeros((len(q8), 8, 3))
    for gx, wx in _G3:
        for gy, wy in _G3:
            N, d = _n8(gx, gy)
            t1 = np.einsum("kia,i->ka", X, d[:, 0])
            t2 = np.einsum("kia,i->ka", X, d[:, 1])
            n = np.cross(t1, t2)                           # area vector (orientation fixed below)
            jac = np.linalg.norm(n, axis=1)
            w += wx * wy * jac[:, None] * N[None, :]
            nv += wx * wy * n[:, None, :] * N[None, :, None]
    # outward orientation: away from the centroid of the brick that owns the face
    cen = mesh.nodes[mesh.hexes[:, :8]].mean(axis=1)
    key = {}
    for e, h in enumerate(mesh.hexes):
        for nd in h[:8]:
            key.setdefault(int(nd), []).append(e)
    for k, q in enumerate(q8):
        own = set(key[int(q[0])])
        for nd in q[1:4]:
            own &= set(key[int(nd)])
        e = next(iter(own))
        if np.dot(nv[k].sum(0), X[k, :4].mean(0) - cen[e]) < 0:
            nv[k] *= -1
    return q8, w, nv


def run(st, mesh, out):
    P = mesh.nodes
    i20 = _pick(mesh.hex_ref, _REF20)
    H20 = mesh.hexes[:, i20]
    used = np.unique(H20)
    cid = -np.ones(len(P), np.int64)
    cid[used] = np.arange(len(used)) + 1                   # CalculiX node ids (1-based) of the 20-node set
    E, nu, rho = mm_units(st.material)
    thermal = st.type == "thermal"
    L = ["*HEADING", "SolverStudio hex", "*NODE, NSET=NALL"]
    L += [f"{cid[i]}, {P[i, 0]:.12e}, {P[i, 1]:.12e}, {P[i, 2]:.12e}" for i in used]
    L.append(f"*ELEMENT, TYPE={'DC3D20' if thermal else 'C3D20'}, ELSET=EALL")
    for k, h in enumerate(H20):
        ids = [str(int(cid[x])) for x in h]
        L.append(f"{k + 1}, " + ", ".join(ids[:15]) + ",")
        L.append(", ".join(ids[15:]))
    L += ["*MATERIAL, NAME=M1"]
    L += ["*CONDUCTIVITY", f"{st.conductivity * 1e-3:.9e}"] if thermal else \
        ["*ELASTIC", f"{E:.9e}, {nu:.9e}", "*DENSITY", f"{rho:.9e}"]
    if thermal and st.transient:
        # as run_calculix: heat in W, conductivity W/(mm K), so rho c in J/(mm^3 K) -> cp x 1e3 with rho in t/mm^3
        L += ["*DENSITY", f"{st.material['density'] * 1e-12:.9e}", "*SPECIFIC HEAT", f"{st.cp * 1e3:.9e}"]
    L += ["*SOLID SECTION, ELSET=EALL, MATERIAL=M1"]

    def nset(name, ids):
        L.append(f"*NSET, NSET={name}")
        ids = [int(cid[i]) for i in ids if cid[i] > 0]
        for k in range(0, len(ids), 12):
            L.append(", ".join(str(i) for i in ids[k:k + 12]))
    bc, loads, prints, tail = [], [], [], []
    held = np.zeros((len(P), 3), bool)
    if thermal:
        from . import run_calculix as rc
        rc.HELD_HEAT.clear()
        rc.HELD_FILM.clear()
        rc.HELD_CAP.clear()
        # the nodes whose heat each held face reports: one on the edge of two held faces counts once (run_calculix)
        own, seen = {}, np.zeros(len(P), bool)
        for i, ld in reversed(list(enumerate(st.loads))):
            if ld.kind == "temperature":
                ids = mesh.face_all_nodes(ld.faces)
                own[i] = ids[~seen[ids] & (cid[ids] > 0)]
                seen[ids] = True
        sets = []
        fl = np.zeros(len(P))
        for i, ld in enumerate(st.loads):
            if ld.kind == "temperature":
                nset(f"T{i}", mesh.face_all_nodes(ld.faces))
                bc.append(f"T{i}, 11, 11, {ld.value:.9e}")
                if len(own[i]):
                    nset(f"Q{i}", own[i])
                    sets.append(f"Q{i}")
            elif ld.kind == "heat_flux":
                q8, w, _ = face_integrals(mesh, ld.faces)
                np.add.at(fl, q8, ld.value / w.sum() * w)
            else:
                raise SystemExit("Hex meshes: convection is not supported (use temperatures / heat power, or tetrahedra)")
        # CalculiX's RFL leaves out what is applied directly on a held node, and in a transient run what the held nodes'
        # share of the bricks takes up (as on tetrahedra: run_calculix.write_inp; 2026-12-24)
        for i, ids in own.items():
            rc.HELD_HEAT[f"Q{i}"] = float(fl[ids].sum())
        if st.transient and own:
            e = seen[H20].any(axis=1)
            rc.HELD_CAP.update(sets={f"Q{i}": cid[ids] - 1 for i, ids in own.items()},
                               stored=capacity(P[H20[e]], cid[H20[e]] - 1, len(used),
                                               st.material["density"] * st.cp * 1e-9),
                               dt=st.t_end / max(int(st.n_steps), 1), t_init=st.t_init)
        if np.abs(fl).sum() > 0:
            loads.append("*CFLUX")
            loads += [f"{cid[n]}, 11, {fl[n]:.12e}" for n in np.nonzero(fl)[0]]
        step = ["*STEP", "*HEAT TRANSFER, STEADY STATE", "1., 1."]
        fq = ""
        if st.transient:                       # (found 2026-12-13: a transient study on bricks was solved steady)
            if getattr(st, "phase_change", False):
                raise SystemExit("Hex meshes: melting / solidification is not available (use tetrahedra)")
            nst = max(int(st.n_steps), 1)
            L += ["*INITIAL CONDITIONS, TYPE=TEMPERATURE", f"NALL, {st.t_init:.9e}"]
            step = [f"*STEP, INC={nst + 10}", "*HEAT TRANSFER, DIRECT", f"{st.t_end / nst:.9e}, {st.t_end:.9e}"]
            fq = f", FREQUENCY={max(nst // 60, 1)}"     # only the frames kept, and the last (as run_calculix)
        prints = [f"*NODE PRINT, NSET=NALL{fq}", "NT"] + sum(([f"*NODE PRINT, NSET={s_}, TOTALS=ONLY{fq}", "RFL"]
                                                              for s_ in sets), [])
        if st.transient and nst // 60 > 1:                  # the last increment as a step of its own (run_calculix)
            dt = st.t_end / nst
            step[2] = f"{dt:.9e}, {st.t_end - dt:.9e}"
            tail = ["*END STEP", "*STEP, INC=10", "*HEAT TRANSFER, DIRECT", f"{dt:.9e}, {dt:.9e}"] + prints
    else:
        for i, fx in enumerate(st.fixtures):
            ids = mesh.face_all_nodes(fx.faces)
            nset(f"F{i}", ids)
            if fx.kind == "fixed":
                bc.append(f"F{i}, 1, 3")
                held[ids] = True
            else:
                if fx.kind == "roller":
                    from .common import roller_axis
                    ax = roller_axis(mesh, fx.faces)
                else:
                    ax = "xyz".index(fx.kind[-1])
                bc.append(f"F{i}, {ax + 1}, {ax + 1}")
                held[ids, ax] = True
        if st.fixtures:
            nset("FALL", np.unique(np.concatenate([mesh.face_all_nodes(fx.faces) for fx in st.fixtures])))
        nf = np.zeros((len(P), 3))
        fg = np.zeros((len(P), 3))                        # consistent nodal self-weight (for the reaction only)
        dl = []
        for ld in st.loads:
            if ld.kind == "gravity":
                d = np.asarray(ld.direction, float)
                d = d / np.linalg.norm(d)
                dl.append(f"EALL, GRAV, {ld.value * 1000.0:.9e}, {d[0]:.9e}, {d[1]:.9e}, {d[2]:.9e}")
                np.add.at(fg, H20, body_load_nodal(P[H20], rho, d * ld.value * 1000.0))
                continue
            q8, w, nv = face_integrals(mesh, ld.faces)
            if ld.kind == "force":
                d = np.asarray(ld.direction, float)
                tr = d / np.linalg.norm(d) * ld.value / w.sum()
                np.add.at(nf, q8, w[:, :, None] * tr[None, None, :])
            elif ld.kind == "pressure":
                np.add.at(nf, q8, -ld.value * nv)          # pressure pushes into the face
            else:
                raise SystemExit(f"Hex meshes: load {ld.kind} is not supported")
        if dl:
            loads += ["*DLOAD"] + dl
        if np.abs(nf).sum() > 0:
            loads.append("*CLOAD")
            for n in np.nonzero(np.abs(nf).sum(1))[0]:
                for c in range(3):
                    if nf[n, c] != 0:
                        loads.append(f"{cid[n]}, {c + 1}, {nf[n, c]:.12e}")
        if st.type == "static":
            step = ["*STEP", "*STATIC"]
            prints = ["*NODE PRINT, NSET=NALL", "U"] + (["*NODE PRINT, NSET=FALL", "RF"] if st.fixtures else [])
        elif st.type == "frequency":
            step = ["*STEP", "*FREQUENCY", f"{int(st.n_modes)}"]
            prints = ["*NODE FILE", "U"]
            loads = []
        else:
            raise SystemExit(f"Hex meshes: study type {st.type} is not available in CalculiX")
    L += (["*BOUNDARY"] + bc if bc else []) + step + loads + prints + tail + ["*END STEP"]
    with open("job.inp", "w", encoding="ascii") as fh:
        fh.write("\n".join(L) + "\n")
    from .run_calculix import run_ccx
    ok, log, _where = run_ccx("job")                   # Windows solver pack's ccx, else WSL's
    if not ok or "*ERROR" in log:
        err = [l for l in log.splitlines() if "ERROR" in l][:10]
        raise SystemExit("CalculiX failed:\n" + "\n".join(err or log.splitlines()[-15:]))
    from .run_calculix import parse_dat, parse_frd_modes
    nmax = len(used)
    hm = np.zeros((nmax, 3), bool)
    hm[cid[used] - 1] = held[used]
    res = parse_dat("job.dat", nmax, hm)
    if not thermal and st.type == "static" and "reaction" in res:
        # CalculiX's RF at a held dof is the internal force only: loads lumped onto held nodes (self-weight, a face
        # load meeting a fixed edge) reach the support without appearing in RF (as run_calculix._load_on_held;
        # found 2026-12-13: -0.42 % under gravity on the X1 beam)
        corr = ((nf + fg) * held).sum(axis=0)
        res["reaction"] = np.asarray(res["reaction"], float) - corr
    ver = re.search(r"Version\s+(\S+)", log)
    result = {"solver": f"CalculiX C3D20 ({ver.group(1) if ver else '2.x'})", "nodes": P}
    # the 7 extra nodes of each 27-node brick: serendipity interpolation from its 20 nodes
    extra = [k for k in range(27) if k not in set(i20)]
    Nex = np.array([n20(mesh.hex_ref[k]) for k in extra])                 # (7, 20)

    def full(vals20):
        v = np.asarray(vals20)
        outv = np.zeros((len(P),) + v.shape[1:])
        outv[used] = v[cid[used] - 1]
        ev = np.einsum("xa,ma...->mx...", Nex, outv[H20])
        outv[mesh.hexes[:, extra]] = ev
        return outv
    if "disp" in res:
        result["disp"] = full(res["disp"])
    if "temp" in res:
        result["temp"] = full(res["temp"])
    if thermal and st.transient:
        from .run_calculix import parse_dat_temp_history
        fr, tm = parse_dat_temp_history("job.dat", nmax)
        if not len(tm):
            raise SystemExit("CalculiX wrote no temperature history")
        nst = max(int(st.n_steps), 1)
        inc = np.rint(tm / (st.t_end / nst)).astype(int)          # (by the printed times, as run_calculix)
        keep = [i for i in range(len(tm)) if inc[i] % max(nst // 60, 1) == 0 or i == len(tm) - 1]
        result["frames"] = np.vstack([np.full((1, len(P)), st.t_init)] + [full(fr[i])[None] for i in keep])
        result["times"] = np.concatenate([[0.0], tm[keep]])
        result["temp"] = full(fr[-1])
    for k in ("reaction", "heat", "freqs"):
        if k in res:
            result[k] = res[k]
    if st.type == "frequency" and os.path.exists("job.frd"):
        # the .frd numbers nodes as in the input deck (1 .. nmax)
        modes = parse_frd_modes("job.frd", nmax)
        if modes:
            result["modes"] = np.array([full(mm) for mm in modes])
    np.savez_compressed(out, **result)
