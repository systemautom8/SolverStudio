"""Thermo-elastic-plastic stage of the Manufacturing study (welding and additive manufacturing): residual stress and
distortion from the temperature history of the thermal stage. Two independent chains:
  scikit-fem thermal -> scikit-fem J2 (mech_skfem.py)          result "scikit-fem"
  FEniCSx thermal    -> CalculiX *PLASTIC (mech_calculix.py)   result "FEniCSx + CalculiX"
Units: mm, N, MPa, degC. Properties per body. The yield strength and the hardening slope fall with temperature where a
published table is known (hot.py); stiffness and expansion stay at the material's own values.

Hardening and melting, changed on 2026-12-25 after the first comparison with a measured residual stress: a 316L bar held at
both ends and heated four times to 1125, 932, 685 and 473 degC (L. Depradeux, thesis INSA Lyon 2004, in code_aster
V7.22.140) keeps 303, 316, 325 and 327 MPa. The model used until then - room-temperature strength up to melting, isotropic
hardening that nothing ever wiped out - gives 370, 430, 466 and 482 MPa (+22 to +47 %: every heating adds its plastic
strain to the strength). With the hot strength table, kinematic hardening (the yield surface moves, it does not grow) and
the hardening wiped out where the metal was fully annealed or molten: 308, 311, 312 and 314 MPa (within 4 %).
tests/bench_manufacturing_ref.py R4.
"""
from __future__ import annotations

import copy
import json
import os
import subprocess
import sys

import numpy as np

ELASTIC_SY = 1e30            # a material without a yield strength stays elastic


def element_mech(st, mesh):
    """Per element: E (MPa), nu, alpha (1/K), yield sy (MPa), hardening H (MPa) of its body's material at room
    temperature; hot_id: which table of `hot` scales the last two with temperature (-1 none); T_ann: the temperature (degC)
    from which its hardening is wiped out (inf: never)."""
    from . import hot as _hot
    from ...core import materials as cm
    from ..structural.model import element_materials, body_material, plastic_params
    em = element_materials(st, mesh)
    tb = np.asarray(mesh.tet_body)
    sy = np.full(len(tb), ELASTIC_SY)
    H = np.zeros(len(tb))
    hid, T_ann, tabs = -np.ones(len(tb), int), np.full(len(tb), np.inf), []
    for b in np.unique(tb):
        m = body_material(st, int(b))
        sol = (cm.melting(m) or {}).get("solidus")
        an = _hot.anneal(m, sol)
        if an:
            T_ann[tb == b] = an[0]
        if _hot.curve(m):
            t = _hot.table(m, sol)
            if t not in tabs:
                tabs.append(t)
            hid[tb == b] = tabs.index(t)
        s2 = copy.deepcopy(st)
        s2.material = m
        s2.yield_mpa = 0.0 if m is not st.material else st.yield_mpa
        E = float(m["E"]) * 1000.0
        y, _et, h = plastic_params(s2, E) if float(m.get("yield_mpa") or 0) > 0 or s2.yield_mpa else (0.0, 0.0, 0.0)
        if y > 0:
            sy[tb == b], H[tb == b] = y, h
    return dict(E=em["E"], nu=em["nu"], alpha=em["alpha"], sy=sy, H=H, hot=tabs, hot_id=hid, T_ann=T_ann)


def starts_again(tets, frames, times, t_on, T_ann):
    """Per element the load step after which it starts again free of stress and hardening: the last one that ends with
    the element (the mean of its corners) at or above T_ann, if it is cooler later; 0 = never. An element laid during the
    process counts from its birth on (the birth itself is stress-free already)."""
    frames, times = np.asarray(frames, float), np.asarray(times, float)
    out = np.zeros(len(tets), np.int64)
    T_ann = np.broadcast_to(np.asarray(T_ann, float), (len(tets),))
    if len(frames) < 3 or not np.isfinite(T_ann).any():
        return out
    c = np.asarray(tets)[:, :4]
    birth = np.searchsorted(times, np.asarray(t_on, float) + 1e-12, side="right")      # the step it is laid in
    birth = np.where(np.asarray(t_on, float) < 0, 0, birth)
    for k in range(1, len(frames)):                     # (frame by frame: all at once would take K x elements x 4)
        hot_ = frames[k][c].mean(axis=1) >= T_ann
        out[hot_ & (k > birth)] = k
    out[out == len(frames) - 1] = 0                     # still hot at the end: nothing is loaded after it
    return out


HOLDS = ("fixed", "fix_x", "fix_y", "fix_z", "roller")      # the fixtures this stage takes


def held_faces(st, mesh) -> list:
    """The study's fixtures as both solvers take them: [(kind, faces)] with kind fixed / fix_x / fix_y / fix_z. A roller
    holds the direction normal to its flat face. What cannot be held as asked is refused by name: until 2026-12-25 a
    roller was left out without a word (the validation inventory found it; tests/check_review_1224_mfg.py M15)."""
    from ..structural.common import roller_axis
    from ..structural.model import FIXTURES
    out = []
    for f in st.fixtures:
        label = FIXTURES.get(f.kind, f.kind)
        name = f.name or label
        if f.kind not in HOLDS:
            raise ValueError(f"Fixture '{name}' ({label}): the residual stress solvers of this study do not take it. "
                             "Use Fixed, Roller/Slider or Fixed X / Y / Z.")
        kind = f.kind
        if kind == "roller":
            ax = roller_axis(mesh, f.faces, strict=False)
            if ax is None:
                raise ValueError(f"Roller/Slider '{name}': the solvers take a roller on a flat face normal to X, Y or Z "
                                 "only - pick flat faces, or use Fixed X / Y / Z.")
            kind = ("fix_x", "fix_y", "fix_z")[ax]
        out.append((kind, f.faces))
    return out


def loose(st, mesh) -> list:
    """What the fixtures leave free to move, one plain sentence per group of joined parts ([] = held). Six rigid motions
    (three slides, three turns) against the directions held on the fixtures' faces: a motion that moves no held point in a
    held direction is free. (Found 2026-12-25: one Fixed Z face counted as held - the matrix is singular then, and the run
    fails after the thermal stage or gives a displacement that means nothing.) Works on the window's display mesh too."""
    fb = np.asarray(mesh.face_body)
    group = {int(b): int(b) for b in mesh.bodies}

    def root(b):
        while group[b] != b:
            b = group[b]
        return b
    for _f, a, b in np.asarray(getattr(mesh, "interfaces", np.zeros((0, 3), int))).reshape(-1, 3):
        group[root(int(a))] = root(int(b))                              # parts that touch are joined
    names = dict(zip((int(b) for b in mesh.bodies), mesh.body_names))
    held, out = held_faces(st, mesh), []
    X = np.asarray(mesh.nodes, float)
    for g in sorted({root(b) for b in group}):
        bodies = [b for b in group if root(b) == g]
        mine = {int(f) for f, b in fb if int(b) in bodies}
        pts = X[mesh.face_nodes(mine)] if mine else X
        mid, size = pts.mean(0), max(float(np.ptp(pts, axis=0).max()), 1e-12)
        rows = [np.zeros((1, 6))]
        for kind, faces in held:
            on = [int(f) for f in faces if int(f) in mine]
            r = (X[mesh.face_nodes(on)] - mid) / size if on else np.zeros((0, 3))
            for ax in {"fixed": (0, 1, 2), "fix_x": (0,), "fix_y": (1,), "fix_z": (2,)}[kind]:
                e = np.eye(3)[ax]                                       # motion s + w x r: its part along e
                rows.append(np.hstack([np.tile(e, (len(r), 1)), np.cross(r, e)]))
        _u, sv, Vt = np.linalg.svd(np.vstack(rows))
        sv = np.r_[sv, np.zeros(6 - len(sv))]
        free = Vt[sv <= 1e-6 * max(float(sv[0]), 1e-300)]
        if not len(free):
            continue
        turn = free[:, 3:]                                              # which slides and turns are in the free motions
        _u, st_, V = np.linalg.svd(turn.T, full_matrices=True)
        rank = int((st_ > 1e-6).sum())
        slide = V[rank:] @ free                                         # combinations without a turn
        words = [f"slide along {'XYZ'[i]}" for i in range(3) if len(slide) and np.linalg.norm(slide[:, i]) > 0.5]
        Q = np.linalg.svd(turn.T, full_matrices=False)[0][:, :rank]
        about = ["XYZ"[i] for i in range(3) if rank and np.linalg.norm(Q[i]) > 1 - 1e-6]
        words += [f"turn about {a}" for a in about] or (["turn"] if rank else [])
        who = "The part" if len(group) == 1 else " + ".join(f"'{names[b]}'" for b in bodies)
        one = len(bodies) == 1
        why = "no fixture is on " + ("it" if one else "them") if len(free) == 6 else \
            f"{'it' if one else 'they'} can still {', '.join(words)}"
        out.append(f"{who} {'is' if one else 'are'} not held: {why}. Residual stress needs a part that cannot move as a whole - "
                   "add Fixed, Roller/Slider or Fixed X / Y / Z (Fixtures).")
    return out


def prepare(st, mesh, frames, times, t_on, workdir, T_ref=None, mat=None):
    """Write the mechanical job (frames: (K, N) temperatures at `times`, frame 0 = the start)."""
    from ..structural.common import face_node_ids, face_corner_tris
    os.makedirs(workdir, exist_ok=True)
    mat = dict(mat or element_mech(st, mesh))
    tabs = [t for t in mat.pop("hot", None) or []]
    npz = os.path.abspath(os.path.join(workdir, "mfg_mech.npz"))
    k_re = starts_again(mesh.tets, frames, times, t_on, mat.pop("T_ann", np.inf))
    np.savez(npz, X=mesh.nodes, tets=mesh.tets, frames=np.asarray(frames, float), times=np.asarray(times, float),
             t_on=np.asarray(t_on, float), k_re=k_re, **{k: np.asarray(v, float) for k, v in mat.items()})
    held = held_faces(st, mesh)
    fx = [{"kind": kind, "nodes": [int(i) for i in face_node_ids(mesh, faces)]} for kind, faces in held]
    if np.asarray(mesh.tets).shape[1] == 4:
        # 4-node mesh: scikit-fem's P2 field has dofs on the edges too - it holds those of the fixture's triangles
        # (review 2026-12-24: only the corners were held)
        for d, (_kind, faces) in zip(fx, held):
            d["tris"] = [[int(i) for i in t] for t in face_corner_tris(mesh, faces)]
    job = {"npz": npz, "out": os.path.abspath(os.path.join(workdir, "mfg_mech_out.npz")), "fixtures": fx, "hot": tabs,
           "T_ref": float(st.t_init if T_ref is None else T_ref)}
    jp = os.path.join(workdir, "mfg_mech.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(job, fh)
    return jp


def run(name, jp, workdir, log=None):
    """name: 'scikit-fem' or 'CalculiX' -> result dict (disp, frames, vm, peeq, stress)."""
    from ...core import runctl
    jp = os.path.abspath(jp)
    workdir = os.path.abspath(workdir)
    job = json.load(open(jp, encoding="utf-8"))
    if name == "scikit-fem":
        here = os.path.dirname(os.path.abspath(__file__))
        root = os.path.dirname(os.path.dirname(os.path.dirname(here)))
        flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
        if os.path.exists(job["out"]):
            os.remove(job["out"])
        p = runctl.run([sys.executable, "-u", "-m", "solverstudio.modules.manufacturing.mech_skfem", jp],
                       capture_output=True, text=True, cwd=workdir, creationflags=flags,
                       env={**os.environ, "PYTHONPATH": root})
        txt = (p.stdout or "") + (p.stderr or "")
        with open(os.path.join(workdir, "mech_scikit-fem.log"), "w", encoding="utf-8", errors="replace") as fh:
            fh.write(txt)
        if log:
            log(txt[-1500:])
        if p.returncode != 0 or not os.path.exists(job["out"]):
            raise RuntimeError("scikit-fem (thermo-plastic) failed:\n" + "\n".join(txt.strip().splitlines()[-12:]))
        z = np.load(job["out"])
        return {k: z[k] for k in z.files}
    if name == "CalculiX":
        from .mech_calculix import solve
        return solve(job, os.path.join(workdir, "ccx"))
    raise ValueError(f"unknown thermo-plastic solver {name}")


# ---------------------------------------------------------------------------------------------- exact (uniaxial)
def uniaxial_constrained(E, alpha, sy, H, dT_path, n_sub=2000, hot=None, T_ref=20.0, again=(), full=False):
    """Axial stress of a bar held at both ends (free sideways: uniaxial stress) whose uniform temperature follows the
    piecewise-linear path dT_path (temperature changes from T_ref), elastic - linear kinematic hardening (yield when
    |sigma - X| = sy, dX = H dep). The total strain is zero, so  sigma = -E (alpha (dT - dT_0) + ep);  with constant sy and
    H the return mapping of this 1-D model is exact for piecewise-linear loading; with a strength that depends on
    temperature (hot = dict(T, k[, kh]): sy k(T), H kh(T)) it converges with n_sub. again: the points of the path after
    which the bar starts again free of stress and hardening. Returns the stress after every point of the path; full=True:
    (stresses, sums of |dep|)."""
    ep, eq, X, d0, out, pe = 0.0, 0.0, 0.0, 0.0, [], []
    k = (lambda d: np.interp(T_ref + d, hot["T"], hot["k"])) if hot else (lambda d: 1.0)
    kh = (lambda d: np.interp(T_ref + d, hot["T"], hot.get("kh") or hot["k"])) if hot else (lambda d: 1.0)
    prev = dT_path[0]
    for i, dT in enumerate(dT_path[1:], 1):
        for s in np.linspace(prev, dT, n_sub + 1)[1:]:
            rel = -E * (alpha * (s - d0) + ep) - X
            f = abs(rel) - sy * k(s)
            if f > 0:
                h = H * kh(s)
                d = f / (E + h)
                ep += np.sign(rel) * d
                X += np.sign(rel) * h * d
                eq += d
        out.append(-E * (alpha * (dT - d0) + ep))
        pe.append(eq)
        if i in again:
            ep, eq, X, d0 = 0.0, 0.0, 0.0, dT
        prev = dT
    return (out, pe) if full else out
