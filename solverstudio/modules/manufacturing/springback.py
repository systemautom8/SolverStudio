"""Sheet-forming springback (Manufacturing study, process 4 of close-out C5).

A strip (length L, width b, thickness t) of a wide sheet is bent in pure bending to a bend angle, then released;
outputs: the bending moment under load, the bend radius under load, the bend angle after release, the springback
angle, R_i / R_f and the residual stress through the thickness.

The model (the same in both solvers; sources and the derivation: docs/research_manufacturing.md D1, F11, F12):
  * half the strip by symmetry, x from the middle (x = 0) to the end (x = L / 2), thickness along z (-t/2 .. t/2,
    the bottom face z = -t/2 is the outer, stretched face), a slice of the width along y with u_y = 0 on both cut
    faces: plane strain, i.e. a strip of a WIDE sheet (no anticlastic edge zones);
  * the end section x = L/2 is held in the plane through its middle line C (x = L/2, z = 0) whose normal is turned by
    theta_e = (bend angle) / 2 about y - it may slide in that plane and change its thickness freely, so the bend is
    pure bending without an end zone (the uniform state of a circular arc satisfies this condition exactly);
  * the middle section x = 0 stays one plane x = const (common u_x, free to move: the arc's chord shortens) and
    u_z = 0 on its mid-thickness line (rigid-body position);
  * bent in n_inc equal increments of theta_e; released by removing the end condition (the middle plane then held
    where it is) - the strip springs back elastically.
Solvers (independent: different codes, elements' implementations, finite-strain plasticity algorithms, equation
solvers and constraint handling; they share only the mesh):
  * FEniCSx (springback_fenicsx.py): P2 tetrahedra, the finite-strain J2 of the nonlinear study (fenicsx_nl.FiniteStrainJ2:
    multiplicative, Hencky, exponential map, yield on the true stress), own Newton with the constraints eliminated
    (rotated nodal bases at the end, master-slave on the middle plane), release by ramping the end reactions to zero;
  * CalculiX (springback_calculix.py): C3D10, *PLASTIC with NLGEOM (Simo's multiplicative J2, its own hyperelastic
    law), the end condition a PLANE multiple-point constraint through three auxiliary nodes whose plane is turned by
    *AMPLITUDE curves, the middle plane by *EQUATIONs, release by *EQUATION, REMOVE.
Exact references: springback_exact.py (finite-strain 1-D answer of the same strip; classical closed form).
Units: mm, MPa, N mm; angles in degrees in the outputs.
"""
from __future__ import annotations

import math
import os
import time

import numpy as np

SOLVERS = ("FEniCSx", "CalculiX")
DEFAULTS = {
    "sb_L": 50.0,             # mm, strip length (the reference length of the bent part; R = L / angle)
    "sb_b": 20.0,             # mm, strip width (the moment per unit width times b = the strip's moment)
    "sb_t": 1.0,              # mm, thickness
    "sb_angle": 90.0,         # degrees, bend angle under load (the angle between the two end sections)
    "sb_sy": 0.0,             # MPa, yield stress; 0 = the material's
    "sb_H": 0.0,              # MPa, linear hardening modulus H (true stress = sy + H x plastic log strain); 0 = none
    "sb_nt": 4,               # elements through the thickness (4 on the S1 strip, development run: moment and angles
    #                           within 0.35 % of the exact answer, face residual stresses within 0.6 % of S; S1 uses 6)
    "sb_inc": 40,             # bending increments (FEniCSx; CalculiX takes at least 400 - B4)
    "sb_rel": 10,             # release increments (FEniCSx)
}
FACES = {1: "middle (symmetry) section", 2: "end section", 3: "cut face y-", 4: "cut face y+",
         5: "outer face (stretched)", 6: "inner face (compressed)"}
ASPECT = 2.5                 # element length along the strip / element size through the thickness
CCX_MIN_INC = 400            # CalculiX: plasticity + NLGEOM needs at least 400 increments (B4, commit b50a4ad)
MAX_ELEMENTS = 60000         # tetrahedra of the half strip (~120 k nodes): beyond that the run takes hours here


def element_count(L, t, nt):
    """Tetrahedra of the half-strip mesh (strip_mesh): nx x 1 x nt boxes of 6."""
    nt = max(int(nt), 2)
    nx = max(int(math.ceil((L / 2.0) / (ASPECT * t / nt))), 8) if t > 0 else 0
    return 6 * nx * nt


def settings(c: dict) -> dict:
    out = dict(DEFAULTS)
    out.update({k: v for k, v in (c or {}).items() if k in DEFAULTS and v is not None})
    return out


def params(study) -> dict:
    """Geometry, material and loading of the springback study (mm, MPa, radians)."""
    from . import process as _p
    c = settings(_p.settings(study))
    m = study.material or {}
    E = float(m.get("E", 200.0)) * 1000.0
    nu = float(m.get("nu", 0.3))
    sy = float(c["sb_sy"]) or float(m.get("yield_mpa") or 0.0)
    L, b, t = float(c["sb_L"]), float(c["sb_b"]), float(c["sb_t"])
    th = math.radians(float(c["sb_angle"]))
    return dict(L=L, b=b, t=t, theta=th, theta_e=th / 2.0, kappa0=th / L if L > 0 else 0.0, E=E, nu=nu, sy=sy,
                H=float(c["sb_H"]), nt=int(c["sb_nt"]), inc=int(c["sb_inc"]), rel=int(c["sb_rel"]))


def issues(study) -> list:
    """What stops a springback run (plain words)."""
    p = params(study)
    out = []
    if min(p["L"], p["b"], p["t"]) <= 0:
        out.append("Give the strip's length, width and thickness (Process).")
    elif p["L"] < 4 * p["t"]:
        out.append("The strip must be at least 4 thicknesses long (pure bending of a strip).")
    if not 0 < math.degrees(p["theta"]) <= 150:
        out.append("The bend angle must be between 0 and 150 degrees (Process).")
    elif p["L"] > 0 and p["t"] > 0 and p["L"] / p["theta"] < 2.5 * p["t"]:
        out.append("The bend is too tight for this model: the bend radius (length / angle) must be at least 2.5 "
                   "thicknesses.")
    if p["sy"] <= 0:
        out.append("The material has no yield stress: give it one (Process > Yield stress, or a library metal).")
    if p["E"] <= 0 or not (0.0 <= p["nu"] < 0.5):
        out.append("The material needs a Young's modulus and a Poisson's ratio below 0.5.")
    if p["H"] < 0:
        out.append("The hardening modulus cannot be negative.")
    if not 2 <= p["nt"] <= 16:
        out.append("Elements through the thickness: 2 to 16 (Process).")
    elif p["t"] > 0 and element_count(p["L"], p["t"], p["nt"]) > MAX_ELEMENTS:
        out.append(f"About {element_count(p['L'], p['t'], p['nt']):,} elements - too many (at most {MAX_ELEMENTS:,}): "
                   "fewer elements through the thickness, or a shorter / thicker strip (Process).")
    if not 5 <= p["inc"] <= 2000 or not 1 <= p["rel"] <= 200:
        out.append("Bending increments 5 - 2000, release increments 1 - 200 (Process).")
    return out


def available() -> list:
    """FEniCSx from the Windows solver pack (its Python runs springback_fenicsx.py) and CalculiX (pack or WSL)."""
    out = []
    try:
        from ...core import native
        if native.has("fenicsx") and native.has("gcc"):
            out.append("FEniCSx")
    except Exception:  # noqa: BLE001
        pass
    try:
        from ..structural.run_calculix import available as _ccx
        if _ccx():
            out.append("CalculiX")
    except Exception:  # noqa: BLE001
        pass
    return out


# ------------------------------------------------------------------------------------------------------------ mesh
TET10_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))


def strip_mesh(p) -> dict:
    """Structured mesh of the half strip [0, L/2] x [-w/2, w/2] x [-t/2, t/2]: boxes of nx x 1 x nt cells, each cut
    into 6 tetrahedra along its main diagonal (Kuhn), 10-node (corners, then edges 01 12 20 03 13 23 - CalculiX C3D10
    order); w = the element length along the strip (a slice of the wide sheet). Nodes on the doubled lattice."""
    L2, t = p["L"] / 2.0, p["t"]
    nz = max(int(p["nt"]), 2)
    hz = t / nz
    nx = max(int(math.ceil(L2 / (ASPECT * hz))), 8)
    hx = L2 / nx
    ny = 1
    w = hx
    NI, NJ, NK = 2 * nx + 1, 2 * ny + 1, 2 * nz + 1

    def nid(I, J, K):
        return (I * NJ + J) * NK + K
    I, J, K = np.meshgrid(np.arange(NI), np.arange(NJ), np.arange(NK), indexing="ij")
    X = np.stack([I.ravel() * hx / 2, -w / 2 + J.ravel() * w / (2 * ny), -t / 2 + K.ravel() * hz / 2], 1)
    tets = []
    perms = ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0))
    for i in range(nx):
        for j in range(ny):
            for k in range(nz):
                base = np.array([2 * i, 2 * j, 2 * k])
                for pm in perms:
                    v = [base.copy()]
                    for ax in pm:
                        nv = v[-1].copy()
                        nv[ax] += 2
                        v.append(nv)
                    cor = [nid(*vv) for vv in v]
                    mids = [nid(*((v[a] + v[b]) // 2)) for a, b in TET10_EDGES]
                    tets.append(cor + mids)
    tets = np.asarray(tets, np.int64)
    P = X[tets[:, :4]]
    vol = np.einsum("mi,mi->m", P[:, 1] - P[:, 0], np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 0]))
    neg = vol < 0
    tets[neg] = tets[neg][:, [0, 2, 1, 3, 6, 5, 4, 7, 9, 8]]
    tris, tf = boundary_tris(X, tets, L2, w, t)
    return dict(nodes=X, tets=tets, tris=tris, tri_face=tf, nx=nx, nz=nz, hx=hx, hz=hz, w=w, L2=L2, t=t)


def boundary_tris(X, tets, L2, w, t):
    """Outward corner triangles on the six faces of the box, with their face numbers (FACES)."""
    tol = 1e-9 * max(L2, t)
    planes = ((0, 0.0, 1), (0, L2, 2), (1, -w / 2, 3), (1, w / 2, 4), (2, -t / 2, 5), (2, t / 2, 6))
    tris, tf = [], []
    c = tets[:, :4]
    for a, b, cc, d in ((0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 3, 1), (1, 2, 3, 0)):
        tri = c[:, [a, b, cc]]
        opp = c[:, d]
        P = X[tri]
        for ax, val, fid in planes:
            on = np.all(np.abs(P[:, :, ax] - val) < tol, axis=1)
            if not on.any():
                continue
            tt = tri[on].copy()
            n = np.cross(X[tt[:, 1]] - X[tt[:, 0]], X[tt[:, 2]] - X[tt[:, 0]])
            inward = np.einsum("mi,mi->m", n, X[opp[on]] - X[tt[:, 0]]) > 0
            tt[inward] = tt[inward][:, [0, 2, 1]]
            tris.append(tt)
            tf.append(np.full(len(tt), fid))
    return np.concatenate(tris), np.concatenate(tf)


def node_sets(mesh_d) -> dict:
    """Node index sets of the model (half strip): side (u_y = 0), middle plane, its mid-thickness line (u_z = 0), its
    master node, end section."""
    X = mesh_d["nodes"]
    L2, w, t = mesh_d["L2"], mesh_d["w"], mesh_d["t"]
    tol = 1e-9 * max(L2, t)
    side = np.nonzero(np.abs(np.abs(X[:, 1]) - w / 2) < tol)[0]
    mid = np.nonzero(np.abs(X[:, 0]) < tol)[0]
    zsup = mid[np.abs(X[mid, 2]) < tol]
    end = np.nonzero(np.abs(X[:, 0] - L2) < tol)[0]
    master = int(zsup[np.argmin(X[zsup, 1])])                 # (0, -w/2, 0)
    return dict(side=side, mid=mid, zsup=zsup, end=end, master=master)


def save_mesh(mesh_d, path):
    """The half-strip mesh as a MeshData file (one body 'Strip', faces 1-6)."""
    np.savez_compressed(path, nodes=mesh_d["nodes"], node_ids=np.arange(1, len(mesh_d["nodes"]) + 1),
                        tets=mesh_d["tets"], tet_body=np.ones(len(mesh_d["tets"]), np.int64), tris=mesh_d["tris"],
                        tri_face=mesh_d["tri_face"], face_body=np.array([[f, 1] for f in FACES], np.int64),
                        bodies=np.array([1], np.int64), body_names=np.array(["Strip"]),
                        interfaces=np.zeros((0, 3), np.int64))
    return path


def display_mesh(mesh_d, p, path):
    """The whole strip for the results view: the half mirrored about x = 0 (the symmetry plane), the slice stretched
    to the strip's width b (plane strain: nothing varies across the width), thickness 0..t as the Box geometry.
    Returns (MeshData path, map half node -> display nodes (two columns, -1 = none), mirrored flag per display
    node)."""
    X = mesh_d["nodes"]
    tets = mesh_d["tets"]
    L2, w, t = mesh_d["L2"], mesh_d["w"], mesh_d["t"]
    tol = 1e-9 * max(L2, t)
    n = len(X)
    off = X[:, 0] > tol
    mir_id = np.full(n, -1, np.int64)
    mir_id[off] = n + np.arange(int(off.sum()))
    Xd = np.vstack([X, X[off] * [-1.0, 1.0, 1.0]])
    Xd[:, 1] *= p["b"] / w
    Xd[:, 2] += t / 2.0
    tm = np.where(mir_id[tets] >= 0, mir_id[tets], tets)
    tm = tm[:, [0, 2, 1, 3, 6, 5, 4, 7, 9, 8]]            # mirrored: orientation restored
    td = np.vstack([tets, tm])
    tris, tf = boundary_tris(Xd - [0.0, 0.0, t / 2.0], td, L2, p["b"], t)
    # the mirrored strip has no face at x = 0 (interior) - boundary_tris finds x = 0 triangles of both halves
    keep = tf != 1
    tris, tf = tris[keep], tf[keep]
    # faces of the mirrored end: x = -L/2 (not found by boundary_tris) -> face 2 as well
    for a, b_, cc, d in ((0, 1, 2, 3), (0, 1, 3, 2), (0, 2, 3, 1), (1, 2, 3, 0)):
        tri = td[:, [a, b_, cc]]
        on = np.all(np.abs(Xd[tri][:, :, 0] + L2) < tol, axis=1)
        if on.any():
            tt = tri[on].copy()
            nrm = np.cross(Xd[tt[:, 1]] - Xd[tt[:, 0]], Xd[tt[:, 2]] - Xd[tt[:, 0]])
            inward = np.einsum("mi,mi->m", nrm, Xd[td[on, d]] - Xd[tt[:, 0]]) > 0
            tt[inward] = tt[inward][:, [0, 2, 1]]
            tris = np.vstack([tris, tt])
            tf = np.concatenate([tf, np.full(len(tt), 2)])
    np.savez_compressed(path, nodes=Xd, node_ids=np.arange(1, len(Xd) + 1), tets=td,
                        tet_body=np.ones(len(td), np.int64), tris=tris, tri_face=tf,
                        face_body=np.array([[f, 1] for f in (2, 3, 4, 5, 6)], np.int64), bodies=np.array([1], np.int64),
                        body_names=np.array(["Strip"]), interfaces=np.zeros((0, 3), np.int64))
    mirrored = np.r_[np.zeros(n, bool), np.ones(int(off.sum()), bool)]
    src = np.r_[np.arange(n), np.nonzero(off)[0]]
    return path, src, mirrored


def view_mesh(study, folder):
    """MeshData of the whole strip as the results show it (the same nodes as every solver's StructResult)."""
    from ...core.mesher import MeshData
    p = params(study)
    os.makedirs(folder, exist_ok=True)
    path, _src, _mir = display_mesh(strip_mesh(p), p, os.path.join(folder, "strip_display.npz"))
    return MeshData(path)


def tangential_stress(Xd, S, phi_end, L2):
    """Stress along the strip at every node of the whole strip (display mesh: x from -L/2 to L/2)."""
    return tangential(Xd, None, S, phi_end, L2)


def to_display_vec(u, src, mirrored, mid=None):
    """Nodal vectors of the half model -> the whole strip (u_x changes sign on the mirrored half). mid (displacements:
    the middle plane's nodes): the half model's middle plane slides along x as the arc's chord shortens (its end
    section stays in place) - that slide is taken off first, so the middle section stays at x = 0 where the two halves
    meet (found 2026-12-14 in the real program: mirrored with the slide, the halves were drawn ~11 mm apart, joined
    by one stretched row of elements)."""
    v = np.asarray(u, float).copy()
    if mid is not None and len(mid):
        v[:, 0] -= v[np.asarray(mid), 0].mean()
    v = v[src]
    v[mirrored, 0] *= -1.0
    return v


def to_display_tensor(s, src, mirrored):
    """Nodal stress tensors (n, 6: xx yy zz xy yz zx) -> the whole strip (xy and zx change sign when mirrored)."""
    v = np.asarray(s, float)[src].copy()
    v[mirrored, 3] *= -1.0
    v[mirrored, 5] *= -1.0
    return v


# ------------------------------------------------------------------------------------------------ post-processing
def section_angle(Xd, nodes):
    """Angle (rad) of the end section's plane normal from +x toward +z (least-squares line through its nodes in the
    x-z plane)."""
    P = Xd[nodes][:, [0, 2]]
    P = P - P.mean(0)
    _u, _s, vt = np.linalg.svd(P, full_matrices=False)
    d = vt[0]                                           # direction along the section (through the thickness)
    nrm = np.array([d[1], -d[0]])
    if nrm[0] < 0:
        nrm = -nrm
    return math.atan2(nrm[1], nrm[0])


def arc_length(xs, X, row):
    """Length of the deformed mid-thickness line of one row of nodes (sorted along the strip)."""
    o = row[np.argsort(X[row, 0])]
    d = np.diff(xs[o][:, [0, 2]], axis=0)
    return float(np.sqrt((d * d).sum(1)).sum())


def tangential(X, xs, S, phi_end, L2):
    """Stress along the strip: S (n, 6: xx yy zz xy yz zx) turned to the strip's direction (cos phi, 0, sin phi) at the
    node's section, phi = phi_end X / L2 (uniform bending: every section turned in proportion to its distance from the
    middle)."""
    ph = phi_end * X[:, 0] / L2
    c_, s_ = np.cos(ph), np.sin(ph)
    return c_ * c_ * S[:, 0] + s_ * s_ * S[:, 2] + 2 * c_ * s_ * S[:, 5]


def evaluate(mesh_d, sets, p, u_load, u_end, s_end, s_load=None, M_slice=None):
    """The process outputs of one solver: bending moment (per unit width and for the strip's width b), bend radius
    under load (mid-thickness fibre: its deformed length over the bend angle), bend angle after release (twice the end
    section's turn, a plane fitted through its nodes), springback angle, R_i / R_f (mid-thickness radii), residual
    stress along the strip at the outer and inner faces (mean over the surface nodes of the half of the strip next to
    the middle, away from the end) and the through-thickness profiles."""
    X = mesh_d["nodes"]
    t, L2 = mesh_d["t"], mesh_d["L2"]
    tol = 1e-9 * max(L2, t)
    row = np.nonzero((np.abs(X[:, 2]) < tol) & (np.abs(X[:, 1] - X[:, 1].min()) < tol))[0]
    xl = X + u_load
    xf = X + u_end
    th_e = p["theta_e"]
    th_f = section_angle(xf, sets["end"])
    s_i, s_f = arc_length(xl, X, row), arc_length(xf, X, row)
    R_i = s_i / th_e
    ratio = (s_i * th_f) / (s_f * th_e)                        # R_i / R_f, R = (mid-line length) / angle
    out = dict(R_i=R_i, R_f=(s_f / th_f if th_f > 1e-12 else float("inf")), ratio=ratio,
               theta_i=math.degrees(p["theta"]), theta_f=math.degrees(2.0 * th_f),
               springback=math.degrees(p["theta"] - 2.0 * th_f))
    if M_slice is not None:
        out["M"] = abs(M_slice) / mesh_d["w"]                # N mm per mm of width
        out["M_strip"] = out["M"] * p["b"]
    sel = X[:, 0] < 0.5 * L2 + tol                             # the middle half of the strip (away from the end)
    st_f = tangential(X, xf, s_end, th_f, L2)
    zs = np.unique(np.round(X[sel, 2] / tol) * tol)
    prof = np.array([st_f[sel][np.abs(X[sel, 2] - z) < 10 * tol].mean() for z in zs])
    out["res_outer"] = float(prof[0])                          # z = -t/2: outer (stretched under load)
    out["res_inner"] = float(prof[-1])
    out["z_profile"] = zs + t / 2.0                            # from the outer face
    out["res_profile"] = prof
    if s_load is not None:
        st_l = tangential(X, xl, s_load, th_e, L2)
        out["load_profile"] = np.array([st_l[sel][np.abs(X[sel, 2] - z) < 10 * tol].mean() for z in zs])
    out["phi_end_release"] = th_f
    return out


def exact_reference(p) -> dict:
    """The exact answer of this strip (springback_exact.exact) and the classical closed form at the same curvature."""
    from . import springback_exact as se
    ex = se.exact(p["t"], p["E"], p["nu"], p["sy"], p["H"], p["kappa0"])
    cf = se.closed_form(p["t"], p["E"], p["nu"], p["sy"], p["H"], p["kappa0"])     # (R = L / angle)
    th = math.degrees(p["theta"])
    return dict(M=ex["M"], M_strip=ex["M"] * p["b"], R_i=ex["R_i"], R_f=ex["R_f"], ratio=ex["ratio"], theta_i=th,
                theta_f=th * ex["angle_ratio"], springback=th * (1.0 - ex["angle_ratio"]), res_outer=ex["res_outer"],
                res_inner=ex["res_inner"], z_profile=p["t"] - ex["zeta"], res_profile=ex["sig_res"],
                load_profile=ex["sig_load"], closed=cf, closed_theta_f=th * cf["ratio"])


K_THETA_F, K_SPRINGBACK, K_RATIO = "bend angle after release (°)", "springback angle (°)", "R_i / R_f"


def key_outputs(m) -> dict:
    """The numbers compared between the two solvers (and scored against the exact answer in the benchmark)."""
    out = {}
    if "M" in m:
        out["bending moment under load (N·mm per mm width)"] = float(m["M"])
    for k, lab in (("R_i", "bend radius under load, mid-thickness (mm)"), ("theta_f", K_THETA_F),
                   ("springback", K_SPRINGBACK), ("ratio", K_RATIO),
                   ("res_outer", "residual stress, outer face (MPa)"), ("res_inner", "residual stress, inner face (MPa)")):
        if k in m:
            out[lab] = float(m[k])
    return out


def verdict_scale(study, key, outs) -> float:
    """The scale an output is judged on in the study verdict (solvers.verdict) when the output itself is near zero:
    a bend that hardly yields springs nearly all the way back - the angle after release is then judged on the
    springback angle, R_i / R_f on 1 - R_i / R_f, a residual stress on a tenth of the yield stress (its 5 % band is then
    0.5 % of the yield stress, ~10 x the two solvers' difference in bench S1 / S2). outs: every solver's key outputs.
    0 for the other outputs (judged on their own size)."""
    if key == K_THETA_F:
        return max([abs(o[K_SPRINGBACK]) for o in outs if K_SPRINGBACK in o] + [0.0])
    if key == K_RATIO:
        return max([abs(1.0 - o[K_RATIO]) for o in outs if K_RATIO in o] + [0.0])
    if key.startswith("residual stress, "):
        return 0.1 * abs(params(study)["sy"])
    return 0.0


# ------------------------------------------------------------------------------------------------------- the run
def run(name, study, workdir, log=None):
    """One solver's springback run -> StructResult on the whole-strip display mesh (r.mfg: the outputs, the exact
    reference, the through-thickness profiles, the shape under load)."""
    from ..structural.model import StructResult
    t0 = time.time()
    p = params(study)
    os.makedirs(workdir, exist_ok=True)
    md = strip_mesh(p)
    sets = node_sets(md)
    if name == "FEniCSx":
        from . import springback_fenicsx as fx
        res = fx.run(md, sets, p, workdir, log)
    elif name == "CalculiX":
        from . import springback_calculix as cx
        res = cx.run(md, sets, p, workdir, log)
    else:
        raise ValueError(f"unknown springback solver {name}")
    m = evaluate(md, sets, p, res["u_load"], res["u_end"], res["s_end"], res.get("s_load"), res.get("M_slice"))
    dpath, src, mir = display_mesh(md, p, os.path.join(workdir, "strip_display.npz"))
    from ...core.mesher import MeshData
    dm = MeshData(dpath)
    r = StructResult(solver=res["solver"], nodes=dm.nodes)
    r.disp = to_display_vec(res["u_end"], src, mir, sets["mid"])          # (relative to the strip's middle)
    S = to_display_tensor(res["s_end"], src, mir)
    r.vm = np.sqrt(0.5 * ((S[:, 0] - S[:, 1]) ** 2 + (S[:, 1] - S[:, 2]) ** 2 + (S[:, 2] - S[:, 0]) ** 2)
                   + 3 * (S[:, 3] ** 2 + S[:, 4] ** 2 + S[:, 5] ** 2))
    r.peeq = np.asarray(res["peeq"], float)[src]
    ul = to_display_vec(res["u_load"], src, mir, sets["mid"])
    m.update(process="springback", mesh_path=dpath, u_load=ul, notes_solver=res.get("notes", ""),
             stt_end=tangential_stress(dm.nodes, S, m["phi_end_release"], md["L2"]))
    if res.get("s_load") is not None:
        m["stt_load"] = tangential_stress(dm.nodes, to_display_tensor(res["s_load"], src, mir), p["theta_e"], md["L2"])
    try:
        m["exact"] = exact_reference(p)
    except Exception as e:  # noqa: BLE001 - the reference is information in the study (the bench scores it)
        m["exact"] = None
        m["exact_error"] = str(e)
    r.mfg = m
    r.notes = [str(res.get("notes", ""))]
    r.seconds = time.time() - t0
    return r
