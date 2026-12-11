"""Mixed-mode stress intensity factors K_I, K_II, K_III of a crack modelled in FULL (both crack faces meshed, the
crack a zero-thickness surface inside the part - core.mesher geometry["crack_surface"]).

Interaction integral (domain form; Moran & Shih, Eng. Fracture Mech. 27 (1987) 615; Nakamura & Parks; for 3-D fronts
Walters, Paulino & Dodds, Eng. Fracture Mech. 72 (2005) 1635). With the actual fields (sigma, u) and an auxiliary
near-tip field (sigma^a, u^a) of a single mode with K^a = 1,
    I = integral over V of (sigma_ij u^a_i,k + sigma^a_ij u_i,k - sigma_im eps^a_im delta_kj) dQ_k/dx_j dV
        / integral of q along the front,
Q = q l: q = 1 inside the inner radius of the front, falling linearly to 0 at the outer radius (times a hat function
along the front for a local value), l the direction of crack advance. (The same ring, q-function and sign convention
as the J-integral of fracture.py, J = integral of (sigma_ij u_i,k - W delta_kj) dQ_k/dx_j; no factor 2 here - the
whole body is meshed.)
    I(mode I)   = 2 K_I / E'        I(mode II) = 2 K_II / E'        I(mode III) = K_III / mu
E' = E / (1 - nu^2) (plane strain, inside a thick part) or E (plane stress). The auxiliary fields are Williams'
plane-strain (or plane-stress) near-tip fields in the local front frame: x1 along l (ahead of the crack), x2 along the
crack-plane normal n, x3 along the front t (n = l x t). Their gradients are exact: the angular derivatives by complex
step.

A second, independent estimate (displacement correlation): the jump of the displacement across the crack faces
behind the front, in the local frame,
    [u2] (opening)  = 8 K_I   sqrt(r / 2 pi) / E'
    [u1] (sliding)  = 8 K_II  sqrt(r / 2 pi) / E'
    [u3] (tearing)  = 8 K_III sqrt(r / 2 pi) (1 + nu) / E    (= 4 K_III sqrt(r / 2 pi) / mu)
fitted along r and extrapolated to the front.

Limits: isotropic linear elastic, small strain, straight or gently curved front (the frame of the nearest front
segment is used at every point), no crack-face loads, tetrahedra (4 or 10 nodes).
"""
from __future__ import annotations

import numpy as np

from .fracture import _element_fields, _GP, _DN4, MPA_SQRT_M, _trapz

H_CS = 1e-30          # complex-step size for the angular derivatives


# ------------------------------------------------------------------------------------------ front geometry
def front_geometry(front_pts, normal, advance, closed=False):
    """Front polyline (n, 3) with the crack-plane normal and the advance direction: one vector for a straight front,
    or one per point (n, 3) for a curved one (unit vectors, any length; only their side is used). closed: the front
    is a loop (the last point joined to the first - a crack inside the part). Returns dict(a, b, seg_t, seg_l, seg_n,
    seg_len, length, pts, closed) and, for a front of more than one segment, node_l (the advance direction at every
    point: the virtual crack extension Q is interpolated between them, so it turns smoothly round a curved front)."""
    P = np.asarray(front_pts, float)
    if len(P) < 2:
        raise ValueError("Crack front: at least two points are needed.")
    n = np.asarray(normal, float)
    n = n / np.linalg.norm(n)
    adv = np.asarray(advance, float)
    a, b = (P, np.roll(P, -1, axis=0)) if closed else (P[:-1], P[1:])
    seg = b - a
    ln = np.linalg.norm(seg, axis=1)
    t = seg / ln[:, None]
    # n normal to every segment (the front lies in the crack plane); l = n x t or t x n, whichever points ahead
    nn = n - (t @ n)[:, None] * t
    nn /= np.linalg.norm(nn, axis=1)[:, None]
    l = np.cross(nn, t)
    if adv.ndim == 2:
        adv_seg = (adv + np.roll(adv, -1, axis=0)) if closed else (adv[:-1] + adv[1:])
        sgn = np.sign(np.einsum("ij,ij->i", l, adv_seg))
    else:
        sgn = np.sign(l @ adv)
    sgn[sgn == 0] = 1.0
    l *= sgn[:, None]
    # keep a right-handed frame (l, n, t): if l was flipped, flip t
    t = t * sgn[:, None]
    out = dict(a=a, b=b, seg_t=t, seg_l=l, seg_n=nn, seg_len=ln, length=float(ln.sum()), pts=P, closed=bool(closed))
    if len(a) > 1:
        tn = (np.roll(P, -1, axis=0) - np.roll(P, 1, axis=0)) if closed else np.gradient(P, axis=0)
        tn /= np.linalg.norm(tn, axis=1)[:, None]
        nl = np.cross(n, tn)
        nl /= np.linalg.norm(nl, axis=1)[:, None]
        ref = (l + np.roll(l, 1, axis=0)) if closed else np.vstack([l[:1], l[:-1] + l[1:], l[-1:]])
        out["node_l"] = nl * np.where(np.einsum("ij,ij->i", nl, ref) >= 0, 1.0, -1.0)[:, None]
    return out


def disk_front(mesh, center, normal):
    """front_geometry of a flat crack modelled in full whose edge surrounds `center` (a penny / elliptical crack -
    core.mesher crack_surface "disks"): the mesh's front nodes (mesh.crack_front) ordered by their angle round the
    centre in the crack plane; a loop when they go all round, else an open front from one end of the gap to the other
    (a crack cut by a symmetry plane of the model). The advance direction points away from the centre."""
    n = np.asarray(normal, float)
    n /= np.linalg.norm(n)
    C = np.asarray(center, float)
    if mesh.crack_front is None or len(mesh.crack_front) < 3:
        raise RuntimeError("The crack front was not found in the mesh.")
    P = mesh.nodes[np.asarray(mesh.crack_front)]
    e1 = np.cross(n, [1.0, 0.0, 0.0] if abs(n[0]) < 0.9 else [0.0, 1.0, 0.0])
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(n, e1)
    ang = np.arctan2((P - C) @ e2, (P - C) @ e1)
    o = np.argsort(ang)
    P, ang = P[o], ang[o]
    gaps = np.diff(np.r_[ang, ang[0] + 2 * np.pi])
    k = int(np.argmax(gaps))
    closed = bool(gaps[k] < 4.0 * float(np.median(gaps)))
    if not closed:                                   # start after the gap: one open front from end to end
        P = np.roll(P, -(k + 1), axis=0)
    V = P - C
    V -= np.outer(V @ n, n)
    return front_geometry(P, n, V / np.linalg.norm(V, axis=1)[:, None], closed=closed)


def _closest(fr, X):
    """For points X (N, 3): distance to the front line, arc length of the closest point, index of that segment and
    the position on it (0..1)."""
    N = len(X)
    best = np.full(N, np.inf)
    s_at = np.zeros(N)
    k_at = np.zeros(N, np.int64)
    u_at = np.zeros(N)
    s0 = np.r_[0.0, np.cumsum(fr["seg_len"])]
    for k in range(len(fr["a"])):
        ab = fr["b"][k] - fr["a"][k]
        u = np.clip(((X - fr["a"][k]) @ ab) / (ab @ ab), 0.0, 1.0)
        d = np.linalg.norm(X - (fr["a"][k] + u[:, None] * ab), axis=1)
        m = d < best
        best[m], s_at[m], k_at[m], u_at[m] = d[m], s0[k] + u[m] * fr["seg_len"][k], k, u[m]
    return best, s_at, k_at, u_at


def _advance_at(fr, k, u):
    """Advance direction at the closest front points (segment k, position u): interpolated between the front's
    points when the front has more than one segment (node_l), else the segment's own."""
    nl = fr.get("node_l")
    if nl is None:
        return fr["seg_l"][k]
    v = (1.0 - u)[:, None] * nl[k] + u[:, None] * nl[(k + 1) % len(nl)]
    return v / np.linalg.norm(v, axis=1)[:, None]


def local_coords(fr, X):
    """(x1, x2) of points X in the frame of their nearest front segment, plus that segment index and arc length."""
    _d, s_at, k, _u = _closest(fr, X)
    s0 = np.r_[0.0, np.cumsum(fr["seg_len"])]
    base = fr["a"][k] + ((s_at - s0[k]) / fr["seg_len"][k])[:, None] * (fr["b"][k] - fr["a"][k])
    rel = X - base
    x1 = np.einsum("ij,ij->i", rel, fr["seg_l"][k])
    x2 = np.einsum("ij,ij->i", rel, fr["seg_n"][k])
    return x1, x2, k, s_at


# ------------------------------------------------------------------------------------------ auxiliary fields
def _angular(theta, kappa):
    """Angular functions of Williams' fields, complex-safe. Returns dict mode -> (u1, u2, u3 factors f(theta) of
    sqrt(r / 2 pi) / (2 mu), stress factors g11, g22, g12, g13, g23 of 1 / sqrt(2 pi r))."""
    c, s = np.cos(theta / 2), np.sin(theta / 2)
    c3, s3 = np.cos(3 * theta / 2), np.sin(3 * theta / 2)
    z = np.zeros_like(theta)
    return {
        "I": ((c * (kappa - 1 + 2 * s * s), s * (kappa + 1 - 2 * c * c), z),
              (c * (1 - s * s3), c * (1 + s * s3), s * c * c3, z, z)),
        "II": ((s * (kappa + 1 + 2 * c * c), -c * (kappa - 1 - 2 * s * s), z),
               (-s * (2 + c * c3), s * c * c3, c * (1 - s * s3), z, z)),
        # u3 = (2 / mu) sqrt(r / 2 pi) sin(theta / 2) = (4 s) * sqrt(r / 2 pi) / (2 mu)
        "III": ((z, z, 4 * s), (z, z, z, -s, c)),
    }


def aux_fields(x1, x2, mode, mu, nu, state="plane_strain"):
    """Auxiliary near-tip field with K = 1 (MPa sqrt(mm) units if mu in MPa and x in mm) at local points (x1, x2):
    stress (N, 3, 3) and displacement gradient du_i/dx_j (N, 3, 3), both in the local frame (x1, x2, x3)."""
    kappa = 3 - 4 * nu if state == "plane_strain" else (3 - nu) / (1 + nu)
    r = np.hypot(x1, x2)
    r = np.maximum(r, 1e-12)
    th = np.arctan2(x2, x1)
    # u_i = A sqrt(r) f_i(theta), A = 1 / (2 mu sqrt(2 pi))
    A = 1.0 / (2.0 * mu * np.sqrt(2.0 * np.pi))
    f = _angular(th.astype(complex) + 1j * H_CS, kappa)[mode][0]
    f0 = np.array([np.real(fi) for fi in f])                  # (3, N)
    df = np.array([np.imag(fi) / H_CS for fi in f])            # d f / d theta
    # du/dr = A f / (2 sqrt r);  du/dtheta = A sqrt(r) f'
    dudr = A * f0 / (2.0 * np.sqrt(r))
    dudt = A * np.sqrt(r) * df
    ct, st = np.cos(th), np.sin(th)
    du1 = ct * dudr - st / r * dudt                            # d/dx1
    du2 = st * dudr + ct / r * dudt                            # d/dx2
    G = np.zeros((len(r), 3, 3))
    G[:, :, 0] = du1.T
    G[:, :, 1] = du2.T
    g = _angular(th, kappa)[mode][1]
    cs = 1.0 / np.sqrt(2.0 * np.pi * r)
    S = np.zeros((len(r), 3, 3))
    S[:, 0, 0], S[:, 1, 1], S[:, 0, 1] = cs * g[0], cs * g[1], cs * g[2]
    S[:, 1, 0] = S[:, 0, 1]
    S[:, 0, 2] = S[:, 2, 0] = cs * g[3]
    S[:, 1, 2] = S[:, 2, 1] = cs * g[4]
    if state == "plane_strain" and mode != "III":
        S[:, 2, 2] = nu * (S[:, 0, 0] + S[:, 1, 1])
    return S, G


def aux_displacement(x1, x2, mode, mu, nu, state="plane_strain"):
    """Auxiliary displacement (N, 3) in the local frame, K = 1 (for tests and the exact-field check)."""
    kappa = 3 - 4 * nu if state == "plane_strain" else (3 - nu) / (1 + nu)
    r = np.hypot(x1, x2)
    th = np.arctan2(x2, x1)
    f = _angular(th, kappa)[mode][0]
    A = 1.0 / (2.0 * mu * np.sqrt(2.0 * np.pi))
    return (A * np.sqrt(r) * np.array(f)).T


# ------------------------------------------------------------------------------------------ the integral
def _gauss_points(mesh):
    """Coordinates (M, 4, 3) of the 4 Gauss points of every tetrahedron (straight-sided geometry)."""
    Xc = mesh.nodes[mesh.tets[:, :4]]                          # (M, 4, 3)
    L = np.array([[1 - r - s - t, r, s, t] for (r, s, t) in _GP])   # (4 gp, 4 corners)
    return np.einsum("qc,mca->mqa", L, Xc)


def interaction(mesh, disp, fr, E, nu, r_in, r_out, state="plane_strain", fields=None, stations=None):
    """K_I, K_II, K_III (MPa sqrt(mm)) along the front from the interaction integral on the ring r_in..r_out.
    Returns dict(s (K,), KI, KII, KIII (per station), KI_mean, KII_mean, KIII_mean)."""
    G, S, W, wt, dNc = fields or _element_fields(mesh, disp, E, nu)
    mu = E / (2 * (1 + nu))
    Ee = E / (1 - nu * nu) if state == "plane_strain" else E
    corners = mesh.tets[:, :4]
    used = np.unique(corners)
    r_n, s_n, k_n, u_n = _closest(fr, mesh.nodes[used])
    rr = np.full(len(mesh.nodes), np.inf)
    rr[used] = r_n
    sel = np.nonzero((rr[corners] < r_out).any(axis=1))[0]
    Xg = _gauss_points(mesh)[sel]                              # (m, 4, 3)
    Gs, Ss, ws, dN = G[sel], S[sel], wt[sel], dNc[sel]
    m = len(sel)
    flat = Xg.reshape(-1, 3)
    x1, x2, kseg, _s = local_coords(fr, flat)
    R = np.stack([fr["seg_l"][kseg], fr["seg_n"][kseg], fr["seg_t"][kseg]], axis=1)    # (m*4, 3, 3) rows l, n, t
    Sg = Ss.reshape(-1, 3, 3)
    Gg = Gs.reshape(-1, 3, 3)
    # nodal Q = q l (l at the closest front point), q radial ramp times an along-front weight
    q_rad = np.clip((r_out - r_n) / (r_out - r_in), 0.0, 1.0)
    ln = np.zeros((len(mesh.nodes), 3))
    ln[used] = _advance_at(fr, k_n, u_n)
    sn = np.zeros(len(mesh.nodes))
    sn[used] = s_n
    L_front = fr["length"]
    out = {}
    A_mode = {}
    for mode in ("I", "II", "III"):
        Sa_l, Ga_l = aux_fields(x1, x2, mode, mu, nu, state)
        # local -> global: T_g = R^T T_l R
        Sa = np.einsum("pji,pjk,pkl->pil", R, Sa_l, R)
        Ga = np.einsum("pji,pjk,pkl->pil", R, Ga_l, R)
        Ea = 0.5 * (Ga + np.transpose(Ga, (0, 2, 1)))
        Wint = np.einsum("pij,pij->p", Sg, Ea)                # sigma_ij eps^a_ij
        # A_kj = sigma_ij u^a_i,k + sigma^a_ij u_i,k - W^int delta_kj   (per Gauss point)
        Ap = (np.einsum("pij,pik->pkj", Sg, Ga) + np.einsum("pij,pik->pkj", Sa, Gg)
              - Wint[:, None, None] * np.eye(3))
        A_mode[mode] = np.einsum("mq,mqkj->mkj", ws, Ap.reshape(m, 4, 3, 3))
    qn = np.zeros(len(mesh.nodes))

    def value(weight_s):
        qn[:] = 0.0
        qn[used] = q_rad * weight_s(s_n)
        Q = qn[:, None] * ln
        dQ = np.einsum("mik,mij->mkj", Q[corners[sel]], dN)
        ss = np.linspace(0.0, L_front, 2001)
        den = float(_trapz(weight_s(ss), ss))
        return {mode: float(np.einsum("mkj,mkj->", A_mode[mode], dQ)) / den for mode in A_mode}

    def to_k(I):
        return {"KI": I["I"] * Ee / 2.0, "KII": I["II"] * Ee / 2.0, "KIII": I["III"] * mu}

    mean = to_k(value(lambda s: np.ones_like(s)))
    out.update(KI_mean=mean["KI"], KII_mean=mean["KII"], KIII_mean=mean["KIII"])
    K = stations or int(np.clip(round(L_front / r_out), 3, 15))
    if not stations and L_front < 2.5 * r_out:
        out.update(s=np.array([0.5 * L_front]), KI=np.array([mean["KI"]]), KII=np.array([mean["KII"]]),
                   KIII=np.array([mean["KIII"]]))
        return out
    closed = bool(fr.get("closed"))
    centres = np.linspace(0.0, L_front, K, endpoint=not closed)
    width = L_front / (K if closed else K - 1)

    def hat(c):
        def f(s):
            d = np.abs(s - c)
            if closed:                                  # round a loop: the hat wraps over the start
                d = np.minimum(d, L_front - d)
            return np.clip(1.0 - d / width, 0.0, 1.0)
        return f
    vals = [to_k(value(hat(c))) for c in centres]
    out.update(s=centres, KI=np.array([v["KI"] for v in vals]), KII=np.array([v["KII"] for v in vals]),
               KIII=np.array([v["KIII"] for v in vals]), width=width)
    return out


def interaction_curved(mesh, disp, fr, E, nu, rings, state="plane_strain", stations=None):
    """K_I, K_II, K_III along a CURVED front: the interaction integral on two rings, extrapolated linearly to zero ring
    size. The auxiliary fields of interaction() are the plane-strain near-tip fields of a straight front; on a front
    with radius of curvature rho they leave an error that grows in proportion to the ring's mean radius / rho (measured
    on an inclined penny crack, a = 10 mm, bench_crack_mixed_curved 2026-12-11: K_II 6 % low on a ring of mean radius
    1 mm, 12 % at 1.75 mm, 19 % at 2.5 mm, 25 % at 3.25 mm - linear; K_III and K_I half and a quarter of that). Taking
    the two rings' values to zero mean radius (first-order Richardson extrapolation) removes that term.
    rings = ((r_in, r_out), (r_in, r_out)), the first the smaller. Both use the same stations (default: one per larger
    r_out of front length, 3..15). Returns interaction()'s dict with the extrapolated values and "rings" (the two
    rings' own results, for the path-dependence they show)."""
    (a1, b1), (a2, b2) = rings
    K = stations or int(np.clip(round(fr["length"] / max(b1, b2)), 3, 15))
    fields = _element_fields(mesh, disp, E, nu)
    k1 = interaction(mesh, disp, fr, E, nu, a1, b1, state, fields=fields, stations=K)
    k2 = interaction(mesh, disp, fr, E, nu, a2, b2, state, fields=fields, stations=K)
    m1, m2 = 0.5 * (a1 + b1), 0.5 * (a2 + b2)
    if m2 <= m1:
        raise ValueError("interaction_curved: the second ring must lie further out than the first.")
    w = m1 / (m2 - m1)
    out = dict(k1)
    for key in ("KI", "KII", "KIII"):
        out[key] = np.asarray(k1[key]) + (np.asarray(k1[key]) - np.asarray(k2[key])) * w
    for key in ("KI_mean", "KII_mean", "KIII_mean"):
        out[key] = float(k1[key] + (k1[key] - k2[key]) * w)
    out["rings"] = (k1, k2)
    return out


# ------------------------------------------------------------------------------------------ displacement correlation
def face_pairs(mesh, side_a, side_b):
    """Node pairs (ia, ib) at the same position on the two crack faces (side A / side B face tags)."""
    from scipy.spatial import cKDTree
    na = np.unique(mesh.face_tris(side_a))
    nb = np.unique(mesh.face_tris(side_b))
    tree = cKDTree(mesh.nodes[nb])
    d, j = tree.query(mesh.nodes[na])
    ok = d < 1e-9 * max(1.0, float(np.ptp(mesh.nodes)))
    return na[ok], nb[j[ok]]


def correlation(mesh, disp, fr, side_a, side_b, E, nu, r_lo, r_hi, state="plane_strain", stations=None, width=None):
    """K_I, K_II, K_III (MPa sqrt(mm)) from the crack-face displacement jump behind the front, fitted linearly in r
    and extrapolated to r = 0. Returns dict(KI, KII, KIII, n). With stations (arc lengths along the front) and width:
    also the same fit per station from the pairs within width / 2 of it along the front - dict "at" with arrays KI,
    KII, KIII (nan where fewer than 3 pairs) - for a front along which K varies."""
    mu = E / (2 * (1 + nu))
    Ee = E / (1 - nu * nu) if state == "plane_strain" else E
    ia, ib = face_pairs(mesh, side_a, side_b)
    X = mesh.nodes[ia]
    x1, x2, k, s_at = local_coords(fr, X)
    r = np.abs(x1)
    m = (x1 < 0) & (r > r_lo) & (r < r_hi)
    if m.sum() < 3:
        return dict(KI=float("nan"), KII=float("nan"), KIII=float("nan"), n=int(m.sum()))
    U = np.asarray(disp, float)
    # the side whose elements lie on +n is the "upper" face: decide per pair by the side A elements' position
    jump = U[ia] - U[ib]                                       # (N, 3) global
    up = _side_sign(mesh, ia, fr, k)
    jump = jump * up[:, None]                                  # upper minus lower
    R = np.stack([fr["seg_l"][k], fr["seg_n"][k], fr["seg_t"][k]], axis=1)
    jl = np.einsum("pij,pj->pi", R, jump)                       # local (sliding, opening, tearing)
    sq = np.sqrt(r / (2 * np.pi))
    with np.errstate(divide="ignore", invalid="ignore"):
        est = {"KI": jl[:, 1] * Ee / (8 * sq), "KII": jl[:, 0] * Ee / (8 * sq), "KIII": jl[:, 2] * mu / (4 * sq)}
    out = {name: float(np.polyfit(r[m], v[m], 1)[1]) for name, v in est.items()}
    out["n"] = int(m.sum())
    if stations is not None:
        L = fr["length"]
        at = {name: [] for name in est}
        for c in np.atleast_1d(stations):
            d = np.abs(s_at - c)
            if fr.get("closed"):
                d = np.minimum(d, L - d)
            mm = m & (d < 0.5 * float(width))
            for name, v in est.items():
                at[name].append(float(np.polyfit(r[mm], v[mm], 1)[1]) if mm.sum() >= 3 else float("nan"))
        out["at"] = {name: np.array(v) for name, v in at.items()}
    return out


def _side_sign(mesh, nodes, fr, kseg):
    """+1 where the node's elements lie on the +n side of the crack plane, -1 where on the -n side."""
    T = mesh.tets[:, :4]
    cen = mesh.nodes[T].mean(axis=1)
    sign = np.zeros(len(nodes))
    pos = {int(n): i for i, n in enumerate(nodes)}
    hit = np.isin(mesh.tets, nodes)
    rows, cols = np.nonzero(hit)
    for r_, c_ in zip(rows, cols):
        i = pos[int(mesh.tets[r_, c_])]
        nvec = fr["seg_n"][kseg[i]]
        sign[i] += float((cen[r_] - mesh.nodes[nodes[i]]) @ nvec)
    return np.where(sign >= 0, 1.0, -1.0)


# ------------------------------------------------------------------------------------------ growth direction
def kink_angle(KI, KII):
    """Maximum tangential stress criterion (Erdogan & Sih 1963): kink angle theta (rad) from the crack plane,
    measured like theta of the near-tip field (positive towards +n)."""
    KI, KII = float(KI), float(KII)
    if abs(KII) < 1e-12 * max(abs(KI), 1e-300):
        return 0.0
    return float(2.0 * np.arctan((KI - np.sqrt(KI * KI + 8.0 * KII * KII)) / (4.0 * KII)))


def k_equivalent(KI, KII, theta=None):
    """Equivalent mode-I stress intensity for growth in the kinked direction (MTS): the tangential stress factor
    K_eq = cos(theta/2) [K_I cos^2(theta/2) - 3/2 K_II sin(theta)]."""
    th = kink_angle(KI, KII) if theta is None else theta
    c = np.cos(th / 2)
    return float(c * (KI * c * c - 1.5 * KII * np.sin(th)))


__all__ = ["front_geometry", "disk_front", "local_coords", "aux_fields", "aux_displacement", "interaction",
           "interaction_curved", "correlation",
           "face_pairs", "kink_angle", "k_equivalent", "MPA_SQRT_M"]
