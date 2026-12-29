"""Classical lamination theory (CLT), ply failure criteria and ply damage laws (close-out item C6, composite damage).

Everything here is for one ply in PLANE STRESS in its material axes (1 = fibre, 2 = across the fibre in the ply's
plane, 12 = in-plane shear, engineering shear strain gamma12); sources and verbatim quotes in
docs/research_composite_damage.md. Units: MPa, mm, N/mm (fracture energies N/mm = kJ/m^2).

* CLT: reduced stiffness Q, Qbar(theta), the A, B, D matrices of a layup, mid-plane strains and ply stresses for given
  in-plane resultants N (N/mm) - exact for a laminate under uniform in-plane load.
* Failure initiation (on the EFFECTIVE stress sigma_hat = Q0 eps, the stress the undamaged ply would carry):
    Hashin (as in Abaqus, Hashin 1980 with Hashin & Rotem 1973 for fibre compression): fibre tension (with the
    shear coefficient alpha), fibre compression, matrix tension, matrix compression;
    Puck (action-plane criterion, plane stress): fibre fracture, inter-fibre fracture modes A, B, C.
  Each criterion gives the load factor at which a ply fails when its stress grows in proportion (exact for a linear
  response: Hashin's indices are quadratic, Puck's stress exposure is of degree 1 in the stresses).
* Damage after initiation:
    ply discount: a failed mode sets its damage to D_MAX at once (fibre failure: the whole ply; matrix failure: the
    transverse and shear stiffness);
    continuum damage (Matzenmiller-Lubliner-Taylor stiffness, Lapczyk-Hurtado / Abaqus evolution): four damage
    variables d_ft, d_fc, d_mt, d_mc, each softening in its equivalent displacement - linearly (Abaqus) or
    exponentially (Maimi, Camanho, Mayugo & Davila, NASA/TM-2006-214282 eq. 33: d = 1 - exp(A (1 - r)) / r,
    r = delta / delta0) - regularised by the characteristic element length L_c (crack band): the energy
    dissipated per unit volume of a mode is G_c / L_c with either law (the exponential law's A from the same
    energy: A = 2 delta0 / (delta_f - delta0), TM eq. 38 in equivalent-displacement form; its initial softening
    slope is twice the linear law's).
  The damaged compliance (MLT) of a ply:
    S = [[1 / ((1-df) E1), -nu21 / E2, 0], [-nu12 / E1, 1 / ((1-dm) E2), 0], [0, 0, 1 / ((1-ds) G12)]]
  with df = d_ft or d_fc (sign of sigma_hat11), dm = d_mt or d_mc (sign of sigma_hat22),
  ds = 1 - (1-d_ft)(1-d_fc)(1-d_mt)(1-d_mc).
* Residual thermal stress (curing): a temperature change dT with the ply's expansion coefficients a1, a2 gives the
  free thermal strain (a1 dT, a2 dT, 0) in the ply axes; every stress, criterion and damage law works on the
  mechanical strain (total minus thermal; Camanho, Maimi & Davila 2007 eq. 14: eps = H : sigma + alpha dT).
  The temperature change is applied first with no load (the laminate free), then the load grows: the ply stresses
  are then affine in the load factor - the first failure along that path comes from affine_events().
"""
from __future__ import annotations

import numpy as np

D_MAX = 1.0 - 1e-6          # largest damage (a fully failed mode keeps 1e-6 of its stiffness: no singular matrix)
MODES = ("ft", "fc", "mt", "mc")
MODE_TEXT = {"ft": "fibre tension", "fc": "fibre compression", "mt": "matrix tension", "mc": "matrix compression",
             "ff": "fibre fracture", "A": "inter-fibre fracture mode A", "B": "inter-fibre fracture mode B",
             "C": "inter-fibre fracture mode C"}
# Puck's inclination parameters when none are given (Puck, Kopp & Knops 2002; the table of the Altair HyperWorks help
# "Puck Criteria (2D)", research 3: CFRP, GFRP, otherwise)
PUCK_CFRP = {"p_pl_t": 0.35, "p_pl_c": 0.30}
PUCK_GFRP = {"p_pl_t": 0.30, "p_pl_c": 0.25}
PUCK_OTHER = {"p_pl_t": 0.30, "p_pl_c": 0.20}


def puck_slopes(E1) -> dict:
    """Puck's inclination parameters for a ply of fibre-direction modulus E1 (MPa): carbon plies lie above 100 GPa,
    glass plies below 60 GPa, others (aramid) between. (2026-12-25: a glass ply without given slopes took the carbon
    values.)"""
    return PUCK_CFRP if E1 >= 100e3 else PUCK_GFRP if E1 <= 60e3 else PUCK_OTHER


# ------------------------------------------------------------------------------------------ ply properties
def ply_props(o, dmg=None) -> dict:
    """Ply data in MPa from the study's orthotropic dict (E, G in GPa; strengths MPa) and damage settings."""
    d = dict(dmg or {})
    p = {k: float(o[k]) * 1000.0 for k in ("E1", "E2", "G12")}
    p["nu12"] = float(o["nu12"])
    for k in ("E3", "G13", "G23"):
        p[k] = float(o.get(k, o["E2"] if k == "E3" else o["G12"] if k == "G13" else o["G12"])) * 1000.0
    p["nu13"] = float(o.get("nu13", o["nu12"]))
    p["nu23"] = float(o.get("nu23", 0.4))
    for k in ("Xt", "Xc", "Yt", "Yc", "S12"):
        p[k] = float(o.get(k, 0) or 0)
    s23 = float(o.get("S23", 0) or 0)
    p["ST"] = float(d.get("ST", 0) or 0) or s23 or 0.5 * p["Yc"]   # Hashin's transverse shear strength
    p["alpha"] = float(d.get("alpha", 0.0) or 0.0)
    for k in ("Gft", "Gfc", "Gmt", "Gmc"):
        p[k] = float(d.get(k, 0) or 0)
    p["p_pl_t"] = float(d.get("p_pl_t", 0) or 0) or puck_slopes(p["E1"])["p_pl_t"]
    p["p_pl_c"] = float(d.get("p_pl_c", 0) or 0) or puck_slopes(p["E1"])["p_pl_c"]
    # thermal expansion of the ply (settings in 1e-6 / degC; here 1 / degC), a3 = a2 (transversely isotropic)
    p["a1"] = float(d.get("cte1", 0) or 0) * 1e-6
    p["a2"] = float(d.get("cte2", 0) or 0) * 1e-6
    return p


def thermal_strain(p, dT) -> np.ndarray:
    """Free thermal strain of a ply in its axes (e11, e22, g12) for the temperature change dT (degC)."""
    return np.array([p.get("a1", 0.0) * dT, p.get("a2", 0.0) * dT, 0.0])


def has_strengths(p) -> bool:
    return all(p.get(k, 0) > 0 for k in ("Xt", "Xc", "Yt", "Yc", "S12"))


def Q0(p) -> np.ndarray:
    """Reduced (plane-stress) stiffness of the undamaged ply in material axes [11, 22, 12 (engineering)]."""
    return np.linalg.inv(compliance(p))


def compliance(p, df=0.0, dm=0.0, ds=0.0) -> np.ndarray:
    """Damaged plane-stress compliance of the MLT model (research 2)."""
    E1, E2, n12, G = p["E1"], p["E2"], p["nu12"], p["G12"]
    return np.array([[1.0 / ((1.0 - df) * E1), -n12 / E1, 0.0],
                     [-n12 / E1, 1.0 / ((1.0 - dm) * E2), 0.0],
                     [0.0, 0.0, 1.0 / ((1.0 - ds) * G)]])


def damaged_Q(p, d) -> np.ndarray:
    """Plane-stress stiffness (material axes) for the active damage d = (df, dm, ds) (active())."""
    df, dm, ds = d
    return np.linalg.inv(compliance(p, df, dm, ds))


def active(d4, s_hat):
    """(df, dm, ds) from the four mode damages and the effective stress (s11, s22, t12) of the ply."""
    dft, dfc, dmt, dmc = d4
    df = dft if s_hat[0] >= 0 else dfc
    dm = dmt if s_hat[1] >= 0 else dmc
    ds = min(1.0 - (1.0 - dft) * (1.0 - dfc) * (1.0 - dmt) * (1.0 - dmc), D_MAX)
    return df, dm, ds


def T_strain(theta_deg) -> np.ndarray:
    """Engineering strain transformation laminate axes (x, y, gxy) -> ply material axes (11, 22, g12)."""
    c, s = np.cos(np.radians(theta_deg)), np.sin(np.radians(theta_deg))
    return np.array([[c * c, s * s, c * s], [s * s, c * c, -c * s], [-2 * c * s, 2 * c * s, c * c - s * s]])


def qbar(Q, theta_deg) -> np.ndarray:
    """Ply stiffness in laminate axes: Qbar = T^T Q T (T = engineering strain transformation)."""
    T = T_strain(theta_deg)
    return T.T @ Q @ T


def abd(plies, Qs):
    """A, B, D (3 x 3 each) of a layup: plies [(thickness, angle)], Qs one material-axes stiffness per ply.
    z measured from the mid-plane, first ply at the bottom."""
    h = sum(t for t, _a in plies)
    z = -0.5 * h + np.r_[0.0, np.cumsum([t for t, _a in plies])]
    A, B, D = np.zeros((3, 3)), np.zeros((3, 3)), np.zeros((3, 3))
    for k, ((t, a), Q) in enumerate(zip(plies, Qs)):
        Qb = qbar(Q, a)
        A += Qb * (z[k + 1] - z[k])
        B += Qb * (z[k + 1] ** 2 - z[k] ** 2) / 2.0
        D += Qb * (z[k + 1] ** 3 - z[k] ** 3) / 3.0
    return A, B, D


# ------------------------------------------------------------------------------------------ criteria
def clean(s) -> np.ndarray:
    """Ply stresses (..., 3) with a component that is only round-off (below 1e-7 of the ply's largest) set to zero.
    The sign of s11 and s22 picks the mode: in pure shear the last bit of s22 = 0 chose matrix tension or compression,
    element by element (2026-12-25: with IM7-8552 the two have fracture energies of 0.277 and 0.788 N/mm). For the
    stresses that go into a criterion, not inside it: there a small true stress on a path must keep its sign."""
    s = np.asarray(s, float)
    return np.where(np.abs(s) < 1e-7 * np.abs(s).max(axis=-1, keepdims=True), 0.0, s)


def effective(e, p, d4=None) -> np.ndarray:
    """Effective stresses (..., 3) that the criteria judge, from the mechanical ply strains e (..., 3): the true stress of
    the damaged ply over what its damage d4 (..., 4) has left, s11 / (1 - df), s22 / (1 - dm), t12 / (1 - ds) (research 1,
    Abaqus: sigma_hat = M sigma). Without damage that is Q0 e.
    2026-12-25: it was Q0 e with damage as well. The fibres of a ply whose matrix had cracked were judged on a stress
    they do not carry, E1 nu21 (nu12 e11 + e22) / (1 - nu12 nu21) too much: glass / epoxy (nu21 0.075) under equal strain
    both ways broke 9 % early, with e22 = -0.7 e11 (0 deg plies beside +-45 ones) 3 % late; carbon / epoxy a quarter of
    that."""
    e = np.asarray(e, float)
    s = clean(e @ Q0(p).T)
    if d4 is None or not np.any(d4):
        return s
    n12 = p["nu12"]
    n21 = n12 * p["E2"] / p["E1"]
    for _ in range(2):                                     # (twice: the damage that counts goes by the stress signs)
        a = 1.0 - np.where(s[..., 0] >= 0, d4[..., 0], d4[..., 1])
        b = 1.0 - np.where(s[..., 1] >= 0, d4[..., 2], d4[..., 3])
        D = 1.0 - a * b * n12 * n21
        s = clean(np.stack([p["E1"] * (e[..., 0] + b * n21 * e[..., 1]) / D,
                            p["E2"] * (e[..., 1] + a * n12 * e[..., 0]) / D, p["G12"] * e[..., 2]], axis=-1))
    return s


def hashin_F(s, p) -> np.ndarray:
    """Hashin indices (F_ft, F_fc, F_mt, F_mc) of effective stresses s (..., 3) = (s11, s22, t12); a mode not active
    for the stress signs is 0 (research 1)."""
    s = np.asarray(s, float)
    s11, s22, t = s[..., 0], s[..., 1], s[..., 2]
    Xt, Xc, Yt, Yc, SL, ST, al = (p[k] for k in ("Xt", "Xc", "Yt", "Yc", "S12", "ST", "alpha"))
    ft = np.where(s11 >= 0, (s11 / Xt) ** 2 + al * (t / SL) ** 2, 0.0)
    fc = np.where(s11 < 0, (s11 / Xc) ** 2, 0.0)
    mt = np.where(s22 >= 0, (s22 / Yt) ** 2 + (t / SL) ** 2, 0.0)
    mc = np.where(s22 < 0, (s22 / (2 * ST)) ** 2 + ((Yc / (2 * ST)) ** 2 - 1.0) * s22 / Yc + (t / SL) ** 2, 0.0)
    return np.stack([ft, fc, mt, mc], axis=-1)


def hashin_factor(s, p) -> np.ndarray:
    """Load factor lambda (..., 4) at which each Hashin mode reaches 1 when the stress s grows as lambda s (inf when
    the mode is not active or not loaded)."""
    s = np.asarray(s, float)
    s11, s22, t = s[..., 0], s[..., 1], s[..., 2]
    Xt, Xc, Yt, Yc, SL, ST, al = (p[k] for k in ("Xt", "Xc", "Yt", "Yc", "S12", "ST", "alpha"))
    with np.errstate(divide="ignore", invalid="ignore"):
        q_ft = np.where(s11 >= 0, (s11 / Xt) ** 2 + al * (t / SL) ** 2, 0.0)
        q_fc = np.where(s11 < 0, (s11 / Xc) ** 2, 0.0)
        q_mt = np.where(s22 >= 0, (s22 / Yt) ** 2 + (t / SL) ** 2, 0.0)
        a = np.where(s22 < 0, (s22 / (2 * ST)) ** 2 + (t / SL) ** 2, 0.0)
        b = np.where(s22 < 0, ((Yc / (2 * ST)) ** 2 - 1.0) * s22 / Yc, 0.0)
        out = [np.where(q > 0, 1.0 / np.sqrt(np.maximum(q, 1e-300)), np.inf) for q in (q_ft, q_fc, q_mt)]
        # a lam^2 + b lam = 1, the positive root (a > 0 whenever s22 < 0)
        lam_mc = np.where(a > 0, (-b + np.sqrt(b * b + 4 * a)) / (2 * np.maximum(a, 1e-300)),
                          np.where(b > 0, 1.0 / np.maximum(b, 1e-300), np.inf))
        out.append(np.where(s22 < 0, lam_mc, np.inf))
    return np.stack(out, axis=-1)


def puck_params(p):
    """R_perp_perp^A, p_perp_perp^(-), tau_21c of Puck's plane-stress criterion (research 3)."""
    S21, Yc, pc = p["S12"], p["Yc"], p["p_pl_c"]
    RA = S21 / (2 * pc) * (np.sqrt(1 + 2 * pc * Yc / S21) - 1)
    ppp = pc * RA / S21
    t21c = S21 * np.sqrt(1 + 2 * ppp)
    return RA, ppp, t21c


def puck_fE(s, p):
    """Puck stress exposures (fibre fracture, inter-fibre fracture) (..., 2) and the IFF mode letter (..., ) of
    effective stresses s (..., 3). Both are of degree 1 in the stresses: the load factor is 1 / f_E."""
    s = np.asarray(s, float)
    s11, s22, t = s[..., 0], s[..., 1], np.abs(s[..., 2])
    Xt, Xc, Yt, Yc, S21 = (p[k] for k in ("Xt", "Xc", "Yt", "Yc", "S12"))
    pt, pc = p["p_pl_t"], p["p_pl_c"]
    RA, ppp, t21c = puck_params(p)
    ff = np.where(s11 >= 0, s11 / Xt, -s11 / Xc)
    with np.errstate(divide="ignore", invalid="ignore"):
        fA = np.sqrt((t / S21) ** 2 + (1 - pt * Yt / S21) ** 2 * (s22 / Yt) ** 2) + pt * s22 / S21
        fB = (np.sqrt(t ** 2 + (pc * s22) ** 2) + pc * s22) / S21
        fC = ((t / (2 * (1 + ppp) * S21)) ** 2 + (s22 / Yc) ** 2) * Yc / np.where(s22 < 0, -s22, 1.0)
        isB = (s22 < 0) & (np.abs(s22) <= RA / t21c * t)
    iff = np.where(s22 >= 0, fA, np.where(isB, fB, fC))
    mode = np.where(s22 >= 0, "A", np.where(isB, "B", "C"))
    return np.stack([ff, iff], axis=-1), mode


def puck_factor(s, p) -> np.ndarray:
    """Load factors (..., 2): fibre fracture, inter-fibre fracture."""
    f, _m = puck_fE(s, p)
    with np.errstate(divide="ignore"):
        return np.where(f > 0, 1.0 / np.maximum(f, 1e-300), np.inf)


def factors(s, p, criterion):
    """Load factors (..., 4) in the damage-mode order (ft, fc, mt, mc): Puck's fibre fracture goes to ft or fc by the
    sign of s11, its inter-fibre fracture to mt (mode A) or mc (modes B, C) by the sign of s22."""
    if criterion == "hashin":
        return hashin_factor(s, p)
    s = np.asarray(s, float)
    pf = puck_factor(s, p)
    out = np.full(s.shape[:-1] + (4,), np.inf)
    out[..., 0] = np.where(s[..., 0] >= 0, pf[..., 0], np.inf)
    out[..., 1] = np.where(s[..., 0] < 0, pf[..., 0], np.inf)
    out[..., 2] = np.where(s[..., 1] >= 0, pf[..., 1], np.inf)
    out[..., 3] = np.where(s[..., 1] < 0, pf[..., 1], np.inf)
    return out


_COMP = np.array([0, 0, 1, 1])                  # the stress component whose sign decides each mode (ft fc mt mc)
_POS = np.array([True, False, True, False])     # the mode needs that component >= 0 (else < 0)


def affine_events(sa, sb, p, criterion, x0=0.0, x_cap=1e12, iters=200):
    """(n, 4) smallest load factor x >= x0 at which each mode (ft, fc, mt, mc) of each point fails when its effective
    stress follows the affine path s(x) = sa + x sb (sa: the residual thermal stress, sb: the stress per unit load);
    inf when the mode does not fail before x_cap. Each mode is active on one interval of x (the sign of s11 or s22,
    linear in x); on it the mode's exposure 1 / lambda (lambda = factors()) is of degree 1 in the stress and convex
    (a norm plus a linear term for Hashin's modes, Puck's A / B / C), so along the path the stress leaves the mode's
    envelope at most once: bracketed by doubling, then bisection to the last bit. sa = 0 gives 1 / exposure(sb)."""
    sa, sb = clean(sa), clean(sb)
    n = len(sa)
    A_, B_ = sa[:, _COMP], sb[:, _COMP]
    with np.errstate(divide="ignore", invalid="ignore"):
        xz = np.where(B_ != 0, -A_ / np.where(B_ != 0, B_, 1.0), np.nan)       # the sign changes at xz
    up = B_ > 0
    lo = np.full((n, 4), float(x0))
    hi = np.full((n, 4), float(x_cap))
    # positive modes: active for x >= xz when B > 0, x <= xz when B < 0; negative modes the other way round
    rising = np.where(_POS, up, B_ < 0)
    falling = np.where(_POS, B_ < 0, up)
    lo = np.where(rising, np.maximum(lo, xz), lo)
    hi = np.where(falling, np.minimum(hi, xz), hi)
    still = B_ == 0
    lo = np.where(still & np.where(_POS, A_ < 0, A_ >= 0), np.inf, lo)
    valid = lo < hi

    def expo(x):
        """(n, 4) exposure of mode m at s(x[:, m]) (0 where the mode is not active there)."""
        out = np.zeros((n, 4))
        for m in range(4):
            xm = np.where(np.isfinite(x[:, m]), x[:, m], 0.0)
            with np.errstate(divide="ignore", invalid="ignore"):
                f = factors(sa + xm[:, None] * sb, p, criterion)[:, m]
                out[:, m] = np.where(np.isfinite(f) & (f > 0), 1.0 / np.where(f > 0, f, 1.0), 0.0)
        return out
    lo_f = np.where(valid, lo, 0.0)
    hi_f = np.where(valid, hi, 1.0)
    eps = np.maximum(np.abs(lo_f), 1.0) * 1e-13
    # evaluation points strictly inside the active interval (at its ends the mode may just be switching on or off);
    # the start itself where the interval begins at x0 and the mode is already active there
    start_in = np.where(lo_f > x0, lo_f + eps, lo_f)
    res = np.full((n, 4), np.inf)
    e0 = expo(start_in)
    now = valid & (e0 >= 1.0)
    res[now] = lo_f[now]
    todo = valid & ~now
    # bracket [a, b]: a first guess from the growth of the exposure over one unit of x (a convex function lies below
    # that secant inside it, so the guess does not pass the crossing), doubled until the mode fails or its interval
    # ends without a failure
    rate = expo(np.minimum(start_in + 1.0, hi_f - eps)) - e0
    step = np.where(todo & (rate > 0), (1.0 - e0) / np.where(rate > 0, rate, 1.0), 1.0)
    step = np.maximum(step, eps)
    a = start_in.copy()
    b = np.full((n, 4), np.inf)
    found = np.zeros((n, 4), bool)
    for _ in range(iters):
        if not todo.any():
            break
        tryx = np.minimum(a + step, hi_f - eps)
        e = expo(np.where(todo, tryx, start_in))
        hit = todo & (e >= 1.0)
        end = todo & ~hit & (tryx >= hi_f - eps)
        b = np.where(hit, tryx, b)
        found |= hit
        todo = todo & ~hit & ~end
        a = np.where(todo, tryx, a)
        step = np.where(todo, 2.0 * step, step)
    for _ in range(iters):
        mid = np.where(found, 0.5 * (a + b), start_in)
        e = expo(mid)
        f_ = found & (e >= 1.0)
        b = np.where(f_, mid, b)
        a = np.where(found & ~f_, mid, a)
        if not np.any(found & (b - a > 1e-15 * np.maximum(np.abs(b), 1e-300))):
            break
    return np.where(found, b, res)


def first_events(sa, sb, p, criterion, x0=0.0, batch=0.0, live=None):
    """affine_events() for many points, only for those that fail first (at the lowest x, and up to `batch` above it);
    inf for the rest. live (n, 4): the modes that can still fail. The largest exposure of all points is convex in x like
    each one's, so its crossing of 1 is found by bisection on all points together; the few that are there then get
    their exact values. (2026-12-25: with the criterion at the four corners of 10-node elements the point-by-point
    search of affine_events took minutes per failure.)"""
    sa, sb = clean(sa), clean(sb)
    live = np.ones((len(sa), 4), bool) if live is None else live
    if len(sa) <= 4000:
        return np.where(live, affine_events(sa, sb, p, criterion, x0=x0), np.inf)

    def worst(x):
        f = np.where(live, factors(sa + x * sb, p, criterion), np.inf)
        return f.min(axis=1)                                   # load factor of each point's stress: <= 1 has failed
    out = np.full((len(sa), 4), np.inf)
    a = float(x0)
    if worst(a).min() > 1.0:
        step = float(np.where(live, factors(sb, p, criterion), np.inf).min())     # the scale of the load alone
        if not np.isfinite(step):
            return out
        b = a + step
        for _ in range(200):
            if worst(b).min() <= 1.0:
                break
            a, b = b, b + 2.0 * (b - a)
        else:
            return out
        for _ in range(60):
            mid = 0.5 * (a + b)
            if worst(mid).min() <= 1.0:
                b = mid
            else:
                a = mid
            if b - a <= 1e-9 * abs(b):
                break
        a = b
    near = np.flatnonzero(worst(a * (1.0 + batch) + 1e-9 * abs(a)) <= 1.0 + 1e-9)
    out[near] = np.where(live[near], affine_events(sa[near], sb[near], p, criterion, x0=x0), np.inf)
    return out


def discount(d4, mode):
    """Ply discount (research 9, NASA TP-1999-209107): fibre failure degrades E11 (and with it nu12, and G12 through
    d_s), matrix failure E22 (and nu12, G12) - each to D_MAX at once and for good, in tension and compression alike.
    d4 (..., 4) is changed in place where the boolean mask mode (..., 4) of failed modes is set."""
    fib = mode[..., 0] | mode[..., 1]
    mat = mode[..., 2] | mode[..., 3]
    for j in (0, 1):
        d4[..., j] = np.where(fib, D_MAX, d4[..., j])
    for j in (2, 3):
        d4[..., j] = np.where(mat, D_MAX, d4[..., j])
    return d4


def discount_open(d4) -> np.ndarray:
    """(..., 4) True where a mode can still fail under ply discount: no fibre mode once the fibres failed, no matrix
    mode once the matrix failed."""
    ok = np.ones(d4.shape, bool)
    ok[..., 0] = ok[..., 1] = d4[..., 0] < 0.5
    ok[..., 2] = ok[..., 3] = d4[..., 2] < 0.5
    return ok


# ------------------------------------------------------------------------------------------ continuum damage
def equivalent(e, s, Lc, alpha=0.0):
    """Equivalent displacements and equivalent stresses (..., 4) of the four modes (research 2) from the ply strains
    e (..., 3) = (e11, e22, g12) and stresses s (..., 3) = (s11, s22, t12); Lc: one length, one per point (...,) or one
    per point and mode (..., 4)."""
    e11, e22, g = e[..., 0], e[..., 1], e[..., 2]
    s11, s22, t = s[..., 0], s[..., 1], s[..., 2]
    pos = lambda x: np.maximum(x, 0.0)  # noqa: E731
    Lc = np.asarray(Lc, float)
    Lc = Lc if Lc.shape == e11.shape + (4,) else np.broadcast_to(Lc, e11.shape)[..., None]
    dl = Lc * np.stack([np.sqrt(pos(e11) ** 2 + alpha * g ** 2), pos(-e11),
                        np.sqrt(pos(e22) ** 2 + g ** 2), np.sqrt(pos(-e22) ** 2 + g ** 2)], axis=-1)
    num = np.stack([pos(s11) * pos(e11) + alpha * t * g, pos(-s11) * pos(-e11),
                    pos(s22) * pos(e22) + t * g, pos(-s22) * pos(-e22) + t * g], axis=-1)
    with np.errstate(divide="ignore", invalid="ignore"):
        sg = np.where(dl > 0, Lc * num / np.maximum(dl, 1e-300), 0.0)
    return dl, sg


class CDMState:
    """History of the continuum damage at n points: damage d (n, 4), equivalent displacement at initiation d0 and at
    full damage df (n, 4; d0 = 0: not initiated), snap (n, 4): the mode dropped at once (snap-back element), dv (n, 4):
    the viscous damage (viscous regularisation; = d without it). lower: the crack band choice, for all points or (n,)
    one by one - True: an element too large for its fracture energy starts at the strength that energy allows
    (cdm_update; lowered (n, 4) marks where that happened), False: it keeps its strength."""

    def __init__(self, n, lower=True):
        self.d = np.zeros((n, 4))
        self.d0 = np.zeros((n, 4))
        self.df = np.zeros((n, 4))
        self.snap = np.zeros((n, 4), bool)
        self.dv = np.zeros((n, 4))
        self.lower = np.broadcast_to(np.asarray(lower, bool), (n,)).copy()
        self.lowered = np.zeros((n, 4), bool)


def snap_limit(p) -> np.ndarray:
    """(4,) largest characteristic length 2 E G / X^2 of each mode (ft, fc, mt, mc) without a snap-back (research 10,
    NASA TM-2006-214282 eq. 40); E = E1 for the fibre modes, E2 for the matrix modes."""
    E = np.array([p["E1"], p["E1"], p["E2"], p["E2"]])
    X = np.array([p["Xt"], p["Xc"], p["Yt"], p["Yc"]])
    G = np.array([p["Gft"], p["Gfc"], p["Gmt"], p["Gmc"]])
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.nan_to_num(2 * E * G / X ** 2, nan=np.inf)


def energy_factor(e, p, Lc, s=None) -> np.ndarray:
    """(n, 4) load factor at which the elastic energy of each mode under the ply strains e reaches the fracture energy
    of the crack band, sigma_eq delta_eq / 2 = G: the largest stress an element of length Lc can start softening from
    without giving off more than G. For one stress component this is the crack band's lowered strength
    sqrt(2 E G / Lc) (research 10, NASA TM-2006-214282 eq. 41). 2026-12-25: the strength was lowered by the factor of
    pure transverse tension also in shear, where IM7-8552 allows 0.34 mm and not 1.30 mm: elements in between
    dissipated up to 3.8 G. s: the effective stresses, when the ply is damaged already. inf for a mode the stress does not
    load, as in hashin_factor. 2026-12-28: shear counts in both matrix modes, and the one the stress does not load got a factor
    too: a ply in pure shear also began to crush across its fibres and broke at 0.91 of the strain its fracture energy
    allows; under pressure and shear the tension mode, with its smaller energy, could start."""
    e = np.asarray(e, float)
    s = clean(e @ Q0(p).T) if s is None else s
    dl, sg = equivalent(e, s, Lc, p["alpha"])
    G = np.array([p["Gft"], p["Gfc"], p["Gmt"], p["Gmc"]])
    loaded = np.stack([s[..., 0] >= 0, s[..., 0] < 0, s[..., 1] >= 0, s[..., 1] < 0], axis=-1)
    return np.where(loaded, np.sqrt(2.0 * G / np.maximum(dl * sg, 1e-300)), np.inf)


def cdm_update(state, e, p, Lc, commit=False, law="linear", visc=0.0, dt=0.0, lam0=None, d4=None):
    """Mode damages (n, 4) for the ply strains e (n, 3) after the history in `state` (changed only with commit);
    e = the MECHANICAL strains (total minus the free thermal strain). lam0 (n, 4): the load factor at which each mode
    of the element starts, when that is decided elsewhere than at e (the worst corner of a 10-node element); default:
    Hashin's factor at e. d4 (n, 4): the damage of the running iteration, for the effective stresses (default: state's).
    visc > 0: viscous regularisation (Abaqus, research 2: d_v' = (d - d_v) / visc, the stiffness uses d_v), integrated
    over the step dt (pseudo-time) by backward Euler: d_v = (d_v,old + dt / visc d) / (1 + dt / visc) - the returned
    damage is d_v; the inviscid d is kept in state.d.
    Initiation: Hashin's index of the effective stress reaches 1; delta0 and sigma0 are the equivalent displacement
    and stress ON the initiation surface for the current strain direction (the current values times the mode's load
    factor - 1 / sqrt(F) for the quadratic modes), delta_f = 2 G_c / sigma0; then, never decreasing,
      law "linear" (Abaqus, research 2):  d = delta_f (delta - delta0) / (delta (delta_f - delta0));
      law "exponential" (Maimi et al., NASA/TM-2006-214282 eq. 33):  d = 1 - exp(A (1 - r)) / r,  r = delta / delta0,
        A = 2 delta0 / (delta_f - delta0) - the same energy G_c per unit crack area as the linear law (TM eq. 38:
        A = 2 l* X^2 / (2 E G - l* X^2) for one stress component, with delta0 = l* X / E, delta_f = 2 G / X).
    Crack band (state.lower): the mode starts at the smaller of that factor and energy_factor().
    A mode whose delta_f would not exceed delta0 (element too large for the fracture energy: snap-back) is set to
    D_MAX at once and flagged in state.snap (with either law: A -> infinity, TM eq. 41)."""
    e = np.asarray(e, float)
    s = effective(e, p, state.dv if d4 is None else d4)
    lam = hashin_factor(s, p) if lam0 is None else np.asarray(lam0, float)
    dl, sg = equivalent(e, s, Lc, p["alpha"])
    G = np.array([p["Gft"], p["Gfc"], p["Gmt"], p["Gmc"]])
    lamG = energy_factor(e, p, Lc, s)
    low = state.lower[:, None] & (lamG < lam)
    lam = np.where(low, lamG, lam)
    new0 = (state.d0 == 0) & (lam <= 1.0) & (dl > 0)
    lam = np.where(np.isfinite(lam), lam, 1.0)
    d0 = np.where(new0, dl * lam, state.d0)
    s0 = sg * lam
    with np.errstate(divide="ignore", invalid="ignore"):
        dfn = np.where(new0, 2.0 * G / np.maximum(s0, 1e-300), state.df)
    snap = np.where(new0, dfn <= d0 * (1 + 1e-9), state.snap)
    dfn = np.where(new0 & snap, d0, dfn)
    on = d0 > 0
    with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
        if law == "exponential":
            r = dl / np.maximum(d0, 1e-300)
            A = 2.0 * d0 / np.maximum(dfn - d0, 1e-300)
            dn = 1.0 - np.exp(-A * (r - 1.0)) / np.maximum(r, 1e-300)
            dn = np.where(on & (dl > d0), np.where(snap, D_MAX, dn), 0.0)
        else:
            dn = dfn * (dl - d0) / (np.maximum(dl, 1e-300) * np.maximum(dfn - d0, 1e-300))
            dn = np.where(on & (dl > d0), np.where(snap | (dl >= dfn), D_MAX, dn), 0.0)
    d = np.clip(np.maximum(state.d, dn), 0.0, D_MAX)
    # a point whose fibres have failed completely is removed (Abaqus/Explicit's rule, research 2: failure when a fibre
    # mode reaches d_max): all its modes at D_MAX - otherwise the effective transverse stress of a ply with no fibre
    # stiffness left keeps growing with the strain and starts a meaningless matrix mode
    gone = (d[:, 0] >= D_MAX) | (d[:, 1] >= D_MAX)
    d[gone] = D_MAX
    if visc > 0 and dt > 0:
        k = dt / visc
        dv = np.minimum(np.maximum((state.dv + k * d) / (1.0 + k), state.dv), D_MAX)
    else:
        dv = d
    if commit:
        state.d, state.d0, state.df, state.snap, state.dv = d, d0, dfn, snap, dv
        state.lowered = state.lowered | (new0 & low)
    return dv


def active_v(d4, s_hat):
    """active() for arrays: (df, dm, ds) each (n,) from d4 (n, 4) and s_hat (n, 3)."""
    d4 = np.asarray(d4, float)
    s_hat = clean(s_hat)
    df = np.where(s_hat[:, 0] >= 0, d4[:, 0], d4[:, 1])
    dm = np.where(s_hat[:, 1] >= 0, d4[:, 2], d4[:, 3])
    ds = np.minimum(1.0 - np.prod(1.0 - d4, axis=1), D_MAX)
    return df, dm, ds


def ply_Q(p, d4, s_hat) -> np.ndarray:
    """(n, 3, 3) damaged plane-stress stiffness of n plies (material axes) for mode damages d4 (n, 4) and effective
    stresses s_hat (n, 3): the inverse of the MLT compliance, in closed form (research 2:
    C_d = 1/D [[(1-df) E1, (1-df)(1-dm) nu21 E1, 0], [., (1-dm) E2, 0], [0, 0, D (1-ds) G12]],
    D = 1 - (1-df)(1-dm) nu12 nu21)."""
    df, dm, ds = active_v(d4, np.asarray(s_hat, float))
    E1, E2, n12, G = p["E1"], p["E2"], p["nu12"], p["G12"]
    n21 = n12 * E2 / E1
    a, b = 1.0 - df, 1.0 - dm
    D = 1.0 - a * b * n12 * n21
    out = np.zeros((len(df), 3, 3))
    out[:, 0, 0] = a * E1 / D
    out[:, 1, 1] = b * E2 / D
    out[:, 0, 1] = out[:, 1, 0] = a * b * n21 * E1 / D
    out[:, 2, 2] = (1.0 - ds) * G
    return out


# ------------------------------------------------------------------------------------------ laminate analyses
class Laminate:
    """A flat layup under uniform in-plane load: classical lamination theory for the membrane part (the curvatures
    held at zero, exact for symmetric laminates). plies = [(thickness mm, angle deg)], first ply at the bottom.
    dT: a temperature change applied first with no load (residual thermal stress; the ply expansion a1, a2 in p)."""

    def __init__(self, p, plies, dT=0.0):
        self.p = p
        self.plies = [(float(t), float(a)) for t, a in plies]
        self.h = sum(t for t, _a in self.plies)
        self.T = np.array([T_strain(a) for _t, a in self.plies])        # (n, 3, 3)
        self.t = np.array([t for t, _a in self.plies])
        self.Q = Q0(p)
        self.eth = thermal_strain(p, float(dT or 0.0))                  # (3,) ply axes, the same in every ply
        self.thermal = bool(np.any(self.eth))

    def ply_strains(self, e0, thermal=True):
        """Ply strains in the ply axes for the mid-plane strain e0: mechanical (total minus thermal) by default."""
        e = np.einsum("kij,j->ki", self.T, np.asarray(e0, float))
        return e - self.eth if thermal else e

    def A(self, d4=None, e0=None):
        """Membrane stiffness (N/mm). With mode damages d4 (n, 4) the active damage of each ply follows the sign of
        its effective stress at the mid-plane strain e0."""
        if d4 is None:
            return np.einsum("k,kji,jl,klm->im", self.t, self.T, self.Q, self.T)
        sh = self.ply_strains(np.zeros(3) if e0 is None else e0) @ self.Q.T
        Qd = ply_Q(self.p, d4, sh)
        return np.einsum("k,kji,kjl,klm->im", self.t, self.T, Qd, self.T)

    def Nth(self, d4=None, e0=None):
        """Thermal resultant sum_k t_k T_k^T Q_k eth (N/mm): the resultant is A e0 - Nth (zero without dT)."""
        if not self.thermal:
            return np.zeros(3)
        if d4 is None:
            Qd = np.broadcast_to(self.Q, (len(self.t), 3, 3))
        else:
            Qd = ply_Q(self.p, d4, self.ply_strains(np.zeros(3) if e0 is None else e0) @ self.Q.T)
        return np.einsum("k,kji,kjl,l->i", self.t, self.T, Qd, self.eth)

    def resultant(self, e0, d4=None):
        """In-plane resultant (N/mm) at the mid-plane strain e0: A e0 - Nth."""
        return self.A(d4, e0) @ np.asarray(e0, float) - self.Nth(d4, e0)

    def ply_stresses(self, e0, d4=None):
        e = self.ply_strains(e0)
        sh = e @ self.Q.T
        if d4 is None:
            return sh
        return np.einsum("kij,kj->ki", ply_Q(self.p, d4, sh), e)

    def discount_path(self, N, criterion="hashin", tol=1e-9, collapse=1e3, max_events=500):
        """Ply-discount progressive failure under the resultants N (3,) N/mm grown in proportion. Exact: between two
        failures the response is linear (affine with a residual thermal stress), so each failure load is found from
        the criterion's load factor (affine_events with dT). Every mode that the redistributed load brings to failure
        at the same load fails there too (a cascade).
        Returns (events [(load factor, ply, mode, mid-plane strain (3,) at that load before the failure)],
        first-ply failure factor, last-ply (ultimate) factor, final damage). Ultimate = the largest load factor
        reached: after it the laminate cannot carry the load (its compliance under N grew more than `collapse`
        times, or no mode is left)."""
        N = np.asarray(N, float)
        n = len(self.t)
        d4 = np.zeros((n, 4))
        e_ref = np.linalg.solve(self.A(), N)
        lam, events = 0.0, []
        for _ in range(max_events):
            A = self.A(d4)                                    # discounted plies: the sign does not matter
            e1 = np.linalg.solve(A, N)
            if np.linalg.norm(e1) > collapse * np.linalg.norm(e_ref):
                break
            if self.thermal:
                eT = np.linalg.solve(A, self.Nth(d4))         # the free laminate at dT with this damage
                f = affine_events(effective(self.ply_strains(eT), self.p, d4),
                                  effective(self.ply_strains(e1, False), self.p, d4), self.p, criterion, x0=lam)
            else:
                eT = np.zeros(3)
                f = factors(effective(self.ply_strains(e1), self.p, d4), self.p, criterion)
            f = np.where(discount_open(d4), f, np.inf)
            if not np.isfinite(f).any():
                break
            k, m = np.unravel_index(int(np.argmin(f)), f.shape)
            lam = max(lam, float(f[k, m]))
            events.append((lam, int(k), int(m), (eT + lam * e1).tolist()))
            hit = (f <= lam * (1 + tol)) if lam > 0 else (f <= tol)
            discount(d4, hit)
        if not events:
            return events, float("inf"), float("inf"), d4
        return events, events[0][0], max(e[0] for e in events), d4

    def cdm_path(self, N, Lc, ctrl=None, x_max=3.0, steps=300, tol=1e-9, maxit=500, law="linear", keep=False,
                 visc=0.0):
        """Continuum damage. Load control (ctrl None): N grown as x N, x from 0 to x_max times the first-ply load, up
        to the last load with equilibrium (the peak, within one step). Strain control (ctrl = 0, 1, 2): that mid-plane
        strain prescribed, 0 .. x_max from the free thermal state, the other two resultants zero. With dT the
        temperature change comes first (no load). visc: viscous regularisation (cdm_update), the pseudo-time of a
        step = its share of the whole grid. Returns rows (x, N (3,), e0 - e0_thermal (3,), d4 (n, 4), converged)
        and the damage state."""
        with np.errstate(all="ignore"):
            return self._cdm_path(N, Lc, ctrl, x_max, steps, tol, maxit, law, keep, visc)

    def _cdm_path(self, N, Lc, ctrl, x_max, steps, tol, maxit, law="linear", keep=False, visc=0.0):
        N = np.asarray(N, float)
        n = len(self.t)
        st = CDMState(n, not keep)
        rows = []
        eT = np.zeros(3)
        d4 = st.dv
        if self.thermal:                                     # the free laminate at dT (secant iterations)
            for _ in range(maxit):
                d4 = cdm_update(st, self.ply_strains(eT), self.p, Lc, law=law, d4=d4)
                e1 = np.linalg.solve(self.A(d4, eT), self.Nth(d4, eT))
                done = np.linalg.norm(e1 - eT) <= tol * max(np.linalg.norm(e1), 1e-30)
                eT = e1
                if done:
                    break
            d4 = cdm_update(st, self.ply_strains(eT), self.p, Lc, commit=True, law=law, d4=d4)
        if ctrl is None:
            e1 = np.linalg.solve(self.A(), N)
            if self.thermal:
                lam0 = float(np.min(affine_events(self.ply_strains(eT) @ self.Q.T,
                                                  self.ply_strains(e1, False) @ self.Q.T, self.p, "hashin")))
            else:
                lam0 = float(np.min(hashin_factor(self.ply_strains(e1) @ self.Q.T, self.p)))
            grid = lam0 * np.linspace(0.0, x_max, steps + 1)[1:]
        else:
            grid = np.linspace(0.0, x_max, steps + 1)[1:]
        e0 = eT.copy()
        span = abs(grid[-1]) if len(grid) else 1.0
        x_prev = 0.0 if ctrl is not None else grid[0] * 0.0
        for x in grid:
            ok = False
            dt = abs(x - x_prev) / span
            e_try = eT + (e0 - eT) * (x / max(rows[-1][0], 1e-300)) if rows else e0
            for _ in range(maxit):
                d4 = cdm_update(st, self.ply_strains(e_try), self.p, Lc, law=law, visc=visc, dt=dt, d4=d4)
                A = self.A(d4, e_try)
                Nt = self.Nth(d4, e_try)
                if ctrl is None:
                    e1 = np.linalg.solve(A, x * N + Nt)
                else:
                    fr = [i for i in range(3) if i != ctrl]
                    e1 = np.zeros(3)
                    e1[ctrl] = eT[ctrl] + x
                    e1[fr] = np.linalg.solve(A[np.ix_(fr, fr)], Nt[fr] - A[fr, ctrl] * e1[ctrl])
                done = np.linalg.norm(e1 - e_try) <= tol * max(np.linalg.norm(e1), 1e-30)
                e_try = e1
                if done:
                    ok = True
                    break
                if np.linalg.norm(e1) > 1e3 * max(np.linalg.norm(e0), 1e-12) and rows:
                    break
            if not ok and ctrl is None:
                break
            e0 = e_try
            d4 = cdm_update(st, self.ply_strains(e0), self.p, Lc, commit=True, law=law, visc=visc, dt=dt, d4=d4)
            rows.append((float(x), self.resultant(e0, d4), e0 - eT, d4.copy(), ok))
            x_prev = x
        return rows, st
