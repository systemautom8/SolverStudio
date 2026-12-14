"""Closed-form answers for the manufacturing benchmarks (sources quoted in docs/research_manufacturing.md).

Units: SI unless the name says otherwise (lengths in m, temperatures in degC or K differences).

Casting
  neumann_one_phase       Neumann (one-phase Stefan): melt / solid at the melting point, wall at Tw
  neumann_two_phase       Neumann (two-phase): liquid at Ti > Tm, wall held at Tw < Tm; front s = 2 lam sqrt(alpha_s t)
  mould_casting           pure metal poured at Tp >= Tm against a semi-infinite mould at T0, perfect contact (the
                          Schwarz / Neumann three-region similarity solution: mould, solid shell, liquid)
  chvorinov_B             mould-controlled limit (metal conductivity -> infinity): t = B (V/A)^2,
                          B = (pi/4) [rho_m H / ((Tm - T0) e_mould)]^2, H = L + c_l (Tp - Tm), e = sqrt(k rho c)
  interface_controlled    a thin casting whose solidification is limited by the interface coefficient h against a
                          mould held at T0: superheat removal (Newtonian cooling) + t = rho L (V/A) / (h (Tm - T0))
Welding
  gauss_source_T          moving Gaussian ellipsoid (Goldak with c_f = c_r) in a semi-infinite body with an insulated
                          surface, or through the thickness of an insulated plate: the exact transient temperature as
                          one time integral of the Gaussian heat kernel
  rosenthal_thick         Rosenthal's moving point source (quasi-steady, semi-infinite body)
  rosenthal_thin          Rosenthal's moving line source (quasi-steady, thin plate): K0 Bessel function
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import erf, erfc, k0


def _root(fun, lo=1e-8, hi=10.0):
    a, b = lo, hi
    fa = fun(a)
    while fun(b) * fa > 0 and b < 1e3:
        b *= 2
    return brentq(fun, a, b, xtol=1e-14, rtol=1e-14, maxiter=500)


# ------------------------------------------------------------------------------------------------------------ casting
def neumann_one_phase(k, rho, c, L, Tm, Tw):
    """lam of the one-phase Stefan (Neumann) problem: lam exp(lam^2) erf(lam) = St / sqrt(pi), St = c |Tw - Tm| / L."""
    st = c * abs(Tw - Tm) / L
    return _root(lambda x: x * math.exp(x * x) * math.erf(x) - st / math.sqrt(math.pi))


def neumann_two_phase(ks, kl, rho, cs, cl, L, Tm, Ti, Tw):
    """Solidification of a liquid at Ti >= Tm against a wall held at Tw < Tm from t = 0 (two-phase Neumann). Solid
    0 < x < s: T = Tw + (Tm - Tw) erf(x / 2 sqrt(as t)) / erf(lam); liquid x > s:
    T = Ti - (Ti - Tm) erfc(x / 2 sqrt(al t)) / erfc(lam sqrt(as / al)); the Stefan condition at s = 2 lam sqrt(as t):
    rho L lam sqrt(as) = ks (Tm - Tw) e^-lam^2 / (erf(lam) sqrt(pi as)) - kl (Ti - Tm) e^-(lam nu)^2 / (erfc(lam nu)
    sqrt(pi al)),  nu = sqrt(as / al). Returns dict(lam, a_s, a_l, front(t), T(x, t))."""
    a_s, a_l = ks / (rho * cs), kl / (rho * cl)
    nu = math.sqrt(a_s / a_l)

    def f(lam):
        return (ks * (Tm - Tw) * math.exp(-lam * lam) / (math.erf(lam) * math.sqrt(math.pi * a_s))
                - kl * (Ti - Tm) * math.exp(-(lam * nu) ** 2) / (math.erfc(lam * nu) * math.sqrt(math.pi * a_l))
                - rho * L * lam * math.sqrt(a_s))
    lam = _root(f)

    def front(t):
        return 2.0 * lam * np.sqrt(a_s * np.asarray(t, float))

    def T(x, t):
        x, t = np.asarray(x, float), float(t)
        s = 2.0 * lam * math.sqrt(a_s * t)
        sol = Tw + (Tm - Tw) * erf(x / (2 * math.sqrt(a_s * t))) / math.erf(lam)
        liq = Ti - (Ti - Tm) * erfc(x / (2 * math.sqrt(a_l * t))) / math.erfc(lam * nu)
        return np.where(x <= s, sol, liq)
    return dict(lam=lam, a_s=a_s, a_l=a_l, front=front, T=T)


def mould_casting(km, rhom, cm, ks, kl, rho, cs, cl, L, Tm, Tp, T0):
    """Pure metal poured at Tp >= Tm against a semi-infinite mould (x < 0) at T0, perfect contact. The contact
    temperature Tc is constant; mould: T = T0 + (Tc - T0) erfc(-x / 2 sqrt(am t)); solid shell 0 < x < s:
    T = Tc + (Tm - Tc) erf(x / 2 sqrt(as t)) / erf(lam); liquid as in neumann_two_phase. Heat flux continuity at x = 0:
    e_m (Tc - T0) = e_s (Tm - Tc) / erf(lam) (e = sqrt(k rho c)); the Stefan condition at s = 2 lam sqrt(as t).
    Returns dict(lam, Tc, front(t), T(x, t))."""
    a_m, a_s, a_l = km / (rhom * cm), ks / (rho * cs), kl / (rho * cl)
    e_m, e_s = math.sqrt(km * rhom * cm), math.sqrt(ks * rho * cs)
    nu = math.sqrt(a_s / a_l)

    def Tc_of(lam):
        g = math.erf(lam)
        return (e_m * g * T0 + e_s * Tm) / (e_m * g + e_s)

    def f(lam):
        Tc = Tc_of(lam)
        q_s = ks * (Tm - Tc) * math.exp(-lam * lam) / (math.erf(lam) * math.sqrt(math.pi * a_s))
        q_l = kl * (Tp - Tm) * math.exp(-(lam * nu) ** 2) / (math.erfc(lam * nu) * math.sqrt(math.pi * a_l)) \
            if Tp > Tm else 0.0
        return q_s - q_l - rho * L * lam * math.sqrt(a_s)
    lam = _root(f)
    Tc = Tc_of(lam)

    def front(t):
        return 2.0 * lam * np.sqrt(a_s * np.asarray(t, float))

    def T(x, t):
        x, t = np.asarray(x, float), float(t)
        s = 2.0 * lam * math.sqrt(a_s * t)
        mould = T0 + (Tc - T0) * erfc(-x / (2 * math.sqrt(a_m * t)))
        sol = Tc + (Tm - Tc) * erf(x / (2 * math.sqrt(a_s * t))) / math.erf(lam)
        liq = Tp - (Tp - Tm) * erfc(x / (2 * math.sqrt(a_l * t))) / math.erfc(lam * nu)
        return np.where(x < 0, mould, np.where(x <= s, sol, liq))
    return dict(lam=lam, Tc=Tc, a_s=a_s, front=front, T=T)


def chvorinov_B(km, rhom, cm, rho, L, cl, Tm, Tp, T0):
    """Chvorinov's mould constant B (s/m^2) of the mould-controlled limit: t = B (V/A)^2,
    B = (pi / 4) [rho H / ((Tm - T0) sqrt(km rhom cm))]^2 with H = L + cl (Tp - Tm) (superheat included)."""
    H = L + cl * max(Tp - Tm, 0.0)
    return math.pi / 4.0 * (rho * H / ((Tm - T0) * math.sqrt(km * rhom * cm))) ** 2


def interface_controlled(rho, c, L, h, Tm, Tp, T0, modulus):
    """Interface (h) controlled solidification of a casting of modulus V/A (m) against a mould held at T0, with the
    metal's own conduction negligible (Biot number h (V/A) / k << 1): superheat removal by Newtonian cooling
    t1 = rho c (V/A) / h ln((Tp - T0) / (Tm - T0)), then t2 = rho L (V/A) / (h (Tm - T0)). Returns (t1, t1 + t2)."""
    t1 = rho * c * modulus / h * math.log((Tp - T0) / (Tm - T0)) if Tp > Tm else 0.0
    t2 = rho * L * modulus / (h * (Tm - T0))
    return t1, t1 + t2


# ------------------------------------------------------------------------------------------------------------ welding
def gauss_source_T(pts, t, Q, rho, c, k, v, a, b, cl, x0=0.0, t0=0.0, thin=None, n=4000):
    """Temperature rise (K) at points pts (P, 3) (m) at time t (s) of a Gaussian ellipsoid source of power Q (W)
    moving along +x at speed v (m/s) from x0 at time t0, centred on the surface z = 0 of a semi-infinite body z < 0
    (insulated surface): q = Q' exp(-3 x^2 / cl^2 - 3 y^2 / a^2 - 3 z^2 / b^2) restricted to z < 0 with the half
    ellipsoid holding Q (Goldak's double ellipsoid with c_f = c_r = cl, f_f = f_r = 1). By the image at z = 0 this is
    the full ellipsoid of power 2 Q in infinite space, and every instantaneous Gaussian stays Gaussian:
        dT = 2 Q dt' / (rho c) prod_i exp(-(x_i - xs_i)^2 / (2 s_i^2)) / sqrt(2 pi s_i^2),
        s_i^2 = sig_i^2 + 2 alpha (t - t'),  sig = (cl, a, b) / sqrt(6).
    thin = plate thickness d (m): the source is uniform through the thickness of an insulated plate (thin-plate
    line source; b unused) -> dT = Q dt' / (rho c d) prod_{x,y} (...).
    The time integral is taken with the substitution u = sqrt(t - t') (smooth at t' = t) by Gauss-Legendre."""
    P = np.atleast_2d(np.asarray(pts, float))
    alpha = k / (rho * c)
    T = t - t0
    if T <= 0:
        return np.zeros(len(P))
    # u = sqrt(t - t'), dt' = 2 u du, u in [0, sqrt(T)]; the integrand is smooth in u. Split into panels (the
    # integrand is sharp near u = 0 when the source is small).
    edges = np.sqrt(T) * np.concatenate([[0.0], np.geomspace(1e-4, 1.0, 40)])
    xg, wg = np.polynomial.legendre.leggauss(max(n // 40, 8))
    out = np.zeros(len(P))
    sig2 = np.array([cl, a, b if b else 1.0]) ** 2 / 6.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        u = 0.5 * (hi - lo) * xg + 0.5 * (hi + lo)
        w = 0.5 * (hi - lo) * wg * 2.0 * u
        tau = u * u                                   # t - t'
        xs = x0 + v * (T - tau)                       # source position at t'
        s2 = sig2[None, :] + 2.0 * alpha * tau[:, None]          # (G, 3)
        dx = P[None, :, 0] - xs[:, None]
        gx = np.exp(-dx ** 2 / (2 * s2[:, 0:1])) / np.sqrt(2 * np.pi * s2[:, 0:1])
        gy = np.exp(-P[None, :, 1] ** 2 / (2 * s2[:, 1:2])) / np.sqrt(2 * np.pi * s2[:, 1:2])
        if thin:
            g = gx * gy * Q / (rho * c * thin)
        else:
            gz = np.exp(-P[None, :, 2] ** 2 / (2 * s2[:, 2:3])) / np.sqrt(2 * np.pi * s2[:, 2:3])
            g = gx * gy * gz * 2.0 * Q / (rho * c)
        out += (w[:, None] * g).sum(axis=0)
    return out


def rosenthal_thick(xi, y, z, Q, k, alpha, v):
    """Rosenthal's quasi-steady moving point source on a semi-infinite body (power Q on the surface):
    T - T0 = Q / (2 pi k R) exp(-v (xi + R) / (2 alpha)), xi = x - v t (along the travel), R = sqrt(xi^2 + y^2 + z^2)."""
    R = np.sqrt(np.asarray(xi) ** 2 + np.asarray(y) ** 2 + np.asarray(z) ** 2)
    return Q / (2 * np.pi * k * R) * np.exp(-v * (xi + R) / (2 * alpha))


def rosenthal_thin(xi, y, Q, k, alpha, v, d):
    """Rosenthal's quasi-steady moving line source through a plate of thickness d:
    T - T0 = Q / (2 pi k d) exp(-v xi / (2 alpha)) K0(v r / (2 alpha)), r = sqrt(xi^2 + y^2)."""
    r = np.sqrt(np.asarray(xi) ** 2 + np.asarray(y) ** 2)
    return Q / (2 * np.pi * k * d) * np.exp(-v * np.asarray(xi) / (2 * alpha)) * k0(v * r / (2 * alpha))


# ---------------------------------------------------------------------------------------------- additive manufacturing
def layers_1d(L0, d, n_layers, dt_layer, T0, T_dep, alpha, t_end, n_grid=4001, n_modes=400):
    """Temperature along a bar built layer by layer (exact, 1-D): a substrate 0 < x < L0 at T0 from t = 0; layer k
    (k = 0 .. n_layers - 1, thickness d) is added on top at t = k dt_layer at T_dep; every end insulated. Between
    additions the field on [0, L] is the cosine series T = sum a_n cos(n pi x / L) exp(-alpha (n pi / L)^2 t) of the
    field just after the addition (coefficients by quadrature on a fine grid). Lengths and alpha in consistent units.
    Returns f(x) at t_end (vectorised) and the exact mean temperature of the bar at t_end (energy balance)."""
    events = [k * dt_layer for k in range(n_layers) if k * dt_layer <= t_end + 1e-12]
    L = L0
    xs = np.linspace(0.0, L, n_grid)
    T = np.full(n_grid, float(T0))
    t_prev = 0.0
    mean = float(T0)

    def advance(xs, T, L, tau):
        n = np.arange(n_modes)
        C = np.cos(np.outer(n, np.pi * xs / L))                    # (modes, grid)
        w = np.full(len(xs), xs[1] - xs[0])
        w[0] = w[-1] = 0.5 * w[0]
        a = (C * (T * w)[None, :]).sum(axis=1) * 2.0 / L
        a[0] *= 0.5
        a *= np.exp(-alpha * (n * np.pi / L) ** 2 * tau)
        return lambda x: a @ np.cos(np.outer(n, np.pi * np.asarray(x, float) / L))
    f = None
    for k, te in enumerate(events):
        if te > t_prev:
            f = advance(xs, T, L, te - t_prev)
        else:
            f = None
        Lp = L
        L = L0 + (k + 1) * d
        mean = (mean * Lp + d * T_dep) / L
        xs_new = np.linspace(0.0, L, n_grid)
        T_new = np.where(xs_new <= Lp, f(np.minimum(xs_new, Lp)) if f is not None else np.interp(xs_new, xs, T), T_dep)
        xs, T, t_prev = xs_new, T_new, te
    f = advance(xs, T, L, t_end - t_prev)
    return f, mean, L
