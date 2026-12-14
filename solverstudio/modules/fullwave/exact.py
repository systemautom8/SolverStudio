"""Exact answers for the full-wave benchmarks (docs/research_fullwave.md quotes every formula with its source).

* Mie series: plane-wave scattering by a sphere - perfectly conducting or dielectric (complex eps_r allowed).
  Bohren & Huffman's coefficients a_n, b_n and amplitude functions S1, S2; checked against Wiscombe's published
  MIEV0 test values (tests/bench_fullwave.py M0).
* Cavity resonances: rectangular box (TE/TM mnp), circular cylinder (Bessel zeros), sphere (spherical Bessel zeros);
  the wall-loss Q of the rectangular TE101 mode (Pozar).
"""
from __future__ import annotations

import numpy as np
from scipy import special as sp

C0 = 299792458.0                    # m/s (exact)
MU0 = 1.25663706127e-6              # N/A^2 (CODATA 2022)
ETA0 = MU0 * C0


# --------------------------------------------------------------------------------------------- Mie
def _psi(n, z):
    return z * sp.spherical_jn(n, z)


def _dpsi(n, z):
    return sp.spherical_jn(n, z) + z * sp.spherical_jn(n, z, derivative=True)


def _xi(n, z):
    return z * (sp.spherical_jn(n, z) + 1j * sp.spherical_yn(n, z))


def _dxi(n, z):
    h = sp.spherical_jn(n, z) + 1j * sp.spherical_yn(n, z)
    dh = sp.spherical_jn(n, z, derivative=True) + 1j * sp.spherical_yn(n, z, derivative=True)
    return h + z * dh


def mie_coefficients(x, m=None):
    """a_n, b_n (n = 1..N) for size parameter x = k a and relative refractive index m = sqrt(eps_r mu_r)
    (None = perfect conductor). Bohren & Huffman eq. 4.53 (with mu = 1); conductor limit m -> infinity."""
    nmax = int(np.ceil(x + 4.05 * x ** (1 / 3) + 2)) + 2
    n = np.arange(1, nmax + 1)
    if m is None:
        a = _dpsi(n, x) / _dxi(n, x)
        b = _psi(n, x) / _xi(n, x)
        return a, b
    mx = m * x
    pm, dpm = _psi(n, mx), _dpsi(n, mx)
    a = (m * pm * _dpsi(n, x) - _psi(n, x) * dpm) / (m * pm * _dxi(n, x) - _xi(n, x) * dpm)
    b = (pm * _dpsi(n, x) - m * _psi(n, x) * dpm) / (pm * _dxi(n, x) - m * _xi(n, x) * dpm)
    return a, b


def mie_efficiencies(x, m=None):
    """(Q_ext, Q_sca, Q_back) - Bohren & Huffman eq. 4.61, 4.62 and the backscatter efficiency
    |sum (2n+1)(-1)^n (a_n - b_n)|^2 / x^2 (= sigma_back / (pi a^2))."""
    a, b = mie_coefficients(x, m)
    n = np.arange(1, len(a) + 1)
    qext = 2 / x ** 2 * np.sum((2 * n + 1) * np.real(a + b))
    qsca = 2 / x ** 2 * np.sum((2 * n + 1) * (np.abs(a) ** 2 + np.abs(b) ** 2))
    qb = np.abs(np.sum((2 * n + 1) * (-1.0) ** n * (a - b))) ** 2 / x ** 2
    return float(qext), float(qsca), float(qb)


def mie_s12(x, m, theta):
    """Amplitude functions S1(theta), S2(theta) (theta = scattering angle from the forward direction)."""
    a, b = mie_coefficients(x, m)
    mu = np.cos(np.asarray(theta, float))
    S1 = np.zeros_like(mu, complex)
    S2 = np.zeros_like(mu, complex)
    pim1, pim2 = np.zeros_like(mu), np.zeros_like(mu)          # pi_{n-1}, pi_{n-2}
    for k in range(1, len(a) + 1):
        pi_n = np.ones_like(mu) if k == 1 else ((2 * k - 1) / (k - 1)) * mu * pim1 - (k / (k - 1)) * pim2
        tau = k * mu * pi_n - (k + 1) * pim1
        pim2, pim1 = pim1, pi_n
        c = (2 * k + 1) / (k * (k + 1))
        S1 += c * (a[k - 1] * pi_n + b[k - 1] * tau)
        S2 += c * (a[k - 1] * tau + b[k - 1] * pi_n)
    return S1, S2


def mie_rcs(radius, f_hz, theta, eps_r=None, plane="E"):
    """Bistatic radar cross-section (same unit as radius^2) of a sphere at the scattering angle theta (rad from the
    forward direction), in the E-plane (the plane holding the incident E: |S2|) or the H-plane (|S1|):
    sigma = 4 pi |S|^2 / k^2. eps_r None = perfect conductor."""
    k = 2 * np.pi * f_hz / C0
    if np.ndim(radius) == 0 and radius > 1e-1:          # given in mm
        k = k / 1000.0
    x = k * radius
    m = None if eps_r is None else np.sqrt(complex(eps_r))
    S1, S2 = mie_s12(x, m, theta)
    S = S2 if plane == "E" else S1
    return 4 * np.pi * np.abs(S) ** 2 / k ** 2


def mie_monostatic(radius, f_hz, eps_r=None):
    """Backscatter (monostatic) RCS of a sphere, same unit as radius^2."""
    k = 2 * np.pi * f_hz / C0
    if radius > 1e-1:
        k = k / 1000.0
    x = k * radius
    return mie_efficiencies(x, None if eps_r is None else np.sqrt(complex(eps_r)))[2] * np.pi * radius ** 2


# --------------------------------------------------------------------------------------------- cavities
def rect_modes(a, b, d, eps_r=1.0, n=6):
    """Resonances (Hz; a, b, d in m) of a rectangular cavity with perfectly conducting walls, lowest first:
    f = c / (2 pi sqrt(eps_r)) sqrt((m pi / a)^2 + (n pi / b)^2 + (p pi / d)^2); TE_mnp (p >= 1, m + n >= 1) and
    TM_mnp (m, n >= 1) - each listed once per field pattern (a TE and a TM mode at one frequency count twice)."""
    out = []
    for m in range(0, 6):
        for nn in range(0, 6):
            for p in range(0, 6):
                f = C0 / (2 * np.sqrt(eps_r)) * np.sqrt((m / a) ** 2 + (nn / b) ** 2 + (p / d) ** 2)
                if p >= 1 and m + nn >= 1:
                    out.append((f, f"TE{m}{nn}{p}"))
                if m >= 1 and nn >= 1:
                    out.append((f, f"TM{m}{nn}{p}"))
    out.sort()
    return out[:n]


def rect_te101_q(a, b, d, sigma, eps_r=1.0):
    """Conductor Q of the TE101 mode of an air-filled rectangular cavity (Pozar, Microwave Engineering 4th ed.,
    eq. 6.46): Q_c = (k a d)^3 b eta / (2 pi^2 Rs) / (2 a^3 b + 2 b d^3 + a^3 d + a d^3), Rs = sqrt(omega mu0 / 2 sigma)."""
    f = C0 / (2 * np.sqrt(eps_r)) * np.sqrt((1 / a) ** 2 + (1 / d) ** 2)
    k = 2 * np.pi * f * np.sqrt(eps_r) / C0
    rs = np.sqrt(2 * np.pi * f * MU0 / (2 * sigma))
    eta = ETA0 / np.sqrt(eps_r)
    return (k * a * d) ** 3 * b * eta / (2 * np.pi ** 2 * rs) / (2 * a ** 3 * b + 2 * b * d ** 3 + a ** 3 * d + a * d ** 3)


def cylinder_modes(R, d, eps_r=1.0, n=6):
    """Resonances (Hz; R, d in m) of a closed circular cylinder: TM_nmp k^2 = (x_nm / R)^2 + (p pi / d)^2 (x_nm the
    m-th zero of J_n), TE_nmp k^2 = (x'_nm / R)^2 + (p pi / d)^2 (zeros of J_n', p >= 1). Modes with n >= 1 are
    doubly degenerate (cos / sin) and listed twice."""
    out = []
    for nn in range(0, 5):
        z = sp.jn_zeros(nn, 3)
        zp = sp.jnp_zeros(nn, 3)
        for mm in range(3):
            for p in range(0, 4):
                deg = 1 if nn == 0 else 2
                kk = np.sqrt((z[mm] / R) ** 2 + (p * np.pi / d) ** 2)
                out += [(C0 * kk / (2 * np.pi * np.sqrt(eps_r)), f"TM{nn}{mm + 1}{p}")] * deg
                if p >= 1:
                    kk = np.sqrt((zp[mm] / R) ** 2 + (p * np.pi / d) ** 2)
                    out += [(C0 * kk / (2 * np.pi * np.sqrt(eps_r)), f"TE{nn}{mm + 1}{p}")] * deg
    out.sort()
    return out[:n]


def sphere_modes(R, eps_r=1.0, n=6):
    """Resonances (Hz; R in m) of a spherical cavity: TM_n: [r j_n(kr)]' = 0 at r = R; TE_n: j_n(kR) = 0; each
    (2n+1)-fold degenerate."""
    from scipy.optimize import brentq
    out = []
    for nn in range(1, 4):
        g_te = lambda z, nn=nn: sp.spherical_jn(nn, z)
        g_tm = lambda z, nn=nn: _dpsi(nn, z)
        for g, nm in ((g_te, "TE"), (g_tm, "TM")):
            zs = np.linspace(0.5, 12, 2000)
            v = g(zs)
            for i in range(len(zs) - 1):
                if v[i] * v[i + 1] < 0:
                    r = brentq(g, zs[i], zs[i + 1])
                    out += [(C0 * r / R / (2 * np.pi * np.sqrt(eps_r)), f"{nm}{nn}")] * (2 * nn + 1)
    out.sort()
    return out[:n]
