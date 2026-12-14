"""Exact answers of the 3-D magnetostatic benchmarks (tests/bench_mag3d.py; derivations in docs/research_mag3d.md).

All of them are l = 1 (uniform / dipole) solutions of Laplace's equation for the scalar potential, including the
outer sphere of the study's air region (radius R) where B . n is held (n x A given): so they are the exact answers of
the problem the solvers actually solve, and the R -> infinity limits are the textbook ones.
"""
from __future__ import annotations

import numpy as np

MU0 = 4e-7 * np.pi


def _sphere_coeffs(a, R, mu_r, Br, B0):
    """Sphere radius a (mu_r, remanence Br along z) at the centre of a sphere R with B_r = B0 cos(theta) held on it.
    Potential psi = -C r cos inside, -(D r + E / r^2) cos in the shell (H = -grad psi; uniform H inside = C z^)."""
    H0 = B0 / MU0
    # unknowns C, D, E:  C a = D a + E / a^2 ;  mu0 mu_r C + Br = mu0 (D - 2 E / a^3) ;  D - 2 E / R^3 = H0
    A = np.array([[a, -a, -1.0 / a ** 2],
                  [MU0 * mu_r, -MU0, 2 * MU0 / a ** 3],
                  [0.0, 1.0, -2.0 / R ** 3]])
    rhs = np.array([0.0, -Br, H0])
    return np.linalg.solve(A, rhs)


def sphere_B_inside(a, R, mu_r=1.0, Br=0.0, B0=0.0):
    """B (T, along z) inside the sphere - uniform. R = inf: 3 mu_r B0 / (mu_r + 2) for a soft sphere in B0,
    2 Br / (mu_r + 2) for a magnet (mu_r = 1: 2/3 Br)."""
    if not np.isfinite(R):
        return (3 * mu_r * B0 + 2 * Br) / (mu_r + 2)
    C, _D, _E = _sphere_coeffs(a, R, mu_r, Br, B0)
    return MU0 * mu_r * C + Br


def sphere_B_outside(a, R, mu_r, Br, B0, pts):
    """B (T) at points (m, centre at 0, z axis) in the air shell a < r < R."""
    C, D, E = _sphere_coeffs(a, R, mu_r, Br, B0)
    p = np.atleast_2d(pts)
    r = np.linalg.norm(p, axis=1)
    z = p[:, 2]
    # psi = -(D z + E z / r^3);  H = -grad psi = D z^ + E (z^ / r^3 - 3 z p / r^5)
    H = np.zeros_like(p)
    H[:, 2] = D + E / r ** 3
    H -= (3 * E * z / r ** 5)[:, None] * p
    return MU0 * H


def sphere_energy(a, R, mu_r=1.0, Br=0.0, B0=0.0):
    """Stored energy (J) in r < R by the study's definition: integral mu |H|^2 / 2 (linear material and magnets,
    measured from H = 0; air mu0 |H|^2 / 2)."""
    C, D, E = _sphere_coeffs(a, R, mu_r, Br, B0)
    w_in = 0.5 * MU0 * mu_r * C * C * (4.0 / 3.0) * np.pi * a ** 3
    # shell: psi = -g(r) cos, g = D r + E / r^2: integral |H|^2 dOmega = 4 pi / 3 (g'^2 + 2 g^2 / r^2)
    r = np.linspace(a, R, 200001)
    g = D * r + E / r ** 2
    gp = D - 2 * E / r ** 3
    f = (4 * np.pi / 3) * (gp ** 2 + 2 * (g / r) ** 2) * r ** 2
    w_out = 0.5 * MU0 * np.trapezoid(f, r)
    return float(w_in + w_out)


def thick_coil_center(J, a1, a2, L, R=np.inf):
    """B (T) at the centre of a thick solenoid (current density J A/m^2, radii a1 < a2, length L, m): the textbook
    B = mu0 J (L/2) ln((a2 + sqrt(a2^2 + (L/2)^2)) / (a1 + sqrt(a1^2 + (L/2)^2))), less the uniform image field of
    the outer sphere R where B . n = 0 (only the dipole moment m = J pi (a2^3 - a1^3) L / 3 reaches the centre):
    -2 mu0 m / (4 pi R^3)."""
    b = L / 2
    Bc = MU0 * J * b * np.log((a2 + np.hypot(a2, b)) / (a1 + np.hypot(a1, b)))
    if np.isfinite(R):
        m = J * np.pi * (a2 ** 3 - a1 ** 3) / 3.0 * L
        Bc -= 2 * MU0 * m / (4 * np.pi * R ** 3)
    return float(Bc)


def magnet_spheres_force(Br, a, d):
    """Force (N) between two identical spheres (radius a, m) magnetised uniformly along the line of centres (Br, T,
    mu_r = 1), centres d apart: their outside fields are exactly dipole fields of m = Br V / mu0, and the force between
    them is exactly the dipole force F = 3 mu0 m^2 / (2 pi d^4) (attracting)."""
    m = Br * (4.0 / 3.0) * np.pi * a ** 3 / MU0
    return float(3 * MU0 * m * m / (2 * np.pi * d ** 4))


def _bisect(f, lo, hi, n=200):
    flo = f(lo)
    for _ in range(n):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if (fm > 0) == (flo > 0):
            lo, flo = mid, fm
        else:
            hi = mid
    return 0.5 * (lo + hi)


def sphere_nonlinear_B_inside(a, R, curve, B0):
    """B (T) inside a sphere of a soft material with the B-H curve `curve` (bh.BHCurve) in the applied field B0, outer
    sphere R with B_r = B0 cos(theta): the field inside stays uniform (the l = 1 solution satisfies the nonlinear
    law point by point), so H_in = C solves B(C) = mu0 (D - 2 E / a^3) with E = (C - H0) / (1/a^3 + 2/R^3),
    D = C - E / a^3 (R = inf: B(H) = mu0 (3 H0 - 2 H))."""
    H0 = B0 / MU0
    inv_R3 = 0.0 if not np.isfinite(R) else 1.0 / R ** 3

    def B_of_H(h):
        return _bisect(lambda b: float(curve.H_of(b)) - h, 0.0, 10.0 + MU0 * h, 120)

    def f(C):
        E = (C - H0) / (1.0 / a ** 3 + 2 * inv_R3)
        D = C - E / a ** 3
        return B_of_H(C) - MU0 * (D - 2 * E / a ** 3)
    C = _bisect(f, 0.0, H0, 200)
    return B_of_H(C)
