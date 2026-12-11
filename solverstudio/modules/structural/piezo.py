"""Piezoelectric / pyroelectric material data and the tensors both solvers use.

Stress-charge form, poled ceramic (transversely isotropic, class 6mm), poling axis = local 3:
    sigma = C : (eps - alpha dT) - e^T . E          D = e : (eps - alpha dT) + kappa . E + p dT        E = -grad(phi)
`pyro` is the total (constant-stress) pyroelectric coefficient, the one measured on a free sample and given in
datasheets; a mechanically free, short-circuited sample therefore releases exactly p dT of charge per unit area.

Solver units (consistent with mm, N, MPa, V): C in MPa, e in N/(V mm) = 1e-3 x C/m^2, kappa in mC/(V mm) = F/m,
charge in mC, D in mC/mm^2.
"""
from __future__ import annotations

import numpy as np

EPS0 = 8.8541878128e-12

# Typical published constants of poled PZT ceramics (constant-field stiffness, constant-strain permittivity).
# They vary by supplier and batch: check them against the datasheet of the actual material.
PRESETS = {
    "PZT-5H (soft, typical)": dict(c11=126.0, c12=79.5, c13=84.1, c33=117.0, c44=23.0, e31=-6.5, e33=23.3, e15=17.0,
                                   eps11=1700.0, eps33=1470.0, density=7500.0, pyro=-380.0, alpha=4.0),
    "PZT-5A (soft, typical)": dict(c11=121.0, c12=75.4, c13=75.2, c33=111.0, c44=21.1, e31=-5.4, e33=15.8, e15=12.3,
                                   eps11=916.0, eps33=830.0, density=7750.0, pyro=-270.0, alpha=4.0),
    "PZT-4 (hard, typical)": dict(c11=139.0, c12=77.8, c13=74.3, c33=115.0, c44=25.6, e31=-5.2, e33=15.1, e15=12.7,
                                  eps11=730.0, eps33=635.0, density=7500.0, pyro=-270.0, alpha=4.0),
}
# units of the entries above: c GPa, e C/m^2, eps relative, density kg/m^3, pyro uC/(m^2 K), alpha 1e-6 /K
DEFAULT = "PZT-5H (soft, typical)"

_V = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]


def axes(direction):
    """Rows = local axes (1, 2, 3) in global coordinates; local 3 = poling direction."""
    d3 = np.asarray(direction, float)
    d3 = d3 / np.linalg.norm(d3)
    t = np.array([1.0, 0.0, 0.0]) if abs(d3[0]) < 0.9 else np.array([0.0, 1.0, 0.0])
    d1 = t - np.dot(t, d3) * d3
    d1 /= np.linalg.norm(d1)
    return np.vstack([d1, np.cross(d3, d1), d3])


def local_matrices(pz):
    """(C 6x6 MPa, e 3x6 N/(V mm), kappa 3x3 F/m) in material axes, Voigt order 11 22 33 23 13 12."""
    c11, c12, c13, c33, c44 = (pz[k] * 1000.0 for k in ("c11", "c12", "c13", "c33", "c44"))
    c66 = 0.5 * (c11 - c12)
    C = np.array([[c11, c12, c13, 0, 0, 0], [c12, c11, c13, 0, 0, 0], [c13, c13, c33, 0, 0, 0],
                  [0, 0, 0, c44, 0, 0], [0, 0, 0, 0, c44, 0], [0, 0, 0, 0, 0, c66]], float)
    if np.any(np.linalg.eigvalsh(C) <= 0):
        raise ValueError("The elastic constants are not physically admissible (stiffness not positive definite)")
    e = np.zeros((3, 6))
    e[2, 0] = e[2, 1] = pz["e31"] * 1e-3
    e[2, 2] = pz["e33"] * 1e-3
    e[1, 3] = e[0, 4] = pz["e15"] * 1e-3
    k = np.diag([pz["eps11"], pz["eps11"], pz["eps33"]]) * EPS0
    return C, e, k


def d_matrix(pz):
    """Strain-charge coefficients d = e S (3x6, mm/V = 1e3 x m/V... returned in m/V = C/N)."""
    C, e, _ = local_matrices(pz)
    return (e @ np.linalg.inv(C)) * 1e-3                     # N/(V mm) / MPa = mm/V  ->  m/V (= C/N)


def tensors(pz, direction=(0, 0, 1), dT=0.0):
    """Global-axis tensors for the solvers, as nested lists (JSON): C (3,3,3,3), e (3,3,3) with e[k][i][j],
    kappa (3,3), s0 (3,3) = thermal stress C : alpha dT, d0 (3,) = D offset (p - e : alpha) dT."""
    C6, e6, kl = local_matrices(pz)
    Cl = np.zeros((3, 3, 3, 3))
    el = np.zeros((3, 3, 3))
    for a, (i, j) in enumerate(_V):
        for b, (k, l) in enumerate(_V):
            for (p, q) in {(i, j), (j, i)}:
                for (r, s) in {(k, l), (l, k)}:
                    Cl[p, q, r, s] = C6[a, b]
        for k in range(3):
            el[k, i, j] = el[k, j, i] = e6[k, a]
    R = axes(direction)
    C = np.einsum("ip,jq,kr,ls,ijkl->pqrs", R, R, R, R, Cl)
    e = np.einsum("kp,iq,jr,kij->pqr", R, R, R, el)
    kap = np.einsum("ip,jq,ij->pq", R, R, kl)
    al = float(pz.get("alpha", 0.0)) * 1e-6
    eth = al * float(dT) * np.eye(3)                         # isotropic thermal strain
    s0 = np.einsum("ijkl,kl->ij", C, eth)
    p3 = float(pz.get("pyro", 0.0)) * 1e-6 * 1e-3            # uC/m^2K -> C/m^2K -> mC/mm^2 K
    d0 = R[2] * p3 * float(dT) - np.einsum("kij,ij->k", e, eth)
    return {"C": C.tolist(), "e": e.tolist(), "kappa": kap.tolist(), "s0": s0.tolist(), "d0": d0.tolist()}
