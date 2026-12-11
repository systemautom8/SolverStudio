"""Orthotropic (composite) elasticity: engineering constants in material axes, rotated to global axes.

Material axes: 1 = fibre direction (study.ortho["dir1"]), 2 = in-plane transverse (dir2, made orthogonal to
1), 3 = 1 x 2. Constants (E in GPa, G in GPa): E1 E2 E3 nu12 nu13 nu23 G12 G13 G23.
Units out: MPa (N/mm^2).
"""
from __future__ import annotations

import numpy as np

PRESETS = {   # homogenised unidirectional / fabric values (typical, textbook)
    "CFRP UD (T300/epoxy-like)": dict(E1=135, E2=10, E3=10, nu12=0.3, nu13=0.3, nu23=0.45, G12=5.0, G13=5.0, G23=3.45),
    "GFRP UD (E-glass/epoxy-like)": dict(E1=40, E2=10, E3=10, nu12=0.28, nu13=0.28, nu23=0.4, G12=4.0, G13=4.0, G23=3.5),
    "CFRP woven 0/90 (in-plane quasi-iso)": dict(E1=60, E2=60, E3=9, nu12=0.05, nu13=0.3, nu23=0.3, G12=4.5, G13=3.5, G23=3.5),
    "Wood (spruce, L-R-T)": dict(E1=11.0, E2=0.9, E3=0.5, nu12=0.37, nu13=0.42, nu23=0.47, G12=0.7, G13=0.6, G23=0.04),
}


def axes(o):
    d1 = np.asarray(o.get("dir1", [1, 0, 0]), float)
    d1 /= np.linalg.norm(d1)
    d2 = np.asarray(o.get("dir2", [0, 1, 0]), float)
    d2 = d2 - np.dot(d2, d1) * d1
    if np.linalg.norm(d2) < 1e-9:
        raise ValueError("Direction 2 must not be parallel to the fibre direction")
    d2 /= np.linalg.norm(d2)
    return np.vstack([d1, d2, np.cross(d1, d2)])          # rows: material axes in global coordinates


def local_C(o):
    """6x6 stiffness (Voigt: 11 22 33 23 13 12, engineering shear) in material axes, MPa."""
    E1, E2, E3 = (o[k] * 1000.0 for k in ("E1", "E2", "E3"))
    n12, n13, n23 = o["nu12"], o["nu13"], o["nu23"]
    G12, G13, G23 = (o[k] * 1000.0 for k in ("G12", "G13", "G23"))
    S = np.zeros((6, 6))
    S[0, 0], S[1, 1], S[2, 2] = 1 / E1, 1 / E2, 1 / E3
    S[0, 1] = S[1, 0] = -n12 / E1
    S[0, 2] = S[2, 0] = -n13 / E1
    S[1, 2] = S[2, 1] = -n23 / E2
    S[3, 3], S[4, 4], S[5, 5] = 1 / G23, 1 / G13, 1 / G12
    C = np.linalg.inv(S)
    if np.any(np.linalg.eigvalsh(C) <= 0):
        raise ValueError("The orthotropic constants are not physically admissible (stiffness not positive definite)")
    return C


_V = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]


def C_tensor(o):
    """4th-order stiffness tensor in GLOBAL axes, MPa (3,3,3,3)."""
    C6 = local_C(o)
    Cl = np.zeros((3, 3, 3, 3))
    for a, (i, j) in enumerate(_V):
        for b, (k, l) in enumerate(_V):
            v = C6[a, b]
            for (p, q) in {(i, j), (j, i)}:
                for (r, s) in {(k, l), (l, k)}:
                    Cl[p, q, r, s] = v
    R = axes(o)                                           # x_local = R x_global
    return np.einsum("ip,jq,kr,ls,ijkl->pqrs", R, R, R, R, Cl)
