"""First-failure check of an orthotropic (composite) part from the stresses in material axes.

Strengths (MPa, all positive) in the study's ortho dict:
    Xt, Xc   tension / compression along the fibre (axis 1)
    Yt, Yc   tension / compression across the fibre (axes 2 and 3 - transversely isotropic strength)
    S12      shear in the planes containing the fibre (12 and 13)
    S23      shear in the transverse plane (0 = use S12)
Criteria (ortho["criterion"]):
    tsai_wu     F1 s1 + F2 (s2 + s3) + F11 s1^2 + F22 (s2^2 + s3^2) + F66 (t12^2 + t13^2) + F44 t23^2
                + 2 F12 s1 (s2 + s3) + 2 F23 s2 s3 = 1
                F1 = 1/Xt - 1/Xc, F11 = 1/(Xt Xc), F2 = 1/Yt - 1/Yc, F22 = 1/(Yt Yc), F66 = 1/S12^2, F44 = 1/S23^2,
                F12 = -0.5 sqrt(F11 F22), F23 = -0.5 F22  (the usual interaction terms when no biaxial test exists)
    max_stress  each stress component against its own strength, no interaction
Result: the strength ratio R = factor by which the loads can grow before first failure (failure when R < 1), and the
failure index 1 / R that is plotted. For Tsai-Wu R is the positive root of a R^2 + b R - 1 = 0 (a = quadratic terms,
b = linear terms), so it is a true load factor, not the raw polynomial value.
This is a first-failure estimate for a homogenised part: no progressive damage, no delamination, no free-edge
effects. No strength values are built in - enter the supplier's or measured values.
"""
from __future__ import annotations

import numpy as np

CRITERIA = {"tsai_wu": "Tsai-Wu", "max_stress": "Maximum stress"}
STRENGTH_KEYS = ("Xt", "Xc", "Yt", "Yc", "S12")
R_MAX = 1e6                      # strength ratio reported for an (almost) unloaded point


def has_strengths(o) -> bool:
    return bool(o) and all(float(o.get(k, 0) or 0) > 0 for k in STRENGTH_KEYS)


def material_stress(sig, o):
    """Rotate global stress tensors (N, 3, 3) into material axes (1 = fibre)."""
    from .ortho import axes
    R = axes(o)
    return np.einsum("ip,npq,jq->nij", R, np.asarray(sig, float), R)


def strength_ratio(sig_mat, o):
    """Strength ratio R (N,) for stresses in material axes (N, 3, 3), MPa."""
    s = np.asarray(sig_mat, float)
    Xt, Xc, Yt, Yc, S12 = (float(o[k]) for k in STRENGTH_KEYS)
    S23 = float(o.get("S23", 0) or 0) or S12
    s1, s2, s3 = s[:, 0, 0], s[:, 1, 1], s[:, 2, 2]
    t23, t13, t12 = s[:, 1, 2], s[:, 0, 2], s[:, 0, 1]
    crit = o.get("criterion", "tsai_wu")
    if crit == "max_stress":
        idx = np.max(np.stack([np.where(s1 >= 0, s1 / Xt, -s1 / Xc), np.where(s2 >= 0, s2 / Yt, -s2 / Yc),
                               np.where(s3 >= 0, s3 / Yt, -s3 / Yc), np.abs(t12) / S12, np.abs(t13) / S12,
                               np.abs(t23) / S23]), axis=0)
        with np.errstate(divide="ignore"):
            return np.minimum(np.where(idx > 0, 1.0 / idx, R_MAX), R_MAX)
    if crit != "tsai_wu":
        raise ValueError(f"Unknown failure criterion '{crit}'")
    F1, F11 = 1 / Xt - 1 / Xc, 1 / (Xt * Xc)
    F2, F22 = 1 / Yt - 1 / Yc, 1 / (Yt * Yc)
    F66, F44 = 1 / S12 ** 2, 1 / S23 ** 2
    F12, F23 = -0.5 * np.sqrt(F11 * F22), -0.5 * F22
    a = (F11 * s1 ** 2 + F22 * (s2 ** 2 + s3 ** 2) + F66 * (t12 ** 2 + t13 ** 2) + F44 * t23 ** 2
         + 2 * F12 * s1 * (s2 + s3) + 2 * F23 * s2 * s3)
    b = F1 * s1 + F2 * (s2 + s3)
    # a > 0 for any non-zero stress (the quadratic form is positive definite with these interaction terms)
    with np.errstate(divide="ignore", invalid="ignore"):
        R = np.where(a > 1e-300, (-b + np.sqrt(b * b + 4 * a)) / (2 * np.maximum(a, 1e-300)), R_MAX)
    return np.minimum(R, R_MAX)


def failure_index(nodes, tets, disp, o):
    """Nodal failure index 1 / R of a static solution (displacements -> stress with the orthotropic stiffness)."""
    from .ortho import C_tensor
    from .stress import nodal_stress
    sig, _ = nodal_stress(nodes, tets, disp, 1.0, 0.3, C_tensor(o))
    return 1.0 / strength_ratio(material_stress(sig, o), o)
