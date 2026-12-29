"""Orthotropic (composite) elasticity: engineering constants in material axes, rotated to global axes.

Material axes: 1 = fibre direction (study.ortho["dir1"]), 2 = in-plane transverse (dir2, made orthogonal to
1), 3 = 1 x 2. Constants (E in GPa, G in GPa): E1 E2 E3 nu12 nu13 nu23 G12 G13 G23. "density" (kg/m^3) is the
composite's own; 0 or missing = the study material's (with_density).
Units out: MPa (N/mm^2).
"""
from __future__ import annotations

import numpy as np

# Typical values for a first estimate; PRESET_SOURCE says where each comes from (2026-12-25: they had no source, the
# fabric was called quasi-isotropic, which it is not, and the wood's nu13 was 0.42 against 0.467 in the handbook).
PRESETS = {
    "CFRP UD (T300/epoxy-like)": dict(E1=135, E2=10, E3=10, nu12=0.3, nu13=0.3, nu23=0.45, G12=5.0, G13=5.0, G23=3.45,
                                      density=1600.0),
    "GFRP UD (E-glass/epoxy-like)": dict(E1=40, E2=8, E3=8, nu12=0.25, nu13=0.25, nu23=0.4, G12=4.0, G13=4.0, G23=2.86,
                                         density=1900.0),
    "CFRP plain-weave fabric 0/90": dict(E1=63.78, E2=63.78, E3=11.38, nu12=0.031, nu13=0.329, nu23=0.329, G12=4.82,
                                         G13=4.97, G23=4.97, density=1600.0),
    "Wood (Sitka spruce: 1 along the grain, 2 radial, 3 tangential)": dict(
        E1=11.88, E2=0.927, E3=0.511, nu12=0.372, nu13=0.467, nu23=0.435, G12=0.760, G13=0.725, G23=0.0356,
        density=448.0),
}
_PC = ("performance-composites.com, Mechanical Properties of Carbon Fibre Composite Materials (typical, 60 % fibre by "
       "volume, for reference only)")
PRESET_SOURCE = {
    "CFRP UD (T300/epoxy-like)": "E1, E2, G12, \u03bd12, density: " + _PC + ", standard carbon UD; \u03bd23 assumed.",
    "GFRP UD (E-glass/epoxy-like)": "E1, E2, G12, \u03bd12, density: " + _PC + ", E-glass UD; \u03bd23 from the glass "
                                    "plies of NASA TM-107331, table III.",
    # density: the standard carbon fabric of _PC
    "CFRP plain-weave fabric 0/90": "R. A. Naik, NASA CR-194930 (1994), table 2: AS4/3501-6 plain weave, 64 % fibre, "
                                    "finite element row (measured E1 61.9 GPa).",
    # E_L = 1.1 x the bending modulus (p. 5-2); density = 0.40 x 1.12 at 12 % moisture (chapter 4)
    "Wood (Sitka spruce: 1 along the grain, 2 radial, 3 tangential)":
        "Wood Handbook FPL-GTR-282 (2021), tables 5-1, 5-2, 5-3a: clear wood at 12 % moisture; boards with knots are "
        "much weaker.",
}


def with_density(study):
    """The study with the composite's own density in place of its material's. Weight and natural frequencies read
    study.material["density"]; until 2026-12-25 that was the material the study started with (steel, 7850 kg/m^3): a
    carbon part weighed five times too much and vibrated 2.2 times too slowly, and no word of it in the window."""
    rho = float((getattr(study, "ortho", None) or {}).get("density", 0) or 0)
    if not rho > 0 or float((study.material or {}).get("density", 0) or 0) == rho:
        return study
    import copy
    st = copy.copy(study)
    st.material = dict(study.material, density=rho)
    st.body_materials = {}                               # one composite for every body (preflight refuses others)
    return st


def density_text(study) -> str:
    """Which density the weight and the frequencies use, in plain words."""
    rho = float((study.ortho or {}).get("density", 0) or 0)
    if rho > 0:
        return f"Weight and frequencies use the composite's density, {rho:g} kg/m\u00b3."
    m = study.material or {}
    return (f"Weight and frequencies use the density of the study material ({m.get('name', '?')}, "
            f"{float(m.get('density', 0) or 0):g} kg/m\u00b3), not of the composite: enter its density in Composite.")


def axes(o):
    d1 = np.array(o.get("dir1", [1, 0, 0]), float)
    d2 = np.array(o.get("dir2", [0, 1, 0]), float)
    # (0, 0, 0) gave directions that are not numbers, and the run ended in an error of the solver (2026-12-25)
    if not np.linalg.norm(d1) > 1e-12 or not np.linalg.norm(d2) > 1e-12:
        raise ValueError("Composite: give the fibre direction and direction 2 a length - (0, 0, 0) is no direction.")
    d1 /= np.linalg.norm(d1)
    d2 = d2 - np.dot(d2, d1) * d1
    if np.linalg.norm(d2) < 1e-9:
        raise ValueError("Direction 2 must not be parallel to the fibre direction")
    d2 /= np.linalg.norm(d2)
    return np.vstack([d1, d2, np.cross(d1, d2)])          # rows: material axes in global coordinates


def local_C(o):
    """6x6 stiffness (Voigt: 11 22 33 23 13 12, engineering shear) in material axes, MPa."""
    if min(o[k] for k in ("E1", "E2", "E3", "G12", "G13", "G23")) <= 0:
        raise ValueError("Composite: the moduli E and G must be positive.")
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
