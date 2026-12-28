"""Published Johnson-Cook data: failure (damage) constants D1-D5 and, for two benchmark metals, the full strength set.

Read 2026-12-10; quotes and URLs in docs/research_failure_creep_corrosion.md (rows 1.1-1.24).

Failure strain (Johnson & Cook 1985), sigma* = mean stress / von Mises stress (tension positive):
    eps_f = [D1 + D2 exp(D3 sigma*)] [1 + D4 ln(epsdot_p / epsdot_0)] [1 + D5 T*],   T* = (T - T_r)/(T_melt - T_r)
damage D = sum(d eps_p / eps_f), the element is deleted at D = 1. Radioss /FAIL/JOHNSON writes sigma* the same way
("sigma* = sigma_m/sigma_VM = -p/sigma_VM"), so published sets with D3 < 0 go in unchanged - checked on the solver
itself by tests/bench_jc_failure.py (three homogeneous stress states against this formula).
The original model holds eps_f constant beyond sigma* = 1.5 (spall); EPSF_MIN carries that floor.

Strength (Johnson & Cook 1983): sigma_y = (A + B eps_p^n) (1 + C ln(epsdot_p / epsdot_0)) (1 - T*^m), adiabatic.
"""
from __future__ import annotations

import math

# failure sets for the library alloys (strength stays the library's own fit). 'proxy': measured on a similar grade.
_OFHC_D = (0.54, 4.89, -3.03, 0.014, 1.12)
_MILD_D = (0.1152, 1.0116, -1.7684, -0.05279, 0.5262)
_4340_D = (0.05, 3.44, -2.12, 0.002, 0.61)
_SEO_304 = dict(D=(1.21, 1.44, -2.74, -0.02, 0.0), eps0=1e-3,
                src="Seo et al. 2022 (Nucl. Eng. Technol. 54:2386), smooth and notched bars; D5 not determined (0)")
FAIL = {
    "Aluminum 6061-T6": dict(D=(-0.77, 1.45, -0.47, 0.0, 1.60), eps0=1.0,
                             src="LLNL UCRL-JC-134118 (2001), Table 1 - its authors say it over-predicts failure"),
    "Titanium Ti-6Al-4V, annealed": dict(D=(-0.09, 0.25, -0.5, 0.014, 3.87), eps0=1.0,
                                         src="Johnson, NSWC 1985, in FAA DOT/FAA/AR-00/25 Table 6"),
    "AISI 304 Stainless, annealed": _SEO_304,
    "AISI 304L Stainless, annealed": dict(_SEO_304, src="proxy: AISI 304, " + str(_SEO_304["src"])),
    "Copper C11000, annealed": dict(D=_OFHC_D, eps0=1.0,
                                    src="proxy: OFHC copper, Johnson & Cook 1985 (as reproduced by Liu et al. 2019)"),
    "AISI 1018 Steel, cold drawn": dict(D=_MILD_D, eps0=1.0,
                                        src="proxy: mild steel, Iqbal et al. (via Memic & Catovic 2024, secondary)"),
    "AISI 1020 Steel, hot rolled": dict(D=_MILD_D, eps0=1.0,
                                        src="proxy: mild steel, Iqbal et al. (via Memic & Catovic 2024, secondary)"),
    "AISI 4140 Steel, Q&T": dict(D=_4340_D, eps0=1.0,
                                 src="proxy: 4340 steel, Johnson & Cook 1985 (via Banerjee 2012, Memic 2024)"),
}

# full published sets: strength + failure + the data the adiabatic temperature needs (two Taylor-bar metals)
FULL = {
    "OFHC copper (Johnson-Cook 1983/85)": dict(
        rho=8960.0, cp=383.0, T_melt=1356.0, T_room=298.0, A=90.0, B=292.0, n=0.31, C=0.025, m=1.09, eps0=1.0,
        D=_OFHC_D, eps0_f=1.0, E=115.0, nu=0.31,
        src="Johnson & Cook 1983 (strength, rho, cp, T_melt) and 1985 (D1-D5); E and nu: the library's copper; "
            "room temperature 298 K as in FAA DOT/FAA/AR-00/25"),
    "Armco iron (Johnson-Cook 1983/85)": dict(
        rho=7890.0, cp=452.0, T_melt=1811.0, T_room=298.0, A=175.0, B=380.0, n=0.32, C=0.060, m=0.55, eps0=1.0,
        D=(-2.20, 5.43, -0.47, 0.016, 0.63), eps0_f=1.0, E=205.0, nu=0.29,
        src="Johnson & Cook 1983 (strength, rho, cp, T_melt); D1-D5 as carried in the Ansys Autodyn library "
            "(Memic & Catovic 2024, secondary); E and nu: the library's 1018 steel; room temperature 298 K"),
}

# brittle materials: an element breaks off when its largest principal stress reaches the tensile strength (MPa) -
# /FAIL/GENE1 SigP1_max. Read 2026-12-10, quotes and URLs in docs/research_rf_brittle.md (B2).
BRITTLE = {
    "Glass (soda-lime), elastic": (45.0, "bending strength of annealed float glass under a slow load, characteristic "
                                         "value: AGC citing EN 572-1"),
}
# what that one number leaves out: modulus of rupture of weathered, in-service annealed glass, 60 s load, surface not
# edge: Pilkington North America, Technical Bulletin ATS-129, "Properties of soda-lime silica float glass", 04/2025, p. 1
SCATTER = {"Glass (soda-lime), elastic": " Real panes scatter: under a slow load half of them break at 41 MPa, 8 in "
                                         "1,000 already at 19 MPa, breaks from a cut edge not counted."}


def brittle_strength(name: str, mat: dict | None = None):
    """(tensile strength MPa, source) of a brittle material, or None. The material's own 'brittle_mpa' counts (0 = it
    never breaks); the name only for a study saved before the material carried that number. (2026-12-25: the name came
    first, so a value of one's own under the library's name was ignored, and a renamed glass did not break.)"""
    if mat is None or mat.get("brittle_mpa") is None:
        return BRITTLE.get(name)
    own = float(mat["brittle_mpa"])
    if own <= 0:
        return None
    return (own, BRITTLE[name][1] if name in BRITTLE and own == BRITTLE[name][0] else "the material's own data")


SPALL_TRIAX = 1.5            # beyond this sigma* the original model holds eps_f constant
EPSF_FLOOR = 0.01            # sets with D1 < 0 go negative at high triaxiality; the floor keeps eps_f positive


def failure_strain(D, triax, rate_ratio=1.0, t_star=0.0):
    """eps_f of the Johnson-Cook failure model (no floor)."""
    d1, d2, d3, d4, d5 = D
    return ((d1 + d2 * math.exp(d3 * triax)) * (1.0 + d4 * math.log(max(rate_ratio, 1e-300)))
            * (1.0 + d5 * t_star))


def epsf_min(D):
    """The spall floor: eps_f at sigma* = 1.5 (reference rate, room temperature), at least EPSF_FLOOR."""
    return max(failure_strain(D, SPALL_TRIAX), EPSF_FLOOR)


def fail_set(name: str):
    """(D, reference strain rate 1/s, source) for a material name, or None."""
    if name in FULL:
        f = FULL[name]
        return f["D"], f["eps0_f"], f["src"]
    f = FAIL.get(name)
    return (f["D"], f["eps0"], f["src"]) if f else None


def full_set(name: str):
    return FULL.get(name)
