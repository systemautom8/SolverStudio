"""Material library.

Values are nominal handbook values for the named grade/temper, entered in
user units (density kg/m^3, E GPa, yield/UTS MPa). eps_u is the uniform true
strain at UTS (the impact solvers draw their hardening curve through these
three numbers: impactstudio/hardening.py). They are generic starting values:
for a real design check, replace them with data for your supplier's lot (the
dialog lets you edit every field).
"""
from __future__ import annotations

import math
import re
from dataclasses import dataclass, asdict, field


@dataclass
class Material:
    name: str
    density: float          # kg/m^3
    E: float                # GPa
    nu: float
    yield_mpa: float        # 0.2 % yield, MPa (0 => elastic only)
    uts_mpa: float          # ultimate tensile strength, MPa
    eps_u: float            # true uniform strain at UTS
    fail_strain: float = 0.0  # plastic strain at which elements erode (0 = off)
    category: str = "Metal"
    note: str = ""
    k_wmk: float = 0.0        # thermal conductivity W/m K (0 = unknown)
    alpha: float = 0.0        # thermal expansion coefficient 1/K (0 = unknown)
    cp: float = 0.0           # specific heat J/(kg K) (0 = unknown)

    def to_dict(self):
        return asdict(self)

    @staticmethod
    def from_dict(d):
        # ignore fields this class does not know (material dicts are shared between modules that may carry
        # extra properties, e.g. the thermal conductivity k_wmk)
        known = Material.__dataclass_fields__
        m = Material(**{k: v for k, v in d.items() if k in known})
        m.category = clean_category(m.category)        # studies saved before 2026-12-13 carry a prefix
        return m


def clean_category(cat):
    """A material category without the program prefix older versions put on it."""
    cat = str(cat or "")
    for old, new in (("SOLIDWORKS DIN: ", "DIN: "), ("SOLIDWORKS: ", ""), ("ImpactStudio: ", "")):
        if cat.startswith(old):
            return new + cat[len(old):]
    return cat


def _m(name, rho, E, nu, sy, su, eu, ef, cat, note=""):
    return Material(name, rho, E, nu, sy, su, eu, ef, cat, note)


LIBRARY: dict[str, Material] = {m.name: m for m in [
    # Steels
    _m("AISI 1018 Steel, cold drawn", 7870, 205, 0.29, 370, 440, 0.08, 0.30, "Steel"),
    _m("AISI 1020 Steel, hot rolled", 7870, 200, 0.29, 210, 380, 0.15, 0.45, "Steel"),
    _m("AISI 4140 Steel, Q&T", 7850, 205, 0.29, 655, 1020, 0.08, 0.25, "Steel"),
    _m("AISI 304 Stainless, annealed", 8000, 193, 0.29, 215, 505, 0.40, 0.70, "Stainless"),
    _m("AISI 304L Stainless, annealed", 8000, 193, 0.29, 170, 485, 0.40, 0.70, "Stainless"),
    _m("AISI 316 Stainless, annealed", 8000, 193, 0.30, 205, 515, 0.40, 0.70, "Stainless"),
    _m("17-4PH Stainless, H900", 7780, 197, 0.27, 1170, 1310, 0.05, 0.15, "Stainless"),
    # Aluminium
    _m("Aluminum 6061-T6", 2700, 68.9, 0.33, 276, 310, 0.08, 0.17, "Aluminum"),
    _m("Aluminum 7075-T6", 2810, 71.7, 0.33, 503, 572, 0.08, 0.13, "Aluminum"),
    _m("Aluminum 5052-H32", 2680, 70.3, 0.33, 193, 228, 0.07, 0.15, "Aluminum"),
    _m("Aluminum 3004-H19 (can body)", 2720, 69.0, 0.33, 285, 295, 0.02, 0.05, "Aluminum"),
    # Titanium / others
    _m("Titanium Ti-6Al-4V, annealed", 4430, 113.8, 0.34, 880, 950, 0.07, 0.15, "Titanium"),
    _m("Titanium Grade 2", 4510, 105, 0.37, 275, 345, 0.15, 0.30, "Titanium"),
    _m("Copper C11000, annealed", 8890, 115, 0.31, 69, 220, 0.35, 0.60, "Copper"),
    _m("Brass C36000", 8500, 97, 0.31, 310, 385, 0.15, 0.30, "Copper"),
    _m("Magnesium AZ31B", 1770, 45, 0.35, 200, 260, 0.10, 0.15, "Magnesium"),
    # Plastics (rate-independent, nominal room-temperature data)
    _m("ABS", 1050, 2.2, 0.35, 40, 45, 0.04, 0.20, "Plastic"),
    _m("Polycarbonate (PC)", 1200, 2.35, 0.37, 62, 65, 0.06, 0.60, "Plastic"),
    _m("Nylon 6/6", 1140, 2.8, 0.39, 70, 80, 0.05, 0.40, "Plastic"),
    _m("Acetal (POM)", 1410, 2.9, 0.35, 65, 70, 0.08, 0.30, "Plastic"),
    _m("PETG", 1270, 2.0, 0.38, 50, 53, 0.04, 0.40, "Plastic"),
    _m("PLA (3D print, 100 % infill)", 1240, 3.5, 0.36, 50, 55, 0.02, 0.05, "Plastic"),
    # Elastic only
    _m("Glass (soda-lime), elastic", 2500, 72, 0.22, 0, 0, 0, 0, "Ceramic/Glass",
       "Elastic only here; in an impact study it breaks at 45 MPa (characteristic bending strength of annealed float "
       "glass for a slow load, AGC citing EN 572-1)."),
    _m("Rigid-ish steel (elastic)", 7850, 210, 0.30, 0, 0, 0, 0, "Elastic"),
]}


def _published(name, f):
    """A library entry from a published Johnson-Cook set (impactstudio/jc.py) - as impactstudio.materials."""
    su, eu = _hardening.tensile_numbers(f["A"], f["B"], f["n"], f["E"], f["nu"])
    m = Material(name, f["rho"], f["E"], f["nu"], f["A"], round(su, 1), round(eu, 3), 0.0, "Johnson-Cook (published)",
                 "Published Johnson-Cook set - " + f["src"] + ".")
    m.cp = float(f["cp"])
    return m


from impactstudio import hardening as _hardening, jc as _jc  # noqa: E402
from impactstudio.library_notes import NOTES as _NOTES  # noqa: E402
LIBRARY.update({k: _published(k, v) for k, v in _jc.FULL.items()})

DEFAULT = "AISI 1020 Steel, hot rolled"

# one folder per kind of material: the curated entries go into the folders the installed libraries use
_FOLDER = {"Aluminum": "Aluminium Alloys", "Copper": "Copper Alloys", "Titanium": "Titanium Alloys",
           "Plastic": "Plastics", "Magnesium": "Other Alloys"}
for _mat in LIBRARY.values():
    _mat.category = _FOLDER.get(_mat.category, _mat.category)
    _mat.note = _mat.note or _NOTES.get(_mat.name) or "A made-up material: stiff like steel."

# Thermal conductivity (W/m K, near 20 degC) and mean expansion (1/K, 20-100 degC unless noted) of the curated
# materials - each read from the source named here on 2026-12-10 (quotes and URLs: docs/research_thermal_props.md)
THERMAL = {
    # 2026-12-10: values that rested only on Internet Archive captures of MatWeb (which refuses automated reads) were
    # replaced - the user's rule is not to get round a site's block. Proxy: thyssenkrupp's live S235JR (1.0038) sheet,
    # "Thermal conductivity at 20 degC 54" W/m K, "Mean linear thermal expansion coefficient ... between 20 degC and
    # 100 degC 11.1" x 1e-6/K (a low-carbon structural steel like 1018/1020)
    "AISI 1018 Steel, cold drawn": (51.9, 11.1e-6, "k: MatWeb's 1018 sheet as reproduced live by a distributor; "
                                                   "alpha: proxy S235JR, thyssenkrupp (20-100 degC)"),
    "AISI 1020 Steel, hot rolled": (54.0, 11.1e-6, "proxy: S235JR, thyssenkrupp (k at 20 degC, alpha 20-100 degC)"),
    "AISI 4140 Steel, Q&T": (42.6, 12.2e-6, "Swiss Steel 42CrMo4 +QT (k); MatWeb's 4140 sheet as reproduced live by a "
                                            "distributor (alpha)"),
    "AISI 304 Stainless, annealed": (15.0, 16.9e-6, "Swiss Steel / thyssenkrupp (k, 20 degC); Cleveland-Cliffs (alpha)"),
    "AISI 304L Stainless, annealed": (15.0, 16.9e-6, "Swiss Steel / thyssenkrupp (k, 20 degC); Cleveland-Cliffs (alpha)"),
    "AISI 316 Stainless, annealed": (15.0, 16.0e-6, "Swiss Steel (k, 20 degC); three sources agree (alpha)"),
    "17-4PH Stainless, H900": (17.8, 10.8e-6, "ATI (k); Cleveland-Cliffs (alpha, 21-93 degC)"),
    "Aluminum 6061-T6": (167.0, 23.6e-6, "ASM / Aluminum Association datasheet"),
    "Aluminum 7075-T6": (130.0, 23.6e-6, "ASM datasheet"),
    "Aluminum 5052-H32": (138.0, 23.8e-6, "ASM datasheet"),
    "Aluminum 3004-H19 (can body)": (162.0, 23.9e-6, "secondary sources only - check against Aluminum Association data"),
    "Titanium Ti-6Al-4V, annealed": (6.6, 8.6e-6, "TIMET (k, 20 degC); ASM (alpha)"),
    "Titanium Grade 2": (16.4, 8.6e-6, "ASM (TIMET gives k 21.79)"),
    "Copper C11000, annealed": (391.0, 16.9e-6, "Aurubis (k, 20 degC); 9.4e-6/degF 68-212 degF converted (alpha)"),
    "Brass C36000": (116.0, 20.5e-6, "Fisk Alloy (alpha for 20-300 degC)"),
    "Magnesium AZ31B": (96.0, 26.0e-6, "Goodfellow"),
    "ABS": (0.17, 88e-6, "INEOS Terluran (k); SABIC (alpha, -40 to 40 degC)"),
    "Polycarbonate (PC)": (0.20, 65e-6, "Covestro Makrolon 2405 (alpha 23-55 degC)"),
    "Nylon 6/6": (0.33, 98e-6, "BASF Ultramid A3K (alpha 23-55 degC)"),
    "Acetal (POM)": (0.39, 110e-6, "Ensinger (k); DuPont Delrin (alpha)"),
    "PETG": (0.21, 51e-6, "Eastman 6763 (alpha -30 to 40 degC)"),
    "PLA (3D print, 100 % infill)": (0.20, 80e-6, "bulk PLA, peer-reviewed paper (below Tg; alpha about doubles above)"),
    "Glass (soda-lime), elastic": (0.94, 9.0e-6, "Pilkington (k at 24 degC; alpha for 20-300 degC)"),
    "Rigid-ish steel (elastic)": (54.0, 11.1e-6, "thyssenkrupp S235JR"),
}
for _name, (_k, _a, _src) in THERMAL.items():
    _mat = LIBRARY[_name]
    _mat.k_wmk, _mat.alpha = _k, _a
    _mat.note += f" Thermal: k {_k:g} W/m K, expansion {_a:.3g} /K ({_src})."

# Where the curated materials melt or soften (degC), for the thermal Actual view - read 2026-12-10, quotes and URLs in
# docs/research_melting.md. Metals: solidus / liquidus (partly molten between them). Amorphous polymers and glass do
# not melt: 'soften' (Vicat B/50, glass softening point). Semi-crystalline polymers: 'soften' at Tg where it is given,
# melting range as solidus / liquidus. 'proxy': a steel of similar composition, not the grade itself.
MELTING = {
    "AISI 1018 Steel, cold drawn": dict(solidus=1464, liquidus=1512, src="proxy: calculated, Smetana et al. 2012"),
    "AISI 1020 Steel, hot rolled": dict(solidus=1480, liquidus=1520, src="proxy: calculated, Smetana et al. 2012"),
    "AISI 4140 Steel, Q&T": dict(solidus=1435, liquidus=1492, src="proxy: measured, Martinik et al. 2017"),
    "AISI 304 Stainless, annealed": dict(solidus=1400, liquidus=1455, src="ASM"),
    "AISI 304L Stainless, annealed": dict(solidus=1400, liquidus=1450, src="ASM"),
    "AISI 316 Stainless, annealed": dict(solidus=1370, liquidus=1400, src="ASM"),
    "17-4PH Stainless, H900": dict(solidus=1404, liquidus=1440, src="distributors (United Performance Metals)"),
    "Aluminum 6061-T6": dict(solidus=582, liquidus=652, src="ASM / Aluminum Association"),
    "Aluminum 7075-T6": dict(solidus=477, liquidus=635, src="ASM (477 = local eutectic melting)"),
    "Aluminum 5052-H32": dict(solidus=607, liquidus=649, src="ASM / Aluminum Association"),
    "Aluminum 3004-H19 (can body)": dict(solidus=630, liquidus=655, src="secondary sources only"),
    "Titanium Ti-6Al-4V, annealed": dict(solidus=1604, liquidus=1660, src="ASM"),
    "Titanium Grade 2": dict(solidus=1649, liquidus=1665, src="ATI (solidus), ASM (liquidus)"),
    "Copper C11000, annealed": dict(solidus=1065, liquidus=1083, src="National Bronze, Aurubis"),
    "Brass C36000": dict(solidus=885, liquidus=900, src="Wieland"),
    "Magnesium AZ31B": dict(solidus=605, liquidus=630, src="Goodfellow"),
    "ABS": dict(soften=96, src="Vicat B/50, INEOS (SABIC 98)"),
    "Polycarbonate (PC)": dict(soften=145, src="Vicat B/50, Covestro Makrolon 2405"),
    "Nylon 6/6": dict(solidus=260, liquidus=260, src="Tm, BASF Ultramid A3K"),
    "Acetal (POM)": dict(solidus=166, liquidus=166, src="Tm of the copolymer (Celanese); homopolymer 178 (DuPont)"),
    "PETG": dict(soften=85, src="Vicat, Eastman Eastar 6763"),
    "PLA (3D print, 100 % infill)": dict(soften=55, solidus=145, liquidus=180,
                                         src="Tg 55-60, Tm 145-180 over grades 4043D / 3D850, NatureWorks"),
    "Glass (soda-lime), elastic": dict(soften=715, src="softening point, Pilkington"),
    "Rigid-ish steel (elastic)": dict(solidus=1480, liquidus=1520, src="proxy for S235: calculated, Smetana et al. "
                                                                       "2012"),
}


# Latent heat of fusion (J/kg) of the curated materials that melt - read 2026-12-10, quotes and URLs in
# docs/research_latent_heat.md; amorphous plastics and glass have none (they soften and are refused for melting).
# 'pure ...' = the base metal's value (the alloy's own was not found). JANAF: the jump in H - H(298) at the melting
# point / the WebBook molar mass. The two pulse-heating values (4140-type, 316) run from solidus to liquidus, so the
# heat of warming through that range (the paper's own mean cp x its own Tl - Ts) is taken off - it is not latent.
_FE = (2.472e5, "pure iron, NIST-JANAF (13.807 kJ/mol); the grade's own value not found")
_AL = (3.970e5, "pure aluminium, NIST-JANAF (10.711 kJ/mol); alloy values not used")
LATENT: dict = {
    "AISI 1018 Steel, cold drawn": _FE,
    "AISI 1020 Steel, hot rolled": _FE,
    "AISI 4140 Steel, Q&T": (2.235e5, "4140-type steel V320 measured, Wilthan et al. 2017: 318 kJ/kg from solidus to "
                                      "liquidus less its warming through them (892 J/kg K x 106 K)"),
    "AISI 304 Stainless, annealed": (2.678e5, "Argonne ANL-75-55 (1975), 64.0 cal/g, estimate by additivity"),
    "AISI 304L Stainless, annealed": (2.678e5, "Argonne ANL-75-55 (1975), 64.0 cal/g, estimate by additivity"),
    "AISI 316 Stainless, annealed": (2.642e5, "AISI 316 measured, Pichler et al. 2020: 290 kJ/kg from solidus to "
                                              "liquidus less its warming through them (780.5 J/kg K x 33 K)"),
    "17-4PH Stainless, H900": _FE,
    "Aluminum 6061-T6": _AL,
    "Aluminum 7075-T6": _AL,
    "Aluminum 5052-H32": _AL,
    "Aluminum 3004-H19 (can body)": _AL,
    "Titanium Ti-6Al-4V, annealed": (2.86e5, "measured, NIST (McClure & Cezairliyan 1992), +/-6 %"),
    "Titanium Grade 2": (2.72e5, "pure titanium measured, NIST (McClure & Cezairliyan 1992), +/-6 %"),
    "Copper C11000, annealed": (2.067e5, "pure copper, NIST-JANAF (13.138 kJ/mol); C11000 is 99.9 % Cu"),
    "Brass C36000": (1.68e5, "generic brass, Engineering ToolBox (secondary source only)"),
    "Magnesium AZ31B": (3.488e5, "pure magnesium, NIST-JANAF (8.477 kJ/mol); AZ31B's own value not found"),
    "Nylon 6/6": (5.58e4, "PA66 (Zytel 101L) by DSC, 29 % crystalline, Guo et al. 2021"),
    "Acetal (POM)": (1.915e5, "Hostaform C 9020, 57 % crystalline, Wilski 1971 (in Gaur & Wunderlich 1981)"),
    "PLA (3D print, 100 % infill)": (4.8e3, "moulded Ingeo 6201D by DSC, Lascano et al. 2019: melting 33.4 J/g less "
                                            "the 28.6 J/g its cold crystallisation releases on the way"),
    "Rigid-ish steel (elastic)": _FE,
}

# Specific heat near room temperature (J/kg K) - same research file. The solvers hold it constant (real metals need
# more heat per kelvin when hot).
CP = {
    "AISI 1018 Steel, cold drawn": (461, "proxy: S235JR at 20 C, thyssenkrupp"),
    "AISI 1020 Steel, hot rolled": (461, "proxy: S235JR at 20 C, thyssenkrupp"),
    "AISI 4140 Steel, Q&T": (470, "42CrMo4 at 20 C, Swiss Steel"),
    "AISI 304 Stainless, annealed": (500, "1.4301 at 20 C, Swiss Steel"),
    "AISI 304L Stainless, annealed": (500, "1.4307 at 20 C, Swiss Steel"),
    "AISI 316 Stainless, annealed": (500, "1.4401 at 20 C, thyssenkrupp"),
    "17-4PH Stainless, H900": (460, "H900, 0-100 C, Cleveland-Cliffs"),
    "Aluminum 6061-T6": (896, "ASM"),
    "Aluminum 7075-T6": (841, "20 C, Lienhard & Lienhard (ASM gives 960)"),
    "Aluminum 5052-H32": (880, "ASM (estimated)"),
    "Aluminum 3004-H19 (can body)": (900, "secondary sources only (893-920)"),
    "Titanium Ti-6Al-4V, annealed": (580, "20 C, TIMET"),
    "Titanium Grade 2": (523, "ASM"),
    "Copper C11000, annealed": (385, "20 C, National Bronze"),
    "Brass C36000": (377, "20 C, National Bronze"),
    "Magnesium AZ31B": (1001, "Goodfellow"),
    "ABS": (1200, "Roechling"),
    "Polycarbonate (PC)": (1250, "23 C, Lienhard & Lienhard"),
    "Nylon 6/6": (1470, "0-49 C, Lienhard & Lienhard"),
    "Acetal (POM)": (1470, "-18 to 100 C, Lienhard & Lienhard"),
    "PETG": (1300, "at 60 C, Eastman Eastar 6763"),
    "PLA (3D print, 100 % infill)": (1800, "SD3D sheet, no temperature given"),
    "Glass (soda-lime), elastic": (880, "24 C, Pilkington"),
    "Rigid-ish steel (elastic)": (461, "proxy: S235JR at 20 C, thyssenkrupp"),
}
for _name, (_c, _src) in CP.items():
    LIBRARY[_name].cp = float(_c)
    LIBRARY[_name].note += f" Specific heat {_c:g} J/kg K ({_src})."


# The creep laws' sources, as a study keeps them (creep_src): a study is known by this text to use the library's law.
CREEP_SRC = {"316": "316H (ex-service, as received), minimum creep rate, Mehmanparast et al. 2016",
             "6061": "6061-T651, A 0.11 /s MPa^-3.7 with Q 122 kJ/mol, Allen 2012 (Virginia Tech)",
             "A36": "proxy: ASTM A36 steel in fire, Fields & Fields NISTIR 88-3899 (time hardening)"}


def creep_constants(name: str, t_c: float):
    """Published creep law of a library material at t_c (degC) as a Norton rate A q^n t^m per hour (q von Mises
    stress in MPa, t hours): (A, n, m, source, inside the range the law was measured for, range text) or None.
    Read 2026-12-10, quotes and URLs in docs/research_failure_creep_corrosion.md rows 2.3, 2.6, 2.7."""
    c = creep_law(name, t_c)
    return None if c is None else (c["A"], c["n"], c["m"], c["src"], c["inside"], c["range"])


def creep_law(name: str, t_c: float):
    """The library's creep law of a material at t_c (degC), and what the SAME source measured around it, or None. Keys:
      A, n, m     Norton rate A q^n t^m per hour (q von Mises stress in MPa, t hours)
      src, inside, range   the source, whether t_c is inside the measured temperatures, the range as one text
      temps       (lowest, highest degC); hours: the longest test the law stands on
      stress      (lowest, highest MPa tested) at t_c, straight lines between the tested temperatures
      spread      (slowest, fastest) of the source's own tests over the law; tests: their number; what: rate or strain
      E, sy       Young's modulus (GPa) and 0.2 % yield strength (MPa) of the same metal at t_c, same source
      elsewhere   where rates outside temps are printed, one sentence for the user ("" when none is known)
      life        None, or when the same source's bars broke: under a constant pull of s MPa after B s^-v hours
                  (B, v), the shortest and longest test over that (spread), their number (tests), the stresses they were
                  done at (stress), one more sentence for the user (more)
    Added 2026-12-25: until then nothing of this was known to the program. The 6061 law was offered up to 400 degC and
    220 MPa, where its own source's metal crept 7 to 13 times as fast (nine tests at 400 degC) and up to 12.6 times
    (200 degC, 210-220 MPa) - its author says the law "clearly under predicts" there (p. 54); it is now offered where
    all 48 measured rates stay below 2.4 times. Sources opened 2026-12-25 (measured values: tests/bench_creep_ref.py):
      316   Mehmanparast et al. 2016, Table 1 (E, 0.2 % proof stress), Table 3 (laws of rate and life), Fig. 4 and 5b;
            the spread of the lives also from three bars of other 316 heats, Sikka et al. 1977, ORNL-5285, Table A.6
      6061  Allen 2012, Tables A-2 (E, yield), B-3 and B-4 (rates), Fig. 4-10 to 4-13 (test times; the power laws
            through the 30 lives are this program's own fit)
      A36   Fields & Fields 1988, Eq. 4 (E), Eq. 10 (plastic strain), Tables 6a-6g: 42 tests with readings up to 4 h of
            AS A149, a steel close to A36; their creep time starts 2 min after loading (p. 18)"""
    T = float(t_c)

    def at(tab, k):                                    # a table's column k at T: linear, held beyond its ends
        for (a, *va), (b, *vb) in zip(tab, tab[1:]):
            if T <= b:
                f = min(max((T - a) / (b - a), 0.0), 1.0)
                return va[k] + f * (vb[k] - va[k])
        return tab[-1][k + 1]
    if name == "AISI 316 Stainless, annealed":
        return dict(A=1.60e-34, n=11.8, m=0.0, src=CREEP_SRC["316"], inside=abs(T - 550.0) < 1e-6,
                    range="550 °C, 256 to 336 MPa, up to 8,000 h", temps=(550.0, 550.0), hours=8000.0,
                    stress=(256.0, 336.0), spread=(0.28, 2.1), tests=14, what="rate", E=140.0, sy=177.0,
                    elsewhere="Rates of 316 from 538 to 816 °C are in the free report ORNL-5285 (Oak Ridge, 1977), "
                              "equation 15 (osti.gov).",
                    life=dict(B=1.28e26, v=9.2, spread=(0.30, 4.2), tests=16, stress=(256.0, 336.0),
                              more="Welded bars broke at the short end of that, or sooner."))
    if name == "Aluminum 6061-T6":
        A = 0.11 * 3600.0 * math.exp(-122e3 / (8.314 * (T + 273.15)))          # 1/s -> 1/h, Arrhenius at T
        s = ((200.0, 130.0, 200.0), (250.0, 70.0, 150.0), (300.0, 60.0, 80.0), (350.0, 40.0, 50.0))
        h = ((200.0, 59.75, 241.75), (250.0, 54.25, 177.0), (300.0, 45.75, 101.0), (350.0, 41.0, 63.5))   # mean of 4
        b = ((200.0, 204.0, 17.89, 200.0, 220.0), (250.0, 132.4, 10.69, 130.0, 150.0),
             (300.0, 70.0, 6.77, 60.0, 80.0), (350.0, 40.0, 5.84, 40.0, 50.0))   # stress for a life of 1 h, v, tested
        return dict(A=A, n=3.70, m=0.0, src=CREEP_SRC["6061"], inside=200.0 <= T <= 350.0,
                    range=f"200 to 350 °C, at this temperature {at(s, 0):.0f} to {at(s, 1):.0f} MPa, up to 3 h",
                    temps=(200.0, 350.0), hours=3.0, stress=(at(s, 0), at(s, 1)), spread=(0.21, 2.4), tests=48,
                    what="rate", E=at(h, 0), sy=at(h, 1), elsewhere="",
                    life=dict(B=at(b, 0) ** at(b, 1), v=at(b, 1), spread=(0.78, 1.32), tests=30,
                              stress=(at(b, 2), at(b, 3)), more=""))
    if name in ("AISI 1020 Steel, hot rolled", "AISI 1018 Steel, cold drawn"):
        # proxy: ASTM A36 structural steel in fire (NIST 1988): creep strain (%) = A t^B s^C, t in minutes, s in ksi.
        # As a fraction with t in hours and s in MPa: K s^C t^B, K = 0.01 A 60^B / 6.894757^C; its rate is
        # K B s^C t^(B - 1) - a Norton rate with time hardening exponent m = B - 1.
        B, C = -1.1 + 0.0035 * T, 2.1 + 0.0064 * T
        A = 10.0 ** -(6.10 + 0.00573 * T) if T < 500.0 else 10.0 ** -(13.25 - 0.00851 * T)
        K = 0.01 * A * 60.0 ** B / 6.894757 ** C
        s = ((350.0, 221.0, 421.0), (400.0, 268.0, 386.0), (450.0, 145.0, 332.0), (500.0, 145.0, 255.0),
             (550.0, 111.0, 184.0), (600.0, 67.0, 121.0), (650.0, 33.0, 77.0))
        # the stress of 0.2 % plastic strain by the source's Eq. 10 (strain in %, ksi)
        Tq = min(max(T, 350.0), 650.0)
        sy = 6.894757 * (0.2 * 10.0 ** (0.00041 * Tq ** 1.647)) ** ((147.0 - 0.161 * Tq) / Tq)
        return dict(A=K * B, n=C, m=B - 1.0, src=CREEP_SRC["A36"], inside=350.0 <= T <= 650.0 and B > 0,
                    range=f"350 to 650 °C, at this temperature {at(s, 0):.0f} to {at(s, 1):.0f} MPa, 2 min to 4 h",
                    temps=(350.0, 650.0), hours=4.0, stress=(at(s, 0), at(s, 1)), spread=(0.41, 1.4), tests=42,
                    what="strain", E=(29.3e3 - 12.6 * T) * 6.894757e-3, sy=sy, elsewhere="", life=None)
    return None


# Steels of the installed libraries by their grade (a pattern of the name). Until 2026-12-27 only the curated names had
# melting data: a weld on "ASTM A36 Steel" or "1.0038 (S235JRG2)" was refused although data can be had.
#   S235: DSC, heated at 20 K/min, Kargul, Wielgosz & Falkus, Arch. Metall. Mater. 60 (2015) no. 1, Table 2, DOI
#         10.1515/amm-2015-0035: 1517.4 / 1535.5 degC (0.08 % C). (Their 113.5 J/g of melting is less than half of pure
#         iron's: not used.) Scheil and lever-rule calculations in the same paper start melting at 1417 and 1487 degC.
#   S355: 1750 / 1800 K, used for S355J2 by Siwek, Kac & Pikula, Comput. Methods Mater. Sci. 23 (2023) no. 4, Table 1.
_S235 = dict(solidus=1517.4, liquidus=1535.5, src="S235JR with 0.08 % C measured by DSC, Kargul et al. 2015; a melt that "
                                                 "cools fast can stay partly liquid 30 to 100 K longer")
_S355 = dict(solidus=1476.9, liquidus=1526.9, src="S355J2 as used in the laser welding model of Siwek et al. 2023")
GRADES = (                                 # (pattern of the name, melting data or the curated grade, "" or what is not exact)
    (r"\bS235(?!\d)", _S235, ""), (r"\bS355(?!\d)", _S355, ""),
    (r"\bS275(?!\d)|\bA36\b", "AISI 1020 Steel, hot rolled", "proxy: a carbon steel with about as much carbon; "),
    (r"^AISI 1020\b", "AISI 1020 Steel, hot rolled", ""),
    (r"^AISI 304$|1\.4301\b", "AISI 304 Stainless, annealed", ""),
    (r"^AISI 316 |1\.4404\b", "AISI 316 Stainless, annealed", ""),
)


def _grade(name):
    """(melting data, latent heat with its source) of a library steel by its grade, or None."""
    for pat, data, note in GRADES:
        if re.search(pat, name or ""):
            m = MELTING[data] if isinstance(data, str) else data
            q = LATENT[data] if isinstance(data, str) else _FE
            return dict(m, src=note + m["src"]), (q[0], note + q[1])
    return None


def latent_heat(mat: dict):
    """(latent heat of fusion J/kg, source) of a material dict: the curated table by name, else its own
    'latent_heat' entry; None when unknown."""
    if not mat:
        return None
    v = LATENT.get(mat.get("name", ""))
    if v:
        return float(v[0]), v[1]
    own = float(mat.get("latent_heat") or 0)
    if own > 0:
        return own, "the material's own data"
    g = _grade(mat.get("name"))
    return g[1] if g else None


def melting(mat: dict) -> dict | None:
    """Melting / softening temperatures (degC) of a material dict: the curated table by name, else its own
    't_soften' / 't_solidus' / 't_liquidus' entries; None when nothing is known."""
    if not mat:
        return None
    m = MELTING.get(mat.get("name", ""))
    if m:
        return dict(m)
    own = {k[2:]: float(mat[k]) for k in ("t_soften", "t_solidus", "t_liquidus") if float(mat.get(k) or 0) > 0}
    if own:
        own.setdefault("liquidus", own.get("solidus"))
        own.setdefault("solidus", own.get("liquidus"))
        own["src"] = "the material's own data"
        return {k: v for k, v in own.items() if v is not None}
    g = _grade(mat.get("name"))
    return g[0] if g else None


LOAD_LOG: list[str] = []


def _load_installed_libraries():
    """Add every material library (*.sldmat) installed on this PC (read at start-up, not copied)."""
    try:
        from . import sw_materials
        mats, log = sw_materials.load()
    except Exception as e:  # noqa: BLE001 - a broken library must never stop the app
        LOAD_LOG.append(f"installed material libraries not loaded: {e}")
        return
    LOAD_LOG.extend(log)
    for m in mats:
        key = m.name
        if key in LIBRARY:                    # same name as a curated or an earlier library entry: keep both
            key, k_ = f"{m.name} [{m.category}]", 2      # (found 2026-12-13: one key for all - entries lost)
            while key in LIBRARY:
                key, k_ = f"{m.name} [{m.category} {k_}]", k_ + 1
        LIBRARY[key] = m
    LOAD_LOG.append(f"{len(mats)} materials loaded from the installed material libraries")


_load_installed_libraries()


def get(name: str) -> Material:
    return LIBRARY[name]
