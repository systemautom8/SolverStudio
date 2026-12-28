"""Material library.

Values are nominal handbook values for the named grade/temper, entered in
user units (density kg/m^3, E GPa, yield/UTS MPa). The hardening curve is
drawn through them so that a tension test of the material gives them back:
yield at 0.2 %, UTS at the uniform elongation eps_u (hardening.py). They are
generic starting values: for a real design check, replace them with data for
your supplier's lot (the dialog lets you edit every field).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, asdict, field

from . import hardening
from .library_notes import NOTES as _NOTES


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
    brittle_mpa: float = 0.0  # elastic only (yield 0): it breaks where the largest principal stress gets here; 0 = never

    def to_dict(self):
        return asdict(self)

    @staticmethod
    def from_dict(d):
        # ignore fields this class does not know (material dicts are shared between modules that may carry
        # extra properties, e.g. the thermal conductivity k_wmk)
        known = Material.__dataclass_fields__
        m = Material(**{k: v for k, v in d.items() if k in known})
        m.category = clean_category(m.category)        # studies saved before 2026-12-13 carry a prefix
        old = _PUBLISHED_OLD.get(m.name)               # ... and before 2026-12-25 an older summary of a published set
        if old and abs(m.uts_mpa - old[0]) < 1e-6 and abs(m.eps_u - old[1]) < 1e-9:
            m.uts_mpa, m.eps_u = LIBRARY[m.name].uts_mpa, LIBRARY[m.name].eps_u
        return m

    def hardening(self):
        """The curve through yield strength, tensile strength and the strain at it (hardening.Curve; 2026-12-25: it was
        A + B eps_p^n with n = eps_u, up to 58 % too strong just after yielding - see hardening.py)."""
        return hardening.of(self)


def clean_category(cat):
    """A material category without the program prefix older versions put on it."""
    cat = str(cat or "")
    for old, new in (("SOLIDWORKS DIN: ", "DIN: "), ("SOLIDWORKS: ", ""), ("ImpactStudio: ", "")):
        if cat.startswith(old):
            return new + cat[len(old):]
    return cat


def _m(name, rho, E, nu, sy, su, eu, ef, cat, note=""):
    return Material(name, rho, E, nu, sy, su, eu, ef, cat, note)


# Below this modulus a material with a yield strength is a plastic. A slow tension test says little about one at impact
# speed: "it is not sufficient to use properties measured under static loads in analysis of dynamic events", and with
# speed the same polymer goes "from rubbery to ductile plastic to brittle"; PVC carries 155 MPa at 4700 1/s and 44 MPa
# at 0.001 1/s: C. R. Siviour, "High strain rate characterization of polymers", AIP Conf. Proc. 1793, 060029 (2017), p.
# 060029-1 and Fig. 1, https://ora.ox.ac.uk/objects/uuid:ffb2772a-5192-48f7-b6da-13655e64a0c8
PLASTIC_GPA = 10.0
# What the numbers of three built-in materials leave out: AZoM, "Magnesium AZ31B Alloy (UNS M11311)",
# https://www.azom.com/article.aspx?ArticleID=6707 (yield 200 MPa, in compression 97 MPa); Ultimaker, "PLA Technical data
# sheet" v5.00, p. 2, https://um-support-files.ultimaker.com/materials/2.85mm/tds/PLA/Ultimaker-PLA-TDS-v5.00.pdf
# (printed with 100 % infill, lying: yield 52.5 MPa; standing: "No yield", break at 33.1 MPa and 2 %); DuPont, "Zytel
# 101L NC010", 2018, p. 2, https://protolabs.com/media/tcebrq5j/zytel-101l.pdf (dry / conditioned: 3100 / 1400 MPa, 82 /
# 55 MPa)
_LEFT_OUT = {
    "Magnesium AZ31B": "Magnesium AZ31B yields at about half of its yield strength when it is squeezed (97 instead of "
                       "200 MPa). The calculation uses the higher value both ways: dents come out too small.",
    "PLA (3D print, 100 % infill)": "A print pulled across its layers breaks at about 33 MPa without bending first. The "
                                    "calculation takes the strength along the layers for every direction.",
    "Nylon 6/6": "The numbers are for dry nylon; in ordinary room air it has a third less strength and half the "
                 "stiffness (55 instead of 82 MPa).",
}


def caution(m) -> str:
    """What a run with this material cannot show, in plain words for the results and the report ("": nothing special).
    (2026-12-25: a part of an elastic-only material - 30 of the 40 plastics of the installed library - came through
    every impact without a dent, and nothing under the results said that it could not have been otherwise.)"""
    if m.yield_mpa <= 0:
        s = _jc.brittle_strength(m.name, m.to_dict())
        if not s:
            return (f"{m.name} is elastic only: it springs back whatever the stress, so this run cannot show a dent or "
                    "a break in it.")
        more = _jc.SCATTER.get(m.name, "") if s[0] == _jc.BRITTLE.get(m.name, (None,))[0] else ""
        return f"{m.name} breaks only where it is pulled to {s[0]:g} MPa; pressure alone never breaks it here.{more}"
    out = []
    if m.E < PLASTIC_GPA:
        out.append(f"{m.name}: the numbers of a slow test were used, but at impact speed a plastic is much stronger "
                   "(PVC about 3 times) and can break like glass. Dents come out too large, forces too low, and \"it did "
                   "not break\" is no proof.")
    if m.name in _LEFT_OUT:
        out.append(_LEFT_OUT[m.name])
    if m.fail_strain <= 0:
        out.append(f"{m.name} has no breaking strain: it bends but cannot break in this run.")
    return " ".join(out)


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
       "Elastic until it breaks: an element is taken out where the largest principal stress reaches the breaking "
       "stress (45 MPa: characteristic bending strength of annealed float glass for a slow load, AGC citing EN 572-1)."),
    _m("Rigid-ish steel (elastic)", 7850, 210, 0.30, 0, 0, 0, 0, "Elastic"),
]}



def _published(name, f):
    """A library entry from a published Johnson-Cook set (impactstudio/jc.py): yield = A; tensile strength and uniform
    strain = the highest load of a slow tension test on its curve A + B eps^n. (2026-12-25: the uniform strain was
    taken as n, which holds only without the A: copper 0.31 and 214 MPa instead of 0.21 and 219 MPa.) The impact
    solvers use the set itself (with its rate and temperature terms), not this summary."""
    su, eu = hardening.tensile_numbers(f["A"], f["B"], f["n"], f["E"], f["nu"])
    return Material(name, f["rho"], f["E"], f["nu"], f["A"], round(su, 1), round(eu, 3), 0.0,
                    "Johnson-Cook (published)", "Published Johnson-Cook set - " + f["src"] + ".")


from . import jc as _jc  # noqa: E402
LIBRARY.update({k: _published(k, v) for k, v in _jc.FULL.items()})
# {name: (tensile strength, uniform strain)} as saved before 2026-12-25: such a study still means the published set
_PUBLISHED_OLD = {k: (round((f["A"] + f["B"] * f["n"] ** f["n"]) * math.exp(-f["n"]), 1), f["n"])
                  for k, f in _jc.FULL.items()}
for _k, (_s, _src) in _jc.BRITTLE.items():
    LIBRARY[_k].brittle_mpa = _s

DEFAULT = "AISI 1020 Steel, hot rolled"

# one folder per kind of material: the curated entries go into the folders the installed libraries use
_FOLDER = {"Aluminum": "Aluminium Alloys", "Copper": "Copper Alloys", "Titanium": "Titanium Alloys",
           "Plastic": "Plastics", "Magnesium": "Other Alloys"}
for _mat in LIBRARY.values():
    _mat.category = _FOLDER.get(_mat.category, _mat.category)
    _mat.note = _mat.note or _NOTES.get(_mat.name) or "A made-up material: stiff like steel, never dents or breaks."
BUILT_IN = frozenset(LIBRARY)                 # (the libraries installed on this PC are added below)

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
