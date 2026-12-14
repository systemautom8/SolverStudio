"""Material library.

Values are nominal handbook values for the named grade/temper, entered in
user units (density kg/m^3, E GPa, yield/UTS MPa). Johnson-Cook hardening
sigma_y = A + B * eps_p^n is fitted so that sigma(0)=yield and the curve
reaches UTS at the uniform elongation (eps_u). They are generic starting
values: for a real design check, replace them with data for your supplier's
lot (the dialog lets you edit every field).
"""
from __future__ import annotations

import math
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

    # --- Johnson-Cook fit -------------------------------------------------
    def jc_params(self):
        """Return (A, B, n) in MPa.

        Power-law hardening with Considere's criterion: necking starts where
        d(sigma)/d(eps) = sigma.  Using true stress at UTS
        sigma_u = UTS * exp(eps_u) and taking n ~ eps_u (Hollomon), solve B
        so that A + B*eps_u^n = sigma_u.
        """
        A = self.yield_mpa
        if A <= 0:
            return 0.0, 0.0, 1.0
        eps_u = max(self.eps_u, 0.01)
        sig_true_u = self.uts_mpa * math.exp(eps_u)
        n = min(max(eps_u, 0.05), 0.9)
        B = max(sig_true_u - A, 0.0) / (eps_u ** n)
        return A, B, n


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
       "elastic only - brittle fracture is not modelled"),
    _m("Rigid-ish steel (elastic)", 7850, 210, 0.30, 0, 0, 0, 0, "Elastic"),
]}



def _published(name, f):
    """A library entry from a published Johnson-Cook set (impactstudio/jc.py): yield = A; uniform strain = n
    (Considere for this hardening law); tensile strength = the engineering stress there. The impact solvers use
    the set itself (with its rate and temperature terms), not this summary."""
    n = f["n"]
    su = (f["A"] + f["B"] * n ** n) * math.exp(-n)
    return Material(name, f["rho"], f["E"], f["nu"], f["A"], round(su, 1), n, 0.0, "Johnson-Cook (published)",
                    "Published Johnson-Cook set - " + f["src"] + ".")


from . import jc as _jc  # noqa: E402
LIBRARY.update({k: _published(k, v) for k, v in _jc.FULL.items()})

DEFAULT = "AISI 1020 Steel, hot rolled"

# one folder per kind of material: the curated entries go into the folders the installed libraries use
_FOLDER = {"Aluminum": "Aluminium Alloys", "Copper": "Copper Alloys", "Titanium": "Titanium Alloys",
           "Plastic": "Plastics", "Magnesium": "Other Alloys"}
for _mat in LIBRARY.values():
    _mat.category = _FOLDER.get(_mat.category, _mat.category)
    _mat.note = _mat.note or "Curated nominal handbook values."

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
