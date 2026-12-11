"""Fluid library (incompressible, isothermal).

GUI units: density kg/m^3, dynamic viscosity Pa*s, consistency K Pa*s^n, yield stress Pa,
time constant s. OpenFOAM's incompressibleFluid solver works with kinematic quantities,
so `foam_viscosity` divides by density.

Viscosity models (OpenFOAM 13 generalisedNewtonian, strain rate g = sqrt(2) |symm(grad U)|):
    newtonian        mu
    powerLaw         mu = K g^(n-1), clipped to [mu_min, mu_max]
    HerschelBulkley  mu = min(mu0, (tau0 + K g^n) / g)
    BirdCarreau      mu = mu_inf + (mu0 - mu_inf) (1 + (lam g)^2)^((n-1)/2)
"""
from __future__ import annotations

from dataclasses import dataclass, asdict

MODELS = {
    "newtonian": "Newtonian",
    "powerLaw": "Power law (shear thinning / thickening)",
    "HerschelBulkley": "Herschel-Bulkley (yield stress, e.g. pastes)",
    "BirdCarreau": "Carreau (e.g. blood, polymer solutions)",
}


@dataclass
class Fluid:
    name: str
    density: float              # kg/m^3
    viscosity: float            # Pa*s: Newtonian value, or zero-shear / cap viscosity mu0
    model: str = "newtonian"
    K: float = 0.0              # Pa*s^n  (powerLaw, HerschelBulkley)
    n: float = 1.0              # flow index
    tau0: float = 0.0           # Pa      (HerschelBulkley)
    mu_inf: float = 0.0         # Pa*s    (BirdCarreau)
    lam: float = 0.0            # s       (BirdCarreau time constant)
    mu_min: float = 1e-6        # Pa*s    (powerLaw clip)
    mu_max: float = 1e3         # Pa*s    (powerLaw clip)
    category: str = "Liquids"
    note: str = ""

    def to_dict(self):
        return asdict(self)

    @staticmethod
    def from_dict(d):
        return Fluid(**d)

    @property
    def newtonian(self):
        return self.model == "newtonian"

    def nu(self):
        """Reference kinematic viscosity (m^2/s): Newtonian value or zero-shear value."""
        return self.viscosity / self.density

    def apparent_viscosity(self, shear_rate: float) -> float:
        g = max(shear_rate, 1e-12)
        if self.model == "powerLaw":
            return min(max(self.K * g ** (self.n - 1), self.mu_min), self.mu_max)
        if self.model == "HerschelBulkley":
            return min(self.viscosity, (self.tau0 + self.K * g ** self.n) / g)
        if self.model == "BirdCarreau":
            return self.mu_inf + (self.viscosity - self.mu_inf) * (1 + (self.lam * g) ** 2) ** ((self.n - 1) / 2)
        return self.viscosity


def _f(name, rho, mu, cat="Liquids", note="", **kw):
    return Fluid(name, rho, mu, category=cat, note=note, **kw)


LIBRARY: dict[str, Fluid] = {f.name: f for f in [
    _f("Air (20 °C, 1 atm)", 1.204, 1.825e-5, "Gases",
       "Treated as incompressible: valid below about Mach 0.3 (~100 m/s)."),
    _f("Water (20 °C)", 998.2, 1.0016e-3),
    _f("Water (40 °C)", 992.2, 6.53e-4),
    _f("Water (80 °C)", 971.8, 3.55e-4),
    _f("Seawater (20 °C, 35 g/kg)", 1024.8, 1.08e-3),
    _f("Glycerol (20 °C)", 1261, 1.41, note="Very temperature sensitive (about -7 %/°C)."),
    _f("Ethylene glycol 50 % in water (20 °C)", 1065, 3.8e-3, note="Approximate."),
    _f("Hydraulic oil ISO VG 32 (40 °C)", 860, 0.0275, note="From the ISO grade: 32 mm²/s at 40 °C."),
    _f("Hydraulic oil ISO VG 46 (40 °C)", 870, 0.0400, note="From the ISO grade: 46 mm²/s at 40 °C."),
    _f("Olive oil (20 °C)", 911, 0.084),
    _f("Gasoline (20 °C)", 740, 5.0e-4, note="Approximate; varies with blend."),
    _f("Diesel (20 °C)", 832, 3.5e-3, note="Approximate; varies with blend."),
    _f("Honey (20 °C)", 1420, 10.0, note="Varies widely (2-20 Pa·s) with water content and type."),
    # non-Newtonian
    _f("Blood (Carreau, Cho & Kensey 1991)", 1060, 0.056, "Non-Newtonian", model="BirdCarreau",
       mu_inf=0.00345, lam=3.313, n=0.3568,
       note="Carreau fit for whole blood, widely used in haemodynamics."),
    _f("Ketchup-like paste (Herschel-Bulkley)", 1100, 1000.0, "Non-Newtonian", model="HerschelBulkley",
       tau0=14.0, K=5.0, n=0.4,
       note="Illustrative values; real products vary widely. mu0 is the viscosity cap below yield."),
    _f("Shear-thinning example (power law n = 0.5)", 1000, 1.0, "Non-Newtonian", model="powerLaw",
       K=0.5, n=0.5, mu_min=1e-3, mu_max=100.0,
       note="Generic power-law fluid for studies; enter your own K and n."),
]}

DEFAULT = "Water (20 °C)"


def get(name: str) -> Fluid:
    return LIBRARY[name]


def viscosity_cap(f: Fluid, shear_ref: float) -> float:
    """Largest viscosity handed to the solver (Pa s).

    Shear-thinning and yield-stress models go to (near) infinite viscosity where the shear
    rate goes to zero (pipe axis, stagnation points). A contrast of 1e5 between cells stalls
    the SIMPLE iteration, so the viscosity is capped at its value at 1 % of the flow's
    characteristic shear rate (U/D). Only nearly unsheared fluid is affected; the plug/core
    still moves as a plug.
    """
    g = max(0.01 * shear_ref, 1e-9)
    return min(f.apparent_viscosity(g) if f.model != "HerschelBulkley" else f.viscosity,
               f.mu_max if f.model == "powerLaw" else float("inf"),
               (f.tau0 + f.K * g ** f.n) / g if f.model == "HerschelBulkley" else float("inf"))


def foam_viscosity(f: Fluid, shear_ref: float = 0.0) -> tuple[float, dict]:
    """(nu for physicalProperties, laminar-model dict or {} for Newtonian), kinematic SI."""
    rho = f.density
    nu0 = f.viscosity / rho
    cap = viscosity_cap(f, shear_ref) if shear_ref > 0 else None
    if f.model == "powerLaw":
        mx = min(f.mu_max, cap) if cap else f.mu_max
        return nu0, {"viscosityModel": "powerLaw", "k": f.K / rho, "n": f.n,
                     "nuMin": f.mu_min / rho, "nuMax": mx / rho}
    if f.model == "HerschelBulkley":
        mu0 = min(f.viscosity, cap) if cap else f.viscosity      # HB caps at nu0 = physicalProperties nu
        return mu0 / rho, {"viscosityModel": "HerschelBulkley", "k": f.K / rho, "n": f.n, "tau0": f.tau0 / rho}
    if f.model == "BirdCarreau":
        # OpenFOAM: nuInf + (nu0 - nuInf) (1 + (k g)^a)^((n-1)/a); a = 2 is the classic Carreau
        return nu0, {"viscosityModel": "BirdCarreau", "nuInf": f.mu_inf / rho, "k": f.lam, "n": f.n, "a": 2.0}
    return nu0, {}
