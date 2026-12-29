"""Fluid library (incompressible, isothermal).

GUI units: density kg/m^3, dynamic viscosity Pa*s, consistency K Pa*s^n, yield stress Pa,
time constant s. OpenFOAM's incompressibleFluid solver works with kinematic quantities,
so `foam_viscosity` divides by density.

Viscosity models (OpenFOAM 13 generalisedNewtonian, strain rate g = sqrt(2) |symm(grad U)|):
    newtonian        mu
    powerLaw         mu = K g^(n-1), clipped to [mu_min, mu_max] where the user sets these limits (0 = no limit)
    HerschelBulkley  mu = min(mu0, (tau0 + K g^n) / g), mu0 = the user's cap (0 = automatic, see viscosity_cap)
    BirdCarreau      mu = mu_inf + (mu0 - mu_inf) (1 + (lam g)^2)^((n-1)/2)
"""
from __future__ import annotations

import math
from dataclasses import dataclass, asdict, fields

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
    viscosity: float            # Pa*s: Newtonian value, zero-shear viscosity (Carreau), cap (Herschel-Bulkley, 0 = automatic)
    model: str = "newtonian"
    K: float = 0.0              # Pa*s^n  (powerLaw, HerschelBulkley)
    n: float = 1.0              # flow index
    tau0: float = 0.0           # Pa      (HerschelBulkley)
    mu_inf: float = 0.0         # Pa*s    (BirdCarreau)
    lam: float = 0.0            # s       (BirdCarreau time constant)
    mu_min: float = 0.0         # Pa*s    (powerLaw: lower limit of the viscosity, 0 = none)
    mu_max: float = 0.0         # Pa*s    (powerLaw: upper limit of the viscosity, 0 = none)
    category: str = "Liquids"
    note: str = ""
    # the limits are the user's own, typed in the Fluid dialog. Missing in files saved before 2026-12-25: there the limits
    # came from the library entry picked before (100 Pa s from the power-law example) or were the hidden 1e-6 ... 1000,
    # and no window showed them - see from_dict
    limits_shown: bool = True

    def to_dict(self):
        return asdict(self)

    @staticmethod
    def from_dict(d):
        # only the fields this version knows, as model._known does for the rest of a study: a fluid saved by a later
        # version (one key more) made every fluid_obj() a Python error (review 2026-12-24)
        names = {f.name for f in fields(Fluid)}
        d = {k: v for k, v in d.items() if k in names}
        if "limits_shown" not in d:
            # an older file: its viscosity limits were never shown to anyone. A paste of K = 1000 Pa s^n typed over the
            # library's power-law example was cut at 100 Pa s - a tenth of its viscosity (found 2026-12-25)
            d["mu_min"] = d["mu_max"] = 0.0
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
            return min(max(self.K * g ** (self.n - 1), self.mu_min), self.mu_max or float("inf"))
        if self.model == "HerschelBulkley":
            return min(self.viscosity or float("inf"), (self.tau0 + self.K * g ** self.n) / g)
        if self.model == "BirdCarreau":
            return self.mu_inf + (self.viscosity - self.mu_inf) * (1 + (self.lam * g) ** 2) ** ((self.n - 1) / 2)
        return self.viscosity


def problems(f: Fluid) -> list:
    """Values that no fluid has, in plain words; the dialog and every run refuse them. Until 2026-12-25 only the dialog looked,
    and only for a Newtonian viscosity of 0 and a missing K: a Carreau fluid with its two viscosities swapped thickened where
    it should thin, and a paste whose cap was typed as 0 flowed without any friction."""
    if f.model not in MODELS:
        return [f"This program does not know the fluid's viscosity model '{f.model}'."]
    v = (f.density, f.viscosity, f.K, f.n, f.tau0, f.mu_inf, f.lam, f.mu_min, f.mu_max)
    if not all(isinstance(x, (int, float)) and math.isfinite(x) for x in v):
        return ["One of the fluid's values is not a number."]
    out = []
    if f.density <= 0:
        out.append("The fluid's density must be above 0.")
    if f.model == "newtonian" and f.viscosity <= 0:
        out.append("The fluid's viscosity must be above 0.")
    if f.model in ("powerLaw", "HerschelBulkley") and f.K <= 0:
        out.append("The fluid's consistency K must be above 0.")
    if f.model != "newtonian" and f.n <= 0:
        out.append("The fluid's flow index n must be above 0 (below 1 it thins when sheared, above 1 it thickens).")
    if f.model == "HerschelBulkley" and (f.tau0 < 0 or f.viscosity < 0):
        out.append("The fluid's yield stress and viscosity cap cannot be negative.")
    if f.model == "powerLaw" and (min(f.mu_min, f.mu_max) < 0 or (f.mu_max and f.mu_max <= f.mu_min)):
        out.append("The fluid's upper viscosity limit must lie above the lower one (or be 0 for none).")
    if f.model == "BirdCarreau":
        if f.viscosity <= 0 or f.mu_inf < 0 or f.viscosity < f.mu_inf:
            out.append("The fluid's zero-shear viscosity (at rest) must be above 0 and not below its infinite-shear viscosity.")
        if f.lam < 0:
            out.append("The fluid's time constant cannot be negative.")
    return out


def _f(name, rho, mu, cat="Liquids", note="", **kw):
    return Fluid(name, rho, mu, category=cat, note=note, **kw)


LIBRARY: dict[str, Fluid] = {f.name: f for f in [
    _f("Air (20 °C, 1 atm)", 1.204, 1.825e-5, "Gases",
       "Treated as incompressible: valid below about Mach 0.3 (~100 m/s)."),
    _f("Water (20 °C)", 998.2, 1.0016e-3),
    _f("Water (40 °C)", 992.2, 6.53e-4),
    _f("Water (80 °C)", 971.8, 3.55e-4),
    _f("Seawater (20 °C, 35 g/kg)", 1024.8, 1.08e-3),
    _f("Glycerol (20 °C)", 1261, 1.41, note="Very temperature sensitive (8 to 10 % less per °C)."),
    _f("Ethylene glycol 50 % in water (20 °C)", 1065, 3.8e-3, note="Approximate."),
    _f("Hydraulic oil ISO VG 32 (40 °C)", 860, 0.0275, note="From the ISO grade: 32 mm²/s at 40 °C."),
    _f("Hydraulic oil ISO VG 46 (40 °C)", 870, 0.0400, note="From the ISO grade: 46 mm²/s at 40 °C."),
    _f("Olive oil (20 °C)", 911, 0.084, note="Typical value; varies with the oil and falls quickly when it is warmed."),
    _f("Gasoline (20 °C)", 740, 5.0e-4, note="Approximate; varies with blend."),
    _f("Diesel (20 °C)", 832, 3.5e-3, note="Approximate; varies with blend."),
    _f("Honey (20 °C)", 1420, 10.0, note="Varies widely (2-20 Pa·s) with water content and type."),
    # non-Newtonian
    _f("Blood (Carreau, Cho & Kensey 1991)", 1060, 0.056, "Non-Newtonian", model="BirdCarreau",
       mu_inf=0.00345, lam=3.313, n=0.3568,
       note="Carreau fit for whole blood, widely used in haemodynamics."),
    _f("Ketchup-like paste (Herschel-Bulkley)", 1100, 0.0, "Non-Newtonian", model="HerschelBulkley",
       tau0=14.0, K=5.0, n=0.4,
       note="Illustrative values; real products vary widely."),
    _f("Shear-thinning example (power law n = 0.5)", 1000, 1.0, "Non-Newtonian", model="powerLaw",
       K=0.5, n=0.5,
       note="Generic power-law fluid for studies; enter your own K and n."),
]}

DEFAULT = "Water (20 °C)"


def get(name: str) -> Fluid:
    return LIBRARY[name]


def wall_shear_stress(f: Fluid, rate: float) -> float:
    """Wall shear stress (Pa) of fully developed laminar flow in a round pipe at the apparent rate 8 U / D (1/s), for any
    of the viscosity models: the Rabinowitsch-Mooney equation, 8U/D = (4 / tw^3) int_0^tw t^2 g(t) dt, integrated by
    parts so that only the stress t(g) = mu(g) g is needed: 8U/D = (4/3) (gw - (1/tw^3) int_0^gw t(g)^3 dg), gw = shear
    rate at the wall. The pressure gradient is 4 tw / D. (Power law: tw = K ((3n+1)/(4n) 8U/D)^n, Metzner & Reed 1955.)"""
    import numpy as np
    if rate <= 0:
        return f.tau0 if f.model == "HerschelBulkley" else 0.0
    if f.newtonian:
        return f.viscosity * rate
    s = np.linspace(0.0, 1.0, 1201)[1:] ** 4            # fine near the axis, where the stress of a thinning fluid bends

    def apparent(gw):
        g = np.concatenate([[1e-12 * gw], gw * s])
        t3 = (_viscosities(f, g) * g) ** 3
        return 4.0 / 3.0 * (gw - float((0.5 * (t3[1:] + t3[:-1]) * np.diff(g)).sum()) / float(t3[-1]))
    lo, hi = 0.1 * rate, 2.0 * rate
    while apparent(hi) < rate and hi < 1e6 * rate:
        hi *= 2.0
    while apparent(lo) > rate and lo > 1e-9 * rate:
        lo *= 0.5
    for _ in range(60):
        mid = (lo * hi) ** 0.5
        lo, hi = (mid, hi) if apparent(mid) < rate else (lo, mid)
        if hi / lo < 1 + 1e-9:
            break
    return f.apparent_viscosity(hi) * hi


def _viscosities(f: Fluid, g):
    """Fluid.apparent_viscosity for an array of shear rates (> 0)."""
    import numpy as np
    if f.model == "powerLaw":
        return np.minimum(np.maximum(f.K * g ** (f.n - 1), f.mu_min), f.mu_max or np.inf)
    if f.model == "HerschelBulkley":
        return np.minimum(f.viscosity or np.inf, (f.tau0 + f.K * g ** f.n) / g)
    if f.model == "BirdCarreau":
        return f.mu_inf + (f.viscosity - f.mu_inf) * (1 + (f.lam * g) ** 2) ** ((f.n - 1) / 2)
    return np.full(len(g), f.viscosity)


def reynolds(f: Fluid, speed: float, diameter: float) -> float:
    """Reynolds number of the flow in a pipe (SI): rho U D / mu, for shear-dependent fluids Metzner and Reed's
    8 rho U^2 / tw - with it the laminar friction factor is 64 / Re for every fluid."""
    if speed <= 0 or diameter <= 0:
        return 0.0
    tw = wall_shear_stress(f, 8.0 * speed / diameter)
    return 8.0 * f.density * speed ** 2 / tw if tw > 0 else 0.0


def viscosity_cap(f: Fluid, shear_ref: float) -> float:
    """Largest viscosity handed to the solver (Pa s).

    Shear-thinning and yield-stress models go to (near) infinite viscosity where the shear
    rate goes to zero (pipe axis, stagnation points). A contrast of 1e5 between cells stalls
    the SIMPLE iteration, so the viscosity is capped at its value at 1 % of the flow's
    characteristic shear rate (U/D). Only nearly unsheared fluid is affected; the plug/core
    still moves as a plug.
    Shear-thickening fluids (n > 1) keep the user's limit (mu_max, or the Herschel-Bulkley mu0): their viscosity
    rises with the shear rate and the cap is one number for the whole field, so a cap at the low-shear value clipped
    the sheared flow itself (review 2026-12-24: K 0.5, n 1.5, U 1 m/s, D 10 mm - cap 0.5 Pa s against 14 Pa s at the
    wall, pressure drop about 25 x too low).
    """
    g = max(CAP_RATE * shear_ref, 1e-9)
    if f.model == "HerschelBulkley" and f.n > 1:
        # a paste that thickens: stiff below its yield stress and again where it is sheared fast
        return f.viscosity or max(f.apparent_viscosity(g), f.apparent_viscosity(g / CAP_RATE ** 2))
    if f.model == "powerLaw" and f.n > 1:
        return f.mu_max or NO_LIMIT
    return f.apparent_viscosity(g)


NO_LIMIT = 1e12         # Pa s: what the solver gets as its upper limit where there is none
CAP_RATE = 0.01         # the cap (and, for n > 1, the floor) is the viscosity at this fraction of the flow's shear rate


def foam_viscosity(f: Fluid, shear_ref: float = 0.0) -> tuple[float, dict]:
    """(nu for physicalProperties, laminar-model dict or {} for Newtonian), kinematic SI."""
    rho = f.density
    nu0 = f.viscosity / rho
    cap = viscosity_cap(f, shear_ref) if shear_ref > 0 else None
    if f.model == "powerLaw":
        mx = min(f.mu_max or NO_LIMIT, cap or NO_LIMIT)
        mn = f.mu_min or 1e-9
        if not f.mu_min and f.n > 1 and shear_ref > 0:
            # shear thickening: the viscosity falls to zero where the fluid is not sheared (pipe axis); held at its value
            # at 1 % of the flow's shear rate, the mirror image of the cap of the shear-thinning fluids
            mn = f.apparent_viscosity(CAP_RATE * shear_ref)
        return nu0, {"viscosityModel": "powerLaw", "k": f.K / rho, "n": f.n, "nuMin": mn / rho, "nuMax": mx / rho}
    if f.model == "HerschelBulkley":
        mu0 = cap or f.viscosity                                 # HB caps at nu0 = physicalProperties nu
        return mu0 / rho, {"viscosityModel": "HerschelBulkley", "k": f.K / rho, "n": f.n, "tau0": f.tau0 / rho}
    if f.model == "BirdCarreau":
        # OpenFOAM: nuInf + (nu0 - nuInf) (1 + (k g)^a)^((n-1)/a); a = 2 is the classic Carreau
        return nu0, {"viscosityModel": "BirdCarreau", "nuInf": f.mu_inf / rho, "k": f.lam, "n": f.n, "a": 2.0}
    return nu0, {}
