"""Atmospheric corrosion over the years: ISO 9223:2012 first-year rates and ISO 9224:2012 thinning law.

Read 2026-12-10 on the standards' official previews; quotes and URLs in docs/research_failure_creep_corrosion.md
(section 3). This is a standard's formula, not a simulation:
  * the category's first-year corrosion rate r_corr (ISO 9223 Table 2, micrometres per year; aluminium only in
    g/(m2 a), turned into micrometres with 2.70 g/cm3 here);
  * the depth after t years D = r_corr t^b for t <= 20 (ISO 9224 Eq. 1) and, as the standard's maximum estimate
    beyond 20 years, D = r_corr [20^b + b 20^(b - 1) (t - 20)] (Eq. 3);
  * b = B1 (average of the ISO CORRAG exposures) or B2 (B1 + 2 standard deviations, the upper limit) - Table 2.
Uniform thinning only: ISO 9223 NOTE 4 says pitting can matter more for aluminium; crevices, galvanic contact and
coating breakdown are not in the model.
"""
from __future__ import annotations

import math

METALS = ("Carbon steel", "Zinc (galvanised coating)", "Copper", "Aluminium")
CATEGORIES = ("C1 very low", "C2 low", "C3 medium", "C4 high", "C5 very high", "CX extreme")
# ISO 9223:2012 Table 2, first-year rates in micrometres per year: (lower, upper); None = no bound printed
_RATE_UM = {
    "Carbon steel": ((0.0, 1.3), (1.3, 25.0), (25.0, 50.0), (50.0, 80.0), (80.0, 200.0), (200.0, 700.0)),
    "Zinc (galvanised coating)": ((0.0, 0.1), (0.1, 0.7), (0.7, 2.1), (2.1, 4.2), (4.2, 8.4), (8.4, 25.0)),
    "Copper": ((0.0, 0.1), (0.1, 0.6), (0.6, 1.3), (1.3, 2.8), (2.8, 5.6), (5.6, 10.0)),
}
# aluminium: printed in g/(m2 a) only ("negligible", <= 0.6, 0.6-2, 2-5, 5-10, > 10)
_AL_G = ((0.0, 0.0), (0.0, 0.6), (0.6, 2.0), (2.0, 5.0), (5.0, 10.0), (10.0, None))
AL_DENSITY = 2.70                                     # g/cm3: 1 g/(m2 a) = 1 / 2.70 micrometres per year
# ISO 9224:2012 Table 2: (B1, B2)
EXPONENTS = {"Carbon steel": (0.523, 0.575), "Zinc (galvanised coating)": (0.813, 0.873), "Copper": (0.667, 0.726),
             "Aluminium": (0.728, 0.807)}
SOURCE = "ISO 9223:2012 Table 2 (first-year rates), ISO 9224:2012 Eqs. 1 and 3 and Table 2 (time exponents)"


def first_year_rate(metal: str, category: str):
    """(lower, upper) first-year rate in micrometres per year of a category; upper None = no upper bound."""
    k = CATEGORIES.index(category)
    if metal == "Aluminium":
        lo, hi = _AL_G[k]
        return lo / AL_DENSITY, (None if hi is None else hi / AL_DENSITY)
    return _RATE_UM[metal][k]


def depth(r_um: float, years: float, b: float) -> float:
    """Corrosion depth (micrometres) after `years` at first-year rate r (ISO 9224 Eq. 1, and Eq. 3 beyond 20 y)."""
    t = float(years)
    if t <= 20.0:
        return r_um * t ** b
    return r_um * (20.0 ** b + b * 20.0 ** (b - 1.0) * (t - 20.0))


def years_to(r_um: float, d_um: float, b: float) -> float:
    """Years until the depth reaches d_um (inverse of depth); inf if the rate is 0."""
    if r_um <= 0:
        return math.inf
    if d_um <= r_um * 20.0 ** b:
        return (d_um / r_um) ** (1.0 / b)
    return 20.0 + (d_um / r_um - 20.0 ** b) / (b * 20.0 ** (b - 1.0))
