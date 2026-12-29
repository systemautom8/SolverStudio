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

B2 is no upper limit everywhere (found 2026-12-25, until then the program called it the "upper estimate"). Measured
exponents of plain carbon steel are 0.26 to 0.76 (average 0.49) away from the sea and 0.37 to 0.98 (average 0.73) near
it: J. Alcantara et al., Marine Atmospheric Corrosion of Carbon Steel: A Review, Materials 10 (2017) 406, Table 6,
https://pmc.ncbi.nlm.nih.gov/articles/PMC5506973/ . With 0.98 instead of B2 = 0.575 a site loses 3.4 times as much in
20 years. For zinc in air with much sulphur dioxide ISO 9224 (6.2) itself advises an exponent of 1. So the study also
shows the loss that never slows down (steady_depth): the first-year rate times the years.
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
MAX_YEARS = 100.0                                     # ISO 9224's own tables end there (Table 3)
SOURCE = "ISO 9223:2012 Table 2 (first-year rates), ISO 9224:2012 Eqs. 1 and 3 and Table 2 (time exponents)"


def notes(metal: str, category: str, years: float) -> list:
    """What the numbers leave out for this metal, air and time, in plain words."""
    out = []
    if metal == "Aluminium":
        if category == CATEGORIES[0]:
            out.append("ISO 9223 calls the loss of aluminium in C1 negligible and gives no number for it.")
        if first_year_rate(metal, category)[1] is None:
            out.append("ISO 9223 gives no highest rate for aluminium in CX. Every number here comes from the lowest "
                       "one, so the real loss is larger.")
        out.append("Aluminium is eaten in pits that go much deeper than this even loss (ISO 9224, 6.4). So the study "
                   "does not say when it is eaten through. (ISO 9223 gives its rates in g/m²; 2.70 g/cm³ turns them "
                   "into µm.)")
    elif metal == "Carbon steel" and category != CATEGORIES[0]:
        out.append("Near the sea steel rusts faster than the standard's law. In bad places it never slows down and can "
                   "even speed up (Alcantara et al. 2017, section 9.3). Use the rows 'if it never slows down' there, "
                   "and hang up a test plate.")
    elif metal.startswith("Zinc") and category != CATEGORIES[0]:
        out.append("In air with much sulphur dioxide (heavy industry) zinc does not slow down (ISO 9224, 6.2). Use the "
                   "rows 'if it never slows down' there.")
    if years > 20:
        out.append("Beyond 20 years the standard's largest estimate is used: from then on the loss no longer slows "
                   "down (ISO 9224, Eq. 3). No measurement shows when that really happens.")
    # ISO 9224, introduction (contact of metals, gaps and pits are "not addressed") and 6.1 (gaps and sheltered steel)
    out.append("The numbers are for open steel that the rain washes. In gaps and under cover it rusts much faster, and "
               "places where two different metals touch are not covered at all (ISO 9224, introduction and 6.1)."
               if metal == "Carbon steel" else
               "The numbers are for an open surface of one metal. Gaps, and places where two different metals touch, "
               "are not covered (ISO 9224, introduction).")
    if metal != "Aluminium":
        out.append("A part that carries load breaks before it is eaten through: check its strength with the thickness "
                   "that is left.")
    return out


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


def steady_depth(r_um: float, years: float, b: float) -> float:
    """Depth when the loss never slows down: the first-year rate kept up. Within the first year the standard's own law
    gives more (t^b > t there), so that is used: this number is never the smaller one."""
    return r_um * float(years) if years >= 1.0 else depth(r_um, years, b)


def steady_years(r_um: float, d_um: float, b: float) -> float:
    """Inverse of steady_depth; inf if the rate is 0."""
    return d_um / r_um if 0 < r_um <= d_um else years_to(r_um, d_um, b)
