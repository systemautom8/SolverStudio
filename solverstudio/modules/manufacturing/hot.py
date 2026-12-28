"""Properties of hot metal for the Manufacturing study: strength and expansion (residual stress stage, mech.py), conductivity
and specific heat (heat_skfem.py, heat_fenicsx.py).

Until 2026-12-25 a metal kept its room-temperature strength up to melting (only the README said so). Now
    yield at T     = room-temperature yield x k(T)
    hardening at T = room-temperature hardening slope x k(T)
with k from published tests where a source was opened (below), linear between its points. From the hottest tested
temperature to the solidus k falls in a straight line to FLOOR: a melt carries no stress, but a plasticity solver needs
some strength to work with.

Conductivity, specific heat and expansion follow published curves for the stainless steels 304 / 304L / 316 and for
plain carbon steel 1018 / 1020, the metals a source was opened for. A library metal takes the curve as it is published
(its one round number at 20 degC gives way to it); a value the user set himself is kept at 20 degC and the curve is
scaled to it (_shares). Every other metal keeps its room-temperature values, and every metal its stiffness: a modulus that
falls with temperature moves the residual stress of the bar of tests/bench_manufacturing_ref.py R4 by less than 1 %.

Melting (or a full anneal) also wipes out the hardening the metal had collected: from `anneal` on, an element starts
again free of stress and of plastic strain when it has cooled below that temperature for the last time (mech.py).

Sources, opened 2026-12-25
  stainless 304 / 304L and 316 / 316L: Steel Construction Institute, Design Manual for Structural Stainless Steel,
      4th edition (SCI P413, 2017), Table 8.1 page 115, 0.2 % proof strength factor k_p0.2: "Austenitic I" (1.4301,
      1.4307, 1.4318) and "Austenitic II" (1.4401, 1.4404, 1.4541), 20 to 1100 degC
  carbon steel: Seif, Main, Weigand, Sadek, Choe, Zhang, Gross, Luecke, McColskey, Temperature-Dependent Material Modeling
      for Structural Steels, NIST Technical Note 1907 (2016), eq. (2.4) with Table 2-2 "ordinary" steels, fitted from 300 to
      800 degC:  k = r5 + (1 - r5) exp(-((T - 20) / r3)^r1 / 2 - ((T - 20) / r4)^r2 / 2)
      https://nvlpubs.nist.gov/nistpubs/TechnicalNotes/NIST.TN.1907.pdf ; the same table's quenched-and-tempered plate
      (one steel, 689 MPa yield) stands in for 4140 Q&T
  stainless, conductivity 14.6 + 1.27e-2 T W/(m K) and specific heat 450 + 0.28 T - 2.91e-4 T^2 + 1.34e-7 T^3 J/(kg K):
      SCI P413 eqs (8.39) and (8.37), page 125; mean expansion from 20 degC to T: its Table 8.4 (austenitic), same page
  carbon steel, conductivity, specific heat (with its peak of 5000 J/(kg K) at 735 degC, where the steel changes its
      structure) and length: EN 1993-1-2:2005 eqs (3.3), (3.2) and (3.1), pages 26, 25 and 23, 20 to 1200 degC
      https://www.phd.eng.br/wp-content/uploads/2015/12/en.1993.1.2.2005.pdf
  aluminium 6061-T6: B. W. Allen, Creep and Elevated Temperature Mechanical Properties of 5083 and 6061 Aluminum, M.S.
      thesis, Virginia Tech (2012), Table A-2: mean of four tests at each temperature, 25 to 500 degC, 6061-T651
      https://vtechworks.lib.vt.edu/items/1698ea55-16b9-44ad-b408-80333ab1c0f5
  Ti-6Al-4V and copper: the softening term 1 - ((T - 25) / (T_melt - 25))^m of published Johnson-Cook sets, measured at
      high strain rates (a stand-in for slow tests): m 0.8, T_melt 1605 degC (Lesuer et al., LLNL UCRL-JC-134118, 2001);
      m 1.09, T_melt 1356 K (Johnson & Cook 1983, OFHC copper) - quotes in docs/research_failure_creep_corrosion.md
  full anneal of 304 / 316 stainless at 1000 degC: code_aster V7.22.140 (HSNV140) after L. Depradeux, thesis INSA Lyon
      (2004), 316L: hardening begins to go at 600 degC and is gone at 1000 degC. Other metals: at the solidus.
"""
from __future__ import annotations

import math

import numpy as np

FLOOR = 0.01             # share of the room-temperature strength a melt keeps in the model

_T = list(range(100, 1101, 100))
_AUST_1 = ([20.0] + _T, [1.0, .78, .65, .60, .55, .50, .46, .38, .25, .15, .07, .05])
_AUST_2 = ([20.0] + _T, [1.0, .86, .72, .67, .62, .60, .56, .50, .41, .22, .14, .07])
_SCI = "SCI P413 (2017), Table 8.1"


def _nist(r1, r2, r3, r4, r5):
    T = [20.0, 100.0, 200.0, 300.0, 400.0, 450.0, 500.0, 550.0, 600.0, 650.0, 700.0, 750.0, 800.0]
    return T, [max(r5 + (1 - r5) * math.exp(-0.5 * ((t - 20) / r3) ** r1 - 0.5 * ((t - 20) / r4) ** r2), FLOOR) for t in T]


def _jc(m, T_melt, T_room=25.0):
    """1 - T*^m up to 0.9 of the way to melting."""
    x = [0.0, .02, .05, .1, .2, .3, .4, .5, .6, .7, .8, .9]
    return [T_room + v * (T_melt - T_room) for v in x], [1.0 - v ** m for v in x]


_CARBON = _nist(7.514, 1.0, 588.0, 676.0, 0.090)
_QT = _nist(10.143, 1.0, 589.0, 837.0, 0.0)
_AL6061 = ([25.0, 50.0, 100.0, 150.0, 200.0, 250.0, 300.0, 350.0, 400.0, 450.0, 500.0],
           [v / 319.25 for v in (319.25, 312.75, 298.5, 280.0, 241.75, 177.0, 101.0, 63.5, 31.25, 13.0, 8.75)])

# library material -> (temperatures, k, source in a few words, measured on this metal?)
TABLES = {
    "AISI 304 Stainless, annealed": (*_AUST_1, _SCI, True),
    "AISI 304L Stainless, annealed": (*_AUST_1, _SCI, True),
    "AISI 316 Stainless, annealed": (*_AUST_2, _SCI, True),
    "AISI 1020 Steel, hot rolled": (*_CARBON, "NIST TN 1907 (2016), structural steel", True),
    "AISI 1018 Steel, cold drawn": (*_CARBON, "NIST TN 1907 (2016), hot-rolled structural steel", False),
    "AISI 4140 Steel, Q&T": (*_QT, "NIST TN 1907 (2016), a quenched-and-tempered plate", False),
    "Aluminum 6061-T6": (*_AL6061, "Allen, Virginia Tech (2012), 6061-T651", True),
    "Titanium Ti-6Al-4V, annealed": (*_jc(0.8, 1605.0), "Johnson-Cook set, LLNL (2001), fast tests", False),
    "Copper C11000, annealed": (*_jc(1.09, 1356.0 - 273.15), "Johnson & Cook (1983), OFHC copper, fast tests", False),
    "OFHC copper (Johnson-Cook 1983/85)": (*_jc(1.09, 1356.0 - 273.15), "Johnson & Cook (1983), fast tests", True),
    "Armco iron (Johnson-Cook 1983/85)": (*_jc(0.55, 1811.0 - 273.15), "Johnson & Cook (1983), fast tests", True),
}
ANNEAL = {n: (1000.0, "code_aster V7.22.140 after Depradeux (2004), 316L") for n in
          ("AISI 304 Stainless, annealed", "AISI 304L Stainless, annealed", "AISI 316 Stainless, annealed")}


def _stainless():
    T = [20.0] + [100.0 * i for i in range(1, 13)]
    return (T, [14.6 + 1.27e-2 * t for t in T], [450.0 + 0.28 * t - 2.91e-4 * t ** 2 + 1.34e-7 * t ** 3 for t in T],
            "SCI P413 (2017), eqs 8.37 and 8.39")


def _carbon():
    # the temperatures lie closer where the specific heat peaks: its integral is within 0.6 % of the equations'
    T = [20.0, 100.0, 200.0, 300.0, 400.0, 500.0, 550.0, 600.0, 650.0, 680.0, 700.0, 712.0, 720.0, 726.0, 730.0, 733.0, 735.0,
         737.0, 740.0, 745.0, 752.0, 762.0, 778.0, 800.0, 830.0, 860.0, 900.0, 1200.0]

    def c(t):
        return (425.0 + 0.773 * t - 1.69e-3 * t ** 2 + 2.22e-6 * t ** 3 if t < 600 else 666.0 + 13002.0 / (738.0 - t)
                if t < 735 else 545.0 + 17820.0 / (t - 731.0) if t < 900 else 650.0)
    return T, [54.0 - 0.0333 * t if t < 800 else 27.3 for t in T], [c(t) for t in T], "EN 1993-1-2, eqs 3.2 and 3.3"


def _carbon_length():
    T = [20.0] + [100.0 * i for i in range(1, 8)] + [750.0, 800.0, 860.0, 900.0, 1000.0, 1100.0, 1200.0]

    def dl(t):
        return 1.2e-5 * t + 0.4e-8 * t ** 2 - 2.416e-4 if t < 750 else 1.1e-2 if t <= 860 else 2e-5 * t - 6.2e-3
    return T, [1.216e-5] + [dl(t) / (t - 20.0) for t in T[1:]], "EN 1993-1-2, eq. 3.1"


_AUSTENITIC = ("AISI 304 Stainless, annealed", "AISI 304L Stainless, annealed", "AISI 316 Stainless, annealed")
_PLAIN = ("AISI 1020 Steel, hot rolled", "AISI 1018 Steel, cold drawn")
# library material -> (temperatures, conductivity W/(m K), specific heat J/(kg K), source)
HEAT = {**{n: _stainless() for n in _AUSTENITIC}, **{n: _carbon() for n in _PLAIN}}
# library material -> (temperatures, mean expansion from 20 degC to T in 1/K, source)
EXPANSION = {**{n: ([20.0] + _T, [v * 1e-6 for v in (16.7, 16.7, 17.2, 17.7, 18.1, 18.4, 18.8, 19.1, 19.4, 19.4, 19.7, 20.0)],
                    "SCI P413 (2017), Table 8.4") for n in _AUSTENITIC},
             **{n: _carbon_length() for n in _PLAIN}}


def _shares(mat, key, own, T, v, at):
    """The published values v(T) as shares of the study's own value: of the library's number where the study has that one
    (the curve is then used as published), else of the curve's value at `at` degC, the temperature such a number is
    quoted for - a user's own number is kept there and the curve scaled to it."""
    from ...core.materials import LIBRARY
    lib = LIBRARY.get(mat.get("name", ""))
    same = lib is not None and own and abs(float(getattr(lib, key, 0) or 0) / float(own) - 1.0) < 1e-6
    base = float(own) if same else float(np.interp(at, T, v))
    return [float(x) / base for x in v]


class Share:
    """Conductivity k and specific heat c of a metal as shares of their room-temperature values: linear between the table's
    temperatures, constant beyond them; h(T) = the integral of c from the first temperature on (K)."""

    def __init__(self, t):
        self.T, self.K, self.C = (np.asarray(t[x], float) for x in ("T", "k", "c"))
        self.slope = np.diff(self.C) / np.diff(self.T)
        self.H = np.r_[0.0, np.cumsum(0.5 * (self.C[1:] + self.C[:-1]) * np.diff(self.T))]

    def k(self, T):
        return np.interp(T, self.T, self.K)

    def c(self, T):
        return np.interp(T, self.T, self.C)

    def h(self, T):
        T = np.asarray(T, float)
        i = np.clip(np.searchsorted(self.T, T, side="right") - 1, 0, len(self.slope) - 1)
        d = np.clip(T, self.T[0], self.T[-1]) - self.T[i]
        return (self.H[i] + self.C[i] * d + 0.5 * self.slope[i] * d * d + np.minimum(T - self.T[0], 0.0) * self.C[0]
                + np.maximum(T - self.T[-1], 0.0) * self.C[-1])


def heat(mat, k=None, cp=None) -> dict | None:
    """dict(T, k, c, src): conductivity and specific heat at T as shares of the study's own values k W/(m K) and cp J/(kg K)
    (default: the material's), None = constant. A material may bring its own table: mat["hot_heat"] = [[temperature degC,
    share of k, share of c], ...]; or name the library metal whose curve it follows: mat["hot_like"]."""
    if not mat:
        return None
    k, cp = k or mat.get("k_wmk"), cp or mat.get("cp")
    own = mat.get("hot_heat")
    if own:
        P = sorted([float(v) for v in row] for row in own)
        if len(P) < 2 or min(min(r[1:3]) for r in P) <= 0:
            raise ValueError(f"The table of conductivity and specific heat of '{mat.get('name', '?')}' needs two or more "
                             "temperatures and shares above 0.")
        return dict(T=[r[0] for r in P], k=[r[1] for r in P], c=[r[2] for r in P], src="the material's own data")
    t = HEAT.get(mat.get("name", "")) or HEAT.get(mat.get("hot_like", ""))
    return dict(T=list(t[0]), k=_shares(mat, "k_wmk", k, t[0], t[1], 20.0), c=_shares(mat, "cp", cp, t[0], t[2], 20.0),
                src=t[3]) if t else None


def expansion(mat, alpha=None) -> dict | None:
    """dict(T, a, src): the mean expansion from 20 degC to T as a share of the study's own coefficient (1/K, default: the
    material's; such a number is quoted for 20 to 100 degC), None = constant."""
    t = (EXPANSION.get(mat.get("name", "")) or EXPANSION.get(mat.get("hot_like", ""))) if mat else None
    return dict(T=list(t[0]), a=_shares(mat, "alpha", alpha or mat.get("alpha"), t[0], t[1], 100.0), src=t[2]) if t else None


def heat_words(mat, k=None, cp=None) -> str:
    """What the heat solvers take for a material's conductivity and specific heat, in one line (the Process panel)."""
    n, t = mat.get("name", "?"), heat(mat, k, cp)
    if t is None:
        return (f"{n}: conductivity and specific heat stay at their room-temperature values - no published curve of this metal is "
                "in the program, so temperatures near the melt are less accurate.")
    k, cp = float(k or mat.get("k_wmk") or 0), float(cp or mat.get("cp") or 0)
    a, b = (np.array([np.interp(q, t["T"], t["k"]) * k, np.interp(q, t["T"], t["c"]) * cp]) for q in (20.0, 600.0))
    return (f"{n}: conductivity {a[0]:.0f} W/m·K at 20 °C and {b[0]:.0f} at 600 °C, specific heat {a[1]:.0f} and {b[1]:.0f} J/kg·K "
            f"({t['src']}).")


def curve(mat) -> dict | None:
    """How the strength of a material falls with temperature: dict(T, k, kh, src, own) - k scales the yield strength, kh the
    hardening slope - or None when no source is known. A material may bring its own table: mat["hot_yield"] =
    [[temperature degC, share of the room-temperature yield(, share of the hardening slope)], ...]; or name the library
    metal whose table it uses: mat["hot_like"]."""
    if not mat:
        return None
    own = mat.get("hot_yield")
    if own:
        P = sorted([float(v) for v in row] for row in own)
        if len(P) < 2 or min(r[1] for r in P) <= 0 or min(r[-1] for r in P) < 0:
            raise ValueError(f"The hot strength table of '{mat.get('name', '?')}' needs two or more temperatures, each with a "
                             "share of the room-temperature yield above 0.")
        return dict(T=[r[0] for r in P], k=[r[1] for r in P], kh=[r[-1] for r in P], src="the material's own data", own=True)
    t = TABLES.get(mat.get("name", "")) or TABLES.get(mat.get("hot_like", ""))
    return dict(T=list(t[0]), k=list(t[1]), kh=list(t[1]), src=t[2], own=t[3]) if t else None


def words(mat) -> str:
    """What the residual stress stage takes for a material's strength, in one line (the Process panel)."""
    n, y, c = mat.get("name", "?"), float(mat.get("yield_mpa") or 0), curve(mat)
    if y <= 0:
        return f"{n}: no yield strength - it stays elastic."
    if c is None:
        return (f"{n}: yield strength {y:g} MPa at every temperature - no published strength at high temperature is known, so "
                "residual stress near the hot zone is not reliable.")
    at = ", ".join(f"{np.interp(t, c['T'], c['k']) * 100:.0f} % of it at {t} °C" for t in (300, 600) if t <= c["T"][-1])
    return f"{n}: yield strength {y:g} MPa at room temperature, {at} ({c['src']})."


def anneal(mat, solidus=None):
    """(temperature degC, source) above which the metal forgets its hardening: a published full anneal, else the
    solidus; None when neither is known."""
    if not mat:
        return None
    if float(mat.get("t_anneal") or 0) > 0:
        return float(mat["t_anneal"]), "the material's own data"
    a = ANNEAL.get(mat.get("name", "")) or ANNEAL.get(mat.get("hot_like", ""))
    if a and (solidus is None or a[0] < solidus):
        return a
    return (float(solidus), "melting") if solidus else None


def table(mat, solidus=None, alpha=None) -> dict:
    """dict(T, k, kh, a) as the stress solvers use it: the published points of the strength, then the straight line to FLOOR
    at the solidus; a: the mean expansion from 20 degC as a share of the study's own coefficient alpha. A material without
    a source keeps its strength: one point, 1."""
    c = curve(mat)
    if c is None:
        return dict(T=[20.0], k=[1.0], kh=[1.0], a=[1.0])
    P = list(zip(c["T"], c["k"], c["kh"]))
    if solidus:
        P = [p for p in P if p[0] < solidus - 1.0]
        P.append((float(solidus), min([FLOOR] + [p[1] for p in P[-1:]]), min([FLOOR] + [p[2] for p in P[-1:]])))
    x = expansion(mat, alpha)
    T = [float(p[0]) for p in P]
    if x:                                               # (one list of temperatures for all: straight lines stay the same)
        T = sorted(set(T) | {t for t in x["T"] if t < (solidus or np.inf)})
    a = np.interp(T, x["T"], x["a"]).tolist() if x else [1.0] * len(T)
    return dict(T=T, k=np.interp(T, [p[0] for p in P], [p[1] for p in P]).tolist(),
                kh=np.interp(T, [p[0] for p in P], [p[2] for p in P]).tolist(), a=a)
