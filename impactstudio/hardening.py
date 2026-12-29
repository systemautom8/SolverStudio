"""The hardening curve of a ductile material from the three numbers of its tension test: yield strength (0.2 %), tensile
strength, and the strain at which the tensile strength is reached.

What it has to do: a tension test of the material in the program gives back the numbers typed in.

Until 2026-12-25 the curve was sigma = A + B p^n with A = yield, n = the uniform strain and B from the stress at the
tensile strength. It went through the right end point with the wrong slope (n = uniform strain is Considere's result for
sigma = K eps^n, without the A). Over the 388 hardening materials of the library the highest load of a tension test came
out up to 8 % above the tensile strength, at 0.37 of the entered strain in the middle, and - the unsafe part - the
stress at 0.2 % plastic strain up to 58 % above the yield strength for the built-in metals (AISI 1020: 331 instead of
210 MPa; up to 355 % in the installed libraries): a part loaded a little past its yield strength showed far too little
permanent strain.

The curve (sigma true stress, p plastic strain, E and nu elastic constants, Sy yield strength, Su tensile strength):
    p <= 0.002         sigma = Sy' = Sy exp(0.002 + 2 nu Sy' / E)               the 0.2 % yield strength is just that
    0.002 .. pu        sigma = St - c (exp(x (pu - p) / (pu - 0.002)) - 1)      Voce's saturating exponential
    p > pu             sigma = St (p / pu)^q                                    a power law: the neck of the test bar
  pu, St   plastic strain and true stress at the highest load. The strain entered is the whole true strain there, and
           the section has shrunk by exp(-p - 2 nu sigma / E):  pu = eps_u - St / E,  St = Su exp(pu + 2 nu St / E)
  c, x     the load sigma exp(-p - 2 nu sigma / E) is highest where dsigma/dp = m sigma, m = 1 / (1 - 2 nu St / E)
           (Considere's condition with the elastic contraction): c x = m St (pu - 0.002); and sigma(0.002) = Sy' gives x
  q        m pu: the same slope from both sides. Beyond the highest load a tension test says little about the material
           itself (the bar necks); a power law through the last good point is the usual low estimate of its stress.
(Data-sheet strengths are loads over the starting section; Sy' and St are the true stresses at those loads.)
No hardening at all (the true stress stays at the yield strength) when the tensile strength is not above the yield
strength, or when no strain is given for it.

How good it is: the three numbers come back exactly; what lies between them is an estimate, because three numbers do not
fix a curve. Published curves that share the same three numbers differ from each other by up to 34 % (tests/
bench_impact_materials.py F2). Of the shapes tried on 2026-12-25 this one lies in their middle: at most 16 % below the
twelve metals of Johnson & Cook 1983 (brass; the ferrous ones 9 %), 12 % above hot-rolled steels, 14 % above and 10 %
below stainless steels. Swift's K (e0 + p)^n fits the twelve metals better (6 %) but is up to 29 % too strong for
hot-rolled steels - the unsafe side - and jumps right after the yield point for numbers like those of AISI 4140.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

P0 = 0.002                   # plastic strain at which the yield strength is defined
PU_MIN = 0.002               # smallest plastic strain at the highest load (a strain entered below the elastic one)


@dataclass(frozen=True)
class Curve:
    """The numbers of the curve, MPa (sy: true stress at the 0.2 % yield point). flat: no hardening."""
    sy: float
    st: float = 0.0
    p0: float = 0.0
    pu: float = 0.0
    c: float = 0.0
    x: float = 0.0
    q: float = 0.0
    flat: bool = True

    def stress(self, p):
        """True stress (MPa) at the plastic strain p (number or array)."""
        p = np.maximum(np.asarray(p, float), 0.0)
        if self.flat:
            s = np.full(p.shape, self.sy)
        else:
            z = (self.pu - np.clip(p, self.p0, self.pu)) / (self.pu - self.p0)
            s = np.where(p <= self.p0, self.sy,
                         np.where(p <= self.pu, self.st - self.c * np.expm1(self.x * z),
                                  self.st * (np.maximum(p, self.pu) / self.pu) ** self.q))
        return float(s) if s.ndim == 0 else s

    def packed(self):
        """[sy, p0, pu, st, c, x, q] in GPa / - for the check solver's kernels (they evaluate the formula themselves)."""
        if self.flat:
            return [self.sy * 1e-3, 1.0, 2.0, self.sy * 1e-3, 0.0, 1.0, 0.0]
        return [self.sy * 1e-3, self.p0, self.pu, self.st * 1e-3, self.c * 1e-3, self.x, self.q]

    def table(self, p_end=10.0):
        """[(plastic strain, true stress MPa)] for a solver that takes a curve point by point; straight lines between
        the points stay within 0.05 % of the curve."""
        if self.flat:
            return [(0.0, self.sy), (1.0, self.sy)]
        k = int(min(max(40, math.ceil(40 * abs(self.x))), 400))
        low = np.linspace(self.p0, self.pu, k + 1)
        k2 = max(1, int(math.ceil(math.log(p_end / self.pu) / 0.0953)))        # steps of 10 % beyond the highest load
        high = self.pu * np.exp(np.linspace(0.0, math.log(p_end / self.pu), k2 + 1))[1:]
        x = np.concatenate([[0.0], low, high])
        return list(zip(x.tolist(), self.stress(x).tolist()))


def _shape(Q):
    """x of (exp(x) - 1) / x = Q (> 0): how much of the hardening comes early. 0 is a straight line, x < 0 a curve that
    bends upwards (a tensile strength hardly above the yield strength at a large strain)."""
    lo, hi = -700.0, 700.0
    for _ in range(200):
        x = 0.5 * (lo + hi)
        if (math.expm1(x) / x if abs(x) > 1e-12 else 1.0) < Q:
            lo = x
        else:
            hi = x
    x = 0.5 * (lo + hi)
    return x if abs(x) > 1e-6 else 1e-6                       # (the formula divides by it; 1e-6 is a straight line)


def _true(load, p, E, nu):
    """True stress where the load over the starting section is `load` at the plastic strain p: the section has shrunk by
    exp(-p - 2 nu sigma / E)."""
    s = load
    for _ in range(200):
        s, was = load * math.exp(p + min(2.0 * nu * s / E, 1.0)), s
        if abs(s - was) <= 1e-15 * s:
            break
    return s


def least_strain(uts_mpa, E_gpa, nu, pu=PU_MIN):
    """The strain at the tensile strength of a material that has a plastic strain of only pu there: a smaller one is
    impossible (stretching elastically to that stress takes more)."""
    E = float(E_gpa) * 1e3
    return pu + _true(float(uts_mpa), pu, E, nu) / E


def fit(yield_mpa, uts_mpa, eps_u, E_gpa, nu) -> Curve:
    """The curve of a material with this yield strength, tensile strength (MPa) and true strain at the tensile
    strength; E in GPa."""
    sy, su, E = float(yield_mpa), float(uts_mpa), float(E_gpa) * 1e3
    if su <= sy * (1.0 + 1e-9) or eps_u <= 0.0:
        return Curve(sy=sy, st=sy)
    c = (1.0 - 2.0 * nu) / E                                  # ln St + c St = ln Su + eps_u: Newton on ln St
    y = math.log(su) + eps_u
    for _ in range(60):
        s = math.exp(y)
        dy = (y + c * s - math.log(su) - eps_u) / (1.0 + c * s)
        y -= dy
        if abs(dy) < 1e-14:
            break
    st = math.exp(y)
    pu = eps_u - st / E
    if pu < PU_MIN:                                           # an impossible strain (least_strain): just after yielding
        pu = PU_MIN
        st = _true(su, pu, E, nu)
    p0 = min(P0, 0.5 * pu)
    sy = _true(sy, p0, E, nu)
    m = 1.0 / (1.0 - 2.0 * nu * st / E)
    slope = m * st * (pu - p0)                                # stress gained over pu - p0 at the slope of the end point
    x = _shape((st - sy) / slope)
    # (c from the yield strength, not from the slope: the curve starts at Sy to the last digit)
    return Curve(sy=sy, st=st, p0=p0, pu=pu, c=(st - sy) / math.expm1(x), x=x, q=m * pu, flat=False)


def of(mat) -> Curve:
    """The curve of a material (impactstudio.materials.Material or the like)."""
    return fit(mat.yield_mpa, mat.uts_mpa, mat.eps_u, mat.E, mat.nu)


def tensile_numbers(A, B, n, E_gpa, nu):
    """(tensile strength MPa, true strain at it) of a material that hardens as A + B p^n: where its load is highest."""
    E = float(E_gpa) * 1e3
    lo, hi = 1e-9, 5.0
    for _ in range(200):                                      # dsigma/dp (1 - 2 nu sigma / E) = sigma
        p = 0.5 * (lo + hi)
        s = A + B * p ** n
        if B * n * p ** (n - 1.0) * (1.0 - 2.0 * nu * s / E) > s:
            lo = p
        else:
            hi = p
    p = 0.5 * (lo + hi)
    s = A + B * p ** n
    return s * math.exp(-p - 2.0 * nu * s / E), p + s / E
