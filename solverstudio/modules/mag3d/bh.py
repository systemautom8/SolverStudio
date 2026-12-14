"""B-H curves of soft magnetic materials (nonlinear magnetostatics), numpy only: imported by the study code and by the
FEniCSx child (the solver pack's Python), so both solvers - and Elmer, through a dense table written from it - use the
SAME curve.

A curve is given as points (H A/m, B T) with H and B increasing. Between the points H(B) is a monotone cubic Hermite
interpolant (Fritsch-Carlson slopes: no overshoot, never a negative permeability); above the last point the material
is taken as saturated, dH/dB = 1 / mu0 (B = mu0 H + const). The solvers need the reluctivity nu(b) = H(b) / b and its
derivative with respect to b^2 (Newton); the stored energy needs w(b) = integral_0^b H db'.
"""
from __future__ import annotations

import numpy as np

MU0 = 4e-7 * np.pi          # H/m (the solvers use this value; the 2019 SI value differs by 5e-10 relative)


class BHCurve:
    def __init__(self, points):
        p = np.asarray(points, float).reshape(-1, 2)
        H, B = p[:, 0], p[:, 1]
        if H[0] != 0 or B[0] != 0:                        # through the origin
            H, B = np.concatenate([[0.0], H]), np.concatenate([[0.0], B])
        if np.any(np.diff(H) <= 0) or np.any(np.diff(B) <= 0):
            raise ValueError("B-H curve: H and B must both increase from point to point.")
        self.B, self.H = B, H
        d = np.diff(H) / np.diff(B)                       # secant slopes dH/dB
        m = np.empty_like(B)
        m[0], m[-1] = d[0], d[-1]
        m[1:-1] = np.where(d[:-1] * d[1:] > 0, 2.0 / (1.0 / d[:-1] + 1.0 / d[1:]), 0.0)   # harmonic mean (F-C)
        self.m = m
        # energy: dense cumulative integral of H dB
        bb = np.linspace(0.0, B[-1], 4001)
        hh = self.H_of(bb)
        self._wb = bb
        self._w = np.concatenate([[0.0], np.cumsum(0.5 * (hh[1:] + hh[:-1]) * np.diff(bb))])

    def _herm(self, b):
        B, H, m = self.B, self.H, self.m
        b = np.asarray(b, float)
        i = np.clip(np.searchsorted(B, b, side="right") - 1, 0, len(B) - 2)
        h = B[i + 1] - B[i]
        t = (b - B[i]) / h
        h00, h10, h01, h11 = 2 * t ** 3 - 3 * t ** 2 + 1, t ** 3 - 2 * t ** 2 + t, -2 * t ** 3 + 3 * t ** 2, t ** 3 - t ** 2
        val = h00 * H[i] + h10 * h * m[i] + h01 * H[i + 1] + h11 * h * m[i + 1]
        dt = ((6 * t ** 2 - 6 * t) * H[i] + (3 * t ** 2 - 4 * t + 1) * h * m[i] + (-6 * t ** 2 + 6 * t) * H[i + 1]
              + (3 * t ** 2 - 2 * t) * h * m[i + 1]) / h
        return val, dt

    def H_of(self, b):
        b = np.abs(np.asarray(b, float))
        v, _ = self._herm(np.minimum(b, self.B[-1]))
        return np.where(b > self.B[-1], self.H[-1] + (b - self.B[-1]) / MU0, v)

    def dH_db(self, b):
        b = np.abs(np.asarray(b, float))
        _, d = self._herm(np.minimum(b, self.B[-1]))
        return np.where(b > self.B[-1], 1.0 / MU0, d)

    def nu(self, b):
        """Reluctivity H / B (m/H); at b -> 0 the initial slope."""
        b = np.abs(np.asarray(b, float))
        small = b < 1e-9
        bs = np.where(small, 1.0, b)
        return np.where(small, self.m[0], self.H_of(bs) / bs)

    def dnu_db2(self, b):
        """d nu / d (b^2) = (H' b - H) / (2 b^3)."""
        b = np.abs(np.asarray(b, float))
        small = b < 1e-6
        bs = np.where(small, 1.0, b)
        return np.where(small, 0.0, (self.dH_db(bs) * bs - self.H_of(bs)) / (2 * bs ** 3))

    def energy(self, b):
        """w(b) = integral_0^b H db' (J/m^3)."""
        b = np.abs(np.asarray(b, float))
        w = np.interp(np.minimum(b, self.B[-1]), self._wb, self._w)
        bl = self.B[-1]
        x = np.maximum(b - bl, 0.0)
        return w + self.H[-1] * x + x * x / (2 * MU0)

    def mu_r_initial(self):
        return 1.0 / (MU0 * self.m[0])

    def table(self, n=300, b_max=None):
        """(B, H) rows for a solver that interpolates a table itself (Elmer): dense, to the curve's end and on along
        the saturated line to b_max."""
        b_end = float(self.B[-1])
        b_max = max(float(b_max or 0.0), 1.6 * b_end)
        bb = np.unique(np.concatenate([np.linspace(0.0, b_end, n), self.B, np.linspace(b_end, b_max, 40)]))
        return np.stack([bb, self.H_of(bb)], axis=1)


# TEAM Problem 13 steel (problem statement Fig. 3, docs/research_mag3d.md): (B T, H A/m) points 1-27, and above 1.8 T
# Eq. (1) B = mu0 H + (a H^2 + b H + c) up to 2.22 T, then B = mu0 H + Ms
TEAM13_TABLE = [(0, 0), (0.0025, 16), (0.0050, 30), (0.0125, 54), (0.025, 93), (0.05, 143), (0.10, 191),
                (0.20, 210), (0.30, 222), (0.40, 233), (0.50, 247), (0.60, 258), (0.70, 272), (0.80, 289),
                (0.90, 313), (1.00, 342), (1.10, 377), (1.20, 433), (1.30, 509), (1.40, 648), (1.50, 933),
                (1.55, 1228), (1.60, 1934), (1.65, 2913), (1.70, 4993), (1.75, 7189), (1.80, 9423)]
TEAM13_ABC = (-2.381e-10, 2.327e-5, 1.590)
TEAM13_MS = 2.16


def team13_points():
    """(H, B) points of the TEAM 13 steel: the table, then Eq. (1) sampled from 1.8 T to 2.22 T and beyond (the
    saturated line B = mu0 H + Ms)."""
    pts = [(h, b) for b, h in TEAM13_TABLE]
    a, b_, c = TEAM13_ABC
    # Eq. (1) is a parabola in H with its vertex at H = -b / 2a (48,866 A/m, 2.22 T + mu0 H): sampled up to there
    h_top = -b_ / (2 * a)
    for h in np.linspace(9423.0, h_top, 40)[1:]:
        pts.append((float(h), float(MU0 * h + a * h * h + b_ * h + c)))
    for h in (h_top * 2, h_top * 4):
        pts.append((float(h), float(MU0 * h + TEAM13_MS)))
    return pts


PRESETS = {"TEAM 13 steel (Nakata)": team13_points}
