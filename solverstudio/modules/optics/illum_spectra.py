"""Colour and dispersion for the illumination study: light-source spectra, glass dispersion, CIE colorimetry.

Sources (docs/research_illumination.md, section 8):
  * CIE 1931 2-degree colour-matching functions x_bar, y_bar, z_bar, every 5 nm 380-780 nm of the CIE data set (DOI
    10.25039/CIE.DS.xvudnb9b) - cie1931_2deg_5nm.csv. y_bar is V(lambda): the luminous flux of the light is its Y;
  * Planck's law with the exact second radiation constant c2 = 1.438776877e-2 m K (NIST / CODATA);
  * Sellmeier coefficients of BK7 (N-BK7) and fused silica (Malitson) from the Sellmeier-equation table (secondary -
    the glass makers' sites refused automated reading); BK7 gives n_d = 1.516800, the app's catalogue index;
  * XYZ -> sRGB (IEC 61966-2-1 2003 amendment matrix, D65) for the colour picture only.

How a spectrum is used: the spectrum is cut into 5 nm bands; a photon's band is drawn with probability proportional to
(source power in the band) x V(lambda), so every photon carries the same luminous flux (the lumens the user gave / the
number of photons) and the luminous flux - the illuminance in lux - is estimated with the same accuracy as without
colour. Its X and Z are its Y times x_bar / y_bar and z_bar / y_bar at its wavelength. The wavelength inside the band is
the band's centre (the CIE table value; the 5 nm spacing is what the colour is computed on).
"""
from __future__ import annotations

import os

import numpy as np

C2_MK = 1.438776877e-2            # second radiation constant hc/k, m K (exact, CODATA)
_HERE = os.path.dirname(os.path.abspath(__file__))


def cie_table():
    """(lambda nm, x_bar, y_bar, z_bar) every 5 nm, 380-780 nm."""
    a = np.loadtxt(os.path.join(_HERE, "cie1931_2deg_5nm.csv"), delimiter=",", comments="#", skiprows=4)
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3]


# kind -> (label, unit of the value, default value)
SPECTRA = {
    "white": ("White (equal energy, no colour)", "", 0.0),
    "blackbody": ("Blackbody (incandescent / colour temperature)", "K", 2856.0),
    "mono": ("Single wavelength", "nm", 589.0),
}

# Sellmeier: n^2 = 1 + sum B_i lambda^2 / (lambda^2 - C_i), lambda in micrometres, C_i in um^2
GLASSES = {
    "N-BK7": ((1.03961212, 0.231792344, 1.01046945), (6.00069867e-3, 2.00179144e-2, 1.03560653e2)),
    "Fused silica": ((0.6961663, 0.4079426, 0.8974794), (0.004679148, 0.01351206, 97.934)),
}


def sellmeier(glass, lam_nm):
    B, C = GLASSES[glass]
    l2 = (np.asarray(lam_nm, float) / 1000.0) ** 2
    return np.sqrt(1.0 + sum(b * l2 / (l2 - c) for b, c in zip(B, C)))


def planck(lam_nm, T):
    """Relative spectral power of a blackbody at T kelvin (per unit wavelength)."""
    lam = np.asarray(lam_nm, float) * 1e-9
    return lam ** -5 / np.expm1(C2_MK / (lam * float(T)))


def bands(kind, value):
    """The source's luminous bands: (lambda nm, probability, X/Y, Z/Y). 'mono' is one band at that wavelength (CIE
    values interpolated linearly between the 5 nm rows)."""
    lam, xb, yb, zb = cie_table()
    if kind == "mono":
        L = float(value)
        if not 380.0 <= L <= 780.0:
            raise ValueError("The wavelength must be between 380 and 780 nm (the visible range of the CIE table).")
        x, y, z = (float(np.interp(L, lam, t)) for t in (xb, yb, zb))
        return np.array([L]), np.array([1.0]), np.array([x / y]), np.array([z / y])
    if kind == "blackbody":
        if not float(value) > 0:
            raise ValueError("A blackbody temperature must be above zero kelvin.")
        P = planck(lam, value)
    else:                                            # equal-energy white
        P = np.ones_like(lam)
    w = P * yb
    p = w / w.sum()
    return lam, p, xb / yb, zb / yb


def chromaticity_of(kind, value):
    """Exact (x, y) of the source's light on the 5 nm table (what both tracers must find on a target it lights)."""
    lam, xb, yb, zb = cie_table()
    if kind == "mono":
        x, y, z = (float(np.interp(float(value), lam, t)) for t in (xb, yb, zb))
    else:
        P = planck(lam, value) if kind == "blackbody" else np.ones_like(lam)
        x, y, z = float((P * xb).sum()), float((P * yb).sum()), float((P * zb).sum())
    s = x + y + z
    return x / s, y / s


def xyz_to_srgb(X, Y, Z, white_Y=None):
    """sRGB (0..1, gamma-encoded) of XYZ arrays for display; scaled so that white_Y (default: the largest Y) is 1."""
    X, Y, Z = (np.asarray(a, float) for a in (X, Y, Z))
    s = float(white_Y if white_Y else (np.nanmax(Y) if np.isfinite(Y).any() and np.nanmax(Y) > 0 else 1.0))
    M = np.array([[3.2406255, -1.5372080, -0.4986286], [-0.9689307, 1.8757561, 0.0415175],
                  [0.0557101, -0.2040211, 1.0569959]])
    rgb = np.einsum("ij,j...->...i", M, np.stack([X / s, Y / s, Z / s]))
    rgb = np.clip(np.nan_to_num(rgb), 0.0, 1.0)
    return np.where(rgb <= 0.0031308, 12.92 * rgb, 1.055 * rgb ** (1 / 2.4) - 0.055)
