"""Closed forms of electronics cooling - every formula with its source in docs/research_electronics_thermal.md (the
section number is given at each function).

Units: SI inside the formulas (m, W, K); the helpers that take model dimensions say mm where they do.
"""
from __future__ import annotations

import math

import numpy as np

SIGMA = 5.670374419e-8          # Stefan-Boltzmann constant W/(m^2 K^4), CODATA 2018 (research section 9)
G = 9.80665                     # standard gravity m/s^2
T0K = 273.15

# Dry air at 1 atm (research section 8, Engineering ToolBox "Dry Air Properties"): T [K], k [W/(m K)], nu [m^2/s],
# alpha [m^2/s], Pr - linear between rows, held at the ends (250 - 400 K).
AIR = np.array([
    # T      k          nu          alpha       Pr
    [250.0, 0.02227, 1.132e-5, 15.72e-6, 0.720],
    [300.0, 0.02624, 1.568e-5, 22.18e-6, 0.707],
    [350.0, 0.03003, 2.056e-5, 29.50e-6, 0.697],
    [400.0, 0.03365, 2.591e-5, 37.66e-6, 0.688],
])


def air(T_K):
    """Air properties at temperature T_K (K): dict k, nu, alpha, Pr (table rows, linear between them; held at the
    ends of the table)."""
    T = float(np.clip(T_K, AIR[0, 0], AIR[-1, 0]))
    return {k: float(np.interp(T, AIR[:, 0], AIR[:, i])) for i, k in enumerate(("T", "k", "nu", "alpha", "Pr")) if i}


# ----------------------------------------------------------------------------- printed circuit board (sections 1, 2)
def layer_k(layer, k_cu, k_diel):
    """(in-plane, through-plane) conductivity W/(m K) of one layer: a copper layer with coverage f (0..1) is copper
    and dielectric side by side, k = f k_cu + (1 - f) k_diel in both directions (the copper's area share; the
    dielectric fills the gaps) - a modelling assumption of this app (research section 1: not found verbatim in a
    readable source); a dielectric layer has its own (k_xy, k_z)."""
    if layer.get("kind") == "copper":
        f = min(max(float(layer.get("coverage", 100.0)) / 100.0, 0.0), 1.0)
        kc = float(layer.get("k", k_cu) or k_cu)
        kd = float(k_diel[1] if isinstance(k_diel, (tuple, list)) else k_diel)
        k = f * kc + (1.0 - f) * kd
        return k, k
    kxy = float(layer.get("k_xy") or (k_diel[0] if isinstance(k_diel, (tuple, list)) else k_diel))
    kz = float(layer.get("k_z") or (k_diel[1] if isinstance(k_diel, (tuple, list)) else k_diel))
    return kxy, kz


def stack(layers, k_cu=391.0, k_diel=(0.81, 0.29)):
    """Effective conductivity of a layer stack (section 1): in-plane = thickness-weighted mean (layers side by side,
    parallel), through-plane = total thickness / sum(t_i / k_i) (layers in series) - exact for flat layers with
    the heat flowing along / across them. layers: [{"kind": "copper" | "dielectric", "t_um", "coverage" %, ...}].
    Returns (k_inplane, k_through, thickness mm, [(t mm, k_xy, k_z) per layer])."""
    per = []
    for L in layers:
        t = float(L["t_um"]) * 1e-3
        kxy, kz = layer_k(L, k_cu, k_diel)
        per.append((t, kxy, kz))
    T = sum(p[0] for p in per)
    if T <= 0:
        raise ValueError("The board's layers add up to no thickness.")
    k_in = sum(t * kxy for t, kxy, _ in per) / T
    k_th = T / sum(t / kz for t, _, kz in per)
    return k_in, k_th, T, per


def via_fraction(n, drill_mm, plating_um, area_mm2):
    """Copper area share of a via array in a region of area_mm2: n plated barrels of outer diameter drill_mm and wall
    plating_um, each a copper annulus pi (r_o^2 - r_i^2) (section 2; the hole itself is left empty)."""
    ro = 0.5 * float(drill_mm)
    ri = max(ro - float(plating_um) * 1e-3, 0.0)
    return min(int(n) * math.pi * (ro * ro - ri * ri) / max(float(area_mm2), 1e-30), 1.0)


def via_kz(kz_board, k_cu, phi):
    """Through-plane conductivity of a board region with copper area share phi of vias (section 2): the barrels and
    the board side by side (parallel): k = phi k_cu + (1 - phi) k_board."""
    return float(phi) * float(k_cu) + (1.0 - float(phi)) * float(kz_board)


# ----------------------------------------------------------------------------- straight fin (section 3)
def fin(h, k, t_mm, w_mm, L_mm, tip="convective"):
    """Straight rectangular fin of thickness t, width w, length L (mm), base held at theta_b, convection h on its
    sides (perimeter P = 2 (w + t)) and, with tip="convective", on its tip (section 3). Returns m (1/m), tip ratio
    theta_L / theta_b, heat rate per kelvin of base excess q/theta_b (W/K), efficiency eta = q / (h A_fin theta_b),
    and tanh(mL)/mL."""
    t, w, L = t_mm * 1e-3, w_mm * 1e-3, L_mm * 1e-3
    P, A = 2.0 * (w + t), w * t
    m = math.sqrt(h * P / (k * A))
    M = math.sqrt(h * P * k * A)
    mL = m * L
    if tip == "adiabatic":
        ratio = 1.0 / math.cosh(mL)
        q = M * math.tanh(mL)
        Af = P * L
    else:
        s = h / (m * k)
        ratio = 1.0 / (math.cosh(mL) + s * math.sinh(mL))
        q = M * (math.sinh(mL) + s * math.cosh(mL)) / (math.cosh(mL) + s * math.sinh(mL))
        Af = P * L + A
    return {"m": m, "mL": mL, "tip_ratio": ratio, "q_per_K": q, "eta": q / (h * Af), "eta_tanh": math.tanh(mL) / mL,
            "Af_m2": Af}


# ----------------------------------------------------------------------------- spreading resistance (section 4)
def spreading_exact(a, b, c, d, t, k, h, xc=None, yc=None, terms=400):
    """Exact (Fourier series) temperature of a rectangular plate a x b x t (m), conductivity k, cooled by h (W/(m^2 K))
    on its bottom, adiabatic elsewhere, heated by a uniform flux on a c x d rectangle centred at (xc, yc) on its top
    (default: the plate's centre) - the flux-channel solution of Muzychka, Culham and Yovanovich (section 4),
    derived here for the general case: theta = sum_mn cos(a_m x) cos(b_n y) Z_mn(z), a_m = m pi / a, b_n = n pi / b.
    Returns per watt (K/W): R_mean (source-area mean rise over the sink), R_centre (rise at the source's centre),
    R_1D = t / (k a b) + 1 / (h a b) and R_s = R_mean - R_1D (the spreading resistance)."""
    xc = a / 2 if xc is None else xc
    yc = b / 2 if yc is None else yc
    m = np.arange(terms + 1)
    am, bn = m * math.pi / a, m * math.pi / b
    with np.errstate(divide="ignore", invalid="ignore"):
        Sm = np.where(m == 0, 1.0, 2.0 / (am * c) * np.cos(am * xc) * np.sin(am * c / 2))
        Sn = np.where(m == 0, 1.0, 2.0 / (bn * d) * np.cos(bn * yc) * np.sin(bn * d / 2))
    em = np.where(m == 0, 1.0, 2.0)
    A, B = np.meshgrid(am, bn, indexing="ij")
    g = np.sqrt(A * A + B * B)
    gs = np.where(g > 0, g, 1.0)
    bi = h / k
    # Z_mn(0) per unit q_mn: 1 / (k g) * (g cosh gt + bi sinh gt) / (g sinh gt + bi cosh gt), written with tanh
    th = np.tanh(np.minimum(gs * t, 350.0))
    z0 = (gs + bi * th) / (gs * th + bi) / (k * gs)
    z0[0, 0] = t / k + 1.0 / h
    # q_mn per watt: eps_m eps_n S_m S_n / (a b)
    qmn = np.outer(em * Sm, em * Sn) / (a * b)
    R_mean = float(np.sum(z0 * qmn * np.outer(Sm, Sn)))
    R_cen = float(np.sum(z0 * qmn * np.outer(np.cos(am * xc), np.cos(bn * yc))))
    R1 = t / (k * a * b) + 1.0 / (h * a * b)
    return {"R_mean": R_mean, "R_centre": R_cen, "R_1D": R1, "R_s": R_mean - R1}


def spreading_lee(a_src_m2, a_plate_m2, t, k, h):
    """Closed-form approximation of Song, Lee and Au (section 4b): circular equivalents of the source and the plate
    (radii from the areas), returns (R_s average, R_s max) in K/W. epsilon = a/b, tau = t/b, Bi = h b / k,
    delta = pi + 1 / (sqrt(pi) epsilon), phi = (Bi tanh(delta tau) + delta) / (Bi + delta tanh(delta tau)),
    psi_avg = (1 - epsilon)^1.5 phi / 2, psi_max = (1 - epsilon) phi / sqrt(pi), R = psi / (sqrt(pi) k a)
    (as quoted from Yovanovich's 1998 review; stated accuracy +-10 %)."""
    ra = math.sqrt(a_src_m2 / math.pi)
    rb = math.sqrt(a_plate_m2 / math.pi)
    eps, tau, Bi = ra / rb, t / rb, h * rb / k
    lam = math.pi + 1.0 / (math.sqrt(math.pi) * eps)
    th = math.tanh(lam * tau)
    Phi = (th + lam / Bi) / (1.0 + lam / Bi * th)
    psi_avg = (1.0 - eps) ** 1.5 * Phi / 2.0
    psi_max = (1.0 - eps) * Phi / math.sqrt(math.pi)
    R_avg = psi_avg / (math.sqrt(math.pi) * k * ra)
    R_max = psi_max / (math.sqrt(math.pi) * k * ra)
    return R_avg, R_max


# ----------------------------------------------------------------------------- convection (sections 6, 7) and radiation
def nu_vertical(Ra, Pr):
    """Vertical plate, Churchill and Chu, full range (section 6a)."""
    return (0.825 + 0.387 * Ra ** (1 / 6) / (1 + (0.492 / Pr) ** (9 / 16)) ** (8 / 27)) ** 2


def nu_up(Ra):
    """Upper surface of a hot horizontal plate (or lower of a cold one), L = A / P (section 6b)."""
    return 0.54 * Ra ** 0.25 if Ra <= 1e7 else 0.15 * Ra ** (1 / 3)


def nu_down(Ra):
    """Lower surface of a hot horizontal plate (or upper of a cold one), L = A / P (section 6b)."""
    return 0.27 * Ra ** 0.25


def h_natural(Ts_C, Ta_C, L_mm, facing):
    """Natural-convection film coefficient W/(m^2 K) of a plate at Ts in still air at Ta (degC). facing: "vertical"
    (L = the height), "up" / "down" (a horizontal face looking up / down; L = area / perimeter). Air properties at
    the film temperature, beta = 1 / T_film (ideal gas)."""
    dT = float(Ts_C) - float(Ta_C)
    if abs(dT) < 1e-9 or L_mm <= 0:
        return 0.0
    Tf = 0.5 * (Ts_C + Ta_C) + T0K
    p = air(Tf)
    L = L_mm * 1e-3
    Ra = G * (1.0 / Tf) * abs(dT) * L ** 3 / (p["nu"] * p["alpha"])
    if facing == "vertical":
        Nu = nu_vertical(Ra, p["Pr"])
    else:
        hot_up = (facing == "up") == (dT > 0)        # a hot face looking up (or a cold one looking down)
        Nu = nu_up(Ra) if hot_up else nu_down(Ra)
    return Nu * p["k"] / L


def h_forced(U, Ts_C, Ta_C, L_mm):
    """Forced convection, flat plate in parallel flow, average over the length L along the flow (section 7): laminar
    Nu = 0.664 Re^0.5 Pr^(1/3) up to Re 5e5, mixed (0.037 Re^0.8 - 871) Pr^(1/3) above. Film temperature."""
    if U <= 0 or L_mm <= 0:
        return 0.0
    Tf = 0.5 * (Ts_C + Ta_C) + T0K
    p = air(Tf)
    L = L_mm * 1e-3
    Re = U * L / p["nu"]
    Nu = 0.664 * Re ** 0.5 * p["Pr"] ** (1 / 3) if Re <= 5e5 else (0.037 * Re ** 0.8 - 871.0) * p["Pr"] ** (1 / 3)
    return Nu * p["k"] / L


def h_radiation(eps, Ts_C, Ta_C):
    """Radiation to surroundings at Ta written as a film coefficient: eps sigma (Ts^2 + Ta^2)(Ts + Ta) (K) - exact for
    a face at one temperature that sees only the surroundings."""
    a, b = Ts_C + T0K, Ta_C + T0K
    return float(eps) * SIGMA * (a * a + b * b) * (a + b)


# ----------------------------------------------------------------------------- two-resistor network (section 5)
def two_resistor_1d(P, Rjc, Rjb, R_top, R_bottom, Ta, Tb):
    """Junction temperature of the two-resistor model when the case sees Ta through R_top and the board's footprint
    sees Tb through R_bottom (all K/W) - the network solved exactly: returns (Tj, Tcase, Tboard, Q_top)."""
    # nodes j, c, b: Gjc (Tj - Tc) + Gjb (Tj - Tb_) = P; Gjc (Tj - Tc) = Gt (Tc - Ta); Gjb (Tj - Tb_) = Gb (Tb_ - Tb)
    Gjc, Gjb, Gt, Gb = 1 / Rjc, 1 / Rjb, 1 / R_top, 1 / R_bottom
    A = np.array([[Gjc + Gjb, -Gjc, -Gjb], [-Gjc, Gjc + Gt, 0.0], [-Gjb, 0.0, Gjb + Gb]])
    rhs = np.array([P, Gt * Ta, Gb * Tb])
    Tj, Tc, Tbo = np.linalg.solve(A, rhs)
    return float(Tj), float(Tc), float(Tbo), float(Gt * (Tc - Ta))
