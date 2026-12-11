"""Harmonic (frequency response) and random vibration: the problem definition shared by the solver adapters, and the
post-processing that is the same for every solver.

Physics (docs/research_closeout_structural.md, sections quoted):
  * steady state under loads F sin(Omega t) - the External Loads are the amplitudes ("F = F0 sin(wt)", NAFEMS 5H, 1.1);
  * modal superposition over the lowest modes with the same viscous damping ratio zeta in every mode ("a damping ratio
    of 0.02 is applied in all 16 modes", Altair on 5H, 1.1):
        u(Omega) = sum_i phi_i (phi_i^T F) / (w_i^2 - Omega^2 + 2 i zeta w_i Omega),   phi_i^T M phi_i = 1;
    each term is the damped SDOF result of 1.4 (MIT 2.003J L21: X = (F0/k) / sqrt[(1 - w^2/wn^2)^2 + (2 zeta w/wn)^2],
    tan(phi) = 2 zeta (w/wn) / (1 - w^2/wn^2)) with the generalised mass 1 and the generalised force phi_i^T F (1.5,
    eq. 23-12 with "2 zeta_r w_r xi_r'" added); time dependence e^{i Omega t}, so the response lags the load (phase
    -90 degrees at resonance, Ansys VM86 "angle, deg | -90.0").
  * random vibration: the loads are multiplied by a stationary random factor with the one-sided PSD S(f) in 1/Hz, fully
    correlated (NAFEMS 5R, 2.1: "Uniform force of 1.E6 N/m applied to all elements with unit white noise power spectral
    density ... using the fully correlated type of random loading"), so the response PSD at the probe is |H(f)|^2 S(f)
    ("the response PSD at frequency f is |H(f)|^2 x 1 /Hz, where H(f) is the 5H response to the 1 MN/m amplitude") and
    the RMS (1 sigma) is sqrt(int S_u df) over the PSD's band.

Every solver computes its own modes, generalised forces and modal sum with its own code - scikit-fem
(run_skfem.harmonic_response), FEniCSx (fenicsx_wsl.harmonic) and CalculiX (*FREQUENCY, STORAGE=YES then *STEADY STATE
DYNAMICS with *MODAL DAMPING, run_calculix.harmonic_run). What is shared is the input (sweep, mode count rule, PSD table)
and the output definitions below (amplitude of a 3-D complex displacement, worst phase, stress recovery at the peak).
"""
from __future__ import annotations

import numpy as np

# Number of modes when the study says "automatic" (harm_modes = 0): every mode up to CUTOFF x the highest frequency of
# interest (the sweep end, or the end of the PSD band when it is higher), at least MODES_MIN, at most MODES_MAX. Modes
# above 1.5 x the highest forcing frequency respond almost statically (amplification 1 / (1 - r^2) < 1.8 at r = 1/1.5).
CUTOFF = 1.5
MODES_MIN, MODES_MAX = 6, 60
MODES_LIMIT = 200                       # most modes a user may ask for
RESULT_KEYS = ("h_f", "h_u", "h_peak", "h_field", "h_probe", "h_nat", "psd_f", "psd_u", "psd_rms", "psd_peak")

# Sweep points added around every natural frequency f_i inside the sweep: f_i (1 + zeta t), t in half-bandwidths (the
# half-power half-width is zeta f_i): the resonance peak is drawn smoothly and never missed between two user points
# (research 1.1, test note: "at 2 % damping the half-power bandwidth is only 2 zeta f = 1.7 Hz").
PEAK_T = (-6.0, -3.0, -2.0, -1.0, -0.5, -0.25, 0.25, 0.5, 1.0, 2.0, 3.0, 6.0)


def loads_ok(study):
    """The loads a harmonic study takes: forces and pressures (amplitudes)."""
    return [l for l in study.loads if l.kind in ("force", "pressure")]


def psd_table(study):
    """(n, 2) array of the PSD table [f Hz, S 1/Hz], or None when the random analysis is off."""
    t = getattr(study, "harm_psd", None) or []
    if not len(t):
        return None
    a = np.asarray(t, float).reshape(-1, 2)
    return a


def psd_band(study):
    """(f_low, f_high) of the PSD table, or None."""
    t = psd_table(study)
    return None if t is None else (float(t[0, 0]), float(t[-1, 0]))


def psd_value(table, f):
    """S(f) from the table: straight lines on log-log axes between the points (the usual way random-vibration spectra
    are written: dB/octave slopes), linear where a point has f = 0 or S = 0; 0 outside the band."""
    t = np.asarray(table, float)
    f = np.atleast_1d(np.asarray(f, float))
    out = np.zeros_like(f)
    for (f0, s0), (f1, s1) in zip(t[:-1], t[1:]):
        sel = (f >= f0) & (f <= f1)
        if not sel.any() or f1 <= f0:
            continue
        x = f[sel]
        if f0 > 0 and s0 > 0 and s1 > 0:
            out[sel] = s0 * np.exp(np.log(s1 / s0) * np.log(x / f0) / np.log(f1 / f0))
        else:
            out[sel] = s0 + (s1 - s0) * (x - f0) / (f1 - f0)
    return out


def top_frequency(study):
    """Highest frequency at which a response is computed: the sweep end or the end of the PSD band."""
    b = psd_band(study)
    return max(float(study.f_end), b[1] if b else 0.0)


def mode_rule(study):
    """(fixed count or 0, cutoff Hz, minimum, maximum) - the rule each solver applies to its own natural frequencies."""
    n = int(getattr(study, "harm_modes", 0) or 0)
    return (min(n, MODES_LIMIT), CUTOFF * top_frequency(study), MODES_MIN, MODES_MAX)


def modes_to_use(freqs, study):
    """How many of a solver's lowest modes (ascending natural frequencies `freqs`, Hz) the sum takes, and whether more
    modes must be computed first (automatic rule and every computed mode below the cut-off)."""
    fixed, cut, lo, hi = mode_rule(study)
    f = np.sort(np.asarray(freqs, float))
    if fixed:
        return min(fixed, len(f)), len(f) < fixed
    n = int(np.sum(f <= cut))
    more = n == len(f) and len(f) < hi
    return int(min(max(n, lo), hi, len(f))), more


def sweep(study):
    """The user's sweep points (Hz)."""
    n = max(int(study.n_freq), 2)
    return np.linspace(float(study.f_start), float(study.f_end), n)


def grid(study, nat):
    """Sweep points: the user's points, every natural frequency inside the sweep and points around each (PEAK_T)."""
    f0, f1 = float(study.f_start), float(study.f_end)
    z = float(study.harm_zeta)
    pts = [sweep(study)]
    for fi in np.asarray(nat, float):
        if f0 <= fi <= f1:
            pts.append([fi])
            pts.append(fi * (1.0 + z * np.asarray(PEAK_T)))
    g = np.unique(np.concatenate(pts))
    return g[(g >= f0) & (g <= f1)]


def amplitude(U):
    """Largest |u(t)| over a cycle of u(t) = Re(U e^{i w t}) for complex displacement vectors U (..., 3): the half
    major axis of the ellipse the point traces (= |U_y| when only one component moves)."""
    U = np.asarray(U)
    a = np.sum(U.real ** 2, axis=-1)
    b = np.sum(U.imag ** 2, axis=-1)
    c = np.sum(U.real * U.imag, axis=-1)
    return np.sqrt(np.maximum(0.5 * (a + b) + np.sqrt(0.25 * (a - b) ** 2 + c * c), 0.0))


def worst_phase(Up):
    """Phase theta (rad) at which the real displacement Re(Up e^{i theta}) of the probe is largest:
    |Re(U e^{i t})|^2 = (a + b) / 2 + (a - b) / 2 cos 2t - c sin 2t  ->  2 theta = atan2(-2c, a - b)."""
    Up = np.asarray(Up).reshape(3)
    a, b, c = float(np.sum(Up.real ** 2)), float(np.sum(Up.imag ** 2)), float(np.sum(Up.real * Up.imag))
    return 0.5 * float(np.arctan2(-2.0 * c, a - b))


def real_field(U, theta):
    """Re(U e^{i theta}) - the displacement at that instant of the cycle."""
    U = np.asarray(U)
    return U.real * np.cos(theta) - U.imag * np.sin(theta)


def peak_refine(H, g, amp):
    """Refine the largest amplitude of the sampled curve: a bounded search between the neighbours of the largest
    sample, on the solver's own transfer function H(f) -> (n, 3) complex. Returns (f_peak, amplitude)."""
    from scipy.optimize import minimize_scalar
    k = int(np.argmax(amp))
    lo, hi = g[max(k - 1, 0)], g[min(k + 1, len(g) - 1)]
    if hi <= lo:
        return float(g[k]), float(amp[k])
    r = minimize_scalar(lambda f: -float(amplitude(H(np.array([f])))[0]), bounds=(lo, hi), method="bounded",
                        options={"xatol": 1e-10 * max(abs(hi), 1.0)})
    fa, aa = float(r.x), float(-r.fun)
    return (fa, aa) if aa >= amp[k] else (float(g[k]), float(amp[k]))


def psd_grid(study, nat):
    """Integration points over the PSD band: 4001 even points, a geometric series, the table's points, and 301 points
    around every natural frequency f_i in the band at f_i (1 + zeta tan(theta)), theta evenly spaced - a resonance of
    half-width zeta f_i is a flat function of theta, so the trapezoidal rule is exact for it (to within the tails)."""
    t = psd_table(study)
    fa, fb = float(t[0, 0]), float(t[-1, 0])
    z = float(study.harm_zeta)
    pts = [np.linspace(fa, fb, 4001), t[:, 0]]
    if fb > 0:
        pts.append(np.geomspace(max(fa, 1e-4 * fb), fb, 2001))
    th = np.linspace(-1.53, 1.53, 301)
    for fi in np.asarray(nat, float):
        if fa - 30 * z * fi <= fi <= fb + 30 * z * fi:
            pts.append(fi * (1.0 + z * np.tan(th)))
    g = np.unique(np.concatenate(pts))
    return g[(g >= fa) & (g <= fb)]


def random_response(study, H, nat):
    """Response PSD of the probe (sum over x, y, z of |H|^2 S, mm^2/Hz), its RMS (mm) and peak, from a solver's own
    transfer function H(f) -> (n, 3) complex (mm per unit load factor)."""
    t = psd_table(study)
    g = psd_grid(study, nat)
    S = psd_value(t, g)
    su = np.sum(np.abs(H(g)) ** 2, axis=1) * S
    rms = float(np.sqrt(max(np.trapezoid(su, g), 0.0)))
    k = int(np.argmax(su))
    return dict(psd_f=g, psd_u=su, psd_rms=np.array([rms]), psd_peak=np.array([g[k], su[k]]))


def finish(study, mesh, r):
    """Post-processing after a solver ran (the same for every solver): the real displacement at the worst phase of the
    peak, Re(U e^{i theta}) with theta the phase that maximises the probe's displacement, becomes r.disp, and its
    von Mises stress (the usual nodal recovery, structural/stress.py) r.vm."""
    from .stress import study_stress
    h = r.harm or {}
    U = np.asarray(h.get("h_field"))
    p = int(np.ravel(h.get("h_probe"))[0])
    th = worst_phase(U[p])
    h["phase"] = th
    r.disp = real_field(U, th)
    r.vm, _ = study_stress(study, mesh, r.disp)
    return r


def issues(study):
    """What is wrong with the harmonic set-up (empty = ready)."""
    out = []
    if not (study.f_end > study.f_start >= 0):
        out.append("Harmonic: the sweep must start at 0 Hz or above and end above its start.")
    if not 2 <= int(study.n_freq) <= 5000:
        out.append("Harmonic: use 2 to 5000 sweep points.")
    if not 0 < float(study.harm_zeta) < 1:
        out.append("Harmonic: the damping ratio must be above 0 (the response at a natural frequency is infinite "
                   "without damping) and below 100 %.")
    if not 0 <= int(study.harm_modes) <= MODES_LIMIT:
        out.append(f"Harmonic: the number of modes must be 0 (automatic) to {MODES_LIMIT}.")
    if not loads_ok(study):
        out.append("Harmonic: add a force or pressure load - its value is the amplitude of the vibrating load.")
    if any(l.kind not in ("force", "pressure") for l in study.loads):
        out.append("Harmonic: only force and pressure loads vibrate (remove gravity and other loads).")
    t = psd_table(study)
    if t is not None:
        if len(t) < 2 or np.any(np.diff(t[:, 0]) <= 0) or t[0, 0] < 0 or np.any(t[:, 1] < 0) or not np.any(t[:, 1] > 0):
            out.append("Random vibration: give at least two PSD points with rising frequencies (0 Hz or above) and "
                       "values of 0 or more (not all 0).")
    return out
