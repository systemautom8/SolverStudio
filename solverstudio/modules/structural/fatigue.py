"""Stress-life (S-N) fatigue on top of a linear static solution (like SOLIDWORKS Simulation fatigue studies).

Loading
    constant amplitude: between the static load and R times it (R = -1 fully reversed, R = 0 zero-based), or
    variable amplitude: a load history = list of multipliers of the static load that repeats as one block. The
    history is rainflow-counted (ASTM E1049, the simplified method for repeating histories: the block is started
    at its largest absolute value so that every cycle closes) and the damage of the cycles is added with
    Miner's rule; the life is then the number of blocks.
Stress measure: von Mises of the static solution; the stress of a cycle is that value times the cycle's load
multipliers (linear), signed by the multiplier:
    sigma_a = sigma_vm * range / 2,   sigma_m = sigma_vm * mean
Mean-stress correction -> equivalent fully reversed amplitude sigma_ar (compressive mean ignored = conservative,
except Smith-Watson-Topper which is defined through the maximum stress):
    goodman    sigma_a / (1 - sigma_m / S_ut)
    gerber     sigma_a / (1 - (sigma_m / S_ut)^2)
    soderberg  sigma_a / (1 - sigma_m / S_y)
    swt        sqrt(sigma_max sigma_a), sigma_max = sigma_m + sigma_a (no damage when sigma_max <= 0)
    none       sigma_a
S-N curve (Basquin) through (N1, S1) and (N2, S2):  sigma_ar = A N^b ; below S2 the life is infinite when the
material has an endurance limit (steels, titanium) and the curve continues otherwise (aluminium, copper...).
With an endurance limit, cycles below it do no damage also inside a variable-amplitude block (original Miner
rule; it is not conservative when large cycles are mixed with many small ones - lower S2 or switch the limit
off to use the continued curve, "elementary Miner").
Default curve from the tensile strength: S1 = 0.9 S_ut at 1e3 cycles; S2 at 1e6 cycles = 0.5 S_ut
(steel/titanium, capped at 700 MPa) or 0.35 S_ut (other metals). Textbook estimates (e.g. Shigley); use
measured curves for design decisions.
"""
from __future__ import annotations

import numpy as np

INFINITE = 1e12
METHODS = {"goodman": "Goodman", "gerber": "Gerber", "soderberg": "Soderberg (uses the yield strength)",
           "swt": "Smith-Watson-Topper", "none": "None (amplitude only)"}


def default_curve(material: dict):
    sut = float(material.get("uts_mpa") or 0.0)
    if sut <= 0:
        raise ValueError("The material has no tensile strength - fatigue needs an S-N curve")
    cat = (material.get("category", "") + " " + material.get("name", "")).lower()
    endurance = any(k in cat for k in ("steel", "stainless", "iron", "titan"))
    s2 = min(0.5 * sut, 700.0) if endurance else 0.35 * sut
    return {"N1": 1e3, "S1": 0.9 * sut, "N2": 1e6, "S2": s2, "endurance": endurance, "Sut": sut,
            "Sy": float(material.get("yield_mpa") or 0.0)}


def study_curve(study):
    """The study's S-N curve: material default overridden by the user's points."""
    return dict(default_curve(study.material), **(study.sn_custom or {}))


def basquin(curve):
    b = np.log10(curve["S2"] / curve["S1"]) / np.log10(curve["N2"] / curve["N1"])
    A = curve["S1"] / curve["N1"] ** b
    return A, b


# ------------------------------------------------------------------ rainflow counting
def reversals(series):
    """Turning points of a series (first and last point kept, plateaus and intermediate points dropped)."""
    x = np.asarray(series, float).ravel()
    if len(x) == 0:
        return x
    x = x[np.r_[True, np.diff(x) != 0]]
    if len(x) < 3:
        return x
    d = np.diff(x)
    keep = np.r_[True, d[:-1] * d[1:] < 0, True]
    return x[keep]


def rainflow(series, repeating=False):
    """ASTM E1049-85 rainflow counting. Returns a list of (range, mean, count) with count 1.0 or 0.5.

    repeating=False: 5.4.4, the history is taken as it is; what is left on the stack counts as half cycles.
    repeating=True : 5.4.5 (simplified method for repeating histories): the block is rotated to start and end at
    its largest absolute value; every cycle closes (all counts 1.0).
    """
    x = np.asarray(series, float).ravel()
    if repeating and len(x) > 1:
        if x[0] == x[-1]:
            x = x[:-1]
        i = int(np.argmax(np.abs(x)))
        x = np.r_[x[i:], x[:i], x[i]]
    rev = reversals(x)
    stack, out = [], []
    for p in rev:
        stack.append(float(p))
        while len(stack) >= 3:
            X = abs(stack[-1] - stack[-2])
            Y = abs(stack[-2] - stack[-3])
            if X < Y:
                break
            if len(stack) == 3:
                if repeating:                      # starts at the extreme: Y can only equal X at the closing point
                    out.append((Y, 0.5 * (stack[0] + stack[1]), 1.0))
                    stack = [stack[-1]]
                else:
                    out.append((Y, 0.5 * (stack[0] + stack[1]), 0.5))
                    stack.pop(0)
            else:
                out.append((Y, 0.5 * (stack[-2] + stack[-3]), 1.0))
                last = stack.pop()
                stack.pop()
                stack.pop()
                stack.append(last)
    if not repeating:
        for a, b in zip(stack[:-1], stack[1:]):
            out.append((abs(b - a), 0.5 * (a + b), 0.5))
    return [c for c in out if c[0] > 0]


def merge_cycles(cycles, digits=9):
    """Add the counts of identical (range, mean) cycles."""
    acc = {}
    for rg, mn, n in cycles:
        k = (round(rg, digits), round(mn, digits))
        acc[k] = acc.get(k, 0.0) + n
    return [(k[0], k[1], n) for k, n in sorted(acc.items(), reverse=True)]


def block_cycles(R=-1.0, history=None):
    """Cycles of one block in multiples of the static load: (range, mean, count)."""
    if history is not None and len(history) > 0:
        cyc = merge_cycles(rainflow(history, repeating=True))
        if not cyc:
            raise ValueError("The load history has no cycle (it needs at least two different values).")
        return cyc
    return [(abs(1.0 - R), 0.5 * (1.0 + R), 1.0)]


def parse_history(text):
    """Load multipliers from text: numbers separated by spaces, commas, semicolons or new lines."""
    vals = []
    for tok in str(text).replace(",", " ").replace(";", " ").split():
        try:
            vals.append(float(tok))
        except ValueError:
            raise ValueError(f"'{tok}' in the load history is not a number.")
    return vals


# ------------------------------------------------------------------ damage
def equivalent_amplitude(sa, sm, curve, method="goodman"):
    """Equivalent fully reversed stress amplitude (MPa); inf = static failure by the mean stress."""
    sa = np.asarray(sa, float)
    sm = np.asarray(sm, float)
    sut = curve["Sut"]
    if method == "none":
        return sa.copy()
    if method == "swt":
        smax = sm + sa
        return np.sqrt(np.maximum(smax, 0.0) * sa)
    if method == "gerber":
        den = 1.0 - (sm / sut) ** 2
        lim = sut
    elif method == "soderberg":
        sy = float(curve.get("Sy") or 0.0)
        if sy <= 0:
            raise ValueError("Soderberg needs the yield strength of the material.")
        den = 1.0 - sm / sy
        lim = sy
    elif method == "goodman":
        den = 1.0 - sm / sut
        lim = sut
    else:
        raise ValueError(f"Unknown mean-stress correction '{method}'")
    sar = np.where(sm > 0, sa / np.maximum(den, 1e-12), sa)
    return np.where(sm >= lim, np.inf, sar)


def cycles_to_failure(sar, curve):
    A, b = basquin(curve)
    sar = np.asarray(sar, float)
    with np.errstate(divide="ignore", over="ignore", invalid="ignore"):
        N = np.where(sar > 0, (sar / A) ** (1.0 / b), INFINITE)
    if curve["endurance"]:
        N = np.where(sar <= curve["S2"], INFINITE, N)
    return np.minimum(N, INFINITE)


def block_damage(sigma, cycles, curve, method="goodman"):
    """Miner damage of one block for the static von Mises stress sigma (array, MPa).
    Returns (damage per block, largest equivalent amplitude of the block)."""
    s = np.abs(np.asarray(sigma, float))
    D = np.zeros_like(s)
    sar_max = np.zeros_like(s)
    for rg, mn, n in cycles:
        sar = equivalent_amplitude(s * rg / 2.0, s * mn, curve, method)
        N = cycles_to_failure(sar, curve)
        D += np.where(N >= INFINITE, 0.0, n / np.maximum(N, 1e-300))
        sar_max = np.maximum(sar_max, sar)
    return D, sar_max


def evaluate(sigma, curve, R=-1.0, history=None, method="goodman"):
    """(life, sar): life in cycles (constant amplitude) or blocks (history), capped at INFINITE."""
    D, sar = block_damage(sigma, block_cycles(R, history), curve, method)
    with np.errstate(divide="ignore"):
        N = np.where(D > 0, 1.0 / D, INFINITE)
    return np.minimum(N, INFINITE), sar


def critical_stress(curve, design, R=-1.0, history=None, method="goodman"):
    """Static von Mises stress at which the life equals `design` cycles / blocks. The damage depends on the stress
    only through the scaled cycles, so one scalar bisection serves every node (factor of safety = s* / sigma)."""
    cyc = block_cycles(R, history)

    def fails(s):
        D, _ = block_damage(np.array([s]), cyc, curve, method)
        return D[0] * design >= 1.0

    lo, hi = 1e-6, 10.0 * max(curve["Sut"], curve["S1"])
    if not fails(hi):
        return np.inf
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if fails(mid):
            hi = mid
        else:
            lo = mid
        if hi / lo < 1 + 1e-12:
            break
    return hi


def study_life(sigma, study):
    """Life (cycles or blocks) and equivalent amplitude for a study's settings."""
    return evaluate(sigma, study_curve(study), study.load_ratio, getattr(study, "fat_history", None) or None,
                    getattr(study, "fat_method", "goodman"))


def study_safety(sigma, study):
    """Load factor of safety for the study's design life (cycles or blocks)."""
    s_star = critical_stress(study_curve(study), study.cycles, study.load_ratio,
                             getattr(study, "fat_history", None) or None, getattr(study, "fat_method", "goodman"))
    with np.errstate(divide="ignore"):
        return np.where(np.abs(sigma) > 0, s_star / np.abs(np.asarray(sigma, float)), np.inf)


def life_unit(study):
    return "blocks" if getattr(study, "fat_history", None) else "cycles"


# ------------------------------------------------------------------ kept for older callers
def life(sigma_max, R, curve, method="goodman"):
    """Cycles to failure (array) for peak von Mises sigma_max (MPa), constant amplitude."""
    return evaluate(sigma_max, curve, R, None, method)


def safety_factor(sigma_max, R, curve, design_cycles, method="goodman"):
    """Load factor that brings the life down to design_cycles (amplitude and mean both scale with the load)."""
    s_star = critical_stress(curve, design_cycles, R, None, method)
    with np.errstate(divide="ignore"):
        return np.where(np.abs(sigma_max) > 0, s_star / np.abs(np.asarray(sigma_max, float)), np.inf)
