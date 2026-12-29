"""Stress-life (S-N) fatigue on top of a linear static solution (like SOLIDWORKS Simulation fatigue studies).

Loading
    constant amplitude: between the static load and R times it (R = -1 fully reversed, R = 0 zero-based), or
    variable amplitude: a load history = list of multipliers of the static load that repeats as one block. The
    history is rainflow-counted (ASTM E1049, the simplified method for repeating histories: the block is started
    at its largest absolute value so that every cycle closes) and the damage of the cycles is added; the life is then
    the number of blocks. All loads of the study rise and fall together.
Stress measure: von Mises of the static solution (grey cast iron, which breaks by tension: the larger of it and the
largest principal stress); the stress of a cycle is that value times the cycle's load multipliers (linear):
    sigma_a = sigma * range / 2,   sigma_m = sigma * mean
Von Mises has no sign: a spot that the applied load squeezes is pulled when the load turns round. The whole block is
therefore worked out twice, once as tension and once as compression, and the shorter life counts. With one load pattern
every plane through a point keeps its sign, so for a bar one of the two is the truth, and no plane can do worse than
both. (Until 2026-12-25 the applied load always counted as tension: a steel bar at 110 MPa with R = -3 was given an
unlimited life instead of 242,000 cycles, at 130 MPa 630,000 instead of 18,000.)
Mean-stress correction -> equivalent fully reversed amplitude sigma_ar (compressive mean ignored = conservative,
except Smith-Watson-Topper which is defined through the maximum stress):
    goodman    sigma_a / (1 - sigma_m / S_ut)
    gerber     sigma_a / (1 - (sigma_m / S_ut)^2)
    soderberg  sigma_a / (1 - sigma_m / S_y)
    swt        sqrt(sigma_max sigma_a), sigma_max = sigma_m + sigma_a (no damage when sigma_max <= 0)
    none       sigma_a
    (A. Ince, G. Glinka, Fatigue Fract. Engng. Mater. Struct. 34 (2011), 854 - 867, eqs. 2, 1, 3 and 6)
S-N curve (Basquin) through (N1, S1) and (N2, S2):  sigma_ar = A N^b. It goes on falling below S2, unless the user's
own points come with an endurance limit there: then a load that never passes it does no damage. In a load history whose
larger cycles do pass it the smaller ones count too, because the large ones open the way for them (SMALL below: on the
same line, the safe choice and the default; on Haibach's flatter line; or not at all, the original Miner rule). Until
2026-12-25 they never counted.
Miner's sum: a load history is taken to fail when the damage adds up to the study's fat_dsum. Its default is 0.3, not 1:
"components tend to fail at a mean value damage sum equal 0,3 for steel and 0,5 for aluminium" (H. Zenner, S. Poetting,
A Method for Variable Amplitude Lifetime Calculation in the High Cycle Regime, ICF10, 2001,
gruppofrattura.it/ocs/index.php/ICF/ICF10/paper/download/4404/6413). Constant amplitude always uses 1.
Without points of the user's own the curve is estimated from the tensile strength, for metals only: ESTIMATES below.
"""
from __future__ import annotations

import re

import numpy as np

INFINITE = 1e12
METHODS = {"goodman": "Goodman (safe side)", "gerber": "Gerber (can promise too much)",
           "soderberg": "Soderberg (safest, uses the yield strength)", "swt": "Smith-Watson-Topper (average)",
           "none": "None (steady part left out)"}
# What the methods are worth, measured on smooth sheets of 24S-T3, 75S-T6 and SAE 4130 under a steady pull (NACA TN
# 2324, 1951; tests/bench_fatigue_ref.py M1): the middle of measured / computed life is 5.0 for Goodman and 20 for
# Soderberg, but 0.59 for Gerber (0.35 and 0.48 for the two aluminium alloys), 1.26 for Smith-Watson-Topper (0.89 and
# 0.92) and 0.12 for None. Until 2026-12-25 the window offered all five without a word.
METHOD_NOTES = {
    "gerber": "Gerber's line can promise too much: of 168 metal sheets tested under a steady pull one in three broke "
              "before a third of the life it gives. Goodman stayed on the safe side.",
    "swt": "Smith-Watson-Topper follows the average: under a steady pull about half of the aluminium sheets tested "
           "broke before the life it gives. Goodman stayed on the safe side.",
    "none": "The steady part of the load is left out, but a steady pull shortens the life: half of 157 metal sheets "
            "tested lasted an eighth of the life given here, or less. Choose Goodman (Fatigue)."}
SMALL = {"elementary": "Count them on the same line (safe)", "haibach": "Count them on a flatter line (Haibach)",
         "original": "Do not count them (can be far too long)"}
DAMAGE_SUM = 0.3
# Solvers within 2 % on the stress can still be far apart on the life (a flat S-N line, an endurance limit between
# them): their lives count as agreeing within this factor. It is the 2 % on a line of slope 20, and less than what two
# test bars of one heat differ at the same load: 60 % of 465 such pairs differ by more (tests/data/fatigue_lives.json).
LIFE_FACTOR = 1.5

# The estimate from the tensile strength S_ut: a straight line (log-log) through f1 x S_ut at 1,000 cycles and f2 x S_ut
# (at most `cap` MPa) at 1 million, which goes on falling: an estimate never promises an unlimited life. Chosen on 702
# measured lives of smooth bars and sheets at R = -1 so that nearly all of them lasted longer, then tried on 399 lives
# of other alloys and heats that had been held back: 99 % lasted longer, the worst was 2.8 times shorter
# (tests/bench_fatigue_ref.py E1 - E3; SAE FD&E / University of Waterloo data base and NACA TN 3866,
# tests/data/fatigue_lives.json). Only the cap of the steels came after that look; it can only shorten a life.
# The textbook line used until 2026-12-25 (0.9 and 0.5 x S_ut, unlimited below it; 0.35 x S_ut for other metals) belongs
# to polished bars in bending: 9 of 10 measured steel lives were shorter than it, half of them by more than 10 times.
# And it was given to any material, plastics and ceramics too.
# No estimate: magnesium (one held-back life of 16 was shorter, over the 5 % limit set for a family), malleable iron,
# zinc and all other metals without measured lives here.
# Cap of steels: Norton's 700 MPa for the endurance limit times his 0.70 for axial load (C. Furlong, WPI ME-3320,
# lecture 14, users.wpi.edu/~cfurlong/me3320/lect14/Lect14.pdf). Cast steel: f2 of steel times 0.34 / 0.45 (FKM
# guideline 2012, as listed in pyLife, Robert Bosch GmbH, strength/fkm_linear/constants.py); below all five cast steels
# of R. I. Stephens, SFSA Research Report 94A, 1982, pp. 7 and 20 (E4).
ESTIMATES = {                   # family: (plain name, f1, f2, cap in MPa)
    "steel": ("steel", 0.60, 0.30, 490.0),
    "stainless": ("stainless steel", 0.55, 0.30, 490.0),
    "cast_steel": ("cast steel", 0.55, 0.22, 490.0),
    "ductile_iron": ("ductile (nodular) cast iron", 0.60, 0.30, None),
    "grey_iron": ("grey cast iron", 0.50, 0.28, None),
    "aluminium": ("aluminium alloy", 0.55, 0.28, 120.0),
    "copper": ("copper alloy", 0.60, 0.30, None),
    "nickel": ("nickel alloy", 0.55, 0.30, None),
    "titanium": ("titanium alloy", 0.60, 0.30, None)}
# Steels: the surface of the real part lowers the strength at 1 million cycles by a S_ut^b (not above 1), nothing at
# 1,000 (K. Gopinath, M. M. Mayuram, Machine Design II, IIT Madras / NPTEL, module 1 lecture 4, table on p. 4,
# archive.nptel.ac.in/content/storage2/courses/112106137/pdf/1_4.pdf; where it applies: the WPI lecture above).
SURFACES = {"polished": ("Polished like a test bar", 1.0, 0.0), "ground": ("Ground", 1.58, -0.085),
            "machined": ("Machined or cold rolled", 4.51, -0.265), "rolled": ("Hot rolled", 57.7, -0.718),
            "forged": ("As forged", 272.0, -0.995)}
STEELS = ("steel", "stainless", "cast_steel")
BRITTLE = ("grey_iron",)

_NOT_METAL = re.compile(r"\b(alumina|al2o3|zirconia|zro2|si3n4|sic|ceramic\w*|glass|porcelain|graphite|carbide|"
                        r"nitride|oxide|plastic\w*|polymer\w*|resin|rubber|elastomer\w*|silicone\w*|wood\w*|"
                        r"fib(er|re)\w*|composite\w*|concrete|foam)\b|^silicon\b(?!.*(steel|bronze|brass))")
_NOT_METAL_FOLDER = re.compile(r"plastic|polymer|ceramic|glass|rubber|non-metal|silicon|wood|composite|fib(er|re)")
_DUCTILE = r"\b(ductile|nodular|spheroidal)\b"
_IRON = (("grey_iron", r"\bgr[ae]y\b.*\biron\b|\biron\b.*\bgr[ae]y\b|\ben-gjl\b"),
         ("ductile_iron", _DUCTILE + r".*\biron\b|\biron\b.*" + _DUCTILE + r"|\ben-gjs\b"),
         ("malleable_iron", r"\bmalleable\b|\ben-gjm[bw]\b"))


def is_metal(material):
    """False when the material's name or folder says that it is no metal (plastic, ceramic, glass, wood, ...)."""
    n, c = (str((material or {}).get(k) or "").lower() for k in ("name", "category"))
    return not (_NOT_METAL.search(n) or _NOT_METAL_FOLDER.search(c))


def family(material):
    """The metal family (a key of ESTIMATES) read from the material's name and library folder; None: not a metal,
    or a metal without an estimate (zinc, beryllium, precious metals, ...), or not to be told from the name."""
    n, c = (str((material or {}).get(k) or "").lower() for k in ("name", "category"))
    if not is_metal(material):
        return None
    for key, pat in _IRON:
        if re.search(pat, n):
            return key
    if ("beryllium" in n and "copper" not in n) or ("superalloy" in n and not re.search("nickel|inconel", n)):
        return None
    if re.search(r"\bcast\b.*\bsteel\b|\bsteel\b.*\bcast(ing)?\b", n) or (re.search(r"\(g\d{3}\)", n) and "iron" in c):
        return "cast_steel"
    if re.search(r"stainless|\baisi (type )?[234]\d\d[a-z]*\b", n) or "stainless" in c:
        return "stainless"
    for key, pat in (("copper", r"copper|brass|bronze|nickel silver"),
                     ("nickel", r"\b(inconel|monel|duranickel|hastelloy|nimonic|incoloy|nickel)\b"),
                     ("titanium", r"\btitanium\b|\bti-?\d"), ("magnesium", r"\bmagnesium\b"),
                     ("steel", r"\bsteel\b|\barmco iron\b|\b(aisi|sae) \d{4}"), ("aluminium", r"\balumini?um\b")):
        if re.search(pat, n):
            return key
    for key, word in (("steel", "steel"), ("aluminium", "alumin"), ("copper", "copper"), ("titanium", "titan")):
        if word in c:
            return key
    return None


def surface_factor(surface, sut):
    _name, a, b = SURFACES[surface]
    return min(1.0, a * sut ** b)


def default_curve(material: dict, surface="machined", fam=None):
    """The S-N curve estimated from the tensile strength (ESTIMATES). fam: the metal family when the name does not
    tell it."""
    sut = float(material.get("uts_mpa") or 0.0)
    name = material.get("name") or "this material"
    fam = fam or family(material)
    if not is_metal(material):
        raise ValueError(f"{name} is not a metal: its fatigue life cannot be estimated from the tensile strength. "
                         "Enter measured S-N points for it (Fatigue > S-N line).")
    if fam not in ESTIMATES:
        raise ValueError(f"There is no S-N estimate for {name}: choose its kind of metal or enter measured S-N "
                         "points (Fatigue > S-N line).")
    if sut <= 0:
        raise ValueError(f"{name} has no tensile strength, which the estimated S-N line needs. Add it to the "
                         "material, or enter measured S-N points (Fatigue > S-N line).")
    _name, f1, f2, cap = ESTIMATES[fam]
    s2 = min(f2 * sut, cap or np.inf) * (surface_factor(surface, sut) if fam in STEELS else 1.0)
    return {"N1": 1e3, "S1": f1 * sut, "N2": 1e6, "S2": s2, "endurance": False, "Sut": sut,
            "Sy": float(material.get("yield_mpa") or 0.0)}


def _chosen(study):
    return getattr(study, "sn_custom", None) or {}


def own_points(study):
    """The user's own S-N points {"N1", "S1", "N2", "S2", "endurance", "material", "uts"}; None: an estimate is used."""
    c = _chosen(study)
    return c if "S1" in c or "S2" in c else None


def _family(study):
    """The metal family of a study's estimate: the one the user chose for a name that does not tell it, or family()."""
    return _chosen(study).get("family") or family(study.material)


def study_curve(study):
    """The study's S-N curve: the user's own points, or the estimate for its material."""
    c, m = own_points(study), study.material or {}
    if c is None:
        cur = default_curve(m, getattr(study, "fat_surface", "machined"), _chosen(study).get("family"))
    else:
        cur = {"N1": float(c.get("N1", 1e3)), "S1": float(c.get("S1", 0.0)), "N2": float(c.get("N2", 1e6)),
               "S2": float(c.get("S2", 0.0)), "endurance": bool(c.get("endurance")),
               "Sut": float(m.get("uts_mpa") or 0.0), "Sy": float(m.get("yield_mpa") or 0.0)}
        if not (0 < cur["S2"] < cur["S1"] and 1 <= cur["N1"] < cur["N2"]):
            raise ValueError("S-N points: point 1 must have fewer cycles and a higher stress than point 2, both "
                             "above zero (Fatigue > S-N line).")
    cur["small"] = getattr(study, "fat_small", "elementary")
    return cur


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


def _numbers(line, comma):
    """The numbers of one line. comma: what a comma between two digits is: a separator (" ") or a decimal point
    (".")."""
    line = re.sub(r"(?<=\d),(?=\d)", comma, line)
    out = []
    for tok in re.split(r"[\s,;]+", line.strip(" \t,;")):
        try:
            v = float(tok)
        except ValueError:
            raise ValueError(f"'{tok}' in the load history is not a number.") from None
        if not np.isfinite(v):
            raise ValueError(f"'{tok}' in the load history is not a number.")
        out.append(v)
    return out


def read_history(text):
    """(load multipliers, note) of a typed load history or a text / CSV file. Numbers are separated by spaces,
    commas, semicolons or new lines. Heading lines are left out, and so is the first of two columns when it only
    rises (the time): until 2026-12-25 the times were read as loads. A decimal comma is read as one where
    semicolons or tabs separate the numbers; where 0,8 could be 0.8 or 0 and 8 the text is refused (it was read as
    0 and 8)."""
    lines = [ln.strip() for ln in str(text).splitlines()]
    lines = [ln for ln in lines if ln.strip(" \t,;") and not re.match(r"[#%!]|//", ln)]
    note, head = [], 0
    while head < len(lines) - 1 and not re.match(r"[-+.]?\d|[-+]\.\d", lines[head].strip("\"' ")):
        head += 1
    if head:
        note.append(f"{head} heading line{'s' if head > 1 else ''} left out")
        lines = lines[head:]
    body = "\n".join(lines)
    comma = " "
    if re.search(r"\d,\d", body) and "." not in body and not re.search(r"\d,[-+]", body):
        if re.search(r"[;\t]", body):
            comma = "."
        else:
            odd = next((t for t in body.split() if re.fullmatch(r"[-+]?\d+,\d+,?", t)), None)
            if odd:
                odd = odd.strip(",")
                raise ValueError(f"'{odd}' can mean {odd.replace(',', '.')} or {odd.replace(',', ' and ')}. Write "
                                 "decimals with a point and put a space or a new line between the values.")
    rows = [_numbers(ln, comma) for ln in lines]
    wide = {len(r) for r in rows}
    rising = len(rows) > 1 and all(b[0] > a[0] for a, b in zip(rows, rows[1:]))
    if len(wide) == 1 and max(wide) > 1 and (head or len(rows) > 2 and rising):          # a table, not a list
        if max(wide) > 2 or not rising:
            raise ValueError(f"The load history has {max(wide)} columns. Keep the load column only, or time and load.")
        note.append("the first column only rises: taken as time and left out")
        rows = [r[1:] for r in rows]
    return [v for r in rows for v in r], "; ".join(note)


def parse_history(text):
    """The load multipliers alone (read_history)."""
    return read_history(text)[0]


# ------------------------------------------------------------------ damage
def _torn(sar, sm, curve):
    """A steady pull at the tensile strength breaks the part at once, whatever the method makes of it: Smith-Watson-Topper
    and "none" do not know the strength. (Until 2026-12-28 they gave a safety factor of 1.59 and 3.17 where 1.52 is the
    end.) Without a tensile strength in the material nothing can be said."""
    sut = float(curve.get("Sut") or 0.0)
    return np.where(sm >= sut, np.inf, sar) if sut > 0 else sar


def equivalent_amplitude(sa, sm, curve, method="goodman"):
    """Equivalent fully reversed stress amplitude (MPa); inf = static failure by the mean stress."""
    sa = np.asarray(sa, float)
    sm = np.asarray(sm, float)
    if method == "swt":
        smax = sm + sa
        return _torn(np.sqrt(np.maximum(smax, 0.0) * sa), sm, curve)
    if method not in METHODS:
        raise ValueError(f"Unknown mean-stress correction '{method}'")
    if method == "none" or not np.any(sm > 0):              # (no tensile mean: no strength needed)
        return _torn(sa.copy(), sm, curve)
    lim = float(curve.get("Sy" if method == "soderberg" else "Sut") or 0.0)
    if lim <= 0:
        raise ValueError(f"{METHODS[method].split(' (')[0]} needs the "
                         f"{'yield' if method == 'soderberg' else 'tensile'} strength of the material.")
    den = 1.0 - ((sm / lim) ** 2 if method == "gerber" else sm / lim)
    sar = np.where(sm > 0, sa / np.maximum(den, 1e-12), sa)
    return np.where(sm >= lim, np.inf, sar)


def _rate(sar, curve, small="original"):
    """Damage of one cycle of amplitude sar, 1 / N on the S-N line. Under an endurance limit: none ("original", and
    constant amplitude), on the same line ("elementary"), or on the flatter line of slope 2 k - 1 ("haibach"), where
    k = -1 / b is the slope above it."""
    A, b = basquin(curve)
    k = -1.0 / b
    sar = np.asarray(sar, float)
    with np.errstate(over="ignore"):
        d = (sar / A) ** k
        if curve["endurance"] and small != "elementary":
            low = 0.0
            if small == "haibach":
                low = (np.minimum(sar, curve["S2"]) / curve["S2"]) ** (2.0 * k - 1.0) / curve["N2"]
            d = np.where(sar <= curve["S2"], low, d)
    return d


def cycles_to_failure(sar, curve):
    with np.errstate(divide="ignore"):
        return np.minimum(1.0 / _rate(sar, curve), INFINITE)


def _block(s, cyc, curve, method):
    """block_damage for a vector of stresses s >= 0 and the cycles as arrays (ranges, means, counts)."""
    rg, mn, n = cyc
    small = curve.get("small", "elementary")
    D, top = np.zeros(len(s)), np.zeros(len(s))
    for sign in ([1.0] if mn.max() > 0 or not mn.any() else []) + ([-1.0] if mn.min() < 0 else []):
        sar = equivalent_amplitude(s[:, None] * rg / 2.0, sign * s[:, None] * mn, curve, method)
        d, t = (_rate(sar, curve, small) * n).sum(axis=1), sar.max(axis=1)
        if curve["endurance"]:                               # no cycle of the block passes the limit: no damage at all
            d = np.where(t <= curve["S2"], 0.0, d)
        worse = (d > D) | ((d == D) & (t > top))
        D, top = np.where(worse, d, D), np.where(worse, t, top)
    bad = np.isnan(s)                                        # no stress (a solver that failed): no life, not a long one
    return np.where(bad, np.nan, D), np.where(bad, np.nan, top)


def block_damage(sigma, cycles, curve, method="goodman"):
    """Miner damage of one block for the static stress sigma (array, MPa), the larger of the block worked out as
    tension and as compression. Returns (damage per block, largest equivalent amplitude of the block)."""
    sigma = np.asarray(sigma, float)
    s, cyc = np.abs(sigma).ravel(), np.array(cycles, float).T
    D, top = np.empty(len(s)), np.empty(len(s))
    todo = np.arange(len(s))
    if len(s) > 2000 and len(s) * len(cycles) > 2e7:
        # a long measured history on a fine mesh (minutes on each redraw of a plot). The damage depends on the stress
        # alone: the 200 highest stresses are worked out one by one, the others are read off a curve of 600 stresses
        # (straight lines log-log, within 0.2 %; the higher end where the lower one does no damage)
        todo = np.argpartition(s, -200)[-200:]
        x = s.max() * np.geomspace(1e-4, 1.0, 600)
        d, t = block_damage(x, cycles, curve, method)
        k = np.clip(np.searchsorted(x, s), 1, len(x) - 1)
        w = np.clip(np.log(np.maximum(s, x[0]) / x[k - 1]) / np.log(x[k] / x[k - 1]), 0.0, 1.0)
        with np.errstate(divide="ignore", invalid="ignore"):
            D = np.exp((1.0 - w) * np.log(d[k - 1]) + w * np.log(d[k]))
            top = (1.0 - w) * t[k - 1] + w * t[k]
        D = np.where((d[k - 1] > 0) & np.isfinite(d[k]), D, d[k])
        top = np.where(np.isfinite(t[k]), top, t[k])
    size = max(1, 1_000_000 // len(cycles))
    for i in range(0, len(todo), size):
        j = todo[i:i + size]
        D[j], top[j] = _block(s[j], cyc, curve, method)
    return D.reshape(sigma.shape), top.reshape(sigma.shape)


def _limit(cycles, dsum):
    """The damage at which the part fails: dsum when large and small cycles are mixed, 1 when all cycles are the
    same."""
    return dsum if len(cycles) > 1 else 1.0


def evaluate(sigma, curve, R=-1.0, history=None, method="goodman", dsum=1.0):
    """(life, sar): life in cycles (constant amplitude) or blocks (history), capped at INFINITE."""
    cyc = block_cycles(R, history)
    D, sar = block_damage(sigma, cyc, curve, method)
    with np.errstate(divide="ignore"):
        N = _limit(cyc, dsum) / D
    return np.minimum(N, INFINITE), sar


def critical_stress(curve, design, R=-1.0, history=None, method="goodman", dsum=1.0):
    """Static von Mises stress at which the life equals `design` cycles / blocks. The damage depends on the stress
    only through the scaled cycles, so one scalar bisection serves every node (factor of safety = s* / sigma)."""
    cyc = block_cycles(R, history)
    lim = _limit(cyc, dsum)

    def fails(s):
        D, _ = block_damage(np.array([s]), cyc, curve, method)
        return D[0] * design >= lim

    # upwards until it fails: a history can hold small multiples of a large load. (Until 2026-12-25 the search ended at
    # 10 x S_ut of the applied load: with multiples up to 0.01 an unlimited factor was shown where 1.67 was right.)
    hi = 10.0 * max(curve["Sut"], curve["S1"]) / max(0.5 * c[0] for c in cyc)
    while not fails(hi):
        hi *= 10.0
        if hi > 1e30:
            return np.inf
    lo = 1e-12 * hi
    for _ in range(200):
        mid = np.sqrt(lo * hi)
        if fails(mid):
            hi = mid
        else:
            lo = mid
        if hi / lo < 1 + 1e-12:
            break
    return hi


def _settings(study):
    return dict(R=study.load_ratio, history=getattr(study, "fat_history", None) or None,
                method=getattr(study, "fat_method", "goodman"), dsum=float(getattr(study, "fat_dsum", DAMAGE_SUM)))


def study_life(sigma, study):
    """Life (cycles or blocks) and equivalent amplitude for a study's settings."""
    return evaluate(sigma, study_curve(study), **_settings(study))


def study_safety(sigma, study):
    """Load factor of safety for the study's design life (cycles or blocks)."""
    s_star = critical_stress(study_curve(study), study.cycles, **_settings(study))
    with np.errstate(divide="ignore"):
        return np.where(np.abs(sigma) > 0, s_star / np.abs(np.asarray(sigma, float)), np.inf)


def method_note(study):
    """What the user must know about the chosen mean-stress method; "" when it is on the safe side, or when the load
    has no steady part."""
    s = _settings(study)
    steady = any(abs(mean) > 1e-9 for _range, mean, _n in block_cycles(s["R"], s["history"]))
    return METHOD_NOTES.get(s["method"], "") if steady else ""


def peak_load(study):
    """The largest load of the cycle or history, as a multiple of the applied loads (3 for R = -3)."""
    return max(abs(float(x)) for x in (getattr(study, "fat_history", None) or (1.0, study.load_ratio)))


def life_unit(study):
    return "blocks" if getattr(study, "fat_history", None) else "cycles"


def outputs(study, vm):
    """The key results of a fatigue study for one solver's stress field (model.key_outputs)."""
    names = output_names(study)
    return dict(zip(names, (float(np.max(vm)), float(np.min(study_life(vm, study)[0])),
                            float(np.min(study_safety(vm, study))))))


def output_names(study):
    kind = "stress (von Mises or largest tension)" if _family(study) in BRITTLE else "von Mises"
    return [f"max {kind} at full load (MPa)", f"minimum life ({life_unit(study)})",
            f"smallest factor of safety on the load for {study.cycles:g} {life_unit(study)}"]


# ------------------------------------------------------------------ a study before its run
def line_issue(study):
    """What is wrong with the study's S-N line or its load cycle, in plain words; "" = nothing."""
    try:
        curve, s = study_curve(study), _settings(study)
        if s["history"] is None and not s["R"] < 1.0:
            return ("Load ratio 1 is a load that never changes: enter the smallest load divided by the largest, for "
                    "example 0 (on and off) or -1 (to and fro).")
        evaluate(np.array([1.0]), curve, **s)          # a history without a cycle, a strength the method needs
    except ValueError as e:
        return str(e)
    return ""


def issues(study):
    """What stops a fatigue study before it is run, in plain words ([] = nothing): settings this method does not
    cover, or that would give a life far too long without a word (until 2026-12-25 a study without a load was
    solved and shown with unlimited life, a composite and 4-node elements were accepted, and the S-N curve of an
    earlier material stayed)."""
    from .model import has_body_materials
    out, m = [], study.material or {}
    name = m.get("name") or "the material"
    kinds = [l.kind for l in study.loads if abs(float(l.value or 0.0)) > 0]
    if not kinds:
        out.append("Add the load that rises and falls (External Loads): without a load nothing wears the part out.")
    if "gravity" in kinds and len(kinds) > 1:
        out.append("Gravity beside another load: a fatigue study lets all its loads rise and fall together, but "
                   "weight is always there, and the life can come out too long. Remove Gravity if the weight is "
                   "small beside the load, or give the weight a fatigue study of its own.")
    if getattr(study, "ortho", None):
        out.append("Fatigue (S-N) is for metals. Fibre composites fail in other ways: switch the composite off "
                   "(Composite), or use a Composite damage study.")
    if has_body_materials(study):
        out.append("A fatigue study uses one material and one S-N line for the whole part: apply one material to all "
                   "bodies (right-click Parts > Apply Material to All Bodies).")
    if getattr(study, "element", "tet") == "tet" and not study.quadratic:
        out.append("Draft elements (4-node) show the peak stress too low, and the life comes out many times too "
                   "long: switch on High quality (Mesh).")
    sn, own = _chosen(study), own_points(study)
    if own is not None and not sn.get("material"):
        out.append("The S-N line of this study comes from an older version, which kept its estimate as if it had "
                   "been measured, and that estimate was too long. Open Fatigue and choose the S-N line again.")
    elif sn.get("material") and (sn["material"] != m.get("name") or
                                 abs(float(sn.get("uts") or 0) - float(m.get("uts_mpa") or 0)) > 0.5):
        out.append(f"The S-N line was entered for {sn['material']} (tensile strength {float(sn.get('uts') or 0):g} "
                   f"MPa). The part is now {name} ({float(m.get('uts_mpa') or 0):g} MPa): open Fatigue and choose "
                   "or enter its S-N line.")
    elif line_issue(study):
        out.append(line_issue(study))
    return out


# ------------------------------------------------------------------ a study after its run
def fill_stress(study, mesh, results):
    """Puts the stress the life is worked out from on every result (r.vm): von Mises of its displacements; for grey
    cast iron the larger of that and the largest principal stress (von Mises is up to 13 % below it on a free
    surface)."""
    from . import stress
    m = study.material
    for r in results:
        if r.disp is None:
            continue
        r.vm, _sy = stress.study_stress(study, mesh, r.disp)
        if _family(study) in BRITTLE:
            S, _ = stress.mesh_stress(mesh, r.disp, m["E"] * 1000.0, m["nu"])
            r.vm = np.maximum(r.vm, np.abs(np.linalg.eigvalsh(S)).max(axis=1))


def _size(S):
    """Von Mises size of stress tensors (..., 3, 3)."""
    d = S - np.trace(S, axis1=-2, axis2=-1)[..., None, None] / 3.0 * np.eye(3)
    return np.sqrt(1.5 * np.sum(d * d, axis=(-2, -1)))


def spot_error(study, mesh, disp, node):
    """How far the elements that meet at a node disagree about its stress: the largest difference from their mean,
    relative to it. It goes to zero as the mesh is refined, and stays large at a sharp corner or a clamped edge."""
    from . import stress
    m, S = study.material, []
    for t in mesh.tets[(mesh.tets == node).any(axis=1)]:
        s, _ = stress.nodal_stress(mesh.nodes[t], np.arange(len(t))[None], disp[t], m["E"] * 1000.0, m["nu"])
        S.append(s[int(np.flatnonzero(t == node)[0])])
    S = np.array(S)
    return float(_size(S - S.mean(axis=0)).max() / max(_size(S.mean(axis=0)), 1e-30))


def clamped(study, mesh):
    """(nodes, reach in mm) of the faces that a fixture also holds sideways: Fixed, Hinge, or Fixed X / Y / Z along
    the face. At their edge the exact stress is infinite, so what is computed there depends on the mesh. A roller
    or a symmetry plane only stops the motion across the face and does no harm. The reach is the face's width
    (4 x area / perimeter): what an end that is held does to a bar dies away as exp(-4.2 z / width), 1.5 % of it is left
    there. (Until 2026-12-28 half the width, where 12 % is left: a bar pulled at 200 MPa was given 210.)"""
    nodes, reach = [], 0.0
    for fx in study.fixtures:
        axis = {"fix_x": 0, "fix_y": 1, "fix_z": 2}.get(fx.kind)
        if axis is None and fx.kind not in ("fixed", "hinge"):
            continue
        for f in fx.faces:
            t = mesh.tris[mesh.tri_face == int(f)][:, :3]
            if not len(t):
                continue
            p = mesh.nodes[t]
            n = np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0])
            if axis is not None and np.abs(np.delete(n, axis, 1)).max() < 1e-3 * np.linalg.norm(n, axis=1).max():
                continue
            e, c = np.unique(np.sort(t[:, [0, 1, 1, 2, 2, 0]].reshape(-1, 2), axis=1), axis=0, return_counts=True)
            rim = np.linalg.norm(mesh.nodes[e[c == 1, 0]] - mesh.nodes[e[c == 1, 1]], axis=1).sum()
            reach = max(reach, 2.0 * np.linalg.norm(n, axis=1).sum() / max(rim, 1e-30))
            nodes.append(np.unique(t))
    return (np.unique(np.concatenate(nodes)) if nodes else np.zeros(0, int)), reach


def weak_spot(study, mesh, results):
    """Where the part breaks first: the solver with the shortest life, its place, stress and life, the lives of all
    solvers, the disagreement of the elements there, and - when the place is the edge of a clamped face - the
    weakest place away from it."""
    rs = [r for r in results if r.disp is not None and r.vm is not None and np.all(np.isfinite(r.vm))]
    if not rs:
        return None
    lives = [float(np.min(study_life(r.vm, study)[0])) for r in rs]
    r = min(zip(lives, [-float(np.max(q.vm)) for q in rs], range(len(rs))))[2]
    r, life_ = rs[r], lives[r]
    n = int(np.argmax(r.vm))
    X = mesh.nodes
    w = {"solver": r.solver, "node": n, "at": X[n].tolist(), "stress": float(r.vm[n]), "life": life_, "lives": lives,
         "solvers": [q.solver for q in rs], "error": spot_error(study, mesh, r.disp, n), "clamped": False}
    held, reach = clamped(study, mesh)
    if len(held):
        from scipy.spatial import cKDTree
        t = mesh.tets[(mesh.tets == n).any(axis=1)][:, :4]
        edge = float(np.mean(np.linalg.norm(X[t[:, 0]] - X[t[:, 1]], axis=1)))
        dist = cKDTree(X[held]).query(X)[0]
        if dist[n] <= edge:
            reach = max(2.0 * edge, min(reach, 0.1 * float(np.linalg.norm(X.max(0) - X.min(0)))))
            far = np.flatnonzero(dist > reach)
            w.update(clamped=True, reach=reach)
            if len(far):
                k = int(far[np.argmax(r.vm[far])])
                w.update(far_at=X[k].tolist(), far_stress=float(r.vm[k]),
                         far_life=float(study_life(r.vm[k:k + 1], study)[0][0]))
    return w


def life_text(n, study):
    """A life in words: '18,900 cycles', '2.4 million cycles', 'unlimited'."""
    unit = life_unit(study)
    if n >= INFINITE:
        return "unlimited" if study_curve(study)["endurance"] else f"more than 1,000 billion {unit}"
    if n < 1:
        return f"less than one {unit[:-1]}"
    n = float(f"{n:.3g}")
    for size, word in ((1e9, " billion"), (1e6, " million")):
        if n >= size:
            return f"{n / size:g}{word} {unit}"
    return f"{n:,.0f} {unit}"


def lives_agree(lives):
    """False when the solvers' shortest lives are further apart than LIFE_FACTOR (or unlimited beside a number)."""
    v = [float(x) for x in lives if x is not None]
    return len(v) < 2 or max(v) <= LIFE_FACTOR * min(v)


def banner(study, status, rows, worst, tol, n):
    """The verdict in words: the solvers check the stress; what that means for the life; None = the usual words."""
    lives = [float(x) for k, v, _sp in rows if k.startswith("minimum life") for x in v if x is not None]
    if status not in ("verified", "partial") or len(lives) < 2:
        return None
    lo, hi = min(lives), max(lives)
    say = life_text(lo, study)
    if life_text(hi, study) != say:
        say += f" to {life_text(hi, study)}"
    if status == "verified":
        return (f"VERIFIED by {n} independent solvers: the stress (largest difference {worst * 100:.2g} %, tolerance "
                f"{tol}). Shortest life: {say}. The S-N line is not part of this check.")
    if lives_agree(lives):
        return None
    return (f"STRESS VERIFIED, LIFE NOT: the solvers' stresses differ by {worst * 100:.2g} % at most (tolerance "
            f"{tol}), but at this stress a small difference changes the life a lot. Shortest life: {say}. Count on the "
            "shorter one.")


def cell(study, key, value):
    """A life in the results table: the number 1e+12 only means that the count stopped there."""
    if not key.startswith("minimum life") or value is None or value < INFINITE:
        return None
    return "unlimited" if study_curve(study)["endurance"] else "over 1e+12"


def _at(p):
    return "x {:.4g}, y {:.4g}, z {:.4g} mm".format(*(0.0 if abs(v) < 5e-7 else v for v in p))


def notes(study, mesh, results):
    """What the user must know about a fatigue result: [(True = a warning, text)], the weakest spot first."""
    w = weak_spot(study, mesh, results)
    if w is None:
        return []
    curve, s, m = study_curve(study), _settings(study), study.material or {}
    text = f"Weakest spot: {_at(w['at'])}, {w['stress']:.4g} MPa at full load, life {life_text(w['life'], study)}."
    if 0 < w["life"] < INFINITE:
        less = 1.0 - float(study_life(np.array([1.01 * w["stress"]]), study)[0][0]) / w["life"]
        text += f" 1 % more stress there shortens the life by {less * 100:.0f} %."
    out = [(False, text)]

    def warn(t):
        out.append((True, t))

    def info(t):
        out.append((False, t))
    if w["clamped"]:
        far = (f" More than {w['reach']:.3g} mm away from the fixtures the shortest life is "
               f"{life_text(w['far_life'], study)} ({_at(w['far_at'])}, {w['far_stress']:.4g} MPa)."
               if "far_life" in w else "")
        warn("The weakest spot is at the edge of a fixture. No real clamp is perfectly stiff: the stress there depends "
             f"on the mesh, and so does this life.{far} Model the real support (screws, weld, rounded corner) to judge "
             "the clamp.")
    elif w["error"] > 0.05:
        short = float(study_life(np.array([w["stress"] * (1.0 + w["error"])]), study)[0][0])
        warn("The mesh is coarse at the weakest spot: the elements that meet there differ by "
             f"{w['error'] * 100:.0f} %. If the stress is that much higher, the life is {life_text(short, study)}. Use "
             "smaller elements or adaptive refinement (Mesh) until this line is gone. If it stays, the spot is a sharp "
             "inner corner: model its real radius.")
    top = w["stress"] * peak_load(study)
    if curve["Sy"] and top > curve["Sy"]:
        warn(f"The stress reaches {top:.4g} MPa, above the yield strength of {curve['Sy']:.4g} MPa: the part bends for "
             "good at that spot and the life is a rough figure only. Lower the load or make the part stronger there.")
    if s["history"] is None and w["life"] < 1e3:
        warn("Below 1,000 cycles an S-N line says little: take this as a part that breaks after a few loads.")
    if w["life"] >= INFINITE and curve["endurance"]:
        warn("Unlimited life holds for a clean, dry part below your endurance limit. Rust, welds or now and then a "
             "higher load take that limit away.")
    if method_note(study):
        warn(method_note(study))
    if s["history"] and len(block_cycles(history=s["history"])) > 1:
        if curve["endurance"] and curve["small"] == "original":
            warn("Cycles below your endurance limit are not counted. After larger cycles they do damage: the life can "
                 "be far too long. Safer: count them on the same line (Fatigue).")
        if s["dsum"] > 0.5:
            warn(f"Damage at failure is set to {s['dsum']:g}. Under mixed loads parts broke at 0.3 (steel) to 0.5 "
                 f"(aluminium) on average: with 0.3 the life is {life_text(w['life'] * 0.3 / s['dsum'], study)}.")
        else:
            info(f"The load history is taken to break the part at {s['dsum']:g} of the damage that Miner's rule "
                 "allows: under mixed loads parts broke at 0.3 (steel) to 0.5 (aluminium) on average.")
    if own_points(study) is None:
        fam = _family(study)
        kind = ESTIMATES[fam][0] + (f", {SURFACES[study.fat_surface][0].lower()}" if fam in STEELS else "")
        info(f"The S-N line is an estimate for {kind}, from the tensile strength of {curve['Sut']:.4g} MPa. It was "
             "chosen so that nearly all measured laboratory bars lasted longer. Welds, rust, heat, coatings and "
             "casting flaws are not in it: for those, and for any part that can hurt somebody, enter measured points "
             "(Fatigue).")
    else:
        info(f"The S-N line is your own for {m.get('name', 'the material')}. If its points are averages, half of all "
             "parts break earlier: enter the line that nearly all test bars outlived.")
    if _family(study) in BRITTLE:
        info("Grey cast iron breaks by its largest tension: the larger of von Mises and principal stress is used.")
    return out


def describe(study):
    """The set-up in one line, for the report."""
    c = study_curve(study)
    if study.fat_history:
        cyc = block_cycles(history=study.fat_history)
        load = (f"load history of {len(study.fat_history)} points per block, rainflow-counted: "
                f"{sum(x[2] for x in cyc):g} cycles, largest range {max(x[0] for x in cyc):g} x the applied load; "
                f"damage sum at failure {study.fat_dsum:g} (1 = Miner's rule); design life {study.cycles:g} blocks")
    else:
        load = f"constant amplitude, R = {study.load_ratio:g}; design life {study.cycles:g} cycles"
    fam, src = _family(study), "own points"
    if own_points(study) is None:
        src = f"estimated for {ESTIMATES[fam][0]}"
        if fam in STEELS:
            src += f", {SURFACES[study.fat_surface][0].lower()}"
    end = "the line goes on falling"
    if c["endurance"]:
        end = "endurance limit below that"
        if study.fat_history:
            end += f" (cycles under it, beside larger ones: {SMALL[study.fat_small].split(' (')[0].lower()})"
    return (f"{load}; mean-stress correction: {METHODS[study.fat_method].split(' (')[0]}; S-N line {src}: "
            f"{c['S1']:.4g} MPa at {c['N1']:g} to {c['S2']:.4g} MPa at {c['N2']:g} cycles, {end}")


def summary(study):
    """One line for the study tree."""
    load = f"history of {len(study.fat_history)} points" if study.fat_history else f"R = {study.load_ratio:g}"
    if own_points(study) is not None:
        src = "own points"
    else:
        fam = _family(study)
        src = f"estimate for {ESTIMATES[fam][0]}" if fam in ESTIMATES else "missing"
    return f"Fatigue: {load}, S-N line: {src}"


# ------------------------------------------------------------------ kept for older callers
def life(sigma_max, R, curve, method="goodman"):
    """Cycles to failure (array) for peak von Mises sigma_max (MPa), constant amplitude."""
    return evaluate(sigma_max, curve, R, None, method)


def safety_factor(sigma_max, R, curve, design_cycles, method="goodman"):
    """Load factor that brings the life down to design_cycles (amplitude and mean both scale with the load)."""
    s_star = critical_stress(curve, design_cycles, R, None, method)
    with np.errstate(divide="ignore"):
        return np.where(np.abs(sigma_max) > 0, s_star / np.abs(np.asarray(sigma_max, float)), np.inf)
