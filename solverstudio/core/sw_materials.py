"""Read SOLIDWORKS material libraries (*.sldmat) installed on this PC.

The data stays in the user's SOLIDWORKS installation: nothing is copied into
ImpactStudio, so the app never redistributes Dassault's library. What the
.sldmat files give (SI units): EX (Pa), NUXY, DENS (kg/m^3), SIGYLD and SIGXT (Pa).
They do not give elongation, so the uniform true strain eps_u (Considere necking
strain, ~ strain-hardening exponent n) and the erosion strain are estimated from
the material family and temper by `family_strains`; every such material carries a
note saying so. Edit them in the Material dialog when a certified value is known.
"""
from __future__ import annotations

import glob
import os
import re
import xml.etree.ElementTree as ET

from impactstudio.hardening import least_strain

from .materials import Material

# Categories / names that are not isotropic elastic-plastic solids (or not solids):
# linear tetrahedra would give wrong answers for rubbers, foams, fibres and woods.
_SKIP_CLASSES = re.compile(r"rubber|wood|fib(er|re)|building|electronic|packaging", re.I)
_SKIP_NAMES = re.compile(r"\b(air|water|foam|paper|cfrp|braid|film|envelope|rubber|shore)\b", re.I)
_BRITTLE = re.compile(r"glass|ceramic|porcelain|alumina|sapphire|graphite|silicon\b|silicon$|"
                      r"gray cast|grey|gjl|beryllium s-|^beryllium$", re.I)


def _roots():
    pf = os.environ.get("ProgramFiles", r"C:\Program Files")
    pd = os.environ.get("ProgramData", r"C:\ProgramData")
    lib = []
    for pat in (os.path.join(pf, "Dassault Systemes", "SOLIDWORKS Apps *", "SOLIDWORKS", "lang", "english", "sldmaterials"),
                os.path.join(pf, "SOLIDWORKS Corp", "SOLIDWORKS*", "lang", "english", "sldmaterials")):
        lib += sorted(glob.glob(pat), reverse=True)
    custom = sorted(glob.glob(os.path.join(pd, "SOLIDWORKS", "SOLIDWORKS 20*", "Custom Materials")), reverse=True)
    return lib, custom


def library_files() -> list[tuple[str, str]]:
    """(path, kind) for the newest copy of each library file; kind = 'SOLIDWORKS' or 'Custom'."""
    lib, custom = _roots()
    seen, out = set(), []
    for kind, dirs in (("SOLIDWORKS", lib), ("Custom", custom)):
        for d in dirs:                       # newest version first
            for f in sorted(glob.glob(os.path.join(d, "*.sldmat"))):
                b = os.path.basename(f).lower()
                if "sustainability" in b or b in seen:
                    continue
                seen.add(b)
                out.append((f, kind))
    return out


def _num(d, k):
    try:
        return float(d[k])
    except (KeyError, TypeError, ValueError):
        return None


def family_strains(cls: str, name: str, sy: float, su: float) -> tuple[float, float, str]:
    """(eps_u, failure strain, family) estimated from the family/temper.

    Typical strain-hardening exponents (eps_u ~ n): annealed austenitic stainless ~0.4-0.5,
    annealed copper/brass ~0.4-0.5, annealed low-carbon steel ~0.2-0.26, Q&T steel ~0.05-0.1,
    Al T6 ~0.05-0.1, Al O-temper ~0.2, Ti-6Al-4V ~0.05-0.1 (e.g. Dieter, Mechanical
    Metallurgy, Table 8-3). Failure strains are rough erosion values, not fracture data.
    """
    n, c = name.lower(), cls.lower()
    r = sy / su if su else 1.0
    m = re.search(r"gj[sm]w?-\d+-(\d+)", n)          # EN cast iron: last number = elongation A %
    if m:
        a = float(m.group(1)) / 100
        return min(0.6 * a, 0.12), max(a, 0.02), "cast iron (elongation from EN designation)"
    if "stainless" in c or "stainless" in n or re.search(r"\b1\.4\d\d\d|17-[47]\s?ph|15-5|aisi\s*(type\s*)?(20[12]|3\d\d)l?\b", n):
        if re.search(r"17-[47]\s?ph|15-5|ph\b|h900|ch900", n):
            return 0.05, 0.15, "precipitation-hardened stainless"
        if re.search(r"quarter hard", n):
            return 0.15, 0.40, "austenitic stainless, 1/4 hard"
        if re.search(r"half hard|full hard", n):
            return 0.08, 0.30, "austenitic stainless, cold worked"
        if re.search(r"1\.446[02]|duplex", n):
            return 0.20, 0.45, "duplex stainless"
        if re.search(r"ferritic|1\.400[03]|1\.4016|1\.451|1\.41(05|13)", n):
            return 0.15, 0.40, "ferritic stainless"
        if re.search(r"x\d+cr1[37](?!.*ni\d)|x\d+crmov|x\d+crmo1|1\.40[0-3]\d|1\.4057|1\.4313|1\.41[12]\d|chrome|martensit|\b4[124]0\b", n):
            return (0.15, 0.35, "martensitic stainless, annealed") if r < 0.6 else (0.06, 0.15, "martensitic stainless")
        if "cast" in n:
            return 0.20, 0.40, "cast austenitic stainless"
        return 0.40, 0.70, "austenitic stainless, annealed"
    if re.search(r"a286|superalloy|monel|inconel|duranickel|^nickel$", n):
        return (0.10, 0.25, "nickel alloy, aged") if r > 0.8 else (0.30, 0.50, "nickel alloy, annealed")
    if "steel" in c or "steel" in n or re.search(r"\b1\.[01-8]\d\d\d", n):
        if "tool" in c or "tool" in n or re.search(r"1\.2\d\d\d", n):
            return (0.03, 0.08, "tool steel, hardened") if su > 1000 else (0.12, 0.30, "tool steel, annealed")
        if "cast" in n or re.match(r"1\.0(420|446|552|558)", n):
            return 0.10, 0.20, "cast steel"
        if su > 1100:
            return 0.05, 0.15, "high-strength steel"
        if "annealed" in n or "hot rolled" in n:
            return 0.18, 0.45, "carbon/alloy steel, annealed or hot rolled"
        if "normalized" in n:
            return 0.12, 0.35, "carbon/alloy steel, normalized"
        if r <= 0.65:
            return 0.18, 0.45, "carbon/alloy steel, annealed or hot rolled"
        if r <= 0.80:
            return 0.12, 0.35, "carbon/alloy steel, normalized"
        if r <= 0.90:
            return 0.08, 0.28, "carbon/alloy steel, cold drawn"
        return 0.05, 0.20, "carbon/alloy steel, cold worked or Q&T"
    if "iron" in c or "iron" in n:
        return (0.06, 0.10, "ductile iron") if "ductile" in n else (0.03, 0.05, "malleable/cast iron")
    if "alumin" in c or re.search(r"en[- ]aw|^\d{4}(\.\d)?-|^\d{3}\.\d|alloy$", n):
        if re.search(r"cast|mold|die|^a?a?\d{3}\.\d|c355", n):
            return (0.02, 0.03, "aluminium die casting") if "die" in n else (0.04, 0.06, "aluminium casting")
        t = re.search(r"-(o|h\d+|t\d+)\b", n)
        if t:
            t = t.group(1)
            if t == "o":
                return 0.18, 0.35, "aluminium, O temper"
            if t.startswith("h"):
                lvl = int(t[2]) if len(t) > 2 else 2
                # the second digit is the hardness: H11x is 1/8 hard, softer than H12 / H32 - H111 and H112 (annealed or as
                # fabricated) fell into the hardest bucket (0.02 / 0.08; review 2026-12-24). H116 is the marine temper
                # of the 5xxx alloys, strength as H32 / H321. The same rule as impactstudio/sw_materials.py.
                if t == "h116":
                    lvl = 2
                return {1: (0.12, 0.25), 2: (0.08, 0.20), 4: (0.05, 0.15), 6: (0.04, 0.12)}.get(lvl, (0.02, 0.08)) + (
                    f"aluminium, H temper ({t.upper()})",)
            elif re.match(r"t(3|4|31|36|37)", t):
                return 0.14, 0.25, f"aluminium, {t.upper()} temper"
            else:
                return 0.08, 0.15, f"aluminium, {t.upper()} temper"
        if r < 0.5:
            return 0.18, 0.35, "aluminium, soft"
        return (0.10, 0.20, "aluminium") if r < 0.8 else (0.05, 0.12, "aluminium, hard")
    if "copper" in c or re.search(r"brass|bronze|copper|cu[a-z]|nickel silver", n):
        if "beryllium s-" in n:
            return 0.02, 0.03, "beryllium metal"
        if "beryllium copper" in n or re.search(r"c17[0-5]", n):
            return (0.03, 0.08, "beryllium copper, aged") if r > 0.8 else (0.25, 0.45, "beryllium copper, soft")
        if re.search(r"brass|cuzn|c3[46]\d\d\d|nickel silver", n):
            return (0.25, 0.45, "brass") if r < 0.7 else (0.10, 0.25, "brass, hard")
        if re.search(r"bronze|cusn|cual|c5\d{4}|c22000", n):
            return (0.20, 0.40, "bronze") if r < 0.7 else (0.08, 0.20, "bronze, hard")
        return (0.35, 0.60, "copper, annealed") if r < 0.5 else (0.10, 0.25, "copper, hard")
    if "titan" in c or "titan" in n or n.startswith("ti-"):
        if re.search(r"commercially pure|cp-?ti|grade [124]\b|timetal 35a|ti-55|^titanium$", n):
            return 0.15, 0.30, "CP titanium"
        if "solution treated" in n and "aged" not in n:
            return 0.10, 0.20, "beta titanium, solution treated"
        return (0.05, 0.12, "titanium alloy, aged") if su > 1000 else (0.07, 0.15, "titanium alloy, annealed")
    if "zinc" in c or "zinc" in n:
        return 0.05, 0.08, "zinc die-cast alloy"
    if "magnes" in c or "magnes" in n:
        return 0.08, 0.12, "magnesium alloy"
    if "plastic" in c or "nylon" in n or "acetal" in n or "delrin" in n or n.startswith(("pa ", "pe ", "pp ")):
        if re.search(r"acrylic|pmma|perspex", n):
            return 0.02, 0.04, "acrylic (brittle)"
        return 0.04, 0.30, "thermoplastic (rough)"
    if re.search(r"molybdenum|tungsten|vanadium", n):
        return 0.05, 0.10, "refractory metal"
    if "zirconium" in n:
        return 0.15, 0.30, "zirconium"
    return 0.08, 0.20, "unclassified (generic)"


def _category(kind, fname, cls):
    if kind == "Custom":
        return f"Custom: {cls}"
    # a material is filed under its own class (Steel, Aluminium Alloys ...), not under the program it came with
    if "din" in os.path.basename(fname).lower():
        return f"DIN: {re.sub(r'^DIN ', '', cls)}"
    return cls


def load() -> tuple[list[Material], list[str]]:
    """All usable materials from the installed libraries, plus a log of what was skipped."""
    mats, log = [], []
    for fname, kind in library_files():
        try:
            root = ET.parse(fname).getroot()
        except (ET.ParseError, OSError) as e:
            log.append(f"{os.path.basename(fname)}: unreadable ({e})")
            continue
        src = os.path.basename(fname)
        for c in root.iter("classification"):
            cls = c.get("name") or "Other"
            for m in c.findall("material"):
                name = (m.get("name") or "").strip()
                pp = m.find("physicalproperties")
                d = {e.tag: e.get("value") for e in pp} if pp is not None else {}
                E, rho = _num(d, "EX"), _num(d, "DENS")
                nu, sy, su = _num(d, "NUXY"), _num(d, "SIGYLD"), _num(d, "SIGXT")
                if _SKIP_CLASSES.search(cls) or _SKIP_NAMES.search(name):
                    log.append(f"skip {name}: not an isotropic solid (rubber/foam/fibre/wood/fluid)")
                    continue
                if not E or not rho:
                    log.append(f"skip {name}: no elastic modulus or density")
                    continue
                E_gpa = E / 1e9
                if E_gpa < 0.1 or not (100 < rho < 25000):
                    log.append(f"skip {name}: E {E_gpa:.3g} GPa (elastomer/foam) or odd density")
                    continue
                notes = [f"From the {'custom' if kind == 'Custom' else 'installed'} material library on this PC ({cls})."]
                if nu is None or not (0 < nu < 0.5):
                    nu = 0.33
                    notes.append("Poisson's ratio not given: 0.33 assumed.")
                sy_m = sy / 1e6 if sy else 0.0
                su_m = su / 1e6 if su else 0.0
                if 0 < sy_m < 0.1 * su_m:      # e.g. Ti-8Mn: yield 1 MPa vs 900 MPa tensile
                    notes.append(f"Source yield strength {sy_m:g} MPa looks wrong (tensile {su_m:g} MPa); "
                                 "plasticity left off until a yield strength is entered.")
                    sy_m = 0.0
                    bad_yield = True
                else:
                    bad_yield = False
                if _BRITTLE.search(name) or _BRITTLE.search(cls) or sy_m <= 0 or su_m <= 0 or su_m < sy_m:
                    why = ("brittle material: elastic only, fracture not modelled" if (_BRITTLE.search(name) or _BRITTLE.search(cls))
                           # (both given, the tensile below the yield: the note said there were none - review 2026-12-24)
                           else f"the source gives a tensile strength ({su_m:g} MPa) below its yield strength ({sy_m:g} "
                                "MPa): elastic only (enter consistent strengths to enable plasticity)" if 0 < su_m < sy_m
                           else "no yield/tensile strength in the source: elastic only (enter strengths to enable plasticity)")
                    if not bad_yield:
                        notes.append(why[:1].upper() + why[1:] + ".")       # (capitalize() made "MPa" "mpa")
                    mat = Material(name, round(rho, 1), round(E_gpa, 3), round(nu, 4), 0.0, round(su_m, 1), 0.0, 0.0,
                                   _category(kind, fname, cls), " ".join(notes))
                else:
                    eu, ef, fam = family_strains(cls, name, sy_m, su_m)
                    # the strain at the tensile strength is more than stretching elastically to it takes (2026-12-25:
                    # three soft plastics got less: Acrylic 0.02 against 73 MPa / 3 GPa = 0.024)
                    eu = max(eu, round(least_strain(su_m, E_gpa, nu, 0.01), 3))
                    notes.append(f"Uniform elongation {eu:g} and failure strain {ef:g} are estimates for "
                                 f"'{fam}', not from the source: use certified data for design decisions.")
                    mat = Material(name, round(rho, 1), round(E_gpa, 3), round(nu, 4), round(sy_m, 1), round(su_m, 1),
                                   eu, ef, _category(kind, fname, cls), " ".join(notes))
                kx = _num(d, "KX")
                if kx and 0 < kx < 5000:
                    mat.k_wmk = round(kx, 4)
                ax = _num(d, "ALPX")
                if ax and 0 < ax < 1e-3:
                    mat.alpha = float(ax)
                c = _num(d, "C")                       # specific heat J/(kg K)
                if c and 50 < c < 5000:
                    mat.cp = float(c)
                mats.append(mat)
    return mats, log
