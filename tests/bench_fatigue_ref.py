"""Fatigue (S-N) studies against measured lives, published stress concentrations and exact stress fields.

    python tests/bench_fatigue_ref.py                    everything
    python tests/bench_fatigue_ref.py E M B              measured lives, no solver (seconds)
    python tests/bench_fatigue_ref.py S V T H P G C A D  with every installed solver, each judged alone

Every limit was written down with its reason before the first run (2026-12-25). All sources were opened; the measured
numbers are in tests/data/fatigue_lives.json with author, title, table, page and address.

E  The S-N line estimated from the tensile strength, against measured lives of smooth laboratory bars at R = -1 (data
   base of the SAE Fatigue Design & Evaluation Committee, University of Waterloo; W. Illg, NACA TN 3866, 1956).
   Limit: at least 97.5 % of all lives and 95 % of the lives of each metal are not shorter than the estimate, and none
   is shorter by more than 10 times. Reason: a design line is one that nearly all bars outlive (mean minus two standard
   deviations: 97.7 % of a normal distribution).
   E1 the sets the line was chosen on; E2 the sets held back until the line and this limit were fixed (after a first
   look at them one thing was changed, to the safe side: the cap for steels stronger than 1,630 MPa); E3 the textbook
   line the program used until 2026-12-25: it must miss the limit, or E1 and E2 would prove nothing; E4 strength of
   five cast steels at 500,000 cycles (R. I. Stephens, SFSA Research Report 94A, 1982, pp. 7 and 20,
   www.sfsa.org/wordpress/wp-content/uploads/2021/10/rr094a.pdf): the estimate lies below each; E5 every material of
   the program's library: a metal gets an estimate without an unlimited life or is refused, a non-metal is refused.
M  Steady stress. M1: H. J. Grover, S. M. Bishop, L. R. Jackson, NACA TN 2324, 1951, tables 2 - 4: smooth sheets of
   24S-T3, 75S-T6 and SAE 4130, load ratios -1 to 0.7. The S-N line is the straight line through the lives at R = -1
   (least squares), given to the program as own points; the lives at all other ratios are worked out with each method.
   Limit for a method on the safe side: the middle (median) of measured / computed life is at least 1 for each sheet,
   and 90 % of the bars last at least a third of the computed life. Reason: the line is an average, so single bars may
   fall below it; bars of one sheet at one load differ by up to 4 times in these tables. A method that misses it must
   be named as such by the program when there is a steady pull.
   M2: W. N. Findley, NACA TN 2924, 1953, table II: bending of 76S-T61 bars with a steady stress, the strengths at
   100,000 and 1 million cycles: no computed life longer than 1.5 times the real one (these are averages), or the
   program says so.
B  Mixed cycles. B1: I. Smith, D. M. Howard, F. C. Smith, NACA TN 3293, 1955, table 2: 40 averages of blocks of two
   levels. With the program's default (failure at 0.3 of Miner's sum) no computed life is longer than the measured one;
   with a sum of 1 all are within 2 times (the report: smallest average 0.57, largest 1.44).
   B2: J. J. F. Bonnen, University of Waterloo, 1998: normalized SAE 1045, one large cycle and 50 to 20,000 small ones,
   most of them below the endurance limit. With the default no computed life is longer than the measured one. The
   original Miner rule (small cycles do no damage) with a sum of 1 is shown beside it.
   B3: the three rules for small cycles against pyLife (Robert Bosch GmbH, materiallaws/woehlercurve.py), 1e-9.
   B4: factor of safety by hand where the history holds small multiples of a large load, 1e-6 (one formula).
S  Both signs. A bar at 110 MPa, S-N points 450 MPa / 1,000 and 250 MPa / 1 million cycles with an endurance limit,
   S_ut 500, S_y 300: R = -3 is a pull of 330 MPa and a push of 110 MPa. All five methods at R = -3, -0.5, 0 and 0.5,
   the same cycle as a typed history, the load just below and above the limit, own points with the limit switched on
   and off, the factor of safety: 1 % of the hand value. Reason: the stress is uniform and exact, 0.05 % of it moves
   the life by 0.6 % here. The hand formulas: A. Ince, G. Glinka, Fatigue Fract. Engng. Mater. Struct. 34 (2011),
   854 - 867, eqs. 1 (Gerber), 2 (Goodman), 3 (Soderberg) and 6 (Smith-Watson-Topper), uwaterloo.ca/
   centre-advanced-materials-joining/sites/default/files/uploads/files/3_glinka_2011.pdf. S6: end displacement
   F L / (E A) with its sideways part, and the reaction F: 0.1 %. S7: this bar is the model of the laboratory bars of
   E2: every solver's stress, brought to the load of each of the held-back tests, with the program's estimate; limits
   of E.
V  The verdict at an endurance limit that lies between the solvers' stresses (1e-5 apart or less): the program must not
   call the life verified.
T  Stress in two directions. Findley, table II: the same bars in bending, in torsion and in four mixtures. A cube under
   the same principal stresses (pressure on two pairs of faces): von Mises within 0.1 % of sqrt(s^2 + 3 t^2) on every
   solver (uniform stress: the elements hold it exactly), and at the measured strengths the computed life is at most
   1.5 times the real one. Reason for 1.5: solvers' lives count as agreeing within it, and identical bars differ more.
   T3: grey cast iron breaks by tension: pulled by 100 MPa one way and 50 MPa across, 100 MPa counts and not the von
   Mises stress of 86.6 MPa, 0.1 %.
H  Sheet with a central hole, 4 in wide and 0.091 in thick, hole 1 in and 2 in (C. B. Landers, H. F. Hardrath, NACA TN
   3631, 1956, tables II - IV). H1, stress: Kt on the net section = 3.00 - 3.14 x + 3.67 x^2 - 1.53 x^3, x = d / W
   (Roark's Formulas for Stress and Strain, 2002, as given by M. E. Tuttle, University of Washington, ME 556,
   courses.washington.edu/mengr556/StressConcentrationLecture.pdf, slide 8). Limit: 3 % on the finest mesh, and the
   stress settles (the second refinement changes it less than the first). Reason: the formula is rounded (0.2 %), the
   sheet is not infinitely thin (1 %), the rest is the mesh. H1, lives: S-N line through the average strengths of
   smooth sheets of the same lot (table IV, 10,000 and 1 million cycles, R = -1), limits as in M.
   H2: the program's own remark on the mesh: where it is silent the stress is within 5 % of the exact one, where it
   warns the stress it names is not below the exact one. H3: adaptive refinement, 3 %. H4: the convergence check: the
   exact stress lies within its error band, and it names the life. H5: 4-node elements: how far they are off, and that
   the study refuses them. H6: the same sheets with the program's own estimate in place of the measured line, limits as
   in E: the whole path from the drawing to the life must stay on the safe side of measured parts with a notch.
P  Thick tube, inside pressure on and off. Lame: hoop p (b^2 + a^2) / (b^2 - a^2), radial -p at the bore (Q. A. Jawad,
   University of Basrah, Mechanics of Materials, chapter ten, faculty.uobasrah.edu.iq/uploads/teaching/1632208077.pdf,
   pp. 77 - 85); b = 2 a: von Mises 7/3 p. Two meshes; 2 % on the finer one, smaller than on the coarser one.
G  A hanging bar under its own (hugely enlarged) weight, switched on and off: rho g L at the top, 1 % on the life
   (the displacement is a square law, which 10-node elements hold exactly).
C  A bar clamped at one end, three meshes: the program names the clamp as the weakest spot and the life away from it.
   Away from it the stress stays within 2 % of force / area and the life within 1.5 times the hand value on every mesh,
   whatever the clamp does. Reason: the program's own tolerances for stress and life; half a width from a clamp a rest
   of its disturbance is still there. C2: the same bar bent by a force across its tip, on every solver: 2 % of
   6 F (L - z) / b^3 at the place the program names.
A  Two halves joined by a bonded connection: the same life as one bar, 1 %.
D  A design study over the load: lives within 1 % of the hand values; a study without a load is refused by it and by
   every solver; so is a composite.
"""
import json
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, stress, fatigue  # noqa: E402

OUT = os.path.join(HERE, "_out", "fatigue_ref")
KSI = 6.894757
DATA = json.load(open(os.path.join(HERE, "data", "fatigue_lives.json"), encoding="utf-8"))
METHODS = ("goodman", "gerber", "soderberg", "swt", "none")
ok = True


def check(tag, good, text, known=""):
    """known: why a benchmark fails that nobody can repair. It stays a FAIL in the print-out, with its numbers, but does
    not hide a new failure behind it (run_all.py passes lines with "known open item")."""
    global ok
    ok &= bool(good) or bool(known)
    print(f"{tag} {text}  {'PASS' if good else 'FAIL'}{f' (known open item: {known})' if known and not good else ''}",
          flush=True)
    return bool(good)


def attempt(tag, fn):
    """A case of its own: an error (an older program without the function) is its FAIL, and the others still run."""
    try:
        fn()
    except Exception as e:  # noqa: BLE001
        check(tag, False, f"{type(e).__name__}: {str(e).splitlines()[-1][:200] if str(e) else ''}")


def line(n1, s1, n2, s2, uts, sy=0.0, endurance=False, small="elementary"):
    return {"N1": n1, "S1": s1, "N2": n2, "S2": s2, "endurance": endurance, "Sut": uts, "Sy": sy, "small": small}


def life(curve, s, R=-1.0, method="goodman", history=None, **kw):
    return float(fatigue.evaluate(np.array([float(s)]), curve, R, history, method, **kw)[0][0])


def times(real, computed):
    """Measured / computed life; a computed life of zero (steady stress above the strength) is outlived by all."""
    return real / computed if computed > 0 else math.inf


def spread(tag, ratios, show=False, known=""):
    """The rule of M and H for measured / computed lives; show: print only."""
    r = np.array(ratios)
    mid, part = float(np.median(r)), float(np.mean(r >= 1 / 3))
    good = mid >= 1.0 and part >= 0.9
    text = (f"{len(r)} lives, median measured / computed {mid:.2f}, {part * 100:.0f} % last at least a third of it, "
            f"shortest {r.min():.2f}")
    if show:
        print(f"   {tag} {text}  ({'safe side' if good else 'NOT on the safe side'})")
        return good
    return check(tag, good, text, known)


# ------------------------------------------------------------------ E: the estimate
NAMES = {"steel": ("Bench steel", "Steel"), "stainless": ("Stainless steel", "Stainless"),
         "cast_steel": ("Cast steel", "Steel"), "aluminium": ("Aluminium alloy", "Aluminium Alloys"),
         "copper": ("Copper alloy", "Copper Alloys"), "nickel": ("Nickel alloy", "Other Alloys"),
         "titanium": ("Titanium alloy", "Titanium Alloys"), "ductile_iron": ("Ductile iron", "Iron"),
         "grey_iron": ("Grey cast iron", "Iron"), "magnesium": ("Magnesium alloy", "Other Alloys")}
CAST = {"0030": (496, 208), "0050A": (787, 231), "C-Mn": (583, 214), "Mn-Mo": (702, 276), "8630": (1144, 370)}


def metal(fam, uts):
    return {"name": NAMES[fam][0], "category": NAMES[fam][1], "uts_mpa": uts, "yield_mpa": 0.6 * uts}


def estimate(fam, uts):
    """The program's own estimate for a polished bar; None: it refuses this metal."""
    mat = metal(fam, uts)
    try:
        return fatigue.default_curve(mat, "polished")
    except TypeError:                                       # the program before 2026-12-25
        return fatigue.default_curve(mat)
    except ValueError:
        return None


def textbook(fam, uts):
    steel = fam not in ("aluminium", "copper", "nickel", "magnesium")
    return line(1e3, 0.9 * uts, 1e6, min(0.5 * uts, 700.0) if steel else 0.35 * uts, uts, endurance=steel)


def against(sets, life_of):
    """[(family, set, measured / computed life)]; a bar that was stopped before the computed life says nothing.
    life_of(set): the function amplitude -> computed life, or None when the program has no estimate for this metal."""
    out, refused = [], set()
    for s in sets:
        f = life_of(s)
        if f is None:
            refused.add(s["family"])
            continue
        for S, N, stopped in s["lives"]:
            n = f(S)
            if not stopped or n <= N:
                out.append((s["family"], s["name"], N / n))
    return out, refused


def on(curve_of):
    def life_of(s):
        c = curve_of(s["family"], s["uts"])
        return None if c is None else lambda S: life(c, S)
    return life_of


def judge(tag, rows, refused, show=True):
    r = np.array([x[2] for x in rows])
    fams = sorted({x[0] for x in rows})
    by = {f: np.array([x[2] for x in rows if x[0] == f]) for f in fams}
    for f in fams if show else ():
        print(f"   {tag} {f:13s} {len(by[f]):4d} lives, {np.mean(by[f] >= 1) * 100:5.1f} % not shorter than the line, "
              f"median {np.median(by[f]):8.3g} times as long, shortest {by[f].min():.3g}")
    good = (np.mean(r >= 1) >= 0.975 and r.min() >= 0.1 and
            all(np.mean(v >= 1) >= 0.95 for v in by.values() if len(v) >= 10))
    return good, (f"{len(r)} lives, {np.mean(r >= 1) * 100:.2f} % not shorter than the line, {int(np.sum(r < 1))} "
                  f"shorter, the worst {1 / r.min():.3g} times; median {np.median(r):.3g} times as long"
                  + (f"; no estimate for {', '.join(sorted(refused))}" if refused else ""))


def case_E():
    for tag, part, what in (("E1", "design", "the lives it was chosen on"), ("E2", "held back", "lives held back")):
        good, text = judge(tag, *against([s for s in DATA["sets"] if s["part"] == part], on(estimate)))
        check(tag, good, f"the program's estimate, {what}: {text}")
    good, text = judge("E3", *against(DATA["sets"], on(textbook)))
    check("E3", not good, f"the textbook line (0.9 and 0.5 or 0.35 x S_ut) must miss the limit: {text}")
    out = []
    for name, (uts, s5) in CAST.items():
        c = estimate("cast_steel", uts)
        A, b = fatigue.basquin(c)
        s = c["S2"] if c["endurance"] and A * 5e5 ** b < c["S2"] else A * 5e5 ** b
        out.append((name, s, s5))
    check("E4", all(s <= m for _n, s, m in out), "cast steels at 500,000 cycles, estimate / measured (MPa): "
          + ", ".join(f"{n} {s:.0f} / {m}" for n, s, m in out))
    case_E5()
    # how far identical bars at the same load are apart: the reason for the program's LIFE_FACTOR of 1.5
    pairs, tops = [], []
    for s in DATA["sets"]:
        groups = {}
        for S, N, stopped in s["lives"]:
            if not stopped:
                groups.setdefault(S, []).append(N)
        for g in groups.values():
            tops += [max(g) / min(g)] if len(g) > 1 else []
            pairs += [max(a, b) / min(a, b) for i, a in enumerate(g) for b in g[i + 1:]]
    print(f"   E  identical bars at the same load: {len(tops)} groups, {len(pairs)} pairs, "
          f"{np.mean(np.array(pairs) > 1.5) * 100:.0f} % of the pairs differ by more than 1.5 times")


def case_E5():
    other = ("Plastics", "Ceramic/Glass", "Silicons", "Other Non-metals")
    got, refused, wrong, high = 0, [], [], []
    for m in materials.LIBRARY.values():
        d = m.to_dict()
        if d["category"].startswith("Custom"):
            continue
        try:
            c = fatigue.default_curve(d)
        except ValueError:
            refused.append(d["name"])
            continue
        got += 1
        if d["category"] in other:
            wrong.append(d["name"])
        if c["endurance"] or c["S2"] > 0.3 * d["uts_mpa"] * (1 + 1e-9):
            high.append(d["name"])
    check("E5", not wrong and not high and got > 0, f"library: {got} metals with an estimate, {len(refused)} "
                                                    f"materials refused, non-metals with an estimate: {len(wrong)} "
                                                    f"{wrong[:3]}, estimates above 0.3 S_ut or with an unlimited "
                                                    f"life: {len(high)} {high[:3]}")


# ------------------------------------------------------------------ M: steady stress
def named_unsafe(method, R):
    """Does the program say under the result that this method is not on the safe side here?"""
    st = model.StructStudy(type="fatigue", material=STEEL, load_ratio=R, fat_method=method)
    fn = getattr(fatigue, "method_note", None)
    return bool(fn and fn(st))


def case_M():
    D = DATA["mean_stress"]
    safe = {m: True for m in METHODS}
    every = {m: [] for m in METHODS}
    for sh in D["sheets"]:
        t = [x for x in sh["tests"] if x[0] == -1.0 and x[3] == ""]
        p = np.polyfit(np.log10([x[1] for x in t]), np.log10([x[2] for x in t]), 1)
        s = [10 ** ((math.log10(n) - p[1]) / p[0]) * KSI for n in (1e4, 1e6)]
        c = line(1e4, s[0], 1e6, s[1], sh["uts"] * KSI, sh["yield"] * KSI)
        print(f"   M  {sh['name']}: line through {len(t)} lives at R = -1: {s[0]:.1f} MPa at 1e4, {s[1]:.1f} at 1e6")
        for m in METHODS:
            r = []
            for R, S, N, rem in sh["tests"]:
                if R > -1.0 and rem in ("", "run"):
                    n = life(c, S * KSI, R, m)
                    if rem == "" or n <= N:
                        r.append(times(N, n))
            every[m] += r
            safe[m] &= spread(f"M  {sh['name']:8s} {m:9s}", r, show=True)
    for m in METHODS:
        note = named_unsafe(m, 0.0)
        side = "on the safe side for all three sheets" if safe[m] else "NOT on the safe side"
        check("M1", safe[m] or note, f"{m}: {side}{', the program says so' if note else ''}; all sheets: median "
              f"{np.median(every[m]):.2f}, {np.mean(np.array(every[m]) >= 1 / 3) * 100:.0f} % last at least a third")
    F = DATA["bending_torsion"]
    psi = KSI / 1000.0
    base = F["bending"][0][2]
    c = line(1e5, base[1] * psi, 1e6, base[2] * psi, F["uts"] * psi, 69900 * psi)
    for m in METHODS:
        r = []
        for mean, _corr, amp in F["bending"][1:]:
            for i in (1, 2):
                r.append(life(c, (mean + amp[i]) * psi, (mean - amp[i]) / (mean + amp[i]), m) / F["cycles"][i])
        good, note = max(r) <= 1.5, named_unsafe(m, 0.0)
        side = "" if good else " (too long, the program says so)" if note else " (too long)"
        check("M2", good or note, f"{m}: 76S-T61 in bending with a steady stress of 12 to 65 ksi: computed / real life "
              f"{min(r):.2g} to {max(r):.2g}{side}")


# ------------------------------------------------------------------ B: mixed cycles
def default_dsum():
    return {"dsum": model.StructStudy(type="fatigue").fat_dsum}


def case_B():
    kw = {}
    try:
        kw = default_dsum()
    except AttributeError:                                  # the program before 2026-12-25: always 1
        pass
    G = DATA["two_levels"]["groups"]
    one, dflt = [], []
    for g, nh, nl, sh, sl, Nh, Nl, dhl, dlh in G:
        c = line(Nh, sh * KSI, Nl, sl * KSI, 82.5 * KSI)
        hist = [1.0, -1.0] * nh + [sl / sh, -sl / sh] * nl
        blocks = life(c, sh * KSI, -1.0, "goodman", hist)
        assert abs(blocks * (nh / Nh + nl / Nl) - 1) < 1e-6, (g, blocks)
        d = life(c, sh * KSI, -1.0, "goodman", hist, **kw)
        for D in (dhl, dlh):
            real = D / (nh / Nh + nl / Nl)
            one.append(real / blocks)
            dflt.append(real / d)
    check("B1", min(dflt) >= 1.0, f"blocks of two levels, default setting ({kw or 'Miner sum 1'}): {len(dflt)} "
                                  f"averages, measured / computed life {min(dflt):.2f} to {max(dflt):.2f}")
    check("B1", 0.5 <= min(one) and max(one) <= 2.0, f"the same with a sum of 1: {min(one):.2f} to {max(one):.2f}, "
                                                     f"median {np.median(one):.2f}, {np.sum(np.array(one) < 1)} of "
                                                     f"{len(one)} shorter than computed")
    O = DATA["overloads"]
    s = next(x for x in DATA["sets"] if x["name"] == "sae1045_203BHN_CA_Bonnen-Chern")
    broke = np.array([(S, N) for S, N, stopped in s["lives"] if not stopped])
    lim = max(S for S, N, stopped in s["lives"] if stopped)
    p = np.polyfit(np.log10(broke[:, 0]), np.log10(broke[:, 1]), 1)
    s1, n2 = 10 ** ((4 - p[1]) / p[0]), 10 ** (p[0] * math.log10(lim) + p[1])
    print(f"   B2 SAE 1045: line through {len(broke)} lives, {s1:.0f} MPa at 1e4 cycles, slope {-p[0]:.1f}; "
          f"endurance limit {lim:.0f} MPa (highest amplitude that did not break) at {n2:.3g} cycles")
    res = {k: [] for k in ("elementary", "haibach", "original")}
    dres = []
    for blocks, n, a, mean, A, Mean, _alone in O["tests"]:
        if a <= 0:
            continue                                        # (stresses of the small cycles not recorded)
        top = (A + Mean) * KSI
        hist = [1.0, (Mean - A) * KSI / top] + [(mean + a) * KSI / top, (mean - a) * KSI / top] * n
        lives = {k: life(line(1e4, s1, n2, lim, O["uts"] * KSI, O["yield"] * KSI, True, k), top, -1.0, "goodman", hist)
                 for k in res}
        for k in res:
            res[k].append(blocks / lives[k])
        c = line(1e4, s1, n2, lim, O["uts"] * KSI, O["yield"] * KSI, True)
        dres.append(blocks / life(c, top, -1.0, "goodman", hist, **kw))
        print(f"   B2 {n:6d} small cycles of {a:4.1f} ksi (mean {mean:5.1f}) after each of {A:.1f} ksi: broke after "
              f"{blocks:7.1f} blocks; computed (sum 1) " + ", ".join(f"{k} {v:.0f}" for k, v in lives.items()))
    check("B2", min(dres) >= 1.0, f"small cycles after large ones, default setting: {len(dres)} tests, measured / "
                                  f"computed life {min(dres):.2f} to {max(dres):.3g}")
    for k, v in res.items():
        print(f"   B2 {k:10s} with a sum of 1: measured / computed {min(v):.2f} to {max(v):.3g}, "
              f"{np.sum(np.array(v) < 1)} of {len(v)} shorter than computed")
    if min(res["original"]) < 1 / 1.5:
        words = getattr(fatigue, "SMALL", {}).get("original", "nothing")
        check("B2", "too long" in words, "the original rule gives lives up to "
              f"{1 / min(res['original']):.1f} times too long: the panel says '{words}'")
    attempt("B3", case_B3)
    attempt("B4", case_B4)


def case_B4():
    """0 .. 0.01 times a load that would give 20,000 MPa: amplitude and mean x = 0.005 s each, x / (1 - x / 500) = 250."""
    st = points(model.StructStudy(type="fatigue", material=dict(STEEL), cycles=1e6, fat_history=[0.0, 0.01]), *LIMIT)
    got, hand = float(fatigue.study_safety(np.array([2e4]), st)[0]), 250 / 1.5 / 0.005 / 2e4
    check("B4", abs(got / hand - 1) < 1e-6, f"small multiples of a large load: factor of safety {got:.6g} (hand {hand:.6g})")


def case_B3():
    import pandas as pd
    from pylife.materiallaws import WoehlerCurve
    c = line(1e3, 450.0, 1e6, 250.0, 500.0, endurance=True)
    _A, b = fatigue.basquin(c)
    w = WoehlerCurve(pd.Series({"SD": 250.0, "ND": 1e6, "k_1": -1 / b}))
    s, worst = np.array([80.0, 150.0, 220.0, 249.0, 260.0, 400.0]), 0.0
    for name, other in (("elementary", w.miner_elementary()), ("haibach", w.miner_haibach()), ("original", w)):
        ours = fatigue._rate(s, c, name)
        theirs = 1.0 / np.asarray(other.cycles(s, failure_probability=0.5), float)
        some = theirs > 0                                   # (no damage at all: ours must be zero too)
        worst = max(worst, float(np.max(np.where(some, np.abs(ours / np.where(some, theirs, 1.0) - 1), ours))))
    check("B3", worst < 1e-9, f"damage of one cycle, three rules below the endurance limit, and pyLife: {worst:.1e}")


# ------------------------------------------------------------------ solver cases
STEEL = materials.Material("bench steel", 7850, 200.0, 0.3, 300, 500, 0.1, 0.3, "Steel").to_dict()
B_ = math.log10(250 / 450) / 3
A_ = 450 / 1e3 ** B_


def points(st, n1, s1, n2, s2, endurance):
    """The user's own S-N points, as the panel stores them."""
    st.sn_custom = {"N1": n1, "S1": s1, "N2": n2, "S2": s2, "endurance": endurance, "material": st.material["name"],
                    "uts": st.material["uts_mpa"]}
    return st


def solve(st, m, tag, names=None):
    """Every solver that takes the study, one by one, as the window runs them."""
    out = []
    for n in names or solvers.available_for(st):
        r = solvers.run(n, st, m, os.path.join(OUT, tag, n.replace(" ", "_")))
        if r.vm is None:                                    # (before 2026-12-25 the window filled it)
            _, r.vm = stress.nodal_stress(m.nodes, m.tets, r.disp, st.material["E"] * 1000.0, st.material["nu"])
        out.append(r)
    return out


def result(st, r, key="minimum life"):
    return next(float(v) for k, v in model.key_outputs(st, r).items() if k.startswith(key))


def bar(tag, h=5.0, size=(10.0, 10.0, 100.0)):
    x, y, z = size
    geo = {"kind": "box", "path": "", "dims": {"x": x, "y": y, "z": z}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", h, 0.5, os.path.join(OUT, tag))
    f = m.find_face
    faces = {"root": f([0, 0, 0]), "tip": f([0, 0, z]), "x0": f([-x / 2, 0, z / 2]), "x1": f([x / 2, 0, z / 2]),
             "y0": f([0, -y / 2, z / 2]), "y1": f([0, y / 2, z / 2])}
    return m, faces


def rollers(fc, root="root"):
    return [model.Fixture("fix_z", [fc[root]]), model.Fixture("fix_x", [fc["x0"]]), model.Fixture("fix_y", [fc["y0"]])]


LIMIT, FALLING = (1e3, 450.0, 1e6, 250.0, True), (1e4, 300.0, 1e6, 200.0, False)     # the S-N points used by hand
SLOPE = 2 / math.log10(1.5)                                          # of the falling line: N = 1e6 (200 / S)^SLOPE


def pulled(fc, force, R, pts, **kw):
    """The bar pulled at its tip by a force (N); between rollers unless other fixtures are given."""
    kw.setdefault("fixtures", rollers(fc))
    return points(model.StructStudy(type="fatigue", material=dict(STEEL), load_ratio=R,
                                    loads=[model.Load("force", [fc["tip"]], force, [0, 0, 1])], **kw), *pts)


def listed(d, form=".6g"):
    return ", ".join(f"{k} {v:{form}}" for k, v in d.items())


def hand_sar(method, s, R):
    """Equivalent amplitude by hand for a bar pulled by s and by R s; the pulling side of the load counts."""
    if R < -1:
        s, R = -R * s, 1 / R
    a, m = s * (1 - R) / 2, s * (1 + R) / 2
    return {"goodman": a / (1 - m / 500), "gerber": a / (1 - (m / 500) ** 2), "soderberg": a / (1 - m / 300),
            "swt": math.sqrt((a + m) * a), "none": a}[method]


def hand_life(sar):
    return math.inf if sar <= 250.0 else (sar / A_) ** (1 / B_)


def same(got, want, tol):
    return got >= fatigue.INFINITE if math.isinf(want) else abs(got - want) <= tol * want


def case_S():
    m, fc = bar("bar")
    st = pulled(fc, 11000.0, -3.0, LIMIT)
    st.fat_dsum = 1.0
    rs = solve(st, m, "S")
    check("S0", len(rs) >= 2, f"{len(rs)} solvers: {', '.join(r.solver for r in rs)}")
    lives = {r.solver: result(st, r) for r in rs}
    want = hand_life(hand_sar("goodman", 110.0, -3.0))
    check("S1", all(same(v, want, 0.01) for v in lives.values()), "110 MPa, R = -3, Goodman: hand "
          f"{want:.6g} cycles; " + listed(lives))
    for r in rs:
        full, bad, n = r.vm, [], 0
        for s, R in ((110.0, -3.0), (330.0, -1 / 3), (270.0, -0.5), (249.0, -1.0), (251.0, -1.0), (300.0, 0.0),
                     (430.0, 0.5)):
            for method in METHODS:
                if method == "soderberg" and s * (1 + R) / 2 >= 300:
                    continue                                # (its steady part alone passes the yield strength)
                st.load_ratio, st.fat_method = R, method
                r.vm = full * s / 110.0                     # (linear: the solution of the same study at another load)
                want, got = hand_life(hand_sar(method, s, R)), result(st, r)
                fos, n = result(st, r, "smallest factor"), n + 1
                sar1 = hand_sar(method, s * fos, R) if fos < 1e6 else 250.0
                torn = 500.0 / (s * (1 + R) / 2) if s * (1 + R) > 0 else math.inf
                right = abs(sar1 - 250.0) <= 0.01 * 250.0       # the endurance limit, or before it the steady part of the
                if fos < 1e6 and abs(fos / torn - 1) <= 0.01:   # load reaches the tensile strength (500 MPa)
                    right = sar1 <= 250.0 * 1.01
                if not same(got, want, 0.01) or not right:
                    bad.append(f"{method} {s:g} MPa R {R:.3g}: {got:.5g}, hand {want:.5g}, factor {fos:.4g}")
        r.vm = full
        check("S2", not bad, f"{r.solver}: {n} load cycles and methods, life and factor of safety by hand"
              + (f": WRONG {bad[:3]} ({len(bad)})" if bad else ""))
    st.load_ratio, st.fat_method = -1.0, "goodman"
    st.fat_history = [1.0, -3.0]
    want = hand_life(hand_sar("goodman", 110.0, -3.0))
    lives = {r.solver: result(st, r) for r in rs}
    check("S3", all(same(v, want, 0.01) for v in lives.values()), f"the same cycle as history '1 -3': {listed(lives)}")
    # per block one cycle 1 .. -3 and one 0 .. -2.9: the second lies below the limit, but beside a larger one it counts
    st.fat_history = [1.0, -3.0, 0.0, -2.9]
    dmg = 1 / want + (hand_sar("goodman", 2.9 * 110.0, 0.0) / A_) ** (-1 / B_)
    lives = {r.solver: result(st, r) for r in rs}
    check("S4", all(same(v, 1 / dmg, 0.01) for v in lives.values()),
          f"history with a compressive swing: hand {1 / dmg:.6g} blocks; {listed(lives)}")
    st.fat_history = []
    points(st, *FALLING)                                             # own points, limit off and on
    bad = []
    for s, lim, want in ((250.0, False, 1e6 * (200 / 250) ** SLOPE), (180.0, False, 1e6 * (200 / 180) ** SLOPE),
                         (180.0, True, math.inf), (201.0, True, 1e6 * (200 / 201) ** SLOPE)):
        st.sn_custom["endurance"] = lim
        for r in rs:
            full = r.vm
            r.vm = full * s / 110.0
            got = result(st, r)
            r.vm = full
            if not same(got, want, 0.01):
                bad.append(f"{r.solver} {s:g} MPa: {got:.5g}, hand {want:.5g}")
    check("S5", not bad, "own points 300 MPa / 1e4, 200 MPa / 1e6, endurance limit off and on, four stresses, "
          f"{len(rs)} solvers" + (f": WRONG {bad[:3]}" if bad else ""))
    case_S_ends(st, rs)
    attempt("S7", lambda: case_S_measured(st, rs))


def case_S_ends(st, rs):
    """Displacement and reaction of the bar of S: the exact field is linear."""
    e = 110.0 / 200000.0
    want = {"max displacement (mm)": math.sqrt((100 * e) ** 2 + 2 * (0.3 * e * 10) ** 2), "reaction force (N)": 11000.0}
    for key, hand in want.items():
        got = {r.solver: result(st, r, key) for r in rs}
        check("S6", all(same(v, hand, 1e-3) for v in got.values()), f"{key}: hand {hand:.6g}; {listed(got)}")


def case_S_measured(st, rs):
    held = [s for s in DATA["sets"] if s["part"] == "held back"]
    st = model.StructStudy(type="fatigue", load_ratio=-1.0, loads=st.loads)
    st.fat_surface = "polished"
    for r in rs:
        def life_of(s, stress=r.vm / 110.0):
            st.material = dict(STEEL, **metal(s["family"], s["uts"]))
            if estimate(s["family"], s["uts"]) is None:
                return None
            c = fatigue.study_curve(st)
            if hasattr(fatigue, "study_life"):
                return lambda S: float(np.min(fatigue.study_life(stress * S, st)[0]))
            return lambda S: float(np.min(fatigue.life(stress * S, -1.0, c)[0]))
        good, text = judge("S7", *against(held, life_of), show=False)
        check("S7", good, f"{r.solver}: the held-back laboratory bars, stress from the solver: {text}")


def case_V():
    m, fc = bar("bar")
    st = pulled(fc, 25000.0, -1.0, LIMIT)
    rs = solve(st, m, "V")
    top = [float(r.vm.max()) for r in rs]
    st.sn_custom["S2"] = 0.5 * (min(top) + max(top))
    status, names, rows, worst = solvers.verdict(st, rs)
    lives = [v for k, vals, _sp in rows if k.startswith("minimum life") for v in vals]
    text = getattr(fatigue, "banner", lambda *a: "")(st, status, rows, worst, "2 %", len(names)) or ""
    check("V1", max(top) > min(top) and status == "partial" and "LIFE NOT" in text, f"peak stresses {min(top):.6f} "
                                                                                    f"to {max(top):.6f} MPa, "
                                                                                    "endurance limit between them, "
                                                                                    "lives "
                                                                                    f"{[f'{v:.3g}' for v in lives]}: "
                                                                                    f"verdict '{status}', {text}")
    st.sn_custom["S2"] = 249.0
    status = solvers.verdict(st, rs)[0]
    check("V2", status == "verified", f"the limit 1 MPa lower: '{status}'")


def case_T():
    F = DATA["bending_torsion"]
    psi = KSI / 1000.0
    base = F["bending"][0][2]
    m, fc = bar("cube", 5.0, (10.0, 10.0, 10.0))
    mat = materials.Material("76S-T61", 2790, 69.6, 0.33, 482, 518, 0.1, 0.0, "Aluminium Alloys").to_dict()
    worst_s, ratios, strength = {}, {}, []
    for tau_over, bend, tors in F["combined"]:
        s, t = bend[2] * psi, tors[2] * psi                 # the strengths at 1 million cycles
        q = math.hypot(s / 2, t)
        s1, s2 = s / 2 + q, s / 2 - q                       # their principal stresses
        st = model.StructStudy(type="fatigue", material=dict(mat), load_ratio=-1.0, fixtures=rollers(fc),
                               loads=[model.Load("pressure", [fc["x1"]], -s1), model.Load("pressure", [fc["y1"]], -s2)])
        points(st, 1e5, base[1] * psi, 1e6, base[2] * psi, False)
        want = math.sqrt(s * s + 3 * t * t)
        for r in solve(st, m, f"T{tau_over}"):
            e = max(abs(float(r.vm.max()) / want - 1), abs(float(r.vm.min()) / want - 1))
            worst_s[r.solver] = max(worst_s.get(r.solver, 0.0), e)
            full = r.vm
            for i in (1, 2):
                r.vm = full * math.sqrt(bend[i] ** 2 + 3 * tors[i] ** 2) * psi / want
                ratios.setdefault(r.solver, []).append(result(st, r) / F["cycles"][i])
            r.vm = full
        strength += [math.sqrt(bend[i] ** 2 + 3 * tors[i] ** 2) / base[i] - 1 for i in range(5) if bend[i] is not None]
    for n, e in worst_s.items():
        r = ratios[n]
        check("T1", e < 1e-3, f"{n}: von Mises stress of {len(F['combined'])} states, largest error {e * 100:.1e} %")
        check("T2", max(r) <= 1.5, f"{n}: bending, torsion and mixtures at the measured strength: computed / real life "
              f"{min(r):.2f} to {max(r):.2f} at 100,000 and 1 million cycles")
    iron = materials.Material("Grey cast iron", 7200, 110.0, 0.26, 0, 250, 0.1, 0.0, "Iron").to_dict()
    pulls = [model.Load("pressure", [fc["x1"]], -100.0), model.Load("pressure", [fc["y1"]], -50.0)]
    st = model.StructStudy(type="fatigue", material=iron, load_ratio=-1.0, fixtures=rollers(fc), loads=pulls)
    got = {r.solver: float(r.vm.max()) for r in solve(st, m, "T3")}
    check("T3", len(got) >= 2 and all(abs(v / 100.0 - 1) < 1e-3 for v in got.values()),
          f"grey cast iron pulled by 100 and 50 MPa, the stress that counts: {listed(got, '.3f')} MPa")
    check("T0", len(worst_s) >= 2, f"{len(worst_s)} solvers; von Mises against the measured strengths at 30,000 to "
                                   f"100 million cycles: {min(strength) * 100:+.1f} to {max(strength) * 100:+.1f} % "
                                   "(above 0 = safe side)")


def step(path, what, *dim):
    """Quarter models with true symmetry planes, written as a STEP file: half the thickness of a sheet with a hole
    (half width, half length, half thickness, hole radius), or a tube (inner, outer radius, length)."""
    import gmsh
    os.makedirs(os.path.dirname(path), exist_ok=True)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    if what == "sheet":
        w, l, t, r = dim
        occ.cut([(3, occ.addBox(0, 0, 0, w, t, l))], [(3, occ.addCylinder(0, -1, 0, 0, t + 2, 0, r))])
    else:
        a, b, h = dim
        tube, _ = occ.cut([(3, occ.addCylinder(0, 0, 0, 0, 0, h, b))], [(3, occ.addCylinder(0, 0, -1, 0, 0, h + 2, a))])
        occ.intersect(tube, [(3, occ.addBox(0, 0, 0, 2 * b, 2 * b, h))])
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()
    return {"kind": "file", "path": path, "dims": {}, "scale_to_mm": 1.0}


W, T_, L2 = 101.6, 2.3114, 127.0                                      # 4 in x 0.091 in, half length 5 in
MESHES = (16, 32, 64)                                                # elements per full circle


def sheet(d, alloy):
    """(geometry, study, Kt x net stress): 10 ksi on the net section, R = -1, S-N points of the smooth sheet."""
    H = DATA["sheets_with_hole"]
    r = d * 25.4 / 2
    geo = step(os.path.join(OUT, f"sheet{d:g}", "sheet.step"), "sheet", W / 2, L2, T_ / 2, r)
    f = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, f"sheet{d:g}", "tess")).find_face
    mat = materials.Material(alloy, 2780, 72.4, 0.33, H["yield"][alloy] * KSI, H["uts"][alloy] * KSI, 0.1, 0.0,
                             "Aluminium Alloys").to_dict()
    net = 10.0 * KSI
    st = model.StructStudy(type="fatigue", material=mat, load_ratio=-1.0,
                           fixtures=[model.Fixture("fix_x", [f([0, T_ / 4, (r + L2) / 2])]),
                                     model.Fixture("fix_z", [f([(r + W / 2) / 2, T_ / 4, 0])]),
                                     model.Fixture("fix_y", [f([W / 4, 0, L2 / 2 + r / 2])])],
                           loads=[model.Load("force", [f([W / 4, T_ / 4, L2])], net * (W / 2 - r) * T_ / 2, [0, 0, 1])])
    u = H["unnotched"]
    points(st, 1e4, u["R-1"][0] * KSI, 1e6, u["R-1"][2] * KSI, False)
    x = d * 25.4 / W
    return geo, st, (3.00 - 3.14 * x + 3.67 * x ** 2 - 1.53 * x ** 3) * net


def case_H():
    H = DATA["sheets_with_hole"]
    solved = {}
    for d, meshes in ((1.0, MESHES), (2.0, MESHES[1:])):
        geo, st, want = sheet(d, "2024-T3")
        err, spots = {}, []
        for c in meshes:
            m = mesher.run_mesher(geo, "mesh2", 8.0, 0.05, os.path.join(OUT, f"sheet{d:g}", f"mesh{c}"), curvature=c)
            rs = solve(st, m, f"sheet{d:g}_{c}")
            for r in rs:
                err.setdefault(r.solver, []).append(float(r.vm.max()) / want - 1)
            solved[d] = (st, rs)
            if hasattr(fatigue, "weak_spot"):
                w = fatigue.weak_spot(st, m, rs)
                spots.append((c, w["error"], want / w["stress"] - 1, w["clamped"]))
            print(f"   H  hole {d:g} in, {c} elements per circle, {len(m.nodes):,} nodes: " +
                  ", ".join(f"{r.solver} {float(r.vm.max()):.2f} MPa" for r in rs) + f" (Kt x net stress {want:.2f})")
        check("H0", len(err) >= 2, f"hole {d:g} in: {len(err)} solvers")
        for n, e in err.items():
            settles = len(e) < 3 or abs(e[2] - e[1]) < abs(e[1] - e[0])
            check("H1", len(e) == len(meshes) and abs(e[-1]) <= 0.03 and settles,
                  f"{n}: hole {d:g} in, peak stress against Kt: " + ", ".join(f"{x * 100:+.2f} %" for x in e))
        bad = [s for s in spots if (s[2] > 0.05 if s[1] <= 0.05 else s[2] > s[1]) or s[3]]
        check("H2", spots and not bad, "the remark on the mesh (elements per circle, disagreement of the elements, "
              "missing stress): " + ", ".join(f"{c}: {e * 100:.1f} %, {x * 100:+.1f} %" for c, e, x, _k in spots))
    every = {}
    for q in H["sets"]:
        st, rs = solved[q["d"]]
        a = q["alloy"]
        st.material = dict(st.material, name=a, uts_mpa=H["uts"][a] * KSI, yield_mpa=H["yield"][a] * KSI)
        own = dict(st.sn_custom, material=a, uts=st.material["uts_mpa"])
        for r in rs:
            for R in (-1.0, 0.0):
                st.load_ratio, st.sn_custom = R, own
                ratios = sheet_lives(st, r, q)
                # of four equal sheets at 10 ksi two broke after 0.33 and 0.71 million cycles, two not in 100 million
                known = "equal sheets of 7075-T6 differ by more than 300 times, no average line bounds them; H6 does" \
                    if (a, R, sum(x < 1 / 3 for x in ratios), len(ratios)) == ("7075-T6", -1.0, 2, 13) else ""
                spread(f"H1 {r.solver}: {a}, hole {q['d']:g} in, R = {R:g}:", ratios, known=known)
                st.sn_custom, st.fat_surface = {}, "polished"
                every.setdefault(r.solver, []).append(np.array(sheet_lives(st, r, q)))
            st.sn_custom = own
    for n, sets in every.items():
        x = np.concatenate(sets)
        check("H6", np.mean(x >= 1) >= 0.975 and x.min() >= 0.1 and all(np.mean(v >= 1) >= 0.95 for v in sets),
              f"{n}: the program's own estimate on all sheets with a hole: {len(x)} lives, "
              f"{np.mean(x >= 1) * 100:.1f} % not shorter than computed, shortest {x.min():.2f}, median "
              f"{np.median(x):.0f} times as long")
    attempt("H3", case_H3)
    attempt("H4", case_H4)
    attempt("H5", case_H5)


def sheet_lives(st, r, q):
    """Measured / computed lives of one set of sheets at the study's load ratio (stress: r at 10 ksi, scaled)."""
    full, out = r.vm, []
    for R, S, N, rem in q["tests"]:
        if R == st.load_ratio and rem in ("", "run"):
            r.vm = full * S / 10.0
            n = result(st, r)
            if rem == "" or n <= N:
                out.append(times(N, n))
    r.vm = full
    return out


def case_H3():
    from solverstudio.modules.structural import adapt
    geo, st, want = sheet(1.0, "2024-T3")
    a = adapt.refine(st, geo, os.path.join(OUT, "adaptive"), 8.0, target=0.03, passes=5)
    peaks = [next(v for k, v in h["outputs"].items() if "von Mises" in k) for h in a["history"]]
    errs = [h["error"] for h in a["history"]]
    e = peaks[-1] / want - 1
    check("H3", a["status"] == "reached" and abs(e) <= 0.03 and all(y < x for x, y in zip(errs, errs[1:])),
          f"adaptive refinement ({a['solver']}): estimated error " + ", ".join(f"{x * 100:.1f} %" for x in errs)
          + "; peak stress against Kt " + ", ".join(f"{(p / want - 1) * 100:+.1f} %" for p in peaks))


def case_H4():
    from solverstudio.modules.structural import convergence
    geo, st, want = sheet(1.0, "2024-T3")
    res = convergence.check(st, geo, os.path.join(OUT, "convergence"), 8.0)
    row = next((v, r) for k, v, r in res["rows"] if "von Mises" in k)
    lives = next((v, r) for k, v, r in res["rows"] if k.startswith("minimum life"))
    status, text = convergence.summary(res)
    e, band = want / row[0][-1] - 1, row[1]["gci"]
    check("H4", abs(e) <= max(band, 0.03) and "life" in text, f"convergence check ({res['solver']}): peak "
          f"{', '.join(f'{v:.1f}' for v in row[0])} MPa, band {band * 100:.1f} %, distance to Kt {e * 100:+.1f} %, "
          f"life {', '.join(f'{v:.3g}' for v in lives[0])}; '{status}': {text}")


def case_H5():
    geo, st, want = sheet(1.0, "2024-T3")
    f4 = model.StructStudy(type="static", material=dict(st.material), quadratic=False, fixtures=st.fixtures,
                           loads=st.loads)
    out, k = [], -1 / fatigue.basquin(fatigue.study_curve(st))[1]
    for c in MESHES[1:]:
        m = mesher.run_mesher(geo, "mesh", 8.0, 0.05, os.path.join(OUT, "sheet1", f"draft{c}"), curvature=c)
        r = solve(f4, m, f"draft_{c}", solvers.available_for(f4)[:1])[0]
        _, vm = stress.nodal_stress(m.nodes, m.tets, r.disp, st.material["E"] * 1000.0, 0.33)
        q = float(vm.max()) / want
        out.append(f"{c} per circle: stress {(q - 1) * 100:+.0f} %, life {q ** -k:.1f} times")
    st.quadratic = False
    try:
        solvers.run(solvers.available_for(f4)[0], st, m, os.path.join(OUT, "draft_refused"))
        said = "solved without a word"
    except ValueError as e:
        said = str(e)
    check("H5", "4-node" in said, f"draft elements: {'; '.join(out)}. In a fatigue study: {said}")


def case_P():
    a, b = 10.0, 20.0
    geo = step(os.path.join(OUT, "tube", "tube.step"), "tube", a, b, 6.0)
    f = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "tube", "tess")).find_face
    q = a / math.sqrt(2)
    p = 120.0
    ends = [("fix_z", [15 / math.sqrt(2), 15 / math.sqrt(2), 0]), ("fix_x", [0, 15, 3]), ("fix_y", [15, 0, 3])]
    st = points(model.StructStudy(type="fatigue", material=dict(STEEL), load_ratio=0.0,
                                  fixtures=[model.Fixture(k, [f(x)]) for k, x in ends],
                                  loads=[model.Load("pressure", [f([q, q, 3])], p)]), *FALLING)
    hoop = p * (b * b + a * a) / (b * b - a * a)
    want = math.sqrt(hoop ** 2 + hoop * p + p ** 2)                  # radial -p, no axial stress
    hand = 1e6 * (200 / (want / 2 / (1 - want / 2 / 500))) ** SLOPE
    err, lives, spots = {}, {}, []
    for h, c in ((4.0, 12), (2.0, 32)):
        m = mesher.run_mesher(geo, "mesh2", h, 0.1, os.path.join(OUT, "tube", f"mesh{c}"), curvature=c)
        rs = solve(st, m, f"tube_{c}")
        for r in rs:
            err.setdefault(r.solver, []).append(float(r.vm.max()) / want - 1)
            lives.setdefault(r.solver, []).append(result(st, r) / hand)
        if hasattr(fatigue, "weak_spot"):
            w = fatigue.weak_spot(st, m, rs)
            spots.append((c, w["error"], want / w["stress"] - 1))
    check("P0", len(err) >= 2 and abs(want - 7 / 3 * p) < 1e-9, f"{len(err)} solvers; hand {want:.3f} MPa at the bore")
    for n, e in err.items():
        check("P1", abs(e[-1]) <= 0.02 and abs(e[-1]) < abs(e[0]), f"{n}: stress at the bore " + ", ".join(
            f"{x * 100:+.2f} %" for x in e) + "; life / hand " + ", ".join(f"{x:.3f}" for x in lives[n]))
    bad = [s for s in spots if (s[2] > 0.05 if s[1] <= 0.05 else s[2] > s[1])]
    check("P2", spots and not bad, "the remark on the mesh: " + ", ".join(
        f"{c}: {e * 100:.1f} %, missing {x * 100:+.1f} %" for c, e, x in spots))


def case_G():
    m, fc = bar("bar")
    g = 280e6 / (7850 * 0.1)                                         # m/s^2: 280 MPa at the top of a 100 mm bar
    fixtures = [model.Fixture("roller", [fc[k]]) for k in ("tip", "x0", "y0")]       # (the window's Roller/Slider)
    # (Poisson's ratio 0: a bar under its own weight narrows unevenly, and the held flat end cannot follow. With 0.3 the
    # stress there is 280.833 MPa on all five solvers, right for the part, but not the hand formula's 280)
    st = points(model.StructStudy(type="fatigue", material=dict(STEEL, nu=0.0), load_ratio=0.0, fixtures=fixtures,
                                  loads=[model.Load("gravity", [], g, [0, 0, -1])]), *FALLING)
    hand = 1e6 * (200 / (140 / (1 - 140 / 500))) ** SLOPE
    rs = solve(st, m, "G")
    check("G0", len(rs) >= 2, f"{len(rs)} solvers")
    for r in rs:
        n = result(st, r)
        check("G1", same(n, hand, 0.01), f"{r.solver}: weight on and off, {float(r.vm.max()):.3f} MPa at the top "
                                         f"(rho g L = 280), life {n:.6g} (hand {hand:.6g})")


def case_C():
    out = []
    for h in (5.0, 3.0, 2.0):
        m, fc = bar(f"clamp{h:g}", h)
        st = pulled(fc, 20000.0, -1.0, FALLING, fixtures=[model.Fixture("fixed", [fc["root"]])])
        r = solve(st, m, f"C{h:g}", solvers.available_for(st)[:1])[0]
        w = fatigue.weak_spot(st, m, [r])
        said = [t for warn, t in fatigue.notes(st, m, [r]) if warn]
        out.append((h, w["stress"], w["life"], w.get("far_stress", 0.0), w.get("far_life", 0.0), w["clamped"], said))
    good = all(o[5] and abs(o[3] / 200 - 1) <= 0.02 and 1 / 1.5 <= o[4] / 1e6 <= 1.5 and o[6] and
               "edge of a fixture" in o[6][0] for o in out)
    check("C1", good, "clamped bar at 200 MPa (hand life 1e6): " + "; ".join(
        f"{h:g} mm: {s:.0f} MPa and {n:.3g} cycles at the clamp, {fs:.2f} MPa and {fl:.4g} cycles away from it"
        for h, s, n, fs, fl, _c, _t in out))
    print("   C  said under the result: " + out[-1][6][0])
    attempt("C2", case_C2)


def case_C2():
    F = 1000 / 3                                                     # N: 200 MPa at the clamp by beam theory
    for h in (5.0, 3.0):
        m, fc = bar(f"clamp{h:g}", h)
        st = pulled(fc, F, -1.0, FALLING, fixtures=[model.Fixture("fixed", [fc["root"]])])
        st.loads[0].direction = [0, 1, 0]
        rs, out, good = solve(st, m, f"C2_{h:g}"), [], True
        for r in rs:
            w = fatigue.weak_spot(st, m, [r])
            z, got = w["far_at"][2], w["far_stress"]
            hand = 6 * F * (100 - z) / 1000
            good &= w["clamped"] and abs(got / hand - 1) <= 0.02
            out.append(f"{r.solver} {got:.2f} at z {z:.2f} ({(got / hand - 1) * 100:+.2f} %)")
        check("C2", good and len(rs) >= 2, f"bent bar, elements of {h:g} mm: MPa away from the clamp against "
              f"6 F (L - z) / b^3: {', '.join(out)}")


def case_A():
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0,
           "dims": {"parts": [{"kind": "box", "p0": [0, -5, -5], "size": [50, 10, 10]},
                              {"kind": "box", "p0": [50, -5, -5], "size": [50, 10, 10]}]}}
    t = mesher.run_mesher(dict(geo, fragment=True), "tess", 1.0, 0.3, os.path.join(OUT, "halves", "tess"))
    f = t.find_face
    joint = f([50, 0, 0])
    st = points(model.StructStudy(type="fatigue", material=dict(STEEL), load_ratio=-3.0, fixtures=[
        model.Fixture("fix_x", [f([0, 0, 0])]), model.Fixture("fix_y", [f([25, -5, 0]), f([75, -5, 0])]),
        model.Fixture("fix_z", [f([25, 0, -5]), f([75, 0, -5])])],
        loads=[model.Load("force", [f([100, 0, 0])], 11000.0, [1, 0, 0])],
        connections=[{"face": joint, "a": 1, "b": 2, "type": "bonded"}]), 1e3, 450.0, 1e6, 250.0, True)
    s2, g2 = model.effective_study(st, geo)
    m = mesher.run_mesher(g2, "mesh2", 5.0, 0.5, os.path.join(OUT, "halves", "mesh"))
    want = hand_life(hand_sar("goodman", 110.0, -3.0))
    rs = solve(s2, m, "A")
    lives = {r.solver: result(s2, r) for r in rs}
    check("A1", len(rs) >= 2 and all(same(v, want, 0.01) for v in lives.values()),
          f"two bonded halves, R = -3: hand {want:.6g}; {listed(lives)}")
    st.connections = [dict(st.connections[0], type="contact")]
    try:
        model.effective_study(st, geo)
        said = "nothing"
    except ValueError as e:
        said = str(e)
    check("A2", "Static studies only" in said, f"halves that only touch: {said}")


def case_D():
    from solverstudio.modules import sweep
    from solverstudio.modules.structural import ortho
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    m, fc = bar("bar")
    st = pulled(fc, 11000.0, -3.0, LIMIT, mesh_size=5.0)
    names = solvers.available_for(st)
    rows = sweep.sweep(st, geo, "load:0", [11000.0, 13000.0], os.path.join(OUT, "sweep"), disabled=names[2:])
    for row, s in zip(rows, (110.0, 130.0)):
        want = hand_life(hand_sar("goodman", s, -3.0))
        got = next((v for k, v in row["outputs"].items() if k.startswith("minimum life")), {})
        check("D1", len(got) == min(2, len(names)) and all(same(v, want, 0.01) for v in got.values()),
              f"design study at {s:g} MPa: hand {want:.6g}; {got} {row['error'] or ''}")
    st.loads = []
    rows = sweep.sweep(st, geo, "mesh_size", [5.0], os.path.join(OUT, "sweep0"), disabled=names[1:])
    said = rows[0]["error"] or str(rows[0]["outputs"])
    check("D2", "without a load" in said, f"design study without a load: {said}")
    pull = [model.Load("force", [fc["tip"]], 11000.0, [0, 0, 1])]
    fibres = dict(ortho.PRESETS["CFRP UD (T300/epoxy-like)"], dir1=[0, 0, 1], dir2=[1, 0, 0])
    for what, st.loads, st.ortho, word in (("no load", [], {}, "without a load"),
                                           ("composite", pull, fibres, "for metals")):
        names, said = solvers.available_for(st), []
        for n in names:
            try:
                solvers.run(n, st, m, os.path.join(OUT, "refuse", n.replace(" ", "_")))
                said.append(f"{n}: solved")
            except ValueError as e:
                said.append(str(e) if word in str(e) else f"{n}: {e}")
            except Exception as e:  # noqa: BLE001
                said.append(f"{n}: {type(e).__name__}")
        check("D3", all(word in s for s in said), f"{what}, every solver: {said[0]} ({len(said)})")


CASES = {"E": case_E, "M": case_M, "B": case_B, "S": case_S, "V": case_V, "T": case_T, "H": case_H, "P": case_P,
         "G": case_G, "C": case_C, "A": case_A, "D": case_D}


def main(which=None):
    for k in which or CASES:
        attempt(k, CASES[k])
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main([a for a in sys.argv[1:] if a in CASES] or None))
