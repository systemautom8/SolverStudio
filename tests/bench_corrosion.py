"""Corrosion over the years against the standards' own printed numbers (request 2026-12-10, item 25 "ageing:
corrosion timelines with sourced rates"; docs/research_failure_creep_corrosion.md section 3). Extended 2026-12-25:
every printed value instead of 19 of them, the time beyond 20 years, the inverse, what is left of a plate, and measured
rusting.

[1] ISO 9224:2012, official preview (opened 2026-12-25): eq. (1) p. 2, eqs. (2) and (3) p. 4-5, tables 2 and 3 p. 5.
    https://cdn.standards.iteh.ai/samples/53500/48d0ad5886f74a05a0d0faf4a71da09e/ISO-9224-2012.pdf
[2] ISO 9223:2012, official preview: table 2 p. 4.
    https://cdn.standards.iteh.ai/samples/53499/e1f1aefb0a5446ac8308e3ddfce1db8b/ISO-9223-2012.pdf
[3] J. Alcantara, D. de la Fuente, B. Chico, J. Simancas, I. Diaz, M. Morcillo, Marine Atmospheric Corrosion of Carbon
    Steel: A Review, Materials 10 (2017) 406, table 6: measured exponents n of C = A t^n for plain carbon steel, away
    from the sea 0.26 to 0.76 (average 0.49), near it 0.37 to 0.98 (average 0.73).
    https://pmc.ncbi.nlm.nih.gov/articles/PMC5506973/

  K1 all 160 values of table 3 [1], 1 to 20 years; limit 0.0006: they are printed to 0.001
  K2 all 24 cells of table 2 [2], in micrometres and, for aluminium, in g/m2; limit: equal
  K3 beyond 20 years: the program's depth against eq. (2) integrated in small steps and a constant slope from 20 years
     on; limit 1e-6; and never below eq. (1), as [1] says of eq. (3)
  K4 years_to is the inverse of depth on both branches, all metals and rates; limit 1e-9. K4b the same for the loss that
     never slows down (steady_years, steady_depth), which is never the smaller one, also not within the first year
  K5 the window's table for a 5 mm steel plate in C5 after 25 years, one and two open sides, worked out by hand below;
     limit half of the last digit written down there
  K6 aluminium: 1 g/m2 of 2.70 g/cm3 is 0.37 um; the same sum gives the printed um columns of the three other metals
     from their g/m2 columns (limit 8.4 %: 0.6 um is printed with one digit, 0.05 / 0.6); no life is given for it, and
     CX is called what it is, a lowest rate
  K7 measured rusting [3]: the standard's average exponent lies inside the measured range away from the sea; its upper
     exponent does NOT cover the average near the sea, so the study must show the loss that never slows down and say so
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

METALS = ("Carbon steel", "Zinc (galvanised coating)", "Copper", "Aluminium")
# [1] table 3: years, then B1 and B2 for steel, zinc, copper, aluminium
TABLE3 = """1 1.000 1.000 1.000 1.000 1.000 1.000 1.000 1.000 2 1.437 1.490 1.757 1.831 1.588 1.654 1.656 1.750
3 1.776 1.881 2.443 2.609 2.081 2.220 2.225 2.427 4 2.065 2.219 3.087 3.354 2.521 2.736 2.743 3.061
5 2.320 2.523 3.701 4.076 2.926 3.217 3.227 3.665 6 2.553 2.802 4.292 4.779 3.304 3.672 3.685 4.246
7 2.767 3.061 4.865 5.467 3.662 4.107 4.123 4.808 8 2.967 3.306 5.423 6.143 4.003 4.525 4.544 5.355
9 3.156 3.537 5.968 6.809 4.330 4.929 4.951 5.889 10 3.334 3.758 6.501 7.464 4.645 5.321 5.346 6.412
11 3.505 3.970 7.025 8.112 4.950 5.702 5.730 6.925 12 3.668 4.174 7.540 8.752 5.246 6.074 6.104 7.428
13 3.825 4.370 8.047 9.386 5.534 6.438 6.471 7.924 14 3.976 4.561 8.547 10.013 5.814 6.793 6.829 8.413
15 4.122 4.745 9.040 10.635 6.088 7.142 7.181 8.894 16 4.263 4.925 9.527 11.251 6.355 7.485 7.527 9.370
17 4.401 5.099 10.008 11.863 6.618 7.822 7.866 9.839 18 4.534 5.270 10.484 12.470 6.875 8.153 8.200 10.304
19 4.664 5.436 10.955 13.072 7.127 8.480 8.530 10.764 20 4.791 5.599 11.422 13.671 7.375 8.801 8.854 11.218"""
# [2] table 2: upper bounds of C1 ... CX (each is the lower bound of the next category), um per year and g/(m2 a)
UM = {"Carbon steel": (1.3, 25, 50, 80, 200, 700), "Zinc (galvanised coating)": (0.1, 0.7, 2.1, 4.2, 8.4, 25),
      "Copper": (0.1, 0.6, 1.3, 2.8, 5.6, 10)}
GRAM = {"Carbon steel": (10, 200, 400, 650, 1500, 5500), "Zinc (galvanised coating)": (0.7, 5, 15, 30, 60, 180),
        "Copper": (0.9, 5, 12, 25, 50, 90), "Aluminium": (None, 0.6, 2, 5, 10, None)}


def main():
    import numpy as np
    from solverstudio.modules.systems import corrosion as C
    from solverstudio.gui.param_domains import CorrosionSpec
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)
    tab = np.array(TABLE3.split(), float).reshape(20, 9)
    cols = [(m, b) for m in METALS for b in C.EXPONENTS[m]]
    worst = max(abs(C.depth(1.0, row[0], b) - ref) for row in tab for (_m, b), ref in zip(cols, row[1:]))
    check("K1", worst < 0.0006, f"ISO 9224 table 3, {tab[:, 1:].size} values: largest difference {worst:.5f}")

    bad = []
    for m, hi in UM.items():
        for k, cat in enumerate(C.CATEGORIES):
            if C.first_year_rate(m, cat) != (0.0 if k == 0 else hi[k - 1], hi[k]):
                bad.append((m, cat, C.first_year_rate(m, cat)))
    g = GRAM["Aluminium"]
    for k, cat in enumerate(C.CATEGORIES):
        lo, hi = C.first_year_rate("Aluminium", cat)
        want = (0.0, 0.0) if k == 0 else (0.0 if k == 1 else g[k - 1], g[k])            # C1: "negligible"
        got = (lo * 2.70, None if hi is None else hi * 2.70)
        if abs(got[0] - want[0]) > 1e-9 or (got[1] is None) != (want[1] is None) or (
                want[1] and abs(got[1] - want[1]) > 1e-9):
            bad.append(("Aluminium", cat, got))
    check("K2", not bad, f"ISO 9223 table 2, 24 cells: {len(bad)} differ {bad[:3]}")

    far, low = 0.0, 1.0
    for m, b in cols:
        n = 20000                                          # eq. (2) added up from 1 to 20 years, middle of the steps
        t = 1 + (np.arange(n) + 0.5) * 19 / n
        d20 = 1.0 + float(np.sum(b * t ** (b - 1))) * 19 / n
        for years in (20.0, 20.5, 25.0, 50.0, 100.0):
            want = d20 + b * 20 ** (b - 1) * (years - 20)
            far = max(far, abs(C.depth(1.0, years, b) / want - 1))
            low = min(low, C.depth(1.0, years, b) / years ** b)
    check("K3", far < 1e-6 and low > 1 - 1e-12, "20 to 100 years against eq. (2) integrated: largest difference "
          f"{far:.1e}; never below eq. (1) (smallest ratio {low:.6f})")

    grid = [(r, t, b) for _m, b in cols for r in (0.1, 25.0, 700.0)
            for t in (0.1, 0.5, 1.0, 5.0, 19.999, 20.0, 20.001, 60.0, 100.0)]
    inv = max(abs(C.years_to(r, C.depth(r, t, b), b) / t - 1) for r, t, b in grid)
    never_ = float("inf")
    check("K4", inv < 1e-9 and C.years_to(0.0, 5.0, 0.5) == never_, f"years_to(depth(t)) = t: {inv:.1e}")
    if hasattr(C, "steady_depth"):
        inv2 = max(abs(C.steady_years(r, C.steady_depth(r, t, b), b) / t - 1) for r, t, b in grid)
        more = min(C.steady_depth(r, t, b) / C.depth(r, t, b) for r, t, b in grid)
        check("K4b", inv2 < 1e-9 and more >= 1 and C.steady_years(0.0, 5.0, 0.5) == never_,
              f"steady_years(steady_depth(t)) = t: {inv2:.1e}; smallest steady / slowing {more:.3f}")
    else:
        check("K4b", False, "the program knows no loss that never slows down")

    # by hand: C5 steel up to 200 um/a; 20^0.575 = 5.59877, slope 0.575 x 5.59877 / 20 = 0.160965 per year, so after 25
    # years 200 x (5.59877 + 5 x 0.160965) = 1280.72 um a side; a side may lose 5000 or 2500 um, 25 or 12.5 years' first
    # rate: 20 + (25 - 5.59877) / 0.160965 = 140.53 and 20 + (12.5 - 5.59877) / 0.160965 = 62.87 years; without slowing
    # down 5000 um and 25 or 12.5 years
    s = CorrosionSpec()
    base = {k: v.default for k, v in s.meta.items()}

    def run(metal, mm, sides, cat, years):
        p = {**base, "metal": metal, "thickness_mm": mm, "sides": sides, "category": cat, "years": years}
        return p, s.solve(p, "", set(), None)
    hand = {1: (1280.72, 5000.0, 3.71928, 0.0, 140.53, 25.0), 2: (1280.72, 5000.0, 2.43856, 0.0, 62.87, 12.5)}
    words = (("Depth", "upper"), ("Depth", "never"), ("left", "upper"), ("left", "never"), ("Years", "upper"),
             ("Years", "never"))
    for sides, want in hand.items():
        _p, out = run("Carbon steel", 5.0, sides, "C5 very high", 25.0)
        rows = {r[0]: r[1][1] for r in out["rows"]}
        got = [next((v for k, v in rows.items() if all(w in k for w in ws)), float("nan")) for ws in words]
        tols = (0.005, 0.005, 1e-5, 1e-5, 0.005, 0.005)
        check("K5", all(abs(g_ - w) <= tol for g_, w, tol in zip(got, want, tols)),
              f"5 mm steel, C5, 25 years, {sides} open side(s): "
              + ", ".join(f"{g_:.6g} ({w:.6g})" for g_, w in zip(got, want)))

    dens = {"Carbon steel": 7.86, "Zinc (galvanised coating)": 7.14, "Copper": 8.96}       # g/cm3, handbook values
    off = max(abs(GRAM[m][k] / dens[m] / UM[m][k] - 1) for m in UM for k in range(1, 6))
    p, al = run("Aluminium", 2.0, 1, "CX extreme", 10.0)
    title = s.views(p, al)[0].label
    check("K6", off < 0.084 and abs(1 / C.AL_DENSITY - 0.3704) < 1e-4 and not any("eaten" in r[0] for r in al["rows"])
          and "lowest rate" in title and "real loss is larger" in " ".join(al["notes"]),
          f"g/m2 over the density gives the printed um of steel, zinc, copper within {off * 100:.1f} %; aluminium in "
          f"CX: rows {[r[0] for r in al['rows']][-1:]}, picture '{title}'")

    b1, b2 = C.EXPONENTS["Carbon steel"]
    _p, st = run("Carbon steel", 5.0, 1, "CX extreme", 20.0)
    never = [r for r in st["rows"] if "never slows down" in r[0]]
    enough = bool(never) and never[0][1][1] >= 700.0 * 20 ** 0.98             # the worst measured course, CX, 700 um/a
    touch = all("two different metals touch" in " ".join(getattr(C, "notes", lambda *a: [])(m, "C3 medium", 5.0))
                for m in C.METALS)
    check("K7", 0.26 <= b1 <= 0.76 and b2 < 0.73 and enough and len(never) == 3 and touch
          and any("Near the sea" in n for n in st["notes"]),
          "measured exponents of steel: away from the sea 0.26-0.76 (average 0.49), the standard's average "
          f"{b1}; near the sea 0.37-0.98 (average 0.73): after 20 years {20 ** 0.73 / 20 ** b2:.2f} times (average) "
          f"and {20 ** 0.98 / 20 ** b2:.1f} times (worst) the loss with the standard's upper exponent {b2}; "
          f"{len(never)} rows show the loss that never slows down")
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
