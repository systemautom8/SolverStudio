"""Corrosion over the years against the standards' own printed numbers (request 2026-12-10, item 25 "ageing:
corrosion timelines with sourced rates"; docs/research_failure_creep_corrosion.md section 3).
  K1 ISO 9224:2012 Table 3: t^b at 10 and 20 years for carbon steel, zinc, copper and aluminium, B1 and B2 - all 16
     printed values within 0.001
  K2 the worked example: carbon steel at the C3 upper rate (50 um/a) for 20 years: 240 um (B1), 280 um (B2), within 1 um
  K3 ISO 9223 Table 2 reproduced: C3 steel 25-50 um/a, C4 zinc 2.1-4.2, C5 copper 2.8-5.6 um/a
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def main():
    from solverstudio.modules.systems import corrosion as C
    ok = True
    tab = {10: (3.334, 3.758, 6.501, 7.464, 4.645, 5.321, 5.346, 6.412),
           20: (4.791, 5.599, 11.422, 13.671, 7.375, 8.801, 8.854, 11.218)}
    mets = ("Carbon steel", "Zinc (galvanised coating)", "Copper", "Aluminium")
    worst = max(abs(C.depth(1.0, t, b) - ref) for t, row in tab.items()
                for (m, b), ref in zip([(m, b) for m in mets for b in C.EXPONENTS[m]], row))
    g = worst < 0.001
    ok &= g
    print(f"K1 ISO 9224 Table 3 (16 values): largest difference {worst:.5f}  {'PASS' if g else 'FAIL'}")
    d1, d2 = C.depth(50.0, 20, 0.523), C.depth(50.0, 20, 0.575)
    g = abs(d1 - 240) < 1 and abs(d2 - 280) < 1
    ok &= g
    print(f"K2 C3 steel 50 um/a, 20 years: {d1:.1f} um (B1), {d2:.1f} um (B2); 240 / 280  {'PASS' if g else 'FAIL'}")
    got = [C.first_year_rate("Carbon steel", "C3 medium"), C.first_year_rate("Zinc (galvanised coating)", "C4 high"),
           C.first_year_rate("Copper", "C5 very high")]
    g = got == [(25.0, 50.0), (2.1, 4.2), (2.8, 5.6)]
    ok &= g
    print(f"K3 ISO 9223 Table 2 rows: {got}  {'PASS' if g else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
