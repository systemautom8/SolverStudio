"""Optics benchmarks (Optiland vs ray-optics vs theory).

O1 biconvex singlet N-BK7 (n_d = 1.5168), R1 = 50, R2 = -50, t = 5 mm, EPD 10 mm:
   thick-lens EFL = 1 / ((n-1)(1/R1 - 1/R2 + (n-1) t / (n R1 R2))) = 49.2131 mm,
   BFL = EFL (1 - (n-1) t / (n R1)) = 47.5364 mm.   Tolerance 1e-4 relative.
O2 same lens: RMS spot at the paraxial focus (spherical aberration) - the two tracers must agree within 2 %.
O3 plano-convex, flat side first, ideal glass n = 1.5, R2 = -100, t = 4: EFL = R/(n-1) = 200 mm (thin: 200; thick
   correction zero for a flat first surface: EFL = -R2/(n-1) = 200 exactly).
O4 the O1 lens at a 10 deg field: both tracers trace that field point - the RMS spots agree within 2 % and the
   off-axis spot is larger than the on-axis one (coma, astigmatism). Regression for 2026-12-13: Optiland traced on
   axis whatever the field, so the comparison mixed an on-axis and an off-axis spot.
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.modules.optics import core  # noqa: E402


def main():
    ok = True
    n = 1.5168
    efl = 1 / ((n - 1) * (1 / 50 - 1 / -50 + (n - 1) * 5 / (n * 50 * -50)))
    bfl = efl * (1 - (n - 1) * 5 / (n * 50))
    st = core.OpticsStudy()
    res = [f(st) for f in core.SOLVERS.values()]
    for r in res:
        e1, e2 = abs(r["efl"] - efl) / efl, abs(r["bfl"] - bfl) / bfl
        good = e1 < 1e-4 and e2 < 1e-4
        ok &= good
        print(f"O1 {r['solver']:10s} EFL {r['efl']:.5f} (theory {efl:.5f})  BFL {r['bfl']:.5f} (theory {bfl:.5f})  "
              f"RMS spot {r['rms_spot_um']:.3f} um  {'PASS' if good else 'FAIL'}")
    status, names, rows = core.verdict(res)
    sp = rows[2][2]
    good = sp < 0.02
    ok &= good
    print(f"O2 RMS spot agreement {sp * 100:.3f} %  {'PASS' if good else 'FAIL'}")
    st3 = core.OpticsStudy(surfaces=[{"radius": 0.0, "thickness": 4.0, "material": "1.5"},
                                     {"radius": -100.0, "thickness": 190.0, "material": "air"}])
    for f in core.SOLVERS.values():
        r = f(st3)
        good = abs(r["efl"] - 200.0) / 200 < 1e-4
        ok &= good
        print(f"O3 {r['solver']:10s} EFL {r['efl']:.5f} (theory 200.00000)  {'PASS' if good else 'FAIL'}")
    st4 = core.OpticsStudy(field_deg=10.0)
    r4 = [f(st4) for f in core.SOLVERS.values()]
    s4 = [r["rms_spot_um"] for r in r4]
    sp4 = (max(s4) - min(s4)) / max(s4)
    on = min(r["rms_spot_um"] for r in res)
    good = sp4 < 0.02 and min(s4) > 1.5 * on
    ok &= good
    print(f"O4 10 deg field: RMS spots {', '.join(f'{r['solver']} {r['rms_spot_um']:.3f}' for r in r4)} um "
          f"(on axis {on:.3f}), agreement {sp4 * 100:.3f} %  {'PASS' if good else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
