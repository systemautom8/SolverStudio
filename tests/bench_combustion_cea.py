"""Combustion: the adiabatic flame temperature from two independent equilibrium codes (close-out B6, user 2026-12-10:
"Combustion (Cantera only)" -> second solver). NASA CEA (Chemical Equilibrium with Applications, NASA's modernised
open-source release, pip `cea`, its own thermodynamic data and every product species the elements allow) against
Cantera (GRI-Mech 3.0 thermodynamics, 53 species, Gibbs and VCS solvers).

  E1 CH4, H2, C3H8, C2H6 with air (O2 + 3.76 N2), equivalence ratio 0.6 / 0.8 / 1.0 / 1.2 / 1.5, 300 K, 1 atm:
     CEA converges at every point and agrees with Cantera within the study's 0.1 % tolerance
  E2 pressure and preheat: CH4 stoichiometric at 10 atm / 300 K and 1 atm / 600 K - same agreement
  E3 the study runs all three solvers and is VERIFIED (it used to be 'consistent, same package'); the flame speed
     stays Cantera's alone and is labelled so
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def main():
    from solverstudio.modules.systems import domains as D
    ok = True
    worst = 0.0
    for fuel in ("CH4", "H2", "C3H8", "C2H6"):
        for phi in (0.6, 0.8, 1.0, 1.2, 1.5):
            p = dict(D.defaults("combustion"), fuel=fuel, phi=phi, T0_K=300.0, P_atm=1.0, flame_speed=0)
            a, b = D.comb_gibbs(p)["Tad"], D.comb_cea(p)["Tad"]
            d = abs(a - b) / a
            worst = max(worst, d)
            good = d < 1e-3
            ok &= good
            print(f"E1 {fuel:5s} phi {phi:3.1f}: Cantera {a:8.2f} K, CEA {b:8.2f} K ({(b / a - 1) * 100:+.3f} %)  "
                  f"{'PASS' if good else 'FAIL'}", flush=True)
    for T0, P in ((300.0, 10.0), (600.0, 1.0)):
        p = dict(D.defaults("combustion"), fuel="CH4", phi=1.0, T0_K=T0, P_atm=P, flame_speed=0)
        a, b = D.comb_gibbs(p)["Tad"], D.comb_cea(p)["Tad"]
        good = abs(a - b) / a < 1e-3
        ok &= good
        print(f"E2 CH4 stoichiometric {T0:g} K, {P:g} atm: Cantera {a:.2f} K, CEA {b:.2f} K "
              f"({(b / a - 1) * 100:+.3f} %)  {'PASS' if good else 'FAIL'}", flush=True)
    status, res, rows = D.run("combustion", dict(D.defaults("combustion"), flame_speed=0))
    names = [r["name"] for r in res]
    sl_label = D.DOMAINS["combustion"]["outputs"]["SL"][0]
    good = status == "verified" and any("CEA" in n for n in names) and "not cross-checked" in sl_label
    ok &= good
    print(f"E3 study verdict {status} with {names}; flame speed labelled '{sl_label}'  {'PASS' if good else 'FAIL'}")
    print(f"(worst Cantera-CEA difference over E1: {worst * 100:.3f} %)")
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
