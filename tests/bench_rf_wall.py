"""Radio through a wall: Meep and openEMS against the exact slab solution (request 2026-12-10, item 23: "RF through
walls (MEEP + openEMS + exact slab transfer matrix, dB shielding)"; data: docs/research_rf_brittle.md).

  RF0 the exact solution reproduces ITU-R P.2040-4's worked example (Fig. 6): 1 m of concrete at 1 GHz, normal
      incidence, about 34-35 dB on the figure (34.39 dB from the Recommendation's own single-slab formulas with its
      rounded 17.98 sigma / f) - within 0.1 dB of 34.39
  RF1-RF4 every FDTD code that runs within 0.1 dB of the exact loss, materials and frequencies across the table:
      concrete 20 cm at 2.4 GHz, brick 10 cm at 1 GHz, plasterboard 1.25 cm at 5.8 GHz, glass 6 mm at 28 GHz.
      openEMS and the app's own 1-D FDTD run on any Windows PC; Meep only with WSL (it has no Windows build) - at
      least two codes must run.
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def main():
    from solverstudio.modules.systems import domains as D
    ok = True
    t, _r = D.rf_slab(1e9, *D.rf_props("Concrete", 1e9), 1.0)
    loss = -10 * math.log10(t)
    g = abs(loss - 34.39) < 0.1
    ok &= g
    print(f"RF0 exact, 1 m concrete at 1 GHz: {loss:.3f} dB (P.2040-4 Fig. 6 worked example 34.39)  "
          f"{'PASS' if g else 'FAIL'}", flush=True)
    for tag, mat, f, d in (("RF1", "Concrete", 2.4, 20.0), ("RF2", "Brick", 1.0, 10.0),
                           ("RF3", "Plasterboard", 5.8, 1.25), ("RF4", "Glass", 28.0, 0.6)):
        p = {"material": mat, "freq_GHz": f, "thickness_cm": d}
        ex = D.rf_exact(p)["loss"]
        vals = {}
        for fn in (D.rf_meep, D.rf_openems, D.rf_fdtd):
            try:
                r = fn(p)
                if r is None:                    # this code is not installed here (Meep without WSL)
                    continue
                vals[fn.__name__] = r["loss"]
            except Exception as e:  # noqa: BLE001
                vals[fn.__name__] = e
        good = len(vals) >= 2 and all(isinstance(v, float) and abs(v - ex) < 0.1 for v in vals.values())
        ok &= good
        txt = ", ".join(f"{k[3:]} {v:.3f}" if isinstance(v, float) else f"{k[3:]} {v}" for k, v in vals.items())
        print(f"{tag} {mat} {d:g} cm at {f:g} GHz: exact {ex:.3f} dB; {txt}  {'PASS' if good else 'FAIL'}", flush=True)
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
