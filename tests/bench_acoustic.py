"""Acoustic modal benchmarks (air, c = 343 m/s).

A1 rigid box 400 x 300 x 200 mm: f_lmn = c/2 sqrt((l/Lx)^2 + (m/Ly)^2 + (n/Lz)^2), first six non-zero:
   428.75 (100), 571.67 (010), 714.58 (110), 857.50 (001 and 200), 958.68 (101)...
A2 tube 20 x 20 x 500 mm, closed at z = 0, open (p = 0) at z = 500: f_n = (2n - 1) c / (4 L)
   = 171.5, 514.5, 857.5 Hz (plane waves; cross modes start at c/(2*20mm) = 8575 Hz).
Tolerance 0.5 % with quadratic elements.
"""
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "acoustic")
AIR = materials.Material("air", 1.2, 1.0, 0.3, 0, 0, 0).to_dict()
C = 343000.0


def main():
    ok = True
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 400, "y": 300, "z": 200}, "scale_to_mm": 1.0},
                          "mesh2", 40.0, 0.5, os.path.join(OUT, "room"))
    ex = sorted(C / 2 * np.sqrt((l / 400) ** 2 + (mm / 300) ** 2 + (n / 200) ** 2)
                for l, mm, n in itertools.product(range(4), range(4), range(4)) if (l, mm, n) != (0, 0, 0))[:8]
    for name in solvers.available("acoustic"):
        st = model.StructStudy(type="acoustic", material=AIR, n_modes=8)
        r = solvers.run(name, st, m, os.path.join(OUT, f"A1_{name}"))
        err = max(abs(a - b) / b for a, b in zip(r.freqs, ex)) * 100
        good = err < 0.5
        ok &= good
        print(f"A1 {name:10s} " + " ".join(f"{f:.2f}" for f in r.freqs[:6]) + f"  (exact " +
              " ".join(f"{f:.2f}" for f in ex[:6]) + f")  worst {err:.3f} %  {'PASS' if good else 'FAIL'}")
    t = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 20, "y": 20, "z": 500}, "scale_to_mm": 1.0},
                          "mesh2", 10.0, 0.5, os.path.join(OUT, "tube"))
    opn = t.find_face([0, 0, 500])
    ex2 = [(2 * n - 1) * C / (4 * 500) for n in (1, 2, 3)]
    for name in solvers.available("acoustic"):
        st = model.StructStudy(type="acoustic", material=AIR, n_modes=3, fixtures=[model.Fixture("open", [opn])])
        r = solvers.run(name, st, t, os.path.join(OUT, f"A2_{name}"))
        err = max(abs(a - b) / b for a, b in zip(r.freqs, ex2)) * 100
        good = err < 0.5
        ok &= good
        print(f"A2 {name:10s} " + " ".join(f"{f:.2f}" for f in r.freqs) + "  (exact " +
              " ".join(f"{f:.2f}" for f in ex2) + f")  worst {err:.3f} %  {'PASS' if good else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
