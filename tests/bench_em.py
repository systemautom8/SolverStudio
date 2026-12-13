"""RF cavity benchmark E1: rectangular PEC cavity a x b x d = 22.86 x 10.16 x 30 mm, vacuum.
f = c/2 sqrt((m/a)^2 + (n/b)^2 + (p/d)^2); TE: (m,n) != (0,0), p >= 1; TM: m, n >= 1, p >= 0.
First modes: TE101 8.2437, TE102 11.952, TE201 14.034, TE202 16.487 (= TE/TM degeneracies counted) GHz...
Tolerance 0.5 % for FEniCSx (degree-2 Nedelec), 1.5 % for scikit-fem (lower-order edge element).
E2 / E3: the same cavity filled - f = c / (2 sqrt(mu_r eps_r)) sqrt(...) (docs/research_benchmarks.md "Filled rectangular cavity"):
E2 eps_r 4 (every frequency halves), E3 eps_r 80, mu_r 1 (water-like: the eigen shift must follow the filling).
Regression for 2026-12-13: both solvers divided by sqrt(eps_r mu_r) twice and the shift ignored the filling.
"""
import itertools
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "em")
C = 299792458.0e3


def exact(a, b, d, k):
    f = []
    for m, n, p in itertools.product(range(5), range(5), range(5)):
        w = C / 2 * np.sqrt((m / a) ** 2 + (n / b) ** 2 + (p / d) ** 2)
        if (m or n) and p >= 1:
            f.append(w)                           # TE
        if m >= 1 and n >= 1:
            f.append(w)                           # TM
    return sorted(f)[:k]


def main():
    a, b, d = 22.86, 10.16, 30.0
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": a, "y": b, "z": d}, "scale_to_mm": 1.0},
                          "mesh2", 2.5, 0.5, os.path.join(OUT, "cav"))
    ok = True
    for case, eps_r, mu_r in (("E1", 1.0, 1.0), ("E2", 4.0, 1.0), ("E3", 80.0, 1.0)):
        ex = [f / np.sqrt(eps_r * mu_r) for f in exact(a, b, d, 5)]
        for name in solvers.available("em_cavity"):
            st = model.StructStudy(type="em_cavity", material=materials.Material("vac", 1, 1, 0.3, 0, 0, 0).to_dict(),
                                   n_modes=5, eps_r=eps_r, mu_r=mu_r)
            r = solvers.run(name, st, m, os.path.join(OUT, f"{case}_{name}"))
            err = max(abs(x - y) / y for x, y in zip(r.freqs, ex)) * 100 if len(r.freqs) else 1e9
            lim = 1.5 if "scikit" in name else 0.5       # lower-order edge element (see run_skfem)
            good = err < lim and len(r.freqs) == 5
            ok &= good
            print(f"{case} eps_r {eps_r:g} {name:10s} " + " ".join(f"{f / 1e9:.4f}" for f in r.freqs) + " GHz  (exact " +
                  " ".join(f"{f / 1e9:.4f}" for f in ex) + f")  worst {err:.3f} %  {'PASS' if good else 'FAIL'}")
    print(m.summary())
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
