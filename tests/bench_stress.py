"""Stress recovery checks.

S1 patch test: an exactly linear displacement field (uniform strain) must give the exact uniform
   stress at every node (sigma = C eps), on a curved-free quadratic mesh.
S2 cantilever (C1 of bench_structural): bending stress at mid-span top fibre
   sigma_zz = M c / I = F (L - z) c / I = 100 * 50 * 5 / 833.33 = 30.0 MPa  (both solvers).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.structural import stress, model, solvers  # noqa: E402
import bench_structural as bs  # noqa: E402


def main():
    ok = True
    m = bs.beam_mesh()
    E, nu = 200000.0, 0.3
    # S1
    A = np.array([[1e-4, 2e-5, -3e-5], [0.5e-5, -4e-5, 1e-5], [2e-5, 0, 3e-5]])
    u = m.nodes @ A.T
    s, vm = stress.nodal_stress(m.nodes, m.tets, u, E, nu)
    eps = 0.5 * (A + A.T)
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    s_ex = 2 * mu * eps + lam * np.trace(eps) * np.eye(3)
    err = np.abs(s - s_ex).max() / np.abs(s_ex).max()
    good = err < 1e-9
    ok &= good
    print(f"S1 patch test: max relative stress error {err:.2e}  {'PASS' if good else 'FAIL'}")
    # S2
    root, tip = m.find_face([0, 0, 0]), m.find_face([0, 0, 100])
    st = model.StructStudy(type="static", material=bs.STEEL, fixtures=[model.Fixture("fixed", [root])],
                           loads=[model.Load("force", [tip], 100.0, [0, -1, 0])])
    sel = np.nonzero((np.abs(m.nodes[:, 2] - 50) < 1.6) & (np.abs(m.nodes[:, 1] - 5) < 1e-6))[0]
    for name in solvers.available("static"):
        r = solvers.run(name, st, m, os.path.join(bs.OUT, f"S2_{name}"))
        s, vm = stress.nodal_stress(m.nodes, m.tets, r.disp, E, nu)
        # top fibre y = +5, load along -Y: tension on top; sigma_zz varies linearly in z -> interpolate to z = 50
        z, szz = m.nodes[sel, 2], s[sel, 2, 2]
        k = np.polyfit(z, szz, 1)
        v = np.polyval(k, 50.0)
        e = (v - 30.0) / 30.0 * 100
        good = abs(e) < 2
        ok &= good
        print(f"S2 {name:10s} sigma_zz(z=50, top) {v:.3f} MPa (theory 30.000, {e:+.2f} %)  {'PASS' if good else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
