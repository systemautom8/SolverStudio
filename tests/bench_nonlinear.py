"""Nonlinear structural benchmarks (every solver enabled for "nonlinear").

N1 elastic-plastic bar, uniaxial: 10 x 10 x 100 mm, rollers on the root (z), x = -5 (x) and y = -5 (y) faces
   so the stress is exactly uniaxial; 30 kN along +z on the free end -> sigma = 300 MPa.
   E = 200 GPa, nu = 0.3, sigma_y = 250 MPa, tangent modulus Et = 2 GPa -> H = E Et / (E - Et) = 2020.2 MPa.
   Small strain:  eps = sigma/E + (sigma - sigma_y)/H = 0.0015 + 0.024750 -> end displacement 2.6250 mm,
   equivalent plastic strain 0.024750.  Tolerance 1 %.
N2 large-deflection elastic cantilever (elastica): 2 x 2 x 100 mm, E = 200 GPa, dead load P with
   P L^2 / (E I) = 1 -> tip deflection v/L = 0.30172, shortening u/L = 0.05643 (Bisshopp & Drucker 1945).
   Tolerance 2 %.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "nonlinear")
STEEL = materials.Material("bench steel", 7850, 200.0, 0.3, 250, 400, 0.1).to_dict()


def main(which=None):
    ok = True
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0},
                          "mesh2", 2.5, 0.5, os.path.join(OUT, "bar"))
    root, tip = m.find_face([0, 0, 0]), m.find_face([0, 0, 100])
    sx, sy = m.find_face([-5, 0, 50]), m.find_face([0, -5, 50])
    H = 200000 * 2000 / (200000 - 2000)
    eps = 300 / 200000 + 50 / H
    for name in solvers.ADAPTERS:
        if which and name not in which:
            continue
        st = model.StructStudy(type="nonlinear", material=STEEL, plastic=True, yield_mpa=250, tangent_mpa=2000,
                               nlgeom=False, increments=10,
                               fixtures=[model.Fixture("fix_z", [root]), model.Fixture("fix_x", [sx]),
                                         model.Fixture("fix_y", [sy])],
                               loads=[model.Load("force", [tip], 30000.0, [0, 0, 1])])
        if name not in solvers.available_for(st):
            continue
        r = solvers.run(name, st, m, os.path.join(OUT, f"N1_{name}"))
        d = r.disp[m.face_nodes([tip]), 2].mean()
        pe = float(np.median(r.peeq)) if r.peeq is not None else float("nan")
        e1, e2 = (d - 100 * eps) / (100 * eps) * 100, (pe - 50 / H) / (50 / H) * 100
        good = abs(e1) < 1 and abs(e2) < 1
        ok &= good
        print(f"N1 {name:9s} end displacement {d:.4f} mm (theory {100 * eps:.4f}, {e1:+.2f} %)  plastic strain "
              f"{pe:.5f} (theory {50 / H:.5f}, {e2:+.2f} %)  {'PASS' if good else 'FAIL'}  [{r.seconds:.1f} s]")
    m2 = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 2, "y": 2, "z": 100}, "scale_to_mm": 1.0},
                           "mesh2", 0.8, 0.5, os.path.join(OUT, "slender"))
    root2, tip2 = m2.find_face([0, 0, 0]), m2.find_face([0, 0, 100])
    EI = 200000 * 2 ** 4 / 12
    P = EI / 100 ** 2
    for name in solvers.ADAPTERS:
        if which and name not in which:
            continue
        st = model.StructStudy(type="nonlinear", material=STEEL, plastic=False, nlgeom=True, increments=20,
                               fixtures=[model.Fixture("fixed", [root2])],
                               loads=[model.Load("force", [tip2], P, [0, -1, 0])])
        if name not in solvers.available_for(st):
            continue
        r = solvers.run(name, st, m2, os.path.join(OUT, f"N2_{name}"))
        tn = m2.face_nodes([tip2])
        v, u = -r.disp[tn, 1].mean() / 100, -r.disp[tn, 2].mean() / 100
        ev, eu = (v - 0.30172) / 0.30172 * 100, (u - 0.05643) / 0.05643 * 100
        good = abs(ev) < 2 and abs(eu) < 2
        ok &= good
        print(f"N2 {name:9s} tip v/L {v:.5f} (0.30172, {ev:+.2f} %)  u/L {u:.5f} (0.05643, {eu:+.2f} %)  "
              f"{'PASS' if good else 'FAIL'}  [{r.seconds:.1f} s]")
    print(m.summary(), "|", m2.summary())
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
