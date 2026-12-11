"""Rubber-like (hyperelastic) material benchmarks, CalculiX and FEniCSx.

Strain energy (the same in both solvers):  W = C10 (I1bar - 3) + C01 (I2bar - 3) + (J - 1)^2 / D1.

H1 neo-Hookean bar in uniaxial tension: 10 x 10 x 40 mm, rollers on the root (z), x = -5 (x) and y = -5 (y) faces
   so the state is exactly uniaxial; dead load on the free end = 1.0 MPa nominal stress (force / original area).
   C10 = 0.5 MPa (shear modulus 1 MPa), D1 = 0.04 /MPa (bulk modulus 50 MPa, Poisson ratio 0.490).
H2 the same bar, Mooney-Rivlin C10 = 0.3, C01 = 0.2 MPa, D1 = 0.04 /MPa, 1.5 MPa nominal stress.
H3 neo-Hookean bar in uniaxial compression, -0.8 MPa nominal stress.
Reference for each: the two equations  dW/d(lambda) = nominal stress,  dW/d(lambda_t) = 0  for the principal
stretches (axial lambda, lateral lambda_t) solved to 1e-12 with SciPy from the energy above - no finite elements.
Checks: end displacement 40 (lambda - 1) and lateral contraction 10 (lambda_t - 1) within 1 %, true (Cauchy) stress
= nominal stress / lambda_t^2 within 1 %, reaction = applied force within 0.1 %, and the two solvers agree within 1 %.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "hyper")
RUBBER = materials.Material("bench rubber", 1100, 0.003, 0.49, 0, 0, 0).to_dict()
L, A = 40.0, 100.0


def reference(c10, c01, d1, nominal):
    """Axial and lateral stretch of a bar under a nominal axial stress (uniaxial stress state)."""
    from scipy.optimize import fsolve

    def W(l, lt):
        return model.hyper_energy(c10, c01, d1, l, lt, lt)

    def eqs(x):
        l, lt = x
        h = 1e-4                                     # 4th-order central difference: error ~ h^4 = 1e-16 relative
        dWl = (-W(l + 2 * h, lt) + 8 * W(l + h, lt) - 8 * W(l - h, lt) + W(l - 2 * h, lt)) / (12 * h)
        dWt = (-W(l, lt + 2 * h) + 8 * W(l, lt + h) - 8 * W(l, lt - h) + W(l, lt - 2 * h)) / (12 * h)
        return [dWl - nominal, dWt]
    sol = fsolve(eqs, [1.0 + nominal / (6 * (c10 + c01)), 1.0], xtol=1e-11)
    res = eqs(sol)
    assert max(abs(res[0]), abs(res[1])) < 1e-8 * max(abs(nominal), 1.0), f"reference not converged: {res}"
    return float(sol[0]), float(sol[1])


def main(which=None):
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": L}, "scale_to_mm": 1.0},
                          "mesh2", 2.5, 0.5, os.path.join(OUT, "bar"))
    root, tip = m.find_face([0, 0, 0]), m.find_face([0, 0, L])
    sx, sy = m.find_face([-5, 0, L / 2]), m.find_face([0, -5, L / 2])
    px = m.find_face([5, 0, L / 2])
    ok = True
    cases = (("H1", {"model": "neo_hookean", "C10": 0.5, "D1": 0.04}, 1.0),
             ("H2", {"model": "mooney_rivlin", "C10": 0.3, "C01": 0.2, "D1": 0.04}, 1.5),
             ("H3", {"model": "neo_hookean", "C10": 0.5, "D1": 0.04}, -0.8))
    for tag, hyp, nominal in cases:
        st = model.StructStudy(type="nonlinear", material=RUBBER, hyper=hyp, plastic=False, nlgeom=True, increments=20,
                               fixtures=[model.Fixture("fix_z", [root]), model.Fixture("fix_x", [sx]),
                                         model.Fixture("fix_y", [sy])],
                               loads=[model.Load("force", [tip], abs(nominal) * A, [0, 0, 1 if nominal > 0 else -1])])
        lam, lt = reference(*model.hyper_params(st), nominal)
        true = nominal / lt ** 2
        print(f"{tag} reference: axial stretch {lam:.6f}, lateral stretch {lt:.6f}, true stress {true:.5f} MPa")
        names = [n for n in solvers.available_for(st) if not which or n in which]
        if len(names) < 2 and not which:
            print(f"{tag} only {names} available - two solvers are required  FAIL")
            ok = False
        got = {}
        for name in names:
            r = solvers.run(name, st, m, os.path.join(OUT, f"{tag}_{name}"))
            d = float(r.disp[m.face_nodes([tip]), 2].mean())
            w = float(r.disp[m.face_nodes([px]), 0].mean())
            vm = float(np.median(r.vm)) if r.vm is not None else float("nan")
            rz = float(abs(r.reaction[2])) if r.reaction is not None else float("nan")
            e = [(d - L * (lam - 1)) / (L * (lam - 1)) * 100, (w - 10 * (lt - 1)) / (10 * (lt - 1)) * 100,
                 (vm - abs(true)) / abs(true) * 100, (rz - abs(nominal) * A) / (abs(nominal) * A) * 100]
            good = abs(e[0]) < 1 and abs(e[1]) < 1 and abs(e[2]) < 1 and abs(e[3]) < 0.1
            ok &= bool(good)
            got[name] = d
            print(f"{tag} {name:9s} end displacement {d:.4f} mm ({e[0]:+.3f} %)  lateral {w:.4f} mm ({e[1]:+.3f} %)  "
                  f"true stress {vm:.4f} MPa ({e[2]:+.3f} %)  reaction {rz:.3f} N ({e[3]:+.4f} %)  "
                  f"{'PASS' if good else 'FAIL'}  [{r.seconds:.1f} s]")
        if len(got) >= 2:
            v = list(got.values())
            sp = (max(v) - min(v)) / max(abs(x) for x in v) * 100
            good = sp < 1
            ok &= good
            print(f"{tag} solvers agree within {sp:.3f} %  {'PASS' if good else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
