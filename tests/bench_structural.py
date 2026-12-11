"""Structural benchmarks, run on every available solver.

C1 cantilever 10 x 10 x 100 mm, steel E = 200 GPa, nu = 0.3, fixed at z = 0, 100 N along -Y spread
   over the free end.   Tip deflection (Timoshenko beam): FL^3/(3EI) + FL/(kGA), k = 5/6
   = 0.2000 + 0.0016 = 0.2016 mm.  Reaction = 100 N.
C2 same beam, frequency: first bending f1 = (1.8751^2 / 2 pi) sqrt(EI / (rho A L^4)) = 815.6 Hz
   (Euler-Bernoulli; shear/rotary inertia lower it by ~0.5 % at L/h = 10). Two equal bending modes.
Tolerances: 2 % (displacement), 2 % (frequency) with quadratic tetrahedra.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "structural")
STEEL = dict(materials.Material("bench steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict())


def beam_mesh(size=2.5):
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0},
                          "mesh2", size, 0.5, os.path.join(OUT, "mesh"))
    return m


def main(which=None):
    m = beam_mesh()
    root, tip = m.find_face([0, 0, 0]), m.find_face([0, 0, 100])
    E, nu, L, b = 200000.0, 0.3, 100.0, 10.0
    I = b ** 4 / 12
    G = E / (2 * (1 + nu))
    d_th = 100 * L ** 3 / (3 * E * I) + 100 * L / (5 / 6 * G * b * b)
    rho = 7850e-12
    f_th = 1.8751 ** 2 / (2 * math.pi) * math.sqrt(E * I / (rho * b * b * L ** 4))
    ok = True
    rows = []
    for name in solvers.available("static"):
        if which and name not in which:
            continue
        st = model.StructStudy(name="C1", type="static", material=STEEL,
                               fixtures=[model.Fixture("fixed", [root])],
                               loads=[model.Load("force", [tip], 100.0, [0, -1, 0])])
        r = solvers.run(name, st, m, os.path.join(OUT, f"C1_{name}"))
        tipn = m.face_nodes([tip])
        d = -r.disp[tipn, 1].mean()
        e = (d - d_th) / d_th * 100
        rr = np.linalg.norm(r.reaction) if r.reaction is not None else float("nan")
        good = abs(e) < 2 and abs(rr - 100) < 0.5
        ok &= good
        rows.append(f"C1 {name:10s} tip {d:.5f} mm (theory {d_th:.5f}, {e:+.2f} %)  reaction {rr:.3f} N  "
                    f"{'PASS' if good else 'FAIL'}  [{r.seconds:.1f} s]")
    for name in solvers.available("frequency"):
        if which and name not in which:
            continue
        st = model.StructStudy(name="C2", type="frequency", material=STEEL,
                               fixtures=[model.Fixture("fixed", [root])], n_modes=4)
        r = solvers.run(name, st, m, os.path.join(OUT, f"C2_{name}"))
        f1, f2 = r.freqs[0], r.freqs[1]
        e = (f1 - f_th) / f_th * 100
        good = abs(e) < 2 and abs(f2 - f1) / f1 < 0.01
        ok &= good
        rows.append(f"C2 {name:10s} f1 {f1:.1f} Hz f2 {f2:.1f} Hz (theory {f_th:.1f}, {e:+.2f} %)  "
                    f"{'PASS' if good else 'FAIL'}  [{r.seconds:.1f} s]")
    # C3 buckling: fixed-free column, 1000 N compression on the free end
    Pe = math.pi ** 2 * E * I / (4 * L ** 2)
    Pcr = Pe / (1 + Pe / (5 / 6 * G * b * b))          # Engesser shear correction
    fac_th = Pcr / 1000.0
    for name in solvers.available("buckling"):
        if which and name not in which:
            continue
        st = model.StructStudy(name="C3", type="buckling", material=STEEL,
                               fixtures=[model.Fixture("fixed", [root])],
                               loads=[model.Load("force", [tip], 1000.0, [0, 0, -1])], n_buckling=2)
        r = solvers.run(name, st, m, os.path.join(OUT, f"C3_{name}"))
        e = (r.factors[0] - fac_th) / fac_th * 100
        good = abs(e) < 2
        ok &= good
        rows.append(f"C3 {name:10s} buckling factor {r.factors[0]:.3f} (theory {fac_th:.3f}, {e:+.2f} %)  "
                    f"{'PASS' if good else 'FAIL'}  [{r.seconds:.1f} s]")
    # C4 steady conduction: 100 degC at z = 0, 0 degC at z = 100, k = 50 W/mK  ->  Q = k A dT / L = 5 W
    for name in solvers.available("thermal"):
        if which and name not in which:
            continue
        st = model.StructStudy(name="C4", type="thermal", material=STEEL, conductivity=50.0,
                               loads=[model.Load("temperature", [root], 100.0), model.Load("temperature", [tip], 0.0)])
        r = solvers.run(name, st, m, os.path.join(OUT, f"C4_{name}"))
        q = r.heat
        mid = np.argmin(np.abs(m.nodes[:, 2] - 50) + np.abs(m.nodes[:, 0]) + np.abs(m.nodes[:, 1]))
        tm = r.temp[mid]
        good = abs(q - 5.0) < 0.01 and abs(tm - (100 - m.nodes[mid, 2])) < 1e-4   # CalculiX .dat prints 7 significant digits
        ok &= good
        rows.append(f"C4 {name:10s} heat {q:.4f} W (theory 5.0000)  T(z={m.nodes[mid, 2]:.4f}) {tm:.4f} degC (exact {100 - m.nodes[mid, 2]:.4f})  "
                    f"{'PASS' if good else 'FAIL'}  [{r.seconds:.1f} s]")
    print(m.summary())
    print("\n".join(rows))
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
