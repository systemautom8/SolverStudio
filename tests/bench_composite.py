"""Composite (orthotropic) benchmarks. CFRP UD: E1 135, E2 = E3 10, nu12 = nu13 0.3, nu23 0.45, G12 = G13 5, G23 3.45 GPa.

K1 uniaxial (rollers on x = -5, y = -5, z = 0), sigma = 100 MPa along z:
   a) fibres along z: end displacement = sigma L / E1 = 0.074074 mm; lateral contraction u_x(x=+5) = -nu12 sigma/E1 * 10
   b) fibres along x, axis 2 = z: end displacement = sigma L / E2 = 1.0 mm
K2 slender cantilever 10 x 10 x 300 mm, fibres along z, tip force 10 N along -y:
   Timoshenko: F L^3 / (3 E1 I) + F L / (k G13 A), k = 5/6 -> 0.80000 + 0.00720 = 0.80720 mm. Tolerance 2 %.
All enabled solvers must also agree with each other within 0.5 %.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, ortho  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "composite")
MAT = materials.Material("cfrp", 1600, 135.0, 0.3, 0, 0, 0).to_dict()
CF = dict(ortho.PRESETS["CFRP UD (T300/epoxy-like)"])


def main():
    ok = True
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0},
                          "mesh2", 2.5, 0.5, os.path.join(OUT, "bar"))
    root, tip = m.find_face([0, 0, 0]), m.find_face([0, 0, 100])
    sx, sy, px = m.find_face([-5, 0, 50]), m.find_face([0, -5, 50]), m.find_face([5, 0, 50])
    fx = [model.Fixture("fix_z", [root]), model.Fixture("fix_x", [sx]), model.Fixture("fix_y", [sy])]
    for tag, d1, d2, exact in (("K1a", [0, 0, 1], [1, 0, 0], 100 * 100 / 135000), ("K1b", [1, 0, 0], [0, 0, 1], 100 * 100 / 10000)):
        o = dict(CF, dir1=d1, dir2=d2)
        st = model.StructStudy(type="static", material=MAT, ortho=o, fixtures=fx,
                               loads=[model.Load("force", [tip], 100 * 100.0, [0, 0, 1])])
        vals = []
        for name in solvers.available_for(st):
            r = solvers.run(name, st, m, os.path.join(OUT, f"{tag}_{name}"))
            d = r.disp[m.face_nodes([tip]), 2].mean()
            e = (d - exact) / exact * 100
            good = abs(e) < 0.5
            ok &= good
            vals.append(d)
            extra = ""
            if tag == "K1a":
                ux = r.disp[m.face_nodes([px]), 0].mean()
                ex = -0.3 * 100 / 135000 * 10
                extra = f"  u_x(+5) {ux:.6f} (exact {ex:.6f})"
                good = abs(ux - ex) / abs(ex) < 0.01
                ok &= good
            print(f"{tag} {name:10s} end displacement {d:.6f} mm (exact {exact:.6f}, {e:+.3f} %){extra}  "
                  f"{'PASS' if good else 'FAIL'}")
    m2 = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 300}, "scale_to_mm": 1.0},
                           "mesh2", 3.0, 0.5, os.path.join(OUT, "beam"))
    r2, t2 = m2.find_face([0, 0, 0]), m2.find_face([0, 0, 300])
    I = 10 ** 4 / 12
    th = 10 * 300 ** 3 / (3 * 135000 * I) + 10 * 300 / (5 / 6 * 5000 * 100)
    st = model.StructStudy(type="static", material=MAT, ortho=dict(CF, dir1=[0, 0, 1], dir2=[1, 0, 0]),
                           fixtures=[model.Fixture("fixed", [r2])], loads=[model.Load("force", [t2], 10.0, [0, -1, 0])])
    vals = []
    for name in solvers.available_for(st):
        r = solvers.run(name, st, m2, os.path.join(OUT, f"K2_{name}"))
        d = -r.disp[m2.face_nodes([t2]), 1].mean()
        e = (d - th) / th * 100
        vals.append(d)
        good = abs(e) < 2
        ok &= good
        print(f"K2 {name:10s} tip {d:.5f} mm (Timoshenko {th:.5f}, {e:+.2f} %)  {'PASS' if good else 'FAIL'}")
    agree = (max(vals) - min(vals)) / max(vals) < 0.005
    ok &= agree
    print(f"K2 solvers agree within {(max(vals) - min(vals)) / max(vals) * 100:.3f} %  {'PASS' if agree else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
