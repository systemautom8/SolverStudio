"""Composite (orthotropic) benchmarks. CFRP UD: E1 135, E2 = E3 10, nu12 = nu13 0.3, nu23 0.45, G12 = G13 5, G23 3.45 GPa.

K1 uniaxial (rollers on x = -5, y = -5, z = 0), sigma = 100 MPa along z:
   a) fibres along z: end displacement = sigma L / E1 = 0.074074 mm; lateral contraction u_x(x=+5) = -nu12 sigma/E1 * 10
   b) fibres along x, axis 2 = z: end displacement = sigma L / E2 = 1.0 mm
   (what the engineering constants mean: A. T. Nettles, Basic Mechanics of Laminated Composite Plates, NASA RP-1351, 1994,
   eq. 5; https://ntrs.nasa.gov/api/citations/19950009349/downloads/19950009349.pdf)
K2 slender cantilever 10 x 10 x 300 mm, fibres along z, tip force 10 N along -y:
   Timoshenko: F L^3 / (3 E1 I) + F L / (k G13 A), k = 5/6 -> 0.80000 + 0.00720 = 0.80720 mm. Tolerance 2 %.
   (Timoshenko-Ehrenfest beam theory, example of the cantilever, https://en.wikipedia.org/wiki/Timoshenko-Ehrenfest_beam_theory)
All enabled solvers must also agree with each other within 0.5 %.
Added on 2026-12-25, limits set before the first run (05:25):
K2 on two meshes, and the force the root carries: 10 N within 0.1 % (equilibrium holds for any stiffness and any mesh; what is
   left is the solvers' own tolerance).
K3 the same beam vibrating while it is pulled with its buckling load or pressed with half of it (Pre-stress): first frequency /
   first frequency without the load, on both meshes. Reference: F. J. Shaker, Effect of Axial Load on Mode Shapes and
   Frequencies of Beams, NASA TN D-8109, 1975, eqs. 10 and 15d (clamped-free beam)
   (https://ntrs.nasa.gov/api/citations/19760006440/downloads/19760006440.pdf). Tolerance 1 %: what the program accepts between
   two solvers; beam theory leaves out the shear, which lowers the buckling load of this beam by 0.7 %.
"""
import os
import sys

import numpy as np
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, ortho  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "composite")
MAT = materials.Material("cfrp", 1600, 135.0, 0.3, 0, 0, 0).to_dict()
CF = dict(ortho.PRESETS["CFRP UD (T300/epoxy-like)"])


def beam_hz(E, I, rhoA, L, P):
    """[Shaker] eqs. 10, 15d: first frequency (Hz) of a cantilever pressed with P (N; negative = pulled)."""
    k2 = P * L * L / (E * I)

    def char(b):
        r = np.sqrt(k2 * k2 / 4 + b ** 4)
        a1, a2 = np.sqrt(r - k2 / 2), np.sqrt(r + k2 / 2)
        return 2 * b ** 4 + (2 * b ** 4 + k2 * k2) * np.cosh(a1) * np.cos(a2) - b * b * k2 * np.sinh(a1) * np.sin(a2)
    b = np.linspace(0.05, 3.5, 2000)
    i = int(np.flatnonzero(np.diff(np.sign([char(x) for x in b])))[0])
    return brentq(char, b[i], b[i + 1]) ** 2 / L ** 2 * np.sqrt(E * I / rhoA) / (2 * np.pi)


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
    I = 10 ** 4 / 12
    th = 10 * 300 ** 3 / (3 * 135000 * I) + 10 * 300 / (5 / 6 * 5000 * 100)
    o = dict(CF, dir1=[0, 0, 1], dir2=[1, 0, 0])
    Pcr = np.pi ** 2 * 135000 * I / (4 * 300 ** 2)
    rhoA = float(CF.get("density") or MAT["density"]) * 1e-12 * 100
    for size in (5.0, 3.0):
        m2 = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 300}, "scale_to_mm": 1.0},
                               "mesh2", size, 0.5, os.path.join(OUT, f"beam{size:g}"))
        r2, t2 = m2.find_face([0, 0, 0]), m2.find_face([0, 0, 300])
        fix = [model.Fixture("fixed", [r2])]
        st = model.StructStudy(type="static", material=MAT, ortho=o, fixtures=fix,
                               loads=[model.Load("force", [t2], 10.0, [0, -1, 0])])
        vals = []
        for name in solvers.available_for(st):
            r = solvers.run(name, st, m2, os.path.join(OUT, f"K2_{name}"))
            d = -r.disp[m2.face_nodes([t2]), 1].mean()
            e = (d - th) / th * 100
            vals.append(d)
            R = float(np.linalg.norm(r.reaction))
            good = abs(e) < 2 and abs(R / 10.0 - 1) < 1e-3
            ok &= good
            print(f"K2 {size:g} mm {name:10s} tip {d:.5f} mm (Timoshenko {th:.5f}, {e:+.2f} %), force at the root {R:.5f} N "
                  f"(10)  {'PASS' if good else 'FAIL'}")
        agree = (max(vals) - min(vals)) / max(vals) < 0.005
        ok &= agree
        print(f"K2 {size:g} mm solvers agree within {(max(vals) - min(vals)) / max(vals) * 100:.3f} %  {'PASS' if agree else 'FAIL'}")
        f0 = {}
        for what, P in (("no load", 0.0), ("pulled with the buckling load", -Pcr), ("pressed with half of it", Pcr / 2)):
            want = beam_hz(135000, I, rhoA, 300.0, P) / beam_hz(135000, I, rhoA, 300.0, 0.0)
            st = model.StructStudy(type="frequency", material=MAT, ortho=o, fixtures=fix, n_modes=2, prestress=bool(P),
                                   loads=[model.Load("force", [t2], abs(P), [0, 0, 1.0 if P < 0 else -1.0])] if P else [])
            names, res = solvers.available_for(st), []
            for name in names:
                res.append(solvers.run(name, st, m2, os.path.join(OUT, f"K3_{name}")))
                f = res[-1].freqs[0]
                if not P:
                    f0[name] = f
                    continue
                good = abs(f / f0[name] / want - 1) < 0.01
                ok &= good
                print(f"K3 {size:g} mm {name:10s} {what}: {f:.3f} Hz, {f / f0[name]:.4f} of the unloaded beam's {f0[name]:.3f} "
                      f"(beam theory {want:.4f}, {(f / f0[name] / want - 1) * 100:+.2f} %)  {'PASS' if good else 'FAIL'}")
            v = solvers.verdict(st, res)[0]
            good = v == "verified" and len(res) >= 2
            ok &= good
            print(f"K3 {size:g} mm {what}: verdict {v} ({len(res)} solvers)  {'PASS' if good else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
