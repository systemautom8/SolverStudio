"""Piezoelectric / pyroelectric benchmarks (scikit-fem vs FEniCSx vs exact). PZT-5H plate 10 x 10 x 2 mm poled along
z, electrodes on the two 10 x 10 faces, free to expand (statically determinate supports). d = e C^-1 from the
same constants: d33 = 593.6 pC/N, d31 = -274.6 pC/N.

P1 actuator, 100 V across the thickness: stroke |u_z| = d33 V (independent of the thickness) = 5.936e-5 mm; lateral
   |u_x| over 10 mm = |d31| V x 10 / 2 = 1.373e-4 mm.
P2 sensor, electrodes shorted, 1 MPa on the top face (100 N): charge on an electrode |Q| = d33 F = 59.36 nC.
P3 pyroelectric, electrodes shorted, +10 K, p = -380 uC/m^2K: |Q| = |p| dT A = 380.0 nC, and the plate grows freely
   (alpha dT x 2 mm = 8.0e-5 mm).
Tolerance 0.2 % vs exact (uniform fields are represented exactly); solvers within 1 %.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, piezo  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "piezo")
MAT = materials.Material("pzt", 7500, 60.0, 0.3, 0, 0, 0).to_dict()


def main():
    ok = True
    pz = dict(piezo.PRESETS[piezo.DEFAULT])
    d = piezo.d_matrix(pz)
    d33, d31 = d[2, 2], d[2, 0]
    print(f"d33 {d33 * 1e12:.1f} pC/N, d31 {d31 * 1e12:.1f} pC/N")
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 2}, "scale_to_mm": 1.0},
                          "mesh2", 1.0, 0.5, os.path.join(OUT, "plate"))
    f = m.find_face
    bot, top, xm, ym, xp = f([0, 0, 0]), f([0, 0, 2]), f([-5, 0, 1]), f([0, -5, 1]), f([5, 0, 1])
    fx = [model.Fixture("fix_z", [bot]), model.Fixture("fix_x", [xm]), model.Fixture("fix_y", [ym])]
    V0 = [model.Load("voltage", [bot], 0.0), model.Load("voltage", [top], 0.0)]
    cases = [
        ("P1 actuator 100 V", dict(loads=[model.Load("voltage", [bot], 0.0), model.Load("voltage", [top], 100.0)]),
         {"uz": d33 * 100 * 1e3, "ux": abs(d31) * 100 / 2.0 * 10 * 1e3}),
        ("P2 sensor 100 N", dict(loads=V0 + [model.Load("pressure", [top], 1.0)]), {"Q": d33 * 100.0 * 1e9}),
        ("P3 pyroelectric +10 K", dict(loads=V0, pz_dT=10.0), {"Q": 380e-6 * 10 * 1e-4 * 1e9, "uz": 4e-6 * 10 * 2}),
    ]
    for tag, kw, exact in cases:
        st = model.StructStudy(type="piezo", material=MAT, piezo=pz, pz_dir=[0, 0, 1], fixtures=fx, **kw)
        res = []
        for name in solvers.available_for(st):
            r = solvers.run(name, st, m, os.path.join(OUT, f"{tag[:2]}_{name}"))
            got = {"uz": abs(r.disp[m.face_nodes([top]), 2].mean()), "ux": abs(r.disp[m.face_nodes([xp]), 0].mean()),
                   "Q": abs(r.charges[0]) * 1e9 if r.charges else float("nan")}
            err = max(abs(got[k] - ex) / ex for k, ex in exact.items())
            bal = abs(sum(r.charges)) / (abs(r.charges[0]) or 1) if r.charges and len(r.charges) == 2 else 0.0
            good = err < 0.002 and (bal < 1e-6 or "Q" not in exact)
            ok &= good
            res.append(r)
            print(f"{tag:22s} {name:10s} " + "  ".join(f"{k} {got[k]:.5g} (exact {ex:.5g})" for k, ex in exact.items())
                  + (f"  charge balance {bal:.1e}" if "Q" in exact else "") + f"  {'PASS' if good else 'FAIL'}")
        v = solvers.verdict(st, res)[0] if len(res) >= 2 else "single"
        ok &= v == "verified"
        print(f"{tag:22s} verdict {v} ({len(res)} solvers)")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
