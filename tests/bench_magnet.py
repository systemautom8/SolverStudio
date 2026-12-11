"""Permanent magnets (request 2026-12-10): the field along the axis - closed forms, Magpylib and the 3-D finite
elements (modules/magnetics/pm_fem.py) - and the grade data.

Closed forms (docs/research_benchmarks.md 9.1, supermagnete FAQ / Camacho & Sosa), rigid magnet in free space, z from
the pole face:
  cylinder  B = Br/2 [ (D + z) / sqrt(R^2 + (D + z)^2) - z / sqrt(R^2 + z^2) ]
  block     B = Br/pi [ atan(L W / (2 z sqrt(4 z^2 + L^2 + W^2))) - atan(L W / (2 (D + z) sqrt(4 (D + z)^2 + L^2 + W^2))) ]
Worked targets of the research (Br 1.29 T): cylinder R 5, D 10: 0.57691 T at z = 0, 0.15582 T at 5 mm; block
10 x 10 x 10: 0.56232 T at z -> 0+, 0.17387 T at 5 mm.
  G1 the closed forms reproduce those four targets (5 digits)
  G2 Magpylib = closed forms on the axis (cylinder, block, ring = outer - hole) to 1e-9
  G3 the finite elements agree with Magpylib within 1 % (normal mesh) at 0 - 20 mm wherever |B| >= 2 % of the face
     value, for a cylinder, a block and a ring
  G4 the study's grade table: Br as the datasheets give it (Arnold N42 1.315, N52 1.45, Recoma 20 0.90, 28 1.10;
     Eclipse ferrite C5 0.380)
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


def main():
    import magpylib as magpy
    from solverstudio.gui.param_domains import MagnetSpec, MAGNET_GRADES
    from solverstudio.modules.magnetics import pm_fem
    sp = MagnetSpec()
    ok = True
    rows = []

    def chk(name, good, text):
        nonlocal ok
        ok &= bool(good)
        rows.append(f"{name}: {text}  {'PASS' if good else 'FAIL'}")

    # ---- G1 the research's worked numbers
    pc = dict(sp.defaults(), shape="cylinder", d_mm=10.0, t_mm=10.0, grade="Custom", Br_T=1.29)
    pb = dict(sp.defaults(), shape="block", L_mm=10.0, W_mm=10.0, t_mm=10.0, grade="Custom", Br_T=1.29)
    c0, c5 = sp.exact_axis(pc, [0.0, 5.0])
    b0, b5 = sp.exact_axis(pb, [0.0, 5.0])
    good = all(abs(a - b) < 6e-6 for a, b in ((c0, 0.57691), (c5, 0.15582), (b0, 0.56232), (b5, 0.17387)))
    chk("G1 closed forms vs the research targets", good,
        f"cylinder {c0:.5f} / {c5:.5f} T (0.57691 / 0.15582), block {b0:.5f} / {b5:.5f} T (0.56232 / 0.17387)")
    # ---- G2 / G3
    cases = {"cylinder": dict(shape="cylinder", d_mm=10.0, t_mm=5.0),
             "block": dict(shape="block", L_mm=10.0, W_mm=10.0, t_mm=5.0),
             "ring": dict(shape="ring", d_mm=20.0, di_mm=10.0, t_mm=5.0)}
    z = np.array([0.0, 1.0, 2.0, 5.0, 10.0, 20.0])
    for name, c in cases.items():
        p = dict(sp.defaults(), grade="NdFeB N42", **c)
        mg = sp.magpy_magnet(p)
        ref = mg.getB(np.c_[np.zeros_like(z), np.zeros_like(z), p["t_mm"] / 2 + z])[:, 2]
        ex = sp.exact_axis(p, z)
        e2 = float(np.max(np.abs(ref - ex)))
        chk(f"G2 Magpylib = closed form ({name})", e2 < 1e-9, f"largest difference {e2:.2e} T")
        job = dict(sp.job(p), level=2, z_axis=z.tolist())
        r = pm_fem.solve(job)
        fem = np.asarray(r["Bz_axis"])
        judged = np.abs(ref) >= 0.02 * np.abs(ref).max()
        err = np.abs(fem - ref) / np.abs(ref).max() * 0 + np.abs(fem - ref) / np.maximum(np.abs(ref), 1e-12)
        worst = float(np.max(err[judged]))
        chk(f"G3 FEM vs Magpylib ({name}, normal mesh, {r['cells']:,} elements)", worst < 0.01,
            "  ".join(f"{zz:g} mm {a * 1e4:.1f}/{b * 1e4:.1f} G" for zz, a, b in zip(z, fem, ref)) +
            f"; worst {worst * 100:.2f} %")
    # ---- G4
    want = {"NdFeB N42": 1.315, "NdFeB N52": 1.45, "SmCo5 (Recoma 20)": 0.90, "Sm2Co17 (Recoma 28)": 1.10,
            "Ferrite C5 / Y30": 0.380}
    good = all(abs(MAGNET_GRADES[k][0] - v) < 1e-12 for k, v in want.items())
    chk("G4 grade table = datasheet Br", good, ", ".join(f"{k} {MAGNET_GRADES[k][0]}" for k in want))
    print("\n".join(rows))
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
