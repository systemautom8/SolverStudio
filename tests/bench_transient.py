"""Transient benchmarks.

TT1 transient conduction: steel bar 10 x 10 x 100 mm (k 50 W/mK, rho 7850, cp 460 -> alpha 1.3846e-5 m^2/s), initially
    20 C, both ends suddenly held at 120 C, sides insulated. Exact (Fourier series, slab of thickness L):
       T_centre(t) = T1 + (T0 - T1) (4/pi) sum_n (-1)^n / (2n+1) exp(-(2n+1)^2 pi^2 alpha t / L^2)
    at t = 30 s and t = 60 s. Backward Euler, 200 steps: tolerance 1 % of the temperature rise; solvers within 1 %.
    Heat flowing in through the two held ends at 60 s: Q = 2 A k (T1 - T0) (4/L) sum_n exp(-(2n+1)^2 pi^2 alpha t / L^2)
    (the x-derivative of the same series at x = 0), tolerance 3 % (backward Euler + the mesh at the face).
    Regression for 2026-12-13: the transient heat flow left out the heat stored over the last step.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "transient")
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()


def centre_exact(t, T0=20.0, T1=120.0, L=0.1, alpha=50.0 / (7850.0 * 460.0)):
    s = sum((-1) ** n / (2 * n + 1) * np.exp(-(2 * n + 1) ** 2 * np.pi ** 2 * alpha * t / L ** 2) for n in range(60))
    return T1 + (T0 - T1) * 4 / np.pi * s


def heat_exact(t, T0=20.0, T1=120.0, L=0.1, alpha=50.0 / (7850.0 * 460.0), k=50.0, A=1e-4):
    s = sum(np.exp(-(2 * n + 1) ** 2 * np.pi ** 2 * alpha * t / L ** 2) for n in range(60))
    return 2 * A * k * (T1 - T0) * 4 / L * s


def thermal():
    ok = True
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0},
                          "mesh2", 4.0, 0.5, os.path.join(OUT, "bar"))
    z0, z1 = m.find_face([0, 0, 0]), m.find_face([0, 0, 100])
    st = model.StructStudy(type="thermal", material=MAT, conductivity=50.0, transient=True, t_end=60.0, n_steps=200,
                           t_init=20.0, cp=460.0,
                           loads=[model.Load("temperature", [z0], 120.0), model.Load("temperature", [z1], 120.0)])
    res = []
    for name in solvers.available_for(st):
        r = solvers.run(name, st, m, os.path.join(OUT, f"TT1_{name}"))
        t = np.asarray(r.times)
        cmin = np.array([f.min() for f in r.frames])                # the centre is the coldest point
        got = {tt: float(np.interp(tt, t, cmin)) for tt in (30.0, 60.0)}
        errs = [abs(got[tt] - centre_exact(tt)) / 100.0 for tt in got]
        good = max(errs) < 0.01 and len(r.frames) >= 20 and abs(t[-1] - 60.0) < 1e-6
        eq = abs(float(r.heat) - heat_exact(60.0)) / heat_exact(60.0)
        good &= eq < 0.03
        print(f"TT1 {name:10s} heat in at 60 s {float(r.heat):.3f} W (exact {heat_exact(60.0):.3f}, {eq * 100:.2f} %)")
        ok &= good
        res.append(r)
        print(f"TT1 {name:10s} centre T(30 s) {got[30.0]:.3f} C (exact {centre_exact(30.0):.3f})  T(60 s) {got[60.0]:.3f} C "
              f"(exact {centre_exact(60.0):.3f})  {len(r.frames)} frames  {'PASS' if good else 'FAIL'}")
    v = solvers.verdict(st, res)[0] if len(res) >= 2 else "single"
    ok &= v == "verified"
    print(f"TT1 verdict {v} ({len(res)} solvers)")
    return ok


if __name__ == "__main__":
    ok = thermal()
    print("ALL PASS" if ok else "SOME FAIL")
    sys.exit(0 if ok else 1)
