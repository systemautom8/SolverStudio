"""Acoustic response benchmarks (plane waves in a 20 x 20 x 500 mm air duct, c 343 m/s, rho 1.204 kg/m^3).

H1 piston at z = 0 (v0 = 1 mm/s), rigid end at z = L:  |p(z)| = rho c v0 |cos k(L - z) / sin kL|
H2 piston at z = 0, anechoic end at z = L:            |p(z)| = rho c v0 = 0.41299 Pa (no reflection)
H3 piston at z = 0, open end (p = 0) at z = L:         |p(z)| = rho c v0 |sin k(L - z) / cos kL|
Probe at z = 250 mm (centre line); frequencies 100, 250, 500, 800, 1200 Hz (resonances at n x 343 Hz avoided).
Tolerance 1 % against the exact solution, solvers within 2 % of each other.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "acoustic_harm")
MAT = materials.Material("air", 1.204, 1.0, 0.3, 0, 0, 0).to_dict()
FREQS = [100.0, 250.0, 500.0, 800.0, 1200.0]


def main():
    ok = True
    c, rho, v0, L, z = 343.0, 1.204, 0.001, 0.5, 0.25
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 20, "y": 20, "z": 500}, "scale_to_mm": 1.0},
                          "mesh2", 8.0, 0.5, os.path.join(OUT, "duct"))
    a, b = m.find_face([0, 0, 0]), m.find_face([0, 0, 500])
    exact = {
        "H1": lambda k: rho * c * v0 * abs(math.cos(k * (L - z)) / math.sin(k * L)),
        "H2": lambda k: rho * c * v0,
        "H3": lambda k: rho * c * v0 * abs(math.sin(k * (L - z)) / math.cos(k * L)),
    }
    fx = {"H1": [], "H2": [model.Fixture("absorbing", [b])], "H3": [model.Fixture("open", [b])]}
    for tag in ("H1", "H2", "H3"):
        res = []
        for f in FREQS:
            pass
        st = model.StructStudy(type="acoustic_harm", material=MAT, fixtures=fx[tag],
                               loads=[model.Load("velocity", [a], v0)], probe=[0.0, 0.0, 250.0])
        allp = {}
        for name in solvers.available_for(st):
            ps = []
            for f in FREQS:
                st.f_start = st.f_end = f
                st.n_freq = 1
                r = solvers.run(name, st, m, os.path.join(OUT, f"{tag}_{name}_{int(f)}"))
                ps.append(r.pprobe[0])
            allp[name] = ps
            ex = [exact[tag](2 * math.pi * f / c) for f in FREQS]
            err = [abs(p - e) / e * 100 for p, e in zip(ps, ex)]
            good = max(err) < 1.0
            ok &= good
            print(f"{tag} {name:10s} |p| " + " ".join(f"{p:.5f}" for p in ps) + "  exact " +
                  " ".join(f"{e:.5f}" for e in ex) + f"  worst {max(err):.3f} %  {'PASS' if good else 'FAIL'}")
        v = np.array(list(allp.values()))
        sp = float((np.ptp(v, axis=0) / v.max(axis=0)).max())
        good = len(allp) >= 2 and sp < 0.02
        ok &= good
        print(f"{tag} solvers agree within {sp * 100:.3f} %  {'PASS' if good else 'FAIL'}")
    # sweep through the GUI path (one run, 5 frequencies) and SPL
    st = model.StructStudy(type="acoustic_harm", material=MAT, loads=[model.Load("velocity", [a], v0)],
                           probe=[0.0, 0.0, 250.0], f_start=100, f_end=1100, n_freq=5)
    rs = [solvers.run(n, st, m, os.path.join(OUT, f"sweep_{n}")) for n in solvers.available_for(st)]
    status = solvers.verdict(st, rs)[0]
    print("sweep freqs", rs[0].freqs, "SPL dB", np.round(model.spl_db(rs[0].pprobe), 2), "verdict", status)
    ok &= status == "verified"
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
