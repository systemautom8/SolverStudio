"""Fatigue crack growth (structural/fracture.py grow, Paris law) against the handbook K(a) integrated directly.

Centre-cracked strip of bench_fracture FR1 (half-width b = 20 mm, plane strain, 100 MPa), crack half-length grown
from 4 mm to 10 mm in 4 steps of 1.5 mm (a/b 0.2 -> 0.5). Reference K(a): the Rooke & Cartwright formula of FR1.
Paris constants made up for the arithmetic (NOT material data): C = 1e-8 mm/cycle per (MPa sqrt(m))^m, m = 3, R = 0.1.
    CG1  no solver: paris_cycles() with the handbook K at 5 lengths against scipy.integrate.quad of
         da / (C dK^m) with the handbook K - tests the interpolation and the integration (0.2 %).
    CG2  K_I at every crack length from the re-cut, re-meshed model, each solver, within 1.5 % of the formula;
         the grown strip is free and the fixture is on the remaining ligament only (checked on the mesh).
    CG3  cycles to grow 4 -> 10 mm within 5 % of the direct integration (cycles go with K^-3: 1 % in K = 3 %).
    CG4  with a toughness K_c = 20 MPa sqrt(m): growth ends where K reaches it; that crack length within 2 % of
         the formula's, the cycles to it within 5 %.
    CG5  the solvers agree with each other within 1 % on the cycles.
"""
import math
import os
import sys

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, fracture  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "crack_growth")
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
A0, B, H, T, SIG = 4.0, 20.0, 40.0, 2.0, 100.0
C, M, R, KC = 1e-8, 3.0, 0.1, 20.0
STEPS, DA = 4, 1.5


def k_ref(a):
    al = a / B
    return SIG * math.sqrt(math.pi * a) * (1 - al / 2 + 0.326 * al ** 2) / math.sqrt(1 - al) * fracture.MPA_SQRT_M


def n_ref(a0, a1):
    return quad(lambda a: 1.0 / (C * ((1 - R) * k_ref(a)) ** M), a0, a1)[0]


def main(which=None):
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)

    a_end = A0 + STEPS * DA
    depths = A0 + DA * np.arange(STEPS + 1)
    Nq = n_ref(A0, a_end)
    N, _e, _w = fracture.paris_cycles(depths, [k_ref(a) for a in depths], C, M, R)
    check("CG1", abs(N[-1] - Nq) / Nq < 0.002, f"interpolation + integration: {N[-1]:,.0f} cycles against {Nq:,.0f} by "
          f"direct quadrature ({(N[-1] - Nq) / Nq * 100:+.3f} %)")
    a_kc = brentq(lambda a: k_ref(a) - KC, A0, a_end)
    N2, e2, w2 = fracture.paris_cycles(depths, [k_ref(a) for a in depths], C, M, R, KC)
    check("CG1", w2 == "toughness" and abs(e2 - a_kc) / a_kc < 0.005 and abs(N2[-1] - n_ref(A0, a_kc)) / n_ref(A0, a_kc) < 0.005,
          f"with K_c {KC:g}: stops at {e2:.4f} mm (formula {a_kc:.4f}) after {N2[-1]:,.0f} cycles ({n_ref(A0, a_kc):,.0f})")

    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True,
           "dims": {"parts": [{"kind": "box", "p0": [0, 0, 0], "size": [A0, H, T]},
                              {"kind": "box", "p0": [A0, 0, 0], "size": [B - A0, H, T]}]}}
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "geometry"))
    f = tess.find_face
    lig = f([(A0 + B) / 2, 0, T / 2])
    crack = {"faces": [f([A0 / 2, 0, T / 2])], "ligament": [lig], "radius": 0.0, "state": "plane_strain",
             "growth": {"steps": STEPS, "da": DA, "C": C, "m": M, "R": R, "Kc": 0.0}}
    top = [f([A0 / 2, H, T / 2]), f([(A0 + B) / 2, H, T / 2])]
    zf = [f([A0 / 2, H / 2, 0]), f([(A0 + B) / 2, H / 2, 0]), f([A0 / 2, H / 2, T]), f([(A0 + B) / 2, H / 2, T])]
    st = model.StructStudy(name="CG", type="static", material=MAT, crack=crack,
                           fixtures=[model.Fixture("fix_y", [lig]), model.Fixture("fix_x", [f([0, H / 2, T / 2])]),
                                     model.Fixture("fix_z", zf)],
                           loads=[model.Load("force", top, SIG * B * T, [0, 1, 0])])
    fracture.check(st, tess)
    # the cut on the mesh: strip free, fixture nodes only on the remaining ligament
    extra, c2 = fracture.advanced(tess, crack, 3.0, 1.2)
    m = mesher.run_mesher(dict(geo, **extra), "mesh2", 2.0, 0.4, os.path.join(OUT, "cutcheck"))
    xs = m.nodes[m.face_nodes([lig + mesher.GROW_OFFSET])][:, 0]
    xl = m.nodes[m.face_nodes([lig])][:, 0]
    check("CG2", abs(xs.min() - A0) < 1e-9 and abs(xs.max() - (A0 + 3)) < 1e-9 and abs(xl.min() - (A0 + 3)) < 1e-9
          and c2["faces"] == [crack["faces"][0], lig + mesher.GROW_OFFSET],
          f"crack advanced 3 mm: free strip x = {xs.min():g}..{xs.max():g} mm, held ligament x = {xl.min():g}..{xl.max():g} mm")
    names = [n for n in solvers.available_for(st) if (not which and n in ("scikit-fem", "CalculiX")) or (which and n in which)]
    if len(names) < 2 and not which:
        check("CG5", False, f"only {names} available - two solvers are required")
    got = {}
    for name in names:
        g = fracture.grow(st, geo, tess, os.path.join(OUT, name), name, 2.0,
                          log=lambda s: print(s, flush=True))
        got[name] = g
        ek = [(k - k_ref(a)) / k_ref(a) * 100 for a, k in zip(g["depth"], g["K"])]
        check("CG2", max(abs(e) for e in ek) < 1.5 and np.allclose(g["depth"], depths, atol=1e-6) and g["path_spread"].max() < 0.02,
              f"{name:10s} K_I at a = {', '.join(f'{a:g}' for a in g['depth'])} mm: {', '.join(f'{k:.3f}' for k in g['K'])} "
              f"MPa sqrt(m); against the formula {', '.join(f'{e:+.2f} %' for e in ek)}")
        en = (g["cycles"][-1] - Nq) / Nq * 100
        check("CG3", abs(en) < 5 and g["reason"] == "steps", f"{name:10s} {g['cycles'][-1]:,.0f} cycles from {A0:g} to {a_end:g} mm "
              f"(direct integration of the formula {Nq:,.0f}, {en:+.2f} %)")
        Nk, ek2, wk = fracture.paris_cycles(g["depth"], g["K"], C, M, R, KC)
        check("CG4", wk == "toughness" and abs(ek2 - a_kc) / a_kc < 0.02 and abs(Nk[-1] - n_ref(A0, a_kc)) / n_ref(A0, a_kc) < 0.05,
              f"{name:10s} K_c {KC:g}: fracture at a = {ek2:.3f} mm (formula {a_kc:.3f}) after {Nk[-1]:,.0f} cycles "
              f"({n_ref(A0, a_kc):,.0f})")
    if len(got) >= 2:
        v = [g["cycles"][-1] for g in got.values()]
        check("CG5", (max(v) - min(v)) / max(v) < 0.01, f"solvers agree within {(max(v) - min(v)) / max(v) * 100:.3f} % on the cycles")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
