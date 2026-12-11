"""Melting with latent heat against the exact one-phase Stefan (Neumann) solution (request 2026-12-10: "an actual view
should only draw state the solver actually computed ... latent heat ... Stefan problem benchmark").

A bar 100 x 4 x 4 mm, solid at its melting point Tm = 1000 degC; at t = 0 the end x = -50 is raised to Tw = 1200 degC;
all other faces insulated. rho 7000 kg/m3, k 50 W/m K (both phases), c 500 J/kg K, L 250 kJ/kg (round numbers, not a
real metal: the test is of the method). Stefan number St = c (Tw - Tm) / L = 0.4. Exact (Neumann 1860s; e.g.
Carslaw & Jaeger, Conduction of Heat in Solids, 11.2): melt front s(t) = 2 lambda sqrt(alpha t) with
lambda exp(lambda^2) erf(lambda) = St / sqrt(pi); liquid temperature
T = Tw - (Tw - Tm) erf(x / (2 sqrt(alpha t))) / erf(lambda).
  S1 front position at t = 20, 40, 60 s (from the computed liquid volume / cross-section) within 2 %
  S2 the temperature halfway into the melt at 60 s within 1 % of (Tw - Tm)
  S3 the solvers agree (front within 1 %)
The melting point is spread over 1 K (pc_interval): 0.5 % of the superheat.
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402
from scipy.special import erf  # noqa: E402

from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "stefan")
RHO, K, C, LAT, TM, TW = 7000.0, 50.0, 500.0, 250e3, 1000.0, 1200.0


def exact(t):
    st = C * (TW - TM) / LAT
    lam = brentq(lambda x: x * math.exp(x * x) * math.erf(x) - st / math.sqrt(math.pi), 1e-6, 5.0)
    alpha = K / (RHO * C) * 1e6                        # mm^2 / s
    return lam, alpha, 2 * lam * math.sqrt(alpha * t)


def main(args):
    which = [a for a in args if not a.startswith("-")]
    geo = {"kind": "box", "path": "", "dims": {"x": 100, "y": 4, "z": 4}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", 1.0, 0.5, os.path.join(OUT, "bar"))
    mat = materials.Material("Stefan test metal", RHO, 100.0, 0.3, 0, 0, 0).to_dict()
    mat.update(k_wmk=K, latent_heat=LAT, t_solidus=TM, t_liquidus=TM)
    st = model.StructStudy(name="stefan", type="thermal", material=mat, conductivity=K, quadratic=True)
    st.transient, st.t_end, st.n_steps, st.cp = True, 60.0, int(os.environ.get("STEFAN_STEPS", "600")), C
    st.phase_change, st.pc_interval = True, 1.0
    ts = TM - 0.5
    st.t_init = ts                                     # solid at the start of melting
    st.loads = [model.Load("temperature", [m.find_face([-50, 0, 2])], TW)]
    names = [n for n in solvers.available_for(st) if not which or n in which]
    P = m.nodes
    X = P[m.tets[:, :4]]
    vol = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6
    area = 16.0
    ok = True
    fronts = {}
    for n in names:
        try:
            r = solvers.run(n, st, m, os.path.join(OUT, n.replace(" ", "_")))
        except Exception as e:  # noqa: BLE001
            print(f"{n}: FAILED {e}  FAIL", flush=True)
            ok = False
            continue
        if r.liquid_frames is None:
            print(f"{n}: no liquid fraction in the result  FAIL", flush=True)
            ok = False
            continue
        times = np.asarray(r.times)
        errs = []
        for tq in (20.0, 40.0, 60.0):
            i = int(np.argmin(np.abs(times - tq)))
            fe_ = np.asarray(r.liquid_frames[i])[m.tets[:, :4]].mean(axis=1)
            s_num = float((fe_ * vol).sum() / area)
            s_ex = exact(times[i])[2]
            errs.append((times[i], s_num, s_ex, s_num / s_ex - 1))
        fronts[n] = errs[-1][1]
        good = all(abs(e[3]) < 0.02 for e in errs)
        ok &= good
        print(f"S1 {n}: front " + "; ".join(f"t {t:g} s: {a:.3f} mm (exact {b:.3f}, {e * 100:+.2f} %)"
                                        for t, a, b, e in errs) + f"  {'PASS' if good else 'FAIL'}", flush=True)
        lam, alpha, s = exact(times[-1])
        xq = s / 2                                     # halfway into the melt from the hot end
        T_ex = TW - (TW - TM) * math.erf(xq / (2 * math.sqrt(alpha * times[-1]))) / math.erf(lam)
        sel = np.abs(P[:, 0] - (-50 + xq)) < 0.6
        T_num = float(np.asarray(r.frames[-1])[sel].mean())
        e2 = (T_num - T_ex) / (TW - TM)
        good = abs(e2) < 0.01
        ok &= good
        print(f"S2 {n}: T at {xq:.2f} mm into the melt {T_num:.2f} degC (exact {T_ex:.2f}, {e2 * 100:+.2f} % of the "
              f"superheat)  {'PASS' if good else 'FAIL'}", flush=True)
    if len(fronts) >= 2:
        v = list(fronts.values())
        sp = (max(v) - min(v)) / max(v)
        good = sp < 0.01
        ok &= good
        print(f"S3 solvers agree on the front at 60 s within {sp * 100:.3f} %: {fronts}  {'PASS' if good else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
