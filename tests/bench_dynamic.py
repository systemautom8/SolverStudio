"""Dynamics-over-time benchmarks: cantilever with a transverse tip force that follows a time function.

Steel cantilever 10 x 10 x 200 mm (E 200 GPa, nu 0.3, rho 7850 kg/m^3), fixed at z = 0, force 10 N in +x on the tip
face. Reference: Euler-Bernoulli modal series for the tip (8 modes). With mass-normalised modes the tip value is
phi_n(L)^2 = 4 / (rho A L) for every mode, so the static tip deflection F L^3 / (3 E I) splits into the modal
shares c_n = 12 / (beta_n L)^4 (0.9707, 0.0247, 0.0032, ...), and
    u_tip(t) / u_static = sum_n c_n q_n(t),   q_n'' + 2 zeta_n w_n q_n' + w_n^2 q_n = w_n^2 g(t),  q_n(0) = q_n'(0) = 0,
    w_n = (beta_n L)^2 sqrt(E I / (rho A L^4)),  Rayleigh damping zeta_n = alpha / (2 w_n) + beta w_n / 2.
The q_n are integrated to 1e-10 (they are exact for the beam model). The 3-D solid differs from the beam model by
about 0.3 % (shear deflection 0.2 %, clamped-end effects), which sets the tolerances:
  peak within 1.5 %, RMS difference of the whole history below 3 % of the static deflection, solvers within 2 %.

DY1 step load, no damping (dynamic load factor ~2)        DY2 step load with Rayleigh damping (5 % + 2 % on mode 1)
DY3 half-sine pulse of duration T1 / 2                     DY4 harmonic at 0.6 f1 (start-up transient + steady part)
"""
import os
import sys

import numpy as np
from scipy.integrate import solve_ivp

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "dynamic")
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
B, H, LEN, F = 10.0, 10.0, 200.0, 10.0
E, RHO = 200e3, 7850e-12                                    # MPa, t/mm^3
EI, RA = E * B * H ** 3 / 12, RHO * B * H
BL = np.array([1.87510407, 4.69409113, 7.85475744, 10.99554073, 14.13716839, 17.27875953, 20.42035225, 23.56194490])
W = BL ** 2 * np.sqrt(EI / (RA * LEN ** 4))                  # rad/s
C = 12 / BL ** 4
U_ST = F * LEN ** 3 / (3 * EI)
T1 = 2 * np.pi / W[0]


def reference(st, t):
    """u_tip(t) in mm from the modal series."""
    u = np.zeros_like(t)
    for w, c in zip(W, C):
        z = st.damp_alpha / (2 * w) + st.damp_beta * w / 2
        s = solve_ivp(lambda tt, y: [y[1], w * w * (float(model.dyn_amplitude(st, tt)) - y[0]) - 2 * z * w * y[1]],
                      (0, t[-1]), [0.0, 0.0], t_eval=t, method="DOP853", rtol=1e-10, atol=1e-13,
                      max_step=min(0.02 * 2 * np.pi / w, (t[1] - t[0])))
        u += c * s.y[0]
    return u * U_ST


def case(tag, mesh, root, tip, **kw):
    st = model.StructStudy(type="dynamic", material=MAT, fixtures=[model.Fixture("fixed", [root])],
                           loads=[model.Load("force", [tip], F, [1, 0, 0])], **kw)
    t = model.dyn_times(st)
    ref = reference(st, t)
    ok, res = True, []
    for name in solvers.available_for(st):
        r = solvers.run(name, st, mesh, os.path.join(OUT, f"{tag}_{name}"))
        ux = np.asarray(r.hist_u)[:, 0]
        e_peak = (np.abs(ux).max() - np.abs(ref).max()) / np.abs(ref).max() * 100
        e_rms = float(np.sqrt(np.mean((ux - ref) ** 2))) / U_ST * 100
        off = float(np.abs(np.asarray(r.hist_u)[:, 1]).max()) / U_ST           # no sideways (y) motion
        good = abs(e_peak) < 1.5 and e_rms < 3.0 and off < 0.01 and len(r.frames) >= 20 and \
            np.allclose(r.frames[-1], r.disp) and np.asarray(r.frames).shape[1:] == (len(mesh.nodes), 3)
        ok &= good
        res.append(r)
        print(f"{tag} {name:10s} peak {np.abs(ux).max():.5f} mm (series {np.abs(ref).max():.5f}, {e_peak:+.2f} %)  "
              f"RMS difference {e_rms:.2f} % of static  frames {len(r.frames)}  {'PASS' if good else 'FAIL'}")
    v = solvers.verdict(st, res)
    ok &= len(res) >= 2 and v[0] == "verified"
    print(f"{tag} verdict {v[0]} ({len(res)} solvers, worst spread {v[3] * 100:.3f} %)")
    return ok


def main(only=None):
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": B, "y": H, "z": LEN}, "scale_to_mm": 1.0},
                          "mesh2", 5.0, 0.5, os.path.join(OUT, "beam"))
    root, tip = m.find_face([5, 5, 0]), m.find_face([5, 5, LEN])
    print(f"static tip deflection {U_ST:.5f} mm, f1 {W[0] / 2 / np.pi:.2f} Hz, T1 {T1 * 1e3:.4f} ms, {len(m.nodes)} nodes")
    cases = {
        # step load: the peak is where modes 2 and 3 line up with mode 1, so it is the case most sensitive to the
        # time step: -1.35 % at 300 steps, -0.89 % at 600, -0.80 % at 1200 (the rest is solid vs beam theory)
        "DY1": dict(t_end=1.5 * T1, n_steps=600, dyn_func="step"),
        "DY2": dict(t_end=1.5 * T1, n_steps=300, dyn_func="step", damp_alpha=2 * 0.05 * W[0], damp_beta=2 * 0.02 / W[0]),
        "DY3": dict(t_end=1.5 * T1, n_steps=300, dyn_func="pulse", dyn_t1=0.5 * T1),
        "DY4": dict(t_end=3.0 * T1, n_steps=600, dyn_func="harmonic", dyn_freq=0.6 * W[0] / 2 / np.pi),
    }
    ok = True
    for tag, kw in cases.items():
        if only and tag not in only:
            continue
        ok &= case(tag, m, root, tip, **kw)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
