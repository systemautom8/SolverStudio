"""Plasticity together with large deflection (plan item B4): CalculiX (*PLASTIC + NLGEOM: Simo's multiplicative
finite-strain J2) and FEniCSx (own finite-strain J2: multiplicative split, Hencky elastic strain, exponential-map
return, total Lagrangian). Sources and derivations: docs/research_nl_plastic_large.md.

P1 exact - uniaxial bar stretched 44 % (logarithmic strain 0.365):
   10 x 10 x 100 mm, rollers on the root (z), x = -5 (x) and y = -5 (y) faces, dead force F = 68 kN along +z.
   E = 200 GPa, nu = 0.3, yield 250 MPa, tangent modulus Et = 2 GPa -> H = E Et / (E - Et) = 2020.2 MPa
   (true stress against equivalent plastic logarithmic strain, as CalculiX's *PLASTIC table).
   Hencky elasticity, isochoric plastic flow: tau = J sigma (Kirchhoff), J = exp((1 - 2 nu) tau / E),
   sigma = sigma_y + H alpha, ln(lambda) = tau / E + alpha, force F = sigma A = tau A0 / lambda; solved for sigma
   -> end displacement L (lambda - 1), plastic strain alpha, Cauchy stress sigma. Tolerance 1 % (as N1).
   The bar is uniform, so a coarse mesh is exact; increments: FEniCSx 20 (its exponential-map return is exact for
   any increment on this proportional path), CalculiX 400 (its integration is increment-size dependent: also
   printed at 20 and 100 increments, information only).
P2 published - elastic-plastic cantilever with a large tip deflection (elastica with the elastic-plastic bending
   law of a rectangular section, Bisshopp & Drucker's elastic elastica as the limit):
   4 x 4 x 100 mm, root fixed, dead tip load P = 18 N along -y; E = 10 GPa, nu = 0.3, yield 100 MPa,
   Et = 1 GPa (yield strain 0.01, so the beam bends far while yielding over the root third).
   Reference: the beam's moment-curvature law for a bilinear material (elastic core c = eps_y / kappa) integrated
   along the deflected beam (shooting on the root angle, research doc, section P2); tip deflection v/L and
   shortening u/L. Tolerance 2 % on v/L (as N2: the 3-D clamp and the through-thickness mesh are not in the beam
   law) and the two solvers within 1 % of each other.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "nl_plastic_large")
SOLVERS = ("CalculiX", "FEniCSx")


def p1_exact(F, A0, E, nu, sy, H):
    """(tau, lambda, alpha, sigma) of the uniaxial bar under the dead force F (Hencky elasticity, isochoric plastic
    flow, von Mises on the true stress sigma = sigma_y + H alpha)."""
    from scipy.optimize import brentq

    def state(sig):
        tau = sig
        for _ in range(60):
            tau = sig * np.exp((1 - 2 * nu) * tau / E)
        a = max(sig - sy, 0.0) / H
        return tau, np.exp(tau / E + a), a

    def g(sig):
        tau, lam, _ = state(sig)
        return tau * A0 / lam - F
    sig = brentq(g, 0.5 * F / A0, E * H / (E + H), xtol=1e-13, rtol=1e-15)
    tau, lam, a = state(sig)
    return tau, lam, a, sig


FORCE_GUI, INC_GUI = 50000.0, 20          # gui_smoke_nl_plastic_large: same bar material, 10 x 10 x 40 mm


def mk_bilinear(kappa, E, sy, Et, b, h):
    """Bending moment of a b x h rectangle (bilinear material, small strain, plane sections) at curvature kappa."""
    k = abs(kappa)
    ey = sy / E
    c = ey / max(k, 1e-300)
    if c >= h / 2:
        return np.sign(kappa) * E * k * b * h ** 3 / 12
    m = 2 * b * (E * k * c ** 3 / 3 + (sy - Et * ey) * (h * h / 4 - c * c) / 2 + Et * k * (h ** 3 / 8 - c ** 3) / 3)
    return np.sign(kappa) * m


def p2_reference(P, L, E, sy, Et, b, h, n=4000):
    """Cantilever, root at s = 0 along +z, dead tip load P along -y: theta' = kappa(M), M = P (z_tip - z(s)).
    Shooting on the tip coordinate (fixed point), RK4 in s. Returns v/L, u/L and the root moment / My."""
    from scipy.optimize import brentq
    kgrid = np.linspace(0, 60 * sy / E / h * 2, 200001)
    mgrid = np.array([mk_bilinear(kk, E, sy, Et, b, h) for kk in kgrid])

    def kappa(M):
        return np.interp(M, mgrid, kgrid)

    def shoot(ztip):
        ds = L / n
        th, y, z = 0.0, 0.0, 0.0
        zs = [0.0]

        def rhs(th_, z_):
            return kappa(P * (ztip - z_)), np.sin(th_), np.cos(th_)
        for _ in range(n):
            k1 = rhs(th, z)
            k2 = rhs(th + ds / 2 * k1[0], z + ds / 2 * k1[2])
            k3 = rhs(th + ds / 2 * k2[0], z + ds / 2 * k2[2])
            k4 = rhs(th + ds * k3[0], z + ds * k3[2])
            th += ds / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
            y += ds / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
            z += ds / 6 * (k1[2] + 2 * k2[2] + 2 * k3[2] + k4[2])
            zs.append(z)
        return th, y, z
    ztip = brentq(lambda zt: shoot(zt)[2] - zt, 0.3 * L, L, xtol=1e-12)
    th, y, z = shoot(ztip)
    My = sy * b * h * h / 6
    return y / L, (L - z) / L, P * ztip / My, th


def main(which=None):
    ok = True
    steel = materials.Material("bench steel", 7850, 200.0, 0.3, 250, 400, 0.1).to_dict()
    if not which or "P1" in which:
        m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0},
                              "mesh2", 10.0, 0.5, os.path.join(OUT, "bar"))
        root, tip = m.find_face([0, 0, 0]), m.find_face([0, 0, 100])
        sx, sy_ = m.find_face([-5, 0, 50]), m.find_face([0, -5, 50])
        E, nu, sy, Et = 200000.0, 0.3, 250.0, 2000.0
        H = E * Et / (E - Et)
        F = 68000.0
        tau, lam, a, sig = p1_exact(F, 100.0, E, nu, sy, H)
        d_ex = 100 * (lam - 1)
        d_small = 100 * (F / 100 / E + (F / 100 - sy) / H)
        print(f"P1 exact: true stress {sig:.3f} MPa (Kirchhoff {tau:.3f}), stretch {lam:.6f}, end displacement "
              f"{d_ex:.4f} mm, plastic log strain {a:.6f} (small-strain answer {d_small:.4f} mm)")
        res = {}
        for name, inc, scored in (("CalculiX", 20, False), ("CalculiX", 100, False), ("CalculiX", 400, True),
                                  ("FEniCSx", 20, True)):
            st = model.StructStudy(type="nonlinear", material=steel, plastic=True, yield_mpa=sy, tangent_mpa=Et,
                                   nlgeom=True, increments=inc,
                                   fixtures=[model.Fixture("fix_z", [root]), model.Fixture("fix_x", [sx]),
                                             model.Fixture("fix_y", [sy_])],
                                   loads=[model.Load("force", [tip], F, [0, 0, 1])])
            if name not in solvers.available_for(st):
                print(f"P1 {name}: not available for plasticity + large deflection  FAIL")
                ok = False
                continue
            r = solvers.run(name, st, m, os.path.join(OUT, f"P1_{name}_{inc}"))
            d = r.disp[m.face_nodes([tip]), 2].mean()
            pe = float(np.median(r.peeq))
            vm = float(np.median(r.vm))
            e1, e2, e3 = (d - d_ex) / d_ex * 100, (pe - a) / a * 100, (vm - sig) / sig * 100
            good = abs(e1) < 1 and abs(e2) < 1 and abs(e3) < 1
            if scored:
                ok &= good
                res[name] = d
            print(f"P1 {name:9s} {inc:3d} increments: end displacement {d:.4f} mm ({e1:+.3f} %)  plastic strain "
                  f"{pe:.5f} ({e2:+.3f} %)  true von Mises {vm:.2f} MPa ({e3:+.3f} %)  "
                  f"{('PASS' if good else 'FAIL') if scored else '(information)'}  [{r.seconds:.1f} s]")
        if len(res) == 2:
            sp = abs(res["CalculiX"] - res["FEniCSx"]) / d_ex * 100
            print(f"P1 solvers {sp:.3f} % apart")
    if not which or "P2" in which:
        L, b, h = 100.0, 4.0, 4.0
        E, nu, sy, Et = 10000.0, 0.3, 100.0, 1000.0
        P = 18.0
        v_ref, u_ref, mr, th = p2_reference(P, L, E, sy, Et, b, h)
        print(f"P2 reference: v/L {v_ref:.5f}, u/L {u_ref:.5f}, tip angle {np.degrees(th):.2f} deg, "
              f"root moment {mr:.3f} My")
        mat = materials.Material("bench P2", 7850, E / 1000, nu, sy, sy, 0.1).to_dict()
        m2 = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": b, "y": h, "z": L}, "scale_to_mm": 1.0},
                               "mesh2", 1.0, 0.5, os.path.join(OUT, "beam"))
        root2, tip2 = m2.find_face([0, 0, 0]), m2.find_face([0, 0, L])
        res = {}
        for name in SOLVERS:
            st = model.StructStudy(type="nonlinear", material=mat, plastic=True, yield_mpa=sy, tangent_mpa=Et,
                                   nlgeom=True, increments=20, fixtures=[model.Fixture("fixed", [root2])],
                                   loads=[model.Load("force", [tip2], P, [0, -1, 0])])
            if name not in solvers.available_for(st):
                print(f"P2 {name}: not available  FAIL")
                ok = False
                continue
            r = solvers.run(name, st, m2, os.path.join(OUT, f"P2_{name}"))
            tn = m2.face_nodes([tip2])
            v, u = -r.disp[tn, 1].mean() / L, -r.disp[tn, 2].mean() / L
            ev, eu = (v - v_ref) / v_ref * 100, (u - u_ref) / u_ref * 100
            good = abs(ev) < 2
            ok &= good
            res[name] = v
            print(f"P2 {name:9s} tip v/L {v:.5f} ({ev:+.2f} %)  u/L {u:.5f} ({eu:+.2f} %)  max plastic strain "
                  f"{np.max(r.peeq):.4f}  {'PASS' if good else 'FAIL'}  [{r.seconds:.1f} s]")
        if len(res) == 2:
            sp = abs(res["CalculiX"] - res["FEniCSx"]) / v_ref * 100
            good = sp < 1
            ok &= good
            print(f"P2 solvers {sp:.3f} % apart (limit 1 %)  {'PASS' if good else 'FAIL'}")
        print(m2.summary())
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
