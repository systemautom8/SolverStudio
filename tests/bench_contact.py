"""Contact benchmarks (CalculiX penalty surface-to-surface vs Kratos mortar ALM).

C1 two 10 x 10 x 10 mm blocks stacked (non-matching meshes), lower nu = 0.3, upper nu = 0.0, E = 200 GPa both,
   10 MPa on top, rollers on x = -5, y = -5 (both blocks) and z = 0. Frictionless interface -> each block is in
   uniaxial stress: top settles 2 x sigma L / E = 1.0e-3 mm, lateral u_x(+5) = nu sigma L / E -> 1.5e-4 mm
   (lower), 0 (upper). A bonded interface would make the upper block bulge - so u_x of the upper block checks
   that the interface really slides. Tolerance 2 % (penalty penetration / mesh).
C3 the same stack under its own weight only (g = 1e5 m/s^2 along -z, rho 7850): uniaxial sigma(z) = rho g (2L - z),
   top settles rho g (2L)^2 / 2E = 7.85e-4 mm, base reaction rho g 2L A = 1570 N. Regression for 2026-12-13: Kratos
   contact dropped gravity loads (solved with no load).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "contact")


def mat(nu):
    return materials.Material(f"steel nu {nu}", 7850, 200.0, nu, 0, 0, 0).to_dict()


def c1():
    ok = True
    g = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [-5, -5, 0], "size": [10, 10, 10]}, {"kind": "box", "p0": [-5, -5, 10], "size": [10, 10, 10]}]}}
    m = mesher.run_mesher(g, "mesh", 1.5, 0.5, os.path.join(OUT, "stack"))
    b1, b2 = m.bodies
    f = lambda p, b: m.find_face(p, body=b)
    st = model.StructStudy(type="contact", material=mat(0.3), body_materials={str(b2): mat(0.0)},
                           fixtures=[model.Fixture("fix_z", [f([0, 0, 0], b1)]),
                                     model.Fixture("fix_x", [f([-5, 0, 5], b1), f([-5, 0, 15], b2)]),
                                     model.Fixture("fix_y", [f([0, -5, 5], b1), f([0, -5, 15], b2)])],
                           loads=[model.Load("pressure", [f([0, 0, 20], b2)], 10.0)],
                           contact_pairs=[{"slave": [f([0, 0, 10], b2)], "master": [f([0, 0, 10], b1)]}])
    res = []
    for name in solvers.available_for(st):
        r = solvers.run(name, st, m, os.path.join(OUT, f"C1_{name}"))
        top = r.disp[m.face_nodes([f([0, 0, 20], b2)]), 2].mean()
        ux1 = r.disp[m.face_nodes([f([5, 0, 5], b1)]), 0].mean()
        ux2 = r.disp[m.face_nodes([f([5, 0, 15], b2)]), 0].mean()
        e = abs(top + 1.0e-3) / 1.0e-3
        e1 = abs(ux1 - 1.5e-4) / 1.5e-4
        good = e < 0.02 and e1 < 0.02 and abs(ux2) < 0.02 * 1.5e-4
        ok &= good
        res.append(r)
        print(f"C1 {name:10s} top {top:.6e} mm (exact -1.000e-03), u_x lower {ux1:.4e} (1.5e-04), upper {ux2:.2e} (0)"
              f"  {'PASS' if good else 'FAIL'}")
    status = solvers.verdict(st, res)[0] if len(res) >= 2 else "single"
    print("C1 verdict", status, [r.solver for r in res])
    return ok and status == "verified"


def c3():
    ok = True
    g = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [-5, -5, 0], "size": [10, 10, 10]}, {"kind": "box", "p0": [-5, -5, 10], "size": [10, 10, 10]}]}}
    m = mesher.run_mesher(g, "mesh", 1.5, 0.5, os.path.join(OUT, "stack"))
    b1, b2 = m.bodies
    f = lambda p, b: m.find_face(p, body=b)
    rho_g = 7850e-12 * 1e5 * 1e3                     # t/mm^3 x mm/s^2 = N/mm^3
    top_ex, R_ex = rho_g * 20.0 ** 2 / (2 * 200e3), rho_g * 20.0 * 100.0
    st = model.StructStudy(type="contact", material=mat(0.3), body_materials={str(b2): mat(0.0)},
                           fixtures=[model.Fixture("fix_z", [f([0, 0, 0], b1)]),
                                     model.Fixture("fix_x", [f([-5, 0, 5], b1), f([-5, 0, 15], b2)]),
                                     model.Fixture("fix_y", [f([0, -5, 5], b1), f([0, -5, 15], b2)])],
                           loads=[model.Load("gravity", [], 1e5, [0, 0, -1])],
                           contact_pairs=[{"slave": [f([0, 0, 10], b2)], "master": [f([0, 0, 10], b1)]}])
    res = []
    for name in solvers.available_for(st):
        r = solvers.run(name, st, m, os.path.join(OUT, f"C3_{name}"))
        top = -r.disp[m.face_nodes([f([0, 0, 20], b2)]), 2].mean()
        R = abs(r.reaction[2]) if r.reaction is not None else 0.0
        good = abs(top / top_ex - 1) < 0.02 and abs(R / R_ex - 1) < 0.02
        ok &= good
        res.append(r)
        print(f"C3 {name:10s} top settles {top:.5e} mm (exact {top_ex:.5e}), base reaction {R:.2f} N (exact {R_ex:.2f})"
              f"  {'PASS' if good else 'FAIL'}")
    status = solvers.verdict(st, res)[0] if len(res) >= 2 else "single"
    print("C3 verdict", status, [r.solver for r in res])
    return ok and status == "verified"


def contact_radius(m, r, fs, fm, tol):
    """Largest radius at which the deformed slave surface still touches the deformed master surface
    (gap < tol), from the two displacement fields only - no solver contact output is used."""
    from scipy.interpolate import LinearNDInterpolator
    P = m.nodes + r.disp
    ns, nm = m.face_nodes([fs]), m.face_nodes([fm])
    zb = LinearNDInterpolator(P[nm][:, :2], P[nm][:, 2])
    rad = np.hypot(m.nodes[ns, 0], m.nodes[ns, 1])
    gap = P[ns, 2] - zb(P[ns][:, :2])
    okk = np.isfinite(gap) & (rad < 2.0)
    rad, gap = rad[okk], gap[okk]
    order = np.argsort(rad)
    rad, gap = rad[order], gap[order]
    touching = gap < tol
    if not touching.any():
        return 0.0
    i = np.nonzero(touching)[0].max()
    if i + 1 < len(rad):                         # interpolate to gap = tol between the last touching node and the next
        g0, g1 = gap[i], gap[i + 1]
        return float(rad[i] + (rad[i + 1] - rad[i]) * (tol - g0) / max(g1 - g0, 1e-30))
    return float(rad[i])


def c2():
    """C2 Hertz: steel hemisphere R = 10 mm on a steel block (E 200 GPa, nu 0.3), F = 1000 N, frictionless,
    quarter model with symmetry planes. Hertz: a = (3 F R / 4 E*)^(1/3) = 0.4087 mm, approach a^2 / R = 0.01670 mm
    (E* = E / 2(1 - nu^2)). Linear tets, 0.04 mm at the contact. Checks: the two solvers agree within 3 % on the
    approach and 5 % on the contact radius; both within 12 % of Hertz. The approach is systematically ~9.7 % below
    Hertz in BOTH solvers (five meshes, 2026-12-06): Hertz assumes two half-spaces, here the block is 10 mm thick
    and fixed underneath and the elements are linear tets - so the limit against theory is 12 %, not tighter."""
    ok = True
    g = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [-10, -10, -10], "size": [20, 20, 10]},
        {"kind": "half_sphere", "c": [0, 0, 10], "r": 10}],
        "clip": {"p0": [0, 0, -20], "size": [20, 20, 40]}},
        "refine": [{"center": [0, 0, 0], "radius": 0.7, "thickness": 2.5, "size": 0.04}]}
    m = mesher.run_mesher(g, "mesh", 2.5, 0.5, os.path.join(OUT, "hertz"))
    print("C2 mesh", m.summary())
    b1, b2 = m.bodies
    f = lambda p, b: m.find_face(p, body=b)
    top, bs, ss = f([4, 4, 10], b2), f([1, 1, 0], b1), f([1, 1, 0.7], b2)
    F, R, E, nu = 1000.0, 10.0, 200e3, 0.3
    Es = E / (2 * (1 - nu ** 2))
    a_h = (3 * F * R / (4 * Es)) ** (1 / 3)
    d_h = a_h ** 2 / R
    st = model.StructStudy(type="contact", material=mat(0.3), increments_contact=5,
                           fixtures=[model.Fixture("fixed", [f([5, 5, -10], b1)]),
                                     model.Fixture("fix_x", [f([0, 1, -1], b1), f([0, 0.7, 0.9], b2)]),
                                     model.Fixture("fix_y", [f([1, 0, -1], b1), f([0.7, 0, 0.9], b2)])],
                           loads=[model.Load("pressure", [top], F / (np.pi * R ** 2))],
                           contact_pairs=[{"slave": [ss], "master": [bs]}])
    vals = {}
    res = []
    for name in solvers.available_for(st):
        r = solvers.run(name, st, m, os.path.join(OUT, f"C2_{name}"))
        d = -r.disp[m.face_nodes([top]), 2].mean()
        a = contact_radius(m, r, ss, bs, 0.02 * d_h)
        vals[name] = (d, a)
        res.append(r)
        good = abs(d / d_h - 1) < 0.12 and abs(a / a_h - 1) < 0.12
        ok &= good
        print(f"C2 {name:10s} approach {d:.5f} mm (Hertz {d_h:.5f}, {(d / d_h - 1) * 100:+.1f} %)  contact radius "
              f"{a:.4f} mm (Hertz {a_h:.4f}, {(a / a_h - 1) * 100:+.1f} %)  {'PASS' if good else 'FAIL'}")
    if len(vals) >= 2:
        (d1, a1), (d2, a2) = list(vals.values())[:2]
        sd, sa = abs(d1 - d2) / max(d1, d2), abs(a1 - a2) / max(a1, a2)
        good = sd < 0.03 and sa < 0.05
        ok &= good
        print(f"C2 solvers: approach differs {sd * 100:.2f} % (tol 3), contact radius {sa * 100:.2f} % (tol 5)  "
              f"{'PASS' if good else 'FAIL'}")
        print("C2 verdict", solvers.verdict(st, res)[0])
    else:
        ok = False
    return ok


if __name__ == "__main__":
    ok = c1()
    ok &= c2()
    ok &= c3()
    print("ALL PASS" if ok else "SOME FAIL")
    sys.exit(0 if ok else 1)
