"""Elmer (Windows build) benchmarks: every load and support kind it takes, against theory and against the other
solvers through the app's own cross-check (solvers.verdict).

E1 cantilever 10x10x100, fixed root, 100 N tip shear: Timoshenko 0.2016 mm (2 %), reaction 100 N.
E2 same, frequency: f1 = 815.6 Hz Euler-Bernoulli (2 %), modes 1/2 equal.
E3 same, 1 MPa pressure on the top face: q = 10 N/mm, wL^4/8EI + shear = 0.7530 mm (3 %); reaction 1000 N.
E4 same, gravity 1000 g downward (-Y): q = rho g A; tip = qL^4/8EI + shear (3 %).
E5 bar 10x10x100 on rollers (z=0 roller, x=-5 fix_x, y=-5 fix_y), 10 MPa compression on z=100:
   uniform stress, end shortening sigma L / E = 0.005 mm, lateral growth nu sigma b / E = 1.5e-4 mm (1 %).
E6 thermal: T = 100 / 0 degC at the ends, k = 50 W/mK: heat 5 W, mid temperature 50 (0.5 %).
E7 thermal: 5 W into one end, 0 degC at the other: hot end 100 degC (0.5 %).
E8 thermal: 100 degC at one end, convection h = 1000 W/m2K, 20 degC at the other end (sides insulated):
   q = (T0 - Ta) / (L/k + 1/h) -> 2.667 W, end temperature 46.67 degC (0.5 %).
Every case: Elmer's row in the cross-check table agrees with the other installed solvers within the study
tolerance (verdict 'verified').
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from bench_structural import beam_mesh, STEEL, OUT  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

rows, fails = [], []


def check(tag, ok, text):
    rows.append(f"{tag} {text}  {'PASS' if ok else 'FAIL'}")
    print(rows[-1], flush=True)
    if not ok:
        fails.append(tag)


def run_all(tag, st, m):
    names = solvers.available_for(st)
    if "Elmer" not in names:
        check(tag, False, f"Elmer not offered for this study ({names})")
        return {}
    res = {}
    for n in names:
        res[n] = solvers.run(n, st, m, os.path.join(OUT, f"elmer_{tag}_{n}"))
    status, _, table, worst = solvers.verdict(st, list(res.values()))
    check(tag + " cross-check", status == "verified",
          f"{len(res)} solvers ({', '.join(res)}): {status}, worst spread {worst * 100:.2f} %")
    for k, vals, spread in table:
        print(f"      {k}: " + ", ".join("-" if v is None else f"{v:.6g}" for v in vals), flush=True)
    return res


def main():
    m = beam_mesh()
    root, tip, top = m.find_face([0, 0, 0]), m.find_face([0, 0, 100]), m.find_face([0, 5, 50])
    xm, ym = m.find_face([-5, 0, 50]), m.find_face([0, -5, 50])
    E, nu, L, b = 200000.0, 0.3, 100.0, 10.0
    I, G, A = b ** 4 / 12, E / (2 * (1 + nu)), b * b
    tipn = m.face_nodes([tip])

    st = model.StructStudy(name="E1", type="static", material=STEEL, fixtures=[model.Fixture("fixed", [root])],
                           loads=[model.Load("force", [tip], 100.0, [0, -1, 0])])
    r = run_all("E1", st, m).get("Elmer")
    if r is not None:
        th = 100 * L ** 3 / (3 * E * I) + 100 * L / (5 / 6 * G * A)
        d = -r.disp[tipn, 1].mean()
        check("E1", abs(d / th - 1) < 0.02 and abs(np.linalg.norm(r.reaction) - 100) < 0.5,
              f"tip {d:.5f} mm (theory {th:.5f}, {(d / th - 1) * 100:+.2f} %), reaction {r.reaction.round(3)} N")

    st = model.StructStudy(name="E2", type="frequency", material=STEEL, fixtures=[model.Fixture("fixed", [root])],
                           n_modes=4)
    r = run_all("E2", st, m).get("Elmer")
    if r is not None:
        f_th = 1.8751 ** 2 / (2 * math.pi) * math.sqrt(E * I / (7850e-12 * A * L ** 4))
        f1, f2 = r.freqs[0], r.freqs[1]
        check("E2", abs(f1 / f_th - 1) < 0.02 and abs(f2 / f1 - 1) < 0.01 and r.modes is not None,
              f"f1 {f1:.1f} f2 {f2:.1f} Hz (theory {f_th:.1f}, {(f1 / f_th - 1) * 100:+.2f} %), "
              f"{0 if r.modes is None else len(r.modes)} mode shapes")

    st = model.StructStudy(name="E3", type="static", material=STEEL, fixtures=[model.Fixture("fixed", [root])],
                           loads=[model.Load("pressure", [top], 1.0)])
    r = run_all("E3", st, m).get("Elmer")
    if r is not None:
        q = 1.0 * b
        th = q * L ** 4 / (8 * E * I) + q * L ** 2 / (2 * 5 / 6 * G * A)
        d = -r.disp[tipn, 1].mean()
        check("E3", abs(d / th - 1) < 0.03 and abs(np.linalg.norm(r.reaction) - 1000) < 5,
              f"tip {d:.5f} mm (theory {th:.5f}, {(d / th - 1) * 100:+.2f} %), reaction {r.reaction.round(2)} N")

    st = model.StructStudy(name="E4", type="static", material=STEEL, fixtures=[model.Fixture("fixed", [root])],
                           loads=[model.Load("gravity", [], 9810.0, [0, -1, 0])])
    r = run_all("E4", st, m).get("Elmer")
    if r is not None:
        q = 7850e-12 * 9810.0 * 1000.0 * A
        th = q * L ** 4 / (8 * E * I) + q * L ** 2 / (2 * 5 / 6 * G * A)
        d = -r.disp[tipn, 1].mean()
        W = q * L
        check("E4", abs(d / th - 1) < 0.03 and abs(np.linalg.norm(r.reaction) / W - 1) < 0.005,
              f"tip {d:.6f} mm (theory {th:.6f}, {(d / th - 1) * 100:+.2f} %), reaction "
              f"{np.linalg.norm(r.reaction):.3f} N (weight {W:.3f})")

    st = model.StructStudy(name="E5", type="static", material=STEEL,
                           fixtures=[model.Fixture("roller", [root]), model.Fixture("fix_x", [xm]),
                                     model.Fixture("fix_y", [ym])],
                           loads=[model.Load("pressure", [tip], 10.0)])
    r = run_all("E5", st, m).get("Elmer")
    if r is not None:
        dz = r.disp[tipn, 2].mean()
        xp = m.face_nodes([m.find_face([5, 0, 50])])
        dx = r.disp[xp, 0].mean()
        check("E5", abs(dz / -0.005 - 1) < 0.01 and abs(dx / 1.5e-4 - 1) < 0.01,
              f"end {dz:.6f} mm (exact -0.005000), side {dx:.3e} mm (exact 1.500e-04)")

    def therm(tag, loads):
        st = model.StructStudy(name=tag, type="thermal", material=STEEL, conductivity=50.0, loads=loads)
        return st, run_all(tag, st, m).get("Elmer")

    mid = np.where(np.abs(m.nodes[:, 2] - 50) < 1e-6)[0]
    st, r = therm("E6", [model.Load("temperature", [root], 100.0), model.Load("temperature", [tip], 0.0)])
    if r is not None:
        tm = r.temp[mid].mean() if len(mid) else float("nan")
        check("E6", abs(r.heat - 5.0) < 0.025 and abs(tm - 50) < 0.25,
              f"heat {r.heat:.4f} W (exact 5), mid {tm:.3f} degC (exact 50)")
    st, r = therm("E7", [model.Load("temperature", [root], 0.0), model.Load("heat_flux", [tip], 5.0)])
    if r is not None:
        te = r.temp[tipn].mean()
        check("E7", abs(te - 100) < 0.5,
              f"hot end {te:.3f} degC (exact 100); heat leaves through the only held face, reported 0 like the others")
    st, r = therm("E8", [model.Load("temperature", [root], 100.0), model.Load("convection", [tip], 1000.0, value2=20.0)])
    if r is not None:
        q = 80.0 / (L / 0.05 + 1 / 1e-3) * A
        te = r.temp[tipn].mean()
        Te = 100 - q / A * L / 0.05
        check("E8", abs(r.heat / q - 1) < 0.005 and abs(te - Te) < 0.25,
              f"heat {r.heat:.4f} W (exact {q:.4f}), end {te:.3f} degC (exact {Te:.3f})")
    # E9 fin: held at 100 degC at the root, convection on every other face (edge nodes shared with the held face
    # carry convection - the case where Elmer's nodal heat loads need the correction)
    sides = [m.find_face(p) for p in ([5, 0, 50], [-5, 0, 50], [0, 5, 50], [0, -5, 50])]
    st, r = therm("E9", [model.Load("temperature", [root], 100.0),
                         model.Load("convection", sides + [tip], 50.0, value2=20.0)])
    if r is not None:
        h, k = 50e-6, 0.05
        mth = math.sqrt(h * 4 * b / (k * A))
        hk = h / (k * mth)
        q = math.sqrt(h * 4 * b * k * A) * 80 * (math.sinh(mth * L) + hk * math.cosh(mth * L)) / \
            (math.cosh(mth * L) + hk * math.sinh(mth * L))
        check("E9", abs(r.heat / q - 1) < 0.01,
              f"fin heat {r.heat:.4f} W (1-D fin theory {q:.4f}, {(r.heat / q - 1) * 100:+.2f} %)")
    # E10: 2 W into a side face that touches both held ends; by symmetry 1 W goes to each end -> 5 - 1 = 4 W enter
    # at the hot end
    st, r = therm("E10", [model.Load("temperature", [root], 100.0), model.Load("temperature", [tip], 0.0),
                          model.Load("heat_flux", [top], 2.0)])
    if r is not None:
        check("E10", abs(r.heat - 4.0) < 0.02, f"heat in at the hot end {r.heat:.4f} W (exact 4)")
    print(f"\nRESULT: {'ALL PASS' if not fails else 'FAIL ' + ', '.join(fails)}")
    return 0 if not fails else 1


if __name__ == "__main__":
    sys.exit(main())
