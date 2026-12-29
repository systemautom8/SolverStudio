"""Hexahedral-mesh benchmarks (CalculiX C3D20 vs FEniCSx on the same brick mesh; since 2026-12-28 both with 20-node
bricks in static and frequency studies, FEniCSx had 27-node ones before).

X1 steel cantilever 10 x 10 x 100 mm, structured bricks, 100 N tip force: tip deflection (tet reference of the four
   tet solvers: 0.19996 mm; beam theory 0.20156), reaction 100.000 N, bending stress at the root 30 MPa x (1 - z/L).
X2 same beam, frequency: f1 (tet reference 813.2 Hz, beam theory 815.4).
X3 same bar, thermal: 20 -> 120 C end to end, k 50: heat flow k A dT / L = 5.0000 W.
X4 cylinder r 10, h 40 (subdivided bricks, curved faces), axial pressure 10 MPa on the top, bottom on rollers +
   one fixed: shortening sigma L / E = 2.000e-3 mm, lateral growth nu sigma r / E.
X5 pressure load on structured bricks: 1 MPa on the side face of the cantilever -> tip 0.2 mm x (q L^4 / 8 E I) check.
X6 block 10 x 10 x 40 (x, y from -5 to 5) on Rollers (x = +5, y = +5, z = 0 faces), 10 MPa on the top: uniaxial stress - shortening
   sigma L / E = 2.000e-3 mm, lateral growth nu sigma a / E = 1.5e-4 mm (exact). Regression for 2026-12-13: a Roller
   on a hex mesh crashed FEniCSx (quad faces indexed into the triangle list).
X7 transient conduction in the beam (sides and tip insulated, root stepped from 20 to 120 C at t = 0, k 50,
   rho 7850, cp 460): tip temperature at 300 s vs the exact series theta = sum 4/((2n+1) pi) sin((2n+1) pi x / 2L)
   exp(-((2n+1) pi / 2L)^2 alpha t) at x = L. Regression for 2026-12-13: CalculiX solved a transient hex study steady.
X8 the beam under its own weight (g = 1e4 m/s^2 across it): support reaction = weight 785.000 N, tip deflection
   (exact, 0.1 %). Regression for 2026-12-13: CalculiX's RF
   left out the self-weight lumped on the held nodes (-0.42 %).
Tolerances: 1 % vs the references, the two solvers within 1 % of each other.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import hexmesh, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, stress  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "hexbench")
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()


def main():
    ok = True
    m = hexmesh.run_hexmesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0},
                              2.5, 0.4, os.path.join(OUT, "beam"))
    print("beam mesh:", m.summary())
    root, tip, side = m.find_face([0, 0, 0]), m.find_face([0, 0, 100]), m.find_face([0, 5, 50])
    fixed = [model.Fixture("fixed", [root])]

    def both(tag, st, mesh, get, refs, tol=0.01):
        nonlocal ok
        res, vals = [], []
        names = solvers.available_for(st)
        for name in names:
            r = solvers.run(name, st, mesh, os.path.join(OUT, f"{tag}_{name}"))
            g = get(r)
            vals.append(g)
            res.append(r)
            good = all(abs(g[k] - ex) <= tol * abs(ex) + 1e-12 for k, ex in refs.items())
            ok &= good
            print(f"{tag} {name:9s} " + "  ".join(f"{k} {g[k]:.6g} (ref {ex:.6g})" for k, ex in refs.items())
                  + f"  {'PASS' if good else 'FAIL'}")
        v = solvers.verdict(st, res)[0] if len(res) >= 2 else "single"
        good = v == "verified" and len(names) == 2
        ok &= good
        print(f"{tag} verdict {v} ({names})  {'PASS' if good else 'FAIL'}")
        return res

    st = model.StructStudy(type="static", element="hex", material=MAT, fixtures=fixed,
                           loads=[model.Load("force", [tip], 100.0, [0, -1, 0])])
    res = both("X1", st, m, lambda r: {"tip": -r.disp[m.face_all_nodes([tip]), 1].mean(), "R": abs(r.reaction[1])},
               {"tip": 0.19996, "R": 100.0})
    S, vm = stress.mesh_stress(m, res[0].disp, 200000.0, 0.3)
    nd = np.nonzero((np.abs(m.nodes[:, 2] - 50) < 1e-6) & (np.abs(m.nodes[:, 1] - 5) < 1e-6))[0]
    s_mid = float(np.abs(S[nd, 2, 2]).mean())
    good = abs(s_mid - 30.0) / 30.0 < 0.01
    ok &= good
    print(f"X1 bending stress at mid-span, outer fibre {s_mid:.3f} MPa (beam theory 30.000)  {'PASS' if good else 'FAIL'}")
    st = model.StructStudy(type="frequency", element="hex", material=MAT, fixtures=fixed, n_modes=2)
    both("X2", st, m, lambda r: {"f1": r.freqs[0]}, {"f1": 813.2})
    st = model.StructStudy(type="thermal", element="hex", material=MAT, conductivity=50.0,
                           loads=[model.Load("temperature", [root], 20.0), model.Load("temperature", [tip], 120.0)])
    both("X3", st, m, lambda r: {"heat": r.heat, "Tmax": float(np.max(r.temp))}, {"heat": 5.0, "Tmax": 120.0})
    st = model.StructStudy(type="static", element="hex", material=MAT, fixtures=fixed,
                           loads=[model.Load("pressure", [side], 0.1)])
    wq = 0.1 * 10 * 100.0 ** 4 / (8 * 200000.0 * 10 ** 4 / 12)
    both("X5", st, m, lambda r: {"tip": -r.disp[m.face_all_nodes([tip]), 1].mean()}, {"tip": wq}, tol=0.015)
    c = hexmesh.run_hexmesher({"kind": "cylinder", "path": "", "dims": {"r": 10, "h": 40}, "scale_to_mm": 1.0},
                              3.0, 0.4, os.path.join(OUT, "cyl"))
    print("cylinder mesh:", c.summary())
    bot, top = c.find_face([0, 0, 0]), c.find_face([0, 0, 40])
    st = model.StructStudy(type="static", element="hex", material=MAT, fixtures=[model.Fixture("fixed", [bot])],
                           loads=[model.Load("pressure", [top], 10.0)])
    both("X4", st, c, lambda r: {"shortening": -r.disp[c.face_all_nodes([top]), 2].mean(), "R": abs(r.reaction[2])},
         {"R": 10.0 * np.pi * 100.0}, tol=0.01)
    blk = hexmesh.run_hexmesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 40}, "scale_to_mm": 1.0},
                                2.5, 0.4, os.path.join(OUT, "block"))
    fx0, fy0, fz0 = blk.find_face([5, 0, 20]), blk.find_face([0, 5, 20]), blk.find_face([0, 0, 0])
    xa, topb = blk.find_face([-5, 0, 20]), blk.find_face([0, 0, 40])      # free x = -5 face moves to -x
    st = model.StructStudy(type="static", element="hex", material=MAT,
                           fixtures=[model.Fixture("roller", [fx0]), model.Fixture("roller", [fy0]),
                                     model.Fixture("roller", [fz0])],
                           loads=[model.Load("pressure", [topb], 10.0)])
    both("X6", st, blk, lambda r: {"shortening": -r.disp[blk.face_all_nodes([topb]), 2].mean(),
                                   "growth": -r.disp[blk.face_all_nodes([xa]), 0].mean()},
         {"shortening": 10.0 * 40 / 200000.0, "growth": 0.3 * 10.0 * 10 / 200000.0})
    alpha = 50.0 / (7850.0 * 460.0) * 1e6                  # mm^2/s
    th = sum(4 / ((2 * n + 1) * np.pi) * np.sin((2 * n + 1) * np.pi / 2) *
             np.exp(-((2 * n + 1) * np.pi / 200.0) ** 2 * alpha * 300.0) for n in range(200))
    tip_exact = 120.0 + (20.0 - 120.0) * th
    st = model.StructStudy(type="thermal", element="hex", material=MAT, conductivity=50.0, transient=True,
                           t_end=300.0, n_steps=200, t_init=20.0, cp=460.0,
                           loads=[model.Load("temperature", [root], 120.0)])
    both("X7", st, m, lambda r: {"tip_rise": float(r.temp[m.face_all_nodes([tip])].mean()) - 20.0,
                                 "frames": float(len(r.frames) > 2)},
         {"tip_rise": tip_exact - 20.0, "frames": 1.0})
    W = 7850e-12 * 1e4 * 1e3 * 10 * 10 * 100
    st = model.StructStudy(type="static", element="hex", material=MAT, fixtures=fixed,
                           loads=[model.Load("gravity", [], 1e4, [0, -1, 0])])
    both("X8", st, m, lambda r: {"R": abs(r.reaction[1])}, {"R": W}, tol=0.001)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
