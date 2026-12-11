"""Support reactions must equal the applied load in every solver - also when a loaded face touches a fixed face.

Short steel block 10 x 10 x 10 mm, bottom face fixed, deliberately coarse mesh (3 mm), 10-node and 4-node elements.
    RX1  pressure 5 MPa on the top face (no loaded node is held)                         |R| = 500 N
    RX2  pressure 5 MPa on a side face (its lower edge is on the fixed face)              |R| = 500 N
    RX3  force 300 N along +x on a side face (same edge)                                  |R| = 300 N
    RX4  gravity 9.81 m/s2 along -z (the nodes of the fixed face carry weight too)        |R| = rho g V
    RX5  RX2 + RX3 + RX4 together                                                         (800 N, 0, weight)
Every static solver must give the exact total within 2e-5 (a reaction is a sum of nodal forces: it is exact on any
mesh; Kratos' iterative solve leaves 3e-6), and the solvers must agree. Background: CalculiX's RF output leaves out the load applied directly on held
nodes; before 2026-12-08 its reaction was 3-4 % low in RX2-RX4 on this mesh, enough to make the verdict of a correct
study read "solvers disagree". run_calculix._load_on_held adds that part back.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "reaction")
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()


def main(which=None):
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)

    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 10}, "scale_to_mm": 1.0}
    W = 7850e-12 * 9810.0 * 1000.0                 # t/mm^3 x mm/s^2 x mm^3 = N
    for mode in ("mesh2", "mesh"):
        m = mesher.run_mesher(geo, mode, 3.0, 0.5, os.path.join(OUT, mode))
        f = m.find_face
        bottom, top, side = f([0, 0, 0]), f([0, 0, 10]), f([-5, 0, 5])
        cases = (
            ("RX1", [model.Load("pressure", [top], 5.0)], np.array([0, 0, 500.0])),
            ("RX2", [model.Load("pressure", [side], 5.0)], np.array([-500.0, 0, 0])),
            ("RX3", [model.Load("force", [side], 300.0, [1, 0, 0])], np.array([-300.0, 0, 0])),
            ("RX4", [model.Load("gravity", [], 9.81, [0, 0, -1])], np.array([0, 0, W])),
            ("RX5", [model.Load("pressure", [side], 5.0), model.Load("force", [side], 300.0, [1, 0, 0]),
                     model.Load("gravity", [], 9.81, [0, 0, -1])], np.array([-800.0, 0, W])),
        )
        el = "10-node" if mode == "mesh2" else "4-node"
        print(f"{el} elements: {len(m.nodes)} nodes, {len(m.tets)} elements")
        for tag, loads, R_exact in cases:
            st = model.StructStudy(name=tag, type="static", material=MAT, quadratic=mode == "mesh2",
                                   fixtures=[model.Fixture("fixed", [bottom])], loads=loads)
            got = {}
            for name in [n for n in solvers.available_for(st) if not which or n in which]:
                r = solvers.run(name, st, m, os.path.join(OUT, f"{mode}_{tag}_{name}"))
                R = np.asarray(r.reaction, float)
                got[name] = float(np.linalg.norm(R))
                e = float(np.linalg.norm(np.abs(R) - np.abs(R_exact)) / np.linalg.norm(R_exact))
                check(tag, e < 2e-5, f"{el:8s} {name:10s} reaction ({R[0]:+.6g}, {R[1]:+.6g}, {R[2]:+.6g}) N, "
                      f"exact |{np.linalg.norm(R_exact):.6g}| N, difference {e:.1e}")
            if len(got) >= 2:
                sp = (max(got.values()) - min(got.values())) / max(got.values())
                check(tag, sp < 2e-5, f"{el:8s} solvers agree within {sp:.1e}")
            elif not which:
                check(tag, False, "two solvers are required")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
