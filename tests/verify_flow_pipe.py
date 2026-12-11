"""Verification 1: laminar flow in a round pipe (Hagen-Poiseuille).

D = 10 mm, L = 200 mm, rho = 1000 kg/m^3, mu = 0.01 Pa s, U = 0.05 m/s  ->  Re = 50.
Entrance length ~ 0.06 Re D = 30 mm, so the flow is fully developed for z > 60 mm.
Closed form for developed flow:
    dp/dz = -32 mu U / D^2 = -160 Pa/m      centreline velocity = 2 U = 0.100 m/s
Checks: the pressure gradient between z = 80 and 180 mm, the centreline velocity at z = 150 mm,
and mass conservation (outlet flow = inlet flow).
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import model, fluids, pipeline, results  # noqa: E402

WORK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "flow_pipe")


def main():
    st = model.Study(name="pipe", type="internal")
    st.geometry = model.Geometry(kind="cylinder", dims={"r": 5, "h": 200})
    fl = fluids.Fluid("test", 1000.0, 0.01)
    st.fluid = fl.to_dict()
    st.mesh.level = 4
    st.solve.max_iterations = 2000
    st.solve.convergence = 1e-5
    tess = pipeline.tessellate(st, WORK)
    f_in, f_out = tess.find_face([0, 0, 0]), tess.find_face([0, 0, 200])
    U = 0.05
    st.boundaries = [model.Boundary("inlet_velocity", [f_in], U, "Inlet"),
                     model.Boundary("outlet_pressure", [f_out], 0.0, "Outlet")]
    pl, res, job = pipeline.run_blocking(st, WORK, tess=tess)
    if not res.get("ok"):
        print("FAIL: run did not finish")
        return 1
    r = results.Results(WORK, st)
    D, mu = 0.010, 0.01
    g_theory = 32 * mu * U / D ** 2
    p1 = r.section_average("p", [0, 0, 80], [0, 0, 1])
    p2 = r.section_average("p", [0, 0, 180], [0, 0, 1])
    g = (p1 - p2) / 0.100
    uc = r.probe("U", [0, 0, 150])
    ucl = float(uc[2])
    q_in, q_out = r.flow_rate("bc0"), r.flow_rate("bc1")
    q_theory = U * math.pi * D ** 2 / 4
    e_g = (g - g_theory) / g_theory * 100
    e_u = (ucl - 2 * U) / (2 * U) * 100
    e_q = (abs(q_out) - abs(q_in)) / abs(q_in) * 100
    e_qi = (abs(q_in) - q_theory) / q_theory * 100
    print(f"cells {r.n_cells:,}   iterations {r.iterations}")
    print(f"dp/dz   solver {g:8.2f} Pa/m   theory {g_theory:8.2f}   error {e_g:+.1f} %")
    print(f"U axis  solver {ucl:8.4f} m/s  theory {2 * U:8.4f}   error {e_u:+.1f} %")
    print(f"flow    in {abs(q_in) * 6e4:.4f} L/min (theory {q_theory * 6e4:.4f}, {e_qi:+.2f} %), "
          f"out {abs(q_out) * 6e4:.4f}  imbalance {e_q:+.3f} %")
    ok = abs(e_g) < 5 and abs(e_u) < 5 and abs(e_q) < 0.5
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
