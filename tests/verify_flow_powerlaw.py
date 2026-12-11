"""Verification 2: power-law (shear-thinning) fluid in a round pipe.

n = 0.5, K = 0.5 Pa s^n, rho = 1000 kg/m^3, D = 10 mm, L = 200 mm, U = 0.05 m/s
(Metzner-Reed Re = 5.7, laminar). Fully developed closed form (e.g. Chhabra & Richardson,
Non-Newtonian Flow, ch. 3):
    tau_w = K ((3n+1)/(4n) * 8U/D)^n      dp/dz = 4 tau_w / D = 1414.2 Pa/m
    u_max / U = (3n+1)/(n+1) = 1.667
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import model, fluids, pipeline, results  # noqa: E402

WORK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "flow_powerlaw")


def main():
    n, K, U, D = 0.5, 0.5, 0.05, 0.010
    st = model.Study(name="powerlaw", type="internal")
    st.geometry = model.Geometry(kind="cylinder", dims={"r": 5, "h": 200})
    st.fluid = fluids.Fluid("power law", 1000.0, 100.0, model="powerLaw", K=K, n=n, mu_min=1e-4,
                            mu_max=1e4).to_dict()
    st.mesh.level = 4
    st.solve.max_iterations = 3000
    tess = pipeline.tessellate(st, WORK)
    st.boundaries = [model.Boundary("inlet_velocity", [tess.find_face([0, 0, 0])], U, "Inlet"),
                     model.Boundary("outlet_pressure", [tess.find_face([0, 0, 200])], 0.0, "Outlet")]
    pl, res, job = pipeline.run_blocking(st, WORK, tess=tess)
    if not res.get("ok"):
        print("FAIL: run did not finish")
        return 1
    r = results.Results(WORK, st)
    tau_w = K * ((3 * n + 1) / (4 * n) * 8 * U / D) ** n
    g_theory = 4 * tau_w / D
    g = (r.section_average("p", [0, 0, 80], [0, 0, 1]) - r.section_average("p", [0, 0, 180], [0, 0, 1])) / 0.1
    ucl = float(r.probe("U", [0, 0, 150])[2])
    um_theory = (3 * n + 1) / (n + 1) * U
    e_g = (g - g_theory) / g_theory * 100
    e_u = (ucl - um_theory) / um_theory * 100
    print(f"cells {r.n_cells:,}   iterations {r.iterations}")
    print(f"dp/dz   solver {g:8.1f} Pa/m   theory {g_theory:8.1f}   error {e_g:+.1f} %")
    print(f"U axis  solver {ucl:8.4f} m/s  theory {um_theory:8.4f}   error {e_u:+.1f} %")
    ok = abs(e_g) < 5 and abs(e_u) < 5
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
