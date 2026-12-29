"""Verification 2: power-law fluids in a round pipe - shear thinning (n = 0.5) and shear thickening (n = 1.5).

K = 0.5 Pa s^n, rho = 1000 kg/m^3, D = 10 mm, L = 200 mm, U = 0.05 m/s, laminar (Metzner-Reed Re = 5.7 for
n = 0.5, 0.18 for n = 1.5). Fully developed closed form, any n: D. Wheeler, "Non-Newtonian Fluid Math", Brigham Young University
2019, equations 5 to 8, https://www2.et.byu.edu/~wheeler/Non-Newtonian_Fluid_Math.pdf
    tau_w = K ((3n+1)/(4n) * 8U/D)^n      dp/dz = 4 tau_w / D
    u_max / U = (3n+1)/(n+1)
Limit 5 %, what the window calls agreement of two solvers. More fluids on two mesh levels: tests/bench_flow_fluids.py.
n = 0.5: dp/dz = 1414.2 Pa/m, u_max / U = 1.667
n = 1.5: dp/dz = 44406 Pa/m, u_max / U = 2.2 (wall viscosity 3.03 Pa s). Added after review 2026-12-24: the viscosity
cap (fluids.viscosity_cap) was the low-shear viscosity for n > 1 too, 0.11 Pa s here - the whole flow was clipped to
it and the pressure drop came out about 25 x too low. The fluid is the one the Fluid dialog makes from the library's
power-law example with n set to 1.5 (viscosity = K, mu_min 1e-3, mu_max 100 Pa s).
    python tests/verify_flow_powerlaw.py [thinning | thickening]      (default: both)
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import model, fluids, pipeline, results  # noqa: E402
from bench_flow_mesh import foam_slope  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out")
CASES = {   # name: (n, fluid viscosity, mu_min, mu_max, work folder)
    "thinning": (0.5, 100.0, 1e-4, 1e4, "flow_powerlaw"),
    "thickening": (1.5, 0.5, 1e-3, 100.0, "flow_powerlaw_n15"),
}


def run(name):
    n, mu_ref, mu_min, mu_max, folder = CASES[name]
    work = os.path.join(OUT, folder)
    K, U, D = 0.5, 0.05, 0.010
    st = model.Study(name="powerlaw", type="internal")
    st.geometry = model.Geometry(kind="cylinder", dims={"r": 5, "h": 200})
    st.fluid = fluids.Fluid("power law", 1000.0, mu_ref, model="powerLaw", K=K, n=n, mu_min=mu_min,
                            mu_max=mu_max).to_dict()
    st.mesh.level = 4
    st.solve.max_iterations = 3000
    tess = pipeline.tessellate(st, work)
    st.boundaries = [model.Boundary("inlet_velocity", [tess.find_face([0, 0, 0])], U, "Inlet"),
                     model.Boundary("outlet_pressure", [tess.find_face([0, 0, 200])], 0.0, "Outlet")]
    pl, res, job = pipeline.run_blocking(st, work, tess=tess)
    if not res.get("ok"):
        print(f"n = {n}: FAIL: run did not finish")
        return False
    r = results.Results(work, st)
    tau_w = K * ((3 * n + 1) / (4 * n) * 8 * U / D) ** n
    g_theory = 4 * tau_w / D
    # (a line through all cells between the sections; two cuts through cell values are up to half a cell off at each end)
    g = foam_slope(r, 2, 80.0, 180.0)
    ucl = float(r.probe("U", [0, 0, 150])[2])
    um_theory = (3 * n + 1) / (n + 1) * U
    e_g = (g - g_theory) / g_theory * 100
    e_u = (ucl - um_theory) / um_theory * 100
    ok = abs(e_g) < 5 and abs(e_u) < 5 and not r.unsettled
    print(f"n = {n} ({name}): cells {r.n_cells:,}   iterations {r.iterations}"
          + (f"   {r.unsettled}" if r.unsettled else ""))
    print(f"  dp/dz   solver {g:8.1f} Pa/m   theory {g_theory:8.1f}   error {e_g:+.1f} %")
    print(f"  U axis  solver {ucl:8.4f} m/s  theory {um_theory:8.4f}   error {e_u:+.1f} %")
    print(f"  {'PASS' if ok else 'FAIL'}")
    return ok


def main():
    names = [a for a in sys.argv[1:] if a in CASES] or list(CASES)
    oks = [run(nm) for nm in names]
    print("PASS" if all(oks) else "FAIL")
    return 0 if all(oks) else 1


if __name__ == "__main__":
    sys.exit(main())
