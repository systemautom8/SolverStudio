"""Flow verification 5: fully developed turbulent flow in a smooth round pipe, Re = 50,000.

D = 20 mm, L = 1000 mm (50 D), water rho = 1000 kg/m^3, mu = 0.001 Pa s, U = 2.5 m/s.
Reference friction factor (smooth pipe): Petukhov f = (0.79 ln Re - 1.64)^-2 = 0.02096 (within 1 % of Colebrook
and of the Princeton superpipe data at this Re) -> dp/dz = f / D * rho U^2 / 2 = 3275 Pa/m.
RANS with wall functions on a mesh that does not resolve the viscous sublayer: the accepted accuracy of this
approach is +/- 10 %, which is the tolerance here. Checked between z = 30 D and 45 D (developed flow), plus mass
conservation. Run for each turbulence model given on the command line (default: all).
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import model, fluids, pipeline, results  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out")


def run(tm, level=4):
    work = os.path.join(OUT, f"flow_turbpipe_{tm}")
    st = model.Study(name="turbpipe", type="internal")
    st.geometry = model.Geometry(kind="cylinder", dims={"r": 10, "h": 1000})
    st.fluid = fluids.Fluid("water-test", 1000.0, 0.001).to_dict()
    st.mesh.level = level
    st.solve.max_iterations = 3000
    st.solve.turbulence = "turbulent"
    if hasattr(st.solve, "turbulence_model"):
        st.solve.turbulence_model = tm
    tess = pipeline.tessellate(st, work)
    U, D, rho, mu = 2.5, 0.020, 1000.0, 0.001
    st.boundaries = [model.Boundary("inlet_velocity", [tess.find_face([0, 0, 0])], U, "Inlet"),
                     model.Boundary("outlet_pressure", [tess.find_face([0, 0, 1000])], 0.0, "Outlet")]
    pl, res, job = pipeline.run_blocking(st, work, tess=tess)
    if not res.get("ok"):
        print(f"{tm}: FAIL run did not finish: {res.get('msg', '')[:300]}")
        return False
    r = results.Results(work, st)
    Re = rho * U * D / mu
    f_ref = (0.79 * math.log(Re) - 1.64) ** -2
    g_ref = f_ref / D * rho * U ** 2 / 2
    g = (r.section_average("p", [0, 0, 600], [0, 0, 1]) - r.section_average("p", [0, 0, 900], [0, 0, 1])) / 0.300
    f = g * D / (rho * U ** 2 / 2)
    e = (g - g_ref) / g_ref * 100
    q_in, q_out = abs(r.flow_rate("bc0")), abs(r.flow_rate("bc1"))
    e_q = (q_out - q_in) / q_in * 100
    ucl = float(r.probe("U", [0, 0, 800])[2])
    ok = abs(e) < 10 and abs(e_q) < 0.5 and pl["regime"] == "turbulent"
    print(f"{tm}: cells {r.n_cells:,} iterations {r.iterations}  Re {Re:.0f} {pl['regime']}  dp/dz {g:.0f} Pa/m "
          f"(Petukhov {g_ref:.0f}, {e:+.1f} %)  f {f:.5f} (ref {f_ref:.5f})  U_axis/U {ucl / U:.3f} "
          f"(measured ~1.19-1.22)  imbalance {e_q:+.3f} %  {'PASS' if ok else 'FAIL'}")
    return ok


if __name__ == "__main__":
    models = sys.argv[1:] or list(getattr(model, "TURBULENCE_MODELS", {"kOmegaSST": ""}))
    oks = [run(m) for m in models]
    print("ALL PASS" if all(oks) else "SOME FAIL")
    sys.exit(0 if all(oks) else 1)
