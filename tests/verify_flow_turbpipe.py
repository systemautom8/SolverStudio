"""Flow verification 5: fully developed turbulent flow in a smooth round pipe, Re = 50,000.

D = 20 mm, L = 1000 mm (50 D), water rho = 1000 kg/m^3, mu = 0.001 Pa s, U = 2.5 m/s.
Reference friction factor (smooth pipe): Colebrook's formula, 1/sqrt(f) = -4.0 log10(4.67 / (Re sqrt(f))) + 2.28 (f: Fanning,
Darcy's is 4 f = 0.02090): F. A. Morrison, "Data Correlation for Friction Factor in Smooth Pipes", Michigan Technological
University 2013, equation 1, https://pages.mtu.edu/~fmorriso/DataCorrelationForSmoothPipes2013.pdf
-> dp/dz = 4 f / D * rho U^2 / 2 = 3265 Pa/m. (Until 2026-12-25 Petukhov's formula stood here without a source; it is 0.3 % higher.)
Limit 10 %, the reason: such formulas hold "within an accuracy of +-15 %" (NPTEL, Viscous Incompressible Flow, module 5 lecture 5,
after White 2003, https://archive.nptel.ac.in/content/storage2/courses/101103004/module5/lec5/5.html); a model may not use that up.
Pressure gradient: least-squares line through all cells between z = 30 D and 45 D (developed flow; until 2026-12-25 from two cuts
through cell values, which are up to half a cell off at each end), plus mass conservation. Run for each turbulence model given on
the command line (default: all). Several Reynolds numbers and meshes, a separated flow: tests/bench_flow_turbulent.py.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import model, fluids, pipeline, results  # noqa: E402
from bench_flow_mesh import foam_slope  # noqa: E402
from bench_flow_turbulent import colebrook  # noqa: E402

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
    f_ref = 4.0 * colebrook(Re)
    g_ref = f_ref / D * rho * U ** 2 / 2
    g = foam_slope(r, 2, 600.0, 900.0)
    f = g * D / (rho * U ** 2 / 2)
    e = (g - g_ref) / g_ref * 100
    q_in, q_out = abs(r.flow_rate("bc0")), abs(r.flow_rate("bc1"))
    e_q = (q_out - q_in) / q_in * 100
    ucl = float(r.probe("U", [0, 0, 800])[2])
    ok = abs(e) < 10 and abs(e_q) < 0.5 and pl["regime"] == "turbulent"
    print(f"{tm}: cells {r.n_cells:,} iterations {r.iterations}  Re {Re:.0f} {pl['regime']}  dp/dz {g:.0f} Pa/m "
          f"(Colebrook {g_ref:.0f}, {e:+.1f} %)  f {f:.5f} (ref {f_ref:.5f})  U_axis/U {ucl / U:.3f} "
          f"(measured ~1.19-1.22)  imbalance {e_q:+.3f} %  {'PASS' if ok else 'FAIL'}")
    return ok


if __name__ == "__main__":
    models = sys.argv[1:] or list(getattr(model, "TURBULENCE_MODELS", {"kOmegaSST": ""}))
    oks = [run(m) for m in models]
    print("ALL PASS" if all(oks) else "SOME FAIL")
    sys.exit(0 if all(oks) else 1)
