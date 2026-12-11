"""Compressible verification 1: oblique shock on a 10 degree ramp at Mach 2 (inviscid, ideal gas, gamma 1.4).

Channel 100 x 70 x 10 mm, floor flat for 20 mm and then rising at 10 degrees; air at 101325 Pa, 288.15 K enters at
Mach 2 (680.6 m/s) and leaves through a supersonic outlet; all walls frictionless (the two side walls make the flow
two-dimensional). Exact solution (theta-beta-Mach relation and normal-shock relations):
    shock angle 39.314 deg, pressure ratio 1.70658, Mach number behind the shock 1.64052.
Checks, for OpenFOAM v2412 (rhoCentralFoam) and for SU2 (independent second solver):
    mean pressure on the ramp behind the shock within 1 %, Mach number behind the shock within 1 %,
    shock angle within 1 degree, mass flow in = mass flow out within 0.5 %; the two solvers within 2 % of each other.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import model, pipeline, results, gas, case  # noqa: E402

WORK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "flow_wedge")
THETA, MACH, X0, LX, LY, LZ = 10.0, 2.0, 20.0, 100.0, 70.0, 10.0


def make_step(path):
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    yr = (LX - X0) * math.tan(math.radians(THETA))
    pts = [(0, 0), (X0, 0), (LX, yr), (LX, LY), (0, LY)]
    ps = [occ.addPoint(x, y, 0) for x, y in pts]
    ls = [occ.addLine(ps[i], ps[(i + 1) % len(ps)]) for i in range(len(ps))]
    s = occ.addPlaneSurface([occ.addCurveLoop(ls)])
    occ.extrude([(2, s)], 0, 0, LZ)
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def study():
    os.makedirs(WORK, exist_ok=True)
    step = os.path.join(WORK, "wedge.step")
    make_step(step)
    st = model.Study(name="wedge", type="internal")
    st.geometry = model.Geometry(kind="file", path=step)
    st.gas = model.GasSettings(enabled=True)
    a = gas.state(st)["a"]
    st.mesh.cell_size_mm = 1.0
    st.solve.max_iterations = 8000
    tess = pipeline.tessellate(st, WORK)
    st.boundaries = [model.Boundary("inlet_velocity", [tess.find_face([0, LY / 2, LZ / 2])], MACH * a, "Inlet"),
                     model.Boundary("outlet_supersonic", [tess.find_face([LX, 40, LZ / 2])], 0.0, "Outlet")]
    return st, tess


def measure(tag, x, y, p, ma, mdot_in, mdot_out):
    """x, y (mm), p (Pa), ma: cell or point samples of the whole field."""
    beta, m2, pr = gas.oblique_shock(MACH, THETA)
    p1 = 101325.0
    ramp_y = (x - X0) * math.tan(math.radians(THETA))
    behind = (x > 45) & (x < 90) & (y > ramp_y + 1.0) & (y < ramp_y + 6.0)       # near the ramp, behind the shock
    p2 = float(np.mean(p[behind]))
    m2s = float(np.mean(ma[behind]))
    # shock position at x = 70 .. 90 mm: height where p crosses the mean of the two states
    angs = []
    for xs in (70.0, 80.0, 90.0):
        col = np.abs(x - xs) < 0.6
        yy, pp = y[col], p[col]
        o = np.argsort(yy)
        yy, pp = yy[o], pp[o]
        k = np.where(pp > 0.5 * (p1 + pr * p1))[0]
        k = k[yy[k] > (xs - X0) * math.tan(math.radians(THETA)) + 3]
        angs.append(math.degrees(math.atan2(float(yy[k].max()), xs - X0)))
    b = float(np.mean(angs))
    e_p, e_m = (p2 / p1 - pr) / pr * 100, (m2s - m2) / m2 * 100
    e_q = (mdot_out - mdot_in) / mdot_in * 100
    ok = abs(e_p) < 1 and abs(e_m) < 1 and abs(b - beta) < 1 and abs(e_q) < 0.5
    print(f"{tag:16s} p2/p1 {p2 / p1:.4f} (exact {pr:.4f}, {e_p:+.2f} %)  Mach behind {m2s:.4f} (exact {m2:.4f}, "
          f"{e_m:+.2f} %)  shock angle {b:.2f} deg (exact {beta:.2f})  mass flow in {mdot_in:.5f} out {mdot_out:.5f} "
          f"kg/s ({e_q:+.2f} %)  {'PASS' if ok else 'FAIL'}")
    return ok, p2 / p1, m2s


def openfoam(st, tess):
    pl, res, job = pipeline.run_blocking(st, WORK, tess=tess)
    if not res.get("ok"):
        print("FAIL: OpenFOAM run did not finish:", res.get("msg"))
        return False, None, None, pl
    r = results.Results(WORK, st)
    c = np.asarray(r.mesh.cell_centers().points)
    g = {k: v for k, v, _ in r.goal_table(pl)}
    print(f"OpenFOAM v2412: {r.n_cells:,} cells, {job.steps} iterations")
    ok, pr, m2 = measure("OpenFOAM v2412", c[:, 0], c[:, 1], np.asarray(r.mesh.cell_data["p"]),
                         np.asarray(r.mesh.cell_data["Ma"]), g["Inlet: mass flow"], g["Outlet: mass flow"])
    return ok, pr, m2, pl


def su2_run(st, tess, pl):
    import pyvista as pv
    from solverstudio.modules.cfd import su2
    wd = os.path.join(WORK, "su2")
    surf = pipeline.surface(st, WORK, tess)
    print(su2.make_mesh(st, pl, wd, h_surf=1.2), flush=True)
    su2.write_cfg(st, pl, wd, surf=surf)
    t = su2.run(wd, threads=12)
    h, n = su2.history(wd)
    m = pv.read(os.path.join(wd, "flow.vtu"))
    P = np.asarray(m.points) * 1000.0
    print(f"SU2: {m.n_cells:,} cells, {n} iterations, {t:.0f} s")
    return measure("SU2", P[:, 0], P[:, 1], np.asarray(m.point_data["Pressure"]), np.asarray(m.point_data["Mach"]),
                   abs(h["Avg_Massflow(bc0)"]), abs(h["Avg_Massflow(bc1)"]))


def main(which="both"):
    st, tess = study()
    ok = True
    pr_of = pr_su = None
    pl = None
    if which in ("both", "of"):
        o, pr_of, _, pl = openfoam(st, tess)
        ok &= o
    if which in ("both", "su2"):
        if pl is None:
            pl = case.plan(st, pipeline.surface(st, WORK, tess))
        o, pr_su, _ = su2_run(st, tess, pl)
        ok &= o
    if pr_of and pr_su:
        d = abs(pr_of - pr_su) / max(pr_of, pr_su) * 100
        print(f"OpenFOAM vs SU2: ramp pressure differs by {d:.2f} %  {'PASS' if d < 2 else 'FAIL'}")
        ok &= d < 2
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "both"))
