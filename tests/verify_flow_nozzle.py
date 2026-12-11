"""Compressible verification 2: converging-diverging (Laval) nozzle, inviscid ideal gas (air, gamma 1.4).

Axisymmetric nozzle 60 mm long: inlet radius 15 mm, throat radius 10 mm at x = 20 mm, exit radius 12.990 mm
(exit area / throat area 1.6875 -> design exit Mach number 2.0), cosine-shaped wall with zero slope at the inlet,
throat and exit. Reservoir: total pressure 300 kPa, total temperature 288.15 K.

N1 fully expanded (supersonic outlet). One-dimensional isentropic theory:
      choked mass flow p0 A* sqrt(gamma / (R T0)) (2 / (gamma + 1))^((gamma + 1) / (2 (gamma - 1))) = 0.22263 kg/s,
      exit Mach 2.0, exit static pressure p0 * 0.12780.
      The real (curved) sonic surface passes slightly less than the 1-D value: mass flow within 2 %,
      area-averaged exit Mach within 3 %, exit pressure within 6 %.
N2 normal shock in the diverging part: the back pressure that puts the shock where area / throat area = 1.3
      (x = 34.25 mm). Checks: mass flow unchanged (still choked) within 2 %, shock position on the axis within
      3 mm, exit Mach number within 6 %.
Both on OpenFOAM v2412 (rhoCentralFoam) and SU2; the two solvers must agree within 2 % on mass flow and 3 % on
the exit Mach number.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import model, pipeline, results, gas, case  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "flow_nozzle")
RI, RT, XT, LEN, AR = 15.0, 10.0, 20.0, 60.0, 1.6875
RE = RT * math.sqrt(AR)
P0, T0 = 300e3, 288.15


def radius(x):
    x = np.asarray(x, float)
    conv = 0.5 * (RI + RT) + 0.5 * (RI - RT) * np.cos(np.pi * x / XT)
    div = RT + (RE - RT) * 0.5 * (1 - np.cos(np.pi * (x - XT) / (LEN - XT)))
    return np.where(x <= XT, conv, div)


def make_step(path):
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    xs = np.linspace(0, LEN, 61)
    pts = [occ.addPoint(float(x), float(radius(x)), 0) for x in xs]
    a0, a1 = occ.addPoint(0, 0, 0), occ.addPoint(LEN, 0, 0)
    wall = occ.addSpline(pts)
    loop = occ.addCurveLoop([occ.addLine(a0, pts[0]), wall, occ.addLine(pts[-1], a1), occ.addLine(a1, a0)])
    s = occ.addPlaneSurface([loop])
    occ.revolve([(2, s)], 0, 0, 0, 1, 0, 0, 2 * math.pi)
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def study(tag, back_pressure=None):
    wd = os.path.join(OUT, tag)
    os.makedirs(wd, exist_ok=True)
    step = os.path.join(wd, "nozzle.step")
    make_step(step)
    st = model.Study(name=tag, type="internal")
    st.geometry = model.Geometry(kind="file", path=step)
    st.gas = model.GasSettings(enabled=True, temperature=T0, pressure=101325.0)
    st.mesh.cell_size_mm = 0.8
    st.solve.max_iterations = 8000
    tess = pipeline.tessellate(st, wd)
    fin, fout = tess.find_face([0, 5, 0]), tess.find_face([LEN, 5, 0])
    st.boundaries = [model.Boundary("inlet_total", [fin], P0, "Inlet"),
                     model.Boundary("outlet_supersonic", [fout], 0.0, "Outlet") if back_pressure is None else
                     model.Boundary("outlet_pressure", [fout], back_pressure, "Outlet")]
    return st, tess, wd


def axis_shock(x, r, ma):
    """x (mm) where the Mach number on the axis falls through 1 behind the throat (None if it stays supersonic)."""
    sel = (r < 1.5) & (x > XT + 2)
    xs, ms = x[sel], ma[sel]
    o = np.argsort(xs)
    xs, ms = xs[o], ms[o]
    nb = max(len(xs) // 60, 1)
    xb = np.array([xs[i:i + nb].mean() for i in range(0, len(xs) - nb + 1, nb)])
    mb = np.array([ms[i:i + nb].mean() for i in range(0, len(xs) - nb + 1, nb)])
    for i in range(1, len(xb)):
        if mb[i - 1] >= 1.0 > mb[i]:
            return float(xb[i - 1] + (xb[i] - xb[i - 1]) * (mb[i - 1] - 1.0) / (mb[i - 1] - mb[i]))
    return None


def run_openfoam(st, tess, wd):
    pl, res, job = pipeline.run_blocking(st, wd, tess=tess)
    if not res.get("ok"):
        print("FAIL: OpenFOAM run did not finish:", res.get("msg"))
        return None, pl
    r = results.Results(wd, st)
    g = {k: v for k, v, _ in r.goal_table(pl)}
    c = np.asarray(r.mesh.cell_centers().points)
    out = dict(mdot=g["Inlet: mass flow"], mdot_out=g["Outlet: mass flow"], m_exit=g["Outlet: average Mach number"],
               p_exit=g["Outlet: average static pressure"],
               shock=axis_shock(c[:, 0], np.hypot(c[:, 1], c[:, 2]), np.asarray(r.mesh.cell_data["Ma"])),
               info=f"{r.n_cells:,} cells, {job.steps} iterations")
    return out, pl


def run_su2(st, tess, wd, pl):
    import pyvista as pv
    from solverstudio.modules.cfd import su2
    sd = os.path.join(wd, "su2")
    surf = pipeline.surface(st, wd, tess)
    su2.make_mesh(st, pl, sd, h_surf=0.9)
    su2.write_cfg(st, pl, sd, surf=surf)
    t = su2.run(sd, threads=12)
    h, n = su2.history(sd)
    m = pv.read(os.path.join(sd, "flow.vtu"))
    P = np.asarray(m.points) * 1000.0
    return dict(mdot=abs(h["Avg_Massflow(bc0)"]), mdot_out=abs(h["Avg_Massflow(bc1)"]), m_exit=h["Avg_Mach(bc1)"],
                p_exit=h["Avg_Press(bc1)"],
                shock=axis_shock(P[:, 0], np.hypot(P[:, 1], P[:, 2]), np.asarray(m.point_data["Mach"])),
                info=f"{m.n_cells:,} cells, {n} iterations, {t:.0f} s")


def main(which="both", only=None):
    A_t = math.pi * (RT * 1e-3) ** 2
    mdot_x = gas.choked_mass_flow(P0, T0, A_t)
    m1 = gas.mach_from_area(1.3, True)
    p0r = gas.normal_shock(m1)[4]
    me2 = gas.mach_from_area(AR * p0r, False)
    pb = P0 * p0r * gas.isentropic_p(me2)
    xs_exact = XT + (LEN - XT) / math.pi * math.acos(1 - 2 * (RT * math.sqrt(1.3) - RT) / (RE - RT))
    print(f"1-D theory: choked mass flow {mdot_x:.5f} kg/s; N1 exit Mach 2.000, exit pressure {P0 * gas.isentropic_p(2.0):.0f} Pa; "
          f"N2 back pressure {pb:.0f} Pa, shock Mach {m1:.3f} at x = {xs_exact:.2f} mm, exit Mach {me2:.4f}")
    ok = True
    for tag, back in (("N1", None), ("N2", pb)):
        if only and tag != only:
            continue
        st, tess, wd = study(tag, back)
        got = {}
        pl = None
        if which in ("both", "of"):
            got["OpenFOAM v2412"], pl = run_openfoam(st, tess, wd)
        if which in ("both", "su2"):
            if pl is None:
                pl = case.plan(st, pipeline.surface(st, wd, tess))
            got["SU2"] = run_su2(st, tess, wd, pl)
        for name, o in got.items():
            if o is None:
                ok = False
                continue
            e_m = (o["mdot"] - mdot_x) / mdot_x * 100
            e_c = (o["mdot_out"] - o["mdot"]) / o["mdot"] * 100
            if back is None:
                e_ma = (o["m_exit"] - 2.0) / 2.0 * 100
                e_p = (o["p_exit"] - P0 * gas.isentropic_p(2.0)) / (P0 * gas.isentropic_p(2.0)) * 100
                good = abs(e_m) < 2 and abs(e_c) < 0.5 and abs(e_ma) < 3 and abs(e_p) < 6 and o["shock"] is None
                print(f"{tag} {name:15s} mass flow {o['mdot']:.5f} kg/s ({e_m:+.2f} %), out - in {e_c:+.3f} %, exit Mach "
                      f"{o['m_exit']:.4f} ({e_ma:+.2f} %), exit pressure {o['p_exit']:.0f} Pa ({e_p:+.2f} %), "
                      f"{'no shock' if o['shock'] is None else 'SHOCK at %.1f mm' % o['shock']}  [{o['info']}]  "
                      f"{'PASS' if good else 'FAIL'}")
            else:
                e_ma = (o["m_exit"] - me2) / me2 * 100
                dx = (o["shock"] - xs_exact) if o["shock"] is not None else float("nan")
                good = abs(e_m) < 2 and abs(e_c) < 0.5 and abs(e_ma) < 6 and abs(dx) < 3
                print(f"{tag} {name:15s} mass flow {o['mdot']:.5f} kg/s ({e_m:+.2f} %), out - in {e_c:+.3f} %, exit Mach "
                      f"{o['m_exit']:.4f} ({e_ma:+.2f} %), shock on the axis at "
                      f"{'none' if o['shock'] is None else '%.2f' % o['shock']} mm ({dx:+.2f} mm)  [{o['info']}]  "
                      f"{'PASS' if good else 'FAIL'}")
            ok &= bool(good)
        if len(got) == 2 and all(got.values()):
            a, b = got["OpenFOAM v2412"], got["SU2"]
            d_m = abs(a["mdot"] - b["mdot"]) / max(a["mdot"], b["mdot"]) * 100
            d_ma = abs(a["m_exit"] - b["m_exit"]) / max(a["m_exit"], b["m_exit"]) * 100
            good = d_m < 2 and d_ma < 3
            print(f"{tag} OpenFOAM vs SU2: mass flow differs {d_m:.2f} %, exit Mach {d_ma:.2f} %  {'PASS' if good else 'FAIL'}")
            ok &= good
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "both", sys.argv[2] if len(sys.argv) > 2 else None))
