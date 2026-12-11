"""Compressible verification 5: TURBULENT boundary layer on an adiabatic flat plate at Mach 2 (k-omega SST).

Channel 50 x 4 x 0.32 mm (four cells thick, frictionless sides: two-dimensional flow; one cell thick was tried
first - the mesher's background grid is offset from the CAD faces on purpose, so a one-cell slab is all snapped slivers
and the inlet/top corner blew up, 2026-12-09); the floor is the plate (no slip, adiabatic), air at
Mach 2, 288.15 K and 87 990 Pa (Reynolds number 2 million at the end of the plate), supersonic outlets at the end and
the top. Constant viscosity 1.81e-5 Pa s, Prandtl 0.71, free-stream turbulence 1 %. Mesh: 0.08 mm cubes -> first
cell centre at y+ ~ 44 at 75 % of the plate (wall functions, as the app uses them).
Reference: van Driest II (compressible transformation, adiabatic wall, recovery factor 0.89, constant viscosity ->
F_Rtheta = 1) of White & Christoph's incompressible local skin friction c_f = 0.455 / ln^2(0.06 Re_x): the usual
engineering estimate, about +-10 % against measurements.
Checked (OpenFOAM v2412, rhoCentralFoam + k-omega SST, the solver whose result the app shows):
    local wall shear stress over 70-80 % of the plate (OpenFOAM's own wallShearStress, wall functions included)
    within 12 % of the reference;
    wall temperature over 50-90 % of the plate between the laminar (0.89) and the turbulent (0.95) recovery
    temperature, 1 % margin either side.
SU2 (RANS SST, standard wall function) runs on OpenFOAM's own mesh. It is judged on finishing and on its wall
temperature; its wall shear is printed - and the app's cross-check must say 'verified' only when the two solvers'
friction forces agree within its 5 %, 'disagree' otherwise (never a wrong 'verified').
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import model, pipeline, results, gas  # noqa: E402

WORK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "flow_plate_turb")
L, H, W, MACH, P0, CELL = 50.0, 4.0, 0.32, 2.0, 87990.0, 0.08


def study():
    import gmsh
    os.makedirs(WORK, exist_ok=True)
    step = os.path.join(WORK, "plate.step")
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.occ.addBox(0, 0, 0, L, H, W)
    gmsh.model.occ.synchronize()
    gmsh.write(step)
    gmsh.finalize()
    st = model.Study(name="plate_turb", type="internal")
    st.geometry = model.Geometry(kind="file", path=step)
    st.gas = model.GasSettings(enabled=True, pressure=P0, viscous=True, mu=1.81e-5, Pr=0.71)
    st.gas.turbulence, st.gas.turb_intensity = "kOmegaSST", 0.01
    a = gas.state(st)["a"]
    st.mesh.cell_size_mm = CELL
    st.solve.max_iterations = 20000
    tess = pipeline.tessellate(st, WORK)
    f = tess.find_face
    st.boundaries = [model.Boundary("inlet_velocity", [f([0, H / 2, W / 2])], MACH * a, "Inlet"),
                     model.Boundary("outlet_supersonic", [f([L, H / 2, W / 2])], 0.0, "Outlet"),
                     model.Boundary("outlet_supersonic", [f([L / 2, H, W / 2])], 0.0, "Top"),
                     model.Boundary("slip_wall", [f([L / 2, H / 2, 0]), f([L / 2, H / 2, W])], 0.0, "Sides")]
    return st, tess


def cf_vd2(re_x, M, g=1.4, r=0.89):
    """Local skin friction, van Driest II, adiabatic wall, constant viscosity (F_Rtheta = 1)."""
    taw = 1 + r * (g - 1) / 2 * M ** 2                 # T_aw / T_e = T_w / T_e
    a2 = r * (g - 1) / 2 * M ** 2 / taw
    fc = (taw - 1) / math.asin(math.sqrt(a2)) ** 2
    return 0.455 / math.log(0.06 * re_x / fc) ** 2 / fc


def reference(st):
    s = gas.state(st)
    ue = MACH * s["a"]
    q = 0.5 * s["rho"] * ue ** 2
    per_m = s["rho"] * ue / st.gas.mu
    xs = np.linspace(0.7 * L, 0.8 * L, 21) * 1e-3
    tau = float(np.mean([cf_vd2(per_m * x, MACH) for x in xs])) * q
    g = s["gamma"]
    return dict(re=per_m * L * 1e-3, tau=tau, q=q, ue=ue,
                t_lam=s["T"] * (1 + 0.89 * (g - 1) / 2 * MACH ** 2), t_turb=s["T"] * (1 + 0.95 * (g - 1) / 2 * MACH ** 2))


def wall_shear_of(work):
    """Mean |wall shear stress| (Pa) over 70-80 % of the plate from OpenFOAM's VTK export of the walls patch."""
    import glob
    import pyvista as pv
    fs = glob.glob(os.path.join(work, "VTK", "walls", "*.vtk"))
    s = pv.read(max(fs, key=os.path.getmtime))
    s = s.point_data_to_cell_data() if "wallShearStress" not in s.cell_data else s
    ws = np.asarray(s.cell_data["wallShearStress"], float)
    c = np.asarray(s.cell_centers().points) * 1e3
    sel = (c[:, 1] < 1e-3) & (c[:, 0] > 0.7 * L) & (c[:, 0] < 0.8 * L)
    return float(np.mean(np.linalg.norm(ws[sel], axis=1))), int(sel.sum())


def main(which="both"):
    st, tess = study()
    if not gas.TURBULENT_GAS and which != "develop":
        # switched off after failing this benchmark (2026-12-09: wall shear -27.7 %, see gas.TURBULENT_GAS): the app
        # must refuse the study with the reason, never solve it. "develop" runs the benchmark itself.
        try:
            gas.check(st)
            print("FAIL: a turbulent gas study was accepted while turbulent gas is switched off")
            return 1
        except ValueError as e:
            good = "not available" in str(e)
            print(f"turbulent gas is switched off; the study is refused: {str(e)[:160]}  {'PASS' if good else 'FAIL'}")
            print("PASS" if good else "FAIL")
            return 0 if good else 1
    if which == "develop":
        gas.TURBULENT_GAS = True
        which = "both"
    ref = reference(st)
    print(f"Mach {MACH}, Re_L {ref['re']:.3g}; van Driest II wall shear over 70-80 % of the plate {ref['tau']:.2f} Pa; "
          f"adiabatic wall temperature {ref['t_lam']:.1f} K (laminar recovery) .. {ref['t_turb']:.1f} K (turbulent)",
          flush=True)
    ok = True
    if which == "reuse":       # judge the finished OpenFOAM result already in WORK (no new solve), then SU2
        from flowstudio import case
        pl, res, job = case.plan(st, pipeline.surface(st, WORK, tess)), {"ok": True}, None
        which = "both"
    else:
        pl, res, job = pipeline.run_blocking(st, WORK, tess=tess)
    if not res.get("ok"):
        print("FAIL: OpenFOAM run did not finish:", res.get("msg"))
        return 1
    r = results.Results(WORK, st)
    c = np.asarray(r.mesh.cell_centers().points)
    T = np.asarray(r.mesh.cell_data["T"])
    first = c[:, 1] < 1.01 * c[:, 1].min()
    tw = float(np.mean(T[first & (c[:, 0] > 0.5 * L) & (c[:, 0] < 0.9 * L)]))
    tau, n = wall_shear_of(WORK)
    e = (tau - ref["tau"]) / ref["tau"] * 100
    good_t = 0.99 * ref["t_lam"] <= tw <= 1.01 * ref["t_turb"]
    good = abs(e) < 12 and good_t
    ok &= good
    print(f"OpenFOAM v2412 wall shear over 70-80 % {tau:.2f} Pa ({n} wall faces; van Driest II {ref['tau']:.2f}, "
          f"{e:+.2f} %), wall temperature {tw:.2f} K ({ref['t_lam']:.1f} .. {ref['t_turb']:.1f})  [{r.n_cells:,} cells, "
          f"{job.steps if job else 'earlier run,'} iterations]  {'PASS' if good else 'FAIL'}", flush=True)
    f_of = abs(float(r.forces()["viscous"][0]))
    if which == "both":
        import pyvista as pv
        from solverstudio.modules.cfd import su2, crosscheck
        wd = os.path.join(WORK, "su2")
        os.makedirs(wd, exist_ok=True)
        print("SU2 mesh from OpenFOAM's:", su2.mesh_from_foam(os.path.join(WORK, "VTK"), os.path.join(wd, "mesh.su2")),
              flush=True)
        surf = pipeline.surface(st, WORK, tess)
        su2.write_cfg_gas(st, pl, wd, iters=3000, surf=surf)
        t = su2.run(wd, threads=12)
        _h, it = su2.history(wd)
        ff = su2.friction_force(wd, st)
        sf = pv.read(os.path.join(wd, "surface_flow.vtu"))
        Ps = np.asarray(sf.points) * 1000.0
        cfn = sorted(k for k in sf.point_data.keys() if k.lower().startswith("skin_friction"))
        cfx = np.asarray(sf.point_data[cfn[0]], float)
        cfx = cfx[:, 0] if cfx.ndim == 2 else cfx
        nearw = (Ps[:, 1] < 1e-6) & (Ps[:, 0] > 0.7 * L) & (Ps[:, 0] < 0.8 * L)
        tau2 = float(np.mean(np.abs(cfx[nearw]))) * ref["q"]
        m2 = pv.read(os.path.join(wd, "flow.vtu"))
        P2 = np.asarray(m2.points) * 1000.0
        T2 = np.asarray(m2.point_data["Temperature"])
        tw2 = float(np.mean(T2[(P2[:, 1] < 1e-6) & (P2[:, 0] > 0.5 * L) & (P2[:, 0] < 0.9 * L)]))
        f_su2 = abs(float(ff[0])) if ff is not None else float("nan")
        good2 = np.isfinite(f_su2) and 0.98 * ref["t_lam"] <= tw2 <= 1.02 * ref["t_turb"]
        ok &= good2
        print(f"SU2 (2nd solver, OpenFOAM's mesh) wall shear over 70-80 % {tau2:.2f} Pa ({(tau2 - ref['tau']) / ref['tau'] * 100:+.2f} % "
              f"vs van Driest II), wall temperature {tw2:.2f} K, {it} iterations, {t:.0f} s  {'PASS' if good2 else 'FAIL'}",
              flush=True)
        df = abs(f_of - f_su2) / max(f_of, f_su2) * 100
        status, rows, worst = crosscheck.compare(st, r, wd, pl)
        fr = [row for row in rows if "riction" in row[0]]
        want = "verified" if worst <= crosscheck.TOL else "disagree"
        good3 = bool(fr) and status == want and (df <= crosscheck.TOL * 100 or status == "disagree")
        ok &= good3
        for row in rows:
            print("    cross-check row:", row[0], row[1], row[2], None if row[3] is None else f"{row[3] * 100:.2f} %")
        print(f"friction force OpenFOAM {f_of * 1e3:.4f} mN, SU2 {f_su2 * 1e3:.4f} mN ({df:.1f} % apart); the app's "
              f"cross-check says '{status}' (largest difference {worst * 100:.1f} %; must be '{want}')  "
              f"{'PASS' if good3 else 'FAIL'}", flush=True)
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "both"))
