"""Gas flat plates at Mach 2 on ONE structured, wall-resolved grid for OpenFOAM v2412 and SU2 (plan items B1, B2).

    python tests/bench_gas_plate.py laminar   [of|su2|both] [--coarse]     B2
    python tests/bench_gas_plate.py turbulent [of|su2|both] [--coarse]     B1

Both solvers run the application's own set-up for the study (flowstudio.gas.write_esi_case: fields, boundary
conditions, thermophysics, schemes, solver; solverstudio.modules.cfd.su2.write_cfg_gas: SU2's configuration) on the
same grid (flowstudio.plate2d: a channel one cell thick, frictionless sides, Mach 2 supersonic inlet ahead of a
frictionless run-up, the plate from x = 0 to L as the only no-slip, adiabatic wall, supersonic outlets at the end and
the top). Air: 288.15 K, gamma 1.4, R 287.05, constant viscosity 1.81e-5 Pa s, Pr 0.71.

Reference values (sources and verbatim quotes: docs/research_closeout_flow_fracture_battery.md sections 1.5 and 2,
docs/research_flow_b1_b3.md):
* laminar (B2), Re_L = 1e5: the similarity solution of the compressible boundary-layer equations for constant
  viscosity, flowstudio.gas.flat_plate_laminar (Blasius 0.6641 at Mach 0; with C = rho mu / (rho_e mu_e) constant it
  gives 0.6641 at every Mach number - the Chapman-Rubesin limit): local C_f sqrt(Re_x); and what the pressure adds that
  the growing layer makes itself (S. H. Maslen, NACA TN 2818, 1952, eq. (4) p. 6,
  https://ntrs.nasa.gov/citations/19930083597; flowstudio.gas.plate_friction): 1.8 % of the friction at x = L/2, 1.3 %
  at 0.9 L. Until 2026-12-25 it was left out ("a pressure rise of about 1 %"; it is 2.0 % at x = L/2, and both solvers
  show it to 0.01 %), and the result was booked as the solvers' error. Against the complete reference the recorded run
  of 2026-12-21 reads: OpenFOAM +1.9 to +2.8 % (was +3.7 to +4.1), SU2 -0.5 to +1.0 % (was +1.1 to +2.4).
* turbulent (B1), Re_L = 1e7: van Driest II with the Karman-Schoenherr law on Re_theta, adiabatic wall, recovery
  factor 0.89 - as on the NASA TMR 2DZPH page; F_Rtheta = mu_inf / mu_w = 1 for the constant viscosity. Re_theta is
  integrated from each solver's own velocity and density profile (as the TMR does). The TMR's verified SST codes
  (CFL3D, FUN3D) land 1-4 % below van Driest II at Mach 2.

Checks, fixed before the first run (never widened):
* laminar: local wall shear stress at x/L = 0.5, 0.6, 0.7, 0.8, 0.9 within 5 % of the reference on each
  solver, and the two solvers within 5 % of each other (the cross-check tolerance) at every station;
* turbulent: local skin friction at the same stations within 10 % of van Driest II at the solver's own Re_theta, on
  each solver (plan B1);
* both: wall temperature over 50-90 % of the plate within 3 % of the adiabatic wall temperature (laminar: the
  similarity value; turbulent: recovery factor 0.89), and the run settled: the friction force on the plate changed
  less than 0.5 % over the last 20 % of the iterations.
--coarse: half the cells in each direction (development; not a benchmark result).
"""
import glob
import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from flowstudio import plate2d, gas  # noqa: E402

MACH, T0, MU, PR = 2.0, 288.15, 1.81e-5, 0.71
STATIONS = (0.5, 0.6, 0.7, 0.8, 0.9)
# Channel height H: the leading edge sends a weak shock out at ~30-40 degrees; a top boundary the flow runs along
# (supersonic outlet) sends it back, and at H = 4 mm it came back onto the plate at x/L ~ 0.69 (2026-12-14:
# OpenFOAM's wall pressure +5 %, on the coarse grid +-20 %, friction +40..+180 %; SU2's characteristic outlet
# absorbs it). The reflection returns at x ~ 2 H / tan(beta) - past the plate's end for H = 8 mm (laminar); the
# turbulent plate is 50 mm long: H = 25 mm. The first wall spacing and the cell count are unchanged.
# OpenFOAM's turbulent plate starts from the settled solution of the coarse grid (half the cells each way), mapped onto
# the full one (coarse_first: its iterations) - ordinary grid sequencing. A cold start on the full grid at Courant 0.3 was
# still 137-261 % high after 60000 iterations (2026-12-15); from the coarse solution at 0.1 it settles about 4 % below van
# Driest II, next to SU2 (2026-12-21). The checks below are the same for either start.
# OpenFOAM iterations: 40000 / 60000 until 2026-12-15, at local Courant number 0.3; these wall-resolved grids now
# run at 0.1 (gas.MAX_CO_WALL_RESOLVED), so about three times as many are needed to settle.
CASES = {
    # L, H, W, run-up (mm); cells: run-up, plate, wall-normal; first spacing at the leading edge and at the wall (mm)
    "laminar": dict(L=20.0, H=8.0, W=0.1, x_up=2.0, n_up=16, nx=160, ny=80, dx_le=0.01, y1=0.002, re_l=1e5,
                    turbulence="laminar", of_iters=160000, su2_iters=20000, tol=5.0),
    "turbulent": dict(L=50.0, H=25.0, W=0.1, x_up=2.0, n_up=16, nx=200, ny=110, dx_le=0.005, y1=1e-4, re_l=1e7,
                      turbulence="kOmegaSST", of_iters=40000, coarse_first=100000, su2_iters=30000, tol=10.0),
}


def setup(kind, coarse):
    c = dict(CASES[kind])
    if coarse:
        c.update(n_up=c["n_up"] // 2, nx=c["nx"] // 2, ny=c["ny"] // 2, dx_le=2 * c["dx_le"], y1=2 * c["y1"],
                 of_iters=c["of_iters"] // 2, su2_iters=c["su2_iters"] // 2)
    work = os.path.join(ROOT, "tests", "_out", f"gas_plate_{kind}" + ("_coarse" if coarse else ""))
    a = (1.4 * 287.05 * T0) ** 0.5
    U = MACH * a
    rho = c["re_l"] * MU / (U * c["L"] * 1e-3)
    p = rho * 287.05 * T0
    st, tess, names = plate2d.plate_study(work, f"plate_{kind}", c["L"], c["H"], c["W"], c["x_up"], MACH, p, T=T0,
                                          mu=MU, Pr=PR, turbulence=c["turbulence"], iters=c["of_iters"])
    st.solve.goal_tolerance = 1e-9            # run all the iterations: the settling is judged from the history
    g = plate2d.Grid(c["L"], c["H"], c["W"], c["x_up"], c["n_up"], c["nx"], c["ny"], c["dx_le"], c["y1"])
    return c, work, st, tess, names, g, dict(U=U, rho=rho, p=p, q=0.5 * rho * U * U, a=a)


def reference(kind, c, fs, x_mm, re_theta=None):
    """Reference skin friction (on the free-stream dynamic pressure) at x (mm)."""
    re_x = fs["rho"] * fs["U"] * x_mm * 1e-3 / MU
    if kind == "laminar":
        return float(gas.plate_friction(MACH, re_x, PR, 1.4, sol=_sim())[0])
    return plate2d.cf_vd2_theta(re_theta, MACH)


_SIM = {}


def _sim():
    if not _SIM:
        _SIM.update(gas.flat_plate_laminar(MACH, PR, 1.4))
    return _SIM


def t_adiabatic(kind):
    return T0 * (_sim()["taw"] if kind == "laminar" else 1 + 0.89 * 0.2 * MACH ** 2)


def settled(series):
    """Relative change of the last value against the value 20 % of the run earlier."""
    s = np.asarray(series, float)
    if len(s) < 10:
        return float("inf")
    k = int(0.8 * len(s))
    return float(abs(s[-1] - s[k]) / max(abs(s[-1]), 1e-300))


# ---------------------------------------------------------------------------------------------------- OpenFOAM
def run_of(kind, c, work, st, tess, names, g, log=print):
    for d in ("VTK", "postProcessing", "native"):
        import shutil
        shutil.rmtree(os.path.join(work, d), ignore_errors=True)
    surf, pl, info = plate2d.prepare(st, tess, work, g, names)
    gr = os.path.join(work, "case", "gas_run.json")
    run = json.load(open(gr))
    run["min_iter"] = int(c["of_iters"])      # no early stop: all iterations, settling judged afterwards
    json.dump(run, open(gr, "w"))
    if c.get("coarse_first") and not work.endswith("_coarse"):
        start_from_coarse(kind, c, work, log)
    log(f"OpenFOAM case: {run['app']}, {info['cells']:,} cells, patches {info['patches']}", flush=True)
    t = time.time()
    ok, msg, job = plate2d.run_foam(st, work, log=lambda s: log(s, flush=True))
    return ok, msg, time.time() - t, pl, surf


def start_from_coarse(kind, c, work, log=print):
    """Solve the coarse grid and map its last fields onto the full grid's start fields (OpenFOAM's mapFields)."""
    import shutil
    from flowstudio import foam
    keep = dict(CASES[kind])
    try:
        CASES[kind] = dict(keep, of_iters=2 * c["coarse_first"], coarse_first=0)       # (setup halves the iterations)
        c2, w2, st2, tess2, names2, g2, _fs = setup(kind, True)
    finally:
        CASES[kind] = keep
    log(f"coarse start: {g2.describe()}, {c2['of_iters']} iterations", flush=True)
    ok, msg, t, _pl, _surf = run_of(kind, c2, w2, st2, tess2, names2, g2, log)
    if not ok:
        raise RuntimeError(f"the coarse start did not finish: {msg}")
    log(f"coarse start: {t:.0f} s", flush=True)
    inst = foam.native_install()
    tmp = os.path.join(work, "map")
    shutil.rmtree(tmp, ignore_errors=True)
    shutil.copytree(os.path.join(work, "case", "esi_case"), tmp)
    foam.Job._native_scoped_names(tmp)
    rc, out = foam.native_run(inst, ["mapFields", os.path.join(w2, "native", "esi"), "-consistent", "-sourceTime",
                                     "latestTime"], tmp)
    if rc:
        raise RuntimeError("mapFields failed: " + out[-400:])
    shutil.rmtree(os.path.join(work, "case", "esi_case", "0"))
    shutil.copytree(os.path.join(tmp, "0"), os.path.join(work, "case", "esi_case", "0"))
    shutil.rmtree(tmp, ignore_errors=True)


def of_profiles(work, g, fs):
    import pyvista as pv
    vols = [f for f in glob.glob(os.path.join(work, "VTK", "*.vtk"))]
    m = pv.read(max(vols, key=os.path.getmtime))
    cc = np.asarray(m.cell_centers().points) * 1e3
    xc, yc = 0.5 * (g.x[1:] + g.x[:-1]), 0.5 * (g.y[1:] + g.y[:-1])
    ii, jj = np.meshgrid(np.arange(g.nx), np.arange(g.ny))
    if m.n_cells != g.n_cells or not np.allclose(cc[:, 0], xc[ii.ravel()], atol=1e-6) \
            or not np.allclose(cc[:, 1], yc[jj.ravel()], atol=1e-6):
        raise RuntimeError("OpenFOAM's result cells are not in the grid's order")
    U = np.asarray(m.cell_data["U"])[:, 0].reshape(g.ny, g.nx)
    T = np.asarray(m.cell_data["T"]).reshape(g.ny, g.nx)
    rho = np.asarray(m.cell_data["rho"]).reshape(g.ny, g.nx) if "rho" in m.cell_data else \
        np.asarray(m.cell_data["p"]).reshape(g.ny, g.nx) / (287.05 * T)
    ws = glob.glob(os.path.join(work, "VTK", "walls", "*.vtk"))
    s = pv.read(max(ws, key=os.path.getmtime))
    tau = np.linalg.norm(np.asarray(s.cell_data["wallShearStress"], float), axis=1)
    xs = np.asarray(s.cell_centers().points)[:, 0] * 1e3
    o = np.argsort(xs)
    return dict(xc=xc, yc=yc, U=U, T=T, rho=rho, x_wall=xs[o], tau=tau[o] * 1.0)


def of_history(work):
    """Viscous x-force on the plate per iteration from OpenFOAM's forces function object."""
    fs = glob.glob(os.path.join(work, "postProcessing", "forces_walls", "*", "force.dat"))
    if not fs:
        return []
    from flowstudio.results import _last_numbers
    rows = _last_numbers(sorted(fs)[-1])
    # columns: time, total (3), pressure (3), viscous (3)
    return [r[7] for r in rows if len(r) >= 10]


# ---------------------------------------------------------------------------------------------------- SU2
def run_su2(kind, c, work, st, names, g, pl, surf, log=print):
    from solverstudio.modules.cfd import su2
    wd = os.path.join(work, "su2")
    os.makedirs(wd, exist_ok=True)
    marks = g.write_su2(os.path.join(wd, "mesh.su2"), names)
    su2.write_cfg_gas(st, pl, wd, iters=c["su2_iters"], surf=surf, structured=True)
    log(f"SU2 mesh: the same {g.n_cells:,} hexahedra, markers {marks}", flush=True)
    t = su2.run(wd, threads=8)
    return wd, t


def su2_profiles(wd, g):
    import pyvista as pv
    m = pv.read(os.path.join(wd, "flow.vtu"))
    P = np.asarray(m.points) * 1e3
    k0 = P[:, 2] < 0.5 * g.W
    i = np.clip(np.searchsorted(g.x, P[:, 0] - 1e-9), 0, g.nx)
    i = np.where(np.abs(g.x[np.clip(i - 1, 0, g.nx)] - P[:, 0]) < np.abs(g.x[i] - P[:, 0]), i - 1, i)
    j = np.clip(np.searchsorted(g.y, P[:, 1] - 1e-12), 0, g.ny)
    j = np.where(np.abs(g.y[np.clip(j - 1, 0, g.ny)] - P[:, 1]) < np.abs(g.y[j] - P[:, 1]), j - 1, j)
    U = np.full((g.ny + 1, g.nx + 1), np.nan)
    T, R = U.copy(), U.copy()
    rho = np.asarray(m.point_data["Density"])
    vel = np.asarray(m.point_data["Velocity"]) if "Velocity" in m.point_data else \
        np.asarray(m.point_data["Momentum"]) / rho[:, None]
    U[j[k0], i[k0]] = vel[k0, 0]
    T[j[k0], i[k0]] = np.asarray(m.point_data["Temperature"])[k0]
    R[j[k0], i[k0]] = rho[k0]
    if np.isnan(U).any():
        raise RuntimeError("SU2's result points do not cover the grid")
    sf = pv.read(os.path.join(wd, "surface_flow.vtu"))
    Ps = np.asarray(sf.points) * 1e3
    cfn = sorted(n for n in sf.point_data.keys() if n.lower().startswith("skin_friction"))
    cf = np.asarray(sf.point_data[cfn[0]], float)
    cf = np.linalg.norm(cf, axis=1) if cf.ndim == 2 else np.abs(cf)
    on = (Ps[:, 1] < 1e-9) & (Ps[:, 2] < 0.5 * g.W) & (Ps[:, 0] >= 0)
    o = np.argsort(Ps[on, 0])
    return dict(U=U, T=T, rho=R, x_wall=Ps[on, 0][o], cf=cf[on][o])


def su2_history(wd):
    import csv
    with open(os.path.join(wd, "history.csv"), newline="") as fh:
        rows = list(csv.reader(fh))
    head = [h.strip().strip('"') for h in rows[0]]
    k = next((n for n, h in enumerate(head) if h in ("CD", "Drag")), None)
    return [float(r[k]) for r in rows[1:]] if k is not None else []


# ---------------------------------------------------------------------------------------------------- judge
def stations(kind, c, g, fs, prof, solver):
    """[(x/L, cf, Re_theta, cf_ref, error %)] at STATIONS; wall temperature over 50-90 % of the plate."""
    out = []
    for s in STATIONS:
        x = s * c["L"]
        if solver == "of":
            cf = float(np.interp(x, prof["x_wall"], prof["tau"])) / fs["q"]
            i, _ = g.column(x)
            y, u, r = prof["yc"] * 1e-3, prof["U"][:, i], prof["rho"][:, i]
        else:
            cf = float(np.interp(x, prof["x_wall"], prof["cf"]))
            i = int(np.argmin(np.abs(g.x - x)))
            y, u, r = g.y[1:] * 1e-3, prof["U"][1:, i], prof["rho"][1:, i]
        th = plate2d.momentum_thickness(y, r, u, fs["rho"], fs["U"])
        re_t = fs["rho"] * fs["U"] * th / MU
        ref = reference(kind, c, fs, x, re_t)
        out.append((s, cf, re_t, ref, (cf - ref) / ref * 100))
    if solver == "of":
        xc = prof["xc"]
        sel = (xc > 0.5 * c["L"]) & (xc < 0.9 * c["L"])
        tw = float(np.mean(prof["T"][0, sel]))
    else:
        sel = (g.x > 0.5 * c["L"]) & (g.x < 0.9 * c["L"])
        tw = float(np.mean(prof["T"][0, sel]))
    return out, tw


def report(kind, c, tag, rows, tw, change, extra=""):
    tol = c["tol"]
    taw = t_adiabatic(kind)
    et = (tw - taw) / taw * 100
    ok_cf = all(abs(r[4]) <= tol for r in rows)
    ok_t = abs(et) <= 3.0
    ok_s = change <= 0.005
    ref_name = "Maslen" if kind == "laminar" else "van Driest II"
    print(f"{tag}: {extra}", flush=True)
    for s, cf, rt, ref, e in rows:
        print(f"    x/L {s:.1f}: c_f {cf:.5e}  Re_theta {rt:8.1f}  {ref_name} {ref:.5e}  {e:+6.2f} %  "
              f"{'ok' if abs(e) <= tol else 'OUT'}", flush=True)
    print(f"    wall temperature over 50-90 %: {tw:.2f} K (adiabatic {taw:.2f} K, {et:+.2f} %)  {'ok' if ok_t else 'OUT'}"
          f"; friction force changed {change * 100:.3f} % over the last 20 % of the run  {'ok' if ok_s else 'OUT'}",
          flush=True)
    good = ok_cf and ok_t and ok_s
    print(f"{tag}: {'PASS' if good else 'FAIL'} (c_f within {tol:g} % of {ref_name} at every station, wall temperature "
          f"within 3 %, settled)", flush=True)
    return good


def main(argv):
    kind = argv[0] if argv else "laminar"
    which = next((a for a in argv[1:] if a in ("of", "su2", "both")), "both")
    coarse = "--coarse" in argv
    gas.TURBULENT_GAS = True                   # the benchmark itself (the app's switch decides what users get)
    if "--pimple" in argv:                     # development: laminar viscous gas on rhoPimpleFoam
        gas.PIMPLE_VISCOUS = True
    for a in argv:
        if a.startswith("--co="):              # development: Courant number of the rhoPimpleFoam runs
            gas.PIMPLE_CO = float(a[5:])
    over = {a.split("=")[0][2:]: int(a.split("=")[1]) for a in argv if a.startswith(("--of=", "--su2="))}
    if over:                                   # development: fewer iterations
        CASES[kind] = dict(CASES[kind], **{f"{k}_iters": v * (2 if coarse else 1) for k, v in over.items()})
    c, work, st, tess, names, g, fs = setup(kind, coarse)
    print(f"{kind} Mach {MACH} flat plate, Re_L {c['re_l']:.3g} (p {fs['p']:.1f} Pa, U {fs['U']:.2f} m/s, rho "
          f"{fs['rho']:.5f} kg/m3); {g.describe()}{'  [COARSE: development only]' if coarse else ''}", flush=True)
    ok, res = True, {}
    pl = surf = None
    if which in ("of", "both"):
        good, msg, t, pl, surf = run_of(kind, c, work, st, tess, names, g)
        if not good:
            print(f"FAIL: OpenFOAM did not finish: {msg}")
            return 1
        prof = of_profiles(work, g, fs)
        rows, tw = stations(kind, c, g, fs, prof, "of")
        h = of_history(work)
        res["of"] = rows
        ok &= report(kind, c, "OpenFOAM v2412", rows, tw, settled(h),
                     f"{len(h)} iterations, {t:.0f} s (one process), {msg}")
    if which in ("su2", "both"):
        if pl is None:
            from flowstudio import pipeline, case
            surf = tess
            pl = case.plan(st, surf)
        wd, t = run_su2(kind, c, work, st, names, g, pl, surf)
        prof = su2_profiles(wd, g)
        rows, tw = stations(kind, c, g, fs, prof, "su2")
        h = su2_history(wd)
        res["su2"] = rows
        ok &= report(kind, c, "SU2", rows, tw, settled(h), f"{len(h)} iterations, {t:.0f} s")
    if len(res) == 2:
        worst = max(abs(a[1] - b[1]) / max(a[1], b[1]) for a, b in zip(res["of"], res["su2"])) * 100
        good = worst <= 5.0 or kind == "turbulent"
        print(f"OpenFOAM vs SU2: largest difference of the local skin friction over the stations {worst:.2f} % "
              f"(cross-check tolerance 5 %){'' if kind == 'laminar' else ' - reported, not judged (B1 judges each against van Driest II)'}"
              f"  {'PASS' if good else 'FAIL'}", flush=True)
        ok &= good
    if coarse:
        print("(coarse grid: development run, not a benchmark result)")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
