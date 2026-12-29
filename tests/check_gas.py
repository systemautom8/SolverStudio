"""Compressible gas: what the program refuses, says and compares, and the formulas its benchmarks stand on (no solver, a minute).

  G1  the formulas of flowstudio/gas.py against published tables: oblique shock, normal shock, cone, laminar plate
  G2  a run with friction does not stop while the friction still falls (the pressure force hid it: found 2026-12-25)
  G3  SU2's run counts as settled by its results, not by a residual it cannot reach; a run whose results still move does not
  G4  a run with friction whose friction still moves is not settled, although SU2's history does not show it
  G5  a result shown in the window is compared: outlet pressure of a supersonic outlet, force on the walls and its
      direction, the lift, the two halves of the drag; a value that is no number in one solver is never an agreement
  G6  refused before the run, with what to do instead: every input the gas solver cannot take
  G7  said before the run: hot air, slow gas, a throat a few cells wide, a box too narrow for the shock wave
  G8  said after the run, from its own files: a "supersonic" outlet left slower than sound, an outlet pressure that cannot
      act, a jet that would leave the nozzle's wall, a shock standing in the inlet, air cold enough to turn liquid, gas
      flowing in through an outlet
  G9  the drag of the faces behind a part is told apart from the drag of its front, with its upper limit (a vacuum)
  G10 the force on the cut planes of a quarter model is not added to the force on the walls
  G11 the static-pressure outlet lets a supersonic jet go; SU2's iteration limit follows "Maximum iterations", and its
      stopping residual the size of the cells
  G12 a flow that swings around averages that stand still is reported as those averages, with the size of the swing; one
      that drifts, swings slowly or swings far is not
Exit code 0 = every check passed. Arguments: names of single checks (G3 G5).

Published values used in G1 (opened 2026-12-25)
  J. W. Slater, NPARC Alliance Validation Archive, NASA Glenn: Mach 2.5 on a 15 degree wedge,
    https://www.grc.nasa.gov/www/wind/valid/wedge/wedge.html ; normal shock at Mach 1.3, .../valid/normal/normal.html
  J. L. Sims, "Tables for Supersonic Flow Around Right Circular Cones at Zero Angle of Attack", NASA SP-3004, 1964, table 2
    p. 7 and table 7 p. 12, half angle 10 degrees, https://ntrs.nasa.gov/citations/19640009035
  E. R. van Driest, "Investigation of Laminar Boundary Layer in Compressible Fluids Using the Crocco Method", NACA TN 2597,
    1952, fig. 7 p. 34 (insulated plate, Prandtl number 0.75, Sutherland's viscosity with theta = 0.505; read to +-0.003)
    and p. 20 (recovery factor), https://ntrs.nasa.gov/citations/19930083425
  S. H. Maslen, "Second Approximation to Laminar Compressible Boundary Layer on Flat Plate in Slip Flow", NACA TN 2818, 1952,
    eq. (4) p. 6 with the table on p. 8, https://ntrs.nasa.gov/citations/19930083597
"""
import csv
import math
import os
import shutil
import sys
import types

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import numpy as np  # noqa: E402
from flowstudio import case, foam, gas, model, pipeline  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "check_gas")
bad = []


def check(name, ok, text=""):
    print(f"  {'pass' if ok else 'FAIL'}  {name}  {text}", flush=True)
    if not ok:
        bad.append(name)
    return ok


def fresh(name):
    d = os.path.join(OUT, name)
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    return d


def near(a, b, tol):
    return abs(a - b) <= tol * abs(b)


# ------------------------------------------------------------------------------------------------ the formulas
def G1():
    ps, m2, beta = gas.oblique_shock(2.5, 15.0)[:3]
    vals = sorted((float(ps), float(m2), float(beta)))
    check("G1 oblique shock, Mach 2.5 on 15 degrees (NPARC: Mach 1.873526, pressure 2.467500, 36.94490 deg)",
          near(vals[0], 1.873526, 1e-5) and near(vals[1], 2.4675, 1e-5) and near(vals[2], 36.9449, 1e-5), str(vals))
    n = gas.normal_shock(1.3)
    vals = [float(x) for x in (n.values() if isinstance(n, dict) else n)]
    check("G1 normal shock, Mach 1.3 (NPARC: pressure 1.8050, Mach 0.7860)",
          any(near(v, 1.8050, 1e-4) for v in vals) and any(near(v, 0.7860, 1e-4) for v in vals), str(vals))
    ps = {1.5: 1.1949823, 1.75: 1.2406790, 2.0: 1.2924832, 2.5: 1.4118223, 3.0: 1.5510936, 3.5: 1.7101605, 4.0: 1.8892065}
    ms = {1.5: 1.3748579, 1.75: 1.6064462, 2.0: 1.8340453, 2.5: 2.2788768, 3.0: 2.7101402, 3.5: 3.1275136, 4.0: 3.5305680}
    worst = 0.0
    for m in ps:
        got = [float(x) for x in gas.cone_shock(m, 10.0)]
        worst = max(worst, min(abs(g / ps[m] - 1) for g in got), min(abs(g / ms[m] - 1) for g in got))
    check("G1 cone of 10 degrees, Mach 1.5 to 4 (NASA SP-3004)", worst < 1e-4, f"largest difference {worst * 100:.4f} %")
    f = gas.flat_plate_laminar
    try:
        law = lambda t: t ** 1.5 * (1 + 0.505) / (t + 0.505)       # noqa: E731
        got = {m: f(m, 0.75, 1.4, law)["cf_sqrt_re"] for m in (0.0, 2.0, 4.0, 6.0, 8.0, 12.0)}
        rec = (f(2.0, 0.75, 1.4, law)["taw"] - 1) / (0.2 * 4)
    except TypeError:
        got, rec = {}, 0.0                     # (until 2026-12-25 the solution could not be held against a published one)
    ref = {0.0: 0.664, 2.0: 0.637, 4.0: 0.575, 6.0: 0.516, 8.0: 0.465, 12.0: 0.397}
    off = max((abs(got[m] - ref[m]) for m in got), default=9.9)
    check("G1 laminar plate against van Driest, Mach 0 to 12", off <= 0.005 and near(rec, math.sqrt(0.75), 0.005),
          f"largest difference {off:.4f} of 0.4 to 0.66; recovery factor {rec:.4f} (square root of Pr {math.sqrt(0.75):.4f})")
    if not hasattr(gas, "plate_friction"):
        check("G1 friction of a plate with the pressure its own layer makes", False, "not in this version")
        return
    # The displacement thickness has a closed form for Pr = 1 and mu ~ T (Crocco): 1.7208 Tw/Te + 0.6641 (g - 1)/2 M^2
    d0, d3 = f(0.0)["d_star"], f(3.0, 1.0, 1.4, lambda t: t)["d_star"]
    check("G1 displacement thickness (Blasius; Crocco at Mach 3)", near(d0, 1.7208, 2e-4) and near(d3, 1.7208 * 2.8 + 0.6641 * 1.8, 2e-4),
          f"{d0:.4f} (1.7208), {d3:.4f} ({1.7208 * 2.8 + 0.6641 * 1.8:.4f})")
    # The same friction from the balance of momentum in the layer: d(theta)/dx is unchanged to first order, so the pressure
    # gradient -dp/dx times the displacement thickness is what the friction gains; dp/dx here by differences
    sol, re = f(2.0), np.array([7425.0, 7425.0 * 1.0001])
    cf, p = gas.plate_friction(2.0, re, sol=sol)
    dp = (p[1] - p[0]) / (re[1] - re[0])                              # d(p / p_inf) / d(Re_x)
    gain = -dp * sol["d_star"] * math.sqrt(re[0]) / (0.5 * 1.4 * 4.0)      # delta* in the same units as x
    check("G1 friction of a plate with the pressure its own layer makes (Maslen, NACA TN 2818, eq. (4))",
          near(cf[0], sol["cf_sqrt_re"] / math.sqrt(re[0]) + gain, 2e-4), f"C_f {cf[0]:.6f}, thin-layer theory "
          f"{sol['cf_sqrt_re'] / math.sqrt(re[0]):.6f}, from the momentum balance {sol['cf_sqrt_re'] / math.sqrt(re[0]) + gain:.6f}")


# ------------------------------------------------------------------------------------------------ settled or not
def solver_log(n, friction, pressure=4.8e-3):
    """What rhoCentralFoam's function objects print in n iterations. friction(i): viscous force in N."""
    yield "##STEP solve"
    for i in range(1, n + 1):
        yield f"Time = {i}"
        yield "    areaAverage(bc0) of p = 101325"
        yield "    areaAverage(bc1) of p = 102400"
        yield "    sum(bc0) of phi = -0.02"
        yield "    sum(bc1) of phi = 0.02"
        yield "    Sum of forces"
        v = friction(i)
        yield f"        Total    : ({v:.9g} {pressure:.9g} 0)"
        yield f"        Pressure : (0 {pressure:.9g} 0)"
        yield f"        Viscous  : ({v:.9g} 0 0)"
        yield "    Sum of moments"
    yield "##DONE"


def run_log(viscous, friction, n=6000):
    d = fresh("monitor")
    os.makedirs(os.path.join(d, "case"))
    with open(os.path.join(d, "case", "gas_run.json"), "w") as fh:
        fh.write('{"app": "rhoCentralFoam", "min_iter": 200, "viscous": %s}' % ("true" if viscous else "false"))
    inst = {"native": True, "esi": "x", "distro": "", "version": "v2412"}
    said = {}
    esi, foam.esi_env = foam.esi_env, lambda i: "x"
    try:
        job = foam.Job(inst, d, 1, n, on_done=lambda ok, msg: said.update(ok=ok, msg=msg))
    finally:
        foam.esi_env = esi
    stop = []
    job._request_stop = lambda: stop.append(job.steps)
    job._native_lines = lambda: solver_log(n, friction)
    job._run()
    return (stop[0] if stop else None), said.get("msg", ""), os.path.exists(os.path.join(d, foam.UNSETTLED))


def G2():
    # the friction the Mach 2 plate had (1.519e-4 N at 8269 iterations, still falling), beside a pressure force of 4.8e-3 N
    falling = lambda i: 1.45e-4 * (1 + 0.6 * math.exp(-i / 2500.0))      # noqa: E731
    at, msg, note = run_log(True, falling)
    check("G2 friction still falling: the run goes on", at is None, f"stopped at {at}")
    check("G2 ... and its end is reported as not settled", note and "NOT SETTLED" in msg, msg[:160])
    at, msg, note = run_log(True, lambda i: 1.45e-4)
    check("G2 a steady friction lets the run stop", at is not None and not note, f"stopped at {at}")


# ------------------------------------------------------------------------------------------------ the second solver
def duct_study(viscous=False, out="outlet_supersonic", back=0.0):
    st = model.Study(name="duct", type="internal")
    st.gas = model.GasSettings(enabled=True, viscous=viscous)
    st.solve.max_iterations = 8000
    st.boundaries = [model.Boundary("inlet_total", [1], 300000.0, "Inlet"), model.Boundary(out, [2], back, "Exit")]
    return st


NAMES = [f"Avg_{q}(bc{i})" for i in (0, 1) for q in ("Press", "Massflow", "Mach", "Temp", "TotalPress")] + [
    "CFx", "CFy", "CFz", "RefForce", "CD", "rms[Rho]"]


def su2_run(name, n, row, limit=4000, solver="EULER", target=-9.0, faces=((7e-4, -1.0), (5e-4, 1.0))):
    """A folder as SU2 leaves it. row(i): {column: value} on top of a settled nozzle."""
    d = fresh(name)
    with open(os.path.join(d, "su2.cfg"), "w") as fh:
        fh.write(f"SOLVER= {solver}\nITER= {limit}\nCONV_RESIDUAL_MINVAL= {target}\nMACH_NUMBER= 0.3\n")
    if solver != "EULER":                      # (with friction SU2 writes its walls every eighth of the run)
        for it in (limit * 7 // 8, limit - 1):
            wall_file(os.path.join(d, f"surface_flow_{it:05d}.vtu"), 0.003)
    base = dict(zip(NAMES, (285200.0, 0.2234, 0.268, 284.0, 299960.0, 38360.0, -0.2234, 2.003, 160.0, 299380.0,
                            0.0110, 0.0, 0.0, 6383.0, 0.0110, -8.04)))
    with open(os.path.join(d, "history.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([f'"{c}"' for c in NAMES])
        for i in range(n):
            w.writerow([dict(base, **row(i)).get(c) for c in NAMES])
    import json
    with open(os.path.join(d, "openings.json"), "w") as fh:
        json.dump({f"bc{i}": {"area_m2": a, "out_m2": [a * s, 0.0, 0.0]} for i, (a, s) in enumerate(faces)}, fh)
    return d


class Res:
    """OpenFOAM's side of the same nozzle."""
    unsettled, patches, workdir, rho = "", {}, None, 1.225

    def __init__(self, study, **change):
        self.study, self.gas = study, gas.state(study)
        self.v = dict(p0=285200.0, p1=38360.0, q=0.2234, m0=0.268, m1=2.003, t0=284.0, t1=160.0, pt0=299960.0, pt1=299380.0,
                      force=np.array([0.0110 * 6383.0 + 101325.0 * 2e-4, 0.0, 0.0]), friction=np.array([0.003 * 6383.0 * 1e-4, 0.0, 0.0]),      # (as wall_file(.., 0.003))
                      drag=28.0, lift=0.0, front=22.0)
        self.v.update(change)

    def patch_pressure(self, patch):
        return self.v["p" + patch[-1]]

    def patch_area(self, patch):
        return (7e-4, 5e-4)[int(patch[-1])]

    def flow_rate(self, patch):
        return self.v["q"] * (-1 if patch == "bc0" else 1)

    def patch_average(self, patch, key):
        return self.v[{"Ma": "m", "T": "t", "p_total": "pt", "p": "p"}[key] + patch[-1]]

    def forces(self, walls="forces_walls"):
        if walls != "forces_walls":
            return None
        if self.study.type == "external":
            f = np.array([self.v["drag"], 0.0, self.v["lift"]])
            return {"total": f, "pressure": f, "viscous": 0 * f}
        return {"total": self.v["force"], "pressure": self.v["force"], "viscous": self.v["friction"]}

    def drag_split(self):
        return (self.v["front"], self.v["drag"] - self.v["front"]) if self.study.type == "external" else None

    def goal_table(self, plan=None):
        if self.study.type == "external":
            q = 0.5 * self.gas["rho"] * self.study.external.speed ** 2 * plan["Aref_mm2"] * 1e-6
            return [("Drag force", self.v["drag"], "N"), ("Drag coefficient Cd (frontal area)", self.v["drag"] / q, ""),
                    ("Lift force", self.v["lift"], "N")]
        return [("Pressure drop (inlets - outlets, static)", self.v["p0"] - self.v["p1"], "Pa")]


def verdict(st, d, plan=None, **change):
    from solverstudio.modules.cfd import crosscheck
    status, rows, worst = crosscheck.compare(st, Res(st, **change), d, plan or {})
    return status, {r[0]: r for r in rows}, worst


def G3():
    from solverstudio.modules.cfd import crosscheck
    st = duct_study()
    d = su2_run("settled", 4000, lambda i: {})
    s, rows, _w = verdict(st, d)
    check("G3 results that stand still at the iteration limit: compared", s == "verified", s)
    d = su2_run("moving", 4000, lambda i: {"Avg_Massflow(bc0)": 0.2234 * (1 + 0.1 * math.exp(-i / 2000.0)) / (1 + 0.1 * math.exp(-2))})
    s, _r, _w = verdict(st, d)
    check("G3 a mass flow that still falls: agreement does not count", s == "unconverged", s)
    try:
        why = crosscheck.unfinished(Res(st), d)
    except Exception as e:  # noqa: BLE001
        why = f"{type(e).__name__}: {e}"
    check("G3 ... and the reason names the result and what to do", "mass flow" in why and "Maximum iterations" in why, why[:220])
    d = su2_run("moving_np", 4000, lambda i: {"CFx": 0.0110 * (1 + 2e-3 * math.sin(i / 3.0))}, solver="NAVIER_STOKES", target=-30.0)
    s, _r, _w = verdict(duct_study(viscous=True), d)
    check("G3 a run with friction is looked at too (its residual target is out of reach on purpose)", s != "verified", s)
    d = su2_run("steady_np", 4000, lambda i: {}, solver="NAVIER_STOKES", target=-30.0)
    st = duct_study(viscous=True)
    why = crosscheck.unfinished(Res(st), d) if hasattr(crosscheck, "unfinished") else "?"
    check("G3 ... and one that stands still has nothing against it", why == "", why[:200] or "(nothing)")
    for p in [f for f in os.listdir(d) if f.startswith("surface_flow")]:
        os.remove(os.path.join(d, p))
    why = crosscheck.unfinished(Res(st), d) if hasattr(crosscheck, "unfinished") else ""
    check("G3 ... but not without its friction", "friction" in why, why[:200] or "(nothing)")


def wall_file(path, cf):
    """A flat wall of 10 x 10 mm with an even skin-friction coefficient along x, as SU2 writes its walls."""
    import pyvista as pv
    m = pv.Plane(center=(0.005, 0.005, 0.0), direction=(0, 0, 1), i_size=0.01, j_size=0.01, i_resolution=4, j_resolution=4)
    m = m.triangulate()
    m.point_data["Skin_Friction_Coefficient"] = np.tile([cf, 0.0, 0.0], (m.n_points, 1))
    m.cast_to_unstructured_grid().save(path)


def G4():
    from solverstudio.modules.cfd import crosscheck
    st = duct_study(viscous=True)
    for name, cfs, want in (("friction_falls", (0.0040, 0.0034, 0.0030), False), ("friction_stands", (0.0040, 0.0030, 0.0030), True)):
        d = su2_run(name, 4000, lambda i: {}, solver="NAVIER_STOKES", target=-30.0)
        for it, cf in zip((3000, 3500, 3999), cfs):              # (the last two replace those of su2_run)
            wall_file(os.path.join(d, f"surface_flow_{it:05d}.vtu"), cf)
        shutil.copy(os.path.join(d, "surface_flow_03999.vtu"), os.path.join(d, "surface_flow.vtu"))
        r = Res(st)
        from solverstudio.modules.cfd import su2
        f = su2.friction_force(d, st)
        r.v["friction"] = f if f is not None else np.zeros(3)
        why = crosscheck.unfinished(r, d)
        check(f"G4 {name.replace('_', ' ')}: {'nothing to say' if want else 'said'}", (why == "") == want, why[:200] or "(nothing)")


def G5():
    st = duct_study()
    d = su2_run("compare", 4000, lambda i: {})
    for what, change in (("outlet pressure 20 % apart", dict(p1=46000.0)), ("force on the walls 20 % apart", dict(force=np.array([108.0, 0, 0]))),
                         ("force on the walls turned by 20 degrees", dict(force=90.5 * np.array([0.94, 0.342, 0.0]))),
                         ("outlet temperature 10 % apart", dict(t1=176.0)), ("total pressure behind a shock 15 % apart", dict(pt1=255000.0))):
        s, _r, w = verdict(st, d, **change)
        check(f"G5 {what}: not verified", s == "disagree", f"{s}, {w * 100:.1f} %")
    d = su2_run("nan", 4000, lambda i: {"Avg_Press(bc1)": float("nan")})
    s, _r, _w = verdict(st, d)
    check("G5 no number from SU2 is no agreement", s != "verified", s)
    # what the user typed proves nothing: a given outlet pressure is shown, not counted
    st2 = duct_study(out="outlet_pressure", back=250000.0)
    d = su2_run("given", 4000, lambda i: {"Avg_Press(bc1)": 250000.0, "Avg_Mach(bc1)": 0.5})
    s, rows, _w = verdict(st2, d, p1=250000.0, m1=0.5)
    r = rows.get("Outlet pressure (Pa abs)")
    check("G5 a pressure given in both is shown without a difference", bool(r) and r[3] is None and r[1] == r[2], str(r))
    # around a part: the lift, and the drag's two halves
    e = model.Study(name="body", type="external")
    e.gas = model.GasSettings(enabled=True)
    e.external.speed, e.external.direction = 680.0, [1.0, 0.0, 0.0]
    q = 0.5 * gas.state(e)["rho"] * 680.0 ** 2 * 3e-4
    d = su2_run("lift", 16000, lambda i: {"CFx": 28.0 / q, "CFz": 6.0 / q, "RefForce": q, "CD": 28.0 / q}, limit=4000)
    s, _r, _w = verdict(e, d, plan={"Aref_mm2": 300.0}, lift=1.0)
    check("G5 a lift of 1 N against 6 N beside 28 N drag: not verified", s == "disagree", s)
    s, _r, _w = verdict(e, d, plan={"Aref_mm2": 300.0}, lift=6.0)
    check("G5 the same lift: verified", s == "verified", s)


# ------------------------------------------------------------------------------------------------ before the run
def box_study(kind="internal", x=40.0, y=10.0, z=10.0, **bc):
    st = model.Study(name="box", type=kind)
    st.geometry = model.Geometry(kind="box", dims={"x": x, "y": y, "z": z})
    st.gas = model.GasSettings(enabled=True)
    st.mesh.cell_size_mm = 1.0
    wd = os.path.join(OUT, "box")
    os.makedirs(wd, exist_ok=True)
    t = pipeline.tessellate(st, wd)
    lo, hi = t.nodes.min(0), t.nodes.max(0)
    mid = 0.5 * (lo + hi)
    st._in = t.find_face([lo[0], mid[1], mid[2]])
    st._out = t.find_face([hi[0], mid[1], mid[2]])
    st._sides = [t.find_face([mid[0], mid[1], v]) for v in (lo[2], hi[2])]
    return st, t


def refused(st, t):
    """The words of the refusal, '' when the case is written."""
    d = fresh("write")
    try:
        case.write_case(st, t, os.path.join(d, "case"), 1)
        return ""
    except case.CaseError as e:
        return str(e)


def G6():
    B = model.Boundary
    st, t = box_study()
    a = gas.state(st)["a"]
    good = [B("inlet_total", [st._in], 300000.0, "Inlet"), B("outlet_pressure", [st._out], 101325.0, "Outlet")]

    def says(name, words, boundaries=None, **g):
        st.boundaries = good if boundaries is None else boundaries
        st.gas = model.GasSettings(enabled=True, **g)
        txt = refused(st, t)
        check(f"G6 {name}", bool(txt) and all(w.lower() in txt.lower() for w in words) if words else not txt, txt[:210] or "(accepted)")
    says("a plain nozzle is accepted", ())
    says("ratio of specific heats 1", ("ratio of specific heats",), gamma=1.0)
    says("ratio of specific heats 2.5", ("ratio of specific heats",), gamma=2.5)
    says("gas constant 0", ("gas constant",), R=0.0)
    says("temperature -10 K", ("temperature",), temperature=-10.0)
    says("reference pressure 0", ("pressure",), pressure=0.0)
    says("viscosity 0", ("viscosity",), viscous=True, mu=0.0)
    says("Prandtl number 0", ("prandtl",), viscous=True, Pr=0.0)
    says("turbulent gas", ("not available",), viscous=True, turbulence="kOmegaSST")
    says("inlet slower than sound", ("total-pressure inlet",), [B("inlet_velocity", [st._in], 0.9 * a, "Inlet"), good[1]])
    says("a volume flow", ("flow-rate",), [B("inlet_volume_flow", [st._in], 5.0, "Inlet"), good[1]])
    says("a mass flow", ("flow-rate",), [B("inlet_mass_flow", [st._in], 0.1, "Inlet"), good[1]])
    says("no inlet", ("inlet",), [good[1]])
    says("no outlet", ("outlet",), [good[0]])
    says("outlet pressure 0", ("absolute",), [good[0], B("outlet_pressure", [st._out], 0.0, "Outlet")])
    says("total pressure below the outlet pressure", ("not above", "absolute"),
         [B("inlet_total", [st._in], 90000.0, "Inlet"), good[1]])
    e, te = box_study("external", 20.0, 10.0, 10.0)
    for m, words in ((0.5, ("mach 1.1",)), (1.05, ("mach 1.1",)), (1.5, ())):
        e.external.speed = m * a
        txt = refused(e, te)
        check(f"G6 around a part at Mach {m}", bool(txt) and all(w in txt.lower() for w in words) if words else not txt, txt[:210] or "(accepted)")
    e.gas.viscous = True
    txt = refused(e, te)
    check("G6 around a part with friction", "viscous gas" in txt.lower(), txt[:210] or "(accepted)")


def said_before(st, t):
    try:
        return " | ".join(case.plan(st, t).get("cautions") or [])
    except Exception as e:  # noqa: BLE001
        return f"{type(e).__name__}: {e}"


def G7():
    B = model.Boundary
    st, t = box_study()
    st.boundaries = [B("inlet_total", [st._in], 300000.0, "Inlet"), B("outlet_pressure", [st._out], 101325.0, "Outlet")]
    s = said_before(st, t)
    check("G7 a plain nozzle at room temperature: nothing to say", s == "", s[:200] or "(nothing)")
    st.gas.temperature = 1200.0
    s = said_before(st, t)
    check("G7 air of 1200 K", "specific heats" in s and "10 %" in s, s[:260] or "(nothing)")
    st.gas.temperature, st.boundaries[0].value = 288.15, 102000.0
    s = said_before(st, t)
    check("G7 a gas at Mach 0.1", "ordinary flow study" in s, s[:260] or "(nothing)")
    st.boundaries[0].value, st.mesh.cell_size_mm = 300000.0, 4.0
    s = said_before(st, t)
    check("G7 a passage of 10 mm with cells of 4 mm", "narrowest passage" in s, s[:260] or "(nothing)")
    e, te = box_study("external", 100.0, 10.0, 10.0)
    e.external.speed, e.external.upstream, e.external.downstream, e.external.sides = 1.2 * gas.state(e)["a"], 1.0, 2.0, 1.0
    s = said_before(e, te)
    check("G7 Mach 1.2 in the smallest box the window allows: nothing", "Sides" not in s, s[:200] or "(nothing)")
    e.external.speed = 1.1 * gas.state(e)["a"]           # out and back at 65 degrees to the flow: 92 mm, the part is 100 mm long
    s = said_before(e, te)
    check("G7 Mach 1.1 in it: a little wider", "Sides to 1.1 or more" in s, s[:200] or "(nothing)")
    from flowstudio import gas_notes
    pl = case.plan(e, te)
    pl["domain"] = (np.asarray(pl["bbox"][0]) - 20.0, np.asarray(pl["bbox"][1]) + 20.0)
    s = " ".join(gas_notes.cautions(e, pl))
    check("G7 ... in one that is too narrow", "Sides" in s, s[:260] or "(nothing)")


# ------------------------------------------------------------------------------------------------ after the run
def put(d, obj, file, *rows):
    p = os.path.join(d, "postProcessing", obj, "0")
    os.makedirs(p, exist_ok=True)
    with open(os.path.join(p, file), "w") as fh:
        fh.write("# Time\tvalues\n" + "".join(r + "\n" for r in rows))


def finished(name, p, t, u, flow=0.2):
    """The files of a finished duct run: state at the outlet (pressure, temperature, speed), mass flow."""
    d = fresh(name)
    put(d, "avg_bc0", "surfaceFieldValue.dat", "100\t285200\t284\t(90 0 0)")
    put(d, "avg_bc1", "surfaceFieldValue.dat", f"100\t{p}\t{t}\t({u} 0 0)")
    for i, q in ((0, -flow), (1, flow)):
        put(d, f"flow_bc{i}", "surfaceFieldValue.dat", f"100\t{q}")
        put(d, f"balance_abs_bc{i}", "surfaceFieldValue.dat", f"100\t{abs(q)}")
        put(d, f"balance_mom_bc{i}", "surfaceFieldValue.dat", f"100\t({q * 100} 0 0)")
    return d


def said_after(st, d):
    try:
        from flowstudio import checks
        return " | ".join(checks.run_notes(st, {"volume_mm3": 0.0}, d))
    except Exception as e:  # noqa: BLE001
        return f"{type(e).__name__}: {e}"


def G8():
    st = duct_study()
    s = said_after(st, finished("fast", 38360.0, 160.0, 508.0))
    check("G8 a nozzle that runs as it should: nothing to say", s == "", s[:200] or "(nothing)")
    s = said_after(st, finished("slow_out", 150000.0, 270.0, 150.0))
    check("G8 a 'supersonic' outlet the gas leaves at Mach 0.46", "slower than sound" in s and "Exit" in s, s[:260] or "(nothing)")
    st = duct_study(out="outlet_pressure", back=101325.0)
    s = said_after(st, finished("free_jet", 38360.0, 160.0, 508.0))
    check("G8 an outlet pressure the jet does not feel", "cannot act" in s and "38,360" in s, s[:260] or "(nothing)")
    # NASA TP-1207, eq. (9): no separation above p_t/p_a = 1 + 0.39 p_t/p_e = 4.05 here; it is 2.96
    check("G8 ... and that the jet would leave the wall (NASA TP-1207)", "comes off" in s, s[-230:])
    st = duct_study(out="outlet_pressure", back=60000.0)
    s = said_after(st, finished("free_jet2", 38360.0, 160.0, 508.0))
    check("G8 ... not where the outside pressure is low enough (p_t/p_a = 5)", "cannot act" in s and "comes off" not in s, s[-230:] or "(nothing)")
    st.boundaries[0] = model.Boundary("inlet_velocity", [1], 680.0, "Intake")
    d = finished("unstarted", 90000.0, 280.0, 200.0)
    put(d, "behind_bc0", "p", "100\t101325\t450000")
    put(d, "behind_bc0", "T", "100\t288\t480")
    put(d, "behind_bc0", "U", "100\t(680 0 0)\t(250 0 0)")
    s = said_after(st, d)
    check("G8 a shock standing in the inlet", "Intake" in s and "cannot swallow" in s, s[:300] or "(nothing)")
    d = finished("cold", 3000.0, 60.0, 700.0)
    put(d, "limits", "fieldMinMax.dat", "100\tp\t900\t(0 0 0)\t300000\t(1 0 0)", "100\tT\t41.5\t(0 0 0)\t288\t(1 0 0)")
    s = said_after(duct_study(), d)
    check("G8 air of 42 K", "liquid" in s, s[:260] or "(nothing)")
    st = duct_study(out="outlet_pressure", back=101325.0)
    s = said_after(st, finished("backwards", 101325.0, 288.0, 100.0, flow=-0.05))
    check("G8 gas that flows in through the outlet", "IN through 'Exit'" in s, s[:260] or "(nothing)")


def cone_mesh():
    """A 10 degree cone, 30 mm long, flat base, in m, faces turned out of the fluid (into the part) like OpenFOAM's."""
    import pyvista as pv
    r, n = 0.030 * math.tan(math.radians(10)), 360                    # (VTK makes 512 sides at most, whatever it is asked for)
    m = pv.Cone(center=(0.015, 0, 0), direction=(-1, 0, 0), height=0.030, radius=r, resolution=n).triangulate()
    return m, r * math.sin(2 * math.pi / n) / (2 * math.pi / n) * r * math.pi


def G9():
    m, area = cone_mesh()
    x = np.asarray(m.cell_centers().points)[:, 0]
    back = x > 0.030 - 1e-9
    m.cell_data["p"] = np.where(back, 40000.0, 1.2925 * 101325.0)
    try:
        front, rear, most = gas.part_drag([m], [1.0, 0.0, 0.0], 101325.0)
    except AttributeError:
        front = rear = most = float("nan")
    check("G9 a cone's front and base", near(front, 0.2925 * 101325 * area, 1e-6) and near(rear, (101325 - 40000) * area, 1e-6),
          f"front {front:.4f} N, behind {rear:.4f} N (base {area * 1e6:.2f} mm2)")
    check("G9 the most the base can pull: a vacuum", near(most, 101325 * area, 1e-6), f"{most:.4f} N")
    e = model.Study(name="cone", type="external")
    e.gas = model.GasSettings(enabled=True)
    e.external.speed, e.external.direction = 680.0, [1.0, 0.0, 0.0]
    d = fresh("cone_run")
    os.makedirs(os.path.join(d, "VTK", "body"))
    m.save(os.path.join(d, "VTK", "body", "body_100.vtk"))
    s = said_after(e, d)
    check("G9 the note under the results", "not reliable" in s and f"{front + most:.3g} N" in s, s[:420] or "(nothing)")


def G10():
    B = model.Boundary
    st, t = box_study()
    st.boundaries = [B("inlet_total", [st._in], 300000.0, "Inlet"), B("outlet_pressure", [st._out], 101325.0, "Outlet"),
                     B("slip_wall", st._sides, 0.0, "Cut")]
    d = fresh("quarter")
    case.write_case(st, t, os.path.join(d, "case"), 1)
    txt = open(os.path.join(d, "case", "esi_case", "system", "controlDict"), encoding="ascii").read()
    walls = txt.split("forces_walls")[1].split("patches")[1].split(";")[0]
    check("G10 the cut planes are not among the walls whose force is shown", "bc2" not in walls and "walls" in walls, walls.strip())


def G11():
    B = model.Boundary
    st, t = box_study()
    st.boundaries = [B("inlet_total", [st._in], 300000.0, "Inlet"), B("outlet_pressure", [st._out], 101325.0, "Outlet")]
    st.solve.max_iterations = 24000
    d = fresh("outlet")
    pl = case.write_case(st, t, os.path.join(d, "case"), 1)
    txt = open(os.path.join(d, "case", "esi_case", "0", "p"), encoding="ascii").read().split("bc1")[1].split("bc")[0]
    check("G11 the outlet pressure is not forced on a supersonic jet", "fixedValue" not in txt, " ".join(txt.split())[:200])
    from solverstudio.modules.cfd import su2
    w = fresh("outlet_su2")
    su2.write_cfg(st, pl, w, surf=t)
    n = [int(ln.split("=")[1]) for ln in open(os.path.join(w, "su2.cfg")) if ln.startswith("ITER=")][0]
    check("G11 SU2 gets more iterations when the user raises them", n > 4000, f"{n} at 'Maximum iterations' {st.solve.max_iterations}")
    # A small part has small cells, and little gas goes through each of them: a fixed residual counts as reached before the
    # flow has come to rest. The stop must be at least a hundred-thousandth of the flow through one cell, at every cell size.
    worst = 0.0
    for size in (1.0, 0.1, 0.02):
        st.mesh.cell_size_mm = size
        pl = case.plan(st, t)
        su2.write_cfg(st, pl, w, surf=t)
        stop = [float(ln.split("=")[1]) for ln in open(os.path.join(w, "su2.cfg")) if ln.startswith("CONV_RESIDUAL_MINVAL=")][0]
        s = gas.state(st)
        flow = 300000.0 / (s["R"] * s["T"]) * s["a"] * (su2.crosscheck_size(st, pl) * 1e-3) ** 2
        worst = max(worst, 10.0 ** stop / flow)
    check("G11 SU2 does not stop early in small cells", worst < 1e-5, f"stops at {worst:.1e} of the flow through one cell at most")


def G12():
    from flowstudio import foam, results

    def run(outlet, n=8000):
        m = foam.GoalMonitor(1e-3)
        m.min_iter = 200
        for i in range(1, n + 1):
            m.add(i, {"p:in": 101325.0, "p:out": outlet(i), "q:out": 0.5, "F": 60.0})
            if i % 50 == 0:
                s = m.swing(i)
                if s is not None:
                    return i, s
        return n, None
    at, s = run(lambda i: 160000 + 600 * math.sin(i / 9))
    check("G12 a swing of 2 % around a steady average", at == 4000 and near(s, 1200 / 58675, 0.01), f"{s} at {at}")
    for name, f in (("drifts", lambda i: 160000 + 600 * math.sin(i / 9) + 0.6 * i),
                    ("swings slowly", lambda i: 160000 + 600 * math.sin(i / 477)),
                    ("swings by 12 %", lambda i: 160000 + 3600 * math.sin(i / 9)),
                    ("still comes closer", lambda i: 160000 - 20000 * math.exp(-i / 2500) + 300 * math.sin(i / 9))):
        at, s = run(f)
        check(f"G12 one that {name}: no average", s is None, f"{s} at {at}")

    w = fresh("averages")
    case_dir = os.path.join(w, "native", "esi")
    for swing in (0.02, None):
        shutil.rmtree(case_dir, ignore_errors=True)
        os.makedirs(os.path.join(case_dir, "4000"))
        for name, v in (("p", 1), ("pMean", 2), ("U", 3), ("UMean", 4)):
            with open(os.path.join(case_dir, "4000", name), "w", newline="\n") as fh:
                fh.write(f"FoamFile\n{{\n    class       volField;\n    object      {name};\n}}\ninternalField uniform {v};\n")
        j = foam.Job.__new__(foam.Job)
        j.native, j.gas, j.swing, j.stopped_on_goals = True, {"app": "rhoCentralFoam"}, swing, swing is None
        j._averages(case_dir)
        got = {n: open(os.path.join(case_dir, "4000", n)).read() for n in sorted(os.listdir(os.path.join(case_dir, "4000")))}
        want = "2" if swing else "1"
        check(f"G12 fields {'averaged' if swing else 'as they are'}", sorted(got) == ["U", "p"] and f"uniform {want};" in got["p"]
              and "object      p;" in got["p"] and "object      U;" in got["U"], str({k: v[-20:] for k, v in got.items()}))

    put(w, "flow_bc1", "surfaceFieldValue.dat", *[f"{i}\t{5.0 + (-1) ** i}" for i in range(1, 1001)])
    r_ = results.Results.__new__(results.Results)
    r_.workdir = w
    alone = r_.flow_rate("bc1")
    with open(os.path.join(w, foam.AVERAGED), "w") as fh:
        fh.write('{"iterations": 500, "swing": 0.02}')
    check("G12 numbers from the histories are averages too", near(alone, 6.0, 1e-9) and near(r_.flow_rate("bc1"), 5.0, 1e-9),
          f"{alone} -> {r_.flow_rate('bc1')}")
    from flowstudio import gas_notes
    said = " ".join(gas_notes.run_notes(duct_study(), None, w))
    check("G12 the window says so", "swing by up to 2 %" in said and "last 500 iterations" in said, said[:300])


ALL = [G1, G2, G3, G4, G5, G6, G7, G8, G9, G10, G11, G12]
if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    want = [a.upper() for a in sys.argv[1:]]
    for f in ALL:
        if want and f.__name__ not in want:
            continue
        print(f.__name__, flush=True)
        try:
            f()
        except Exception as e:  # noqa: BLE001 - one broken check does not hide the others
            check(f"{f.__name__} runs", False, f"{type(e).__name__}: {e}")
    print("RESULT:", "PASS" if not bad else "FAIL: " + "; ".join(bad), flush=True)
    sys.stdout.flush()
    os._exit(0 if not bad else 1)          # (pyvista's objects are not torn down: VTK's exit can hang)
