"""Compressible gas against exact and published answers, both solvers one by one, on two or three meshes.

Every case goes the window's own way: study, OpenFOAM's mesh and run, results, SU2's own mesh and run, verdict. What is held
against the reference are the numbers the window shows (the table of the second solver's check), and averages of the field.

  ramp    Mach 2.5 over a 15 degree ramp and round its shoulder: a flat shock, then an expansion fan. Cells of 3, 2.1 and 1.5 mm.
          Behind the shock and behind the fan: pressure, temperature, density, Mach number, total pressure; at the outlet the same
          as averages; mass flow; force on the walls with its direction; mean error of the pressure in the whole field.
  gases   the same ramp with helium (ratio of specific heats 5/3, R 2077.1, 600 K, 10 kPa, Mach 3) and with a heavy gas (1.3, 188.9,
          500 K, 1 MPa, Mach 2.5): the gas properties, the pressure and the temperature of the study reach both solvers.
  steps   OpenFOAM's time step (Courant number 0.3, 0.15 and 0.1) must not change the answer; a run cut short must say so.
  nozzle  the converging-diverging nozzle of NASA's validation archive as a quarter model (Ideal walls on the cut planes), reservoir
          100 kPa and 400 K, outlet at 0.89 (slower than sound throughout), 0.75 (a shock in the widening part) and 0.16 of the
          reservoir's pressure (faster than sound): mass flow, position of the shock, state at the outlet, force on the wall.
  cone    a cone of 10 degrees at Mach 2 and Mach 1.5 in the smallest box the window allows: pressure on the cone, drag of the faces
          that meet the flow.
  plate   gas with friction: an insulated plate at Mach 2, smooth (laminar) layer, on the cells and wall layers the window asks for.
          Friction along the plate, wall temperature, wall pressure. Then the same with another viscosity and Prandtl number.

Limits, written down on 2026-12-25 before the first run
  1 %     every number of the ramp, the gases and the nozzle, each solver alone, finest mesh. Reason: a fifth of the 5 % by which the two
          solvers may differ under VERIFIED; the exact solutions leave nothing out (the ramp), or 0.01 % (the curved sonic line of
          this slender nozzle), so all of it is the solver's and the mesh's own error.
  1 mm    position of the shock in the nozzle (1 % of its length; the finest cells are 1 mm).
  5 %     drag of the cone's front: the 5 % the window's verdict allows. One per cent of the pressure on this slender cone is four
          per cent of its drag, because most of that pressure is the free stream's own.
  falling the mean error of the pressure must fall with every refinement, from the coarsest to the finest mesh at least like the
          square root of the cell size. Reason: a shock is smeared over a fixed number of cells, so this error falls with the cell
          size itself; half that rate leaves room for the changing position of the cells.
  0.2 %   steps: every run may stop when its results change by less than 0.1 %, so two runs may be twice that apart.
  5 %     plate: friction on the stretch from 25 to 90 % of its length and on each third of it: the 5 % the window's verdict allows. The
          front is left out because the theory does not hold there, the end because the outlet reaches into it.
  1 %     plate: wall temperature, wall pressure, and the friction force of the window's table against the sum of the friction it
          shows on the wall. The theory itself (first order in M / sqrt(Re)) is good to about 0.2 % of the friction here.
A limit is not changed after a run: what misses it is printed as FAIL and stays.

Sources (opened 2026-12-25)
  oblique shock, normal shock, isentropic flow, Prandtl-Meyer expansion, area ratio: Ames Research Staff, "Equations, Tables, and Charts
    for Compressible Flow", NACA Report 1135, 1953, eqs. (43)-(46) p. 616, (80) p. 618, (93)-(99) p. 619, (128)-(139) p. 621,
    (171c) and (173) p. 626. https://www.nasa.gov/wp-content/uploads/2023/03/equations-tables-charts-compressibleflow-report-1135.pdf
  Mach 2.5 on 15 degrees and the nozzle's shape and pressures: J. W. Slater, NPARC Alliance Validation Archive, NASA Glenn Research
    Center, https://www.grc.nasa.gov/www/wind/valid/wedge/wedge.html and .../valid/cdv/cdv.html
  cone: J. L. Sims, "Tables for Supersonic Flow Around Right Circular Cones at Zero Angle of Attack", NASA SP-3004, 1964, table 2
    p. 7 (surface pressure / free stream: 1.1949823 at Mach 1.5, 1.2924832 at Mach 2). https://ntrs.nasa.gov/citations/19640009035
  plate: the similarity solution for constant viscosity, which tests/check_gas.py holds against E. R. van Driest, NACA TN 2597, 1952,
    fig. 7 (https://ntrs.nasa.gov/citations/19930083425), with the pressure that the layer makes itself: S. H. Maslen, "Second
    Approximation to Laminar Compressible Boundary Layer on Flat Plate in Slip Flow", NACA TN 2818, 1952, eq. (4) p. 6 and the
    table on p. 8 (https://ntrs.nasa.gov/citations/19930083597)
Usage: python tests/bench_gas_ref.py [ramp] [gases] [steps] [nozzle] [cone] [plate]     (without a name: ramp, gases and steps)
Exit code 0 = every line PASS.
"""
import json
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import case, checks, gas, model, pipeline, results  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "bench_gas_ref")
LIMIT, LIMIT_SHOCK, LIMIT_DRAG, ORDER, LIMIT_STEP, LIMIT_FRICTION = 1.0, 1.0, 5.0, 0.5, 0.2, 5.0          # %, mm, %, -, %, %
# cell size (mm) and wall layers of the plates, coarse to fine
PLATE_MESHES = {"plate": ((0.2, 0), (0.1, 0)), "plate_other_gas": ((0.2, 0),)}
PLATE_ITERATIONS = 24000
SOLVERS = ("OpenFOAM", "SU2")
bad = []


def verdict(name, ok, text=""):
    print(f"  {'PASS' if ok else 'FAIL'}  {name}  {text}", flush=True)
    if not ok:
        bad.append(name)
    return ok


# ------------------------------------------------------------------------------------------------ the window's own path
def solve(st, wd, second=True):
    """OpenFOAM, its results, SU2 on its own mesh, the verdict - as main.run_study and _start_crosscheck do it."""
    from solverstudio.modules.cfd import crosscheck, su2
    t0 = time.time()
    tess = pipeline.tessellate(st, wd)
    set_boundaries(st, tess)
    pl, res, job = pipeline.run_blocking(st, wd, tess=tess, log=lambda *_: None)
    if not res.get("ok"):
        raise RuntimeError("OpenFOAM did not finish: " + str(res.get("msg")))
    r = results.Results(wd, st)
    out = dict(study=st, plan=pl, res=r, cells=r.n_cells, steps=job.steps, seconds=time.time() - t0, su2=os.path.join(wd, "su2"),
               goals={"OpenFOAM": crosscheck.of_goals(st, r, pl)}, field={"OpenFOAM": of_field(r)},
               notes=checks.read_notes(wd))
    print(f"    OpenFOAM: cells of {st.mesh.cell_size_mm:g} mm, {r.n_cells:,} cells, {job.steps} iterations, {out['seconds']:.0f} s"
          f"{' - NOT SETTLED' if r.unsettled else ''}", flush=True)
    if not second:
        return out
    sd = os.path.join(wd, "su2")
    surf = pipeline.surface(st, wd, tess)
    su2.crosscheck_mesh(st, pl, sd, os.path.join(wd, "VTK"))
    su2.write_cfg(st, pl, sd, surf=surf)
    t = su2.run(sd, threads=6)
    _h, n = su2.history(sd)
    out["goals"]["SU2"], out["field"]["SU2"] = crosscheck.su2_goals(st, sd, pl), su2_field(st, sd)
    out["verdict"], out["rows"], out["worst"] = crosscheck.compare(st, r, sd, pl)
    out["why"] = crosscheck.unfinished(r, sd)
    print(f"    SU2: {len(out['field']['SU2']['x']):,} cells, {n} iterations, {t:.0f} s; the window says {out['verdict']} (largest "
          f"difference {out['worst'] * 100:.2f} %) {out['why']}", flush=True)
    return out


def set_boundaries(st, tess):
    """st._where: [(condition, value, name, [points on its faces])]."""
    if getattr(st, "_where", None):
        import pyvista as pv
        m = pv.make_tri_mesh(np.asarray(tess.nodes, float), np.asarray(tess.tris)[:, :3])
        # (find_face takes the face with the nearest middle: a point on a large side is nearer to the middle of a small one)
        st.boundaries = [model.Boundary(k, [int(tess.tri_face[m.find_closest_cell(p)]) for p in pts], v, n)
                         for k, v, n, pts in st._where]
        used = [f for b in st.boundaries for f in b.faces]
        if len(used) != len(set(used)):
            raise SystemExit(f"a face has two conditions: {[(b.name, b.faces) for b in st.boundaries]}")


def of_field(r):
    m = r.mesh.compute_cell_sizes(length=False, area=False)
    c, d = np.asarray(m.cell_centers().points), m.cell_data
    return dict(x=c[:, 0], y=c[:, 1], z=c[:, 2], w=np.abs(np.asarray(d["Volume"])), p=np.asarray(d["p"]), T=np.asarray(d["T"]),
                rho=np.asarray(d["rho"]), Ma=np.asarray(d["Ma"]), pt=np.asarray(d["p_total"]))


def su2_field(st, sd):
    import pyvista as pv
    m = pv.read(os.path.join(sd, "flow.vtu")).point_data_to_cell_data()
    m.points = np.asarray(m.points) * 1000.0
    m = m.compute_cell_sizes(length=False, area=False)
    c, d, g = np.asarray(m.cell_centers().points), m.cell_data, st.gas.gamma
    p, ma = np.asarray(d["Pressure"], float), np.asarray(d["Mach"], float)
    return dict(x=c[:, 0], y=c[:, 1], z=c[:, 2], w=np.abs(np.asarray(d["Volume"])), p=p, T=np.asarray(d["Temperature"], float),
                rho=np.asarray(d["Density"], float), Ma=ma, pt=p * (1 + 0.5 * (g - 1) * ma ** 2) ** (g / (g - 1)))


def mean(f, key, sel):
    return float((f[key][sel] * f["w"][sel]).sum() / f["w"][sel].sum())


def off(got, want, scale=0.0):
    """Error in % of the exact value; forces with their direction; a pressure drop against the size the window compares it by."""
    if isinstance(want, np.ndarray):
        return float(np.linalg.norm(np.asarray(got) - want) / np.linalg.norm(want)) * 100
    return (float(got) - want) / max(abs(want), scale) * 100


def judge(title, run, exact, more, limit):
    """Prints value, exact value and error of everything for both solvers. Returns {solver: {name: error in %}}."""
    errs = {}
    for s in SOLVERS:
        if s not in run["goals"]:
            continue
        g, errs[s] = run["goals"][s], {}
        for k, want in exact.items():
            if k not in g:
                errs[s][k] = float("nan")
                continue
            val = getattr(g[k], "vec", None) if isinstance(want, np.ndarray) else g[k]
            errs[s][k] = off(val, want, getattr(g[k], "scale", 0.0)) if val is not None else float("nan")
        for k, (got, want) in more(run["field"][s]).items():
            errs[s][k] = off(got, want)
    print(f"    {title}: error in % of the exact value")
    for k in next(iter(errs.values())):
        want = exact.get(k)
        val = "" if want is None else np.array2string(want, precision=5) if isinstance(want, np.ndarray) else f"{want:.6g}"
        line = "  ".join(f"{s} {errs[s][k]:+7.3f}{' *' if not abs(errs[s][k]) <= limit else '  '}" for s in errs)
        print(f"      {k:44s} {val:>28s}  {line}")
    return errs


def trend(name, hs, errs):
    """errs: mean error of the pressure on meshes hs (coarse to fine)."""
    order = math.log(errs[0] / errs[-1]) / math.log(hs[0] / hs[-1]) if errs[-1] > 0 else 99.0
    ok = all(b < a for a, b in zip(errs, errs[1:])) and order >= ORDER
    return verdict(f"{name}: the mean error of the pressure falls", ok, " -> ".join(f"{e:.3f} %" for e in errs) +
                   f" with cells of {' / '.join(f'{h:g}' for h in hs)} mm, order {order:.2f} (at least {ORDER})")


def finest(name, errs, limit, only=None):
    for s, e in errs.items():
        e = {k: v for k, v in e.items() if only is None or k in only}
        k = max(e, key=lambda q: abs(e[q]) if e[q] == e[q] else 1e99)
        verdict(f"{name}, {s}: every number within {limit:g} %", all(abs(v) <= limit for v in e.values()),
                f"largest: {k} {e[k]:+.3f} %")


def keep(name, data):
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, name + ".json"), "w", encoding="utf-8") as fh:
        json.dump(data, fh, indent=1, default=float)


# ------------------------------------------------------------------------------------------------ exact: shock and fan
def prandtl_meyer(m, g):
    k = math.sqrt((g + 1) / (g - 1))
    b = np.sqrt(np.maximum(np.asarray(m, float) ** 2 - 1, 0))
    return k * np.arctan(b / k) - np.arctan(b)


class Ramp:
    """Uniform stream, shock from the foot of the ramp, fan from its shoulder, uniform stream along the first direction."""
    X0, LR, LX, LY, THETA = 20.0, 40.0, 90.0, 60.0, 15.0                 # mm, degrees

    def __init__(self, st, mach):
        s = gas.state(st)
        self.g, self.m1, self.s = s["gamma"], mach, s
        g, th = self.g, math.radians(self.THETA)
        b, self.m2, pr = gas.oblique_shock(mach, self.THETA, g)
        rr = gas.normal_shock(mach * math.sin(math.radians(b)), g)[2]
        self.beta, self.rise = math.radians(b), self.LR * math.tan(th)
        self.one = dict(p=s["p"], T=s["T"], Ma=mach)
        self.two = dict(p=s["p"] * pr, T=s["T"] * pr / rr, Ma=self.m2)
        self.p02, self.t0 = self.two["p"] / gas.isentropic_p(self.m2, g), s["T"] * (1 + 0.5 * (g - 1) * mach ** 2)
        nu2 = float(prandtl_meyer(self.m2, g))
        m = np.linspace(self.m2, 6.0, 40001)
        turned = prandtl_meyer(m, g) - nu2                                # angle the gas has turned by at Mach m
        self.m3 = float(np.interp(th, turned, m))
        self.fan_m, self.fan_a = m, th - turned + np.arcsin(1 / m)        # direction of the wave that carries Mach m
        self.first, self.last = float(self.fan_a[0]), math.asin(1 / self.m3)
        self.three = self.isentropic(self.m3)

    def isentropic(self, m):
        g = self.g
        t = 1 + 0.5 * (g - 1) * np.asarray(m, float) ** 2
        return dict(p=self.p02 * t ** (-g / (g - 1)), T=self.t0 / t, Ma=m)

    def floor(self, x):
        return np.clip(np.asarray(x, float) - self.X0, 0, self.LR) * math.tan(math.radians(self.THETA))

    def shock(self, x):
        return (np.asarray(x, float) - self.X0) * math.tan(self.beta)

    def fan_end(self, x):
        return self.rise + (np.asarray(x, float) - self.X0 - self.LR) * math.tan(self.last)

    def at(self, x, y):
        x, y = np.broadcast_arrays(np.asarray(x, float), np.asarray(y, float))
        a = np.arctan2(y - self.rise, x - self.X0 - self.LR)
        m = np.interp(-a, -self.fan_a, self.fan_m)                       # (fan_a falls with the Mach number)
        m = np.where(a >= self.first, self.m2, np.where(a <= self.last, self.m3, m))
        ahead = (x < self.X0) | (y > self.shock(x))
        i = self.isentropic(m)
        out = {k: np.where(ahead, self.one[k], i[k]) for k in ("p", "T")}
        out["Ma"] = np.where(ahead, self.m1, m)
        out["pt"] = np.where(ahead, self.one["p"] / gas.isentropic_p(self.m1, self.g), self.p02)
        out["rho"] = out["p"] / (self.s["R"] * out["T"])
        return out

    def rows(self, w):
        """What the window's table must show. w: width of the slab, mm."""
        s, n = self.s, 20000
        y = self.rise + (np.arange(n) + 0.5) / n * (self.LY - self.rise)
        o = {k: float(v.mean()) for k, v in self.at(np.full(n, self.LX), y).items()}
        q = s["rho"] * self.m1 * s["a"] * self.LY * w * 1e-6
        p1, p2, p3 = self.one["p"], self.two["p"], float(self.three["p"])
        down = p1 * self.X0 + p2 * self.LR + p3 * (self.LX - self.X0 - self.LR)
        return {"Pressure drop (Pa)": p1 - o["p"], "Inlet mass flow (kg/s)": q, "Outlet Mach number": o["Ma"],
                "Outlet pressure (Pa abs)": o["p"], "Outlet temperature (K)": o["T"], "Outlet total pressure (Pa abs)": o["pt"],
                "Force on the walls (N)": np.array([p2 * self.rise, p1 * self.LX - down, 0.0]) * w * 1e-6}

    def field(self, f):
        """Averages behind the shock (ahead of the fan) and behind the fan, a few mm away from the waves and the wall."""
        x, y = f["x"], f["y"]
        A = (x > 45) & (x < 60) & (y > self.floor(x) + 3) & (y < self.shock(x) - 6)
        B = (x > 72) & (x < 88) & (y > self.rise + 2) & (y < self.fan_end(x) - 3)
        out = {}
        for name, sel, st in (("behind the shock", A, self.two), ("behind the fan", B, self.three)):
            st = dict(st, rho=st["p"] / (self.s["R"] * st["T"]), pt=self.p02)
            for k, lab in (("p", "pressure"), ("T", "temperature"), ("rho", "density"), ("Ma", "Mach number"), ("pt", "total pressure")):
                out[f"{lab} {name}"] = (mean(f, k, sel), float(st[k]))
        return out

    def error(self, f):
        """Mean error of the pressure in the whole field, % of its mean."""
        e = self.at(f["x"], f["y"])["p"]
        return float((np.abs(f["p"] - e) * f["w"]).sum() / (e * f["w"]).sum()) * 100


def ramp_step(path, w):
    import gmsh
    rise = Ramp.LR * math.tan(math.radians(Ramp.THETA))
    pts = [(0, 0), (Ramp.X0, 0), (Ramp.X0 + Ramp.LR, rise), (Ramp.LX, rise), (Ramp.LX, Ramp.LY), (0, Ramp.LY)]
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    ps = [occ.addPoint(x, y, 0) for x, y in pts]
    s = occ.addPlaneSurface([occ.addCurveLoop([occ.addLine(ps[i], ps[(i + 1) % len(ps)]) for i in range(len(ps))])])
    occ.extrude([(2, s)], 0, 0, w)
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def ramp_study(tag, h, mach, **g):
    """A slab two and a half cells thick between two Ideal walls: the flow is plane, the mesher and the solvers are not."""
    wd, w = os.path.join(OUT, tag), 2.5 * h
    os.makedirs(wd, exist_ok=True)
    ramp_step(os.path.join(wd, "ramp.step"), w)
    st = model.Study(name=tag, type="internal")
    st.geometry = model.Geometry(kind="file", path=os.path.join(wd, "ramp.step"))
    st.gas = model.GasSettings(enabled=True, **g)
    st.mesh.cell_size_mm = h
    st.solve.max_iterations = gas.ITERATIONS["internal"]
    R = Ramp
    st._where = [("inlet_velocity", mach * gas.state(st)["a"], "Inlet", [[0, 30, w / 2]]),
                 ("outlet_supersonic", 0.0, "Outlet", [[R.LX, 40, w / 2]]),
                 ("slip_wall", 0.0, "Sides", [[10, 40, 0], [10, 40, w]])]
    return st, wd, w


def ramp_series(name, hs, mach, **g):
    errs, runs = {s: [] for s in SOLVERS}, []
    for h in hs:
        st, wd, w = ramp_study(f"{name}_{h:g}", h, mach, **g)
        x = Ramp(st, mach)
        run = solve(st, wd)
        e = judge(f"{name}, cells of {h:g} mm", run, x.rows(w), x.field, LIMIT)
        for s in SOLVERS:
            errs[s].append(x.error(run["field"][s]))
        runs.append(dict(h=h, errors=e, field=[errs[s][-1] for s in SOLVERS], verdict=run["verdict"], worst=run["worst"],
                         cells=run["cells"], steps=run["steps"], notes=run["notes"]))
    keep(name, runs)
    finest(f"{name}, cells of {hs[-1]:g} mm", runs[-1]["errors"], LIMIT)
    for s in SOLVERS:
        trend(f"{name}, {s}", hs, errs[s])
    verdict(f"{name}: the window calls the finest run verified", runs[-1]["verdict"] == "verified", runs[-1]["verdict"])
    verdict(f"{name}: nothing to warn about", not any(r["notes"] for r in runs), " | ".join(sum((r["notes"] for r in runs), []))[:300])


def ramp():
    x = Ramp(ramp_study("probe", 3.0, 2.5)[0], 2.5)
    print(f"  exact: shock at {math.degrees(x.beta):.4f} degrees, pressure x {x.two['p'] / x.one['p']:.6f}, Mach {x.m2:.6f} behind it; behind "
          f"the fan pressure x {float(x.three['p']) / x.one['p']:.6f}, Mach {x.m3:.6f}")
    # NASA's own numbers for this wedge, so that the exact solution above does not rest on this program's formulas alone
    near = [abs(a / b - 1) < 1e-5 for a, b in ((math.degrees(x.beta), 36.94490), (x.two["p"] / x.one["p"], 2.467500), (x.m2, 1.873526),
                                               (x.two["T"] / x.one["T"], 1.321958))]
    verdict("ramp: the exact solution is NASA's", all(near))
    ramp_series("ramp", (3.0, 2.1, 1.5), 2.5)


def gases():
    ramp_series("helium", (3.0, 2.1), 3.0, gamma=5 / 3, R=2077.1, temperature=600.0, pressure=1.0e4)
    ramp_series("heavy_gas", (3.0, 2.1), 2.5, gamma=1.3, R=188.9, temperature=500.0, pressure=1.0e6)


# ------------------------------------------------------------------------------------------------ the time step, a cut run
def steps():
    from solverstudio.modules.cfd import crosscheck
    was, got = gas.MAX_CO, {}
    try:
        for co in (0.3, 0.15, 0.1):
            gas.MAX_CO = co
            st, wd, _w = ramp_study(f"steps_{co:g}", 3.0, 2.5)
            st.solve.max_iterations = int(gas.ITERATIONS["internal"] * was / co)
            got[co] = solve(st, wd, second=False)
    finally:
        gas.MAX_CO = was
    ref = got[0.1]["goals"]["OpenFOAM"]
    for co in (0.3, 0.15):
        d = {k: crosscheck._apart(v, ref[k]) * 100 for k, v in got[co]["goals"]["OpenFOAM"].items()}
        k = max(d, key=d.get)
        verdict(f"steps: Courant number {co:g} and 0.1 give the same answer", d[k] <= LIMIT_STEP, f"largest difference {d[k]:.3f} % ({k}), "
                f"{got[co]['steps']} and {got[0.1]['steps']} iterations")
    keep("steps", {str(co): dict(steps=r["steps"], goals=r["goals"]["OpenFOAM"]) for co, r in got.items()})
    st, wd, _w = ramp_study("cut", 3.0, 2.5)
    st.solve.max_iterations = 150
    r = solve(st, wd)
    verdict("steps: a run cut at 150 iterations is not called verified", bool(r["res"].unsettled) and r["verdict"] != "verified",
            f"{r['verdict']}: {r['why'][:150]}")


# ------------------------------------------------------------------------------------------------ the nozzle of NASA's archive
class Nozzle:
    """One-dimensional flow through A(x) = 1.75 - 0.75 cos((0.2 x - 1) pi) up to the throat at x = 5, 1.25 - 0.25 cos((0.2 x - 1) pi)
    behind it (square inches and inches, 10 long); here 10 mm to the inch, a quarter of the circle."""
    PT, T0, G, RG, L, U = 1.0e5, 400.0, 1.4, 287.05, 100.0, 10.0

    def __init__(self, ratio):
        g, self.ratio, self.xs = self.G, ratio, None
        ae = self.area(self.L) / self.area(self.L / 2)
        sub = gas.mach_from_area(ae, False, g)
        if ratio > gas.isentropic_p(sub, g):                              # slower than sound throughout
            self.me = gas.mach_isentropic(1 / ratio, g)
            self.star = (self.area(self.L) / gas.area_ratio(self.me, g), 0.0)
            self.pt2 = self.PT
        else:
            self.star = (self.area(self.L / 2), 0.0)
            self.me, self.pt2 = gas.mach_from_area(ae, True, g), self.PT
            if ratio > 0.5:                                               # a shock at area a (of the throat's)
                lo, hi = 1.0 + 1e-9, ae
                for _ in range(200):
                    a = 0.5 * (lo + hi)
                    loss = gas.normal_shock(gas.mach_from_area(a, True, g), g)[4]
                    me = gas.mach_from_area(ae * loss, False, g)
                    lo, hi = (a, hi) if loss * gas.isentropic_p(me, g) > ratio else (lo, a)
                self.me, self.pt2 = me, self.PT * loss
                self.xs = self.L / 2 + math.acos((1.25 - a) / 0.25) / math.pi * self.L / 2      # A = 1.25 - 0.25 cos(..)
                self.star = (self.area(self.L / 2), self.area(self.L / 2) / loss)

    def area(self, x):
        """mm2 of the whole circle."""
        c = np.cos((0.2 * np.asarray(x, float) / self.U - 1) * math.pi)
        return np.where(np.asarray(x) < self.L / 2, 1.75 - 0.75 * c, 1.25 - 0.25 * c) * self.U ** 2

    def radius(self, x):
        return np.sqrt(self.area(x) / math.pi)

    def state(self, x):
        """Mach number, pressure and total pressure along the axis."""
        g, m, pt = self.G, [], []
        for v in np.atleast_1d(np.asarray(x, float)):
            behind = self.xs is not None and v > self.xs
            r = max(float(self.area(v)) / float(self.star[1] if behind else self.star[0]), 1.0)
            fast = v > self.L / 2 and not behind and self.ratio < 0.8
            m.append(gas.mach_from_area(r, fast, g) if r > 1 else 1.0)
            pt.append(self.pt2 if behind else self.PT)
        m, pt = np.array(m), np.array(pt)
        return m, pt * np.array([gas.isentropic_p(v, g) for v in m]), pt

    def rows(self):
        g, x = self.G, (np.arange(4000) + 0.5) / 4000 * self.L
        q = gas.choked_mass_flow(self.PT, self.T0, float(self.star[0]) * 1e-6, g, self.RG) / 4
        (m0, me), (p0, pe), _pt = self.state([0.0, self.L])
        _m, p, _pt = self.state(x)
        r, dx = self.radius(x) * 1e-3, self.L / 4000 * 1e-3
        dr = np.gradient(r, dx)
        side = float((p * r * dx).sum())                                  # the quarter wall seen along y, and along z
        return {"Pressure drop (Pa)": p0 - pe, "Inlet mass flow (kg/s)": q, "Outlet Mach number": me, "Outlet pressure (Pa abs)": pe,
                "Outlet temperature (K)": self.T0 / (1 + 0.5 * (g - 1) * me ** 2), "Outlet total pressure (Pa abs)": self.pt2,
                "Force on the walls (N)": np.array([-float((p * 0.5 * math.pi * r * dr * dx).sum()), side, side])}

    def profile(self, f, n=100):
        """(x, mean pressure, mean Mach number) of n slices of the field."""
        k = np.clip((f["x"] / self.L * n).astype(int), 0, n - 1)
        w = np.bincount(k, f["w"], n)
        good = w > 0
        return ((np.arange(n) + 0.5) / n * self.L)[good], *((np.bincount(k, f["w"] * f[q], n)[good] / w[good]) for q in ("p", "Ma"))

    def error(self, f):
        x, p, _m = self.profile(f)
        return float(np.abs(p - self.state(x)[1]).mean() / self.PT) * 100

    def shock(self, f):
        """Where the mean Mach number falls through 1 behind the throat, mm (None: nowhere)."""
        x, _p, m = self.profile(f)
        for i in range(1, len(x)):
            if x[i] > self.L / 2 + 2 and m[i - 1] >= 1 > m[i]:
                return float(x[i - 1] + (x[i] - x[i - 1]) * (m[i - 1] - 1) / (m[i - 1] - m[i]))
        return None


def nozzle_step(path):
    import gmsh
    z = Nozzle(0.16)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    pts = [occ.addPoint(float(x), float(z.radius(x)), 0) for x in np.linspace(0, z.L, 81)]
    a0, a1 = occ.addPoint(0, 0, 0), occ.addPoint(z.L, 0, 0)
    s = occ.addPlaneSurface([occ.addCurveLoop([occ.addLine(a0, pts[0]), occ.addSpline(pts), occ.addLine(pts[-1], a1),
                                               occ.addLine(a1, a0)])])
    occ.revolve([(2, s)], 0, 0, 0, 1, 0, 0, math.pi / 2)
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def nozzle_study(tag, h, ratio):
    wd = os.path.join(OUT, tag)
    os.makedirs(wd, exist_ok=True)
    nozzle_step(os.path.join(wd, "nozzle.step"))
    st = model.Study(name=tag, type="internal")
    st.geometry = model.Geometry(kind="file", path=os.path.join(wd, "nozzle.step"))
    st.gas = model.GasSettings(enabled=True, temperature=Nozzle.T0)
    st.mesh.cell_size_mm = h
    st.solve.max_iterations = 3 * gas.ITERATIONS["internal"]
    st._where = [("inlet_total", Nozzle.PT, "Inlet", [[0, 4, 4]]),
                 ("outlet_supersonic", 0.0, "Outlet", [[Nozzle.L, 3, 3]]) if ratio < 0.5 else
                 ("outlet_pressure", ratio * Nozzle.PT, "Outlet", [[Nozzle.L, 3, 3]]),
                 ("slip_wall", 0.0, "Cut planes", [[50, 2, 0], [50, 0, 2]])]
    return st, wd


def nozzle(hs=(2.0, 1.4, 1.0), ratios=(0.89, 0.75, 0.16)):
    for ratio in ratios:
        z, name = Nozzle(ratio), f"nozzle_{ratio:g}"
        print(f"  {name}: outlet Mach {z.me:.5f}, total pressure behind {z.pt2 / z.PT:.5f}, shock at "
              f"{'none' if z.xs is None else f'{z.xs:.3f} mm'}", flush=True)
        errs, runs = {s: [] for s in SOLVERS}, []
        for h in hs:
            st, wd = nozzle_study(f"{name}_{h:g}", h, ratio)
            run = solve(st, wd)
            e = judge(f"{name}, cells of {h:g} mm", run, z.rows(), lambda f: {}, LIMIT)
            at = {s: z.shock(run["field"][s]) for s in SOLVERS}
            print("      shock on the way out: " + ", ".join(f"{s} {'none' if v is None else f'{v:.2f} mm'}" for s, v in at.items()))
            for s in SOLVERS:
                errs[s].append(z.error(run["field"][s]))
            runs.append(dict(h=h, errors=e, field=[errs[s][-1] for s in SOLVERS], shock=at, verdict=run["verdict"], worst=run["worst"],
                             cells=run["cells"], steps=run["steps"], notes=run["notes"]))
            keep(name, runs)
        finest(f"{name}, cells of {hs[-1]:g} mm", runs[-1]["errors"], LIMIT)
        for s in SOLVERS:
            trend(f"{name}, {s}", hs, errs[s])
            v = runs[-1]["shock"][s]
            if z.xs is None:
                verdict(f"{name}, {s}: no shock", v is None, "" if v is None else f"{v:.2f} mm")
            else:
                verdict(f"{name}, {s}: the shock within {LIMIT_SHOCK:g} mm", v is not None and abs(v - z.xs) <= LIMIT_SHOCK,
                        f"{v} mm, exact {z.xs:.3f} mm")
        verdict(f"{name}: the window calls the finest run verified", runs[-1]["verdict"] == "verified", runs[-1]["verdict"])


# ------------------------------------------------------------------------------------------------ the cone
CONE = {1.5: 1.1949823, 2.0: 1.2924832}                                   # surface pressure / free stream, NASA SP-3004 table 2


def cone_study(tag, h, mach, half=10.0, length=50.0, tip=0.1):
    """The tip is cut off at a radius of 0.1 mm (0.57 mm of the cone): Gmsh cannot fit cells to a point."""
    import gmsh
    wd = os.path.join(OUT, tag)
    os.makedirs(wd, exist_ok=True)
    path, t = os.path.join(wd, "cone.step"), math.tan(math.radians(half))
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.occ.addCone(tip / t, 0, 0, length - tip / t, 0, 0, tip, length * t)
    gmsh.model.occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()
    st = model.Study(name=tag, type="external")
    st.geometry = model.Geometry(kind="file", path=path)
    st.gas = model.GasSettings(enabled=True)
    st.external = model.ExternalFlow(direction=[1, 0, 0], speed=mach * gas.state(st)["a"], upstream=1.0, downstream=2.0, sides=1.0)
    st.mesh.cell_size_mm = h
    st.solve.max_iterations = gas.ITERATIONS["external"]
    return st, wd, length * t


def cone(machs=(2.0, 1.5), hs=(1.2, 0.85, 0.6)):
    from solverstudio.modules.cfd import gas_check
    for mach in machs:
        name, errs, runs = f"cone_{mach:g}", {s: [] for s in SOLVERS}, []
        for h in hs:
            st, wd, rb = cone_study(f"{name}_{h:g}", h, mach)
            want = (CONE[mach] - 1) * st.gas.pressure * math.pi * (rb * 1e-3) ** 2
            run = solve(st, wd)
            front = {s: float(run["goals"][s].get(gas_check.FRONT, float("nan"))) for s in SOLVERS}
            for s in SOLVERS:
                errs[s].append(abs(off(front[s], want)))
            runs.append(dict(h=h, front=front, exact=want, drag={s: float(run["goals"][s]["Drag force (N)"]) for s in SOLVERS},
                             verdict=run["verdict"], worst=run["worst"], cells=run["cells"], steps=run["steps"], notes=run["notes"]))
            keep(name, runs)
            print(f"    drag of the front {want:.4f} N exact, " + ", ".join(f"{s} {v:.4f} N ({off(v, want):+.2f} %)" for s, v in front.items()) +
                  "; whole drag " + ", ".join(f"{s} {v:.3f} N" for s, v in runs[-1]["drag"].items()), flush=True)
        for s in SOLVERS:
            verdict(f"{name}, {s}: drag of the front within {LIMIT_DRAG:g} %", errs[s][-1] <= LIMIT_DRAG, f"{errs[s][-1]:.2f} %")
            verdict(f"{name}, {s}: the error falls with the cells", all(b < a for a, b in zip(errs[s], errs[s][1:])),
                    " -> ".join(f"{e:.2f} %" for e in errs[s]))
        d = list(runs[-1]["drag"].values())
        apart = abs(d[0] - d[1]) / max(d)
        verdict(f"{name}: a drag the solvers do not agree on is not called verified", apart <= 0.05 or runs[-1]["verdict"] != "verified",
                f"{apart * 100:.1f} % apart, the window says {runs[-1]['verdict']}")
        verdict(f"{name}: the window warns about the drag of the wake", any("not reliable" in n for n in runs[-1]["notes"]),
                " | ".join(runs[-1]["notes"])[:200])


# ------------------------------------------------------------------------------------------------ the plate with friction
class Plate:
    """Mach 2 along the floor of a channel that is open at the top and at the end (its first wave comes back behind the end)."""
    L, H, MACH, FROM, TO = 20.0, 5.0, 2.0, 5.0, 18.0                       # mm

    def __init__(self, st):
        s = gas.state(st)
        self.s, self.pr, self.mu = s, st.gas.Pr, st.gas.mu
        self.sol = gas.flat_plate_laminar(self.MACH, self.pr, s["gamma"])
        self.u = self.MACH * s["a"]
        self.q = 0.5 * s["rho"] * self.u ** 2

    def re(self, x):
        return self.s["rho"] * self.u * np.asarray(x, float) * 1e-3 / self.mu

    def exact(self, x):
        """(wall shear stress, wall pressure) in Pa at x mm."""
        cf, p = gas.plate_friction(self.MACH, self.re(x), self.pr, self.s["gamma"], sol=self.sol)
        return cf * self.q, p * self.s["p"]

    def errors(self, w):
        """w: wall(...). Error in % of friction (whole stretch and its thirds), wall pressure and wall temperature."""
        out, cut = {}, np.linspace(self.FROM, self.TO, 4)
        for name, a, b in (("friction", self.FROM, self.TO), *((f"friction from {a:.3g} to {b:.3g} mm", a, b) for a, b in zip(cut, cut[1:]))):
            k = (w["x"] > a) & (w["x"] < b)
            out[name] = ((w["tau"][k] * w["area"][k]).sum() / (self.exact(w["x"][k])[0] * w["area"][k]).sum() - 1) * 100
        k = (w["x"] > self.FROM) & (w["x"] < self.TO)
        out["wall pressure"] = ((w["p"][k] * w["area"][k]).sum() / (self.exact(w["x"][k])[1] * w["area"][k]).sum() - 1) * 100
        out["wall temperature"] = ((w["T"][k] * w["area"][k]).sum() / w["area"][k].sum() / (self.sol["taw"] * self.s["T"]) - 1) * 100
        return {n: float(v) for n, v in out.items()}


def wall(run, solver):
    """The plate as the solver left it: x (mm), area (m2), shear stress along x, pressure (Pa), temperature (K) of its faces."""
    from solverstudio.modules.cfd import su2
    import pyvista as pv
    if solver == "OpenFOAM":
        m, u, d = run["res"].patches["walls"], 1e-6, "cell_data"
        names = dict(tau="wallShearStress", p="p", T="T")
    else:
        m, u, d = pv.read(su2.surface_files(run["su2"])[-1][1]), 1.0, "cell_data"
        m = m.point_data_to_cell_data()
        names = dict(tau="Skin_Friction_Coefficient", p="Pressure", T="Temperature")
    m = m.compute_cell_sizes(length=False, volume=False)
    c = {k: np.asarray(getattr(m, d)[n], float) for k, n in names.items()}
    c["tau"] = np.abs(c["tau"][:, 0]) * (1.0 if solver == "OpenFOAM" else Plate(run["study"]).q)
    c["x"], c["area"] = np.asarray(m.cell_centers().points)[:, 0] * (1.0 if solver == "OpenFOAM" else 1e3), np.asarray(m.cell_data["Area"]) * u
    return c


def plate_study(tag, h, layers, **g):
    import gmsh
    wd, w, P = os.path.join(OUT, tag), 2.5 * h, Plate
    os.makedirs(wd, exist_ok=True)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.occ.addBox(0, 0, 0, P.L, P.H, w)
    gmsh.model.occ.synchronize()
    gmsh.write(os.path.join(wd, "plate.step"))
    gmsh.finalize()
    st = model.Study(name=tag, type="internal")
    st.geometry = model.Geometry(kind="file", path=os.path.join(wd, "plate.step"))
    st.gas = model.GasSettings(enabled=True, viscous=True, **g)
    st.mesh.cell_size_mm, st.mesh.boundary_layers = h, layers
    st.solve.max_iterations = PLATE_ITERATIONS
    st._where = [("inlet_velocity", P.MACH * gas.state(st)["a"], "Inlet", [[0, P.H / 2, w / 2]]),
                 ("outlet_supersonic", 0.0, "Outlet", [[P.L, P.H / 2, w / 2]]), ("outlet_supersonic", 0.0, "Top", [[P.L / 2, P.H, w / 2]]),
                 ("slip_wall", 0.0, "Sides", [[P.L / 2, P.H / 2, 0], [P.L / 2, P.H / 2, w]])]
    return st, wd


# air at 1093 Pa: Reynolds number 9,900 at the end of the plate, a layer of about 1.5 mm. The second gas has the same Reynolds
# number by twice the viscosity at twice the pressure, and Prandtl number 1: its wall takes the whole total temperature.
PLATES = {"plate": dict(pressure=1093.0, mu=1.81e-5, Pr=0.71), "plate_other_gas": dict(pressure=2186.0, mu=3.62e-5, Pr=1.0)}


def plate():
    from solverstudio.modules.cfd import gas_check
    for name, g in PLATES.items():
        errs, runs = {s: [] for s in SOLVERS}, []
        for h, layers in PLATE_MESHES[name]:
            st, wd = plate_study(f"{name}_{h:g}_{layers}", h, layers, **g)
            run, P = solve(st, wd), Plate(st)
            w = {s: wall(run, s) for s in SOLVERS}
            e = {s: P.errors(w[s]) for s in SOLVERS}
            for s in SOLVERS:
                f = float(run["goals"][s].get(gas_check.FRICTION, float("nan")))
                e[s]["friction force of the table"] = (f / float((w[s]["tau"] * w[s]["area"]).sum()) - 1) * 100
                errs[s].append(abs(e[s]["friction"]))
            print(f"    {name}, cells of {h:g} mm, {layers} wall layers (Reynolds number {P.re(P.L):,.0f}): error in % of the theory")
            for k in e["SU2"]:
                print(f"      {k:36s}" + "  ".join(f"{s} {e[s][k]:+7.2f}" for s in SOLVERS), flush=True)
            runs.append(dict(h=h, layers=layers, errors=e, verdict=run["verdict"], worst=run["worst"], cells=run["cells"],
                             steps=run["steps"], notes=run["notes"]))
            keep(name, runs)
        for s in SOLVERS:
            last = runs[-1]["errors"][s]
            f = {k: v for k, v in last.items() if k.startswith("friction") and "table" not in k}
            k = max(f, key=lambda q: abs(f[q]))
            verdict(f"{name}, {s}: friction within {LIMIT_FRICTION:g} %", all(abs(v) <= LIMIT_FRICTION for v in f.values()),
                    f"{last['friction']:+.2f} %, largest: {k} {f[k]:+.2f} %")
            o = {k: v for k, v in last.items() if k not in f}
            k = max(o, key=lambda q: abs(o[q]))
            verdict(f"{name}, {s}: wall temperature, wall pressure and force of the table within {LIMIT:g} %",
                    all(abs(v) <= LIMIT for v in o.values()), f"largest: {k} {o[k]:+.2f} %")
            if len(errs[s]) > 1:
                verdict(f"{name}, {s}: the error of the friction falls with the cells, or is under 1 %",
                        errs[s][-1] < errs[s][0] or max(errs[s]) < 1.0, " -> ".join(f"{v:.2f} %" for v in errs[s]))
        verdict(f"{name}: the window calls the finest run verified", runs[-1]["verdict"] == "verified", runs[-1]["verdict"])


ALL = dict(ramp=ramp, gases=gases, steps=steps, nozzle=nozzle, cone=cone, plate=plate)
if __name__ == "__main__":
    want = [a for a in sys.argv[1:] if a in ALL] or ["ramp", "gases", "steps"]
    for name in want:
        print(name, flush=True)
        t0 = time.time()
        try:
            ALL[name]()
        except Exception as e:  # noqa: BLE001 - one broken case does not hide the others
            import traceback
            traceback.print_exc()
            verdict(f"{name} runs", False, f"{type(e).__name__}: {e}")
        print(f"  {name}: {time.time() - t0:.0f} s", flush=True)
    print("PASS" if not bad else "FAIL: " + "; ".join(bad), flush=True)
    sys.stdout.flush()
    os._exit(0 if not bad else 1)          # (pyvista's objects are not torn down: VTK's exit can hang)
