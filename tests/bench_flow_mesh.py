"""What the mesh costs in a liquid-flow study: laminar duct flows with exact answers, through the program's own path.

Fully developed laminar flow, water-like liquid (1000 kg/m3, 0.01 Pa s), the pressure gradient between two sections: the slope of
the straight line through the pressures of all cells (OpenFOAM) or nodes (SU2) between them. (The first runs, 2026-12-25, took the
average pressure on two cut planes. A plane shows each cell's value at its centre, up to half a cell away: 3 % in the pipe, 10 % in the
bore - an error of the ruler, not of the flow. The limits below are those set before that run.)
  pipe    round pipe D = 10 mm:   dp/dz = 32 mu U / D^2                     (Hagen-Poiseuille, exact)
  duct    square duct H = 10 mm:  dp/dz = 28.454 mu U / H^2                 (Cornish's series, exact; Darcy f Re = 56.908)
  micro   the same pipe a hundred times smaller (D = 0.1 mm): the scaled problem has the scaled answer, unless something in a
          solver's set-up is an absolute number (SU2's residual target was).
  bore    a bore of 2 mm, 4 mm long, behind a chamber of 10 mm diameter: Hagen-Poiseuille in the bore, where nearly all of
          the pressure is lost. The level alone (cells for the chamber) puts 3 cells across it.
  stl     the pipe, 20 mm long, as an STL file in inches (96 flat facets around: they change the gradient by 0.2 %)
  halves  the pipe as the space inside a housing of two half tubes, two bodies in one STEP file ("Inside the part")
Source of the formulas: I. Barmak, D. Picchi, A. Gelfgat, N. Brauner, "Flow of a shear-thinning fluid in a rectangular
duct", arXiv:2310.01953v2 (2024), eq. 15 (Cornish 1928; they quote 28.43 for the square duct) and eq. 14 (plates: 12);
D. Wheeler, "Non-Newtonian Fluid Math", Brigham Young University 2019, eq. 12 (pipe: Darcy f = 64 / Re),
https://www2.et.byu.edu/~wheeler/Non-Newtonian_Fluid_Math.pdf. All three are exact solutions of the equations solved.

Limits, set on 2026-12-25 before the first run:
  OpenFOAM: cell-centred finite volumes with N cells across a slot carry the flow (1 + 2/N^2) times the exact one at the same
      pressure gradient (one line of algebra: the parabola is integrated by the midpoint rule and the wall value is half a cell
      away). With cut and snapped cells twice that is allowed, plus 0.5 % for the wall drawn as facets:
      |error| <= 2 x 2/N^2 + 0.5 %, N = the cells across that the level promises: 16.5 % (level 1, N = 5), 8.7 % (2, 7),
      4.5 % (3, 10), 2.5 % (4, 14), 1.5 % (5, 20).
  SU2 (vertex-based tetrahedra, 0.40 x OpenFOAM's cell): 5 %, the tolerance with which the program calls the two in agreement,
      from level 3 on; levels 1 and 2 (12 and 17 nodes across) are reported and not judged. stl and halves are whole pipes:
      judged at level 2, their finest.
      Pipe, duct and micro: SU2 solves a quarter of the part between two Ideal walls with the cells of the whole part - the same
      flow with a quarter of the nodes (the whole pipe took it 20 minutes on a busy PC).
  Trend: the error falls from the coarsest to the finest mesh, for each solver.
  The mesh check of the program (once more with cells twice as large): the change it states is not smaller than the error the
      finer mesh really has. This is what its sentence promises the user. bore: the whole pressure drop, the finest mesh stands in
      for the truth; the others: the developed gradient. (The first run compared the whole pressure drop of the short pipes with
      their finest mesh too. That number has no limit: the even inflow meets the wall at the edge of the inlet, and the pressure
      there grows with every mesh; flowstudio/meshcheck.py has the formula, 0.0029 Pa from level 3 to 4, measured 0.0027. Since
      then the program has to say so itself, and is judged by that.)
  Wall layers (3 and 6 asked for): the level's own limit - they must not make a laminar flow worse; and the study says when the
      mesher made fewer than 9 of 10 of them.
  Goal tolerance on a developing pipe flow (Re 500) and the drag of a sphere (Re 100), against the same mesh solved to 0.001 %:
      1 % for the default 0.1 %, 5 % for the largest value the window takes (1 %): 5 % is what the program calls agreement.

    python tests/bench_flow_mesh.py [pipe] [duct] [micro] [bore] [stl] [halves] [layers] [goals] [nosu2] [levels=2,3,4]    (default: all)
"""
import json
import math
import os
import shutil
import subprocess
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import numpy as np  # noqa: E402
from flowstudio import fluids, foam, model, pipeline, results  # noqa: E402
from flowstudio.case import plan as case_plan  # noqa: E402
try:
    from flowstudio import meshcheck  # noqa: E402
except ImportError:                     # (the program before 2026-12-25, run through this file to show the difference)
    meshcheck = None

OUT = os.path.join(ROOT, "tests", "_out", "flow_mesh")
RHO, MU = 1000.0, 0.01
N_LEVEL = {1: 5, 2: 7, 3: 10, 4: 14, 5: 20, 6: 28}
MAKE = r'''
import sys, gmsh
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); occ = gmsh.model.occ
a = occ.addCylinder(0, 0, 0, 0, 0, 8, 5); b = occ.addCylinder(0, 0, 8, 0, 0, 4, 1)
occ.fuse([(3, a)], [(3, b)]); occ.synchronize(); gmsh.write(sys.argv[1]); gmsh.finalize()
'''
INCH = r'''
import sys, math, gmsh                                  # 96 facets around, one length of the pipe: written by hand, scaled to inches
n, r, h, s = 96, 5.0, 20.0, 1 / 25.4
c = [(r * math.cos(2 * math.pi * i / n), r * math.sin(2 * math.pi * i / n)) for i in range(n + 1)]
with open(sys.argv[1], "w") as f:
    f.write("solid pipe\n")
    def tri(*p):
        f.write("facet normal 0 0 0\nouter loop\n" + "".join("vertex %.9g %.9g %.9g\n" % (x * s, y * s, z * s) for x, y, z in p) + "endloop\nendfacet\n")
    for (x, y), (u, v) in zip(c, c[1:]):
        tri((0, 0, 0), (u, v, 0), (x, y, 0)); tri((0, 0, h), (x, y, h), (u, v, h))
        tri((x, y, 0), (u, v, 0), (u, v, h)); tri((x, y, 0), (u, v, h), (x, y, h))
    f.write("endsolid pipe\n")
'''
HALVES = r'''
import sys, gmsh
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); occ = gmsh.model.occ
tube, _ = occ.cut([(3, occ.addCylinder(0, 0, 0, 0, 0, 20, 7))], [(3, occ.addCylinder(0, 0, 0, 0, 0, 20, 5))])
half = occ.addBox(-8, -8, -1, 16, 8, 22)
a, _ = occ.intersect(occ.copy(tube), [(3, half)], removeTool=False)
occ.cut(tube, [(3, half)]); occ.synchronize()
assert len(gmsh.model.getEntities(3)) == 2; gmsh.write(sys.argv[1]); gmsh.finalize()
'''
QUARTER = r'''
import sys, math, gmsh
kind, path, a, b = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])      # width and length, mm
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); occ = gmsh.model.occ
occ.addCylinder(0, 0, 0, 0, 0, b, a / 2, -1, math.pi / 2) if kind == "round" else occ.addBox(0, 0, 0, a / 2, a / 2, b)
occ.synchronize(); gmsh.write(path); gmsh.finalize()
'''
rows, bad = [], []


def limit(n):
    return 2.0 * 2.0 / n ** 2 + 0.005


def cornish(terms=200):
    """Square duct: dp/dz in units of mu U / H^2 (arXiv:2310.01953v2, eq. 15 with epsilon = 1)."""
    k = np.arange(1, 2 * terms, 2.0)
    return 12.0 / (1.0 - 192.0 / math.pi ** 5 * float(np.sum(np.tanh(k * math.pi / 2) / k ** 5)))


def judge(name, value, exact, lim, text="", **more):
    e = value / exact - 1
    ok = lim is None or abs(e) <= lim
    rows.append(dict(name=name, value=value, exact=exact, error=e, limit=lim, ok=bool(ok), **more))
    if not ok:
        bad.append(name)
    print(f"  {'    ' if lim is None else 'pass' if ok else 'FAIL'}  {name}: {value:.5g} against {exact:.5g} ({e * 100:+.2f} %"
          + (f", limit {lim * 100:.1f} %" if lim is not None else "") + f")  {text}", flush=True)
    return e


def claim(name, ok, text):
    rows.append(dict(name=name, ok=bool(ok), text=text))
    if not ok:
        bad.append(name)
    print(f"  {'pass' if ok else 'FAIL'}  {name}: {text}", flush=True)


CASES = {   # geometry, ends (inlet, outlet), axis, the two sections, mean speed for the exact gradient, exact gradient / (mu U)
    "pipe": dict(quarter=("round", 10.0, 30.0), geo=dict(kind="cylinder", dims={"r": 5.0, "h": 30.0}), ends=([0, 0, 0], [0, 0, 30]), axis=2, at=(13.5, 27.0),
                 U=0.001, exact=32.0 / 0.01 ** 2),
    "micro": dict(quarter=("round", 0.1, 0.3), geo=dict(kind="cylinder", dims={"r": 0.05, "h": 0.3}), ends=([0, 0, 0], [0, 0, 0.3]), axis=2, at=(0.135, 0.27),
                  U=0.001, exact=32.0 / 0.0001 ** 2),
    "duct": dict(quarter=("square", 10.0, 30.0), geo=dict(kind="box", dims={"x": 10.0, "y": 10.0, "z": 30.0}), ends=([0, 0, 0], [0, 0, 30]), axis=2,
                 at=(13.5, 27.0), U=0.001, exact=cornish() / 0.01 ** 2),
    # the inlet speed fills the 10 mm chamber; in the 2 mm bore it is 25 times higher (Re 1 there). Sections 1 and 1.8 bore
    # diameters behind its entrance
    "bore": dict(geo=dict(kind="file", path=os.path.join(OUT, "bore.step")), ends=([0, 0, 0], [0, 0, 12]), axis=2, at=(10.0, 11.6),
                 U=0.0002, exact=25.0 * 32.0 / 0.002 ** 2, whole=True),
    # su2: judged from this level on, solved up to this one
    "stl": dict(geo=dict(kind="file", path=os.path.join(OUT, "inch.stl"), scale_to_mm=25.4), ends=([0, 0, 0], [0, 0, 20]), axis=2,
                at=(8.0, 18.0), U=0.001, exact=32.0 / 0.01 ** 2, make=INCH, su2=(2, 2)),
    "halves": dict(geo=dict(kind="file", path=os.path.join(OUT, "halves.step"), fluid_inside=True), ends=([0, 0, 0], [0, 0, 20]), axis=2,
                   at=(8.0, 18.0), U=0.001, exact=32.0 / 0.01 ** 2, make=HALVES, su2=(2, 2)),
}


def make(case, level, layers=0):
    c = CASES[case]
    if c["geo"]["kind"] == "file" and not os.path.isfile(c["geo"]["path"]):
        os.makedirs(OUT, exist_ok=True)
        p = subprocess.run([sys.executable, "-c", c.get("make", MAKE), c["geo"]["path"]], capture_output=True, text=True, timeout=300)
        assert os.path.isfile(c["geo"]["path"]), p.stderr[-800:]
    wd = os.path.join(OUT, f"{case}_{level}" + (f"_layers{layers}" if layers else ""))
    shutil.rmtree(wd, ignore_errors=True)
    st = model.Study(name=case, type="internal")
    st.geometry = model.Geometry(**c["geo"])
    st.fluid = fluids.Fluid("test liquid", RHO, MU).to_dict()
    st.mesh.level, st.mesh.boundary_layers = level, layers
    t = pipeline.tessellate(st, wd)
    f = [[t.find_face(p)] for p in c["ends"]]
    if case == "stl":                               # (its ends come in two halves; one of them let half of the flow in)
        f = [flat(t, 2, 0.0), flat(t, 2, 20.0)]
    st.boundaries = [model.Boundary("inlet_velocity", f[0], c["U"], "Inlet"),
                     model.Boundary("outlet_pressure", f[1], 0.0, "Outlet")]
    return st, t, wd


def slope(x_mm, p, a, b, weight=None):
    """Pressure gradient (Pa/m) between the sections a and b (mm): least-squares line through every cell or node between them."""
    k = (x_mm > a) & (x_mm < b)
    x, q, w = x_mm[k] * 1e-3, p[k], np.ones(int(k.sum())) if weight is None else weight[k]
    dx = x - (w * x).sum() / w.sum()
    return -float((w * dx * q).sum() / (w * dx * dx).sum())


def foam_slope(r, axis, a, b):
    m = r.mesh.compute_cell_sizes(length=False, area=False)
    return slope(np.asarray(m.cell_centers().points)[:, axis], np.asarray(r.values("p", r.mesh)), a, b, np.abs(np.asarray(m.cell_data["Volume"])))


def su2_slope(wd, axis, a, b):
    import pyvista as pv
    g = pv.read(os.path.join(wd, "flow.vtu"))
    return slope(np.asarray(g.points)[:, axis] * 1000.0, np.asarray(g.point_data["Pressure"], float).ravel(), a, b)


def flat(t, axis, at):
    """Faces of the picking surface that lie in the plane <axis> = at."""
    size = float(np.ptp(t.nodes, axis=0).max())
    return [f for f in t.faces if np.abs(t.nodes[np.unique(t.face_tris([f]))][:, axis] - at).max() < 1e-6 * size]


def quarter(kind, width, length, name, cell_mm, speed, fluid):
    """A quarter of a round pipe or square duct along Z between two Ideal walls, with a given cell size: (study, surface, folder)."""
    path = os.path.join(OUT, f"{kind}_{width:g}_{length:g}.step")
    if not os.path.isfile(path):
        os.makedirs(OUT, exist_ok=True)
        p = subprocess.run([sys.executable, "-c", QUARTER, kind, path, repr(width), repr(length)], capture_output=True, text=True, timeout=300)
        assert os.path.isfile(path), p.stderr[-800:]
    wd = os.path.join(OUT, name)
    shutil.rmtree(wd, ignore_errors=True)
    st = model.Study(name="quarter", type="internal")
    st.geometry = model.Geometry(kind="file", path=path)
    st.fluid = fluid.to_dict()
    st.mesh.cell_size_mm = cell_mm
    t = pipeline.tessellate(st, wd)
    st.boundaries = [model.Boundary("inlet_velocity", flat(t, 2, 0.0), speed, "Inlet"),
                     model.Boundary("outlet_pressure", flat(t, 2, length), 0.0, "Outlet"),
                     model.Boundary("slip_wall", flat(t, 0, 0.0) + flat(t, 1, 0.0), 0.0, "Symmetry")]
    return st, t, wd


def su2_end(w2):
    """How SU2's last run ended: a result of a run that had not settled says nothing about the mesh."""
    from solverstudio.modules.cfd import su2
    names, t = su2.history_table(w2)
    r = t[:, names.index("rms[P]")]
    with open(os.path.join(w2, "su2.cfg")) as fh:
        cfg = dict(x.split("= ", 1) for x in fh.read().splitlines() if "= " in x)
    return (f"{len(r)} of {cfg['ITER']} iterations, residual {r[0]:.2f} to {r[-1]:.2f}, wanted {cfg['CONV_RESIDUAL_MINVAL']}; "
            f"{cfg['NUM_METHOD_GRAD'].lower()}, limiter {cfg['SLOPE_LIMITER_FLOW'].lower()}")


def beta():
    """Not a test of the program: what the speed of SU2's artificial pressure waves (BETA_FACTOR, 4.1 by itself, times the speed
    of the flow squared) does in very slow flow, where the liquid's friction is far faster than the flow (2026-12-28)."""
    from solverstudio.modules.cfd import su2
    for name, lv, factors in (("micro", 2, (4.1, 4e2, 4e4, 4e6)), ("pipe", 1, (4.1, 4e2, 4e4)), ("duct", 2, (4.1, 4e2, 4e4))):
        c = CASES[name]
        st, t, wd = make(name, lv)
        s2, t2, wd = quarter(*c["quarter"], f"{name}_{lv}_beta", case_plan(st, pipeline.surface(st, wd, t))["cell_mm"], c["U"], st.fluid_obj())
        surf = pipeline.surface(s2, wd, t2)
        p2 = case_plan(s2, surf)
        w2 = os.path.join(wd, "su2")
        su2.crosscheck_mesh(s2, p2, w2)
        for f in factors:
            su2.write_cfg(s2, p2, w2, surf=surf)
            with open(os.path.join(w2, "su2.cfg"), "a") as fh:
                fh.write(f"\nBETA_FACTOR= {f:g}\n")
            t0 = time.time()
            try:
                su2.run(w2, threads=4)
                names, h = su2.history_table(w2)
                r = h[:, names.index("rms[P]")]
                judge(f"{name} level {lv} BETA_FACTOR {f:g}", su2_slope(w2, c["axis"], *c["at"]), c["exact"] * MU * c["U"], None,
                      f"{time.time() - t0:.0f} s; {su2_end(w2)}; residual on the way "
                      + " ".join(f"{x:.1f}" for x in r[::max(len(r) // 12, 1)]))
            except Exception as e:  # noqa: BLE001 - the next setting still runs
                print(f"        {name} level {lv} BETA_FACTOR {f:g}: {type(e).__name__}: {e}"[-600:], flush=True)


def case(name, levels, with_su2):
    c = CASES[name]
    exact = c["exact"] * MU * c["U"]
    print(f"{name}: exact {exact:.5g} Pa/m", flush=True)
    inst, err = foam.find_install(), {"OpenFOAM": {}, "SU2": {}}
    drop, change = {}, {}
    for lv in levels:
        st, t, wd = make(name, lv)
        t0 = time.time()
        pl, res, _job = pipeline.run_blocking(st, wd, tess=t, log=lambda s: None)
        if not res.get("ok"):
            claim(f"{name} level {lv} OpenFOAM", False, "the run failed: " + str(res.get("msg"))[:300])
            continue
        r = results.Results(wd, st)
        sec = time.time() - t0
        err["OpenFOAM"][lv] = judge(f"{name} level {lv} OpenFOAM", foam_slope(r, c["axis"], *c["at"]), exact,
                                    limit(N_LEVEL[lv]), f"{r.n_cells:,} cells, {sec:.0f} s {r.unsettled}", cells=r.n_cells)
        drop[lv] = {n.split(" (")[0]: v for n, v, _u in r.goal_table(pl)}["Pressure drop"]
        if lv <= 4 and meshcheck:                       # the program's own mesh check on this result
            d = meshcheck.run(st, wd, inst, tess=t)
            change[lv] = d
            print(f"        {meshcheck.sentence(d)[0]}  ({d['cells']:,} cells)", flush=True)
        judged, last = c.get("su2", (3, 3))
        if with_su2 and lv <= last:
            from solverstudio.modules.cfd import su2
            t0 = time.time()
            try:
                s2, t2, p2 = st, t, pl
                if "quarter" in c:
                    s2, t2, wd = quarter(*c["quarter"], f"{name}_{lv}_quarter", pl["cell_mm"], c["U"], st.fluid_obj())
                    p2 = case_plan(s2, pipeline.surface(s2, wd, t2))
                w2 = os.path.join(wd, "su2")
                line = su2.crosscheck_mesh(s2, p2, w2)
                su2.run_calibrated(s2, p2, w2, pipeline.surface(s2, wd, t2), threads=4)
                err["SU2"][lv] = judge(f"{name} level {lv} SU2", su2_slope(w2, c["axis"], *c["at"]), exact, 0.05 if lv >= judged else None,
                                       f"{line.split(': ')[1].split(',')[0]}, {time.time() - t0:.0f} s; {su2_end(w2)}")
            except Exception as e:  # noqa: BLE001 - a failed solver is a failed check
                claim(f"{name} level {lv} SU2", False, f"{type(e).__name__}: {e}"[:300])
    for s, e in err.items():
        if len(e) > 1:
            lv = sorted(e)
            claim(f"{name} {s} trend", abs(e[lv[-1]]) < abs(e[lv[0]]) or abs(e[lv[-1]]) < 0.003,
                  ", ".join(f"level {k}: {e[k] * 100:+.2f} %" for k in lv))
    for lv, d in change.items():
        e = err["OpenFOAM"][lv]
        best = max(drop)
        e = max(abs(e), abs(drop[lv] / drop[best] - 1)) if best > lv and "whole" in c else abs(e)
        claim(f"{name} level {lv} mesh check", d["worst"] >= e, f"it states {d['worst'] * 100:.2f} %, the result is really {e * 100:.2f} % off")
        if d["status"] == "coarse" and "whole" not in c:
            claim(f"{name} level {lv} the edge of the inlet is named as the cause", "edge of the inlet" in meshcheck.sentence(d)[0],
                  f"it explains {d.get('rim', 0) * 100:.0f} % of the change; pressure drop {drop[lv]:.5g} Pa")


def layers():
    c = CASES["pipe"]
    exact = c["exact"] * MU * c["U"]
    for n in (3, 6):
        st, t, wd = make("pipe", 3, layers=n)
        pl, res, _job = pipeline.run_blocking(st, wd, tess=t, log=lambda s: None)
        if not res.get("ok"):
            claim(f"layers {n}", False, "the run failed: " + str(res.get("msg"))[:300])
            continue
        r = results.Results(wd, st)
        judge(f"pipe level 3 with {n} wall layers", foam_slope(r, c["axis"], *c["at"]), exact, limit(10), f"{r.n_cells:,} cells")
        if meshcheck:
            from flowstudio import checks
            made = checks.layers_made(wd).get("walls", (0.0, 0.0))[0]
            said = [t for t in checks.read_notes(wd) if t.startswith("Wall layers")]
            claim(f"{n} wall layers: what is missing is said", made > 0 and (made < 0.9 * n) == bool(said), f"{made:g} made; {' '.join(said) or '-'}")


def goals():
    for name in ("pipe", "sphere"):
        val = {}
        for tol in (1e-5, 1e-3, 1e-2):
            wd = os.path.join(OUT, f"goals_{name}_{tol:g}")
            shutil.rmtree(wd, ignore_errors=True)
            st = model.Study(name="goals", type="internal" if name == "pipe" else "external")
            st.fluid = fluids.Fluid("test liquid", RHO, MU).to_dict()
            if name == "pipe":
                st.geometry = model.Geometry(kind="cylinder", dims={"r": 5.0, "h": 150.0})
                st.mesh.level = 3
            else:
                st.geometry = model.Geometry(kind="sphere", dims={"r": 5.0})
                st.external = model.ExternalFlow(direction=[1, 0, 0], speed=100 * MU / RHO / 0.01)
                st.mesh.level = 3
            t = pipeline.tessellate(st, wd)
            if name == "pipe":
                st.boundaries = [model.Boundary("inlet_velocity", [t.find_face([0, 0, 0])], 500 * MU / RHO / 0.01, "Inlet"),
                                 model.Boundary("outlet_pressure", [t.find_face([0, 0, 150])], 0.0, "Outlet")]
            st.solve.goal_tolerance = tol
            st.solve.convergence = 1e-9                 # so that the goals decide, not the residuals
            st.solve.max_iterations = 3000
            pl, res, _job = pipeline.run_blocking(st, wd, tess=t, log=lambda s: None)
            if not res.get("ok"):
                claim(f"goals {name} {tol:g}", False, "the run failed: " + str(res.get("msg"))[:300])
                break
            r = results.Results(wd, st)
            g = {n.split(" (")[0]: v for n, v, _u in r.goal_table(pl)}
            val[tol] = g["Pressure drop" if name == "pipe" else "Drag force"]
            if tol == 1e-5:
                print(f"        {name}: {val[tol]:.6g} after {r.iterations} iterations {r.unsettled}", flush=True)
            else:
                judge(f"goals {name}, stopped at {tol * 100:g} %", val[tol], val[1e-5], 0.01 if tol < 5e-3 else 0.05,
                      f"{r.iterations} iterations")


def main(args):
    levels = next(([int(x) for x in a[7:].split(",")] for a in args if a.startswith("levels=")), None)
    every = ["pipe", "duct", "micro", "bore", "stl", "halves", "layers", "goals"]
    names = [a for a in args if a in every + ["beta"]] or every
    os.makedirs(OUT, exist_ok=True)
    for n in names:
        if n == "layers":
            layers()
        elif n == "goals":
            goals()
        elif n == "beta":
            beta()
        else:
            case(n, levels or {"pipe": [1, 2, 3, 4, 5], "duct": [2, 3, 4], "micro": [2, 3], "bore": [2, 3, 4],
                                "stl": [1, 2, 3], "halves": [1, 2, 3]}[n],
                 "nosu2" not in args)
        with open(os.path.join(OUT, f"rows_{n}.json"), "w", encoding="utf-8") as fh:
            json.dump(rows, fh, indent=1)
    print("ALL PASS" if not bad else f"{len(bad)} FAILED: " + "; ".join(bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
