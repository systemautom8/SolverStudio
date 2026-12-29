"""Design studies with made-up results: what is offered, what is refused, what a row says, how a target is searched.
No mesher and no solver runs here: the mesh is a block made in this file and the "solvers" return displacements written
down in it, so every answer is known. Real solvers: check_sweep.py, check_sweep_setup.py, bench_design_study.py.

P  parameters: only inputs that change the result of this study type are offered, under names that can be told apart; a
   body that carries a copy of the study's material follows it
B  values that cannot be (E of 0, Poisson's ratio 0.6, a dimension of -10 mm, ...) are refused by name before a run
T  the stress: offered, worked out like the picture in Results (a bar in tension: F / A), held to the same tolerance as
   the other results, and with a remark when it sits at the edge of a fixture or the elements around it disagree
F  the search: a power law, a target that is not reached, two values that reach it, a range beside it, runs that fail,
   a parameter without effect, a result that jumps, a run that is not verified
R  rows: the verdict in words with its reason, the CSV file, no solver files left behind
M  the design study asks the mesher for exactly what Run asks for, in the real window, for every kind of mesh setting
W  the dialog: rows appear one by one and stay after Stop or a failure, words and colours, sensible ranges; two pictures
   in tests/_out/design_study

    python tests/check_design_study.py [P B T F R M W]        (default: all; nothing is solved, about 2 minutes)
"""
import copy
import dataclasses
import itertools
import json
import math
import os
import shutil
import sys
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ["SOLVERSTUDIO_SETTINGS"] = "SolverStudioTest"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import numpy as np  # noqa: E402

from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules import sweep as sw  # noqa: E402
from solverstudio.modules.structural import compare, model as sm, solvers  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "design_study")
STEEL = {"E": 200.0, "nu": 0.3, "density": 7850.0, "yield_mpa": 250.0, "uts_mpa": 400.0, "name": "Steel"}
ALU = {"E": 70.0, "nu": 0.33, "density": 2700.0, "yield_mpa": 200.0, "name": "Aluminium"}
D = "max displacement (mm)"
S = getattr(sw, "STRESS", "max von Mises stress (MPa)")
S_FAR = getattr(sw, "STRESS_FAR", "max von Mises stress away from the fixtures (MPa)")
fails, tests = [], 0


def check(name, good, text=""):
    global tests
    tests += 1
    if not good:
        fails.append(name.split()[0])
    print(f"{'PASS' if good else 'FAIL'}  {name}: {text}", flush=True)
    return bool(good)


# --------------------------------------------------------------------------------------- made-up mesh and solvers
def block(dims, n, quad, path):
    """A box (x and y centred, z from 0, as the program's) of n = (nx, ny, nz) cells, six tetrahedra each."""
    nx, ny, nz = n
    g = [np.linspace(-dims["x"] / 2, dims["x"] / 2, nx + 1), np.linspace(-dims["y"] / 2, dims["y"] / 2, ny + 1),
         np.linspace(0, dims["z"], nz + 1)]
    P = np.array([(x, y, z) for x in g[0] for y in g[1] for z in g[2]], float)

    def at(i, j, k):
        return (i * (ny + 1) + j) * (nz + 1) + k
    T = []
    for c in itertools.product(range(nx), range(ny), range(nz)):
        for o in itertools.permutations(range(3)):
            v = [np.array(c)]
            for a in o:
                v.append(v[-1] + np.eye(3, dtype=int)[a])
            t = [at(*q) for q in v]
            if np.linalg.det(P[t[1:]] - P[t[0]]) < 0:
                t[1], t[2] = t[2], t[1]
            T.append(t)
    T = np.array(T)
    F = np.concatenate([T[:, q] for q in ((0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2))])
    _u, first, count = np.unique(np.sort(F, axis=1), axis=0, return_index=True, return_counts=True)
    tris = F[first[count == 1]]
    mid, face = P[tris].mean(axis=1), np.zeros(len(tris), int)
    for i, (a, v) in enumerate(((0, g[0][0]), (0, g[0][-1]), (1, g[1][0]), (1, g[1][-1]), (2, 0.0), (2, g[2][-1]))):
        face[np.abs(mid[:, a] - v) < 1e-9] = i + 1
    if quad:
        E = np.concatenate([T[:, [a, b]] for a, b in ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))])
        ends, inv = np.unique(np.sort(E, axis=1), axis=0, return_inverse=True)
        T = np.hstack([T, len(P) + np.asarray(inv).reshape(6, -1).T])
        P = np.vstack([P, 0.5 * (P[ends[:, 0]] + P[ends[:, 1]])])
    os.makedirs(os.path.dirname(path), exist_ok=True)
    np.savez(path, nodes=P, tets=T, tet_body=np.ones(len(T), int), tris=tris, tri_face=face,
             face_body=np.array([[f, 1] for f in range(1, 7)]), bodies=np.array([1]), body_names=np.array(["Part"]))
    return mesher.MeshData(path)


BOX = {"kind": "box", "path": "", "dims": {"x": 10.0, "y": 10.0, "z": 40.0}, "scale_to_mm": 1.0}
MESH = None                              # the block of BOX, 2 x 2 x 8 cells, 10-node tetrahedra


def bar(kind="static", **kw):
    """The box on three rollers (free to contract sideways), pulled at z = 40."""
    kw = dict(dict(material=dict(STEEL), mesh_size=5.0, fixtures=[sm.Fixture("roller", [f]) for f in (1, 3, 5)],
                   loads=[sm.Load("force", [6], 1000.0, [0, 0, 1], "Force")]), **kw)
    return sm.StructStudy(name="Bar", type=kind, **kw)


def pulled(mesh, sigma, E, side=0.3):
    """Displacement of a bar in tension: sigma / E (-nu x, -nu y, z), mm."""
    P = mesh.nodes
    return sigma / (E * 1000.0) * np.column_stack([-side * P[:, 0], -side * P[:, 1], P[:, 2]])


class Made:
    """Stands in for sweep.run_once: results(study, geometry) -> the displacement field of every solver."""

    def __init__(self, results, force=None):
        self.results, self.force, self.calls, self.folders = results, force, [], []

    def __call__(self, study, geometry, workdir, names=None, log=None, disabled=(), mesh_dir=None, info=None):
        self.calls.append((copy.deepcopy(study), copy.deepcopy(geometry)))
        self.folders.append(workdir)
        os.makedirs(workdir, exist_ok=True)
        open(os.path.join(workdir, "solver.out"), "w").close()
        if info is not None:
            info["size"] = study.mesh_size or 5.0
        if log:
            log("  made-up solvers...")
        fields = self.results(study, geometry)
        pull = next((ld.value for ld in study.loads if ld.kind == "force"), 0.0)          # (the supports carry the load)
        res = [sm.StructResult(solver=n, nodes=MESH.nodes, disp=u, reaction=np.array([0.0, 0.0, -pull]))
               for n, u in fields.items() if not names or n in names]
        for i, r in enumerate(res):      # (two solvers never agree to the last digit: one that does is taken for a copy)
            r.disp, r.reaction = np.asarray(r.disp) * (1.0 + 1e-7 * i), r.reaction * (1.0 + 1e-7 * i)
        if study.type == "fatigue":
            for r, vm in zip(res, fields.values()):
                r.vm = np.full(len(MESH.nodes), float(np.ravel(vm)[0]))
        for r in res:                    # (what solvers.run adds to every result)
            r.load_scale = abs(pull) or None
            compare.prepare(study, MESH, r)
        return MESH, res, solvers.verdict(study, res)


def reach(fn, apart=0.0):
    """Two solvers whose largest displacement is fn(study, geometry) mm; the second one `apart` of it higher."""
    top = float(np.linalg.norm(pulled(MESH, 1.0, 1.0), axis=1).max())

    def results(study, geometry):
        y = fn(study, geometry)
        u = pulled(MESH, 1.0, 1.0) / top
        return {"CalculiX": y * u, "FEniCSx": y * (1.0 + apart) * u}
    return Made(results)


def look(made, key, lo, hi, output, target, study=None, geometry=BOX, folder="find", **kw):
    """One search on made-up results: find() of today; search() on the source of before (its rows are lost)."""
    keep, sw.run_once = sw.run_once, made
    wd = os.path.join(OUT, folder)
    shutil.rmtree(wd, ignore_errors=True)
    study = study or bar()
    try:
        if hasattr(sw, "find"):
            return sw.find(study, geometry, key, lo, hi, output, target, wd, **kw)
        try:
            x, rows, conv = sw.search(study, geometry, key, lo, hi, output, target, wd)
            return {"status": "found" if conv else "runs", "text": f"Found {x:g}", "value": x, "rows": rows,
                    "others": [], "warnings": [], "sure": True, "row": rows[-1], "between": None}
        except Exception as e:  # noqa: BLE001 - what the source of before said
            return {"status": "error", "text": f"{type(e).__name__}: {e}", "value": None, "rows": [], "others": [],
                    "warnings": [], "sure": False, "row": None, "between": None}
    except ValueError as e:
        return {"status": "refused", "text": str(e), "value": None, "rows": [], "others": [], "warnings": [],
                "sure": False, "row": None, "between": None}
    finally:
        sw.run_once = keep


def run_rows(made, key, values, study=None, geometry=BOX, folder="sweep", **kw):
    keep, sw.run_once = sw.run_once, made
    wd = os.path.join(OUT, folder)
    shutil.rmtree(wd, ignore_errors=True)
    try:
        return sw.sweep(study or bar(), geometry, key, values, wd, **kw)
    finally:
        sw.run_once = keep


# --------------------------------------------------------------------------------------- P  parameters
def part_p():
    def offers(st, geo=BOX, **kw):
        try:
            return {k: label for k, label, _v in sw.parameters(st, geo, **kw)}
        except TypeError:                                              # (the source of before knows no bodies)
            return {k: label for k, label, _v in sw.parameters(st, geo)}
    hot = [sm.Load("temperature", [5], 20.0, name="Cold"), sm.Load("convection", [6], 25.0, name="Air", value2=80.0)]
    p = offers(bar("thermal", fixtures=[], loads=hot))
    check("P1 a heat study offers its conductivity and the air's temperature, not Young's modulus or the density",
          {"study:conductivity", "load:0", "load:1", "load:1:ambient"} <= set(p) and
          not {"material:E", "material:nu", "material:density"} & set(p), str(sorted(p)))
    p = offers(bar("thermal_stress", loads=hot))
    q = offers(bar("thermal_stress", loads=[], t_uniform=120.0))
    check("P2 thermal stress offers the expansion, the stress-free temperature and what sets the temperature",
          {"study:alpha", "study:t_ref", "study:conductivity", "material:E"} <= set(p) and
          "study:t_uniform" not in p and "study:conductivity" not in q and
          {"study:alpha", "study:t_ref", "study:t_uniform"} <= set(q),
          f"with heat loads {sorted(p)}; at one temperature {sorted(q)}")
    p, q = offers(bar("frequency")), offers(bar("frequency", prestress=True))
    check("P3 a frequency study offers a load only when it is pre-stressed by it", "load:0" not in p and "load:0" in q
          and "material:density" in p, f"{sorted(p)}; pre-stressed {sorted(q)}")
    p = offers(bar())
    q = offers(bar(loads=[sm.Load("gravity", [], 9.81, name="Weight")]))
    check("P4 the density is offered where weight counts only", "material:density" not in p and "material:density" in q,
          f"force {sorted(p)}; weight {sorted(q)}")
    two = [sm.Load("force", [6], 100.0, name="Force (total, N)"), sm.Load("force", [2], 50.0, name="Force (total, N)")]
    p = offers(bar(loads=two))
    check("P5 two loads of the same name can be told apart, the unit is there once",
          p["load:0"] != p["load:1"] and p["load:0"].count("N)") == 1, f"'{p['load:0']}', '{p['load:1']}'")
    some, every = bar(body_materials={"2": dict(ALU)}), bar(body_materials={"1": dict(ALU), "2": dict(ALU)})
    p, q = offers(some, bodies=[1, 2]), offers(every, bodies=[1, 2])
    check("P6 bodies with their own material: the label says whom a change reaches; a material nobody has is left out",
          "only the bodies made of it" in p.get("material:E", "") and "material:E" not in q,
          f"'{p.get('material:E')}'; every body its own: {sorted(q)}")
    st = bar(body_materials={"1": dict(STEEL), "2": dict(ALU)})
    a, _g = sw.apply(st, BOX, "material:E", 100.0)
    e = {b: sm.body_material(a, b)["E"] for b in (1, 2)}
    check("P7 a body with a copy of the study's material follows it, one with its own keeps it",
          e == {1: 100.0, 2: 70.0} and st.body_materials["1"]["E"] == 200.0, f"E of bodies 1 and 2: {e}")
    b, _g = sw.apply(bar("thermal", loads=hot), BOX, "load:1:ambient", 5.0) if "load:1:ambient" in \
        offers(bar("thermal", loads=hot)) else (bar("thermal", loads=hot), None)
    check("P8 the air's temperature is changed, not the heat transfer coefficient",
          (b.loads[1].value, b.loads[1].value2) == (25.0, 5.0), f"{b.loads[1].value}, {b.loads[1].value2}")


# --------------------------------------------------------------------------------------- B  values that cannot be
def part_b():
    tube = {"kind": "tube", "path": "", "dims": {"ro": 20.0, "ri": 15.0, "h": 50.0}, "scale_to_mm": 1.0}
    hot = [sm.Load("temperature", [5], 20.0, name="Cold"), sm.Load("convection", [6], 25.0, name="Air", value2=80.0)]
    shell = bar("shell", shell={"kind": "shell", "faces": [6], "t": 2.0, "ref": "surface", "analysis": "static"})
    cases = [("E of 0", bar(), BOX, "material:E", 0.0), ("E of -200 GPa", bar(), BOX, "material:E", -200.0),
             ("Poisson's ratio 0.6", bar(), BOX, "material:nu", 0.6),
             ("Poisson's ratio -0.1", bar(), BOX, "material:nu", -0.1),
             ("a dimension of -10 mm", bar(), BOX, "geometry:dims:x", -10.0),
             ("a dimension of 0", bar(), BOX, "geometry:dims:z", 0.0),
             ("a tube with a hole larger than itself", bar(), tube, "geometry:dims:ri", 25.0),
             ("an element size of 0", bar(), BOX, "mesh_size", 0.0),
             ("a density of -7850", bar("frequency"), BOX, "material:density", -7850.0),
             ("a shell thickness of 0", shell, BOX, "shell:t", 0.0),
             ("a conductivity of 0", bar("thermal", loads=hot), BOX, "study:conductivity", 0.0),
             ("-300 °C", bar("thermal", loads=hot), BOX, "load:0", -300.0),
             ("not a number", bar(), BOX, "load:0", float("nan"))]
    for name, st, geo, key, v in cases:
        m = reach(lambda s, g: 1.0)
        try:
            r = run_rows(m, key, [v], st, geo)[0]
            said = r["error"] or ""
        except Exception as e:  # noqa: BLE001
            said = f"{type(e).__name__}: {e}"
        check(f"B  {name} is refused by name, nothing is run", bool(said) and not m.calls and "Error" not in said,
              f"'{said}'; runs {len(m.calls)}")
    m = reach(lambda s, g: 1.0)
    r = run_rows(m, "material:nu", [0.0, 0.45])
    check("B  values that can be are run", len(m.calls) == 2 and not any(x["error"] for x in r))
    flow = bar(loads=[sm.Load("pressure_field", [6], 1.0, name="Flow pressure")])
    m = reach(lambda s, g: 1.0)
    r = run_rows(m, "geometry:dims:x", [12.0], flow)[0]
    check("B  another shape with the pressure of the flow around the old shape is refused",
          not m.calls and "flow" in (r["error"] or ""), f"'{r['error']}'")


# --------------------------------------------------------------------------------------- T  the stress
def tension(study, geometry):
    """F / A of the bar, both solvers the same."""
    d = geometry["dims"]
    u = pulled(MESH, study.loads[0].value / (d["x"] * d["y"]), study.material["E"])
    return {"CalculiX": u, "FEniCSx": u.copy()}


def part_t():
    offered = sw.output_names(bar()) if hasattr(sw, "output_names") else []
    r = run_rows(Made(tension), "load:0", [1000.0, 2000.0])
    s = [x["outputs"].get(S, {}) for x in r]
    check("T1 a bar in tension: the stress is F / A for every solver",
          S in offered and all(len(v) == 2 for v in s) and
          max([abs(x / y - 1) for v, y in zip(s, (10.0, 20.0)) for x in v.values()] or [9]) < 1e-6 and
          all(x["verdict"] == "verified" for x in r), f"offered {offered}; {s} for 10 and 20 MPa")
    f = look(Made(tension), "geometry:dims:x", 2.0, 20.0, S, 40.0)
    check("T2 the width for an allowed stress of 40 MPa under 1000 N: 2.5 mm", f["status"] == "found" and
          abs(f["value"] / 2.5 - 1) < 0.005, f"{f['value']}, {len(f['rows'])} runs: {f['text']}")

    def wrong(study, geometry):                # the same displacement, another sideways contraction: other stresses
        u = tension(study, geometry)["CalculiX"]
        d = geometry["dims"]
        sigma = study.loads[0].value / (d["x"] * d["y"])
        return {"CalculiX": u, "FEniCSx": pulled(MESH, sigma, study.material["E"], 0.22)}
    r = run_rows(Made(wrong), "load:0", [1000.0])[0]
    apart = [abs(a / b - 1) for a, b in [list(r["outputs"].get(S, {"a": 1, "b": 1}).values())]]
    check("T3 solvers that agree in the displacement and not in the stress: the row is not VERIFIED and says why",
          r["verdict"] == "disagree" and any("von Mises" in t for t in r.get("remarks", [])),
          f"{r['verdict']}, stress apart {apart[0] * 100:.1f} %, {r.get('remarks')}")
    held = bar(fixtures=[sm.Fixture("fixed", [5])])
    P = MESH.nodes
    rim = int(np.argmin(np.linalg.norm(P - [5.0, 5.0, 0.0], axis=1)))
    mid = int(np.argmin(np.linalg.norm(P - [5.0, 5.0, 20.0], axis=1)))

    def spike(node, much):
        def results(study, geometry):
            u = tension(study, geometry)["CalculiX"].copy()
            u[node] += much * np.array([1.0, 1.0, 0.0])
            return {"CalculiX": u, "FEniCSx": u.copy()}
        return results
    r = run_rows(Made(spike(rim, 1e-4)), "load:0", [1000.0], held)[0]
    top, far = [sw.mean_output(r, k) for k in (S, S_FAR)]
    check("T4 a peak at the edge of a fixture is named, and the stress away from it given",
          top > 11.0 and abs(far / 10.0 - 1) < 1e-6 and "edge of a fixture" in r.get("stress_note", ""),
          f"peak {top:.4g}, away {far:.4g} MPa, strip {r.get('strip')}: '{r.get('stress_note')}'")
    r = run_rows(Made(spike(mid, 1e-4)), "load:0", [1000.0], held)[0]
    check("T5 a peak where the elements around a node disagree is named", "differ by" in r.get("stress_note", ""),
          f"'{r.get('stress_note')}'")
    r = run_rows(Made(tension), "load:0", [1000.0])[0]
    check("T6 a smooth stress has no remark; a roller holds nothing sideways", r.get("stress_note") == "" and
          S_FAR not in r["outputs"], f"{r.get('stress_note')!r}, {sorted(r['outputs'])}")
    f = look(Made(spike(rim, 1e-4)), "geometry:dims:x", 2.0, 20.0, S, 30.0, held)
    g = look(Made(spike(rim, 1e-4)), "geometry:dims:x", 2.0, 20.0, S_FAR, 40.0, held)
    check("T7 a value found for a peak at a fixture says so and is not sure; away from the fixtures it is",
          f["status"] == "found" and not f["sure"] and any("edge of a fixture" in w for w in f["warnings"]) and
          g["status"] == "found" and g["sure"] and abs(g["value"] / 2.5 - 1) < 0.005 and
          any("left out" in w for w in g["warnings"]), f"peak: {f['warnings']}; away: {g['value']}, {g['warnings']}")
    comp = bar(ortho={"E1": 140.0, "E2": 10.0, "E3": 10.0, "nu12": 0.3, "nu13": 0.3, "nu23": 0.4, "G12": 5.0,
                      "G13": 5.0, "G23": 4.0})
    brick = bar(element="hex", body_materials={"2": dict(ALU)})
    n = [sw.output_names(x) if hasattr(sw, "output_names") else [S] for x in (comp, brick)]
    check("T8 no von Mises stress for a composite, nor for bricks with several materials",
          not any("von Mises" in k for q in n for k in q), str(n))


# --------------------------------------------------------------------------------------- F  the search
def part_f():
    def x_of(study, geometry):
        return geometry["dims"]["x"]
    f = look(reach(lambda s, g: 1000.0 / x_of(s, g) ** 3), "geometry:dims:x", 5.0, 20.0, D, 1.0)
    check("F1 1 / x^3 to 1: x = 10, in at most 5 runs", f["status"] == "found" and abs(f["value"] / 10 - 1) < 0.002 and
          len(f["rows"]) <= 5, f"{f['value']}, {len(f['rows'])} runs: {f['text']}")
    f = look(reach(lambda s, g: 1000.0 / x_of(s, g) ** 3), "geometry:dims:x", 12.0, 20.0, D, 1.0)
    check("F2 a range beside the solution: not reached, how near it came, where to look, and the runs are kept",
          f["status"] == "outside" and "does not reach 1 between 12 and 20" in f["text"] and "0.5787" in f["text"] and
          "near 10" in f["text"] and len(f["rows"]) >= 3 and f["value"] is None, f"{len(f['rows'])} rows: {f['text']}")
    f = look(reach(lambda s, g: 2.0 + 1.0 / x_of(s, g)), "geometry:dims:x", 5.0, 20.0, D, 1.0)
    check("F3 a target that no value reaches", f["status"] == "outside" and "does not reach 1" in f["text"] and
          len(f["rows"]) >= 3, f"{len(f['rows'])} rows: {f['text']}")

    def hump(s, g):                                        # its top is 1 at x = 1; it is 0.5 at 0.23196 and 2.67835
        x = x_of(s, g)
        return x * math.exp(1.0 - x)
    f = look(reach(hump), "geometry:dims:x", 0.1, 6.0, D, 0.5)
    v = sorted([f["value"] or 0.0] + list(f["others"]))
    check("F4 two values reach the target: both are found and named", f["status"] == "found" and len(v) == 2 and
          abs(v[0] / 0.23196 - 1) < 0.005 and abs(v[1] / 2.67835 - 1) < 0.005,
          f"{v}, {len(f['rows'])} runs: {f['text']}")
    f = look(reach(hump), "geometry:dims:x", 0.1, 6.0, D, 1.2)
    check("F5 above the top of such a curve: not reached, the top is given", f["status"] == "outside" and
          "The closest is 0.9" in f["text"] or "The closest is 1 " in f["text"], f"{len(f['rows'])} runs: {f['text']}")
    f = look(reach(hump), "geometry:dims:x", 0.1, 1.5, D, 0.9)
    check("F6 the other value lies in the part of the range that was not run: the search says that there may be more",
          f["status"] == "found" and (len(f["others"]) == 1 or any("other values" in w for w in f["warnings"])),
          f"{f['value']}, {f['others']}, {f['warnings']}")

    def holes(lo, hi, bent=0.0):
        def fn(s, g):
            if lo <= x_of(s, g) <= hi:
                raise RuntimeError("Meshing failed: made up")
            return 1000.0 / x_of(s, g) ** 3 + bent * x_of(s, g)
        return fn
    # (not a pure power law: on one the first step lands on the solution, and no run would fail)
    from scipy.optimize import brentq
    want = brentq(lambda x: 1000.0 / x ** 3 + 0.02 * x - 1.05, 5.0, 21.0)
    f = look(reach(holes(14.4, 14.9, 0.02)), "geometry:dims:x", 5.0, 21.0, D, 1.05)
    check("F7 a run that fails in the middle: the search goes on beside it", f["status"] == "found" and
          abs(f["value"] / want - 1) < 0.005 and any(r["error"] for r in f["rows"]),
          f"{f['value']} (exact {want:.5g}), {[round(r['value'], 3) for r in f['rows']]}, failed "
          f"{[round(r['value'], 3) for r in f['rows'] if r['error']]}")
    f = look(reach(holes(9.0, 11.0)), "geometry:dims:x", 5.0, 21.0, D, 1.0)
    check("F8 runs that fail all around the solution: where it lies and why it stopped, no value",
          f["status"] == "failed" and "lies between" in f["text"] and "made up" in f["text"] and f["value"] is None and
          len(f["rows"]) >= 5, f"{len(f['rows'])} rows: {f['text']}")
    f = look(reach(holes(18.0, 99.0)), "geometry:dims:x", 5.0, 21.0, D, 1.02)
    check("F9 a run that fails at one end: the search goes on from the middle and says so",
          f["status"] == "found" and any("failed" in w for w in f["warnings"]) and not f["sure"],
          f"{f['value']}: {f['warnings']}")
    f = look(reach(holes(1.0, 99.0)), "geometry:dims:x", 5.0, 21.0, D, 1.0)
    check("F10 every run fails: said once, with the reason", f["status"] == "failed" and "3 of 3" in f["text"] or
          f["status"] == "failed" and "2 of 2" in f["text"], f["text"])
    f = look(reach(lambda s, g: 3.0), "geometry:dims:x", 5.0, 20.0, D, 1.0)
    g = look(reach(lambda s, g: 3.0), "geometry:dims:x", 5.0, 20.0, D, 3.0)
    check("F11 a parameter that does not matter is named, also when every value gives the target",
          f["status"] == g["status"] == "no effect" and "does not change" in f["text"], f"{f['text']} | {g['text']}")
    f = look(reach(lambda s, g: abs(s.loads[0].value) / 20.0), "load:0", -100.0, 100.0, D, 2.5)
    v = sorted([f["value"] or 0.0] + list(f["others"]))
    check("F12 the same result at both ends and another one between: -50 and +50 N", len(v) == 2 and
          abs(v[0] + 50) < 0.5 and abs(v[1] - 50) < 0.5, f"{v}: {f['text']}")
    f = look(reach(lambda s, g: 1.0 if x_of(s, g) < 11.0 else 3.0), "geometry:dims:x", 5.0, 20.0, D, 2.0)
    check("F13 a result that jumps over the target: said, with the two values", f["status"] == "runs" and
          len(f["rows"]) <= 13, f"{len(f['rows'])} runs, {f['status']}: {f['text']}")
    f = look(reach(lambda s, g: 1000.0 / x_of(s, g) ** 3), "geometry:dims:x", 9.99, 20.0, D, 1.006)
    check("F14 an end of the range that is the solution is taken", f["status"] == "found" and f["value"] == 9.99,
          f"{f['value']}, {len(f['rows'])} runs: {f['text']}")
    m = reach(lambda s, g: 1.0)
    f = [look(m, "geometry:dims:x", 5.0, 5.0, D, 1.0), look(m, "geometry:dims:x", 5.0, 9.0, D, 0.0),
         look(m, "geometry:dims:x", -5.0, 9.0, D, 1.0)]
    check("F15 a range without a width, a target of 0 and an impossible end are refused before a run",
          all(q["status"] == "refused" for q in f) and not m.calls, f"{[q['text'] for q in f]}; {len(m.calls)} runs")
    f = look(reach(lambda s, g: 1000.0 / x_of(s, g) ** 3, apart=0.1), "geometry:dims:x", 5.0, 20.0, D, 1.0)
    check("F16 a value whose run is not verified is not 'Found'", f["status"] == "unverified" and
          "not verified" in f["text"] and not f["text"].startswith("Found"), f["text"])
    m = reach(lambda s, g: 1000.0 / x_of(s, g) ** 3 * (1.0 - 0.02 * (s.mesh_size or 5.0)))
    f = look(m, "geometry:dims:x", 5.0, 20.0, D, 1.0)
    check("F17 what the element size does to the value found is said: 1.5 times larger elements, 5.6 % lower",
          f["status"] == "found" and not f["sure"] and any("5.6 % lower" in w and "still matters" in w
                                                           for w in f["warnings"]), str(f["warnings"]))
    f = look(reach(lambda s, g: 1.0), "geometry:dims:x", 5.0, 20.0, "max plastic strain", 1.0)
    check("F18 a result the study does not have: said after one run, with the results there are",
          "is not a result" in f["text"] and D in f["text"] and (f["status"] == "error" or len(f["rows"]) == 1),
          f["text"])
    f = look(reach(lambda s, g: x_of(s, g) ** 3 if x_of(s, g) < 12 else 1e9), "geometry:dims:x", 1.0, 20.0, D, 50.0)
    check("F19 a curve with a cliff (a life that becomes unlimited): 50^(1/3)", f["status"] == "found" and
          abs(f["value"] / 50 ** (1 / 3) - 1) < 0.002 and len(f["rows"]) <= 12, f"{f['value']}, {len(f['rows'])} runs")


# --------------------------------------------------------------------------------------- R  rows, CSV, files
def part_r():
    seen = []
    kw = {"on_row": lambda r: seen.append(r["value"])} if hasattr(sw, "find") else {}

    def some(study, geometry):
        v = study.loads[0].value
        if v == 300.0:
            raise RuntimeError("CalculiX: ERROR reading *STEP\nCalculiX stops")
        u = tension(study, geometry)["CalculiX"]
        return {"CalculiX": u} if v == 400.0 else {"CalculiX": u, "FEniCSx": u * (1.05 if v == 200.0 else 1.0)}
    m = Made(some)
    r = run_rows(m, "load:0", [100.0, 200.0, 300.0, 400.0], folder="rows", **kw)
    check("R1 every row has its own verdict: verified, disagree, failed, single; one failed value ends nothing",
          [x["verdict"] for x in r] == ["verified", "disagree", None, "single"] and
          "ERROR reading" in (r[2]["error"] or ""),
          f"{[x['verdict'] for x in r]}, '{r[2]['error']}'")
    check("R2 a value is handed on as soon as it is solved", seen == [100.0, 200.0, 300.0, 400.0], str(seen))
    check("R3 the row says in which result the solvers differ, and by how much",
          any("differ by 4.8 %" in t for t in r[1].get("remarks", [])), str(r[1].get("remarks")))
    left = [os.path.isdir(d) for d in m.folders]
    check("R4 the files of a solved value are cleared, those of a failed one kept", left == [False, False, True, False],
          str(left))
    path = os.path.join(OUT, "rows.csv")
    kw = {"label": "Force (N)"} if hasattr(sw, "find") else {}
    sw.write_csv(r, "load:0", path, **kw)
    t = open(path, encoding="utf-8-sig").read().splitlines()
    check("R5 the CSV file: the parameter's name, verdicts in words, the difference, the remarks, the reason",
          t[0].startswith("Force (N),verdict") and "DISAGREE" in t[2] and "4.76" in t[2] and
          "The solvers differ" in t[2] and "failed" in t[3] and "ERROR reading" in t[3] and "single solver" in t[4] and
          all(f"[{n}]" in t[0] for n in ("CalculiX", "FEniCSx")), " | ".join(t)[:600])
    same = run_rows(reach(lambda s, g: 2.0), "geometry:dims:x", [9.0, 11.0])
    other = run_rows(reach(lambda s, g: s.loads[0].value), "load:0", [1.0, 2.0])
    check("R6 a parameter that changes nothing is noticed", hasattr(sw, "unchanged") and sw.unchanged(same) and
          not sw.unchanged(other))


# --------------------------------------------------------------------------------------- the window
def window():
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QApplication, QMessageBox
    app = QApplication.instance()
    if app is None:
        QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
        app = QApplication(sys.argv[:1])
    if app.platformName() == "offscreen":       # (Qt finds no fonts there on Windows: every letter would be a box)
        from PySide6.QtGui import QFont, QFontDatabase
        for f in ("segoeui.ttf", "segoeuib.ttf", "seguisym.ttf"):
            QFontDatabase.addApplicationFont(os.path.join(os.environ.get("WINDIR", "C:/Windows"), "Fonts", f))
        app.setFont(QFont("Segoe UI", 9))
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    said, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(
            lambda *a, **k: (said.append(str(a[2] if len(a) > 2 else a)), QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    sys.excepthook = lambda t, v, tb: crashes.append(f"{t.__name__}: {v}")

    def pump(sec=0.1, until=None):
        t0 = time.time()
        while time.time() - t0 < sec and not (until and until()):
            app.processEvents()
            time.sleep(0.01)
    return app, pump, said, crashes


def open_study(pump, study, geometry, folder, tess=None):
    """The study in the program's own window page, its part loaded from the made-up block."""
    from solverstudio.gui import structural_ws as wsm
    keep = mesher.run_mesher
    mesher.run_mesher = lambda *a, **k: tess or MESH
    try:
        ws = wsm.StructuralWorkspace(study, copy.deepcopy(geometry), os.path.join(OUT, folder))
        pump(20, lambda: ws.tess is not None)
    finally:
        mesher.run_mesher = keep
    return ws


def part_m():
    """What the mesher and the solvers are asked for, by Run and by the design study."""
    from solverstudio.core import hexmesh
    from solverstudio.modules.shells import study as shs
    from solverstudio.modules.structural import adapt
    _app, pump, said, _crashes = window()
    asked = []

    def plain(o):
        return json.loads(json.dumps(o, sort_keys=True,
                                     default=lambda v: v.tolist() if hasattr(v, "tolist") else str(v)))

    def tets(geometry, mode, size, ratio, out_dir, log=None, size_field=None, curvature=12):
        if mode == "tess":
            return MESH
        asked.append(["tetrahedra", plain(geometry), mode, size, ratio, size_field, curvature])
        return MESH

    def bricks(geometry, size, ratio, out_dir, *a, **k):
        asked.append(["hexahedra", plain(geometry), size, ratio])
        raise RuntimeError("asked")

    def finer(study, geometry, workdir, size, solver=None, target=0.05, passes=4, max_cells=300000, log=None):
        asked.append(["adaptive", plain(geometry), size, solver, target, passes, max_cells])
        raise RuntimeError("asked")

    def sheet(study, geometry, size, out_dir, log=None, curvature=12, min_ratio=0.4):
        asked.append(["shell", plain(geometry), size, curvature, min_ratio])
        raise RuntimeError("asked")

    def solve(name, study, mesh, workdir, log=None):
        d = plain(dataclasses.asdict(study))
        asked.append(["solver", name, d])
        raise RuntimeError("asked")
    ends = [sm.Load("temperature", [5], 20.0, name="Cold"), sm.Load("temperature", [6], 120.0, name="Hot")]
    ply = {"E1": 140.0, "E2": 10.0, "E3": 10.0, "nu12": 0.3, "nu13": 0.3, "nu23": 0.4, "G12": 5.0, "G13": 5.0,
           "G23": 4.0, "density": 1600.0, "layup": [[10.0, 0.0], [10.0, 90.0], [10.0, 90.0], [10.0, 0.0]]}
    face = {"kind": "shell", "faces": [6], "t": 2.0, "ref": "surface", "analysis": "static"}
    side = [sm.Fixture("fixed", [1])]
    fixed = [sm.Fixture("fixed", [5])]
    cases = [("automatic size", bar(mesh_size=0.0)), ("size and smallest element", bar(mesh_size=6.0, mesh_min=1.0)),
             ("30 elements per circle", bar(mesh_circle=30)), ("standard mesher", bar(mesher="standard", mesh_min=1.0)),
             ("curvature mesher", bar(mesher="curvature", mesh_min=1.0, mesh_circle=24)),
             ("draft elements", bar(quadratic=False)), ("hexahedra", bar(element="hex")),
             ("adaptive refinement", bar(adaptive=True, adapt_target=3.0, adapt_passes=2)),
             ("frequency", bar("frequency", n_modes=3)),
             ("buckling", bar("buckling", fixtures=fixed, loads=[sm.Load("force", [6], 100.0, [0, 0, -1], "Push")])),
             ("heat", bar("thermal", fixtures=[], loads=ends)),
             ("thermal stress", bar("thermal_stress", fixtures=fixed, loads=ends)),
             ("composite with plies, automatic size", bar(mesh_size=0.0, ortho=dict(ply), fixtures=fixed)),
             ("composite with plies, size set", bar(mesh_size=3.0, ortho=dict(ply), fixtures=fixed)),
             ("shell, automatic size", bar("shell", mesh_size=0.0, shell=dict(face), fixtures=side)),
             ("shell, standard mesher", bar("shell", mesher="standard", shell=dict(face), fixtures=side))]
    places = ((mesher, "run_mesher", tets), (hexmesh, "run_hexmesher", bricks), (adapt, "refine", finer),
              (shs, "view_mesh", sheet), (solvers, "run", solve))
    keep = [getattr(m_, n_) for m_, n_, _f in places]
    for name, st in cases:
        ws = open_study(pump, st, BOX, "m")
        for m_, n_, f_ in places:
            setattr(m_, n_, f_)
        try:
            asked.clear()
            said.clear()
            ws.run()
            pump(60, lambda: not ws.is_running())
            mine, why = [list(a) for a in asked], list(said)
            asked.clear()
            try:
                sw.run_once(copy.deepcopy(st), copy.deepcopy(BOX), os.path.join(OUT, "m_design"))
            except Exception as e:  # noqa: BLE001 - the made-up mesher and solvers raise once they have been asked
                why.append(f"design study: {type(e).__name__}: {e}")
            theirs = [list(a) for a in asked]
        finally:
            for (m_, n_, _f), f_ in zip(places, keep):
                setattr(m_, n_, f_)
        key = [json.dumps(a, sort_keys=True) for a in mine], [json.dumps(a, sort_keys=True) for a in theirs]
        first = next(([str(x)[:160] for x, y in zip(a, b) if x != y] + [str(y)[:160] for x, y in zip(a, b) if x != y]
                      for a, b in zip(mine, theirs) if a != b), "")
        # (every solver is asked once and side by side: their order says nothing. Before 2026-12-25 the first solver
        # that failed ended the value, so only the first one was asked)
        same = bool(mine) and sorted(key[0]) == sorted(key[1])
        check(f"M  {name}: the design study asks for what Run asks for", same,
              f"{len(mine)} and {len(theirs)} requests" + (f"; differs: {first}" if first else "") +
              (f"; {why[:2]}" if not mine else ""))
        ws.dirty = False
        ws.deleteLater()
        pump(0.05)


def part_w():
    from solverstudio.gui import sweep_gui
    app, pump, said, crashes = window()
    study = bar(fixtures=[sm.Fixture("fixed", [5])], mesh_size=0.0)
    ws = open_study(pump, study, BOX, "w")
    ws.results = []
    d = sweep_gui.DesignStudyDialog(ws)
    d.resize(1100, 760)
    d.show()
    keep = sw.run_once

    def pick(key):
        d.param.setCurrentIndex(d.param.findData(key))

    def run(made, wait=60):
        sw.run_once = made
        d.run()
        pump(wait, lambda: d.guard is None or not d.guard.running)
        pump(0.2)
        return d.summary.text()

    def colour():
        s = d.summary.styleSheet()
        return next((n for n, c in (("green", "#1e7d32"), ("amber", "#b26a00"), ("red", "#c62828")) if c in s), "none")
    try:
        # ---- ranges
        pick("load:0")
        a = (d.lo.value(), d.hi.value())
        pick("mesh_size")
        b = (d.lo.value(), d.hi.value())
        pick("material:nu")
        c = (d.lo.value(), d.hi.value())
        auto = ws.auto_mesh_size()
        shown = d.param.itemText(d.param.findData("mesh_size"))
        check("W1 the range fits the parameter: half to one and a half times its value; the automatic element size, not "
              "the numbers of the force before; Poisson's ratio stays below 0.5",
              a == (500.0, 1500.0) and abs(b[0] / (0.5 * auto) - 1) < 1e-3 and abs(b[1] / (1.5 * auto) - 1) < 1e-3 and
              0 < c[0] < 0.3 < c[1] < 0.5 and "automatic" in shown, f"{a}, {b} for {auto:.4g}, {c}; '{shown}'")
        # ---- a sweep, its rows one by one
        pick("load:0")
        d.mode_sweep.setChecked(True)
        d.list.setText("100, 200, 300")
        grew = []

        class Slow(Made):
            def __call__(self, *a, **k):
                time.sleep(0.4)
                return super().__call__(*a, **k)
        sw.run_once = Slow(tension)
        d.run()
        t0 = time.time()
        while d.guard is not None and d.guard.running and time.time() - t0 < 60:
            pump(0.1)
            grew.append(d.table.rowCount())
        pump(0.2)
        t = d.summary.text()
        check("W2 the rows appear one by one", {1, 2} <= set(grew) and d.table.rowCount() == 3, str(sorted(set(grew))))
        check("W3 three verified values: green, in words", colour() == "green" and "3 runs: 3 VERIFIED" in t,
              f"{colour()}: {t}")
        head = [d.table.horizontalHeaderItem(j).text().replace("\n", " / ") for j in range(d.table.columnCount())]
        check("W4 the table: the parameter's name, the verdict, the remarks, the mean, then every solver",
              head[0].startswith("Force") and head[1:3] == ["verdict", "remarks"] and any(S in h for h in head) and
              any("mean" in h for h in head) and any("CalculiX" in h for h in head), str(head)[:400])
        d.grab().save(os.path.join(OUT, "sweep.png"))
        # ---- stop in the middle
        d.list.setText("100, 200, 300, 400")

        class Stuck(Made):
            def __call__(self, study, geometry, workdir, log=None, **k):
                while study.loads[0].value > 250.0:       # (the third value never ends; its log lines are stop points)
                    time.sleep(0.05)
                    log("  still at it")
                return super().__call__(study, geometry, workdir, log=log, **k)
        sw.run_once = Stuck(tension)
        d.run()
        pump(60, lambda: d.table.rowCount() == 2 or not d.guard.running)
        pump(0.3)
        d.guard.stop()
        pump(0.5)
        t = d.summary.text()
        check("W5 Stop keeps the values that are done", d.table.rowCount() == 2 and len(d.rows) == 2 and
              "2 finished" in t and d.csv_b.isEnabled(), f"{d.table.rowCount()} rows: {t}")
        # ---- values that cannot be
        pick("material:E")
        d.list.setText("100, -5")
        m = reach(lambda s, g: 1.0)
        t = run(m)
        check("W6 a value that cannot be is named at once, without a run", not m.calls and "above zero" in t and
              colour() == "red", f"{colour()}: {t}")
        # ---- a parameter without effect, a row that is not verified
        pick("geometry:dims:x")
        d.list.setText("9, 11")
        t = run(reach(lambda s, g: 1.0))
        check("W7 a parameter that changes nothing is named", "does not matter" in t and colour() == "amber", t)
        pick("load:0")
        d.list.setText("100, 200")
        t = run(reach(lambda s, g: s.loads[0].value, apart=0.1))
        check("W8 rows that are not verified: red and in words", "DISAGREE" in t and "do not use" in t and
              colour() == "red", f"{colour()}: {t}")
        # ---- a load deleted while the dialog is open (2026-12-27: the check for it was lost once already)
        pick("load:0")
        gone, before = study.loads.pop(0), len(said)
        m = reach(lambda s, g: 1.0)
        run(m)
        check("W8b a parameter that is no longer in the study is not run", not m.calls and len(said) == before + 1 and
              "no longer" in said[-1] and d.param.findData("load:0") < 0, str(said[before:]))
        study.loads.append(gone)
        del said[before:]
        d.refresh()
        # ---- the search
        d.mode_find.setChecked(True)
        names = [d.output.itemText(i) for i in range(d.output.count())]
        d.output.setCurrentText(S)
        note = d.out_note.text()
        check("W9 an allowed stress is a target, with a word about fixtures and corners", {S, S_FAR} <= set(names) and
              "every finer mesh" in note and d.out_note.isVisible(), f"{names}: {note}")
        pick("geometry:dims:x")
        d.lo.setValue(2.0)
        d.hi.setValue(20.0)
        d.target.setValue(0.0)
        m = Made(tension)
        t = run(m)
        check("W10 no target given: said, nothing is run", not m.calls and "target above zero" in t, t)
        d.output.setCurrentText(D)
        d.target.setValue(0.01)
        t = run(reach(lambda s, g: 1.0 / g["dims"]["x"] ** 3))
        check("W11 found: green, the value, and what the mesh does", t.startswith("Found Dimension x (mm) = 4.64") and
              colour() == "green" and "1.5 times larger" in t, f"{colour()}: {t}")
        lines = [ln.get_label() for ln in d.fig.axes[0].lines]
        check("W12 the chart shows the target and the value found, on the result that was searched for",
              {"target", "found"} <= set(lines) and d.plot_out.currentText() == D,
              f"{lines}, {d.plot_out.currentText()}")
        t = run(reach(lambda s, g: 1.0 / g["dims"]["x"] ** 3 if g["dims"]["x"] < 4 else 1.0))
        check("W13 not reached: not green, and the runs are in the table", colour() in ("amber", "red") and
              d.table.rowCount() >= 3 and not t.startswith("Found"), f"{colour()}, {d.table.rowCount()} rows: {t}")
        P = MESH.nodes
        rim = int(np.argmin(np.linalg.norm(P - [5.0, 5.0, 0.0], axis=1)))

        def spike(s, g):
            u = tension(s, g)["CalculiX"].copy()
            u[rim] += [1e-4, 1e-4, 0.0]
            return {"CalculiX": u, "FEniCSx": u.copy()}
        d.output.setCurrentText(S)
        d.target.setValue(30.0)
        t = run(Made(spike))
        check("W14 found for a peak at a fixture: amber, and it says so", colour() == "amber" and
              t.startswith("Found") and "edge of a fixture" in t, f"{colour()}: {t}")
        d.grab().save(os.path.join(OUT, "find.png"))
        check("W  no message box and no crash on the way", not said and not crashes, f"{said[:3]} {crashes[:3]}")
    finally:
        sw.run_once = keep
        d.close()


def end(code):
    """End now. (os._exit lets every loaded library clean up first; with Qt and VTK in one process that did not come to
    an end once, 2026-12-25.)"""
    import ctypes
    sys.stdout.flush()
    if os.name == "nt":
        k = ctypes.WinDLL("kernel32")
        k.TerminateProcess(ctypes.c_void_p(k.GetCurrentProcess()), code)
    os._exit(code)


def main():
    global MESH
    parts = [a.upper() for a in sys.argv[1:]] or ["P", "B", "T", "F", "R", "M", "W"]
    os.makedirs(OUT, exist_ok=True)
    os.environ["SOLVERSTUDIO_RECOVERY"] = os.path.join(OUT, "recovery")
    MESH = block(BOX["dims"], (2, 2, 8), True, os.path.join(OUT, "block.npz"))
    import traceback
    for k, f in (("P", part_p), ("B", part_b), ("T", part_t), ("F", part_f), ("R", part_r), ("M", part_m),
                 ("W", part_w)):
        if k in parts:
            t0 = time.time()
            try:
                f()
            except Exception as e:  # noqa: BLE001 - a part that cannot run is a failed part, the next one still runs
                traceback.print_exc()
                check(f"{k}  part {k} ran to its end", False, f"{type(e).__name__}: {e}")
            print(f"      ({time.time() - t0:.0f} s)", flush=True)
    print(f"\n{tests - len(fails)} of {tests} passed" + (f"; FAILED: {fails}" if fails else " - ALL PASS"), flush=True)
    end(1 if fails else 0)


if __name__ == "__main__":
    main()
