"""Shells meshed from CAD faces (P1): the whole chain the program runs - face picks -> mid-surface shell mesh ->
fixtures / loads from face picks -> CalculiX, Kratos, Elmer.

C1 strip 200 x 20 x 2 mm (nu 0) clamped at one end face, against beam theory:
   a pressure on the picked (top) face, the same pressure on the OPPOSITE face (the sign must flip), a force on the
   free end face: tip deflections 12 p L^4 / 8 E t^3 and F L^3 / 3 E I
C2 L-bracket bent sheet (2 mm, legs 100 and 50 mm, 30 wide; a STEP file): picked faces = the two outer faces, held at
   the end face of the long leg, a force on the end face of the short leg; against the same part meshed in
   quadratic tetrahedra (CalculiX solid model, 3 elements through the thickness): load-point deflection, limit 4 %
   (the shell model overlaps the material at the corner)
C3 the same bracket's first two natural frequencies, shells vs the solid model (CalculiX), limit 3 %

    python tests/bench_shells_cad.py [C1 C2 C3]
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.modules.shells import cad  # noqa: E402
from solverstudio.modules.shells.run import run_all, available  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "shells_cad")
RESULTS = []
MAT = {"E": 210.0, "nu": 0.3, "density": 7850.0, "name": "Steel"}


def check(case, what, vals, ref, tol):
    ok = True
    for s, v in vals.items():
        err = (v - ref) / ref * 100
        good = abs(err) <= tol
        ok &= good
        print(f"  {case} {what:40s} {s:9s} {v:12.6g}  ref {ref:12.6g}  {err:+7.2f} %  {'PASS' if good else 'FAIL'} "
              f"(limit {tol} %)")
        RESULTS.append({"case": case, "what": what, "solver": s, "value": v, "ref": ref, "err_pct": err,
                        "limit": tol, "pass": bool(good)})
    return ok


def face_centres(geo):
    import gmsh
    from solverstudio.core.mesher import _build
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("q")
    _build(gmsh, geo)
    gmsh.model.occ.synchronize()
    F = {f: np.array(gmsh.model.occ.getCenterOfMass(2, f)) for _d, f in gmsh.model.getEntities(2)}
    gmsh.finalize()
    return F


def near(F, p):
    return min(F, key=lambda f: np.linalg.norm(F[f] - np.asarray(p, float)))


def c1():
    geo = {"kind": "box", "dims": {"x": 200, "y": 20, "z": 2}}
    F = face_centres(geo)
    top, bot, x0, x1 = near(F, [0, 0, 2]), near(F, [0, 0, 0]), near(F, [-100, 0, 1]), near(F, [100, 0, 1])
    E, t, L = 210000.0, 2.0, 200.0
    I = 20 * t ** 3 / 12
    mat = dict(MAT, nu=0.0)
    ok = True
    for name, loads, ex in (
            ("pressure on the picked face", [{"kind": "pressure", "faces": [top], "value": 1e-4}],
             -12 * 1e-4 * L ** 4 / (8 * E * t ** 3)),
            ("pressure on the opposite face", [{"kind": "pressure", "faces": [bot], "value": 1e-4}],
             12 * 1e-4 * L ** 4 / (8 * E * t ** 3)),
            ("force on the end face", [{"kind": "force", "faces": [x1], "value": 1.0, "direction": [0, 0, -1]}],
             -L ** 3 / (3 * E * I))):
        wd = os.path.join(OUT, "C1_" + name.split()[-2])
        d = cad.build(geo, [top], t, 4.0, [{"kind": "fixed", "faces": [x0]}], loads, wd)
        r = run_all(cad.to_model(d, mat), wd)
        tip = np.flatnonzero(np.abs(d["nodes"][:, 0] - 100) < 1e-6)
        ok &= check("C1", f"tip deflection, {name}", {s: float(x.disp[tip, 2].mean()) for s, x in r.items()}, ex, 1.5)
    return ok


def bracket_step():
    """L-bracket, legs 100 (x) and 50 (z) mm from the outer corner at the origin, 30 mm wide (y), 2 mm thick."""
    import gmsh
    path = os.path.join(OUT, "bracket.step")
    if os.path.exists(path):
        return path
    os.makedirs(OUT, exist_ok=True)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("b")
    o = gmsh.model.occ
    a = o.addBox(0, 0, 0, 100, 30, 2)
    b = o.addBox(0, 0, 0, 2, 30, 50)
    o.fuse([(3, a)], [(3, b)])
    o.synchronize()
    gmsh.write(path)
    gmsh.finalize()
    return path


def bracket_setup():
    geo = {"kind": "file", "path": bracket_step()}
    F = face_centres(geo)
    outer = [near(F, [51, 15, 0]), near(F, [0, 15, 25])]       # bottom of the long leg, outside of the short leg
    end_long, end_short = near(F, [100, 15, 1]), near(F, [1, 15, 50])
    return geo, outer, end_long, end_short


def solid_reference(geo, end_long, end_short, kind):
    """CalculiX on quadratic tetrahedra (3 elements through the 2 mm sheet)."""
    from solverstudio.core import mesher
    from solverstudio.modules.structural import model as sm, solvers
    mesh = mesher.run_mesher(geo, "mesh2", 0.67, 0.5, os.path.join(OUT, "solid_mesh"), curvature=0)
    st = sm.StructStudy(name="solid", type=kind, material=MAT, n_modes=4,
                        fixtures=[sm.Fixture("fixed", [end_long])],
                        loads=[sm.Load("force", [end_short], 10.0, [1.0, 0.0, 0.0])] if kind == "static" else [])
    r = solvers.run("CalculiX", st, mesh, os.path.join(OUT, f"solid_{kind}"))
    return mesh, r


def c2():
    geo, outer, end_long, end_short = bracket_setup()
    wd = os.path.join(OUT, "C2")
    d = cad.build(geo, outer, 2.0, 3.0, [{"kind": "fixed", "faces": [end_long]}],
                  [{"kind": "force", "faces": [end_short], "value": 10.0, "direction": [1, 0, 0]}], wd)
    r = run_all(cad.to_model(d, MAT), wd)
    mesh, rs = solid_reference(geo, end_long, end_short, "static")
    top = mesh.face_nodes([end_short])
    ref = float(rs.disp[top, 0].mean())
    tip = np.flatnonzero(np.abs(d["nodes"][:, 2] - 50) < 1e-6)
    print(f"  C2 solid model: {len(mesh.nodes):,} nodes; shell model: {len(d['nodes']):,} nodes, mid-surface corner "
          f"at x = {d['nodes'][:, 0].min():.3f} mm")
    return check("C2", "load-point deflection X (mm)", {s: float(x.disp[tip, 0].mean()) for s, x in r.items()}, ref,
                 4.0)


def c3():
    geo, outer, end_long, end_short = bracket_setup()
    wd = os.path.join(OUT, "C3")
    d = cad.build(geo, outer, 2.0, 3.0, [{"kind": "fixed", "faces": [end_long]}], [], wd)
    r = run_all(cad.to_model(d, MAT, analysis="frequency", n_modes=4), wd)
    _mesh, rs = solid_reference(geo, end_long, end_short, "frequency")
    ok = True
    for k in range(2):
        ok &= check("C3", f"bracket frequency {k + 1} (Hz)", {s: float(x.freqs[k]) for s, x in r.items()},
                    float(rs.freqs[k]), 3.0)
    return ok


CASES = {"C1": c1, "C2": c2, "C3": c3}

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    print("solvers:", available())
    bad = []
    for c in sys.argv[1:] or list(CASES):
        t0 = time.time()
        try:
            ok = CASES[c]()
        except Exception as e:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            print(f"  {c} ERROR {e}")
            ok = False
        print(f"{c}: {'PASS' if ok else 'FAIL'} ({time.time() - t0:.0f} s)")
        if not ok:
            bad.append(c)
    with open(os.path.join(OUT, "bench_shells_cad.json"), "w") as fh:
        json.dump(RESULTS, fh, indent=1)
    print("ALL PASS" if not bad else "FAILED: " + " ".join(bad))
    sys.exit(1 if bad else 0)
