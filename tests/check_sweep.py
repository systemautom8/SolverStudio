"""Design studies (P2) without the window, against exact scaling laws.

W1 box cantilever 100 x 10 x 10 (static, quadratic tetrahedra): sweep the end force 100 / 200 / 400 N -> every row
   VERIFIED, max displacement exactly proportional (linear study: ratios 2 and 4 within 1e-6)
W2 sweep E 100 / 200 GPa -> displacement halves (within 1e-6)
W3 sweep the box height z 8 / 10 / 12 mm -> displacement ~ 1 / h^3 within 3 % (shear and mesh: not exact)
W4 shell strip (200 x 20 x 2, nu 0): sweep the thickness 1.5 / 2 / 3 mm -> tip ~ 1 / t^3 within 1 % (shell theory exact)
W5 search: the shell thickness for a 1.0 mm tip deflection under 1 N -> t* = (L^3 / (3 E b / 12 x 1.0))^(1/3)
   within 0.5 %, in at most 8 solves
W6 CSV written with a column per output and solver; a failing value (E = 0) gives an error row, the sweep goes on

    python tests/check_sweep.py
"""
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.modules import sweep as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from tests.bench_shells_cad import face_centres, near  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "sweep")
fails = []


def ok(name, cond, msg=""):
    print(f"  {'PASS' if cond else 'FAIL'} {name} {msg}", flush=True)
    if not cond:
        fails.append(name)


MAT = {"E": 200.0, "nu": 0.3, "density": 7850.0, "name": "Steel"}
geo = {"kind": "box", "dims": {"x": 10, "y": 10, "z": 100}}
F = face_centres(geo)
bot, top = near(F, [0, 0, 0]), near(F, [0, 0, 100])
st = sm.StructStudy(name="Cantilever", type="static", material=MAT, mesh_size=3.0,
                    fixtures=[sm.Fixture("fixed", [bot])], loads=[sm.Load("force", [top], 100.0, [1, 0, 0], "Force")])
keys = [k for k, _l, _v in sw.parameters(st, geo)]
ok("W0 parameters", {"load:0", "material:E", "geometry:dims:z", "mesh_size"} <= set(keys), str(keys))
D = "max displacement (mm)"
rows = sw.sweep(st, geo, "load:0", [100, 200, 400], os.path.join(OUT, "W1"), log=print)
u = [sw.mean_output(r, D) for r in rows]
ok("W1 force sweep: verified, linear", all(r["verdict"] == "verified" for r in rows) and
   abs(u[1] / u[0] - 2) < 1e-6 and abs(u[2] / u[0] - 4) < 1e-6, f"{u} {[r['verdict'] for r in rows]}")
rows = sw.sweep(st, geo, "material:E", [100, 200], os.path.join(OUT, "W2"), log=print)
u2 = [sw.mean_output(r, D) for r in rows]
ok("W2 E sweep halves", abs(u2[0] / u2[1] - 2) < 1e-6, str(u2))
st3 = sm.StructStudy(name="Cantilever", type="static", material=MAT, mesh_size=2.0,
                     fixtures=[sm.Fixture("fixed", [bot])], loads=[sm.Load("force", [top], 100.0, [0, 0, 1], "F")])
geo3 = {"kind": "box", "dims": {"x": 100, "y": 10, "z": 10}}
F3 = face_centres(geo3)
x0, x1 = near(F3, [-50, 0, 5]), near(F3, [50, 0, 5])
st3.fixtures, st3.loads = [sm.Fixture("fixed", [x0])], [sm.Load("force", [x1], 100.0, [0, 0, 1], "F")]
rows = sw.sweep(st3, geo3, "geometry:dims:z", [8, 10, 12], os.path.join(OUT, "W3"), log=print)
u3 = [sw.mean_output(r, D) for r in rows]
r1, r2 = u3[0] / u3[1], u3[2] / u3[1]
ok("W3 height sweep ~ 1/h^3", abs(r1 / (10 / 8) ** 3 - 1) < 0.03 and abs(r2 / (10 / 12) ** 3 - 1) < 0.03,
   f"ratios {r1:.4f} / {(10 / 8) ** 3:.4f}, {r2:.4f} / {(10 / 12) ** 3:.4f}")
gs = {"kind": "box", "dims": {"x": 200, "y": 20, "z": 2}}
Fs = face_centres(gs)
topf, s0, s1 = near(Fs, [0, 0, 2]), near(Fs, [-100, 0, 1]), near(Fs, [100, 0, 1])
mat0 = dict(MAT, E=210.0, nu=0.0)
sts = sm.StructStudy(name="Strip", type="shell", material=mat0, mesh_size=2.0,
                     shell={"kind": "shell", "faces": [topf], "t": 2.0, "ref": "surface", "analysis": "static"},
                     fixtures=[sm.Fixture("fixed", [s0])], loads=[sm.Load("force", [s1], 1.0, [0, 0, -1], "F")])
rows = sw.sweep(sts, gs, "shell:t", [1.5, 2.0, 3.0], os.path.join(OUT, "W4"), log=print)
u4 = [sw.mean_output(r, D) for r in rows]
ex4 = [200.0 ** 3 / (3 * 210000.0 * 20 * t ** 3 / 12) for t in (1.5, 2.0, 3.0)]
ok("W4 shell thickness sweep vs exact", all(abs(a / b - 1) < 0.01 for a, b in zip(u4, ex4)) and
   all(r["verdict"] == "verified" for r in rows), f"{[round(x, 5) for x in u4]} vs {[round(x, 5) for x in ex4]}")
tstar = (200.0 ** 3 / (3 * 210000.0 * 20 / 12 * 1.0)) ** (1 / 3)
x, srows, conv = sw.search(sts, gs, "shell:t", 1.0, 4.0, D, 1.0, os.path.join(OUT, "W5"), tol=0.002, max_runs=8,
                           log=print)
ok("W5 search for 1 mm", conv and abs(x / tstar - 1) < 0.005 and len(srows) <= 8,
   f"t = {x:.5f} vs {tstar:.5f} after {len(srows)} solves")
rows = sw.sweep(st, geo, "material:E", [200, 0.0], os.path.join(OUT, "W6"), log=print)
path = sw.write_csv(rows, "material:E", os.path.join(OUT, "W6.csv"))
txt = open(path, encoding="utf-8").read()
ok("W6 CSV and an error row", rows[0]["error"] is None and rows[1]["error"] is not None and D in txt
   and "CalculiX" in txt, f"errors {[r['error'] for r in rows]}")
print("ALL PASS" if not fails else "FAILED: " + " ".join(fails))
sys.exit(1 if fails else 0)
