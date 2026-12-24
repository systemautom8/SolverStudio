"""Frame study (beams from solid members) through the structural framework, no window.

R1 L-frame (bench_frames F1 geometry), static: VERIFIED; free-end deflection within 1 % of Euler-Bernoulli; the
   largest beam stress (axial + bending, at the column root) within 2 % of P Lb c / I + P / A on the solvers that
   give rotations (Kratos, Elmer); display mesh = the two bars
R2 frequency: the first two modes VERIFIED across the solvers
R3 buckling: a 20 x 20 x 500 column fixed at the base, pushed at the top: Euler pi^2 EI / 4 L^2 within 2 %

    python tests/check_frames_study.py
"""
import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.modules.structural import model as sm, solvers  # noqa: E402
from solverstudio.modules.shells import study as shs  # noqa: E402
from tests.bench_frames import write_step, near  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "frames_study")
os.makedirs(os.path.join(ROOT, "tests", "_out", "frames"), exist_ok=True)
MAT = {"E": 210.0, "nu": 0.3, "density": 7850.0, "name": "Steel"}
E = 210000.0
fails = []


def ok(name, cond, msg=""):
    print(f"  {'PASS' if cond else 'FAIL'} {name} {msg}", flush=True)
    if not cond:
        fails.append(name)


def go(st, geo, tag):
    names = solvers.available_for(st)
    m = shs.view_mesh(st, geo, 10.0, os.path.join(OUT, tag, "mesh"), log=print)
    res = []
    for n in names:
        try:
            res.append(solvers.run(n, st, m, os.path.join(OUT, tag, n)))
        except RuntimeError as e:
            print("  ", str(e)[:200])
    return m, res, solvers.verdict(st, res)


path, F = write_step("lframe", boxes=[(0, 0, 0, 20, 20, 500), (20, 0, 480, 400, 20, 20)])
geo = {"kind": "file", "path": path}
base, tipf = near(F, [10, 10, 0]), near(F, [420, 10, 490])
st = sm.StructStudy(name="Frame", type="shell", material=MAT, shell={"kind": "frame", "analysis": "static"},
                    fixtures=[sm.Fixture("fixed", [base])], loads=[sm.Load("force", [tipf], 10.0, [0, 0, -1])])
ok("R1 no issues", shs.issues(st) == [], str(shs.issues(st)))
m, res, v = go(st, geo, "R1")
I, A, P, Lb, h = 20 ** 4 / 12, 400.0, 10.0, 410.0, 490.0
ex = P * Lb ** 3 / (3 * E * I) + P * Lb ** 2 * h / (E * I) + P * h / (E * A)
smax = P * Lb * 10 / I + P / A
print("  verdict", v[0], [r.solver for r in res])
ok("R1 verified", v[0] == "verified", v[0])
tipn = np.flatnonzero(np.linalg.norm(m.nodes - [420, 10, 490], axis=1) < 15)
for r in res:
    w = -float(r.disp[tipn, 2].mean())
    ok(f"R1 {r.solver} free end", abs(w / ex - 1) < 0.01, f"{w:.5f} vs {ex:.5f}")
    if r.vm is not None:
        ok(f"R1 {r.solver} root stress", abs(float(r.vm.max()) / smax - 1) < 0.02, f"{float(r.vm.max()):.4f} vs {smax:.4f}")
ok("R1 stress from 2 solvers", sum(r.vm is not None for r in res) >= 2, str([r.vm is not None for r in res]))

st2 = sm.StructStudy(name="Frame modes", type="shell", material=MAT,
                     shell={"kind": "frame", "analysis": "frequency", "n_modes": 2}, fixtures=[sm.Fixture("fixed", [base])])
m, res, v = go(st2, geo, "R2")
print("  ", [(r.solver, [round(f, 3) for f in r.freqs]) for r in res])
ok("R2 verified", v[0] == "verified" and len(res) >= 2, v[0])

path3, F3 = write_step("column", boxes=[(0, 0, 0, 20, 20, 500)])
geo3 = {"kind": "file", "path": path3}
st3 = sm.StructStudy(name="Column", type="shell", material=MAT, shell={"kind": "frame", "analysis": "buckling", "n_modes": 2},
                     fixtures=[sm.Fixture("fixed", [near(F3, [10, 10, 0])])],
                     loads=[sm.Load("force", [near(F3, [10, 10, 500])], 1.0, [0, 0, -1])])
m, res, v = go(st3, geo3, "R3")
pex = math.pi ** 2 * E * I / (4 * 500.0 ** 2)
for r in res:
    ok(f"R3 {r.solver} Euler", abs(r.factors[0] / pex - 1) < 0.02, f"{r.factors[0]:.2f} vs {pex:.2f}")
ok("R3 verified", v[0] == "verified", v[0])
print("ALL PASS" if not fails else "FAILED: " + " ".join(fails))
sys.exit(1 if fails else 0)
