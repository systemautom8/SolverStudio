"""Shell study through the structural framework (no window): issues, solver list, view mesh, every solver, verdict.

H1 static strip (box 200 x 20 x 2, nu 0): end face held, force on the free end face -> VERIFIED, tip deflection within
   1.5 % of beam theory on every solver, display mesh = 2 layers of the mid-surface nodes, stress on both layers
H2 frequency: first bending frequency of the clamped strip vs beam theory (1.875^2 / 2 pi sqrt(EI / rho A L^4)), 2 %
H3 buckling: end compression -> Euler load pi^2 EI / 4 L^2 (Elmer left out: no buckling in its shell solver), 2 %
H4 issues: no faces, no thickness, an unsupported load are refused with a message

    python tests/check_shells_study.py
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.modules.structural import model as sm, solvers  # noqa: E402
from solverstudio.modules.shells import study as shs  # noqa: E402
from tests.bench_shells_cad import face_centres, near  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "shells_study")
GEO = {"kind": "box", "dims": {"x": 200, "y": 20, "z": 2}}
MAT = {"E": 210.0, "nu": 0.0, "density": 7850.0, "name": "Steel"}
E, L, b, t = 210000.0, 200.0, 20.0, 2.0
I = b * t ** 3 / 12
fails = []


def ok(name, cond, msg=""):
    print(f"  {'PASS' if cond else 'FAIL'} {name} {msg}")
    if not cond:
        fails.append(name)


def run_study(st, tag):
    names = solvers.available_for(st)
    m = shs.view_mesh(st, GEO, 2.0, os.path.join(OUT, tag, "mesh"), log=print)
    res = [solvers.run(n, st, m, os.path.join(OUT, tag, n)) for n in names]
    v = solvers.verdict(st, res)
    return names, m, res, v


F = face_centres(GEO)
top, x0, x1 = near(F, [0, 0, 2]), near(F, [-100, 0, 1]), near(F, [100, 0, 1])

# H1
st = sm.StructStudy(name="Shell static", type="shell", material=MAT,
                    shell={"faces": [top], "t": t, "ref": "mid", "analysis": "static"},
                    fixtures=[sm.Fixture("fixed", [x0])], loads=[sm.Load("force", [x1], 1.0, [0, 0, -1])])
ok("H1 no issues", shs.issues(st) == [], str(shs.issues(st)))
names, m, res, v = run_study(st, "H1")
print("  solvers:", names, "verdict:", v[0], f"worst {v[3] * 100:.2f} %")
ok("H1 three solvers", len(names) == 3, str(names))
ok("H1 verified", v[0] == "verified", v[0])
n = m.shell_n
ok("H1 display mesh = 2 layers", len(m.nodes) == 2 * n and len(m.tets) > 0, f"{len(m.nodes)} nodes, {len(m.tets)} tets")
ex = L ** 3 / (3 * E * I)
for r in res:
    tip = np.flatnonzero(np.abs(m.nodes[:, 0] - 100) < 1e-6)
    w = -float(r.disp[tip, 2].mean())
    ok(f"H1 {r.solver} tip", abs(w / ex - 1) < 0.015, f"{w:.5f} vs {ex:.5f} ({(w / ex - 1) * 100:+.2f} %)")
    if r.vm is not None:
        ok(f"H1 {r.solver} stress on both layers", r.vm.shape == (2 * n,) and np.isfinite(r.vm).all())

# H2
st2 = sm.StructStudy(name="Shell modes", type="shell", material=MAT,
                     shell={"faces": [top], "t": t, "ref": "mid", "analysis": "frequency", "n_modes": 4},
                     fixtures=[sm.Fixture("fixed", [x0])])
names, m, res, v = run_study(st2, "H2")
fex = 1.875104 ** 2 / (2 * math.pi) * math.sqrt(E * I / (7.85e-9 * b * t * L ** 4))
print("  solvers:", names, "verdict:", v[0])
for r in res:
    ok(f"H2 {r.solver} f1", abs(r.freqs[0] / fex - 1) < 0.02, f"{r.freqs[0]:.4f} vs {fex:.4f} Hz")
ok("H2 verified", v[0] == "verified", v[0])

# H3
st3 = sm.StructStudy(name="Shell buckling", type="shell", material=MAT,
                     shell={"faces": [top], "t": t, "ref": "mid", "analysis": "buckling", "n_modes": 2},
                     fixtures=[sm.Fixture("fixed", [x0])], loads=[sm.Load("force", [x1], 1.0, [-1, 0, 0])])
names, m, res, v = run_study(st3, "H3")
pex = math.pi ** 2 * E * I / (4 * L ** 2)
print("  solvers:", names, "verdict:", v[0])
ok("H3 no Elmer", "Elmer" not in names, str(names))
for r in res:
    ok(f"H3 {r.solver} Euler", abs(r.factors[0] / pex - 1) < 0.02, f"{r.factors[0]:.3f} vs {pex:.3f} N")
ok("H3 verified", v[0] == "verified", v[0])

# H4
bad = sm.StructStudy(type="shell", material=MAT, shell={"faces": [], "t": 0}, loads=[sm.Load("temperature", [x1], 1)])
iss = shs.issues(bad)
ok("H4 refused", len(iss) >= 3 and solvers.available_for(bad) == [], str(iss))

print("ALL PASS" if not fails else "FAILED: " + " ".join(fails))
sys.exit(1 if fails else 0)
