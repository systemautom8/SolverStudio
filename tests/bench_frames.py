"""Beams from the solid members of a CAD frame (P1): axis, joints and section measured from the CAD, solved on
CalculiX (standard profiles), Kratos and Elmer.

F1 L-frame of two 20 x 20 bars: base fixed, 10 N down on the free end face. Exact (Euler-Bernoulli on the axes,
   rigid joint): P Lb^3 / 3EI + P Lb^2 h / EI + P h / EA. Section recognised as a 20 x 20 rectangle; J measured
   against the exact series value 0.1406 a^4 (Timoshenko & Goodier)
F2 portal frame of pipes 30 x 2 (two columns 600, beam 800 between their faces): bases fixed, 100 N sideways on a
   column top face. Exact: the frame solved with the slope-deflection (stiffness) method on the axes - one
   Euler-Bernoulli element per member is exact for end loads - sway at the loaded joint
F3 unequal angle 40 x 25 x 3 cantilever, 500 long: a general (open) section - CalculiX left out. Principal second
   moments vs the closed-form values of the angle, load along principal axis 2: tip deflection P L^3 / 3 E I2
   along it

    python tests/bench_frames.py [F1 F2 F3]
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.modules.shells import members  # noqa: E402
from solverstudio.modules.shells.run import run_all, available  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "frames")
MAT = {"E": 210.0, "nu": 0.3, "density": 7850.0}
E = 210000.0
RESULTS = []


def check(case, what, vals, ref, tol):
    ok = True
    for s, v in vals.items():
        err = (v - ref) / ref * 100
        good = abs(err) <= tol
        ok &= good
        print(f"  {case} {what:42s} {s:9s} {v:12.6g}  exact {ref:12.6g}  {err:+7.3f} %  {'PASS' if good else 'FAIL'} "
              f"(limit {tol} %)")
        RESULTS.append({"case": case, "what": what, "solver": s, "value": v, "ref": ref, "err_pct": err,
                        "pass": bool(good)})
    return ok


def write_step(name, boxes=(), pipes=(), poly=None):
    import gmsh
    path = os.path.join(OUT, name + ".step")
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add(name)
    o = gmsh.model.occ
    for b in boxes:
        o.addBox(*b)
    for (p, ax, R, t) in pipes:
        a = o.addCylinder(*p, *ax, R)
        c = o.addCylinder(*p, *ax, R - t)
        o.cut([(3, a)], [(3, c)])
    if poly is not None:
        pts, L = poly
        ids = [o.addPoint(x, y, 0) for x, y in pts]
        ls = [o.addLine(ids[i], ids[(i + 1) % len(ids)]) for i in range(len(ids))]
        s = o.addPlaneSurface([o.addCurveLoop(ls)])
        o.extrude([(2, s)], 0, 0, L)
    o.synchronize()
    gmsh.write(path)
    gmsh.finalize()
    # face tags as the program sees them: of the STEP file read back (writing and reading renumbers the faces)
    from tests.bench_shells_cad import face_centres
    return path, face_centres({"kind": "file", "path": path})


def near(F, p):
    return min(F, key=lambda f: np.linalg.norm(F[f] - np.asarray(p, float)))


def f1():
    path, F = write_step("lframe", boxes=[(0, 0, 0, 20, 20, 500), (20, 0, 480, 400, 20, 20)])
    d = members.build({"kind": "file", "path": path}, [], 10.0, [{"kind": "fixed", "faces": [near(F, [10, 10, 0])]}],
                      [{"kind": "force", "faces": [near(F, [420, 10, 490])], "value": 10.0, "direction": [0, 0, -1]}],
                      os.path.join(OUT, "F1"))
    r = run_all(members.to_model(d, MAT), os.path.join(OUT, "F1"))
    I, A, P, Lb, h = 20 ** 4 / 12, 400.0, 10.0, 410.0, 490.0
    ex = P * Lb ** 3 / (3 * E * I) + P * Lb ** 2 * h / (E * I) + P * h / (E * A)
    tip = int(np.argmin(np.linalg.norm(d["nodes"] - [420, 10, 490], axis=1)))
    sec = d["members"][0]["section"]
    ok = check("F1", "rectangle recognised; J vs 0.1406 a^4 (series)", {"section": sec["J"]},
               0.140577 * 20 ** 4, 0.2) and sec.get("as", {}).get("shape") == "rect"
    ok &= check("F1", "free-end deflection (mm)", {s: float(-x.disp[tip, 2]) for s, x in r.items()}, ex, 1.0)
    return ok and len(r) == 2 and "CalculiX" not in r       # rectangles: Kratos + Elmer (run.supports)


def portal_exact(h, L, Ic, Ib, Ac, Ab, H, stub=0.0):
    """Plane frame, fixed bases, rigid joints; H at the top E of a stub of length `stub` above joint B (column 1
    continues above the beam to its top face, where the load is). Direct stiffness with one exact Euler-Bernoulli
    element per member (axial included). Returns the horizontal displacement of B."""
    def k_el(EA, EI, Le, c, s):
        k = np.array([[EA / Le, 0, 0, -EA / Le, 0, 0],
                      [0, 12 * EI / Le ** 3, 6 * EI / Le ** 2, 0, -12 * EI / Le ** 3, 6 * EI / Le ** 2],
                      [0, 6 * EI / Le ** 2, 4 * EI / Le, 0, -6 * EI / Le ** 2, 2 * EI / Le],
                      [-EA / Le, 0, 0, EA / Le, 0, 0],
                      [0, -12 * EI / Le ** 3, -6 * EI / Le ** 2, 0, 12 * EI / Le ** 3, -6 * EI / Le ** 2],
                      [0, 6 * EI / Le ** 2, 2 * EI / Le, 0, -6 * EI / Le ** 2, 4 * EI / Le]])
        T = np.zeros((6, 6))
        R = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
        T[:3, :3] = T[3:, 3:] = R
        return T.T @ k @ T
    X = np.array([[0, 0], [0, h], [L, h], [L, 0], [0, h + stub]], float)      # A, B, C, D, E (stub top)
    K = np.zeros((15, 15))
    els = [(0, 1, E * Ac, E * Ic), (1, 2, E * Ab, E * Ib), (2, 3, E * Ac, E * Ic)]
    if stub > 0:
        els.append((1, 4, E * Ac, E * Ic))
    for (i, j, EA, EI) in els:
        dx = X[j] - X[i]
        Le = np.linalg.norm(dx)
        ke = k_el(EA, EI, Le, dx[0] / Le, dx[1] / Le)
        ids = [3 * i, 3 * i + 1, 3 * i + 2, 3 * j, 3 * j + 1, 3 * j + 2]
        K[np.ix_(ids, ids)] += ke
    free = [3, 4, 5, 6, 7, 8] + ([12, 13, 14] if stub > 0 else [])
    f = np.zeros(15)
    f[12 if stub > 0 else 3] = H
    u = np.linalg.solve(K[np.ix_(free, free)], f[free])
    return u[0]


def f2():
    R, t, hcol, span = 15.0, 2.0, 600.0, 800.0
    # columns along z at x = 0 and x = span + 2R (axes), beam along x between the columns' faces, at the top
    xs = (0.0, span + 2 * R)
    pipes = [((xs[0], 0, 0), (0, 0, hcol), R, t), ((xs[1], 0, 0), (0, 0, hcol), R, t),
             ((xs[0] + R, 0, hcol - R), (span, 0, 0), R, t)]
    path, F = write_step("portal", pipes=pipes)
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.open(path)
    tops, bases = [], []
    for _d, f in gmsh.model.getEntities(2):
        c = np.array(gmsh.model.occ.getCenterOfMass(2, f))
        A = gmsh.model.occ.getMass(2, f)
        if A < np.pi * R ** 2:                                      # the annular end faces
            (bases if abs(c[2]) < 1e-6 else tops if abs(c[2] - hcol) < 1e-6 else []).append((f, c))
    gmsh.finalize()
    base_f = [f for f, _c in bases]
    top0 = min(tops, key=lambda fc: abs(fc[1][0] - xs[0]))[0]
    d = members.build({"kind": "file", "path": path}, [], 20.0, [{"kind": "fixed", "faces": base_f}],
                      [{"kind": "force", "faces": [top0], "value": 100.0, "direction": [1, 0, 0]}],
                      os.path.join(OUT, "F2"))
    r = run_all(members.to_model(d, MAT), os.path.join(OUT, "F2"))
    sec = d["members"][0]["section"]
    A = math.pi * (R ** 2 - (R - t) ** 2)
    I = math.pi * ((2 * R) ** 4 - (2 * R - 2 * t) ** 4) / 64
    joint = int(np.argmin(np.linalg.norm(d["nodes"] - [xs[0], 0, hcol - R], axis=1)))
    hj = float(d["nodes"][joint, 2])
    ex = portal_exact(hj, xs[1] - xs[0], I, I, A, A, 100.0, stub=hcol - hj)
    print(f"  F2 {len(d['members'])} members, {int(d['joints'])} joints; joint at z = {hj:.3f} mm; section "
          f"{sec.get('as')}")
    # the load is on the column's top face, a stub of hcol - hj above the joint: it is part of the exact model
    ok = sec.get("as", {}).get("shape") == "pipe"
    ok &= check("F2", "sway at the loaded joint (mm)", {s: float(x.disp[joint, 0]) for s, x in r.items()}, ex, 1.5)
    return ok


def f3():
    b, h, t, L = 40.0, 25.0, 3.0, 500.0
    pts = [(0, 0), (b, 0), (b, t), (t, t), (t, h), (0, h)]
    path, F = write_step("angle", poly=(pts, L))
    end0, end1 = near(F, [b / 3, h / 3, 0]), near(F, [b / 3, h / 3, L])
    # closed form of the angle (centroid, I about the legs' axes, product of inertia -> principal values)
    A = b * t + (h - t) * t
    cy = (b * t * b / 2 + (h - t) * t * t / 2) / A
    cz = (b * t * t / 2 + (h - t) * t * (t + (h - t) / 2)) / A
    Iyy = b * t ** 3 / 12 + b * t * (t / 2 - cz) ** 2 + t * (h - t) ** 3 / 12 + t * (h - t) * (t + (h - t) / 2 - cz) ** 2
    Izz = t * b ** 3 / 12 + b * t * (b / 2 - cy) ** 2 + (h - t) * t ** 3 / 12 + (h - t) * t * (t / 2 - cy) ** 2
    Iyz = b * t * (b / 2 - cy) * (t / 2 - cz) + (h - t) * t * (t / 2 - cy) * (t + (h - t) / 2 - cz)
    I1 = 0.5 * (Iyy + Izz) + math.hypot(0.5 * (Iyy - Izz), Iyz)
    I2 = 0.5 * (Iyy + Izz) - math.hypot(0.5 * (Iyy - Izz), Iyz)
    pre = members.build({"kind": "file", "path": path}, [], 10.0, [{"kind": "fixed", "faces": [end0]}],
                        [{"kind": "force", "faces": [end1], "value": 1.0, "direction": [1, 0, 0]}],
                        os.path.join(OUT, "F3pre"))
    mm = pre["members"][0]
    sec = mm["section"]
    ok = check("F3", "principal I1 (major) of the angle (mm^4)", {"section": max(sec["Iy"], sec["Iz"])}, I1, 0.3)
    ok &= check("F3", "principal I2 (minor) of the angle (mm^4)", {"section": min(sec["Iy"], sec["Iz"])}, I2, 0.3)
    # load along the minor principal axis direction: bending about the major axis? the deflection is along the load
    # when the load is along a principal direction. The width direction y is the axis of the larger int y^2 (Iz):
    # a load along y bends about z with Iz.
    ydir = np.asarray(mm["y"], float)
    d = members.build({"kind": "file", "path": path}, [], 10.0, [{"kind": "fixed", "faces": [end0]}],
                      [{"kind": "force", "faces": [end1], "value": 1.0, "direction": ydir.tolist()}],
                      os.path.join(OUT, "F3"))
    r = run_all(members.to_model(d, MAT), os.path.join(OUT, "F3"))
    tip = int(np.argmax(d["nodes"][:, 2]))
    ex = 1.0 * L ** 3 / (3 * E * sec["Iz"])
    ok &= check("F3", "tip deflection along the load (mm)", {s: float(x.disp[tip, :3] @ ydir) for s, x in r.items()},
                ex, 1.0)
    side = {s: float(np.linalg.norm(x.disp[tip, :3] - (x.disp[tip, :3] @ ydir) * ydir)) for s, x in r.items()}
    ok &= all(v < 1e-3 * ex for v in side.values())
    print(f"  F3 deflection across the load (a principal direction: ~0): {side}; solvers {list(r)}")
    return ok and "CalculiX" not in r


CASES = {"F1": f1, "F2": f2, "F3": f3}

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
            ok = False
        print(f"{c}: {'PASS' if ok else 'FAIL'} ({time.time() - t0:.0f} s)")
        if not ok:
            bad.append(c)
    with open(os.path.join(OUT, "bench_frames.json"), "w") as fh:
        json.dump(RESULTS, fh, indent=1)
    print("ALL PASS" if not bad else "FAILED: " + " ".join(bad))
    sys.exit(1 if bad else 0)
