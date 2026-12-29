"""Creep (Norton) on scikit-fem and CalculiX against closed-form answers (request 2026-12-10, item 25 "ageing: creep
... with sourced rates"; docs/research_failure_creep_corrosion.md rows 2.20-2.26).

NAFEMS R0027 creep constants (as printed by Abaqus' benchmark guide): A 3.125e-14 per hour (MPa), n 5, E 200 GPa,
nu 0.3.
  CR1 a bar under a constant 200 MPa (test 1A type): creep strain 0.01 t (t in hours); after 5 h the bar (50 mm)
      has stretched 50 (200 / 200000 + 0.05) = 2.55 mm, creep strain 0.05 - within 0.1 %: the exact strain is uniform
      and the stress constant, so nothing is approximated (until 2026-12-25: 2 %, without a reason)
  CR2 a thick cylinder r 100 - 200 mm under 200 MPa inside, plane strain (NAFEMS test 7): steady creep moves the
      stress from the bore outwards; von Mises (sqrt 3 / 2)(sigma_hoop - sigma_radial) = 216.84 (200 / r)^0.4 MPa:
      286.1 at the bore, 216.8 outside (elastic: 461.9 and 115.5) - within 1 % after 0.5 h (steady by then): a third of
      the 3 % that the window accepts between two solvers (until 2026-12-25: 4 %, without a reason)
More exponents, laws, meshes, bending, weight and long times: tests/bench_creep_ref.py.
"""
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

import bench_commercial as bc  # noqa: E402
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.structural import model  # noqa: E402

bc.OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "bench_creep")
A, N, E, NU = 3.125e-14, 5.0, 200.0, 0.3
RING = r'''
import sys, math, gmsh
out = sys.argv[1]
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add("ring")
occ = gmsh.model.occ
o = occ.addCylinder(0, 0, 0, 0, 0, 10, 200, angle=math.pi / 2)
i = occ.addCylinder(0, 0, -1, 0, 0, 12, 100, angle=math.pi / 2)
occ.cut([(3, o)], [(3, i)])
occ.synchronize(); gmsh.write(out); gmsh.finalize()
'''


def creep_study(name):
    st = model.StructStudy(name=name, type="creep", material=bc.mat("NAFEMS creep steel", 7850, E, NU))
    st.creep_A, st.creep_n, st.creep_m = A, N, 0.0
    st.creep_src = "NAFEMS R0027 test constants"
    return st


def cr1():
    geo, m = bc.mesh_box("creep_bar", (10, 10, 50), 10.0)      # (the exact field is uniform: any mesh holds it)
    st = creep_study("creep_bar")
    st.creep_hours = 5.0
    # the box lies from -5 to 5 in x and y: until 2026-12-25 the planes x = 0 and y = 0 were asked for, where it has no
    # face, so the bar was held in z only and both solvers let it drift sideways by metres (only z was compared)
    st.fixtures = [model.Fixture("roller", [f]) for f in
                   bc.faces_near(m, lambda x, y, z: abs(x + 5) < 1e-6)
                   + bc.faces_near(m, lambda x, y, z: abs(y + 5) < 1e-6)
                   + bc.faces_near(m, lambda x, y, z: abs(z) < 1e-6)]
    assert len(st.fixtures) == 3, "the bar must be held on three planes"
    top = bc.faces_near(m, lambda x, y, z: abs(z - 50) < 1e-6)
    st.loads = [model.Load("force", top, 200.0 * 100.0, [0, 0, 1])]
    res = bc.solve_all(st, m)
    ztop = np.nonzero(np.abs(m.nodes[:, 2] - 50) < 1e-6)[0]
    vals, cvals = {}, {}
    for k, r in res.items():
        if isinstance(r, Exception):
            vals[k] = cvals[k] = r
            continue
        vals[k] = float(np.mean(r.disp[ztop, 2]))
        cvals[k] = float(np.max(r.ceeq)) if r.ceeq is not None else float("nan")
        print(f"   {k}: {len(r.times or [])} frames, last t {r.times[-1] if r.times else 0:.4g} h, {r.seconds:.1f} s")
    ok = bc.report("CR1", 50 * (200.0 / 200000.0 + 0.01 * 5.0), "mm", vals, 0.001, "closed form (NAFEMS R0027 1A)",
                   "bar under 200 MPa for 5 h: stretch")
    ok &= bc.report("CR1b", 0.05, "", cvals, 0.001, "closed form", "creep strain after 5 h")
    return ok


def cr2():
    os.makedirs(bc.OUT, exist_ok=True)
    path = os.path.join(bc.OUT, "ring.step")
    p = subprocess.run([sys.executable, "-c", RING, path], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr[-800:])
    geo = {"kind": "file", "path": path, "dims": {}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", 8.0, 0.3, os.path.join(bc.OUT, "ring_mesh"))
    st = creep_study("creep_ring")
    st.creep_hours = 0.5
    r_of = lambda x, y: np.hypot(x, y)  # noqa: E731
    st.fixtures = [model.Fixture("roller", [f]) for f in
                   bc.faces_near(m, lambda x, y, z: abs(x) < 1e-6) + bc.faces_near(m, lambda x, y, z: abs(y) < 1e-6)
                   + bc.faces_near(m, lambda x, y, z: abs(z) < 1e-6) + bc.faces_near(m, lambda x, y, z: abs(z - 10) < 1e-6)]
    st.loads = [model.Load("pressure", bc.faces_near(m, lambda x, y, z: abs(r_of(x, y) - 100) < 0.5), 200.0)]
    res = bc.solve_all(st, m)
    rr = r_of(m.nodes[:, 0], m.nodes[:, 1])
    inner = np.nonzero(np.abs(rr - 100) < 0.5)[0]
    outer = np.nonzero(np.abs(rr - 200) < 0.5)[0]
    vin, vout = {}, {}
    for k, r in res.items():
        if isinstance(r, Exception):
            vin[k] = vout[k] = r
            continue
        vin[k], vout[k] = float(np.mean(r.vm[inner])), float(np.mean(r.vm[outer]))
        print(f"   {k}: {len(r.times or [])} frames, last t {r.times[-1] if r.times else 0:.4g} h, {r.seconds:.1f} s")
    c = 625.96 * 0.4 * np.sqrt(3) / 2
    ok = bc.report("CR2a", c * 2 ** 0.4, "MPa", vin, 0.01, "closed form (NAFEMS R0027 test 7)",
                   "thick cylinder, steady creep: von Mises at the bore (elastic 461.9)")
    ok &= bc.report("CR2b", c, "MPa", vout, 0.01, "closed form (NAFEMS R0027 test 7)",
                    "thick cylinder, steady creep: von Mises outside (elastic 115.5)")
    return ok


def main(args):
    ok = True
    for name, fn in (("cr1", cr1), ("cr2", cr2)):
        if args and name not in args:
            continue
        try:
            ok &= fn()
        except Exception as e:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            print(f"{name}: ERROR {e}  FAIL")
            ok = False
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main(sys.argv[1:]) else 1)
