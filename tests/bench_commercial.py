"""Benchmarks against the published reference problems that COMSOL, Ansys, Abaqus, Altair and Autodesk Fusion document
(request 2026-12-10: "compare its usability and outputs to that of comsol, solidworks simulation, NX simulation,
ansys, and ls dyna"). Every problem runs on every installed solver of the app; the targets and the vendors' own
results are quoted from docs/research_benchmarks.md (section numbers there).

  C1 NAFEMS LE1 elliptic membrane (1.1): sigma_yy at D = 92.7 MPa
     vendors: COMSOL quad-8 fine 92.7, Abaqus CPS8 fine 92.81, Fusion 92.83, Ansys SHELL181 93.03, Altair Tetra10 95.28
  C2 NAFEMS LE10 thick plate (1.2): sigma_yy at D = -5.38 MPa
     vendors: COMSOL -5.72 ("about 6 %"), Abaqus C3D10 fine -5.77, C3D20 fine -5.64, Altair Tetra10 fine 5.029
  C3 NAFEMS LE11 temperature load (1.3): sigma_zz at A = -105 MPa
     vendors: Ansys SOLID186 -103.27, Abaqus C3D20 fine -103.26, Altair Tetra10 fine -98.68
  C4 Ansys VM25 Lame cylinder (1.4): sigma_t(a) = 50 000 psi, u(a) = 0.0078666 in, sigma_r(6 in) = -7 778 psi
     vendor: Mechanical APDL 49 908 psi (0.998), 0.0078667 in, -7 757.5 psi
  C5 NAFEMS FV32 tapered membrane (2.1): f1-f6 = 44.623 130.03 162.70 246.05 379.90 391.44 Hz
     vendor: Abaqus CPS8 within 0.56 %, SimSolid within 0.11 %
  C6 Autodesk Fusion square column buckling (3.2): P_cr = 16 867 N (Fusion 16 881 N, 0.083 %)
  C7 NAFEMS T4 convection (4.2): T at E (0.6, 0.2) = 18.25 degC
     vendors: COMSOL 18.265, Abaqus DC2D8 coarse 17.90, Altair 18.30 target
  C8 rigid room 5 x 4 x 2.6 m (11.1): the 13 lowest modes = (c / 2) sqrt((i/5)^2 + (l/4)^2 + (m/2.6)^2)
Pass: within the band the vendors' fine meshes reach (stated per problem) on every solver, and the solvers agree.
Not reproduced, with the reason: Ansys VMFL005 laminar pipe (its 10.24 Pa needs a fully developed inlet profile; at
Re 500 the entrance length is 75 % of its pipe - the app's own developed-flow check is verify_flow_pipe.py).
"""
import json
import math
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, stress  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "commercial")
PSI = 6.894757e-3                       # MPa per psi
INCH = 25.4

MAKE = r'''
import sys, math, gmsh
name, out = sys.argv[1], sys.argv[2]
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add(name)
occ = gmsh.model.occ

def quarter_annulus():
    o = occ.addDisk(0, 0, 0, 3250, 2750)
    i = occ.addDisk(0, 0, 0, 2000, 1000)
    ring, _ = occ.cut([(2, o)], [(2, i)])
    r = occ.addRectangle(0, 0, 0, 3400, 2900)
    q, _ = occ.intersect(ring, [(2, r)])
    return q

if name == "le1":                       # half the 0.1 m thickness (mid-plane symmetry)
    q = quarter_annulus()
    occ.extrude(q, 0, 0, 50)
elif name == "le10":                    # 0.6 m thick; a 20 mm band at mid-thickness stands in for line EE'
    q = quarter_annulus()
    vols = []
    for z0, h in ((0, 290), (290, 20), (310, 290)):
        c = occ.copy(q)
        occ.translate(c, 0, 0, z0)
        ex = occ.extrude(c, 0, 0, h)
        vols += [e for e in ex if e[0] == 3]
    occ.remove(q, recursive=True)
    occ.fragment(vols[:1], vols[1:])
elif name == "fv32":                    # half the 0.05 m thickness
    pts = [occ.addPoint(*p) for p in ((0, -2500, 0), (10000, -500, 0), (10000, 500, 0), (0, 2500, 0))]
    ls = [occ.addLine(pts[k], pts[(k + 1) % 4]) for k in range(4)]
    s = occ.addPlaneSurface([occ.addCurveLoop(ls)])
    occ.extrude([(2, s)], 0, 0, 25)
elif name == "vm25":                    # quarter of the cylinder a = 4 in, b = 8 in, 2 in long
    a, b, h = 4 * 25.4, 8 * 25.4, 2 * 25.4
    o = occ.addCylinder(0, 0, 0, 0, 0, h, b, angle=math.pi / 2)
    i = occ.addCylinder(0, 0, -1, 0, 0, h + 2, a, angle=math.pi / 2)
    occ.cut([(3, o)], [(3, i)])
elif name == "le11":                    # Ansys keypoints (m -> mm), x = radius, z = axis (Ansys z, pointing down)
    c45 = math.cos(math.pi / 4)        # Ansys writes 0.70710: exact, so the radius-1 arc closes
    K = {1: (1.39, -0.0), 2: (1.21, -0.707), 3: (0.0, 0.0), 4: (1.0, 0.0), 5: (1.0, -1.39), 6: (1.0, -1.79),
         7: (c45, -1.79), 8: (c45, -c45)}
    P = {k: occ.addPoint(x * 1000, 0, z * 1000) for k, (x, z) in K.items()}
    # LARC 1,2 (radius 1.4, centre on the side of keypoint 3)
    x1, z1 = K[1]; x2, z2 = K[2]
    mx, mz = (x1 + x2) / 2, (z1 + z2) / 2
    dx, dz = x2 - x1, z2 - z1
    c = math.hypot(dx, dz)
    nx, nz = -dz / c, dx / c
    if nx * (0 - mx) + nz * (0 - mz) < 0:
        nx, nz = -nx, -nz
    d = math.sqrt(1.4 ** 2 - (c / 2) ** 2)
    C = occ.addPoint((mx + d * nx) * 1000, 0, (mz + d * nz) * 1000)
    curves = [occ.addCircleArc(P[4], P[3], P[8]), occ.addLine(P[8], P[7]), occ.addLine(P[7], P[6]),
              occ.addLine(P[6], P[5]), occ.addLine(P[5], P[2]), occ.addCircleArc(P[2], C, P[1]),
              occ.addLine(P[1], P[4])]
    s = occ.addPlaneSurface([occ.addCurveLoop(curves)])
    occ.revolve([(2, s)], 0, 0, 0, 0, 0, 1, math.pi / 2)
occ.synchronize()
gmsh.write(out)
gmsh.finalize()
'''


def step(name):
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, f"{name}.step")
    p = subprocess.run([sys.executable, "-c", MAKE, name, path], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr[-1500:])
    return path


def mat(name, rho, E_gpa, nu, k=0.0):
    m = materials.Material(name, rho, E_gpa, nu, 0, 0, 0).to_dict()
    m["k_wmk"] = k
    return m


def mesh_file(name, size, quad=True, min_ratio=0.3, **extra):
    geo = dict({"kind": "file", "path": step(name), "dims": {}, "scale_to_mm": 1.0}, **extra)
    return geo, mesher.run_mesher(geo, "mesh2" if quad else "mesh", size, min_ratio,
                                  os.path.join(OUT, f"{name}_{size:g}_mesh"))


def mesh_box(name, dims, size, quad=True):
    geo = {"kind": "box", "path": "", "dims": dict(zip("xyz", dims)), "scale_to_mm": 1.0}
    return geo, mesher.run_mesher(geo, "mesh2" if quad else "mesh", size, 0.3, os.path.join(OUT, f"{name}_mesh"))


def solve_all(st, m):
    out = {}
    for n in solvers.available_for(st):
        try:
            out[n] = solvers.run(n, st, m, os.path.join(OUT, f"{st.name}_{n}"))
        except Exception as e:  # noqa: BLE001 - reported as a failed solver, the others still count
            out[n] = e
    return out


def faces_near(m, test):
    """Faces whose triangles' centroids all satisfy test(x, y, z)."""
    out = []
    for f in m.faces:
        c = m.nodes[m.face_tris([f])].mean(axis=1)
        if len(c) and all(test(*p) for p in c):
            out.append(int(f))
    return out


def tensor(st, m, r):
    s, _vm = stress.nodal_stress(m.nodes, m.tets, r.disp, st.material["E"] * 1000.0, st.material["nu"],
                                 dT=(np.asarray(st.temp_field) - st.t_ref) if st.temp_field else None, alpha=st.alpha)
    return s


ROWS = []


def report(case, target, unit, vals, band, vendors, label, min_solvers=2):
    """vals: {solver: value}; band: allowed relative difference from the target. min_solvers 1 only where the
    target is itself another code's result (code-to-code), so two independent codes are still compared."""
    good_vals = {k: v for k, v in vals.items() if isinstance(v, float) and np.isfinite(v)}
    errs = {k: v / target - 1 for k, v in good_vals.items()}
    spread = (max(good_vals.values()) - min(good_vals.values())) / abs(target) if len(good_vals) > 1 else 0.0
    ok = len(good_vals) >= min_solvers and all(abs(e) <= band for e in errs.values()) and len(good_vals) == len(vals)
    txt = ", ".join(f"{k.split()[0]} {v:.5g} ({errs[k] * 100:+.2f} %)" for k, v in good_vals.items())
    bad = [f"{k}: {v}" for k, v in vals.items() if k not in good_vals]
    print(f"{case} {label}: target {target:g} {unit}; {txt}{'; failed ' + str(bad) if bad else ''}; solvers agree "
          f"within {spread * 100:.2f} %; band {band * 100:g} %; vendors: {vendors}  {'PASS' if ok else 'FAIL'}",
          flush=True)
    ROWS.append({"case": case, "label": label, "target": target, "unit": unit,
                 "app": {k.split()[0]: round(v, 6) for k, v in good_vals.items()},
                 "error_pct": {k.split()[0]: round(e * 100, 3) for k, e in errs.items()}, "vendors": vendors,
                 "pass": ok})
    return ok


def at_point(m, p, tol):
    d = np.linalg.norm(m.nodes - np.asarray(p, float), axis=1)
    k = np.nonzero(d <= tol)[0]
    return k if len(k) else np.array([int(np.argmin(d))])


def c1(size=None):
    """LE1 with the mesh refined where the stress peaks (point D): 8 mm there, growing to 40 mm away from it - a
    uniform 40 mm mesh read 90.0 MPa (-2.9 %, nodal averaging flattens the peak); uniform 20 mm is 858 000 unknowns."""
    size = size or float(os.environ.get("LE1_SIZE", "40"))
    geo = {"kind": "file", "path": step("le1"), "dims": {}, "scale_to_mm": 1.0}
    bg = mesher.run_mesher(geo, "mesh", 60.0, 0.3, os.path.join(OUT, "le1_bg"))
    d = np.hypot(bg.nodes[:, 0] - 2000.0, bg.nodes[:, 1])
    h = np.clip(8.0 + 0.25 * np.maximum(d - 60.0, 0.0), 8.0, size)
    sf = os.path.join(OUT, "le1_size.npz")
    np.savez(sf, nodes=bg.nodes, tets=bg.tets, h=h)
    m = mesher.run_mesher(geo, "mesh2", size, 0.2, os.path.join(OUT, "le1_ref_mesh"), size_field=sf)
    print(f"   LE1 mesh: {len(m.nodes):,} nodes, refined to 8 mm at D", flush=True)
    st = model.StructStudy(name="LE1", type="static", material=mat("steel", 7800, 210.0, 0.3), quadratic=True)
    st.fixtures = [model.Fixture("fix_x", faces_near(m, lambda x, y, z: abs(x) < 1e-3)),
                   model.Fixture("fix_y", faces_near(m, lambda x, y, z: abs(y) < 1e-3)),
                   model.Fixture("fix_z", faces_near(m, lambda x, y, z: abs(z) < 1e-3))]
    outer = faces_near(m, lambda x, y, z: x > 1e-3 and y > 1e-3 and 1e-3 < z < 50 - 1e-3 and
                       (x / 3250) ** 2 + (y / 2750) ** 2 > 0.98)
    st.loads = [model.Load("pressure", outer, -10.0)]
    res = solve_all(st, m)
    # point D = (2000, 0): a vertex of the quarter model (inner ellipse meets the symmetry plane) - the nodes on the
    # edge through it, across the thickness (plane stress: the same at every z). A sphere of 26 mm around D (as on the
    # uniform 40 mm mesh) takes in points along the edge on the refined mesh, where sigma_yy is lower.
    ids = np.nonzero((np.abs(m.nodes[:, 0] - 2000.0) < 1e-3) & (np.abs(m.nodes[:, 1]) < 1e-3))[0]
    assert len(ids) >= 2, "no mesh nodes on the edge through D"
    print(f"   LE1 point D: {len(ids)} nodes on the edge through it, z {m.nodes[ids, 2].min():g} to "
          f"{m.nodes[ids, 2].max():g} mm", flush=True)
    vals = {n: (float(tensor(st, m, r)[ids, 1, 1].mean()) if not isinstance(r, Exception) else r) for n, r in res.items()}
    return report("C1", 92.7, "MPa", vals, 0.03, "COMSOL 92.7, Abaqus CPS8 92.81, Fusion 92.83, Ansys 93.03, "
                  "Altair Tetra10 95.28", "NAFEMS LE1 sigma_yy at D")


def c2():
    geo, m = mesh_file("le10", 100.0, fragment=True)         # the three slabs bonded (one conformal mesh)
    st = model.StructStudy(name="LE10", type="static", material=mat("steel", 7800, 210.0, 0.3), quadratic=True)
    outer = lambda x, y, z: x > 1e-3 and y > 1e-3 and (x / 3250) ** 2 + (y / 2750) ** 2 > 0.98   # noqa: E731
    st.fixtures = [model.Fixture("fix_x", faces_near(m, lambda x, y, z: abs(x) < 1e-3)),
                   model.Fixture("fix_y", faces_near(m, lambda x, y, z: abs(y) < 1e-3)),
                   model.Fixture("fix_x", faces_near(m, outer)), model.Fixture("fix_y", faces_near(m, outer)),
                   model.Fixture("fix_z", faces_near(m, lambda x, y, z: outer(x, y, z) and 290 - 1e-3 < z < 310 + 1e-3))]
    st.loads = [model.Load("pressure", faces_near(m, lambda x, y, z: abs(z - 600) < 1e-3), 1.0)]
    res = solve_all(st, m)
    ids = at_point(m, (2000, 0, 600), 1.0)
    vals = {n: (float(tensor(st, m, r)[ids, 1, 1].mean()) if not isinstance(r, Exception) else r) for n, r in res.items()}
    return report("C2", -5.38, "MPa", vals, 0.08, "COMSOL -5.72, Abaqus C3D10 -5.77 / C3D20 -5.64, Altair Tetra10 "
                  "5.03 (unsigned)", "NAFEMS LE10 sigma_yy at D")


def c3():
    geo, m = mesh_file("le11", 60.0)
    st = model.StructStudy(name="LE11", type="static", material=mat("steel", 7800, 210.0, 0.3), quadratic=True,
                           alpha=2.3e-4, t_ref=0.0)
    P = m.nodes
    st.temp_field = list((np.hypot(P[:, 0], P[:, 1]) - P[:, 2]) / 1000.0)      # T = r - z_Ansys (m) degC
    st.fixtures = [model.Fixture("fix_x", faces_near(m, lambda x, y, z: abs(x) < 1e-3)),
                   model.Fixture("fix_y", faces_near(m, lambda x, y, z: abs(y) < 1e-3)),
                   model.Fixture("fix_z", faces_near(m, lambda x, y, z: abs(z) < 1e-3)),
                   model.Fixture("fix_z", faces_near(m, lambda x, y, z: abs(z + 1790) < 1e-3))]
    res = solve_all(st, m)
    ids = at_point(m, (1000, 0, 0), 1.0)
    vals = {n: (float(tensor(st, m, r)[ids, 2, 2].mean()) if not isinstance(r, Exception) else r) for n, r in res.items()}
    return report("C3", -105.0, "MPa", vals, 0.05, "Ansys SOLID186 -103.27, Abaqus C3D20 -103.26, Altair Tetra10 "
                  "-98.68", "NAFEMS LE11 sigma_zz at A")


def c4():
    geo, m = mesh_file("vm25", 8.0)
    a, b = 4 * INCH, 8 * INCH
    st = model.StructStudy(name="VM25", type="static", material=mat("steel", 7850, 30e6 * PSI / 1000.0, 0.3),
                           quadratic=True)
    st.fixtures = [model.Fixture("fix_x", faces_near(m, lambda x, y, z: abs(x) < 1e-3)),
                   model.Fixture("fix_y", faces_near(m, lambda x, y, z: abs(y) < 1e-3)),
                   model.Fixture("fix_z", faces_near(m, lambda x, y, z: abs(z) < 1e-3))]
    st.loads = [model.Load("pressure", faces_near(m, lambda x, y, z: abs(math.hypot(x, y) - a) < 0.5), 30000 * PSI)]
    res = solve_all(st, m)
    P = m.nodes
    r = np.hypot(P[:, 0], P[:, 1])
    mid = (P[:, 2] > 10) & (P[:, 2] < 40)
    out_t, out_u, out_r6 = {}, {}, {}
    for n, rr in res.items():
        if isinstance(rr, Exception):
            out_t[n] = out_u[n] = out_r6[n] = rr
            continue
        S = tensor(st, m, rr)
        th = np.arctan2(P[:, 1], P[:, 0])
        er = np.stack([np.cos(th), np.sin(th), np.zeros_like(th)], 1)
        et = np.stack([-np.sin(th), np.cos(th), np.zeros_like(th)], 1)
        st_ = np.einsum("ni,nij,nj->n", et, S, et)
        sr_ = np.einsum("ni,nij,nj->n", er, S, er)
        ina = mid & (np.abs(r - a) < 0.01)
        at6 = mid & (np.abs(r - 6 * INCH) < 2.0)
        out_t[n] = float(st_[ina].mean() / PSI)
        out_u[n] = float(np.einsum("ni,ni->n", rr.disp[ina], er[ina]).mean() / INCH)
        out_r6[n] = float(sr_[at6].mean() / PSI) if at6.any() else float("nan")
    ok = report("C4a", 50000.0, "psi", out_t, 0.01, "Mechanical APDL 49 908 (0.998)", "VM25 sigma_t at r = a")
    ok &= report("C4b", 0.0078666, "in", out_u, 0.005, "Mechanical APDL 0.0078667", "VM25 u_r at r = a")
    ok &= report("C4c", -7778.0, "psi", out_r6, 0.02, "Mechanical APDL -7757.5 (0.997)", "VM25 sigma_r at r = 6 in")
    return ok


def c5():
    geo, m = mesh_file("fv32", 120.0)
    st = model.StructStudy(name="FV32", type="frequency", material=mat("steel", 8000, 200.0, 0.3), quadratic=True,
                           n_modes=6)
    root = faces_near(m, lambda x, y, z: abs(x) < 1e-3)
    st.fixtures = [model.Fixture("fix_x", root), model.Fixture("fix_y", root),
                   model.Fixture("fix_z", faces_near(m, lambda x, y, z: abs(z) < 1e-3))]
    res = solve_all(st, m)
    target = [44.623, 130.03, 162.70, 246.05, 379.90, 391.44]
    ok = True
    for k, tv in enumerate(target):
        vals = {n: (float(r.freqs[k]) if not isinstance(r, Exception) and r.freqs and len(r.freqs) > k else
                    (r if isinstance(r, Exception) else float("nan"))) for n, r in res.items()}
        ok &= report(f"C5.{k + 1}", tv, "Hz", vals, 0.01, "Abaqus CPS8 within 0.56 %, SimSolid within 0.11 %",
                     f"NAFEMS FV32 mode {k + 1}")
    return ok


def c6():
    geo, m = mesh_box("column", (25, 25, 1000), 8.0)
    st = model.StructStudy(name="Column", type="buckling", material=mat("steel", 7850, 210.0, 0.3), quadratic=True,
                           n_modes=1)
    st.fixtures = [model.Fixture("fixed", [m.find_face([0, 0, 0])])]
    st.loads = [model.Load("force", [m.find_face([0, 0, 1000])], 1.0, direction=[0.0, 0.0, -1.0])]
    res = solve_all(st, m)
    vals = {n: (float(r.factors[0]) if not isinstance(r, Exception) and r.factors else r) for n, r in res.items()}
    return report("C6", 16867.0, "N", vals, 0.01, "Autodesk Fusion 16 881 (0.083 %)", "Fusion column P_cr")


def c7():
    geo, m = mesh_box("t4", (600, 1000, 100), 25.0)
    st = model.StructStudy(name="T4", type="thermal", material=mat("steel", 7850, 210.0, 0.3, 52.0),
                           conductivity=52.0, quadratic=True)
    # the box spans x -300..300, y -500..500, z 0..100: A = (-300, -500)
    st.loads = [model.Load("temperature", [m.find_face([0, -500, 50])], 100.0),
                model.Load("convection", [m.find_face([0, 500, 50]), m.find_face([300, 0, 50])], 750.0, value2=0.0)]
    res = solve_all(st, m)
    ids = at_point(m, (300, -300, 50), 52.0)
    ids = ids[(np.abs(m.nodes[ids, 0] - 300) < 1e-6) & (np.abs(m.nodes[ids, 1] + 300) < 1e-6)]
    vals = {n: (float(r.temp[ids].mean()) if not isinstance(r, Exception) else r) for n, r in res.items()}
    return report("C7", 18.25, "degC", vals, 0.01, "COMSOL 18.265, Abaqus DC2D8 17.90 (coarse)", "NAFEMS T4 T at E")


def c8():
    geo, m = mesh_box("room", (5000, 4000, 2600), 450.0)
    st = model.StructStudy(name="Room", type="acoustic", material=mat("air", 1.25, 1.0, 0.3), quadratic=True,
                           n_modes=14, sound_speed=343.0, fluid_density=1.25)
    res = solve_all(st, m)
    ex = sorted((343.0 / 2) * math.sqrt((i / 5) ** 2 + (l / 4) ** 2 + (mm / 2.6) ** 2)
                for i in range(4) for l in range(4) for mm in range(3) if i + l + mm > 0)[:13]
    ok = True
    for k, tv in enumerate(ex):
        vals = {}
        for n, r in res.items():
            if isinstance(r, Exception):
                vals[n] = r
                continue
            f = [x for x in (r.freqs or []) if x > 1.0]                # drop the 0 Hz (uniform pressure) mode
            vals[n] = float(f[k]) if len(f) > k else float("nan")
        ok &= report(f"C8.{k + 1}", round(tv, 3), "Hz", vals, 0.01, "COMSOL lists the analytic values", f"room mode {k + 1}")
    return ok


def c9():
    """Abaqus Benchmarks 1.3.10 copper rod (research 7.2): r 3.2 mm, 32.4 mm long, 227 m/s onto a frictionless rigid
    wall, E 110 GPa, nu 0.3, 8970 kg/m3, elastic - perfectly plastic 314 MPa, 80 us: shortening -13.11 mm (CAX4R),
    -13.10 (C3D8R), -13.10 .. -13.18 over Abaqus' element variants. OpenRadioss and the app's own explicit solver."""
    import threading
    from impactstudio import materials as im, model as imod, mesher as imesh, deck, solver, results
    from solverstudio.modules.impact import explicit
    work = os.path.join(OUT, "rod")
    mesh = imesh.run_mesher({"kind": "cylinder", "path": "", "dims": {"r": 3.2, "h": 32.4}, "scale_to_mm": 1.0},
                            "mesh", 0.8, 0.5, os.path.join(work, "mesh"))
    cu = im.Material("Copper, elastic - perfectly plastic (Abaqus 1.3.10)", 8970, 110.0, 0.3, 314.0, 314.0, 0.01, 0.0)
    assert cu.hardening().flat                           # tensile strength = yield strength: no hardening
    st = imod.Study(name="rod", type="impact")
    st.geometry = imod.Geometry(kind="cylinder", dims={"r": 3.2, "h": 32.4})
    st.bodies = [imod.BodySetup(tag=t, name=nm, material=cu.to_dict(), initial_velocity=[0, 0, -227.0])
                 for t, nm in zip(mesh.bodies, mesh.body_names)]
    st.floor = imod.Floor(enabled=True, point=[0, 0, -1e-4], normal=[0, 0, 1], friction=0.0)
    st.run = imod.RunSettings(end_time_ms=0.08, frames=16, self_contact=False)

    def shape(P):
        zmin = P[:, 2].min()
        foot = P[P[:, 2] < zmin + 0.5]
        return float(P[:, 2].max() - P[:, 2].min() - 32.4), float(np.hypot(foot[:, 0], foot[:, 1]).max() - 3.2)
    vals_s, vals_w = {}, {}
    try:
        rw = os.path.join(work, "radioss")
        _s, _e, t_end = deck.write(st, mesh, rw)
        done, res = threading.Event(), {}
        job = solver.Job(solver.find_install(), rw, "model", t_end,
                         on_done=lambda ok, msg: (res.update(ok=ok, msg=msg), done.set()))
        job.start()
        if not done.wait(3000):
            job.cancel()
            raise RuntimeError("OpenRadioss did not finish in 50 min")
        if not res["ok"]:
            raise RuntimeError(res["msg"][:300])
        fr = results.Frames(rw)
        g = fr.mesh(len(fr) - 1)
        s, wdn = shape(np.asarray(g.points))            # OpenRadioss frames hold the current (deformed) positions
        gone, total = fr.broken(len(fr) - 1)
        vals_s["OpenRadioss"], vals_w["OpenRadioss"] = s, wdn
        print(f"   OpenRadioss: t {fr.times[-1]:.4g} ms, {gone} of {total} elements removed", flush=True)
    except Exception as e:  # noqa: BLE001
        vals_s["OpenRadioss"] = vals_w["OpenRadioss"] = e
    try:
        r = explicit.run(st, mesh)
        t_last, u_last = r["frames"][-1][0], r["frames"][-1][1]
        s, wdn = shape(r["nodes"] + u_last)
        vals_s["explicit (own)"], vals_w["explicit (own)"] = s, wdn
        print(f"   own explicit: t {t_last:.4g} ms, {r['info']}", flush=True)
    except explicit.Unsupported as e:
        # outside the check solver's scope (40 % shortening crushes elements inside out); reported, not scored:
        # the comparison is OpenRadioss against Abaqus' published result
        print(f"   own explicit: not applicable - {e}", flush=True)
    except Exception as e:  # noqa: BLE001
        vals_s["explicit (own)"] = vals_w["explicit (own)"] = e
    ok = report("C9a", -13.11, "mm", vals_s, 0.02, "Abaqus CAX4R -13.11, C3D8R -13.10, variants -13.10 .. -13.18",
                "Abaqus copper rod shortening", min_solvers=1)
    print(f"   widening (mesh-sensitive, not scored): {vals_w}; Abaqus CAX4R 6.006, C3D8R 5.528 mm", flush=True)
    return ok


def main(args):
    cases = {"c1": c1, "c2": c2, "c3": c3, "c4": c4, "c5": c5, "c6": c6, "c7": c7, "c8": c8, "c9": c9}
    pick = [a for a in args if a in cases] or list(cases)
    ok = True
    for k in pick:
        try:
            ok &= bool(cases[k]())
        except Exception as e:  # noqa: BLE001
            import traceback
            traceback.print_exc()
            print(f"{k.upper()} ERROR {type(e).__name__}: {e}  FAIL", flush=True)
            ok = False
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, f"results_{'_'.join(pick)}.json"), "w", encoding="utf-8") as fh:
        json.dump(ROWS, fh, indent=1)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
