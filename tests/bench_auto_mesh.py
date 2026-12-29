"""What error does a user get who never touches the mesh? Parts with a published or exact answer are solved at the AUTOMATIC
element size, one size coarser (x 1.5) and one size finer (/ 1.5), on tetrahedra and on hexahedra, by at least two solvers,
each judged alone against the reference (task of 2026-12-25: nobody had ever measured it).

  LE1    NAFEMS LE1, elliptic membrane: sigma_yy at D = 92.7 MPa
         "Tangential edge stress (sigma_yy) at D is 92.7 MPa": Abaqus Benchmarks Guide, "LE1: Plane stress elements - elliptic
         membrane", https://abaqus.uclouvain.be/English/SIMACAEBMKRefMap/simabmk-c-le1.htm (opened 2026-12-25)
  LE10   NAFEMS LE10, thick plate under pressure: sigma_yy at D = -5.38 MPa
         "Target solution: Direct stress, sigma_yy = 5.38 MPa at point D" (compression, as in the page's table): Abaqus Benchmarks
         Guide, "LE10: Thick plate under pressure", .../simabmk-c-le10.htm (opened 2026-12-25). The page's own 10-node tetrahedra:
         +1.15 % coarse, +7.24 % fine; 20-node bricks +4.83 % fine
  PLATE  strip 200 x 50 x 2 mm with a 10 mm hole in tension, d / W = 0.2: peak = 3.148 x the gross stress (Howland); Heywood's
         formula gives 3.140, Table 1 of the same paper 3.156 for its own finite elements:
         S. Deghboudj, H. Satha, W. Boukhedena, "Effect of shape factor upon stress concentration factor in isotropic /
         orthotropic plates with central hole subjected to tension load", U.P.B. Sci. Bull. D 78 (4), 2016, equations (2), (9)
         and Table 1, https://www.scientificbulletin.upb.ro/static/pdfs/fullc9f_493267.pdf (opened 2026-12-25).
         The formula is for a thin plate. "for ratios of (a/h) > 4, the results predicted by plane stress theory are more than
         adequate" (a = hole radius, h = half thickness; here a / h = 5): E. S. Folias, J.-J. Wang, "On the three-dimensional
         stress field around a circular hole in a plate of arbitrary thickness", Computational Mechanics 6 (1990) 379-391,
         abstract, https://www.math.utah.edu/~folias/1990/Folias1990b.pdf (opened 2026-12-25)
  SMALL  the same strip with a 4 mm hole and 1 mm thick (d / W = 0.08, a / h = 4): Howland's equation (9) gives 3.023
  TUBE   Ansys VM25, thick cylinder under internal pressure (Lame): u_r(a) = 0.0078666 in, sigma_t(a) = 50 000 psi, sigma_r(a) =
         -30 000 psi: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/Hlp_V_VM25.html (opened
         2026-12-25; targets from S. Timoshenko, Strength of Material, Part II, 3rd ed., 1956, p. 213). The ends are free, so the
         axial stress is zero and the largest von Mises stress is sqrt(5^2 + 5 x 3 + 3^2) x 10 000 = 70 000 psi
  THIN   the same exact solution (sigma = A -+ B / r^2: https://en.wikipedia.org/wiki/Cylinder_stress, opened 2026-12-25) for a
         tube of 50 / 44 mm diameter, 100 mm long, wall 3 mm: the case where the size must know the wall
  BEAM   cantilever 10 x 10 x 100 mm, force at the tip: w = P L^3 / (3 E I) + P L / (kappa A G), kappa = 10 (1 + nu) / (12 + 11 nu)
         (Cowper 1966): https://en.wikipedia.org/wiki/Timoshenko-Ehrenfest_beam_theory (opened 2026-12-25), and the bending
         stress at mid length M c / I. The stress AT the clamp has no finite value (a sharp clamped edge) and is not judged.

Limits, written before the first run (2026-12-25 05:10):
  * peak stress at the automatic size within 10 %: the owner's limit ("if the peak stress is off by more than 10 % at the automatic
    size, improve the size rule"); one size finer the same limit, and the error there may not be larger than at the automatic size
    by more than 1 % of the stress (nodal averaging scatters by about that much from mesh to mesh)
  * displacement within 2 %: the limit of the program's own mesh convergence check ("Mesh-converged", convergence.summary)
  * the coarser size has no limit: it shows the trend
Displacements of LE1, LE10 and the plates are not published: they are compared with this bench's own finer mesh and are shown as
"change", not as evidence.

    python tests/bench_auto_mesh.py                      all parts, tetrahedra and hexahedra, the program's present rule
    python tests/bench_auto_mesh.py PLATE TUBE tet       some parts, one element type
    python tests/bench_auto_mesh.py --rule=old           the rule of the releases up to v2026.12.23 (for the comparison)
    python tests/bench_auto_mesh.py --solvers=CalculiX   some solvers
"""
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import hexmesh, materials, mesher  # noqa: E402
from solverstudio.modules.structural import model, solvers, stress  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "auto_mesh")
PSI, INCH = 6.894757e-3, 25.4
LIMIT_STRESS, LIMIT_DISP, LIMIT_TREND = 0.10, 0.02, 0.01
TET_SOLVERS, HEX_SOLVERS = ("CalculiX", "scikit-fem"), ("CalculiX", "FEniCSx")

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

def quarter_tube(a, b, h):
    o = occ.addCylinder(0, 0, 0, 0, 0, h, b, angle=math.pi / 2)
    i = occ.addCylinder(0, 0, -1, 0, 0, h + 2, a, angle=math.pi / 2)
    occ.cut([(3, o)], [(3, i)])

if name == "LE1":                       # half the 0.1 m thickness (mid-plane symmetry)
    occ.extrude(quarter_annulus(), 0, 0, 50)
elif name == "LE10":                    # 0.6 m thick; a 20 mm band at mid-thickness stands in for line EE'
    q = quarter_annulus()
    vols = []
    for z0, h in ((0, 290), (290, 20), (310, 290)):
        c = occ.copy(q)
        occ.translate(c, 0, 0, z0)
        vols += [e for e in occ.extrude(c, 0, 0, h) if e[0] == 3]
    occ.remove(q, recursive=True)
    occ.fragment(vols[:1], vols[1:])
elif name in ("PLATE", "SMALL"):        # x along the pull, y across, z through the thickness
    d, t = (10, 2) if name == "PLATE" else (4, 1)
    b = occ.addBox(-100, -25, 0, 200, 50, t)
    occ.cut([(3, b)], [(3, occ.addCylinder(0, 0, -1, 0, 0, t + 2, d / 2))])
elif name == "TUBE":                    # a quarter: a = 4 in, b = 8 in, 2 in long
    quarter_tube(4 * 25.4, 8 * 25.4, 2 * 25.4)
elif name == "THIN":
    quarter_tube(22, 25, 100)
elif name == "BEAM":
    occ.addBox(0, -5, -5, 100, 10, 10)
occ.synchronize()
gmsh.write(out)
gmsh.finalize()
'''


def geometry(name):
    """The part as a STEP file, as a user would open it."""
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, f"{name}.step")
    if not os.path.exists(path):
        p = subprocess.run([sys.executable, "-c", MAKE, name, path], capture_output=True, text=True)
        if p.returncode != 0:
            raise RuntimeError(p.stderr[-1500:])
    geo = {"kind": "file", "path": path, "dims": {}, "scale_to_mm": 1.0}
    if name == "LE10":
        geo["fragment"] = True                                   # the three slabs bonded: one conformal mesh
    return geo


def steel(E_gpa=210.0, nu=0.3):
    return materials.Material("bench steel", 7850, E_gpa, nu, 250, 400, 0.1).to_dict()


def faces(m, test):
    """Faces all of whose triangles' centroids satisfy test(x, y, z)."""
    out = []
    for f in m.faces:
        c = m.nodes[m.face_tris([f])].mean(axis=1)
        if len(c) and all(test(*p) for p in c):
            out.append(int(f))
    return out


def tensor(st, m, r):
    return stress.mesh_stress(m, np.asarray(r.disp, float), st.material["E"] * 1000.0, st.material["nu"])[0]


# ---------------------------------------------------------------- the parts: study(m) and answers(st, m, r) -> {name: value}
def study_ellipse(name, m):
    st = model.StructStudy(name=name, type="static", material=steel(), quadratic=True)
    outer = lambda x, y, z: x > 1e-3 and y > 1e-3 and (x / 3250) ** 2 + (y / 2750) ** 2 > 0.96   # noqa: E731
    st.fixtures = [model.Fixture("fix_x", faces(m, lambda x, y, z: abs(x) < 1e-3)),
                   model.Fixture("fix_y", faces(m, lambda x, y, z: abs(y) < 1e-3))]
    if name == "LE1":
        st.fixtures.append(model.Fixture("fix_z", faces(m, lambda x, y, z: abs(z) < 1e-3)))
        st.loads = [model.Load("pressure", faces(m, lambda x, y, z: outer(x, y, z) and 1e-3 < z < 50 - 1e-3), -10.0)]
    else:
        wall = faces(m, lambda x, y, z: outer(x, y, z) and 1e-3 < z < 600 - 1e-3)
        band = faces(m, lambda x, y, z: outer(x, y, z) and 290 < z < 310)
        assert len(wall) == 3 and len(band) == 1, (wall, band)
        st.fixtures += [model.Fixture("fix_x", wall), model.Fixture("fix_y", wall), model.Fixture("fix_z", band)]
        st.loads = [model.Load("pressure", faces(m, lambda x, y, z: abs(z - 600) < 1e-3), 1.0)]
    return st


def answer_ellipse(st, m, r):
    P = m.nodes
    at = (np.abs(P[:, 0] - 2000.0) < 1e-3) & (np.abs(P[:, 1]) < 1e-3)
    if st.name == "LE10":
        at &= np.abs(P[:, 2] - 600.0) < 1e-3
    s = tensor(st, m, r)[at, 1, 1]
    assert len(s), "no node at D"
    return {"stress": float(s.mean()), "disp": float(np.linalg.norm(r.disp, axis=1).max())}


def howland(d, w):
    """Peak / gross stress: equation (9) of Deghboudj et al. (2016)."""
    q = d / w
    return 0.284 + 2.0 / (1.0 - q) - 0.600 * (1.0 - q) + 1.32 * (1.0 - q) ** 2


def heywood(d, w):
    q = d / w
    return (2.0 + (1.0 - q) ** 3) / (1.0 - q)


def study_plate(name, m):
    """Clamped at one end, pulled at the other, as in the cited paper; the hole is two widths away from both ends."""
    st = model.StructStudy(name=name, type="static", material=steel(), quadratic=True)
    st.fixtures = [model.Fixture("fixed", faces(m, lambda x, y, z: abs(x + 100) < 1e-3))]
    st.loads = [model.Load("pressure", faces(m, lambda x, y, z: abs(x - 100) < 1e-3), -100.0)]
    return st


def answer_plate(st, m, r):
    """The largest von Mises stress, as the window shows it, and the stretch of the strip."""
    vm = stress.study_stress(st, m, r.disp)[0]
    k = int(np.argmax(vm))
    d = 10.0 if st.name == "PLATE" else 4.0
    at = math.hypot(m.nodes[k, 0], m.nodes[k, 1])
    assert abs(at - d / 2) < 0.05 * d, f"{st.name}: the largest stress is not at the hole but at {m.nodes[k]}"
    end = np.abs(m.nodes[:, 0] - 100) < 1e-3
    return {"stress": float(vm[k]), "disp": float(np.asarray(r.disp)[end, 0].mean())}


TUBES = {"TUBE": (4 * INCH, 8 * INCH, 2 * INCH, 30000 * PSI, 30e6 * PSI / 1000.0), "THIN": (22.0, 25.0, 100.0, 10.0, 210.0)}


def study_tube(name, m):
    a, b, h, p, E = TUBES[name]
    st = model.StructStudy(name=name, type="static", material=steel(E), quadratic=True)
    st.fixtures = [model.Fixture("fix_x", faces(m, lambda x, y, z: abs(x) < 1e-3)),
                   model.Fixture("fix_y", faces(m, lambda x, y, z: abs(y) < 1e-3)),
                   model.Fixture("fix_z", faces(m, lambda x, y, z: abs(z) < 1e-3))]
    bore = faces(m, lambda x, y, z: math.hypot(x, y) < (a + b) / 2 and x > 1e-3 and y > 1e-3 and 1e-3 < z < h - 1e-3)
    assert len(bore) == 1, bore
    st.loads = [model.Load("pressure", bore, p)]
    return st


def answer_tube(st, m, r):
    a = TUBES[st.name][0]
    P, u = m.nodes, np.asarray(r.disp, float)
    rad = np.hypot(P[:, 0], P[:, 1])
    bore = np.abs(rad - a) < 1e-3 * a
    return {"stress": float(stress.study_stress(st, m, u)[0].max()),
            "disp": float((np.einsum("ij,ij->i", u[bore, :2], P[bore, :2]) / rad[bore]).mean())}


def lame(a, b, p, E, nu=0.3):
    """(largest von Mises stress, radial displacement at the bore), ends free (sigma_z = 0)."""
    A = p * a * a / (b * b - a * a)
    hoop, radial = A * (1 + b * b / (a * a)), -p
    return math.sqrt(hoop ** 2 - hoop * radial + radial ** 2), a / (E * 1000.0) * (hoop - nu * radial)


def study_beam(name, m):
    st = model.StructStudy(name=name, type="static", material=steel(), quadratic=True)
    st.fixtures = [model.Fixture("fixed", faces(m, lambda x, y, z: abs(x) < 1e-3))]
    st.loads = [model.Load("force", faces(m, lambda x, y, z: abs(x - 100) < 1e-3), 100.0, direction=[0.0, 0.0, -1.0])]
    return st


def answer_beam(st, m, r):
    """Tip deflection, and the bending stress on the top face in the middle fifth of the length, scaled to mid length:
    the worst node counts."""
    P = m.nodes
    tip = np.abs(P[:, 0] - 100) < 1e-3
    top = (np.abs(P[:, 2] - 5) < 1e-3) & (np.abs(P[:, 0] - 50) < 10)
    ratio = tensor(st, m, r)[top, 0, 0] / (100.0 * (100 - P[top, 0]) * 5.0 / (10.0 ** 4 / 12.0))
    k = int(np.argmax(np.abs(ratio - 1)))
    return {"stress": 30.0 * float(ratio[k]), "disp": -float(np.asarray(r.disp)[tip, 2].mean())}


def beam_exact():
    F, L, E, nu, b = 100.0, 100.0, 210000.0, 0.3, 10.0
    kappa = 10 * (1 + nu) / (12 + 11 * nu)
    return F * L ** 3 / (3 * E * b ** 4 / 12) + F * L / (kappa * E / (2 * (1 + nu)) * b * b)


# part: (study, answers, reference stress MPa, reference displacement mm or None where nothing is published)
CASES = {
    "LE1": (study_ellipse, answer_ellipse, 92.7, None),
    "LE10": (study_ellipse, answer_ellipse, -5.38, None),
    "PLATE": (study_plate, answer_plate, 100.0 * howland(10, 50), None),
    "SMALL": (study_plate, answer_plate, 100.0 * howland(4, 50), None),
    "TUBE": (study_tube, answer_tube, *lame(*(TUBES["TUBE"][k] for k in (0, 1, 3, 4)))),
    "THIN": (study_tube, answer_tube, *lame(*(TUBES["THIN"][k] for k in (0, 1, 3, 4)))),
    "BEAM": (study_beam, answer_beam, 30.0, beam_exact()),
}


def old_rule(geo, work):
    """The size of every release up to v2026.12.23: a quarter of the smallest side or 1/60 of the diagonal, the smallest
    element 0.4 of it, 12 elements per circle; "finer" made the size smaller and nothing else."""
    t = mesher.run_mesher(geo, "tess", 1.0, 0.3, work)
    side = np.sort(t.nodes.max(0) - t.nodes.min(0))
    h = max(float(side[0]) / 4, float(np.linalg.norm(side)) / 60)
    return [(h * f, 0.4, 12) for f in (1.5, 1.0, 1 / 1.5)]


def new_rule(geo, work):
    """The program's own functions: the automatic mesh and the coarser / finer one as the convergence check makes them."""
    from solverstudio.core import meshsize
    auto = meshsize.automatic(mesher.run_mesher(geo, "tess", 1.0, 0.3, work))
    return [auto.scaled(f).gmsh() for f in (1.5, 1.0, 1 / 1.5)]


def mesh(geo, element, size, ratio, circle, work):
    if element == "hex":
        try:
            return hexmesh.run_hexmesher(geo, size, ratio, work, curvature=circle)
        except TypeError:                        # (releases up to v2026.12.23: always 12 elements per circle)
            return hexmesh.run_hexmesher(geo, size, ratio, work)
    return mesher.run_mesher(geo, "mesh2", size, ratio, work, curvature=circle)


def run(name, element, rule, only=None):
    """One part on one element type at three sizes. Rows of the table, and whether the limits hold."""
    study, answer, ref_s, ref_u = CASES[name]
    geo, base = geometry(name), os.path.join(OUT, rule, name)
    levels = (old_rule if rule == "old" else new_rule)(geo, os.path.join(base, "tess"))
    rows, ok = [], True
    names = [s for s in (TET_SOLVERS if element == "tet" else HEX_SOLVERS) if not only or s in only]
    for label, (size, ratio, circle) in zip(("coarser", "automatic", "finer"), levels):
        work = os.path.join(base, element, label)
        t0 = time.time()
        try:
            m = mesh(geo, element, size, ratio, circle, os.path.join(work, "mesh"))
        except RuntimeError as e:
            print(f"{name:5s} {element} {label:9s} no mesh: {str(e).strip().splitlines()[-1]}", flush=True)
            rows.append(dict(part=name, element=element, level=label, size=size, error=str(e)[-300:]))
            ok = False
            continue
        n_el = len(m.hexes) if m.is_hex else len(m.tets)
        t_mesh = time.time() - t0
        st = study(name, m)
        for s in names:
            t0 = time.time()
            try:
                got = answer(st, m, solvers.run(s, st, m, os.path.join(work, s.replace(" ", "_"))))
            except Exception as e:  # noqa: BLE001 - a solver that fails is a failed row, the others still count
                print(f"{name:5s} {element} {label:9s} {s}: {type(e).__name__}: {str(e)[-300:]}", flush=True)
                rows.append(dict(part=name, element=element, level=label, size=size, solver=s, error=str(e)[-300:]))
                ok = False
                continue
            row = dict(part=name, element=element, level=label, size=size, smallest=size * ratio, circle=circle,
                       elements=n_el, nodes=len(m.nodes), solver=s, stress=got["stress"], disp=got["disp"],
                       err_s=got["stress"] / ref_s - 1, err_u=None if ref_u is None else got["disp"] / ref_u - 1,
                       mesh_s=round(t_mesh, 1), solve_s=round(time.time() - t0, 1))
            rows.append(row)
            print(f"{name:5s} {element} {label:9s} h {size:7.3f} min {size * ratio:7.3f} {circle:3d}/circle {n_el:7,d} "
                  f"elements {len(m.nodes):7,d} nodes  {s:11s} stress {got['stress']:9.3f} ({row['err_s'] * 100:+6.2f} %)  "
                  f"displacement {got['disp']:.6g}" + ("" if ref_u is None else f" ({row['err_u'] * 100:+6.2f} %)")
                  + f"  mesh {t_mesh:.0f} s, solve {row['solve_s']:.0f} s", flush=True)
    for s in names:
        lv = {r["level"]: r for r in rows if r.get("solver") == s and "error" not in r}
        for label in ("automatic", "finer"):
            r = lv.get(label)
            if r is None:
                ok = False
                continue
            good = abs(r["err_s"]) <= LIMIT_STRESS and (r["err_u"] is None or abs(r["err_u"]) <= LIMIT_DISP)
            if label == "finer" and "automatic" in lv:
                good &= abs(r["err_s"]) <= abs(lv["automatic"]["err_s"]) + LIMIT_TREND
            r["pass"] = bool(good)
            ok &= good
            print(f"  {name} {element} {s} {label}: stress {r['err_s'] * 100:+.2f} % (limit {LIMIT_STRESS * 100:g} %)"
                  + ("" if r["err_u"] is None else f", displacement {r['err_u'] * 100:+.2f} % (limit {LIMIT_DISP * 100:g} %)")
                  + f"  {'PASS' if good else 'FAIL'}", flush=True)
        if ref_u is None and len(lv) == 3:
            d = [lv[k]["disp"] for k in ("coarser", "automatic", "finer")]
            print(f"  {name} {element} {s}: displacement against the finer mesh {(d[0] / d[2] - 1) * 100:+.2f} % coarser, "
                  f"{(d[1] / d[2] - 1) * 100:+.2f} % automatic (no published value: not judged)", flush=True)
    return rows, ok


def table(rows):
    """The table of the User Guide: the worst solver at every size."""
    out = ["part  element   size      elements   error of the peak stress   error of the displacement"]
    for part in CASES:
        for el in ("tet", "hex"):
            for level in ("coarser", "automatic", "finer"):
                rr = [r for r in rows if r.get("part") == part and r["element"] == el and r["level"] == level and "err_s" in r]
                if rr:
                    s = max(rr, key=lambda r: abs(r["err_s"]))
                    u = [r["err_u"] for r in rr if r["err_u"] is not None]
                    out.append(f"{part:5s} {el}  {level:9s} {rr[0]['elements']:8,d}   {s['err_s'] * 100:+6.1f} %"
                               + (f"   {max(u, key=abs) * 100:+6.2f} %" if u else "   -"))
    return "\n".join(out)


def main(argv):
    rule = next((a.split("=")[1] for a in argv if a.startswith("--rule=")), None)
    if rule is None:
        try:
            from solverstudio.core import meshsize  # noqa: F401
            rule = "new"
        except ImportError:
            rule = "old"                         # (tests/_out/resume/old.py: the source before this change)
    only = next((a.split("=")[1].split(",") for a in argv if a.startswith("--solvers=")), None)
    parts = [a for a in argv if a in CASES] or list(CASES)
    elements = [a for a in argv if a in ("tet", "hex")] or ["tet", "hex"]
    os.makedirs(OUT, exist_ok=True)
    rows, bad = [], []
    for name in parts:
        for el in elements:
            r, ok = run(name, el, rule, only)
            rows += r
            if not ok:
                bad.append(f"{name} {el}")
    path = os.path.join(OUT, f"results_{rule}.json")
    old = json.load(open(path, encoding="utf-8")) if os.path.exists(path) else []
    done = {(p, e) for p in parts for e in elements}
    rows = [r for r in old if (r["part"], r["element"]) not in done] + rows
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(rows, fh, indent=1)
    print(f"\nRule: {rule}\n" + table(rows))
    print("ALL PASS" if not bad else "FAIL: " + ", ".join(bad))
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
