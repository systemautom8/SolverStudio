"""Adaptive mesh refinement benchmarks.

AD1 uniform tension bar: the exact stress is uniform, so the estimated error must be ~0 and nothing is refined.
AD2 plate with a central hole in tension - a quarter model with true symmetry planes: 20 x 2 x 50 mm (half width,
    half thickness, half length), hole radius 5 mm, 100 MPa on the gross section. The peak stress sits at the edge
    of the hole. References:
      * the same model on a uniformly fine mesh (0.8 mm, same solver) - the adaptive result must be within 2 %;
      * Peterson's fit of Howland's solution for a finite-width strip, d/w = 0.25:
        Kt(net) = 2 + 0.284 (1 - d/w) - 0.600 (1 - d/w)^2 + 1.32 (1 - d/w)^3 = 2.432 -> 324.3 MPa peak
        (plane stress; a plate of finite thickness peaks a few % higher at mid-thickness) - within 5 %.
    Checks: the estimated error falls on every pass and ends below the 1.5 % target; the adaptive mesh needs fewer
    than half the nodes of the uniform mesh; the result on the starting (coarse) mesh is visibly worse than the
    adapted one: the stress all around the hole's edge (root mean square difference from the uniform mesh), which
    must at least halve. The highest value alone cannot show that: with curved elements (2026-12-28) the coarse mesh
    meets it within 0.04 % by chance.
AD3 the final adaptive mesh is solved by every static solver: they must agree within 1 % on displacement and 2 %
    on the peak stress.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, stress, adapt  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "adapt")
STEEL = materials.Material("bench steel", 7850, 200.0, 0.3, 250, 400, 0.1).to_dict()
W2, T2, L2, RH = 20.0, 2.0, 50.0, 5.0


def plate_step(path):
    import gmsh
    os.makedirs(os.path.dirname(path), exist_ok=True)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    box = occ.addBox(0, 0, 0, W2, T2, L2)
    cyl = occ.addCylinder(0, -1, 0, 0, T2 + 2, 0, RH)
    occ.cut([(3, box)], [(3, cyl)])
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def around_the_hole(folder, angles=np.linspace(5.0, 85.0, 81)):
    """von Mises stress along the hole's edge in the middle of the plate's thickness (y = 0, a symmetry plane), from the
    mesh and the result stored in the folder."""
    import glob
    z = np.load(os.path.join(folder, "mesh", "mesh2.npz"), allow_pickle=True)
    r = np.load(glob.glob(os.path.join(folder, "**", "result.npz"), recursive=True)[0], allow_pickle=True)
    P = z["nodes"]
    vm = stress.nodal_stress(P, z["tets"], r["disp"], 200000.0, 0.3)[1]
    e = np.flatnonzero((np.abs(np.hypot(P[:, 0], P[:, 2]) - RH) < 1e-4) & (np.abs(P[:, 1]) < 1e-6))
    a = np.degrees(np.arctan2(P[e, 2], P[e, 0]))
    o = np.argsort(a)
    return np.interp(angles, a[o], vm[e][o])


def main(which=None):
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}")

    # ---- AD1
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 60}, "scale_to_mm": 1.0}
    t = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "bar_tess"))
    f = t.find_face
    st = model.StructStudy(type="static", material=STEEL,
                           fixtures=[model.Fixture("fix_z", [f([0, 0, 0])]), model.Fixture("fix_x", [f([-5, 0, 30])]),
                                     model.Fixture("fix_y", [f([0, -5, 30])])],
                           loads=[model.Load("force", [f([0, 0, 60])], 10000.0, [0, 0, 1])])
    res = adapt.refine(st, geo, os.path.join(OUT, "bar"), 5.0, target=0.03, passes=3)
    h0 = res["history"][0]
    check("AD1", res["status"] == "reached" and len(res["history"]) == 1 and h0["error"] < 1e-6,
          f"uniform bar: estimated error {h0['error']:.2e}, {len(res['history']) - 1} refinements, {h0['cells']} elements")

    # ---- AD2
    step = os.path.join(OUT, "plate", "plate.step")
    plate_step(step)
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
    t = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "plate_tess"))
    f = t.find_face
    faces = dict(sym_x=f([0, T2 / 2, (RH + L2) / 2]), sym_z=f([(RH + W2) / 2, T2 / 2, 0]), sym_y=f([W2 / 2, 0, L2 / 2]),
                 end=f([W2 / 2, T2 / 2, L2]))
    assert len(set(faces.values())) == 4, faces
    gross = 100.0
    st = model.StructStudy(type="static", material=STEEL,
                           fixtures=[model.Fixture("fix_x", [faces["sym_x"]]), model.Fixture("fix_z", [faces["sym_z"]]),
                                     model.Fixture("fix_y", [faces["sym_y"]])],
                           loads=[model.Load("force", [faces["end"]], gross * W2 * T2, [0, 0, 1])])
    solver = which[0] if which else None
    # (3 % is met by the first mesh since mesher.limit_growth, 2026-12-28)
    res = adapt.refine(st, geo, os.path.join(OUT, "plate_adapt"), 5.0, solver=solver, target=0.015, passes=5)
    for i, h in enumerate(res["history"]):
        print(f"    pass {i}: {h['cells']:7,d} elements {h['nodes']:7,d} nodes  estimated error {h['error'] * 100:6.2f} %  "
              f"peak von Mises {h['outputs']['max von Mises stress (MPa)']:.2f} MPa  [{h['seconds']:.0f} s]")
    errs = [h["error"] for h in res["history"]]
    peak_a = res["history"][-1]["outputs"]["max von Mises stress (MPa)"]
    peak_0 = res["history"][0]["outputs"]["max von Mises stress (MPa)"]
    check("AD2", res["status"] == "reached" and all(b < a for a, b in zip(errs, errs[1:])),
          f"plate with hole ({res['solver']}): error {errs[0] * 100:.2f} % -> {errs[-1] * 100:.2f} % in "
          f"{len(errs) - 1} refinements, status {res['status']}")
    mu = mesher.run_mesher(geo, "mesh2", 0.8, 0.4, os.path.join(OUT, "plate_uniform", "mesh"))
    ru = solvers.run(res["solver"], st, mu, os.path.join(OUT, "plate_uniform", "solve"))
    peak_u = float(stress.nodal_stress(mu.nodes, mu.tets, ru.disp, 200000.0, 0.3)[1].max())
    dw = 2 * RH / (2 * W2)
    ktn = 2 + 0.284 * (1 - dw) - 0.600 * (1 - dw) ** 2 + 1.32 * (1 - dw) ** 3
    peak_p = ktn * gross / (1 - dw)
    na, nu_ = res["history"][-1]["nodes"], len(mu.nodes)
    check("AD2", abs(peak_a - peak_u) / peak_u < 0.02, f"peak stress adaptive {peak_a:.2f} MPa vs uniform 0.8 mm mesh "
          f"{peak_u:.2f} MPa ({(peak_a - peak_u) / peak_u * 100:+.2f} %)")
    check("AD2", abs(peak_a - peak_p) / peak_p < 0.05, f"vs Peterson / Howland {peak_p:.1f} MPa (Kt net {ktn:.3f}): "
          f"{(peak_a - peak_p) / peak_p * 100:+.2f} %")
    check("AD2", na < 0.5 * nu_, f"nodes: adaptive {na:,} vs uniform {nu_:,} ({na / nu_ * 100:.0f} %)")
    ref = around_the_hole(os.path.join(OUT, "plate_uniform"))
    off = [float(np.sqrt(np.mean((around_the_hole(os.path.join(OUT, "plate_adapt", f"pass{i}")) - ref) ** 2))) / peak_u
           for i in (0, len(errs) - 1)]
    check("AD2", off[1] < 0.5 * off[0], f"stress around the hole's edge: starting mesh off by {off[0] * 100:.2f} % of the "
          f"peak, adapted mesh by {off[1] * 100:.2f} % (highest value alone: {(peak_0 - peak_u) / peak_u * 100:+.2f} and "
          f"{(peak_a - peak_u) / peak_u * 100:+.2f} %)")

    # ---- AD3
    m = res["mesh"]
    got = {}
    for name in solvers.available_for(st):
        if which and name not in which:
            continue
        r = solvers.run(name, st, m, os.path.join(OUT, "plate_final", name.replace(" ", "_")))
        got[name] = (float(np.linalg.norm(r.disp, axis=1).max()),
                     float(stress.nodal_stress(m.nodes, m.tets, r.disp, 200000.0, 0.3)[1].max()))
        print(f"    {name:10s} max displacement {got[name][0]:.6f} mm, peak von Mises {got[name][1]:.2f} MPa")
    if len(got) >= 2:
        d = [v[0] for v in got.values()]
        s = [v[1] for v in got.values()]
        sd, ss = (max(d) - min(d)) / max(d), (max(s) - min(s)) / max(s)
        check("AD3", sd < 0.01 and ss < 0.02, f"{len(got)} solvers on the adapted mesh: displacement within {sd * 100:.3f} %, "
              f"peak stress within {ss * 100:.3f} %")
    elif not which:
        check("AD3", False, "fewer than two solvers ran")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
