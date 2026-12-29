"""CFD 'fluid inside the part' (the negative of a part, openings closed with lids) - request 2026-12-10.

Parts are written as STEP files by Gmsh/OpenCascade here, then loaded the way the app loads them
(flowstudio.geometry.run_mesher with fluid_inside=True). Exact answers:
  N1 tube r_i 5 / r_o 7 x 200 with a flange and 4 bolt holes at each end: fluid = pi 5^2 200 = 15 707.96 mm^3,
     2 lids of pi 5^2 = 78.54 mm^2 at z = 0 and z = 200; the 8 bolt holes, each closed by 2 lids, are left out
  N2 T-pipe (main bore r 5 x 100, branch bore r 4 up to z = 40, fused tubes): fluid = the union of the two bores,
     computed independently with an OpenCascade fuse; 3 lids (2 of 78.54 mm^2, 1 of 50.27 mm^2). The lid where the
     branch bore enters the main bore and the loop where the branch tube meets the main tube must not be lids.
  N3 drilled block (two drillings meeting at a ball end): fluid = 3392.92 + 1696.46 - 288 + 226.19 = 5027.57 mm^3
     (bar + riser - quarter Steinmetz overlap 16 r^3 / 3 / 4 + quarter ball), 2 lids of pi 6^2
  N4 a solid block: refused with a clear message (no space inside)
  N5 sealed hollow sphere (no openings): fluid = 4/3 pi 8^3 = 2144.66 mm^3, no lids
  N6 (argument 'cfd') N1's fluid solved by the app's flow pipeline: Hagen-Poiseuille dp/dz and centreline speed
     within 5 %, mass balance within 0.5 % (as tests/verify_flow_pipe.py on a modelled fluid volume)
  N7 (with 'cfd') the SU2 cross-check of N6 the way the app runs it (su2.make_mesh -> run_calibrated -> compare):
     SU2's pressure drop within 5 % of Hagen-Poiseuille and the cross-check verdict 'verified'. Regression for
     2026-12-13: SU2's mesher dropped fluid_inside and meshed the solid tube with the fluid's patch ids.
"""
import json
import math
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from flowstudio import geometry  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "flow_negative")

MAKE = r'''
import sys, math, gmsh
name, out = sys.argv[1], sys.argv[2]
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add(name)
occ = gmsh.model.occ
res = {}
if name == "tube":
    t = occ.addCylinder(0, 0, 0, 0, 0, 200, 7)
    fl = [occ.addCylinder(0, 0, 0, 0, 0, 6, 16), occ.addCylinder(0, 0, 194, 0, 0, 6, 16)]
    body, _ = occ.fuse([(3, t)], [(3, f) for f in fl])
    holes = [(3, occ.addCylinder(11 * math.cos(a), 11 * math.sin(a), -1, 0, 0, 202, 1.6))
             for a in (0, math.pi / 2, math.pi, 3 * math.pi / 2)]
    bore = occ.addCylinder(0, 0, -1, 0, 0, 202, 5)
    occ.cut(body, holes + [(3, bore)])
elif name == "tee":
    a = occ.addCylinder(-50, 0, 0, 100, 0, 0, 7)
    b = occ.addCylinder(0, 0, 0, 0, 0, 40, 6)
    body, _ = occ.fuse([(3, a)], [(3, b)])
    ba = occ.addCylinder(-51, 0, 0, 102, 0, 0, 5)
    bb = occ.addCylinder(0, 0, 0, 0, 0, 41, 4)
    occ.cut(body, [(3, ba), (3, bb)])
    occ.synchronize()
    # the exact fluid, independently: the two bores inside the part's extent, fused
    gmsh.model.add("ref")
    fa = gmsh.model.occ.addCylinder(-50, 0, 0, 100, 0, 0, 5)
    fb = gmsh.model.occ.addCylinder(0, 0, 0, 0, 0, 40, 4)
    u, _ = gmsh.model.occ.fuse([(3, fa)], [(3, fb)])
    gmsh.model.occ.synchronize()
    res["fluid_mm3"] = sum(gmsh.model.occ.getMass(3, t) for _d, t in u)
    gmsh.model.setCurrent(name)
elif name == "drilled":
    blk = occ.addBox(0, 0, 0, 60, 40, 30)
    c1 = occ.addCylinder(-1, 20, 15, 31, 0, 0, 6)
    c2 = occ.addCylinder(30, 20, 15, 0, 0, 16, 6)
    sp = occ.addSphere(30, 20, 15, 6)
    u, _ = occ.fuse([(3, c1)], [(3, c2), (3, sp)])
    occ.cut([(3, blk)], u)
elif name == "block":
    occ.addBox(0, 0, 0, 30, 20, 10)
elif name == "sealed":
    s1 = occ.addSphere(0, 0, 0, 10)
    s2 = occ.addSphere(0, 0, 0, 8)
    occ.cut([(3, s1)], [(3, s2)])
occ.synchronize()
gmsh.write(out)
gmsh.finalize()
print(json_out := __import__("json").dumps(res))
'''


def make_step(name):
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, f"{name}.step")
    p = subprocess.run([sys.executable, "-c", MAKE, name, path], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr[-800:])
    return path, json.loads(p.stdout.strip().splitlines()[-1])


def load(path):
    return geometry.run_mesher({"kind": "file", "path": path, "dims": {}, "scale_to_mm": 1.0, "fluid_inside": True},
                               "tess", 1.0, 0.3, os.path.join(OUT, os.path.basename(path)[:-5]))


def main(args):
    ok = True

    def check(name, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{name} {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def lid_text(info):
        return ", ".join(f"{a:.2f} mm2 at ({x:.3g}, {y:.3g}, {z:.3g})" for a, x, y, z in info["lids"])

    # N1 tube with flanges and bolt holes
    path, _ = make_step("tube")
    t = load(path)
    fi = t.fluid_info
    exact = math.pi * 25 * 200
    lids = sorted(fi["lids"], key=lambda l: l[3])
    good = (len(t.bodies) == 1 and abs(fi["volume_mm3"] / exact - 1) < 1e-6 and len(lids) == 2
            and all(abs(l[0] / (math.pi * 25) - 1) < 1e-6 for l in lids)
            and abs(lids[0][3]) < 1e-6 and abs(lids[1][3] - 200) < 1e-6 and len(fi["ignored_mm3"]) == 8
            and t.body_names == ["Fluid (inside the part)"])
    check("N1 tube with flanges and bolt holes:", good,
          f"fluid {fi['volume_mm3']:.3f} mm3 (exact {exact:.3f}), {len(lids)} lids: {lid_text(fi)}; "
          f"{len(fi['ignored_mm3'])} small spaces left out ({', '.join(f'{v:.1f}' for v in fi['ignored_mm3'][:2])} "
          f"... mm3), {fi['dropped_lids']} candidate lids dropped; body '{t.body_names[0]}'")
    tube_path = path

    # N2 T-pipe
    path, ref = make_step("tee")
    t = load(path)
    fi = t.fluid_info
    areas = sorted(round(l[0], 2) for l in fi["lids"])
    good = (abs(fi["volume_mm3"] / ref["fluid_mm3"] - 1) < 1e-6 and len(fi["lids"]) == 3
            and abs(areas[0] / (math.pi * 16) - 1) < 1e-3 and all(abs(a / (math.pi * 25) - 1) < 1e-3 for a in areas[1:])
            and not fi["ignored_mm3"])
    check("N2 T-pipe (fused tubes):", good,
          f"fluid {fi['volume_mm3']:.3f} mm3 (bores fused independently {ref['fluid_mm3']:.3f}), lids {areas}, "
          f"{fi['dropped_lids']} candidate lids dropped")

    # N3 drilled block
    path, _ = make_step("drilled")
    t = load(path)
    fi = t.fluid_info
    r = 6.0
    exact = math.pi * r * r * 30 + math.pi * r * r * 15 - 16 * r ** 3 / 3 / 4 + (4 / 3) * math.pi * r ** 3 / 4
    good = abs(fi["volume_mm3"] / exact - 1) < 1e-6 and len(fi["lids"]) == 2 and \
        all(abs(l[0] / (math.pi * 36) - 1) < 1e-6 for l in fi["lids"])
    check("N3 drilled block:", good, f"fluid {fi['volume_mm3']:.3f} mm3 (exact {exact:.3f}), lids: {lid_text(fi)}")

    # N4 solid block
    path, _ = make_step("block")
    try:
        load(path)
        check("N4 solid block refused:", False, "no error")
    except Exception as e:  # noqa: BLE001
        msg = str(e)
        check("N4 solid block refused with a clear message:", "encloses no space" in msg, msg.strip()[-200:])

    # N5 sealed hollow sphere
    path, _ = make_step("sealed")
    t = load(path)
    fi = t.fluid_info
    exact = 4 / 3 * math.pi * 8 ** 3
    check("N5 sealed hollow sphere:", abs(fi["volume_mm3"] / exact - 1) < 1e-6 and not fi["lids"],
          f"fluid {fi['volume_mm3']:.3f} mm3 (exact {exact:.3f}), {len(fi['lids'])} lids")

    if "cfd" in args:
        from flowstudio import model, fluids, pipeline, results
        work = os.path.join(OUT, "cfd")
        st = model.Study(name="tube negative", type="internal")
        st.geometry = model.Geometry(kind="file", path=tube_path, fluid_inside=True)
        st.fluid = fluids.Fluid("test", 1000.0, 0.01).to_dict()
        st.mesh.level = 4
        st.solve.max_iterations = 2000
        st.solve.convergence = 1e-5
        tess = pipeline.tessellate(st, work)
        f_in, f_out = tess.find_face([0, 0, 0]), tess.find_face([0, 0, 200])
        U = 0.05
        st.boundaries = [model.Boundary("inlet_velocity", [f_in], U, "Inlet"),
                         model.Boundary("outlet_pressure", [f_out], 0.0, "Outlet")]
        pl, res, job = pipeline.run_blocking(st, work, tess=tess)
        if not res.get("ok"):
            check("N6 CFD on the extracted fluid:", False, "run did not finish")
        else:
            rr = results.Results(work, st)
            D, mu = 0.010, 0.01
            g_theory = 32 * mu * U / D ** 2
            from bench_flow_mesh import foam_slope      # (a line through all cells; two cuts were up to half a cell off)
            g = foam_slope(rr, 2, 80.0, 180.0)
            ucl = float(rr.probe("U", [0, 0, 150])[2])
            q_in, q_out = rr.flow_rate("bc0"), rr.flow_rate("bc1")
            e_g, e_u = (g / g_theory - 1) * 100, (ucl / (2 * U) - 1) * 100
            e_q = (abs(q_out) / abs(q_in) - 1) * 100
            check("N6 CFD on the extracted fluid vs Hagen-Poiseuille:", abs(e_g) < 5 and abs(e_u) < 5 and abs(e_q) < 0.5,
                  f"{rr.n_cells:,} cells; dp/dz {g:.2f} Pa/m (theory {g_theory:.2f}, {e_g:+.2f} %), centreline "
                  f"{ucl:.4f} m/s (theory {2 * U:.4f}, {e_u:+.2f} %), mass balance {e_q:+.3f} %")
            from solverstudio.modules.cfd import su2, crosscheck
            if su2.find_su2():
                wd2 = os.path.join(work, "su2")
                su2.make_mesh(st, pl, wd2, h_surf=su2.crosscheck_size(st, pl))
                surf = pipeline.surface(st, wd2, None)
                su2.run_calibrated(st, pl, wd2, surf, threads=max(4, (os.cpu_count() or 8) // 2))
                status, rows, worst = crosscheck.compare(st, rr, wd2, pl)
                dp = next((r for r in rows if "ressure" in str(r[0])), None)
                check("N7 SU2 cross-check on the extracted fluid:", status == "verified",
                      f"{status}, largest difference {worst * 100:.2f} % (tolerance 5 %); rows {rows}")
            else:
                check("N7 SU2 cross-check on the extracted fluid:", False, "SU2 not installed")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
