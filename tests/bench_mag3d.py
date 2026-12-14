"""3-D magnetostatics on CAD with air (close-out B10): FEniCSx (N1curl, own Newton) AND Elmer (MagnetoDynamics
WhitneyAV) on the same meshes against exact answers and published data. Sources and derivations:
docs/research_mag3d.md. Every exact answer includes the study's outer air sphere (radius R, B . n held there), so it is
the exact answer of the problem solved; the R -> infinity textbook value is printed beside it.

  S1 soft sphere (mu_r 100) in a uniform field: B inside (exact, uniform)
  S2 soft sphere with the TEAM 13 B-H curve in a uniform field (nonlinear): B inside (exact: uniform, scalar equation)
  S3 permanent-magnet sphere (Br 1.2 T, mu_r 1.05): B inside, B on the axis outside, stored energy (exact)
  C1 thick solenoid (coil by its ampere-turns): B at the centre (exact, Biot-Savart integral + outer-sphere image)
  F1 two magnet spheres on one axis: the force between them (exact: their outside fields are dipole fields)
  T22 TEAM Workshop Problem 22 (SMES, two coils, 3-parameter optimum): stored energy vs the published 180.0277 MJ
  T13 TEAM Workshop Problem 13 (coil, nonlinear steel channels and plate, 1000 AT): mean flux densities in the steel
      vs the published measurements - HEAVY (about 100 k second-order elements); run it on its own:
          python tests/bench_mag3d.py T13
      (not in the default list; run_all runs it as its own entry)

Every case also needs the two solvers to agree (the study's verdict: VERIFIED).

    python tests/bench_mag3d.py [S1 S2 ...] [FEniCSx|Elmer]
"""
import os
import sys
import time
import types

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

from solverstudio.modules.mag3d import mag3d as M, exact as ex, bh  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "mag3d")
RESULTS = {}
SOLVERS = []


def report(tag, ok, text):
    print(f"{tag} {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    RESULTS.setdefault(tag.split()[0], []).append(bool(ok))
    return ok


def study(**kw):
    return types.SimpleNamespace(mag3d=kw)


def solve(tag, st, geo):
    """Mesh, run every solver, report the verdict; returns (mesh, {solver: result})."""
    wd = os.path.join(OUT, tag)
    t0 = time.time()
    m = M.mesh_study(st, geo, wd)
    print(f"  {tag} mesh: {m.summary()}, air sphere R {m.radius:.4g} mm ({time.time() - t0:.0f} s)", flush=True)
    res = {}
    for s in SOLVERS:
        t1 = time.time()
        r = M.run(s, st, m, wd)
        res[s] = r
        print(f"  {tag} {s}: {r.solver}, {time.time() - t1:.0f} s", flush=True)
    if len(res) >= 2:
        status, _names, rows, worst = M.verdict(st, list(res.values()))
        report(tag, status == "verified", f"cross-check: {status.upper()} (largest difference {worst * 100:.0f} % of "
                                          f"its tolerance, {len(rows)} outputs)")
    return m, res


def rel(a, b):
    return a / b - 1.0


def s1():
    a, mu, B0 = 10.0, 100.0, 0.1
    st = study(bodies={"1": {"kind": "linear", "mu_r": mu}}, B0=[0, 0, B0], h=2.0, circle=48, air_factor=4.0,
               probes=[[0, 0, a]])
    m, res = solve("S1", st, {"kind": "sphere", "dims": {"r": a}})
    Bex = ex.sphere_B_inside(a * 1e-3, m.radius * 1e-3, mu, 0.0, B0)
    for s, r in res.items():
        bc = float(np.linalg.norm(r.mag["probe_B"][0]))
        bm = r.mag["mean_B"][1]
        report("S1", abs(rel(bc, Bex)) < 0.01 and abs(rel(bm, Bex)) < 0.01,
               f"{s}: B at the centre {bc:.5f} T, mean |B| {bm:.5f} T vs exact {Bex:.5f} T ({rel(bc, Bex) * 100:+.2f} %, "
               f"{rel(bm, Bex) * 100:+.2f} %; R -> inf {ex.sphere_B_inside(a, np.inf, mu, 0, B0):.5f}) [band 1 %]")


def s2():
    a, B0 = 10.0, 0.6
    st = study(bodies={"1": {"kind": "nonlinear", "bh": "TEAM 13 steel (Nakata)"}}, B0=[0, 0, B0], h=2.5, circle=48,
               air_factor=4.0, probes=[[0, 0, a]])
    m, res = solve("S2", st, {"kind": "sphere", "dims": {"r": a}})
    cv = bh.BHCurve(bh.team13_points())
    Bex = ex.sphere_nonlinear_B_inside(a * 1e-3, m.radius * 1e-3, cv, B0)
    for s, r in res.items():
        bc = float(np.linalg.norm(r.mag["probe_B"][0]))
        report("S2", abs(rel(bc, Bex)) < 0.01,
               f"{s}: B at the centre {bc:.5f} T vs exact {Bex:.5f} T ({rel(bc, Bex) * 100:+.2f} %; R -> inf "
               f"{ex.sphere_nonlinear_B_inside(a, np.inf, cv, B0):.5f}; Newton iterations {r.mag['newton']}) [band 1 %]")


def s3():
    a, Br, mu = 10.0, 1.2, 1.05
    st = study(bodies={"1": {"kind": "magnet", "Br": Br, "mu_r": mu, "dir": [0, 0, 1]}}, h=1.5, circle=48,
               air_factor=4.0, probes=[[0, 0, a], [0, 0, a + 15.0]])
    m, res = solve("S3", st, {"kind": "sphere", "dims": {"r": a}})
    R = m.radius * 1e-3
    Bin = ex.sphere_B_inside(a * 1e-3, R, mu, Br, 0.0)
    Bout = float(ex.sphere_B_outside(a * 1e-3, R, mu, Br, 0.0, np.array([[0, 0, 15e-3]]))[0, 2])
    W = ex.sphere_energy(a * 1e-3, R, mu, Br, 0.0)
    for s, r in res.items():
        bc = float(np.linalg.norm(r.mag["probe_B"][0]))
        bo = float(np.linalg.norm(r.mag["probe_B"][1]))
        w = r.mag["energy"]
        report("S3", abs(rel(bc, Bin)) < 0.01 and abs(rel(bo, Bout)) < 0.03 and abs(rel(w, W)) < 0.02,
               f"{s}: B inside {bc:.5f} T vs {Bin:.5f} ({rel(bc, Bin) * 100:+.2f} %, R -> inf 2 Br / (mu_r + 2) = "
               f"{ex.sphere_B_inside(a, np.inf, mu, Br, 0):.5f}), on the axis 5 mm outside {bo:.5f} vs {Bout:.5f} T "
               f"({rel(bo, Bout) * 100:+.2f} %), energy {w * 1e3:.4f} vs {W * 1e3:.4f} mJ ({rel(w, W) * 100:+.2f} %) "
               "[bands 1 / 3 / 2 %]")


def c1():
    a1, a2, L, NI = 20.0, 30.0, 40.0, 1000.0
    # (the probe sits in the air of the bore: the air there is kept near the coil's element size, grow 0.15 - with
    # the default 0.25 the bore elements were 11 mm and the point value 2.8 % low, 2026-12-14)
    st = study(bodies={"1": {"kind": "coil", "mode": "NI", "NI": NI, "axis": [0, 0, 1]}}, h=6.0, circle=32,
               air_factor=4.0, grow=0.15, probes=[[0, 0, L / 2]])
    m, res = solve("C1", st, {"kind": "tube", "dims": {"ro": a2, "ri": a1, "h": L}})
    J = NI / ((a2 - a1) * L * 1e-6)
    Bex = ex.thick_coil_center(J, a1 * 1e-3, a2 * 1e-3, L * 1e-3, m.radius * 1e-3)
    Binf = ex.thick_coil_center(J, a1 * 1e-3, a2 * 1e-3, L * 1e-3)
    for s, r in res.items():
        bc = float(np.linalg.norm(r.mag["probe_B"][0]))
        report("C1", abs(rel(bc, Bex)) < 0.01,
               f"{s}: B at the centre {bc * 1e3:.4f} mT vs exact {Bex * 1e3:.4f} mT ({rel(bc, Bex) * 100:+.2f} %; "
               f"free space {Binf * 1e3:.4f} mT) [band 1 %]")


def f1():
    a, d, Br = 5.0, 15.0, 1.2
    parts = [{"kind": "sphere", "c": [0, 0, 0], "r": a, "name": "magnet A"},
             {"kind": "sphere", "c": [0, 0, d], "r": a, "name": "magnet B"}]
    st = study(bodies={"1": {"kind": "magnet", "Br": Br, "mu_r": 1.0, "dir": [0, 0, 1]},
                       "2": {"kind": "magnet", "Br": Br, "mu_r": 1.0, "dir": [0, 0, 1]}},
               h=1.2, circle=48, air_factor=6.0)
    m, res = solve("F1", st, {"kind": "parts", "dims": {"parts": parts}})
    Fex = ex.magnet_spheres_force(Br, a * 1e-3, d * 1e-3)
    for s, r in res.items():
        fa = r.mag["forces"][1][0]
        fb = r.mag["forces"][2][0]
        report("F1", abs(rel(fa[2], Fex)) < 0.03 and abs(rel(-fb[2], Fex)) < 0.03,
               f"{s}: Fz on A {fa[2]:.4f} N, on B {fb[2]:.4f} N vs exact +/-{Fex:.4f} N ({rel(fa[2], Fex) * 100:+.2f} %, "
               f"{rel(-fb[2], Fex) * 100:+.2f} %; eggshell {r.mag['forces'][1][1]:.2f} mm) [band 3 %]")


def _tube_step(path, coils):
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    for rc, dd, hh in coils:
        o = occ.addCylinder(0, 0, -hh, 0, 0, 2 * hh, rc + dd / 2)
        i = occ.addCylinder(0, 0, -hh - 1, 0, 0, 2 * hh + 2, rc - dd / 2)
        occ.cut([(3, o)], [(3, i)])
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def t22():
    # TEAM 22, 3-parameter discrete case, the published best result: R1 2.0 m, h1/2 0.8 m, d1 0.27 m (fixed),
    # R2 3.08 m, h2/2 0.239 m, d2 0.394 m, J1 = 22.5, J2 = -22.5 A/mm^2 -> Energy 180.0277 MJ (problem statement 5.1)
    os.makedirs(os.path.join(OUT, "T22"), exist_ok=True)
    path = os.path.join(OUT, "T22", "team22.step")
    _tube_step(path, [(2000.0, 270.0, 800.0), (3080.0, 394.0, 239.0)])
    st = study(bodies={"1": {"kind": "coil", "mode": "J", "J": 22.5, "axis": [0, 0, 1]},
                       "2": {"kind": "coil", "mode": "J", "J": -22.5, "axis": [0, 0, 1]}},
               h=250.0, circle=24, air_factor=3.0, grow=0.3)
    m, res = solve("T22", st, {"kind": "file", "path": path, "dims": {}})
    for s, r in res.items():
        w = r.mag["energy"] / 1e6
        report("T22", abs(rel(w, 180.0277)) < 0.01,
               f"{s}: stored energy {w:.4f} MJ vs published 180.0277 MJ ({rel(w, 180.0277) * 100:+.3f} %) [band 1 %]")


# TEAM 13 measured mean |B| (T) in the steel, 1000 AT (problem statement, measured table, gaps G = 0.52 / 0.47 mm)
T13_MEAS = {1: (1.333, 1.354), 2: (1.329, 1.339), 3: (1.286, 1.304), 4: (1.225, 1.245), 5: (1.129, 1.138),
            6: (0.985, 0.982), 7: (0.655, 0.674), 8: (0.259, 0.263), 9: (0.453, 0.451), 10: (0.554, 0.563),
            11: (0.637, 0.641), 12: (0.698, 0.706), 13: (0.755, 0.763), 14: (0.809, 0.819), 15: (0.901, 0.907),
            16: (0.945, 0.958), 17: (0.954, 0.968), 18: (0.956, 0.968), 19: (0.960, 0.971), 20: (0.965, 0.973),
            21: (0.970, 0.982), 22: (0.974, 0.985), 23: (0.981, 0.991), 24: (0.984, 0.995), 25: (0.985, 0.995)}
T13_EDGE = (7, 8, 9)       # at the ends of the plate and next to the gap: reported, not scored (steep gradients)


def team13_step(path):
    """TEAM 13 geometry (problem statement Fig. 1, mm): coil a rounded square ring (outer 200 x 200 R50, inner
    150 x 150 R25, z -50..50); steel channels 3.2 thick, x 2.1..125.3, y 15..65, z -63.2..63.2, open towards the
    centre, and the same turned 180 deg about z; centre plate x -1.6..1.6, y -25..25, z -63.2..63.2."""
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    so = occ.addRectangle(-100, -100, -50, 200, 200, roundedRadius=50)
    si = occ.addRectangle(-75, -75, -50, 150, 150, roundedRadius=25)
    ring, _ = occ.cut([(2, so)], [(2, si)])
    occ.extrude(ring, 0, 0, 100)
    a = occ.addBox(2.1, 15, -63.2, 123.2, 50, 126.4)
    b = occ.addBox(1.1, 14, -60, 121, 52, 120)
    ch, _ = occ.cut([(3, a)], [(3, b)])
    occ.rotate(occ.copy(ch), 0, 0, 0, 0, 0, 1, np.pi)
    occ.addBox(-1.6, -25, -63.2, 3.2, 50, 126.4)
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def t13_sections(m, B):
    """Mean |B| (flux / area) over the search-coil sections of Table 1 (the coil body numbers: 2 = the channel at
    x > 0, 4 = the centre plate)."""
    out = {}
    for i, z in enumerate([0, 10, 20, 30, 40, 50, 60]):
        f, a = M.section_flux(m, B, [0, 0, z], [0, 0, 1], body=4)
        out[1 + i] = abs(f) / (a * 1e-6)
    for i, x in enumerate([2.1, 10, 20, 30, 40, 50, 60, 80, 100, 110, 122.1]):
        xx = x + (0.05 if x == 2.1 else (-0.05 if x == 122.1 else 0))
        f, a = M.section_flux(m, B, [xx, 0, 0], [1, 0, 0], body=2, keep=lambda c: c[:, 2] > 0)
        out[8 + i] = abs(f) / (a * 1e-6)
    for i, z in enumerate([60, 50, 40, 30, 20, 10, 0]):
        zz = z - (0.05 if z == 60 else 0)
        f, a = M.section_flux(m, B, [0, 0, zz], [0, 0, 1], body=2, keep=lambda c: c[:, 0] > 100)
        out[19 + i] = abs(f) / (a * 1e-6)
    return out


def t13():
    os.makedirs(os.path.join(OUT, "T13"), exist_ok=True)
    path = os.path.join(OUT, "T13", "team13.step")
    team13_step(path)
    steel = {"kind": "nonlinear", "bh": "TEAM 13 steel (Nakata)"}
    st = study(bodies={"1": {"kind": "coil", "mode": "NI", "NI": 1000.0, "axis": [0, 0, 1], "h": 10.0},
                       "2": dict(steel), "3": dict(steel), "4": dict(steel)},
               h=3.2, circle=16, air_factor=2.0, grow=0.4, order=2, forces=[])
    m, res = solve("T13", st, {"kind": "file", "path": path, "dims": {}})
    names = dict(zip(m.bodies, m.body_names))
    bb = {b: (m.nodes[m.tets[m.tet_body == b][:, :4]].reshape(-1, 3).min(0)) for b in m.bodies if b < 900000}
    if not (bb[2][0] > 2 and bb[4][0] < -1 and bb[1][0] < -99):
        report("T13", False, f"body numbering not as expected: {names}, {bb}")
        return
    for s, r in res.items():
        sec = t13_sections(m, np.asarray(r.mag["B_el"], float))
        errs = {}
        for k, (g52, g47) in T13_MEAS.items():
            lo, hi = min(g52, g47), max(g52, g47)
            v = sec[k]
            errs[k] = 0.0 if lo <= v <= hi else (v / hi - 1 if v > hi else v / lo - 1)
            print(f"    T13 {s} No. {k:2d}: {v:.4f} T (measured {g52:.3f} / {g47:.3f}) {errs[k] * 100:+.1f} %"
                  f"{'  (not scored)' if k in T13_EDGE else ''}", flush=True)
        scored = [abs(e) for k, e in errs.items() if k not in T13_EDGE]
        report("T13", max(scored) < 0.10,
               f"{s}: mean flux density in the steel at {len(scored)} search coils within {max(scored) * 100:.1f} % "
               f"of the measured range (mean {np.mean(scored) * 100:.1f} %; Newton {r.mag['newton']}) [band 10 %]")


CASES = {"S1": s1, "S2": s2, "S3": s3, "C1": c1, "F1": f1, "T22": t22, "T13": t13}
DEFAULT = ["S1", "S2", "S3", "C1", "F1", "T22"]


def main(args):
    which = [a for a in args if a in CASES] or DEFAULT
    SOLVERS[:] = [a for a in args if a in M.SOLVERS] or M.available()
    print(f"solvers: {SOLVERS}", flush=True)
    if len(SOLVERS) < 2:
        print("WARNING: fewer than two solvers - no cross-check", flush=True)
    for c in which:
        try:
            CASES[c]()
        except Exception as e:  # noqa: BLE001 - a crashed case is a FAIL with its reason, the others still run
            import traceback
            traceback.print_exc()
            report(c, False, f"crashed: {e}")
    bad = [k for k, v in RESULTS.items() if not all(v)]
    print("ALL PASS" if not bad else f"SOME FAIL: {bad}")
    return 0 if not bad else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
