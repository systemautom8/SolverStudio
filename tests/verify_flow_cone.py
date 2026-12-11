"""Compressible verification 3: external supersonic flow, cone at zero incidence, Mach 2 (inviscid air).

Cone with a 10 degree half-angle, 50 mm long (base radius 8.816 mm), apex pointing upstream (tip cut off at
0.1 mm radius, see make_step; a perfectly sharp cone was also run on OpenFOAM alone: +0.11 %); free stream Mach 2,
101325 Pa, 288.15 K. Exact solution (Taylor-Maccoll equation, integrated in flowstudio.gas.cone_shock):
    conical shock at 31.21 deg, surface pressure / free-stream pressure 1.29252 (pressure coefficient 0.1045),
    surface Mach number 1.8340.
Checks, for OpenFOAM v2412 (rhoCentralFoam) and SU2:
    mean pressure on the cone surface (10 mm < x < 45 mm) within 2 % of exact;
    the two solvers agree on that pressure within 2 %.
The total drag is NOT a result of this model: it includes the flat base, and the pressure in the wake of an
inviscid flow is not determined by the equations (it depends on the scheme's numerical dissipation). Measured
2026-12-07: drag coefficient 0.409 (OpenFOAM) against 0.252 (SU2), forebody alone 0.1045 exact - the base pressure
is 0.15 and 0.59 of the free-stream pressure respectively. What the test checks about it: the application's own
cross-check (solverstudio.modules.cfd.crosscheck) must mark the study as "disagree" (red, UNVERIFIED banner)
whenever the two drag values differ by more than its 5 % tolerance - it must never show such a drag as verified.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import model, pipeline, results, gas  # noqa: E402

WORK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "flow_cone")
HALF, LEN, MACH = 10.0, 50.0, 2.0
RB = LEN * math.tan(math.radians(HALF))
TIP = 0.1                      # mm, radius of the flat at the tip


def make_step(path):
    import gmsh
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    # The tip is cut off at radius TIP (a 0.57 mm long piece of a 50 mm cone; the conical surface itself is
    # unchanged): a perfectly sharp apex cannot be body-fitted by Gmsh for SU2 (see su2.make_mesh). The pressure
    # is sampled from x = 10 mm on, 35 tip-flat diameters downstream.
    x0 = TIP / math.tan(math.radians(HALF))
    gmsh.model.occ.addCone(x0, 0, 0, LEN - x0, 0, 0, TIP, RB)
    gmsh.model.occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def study(level):
    os.makedirs(WORK, exist_ok=True)
    step = os.path.join(WORK, "cone.step")
    make_step(step)
    st = model.Study(name="cone", type="external")
    st.geometry = model.Geometry(kind="file", path=step)
    st.gas = model.GasSettings(enabled=True)
    a = gas.state(st)["a"]
    st.external = model.ExternalFlow(direction=[1, 0, 0], speed=MACH * a, upstream=0.5, downstream=1.5, sides=1.2)
    st.mesh.level = level
    st.solve.max_iterations = 16000
    return st


def cone_pressure(x, r, p):
    """Mean pressure of surface samples on the conical face, 10 mm < x < 45 mm."""
    sel = (x > 10) & (x < 45) & (np.abs(r - x * math.tan(math.radians(HALF))) < 0.25)
    return float(np.mean(p[sel])), int(sel.sum())


def main(which="both", level=4):
    st = study(level)
    beta, mc, ps = gas.cone_shock(MACH, HALF)
    p_inf = st.gas.pressure
    q = 0.5 * st.gas.gamma * p_inf * MACH ** 2
    print(f"Taylor-Maccoll: shock {beta:.2f} deg, surface pressure ratio {ps:.5f}, forebody drag coefficient "
          f"{(ps - 1) * p_inf / q:.4f}")
    ok, got = True, {}
    pl = None
    if which in ("both", "of"):
        pl, res, job = pipeline.run_blocking(st, WORK)
        if not res.get("ok"):
            print("FAIL: OpenFOAM run did not finish:", res.get("msg"))
            return 1
        r = results.Results(WORK, st)
        g = {k: v for k, v, _ in r.goal_table(pl)}
        body = r.patches["body"]
        c = np.asarray(body.cell_centers().points)
        pc, n = cone_pressure(c[:, 0], np.hypot(c[:, 1], c[:, 2]), np.asarray(body.cell_data["p"]))
        got["OpenFOAM v2412"] = (pc, g["Drag coefficient Cd (frontal area)"],
                                 f"{r.n_cells:,} cells, {job.steps} iterations, {n} surface samples")
    if which in ("both", "su2"):
        import pyvista as pv
        from flowstudio import case
        from solverstudio.modules.cfd import su2
        wd = os.path.join(WORK, "su2")
        surf = pipeline.surface(st, WORK)
        if pl is None:
            pl = case.plan(st, surf)
        print(su2.make_mesh(st, pl, wd, h_surf=su2.crosscheck_size(st, pl)), flush=True)
        # 1500 iterations: the forebody pressure is settled long before (the wake never settles: inviscid base flow)
        su2.write_cfg_gas(st, pl, wd, iters=1500, surf=surf)
        t = su2.run(wd, threads=12)
        h, it = su2.history(wd)
        m = pv.read(os.path.join(wd, "flow.vtu"))
        P = np.asarray(m.points) * 1000.0
        rr = np.hypot(P[:, 1], P[:, 2])
        sel = np.abs(rr - P[:, 0] * math.tan(math.radians(HALF))) < 1e-3 * LEN        # nodes on the cone
        pc, n = cone_pressure(P[sel, 0], rr[sel], np.asarray(m.point_data["Pressure"])[sel])
        got["SU2"] = (pc, h["CD"], f"{m.n_cells:,} cells, {it} iterations, {t:.0f} s, {n} surface nodes")
    for name, (pc, cd, info) in got.items():
        e = (pc / p_inf - ps) / ps * 100
        good = abs(e) < 2
        ok &= good
        print(f"{name:15s} cone surface pressure ratio {pc / p_inf:.4f} (exact {ps:.4f}, {e:+.2f} %), drag coefficient "
              f"with base {cd:.4f}  [{info}]  {'PASS' if good else 'FAIL'}")
    if len(got) == 2:
        (pa, ca, _), (pb, cb, _) = got.values()
        dp, dc = abs(pa - pb) / max(pa, pb) * 100, abs(ca - cb) / max(abs(ca), abs(cb)) * 100
        good = dp < 2
        ok &= good
        print(f"OpenFOAM vs SU2: surface pressure differs {dp:.2f} %  {'PASS' if good else 'FAIL'}")
        if which == "both":
            from solverstudio.modules.cfd import crosscheck
            status, rows, worst = crosscheck.compare(st, r, wd, pl)
            want = "verified" if dc <= crosscheck.TOL * 100 else "disagree"
            good = status == want
            ok &= good
            print(f"total drag coefficient (with the base, not a result of an inviscid model): {ca:.4f} against {cb:.4f}, "
                  f"{dc:.1f} % apart -> the application's cross-check says '{status}' (must be '{want}')  "
                  f"{'PASS' if good else 'FAIL'}")
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else "both", int(sys.argv[2]) if len(sys.argv) > 2 else 4))
