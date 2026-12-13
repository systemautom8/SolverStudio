"""Impact cross-check solver benchmarks (solverstudio.modules.impact.explicit) and comparison with OpenRadioss.

I1 elastic steel bar 10 x 10 x 200 mm at 1 m/s onto a rigid wall: F = rho c A v0, T = 2L/c, impulse 2 m v0,
   rebound velocity = v0 (elastic). Tolerances: F 5 %, T 8 %, impulse 2 %, rebound 3 % (1-D theory: a 3-D bar
   keeps ~1.3 % of its momentum in lateral/dispersive motion - OpenRadioss shows the same 0.3096 N s).
I2 same bar, OpenRadioss vs the explicit check: impulse and plateau force within 3 %.
"""
import math
import os
import sys
import threading

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from impactstudio import materials, model, mesher, deck, solver, results  # noqa: E402
from solverstudio.modules.impact import explicit  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "impact")


def bar_study(mesh, m, v=1.0):
    st = model.Study(name="bar_impact", type="impact")
    st.geometry = model.Geometry(kind="box", dims={"x": 10, "y": 10, "z": 200})
    st.bodies = [model.BodySetup(tag=t, name=nm, material=m.to_dict(), initial_velocity=[0, 0, -v])
                 for t, nm in zip(mesh.bodies, mesh.body_names)]
    st.floor = model.Floor(enabled=True, point=[0, 0, -0.001], normal=[0, 0, 1], friction=0.0)
    st.run = model.RunSettings(end_time_ms=0.12, frames=12, self_contact=False)
    return st


def plateau(t, imp, T):
    sel = (t > 0.15 * T) & (t < 0.85 * T)
    return np.polyfit(t[sel], imp[sel], 1)[0] * 1000.0


def radioss(st, mesh, work):
    deck.write(st, mesh, work)
    starter, engine, t_end = deck.write(st, mesh, work)
    done, res = threading.Event(), {}
    job = solver.Job(solver.find_install(), work, "model", t_end,
                     on_done=lambda ok, msg: (res.update(ok=ok, msg=msg), done.set()))
    job.start()
    done.wait()
    if not res["ok"]:
        raise RuntimeError(res)
    th = results.TimeHistory.find(work, "model")
    return th.floor_force()


def main():
    ok = True
    work = os.path.join(OUT, "bar")
    mesh = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 200}, "scale_to_mm": 1.0},
                             "mesh", 2.5, 0.5, work)
    m = materials.get("Rigid-ish steel (elastic)")
    st = bar_study(mesh, m)
    print("mesh z range", mesh.nodes[:, 2].min(), mesh.nodes[:, 2].max())
    r = explicit.run(st, mesh)
    print("explicit:", r["info"])
    E, rho = m.E * 1e9, m.density
    c = math.sqrt(E / rho)
    F = rho * c * 1e-4 * 1.0
    T = 2 * 0.2 / c * 1000
    I = 2 * rho * 1e-4 * 0.2 * 1.0
    t, imp = r["t"], r["impulse"]
    Fp = plateau(t, imp, T)
    tc = t[imp > 0.995 * imp.max()].min()
    vreb = r["v_n"][-1]
    errs = (abs(Fp / F - 1), abs(tc / T - 1), abs(imp.max() / I - 1), abs(vreb / 1.0 - 1))
    good = errs[0] < 0.05 and errs[1] < 0.08 and errs[2] < 0.02 and errs[3] < 0.03
    ok &= good
    print(f"I1 F {Fp:.1f} N (theory {F:.1f}, {errs[0] * 100:.2f} %), T {tc:.4f} ms ({T:.4f}, {errs[1] * 100:.2f} %), "
          f"impulse {imp.max():.5f} N s ({I:.5f}, {errs[2] * 100:.2f} %), rebound {vreb:.4f} m/s  "
          f"{'PASS' if good else 'FAIL'}")
    tr, fr, ir = radioss(st, mesh, os.path.join(OUT, "bar_radioss"))
    Fr = plateau(tr, ir, T)
    d1, d2 = abs(ir.max() / imp.max() - 1), abs(Fr / Fp - 1)
    good = d1 < 0.03 and d2 < 0.03
    ok &= good
    print(f"I2 OpenRadioss impulse {ir.max():.5f} vs {imp.max():.5f} ({d1 * 100:.2f} %), plateau {Fr:.1f} vs {Fp:.1f} N "
          f"({d2 * 100:.2f} %)  {'PASS' if good else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__" and len(sys.argv) == 1:
    sys.exit(main())


def drop_test():
    """I3 aluminium 6061-T6 block 20 x 20 x 40 mm dropped end-on at 40 m/s (plastic): OpenRadioss vs check."""
    from solverstudio.modules.impact import crosscheck
    work = os.path.join(OUT, "drop")
    mesh = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 20, "y": 20, "z": 40}, "scale_to_mm": 1.0},
                             "mesh", 2.0, 0.5, work)
    m = materials.get("Aluminum 6061-T6")
    st = model.Study(name="drop", type="drop")
    st.geometry = model.Geometry(kind="box", dims={"x": 20, "y": 20, "z": 40})
    st.bodies = [model.BodySetup(tag=t, name=nm, material=m.to_dict()) for t, nm in zip(mesh.bodies, mesh.body_names)]
    st.drop = model.DropSetup(use_velocity=True, impact_velocity=40.0, friction=0.2)
    st.run = model.RunSettings(end_time_ms=0.25, frames=25, self_contact=False)
    r = explicit.run(st, mesh)
    print("explicit:", r["info"])
    rw = os.path.join(OUT, "drop_radioss")
    tr, fr, ir = radioss(st, mesh, rw)
    w = crosscheck.common_window(r["t"], tr)
    print(f"samples: check {len(r['t'])}, OpenRadioss {len(tr)}; force window {w * 1000:.2f} us")
    a = crosscheck.metrics_explicit(r, w)
    b = crosscheck.metrics_radioss(rw, r["mass"], float(np.dot(r["v0"], r["normal"])), window_ms=w,
                                   g_n=r.get("g_n", 0.0))
    status, rows = crosscheck.compare(b, a)
    for lab, va, vb, sp, tol in rows:
        print(f"I3 {lab:32s} OpenRadioss {va:12.5g}  check {vb:12.5g}  diff {sp * 100:6.2f} % (tol {tol * 100:g} %)")
    print(f"I3 {status}  {'PASS' if status == 'verified' else 'FAIL'}")
    return status == "verified"


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "drop":
    sys.exit(0 if drop_test() else 1)
