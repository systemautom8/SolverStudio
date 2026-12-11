"""DEM benchmarks through the container/wall path (identical start for both engines).

D2 single ball, d = 4 mm, dropped from 30 mm above the floor of a closed 60 mm box, e = 0.8:
   first rebound apex = e^2 h = 19.2 mm above the floor (independent of contact stiffness).  2 % tolerance.
D3 1000 glass beads (d = 3 mm, e = 0.6, mu = 0.5) settle in a 30 x 30 x 120 mm box for 0.8 s:
   both engines must keep all particles, come to rest (mean speed < 5 mm/s) and agree on the centre-of-
   mass height within 5 %; core packing fraction (2 diameters from walls, floor and surface) in the random-packing range 0.55-0.66.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.dem import model as dm, run_dem  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "dem_wall")


def box(dims, tag):
    g = {"kind": "box", "path": "", "dims": dims, "scale_to_mm": 1.0}
    return g, mesher.run_mesher(g, "tess", 1.0, 0.3, os.path.join(OUT, tag, "geo"))


def main():
    ok = True
    # ---------------- D2
    geo, surf = box({"x": 60, "y": 60, "z": 60}, "D2")
    st = dm.DemStudy(name="D2", geometry=geo, count=1, diameter_mm=4.0, restitution=0.8, friction=0.0, end_time=0.25,
                     frames=2500, soften_to=5e7)
    wd = os.path.join(OUT, "D2")
    run_dem.write_inputs(st, surf, wd)
    h = 0.030
    r = 0.002
    # off the floor diagonals (x = +-y): a ball on a facet edge touches two facets (see README)
    np.save(os.path.join(wd, "pos0.npy"), np.array([[0.010, -0.020, r + h]]))
    for eng in ("LIGGGHTS", "Yade"):
        res = run_dem.run(eng, st, wd)
        z = res.pos[:, 0, 2] - r
        vz = res.vel[:, 0, 2]
        bounce = np.nonzero((vz[:-1] < 0) & (vz[1:] > 0))[0]
        after = z[bounce[0] + 1:] if len(bounce) else z
        apex = after[:np.argmax(np.diff(after) < 0) + 1].max() if len(after) > 2 else np.nan
        e = (apex - 0.8 ** 2 * h) / (0.8 ** 2 * h) * 100
        good = abs(e) < 2
        ok &= good
        print(f"D2 {eng:9s} rebound apex {apex * 1000:.3f} mm (theory {0.64 * h * 1000:.3f}, {e:+.2f} %)  "
              f"{'PASS' if good else 'FAIL'}  [{res.seconds:.0f} s]")
    # ---------------- D3
    geo, surf = box({"x": 30, "y": 30, "z": 120}, "D3")
    st = dm.DemStudy(name="D3", geometry=geo, count=1000, diameter_mm=3.0, restitution=0.6, friction=0.5, end_time=0.8,
                     frames=40, soften_to=5e7)
    wd = os.path.join(OUT, "D3")
    run_dem.write_inputs(st, surf, wd)
    vals = {}
    for eng in ("LIGGGHTS", "Yade"):
        res = run_dem.run(eng, st, wd)
        k = dm.key_outputs(st, res)
        p = res.pos[-1]
        top = np.sort(p[:, 2])[-60:].mean()
        core = (np.abs(p[:, 0]) < 0.0105) & (np.abs(p[:, 1]) < 0.0105) & (p[:, 2] > 0.006) & (p[:, 2] < top - 0.006)
        vol = 0.021 * 0.021 * (top - 0.012)
        phi = core.sum() * 4 / 3 * np.pi * 0.0015 ** 3 / vol      # core packing, away from walls/floor/surface
        vals[eng] = k["centre of mass height (mm)"]
        good = k["particles retained at end"] == 1000 and k["mean speed at end (mm/s)"] < 5 and 0.55 <= phi <= 0.66
        ok &= good
        print(f"D3 {eng:9s} retained {k['particles retained at end']:.0f}, COM {vals[eng]:.3f} mm, mean speed "
              f"{k['mean speed at end (mm/s)']:.2f} mm/s, packing {phi:.3f}  {'PASS' if good else 'FAIL'}  [{res.seconds:.0f} s]")
    a, b = vals.values()
    agree = abs(a - b) / max(a, b) < 0.05
    ok &= agree
    print(f"D3 cross-check: COM differs {abs(a - b) / max(a, b) * 100:.2f} %  {'PASS' if agree else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())


def silo_step(path):
    """Flat-bottom silo: cylinder R 20 mm (z 5..65) on an orifice cylinder r 6 mm (z 0..5)."""
    import gmsh
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("silo")
    a = gmsh.model.occ.addCylinder(0, 0, 5, 0, 0, 60, 20)
    b = gmsh.model.occ.addCylinder(0, 0, 0, 0, 0, 5.0001, 6)
    gmsh.model.occ.fuse([(3, a)], [(3, b)])
    gmsh.model.occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def d4():
    """D4 silo discharge vs Beverloo: W = C rho_b sqrt(g) (D0 - k d)^2.5, C = 0.58, k = 1.5,
    rho_b = 0.6 rho_p. Steady rate from the discharged count between 20 % and 70 % of the total
    discharged. Engines agree within 10 %; Beverloo (empirical) within 25 %."""
    import math
    wd = os.path.join(OUT, "D4")
    os.makedirs(wd, exist_ok=True)
    step = os.path.join(wd, "silo.step")
    silo_step(step)
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(wd, "geo"))
    outlet = surf.find_face([0, 0, 0])
    d, rho = 2.5, 2500.0
    st = dm.DemStudy(name="D4", geometry=geo, outlets=[outlet], count=2500, diameter_mm=d, restitution=0.6,
                     friction=0.5, end_time=2.0, frames=100, soften_to=5e7)
    run_dem.write_inputs(st, surf, wd)
    mp = rho * math.pi / 6 * (d / 1000) ** 3
    W = 0.58 * 0.6 * rho * math.sqrt(9.81) * ((12 - 1.5 * d) / 1000) ** 2.5 / mp       # particles/s
    rates, ok = {}, True
    for eng in ("LIGGGHTS", "Yade"):
        res = run_dem.run(eng, st, wd)
        n = res.retained()
        out = n[0] - n
        tot = out[-1]
        i0 = np.argmax(out >= 0.2 * tot)
        i1 = np.argmax(out >= 0.7 * tot)
        rate = (out[i1] - out[i0]) / (res.times[i1] - res.times[i0]) if i1 > i0 else float("nan")
        rates[eng] = rate
        e = (rate - W) / W * 100
        good = abs(e) < 25
        ok &= good
        print(f"D4 {eng:9s} discharged {tot} of 2500 in 2 s, steady rate {rate:.1f} /s (Beverloo {W:.1f} /s, "
              f"{e:+.1f} %)  {'PASS' if good else 'FAIL'}  [{res.seconds:.0f} s]")
    a, b = rates.values()
    agree = abs(a - b) / max(a, b) < 0.10
    print(f"D4 cross-check: rates differ {abs(a - b) / max(a, b) * 100:.1f} %  {'PASS' if agree else 'FAIL'}")
    return ok and agree


if __name__ == "__main__" and len(sys.argv) > 1 and sys.argv[1] == "d4":
    sys.exit(0 if d4() else 1)
