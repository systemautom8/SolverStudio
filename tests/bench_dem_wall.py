"""DEM benchmarks through the container/wall path (identical start for both engines), on the two engines the program
runs (run_dem.engines(): LAMMPS + Kratos DEM from the Windows solver pack, else LIGGGHTS + Yade in WSL; engines=A,B on
the command line picks them by name; `d2`, `d3`, `d4`: only these; without a name D2 and D3).

D2 single ball, d = 4 mm, dropped from 30 mm above the floor of a closed 60 mm box, e = 0.8:
   first rebound apex = e^2 h = 19.2 mm above the floor (the restitution is by definition the ratio of the speeds after
   and before the hit, and v^2 = 2 g h: C. S. Sandeep, L. Luo, K. Senetakis, Materials 13 (2020) 814, eqs. 3 and 4,
   https://doi.org/10.3390/ma13040814), independent of the contact stiffness.  2 % tolerance.
   Also with gravity along -Y (as SOLIDWORKS parts are drawn), and on the shared edge and the shared corner of the
   floor's triangles, where a ball touches two or four of them at once: the same height, 2 % (LAMMPS and Kratos DEM;
   Yade counts the triangles separately, README "a known DEM engine limitation", so it is printed only). Each with the
   program's own time step and with half of it.
D3 1000 glass beads (d = 3 mm, e = 0.6, mu = 0.5) settle in a 30 x 30 x 120 mm box for 0.8 s:
   both engines must keep all particles, come to rest (mean speed < 5 mm/s) and agree on the centre-of-mass height
   within 5 %; core packing fraction (2 diameters from walls, floor and surface) in the random-packing range 0.55-0.66
   (loosest 0.555: G. Y. Onoda and E. G. Liniger, Phys. Rev. Lett. 64, 2727 (1990); poured 0.60, shaken 0.637: G. D. Scott,
   Nature 188, 908 (1960)). The height itself: 1000 beads have 14.14 cm^3 of glass, so a bed of packing 0.55 to 0.66 in this
   box is 28.6 to 23.8 mm high and its centre of mass at 14.3 to 11.9 mm; walls loosen the bed near them, so up to
   15.7 mm (packing 0.50) is let through. (Until 2026-12-25 the height was measured from the lowest START bead and read
   -52.9 mm for both engines, and the comparison could not fail on negative numbers.)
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


def engines():
    """The engines to compare: engines=A,B from the command line, else the program's own choice."""
    for a in sys.argv[1:]:
        if a.startswith("engines="):
            return [e for e in a.split("=", 1)[1].split(",") if e]
    return run_dem.engines()


def main():
    ok = True
    ENG = engines()
    which = [a for a in sys.argv[1:] if a in ("d2", "d3")] or ["d2", "d3"]
    print(f"engines: {run_dem.engines_text(ENG)}", flush=True)
    if len(ENG) < 2:
        print("FAIL: two DEM engines are needed for the cross-check")
        return 1
    if "d2" in which:
        ok &= d2(ENG)
    if "d3" in which:
        ok &= d3(ENG)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


def d2(ENG):
    ok = True
    h, r = 0.030, 0.002
    geo, surf = box({"x": 60, "y": 60, "z": 60}, "D2")
    # the ball's place on the floor (x, y): inside a triangle, on an edge two of them share, on the corner of four
    for tag, xy, g in (("inside a wall triangle", (0.010, -0.020), (0, 0, -9.81)),
                       ("gravity along -Y", None, (0, -9.81, 0)),
                       ("on a shared edge", "edge", (0, 0, -9.81)), ("on a shared corner", "corner", (0, 0, -9.81))):
        st = dm.DemStudy(name="D2", geometry=geo, count=1, diameter_mm=4.0, restitution=0.8, friction=0.0, end_time=0.25,
                         frames=500, soften_to=5e7, gravity=list(g))     # (0.5 ms apart: 0.3 um at the top)
        wd = os.path.join(OUT, "D2_" + "".join(c for c in tag if c.isalnum()))
        run_dem.write_inputs(st, surf, wd)
        up = st.up()
        if xy is None:                                      # above the -Y wall (y = -30 mm), away from its edges
            p0 = np.array([0.010, -0.030 + r + h, 0.020])
        else:
            if isinstance(xy, str):
                wm = run_dem.wall_mesh(st, wd)              # the floor's own triangles
                T = wm.nodes[wm.tris[wm.tri_face == wm.find_face([0, 0, 0])]][:, :, :2] / 1000.0
                P = np.unique(np.round(T.reshape(-1, 2), 9), axis=0)
                inner = [p for p in P if np.abs(p).max() < 0.0299]
                if xy == "corner":
                    if not inner:
                        print("D2 on a shared corner: the floor has no inner corner", flush=True)
                        continue
                    xy = inner[0]
                else:                                       # the middle of an edge that is not on the floor's rim
                    E = [(t[i] + t[(i + 1) % 3]) / 2 for t in T for i in range(3)]
                    xy = [m for m in E if np.abs(m).max() < 0.0299][0]
                on = sum(_touches(np.asarray(xy, float), t) for t in T)
                tag += f" ({on} triangles)"
            p0 = np.array([xy[0], xy[1], r + h])
        np.save(os.path.join(wd, "pos0.npy"), p0[None, :])
        floor = float(np.load(os.path.join(wd, "floor.npy")))
        t0 = st.timestep()
        for f in (1.0, 0.5):
            st.timestep = lambda f=f: t0 * f                # the program's own time step, and half of it
            for eng in ENG:
                res = run_dem.run(eng, st, wd)
                z = res.pos[:, 0] @ up - floor - r
                vz = res.vel[:, 0] @ up
                bounce = np.nonzero((vz[:-1] < 0) & (vz[1:] > 0))[0]
                after = z[bounce[0] + 1:] if len(bounce) else z
                apex = after[:np.argmax(np.diff(after) < 0) + 1].max() if len(after) > 2 else np.nan
                e = (apex - 0.8 ** 2 * h) / (0.8 ** 2 * h) * 100
                info = eng == "Yade" and "shared" in tag
                good = abs(e) < 2 or info
                ok &= good
                print(f"D2 {eng:10s} {tag}, time step x {f:g}: rebound apex {apex * 1000:.3f} mm (theory "
                      f"{0.64 * h * 1000:.3f}, {e:+.2f} %)  {'info' if info else 'PASS' if good else 'FAIL'}  "
                      f"[{res.seconds:.0f} s]", flush=True)
    return ok


def _touches(p, t, tol=1e-9):
    """The point p of the plane lies in triangle t or on its rim."""
    a, b, c = t
    s = [(q[0] - o[0]) * (p[1] - o[1]) - (q[1] - o[1]) * (p[0] - o[0]) for o, q in ((a, b), (b, c), (c, a))]
    return all(x >= -tol for x in s) or all(x <= tol for x in s)


def d3(ENG):
    ok = True
    geo, surf = box({"x": 30, "y": 30, "z": 120}, "D3")
    st = dm.DemStudy(name="D3", geometry=geo, count=1000, diameter_mm=3.0, restitution=0.6, friction=0.5, end_time=0.8,
                     frames=40, soften_to=5e7)
    wd = os.path.join(OUT, "D3")
    run_dem.write_inputs(st, surf, wd)
    vals = {}
    for eng in ENG:
        res = run_dem.run(eng, st, wd)
        k = dm.key_outputs(st, res)
        p = res.pos[-1]
        top = np.sort(p[:, 2])[-60:].mean()
        core = (np.abs(p[:, 0]) < 0.0105) & (np.abs(p[:, 1]) < 0.0105) & (p[:, 2] > 0.006) & (p[:, 2] < top - 0.006)
        vol = 0.021 * 0.021 * (top - 0.012)
        phi = core.sum() * 4 / 3 * np.pi * 0.0015 ** 3 / vol      # core packing, away from walls/floor/surface
        com = vals[eng] = k["centre of mass height (mm)"]
        good = k["particles retained at end"] == 1000 and k["mean speed at end (mm/s)"] < 5 and 0.55 <= phi <= 0.66
        # the box's floor is at z = 0: the height the study reports is the mean z of the equal beads
        good &= abs(com - p[:, 2].mean() * 1000) < 1e-6 * com
        V = 1000 * np.pi / 6 * 3.0 ** 3                              # glass, mm^3
        lo, hi = V / (0.66 * 900) / 2, V / (0.50 * 900) / 2
        good &= lo <= com <= hi
        ok &= good
        print(f"D3 {eng:10s} retained {k['particles retained at end']:.0f}, centre of mass {com:.3f} mm above the floor (packing "
              f"0.66 to 0.50: {lo:.1f} to {hi:.1f}), mean speed {k['mean speed at end (mm/s)']:.2f} mm/s, packing {phi:.3f}  "
              f"{'PASS' if good else 'FAIL'}  [{res.seconds:.0f} s]", flush=True)
    a, b = vals.values()
    agree = abs(a - b) / max(abs(a), abs(b)) < 0.05
    ok &= agree
    print(f"D3 cross-check: the centre of mass differs by {abs(a - b) / max(abs(a), abs(b)) * 100:.2f} % [limit 5 %]  "
          f"{'PASS' if agree else 'FAIL'}")
    return ok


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
    """D4 silo discharge vs Beverloo: W = C rho_b sqrt(g) (D0 - k d)^2.5, C = 0.58, k = 1.5 (W. A. Beverloo, H. A.
    Leniger, J. van de Velde, Chem. Eng. Sci. 15, 260 (1961); the values for spheres: thermopedia.com/content/821), rho_b = 0.6 rho_p.
    Steady rate from the discharged count between 20 % and 70 % of the total discharged. Engines agree within 10 %;
    Beverloo (empirical) within 25 %.

    D0 is the 12 mm of the CAD model. From 2026-12-11 to 2026-12-24 this benchmark took the hole as the engines got it
    (a heptagon with 13 % less area, 638 instead of 824 per s) and so hid a fault of the program: whoever draws a 12 mm
    hole wants the flow of a 12 mm hole. The walls are round now (run_dem.wall_mesh, tests/check_dem.py K2); the area
    must be within 1 % of the circle's. (LAMMPS, three seeds each, 2026-12-25: 586 per s with the heptagon, 758 with 36
    sides, 766 with 72.)

    A weak reference: the bed is only 27 mm deep, and the law holds above 1.2 times the width of the silo (48 mm: C.
    Mankoc et al., Granular Matter 9, 407 (2007), p. 1, https://arxiv.org/abs/0707.4550); a hole of 4.8 particles can
    block at any moment (below about 6: R. S. Sharma et al. (2025), https://arxiv.org/abs/2509.14415; their newer law
    gives 791 per s). tests/bench_dem_ref.py R6 keeps to both conditions."""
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

    def beverloo(D0_mm):
        return 0.58 * 0.6 * rho * math.sqrt(9.81) * ((D0_mm - 1.5 * d) / 1000) ** 2.5 / mp       # particles/s
    wm = run_dem.wall_mesh(st, wd)                       # the walls the engines get (outlet = the open face)
    P = wm.nodes
    t = wm.tris[np.isin(wm.tri_face, st.outlets)]
    A = 0.5 * np.linalg.norm(np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]]), axis=1).sum()   # mm^2
    W = beverloo(12.0)
    ok = abs(A / (math.pi * 36) - 1) < 0.01
    print(f"D4 the hole as the engines get it: {A:.2f} mm^2 (circle {math.pi * 36:.2f}, {(A / (math.pi * 36) - 1) * 100:+.2f} %) "
          f"[limit 1 %]  {'PASS' if ok else 'FAIL'}; Beverloo {W:.1f} /s", flush=True)
    rates = {}
    ENG = engines()
    print(f"engines: {run_dem.engines_text(ENG)}", flush=True)
    for eng in ENG:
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
        print(f"D4 {eng:10s} discharged {tot} of 2500 in 2 s, steady rate {rate:.1f} /s (Beverloo {W:.1f} /s, "
              f"{e:+.1f} %)  {'PASS' if good else 'FAIL'}  [{res.seconds:.0f} s]")
    a, b = rates.values()
    agree = abs(a - b) / max(a, b) < 0.10
    print(f"D4 cross-check: rates differ {abs(a - b) / max(a, b) * 100:.1f} %  {'PASS' if agree else 'FAIL'}")
    print("ALL PASS" if ok and agree else "SOME FAIL")
    return ok and agree


if __name__ == "__main__":
    # (before 2026-12-11 the plain main() ran first, so `d4` was never reached from the command line)
    if "d4" in sys.argv[1:]:
        sys.exit(0 if d4() else 1)
    sys.exit(main())
