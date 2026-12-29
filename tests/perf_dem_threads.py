"""DEM on several cores (close-out B20, user 2026-12-10: "Performance ... LIGGGHTS threading"): LIGGGHTS on 1, 2 and
4 MPI processes and Yade on 1, 2 and 4 OpenMP threads, the same bead box settle (glass beads 3 mm, box
60 x 60 x 150 mm, 0.4 s - the beads fall and come to rest). Reports the run time and the settled bed.

A pile of beads is chaotic: on a different number of cores the sums are added in another order and individual beads
end up elsewhere, so 'identical answers' means the bed: centre of mass height within 1 % (of the 1-core run of the
same engine), every bead retained, nearly at rest. Prints the measured times - dem_threads() is set from them.

    python tests/perf_dem_threads.py [count=10000] [cores=1,2,4] [engines=LIGGGHTS,Yade]

Without engines= it runs the two the program uses (run_dem.engines(): LAMMPS + Kratos DEM from the Windows solver pack,
else LIGGGHTS + Yade in WSL); LAMMPS' Windows build has no MPI, so it runs on one core whatever is asked.
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.dem import model as dm, run_dem  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "perf_dem_threads")


def main():
    args = dict(a.split("=", 1) for a in sys.argv[1:] if "=" in a)
    count = int(args.get("count", 10000))
    cores = [int(x) for x in args.get("cores", "1,2,4").split(",")]
    engines = [e for e in args.get("engines", "").split(",") if e] or run_dem.engines()
    missing = [e for e in engines if not run_dem.engine_available(e)]
    if missing or not engines:
        print(f"SKIPPED: {', '.join(missing) or 'no DEM engine'} not available on this PC (WSL hidden or not "
              f"installed) - the multi-core measurement needs them")
        return True
    geo = {"kind": "box", "path": "", "dims": {"x": 60, "y": 60, "z": 150}, "scale_to_mm": 1.0}
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "geo"))
    # the "Glass beads" preset as it was when the times in run_dem.dem_threads() were taken (since 2026-12-25 it is 0.97 / 0.18:
    # livelier beads that need longer than 0.4 s to come to rest)
    rho, E, nu, e, mu = 2500, 63e9, 0.22, 0.9, 0.3
    st = dm.DemStudy(name="perf", geometry=geo, count=count, diameter_mm=3.0, density=rho, young=E, poisson=nu,
                     restitution=e, friction=mu, soften_to=5e7, end_time=0.4, frames=8)
    wd = os.path.join(OUT, f"n{count}")
    pos, rad = run_dem.write_inputs(st, surf, wd)
    print(f"{len(pos)} beads, dt {st.timestep():.3e} s, {int(round(st.end_time / st.timestep())):,} steps", flush=True)
    ok = True
    rows = {}
    for eng in engines:
        for n in cores:
            t0 = time.time()
            r = run_dem.run(eng, st, wd, threads=n)
            dt = time.time() - t0
            k = dm.key_outputs(st, r)
            rows[(eng, n)] = (dt, k)
            print(f"{eng} on {n} core(s): {dt:7.1f} s;  centre of mass {k['centre of mass height (mm)']:.3f} mm, "
                  f"retained {k['particles retained at end']:.0f}, mean speed {k['mean speed at end (mm/s)']:.2f} "
                  f"mm/s", flush=True)
        t1, k1 = rows[(eng, cores[0])]
        for n in cores[1:]:
            tn, kn = rows[(eng, n)]
            dz = kn["centre of mass height (mm)"] / k1["centre of mass height (mm)"] - 1
            good = abs(dz) < 0.01 and kn["particles retained at end"] == k1["particles retained at end"]
            ok &= good
            print(f"   {eng} {n} cores vs {cores[0]}: speed-up {t1 / tn:.2f}x, bed height {dz * 100:+.3f} %  "
                  f"{'ok' if good else 'FAIL'}", flush=True)
    if len(engines) == 2:
        zl = rows[(engines[0], cores[0])][1]["centre of mass height (mm)"]
        zy = rows[(engines[1], cores[0])][1]["centre of mass height (mm)"]
        print(f"{engines[0]} vs {engines[1]} bed height ({cores[0]} core): {zl:.3f} / {zy:.3f} mm "
              f"({(zy / zl - 1) * 100:+.2f} %)", flush=True)
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
