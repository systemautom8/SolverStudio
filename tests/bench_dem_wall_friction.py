"""DEM: particle-wall contact has its own restitution and friction (close-out B18, user 2026-12-10: "Separate wall
friction in DEM"). Every case sets the particle-particle value to something that would give a different answer, so a
mix-up fails. One 4 mm sphere in a closed 60 mm box (floor at z = 0), both engines from the same start - the two the
program runs (run_dem.engines(): LAMMPS + Kratos DEM from the Windows solver pack, else LIGGGHTS + Yade in WSL;
engines=A,B on the command line picks them by name).

  W1 wall restitution: particle e 0.4, wall e 0.8, dropped 30 mm: first rebound apex = e_w^2 h = 19.2 mm (2 %).
     For information, wall e 0.5: LIGGGHTS 7.43 mm, Yade 7.14 mm (-4.9 %; effective e 0.488) - Yade's Hertz-Mindlin
     viscous damping gives the requested restitution only approximately at low values; the same 7.135 mm comes from
     the one-material deck used before 2026-12-10 (checked), so it is the engine's model, not the wall material.
  W2 rolling: gravity tilted 30 deg along +x (the floor is the incline), wall friction 0.5 >= (2/7) tan 30 = 0.165,
     particle friction 0.05: the sphere rolls without slipping, a = (5/7) g sin 30 = 3.504 m/s^2 (2 %)
  W3 sliding: wall friction 0.05 < 0.165, particle friction 0.5: it slides, a = g (sin 30 - 0.05 cos 30)
     = 4.480 m/s^2 (2 %)
Each with the program's own time step and with half of it.
(solid sphere on an incline: rolling if mu >= (2/7) tan theta, a = 5/7 g sin theta; otherwise a = g (sin - mu cos):
W. Moebs, S. J. Ling, J. Sanny, University Physics Volume 1 (OpenStax), section 11.1, eq. 11.4 and examples 11.1, 11.2
with I = 2/5 m r^2, https://openstax.org/books/university-physics-volume-1/pages/11-1-rolling-motion. W1: restitution =
sqrt(rebound height / drop height), C. S. Sandeep, L. Luo, K. Senetakis, Materials 13 (2020) 814, eq. 4,
https://doi.org/10.3390/ma13040814)
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.dem import model as dm, run_dem  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "dem_wall_friction")
G, R = 9.81, 0.002


def study(tag, **kw):
    geo = {"kind": "box", "path": "", "dims": {"x": 60, "y": 60, "z": 60}, "scale_to_mm": 1.0}
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, tag, "geo"))
    st = dm.DemStudy(name=tag, geometry=geo, count=1, diameter_mm=4.0, soften_to=5e7, **kw)
    wd = os.path.join(OUT, tag)
    run_dem.write_inputs(st, surf, wd)
    return st, wd


def steps(st, ENG):
    """Every engine with the program's own time step, then with half of it."""
    t0 = st.timestep()
    for f in (1.0, 0.5):
        st.timestep = lambda f=f: t0 * f
        for eng in ENG:
            yield f, eng


def main():
    ok = True
    ENG = next(([e for e in a.split("=", 1)[1].split(",") if e] for a in sys.argv[1:] if a.startswith("engines=")),
               None) or run_dem.engines()
    print(f"engines: {run_dem.engines_text(ENG)}", flush=True)
    if len(ENG) < 2:
        print("FAIL: two DEM engines are needed for the cross-check")
        return 1
    # ---------------- W1
    h = 0.030
    for e_p, e_w, scored in ((0.4, 0.8, True), (0.9, 0.5, False)):
        st, wd = study(f"W1_{e_w}", restitution=e_p, wall_restitution=e_w, friction=0.0, wall_friction=0.0,
                       end_time=0.25, frames=500)
        np.save(os.path.join(wd, "pos0.npy"), np.array([[0.010, -0.020, R + h]]))   # off the floor's diagonals
        for f, eng in steps(st, ENG):
            res = run_dem.run(eng, st, wd)
            z = res.pos[:, 0, 2] - R
            vz = res.vel[:, 0, 2]
            bounce = np.nonzero((vz[:-1] < 0) & (vz[1:] > 0))[0]
            after = z[bounce[0] + 1:] if len(bounce) else z
            apex = after[:np.argmax(np.diff(after) < 0) + 1].max() if len(after) > 2 else np.nan
            ex = e_w ** 2 * h
            if scored:
                good = abs(apex - ex) / ex < 0.02
                ok &= good
                print(f"W1 {eng:10s} wall e {e_w}, time step x {f:g}: rebound apex {apex * 1000:.3f} mm (e_w^2 h = "
                      f"{ex * 1000:.3f}; with the particle e {e_p} it would be {e_p ** 2 * h * 1000:.1f})  "
                      f"{'PASS' if good else 'FAIL'}", flush=True)
            else:
                print(f"   (information) {eng:10s} wall e {e_w}, time step x {f:g}: apex {apex * 1000:.3f} mm vs e_w^2 h "
                      f"{ex * 1000:.3f} ({(apex / ex - 1) * 100:+.1f} %), effective e {np.sqrt(apex / h):.4f}", flush=True)
    # ---------------- W2 / W3
    th = math.radians(30.0)
    grav = [G * math.sin(th), 0.0, -G * math.cos(th)]
    for tag, mu_p, mu_w in (("W2", 0.05, 0.5), ("W3", 0.5, 0.05)):
        rolls = mu_w >= 2.0 / 7.0 * math.tan(th)
        a_ex = 5.0 / 7.0 * G * math.sin(th) if rolls else G * (math.sin(th) - mu_w * math.cos(th))
        a_wrong = 5.0 / 7.0 * G * math.sin(th) if mu_p >= 2.0 / 7.0 * math.tan(th) else \
            G * (math.sin(th) - mu_p * math.cos(th))
        st, wd = study(tag, restitution=0.3, wall_restitution=0.3, friction=mu_p, wall_friction=mu_w,
                       end_time=0.10, frames=200)
        st.gravity = grav
        # resting on the floor (a hair above it), on a line that crosses neither diagonal of the floor's two facets
        np.save(os.path.join(wd, "pos0.npy"), np.array([[-0.008, -0.020, R * 1.0005]]))
        for f, eng in steps(st, ENG):
            res = run_dem.run(eng, st, wd)
            t, x = res.times, res.pos[:, 0, 0]
            m = (t > 0.02) & np.isfinite(x)                 # after the first contact has settled
            c = np.polyfit(t[m], x[m], 2)
            a = 2.0 * c[0]
            good = abs(a - a_ex) / a_ex < 0.02
            ok &= good
            print(f"{tag} {eng:10s} {'rolls' if rolls else 'slides'}, time step x {f:g}: a = {a:.4f} m/s^2 (exact "
                  f"{a_ex:.4f}; with the particle friction it would be {a_wrong:.3f})  {'PASS' if good else 'FAIL'}",
                  flush=True)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
