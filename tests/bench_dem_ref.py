"""Granular (DEM) study against exact and published answers, through the program's own path (write_inputs, run,
key_outputs), each engine judged on its own (run_dem.engines(): LAMMPS + Kratos DEM from the Windows solver pack, else
LIGGGHTS + Yade in WSL; engines=A,B picks them). Limits and reasons were written before the first run (2026-12-25).

R1  one ball dropped on the floor, no loss: depth and duration of the contact. An aluminium-alloy and a magnesium-alloy
    ball of 200 mm at 0.2 m/s on a rigid plane: 49.72 um / 731.59 us and 52.12 um / 766.99 us, analytical values of Y.
    C. Chung, J. Y. Ooi, "Benchmark tests for verifying discrete element modelling codes at particle impact level",
    Granular Matter 13, 643-656 (2011), test 2, as printed in the Abaqus Verification Guide 3.25.1, table 3.25.1-6
    (https://ceae-server.colorado.edu/v2016/books/ver/ch03s25abv273.html; the paper itself was not opened). The
    program's walls have the ball's own modulus, not a rigid one: twice the modulus gives the same contact (only 1/E1 +
    1/E2 enters). Limit 2 %: the program's time step (20 % of the Rayleigh time) puts 48 steps into this contact, so one
    step is 2 % of it, and its two ends are found between steps. Also with half and a quarter of the time step: the
    error must not grow. (The published ball has no weight, this one has: 0.98 % more depth, from the energy m g x.
    Yade's walls failed until 2026-12-25: run_dem.YADE.)
R2  two balls meeting off-centre in the air (one has just bounced off the floor without loss): the momentum they
    exchange must be equal and opposite (limit 0.1 %: the numbers are stored with 6 digits), the speeds along the line
    of centres must be in the ratio of the restitution 0.9 (its definition, limit 1 %) and the sideways push must be the
    friction 0.2 times the push along the line of centres (Coulomb's law; the balls slide throughout when tan(angle) >
    7/2 mu (1 + e) = 1.33, here 1.73: C. Sunday, N. Murdoch, S. Tardivel, S. R. Schwartz, P. Michel, MNRAS (2020), eq.
    23, https://arxiv.org/abs/2009.10448; limit 1 %). The walls have friction 0.6: a mix-up fails. The material's real
    Young's modulus (no contact stiffness limit) is used. Also with half the time step.
    And eight pairs that meet head-on at 8.4 m/s in a container 1 m high, the fastest hit it allows: the restitution
    within 1 %. (An engine looks for new neighbours every few steps only; one that expects slower balls finds the
    contact when the two already overlap and throws them apart.)
R3  one ball hitting the floor at 60 degrees (gravity tilted): the same two ratios for a wall with restitution 0.7 and
    friction 0.15, the particles' own values being 0.95 and 0.6. Limits 1 %, as R2.
R4  restitution asked and got: a ball on the floor with 0.2, 0.3, 0.5, 0.7, 0.9, also with half the time step. Limit
    0.02 (2 % of the speed of the hit; D1 allows 1 %).
R5  bed of 800 glass beads (4 mm, the program's own "Glass beads") poured into a round container of 32 mm: share of
    glass between 3 and 3 diameters below its surface. Measured mean porosity of beds of equal spheres in tubes: 0.39 +
    1.74 / (D/d + 1.14)^2 = 0.411, so 0.589 glass (F. Benyahia, K. E. O'Neill, Particulate Science and Technology 23,
    169-177 (2005), 1.5 < D/d < 50, as given in table 2.4 of J. von Seckendorff, dissertation, TU Muenchen 2021,
    https://mediatum.ub.tum.de/doc/1545598/1545598.pdf). Limit 4 %: the way of filling alone moves it from 0.590-0.600
    (dropped as a loose mass) to 0.609-0.625 (poured), same dissertation, p. 72.
R6  silo with a round hole in its flat floor, glass beads of 4.25 mm: discharge rate against the law measured with glass
    spheres of 0.26 to 4.25 mm, holes of 2 to 70 mm: Q = A rho sqrt(g D) 0.54 (1 - exp(-D / 13 d)): R. S. Sharma, A.
    Leonelli, K. Zhao, E. Meiburg, A. Sauret, "Gravity-driven flux of particles through apertures" (2025), eq. 9 and
    fig. 4, https://arxiv.org/abs/2509.14415. Holes of 6 and 8 diameters (25.5 and 34 mm). The silo is 3.2 times as wide
    (their experiments: the hole at most 0.35 of the width and 10 % of the floor) and stays filled deeper than 1.2 times
    its width (below that the height matters: C. Mankoc et al., Granular Matter 9, 407 (2007), p. 1,
    https://arxiv.org/abs/0707.4550). Limit 15 %: the law's own scatter is 0.04 of 0.37 (11 %) at 6 diameters and one
    run of the model scatters by about 4 % (docs/research_no_wsl.md, section 11, D4). Beverloo's older law is printed
    beside it (C 0.58, k 1.5, 0.6 packed). 8,800 and 20,500 beads: about 7 and 15 minutes with LAMMPS, 7 times that with
    Kratos DEM: only when named (night).
R7  what the discharge rate must not depend on: a small silo (6 diameters hole, 15 wide, 2,800 beads), the mean of three
    seeds each: 5 and 500 MPa instead of 50 MPa, half the time step: within 5 % (about 1.5 times the scatter that is
    left in such a mean when one run scatters by 4 %); 50 and 25 frames instead of 200: within 5 %; the hole in 72
    instead of 36 sides: 5 %. The bed of R5 likewise: height of the centre of mass within 1 % for 5 and 500 MPa and half
    the time step, five seeds within 2 %. About 40 minutes with LAMMPS: only when named (night).
R8  a heap of glass beads, to show what the missing rolling resistance does: beads slide down two ramps through a slot
    and pile up on the floor between two plates, the experiment of Sunday et al. (see R2), section 5: real beads stand
    at 25.2 +/- 0.8 degrees, their simulation without rolling resistance at 17.3 (fig. 7). Here with their friction and
    restitution (0.16 and 0.97 between the beads, 0.45 and 0.82 on the walls) at half the size in bead diameters: 63
    wide, 9 between the plates. Limit 17.3 +/- 4 degrees, the middle between the two: a heap as steep as the real one
    fails. (The narrower gap makes it 2 to 3 degrees steeper: H. Maleki, F. Ebrahimi, E. Nedaaee Oskoee,
    https://arxiv.org/abs/0711.2732, fig. 6, 8 against 18 diameters.) 5,500 beads: about 10 minutes with LAMMPS: only
    when named (night).

    python tests/bench_dem_ref.py [r1 r2 r3 r4 r5 r6 r7 r8] [engines=LAMMPS,LIGGGHTS]        (without names: r1 to r5)
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.dem import model as dm, run_dem  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "dem_ref")
G = 9.81
BAD = []


def report(tag, ok, text):
    print(f"{tag} {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)
    return ok


def engines():
    for a in sys.argv[1:]:
        if a.startswith("engines="):
            return [e for e in a.split("=", 1)[1].split(",") if e]
    return run_dem.engines()


def balls(tag, box, pos, steps=None, dt=1.0, **kw):
    """A study of len(pos) balls in a cube of `box` mm (floor at z = 0), started at pos (m). steps: store every step."""
    geo = {"kind": "box", "path": "", "dims": {"x": box, "y": box, "z": box}, "scale_to_mm": 1.0}
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "geo"))
    st = dm.DemStudy(name=tag, geometry=geo, count=len(pos), **kw)
    t0 = st.timestep()
    st.timestep = lambda: t0 * dt                                 # (dt: a part of the program's own time step)
    if steps:
        st.frames = int(round(st.end_time / st.timestep()))
    wd = os.path.join(OUT, tag)
    run_dem.write_inputs(st, surf, wd)
    np.save(os.path.join(wd, "pos0.npy"), np.asarray(pos, float))
    return st, wd


# ------------------------------------------------------------------------------------------------ R1
def r1():
    R, v = 0.100, 0.2
    h = v * v / (2 * G)
    for name, E, nu, rho, tc, deep in (("aluminium", 70e9, 0.30, 2699.0, 731.59e-6, 49.72e-6),
                                       ("magnesium", 40e9, 0.35, 1800.0, 766.99e-6, 52.12e-6)):
        for f in (1.0, 0.5, 0.25) if name == "aluminium" else (1.0,):
            st, wd = balls(f"R1_{name}_{f:g}", 500.0, [[0.020, -0.030, R + h]], steps=True, dt=f,
                           diameter_mm=2 * R * 1000, density=rho, young=2 * E, poisson=nu, restitution=1.0,
                           friction=0.0, soften_to=0.0, end_time=math.sqrt(2 * h / G) + 2e-3)
            for eng in engines():
                r = run_dem.run(eng, st, wd)
                gap = r.pos[:, 0, 2] - R
                k = np.nonzero(gap < 0)[0]
                a, b = k[0], k[-1]
                on = r.times[a] - (r.times[a] - r.times[a - 1]) * gap[a] / (gap[a] - gap[a - 1])
                off = r.times[b] + (r.times[b + 1] - r.times[b]) * gap[b] / (gap[b] - gap[b + 1])
                j = int(np.argmin(gap))                          # deepest point: the parabola through three stored ones
                y0, y1, y2 = gap[j - 1:j + 2]
                low = y1 - (y0 - y2) ** 2 / (8 * (y0 - 2 * y1 + y2))
                et, ed = (off - on) / tc - 1, -low / deep - 1
                report("R1", abs(et) < 0.02 and abs(ed) < 0.02,
                       f"{eng:10s} {name}, time step x {f:g} ({b - a + 1} steps in contact): contact "
                       f"{(off - on) * 1e6:.2f} us ({et * 100:+.2f} %), depth {-low * 1e6:.3f} um "
                       f"({ed * 100:+.2f} %) [2 %]")
    # the program's own estimate of the depth (what refuses a study before the run)
    st = dm.DemStudy(diameter_mm=200.0, density=2699.0, young=140e9, poisson=0.3, soften_to=0.0)
    est = dm.impact(st, h)[0] * R
    report("R1", abs(est / 49.72e-6 - 1) < 0.001,
           f"the depth the program estimates before a run: {est * 1e6:.3f} um (published 49.72) [0.1 %]")


def push(r, i, k0, k1, m):
    """The momentum ball i got between frames k0 and k1 besides gravity's."""
    return m * (r.vel[k1, i] - r.vel[k0, i])


# ------------------------------------------------------------------------------------------------ R2
def r2():
    R, e, mu = 0.002, 0.9, 0.2
    b = 2 * R * math.sin(math.radians(60.0))
    g = np.array([0, 0, -G])
    for f in (1.0, 0.5):
        st, wd = balls(f"R2_{f:g}", 60.0, [[0.010, -0.020, R + 0.002], [0.010 + b, -0.020, R + 0.008]], dt=f,
                       diameter_mm=4.0, restitution=e, friction=mu, wall_restitution=1.0, wall_friction=0.6,
                       soften_to=0.0, end_time=0.032, frames=2000)
        m = st.density * 4 / 3 * math.pi * R ** 3
        for eng in engines():
            r = run_dem.run(eng, st, wd)
            who = f"{eng:10s} two balls in the air, time step x {f:g}:"
            dv = np.diff(r.vel, axis=0) - np.diff(r.times)[:, None, None] * g
            k = np.nonzero(np.abs(dv[:, 1]).max(1) > 1e-3)[0]         # ball B is touched only by A
            k0, k1 = k[0], k[-1] + 1
            t = r.times[k1] - r.times[k0]
            JA, JB = (push(r, i, k0, k1, m) - m * g * t for i in (0, 1))
            # the line of centres when they touch: from the last stored positions, straight on (both fall alike)
            d, u = r.pos[k0, 1] - r.pos[k0, 0], r.vel[k0, 1] - r.vel[k0, 0]
            A, B, C = u @ u, 2 * d @ u, d @ d - 4 * R * R
            s = (-B - math.sqrt(max(B * B - 4 * A * C, 0.0))) / (2 * A)
            n = d + u * s
            n /= np.linalg.norm(n)
            w = r.vel[k1, 1] - r.vel[k1, 0]
            ratio = -(w @ n) / (u @ n)
            Jn = JB @ n
            Jt = float(np.linalg.norm(JB - Jn * n))
            bal = float(np.linalg.norm(JA + JB) / np.linalg.norm(JB))
            report("R2", bal < 1e-3, f"{who} momentum given and taken differ by {bal * 100:.3f} % [0.1 %]")
            report("R2", abs(ratio / e - 1) < 0.01,
                   f"{who} speed ratio along the line of centres {ratio:.4f} (restitution {e}) [1 %]")
            tilt = math.degrees(math.acos(min(1.0, -(u @ n) / np.linalg.norm(u))))
            report("R2", abs(Jt / Jn / mu - 1) < 0.01, f"{who} sideways push / push along the line {Jt / Jn:.4f} "
                   f"(friction {mu}; the walls' 0.6; angle {tilt:.1f} deg) [1 %]")


    fast(e)


def fast(e=0.9):
    """Pairs of balls in a tall container: the lower one has just bounced and meets the upper one, both at full
    speed."""
    R, h, n = 0.002, 0.90, 8
    x = [((i % 4 - 1.5) * 0.012, (i // 4 - 0.5) * 0.012) for i in range(n)]
    low = [[a, b, R + h] for a, b in x]
    high = [[a, b, R + h + 0.050 + 0.0001 * i] for i, (a, b) in enumerate(x)]      # (met a little later each time)
    geo = {"kind": "box", "path": "", "dims": {"x": 60, "y": 60, "z": 1000}, "scale_to_mm": 1.0}
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "geo_tall"))
    st = dm.DemStudy(name="R2 fast", geometry=geo, count=2 * n, diameter_mm=4.0, restitution=e, friction=0.0,
                     wall_restitution=1.0, wall_friction=0.0, end_time=0.440, frames=4000)
    wd = os.path.join(OUT, "R2_fast")
    run_dem.write_inputs(st, surf, wd)
    np.save(os.path.join(wd, "pos0.npy"), np.array(low + high))
    for eng in engines():
        r = run_dem.run(eng, st, wd)
        away = r.vel[:, n:, 2] - r.vel[:, :n, 2]                      # < 0: they come closer
        got = []
        for i in range(n):
            k = int(np.argmin(away[:, i]))                            # both at full speed (after the bounce)
            k += int(np.argmax(away[k:, i] > 0))                      # they part
            got.append(away[k + 2, i] / -away[k - 4, i])
        report("R2", max(abs(x / e - 1) for x in got) < 0.01, f"{eng:10s} eight hits at {-away.min():.2f} m/s: "
               f"restitution {min(got):.4f} to {max(got):.4f} (asked {e}) [1 %]")


# ------------------------------------------------------------------------------------------------ R3
def r3():
    R, e, mu, th = 0.002, 0.7, 0.15, math.radians(60.0)
    g = G * np.array([math.sin(th), 0.0, -math.cos(th)])
    for f in (1.0, 0.5):
        st, wd = balls(f"R3_{f:g}", 60.0, [[-0.020, -0.020, R + 0.010]], dt=f, diameter_mm=4.0, restitution=0.95,
                       friction=0.6, wall_restitution=e, wall_friction=mu, end_time=0.075, frames=1500,
                       gravity=g.tolist())
        for eng in engines():
            r = run_dem.run(eng, st, wd)
            gap = r.pos[:, 0, 2] - R
            k = np.nonzero(gap < 0)[0]
            k1 = k[np.nonzero(np.diff(k) > 1)[0][0]] if (np.diff(k) > 1).any() else k[-1]
            k0, k1 = k[0] - 1, k1 + 1                               # the first hit only
            t = r.times[k1] - r.times[k0]
            dv = r.vel[k1, 0] - r.vel[k0, 0] - g * t
            vn0 = r.vel[k0, 0, 2] + g[2] * (0.5 * t)                # both at the middle of the hit: gravity acts on
            vn1 = r.vel[k1, 0, 2] - g[2] * (0.5 * t)
            who = f"{eng:10s} hit at 60 deg, time step x {f:g}:"
            report("R3", abs(-vn1 / vn0 / e - 1) < 0.01,
                   f"{who} speed ratio {-vn1 / vn0:.4f} (wall restitution {e}; the particles' 0.95) [1 %]")
            report("R3", abs(-dv[0] / dv[2] / mu - 1) < 0.01, f"{who} sideways / upward push {-dv[0] / dv[2]:.4f} "
                   f"(wall friction {mu}; the particles' 0.6) [1 %]")


# ------------------------------------------------------------------------------------------------ R4
def r4():
    R, h = 0.002, 0.030
    for e in (0.2, 0.3, 0.5, 0.7, 0.9):
        for f in (1.0, 0.5):
            st, wd = balls(f"R4_{e}_{f:g}", 60.0, [[0.010, -0.020, R + h]], dt=f, diameter_mm=4.0, restitution=0.5,
                           wall_restitution=e, friction=0.0, end_time=math.sqrt(2 * h / G) + 0.004, frames=2000)
            for eng in engines():
                r = run_dem.run(eng, st, wd)
                gap, vz = r.pos[:, 0, 2] - R, r.vel[:, 0, 2]
                k = int(np.nonzero(gap < 0)[0][0])
                up = np.nonzero(gap[k:] >= 0)[0]
                j = k + (int(up[0]) if len(up) else len(gap) - k - 1)   # (still on the floor at the end: last speed)
                half = G * 0.5 * (r.times[j] - r.times[k - 1])          # both speeds at the middle of the hit
                got = -(vz[j] + half) / (vz[k - 1] - half)
                report("R4", abs(got - e) < 0.02,
                       f"{eng:10s} restitution asked {e}, got {got:.4f} (time step x {f:g}) [0.02]")


# ------------------------------------------------------------------------------------------------ R5
def share(z, rad, area, z0, z1):
    """Volume of the balls between the planes z0 and z1 over the space there (exact: a sphere cut by a plane)."""
    def below(h):                                                 # volume of each ball under the plane z = h
        x = np.clip(h - (z - rad), 0.0, 2 * rad)
        return math.pi * x * x * (3 * rad - x) / 3.0
    return float((below(z1) - below(z0)).sum() / (area * (z1 - z0)))


def bed(tag, eng, dt=1.0, seed=1, d=4.0, D=32.0, count=800, end=0.7, **kw):
    geo = {"kind": "cylinder", "path": "", "dims": {"r": D / 2, "h": 130.0}, "scale_to_mm": 1.0}
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "R5", "geo"))
    rho, E, nu, e, mu = dm.MATERIALS["Glass beads"]
    st = dm.DemStudy(**dict(dict(name="R5", geometry=geo, count=count, diameter_mm=d, density=rho, young=E, poisson=nu,
                                 restitution=e, friction=mu, end_time=end, frames=35, seed=seed), **kw))
    t0 = st.timestep()
    st.timestep = lambda: t0 * dt
    wd = os.path.join(OUT, "R5", tag)
    run_dem.write_inputs(st, surf, wd)
    r = run_dem.run(eng, st, wd)
    k = dm.key_outputs(st, r)
    z = r.pos[-1, :, 2]
    top = np.sort(z)[-max(10, count // 20):].mean() + d / 2000
    with np.load(os.path.join(wd, "container.npz")) as c:
        P, T = c["nodes"], c["tris"]
    q = P[T]
    flat = np.abs(q[:, :, 2]).max(1) < 1e-9                       # the floor the engines get: its area
    area = 0.5 * np.linalg.norm(np.cross(q[flat, 1] - q[flat, 0], q[flat, 2] - q[flat, 0]), axis=1).sum()
    phi = share(z, r.radii, area, 3 * d / 1000, top - 3 * d / 1000)
    return st, r, k, phi, top * 1000


def r5():
    want = 1 - (0.390 + 1.740 / (32.0 / 4.0 + 1.140) ** 2)
    for eng in engines():
        st, r, k, phi, top = bed("base", eng)
        com = k["centre of mass height (mm)"]
        report("R5", abs(phi / want - 1) < 0.04 and k["particles retained at end"] == st.count,
               f"{eng:10s} {phi:.4f} glass (measured {want:.4f}, {(phi / want - 1) * 100:+.1f} %) [4 %]; centre of "
               f"mass {com:.3f} mm, "
               f"top {top:.1f} mm, mean speed at the end {k['mean speed at end (mm/s)']:.2f} mm/s, kept "
               f"{k['particles retained at end']:.0f} of {st.count}  [{r.seconds:.0f} s]")


# ------------------------------------------------------------------------------------------------ R6
def silo(path, D, hole, H, plate):
    """Round silo, diameter D, height H (z from plate up), with a hole of diameter `hole` through a floor of `plate`."""
    import gmsh
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("silo")
    a = gmsh.model.occ.addCylinder(0, 0, plate, 0, 0, H, D / 2)
    b = gmsh.model.occ.addCylinder(0, 0, 0, 0, 0, plate + 0.0001, hole / 2)
    gmsh.model.occ.fuse([(3, a)], [(3, b)])
    gmsh.model.occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def law(hole, d, rho):
    """Measured mass flow (kg/s) of glass spheres through a hole (m): Sharma et al. 2025, eq. 9; and Beverloo's."""
    A = math.pi / 4 * hole ** 2
    return (A * rho * math.sqrt(G * hole) * 0.54 * (1 - math.exp(-hole / (13 * d))),
            0.58 * 0.6 * rho * math.sqrt(G) * (hole - 1.5 * d) ** 2.5)


def discharge(tag, eng, hole, wide, high, count, end, dt=1.0, sides=36, **kw):
    """One silo run; hole, width and height of the silo in particle diameters (4.25 mm)."""
    d = 4.25
    wd = os.path.join(OUT, "R6", tag)
    os.makedirs(wd, exist_ok=True)
    step = os.path.join(wd, "silo.step")
    silo(step, wide * d, hole * d, high * d, 2.0)
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
    surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(wd, "geo"))
    rho, E, nu, e, mu = dm.MATERIALS["Glass beads"]
    st = dm.DemStudy(**dict(dict(name="R6", geometry=geo, outlets=[surf.find_face([0, 0, 0])], count=count,
                                 diameter_mm=d, density=rho, young=E, poisson=nu, restitution=e, friction=mu,
                                 end_time=end, frames=200), **kw))
    t0 = st.timestep()
    st.timestep = lambda: t0 * dt
    keep, run_dem.SIDES = run_dem.SIDES, sides
    try:
        run_dem.write_inputs(st, surf, wd)
    finally:
        run_dem.SIDES = keep
    r = run_dem.run(eng, st, wd)
    return st, r, dm.key_outputs(st, r)


def rate_of(st, r, every=1):
    """The program's discharge rate (g/s) as if only every n-th frame had been kept."""
    c = dm.DemResult(r.engine, r.times[::every], r.pos[::every], r.vel[::every], r.radii, floor=r.floor,
                     inside=r.inside[::every])
    return dm.key_outputs(st, c).get("discharge rate (g/s)", float("nan"))


def r6():
    for hole, high, count, end in ((6.0, 48.0, 8800, 0.8), (8.0, 60.0, 20500, 0.7)):
        wide = 3.2 * hole
        for eng in engines():
            st, r, k = discharge(f"{hole:g}", eng, hole, wide, high, count, end)
            want, bev = (x * 1000 for x in law(hole * 0.00425, 0.00425, st.density))
            q, left = rate_of(st, r), int(r.retained()[-1])
            deep = left * math.pi / 6 / 0.6 / (math.pi / 4 * wide ** 2)              # in diameters, 0.6 packed
            report("R6", abs(q / want - 1) < 0.15 and deep > 1.2 * wide * 0.98 and r.strays == 0,
                   f"{eng:10s} hole {hole:g} diameters: {q:.1f} g/s (measured law {want:.1f}, "
                   f"{(q / want - 1) * 100:+.1f} %) [15 %]; Beverloo "
                   f"{bev:.1f} ({(q / bev - 1) * 100:+.1f} %); {count - left} of {count} out, still {deep:.0f} "
                   f"diameters deep in a silo {wide:.0f} wide, through walls {r.strays}  [{r.seconds:.0f} s]")


# ------------------------------------------------------------------------------------------------ R7
def r7():
    for eng in engines():
        small = dict(hole=6.0, wide=15.0, high=32.0, count=2800, end=0.8)
        mean = {}
        for what, kw in (("base", {}), ("5 MPa", {"soften_to": 5e6}), ("500 MPa", {"soften_to": 5e8}),
                         ("half the time step", {"dt": 0.5}), ("hole in 72 sides", {"sides": 72}),
                         ("new beads, friction 0.09", {"friction": 0.09}), ("friction 0.5", {"friction": 0.5}),
                         ("preset until 2026-12-25", {"friction": 0.3, "restitution": 0.9}),
                         ("sizes +/- 10 %", {"size_spread": 0.1})):
            q, few, secs = [], [], 0.0
            for seed in (1, 2, 3):
                st, r, k = discharge("small_" + "".join(c for c in what if c.isalnum()), eng, seed=seed, **small, **kw)
                q.append(rate_of(st, r))
                few.append([rate_of(st, r, n) / q[-1] - 1 for n in (4, 8)])
                secs += r.seconds
            m = mean[what] = float(np.mean(q))
            text = (f"{eng:10s} small silo, {what}: {m:.1f} g/s, mean of {', '.join(f'{x:.1f}' for x in q)} "
                    f"({(m / mean['base'] - 1) * 100:+.1f} % against the base)")
            if what == "base":
                off = float(np.abs(few).max())
                report("R7", off < 0.05, text + "; read from 50 or 25 frames instead of 200: at most "
                       f"{off * 100:.1f} % off [5 %]  [{secs:.0f} s]")
            elif what in ("5 MPa", "500 MPa", "half the time step", "hole in 72 sides"):
                report("R7", abs(m / mean["base"] - 1) < 0.05, text + f" [5 %]  [{secs:.0f} s]")
            else:
                print(f"   (for information) {text}  [{secs:.0f} s]", flush=True)
        com = {}
        for what, kw in (("base", {}), ("seed 2", {"seed": 2}), ("seed 3", {"seed": 3}), ("seed 4", {"seed": 4}),
                         ("seed 5", {"seed": 5}), ("5 MPa", {"soften_to": 5e6}), ("0.5 MPa", {"soften_to": 5e5}),
                         ("500 MPa", {"soften_to": 5e8}), ("half the time step", {"dt": 0.5}),
                         ("new beads, friction 0.09", {"friction": 0.09}), ("friction 0.5", {"friction": 0.5}),
                         ("preset until 2026-12-25", {"friction": 0.3, "restitution": 0.9}),
                         ("sizes +/- 10 %", {"size_spread": 0.1})):
            st, r, k, phi, top = bed("".join(c for c in what if c.isalnum()), eng, **kw)
            c = com[what] = k["centre of mass height (mm)"]
            off = c / com["base"] - 1
            text = (f"{eng:10s} bed, {what}: centre of mass {c:.3f} mm ({off * 100:+.2f} %), {phi:.4f} glass, mean "
                    f"speed {k['mean speed at end (mm/s)']:.2f} mm/s, estimated press-in "
                    f"{dm.settling(st, 2 * c / 1000)[0] * 100:.2f} %")
            same = what in ("5 MPa", "500 MPa", "half the time step")
            lim = 0.02 if what.startswith("seed") else 0.01 if same else None
            if lim:
                report("R7", abs(off) < lim, text + f" [{lim * 100:g} %]  [{r.seconds:.0f} s]")
            else:
                print(f"   (for information) {text}  [{r.seconds:.0f} s]", flush=True)


# ------------------------------------------------------------------------------------------------ R8
def slope(p, d, half):
    """Mean angle (degrees) of the two flanks: line through the highest beads, without the heap's middle and ends."""
    out = []
    for side in (-1, 1):
        x = p[:, 0] * side
        edge = np.arange(0.2 * half, 0.85 * half, d)
        top = [(e + d / 2, p[(x >= e) & (x < e + d), 2].max()) for e in edge if ((x >= e) & (x < e + d)).any()]
        out.append(-math.degrees(math.atan(np.polyfit(*np.array(top).T, 1)[0])))
    return out


def r8():
    import gmsh
    d, half, slot, drop, gap = 4.0, 126.0, 16.0, 112.0, 36.0                       # mm; half widths
    top = drop + 4 + (half - slot) * math.tan(math.radians(40))              # the ramps: 50 degrees from the vertical
    P = [(-half, 0), (half, 0), (half, drop), (slot, drop), (slot, drop + 4), (half, top), (half, top + 45),
         (-half, top + 45), (-half, top), (-slot, drop + 4), (-slot, drop), (-half, drop)]
    for eng in engines():
        wd = os.path.join(OUT, "R8")
        os.makedirs(wd, exist_ok=True)
        path = os.path.join(wd, "heap.step")
        gmsh.initialize(interruptible=False)
        gmsh.option.setNumber("General.Terminal", 0)
        occ = gmsh.model.occ
        pts = [occ.addPoint(x, -gap / 2, z) for x, z in P]
        loop = occ.addCurveLoop([occ.addLine(a, b) for a, b in zip(pts, pts[1:] + pts[:1])])
        occ.extrude([(2, occ.addPlaneSurface([loop]))], 0, gap, 0)
        occ.synchronize()
        gmsh.write(path)
        gmsh.finalize()
        geo = {"kind": "file", "path": path, "dims": {}, "scale_to_mm": 1.0}
        surf = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(wd, "geo"))
        rho, E, nu, _e, _mu = dm.MATERIALS["Glass beads"]
        st = dm.DemStudy(name="R8", geometry=geo, count=5500, diameter_mm=d, density=rho, young=E, poisson=nu,
                         restitution=0.97, friction=0.16, wall_restitution=0.82, wall_friction=0.45, end_time=2.5,
                         frames=50)
        run_dem.write_inputs(st, surf, wd)
        r = run_dem.run(eng, st, wd)
        k = dm.key_outputs(st, r)
        p = r.pos[-1] * 1000
        left, right = slope(p[p[:, 2] < drop], d, half)
        got = (left + right) / 2
        report("R8", abs(got - 17.3) < 4.0 and int((p[:, 2] > drop).sum()) < 0.01 * st.count,
               f"{eng:10s} heap of glass beads: {got:.1f} degrees (left {left:.1f}, right {right:.1f}; simulated "
               f"elsewhere without rolling "
               f"resistance 17.3, real beads 25.2) [17.3 +/- 4]; {int((p[:, 2] > drop).sum())} beads left above, mean "
               f"speed at the end {k['mean speed at end (mm/s)']:.1f} mm/s  [{r.seconds:.0f} s]")


def main():
    known = [f"r{i}" for i in range(1, 9)]
    which = [a for a in sys.argv[1:] if a in known + ["fast"]] or known[:5]           # (fast: the last part of R2 alone)
    ENG = engines()
    print(f"engines: {run_dem.engines_text(ENG)}", flush=True)
    os.makedirs(OUT, exist_ok=True)
    for w in which:
        globals()[w]()
    print("ALL PASS" if not BAD else f"SOME FAIL: {sorted(set(BAD))}")
    return 0 if not BAD else 1


if __name__ == "__main__":
    sys.exit(main())
