"""Illumination study: both light tracers (SolverStudio's own and Mitsuba 3) against exact answers
(request 2026-12-10: "optical simulation, lumens provided by user and mirrors, lenses, and reflective surfaces can
be applied"; formulas and constants: docs/research_illumination.md).

  L1 point source 1000 lm, 1 m above a 2 x 2 m black floor: flux = I * solid angle = 1000/6 lm exactly; cell
     illuminance I h / (h^2 + r^2)^1.5 (inverse square + cosine), compared cell by cell
  L2 Lambertian disc (r 50 mm, 1000 lm) facing a plate 200 mm away: E(r) = (pi L / 2)(1 - (d^2 + r^2 - a^2) /
     sqrt((d^2 + r^2 + a^2)^2 - 4 r^2 a^2)) (configuration factor, element to parallel coaxial disc)
  L3 plane mirror R = 0.9 under a point source: direct + R x image source
  L4 closed room, matte walls rho = 0.8, point source in the centre: the walls receive phi (1 + M) = phi / (1 - rho)
     in all (Labsphere sphere multiplier M = rho / (1 - rho (1 - f)), closed: f = 0), a sixth on each wall
  L5 parallel beam through an N-BK7 slab at normal incidence: T = (1 - R) / (1 + R), R = ((n-1)/(n+1))^2
  L6 the same slab turned 45 deg: T = (1 - R) / (1 + R) with the unpolarised Fresnel R at 45 deg - the model both
     tracers use (polarisation not followed). Shown for information: following s and p separately gives 0.9033
     (arXiv:2611.21281 Eq. 8-9), 0.36 % more - a documented limit of the model, not a solver error
  L7 plano-convex N-BK7 lens (R 51.68 mm, f 100 mm) in a parallel beam: transmitted flux (Fresnel, both faces,
     multiple reflections) and the illuminance on the axis half way to the focus (paraxial thick-lens convergence)
  L8 parabolic mirror (f 20 mm, R = 0.95), point source at the focus: reflected flux R phi (cos a1 - cos a2) / 2,
     collimated annulus E(r) = 16 R I f^2 / (4 f^2 + r^2)^2 plus the direct light, compared on a ring of cells
  L9 the SolverStudio tracer is deterministic (same answer on 1 and on all threads) and conserves energy
     (absorbed + escaped = source, when no Russian roulette is involved)
  L10 every case: the two solvers' cross-check verdict is VERIFIED

--mitsuba=cpu (default) runs Mitsuba in CPU worker processes; --mitsuba=gpu runs it on the NVIDIA graphics card
(variant cuda_ad_rgb, close-out B20) - the same cases against the same exact answers.
"""
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.stdout.reconfigure(encoding="utf-8")

import illum_shapes as sh  # noqa: E402

N_OURS = 4_000_000
N_MI = 4_000_000
NBK7 = 1.5168
DEVICE = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mitsuba=")), "cpu")
SECONDS = {"mitsuba": 0.0}


def study(**kw):
    from solverstudio.modules.optics import illum_model as M
    st = M.IllumStudy(name="bench")
    for k, v in kw.items():
        setattr(st, k, v)
    return st


def solve(model, st, n_ours=N_OURS, n_mi=N_MI):
    from solverstudio.modules.optics import illum_scene as S, illum_trace as T, illum_mitsuba as MI
    N, Tr, F, FB, B, names = model.arrays()
    sc = S.build(N, Tr, F, FB, B, st, names)
    a = T.run(sc, n_ours, seed=1, record_paths=0)
    b = MI.run(sc, n_mi, seed=1, device=DEVICE)
    SECONDS["mitsuba"] += b.seconds
    print(f"   Mitsuba on the {b.device}: {b.nphot:,} light paths in {b.seconds:.1f} s", flush=True)
    return sc, a, b


def cell_avg(tg, fn, q=6):
    """Exact cell averages of E(x, y, z) (lux) over every cell of target tg by q x q Gauss points."""
    g, w = np.polynomial.legendre.leggauss(q)
    g, w = 0.5 * (g + 1), 0.5 * w
    out = np.zeros((tg.nv, tg.nu))
    for a, wa in zip(g, w):
        for b, wb in zip(g, w):
            u = (np.arange(tg.nu) + a) * tg.du
            v = (np.arange(tg.nv) + b) * tg.dv
            U, V = np.meshgrid(u, v)
            p = tg.o + U[..., None] * tg.eu + V[..., None] * tg.ev
            out += wa * wb * fn(p[..., 0], p[..., 1], p[..., 2])
    return out


def check(tag, label, val, se, exact, tol):
    """|val - exact| within max(tol, 4 standard errors)."""
    lim = max(tol * abs(exact), 4.0 * se)
    good = abs(val - exact) <= lim
    print(f"   {tag} {label}: {val:.6g} vs exact {exact:.6g} ({(val / exact - 1) * 100:+.2f} %, "
          f"limit {lim / abs(exact) * 100:.2f} %)  {'ok' if good else 'FAIL'}", flush=True)
    return good


def both(tag, sc, a, b, k, exact_flux, tol=0.01, exact_cells=None, region=None, rtol=0.03):
    """Flux on target k for both solvers vs exact; optionally the flux in a cell region vs the exact cells."""
    ok = True
    tg = sc.targets[k]
    for r in (a, b):
        nm = "ours" if r is a else "Mitsuba"
        ok &= check(tag, f"{nm} flux on target (lm)", r.target_flux[k], r.target_se[k], exact_flux, tol)
        if exact_cells is not None:
            m = region if region is not None else np.isfinite(exact_cells)
            ex = float(np.sum(exact_cells[m] * tg.cov[m]) / 1e6)
            val = float(np.sum(r.maps[k][m]))
            se = float(np.sqrt(np.sum(r.maps_se[k][m] ** 2)))
            ok &= check(tag, f"{nm} flux in the checked cells (lm)", val, se, ex, rtol)
    return ok


def verdict_ok(tag, sc, a, b):
    from solverstudio.modules.optics import illum_model as M
    status, _n, rows = M.verdict(sc, [a, b])
    worst = max((r[2] / r[3] for r in rows if r[2] is not None and r[3]), default=0.0)
    good = status == "verified"
    print(f"   {tag} cross-check verdict: {status} (worst difference {worst:.2f} of its tolerance)  "
          f"{'ok' if good else 'FAIL'}", flush=True)
    if not good:
        for k, vals, spread, tol, noise in rows:
            print(f"      {k}: {vals}  spread {spread}  tol {tol}  noise {noise}", flush=True)
    return good


def fresnel(n1, n2, ci):
    s2 = (n1 / n2) ** 2 * (1 - ci * ci)
    if s2 >= 1:
        return 1.0
    ct = math.sqrt(1 - s2)
    rs = (n1 * ci - n2 * ct) / (n1 * ci + n2 * ct)
    rp = (n2 * ci - n1 * ct) / (n2 * ci + n1 * ct)
    return 0.5 * (rs * rs + rp * rp)


def main():
    from solverstudio.modules.optics import illum_model as M, illum_mitsuba as MI
    ok = True
    t00 = time.time()
    if DEVICE == "gpu" and not MI.gpu_available():
        print(f"SKIPPED: no usable NVIDIA graphics card ({MI._GPU['why']}) - the processor path is the default run")
        return True
    LS, SS, LE, TG = M.LightSource, M.SurfaceSet, M.Lens, M.Target

    # ---- L1
    m = sh.Model()
    sh.box(m, "Floor", (-1000, -1000, -10), (2000, 2000, 10))
    I, h = 1000 / (4 * math.pi), 1000.0
    st = study(sources=[LS("Bulb", "point", 1000.0, [], [0, 0, h])], targets=[TG("Floor", [m.face("Floor", "+z")])],
               cells=40)
    sc, a, b = solve(m, st)
    tg = sc.targets[0]
    ex = cell_avg(tg, lambda x, y, z: I * h / (h * h + x * x + y * y) ** 1.5 * 1e6)
    good = both("L1", sc, a, b, 0, 1000 / 6, 0.01, ex, rtol=0.01)
    for r, nm in ((a, "ours"), (b, "Mitsuba")):
        z = (tg.lux(r.maps[0]) - ex) / (r.maps_se[0] / tg.cov * 1e6)
        rms = float(np.sqrt(np.nanmean(z ** 2)))
        g = rms < 1.3
        good &= g
        print(f"   L1 {nm} cell-by-cell: RMS of (value - exact) / its standard error = {rms:.3f} (pure noise = 1)  "
              f"{'ok' if g else 'FAIL'}", flush=True)
    good &= verdict_ok("L1", sc, a, b)
    print(f"L1 point source over a floor  {'PASS' if good else 'FAIL'}", flush=True)
    ok &= good

    # ---- L2
    m = sh.Model()
    sh.disc(m, "LED", (0, 0, 0), 50.0, 5.0)
    sh.box(m, "Plate", (-1000, -1000, 200), (2000, 2000, 10))
    phi, a_, d = 1000.0, 50.0, 200.0
    st = study(sources=[LS("LED", "lambert", phi, [m.face("LED", "top")])],
               targets=[TG("Plate", [m.face("Plate", "-z")])], cells=40)
    sc, a, b = solve(m, st)
    tg = sc.targets[0]
    area = sc.sources[0].area                         # polygon area (the disc is a 128-gon)
    piL = phi / area                                  # pi L, lm/mm^2

    def E2(x, y, z):
        r2 = x * x + y * y
        return 0.5 * piL * (1 - (d * d + r2 - a_ * a_) / np.sqrt((d * d + r2 + a_ * a_) ** 2 - 4 * r2 * a_ * a_)) * 1e6
    ex = cell_avg(tg, E2, q=10)
    exf = float(np.sum(ex * tg.cov) / 1e6)
    cc = tg.centers()
    good = both("L2", sc, a, b, 0, exf, 0.01, ex, region=np.hypot(cc[..., 0], cc[..., 1]) < 200, rtol=0.01)
    good &= verdict_ok("L2", sc, a, b)
    print(f"L2 Lambertian disc onto a parallel plate (exact flux {exf:.4f} lm)  {'PASS' if good else 'FAIL'}",
          flush=True)
    ok &= good

    # ---- L3
    m = sh.Model()
    sh.box(m, "Mirror", (-1000, -1000, -10), (2000, 2000, 10))
    sh.box(m, "Ceiling", (-1000, -1000, 500), (2000, 2000, 10))
    Rm = 0.9
    st = study(sources=[LS("Bulb", "point", 1000.0, [], [0, 0, 200])],
               mirrors=[SS("Mirror", "mirror", [m.face("Mirror", "+z")], Rm)],
               targets=[TG("Ceiling", [m.face("Ceiling", "-z")])], cells=40)
    sc, a, b = solve(m, st)
    tg = sc.targets[0]
    exf = I * (sh.rect_solid_angle(2000, 2000, 300) + Rm * sh.rect_solid_angle(2000, 2000, 700))
    ex = cell_avg(tg, lambda x, y, z: I * (300 / (300 ** 2 + x * x + y * y) ** 1.5
                                          + Rm * 700 / (700 ** 2 + x * x + y * y) ** 1.5) * 1e6)
    good = both("L3", sc, a, b, 0, exf, 0.01, ex, rtol=0.01)
    good &= verdict_ok("L3", sc, a, b)
    print(f"L3 plane mirror + image source (exact {exf:.4f} lm)  {'PASS' if good else 'FAIL'}", flush=True)
    ok &= good

    # ---- L4
    m = sh.Model()
    sh.hollow_box(m, "Room", (-500, -500, -500), (1000, 1000, 1000), 20)
    rho = 0.8
    inner = [m.face("Room", "in" + s) for s in ("-x", "+x", "-y", "+y", "-z", "+z")]
    st = study(sources=[LS("Bulb", "point", 1000.0, [], [0, 0, 0])],
               diffuse=[SS("Walls", "diffuse", inner, rho)],
               targets=[TG("Ceiling", [m.face("Room", "in+z")])], cells=20)
    sc, a, b = solve(m, st)
    exf = 1000.0 / (6 * (1 - rho))
    good = both("L4", sc, a, b, 0, exf, 0.01)
    good &= verdict_ok("L4", sc, a, b)
    print(f"L4 closed matte room, rho 0.8 (exact {exf:.4f} lm per wall)  {'PASS' if good else 'FAIL'}", flush=True)
    ok &= good

    # ---- L5 / L6
    Rn = ((NBK7 - 1) / (NBK7 + 1)) ** 2
    for tag, ang in (("L5", 0.0), ("L6", 45.0)):
        m = sh.Model()
        sh.box(m, "Lamp", (-10, -10, -5), (20, 20, 5))
        sh.box(m, "Slab", (-50, -50, 50), (100, 100, 10), rot_y_deg=ang)
        sh.box(m, "Screen", (-150, -150, 200), (300, 300, 5))
        st = study(sources=[LS("Beam", "beam", 100.0, [m.face("Lamp", "+z")])],
                   lenses=[LE("Slab", [m.bodies[1]], "N-BK7", NBK7)],
                   targets=[TG("Screen", [m.face("Screen", "-z")])], cells=30)
        sc, a, b = solve(m, st)
        R = fresnel(1.0, NBK7, math.cos(math.radians(ang)))
        exf = 100.0 * (1 - R) / (1 + R)
        good = both(tag, sc, a, b, 0, exf, 0.005)
        if ang == 0.0:
            tot = sum(a.face_absorbed.values()) + a.escaped + a.lost
            g = abs(tot - 100.0) < 1e-9 * 100
            good &= g
            print(f"   L9 energy balance (ours): absorbed + escaped + lost = {tot:.12f} lm of 100  "
                  f"{'ok' if g else 'FAIL'}", flush=True)
        good &= verdict_ok(tag, sc, a, b)
        if ang:
            ci = math.cos(math.radians(ang))
            ct_ = math.sqrt(1 - (math.sin(math.radians(ang)) / NBK7) ** 2)
            rs = ((ci - NBK7 * ct_) / (ci + NBK7 * ct_)) ** 2
            rp = ((NBK7 * ci - ct_) / (NBK7 * ci + ct_)) ** 2
            tpol = 0.5 * ((1 - rs) / (1 + rs) + (1 - rp) / (1 + rp))
            print(f"   {tag} (information) with s and p followed separately T = {tpol:.5f}: the unpolarised model "
                  f"is {((1 - R) / (1 + R) / tpol - 1) * 100:+.2f} % off at this angle", flush=True)
        print(f"{tag} N-BK7 slab at {ang:g} deg, T = {(1 - R) / (1 + R):.6f}  {'PASS' if good else 'FAIL'}", flush=True)
        ok &= good

    # ---- L7
    m = sh.Model()
    sh.disc(m, "Lamp", (0, 0, 0), 5.0, 2.0, n_ang=64, n_r=8)
    Rc, ct, D_ = 51.68, 4.0, 25.4
    sh.plano_convex(m, "Lens", Rc, ct, D_, 20.0)
    f_ = Rc / (NBK7 - 1)
    bfl = f_ - ct / NBK7
    zt = 20.0 + ct + bfl / 2
    sh.box(m, "Screen", (-10, -10, zt), (20, 20, 2))
    st = study(sources=[LS("Beam", "beam", 100.0, [m.face("Lamp", "top")])],
               lenses=[LE("Lens", [m.bodies[1]], "N-BK7", NBK7)],
               targets=[TG("Screen", [m.face("Screen", "-z")])], cells=200)
    sc, a, b = solve(m, st)
    tg = sc.targets[0]
    area = sc.sources[0].area
    # transmitted flux: single pass through both faces + internal multiple reflections, integrated over the beam
    hs = np.linspace(0, math.sqrt(area / math.pi), 2001)
    tr_ = []
    for hh in hs:
        t1 = math.asin(hh / Rc)
        t1p = math.asin(math.sin(t1) / NBK7)
        R1 = fresnel(1.0, NBK7, math.cos(t1))
        R2 = fresnel(NBK7, 1.0, math.cos(t1 - t1p))
        tr_.append((1 - R1) * (1 - R2) / (1 - R1 * R2))
    tr_ = np.array(tr_)
    exf = 100.0 * float(np.trapezoid(tr_ * hs, hs) / np.trapezoid(hs, hs))
    good = both("L7", sc, a, b, 0, exf, 0.005)
    h1 = 1 - ct / (NBK7 * Rc / (NBK7 - 1))          # beam height at the flat face / at the front
    e_axis = (1 - Rn) ** 2 * 100.0 / area * 1e6 / (h1 * 0.5) ** 2
    for r, nm in ((a, "ours"), (b, "Mitsuba")):
        c = tg.nu // 2
        sl = (slice(c - 2, c + 2), slice(c - 2, c + 2))       # the 4 x 4 cells around the axis (0.4 x 0.4 mm)
        val = float(r.maps[0][sl].sum() / tg.cov[sl].sum() * 1e6)
        se = float(np.sqrt((r.maps_se[0][sl] ** 2).sum()) / tg.cov[sl].sum() * 1e6)
        good &= check("L7", f"{nm} illuminance on the axis (lux)", val, se, e_axis, 0.03)
    good &= verdict_ok("L7", sc, a, b)
    print(f"L7 plano-convex lens, f {f_:.2f} mm, BFL {bfl:.3f} mm, screen at BFL/2  {'PASS' if good else 'FAIL'}",
          flush=True)
    ok &= good

    # ---- L8
    m = sh.Model()
    f8, r1, r2, R8 = 20.0, 8.0, 60.0, 0.95
    sh.paraboloid(m, "Reflector", f8, r1, r2, 2.0)
    sh.box(m, "Wall", (-500, -500, 500), (1000, 1000, 5))
    st = study(sources=[LS("Bulb", "point", 1000.0, [], [0, 0, f8])],
               mirrors=[SS("Reflector", "mirror", [m.face("Reflector", "mirror")], R8)],
               targets=[TG("Wall", [m.face("Wall", "-z")])], cells=200)
    sc, a, b = solve(m, st)
    tg = sc.targets[0]
    cz = lambda r: (f8 - r * r / (4 * f8)) / (f8 + r * r / (4 * f8))          # noqa: E731
    refl = R8 * 1000.0 * (cz(r1) - cz(r2)) / 2
    Zp = 500 - f8
    exf = refl + I * sh.rect_solid_angle(1000, 1000, Zp)

    def E8(x, y, z):
        r = np.hypot(x, y)
        e = I * Zp / (Zp * Zp + r * r) ** 1.5
        return (e + np.where((r > r1) & (r < r2), 16 * R8 * I * f8 ** 2 / (4 * f8 ** 2 + r * r) ** 2, 0.0)) * 1e6
    ex = cell_avg(tg, E8, q=8)
    cc = tg.centers()
    rr = np.hypot(cc[..., 0], cc[..., 1])
    ring = (rr > 20) & (rr < 50)                       # well inside the reflected annulus (cells 5 mm)
    good = both("L8", sc, a, b, 0, exf, 0.01, ex, region=ring, rtol=0.02)
    good &= verdict_ok("L8", sc, a, b)
    print(f"L8 parabolic reflector (reflected {refl:.3f} lm, total {exf:.3f} lm)  {'PASS' if good else 'FAIL'}",
          flush=True)
    ok &= good

    # ---- L9 determinism
    import numba
    from solverstudio.modules.optics import illum_trace as T
    nt = numba.get_num_threads()
    r_all = T.run(sc, 400_000, seed=7, record_paths=0)
    numba.set_num_threads(1)
    r_one = T.run(sc, 400_000, seed=7, record_paths=0)
    numba.set_num_threads(nt)
    r_again = T.run(sc, 400_000, seed=7, record_paths=0)
    same = (np.array_equal(r_all.maps[0], r_again.maps[0]) and
            np.allclose(r_all.maps[0], r_one.maps[0], rtol=1e-12, atol=1e-15))
    print(f"L9 deterministic: same answer twice and on 1 vs {nt} threads  {'PASS' if same else 'FAIL'}", flush=True)
    ok &= same
    print(f"({time.time() - t00:.0f} s; Mitsuba ({DEVICE}) {SECONDS['mitsuba']:.1f} s of it)")
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
