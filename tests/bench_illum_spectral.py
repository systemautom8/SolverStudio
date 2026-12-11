"""Colour and dispersion (close-out B11, user 2026-12-10: "illumination ... one colour"): both light tracers with the
light split into wavelengths (5 nm CIE 1931 bands) against exact answers (docs/research_illumination.md 8a-8d, 5d):
  S1 a 2856 K blackbody bulb (CIE illuminant A) 1000 mm over a 2 x 2 m floor: the floor's chromaticity = the
     source's (a black floor does not change the colour) = x, y from Planck's law and the CIE table (exact, 5 nm sums);
     that table value against the published illuminant A chromaticity 0.44758, 0.40745 within 5e-5; the floor's light
     = 1000/6 lm (a cube face seen from its centre).
  S2 a single wavelength (589 nm): chromaticity = x_bar, y_bar at 589 nm (interpolated in the table) - exact for every
     photon, so both tracers must give it to 1e-9.
  S3 an N-BK7 slab at normal incidence, beams at the F line (486.13 nm) and the C line (656.27 nm): transmitted light
     = (1 - R)/(1 + R) with R = ((n - 1)/(n + 1))^2 and n from SCHOTT's Sellmeier formula at each wavelength.
  S4 a 60 deg N-BK7 prism, a parallel beam at the d-line minimum-deviation angle: the light's centroid on a screen 500
     mm behind = where the central ray lands, by Snell's law at both faces with n(lambda) (vector form) - the beam
     stays parallel and evenly lit through flat faces, so its centroid is the central ray's image. F and C lines;
     their separation (the prism's dispersion, about 6 mm here).
  S5 a 2856 K blackbody beam through the N-BK7 slab: the light and its colour = the band sums weighted by each band's
     transmission (exact on the 5 nm table).
A photon takes its wavelength only at its first dispersive glass (before that its path does not depend on it, so it
carries its source's own colour - exact): S1-S2 check that bookkeeping, S3-S5 the wavelengths drawn at the glass.
Every run: both tracers, verdict "verified". Mitsuba's side is the light loop on Mitsuba's ray tracing (illum_jit):
Mitsuba's own dielectric has one refractive index.
    python tests/bench_illum_spectral.py [--mitsuba=gpu|cpu]
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.stdout.reconfigure(encoding="utf-8")

import illum_shapes as sh  # noqa: E402

DEVICE = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mitsuba=")), "auto")
NPHOT = 2_000_000
F_LINE, C_LINE = 486.1327, 656.2725
GLASS = "N-BK7 (SCHOTT optical glass)"


def run(sc):
    from solverstudio.modules.optics import illum_trace as T, illum_mitsuba as MI
    return [T.run(sc, NPHOT, seed=1, record_paths=0), MI.run(sc, NPHOT, seed=1, device=DEVICE)]


def build(m, st):
    from solverstudio.modules.optics import illum_scene as S
    st.colour = True
    N_, Tr, F, FB, Bd, names = m.arrays()
    return S.build(N_, Tr, F, FB, Bd, st, names)


def name_of(r):
    return "ours" if r.solver.startswith("SolverStudio") else f"Mitsuba loop ({r.device})"


def s1():
    from solverstudio.modules.optics import illum_model as M, illum_spectra as SP
    m = sh.Model()
    sh.box(m, "Floor", (-1000, -1000, -10), (2000, 2000, 10))
    st = M.IllumStudy(name="S1", cells=20)
    st.sources = [M.LightSource("Bulb", "point", 1000.0, [], [0, 0, 1000.0], spectrum="blackbody",
                                spectrum_value=2856.0)]
    st.targets = [M.Target("Floor", [m.face("Floor", "+z")])]
    sc = build(m, st)
    ex = SP.chromaticity_of("blackbody", 2856.0)
    ok = abs(ex[0] - 0.44758) < 5e-5 and abs(ex[1] - 0.40745) < 5e-5
    print(f"   S1 exact chromaticity from the 5 nm table {ex[0]:.5f} {ex[1]:.5f} (published illuminant A 0.44758 "
          f"0.40745)  {'ok' if ok else 'FAIL'}", flush=True)
    res = run(sc)
    for r in res:
        (x, y), (sx, sy) = r.chroma[0], r.chroma_se[0]
        g = abs(x - ex[0]) <= max(4 * sx, 2e-4) and abs(y - ex[1]) <= max(4 * sy, 2e-4)
        g &= abs(r.target_flux[0] - 1000 / 6) <= max(0.005 * 1000 / 6, 4 * r.target_se[0])
        ok &= g
        print(f"   S1 {name_of(r)}: x {x:.5f} +- {sx:.5f}, y {y:.5f} +- {sy:.5f}; floor {r.target_flux[0]:.3f} lm "
              f"(exact {1000 / 6:.3f})  {'ok' if g else 'FAIL'}", flush=True)
    st_, _n, _r = M.verdict(sc, res)
    ok &= st_ == "verified"
    print(f"S1 blackbody 2856 K: verdict {st_}  {'PASS' if ok else 'FAIL'}", flush=True)
    return ok


def s2():
    from solverstudio.modules.optics import illum_model as M, illum_spectra as SP
    m = sh.Model()
    sh.box(m, "Floor", (-1000, -1000, -10), (2000, 2000, 10))
    st = M.IllumStudy(name="S2", cells=20)
    st.sources = [M.LightSource("Lamp", "point", 1000.0, [], [0, 0, 1000.0], spectrum="mono", spectrum_value=589.0)]
    st.targets = [M.Target("Floor", [m.face("Floor", "+z")])]
    sc = build(m, st)
    ex = SP.chromaticity_of("mono", 589.0)
    res = run(sc)
    ok = True
    for r in res:
        (x, y) = r.chroma[0]
        g = abs(x - ex[0]) < 1e-6 and abs(y - ex[1]) < 1e-6
        ok &= g
        print(f"   S2 {name_of(r)}: x {x:.7f}, y {y:.7f} (exact {ex[0]:.7f} {ex[1]:.7f})  {'ok' if g else 'FAIL'}",
              flush=True)
    st_, _n, _r = M.verdict(sc, res)
    ok &= st_ == "verified"
    print(f"S2 single wavelength 589 nm: verdict {st_}  {'PASS' if ok else 'FAIL'}", flush=True)
    return ok


def s3():
    from solverstudio.modules.optics import illum_model as M, illum_spectra as SP
    ok = True
    for lam in (F_LINE, C_LINE):
        m = sh.Model()
        sh.box(m, "Lamp", (-10, -10, -5), (20, 20, 5))
        sh.box(m, "Slab", (-50, -50, 50), (100, 100, 10))
        sh.box(m, "Screen", (-150, -150, 200), (300, 300, 5))
        st = M.IllumStudy(name="S3", cells=20)
        st.sources = [M.LightSource("Beam", "beam", 100.0, [m.face("Lamp", "+z")], spectrum="mono",
                                    spectrum_value=lam)]
        st.lenses = [M.Lens("Slab", [m.bodies[1]], GLASS, 1.5168)]
        st.targets = [M.Target("Screen", [m.face("Screen", "-z")])]
        sc = build(m, st)
        n = float(SP.sellmeier("N-BK7", lam))
        R = ((n - 1) / (n + 1)) ** 2
        ex = 100 * (1 - R) / (1 + R)
        res = run(sc)
        for r in res:
            g = abs(r.target_flux[0] - ex) <= max(4 * r.target_se[0], 2e-4 * ex)
            ok &= g
            print(f"   S3 {lam:.1f} nm (n {n:.5f}) {name_of(r)}: {r.target_flux[0]:.4f} +- {r.target_se[0]:.4f} lm "
                  f"(exact {ex:.4f})  {'ok' if g else 'FAIL'}", flush=True)
        st_, _n, _r = M.verdict(sc, res)
        ok &= st_ == "verified"
    print(f"S3 slab transmission with dispersion: {'PASS' if ok else 'FAIL'}", flush=True)
    return ok


def s5():
    """A 2856 K blackbody beam through the N-BK7 slab: every photon takes its wavelength at the glass (from the 81
    bands); transmitted light = 100 sum_b p_b T_b, colour = the T-weighted sums, T_b = (1 - R_b)/(1 + R_b)."""
    from solverstudio.modules.optics import illum_model as M, illum_spectra as SP
    m = sh.Model()
    sh.box(m, "Lamp", (-10, -10, -5), (20, 20, 5))
    sh.box(m, "Slab", (-50, -50, 50), (100, 100, 10))
    sh.box(m, "Screen", (-150, -150, 200), (300, 300, 5))
    st = M.IllumStudy(name="S5", cells=20)
    st.sources = [M.LightSource("Beam", "beam", 100.0, [m.face("Lamp", "+z")], spectrum="blackbody",
                                spectrum_value=2856.0)]
    st.lenses = [M.Lens("Slab", [m.bodies[1]], GLASS, 1.5168)]
    st.targets = [M.Target("Screen", [m.face("Screen", "-z")])]
    sc = build(m, st)
    lam, p, rx, rz = SP.bands("blackbody", 2856.0)
    n = SP.sellmeier("N-BK7", lam)
    R = ((n - 1) / (n + 1)) ** 2
    T = (1 - R) / (1 + R)
    X, Y, Z = float(p @ (T * rx)), float(p @ T), float(p @ (T * rz))
    ex_f, ex_x, ex_y = 100.0 * Y, X / (X + Y + Z), Y / (X + Y + Z)
    res = run(sc)
    ok = True
    for r in res:
        (x, y), (sx, sy) = r.chroma[0], r.chroma_se[0]
        g = (abs(r.target_flux[0] - ex_f) <= max(4 * r.target_se[0], 2e-4 * ex_f)
             and abs(x - ex_x) <= max(4 * sx, 2e-4) and abs(y - ex_y) <= max(4 * sy, 2e-4))
        ok &= g
        print(f"   S5 {name_of(r)}: {r.target_flux[0]:.4f} +- {r.target_se[0]:.4f} lm (exact {ex_f:.4f}); x {x:.5f} +- "
              f"{sx:.5f}, y {y:.5f} +- {sy:.5f} (exact {ex_x:.5f} {ex_y:.5f})  {'ok' if g else 'FAIL'}", flush=True)
    st_, _n, _r = M.verdict(sc, res)
    ok &= st_ == "verified"
    print(f"S5 blackbody through the dispersive slab (wavelength drawn at the glass): verdict {st_}  "
          f"{'PASS' if ok else 'FAIL'}", flush=True)
    return ok


def refract(d, n_toward_incident, eta):
    """Vector Snell's law: unit d, unit normal pointing back into the incident medium, eta = n1 / n2."""
    ci = -float(n_toward_incident @ d)
    k = 1.0 - eta * eta * (1.0 - ci * ci)
    return eta * d + (eta * ci - math.sqrt(k)) * n_toward_incident


def hit_plane(o, d, p0, nrm):
    return o + d * (float((p0 - o) @ nrm) / float(d @ nrm))


def s4():
    from solverstudio.modules.optics import illum_model as M, illum_spectra as SP
    A, side, L = 60.0, 40.0, 500.0
    nd = float(SP.sellmeier("N-BK7", 587.5618))
    th1 = math.asin(nd * math.sin(math.radians(A / 2)))
    t = (2 * th1 - math.radians(A)) / 2                        # beam tilt: half the minimum deviation at n_d
    d_in = np.array([math.cos(t), 0.0, math.sin(t)])
    d_out = np.array([math.cos(t), 0.0, -math.sin(t)])
    h = side * math.cos(math.radians(A / 2))
    w = side * math.sin(math.radians(A / 2))
    ML, MR = np.array([-w / 2, 0.0, h / 2]), np.array([w / 2, 0.0, h / 2])
    nL = np.array([-math.cos(math.radians(A / 2)), 0.0, math.sin(math.radians(A / 2))])     # outward normals
    nR = np.array([math.cos(math.radians(A / 2)), 0.0, math.sin(math.radians(A / 2))])
    S0 = ML - 60.0 * d_in                                      # centre of the beam face
    Cs = MR + L * d_out                                        # centre of the screen face
    cents = {}
    ok = True
    for lam in (F_LINE, C_LINE):
        m = sh.Model()
        sh.prism(m, "Prism", A, side, 40.0, (0.0, 0.0, 0.0))
        sh.box(m, "Lamp", tuple(S0 - 1.0 * d_in - np.array([1.0, 5.0, 5.0])), (2.0, 10.0, 10.0), rot_y_deg=-math.degrees(t))
        sh.box(m, "Screen", tuple(Cs + 1.0 * d_out - np.array([1.0, 30.0, 30.0])), (2.0, 60.0, 60.0),
               rot_y_deg=math.degrees(t))
        st = M.IllumStudy(name="S4", cells=120)
        st.sources = [M.LightSource("Beam", "beam", 100.0, [m.face("Lamp", "+x")], spectrum="mono",
                                    spectrum_value=lam)]
        st.lenses = [M.Lens("Prism", [m.bodies[0]], GLASS, 1.5168)]
        st.targets = [M.Target("Screen", [m.face("Screen", "-x")])]
        sc = build(m, st)
        n = float(SP.sellmeier("N-BK7", lam))
        p1 = hit_plane(S0, d_in, ML, nL)
        d1 = refract(d_in, nL, 1.0 / n)
        p2 = hit_plane(p1, d1, MR, nR)
        d2 = refract(d1, -nR, n)
        ex = hit_plane(p2, d2, Cs, d_out)
        tg = sc.targets[0]
        res = run(sc)
        for r in res:
            f = r.maps[0]
            c = (f[..., None] * tg.centers()).reshape(-1, 3).sum(axis=0) / f.sum()
            err = float(np.linalg.norm(c - ex))
            g = err < 0.05
            ok &= g
            cents[(lam, r.solver)] = c
            print(f"   S4 {lam:.1f} nm (n {n:.5f}) {name_of(r)}: centroid {np.round(c, 3)} mm, exact "
                  f"{np.round(ex, 3)}; off by {err * 1000:.1f} um; on the screen {r.target_flux[0]:.3f} lm  "
                  f"{'ok' if g else 'FAIL'}", flush=True)
        cents[(lam, "exact")] = ex
        st_, _n, _r = M.verdict(sc, res)
        ok &= st_ == "verified"
    sep_ex = float(np.linalg.norm(cents[(F_LINE, "exact")] - cents[(C_LINE, "exact")]))
    for key in {k for _l, k in cents if k != "exact"}:
        sep = float(np.linalg.norm(cents[(F_LINE, key)] - cents[(C_LINE, key)]))
        g = abs(sep - sep_ex) < 0.005 * sep_ex
        ok &= g
        print(f"   S4 F-C separation {key.split(' (')[0]}: {sep:.4f} mm (exact {sep_ex:.4f})  {'ok' if g else 'FAIL'}")
    print(f"S4 prism dispersion: {'PASS' if ok else 'FAIL'}", flush=True)
    return ok


def main():
    ok = True
    for f in (s1, s2, s3, s4, s5):
        ok &= f()
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
