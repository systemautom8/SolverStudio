"""Illumination with polarisation followed (close-out B11, user 2026-12-10: "illumination ... no polarization"): both
light tracers against exact answers. N-BK7 slabs (n 1.5168) in a 100 lm parallel beam; every surface Fresnel, multiple
reflections inside a slab summed incoherently (non-absorbing slab, intensity per polarisation, the slab formulas of
bench_illumination L5 / L6 and research_illumination.md: T = (1 - R) / (1 + R) for each of s and p).

  P1 one slab turned 45 deg and 60 deg: T = [(1 - Rs)/(1 + Rs) + (1 - Rp)/(1 + Rp)] / 2 (the unpolarised average used
     when polarisation is not followed, (1 - R)/(1 + R) with R = (Rs + Rp)/2, is 0.36 % / 1.5 % low)
  P2 two slabs, both turned 45 deg about the same axis: the light the first lets through is partly p-polarised and the
     second sees the same split: T = (Ts^2 + Tp^2) / 2
  P3 two slabs turned 45 deg about axes 90 deg apart: s for the first is p for the second (the Stokes vector's frame
     turns by 90 deg): T = Ts Tp - lower than P2 by (Ts - Tp)^2 / 2; the light reflected off either slab leaves
     sideways and does not come back
Ts, Tp = the slab transmittances (1 - Rs)/(1 + Rs), (1 - Rp)/(1 + Rp) at 45 deg. Solvers: SolverStudio's tracer
(polarized=True) and the light loop on Mitsuba's ray tracing and Mueller functions (illum_jit); each within
max(0.05 %, 4 standard errors) of the exact value, and the study verdict VERIFIED.
    python tests/bench_illum_polarization.py [--mitsuba=gpu|cpu]
"""
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.stdout.reconfigure(encoding="utf-8")

import illum_shapes as sh  # noqa: E402

N = 1.5168
NPHOT = 4_000_000
DEVICE = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mitsuba=")), "auto")


def fresnel_sp(ang):
    ci = math.cos(math.radians(ang))
    ct = math.sqrt(1 - (math.sin(math.radians(ang)) / N) ** 2)
    rs = ((ci - N * ct) / (ci + N * ct)) ** 2
    rp = ((N * ci - ct) / (N * ci + ct)) ** 2
    return rs, rp


def slab_t(ang):
    rs, rp = fresnel_sp(ang)
    return (1 - rs) / (1 + rs), (1 - rp) / (1 + rp)


def solve(m, st):
    from solverstudio.modules.optics import illum_scene as S, illum_trace as T, illum_mitsuba as MI, illum_model as M
    N_, Tr, F, FB, B, names = m.arrays()
    sc = S.build(N_, Tr, F, FB, B, st, names)
    a = T.run(sc, NPHOT, seed=1, record_paths=0, polarized=True)
    b = MI.run(sc, NPHOT, seed=1, device=DEVICE, polarized=True)
    status, _n, rows = M.verdict(sc, [a, b])
    return a, b, status, b.device


def study(**kw):
    from solverstudio.modules.optics import illum_model as M
    st = M.IllumStudy(name="pol")
    for k, v in kw.items():
        setattr(st, k, v)
    st.polarized = True
    return st


def check(tag, label, r, exact):
    lim = max(5e-4 * exact, 4 * r.target_se[0])
    good = abs(r.target_flux[0] - exact) <= lim
    print(f"   {tag} {label}: {r.target_flux[0]:.4f} +- {r.target_se[0]:.4f} lm vs exact {exact:.4f} "
          f"({(r.target_flux[0] / exact - 1) * 100:+.3f} %, limit {lim / exact * 100:.3f} %)  {'ok' if good else 'FAIL'}",
          flush=True)
    return good


def main():
    from solverstudio.modules.optics import illum_model as M
    LS, LE, TG = M.LightSource, M.Lens, M.Target
    ok = True
    # ---- P1
    for ang in (45.0, 60.0):
        m = sh.Model()
        sh.box(m, "Lamp", (-10, -10, -5), (20, 20, 5))
        sh.box(m, "Slab", (-50, -50, 50), (100, 100, 10), rot_y_deg=ang)
        sh.box(m, "Screen", (-150, -150, 200), (300, 300, 5))
        st = study(sources=[LS("Beam", "beam", 100.0, [m.face("Lamp", "+z")])], lenses=[LE("Slab", [m.bodies[1]], "N-BK7", N)],
                   targets=[TG("Screen", [m.face("Screen", "-z")])], cells=30)
        a, b, status, dev = solve(m, st)
        ts, tp = slab_t(ang)
        ex = 50.0 * (ts + tp)
        rs, rp = fresnel_sp(ang)
        R = 0.5 * (rs + rp)
        unpol = 100 * (1 - R) / (1 + R)
        good = check("P1", f"{ang:g} deg ours", a, ex) & check("P1", f"{ang:g} deg Mitsuba ({dev})", b, ex)
        good &= status == "verified"
        print(f"P1 slab at {ang:g} deg (unpolarised model {unpol:.4f}, {(unpol / ex - 1) * 100:+.2f} %): verdict {status}  "
              f"{'PASS' if good else 'FAIL'}", flush=True)
        ok &= good
    # ---- P2 / P3
    ts, tp = slab_t(45.0)
    for tag, crossed in (("P2", False), ("P3", True)):
        m = sh.Model()
        sh.box(m, "Lamp", (-10, -10, -5), (20, 20, 5))
        sh.box(m, "Slab1", (-50, -50, 60), (100, 100, 10), rot_y_deg=45.0)
        if crossed:
            sh.box(m, "Slab2", (-50, -50, 260), (100, 100, 10), rot_x_deg=45.0)
        else:
            sh.box(m, "Slab2", (-50, -50, 260), (100, 100, 10), rot_y_deg=45.0)
        sh.box(m, "Screen", (-150, -150, 460), (300, 300, 5))
        st = study(sources=[LS("Beam", "beam", 100.0, [m.face("Lamp", "+z")])],
                   lenses=[LE("Slab1", [m.bodies[1]], "N-BK7", N), LE("Slab2", [m.bodies[2]], "N-BK7", N)],
                   targets=[TG("Screen", [m.face("Screen", "-z")])], cells=30)
        a, b, status, dev = solve(m, st)
        ex = 100.0 * (ts * tp if crossed else 0.5 * (ts * ts + tp * tp))
        good = check(tag, "ours", a, ex) & check(tag, f"Mitsuba ({dev})", b, ex) & (status == "verified")
        print(f"{tag} two slabs {'crossed (90 deg)' if crossed else 'parallel'}: exact {ex:.4f} lm, verdict {status}  "
              f"{'PASS' if good else 'FAIL'}", flush=True)
        ok &= good
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
