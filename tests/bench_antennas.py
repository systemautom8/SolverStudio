"""Antennas beyond the dipole (close-out B8, user 2026-12-10: "antennas dipoles only"): monopole on a ground plane,
small loop, Yagi-Uda - each against exact or published numbers (sources: docs/research_closeout_em_radiation.md,
Topic 1).

  A1 NEC-2 manual, Example 1 (nec2prt3.pdf pp. 83-84): half-wave dipole, radius 0.001 wavelength, 7 segments,
     299.8 MHz (wavelength 1.0000 m) -> "8.26979E+01 4.63060E+01" ohm; within 0.01 ohm (the manual's 1981 Fortran
     run against nec2++ in double precision: 82.697 + j46.302 measured 2026-12-10)
  A2 monopole 0.25 m, radius 10 mm, on an infinite perfect ground: NEC-2 and Meep each equal half their own dipole
     of twice the height (image theory, Nikolova Lecture 9 Eq. 9.66): resonance within 1 %, resistance at
     resonance within 3 %; NEC-2's average power gain over the ground is 2 (NEC-2 manual: "should be 2", its own
     example 1.5 % off); the study's verdict is VERIFIED (NEC-2 vs Meep, and the own wire MoM; without WSL - no
     Meep on Windows - NEC-2 vs the own wire MoM, which models the monopole as half its image dipole)
  A3 small loop 30 mm, wire 0.5 mm, 200-400 MHz: NEC-2 with the same current all round against the exact
     radiation resistance (Nikolova Lecture 12 Eq. 12.28) within 0.5 % at every frequency of the sweep; the study's
     verdict (one solver + exact) is VERIFIED. Information: NEC-2 with one feed gap reads higher - a real loop's
     current is not uniform
  A4 Yagi-Uda, 5 elements (Stutzman & Thiele), 300 MHz: NEC-2 reproduces the published NEC-2 run (University of
     Utah ECE 5324 NEC lecture: 9.31 dBi, 9.03 + j28.9 ohm); the app's own wire method of moments (Galerkin,
     triangle currents - an independent formulation) agrees within 0.1 dB in gain and 3 % in resistance; the
     study's verdict is VERIFIED
  A5 Yagi-Uda, 3 elements (NBS Technical Note 688, 0.4 wavelength), 400 MHz: the forward gain over a half-wave
     dipole (gain - 2.16 dB, the report's own conversion) of both solvers is within the measurement's 0.5 dB of
     the measured 7.1 dB
    python tests/bench_antennas.py [A1 A2 ...]
"""
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.modules.systems import domains as D  # noqa: E402

OK = [True]
FAILS = [0]


def check(tag, label, good, text=""):
    OK[0] &= bool(good)
    FAILS[0] += 0 if good else 1
    print(f"   {tag} {label}: {text}  {'ok' if good else 'FAIL'}", flush=True)
    return good


def case_end(name, n0):
    print(f"{name}  {'PASS' if FAILS[0] == n0 else 'FAIL'}", flush=True)


def nec(job):
    return D.nec_job(job)            # the Windows solver pack's PyNEC, else the 'em' environment in WSL


def params(**kw):
    p = D.defaults("antenna")
    p.update(kw)
    return p


def verdict(tag, p):
    t0 = time.time()
    status, res, rows = D.run("antenna", p)
    for lab, vals, sp, tol, ex in rows:
        vs = ", ".join("-" if v is None else f"{v:.5g}" for v in vals)
        print(f"      {lab}: {vs}" + (f"  spread {sp * 100:.2f} % (tol {tol * 100:g} %)" if sp is not None and tol else "")
              + (f"  exact {ex:.5g}" if ex is not None else ""), flush=True)
    for r in res:
        if "error" in r:
            print(f"      {r['name']}: {r['error'][:300]}", flush=True)
    check(tag, "study verdict", status == "verified", f"{status} ({', '.join(r['name'] for r in res)}; "
                                                       f"{time.time() - t0:.0f} s)")
    return {r.get("_fn"): r for r in res}


def a1():
    n0 = FAILS[0]
    o = nec({"kind": "dipole", "length": 0.5, "radius": 0.001, "segments": 7, "f_start": 299.8e6, "f_end": 299.8e6,
             "n_freq": 1})
    R, X = o["R"][0], o["X"][0]
    check("A1", "NEC-2 manual example 1", abs(R - 82.6979) < 0.01 and abs(X - 46.3060) < 0.01,
          f"{R:.4f} + j{X:.4f} ohm (manual 82.6979 + j46.3060)")
    case_end("A1 NEC-2 regression", n0)


def a2():
    n0 = FAILS[0]
    pm = params(kind="monopole", h_m=0.25, radius_mm=10.0)
    pd = params(kind="dipole", L_m=0.5, radius_mm=10.0)
    m = verdict("A2", pm)
    second = ("ant_meep", "Meep") if "ant_meep" in m else ("ant_mom", "own wire MoM")     # Meep: WSL only
    for fn, nm in (("ant_nec", "NEC-2"), second):
        if fn == "ant_mom":     # it solves the monopole AS half its image dipole: no separate check there
            print("      (information) the own wire MoM models the monopole as half its image dipole - the same by "
                  "construction; it is checked against NEC-2 by the study verdict above", flush=True)
            continue
        dip = getattr(D, fn)(pd)
        mono = m.get(fn)
        if mono is None or "error" in mono or "error" in dip or "f_res" not in mono or "f_res" not in dip:
            check("A2", f"{nm} image theory", False, "no result")
            continue
        df = mono["f_res"] / dip["f_res"] - 1
        dr = mono["R_res"] / (dip["R_res"] / 2) - 1
        check("A2", f"{nm} monopole = half the dipole (image theory)", abs(df) < 0.01 and abs(dr) < 0.03,
              f"resonance {mono['f_res']:.2f} vs {dip['f_res']:.2f} MHz ({df * 100:+.2f} %), R there "
              f"{mono['R_res']:.2f} vs {dip['R_res'] / 2:.2f} ohm ({dr * 100:+.2f} %)")
    g = m.get("ant_nec", {}).get("_average_gain")
    check("A2", "NEC-2 average power gain over the perfect ground", g is not None and abs(g - 2) < 0.03,
          f"{g} (should be 2)")
    case_end("A2 monopole on a ground plane", n0)


def a3():
    n0 = FAILS[0]
    p = params(kind="loop", loop_d_mm=30.0, loop_wire_mm=0.5, f_start_MHz=200.0, f_end_MHz=400.0)
    m = verdict("A3", p)
    r = m.get("ant_nec")
    if r is None or "error" in r:
        check("A3", "NEC-2 loop", False, "no result")
    else:
        c = r["_curves"]
        worst = 0.0
        for f, R in zip(c["f_MHz"], c["R"]):
            ex = D.loop_rrad_exact(f * 1e6, 0.015)
            worst = max(worst, abs(R / ex - 1))
        check("A3", "NEC-2 (same current all round) vs exact at every frequency", worst < 0.005,
              f"largest difference {worst * 100:.3f} % over {len(c['R'])} frequencies")
    g = m.get("ant_nec_gap")
    if g is not None and "error" not in g:
        c = g["_curves"]
        for f, R in list(zip(c["f_MHz"], c["R"]))[::5]:
            ex = D.loop_rrad_exact(f * 1e6, 0.015)
            Cl = math.pi * 0.030 * f * 1e6 / D.C_LIGHT
            print(f"      (information) one feed gap at {f:.0f} MHz: {R / ex:.4f} x the uniform-current value; "
                  f"1 + 12.5 (C/lambda)^2 = {1 + 12.5 * Cl * Cl:.4f}", flush=True)
    case_end("A3 small loop", n0)


def a4():
    n0 = FAILS[0]
    p = params(kind="yagi", design="5 elements (Stutzman & Thiele)", f0_MHz=300.0)
    m = verdict("A4", p)
    r = m.get("ant_nec")
    if r is None or "error" in r:
        check("A4", "NEC-2", False, "no result")
    else:
        check("A4", "NEC-2 reproduces the published NEC-2 run",
              abs(r["G_fwd"] - 9.31) < 0.006 and abs(r["R_f0"] - 9.03) < 0.006 and abs(r["X_f0"] - 28.9) < 0.06,
              f"{r['G_fwd']:.3f} dBi, {r['R_f0']:.3f} + j{r['X_f0']:.3f} ohm (published 9.31 dBi, 9.03 + j28.9)")
        o = m.get("ant_mom")
        if o is None or "error" in o:
            check("A4", "own wire MoM", False, "no result")
        else:
            check("A4", "own wire MoM vs NEC-2: gain within 0.1 dB, resistance within 3 %",
                  abs(o["G_fwd"] - r["G_fwd"]) < 0.1 and abs(o["R_f0"] / r["R_f0"] - 1) < 0.03,
                  f"{o['G_fwd']:.3f} vs {r['G_fwd']:.3f} dBi; {o['R_f0']:.2f} + j{o['X_f0']:.2f} vs "
                  f"{r['R_f0']:.2f} + j{r['X_f0']:.2f} ohm; front-to-back {o['FB']:.2f} vs {r['FB']:.2f} dB")
    case_end("A4 Yagi-Uda, 5 elements", n0)


def a5():
    n0 = FAILS[0]
    p = params(kind="yagi", design="3 elements (NBS TN 688)", f0_MHz=400.0)
    m = verdict("A5", p)
    for fn, nm in (("ant_nec", "NEC-2"), ("ant_mom", "own wire MoM")):
        r = m.get(fn)
        if r is None or "error" in r:
            check("A5", nm, False, "no result")
            continue
        dbd = r["G_fwd"] - 2.16
        check("A5", f"{nm} gain over a half-wave dipole vs measured 7.1 dB (+-0.5)", abs(dbd - 7.1) <= 0.5,
              f"{dbd:.2f} dB ({r['G_fwd']:.2f} dBi), front-to-back {r['FB']:.1f} dB (measured ~8)")
    case_end("A5 Yagi-Uda, 3 elements, measured gain", n0)


if __name__ == "__main__":
    t00 = time.time()
    want = [a.upper() for a in sys.argv[1:]] or ["A1", "A2", "A3", "A4", "A5"]
    for tag, fn in (("A1", a1), ("A2", a2), ("A3", a3), ("A4", a4), ("A5", a5)):
        if tag in want:
            print(f"--- {tag}", flush=True)
            fn()
    print(f"({time.time() - t00:.0f} s)")
    print("ALL PASS" if OK[0] else "SOME FAIL")
    sys.exit(0 if OK[0] else 1)
