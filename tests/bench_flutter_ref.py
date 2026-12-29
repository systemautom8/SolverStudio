"""Flutter study against references other than the benchmark it was built on (that one: tests/bench_flutter.py): exact
results, the same flow at another size and in another fluid, and flaps published by other authors.

    python tests/bench_flutter_ref.py                   axis similar steel, both solvers, about 20 minutes
    python tests/bench_flutter_ref.py scaled            flutter's first 50 steps at another size (about 10 minutes)
    python tests/bench_flutter_ref.py short light fast  the published flaps: hours each, for the night
  options: --levels=1,2 (axis, steel)  --solvers=fenicsx,elmer  --out=DIR

Every case goes the program's own way (flutter.solve: checks, mesher, both solvers, evaluation, verdict) and judges each
solver by itself. Limits and their reasons were written before the first run (2026-12-25).

axis     The cylinder and the flap in the middle of the channel, the flow of FSI1 (Reynolds number 20, steady): by
         symmetry the flap does not move sideways and there is no lift. Both solvers use one mesh, which is not
         symmetric: what is left is their own error. Limits: 3 % of the published sideways displacement of FSI1
         (2.5e-5 m) and 5 % of its lift (0.038 N/m) - the error this study allows itself where the answer is not zero.
         Mesh levels 1 and 2.
similar  FSI1 in water at a tenth of the size and in air at a fifth, everything else kept in proportion: the same
         Reynolds number U D / nu, the same stiffness against the flow, E / (rho U^2), the same Poisson's ratio. Then
         every length over D and every force over rho U^2 D is that of FSI1 (the equations of S. Turek, J. Hron, FSI
         benchmark, TU Dortmund, hold no other number in a steady flow; published values, finest level:
         https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_tests/
         fsi_fsi_tests.html). Limits: those of FSI1 (ux 5 %, uy 3 %, drag 3 %, lift 5 %). A tolerance with a unit
         somewhere in a solver, or a length in metres in the mesher, would show here.
steel    A steel strip without flow, 350 x 5 mm, plane strain, under its own weight: tip deflection w L^4 / (8 E I)
         with w = rho g h (R. C. Hibbeler, "Mechanics of Materials", 8th ed., Appendix C, p. 809, copy at
         https://sokocalo.engr.ucdavis.edu/~jeremic/Classes/ENG104/Beams_deflections.pdf; plane strain: E / (1 - nu^2)
         for E), 3.005e-4 m. Let go at once it swings about that position with the first natural frequency
         (1.8751)^2 / (2 pi L^2) sqrt(E I / (rho h)) = 35.75 Hz (L. P. Tosi, B. Dorschner, T. Colonius, "Flutter
         instability in an internal flow energy harvester", 2020, Eqs. (D 1) to (D 4) and Table 11, p. 35-36,
         https://arxiv.org/abs/2010.04037). The motion is compared with the sum of the first five beam modes (D 3),
         read the same way. Limits: deflection 0.5 % (thickness / length = 1/70: shear and root take less than 0.1 %),
         frequency 1 %, middle and size of the swing 1.5 % (the second mode adds a ripple of 1.4 % whose phase after
         twelve swings is not reproduced). 60 steps per swing: 0.1 % in frequency. Mesh levels 1 and 2.
scaled   The start of FSI2 (50 steps) and the same in water at a tenth of the size: displacements over D and forces
         over rho U^2 D after the last step within 0.5 %. Reason: the equations are the same number for number; the two
         meshes may differ in single triangles. (Until 2026-12-25 the time scheme of FEniCSx depended on the unit of
         time.)
short, light, fast      The flap of FSI2 changed in one number each, by A. Kundu, A. K. Soti, R. Bhardwaj, M. C.
         Thompson, "The response of an elastic splitter plate attached to a cylinder to laminar pulsatile flow",
         J. Fluids Struct., accepted November 2016, Table 6, https://arxiv.org/abs/1611.03173 (their own code, immersed
         boundaries): largest sideways tip displacement / D and frequency D / U
             short  flap length 1 D instead of 3.5 D               0.37    0.35
             light  flap 5 times as dense as the fluid, not 10     0.45    0.23
             fast   Reynolds number 200 instead of 100             0.89    0.20
         Limits: displacement 12 %, frequency 5 %. Reason: the rounded corners of their flap alone changed the
         benchmark's displacement by about 8 % (their section 2.1.2), and this study allows itself 5 % there; they give
         the frequency with two digits (up to 2.5 %), this study allows itself 3 %.
"""
import math
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.modules.structural import flutter as F  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "flutter_ref")
OPT = {}
BAD = []


def check(tag, good, text):
    print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)
    if not good:
        BAD.append(tag)


def solve(tag, p, level, want=None):
    """Both solvers on one set of inputs: {name: outputs}; the program's verdict must be `want` (None: only shown)."""
    wd = os.path.join(OPT.get("--out", OUT), tag.replace(" ", "_") + f"_L{level}")
    t = time.time()
    res = F.solve(p, wd, solvers=OPT.get("--solvers", "fenicsx,elmer").split(","), level=level,
                  log=lambda s: print("   ", s, flush=True))
    for r in res["results"]:
        if "error" in r:
            check(tag, False, f"level {level}: {r['name']} failed: {r['error'][-400:]}")
    text = f"level {level}: verdict of the program: {res['status']} ({time.time() - t:.0f} s)"
    if want is None or "--solvers" in OPT:
        print(f"{tag} {text}", flush=True)
    else:
        check(tag, res["status"] == want, text)
    return {r["name"]: r for r in res["results"] if "error" not in r}


def levels():
    return [int(x) for x in OPT.get("--levels", "1,2").split(",")]


def axis():
    p = F.preset("FSI1")
    p["cy"] = 0.5 * p["H"]
    ref = {k: v for k, _l, _u, v, _t in F.SCORED["FSI1"]}
    lim = dict(uy=0.03 * ref["uy"], lift=0.05 * ref["lift"])
    for lev in levels():
        for n, r in solve("axis", p, lev, "verified").items():
            o = r["out"]
            check("axis", all(abs(o[k]) < v for k, v in lim.items()),
                  f"level {lev} {n:8s} sideways {o['uy']:+.2e} m (exact 0, limit {lim['uy']:.1e}), lift "
                  f"{o['lift']:+.2e} N/m (exact 0, limit {lim['lift']:.1e}); drag {o['drag']:.4f} N/m, ux "
                  f"{o['ux']:.4e} m")


def scaled_to(case, size, rho, nu):
    """The published case at `size` times its size in another fluid: (inputs, factor of lengths, factor of forces)."""
    p, q = F.preset(case), F.preset(case)
    for k in F.GEOMETRY:
        q[k] = p[k] * size
    q["rho_f"], q["nu_f"] = rho, nu
    q["U"] = p["U"] * (nu / p["nu_f"]) / size                          # same Reynolds number
    f = rho * q["U"] ** 2 / (p["rho_f"] * p["U"] ** 2)                 # pressure of the flow against the original's
    q["mu_s"], q["rho_s"] = p["mu_s"] * f, p["rho_s"] * rho / p["rho_f"]
    s = size * p["U"] / q["U"]                                         # time
    q["dt"], q["t_end"], q["ramp"] = p["dt"] * s, p["t_end"] * s, p["ramp"] * s
    return q, size, f * size


def similar():
    for tag, size, rho, nu in (("water", 0.1, 998.0, 1.0e-6), ("air", 0.2, 1.2, 1.5e-5)):
        p, a, b = scaled_to("FSI1", size, rho, nu)
        print(f"similar: {tag}, cylinder {2000 * p['r']:g} mm, {p['U'] * 1000:.3g} mm/s, flap E "
              f"{2 * p['mu_s'] * (1 + p['nu_s']):.4g} Pa, Reynolds number {F.reynolds(p):.4g}", flush=True)
        for n, r in solve(f"similar {tag}", p, 1, "verified").items():
            e = {k: r["out"][k] / (v * (a if k[0] == "u" else b)) - 1 for k, _l, _u, v, _t in F.SCORED["FSI1"]}
            check("similar", all(abs(e[k]) < t for k, _l, _u, _v, t in F.SCORED["FSI1"]),
                  f"{tag} {n:8s} against the published FSI1: "
                  + ", ".join(f"{k} {x * 100:+.2f} %" for k, x in e.items()))


def beam_swing(t, still, f1):
    """Tip of a cantilever (deflection `still` at rest) let go at t = 0 under its weight: first five modes."""
    roots = [1.875104, 4.694091, 7.854757, 10.995541, 14.137168]
    w = np.zeros_like(t)
    for i, x in enumerate(roots):
        s = (math.sinh(x) - math.sin(x)) / (math.cosh(x) + math.cos(x))
        w += 8 * 4 * s / x ** 5 * (-1) ** i * (1 - np.cos(2 * math.pi * f1 * (x / roots[0]) ** 2 * t))
    return still * w


def steel():
    E, nu, rho, g, L, h = 210e9, 0.3, 7850.0, 9.81, 0.35, 0.005
    p = F.preset("CSM1")
    p.update(flap_h=h, flap_l=L, rho_s=rho, mu_s=E / (2 * (1 + nu)), nu_s=nu, g=g)
    EI = E / (1 - nu ** 2) * h ** 3 / 12
    still = rho * g * h * L ** 4 / (8 * EI)
    f1 = 1.8751 ** 2 / (2 * math.pi * L * L) * math.sqrt(EI / (rho * h))
    for lev in levels():
        for n, r in solve("steel still", p, lev, "verified").items():
            e = -r["out"]["uy"] / still - 1
            check("steel", abs(e) < 0.005, f"level {lev} {n:8s} hangs {-r['out']['uy'] * 1e3:.5f} mm (exact "
                  f"{still * 1e3:.5f} mm, {e * 100:+.3f} %, limit 0.5 %)")
        q = dict(p, kind="transient", dt=1 / (60 * f1), t_end=12 / f1)
        t = np.arange(1, 721) * q["dt"]
        ref = F.evaluate(dict(t=t, uy=-beam_swing(t, still, f1)), q)
        for n, r in solve("steel swing", q, lev, "verified").items():
            o = r["out"]
            if o.get("uy_amp") is None:
                check("steel", False, f"level {lev} {n:8s} no lasting swing: {o.get('swing')}")
                continue
            e = {k: o[k] / ref[k] - 1 for k in ("uy_mean", "uy_amp", "uy_freq")}
            check("steel", abs(e["uy_freq"]) < 0.01 and max(abs(e["uy_mean"]), abs(e["uy_amp"])) < 0.015,
                  f"level {lev} {n:8s} swings at {o['uy_freq']:.3f} Hz (beam {f1:.3f}, {e['uy_freq'] * 100:+.2f} %, "
                  f"limit 1 %) about {o['uy_mean'] * 1e3:.5f} mm ({e['uy_mean'] * 100:+.2f} %) by "
                  f"{o['uy_amp'] * 1e3:.5f} mm ({e['uy_amp'] * 100:+.2f} %, limit 1.5 %)")


def scaled():
    p = F.preset("FSI2")
    q, a, b = scaled_to("FSI2", 0.1, 998.0, 1.0e-6)
    p["t_end"], q["t_end"] = 50 * p["dt"], 50 * q["dt"]
    print(f"scaled: water, {q['U'] * 1000:.3g} mm/s, step {q['dt']:g} s; weight of the time scheme "
          f"{F.time_weight(q):g} (original {F.time_weight(p):g})", flush=True)
    one, two = solve("scaled original", p, 1), solve("scaled water", q, 1)
    for n in sorted(set(one) & set(two)):
        x, y = one[n]["out"], two[n]["out"]
        e = {k: y[k + "_end"] / (x[k + "_end"] * (a if k[0] == "u" else b)) - 1 for k in ("ux", "uy", "drag", "lift")}
        check("scaled", max(map(abs, e.values())) < 0.005, f"{n:8s} after 50 steps: "
              + ", ".join(f"{k} {v * 100:+.3f} %" for k, v in e.items()) + " (limit 0.5 %)")


def _published(tag, y, st, dt, **change):
    p = F.preset("FSI2")
    p.update(L=2.0, dt=dt, t_end=12.0, **change)
    D = 2 * p["r"]
    for n, r in solve(tag, p, int(OPT.get("--levels", "1").split(",")[0]), "verified").items():
        o = r["out"]
        if o.get("uy_amp") is None:
            check(tag, False, f"{n:8s} no lasting swing: {F.says(n, o.get('swing') or {})}")
            continue
        got, f = (abs(o["uy_mean"]) + o["uy_amp"]) / D, o["uy_freq"] * D / p["U"]
        check(tag, abs(got / y - 1) < 0.12 and abs(f / st - 1) < 0.05,
              f"{n:8s} tip moves {got:.3f} D sideways (published {y}, {(got / y - 1) * 100:+.1f} %, limit 12 %), "
              f"frequency {f:.4f} U / D (published {st}, {(f / st - 1) * 100:+.1f} %, limit 5 %)")


def short():
    _published("short", 0.37, 0.35, 0.005, flap_l=0.1)


def light():
    _published("light", 0.45, 0.23, 0.008, rho_s=5000.0)


def fast():
    _published("fast", 0.89, 0.20, 0.01, nu_f=0.5e-3)


CASES = {f.__name__: f for f in (axis, similar, steel, scaled, short, light, fast)}


def main(argv):
    OPT.update({a.split("=", 1)[0]: a.split("=", 1)[-1] for a in argv if a.startswith("--")})
    for n in [a for a in argv if not a.startswith("--")] or ["axis", "similar", "steel"]:
        t = time.time()
        try:
            CASES[n]()
        except Exception as e:  # noqa: BLE001 - a case that breaks is a failure, the others still run
            check(n, False, f"{type(e).__name__}: {str(e)[-600:]}")
        print(f"-- {n}: {time.time() - t:.0f} s", flush=True)
    print("ALL PASS" if not BAD else f"SOME FAIL: {sorted(set(BAD))}")
    return 0 if not BAD else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
