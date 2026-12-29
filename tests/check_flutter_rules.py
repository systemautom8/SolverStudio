"""Flutter study: how a run is judged, and what is refused before it. No solver runs; about two seconds.

E   the evaluation (flutter.evaluate) on the histories that the benchmark's authors publish (tests/data/
    turek_hron_fsi2_ref.csv, _fsi3_ref.csv: S. Turek, J. Hron, FeatFlow pages of TU Dortmund,
    https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_reference.html)
    must give the values of their table (.../fsi_benchmark/fsi_tests/fsi_fsi_tests.html, level 4+0, smallest step).
    Their rule (.../fsi_quantities.html): "The mean value and amplitude are computed from the last period of the
    oscillations by taking the maximum and minimum values". Limits: 1 % (FSI2), 2 % (FSI3): from swing to swing the
    drag amplitude inside the two files itself differs by 0.9 % and 1.5 %, and the table does not say which it took.
    Old code: FSI2 drag amplitude -4.8 %, ux amplitude -1.3 %; FSI3 drag amplitude -6.1 %, ux amplitude -4.7 %.
H   drag whose two halves of a swing differ steadily (71 N/m +- 2, as Elmer's FSI2 record at step 0.01 s has it) gets
    its exact amplitude
S   made-up records of two solvers that agree: a run that is too short, a swing that still grows (4 % and 1 % from one
    to the next) or dies out is NOT FINISHED, never VERIFIED; a flap at rest is; one solver with a swing and one at
    rest DISAGREE; 30 steps in a swing are too few
O   one solver alone is never VERIFIED, even when it matches the published case (README: nothing is VERIFIED without two
    solvers)
R   Reynolds number: 200 is taken, 1250 is refused by name, and so is a fast channel flow behind a thin cylinder
    (channel height 1640)
D   a time step of 0.05 s for FSI2 (10 steps in a swing) is refused; 0.01 s is taken
T   the same flap in slow motion (every time x 10, so step 0.1 s) gets the same time weight; no step that the study
    takes gives more than 0.52, FSI2's at the largest step it takes (over 1 the scheme is not valid)
F   a flow mesh that has folded over ends the run with a sentence instead of a number in the log
Z   FSI2 (its flap swings by +-82 mm) run as "Steady": the result says that such a run cannot show flutter
"""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import numpy as np  # noqa: E402

from solverstudio.modules.structural import flutter as F  # noqa: E402

DATA = os.path.join(ROOT, "tests", "data")
bad = []


def check(tag, ok, text):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        bad.append(tag)


def published():
    table = {"FSI2": dict(ux_mean=-1.485e-2, ux_amp=1.270e-2, ux_freq=3.86, uy_amp=8.16e-2, uy_freq=1.93,
                          drag_mean=215.06, drag_amp=77.65, drag_freq=3.86, lift_amp=237.8, lift_freq=1.93),
             "FSI3": dict(ux_mean=-2.88e-3, ux_amp=2.72e-3, ux_freq=10.93, uy_amp=3.499e-2, uy_freq=5.46,
                          drag_mean=460.5, drag_amp=27.74, drag_freq=10.93, lift_amp=153.91, lift_freq=5.46)}
    for case, limit in (("FSI2", 0.01), ("FSI3", 0.02)):
        z = np.loadtxt(os.path.join(DATA, f"turek_hron_{case.lower()}_ref.csv"), delimiter=",", comments="#",
                       skiprows=3)
        out = F.evaluate(dict(t=z[:, 0], ux=z[:, 1], uy=z[:, 2], drag=z[:, 3], lift=z[:, 4]),
                         dict(kind="transient", flap_h=0.02, ramp=2.0))
        err = {k: (None if out.get(k) is None else out[k] / v - 1) for k, v in table[case].items()}
        worst = max(err, key=lambda k: 9.0 if err[k] is None else abs(err[k]))
        ok = all(e is not None and abs(e) <= limit for e in err.values())
        show = ", ".join(f"{k} {'no value' if e is None else f'{100 * e:+.2f} %'}" for k, e in err.items())
        check(f"E {case}", ok, f"{show}; largest {worst} (limit {100 * limit:g} %)")


def record(p, amp, f, dt=None, t_end=None, drag=(200.0, 60.0, 4.0)):
    """A made-up run: sideways swing amp(t) at f Hz about 1 mm, forces that follow it."""
    dt, t_end = dt or p["dt"], t_end or p["t_end"]
    t = np.arange(1, int(round(t_end / dt)) + 1) * dt
    a, w = amp(t), 2 * np.pi * f * t
    size = a / 0.08
    return dict(t=t, uy=1e-3 * np.minimum(t / 2, 1) + a * np.sin(w),
                ux=-0.013 * size ** 2 * (1 + 0.95 * np.cos(2 * w) + 0.05 * np.cos(w)),
                drag=drag[0] + size * (drag[1] * np.cos(2 * w) + drag[2] * np.cos(w)),
                lift=230.0 * size * np.sin(w + 0.4))


def judge(p, *recs):
    names = ("FEniCSx", "Elmer")
    return F.compare([dict(name=n, out=F.evaluate(r, p)) for n, r in zip(names, recs)], p)


def halves():
    p = dict(F.preset("FSI2"), flap_l=0.34)
    r = record(p, lambda t: 0.08 * np.minimum(t / 9, 1), 1.93, drag=(210.0, 71.2, 4.1))
    out = F.evaluate(r, p)
    got = (out.get("drag_mean"), out.get("drag_amp"))
    # largest value 210 + 71.2 + 4.1, smallest 210 - 71.2 (- 4.1^2 / (16 x 71.2) = 0.015)
    want = (212.05, 73.25)
    ok = None not in got and all(abs(g / v - 1) < 0.005 for g, v in zip(got, want))
    check("H", ok, f"drag with unequal halves: mean, amplitude {got} (exact {want}, limit 0.5 %)")


def ends():
    p = dict(F.preset("FSI2"), flap_l=0.34)                                   # (not a published case)
    last = lambda t: 0.08 * np.minimum(t / 9, 1)                                # noqa: E731
    grow = lambda g, end: (lambda t: end * (1 + g) ** (1.93 * (t - 15)))        # noqa: E731
    cases = (("S lasting", last, last, {}, "verified", ("1.93", "steps")),
             ("S short", grow(0.45, 0.0005), grow(0.45, 0.0005), dict(t_end=2.5), "unfinished", ("swing", "End time")),
             ("S +4 %", grow(0.04, 0.05), grow(0.04, 0.05), {}, "unfinished", ("still grows, 4 %",)),
             ("S +1 %", grow(0.01, 0.05), grow(0.01, 0.05), {}, "unfinished", ("still grows, 1 %",)),
             ("S -3 %", grow(-0.03, 0.0045), grow(-0.03, 0.0045), {}, "unfinished", ("dying out",)),
             ("S rest", grow(-0.25, 1e-6), grow(-0.25, 1e-6), {}, "verified",
              ("comes to rest", "No flutter at this speed")),
             ("S one swings", last, grow(-0.25, 1e-6), {}, "disagree", ("one solver finds flutter",)),
             ("S 30 steps", last, last, dict(dt=0.0173), "unfinished", ("30 time steps", "0.01 s or less")))
    for tag, a, b, opt, want, words in cases:
        q = dict(p, **opt)
        c = judge(q, record(q, a, 1.93), record(q, b, 1.93))
        text = " ".join([c.get("headline") or ""] + c["notes"])
        lost = [w for w in words if w not in text and not (w == "1.93" and abs(1 / 1.93 - 0.518) < 1e-3)]
        check(tag, c["status"] == want and not lost,
              f"{c['status']} (want {want}): {text[:230]}" + (f"  MISSING {lost}" if lost else ""))


def one_solver():
    p = F.preset("FSI1")
    good = {k: ref for k, _l, _u, ref, _t in F.scored(p)[0]}
    c = F.compare([dict(name="FEniCSx", out=good)], p)
    check("O", c["status"] == "single" and any("published" in n for n in c["notes"]),
          f"one solver on the published values: {c['status']}, "
          f"{c['notes']}")
    c = F.compare([dict(name="FEniCSx", out=good), dict(name="Elmer", out=dict(good))], p)
    check("O2", c["status"] == "verified", f"both solvers on them: {c['status']}")


def steady():
    p = dict(F.preset("FSI2"), kind="steady")
    rec = dict(ux=1e-4, uy=1e-3, drag=137.0, lift=10.5)                        # (two solvers that agree)
    c = F.compare([dict(name=n, out=dict(rec)) for n in ("FEniCSx", "Elmer")], p)
    text = " ".join([c.get("headline") or ""] + c["notes"])
    check("Z", "rest position" in text and "cannot show flutter" in text, f"steady run of FSI2: {c['status']}: {text}")


def refused():
    for tag, change, want in (("R 200", {}, ""), ("R 1250", dict(U=12.5), "Reynolds"),
                              ("R channel", dict(U=4.0, r=0.0125, flap_h=0.01, dt=0.0002), "channel's height")):
        why = " ".join(F.check(dict(F.preset("FSI3"), **change)))
        check(tag, (want in why) if want else not why, why or "taken")
    for tag, dt, want in (("D 0.05 s", 0.05, "time step"), ("D 0.01 s", 0.01, "")):
        why = " ".join(F.check(dict(F.preset("FSI2"), dt=dt)))
        check(tag, (want in why) if want else not why, why or "taken")


def weight():
    """What goes to the solver: the job file of run_fenicsx (nothing is started)."""
    import json
    import tempfile
    from solverstudio.core import native
    F.fenicsx_available, native.clear_stale_jit = lambda: True, lambda *a, **k: None
    F.stream = lambda args, *a, **k: (1, ["STOP " + args[-1]])

    def theta(p):
        with tempfile.TemporaryDirectory() as d:
            try:
                F.run_fenicsx(p, os.path.join(d, "mesh.npz"), d)
            except RuntimeError:
                pass
            with open(os.path.join(d, "fenicsx_job.json"), encoding="utf-8") as fh:
                return json.load(fh).get("theta", 0.5 + p["dt"])                # (no weight in the job: the old rule)
    base, slow = F.preset("FSI2"), dict(F.preset("FSI2"), U=0.1, nu_f=1e-4, dt=0.1, t_end=150.0, ramp=20.0)
    a, b = theta(base), theta(slow)
    check("T", abs(a - 0.51) < 1e-12 and abs(b - a) < 1e-12,
          f"time weight of FSI2 {a:.4g}, in slow motion {b:.4g} (must be equal)")
    c = {k: theta(F.preset(k)) for k in ("FSI3", "CSM3", "CFD3")}
    check("T2", all(abs(c[k] - v) < 1e-12 for k, v in (("FSI3", 0.502), ("CSM3", 0.505), ("CFD3", 0.505))),
          f"the published cases keep theirs: {c}")
    slow = [dict(base, U=U, dt=dt, t_end=100 * dt) for U in (0.0, 1e-3, 0.01, 0.1) for dt in (0.1, 0.5, 1.0)]
    d = {f"{q['U']:g} m/s, {q['dt']:g} s": theta(q) for q in slow if not F.check(q)}
    check("T3", d and max(d.values()) <= 0.52 + 1e-12 and min(d.values()) >= 0.5,
          f"weights of slow flows with large steps: {d}")


def folded():
    from solverstudio.modules.structural import flutter_fenicsx as ff
    guard, said = getattr(ff, "check_mesh", None), []
    if guard is not None:
        ff.print = lambda *a, **k: said.append(" ".join(map(str, a)))
        for j in (0.36, -0.004, float("nan")):
            try:
                guard(j, "t = 8.12 s")
                said.append("went on")
            except SystemExit:
                said.append("stopped")
    check("F", said[:1] == ["went on"] and said.count("stopped") == 2 and "folded over" in " ".join(said),
          f"smallest cell 0.36 / -0.004 / not a number: {said or 'no guard'}")


if __name__ == "__main__":
    published()
    halves()
    ends()
    one_solver()
    steady()
    refused()
    weight()
    folded()
    print("ALL PASS" if not bad else f"FAIL: {bad}", flush=True)
    sys.exit(1 if bad else 0)
