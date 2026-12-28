"""B14 benchmark: flutter - transient fluid-structure interaction of an elastic flap behind a cylinder (Turek & Hron),
on two independent solvers: FEniCSx (monolithic ALE, Windows solver pack) and Elmer (partitioned: FlowSolve +
ElasticSolve + MeshSolve). Published values and tolerances: docs/research_flutter.md sections 3 and 4 (tolerances
fixed 2026-12-14 before any solver run; pinned below and compared with the module's table, never widened).

P0  the evaluation (flutter.periodic: max / min of the last full swing of the flap, frequency from the mean crossings)
    applied to the authors' own reference histories (tests/data/turek_hron_fsi*_ref.csv) reproduces their table: uy
    amplitude, lift amplitude and the frequencies within 0.5 %, drag mean within 1 %; drag amplitude and ux within 1 %
    (FSI2) and 2 % (FSI3): that much they vary in the files themselves from swing to swing (0.9 % and 1.5 %). These
    three were added 2026-12-25: half a swing had been taken for a period, which gave drag amplitudes 5 and 6 % low
CSM1 the structure alone under gravity (steady): ux(A), uy(A) within 3 % on each solver
CFD1 the fluid alone, flap rigid (steady, Re 20): drag 3 %, lift 5 % on each solver
FSI1 steady coupled (Re 20): ux(A) 5 %, uy(A) 3 %, drag 3 %, lift 5 % on each solver
FSI2 periodic (Re 100, rho_s / rho_f = 10): uy(A) amplitude 5 %, frequency 3 %, ux(A) mean and amplitude 10 %,
     drag mean 5 %, drag amplitude 15 %, lift amplitude 10 % on each solver  (LONG: hours, see --help)
FSI3 periodic (Re 200, rho_s / rho_f = 1): uy amplitude 5 %, frequency 3 %, ux mean / amplitude 15 %, drag mean 5 %,
     drag amplitude 20 %, lift amplitude 10 %  (LONG)
CSM3 the flap alone swinging under gravity (dt 0.005, 10 s): uy mean / amplitude 3 %, ux mean / amplitude 5 %,
     frequency 2 % (tolerances fixed 2026-12-14 before its first run; by name)
CFD3 the flow around the rigid flap, Re 200 (dt 0.005, 8 s): drag mean 5 %, drag amplitude 30 %, lift amplitude 10 %,
     frequency 3 % (fixed before its first run; by name)
Every case also reports whether the two solvers agree within the same tolerances (the study's VERIFIED rule; a run over
time must also end in a lasting swing: its last five swings equal within 2 %).

    python tests/bench_flutter.py                    P0 CSM1 CFD1 FSI1, both solvers, mesh level 2 (run_all)
    python tests/bench_flutter.py FSI2               the periodic case on both solvers (long; levels / steps below)
    python tests/bench_flutter.py FSI2 --quick       development setting: mesh level 1, dt 0.02, 4 s - NOT scored
    python tests/bench_flutter.py FSI1 --levels=1,2,3   mesh study (each level on each solver)
  options: --level=N  --dt=X  --t-end=X  --solvers=fenicsx,elmer  --out=DIR (run folders; default tests/_out/flutter)
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

from solverstudio.modules.structural import flutter as F  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
# the tolerances as fixed before the first run (research file section 4) - the module's table must equal this
PINNED = {
    "CSM1": {"ux": (-7.18767e-3, 0.03), "uy": (-66.1023e-3, 0.03)},
    "CFD1": {"drag": (14.2929, 0.03), "lift": (1.11905, 0.05)},
    "FSI1": {"ux": (2.270493e-05, 0.05), "uy": (8.208773e-04, 0.03), "drag": (14.29426, 0.03),
             "lift": (0.7637460, 0.05)},
    "FSI2": {"uy_amp": (8.16e-2, 0.05), "uy_freq": (1.93, 0.03), "ux_mean": (-1.485e-2, 0.10),
             "ux_amp": (1.270e-2, 0.10), "drag_mean": (215.06, 0.05), "drag_amp": (77.65, 0.15),
             "lift_amp": (237.8, 0.10)},
    "CSM3": {"uy_mean": (-63.607e-3, 0.03), "uy_amp": (65.160e-3, 0.03), "ux_mean": (-14.305e-3, 0.05),
             "ux_amp": (14.305e-3, 0.05), "uy_freq": (1.0995, 0.02)},
    "CFD3": {"drag_mean": (439.45, 0.05), "drag_amp": (5.6183, 0.30), "lift_amp": (437.81, 0.10),
             "lift_freq": (4.3956, 0.03)},
    "FSI3": {"uy_amp": (3.499e-2, 0.05), "uy_freq": (5.46, 0.03), "ux_mean": (-2.88e-3, 0.15),
             "ux_amp": (2.72e-3, 0.15), "drag_mean": (460.5, 0.05), "drag_amp": (27.74, 0.20),
             "lift_amp": (153.91, 0.10)},
}
ok = True


def check(name, good, text=""):
    global ok
    ok &= bool(good)
    print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)


def pinned_ok():
    """The module's scored table equals the pinned one (reference values and tolerances)."""
    for case, rows in PINNED.items():
        mod = {k: (ref, tol) for k, _l, _u, ref, tol in F.SCORED[case]}
        if mod != rows:
            return False, case
    return True, ""


def p0():
    """The evaluation reproduces the authors' table from their own histories."""
    table = {"fsi2": dict(uy_amp=8.16e-2, lift_amp=237.8, uy_freq=1.93, lift_freq=1.93, drag_freq=3.86, drag_mean=215.06,
                          drag_amp=77.65, ux_mean=-1.485e-2, ux_amp=1.270e-2),
             "fsi3": dict(uy_amp=3.499e-2, lift_amp=153.91, uy_freq=5.46, lift_freq=5.46, drag_freq=10.93,
                          drag_mean=460.5, drag_amp=27.74, ux_mean=-2.88e-3, ux_amp=2.72e-3)}
    tol = dict(uy_amp=0.005, lift_amp=0.005, uy_freq=0.005, lift_freq=0.005, drag_freq=0.005, drag_mean=0.01)
    for case, ref in table.items():
        z = np.loadtxt(os.path.join(HERE, "data", f"turek_hron_{case}_ref.csv"), delimiter=",", comments="#",
                       skiprows=3)
        res = dict(t=z[:, 0], ux=z[:, 1], uy=z[:, 2], drag=z[:, 3], lift=z[:, 4])
        out = F.evaluate(res, dict(kind="transient"))
        for k, v in ref.items():
            got, lim = out.get(k), tol.get(k, 0.01 if case == "fsi2" else 0.02)
            good = got is not None and abs(got - v) <= lim * abs(v)
            check(f"P0 {case.upper()} {k}", good, f"{got if got is None else f'{got:.6g}'} vs table {v:g} "
                                                    f"(within {lim * 100:g} %)")


def run_case(case, solvers, level, dt=None, t_end=None, quick=False, outdir=None):
    p = F.preset(case)
    if dt:
        p["dt"] = float(dt)
    if t_end:
        p["t_end"] = float(t_end)
    if quick and p["kind"] == "transient":
        # (as large a step as the study takes: 25 in one swing of the cylinder's wake)
        most = 2 * F.shedding_time(p) / F.STEPS_PER_SWING if p["U"] > 0 else 0.02
        level, p["dt"], p["t_end"] = 1, min(max(p["dt"], 0.02), most), min(p["t_end"], 4.0)
    wd = os.path.join(outdir or os.path.join(HERE, "_out", "flutter"), f"{case}_L{level}" +
                      (f"_dt{p['dt']:g}" if p["kind"] == "transient" else "") + ("_quick" if quick else ""))
    print(f"\n== {case}: mesh level {level}" + (f", dt {p['dt']:g} s, to {p['t_end']:g} s" if p["kind"] == "transient"
                                                 else " (steady)") + f"  ->  {wd}", flush=True)
    t0 = time.time()
    res = F.solve(p, wd, solvers=solvers, level=level, log=lambda s: print("   " + s, flush=True))
    print(f"   wall time {time.time() - t0:.0f} s", flush=True)
    rows = {k: (ref, tol) for k, _l, _u, ref, tol in F.SCORED[case]}
    for r in res["results"]:                       # each solver's history, for comparisons across separate runs
        raw = r.get("raw") or {}
        if "error" not in r and raw.get("t") is not None:
            keys = [k for k in ("t", "ux", "uy", "drag", "lift") if raw.get(k) is not None]
            np.savetxt(os.path.join(wd, f"{r.get('key', r['name']).lower()}_series.csv"),
                       np.column_stack([np.asarray(raw[k], float) for k in keys]), delimiter=",",
                       header=",".join(keys), comments="", fmt="%.10g")
    for r in res["results"]:
        if "error" in r:
            check(f"{case} {r['name']} ran", False, r["error"][-400:])
            continue
        info = r.get("info", {})
        print(f"   {r['name']}: {info.get('summary', '')}", flush=True)
        for k, (ref, tol) in rows.items():
            v = r["out"].get(k)
            if quick:
                print(f"   {case} {r['name']} {k}: {v} (reference {ref:g}; quick setting - not scored)", flush=True)
                continue
            good = v is not None and abs(v - ref) <= tol * abs(ref)
            check(f"{case} {r['name']} {k}", good,
                  f"{'-' if v is None else f'{v:.6g}'} vs {ref:g} ({'-' if v is None else f'{(v - ref) / ref * 100:+.2f}'} %, "
                  f"tolerance {tol * 100:g} %)")
    good = [r for r in res["results"] if "error" not in r]
    if len(good) >= 2:
        a, b = good[0], good[1]
        worst = 0.0
        for k, (ref, tol) in rows.items():
            va, vb = a["out"].get(k), b["out"].get(k)
            if va is None or vb is None:
                worst = float("inf")
                continue
            worst = max(worst, abs(va - vb) / abs(ref) / tol)
        if worst == float("inf"):
            print(f"   {case}: {a['name']} vs {b['name']}: no periodic state in every scored output - the study "
                  f"compares the end states instead (verdict below)", flush=True)
        else:
            print(f"   {case}: {a['name']} vs {b['name']}: largest difference / tolerance {worst:.3g} -> "
                  f"{'agree' if worst <= 1 else 'differ'}", flush=True)
    print(f"   {case} study verdict: {res['status'].upper()}" + (f" - {res['headline']}" if res.get("headline") else ""),
          flush=True)
    return res


def main(argv):
    opts = {a.split("=", 1)[0]: (a.split("=", 1)[1] if "=" in a else "1") for a in argv if a.startswith("--")}
    cases = [a.upper() for a in argv if not a.startswith("--")]
    solvers = opts.get("--solvers", "fenicsx,elmer").split(",")
    level = int(opts.get("--level", 2))
    quick = "--quick" in opts
    good, which = pinned_ok()
    check("tolerances as fixed before the first run", good, "module table = pinned table" if good else
          f"the module's {which} table differs from the pinned one")
    if not cases:
        p0()
        cases = ["CSM1", "CFD1", "FSI1"]
    for case in cases:
        if case == "P0":
            p0()
            continue
        levels = [int(x) for x in opts["--levels"].split(",")] if "--levels" in opts else [level]
        for lev in levels:
            run_case(case, solvers, lev, dt=opts.get("--dt"), t_end=opts.get("--t-end"), quick=quick,
                     outdir=opts.get("--out"))
    print("\nALL PASS" if ok else "\nSOME FAILED", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
