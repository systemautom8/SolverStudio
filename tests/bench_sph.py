"""SPH benchmarks: 2-D collapse of a water column 1 m wide x 2 m high (n^2 = 2) in a 4 m tank, dp = 0.02 m.

The two engines the program uses on this PC (sph/core.plan): without WSL SPlisHSPlasH (DFSPH, Windows solver pack) and
SolverStudio SPH (own WCSPH); with WSL and no Windows solver pack DualSPHysics and PySPH.
S1 the two engines: surge-front positions agree within 5 % up to the far wall; wall-arrival time within 5 %.
S2 both vs Martin & Moyce (1952), Table 2 (n^2 = 2, a = 2 1/4 in., mean column), Z = z/a vs T = n t sqrt(g/a)
   with the paper's normalisation (T shifted so that T = 1.19 at Z = 1.44). Read from the scanned table:
      Z  1.67 1.89 2.11 2.33 2.56 2.78 3.00 3.22 3.44 3.67
      T  1.43 1.63 1.83 1.98 2.20 2.32 2.51 2.65 2.83 2.97
   Tolerance 10 % on T (the individual a = 2 1/4 in. runs in the table spread by up to ~0.2 in T). Result 2026-12-06
   (DualSPHysics + PySPH): both engines 1-4 % BEHIND the experiment; engines agree 1.2 % (front) / 0.11 % (wall
   arrival). PySPH's block generator includes both edges (5151 particles) vs DualSPHysics 5000 - same spacing.
   Without WSL (2026-12-11, SOLVERSTUDIO_NO_WSL=1, SPlisHSPlasH 3.0.0 DFSPH + SolverStudio SPH): fronts agree within
   1.60 %, wall arrival 0.6574 / 0.6594 s (0.30 %); vs Martin & Moyce worst 3.1 % / 3.4 % (both behind, as the WSL pair).
    python tests/bench_sph.py [engine | compare]      (no argument: the two engines of the plan)
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.modules.sph import core  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "sph")
MM_Z = np.array([1.67, 1.89, 2.11, 2.33, 2.56, 2.78, 3.00, 3.22, 3.44, 3.67])
MM_T = np.array([1.43, 1.63, 1.83, 1.98, 2.20, 2.32, 2.51, 2.65, 2.83, 2.97])


def run_engine(name, st, threads=8):
    import pickle
    cache = os.path.join(OUT, f"{name}_result.pkl")
    if os.path.exists(cache):
        os.remove(cache)                    # never compare against a result from an older run
    r = core.SOLVERS[name](st, os.path.join(OUT, name), threads=threads)
    with open(os.path.join(OUT, f"{name}_result.pkl"), "wb") as fh:
        pickle.dump(r, fh)
    print(f"{r['solver']}: {len(r['t'])} frames, {len(r['x'][0])} fluid particles, {r['seconds']:.0f} s")
    return r


def main(only=None):
    """only: None = run the two engines of the plan; an engine name = run that engine and exit;
    'compare' = compare the cached results of the plan's two."""
    import pickle
    st = core.SphStudy()
    if only in core.SOLVERS:
        run_engine(only, st)
        return 0
    res = []
    names = core.plan()
    print("engines:", ", ".join(names) or "none", "(WSL hidden)" if os.environ.get("SOLVERSTUDIO_NO_WSL") else "")
    for name in names:
        cache = os.path.join(OUT, f"{name}_result.pkl")
        if only == "compare" and os.path.exists(cache):
            with open(cache, "rb") as fh:
                r = pickle.load(fh)
            print(f"{r['solver']}: cached, {len(r['t'])} frames, {r['seconds']:.0f} s")
        else:
            r = run_engine(name, st)
        res.append(r)
    status, rows, hist = core.compare(res, st)
    ok = status == "verified"
    for lab, a, b, sp, tol in rows:
        print(f"S1 {lab}: {a:.4f} vs {b:.4f}  diff {sp * 100:.2f} % (tol {tol * 100:g} %)")
    print(f"S1 {status}  {'PASS' if ok else 'FAIL'}")
    n, a = np.sqrt(2.0), 1.0
    for name, (t, fr) in hist.items():
        Z = fr / a                           # z measured from the back wall (Z = 1 at release)
        T = n * t * np.sqrt(9.81 / a)
        mono = np.maximum.accumulate(Z)
        T144 = np.interp(1.44, mono, T)
        Tn = T - T144 + 1.19
        Ts = np.interp(MM_Z, mono, Tn)
        err = np.abs(Ts - MM_T) / MM_T
        good = err.max() < 0.10
        ok &= good
        print(f"S2 {name:24s} T at Z=1.67..3.67: " + " ".join(f"{x:.2f}" for x in Ts) +
              f"  (exp " + " ".join(f"{x:.2f}" for x in MM_T) + f")  worst {err.max() * 100:.1f} %  "
              f"{'PASS' if good else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1] if len(sys.argv) > 1 else None))
