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
   1.60 %, wall arrival 0.6574 / 0.6594 s (0.30 %); vs Martin & Moyce worst 3.1 % / 3.4 % (both behind, as the WSL
   pair).

More cases (argument "more"; written 2026-12-25 with their limits before the first run). Source of the measured ones:
J. C. Martin and W. J. Moyce, "Part IV. An experimental study of the collapse of liquid columns on a rigid horizontal
plane", Phil. Trans. R. Soc. A 244 (882) (1952) 312-324, tables 1, 2 and 6 (p. 316, 317, 320), read from the scan at
www.math.ntu.edu.tw/~shyue/orch08/benchmarks/lowmach/broken-dam/91519.pdf, opened 2026-12-25. a: width of the column,
n^2 a its height, Z a how far the front is from the wall behind it, H n^2 a how high the water still stands at that
wall, T = n t sqrt(g / a), tau = t sqrt(g / a). Limit for every measured time 10 %, as S2: single runs of the
experiment differ by up to 0.2 in T. The time axis is shifted to the experiment's at the first point used, as the
tables are (their clock starts with the current that melts the film holding the water, not with the water).
S2w the front of S2 at the far wall (2 dp before it, Z = 3.96) against table 2 (3.11 at 3.89, 3.33 at 4.11)
S3  square column, 1 x 1 m (n^2 = 1), tank 5 m: the front against table 1 (a = 2 1/4 in.) at 14 places from Z = 1.67 to
    4.89 and at the far wall; the two engines agree within 5 %
S4  how high the water stands at the back wall against table 6, both columns, down to H = 0.22 (11 particles deep: a
    thinner layer is not resolved, and in the experiment it is a few mm deep and slowed by the floor)
S5  particle spacing 1/10, 1/20, 1/50 and 1/100 of the column's width: the front of every one the window lets through
    must be within 10 % of table 2, both engines, and the engines within 5 % of each other - what is coarser, or fails,
    the window has to refuse
S6  a column 2 m wide and 2 m high in the middle of an 8 m tank is two columns of S2 back to back (exact: symmetry
    about its middle, the walls are smooth): the fronts to the left and to the right against table 2, 10 %, and equal
    to each other within one particle spacing
S7  the same column in tanks of 3 and 6 m: until the wall is reached the front is that of the 4 m tank within one
    spacing (exact: nothing can tell the water where the wall is before it gets there)
S8  output every 0.005 and 0.04 s: arrival at the wall within 1 % (exact: looking does not change the flow; 1 % is a
    fifth of what the verdict allows)
S9  a column at the right-hand wall is the mirror image of S1's: same front within one spacing, and a verdict (it ended
    in a division by zero until 2026-12-25)
S10 the water: at the start as much as the column drawn holds within 5 %, none lost (1 %), in every run above
    python tests/bench_sph.py [engine | compare | more]      (no argument: the two engines of the plan, S1 and S2)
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


# Martin & Moyce 1952: table 1 (n^2 = 1, a = 2 1/4 in.: T = 0.80 at Z = 1.44) and table 6 (H: tau, for n^2 = 1 and 2)
MM1_Z = np.array([1.67, 1.89, 2.11, 2.33, 2.56, 2.78, 3.00, 3.22, 3.44, 3.67, 3.89, 4.11, 4.33, 4.56, 4.78, 4.89, 5.0])
MM1_T = np.array([0.97, 1.14, 1.29, 1.45, 1.62, 1.76, 1.93, 2.07, 2.24, 2.40, 2.54, 2.71, 2.87, 3.04, 3.21, 3.29, 3.32])
MM6 = {1: ([0.89, 0.78, 0.67, 0.56, 0.44, 0.33, 0.22], [0.80, 1.29, 1.74, 2.15, 2.57, 3.08, 4.27]),
       2: ([0.94, 0.89, 0.83, 0.78, 0.72, 0.67, 0.61, 0.56, 0.50, 0.44, 0.39, 0.33, 0.28, 0.22],
           [0.56, 0.77, 0.93, 1.08, 1.28, 1.46, 1.66, 1.84, 2.00, 2.21, 2.45, 2.70, 3.06, 3.44])}


def report(name, good, text):
    print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)
    return bool(good)


def shifted(t, x, n2, where, x0, T0, a=1.0):
    """The times T = n t sqrt(g / a) at which the front x (m, growing) passes every `where`, on the axis on which it
    passes x0 at T0."""
    T = np.sqrt(n2) * t * np.sqrt(9.81 / a)
    x = np.maximum.accumulate(x) + 1e-9 * np.arange(len(x))
    return np.interp(where, x, T) - np.interp(x0, x, T) + T0


def back_wall(r, st):
    """How high the water stands at the wall behind the column (m): the highest particle within 2.5 dp of it that has
    two others within 1.5 dp, + dp / 2."""
    from scipy.spatial import cKDTree
    out = []
    for x, z in zip(r["x"], r["z"]):
        P = np.c_[x, z][np.asarray(x) < st.block_x0 + 5 * st.dx]
        near = np.array([len(q) for q in cKDTree(P).query_ball_point(P, 1.5 * st.dx)]) > 2
        s = P[near & (P[:, 0] < st.block_x0 + 2.5 * st.dx), 1]
        out.append(s.max() + st.dx / 2 if len(s) else 0.0)
    return np.array(out)


def more():
    """S3 to S10."""
    import shutil
    from solverstudio.gui.param_domains import spec
    names, good, water = core.plan(), True, []
    threads = int(os.environ.get("OMP_NUM_THREADS") or 8)

    def solve(tag, **k):
        st = core.SphStudy(**k)
        res = []
        for name in names:
            d = os.path.join(OUT, tag, name)
            shutil.rmtree(d, ignore_errors=True)                         # (a finished run would be used again)
            res.append(core.SOLVERS[name](st, d, threads=threads))
            shutil.rmtree(d, ignore_errors=True)
        got = core.compare(res, st)
        w = [q for q in got[1] if q[0] in (core.WATER, core.LOST)]
        water.append((tag, max(q[3] for q in w if q[0] == core.WATER), max(q[3] for q in w if q[0] == core.LOST)))
        return st, res, got

    def against(name, T, want, places):
        e = np.asarray(T) / np.asarray(want) - 1
        k = int(np.argmax(abs(e)))
        return report(name, abs(e[k]) < 0.10, f"worst {100 * e[k]:+.1f} % at {places[k]:g}, mean "
                                              f"{100 * e.mean():+.1f} % over {len(e)} places (limit 10 %)")

    st, res, got = solve("S3", tank_l=5.0, tank_h=2.0, block_h=1.0, tf=1.6)
    for r in res:
        x = core.front_history(r, st)
        T = shifted(np.asarray(r["t"]), x, 1, MM1_Z[:-1], 1.44, 0.80)
        good &= against(f"S3 square column, front, {r['solver']}", T, MM1_T[:-1], MM1_Z)
        T, want = shifted(np.asarray(r["t"]), x, 1, [4.96], 1.44, 0.80)[0], np.interp(4.96, MM1_Z, MM1_T)
        good &= report(f"S3 far wall, {r['solver']}", abs(T / want - 1) < 0.10,
                       f"T {T:.2f}, measured {want:.2f} ({100 * (T / want - 1):+.1f} %, limit 10 %)")
    good &= report("S3 the two engines", got[0] == "verified", f"{got[0]}, fronts {100 * got[1][0][3]:.2f} %, arrival "
                                                               f"{100 * got[1][1][3]:.2f} % apart (limit 5 %)")
    high = {1: (st, res)}
    st4 = core.SphStudy()
    fronts = {}
    for L in (4.0, 3.0, 6.0):
        fronts[L] = solve(f"S7_{L:g}", tank_l=L, tf=1.4 if L == 6 else 0.8)
        if L != 4.0:
            for r, r4 in zip(fronts[L][1], fronts[4.0][1]):
                a, b = core.front_history(r, fronts[L][0]), core.front_history(r4, st4)
                tt = np.arange(0.05, 0.8, 0.01)
                a, b = np.interp(tt, r["t"], a), np.interp(tt, r4["t"], b)
                k = (a < min(L, 4.0) - 0.04) & (b < min(L, 4.0) - 0.04)
                e = float(abs(a - b)[k].max())
                good &= report(f"S7 tank of {L:g} m, {r['solver']}", e <= st4.dx,
                               f"front within {1e3 * e:.1f} mm of that in the 4 m tank until the wall (limit "
                               f"{1e3 * st4.dx:g} mm)")
    high[2] = fronts[6.0][:2]
    for n2, (st, res) in high.items():
        H, tau = (np.array(q) for q in MM6[n2])
        for r in res:
            h = back_wall(r, st) / st.block_h
            t = shifted(np.asarray(r["t"]), -h, 1, -H, -H[0], tau[0])    # (tau has no n: as T with n^2 = 1)
            good &= against(f"S4 height at the back wall, n^2 = {n2}, {r['solver']}", t[1:], tau[1:], H[1:])
    sp = spec("sph")
    for m in (100, 50, 20, 10):
        st, res, got = solve(f"S5_{m}", dx=1.0 / m)
        e = [max(abs(shifted(np.asarray(r["t"]), core.front_history(r, st), 2, MM_Z, 1.44, 1.19) / MM_T - 1))
             for r in res]
        fine = max(e) < 0.10 and got[0] == "verified"
        let = not sp.validate(dict(sp.defaults(), dx=1.0 / m))
        good &= report(f"S5 {m} particles across the column", fine or not let,
                       f"front {100 * e[0]:.1f} / {100 * e[1]:.1f} % off the experiment (limit 10 %), engines "
                       f"{100 * got[1][0][3]:.1f} % apart (limit 5 %); the window {'allows' if let else 'refuses'} it")
    st, res, got = solve("S6", tank_l=8.0, block_x0=3.0, block_w=2.0)
    for r in res:
        both = [core.front_history(r, st, left=left) - 1.0 for left in (False, True)]       # from the middle
        for side, x in zip(("right", "left"), both):
            good &= against(f"S6 column in the middle, front to the {side}, {r['solver']}",
                            shifted(np.asarray(r["t"]), x, 2, MM_Z, 1.44, 1.19), MM_T, MM_Z)
        k = (both[0] < 3.9) & (both[1] < 3.9)
        e = float(abs(both[0] - both[1])[k].max())
        good &= report(f"S6 left against right, {r['solver']}", e <= st.dx, f"at most {1e3 * e:.1f} mm apart (limit "
                                                                            f"{1e3 * st.dx:g} mm)")
    good &= report("S6 the two engines", got[0] == "verified" and sum("Surge front" in q[0] for q in got[1]) == 2,
                   f"{got[0]}; " + "; ".join(f"{q[0].split(' at the')[0]} {100 * q[3]:.2f} %" for q in got[1][:4]))
    hits = lambda r, q: core.wall_time(np.asarray(r["t"]), core.front_history(r, q, relative=False), q)   # noqa: E731
    base = [hits(r, st4) for r in fronts[4.0][1]]
    for dt in (0.005, 0.04):
        st, res, _got = solve(f"S8_{dt:g}", out_dt=dt)
        for r, b in zip(res, base):
            w = hits(r, st)
            good &= report(f"S8 output every {dt:g} s, {r['solver']}", abs(w / b - 1) < 0.01,
                           f"at the wall after {w:.4f} s, {b:.4f} s with 0.01 s ({100 * (w / b - 1):+.2f} %, limit 1)")
    st, res, got = solve("S9", block_x0=3.0)
    for r, r4 in zip(res, fronts[4.0][1]):
        a, b = core.front_history(r, st, left=True), core.front_history(r4, st4)
        tt = np.arange(0.05, 0.8, 0.01)
        a, b = np.interp(tt, r["t"], a), np.interp(tt, r4["t"], b)
        e = float(abs(a - b)[(a < 3.96) & (b < 3.96)].max())
        good &= report(f"S9 column at the right-hand wall, {r['solver']}", e <= st.dx,
                       f"front within {1e3 * e:.1f} mm of its mirror image (limit {1e3 * st.dx:g} mm)")
    good &= report("S9 the two engines", got[0] == "verified", got[0])
    good &= report("S10 the water", max(q[1] for q in water) <= 0.05 and max(q[2] for q in water) <= 0.01,
                   "off at the start / lost: "
                   + "; ".join(f"{q[0]} {100 * q[1]:.1f} / {100 * q[2]:.1f} %" for q in water))
    print("ALL PASS" if good else "SOME FAIL")
    return 0 if good else 1


def main(only=None):
    """only: None = run the two engines of the plan; an engine name = run that engine and exit;
    'compare' = compare the cached results of the plan's two; 'more' = S3 to S10."""
    import pickle
    st = core.SphStudy()
    if only in core.SOLVERS:
        run_engine(only, st)
        return 0
    if only == "more":
        return more()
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
    for r in res:
        T = shifted(np.asarray(r["t"]), core.front_history(r, st), 2, [3.96], 1.44, 1.19)[0]
        want = np.interp(3.96, [3.89, 4.11], [3.11, 3.33])
        ok &= report(f"S2w {r['solver']}", abs(T / want - 1) < 0.10, f"front at the far wall: T {T:.2f}, measured "
                     f"{want:.2f} ({100 * (T / want - 1):+.1f} %, limit 10 %)")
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
