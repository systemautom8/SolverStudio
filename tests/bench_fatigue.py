"""Fatigue benchmarks: uniform axial stress (rollers as in N1), S_ut = 500 MPa steel, own S-N points (1e3, 450 MPa) and
(1e6, 250 MPa) with an endurance limit there (until 2026-12-25 the program's default line, which was too long: see
bench_fatigue_ref.py E3).
Hand calculation:  b = log10(250/450)/3 = -0.085091,  A = 450 / 1e3^b
F1 sigma = 200 MPa, R = -1: sigma_a 200 < 250 -> infinite life
F2 sigma = 350 MPa, R = -1: N = (350/A)^(1/b) = 19 168 cycles
F3 sigma = 350 MPa, R = 0 : sigma_a = sigma_m = 175, Goodman sigma_ar = 175/(1 - 175/500) = 269.23 -> N = 4.18e5
Each case runs the static solve on every static solver and the life must match the hand value within 1 %.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, stress, fatigue  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "fatigue")
POINTS = {"N1": 1e3, "S1": 450.0, "N2": 1e6, "S2": 250.0, "endurance": True, "material": "bench steel", "uts": 500.0}
MAT = materials.Material("bench steel", 7850, 200.0, 0.3, 300, 500, 0.1, 0.3, "Steel").to_dict()


def hand(sig, R):
    b = math.log10(250 / 450) / 3
    A = 450 / 1e3 ** b
    sa, sm = sig * (1 - R) / 2, sig * (1 + R) / 2
    sar = sa / (1 - sm / 500) if sm > 0 else sa
    return math.inf if sar <= 250 else (sar / A) ** (1 / b)


def main():
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0},
                          "mesh2", 2.5, 0.5, os.path.join(OUT, "bar"))
    root, tip = m.find_face([0, 0, 0]), m.find_face([0, 0, 100])
    sx, sy = m.find_face([-5, 0, 50]), m.find_face([0, -5, 50])
    curve = fatigue.study_curve(model.StructStudy(type="fatigue", material=MAT, sn_custom=dict(POINTS)))
    ok = True
    for tag, sig, R in (("F1", 200.0, -1.0), ("F2", 350.0, -1.0), ("F3", 350.0, 0.0)):
        st = model.StructStudy(type="fatigue", material=MAT, load_ratio=R, sn_custom=dict(POINTS),
                               fixtures=[model.Fixture("fix_z", [root]), model.Fixture("fix_x", [sx]),
                                         model.Fixture("fix_y", [sy])],
                               loads=[model.Load("force", [tip], sig * 100.0, [0, 0, 1])])
        Nh = hand(sig, R)
        for name in solvers.available_for(st):
            r = solvers.run(name, st, m, os.path.join(OUT, f"{tag}_{name}"))
            _, vm = stress.nodal_stress(m.nodes, m.tets, r.disp, 200000.0, 0.3)
            N, _ = fatigue.life(vm, R, curve)
            Nmin = float(N.min())
            if math.isinf(Nh):
                good = Nmin >= fatigue.INFINITE
            else:
                good = abs(Nmin - Nh) / Nh < 0.01
            ok &= good
            print(f"{tag} {name:10s} sigma_vm max {vm.max():.3f} MPa  life {Nmin:.6g} (hand "
                  f"{'infinite' if math.isinf(Nh) else f'{Nh:.6g}'})  {'PASS' if good else 'FAIL'}")
    ok &= arithmetic(curve)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


def _hist(cycles, digits=6):
    """{(range, mean): count} of a cycle list."""
    h = {}
    for rg, mn, n in cycles:
        k = (round(rg, digits), round(mn, digits))
        h[k] = h.get(k, 0.0) + n
    return h


def _fatpack_cycles(series):
    """Independent count 1: fatpack (four-point algorithm, residue closed by concatenating it with itself)."""
    import fatpack
    y = np.asarray(series, float)
    rg, mn = fatpack.find_rainflow_ranges(y, k=FP_K, return_means=True)
    return [(float(a), float(b), 1.0) for a, b in zip(rg, mn)]


FP_K = 8192          # fatpack sorts the reversals into this many load classes (values move by up to half a class)


def _pylife_cycles(series):
    """Independent count 2: pyLife three-point detector on a block rotated to its extreme: closed loops, plus the
    residue (extreme - lowest point - extreme) as half cycles."""
    import pylife.stress.rainflow as RF
    y = np.asarray(series, float)
    rec = RF.FullRecorder()
    det = RF.ThreePointDetector(recorder=rec).process(y)
    out = [(abs(b - a), 0.5 * (a + b), 1.0) for a, b in zip(rec.values_from, rec.values_to)]
    res = np.asarray(det.residuals, float)
    out += [(abs(b - a), 0.5 * (a + b), 0.5) for a, b in zip(res[:-1], res[1:]) if b != a]
    return out


def arithmetic(curve):
    """Checks that need no solve: rainflow counting, mean-stress corrections, Miner sum, factor of safety."""
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}")

    # RF1  ASTM E1049-85 (2017) Fig. 6 / Table X1: -2 1 -3 5 -1 3 -4 4 -2
    astm = [-2, 1, -3, 5, -1, 3, -4, 4, -2]
    got = {}
    for rg, mn, n in fatigue.rainflow(astm):
        got[rg] = got.get(rg, 0.0) + n
    ref = {3.0: 0.5, 4.0: 1.5, 6.0: 0.5, 8.0: 1.0, 9.0: 0.5}
    check("RF1", got == ref, f"ASTM E1049 example, counts by range {dict(sorted(got.items()))} (standard {ref})")
    # RF2  same series as a repeating block (ASTM 5.4.5): started at the peak 5 every cycle closes (hand count below)
    rep = fatigue.rainflow(astm, repeating=True)
    hr = {}
    for rg, mn, n in rep:
        hr[rg] = hr.get(rg, 0.0) + n
    # hand count of 5 -1 3 -4 4 -2 1 -3 5:  (-1,3) closes: range 4; (4,-2)... (-2,1) closes: range 3;
    # (4,-3) closes: range 7; (5,-4) closes with the final 5: range 9
    ref2 = {4.0: 1.0, 3.0: 1.0, 7.0: 1.0, 9.0: 1.0}
    check("RF2", hr == ref2 and all(n == 1.0 for _, _, n in rep),
          f"same series as a repeating block: {dict(sorted(hr.items()))} (hand count {dict(sorted(ref2.items()))})")
    # RF3  random block of 400 points on a grid: own count vs fatpack vs pyLife (ranges and means)
    rng = np.random.default_rng(7)
    ser = np.round(rng.normal(0.2, 0.5, 400), 2)
    own = _hist(fatigue.rainflow(ser, repeating=True))
    i = int(np.argmax(np.abs(ser)))
    rot = np.r_[ser[i:], ser[:i], ser[i]]
    fp_c = _fatpack_cycles(rot)
    pl = _hist(_pylife_cycles(rot))
    n_own = sum(own.values())
    d_pl = sum(abs(own.get(k, 0) - pl.get(k, 0)) for k in set(own) | set(pl))
    check("RF3", own == pl, f"random block, {n_own:g} cycles: own vs pyLife (three-point) differ in {d_pl:g} cycles "
          f"(ranges and means)")
    # fatpack moves every reversal to a class centre: compare the sorted ranges within one class width
    a = np.sort(np.repeat([k[0] for k in own], [int(round(n)) for n in own.values()]))
    bb = np.sort([c[0] for c in fp_c])
    width = (ser.max() - ser.min()) / FP_K
    same_n = len(a) == len(bb)
    dmax = float(np.max(np.abs(a - bb))) if same_n else float("nan")
    check("RF4", same_n and dmax <= 2 * width, f"random block: own {len(a)} cycles, fatpack (four-point) {len(bb)}; "
          f"largest range difference {dmax:.2e} (class width {width:.2e})")
    # damage of the block with the three counts (what matters for the life)
    D = [float(fatigue.block_damage(np.array([300.0]), fatigue.merge_cycles(c), curve)[0][0])
         for c in ([(k[0], k[1], n) for k, n in own.items()], [(k[0], k[1], n) for k, n in pl.items()], fp_c)]
    check("RF5", abs(D[0] - D[1]) <= 1e-12 * D[0] and abs(D[0] - D[2]) <= 0.01 * D[0],
          f"block damage at 300 MPa: own {D[0]:.6e}, pyLife {D[1]:.6e}, fatpack {D[2]:.6e}")

    # mean-stress corrections, sigma_max 350 MPa, R = 0 (sigma_a = sigma_m = 175), S_ut 500, S_y 300
    b = math.log10(250 / 450) / 3
    A = 450 / 1e3 ** b
    hand_sar = {"goodman": 175 / (1 - 175 / 500), "gerber": 175 / (1 - (175 / 500) ** 2),
                "soderberg": 175 / (1 - 175 / 300), "swt": math.sqrt(350 * 175), "none": 175.0}
    for i, (meth, sar_h) in enumerate(hand_sar.items(), 4):
        Nh = math.inf if sar_h <= 250 else (sar_h / A) ** (1 / b)
        N, sar = fatigue.evaluate(np.array([350.0]), curve, 0.0, None, meth)
        good = abs(sar[0] - sar_h) < 1e-9 * sar_h and ((math.isinf(Nh) and N[0] >= fatigue.INFINITE)
                                                         or (not math.isinf(Nh) and abs(N[0] - Nh) < 1e-9 * Nh))
        check(f"F{i}", good, f"{meth:9s} sigma_ar {sar[0]:.4f} MPa (hand {sar_h:.4f}), life {N[0]:.6g} "
              f"(hand {'infinite' if math.isinf(Nh) else f'{Nh:.6g}'})")
    # F9  Miner: block 0 1 0 1 0 0.8 0 0.8 0 0.8 (back to 0) at 440 MPa: 2 cycles 0..440 and 3 cycles 0..352
    hist = [0, 1, 0, 1, 0, 0.8, 0, 0.8, 0, 0.8]
    def n_of(smax):
        sar = (smax / 2) / (1 - (smax / 2) / 500)
        return math.inf if sar <= 250 else (sar / A) ** (1 / b)
    Dh = 2 / n_of(440.0) + 3 / n_of(352.0)
    N, _ = fatigue.evaluate(np.array([440.0]), curve, -1.0, hist, "goodman")
    check("F9", abs(N[0] - 1 / Dh) < 1e-9 / Dh, f"Miner sum of a two-level block: {N[0]:.6g} blocks (hand {1 / Dh:.6g})")
    # F10 same block, 250 MPa peak: both levels below the endurance limit -> infinite
    N, _ = fatigue.evaluate(np.array([250.0]), curve, -1.0, hist, "goodman")
    check("F10", N[0] >= fatigue.INFINITE, f"same block at 250 MPa: life {N[0]:.3g} (infinite expected)")
    # F11 factor of safety: scaling the stress by it must give exactly the design life (all methods, both modes)
    worst = 0.0
    for meth in fatigue.METHODS:
        for hh, design in ((None, 2e5), (hist, 3e4)):
            s = np.array([180.0, 320.0])
            fs = fatigue.safety_factor(s, 0.1, curve, design, meth) if hh is None else \
                s * 0 + fatigue.critical_stress(curve, design, 0.1, hh, meth) / s
            N, _ = fatigue.evaluate(s * fs, curve, 0.1, hh, meth)
            N2, _ = fatigue.evaluate(s * fs * 0.999, curve, 0.1, hh, meth)
            # at the critical stress the life is <= design; 0.1 % below it the life is >= design
            worst = max(worst, float(np.max(N / design - 1)), float(np.max(1 - N2 / design)))
            ok_here = np.all(N <= design * (1 + 1e-6)) and np.all(N2 >= design * (1 - 1e-6))
            if not ok_here:
                print(f"   F11 {meth} {'history' if hh else 'constant'}: N {N}, N2 {N2}, design {design}")
                worst = 1.0
    check("F11", worst < 1e-6, "factor of safety brackets the design life (5 methods x constant / history)")
    return ok


if __name__ == "__main__":
    sys.exit(main())
