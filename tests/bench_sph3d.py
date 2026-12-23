"""Benchmarks of the 3-D free-surface study on CAD (solverstudio/modules/sph3d): DualSPHysics 6.0 (GPU, unofficial build)
and SPlisHSPlasH 3.0 on the same CAD model.

F1 floating box (exact): a 100 mm cube of density 500 kg/m3 in a 300 x 300 mm tank of water 150 mm deep. In equilibrium it floats
   with a draft (depth of its bottom below the water surface) of 500 / 1000 x 100 = 50 mm (Archimedes). The surface is
   measured around the box (the top fluid particle of each column 60-140 mm from the box centre, + dp / 2), so each
   engine's own water volume does not matter. Scored on the mean of the last second.
   Run at 2 dp and dp: within 0.5 dp at dp, or the error shrinks and the draft extrapolated to dp -> 0 is within 5 %.
F2 piston wavemaker (moving body, exact linear theory): a paddle moved x = S/2 sin(2 pi t / T) at one end of a
   narrow flume (2.5 m long, 100 mm wide, water 200 mm deep) makes waves of height H = S x 2 (cosh 2kh - 1) /
   (sinh 2kh + 2kh) (Biesel transfer function, Dean & Dalrymple 1991, Water Wave Mechanics for Engineers and Scientists,
   eq. 6.20), k from the dispersion relation w^2 = g k tanh kh. Measured 600 mm from the paddle over t = 2-3 s:
   the wave train is established there, and nothing reflected by the far wall can be back before 3.03 s (no wave is
   faster than sqrt(g h)). Until 2026-12-22 it was measured to 4.5 s; the saved SPlisHSPlasH run shows the waves at
   the far wall from 2.3 s and the height at the gauge growing from 36.5 to 42.4 mm in the last window. SPH damps a wave only a few particles high: run at dp and
   dp/2, the error must shrink and the height extrapolated to dp -> 0 (Richardson, first order) must be within 5 % of
   Biesel. Over 2-3 s, 2026-12-22 (from the windows of the 4.5 s runs): DualSPHysics 30.1 mm at 10 mm, 35.6 mm at 5 mm
   -> 41.1 mm (+1.2 %); SPlisHSPlasH 31.5 and 36.5 mm -> 41.5 mm (+2.2 %).
   Each engine must also follow the paddle motion it was given to 0.1 dp (solverstudio/modules/sph3d/compare.py).
F3 graphics card (DualSPHysics GPU against its own processor build): the same F1 case to 1 s; the box height must agree
   to 0.5 dp, and the speed-up is reported.
F4 dam break (experiment): a water column a = 250 mm long, 2a high (n^2 = 2), 150 mm wide collapses along a 1.25 m
   tank. The surge front Z = z/a against T = n t sqrt(g/a) is compared with Martin & Moyce (1952) Table 2 with the
   paper's normalisation and the 10 % band on T of tests/bench_sph.py (the same table, read there from the scan).
   python tests/bench_sph3d.py [F1] [F2] [F3] [F4] [--dp=mm] [--t=s] [--engines=dsph,splish]
"""
import math
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.sph3d import dsph, splish  # noqa: E402
from solverstudio.modules.sph3d.model import Sph3dStudy  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "sph3d")
BAD = []


def report(tag, ok, text):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)


def tank(L=400.0, H=400.0, t=50.0, water=200.0, extra=()):
    """A tank of five wall bodies, a water body, and any extra parts (box dicts)."""
    parts = [{"kind": "box", "p0": [-t, -t, -t], "size": [L + 2 * t, L + 2 * t, t], "name": "Floor"},
             {"kind": "box", "p0": [-t, -t, 0], "size": [t, L + 2 * t, H], "name": "Wall x0"},
             {"kind": "box", "p0": [L, -t, 0], "size": [t, L + 2 * t, H], "name": "Wall x1"},
             {"kind": "box", "p0": [0, -t, 0], "size": [L, t, H], "name": "Wall y0"},
             {"kind": "box", "p0": [0, L, 0], "size": [L, t, H], "name": "Wall y1"},
             {"kind": "box", "p0": [0, 0, 0], "size": [L, L, water], "name": "Water"}] + list(extra)
    return {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": False, "dims": {"parts": parts}}


def surface(F, c, dp, r0=60.0, r1=160.0):
    """Water surface height (mm) around (x, y) = c: the top particle of each dp column with r0 < max(|dx|, |dy|) < r1,
    + dp / 2 (a particle stands for the cube of water around it), averaged."""
    F = np.asarray(F, float)
    r = np.maximum(np.abs(F[:, 0] - c[0]), np.abs(F[:, 1] - c[1]))
    s = F[(r > r0) & (r < r1)]
    key = np.floor(s[:, 0] / dp).astype(np.int64) * 100000 + np.floor(s[:, 1] / dp).astype(np.int64)
    o = np.lexsort((s[:, 2], key))
    last = np.r_[key[o][1:] != key[o][:-1], True]
    return float(s[o][last, 2].mean()) + dp / 2


def f1(dp, t_end, engines):
    a, rho, L, h = 100.0, 500.0, 300.0, 150.0          # (Archimedes does not depend on the tank: kept small)
    geo = tank(L=L, water=h, extra=[{"kind": "box", "p0": [L / 2 - a / 2, L / 2 - a / 2, h - 20], "size": [a, a, a],
                                     "name": "Box"}])
    tess = mesher.run_mesher(geo, "tess", 5.0, 0.3, os.path.join(OUT, "F1", "tess"))
    names = dict(zip(tess.bodies, tess.body_names))
    st = Sph3dStudy(name="F1", dp=dp, t_end=t_end, out_dt=0.02)
    box = None
    for b, n in names.items():
        role = "fluid" if n.startswith("Water") else "floating" if n.startswith("Box") else "wall"
        st.bodies[str(b)] = {"role": role, "density": rho}
        box = b if role == "floating" else box
    sub = a * a * a * rho / 1000.0                       # mm3 of water the box displaces
    runs = {"dsph": dsph.run, "splish": splish.run}
    centre0 = np.array([L / 2, L / 2, h - 20 + a / 2])
    exact = a * rho / 1000.0
    got = {}

    def draft_at(e, d):
        st.dp = d
        r = runs[e](st, tess, os.path.join(OUT, "F1", f"{e}_{d:g}"), log=None)
        R, tr = r["poses"][box]
        t = np.asarray(r["t"])
        dr = []
        for k in np.nonzero(t > t[-1] - 1.0)[0]:
            c = R[k] @ centre0 + tr[k]
            dr.append(surface(r["fluid"][k] * 1e3, c[:2], d, r1=L / 2 - d) - (c[2] - a / 2))
        dr = np.array(dr)
        print(f"  F1 {r['engine']}, dp {d:g} mm: draft over the last second {dr.mean():.2f} mm (swing {np.ptp(dr):.2f}), "
              f"{dr.mean() - exact:+.2f} mm = {(dr.mean() - exact) / d:+.2f} dp; {r['n_fluid']:,} water particles, "
              f"{r['device']}", flush=True)
        return float(dr.mean()), r

    # Both engines hold the water off every surface by a fraction of the spacing (DualSPHysics' DBC wall about half a
    # spacing; SPlisHSPlasH's volume maps reach about 0.7 spacings past the surface), so the box rides high by an
    # error proportional to dp. An engine passes when its draft at dp is within 0.5 dp of Archimedes, or - the error
    # being first order - when the error shrinks from 2 dp to dp and the draft extrapolated to dp -> 0 is within 5 %.
    for e in engines:
        t0 = time.time()
        try:
            (dc, _r), (df, r) = draft_at(e, 2 * dp), draft_at(e, dp)
        except Exception as ex:  # noqa: BLE001
            report(f"F1 {e}", False, f"failed: {ex}")
            continue
        ef, ec, ext = df - exact, dc - exact, 2 * df - dc
        direct = abs(ef) <= 0.5 * dp
        byext = abs(ef) < abs(ec) and abs(ext - exact) <= 0.05 * exact
        got[e] = (df, ext, direct)
        report(f"F1 {r['engine']}", direct or byext,
               f"draft {df:.2f} mm at dp {dp:g} ({ef:+.2f} mm = {ef / dp:+.2f} dp), {dc:.2f} mm at dp {2 * dp:g} "
               f"({ec / (2 * dp):+.2f} dp); exact {exact:.2f} mm; "
               + ("within 0.5 dp at the finer spacing" if direct else
                  f"extrapolated to dp -> 0 {ext:.2f} mm, {100 * (ext / exact - 1):+.1f} % (band 5 %)")
               + f"; {r['n_fluid']:,} water particles, {r['device']}, {time.time() - t0:.0f} s")
    if len(got) == 2:
        d = abs(got["dsph"][0] - got["splish"][0])
        report("F1 engines side by side", True, f"drafts at dp {dp:g}: {got['dsph'][0]:.2f} / {got['splish'][0]:.2f} mm, "
               f"{d:.2f} mm = {d / dp:.2f} dp apart (the study's tolerance for a floating body is 1.5 dp) - reported, "
               "not judged: F1 judges each engine against Archimedes")


def biesel(S, T, h, g=9.81):
    """Wave height (same units as S) made by a piston paddle of stroke S, period T (s), depth h (m)."""
    w = 2 * math.pi / T
    k = w * w / g
    for _ in range(200):                                   # w^2 = g k tanh(k h), Newton
        f = g * k * math.tanh(k * h) - w * w
        df = g * math.tanh(k * h) + g * k * h / math.cosh(k * h) ** 2
        k -= f / df
    return S * 2 * (math.cosh(2 * k * h) - 1) / (math.sinh(2 * k * h) + 2 * k * h), 2 * math.pi / k


def f2(dp, engines, t_end=3.1):
    from solverstudio.modules.sph3d import compare
    Lx, W, h, t = 2500.0, 100.0, 200.0, 50.0
    amp, T = 20.0, 1.0                                     # stroke S = 40 mm
    parts = [{"kind": "box", "p0": [-t, -t, -t], "size": [Lx + 2 * t, W + 2 * t, t], "name": "Floor"},
             {"kind": "box", "p0": [-t, -t, 0], "size": [t, W + 2 * t, 400], "name": "Wall x0"},
             {"kind": "box", "p0": [Lx, -t, 0], "size": [t, W + 2 * t, 400], "name": "Wall x1"},
             {"kind": "box", "p0": [0, -t, 0], "size": [Lx, t, 400], "name": "Wall y0"},
             {"kind": "box", "p0": [0, W, 0], "size": [Lx, t, 400], "name": "Wall y1"},
             {"kind": "box", "p0": [30, 0, 0], "size": [50, W, 400], "name": "Paddle"},
             {"kind": "box", "p0": [80, 0, 0], "size": [Lx - 80, W, h], "name": "Water"}]
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": False, "dims": {"parts": parts}}
    tess = mesher.run_mesher(geo, "tess", 10.0, 0.3, os.path.join(OUT, "F2", "tess"))
    st = Sph3dStudy(name="F2", dp=dp, t_end=t_end, out_dt=0.02)
    for b, n in zip(tess.bodies, tess.body_names):
        if n.startswith("Paddle"):
            st.bodies[str(b)] = {"role": "moving", "motion": "oscillate", "amplitude": amp, "frequency": 1.0 / T,
                                 "direction": [1, 0, 0]}
        else:
            st.bodies[str(b)] = {"role": "fluid" if n.startswith("Water") else "wall"}
    H0, L = biesel(2 * amp, T, h / 1000.0)
    xg = 80.0 + 600.0
    t_back = ((xg - 80.0) + 2 * (Lx - xg)) / 1000.0 / math.sqrt(9.81 * h / 1000.0)
    runs = {"dsph": dsph.run, "splish": splish.run}

    def height(e, d):
        st.dp = d
        t0 = time.time()
        r = runs[e](st, tess, os.path.join(OUT, "F2", f"{e}_{d:g}"), log=None)
        tt = np.asarray(r["t"])
        eta = []
        for F in r["fluid"]:
            F = np.asarray(F, float) * 1e3
            s_ = F[np.abs(F[:, 0] - xg) < d, 2]
            eta.append(s_.max() + d / 2 if len(s_) else np.nan)
        eta = np.asarray(eta)
        Hs = []
        # One-period windows from t = 2 s (the wave train is established at the gauge: its front, at the group
        # velocity, arrives at 0.65 s) that end before anything reflected by the far wall can be back at the gauge:
        # no wave in water of depth h is faster than sqrt(g h), so nothing returns before t_back = 3.03 s. (Until
        # 2026-12-22 the windows ran to 4.5 s: the height grew from the third window on, on both engines.)
        for t0w in (2.0, 2.5, 3.0, 3.5):
            if t0w + T > t_back:
                continue
            m = (tt >= t0w) & (tt < t0w + T)
            if m.sum() >= 0.8 * T / st.out_dt:
                Hs.append(np.nanmax(eta[m]) - np.nanmin(eta[m]))
        Hs = [x for x in Hs if np.isfinite(x)]
        H = float(np.mean(Hs)) if Hs else float("nan")
        mot = compare.motion_error(st, tess, r)
        print(f"  F2 {r['engine']}, dp {d:g} mm: wave height {H:.2f} mm (windows {', '.join(f'{x:.1f}' for x in Hs)}), "
              f"{100 * (H / H0 - 1):+.1f} % from Biesel; paddle off its motion by {mot:.3g} mm at most; "
              f"{r['n_fluid']:,} particles, {r['device']}, {time.time() - t0:.0f} s", flush=True)
        return H, mot, r["engine"]

    for e in engines:
        try:
            (Hc, mc, name), (Hf, mf, _n) = height(e, dp), height(e, dp / 2)
        except Exception as ex:  # noqa: BLE001
            report(f"F2 {e}", False, f"failed: {ex}")
            continue
        ext = 2 * Hf - Hc                                   # Richardson, first order (the error halves with dp)
        ec, ef, ee = Hc / H0 - 1, Hf / H0 - 1, ext / H0 - 1
        report(f"F2 {name}", abs(ef) < abs(ec) and abs(ee) <= 0.05 and mc <= 0.1 * dp and mf <= 0.05 * dp,
               f"wave height {Hc:.2f} mm at dp {dp:g} ({100 * ec:+.1f} %), {Hf:.2f} mm at dp {dp / 2:g} "
               f"({100 * ef:+.1f} %): extrapolated to dp -> 0 {ext:.2f} mm, {100 * ee:+.1f} % from Biesel {H0:.2f} mm "
               f"(band 5 %; wavelength {L:.3f} m); paddle on its motion to {max(mc, mf):.3g} mm")

def f3(dp):
    if not dsph.has_gpu():
        report("F3", True, "no NVIDIA graphics card: the processor build is the only one (skipped)")
        return
    a, rho = 100.0, 500.0
    geo = tank(extra=[{"kind": "box", "p0": [150, 150, 180], "size": [a, a, a], "name": "Box"}])
    tess = mesher.run_mesher(geo, "tess", 5.0, 0.3, os.path.join(OUT, "F3", "tess"))
    st = Sph3dStudy(name="F3", dp=dp, t_end=1.0, out_dt=0.02)
    box = None
    for b, n in zip(tess.bodies, tess.body_names):
        role = "fluid" if n.startswith("Water") else "floating" if n.startswith("Box") else "wall"
        st.bodies[str(b)] = {"role": role, "density": rho}
        box = b if role == "floating" else box
    out = {}
    for gpu in (True, False):
        r = dsph.run(st, tess, os.path.join(OUT, "F3", "gpu" if gpu else "cpu"), log=None, gpu=gpu)
        R, tr = r["poses"][box]
        out[gpu] = (float(np.mean([(R[k] @ np.array([200.0, 200.0, 230.0]) + tr[k])[2] for k in
                                   range(len(r["t"])) if r["t"][k] >= 0.5])), r["seconds"], r["device"])
    d = abs(out[True][0] - out[False][0])
    report("F3 graphics card", d <= 0.5 * dp,
           f"box centre height over 0.5-1 s: {out[True][0]:.2f} mm on {out[True][2]} in {out[True][1]:.0f} s, "
           f"{out[False][0]:.2f} mm on {out[False][2]} in {out[False][1]:.0f} s: {d:.2f} mm apart (band 0.5 dp), "
           f"{out[False][1] / max(out[True][1], 1e-9):.1f} x faster on the graphics card")


def front3(F, dp):
    """Surge-front x (mm): the farthest particle with >= 2 neighbours within 1.5 dp (as the 2-D study's front)."""
    from scipy.spatial import cKDTree
    F = np.asarray(F, float)
    cnt = np.array([len(c) for c in cKDTree(F).query_ball_point(F, 1.5 * dp)]) - 1
    ok = cnt >= 2
    return float(F[ok, 0].max()) if ok.any() else float("nan")


def f4(dp, engines):
    from bench_sph import MM_T, MM_Z
    a, n2, W, Lx, t = 250.0, 2.0, 150.0, 1250.0, 50.0
    parts = [{"kind": "box", "p0": [-t, -t, -t], "size": [Lx + 2 * t, W + 2 * t, t], "name": "Floor"},
             {"kind": "box", "p0": [-t, -t, 0], "size": [t, W + 2 * t, 600], "name": "Wall x0"},
             {"kind": "box", "p0": [Lx, -t, 0], "size": [t, W + 2 * t, 600], "name": "Wall x1"},
             {"kind": "box", "p0": [0, -t, 0], "size": [Lx, t, 600], "name": "Wall y0"},
             {"kind": "box", "p0": [0, W, 0], "size": [Lx, t, 600], "name": "Wall y1"},
             {"kind": "box", "p0": [0, 0, 0], "size": [a, W, n2 * a], "name": "Water"}]
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": False, "dims": {"parts": parts}}
    tess = mesher.run_mesher(geo, "tess", 10.0, 0.3, os.path.join(OUT, "F4", "tess"))
    st = Sph3dStudy(name="F4", dp=dp, t_end=0.45, out_dt=0.005)
    for b, nm in zip(tess.bodies, tess.body_names):
        st.bodies[str(b)] = {"role": "fluid" if nm.startswith("Water") else "wall"}
    runs = {"dsph": dsph.run, "splish": splish.run}
    n, g = math.sqrt(n2), 9.81
    got = {}
    for e in engines:
        t0 = time.time()
        try:
            r = runs[e](st, tess, os.path.join(OUT, "F4", e), log=None)
        except Exception as ex:  # noqa: BLE001
            report(f"F4 {e}", False, f"failed: {ex}")
            continue
        tt = np.asarray(r["t"])
        fr = np.array([front3(np.asarray(F) * 1e3, dp) for F in r["fluid"]])
        Z = (fr - fr[0] + a) / a                              # (the start layouts differ by up to a spacing)
        mono = np.maximum.accumulate(Z)
        T = n * tt * math.sqrt(g / (a / 1000.0))
        keep = np.r_[True, np.diff(mono) > 0]
        Tz = np.interp(MM_Z, mono[keep], T[keep], right=np.nan)
        Tn = Tz - np.interp(1.44, mono[keep], T[keep]) + 1.19
        dev = (Tn - MM_T) / MM_T
        got[e] = Tn
        report(f"F4 {r['engine']}", np.all(np.isfinite(dev)) and np.nanmax(np.abs(dev)) <= 0.10,
               f"front vs Martin & Moyce at Z = 1.67-3.67: worst {100 * dev[np.nanargmax(np.abs(dev))]:+.1f} % in T "
               f"(band 10 %; mean {100 * np.nanmean(dev):+.1f} %); {r['n_fluid']:,} particles, {r['device']}, "
               f"{time.time() - t0:.0f} s")
    if len(got) == 2:
        d = np.nanmax(np.abs(got["dsph"] - got["splish"]) / MM_T)
        report("F4 engines agree on the front", d <= 0.05, f"largest difference {100 * d:.1f} % of T (band 5 %, as "
               f"the 2-D study's S1)")


if __name__ == "__main__":
    a = sys.argv[1:]
    opt = {k[2:]: v for k, _, v in (x.partition("=") for x in a if x.startswith("--"))}
    dp = float(opt["dp"]) if "dp" in opt else None        # default: F1 5 mm (its box needs it), the others 10 mm
    t_end = float(opt.get("t", 3.0))
    engines = opt.get("engines", "dsph,splish").split(",")
    which = [x for x in a if not x.startswith("--")] or ["F1", "F2", "F3", "F4"]
    if "F1" in which:
        f1(dp or 5.0, t_end, engines)
    if "F2" in which:
        f2(dp or 10.0, engines)
    if "F3" in which:
        f3(dp or 10.0)
    if "F4" in which:
        f4(dp or 10.0, engines)
    print("ALL PASS" if not BAD else f"SOME FAIL: {BAD}")
    sys.exit(1 if BAD else 0)
