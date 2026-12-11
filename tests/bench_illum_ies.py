"""Lamps from IES LM-63 photometric files (close-out B11, user 2026-12-10: "illumination ... no IES"): both light
tracers against the inverse-square law, cell by cell.

The files are written by this test (illum_ies.write), so their distributions are known exactly:
  I1 axially symmetric downlight (one horizontal angle 0): I = 100 cos(theta) cd for theta 0-90 (0 above), 1000 lm
  I2 quadrant symmetric (last horizontal angle 90): I = 100 cos(theta) (1 + 0.5 cos(2 phi)) at phi 0, 15 .. 90
  I3 no symmetry (0-360) and the lamp turned (its zero axis along +y): I = 100 cos(theta) (1 + 0.6 cos(phi))
The lamp hangs 1000 mm above a 2 x 2 m black floor, aimed straight down. The exact illuminance at a floor point is
the inverse-square law E = I(theta, phi) cos(theta) / d^2 (research_illumination.md section 5 and 8e), with I from
the lamp's sampled table (0.5 x 1 deg cells, illum_ies) scaled to the study's lumens; it is averaged over every floor
cell by Gauss points. Checked for each tracer: the flux on the floor within max(0.5 %, 4 SE), the cell-by-cell RMS of
(value - exact) / its standard error below 1.3 (pure noise = 1), and the parsed file: the table's own flux from
the candela values. Mitsuba's side is the light loop (illum_jit) - Mitsuba has no photometric emitter.
    python tests/bench_illum_ies.py [--mitsuba=gpu|cpu]
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.stdout.reconfigure(encoding="utf-8")

import illum_shapes as sh  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "bench_illum_ies")
os.makedirs(OUT, exist_ok=True)
DEVICE = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--mitsuba=")), "auto")
NPHOT = 4_000_000
H = 1000.0


def lamp_files():
    from solverstudio.modules.optics import illum_ies as ies
    v = np.arange(0.0, 180.01, 2.5)
    cth = np.where(v <= 90.0, np.cos(np.radians(v)), 0.0)
    f1 = os.path.join(OUT, "axisym.ies")
    ies.write(f1, v, [0.0], 100.0 * cth[None, :], lumens=-1)
    h2 = np.arange(0.0, 90.01, 15.0)
    f2 = os.path.join(OUT, "quadrant.ies")
    ies.write(f2, v, h2, 100.0 * cth[None, :] * (1 + 0.5 * np.cos(np.radians(2 * h2)))[:, None], lumens=1500)
    h3 = np.arange(0.0, 360.01, 15.0)
    f3 = os.path.join(OUT, "asym.ies")
    ies.write(f3, v, h3, 100.0 * cth[None, :] * (1 + 0.6 * np.cos(np.radians(h3)))[:, None], lumens=-1)
    return f1, f2, f3


def exact_cells(tg, ph, frame, lumens, pos, q=6):
    """Cell averages (lux) of I_table(theta, phi) cos(theta_floor) / d^2 over the floor cells."""
    from solverstudio.modules.optics import illum_ies as ies
    I, ce, pe = ph.table()
    scale = lumens / ph.flux()
    nad, e0, e90 = frame
    g, w = np.polynomial.legendre.leggauss(q)
    g, w = 0.5 * (g + 1), 0.5 * w
    out = np.zeros((tg.nv, tg.nu))
    for a, wa in zip(g, w):
        for b, wb in zip(g, w):
            u = (np.arange(tg.nu) + a) * tg.du
            vv = (np.arange(tg.nv) + b) * tg.dv
            U, V = np.meshgrid(u, vv)
            p = tg.o + U[..., None] * tg.eu + V[..., None] * tg.ev
            d = p - pos
            dist = np.linalg.norm(d, axis=-1)
            dh = d / dist[..., None]
            ct = dh @ nad
            th = np.degrees(np.arccos(np.clip(ct, -1, 1)))
            phi = np.degrees(np.arctan2(dh @ e90, dh @ e0)) % 360.0
            it = np.clip((th / ies.D_THETA).astype(int), 0, ies.NT - 1)
            ip = np.clip((phi / ies.D_PHI).astype(int), 0, ies.NP - 1)
            cos_floor = np.abs(dh @ tg.n)
            out += wa * wb * I[it, ip] * scale * cos_floor / dist ** 2 * 1e6
    return out


def run_case(tag, path, lumens, zero_axis, check_flux_from_file=None):
    from solverstudio.modules.optics import (illum_model as M, illum_scene as S, illum_trace as T,
                                             illum_mitsuba as MI, illum_ies as ies)
    m = sh.Model()
    sh.box(m, "Floor", (-1000, -1000, -10), (2000, 2000, 10))
    st = M.IllumStudy(name=tag)
    st.sources = [M.LightSource("Lamp", "ies", lumens, [], [0.0, 0.0, H], ies_path=path, aim=[0, 0, -1],
                                zero_axis=zero_axis)]
    st.targets = [M.Target("Floor", [m.face("Floor", "+z")])]
    st.cells = 30
    N_, Tr, F, FB, Bd, names = m.arrays()
    sc = S.build(N_, Tr, F, FB, Bd, st, names)
    tg = sc.targets[0]
    src = sc.sources[0]
    ph = src.ies
    ex = exact_cells(tg, ph, src.frame, lumens, np.array([0.0, 0.0, H]))
    exf = float(np.sum(ex * tg.cov) / 1e6)
    ok = True
    if check_flux_from_file is not None:
        good = abs(ph.flux() / check_flux_from_file - 1) < 2e-3
        ok &= good
        print(f"   {tag} table flux from the candela values {ph.flux():.3f} lm (analytic {check_flux_from_file:.3f}) "
              f"{'ok' if good else 'FAIL'}", flush=True)
    a = T.run(sc, NPHOT, seed=1, record_paths=0)
    b = MI.run(sc, NPHOT, seed=1, device=DEVICE)
    for r, nm in ((a, "ours"), (b, f"Mitsuba loop ({b.device})")):
        lim = max(0.005 * exf, 4 * r.target_se[0])
        g1 = abs(r.target_flux[0] - exf) <= lim
        z = (tg.lux(r.maps[0]) - ex) / (r.maps_se[0] / tg.cov * 1e6)
        rms = float(np.sqrt(np.nanmean(z[np.isfinite(z)] ** 2)))
        g2 = rms < 1.3
        ok &= g1 and g2
        print(f"   {tag} {nm}: flux on the floor {r.target_flux[0]:.3f} +- {r.target_se[0]:.3f} lm (exact {exf:.3f}, "
              f"{(r.target_flux[0] / exf - 1) * 100:+.3f} %); cell-by-cell RMS z {rms:.3f}  "
              f"{'ok' if g1 and g2 else 'FAIL'}", flush=True)
    status, _n, _rows = M.verdict(sc, [a, b])
    ok &= status == "verified"
    print(f"{tag} {os.path.basename(path)}: verdict {status}  {'PASS' if ok else 'FAIL'}", flush=True)
    return ok


def main():
    f1, f2, f3 = lamp_files()
    ok = True
    # analytic flux of I1 = 100 cos(theta) over the lower hemisphere: 100 * pi
    ok &= run_case("I1", f1, 1000.0, [1, 0, 0], check_flux_from_file=100.0 * math.pi)
    # I2: 100 cos(theta)(1 + 0.5 cos 2 phi) -> the cos 2phi term integrates to 0: 100 pi as well
    ok &= run_case("I2", f2, 1500.0, [1, 0, 0], check_flux_from_file=100.0 * math.pi)
    ok &= run_case("I3", f3, 800.0, [0, 1, 0], check_flux_from_file=100.0 * math.pi)
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
