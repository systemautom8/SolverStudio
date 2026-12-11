"""NEC-2 (PyNEC, method of moments, thin-wire): dipole, monopole on a perfect ground plane, small loop and Yagi-Uda
- runs INSIDE WSL in the 'em' conda env.
    python nec_antenna.py job.json out.json

job: kind 'dipole' | 'monopole' | 'loop' | 'yagi', f_start / f_end (Hz), n_freq, and
  dipole:   length (m, tip to tip), radius (m)
  monopole: height (m, from the ground plane), radius (m); the ground is NEC's perfect ground (GN 1) with the base
            current interpolated to its image (GE 1), fed on the base segment (NEC-2 manual, GN / GE cards)
  loop:     diameter (m), radius (m, the wire); a regular polygon of n_sides straight wires in the x-y plane whose
            area equals the circle's (a small loop's radiation resistance goes with the area squared). feed 'uniform'
            (default): an equal in-phase source on every side, so the current is the same all round by symmetry - the
            textbook small loop; R, X are then the loop's totals (n_sides x one source's). feed 'gap': one source on
            one side (a real single-feed loop; its current is not uniform - R reads 1 + ~12.5 (C/lambda)^2 times the
            uniform-current value, measured 2026-12-10)
  yagi:     elements [[x (m), length (m)], ...] along x, wires along z, radius (m), driven (index), f0 (Hz):
            impedance over the sweep plus the gain pattern at f0 (forward = +x, backward = -x, theta 90 deg)
out: f, R, X (and for the yagi: gain_fwd_dBi, gain_back_dBi, pattern of the horizontal plane, theta = 90 deg)
"""
import json
import math
import sys

import numpy as np
from PyNEC import nec_context

job = json.load(open(sys.argv[1]))
kind = job.get("kind", "dipole")
f0, f1, n = job["f_start"], job["f_end"], int(job.get("n_freq", 101))
freqs = np.linspace(f0, f1, n)
a = job["radius"]


def odd(k):
    k = int(k)
    return k + 1 if k % 2 == 0 else k


def build(ctx):
    """Geometry + excitation; returns a description for the output."""
    g = ctx.get_geometry()
    if kind == "dipole":
        L = job["length"]
        ns = odd(job.get("segments") or max(11, int(L / (2.5 * a))))
        g.wire(1, ns, 0, 0, -L / 2, 0, 0, L / 2, a, 1.0, 1.0)
        ctx.geometry_complete(0)
        ex = (1, (ns + 1) // 2)
        info = {"segments": ns}
    elif kind == "monopole":
        h = job["height"]
        ns = int(job.get("segments") or max(6, int(h / (2.5 * a))))
        g.wire(1, ns, 0, 0, 0, 0, 0, h, a, 1.0, 1.0)
        ctx.geometry_complete(1)                     # GE 1: ground present, base current interpolated to its image
        ex = (1, 1)
        info = {"segments": ns}
    elif kind == "loop":
        D = job["diameter"]
        m = int(job.get("n_sides") or 36)
        r_v = (D / 2) * math.sqrt(math.pi / (0.5 * m * math.sin(2 * math.pi / m)))    # equal-area polygon
        pts = [(r_v * math.cos(2 * math.pi * k / m), r_v * math.sin(2 * math.pi * k / m), 0.0) for k in range(m)]
        for k in range(m):
            p, q = pts[k], pts[(k + 1) % m]
            g.wire(k + 1, 1, p[0], p[1], p[2], q[0], q[1], q[2], a, 1.0, 1.0)
        ctx.geometry_complete(0)
        ex = [(k + 1, 1) for k in range(m)] if job.get("feed", "uniform") == "uniform" else (1, 1)
        info = {"sides": m, "vertex_radius": r_v, "feed": job.get("feed", "uniform")}
    elif kind == "yagi":
        els = job["elements"]
        ns = odd(job.get("segments") or 21)
        for i, (x, L) in enumerate(els):
            g.wire(i + 1, ns, x, 0, -L / 2, x, 0, L / 2, a, 1.0, 1.0)
        ctx.geometry_complete(0)
        ex = (int(job["driven"]) + 1, (ns + 1) // 2)
        info = {"segments": ns}
    else:
        raise SystemExit(f"unknown kind {kind}")
    return ex, info


def solve(f):
    ctx = nec_context()
    ex, info = build(ctx)
    ctx.set_extended_thin_wire_kernel(True)
    if kind == "monopole":
        ctx.gn_card(1, 0, 0, 0, 0, 0, 0, 0)           # GN 1: perfectly conducting ground
    for tag, seg in (ex if isinstance(ex, list) else [ex]):
        ctx.ex_card(0, tag, seg, 0, 1.0, 0, 0, 0, 0, 0)
    ctx.fr_card(0, 1, f / 1e6, 0)
    return ctx, info


def z_in(ctx):
    """Input impedance; with a source on every side of a loop: the loop's total (the sum of the sources' own)."""
    zs = np.asarray(ctx.get_input_parameters(0).get_impedance()).ravel()
    return complex(zs.sum()) if len(zs) > 1 else complex(zs[0])


R, X = [], []
info = {}
for f in freqs:
    ctx, info = solve(f)
    ctx.xq_card(0)
    z = z_in(ctx)
    R.append(float(np.real(z)))
    X.append(float(np.imag(z)))
out = {"f": freqs.tolist(), "R": R, "X": X, **info}
if kind == "yagi":
    fd = float(job.get("f0") or 0.5 * (f0 + f1))
    ctx, _ = solve(fd)
    # horizontal plane theta = 90 deg, phi 0..360 in 1 deg steps; power gain (dBi) - forward is +x (phi = 0)
    ctx.rp_card(0, 1, 361, 0, 5, 0, 0, 90.0, 0.0, 0.0, 1.0, 0.0, 0.0)
    rp = ctx.get_radiation_pattern(0)
    gain = np.asarray(rp.get_gain(), float).ravel()
    out["pattern_phi_deg"] = list(range(361))
    out["pattern_dBi"] = gain.tolist()
    out["gain_fwd_dBi"] = float(gain[0])
    out["gain_back_dBi"] = float(gain[180])
    out["gain_max_dBi"] = float(gain.max())
    z = z_in(ctx)
    out["R_f0"], out["X_f0"], out["f0"] = float(np.real(z)), float(np.imag(z)), fd
if kind == "monopole":
    # average power gain over the upper half space: 2 for a lossless antenna over a perfect ground (NEC-2 manual)
    fd = 0.5 * (f0 + f1)
    ctx, _ = solve(fd)
    ctx.rp_card(0, 91, 73, 0, 5, 0, 1, 0.0, 0.0, 1.0, 5.0, 0.0, 0.0)
    out["average_gain"] = float(ctx.get_radiation_pattern(0).get_average_power_gain())
json.dump(out, open(sys.argv[2], "w"))
print("done", kind, info)
