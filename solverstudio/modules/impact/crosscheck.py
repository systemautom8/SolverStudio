"""Compare an OpenRadioss (ImpactStudio) run with the independent explicit solver."""
from __future__ import annotations

import numpy as np

# tolerances from tests/bench_impact.py I3 (agreement 0.45 / 1.6 / 2.6 / 3.3 %) with margin for meshes
TOL = {"impulse": 0.03, "rebound": 0.05, "peak_force": 0.08, "peeq": 0.15}
LABELS = {"impulse": "Floor impulse (N s)", "rebound": "Rebound velocity (m/s)",
          "peak_force": "Peak floor force, window mean (N)", "peeq": "Max plastic strain"}


def peak_force(t_ms, imp, window_ms=None):
    """Largest mean floor force over a sliding window: max (I(t + w) - I(t)) / w, from the impulse history.
    Independent of each code's output sampling (no filter): w = max(2 us, 3 x the coarser sample interval)."""
    t, i = np.asarray(t_ms, float), np.asarray(imp, float)
    w = window_ms or max(0.002, 3 * float(np.max(np.diff(t))))
    tg = np.arange(t[0], t[-1] - w, w / 20)
    if len(tg) < 2:
        return 0.0
    f = (np.interp(tg + w, t, i) - np.interp(tg, t, i)) / w * 1000.0
    return float(f.max())


def metrics_explicit(r, window_ms=None):
    v0n = float(np.dot(r["v0"], r["normal"]))
    out = {"impulse": float(r["impulse"][-1]), "rebound": float(r["v_n"][-1]),
           "peak_force": peak_force(r["t"], r["impulse"], window_ms),
           "_speed": abs(v0n), "_impulse_scale": float(r["mass"]) * abs(v0n)}       # (scales, not compared)
    if r["peeq_max"] > 0:
        out["peeq"] = r["peeq_max"]
    return out


def radioss_history(workdir, job="model"):
    from impactstudio.results import TimeHistory
    t, f, imp = TimeHistory.find(workdir, job).floor_force()
    return t, imp


def metrics_radioss(workdir, mass_kg, v0n, job="model", window_ms=None, g_n=0.0):
    """g_n: gravity along the floor normal (m/s^2) - its impulse over the run is part of the rebound speed, as in
    the check solver's v_n (found 2026-12-13: left out, ~6 % of a slow rebound)."""
    from impactstudio.results import TimeHistory, Frames
    th = TimeHistory.find(workdir, job)
    t, f, imp = th.floor_force()
    out = {"impulse": float(imp[-1]), "rebound": float(imp[-1] / mass_kg + v0n + g_n * float(t[-1]) * 1e-3),
           "peak_force": peak_force(t, imp, window_ms), "_speed": abs(v0n), "_impulse_scale": mass_kg * abs(v0n)}
    fr = Frames(workdir, job)
    pk = fr.peak("peeq")[0] if len(fr) else 0.0
    if pk and pk > 0:
        out["peeq"] = float(pk)
    return out


def common_window(t_a, t_b):
    return max(0.002, 3 * float(np.max(np.diff(t_a))), 3 * float(np.max(np.diff(t_b))))


def radioss_eroded(workdir, job="model"):
    """Elements OpenRadioss deleted (erosion, brittle failure) by its last frame - the check solver keeps every
    element, so such a run cannot be cross-checked."""
    # numpy only (read_legacy_vtk): this runs in the cross-check's worker thread - no VTK there (core.vtk_safe)
    from impactstudio.results import Frames, read_legacy_vtk, _SOLID_TYPES
    fr = Frames(workdir, job)
    if not len(fr):
        return 0
    d = read_legacy_vtk(fr.files[-1])
    cd, types = d["cell_data"], d["types"]
    solids = np.isin(types, _SOLID_TYPES)
    if "PART_ID" in cd:
        solids &= np.asarray(cd["PART_ID"]) > 0
    if "EROSION_STATUS" not in cd:
        return 0
    return int((solids & (np.asarray(cd["EROSION_STATUS"]) == 0)).sum())


def compare(a: dict, b: dict):
    rows, worst = [], 0.0
    scale = max(a.get("_impulse_scale", 0.0), b.get("_impulse_scale", 0.0))
    if scale > 0 and max(abs(a.get("impulse", 0.0)), abs(b.get("impulse", 0.0))) < 1e-3 * scale:
        # neither body reached the floor within the run: the rows would agree trivially (found 2026-12-13)
        return "unsupported", rows
    for k in ("impulse", "rebound", "peak_force", "peeq"):
        va, vb = a.get(k), b.get(k)
        if va is None or vb is None:
            continue
        ref = max(abs(va), abs(vb))
        if k == "rebound":
            # a rebound near zero (a plastic impact) judged against the impact speed, not against itself (found
            # 2026-12-13: 0.02 vs -0.03 m/s read as a 250 % difference)
            ref = max(ref, a.get("_speed", 0.0), b.get("_speed", 0.0))
        sp = abs(va - vb) / ref if ref else 0.0
        worst = max(worst, sp / TOL[k])
        rows.append((LABELS[k], va, vb, sp, TOL[k]))
    if not rows:                    # nothing both solvers computed: not cross-checked (2026-12-13)
        return "unsupported", rows
    return ("verified" if worst <= 1 else "disagree"), rows
