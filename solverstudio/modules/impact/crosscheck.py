"""Compare an OpenRadioss (ImpactStudio) run with the independent explicit solver."""
from __future__ import annotations

import numpy as np

# tolerances from tests/bench_impact.py I3 (agreement 0.45 / 1.6 / 2.6 / 3.3 %) with margin for meshes
TOL = {"impulse": 0.03, "rebound": 0.05, "peak_force": 0.08, "peeq": 0.15,
       # B5 (2026-12-14), set before the benchmarks ran: momentum as the floor impulse (3 % of the run's momentum
       # scale); energies against the run's largest total energy and the peak displacement 5 % (the rebound's
       # margin); eroded elements as a share of the mesh, 5 points absolute
       "momentum": 0.03, "ke": 0.05, "ie": 0.05, "disp": 0.05, "eroded": 0.05, "t_erode": 0.05}
# After elements were deleted, the eroded share and the peak displacement depend on which element went first - in a
# homogeneous field that is decided by round-off (tests/bench_impact_b5.py E1: both solvers delete the first burst
# at the exact failure strain, then OpenRadioss ends with 61 %, the check with 85 % of the elements deleted). Those
# two rows are then shown, not scored; the time of the first deletion and the plastic strain are scored.
AFTER_FAILURE = ("eroded", "disp")
LABELS = {"impulse": "Floor impulse (N s)", "rebound": "Rebound velocity (m/s)",
          "peak_force": "Peak floor force, window mean (N)", "peeq": "Max plastic strain",
          "ke": "Peak kinetic energy (J)", "ie": "Peak internal energy (J)", "disp": "Peak displacement (mm)",
          "eroded": "Eroded elements (share of the mesh)", "t_erode": "First element deleted at (ms)"}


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
    pk = fr.peak("peeq")[0] if len(fr) else None
    if pk is not None:
        out["peeq"] = float(pk)
    return out


def common_window(t_a, t_b):
    return max(0.002, 3 * float(np.max(np.diff(t_a))), 3 * float(np.max(np.diff(t_b))))


def radioss_eroded(workdir, job="model", total=False):
    """Elements OpenRadioss deleted (erosion, brittle failure, crushed) by its last frame (total=True: and the solid
    elements in all)."""
    # numpy only (read_legacy_vtk): this runs in the cross-check's worker thread - no VTK there (core.vtk_safe)
    from impactstudio.results import Frames, read_legacy_vtk, _SOLID_TYPES
    fr = Frames(workdir, job)
    if not len(fr):
        return (0, 0) if total else 0
    d = read_legacy_vtk(fr.files[-1])
    cd, types = d["cell_data"], d["types"]
    solids = np.isin(types, _SOLID_TYPES)
    if "PART_ID" in cd:
        solids &= np.asarray(cd["PART_ID"]) > 0
    n = int((solids & (np.asarray(cd["EROSION_STATUS"]) == 0)).sum()) if "EROSION_STATUS" in cd else 0
    return (n, int(solids.sum())) if total else n


from ...core.agree import spread as _spread  # noqa: E402

PEEQ_FLOOR = 1e-4             # plastic strain below this is none. (2026-12-21: a solver with none was left out of the
#                               table, and a yielding / not yielding pair was shown VERIFIED)


def compare(a: dict, b: dict):
    rows, worst, lone = [], 0.0, False
    scale = max(a.get("_impulse_scale", 0.0), b.get("_impulse_scale", 0.0))
    floor_hit = not (scale > 0 and max(abs(a.get("impulse", 0.0)), abs(b.get("impulse", 0.0))) < 1e-3 * scale)
    extended = any(k.startswith("mom:") or k in ("ke", "ie", "disp") for k in a)
    if not floor_hit and not extended:
        # neither body reached the floor within the run: the rows would agree trivially (found 2026-12-13)
        return "unsupported", rows
    keys = (["impulse", "rebound", "peak_force"] if floor_hit else []) + ["peeq"]
    keys += sorted(k for k in a if k.startswith("mom:")) + ["ke", "ie", "disp", "t_erode", "eroded"]
    failed = (a.get("eroded") or 0) > 0 or (b.get("eroded") or 0) > 0
    for k in keys:
        va, vb = a.get(k), b.get(k)
        if va is None or vb is None:
            if k == "peeq" and max(va or 0.0, vb or 0.0) > PEEQ_FLOOR:
                lone = True                         # plastic strain on one side only: not cross-checked
            continue
        if k == "peeq" and max(abs(va), abs(vb)) <= PEEQ_FLOOR:
            continue                                # neither yields
        base = k.split(":")[0]
        tol = TOL["momentum" if base == "mom" else base]
        ref = max(abs(va), abs(vb))
        if k == "rebound":
            # a rebound near zero (a plastic impact) judged against the impact speed, not against itself (found
            # 2026-12-13: 0.02 vs -0.03 m/s read as a 250 % difference)
            ref = max(ref, a.get("_speed", 0.0), b.get("_speed", 0.0))
        elif base == "mom":
            # a body's momentum against the run's momentum scale (a body brought to rest ends near zero)
            ref = max(ref, a.get("_mom_scale", 0.0), b.get("_mom_scale", 0.0))
        elif base in ("ke", "ie"):
            ref = max(ref, a.get("_e_scale", 0.0), b.get("_e_scale", 0.0))
        elif base == "eroded":
            ref = 1.0                               # a share: compared in absolute points
        sp = _spread([va, vb], ref) if ref else 0.0
        label = f"Momentum of {k[4:]} at the end (N s)" if base == "mom" else LABELS[k]
        if failed and base in AFTER_FAILURE:
            rows.append((label + ", after failure: not scored", va, vb, sp, None))
            continue
        worst = max(worst, sp / tol)
        rows.append((label, va, vb, sp, tol))
    if not any(r_[4] is not None for r_ in rows):   # nothing both solvers computed: not cross-checked (2026-12-13)
        return "unsupported", rows
    if lone and worst <= 1:
        return "unsupported", rows
    return ("verified" if worst <= 1 else "disagree"), rows


# ------------------------------------------------------------------ B5: loads, fixtures, contact, erosion
def _axis_mom(p, axis):
    return float(np.dot(p, axis))


def metrics_explicit_ext(r):
    """The rows of a study with fixtures, loads, several bodies or erosion (on top of the floor rows)."""
    out = {}
    if not r.get("extended"):
        return out
    mom = r["momentum"]                               # (nt, nbod, 3)
    if len(r["bodies"]) > 1:
        scale = float(np.max(np.linalg.norm(mom, axis=2).sum(axis=1)))
        axis = _main_axis(mom)
        for k, name in enumerate(r["bodies"]):
            out[f"mom:{name}"] = _axis_mom(mom[-1, k], axis)
        out["_mom_scale"] = scale
        out["_axis"] = axis
    ke, ie = np.asarray(r["ke"]), np.asarray(r["ie"])
    out["ke"], out["ie"] = float(ke.max()), float(ie.max())
    out["_e_scale"] = float(np.max(ke + ie))
    out["disp"] = float(r["disp_peak"])
    out["peeq"] = float(r["peeq_max"])
    return out


def _main_axis(mom):
    """The direction the momentum is exchanged along: the largest body momentum seen (unit vector)."""
    flat = mom.reshape(-1, 3)
    p = flat[int(np.argmax(np.linalg.norm(flat, axis=1)))]
    n = np.linalg.norm(p)
    return p / n if n > 0 else np.array([0.0, 0.0, 1.0])


def metrics_radioss_ext(workdir, r, job="model"):
    """The same rows from the OpenRadioss run: part momentum (/TH/PART), global kinetic and internal energy, the
    peak displacement of the frames (eroded elements left out, as the check), eroded share, peak plastic strain."""
    from impactstudio.results import TimeHistory, Frames
    out = {}
    if not r.get("extended"):
        return out
    th = TimeHistory.find(workdir, job)
    if len(r["bodies"]) > 1:
        comp = {c: th.part_series(c) for c in ("XMOM", "YMOM", "ZMOM")}
        axis = _main_axis(r["momentum"])
        scale = 0.0
        tot = None
        for name in r["bodies"]:
            key = name.strip()[:40].strip()
            ser = next((comp["XMOM"][k] for k in comp["XMOM"] if k.strip() == key), None)
            if ser is None:
                continue
            p = np.stack([next(comp[c][k] for k in comp[c] if k.strip() == key) for c in ("XMOM", "YMOM", "ZMOM")],
                         axis=1)
            out[f"mom:{name}"] = _axis_mom(p[-1], axis)
            tot = np.linalg.norm(p, axis=1) if tot is None else tot + np.linalg.norm(p, axis=1)
        if tot is not None:
            scale = float(tot.max())
        out["_mom_scale"] = scale
    ke, ie = th.col("KINETIC ENERGY"), th.col("INTERNAL ENERGY")
    out["ke"], out["ie"] = float(ke.max()), float(ie.max())
    out["_e_scale"] = float(np.max(ke + ie))
    fr = Frames(workdir, job)
    if len(fr):
        out["disp"] = float(fr.peak("disp")[0])
        pk = fr.peak("peeq")[0]
        if pk is not None:
            out["peeq"] = float(pk)
    return out


def radioss_first_erosion(workdir, job="model"):
    """Time (ms) of OpenRadioss's first deleted element: the parts' ERODED count of the time history (sampled at
    1/1000 of the run), else the first frame that has one."""
    from impactstudio.results import TimeHistory, Frames
    th = TimeHistory.find(workdir, job)
    if th is not None:
        ser = th.part_series("ERODED")
        if ser:
            tot = np.sum(list(ser.values()), axis=0)
            if np.any(tot > 0):
                return float(th.t[int(np.argmax(tot > 0))])
    fr = Frames(workdir, job)
    for i in range(len(fr)):
        if fr.broken(i)[0] > 0:
            return float(fr.times[i])
    return None


def evaluate(r, workdir, job="model"):
    """OpenRadioss result in workdir against the check run r -> (status, rows, info). The GUI's cross-check."""
    rows_a, rows_b = {}, {}
    info = r["info"]
    if r.get("floor", True):
        tr, _ir = radioss_history(workdir, job)
        w = common_window(r["t"], tr)
        rows_b = metrics_explicit(r, w)
        rows_a = metrics_radioss(workdir, r["mass"], float(np.dot(r["v0"], r["normal"])), job=job, window_ms=w,
                                 g_n=r.get("g_n", 0.0))
    rows_a.update(metrics_radioss_ext(workdir, r, job))
    rows_b.update(metrics_explicit_ext(r))
    # erosion (B5): until 2026-12-14 any element OpenRadioss deleted made the run "not cross-checked" (the check kept
    # every element). The check now deletes elements by the same rules (the /FAIL/JOHNSON damage of the deck, and
    # /DT/BRICK/DEL for crushed ones), so the eroded share is a compared row whenever either solver deleted any or a
    # material can fail. The peak plastic strain is then over the elements still in the mesh in both.
    n_er, n_all = radioss_eroded(workdir, job, total=True)
    n_own = int(r["eroded"][-1]) if len(r.get("eroded", [])) else 0
    if n_er or n_own or r.get("erosion_modelled"):
        rows_a["eroded"] = n_er / max(n_all, 1)
        rows_b["eroded"] = n_own / max(int(r.get("n_elements", 1)), 1)
        if n_er and n_own:
            rows_a["t_erode"] = radioss_first_erosion(workdir, job)
            rows_b["t_erode"] = float(np.nanmin(r["t_fail"]))
        if n_er and r.get("debris"):
            # failed elements carried on as particles (Sol2SPH): their mass leaves the solid parts in OpenRadioss
            # and keeps moving; the check deletes the element and leaves its mass on the nodes - not the same
            return "unsupported", [], (f"OpenRadioss turned {n_er} failed element(s) into debris particles, which "
                                       "the check solver does not model (switch Debris off to cross-check erosion)")
    status, rows = compare(rows_a, rows_b)
    if status == "unsupported" and not rows:
        info = "the body did not reach the floor within the run - nothing to compare"
    return status, rows, info
