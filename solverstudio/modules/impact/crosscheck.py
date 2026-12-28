"""Compare an OpenRadioss (ImpactStudio) run with the independent explicit solver."""
from __future__ import annotations

import numpy as np

# tolerances from tests/bench_impact.py I3 (agreement 0.45 / 1.6 / 2.6 / 3.3 %) with margin for meshes
TOL = {"impulse": 0.03, "rebound": 0.05, "peak_force": 0.08, "peeq": 0.15,
       # B5 (2026-12-14), set before the benchmarks ran: momentum as the floor impulse (3 % of the run's momentum
       # scale); energies against the run's largest total energy and the peak displacement 5 % (the rebound's
       # margin); eroded elements as a share of the mesh, 5 points absolute
       "momentum": 0.03, "ke": 0.05, "ie": 0.05, "disp": 0.05, "eroded": 0.05, "t_erode": 0.05,
       # 2026-12-25, set before the first run with them (until then the window showed stress, velocity, acceleration
       # and forces under a green VERIFIED that had never looked at them). Stress 10 %: both solvers use the same mesh
       # and elements, only their time steps, the damping of the wave front and the averaged pressure differ, and a
       # larger difference would change the first digit of a safety factor. Velocity 5 % as the displacement; force on a
       # body and its acceleration 8 % as the floor force
       "vm": 0.10, "vel": 0.05, "net": 0.08, "acc": 0.08}
# After elements were deleted, the eroded share and the peak displacement depend on which element went first - in a
# homogeneous field that is decided by round-off (tests/bench_impact_b5.py E1: both solvers delete the first burst
# at the exact failure strain, then OpenRadioss ends with 61 %, the check with 85 % of the elements deleted). Those
# two rows are then shown, not scored; the time of the first deletion and the plastic strain are scored. (2026-12-25:
# nor are the speed of the fragments, and the forces and accelerations of a body that is losing mass.)
AFTER_FAILURE = ("eroded", "disp", "vel", "acc", "net")
LABELS = {"impulse": "Floor impulse (N s)", "rebound": "Rebound velocity (m/s)",
          "peak_force": "Peak floor force, window mean (N)", "peeq": "Max plastic strain",
          "ke": "Peak kinetic energy (J)", "ie": "Peak internal energy (J)", "disp": "Peak displacement (mm)",
          "eroded": "Eroded elements (share of the mesh)", "t_erode": "First element deleted at (ms)",
          "vm": "Peak von Mises stress (MPa)", "vel": "Peak velocity (m/s)"}
# what the window shows and no comparison covers: values at single points follow the mesh, not the part
NEVER = "acceleration and contact force at single points, energy per mass"
# the rows that stand for what the window shows (label begins with ... -> what it is called when it was not compared)
SHOWN = (("Peak von Mises", "von Mises stress"), ("Max plastic strain", "plastic strain"),
         ("Peak displacement", "displacement"), ("Peak velocity", "velocity"),
         ("Peak acceleration of", "acceleration with the CFC 1000 filter"))


def not_compared(rows):
    """What the results window shows without a compared value behind it, in plain words. (A plastic strain or an
    acceleration that both solvers found to be nil has no row either: it is named here too, there is nothing to rely
    on.)"""
    have = [r_[0] for r_ in rows if r_[4] is not None]
    out = [name for start, name in SHOWN if not any(lab.startswith(start) for lab in have)]
    return ", ".join(out + [NEVER])


def _step(t):
    """Largest sample interval of a history; 0 for one of a single sample (np.max of an empty np.diff raised:
    review 2026-12-24)."""
    d = np.diff(np.asarray(t, float))
    return float(np.max(d)) if len(d) else 0.0


def peak_force(t_ms, imp, window_ms=None):
    """Largest mean floor force over a sliding window: max (I(t + w) - I(t)) / w, from the impulse history.
    Independent of each code's output sampling (no filter): w = max(2 us, 3 x the coarser sample interval)."""
    t, i = np.asarray(t_ms, float), np.asarray(imp, float)
    w = window_ms or max(0.002, 3 * _step(t))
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


MOMENTUM = ("X-MOMENTUM", "Y-MOMENTUM", "Z-MOMENTUM")          # of everything, in the solver's time history


def radioss_history(workdir, job="model"):
    from impactstudio.results import TimeHistory
    t, f, imp = TimeHistory.find(workdir, job).floor_force()
    return t, imp


def metrics_radioss(workdir, mass_kg, v0n, job="model", window_ms=None, g_n=0.0, fr=None, normal=None):
    """g_n: gravity along the floor normal (m/s^2) - its impulse over the run is part of the rebound speed, as in
    the check solver's v_n (found 2026-12-13: left out, ~6 % of a slow rebound). fr: the run's Frames when they are
    open already (each new one reads every frame file again). normal: the floor's normal; with it the rebound is the
    momentum of everything over its mass, as the check solver's. (2026-12-25: it was always worked out from the floor's
    impulse alone. A study with a floor and a load or a second, held body then read 1.2 against -1.9 m/s and
    DIFFERENCES for two solvers that agreed.)"""
    from impactstudio.results import TimeHistory, Frames
    th = TimeHistory.find(workdir, job)
    t, f, imp = th.floor_force()
    out = {"impulse": float(imp[-1]), "rebound": float(imp[-1] / mass_kg + v0n + g_n * float(t[-1]) * 1e-3),
           "peak_force": peak_force(t, imp, window_ms), "_speed": abs(v0n), "_impulse_scale": mass_kg * abs(v0n)}
    if normal is not None and all(c in th.header for c in MOMENTUM):
        out["rebound"] = float(np.dot([th.col(c)[-1] for c in MOMENTUM], normal)) / mass_kg
    fr = Frames(workdir, job) if fr is None else fr
    pk = fr.peak("peeq")[0] if len(fr) else None
    if pk is not None:
        out["peeq"] = float(pk)
    return out


def common_window(t_a, t_b):
    return max(0.002, 3 * _step(t_a), 3 * _step(t_b))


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
    extended = a.get("_acts", any(k.startswith("mom:") or k in ("ke", "ie", "disp") for k in a))
    if not floor_hit and not extended:
        # neither body reached the floor within the run: the rows would agree trivially (found 2026-12-13)
        return "unsupported", rows
    keys = (["impulse", "rebound", "peak_force"] if floor_hit else []) + ["vm", "peeq"]
    keys += sorted(k for k in a if k.startswith("net:")) + sorted(k for k in a if k.startswith("acc:"))
    keys += sorted(k for k in a if k.startswith("mom:")) + ["ke", "ie", "disp", "vel", "t_erode", "eroded"]
    failed = (a.get("eroded") or 0) > 0 or (b.get("eroded") or 0) > 0
    for k in keys:
        va, vb = a.get(k), b.get(k)
        if va is None or vb is None:
            if k == "peeq" and max(va or 0.0, vb or 0.0) > PEEQ_FLOOR:
                lone = True                         # plastic strain on one side only: not cross-checked
            continue
        if k == "peeq" and max(abs(va), abs(vb)) <= PEEQ_FLOOR:
            continue                                # neither yields
        if k == "vm" and max(abs(va), abs(vb)) <= a.get("_vm_floor", 0.0):
            continue                                # a part that only flies: no stress, only round-off
        base = k.split(":")[0]
        if base in ("net", "acc") and max(abs(va), abs(vb)) <= a.get("_least_" + base, 0.0):
            continue                                # nothing pushes this body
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
        if base == "eroded" and (va > 0) != (vb > 0):
            # it breaks in one solver and holds in the other: never under a green banner (2026-12-25: the share was only
            # shown after a failure, and with one side at zero there is no first deletion to compare either)
            rows.append(("Elements deleted in one solver only (share of the mesh)", va, vb, 1.0, tol))
            worst = max(worst, 1.0 / tol)
            continue
        label = (f"Momentum of {k[4:]} at the end (N s)" if base == "mom" else
                 f"Peak force on {k[4:]}, all forces together (N)" if base == "net" else
                 f"Peak acceleration of {k[4:]}, CFC 1000 (g)" if base == "acc" else LABELS[k])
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


def _by_name(series, name):
    """The time history's column of a body: its name as the deck writes it (40 characters)."""
    key = name.strip()[:40].strip()
    return next((v for k, v in series.items() if k.strip() == key), None)


def metrics_shown(r, th, fr, window_ms):
    """(OpenRadioss's, the check's) values of what the results window shows and no other row covers: the largest von
    Mises stress and velocity of the saved frames, and for every body the largest force that acts on it and its
    acceleration filtered with CFC 1000, from the momentum histories (2026-12-25)."""
    from impactstudio.results import resample_uniform, cfc_filter, cfc_known, window_peak, cfc_tag, G
    a, b = {}, {}
    if fr is not None and len(fr):
        for key, plot in (("vm", "vm"), ("vel", "vel")):
            v = fr.peak(plot)[0]
            if np.isfinite(v):
                a[key] = float(v)
    if r.get("vm_max") is not None:
        b["vm"] = float(r["vm_max"])
    if r.get("vel_peak") is not None:
        b["vel"] = float(r["vel_peak"])
    a["_vm_floor"] = b["_vm_floor"] = float(r.get("vm_floor", 0.0))
    if th is None:
        return a, b
    peaks, acc, unknown = th.body_peaks(window_ms), th.body_acceleration(1000), th.cfc_open(1000)
    t = np.asarray(r["t"], float)
    for k, name in enumerate(r["bodies"]):
        pk, ac = _by_name(peaks, name), _by_name(acc, name)
        p, m = np.asarray(r["momentum"])[:, k], float(r["body_mass"][k])
        # (one body on a floor and nothing else: the floor force is this force, and has its row)
        if pk is not None and (len(r["bodies"]) > 1 or r.get("_acts", True) or not r.get("floor", True)):
            a[f"net:{name}"], b[f"net:{name}"] = pk[0], window_peak(t, p, window_ms)[0]
        if ac is not None and len(t) > 5 and _by_name({n: True for n in unknown}, name) is None:
            tu, comps = resample_uniform(t, list(p.T))
            dt = tu[1] - tu[0]
            if "unfiltered" in cfc_tag(tu, 1000, short=True) or "unfiltered" in cfc_tag(ac[0], 1000, short=True):
                continue                            # sampled too coarsely for the filter: the window says so
            raw = [np.gradient(c / m, dt) / G for c in comps]
            if not cfc_known(raw, dt * 1e-3, 1000):
                continue                            # (the run ends too early for the filter: the window leaves it out)
            g_ = np.array([cfc_filter(c, dt * 1e-3, 1000) for c in raw])
            a[f"acc:{name}"] = float(np.max(ac[1]))
            b[f"acc:{name}"] = float(np.max(np.linalg.norm(g_, axis=0)))
    big = max([v for q, v in list(a.items()) + list(b.items()) if q.startswith("net:")], default=0.0)
    for d_ in (a, b):
        d_["_least_net"], d_["_least_acc"] = 1e-3 * big, 0.1        # N; g - a tenth of the part's own weight
    return a, b


def metrics_radioss_ext(workdir, r, job="model", fr=None):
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
    fr = Frames(workdir, job) if fr is None else fr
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
    """OpenRadioss result in workdir against the check run r -> (status, rows, info). The GUI's cross-check. info: one
    line on the check run, then one line for each thing the reader must know beside the table (see _notes)."""
    from impactstudio.results import TimeHistory, Frames
    rows_a, rows_b = {}, {}
    info = r["info"]
    th, fr = TimeHistory.find(workdir, job), Frames(workdir, job)
    w = common_window(r["t"], th.t) if th is not None else None
    if r.get("floor", True):
        rows_b = metrics_explicit(r, w)
        rows_a = metrics_radioss(workdir, r["mass"], float(np.dot(r["v0"], r["normal"])), job=job, window_ms=w,
                                 g_n=r.get("g_n", 0.0), fr=fr, normal=r["normal"])
    # every row for every study (2026-12-25: a part dropped on the floor was compared by its floor force, rebound and
    # plastic strain only). _acts: something besides the floor acts, so that the rows mean something without a touch
    acts = bool(r.get("extended"))
    r = dict(r, extended=True, _acts=acts)
    rows_a.update(metrics_radioss_ext(workdir, r, job, fr=fr))
    rows_b.update(metrics_explicit_ext(r))
    more_a, more_b = metrics_shown(r, th, fr, w)
    rows_a.update(more_a, _acts=acts)
    rows_b.update(more_b, _acts=acts)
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
            # and keeps moving; the check deletes the element and leaves its mass on the nodes - not the same. Up to the
            # first failure the two are the same model: whether and when it breaks is compared (2026-12-25)
            only = [{k: v for k, v in q.items() if k in ("t_erode", "eroded", "_acts")} for q in (rows_a, rows_b)]
            status, rows = compare(*only)
            text = (f"{n_er} element(s) broke off and fly on as debris particles, which the check solver does not "
                    "have: nothing after the first failure is cross-checked. For a check of the whole run switch "
                    "'Broken-off material carries on as debris particles' off and run again.")
            return (status, rows, info + "\n" + text) if status == "disagree" else ("unsupported", rows, text)
    status, rows = compare(rows_a, rows_b)
    if status == "unsupported" and not rows:
        return status, rows, "the body did not reach the floor within the run - nothing to compare"
    return status, rows, "\n".join([info] + _notes(r, th, rows))


def _notes(r, th, rows=()):
    """What a reader of the table must know and the numbers do not say, one plain sentence each."""
    out = []
    off = [q[0] for q in rows if q[4] is not None and q[3] > q[4]]
    if off and all(q.startswith(("Peak von Mises", "Peak velocity")) for q in off):
        # (two bars that meet, 2026-12-25: exact 673 MPa everywhere; OpenRadioss 1,402 MPa in one element at the
        # contact, 657 MPa in the rest - forces, momentum and energies within 2 %)
        out.append("Only the largest value at a single point differs; the forces, momentum, energies and displacement "
                   "agree. Such a peak often sits in the first layer of elements at a contact or an edge and depends "
                   "on the mesh: look where it sits and compare a finer mesh before you use it.")
    add = th.added_mass(r["mass"]) if th is not None else None
    if add is not None and add > 1e-3:
        out.append(f"OpenRadioss ran with {add * 100:.2g} % added mass (mass scaling), the check solver with the true "
                   "mass" + (": its forces and impulses are too high by about as much." if add > 0.01 else "."))
    frames, step = float(r.get("vm_max") or 0.0), float(r.get("vm_step") or 0.0)
    if step > 1.05 * frames and step > float(r.get("vm_floor", 0.0)):
        out.append(f"Between two saved frames the stress was higher than any frame shows: {step:.4g} MPa at "
                   f"{r['t_vm_step']:.4g} ms (check solver, every time step) against {frames:.4g} MPa. Save more "
                   "result frames.")
    if r.get("n_self"):
        out.append("A body touched itself: both solvers pushed its faces apart.")
    if r.get("hq"):
        out.append("OpenRadioss used the high-accuracy elements of the Mesh panel, the check solver has only the "
                   "standard ones, which are stiffer in bending: a difference in a bent part can come from that.")
    e, scale = np.asarray(r.get("energy_balance", [0.0])), float(np.max(np.asarray(r["ke"]) + np.asarray(r["ie"])))
    if scale > 0 and float(np.max(np.abs(e))) > 0.05 * scale:
        out.append(f"The check solver lost track of {float(np.max(np.abs(e))) / scale * 100:.2g} % of the energy: do "
                   "not rely on it here.")
    return out
