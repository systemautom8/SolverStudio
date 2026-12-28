"""Two-way (steady) fluid-structure coupling: a Flow study and a static structural study that share a wall.

The flow pushes on the structure (wall pressure -> pressure-field load, structural/pfield.py); the structure's
deflection moves the flow's wall; the flow is meshed and solved again on the moved wall; and so on until the wall
stops moving (partitioned, "staggered" coupling with under-relaxation):

    wall displacement d = 0
    repeat:  flow on the wall moved by d  ->  wall pressure p
             structure under p            ->  displacement u of the wetted faces
             change = max |u - d|;  d = d + relax (u - d)
    until change < tol x max |u|   (or the iteration limit)

Wall nodes of the flow model are matched to the wetted faces of the structure by position (the two models must be
in the same place and units); flow walls that have no structure next to them (farther than `match_mm`) stay rigid,
and the displacement is faded out linearly over that distance so the moved wall stays closed.
The wall pressure is sampled at the DEFORMED position of the structure's nodes.

What it is and is not: steady state only (no added-mass effects, no flutter, no vibration); small-strain linear
structure; fluids of constant density (a gas study is refused: its pressures are absolute and this loop was never
tested with one). The density is the Flow study's own (until 2026-12-25 it was the panel's, 998 kg/m^3 at first).
The flow on the final deformed wall is cross-checked by SU2: SU2 meshes the CAD shape as usual, its mesh is then moved
onto the deformed wall with the same displacement field OpenFOAM's surface got (su2.morph, harmonic extension inside),
and the goals of the two flow solvers are compared (cross_check()). The final structural solve is cross-checked on
every structural solver as usual.
Benchmark: tests/bench_fsi.py (flow through an elastic tube: analytic pressure drop of Poiseuille flow in a tube
whose radius grows with the local pressure).
"""
from __future__ import annotations

import copy
import os

import numpy as np


def settings(study) -> dict | None:
    f = getattr(study, "fsi", None) or {}
    if not f or not f.get("flow_project"):
        return None
    out = dict(flow_project=str(f["flow_project"]), iterations=int(f.get("iterations", 8) or 8),
               relax=float(f.get("relax", 0.7) or 0.7), tol=float(f.get("tol", 0.01) or 0.01),
               match_mm=float(f.get("match_mm", 0) or 0))
    if not os.path.isfile(out["flow_project"]):
        raise ValueError(f"Two-way coupling: the Flow study file was not found: {out['flow_project']}")
    from flowstudio import model as fmodel
    try:
        fst = fmodel.Study.load(out["flow_project"])
    except Exception as e:  # noqa: BLE001 - whatever is wrong with the file: said by name, before the run
        raise ValueError(f"Two-way coupling: {os.path.basename(out['flow_project'])} is not a Flow study file "
                         f"({e}).") from None
    if fst.gas.enabled:
        raise ValueError(NO_GAS)
    if not (1 <= out["iterations"] <= 40) or not (0.05 <= out["relax"] <= 1.0) or not (1e-5 <= out["tol"] <= 0.5):
        raise ValueError("Two-way coupling: use 1-40 iterations, a relaxation factor between 0.05 and 1 and a "
                         "tolerance between 0.001 % and 50 %.")
    h = f.get("history") or []
    if h:
        try:
            h = [(float(t), float(x)) for t, x in h]
        except (TypeError, ValueError):
            raise ValueError("Coupling over time: every line of the history needs a time (s) and an inlet factor.") \
                from None
        if len(h) < 2 or any(b[0] <= a[0] for a, b in zip(h, h[1:])) or any(x < 0 for _t, x in h):
            raise ValueError("Coupling over time: give at least two points with increasing times and inlet factors "
                             "of zero or more.")
        if len(h) > 30:
            raise ValueError("Coupling over time: at most 30 time points (each one is a full coupled solution).")
        out["history"] = h
    return out


# ------------------------------------------------------------------------------ coupling over time (quasi-steady)
# The inlet flow follows a history of factors f(t) (every inlet value x f). At every time point the coupled steady
# state is solved, starting from the wall position of the previous point. That is the right answer only when every
# process inside is fast compared with the history: the flow's viscous diffusion time (radius^2 / kinematic viscosity
# - its square root ratio to the period is the Womersley number), its transit time (length / mean speed), and the
# structure's own vibration period (first natural frequency of the dry wall; the fluid's added mass makes the real
# one lower, hence the margin). quasi_steady_check() refuses the run unless the shortest time step of the history is
# at least QS_MARGIN x the longest of those times. Not covered: inertia-driven effects (Womersley profiles, pressure
# waves along the tube, wall vibration, flutter) - those need a time-accurate flow and structural dynamics.
QS_MARGIN = 10.0


def scaled_flow(fst, factor):
    """Copy of the flow study with every inlet value multiplied by factor."""
    f2 = copy.deepcopy(fst)
    for b in f2.boundaries:
        if b.kind.startswith("inlet") and b.kind != "inlet_total":
            b.value = b.value * factor
    return f2


def quasi_steady_check(study, mesh, workdir, solver, plan, fluid, history):
    """dict(ok, dt_min, tau_visc, tau_transit, f1, text) for the history against the flow plan and the structure."""
    from . import solvers
    from .model import StructStudy
    dt = min(b[0] - a[0] for a, b in zip(history, history[1:]))
    R = 0.5 * float(plan.get("D_in_m") or plan.get("lref_m") or 0.0)
    # The slowest layer of the liquid is the one with the lowest viscosity: where it depends on the shear rate, the
    # lowest between the middle of the passage and its wall, at any flow of the history. (Until 2026-12-25 the number
    # `viscosity` was taken, which such a liquid does not use: a paste passed with any time step.)
    fac = [x for _t, x in history if x > 0] or [1.0]
    rate = max(abs(float(plan.get("U", 0.0))), 1e-12) / max(R, 1e-12)
    rates = rate * np.geomspace(0.01 * min(fac), 10.0 * max(fac), 40)
    nu = min(float(fluid.apparent_viscosity(g)) for g in rates) / float(fluid.density)
    tau_v = R * R / nu if nu > 0 else 0.0
    lo, hi = plan["bbox"]
    Lf = float(np.max(np.asarray(hi) - np.asarray(lo))) * 1e-3
    U = max(abs(float(plan.get("U", 0.0))) * max(x for _t, x in history), 1e-12)
    tau_a = Lf / U
    fs = StructStudy(name="f1", type="frequency", material=study.material, fixtures=study.fixtures, n_modes=1,
                     quadratic=study.quadratic, ortho=study.ortho)
    r = solvers.run(solver, fs, mesh, os.path.join(workdir, "dry_frequency"))
    f1 = float(r.freqs[0]) if r.freqs else 0.0
    need = QS_MARGIN * max(tau_v, tau_a, 1.0 / f1 if f1 > 0 else np.inf)
    ok = dt >= need
    text = (f"quasi-steady check: shortest time step {dt:.4g} s; flow diffusion time {tau_v:.3g} s, transit time "
            f"{tau_a:.3g} s, wall's first natural period {1.0 / f1 if f1 > 0 else float('inf'):.3g} s (dry, "
            f"{f1:.4g} Hz) -> the steps must be at least {need:.3g} s ({QS_MARGIN:g} x the longest)")
    return dict(ok=ok, dt_min=dt, tau_visc=tau_v, tau_transit=tau_a, f1=f1, need=need, text=text)


def couple_series(study, mesh, workdir, solver, log=None, run_flow=None):
    """Coupling over time: one coupled steady state per point of study.fsi["history"] (quasi-steady, see above).
    Returns dict(points [dict(t, factor, converged, iterations, max_disp, goals)], check, last (couple() result of
    the last point), text)."""
    from flowstudio import model as fmodel
    from flowstudio import pipeline, case
    s = settings(study)
    if s is None or not s.get("history"):
        raise ValueError("Coupling over time needs a history of inlet factors.")
    say = log or (lambda t: None)
    fst = fmodel.Study.load(s["flow_project"])
    sdir = os.path.join(workdir, "plan")
    surf = pipeline.surface(fst, sdir, None)
    pl = case.plan(scaled_flow(fst, 1.0), surf)
    chk = quasi_steady_check(study, mesh, workdir, solver, pl, fst.fluid_obj(), s["history"])
    say(chk["text"])
    if not chk["ok"]:
        raise ValueError("Coupling over time: the history changes too fast for a quasi-steady coupling - "
                         + chk["text"] + ". Use longer time steps, or treat it as a transient problem (not built in).")
    pts, d0, last = [], None, None
    for i, (t, fac) in enumerate(s["history"]):
        say(f"Time {t:g} s: inlet x {fac:g}")
        c = couple(study, mesh, os.path.join(workdir, f"t{i:02d}"), solver, log=log, run_flow=run_flow,
                   flow_scale=fac, d0=d0)
        d0 = c["disp"]
        last = c
        h = c["history"]
        pts.append(dict(t=t, factor=fac, converged=c["converged"], unsettled=c["unsettled"], iterations=len(h),
                        max_disp=h[-1]["max_disp"],
                        goals=h[-1]["goals"], pfield=c["pfield"]))
    text = (f"Coupling over time (quasi-steady): {len(pts)} time points, "
            f"{sum(p['converged'] for p in pts)} converged; " + chk["text"] + ".")
    return dict(points=pts, check=chk, last=last, text=text)


def wall_faces(flow_study, surf):
    """Faces of the flow model that are walls (not listed in a boundary condition)."""
    used = {int(f) for b in flow_study.boundaries for f in b.faces}
    return [int(f) for f in surf.faces if int(f) not in used]


def make_deform(flow_study, Xw, d, match_mm):
    """callable(surf) -> displacement of the flow surface nodes from the structure's wetted nodes Xw (n, 3) with
    displacement d (n, 3): nearest three wetted nodes, inverse-distance weighted; zero beyond match_mm."""
    from scipy.spatial import cKDTree
    tree = cKDTree(Xw)

    def at(X):
        """Displacement (n, 3) of wall points X (mm)."""
        X = np.asarray(X, float)
        if not len(X):
            return np.zeros((0, 3))
        k = min(3, len(Xw))
        dist, idx = tree.query(X, k=k)
        dist, idx = dist.reshape(len(X), k), idx.reshape(len(X), k)
        w = 1.0 / np.maximum(dist, 1e-9) ** 2
        val = np.einsum("nk,nkc->nc", w, d[idx]) / w.sum(axis=1)[:, None]
        fade = np.clip(1.0 - dist[:, 0] / match_mm, 0.0, 1.0) if match_mm > 0 else 1.0
        # full displacement within half the matching distance, fading to zero at match_mm
        fade = np.clip(2.0 * fade, 0.0, 1.0)
        return val * (fade[:, None] if np.ndim(fade) else fade)

    def deform(surf):
        out = np.zeros_like(np.asarray(surf.nodes, float))
        walls = wall_faces(flow_study, surf)
        ids = np.unique(surf.tris[np.isin(surf.tri_face, walls)])
        if len(ids):
            out[ids] = at(np.asarray(surf.nodes, float)[ids])
        return out
    deform.at = at
    return deform


def couple(study, mesh, workdir, solver, log=None, run_flow=None, flow_scale=1.0, d0=None) -> dict:
    """Run the coupling loop for a static study with a pressure-field load and study.fsi settings.
    Returns dict(history [dict(iteration, max_disp, change, goals)], converged, flow_dir, pfield (nodal MPa of the
    last flow), disp (wetted-node displacement used for the last flow), result (StructResult of the last
    structural solve), solver, settings, text).
    run_flow(flow_study, flow_dir, deform) -> (plan, Results): replaceable for tests; default = OpenFOAM pipeline."""
    from flowstudio import model as fmodel
    from . import pfield, solvers
    from .common import face_node_ids
    s = settings(study)
    if s is None:
        raise ValueError("Two-way coupling is not switched on.")
    say = log or (lambda t: None)
    wet = [f for l in study.loads if l.kind == "pressure_field" for f in l.faces]
    scale = next(l.value for l in study.loads if l.kind == "pressure_field")
    if not wet:
        raise ValueError("Two-way coupling needs the wetted faces (Flow Pressure).")
    if abs(scale - 1.0) > 1e-9:
        raise ValueError(SCALE_ONE)
    ids = face_node_ids(mesh, wet)
    Xw = np.asarray(mesh.nodes, float)[ids]
    fst = fmodel.Study.load(s["flow_project"])
    if flow_scale != 1.0:
        fst = scaled_flow(fst, flow_scale)
    rho = float(fst.fluid_obj().density)        # of the flow that is solved here: its result holds p / rho
    ext = Xw.max(0) - Xw.min(0)
    match = s["match_mm"] or 0.05 * float(np.linalg.norm(ext))
    if run_flow is None:
        def run_flow(fs, fdir, deform):
            from flowstudio import pipeline, results
            pl, res, _job = pipeline.run_blocking(fs, fdir, log=lambda t: None, deform=deform)
            if not res.get("ok"):
                raise RuntimeError("The flow run of the coupling failed: " + str(res.get("msg")))
            return pl, results.Results(fdir, fs)
    d = np.zeros((len(ids), 3)) if d0 is None else np.asarray(d0, float).copy()
    d_flow = d.copy()
    hist, converged, r, p_nodes, pl, fres = [], False, None, None, None, None
    flow_dir = os.path.join(workdir, "flow")
    for k in range(1, s["iterations"] + 1):
        say(f"Coupling iteration {k}: flow on the wall moved by up to {np.abs(d).max():.4g} mm ...")
        d_flow = d.copy()
        pl, fres = run_flow(copy.deepcopy(fst), flow_dir, make_deform(fst, Xw, d, match) if k > 1 or np.abs(d).max() > 0 else None)
        goals = {n: float(v) for n, v, _u in fres.goal_table(pl)}
        # (the part's place is checked on the wall as drawn; later the flow's wall follows the part)
        p = pfield.sample_flow_pressure(flow_dir, Xw + d, rho, 0.0, check=k == 1 and d0 is None)
        p_nodes = np.zeros(len(mesh.nodes))
        p_nodes[ids] = p
        st = copy.deepcopy(study)
        st.pfield_src = {}
        st.pfield = [float(v) for v in p_nodes]
        st.fsi = {}
        say(f"  wall pressure {p.min() * 1e6:.4g} .. {p.max() * 1e6:.4g} Pa; structure with {solver} ...")
        r = solvers.run(solver, st, mesh, os.path.join(workdir, "structure"))
        u = np.asarray(r.disp, float)[ids] * 1.0
        change = float(np.abs(u - d).max())
        umax = float(np.abs(u).max())
        d = d + s["relax"] * (u - d)
        hist.append(dict(iteration=k, max_disp=umax, change=change, goals=goals))
        say(f"  wall displacement up to {umax:.5g} mm, changed by {change:.3g} mm")
        if k > 1 and change <= s["tol"] * max(umax, 1e-30):
            converged = True
            break
    text = (f"Two-way coupling: {'converged' if converged else 'NOT converged'} after {len(hist)} flow + structure "
            f"iterations (last change of the wall displacement {hist[-1]['change']:.3g} mm, "
            f"{hist[-1]['change'] / max(hist[-1]['max_disp'], 1e-30) * 100:.2g} % of {hist[-1]['max_disp']:.4g} mm). "
            "The flow on the deformed wall is then solved again by SU2 on its own mesh, moved onto the same wall, "
            "for the cross-check.")
    return dict(history=hist, converged=converged, unsettled=str(getattr(fres, "unsettled", "") or ""),
                flow_dir=flow_dir, pfield=p_nodes, disp=d, result=r, solver=solver, settings=s, text=text, scale=scale,
                flow_study=fst, flow_plan=pl, flow_res=fres, deform=make_deform(fst, Xw, d_flow, match),
                wall_move=float(np.abs(d_flow).max()))


NO_GAS = ("Two-way coupling works with liquids, and with air slow enough to keep its density (below about 100 m/s). "
          "This Flow study is solved as a gas (compressible). Switch its gas model off, or run it by itself and use "
          "its pressure one-way: untick the coupling and choose its results folder.")
SCALE_ONE = ("Two-way coupling needs the scale factor 1: the flow and the wall must feel the same pressure. For a "
             "safety margin compare the stress with a lower allowable stress instead.")


def state(info) -> dict:
    """What the structural results carry of the coupling (StructResult.flow): did it converge, and are the two flow
    solvers agreed on the flow over the deformed wall? (Until 2026-12-25 both were written on a label of their own, and
    the banner above it said VERIFIED whatever they were: the structural solvers agree on any pressure they are all
    given.)"""
    from . import pfield
    path = (info.get("settings") or {}).get("flow_project")
    rec = pfield.flow_record(info.get("flow_dir"), setup=pfield._dict(pfield._text(path or "")).get("study"))
    fc = info.get("flow_cross") or (None, [], 0.0, "")
    rec.update(cross=fc[0], worst=float(fc[2] or 0.0), message=str(fc[3]), known=True,
               unsettled=str(info.get("unsettled") or "") or rec["unsettled"])
    # (its remarks on itself in full: this flow was solved here, there is no window to read them in)
    said, rec["notes"] = rec["said"], 0
    level, why = pfield.verdict_of(rec, "The flow over the deformed wall")
    if not info.get("converged"):
        h, tol = (info.get("history") or [{}])[-1], (info.get("settings") or {}).get("tol", 0.01)
        big = float(h.get("max_disp") or 0.0)
        ser = [q["t"] for q in (info.get("series") or {}).get("points", []) if not q.get("converged")]
        level, why = "unconverged", (
            f"The flow and the wall did not come to rest together within {h.get('iteration', 0)} iterations"
            + (f" (at time {', '.join(f'{t:g} s' for t in ser)})" if ser else
               f": the wall still moved by {float(h.get('change') or 0.0) / big * 100:.2g} % of its deflection "
               f"(allowed: {tol * 100:.2g} %)" if big > 0 else "")
            + ". Allow more iterations; if the values in the table below swing to and fro, lower the relaxation factor "
              "(Flow Pressure).")
    return dict(level=level, why=why, lines=pfield.facts(rec) + [f"About the flow itself: {s}" for s in said],
                files=pfield.project_stamps(path or ""))


def cross_check(out, workdir, log=None, threads=None):
    """SU2 on the deformed wall of the last coupled flow, compared with OpenFOAM's goals.
    Returns (status, rows, worst, message); status 'unsupported' when SU2 cannot run this flow study."""
    from solverstudio.modules.cfd import su2, crosscheck
    from flowstudio import pipeline
    fst, pl, fres = out["flow_study"], out["flow_plan"], out["flow_res"]
    ok, why = crosscheck.supported(fst)
    if not su2.find_su2():
        ok, why = False, "SU2 is not installed"
    if not ok:
        return "unsupported", [], 0.0, why
    say = log or (lambda t: None)
    wd = os.path.join(workdir, "flow_su2")
    say("SU2: meshing the flow volume and moving the mesh onto the deformed wall ...")
    su2.make_mesh(fst, pl, wd, h_surf=su2.crosscheck_size(fst, pl))
    moved = su2.morph(os.path.join(wd, "mesh.su2"), out["deform"].at, moving=("walls",))
    surf = pipeline.surface(fst, wd, None)
    surf.nodes = np.asarray(surf.nodes, float) + np.asarray(out["deform"](surf), float)
    n = threads or max(4, (os.cpu_count() or 8) // 2)
    # The moved mesh is distorted near the wall: with Green-Gauss gradients SU2's unlimited scheme diverged on two of
    # three deformed-tube meshes (after up to an hour), with least-squares gradients all three converged to 1e-11 in
    # 422-425 iterations (2026-12-12) - so the incompressible run starts with them here.
    wls = "WEIGHTED_LEAST_SQUARES"
    if fst.gas.enabled:
        su2.write_cfg(fst, pl, wd, surf=surf)
        t = su2.run(wd, threads=n)
    elif fst.type == "internal":
        t = su2.run_calibrated(fst, pl, wd, surf, threads=n, grad=wls)
    else:
        su2.write_cfg(fst, pl, wd, grad=wls)
        t = su2.run(wd, threads=n)
    status, rows, worst = crosscheck.compare(fst, fres, wd, pl)
    if status == "unsupported":
        return status, rows, worst, "no result was computed by both OpenFOAM and SU2"
    msg = f"SU2 on its mesh moved onto the deformed wall (largest wall movement {moved:.4g} mm), {t:.0f} s"
    # An SU2 run that stalled (e.g. after the limiter retry in su2.run) can still land within the tolerance; its
    # answer only counts when SU2 stopped on its residual target, not on its iteration limit. (Inflow vs outflow is
    # no test here: SU2's vertex-based inlet loses ~1.3 % at the rim even in a converged run.) That, and what else
    # speaks against counting an agreement, is found in one place for all flow checks: crosscheck.unfinished.
    if status == "unconverged":
        msg = crosscheck.unfinished(fres, wd)
    return status, rows, worst, msg


def run_coupling(study, mesh_path, workdir, solver, log=None):
    """The whole two-way coupling of a structural run - couple() or couple_series(), then cross_check() - with plain
    data out: dict(info (history, converged, flow_dir, solver, text, settings, series, flow_cross), pfield (nodal MPa)).
    The flow pipeline, its result reading and SU2's meshing use VTK, so a worker thread runs this through
    core.vtk_safe.off_thread (a child process) - VTK in a worker thread deadlocked the window (2026-12-13)."""
    from ...core.mesher import MeshData
    say = log or (lambda t: None)
    m = MeshData(mesh_path)
    series = None
    if study.fsi.get("history"):
        series = couple_series(study, m, workdir, solver, log=log)
        c = series["last"]
        say(series["text"])
    else:
        c = couple(study, m, workdir, solver, log=log)
    say(c["text"])
    info = {k: c[k] for k in ("history", "converged", "unsettled", "flow_dir", "solver", "text", "settings")}
    if series is not None:
        info["series"] = {"text": series["text"], "points": [
            {k: v for k, v in pt.items() if k != "pfield"} for pt in series["points"]]}
        info["converged"] = all(pt["converged"] for pt in series["points"])
        info["unsettled"] = next((pt["unsettled"] for pt in series["points"] if pt["unsettled"]), "")
    try:
        fc = cross_check(c, workdir, log=log)
        info["flow_cross"] = (fc[0], [tuple(r) for r in fc[1]], float(fc[2]), str(fc[3]))
    except Exception as e:  # noqa: BLE001 - the coupled result stands; the check is reported
        info["flow_cross"] = ("failed", [], 0.0, f"SU2 cross-check failed: {e}")
    return dict(info=info, pfield=[float(v) for v in c["pfield"]])
