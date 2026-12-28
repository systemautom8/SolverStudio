"""Spatially varying pressure loads ("pressure field"): from a Flow study's result, or a linear field.

study.pfield_src describes where the pressure comes from; `resolve(study, mesh)` evaluates it at the nodes of the
mesh the structural solvers will use (MPa, positive = pushing into the face) and stores it in study.pfield.
Sources:
  {"kind": "linear", "p0": MPa at `origin`, "grad": [dp/dx, dp/dy, dp/dz] MPa/mm, "origin": [x, y, z] mm}
  {"kind": "flow", "dir": <work folder of a FlowStudio run>, "rho": fluid density kg/m^3 (used only when the folder does
   not say which fluid was solved), "p_ref": Pa taken off (gas: the absolute pressure on the other side of the wall)}
   - the wall pressure of the last saved flow time, sampled at the nodes
  {"kind": "given", "flow": state}   - study.pfield is filled already, on this mesh (two-way coupling, fsi.py)

What the folder says about its flow is read by flow_record(): the fluid, liquid or gas, the pressure level, whether the
Flow study's two solvers agree and whether it settled. `resolve` leaves the outcome in study._flow and solvers.run in
the result (StructResult.flow), so the verdict and the texts belong to the flow the load was really taken from.
"""
from __future__ import annotations

import glob
import json
import os
import re
import threading

import numpy as np

P_AIR = 101325.0                 # Pa absolute: the air outside a duct (ISO 2533, standard atmosphere at sea level)
G_EARTH = 9.80665                # m/s^2


# ------------------------------------------------------------------------- what a Flow study's folder says about itself
def _text(*path):
    try:
        with open(os.path.join(*path), encoding="utf-8", errors="replace") as fh:
            return fh.read()
    except OSError:
        return ""


def _dict(text):
    try:
        v = json.loads(text or "null")
    except (TypeError, ValueError):
        v = None
    return v if isinstance(v, dict) else {}


def flow_record(flow_dir, setup=None) -> dict:
    """What the work folder of a Flow study says about the flow in it. setup: the study itself, where known (two-way).

    The Flow window writes it beside its results (results_setup.json); for a run started by a script the OpenFOAM case
    in the folder gives the density and tells gas from liquid. Never the user: a liquid's pressure is stored as p /
    density OF THAT RUN, so no other density gives the right load. (Until 2026-12-25 the density typed in the panel was
    used, 998 at first: an air flow loaded the part 829 times too strongly, and a gas flow's absolute pressure was
    multiplied by it as well.)

    dict(density: kg/m^3 or None, fluid: name, gas: bool, p_free: Pa absolute (gas around a part) or None, external:
    bool, outlet: [Pa] of the outlets, name, cross: status of the Flow study's cross-check or None, worst, message,
    unsettled: text, notes: number of remarks the Flow study makes on itself, said: these remarks, pressure / friction:
    force on the walls (N) or None, known: the Flow window's record is there)"""
    d = str(flow_dir or "")
    rec = _dict(_text(d, "results_setup.json"))
    setup = setup or _dict(rec.get("setup"))
    fluid, gas = setup.get("fluid") or {}, setup.get("gas") or {}
    out = dict(density=None, fluid="", gas=False, p_free=None, external=False, outlet=[],
               name=str(setup.get("name") or ""), cross=None, worst=0.0, message="", notes=0, pressure=None,
               friction=None, unsettled=" ".join(_text(d, "unsettled.txt").split()), known=bool(setup))
    if setup:
        out["gas"] = bool(gas.get("enabled"))
        out["external"] = setup.get("type") == "external"
        out["fluid"] = "" if out["gas"] else str(fluid.get("name") or "")
        out["density"] = None if out["gas"] else _positive(fluid.get("density"))
        out["p_free"] = _positive(gas.get("pressure")) if out["gas"] and out["external"] else None
        out["outlet"] = [float(b.get("value") or 0.0) for b in setup.get("boundaries") or []
                         if b.get("kind") == "outlet_pressure"]
    else:
        out["external"] = os.path.isdir(os.path.join(d, "VTK", "body"))
        if os.path.exists(os.path.join(d, "case", "gas_run.json")):
            out["gas"] = True                        # (this file's forces function still names the density of a liquid)
            m = re.search(r"\bpRef\s+([0-9.eE+-]+)\s*;", _text(d, "case", "esi_case", "system", "controlDict"))
            out["p_free"] = _positive(m.group(1)) if m and out["external"] else None
        else:
            m = re.search(r"\brhoInf=([0-9.eE+-]+)", _text(d, "case", "system", "functions"))
            out["density"] = _positive(m.group(1)) if m else None
    cross = rec.get("cross")
    if cross:
        out["cross"], out["worst"] = str(cross[0]), float(cross[2] or 0.0)
        out["message"] = str(cross[3]) if len(cross) > 3 else ""
    out["said"] = [str(s) for s in _dict(_text(d, "run_notes.json")).get("notes") or []]
    out["notes"] = len(out["said"])
    try:
        from flowstudio.results import Results
        r = object.__new__(Results)                  # its reader of the force files alone, without the volume
        r.workdir, r.gas, r.rho = d, None, 1.0
        f = r.forces()
        if f:
            out["pressure"], out["friction"] = [float(v) for v in f["pressure"]], [float(v) for v in f["viscous"]]
    except Exception:  # noqa: BLE001 - one sentence less for the user
        pass
    return out


def _positive(v):
    try:
        v = float(v)
    except (TypeError, ValueError):
        return None
    return v if np.isfinite(v) and v > 0 else None


def verdict_of(rec, what="The Flow study") -> tuple:
    """(level, sentence) of the Flow study's own check. "ok": VERIFIED. "bad": its numbers are not to be used.
    "open": nobody has checked them."""
    if rec["unsettled"]:
        return "bad", f"{what} stopped before the flow had settled."
    c, why = rec["cross"], rec["message"].strip().rstrip(".")
    if c == "verified":
        return "ok", (f"{what} is VERIFIED: its two solvers agree within {rec['worst'] * 100:.2g} % (that comes on top "
                      "of the difference between the structural solvers).")
    if c == "disagree":
        return "bad", f"{what} is UNVERIFIED: its two solvers differ by {rec['worst'] * 100:.3g} % (5 % is allowed)."
    if c == "unconverged":
        # (the reason with what to do, crosscheck.unfinished; records from before 2026-12-25 only name the solver there)
        said = rec["message"].strip()
        return "bad", f"{what} is not confirmed. " + (
            said if said.endswith(".") else "At least one of its two solvers was still changing when it stopped.")
    if c is None and not rec["known"]:
        return "open", "The folder does not say whether the Flow study was cross-checked."
    return "open", f"{what} was not cross-checked: one solver alone computed it" + (f" ({why})." if why else ".")


def facts(rec, src=None) -> list:
    """What the load is made of and what is not in it: short sentences for the panel, the results and the report."""
    src = src or {}
    typed = _positive(src.get("rho"))
    out = []
    if rec["gas"]:
        out.append(f"The load is the pressure of the gas less {other_side(rec, src):,.0f} Pa (absolute), the pressure "
                   "on the other side of the wall.")
    elif rec["density"]:
        t = f"Fluid: {rec['fluid'] + ', ' if rec['fluid'] else ''}{rec['density']:g} kg/m\u00b3, as in the Flow study."
        if typed and abs(typed / rec["density"] - 1) > 1e-3:
            t += f" (The {typed:g} kg/m\u00b3 typed in this study is not used.)"
        out.append(t)
    elif typed:
        out.append(f"Fluid density {typed:g} kg/m\u00b3 as you typed it: the folder does not say which fluid was "
                   "solved.")
    if not rec["gas"]:
        rho = rec["density"] or typed or 0.0
        if rec["external"]:
            out.append("Pressure is counted from that of the undisturbed flow.")
        elif rec["outlet"]:
            out.append(f"Pressure is counted from the outlet, which the Flow study holds at {rec['outlet'][0]:,.6g} "
                       "Pa. If the real part stands under pressure, give the outlet that pressure there.")
        if rho > 50:                                 # (a liquid: the weight of air is nothing here)
            out.append(f"The weight of the liquid is not included: about {rho * G_EARTH / 1e6:.2g} MPa for every metre "
                       "of height.")
    fv = float(np.linalg.norm(rec["friction"])) if rec["friction"] is not None else 0.0
    if fv > 0:
        along = ", ".join(f"{v:g}" for v in np.round(np.asarray(rec["friction"]) / fv, 2) + 0.0)
        out.append(f"Only the pressure is applied, not the drag of the fluid along the walls: {fv:.3g} N on all walls "
                   f"of the Flow study, direction ({along}). Where that matters, add it as a Force.")
    elif rec["friction"] is not None and rec["gas"]:
        out.append("Only the pressure is applied; the Flow study was solved without friction along the walls.")
    else:
        out.append("Only the pressure is applied, not the drag of the fluid along the walls.")
    if rec["notes"]:
        out.append(f"The Flow study has {rec['notes']} remark{'s' if rec['notes'] > 1 else ''} on its own result: read "
                   f"{'them' if rec['notes'] > 1 else 'it'} there.")
    return out


def other_side(rec, src) -> float:
    """Pa absolute on the other side of the wall of a gas flow: as typed, else free stream around a part, else air."""
    typed = (src or {}).get("p_ref")
    return float(typed) if typed is not None else (rec["p_free"] or P_AIR)


def state(rec, src=None) -> dict:
    """What the result carries of the flow it was loaded with (StructResult.flow)."""
    level, why = verdict_of(rec)
    return dict(level=level, why=why, lines=facts(rec, src), files=folder_stamps((src or {}).get("dir")))


def banner(flow, worst, tol) -> str:
    """The sentence of the results' banner when the structural solvers agree, but on an unreliable pressure."""
    if flow["level"] == "unconverged":
        return (f"NOT CONVERGED: {flow['why']} The numbers below are the last round, not a state of rest: do not use "
                "them.")
    agree = (f"the structural solvers agree (largest difference {worst * 100:.2g} %, tolerance {tol}), but on a "
             "pressure ")
    if flow["level"] == "bad":
        return (f"UNVERIFIED: {agree}that is not reliable. {flow['why']} Do not use these numbers: repair the Flow "
                "study until it says VERIFIED, then run this study again.")
    return (f"NOT FULLY CHECKED: {agree}that nobody has checked. {flow['why']} Run the Flow study in its window until "
            "it says VERIFIED, then run this study again.")


def under_results(flow, status) -> list:
    """Sentences under the banner: the Flow study's verdict (unless the banner says it), then what the load is."""
    out = [] if status in ("flow", "unconverged") else [flow["why"]]
    if outdated(flow):
        out.insert(0, "The Flow study has been changed or run again since. These results belong to its earlier state: "
                      "run this study again.")
    return out + list(flow["lines"])


def _stamps(files) -> list:
    return [[f, os.stat(f).st_size, os.stat(f).st_mtime_ns] for f in files if f and os.path.exists(f)]


def folder_stamps(flow_dir) -> list:
    """[file, size, time written] of the files a flow pressure is read from: newest volume, what the Flow study says."""
    d = str(flow_dir or "")
    try:
        vol = flow_volume_file(d)
    except RuntimeError:
        vol = ""
    return _stamps([os.path.join(d, "results_setup.json"), os.path.join(d, "unsettled.txt"), vol])


def project_stamps(path) -> list:
    """The same for a two-way coupling, which solves the flow anew: the Flow study's file and the CAD file it names."""
    geo = (_dict(_text(path)).get("study") or {}).get("geometry") or {}
    return _stamps([path, str(geo.get("path") or "")])


def fingerprint(study) -> list:
    """The files outside the study that its flow pressure depends on: a result kept from an earlier session is shown
    again only while they are the same. (Until 2026-12-25 a Flow study run again left the old stresses on show as
    VERIFIED.)"""
    if not any(l.kind == "pressure_field" for l in study.loads):
        return []
    two = str((getattr(study, "fsi", None) or {}).get("flow_project") or "")
    if two:
        return project_stamps(two)
    src = study.pfield_src or {}
    return folder_stamps(src.get("dir")) if src.get("kind") == "flow" else []


def outdated(flow) -> bool:
    """The Flow study was changed or run again after this result was computed."""
    old = [list(x) for x in (flow or {}).get("files") or []]
    return bool(old) and _stamps([x[0] for x in old]) != old


def flow_volume_file(flow_dir):
    """Latest volume VTK of a FlowStudio / OpenFOAM run (foamToVTK output: <dir>/VTK/<case>_<time>.vtk)."""
    files = glob.glob(os.path.join(flow_dir, "VTK", "*.vtk"))
    timed = []
    for f in files:
        m = re.search(r"_([0-9.eE+-]+)\.vtk$", f)
        if m:
            timed.append((float(m.group(1)), f))
    if not timed:
        raise RuntimeError(f"No flow result found in {flow_dir} (expected VTK/<case>_<time>.vtk - run the Flow study "
                           "first, then choose its work folder).")
    return sorted(timed)[-1][1]


def _surface(vol):
    try:
        return vol.extract_surface(algorithm="dataset_surface")
    except TypeError:                                # (pyvista before 0.47)
        return vol.extract_surface()


def flow_surface(flow_dir):
    """Outer surface of the flow's volume (metres) from the boundary files foamToVTK writes beside it, or None."""
    import pyvista as pv
    t = re.search(r"_([0-9.eE+-]+)\.vtk$", flow_volume_file(flow_dir)).group(1)
    parts = [pv.read(f) for f in sorted(glob.glob(os.path.join(flow_dir, "VTK", "*", f"*_{t}.vtk")))]
    parts = [q for q in parts if q.n_cells]
    return pv.merge(parts) if parts else None


def off_wall(surf, points_mm) -> str:
    """"" when the points (mm) lie on the surface `surf` (metres) of a flow, else what is wrong and what to do.

    Allowed is one cell of the flow mesh at the wall - closer than that the flow's own pressure does not tell two places
    apart - or 1 % of the part's width there, if that is more (small differences between two CAD files). Until
    2026-12-25 every point took the pressure of the nearest flow cell, however far away: a part that had moved, or whose
    units differed, was loaded with some pressure and nothing was said."""
    X = np.asarray(points_mm, float).reshape(-1, 3) / 1000.0
    if not len(X) or surf is None or not surf.n_cells:
        return ""
    size = np.sqrt(np.abs(np.asarray(surf.compute_cell_sizes(length=False, area=True, volume=False)["Area"], float)))

    def gap(Y):
        cid, Q = surf.find_closest_cell(Y, return_closest_point=True)
        return np.linalg.norm(np.asarray(Q, float).reshape(-1, 3) - Y, axis=1), np.asarray(cid).ravel()
    d, cid = gap(X)
    width = float(np.sort(np.ptp(X, axis=0))[1])
    tol = max(float(np.percentile(size[cid], 90)), 0.01 * width)
    out = d > tol
    if not out.any():
        return ""
    msg = (f"The selected faces do not lie on the walls of that flow: {int(out.sum()):,} of {len(X):,} points are up "
           f"to {d.max() * 1000:.3g} mm away (allowed: {tol * 1000:.2g} mm, one cell of the flow mesh). ")
    for f in (1000.0, 1e-3, 25.4, 1 / 25.4, 10.0, 0.1):
        df, cf = gap(X * f)
        cell = float(np.percentile(size[cf], 90))
        # (a part shrunk into one cell lies near everything: that is no fit)
        if df.max() <= cell and width * f > 3 * cell:
            return msg + (f"They would fit if the part were {f:g} times larger" if f > 1 else
                          f"They would fit if the part were {1 / f:g} times smaller") + (
                ": check the units of the two studies (mm, m, inch).")
    return msg + ("Both studies need the part in the same place and in the same units. Select only faces that the "
                  "fluid touches; where a face runs on past the end of the flow, split it in the CAD model or make "
                  "the flow model longer.")


def sample_flow_pressure(flow_dir, points_mm, rho, p_ref=0.0, gas=False, check=True):
    """Pressure (MPa) of a flow result at points (mm) on its walls.
    Liquid: OpenFOAM's incompressible p is p / rho (m^2/s^2), so p = rho x value - p_ref. Gas: the file holds the
    absolute pressure in Pa, so p = value - p_ref. check: refuse points that do not lie on the walls (off_wall)."""
    import pyvista as pv
    g = pv.read(flow_volume_file(flow_dir))
    if "p" not in g.array_names:
        raise RuntimeError("The flow result has no pressure field 'p'.")
    if not gas and {"T", "rho"} <= set(g.array_names):
        raise RuntimeError("This folder holds a gas flow, whose pressure is stored differently, but not the record "
                           "that goes with it. Run the Flow study again and choose its folder.")
    if check:
        surf = flow_surface(flow_dir)
        why = off_wall(_surface(g) if surf is None else surf, points_mm)
        if why:
            raise RuntimeError(why)
    if "p" in g.cell_data:
        g = g.cell_data_to_point_data()
    X = np.asarray(points_mm, float) / 1000.0                             # flow results are in metres
    # The structure's wall nodes lie on the true curved wall; the flow mesh's wall is faceted, so some lie just
    # outside it. A snapped probe there EXTRAPOLATES the cell's interpolation (spikes of thousands of Pa found
    # 2026-12-09 in the coupling benchmark). Move every point onto the closest point of the flow mesh first
    # (points inside stay where they are), then interpolate there.
    if len(X):
        _ci, X = g.find_closest_cell(X, return_closest_point=True)
    pts = pv.PolyData(np.asarray(X, float).reshape(-1, 3))
    s = pts.sample(g, tolerance=1e-6 * g.length, snap_to_closest_point=True)
    p = np.asarray(s["p"], float)
    return (p * (1.0 if gas else float(rho)) - float(p_ref)) * 1e-6        # Pa -> MPa


NO_DENSITY = ("The density of the fluid is not known: the folder does not say which fluid the Flow study solved, and "
              "the pressure in it is stored divided by that density. Run the Flow study again from the Flow window, "
              "or type the density it was solved with in Flow Pressure.")
ONE_AT_A_TIME = threading.Lock()     # the solvers run side by side: one reading of a large volume at a time ...
LAST = {}                            # ... and the next solver takes the same answer


def _wall_pressure(src, rec, X):
    """MPa at the points X (mm) for a "flow" source."""
    from ...core.vtk_safe import off_thread           # VTK reading: never in a worker thread (deadlock)
    d, rho = str(src.get("dir") or ""), rec["density"] or _positive(src.get("rho"))
    if not rec["gas"] and not rho:
        raise RuntimeError(NO_DENSITY)
    p_ref = other_side(rec, src) if rec["gas"] else float(src.get("p_ref") or 0.0)
    key = (json.dumps(folder_stamps(d)), rho, p_ref, rec["gas"], X.tobytes())
    with ONE_AT_A_TIME:
        if key not in LAST:
            p = off_thread(sample_flow_pressure, d, X, rho or 1.0, p_ref, rec["gas"])
            LAST.clear()
            LAST[key] = p
        return LAST[key].copy()


def issues(study, points_mm=None) -> list:
    """What stands in the way of a run with a flow pressure, in plain words (checked before the run). points_mm: points
    of the selected faces, to find a part in the wrong place before anything is meshed."""
    src = study.pfield_src or {}
    if src.get("kind") != "flow" or (getattr(study, "fsi", None) or {}).get("flow_project") or \
            not any(l.kind == "pressure_field" for l in study.loads):
        return []
    out = []
    try:
        d = str(src.get("dir") or "")
        flow_volume_file(d)
        rec = flow_record(d)
        if not rec["gas"] and not (rec["density"] or _positive(src.get("rho"))):
            out.append(NO_DENSITY)
        if points_mm is not None and len(points_mm):
            why = off_wall(flow_surface(d), points_mm)
            if why:
                out.append(why)
    except RuntimeError as e:
        out.append(str(e))
    if getattr(study, "adaptive", False):
        out.append("Adaptive refinement does not work with a pressure from a Flow study: switch it off (Mesh) and use "
                   "Mesh Convergence Check on the Results page instead.")
    return out


def resolve(study, mesh):
    """Fill study.pfield (nodal MPa, mesh node order) from study.pfield_src. No source -> nothing to do."""
    src = study.pfield_src
    if not src:
        return study
    if src.get("kind") == "given":
        study._flow = src.get("flow")
        return study
    X = np.asarray(mesh.nodes, float)
    if src.get("kind") == "linear":
        p = float(src.get("p0", 0.0)) + (X - np.asarray(src.get("origin", [0, 0, 0]), float)) @ np.asarray(src["grad"], float)
    elif src.get("kind") == "flow":
        faces = [f for l in study.loads if l.kind == "pressure_field" for f in l.faces]
        p = np.zeros(len(X))
        nd = mesh.face_nodes(faces) if faces else np.arange(len(X))
        if getattr(mesh, "quadratic", False):                              # include the faces' mid-side nodes
            from .common import face_node_ids
            nd = face_node_ids(mesh, faces)
        rec = flow_record(src.get("dir"))
        p[nd] = _wall_pressure(src, rec, X[nd])
        study._flow = state(rec, src)
    else:
        raise RuntimeError(f"unknown pressure-field source {src.get('kind')}")
    study.pfield = [float(v) for v in p]
    return study
