"""Composite damage study (close-out item C6): failure initiation and progressive ply damage of a layered laminate.

The part is the Composite panel's laminate (structural/laminate.py: plies cut into the mesh, each element in one ply
with that ply's material axes; flat, cylinder or sphere layups) with the five strengths Xt, Xc, Yt, Yc, S12.
st.damage holds the settings (DEFAULTS below):
  method     "discount"  ply discount: a ply mode that fails loses its stiffness at once (fibre failure: the whole
                         ply; matrix failure: transverse and shear stiffness);
             "cdm"       continuum damage: Matzenmiller-Lubliner-Taylor stiffness with four damage variables, each
                         softening after Hashin initiation, the fracture energies Gft, Gfc, Gmt, Gmc (N/mm)
                         regularised by the element's characteristic length (lc > 0: that length in mm; 0: the cube
                         root of the element volume);
  softening  "linear" (Lapczyk-Hurtado / Abaqus) | "exponential" (Maimi et al., NASA/TM-2006-214282: the same
             energy, twice the initial softening slope) - continuum damage;
  crack_band "lower" an element larger than 2 E G / X^2 starts at the lowered strength sqrt(2 E G / Lc) (energy
             kept, TM eq. 41) | "keep" it keeps its strength and fails at once when that is reached (initiation
             kept, more energy dissipated - for coarse elements away from the damage);
  dT, cte1, cte2  residual thermal stress (curing): the temperature change dT (degC) applied first with no load,
             the ply's expansion coefficients along / across the fibre in 1e-6 / degC (cte3 = cte2);
  visc       viscous regularisation (Abaqus: d_v' = (d - d_v) / visc, the stiffness takes d_v) in units of the
             whole load ramp (pseudo-time = driver / end of the driver); 0 = none. A local unstable step (a matrix
             crack popping in) has no static solution next to the last one: with a small viscosity the halved
             steps converge, and visc -> 0 gives the rate-independent answer;
  criterion  "hashin" | "puck" (initiation; continuum damage always uses Hashin's modes);
  control    "load"      the study's loads times a load factor (up to the ultimate load: the peak);
             "disp"      the faces of the (one) Force load move along its axis direction, 0 .. x_max mm (the
                         curve goes past the peak; the reaction is the load);
             "coupon"    a flat laminate under uniform in-plane resultants N = (Nx, Ny, Nxy) N/mm grown in
                         proportion (strain control of one resultant's strain with coupon_ctrl): the in-plane
                         displacement of every node follows three macro strains of the whole part (the through-
                         thickness displacement is free), so the plies carry the uniform stresses of classical
                         lamination theory - the virtual coupon test (no free edges);
  x_max      end of the driver (load control: load factor, 0 = until failure; disp: mm; coupon strain control:
             strain), steps (increments of continuum damage; load control: per first-ply load).
Solvers (two independent implementations of the same equations, each assembling its own matrices from the mesh):
  scikit-fem (cd_skfem.py; the ply law from clt.py, shared with the exact CLT reference) and FEniCSx (cd_fenicsx.py,
  DOLFINx of the Windows solver pack, its own ply law, Bond-matrix rotation, UFL stiffness form).
Every damage point is one element (in 2-D membrane jobs one element and ply); its damage is evaluated from the strain
at the element centroid. Equilibrium: secant iterations (Anderson-accelerated); under a driven displacement / strain
a step that does not converge is halved (from the last converged state) up to 6 times, the ultimate load is the
largest load of the converged points. Limits: plane-stress ply criteria (no through-thickness stress in the
criteria), no delamination, small strains, quasi-static (no viscous regularisation, no dynamics after an unstable
failure: the curve past it is marked approximate).
"""
from __future__ import annotations

import json
import os
import time

import numpy as np

SOLVERS = ("scikit-fem", "FEniCSx")
DEFAULTS = {"method": "discount", "criterion": "hashin", "control": "load", "x_max": 0.0, "steps": 50, "lc": 0.0,
            "alpha": 0.0, "ST": 0.0, "Gft": 0.0, "Gfc": 0.0, "Gmt": 0.0, "Gmc": 0.0, "p_pl_t": 0.0, "p_pl_c": 0.0,
            "N": [100.0, 0.0, 0.0], "coupon_ctrl": None, "batch": 0.01, "softening": "linear",
            "crack_band": "lower", "dT": 0.0, "cte1": 0.0, "cte2": 0.0, "visc": 0.0}
METHODS = {"discount": "Ply discount (instant stiffness loss)",
           "cdm": "Continuum damage (energy-based softening, mesh-regularised)"}
SOFTENING = {"linear": "Linear (Abaqus)", "exponential": "Exponential (Maimí et al.)"}
CRACK_BAND = {"lower": "Lower its strength (energy kept)", "keep": "Keep its strength (fails at once)"}
CRITERIA = {"hashin": "Hashin (fibre / matrix, tension / compression)", "puck": "Puck (fibre fracture, IFF A / B / C)"}
CONTROLS = {"load": "Load control: the study's loads x a load factor",
            "disp": "Displacement control: the Force load's faces move along its axis",
            "coupon": "Laminate coupon: uniform in-plane resultants Nx, Ny, Nxy"}


def settings(st) -> dict:
    c = dict(DEFAULTS)
    c.update({k: v for k, v in (getattr(st, "damage", None) or {}).items() if v is not None or k == "coupon_ctrl"})
    return c


def available():
    import importlib.util
    out = []
    if importlib.util.find_spec("skfem") is not None:
        out.append("scikit-fem")
    try:
        from ...core import native
        if native.has("fenicsx") and native.has("gcc"):
            out.append("FEniCSx")
    except Exception:  # noqa: BLE001
        pass
    return out


def _axis_of(v):
    v = np.asarray(v, float)
    n = np.linalg.norm(v)
    if n == 0:
        return None
    k = int(np.argmax(np.abs(v)))
    return k if abs(v[k]) / n > 0.9999 else None


def issues(st, mesh=None) -> list:
    """What stops a composite damage run (plain words)."""
    from . import laminate, clt
    out = []
    if st.type != "composite_damage":
        return out
    c = settings(st)
    o = st.ortho or {}
    if not o or not laminate.has_layup(o):
        out.append("Composite damage needs a layered laminate: switch on the Composite material and enter the plies.")
        return out
    p = clt.ply_props(o, c)
    if not clt.has_strengths(p):
        out.append("Enter the five strengths Xt, Xc, Yt, Yc and S12 (Composite panel).")
    if c["method"] not in METHODS:
        out.append("Damage model: ply discount or continuum damage.")
    if c["criterion"] not in CRITERIA:
        out.append("Initiation criterion: Hashin or Puck.")
    if c["method"] == "cdm":
        if c["criterion"] != "hashin":
            out.append("Continuum damage uses Hashin's four modes for initiation: choose Hashin (Puck works with ply "
                       "discount).")
        if any(float(c[k] or 0) <= 0 for k in ("Gft", "Gfc", "Gmt", "Gmc")):
            out.append("Continuum damage needs the four fracture energies Gft, Gfc, Gmt, Gmc (N/mm = kJ/m²).")
        if c["softening"] not in SOFTENING:
            out.append("Softening after initiation: linear or exponential.")
        if c["crack_band"] not in CRACK_BAND:
            out.append("Elements larger than the crack band: lower their strength or keep it.")
        try:
            if float(c["visc"] or 0) < 0:
                out.append("Viscous regularisation: 0 or a small positive value (a fraction of the load ramp).")
        except (TypeError, ValueError):
            out.append("Viscous regularisation: a number.")
    try:
        dT, a1, a2 = (float(c[k] or 0) for k in ("dT", "cte1", "cte2"))
    except (TypeError, ValueError):
        dT, a1, a2 = 1.0, 0.0, 0.0
    if dT != 0 and a1 == 0 and a2 == 0:
        out.append("Residual thermal stress: give the ply's thermal expansion along and across the fibre "
                   "(1e-6 / °C), or set the temperature change to 0.")
    if c["control"] not in CONTROLS:
        out.append("Loading: load, displacement or laminate coupon control.")
    if getattr(st, "element", "tet") == "hex":
        out.append("Composite damage runs on tetrahedra.")
    mech = [l for l in st.loads if l.kind in ("force", "pressure", "gravity")]
    if c["control"] == "load":
        if not [l for l in mech if l.kind in ("force", "pressure")]:
            out.append("Load control: add a Force or Pressure load (it is scaled by the load factor).")
        if not st.fixtures:
            out.append("Load control: add fixtures that hold the part.")
    if c["control"] == "disp":
        f = [l for l in st.loads if l.kind == "force"]
        if len(f) != 1 or len(mech) != 1:
            out.append("Displacement control: give exactly one Force load - its faces are moved along its direction "
                       "(its value is not used).")
        elif _axis_of(f[0].direction) is None:
            out.append("Displacement control: the Force direction must be along X, Y or Z.")
        if float(c["x_max"] or 0) <= 0:
            out.append("Displacement control: give the largest displacement (mm, along the Force direction).")
        if not st.fixtures:
            out.append("Displacement control: add fixtures that hold the part.")
    if c["control"] == "coupon":
        if o.get("layup_kind") in ("cylinder", "sphere"):
            out.append("Laminate coupon: a flat layup is needed (not wound on a cylinder / sphere).")
        else:
            from .ortho import axes
            if _axis_of(axes(o)[2]) is None:
                out.append("Laminate coupon: the stacking direction (axis 3 = 1 x 2) must be along X, Y or Z.")
        N = np.asarray(c["N"], float)
        if not np.any(N):
            out.append("Laminate coupon: give the resultants Nx, Ny, Nxy (N/mm).")
        if c["coupon_ctrl"] is not None and np.count_nonzero(N) != 1:
            out.append("Laminate coupon, strain control: give one non-zero resultant (its strain is driven).")
        if c["coupon_ctrl"] is not None and float(c["x_max"] or 0) == 0:
            out.append("Laminate coupon, strain control: give the end strain (negative for compression).")
    if any(l.kind == "gravity" for l in st.loads):
        out.append("Gravity is not scaled in a damage study: remove it.")
    if int(c["steps"]) < 1:
        out.append("Give at least one increment.")
    if mesh is not None and len(getattr(mesh, "tets", [])) and getattr(mesh, "tet_ply", None) is None and \
            len(laminate.plies(o)) > 1:
        out.append("Mesh the part again (the mesh was made without the layup).")
    return out


# ------------------------------------------------------------------------------------------ job
def material_axes(st, mesh) -> np.ndarray:
    """(M, 3, 3) rows = material axes 1, 2, 3 of every element in global coordinates (its ply's)."""
    from . import laminate
    from .ortho import axes
    o = st.ortho
    tp = laminate.tet_ply(mesh, o)
    R = np.zeros((len(mesh.tets), 3, 3))
    if laminate.is_cyl(o):
        cen = mesh.nodes[mesh.tets[:, :4]].mean(axis=1)
        for k, (_t, a) in enumerate(laminate.plies(o)):
            sel = tp == k
            R[sel] = laminate.cyl_material_axes(o, cen[sel], a)
        return R
    for k, q in enumerate(laminate.ply_orthos(o)):
        R[tp == k] = axes(q)
    return R


def job_for(st, mesh, workdir):
    """The solver-neutral job (dict) and its arrays (dict) of a 3-D composite damage study."""
    from . import clt, laminate
    from .common import face_node_ids, roller_axis
    from .ortho import axes
    probs = issues(st, mesh)
    if probs:
        raise ValueError("\n".join(probs))
    c = settings(st)
    p = clt.ply_props(st.ortho, c)
    fix = []
    for fx in st.fixtures:
        nodes = face_node_ids(mesh, fx.faces).tolist()
        if fx.kind == "fixed":
            comps = [0, 1, 2]
        elif fx.kind in ("fix_x", "fix_y", "fix_z"):
            comps = ["xyz".index(fx.kind[-1])]
        elif fx.kind == "roller":
            comps = [int(roller_axis(mesh, fx.faces))]
        else:
            continue
        fix.append({"nodes": nodes, "comps": comps})
    loads = []
    probe = None
    ctl = {"kind": c["control"]}
    for ld in st.loads:
        if ld.kind == "force":
            d = np.asarray(ld.direction, float)
            d = d / np.linalg.norm(d)
            loads.append({"kind": "traction", "tris": mesh.face_tris(ld.faces)[:, :3].tolist(),
                          "t": (float(ld.value) / mesh.face_area(ld.faces) * d).tolist()})
            if probe is None:
                probe = {"nodes": face_node_ids(mesh, ld.faces).tolist(), "dir": d.tolist()}
        elif ld.kind == "pressure":
            loads.append({"kind": "pressure", "tris": mesh.face_tris(ld.faces)[:, :3].tolist(), "p": float(ld.value)})
            if probe is None:
                from .common import tri_area_normal
                nv = tri_area_normal(mesh.nodes, mesh.face_tris(ld.faces)[:, :3]).sum(0)
                probe = {"nodes": face_node_ids(mesh, ld.faces).tolist(), "dir": (-nv / np.linalg.norm(nv)).tolist()}
    if c["control"] == "disp":
        f = next(l for l in st.loads if l.kind == "force")
        ax = _axis_of(f.direction)
        sgn = float(np.sign(np.asarray(f.direction, float)[ax]))
        ctl.update(nodes=face_node_ids(mesh, f.faces).tolist(), comp=ax)
        loads = []
        probe = {"nodes": ctl["nodes"], "dir": [sgn if i == ax else 0.0 for i in range(3)]}
        x_max = sgn * float(c["x_max"])
    elif c["control"] == "coupon":
        R = axes(st.ortho)
        e1, e2, n = R[0], R[1], R[2]
        nax = _axis_of(n)
        X = mesh.nodes
        # every node's in-plane displacement follows the three macro strains (the plies' uniform state of
        # lamination theory: no free edges, no localisation of the softening); only the through-thickness
        # displacement is free
        nodes = np.arange(len(X))
        x0 = X.mean(axis=0)
        _nn, b = laminate.stack(st.ortho, X)
        T4 = X[mesh.tets[:, :4]]
        vol = float(np.abs(np.einsum("mi,mi->m", T4[:, 1] - T4[:, 0],
                                     np.cross(T4[:, 2] - T4[:, 0], T4[:, 3] - T4[:, 0]))).sum() / 6.0)
        pin = int(np.argmin(np.linalg.norm(X - x0, axis=1)))
        ctl.update(nodes=nodes.tolist(), e1=e1.tolist(), e2=e2.tolist(), x0=x0.tolist(), normal=nax,
                   inplane=[i for i in range(3) if i != nax], pin=[pin], area=vol / float(b[-1] - b[0]),
                   N=[float(x) for x in c["N"]], ctrl=c["coupon_ctrl"])
        fix, loads = [], []
        probe = None
        x_max = float(c["x_max"] or 0)
    else:
        x_max = float(c["x_max"] or 0)
    job = {"dim": 3, "mat": p, "method": c["method"], "criterion": c["criterion"] if c["method"] == "discount"
           else "hashin", "lc": float(c["lc"] or 0), "fix": fix, "loads": loads, "control": ctl, "probe": probe,
           "x_max": x_max, "steps": int(c["steps"]), "batch": float(c["batch"]) if c["control"] != "coupon" else 1e-6}
    job.update(thermal_job(c))
    return job, {"X": mesh.nodes, "cells": mesh.tets, "R": material_axes(st, mesh)}


def thermal_job(c) -> dict:
    """The job keys of the softening law, the crack band choice and the residual thermal stress (both solvers)."""
    a1, a2 = float(c.get("cte1", 0) or 0) * 1e-6, float(c.get("cte2", 0) or 0) * 1e-6
    return {"softening": c.get("softening", "linear") or "linear", "crack_band": c.get("crack_band", "lower") or
            "lower", "dT": float(c.get("dT", 0) or 0), "cte": [a1, a2, a2], "visc": float(c.get("visc", 0) or 0)}


def run_job(name, job, arrays, workdir, log=None):
    """Run one solver on a job (dict) and its arrays -> the result dict (npz content)."""
    os.makedirs(workdir, exist_ok=True)
    npz = os.path.abspath(os.path.join(workdir, "cd_mesh.npz"))
    np.savez(npz, **arrays)
    job = dict(job, mesh=npz, out=os.path.abspath(os.path.join(workdir, "cd_result.npz")))
    jp = os.path.join(workdir, "cd_job.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(job, fh)
    if os.path.exists(job["out"]):
        os.remove(job["out"])
    here = os.path.dirname(os.path.abspath(__file__))
    if name == "scikit-fem":
        import subprocess
        import sys
        from ...core import runctl
        root = os.path.dirname(os.path.dirname(os.path.dirname(here)))
        flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
        pr = runctl.run([sys.executable, "-u", "-m", "solverstudio.modules.structural.cd_skfem", jp],
                        capture_output=True, text=True, cwd=workdir, creationflags=flags,
                        env={**os.environ, "PYTHONPATH": root})
    elif name == "FEniCSx":
        from ...core import native
        pr = native.run_python(os.path.join(here, "cd_fenicsx.py"), [jp], cwd=workdir,
                               extra_env={"OMP_NUM_THREADS": "4"})
    else:
        raise ValueError(f"unknown composite damage solver {name}")
    txt = (pr.stdout or "") + (pr.stderr or "")
    with open(os.path.join(workdir, "solver.log"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write(txt)
    if log:
        log(txt[-3000:])
    if pr.returncode != 0 or not os.path.exists(job["out"]):
        raise RuntimeError(f"{name} (composite damage) failed:\n" + "\n".join(txt.strip().splitlines()[-15:]))
    z = np.load(job["out"], allow_pickle=False)
    return {k: np.asarray(z[k]) for k in z.files}


def nodal_max(mesh, vals_elem):
    """Element values (M,) -> nodal (N,) as the largest value of the elements around a node."""
    out = np.zeros(len(mesh.nodes))
    np.maximum.at(out, mesh.tets.ravel(), np.repeat(vals_elem, mesh.tets.shape[1]))
    return out


def run(name, study, mesh, workdir, log=None):
    """One solver's damage run -> StructResult (disp: the field at the ultimate load; cdamage: the curve and damage)."""
    from .model import StructResult
    from . import laminate
    t0 = time.time()
    job, arrays = job_for(study, mesh, workdir)
    z = run_job(name, job, arrays, workdir, log)
    r = StructResult(solver=str(z["solver"]), nodes=mesh.nodes)
    r.disp = np.asarray(z["u_peak"], float)
    dpk, dend = z["d_peak"][:, 0, :], z["d_end"][:, 0, :]
    tp = laminate.tet_ply(mesh, study.ortho)
    cd = {k: np.asarray(z[k]) for k in ("curve", "x_fpf", "peak", "P1", "U1", "events", "converged", "fpf_mode")}
    cd["fpf_ply"] = int(tp[int(z["fpf_elem"])])
    cd["control"] = job["control"]["kind"]
    cd["x_max"] = float(job.get("x_max", 0) or 0)
    cd["reached"] = bool(z["reached"]) if "reached" in z else True
    cd["coupon_ctrl"] = job["control"].get("ctrl")
    cd["method"] = job["method"]
    for tag, d in (("peak", dpk), ("end", dend)):
        cd[f"fibre_{tag}"] = nodal_max(mesh, np.maximum(d[:, 0], d[:, 1]))
        cd[f"matrix_{tag}"] = nodal_max(mesh, np.maximum(d[:, 2], d[:, 3]))
        cd[f"plies_{tag}"] = [[float(np.max(d[tp == k, j])) if np.any(tp == k) else 0.0 for j in range(4)]
                              for k in range(len(laminate.plies(study.ortho)))]
    r.cdamage = cd
    r.notes = [str(x) for x in z["notes"]]
    bad = np.asarray(z["bad"], float) if "bad" in z else np.zeros(0)
    x_pk = float(np.asarray(z["peak"])[0])
    if len(bad) and np.any(np.abs(bad) <= abs(x_pk) * (1 + 1e-12)):
        # an increment up to the ultimate load did not converge: the ultimate is not a solution (verdict: unconverged)
        r.coupling = {"converged": False, "message": f"{int((np.abs(bad) <= abs(x_pk)).sum())} increment(s) up to "
                      "the ultimate load did not converge (secant iterations, even at 1/64 of a step)"}
        r.notes.append(r.coupling["message"] + ".")
    elif len(bad):
        r.notes.append(f"{len(bad)} increment(s) after the ultimate load did not converge even at 1/64 of a step "
                       "(the equilibrium path turns back: an unstable failure): the curve past the peak is approximate "
                       "there; the first-ply and ultimate values come from converged points.")
    if "stats" in z and len(np.asarray(z["stats"])) == 3 and int(np.asarray(z["stats"])[0]):
        it, cut, forced = (int(x) for x in np.asarray(z["stats"]))
        r.notes.append(f"{it} secant iterations, {cut} step halving(s), {forced} unconverged step(s) taken.")
    r.seconds = time.time() - t0
    return r


# ------------------------------------------------------------------------------------------ outputs
def numbers(r) -> dict:
    """First-ply and ultimate values of one result: driver, load and displacement."""
    cd = r.cdamage or {}
    if not cd:
        return {}
    cv = np.asarray(cd["curve"], float)
    x_fpf = float(cd["x_fpf"])
    pk = np.asarray(cd["peak"], float)
    # the largest load is the END of the load the user gave: the laminate did not fail (found 2026-12-21: that end
    # point was reported as the ultimate load, and both solvers agree on it)
    xm = abs(float(cd.get("x_max", 0) or 0))
    reached = bool(cd.get("reached", True)) and not (xm > 0 and abs(float(pk[0])) >= xm * (1 - 1e-9))
    return {"reached": reached, "fpf_reached": not (xm > 0 and abs(x_fpf) > xm * (1 + 1e-9)),
            "x_fpf": x_fpf, "P_fpf": x_fpf * float(cd["P1"]), "U_fpf": x_fpf * float(cd["U1"]),
            "x_ult": float(pk[0]), "P_ult": float(pk[1]), "U_ult": float(pk[2]), "n": len(cv)}


def key_outputs(study, r) -> dict:
    cd = getattr(r, "cdamage", None) or {}
    if not cd:
        return {}
    v = numbers(r)
    ctl = cd.get("control")
    out = {}
    if ctl == "coupon":
        out["first-ply failure: resultant (N/mm)"] = v["P_fpf"]
        out["first-ply failure: strain"] = v["U_fpf"]
        out["ultimate (last-ply) failure: resultant (N/mm)"] = v["P_ult"]
        out["strain at the ultimate load"] = v["U_ult"]
    elif ctl == "disp":
        out["first-ply failure: displacement (mm)"] = v["x_fpf"]
        out["first-ply failure: load (N)"] = v["P_fpf"]
        out["ultimate load (N)"] = v["P_ult"]
        out["displacement at the ultimate load (mm)"] = v["U_ult"]
    else:
        out["first-ply failure: load factor"] = v["x_fpf"]
        out["ultimate (last-ply) failure: load factor"] = v["P_ult"]
        out["displacement at the ultimate load (mm)"] = v["U_ult"]
    if not v["reached"]:
        out = {k: x for k, x in out.items() if "ultimate" not in k}
    return out


def summary(st) -> str:
    c = settings(st)
    bits = [METHODS.get(c["method"], c["method"]).split(" (")[0],
            "Hashin" if c["method"] == "cdm" else CRITERIA.get(c["criterion"], "").split(" (")[0],
            f"{c['softening']} softening" if c["method"] == "cdm" else "",
            f"viscosity {float(c['visc'] or 0):g}" if c["method"] == "cdm" and float(c["visc"] or 0) else "",
            {"load": "load control", "disp": f"displacement control to {c['x_max']:g} mm",
             "coupon": "laminate coupon N = (" + ", ".join(f"{x:g}" for x in c["N"]) + ") N/mm"}.get(c["control"], ""),
            f"cured with ΔT {float(c['dT'] or 0):g} °C" if float(c["dT"] or 0) else ""]
    return "Damage: " + ", ".join(b for b in bits if b)
