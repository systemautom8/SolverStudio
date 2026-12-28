"""Design studies (P2): run a structural or shell study once per value of one parameter, every solver each time,
and tabulate the key outputs with each row's verdict; or search the parameter for a target output.

Parameters (keys):
  load:<i>               the i-th load's value (N, MPa, m/s^2 ... as the load)
  material:E / nu / density
  shell:t                shell thickness (mm)
  geometry:dims:<name>   a dimension of a built-in shape (box x / y / z, cylinder r / h ...)
  mesh_size              element size (mm): a mesh convergence sweep
CAD files have no dimensions to change here (their shape is the file's).
"""
from __future__ import annotations

import copy
import csv
import os
import time

import numpy as np

UNITS = {"force": "N", "pressure": "MPa", "gravity": "m/s²", "temperature": "°C", "heat_flux": "W",
         "convection": "W/m²K", "voltage": "V", "current": "A"}
SWEEP_TYPES = ("static", "frequency", "buckling", "thermal", "shell", "fatigue", "thermal_stress")


def parameters(study, geometry):
    """[(key, label, current value)] that this study can sweep."""
    out = []
    for i, ld in enumerate(study.loads):
        out.append((f"load:{i}", f"{ld.name or ld.kind.title()} ({UNITS.get(ld.kind, '')})", float(ld.value)))
    # (until 2026-12-25 E, nu and the density of the material that a composite replaces were offered too: every value of
    # such a study gave the same result)
    from .structural.solvers import without_stale_ortho
    comp = without_stale_ortho(study).ortho or {}
    mat = {} if comp else study.material or {}
    if comp and not float(comp.get("density", 0) or 0) > 0:
        mat = {k: v for k, v in (study.material or {}).items() if k == "density"}
    if "E" in mat:
        out.append(("material:E", "Young's modulus E (GPa)", float(mat["E"])))
    if "nu" in mat:
        out.append(("material:nu", "Poisson's ratio", float(mat["nu"])))
    if "density" in mat:
        out.append(("material:density", "Density (kg/m³)", float(mat["density"])))
    if study.type == "shell":
        s = study.shell or {}
        if s.get("kind", "shell") == "shell" and s.get("t"):
            out.append(("shell:t", "Shell thickness (mm)", float(s["t"])))
    if geometry.get("kind") not in (None, "file", "parts") and geometry.get("dims"):
        for k, v in geometry["dims"].items():
            if isinstance(v, (int, float)):
                out.append((f"geometry:dims:{k}", f"Dimension {k} (mm)", float(v)))
    out.append(("mesh_size", "Element size (mm)", float(study.mesh_size or 0.0)))
    return out


def apply(study, geometry, key, value):
    """Copies of (study, geometry) with the parameter set to value."""
    st, geo = copy.deepcopy(study), copy.deepcopy(geometry)
    value = float(value)
    if key.startswith("load:"):
        st.loads[int(key.split(":")[1])].value = value
    elif key.startswith("material:"):
        st.material = dict(st.material)
        st.material[key.split(":")[1]] = value
    elif key == "shell:t":
        st.shell = dict(st.shell or {}, t=value)
    elif key.startswith("geometry:dims:"):
        geo["dims"] = dict(geo["dims"])
        geo["dims"][key.split(":", 2)[2]] = value
    elif key == "mesh_size":
        st.mesh_size = value
    else:
        raise ValueError(f"unknown parameter {key}")
    return st, geo


def refusal(study):
    """Why a design study cannot repeat this study's own Run, in plain words ("" = it can). Until 2026-12-25 a study
    with a crack was swept on a mesh that knows no crack front, and one coupled to a flow without the flow's answer."""
    if study.type not in SWEEP_TYPES:
        return f"A design study runs {', '.join(SWEEP_TYPES).replace('_', ' ')} studies, not {study.type}."
    if study.type == "static" and study.crack:
        return ("This study has a crack. A design study does not make the fine mesh a crack needs, so its numbers "
                "would be wrong. Change the value in the study and press Run for each one.")
    if study.type == "static" and (study.fsi or {}).get("flow_project"):
        return ("This study is coupled to a flow in both directions. A design study would leave the flow out. Change "
                "the value in the study and press Run for each one.")
    if study.type == "fatigue":
        from .structural import fatigue
        return " ".join(fatigue.issues(study))
    return ""


def output_names(study):
    """The results a search can aim at, as model.key_outputs names them. (2026-12-25: a study that had not been run
    offered "max von Mises stress (MPa)", which no static study returns: the search failed after two full solves.)"""
    kind, n = study.type, study.n_modes
    if kind == "shell":
        from .shells import study as shs
        s = shs.settings(study)
        kind, n = "shell " + s["analysis"], s["n_modes"]
    if kind.endswith("frequency"):
        return [f"mode {i + 1} (Hz)" for i in range(int(n))]
    if kind.endswith("buckling"):
        return [f"buckling factor {i + 1}" for i in range(int(n))]
    if kind.startswith("shell"):
        return ["max displacement (mm)", "max von Mises stress on the faces (MPa)"]
    if kind == "thermal":
        return ["max temperature (°C)", "min temperature (°C)", "heat flow (W)"]
    if kind == "thermal_stress":
        return ["max displacement (mm)", "max temperature (°C)", "min temperature (°C)"]
    if kind == "fatigue":
        from .structural import fatigue
        return fatigue.output_names(study) + ["max displacement (mm)"]
    from .structural import composite_failure
    first = kind == "static" and composite_failure.has_strengths(study.ortho)
    return ["max displacement (mm)", "reaction force (N)"] + (
        ["composite strength ratio (load factor at first failure)"] if first else [])


def auto_size(geometry, workdir):
    """The workspace's Automatic element size (a quarter of the smallest extent or 1/60 of the diagonal)."""
    from ..core import mesher
    t = mesher.run_mesher(geometry, "tess", 1.0, 0.3, os.path.join(workdir, "tess"))    # (as the workspace loads it)
    bb = t.nodes.max(0) - t.nodes.min(0)
    return max(float(np.sort(bb)[0]) / 4, float(np.linalg.norm(bb)) / 60), t


def run_once(study, geometry, workdir, names=None, log=None, disabled=()):
    """Mesh and solve one study on every available solver (no window), on the mesh the study's own Run makes. Returns
    (mesh, results, verdict). (Until 2026-12-25 only the size, the order and the elements per circle were taken over:
    the mesher type, the smallest element, hexahedra, adaptive refinement and the cuts of a layup were not, so a
    design study solved another mesh than Run and its numbers did not have to match.)"""
    from ..core import mesher
    from .structural import model as sm, solvers
    from impactstudio.gui.panels import MeshControls            # (what a mesher type means: one place for all)
    why = refusal(study)
    if why:
        raise ValueError(why)
    os.makedirs(workdir, exist_ok=True)
    st, geo = sm.effective_study(study, geometry)
    size, tess = auto_size(geo, workdir)
    if st.mesh_size:
        size = st.mesh_size
    mr, curv = MeshControls.gmsh_args(getattr(st, "mesher", "blended"), size, getattr(st, "mesh_min", 0.0),
                                      getattr(st, "mesh_circle", 12), 0.4)
    names = list(names or [n for n in solvers.available_for(st) if n not in disabled])
    if st.type == "shell":
        from .shells import study as shs, members as mem, run as shr
        s = shs.settings(st)
        if not st.mesh_size:
            size = shs.frame_auto_size(tess) if s["kind"] == "frame" else (shs.auto_size(tess, s["faces"], s["t"])
                                                                         or size)
            mr, curv = MeshControls.gmsh_args(getattr(st, "mesher", "blended"), size, getattr(st, "mesh_min", 0.0),
                                              getattr(st, "mesh_circle", 12), 0.4)
        m = shs.view_mesh(st, geo, size, os.path.join(workdir, "mesh"), log=log, curvature=curv, min_ratio=mr)
        if getattr(m, "frame", False):
            import json
            z = np.load(m.shell_data, allow_pickle=False)
            d = {k: z[k] for k in z.files}
            for k in ("members", "conns", "bcs", "forces"):
                d[k] = json.loads(str(d[k]))
            d["conns"] = [np.asarray(c, int) for c in d["conns"]]
            mdl = mem.to_model(d, st.material, analysis=s["analysis"])
            names = [n for n in names if not shr.supports(n, mdl)]
    elif getattr(st, "element", "tet") == "hex":
        from ..core import hexmesh
        m = hexmesh.run_hexmesher(geo, size, 0.4, os.path.join(workdir, "mesh"))
    elif st.adaptive and st.type in ("static", "fatigue"):
        from .structural import adapt
        from .structural.convergence import PREFERRED
        a = adapt.refine(study, geometry, os.path.join(workdir, "adaptive"), size,
                         solver=next((n for n in PREFERRED if n in names), names[0] if names else None),
                         target=st.adapt_target / 100.0, passes=st.adapt_passes, log=log)
        m = a["mesh"]
        if log:
            log("  " + a["text"])
    else:
        geo_m = geo
        if (st.ortho or {}).get("layup"):
            from .structural import laminate
            geo_m = laminate.geometry_with_layup(geo, st.ortho, tess.nodes)
            if not st.mesh_size:
                size = laminate.auto_size(st.ortho, size)
        m = mesher.run_mesher(geo_m, "mesh2" if st.quadratic else "mesh", size, mr, os.path.join(workdir, "mesh"),
                              curvature=curv)
    res = []
    for n in names:
        if log:
            log(f"  {n}...")
        res.append(solvers.run(n, st, m, os.path.join(workdir, n.replace(" ", "_"))))
    return m, res, solvers.verdict(st, res)


def sweep(study, geometry, key, values, workdir, log=None, disabled=(), stop=None, label=None):
    """One row per value: {"value", "verdict", "worst", "outputs": {output: {solver: value}}, "seconds", "error"}."""
    from .structural.model import key_outputs
    rows = []
    for i, v in enumerate(values):
        if stop is not None and stop():
            break
        t0 = time.time()
        st, geo = apply(study, geometry, key, v)
        if log:
            log(f"Value {i + 1} of {len(values)}: {label or key} = {v:g}")
        row = {"value": float(v), "verdict": None, "worst": None, "outputs": {}, "error": None}
        try:
            _m, res, ver = run_once(st, geo, os.path.join(workdir, f"run{i + 1:03d}"), log=log, disabled=disabled)
            row["verdict"], row["worst"] = ver[0], float(ver[3])
            for r in res:
                for k, x in key_outputs(st, r).items():
                    row["outputs"].setdefault(k, {})[r.solver] = float(x)
        except Exception as e:  # noqa: BLE001 - one failed value does not end the sweep
            row["error"] = str(e).splitlines()[-1][:300] if str(e) else type(e).__name__
            if log:
                log(f"  failed: {row['error']}")
        row["seconds"] = time.time() - t0
        rows.append(row)
    return rows


def mean_output(row, output):
    v = [x for x in (row["outputs"].get(output) or {}).values() if x is not None and np.isfinite(x)]
    return float(np.mean(v)) if v else float("nan")


def search(study, geometry, key, lo, hi, output, target, workdir, tol=0.005, max_runs=12, log=None, disabled=()):
    """The parameter value where `output` (mean over the solvers) equals `target`, between lo and hi (the output must
    cross the target there). Secant steps kept inside the bracket (Illinois), stopping when the output is within
    tol x |target| or after max_runs solves. Returns (value, rows of every solve, converged)."""
    rows = []
    # in logarithms when the parameter and the target are positive: most structural outputs are power laws of a
    # load, a stiffness or a dimension (deflection ~ 1 / t^3), which are straight lines there; the secant then lands
    # in one or two steps (straight-line steps on 1 / t^3 needed more than 8, check_sweep W5)
    logs = lo > 0 and hi > 0 and target > 0

    def g(xr):
        r = sweep(study, geometry, key, [xr], os.path.join(workdir, f"s{len(rows) + 1:02d}"), log=log,
                  disabled=disabled)[0]
        r["run"] = len(rows) + 1
        rows.append(r)
        if r["error"]:
            raise RuntimeError(f"{key} = {xr:g}: {r['error']}")
        return mean_output(r, output)
    ya = g(float(lo))
    if not (rows[-1]["outputs"].get(output)):               # said after one solve, with the names there are
        raise RuntimeError(f"'{output}' is not a result of this study. It gives: {', '.join(rows[-1]['outputs'])}.")
    yb = g(float(hi))
    if not (np.isfinite(ya) and np.isfinite(yb)):
        raise RuntimeError(f"'{output}' has no usable value at one end of the range")
    # a zero or negative output has no logarithm: straight-line steps then (it was reported as "not an output of this
    # study" - review 2026-12-24)
    logs = logs and ya > 0 and yb > 0

    def tr(y):
        return float(np.log(max(y, 1e-300 * target) / target)) if logs else y - target

    def f(x):
        return tr(g(float(np.exp(x)) if logs else x))
    if logs:
        lo, hi = float(np.log(lo)), float(np.log(hi))
        tol = float(np.log1p(tol))
        target_scale = 1.0
    else:
        target_scale = abs(target)
    fa, fb = tr(ya), tr(yb)
    if fa * fb > 0:
        raise RuntimeError(f"'{output}' does not reach {target:g} in that range of the parameter")
    a, b, side = lo, hi, 0
    x = a
    for _ in range(max_runs - 2):
        x = (a * fb - b * fa) / (fb - fa)
        fx = f(x)
        if abs(fx) <= tol * target_scale:
            return (float(np.exp(x)) if logs else x), rows, True
        if fx * fb > 0:
            b, fb = x, fx
            if side == -1:
                fa /= 2
            side = -1
        else:
            a, fa = x, fx
            if side == 1:
                fb /= 2
            side = 1
    return (float(np.exp(x)) if logs else x), rows, False


def write_csv(rows, key, path):
    outs = sorted({k for r in rows for k in r["outputs"]})
    solvers = sorted({s for r in rows for o in r["outputs"].values() for s in o})
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:          # (with its mark: Excel shows ° then)
        w = csv.writer(fh)
        w.writerow([key, "verdict"] + [f"{o} [{s}]" for o in outs for s in solvers] + ["error"])
        for r in rows:
            w.writerow([r["value"], r["verdict"] or ""] +
                       [r["outputs"].get(o, {}).get(s, "") for o in outs for s in solvers] + [r["error"] or ""])
    return path
