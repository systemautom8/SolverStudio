"""Design studies (P2): run a structural or shell study once per value of one parameter, every solver each time,
and tabulate the key outputs with each row's verdict; or search the parameter for a target output.

Parameters (keys):
  load:<i>               the i-th load's value (N, MPa, m/s^2 ... as the load)
  load:<i>:ambient       the ambient temperature of a convection load (°C)
  material:E / nu / density
  study:<name>           heat and thermal stress: conductivity, alpha (1e-6 / K), t_uniform, t_ref (°C)
  shell:t                shell thickness (mm)
  geometry:dims:<name>   a dimension of a built-in shape (box x / y / z, cylinder r / h ...)
  mesh_size              element size (mm): a mesh convergence sweep
CAD files have no dimensions to change here (their shape is the file's).
"""
from __future__ import annotations

import copy
import csv
import math
import os
import shutil
import time

import numpy as np

UNITS = {"force": "N", "pressure": "MPa", "gravity": "m/s²", "temperature": "°C", "heat_flux": "W",
         "convection": "W/m²K", "voltage": "V", "current": "A"}
SWEEP_TYPES = ("static", "frequency", "buckling", "thermal", "shell", "fatigue", "thermal_stress")
STRESS = "max von Mises stress (MPa)"
STRESS_FAR = "max von Mises stress away from the fixtures (MPa)"
AT_FIXTURE = "The largest stress is at the edge of a fixture."
# a row's verdict in words: the window, its summary and the CSV file
WORDS = {"verified": "VERIFIED", "disagree": "DISAGREE", "single": "single solver", "partial": "partly checked",
         "unconverged": "NOT CONVERGED", "flow": "flow not verified", None: "failed"}


def _analysis(study):
    """What is solved: the study's type, for a shell study its own analysis."""
    if study.type != "shell":
        return study.type
    from .shells import study as shs
    return shs.settings(study)["analysis"]


def parameters(study, geometry, bodies=None):
    """[(key, label, current value)] that this study's result depends on. bodies: the tags of the part's bodies.
    (Until 2026-12-25 a heat study offered Young's modulus and a frequency study its loads: every value gave the same
    result, each row VERIFIED; and a heat study did not offer its conductivity.)"""
    from .structural import model as sm
    from .structural.solvers import without_stale_ortho
    out, kind, heat = [], _analysis(study), study.type == "thermal"
    used = {"thermal": sm.THERMAL_LOADS, "thermal_stress": sm.MECH_LOADS + sm.THERMAL_LOADS + sm.ELECTRIC_LOADS}.get(
        study.type, sm.MECH_LOADS)
    if kind == "frequency" and not (study.type == "frequency" and study.prestress):
        used = ()
    names = [(ld.name or ld.kind.replace("_", " ").title()).split(" (")[0] for ld in study.loads]    # (as in the tree)
    for i, ld in enumerate(study.loads):
        if ld.kind not in used:
            continue
        nm = names[i] + (f" {names[:i + 1].count(names[i])}" if names.count(names[i]) > 1 else "")
        out.append((f"load:{i}", f"{nm}, factor on the flow's pressure" if ld.kind == "pressure_field" else
                    f"{nm} ({UNITS.get(ld.kind, '')})", float(ld.value)))
        if ld.kind == "convection":
            out.append((f"load:{i}:ambient", f"{nm}, ambient temperature (°C)", float(ld.value2)))
    # a body with a material of its own does not follow the study's: the label says so, and a material that no body is
    # made of is not offered
    own = {str(b) for b, m in (study.body_materials or {}).items() if m and m != study.material}
    who = f" of {(study.material or {}).get('name') or 'the main material'}, only the bodies made of it" if own else ""
    made = bodies is None or bool({str(b) for b in bodies} - own)
    mat = dict(study.material or {}) if made else {}
    # (until 2026-12-25 E, nu and the density of the material that a composite replaces were offered too: every value of
    # such a study gave the same result)
    comp = without_stale_ortho(study).ortho or {}
    if heat or comp:
        mat = {k: v for k, v in mat.items() if k == "density" and not float(comp.get("density", 0) or 0) > 0}
    weighs = kind == "frequency" or bool(comp) or (not heat and any(ld.kind == "gravity" for ld in study.loads)) or \
        (study.type in ("thermal", "thermal_stress") and study.transient)
    cp = (study.coupling or {}) if study.type == "thermal_stress" else {}
    if "E" in mat and not cp.get("E_table"):
        out.append(("material:E", f"Young's modulus E (GPa){who}", float(mat["E"])))
    if "nu" in mat:
        out.append(("material:nu", f"Poisson's ratio{who}", float(mat["nu"])))
    if "density" in mat and weighs:
        out.append(("material:density", f"Density (kg/m³){who}", float(mat["density"])))
    flows = any(ld.kind in sm.THERMAL_LOADS + sm.ELECTRIC_LOADS for ld in study.loads)
    if made and (heat or (study.type == "thermal_stress" and flows)):
        out.append(("study:conductivity", f"Thermal conductivity (W/m·K){who}", float(study.conductivity)))
    if study.type == "thermal_stress":
        if made and not cp.get("alpha_table"):
            out.append(("study:alpha", f"Thermal expansion (1e-6 / K){who}", float(study.alpha) * 1e6))
        if not flows:
            out.append(("study:t_uniform", "Uniform part temperature (°C)", float(study.t_uniform)))
        out.append(("study:t_ref", "Stress-free temperature (°C)", float(study.t_ref)))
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
        ld = st.loads[int(key.split(":")[1])]
        if key.endswith(":ambient"):
            ld.value2 = value
        else:
            ld.value = value
    elif key.startswith("material:"):
        # a body that carries a copy of the study's material follows it (until 2026-12-25 it kept the old value: in an
        # assembly whose bodies had all been given the same steel, every E gave the same result, VERIFIED)
        st.body_materials = {b: m for b, m in (st.body_materials or {}).items() if m != study.material}
        st.material = dict(st.material)
        st.material[key.split(":")[1]] = value
    elif key in ("study:conductivity", "study:alpha", "study:t_uniform", "study:t_ref"):
        setattr(st, key[6:], value * 1e-6 if key == "study:alpha" else value)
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


def refusal(study, key=""):
    """Why a design study cannot repeat this study's own Run (with this parameter), in plain words ("" = it can). Until
    2026-12-25 a study with a crack was swept on a mesh that knows no crack front, and one coupled to a flow without the
    flow's answer."""
    if study.type not in SWEEP_TYPES:
        return f"A design study runs {', '.join(SWEEP_TYPES).replace('_', ' ')} studies, not {study.type}."
    if study.type == "static" and study.crack:
        return ("This study has a crack. A design study does not make the fine mesh a crack needs, so its numbers "
                "would be wrong. Change the value in the study and press Run for each one.")
    if study.type == "static" and (study.fsi or {}).get("flow_project"):
        return ("This study is coupled to a flow in both directions. A design study would leave the flow out. Change "
                "the value in the study and press Run for each one.")
    if key.startswith("geometry:") and any(ld.kind == "pressure_field" for ld in study.loads):
        return ("The pressure on this part comes from a Flow study of the part as it is now. With another dimension "
                "the flow would be another one: change the part in both studies and run both again.")
    if study.type == "fatigue":
        from .structural import fatigue
        return " ".join(fatigue.issues(study))
    return ""


def bad_value(study, geometry, key, value):
    """Why the parameter cannot have this value, in plain words ("" = it can). (Until 2026-12-25 every number was
    solved: PROBE1)"""
    from ..core import dims
    v = float(value)
    if not math.isfinite(v):
        return "A value must be a number."
    above = {"material:E": "Young's modulus", "material:density": "The density", "shell:t": "The shell thickness",
             "study:conductivity": "The thermal conductivity", "mesh_size": "The element size"}
    if key in above and v <= 0:
        return f"{above[key]} must be above zero, not {v:g}."
    if key == "material:nu" and not 0 <= v <= 0.4999:
        return f"Poisson's ratio must be between 0 and 0.4999, not {v:g}."
    if key == "study:alpha" and v < 0:
        return f"The thermal expansion must not be negative ({v:g})."
    ld = study.loads[int(key.split(":")[1])] if key.startswith("load:") else None
    if (key in ("study:t_uniform", "study:t_ref") or key.endswith(":ambient") or
            (ld is not None and ld.kind == "temperature")) and v < -273.15:
        return f"No temperature is below -273.15 °C ({v:g})."
    if ld is not None and ld.kind == "convection" and not key.endswith(":ambient") and v <= 0:
        return f"The heat transfer coefficient must be above zero, not {v:g}."
    if ld is not None and v == 0 and _analysis(study) == "buckling" and \
            not any(o.value for o in study.loads if o is not ld):
        return "Without a load nothing can buckle: give a value other than 0."
    if key.startswith("geometry:dims:") and geometry.get("kind") in dims.NEED:
        d, name = dict(geometry["dims"]), key.split(":", 2)[2]
        d[name] = v
        why = dims.problem(geometry["kind"], [float(d[k]) for k in dims.NEED[geometry["kind"]]])
        if why:
            return f"Dimension {name} = {v:g} mm: {why}"
    return ""


def output_names(study):
    """The results a search can aim at, as model.key_outputs names them, and the stress of a study whose Results show
    one (_stresses). (2026-12-25: a study that had not been run offered "max von Mises stress (MPa)", which no static
    study returned: the search failed after two full solves.)"""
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
    if kind == "fatigue":
        from .structural import fatigue
        return fatigue.output_names(study) + ["max displacement (mm)"]
    stress = ([STRESS] + ([STRESS_FAR] if _may_clamp(study) else [])) if _has_stress(study) else []
    if kind == "thermal_stress":
        return ["max displacement (mm)"] + stress + ["max temperature (°C)", "min temperature (°C)"]
    from .structural import composite_failure
    first = kind == "static" and composite_failure.has_strengths(study.ortho)
    return ["max displacement (mm)"] + stress + ["reaction force (N)"] + (
        ["composite strength ratio (load factor at first failure)"] if first else [])


# ------------------------------------------------------------------------------------------------- stress
def _has_stress(study):
    """The von Mises stress of this study can be worked out and says how hard the material works: not for a composite
    (it fails by other rules: its strength ratio is offered), nor for hexahedra with a material per body
    (stress.study_stress knows one material there); shells and fatigue studies name their own."""
    from .structural.model import has_body_materials
    from .structural.solvers import without_stale_ortho
    return study.type in ("static", "contact", "thermal_stress") and not without_stale_ortho(study).ortho and \
        not (study.element == "hex" and has_body_materials(study))


def _may_clamp(study):
    """Some fixture can hold a face sideways too (a roller only stops the motion across it)."""
    return any(f.kind != "roller" for f in study.fixtures)


def _held(study, mesh, strip=None):
    """(distance of every node from the faces that a fixture also holds sideways or None, the strip beside them that is
    left out, the element size there; mm). At the edge of such a face the exact stress is infinite: what is computed
    there grows with every finer mesh. The strip is half the width of the face, at most a tenth of the part and never
    less than two elements (fatigue.weak_spot leaves out the same)."""
    from types import SimpleNamespace
    from scipy.spatial import cKDTree
    from .structural import fatigue, model as sm
    P, held, reach = np.asarray(mesh.nodes), [], 0.0
    for fx in study.fixtures:
        for f in fx.faces:
            n, r = fatigue.clamped(SimpleNamespace(fixtures=[sm.Fixture(fx.kind, [f])]), mesh)
            if len(n):
                held.append(int(f))
                reach = max(reach, r)
    if not held:
        return None, 0.0, 0.0
    t = mesh.face_tris(held)[:, :3]
    edge = float(np.mean(np.linalg.norm(P[t] - P[t[:, [1, 2, 0]]], axis=2)))
    reach = strip or max(2.0 * edge, min(reach, 0.1 * float(np.linalg.norm(P.max(0) - P.min(0)))))
    return cKDTree(P[mesh.face_all_nodes(held)]).query(P)[0], reach, edge


def _beyond(mesh, vm, dist, reach):
    """The largest value further than `reach` from the fixtures: at the nodes there and where the element edges cross
    the border (with the nodes alone the number would jump whenever a node moves across it)."""
    if getattr(mesh, "is_hex", False):
        g = np.abs(mesh.hex_ref[:, None] - mesh.hex_ref[None]).sum(axis=2)
        cells, pairs = mesh.hexes, np.argwhere(np.triu(np.abs(g - 1.0) < 1e-9))
    else:
        from .structural.stress import _EDGES
        cells = mesh.tets
        pairs = _EDGES if cells.shape[1] == 4 else [q for k, (a, b) in enumerate(_EDGES)
                                                    for q in ((a, 4 + k), (4 + k, b))]
    best = [float(vm[dist >= reach].max())] if (dist >= reach).any() else []
    for i, j in pairs:
        a, b = cells[:, i], cells[:, j]
        cut = (dist[a] < reach) != (dist[b] < reach)
        if cut.any():
            a, b = a[cut], b[cut]
            s = (reach - dist[a]) / (dist[b] - dist[a])
            best.append(float((vm[a] + s * (vm[b] - vm[a])).max()))
    return max(best) if best else float("nan")


def _uneven(study, mesh, disp, node):
    """How far the elements that meet at a node disagree about its stress, relative to their mean (fatigue.spot_error,
    also for bricks and for bodies with their own material)."""
    from .structural import model as sm, stress
    from .structural.fatigue import _size
    brick = getattr(mesh, "is_hex", False)
    cells, body = (mesh.hexes, mesh.hex_body) if brick else (mesh.tets, mesh.tet_body)
    at = np.flatnonzero((cells == node).any(axis=1))
    size, off = 0.0, 0.0
    for b in np.unique(body[at]):
        m, S = sm.body_material(study, b), []
        for c in cells[at[body[at] == b]]:
            one, E = np.arange(len(c))[None], m["E"] * 1000.0
            s = (stress.nodal_stress_hex(mesh.nodes[c], one, mesh.hex_ref, disp[c], E, m["nu"]) if brick else
                 stress.nodal_stress(mesh.nodes[c], one, disp[c], E, m["nu"]))[0]
            S.append(s[int(np.flatnonzero(c == node)[0])])
        S = np.array(S)
        mean = S.mean(axis=0)
        if float(_size(mean)) > size:
            size, off = float(_size(mean)), float(_size(S - mean).max()) / float(_size(mean))
    return off


def _stresses(study, mesh, results, strip=None):
    """({output: {solver: MPa}}, note, strip): the largest von Mises stress as the Results view draws it, the largest
    one away from the fixtures, what the user must know about them ("" = nothing) and the strip left out, mm. Until
    2026-12-25 "reach an allowed stress" was offered and no static or thermal stress study returned the number."""
    from .structural import stress
    out, note, judged = {STRESS: {}, STRESS_FAR: {}}, "", False
    dist, reach, edge = _held(study, mesh, strip)
    for r in results:
        hot = study.type == "thermal_stress"
        if r.disp is None or (hot and r.temp is None):
            continue
        # (two-way coupled: the solver's own stress, with E and the expansion at the local temperature)
        vm = np.asarray(r.vm, float) if r.coupling and r.vm is not None else stress.study_stress(
            study, mesh, r.disp, temp=r.temp if hot else None)[0]
        out[STRESS][r.solver] = float(vm.max())
        far = float(vm.max()) if dist is None else _beyond(mesh, vm, dist, reach)
        if _may_clamp(study) and math.isfinite(far):
            out[STRESS_FAR][r.solver] = far
        n = int(np.argmax(vm))
        if judged or vm[n] < 1e-6 * 1000.0 * float(study.material["E"]):         # (a part that is as good as unloaded)
            continue
        judged = True
        if dist is not None and dist[n] <= edge:
            note = (AT_FIXTURE + " No real clamp is perfectly stiff, and the stress "
                    "computed there grows with every finer mesh. ")
            note += (f"More than {reach:.3g} mm away from the fixtures the largest stress is {far:.4g} MPa."
                     if math.isfinite(far) else f"No point of the part is more than {reach:.3g} mm away from them.")
        else:
            off = _uneven(study, mesh, r.disp, n)
            if off > 0.05:
                note = (f"The elements that meet where the stress is largest differ by {off * 100:.0f} %. The mesh is "
                        "too coarse there, or the spot is a sharp inner corner, where the stress grows with every "
                        "finer mesh: use smaller elements, or model the real radius.")
    return {k: v for k, v in out.items() if v}, note, reach if dist is not None else None


# ------------------------------------------------------------------------------------------------- one value
def auto_size(geometry, workdir, study=None):
    """(element size, picking geometry) of the study's own Run: its size, or the workspace's Automatic one (a quarter of
    the smallest extent or 1/60 of the diagonal; shells, frames and layups have their own rule)."""
    from ..core import mesher
    t = mesher.run_mesher(geometry, "tess", 1.0, 0.3, os.path.join(workdir, "tess"))    # (as the workspace loads it)
    bb = t.nodes.max(0) - t.nodes.min(0)
    size = max(float(np.sort(bb)[0]) / 4, float(np.linalg.norm(bb)) / 60)
    if study is None:
        return size, t
    if study.mesh_size:
        return float(study.mesh_size), t
    if study.type == "shell":
        from .shells import study as shs
        s = shs.settings(study)
        return (shs.frame_auto_size(t) if s["kind"] == "frame" else shs.auto_size(t, s["faces"], s["t"]) or size), t
    from .structural import solvers
    if (study.ortho or {}).get("layup") and study.type in solvers.LAYUP_TYPES:
        from .structural import laminate
        size = laminate.auto_size(study.ortho, size)
    return size, t


def _too_fine(study, tess, size):
    """What the window says before Run about a mesh with too many elements ("" = nothing): here the size or the part has
    changed since that check."""
    from ..core import mesher
    limit, n, fit = mesher.MAX_TETS, 0.0, 0.0
    if study.type == "shell":                              # (six tetrahedra a shell element in the display mesh)
        from .shells import study as shs
        s = shs.settings(study)
        limit //= 6
        if s["kind"] != "frame" and s["faces"]:
            area = float(tess.face_area(s["faces"]))
            n, fit = area / size ** 2, (area / limit) ** 0.5
    elif not (study.ortho or {}).get("layup"):             # (laminate.issues counts the plies' own elements)
        n, fit = mesher.estimate_tets(tess, size), mesher.size_for(tess)
    if n <= limit:
        return ""
    return (f"An element size of {size:g} mm means about {n:,.0f} elements - more than this program will mesh and "
            f"solve ({limit:,}). Use {fit * 1.05:.3g} mm or larger.")


def run_once(study, geometry, workdir, names=None, log=None, disabled=(), mesh_dir=None, info=None):
    """Mesh and solve one study on every available solver (no window), on the mesh the study's own Run makes. Returns
    (mesh, results, verdict). mesh_dir: a folder whose mesh is used again when its settings are the same; info: a dict
    that takes the element size and the report of the adaptive refinement. (Until 2026-12-25 only the size, the order
    and the elements per circle were taken over: the mesher type, the smallest element, hexahedra, adaptive refinement
    and the cuts of a layup were not, so a design study solved another mesh than Run and its numbers did not have to
    match.)"""
    from ..core import mesher, sidebyside
    from .structural import model as sm, solvers
    from impactstudio.gui.panels import MeshControls            # (what a mesher type means: one place for all)
    why = refusal(study)
    if why:
        raise ValueError(why)
    os.makedirs(workdir, exist_ok=True)
    mesh_dir = mesh_dir or workdir
    st, geo = sm.effective_study(study, geometry)
    size, tess = auto_size(geometry, mesh_dir, st)
    if info is not None:
        info["size"] = size
    why = [_too_fine(st, tess, size)]
    if st.ortho and st.type in ("static", "frequency"):
        from .structural import laminate
        why += laminate.issues(st, tess, size)
    if any(why):
        raise ValueError(" ".join(w for w in why if w))
    mr, curv = MeshControls.gmsh_args(getattr(st, "mesher", "blended"), size, getattr(st, "mesh_min", 0.0),
                                      getattr(st, "mesh_circle", 12), 0.4)
    names = list(names or [n for n in solvers.available_for(st) if n not in disabled])
    if not names:                                          # (it ended as "single solver" without a result)
        raise ValueError("No solver that is installed and switched on can run this study.")
    if st.type == "shell":
        from .shells import study as shs, members as mem, run as shr
        s = shs.settings(st)
        m = shs.view_mesh(st, geo, size, os.path.join(mesh_dir, "mesh"), log=log, curvature=curv, min_ratio=mr)
        if getattr(m, "frame", False):
            import json
            with np.load(m.shell_data, allow_pickle=False) as z:
                d = {k: z[k] for k in z.files}
            for k in ("members", "conns", "bcs", "forces"):
                d[k] = json.loads(str(d[k]))
            d["conns"] = [np.asarray(c, int) for c in d["conns"]]
            mdl = mem.to_model(d, st.material, analysis=s["analysis"])
            unable = {n: shr.supports(n, mdl) for n in names}
            names = [n for n in names if not unable[n]]
            if not names:
                raise RuntimeError("No installed solver can run this frame: " +
                                   "; ".join(f"{n}: {w}" for n, w in unable.items()))
    elif getattr(st, "element", "tet") == "hex":
        from ..core import hexmesh
        m = hexmesh.run_hexmesher(geo, size, 0.4, os.path.join(mesh_dir, "mesh"))
    elif st.adaptive and st.type in ("static", "fatigue"):
        from .structural import adapt
        from .structural.convergence import PREFERRED
        a = adapt.refine(study, geometry, os.path.join(mesh_dir, "adaptive"), size,
                         solver=next((n for n in PREFERRED if n in names), names[0]),
                         target=st.adapt_target / 100.0, passes=st.adapt_passes, log=log)
        m = a["mesh"]
        if info is not None:
            info["adapt"] = {k: v for k, v in a.items() if k != "mesh"}
        if log:
            log("  " + a["text"])
    else:
        geo_m = geo
        if (st.ortho or {}).get("layup"):
            from .structural import laminate
            geo_m = laminate.geometry_with_layup(geo, st.ortho, tess.nodes)
        m = mesher.run_mesher(geo_m, "mesh2" if st.quadratic else "mesh", size, mr, os.path.join(mesh_dir, "mesh"),
                              curvature=curv)

    def solve(n):
        if log:
            log(f"  {n}...")
        return solvers.run(n, st, m, os.path.join(workdir, n.replace(" ", "_")))
    # as Run: side by side while memory allows, and a solver that fails is left out and named (until 2026-12-25 one
    # solver that failed took the whole value with it)
    res = sidebyside.run_all(names, solve, sidebyside.estimate_bytes(len(m.nodes)), log=log)
    return m, res, solvers.verdict(st, res)


def _judge(study, mesh, results, ver, info, strip=None):
    """What a row says about one solved value: Run's own numbers and verdict, the stress held to the same tolerance (Run
    does not compare it), and the remarks."""
    from ..core import agree
    from .structural import compare, model as sm, verdict_text
    st, _geo = sm.effective_study(study, {})
    status, names, table, worst = ver
    own = (compare.SHAPES, compare.CARRIED)                 # (rows that compare the solvers: not results of the part)
    outs = {k: {s: float(x) for s, x in zip(names, vals) if x is not None} for k, vals, _d in table if k not in own}
    outs = {k: v for k, v in outs.items() if v}
    apart = {k: d for k, _v, d in table if d is not None and k != compare.CARRIED and not (st.type == "fatigue" and "life" in k)}
    remarks, note = [], ""
    said = [t for warn, t in verdict_text.notes(st, ver, results) if warn]
    if _has_stress(st):
        more, note, strip = _stresses(st, mesh, results, strip)
        outs.update(more)
        floor = 1e-6 * 1000.0 * float(st.material["E"])          # MPa: round-off of an unloaded part is no disagreement
        tol = compare.STRESS
        for k, vals in more.items():
            if len(vals) > 1 and k not in apart:             # (the largest stress is judged by the verdict itself)
                apart[k] = agree.spread(vals.values(), max(floor, *(abs(x) for x in vals.values())))
                worst = max(worst, apart[k])
                if not apart[k] <= tol and status in ("verified", "partial"):
                    status = "disagree"
    elif st.type == "fatigue":
        from .structural import fatigue
        w = fatigue.weak_spot(st, mesh, results)
        if w and (w["clamped"] or w["error"] > 0.05):
            note = next((t for bad, t in fatigue.notes(st, mesh, results) if bad), "")
    flow = next((r.flow for r in results if getattr(r, "flow", None)), None)
    if status == "disagree" and compare.CARRIED in ver.look.bad:
        remarks += said[:1]                            # the supports do not carry the load
    elif status == "disagree" and apart:
        # every result that is over its limit, the largest difference first
        over = [k for k in apart if k in ver.look.bad or (
            k in (STRESS, STRESS_FAR) and k not in [row[0] for row in table] and not apart[k] <= compare.STRESS)]
        over = sorted(over or [max(apart, key=lambda q: apart[q])], key=lambda q: -apart[q])
        remarks.append("The solvers differ by " + ", ".join(f"{apart[k] * 100:.2g} % in {k}" for k in over[:4]) + ".")
    elif status == "partial":
        lone = [k for k, v, d in table if d is None and any(x is not None for x in v)]
        remarks.append(f"Only one solver gave {', '.join(lone)}." if lone else " ".join(said) if st.type != "fatigue" and said else
                       "The solvers' stresses agree, their lives do not: count on the shorter one.")
    elif flow and status in ("flow", "unconverged"):
        remarks.append(flow["why"])                    # the pressure comes from a flow that is not verified
    elif status == "unconverged":
        from .structural import multiphysics
        remarks += [f"{s.split(' ')[0]}: {m}." for s, m in multiphysics.not_converged(results)]
    if info.get("adapt") and info["adapt"]["status"] != "reached":
        remarks.append(info["adapt"]["text"] + ".")
    remarks += list(dict.fromkeys(n for r in results for n in (r.notes or []) if "did not finish" in n))
    return {"verdict": status, "worst": float(worst) if apart else None, "outputs": outs, "remarks": remarks,
            "stress_note": note, "strip": strip, "size": info.get("size"), "nodes": len(mesh.nodes),
            "adapt": info.get("adapt")}


def solve_value(study, geometry, key, value, folder, mesh_dir, log=None, disabled=(), names=None, strip=None):
    """The row of one value: {"value", "verdict", "worst", "outputs": {output: {solver: value}}, "error", "remarks",
    "stress_note", "seconds", ...}. A value that cannot be, or a run that fails, is a row that says why."""
    t0 = time.time()
    row = {"value": float(value), "verdict": None, "worst": None, "outputs": {}, "error": None, "remarks": [],
           "stress_note": ""}
    try:
        why = refusal(study, key) or bad_value(study, geometry, key, value)
        if why:
            raise ValueError(why)
        st, geo = apply(study, geometry, key, value)
        info = {}
        m, res, ver = run_once(st, geo, folder, names=names, log=log, disabled=disabled, mesh_dir=mesh_dir, info=info)
        row.update(_judge(st, m, res, ver, info, strip))
        shutil.rmtree(folder, ignore_errors=True)          # (its numbers are in the row; 50 real parts fill a disk)
    except Exception as e:  # noqa: BLE001 - one failed value does not end the study
        # (the last line alone, as until 2026-12-25, was a place in Kratos' source for a negative Young's modulus)
        t = [x.strip() for x in str(e).splitlines() if x.strip()] or [type(e).__name__]
        row["error"] = (t[0] if len(t) == 1 else f"{t[0]} {t[-1]}")[:300]
        if log:
            log(f"  failed: {row['error']}")
    row["seconds"] = time.time() - t0
    return row


def sweep(study, geometry, key, values, workdir, log=None, disabled=(), stop=None, label=None, on_row=None):
    """One row per value (solve_value). on_row(row): called as soon as a value is solved."""
    rows = []
    for i, v in enumerate(values):
        if stop is not None and stop():
            break
        if log:
            log(f"Value {i + 1} of {len(values)}: {label or key} = {v:g}")
        rows.append(solve_value(study, geometry, key, v, os.path.join(workdir, f"run{i + 1:03d}"), workdir, log=log,
                                disabled=disabled))
        if on_row is not None:
            on_row(rows[-1])
    return rows


def mean_output(row, output):
    """The mean over the solvers (nan = none gave it, inf = an unlimited life)."""
    v = [x for x in (row["outputs"].get(output) or {}).values() if x is not None and not math.isnan(x)]
    return float(np.mean(v)) if v else float("nan")


def unchanged(rows):
    """True when two or more different values gave the same results: the parameter does not matter in this study."""
    good = [r for r in rows if not r["error"] and r["outputs"]]
    if len({r["value"] for r in good}) < 2:
        return False
    for k in good[0]["outputs"]:
        v = [mean_output(r, k) for r in good]
        if not all(math.isfinite(x) for x in v) or max(v) - min(v) > 1e-6 * max(abs(x) for x in v):
            return False
    return True


# ------------------------------------------------------------------------------------------------- the search
def search_problem(study, geometry, key, lo, hi, output, target):
    """What is wrong with a search before it starts, in plain words ("" = nothing)."""
    if key == "mesh_size":
        return ("The element size does not change the part, only how exact its numbers are. Sweep it to see that, or "
                "run the Mesh Convergence Check.")
    if float(lo) == float(hi):
        return "Give two different values to search between: 'from' and 'to' are the same."
    for v in (lo, hi):
        why = bad_value(study, geometry, key, v)
        if why:
            return why
    if not math.isfinite(float(target)):
        return "The target must be a number."
    if float(target) <= 0 and not ("°C" in output or output.startswith(("buckling factor", "heat flow"))):
        return f"Give a target above zero ({output})."
    return ""


def find(study, geometry, key, lo, hi, output, target, workdir, tol=0.005, max_runs=12, log=None, disabled=(),
         label=None, on_row=None, mesh_check=True):
    """The value of the parameter between lo and hi at which `output` (the mean over the solvers) is `target`, within
    tol x |target|. Returns {"status", "text" (what came out, in plain words), "warnings", "value", "row", "others"
    (further values that reach the target too), "between" (the solved values next to the target), "rows" (every run),
    "sure" (found, and neither the mesh nor a clamped edge decides about it)}:
      found | unverified (reached, but the solvers do not confirm that run) | outside (not reached in the range) |
      no effect | runs (not close enough after max_runs) | failed (runs that failed stopped the search) | no result
    Secant steps, in logarithms where everything is positive: most results follow a power of a load, a stiffness or a
    dimension (deflection ~ 1 / t^3), a straight line there, so one or two steps do (on 1 / t^3 itself it took more than
    8, check_sweep W5). They stay between the two values around the target (weight), and halve that range when they do
    not close in."""
    what, rows, known, target = label or key, [], [], float(target)
    lo, hi = sorted((float(lo), float(hi)))
    why = refusal(study, key) or search_problem(study, geometry, key, lo, hi, output, target)
    if why:
        raise ValueError(why)
    logs = lo > 0 and target > 0
    to, back = (math.log, math.exp) if logs else (float, float)
    unit, warnings = abs(target) or 1.0, []

    def solve(x):
        """The output at x, None when the run failed."""
        if log:
            log(f"Run {len(rows) + 1}: {what} = {x:g}")
        r = solve_value(study, geometry, key, x, os.path.join(workdir, f"run{len(rows) + 1:03d}"), workdir, log=log,
                        disabled=disabled)
        r["run"] = len(rows) + 1
        rows.append(r)
        if on_row is not None:
            on_row(r)
        y = mean_output(r, output)
        if r["error"] or math.isnan(y):
            return None
        known.append((x, y))
        return y

    def f(y):                                              # 0 = on the target; the sign says on which side
        return y if math.isinf(y) else math.log(y / target) if logs and y > 0 else (y - target) / unit

    def hit(y):
        return abs(y - target) <= tol * unit

    def num(y):                                            # (a life of 1e12 only says that the count stopped there)
        return "unlimited" if "life" in output and y >= 1e12 else f"{y:.5g}"

    def end(status, text, row=None, **more):
        return dict({"status": status, "text": text, "rows": rows, "row": row, "value": row["value"] if row else None,
                     "others": [], "between": None, "warnings": warnings, "sure": False}, **more)

    def sound(r):
        """The solvers confirm the result searched for ("partly checked": something else came from one solver only)."""
        return r["verdict"] == "verified" or (r["verdict"] == "partial" and "life" not in output and
                                              len(r["outputs"][output]) > 1)

    def failures():
        bad = [r for r in rows if r["error"]]
        why = list(dict.fromkeys(r["error"] for r in bad))
        return (f"{len(bad)} of {len(rows)} runs failed (at {', '.join(format(r['value'], '.4g') for r in bad)}): "
                f"{'; '.join(why[:2])}")

    def beside(u, a, b):
        """(value, output) of a run at u, between a and b on the search's scale; None when it fails. A mesh that cannot
        be made at just this size can often be made a little beside it."""
        for s in (0.0, 0.1, -0.1):
            x = back(min(max(u + s * (b - a), a + 0.02 * (b - a)), b - 0.02 * (b - a)))
            y = solve(x)
            if y is not None:
                return x, y
        return None

    def weight(new, old):
        """How much less the end that stays counts when the other one moved twice in a row (Anderson and Bjorck 1973: from
        the bend of the curve; one half, Illinois, overshot on a hump and took two runs more)."""
        w = 1.0 - new / old if old and math.isfinite(new) and math.isfinite(old) else 0.0
        return w if w > 0 else 0.5

    def close_in(p, q, last):
        """Between two runs p and q (value, output) on both sides of the target, until run number `last`:
        ("hit" | "failed" | "runs", the two runs next to the target)."""
        side, widths, fp, fq = 0, [], f(p[1]), f(q[1])
        while len(rows) < last:
            a, b = to(p[0]), to(q[0])
            widths.append(b - a)
            if b - a <= 1e-4 * (1.0 if logs else hi - lo):
                break
            slow = len(widths) > 2 and widths[-1] > 0.5 * widths[-3]
            halve = slow or math.isinf(fp) or math.isinf(fq)
            new = beside(0.5 * (a + b) if halve else (a * fq - b * fp) / (fq - fp), a, b)
            if new is None:
                return "failed", p, q
            if hit(new[1]):
                return "hit", p, q
            g = f(new[1])
            if (new[1] > target) == (q[1] > target):
                q, fq, fp, side = new, g, fp * weight(g, fq) if side == -1 else fp, -1
            else:
                p, fp, fq, side = new, g, fq * weight(g, fp) if side == 1 else fq, 1
        return "runs", p, q

    # ---- both ends. One whose run fails is replaced once by the middle of the range
    ends = []
    for x in (lo, hi):
        y = solve(x)
        if not rows[-1]["error"] and output not in rows[-1]["outputs"]:      # said after one run, with what there is
            return end("no result", f"'{output}' is not a result of this study. It gives: "
                                    f"{', '.join(rows[-1]['outputs'])}.")
        ends.append((x, y))
    lost = [x for x, y in ends if y is None]
    if len(lost) == 1:
        x = back(0.5 * (to(lo) + to(hi)))
        warnings.append(f"The run at {lost[0]:.6g} failed ({next(r['error'] for r in rows if r['error'])}): the search "
                        f"went on from {x:.6g}.")
        ends = sorted([(x, y) for x, y in ends if y is not None] + [(x, solve(x))])
    if any(y is None for _x, y in ends):
        return end("failed", f"The search stopped: {failures()}.")
    p, q = ends
    pts, over = [p, q], []                                 # the runs so far; second solutions not closed in on

    def same():
        y = [v for _x, v in pts]
        return max(y) == min(y) or max(y) - min(y) <= 1e-6 * max(abs(v) for v in y)
    if (hit(p[1]) and hit(q[1]) and same()) or \
            (not hit(p[1]) and not hit(q[1]) and (p[1] > target) == (q[1] > target)):
        # both ends on one side of the target: the curve can still turn in between (until 2026-12-25 a search across two
        # solutions said that the target is not reached in that range). The middle, then up to three steps to the top or
        # the bottom of the curve
        a, b = to(p[0]), to(q[0])
        u = 0.5 * (a + b)
        for k in range(4):
            new = beside(u, a, b)
            if new is None:
                warnings.append(f"{failures()}. The target may be reached there.")
                break
            pts = sorted(pts + [new])
            i = min(range(len(pts)), key=lambda j: abs(f(pts[j][1])))
            if (new[1] > target) != (p[1] > target) or hit(new[1]) or i in (0, len(pts) - 1) or k == 3 or same():
                break
            (u0, g0), (u1, g1), (u2, g2) = [(to(x), f(y)) for x, y in pts[i - 1:i + 2]]
            den = (u1 - u0) * (g1 - g2) - (u1 - u2) * (g1 - g0)
            u = u1 - 0.5 * ((u1 - u0) ** 2 * (g1 - g2) - (u1 - u2) ** 2 * (g1 - g0)) / den if den else u1
            a, b = (u0, u1) if u < u1 else (u1, u2)
            if not a < u < b or abs(u - u1) < 0.05 * (u2 - u0):        # (nothing new there: the wider side instead)
                a, b = max(((u0, u1), (u1, u2)), key=lambda s: s[1] - s[0])
                u = 0.5 * (a + b)
        if same():                                         # (a target that every value reaches is no find either)
            return end("no effect", f"{what} does not change {output}: it is {num(p[1])} from {pts[0][0]:g} to "
                                    f"{pts[-1][0]:g}. Choose another parameter or another result.")
    for s, t in [(s, t) for s, t in zip(pts, pts[1:]) if not hit(s[1]) and not hit(t[1])]:
        if (s[1] > target) != (t[1] > target):
            got = close_in(s, t, max(max_runs, len(rows) + 6))
            over += [got] if got[0] != "hit" else []
    done, last = [], False                                 # the values that reach it; neighbours are one answer
    for x, y in sorted(known):
        if hit(y) and last:
            done[-1] = min(done[-1], (abs(y - target), x))
        elif hit(y):
            done.append((abs(y - target), x))
        last = hit(y)
    if done:
        done = [x for _d, x in done]
        hits = [next(r for r in rows if r["value"] == x and not r["error"]) for x in done]
        r = next((h for h in hits if not sound(h)), hits[0])
        reached = f"{mean_output(r, output):.6g}"
        if not sound(r):
            do = ("Switch on a second solver (Solvers) and search again." if r["verdict"] == "single" else
                  "Do not use it until the cause is found.")
            return end("unverified", f"{what} = {r['value']:.6g} gives {output} = {reached} (target {target:g}), but "
                       f"that run is not verified ({WORDS.get(r['verdict'], r['verdict'])}). {do}", r,
                       warnings=warnings + r["remarks"])
        text = f"Found {what} = {r['value']:.6g} for {output} = {target:g} (reached: {reached})."
        if len(done) > 1:
            text = (f"Found {len(done)} values of {what} for {output} = {target:g}: "
                    f"{' and '.join(format(x, '.6g') for x in done)}. Take the one that suits the part.")
        for _k, s, t in over:
            warnings.append(f"The target is reached once more between {s[0]:.6g} and {t[0]:.6g}: search there for that "
                            "value.")
        d = np.diff([y for _x, y in sorted(known) if math.isfinite(y)])
        d = d[np.abs(d) > 2 * tol * unit]
        if len(done) == 1 and not over and (d > 0).any() and (d < 0).any():
            warnings.append(f"{output} does not rise or fall steadily in this range: other values may reach the target "
                            "too (see the chart).")
        sure, on_stress = not warnings, any(w in output for w in ("Mises", "life", "safety"))
        for h in hits:
            note = h["stress_note"] if on_stress else ""
            if output == STRESS_FAR and note.startswith(AT_FIXTURE):
                note = ""                                 # (that place is what this result leaves out)
            for w in h["remarks"] + ([note] if note else []):
                sure = False
                warnings += [w] if w not in warnings else []
        if output == STRESS_FAR and r.get("strip"):
            warnings.append(f"The {r['strip']:.3g} mm beside the fixtures are left out: judge the support itself "
                            "separately.")
        if mesh_check:
            fine, said = _mesh_matters(study, geometry, key, r, output, workdir, log)
            sure = sure and fine
            warnings.append(said)
        return end("found", text, r, others=done[1:], sure=sure)
    if over:
        kind, s, t = over[0]
        where = f"The target lies between {s[0]:.6g} (gives {num(s[1])}) and {t[0]:.6g} (gives {num(t[1])})"
        if kind == "failed":
            return end("failed", f"The search stopped: {failures()}. {where}.", between=(s, t))
        text = f"Not found within {len(rows)} runs. {where}: search again between these two."
        if to(t[0]) - to(s[0]) < 0.01 * (1.0 if logs else hi - lo):
            text = (f"No value gives exactly {target:g}. {where}: the result jumps there, most often because the mesh "
                    "changes.")
        return end("runs", text, value=min((s, t), key=lambda e: abs(f(e[1])))[0], between=(s, t))
    # ---- the target is not reached
    i = min(range(len(pts)), key=lambda j: abs(f(pts[j][1])))
    text = (f"{output} does not reach {target:g} between {pts[0][0]:g} and {pts[-1][0]:g}. The closest is "
            f"{num(pts[i][1])} at {pts[i][0]:.6g}.")
    if i in (0, len(pts) - 1):                             # a hint where to look: the end of the curve made longer
        (x0, y0), (x1, y1) = pts[i], pts[1 if i == 0 else -2]
        if math.isfinite(f(y1)) and f(y0) != f(y1):
            u = to(x0) - f(y0) * (to(x1) - to(x0)) / (f(y1) - f(y0))
            if abs(u - to(x0)) < (3.0 if logs else 20.0 * (hi - lo)) and not lo <= back(u) <= hi and \
                    not bad_value(study, geometry, key, back(u)):
                text += f" Going on like this it would be reached near {back(u):.3g}: widen the range."
    return end("outside", text)


def _mesh_matters(study, geometry, key, row, output, workdir, log=None):
    """(True = small enough, what the element size does to the value found): its result once more, with one solver and
    elements 1.5 times larger (adaptive refinement: on the mesh before the last). A search closes in on the target
    within 0.5 % whatever the mesh; this says whether the mesh is good for that."""
    from .structural.convergence import PREFERRED
    old = new = None
    if row.get("adapt"):
        h = [p["outputs"].get(output) for p in row["adapt"]["history"]]
        old, new, how = h[-1], h[-2] if len(h) > 1 else None, "On the mesh before the last refinement"
    else:
        have = row["outputs"][output]
        one = next((n for n in PREFERRED if n in have), next(iter(have)))
        st, geo = apply(study, geometry, key, row["value"])
        if log:
            log(f"The value found once more: {one}, elements 1.5 times larger")
        r = solve_value(st, geo, "mesh_size", 1.5 * row["size"], os.path.join(workdir, "coarse_run"),
                        os.path.join(workdir, "coarse"), log=log, names=[one], strip=row.get("strip"))
        old, new, how = have[one], (r["outputs"].get(output) or {}).get(one), "With elements 1.5 times larger"
    if not old or new is None or not math.isfinite(old) or not math.isfinite(new):
        return False, ("How much the element size matters could not be checked: put the value into the study and run "
                       "its Mesh Convergence Check.")
    d = (new - old) / abs(old)
    fine = abs(d) <= (0.2 if "life" in output else 0.02)   # (a life moves about ten times as much as its stress)
    return fine, (f"{how} the result at this value is {abs(d) * 100:.2g} % {'higher' if d > 0 else 'lower'}." +
                  ("" if fine else " The element size still matters: use smaller elements and search again."))


def search(study, geometry, key, lo, hi, output, target, workdir, tol=0.005, max_runs=12, log=None, disabled=()):
    """find() for scripts: (value, rows of every run, converged). RuntimeError when there is no such value."""
    r = find(study, geometry, key, lo, hi, output, target, workdir, tol=tol, max_runs=max_runs, log=log,
             disabled=disabled, mesh_check=False)
    if r["status"] in ("found", "unverified", "runs"):
        return r["value"], r["rows"], r["status"] != "runs"
    raise RuntimeError(r["text"])


def write_csv(rows, key, path, label=None, found=None):
    """One line per value: its verdict in words, every solver's results, the remarks. found: what find() returned."""
    outs = sorted({k for r in rows for k in r["outputs"]})
    solvers = sorted({s for r in rows for o in r["outputs"].values() for s in o})
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:          # (with its mark: Excel shows ° then)
        w = csv.writer(fh)
        w.writerow([label or key, "verdict", "largest difference between the solvers (%)"] +
                   [f"{o} [{s}]" for o in outs for s in solvers] + ["remarks", "error"])
        for r in rows:
            notes = list(r.get("remarks") or []) + ([r["stress_note"]] if r.get("stress_note") else [])
            if found and found.get("row") is r:
                notes = [found["text"]] + found["warnings"]
            w.writerow([r["value"], WORDS.get(r["verdict"], r["verdict"]),
                        "" if r["worst"] is None else f"{r['worst'] * 100:.3g}"] +
                       [r["outputs"].get(o, {}).get(s, "") for o in outs for s in solvers] +
                       [" ".join(notes), r["error"] or ""])
    return path
