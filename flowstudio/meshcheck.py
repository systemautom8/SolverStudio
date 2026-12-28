"""How far a flow result still depends on its mesh: the study is solved once more with every cell twice as large, and the
difference is shown beside the results. (Compressible gas since later the same day: gas_notes.judged.)

Halving the cells would cost eight times the run; doubling them costs an eighth. The error of a mesh falls with a power of
the cell size, E(2h) = 2^p E(h), so the difference of the two runs is (2^p - 1) times the error left on the finer one: that
error itself for a first-order method (p = 1), three times it for a second-order one (p = 2). The difference is therefore an
upper estimate of what the mesh still costs - of the mesh only, not of the turbulence model or the set-up. (Roache's grid
convergence index for two meshes, safety factor 3 with p = 2, gives the same number.) tests/bench_flow_mesh.py compares it
with the true error on flows whose answer is known.

One number has no value that finer meshes approach: the pressure on an inlet where the even inflow meets the wall at rest. At
that edge the flow is Stokes flow in a corner of 90 degrees between a plane that moves and one that does not; its stream
function is U r (B sin t + C t cos t + D t sin t) with C = 1 / (pi^2 / 4 - 1), D = C pi / 2, B = -C (the four conditions on the two
planes), its pressure on the inlet plane 2 D mu U / r. The average over the inlet therefore grows by RIM mu U P / A (P: length of
the edge, A: area) with every halving of the cells, without end. Beside the friction of a long part that is nothing; in a slow
flow through a short one it is most of what the check sees (pipe of 3 diameters at Re 1: 5 to 7 % at every level from 2 to 4,
measured 2026-12-25), and "raise the mesh level" was the wrong advice.

Added 2026-12-25: until then nothing told the user how wrong a coarse level is.
"""
from __future__ import annotations

import copy
import json
import math
import os
import shutil

import numpy as np

from . import checks, foam, pipeline, results

FACTOR = 2.0            # cell size of the second run / cell size of the study
LIMIT = 0.05            # more change than this: the mesh is too coarse (the tolerance of the SU2 cross-check)
RIM = 2.0 * math.log(2.0) * (math.pi / 2) / (math.pi ** 2 / 4 - 1)      # 1.484, see above
FILE = "mesh_check.json"
FOLDER = "meshcheck"


def coarser(study):
    """The study with every cell FACTOR times larger (background, refined walls and narrow passages alike)."""
    st = copy.deepcopy(study)
    st.mesh._coarsen = FACTOR * float(getattr(study.mesh, "_coarsen", 1.0))
    return st


def wanted(study) -> tuple:
    """(True, '') when the check runs after this study's solution, else (False, why not)."""
    if not getattr(study.mesh, "check", True):
        return False, "switched off in the Mesh panel"
    return True, ""


class _Goals(results.Results):
    """The goal table of a finished liquid run from its histories (pressures, flow rates, forces), without its fields."""

    def __init__(self, workdir, study):
        self.workdir, self.study, self.gas = workdir, study, None
        self.rho = study.fluid_obj().density
        self.unsettled = os.path.exists(os.path.join(workdir, foam.UNSETTLED))


def judged(study, workdir) -> dict:
    """The results the mesh is judged by: {name: (value, scale, unit)}. Flow rates given at the inlets say nothing about
    the mesh; how the flow divides over several outlets does. Forces: the drag, and the lift against the drag."""
    if getattr(study, "gas", None) is not None and study.gas.enabled:
        from . import gas_notes
        return gas_notes.judged(study, workdir)
    r = _Goals(workdir, study)
    # (the names may carry a remark in brackets: "Drag force (without the Ideal faces)")
    g = {n.split(" (")[0]: float(v) for n, v, _u in r.goal_table(None)}
    out = {}
    if study.type == "external":
        if "Drag force" in g:
            drag, lift = g["Drag force"], g.get("Lift force", 0.0)
            out["Drag force"] = (drag, abs(drag), "N")
            if abs(lift) > 0.02 * abs(drag):
                out["Lift force"] = (lift, max(abs(lift), abs(drag)), "N")
        return out
    if "Pressure drop" in g:
        out["Pressure drop"] = (g["Pressure drop"], abs(g["Pressure drop"]), "Pa")
    free = [(i, b) for i, b in enumerate(study.boundaries) if b.kind == "outlet_pressure"]
    if len(free) > 1:
        q = {i: abs(r.flow_rate(f"bc{i}")) for i, _b in free}
        total = sum(q.values())
        for i, b in free:
            out[f"Flow through {b.name or f'outlet {i + 1}'}"] = (q[i] * 60000.0, total * 60000.0, "L/min")
    return out


def compare(study, workdir, coarse_dir) -> dict:
    """{"status": "fine" | "coarse" | "unsettled" | "none", "worst": largest change, "rows": [[name, unit, value on the
    study's mesh, value with cells twice as large, change]]}"""
    a, b = judged(study, workdir), judged(study, coarse_dir)
    rows, worst = [], 0.0
    for k in a:
        if k not in b or not np.isfinite([a[k][0], b[k][0]]).all():
            continue
        d = abs(b[k][0] - a[k][0]) / max(a[k][1], 1e-300)
        worst = max(worst, d)
        rows.append([k, a[k][2], float(a[k][0]), float(b[k][0]), float(d)])
    loose = any(os.path.exists(os.path.join(d, foam.UNSETTLED)) for d in (workdir, coarse_dir))
    status = "none" if not rows else "coarse" if worst > LIMIT else "unsettled" if loose else "fine"
    return {"status": status, "worst": float(worst), "rows": rows}


def rim_share(study, plan, d) -> float:
    """How much of the change of the pressure drop the edge of the inlets explains (0 to 1), from the formula above."""
    row = next((r for r in d["rows"] if r[0] == "Pressure drop"), None)
    if row is None or study.type != "internal" or (study.gas is not None and study.gas.enabled) or not plan.get("D_in_m"):
        return 0.0
    u, size = float(plan["U"]), float(plan["D_in_m"])
    grows = RIM * study.fluid_obj().apparent_viscosity(8.0 * u / size) * u * 4.0 / size        # Pa per halving
    return float(min(grows / max(abs(row[2] - row[3]), 1e-300), 1.0))


def run(study, workdir, install, tess=None, on_line=None, keep=False) -> dict:
    """Solve the study again on the coarser mesh in <workdir>/meshcheck (in the calling thread) and compare. The folder is
    removed afterwards; the numbers stay in mesh_check.json beside the results. keep: leave the folder (tests)."""
    st = coarser(study)
    wd = os.path.join(workdir, FOLDER)
    got = {}
    try:
        surf, pl, n = pipeline.prepare(st, wd, install, tess=tess)
        job = pipeline.make_job(st, wd, install, n, on_line=on_line, on_done=lambda ok, m: got.update(ok=ok, msg=m))
        job._run()
        if not got.get("ok"):
            raise RuntimeError(got.get("msg", "the run did not finish"))
        d = compare(study, workdir, wd)
        d.update(cells=job.cells, cell_mm=float(pl["cell_mm"]), rim=rim_share(study, pl, d))
    finally:
        if not keep:
            shutil.rmtree(wd, ignore_errors=True)
    save(d, workdir)
    return d


def save(d, workdir):
    try:
        with open(os.path.join(workdir, FILE), "w", encoding="utf-8") as fh:
            json.dump(d, fh)
    except OSError:
        pass


def forget(workdir):
    """A new run starts: the last run's check no longer belongs to it."""
    try:
        os.remove(os.path.join(workdir, FILE))
    except OSError:
        pass


def load(workdir):
    try:
        with open(os.path.join(workdir, FILE), encoding="utf-8") as fh:
            d = json.load(fh)
        return d if isinstance(d, dict) and "status" in d else None
    except (OSError, ValueError):
        return None


def advice(d) -> str:
    """What to do about results that still change with the mesh."""
    if d.get("rim", 0.0) > 0.5 and max(d["rows"], key=lambda r: r[4])[0] == "Pressure drop":
        return ("Most of it comes from the edge of the inlet, where the even inflow meets the wall at rest; in so slow a flow a finer "
                "mesh does not remove that. Model a longer inlet: the longer the part, the less its edge counts.")
    return "Raise the mesh level and run again before you use these numbers."


def sentence(d) -> tuple:
    """(headline, colour) for the window and the report."""
    if d is None:
        return "", ""
    st, w = d["status"], d.get("worst", 0.0) * 100
    if st == "running":
        return "Mesh check running: the study is solved once more with cells twice as large...", "#546e7a"
    if st in ("off", "failed", "stopped"):
        return ("MESH NOT CHECKED: " + d.get("why", "") + ". How much the results depend on the mesh is not known.", "#b26a00")
    if st == "none":
        return "MESH NOT CHECKED: this study has no result that both meshes give.", "#b26a00"
    k = max(d["rows"], key=lambda r: r[4])
    what = k[0][0].lower() + k[0][1:]
    if st == "coarse":
        return (f"MESH TOO COARSE: with cells twice as large the {what} changes by {w:.2g} %. Up to that much may still be wrong "
                "here. " + advice(d), "#c62828")
    if st == "unsettled":
        return (f"MESH NOT CHECKED: with cells twice as large the {what} changes by {w:.2g} %, but one of the two runs had not "
                "settled. Raise Maximum iterations and run again.", "#c62828")
    return (f"MESH CHECKED: with cells twice as large the {what} changes by {w:.2g} %, so the mesh costs at most about that "
            "much accuracy.", "#1e7d32")


__all__ = ["FACTOR", "LIMIT", "advice", "checks", "coarser", "compare", "forget", "judged", "load", "run", "save", "sentence", "wanted"]
