"""Run a shell / beam model on each installed solver in its own process, and compare them."""
from __future__ import annotations

import importlib.util
import os
import subprocess
import sys

import numpy as np

from .model import ShellModel, load_result

ADAPTERS = {
    "CalculiX": "solverstudio.modules.shells.ccx_shell",
    "Kratos": "solverstudio.modules.shells.kratos_shell",
    "Elmer": "solverstudio.modules.shells.elmer_shell",
}


def available():
    out = []
    try:
        from ...core import native, wsl
        if native.has("calculix") or wsl.has("ccx"):
            out.append("CalculiX")
    except Exception:  # noqa: BLE001
        pass
    if importlib.util.find_spec("KratosMultiphysics") is not None:
        out.append("Kratos")
    try:
        from ..structural.run_elmer import available as _ea
        if _ea():
            out.append("Elmer")
    except Exception:  # noqa: BLE001
        pass
    return out


def supports(name: str, m: ShellModel) -> str:
    """'' when the solver can run the model, else why not (shown to the user)."""
    if name == "CalculiX" and any(g["section"].get("shape") == "general" and not g["section"].get("as")
                                  for g in m.beams):
        return "CalculiX 2.24 takes only rectangle, circle, pipe and box beam sections (no general section)"
    if name == "Elmer":
        if m.beams and m.shells:
            return "shells and beams together are not wired in for Elmer"
        if m.analysis == "buckling":
            return "Elmer's shell solver has no buckling analysis"
        if np.linalg.norm(m.gravity) > 0:
            return "self weight is not available in Elmer's shell solver"
        if any(np.any(np.asarray(f["F"][3:], float)) for f in m.forces):
            return "nodal moments are not wired in for Elmer"
        if len(m.pressures) != len({(p["group"], tuple(p.get("elems") or ())) for p in m.pressures}):
            return "two pressures on one element"
    return ""


def run_one(name: str, m: ShellModel, workdir: str, timeout=None):
    from ...core import runctl
    os.makedirs(workdir, exist_ok=True)
    mj, rz = os.path.join(workdir, "model.json"), os.path.join(workdir, "result.npz")
    m.to_json(mj)
    if os.path.exists(rz):
        os.remove(rz)
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    env = {**os.environ, "PYTHONPATH": root, "OMP_NUM_THREADS": "1"}
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    p = runctl.run([sys.executable, "-m", ADAPTERS[name], mj, rz], capture_output=True, text=True, cwd=workdir,
                   env=env, timeout=timeout, creationflags=flags)
    with open(os.path.join(workdir, "solver.log"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write((p.stdout or "") + "\n" + (p.stderr or ""))
    if p.returncode != 0 or not os.path.exists(rz):
        tail = ((p.stderr or "") + (p.stdout or "")).strip().splitlines()[-12:]
        raise RuntimeError(f"{name} failed:\n" + "\n".join(tail))
    return load_result(rz)


def run_all(m: ShellModel, workdir: str, solvers=None, timeout=None):
    res = {}
    for s in solvers or available():
        if supports(s, m):
            continue
        res[s] = run_one(s, m, os.path.join(workdir, s.lower()), timeout=timeout)
    return res


def max_translation(r):
    return float(np.abs(r.disp[:, :3]).max()) if r.disp is not None else float("nan")
