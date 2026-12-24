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
    return out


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
        res[s] = run_one(s, m, os.path.join(workdir, s.lower()), timeout=timeout)
    return res


def max_translation(r):
    return float(np.abs(r.disp[:, :3]).max()) if r.disp is not None else float("nan")
