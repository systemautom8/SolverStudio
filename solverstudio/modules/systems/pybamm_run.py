"""The battery study's PyBaMM solves in a child process (2026-12-14, B7): PyBaMM's compiled solver holds Python's
interpreter lock for seconds at a time (the DFN with 40 cells per particle: 2.37 s), which froze the window although
the study runs in a worker thread (tests/gui_smoke_param.py battery P4a) - the same cure as ROSS in rotor.py. The child
also keeps a PyBaMM crash away from the program, and Stop ends it (core/runctl).

    python -m solverstudio.modules.systems.pybamm_run      (a JSON job on stdin, one JSON line of result on stdout)
"""
from __future__ import annotations

import json
import os
import subprocess
import sys


def _jsonable(x):
    import numpy as np
    if isinstance(x, dict):
        return {k: _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, np.ndarray):
        return x.tolist()
    if isinstance(x, (np.floating, np.integer)):
        return x.item()
    return x


def run(p, model_name):
    """domains._pybamm(p, model_name) in a child process; the same result dict (arrays as numpy) or the same
    exception type for the plain reasons (ValueError)."""
    import numpy as np
    from ...core import runctl              # inside a run: Stop ends the child too
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    job = {"p": {k: (float(v) if isinstance(v, (int, float)) and not isinstance(v, bool) else v) for k, v in p.items()},
           "model": model_name}
    r = runctl.run([sys.executable, "-m", "solverstudio.modules.systems.pybamm_run"], input=json.dumps(job),
                   capture_output=True, text=True, encoding="utf-8", errors="replace", cwd=root, creationflags=flags)
    line = next((ln for ln in (r.stdout or "").splitlines()[::-1] if ln.startswith("{")), None)
    if r.returncode != 0 or line is None:
        tail = (r.stderr or r.stdout or "").strip().splitlines()[-3:]
        raise RuntimeError(f"PyBaMM {model_name} failed: " + " | ".join(tail))
    out = json.loads(line)
    if "error" in out:
        raise (ValueError if out.get("type") == "ValueError" else RuntimeError)(out["error"])
    q, v, lab = out["_plot"]
    out["_plot"] = (np.asarray(q, float), np.asarray(v, float), lab)
    out["_series"] = {k: (np.asarray(v, float) if isinstance(v, list) else v) for k, v in out["_series"].items()}
    return out


def _child():
    import warnings
    warnings.filterwarnings("ignore")
    job = json.loads(sys.stdin.read())
    from . import domains as D
    try:
        out = D._pybamm(job["p"], job["model"])
    except ValueError as e:                  # the plain reasons (a cell below its cut-off)
        out = {"error": str(e), "type": "ValueError"}
    except Exception as e:  # noqa: BLE001
        out = {"error": f"{type(e).__name__}: {e}", "type": type(e).__name__}
    print(json.dumps(_jsonable(out)), flush=True)


if __name__ == "__main__":
    _child()
