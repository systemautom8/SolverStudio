"""The Windows solver pack: Windows-native builds of the solvers that otherwise run under WSL.

A pack is a folder with a manifest.json (written by packaging/build_windows_pack.py) and, inside it:

    env\\           a conda-forge win-64 environment (made with micromamba, no administrator rights): Python 3.13,
                   FEniCSx (DOLFINx 0.11, without PETSc - SciPy does the linear algebra), CalculiX 2.24, GCC 16 (the
                   FEniCSx form compiler), SciPy, h5py; pip wheels: PyNEC (NEC-2), geant4_pybind (Geant4), Kratos +
                   DEMApplication, pySPlisHSPlasH, openEMS + CSXCAD (wheels of the official openEMS package)
    openEMS\\       the official openEMS Windows package (openEMS.exe, CSXCAD.dll ...)
    geant4-data\\   the Geant4 data sets (G4NDL, G4EMLOW, ...)
    openfoam\\      ESI OpenFOAM for Windows (MinGW build), when the pack has it
    julia\\, battmo\\  the official portable Julia and the BattMo.jl environment (battery study's second solver)

Where a pack is looked for, first found wins (roots()): SOLVERSTUDIO_NATIVE_PACK; "SolverStudio-WindowsPack" next to
the all-in-one exe (SOLVERSTUDIO_EXE_DIR) or next to this program; %LOCALAPPDATA%\\SolverStudio\\native.

Choice between the two builds of a solver: the Windows-native one whenever it is installed; the WSL one only when the
native one is missing and WSL has it. SOLVERSTUDIO_NO_WSL=1 hides WSL completely (core/wsl.py), so the clean-PC path
can be tested on a PC that has WSL.

    python -m solverstudio.core.native            # what was found (the Help > Solvers dialog shows the same)
"""
from __future__ import annotations

import json
import os
import subprocess
import sys

PACK_DIR = "SolverStudio-WindowsPack"
MANIFEST = "manifest.json"
NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0

# component -> (shown name, what it is used for) - the order of the solver-status dialog
LABELS = {
    "calculix": ("CalculiX", "Structural: static, frequency, thermal, nonlinear, contact, dynamics, creep, harmonic, "
                             "hexahedra, laminates"),
    "fenicsx": ("FEniCSx (DOLFINx)", "Structural: static, frequency, buckling, thermal, nonlinear, piezo, acoustics, "
                                     "RF cavity, dynamics, harmonic, melting; magnetics"),
    "gcc": ("GCC (MinGW-w64)", "FEniCSx form compiler"),
    "pynec": ("NEC-2 (PyNEC)", "Antennas"),
    "openems": ("openEMS", "Radio through a wall; antennas (reference)"),
    "geant4": ("Geant4 (geant4_pybind)", "Radiation shielding"),
    "nucdata": ("ENDF/B-VIII.0 data (subset of OpenMC's HDF5 library)",
                "Radiation: exact answers; SolverStudio's own photon Monte Carlo"),
    "kratos_dem": ("Kratos DEMApplication", "Granular (DEM)"),
    "splishsplash": ("SPlisHSPlasH", "Free surface (SPH); with SolverStudio's own SPH the pair without WSL"),
    "openfoam": ("OpenFOAM (ESI, Windows)", "Flow"),
    "lammps": ("LAMMPS", "Granular (DEM)"),
    "battmo": ("BattMo.jl (Julia)", "Batteries: second solver (P2D / Doyle-Fuller-Newman)"),
}

_CACHE: dict = {}


def wsl_hidden() -> bool:
    """SOLVERSTUDIO_NO_WSL=1: behave as on a PC without WSL."""
    return os.environ.get("SOLVERSTUDIO_NO_WSL", "") not in ("", "0")


def native_off() -> bool:
    """SOLVERSTUDIO_NO_NATIVE=1: ignore the Windows solver pack (the WSL solvers only, as before it existed)."""
    return os.environ.get("SOLVERSTUDIO_NO_NATIVE", "") not in ("", "0")


def roots() -> list:
    """Folders where a pack is looked for, first found wins."""
    out = [os.environ.get("SOLVERSTUDIO_NATIVE_PACK", "")]
    exe_dir = os.environ.get("SOLVERSTUDIO_EXE_DIR", "")
    if exe_dir:
        out.append(os.path.join(exe_dir, PACK_DIR))
    bundle = os.environ.get("SOLVERSTUDIO_BUNDLE", "")
    if bundle:
        out.append(os.path.join(bundle, "solvers", PACK_DIR))
    here = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # repository / app folder
    out.append(os.path.join(here, PACK_DIR))
    out.append(os.path.join(os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), "SolverStudio", "native"))
    seen, res = set(), []
    for d in out:
        if d and os.path.normcase(os.path.abspath(d)) not in seen:
            seen.add(os.path.normcase(os.path.abspath(d)))
            res.append(os.path.abspath(d))
    return res


def refresh():
    _CACHE.clear()


def root():
    """The pack folder in use, or None."""
    if native_off() or sys.platform != "win32":
        return None
    if "root" not in _CACHE:
        _CACHE["root"] = next((d for d in roots() if os.path.isfile(os.path.join(d, MANIFEST))), None)
    return _CACHE["root"]


def manifest() -> dict:
    r = root()
    if not r:
        return {}
    if "manifest" not in _CACHE:
        try:
            with open(os.path.join(r, MANIFEST), encoding="utf-8") as fh:
                _CACHE["manifest"] = json.load(fh)
        except (OSError, ValueError):
            _CACHE["manifest"] = {}
    return _CACHE["manifest"]


def component(name):
    """The manifest entry of a component with its files resolved to absolute paths, or None when the pack does not
    have it (or a file it names is missing)."""
    key = "comp:" + name
    if key not in _CACHE:
        info = dict((manifest().get("components") or {}).get(name) or {})
        ok = bool(info)
        r = root()
        for k in ("path", "check", "data", "home"):
            if k in info:
                info[k] = os.path.normpath(os.path.join(r, info[k]))
                if k in ("path", "check", "home") and not os.path.exists(info[k]):
                    ok = False
        _CACHE[key] = info if ok else None
    return _CACHE[key]


def has(name) -> bool:
    return component(name) is not None


def path(name):
    c = component(name)
    return c.get("path") if c else None


def version(name) -> str:
    c = component(name)
    return str(c.get("version", "")) if c else ""


def python():
    """python.exe of the pack's environment, or None."""
    p = os.path.join(root() or "", "env", "python.exe")
    return p if root() and os.path.isfile(p) else None


def env(extra=None) -> dict:
    """Environment for a child process of the pack: its folders first on PATH, nothing of this program's Python
    (PYTHONPATH / PYTHONHOME) leaking in, Intel MPI in single-process mode, the FEniCSx form cache, the Geant4 data
    sets and the openEMS DLLs."""
    e = dict(os.environ)
    for k in ("PYTHONPATH", "PYTHONHOME", "VIRTUAL_ENV", "CONDA_PREFIX", "PYTHONSTARTUP"):
        e.pop(k, None)
    r = root()
    if r:
        envd = os.path.join(r, "env")
        dirs = [envd, os.path.join(envd, "Library", "mingw-w64", "bin"), os.path.join(envd, "Library", "usr", "bin"),
                os.path.join(envd, "Library", "bin"), os.path.join(envd, "Scripts")]
        oe = component("openems")
        if oe:
            dirs.append(os.path.dirname(oe["path"]))
            e["CSXCAD_INSTALL_PATH"] = os.path.dirname(oe["path"])
            e["OPENEMS_INSTALL_PATH"] = os.path.dirname(oe["path"])
        e["PATH"] = os.pathsep.join(dirs + [e.get("PATH", "")])
        e["CONDA_PREFIX"] = envd
        e["I_MPI_FABRICS"] = "shm"                # Intel MPI (DOLFINx's MPI): one process, no process manager
        # FEniCSx keeps its compiled forms in <XDG_CACHE_HOME>\fenics; SOLVERSTUDIO_JIT_CACHE gives another folder
        # (the relocation test compiles every form afresh)
        e["XDG_CACHE_HOME"] = os.environ.get("SOLVERSTUDIO_JIT_CACHE") or os.path.join(
            os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), "SolverStudio", "cache")
        g4 = component("geant4")
        if g4 and g4.get("data"):
            e["GEANT4_DATA_DIR"] = g4["data"]
            for var, sub in (g4.get("datasets") or {}).items():
                e[var] = os.path.join(g4["data"], sub)
    e["PYTHONNOUSERSITE"] = "1"
    e["PYTHONIOENCODING"] = "utf-8"
    e.setdefault("OMP_NUM_THREADS", "1")
    if extra:
        e.update({k: str(v) for k, v in extra.items()})
    return e


def run(args, cwd=None, timeout=None, extra_env=None, **kw):
    """Run a program of the pack (no console window); returns the CompletedProcess. Through core.runctl: inside a
    run the process belongs to it - Stop ends its tree, its output and processor time are the watchdog's signs of
    life (found 2026-12-13: subprocess.run here was invisible to both). Output decoded as UTF-8 (the pack's Python
    is told PYTHONIOENCODING=utf-8)."""
    from . import runctl
    kw.setdefault("encoding", "utf-8")
    kw.setdefault("errors", "replace")
    return runctl.run(args, cwd=cwd, env=env(extra_env), capture_output=True, text=True, timeout=timeout,
                      creationflags=NOWIN, stdin=subprocess.DEVNULL, **kw)


def run_python(script, args=(), cwd=None, timeout=None, extra_env=None):
    """Run a script with the pack's Python (-E -s: nothing of this program's Python settings or user packages)."""
    py = python()
    if not py:
        raise RuntimeError("The Windows solver pack is not installed (no Python environment).")
    return run([py, "-E", "-s", script, *[str(a) for a in args]], cwd=cwd, timeout=timeout, extra_env=extra_env)


RUN_ROOT = os.path.join(os.path.expanduser("~"), ".solverstudio_runs")
_pruned = False


def prune_runs(days=7, root=None):
    """Remove this program's own run folders (<study>_<8 hex>, mag_<12 hex>) not touched for `days`; once per session,
    in the background. Anything else in the folder is left alone. Returns how many were removed."""
    import re
    import shutil
    import time as _t
    root, n = root or RUN_ROOT, 0
    try:
        names = os.listdir(root)
    except OSError:
        return 0
    for d in names:
        p = os.path.join(root, d)
        try:
            if re.fullmatch(r"\w+_([0-9a-f]{8}|[0-9a-f]{12})", d) and os.path.isdir(p) \
                    and _t.time() - os.path.getmtime(p) > days * 86400:
                shutil.rmtree(p, ignore_errors=True)
                n += 1
        except OSError:
            pass
    return n


def run_job(script, job, tag, timeout=6 * 3600, extra_env=None):
    """Native counterpart of the WSL job runner: python <script> job.json out.json in a fresh run folder under
    ~/.solverstudio_runs; returns the out dict (raises RuntimeError with the end of the log on failure)."""
    import uuid
    global _pruned
    if not _pruned:
        _pruned = True
        import threading
        threading.Thread(target=prune_runs, daemon=True, name="old run folders").start()
    wd = os.path.join(RUN_ROOT, f"{tag}_{uuid.uuid4().hex[:8]}")
    os.makedirs(wd, exist_ok=True)
    jp, op, lp = (os.path.join(wd, f) for f in ("job.json", "out.json", "run.log"))
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(job, fh)
    r = run_python(script, ["job.json", "out.json"], cwd=wd, timeout=timeout, extra_env=extra_env)
    with open(lp, "w", encoding="utf-8", errors="replace") as fh:
        fh.write((r.stdout or "") + (r.stderr or ""))
    if r.returncode != 0 or not os.path.exists(op):
        tail = "".join(((r.stdout or "") + (r.stderr or "")).splitlines(True)[-12:])
        raise RuntimeError(f"{os.path.basename(script)} failed (rc {r.returncode}): {tail[-900:]}")
    with open(op, encoding="utf-8") as fh:
        return json.load(fh)


def status_rows():
    """(solver, used for, where / state) for every component this program knows, installed or not."""
    rows = []
    r = root()
    for name, (label, used) in LABELS.items():
        c = component(name)
        if c:
            v = c.get("version", "")
            rows.append((f"{label} {v}".strip(), used, "Windows-native (solver pack: " + r + ")"))
        else:
            rows.append((label, used, "not in the Windows solver pack" if r else "Windows solver pack not installed"))
    return rows


if __name__ == "__main__":
    print("pack:", root() or "(none)", "  looked in:", "; ".join(roots()))
    for row in status_rows():
        print(" | ".join(row))
