"""Run OpenFOAM: Windows-native (ESI OpenFOAM v2412, MinGW build, from SolverStudio's Windows solver pack) when it is
installed, otherwise inside WSL.

WSL: the case is written on the Windows side (<project>_results/<study>/case), copied into the Linux file system
(~/.flowstudio/runs/<id>, much faster than /mnt/c for OpenFOAM's many small files), meshed (OpenFOAM 13) and solved
(OpenFOAM v2412 when installed) in parallel there, and the results (VTK, postProcessing, logs) are copied back.
Windows-native: the same v2412 meshes, solves and converts, one program after another in <workdir>/native/esi (the
case's esi_case, which case.py writes in v2412's dialect), serially (parallel runs need Microsoft MPI, which needs an
administrator to install), and the results are copied up to <workdir>. Progress lines are parsed from the streamed
console output in both cases.
"""
from __future__ import annotations

import bisect
import hashlib
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
import threading
import time

CONFIG = os.path.join(os.path.expanduser("~"), ".flowstudio.json")
NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0


_PIN = {}                                       # remembered for this run only when a distro is pinned


def _pinned() -> str:
    """SOLVERSTUDIO_WSL_DISTRO=<name>: use this one WSL distro only (solver pack tests); nothing is remembered."""
    return os.environ.get("SOLVERSTUDIO_WSL_DISTRO", "").strip()


def load_config() -> dict:
    if _pinned():
        return _PIN
    try:
        with open(CONFIG, encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return {}


def save_config(cfg: dict):
    if _pinned():
        return
    with open(CONFIG, "w", encoding="utf-8") as fh:
        json.dump(cfg, fh, indent=2)


def wsl_path(win_path: str) -> str:
    p = os.path.abspath(win_path)
    drive, rest = os.path.splitdrive(p)
    if len(drive) != 2 or drive[1] != ":":         # \\server\share\...: WSL has no /mnt path for it (2026-12-13)
        raise RuntimeError(f"The project folder is on a network share ({drive}): OpenFOAM in WSL can only run on a "
                           "local drive - save the project on C: (or another local drive).")
    return f"/mnt/{drive[0].lower()}" + rest.replace("\\", "/")


def _runctl():
    """SolverStudio's run control (core/runctl.py), or None when FlowStudio runs on its own."""
    try:
        from solverstudio.core import runctl
        return runctl
    except ImportError:
        return None
def _no_wsl() -> bool:
    """SOLVERSTUDIO_NO_WSL=1: as on a PC without WSL (the same switch as solverstudio/core/wsl.py)."""
    return os.environ.get("SOLVERSTUDIO_NO_WSL", "") not in ("", "0")


def _wsl(distro, cmd, timeout=60):
    if _no_wsl():
        raise FileNotFoundError(2, "WSL is not available on this PC (or switched off by SOLVERSTUDIO_NO_WSL)",
                                "wsl.exe")
    return subprocess.run(["wsl.exe", "-d", distro, "--exec", "bash", "-c", cmd], capture_output=True,
                          text=True, timeout=timeout, creationflags=NOWIN)


def list_distros() -> list[str]:
    if _no_wsl():
        return []
    if _pinned():
        return [_pinned()]
    try:
        out = subprocess.run(["wsl.exe", "-l", "-q"], capture_output=True, timeout=30, creationflags=NOWIN).stdout
    except (OSError, subprocess.TimeoutExpired):
        return []
    txt = out.decode("utf-16-le", errors="ignore") if b"\x00" in out else out.decode(errors="ignore")
    return [l.strip().strip("\x00") for l in txt.splitlines() if l.strip().strip("\x00")]


# ---------------------------------------------------------------------------------- Windows-native OpenFOAM
NATIVE_ARCH = "win64MingwDPInt32Opt"     # the platform folder of ESI's Windows (MinGW) build


def native_install(refresh=False) -> dict | None:
    """ESI OpenFOAM v2412 for Windows from SolverStudio's Windows solver pack (solverstudio/core/native.py, component
    'openfoam': its manifest path is the simpleFoam.exe of the build), or None. Nothing is remembered in
    ~/.flowstudio.json: that file holds the WSL install only. refresh: read the pack's manifest again."""
    try:
        from solverstudio.core import native as _native
    except Exception:  # noqa: BLE001 - FlowStudio on its own, without SolverStudio: no pack
        return None
    if refresh:
        _native.refresh()
    c = _native.component("openfoam")
    if not c or not os.path.isfile(c.get("path", "")):
        return None
    bin_dir = os.path.dirname(c["path"])
    project = os.path.dirname(os.path.dirname(os.path.dirname(bin_dir)))     # .../OpenFOAM-v2412
    return {"native": True, "distro": None, "bashrc": None, "version": str(c.get("version") or "v2412"),
            "bin": bin_dir, "project": project, "cores": os.cpu_count() or 2, "mpi": False}


def native_env(install: dict) -> dict:
    """Environment of a native OpenFOAM program: as ESI's setEnvVariables-v2412.bat (the build's folder first on PATH,
    WM_PROJECT_DIR, WM_PROJECT, WM_PROJECT_VERSION, FOAM_SIGFPE=1), nothing of SolverStudio's Python passed on."""
    e = dict(os.environ)
    for k in ("PYTHONPATH", "PYTHONHOME"):
        e.pop(k, None)
    e["PATH"] = install["bin"] + os.pathsep + e.get("PATH", "")
    e.update(WM_PROJECT_DIR=install["project"], WM_PROJECT="OpenFOAM", WM_PROJECT_VERSION="v2412", FOAM_SIGFPE="1")
    return e


def split_polyhedra(vtk_dir) -> int:
    """Split the polyhedral cells (VTK type 42) of the volume files in a foamToVTK folder into tetrahedra, in place:
    every face is fanned into triangles and each triangle joined to the centre of its cell (OpenFOAM's own tet
    decomposition of a cell). The cell values are copied to its tetrahedra; the new centre point gets the mean of the
    cell's corner values. OpenFOAM 13's foamToVTK splits polyhedra itself; the Windows build's -poly-decomp stops with an
    access violation, and VTK's probe gave wrong values inside snappyHexMesh's non-convex polyhedra (found 2026-12-11:
    the coupled-tube wall pressure read 718 Pa, the inlet value, at points near the outlet). Returns the number split."""
    import glob as _glob
    import numpy as np
    import pyvista as pv
    from vtkmodules.util.numpy_support import vtk_to_numpy
    total = 0
    for path in _glob.glob(os.path.join(vtk_dir, "*.vtk")):
        m = pv.read(path)
        if not isinstance(m, pv.UnstructuredGrid):
            continue
        ct = np.asarray(m.celltypes)
        poly = np.nonzero(ct == 42)[0]
        if not len(poly):
            continue
        off = np.asarray(m.cell_offsets if hasattr(m, "cell_offsets") else m.offset)
        conn = np.asarray(m.cell_connectivity)
        fa, fl = m.GetPolyhedronFaces(), m.GetPolyhedronFaceLocations()
        f_off, f_conn = vtk_to_numpy(fa.GetOffsetsArray()), vtk_to_numpy(fa.GetConnectivityArray())
        l_off, l_conn = vtk_to_numpy(fl.GetOffsetsArray()), vtk_to_numpy(fl.GetConnectivityArray())
        pts = np.asarray(m.points, float)
        n0 = len(pts)
        cen, tets, parent = [], [], []
        for c in poly:
            vids = conn[off[c]:off[c + 1]]
            k = n0 + len(cen)
            cen.append(pts[vids].mean(axis=0))
            for f in l_conn[l_off[c]:l_off[c + 1]]:
                fp = f_conn[f_off[f]:f_off[f + 1]]
                for j in range(1, len(fp) - 1):
                    tets.append((fp[0], fp[j], fp[j + 1], k))
                    parent.append(c)
        tets, parent = np.asarray(tets, np.int64), np.asarray(parent, np.int64)
        allp = np.vstack([pts, np.asarray(cen)])
        a, b, cc, d = (allp[tets[:, i]] for i in range(4))
        neg = np.einsum("ij,ij->i", b - a, np.cross(cc - a, d - a)) < 0
        tets[neg] = tets[neg][:, [0, 2, 1, 3]]                 # positive volume, as VTK expects
        keep = np.nonzero(ct != 42)[0]
        sizes = off[keep + 1] - off[keep]
        blocks, order, types = [], [], []
        for s in np.unique(sizes):                             # the other cells as they are, grouped by size
            ks = keep[sizes == s]
            idx = off[ks][:, None] + np.arange(s)[None, :]
            blocks.append(np.column_stack([np.full(len(ks), s), conn[idx]]).ravel())
            order.append(ks)
            types.append(ct[ks])
        blocks.append(np.column_stack([np.full(len(tets), 4), tets]).ravel())
        order.append(parent)
        types.append(np.full(len(tets), 10))
        order = np.concatenate(order)
        g = pv.UnstructuredGrid(np.concatenate(blocks).astype(np.int64), np.concatenate(types).astype(np.uint8), allp)
        for name in m.cell_data.keys():
            g.cell_data[name] = np.asarray(m.cell_data[name])[order]
        for name in m.point_data.keys():
            v = np.asarray(m.point_data[name])
            extra = np.array([v[conn[off[c]:off[c + 1]]].mean(axis=0) for c in poly])
            g.point_data[name] = np.concatenate([v, extra.reshape((len(poly),) + v.shape[1:])])
        for name in m.field_data.keys():
            g.field_data[name] = m.field_data[name]
        g.save(path, binary=True)
        total += len(poly)
    return total


# said wherever the user chooses or reads the number of processes (Solve panel, Flow banner, Help > Solvers, report)
SERIAL_NOTE = ("OpenFOAM for Windows runs as one process: its parallel runs need Microsoft MPI, which only an "
               "administrator can install. Small studies take about as long as before; large ones (gas flow, "
               "100,000 cells and more) take 8-10 times as long as a 10-12 process run in WSL.")


def native_exe(install: dict, program: str) -> str:
    return os.path.join(install["bin"], program + ".exe")


def native_run(install: dict, args, cwd, timeout=None, log=None):
    """Run one native OpenFOAM program to the end (tests, small jobs): args[0] is its name without .exe. The output is
    written to `log` (a path) when given. Returns (exit code, output text)."""
    r = subprocess.run([native_exe(install, args[0]), *[str(a) for a in args[1:]]], cwd=cwd, env=native_env(install),
                       capture_output=True, text=True, errors="replace", timeout=timeout, creationflags=NOWIN,
                       stdin=subprocess.DEVNULL)
    out = (r.stdout or "") + (r.stderr or "")
    if log:
        with open(log, "w", encoding="utf-8", errors="replace") as fh:
            fh.write(out)
    return r.returncode, out


def describe(install: dict | None) -> str:
    """One line for status bars and reports: which OpenFOAM build meshes and solves, and where."""
    if not install:
        return "OpenFOAM not found (neither the Windows solver pack nor WSL has it)"
    if install.get("native"):
        return f"OpenFOAM {install['version']} (ESI, Windows-native: meshing and solving, one process)"
    return (("Solver OpenFOAM v2412, mesher " if esi_env(install) else "") +
            f"OpenFOAM {install['version']} in WSL '{install['distro']}', {install['cores']} cores")


def find_install(refresh=False) -> dict | None:
    """The OpenFOAM to use: the Windows-native build when the Windows solver pack has it (native_install), otherwise
    {'distro': name, 'bashrc': path, 'version': str, 'cores': n} for the newest OpenFOAM found in WSL."""
    nat = native_install(refresh)
    if nat:
        return nat
    if _no_wsl():                                                         # test switch: as on a PC without WSL
        return None
    cfg = load_config()
    if not refresh and cfg.get("openfoam"):
        return cfg["openfoam"]
    distros = list_distros()
    # "not found" is remembered for this session while the list of distros stays the same (a solver pack imported as
    # a new distro is looked at; Tools > Find OpenFOAM again looks again): with WSL but no OpenFOAM every caller - the
    # panels, the report, SolverStudio's Flow tab - probed every distro again in the window's thread, up to a minute
    # each (review 2026-12-24). A distro that did not answer in time is not one without OpenFOAM: then it is asked again,
    # in the background and a minute later at the earliest, so that no caller waits for it twice (2026-12-25: one probe of
    # a WSL that started cold on a busy PC, longer than its 60 s, and OpenFOAM was missing until the program was restarted)
    if not refresh and _NO_FOAM.get("distros") == distros:
        if _NO_FOAM.get("open") is not None and time.time() - _NO_FOAM["open"] >= ASK_AGAIN:
            _NO_FOAM["open"] = time.time()
            threading.Thread(target=find_install, args=(True,), name="OpenFOAM looked for again", daemon=True).start()
        return None
    best, silent = None, False
    for d in distros:
        try:
            r = _wsl(d, "for b in /opt/openfoam*/etc/bashrc; do [ -f $b ] && echo $b; done; nproc", timeout=60)
        except (OSError, subprocess.TimeoutExpired):
            silent = True
            continue
        silent = silent or r.returncode != 0      # (nproc comes last and does not fail: wsl.exe could not start the distro)
        lines = [l.strip() for l in r.stdout.splitlines() if l.strip()]
        rcs = [l for l in lines if l.endswith("/etc/bashrc")]
        cores = int(lines[-1]) if lines and lines[-1].isdigit() else 2
        for rc in rcs:
            m = re.search(r"openfoam(\d+)", rc)
            ver = int(m.group(1)) if m else 0
            if best is None or ver > best["version"]:
                best = {"distro": d, "bashrc": rc, "version": ver, "cores": cores}
    if best:
        _NO_FOAM.clear()
        cfg["openfoam"] = best
        save_config(cfg)
    else:
        _NO_FOAM.update(distros=distros, open=time.time() if silent else None)
    return best


ASK_AGAIN = 60.0                              # s: a distro that did not answer is not asked again before this
# {"distros": [...]}: these WSL distros hold no OpenFOAM, this session; "open": when one of them last did not answer, or None
_NO_FOAM = {}
_NO_ESI = {}                                  # distros without OpenFOAM v2412, for this session


def esi_env(install: dict | None, refresh=False) -> str | None:
    """Path (in WSL) of a conda environment holding OpenFOAM v2412 (ESI), or None.

    OpenFOAM 13 over-predicts viscous wall forces here (sphere at Re 100: Cd +14 %; v2412 on the identical mesh
    and settings: +3 %, measured 2026-12-07), so when v2412 is installed it does the solving and OpenFOAM 13 is
    used for meshing and for converting the results only.
    Install without admin rights:  conda create -n of2412 -c conda-forge openfoam=2412
    The Windows-native install is v2412 itself (its project folder is returned).
    """
    if not install:
        return None
    if install.get("native"):
        return install["project"]
    cfg = load_config()
    if not refresh and cfg.get("esi"):
        return cfg["esi"]
    if not refresh and _NO_ESI.get(install.get("distro")):
        return None
    env = None
    try:
        r = _wsl(install["distro"], 'for e in "$HOME"/miniconda3/envs/of2412 "$HOME"/miniforge3/envs/of2412 '
                                    '"$HOME"/.conda/envs/of2412; do [ -x "$e/bin/simpleFoam" ] && '
                                    '[ -f "$e/etc/conda/activate.d/openfoam_activate.sh" ] && echo "$e" && break; done',
                 timeout=60)
        env = (r.stdout.strip().splitlines() or [""])[0].strip() or None
        if env is None and r.returncode not in (0, 1):        # (1: there is none; wsl.exe itself ends with -1)
            return None
    except (OSError, subprocess.TimeoutExpired):
        return None
    if env:                                   # only a "yes" is remembered across sessions (it may be installed later)
        cfg["esi"] = env
        save_config(cfg)
    else:
        _NO_ESI[install.get("distro")] = True
    return env


def default_ranks(install: dict, est_cells: float) -> int:
    """Number of MPI processes. `cores` is the number of logical processors WSL reports. More processes than
    physical cores is ruinous with MPI (every process spins while it waits): measured 2026-12-07 on a 16-core /
    22-thread hybrid CPU with 114,000 cells - 8 and 12 processes 0.065 s per step, 16 processes 0.11 s, 20 processes
    1.11 s. Above 8 logical processors at most half of them plus one are used.
    The Windows-native build runs serially (its parallel layer needs Microsoft MPI): always 1."""
    if install.get("native"):
        return 1
    cores = max(int(install.get("cores", 2)), 1)
    cap = cores - 2 if cores > 4 else cores
    if cores > 8:
        cap = min(cap, cores // 2 + 1)
    return int(max(1, min(cap, round(est_cells / 25000))))


# ---------------------------------------------------------------------------------- job
_TIME = re.compile(r"^Time = ([0-9.eE+-]+)s?\s*$")
_RES = re.compile(r"Solving for (\w+), Initial residual = ([0-9.eE+-]+)")
_STEP = re.compile(r"^##STEP (\w+)")
_CELLS = re.compile(r"^\s*cells:\s+(\d+)")
_GP = re.compile(r"areaAverage\((\w+)\) of p = (\S+)")
_GQ = re.compile(r"sum\((\w+)\) of phi = (\S+)")
_GF = re.compile(r"^\s*(pressure|viscous)\s*:\s*\(([^)]*)\)", re.I)


class GoalMonitor:
    """SOLIDWORKS-Flow-style convergence: stop when every goal has settled.

    Goals are grouped (pressures, flow rates, wall force, a viscous gas's friction); a group's spread over the
    trailing window is compared with the group's largest magnitude, so a goal that is
    exactly zero (an outlet held at 0 Pa) does not block convergence.
    """

    def __init__(self, tol=1e-3, min_iter=50, window=30):
        self.tol, self.min_iter, self.window = tol, min_iter, window
        self.hist: dict[str, list] = {}
        self.moving = ""                    # what changed most when spread() was last asked

    def add(self, it, goals: dict):
        for k, v in goals.items():
            self.hist.setdefault(k, []).append((it, v))

    def spread(self, it):
        if it < self.min_iter:
            return None
        w = max(self.window, int(0.1 * it))
        worst = 0.0
        for grp in ("p:", "q:", "F", "V"):
            keys = [k for k in self.hist if k.startswith(grp)]
            if not keys:
                continue
            # the trailing window by bisection (a history is in iteration order): scanning every goal's whole history
            # at every iteration made the monitor quadratic - 19 ms a call at 50,000 iterations (review 2026-12-24)
            tails = [[v for _i, v in self.hist[k][bisect.bisect_right(self.hist[k], it - w, key=lambda e: e[0]):]]
                     for k in keys]
            if any(len(t) < w * 0.8 for t in tails):
                return None
            scale = max(max(abs(x) for x in t) for t in tails) or 1e-30
            if grp == "p:" and len(keys) > 1:
                # pressures: against the difference between the patches (the pressure drop) - with absolute gas
                # pressures (~1e5 Pa) 1e-3 of the magnitude was a 100 Pa band while a 2 kPa drop still moved by
                # 5 % (found 2026-12-13); for a liquid with the outlet at 0 this is the same as before
                last = [t[-1] for t in tails]
                scale = (max(last) - min(last)) or scale
            most = max((max(t) - min(t)) / scale for t in tails)
            if most > worst:
                worst, self.moving = most, _GOAL_NAMES[grp]
        return worst

    def swing(self, it):
        """How far the goals swing (largest - smallest, as a part of their group's size) when they swing around averages
        that stand still, else None. A shock on a coarse mesh can keep the limiter of the gas solver switching for ever:
        the supersonic ramp moved by 2.2 % of its pressure drop after 1000 iterations and after 8000, at every time step
        tried, while the average over 1000 iterations stayed the same to 0.005 % (2026-12-28). "Raise Maximum iterations"
        was no help there. The averages of three stretches one after the other must agree within the same tolerance the
        goals themselves have to keep."""
        w = max(SWING_WINDOW, int(0.1 * it))
        if it < max(self.min_iter, 8 * SWING_WINDOW, 4 * w):
            return None
        most = 0.0
        for grp in ("p:", "q:", "F", "V"):
            tails = [[v for _i, v in self.hist[k][-3 * w:]] for k in self.hist if k.startswith(grp)]
            if not tails:
                continue
            if any(len(t) < 3 * w for t in tails):
                return None
            means = [[sum(t[i * w:(i + 1) * w]) / w for i in range(3)] for t in tails]
            scale = max(abs(x) for m in means for x in m) or 1e-30
            if grp == "p:" and len(means) > 1:          # (as in spread: against the pressure drop)
                last = [m[-1] for m in means]
                scale = (max(last) - min(last)) or scale
            if max((max(m) - min(m)) / scale for m in means) >= self.tol:
                return None
            most = max(most, max((max(t[-w:]) - min(t[-w:])) / scale for t in tails))
        return most if most <= MAX_SWING else None

    def converged(self, it):
        s = self.spread(it)
        return s is not None and s < self.tol


_GOAL_NAMES = {"p:": "the pressures", "q:": "the flow rates", "F": "the force on the walls", "V": "the friction on the walls"}
SWING_WINDOW = 500                  # iterations the fields of a gas run are averaged over (gas._gas_functions)
MAX_SWING = 0.05                    # a flow that moves more than this is not steady: it is not reported as an average
AVERAGED = "averaged.json"          # in the study's folder when its results are averages: {"iterations", "swing"}
UNSETTLED = "unsettled.txt"         # in the study's folder while its last run ended before the goals settled


class Job:
    """Mesh + solve + convert. Callbacks run in a worker thread."""

    STEPS = ["copy", "features", "background", "decompose", "snappy", "check", "solve", "reconstruct",
             "convert", "fetch"]

    def __init__(self, install, workdir, ranks, max_iter, on_line=None, on_progress=None, on_iter=None,
                 on_done=None, mesh_only=False, goal_tol=1e-3, on_goals=None):
        self.install, self.workdir, self.ranks, self.max_iter = install, workdir, int(ranks), int(max_iter)
        self.native = bool(install.get("native"))
        if self.native:
            self.ranks = 1                  # the Windows build runs serially (no Microsoft MPI without an admin)
        self.on_line = on_line or (lambda s: None)
        self.on_progress = on_progress or (lambda f, msg: None)
        self.on_iter = on_iter or (lambda it, res: None)
        self.on_done = on_done or (lambda ok, msg: None)
        self.mesh_only = mesh_only
        self.monitor = GoalMonitor(goal_tol)
        self.on_goals = on_goals or (lambda it, goals, spread: None)
        self.stopped_on_goals = False
        self.swing = None                   # GoalMonitor.swing of a gas run whose results are averages
        self._proc = None
        self._cancel = False
        self.cells = None
        self.run_id = hashlib.sha1(os.path.abspath(workdir).lower().encode()).hexdigest()[:12]
        self.esi = esi_env(install)
        self.solver_name = "OpenFOAM v2412" if self.esi else f"OpenFOAM {install.get('version', '')}"
        self._native_rc = 0
        self.gas = None                     # compressible run parameters written by gas.write_esi_case
        try:
            with open(os.path.join(workdir, "case", "gas_run.json"), encoding="utf-8") as fh:
                self.gas = json.load(fh)
        except (OSError, ValueError):
            pass
        # a turbulent liquid: the distance of the first cells from the walls (y+) is written after the solution, because the
        # wall functions only hold in a range of it (checks.run_notes; nobody could see it before 2026-12-25)
        self.wall_law = not self.gas and os.path.isfile(os.path.join(workdir, "case", "esi_case", "0", "nut"))
        if self.gas:                        # no "goals settled" stop before the flow has crossed the part
            self.monitor.min_iter = max(self.monitor.min_iter, int(self.gas.get("min_iter", 0)))
        self.steps = 0
        # the Windows-native run folder (<workdir>/native) is removed once its logs and results are in the study
        # folder; True keeps it (the flat-plate benchmarks map a finished run's fields onto the next grid)
        self.keep_run_folder = False

    def script(self) -> str:
        win = wsl_path(self.workdir)
        n = self.ranks
        par = n > 1
        mpi = f"mpirun --oversubscribe -np {n}"
        solve = "" if self.mesh_only else f"""
step init {mpi if par else ''} potentialFoam {'-parallel' if par else ''}
step solve {mpi if par else ''} foamRun {'-parallel' if par else ''}
"""
        recon = f"step reconstruct reconstructPar {'-latestTime' if not self.mesh_only else '-constant'}" if par else ""
        if self.esi and not self.mesh_only:
            # Solve with OpenFOAM v2412 on the mesh OpenFOAM 13 has just made; hand the final fields back to
            # OpenFOAM 13 for the VTK conversion (so the results reader sees the same files either way).
            # ./esi_run starts a command in a clean environment with only v2412 on the path.
            # The conda build's programs look for the MPI layer in lib/sys-mpich, but the package ships it in
            # lib/mpich-3.3, so they load the serial stand-in ('dummy Pstream library cannot be used in parallel
            # mode'). ./esi_par pre-loads the real one for each rank (checked 2026-12-07: nProcs 12).
            empi = f"mpirun -np {n} ../esi_par"
            recon = ""
            solve = f"""
{'step meshjoin reconstructPar -constant' if par else ''}
rm -rf processor*
cat > esi_run <<'EOF'
#!/bin/bash
exec env -i HOME="$HOME" PATH="/usr/bin:/bin" ESI="{self.esi}" SOLVERSTUDIO_JOB="$SOLVERSTUDIO_JOB" bash -c 'export CONDA_PREFIX="$ESI"; export PATH="$ESI/bin:$PATH"; source "$ESI/etc/conda/activate.d/openfoam_activate.sh"; exec "$@"' _ "$@"
EOF
cat > esi_par <<'EOF'
#!/bin/bash
P=""; for d in "$CONDA_PREFIX"/lib/*mpi*; do [ -f "$d/libPstream.so" ] && P="$d/libPstream.so"; done
[ -n "$P" ] && exec env LD_PRELOAD="$P" "$@"
exec "$@"
EOF
chmod +x esi_run esi_par
mkdir -p esi && cp -r esi_case/. esi/ && cp -r constant/polyMesh esi/constant/ || {{ echo "##FAILED solve could not set up the v2412 case"; cp log.* "$W/" 2>/dev/null; exit 4; }}
rm -f esi/constant/polyMesh/cellLevel esi/constant/polyMesh/pointLevel esi/constant/polyMesh/level0Edge esi/constant/polyMesh/cellProc
cd esi
{'step decompose2 ../esi_run decomposePar -force' if par else ''}
{'' if self.gas else f"step init ../esi_run {empi if par else ''} potentialFoam {'-parallel' if par else ''}"}
step solve ../esi_run {empi if par else ''} {self.gas['app'] if self.gas else 'simpleFoam'} {'-parallel' if par else ''}
{'step reconstruct ../esi_run reconstructPar -latestTime' if par else ''}
{'../esi_run simpleFoam -postProcess -func yPlus -latestTime > log.yplus 2>&1 || true' if self.wall_law else ''}
cp log.* .. 2>/dev/null
cd ..
T=$(ls -d esi/[0-9]* | sed 's#esi/##' | sort -g | tail -1)
[ -n "$T" ] && [ "$T" != "0" ] || {{ echo "##FAILED solve no result time"; cp log.* "$W/" 2>/dev/null; exit 5; }}
rm -rf "$T" && mkdir "$T" && for f in U p k omega epsilon nuTilda nut T rho wallShearStress; do [ -f "esi/$T/$f" ] && cp "esi/$T/$f" "$T/"; done
rm -rf postProcessing && cp -r esi/postProcessing . 2>/dev/null
"""
        # run.pid through the quoted $W: the path pasted in "..." let a $ or ` in a folder name send it elsewhere, and
        # Stop could not end the run (review 2026-12-24). The run's copy in the Linux file system is removed when the
        # script ends - after a fetch, a failure (logs copied first) or a Stop: WSL's disk image never shrinks, and the
        # copy was kept until the study's next run (review 2026-12-24). The rm of the trap ignores the next TERM and HUP and
        # does not carry the run's tag: Stop sends several of them, and a KILL to whatever is tagged, and they ended an rm that
        # was still at work (2026-12-25, 3 of 3 in a trial). Results that could not be fetched are kept: with a full disk
        # hours of solving went with the copy.
        return f"""#!/bin/bash
set -o pipefail
source {self.install['bashrc']} || {{ echo "ERROR cannot source OpenFOAM"; exit 2; }}
W={shlex.quote(win)}
echo $$ > "$W/run.pid"
R="$HOME/.flowstudio/runs/{self.run_id}"
KEEP=
trap '[ -n "$KEEP" ] || {{ trap "" TERM HUP; cd / && env -u SOLVERSTUDIO_JOB rm -rf "$R"; }}' EXIT
step() {{ local name=$1; shift; echo "##STEP $name"; "$@" 2>&1 | tee "log.$name"; local rc=${{PIPESTATUS[0]}};
         if [ $rc -ne 0 ]; then echo "##FAILED $name rc=$rc"; cp log.* "$W/" 2>/dev/null; exit $rc; fi; }}
echo "##STEP copy"
rm -rf "$R" && mkdir -p "$R" && cp -r "$W/case/." "$R/" && cd "$R" || exit 3
step features surfaceFeatures
step background blockMesh
{f'step decompose decomposePar -copyZero -force' if par else ''}
step snappy {mpi if par else ''} snappyHexMesh -overwrite {'-parallel' if par else ''}
step check {mpi if par else ''} checkMesh {'-parallel' if par else ''} -constant
{solve}
{recon}
step convert foamToVTK {'-constant' if self.mesh_only else '-latestTime'}
echo "##STEP fetch"
rm -rf "$W/VTK" "$W/postProcessing"
kept() {{ KEEP=1; echo "##FAILED fetch: $1 could not be copied into the study folder - is the disk full? The computed results stay in WSL, in $R (folders VTK and postProcessing), until this study is run again."; cp log.* "$W/" 2>/dev/null; exit 6; }}
cp -r VTK "$W/" || kept "the results"
if [ -d postProcessing ]; then cp -r postProcessing "$W/" || kept "the goal histories"; fi
cp log.* "$W/" 2>/dev/null
echo "##DONE"
"""

    def start(self):
        rc = _runctl()
        if rc is not None:                  # the caller's run (if any) stays active in the job's thread
            self.thread = rc.thread(self._run)
            return
        self.thread = threading.Thread(target=self._run, daemon=True)
        self.thread.start()

    def cancel(self):
        self._cancel = True
        if self.native:                     # only the program this job started (one at a time) is stopped
            p = self._proc
            if p and p.poll() is None:
                p.kill()
            return
        pidf = os.path.join(self.workdir, "run.pid")
        try:
            pid = open(pidf).read().strip()
            if pid.isdigit():
                _wsl(self.install["distro"], f"kill -TERM -- -{pid} 2>/dev/null; pkill -TERM -g {pid} 2>/dev/null; true",
                     timeout=30)
        except (OSError, subprocess.TimeoutExpired):
            pass
        p = self._proc
        if p and p.poll() is None:
            rc = _runctl()
            if rc is not None:
                rc._kill_tree(p)            # wsl.exe and its helper processes (by PID)
            else:
                p.kill()

    # ------------------------------------------------------------------ Windows-native run
    def _native_steps(self):
        """(log name, program and arguments) in order; the same steps as the WSL script, all on v2412."""
        vtk = ["foamToVTK", "-legacy", "-ascii"]
        # -legacy: the layout results.py reads (VTK/<case>_<time>.vtk, VTK/<patch>/<patch>_<time>.vtk); -ascii: the
        # MinGW build writes its binary VTK through a text-mode stream (every LF byte becomes CR LF), which VTK's
        # reader cannot read (it crashed, 2026-12-11). This build's -poly-decomp (split polyhedra as OpenFOAM 13's
        # foamToVTK does) stops with an access violation, so the polyhedra are split afterwards (split_polyhedra).
        steps = [("features", ["surfaceFeatureExtract"]), ("background", ["blockMesh"]),
                 ("snappy", ["snappyHexMesh", "-overwrite"]), ("check", ["checkMesh", "-latestTime"])]
        if os.path.isdir(os.path.join(self.workdir, "case", "esi_case", "constant", "polyMesh")):
            # the case brings its own mesh (flowstudio/plate2d.py: the structured, wall-resolved flat-plate grid of
            # the benchmarks): no meshing, only the check
            steps = steps[3:]
        if self.mesh_only:
            return steps + [("convert", vtk + ["-constant"])]
        if not self.gas:
            steps.append(("init", ["potentialFoam"]))
        steps.append(("solve", [self.gas["app"] if self.gas else "simpleFoam"]))
        if self.wall_law:
            steps.append(("yplus", ["simpleFoam", "-postProcess", "-func", "yPlus", "-latestTime"]))
        return steps + [("convert", vtk + ["-latestTime"])]

    @staticmethod
    def _native_scoped_names(case):
        """Windows file names cannot hold ':', so the Windows build joins scoped field names with '_': the
        thermophysics' compressibility is 'thermo_psi' there, 'thermo:psi' on Linux (found 2026-12-11: "failed lookup
        of thermo:psi ... available objects of type volScalarField: ... thermo_psi"). The gas cases name it in their
        boundary conditions (totalPressure, totalTemperature, waveTransmissive); rename it in the run's copy only."""
        pat = re.compile(r"(?<![:\w])thermo:(?!:)(\w+)")
        for sub in ("0", "system", "constant"):
            d = os.path.join(case, sub)
            if not os.path.isdir(d):
                continue
            for f in os.listdir(d):
                p = os.path.join(d, f)
                if not os.path.isfile(p) or os.path.getsize(p) > 5_000_000:
                    continue
                with open(p, encoding="ascii", errors="surrogateescape") as fh:
                    txt = fh.read()
                new = pat.sub(r"thermo_\1", txt)
                if new != txt:
                    with open(p, "w", encoding="ascii", errors="surrogateescape", newline="\n") as fh:
                        fh.write(new)

    def _native_root(self):
        """Run folder: <workdir>/native, the case in native/esi (so the cases' "$FOAM_CASE/../stop" is native/stop)."""
        return os.path.join(self.workdir, "native")

    def _native_fetch(self, case, results=True):
        """Copy the logs (and move the VTK and postProcessing folders) up to the study folder, as the WSL run does, then
        remove the run folder: a copy of the results and the run's mesh and fields stayed in <workdir>/native until the
        next run (72 MB on the Mach 2 cone, gigabytes on a production mesh; review 2026-12-24). Nothing reads it later:
        the results, a project opened again and the SU2 cross-check read the study folder; a run starts afresh."""
        for f in os.listdir(case):
            if f.startswith("log."):
                shutil.copyfile(os.path.join(case, f), os.path.join(self.workdir, f))
        if results:
            for d in ("VTK", "postProcessing"):
                dst = os.path.join(self.workdir, d)
                shutil.rmtree(dst, ignore_errors=True)
                if os.path.exists(dst):     # a move would put the new folder inside the old one
                    raise OSError(f"the earlier results in {dst} could not be removed - is a file in it open in "
                                  f"another program?")
                if os.path.isdir(os.path.join(case, d)):
                    shutil.move(os.path.join(case, d), dst)
        if not self.keep_run_folder:
            shutil.rmtree(self._native_root(), ignore_errors=True)

    def _native_lines(self):
        """Run every step natively and yield the console lines with the WSL script's ##STEP / ##FAILED / ##DONE
        markers, so _run parses both kinds of run the same way. Sets self._native_rc."""
        self._native_rc = 0
        root = self._native_root()
        case = os.path.join(root, "esi")
        yield "##STEP copy"
        shutil.rmtree(root, ignore_errors=True)
        try:
            shutil.copytree(os.path.join(self.workdir, "case", "esi_case"), case)
            self._native_scoped_names(case)
        except OSError as e:
            self._native_rc = 3
            yield f"##FAILED copy {e}"
            return
        with open(os.path.join(root, "run.pid"), "w") as fh:
            fh.write(str(os.getpid()))
        try:
            yield from self._native_programs(case)
        except BaseException as e:
            # the run was stopped between two programs (the next one is refused with "Stopped"): the logs so far, and the
            # run folder goes - it stayed until the study's next run, gigabytes on a production mesh (2026-12-25)
            if type(e).__name__ == "Stopped":
                self._native_fetch(case, results=False)
            raise

    def _native_programs(self, case):
        env = native_env(self.install)
        for name, args in self._native_steps():
            if self._cancel:
                self._native_rc = 1
                self._native_fetch(case, results=False)      # (the logs so far; the run folder goes)
                return
            yield f"##STEP {name}"
            with open(os.path.join(case, f"log.{name}"), "w", encoding="utf-8", errors="replace") as log:
                try:
                    rc_ = _runctl()                 # inside a run: recorded (Stop ends it), refused once stopped
                    start = rc_.popen if rc_ is not None else subprocess.Popen
                    self._proc = start([native_exe(self.install, args[0]), *args[1:]], cwd=case, env=env,
                                       stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                       errors="replace", creationflags=NOWIN, stdin=subprocess.DEVNULL)
                except OSError as e:
                    self._native_rc = 2
                    yield f"##FAILED {name} cannot start {args[0]}: {e}"
                    self._native_fetch(case, results=False)
                    return
                for line in self._proc.stdout:
                    log.write(line)
                    yield line
                rc = self._proc.wait()
            if rc != 0 and name == "yplus" and not self._cancel:
                yield "FlowStudio: the wall distance (y+) could not be evaluated; the solution is not affected"
                continue
            if rc != 0:
                self._native_rc = rc or 1
                yield f"##FAILED {name} rc={rc}"
                self._native_fetch(case, results=False)
                return
            if name == "solve" and self.gas and not self.mesh_only:
                self._averages(case)
            if name == "solve":
                times = [float(t) for t in os.listdir(case) if re.fullmatch(r"[0-9]+(\.[0-9]*)?([eE][-+]?[0-9]+)?", t)
                         and os.path.isdir(os.path.join(case, t))]
                if not times or max(times) <= 0:
                    self._native_rc = 5
                    yield "##FAILED solve no result time"
                    self._native_fetch(case, results=False)
                    return
            if name == "convert":
                try:
                    from solverstudio.core.vtk_safe import off_thread     # (VTK: not in this worker thread)
                    n = off_thread(split_polyhedra, os.path.join(case, "VTK"))
                except Exception as e:  # noqa: BLE001
                    self._native_rc = 6
                    yield f"##FAILED convert could not split the polyhedral cells: {type(e).__name__}: {e}"
                    self._native_fetch(case, results=False)
                    return
                yield f"FlowStudio: {n} polyhedral cells split into tetrahedra for the result files"
        yield "##STEP fetch"
        self._native_fetch(case)
        yield "##DONE"

    def _may_swing(self):
        """Averages are made for a gas without friction on the Windows solver."""
        return bool(self.native and self.gas and not self.gas.get("viscous"))

    def _averages(self, case):
        """Of a flow that swings around a steady average the averaged fields (pMean ...) become the results; of any other
        run they are removed."""
        if self.swing is None and not self.stopped_on_goals and self._may_swing():
            self.swing = self.monitor.swing(self.steps)
        for t in os.listdir(case):
            if not re.fullmatch(r"[1-9][0-9]*", t):
                continue
            for f in os.listdir(os.path.join(case, t)):
                if not f.endswith("Mean"):
                    continue
                src = os.path.join(case, t, f)
                if self.swing is None:
                    os.remove(src)
                    continue
                with open(src, "rb") as fh:
                    data = fh.read()
                with open(os.path.join(case, t, f[:-4]), "wb") as fh:       # (the file's header names the field too)
                    fh.write(re.sub(rb"(object\s+)" + f.encode() + rb"\s*;", rb"\g<1>" + f[:-4].encode() + b";", data, count=1))
                os.remove(src)

    def _request_stop(self):
        """Goals settled: ask the solver to write and stop (its stopAtFile / abort function object)."""
        if self.native:
            with open(os.path.join(self._native_root(), "stop"), "w") as fh:
                fh.write("stop\n")
        else:
            _wsl(self.install["distro"], f'touch "$HOME/.flowstudio/runs/{self.run_id}/stop"')

    def _run(self):
        try:
            rc_ = _runctl()
            run = rc_.current() if rc_ is not None else None
            if run is not None:                 # inside a run: Stop also ends this job (WSL process group or the
                run.cancels.append(self.cancel)     # native program), and the hang watchdog uses OpenFOAM's limit
                run.stage = "OpenFOAM"
            if self.native:
                lines = self._native_lines()
            else:
                path = os.path.join(self.workdir, "run.sh")
                try:                            # a process id left by an earlier run must never be what cancel() ends
                    os.remove(os.path.join(self.workdir, "run.pid"))
                except OSError:
                    pass
                with open(path, "w", encoding="utf-8", newline="\n") as fh:
                    fh.write(self.script())
                cmd = ["wsl.exe", "-d", self.install["distro"], "--exec", "setsid", "--wait", "bash", wsl_path(path)]
                if rc_ is not None:             # tagged, recorded, refused once the run is stopped
                    self._proc = rc_.popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                           errors="replace", creationflags=NOWIN, stdin=subprocess.DEVNULL)
                else:
                    self._proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                                  errors="replace", creationflags=NOWIN, stdin=subprocess.DEVNULL)
                lines = self._proc.stdout
            step, done, failed, last_err = "copy", False, None, []
            weights = {"copy": 0.01, "features": 0.02, "background": 0.03, "decompose": 0.05, "snappy": 0.10,
                       "check": 0.25, "meshjoin": 0.26, "decompose2": 0.265, "init": 0.27, "solve": 0.28,
                       "reconstruct": 0.93, "yplus": 0.94, "convert": 0.95, "fetch": 0.99}
            res = {}
            goals, fp = {}, None
            it = 0
            rc_ = _runctl()
            for line in lines:
                line = line.rstrip()
                if rc_ is not None:
                    rc_.touch()             # a sign of life for the hang watchdog
                self.on_line(line)
                m = _STEP.match(line)
                if m:
                    step = m.group(1)
                    last_err = []                # a warning of a step that went on is not the reason of a failure
                    self.on_progress(weights.get(step, 0.0), self._label(step))
                    continue
                if line.startswith("##FAILED"):
                    failed = line
                elif line.startswith("##DONE"):
                    done = True
                elif "FOAM FATAL" in line or "--> FOAM" in line:
                    last_err.append(line.strip())
                elif last_err and len(last_err) < 12 and line.strip():
                    last_err.append(line.strip())
                m = _CELLS.match(line)
                if m and step == "check":
                    self.cells = int(m.group(1))
                if step == "solve":
                    m = _TIME.match(line)
                    if m:
                        if res:
                            self.on_iter(it, dict(res))
                        if goals:
                            self.monitor.add(it, goals)
                            sp = self.monitor.spread(it)
                            self.on_goals(it, dict(goals), sp)
                            if sp is not None and sp < self.monitor.tol and not self.stopped_on_goals:
                                self.stopped_on_goals = True
                                self.on_line(f"FlowStudio: all goals changed less than {self.monitor.tol * 100:g} % "
                                             f"over the last iterations - stopping at iteration {it}")
                                self._request_stop()
                            elif (self._may_swing() and it % 50 == 0 and not self.stopped_on_goals and self.swing is None):
                                self.swing = self.monitor.swing(it)
                                if self.swing is not None:
                                    self.on_line(f"FlowStudio: the results swing by {self.swing * 100:.2g} % around averages "
                                                 f"that stand still - stopping at iteration {it}, the averages are kept")
                                    self._request_stop()
                            goals = {}
                        it = int(float(m.group(1)))
                        self.steps = it
                        res = {}
                        f = 0.28 + 0.65 * min(it / max(self.max_iter, 1), 1.0)
                        self.on_progress(f, f"Solving: iteration {it} of up to {self.max_iter}")
                    m = _RES.search(line)
                    if m and m.group(1) not in res and float(m.group(2)) > 0:   # explicit (diagonal) solves report 0
                        res[m.group(1)] = float(m.group(2))
                    m = _GP.search(line) or _GQ.search(line)
                    if m:                       # by the expression that matched: "sum(bc0) of phi" holds "of p" too,
                        # so every flow rate was stored as a pressure goal, over the pressure (review 2026-12-24)
                        goals[("p:" if m.re is _GP else "q:") + m.group(1)] = float(m.group(2))
                    low = line.lower()                # OpenFOAM 13: "sum of forces", v2412: "Sum of forces"
                    if "sum of forces" in low:
                        fp = []
                    elif "sum of moments" in low:
                        fp = None
                    elif fp is not None:
                        m = _GF.match(line)
                        if m:
                            fp.append([float(x) for x in m.group(2).split()])
                            if len(fp) == 2:
                                tot = [a + b for a, b in zip(*fp)]
                                goals["F"] = sum(x * x for x in tot) ** 0.5
                                if self.gas and self.gas.get("viscous"):
                                    # the friction as a goal of its own: inside "F" the pressure hid it - the Mach 2 plate
                                    # (pressure 4.8 mN, friction 0.15 mN) stopped as settled at iteration 8269 with the
                                    # friction still falling by 0.5 % in the last tenth of the run, 3 % above the value
                                    # it settles at (found 2026-12-25)
                                    goals["V"] = sum(x * x for x in fp[1]) ** 0.5
            if res:
                self.on_iter(it, dict(res))
            rc = self._native_rc if self.native else self._proc.wait()
            if self._cancel:
                return self.on_done(False, "Stopped by user")
            if not done or rc != 0:
                msg = f"OpenFOAM stopped at step '{self._label(step)}'"
                if last_err:
                    msg += ":\n" + "\n".join(last_err[:12])
                elif failed:
                    msg += f" ({failed[len('##FAILED '):]})"
                return self.on_done(False, msg)
            if not self.mesh_only:
                avg = os.path.join(self.workdir, AVERAGED)
                if self.swing is not None:
                    with open(avg, "w", encoding="utf-8") as fh:
                        json.dump({"iterations": SWING_WINDOW, "swing": self.swing}, fh)
                elif os.path.exists(avg):
                    os.remove(avg)
                note = os.path.join(self.workdir, UNSETTLED)       # kept with the results: results panel, report
                why = self.unsettled(it)
                if why:
                    with open(note, "w", encoding="utf-8") as fh:
                        fh.write(why)
                elif os.path.exists(note):
                    os.remove(note)
                why = f". {why}" if why else ""
            self.on_done(True, f"Finished ({self.cells or '?'} cells, {it} iterations){why}" if not self.mesh_only
                         else f"Mesh created ({self.cells or '?'} cells)")
        except Exception as e:  # noqa: BLE001
            self.on_done(False, f"{type(e).__name__}: {e}")
        except BaseException as e:          # SolverStudio's run control: the run was stopped
            if type(e).__name__ != "Stopped":
                raise
            self.on_done(False, "Stopped by user")

    def unsettled(self, it) -> str:
        """Empty when the goals had settled; else the warning that the iteration limit ended the run first (a gas plate
        stopped at its limit showed 32 % too much friction with nothing said about it, 2026-12-16)."""
        if self.stopped_on_goals or self.swing is not None or not self.monitor.hist:
            return ""
        sp = self.monitor.spread(it)
        if sp is not None and sp < self.monitor.tol:
            return ""
        how = (f"the results were still changing by {sp * 100:.2g} % (most of all {self.monitor.moving})" if sp is not None else
               "the flow had not settled")
        return (f"NOT SETTLED: the iteration limit was reached while {how} - raise Maximum iterations and run again "
                "before relying on these values")

    def _label(self, step):
        if self.native and step == "copy":
            return "Preparing the run folder"
        return _LABEL.get(step, step)


_LABEL = {"copy": "Copying the case into WSL", "features": "Extracting feature edges",
          "background": "Background mesh", "decompose": "Splitting for parallel run",
          "snappy": "Meshing (snappyHexMesh)", "check": "Checking the mesh", "init": "Initial (potential) flow field", "solve": "Solving",
          "reconstruct": "Collecting parallel results", "yplus": "Distance of the first cells from the walls",
          "convert": "Converting results",
          "meshjoin": "Joining the mesh", "decompose2": "Splitting for the parallel solve",
          "fetch": "Copying results back"}
