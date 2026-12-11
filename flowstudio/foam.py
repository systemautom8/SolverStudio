"""Run OpenFOAM inside WSL from Windows.

The case is written on the Windows side (<project>_results/<study>/case), copied into the
Linux file system (~/.flowstudio/runs/<id>, much faster than /mnt/c for OpenFOAM's many
small files), meshed and solved in parallel there, and the results (VTK, postProcessing,
logs) are copied back. Progress lines are parsed from the streamed console output.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import subprocess
import sys
import threading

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
    return f"/mnt/{drive[0].lower()}" + rest.replace("\\", "/")


def _runctl():
    """SolverStudio's run control (core/runctl.py), or None when FlowStudio runs on its own."""
    try:
        from solverstudio.core import runctl
        return runctl
    except ImportError:
        return None


def _wsl(distro, cmd, timeout=60):
    return subprocess.run(["wsl.exe", "-d", distro, "--exec", "bash", "-c", cmd], capture_output=True,
                          text=True, timeout=timeout, creationflags=NOWIN)


def list_distros() -> list[str]:
    if _pinned():
        return [_pinned()]
    try:
        out = subprocess.run(["wsl.exe", "-l", "-q"], capture_output=True, timeout=30, creationflags=NOWIN).stdout
    except (OSError, subprocess.TimeoutExpired):
        return []
    txt = out.decode("utf-16-le", errors="ignore") if b"\x00" in out else out.decode(errors="ignore")
    return [l.strip().strip("\x00") for l in txt.splitlines() if l.strip().strip("\x00")]


def find_install(refresh=False) -> dict | None:
    """{'distro': name, 'bashrc': path, 'version': str, 'cores': n} for the newest OpenFOAM found."""
    if os.environ.get("SOLVERSTUDIO_NO_WSL", "") not in ("", "0"):      # test switch: as on a PC without WSL
        return None
    cfg = load_config()
    if not refresh and cfg.get("openfoam"):
        return cfg["openfoam"]
    best = None
    for d in list_distros():
        try:
            r = _wsl(d, "for b in /opt/openfoam*/etc/bashrc; do [ -f $b ] && echo $b; done; nproc", timeout=60)
        except (OSError, subprocess.TimeoutExpired):
            continue
        lines = [l.strip() for l in r.stdout.splitlines() if l.strip()]
        rcs = [l for l in lines if l.endswith("/etc/bashrc")]
        cores = int(lines[-1]) if lines and lines[-1].isdigit() else 2
        for rc in rcs:
            m = re.search(r"openfoam(\d+)", rc)
            ver = int(m.group(1)) if m else 0
            if best is None or ver > best["version"]:
                best = {"distro": d, "bashrc": rc, "version": ver, "cores": cores}
    if best:
        cfg["openfoam"] = best
        save_config(cfg)
    return best


def esi_env(install: dict | None, refresh=False) -> str | None:
    """Path (in WSL) of a conda environment holding OpenFOAM v2412 (ESI), or None.

    OpenFOAM 13 over-predicts viscous wall forces here (sphere at Re 100: Cd +14 %; v2412 on the identical mesh
    and settings: +3 %, measured 2026-12-07), so when v2412 is installed it does the solving and OpenFOAM 13 is
    used for meshing and for converting the results only.
    Install without admin rights:  conda create -n of2412 -c conda-forge openfoam=2412
    """
    if not install:
        return None
    cfg = load_config()
    if not refresh and "esi" in cfg:
        return cfg["esi"] or None
    env = None
    try:
        r = _wsl(install["distro"], 'for e in "$HOME"/miniconda3/envs/of2412 "$HOME"/miniforge3/envs/of2412 '
                                    '"$HOME"/.conda/envs/of2412; do [ -x "$e/bin/simpleFoam" ] && '
                                    '[ -f "$e/etc/conda/activate.d/openfoam_activate.sh" ] && echo "$e" && break; done',
                 timeout=60)
        env = (r.stdout.strip().splitlines() or [""])[0].strip() or None
    except (OSError, subprocess.TimeoutExpired):
        return None
    cfg["esi"] = env or ""
    save_config(cfg)
    return env


def default_ranks(install: dict, est_cells: float) -> int:
    """Number of MPI processes. `cores` is the number of logical processors WSL reports. More processes than
    physical cores is ruinous with MPI (every process spins while it waits): measured 2026-12-07 on a 16-core /
    22-thread hybrid CPU with 114,000 cells - 8 and 12 processes 0.065 s per step, 16 processes 0.11 s, 20 processes
    1.11 s. Above 8 logical processors at most half of them plus one are used."""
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

    Goals are grouped (pressures, flow rates, wall force); a group's spread over the
    trailing window is compared with the group's largest magnitude, so a goal that is
    exactly zero (an outlet held at 0 Pa) does not block convergence.
    """

    def __init__(self, tol=1e-3, min_iter=50, window=30):
        self.tol, self.min_iter, self.window = tol, min_iter, window
        self.hist: dict[str, list] = {}

    def add(self, it, goals: dict):
        for k, v in goals.items():
            self.hist.setdefault(k, []).append((it, v))

    def spread(self, it):
        if it < self.min_iter:
            return None
        w = max(self.window, int(0.1 * it))
        worst = 0.0
        for grp in ("p:", "q:", "F"):
            keys = [k for k in self.hist if k.startswith(grp)]
            if not keys:
                continue
            tails = [[v for i, v in self.hist[k] if i > it - w] for k in keys]
            if any(len(t) < w * 0.8 for t in tails):
                return None
            scale = max(max(abs(x) for x in t) for t in tails) or 1e-30
            worst = max(worst, max((max(t) - min(t)) / scale for t in tails))
        return worst

    def converged(self, it):
        s = self.spread(it)
        return s is not None and s < self.tol


class Job:
    """Mesh + solve + convert. Callbacks run in a worker thread."""

    STEPS = ["copy", "features", "background", "decompose", "snappy", "check", "solve", "reconstruct",
             "convert", "fetch"]

    def __init__(self, install, workdir, ranks, max_iter, on_line=None, on_progress=None, on_iter=None,
                 on_done=None, mesh_only=False, goal_tol=1e-3, on_goals=None):
        self.install, self.workdir, self.ranks, self.max_iter = install, workdir, int(ranks), int(max_iter)
        self.on_line = on_line or (lambda s: None)
        self.on_progress = on_progress or (lambda f, msg: None)
        self.on_iter = on_iter or (lambda it, res: None)
        self.on_done = on_done or (lambda ok, msg: None)
        self.mesh_only = mesh_only
        self.monitor = GoalMonitor(goal_tol)
        self.on_goals = on_goals or (lambda it, goals, spread: None)
        self.stopped_on_goals = False
        self._proc = None
        self._cancel = False
        self.cells = None
        self.run_id = hashlib.sha1(os.path.abspath(workdir).lower().encode()).hexdigest()[:12]
        self.esi = esi_env(install)
        self.solver_name = "OpenFOAM v2412" if self.esi else f"OpenFOAM {install.get('version', '')}"
        self.gas = None                     # compressible run parameters written by gas.write_esi_case
        try:
            with open(os.path.join(workdir, "case", "gas_run.json"), encoding="utf-8") as fh:
                self.gas = json.load(fh)
        except (OSError, ValueError):
            pass
        if self.gas:                        # no "goals settled" stop before the flow has crossed the part
            self.monitor.min_iter = max(self.monitor.min_iter, int(self.gas.get("min_iter", 0)))
        self.steps = 0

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
mkdir -p esi && cp -r esi_case/. esi/ && cp -r constant/polyMesh esi/constant/ || exit 4
rm -f esi/constant/polyMesh/cellLevel esi/constant/polyMesh/pointLevel esi/constant/polyMesh/level0Edge esi/constant/polyMesh/cellProc
cd esi
{'step decompose2 ../esi_run decomposePar -force' if par else ''}
{'' if self.gas else f"step init ../esi_run {empi if par else ''} potentialFoam {'-parallel' if par else ''}"}
step solve ../esi_run {empi if par else ''} {self.gas['app'] if self.gas else 'simpleFoam'} {'-parallel' if par else ''}
{'step reconstruct ../esi_run reconstructPar -latestTime' if par else ''}
cp log.* .. 2>/dev/null
cd ..
T=$(ls -d esi/[0-9]* | sed 's#esi/##' | sort -g | tail -1)
[ -n "$T" ] && [ "$T" != "0" ] || {{ echo "##FAILED solve no result time"; cp log.* "$W/" 2>/dev/null; exit 5; }}
rm -rf "$T" && mkdir "$T" && for f in U p k omega epsilon nuTilda nut T rho wallShearStress; do [ -f "esi/$T/$f" ] && cp "esi/$T/$f" "$T/"; done
rm -rf postProcessing && cp -r esi/postProcessing . 2>/dev/null
"""
        return f"""#!/bin/bash
set -o pipefail
source {self.install['bashrc']} || {{ echo "ERROR cannot source OpenFOAM"; exit 2; }}
echo $$ > "{win}/run.pid"
W="{win}"
R="$HOME/.flowstudio/runs/{self.run_id}"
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
rm -rf "$W/VTK" "$W/postProcessing"; cp -r VTK "$W/" 2>/dev/null; cp -r postProcessing "$W/" 2>/dev/null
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

    def _run(self):
        try:
            path = os.path.join(self.workdir, "run.sh")
            try:                            # a process id left by an earlier run must never be what cancel() ends
                os.remove(os.path.join(self.workdir, "run.pid"))
            except OSError:
                pass
            with open(path, "w", encoding="ascii", newline="\n") as fh:
                fh.write(self.script())
            cmd = ["wsl.exe", "-d", self.install["distro"], "--exec", "setsid", "--wait", "bash", wsl_path(path)]
            rc_ = _runctl()
            if rc_ is not None:             # inside a run: tagged, recorded, refused once the run is stopped
                run = rc_.current()
                if run is not None:
                    run.cancels.append(self.cancel)     # Stop also ends the job's process group in WSL
                    run.stage = "OpenFOAM"              # the hang watchdog's limit
                self._proc = rc_.popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                       errors="replace", creationflags=NOWIN, stdin=subprocess.DEVNULL)
            else:
                self._proc = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                              errors="replace", creationflags=NOWIN, stdin=subprocess.DEVNULL)
            step, done, failed, last_err = "copy", False, None, []
            weights = {"copy": 0.01, "features": 0.02, "background": 0.03, "decompose": 0.05, "snappy": 0.10,
                       "check": 0.25, "meshjoin": 0.26, "decompose2": 0.265, "init": 0.27, "solve": 0.28,
                       "reconstruct": 0.93, "convert": 0.95, "fetch": 0.99}
            res = {}
            goals, fp = {}, None
            it = 0
            rc_ = _runctl()
            for line in self._proc.stdout:
                line = line.rstrip()
                if rc_ is not None:
                    rc_.touch()             # a sign of life for the hang watchdog
                self.on_line(line)
                m = _STEP.match(line)
                if m:
                    step = m.group(1)
                    self.on_progress(weights.get(step, 0.0), _LABEL.get(step, step))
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
                                _wsl(self.install["distro"], f'touch "$HOME/.flowstudio/runs/{self.run_id}/stop"')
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
                    if m:
                        goals[("p:" if "of p" in line else "q:") + m.group(1)] = float(m.group(2))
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
            if res:
                self.on_iter(it, dict(res))
            rc = self._proc.wait()
            if self._cancel:
                return self.on_done(False, "Stopped by user")
            if not done or rc != 0:
                msg = f"OpenFOAM stopped at step '{_LABEL.get(step, step)}'"
                if last_err:
                    msg += ":\n" + "\n".join(last_err[:12])
                return self.on_done(False, msg)
            self.on_done(True, f"Finished ({self.cells or '?'} cells, {it} iterations)" if not self.mesh_only
                         else f"Mesh created ({self.cells or '?'} cells)")
        except Exception as e:  # noqa: BLE001
            self.on_done(False, f"{type(e).__name__}: {e}")
        except BaseException as e:          # SolverStudio's run control: the run was stopped
            if type(e).__name__ != "Stopped":
                raise
            self.on_done(False, "Stopped by user")


_LABEL = {"copy": "Copying the case into WSL", "features": "Extracting feature edges",
          "background": "Background mesh", "decompose": "Splitting for parallel run",
          "snappy": "Meshing (snappyHexMesh)", "check": "Checking the mesh", "init": "Initial (potential) flow field", "solve": "Solving",
          "reconstruct": "Collecting parallel results", "convert": "Converting results",
          "meshjoin": "Joining the mesh", "decompose2": "Splitting for the parallel solve",
          "fetch": "Copying results back"}
