"""Free-surface flow (2-D, vertical plane) on two independent SPH engines.

Engines (two run; the first two of available() that are not switched off):
  Windows-native, no WSL:  SPlisHSPlasH 3.0 (pySPlisHSPlasH, DFSPH - incompressible; in the Windows solver pack,
                           splish_case.py) and SolverStudio SPH (the program's own weakly compressible SPH, own_sph.py)
  through WSL:             DualSPHysics 5.4 (CPU build) and PySPH (WCSPH) - used when the Windows solver pack is not
                           installed (SOLVERSTUDIO_NO_WSL=1 hides them)
Study: rectangular tank (length x height, m) with a block of water released from rest at t = 0 (dam break /
column collapse / sloshing start). Both engines get the same geometry, particle spacing and end time.
Outputs compared: surge-front position history (front = farthest fluid particle that has at least two
neighbours within 1.5 dp, so a lone splash droplet does not count), time the front reaches the far wall - to every side
on which the column has room to run -, and the water: as much of it at the start as the column drawn holds, and none
lost on the way. Not compared: what happens once the front has hit a wall, the height of the water, pressures (none
are given).
Reference (tests/bench_sph.py): Martin & Moyce (1952) Tables 1, 2 and 6, columns as high as wide and twice as high.
"""
from __future__ import annotations

import hashlib
import json
import os
import subprocess
import sys
import time
import zipfile
from dataclasses import dataclass, asdict

import numpy as np

from ...core import wsl

DSPH = "~/DualSPHysics/bin/linux"
PYSPH_PY = "~/miniconda3/envs/sph/bin/python"
SPLISH = "SPlisHSPlasH"
OWN = "SolverStudio SPH"
NATIVE_ENGINES = (SPLISH, OWN)                  # Windows-native: the pair that runs without WSL
WSL_ENGINES = ("DualSPHysics", "PySPH")
ENGINES = NATIVE_ENGINES + WSL_ENGINES
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))       # folder holding the solverstudio package
NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0


def _distro():
    return wsl.distro_for("ccx") or "Ubuntu"


def _sh(cmd, timeout):
    r = wsl.run(_distro(), cmd, timeout=timeout)
    return r.returncode, (r.stdout or "") + (r.stderr or "")


def _nproc():
    return wsl.nproc(_distro())


@dataclass
class SphStudy:
    name: str = "Dam break"
    tank_l: float = 4.0         # m
    tank_h: float = 4.0
    block_x0: float = 0.0       # left edge of the water block (m)
    block_w: float = 1.0
    block_h: float = 2.0
    dx: float = 0.02            # particle spacing (m)
    tf: float = 0.8             # end time (s)
    out_dt: float = 0.01        # output interval (s)

    def to_dict(self):
        return asdict(self)


# ------------------------------------------------------------------------------ DualSPHysics
_XML = """<?xml version="1.0" encoding="UTF-8" ?>
<case>
  <casedef>
    <constantsdef>
      <gravity x="0" y="0" z="-9.81" />
      <rhop0 value="1000" />
      <rhopgradient value="2" />
      <hswl value="0" auto="true" />
      <gamma value="7" />
      <speedsystem value="0" auto="true" />
      <coefsound value="20" />
      <speedsound value="0" auto="true" />
      <coefh value="1.0" />
      <cflnumber value="0.2" />
    </constantsdef>
    <mkconfig boundcount="240" fluidcount="9" />
    <geometry>
      <definition dp="{dx}">
        <pointref x="0" y="0" z="0" />
        <pointmin x="-1" y="0" z="-1" />
        <pointmax x="{pmx}" y="0" z="{pmz}" />
      </definition>
      <commands>
        <mainlist>
          <setdrawmode mode="full" />
          <setmkfluid mk="0" />
          <drawbox>
            <boxfill>solid</boxfill>
            <point x="{bx}" y="-1" z="0" />
            <size x="{bw}" y="2" z="{bh}" />
          </drawbox>
          <setmkbound mk="0" />
          <drawbox>
            <boxfill>bottom | left | right | front | back</boxfill>
            <point x="0" y="-1" z="0" />
            <size x="{tl}" y="2" z="{th}" />
          </drawbox>
        </mainlist>
      </commands>
    </geometry>
  </casedef>
  <execution>
    <parameters>
      <parameter key="StepAlgorithm" value="1" />
      <parameter key="VerletSteps" value="40" />
      <parameter key="Kernel" value="2" />
      <parameter key="ViscoTreatment" value="1" />
      <parameter key="Visco" value="0.02" />
      <parameter key="ViscoBoundFactor" value="1" />
      <parameter key="DensityDT" value="2" />
      <parameter key="DensityDTvalue" value="0.1" />
      <parameter key="Shifting" value="0" />
      <parameter key="CoefDtMin" value="0.05" />
      <parameter key="DtIni" value="0" />
      <parameter key="DtMin" value="0" />
      <parameter key="DtAllParticles" value="0" />
      <parameter key="TimeMax" value="{tf}" />
      <parameter key="TimeOut" value="{out_dt}" />
      <parameter key="PartsOutMax" value="1" />
      <parameter key="RhopOutMin" value="700" />
      <parameter key="RhopOutMax" value="1300" />
      <simulationdomain>
        <posmin x="default" y="default" z="default" />
        <posmax x="default" y="default" z="default + 50%" />
      </simulationdomain>
    </parameters>
  </execution>
</case>
"""


PACK_PY = r"""import glob
import re
import numpy as np
# in frame order: by number (as text Fluid_10000 came before Fluid_1001; review 2026-12-24)
fs = sorted((f for f in glob.glob('out/csv/Fluid_*.csv') if re.search(r'Fluid_[0-9]+[.]csv$', f)),
            key=lambda f: int(re.search(r'Fluid_([0-9]+)[.]csv$', f).group(1)))
X, Z, T = [], [], []
for f in fs:
    L = open(f).read().splitlines()
    h = [i for i, l in enumerate(L) if l.lower().startswith('pos.x')]
    if not h:
        raise SystemExit('no particle table in ' + f)
    T.append(float(L[1].split(';')[0]))
    a = np.array([[float(v) for v in l.split(';')[:3]] for l in L[h[0] + 1:] if l.count(';') >= 2])
    X.append(a[:, 0])
    Z.append(a[:, 2])
o = np.empty(len(X), object)
o[:] = X
q = np.empty(len(Z), object)
q[:] = Z
np.savez('frames.npz', x=o, z=q, t=np.array(T))
"""


def run_dualsphysics(st: SphStudy, workdir, log=None, threads=0):
    os.makedirs(workdir, exist_ok=True)
    xml = _XML.format(dx=st.dx, pmx=st.tank_l + 0.5, pmz=st.tank_h + 0.5, bx=st.block_x0, bw=st.block_w,
                      bh=st.block_h, tl=st.tank_l, th=st.tank_h, tf=st.tf, out_dt=st.out_dt)
    open(os.path.join(workdir, "Case_Def.xml"), "w").write(xml)
    w = wsl.path(workdir)
    q = __import__('shlex').quote
    # run in the Linux file system (output through /mnt/c is very slow), pack the fluid frames into one npz
    run = "~/ss_runs/" + "".join(c if c.isalnum() else "_" for c in os.path.abspath(workdir))[-80:]
    omp = f"export OMP_NUM_THREADS={threads or max(_nproc() - 2, 1)}; "
    pack = PACK_PY
    open(os.path.join(workdir, "pack.py"), "w").write(pack)
    # a finished run of the identical case (and packer) is reused from its frames.npz here. The run folder in WSL -
    # every particle of every frame, bi4 + csv - goes when the command ends, finished or failed (its logs are copied
    # out first): until review 2026-12-24 it was kept for the reuse, forever, inside the WSL disk image on C:
    job = {"case": xml, "pack": hashlib.sha1(pack.encode()).hexdigest()[:12], "engine": "DualSPHysics 5.4 CPU"}
    t0 = time.time()
    if not _reuse(workdir, job):
        for f in ("dsph.log", "gencase.log", "partvtk.log"):          # (no older run's log in an error message)
            if os.path.exists(os.path.join(workdir, f)):
                os.remove(os.path.join(workdir, f))
        cmd = (f"set -e; {omp} done_() {{ cp {run}/*.log {q(w + '/')} 2>/dev/null || true; rm -rf {run}; }}; "
               f"trap done_ EXIT; rm -rf {run}; mkdir -p {run}; "
               f"cp {q(w + '/Case_Def.xml')} {q(w + '/pack.py')} {run}/; cd {run}; "
               f"export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:{DSPH}; "
               f"{DSPH}/GenCase_linux64 Case_Def out/Case -save:all > gencase.log 2>&1; "
               f"{DSPH}/DualSPHysics5.4CPU_linux64 out/Case out -svres > dsph.log 2>&1; "
               f"{DSPH}/PartVTK_linux64 -dirdata out/data -savecsv out/csv/Fluid -onlytype:-all,+fluid -vars:-all "
               f"> partvtk.log 2>&1; python3 pack.py; "
               # (under a temporary name, then renamed: a copy cut short is never taken for a finished run)
               f"cp frames.npz {q(w + '/frames.part.npz')}; mv -f {q(w + '/frames.part.npz')} {q(w + '/frames.npz')}")
        rc, out = _sh(cmd, 24 * 3600)
        if rc != 0:
            tail = out[-1500:]
            for f in ("dsph.log", "gencase.log", "partvtk.log"):
                p_ = os.path.join(workdir, f)
                if os.path.exists(p_):
                    tail += f"--- {f}" + chr(10) + "".join(open(p_, errors="replace").readlines()[-15:])
            raise RuntimeError(f"DualSPHysics failed (rc {rc}): " + tail)
    z = np.load(os.path.join(workdir, "frames.npz"), allow_pickle=True)
    xs, zs = list(z["x"]), list(z["z"])
    ts = list(z["t"])                       # each frame's own time from DualSPHysics
    return {"solver": "DualSPHysics 5.4 (CPU)", "t": np.array(ts), "x": xs, "z": zs, "seconds": time.time() - t0}


def _read_csv(path):
    rows = []
    with open(path, errors="replace") as fh:
        lines = fh.read().splitlines()
    hdr = next(i for i, l in enumerate(lines) if l.lower().startswith("pos.x"))
    for l in lines[hdr + 1:]:
        p = l.split(";")
        if len(p) >= 3:
            try:
                rows.append([float(p[0]), float(p[1]), float(p[2])])
            except ValueError:
                pass
    return np.array(rows)


# ------------------------------------------------------------------------------ PySPH
def run_pysph(st: SphStudy, workdir, log=None, threads=0):
    os.makedirs(workdir, exist_ok=True)
    # the case-script hash is part of the job, so a changed runner never reuses old results
    import hashlib
    code = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "pysph_case.py"), "rb").read()
    job = dict(st.to_dict(), outdir=wsl.path(workdir), code=hashlib.sha1(code).hexdigest()[:12])
    jp = os.path.join(workdir, "job.json")
    # identical finished run: reuse (through _reuse: a frames.npz cut short is no cache - review 2026-12-24)
    if _reuse(workdir, job):
        return _frames(workdir, "PySPH 1.0b2 (WCSPH)", 0.0)
    script = wsl.path(os.path.join(os.path.dirname(os.path.abspath(__file__)), "pysph_case.py"))
    omp = f"export OMP_NUM_THREADS={threads or max(_nproc() - 2, 1)}; "
    cmd = (f"set -e; {omp} cd {wsl.q(workdir)}; rm -rf pysph_db; "
           f"{PYSPH_PY} {__import__('shlex').quote(script)} {wsl.q(jp)} > pysph.log 2>&1")
    t0 = time.time()
    rc, out = _sh(cmd, 24 * 3600)
    if rc != 0:
        p = os.path.join(workdir, "pysph.log")
        tail = "".join(open(p, errors="replace").readlines()[-20:]) if os.path.exists(p) else out
        raise RuntimeError(f"PySPH failed (rc {rc}):\n{tail}")
    z = np.load(os.path.join(workdir, "frames.npz"), allow_pickle=True)
    return {"solver": "PySPH 1.0b2 (WCSPH)", "t": z["t"], "x": list(z["x"]), "z": list(z["y"]),
            "seconds": time.time() - t0}


# ------------------------------------------------------------------------------ Windows-native engines
def _threads(threads):
    """Cores for one engine: as asked (never more than the PC has), else 8, or all but two on a smaller PC. (All but
    two, 20 of 22, made the PC stutter and was slower on the 0.02 m dam break: SPlisHSPlasH 20-27 s against 10-15 s
    on 8, the own solver 18 s against 8-11 s; 2026-12-23.)"""
    n = os.cpu_count() or 2
    return max(1, min(int(threads), n)) if threads else max(min(n - 2, 8), 1)


def _reuse(workdir, job):
    """A finished run of the identical job (inputs + engine code + engine version) is reused."""
    jp, fr = os.path.join(workdir, "job.json"), os.path.join(workdir, "frames.npz")
    try:
        old = json.load(open(jp, encoding="utf-8")) if os.path.exists(jp) else None
    except ValueError:
        old = None
    if old == job and os.path.exists(fr):
        # a frames.npz that does not open (cut short by a run killed while writing it, before the engines wrote it
        # under a temporary name) is no cache: it made every later run fail at np.load (review 2026-12-24)
        try:
            with np.load(fr, allow_pickle=True) as z:
                z["t"]
            return True
        except (OSError, ValueError, EOFError, KeyError, zipfile.BadZipFile):
            pass
    if os.path.exists(fr):
        os.remove(fr)
    json.dump(job, open(jp, "w", encoding="utf-8"))
    return False


def _frames(workdir, name, seconds):
    z = np.load(os.path.join(workdir, "frames.npz"), allow_pickle=True)
    return {"solver": name, "t": np.asarray(z["t"], float), "x": list(z["x"]), "z": list(z["y"]), "seconds": seconds}


def _fail(name, workdir, out, logname):
    p = os.path.join(workdir, logname)
    tail = "".join(open(p, errors="replace").readlines()[-20:]) if os.path.exists(p) else out[-1500:]
    raise RuntimeError(f"{name} failed:\n{tail}")


def run_splishsplash(st: SphStudy, workdir, log=None, threads=0):
    """SPlisHSPlasH (DFSPH) in the Windows solver pack's Python (splish_case.py)."""
    from ...core import native
    os.makedirs(workdir, exist_ok=True)
    code = open(os.path.join(HERE, "splish_case.py"), "rb").read()
    ver = native.version("splishsplash") or "3"
    name = f"SPlisHSPlasH {ver} (DFSPH)"
    job = dict(st.to_dict(), outdir=os.path.abspath(workdir), code=hashlib.sha1(code).hexdigest()[:12], engine=ver)
    if _reuse(workdir, job):
        return _frames(workdir, name, 0.0)
    t0 = time.time()
    r = native.run_python(os.path.join(HERE, "splish_case.py"), [os.path.join(os.path.abspath(workdir), "job.json")],
                          cwd=workdir, timeout=24 * 3600, extra_env={"OMP_NUM_THREADS": _threads(threads)})
    out = (r.stdout or "") + (r.stderr or "")
    with open(os.path.join(workdir, "splish.log"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write(out)
    if r.returncode != 0 or not os.path.exists(os.path.join(workdir, "frames.npz")):
        _fail("SPlisHSPlasH", workdir, out, "splish.log")
    return _frames(workdir, name, time.time() - t0)


def run_own(st: SphStudy, workdir, log=None, threads=0):
    """SolverStudio's own weakly compressible SPH (own_sph.py) in a child process of this program's Python."""
    os.makedirs(workdir, exist_ok=True)
    code = open(os.path.join(HERE, "own_sph.py"), "rb").read()
    name = "SolverStudio SPH (WCSPH)"
    job = dict(st.to_dict(), outdir=os.path.abspath(workdir), code=hashlib.sha1(code).hexdigest()[:12])
    if _reuse(workdir, job):
        return _frames(workdir, name, 0.0)
    env = dict(os.environ, NUMBA_NUM_THREADS=str(_threads(threads)), PYTHONIOENCODING="utf-8")
    t0 = time.time()
    from ...core import runctl                 # Stop ends it; its output is a sign of life (2026-12-13)
    r = runctl.run([sys.executable, "-m", "solverstudio.modules.sph.own_sph",
                        os.path.join(os.path.abspath(workdir), "job.json")], cwd=ROOT, env=env, capture_output=True,
                       text=True, errors="replace", timeout=24 * 3600, creationflags=NOWIN, stdin=subprocess.DEVNULL)
    out = (r.stdout or "") + (r.stderr or "")
    with open(os.path.join(workdir, "own_sph.log"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write(out)
    if r.returncode != 0 or not os.path.exists(os.path.join(workdir, "frames.npz")):
        _fail(name, workdir, out, "own_sph.log")
    return _frames(workdir, name, time.time() - t0)


SOLVERS = {SPLISH: run_splishsplash, OWN: run_own, "DualSPHysics": run_dualsphysics, "PySPH": run_pysph}
DESCRIBE = {
    SPLISH: "SPlisHSPlasH 3.0 - divergence-free SPH (DFSPH, incompressible), volume-map walls. Windows-native: "
            "Windows solver pack, no WSL",
    OWN: "SolverStudio SPH - the program's own weakly compressible SPH (Wendland kernel, Tait equation of state, "
         "density diffusion, mirrored free-slip walls). Windows-native, no WSL",
    "DualSPHysics": "DualSPHysics 5.4 (weakly compressible SPH, CPU) - Linux program, through WSL",
    "PySPH": "PySPH (WCSPH scheme) - Linux program, through WSL",
}
_WSL_CACHE: dict = {}


def _wsl_engines():
    """The WSL engines that are installed (asked once a minute at most; none while WSL is hidden or missing)."""
    if wsl.disabled():
        return []
    hit = _WSL_CACHE.get("v")
    if hit is not None and time.time() - hit[0] < 60:
        return list(hit[1])
    out = []
    try:
        d = _distro()
        if wsl.remembered(f"{d}:dualsphysics", lambda: wsl.yes(wsl.run(
                d, f"test -x {DSPH}/DualSPHysics5.4CPU_linux64 && test -x {DSPH}/GenCase_linux64", timeout=60))):
            out.append("DualSPHysics")
        if wsl.remembered(f"{d}:pysph", lambda: wsl.yes(wsl.run(d, f"{PYSPH_PY} -c 'import pysph'", timeout=120))):
            out.append("PySPH")
    except Exception:  # noqa: BLE001 - no WSL on this PC
        pass
    _WSL_CACHE["v"] = (time.time(), out)
    return out


def _native_engines():
    out = []
    try:
        from ...core import native
        if native.has("splishsplash"):
            out.append(SPLISH)
    except Exception:  # noqa: BLE001
        pass
    try:
        import numba  # noqa: F401 - the own engine's only requirement
        out.append(OWN)
    except ImportError:
        pass
    return out


def wsl_known():
    """The WSL engines found by the last look (None: not looked yet) - never starts WSL."""
    hit = _WSL_CACHE.get("v")
    return None if hit is None else list(hit[1])


def available(wsl_too=False):
    """Installed engines, in the order they are used: the Windows-native pair first when the Windows solver pack has
    SPlisHSPlasH, otherwise the WSL pair first (as before the pack existed); the others fill any gap.
    With both native engines present WSL is not asked (it costs seconds) unless wsl_too."""
    nat = _native_engines()
    if SPLISH in nat and OWN in nat and not wsl_too:
        ws = wsl_known() or []
    else:
        ws = _wsl_engines()
    return nat + ws if SPLISH in nat else ws + nat


def plan(disabled=()):
    """The engines a run uses: the first two installed ones that are not switched off."""
    off = set(disabled)
    return [n for n in available(wsl_too=any(n not in off for n in WSL_ENGINES)) if n not in off][:2]


def default_off():
    """Engines switched off in a new study: every one that is not among the two used first."""
    p = available()[:2]
    return [n for n in ENGINES if n not in p]


# ------------------------------------------------------------------------------ post-processing
def front(x, z, dx, x0=0.0):
    """Surge-front position: farthest particle (in +x) with >= 2 neighbours within 1.5 dx."""
    from scipy.spatial import cKDTree
    P = np.c_[x, z]
    tr = cKDTree(P)
    cnt = np.array([len(c) for c in tr.query_ball_point(P, 1.5 * dx)]) - 1
    ok = cnt >= 2
    return float(x[ok].max() - x0) if np.any(ok) else float("nan")


def sides(st: SphStudy):
    """The sides a column has room to run to: False to the right, True to the left. (Until 2026-12-25 only the front to
    the right was followed: a column in the middle of the tank was called VERIFIED with half of the flow unseen, and one
    that stands at the right-hand wall ended the comparison in a division by zero.)"""
    return ([False] if st.tank_l - st.block_x0 - st.block_w > 2 * st.dx else []) + (
        [True] if st.block_x0 > 2 * st.dx else [])


def front_history(r, st: SphStudy, relative=True, left=False):
    """Front position measured from the block's left edge, as block width + distance travelled since t = 0
    (removes the engines' different initial particle layouts - they differ by one spacing at the block edge). left: the
    front that runs to the left, measured from the block's right edge."""
    s, x0 = (-1.0, -(st.block_x0 + st.block_w)) if left else (1.0, st.block_x0)
    fr = np.array([front(s * np.asarray(x), z, st.dx, x0) for x, z in zip(r["x"], r["z"])])
    return fr - fr[0] + st.block_w if relative else fr


def reach(st: SphStudy, left=False):
    """How far a front can run: from the block's edge behind it to 2 dx before the wall ahead of it."""
    return (st.block_x0 + st.block_w if left else st.tank_l - st.block_x0) - 2 * st.dx


def wall_time(t, fr, st: SphStudy, left=False):
    """First time the front reaches the far wall (within 2 dx)."""
    end = reach(st, left)
    hit = np.nonzero(fr >= end)[0]
    if not len(hit):
        return float("nan")
    i = hit[0]
    if i == 0:
        return float(t[0])
    return float(np.interp(end, [fr[i - 1], fr[i]], [t[i - 1], t[i]]))


# (water, lost: the exact answers are the area of the column drawn and nothing; set 2026-12-25)
TOL = {"front": 0.05, "wall": 0.05, "water": 0.05, "lost": 0.01}


def compare(results, st: SphStudy):
    """Front positions at common times (t > 0.05 s) and wall-arrival time, to each side the column can run to, and the
    amount of water. Returns (status, rows, histories)."""
    hist, rows, worst = {}, [], 0.0
    two = sides(st)
    for left in two:
        kw = {"left": True} if left else {}
        to = " to the left" if left else " to the right" if len(two) > 1 else ""
        now = {r["solver"]: (np.asarray(r["t"]), front_history(r, st, **kw)) for r in results}
        absol = {r["solver"]: front_history(r, st, relative=False, **kw) for r in results}
        hist.update({n + (to if len(two) > 1 else ""): h for n, h in now.items()})
        if len(now) < 2:
            continue
        (na, (ta, fa)), (nb, (tb, fb)) = list(now.items())[:2]
        tt = np.arange(0.05, min(ta[-1], tb[-1]) + 1e-9, st.out_dt)
        A, B = np.interp(tt, ta, fa), np.interp(tt, tb, fb)
        sel = (A < reach(st, left)) & (B < reach(st, left))
        if np.any(sel):
            sp = float(np.max(np.abs(A[sel] - B[sel]) / np.maximum(A[sel], B[sel])))
            worst = max(worst, sp / TOL["front"])
            rows.append((f"Surge front{to} at the last time both are before the wall (m; difference: the largest until "
                         "then)", float(A[sel][-1]), float(B[sel][-1]), sp, TOL["front"]))
        wa, wb = wall_time(ta, absol[na], st, **kw), wall_time(tb, absol[nb], st, **kw)     # true positions at the wall
        wall = "Front reaches the " + ("left" if left else "far" if len(two) < 2 else "right") + " wall (s)"
        if np.isfinite(wa) and np.isfinite(wb):
            sp = abs(wa - wb) / max(wa, wb, 1e-12)
            worst = max(worst, sp / TOL["wall"])
            rows.append((wall, wa, wb, sp, TOL["wall"]))
        elif np.isfinite(wa) != np.isfinite(wb):
            # one engine's front reached the wall, the other's did not: they disagree (it was skipped; 2026-12-13)
            worst = max(worst, 2.0)
            rows.append((wall, wa, wb, None, TOL["wall"]))
    # nothing compared (a run shorter than 0.05 s, no front reached the wall): not cross-checked, never verified
    if not rows:
        return "single", rows, hist
    # against exact answers, each engine on its own: the difference is that of the worse one
    area, n = st.block_w * st.block_h, [[len(r["x"][k]) for k in (0, -1)] for r in results[:2]]
    v = [q[0] * st.dx ** 2 for q in n]
    lost = [1.0 - q[1] / max(q[0], 1) for q in n]
    for key, label, a, sp in (("water", WATER, v, max(abs(x / area - 1) for x in v)), ("lost", LOST, lost, max(lost))):
        worst = max(worst, sp / TOL[key])
        rows.append((label, a[0], a[1], sp, TOL[key]))
    return "verified" if worst <= 1 else "disagree", rows, hist


WATER, LOST = "Water at the start (m2 of the slice)", "Share of the water lost by the end"
