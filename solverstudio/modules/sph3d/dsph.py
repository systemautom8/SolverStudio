"""DualSPHysics 6.0 engine of the 3-D free-surface study (model.py): the case as GenCase XML with every body as an STL
file, run on the graphics card (CUDA) or the processor, the particles read back with the official PartVTK.

The build is an UNOFFICIAL build of DualSPHysics made by SolverStudio from the official source (LGPL-2.1;
packaging/build_dualsphysics.py) - the program names it so wherever it shows the engine.
Settings as the DualSPHysics examples (doc/xml_format): Wendland kernel, symplectic time stepping, artificial viscosity
0.01, density diffusion (Fourtakas) 0.1, CFL 0.2, coefsound 20; walls by the dynamic boundary condition (DBC). DBC keeps
the water about half a particle spacing off every solid (a floating box sits ~1 dp high at dp = 10 mm, bench F1): a
resolution error, smaller with a smaller spacing. The modified DBC (mDBC, normals from the CAD surfaces) was tried
2026-12-22 and LEAKED water through 50 mm walls (3-14 % of the particles lost in 1.5 s, separate or one-piece tank).
Floating bodies get their exact mass, centre and inertia from the CAD solid (not from their particle count).
"""
from __future__ import annotations

import csv
import glob
import os
import shutil
import subprocess
import sys

import numpy as np

from . import geom
from .model import Sph3dStudy

NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
GPU_EXE, CPU_EXE = "DualSPHysics6.0_win64.exe", "DualSPHysics6.0CPU_win64.exe"
LABEL = "DualSPHysics 6.0 (unofficial build)"


def home():
    """The folder with DualSPHysics' programs: the all-in-one package's solvers\\DualSPHysics, the Windows solver pack's
    dualsphysics, or a local build (packaging/build_dualsphysics.py). None when there is none."""
    cands = []
    b = os.environ.get("SOLVERSTUDIO_BUNDLE")
    if b:
        cands.append(os.path.join(b, "solvers", "DualSPHysics"))
    la = os.environ.get("LOCALAPPDATA", os.path.expanduser("~"))
    cands += [os.path.join(la, "SolverStudio", "native", "dualsphysics"),
              os.path.join(la, "SolverStudio", "build", "dualsphysics_out")]
    for c in cands:
        for d in (c, os.path.join(c, "bin")):
            if os.path.isfile(os.path.join(d, CPU_EXE)) and os.path.isfile(os.path.join(d, "GenCase_win64.exe")):
                return d
    return None


_GPU = []


def has_gpu():
    """An NVIDIA graphics card the CUDA build can use (nvidia-smi lists one). Asked once per program run: the call
    takes 1 - 3 s, and the study's window asks whenever it redraws its tree (it froze that long, 2026-12-22)."""
    if not _GPU:
        exe = shutil.which("nvidia-smi") or r"C:\Windows\System32\nvidia-smi.exe"
        try:
            r = subprocess.run([exe, "-L"], capture_output=True, text=True, timeout=20, creationflags=NOWIN)
            _GPU.append(r.returncode == 0 and "GPU" in r.stdout)
        except (OSError, subprocess.TimeoutExpired):
            _GPU.append(False)
    return _GPU[0]


def gpu_known():
    """True / False once has_gpu() has asked, None before (the window does not wait for the answer)."""
    return _GPU[0] if _GPU else None


HEAD = """<?xml version="1.0" encoding="UTF-8" ?>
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
      <coefh value="1.2" />
      <cflnumber value="0.2" />
    </constantsdef>
    <mkconfig boundcount="240" fluidcount="9" />
    <geometry>
      <definition dp="{dp:.9g}">
        <pointmin x="{lo[0]:.9g}" y="{lo[1]:.9g}" z="{lo[2]:.9g}" />
        <pointmax x="{hi[0]:.9g}" y="{hi[1]:.9g}" z="{hi[2]:.9g}" />
      </definition>
      <commands>
        <mainlist>
          <setshapemode>actual | dp | bound</setshapemode>
          <setdrawmode mode="full" />
{draw}
          <shapeout file="hdp" />
        </mainlist>
      </commands>
    </geometry>
{floats}{motion}  </casedef>
  <execution>
    <parameters>
      <parameter key="SavePosDouble" value="Y" />
      <parameter key="Boundary" value="DBC" />
      <parameter key="StepAlgorithm" value="SYM" />
      <parameter key="Kernel" value="WC2" />
      <parameter key="ViscoTreatment" value="ART" />
      <parameter key="Visco" value="0.01" />
      <parameter key="ViscoBoundFactor" value="1" />
      <parameter key="DensityDT" value="FO" />
      <parameter key="DensityDTvalue" value="0.1" />
      <parameter key="Shifting" value="NO" />
      <parameter key="RigidAlgorithm" value="SPH" />
      <parameter key="FtPause" value="0.0" />
      <parameter key="CoefDtMin" value="0.05" />
      <parameter key="DtIni" value="0" />
      <parameter key="DtMin" value="0" />
      <parameter key="TimeMax" value="{tmax:.9g}" />
      <parameter key="TimeOut" value="{tout:.9g}" />
      <parameter key="RhopOutMin" value="700" />
      <parameter key="RhopOutMax" value="1300" />
    </parameters>
  </execution>
</case>
"""


def mk_of(tag):
    return 10 + int(tag)                  # (mkbound 0..9 left free; fluid mk 0)


def write_case(st: Sph3dStudy, tess, wd):
    """<wd>/Case_Def.xml and one STL per body. Returns {mk: body tag}."""
    os.makedirs(wd, exist_ok=True)
    P = np.asarray(tess.nodes, float) * 1e-3
    lo, hi = P.min(0), P.max(0)
    span = hi - lo
    dp = st.dp * 1e-3
    lo, hi = lo - 2 * dp, hi + 2 * dp
    hi[2] += st.margin * span[2]                         # room for splashes above the model
    draw, floats, motion, mks = [], [], [], {}
    order = sorted(tess.bodies, key=lambda b: 0 if st.role(b).role == "fluid" else 1)    # water first, solids over it
    for b in order:
        r = st.role(b)
        if r.role == "ignore":
            continue
        T = geom.body_tris(tess, b)
        f = f"body_{int(b)}.stl"
        geom.write_stl(os.path.join(wd, f), T)
        if r.role == "fluid":
            draw.append(f'          <setmkfluid mk="0" />\n          <drawfilestl file="{f}" autofill="true" />')
            continue
        mk = mk_of(b)
        mks[mk] = int(b)
        draw.append(f'          <setmkbound mk="{mk}" />\n          <drawfilestl file="{f}" autofill="true" />')
        if r.role == "floating":
            m, c, I, _V = geom.mass_props(T, float(r.density))
            floats.append(f'      <floating mkbound="{mk}">\n        <massbody value="{m:.9g}" />\n'
                          f'        <center x="{c[0]:.9g}" y="{c[1]:.9g}" z="{c[2]:.9g}" />\n'
                          f'        <inertia x="{I[0, 0]:.9g}" y="{I[1, 1]:.9g}" z="{I[2, 2]:.9g}" />\n'
                          f'      </floating>')
        elif r.role == "moving":
            d = st.t_end
            if r.motion == "translate":
                v = [float(x) for x in r.velocity]
                body = (f'        <mvrect id="1" duration="{d:.9g}">\n          <vel x="{v[0]:.9g}" y="{v[1]:.9g}" '
                        f'z="{v[2]:.9g}" />\n        </mvrect>')
            elif r.motion == "rotate":
                p1 = np.asarray(r.axis_point, float) * 1e-3
                p2 = p1 + np.asarray(r.axis_dir, float) / np.linalg.norm(r.axis_dir)
                body = (f'        <mvrot id="1" duration="{d:.9g}" anglesunits="degrees">\n'
                        f'          <vel ang="{6.0 * float(r.rpm):.9g}" />\n'
                        f'          <axisp1 x="{p1[0]:.9g}" y="{p1[1]:.9g}" z="{p1[2]:.9g}" />\n'
                        f'          <axisp2 x="{p2[0]:.9g}" y="{p2[1]:.9g}" z="{p2[2]:.9g}" />\n        </mvrot>')
            else:
                e = np.asarray(r.direction, float) / np.linalg.norm(r.direction)
                a, fq = e * float(r.amplitude) * 1e-3, float(r.frequency)
                body = (f'        <mvrectsinu id="1" duration="{d:.9g}" anglesunits="degrees">\n'
                        f'          <freq x="{fq:.9g}" y="{fq:.9g}" z="{fq:.9g}" />\n'
                        f'          <ampl x="{a[0]:.9g}" y="{a[1]:.9g}" z="{a[2]:.9g}" />\n'
                        f'          <phase x="0" y="0" z="0" />\n        </mvrectsinu>')
            motion.append(f'      <objreal ref="{mk}">\n        <begin mov="1" start="0" />\n{body}\n      </objreal>')
    xml = HEAD.format(dp=dp, lo=lo, hi=hi, draw="\n".join(draw),
                      floats=("    <floatings>\n" + "\n".join(floats) + "\n    </floatings>\n") if floats else "",
                      motion=("    <motion>\n" + "\n".join(motion) + "\n    </motion>\n") if motion else "",
                      tmax=st.t_end, tout=st.out_dt)
    # every moving body needs a reference number in mkbound order: DualSPHysics' motion refers to mkbound
    with open(os.path.join(wd, "Case_Def.xml"), "w", encoding="utf-8") as fh:
        fh.write(xml)
    return mks


def _run(args, cwd, log, name):
    from ...core import runctl
    p = runctl.popen([str(a) for a in args], cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                     errors="replace", stdin=subprocess.DEVNULL)
    lines = []
    with open(os.path.join(cwd, f"{name}.log"), "w", encoding="utf-8") as fh:
        for line in p.stdout:
            fh.write(line)
            lines.append(line.rstrip())
            if log and ("Part_" in line or "TimeStep" in line or "*** " in line):
                log("  DualSPHysics: " + line.strip()[:160])
    rc = p.wait()
    if rc != 0 or any("*** Exception" in l for l in lines):
        bad = [l for l in lines if "Exception" in l or "ERROR" in l.upper()][-3:] or lines[-4:]
        raise RuntimeError(f"DualSPHysics {name} failed (exit {rc}): " + " | ".join(bad))
    return lines


MK_SHIFT = 10            # DualSPHysics writes a boundary's mk as mkbound + (mkconfig fluidcount + 1): 9 + 1


BYTES_BI4 = 45.0     # DualSPHysics' particle files, bytes per particle per frame (measured 2026-12-22: 44)
BYTES_CSV = 55.0     # PartVTK's CSV of the fluid and the moving bodies, per exported particle per frame (measured 52)


def disk_needed(st, wd):
    """Bytes the solve and the CSV export write (from GenCase's particle counts in Case_gen/Case.out), with 20 %
    spare."""
    import re
    try:
        txt = open(os.path.join(wd, "Case_gen", "Case.out"), encoding="utf-8", errors="replace").read()
        m = re.search(r"Total particles:\s*([\d,]+)\s*\(bound=(\d+)\s*\(fx=(\d+)", txt)
        total, fixed = int(m.group(1).replace(",", "")), int(m.group(3))
    except (OSError, AttributeError, ValueError):
        return 0.0
    frames = int(st.t_end / st.out_dt) + 2
    return 1.2 * frames * (total * BYTES_BI4 + (total - fixed) * BYTES_CSV)


def read_frames(out, mks):
    """Per saved frame: time, fluid particle positions (m, float32) and every solid body's particles grouped by mk.
    Only the fluid and the bodies that move are exported (the fixed walls never change)."""
    exe = os.path.join(home(), "PartVTK_win64.exe")
    _run([exe, "-dirdata", "data", "-savecsv", "csv/P", "-onlytype:-all,+fluid,+moving,+floating",
          "-vars:-all,+mk", "-csvsep:1"], out, None, "partvtk")
    files = sorted(glob.glob(os.path.join(out, "csv", "P_[0-9]*.csv")))       # (not P_stats.csv)
    t, fluid, bodies = [], [], []
    for f in files:
        with open(f, encoding="utf-8", errors="replace") as fh:
            fh.readline()
            t.append(float(fh.readline().split(",")[0]))
            while True:
                line = fh.readline()
                if not line or line.startswith("Pos.x"):
                    head = [h.strip().split(" ")[0] for h in line.split(",")]
                    break
            A = np.loadtxt(fh, delimiter=",", usecols=range(len([h for h in head if h])), ndmin=2)
        col = {h: j for j, h in enumerate(head) if h}
        X = A[:, [col["Pos.x"], col["Pos.y"], col["Pos.z"]]]
        mk = A[:, col["Mk"]].astype(int)
        fluid.append(X[mk < MK_SHIFT].astype(np.float32))
        bodies.append({int(k): X[mk == k + MK_SHIFT] for k in mks})
    return np.array(t), fluid, bodies


def run(st: Sph3dStudy, tess, wd, log=None, gpu=None):
    """Generate, solve, read. Returns dict(engine, t, fluid (list of (n, 3) m), poses {tag: (R list, t list)}, info)."""
    h = home()
    if not h:
        raise RuntimeError("DualSPHysics is not installed (it comes with the program; reinstall SolverStudio).")
    for d in ("Case_gen", "Case_out"):
        shutil.rmtree(os.path.join(wd, d), ignore_errors=True)
    mks = write_case(st, tess, wd)
    _run([os.path.join(h, "GenCase_win64.exe"), "Case_Def", "Case_gen/Case", "-save:all"], wd, log, "gencase")
    need = disk_needed(st, wd)
    free = shutil.disk_usage(wd).free
    if need > free - 2e9:
        raise RuntimeError(f"Not enough free disk space: the run writes about {need / 1e9:.1f} GB of particle data "
                           f"(removed again after reading) and {free / 1e9:.1f} GB is free on the drive of "
                           f"{wd} (2 GB is kept spare). Free some space, use fewer frames (a longer time between "
                           f"frames) or a larger particle spacing.")
    use_gpu = st.gpu if gpu is None else gpu
    use_gpu = use_gpu and has_gpu() and os.path.isfile(os.path.join(h, GPU_EXE))
    import time

    def solve(on_gpu):
        args = [os.path.join(h, GPU_EXE if on_gpu else CPU_EXE), "-gpu" if on_gpu else "-cpu", "Case_gen/Case",
                "Case_out", "-svres"]
        if not on_gpu:
            args.append(f"-ompthreads:{max(1, (os.cpu_count() or 4) // 2)}")
        return _run(args, wd, log, "solve")
    note = ""
    t0 = time.time()
    try:
        lines = solve(use_gpu)
    except Exception as e:  # noqa: BLE001 - a stop (runctl.Stopped, a BaseException) goes through
        if not use_gpu:
            raise
        # (the graphics-card build covers the CUDA architectures in build_info.json; an older card or driver, or
        # a card out of memory, fails here: the processor build gives the same result, slower)
        note = (f"The graphics card could not run this case ({str(e).strip().splitlines()[-1][:200] if str(e).strip() else 'no reason given'}); "
                f"it was solved on the processor instead.")
        if log:
            log("  " + note)
        shutil.rmtree(os.path.join(wd, "Case_out"), ignore_errors=True)
        use_gpu = False
        t0 = time.time()
        lines = solve(False)
    sec = time.time() - t0
    dev = next((l.split('"')[1] for l in lines if "Device default" in l and '"' in l), "processor")
    t, fluid, bodies = read_frames(os.path.join(wd, "Case_out"), mks)
    # the particle files are read: delete them (a 5 mm case of a few hundred thousand particles writes over 10 GB;
    # found 2026-12-22 when the benchmarks filled the disk). Run.out and the logs stay.
    for d in ("data", "csv"):
        shutil.rmtree(os.path.join(wd, "Case_out", d), ignore_errors=True)
    poses = {}
    for mk, tag in mks.items():
        if st.role(tag).role not in ("floating", "moving"):
            continue
        P0 = bodies[0][mk]
        Rs, ts = [], []
        for fr in bodies:
            R, tt = geom.pose(P0, fr[mk])
            Rs.append(R)
            ts.append(tt * 1e3)                                  # mm: the CAD model's units
        poses[tag] = (np.array(Rs), np.array(ts))
    return dict(engine=LABEL, device=dev, gpu=use_gpu, seconds=sec, t=t, fluid=fluid, poses=poses,
                n_fluid=int(len(fluid[0])) if fluid else 0, note=note)
