"""DualSPHysics 6.0 engine of the 3-D free-surface study (model.py): the case as GenCase XML with the particles of
every body (particles.py), run on the graphics card (CUDA) or the processor, the particles read back with PartVTK.

The build is an UNOFFICIAL build of DualSPHysics made by SolverStudio from the official source (LGPL-2.1;
packaging/build_dualsphysics.py) - the program names it so wherever it shows the engine.
Settings as the DualSPHysics examples (doc/xml_format): Wendland kernel, symplectic time stepping, artificial viscosity
0.01, density diffusion (Fourtakas) 0.1, CFL 0.2, coefsound 20.
The particles of a solid lie half a spacing inside its CAD surface, as in the official dam break case
(examples/benchmarks/02_Dambreak). Until 2026-12-25 GenCase drew the surface itself and put them on it or outside:
every solid was half a spacing too big all round, and a box that floats 50 mm deep came to rest at 39 mm at 10 mm
spacing.
What pushes the water off a solid (set per body, special / mixboundary):
- fixed walls and moving bodies: the dynamic boundary condition (DBC). A wall particle collects density while water
  comes nearer and loses it again when the water leaves. Tight, and water at rest stands where it should (level of the
  300 mm tank within 0.02 spacings at 12 mm).
- floating bodies: the modified one (mDBC, slip mode V0 with no-penetration as in the official dam break case), which
  reads the pressure in the water next to the body, with the normals from the CAD surface. Under a body that bobs the
  density of DBC does not come back to what it was: the water stayed 1.5 spacings below the bottom of a floating box
  instead of 0.5, and the box floated 17.6 mm deep instead of 30 (12 mm spacing); with mDBC on the box 25.1 mm
  (tests/bench_sph3d_ref.py R1, 2026-12-25).
- mDBC on the tank as well LEAKS: 1.5 % of the water lost in 2 s through walls of 4 spacings (2026-12-25), 3 - 14 %
  with the particles on the surface (2026-12-22).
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
{draw}
        </mainlist>
      </commands>
    </geometry>
{normals}{floats}{motion}  </casedef>
  <execution>
{mixed}    <parameters>
      <parameter key="SavePosDouble" value="Y" />
      <parameter key="Boundary" value="{wall}" />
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


MDBC_ROLES = ("floating",)                # (the docstring says why these, and only these)
# the surfaces of these bodies: GenCase takes the normals of their particles from them
NORMALS = """    <normals>
      <norgeometry>
        <geometryfile file="[CaseName]_hdp_Actual.vtk" />
        <distanceh v="2" />
      </norgeometry>
    </normals>
"""
MIXED = """    <special>
      <mixboundary>
        <default boundtype="DBC" nopenetration="N" />
        <bcmk mkbound="{mk}" boundtype="MDBC-V0" nopenetration="Y" />
      </mixboundary>
    </special>
"""


def mk_of(tag):
    return 10 + int(tag)                  # (mkbound 0..9 left free; fluid mk 0)


def write_case(st: Sph3dStudy, tess, wd):
    """<wd>/Case_Def.xml and the particles of the water and of every body as a VTK file each. Returns {mk: body tag}."""
    from . import particles
    os.makedirs(wd, exist_ok=True)
    P = np.asarray(tess.nodes, float) * 1e-3
    lo, hi = P.min(0), P.max(0)
    span = hi - lo
    dp = st.dp * 1e-3
    lo, hi = lo - 2 * dp, hi + 2 * dp
    hi[2] += st.margin * span[2]                         # room for splashes above the model
    draw, floats, motion, mks = [], [], [], {}
    W, parts = particles.fill(st, tess)
    if not len(W):
        raise RuntimeError("no water particle fits into the water body: use a smaller particle spacing (Settings)")
    extra = [b for b in tess.bodies if st.role(b).role in MDBC_ROLES]
    if extra:
        draw.append('          <setactive drawpoints="0" drawshapes="1" />\n'
                    '          <setshapemode>actual | bound</setshapemode>')
        for b in extra:
            geom.write_stl(os.path.join(wd, f"body_{int(b)}.stl"), geom.body_tris(tess, b))
            draw.append(f'          <setmkbound mk="{mk_of(b)}" />\n          <drawfilestl file="body_{int(b)}.stl" />')
        draw.append('          <shapeout file="hdp" />\n          <resetdraw />\n'
                    '          <setactive drawpoints="1" drawshapes="0" />')
    particles.write_points(os.path.join(wd, "water.vtk"), W)
    draw.append('          <setmkfluid mk="0" />\n          <frdrawpartsvtk file="water.vtk" />')
    for b in tess.bodies:
        r = st.role(b)
        if r.role not in ("wall", "moving", "floating"):
            continue
        f = f"body_{int(b)}.vtk"
        particles.write_points(os.path.join(wd, f), parts[b])
        mk = mk_of(b)
        mks[mk] = int(b)
        draw.append(f'          <setmkbound mk="{mk}" />\n          <frdrawpartsvtk file="{f}" />')
        if r.role == "floating":
            m, c, I = geom.solid(tess, b, float(r.density))
            # the whole inertia tensor (GenCase's <inertiafull>, rows v11..v33; the solver turns the 3 x 3 with the
            # body, JSph.cpp): <inertia x y z> is its diagonal only, wrong for a body whose principal axes are not
            # x, y, z (review 2026-12-24)
            rows = "".join("          <values " + " ".join(f'v{i + 1}{j + 1}="{I[i, j]:.9g}"' for j in range(3))
                           + " />\n" for i in range(3))
            floats.append(f'      <floating mkbound="{mk}">\n        <massbody value="{m:.9g}" />\n'
                          f'        <center x="{c[0]:.9g}" y="{c[1]:.9g}" z="{c[2]:.9g}" />\n'
                          f'        <inertiafull>\n{rows}        </inertiafull>\n'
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
                # DualSPHysics turns a positive angle clockwise looking from axisp1 to axisp2 - left-handed
                # (JMatrix4::MatrixRot; vel ang 90 about +z turned the body -18.0 deg in 0.2 s); the study's rpm is
                # right-handed about axis_dir, as SPlisHSPlasH and compare.motion_error take it: so the angle is
                # negated, or the two engines spun the body opposite ways (review 2026-12-24)
                body = (f'        <mvrot id="1" duration="{d:.9g}" anglesunits="degrees">\n'
                        f'          <vel ang="{-6.0 * float(r.rpm):.9g}" />\n'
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
    xml = HEAD.format(dp=dp, lo=lo, hi=hi, draw="\n".join(draw), wall="MIX" if extra else "DBC",
                      normals=NORMALS if extra else "",
                      mixed=MIXED.format(mk=",".join(str(mk_of(b)) for b in extra)) if extra else "",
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
    """Per saved frame: time, fluid particle positions (m, float32) and every solid body's particles grouped by mk,
    as (Idp, positions) in Idp order. Only the fluid and the bodies that move are exported (the fixed walls never
    change)."""
    import re
    exe = os.path.join(home(), "PartVTK_win64.exe")
    # with Idp: DualSPHysics keeps its particles sorted by cell, so row k of two frames is not the same particle -
    # matched by row, a box that did not turn fitted 3.6 deg (review 2026-12-24)
    _run([exe, "-dirdata", "data", "-savecsv", "csv/P", "-onlytype:-all,+fluid,+moving,+floating",
          "-vars:-all,+idp,+mk", "-csvsep:1"], out, None, "partvtk")
    # (not P_stats.csv) in frame order: by number - as text P_10000 came before P_1001 (review 2026-12-24)
    num = {f: re.fullmatch(r"P_(\d+)\.csv", os.path.basename(f))
           for f in glob.glob(os.path.join(out, "csv", "P_*.csv"))}
    files = sorted((f for f, m in num.items() if m), key=lambda f: int(num[f].group(1)))
    if not files:
        # (review 2026-12-24: an IndexError further on)
        raise RuntimeError(f"DualSPHysics saved no particle frames that PartVTK could read (see Run.out and "
                           f"partvtk.log in {out}).")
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
        idp = A[:, col["Idp"]].astype(np.int64)
        fluid.append(X[mk < MK_SHIFT].astype(np.float32))
        fr = {}
        for k in mks:
            s = np.nonzero(mk == k + MK_SHIFT)[0]
            s = s[np.argsort(idp[s])]
            fr[int(k)] = (idp[s], X[s])
        bodies.append(fr)
    return np.array(t), fluid, bodies


def run(st: Sph3dStudy, tess, wd, log=None, gpu=None):
    """Generate, solve, read. Returns dict(engine, t, fluid (list of (n, 3) m), poses {tag: (R list, t list)}, info)."""
    h = home()
    if not h:
        raise RuntimeError("DualSPHysics is not installed (it comes with the program; reinstall SolverStudio).")
    for d in ("Case_gen", "Case_out"):
        shutil.rmtree(os.path.join(wd, d), ignore_errors=True)
    mks = write_case(st, tess, wd)
    # -save:-all,+bi: only what the solve reads (Case.bi4; the .xml and .out are always written) - no VTK copies of
    # every particle (Case_All / _Bound / _Fluid.vtk, kept in Case_gen and as big as the case itself: 31 of the 50 MB
    # of bench F1 at 5 mm). (-save:-all alone drops the .bi4 too.) Review 2026-12-24
    _run([os.path.join(h, "GenCase_win64.exe"), "Case_Def", "Case_gen/Case", "-save:-all,+bi"], wd, log, "gencase")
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
    try:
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
    finally:
        # the particle files go once read - and when the run failed, was stopped or ran out of memory (a 5 mm case of
        # a few hundred thousand particles writes over 10 GB; found 2026-12-22 when the benchmarks filled the disk;
        # until review 2026-12-24 a failed run left them). Run.out and the logs stay.
        for d in ("data", "csv"):
            shutil.rmtree(os.path.join(wd, "Case_out", d), ignore_errors=True)
    poses = {}
    for mk, tag in mks.items():
        if st.role(tag).role not in ("floating", "moving"):
            continue
        id0, P0 = bodies[0][mk]
        Rs, ts = [], []
        for fr in bodies:
            ids, P = fr[mk]
            # the same particles on both sides, by Idp (a particle the run lost is left out)
            _c, i0, i1 = np.intersect1d(id0, ids, assume_unique=True, return_indices=True)
            R, tt = geom.pose(P0[i0], P[i1])
            Rs.append(R)
            ts.append(tt * 1e3)                                  # mm: the CAD model's units
        poses[tag] = (np.array(Rs), np.array(ts))
    return dict(engine=LABEL, device=dev, gpu=use_gpu, seconds=sec, t=t, fluid=fluid, poses=poses,
                n_fluid=int(len(fluid[0])) if fluid else 0, note=note)
