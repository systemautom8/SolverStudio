"""Build DualSPHysics v6.0 (GPU + CPU) for Windows with the VS 2019 toolchain.

Unofficial build made by SolverStudio from the official LGPL-2.1 source.

What it does (each step is skipped when its result is already in place):
  1. Gets the DualSPHysics source at a pinned commit (git, or a zip download
     when git is missing).
  2. Creates a private conda-forge CUDA toolkit (nvcc, cudart, cmake, ninja)
     with micromamba in %LOCALAPPDATA%\\SolverStudio\\build\\cuda.
     Nothing is installed system-wide and no administrator rights are needed.
  3. Loads the Visual Studio 2019 (v142, MSVC 14.29) compiler environment.
  4. Builds the GPU solver (CMake + Ninja, Release, CUDA) and the CPU solver
     (ReleaseCPU, OpenMP), both without Chrono and MoorDynPlus (the shipped
     Chrono libraries are for VS 2022; floating bodies are native and do not
     need Chrono).
  5. Installs into %LOCALAPPDATA%\\SolverStudio\\build\\dualsphysics_out\\bin:
     the two solvers, the official prebuilt tools from the repository
     (GenCase, PartVTK, PartVTKOut, IsoSurface, MeasureTool), the DLLs they
     need, LICENSE, README_SOLVERSTUDIO.txt and build_info.json.

Memory guard: parallel compile jobs are capped at 4 and chosen from the free
memory. When free memory falls under the floor (default 6 GB) the build that
this script started is stopped, and resumed (Ninja keeps finished objects)
with fewer jobs once memory is back. No other process is touched.

Usage:
  python packaging/build_dualsphysics.py            # build / refresh
  python packaging/build_dualsphysics.py --force    # rebuild solvers
  python packaging/build_dualsphysics.py --check    # only run the solvers' -ver
Options: --jobs N (max 4), --min-free-gb G, --wait-min M, --max-stops K,
         --cuda-arch LIST, --only gpu|cpu

The upstream source is not modified. Two Ninja/nvcc incompatibilities of the
upstream CMakeLists are corrected from outside with CMAKE_PROJECT_INCLUDE
(see CMAKE_OVERRIDE below). Measured peak memory of one compile job: ~3.1 GB
(cicc on JSphGpu_ker.cu, cl on JSphCpu.cpp).
"""

from __future__ import annotations

import argparse
import ctypes
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
import zipfile
from pathlib import Path

# --------------------------------------------------------------------------
# Pinned inputs
# --------------------------------------------------------------------------
REPO_URL = "https://github.com/DualSPHysics/DualSPHysics"
PINNED_SHA = "92c27e03c0fdcd082c306915934cf25194886f67"  # master == tag v6.0.0, 2026-12-15
CUDA_VERSION = "12.8"  # supports MSVC 2019 (v142) and sm_89
# GeForce 10 (Pascal 61), 20 (Turing 75), 30 (Ampere 86), 40 (Ada 89), 50 (Blackwell 120) as machine code, and
# Pascal PTX that the driver compiles for any newer card (e.g. data-centre 70 / 80 / 90). Below Pascal: the processor
# build (the study falls back to it by itself, solverstudio/modules/sph3d/dsph.py).
CUDA_ARCHS = "61-real;75-real;86-real;89-real;120-real;61-virtual"
CONDA_PACKAGES = [
    f"cuda-version={CUDA_VERSION}",
    "cuda-nvcc",
    "cuda-cudart-dev",
    "cuda-cudart-static",
    "cmake",
    "ninja",
]
GPU_EXE = "DualSPHysics6.0_win64.exe"
CPU_EXE = "DualSPHysics6.0CPU_win64.exe"
OFFICIAL_TOOLS = [
    "GenCase_win64.exe",
    "PartVTK_win64.exe",
    "PartVTKOut_win64.exe",
    "IsoSurface_win64.exe",
    "MeasureTool_win64.exe",
]
# Runtime files copied from the repository's bin/windows. vcomp140.dll is the
# OpenMP runtime used by the solvers and the tools. The Chrono DLLs are not
# copied: this build has Chrono switched off.
OFFICIAL_RUNTIME = ["vcomp140.dll", "DsphConfig.xml"]
MAX_JOBS = 4
GB = 1024 ** 3

LOCAL = Path(os.environ.get("LOCALAPPDATA", Path.home() / "AppData" / "Local"))
BUILD_ROOT = LOCAL / "SolverStudio" / "build"
SRC_DIR = BUILD_ROOT / "src" / f"dsph_{PINNED_SHA[:10]}"
CUDA_PREFIX = BUILD_ROOT / "cuda"
MAMBA_ROOT = BUILD_ROOT / "mamba_root"
MICROMAMBA = LOCAL / "SolverStudio" / "native" / "bin" / "micromamba.exe"
WORK_DIR = BUILD_ROOT / "dualsphysics_work"
OUT_DIR = BUILD_ROOT / "dualsphysics_out"
VSWHERE = Path(r"C:\Program Files (x86)\Microsoft Visual Studio\Installer\vswhere.exe")

README_TEXT = """Unofficial build of DualSPHysics v6.0 (LGPL-2.1) made by SolverStudio from the official source, commit {sha}; not an official DualSPHysics release.

Files in this folder
  {gpu}   GPU solver (CUDA {cuda}, built here, Chrono and MoorDynPlus off)
  {cpu}   CPU solver (OpenMP, built here, Chrono and MoorDynPlus off)
  GenCase_win64.exe, PartVTK_win64.exe, PartVTKOut_win64.exe,
  IsoSurface_win64.exe, MeasureTool_win64.exe, vcomp140.dll, DsphConfig.xml
      official prebuilt files copied unchanged from the repository's bin/windows
  LICENSE   GNU LGPL v2.1 (DualSPHysics licence)

Source:      {url} (commit {sha})
Toolchain:   MSVC {msvc} (Visual Studio 2019, v142), CUDA {cudafull} (conda-forge), CMake + Ninja
CUDA arch:   {arch}
The CUDA runtime is linked statically (cudart_static, as in the upstream project),
so no cudart DLL is needed; the NVIDIA display driver must support CUDA {cuda}.
Chrono-coupled cases (<chrono> sections) and MoorDynPlus moorings are not supported by
this build; native floating bodies (<floatings>) and motions (<motion>) are.
Build notes: upstream source unchanged; with CMake + Ninja the _WITHMR define is given to
C/C++ only and WIN32 to nvcc (as the upstream Visual Studio project does).
Built on {date} by packaging/build_dualsphysics.py.
"""


class BuildError(RuntimeError):
    """An error with a plain-language message for the user."""


def say(msg: str) -> None:
    print(f"[dsph-build] {msg}", flush=True)


# --------------------------------------------------------------------------
# Memory guard
# --------------------------------------------------------------------------
class _MemStatus(ctypes.Structure):
    _fields_ = [
        ("dwLength", ctypes.c_ulong),
        ("dwMemoryLoad", ctypes.c_ulong),
        ("ullTotalPhys", ctypes.c_ulonglong),
        ("ullAvailPhys", ctypes.c_ulonglong),
        ("ullTotalPageFile", ctypes.c_ulonglong),
        ("ullAvailPageFile", ctypes.c_ulonglong),
        ("ullTotalVirtual", ctypes.c_ulonglong),
        ("ullAvailVirtual", ctypes.c_ulonglong),
        ("ullAvailExtendedVirtual", ctypes.c_ulonglong),
    ]


def free_gb() -> float:
    try:
        import psutil  # type: ignore

        return psutil.virtual_memory().available / GB
    except ImportError:
        st = _MemStatus()
        st.dwLength = ctypes.sizeof(_MemStatus)
        ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(st))
        return st.ullAvailPhys / GB


def kill_own_tree(proc: subprocess.Popen) -> None:
    """Stop a process this script started, with its children (and nothing else)."""
    if proc.poll() is not None:
        return
    subprocess.run(["taskkill", "/T", "/F", "/PID", str(proc.pid)],
                   stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    try:
        proc.wait(timeout=30)
    except subprocess.TimeoutExpired:
        pass


def run(cmd, env=None, cwd=None, log: Path | None = None, min_free: float | None = None,
        what: str = "command") -> int:
    """Run a command, stream its output to a log, watch free memory.

    Returns the exit code, or -999 when the memory guard stopped it.
    """
    say(f"{what}: {' '.join(str(c) for c in cmd)}")
    logf = open(log, "a", encoding="utf-8", errors="replace") if log else None
    t = None
    try:
        proc = subprocess.Popen([str(c) for c in cmd], env=env, cwd=cwd,
                                stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True, encoding="utf-8", errors="replace")
        import threading

        lines: list[str] = []

        def pump():
            try:
                for line in proc.stdout:  # type: ignore[union-attr]
                    lines.append(line)
                    if logf:
                        logf.write(line)
                        logf.flush()
            finally:
                if logf:
                    logf.close()

        t = threading.Thread(target=pump, daemon=True)
        t.start()
        stopped = False
        peak = 0.0
        try:
            import psutil  # type: ignore
            ps_proc = psutil.Process(proc.pid)
        except Exception:
            ps_proc = None
        while proc.poll() is None:
            time.sleep(1.0)
            if ps_proc is not None:
                try:
                    tree = [ps_proc] + ps_proc.children(recursive=True)
                    peak = max(peak, sum(p.memory_info().rss for p in tree) / GB)
                except Exception:
                    pass
            if min_free is not None and free_gb() < min_free:
                say(f"free memory {free_gb():.1f} GB is under the {min_free:.1f} GB floor: "
                    f"stopping this build (only the build started by this script)")
                kill_own_tree(proc)
                stopped = True
                break
        t.join(timeout=10)
        if peak:
            say(f"{what}: peak memory of this process tree {peak:.2f} GB")
        if stopped:
            return -999
        if proc.returncode != 0:
            tail = "".join(lines[-40:])
            say(f"{what} failed with exit code {proc.returncode}. Last output:\n{tail}")
        return proc.returncode
    finally:
        # a reader still draining the pipe (a compiler helper such as mspdbsrv.exe can hold it open after the build)
        # closes the log itself when the pipe ends: closing it here made its next write fail (review 2026-12-24)
        if logf and (t is None or not t.is_alive()):
            logf.close()


# --------------------------------------------------------------------------
# Steps
# --------------------------------------------------------------------------
def get_source() -> None:
    if (SRC_DIR / ".solverstudio_sha").is_file() and \
            (SRC_DIR / ".solverstudio_sha").read_text().strip() == PINNED_SHA:
        say(f"source already at {PINNED_SHA[:10]} in {SRC_DIR}")
        return
    if SRC_DIR.exists():
        shutil.rmtree(SRC_DIR)
    SRC_DIR.parent.mkdir(parents=True, exist_ok=True)
    git = shutil.which("git")
    if git:
        tmp = SRC_DIR.with_name(SRC_DIR.name + "_tmp")
        if tmp.exists():
            shutil.rmtree(tmp)
        tmp.mkdir(parents=True)
        env = dict(os.environ, GIT_LFS_SKIP_SMUDGE="1")  # LFS holds only Linux libraries
        ok = all(subprocess.run(c, cwd=tmp, env=env).returncode == 0 for c in (
            [git, "init", "-q"],
            [git, "remote", "add", "origin", REPO_URL],
            [git, "fetch", "-q", "--depth", "1", "origin", PINNED_SHA],
            [git, "checkout", "-q", "FETCH_HEAD"],
        ))
        if ok:
            head = subprocess.run([git, "rev-parse", "HEAD"], cwd=tmp, capture_output=True,
                                  text=True).stdout.strip()
            if head != PINNED_SHA:
                raise BuildError(f"git gave commit {head}, expected {PINNED_SHA}")
            tmp.rename(SRC_DIR)
        else:
            shutil.rmtree(tmp, ignore_errors=True)
            say("git fetch failed, trying the zip download instead")
    if not SRC_DIR.exists():
        url = f"https://codeload.github.com/DualSPHysics/DualSPHysics/zip/{PINNED_SHA}"
        zpath = BUILD_ROOT / "src" / f"dsph_{PINNED_SHA[:10]}.zip"
        say(f"downloading {url}")
        try:
            urllib.request.urlretrieve(url, zpath)
        except OSError as e:
            raise BuildError(f"Could not download the DualSPHysics source ({e}). "
                             "Check the internet connection and try again.") from e
        with zipfile.ZipFile(zpath) as z:
            z.extractall(SRC_DIR.parent)
        (SRC_DIR.parent / f"DualSPHysics-{PINNED_SHA}").rename(SRC_DIR)
        zpath.unlink()
    (SRC_DIR / ".solverstudio_sha").write_text(PINNED_SHA)
    say(f"source ready: {SRC_DIR}")


def nvcc_path() -> Path:
    return CUDA_PREFIX / "Library" / "bin" / "nvcc.exe"


def get_toolkit() -> str:
    nvcc = nvcc_path()
    if not nvcc.is_file():
        if not MICROMAMBA.is_file():
            raise BuildError(f"micromamba was not found at {MICROMAMBA}; it is needed to fetch "
                             "the CUDA toolkit without administrator rights.")
        say(f"creating CUDA {CUDA_VERSION} toolkit in {CUDA_PREFIX} (conda-forge, no admin)")
        env = dict(os.environ, MAMBA_ROOT_PREFIX=str(MAMBA_ROOT))
        rc = subprocess.run([str(MICROMAMBA), "create", "-y", "-p", str(CUDA_PREFIX),
                             "-c", "conda-forge", *CONDA_PACKAGES], env=env).returncode
        if rc != 0 or not nvcc.is_file():
            raise BuildError("Creating the CUDA toolkit with micromamba failed (see output above). "
                             "Check the internet connection, then run the script again.")
    out = subprocess.run([str(nvcc), "--version"], capture_output=True, text=True).stdout
    ver = [l for l in out.splitlines() if "release" in l]
    if not ver or f"release {CUDA_VERSION}" not in ver[0]:
        raise BuildError(f"{nvcc} is not CUDA {CUDA_VERSION}: {out.strip()}. "
                         f"Delete {CUDA_PREFIX} and run again.")
    full = ver[0].split(",")[-1].strip().lstrip("V")
    say(f"CUDA toolkit OK: {full}")
    return full


def msvc_env() -> tuple[dict, str]:
    if not VSWHERE.is_file():
        raise BuildError("Visual Studio Installer (vswhere.exe) is missing; "
                         "Visual Studio 2019 Build Tools are required.")
    path = subprocess.run([str(VSWHERE), "-products", "*", "-version", "[16.0,17.0)",
                           "-requires", "Microsoft.VisualStudio.Component.VC.Tools.x86.x64",
                           "-property", "installationPath", "-latest"],
                          capture_output=True, text=True).stdout.strip()
    vcvars = Path(path) / "VC" / "Auxiliary" / "Build" / "vcvars64.bat"
    if not path or not vcvars.is_file():
        raise BuildError("Visual Studio 2019 C++ Build Tools (x64) were not found. Install the "
                         "'Desktop development with C++' workload of VS 2019 Build Tools.")
    out = subprocess.run(f'cmd /s /c ""{vcvars}" -vcvars_ver=14.29 >nul && set"',
                         capture_output=True, text=True, shell=False).stdout
    env = {}
    for line in out.splitlines():
        if "=" in line and not line.startswith("="):
            k, v = line.split("=", 1)
            # Windows names are case-insensitive and cmd prints them as stored: "Path=" when started from PowerShell,
            # cmd or Explorer - env["PATH"] then raised KeyError (review 2026-12-24); upper case, as os.environ
            env[k.upper()] = v
    if "VCTOOLSVERSION" not in env:
        raise BuildError(f"Loading the VS 2019 compiler environment ({vcvars}) failed.")
    lib = CUDA_PREFIX / "Library"
    env["PATH"] = os.pathsep.join([str(lib / "bin"), str(lib / "nvvm" / "bin"), env.get("PATH", "")])
    env["CUDA_PATH"] = str(lib)
    env.pop("CUDAARCHS", None)
    return env, env["VCTOOLSVERSION"].strip()


def jobs_for_memory(max_jobs: int, min_free: float, per_job_gb: float) -> int:
    spare = free_gb() - min_free
    return max(1, min(max_jobs, int(spare // per_job_gb)))


def wait_for_memory(min_free: float, need: float, timeout_s: int = 1800) -> None:
    t0 = time.time()
    while free_gb() < min_free + need:
        if time.time() - t0 > timeout_s:
            raise BuildError(f"Free memory stayed under {min_free + need:.1f} GB for "
                             f"{timeout_s // 60} min; not starting the compiler. Close other "
                             "programs or wait for running jobs, then run again.")
        say(f"waiting for memory: {free_gb():.1f} GB free, need {min_free + need:.1f} GB")
        time.sleep(30)


# The upstream CMakeLists sets COMPILE_FLAGS "/D _WITHMR" on the whole target.
# With Ninja that string also reaches nvcc, which reads "_WITHMR" as a second
# input file ("A single input file is required ..."). This file is injected
# with CMAKE_PROJECT_INCLUDE (the upstream source stays unchanged) and, at the
# end of the top-level CMakeLists, moves _WITHMR to a C/C++-only definition,
# which is what the upstream Visual Studio project does (CUDA files never use it),
# and gives nvcc the WIN32 define that the VS CUDA integration passes by default.
CMAKE_OVERRIDE = """\
# SolverStudio build override (see packaging/build_dualsphysics.py)
function(solverstudio_fix_withmr)
  if(TARGET DualSPHysics)
    set_property(TARGET DualSPHysics PROPERTY COMPILE_FLAGS "")
    target_compile_definitions(DualSPHysics PRIVATE $<$<COMPILE_LANGUAGE:C,CXX>:_WITHMR>)
    # cl.exe gets /DWIN32 from CMAKE_CXX_FLAGS, nvcc's host pass does not (the VS
    # CUDA integration adds it); without it JTimer.h takes the Linux branch.
    target_compile_definitions(DualSPHysics PRIVATE $<$<COMPILE_LANGUAGE:CUDA>:WIN32>)
  endif()
endfunction()
cmake_language(DEFER DIRECTORY "${CMAKE_SOURCE_DIR}" CALL solverstudio_fix_withmr)
"""


def read_stamp(path: Path):
    """The stamp of an earlier build, or None. A stamp that was cut off (stopped while it was written, a full disk) counts as
    none: it ended the script with a JSONDecodeError, with --force too (2026-12-25)."""
    try:
        return json.loads(path.read_text())
    except (OSError, ValueError):
        return None


def write_stamp(path: Path, stamp: dict) -> None:
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(stamp))
    os.replace(tmp, path)


def build_variant(kind: str, env: dict, args, stamp: dict) -> Path:
    exe_name = GPU_EXE if kind == "gpu" else CPU_EXE
    bdir = WORK_DIR / f"build_{kind}"
    stamp_file = bdir / "solverstudio_stamp.json"
    exe = SRC_DIR / "bin" / "windows" / exe_name
    old = read_stamp(stamp_file)
    if kind == "cpu" and isinstance(old, dict):
        old.pop("cuda_arch", None)          # (stamps written before 2026-12-24 still carry it)
    if not args.force and exe.is_file() and old == stamp:
        say(f"{kind.upper()} solver already built ({exe})")
        return exe
    if args.force and bdir.exists():
        shutil.rmtree(bdir)
    bdir.mkdir(parents=True, exist_ok=True)
    log = WORK_DIR / f"build_{kind}.log"
    lib = CUDA_PREFIX / "Library"
    cmake = lib / "bin" / "cmake.exe"
    ninja = lib / "bin" / "ninja.exe"
    opt = "/O2 /Ob2 /DNDEBUG"
    override = WORK_DIR / "solverstudio_override.cmake"
    override.write_text(CMAKE_OVERRIDE)
    cfg = [str(cmake), "-S", str(SRC_DIR / "src" / "source"), "-B", str(bdir), "-G", "Ninja",
           f"-DCMAKE_MAKE_PROGRAM={ninja}",
           f"-DCMAKE_PROJECT_INCLUDE={override.as_posix()}",
           "-DCMAKE_C_COMPILER=cl.exe", "-DCMAKE_CXX_COMPILER=cl.exe",
           "-DENABLE_CHRONO=OFF", "-DENABLE_MOORDYNPLUS=OFF"]
    if kind == "gpu":
        cfg += ["-DCMAKE_BUILD_TYPE=Release", "-DENABLE_CUDA=ON",
                f"-DCMAKE_CUDA_COMPILER={nvcc_path().as_posix()}",
                f"-DCUDAToolkit_ROOT={lib.as_posix()}",
                f"-DCMAKE_CUDA_ARCHITECTURES={args.cuda_arch}"]
        per_job = 3.5  # cicc peaks at ~3.1 GB on JSphGpu_ker.cu (measured)
    else:
        # Single-config Ninja does not get the ReleaseCPU flags from the project,
        # so give them explicitly (same as Release: /O2, as in the VS project).
        cfg += ["-DCMAKE_BUILD_TYPE=ReleaseCPU", "-DENABLE_CUDA=OFF",
                f"-DCMAKE_CXX_FLAGS_RELEASECPU={opt}", f"-DCMAKE_C_FLAGS_RELEASECPU={opt}"]
        per_job = 3.2  # cl.exe peaks at ~3.1 GB on the largest CPU source (measured)
    if run(cfg, env=env, log=log, what=f"configure {kind}") != 0:
        raise BuildError(f"CMake configuration of the {kind.upper()} solver failed; see {log}.")
    jobs = min(args.jobs, MAX_JOBS)
    stops = 0
    t_build = 0.0
    while True:
        # after a stop, ask for some extra headroom (up to +2 GB) before trying again;
        # Ninja resumes, so finished objects are kept between attempts
        wait_for_memory(args.min_free_gb, per_job + min(2.0, 0.5 * stops),
                        timeout_s=int(args.wait_min * 60))
        j = jobs_for_memory(jobs, args.min_free_gb, per_job)
        t0 = time.time()
        rc = run([str(cmake), "--build", str(bdir), "--parallel", str(j)], env=env, log=log,
                 min_free=args.min_free_gb, what=f"build {kind} with {j} job(s)")
        t_build += time.time() - t0
        if rc == 0:
            say(f"{kind.upper()} build finished ({t_build:.0f} s of compiling, "
                f"{stops} memory stop(s))")
            break
        if rc == -999:
            stops += 1
            if stops > args.max_stops:
                raise BuildError(f"The build was stopped {stops} times because free memory "
                                 f"fell under {args.min_free_gb} GB. Free some memory and run "
                                 "the script again (it resumes where it stopped).")
            jobs = max(1, j // 2)
            continue
        raise BuildError(f"Compiling the {kind.upper()} solver failed; see {log}.")
    if not exe.is_file():
        raise BuildError(f"The build finished but {exe} was not produced.")
    write_stamp(stamp_file, stamp)
    return exe


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def install(exes: dict, info: dict) -> None:
    bin_dir = OUT_DIR / "bin"
    bin_dir.mkdir(parents=True, exist_ok=True)
    src_bin = SRC_DIR / "bin" / "windows"
    files = {}
    for name, p in exes.items():
        files[name] = p
    for name in OFFICIAL_TOOLS + OFFICIAL_RUNTIME:
        files[name] = src_bin / name
    files["LICENSE"] = SRC_DIR / "LICENSE"
    for name, p in files.items():
        if not p.is_file():
            raise BuildError(f"{p} is missing from the source tree; cannot install {name}.")
        dst = bin_dir / name
        if not dst.is_file() or sha256(dst) != sha256(p):
            shutil.copy2(p, dst)
    (bin_dir / "README_SOLVERSTUDIO.txt").write_text(README_TEXT.format(
        sha=PINNED_SHA, gpu=GPU_EXE, cpu=CPU_EXE, cuda=CUDA_VERSION, cudafull=info["cuda"],
        msvc=info["msvc"], url=REPO_URL, arch=info["cuda_arch"],
        date=time.strftime("%Y-%m-%d")), encoding="utf-8")
    manifest = dict(info, files={p.name: sha256(p) for p in sorted(bin_dir.iterdir())
                                 if p.is_file() and p.name != "build_info.json"})
    (bin_dir / "build_info.json").write_text(json.dumps(manifest, indent=2))
    say(f"installed into {bin_dir}")


def check(bin_dir: Path) -> bool:
    """Run each solver with -ver (it prints its build info and exits with code 1 by design)."""
    ok = True
    for exe in (GPU_EXE, CPU_EXE):
        p = bin_dir / exe
        if not p.is_file():
            say(f"MISSING {p}")
            ok = False
            continue
        try:                                # (a solver that hangs - a broken GPU driver - must not hang the build)
            r = subprocess.run([str(p), "-ver"], capture_output=True, text=True, cwd=bin_dir, timeout=120)
        except subprocess.TimeoutExpired:
            say(f"{exe}: DOES NOT START: no answer to -ver in 120 s")
            ok = False
            continue
        lines = [l.strip() for l in r.stdout.splitlines() if l.strip()]
        good = bool(lines) and lines[0].startswith("DualSPHysics6")
        ok &= good
        info = " | ".join(l for l in lines[:5] if not l.startswith("<"))
        say(f"{exe}: {'OK' if good else 'DOES NOT START'}: {info}")
    return ok


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--force", action="store_true", help="rebuild the solvers from scratch")
    ap.add_argument("--jobs", type=int, default=MAX_JOBS, help="max parallel compile jobs (<=4)")
    ap.add_argument("--min-free-gb", type=float, default=6.0, help="free-memory floor")
    ap.add_argument("--max-stops", type=int, default=40,
                    help="how often a build may be stopped by the memory guard and resumed")
    ap.add_argument("--wait-min", type=float, default=30,
                    help="minutes to wait for enough free memory before giving up")
    ap.add_argument("--cuda-arch", default=CUDA_ARCHS, help=f"CMAKE_CUDA_ARCHITECTURES (default {CUDA_ARCHS})")
    ap.add_argument("--only", choices=["gpu", "cpu"], help="build only one solver")
    ap.add_argument("--check", action="store_true", help="only run the installed solvers")
    args = ap.parse_args()
    try:
        if args.check:
            return 0 if check(OUT_DIR / "bin") else 1
        if free_gb() < args.min_free_gb:
            raise BuildError(f"Only {free_gb():.1f} GB of memory is free (floor "
                             f"{args.min_free_gb} GB). Try again later.")
        get_source()
        cuda_full = get_toolkit()
        env, msvc = msvc_env()
        say(f"MSVC toolset {msvc}")
        info = {"commit": PINNED_SHA, "repo": REPO_URL, "cuda": cuda_full, "msvc": msvc,
                "cuda_arch": args.cuda_arch, "chrono": False, "moordynplus": False,
                "unofficial": True}
        exes = {}
        out_bin = OUT_DIR / "bin"
        shown = dict(info)                  # what README / build_info.json record about the installed solvers
        for kind in ("gpu", "cpu"):
            if args.only and kind != args.only:
                prev = out_bin / (GPU_EXE if kind == "gpu" else CPU_EXE)
                if prev.is_file():
                    exes[prev.name] = prev
                    if kind == "gpu":
                        # the GPU solver is kept as it was built: the record names its architectures and CUDA (from
                        # the stamp of the build it came from), not this run's --cuda-arch (review 2026-12-24)
                        shown["cuda_arch"] = "not recorded (GPU solver kept from an earlier build)"
                        built = SRC_DIR / "bin" / "windows" / GPU_EXE
                        try:
                            was = json.loads((WORK_DIR / "build_gpu" / "solverstudio_stamp.json").read_text())
                            if built.is_file() and sha256(built) == sha256(prev):
                                shown["cuda_arch"], shown["cuda"] = was["cuda_arch"], was["cuda"]
                        except (OSError, ValueError, KeyError):
                            pass
                continue
            stamp = dict(info, kind=kind,
                         override=hashlib.sha256(CMAKE_OVERRIDE.encode()).hexdigest()[:16])
            if kind == "cpu":
                # the processor build does not depend on the CUDA architectures: another --cuda-arch must not rebuild
                # it (review 2026-12-24)
                stamp.pop("cuda_arch")
            exe = build_variant(kind, env, args, stamp)
            exes[exe.name] = exe
        install(exes, shown)
        if not check(out_bin):
            raise BuildError("An installed solver does not start; see the lines above.")
        return 0
    except BuildError as e:
        say(f"ERROR: {e}")
        return 1


if __name__ == "__main__":
    sys.exit(main())
