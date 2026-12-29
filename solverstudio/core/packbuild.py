"""Build the Windows solver pack (no administrator rights, nothing installed system-wide):

    .venv\\Scripts\\python packaging\\build_windows_pack.py <pack folder> [options]
    python -m solverstudio.core.packbuild <pack folder> [options]     (the same; the program's Help > Install the
                                                                        Windows solver pack runs this)

    --geant4-from <folder>    copy the Geant4 data sets from this folder (e.g. an existing ~/.geant4_pybind) instead
                              of downloading them from CERN
    --openems-from <folder>   use this unpacked official openEMS Windows package instead of downloading it
    --no-openfoam             leave out ESI OpenFOAM v2412 for Windows (the Flow studies then need WSL)
    --no-battmo               leave out Julia + BattMo.jl (the battery study then has PyBaMM only: not cross-checked)
    --no-geant4-data          leave out the Geant4 data sets (2.0 GB); the manifest then does not list Geant4
    --only battmo             add Julia + BattMo.jl to an existing pack (nothing else is touched; the manifest is
                              rewritten from what the folder holds)
    --only geant4-data        the same for the Geant4 data sets
    --battmo-from <folder>    take julia\\ and battmo\\ (with its package depot) from this pack instead of downloading
    --endf-from <folder>      make the ENDF/B-VIII.0 subset (radiation/endf_subset.py, 35 MB) from an unpacked
                              official OpenMC HDF5 library (https://openmc.org/data/; e.g. WSL's ~/nucdata copy - HDF5
                              cannot open \\\\wsl.localhost paths, so copy the folder to a Windows path first)
    --manifest-only           only (re)write manifest.json from what the folder holds
    --lock <file>             make env\\ exactly from this list (packaging/pack_lock_win64.txt: every conda package with
                              its address and SHA-256, every wheel with its SHA-256) instead of the newest builds
                              conda-forge has today; the automatic tests on GitHub build their pack this way
    --write-lock <file>       write that list from the finished pack in the folder, and stop

What goes in (every version and URL is quoted with its source in docs/research_no_wsl.md):
  env\\          conda-forge win-64 environment made by micromamba (single program, no admin): Python 3.13, FEniCSx
                (fenics-dolfinx 0.11.0, which has no PETSc on Windows - the scripts use SciPy then), CalculiX 2.24, GCC
                16 (MinGW-w64 UCRT; FEniCSx compiles each form with it), NumPy, SciPy, h5py; and pip wheels for
                win_amd64: PyNEC 2.4.1 (NEC-2), geant4_pybind 0.1.3 (Geant4 11.4), KratosMultiphysics +
                KratosDEMApplication 10.4.4, pySPlisHSPlasH 3.0.0, and openEMS 0.37.0 / CSXCAD 0.7.0 from the
                official openEMS package
  openEMS\\      official openEMS v0.37.0 Windows package (MSVC build)
  geant4-data\\  the Geant4 data sets geant4_pybind 0.1.3 expects (G4NDL 4.7.1, G4EMLOW 8.8, ...; 10 of 12, 2.0 GB)
  lammps\\       official LAMMPS 30Sep2026_update1 Windows build (serial, GRANULAR + GRANSURF), unpacked, 201 MB
  nucdata\\      (with --endf-from) the ENDF/B-VIII.0 subset of OpenMC's HDF5 library the radiation study reads, 35 MB
  openfoam\\     ESI OpenFOAM v2412 for Windows (official MinGW build; unpacked with 7-Zip, not installed; its
                serial Pstream library selected - parallel runs would need Microsoft MPI and an administrator), 634 MB
  julia\\        the official portable Julia for Windows (julialang-s3 archive, SHA-256 checked), unpacked
  battmo\\       the Julia environment of the battery study's second solver: BattMo.jl from the General registry,
                every package pinned by Manifest.toml (solverstudio/modules/systems/battmo), its package depot
                (packages, artifacts, precompiled images - SolverStudio's driver compiled in) and a self-test
                (docs/research_battmo_b7.md)
  manifest.json what the program reads (solverstudio/core/native.py)
The pack is used in place: copy the folder next to SolverStudio-AllInOne.exe as "SolverStudio-WindowsPack", or to
%LOCALAPPDATA%\\SolverStudio\\native. Downloads are deleted after unpacking.
"""
from __future__ import annotations

import argparse
import datetime
import fnmatch
import glob
import hashlib
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import time
import urllib.error
import urllib.request
import zipfile

MICROMAMBA_URL = "https://github.com/mamba-org/micromamba-releases/releases/download/2.10.0-0/micromamba-win-64.exe"
MICROMAMBA_SHA256 = "f8b4284bd4eb1134122eaf93b3ea6c7be567e596de5829e1a6f478e34e41974a"      # GitHub's asset digest
CONDA_SPECS = ["python=3.13", "fenics-dolfinx=0.11.0", "calculix=2.24", "scipy", "numpy", "h5py", "setuptools", "pip",
               "libblas=*=*openblas", "gcc"]
PIP_WHEELS = ["PyNEC==2.4.1", "geant4_pybind==0.1.3", "KratosMultiphysics==10.4.4", "KratosDEMApplication==10.4.4",
              "pysplishsplash==3.0.0"]
OPENEMS_URL = ("https://github.com/thliebig/openEMS-Project/releases/download/v0.37.0/"
               "openEMS_x64_v0.37.0_msvc.zip")
OPENEMS_SHA256 = "e4f14fd6e9be7d0c1fd9c244768c21c1c2b62b8aa81f08253ebf6e06040cda5a"        # GitHub's asset digest
G4_URL = "https://cern.ch/geant4-data/datasets"
# geant4_pybind 0.1.3's own list (name, version, file, environment variable, md5 of the .tar.gz)
G4_DATASETS = [
    ("G4NDL", "4.7.1", "G4NDL", "G4NEUTRONHPDATA", "54f0ed3995856f02433d42ec96d70bc6"),
    ("G4EMLOW", "8.8", "G4EMLOW", "G4LEDATA", "328330009df633f7e9b3a9f445745298"),
    ("PhotonEvaporation", "6.1.2", "G4PhotonEvaporation", "G4LEVELGAMMADATA", "d80ba9bdefcf9e23487a26adfa273304"),
    ("RadioactiveDecay", "6.1.2", "G4RadioactiveDecay", "G4RADIOACTIVEDATA", "20d494f73d4bddabd7fab5c06a58895c"),
    ("G4PARTICLEXS", "4.2", "G4PARTICLEXS", "G4PARTICLEXSDATA", "b63341cc97a472b04ff607b094493174"),
    ("G4PII", "1.3", "G4PII", "G4PIIDATA", "05f2471dbcdf1a2b17cbff84e8e83b37"),
    ("RealSurface", "2.2", "G4RealSurface", "G4REALSURFACEDATA", "ea8f1cfa8d8aafd64b71fb30b3e8a6d9"),
    ("G4SAIDDATA", "2.0", "G4SAIDDATA", "G4SAIDXSDATA", "d5d4e9541120c274aeed038c621d39da"),
    ("G4ABLA", "3.3", "G4ABLA", "G4ABLADATA", "b25d093339e1e4532e31038653580ca6"),
    ("G4INCL", "1.3", "G4INCL", "G4INCLDATA", "72c3ff5f7f1e6f727f2ebf3b11ce784f"),
    ("G4ENSDFSTATE", "3.0", "G4ENSDFSTATE", "G4ENSDFSTATEDATA", "c500728534ce3e9fb2fefa0112eb3a74"),
    ("G4CHANNELING", "2.0", "G4CHANNELING", "G4CHANNELINGDATA", "e853fbcba1e8640f7c3a437253955482"),
]
# not needed by any SolverStudio study (optical surfaces, crystal channeling): left out to save disk, still declared
G4_SKIP = ("RealSurface", "G4CHANNELING")
OPENFOAM_URL = "https://dl.openfoam.com/source/v2412/OpenFOAM-v2412-windows-mingw.exe"
# computed 2026-12-21 from the official download (328,718,568 bytes); OpenCFD publishes no checksum
OPENFOAM_SHA256 = "7c31c0526786307465cd34b4ac820530fbd52c31225d9b03713903a8f84a7028"
# official LAMMPS Windows build (serial, GRANULAR + GRANSURF); its manifest is asInvoker, but it is never run: 7-Zip
# unpacks bin\* from the installer (7-Zip is needed on the build machine only). SHA-256 from the published SHA256SUMS.
LAMMPS_URL = ("https://download.lammps.org/packages/windows/2026-09-30_update1/"
              "LAMMPS-Win10-x64-30Sep2026_update1.exe")
LAMMPS_SHA256 = "730cb1abe8b397572ef0e3dc3cc3514523ad1aa34f8d858d20998a8bf0897c2b"
# the official portable Julia (archive, not the installer) and its SHA-256, both from Julia's own release list
# https://julialang-s3.julialang.org/bin/versions.json (docs/research_battmo_b7.md); BattMo.jl and every package it
# needs come from the General registry at the versions pinned in solverstudio/modules/systems/battmo/Manifest.toml
JULIA_VERSION = "1.13.5"
JULIA_URL = "https://julialang-s3.julialang.org/bin/winnt/x64/1.13/julia-1.13.5-win64.zip"
JULIA_SHA256 = "2025399ece080ccf36ed28d0a1efc2a16b1744349d295a278d7baf0583a1cccd"
BATTMO_VERSION = "0.2.10"


def find_7zip():
    """7-Zip's 7z.exe (OpenFOAM's and LAMMPS's Windows packages are archives only 7-Zip opens): the usual install
    folders (per machine or per user), then PATH. None when it is not installed."""
    cands = [os.path.join(os.environ.get(v, ""), "7-Zip", "7z.exe") for v in ("ProgramFiles", "ProgramW6432",
                                                                            "ProgramFiles(x86)")]
    cands.append(os.path.join(os.environ.get("LOCALAPPDATA", ""), "Programs", "7-Zip", "7z.exe"))
    for c in cands:
        if c and os.path.isfile(c):
            return c
    return shutil.which("7z") or shutil.which("7z.exe")


SEVEN_ZIP = find_7zip() or r"C:\Program Files\7-Zip\7z.exe"
NO_7ZIP = ("7-Zip is needed to unpack OpenFOAM and LAMMPS and was not found - install it from https://www.7-zip.org/ "
           "(free; the per-user install needs no administrator), then start again")
NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0


def say(*a):
    """print that never fails on a character the console cannot show (Julia prints UTF-8 box drawing; found
    2026-12-14: a cp1252 console ended the build with UnicodeEncodeError)."""
    enc = getattr(sys.stdout, "encoding", None) or "utf-8"
    print(*(str(x).encode(enc, "replace").decode(enc, "replace") for x in a), flush=True)


def download(url, dest, sha=None):
    """To dest + '.part', renamed only when complete: a broken download is never taken for a good file on the next
    build (found 2026-12-13). Complete = the length the server announced (a connection that closes early raises nothing
    by itself, found 2026-12-21) and, where the publisher's SHA-256 is known, that file. Tried three times, with a pause
    when the server does not answer or is overloaded (GitHub's said 503 for some seconds on 2026-12-25: three tries at
    once would all have met it)."""
    say("download", url)
    part = dest + ".part"
    try:
        for attempt in (1, 2, 3):
            try:
                with urllib.request.urlopen(url, timeout=600) as r, open(part, "wb") as fh:
                    want = r.headers.get("Content-Length")
                    shutil.copyfileobj(r, fh, 1 << 20)
                got = os.path.getsize(part)
                if want and want.isdigit() and got != int(want):
                    raise OSError(f"the download was cut off ({got:,} of {int(want):,} bytes)")
                if sha and sha256(part) != sha:
                    raise OSError("the file does not match its published SHA-256")
                break
            except OSError as e:                          # (URLError is one)
                if attempt == 3:
                    raise SystemExit(f"Could not download {url}: {e}") from None
                say(f"  {e} - trying again")
                if isinstance(e, urllib.error.URLError) and getattr(e, "code", 503) >= 429:
                    time.sleep(20 * attempt)
        os.replace(part, dest)
    finally:
        if os.path.exists(part):
            os.remove(part)
    return dest


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


CONDA_FORGE = "https://conda.anaconda.org/conda-forge/"


def conda_packages(envd):
    """The records (conda-meta) of an environment's packages, each one after the packages it needs."""
    recs = {}
    for f in glob.glob(os.path.join(envd, "conda-meta", "*.json")):
        with open(f, encoding="utf-8") as fh:
            j = json.load(fh)
        recs[j["name"]] = j
    out, todo = [], sorted(recs)
    while todo:
        wait = set(todo)
        ready = [n for n in todo if not any(d.split()[0] in wait - {n} for d in recs[n]["depends"])]
        ready = ready or todo[:1]              # (packages that need each other: any order will do)
        out += [recs[n] for n in ready]
        todo = [n for n in todo if n not in ready]
    return out


def write_lock(pack, path):
    """What a finished pack's env\\ holds, as the file --lock reads: micromamba's explicit format (address and SHA-256
    of every conda package) and, in comment lines, the wheels of PIP_WHEELS with the SHA-256 PyPI publishes for the
    file of this environment's Python. conda-meta also names this PC's folders: only conda-forge's addresses go in."""
    envd = os.path.join(pack, "env")
    recs = conda_packages(envd)
    if not recs:
        raise SystemExit(f"{envd} holds no conda environment")
    lines = ["# The exact content of env\\ in the Windows solver pack, for packbuild --lock. Written by packbuild",
             "# --write-lock from a pack that passed the tests: write it again after a change of the pack.",
             "@EXPLICIT"]
    for r in recs:
        if not r["url"].startswith(CONDA_FORGE):
            raise SystemExit(f"{r['name']} was not installed from {CONDA_FORGE}")
        lines.append(f"{r['url']}#sha256:{r['sha256']}")
    lines.append("# wheels from PyPI (packbuild reads these lines; to micromamba they are comments)")
    for w in PIP_WHEELS:
        dist, ver = w.split("==")
        info = _dist_info(envd, dist)
        if _pip_version(envd, dist) != ver:
            raise SystemExit(f"the pack holds {dist} {_pip_version(envd, dist) or '(missing)'}, not {ver}")
        with open(os.path.join(info, "WHEEL"), encoding="utf-8") as fh:
            tag = next(x.split(":", 1)[1].strip() for x in fh if x.startswith("Tag:"))
        with urllib.request.urlopen(f"https://pypi.org/pypi/{dist}/{ver}/json", timeout=60) as r:
            sha = [u["digests"]["sha256"] for u in json.load(r)["urls"] if u["filename"].endswith(f"-{tag}.whl")]
        if len(sha) != 1:
            raise SystemExit(f"PyPI has no single wheel of {w} for {tag}")
        lines.append(f"#pip {w} --hash=sha256:{sha[0]}")
    with open(path, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    say(f"{path}: {len(recs)} conda packages, {len(PIP_WHEELS)} wheels")


def read_lock(path):
    """{"path", "sha256": {conda package: SHA-256}, "wheels": [requirement with its hash]} of a lock file. It must fit
    CONDA_SPECS and PIP_WHEELS: a lock older than the program would build a pack that belongs to neither."""
    conda, wheels = {}, {}
    try:
        with open(path, encoding="utf-8") as fh:
            for s in (x.strip() for x in fh):
                if s.startswith("#pip "):
                    wheels[s.split()[1].lower()] = s[5:].strip()
                elif s and not s.startswith(("#", "@")):
                    m = re.fullmatch(re.escape(CONDA_FORGE) + r"[\w-]+/([^/#]+)-([^-/#]+)-([^-/#]+)\.(?:conda|tar\.bz2)"
                                     r"#sha256:([0-9a-f]{64})", s)
                    if not m:
                        raise SystemExit(f"{path}: not a conda-forge address with its SHA-256: {s[:200]}")
                    conda[m[1]] = m.groups()[1:]
    except OSError as e:
        raise SystemExit(f"The lock file cannot be read: {e}") from None

    def fits(spec):                            # name, name=version (and its patch releases) or name=version=build
        name, ver, build = (spec.split("=") + ["", ""])[:3]
        v, b, _sha = conda.get(name, ("", "", ""))
        return bool(v) and (ver in ("", "*") or f"{v}.".startswith(f"{ver}.")) and fnmatch.fnmatch(b, build or "*")
    wrong = [s for s in CONDA_SPECS if not fits(s)]
    wrong += [w for w in PIP_WHEELS if not re.search(r"--hash=sha256:[0-9a-f]{64}$", wheels.get(w.lower(), ""))]
    if wrong or len(wheels) != len(PIP_WHEELS):
        raise SystemExit(f"{path} does not fit this program version ({', '.join(wrong) or 'other wheels'}): write it "
                         "again with --write-lock from a pack of this version")
    return {"path": os.path.abspath(path), "sha256": {k: v[2] for k, v in conda.items()},
            "wheels": list(wheels.values())}


def make_env(pack, lock=None):
    mm = os.path.join(pack, "bin", "micromamba.exe")
    if not os.path.isfile(mm):
        os.makedirs(os.path.dirname(mm), exist_ok=True)
        download(MICROMAMBA_URL, mm, MICROMAMBA_SHA256)
    envd = os.path.join(pack, "env")
    e = dict(os.environ, MAMBA_ROOT_PREFIX=os.path.join(pack, "mamba"))
    # a finished step leaves its mark; a half-made environment (stopped, disk full) is made again (found 2026-12-21: it
    # was taken for a complete one, and solvers were silently missing)
    done = os.path.join(pack, "env.done")
    if os.path.isdir(envd) and not os.path.isfile(done):
        say("removing the unfinished environment of an earlier try")
        shutil.rmtree(envd, ignore_errors=True)
    if not os.path.isfile(os.path.join(envd, "python.exe")):
        what = ["--no-rc", "-f", lock["path"]] if lock else ["-c", "conda-forge", "--override-channels", *CONDA_SPECS]
        subprocess.run([mm, "create", "-y", "-q", "-p", envd, *what], env=e, check=True)
    if lock:                                   # (an environment an earlier build left here may be another one)
        have = {r["name"]: r["sha256"] for r in conda_packages(envd)}
        other = sorted(n for n in have.keys() | lock["sha256"].keys() if have.get(n) != lock["sha256"].get(n))
        if other:
            raise SystemExit(f"{envd} is not what the lock file lists ({', '.join(other[:8])}): "
                             "build into a new folder")
    with open(done, "w") as fh:
        fh.write("complete\n")
    subprocess.run([mm, "clean", "-a", "-y", "-q"], env=e, check=False)
    return envd


def pip_wheels(envd, openems_dir, lock=None):
    py = os.path.join(envd, "python.exe")
    wheels = [] if lock else list(PIP_WHEELS)
    if openems_dir:
        tag = f"cp{sys.version_info[0]}{sys.version_info[1]}"
        out = subprocess.run([py, "-c", "import sys; print(f'cp{sys.version_info[0]}{sys.version_info[1]}')"],
                             capture_output=True, text=True).stdout.strip() or tag
        for pat in (f"csxcad-*-{out}-{out}-win_amd64.whl", f"openems-*-{out}-{out}-win_amd64.whl"):
            got = glob.glob(os.path.join(openems_dir, "python", pat))
            if not got:                       # (the manifest would list openEMS without its Python module)
                raise SystemExit(f"openEMS package: no Python wheel {pat} for this environment's Python ({out})")
            wheels += got
    pip = [py, "-m", "pip", "install", "--no-deps", "--no-cache-dir", "--quiet"]
    if lock:                                   # (pip takes hashes from a requirements file only)
        req = os.path.join(os.path.dirname(envd), "wheels.lock.txt")
        with open(req, "w", encoding="ascii") as fh:
            fh.write("\n".join(lock["wheels"]) + "\n")
        try:                                   # (--force-reinstall: pip checks nothing of a package that is there)
            subprocess.run(pip + ["--force-reinstall", "--only-binary", ":all:", "--require-hashes", "-r", req],
                           check=True)
        finally:
            os.remove(req)
    if wheels:                                 # (openEMS's own come out of its package, whose SHA-256 is checked)
        subprocess.run(pip + wheels, check=True)


def get_openems(pack, src):
    dst = os.path.join(pack, "openEMS")
    if os.path.isfile(os.path.join(dst, "openEMS.exe")):
        return dst
    if src and os.path.isfile(os.path.join(src, "openEMS.exe")):
        shutil.copytree(src, dst)
        return dst
    tmp = tempfile.mkdtemp(prefix="oems_", dir=pack)
    try:                                               # (the temp folder goes even when a step fails; 2026-12-13)
        z = download(OPENEMS_URL, os.path.join(tmp, "openems.zip"), OPENEMS_SHA256)
        with zipfile.ZipFile(z) as zf:
            zf.extractall(tmp)
        os.remove(z)
        exe = glob.glob(os.path.join(tmp, "**", "openEMS.exe"), recursive=True)
        if not exe:
            raise SystemExit("openEMS.exe not found in the downloaded package")
        shutil.move(os.path.dirname(exe[0]), dst)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return dst


def _whole(make, dst):
    """make(folder) into dst + '.part', renamed when it is complete."""
    part = dst + ".part"
    shutil.rmtree(part, ignore_errors=True)
    make(part)
    os.replace(part, dst)


def get_geant4_data(pack, src):
    dst = os.path.join(pack, "geant4-data")
    os.makedirs(dst, exist_ok=True)
    for name, ver, fname, _var, md5sum in G4_DATASETS:
        sub = name + ver
        if name in G4_SKIP or os.path.isdir(os.path.join(dst, sub)):
            continue
        if src and os.path.isdir(os.path.join(src, sub)):
            say("copy", sub)
            _whole(lambda t, s_=os.path.join(src, sub): shutil.copytree(s_, t), os.path.join(dst, sub))
            continue
        tgz = download(f"{G4_URL}/{fname}.{ver}.tar.gz", os.path.join(dst, f"{fname}.{ver}.tar.gz"))
        if md5(tgz) != md5sum:
            os.remove(tgz)
            raise SystemExit(f"MD5 check failed for {fname}.{ver}.tar.gz")
        tmp = tempfile.mkdtemp(prefix="g4_", dir=dst)       # unpacked aside, moved when complete
        try:
            with tarfile.open(tgz) as tf:
                tf.extractall(tmp, filter="data")
            for d in os.listdir(tmp):
                os.replace(os.path.join(tmp, d), os.path.join(dst, d))
        finally:
            shutil.rmtree(tmp, ignore_errors=True)
        os.remove(tgz)
    return dst


OPENFOAM_SUB = r"msys64\home\ofuser\OpenFOAM\OpenFOAM-v2412"


def get_openfoam(pack):
    """ESI OpenFOAM v2412 for Windows (official MinGW build) for the Flow studies. Its NSIS installer is taken apart
    with 7-Zip instead of being run (no installer logic, no Microsoft MPI set-up, no registry): msys64.7z holds the
    MSYS2 terminal and, in home\\ofuser\\OpenFOAM\\OpenFOAM-v2412, the programs (platforms\\win64MingwDPInt32Opt\\bin:
    .exe and .dll), etc and bin; only that folder is kept (634 MB). The package's libPstream.dll is its Microsoft MPI
    build (needs msmpi.dll, which needs an administrator to install); its serial stand-in libPstream.dll-dummy is
    copied over it, so every program runs as one process (docs/research_no_wsl_flow.md section 1)."""
    dst = os.path.join(pack, "openfoam")
    if glob.glob(os.path.join(dst, "**", "simpleFoam.exe"), recursive=True):
        return dst
    if not os.path.isfile(SEVEN_ZIP):
        raise SystemExit(NO_7ZIP)
    tmp = tempfile.mkdtemp(prefix="of_", dir=pack)
    try:
        return _unpack_openfoam(tmp, dst)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)        # (several GB left in the pack when a step failed; 2026-12-13)


def _unpack_openfoam(tmp, dst):
    exe = download(OPENFOAM_URL, os.path.join(tmp, "OpenFOAM-v2412-windows-mingw.exe"), OPENFOAM_SHA256)
    subprocess.run([SEVEN_ZIP, "x", "-y", f"-o{tmp}", exe, "msys64.7z", "README.txt", r"licenses\License.txt",
                    "setEnvVariables-v2412.bat"], check=True, stdout=subprocess.DEVNULL)
    os.remove(exe)
    arc = os.path.join(tmp, "msys64.7z")
    subprocess.run([SEVEN_ZIP, "x", "-y", f"-o{tmp}", arc, "-r"] +
                   [os.path.join(OPENFOAM_SUB, d) for d in ("platforms", "etc", "bin", "COPYING", "README.md")],
                   check=True, stdout=subprocess.DEVNULL)
    os.remove(arc)
    src = os.path.join(tmp, OPENFOAM_SUB)
    shutil.rmtree(os.path.join(src, "tutorials"), ignore_errors=True)   # -r also matches names inside tutorials
    os.makedirs(dst, exist_ok=True)
    shutil.move(src, os.path.join(dst, "OpenFOAM-v2412"))
    for f in ("README.txt", "licenses", "setEnvVariables-v2412.bat"):
        shutil.move(os.path.join(tmp, f), os.path.join(dst, f))
    b = os.path.join(dst, "OpenFOAM-v2412", "platforms", "win64MingwDPInt32Opt", "bin")
    shutil.copyfile(os.path.join(b, "libPstream.dll-dummy"), os.path.join(b, "libPstream.dll"))
    shutil.rmtree(tmp, ignore_errors=True)
    return dst


def get_lammps(pack):
    """LAMMPS for the granular study: bin\\* of the official installer, unpacked (not installed); 240.6 MB download,
    201 MB unpacked (ffmpeg.exe left out)."""
    dst = os.path.join(pack, "lammps")
    if os.path.isfile(os.path.join(dst, "bin", "lmp.exe")):
        return dst
    if not os.path.isfile(SEVEN_ZIP):                  # checked before the 240 MB download (2026-12-13)
        raise SystemExit(NO_7ZIP)
    exe = download(LAMMPS_URL, os.path.join(pack, "LAMMPS-installer.exe"))
    h = hashlib.sha256()
    with open(exe, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    if h.hexdigest() != LAMMPS_SHA256:
        os.remove(exe)
        raise SystemExit("LAMMPS installer: SHA-256 does not match the published SHA256SUMS")
    _whole(lambda t: subprocess.run([SEVEN_ZIP, "x", "-y", f"-o{t}", exe, "bin\\*", "LICENSE.txt", "README.txt"],
                                    check=True, creationflags=NOWIN), dst)
    ff = os.path.join(dst, "bin", "ffmpeg.exe")
    if os.path.isfile(ff):
        os.remove(ff)
    os.remove(exe)
    return dst


def get_julia(pack, src=None):
    """The official portable Julia for Windows, unpacked to <pack>\\julia (bin\\julia.exe); the archive's SHA-256 is
    checked against Julia's release list. src: a pack whose julia\\ is copied instead of downloading."""
    dst = os.path.join(pack, "julia")
    if os.path.isfile(os.path.join(dst, "bin", "julia.exe")):
        return dst
    if src and os.path.isfile(os.path.join(src, "julia", "bin", "julia.exe")):
        say("copy", os.path.join(src, "julia"))
        shutil.copytree(os.path.join(src, "julia"), dst)
        return dst
    tmp = tempfile.mkdtemp(prefix="jl_", dir=pack)
    try:
        z = download(JULIA_URL, os.path.join(tmp, "julia.zip"))
        if sha256(z) != JULIA_SHA256:
            os.remove(z)
            raise SystemExit("Julia archive: SHA-256 does not match Julia's release list (versions.json)")
        say("unpack Julia", JULIA_VERSION)
        with zipfile.ZipFile(z) as zf:
            zf.extractall(tmp)
        os.remove(z)
        exe = glob.glob(os.path.join(tmp, "*", "bin", "julia.exe"))
        if not exe:
            raise SystemExit("julia.exe not found in the downloaded archive")
        shutil.move(os.path.dirname(os.path.dirname(exe[0])), dst)
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    return dst


def get_battmo(pack, src=None):
    """BattMo.jl for the battery study (second solver): Julia, then the program's Julia project
    (solverstudio/modules/systems/battmo: Project.toml, Manifest.toml, SolverStudio's driver package) in
    <pack>\\battmo, its packages downloaded from the General registry into <pack>\\battmo\\depot (Pkg.instantiate,
    exactly the pinned versions), precompiled (the driver's workload runs one short discharge so a study run finds the
    simulator compiled) and a self-test discharge. src: a pack whose battmo\\ (with its depot) is copied first - the
    steps then find everything in place. Precompiling needs ~1-3 GB of memory per task:
    SOLVERSTUDIO_JULIA_PRECOMPILE_TASKS sets how many run at once (default 2)."""
    from solverstudio.modules.systems import battmo_jl
    jl = get_julia(pack, src)
    home = os.path.join(pack, "battmo")
    if src and os.path.isdir(os.path.join(src, "battmo", "depot")) and not os.path.isdir(os.path.join(home, "depot")):
        say("copy", os.path.join(src, "battmo"))
        shutil.copytree(os.path.join(src, "battmo"), home)
    battmo_jl.copy_project(home)
    exe = os.path.join(jl, "bin", "julia.exe")
    tasks = os.environ.get("SOLVERSTUDIO_JULIA_PRECOMPILE_TASKS", "2")
    base = [exe, f"--project={home}", "--startup-file=no", "--history-file=no", "--color=no"]
    say("Julia packages: BattMo.jl", BATTMO_VERSION, "and its dependencies (General registry), then precompile")
    # (gc: package versions an older Manifest of the pack used are deleted at once - a pack updated in place keeps
    # only what this Manifest names)
    subprocess.run(base + ["-e", "using Pkg, Dates; Pkg.instantiate(); Pkg.gc(collect_delay=Dates.Day(0)); "
                                 "Pkg.precompile(); Pkg.status()"], cwd=home,
                   env=battmo_jl.julia_env(home, offline=False, precompile_tasks=tasks), check=True,
                   creationflags=NOWIN)
    say("BattMo self-test")
    r = subprocess.run(base + [os.path.join(home, "battmo_run.jl"), "--selftest"], cwd=home,
                       env=battmo_jl.julia_env(home), capture_output=True, text=True, encoding="utf-8",
                       errors="replace", creationflags=NOWIN)
    out = (r.stdout or "") + (r.stderr or "")
    say(out.strip())
    if r.returncode != 0:
        raise SystemExit("BattMo self-test failed: " + out.strip()[-600:])
    with open(os.path.join(home, "selftest.txt"), "w", encoding="utf-8") as fh:
        fh.write(out.strip() + "\n")
    return home


def _battmo_versions(pack):
    """(BattMo version from the pack's Manifest.toml, Julia version from julia\\VERSION-like files) - '' if unknown."""
    bv = ""
    try:
        import tomllib
        with open(os.path.join(pack, "battmo", "Manifest.toml"), "rb") as fh:
            man = tomllib.load(fh)
        bv = str(man.get("deps", {}).get("BattMo", [{}])[0].get("version", ""))
    except (OSError, ValueError, IndexError, KeyError, ImportError):
        pass
    jv = ""
    for f in glob.glob(os.path.join(pack, "julia", "include", "julia", "julia_version.h")):
        try:
            with open(f, encoding="utf-8") as fh:
                for line in fh:
                    if "JULIA_VERSION_STRING" in line:
                        jv = line.split('"')[1]
        except (OSError, IndexError):
            pass
    return bv, jv


def _conda_version(envd, pkg):
    for f in glob.glob(os.path.join(envd, "conda-meta", f"{pkg}-*.json")):
        with open(f, encoding="utf-8") as fh:
            j = json.load(fh)
        if j.get("name") == pkg:
            return j.get("version", "")
    return ""


def _dist_info(envd, dist):
    """The .dist-info folder of an installed Python package, "" if it is not there."""
    for d in glob.glob(os.path.join(envd, "Lib", "site-packages", "*.dist-info")):
        if os.path.basename(d).partition("-")[0].lower().replace("_", "-") == dist.lower().replace("_", "-"):
            return d
    return ""


def _pip_version(envd, dist):
    return os.path.basename(_dist_info(envd, dist))[:-len(".dist-info")].partition("-")[2]


def bundled_nucdata():
    """The ENDF/B-VIII.0 subset (public domain, 35 MB) that ships in the program, or None (a source checkout)."""
    b = os.environ.get("SOLVERSTUDIO_BUNDLE", "")
    d = os.path.join(b, "solvers", "nucdata", "endfb-viii.0-hdf5") if b else ""
    return d if d and os.path.isfile(os.path.join(d, "cross_sections.xml")) else None


EXPECTED = ("python", "fenicsx", "calculix", "gcc", "pynec", "kratos_dem", "splishsplash", "geant4", "lammps", "openems")
NEED_GB = 14                 # free disk for a whole pack: about 8 GB kept, the rest while unpacking
NEED_GB_G4 = 3               # of it for the Geant4 data sets: 2.0 GB kept, and the largest archive beside its content


def write_manifest(pack):
    envd = os.path.join(pack, "env")
    comp = {}
    if os.path.isfile(os.path.join(envd, "python.exe")):
        comp["python"] = {"version": _conda_version(envd, "python"), "path": "env/python.exe",
                          "source": "conda-forge python (micromamba)"}
        if os.path.isdir(os.path.join(envd, "Lib", "site-packages", "dolfinx")):
            comp["fenicsx"] = {"version": _conda_version(envd, "fenics-dolfinx"), "path": "env/python.exe",
                               "check": "env/Lib/site-packages/dolfinx/__init__.py",
                               "source": "conda-forge fenics-dolfinx (win-64, no PETSc)"}
        if os.path.isfile(os.path.join(envd, "Library", "bin", "ccx.exe")):
            comp["calculix"] = {"version": _conda_version(envd, "calculix"), "path": "env/Library/bin/ccx.exe",
                                "source": "conda-forge calculix (win-64)"}
        if os.path.isfile(os.path.join(envd, "Library", "bin", "gcc.exe")):
            comp["gcc"] = {"version": _conda_version(envd, "gcc"), "path": "env/Library/bin/gcc.exe",
                           "source": "conda-forge gcc (MinGW-w64 UCRT)"}
        for name, dist, chk in (("pynec", "PyNEC", "env/Lib/site-packages/PyNEC"),
                                ("kratos_dem", "KratosDEMApplication", "env/Lib/site-packages/KratosMultiphysics/DEMApplication"),
                                ("splishsplash", "pySPlisHSPlasH", None)):
            v = _pip_version(envd, dist)
            if v:
                comp[name] = {"version": v, "path": "env/python.exe", "source": f"PyPI {dist} (win_amd64 wheel)"}
                if chk and os.path.exists(os.path.join(pack, chk)):
                    comp[name]["check"] = chk
        v = _pip_version(envd, "geant4_pybind")
        g4d = os.path.join(pack, "geant4-data")
        if v and os.path.isdir(g4d):
            comp["geant4"] = {"version": v, "path": "env/python.exe", "data": "geant4-data",
                              "source": "PyPI geant4_pybind (win_amd64 wheel) + CERN Geant4 data sets",
                              "datasets": {var: name + ver for name, ver, _f, var, _m in G4_DATASETS},
                              "check": "geant4-data/G4EMLOW8.8"}
    if os.path.isfile(os.path.join(pack, "lammps", "bin", "lmp.exe")):
        comp["lammps"] = {"version": "30Sep2026_update1", "path": "lammps/bin/lmp.exe", "home": "lammps",
                          "source": LAMMPS_URL}
    xs = os.path.join(pack, "nucdata", "endfb-viii.0-hdf5", "cross_sections.xml")
    if os.path.isfile(xs):
        comp["nucdata"] = {"version": "ENDF/B-VIII.0", "path": "nucdata/endfb-viii.0-hdf5/cross_sections.xml",
                           "source": "https://openmc.org/data/ (subset: solverstudio/modules/radiation/endf_subset.py)"}
    oe = os.path.join(pack, "openEMS", "openEMS.exe")
    if os.path.isfile(oe):
        comp["openems"] = {"version": _pip_version(envd, "openEMS") or "0.37.0", "path": "openEMS/openEMS.exe",
                           "source": OPENEMS_URL}
    of = glob.glob(os.path.join(pack, "openfoam", "**", "simpleFoam.exe"), recursive=True)
    if of:
        comp["openfoam"] = {"version": "v2412", "path": os.path.relpath(of[0], pack).replace("\\", "/"),
                            "home": "openfoam", "source": OPENFOAM_URL}
    # BattMo counts only when its self-test passed (selftest.txt is written after it)
    if (os.path.isfile(os.path.join(pack, "julia", "bin", "julia.exe"))
            and os.path.isfile(os.path.join(pack, "battmo", "selftest.txt"))):
        bv, jv = _battmo_versions(pack)
        comp["battmo"] = {"version": bv or BATTMO_VERSION, "julia": jv, "path": "julia/bin/julia.exe",
                          "home": "battmo", "check": "battmo/selftest.txt",
                          "source": JULIA_URL + " + BattMo.jl from the Julia General registry"}
    man = {"format": 1, "name": "SolverStudio Windows solver pack",
           "built": datetime.datetime.now().isoformat(timespec="seconds"), "builder": "packaging/build_windows_pack.py",
           "components": comp}
    tmp = os.path.join(pack, "manifest.json.new")
    with open(tmp, "w", encoding="utf-8") as fh:      # replaced in one step: a program reading it never sees half
        json.dump(man, fh, indent=2)
    os.replace(tmp, os.path.join(pack, "manifest.json"))
    say("manifest:", ", ".join(f"{k} {v.get('version', '')}" for k, v in comp.items()))
    return man


def swap_in(new, dest, wait_s=60.0):
    """new -> dest; the pack that was there is deleted only once the new one is in place, and put back when it cannot be
    (a virus scanner or the indexer holding a file: tried for wait_s)."""

    def move(a, b):
        t0 = time.time()
        while True:
            try:
                return os.replace(a, b)
            except OSError:
                if time.time() - t0 > wait_s:
                    raise
                time.sleep(1.0)
    old = dest + ".old"
    if os.path.isdir(dest):
        if os.path.isdir(old):
            shutil.rmtree(old, ignore_errors=True)
        try:
            move(dest, old)
        except OSError as e:
            # the installed pack is in use (a study running on it, another window): nothing has been changed yet - a
            # plain message, not a bare PermissionError (review 2026-12-24)
            raise RuntimeError(f"The new solver pack is complete but the installed one could not be moved aside ({e}). "
                               "Close programs that use it (a running study, another SolverStudio window) and start "
                               "the installation again: nothing is downloaded twice.") from None
    try:
        move(new, dest)
    except OSError as e:
        if os.path.isdir(old) and not os.path.isdir(dest):
            os.replace(old, dest)
        raise RuntimeError(f"The new solver pack is complete but could not be put in place ({e}). Close programs that use "
                           "the old one and start the installation again: nothing is downloaded twice.") from None
    shutil.rmtree(old, ignore_errors=True)


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("pack")
    ap.add_argument("--geant4-from")
    ap.add_argument("--openems-from")
    ap.add_argument("--openfoam", action="store_true", help="(accepted for old command lines; it is the default)")
    ap.add_argument("--no-openfoam", action="store_true")
    ap.add_argument("--no-battmo", action="store_true")
    ap.add_argument("--no-geant4-data", action="store_true")
    ap.add_argument("--only", choices=["battmo", "geant4-data"], help="only this step, into an existing pack")
    ap.add_argument("--battmo-from")
    ap.add_argument("--endf-from")
    ap.add_argument("--manifest-only", action="store_true")
    ap.add_argument("--lock", help="exact packages of the conda environment (packaging/pack_lock_win64.txt)")
    ap.add_argument("--write-lock", metavar="FILE", help="write that list from the finished pack, and stop")
    ap.add_argument("--dry-run", action="store_true", help="list the steps and the tools found; download nothing")
    a = ap.parse_args(argv)
    pack = os.path.abspath(a.pack)
    if a.write_lock:
        write_lock(pack, a.write_lock)
        return 0
    exact = read_lock(a.lock) if a.lock else None                   # (a wrong one is refused before any download)
    battmo_step = (f"Julia {JULIA_VERSION} (official portable archive) + BattMo.jl {BATTMO_VERSION} (General registry): "
                   "the battery study's second solver, about 2.5 GB")
    g4_step = "Geant4 data sets (CERN, about 2 GB)"
    if a.only:
        steps = [battmo_step if a.only == "battmo" else g4_step]
    else:
        steps = ["conda-forge environment (micromamba): Python, FEniCSx, CalculiX, GCC, NumPy, SciPy"
                 + (f" - exactly the {len(exact['sha256'])} packages of {os.path.basename(a.lock)}" if exact else ""),
                 "openEMS 0.37.0 (official Windows package)",
                 "pip wheels: PyNEC, geant4_pybind, Kratos DEM, SPlisHSPlasH"]
        if not a.no_geant4_data:
            steps.append(g4_step)
        steps.append("LAMMPS (official Windows build)")
        if not a.no_openfoam:
            steps.append("ESI OpenFOAM v2412 for Windows")
        if not a.no_battmo:
            steps.append(battmo_step)
    if a.dry_run:
        print(f"pack folder: {pack}")
        if not a.only:
            print(f"7-Zip: {find_7zip() or 'NOT FOUND - ' + NO_7ZIP}")
        for k, st_ in enumerate(steps, 1):
            print(f"step {k}/{len(steps)}: {st_}")
        print("dry run: nothing downloaded")
        return 0
    if a.only:
        if not os.path.isdir(pack):
            raise SystemExit(f"--only {a.only} adds to an existing pack; {pack} does not exist")
        if a.only == "battmo":
            get_battmo(pack, a.battmo_from)
        else:
            get_geant4_data(pack, a.geant4_from)
        write_manifest(pack)
        return 0
    if not a.manifest_only and not find_7zip():
        raise SystemExit(NO_7ZIP)                  # checked before any download
    os.makedirs(pack, exist_ok=True)
    lock = open(os.path.join(pack, "build.lock"), "a+")             # one builder per folder (two program windows)
    if sys.platform == "win32":
        import msvcrt
        try:
            lock.seek(0)
            msvcrt.locking(lock.fileno(), msvcrt.LK_NBLCK, 1)
        except OSError:
            raise SystemExit("The solver pack is being installed already (by another SolverStudio window).") from None
    if not a.manifest_only:
        have = sum(os.path.getsize(os.path.join(r_, x)) for r_, _d, fs in os.walk(pack) for x in fs)
        free = shutil.disk_usage(pack).free
        need, keep = (NEED_GB - NEED_GB_G4, 6) if a.no_geant4_data else (NEED_GB, 8)
        if free + have < need * 1e9:
            raise SystemExit(f"The solver pack needs about {need} GB of free disk space while it is built ({keep} GB "
                             f"afterwards); {free / 1e9:.1f} GB is free on {os.path.splitdrive(pack)[0] or pack}.")
        envd = make_env(pack, exact)
        oe = get_openems(pack, a.openems_from)
        pip_wheels(envd, oe, exact)
        if not a.no_geant4_data:
            get_geant4_data(pack, a.geant4_from)
        get_lammps(pack)
        if not a.no_openfoam:
            get_openfoam(pack)
        if not a.no_battmo:
            get_battmo(pack, a.battmo_from)
        if a.endf_from:
            from solverstudio.modules.radiation import endf_subset
            endf_subset.main(a.endf_from, os.path.join(pack, "nucdata", "endfb-viii.0-hdf5"))
        elif bundled_nucdata() and not os.path.isdir(os.path.join(pack, "nucdata", "endfb-viii.0-hdf5")):
            say("copy the ENDF/B-VIII.0 data")
            os.makedirs(os.path.join(pack, "nucdata"), exist_ok=True)
            _whole(lambda t: shutil.copytree(bundled_nucdata(), t), os.path.join(pack, "nucdata", "endfb-viii.0-hdf5"))
    comp = write_manifest(pack)["components"]
    if not a.manifest_only:
        want = [k for k in EXPECTED if k != "geant4" or not a.no_geant4_data]
        want += ([] if a.no_openfoam else ["openfoam"]) + ([] if a.no_battmo else ["battmo"])
        lost = [k for k in want if k not in comp]
        if lost:                     # never "installed" with a solver missing
            raise SystemExit("The solver pack is incomplete, missing: " + ", ".join(lost) + ". Start the installation "
                             "again: the finished parts are kept.")


if __name__ == "__main__":
    sys.exit(main())
