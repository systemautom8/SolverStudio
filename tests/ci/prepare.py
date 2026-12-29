"""Set up a bare Windows machine for the short tests. The workflow .github/workflows/short-tests.yml calls this once per
part, keeps what it made in GitHub's cache, and puts the parts together in every job (docs/TESTING.md).

    python tests/ci/prepare.py bundle <bundle>          the project's published release, unpacked: Python with every
                                                        package, and SU2, OpenCourant, Elmer, DualSPHysics and the ENDF
                                                        data - what users get. Beside its python.exe a software OpenGL
                                                        (these machines have no graphics card), and any package that
                                                        requirements.txt has gained or changed since that release
    python tests/ci/prepare.py base <pack>              the Windows solver pack, built from its public sources exactly
                                                        as packaging/pack_lock_win64.txt lists it, but for:
    python tests/ci/prepare.py geant4 <pack>              the Geant4 data sets (2.0 GB)
    python tests/ci/prepare.py battmo <pack>              Julia and BattMo (2.4 GB)
    python tests/ci/prepare.py finish <bundle> <pack>   in each job, when the parts it needs are there: complete the
                                                        pack and write its manifest

Any Python 3.12 or newer with pip, nothing installed into it. Every download is pinned: an address and its SHA-256, or
an exact version from PyPI or Julia's registry."""
import importlib.metadata
import os
import re
import shutil
import subprocess
import sys
import zipfile

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, ROOT)
from solverstudio.core import packbuild as pb  # noqa: E402

# The release whose Python and solvers the tests use. Its own program code is not unpacked: the repository's is tested.
RELEASE = "v2026.12.23"
RELEASE_URL = f"https://github.com/systemautom8/SolverStudio/releases/download/{RELEASE}/SolverStudio-AllInOne.zip"
RELEASE_SHA256 = "01386f7cd51c11acb53da2d75d7878965fc9973f8118a1a3fb71b9389b9a87af"
# Mesa's OpenGL for Windows, drawn by the processor (llvmpipe): the build that PyVista's own GitHub action installs
MESA_URL = ("https://github.com/pal1000/mesa-dist-win/releases/download/26.2.8/"
            "mesa3d-26.2.8-release-msvc.7z")
MESA_SHA256 = "e4d6da116961fc5ab94c0b94ec3717a2f1c6fb93571d39f7544a20bb56c13c53"
MESA_FILES = ("opengl32.dll", "libgallium_wgl.dll")
# in requirements.txt, but left out of the release on purpose (packaging/build_allinone.ps1): nothing imports them
LEFT_OUT = {"pymupdf", "pymupdf4llm", "pymupdf-layout"}


def canon(name):
    return re.sub(r"[-_.]+", "-", name).lower()


def new_packages(site, requirements):
    """The lines of requirements.txt that the packages in `site` do not meet: added or changed since the release."""
    have = {canon(d.metadata["Name"]): d.version for d in importlib.metadata.distributions(path=[site])}
    out = []
    with open(requirements, encoding="utf-8") as fh:
        for line in (x.split("#")[0].strip() for x in fh):
            if not line:
                continue
            m = re.fullmatch(r"([A-Za-z0-9._-]+)==([A-Za-z0-9.!+_-]+)", line)
            if not m:                          # (a line read wrongly would leave a package out without a word)
                raise SystemExit(f"requirements.txt: only name==version can be read here, not: {line[:200]}")
            if canon(m[1]) not in LEFT_OUT and have.get(canon(m[1])) != m[2]:
                out.append(line)
    return out


def bundle(out):
    os.makedirs(out, exist_ok=True)
    archive = pb.download(RELEASE_URL, os.path.join(out, "release.zip"), RELEASE_SHA256)
    with zipfile.ZipFile(archive) as z:
        exe = z.extract("SolverStudio-AllInOne.exe", out)
    os.remove(archive)
    with zipfile.ZipFile(exe) as z:            # (a starter program with a zip file behind it)
        z.extractall(out, [n for n in z.namelist() if n.startswith(("python/", "solvers/"))])
    os.remove(exe)
    home = os.path.join(out, "python")
    py = os.path.join(home, "python.exe")
    archive = pb.download(MESA_URL, os.path.join(out, "mesa.7z"), MESA_SHA256)
    # beside python.exe: Windows looks there before its own folder, where OpenGL 1.1 is all that a PC without a
    # graphics driver has
    subprocess.run([pb.find_7zip(), "e", "-y", f"-o{home}", archive, *(f"x64\\{f}" for f in MESA_FILES)], check=True,
                   stdout=subprocess.DEVNULL)
    os.remove(archive)
    lost = [f for f in ("python.exe", *MESA_FILES) if not os.path.isfile(os.path.join(home, f))]
    if lost:
        raise SystemExit(f"not in the downloaded archives: {', '.join(lost)}")
    site, req = os.path.join(home, "Lib", "site-packages"), os.path.join(ROOT, "requirements.txt")
    new = new_packages(site, req)
    print(f"release {RELEASE}; packages of requirements.txt it does not have: {', '.join(new) or 'none'}", flush=True)
    if new:                                    # (the release has no pip: this Python's pip installs into it)
        subprocess.run([sys.executable, "-m", "pip", "--python", py, "install", "--no-deps", "--only-binary", ":all:",
                        "--no-cache-dir", "--disable-pip-version-check", *new], check=True)
        left = new_packages(site, req)
        if left:
            raise SystemExit(f"still not as requirements.txt says: {', '.join(left)}")
    # most of the release's packages come without compiled .pyc files: the first tests of every job would wait for the
    # compiler and be timed with it (a few files are templates for other Python versions and do not compile: no error)
    subprocess.run([py, "-m", "compileall", "-qq", "-j", "0", os.path.join(home, "Lib")], check=False)
    subprocess.run([py, "-c", "import sys, numpy, vtk, PySide6; print('Python', sys.version.split()[0], 'NumPy', "
                    "numpy.__version__, 'VTK', vtk.vtkVersion().GetVTKVersion(), 'PySide6', PySide6.__version__)"],
                   check=True)


def base(pack):
    pb.main([pack, "--lock", os.path.join(ROOT, "packaging", "pack_lock_win64.txt"), "--no-geant4-data",
             "--no-battmo"])


def geant4(pack):
    os.makedirs(pack, exist_ok=True)
    pb.main([pack, "--only", "geant4-data"])


def battmo(pack):
    os.makedirs(pack, exist_ok=True)
    # Julia compiles for the processor it finds, and GitHub's machines have several kinds: a job on another kind than
    # this one would compile everything again. "sysimage": for the same range of processors as Julia itself.
    os.environ.setdefault("JULIA_CPU_TARGET", "sysimage")
    pb.main([pack, "--only", "battmo"])


def finish(bundle_, pack):
    data = os.path.join("nucdata", "endfb-viii.0-hdf5")
    if not os.path.isdir(os.path.join(pack, data)):
        shutil.copytree(os.path.join(bundle_, "solvers", data), os.path.join(pack, data))
    have = pb.write_manifest(pack)["components"]
    lost = [k for k in (*pb.EXPECTED, "openfoam", "nucdata") if k not in have and k != "geant4"]
    if lost:
        raise SystemExit(f"the solver pack is incomplete, missing: {', '.join(lost)}")


def main(argv):
    todo = {"bundle": (bundle, 1), "base": (base, 1), "geant4": (geant4, 1), "battmo": (battmo, 1),
            "finish": (finish, 2)}
    if not argv or argv[0] not in todo or len(argv) != 1 + todo[argv[0]][1]:
        raise SystemExit(__doc__)
    folders = [os.path.abspath(a) for a in argv[1:]]
    todo[argv[0]][0](*folders)
    for d in folders:
        u = shutil.disk_usage(d)
        print(f"{d}: {', '.join(sorted(os.listdir(d)))}")
        print(f"    {u.free / 1e9:.0f} of {u.total / 1e9:.0f} GB free on this drive")


if __name__ == "__main__":
    main(sys.argv[1:])
