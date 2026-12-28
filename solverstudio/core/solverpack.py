"""The solver pack: the Linux solvers as one file (SolverStudio-SolverPack.tar.xz) that is imported into WSL.

The all-in-one .exe carries the Windows solvers. OpenFOAM, CalculiX, FEniCSx, LIGGGHTS, Yade, DualSPHysics, PySPH,
Meep, NEC, GetDP, OpenMC and Geant4 exist for Linux only, so they are shipped as a ready-made Linux file system that
Windows' own WSL feature runs. Installing = `wsl --import SolverStudio <folder> -` fed with the unpacked archive.
Nothing is downloaded. Command line (used by the tests):

    python -m solverstudio.core.solverpack status
    python -m solverstudio.core.solverpack install <pack> [name]
"""
from __future__ import annotations

import lzma
import os
import shutil
import subprocess
import sys

NAME = "SolverStudio"                                   # name of the WSL distro the pack becomes
PACK_FILE = "SolverStudio-SolverPack.tar.xz"
NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
PROBE = ("command -v ccx >/dev/null && command -v liggghts >/dev/null && command -v yade >/dev/null && "
         "[ -f /opt/openfoam13/etc/bashrc ] && [ -x \"$HOME/miniconda3/envs/of2412/bin/simpleFoam\" ] && "
         "python3 -c 'import dolfinx' && [ -f /etc/solverstudio-pack ] && whoami")


class PackError(RuntimeError):
    pass


def _text(b):
    """wsl.exe prints UTF-16 for its own messages and UTF-8 for what Linux programs print."""
    if not b:
        return ""
    if b.count(b"\x00") > len(b) // 4:
        return b.decode("utf-16-le", errors="ignore").replace("\x00", "").strip()
    return b.decode("utf-8", errors="replace").strip()


def _hidden():
    """SOLVERSTUDIO_NO_WSL=1 (core/wsl.py): behave exactly as if this Windows had no wsl.exe."""
    from . import wsl
    return wsl.disabled()


def _wsl(args, timeout=120, **kw):
    if _hidden():
        from . import wsl
        raise wsl.missing_error()
    return subprocess.run(["wsl.exe", *args], capture_output=True, timeout=timeout, creationflags=NOWIN, **kw)


def wsl_ready():
    """(True, '') when Windows can run WSL 2 distros; (False, why) otherwise."""
    if _hidden() or not shutil.which("wsl.exe"):
        return False, "This Windows has no wsl.exe (Windows 10 version 2004 or newer is needed)."
    try:
        r = _wsl(["--status"], timeout=60)
    except (OSError, subprocess.TimeoutExpired) as e:
        return False, f"wsl.exe did not answer ({e})."
    if r.returncode != 0:
        return False, _text(r.stdout + r.stderr)[:600] or "The Windows Subsystem for Linux is not switched on."
    return True, ""


def distros():
    if _hidden():
        return []
    try:
        out = _wsl(["-l", "-q"], timeout=30).stdout
    except (OSError, subprocess.TimeoutExpired):
        return []
    return [l.strip() for l in _text(out).splitlines() if l.strip()]


def installed(name=NAME):
    return name in distros()


def enable_wsl():
    """Ask Windows (with its own administrator prompt) to switch the WSL feature on. Needs a restart afterwards."""
    if _hidden():                       # the test switch: never start an administrator prompt
        return False
    import ctypes
    rc = ctypes.windll.shell32.ShellExecuteW(None, "runas", "wsl.exe", "--install --no-distribution", None, 1)
    return rc > 32


def candidates():
    """Folders where the pack file is looked for, most likely first."""
    home = os.path.expanduser("~")
    out = [os.environ.get("SOLVERSTUDIO_EXE_DIR", ""), os.path.dirname(os.path.abspath(sys.argv[0] or ".")),
           os.getcwd(), os.path.join(home, "Desktop"), os.path.join(home, "Downloads"),
           os.path.join(os.environ.get("OneDrive", ""), "Desktop") if os.environ.get("OneDrive") else ""]
    seen, res = set(), []
    for d in out:
        if d and d.lower() not in seen:
            seen.add(d.lower())
            res.append(d)
    return res


def find_pack():
    for d in candidates():
        p = os.path.join(d, PACK_FILE)
        if os.path.isfile(p):
            return p
    return None


def _vli(buf, i):
    """xz 'variable length integer' at buf[i:] -> (value, next index)."""
    v = s = 0
    while True:
        b = buf[i]
        i += 1
        v |= (b & 0x7F) << s
        if not b & 0x80:
            return v, i
        s += 7
        if s > 63:
            raise ValueError("bad integer")


def unpacked_size(path):
    """Size in bytes of the archive once unpacked, read from the xz index at the end of the file (no unpacking).
    Returns None when the file is not a plain single-stream .xz."""
    try:
        with open(path, "rb") as fh:
            fh.seek(0, os.SEEK_END)
            end = fh.tell()
            fh.seek(end - 12)
            foot = fh.read(12)
            if foot[10:12] != b"YZ":
                return None
            isize = (int.from_bytes(foot[4:8], "little") + 1) * 4
            fh.seek(end - 12 - isize)
            idx = fh.read(isize)
        if idx[0] != 0:
            return None
        n, i = _vli(idx, 1)
        total = 0
        for _ in range(n):
            _, i = _vli(idx, i)
            u, i = _vli(idx, i)
            total += u
        return total
    except (OSError, ValueError, IndexError):
        return None


def default_target(name=NAME):
    return os.path.join(os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), "SolverStudio", "wsl", name)


def space_needed(pack):
    """Bytes of free disk the import needs (unpacked size + 12 % file-system overhead + 2 GB of working room)."""
    raw = unpacked_size(pack) or os.path.getsize(pack) * 4
    return int(raw * 1.12) + 2 * 1024 ** 3


def forget_cached_solvers():
    """The app remembers 'this solver is not installed' - forget that so the new solvers are found."""
    import json
    home = os.path.expanduser("~")
    for fn, drop in ((".solverstudio.json", lambda k: k.startswith("prog:")),
                     (".flowstudio.json", lambda k: k in ("openfoam", "esi"))):
        p = os.path.join(home, fn)
        try:
            with open(p, encoding="utf-8") as fh:
                c = json.load(fh)
        except (OSError, ValueError):
            continue
        c2 = {k: v for k, v in c.items() if not drop(k)}
        if c2 != c:
            with open(p, "w", encoding="utf-8") as fh:
                json.dump(c2, fh, indent=2)
    # ... and what the running program remembers in memory: a "not installed" answered before the install kept the new
    # solvers missing until a restart, although the window says they are available now (review 2026-12-24). A module
    # that is not loaded has nothing remembered.
    from . import wsl
    wsl.forget()
    for mod, attr in (("solverstudio.modules.structural.solvers", "_wsl_cache"),
                      ("solverstudio.core.solver_table", "_CACHE"), ("solverstudio.modules.sph.core", "_WSL_CACHE"),
                      ("flowstudio.foam", "_NO_ESI")):
        cache = getattr(sys.modules.get(mod), attr, None)
        if isinstance(cache, dict):
            cache.clear()


def verify(name=NAME):
    """True when the imported distro starts and holds the solvers; raises PackError with the reason otherwise."""
    try:
        r = _wsl(["-d", name, "--exec", "bash", "-lc", PROBE], timeout=300)
    except (OSError, subprocess.TimeoutExpired) as e:
        raise PackError(f"The solver pack was imported but does not start: {e}") from e
    out = _text(r.stdout)
    if r.returncode != 0 or not out:
        raise PackError("The solver pack was imported but a solver is missing in it: " + _text(r.stderr)[-400:])
    return out.splitlines()[-1].strip()


def install(pack, name=NAME, target=None, progress=None, cancelled=None):
    """Import the pack as WSL distro `name`. progress(fraction 0..1, text) is called while it runs; cancelled() may
    return True to stop. Raises PackError with a message fit for the user. Returns the Linux user name."""
    say = progress or (lambda f, t: None)
    if not os.path.isfile(pack):
        raise PackError(f"The solver pack file was not found:\n{pack}")
    ok, why = wsl_ready()
    if not ok:
        raise PackError("Windows' Linux feature (WSL) is not switched on yet.\n\n" + why)
    if installed(name):
        raise PackError(f"A WSL distro named '{name}' already exists - the solver pack is already installed.")
    target = target or default_target(name)
    os.makedirs(target, exist_ok=True)
    if os.listdir(target):
        raise PackError(f"The install folder is not empty:\n{target}")
    need, free = space_needed(pack), shutil.disk_usage(target).free
    if free < need:
        os.rmdir(target)
        raise PackError(f"Not enough free disk space: the solver pack needs {need / 1024 ** 3:.0f} GB, "
                        f"{free / 1024 ** 3:.0f} GB are free on {os.path.splitdrive(target)[0]}")
    size = os.path.getsize(pack)
    say(0.0, "Starting the import")
    proc = subprocess.Popen(["wsl.exe", "--import", name, target, "-", "--version", "2"], stdin=subprocess.PIPE,
                            stdout=subprocess.PIPE, stderr=subprocess.STDOUT, creationflags=NOWIN)
    err, broke = None, False
    try:
        dec = lzma.LZMADecompressor(format=lzma.FORMAT_XZ)
        done = 0
        with open(pack, "rb") as fh:
            while True:
                if cancelled and cancelled():
                    err = "Cancelled."
                    break
                chunk = fh.read(1 << 20)
                if not chunk:
                    break
                done += len(chunk)
                data = dec.decompress(chunk)
                if data:
                    try:
                        proc.stdin.write(data)
                    except OSError as e:                # (BrokenPipeError too): wsl.exe stopped reading
                        err, broke = f"Windows stopped the import ({e}).", True
                        break
                say(0.97 * done / size, f"Unpacking the solvers - {done / 1024 ** 2:,.0f} of {size / 1024 ** 2:,.0f} MB")
        if err is None and not dec.eof:
            err = "The solver pack file is incomplete (it ends too early) - copy it again."
    except lzma.LZMAError:
        err = "The solver pack file is damaged - copy it again."
    except (BrokenPipeError, OSError) as e:
        err = f"Windows stopped the import ({e})."
    finally:
        try:
            proc.stdin.close()
        except OSError:
            pass
    if err is not None and not broke:
        proc.kill()
    out = b""
    try:
        out = proc.communicate(timeout=1800 if err is None else 120)[0]
    except (subprocess.TimeoutExpired, ValueError, OSError):
        proc.kill()
        err = err or "Windows did not finish the import."
    if err is None and proc.returncode != 0:
        err = "Windows could not import the solver pack:\n" + (_text(out)[-600:] or f"wsl.exe returned {proc.returncode}")
    elif broke and proc.returncode not in (0, None) and _text(out):
        # wsl.exe ended the import itself (the pipe it reads broke): its own message says why - it was read and
        # dropped, and the user saw "Windows stopped the import ([Errno 22] Invalid argument)" (review 2026-12-24)
        err = "Windows could not import the solver pack:\n" + _text(out)[-600:]
    if err is not None:
        remove(name, target)
        raise PackError(err)
    say(0.98, "Checking the solvers")
    try:
        user = verify(name)
    except PackError:
        remove(name, target)
        raise
    forget_cached_solvers()
    say(1.0, "Solver pack installed")
    return user


def remove(name=NAME, target=None):
    """Unregister the pack's distro (only ever the one this module made) and delete its folder."""
    target = target or default_target(name)
    if os.path.isdir(target) and installed(name):
        try:
            _wsl(["--unregister", name], timeout=300)
        except (OSError, subprocess.TimeoutExpired):
            pass
    shutil.rmtree(target, ignore_errors=True)
    forget_cached_solvers()


def status():
    """Plain-language state for the Help dialog and the start-up check."""
    ok, why = wsl_ready()
    pack = find_pack()
    return {"wsl": ok, "why": why, "installed": ok and installed(NAME), "pack": pack,
            "need_gb": round(space_needed(pack) / 1024 ** 3, 1) if pack else None}


if __name__ == "__main__":
    a = sys.argv[1:]
    if a[:1] == ["install"] and len(a) >= 2:
        last = [-1]

        def show(f, t):
            if int(f * 20) != last[0]:
                last[0] = int(f * 20)
                print(f"{f * 100:5.1f} %  {t}", flush=True)
        try:
            print("user:", install(a[1], *(a[2:3] or [NAME]), progress=show))
        except PackError as e:
            print("FAILED:", e)
            sys.exit(1)
    elif a[:1] == ["remove"] and len(a) == 2:
        remove(a[1])
    else:
        print(status())
