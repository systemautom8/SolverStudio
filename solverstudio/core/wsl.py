"""Run Linux solvers inside WSL from Windows (distro auto-detected, cached in ~/.solverstudio.json)."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import threading

CONFIG = os.path.join(os.path.expanduser("~"), ".solverstudio.json")
NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0


def _cfg():
    try:
        with open(CONFIG, encoding="utf-8") as fh:
            return json.load(fh)
    except (OSError, ValueError):
        return {}


def _save(c):
    with open(CONFIG, "w", encoding="utf-8") as fh:
        json.dump(c, fh, indent=2)


def disabled():
    """SOLVERSTUDIO_NO_WSL=1: behave as on a PC without WSL (only the Windows-native solvers) - used to test the
    all-in-one package on a machine that does have WSL."""
    return os.environ.get("SOLVERSTUDIO_NO_WSL", "") not in ("", "0")


def only():
    """SOLVERSTUDIO_WSL_DISTRO=<name>: use this one WSL distro and nothing else (and do not touch the remembered
    choices) - used to test the solver pack on a PC that also has the developer's own distro."""
    return os.environ.get("SOLVERSTUDIO_WSL_DISTRO", "").strip()


_MEM = {}                                       # choices remembered for this run only, when only() is set


def distros():
    if disabled():
        return []
    if only():
        return [only()]
    try:
        out = subprocess.run(["wsl.exe", "-l", "-q"], capture_output=True, timeout=30, creationflags=NOWIN).stdout
    except (OSError, subprocess.TimeoutExpired):
        return []
    txt = out.decode("utf-16-le", errors="ignore") if b"\x00" in out else out.decode(errors="ignore")
    return [l.strip().strip("\x00") for l in txt.splitlines() if l.strip().strip("\x00")]


def missing_error():
    """What starting wsl.exe raises on a PC without WSL - also raised while SOLVERSTUDIO_NO_WSL hides it."""
    return FileNotFoundError(2, "WSL is not available on this PC (or switched off by SOLVERSTUDIO_NO_WSL)", "wsl.exe")


def run(distro, script, timeout=None):
    """Run a bash script string (no shell expansion by wsl.exe itself). Inside a study run the job's Linux processes
    carry the run's tag, so Stop (and the hang watchdog) end exactly them (core/runctl.py)."""
    if disabled():
        raise missing_error()
    from . import runctl
    return runctl.run(["wsl.exe", "-d", distro, "--exec", "bash", "-c", script], capture_output=True,
                      text=True, timeout=timeout, creationflags=NOWIN, errors="replace")


def distro_for(prog, refresh=False):
    """The WSL distro that has `prog` on PATH (cached)."""
    if disabled():
        return None
    pinned = bool(only())
    c = _MEM if pinned else _cfg()
    key = f"prog:{prog}"
    # only a "found" is remembered across sessions: one slow answer of a cold WSL, or a solver installed later, must
    # not leave it "not installed" for good (found 2026-12-21)
    if not refresh and (c.get(key) or key in _MEM):
        return c.get(key) or _MEM.get(key) or None
    found, sure = None, True
    for d in distros():
        try:
            r = run(d, f"command -v {prog}", timeout=60)
        except (OSError, subprocess.TimeoutExpired):
            sure = False
            continue
        if r.returncode == 0 and r.stdout.strip():
            found = d
            break
    if found:
        c[key] = found
        _MEM.pop(key, None) if not pinned else None
        if not pinned:
            _save(c)
    elif sure:
        _MEM[key] = ""                          # this session only
    return found


def has(prog):
    return distro_for(prog) is not None


_PROBED = {}                                    # answers of remembered() for this session
_probe_lock = threading.Lock()


def remembered(key, probe):
    """A slow yes/no check of an installed program (one or more WSL commands, seconds each), asked once: a 'yes' is
    remembered across sessions in the config file (as distro_for does), a 'no' for this session only (the program
    may be installed meanwhile). The window used to ask such questions again on every new study (gui_abuse_all:
    3-4 s pauses). A second caller waits for the first one's answer instead of asking again."""
    if disabled():
        return False
    pinned = bool(only())
    k = f"probe:{key}"
    if (_MEM if pinned else _cfg()).get(k) is True:
        return True
    with _probe_lock:
        if key in _PROBED:
            return _PROBED[key]
        try:
            ok = bool(probe())
        except Exception:  # noqa: BLE001 - a check that fails says 'no'
            ok = False
        _PROBED[key] = ok
        if ok:
            if pinned:
                _MEM[k] = True
            else:
                c = _cfg()
                c[k] = True
                _save(c)
    return ok


def probing():
    """Is a remembered() check being asked right now (in another thread)? The window does not wait for it."""
    return _probe_lock.locked()


def path(win_path):
    p = os.path.abspath(win_path)
    drive, rest = os.path.splitdrive(p)
    return f"/mnt/{drive[0].lower()}" + rest.replace("\\", "/")


def q(win_path):
    """The WSL path of a Windows path, quoted for a bash command line (a name such as C:\\Users\\O'Neil broke every
    '...'-quoted path; 2026-12-13)."""
    import shlex
    return shlex.quote(path(win_path))


def nproc(distro):
    if disabled():
        return max(1, os.cpu_count() or 2)
    r = run(distro, "nproc", timeout=30)
    try:
        return int(r.stdout.strip())
    except ValueError:
        return 2


def native_run(distro, here, command, inputs=("job.inp",), timeout=None):
    """Run `command` in a scratch folder on the Linux disk, then copy every file it made back to `here`.

    A solver that writes many small records (CalculiX: .dat/.sta/.cvg every increment) is ~17 x slower when its
    working folder is on the Windows drive (/mnt/c, measured 2026-12-07: 31.6 s vs 1.8 s for the same job), so
    the inputs are copied to ~/.solverstudio_tmp/<random>, the job runs there, and the results come back.
    `here` is the WSL path of the Windows folder. The scratch folder is always removed.
    """
    import shlex
    cp_in = " ".join(shlex.quote(f"{here}/{f}") for f in inputs)
    script = (f"t=$(mktemp -d \"$HOME/.solverstudio_tmp.XXXXXXXX\") || exit 97; "
              f"cp {cp_in} \"$t/\" && cd \"$t\" && {{ {command}; }}; "
              f"cp -f \"$t\"/* {shlex.quote(here + '/')} 2>/dev/null; cd /; rm -rf \"$t\"")
    return run(distro, script, timeout=timeout)
