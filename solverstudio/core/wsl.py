"""Run Linux solvers inside WSL from Windows (distro auto-detected, cached in ~/.solverstudio.json)."""
from __future__ import annotations

import json
import os
import subprocess
import sys
import threading
import time

CONFIG = os.path.join(os.path.expanduser("~"), ".solverstudio.json")
NOWIN = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
LIST_RETRY = 60.0                               # s: a question WSL gave no answer to is not asked again before this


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
_LATER = {}                                     # question -> when it was last asked without getting an answer
_asking = set()                                 # ... those being asked again in the background just now
_session = [0]                                  # counted up by forget(): an answer to an older question is dropped


def no_answer(key):
    """WSL failed or did not answer in time: the question `key` stays open (see later())."""
    _LATER[key] = time.time()


def answered(key):
    _LATER.pop(key, None)


def unanswered():
    """Is a question to WSL open? Then "not installed" may only mean that WSL did not answer."""
    return bool(_LATER)


def later(key, ask):
    """True while the question `key` is open; the caller then goes on without an answer. `ask` puts it again, in the
    background and LIST_RETRY s after the last try at the earliest. So a WSL that hangs is waited for once. (2026-12-25:
    an open question was put again by whoever needed it next. Each caller in a window stood still for another 30 s every
    minute, and Help > Solvers for 7 to 12 times 120 s.)"""
    t = _LATER.get(key)
    if t is None:
        return False
    if time.time() - t >= LIST_RETRY and key not in _asking:
        _asking.add(key)

        def again():
            try:
                ask()
            finally:
                _asking.discard(key)
        threading.Thread(target=again, name=f"WSL asked again: {key}", daemon=True).start()
    return True


def distros(refresh=False):
    """The WSL distros - or None when wsl.exe could not tell (it failed or did not answer in time): that is no
    answer, and a caller must not remember it as "none" (review 2026-12-24: a slow or failing `wsl -l -q` read as no
    distros - its error lines were even tried as distro names - and every WSL solver stayed "not installed" for the
    whole session). refresh: ask now, also when the last try got no answer."""
    if disabled():
        return []
    if only():
        return [only()]
    if not refresh and later("distros", lambda: distros(refresh=True)):
        return None
    try:
        r = subprocess.run(["wsl.exe", "-l", "-q"], capture_output=True, timeout=30, creationflags=NOWIN)
    except FileNotFoundError:
        answered("distros")
        return []                               # no wsl.exe on this PC: certainly none
    except (OSError, subprocess.TimeoutExpired):
        no_answer("distros")
        return None
    if r.returncode != 0:                       # (also when no distro is installed: then it is asked again later)
        no_answer("distros")
        return None
    answered("distros")
    out = r.stdout
    txt = out.decode("utf-16-le", errors="ignore") if b"\x00" in out else out.decode(errors="ignore")
    return [l.strip().strip("\x00") for l in txt.splitlines() if l.strip().strip("\x00")]


def forget():
    """Forget every answer remembered in memory for this session (a distro, a program, a probe, a failed listing) -
    after the solver pack has been installed or removed, so that what changed is found without a restart."""
    _session[0] += 1                            # (a question being asked again right now would write its old answer back)
    _LATER.clear()
    _MEM.clear()
    with _probe_lock:                           # (... and so would a probe)
        _PROBED.clear()


def missing_error():
    """What starting wsl.exe raises on a PC without WSL - also raised while SOLVERSTUDIO_NO_WSL hides it."""
    return FileNotFoundError(2, "WSL is not available on this PC (or switched off by SOLVERSTUDIO_NO_WSL)", "wsl.exe")


def run(distro, script, timeout=None):
    """Run a bash script string (no shell expansion by wsl.exe itself). Inside a study run the job's Linux processes
    carry the run's tag, so Stop (and the hang watchdog) end exactly them (core/runctl.py)."""
    if disabled():
        raise missing_error()
    from . import runctl
    # the output is read as UTF-8: Linux programs print UTF-8, and WSL_UTF8=1 makes wsl.exe print its own messages
    # in UTF-8 as well (UTF-16 otherwise); it was read in the Windows ANSI code page - a Linux "σ" or "Ł" came out
    # garbled, wsl.exe's own errors with a NUL after every letter (review 2026-12-24)
    return runctl.run(["wsl.exe", "-d", distro, "--exec", "bash", "-c", script], capture_output=True,
                      text=True, timeout=timeout, creationflags=NOWIN, encoding="utf-8", errors="replace",
                      env=dict(os.environ, WSL_UTF8="1"))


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
    if not refresh and later(key, lambda: distro_for(prog, refresh=True)):
        return None                             # (a distro did not answer in time: nobody waits 60 s for it again)
    now = _session[0]
    found, sure = None, True
    ds = distros(refresh=refresh)
    if ds is None:                              # wsl.exe could not list its distros: no answer, nothing remembered
        if key in _LATER:
            no_answer(key)
        return None
    for d in ds:
        try:
            r = run(d, f"command -v {prog}", timeout=60)
        except (OSError, subprocess.TimeoutExpired):
            sure = False
            continue
        if r.returncode == 0 and r.stdout.strip():
            found = d
            break
        sure = sure and has_run(r)
    if now != _session[0]:                      # (forget() came in between: this answer is an old one)
        return found
    if found:
        c = _MEM if pinned else _cfg()          # (as it is now: the answers of other questions came in meanwhile)
        c[key] = found
        _MEM.pop(key, None) if not pinned else None
        if not pinned:
            _save(c)
    elif sure:
        _MEM[key] = ""                          # this session only
    if found or sure:
        answered(key)
    else:
        no_answer(key)
    return found


def has_run(r):
    """Did the command run at all? wsl.exe ends with -1 (4294967295) when it cannot start the distro: that is no answer."""
    return 0 <= r.returncode < 256


def yes(r):
    """The answer of a check (the CompletedProcess of run()) for remembered(): did it end with 0? Raises when WSL could not
    run it."""
    if not has_run(r):
        raise OSError(f"WSL could not run the check: {(r.stderr or r.stdout or '').strip()[:200]}")
    return r.returncode == 0


def has(prog):
    return distro_for(prog) is not None


_PROBED = {}                                    # answers of remembered() for this session
_probe_lock = threading.Lock()


def remembered(key, probe):
    """A slow yes/no check of an installed program (one or more WSL commands, seconds each), asked once: a 'yes' is
    remembered across sessions in the config file (as distro_for does), a 'no' for this session only (the program
    may be installed meanwhile). The window used to ask such questions again on every new study (gui_abuse_all:
    3-4 s pauses). A second caller waits for the first one's answer instead of asking again. A probe that raises (a
    time-out, WSL failing) is no answer: False now, and it is asked again in the background (until 2026-12-25 it counted
    as a 'no': one slow start of WSL and the solver was missing until the program was started again)."""
    if disabled():
        return False
    pinned = bool(only())
    k = f"probe:{key}"
    if (_MEM if pinned else _cfg()).get(k) is True:
        return True
    if key in _PROBED:
        return _PROBED[key]

    def ask():
        now = _session[0]
        try:
            ok = bool(probe())
        except Exception:  # noqa: BLE001 - whatever stopped it
            if now == _session[0]:
                no_answer(k)
            return False
        if now != _session[0]:                  # (forget() came in between: this answer is an old one)
            return ok
        _PROBED[key] = ok
        answered(k)
        if ok:
            c = _MEM if pinned else _cfg()
            c[k] = True
            if not pinned:
                _save(c)
        return ok
    with _probe_lock:
        if key in _PROBED:
            return _PROBED[key]
        if later(k, ask):
            return False
        return ask()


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


# What an interrupted FEniCSx compile left in the Linux home blocks that study in every later run (the story is in
# native.clear_stale_jit). It is removed unless one of this program's Python solvers is at work in the distro; the
# pattern is tied to the start of the command line because the shell that asks names the script in its own as well.
# This program's forms have a folder of their own (DOLFINx adds "fenics" to it). They lay in DOLFINx's default one, where
# the user's own FEniCSx scripts keep theirs: a study started while such a script compiled took its file away (2026-12-25).
_CLEAR_STALE_JIT = ('export XDG_CACHE_HOME="${XDG_CACHE_HOME:-$HOME/.cache}/solverstudio"; '
                    'd="$XDG_CACHE_HOME/fenics"; if [ -d "$d" ] && command -v pgrep >/dev/null && '
                    '! pgrep -f "^[^ ]*python3[^ ]* .*solverstudio/modules/" >/dev/null; then for f in "$d"/*.c; do '
                    'if [ -e "$f" ] && [ ! -e "$f.cached" ]; then rm -f -- "$f"; fi; done; fi; ')


def fenicsx_ready(folder):
    """Bash text to put before a command that runs FEniCSx in `folder` (a Windows path): leftovers of an interrupted
    compile are removed, and a run that needs a form another run is compiling waits for it up to five minutes
    (DOLFINx reads the file written here from the folder it runs in; its default is 10 s)."""
    with open(os.path.join(folder, "dolfinx_jit_options.json"), "w", encoding="utf-8") as fh:
        json.dump({"timeout": 300}, fh)
    return _CLEAR_STALE_JIT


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
    # the EXIT trap removes the scratch folder also when Stop ends the job (bash runs it on the HUP of wsl.exe's end
    # and on the TERM of the run's tag - measured 2026-12-24); without it a stopped job left the folder behind (review
    # 2026-12-24). The last command stays the plain rm, so the exit status is as before. The trap's own rm ignores the
    # next TERM and HUP and does not carry the run's tag: Stop sends several, and a KILL to what is tagged, and they
    # ended an rm that was still at work (2026-12-25).
    from .runctl import WSL_TAG
    script = (f"t=$(mktemp -d \"$HOME/.solverstudio_tmp.XXXXXXXX\") || exit 97; "
              f"trap 'trap \"\" TERM HUP; cd /; env -u {WSL_TAG} rm -rf \"$t\"' EXIT; "
              f"cp {cp_in} \"$t/\" && cd \"$t\" && {{ {command}; }}; "
              f"cp -f \"$t\"/* {shlex.quote(here + '/')} 2>/dev/null; cd /; rm -rf \"$t\"")
    return run(distro, script, timeout=timeout)
