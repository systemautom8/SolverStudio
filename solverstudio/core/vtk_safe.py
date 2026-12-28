"""VTK only in the window's thread (bug sweep 2026-12-13).

A VTK object made or freed in a worker thread while the window renders can deadlock the program for good: the window
thread, inside VTK's garbage collector (freeing graphics resources during a render), calls back into Python - pyvista's
label / text classes are Python subclasses of VTK classes, and VTK's wrapper runs Python when one is freed - and waits
for Python's lock, while the worker holds Python's lock (VTK's wrapped calls keep it) and waits for the collector's
lock. ImpactStudio froze that way after a run (tests/gui_abuse_all.py) and tests/check_vtk_threads.py reproduces it
in seconds. There is no switch for it in VTK, so the rule is: worker threads never touch VTK.

off_thread(fn, *args, log=None, **kw) calls fn directly in the window's thread (or when there is no window), and from
a worker thread runs it in a child Python process (python -m solverstudio.core.vtk_safe): arguments and result go by
pickle, the result must not hold VTK objects (checked), log lines stream back, and the child belongs to the run
(Stop ends it). guard_threads() makes pyvista refuse to build a data set outside the window's thread (tests).
"""
from __future__ import annotations

import importlib
import os
import pickle
import subprocess
import sys
import tempfile
import threading

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
_LOG = "\x1eSSLOG "


def in_window_thread() -> bool:
    """True in the main thread, or when no Qt application exists (command-line tools: nothing renders)."""
    if threading.current_thread() is threading.main_thread():
        return True
    qt = sys.modules.get("PySide6.QtWidgets")
    return qt is None or qt.QApplication.instance() is None


def _vtk_inside(obj, depth=0):
    """A short description of the first VTK object inside obj (containers, dataclasses, objects' __dict__), or ''."""
    if depth > 6 or obj is None or isinstance(obj, (str, bytes, int, float, bool, complex)):
        return ""
    mod = type(obj).__module__ or ""
    if mod.startswith(("vtkmodules", "pyvista", "vtk")):
        return type(obj).__name__
    if isinstance(obj, dict):
        items = list(obj.values())
    elif isinstance(obj, (list, tuple, set, frozenset)):
        items = list(obj)
    elif hasattr(obj, "__dict__") and not mod.startswith("numpy"):
        items = list(vars(obj).values())
    else:
        return ""
    for x in items:
        w = _vtk_inside(x, depth + 1)
        if w:
            return w
    return ""


def off_thread(fn, *args, log=None, **kw):
    """fn(*args, **kw) - here in the window's thread, else in a child process (see the module text). If fn takes a
    `log` keyword, pass log=...: the child's log lines are handed to it as they come."""
    if in_window_thread():
        return fn(*args, **(dict(kw, log=log) if log is not None else kw))
    d = tempfile.mkdtemp(prefix="ss_vtkjob_")
    try:
        job, out = os.path.join(d, "job.pkl"), os.path.join(d, "out.pkl")
        with open(job, "wb") as fh:
            mod = fn.__module__
            if mod == "__main__":                 # a script's own function: the child loads the script by path
                mod = "path:" + os.path.abspath(sys.modules["__main__"].__file__)
            pickle.dump((mod, fn.__qualname__, args, kw, log is not None), fh, protocol=pickle.HIGHEST_PROTOCOL)
        cmd = [sys.executable, "-u", "-m", "solverstudio.core.vtk_safe", job, out]
        env = dict(os.environ)
        env["PYTHONPATH"] = ROOT + os.pathsep + env.get("PYTHONPATH", "")
        # the child writes what it prints in UTF-8, as it is read here: a pipe's default is the ANSI code page, so a
        # log line with a "σ", "Δ" or "Ł" stopped the job with a UnicodeEncodeError (review 2026-12-24)
        env["PYTHONIOENCODING"] = "utf-8:replace"
        try:
            from . import runctl
            p = runctl.popen(cmd, cwd=ROOT, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                             encoding="utf-8", errors="replace")
            touch = runctl.touch
        except ImportError:
            p = subprocess.Popen(cmd, cwd=ROOT, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                                 encoding="utf-8", errors="replace",
                                 creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            touch = None
        tail = []
        try:
            for line in p.stdout:
                if touch is not None:
                    try:
                        touch()
                    except Exception:  # noqa: BLE001 - only a sign of life for the watchdog
                        pass
                line = line.rstrip("\n")
                if line.startswith(_LOG):
                    if log is not None:
                        log(line[len(_LOG):])
                else:
                    tail = (tail + [line])[-40:]
            rc = p.wait()
        except BaseException:
            # the log callback raised (Stopped, or an error of its own): end the child with its whole tree - left
            # running unwatched it would block on its full output pipe and keep files open in the folder that is
            # removed below (review 2026-12-24)
            _end_child(p)
            raise
        finally:
            try:
                p.stdout.close()
            except OSError:
                pass
        try:
            from . import runctl
            run = runctl.current()
            if run is not None:
                run.check()                       # stopped meanwhile: raise Stopped, not a confusing error
        except ImportError:
            pass
        if not os.path.exists(out):
            raise RuntimeError(f"{fn.__qualname__} failed in its process (exit {rc}):\n" + "\n".join(tail[-15:]))
        with open(out, "rb") as fh:
            ok, val = pickle.load(fh)
        if not ok:
            raise val if isinstance(val, BaseException) else RuntimeError(str(val))
        return val
    finally:
        import shutil
        shutil.rmtree(d, ignore_errors=True)


def _end_child(p):
    """End an off_thread child process and everything it started (by PID - core.runctl), and wait for it briefly."""
    try:
        from . import runctl
        runctl._kill_tree(p)
    except Exception:  # noqa: BLE001 - at least the child itself
        try:
            p.kill()
        except OSError:
            pass
    try:
        p.wait(10)
    except Exception:  # noqa: BLE001
        pass


def _child(job, out):
    with open(job, "rb") as fh:
        modname, qual, args, kw, want_log = pickle.load(fh)
    if modname.startswith("path:"):
        import importlib.util as _ilu          # (a bare 'import importlib.util' here made importlib a local name)
        spec = _ilu.spec_from_file_location("_ss_vtkjob_script", modname[5:])
        obj = _ilu.module_from_spec(spec)
        spec.loader.exec_module(obj)
    else:
        obj = importlib.import_module(modname)
    for part in qual.split("."):
        obj = getattr(obj, part)
    if want_log:
        kw = dict(kw, log=lambda t: print(_LOG + str(t).replace("\n", "\n" + _LOG), flush=True))
    try:
        val = obj(*args, **kw)
        w = _vtk_inside(val)
        if w:
            raise TypeError(f"{qual} returned a VTK object ({w}) - it cannot leave its process")
        res = (True, val)
    except BaseException as e:  # noqa: BLE001 - handed to the parent, which raises it there
        import traceback
        traceback.print_exc()
        try:
            pickle.dumps(e)
            res = (False, e)
        except Exception:  # noqa: BLE001
            res = (False, RuntimeError(f"{type(e).__name__}: {e}"))
    with open(out, "wb") as fh:
        pickle.dump(res, fh, protocol=pickle.HIGHEST_PROTOCOL)


_GUARDED = []


def guard_threads(raise_=True):
    """Tests: building a pyvista data set outside the window's thread raises (or is recorded in violations())."""
    import pyvista
    from pyvista.core.dataobject import DataObject
    if getattr(DataObject.__init__, "_ss_guard", False):
        return
    orig = DataObject.__init__

    def init(self, *a, **k):
        if not in_window_thread():
            _GUARDED.append(threading.current_thread().name)
            if raise_:
                raise RuntimeError("VTK data set made outside the window's thread "
                                   f"({threading.current_thread().name}) - see solverstudio.core.vtk_safe")
        orig(self, *a, **k)
    init._ss_guard = True
    DataObject.__init__ = init
    orig_read = pyvista.read

    def read(*a, **k):
        if not in_window_thread():
            _GUARDED.append(threading.current_thread().name)
            if raise_:
                raise RuntimeError("pyvista.read outside the window's thread - see solverstudio.core.vtk_safe")
        return orig_read(*a, **k)
    pyvista.read = read


def violations():
    return list(_GUARDED)


if __name__ == "__main__":
    _child(sys.argv[1], sys.argv[2])
