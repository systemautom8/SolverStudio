"""Unexpected errors: no Python traceback ever reaches the user.

One hook (sys.excepthook, threading.excepthook and Qt's message handler) writes a full report - traceback, program
version, the study that was open, the last lines of the program's log - to %LOCALAPPDATA%\\SolverStudio\\reports and
shows one short plain message ("Something went wrong in <action>; your studies are safe; a report was saved to
<path>"). The open studies are autosaved first, so the sentence is true. The program keeps running.

A run that fails (a solver error, not a bug of the program) is reported the same way, in plain words: the reason
without any traceback, and where the full text was saved.
"""
from __future__ import annotations

import collections
import datetime
import os
import re
import sys
import threading
import time
import traceback

APP = "SolverStudio"
MAX_REPORTS = 200                       # the oldest reports are deleted beyond this (small text files)
_ring = collections.deque(maxlen=400)   # the program's last log lines (status, run log, Qt messages, user actions)
_state = {"window": None, "busy": False, "shown": {}, "action": ("", 0.0), "notifier": None, "n": 0,
          "installed": False}
_tls = threading.local()                # per thread: an error inside the handler itself is not handled again


def base_dir():
    return os.path.join(os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), APP)


def reports_dir():
    return os.environ.get("SOLVERSTUDIO_REPORTS") or os.path.join(base_dir(), "reports")


def note(line):
    """One line of the program's log (kept in memory; the last ones go into a report)."""
    try:
        _ring.append(f"{time.strftime('%H:%M:%S')} {str(line).rstrip()}"[:2000])
    except Exception:  # noqa: BLE001
        pass


def set_action(text):
    """What the user just did (a button, a menu entry, a tree item) - named in the message."""
    text = " ".join(str(text or "").replace("&", "").split())
    if text:
        _state["action"] = (text[:80], time.time())
        note(f"[user] {text[:80]}")


# ---------------------------------------------------------------------------------- tracebacks out of messages
_FILE = re.compile(r'^\s*File "[^"]*", line \d+')
_CHAIN = ("During handling of the above exception", "The above exception was the direct cause")


def plain(text, limit=700):
    """The message of an error in plain words: every Python traceback line removed (they go into the report)."""
    out, code_next = [], False
    for line in str(text or "").splitlines():
        s = line.strip()
        if s.startswith("Traceback (most recent call last)") or any(s.startswith(c) for c in _CHAIN):
            code_next = False
            continue
        if _FILE.match(line):
            code_next = True
            continue
        if code_next and line.startswith("    "):
            continue                    # the source line under a File line, and its ^^^^ marks
        code_next = False
        if s and set(s) <= set("^~ "):
            continue
        out.append(line.rstrip())
    while out and not out[-1].strip():
        out.pop()
    while out and not out[0].strip():
        out.pop(0)
    txt = "\n".join(out).strip() or "unknown error"
    return txt if len(txt) <= limit else txt[:limit].rstrip() + " ..."


# ---------------------------------------------------------------------------------- reports
def _version():
    try:
        from .. import __version__
        return __version__
    except Exception:  # noqa: BLE001
        return "?"


def _studies():
    """(current study line, [every open study]) from the main window's tabs - read in the window's thread only; a
    report written from a worker thread uses the list as it was last seen there (refresh_studies)."""
    if threading.current_thread() is not threading.main_thread():
        return _state.get("studies", ("", []))
    w = _state["window"]
    cur, every = "", []
    try:
        tabs = w.tabs
        for i in range(tabs.count()):
            ws = tabs.widget(i)
            ws = getattr(ws, "inner", ws)
            st = getattr(ws, "study", None)
            kind = getattr(st, "type", None) or getattr(getattr(ws, "spec", None), "key", None) or type(ws).__name__
            line = f"{tabs.tabText(i)} - {kind} ({type(ws).__module__}.{type(ws).__name__})"
            every.append(line)
            if i == tabs.currentIndex():
                cur = line
    except Exception:  # noqa: BLE001
        pass
    _state["studies"] = (cur, every)
    return cur, every


def refresh_studies():
    """Remember the open studies (the window calls this when a tab is added, closed or shown)."""
    _studies()


def _prune(d):
    try:
        fs = sorted((os.path.join(d, f) for f in os.listdir(d) if f.startswith("report_")), key=os.path.getmtime)
        for f in fs[:-MAX_REPORTS]:
            os.remove(f)
    except OSError:
        pass


def write_report(title, text, where=""):
    """Write a report file; returns its path ('' if it could not be written)."""
    try:
        d = reports_dir()
        os.makedirs(d, exist_ok=True)
        _state["n"] += 1
        path = os.path.join(d, f"report_{datetime.datetime.now():%Y%m%d-%H%M%S}_{os.getpid()}_{_state['n']}.txt")
        cur, every = _studies()
        try:
            from PySide6 import __version__ as qtv
        except Exception:  # noqa: BLE001
            qtv = "?"
        body = [f"SolverStudio {_version()} - {title}",
                f"time: {datetime.datetime.now():%Y-%m-%d %H:%M:%S}",
                f"where: {where or '-'}",
                f"python {sys.version.split()[0]}, PySide6 {qtv}, {sys.platform}",
                f"current study: {cur or '-'}",
                "open studies:" + ("".join(f"\n  {s}" for s in every) if every else " -"),
                "", "---- what happened", str(text).rstrip(), "",
                "---- the program's last log lines"] + list(_ring)
        with open(path, "w", encoding="utf-8", errors="replace") as fh:
            fh.write("\n".join(body) + "\n")
        _prune(d)
        try:                                # one line in the running log as well
            with open(os.path.join(base_dir(), "errors.log"), "a", encoding="utf-8") as fh:
                fh.write(f"--- {datetime.datetime.now():%Y-%m-%d %H:%M:%S} {title}: {path}\n")
        except OSError:
            pass
        return path
    except Exception:  # noqa: BLE001 - reporting must never raise
        return ""


def _where(tb_text=""):
    text, t = _state["action"]
    if text and time.time() - t < 60:
        return text
    m = re.findall(r'File "[^"]*[\\/](\w+)\.py", line \d+, in (\w+)', tb_text or "")
    app = [f for f in m if f[0] not in ("runctl", "crash", "threading")]
    return f"{app[-1][1].strip('_').replace('_', ' ')}" if app else "the program"


def _autosave():
    w = _state["window"]
    try:
        if w is not None and hasattr(w, "autosave"):
            w.autosave()
    except Exception:  # noqa: BLE001
        pass


def _quiet():
    w = _state["window"]
    return bool(getattr(w, "_queue", None)) or bool(os.environ.get("SOLVERSTUDIO_NO_POPUPS"))


def message(where, path):
    return f"Something went wrong in {where}; your studies are safe; a report was saved to {path or reports_dir()}"


def _show(where, path, key):
    """The plain message (GUI thread): in the status bar at once, and in a message box after the current event has
    been handled (never inside a paint or a render). At most one box at a time; the same error at most once a
    minute; none during Run All."""
    from PySide6.QtCore import QTimer
    from PySide6.QtWidgets import QApplication
    w = _state["window"]
    msg = message(where, path)
    try:
        if w is not None:
            w.statusBar().showMessage(msg, 30000)
    except Exception:  # noqa: BLE001
        pass
    now = time.time()
    if _state["busy"] or _quiet() or now - _state["shown"].get(key, 0) < 60 or QApplication.instance() is None:
        return
    _state["shown"][key] = now
    QTimer.singleShot(0, lambda: _box(msg))


def _box(msg):
    from PySide6.QtWidgets import QMessageBox
    if _state["busy"]:
        return
    w = _state["window"]
    _state["busy"] = True
    try:
        QMessageBox.warning(w if w is not None and w.isVisible() else None, APP, msg)
    except Exception:  # noqa: BLE001
        pass
    finally:
        _state["busy"] = False


def handle(exc_type, exc, tb, where=None, thread_name=None):
    """An unexpected error: report, autosave, plain message. Never raises."""
    if getattr(_tls, "busy", False):
        return ""
    _tls.busy = True
    try:
        try:
            from ..core.runctl import Stopped
            if issubclass(exc_type, Stopped):         # a stopped run, not an error
                note(f"run stopped: {exc}")
                return ""
        except Exception:  # noqa: BLE001
            pass
        if issubclass(exc_type, KeyboardInterrupt):
            return ""
        txt = "".join(traceback.format_exception(exc_type, exc, tb))
        if thread_name:
            txt = f"in thread {thread_name}\n" + txt
        where = where or _where(txt)
        path = write_report(f"unexpected error ({exc_type.__name__})", txt, where)
        note(f"[error] {exc_type.__name__}: {str(exc)[:200]} -> {path}")
        # the autosave reads the window's tabs: only in the window's thread (a worker's error gets it through the
        # notifier below - found 2026-12-13: it touched the widgets from the worker and raced the timer's save)
        if threading.current_thread() is threading.main_thread():
            _autosave()
        last = traceback.extract_tb(tb)[-1] if tb is not None else None
        key = (exc_type.__name__, getattr(last, "filename", ""), getattr(last, "lineno", 0))
        if threading.current_thread() is threading.main_thread():
            _show(where, path, key)
        elif _state["notifier"] is not None:
            try:
                _state["notifier"].show.emit(where, path, repr(key))
            except Exception:  # noqa: BLE001
                pass
        return path
    except Exception:  # noqa: BLE001
        return ""
    finally:
        _tls.busy = False


def report_exception(where, exc=None):
    """For an `except` that catches an unexpected error on purpose (e.g. New Study): the same report and message.
    Call inside the except block."""
    t, v, tb = sys.exc_info() if exc is None else (type(exc), exc, exc.__traceback__)
    if t is None:
        return ""
    return handle(t, v, tb, where=where)


def run_failed(parent, study_name, text, quiet=False):
    """A run that failed: the full text (with any traceback, the solver's last lines) into a report; the reason in
    plain words to the user (no pop-up when quiet - Run All lists it). Returns (plain reason, report path)."""
    reason = plain(text)
    path = write_report(f"run failed: {study_name}", text, f"the run of {study_name}")
    note(f"[run failed] {study_name}: {reason.splitlines()[0] if reason else ''}")
    if not quiet and not _quiet():
        from PySide6.QtWidgets import QMessageBox
        QMessageBox.warning(parent, APP, f"The run of {study_name} failed:\n\n{reason}\n\nThe full details were saved "
                                         f"to {path or reports_dir()}")
    return reason, path


# ---------------------------------------------------------------------------------- install
def _qt_handler(mode, context, message):
    from PySide6.QtCore import QtMsgType
    names = {QtMsgType.QtDebugMsg: "debug", QtMsgType.QtInfoMsg: "info", QtMsgType.QtWarningMsg: "warning",
             QtMsgType.QtCriticalMsg: "critical", QtMsgType.QtFatalMsg: "fatal"}
    kind = names.get(mode, "message")
    note(f"[Qt {kind}] {message}")
    if mode in (QtMsgType.QtCriticalMsg, QtMsgType.QtFatalMsg):
        where = f"{getattr(context, 'file', '') or ''}:{getattr(context, 'line', 0)}"
        write_report(f"Qt {kind} message", f"{message}\n(at {where}, function {getattr(context, 'function', '')})",
                     "Qt")
    if sys.stderr is not None and mode != QtMsgType.QtDebugMsg:
        try:
            sys.stderr.write(f"Qt {kind}: {message}\n")
        except Exception:  # noqa: BLE001
            pass


def install(window, app=None):
    """Install the hooks for this window (the program's main window). Safe to call more than once."""
    from PySide6.QtCore import QObject, Signal, Slot, QEvent, qInstallMessageHandler
    from PySide6.QtWidgets import QApplication, QAbstractButton, QMenu, QToolButton, QTreeWidget, QTabBar
    _state["window"] = window
    if _state["installed"]:
        return
    _state["installed"] = True
    app = app or QApplication.instance()

    class Notifier(QObject):
        show = Signal(str, str, str)

        @Slot(str, str, str)
        def on_show(self, where, path, key):     # a slot of this window-thread object: queued from workers
            _autosave()
            _show(where, path, key)

        def eventFilter(self, obj, ev):     # what the user did last (named in the message)
            t = ev.type()
            if t == QEvent.MouseButtonRelease:
                try:
                    if isinstance(obj, QMenu):
                        a = obj.activeAction()
                        if a is not None:
                            set_action(a.text())
                    elif isinstance(obj, QToolButton) and obj.defaultAction() is not None:
                        set_action(obj.defaultAction().text())
                    elif isinstance(obj, QAbstractButton):
                        set_action(obj.text() or obj.toolTip())
                    elif isinstance(obj, QTabBar):
                        i = obj.tabAt(ev.position().toPoint())
                        if i >= 0:
                            set_action(f"tab {obj.tabText(i)}")
                except Exception:  # noqa: BLE001
                    pass
            elif t == QEvent.MouseButtonDblClick:
                try:
                    tree = obj.parent() if obj is not None else None
                    if isinstance(tree, QTreeWidget):
                        it = tree.itemAt(ev.position().toPoint())
                        if it is not None:
                            set_action(it.text(0))
                except Exception:  # noqa: BLE001
                    pass
            return False

    n = Notifier()
    n.show.connect(n.on_show)
    _state["notifier"] = n
    if app is not None:
        app.installEventFilter(n)
        app._crash_notifier = n

    def excepthook(t, v, tb):
        handle(t, v, tb)
    sys.excepthook = excepthook

    def thread_hook(a):
        handle(a.exc_type, a.exc_value, a.exc_traceback,
               thread_name=a.thread.name if a.thread is not None else "?")
    threading.excepthook = thread_hook
    qInstallMessageHandler(_qt_handler)
