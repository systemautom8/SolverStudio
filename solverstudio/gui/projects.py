"""Study files: File > Open / Save / Save As / Recent for every study type.

A study file (*.ssproj) is JSON: {"app": "SolverStudio", "format": 1, "version", "saved", "record"} where the record
is the study's set-up exactly as the autosave writes it (recovery.to_record) - one format for every study type, and
the one the program already restores. A CAD file the study uses is kept by its path relative to the study file (and
the absolute path as a fallback), so a folder with the study and its CAD can be moved or sent; when neither is found,
the user is asked where the CAD file is. Results are not in the file: they stay in the study's work folder (shown
again when the same study is opened on the same PC unchanged) or are run again.

Flow and Drop-test / Impact studies keep their own project files (their Save / Open); File > Save on such a tab uses
their Save.
"""
from __future__ import annotations

import json
import os
import time

EXT = ".ssproj"
FILTER = "SolverStudio study (*.ssproj)"
FORMAT = 1
MAX_RECENT = 10
DEFAULT_DIR = os.path.join(os.path.expanduser("~"), "Documents", "SolverStudio Projects")


# ---------------------------------------------------------------------------------- recent files
def _settings():
    from PySide6.QtCore import QSettings
    # tests use their own settings space (SOLVERSTUDIO_SETTINGS) so they never touch the user's recent list
    return QSettings(os.environ.get("SOLVERSTUDIO_SETTINGS", "SolverStudio"), "SolverStudio")


def recent() -> list:
    """Recent study files, newest first, only those that still exist."""
    v = _settings().value("recent_studies", [])
    if isinstance(v, str):
        v = [v]
    return [p for p in (v or []) if isinstance(p, str) and os.path.isfile(p)][:MAX_RECENT]


def remember(path):
    p = os.path.abspath(path)
    lst = [x for x in recent() if os.path.normcase(x) != os.path.normcase(p)]
    _settings().setValue("recent_studies", [p] + lst[:MAX_RECENT - 1])


def forget(path):
    p = os.path.normcase(os.path.abspath(path))
    _settings().setValue("recent_studies", [x for x in recent() if os.path.normcase(x) != p])


# ---------------------------------------------------------------------------------- CAD paths
def _geometries(rec):
    """The geometry dicts of a record that may name a CAD file (struct / sph3d records, and the study of a Flow or
    Impact record)."""
    out = []
    g = rec.get("geometry")
    if isinstance(g, dict):
        out.append(g)
    st = rec.get("study")
    if isinstance(st, dict) and isinstance(st.get("geometry"), dict):
        out.append(st["geometry"])
    return out


def _portable(rec, folder):
    for g in _geometries(rec):
        p = g.get("path")
        if g.get("kind") == "file" and p:
            p = os.path.abspath(p)
            g["path"] = p
            try:
                g["path_rel"] = os.path.relpath(p, folder)
            except ValueError:                 # another drive: only the absolute path
                g.pop("path_rel", None)
    return rec


def missing_cad(rec, folder) -> list:
    """Resolve each CAD path of the record in place (relative to the study file first); return the paths not found."""
    gone = []
    for g in _geometries(rec):
        if g.get("kind") != "file" or not g.get("path"):
            continue
        rel = g.get("path_rel")
        cand = os.path.normpath(os.path.join(folder, rel)) if rel else None
        if cand and os.path.isfile(cand):
            g["path"] = cand
        elif not os.path.isfile(g["path"]):
            gone.append(g)
    return gone


# ---------------------------------------------------------------------------------- write / read
def write(ws, path, title):
    """Write the study of workspace `ws` to `path` (atomically: a crash never leaves half a file)."""
    from . import recovery
    from .. import __version__
    rec = recovery.to_record(ws, title)
    if rec is None:
        raise ValueError("This tab holds no study that can be saved.")
    rec = json.loads(json.dumps(rec, default=recovery._json_default))     # a deep copy, JSON-safe
    if not os.path.isdir(rec.get("workdir") or ""):
        rec.pop("workdir", None)              # (kept when it exists: the same study opened here shows its results)
    path = os.path.abspath(path)
    rec = _portable(rec, os.path.dirname(path))
    doc = {"app": "SolverStudio", "format": FORMAT, "version": __version__,
           "saved": time.strftime("%Y-%m-%d %H:%M:%S"), "record": rec}
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        json.dump(doc, fh, indent=1)
    os.replace(tmp, path)
    remember(path)
    return path


def read(path) -> dict:
    """The record of a study file (ValueError with a plain reason when it is not one this version can open)."""
    try:
        with open(path, encoding="utf-8") as fh:
            doc = json.load(fh)
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as e:
        raise ValueError(f"{os.path.basename(path)} could not be read as a SolverStudio study ({e}).") from e
    if not isinstance(doc, dict) or doc.get("app") != "SolverStudio" or "record" not in doc:
        raise ValueError(f"{os.path.basename(path)} is not a SolverStudio study file.")
    if int(doc.get("format", 0)) > FORMAT:
        raise ValueError(f"{os.path.basename(path)} was saved by a newer SolverStudio ({doc.get('version', '?')}): "
                         "update the program to open it.")
    rec = doc["record"]
    if not isinstance(rec, dict) or "kind" not in rec:
        raise ValueError(f"{os.path.basename(path)} holds no study.")
    return rec


# ---------------------------------------------------------------------------------- the window side
def attach(window, ws, path):
    """Mark a workspace as saved in `path`: closing it or exiting asks only when its set-up changed since."""
    ws._project_file = os.path.abspath(path)
    ws._as_saved = window._set_up(ws)
    ws.session_only = False

    def maybe_save(window=window, ws=ws):
        from PySide6.QtWidgets import QMessageBox
        if window._set_up(ws) == getattr(ws, "_as_saved", None):
            return True
        title = os.path.basename(ws._project_file)
        a = QMessageBox.question(window, "SolverStudio", f"Save the changes to {title}?",
                                 QMessageBox.Save | QMessageBox.Discard | QMessageBox.Cancel, QMessageBox.Save)
        if a == QMessageBox.Cancel:
            return False
        if a == QMessageBox.Save:
            return window.save_study(ws) is not None
        return True
    ws._maybe_save = maybe_save


def open_into(window, path, ask_cad=None):
    """Open a study file as a new tab. ask_cad(old_path) -> new path or '' (the user's choice when a CAD file is
    missing). Returns the workspace."""
    from . import recovery
    path = os.path.abspath(path)
    rec = read(path)
    for g in missing_cad(rec, os.path.dirname(path)):
        new = ask_cad(g["path"]) if ask_cad else ""
        if not new:
            raise ValueError(f"The study's CAD file {g['path']} was not found - it was not opened.")
        g["path"] = new
    ws = recovery.restore(window, rec)
    inner = getattr(ws, "inner", ws)
    if rec.get("kind") in ("flow", "impact"):
        inner.project_path = inner.project_path or None
    else:
        attach(window, inner, path)
    remember(path)
    return ws
