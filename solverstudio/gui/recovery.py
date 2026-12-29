"""Autosave and recovery of the open studies.

Every few minutes, before every run and after an unexpected error, each open study's set-up is written to
%LOCALAPPDATA%\\SolverStudio\\recovery\\<this session> in the form the program already uses for it: a Flow or a
Drop-test / Impact study as its project file's content (flowstudio / impactstudio model.Study.to_dict - what Save
writes), a structural study as the study record its solvers read (dataclasses.asdict, as structural/common.py
writes job.json), a Granular study as DemStudy.to_dict, a parametric study as its value set (and its name, solvers,
work folder). A clean exit removes the session's folder; a session whose program is no longer running (a crash, a
forced close, a power cut) is offered back at the next start - one dialog, Restore or Discard.

Results are not part of the recovery (they are re-run or re-read from the study's work folder); only what the user
set up is.
"""
from __future__ import annotations

import dataclasses
import json
import os
import shutil
import time

AUTOSAVE_MS = 3 * 60 * 1000


def root_dir():
    base = os.environ.get("SOLVERSTUDIO_RECOVERY") or os.path.join(
        os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), "SolverStudio", "recovery")
    return base


def _json_default(o):
    try:
        import numpy as np
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, np.generic):
            return o.item()
    except ImportError:
        pass
    if isinstance(o, (set, frozenset, tuple)):
        return list(o)
    if dataclasses.is_dataclass(o):
        return dataclasses.asdict(o)
    raise TypeError(f"not saved: {type(o).__name__}")


def _session_id():
    try:
        import psutil
        ct = int(psutil.Process().create_time())
    except Exception:  # noqa: BLE001
        ct = int(time.time())
    return f"{os.getpid()}-{ct}"


def _alive(session):
    """Is the program that owns this session folder still running (same process id AND start time)?"""
    try:
        pid, ct = (int(x) for x in session.split("-", 1))
    except ValueError:
        return False
    try:
        import psutil
        p = psutil.Process(pid)
        return abs(int(p.create_time()) - ct) <= 1
    except Exception:  # noqa: BLE001 - no such process (or psutil missing: treat as gone)
        return False


# ---------------------------------------------------------------------------------- one study <-> one record
def kind_of(ws):
    from .main import MainWindow
    return MainWindow._queue_kind(ws)


def to_record(ws, title):
    """The study's set-up as a JSON-able dict, or None for a tab that holds no study."""
    kind = kind_of(ws)
    if kind == "struct":
        return {"kind": "struct", "title": title, "workdir": ws.workdir, "study": dataclasses.asdict(ws.study),
                "geometry": ws.geometry, "disabled": sorted(getattr(ws, "disabled", set()))}
    if kind == "dem" and type(ws).__name__ == "Sph3dWorkspace":
        return {"kind": "sph3d", "title": title, "workdir": ws.workdir, "study": ws.study.to_dict(),
                "geometry": ws.geometry}
    if kind == "dem":
        return {"kind": "dem", "title": title, "workdir": ws.workdir, "study": ws.study.to_dict()}
    if kind == "illum":
        return {"kind": "illum", "title": title, "workdir": ws.workdir, "study": dataclasses.asdict(ws.study)}
    if kind in ("param", "sph"):
        return {"kind": "param", "title": title, "key": ws.spec.key, "name": ws.study.name, "workdir": ws.workdir,
                "p": ws.p, "disabled": sorted(ws.disabled)}
    if kind in ("flow", "impact"):
        if getattr(ws, "study", None) is None:
            return None
        return {"kind": kind, "title": title, "study": ws.study.to_dict(), "project_path": ws.project_path}
    return None


def _struct_study(d):
    from ..modules.structural.model import StructStudy, Fixture, Load
    fields = {f.name for f in dataclasses.fields(StructStudy)}
    st = StructStudy(**{k: v for k, v in d.items() if k in fields and k not in ("fixtures", "loads")})
    st.fixtures = [Fixture(**f) for f in d.get("fixtures", [])]
    st.loads = [Load(**l) for l in d.get("loads", [])]
    return st


def _illum_study(d):
    from ..modules.optics import illum_model as M

    def make(cls, x):
        names = {f.name for f in dataclasses.fields(cls)}
        return cls(**{k: v for k, v in x.items() if k in names})
    st = make(M.IllumStudy, {k: v for k, v in d.items() if k not in ("sources", "mirrors", "diffuse", "lenses",
                                                                      "targets")})
    st.sources = [make(M.LightSource, x) for x in d.get("sources", [])]
    st.mirrors = [make(M.SurfaceSet, x) for x in d.get("mirrors", [])]
    st.diffuse = [make(M.SurfaceSet, x) for x in d.get("diffuse", [])]
    st.lenses = [make(M.Lens, x) for x in d.get("lenses", [])]
    st.targets = [make(M.Target, x) for x in d.get("targets", [])]
    return st


def restore(window, rec):
    """Open the study of one record as a tab of `window`. Returns the workspace."""
    from PySide6.QtCore import Qt
    kind = rec["kind"]
    wd = rec.get("workdir")
    if wd and any(os.path.normcase(os.path.abspath(wd)) == os.path.normcase(os.path.abspath(
            getattr(getattr(window.tabs.widget(i), "inner", window.tabs.widget(i)), "workdir", "") or ""))
                  for i in range(window.tabs.count())
                  if isinstance(getattr(getattr(window.tabs.widget(i), "inner", window.tabs.widget(i)), "workdir",
                                        None), str)):
        wd = None                                     # an open study uses that folder already
    if kind == "struct":
        from .structural_ws import StructuralWorkspace
        st = _struct_study(rec["study"])
        if st.type == "fullwave":
            from .fullwave_ws import FullwaveWorkspace as StructuralWorkspace  # noqa: F811
        if st.type == "mag3d":
            from .mag3d_ws import Mag3dWorkspace as StructuralWorkspace  # noqa: F811
        ws = StructuralWorkspace(st, rec["geometry"], wd or window._unique_workdir(st.name))
        ws.disabled = set(rec.get("disabled", []))
        ws.setWindowFlags(Qt.Widget)
        window._add(ws, st.name, "load")
        return ws
    if kind == "sph3d":
        from .sph3d_ws import Sph3dWorkspace
        from ..modules.sph3d.model import Sph3dStudy
        st = Sph3dStudy.from_dict(rec["study"])
        ws = Sph3dWorkspace(st, rec["geometry"], wd or window._unique_workdir(st.name))
        ws.setWindowFlags(Qt.Widget)
        window._add(ws, st.name, "velocity")
        return ws
    if kind == "dem":
        from .dem_ws import DemWorkspace
        from ..modules.dem import model as dm
        st = dm.DemStudy.from_dict(rec["study"])
        ws = DemWorkspace(st, wd or window._unique_workdir(st.name))
        ws.setWindowFlags(Qt.Widget)
        window._add(ws, st.name, "body")
        return ws
    if kind == "illum":
        from .illum_ws import IllumWorkspace
        st = _illum_study(rec["study"])
        ws = IllumWorkspace(st, wd or window._unique_workdir(st.name))
        ws.setWindowFlags(Qt.Widget)
        window._add(ws, st.name, "light")
        return ws
    if kind == "param":
        from . import param_domains
        key, name = rec["key"], rec["name"]
        spec = param_domains.spec(key)
        wd = wd or window._unique_workdir(name)
        if key == "sph":
            from .sph_ws import SphWorkspace
            ws = SphWorkspace(wd, name=name)
        elif key == "flutter":
            from .flutter_ws import FlutterWorkspace
            ws = FlutterWorkspace(workdir=wd, name=name)
        elif key == "optics":
            from .optics_ws import OpticsWorkspace
            ws = OpticsWorkspace(workdir=wd, name=name)
        else:
            from .systems_ws import SystemsWorkspace
            ws = SystemsWorkspace(key, workdir=wd, name=name)
        p = dict(ws.p)
        p.update({k: v for k, v in rec.get("p", {}).items() if k in p})
        try:
            issues = ws.spec.validate(p)
        except Exception:  # noqa: BLE001 - values of another kind (e.g. text for a number): the defaults stay
            issues = None
        if issues is not None:
            # values this version refuses are kept and named; Run refuses them with the reason. (2026-12-25: the study
            # opened with the program's default values instead, without a word - a battery saved at 3C came back at 1C)
            ws.p = p
        ws.disabled = set(rec.get("disabled", []))
        ws._tree()
        ws.redraw(reset=True)
        if issues:
            ws.statusBar().showMessage("Change this before you run the study: " + " ".join(issues))
        window._add(ws, name, spec.icon)
        return ws
    if kind == "flow":
        from flowstudio.gui import main as fm
        from flowstudio import model as fmodel
        w = fm.MainWindow()
        w.setWindowFlags(Qt.Widget)
        w.study = fmodel.Study.from_dict(rec["study"])
        w.project_path = rec.get("project_path")
        w.res = w.plan = None
        w.dirty = True
        w.load_geometry(then=getattr(w, "_load_saved_results", None) or (lambda: w._load_results(quiet=True)))
        window._add_flow_window(w)
        return w
    if kind == "impact":
        from impactstudio.gui import main as im
        from impactstudio import model as imodel
        im.MainWindow._welcome = lambda self: None
        w = im.MainWindow()
        w.setWindowFlags(Qt.Widget)
        w.study = imodel.Study.from_dict(rec["study"])
        w.project_path = rec.get("project_path")
        w.mesh = w.tess = w.frames = w.th = None
        w.dirty = True
        w._update_title()
        w._rebuild_tree()
        w.load_geometry(new=False)
        window._add_impact_window(w)
        return w
    raise ValueError(f"unknown study kind {kind!r}")


# ---------------------------------------------------------------------------------- the session
class Recovery:
    def __init__(self, folder=None):
        self.root = folder or root_dir()
        self.session = _session_id()
        self.dir = os.path.join(self.root, self.session)
        self._written = {}                            # file name -> the text last written (no rewrite if equal)

    def _ensure(self):
        os.makedirs(self.dir, exist_ok=True)
        meta = os.path.join(self.dir, "session.json")
        if not os.path.exists(meta):
            with open(meta, "w", encoding="utf-8") as fh:
                json.dump({"session": self.session, "started": time.strftime("%Y-%m-%d %H:%M:%S")}, fh)

    def save(self, window):
        """Write every open study's record (only those that changed); remove the records of closed tabs."""
        keep = set()
        for i in range(window.tabs.count()):
            w = window.tabs.widget(i)
            ws = getattr(w, "inner", w)
            try:
                rec = to_record(ws, window.tabs.tabText(i))
            except Exception:  # noqa: BLE001 - one study that cannot be written must not stop the others
                rec = None
            if rec is None:
                continue
            uid = getattr(ws, "_recovery_id", None)
            if uid is None:
                uid = ws._recovery_id = f"study_{int(time.time() * 1000) % 10 ** 10}_{id(ws) % 10 ** 6}"
            name = uid + ".json"
            keep.add(name)
            rec["order"] = i
            try:
                text = json.dumps(rec, default=_json_default, indent=1)
            except Exception:  # noqa: BLE001 - one study that cannot be written must not stop the others (review
                continue       # 2026-12-24: a value json cannot write ended the autosave of every study after it)
            if self._written.get(name) == text:
                continue
            self._ensure()
            tmp = os.path.join(self.dir, name + ".tmp")
            with open(tmp, "w", encoding="utf-8") as fh:
                fh.write(text)
            os.replace(tmp, os.path.join(self.dir, name))
            self._written[name] = text
        for name in list(self._written):
            if name not in keep:
                try:
                    os.remove(os.path.join(self.dir, name))
                except OSError:
                    pass
                self._written.pop(name, None)

    def clean_exit(self):
        """A normal end of the program: nothing to recover."""
        shutil.rmtree(self.dir, ignore_errors=True)
        self._written = {}

    # ------------------------------------------------------------------ at start
    def orphans(self):
        """[(session folder, [records])] of earlier sessions whose program is not running any more."""
        out = []
        try:
            names = sorted(os.listdir(self.root))
        except OSError:
            return out
        for s in names:
            d = os.path.join(self.root, s)
            if s == self.session or not os.path.isdir(d) or _alive(s):
                continue
            recs = []
            for f in sorted(os.listdir(d)):
                if f.startswith("study_") and f.endswith(".json"):
                    try:
                        with open(os.path.join(d, f), encoding="utf-8") as fh:
                            recs.append(json.load(fh))
                    except (OSError, ValueError):
                        continue
            if recs:
                out.append((d, sorted(recs, key=lambda r: r.get("order", 0))))
            else:
                shutil.rmtree(d, ignore_errors=True)  # an empty leftover
        return out

    def offer(self, window, ask=None):
        """After a crash or a forced close: one dialog - Restore or Discard. `ask` (tests) replaces the dialog: a
        function(list of study lines) -> True to restore. Returns the number of studies restored."""
        found = self.orphans()
        if not found:
            return 0
        recs = [r for _d, rs in found for r in rs]
        lines = [f"{r.get('title') or r.get('name') or 'Study'} ({_KIND_WORDS.get(r.get('kind'), r.get('kind'))})"
                 for r in recs]
        if ask is None:
            from PySide6.QtWidgets import QMessageBox
            m = QMessageBox(QMessageBox.Question, "SolverStudio",
                            "SolverStudio did not close properly last time. These studies were open:\n\n- " +
                            "\n- ".join(lines[:20]) + ("\n- ..." if len(lines) > 20 else "") +
                            "\n\nRestore them?", parent=window)
            b_restore = m.addButton("Restore", QMessageBox.AcceptRole)
            m.addButton("Discard", QMessageBox.RejectRole)
            m.setDefaultButton(b_restore)
            m.exec()
            yes = m.clickedButton() is b_restore
        else:
            yes = bool(ask(lines))
        n = 0
        if yes:
            from PySide6.QtWidgets import QApplication
            for r in recs:
                try:
                    restore(window, r)
                    n += 1
                except Exception:  # noqa: BLE001 - a study that cannot be restored is reported, the rest go on
                    from . import crash
                    crash.report_exception(f"restoring {r.get('title', 'a study')}")
                QApplication.processEvents()          # the window stays alive between the studies
        for d, _rs in found:
            shutil.rmtree(d, ignore_errors=True)
        if n:
            self.save(window)
        return n


_KIND_WORDS = {"struct": "structural", "dem": "granular", "illum": "illumination", "param": "parametric",
               "flow": "flow", "impact": "drop test / impact"}
