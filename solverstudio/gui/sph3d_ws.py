"""3-D free-surface study on CAD (SPH): the window. Each CAD body gets a role - the water at the start, a fixed wall, a
body that moves as given, or one that floats freely - and DualSPHysics (on the graphics card) and SPlisHSPlasH solve it.
The study itself: solverstudio/modules/sph3d."""
from __future__ import annotations

import copy
import os
import threading

import numpy as np
from PySide6.QtCore import QObject, QSize, Qt, QTimer, Signal
from PySide6.QtGui import QAction, QColor, QFont
from PySide6.QtWidgets import (QCheckBox, QComboBox, QDialog, QDialogButtonBox, QFileDialog, QFormLayout, QHBoxLayout,
                               QHeaderView, QLabel, QLineEdit, QMainWindow, QMenu, QMessageBox, QPlainTextEdit,
                               QProgressBar, QPushButton, QSlider, QSplitter, QStackedWidget, QTableWidget,
                               QTableWidgetItem, QToolBar, QToolButton, QTreeWidget, QTreeWidgetItem, QVBoxLayout,
                               QWidget)

from impactstudio.gui.icons import icon
from impactstudio.gui.panels import Panel, dspin
from impactstudio.gui.viewer import Viewer
from ..core import runctl
from ..modules.sph3d import compare, dsph, geom, splish
from ..modules.sph3d.model import MOTIONS, ROLES, Sph3dStudy, issues as study_issues
from . import crash
from .cad_unit import UnitBox, chosen_file, show_remarks
from .runguard import RunGuard, stop_button

KIND_LABEL = "Free surface 3-D (SPH)"
# (bench F2, tests/bench_sph3d.py: a wave paddle against wave theory, 2026-12-22)
WAVES = ("Waves come out too low when few particles share their height: 22 - 26 % too low with 4 particles over the "
         "wave height, 10 - 12 % with 8 (our wave paddle test).")


def engines_available():
    """[(key, label)] of the SPH engines installed: DualSPHysics (comes with the program), SPlisHSPlasH (solver pack)."""
    out = []
    if dsph.home():
        g = dsph.gpu_known()             # (asked in the background by the study's window: the question takes 1 - 3 s)
        out.append(("dsph", dsph.LABEL + ("" if g is None else " - graphics card" if g else " - processor")))
    if splish.available():
        out.append(("splish", splish.LABEL))
    return out


def _vec(text, n=3):
    try:
        v = [float(x) for x in text.replace(";", ",").split(",") if x.strip()]
    except ValueError:
        raise ValueError(f"'{text}': give {n} numbers separated by commas.") from None
    if len(v) != n or not all(np.isfinite(v)):
        raise ValueError(f"'{text}': give {n} numbers separated by commas.")
    return v


class _Bridge(QObject):
    tess = Signal(object, str)
    done = Signal(object, str)
    gpu = Signal()


# ------------------------------------------------------------------------------------------------- panels
class BodiesPanel(Panel):
    """The role of every body; for the selected one its density (floating) or motion (moving)."""

    def __init__(self, ws):
        super().__init__("Bodies", "body", ws)
        self.ws = ws
        st, t = ws.study, ws.tess
        self.tags = list(t.bodies)
        self.data = {str(b): dict(st.bodies.get(str(b)) or {"role": "wall"}) for b in self.tags}
        self.table = QTableWidget(len(self.tags), 2)
        self.table.setHorizontalHeaderLabels(["Body", "Role"])
        self.table.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        names = dict(zip(t.bodies, t.body_names))
        for r, b in enumerate(self.tags):
            it = QTableWidgetItem(names.get(b, str(b)))
            it.setFlags(it.flags() & ~Qt.ItemIsEditable)
            self.table.setItem(r, 0, it)
            cb = QComboBox()
            for k, lab in ROLES.items():
                cb.addItem(lab, k)
            cb.setCurrentIndex(max(cb.findData(self.data[str(b)].get("role", "wall")), 0))
            cb.currentIndexChanged.connect(lambda _i, row=r: self._role_changed(row))
            self.table.setCellWidget(r, 1, cb)
        self.body.addWidget(self.table)
        g = self.group("Selected body")
        self.what = QLabel("")
        self.what.setWordWrap(True)
        g.addRow(self.what)
        self.density = dspin(500.0, 10.0, 20000.0, 1, "kg/m³")
        g.addRow("Density (floating)", self.density)
        self.motion = QComboBox()
        for k, lab in MOTIONS.items():
            self.motion.addItem(lab, k)
        g.addRow("Motion", self.motion)
        self.vel = QLineEdit("0, 0, 0")
        g.addRow("Velocity (m/s: x, y, z)", self.vel)
        self.rpm = dspin(0.0, -1e5, 1e5, 3, "rpm")
        g.addRow("Speed of turning", self.rpm)
        self.ap = QLineEdit("0, 0, 0")
        g.addRow("Axis point (mm)", self.ap)
        self.ad = QLineEdit("0, 0, 1")
        g.addRow("Axis direction", self.ad)
        self.amp = dspin(10.0, 0.0, 1e5, 3, "mm")
        g.addRow("Amplitude", self.amp)
        self.freq = dspin(1.0, 0.0, 1e4, 4, "Hz")
        g.addRow("Frequency", self.freq)
        self.dirn = QLineEdit("1, 0, 0")
        g.addRow("Direction", self.dirn)
        self.cur = None
        self.table.currentCellChanged.connect(lambda r, *_: self._select(r))
        self.motion.currentIndexChanged.connect(lambda _i: self._enable())
        if self.tags:
            self.table.selectRow(0)
            self._select(0)

    def _role(self, r):
        return self.table.cellWidget(r, 1).currentData()

    def _role_changed(self, r):
        """A body's Role changed (review 2026-12-24: on the selected row the values typed were dropped - the details
        were reloaded without storing them; on another row the details switched to that body while the table still
        showed the first one selected)."""
        if self.cur == r:
            try:
                self._store(r, role=self.data[str(self.tags[r])].get("role", "wall"))  # under the role typed for
            except ValueError:
                pass                      # (shown again on OK, with the reason)
        self.table.selectRow(r)           # another row: becomes the selected one (its details below)
        self._select(r)

    def _store(self, r, role=None):
        """The detail widgets into the data of row r (role: the role they were filled in for; None = the row's)."""
        if r is None or not 0 <= r < len(self.tags):
            return
        d = self.data[str(self.tags[r])]
        d["role"] = role or self._role(r)
        if d["role"] == "floating":
            d["density"] = self.density.value()
        if d["role"] == "moving":
            d.update(motion=self.motion.currentData(), velocity=_vec(self.vel.text()), rpm=self.rpm.value(),
                     axis_point=_vec(self.ap.text()), axis_dir=_vec(self.ad.text()), amplitude=self.amp.value(),
                     frequency=self.freq.value(), direction=_vec(self.dirn.text()))

    def _select(self, r):
        if self.cur is not None and self.cur != r:
            try:
                self._store(self.cur)
            except ValueError:
                pass                      # (shown again on OK, with the reason)
        if r is None or not 0 <= r < len(self.tags):
            return
        self.cur = r
        d = self.data[str(self.tags[r])]
        d["role"] = self._role(r)
        self.what.setText(f"<b>{self.table.item(r, 0).text()}</b>: {ROLES[d['role']]}")
        self.density.setValue(float(d.get("density", 500.0)))
        self.motion.setCurrentIndex(max(self.motion.findData(d.get("motion", "translate")), 0))
        f = lambda v: ", ".join(f"{float(x):g}" for x in v)        # noqa: E731
        self.vel.setText(f(d.get("velocity", [0, 0, 0])))
        self.rpm.setValue(float(d.get("rpm", 0.0)))
        self.ap.setText(f(d.get("axis_point", [0, 0, 0])))
        self.ad.setText(f(d.get("axis_dir", [0, 0, 1])))
        self.amp.setValue(float(d.get("amplitude", 10.0)))
        self.freq.setValue(float(d.get("frequency", 1.0)))
        self.dirn.setText(f(d.get("direction", [1, 0, 0])))
        self._enable()

    def _enable(self):
        role = self._role(self.cur) if self.cur is not None else "wall"
        m = self.motion.currentData()
        self.density.setEnabled(role == "floating")
        self.motion.setEnabled(role == "moving")
        for w, on in ((self.vel, m == "translate"), (self.rpm, m == "rotate"), (self.ap, m == "rotate"),
                      (self.ad, m == "rotate"), (self.amp, m == "oscillate"), (self.freq, m == "oscillate"),
                      (self.dirn, m == "oscillate")):
            w.setEnabled(role == "moving" and on)

    def apply(self):
        self._store(self.cur)
        st = copy.deepcopy(self.ws.study)
        st.bodies = {k: dict(v) for k, v in self.data.items()}
        bad = [i for i in study_issues(st, self.ws.tess) if i.startswith("Body")]
        if bad:
            raise ValueError(bad[0])
        self.ws.study.bodies = st.bodies


class SettingsPanel(Panel):
    def __init__(self, ws):
        super().__init__("Settings", "settings", ws)
        self.ws = ws
        st = ws.study
        g = self.group("Particles and time")
        self.dp = dspin(st.dp, 0.1, 1000.0, 3, "mm")
        g.addRow("Particle spacing", self.dp)
        self.t_end = dspin(st.t_end, 0.001, 1000.0, 3, "s")
        g.addRow("End time", self.t_end)
        self.out = dspin(st.out_dt, 0.0001, 100.0, 4, "s")
        g.addRow("Time between frames", self.out)
        self.gpu = QCheckBox("DualSPHysics on the graphics card (NVIDIA, CUDA) when there is one")
        self.gpu.setChecked(bool(st.gpu))
        g.addRow(self.gpu)
        self.est = QLabel("")
        self.est.setWordWrap(True)
        g.addRow(self.est)
        self.dp.valueChanged.connect(lambda _v: self._estimate())
        self._estimate()

    def _estimate(self):
        from ..modules.sph3d.model import particles_estimate
        st = copy.deepcopy(self.ws.study)
        st.dp = self.dp.value()
        try:
            n = particles_estimate(st, self.ws.tess)
            self.est.setText(f"<span style='color:#555'>About {n:,.0f} particles. Half the spacing gives about 8 times "
                             f"as many, and twice the time steps.<br>{WAVES} Run the study with two spacings: what "
                             f"changes between them is not exact yet.</span>")
        except Exception:  # noqa: BLE001
            self.est.setText("")

    def apply(self):
        st = self.ws.study
        if self.out.value() > self.t_end.value():
            raise ValueError("The time between frames must not be longer than the end time.")
        st.dp, st.t_end, st.out_dt, st.gpu = self.dp.value(), self.t_end.value(), self.out.value(), self.gpu.isChecked()


# ------------------------------------------------------------------------------------------------- new study
EXAMPLES = {"floating": "Example: a flat box floating in a tank (160 x 160 x 80 mm, 500 kg/m³)",
            "dambreak": "Example: dam break against an obstacle"}


def tank_parts(L=400.0, W=400.0, H=400.0, t=50.0):
    return [{"kind": "box", "p0": [-t, -t, -t], "size": [L + 2 * t, W + 2 * t, t], "name": "Floor"},
            {"kind": "box", "p0": [-t, -t, 0], "size": [t, W + 2 * t, H], "name": "Wall x0"},
            {"kind": "box", "p0": [L, -t, 0], "size": [t, W + 2 * t, H], "name": "Wall x1"},
            {"kind": "box", "p0": [0, -t, 0], "size": [L, t, H], "name": "Wall y0"},
            {"kind": "box", "p0": [0, W, 0], "size": [L, t, H], "name": "Wall y1"}]


def example(k, st):
    if k == "floating":
        # (until 2026-12-25 a cube of 100 mm: at half the density of water it does not float with a face up at all - its
        # metacentric height is -8.3 mm, the smallest push turns it over; this box has +33 mm)
        parts = tank_parts() + [{"kind": "box", "p0": [0, 0, 0], "size": [400, 400, 200], "name": "Water"},
                                {"kind": "box", "p0": [120, 120, 180], "size": [160, 160, 80], "name": "Box"}]
        st.dp, st.t_end = 10.0, 3.0
    else:
        parts = tank_parts(L=800.0, W=400.0) + [
            {"kind": "box", "p0": [0, 0, 0], "size": [250, 400, 300], "name": "Water"},
            {"kind": "box", "p0": [520, 140, 0], "size": [80, 120, 120], "name": "Obstacle"}]
        st.dp, st.t_end = 10.0, 1.5
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": False, "dims": {"parts": parts}}
    return geo, st


def default_roles(st, tess):
    """Roles from the body names where the study has none yet: water / fluid -> the water, 'float' or a name starting
    with 'box' -> floating, everything else a fixed wall (the user sets the rest in Bodies)."""
    from ..modules.structural.vibroacoustic import is_fluid_name
    for b, n in zip(tess.bodies, tess.body_names):
        if str(b) in st.bodies:
            continue
        low = n.lower()
        role = "fluid" if is_fluid_name(n) else "floating" if ("float" in low or low.startswith("box")) else "wall"
        st.bodies[str(b)] = {"role": role, "density": 500.0}


class NewSph3dDialog(QDialog):
    def __init__(self, parent):
        super().__init__(parent)
        self.setWindowTitle("New " + KIND_LABEL + " Study")
        lay = QFormLayout(self)
        self.name = QLineEdit("Free surface 1")
        lay.addRow("Name", self.name)
        self.src = QComboBox()
        self.src.addItem("CAD file (STEP / IGES / BREP / STL): every body gets a role", "file")
        for k, v in EXAMPLES.items():
            self.src.addItem(v, k)
        lay.addRow("Model", self.src)
        row = QHBoxLayout()
        self.path = QLineEdit()
        b = QPushButton("Browse...")
        b.clicked.connect(self._browse)
        row.addWidget(self.path, 1)
        row.addWidget(b)
        w = QWidget()
        w.setLayout(row)
        lay.addRow("File", w)
        self.unit = UnitBox()                       # asked for only when the file does not state its unit
        self.unit.add_to(lay)
        self.unit.follow(self.path)
        note = QLabel("<span style='color:#555'>Shows where water and floating bodies go. It gives <b>no pressures and "
                      "no forces</b> on walls or bodies.<br>Model the water at the start as a body of its own (it may "
                      "overlap the solids: they are taken out of it). The liquid is water, 1000 kg/m³. Gravity acts "
                      "along -z. Solids must be at least 4 particle spacings thick.</span>")
        note.setWordWrap(True)
        lay.addRow(note)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self._ok)
        bb.rejected.connect(self.reject)
        lay.addRow(bb)
        self.study = self.geometry = None

    def _browse(self):
        p, _ = QFileDialog.getOpenFileName(self, "Model", os.path.expanduser("~"),
                                           "CAD (*.step *.stp *.iges *.igs *.brep *.stl)")
        if p:
            self.path.setText(p)
            self.src.setCurrentIndex(0)

    def _ok(self):
        if self.path.text().strip() and self.src.currentData() != "file":
            self.src.setCurrentIndex(0)
        k = self.src.currentData()
        st = Sph3dStudy(name=self.name.text().strip() or "Free surface")
        if k == "file":
            cad = chosen_file(self, self.path, self.unit)
            if cad is None:
                return
            self.geometry = {"kind": "file", "path": cad, "dims": {}, "scale_to_mm": self.unit.scale(), "source": cad}
        else:
            self.geometry, st = example(k, st)
        self.study = st
        self.accept()


# ------------------------------------------------------------------------------------------------- workspace
class Sph3dWorkspace(QMainWindow):
    def __init__(self, study: Sph3dStudy, geometry: dict, workdir: str):
        super().__init__()
        self.study, self.geometry, self.workdir = study, geometry, workdir
        self.tess = None
        self.geo_error = None
        self.results, self.verdict, self.notes, self.reasons, self._judged = [], None, [], [], None
        self.panel = self.results_panel = None
        self._guard = self._dlg = None
        self.run_status = None
        self.bridge = _Bridge()
        self.bridge.tess.connect(self._tess_done)
        self.bridge.done.connect(self._run_done)
        self.bridge.gpu.connect(self._gpu_known)
        if dsph.gpu_known() is None:      # which processor / graphics card: asked off the window's thread
            threading.Thread(target=lambda: (dsph.has_gpu(), self.bridge.gpu.emit()), daemon=True).start()
        self.viewer = Viewer(self)
        self.tree = QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.setIconSize(QSize(20, 20))
        self.tree.itemDoubleClicked.connect(self._edit_item)
        self.tree.setContextMenuPolicy(Qt.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(self._tree_menu)
        self.left = QStackedWidget()
        self.left.addWidget(self.tree)
        sp = QSplitter()
        sp.addWidget(self.left)
        sp.addWidget(self.viewer.make_pane())
        sp.setSizes([400, 1100])
        self.setCentralWidget(sp)
        tb = QToolBar()
        tb.setIconSize(QSize(32, 32))
        tb.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
        tb.setMovable(False)
        self.addToolBar(tb)
        for text, ic, slot in (("Bodies", "body", lambda: self._open_panel(BodiesPanel)),
                               ("Settings", "settings", lambda: self._open_panel(SettingsPanel)),
                               ("Run", "run", self.run), ("Results", "results", self.show_results)):
            a = QAction(icon(ic), text, self)
            a.triggered.connect(slot)
            tb.addAction(a)
        os.makedirs(workdir, exist_ok=True)
        self._tree()
        threading.Thread(target=self._load_geo, daemon=True).start()

    def mesh_for_picking(self):
        return self.tess

    def _gpu_known(self):
        """The graphics-card probe has answered: the tree names the device. A bound method, so the connection goes
        with the window, and the tree is checked - review 2026-12-24: a lambda ran on the deleted tree of a tab closed
        during the probe (RuntimeError)."""
        from shiboken6 import isValid
        if isValid(self) and getattr(self, "tree", None) is not None and isValid(self.tree):
            self._tree()

    # ---- tree
    def _tree(self):
        t = self.tree
        t.clear()
        st = self.study
        root = QTreeWidgetItem(t, [f"{st.name} ({KIND_LABEL})"])
        root.setIcon(0, icon("velocity"))
        root.setData(0, Qt.UserRole, "study")
        f = QFont()
        f.setBold(True)
        root.setFont(0, f)
        names = dict(zip(self.tess.bodies, self.tess.body_names)) if self.tess is not None else {}
        bi = QTreeWidgetItem(root, ["Bodies"])
        bi.setIcon(0, icon("body"))
        bi.setData(0, Qt.UserRole, "bodies")
        for b, n in names.items():
            r = st.role(b)
            extra = f", {r.density:g} kg/m³" if r.role == "floating" else (f", {MOTIONS[r.motion].lower()}"
                                                                         if r.role == "moving" else "")
            it = QTreeWidgetItem(bi, [f"{n}: {ROLES[r.role].split(' (')[0]}{extra}"])
            it.setData(0, Qt.UserRole, "bodies")
        show_remarks(bi, self.tess)
        it = QTreeWidgetItem(root, [f"Settings: particles {st.dp:g} mm apart, {st.t_end:g} s, a frame every "
                                    f"{st.out_dt:g} s, " + ("graphics card" if st.gpu else "processor")])
        it.setIcon(0, icon("settings"))
        it.setData(0, Qt.UserRole, "settings")
        eng = engines_available()
        it = QTreeWidgetItem(root, ["Engines: " + (" + ".join(lab for _k, lab in eng) or "none installed")])
        it.setIcon(0, icon("settings"))
        it.setData(0, Qt.UserRole, "engines")
        words = {"verified": " - VERIFIED", "disagree": " - NOT VERIFIED (see the reasons)", "single": " - one engine",
                 "partial": " - partly checked (see the reasons)", "error": " - failed"}
        lab = words.get(self.verdict[0], "") if self.verdict else \
            {"running": " (running...)", "stopped": " - stopped", "failed": " - run failed"}.get(self.run_status,
                                                                                                " (not run)")
        it = QTreeWidgetItem(root, ["Results" + lab])
        it.setIcon(0, icon("results"))
        it.setData(0, Qt.UserRole, "results")
        t.expandAll()

    def tree_menu_for(self, item):
        k = item.data(0, Qt.UserRole) if item is not None else None
        if k not in ("study", "bodies", "settings", "engines", "results"):
            return None
        m = QMenu(self)
        if k in ("study", "bodies"):
            m.addAction(icon("body"), "Edit Bodies...", lambda: self._open_panel(BodiesPanel))
        if k in ("study", "settings"):
            m.addAction(icon("settings"), "Edit Settings...", lambda: self._open_panel(SettingsPanel))
        m.addAction(icon("run"), "Run" if not self.results else "Run Again", self.run)
        if self.results:
            m.addAction(icon("results"), "Show Results", self.show_results)
        return m

    def _tree_menu(self, pos):
        m = self.tree_menu_for(self.tree.itemAt(pos))
        if m is not None:
            m.exec(self.tree.viewport().mapToGlobal(pos))

    def _edit_item(self, item, _c=0):
        k = item.data(0, Qt.UserRole)
        if k == "bodies":
            self._open_panel(BodiesPanel)
        elif k == "settings":
            self._open_panel(SettingsPanel)
        elif k == "results":
            self.show_results()

    # ---- panels
    def _open_panel(self, cls):
        if self.tess is None:            # (the Bodies panel lists the model's bodies: an error while it loaded)
            self.statusBar().showMessage(self.geo_error or "The model is still loading.", 8000)
            return
        self.show_panel(cls(self))

    def show_panel(self, p):
        if self.tess is None or self.is_running():
            if not getattr(self, "_quiet", False):
                QMessageBox.information(self, "SolverStudio", "The study is running - stop the run (or wait for it to "
                                        "finish) before changing it." if self.is_running() else
                                        (f"The geometry could not be loaded:\n{self.geo_error}" if self.geo_error else
                                         "The geometry is still loading - try again in a moment."))
            p.deleteLater()
            return
        self.close_results()
        self.close_panel()
        self.panel = p
        self.left.addWidget(p)
        self.left.setCurrentWidget(p)
        p.done.connect(self._panel_done)

    def close_panel(self):
        if self.panel is not None:
            self.left.removeWidget(self.panel)
            self.panel.deleteLater()
            self.panel = None
        self.left.setCurrentWidget(self.tree)

    def _panel_done(self, ok):
        self.close_panel()
        if ok:
            self.results, self.verdict, self.run_status = [], None, None
        self._tree()
        self.redraw()

    # ---- geometry
    def _load_geo(self):
        self.geo_error = None
        try:
            self.bridge.tess.emit(geom.load(self.geometry, os.path.join(self.workdir, "geometry")), "")
        except Exception as e:  # noqa: BLE001
            self.bridge.tess.emit(None, str(e))

    def _tess_done(self, t, err):
        self.geo_error = None if t is not None else crash.plain(err or "unknown error")
        if t is None:
            if not getattr(self, "_quiet", False):
                QMessageBox.warning(self, "SolverStudio", f"Could not load the geometry:\n{self.geo_error}")
            return
        self.tess = t
        default_roles(self.study, t)
        self._tree()
        self.redraw(reset=True)

    def redraw(self, reset=False):
        if self.tess is None or self.results_panel is not None:
            return
        t = self.tess
        self.viewer.show_surface(t.nodes, t.tris, t.tri_face, reset=reset, face_body=getattr(t, "face_body", None))
        self.viewer.surface_actor.GetProperty().SetOpacity(0.4)
        self.viewer.render()

    def issues(self):
        if self.tess is None:
            return [f"the geometry could not be loaded: {self.geo_error}" if self.geo_error else
                    "the geometry is still loading"]
        out = study_issues(self.study, self.tess)
        if not engines_available():
            out.append("No SPH engine is installed (DualSPHysics comes with the program; reinstall SolverStudio).")
        return out

    # ---- run
    def run(self):
        if self.is_running():
            if not getattr(self, "_quiet", False):
                QMessageBox.information(self, "SolverStudio", "The study is already running.")
            return
        if self.panel is not None:
            try:
                if self.panel.apply() is not False:
                    self._panel_done(True)
            except ValueError as e:
                if not getattr(self, "_quiet", False):
                    QMessageBox.warning(self, "Check input", str(e))
                    return
                self.close_panel()
        iss = self.issues()
        if iss:
            if getattr(self, "_quiet", False):
                self.bridge.done.emit(None, "; ".join(iss))
            else:
                QMessageBox.warning(self, "SolverStudio", "Fix these before running:\n\n- " + "\n- ".join(iss))
            return
        self.close_results()
        self.results, self.verdict = [], None
        eng = engines_available()
        dlg = QDialog(self)
        dlg.setWindowTitle(f"Running {self.study.name}")
        dlg.resize(760, 420)
        v = QVBoxLayout(dlg)
        v.addWidget(QLabel(f"Engines: {' + '.join(lab for _k, lab in eng)}"))
        bar = QProgressBar()
        bar.setRange(0, 0)
        v.addWidget(bar)
        log_view = QPlainTextEdit()
        log_view.setReadOnly(True)
        v.addWidget(log_view, 1)
        row = QHBoxLayout()
        row.addStretch(1)
        stop_button(row, lambda: self._guard)
        v.addLayout(row)
        self._dlg = dlg
        dlg.finished.connect(dlg.deleteLater)
        dlg.finished.connect(lambda *_a, d=dlg: setattr(self, "_dlg", None) if self._dlg is d else None)
        g = self._guard = RunGuard(self, self.study.name, "sph3d")
        g.line.connect(log_view.appendPlainText)
        g.ended.connect(self._guard_ended)
        self.run_status = "running"
        self._tree()
        st, tess, wd = copy.deepcopy(self.study), self.tess, self.workdir

        def work(log):
            res = []
            for key, lab in eng:
                log(f"Solving with {lab}...")
                with runctl.stage(lab):
                    try:
                        r = (dsph.run if key == "dsph" else splish.run)(st, tess, os.path.join(wd, key), log=log)
                    except Exception as e:  # noqa: BLE001 - runctl.Stopped (a BaseException) goes through
                        log(f"  {lab} did not finish: {e}")
                        res.append(dict(engine=lab, error=str(e)))
                        continue
                log(f"  {lab}: {r['n_fluid']:,} water particles, {len(r['t'])} frames, {r['seconds']:.0f} s on "
                    f"{r['device']}")
                res.append(r)
            if not any("error" not in r for r in res):
                raise RuntimeError("; ".join(r["error"] for r in res))
            log("Checking the results against each other and against the answers that are known...")
            # (here, not in the window's thread: a few seconds for a fine model)
            self._judged = (res, compare.verdict(st, tess, [r for r in res if "error" not in r]))
            return res
        g.start(work)
        if not getattr(self, "_quiet", False):
            dlg.show()

    def is_running(self):
        return self._guard is not None and self._guard.running

    def stop_run(self, reason="Stopped by the user"):
        if self._guard is not None:
            self._guard.stop(reason)

    def _guard_ended(self, payload, status, msg):
        self._guard = None
        self.run_status = status
        self.bridge.done.emit(payload if status == "done" else None, msg or "unknown error")

    def _run_done(self, res, err):
        if self._dlg is not None:
            self._dlg.close()
            self._dlg = None
        if res is None:
            if self.run_status != "stopped":
                self.run_status = "failed"
                crash.run_failed(self, self.study.name, err, quiet=getattr(self, "_quiet", False))
            self._tree()
            return
        self.results = [r for r in res if "error" not in r]
        failed = [r for r in res if "error" in r]
        done, judged = self._judged or (None, None)
        self._judged = None
        status, rows, notes = judged if done is res else compare.verdict(self.study, self.tess, self.results)
        self.reasons = notes                       # why it is not VERIFIED, in plain words (in the banner)
        self.notes = ([f"{r['engine']}: {r['note']}" for r in self.results if r.get("note")] +
                      [f"{r['engine']} did not finish: {r['error']}" for r in failed])
        # (status, engine names, rows (label, values, spread, tolerance)): the shape Run All reads (as DEM's)
        self.verdict = (status, [r["engine"] for r in self.results], rows)
        self.run_status = "done"
        self._tree()
        self.show_results()

    def show_results(self):
        if not self.results:
            if not getattr(self, "_quiet", False):
                QMessageBox.information(self, "SolverStudio", "Run the study first.")
            return
        self.close_panel()
        if self.results_panel is None:
            self.results_panel = Sph3dResultsPanel(self)
            self.left.addWidget(self.results_panel)
        self.left.setCurrentWidget(self.results_panel)

    def close_results(self):
        if self.results_panel is not None:
            self.results_panel.timer.stop()
            self.left.removeWidget(self.results_panel)
            self.results_panel.deleteLater()
            self.results_panel = None
            self.left.setCurrentWidget(self.tree)
            self.redraw()


# ------------------------------------------------------------------------------------------------- results
# What the results can and cannot tell, under every verdict.
LIMITS = ["Checked: where water and bodies are at the end of the run (mean of the last 20 %). Not checked: the way "
          "there - how high a wave or a splash was, how fast a body moved.",
          "This study gives no pressures and no forces on walls or bodies.",
          WAVES]


class Sph3dResultsPanel(QWidget):
    def __init__(self, ws: Sph3dWorkspace):
        super().__init__()
        from impactstudio.gui.media import play_button
        self.ws = ws
        lay = QVBoxLayout(self)
        status, names, rows = ws.verdict
        both = " and ".join(n.split(" (")[0] for n in names)
        missed = [r for r in rows if r.exact is not None and not r.ok]
        txt = {"verified": f"VERIFIED: {both} agree with each other at the end of the run, and each of them with the "
                           "answers that are known without a simulation.",
               "partial": f"PARTLY CHECKED: {both} agree at the end of the run, but something could not be checked.",
               "disagree": "NOT VERIFIED: " + ("a result misses an answer that is known without a simulation" if missed
                                               else "the engines disagree") +
                           " (red in the table). Do not use these numbers.",
               "single": "NOT CROSS-CHECKED: only one engine gave a result.",
               "error": "The run failed on every engine."}[status]
        col = {"verified": "#1e7d32", "partial": "#b26a00", "disagree": "#c62828", "single": "#b26a00",
               "error": "#c62828"}[status]
        self.ban = QLabel(f"<b>{txt}</b>" + "".join(f"<br>{x}" for x in ws.reasons))
        self.ban.setWordWrap(True)
        self.ban.setStyleSheet(f"color:white;background:{col};padding:8px;border-radius:4px;")
        lay.addWidget(self.ban)
        from . import evidence
        self.evidence = evidence.add(lay, "sph3d", ws.study)
        self.about = QLabel("<br>".join("&bull; " + x for x in ws.notes + LIMITS))
        self.about.setWordWrap(True)
        self.about.setStyleSheet("color:#455a64;background:#eceff1;padding:6px;border-radius:4px;")
        lay.addWidget(self.about)
        tbl = self.table = QTableWidget(len(rows), 3 + len(names))
        tbl.setHorizontalHeaderLabels(["Output"] + [n.split(" (")[0] for n in names] + ["Known answer",
                                                                                        "Off by / allowed"])
        num = lambda v: "-" if v is None else f"{v:.4g}" if abs(v) >= 5e-3 else f"{v:.1g}" if v else "0"   # noqa: E731
        for i, row in enumerate(rows):
            k, vals, sp, tol = row
            cells = [k] + [num(v) for v in vals] + ["" if row.exact is None else num(row.exact)] + [
                "" if sp is None else num(sp) + ("" if tol is None else f" / {num(tol)}")]
            for j, c in enumerate(cells):
                it = QTableWidgetItem(c)
                it.setToolTip(c)
                if not row.ok:
                    it.setForeground(QColor("#c62828"))
                    f = it.font()
                    f.setBold(True)
                    it.setFont(f)
                tbl.setItem(i, j, it)
        tbl.setWordWrap(True)
        tbl.resizeColumnsToContents()
        tbl.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        tbl.resizeRowsToContents()
        tbl.verticalHeader().setVisible(False)
        tbl.setEditTriggers(QTableWidget.NoEditTriggers)
        lay.addWidget(tbl, 1)
        f = QFormLayout()
        self.engine = QComboBox()
        for r in ws.results:
            self.engine.addItem(f"{r['engine']} ({r['device']})")
        f.addRow("Engine", self.engine)
        row = QHBoxLayout()
        self.play = QToolButton()
        play_button(self.play)
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setRange(0, max(len(ws.results[0]["t"]) - 1, 0))
        self.slider.setValue(self.slider.maximum())
        row.addWidget(self.play)
        row.addWidget(self.slider, 1)
        w = QWidget()
        w.setLayout(row)
        f.addRow("Time", w)
        self.tlab = QLabel()
        f.addRow("", self.tlab)
        lay.addLayout(f)
        b = QHBoxLayout()
        bv = QPushButton(icon("run"), "Export Video...")
        bv.setToolTip("Save the water and the bodies over time as an .mp4 video (or .gif)")
        bv.clicked.connect(lambda: self.export_video())
        bi = QPushButton(icon("save"), "Save Image...")
        bi.clicked.connect(lambda: self.save_image())
        close = QPushButton(icon("ok"), "Close results")
        close.clicked.connect(ws.close_results)
        for x in (bv, bi, close):
            b.addWidget(x)
        lay.addLayout(b)
        self.timer = QTimer(self)
        self.timer.setInterval(60)
        self.timer.timeout.connect(self._tick)
        self.play.toggled.connect(self._play)
        self.engine.currentIndexChanged.connect(self._engine_changed)
        self.slider.valueChanged.connect(lambda _v: self.redraw())
        self.redraw(reset=True)

    def _play(self, on):
        if on and self.slider.value() >= self.slider.maximum():
            self.slider.setValue(0)
        if on:
            self.timer.start()
        else:
            self.timer.stop()

    def _engine_changed(self, _i):
        r = self.ws.results[self.engine.currentIndex()]
        self.slider.blockSignals(True)
        self.slider.setRange(0, max(len(r["t"]) - 1, 0))
        self.slider.setValue(min(self.slider.value(), self.slider.maximum()))
        self.slider.blockSignals(False)
        self.redraw()

    def _tick(self):
        if self.slider.value() >= self.slider.maximum():
            self.play.setChecked(False)
            return
        self.slider.setValue(self.slider.value() + 1)

    def _mesh(self, b, R=None, tr=None):
        import pyvista as pv
        t = self.ws.tess
        fb = np.asarray(t.face_body)
        faces = [int(f) for f, bb in fb if int(bb) == int(b)]
        tri = np.asarray(t.tris)[np.isin(np.asarray(t.tri_face), faces)][:, :3]
        P = np.asarray(t.nodes, float)
        X = P if R is None else P @ np.asarray(R).T + np.asarray(tr)
        return pv.PolyData(X, np.hstack([np.full((len(tri), 1), 3), tri]).ravel())

    def redraw(self, reset=False):
        import pyvista as pv
        ws = self.ws
        r = ws.results[self.engine.currentIndex()]
        k = min(self.slider.value(), len(r["t"]) - 1)
        v = ws.viewer
        t = ws.tess
        v.clear()
        for b in t.bodies:
            role = ws.study.role(b).role
            if role == "wall":
                v.add_mesh(self._mesh(b), color="#b0bec5", opacity=0.25, name=f"wall_{b}")
            elif role in ("moving", "floating"):
                R, tr = (r.get("poses") or {}).get(b, (None, None))
                m = self._mesh(b) if R is None else self._mesh(b, R[k], tr[k])
                v.add_mesh(m, color="#ff8f00", name=f"body_{b}")
        F = np.asarray(r["fluid"][k], float) * 1e3
        if len(F):
            cloud = pv.PolyData(F)
            cloud["Height [mm]"] = F[:, 2]
            v.add_mesh(cloud, scalars="Height [mm]", cmap="Blues_r", point_size=4, render_points_as_spheres=False,
                       name="water", show_scalar_bar=True)
        if reset:
            v.reset_camera()
        v.render()
        self.tlab.setText(f"t = {r['t'][k]:.3f} s of {r['t'][-1]:.3f} s ({len(F):,} water particles)")

    def export_video(self, path=None):
        from impactstudio.gui.media import export_video_dialog
        self.play.setChecked(False)
        was = self.slider.value()
        base = os.path.join(self.ws.workdir, "".join(c if c.isalnum() or c in " -_" else "_"
                                                     for c in self.ws.study.name) + ".mp4")
        return export_video_dialog(self, self.ws.viewer, self.slider.maximum() + 1, self.slider.setValue,
                                   lambda: self.slider.setValue(was), base, path=path,
                                   quiet=getattr(self.ws, "_quiet", False) or path is not None)

    def save_image(self, path=None):
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, "Save image", os.path.join(self.ws.workdir, "image.png"),
                                                  "PNG (*.png)")
            if not path:
                return None
        import imageio
        imageio.imwrite(path, np.asarray(self.ws.viewer.screenshot(return_img=True))[:, :, :3])
        return path
