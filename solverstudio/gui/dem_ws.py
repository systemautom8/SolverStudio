"""Granular (DEM) workspace: container + outlets + particles, run on two independent DEM engines from identical
initial particles, outcomes cross-checked, animated results. Engines (modules/dem/run_dem.engines()): LAMMPS + Kratos DEM
from the Windows solver pack (no WSL needed), else LIGGGHTS + Yade in WSL."""
from __future__ import annotations

import os
import threading

import numpy as np
from PySide6.QtCore import Qt, Signal, QObject, QSize, QTimer
from PySide6.QtGui import QAction, QFont
from PySide6.QtWidgets import QApplication  # noqa: E402,F811
from PySide6.QtWidgets import (
    QMainWindow, QToolBar, QTreeWidget, QTreeWidgetItem, QSplitter, QStackedWidget, QMessageBox, QDialog,
    QVBoxLayout, QHBoxLayout, QLabel, QComboBox, QDialogButtonBox, QFormLayout, QLineEdit, QPushButton,
    QFileDialog, QWidget, QTableWidget, QTableWidgetItem, QSlider, QProgressBar, QPlainTextEdit,
    QAbstractItemView, QSpinBox, QToolButton, QStyle, QMenu,
)

from impactstudio.gui.icons import icon
from impactstudio.gui.panels import DirectionPicker, Panel, dspin
from impactstudio.gui.viewer import Viewer
from ..core import mesher, wsl, runctl
from ..modules.dem import model as dm, run_dem
from . import crash
from .cad_unit import UnitBox, chosen_file, show_remarks
from .runguard import RunGuard, stop_button

ENGINES = run_dem.NATIVE_ENGINES + run_dem.WSL_ENGINES


def engines_available():
    """The engines a run uses: LAMMPS + Kratos DEM (Windows solver pack), else LIGGGHTS + Yade (WSL)."""
    return run_dem.engines()


NO_ENGINE = ("No DEM engine is installed. The Windows solver pack brings LAMMPS and Kratos DEM (no WSL needed); "
             "with WSL, the solver pack's Linux distro brings LIGGGHTS and Yade.")
GEO_LOADING = "The geometry is still loading - try again when the model is shown."     # (review 2026-12-24)


class _Bridge(QObject):
    tess = Signal(object, str)
    line = Signal(str)
    done = Signal(object, str)


class ParticlesPanel(Panel):
    def __init__(self, ws):
        super().__init__("Particles", "body", ws)
        st = ws.study
        f = self.group("Material")
        self.mat = QComboBox()
        for k in dm.MATERIALS:
            self.mat.addItem(k)
        self.mat.addItem("Custom")
        self.mat.setCurrentText(st.material if st.material in dm.MATERIALS else "Custom")
        f.addRow(self.mat)
        self.rho = dspin(st.density, 1, 30000, 1, "kg/m³", 10)
        self.E = dspin(st.young / 1e9, 1e-4, 1e4, 4, "GPa", 1)
        self.nu = dspin(st.poisson, 0, 0.49, 3, "", 0.01)
        self.e = dspin(st.restitution, 0.05, 1.0, 3, "", 0.05)
        self.mu = dspin(st.friction, 0, 2, 3, "", 0.05)
        for lab, w in (("Density", self.rho), ("Young's modulus", self.E), ("Poisson's ratio", self.nu),
                       ("Restitution", self.e), ("Friction", self.mu)):
            f.addRow(lab, w)
        self.about = QLabel()                    # where a preset's numbers come from (2026-12-25: they had no source)
        self.about.setWordWrap(True)
        self.about.setStyleSheet("color:#555;")
        f.addRow(self.about)
        self._about(self.mat.currentText())
        wg = self.group("Walls (the container)")
        self.ew = dspin(st.e_wall(), 0.05, 1.0, 3, "", 0.05)
        self.muw = dspin(st.mu_wall(), 0, 2, 3, "", 0.05)
        wg.addRow("Restitution against the walls", self.ew)
        wg.addRow("Friction against the walls", self.muw)
        g = self.group("Particles")
        self.count = QSpinBox()
        self.count.setRange(1, 200000)
        self.count.setValue(st.count)
        self.d = dspin(st.diameter_mm, 0.01, 1000, 3, "mm", 0.5)
        self.spread = dspin(st.size_spread * 100, 0, 50, 1, "%", 5)
        self.spread.setToolTip("Every diameter between the smallest and the largest is equally likely")
        g.addRow("Number", self.count)
        g.addRow("Diameter", self.d)
        g.addRow("Size spread (±)", self.spread)
        gr = self.group("Gravity")
        self.gdir = DirectionPicker(-st.up())
        self.g = dspin(float(np.linalg.norm(st.gravity)), 0, 1000, 3, "m/s²", 0.1)
        gr.addRow("Direction", self.gdir)
        gr.addRow("Acceleration", self.g)
        up = QLabel("<span style='color:#555'>The particles fall this way. SOLIDWORKS parts are usually drawn with Y up: "
                    "choose -Y for them.</span>")
        up.setWordWrap(True)
        gr.addRow(up)
        s = self.group("Simulation")
        self.t = dspin(st.end_time, 0.001, 1e4, 3, "s", 0.1)
        self.soft = dspin(st.soften_to / 1e6, 0, 1e6, 1, "MPa", 10)
        self.soft.setSpecialValueText("Real modulus (slow)")
        self.frames = QSpinBox()
        self.frames.setRange(5, 2000)
        self.frames.setValue(st.frames)
        s.addRow("Simulated time", self.t)
        s.addRow("Contact stiffness limit", self.soft)
        self.used = QLabel()
        self.used.setWordWrap(True)
        self.engines = run_dem.engines()         # (asked once: a slow WSL must not hold up every keystroke)
        s.addRow(self.used)
        for w in (self.E, self.soft, self.nu, self.rho, self.count, self.d, self.spread, self.t):
            w.valueChanged.connect(self._used)
        self._used()
        s.addRow("Animation frames", self.frames)
        lab = QLabel("<span style='color:#555'>The particles start loosely spread in the upper part of the container "
                     "and fall. "
                     "Openings are open from the start. The particles are made softer than the real material so that "
                     "the run "
                     "is fast; the results warn you when that is too soft for the bed. They are smooth spheres without "
                     "rolling resistance: heaps come out flatter than real sand or grain.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        self.mat.currentTextChanged.connect(self._preset)

    def _about(self, name):
        t = dm.ABOUT.get(name, "")
        if t:
            t += " The walls start with the same values: set those of your container."
        self.about.setText(t)
        self.about.setVisible(bool(t))

    def _used(self, *_):
        """Say which stiffness the run uses (validation inventory 2026-12-25: every preset's own value was above the
        limit, so it had no effect, and nothing said so) and how long it will take (the real modulus can need days)."""
        E, lim = self.E.value() * 1000.0, self.soft.value()
        st = dm.DemStudy(count=self.count.value(), diameter_mm=self.d.value(), size_spread=self.spread.value() / 100,
                         density=self.rho.value(), young=E * 1e6, poisson=self.nu.value(), soften_to=lim * 1e6,
                         end_time=self.t.value())
        steps, secs = run_dem.estimate(st, self.engines)
        self.used.setText("<span style='color:#555'>" + (
            f"The run uses {lim:g} MPa, not the material's {E:g} MPa." if 0 < lim < E else
            "The run uses the material's own Young's modulus.") + f" That is {steps:,} time steps"
            + (": about " + ", ".join(f"{_duration(s)} for {e}" for e, s in secs.items()) if secs else "") + ".</span>")

    def _preset(self, name):
        self._about(name)
        if name in dm.MATERIALS:
            rho, E, nu, e, mu = dm.MATERIALS[name]
            self.rho.setValue(rho)
            self.E.setValue(E / 1e9)
            self.nu.setValue(nu)
            self.e.setValue(e)
            self.mu.setValue(mu)
            self.ew.setValue(e)          # walls start as the particle material; set the container's own values
            self.muw.setValue(mu)

    def apply(self):
        st = self.main.study
        g = np.asarray(self.gdir.get(), float)
        n = float(np.linalg.norm(g))
        if n < 1e-12 and self.g.value() > 0:
            raise ValueError("Gravity direction is zero.")
        st.gravity = [float(x) + 0.0 for x in g / (n or 1.0) * self.g.value()]
        st.material = self.mat.currentText()
        st.density, st.young, st.poisson = self.rho.value(), self.E.value() * 1e9, self.nu.value()
        st.restitution, st.friction = self.e.value(), self.mu.value()
        st.wall_restitution, st.wall_friction = self.ew.value(), self.muw.value()
        st.count, st.diameter_mm, st.size_spread = self.count.value(), self.d.value(), self.spread.value() / 100
        st.end_time, st.soften_to, st.frames = self.t.value(), self.soft.value() * 1e6, self.frames.value()


def _duration(s):
    """12 s, 5 min, 3 h, 2 days - a rough time in words."""
    for unit, n in (("days", 86400.0), ("h", 3600.0), ("min", 60.0)):
        if s >= 1.5 * n:
            return f"{s / n:.0f} {unit}"
    return f"{max(s, 1):.0f} s"


class OutletPanel(Panel):
    wants_faces = True

    def __init__(self, ws):
        super().__init__("Outlets (open faces)", "velocity", ws)
        self.add_faces(ws.study.outlets, "Faces left open - particles leave through them")
        lab = QLabel("<span style='color:#555'>They are open from the start: the first particles fall straight out "
                     "while the others still settle. Make an opening at least 6 particle diameters wide, or it can "
                     "block.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def apply(self):
        self.main.study.outlets = list(self.faces.faces)


class NewDemDialog(QDialog):
    def __init__(self, parent):
        super().__init__(parent)
        self.setWindowTitle("New Granular (DEM) Study")
        lay = QFormLayout(self)
        self.name = QLineEdit("Granular 1")
        lay.addRow("Name", self.name)
        self.src = QComboBox()
        for k, v in (("box", "Box (container space)"), ("cylinder", "Cylinder (container space)"),
                     ("file", "CAD file - the solid is the space the particles fill")):
            self.src.addItem(v, k)
        lay.addRow("Container", self.src)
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
        self.dims = QLineEdit("40, 40, 80")
        lay.addRow("Dimensions (mm)", self.dims)
        lay.addRow(QLabel("<span style='color:#555'>Box: X, Y, Z. Cylinder: radius, height.</span>"))
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self._ok)
        bb.rejected.connect(self.reject)
        lay.addRow(bb)
        self.study = None

    def _browse(self):
        p, _ = QFileDialog.getOpenFileName(self, "Container", os.path.expanduser("~"), "CAD (*.step *.stp *.iges *.igs *.brep *.stl);;STEP (*.step *.stp);;IGES (*.iges *.igs);;BREP (*.brep);;STL (*.stl)")
        if p:
            self.path.setText(p)
            self.src.setCurrentIndex(2)

    def _ok(self):
        if self.path.text().strip() and self.src.currentData() != "file":
            self.src.setCurrentIndex(2)       # a typed / pasted file path means the file (found 2026-12-13: ignored)
        k = self.src.currentData()
        try:
            vals = [float(x) for x in self.dims.text().split(",") if x.strip()]
        except ValueError:
            vals = []
        if k == "file":
            cad = chosen_file(self, self.path, self.unit)
            if cad is None:
                return
            # fuse: solids that touch are one space for the particles (core/mesher.py)
            geo = {"kind": "file", "path": cad, "dims": {}, "scale_to_mm": self.unit.scale(),
                   "source": self.path.text(), "fuse": True}
        else:
            need = ("x", "y", "z") if k == "box" else ("r", "h")
            from ..core import dims
            bad = dims.problem(k, vals)       # (a 1e308 mm box was accepted, and the mesher never ended: 2026-12-23)
            if bad:
                QMessageBox.warning(self, "New study", bad)
                return
            geo = {"kind": k, "path": "", "dims": dict(zip(need, vals)), "scale_to_mm": 1.0}
        rho, E, nu, e, mu = dm.MATERIALS["Glass beads"]
        self.study = dm.DemStudy(name=self.name.text().strip() or "Granular", geometry=geo, density=rho, young=E,
                                 poisson=nu, restitution=e, friction=mu)
        self.accept()


class DemWorkspace(QMainWindow):
    def __init__(self, study: dm.DemStudy, workdir: str):
        super().__init__()
        self.study, self.workdir = study, workdir
        self.tess = None
        self.results = []
        self.verdict = None
        self.failed = []                         # [(engine, why)] of the last run's engines that did not finish
        self.panel = None
        self.results_panel = None
        self._guard = None                       # the run going on (RunGuard), None when idle
        self._dlg = None
        self.run_status = None                   # None (not run) | running | done | failed | stopped
        self.bridge = _Bridge()
        self.bridge.tess.connect(self._tess_done)
        self.bridge.done.connect(self._run_done)
        self.viewer = Viewer(self)
        self.viewer.sig.face_clicked.connect(self._face)
        self.tree = QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.setIconSize(QSize(20, 20))
        self.tree.itemDoubleClicked.connect(self._edit_item)
        # right-click on an item: what can be done with it (user 2026-12-13: "the feature tree cannot be
        # manipulated via right clicks" - the other workspaces had menus, this one did not)
        self.tree.setContextMenuPolicy(Qt.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(self._tree_menu)
        self.left = QStackedWidget()
        self.left.addWidget(self.tree)
        sp = QSplitter()
        sp.addWidget(self.left)
        sp.addWidget(self.viewer.make_pane())
        sp.setSizes([380, 1100])
        self.setCentralWidget(sp)
        tb = QToolBar()
        tb.setIconSize(QSize(32, 32))
        tb.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
        tb.setMovable(False)
        self.addToolBar(tb)
        for text, ic, slot in (("Particles", "body", lambda: self.show_panel(ParticlesPanel(self))),
                               ("Outlets", "velocity", lambda: self.show_panel(OutletPanel(self))),
                               ("Run", "run", self.run), ("Results", "results", self.show_results)):
            a = QAction(icon(ic), text, self)
            a.triggered.connect(slot)
            tb.addAction(a)
        tb.addSeparator()
        tb.addAction(self.viewer.section_action(self))
        os.makedirs(workdir, exist_ok=True)
        self._tree()
        threading.Thread(target=self._load_geo, daemon=True).start()

    def mesh_for_picking(self):
        return self.tess

    def _tree(self):
        t = self.tree
        t.clear()
        st = self.study
        root = QTreeWidgetItem(t, [f"{st.name} (Granular - DEM)"])
        root.setIcon(0, icon("body"))
        root.setData(0, Qt.UserRole, "study")
        f = QFont()
        f.setBold(True)
        root.setFont(0, f)
        it = QTreeWidgetItem(root, [f"Particles: {st.count} x {st.diameter_mm:g} mm {st.material}; walls: friction "
                                    f"{st.mu_wall():g}, restitution {st.e_wall():g}"])
        it.setIcon(0, icon("body"))
        it.setData(0, Qt.UserRole, "particles")
        show_remarks(root, self.tess)
        gv = np.asarray(st.gravity, float)
        gn, k = float(np.linalg.norm(gv)), int(np.argmax(np.abs(gv)))
        along = (("+" if gv[k] > 0 else "-") + "XYZ"[k] if gn and abs(gv[k]) > 0.999999 * gn else
                 "(" + ", ".join(f"{x:.3g}" for x in gv / (gn or 1)) + ")")
        it = QTreeWidgetItem(root, [f"Gravity: {gn:g} m/s² along {along}" if gn else "Gravity: none"])
        it.setIcon(0, icon("load"))
        it.setData(0, Qt.UserRole, "gravity")
        it = QTreeWidgetItem(root, [f"Outlets: {len(st.outlets)} open face(s)"])
        it.setIcon(0, icon("velocity"))
        it.setData(0, Qt.UserRole, "outlets")
        it = QTreeWidgetItem(root, [f"Engines: {run_dem.engines_text()}"])
        it.setIcon(0, icon("settings"))
        it.setData(0, Qt.UserRole, "engines")
        lab = {"verified": " - VERIFIED", "disagree": " - UNVERIFIED (engines disagree)",
               "single": " - single engine", "failed": " - single engine (the other did not finish)"}.get(
            self.verdict[0], "") if self.verdict else \
            {"running": " (running...)", "stopped": " - stopped", "failed": " - run failed"}.get(self.run_status,
                                                                                                " (not run)")
        it = QTreeWidgetItem(root, ["Results" + lab])
        it.setIcon(0, icon("results"))
        it.setData(0, Qt.UserRole, "results")
        t.expandAll()

    def tree_menu_for(self, item):
        """The right-click menu of a tree item (None: no actions)."""
        k = item.data(0, Qt.UserRole) if item is not None else None
        m = QMenu(self)
        if k == "study":
            m.addAction(icon("run"), "Run", self.run)
            m.addAction(icon("body"), "Edit Particles...", lambda: self.show_panel(ParticlesPanel(self)))
            m.addAction(icon("velocity"), "Edit Outlets...", lambda: self.show_panel(OutletPanel(self)))
            if self.results:
                m.addAction(icon("results"), "Show Results", self.show_results)
        elif k in ("particles", "gravity"):
            m.addAction(icon("body"), "Edit Definition...", lambda: self.show_panel(ParticlesPanel(self)))
        elif k == "outlets":
            m.addAction(icon("velocity"), "Edit Definition...", lambda: self.show_panel(OutletPanel(self)))
            if self.study.outlets:
                m.addAction(icon("cancel"), "Delete All Outlets", self.clear_outlets)
        elif k == "engines":
            m.addAction(icon("run"), "Run on Both Engines", self.run)
        elif k == "results":
            if self.results:
                m.addAction(icon("results"), "Show Results", self.show_results)
            m.addAction(icon("run"), "Run" if not self.results else "Run Again", self.run)
        else:
            return None
        return m

    def _tree_menu(self, pos):
        m = self.tree_menu_for(self.tree.itemAt(pos))
        if m is not None:
            m.exec(self.tree.viewport().mapToGlobal(pos))

    def clear_outlets(self):
        if self.is_running():
            return
        self.study.outlets = []
        self.close_results()
        self.results, self.verdict = [], None             # (a changed set-up: the old results no longer apply)
        self.run_status = None
        self._tree()
        self.redraw()

    def _edit_item(self, item, _c=0):
        k = item.data(0, Qt.UserRole)
        if k in ("particles", "gravity"):
            self.show_panel(ParticlesPanel(self))
        elif k == "outlets":
            self.show_panel(OutletPanel(self))
        elif k == "results":
            self.show_results()

    def _geo_wait(self):
        """Say why the study cannot be changed or run yet: the geometry is loading, or its load failed (review
        2026-12-24: Run and the panels did nothing, without a word)."""
        err = getattr(self, "geo_error", None)
        self.statusBar().showMessage(f"Could not load the geometry: {err}" if err else GEO_LOADING, 15000)

    def show_panel(self, p):
        if self.tess is None or self.is_running():
            if self.is_running() and not getattr(self, "_quiet", False):
                QMessageBox.information(self, "SolverStudio", "The study is running - stop the run (or wait for it "
                                                              "to finish) before changing it.")
            elif self.tess is None:
                self._geo_wait()
            p.deleteLater()
            return
        self.close_results()
        self.close_panel()
        self.panel = p
        self.left.addWidget(p)
        self.left.setCurrentWidget(p)
        self.viewer.selectable = p.wants_faces
        # close_panel() above cleared the highlight the new panel's add_faces() had set: show its faces again (review
        # 2026-12-24: the existing outlets were not highlighted when the Outlets panel opened)
        if p.faces is not None:
            self.viewer.set_selection(p.faces.faces)
        p.done.connect(self._panel_done)

    def close_panel(self):
        if self.panel is not None:
            self.left.removeWidget(self.panel)
            self.panel.deleteLater()
            self.panel = None
        self.left.setCurrentWidget(self.tree)
        self.viewer.selectable = False
        self.viewer.set_selection([])

    def _panel_done(self, ok):
        self.close_panel()
        if ok:
            self.results, self.verdict = [], None
            self.run_status = None
        self._tree()
        self.redraw()

    def _face(self, f, ctrl):
        if self.panel is not None and self.panel.faces is not None:
            self.panel.faces.toggle(f)

    def _load_geo(self):
        self.geo_error = None                 # (a new load: the last one's error no longer applies)
        try:
            self.bridge.tess.emit(mesher.run_mesher(self.study.geometry, "tess", 1.0, 0.3,
                                                    os.path.join(self.workdir, "geometry")), "")
        except Exception as e:  # noqa: BLE001
            self.bridge.tess.emit(None, str(e))

    def _tess_done(self, t, err):
        self.geo_error = None if t is not None else crash.plain(err or "unknown error")   # (Run All reports it)
        if t is None:
            if getattr(self, "_quiet", False):            # Run All: no pop-up (the run reports it)
                self.statusBar().showMessage(f"Could not load the geometry: {crash.plain(err)}", 15000)
            else:
                QMessageBox.warning(self, "SolverStudio", f"Could not load the geometry:\n{crash.plain(err)}")
            return
        self.tess = t
        if self.statusBar().currentMessage() == GEO_LOADING:
            self.statusBar().clearMessage()           # (it has loaded: the note of _geo_wait no longer applies)
        self._tree()                                  # (what the import changed stands there)
        self.redraw(reset=True)

    def redraw(self, reset=False):
        if self.tess is None or self.results_panel is not None:
            return
        t = self.tess
        self.viewer.show_surface(t.nodes, t.tris, t.tri_face, reset=reset, face_body=getattr(t, "face_body", None))
        self.viewer.surface_actor.GetProperty().SetOpacity(0.35)
        if self.study.outlets:
            self.viewer.set_selection(self.study.outlets)
        self.viewer.clear_glyphs()
        if float(np.linalg.norm(self.study.gravity)) > 0:       # which way the particles fall
            self.viewer.add_gravity_glyph(t.nodes, self.study.gravity)
        self.viewer.render()

    # ------------------------------------------------------------------ run
    def run(self):
        if self.tess is None:
            self._geo_wait()
            return
        if self.is_running():
            if not getattr(self, "_quiet", False):
                QMessageBox.information(self, "SolverStudio", "The study is already running.")
            return
        engines = engines_available()
        if not engines:
            if getattr(self, "_quiet", False):            # Run All: no pop-up, the queue lists the reason
                # (no run dialog: review 2026-12-24 - an empty QDialog was made here, never shown or freed)
                self.bridge.done.emit(None, NO_ENGINE)
            else:
                QMessageBox.warning(self, "SolverStudio", NO_ENGINE)
            return
        if self.panel is not None and hasattr(self.panel, "apply"):
            # values typed into an open panel are what the user means to run: apply them first (found 2026-12-13:
            # Run closed the panel and ran the previous values)
            try:
                if self.panel.apply() is not False:
                    self._panel_done(True)
            except ValueError as e:
                if not getattr(self, "_quiet", False):
                    QMessageBox.warning(self, "Check input", str(e))
                    return
                self.close_panel()                  # Run All: the stored values run
        self.close_panel()
        self.close_results()
        self.results, self.verdict = [], None
        dlg = QDialog(self)
        dlg.setWindowTitle(f"Running {self.study.name}")
        dlg.resize(720, 380)
        v = QVBoxLayout(dlg)
        v.addWidget(QLabel(f"{self.study.count} particles, {self.study.end_time:g} s, engines: "
                           f"{run_dem.engines_text(engines)}"))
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
        dlg.finished.connect(dlg.deleteLater)     # closed = gone (it held the whole run log; 2026-12-13)
        # ... and forgotten: a dialog closed by the user mid-run must not be touched when the run ends (found
        # 2026-12-13: _run_done raised on the deleted dialog and the results were lost)
        dlg.finished.connect(lambda *_a, d=dlg: setattr(self, "_dlg", None) if self._dlg is d else None)
        g = self._guard = RunGuard(self, self.study.name, "dem")
        g.line.connect(log_view.appendPlainText)
        g.ended.connect(self._guard_ended)
        self.run_status = "running"
        self._tree()
        import copy
        study, tess, wd = copy.deepcopy(self.study), self.tess, self.workdir

        def work(log):
            run_dem.write_inputs(study, tess, wd)
            steps, secs = run_dem.estimate(study, engines)
            log(f"Time step {study.timestep():.3g} s (20 % of the Rayleigh time), {steps:,} steps: roughly "
                + ", ".join(f"{_duration(s)} for {e}" for e, s in secs.items()))
            res, failed = [], []
            for e in engines:
                log(f"Running {e}...")
                with runctl.stage(e):
                    # one engine's failure is reported, the other's finished result stands (review 2026-12-24: it
                    # was lost with the run)
                    try:
                        r = run_dem.run(e, study, wd)
                    except Exception as ex:  # noqa: BLE001 - runctl.Stopped (a BaseException) goes through
                        log(f"  {e} did not finish: {ex}")
                        failed.append((e, str(ex)))
                        continue
                log(f"  {e}: {r.seconds:.0f} s on {r.threads} core{'s' if r.threads > 1 else ''}, "
                    f"{int(r.retained()[-1])} particles remain")
                res.append(r)
            if not res:                       # (run_dem's own messages start with the engine's name)
                raise RuntimeError("; ".join(m if m.startswith(e) else f"{e}: {m}" for e, m in failed))
            return res, failed
        g.start(work)
        dlg.show()

    # ------------------------------------------------------------------ run state (Stop, Run All, closing the tab)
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
        import warnings
        with warnings.catch_warnings():               # nothing connected (no engine: the run never started)
            warnings.simplefilter("ignore", RuntimeWarning)
            try:
                self.bridge.line.disconnect()
            except (RuntimeError, TypeError):
                pass
        if self._dlg is not None:
            self._dlg.close()
            self._dlg = None
        if res is None:
            if self.run_status == "stopped":
                self.statusBar().showMessage(f"{self.study.name}: stopped - {crash.plain(err)}", 15000)
            else:
                self.run_status = "failed"
                crash.run_failed(self, self.study.name, err, quiet=getattr(self, "_quiet", False))
            self._tree()
            return
        res, self.failed = res                        # (the engines that finished, [(engine, why) of the others])
        self.results = res
        status, names, rows = verdict(self.study, res)
        if self.failed and status == "single":
            status = "failed"                           # one engine finished, the other did not (Run All says so)
        self.verdict = (status, names, rows)
        self._tree()
        self.show_results()

    def show_results(self):
        if not self.results:
            if not getattr(self, "_quiet", False):    # (review 2026-12-24: a pop-up in Run All)
                QMessageBox.information(self, "SolverStudio", "Run the study first.")
            return
        self.close_panel()
        if self.results_panel is None:
            self.results_panel = DemResultsPanel(self)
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


def verdict(study, results):
    outs = {r.engine: dm.key_outputs(study, r) for r in results}
    keys = sorted(set().union(*[o.keys() for o in outs.values()]))
    rows, worst_ratio = [], 0.0
    for k in keys:
        vals = [outs[e].get(k) for e in outs]
        v = [x for x in vals if x is not None]
        tol = dm.TOL.get(k)
        spread = None
        if len(v) >= 2:
            ref = max(abs(x) for x in v) or 1.0
            spread = (max(v) - min(v)) / ref
            if tol:
                # (not a number: they disagree. Until 2026-12-25 max(0, nan) kept the 0 and the study was VERIFIED,
                # tests/check_dem.py K7)
                worst_ratio = max(worst_ratio, spread / tol if np.isfinite(v).all() else np.inf)
        elif tol and len(v) == 1 and len(results) >= 2 and k not in dm.MAY_LACK:
            # an outcome one engine reached and the other did not (e.g. half of the outflow discharged): they
            # disagree (found 2026-12-13: the row was skipped)
            worst_ratio = max(worst_ratio, 2.0)
        rows.append((k, vals, spread, tol))
    status = "single" if len(results) < 2 else ("verified" if worst_ratio <= 1 else "disagree")
    return status, list(outs), rows


class DemResultsPanel(QWidget):
    def __init__(self, ws: DemWorkspace):
        super().__init__()
        self.ws = ws
        lay = QVBoxLayout(self)
        status, names, rows = ws.verdict
        pair = run_dem.engines_text([next((k for k in run_dem.FOLDER if n.startswith(k)), n) for n in names])
        txt = {"verified": f"VERIFIED: {len(names)} DEM engines agree on the outcomes (from identical start): {pair}.",
               "disagree": f"UNVERIFIED: the engines ({pair}) disagree on an outcome beyond its tolerance. Do not use "
                           "these numbers until the cause is found.",
               "single": f"NOT CROSS-CHECKED: only one DEM engine is installed ({pair}).",
               # review 2026-12-24: one engine failed, the other's result is shown - say which and why
               "failed": f"NOT CROSS-CHECKED: only {pair} finished; the other engine did not."}[status]
        col = {"verified": "#1e7d32", "disagree": "#c62828", "single": "#b26a00", "failed": "#b26a00"}[status]
        import html
        why = "".join("<br>" + html.escape(crash.plain(m if m.startswith(e) else f"{e} did not finish: {m}", 300))
                      for e, m in getattr(ws, "failed", []))
        ban = QLabel(f"<b>{txt}</b>{why}")
        ban.setWordWrap(True)
        ban.setStyleSheet(f"color:white;background:{col};padding:8px;border-radius:4px;")
        lay.addWidget(ban)
        self.ban = ban
        from . import evidence
        self.evidence = evidence.add(lay, "dem", ws.study)
        self.remarks = QLabel("<br>".join(html.escape(x) for x in dm.remarks(ws.study, ws.results)))
        self.remarks.setWordWrap(True)
        self.remarks.setStyleSheet("color:#555;")
        lay.addWidget(self.remarks)
        tbl = QTableWidget(len(rows), len(names) + 2)
        tbl.setHorizontalHeaderLabels(["Outcome"] + [n.split(" ")[0] for n in names] + ["Difference / tol."])
        for i, (k, vals, spread, tol) in enumerate(rows):
            tbl.setItem(i, 0, QTableWidgetItem(k))
            for j, v in enumerate(vals):
                tbl.setItem(i, j + 1, QTableWidgetItem("-" if v is None else f"{v:.5g}"))
            tbl.setItem(i, len(names) + 1, QTableWidgetItem(
                "" if spread is None else f"{spread * 100:.2g} %" + (f" / {tol * 100:g} %" if tol else " (info)")))
        tbl.resizeColumnsToContents()
        tbl.horizontalHeader().setStretchLastSection(True)
        tbl.verticalHeader().setVisible(False)
        tbl.setEditTriggers(QAbstractItemView.NoEditTriggers)
        lay.addWidget(tbl, 1)
        f = QFormLayout()
        self.engine = QComboBox()
        for r in ws.results:
            self.engine.addItem(r.engine)
        f.addRow("Engine", self.engine)
        row = QHBoxLayout()
        self.play = QToolButton()
        from impactstudio.gui.media import play_button
        play_button(self.play)
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setRange(0, len(ws.results[0].times) - 1)
        self.slider.setValue(self.slider.maximum())
        row.addWidget(self.play)
        row.addWidget(self.slider, 1)
        w = QWidget()
        w.setLayout(row)
        f.addRow("Time", w)
        self.tlab = QLabel()
        f.addRow("", self.tlab)
        lay.addLayout(f)
        b = QPushButton(icon("graph"), "Particles remaining vs time")
        b.clicked.connect(self.graph)
        lay.addWidget(b)
        bv = QPushButton(icon("run"), "Export Video...")
        bv.setToolTip("Save the particles over time as an .mp4 video (or .gif)")
        bv.clicked.connect(lambda: self.export_video())
        lay.addWidget(bv)
        close = QPushButton(icon("ok"), "Close results")
        close.clicked.connect(ws.close_results)
        lay.addWidget(close)
        self.timer = QTimer(self)
        self.timer.setInterval(80)
        self.timer.timeout.connect(self._tick)
        self.play.toggled.connect(lambda on: (self.slider.setValue(0) if on and self.slider.value() == self.slider.maximum() else None,
                                              self.timer.start() if on else self.timer.stop()))
        self.engine.currentIndexChanged.connect(self.redraw)
        self.slider.valueChanged.connect(self.redraw)
        self.redraw(reset=True)

    def export_video(self, path=None):
        from impactstudio.gui.media import export_video_dialog
        self.play.setChecked(False)
        was = self.slider.value()
        base = os.path.join(getattr(self.ws, "workdir", None) or os.path.expanduser("~"),
                            "".join(c if c.isalnum() or c in " -_" else "_" for c in self.ws.study.name) + ".mp4")
        return export_video_dialog(self, self.ws.viewer, self.slider.maximum() + 1, self.slider.setValue,
                                   lambda: self.slider.setValue(was), base, path=path,
                                   quiet=getattr(self.ws, "_quiet", False) or path is not None)

    def _tick(self):
        if self.slider.value() >= self.slider.maximum():
            self.play.setChecked(False)
            return
        self.slider.setValue(self.slider.value() + 1)

    def redraw(self, *_, reset=False):
        import pyvista as pv
        ws = self.ws
        r = ws.results[self.engine.currentIndex()]
        k = min(self.slider.value(), len(r.times) - 1)
        p, v = r.pos[k], r.vel[k]
        alive = ~np.isnan(p[:, 0])               # (all that are still computed are drawn, those falling below too)
        self.tlab.setText(f"t = {r.times[k]:.4f} s   particles inside: {int(r.within()[k].sum())}")
        vw = ws.viewer
        cam = vw.begin_flow() if hasattr(vw, "begin_flow") else None
        if cam is None:
            cam = vw.camera_position
            vw.clear_actors()
            vw.remove_scalar_bar() if vw.scalar_bars else None
        t = ws.tess
        cells = np.hstack([np.full((len(t.tris), 1), 3), t.tris]).ravel()
        vw.add_mesh(pv.PolyData(t.nodes, cells), color="#8d99a6", opacity=0.15, name="container", reset_camera=False)
        pts = pv.PolyData(p[alive] * 1000.0)
        pts["radius"] = r.radii[alive] * 1000.0
        pts["speed"] = np.linalg.norm(v[alive], axis=1)
        if pts.n_points:
            g = pts.glyph(geom=pv.Sphere(radius=1.0, theta_resolution=10, phi_resolution=8), scale="radius",
                          orient=False)
            smax = max(float(np.nanmax(np.linalg.norm(r.vel[np.isfinite(r.vel[:, :, 0])], axis=-1))), 1e-6)
            vw.add_mesh(g, scalars="speed", cmap="jet", clim=(0, smax), name="particles", reset_camera=False,
                        scalar_bar_args=dict(title="Speed [m/s]", vertical=True, position_x=0.86, position_y=0.12,
                                             height=0.76, width=0.07, color="black"))
        if reset:
            vw.view_isometric()
            vw.reset_camera()
        else:
            vw.camera_position = cam
        vw.render()

    def graph(self):
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure
        d = QDialog(self)
        d.setWindowTitle("Particles remaining")
        d.resize(760, 460)
        fig = Figure(tight_layout=True)
        ax = fig.add_subplot(111)
        for r in self.ws.results:
            ax.plot(r.times, r.retained(), label=r.engine)
        ax.set_xlabel("Time [s]")
        ax.set_ylabel("Particles in the container")
        ax.grid(True, alpha=0.3)
        ax.legend()
        v = QVBoxLayout(d)
        v.addWidget(FigureCanvasQTAgg(fig))
        d.exec()
