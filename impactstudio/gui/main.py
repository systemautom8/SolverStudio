"""ImpactStudio main window."""
from __future__ import annotations

import contextlib
import html
import os
import sys
import time

os.environ.setdefault("QT_API", "pyside6")

import numpy as np
from PySide6.QtCore import Qt, QThread, Signal, QObject, QSize, QSettings
from PySide6.QtGui import QAction, QKeySequence, QFont
from PySide6.QtWidgets import (
    QApplication, QMainWindow, QWidget, QVBoxLayout, QHBoxLayout, QTreeWidget, QTreeWidgetItem, QStackedWidget,
    QToolBar, QToolButton, QMenu, QMessageBox, QFileDialog, QDialog, QProgressBar, QPlainTextEdit, QLabel,
    QPushButton, QSplitter, QDockWidget, QTabWidget, QStyle,
)

from .. import __version__, model, mesher, deck, solver, results, materials, walls
from .icons import icon
from .viewer import Viewer
from . import panels
from .results_ui import ResultsPanel, GraphDialog

APP = "ImpactStudio"


def _runctl():
    """SolverStudio's run control (Stop ends only the run's own processes; the hang watchdog), or None when
    ImpactStudio runs on its own."""
    try:
        from solverstudio.core import runctl
        return runctl
    except ImportError:
        return None


def _mesh_and_walls(*args, **kw):
    """mesher.run_mesher; the thin walls of the new mesh are measured here too, in the worker thread (they are kept with
    the mesh, and a large one takes a second or two)."""
    md = mesher.run_mesher(*args, **kw)
    with contextlib.suppress(Exception):                  # (never in the way of a good mesh)
        walls.thinnest(md)
    return md


def _plain(text):
    """An error message without Python traceback lines (SolverStudio's crash.plain when it is there)."""
    try:
        from solverstudio.gui import crash
        return crash.plain(text)
    except ImportError:
        return str(text)


def _alive(*objs):
    """False once a window or dialog has been deleted (its tab was closed while the run was still reporting)."""
    try:
        from shiboken6 import isValid
        return all(o is not None and isValid(o) for o in objs)
    except ImportError:
        return True


_LIVE_WORKERS = set()      # every running Worker, held until it has finished: a window closed meanwhile (an Impact
                           # tab closed while its geometry loads) must not delete a running QThread ("QThread:
                           # Destroyed while thread is still running" ends the program - found 2026-12-13)


class Worker(QThread):
    ok = Signal(object)
    fail = Signal(str)

    def __init__(self, fn, *a, run=None):
        super().__init__()
        self.fn, self.a, self.run_ = fn, a, run

    def run(self):
        rc = _runctl()
        try:
            if rc is not None and self.run_ is not None:
                with rc.active(self.run_):      # its processes belong to the run: Stop ends them
                    self.ok.emit(self.fn(*self.a))
            else:
                self.ok.emit(self.fn(*self.a))
        except Exception as e:  # noqa: BLE001 - surfaced to the user
            self.fail.emit(f"{e}")
        except BaseException as e:              # SolverStudio's run control: the run was stopped
            if type(e).__name__ != "Stopped":
                raise
            self.fail.emit("Stopped by the user")


class JobBridge(QObject):
    line = Signal(str)
    progress = Signal(float, str)
    remaining = Signal(float)
    done = Signal(bool, str)


class RunDialog(QDialog):
    def __init__(self, parent, title):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.setWindowIcon(icon("run"))
        self.resize(760, 460)
        lay = QVBoxLayout(self)
        self.msg = QLabel("Starting...")
        f = QFont()
        f.setPointSize(10)
        self.msg.setFont(f)
        lay.addWidget(self.msg)
        self.bar = QProgressBar()
        self.bar.setRange(0, 1000)
        lay.addWidget(self.bar)
        self.eta = QLabel("")
        lay.addWidget(self.eta)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(4000)
        self.log.setFont(QFont("Consolas", 8))
        self.log.setVisible(False)
        row = QHBoxLayout()
        self.show_log = QPushButton("Show solver output")
        self.show_log.setCheckable(True)
        self.show_log.toggled.connect(self.log.setVisible)
        self.stop = QPushButton(icon("stop"), "Stop")
        self.close_btn = QPushButton("Close")
        self.close_btn.setEnabled(False)
        self.close_btn.clicked.connect(self.accept)
        row.addWidget(self.show_log)
        row.addStretch(1)
        row.addWidget(self.stop)
        row.addWidget(self.close_btn)
        lay.addLayout(row)
        lay.addWidget(self.log, 1)
        self.t0 = time.time()
        self.f = 0.0
        self.remaining = None          # seconds, from the solver's own estimate
        from PySide6.QtCore import QTimer
        self._clock = QTimer(self)
        self._clock.timeout.connect(self._tick)
        self._clock.start(1000)
        self.finished.connect(self._clock.stop)

    @staticmethod
    def _hms(s):
        s = int(s)
        if s >= 86400:
            return f"{s / 86400:.1f} days"
        return f"{s // 3600}:{s % 3600 // 60:02d}:{s % 60:02d}" if s >= 3600 else f"{s // 60}:{s % 60:02d}"

    def _tick(self):
        if not self.stop.isEnabled():
            self._clock.stop()
            return
        el = time.time() - self.t0
        txt = f"Elapsed {self._hms(el)}"
        if self.remaining is not None:
            txt += f", about {self._hms(self.remaining)} remaining"
        elif 0.02 < self.f < 1:
            txt += f", about {self._hms(el / self.f * (1 - self.f))} remaining"
        self.eta.setText(txt)

    def set_progress(self, f, msg):
        self.f = f
        self.bar.setValue(int(f * 1000))
        self.msg.setText(msg)
        self._tick()

    def set_remaining(self, s):
        self.remaining = s


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(APP)
        self.resize(1500, 920)
        self.settings = QSettings("ImpactStudio", "ImpactStudio")
        self.study: model.Study | None = None
        self.project_path: str | None = None
        self.tess: mesher.MeshData | None = None
        self.mesh: mesher.MeshData | None = None
        self.frames: results.Frames | None = None
        self.th: results.TimeHistory | None = None
        self.cross = None                  # second-solver verdict (SolverStudio)
        self.panel: panels.Panel | None = None
        self.results_panel: ResultsPanel | None = None
        self.dirty = False
        self._workers = []
        self._job = None
        self._run = None                   # the run going on (runctl.Run): meshing, the solver, the cross-check
        self.run_status = None             # None | running | done | failed | stopped
        self._probe = None

        self.viewer = Viewer(self)
        self.viewer.sig.face_clicked.connect(self._face_clicked)
        self.viewer.sig.point_clicked.connect(self._probe_clicked)

        self.tree = QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.setIconSize(QSize(20, 20))
        self.tree.setContextMenuPolicy(Qt.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(self._tree_menu)
        self.tree.itemDoubleClicked.connect(self._tree_double)
        self.tree.itemClicked.connect(self._tree_click)

        self.left = QStackedWidget()
        self.left.addWidget(self.tree)
        self.left.setMinimumWidth(330)

        split = QSplitter()
        split.addWidget(self.left)
        split.addWidget(self.viewer.make_pane())
        split.setStretchFactor(1, 1)
        split.setSizes([360, 1140])
        self.setCentralWidget(split)

        self.log_view = QPlainTextEdit()
        self.log_view.setReadOnly(True)
        self.log_view.setFont(QFont("Consolas", 8))
        self.log_view.setMaximumBlockCount(5000)
        dock = QDockWidget("Messages", self)
        dock.setWidget(self.log_view)
        dock.setObjectName("messages")
        self.addDockWidget(Qt.BottomDockWidgetArea, dock)
        dock.hide()
        self.msg_dock = dock

        self._build_actions()
        self._build_menus()
        self._build_commandmanager()
        self.statusBar().showMessage("Start with New Study (Ctrl+N) or open a project.")
        self._check_solver(quiet=True)
        self._rebuild_tree()
        self._welcome()

    # ================================================================== UI scaffolding
    def _act(self, text, icon_name, slot, shortcut=None, tip=None):
        a = QAction(icon(icon_name), text, self)
        a.triggered.connect(slot)
        if shortcut:
            a.setShortcut(QKeySequence(shortcut))
        a.setToolTip(tip or text)
        a.setStatusTip(tip or text)
        return a

    def _build_actions(self):
        self.a_new = self._act("New Study", "new", self.new_study, "Ctrl+N", "Create a new drop, impact or dynamic study")
        self.a_open = self._act("Open...", "open", self.open_project, "Ctrl+O")
        self.a_save = self._act("Save", "save", self.save_project, "Ctrl+S")
        self.a_saveas = self._act("Save As...", "save", lambda: self.save_project(True), "Ctrl+Shift+S")
        self.a_mat = self._act("Apply Material", "material", self.apply_material, None, "Apply a material to bodies")
        self.a_fix = self._act("Fixtures", "fixture", lambda: self.edit_fixture(None), None, "Add a fixture (support)")
        self.a_force = self._act("Force", "load", lambda: self.edit_load(None, "force"))
        self.a_press = self._act("Pressure", "pressure", lambda: self.edit_load(None, "pressure"))
        self.a_vel = self._act("Prescribed Velocity", "velocity", lambda: self.edit_load(None, "velocity"))
        self.a_disp = self._act("Prescribed Displacement", "velocity", lambda: self.edit_load(None, "displacement"))
        self.a_drop = self._act("Drop Test Setup", "drop", self.edit_drop)
        self.a_impact = self._act("Initial Velocity / Floor", "impact", self.edit_impact)
        self.a_contact = self._act("Contact", "contact", self.edit_contact)
        self.a_mesh = self._act("Mesh", "mesh", self.edit_mesh, None, "Create or refine the mesh")
        self.a_run = self._act("Run", "run", self.run_study, "F5", "Run this study (meshes first if needed)")
        self.a_settings = self._act("Solution Settings", "settings", self.edit_run_settings)
        self.a_results = self._act("Results", "results", self.show_results, None, "Show results of the last run")
        self.a_graphs = self._act("Graphs", "graph", self.show_graphs)
        self.a_report = self._act("Report", "report", self.make_report)
        self.a_section = self.viewer.section_action(self)

    def _build_menus(self):
        mb = self.menuBar()
        m = mb.addMenu("&File")
        for a in (self.a_new, self.a_open, self.a_save, self.a_saveas):
            m.addAction(a)
        m.addSeparator()
        ex = m.addMenu("Examples")
        ex.addAction(icon("drop"), "Drop test: aluminium block from 1.5 m", lambda: self.load_example("drop"))
        ex.addAction(icon("impact"), "Impact: steel ball on clamped plate (STEP assembly)",
                     lambda: self.load_example("ball"))
        ex.addAction(icon("dynamic"), "Crush: aluminium cylinder pressed 6 mm", lambda: self.load_example("crush"))
        self.recent_menu = m.addMenu("Recent projects")
        self._fill_recent()
        m.addSeparator()
        m.addAction("Exit", self.close)
        s = mb.addMenu("&Simulation")
        for a in (self.a_mat, self.a_fix, self.a_force, self.a_press, self.a_vel, self.a_disp, self.a_drop,
                  self.a_impact, self.a_contact, self.a_mesh, self.a_settings, self.a_run):
            s.addAction(a)
        r = mb.addMenu("&Results")
        for a in (self.a_results, self.a_graphs, self.a_report):
            r.addAction(a)
        r.addAction("Open results folder", self.open_results_folder)
        v = mb.addMenu("&View")
        v.addAction("Isometric", lambda: (self.viewer.view_isometric(), self.viewer.reset_camera()), "Ctrl+7")
        v.addAction("Front", lambda: self.viewer.view_xz(), "Ctrl+1")
        v.addAction("Top", lambda: self.viewer.view_xy(), "Ctrl+5")
        v.addAction("Right", lambda: self.viewer.view_yz(), "Ctrl+3")
        v.addAction("Zoom to fit", lambda: self.viewer.reset_camera(), "F")
        v.addSeparator()
        v.addAction(self.a_section)
        v.addSeparator()
        v.addAction("Messages", self.msg_dock.show)
        t = mb.addMenu("&Tools")
        t.addAction(icon("measure"), "Measure...", self.measure)
        t.addAction(icon("mass"), "Mass Properties...", self.mass_properties)
        t.addSeparator()
        if solver.bundled_install() is None:
            # (the packaged program always runs its own solver, the tested one: there the choice did nothing, and said
            # "Solver set to" - found 2026-12-25)
            t.addAction(icon("settings"), "Solver location...", self.choose_solver)
        h = mb.addMenu("&Help")
        h.addAction("Getting started", self._welcome_dialog)
        h.addAction("About", self._about)

    def _build_commandmanager(self):
        tb = QToolBar("Simulation")
        tb.setObjectName("cm")
        tb.setIconSize(QSize(34, 34))
        tb.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
        tb.setMovable(False)
        tb.setStyleSheet("QToolBar{background:#f4f6f9;border-bottom:1px solid #c9d1da;spacing:4px;padding:2px;}"
                         "QToolButton{padding:3px 6px;}")
        self.addToolBar(Qt.TopToolBarArea, tb)

        def drop(text, icon_name, acts, default):
            b = QToolButton()
            b.setText(text)
            b.setIcon(icon(icon_name))
            b.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
            b.setPopupMode(QToolButton.MenuButtonPopup)
            menu = QMenu(b)
            for a in acts:
                menu.addAction(a)
            b.setMenu(menu)
            b.clicked.connect(default)
            b.tb_action = tb.addWidget(b)
            return b

        tb.addAction(self.a_new)
        tb.addAction(self.a_open)
        tb.addAction(self.a_save)
        tb.addSeparator()
        tb.addAction(self.a_mat)
        self.b_fix = drop("Fixtures", "fixture", [self.a_fix], lambda: self.edit_fixture(None))
        self.b_loads = drop("External Loads", "load", [self.a_force, self.a_press, self.a_vel, self.a_disp],
                            lambda: self.edit_load(None, "force"))
        drop("Setup", "drop", [self.a_drop, self.a_impact, self.a_contact, self.a_settings], self._edit_setup)
        tb.addAction(self.a_mesh)
        tb.addSeparator()
        b = QToolButton()
        b.setDefaultAction(self.a_run)
        b.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
        b.setIconSize(QSize(40, 40))
        tb.addWidget(b)
        tb.addSeparator()
        tb.addAction(self.a_results)
        tb.addAction(self.a_graphs)
        tb.addAction(self.a_report)
        tb.addSeparator()
        tb.addAction(self.a_section)

    # ================================================================== helpers
    def log(self, text):
        if text:
            self.log_view.appendPlainText(text.rstrip())

    def mesh_for_picking(self):
        return self.mesh if self.mesh is not None else self.tess

    def mass_bodies(self):
        """Every body with its own material, for Mass Properties (see solverstudio.gui.tools)."""
        from solverstudio.gui.tools import body_props
        md = self.mesh_for_picking()
        if md is None or self.study is None:
            return []
        by_tag = {b.tag: b for b in self.study.bodies}
        out = []
        for tag, name, V, c, I, A in body_props(md):
            b = by_tag.get(tag)
            m = b.material if b is not None else {}
            out.append((b.name if b is not None else name, m.get("name", "?"), float(m.get("density", 0.0) or 0.0),
                        V, c, I, A))
        return out

    def measure(self):
        from solverstudio.gui.tools import MeasureDialog
        d = MeasureDialog(self, self.viewer)
        d.show()
        return d

    def mass_properties(self):
        from solverstudio.gui.tools import MassPropertiesDialog
        bodies = self.mass_bodies()
        if not bodies:
            QMessageBox.information(self, APP, "Open a study with geometry first.")
            return None
        d = MassPropertiesDialog(self, bodies)
        d.show()
        return d

    def model_size(self):
        m = self.mesh_for_picking()
        if m is None:
            return 100.0
        return float(np.linalg.norm(m.nodes.max(0) - m.nodes.min(0)))

    def model_volume(self):
        m = self.mesh_for_picking()
        if m is None or len(m.tris) == 0:
            return 1.0
        p = m.nodes[m.tris]
        return float(abs(np.einsum("ij,ij->i", p[:, 0], np.cross(p[:, 1], p[:, 2])).sum()) / 6.0)

    def workdir(self):
        return self.study.work_dir(self.project_path)

    def _busy(self):
        """True (and says so, unless Run All is going) while the study runs: it is not changed under a run."""
        if self.is_running():
            if getattr(self, "_queue_cb", None) is None:
                QMessageBox.information(self, APP, "The study is running - stop the run (or wait for it to finish) "
                                                   "before changing it.")
            return True
        return False

    def _need_study(self):
        if self._busy():
            return False
        if self.study is None:
            QMessageBox.information(self, APP, "Create a study first (New Study).")
            return False
        return True

    def _mark(self, mesh_stale=False, results_stale=True):
        self.dirty = True
        if mesh_stale and self.mesh is not None:
            self.mesh = None
            self.log("Mesh invalidated - it will be recreated before the next run.")
        if results_stale and self.frames is not None:
            self.frames = None
            self.cross = None
            self.th = None
        self._update_title()
        self._rebuild_tree()
        self.redraw()

    def _update_title(self):
        name = os.path.basename(self.project_path) if self.project_path else "(unsaved)"
        st = f" - {self.study.name} [{model.STUDY_TYPES[self.study.type]}]" if self.study else ""
        self.setWindowTitle(f"{APP} - {name}{'*' if self.dirty else ''}{st}")

    # ================================================================== tree
    def _rebuild_tree(self):
        t = self.tree
        t.clear()
        st = self.study
        if st is None:
            it = QTreeWidgetItem(t, ["No study - click New Study"])
            it.setIcon(0, icon("new"))
            it.setData(0, Qt.UserRole, ("new",))
            return
        root = QTreeWidgetItem(t, [f"{st.name} ({model.STUDY_TYPES[st.type]})"])
        root.setIcon(0, icon(st.type))
        root.setData(0, Qt.UserRole, ("study",))
        f = root.font(0)
        f.setBold(True)
        root.setFont(0, f)

        parts = QTreeWidgetItem(root, ["Parts"])
        parts.setIcon(0, icon("body"))
        parts.setData(0, Qt.UserRole, ("parts",))
        for b in st.bodies:
            mname = b.material.get("name", "?")
            it = QTreeWidgetItem(parts, [f"{b.name}  (-{mname}-)" + ("" if b.include else "  [excluded]")])
            it.setIcon(0, icon("body"))
            it.setData(0, Qt.UserRole, ("body", b.tag))
            if not b.include:
                it.setForeground(0, Qt.gray)
        from solverstudio.gui.cad_unit import show_remarks
        show_remarks(parts, self.tess)

        con = QTreeWidgetItem(root, ["Connections"])
        con.setIcon(0, icon("contact"))
        con.setData(0, Qt.UserRole, ("connections",))
        c = QTreeWidgetItem(con, ["Global contact" + (f" (friction {st.run.contact_friction:g})"
                                                       if st.run.self_contact else " (off)")])
        c.setIcon(0, icon("contact"))
        c.setData(0, Qt.UserRole, ("contact",))
        if st.type != "drop" and st.floor.enabled:
            fl = QTreeWidgetItem(con, [f"Rigid floor (friction {st.floor.friction:g})"])
            fl.setIcon(0, icon("floor"))
            fl.setData(0, Qt.UserRole, ("impact",))

        if st.type != "drop" or st.fixtures:
            fx = QTreeWidgetItem(root, ["Fixtures"])
            fx.setIcon(0, icon("fixture"))
            fx.setData(0, Qt.UserRole, ("fixtures",))
            for i, x in enumerate(st.fixtures):
                it = QTreeWidgetItem(fx, [x.name or model.FIXTURE_TYPES[x.kind]])
                it.setIcon(0, icon("fixture"))
                it.setData(0, Qt.UserRole, ("fixture", i))
        if st.type == "dynamic" or st.loads:
            ld = QTreeWidgetItem(root, ["External Loads"])
            ld.setIcon(0, icon("load"))
            ld.setData(0, Qt.UserRole, ("loads",))
            units = {"force": "N", "pressure": "MPa", "velocity": "m/s", "displacement": "mm"}
            for i, x in enumerate(st.loads):
                it = QTreeWidgetItem(ld, [f"{x.name}  ({x.value:g} {units[x.kind]})"])
                it.setIcon(0, icon({"force": "load", "pressure": "pressure"}.get(x.kind, "velocity")))
                it.setData(0, Qt.UserRole, ("load", i))
        if st.type == "drop":
            d = st.drop
            txt = (f"Drop Test Setup ({d.impact_velocity:g} m/s at impact" if d.use_velocity else
                   f"Drop Test Setup ({d.height_mm:g} mm from the "
                   f"{'centroid' if getattr(d, 'height_from', 'lowest') == 'centroid' else 'lowest point'}")
            txt += f"; rigid target, friction {d.friction:g})"
            it = QTreeWidgetItem(root, [txt])
            it.setIcon(0, icon("drop"))
            it.setData(0, Qt.UserRole, ("drop",))
        if st.type == "impact":
            it = QTreeWidgetItem(root, ["Initial Velocity / Floor"])
            it.setIcon(0, icon("impact"))
            it.setData(0, Qt.UserRole, ("impact",))
        m = QTreeWidgetItem(root, ["Mesh" + (f"  ({self.mesh.summary()})" if self.mesh is not None else
                                             "  (not meshed)")])
        m.setIcon(0, icon("mesh"))
        m.setData(0, Qt.UserRole, ("mesh",))
        s = QTreeWidgetItem(root, [f"Result Options ({st.drop.time_after_impact_ms:g} ms after impact, "
                                   f"{st.run.frames} frames)" if st.type == "drop" else "Solution Settings"])
        s.setIcon(0, icon("settings"))
        s.setData(0, Qt.UserRole, ("settings",))
        if self.frames is not None and len(self.frames):
            r = QTreeWidgetItem(root, ["Results"])
            r.setIcon(0, icon("results"))
            r.setData(0, Qt.UserRole, ("results",))
            for k, lab in (("vm", "Stress (von Mises)"), ("peeq", "Plastic strain"), ("disp", "Displacement"),
                           ("vel", "Velocity"), ("acc", "Acceleration at points (unfiltered)")):
                it = QTreeWidgetItem(r, [lab])
                it.setIcon(0, icon("results"))
                it.setData(0, Qt.UserRole, ("plot", k))
            it = QTreeWidgetItem(r, ["Graphs"])
            it.setIcon(0, icon("graph"))
            it.setData(0, Qt.UserRole, ("graphs",))
        elif getattr(self, "run_status", None) in ("running", "stopped", "failed"):
            r = QTreeWidgetItem(root, ["Results" + {"running": " (running...)", "stopped": " - stopped",
                                                    "failed": " - run failed"}[self.run_status]])
            r.setIcon(0, icon("results"))
        t.expandAll()
        self._update_actions()

    def _update_actions(self):
        """Offer only what applies to the study type (as SOLIDWORKS Simulation: a drop test has no fixtures or
        external loads and its target belongs to its set-up; impact and dynamic studies have no drop set-up)."""
        t = self.study.type if self.study is not None else None
        drop = t == "drop"
        for a in (self.a_fix, self.a_force, self.a_press, self.a_vel, self.a_disp):
            a.setVisible(not drop)
        for b in (getattr(self, "b_fix", None), getattr(self, "b_loads", None)):
            if b is not None and getattr(b, "tb_action", None) is not None:
                b.tb_action.setVisible(not drop)
        self.a_impact.setVisible(not drop)
        self.a_drop.setVisible(t in (None, "drop"))
        self.a_settings.setText("Result Options" if drop else "Solution Settings")

    def _tree_click(self, item, _col):
        d = item.data(0, Qt.UserRole) or ()
        mesh = self.mesh_for_picking()
        if mesh is None:
            return
        if d and d[0] == "fixture":
            self.viewer.set_selection(self.study.fixtures[d[1]].faces)
        elif d and d[0] == "load":
            self.viewer.set_selection(self.study.loads[d[1]].faces)
        elif d and d[0] == "body":
            self.viewer.set_selection([f for f, b in mesh.face_body if b == d[1]])
        else:
            self.viewer.set_selection([])

    def _tree_double(self, item, _col):
        d = item.data(0, Qt.UserRole) or ()
        if not d:
            return
        k = d[0]
        acts = {"new": self.new_study, "fixture": lambda: self.edit_fixture(d[1]),
                "load": lambda: self.edit_load(d[1]), "drop": self.edit_drop, "impact": self.edit_impact,
                "contact": self.edit_contact, "mesh": self.edit_mesh, "settings": self.edit_run_settings,
                "body": lambda: self.apply_material([d[1]]), "results": self.show_results,
                "plot": lambda: self.show_results(d[1]), "graphs": self.show_graphs,
                "fixtures": lambda: self.edit_fixture(None), "loads": lambda: self.edit_load(None, "force"),
                "parts": self.apply_material}
        if k in acts:
            acts[k]()

    def _tree_menu(self, pos):
        item = self.tree.itemAt(pos)
        if item is None or self.study is None:
            return
        d = item.data(0, Qt.UserRole) or ()
        m = QMenu(self)
        k = d[0] if d else ""
        if k in ("fixtures",):
            for kind, lab in model.FIXTURE_TYPES.items():
                m.addAction(icon("fixture"), lab, lambda kk=kind: self.edit_fixture(None, kk))
        elif k == "loads":
            m.addAction(self.a_force)
            m.addAction(self.a_press)
            m.addAction(self.a_vel)
            m.addAction(self.a_disp)
        elif k == "fixture":
            m.addAction("Edit Definition...", lambda: self.edit_fixture(d[1]))
            m.addAction(icon("cancel"), "Delete", lambda: self._delete("fixture", d[1]))
        elif k == "load":
            m.addAction("Edit Definition...", lambda: self.edit_load(d[1]))
            m.addAction(icon("cancel"), "Delete", lambda: self._delete("load", d[1]))
        elif k == "body":
            b = next(b for b in self.study.bodies if b.tag == d[1])
            m.addAction(icon("material"), "Apply/Edit Material...", lambda: self.apply_material([d[1]]))
            m.addAction("Include in analysis" if not b.include else "Exclude from analysis",
                        lambda: self._toggle_body(b))
        elif k == "parts":
            m.addAction(icon("material"), "Apply Material to All...", self.apply_material)
        elif k == "mesh":
            m.addAction(icon("mesh"), "Create Mesh...", self.edit_mesh)
            if self.mesh is not None:
                m.addAction("Show Mesh", lambda: self.redraw(edges=True))
        elif k == "study":
            m.addAction(icon("run"), "Run", self.run_study)
            m.addAction("Rename...", self._rename)
            m.addAction("Change type...", self._change_type)
        elif k in ("results", "plot"):
            m.addAction(icon("results"), "Show", self.show_results)
            m.addAction(icon("graph"), "Graphs", self.show_graphs)
            m.addAction(icon("report"), "Report", self.make_report)
        if not m.isEmpty():
            m.exec(self.tree.viewport().mapToGlobal(pos))

    def _delete(self, kind, i):
        if self._busy():
            return
        (self.study.fixtures if kind == "fixture" else self.study.loads).pop(i)
        self._mark()

    def _toggle_body(self, b):
        if self._busy():
            return
        b.include = not b.include
        self._mark()

    def _rename(self):
        from PySide6.QtWidgets import QInputDialog
        if self._busy():
            return
        n, ok = QInputDialog.getText(self, "Rename study", "Name", text=self.study.name)
        if ok and n.strip():
            old = self.workdir()
            self.study.name = n.strip()
            new = self.workdir()
            # the work folder is named after the study: take the mesh and results along (found 2026-12-13: they
            # were left in the old folder - not found after reopening, the report written elsewhere)
            if old != new and os.path.isdir(old) and not os.path.exists(new):
                import shutil
                try:
                    shutil.move(old, new)
                except OSError as e:
                    self.log(f"The results stay in {old}: {e}")
                else:
                    if self.frames is not None:
                        self._load_results(quiet=True)
            self._mark(results_stale=False)

    def _change_type(self):
        if self._busy():
            return
        from PySide6.QtWidgets import QInputDialog
        keys = list(model.STUDY_TYPES)
        lab, ok = QInputDialog.getItem(self, "Study type", "Type", [model.STUDY_TYPES[k] for k in keys],
                                       keys.index(self.study.type), False)
        if ok:
            self.study.type = keys[[model.STUDY_TYPES[k] for k in keys].index(lab)]
            self._mark()

    # ================================================================== panels
    def open_panel(self, p: panels.Panel):
        self.close_panel(False)
        self.panel = p
        self.left.addWidget(p)
        self.left.setCurrentWidget(p)
        self.viewer.selectable = p.wants_faces
        p.done.connect(self._panel_done)
        p.setFocus()
        self.statusBar().showMessage("Select faces in the graphics area" if p.wants_faces else "")

    def _panel_done(self, ok):
        self.close_panel(ok)

    def close_panel(self, ok):
        if self.panel is None:
            return
        p = self.panel
        self.panel = None
        self.viewer.selectable = False
        self.left.setCurrentWidget(self.tree)
        self.left.removeWidget(p)
        p.deleteLater()
        self.viewer.set_selection([])
        if ok:
            stale_mesh = isinstance(p, panels.MeshPanel)
            # (the new mesh arrives later from its worker: until then - or for good after a failed or stopped
            # remesh - there is no mesh, never the old one under the new settings; found 2026-12-13)
            self._mark(mesh_stale=stale_mesh)
        else:
            self.redraw()

    def _face_clicked(self, face, ctrl):
        if self.panel is not None:
            self.panel.on_face(face, ctrl)

    def edit_fixture(self, idx, kind=None):
        if not self._need_study() or not self._need_geometry():
            return
        fx = self.study.fixtures[idx] if idx is not None else None
        p = panels.FixturePanel(self, fx)
        if kind and fx is None:
            p.kind.setCurrentIndex(p.kind.findData(kind))
        self.open_panel(p)

    def edit_load(self, idx, kind="force"):
        if not self._need_study() or not self._need_geometry():
            return
        ld = self.study.loads[idx] if idx is not None else None
        self.open_panel(panels.LoadPanel(self, ld, kind))

    def edit_drop(self):
        if not self._need_study():
            return
        if self.study.type != "drop":
            QMessageBox.information(self, APP, "Drop Test Setup belongs to Drop Test studies. "
                                    "Use Initial Velocity / Floor for this study.")
            return
        self.open_panel(panels.DropPanel(self))

    def edit_impact(self):
        if not self._need_study():
            return
        if self.study.type == "drop":
            self.edit_drop()
            return
        self.open_panel(panels.ImpactPanel(self))

    def _edit_setup(self):
        if self.study is None:
            return self._need_study()
        self.edit_drop() if self.study.type == "drop" else self.edit_impact()

    def edit_contact(self):
        if self._need_study():
            self.open_panel(panels.ContactPanel(self))

    def edit_run_settings(self):
        if self._need_study():
            self.open_panel(panels.RunSettingsPanel(self))

    def edit_mesh(self):
        if self._need_study() and self._need_geometry():
            self.open_panel(panels.MeshPanel(self))

    def _geometry_wait_text(self):
        """Why there is no geometry yet: still loading, or the load failed and why (review 2026-12-24: a failed load
        was answered with "still loading" for good)."""
        err = getattr(self, "geo_error", None)
        if err:
            return (f"The geometry could not be loaded:\n\n{err}\n\nCheck the CAD file, then open the study again "
                    "(or start a new one).")
        return "The geometry is still loading."

    def _need_geometry(self):
        if self.mesh_for_picking() is None:
            QMessageBox.information(self, APP, self._geometry_wait_text())
            return False
        return True

    def apply_material(self, tags=None):
        if not self._need_study():
            return
        if not self.study.bodies:
            QMessageBox.information(self, APP, self._geometry_wait_text())
            return
        dlg = panels.MaterialDialog(self, self.study, tags if isinstance(tags, list) else None)
        if dlg.exec() and dlg.applied:
            self._mark()

    # ================================================================== study lifecycle
    def new_study(self):
        if self._busy() or not self._maybe_save():
            return
        dlg = panels.NewStudyDialog(self)
        if not dlg.exec():
            return
        self.close_panel(False)
        self.study = dlg.result_study()
        self.cross = None
        self.project_path = None
        self.mesh = self.tess = self.frames = self.th = None
        self.dirty = True
        self._update_title()
        self._rebuild_tree()
        self.load_geometry(new=True)

    def load_example(self, kind):
        if self._busy() or not self._maybe_save():
            return
        exdir = os.path.join(os.path.expanduser("~"), "Documents", "ImpactStudio Projects", "Examples")
        os.makedirs(exdir, exist_ok=True)
        self.cross = None
        st = model.Study()
        al = materials.get("Aluminum 6061-T6").to_dict()
        if kind == "drop":
            st.name, st.type = "Example drop", "drop"
            st.geometry = model.Geometry(kind="box", dims={"x": 60, "y": 40, "z": 15})
            st.drop.height_mm, st.drop.time_after_impact_ms = 1500, 1.0
            st.drop.gravity_dir = [0.3, 0.0, -1.0]      # lands on an edge
        elif kind == "ball":
            st.name, st.type = "Example ball impact", "impact"
            step = os.path.join(exdir, "ball_plate.step")
            if not os.path.exists(step):
                code = ("import gmsh,sys;gmsh.initialize(interruptible=False);gmsh.option.setNumber('General.Terminal',0);"
                        "gmsh.model.add('a');gmsh.model.occ.addBox(-40,-40,-3,80,80,3);"
                        "gmsh.model.occ.addSphere(0,0,10.5,10);gmsh.model.occ.synchronize();"
                        "gmsh.write(sys.argv[1]);gmsh.finalize()")
                import subprocess
                subprocess.run([sys.executable, "-c", code, step], check=True,
                               creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            st.geometry = model.Geometry(kind="file", path=step)
            st.run.end_time_ms = 0.4
        else:
            st.name, st.type = "Example crush", "dynamic"
            st.geometry = model.Geometry(kind="cylinder", dims={"r": 10, "h": 30})
            st.run.end_time_ms = 3.0
        self.close_results()
        self.close_panel(False)
        self.study = st
        self.project_path = os.path.join(exdir, st.name.replace(" ", "_") + ".impact")
        self.mesh = self.tess = self.frames = self.th = None

        def setup():
            md = self.tess
            for b in st.bodies:
                b.material = dict(al)
            if kind == "ball":
                zc = {b.tag: md.nodes[np.unique(md.tris[np.isin(md.tri_face, [f for f, bb in md.face_body
                                                                             if bb == b.tag])])][:, 2].mean()
                      for b in st.bodies}
                ball = max(zc, key=zc.get)
                for b in st.bodies:
                    if b.tag == ball:
                        b.name, b.material, b.initial_velocity = "Ball", materials.get(
                            "AISI 4140 Steel, Q&T").to_dict(), [0.0, 0.0, -25.0]
                    else:
                        b.name = "Plate"
                        sides = [md.find_face(p, b.tag) for p in ([40, 0, -1.5], [-40, 0, -1.5],
                                                                  [0, 40, -1.5], [0, -40, -1.5])]
                        st.fixtures = [model.Fixture("fixed", sides, "Clamped edges")]
                st.mesh.size_mm = 2.0
            elif kind == "crush":
                st.fixtures = [model.Fixture("fixed", [md.find_face([0, 0, 0])], "Base")]
                st.loads = [model.Load("velocity", [md.find_face([0, 0, 30])], 2.0, [0, 0, -1], "constant",
                                       0.5, "Press 2 m/s")]
                st.mesh.size_mm = 2.0
            else:
                st.mesh.size_mm = 3.0
            self.dirty = True
            self._update_title()
            self._rebuild_tree()
            self.redraw(reset=True)
            # what the result can be checked against, from the example's own numbers (2026-12-25: none said it)
            know = ""
            if kind == "drop":
                fall = st.drop.height_mm / 1000.0
                know = f"every point starts at {(2.0 * 9.80665 * fall) ** 0.5:.2f} m/s (a fall of {fall:g} m)"
            elif kind == "ball":
                ball = next(b for b in st.bodies if b.name == "Ball")
                kg, v = ball.material["density"] * 4.0 / 3.0 * np.pi * 0.010 ** 3, abs(ball.initial_velocity[2])
                know = f"the kinetic energy starts at {0.5 * kg * v * v:.1f} J (a {kg * 1000:.0f} g ball at {v:g} m/s)"
            else:
                v, end = st.loads[0].value, st.run.end_time_ms
                know = f"the top is {v * end:g} mm lower at the end ({v:g} m/s for {end:g} ms)"
            self.statusBar().showMessage(f"{st.name} loaded - press Run (F5). To check the result: {know}.")
        self.load_geometry(new=True, then=setup)

    def load_geometry(self, new=False, then=None):
        self.geo_error = None                 # (a new load: the last one's error no longer applies)
        st = self.study
        wd = self.workdir()
        self.statusBar().showMessage("Loading geometry...")
        QApplication.setOverrideCursor(Qt.WaitCursor)
        w = Worker(mesher.run_mesher, model.asdict(st.geometry), "tess", 1.0, 0.2, wd, None)

        def ok(md):
            QApplication.restoreOverrideCursor()
            if not _alive(self) or self.study is not st:   # the tab was closed / another study opened meanwhile
                return
            self.tess = md
            if new or not st.bodies:
                mat = materials.get(materials.DEFAULT).to_dict()
                st.bodies = [model.BodySetup(tag=t, name=n, material=dict(mat))
                             for t, n in zip(md.bodies, md.body_names)]
                diag = float(np.linalg.norm(md.nodes.max(0) - md.nodes.min(0)))
                st.mesh.size_mm = float(f"{diag / 30:.2g}")
            mesh_file = os.path.join(wd, "mesh.npz")
            if not new and os.path.exists(mesh_file):
                try:
                    self.mesh = mesher.MeshData(mesh_file)
                except Exception:  # noqa: BLE001
                    self.mesh = None
            if not new:
                self._load_saved_results()
            self._rebuild_tree()
            self.redraw(reset=True)
            self.statusBar().showMessage(" ".join([f"Geometry: {md.summary()}."] + md.notes))
            if then:
                then()

        def fail(msg):
            QApplication.restoreOverrideCursor()
            if not _alive(self) or self.study is not st:
                return
            self.geo_error = _plain(msg)                          # (Run All reports it)
            if getattr(self, "_queue_cb", None) is None:
                QMessageBox.critical(self, APP, f"Could not load the geometry:\n\n{_plain(msg)}")
            self.statusBar().showMessage("Geometry failed to load")

        self._start(w, ok, fail)

    def _start(self, w, ok, fail):
        w.ok.connect(ok)
        w.fail.connect(fail)
        w.finished.connect(lambda: self._workers.remove(w) if w in self._workers else None)
        w.finished.connect(lambda: _LIVE_WORKERS.discard(w))
        self._workers.append(w)
        _LIVE_WORKERS.add(w)
        w.start()

    def _run_dialog(self, title):
        """The progress dialog of a new meshing or run; the last one is deleted (review 2026-12-24: every dialog
        stayed in memory). A new one is only made when nothing runs (_busy), so the old one is done with."""
        old = getattr(self, "_run_dlg", None)
        if old is not None and _alive(old):
            old.deleteLater()
        self._run_dlg = RunDialog(self, title)
        return self._run_dlg

    def create_mesh(self, then=None):
        st = self.study
        if st is None:
            return
        bad = [i for i in self._preflight() if i.startswith("Mesh:")]
        if bad:                                        # e.g. an element size that means millions of elements
            cb = getattr(self, "_queue_cb", None)
            if cb:
                return cb("error", bad[0])
            QMessageBox.warning(self, APP, bad[0])
            return
        wd = self.workdir()
        dlg = self._run_dialog("Meshing")
        dlg.set_progress(0.0, "Meshing with Gmsh...")
        dlg.bar.setRange(0, 0)
        mr, curv = panels.MeshControls.gmsh_args(getattr(st.mesh, "mesher", "blended"), st.mesh.size_mm,
                                                 st.mesh.min_size_ratio * st.mesh.size_mm,
                                                 getattr(st.mesh, "circle", 12), 0.2)
        rc = _runctl()
        prev_status = self.run_status
        run = self._run = rc.Run(f"{st.name}: meshing", "impact") if rc is not None else None
        self.run_status = "running"
        if run is not None:
            dlg.stop.clicked.connect(lambda: run.stop("Stopped by the user"))
        else:
            dlg.stop.setEnabled(False)
        w = Worker(_mesh_and_walls, model.asdict(st.geometry), "mesh", st.mesh.size_mm, mr, wd, None, curv, run=run)

        def ok(md):
            if not _alive(self, dlg):                 # the tab was closed meanwhile
                return
            dlg.accept()
            if run is not None and run.stopped:      # the mesh came in just after Stop
                return fail("Stopped by the user")
            self._end_run(prev_status)                # a mesh alone does not change the results' state
            self.mesh = md
            self.frames = None
            self.dirty = True
            self.log(f"Mesh created: {md.summary()} (element size {st.mesh.size_mm:g} mm)")
            self._rebuild_tree()
            self.redraw(edges=True)
            thin = None
            with contextlib.suppress(Exception):          # (never in the way of a good mesh)
                thin = walls.sentence(md, deck.element_kinds(st) == {True}, bodies=[b.tag for b in st.bodies if b.include],
                                      volume=self.model_volume())
            if thin is not None:
                self.log(thin[1])
            self.statusBar().showMessage(f"Mesh: {md.summary()}" + (
                " - too few elements through the thin walls: see Mesh" if thin is not None and not thin[0] else ""))
            if then:
                then()

        def fail(msg):
            if not _alive(self, dlg):
                return
            dlg.accept()
            stopped = run is not None and run.stopped
            self._end_run("stopped" if stopped else "failed")
            cb = getattr(self, "_queue_cb", None)
            msg = _plain(msg)
            if cb:                                     # Run All: listed in the summary, no pop-up
                return cb("stopped" if stopped else "error",
                          ("meshing stopped" if stopped else "meshing failed: ") +
                          ("" if stopped else msg.strip().splitlines()[-1]))
            if stopped:
                self.statusBar().showMessage("Meshing stopped", 15000)
                return
            QMessageBox.critical(self, APP, f"Meshing failed:\n\n{msg}\n\nTry a larger or smaller element size, "
                                 "or check that the CAD is a closed solid.")

        self._start(w, ok, fail)
        dlg.show()

    # ================================================================== drawing
    def redraw(self, edges=False, reset=False):
        if self.results_panel is not None:
            return
        md = self.mesh_for_picking()
        if md is None:
            return
        self.viewer.show_surface(md.nodes, md.tris, md.tri_face, edges=edges or False, reset=reset,
                                 face_body=getattr(md, "face_body", None))
        self._draw_bcs(md)
        if reset:
            self.viewer.reset_camera()                 # fit the symbols drawn beside the part too
            self.viewer.render()

    def _draw_bcs(self, md):
        st = self.study
        self.viewer.clear_glyphs()
        if st is None:
            return
        for fx in st.fixtures:
            self.viewer.add_fixture_glyph(md, fx.faces)
        for ld in st.loads:
            if not ld.faces:
                continue
            if ld.kind == "pressure":
                t = md.face_tris(ld.faces)
                p = md.nodes
                c = p[t].mean(axis=1)
                n = np.cross(p[t[:, 1]] - p[t[:, 0]], p[t[:, 2]] - p[t[:, 0]])
                n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-30
                if len(getattr(md, "tets", [])):
                    # the volume mesh's boundary triangles are outward (from their tetrahedra): as they are, as
                    # LoadPanel.apply does (review 2026-12-24: a guess from the model's centre turned the arrows on a
                    # tube's bore the wrong way)
                    sgn = np.ones((len(t), 1))
                else:
                    # the preview tessellation is not oriented: away from the centre of each face's own body
                    tf = md.tri_face[np.isin(md.tri_face, list(ld.faces))]
                    sgn = np.ones((len(t), 1))
                    for fc in set(int(x) for x in tf):
                        body = md.body_of_face(fc)
                        bfaces = [f for f, b in md.face_body if b == body]
                        bc = p[np.unique(md.face_tris(bfaces).ravel())].mean(axis=0)
                        r = tf == fc
                        s_ = np.sign(((c[r] - bc) * n[r]).sum(axis=1, keepdims=True))
                        s_[s_ == 0] = 1
                        sgn[r] = s_
                self.viewer.add_pressure_glyph(c, n * sgn)
            else:
                col = "#8a3fc4" if ld.kind == "force" else "#138a8a"
                self.viewer.add_arrow_glyph(md.nodes[md.face_nodes(ld.faces)], ld.direction, col)
        fl = self.floor_plane() if st.type != "drop" else None
        if fl is not None:
            self.viewer.add_floor(*fl)
        if st.type == "drop":
            # only the direction of gravity: an arrow beside the part (the target is drawn in the results)
            self.viewer.add_gravity_glyph(md.nodes, st.drop.gravity_dir)
        if st.type == "impact":
            for b in st.bodies:
                v = np.asarray(b.initial_velocity, float)
                if np.linalg.norm(v) > 0 and b.tag in md.bodies:
                    sel = np.isin(md.tri_face, [f for f, bb in md.face_body if bb == b.tag])
                    pts = md.nodes[np.unique(md.tris[sel])]
                    if len(pts):
                        self.viewer.add_arrow_glyph(np.array([pts.mean(axis=0)]), v, "#e07b16")
        self.viewer.render()

    def floor_plane(self):
        """(point, normal) of the rigid floor, or None."""
        st, md = self.study, self.mesh_for_picking()
        if st is None or md is None:
            return None
        if st.type == "drop":
            g = np.asarray(st.drop.gravity_dir, float)
            g /= np.linalg.norm(g) or 1
            P = md.nodes
            try:                                       # the included bodies only, as the deck (2026-12-13)
                from .. import deck
                tags = deck.active_bodies(st, md)
                faces = [int(f) for f, b in md.face_body if int(b) in tags]
                P = md.nodes[np.unique(md.face_tris(faces).ravel())] if faces else md.nodes
            except Exception:  # noqa: BLE001
                pass
            low = P[np.argmax(P @ g)]
            return low + g * (max(st.drop.gap_mm, 0.0) + 0.01), -g
        if st.floor.enabled:
            return np.asarray(st.floor.point, float), np.asarray(st.floor.normal, float)
        return None

    # ================================================================== run
    def _check_solver(self, quiet=False):
        root = solver.find_install()
        if root is None and not quiet:
            QMessageBox.warning(self, APP, "OpenCourant (OpenRadioss) was not found. Use Tools > Solver location "
                                "to point at the folder that contains 'exec\\starter_win64.exe'.")
        return root

    def choose_solver(self):
        p = QFileDialog.getExistingDirectory(self, "OpenCourant / OpenRadioss folder (contains 'exec')",
                                             solver.find_install() or os.path.expanduser("~"))
        if p:
            if solver.is_install(p):
                cfg = solver.load_config()
                cfg["solver_path"] = p
                solver.save_config(cfg)
                QMessageBox.information(self, APP, f"Solver set to:\n{p}" + (
                    "" if solver.is_tested_build(p) else "\n\nThis is not the build this program was tested with: "
                    "compare its results with a known case before you rely on them."))
            else:
                QMessageBox.warning(self, APP, "That folder does not contain exec\\starter_win64.exe and "
                                    "exec\\engine_win64.exe.")

    def _preflight(self):
        st = self.study
        issues = []
        if not any(b.include for b in st.bodies):
            issues.append("No bodies are included.")
        # only the bodies in the study move (review 2026-12-24: an excluded body's initial velocity passed the check
        # and the run had nothing moving); a load on an excluded body is refused by the deck with its name
        moving = any(b.include and np.linalg.norm(b.initial_velocity) > 0 for b in st.bodies)
        if st.type == "dynamic" and not st.loads and not moving:
            issues.append("A dynamic study needs at least one external load.")
        if st.type == "impact" and not moving and not st.loads:
            issues.append("An impact study needs an initial velocity on at least one body "
                          "(Setup > Initial Velocity / Floor).")
        if st.type == "drop" and st.drop.time_after_impact_ms <= 0:
            issues.append("Solution time after impact must be positive (Result Options).")
        if st.type == "drop" and (st.fixtures or st.loads):
            issues.append("A drop test has no fixtures or external loads - the part falls freely onto the target "
                          "(as in SOLIDWORKS Simulation). Delete them (right-click > Delete), or use an Impact or "
                          "Dynamic study to load or hold the part.")
        if st.mesh.size_mm <= 0:
            issues.append("Mesh: the element size must be above zero.")
        elif self.tess is not None and len(self.tess.tris):
            # a mesh that cannot be built or solved is refused before the mesher is started
            P, T = np.asarray(self.tess.nodes, float), np.asarray(self.tess.tris)
            bb = float(np.prod(np.maximum(P.max(0) - P.min(0), 1e-12)))
            c = P.mean(0)
            vol = abs(float(np.einsum("ij,ij->i", P[T[:, 0]] - c, np.cross(P[T[:, 1]] - c, P[T[:, 2]] - c)).sum()) / 6.0)
            if vol < 1e-3 * bb or vol > bb:
                vol = bb
            n_est = 8.5 * vol / st.mesh.size_mm ** 3
            if n_est > 1_500_000:
                issues.append(f"Mesh: an element size of {st.mesh.size_mm:g} mm means about {n_est:,.0f} elements - "
                              f"more than this program will mesh and solve (1,500,000). Use "
                              f"{(8.5 * vol / 1.5e6) ** (1 / 3) * 1.05:.3g} mm or larger (Mesh).")
        return issues

    def _setup_warnings(self, plan=None):
        """Set-ups that run but rarely give what the user meant. plan: deck.timestep_plan of this run."""
        st = self.study
        w = []
        add = float((plan or {}).get("added_mass_frac", 0.0))
        if (plan or {}).get("mode") == "manual" and add > results.MASS_GOOD:
            # (2026-12-25: a manual time step could double the mass without a question; the limits are results.MASS_*)
            fine = deck.step_for_mass(st, self.mesh, results.MASS_GOOD) * 1e3
            # ("up to": the solver scales nodes, the plan counts elements: 6.0 % added where 10 % was planned)
            w.append(f"The manual minimum time step adds up to {add * 100:.3g} % mass to the parts" +
                     (": the results will probably be wrong" if add > results.MASS_MAX else "") +
                     " (momentum, impulse and forces come out too high). "
                     f"{fine:.3g} µs or less adds no more than 1 % (Solution Settings).")
        held = bool(st.fixtures) or (st.floor.enabled if st.type != "drop" else True)
        if st.loads and not held and st.type != "drop":
            w.append("Nothing holds the part: there are loads but no fixtures and no floor, so the "
                     "loads just push the whole part through space (rigid-body motion, almost no "
                     "stress). To load a part against a support, add a Fixture.")
        return w

    def _run_plan_text(self, plan):
        threads = self.study.run.threads or solver.default_threads(plan["n_elements"])
        est = plan["cycles"] * plan["n_elements"] * 1.0e-6 / max(threads, 1)   # rough, measured ~0.7e-6
        nat = plan["cycles_natural"] * plan["n_elements"] * 1.0e-6 / max(threads, 1)

        def hm(s):
            return f"{s / 3600:.1f} h" if s > 5400 else (f"{s / 60:.0f} min" if s > 90 else f"{s:.0f} s")
        lines = [f"Solver cycles: {plan['cycles']:,}  (time step {plan['dt_run'] * 1e6:.3g} ns)",
                 f"Rough run time: {hm(est)} on {threads} threads"]
        if plan["scaled"]:
            # what the deck applies: automatic scaling or the manual minimum time step (review 2026-12-24: the
            # automatic one was claimed whatever the settings)
            p = plan["worst_point"]
            how = ("Automatic mass scaling" if plan.get("mode") == "auto" else
                   f"Manual minimum time step {plan.get('dt_manual', 0.0) * 1e3:.4g} µs")
            lines.append(f"{how}: {plan['n_scaled']:,} small elements get up to "
                         f"{plan['added_mass_frac'] * 100:.2f} % extra mass in total "
                         f"(without it: {plan['cycles_natural']:,} cycles, about {hm(nat)}). "
                         f"Smallest element near ({p[0]:.2f}, {p[1]:.2f}, {p[2]:.2f}) mm.")
        return "\n".join(lines), est

    # ------------------------------------------------------------------ run state (Stop, Run All, closing the tab)
    def is_running(self):
        return self._run is not None or self._job is not None

    def stop_run(self, reason="Stopped by the user"):
        """Stop the meshing, the solver or the cross-check that follows it: only their own processes."""
        if self._run is not None:
            self._run.stop(reason)
        elif self._job is not None:
            self._job[0].cancel()

    def _end_run(self, status):
        run, self._run = self._run, None
        self.run_status = status
        if run is not None:
            run.end()
        self._rebuild_tree()

    def _watch_hang(self, run, on_hung):
        """Poll the hang watchdog's verdict for this run (it stops the processes; the window says why)."""
        from PySide6.QtCore import QTimer
        t = QTimer(self)
        t.setInterval(1000)

        def poll():
            if run.state == "hung":
                t.stop()
                on_hung()
            elif run.state != "running" or self._run is not run:
                t.stop()
        t.timeout.connect(poll)
        t.start()
        self._hang_timer = t

    def run_study(self):
        if not self._need_study():
            return
        if self.mesh_for_picking() is None:
            return self._need_geometry()
        root = self._check_solver()
        if root is None:
            return
        issues = self._preflight()
        if issues:
            QMessageBox.warning(self, APP, "Fix these before running:\n\n- " + "\n- ".join(issues))
            return
        self.close_panel(False)
        self.close_results()
        if self.mesh is None:
            self.create_mesh(then=self.run_study)
            return
        queue_cb = getattr(self, "_queue_cb", None)   # set by SolverStudio's Run All: no questions, no pop-ups
        wd = self.workdir()
        try:
            starter, engine, t_end = deck.write(self.study, self.mesh, wd)
        except deck.DeckError as e:
            if queue_cb:
                return queue_cb("error", str(e).splitlines()[0])
            QMessageBox.warning(self, APP, str(e))
            return
        plan = None
        try:
            plan = deck.timestep_plan(self.study, self.mesh)
            plan_txt, est = self._run_plan_text(plan)
        except Exception as e:  # noqa: BLE001 - the estimate must never block a run
            plan_txt, est = f"(time-step estimate unavailable: {e})", 0
        try:
            warns = self._setup_warnings(plan)
        except Exception:  # noqa: BLE001 - no plan (see above): the other warnings
            warns = self._setup_warnings()
        if est > 1800:
            warns.append("This run will take a long time:\n" + plan_txt + "\n\nTo shorten it: coarser mesh, "
                         "shorter end time, or a larger manual minimum time step (Solution Settings).")
        if warns and queue_cb:
            self.log("Run All - started without asking, despite:\n" + "\n\n".join(warns))
        elif warns and QMessageBox.question(
                self, APP, "\n\n".join(warns) + "\n\nRun anyway?",
                QMessageBox.Yes | QMessageBox.No, QMessageBox.No) != QMessageBox.Yes:
            return
        if self.project_path:
            self.save_project()
        # the solver deletes the last run's frames as it starts: they leave the window now, with their record (review
        # 2026-12-24: the Results items stayed and read deleted or half-written files; the partial frames of a stopped
        # run must never be shown later with the last run's verdict)
        self.frames = self.th = None
        self.cross = None
        try:
            os.remove(os.path.join(wd, self._SETUP_FILE))
        except OSError:
            pass
        dlg = self._run_dialog(f"Running {self.study.name}")
        dlg.log.appendPlainText(plan_txt)
        self.log(plan_txt)
        bridge = JobBridge()
        bridge.line.connect(dlg.log.appendPlainText)
        bridge.progress.connect(dlg.set_progress)
        bridge.remaining.connect(dlg.set_remaining)
        rc = _runctl()
        run = self._run = rc.Run(self.study.name, "impact") if rc is not None else None
        self.run_status = "running"
        self._rebuild_tree()
        once = {}

        def finished(ok, msg):
            if once or not _alive(self, dlg):          # once; never into a closed tab
                return
            once["done"] = True
            if run is not None and run.state == "hung":
                ok, msg = False, run.reason
            # (ImpactStudio on its own has no run control: the job knows it was stopped - review 2026-12-24, a user's
            # Stop was reported as a failed run)
            stopped = (not ok) and (run.state == "stopped" if run is not None else bool(getattr(job, "_cancel", False)))
            msg = _plain(msg)
            dlg.stop.setEnabled(False)
            dlg.close_btn.setEnabled(True)
            dlg.bar.setValue(1000 if ok else dlg.bar.value())
            dlg.msg.setText(("Solver completed. " if ok else "Stopped. " if stopped else "Solver did not complete. ")
                            + msg.splitlines()[0])
            self.log(msg)
            self._job = None
            if not ok:
                self._end_run("stopped" if stopped else "failed")
            if stopped:
                dlg.reject()
                if queue_cb:
                    queue_cb("stopped", msg.splitlines()[0])
                return
            if ok:
                dlg.accept()
                self.cross = None                  # (the last run's verdict must not be saved with these results)
                self._load_results(quiet=bool(queue_cb))              # Run All: no pop-ups (2026-12-13)
                if self.frames is not None:
                    self._write_setup()
                if self.frames is not None or not queue_cb:
                    self.show_results()
                self._start_crosscheck(wd)
            else:
                dlg.show_log.setChecked(True)
                if queue_cb:
                    dlg.reject()
                    queue_cb("error", msg.splitlines()[0])
                else:
                    QMessageBox.warning(dlg, APP, msg)
        bridge.done.connect(finished)
        job = solver.Job(root, wd, "model", t_end, self.study.run.threads,
                         on_line=bridge.line.emit, on_progress=bridge.progress.emit, on_done=bridge.done.emit,
                         on_remaining=bridge.remaining.emit)
        self._job = (job, bridge)
        dlg.stop.clicked.connect(self.stop_run)
        self.log(f"Run started in {wd}  (end time {t_end:.4g} ms, {self.mesh.summary()})")
        if run is not None:
            with rc.active(run):                       # the solver's processes belong to the run
                job.start()
            self._watch_hang(run, lambda: (bridge.done.emit(False, run.reason) if self._job is not None else
                                           self._set_cross(("failed", [], run.reason))))
        else:
            job.start()
        dlg.show()

    # ------------------------------------------------------------- second solver (SolverStudio rule 1)
    def _set_cross(self, cross, from_thread=False):
        if not _alive(self):                           # the tab was closed meanwhile
            return
        if from_thread and cross[0] != "running" and self._run is None and self.cross is not None \
                and self.cross[0] != "running":
            return            # a late report (the check's thread ending after the watchdog had already stopped it)
        self.cross = cross
        if self.frames is not None and cross and cross[0] != "running":
            self._write_setup()
        if self.results_panel is not None and hasattr(self.results_panel, "set_cross"):
            self.results_panel.set_cross(cross)
        self.log("Cross-check: " + cross[0] + (" - " + cross[2] if cross[2] else ""))
        if cross[0] != "running" and self._run is not None:
            self._end_run("done")                      # the OpenRadioss result stands whatever the check says
        cb = getattr(self, "_queue_cb", None)
        if cb and cross[0] != "running":
            cb(cross[0], str(cross[2] or ""))

    def _start_crosscheck(self, wd):
        try:
            from solverstudio.modules.impact import explicit, crosscheck
        except ImportError:
            return                                     # stand-alone ImpactStudio: no second solver
        import copy
        import threading
        study, mesh = copy.deepcopy(self.study), self.mesh
        try:
            explicit._setup(study, mesh)
        except explicit.Unsupported as e:
            self._set_cross(("unsupported", [], str(e)))
            return
        except Exception as e:  # noqa: BLE001
            self._set_cross(("failed", [], f"{type(e).__name__}: {e}"))
            return
        self._set_cross(("running", [], "independent explicit solver (corotational tet4, J2, fixtures, loads, "
                                        "contact between bodies, erosion) - this takes a few minutes"))
        bridge = getattr(self, "_cross_bridge", None)
        if bridge is None:
            from PySide6.QtCore import QObject, Signal

            class _B(QObject):
                done = Signal(object)
                line = Signal(str)
            bridge = self._cross_bridge = _B()
            bridge.done.connect(lambda c: self._set_cross(c, from_thread=True))
            bridge.line.connect(self.log)

        rc = _runctl()
        run = self._run
        log = rc.logger(bridge.line.emit, run) if rc is not None and run is not None else bridge.line.emit

        def work():
            try:
                # its own stop test each step: Stop ends the check at once (it never starts a process)
                r = explicit.run(study, mesh, log=log, stop=(lambda: run.stopped) if run is not None else None)
                # floor rows, and for fixtures / loads / several bodies / erosion the momentum, energy, displacement,
                # plastic strain and erosion rows (B5, 2026-12-14; erosion is now modelled by the check too)
                status, rows, info = crosscheck.evaluate(r, wd)
                bridge.done.emit((status, rows, info))
            except Exception as e:  # noqa: BLE001
                if run is not None and run.stopped:
                    bridge.done.emit(("stopped", [], "the cross-check was stopped"))
                else:
                    bridge.done.emit(("failed", [], f"{type(e).__name__}: {e}"))
            except BaseException as e:          # SolverStudio's run control: the run was stopped
                if type(e).__name__ != "Stopped":
                    raise
                bridge.done.emit(("stopped", [], "the cross-check was stopped"))
        if rc is not None and run is not None:
            rc.thread(work, run, name="impact cross-check")
        else:
            threading.Thread(target=work, daemon=True).start()

    # ------------------------------------------------------------------ what the results on disk belong to
    _SETUP_FILE = "results_setup.json"

    def _setup_key(self):
        import json as _json
        return _json.dumps(self.study.to_dict(), sort_keys=True, default=str)

    def _write_setup(self):
        """Beside the results: the set-up they were computed for and the cross-check's verdict (found 2026-12-21: a
        project changed, saved and opened again showed the old results as those of the new set-up)."""
        import json as _json
        try:
            p = os.path.join(self.workdir(), self._SETUP_FILE)
            cross = self.cross if self.cross and self.cross[0] != "running" else None
            with open(p + ".part", "w", encoding="utf-8") as fh:
                _json.dump({"setup": self._setup_key(), "cross": cross}, fh, default=float)
            os.replace(p + ".part", p)
        except (OSError, TypeError, ValueError):
            pass

    def _load_saved_results(self):
        """The results of a project just opened: only when they belong to its set-up."""
        import json as _json
        self.cross = None
        try:
            with open(os.path.join(self.workdir(), self._SETUP_FILE), encoding="utf-8") as fh:
                rec = _json.load(fh)
        except (OSError, ValueError):
            rec = None
        if rec is not None and rec.get("setup") != self._setup_key():
            self.frames = self.th = None
            self.log("The results on disk belong to a different set-up of this study: run it again.")
            self._rebuild_tree()
            return
        self._load_results(quiet=True)
        if self.frames is None:
            return
        if rec is None:
            self.log("These results come from an earlier version that did not record their set-up: run the study again "
                     "if it was changed since.")
        elif rec.get("cross"):
            self.cross = tuple(rec["cross"])

    def _load_results(self, quiet=False):
        wd = self.workdir()
        try:
            fr = results.Frames(wd)
            if len(fr) == 0:
                raise FileNotFoundError("no frames")
            self.frames = fr
        except Exception as e:  # noqa: BLE001
            self.frames = None
            if not quiet:
                QMessageBox.warning(self, APP, f"Could not read results: {e}")
        self.th = None
        if self.frames is not None:
            try:
                self.th = results.TimeHistory.find(wd)
            except Exception as e:  # noqa: BLE001
                # the frames stand on their own (review 2026-12-24: an empty or garbled time history threw them away)
                self.log(f"The time history could not be read ({e}): the graphs of energy, floor force and "
                         "body acceleration are not available for this run.")
        self._rebuild_tree()

    # ================================================================== results
    def _scanned(self, then):
        """The frames' value ranges and peaks are read once in a worker thread (every frame file: seconds), then
        `then` runs in the window's thread; True when they are read already (go on now)."""
        fr = self.frames
        if fr is None or getattr(fr, "_stats", None) is not None or not hasattr(fr, "scan"):
            return True
        pending = getattr(self, "_scan_then", None)
        if pending is not None:                         # being read: run `then` as well when it is done
            pending.append(then)
            return False
        self._scan_then = [then]
        self.statusBar().showMessage("Reading the results...")
        w = Worker(fr.scan)

        def ok(_st):
            todo, self._scan_then = self._scan_then, None
            if _alive(self) and self.frames is fr:
                self.statusBar().showMessage("")
                for f in todo:
                    f()

        def fail(msg):
            self._scan_then = None
            if _alive(self):
                if getattr(self, "_queue_cb", None) is not None:           # Run All: no pop-ups
                    self.statusBar().showMessage(f"Could not read the results: {_plain(msg)}", 15000)
                else:
                    QMessageBox.warning(self, APP, f"Could not read the results:\n\n{_plain(msg)}")
        self._start(w, ok, fail)
        return False

    def _no_results_text(self):
        return ("The study is running: its results appear when the solver has finished." if self._job is not None
                else "No results yet - run the study first.")

    def show_results(self, plot=None):
        if self.frames is None or not len(self.frames):
            QMessageBox.information(self, APP, self._no_results_text())
            return
        if not self._scanned(lambda: self.show_results(plot)):
            return
        self.close_panel(False)
        if self.results_panel is None:
            rp = ResultsPanel(self, self.frames)
            rp.closed.connect(self.close_results)
            rp.graphs.connect(self.show_graphs)
            rp.report.connect(self.make_report)
            rp.probe.connect(self._probe_mode)
            self.results_panel = rp
            self.left.addWidget(rp)
            self.left.setCurrentWidget(rp)
            if plot:
                rp.plot.setCurrentIndex(max(rp.plot.findData(plot), 0))
            rp.update_view(reset=True)
        elif plot:
            self.results_panel.plot.setCurrentIndex(max(self.results_panel.plot.findData(plot), 0))

    def close_results(self):
        if self.results_panel is None:
            return
        rp = self.results_panel
        rp.timer.stop()
        self.results_panel = None
        self.viewer.probe_mode = False
        self.left.setCurrentWidget(self.tree)
        self.left.removeWidget(rp)
        rp.deleteLater()
        self.viewer.clear_all()
        self.redraw(reset=True)

    def _probe_mode(self, on):
        self.viewer.probe_mode = on
        self.statusBar().showMessage("Probe: click on the model" if on else "")

    def _probe_clicked(self, xyz):
        rp = self.results_panel
        if rp is None:
            return
        k = rp.plot.currentData()
        lab, unit, src, *_ = results.PLOTS[k]
        i = rp.slider.value()
        g = self.frames.mesh(i)
        if g.n_cells == 0:                             # every element eroded by this frame (review 2026-12-24)
            return
        s = float(getattr(self.viewer, "deform_scale", 1.0))
        if s != 1.0 and "Displacement" in g.point_data:
            # the click lies on the shape as drawn (deformation scaled): search that shape, not the true-scale one
            # (found 2026-12-13: Automatic / x10 deformation probed another element)
            g = g.copy()
            g.points = np.asarray(g.points) + (s - 1.0) * np.asarray(g.point_data["Displacement"])
        if src == "cell":
            cid = g.find_closest_cell(xyz)
            ref = g.cell_data["ELEMENT_ID"][cid] if "ELEMENT_ID" in g.cell_data else None
        else:
            pid = g.find_closest_point(xyz)
            ref = g.point_data["NODE_ID"][pid] if "NODE_ID" in g.point_data else None
        ts, vs = [], []
        for j in range(len(self.frames)):
            gj = self.frames.mesh(j)
            v, _ = self.frames.values(j, k)
            if v is None:
                continue
            key = "ELEMENT_ID" if src == "cell" else "NODE_ID"
            ids = gj.cell_data[key] if src == "cell" else gj.point_data[key]
            hit = np.nonzero(np.asarray(ids) == ref)[0]
            if len(hit):
                ts.append(self.frames.times[j])
                vs.append(float(v[hit[0]]))
        cur = vs[ts.index(self.frames.times[i])] if self.frames.times[i] in ts else float("nan")
        what = f"element {ref}" if src == "cell" else f"node {ref}"
        rp.probe_lab.setText(f"<b>{lab}</b> at {what}: <b>{cur:.4g} {unit}</b> (t = {self.frames.times[i]:.4g} ms); "
                             f"max over time {max(vs) if vs else float('nan'):.4g} {unit}")
        self._probe = (f"{lab} ({what})", unit, ts, vs)
        self.show_graphs()

    def show_graphs(self):
        if self.frames is None and self.th is None:
            QMessageBox.information(self, APP, self._no_results_text())
            return
        dlg = GraphDialog(self, self.th, self.frames, self._probe)
        dlg.setAttribute(Qt.WA_DeleteOnClose)     # (review 2026-12-24: every one opened stayed in memory, figures too)
        self._probe = None
        dlg.show()

    def open_results_folder(self):
        if self.study:
            wd = self.workdir()
            os.makedirs(wd, exist_ok=True)
            os.startfile(wd)

    def make_report(self):
        if self.frames is None:
            QMessageBox.information(self, APP, self._no_results_text())
            return
        if not self._scanned(self.make_report):
            return
        if getattr(self, "_reporting", False):         # already being made (the window answers meanwhile)
            return
        self._reporting = True
        try:
            self._make_report()
        except OSError as e:                           # a full disk, a read-only folder (review 2026-12-24, as I22)
            QMessageBox.warning(self, APP, f"The report could not be written:\n\n{e}")
        finally:
            self._reporting = False

    def _make_report(self):
        st = self.study
        wd = self.workdir()
        rep = os.path.join(wd, "report")
        os.makedirs(rep, exist_ok=True)
        was_open = self.results_panel is not None
        self.show_results()
        rp = self.results_panel
        imgs = []
        old = rp.plot.currentIndex()
        for k in ("vm", "peeq", "disp", "acc"):
            if not _alive(rp) or self.results_panel is not rp:
                return                                 # the results were closed meanwhile: no report
            i = rp.plot.findData(k)
            if i < 0:
                continue
            v, fi, _ = self.frames.peak(k)
            rp.plot.setCurrentIndex(i)
            rp.slider.setValue(fi)
            rp.update_view()
            p = os.path.join(rep, f"{k}.png")
            self.viewer.screenshot(p)
            sc = rp._deform_scale(fi)                  # (2026-12-25: an enlarged shape was printed without a word)
            shape = f", shape drawn {sc:.3g} times enlarged" if sc not in (0.0, 1.0) else ""
            imgs.append((results.PLOTS[k][0], results.PLOTS[k][1], v, self.frames.times[fi], os.path.basename(p),
                         shape))
            QApplication.processEvents()               # one picture at a time: the window keeps answering
        if not _alive(rp) or self.results_panel is not rp:
            return
        rp.plot.setCurrentIndex(old)
        graph_png = None
        if self.th is not None:
            import matplotlib
            matplotlib.use("Agg")
            from matplotlib.figure import Figure
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            fig = Figure(figsize=(8, 3.6), tight_layout=True)
            FigureCanvasAgg(fig)
            ax = fig.add_subplot(121)
            for lab, (t, vv) in self.th.global_energy().items():
                if np.max(np.abs(vv)) > 0:
                    ax.plot(t, vv, label=lab)
            ax.set_xlabel("Time [ms]")
            ax.set_ylabel("Energy [J]")
            ax.legend(fontsize=7)
            ax.grid(alpha=0.3)
            ff = self.th.floor_force()
            ax2 = fig.add_subplot(122)
            if ff is not None:
                tw, fw, wn = results.window_force(ff[0], ff[2])
                ax2.plot(ff[0], ff[1], color="#b8c2cc", lw=0.8)
                ax2.plot(tw, fw, color="#d23a3a")
                ax2.set_title(f"Floor force [N], mean over {wn * 1000:.3g} µs (grey: raw)", fontsize=9)
            ax2.set_xlabel("Time [ms]")
            ax2.grid(alpha=0.3)
            graph_png = os.path.join(rep, "graphs.png")
            fig.savefig(graph_png, dpi=110)
        rows = []
        for b in st.bodies:
            m = materials.Material.from_dict(b.material)
            rows.append(f"<tr><td>{html.escape(b.name)}</td><td>{html.escape(m.name)}</td>"
                        f"<td>{m.density:g}</td><td>{m.E:g}</td><td>{m.yield_mpa:g}</td><td>{m.uts_mpa:g}</td>"
                        f"<td>{m.fail_strain:g}</td></tr>")
        setup = [f"CAD file: {html.escape(os.path.basename(st.geometry.path))}"] if st.geometry.kind == "file" else []
        if getattr(self.tess, "notes", None):
            setup.append("Import: " + html.escape(" ".join(self.tess.notes)))
        if st.type == "drop":
            d = st.drop
            try:
                from .. import deck as _deck
                v0 = _deck.resolve_drop(st, self.mesh)[2]       # the start speed: the report states the impact speed
                v = (v0 * v0 + 2 * 9.80665 * (max(d.gap_mm, 0.0) + 0.01) / 1000.0) ** 0.5
            except Exception:  # noqa: BLE001 - no mesh: from the values as entered
                v = d.impact_velocity if d.use_velocity else (2 * 9.80665 * d.height_mm / 1000) ** 0.5
            how = ("velocity at impact" if d.use_velocity else
                   f"height {d.height_mm:g} mm from the "
                   f"{'centroid' if getattr(d, 'height_from', 'lowest') == 'centroid' else 'lowest point'}")
            setup.append(f"Drop: {how}; impact velocity {v:.3f} m/s; gravity {d.gravity_dir}; rigid target normal to "
                         f"gravity, friction {d.friction:g}; solution time after impact {d.time_after_impact_ms:g} ms")
        for fx in st.fixtures:
            setup.append(f"Fixture '{html.escape(fx.name)}': {model.FIXTURE_TYPES[fx.kind]} on {len(fx.faces)} face(s)")
        for ld in st.loads:
            way = "" if ld.kind == "pressure" else f"direction {np.round(ld.direction, 3).tolist()}, "
            tail = f" ({ld.rise_ms:g} ms)" if ld.curve in ("ramp_hold", "half_sine") else ""
            setup.append(f"Load '{html.escape(ld.name)}': {model.LOAD_TYPES[ld.kind]} = {ld.value:g}, {way}"
                         f"{model.curve_label(ld.kind, ld.curve)}{tail}")
        for b in st.bodies:
            if st.type == "impact" and any(b.initial_velocity):
                setup.append(f"Initial velocity of {html.escape(b.name)}: {b.initial_velocity} m/s")
        peaks = "".join(f"<tr><td>{html.escape(l)}</td><td>{v:.4g} {u if u != '-' else ''}</td><td>{t:.4g}</td></tr>"
                        for l, u, v, t, _f, _s in imgs)
        from .results_ui import history_peaks, short_pulse_note, broken_note, run_checks_of, material_notes, _cross_html
        # (2026-12-25: velocity and contact force stood in the window's table and were missing here)
        more = [(*results.PLOTS[k][:2], *self.frames.peak(k)[:2]) for k in ("vel", "cont") if rp.plot.findData(k) >= 0]
        peaks += "".join(f"<tr><td>{html.escape(l)}</td><td>{v:.4g} {u}</td><td>{t:.4g}</td></tr>" for l, v, u, t in
                         [(l, v, u, self.frames.times[i]) for l, u, v, i in more if v > 0] + history_peaks(self.th))
        note = " ".join(q for q in (short_pulse_note(self.th), html.escape(broken_note(self.th))) if q)
        figs = "".join(f"<figure><img src='{f}'><figcaption>{html.escape(l)} at t = {t:.4g} ms "
                       f"(peak frame{s})</figcaption></figure>" for l, u, v, t, f, s in imgs)
        # the verdict and the run's own checks come first (2026-12-25: the report did not say whether the numbers were
        # checked, not even when the two solvers disagreed)
        if self.cross:
            v_html, v_col = _cross_html(self.cross)
        else:
            v_html, v_col = "<b>NOT CROSS-CHECKED: only OpenRadioss has computed these results.</b>", "#b26a00"
        checks = "".join(f"<li{'' if ok else ' class=bad'}>{html.escape(c)}</li>"
                         for ok, c in run_checks_of(self) + [(False, q) for q in material_notes(st)])
        out = os.path.join(rep, "report.html")
        from solverstudio.gui import evidence
        with open(out, "w", encoding="utf-8") as fh:
            fh.write(f"""<!DOCTYPE html><html><head><meta charset='utf-8'><title>{html.escape(st.name)} report</title>
<style>body{{font-family:Segoe UI,Arial;margin:32px;color:#222;max-width:1100px}}
table{{border-collapse:collapse;margin:8px 0 20px}}td,th{{border:1px solid #ccd;padding:4px 10px}}
th{{background:#eef2f7}}figure{{display:inline-block;margin:8px;width:47%}}img{{width:100%;border:1px solid #ccd}}
.note{{color:#666;font-size:90%}}.verdict{{color:white;padding:8px 12px;border-radius:4px}}
.verdict td,.verdict th{{border-color:rgba(255,255,255,.5);background:none}}.bad{{color:#a32121;font-weight:600}}
</style></head><body>
<h1>{html.escape(st.name)} - {model.STUDY_TYPES[st.type]}</h1>
<p>Generated by ImpactStudio {__version__} on {time.strftime('%Y-%m-%d %H:%M')}. Solver: OpenCourant
(OpenRadioss) explicit dynamics. Mesh: {self.mesh.summary() if self.mesh else '-'}, element size
{st.mesh.size_mm:g} mm.</p>
<div class='verdict' style='background:{v_col}'>{v_html}</div>
{f'<h2>Checks of this run</h2><ul>{checks}</ul>' if checks else ''}
<h2>Materials</h2><table><tr><th>Body</th><th>Material</th><th>Density kg/m³</th><th>E GPa</th>
<th>Yield MPa</th><th>UTS MPa</th><th>Failure strain</th></tr>{''.join(rows)}</table>
<h2>Setup</h2><ul>{''.join(f'<li>{s}</li>' for s in setup) or '<li>-</li>'}</ul>
<h2>Peak results</h2><table><tr><th>Quantity</th><th>Peak</th><th>Time ms</th></tr>{peaks}</table>
{f'<p class=bad>{html.escape(note)}</p>' if note else ''}
{figs}
{"<h2>Energy and floor force</h2><img src='graphs.png' style='width:100%'>" if graph_png else ''}
{evidence.report_section("impact", st)}
<p class='note'>Explicit dynamic results depend on mesh size and material data. Nominal library
materials are generic; peak stresses at sharp corners and contact points are mesh-dependent.
An acceleration at a single point is the solver's unfiltered value: judge the part by the whole-body acceleration.
</p></body></html>""")
        if not was_open:
            pass
        os.startfile(out)

    # ================================================================== files
    def _maybe_save(self):
        if self.study is None or not self.dirty:
            return True
        r = QMessageBox.question(self, APP, "Save changes to the current study?",
                                 QMessageBox.Save | QMessageBox.Discard | QMessageBox.Cancel)
        if r == QMessageBox.Cancel:
            return False
        if r == QMessageBox.Save:
            return self.save_project()
        return True

    def save_project(self, as_new=False):
        if self.study is None:
            return False
        import shutil
        p = self.project_path
        old_path, copied = self.project_path, None
        try:
            if as_new or not p:
                d = self.settings.value("last_dir", os.path.join(os.path.expanduser("~"), "Documents"))
                p, _ = QFileDialog.getSaveFileName(self, "Save study", os.path.join(d, f"{self.study.name}.impact"),
                                                   "ImpactStudio project (*.impact)")
                if not p:
                    return False
                old_wd = self.workdir()
                self.project_path = p
                new_wd = self.workdir()
                if os.path.isdir(old_wd) and old_wd != new_wd and not os.path.exists(new_wd):
                    os.makedirs(os.path.dirname(new_wd), exist_ok=True)
                    copied = new_wd
                    QApplication.setOverrideCursor(Qt.WaitCursor)       # (the results folder may be large)
                    try:
                        shutil.copytree(old_wd, new_wd)
                    finally:
                        QApplication.restoreOverrideCursor()
            self.study.save(self.project_path)
        except OSError as e:
            # a full disk, a read-only or vanished folder: said, the study stays as it was and unsaved - False keeps
            # a closing window open (review 2026-12-24: the error escaped closeEvent and the window closed, the work
            # lost; Save As had already switched to the new path)
            self.project_path = old_path
            if copied and os.path.isdir(copied):
                shutil.rmtree(copied, ignore_errors=True)       # (made by this save: nothing of the user's)
            msg = (f"The study could not be saved to\n{p}\n\n{e}\n\nYour study is still open: free some disk space "
                   "or choose another folder (File > Save As).")
            if getattr(self, "_queue_cb", None) is not None:      # Run All: no pop-ups
                self.log(msg)
            else:
                QMessageBox.critical(self, APP, msg)
            return False
        self.settings.setValue("last_dir", os.path.dirname(self.project_path))
        self._add_recent(self.project_path)
        self.dirty = False
        self._update_title()
        self.statusBar().showMessage(f"Saved {self.project_path}")
        return True

    def open_project(self, path=None):
        if self._busy() or not self._maybe_save():
            return
        if not path:
            d = self.settings.value("last_dir", os.path.join(os.path.expanduser("~"), "Documents"))
            path, _ = QFileDialog.getOpenFileName(self, "Open study", d, "ImpactStudio project (*.impact)")
            if not path:
                return
        try:
            st = model.Study.load(path)
        except Exception as e:  # noqa: BLE001
            QMessageBox.critical(self, APP, f"Could not open {path}:\n{e}")
            return
        self.close_results()
        self.close_panel(False)
        self.study, self.project_path = st, path
        self.cross = None
        self.mesh = self.tess = self.frames = self.th = None
        self.dirty = False
        self._add_recent(path)
        self._update_title()
        self._rebuild_tree()
        self.load_geometry(new=False)

    def _add_recent(self, p):
        rec = [r for r in (self.settings.value("recent", []) or []) if r != p]
        rec.insert(0, p)
        self.settings.setValue("recent", rec[:8])
        self._fill_recent()

    def _fill_recent(self):
        self.recent_menu.clear()
        for r in self.settings.value("recent", []) or []:
            if os.path.exists(r):
                self.recent_menu.addAction(r, lambda rr=r: self.open_project(rr))

    def closeEvent(self, e):
        if self.is_running():
            if QMessageBox.question(self, APP, "A run is in progress. Stop it and exit?") != QMessageBox.Yes:
                e.ignore()
                return
            self.stop_run()
        try:
            if not self._maybe_save():
                e.ignore()
                return
        except Exception:
            e.ignore()          # anything unexpected while saving: the window stays open (review 2026-12-24)
            raise
        self.viewer.close()
        e.accept()

    # ================================================================== misc
    def _welcome(self):
        if self.settings.value("welcomed", False, type=bool):
            return
        self.settings.setValue("welcomed", True)
        self._welcome_dialog()

    def _welcome_dialog(self):
        QMessageBox.information(self, f"Welcome to {APP}", """<h3>ImpactStudio</h3>
<p>Crash, drop and impact simulation with the OpenCourant (OpenRadioss) explicit solver, laid out like
SOLIDWORKS Simulation.</p>
<ol>
<li><b>New Study</b>: pick Drop Test, Impact or Dynamic Load, and open a STEP file
(in SOLIDWORKS: File &gt; Save As &gt; STEP AP214).</li>
<li><b>Apply Material</b> to each body.</li>
<li>Add <b>Fixtures</b> and <b>External Loads</b> by clicking faces, or set up the drop/impact in <b>Setup</b>.</li>
<li><b>Mesh</b> (optional, Run meshes automatically) and <b>Run</b>.</li>
<li><b>Results</b>: stress, plastic strain, displacement, acceleration; animate, probe, graph, report.</li>
</ol>
<p>Units: mm, ms, N, MPa, m/s.</p>""")

    def _about(self):
        root = solver.find_install() or "not found"
        QMessageBox.about(self, APP, f"<b>ImpactStudio {__version__}</b><br>Front end for the OpenCourant "
                          f"explicit solver (community continuation of OpenRadioss, AGPL-3.0).<br>"
                          f"Solver: {html.escape(root)}<br>Meshing: Gmsh. 3-D: VTK/PyVista. GUI: Qt.")


def apply_light_theme(app):
    """Light, SOLIDWORKS-like look regardless of the Windows dark-mode setting."""
    from PySide6.QtGui import QPalette, QColor
    app.setStyle("Fusion")
    p = QPalette()
    c = {QPalette.Window: "#eef1f5", QPalette.WindowText: "#1d232b", QPalette.Base: "#ffffff",
         QPalette.AlternateBase: "#f4f6f9", QPalette.ToolTipBase: "#ffffe1", QPalette.ToolTipText: "#1d232b",
         QPalette.Text: "#1d232b", QPalette.Button: "#f4f6f9", QPalette.ButtonText: "#1d232b",
         QPalette.BrightText: "#d23a3a", QPalette.Highlight: "#2d7ff9", QPalette.HighlightedText: "#ffffff",
         QPalette.PlaceholderText: "#8a94a0", QPalette.Link: "#1f6fd1"}
    for role, col in c.items():
        p.setColor(role, QColor(col))
    for role in (QPalette.WindowText, QPalette.Text, QPalette.ButtonText):
        p.setColor(QPalette.Disabled, role, QColor("#9aa3ad"))
    app.setPalette(p)
    app.setStyleSheet("QToolTip{color:#1d232b;background:#ffffe1;border:1px solid #c9b96b;}"
                      "QGroupBox{font-weight:bold;border:1px solid #cfd6de;border-radius:4px;margin-top:10px;"
                      "padding-top:6px;}QGroupBox::title{subcontrol-origin:margin;left:8px;padding:0 3px;}"
                      "QTreeWidget{font-size:10pt;}")


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    app.setApplicationName(APP)
    from solverstudio.core import runctl
    runctl.window_first()                                  # the window goes before the solvers
    apply_light_theme(app)
    from PySide6.QtGui import QIcon
    ico = os.path.join(os.path.dirname(os.path.abspath(__file__)), "impactstudio.ico")
    if os.path.exists(ico):
        app.setWindowIcon(QIcon(ico))
    if sys.platform == "win32":
        try:
            import ctypes
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("ImpactStudio.App")
        except Exception:  # noqa: BLE001
            pass
    w = MainWindow()
    w.show()
    if len(sys.argv) > 1 and sys.argv[1].lower().endswith(".impact") and os.path.exists(sys.argv[1]):
        w.open_project(sys.argv[1])

    try:                                    # the same hook as SolverStudio: a report file and a plain message
        from solverstudio.gui import crash
        crash.install(w, app)
    except ImportError:                     # ImpactStudio on its own: the reason, no traceback
        def excepthook(t, v, tb):
            w.log(f"Unexpected error: {t.__name__}: {v}")
            QMessageBox.critical(w, APP, f"Something went wrong: {v}\n\nYour study is still open.")
        sys.excepthook = excepthook
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
