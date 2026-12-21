"""FlowStudio main window (SOLIDWORKS Flow Simulation-style workflow)."""
from __future__ import annotations

import contextlib
import html
import os
import sys
import threading
import time

import numpy as np
from PySide6.QtCore import Qt, Signal, QObject, QSize, QSettings, QTimer
from PySide6.QtGui import QAction, QKeySequence, QFont
from PySide6.QtWidgets import (
    QApplication, QMainWindow, QToolBar, QToolButton, QMenu, QTreeWidget, QTreeWidgetItem, QSplitter,
    QStackedWidget, QDockWidget, QPlainTextEdit, QMessageBox, QFileDialog, QDialog, QVBoxLayout, QLabel,
    QProgressBar, QHBoxLayout, QPushButton, QWidget,
)

from .. import __version__, case, fluids, foam, model, pipeline, results
from .icons import icon
from .panels import (BC_ICON, BoundaryPanel, ExternalPanel, FluidDialog, MeshPanel, NewStudyDialog, SolvePanel)
from .results_ui import ResultsPanel
from .viewer import Viewer

APP = "FlowStudio"


def _runctl():
    """SolverStudio's run control (Stop ends only the run's own processes; the hang watchdog), or None when
    FlowStudio runs on its own."""
    try:
        from solverstudio.core import runctl
        return runctl
    except ImportError:
        return None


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


class Bridge(QObject):
    line = Signal(str)
    progress = Signal(float, str)
    iteration = Signal(int, dict)
    goals = Signal(int, dict, object)
    done = Signal(bool, str)
    tess = Signal(object, str)


class RunDialog(QDialog):
    def __init__(self, parent, title):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.setWindowIcon(icon("run"))
        self.resize(980, 640)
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
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure
        self.fig = Figure(figsize=(9, 3.2), tight_layout=True)
        self.ax_r = self.fig.add_subplot(121)
        self.ax_g = self.fig.add_subplot(122)
        self.canvas = FigureCanvasQTAgg(self.fig)
        lay.addWidget(self.canvas, 2)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        self.log.setMaximumBlockCount(5000)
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
        self.res_hist: dict[str, list] = {}
        self.goal_hist: dict[str, list] = {}
        self._dirty = False
        self.clock = QTimer(self)
        self.clock.timeout.connect(self._tick)
        self.clock.start(1000)

    def _tick(self):
        el = int(time.time() - self.t0)
        self.eta.setText(f"Elapsed {el // 60}:{el % 60:02d}")
        if self._dirty:
            self._dirty = False
            self._plot()

    def set_progress(self, f, msg):
        self.bar.setValue(int(f * 1000))
        self.msg.setText(msg)

    def add_iteration(self, it, res):
        for k, v in res.items():
            self.res_hist.setdefault(k, []).append((it, v))
        self._dirty = True

    def add_goals(self, it, goals, spread):
        for k, v in goals.items():
            self.goal_hist.setdefault(k, []).append((it, v))
        if spread is not None:
            self.msg.setText(f"Solving: iteration {it}; goals still changing by {spread * 100:.3g} %")
        self._dirty = True

    def _plot(self):
        self.ax_r.clear()
        for k, v in self.res_hist.items():
            a = np.array(v)
            self.ax_r.semilogy(a[:, 0], a[:, 1], label=k, lw=1)
        self.ax_r.set_title("Residuals", fontsize=9)
        self.ax_r.grid(True, which="both", alpha=0.3)
        if self.res_hist:
            self.ax_r.legend(fontsize=7)
        self.ax_g.clear()
        for k, v in self.goal_hist.items():
            a = np.array(v)
            fin = a[-1, 1] if abs(a[-1, 1]) > 1e-30 else 1.0
            if k.startswith("p:") and abs(a[-1, 1]) < 1e-15:
                continue
            self.ax_g.plot(a[:, 0], a[:, 1] / fin, lw=1, label=self.goal_names.get(k, k))
        self.ax_g.set_title("Goals (relative to current value)", fontsize=9)
        self.ax_g.grid(True, alpha=0.3)
        self.ax_g.set_ylim(0.8, 1.2)
        if self.goal_hist:
            self.ax_g.legend(fontsize=7)
        self.canvas.draw_idle()

    goal_names: dict = {}


def fluid_inside_text(fi: dict) -> str:
    """One line on the fluid taken from inside the part (its negative)."""
    n = len(fi.get("lids", []))
    txt = (f"Fluid inside the part: {fi['volume_mm3'] / 1000:.4g} cm³; {n} opening{'s' if n != 1 else ''} closed with "
           f"lids - pick {'them' if n != 1 else 'it'} as inlet and outlet")
    ig = fi.get("ignored_mm3", [])
    if ig:
        txt += (f". {len(ig)} smaller enclosed space{'s' if len(ig) != 1 else ''} left out (largest "
                f"{max(ig) / 1000:.3g} cm³: bolt holes, pockets)")
    return txt


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(APP)
        self.resize(1500, 920)
        self.settings = QSettings("FlowStudio", "FlowStudio")
        self.study: model.Study | None = None
        self.project_path: str | None = None
        self.tess = None
        self.res: results.Results | None = None
        self.plan: dict | None = None
        self.dirty = False
        self.panel = None
        self.results_panel = None
        self._job = None
        self._run = None                    # the run going on (runctl.Run), from Run until the SU2 check has ended
        self.run_status = None              # None | running | done | failed | stopped
        self.bridge = Bridge()
        self.bridge.tess.connect(self._tess_done)

        self.viewer = Viewer(self)
        self.viewer.sig.face_clicked.connect(self._face_clicked)
        self.tree = QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.setIconSize(QSize(20, 20))
        self.tree.itemDoubleClicked.connect(self._tree_edit)
        self.tree.setContextMenuPolicy(Qt.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(self._tree_menu)
        self.left = QStackedWidget()
        self.left.addWidget(self.tree)
        split = QSplitter()
        split.addWidget(self.left)
        split.addWidget(self.viewer.make_pane())
        split.setSizes([400, 1100])
        self.setCentralWidget(split)
        self.msgs = QPlainTextEdit()
        self.msgs.setReadOnly(True)
        self.msgs.setFont(QFont("Consolas", 8))
        dock = QDockWidget("Messages", self)
        dock.setWidget(self.msgs)
        dock.setObjectName("messages")
        self.addDockWidget(Qt.BottomDockWidgetArea, dock)
        dock.hide()
        self.msg_dock = dock
        self._build_actions()
        self._rebuild_tree()
        self.statusBar().showMessage("Ready")
        QTimer.singleShot(300, self._check_openfoam)

    # ================================================================== ui
    def _act(self, text, ic, slot, key=None, tip=None):
        a = QAction(icon(ic), text, self)
        a.triggered.connect(slot)
        if key:
            a.setShortcut(QKeySequence(key))
        if tip:
            a.setToolTip(tip)
            a.setStatusTip(tip)
        return a

    def _build_actions(self):
        tb = QToolBar("Flow Simulation")
        tb.setIconSize(QSize(34, 34))
        tb.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
        tb.setMovable(False)
        self.addToolBar(tb)
        A = self._act
        self.a_new = A("New Study", "study", self.new_study, "Ctrl+N", "Wizard: analysis type, geometry, fluid")
        self.a_open = A("Open", "open", self.open_project, "Ctrl+O")
        self.a_save = A("Save", "save", self.save_project, "Ctrl+S")
        self.a_fluid = A("Fluid", "fluid", self.edit_fluid, None, "Choose the fluid")
        self.a_ext = A("Flow & Domain", "domain", self.edit_external, None, "Free-stream speed, direction, domain size")
        self.a_mesh = A("Mesh", "mesh", self.edit_mesh, None, "Global mesh level")
        self.a_calc = A("Calculation", "settings", self.edit_solve, None, "Iterations, goals, flow type")
        self.a_run = A("Run", "run", self.run_study, "F5", "Mesh and solve")
        self.a_results = A("Results", "results", self.show_results, None, "Cut plots, trajectories, goals")
        self.a_report = A("Report", "report", self.make_report, None, "HTML report")
        for a in (self.a_new, self.a_open, self.a_save):
            tb.addAction(a)
        tb.addSeparator()
        tb.addAction(self.a_fluid)
        bc = QToolButton()
        bc.setText("Boundary\nConditions")
        bc.setIcon(icon("inlet"))
        bc.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
        bc.setPopupMode(QToolButton.InstantPopup)
        menu = QMenu(bc)
        for k, (lab, _, tip) in model.BC_TYPES.items():
            a = menu.addAction(icon(BC_ICON[k]), lab)
            a.setToolTip(tip)
            a.triggered.connect(lambda _=False, kk=k: self.edit_boundary(None, kk))
        bc.setMenu(menu)
        self.bc_button = bc
        tb.addWidget(bc)
        tb.addAction(self.a_ext)
        tb.addAction(self.a_mesh)
        tb.addAction(self.a_calc)
        tb.addSeparator()
        tb.addAction(self.a_run)
        tb.addSeparator()
        tb.addAction(self.a_results)
        tb.addAction(self.a_report)
        tb.addSeparator()
        self.a_section = self.viewer.section_action(self)
        tb.addAction(self.a_section)

        mb = self.menuBar()
        m = mb.addMenu("&File")
        for a in (self.a_new, self.a_open, self.a_save):
            m.addAction(a)
        m.addAction(A("Save As...", "save", self.save_as))
        ex = m.addMenu("Examples")
        ex.addAction(A("Pipe flow (laminar, water)", "flow", lambda: self.load_example("pipe")))
        ex.addAction(A("Blood in a pipe (Carreau)", "fluid", lambda: self.load_example("blood")))
        ex.addAction(A("Flow around a sphere (external)", "domain", lambda: self.load_example("sphere")))
        ex.addAction(A("Supersonic ramp, Mach 2 (compressible gas)", "flow", lambda: self.load_example("ramp")))
        ex.addAction(A("Laval nozzle (compressible gas)", "flow", lambda: self.load_example("nozzle")))
        m.addSeparator()
        m.addAction(A("Exit", "cancel", self.close))
        m = mb.addMenu("&Simulation")
        for a in (self.a_fluid, self.a_ext, self.a_mesh, self.a_calc, self.a_run):
            m.addAction(a)
        m = mb.addMenu("&Results")
        m.addAction(self.a_results)
        m.addAction(self.a_report)
        m.addAction(A("Open results folder", "open", self.open_results_folder))
        m = mb.addMenu("&View")
        m.addAction(self.msg_dock.toggleViewAction())
        m.addAction(A("Isometric view", "body", lambda: (self.viewer.view_isometric(), self.viewer.reset_camera())))
        m.addAction(self.a_section)
        m = mb.addMenu("&Tools")
        m.addAction(A("Find OpenFOAM again", "settings", lambda: self._check_openfoam(refresh=True, quiet=False)))
        m = mb.addMenu("&Help")
        m.addAction(A("About FlowStudio", "study", self._about))

    def log(self, s):
        self.msgs.appendPlainText(str(s).rstrip())

    def _check_openfoam(self, refresh=False, quiet=True):
        inst = foam.find_install(refresh=refresh)
        if inst:
            self.statusBar().showMessage(foam.describe(inst))
        elif not quiet or not refresh:
            QMessageBox.warning(self, APP, "OpenFOAM was not found.\n\nSolverStudio's Windows solver pack carries "
                                "OpenFOAM v2412 for Windows (Help > Solvers and verification status shows whether the "
                                "pack was found); without the pack, OpenFOAM can run in a WSL Ubuntu distribution. "
                                "Then use Tools > Find OpenFOAM again.")
        return inst

    def _about(self):
        inst = foam.find_install()
        if inst and inst.get("native"):
            solver = (f"OpenFOAM {inst['version']} (openfoam.com, GPL), Windows-native build (ESI MinGW), meshing "
                      f"and solving")
        else:
            solver = (f"{'OpenFOAM v2412 (openfoam.com, GPL); mesher: ' if foam.esi_env(inst) else ''}OpenFOAM "
                      f"{inst['version'] if inst else '(not found)'} (openfoam.org, GPL) in WSL")
        QMessageBox.about(self, APP, f"<h3>FlowStudio {__version__}</h3><p>Incompressible CFD with a SOLIDWORKS "
                          f"Flow Simulation-style interface. Solver: {solver}; meshing: snappyHexMesh; geometry: "
                          f"Gmsh/OpenCASCADE.</p>")

    # ================================================================== tree
    def _rebuild_tree(self):
        self.tree.clear()
        st = self.study
        if st is None:
            QTreeWidgetItem(self.tree, ["No study - click New Study"]).setIcon(0, icon("study"))
            return
        root = QTreeWidgetItem(self.tree, [f"{st.name} ({model.ANALYSIS_TYPES[st.type][0]})"])
        root.setIcon(0, icon("study"))
        f = QFont()
        f.setBold(True)
        root.setFont(0, f)
        g = QTreeWidgetItem(root, ["Geometry: " + (os.path.basename(st.geometry.path) if st.geometry.kind == "file"
                                                  else st.geometry.kind)])
        g.setIcon(0, icon("body"))
        fi = getattr(self.tess, "fluid_info", None) if getattr(st.geometry, "fluid_inside", False) else None
        if fi:
            n = len(fi.get("lids", []))
            it = QTreeWidgetItem(g, [f"Fluid inside the part: {fi['volume_mm3'] / 1000:.4g} cm³, {n} opening"
                                     f"{'s' if n != 1 else ''} closed with lids"])
            it.setIcon(0, icon("fluid"))
            it.setToolTip(0, fluid_inside_text(fi))
            g.setExpanded(True)
        fl = st.fluid_obj()
        it = QTreeWidgetItem(root, [f"Fluid: {fl.name}"])
        it.setIcon(0, icon("fluid"))
        it.setData(0, Qt.UserRole, ("fluid", None))
        if st.type == "external":
            e = st.external
            d = "XYZ"[int(np.argmax(np.abs(e.direction)))]
            sign = "+" if max(e.direction, key=abs) > 0 else "-"
            it = QTreeWidgetItem(root, [f"Flow & Domain: {e.speed:g} m/s along {sign}{d}"])
            it.setIcon(0, icon("domain"))
            it.setData(0, Qt.UserRole, ("external", None))
        bcs = QTreeWidgetItem(root, ["Boundary Conditions"])
        bcs.setIcon(0, icon("inlet"))
        for i, b in enumerate(st.boundaries):
            lab, unit, _ = model.bc_info(b.kind, st)
            val = f" ({b.value:g} {unit})" if unit else ""
            it = QTreeWidgetItem(bcs, [f"{b.name}{val}"])
            it.setIcon(0, icon(BC_ICON[b.kind]))
            it.setData(0, Qt.UserRole, ("bc", i))
        it = QTreeWidgetItem(root, [f"Mesh: level {st.mesh.level}" + (f", {st.mesh.boundary_layers} wall layers"
                                                                       if st.mesh.boundary_layers else "")])
        it.setIcon(0, icon("mesh"))
        it.setData(0, Qt.UserRole, ("mesh", None))
        it = QTreeWidgetItem(root, [f"Calculation Control: up to {st.solve.max_iterations} iterations"])
        it.setIcon(0, icon("settings"))
        it.setData(0, Qt.UserRole, ("solve", None))
        r = QTreeWidgetItem(root, ["Results" + (" (running...)" if self.is_running() and not self.res else "" if self.res
                                              else {"stopped": " - stopped", "failed": " - run failed"}.get(
                                                  self.run_status, " (not run yet)"))])
        r.setIcon(0, icon("results"))
        r.setData(0, Qt.UserRole, ("results", None))
        self.tree.expandAll()

    def _tree_edit(self, item, _col=0):
        d = item.data(0, Qt.UserRole)
        if not d:
            return
        kind, idx = d
        {"fluid": self.edit_fluid, "external": self.edit_external, "mesh": self.edit_mesh,
         "solve": self.edit_solve, "results": self.show_results}.get(kind, lambda: self.edit_boundary(idx))()

    def _tree_menu(self, pos):
        item = self.tree.itemAt(pos)
        if not item or not item.data(0, Qt.UserRole):
            return
        kind, idx = item.data(0, Qt.UserRole)
        m = QMenu(self)
        m.addAction(icon("settings"), "Edit Definition...", lambda: self._tree_edit(item))
        if kind == "bc":
            m.addAction(icon("cancel"), "Delete", lambda: self._delete_bc(idx))
        m.exec(self.tree.viewport().mapToGlobal(pos))

    def _delete_bc(self, i):
        if self._busy():
            return
        self.study.boundaries.pop(i)
        self._mark()

    def _mark(self):
        self.dirty = True
        if getattr(self, "res", None) is not None and self._setup_key() != getattr(self, "_res_key", None):
            # results belong to the set-up they were run with: they read the study's boundary list and speeds live,
            # so after a change they would show one patch's numbers under another's name (found 2026-12-13)
            self.close_results()
            self.res, self.cross = None, None
            self.statusBar().showMessage("Set-up changed: the results were cleared - run the study again.", 15000)
        self._rebuild_tree()
        self.redraw()
        self.setWindowTitle(f"{APP} - {os.path.basename(self.project_path) if self.project_path else '(unsaved)'}*"
                            f" - {self.study.name if self.study else ''}")

    # ================================================================== study / geometry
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
        if self.tess is None:
            QMessageBox.information(self, APP, "The geometry is still loading.")
            return False
        return True

    def new_study(self):
        if self._busy() or not self._maybe_save():
            return
        d = NewStudyDialog(self)
        if d.exec() != QDialog.Accepted:
            return
        self.close_results()
        self.close_panel()
        self.study, self.project_path, self.res, self.plan = d.study, None, None, None
        self.cross = None
        self.load_geometry()
        self.dirty = True

    def workdir(self):
        return self.study.work_dir(self.project_path)

    def load_geometry(self, then=None):
        self.geo_error = None                 # (a new load: the last one's error no longer applies)
        st = self.study
        self.tess = None
        self.viewer.clear_all()
        self.statusBar().showMessage("Loading geometry...")
        wd = os.path.join(self.workdir(), "geometry")
        # a load of an earlier study that finishes late must not become this study's geometry (found 2026-12-13)
        self._tess_gen = getattr(self, "_tess_gen", 0) + 1
        gen = self._tess_gen

        def work():
            try:
                t = pipeline.tessellate(st, wd)
                self.bridge.tess.emit((gen, t), "")
            except Exception as e:  # noqa: BLE001
                self.bridge.tess.emit((gen, None), str(e))
        self._after_tess = then
        threading.Thread(target=work, daemon=True).start()

    def _tess_done(self, payload, err):
        gen, t = payload
        if gen != getattr(self, "_tess_gen", gen):
            return                                    # an earlier study's geometry, late
        self.geo_error = None if t is not None else _plain(err or "unknown error")      # (Run All reports it)
        if t is None:
            if getattr(self, "_queue_cb", None) is None:  # Run All: no pop-up (the run reports it)
                QMessageBox.warning(self, APP, f"Could not load the geometry:\n\n{_plain(err)}")
            self.statusBar().showMessage("Geometry failed")
            return
        self.tess = t
        fi = getattr(t, "fluid_info", None) if getattr(self.study.geometry, "fluid_inside", False) else None
        self.statusBar().showMessage(fluid_inside_text(fi) if fi else f"Geometry: {len(t.faces)} faces")
        self._rebuild_tree()
        self.redraw(reset=True)
        if getattr(self, "_after_tess", None):
            f, self._after_tess = self._after_tess, None
            f()

    def plan_preview(self):
        """Mesh/flow plan from the picking tessellation (fast, for estimates shown in panels)."""
        if self.tess is None:
            return None
        try:
            return case.plan(self.study, self.tess)
        except Exception:  # noqa: BLE001
            return None

    def redraw(self, reset=False):
        if self.tess is None or self.results_panel is not None:
            return
        t = self.tess
        self.viewer.show_surface(t.nodes, t.tris, t.tri_face, reset=reset, face_body=getattr(t, "face_body", None))
        self.viewer.clear_glyphs()
        st = self.study
        gt = getattr(t, "ghost_tris", None)
        if getattr(st.geometry, "fluid_inside", False) and gt is not None and len(gt):
            # the part itself, see-through around the fluid taken from inside it (not pickable: faces of the
            # fluid are picked through it)
            import pyvista as pv
            self.viewer.add_ghost(pv.PolyData(np.asarray(t.ghost_nodes, float),
                                              np.hstack([np.full((len(gt), 1), 3), gt]).ravel()))
            if reset:
                self.viewer.reset_camera()
        for b in st.boundaries:
            pts = t.nodes[np.unique(t.tris[np.isin(t.tri_face, b.faces)])]
            if not len(pts):
                continue
            n = case.face_normal(t, b.faces, np.asarray(t.nodes.mean(0)))
            if b.kind.startswith("inlet"):
                self.viewer.add_arrow_glyph(pts, -n, color="#138a8a")
            elif b.kind.startswith("outlet"):
                self.viewer.add_arrow_glyph(pts + n * self.viewer._scale() * 1.4, n, color="#e07b16")
            else:
                self.viewer.add_fixture_glyph(pts)
        if st.type == "external":
            c = t.nodes.mean(0)
            span = np.ptp(t.nodes, axis=0).max()
            d = np.asarray(st.external.direction, float)
            seeds = c - d * span * 1.2 + np.array([[0, 0, 0]])
            self.viewer.add_arrow_glyph(seeds, d, color="#1f6fd1")
        self.viewer.render()

    # ================================================================== panels
    def show_panel(self, p):
        self.close_panel()
        self.panel = p
        self.left.addWidget(p)
        self.left.setCurrentWidget(p)
        self.viewer.selectable = p.wants_faces
        p.done.connect(self._panel_done)

    def close_panel(self, *_):
        if self.panel is not None:
            self.left.removeWidget(self.panel)
            self.panel.deleteLater()
            self.panel = None
        self.left.setCurrentWidget(self.tree)
        self.viewer.selectable = False
        self.viewer.set_selection([])

    def _panel_done(self, ok):
        if ok:
            self.dirty = True
        self.close_panel()
        self._mark() if ok else self.redraw()

    def _face_clicked(self, face, ctrl):
        if self.panel is not None and self.panel.faces is not None:
            self.panel.faces.toggle(face)

    def edit_boundary(self, index=None, kind="inlet_velocity"):
        if self._need_study():
            self.close_results()
            self.show_panel(BoundaryPanel(self, index, kind))

    def edit_external(self):
        if not self._need_study():
            return
        if self.study.type != "external":
            QMessageBox.information(self, APP, "This is an internal-flow study: set inlets and outlets with "
                                    "Boundary Conditions.")
            return
        self.close_results()
        self.show_panel(ExternalPanel(self))

    def edit_mesh(self):
        if self._need_study():
            self.close_results()
            self.show_panel(MeshPanel(self))

    def edit_solve(self):
        if self._need_study():
            self.close_results()
            self.show_panel(SolvePanel(self))

    def edit_fluid(self):
        if self.study is None or self._busy():
            return
        if FluidDialog(self, self.study).exec() == QDialog.Accepted:
            self._mark()

    # ================================================================== run
    def _preflight(self):
        st = self.study
        issues = []
        if st.gas.enabled:
            from .. import gas as _gas
            try:
                _gas.check(st)
                if st.type == "external" and st.external.speed < 1.1 * _gas.state(st)["a"]:
                    raise ValueError("Compressible gas flow around a part needs Mach 1.1 or more (Flow Around the "
                                     "Part > Speed); below about Mach 0.3 switch Compressible gas off.")
            except ValueError as e:
                issues.append(str(e))
            return issues
        if any(b.kind in model.GAS_ONLY for b in st.boundaries):
            issues.append("Total-pressure inlets and supersonic outlets need Fluid > Compressible gas.")
        if st.type == "internal":
            kinds = [b.kind for b in st.boundaries]
            if not any(k.startswith("inlet") for k in kinds):
                issues.append("Add an inlet (Boundary Conditions > Inlet velocity / volume flow / mass flow).")
            if "outlet_pressure" not in kinds:
                issues.append("Add an outlet with a static pressure (Boundary Conditions > Static pressure).")
        return issues

    def run_study(self):
        if not self._need_study():
            return
        if self.is_running():
            if getattr(self, "_queue_cb", None) is None:
                QMessageBox.information(self, APP, "The study is already running.")
            return
        inst = self._check_openfoam(quiet=False)
        if not inst:
            return
        issues = self._preflight()
        if issues:
            QMessageBox.warning(self, APP, "Fix these before running:\n\n- " + "\n- ".join(issues))
            return
        self.close_panel()
        self.close_results()
        if self.project_path:
            self.save_project()
        st, wd = self.study, self.workdir()
        dlg = RunDialog(self, f"Solver: {st.name}")
        dlg.goal_names = {f"p:bc{i}": f"{b.name} pressure" for i, b in enumerate(st.boundaries)}
        dlg.goal_names.update({f"q:bc{i}": f"{b.name} flow" for i, b in enumerate(st.boundaries)})
        dlg.goal_names["F"] = "Force on walls"
        br = Bridge()
        br.line.connect(dlg.log.appendPlainText)
        br.progress.connect(dlg.set_progress)
        br.iteration.connect(dlg.add_iteration)
        br.goals.connect(dlg.add_goals)
        holder = {}

        def finished(ok, msg):
            if holder.get("finished") or not _alive(self, dlg):   # once; never into a closed tab
                return
            holder["finished"] = True
            dlg.stop.setEnabled(False)
            dlg.close_btn.setEnabled(True)
            dlg.clock.stop()
            self._job = None
            run = self._run
            if run is not None and run.state == "hung":
                ok, msg = False, run.reason
            stopped = (not ok) and run is not None and run.state == "stopped"
            msg = _plain(msg)
            self.log(msg)
            if not ok:
                self._end_run("stopped" if stopped else "failed")
            if stopped:
                dlg.msg.setText("Stopped. " + msg.splitlines()[0])
                cb = getattr(self, "_queue_cb", None)
                dlg.reject()
                if cb:
                    cb("stopped", msg.splitlines()[0])
                return
            if ok:
                dlg.bar.setValue(1000)
                dlg.msg.setText("Solver finished. " + msg)
                self.plan = holder.get("plan")
                quiet = getattr(self, "_queue_cb", None) is not None     # Run All: no pop-ups (2026-12-13)
                self.cross = None                  # (the last run's verdict must not be saved with these results)
                self._load_results(quiet=quiet)
                if self.res is not None:
                    self._write_setup()
                dlg.accept()
                self.cross = None
                if self.res is not None or not quiet:
                    self.show_results()
                self._start_crosscheck(holder.get("surf"))
            else:
                dlg.show_log.setChecked(True)
                dlg.msg.setText("Solver did not finish. " + msg.splitlines()[0])
                cb = getattr(self, "_queue_cb", None)
                if cb:                                 # Run All: listed in the summary, no pop-up
                    dlg.reject()
                    cb("error", msg.splitlines()[0])
                else:
                    QMessageBox.warning(dlg, APP, msg)
        br.done.connect(finished)
        rc = _runctl()
        run = self._run = rc.Run(st.name, "flow") if rc is not None else None
        self.run_status = "running"
        self._rebuild_tree()

        def work():
            try:
                br.progress.emit(0.0, "Preparing geometry and case...")
                with (rc.stage("meshing") if rc is not None else contextlib.nullcontext()):
                    surf, pl, n = pipeline.prepare(st, wd, inst, tess=self.tess,
                                                   log=lambda s: None)
                holder["plan"] = pl
                holder["surf"] = surf
                br.line.emit(f"Plan: cell {pl['cell_mm']:.3g} mm, about {pl['est_cells']:,.0f} cells, "
                             f"Re {pl['Re']:.4g} ({pl['regime']}), "
                             + (f"{n} parallel processes" if n > 1 else "one process") + f"; {foam.describe(inst)}")
                job = pipeline.make_job(st, wd, inst, n, on_line=br.line.emit, on_progress=br.progress.emit,
                                        on_iter=br.iteration.emit, on_goals=br.goals.emit, on_done=br.done.emit)
                holder["job"] = job
                self._job = job
                job._run()
            except Exception as e:  # noqa: BLE001
                br.done.emit(False, f"{type(e).__name__}: {e}")
            except BaseException as e:          # SolverStudio's run control: the run was stopped
                if type(e).__name__ != "Stopped":
                    raise
                br.done.emit(False, "Stopped by user")

        def stop():
            if run is not None:
                run.stop("Stopped by the user")    # ends only this run's processes (the job's cancel is one)
            j = holder.get("job")
            if j:
                j.cancel()
        dlg.stop.clicked.connect(stop)
        self._run_bridge = br
        self._run_dlg = dlg
        if rc is not None:
            rc.thread(work, run)
            self._watch_hang(run, lambda: br.done.emit(False, run.reason))
        else:
            threading.Thread(target=work, daemon=True).start()
        dlg.show()

    # ------------------------------------------------------------------ run state (Stop, Run All, closing the tab)
    def is_running(self):
        return self._run is not None or self._job is not None

    def stop_run(self, reason="Stopped by the user"):
        """Stop the run, or the SU2 check that follows it: only their own processes."""
        run = self._run
        if run is not None:
            run.stop(reason)
        if self._job is not None:
            self._job.cancel()

    def _watch_hang(self, run, on_hung):
        """Poll the hang watchdog's verdict for this run (it stops the processes; the window says why)."""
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

    def _end_run(self, status):
        run, self._run = self._run, None
        self.run_status = status
        if run is not None:
            run.end()
        self._rebuild_tree()

    # ------------------------------------------------------------------ second solver (SU2)
    def _start_crosscheck(self, surf):
        """Run SU2 on its own body-fitted mesh and compare the goals with OpenFOAM (SolverStudio)."""
        try:
            from solverstudio.modules.cfd import su2, crosscheck
        except ImportError:
            self._end_run("done")
            return
        st, plan = self.study, self.plan
        ok, why = crosscheck.supported(st)
        if not su2.find_su2():
            ok, why = False, "SU2 is not installed"
        if not ok:
            self.cross = ("unsupported", [], 0.0, why)
            self._end_run("done")
            self._cross_ready()
            return
        wd = os.path.join(self.workdir(), "su2")
        self.cross = ("running", [], 0.0, "SU2 is solving the same study on its own mesh...")
        self._cross_ready()
        br = Bridge()
        self._cross_bridge = br
        run = self._run                     # the same run: Stop (Study menu, closing the tab) ends SU2 too

        def done(okk, msg):
            if not _alive(self):                # the tab was closed meanwhile
                return
            if okk:
                try:
                    status, rows, worst = crosscheck.compare(st, self.res, wd, plan)
                    if status == "unsupported":
                        msg = "no result was computed by both OpenFOAM and SU2"
                    elif status == "unconverged":
                        msg = crosscheck.unfinished(self.res, wd)
                    self.cross = (status, rows, worst, msg)
                except Exception as e:  # noqa: BLE001 - the flow result stands; the comparison is reported
                    self.cross = ("failed", [], 0.0, f"SU2 comparison failed: {e}")
            elif run is not None and run.state == "hung":
                self.cross = ("failed", [], 0.0, f"SU2 cross-check: {run.reason}")
            elif run is not None and run.state == "stopped":
                self.cross = ("stopped", [], 0.0, "SU2 cross-check stopped")
            else:
                self.cross = ("failed", [], 0.0, _plain(msg))
            if self._run is run:
                self._end_run("done")
            self._cross_ready()
        br.done.connect(done)

        def work():
            try:
                su2.crosscheck_mesh(st, plan, wd, os.path.join(self.workdir(), "VTK"))
                if st.gas.enabled:
                    su2.write_cfg(st, plan, wd, surf=surf)
                    t = su2.run(wd, threads=max(4, (os.cpu_count() or 8) // 2))
                elif st.type == "internal":
                    t = su2.run_calibrated(st, plan, wd, surf, threads=max(4, (os.cpu_count() or 8) // 2))
                else:
                    su2.write_cfg(st, plan, wd)
                    t = su2.run(wd, threads=max(4, (os.cpu_count() or 8) // 2))
                br.done.emit(True, f"SU2 finished in {t:.0f} s")
            except Exception as e:  # noqa: BLE001
                br.done.emit(False, f"SU2 cross-check failed: {e}")
            except BaseException as e:          # SolverStudio's run control: the run was stopped
                if type(e).__name__ != "Stopped":
                    raise
                br.done.emit(False, "SU2 cross-check stopped")
        rc = _runctl()
        if rc is not None and run is not None:
            rc.thread(work, run)
        else:
            threading.Thread(target=work, daemon=True).start()

    # ------------------------------------------------------------------ what the results on disk belong to
    _SETUP_FILE = "results_setup.json"

    def _write_setup(self):
        """Beside the results: the set-up they were computed for and the cross-check's verdict, so a project opened
        again never shows old results as those of a changed set-up (found 2026-12-21)."""
        import json as _json
        try:
            p = os.path.join(self.workdir(), self._SETUP_FILE)
            cross = self.cross if self.cross and self.cross[0] != "running" else None
            with open(p + ".part", "w", encoding="utf-8") as fh:
                _json.dump({"setup": self._setup_key(), "cross": cross}, fh, default=float)
            os.replace(p + ".part", p)
        except OSError:
            pass

    def _read_setup(self):
        import json as _json
        try:
            with open(os.path.join(self.workdir(), self._SETUP_FILE), encoding="utf-8") as fh:
                return _json.load(fh)
        except (OSError, ValueError):
            return None

    def _load_saved_results(self):
        """The results of a project just opened: only when they belong to its set-up."""
        self.cross = None
        rec = self._read_setup()
        if rec is not None and rec.get("setup") != self._setup_key():
            self.res = None
            self.statusBar().showMessage("The results on disk belong to a different set-up of this study: run it again.",
                                         20000)
            self._rebuild_tree()
            return
        self._load_results(quiet=True)
        if self.res is None:
            return
        if rec is None:
            self.statusBar().showMessage("These results come from an earlier version that did not record their set-up: "
                                         "run the study again if it was changed since.", 20000)
        elif rec.get("cross"):
            self.cross = tuple(rec["cross"])

    def _cross_ready(self):
        if self.res is not None and self.cross and self.cross[0] != "running":
            self._write_setup()
        if self.results_panel is not None and hasattr(self.results_panel, "set_cross"):
            self.results_panel.set_cross(self.cross)
        cb = getattr(self, "_queue_cb", None)
        if cb and self.cross and self.cross[0] != "running":
            status, _rows, worst, msg = self.cross
            cb(status, f"largest difference {worst * 100:.2g} %" if status in ("verified", "disagree") else str(msg))

    def _setup_key(self):
        """The set-up as text: results are cleared only when it really changed (OK on an unchanged panel kept them)."""
        import dataclasses
        import json as _json
        try:
            return _json.dumps(dataclasses.asdict(self.study), sort_keys=True, default=str)
        except Exception:  # noqa: BLE001
            return None

    def _load_results(self, quiet=False):
        self._res_key = self._setup_key()
        try:
            self.res = results.Results(self.workdir(), self.study)
        except Exception as e:  # noqa: BLE001
            self.res = None
            if not quiet:
                QMessageBox.warning(self, APP, f"Could not read results: {e}")
        if self.res is not None and self.plan is None and self.tess is not None:
            self.plan = self.plan_preview()
        self._rebuild_tree()

    def show_results(self):
        if self.res is None:
            QMessageBox.information(self, APP, "No results yet - run the study first.")
            return
        self.close_panel()
        if self.results_panel is None:
            rp = ResultsPanel(self, self.res, self.plan)
            rp.closed.connect(self.close_results)
            self.results_panel = rp
            self.left.addWidget(rp)
            if getattr(self, "cross", None):
                rp.set_cross(self.cross)
        self.left.setCurrentWidget(self.results_panel)

    def close_results(self, *_):
        if self.results_panel is not None:
            self.results_panel.cleanup()
            self.left.removeWidget(self.results_panel)
            self.results_panel.deleteLater()
            self.results_panel = None
            self.left.setCurrentWidget(self.tree)
            self.redraw(reset=False)

    def open_results_folder(self):
        if self.study:
            os.makedirs(self.workdir(), exist_ok=True)
            os.startfile(self.workdir())

    # ================================================================== report
    def make_report(self):
        if self.res is None:
            QMessageBox.information(self, APP, "Run the study first.")
            return
        st, r = self.study, self.res
        rep = os.path.join(self.workdir(), "report")
        os.makedirs(rep, exist_ok=True)
        shots = []
        rp_was = self.results_panel is not None
        self.show_results()
        rp = self.results_panel
        for mode, field, fname in (("cut", "U", "velocity_cut"), ("cut", "p", "pressure_cut"),
                                   ("traj", "U", "trajectories"), ("surface", "p", "surface_pressure")):
            for b in rp.mode.buttons():
                if b.property("key") == mode:
                    b.setChecked(True)
            i = rp.field.findData(field)
            if i < 0:
                continue
            rp.field.setCurrentIndex(i)
            rp.redraw()
            QApplication.processEvents()
            p = os.path.join(rep, fname + ".png")
            self.viewer.screenshot(p)
            shots.append((fname.replace("_", " ").capitalize(), fname + ".png"))
        # convergence graph
        try:
            from matplotlib.figure import Figure
            from matplotlib.backends.backend_agg import FigureCanvasAgg
            from .results_ui import goal_series
            fig = Figure(figsize=(9, 3.4), tight_layout=True)
            FigureCanvasAgg(fig)
            a1, a2 = fig.add_subplot(121), fig.add_subplot(122)
            for k, v in r.residuals.items():
                if k != "Time":
                    a1.semilogy(r.residuals["Time"], v, label=k)
            a1.set_title("Residuals")
            if a1.lines:
                a1.legend(fontsize=7)
            else:
                a1.text(0.5, 0.5, "Explicit density-based solver: no residuals.\nConvergence is judged by the goals.",
                        ha="center", va="center", transform=a1.transAxes, fontsize=8)
            a1.grid(True, which="both", alpha=0.3)
            for name, (it, vals) in goal_series(r):
                a2.plot(it, vals, label=name)
            a2.set_title("Goals / final value")
            a2.grid(True, alpha=0.3)
            if a2.lines:
                a2.legend(fontsize=7)
            fig.savefig(os.path.join(rep, "convergence.png"), dpi=110)
            conv = True
        except Exception:  # noqa: BLE001
            conv = False
        fl = st.fluid_obj()
        goals = "".join(f"<tr><td>{html.escape(n)}</td><td style='text-align:right'>{v:.5g}</td><td>{u}</td></tr>"
                        for n, v, u in r.goal_table(self.plan))
        bcs = "".join(f"<tr><td>{html.escape(b.name)}</td><td>{model.BC_TYPES[b.kind][0]}</td>"
                      f"<td>{b.value:g} {model.bc_info(b.kind, self.study)[1]}</td><td>{len(b.faces)}</td></tr>"
                      for b in st.boundaries)
        pl = self.plan or {}
        ext = ""
        if st.type == "external":
            e = st.external
            ext = (f"<p>Free stream {e.speed:g} m/s along {e.direction}; domain {e.upstream:g} lengths upstream, "
                   f"{e.downstream:g} downstream, {e.sides:g} to the sides.</p>")
        imgs = "".join(f"<h3>{t}</h3><img src='{f}' style='width:100%;max-width:1100px'>" for t, f in shots)
        esi = bool(foam.esi_env(foam.find_install()))
        if st.gas.enabled:
            from .. import gas as _gas
            gs = _gas.state(st)
            study_line = (f"{model.ANALYSIS_TYPES[st.type][0]}, steady, compressible ideal gas without friction "
                          f"(Euler equations). Reference Mach number {pl.get('mach', float('nan')):.3g}.")
            fluid_line = (f"Gas: ratio of specific heats {gs['gamma']:g}, gas constant {gs['R']:g} J/(kg K), "
                          f"temperature {gs['T']:g} K, pressure {gs['p']:g} Pa absolute (density {gs['rho']:.4g} kg/m³, "
                          f"speed of sound {gs['a']:.1f} m/s). Pressures in this report are absolute.")
            walls_line = "All other faces: frictionless walls."
            limits = ("Inviscid ideal gas: no wall friction, no boundary layers, no heat transfer, no separation "
                      "caused by friction. Use the results for pressures, shock positions, Mach numbers, mass flow "
                      "and pressure (wave) forces. Verification: oblique shock on a 10 degree ramp at Mach 2, a Laval "
                      "nozzle (fully expanded and with a normal shock) and a cone at Mach 2 match the exact solutions "
                      "within about 1 % on OpenFOAM v2412 and on SU2.")
        else:
            study_line = (f"{model.ANALYSIS_TYPES[st.type][0]}, steady, incompressible, isothermal. "
                          f"Flow regime: {pl.get('regime', '?')} (Reynolds number {pl.get('Re', float('nan')):.4g}).")
            fluid_line = (f"Fluid: {html.escape(fl.name)} - density {fl.density:g} kg/m³, {fluids.MODELS[fl.model]}"
                          + ("" if not fl.newtonian else f", viscosity {fl.viscosity:g} Pa·s") + ".")
            walls_line = "All other faces: no-slip walls."
            limits = ("Steady incompressible isothermal flow only (no heat transfer, no free surface). Verification "
                      "status: internal laminar Newtonian and power-law pipe flow match closed-form solutions within "
                      "0.3 % (pressure gradient); "
                      + ("external drag on a sphere at Re = 100 is within about 3 % of published values."
                         if esi else "external drag on a sphere at Re = 100 is 11-14 % above published values with "
                         "OpenFOAM 13 alone, so treat external drag/lift as approximate (install OpenFOAM v2412)."))
        cross_html = ""
        cr = getattr(self, "cross", None)
        if cr and cr[0] in ("verified", "disagree"):
            rows_c = "".join(
                f"<tr><td>{html.escape(k)}</td><td style='text-align:right'>{'-' if a is None else f'{a:.5g}'}</td>"
                f"<td style='text-align:right'>{'-' if b is None else f'{b:.5g}'}</td>"
                f"<td style='text-align:right'>{'-' if sp is None else f'{sp * 100:.2f} %'}</td></tr>"
                for k, a, b, sp in cr[1])
            col = "#1e7d32" if cr[0] == "verified" else "#b00020"
            word = "VERIFIED" if cr[0] == "verified" else "NOT VERIFIED - the two solvers disagree"
            cross_html = (f"<h2>Second solver (SU2)</h2><p style='color:{col}'><b>{word}</b> (largest difference "
                          f"{cr[2] * 100:.2f} %).</p><table><tr><th>Result</th><th>OpenFOAM</th><th>SU2</th>"
                          f"<th>Difference</th></tr>{rows_c}</table>")
        elif cr:
            cross_html = f"<h2>Second solver (SU2)</h2><p class='warn'>Not cross-checked: {html.escape(str(cr[3]))}</p>"
        doc = f"""<!DOCTYPE html><html><head><meta charset='utf-8'><title>{html.escape(st.name)} - FlowStudio report</title>
<style>body{{font-family:Segoe UI,Arial;margin:30px;color:#1d232b}}table{{border-collapse:collapse}}
td,th{{border:1px solid #ccd;padding:4px 8px}}th{{background:#eef1f5}}.warn{{color:#7a4b00}}</style></head><body>
<h1>{html.escape(st.name)}</h1><p>FlowStudio {__version__}, {html.escape(foam.describe(foam.find_install()))},
{time.strftime('%Y-%m-%d %H:%M')}</p>
<h2>Study</h2><p>{study_line}</p>
<p>{fluid_line}</p>{ext}
<h2>Boundary conditions</h2><table><tr><th>Name</th><th>Type</th><th>Value</th><th>Faces</th></tr>{bcs}</table>
<p>{walls_line}</p>
<h2>Mesh and solution</h2><p>{r.n_cells:,} cells (level {st.mesh.level}, cell size {pl.get('cell_mm', 0):.3g} mm),
{r.iterations} iterations.</p>{f"<p class='warn'><b>{html.escape(r.unsettled)}</b></p>" if r.unsettled else ""}
<h2>Goals</h2><table><tr><th>Goal</th><th>Value</th><th>Unit</th></tr>{goals}</table>
{cross_html}
{"<h2>Convergence</h2><img src='convergence.png' style='width:100%;max-width:1000px'>" if conv else ""}
<h2>Plots</h2>{imgs}
<h2>Limits</h2><p class='warn'>{limits}</p>
</body></html>"""
        out = os.path.join(rep, "report.html")
        with open(out, "w", encoding="utf-8") as fh:
            fh.write(doc)
        if not rp_was:
            self.close_results()
        self.log(f"Report: {out}")
        os.startfile(out)

    # ================================================================== files
    def _maybe_save(self):
        if not self.dirty or self.study is None:
            return True
        r = QMessageBox.question(self, APP, "Save changes to the current study?",
                                 QMessageBox.Save | QMessageBox.Discard | QMessageBox.Cancel)
        if r == QMessageBox.Cancel:
            return False
        if r == QMessageBox.Save:
            return self.save_project()
        return True

    def save_project(self):
        if self.study is None:
            return False
        if not self.project_path:
            return self.save_as()
        self.study.save(self.project_path)
        self.dirty = False
        self.setWindowTitle(f"{APP} - {os.path.basename(self.project_path)} - {self.study.name}")
        self.statusBar().showMessage(f"Saved {self.project_path}")
        return True

    def save_as(self):
        if self.study is None:
            return False
        base = os.path.join(os.path.expanduser("~"), "Documents", "FlowStudio Projects")
        os.makedirs(base, exist_ok=True)
        p, _ = QFileDialog.getSaveFileName(self, "Save study", os.path.join(base, self.study.name + ".flow"),
                                           "FlowStudio (*.flow)")
        if not p:
            return False
        old = self.workdir() if self.res else None
        self.project_path = p
        if old and os.path.isdir(old) and os.path.abspath(old) != os.path.abspath(self.workdir()):
            import shutil
            shutil.copytree(old, self.workdir(), dirs_exist_ok=True)
        return self.save_project()

    def open_project(self, path=None):
        if self._busy() or not self._maybe_save():
            return
        if not path:
            path, _ = QFileDialog.getOpenFileName(self, "Open study", os.path.join(os.path.expanduser("~"), "Documents",
                                                  "FlowStudio Projects"), "FlowStudio (*.flow)")
        if not path:
            return
        try:
            st = model.Study.load(path)
        except Exception as e:  # noqa: BLE001
            QMessageBox.warning(self, APP, f"Could not open {path}:\n{e}")
            return
        self.close_results()
        self.close_panel()
        self.study, self.project_path, self.res, self.plan = st, path, None, None
        self.dirty = False
        self.cross = None
        self.load_geometry(then=self._load_saved_results)
        self.setWindowTitle(f"{APP} - {os.path.basename(path)} - {st.name}")

    def load_example(self, kind):
        if self._busy() or not self._maybe_save():
            return
        self.cross = None
        st = model.Study()
        if kind in ("pipe", "blood"):
            st.name = "Pipe flow" if kind == "pipe" else "Blood flow"
            st.type = "internal"
            st.geometry = model.Geometry(kind="cylinder", dims={"r": 5, "h": 150})
            st.fluid = fluids.get("Water (20 °C)" if kind == "pipe" else "Blood (Carreau, Cho & Kensey 1991)").to_dict()
            st.mesh.level = 3
            speed = 0.1 if kind == "pipe" else 0.2
        elif kind in ("ramp", "nozzle"):
            import subprocess
            from .. import gas as _gas
            st.name = "Supersonic ramp" if kind == "ramp" else "Laval nozzle"
            st.type = "internal"
            st.gas = model.GasSettings(enabled=True)
            st.fluid = fluids.get("Air (20 °C, 1 atm)").to_dict()
            exd = os.path.join(os.path.expanduser("~"), "Documents", "FlowStudio Projects", "Examples")
            os.makedirs(exd, exist_ok=True)
            step = os.path.join(exd, f"{kind}.step")
            p = subprocess.run([sys.executable, "-m", "flowstudio.gas", kind, step], capture_output=True, text=True,
                               cwd=os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))),
                               creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
            if p.returncode != 0 or not os.path.isfile(step):
                QMessageBox.warning(self, APP, "Could not build the example geometry:\n" + (p.stderr or p.stdout)[-800:])
                return
            st.geometry = model.Geometry(kind="file", path=step)
            st.mesh.cell_size_mm = 1.5 if kind == "ramp" else 1.2
            st.solve.max_iterations = 8000
        else:
            st.name, st.type = "Sphere in water", "external"
            st.geometry = model.Geometry(kind="sphere", dims={"r": 10})
            st.fluid = fluids.get("Water (20 °C)").to_dict()
            st.external = model.ExternalFlow(direction=[1, 0, 0], speed=0.005)
            st.mesh.level = 4
        self.close_results()
        self.close_panel()
        self.study, self.res, self.plan = st, None, None
        ex = os.path.join(os.path.expanduser("~"), "Documents", "FlowStudio Projects", "Examples")
        os.makedirs(ex, exist_ok=True)
        self.project_path = os.path.join(ex, st.name.replace(" ", "_") + ".flow")

        def setup():
            if kind == "ramp":
                from .. import gas as _g
                r, t = _g.RAMP, self.tess
                st.boundaries = [
                    model.Boundary("inlet_velocity", [t.find_face([0, r["ly"] / 2, r["lz"] / 2])],
                                   round(2.0 * _g.state(st)["a"], 1), "Inlet"),
                    model.Boundary("outlet_supersonic", [t.find_face([r["lx"], 0.6 * r["ly"], r["lz"] / 2])], 0.0, "Outlet")]
            elif kind == "nozzle":
                from .. import gas as _g
                t = self.tess
                st.boundaries = [model.Boundary("inlet_total", [t.find_face([0, 5, 0])], 300000.0, "Inlet"),
                                 model.Boundary("outlet_supersonic", [t.find_face([_g.NOZZLE["length"], 5, 0])], 0.0,
                                                "Outlet")]
            elif st.type == "internal":
                t = self.tess
                st.boundaries = [model.Boundary("inlet_velocity", [t.find_face([0, 0, 0])], speed, "Inlet"),
                                 model.Boundary("outlet_pressure", [t.find_face([0, 0, 150])], 0.0, "Outlet")]
            self.study.save(self.project_path)
            self.dirty = False
            self._rebuild_tree()
            self.redraw(reset=True)
        self.load_geometry(then=setup)

    def closeEvent(self, e):
        if self.is_running():
            if QMessageBox.question(self, APP, "A run is in progress. Stop it and exit?") != QMessageBox.Yes:
                e.ignore()
                return
            self.stop_run()
        if not self._maybe_save():
            e.ignore()
            return
        self.viewer.close()
        e.accept()


def apply_light_theme(app):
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
    apply_light_theme(app)
    from PySide6.QtGui import QIcon
    ico = os.path.join(os.path.dirname(os.path.abspath(__file__)), "flowstudio.ico")
    if os.path.exists(ico):
        app.setWindowIcon(QIcon(ico))
    if sys.platform == "win32":
        try:
            import ctypes
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("FlowStudio.App")
        except Exception:  # noqa: BLE001
            pass
    w = MainWindow()
    w.show()
    if len(sys.argv) > 1 and sys.argv[1].lower().endswith(".flow") and os.path.exists(sys.argv[1]):
        w.open_project(sys.argv[1])

    try:                                    # the same hook as SolverStudio: a report file and a plain message
        from solverstudio.gui import crash
        crash.install(w, app)
    except ImportError:                     # FlowStudio on its own: the reason, no traceback
        def excepthook(t, v, tb):
            w.log(f"Unexpected error: {t.__name__}: {v}")
            QMessageBox.critical(w, APP, f"Something went wrong: {v}\n\nYour study is still open.")
        sys.excepthook = excepthook
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
