"""SolverStudio main window: SOLIDWORKS-Simulation-style study tabs, one per study, each run on
several independent solvers where available."""
from __future__ import annotations

import os
import sys
import time

from PySide6.QtCore import Qt, QSize, QTimer, QThread, Signal
from PySide6.QtGui import QFont, QAction
from PySide6.QtWidgets import (
    QApplication, QMainWindow, QTabWidget, QWidget, QVBoxLayout, QLabel, QDialog, QGridLayout, QToolButton,
    QGroupBox, QHBoxLayout, QMessageBox, QTableWidget, QTableWidgetItem, QHeaderView, QAbstractItemView,
    QPushButton, QProgressDialog, QPlainTextEdit,
)

from .. import __version__
from impactstudio.gui.icons import icon
from . import crash

APP = "SolverStudio"
BASE = os.path.join(os.path.expanduser("~"), "Documents", "SolverStudio Projects")

# (group, key, label, icon, status) - status None = available, else why not
CATALOG = [
    ("Structural", "static", "Static", "load", None),
    ("Structural", "frequency", "Frequency", "graph", None),
    ("Structural", "dynamic", "Dynamics over time (transient response)", "graph", None),
    ("Structural", "harmonic", "Harmonic / random vibration (frequency response, PSD)", "graph", None),
    ("Structural", "shock", "Response spectrum (shock / seismic base excitation, SRSS / CQC)", "graph", None),
    ("Structural", "buckling", "Buckling", "pressure", None),
    ("Structural", "shell", "Shells: thin parts (sheet metal, walls) - static, frequency, buckling", "material", None),
    ("Structural", "thermal", "Thermal", "settings", None),
    ("Structural", "electronics", "Electronics cooling (boards, components, heat sinks)", "settings", None),
    ("Impact / Explicit", "impact", "Drop Test / Impact / Crush", "drop", None),
    ("Fluid Flow", "flow", "Flow Simulation (internal / external)", "velocity", None),
    ("Fluid Flow", "flutter", "Flutter: an elastic flap vibrating in the flow (2-D transient fluid-structure "
     "interaction)", "velocity", None),
    ("Manufacturing", "manufacturing", "Manufacturing: casting solidification, welding, additive (layer by layer), "
     "sheet-forming springback", "graph", None),
    ("Nonlinear", "nonlinear", "Nonlinear (plasticity, large deflection)", "contact", None),
    ("Nonlinear", "contact", "Contact between parts", "contact", None),
    ("Nonlinear", "fatigue", "Fatigue (S-N)", "graph", None),
    ("Nonlinear", "creep", "Creep over time (Norton, high temperature)", "graph", None),
    ("Nonlinear", "composite", "Composites (orthotropic)", "material", None),
    ("Nonlinear", "composite_damage", "Composite damage (Hashin / Puck, ply discount, continuum damage: first-ply and "
     "ultimate load)", "material", None),
    ("Particles", "dem", "Granular (DEM)", "body", None),
    ("Particles", "sph", "Free surface / dam break (SPH, 2-D)", "velocity", None),
    ("Particles", "sph3d", "Free surface 3-D on CAD (SPH, graphics card): water, moving and floating bodies",
     "velocity", None),
    ("Electromagnetics", "magnet", "Permanent magnets (NdFeB, SmCo, ferrite, AlNiCo): field and gauss", "magnet", None),
    ("Electromagnetics", "magnetics", "Magnetics: coil / solenoid, iron core", "settings", None),
    ("Electromagnetics", "electric", "Electric current / electrostatics", "settings", None),
    ("Electromagnetics", "em_cavity", "RF cavity resonances", "settings", None),
    ("Electromagnetics", "fullwave", "Full-wave EM on any CAD shape (S-parameters, resonances with Q, far field, RCS)",
     "settings", None),
    ("Electromagnetics", "mag3d", "Magnetostatics on any CAD shape (3-D, with air: magnets, coils, iron; B, force, "
     "energy)", "magnet", None),
    ("Electromagnetics", "piezo", "Piezoelectric / pyroelectric", "settings", None),
    ("Electromagnetics", "antenna", "Antennas (dipole, monopole, loop, Yagi-Uda: impedance, gain, pattern)", "settings",
     None),
    ("Electromagnetics", "rf_wall", "Radio through a wall (Wi-Fi / phone signal loss)", "settings", None),
    ("Waves", "acoustic", "Acoustic modes (rooms, ducts)", "graph", None),
    ("Waves", "acoustic_harm", "Acoustic response (driven sweep)", "graph", None),
    ("Waves", "vibroacoustic", "Vibro-acoustics: sound coupled to structure (cavities, plates, radiation)", "velocity",
     None),
    ("Waves", "optics", "Optics / lens ray tracing", "probe", None),
    ("Waves", "illumination", "Illumination: lamps (lumens), mirrors, lenses -> lux", "light", None),
    ("Systems", "combustion", "Combustion", "warning", None),
    ("Systems", "multibody", "Mechanisms (multibody)", "settings", None),
    ("Systems", "rotor", "Rotor dynamics", "settings", None),
    ("Systems", "battery", "Batteries", "settings", None),
    ("Systems", "radiation", "Radiation shielding (gamma rays or neutrons; layered slab or point source)", "warning",
     None),
    ("Systems", "corrosion", "Corrosion over the years (ISO 9223 / 9224)", "warning", None),
    ("Systems", "optimise", "Design optimisation", "graph", None),
]


# Coupled (multiphysics) studies: the physics a user can tick, and the chains that exist.
# COUPLINGS: selection -> (study key or None if not built yet, description shown in the chooser)
# short titles for the New Study buttons (the catalogue's full description is each button's tooltip): long titles
# were cut off in the middle ("Flutter: an elastic flap vibrating in ...", seen 2026-12-24)
SHORT_TITLE = {
    "harmonic": "Harmonic / random vibration (PSD)",
    "shock": "Response spectrum (shock, seismic)",
    "shell": "Shells and frames (sheet, weldments)",
    "electronics": "Electronics cooling (boards, heat sinks)",
    "flutter": "Flutter (elastic flap in a flow, 2-D)",
    "manufacturing": "Casting, welding, additive, forming",
    "creep": "Creep over time (Norton)",
    "composite_damage": "Composite damage (progressive)",
    "sph3d": "Free surface 3-D on CAD (SPH)",
    "magnet": "Permanent magnets (field, gauss)",
    "fullwave": "Full-wave EM on CAD (S-params, RCS)",
    "mag3d": "Magnetostatics 3-D on CAD",
    "antenna": "Antennas (dipole, monopole, loop, Yagi)",
    "rf_wall": "Radio through a wall (signal loss)",
    "vibroacoustic": "Vibro-acoustics (sound + structure)",
    "illumination": "Illumination (lamps, mirrors, lenses)",
    "radiation": "Radiation shielding (gamma, neutrons)",
    "corrosion": "Corrosion over the years (ISO 9224)",
}

COUPLED_PHYSICS = [("thermal", "Thermal"), ("stress", "Stress (static)"), ("electric", "Electric current"),
                   ("flow", "Fluid flow"), ("frequency", "Frequency")]
COUPLINGS = {
    frozenset({"thermal", "stress"}): ("thermal_stress", "Thermal -> stress: the temperature field drives thermal "
                                                         "expansion. 3 solvers, each runs both stages."),
    frozenset({"electric", "thermal", "stress"}): ("thermal_stress", "Electric -> thermal -> stress (Joule heating): "
                                                                     "add Voltage / Current loads; the current's heat "
                                                                     "drives the temperature, then the stress. 3 solvers. "
                                                                     "Two-way (resistivity, conductivity, E, expansion "
                                                                     "changing with T; over time; deformed shape): "
                                                                     "Thermal Properties - scikit-fem + Elmer."),
    frozenset({"flow", "stress"}): ("flow_structure", "Flow -> structure: run a Flow study first, then this static "
                                                      "study reads its wall pressure (Flow Pressure). 3 solvers."),
    frozenset({"stress", "frequency"}): ("prestress_frequency", "Static -> frequency: natural frequencies of the "
                                                                "loaded part (stress stiffening). 2 solvers."),
}


def _has_icon(name):
    try:
        return not icon(name).isNull()
    except Exception:  # noqa: BLE001
        return False


class NewStudyDialog(QDialog):
    """Study-type chooser. The list is in a scroll area and the dialog is sized to the screen it opens on,
    so every entry is reachable on any display size / scaling (it used to run off the bottom of the screen)."""

    def __init__(self, parent):
        super().__init__(parent)
        self.setWindowTitle("New Study")
        self.setWindowIcon(icon("study"))
        self.setSizeGripEnabled(True)
        outer = QVBoxLayout(self)
        outer.addWidget(QLabel("<b>Choose a study type.</b> Each study runs on every installed solver for its type "
                               "and the answers are compared."))
        from PySide6.QtWidgets import QScrollArea, QFrame, QSizePolicy, QDialogButtonBox
        body = QWidget()
        lay = QVBoxLayout(body)
        lay.setContentsMargins(4, 4, 4, 4)
        groups = {}
        for grp, key, label, ic, status in CATALOG:
            if grp not in groups:
                g = QGroupBox(grp)
                gl_ = QGridLayout(g)
                gl_.setContentsMargins(8, 6, 8, 8)
                gl_.setSpacing(6)
                for c in range(3):
                    gl_.setColumnStretch(c, 1)
                groups[grp] = gl_
                lay.addWidget(g)
            gl = groups[grp]
            b = QToolButton()
            b.setIcon(icon(ic))
            b.setIconSize(QSize(28, 28))
            b.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
            b.setText(SHORT_TITLE.get(key, label) + ("" if status is None else chr(10) + "(not available)"))
            b.setToolTip(label if status is None else label + chr(10) + chr(10) + "Not available: " + status)
            b.setEnabled(status is None)
            b.setMinimumWidth(240)
            b.setMinimumHeight(44)
            b.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
            b.clicked.connect(lambda _=False, k=key: self._pick(k))
            n = gl.count()
            gl.addWidget(b, n // 3, n % 3)
        # ---- coupled (multiphysics) studies: tick the physics, the app offers the chains it can solve and check
        from PySide6.QtWidgets import QCheckBox
        cg = QGroupBox("Coupled study (multiphysics) - tick the physics to combine")
        cl = QVBoxLayout(cg)
        row = QHBoxLayout()
        self._phys = {}
        for key, lab in COUPLED_PHYSICS:
            c = QCheckBox(lab)
            c.toggled.connect(self._coupled_changed)
            row.addWidget(c)
            self._phys[key] = c
        row.addStretch(1)
        cl.addLayout(row)
        row2 = QHBoxLayout()
        self._coupled_lab = QLabel("")
        self._coupled_lab.setWordWrap(True)
        self._coupled_btn = QPushButton("Create coupled study")
        self._coupled_btn.clicked.connect(self._pick_coupled)
        row2.addWidget(self._coupled_lab, 1)
        row2.addWidget(self._coupled_btn)
        cl.addLayout(row2)
        lay.addWidget(cg)
        self._coupled_changed()
        lay.addStretch(1)
        sc = QScrollArea()
        sc.setWidgetResizable(True)
        sc.setFrameShape(QFrame.NoFrame)
        sc.setHorizontalScrollBarPolicy(Qt.ScrollBarAsNeeded)
        sc.setWidget(body)
        outer.addWidget(sc, 1)
        bb = QDialogButtonBox(QDialogButtonBox.Cancel)
        bb.rejected.connect(self.reject)
        outer.addWidget(bb)
        self.choice = None
        # size: as large as the content needs, but never beyond 90 % of the screen the parent is on
        scr = (parent.screen() if parent is not None else None) or QApplication.primaryScreen()
        av = scr.availableGeometry()
        want = body.sizeHint()
        w = min(max(want.width() + 60, 960), int(av.width() * 0.9))
        h = min(want.height() + 120, int(av.height() * 0.9))
        self.resize(w, h)
        self.move(av.x() + (av.width() - w) // 2, av.y() + (av.height() - h) // 2)

    def _pick(self, k):
        self.choice = k
        self.accept()

    def _coupled_key(self):
        sel = frozenset(k for k, c in self._phys.items() if c.isChecked())
        return sel, COUPLINGS.get(sel)

    def _coupled_changed(self, *_):
        sel, hit = self._coupled_key()
        if not sel:
            self._coupled_lab.setText("<span style='color:#555'>Available chains: " + "; ".join(
                " + ".join(dict(COUPLED_PHYSICS)[k] for k, _ in COUPLED_PHYSICS if k in s) for s, v in COUPLINGS.items()
                if v[0]) + ".</span>")
            self._coupled_btn.setEnabled(False)
        elif hit is None:
            self._coupled_lab.setText("<span style='color:#b26a00'>This combination is not a supported chain.</span>")
            self._coupled_btn.setEnabled(False)
        else:
            key, text = hit
            self._coupled_lab.setText(("<b>" + text + "</b>") if key else
                                      f"<span style='color:#b26a00'>{text}</span>")
            self._coupled_btn.setEnabled(bool(key))

    def _pick_coupled(self):
        sel, hit = self._coupled_key()
        if hit and hit[0]:
            self._pick(hit[0])


def _warm_imports():
    """Import the study windows (and with them VTK, pyvista, matplotlib) in the background while the user is still
    choosing a study. The first study used to freeze the window for 2-7 s while they loaded (found by
    tests/gui_abuse_all.py: 2.3 s on 'create', cProfile: 7.2 s of imports on a cold start)."""
    import importlib
    for m in ("solverstudio.gui.structural_ws", "solverstudio.gui.param_ws", "solverstudio.gui.param_domains",
              "solverstudio.gui.dem_ws", "solverstudio.gui.illum_ws", "flowstudio.gui.main", "impactstudio.gui.main"):
        try:
            importlib.import_module(m)
        except Exception:  # noqa: BLE001 - the study's own import reports the problem when it is opened
            pass
    # the slow "is it installed in WSL" checks (each starts a Linux program: seconds, far more on a busy PC) are
    # asked here, once, so the window finds the answers ready. Found by tests/gui_abuse_all.py: the first Run of a
    # Free surface study asked them in the window's thread and froze it for 6.4 s.
    try:
        from ..modules.sph import core as sph_core
        sph_core.available()
    except Exception:  # noqa: BLE001
        pass
    try:
        from ..modules.structural import solvers as struct_solvers
        struct_solvers.available("static")
    except Exception:  # noqa: BLE001
        pass


class Banner(QWidget):
    """Wraps a workspace with a status line about cross-checking."""

    def __init__(self, inner, text, color):
        super().__init__()
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.setSpacing(0)
        lab = QLabel(text)
        lab.setWordWrap(True)
        lab.setStyleSheet(f"background:{color};color:white;padding:4px 10px;font-weight:bold;")
        lay.addWidget(lab)
        lay.addWidget(inner, 1)
        self.inner = inner


class MainWindow(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(APP)
        av = QApplication.primaryScreen().availableGeometry()
        self.resize(min(1600, int(av.width() * 0.92)), min(960, int(av.height() * 0.9)))
        self.tabs = QTabWidget()
        self.tabs.setTabPosition(QTabWidget.South)
        self.tabs.setTabsClosable(True)
        self.tabs.tabCloseRequested.connect(self.user_close_tab)
        self.tabs.currentChanged.connect(lambda _i: crash.refresh_studies())
        self.setCentralWidget(self.tabs)
        m = self.menuBar().addMenu("&File")
        a = QAction(icon("study"), "New Study...", self)
        a.setShortcut("Ctrl+N")
        a.triggered.connect(self.new_study)
        m.addAction(a)
        a = QAction(icon("open"), "Open Study...", self)
        a.setShortcut("Ctrl+O")
        a.setToolTip("Open a study file (SolverStudio *.ssproj, Flow *.flow, Impact *.impact)")
        a.triggered.connect(lambda: self.open_study())
        m.addAction(a)
        self._recent_menu = m.addMenu("Recent Studies")
        self._recent_menu.aboutToShow.connect(self._fill_recent)
        m.addSeparator()
        a = QAction(icon("save") if _has_icon("save") else icon("study"), "Save Study", self)
        a.setShortcut("Ctrl+S")
        a.setToolTip("Save the study shown to its file (asks for a file the first time)")
        a.triggered.connect(lambda: self.save_study())
        m.addAction(a)
        a = QAction("Save Study As...", self)
        a.setShortcut("Ctrl+Shift+S")
        a.triggered.connect(lambda: self.save_study(as_new=True))
        m.addAction(a)
        a = QAction("Close Study", self)
        a.setShortcut("Ctrl+W")
        a.triggered.connect(lambda: self.user_close_tab(self.tabs.currentIndex()) if self.tabs.count() else None)
        m.addAction(a)
        m.addSeparator()
        m.addAction(QAction("Exit", self, triggered=self.user_exit))
        self.setAcceptDrops(True)                # a study file dropped on the window opens it
        self.tabs.currentChanged.connect(lambda _i: self._update_title())
        s = self.menuBar().addMenu("&Study")
        a = QAction(icon("run"), "Run This Study", self)
        a.setShortcut("F5")
        a.setToolTip("Runs the study shown (its Run button)")
        a.triggered.connect(lambda: self.run_current())
        s.addAction(a)
        a = QAction(icon("run"), "Run All Studies (one after another)", self)
        a.setShortcut("Ctrl+Shift+R")
        a.setToolTip("Runs every open study in turn (structural types, Flow, Impact, Granular, Free surface), unattended, "
                     "and lists the outcome of each")
        a.triggered.connect(lambda: self.run_all())
        s.addAction(a)
        a = QAction(icon("run"), "Run All Studies, Two at a Time", self)
        a.setToolTip("Runs every open study, two side by side: faster on a PC with spare cores and memory (each study "
                     "still uses several solvers). Same results as one after another.")
        a.triggered.connect(lambda: self.run_all(parallel=2))
        s.addAction(a)
        s.addSeparator()
        a = QAction(icon("graph"), "Design Study (sweep a parameter / find a value)...", self)
        a.setToolTip("Runs the study shown once per value of a load, material property, thickness, dimension or "
                     "element size - every solver each time - and tabulates the results with each row's verdict")
        a.triggered.connect(lambda: self.design_study())
        s.addAction(a)
        a = QAction(icon("open"), "Replace CAD File (keep loads and fixtures)...", self)
        a.setToolTip("Use a new version of the part's CAD file: every load, fixture and other face pick is carried "
                     "over by matching the faces; you are told what moved and what was lost")
        a.triggered.connect(lambda: self.replace_cad())
        s.addAction(a)
        s.addSeparator()
        a = QAction(icon("stop"), "Stop This Study's Run", self)
        a.setShortcut("Shift+F5")
        a.setToolTip("Stops the run of the study shown: ends the solver processes this study started (nothing else)")
        a.triggered.connect(lambda: self.stop_current())
        s.addAction(a)
        a = QAction(icon("stop"), "Stop All Runs", self)
        a.setToolTip("Stops Run All (nothing more is started) and every study that is running; only the processes this "
                     "program started for them are ended")
        a.triggered.connect(lambda: self.stop_all())
        s.addAction(a)
        self._queue = None
        self.recovery = None                      # autosave / recovery (recovery.Recovery), set by main()
        self._autosave_timer = None
        self.queue_rows = []                      # outcome of the last Run All: (study, status, detail, seconds)
        t = self.menuBar().addMenu("&Tools")
        a = QAction(icon("measure"), "Measure...", self)
        a.setShortcut("Ctrl+Shift+M")
        a.setToolTip("Distances between points and faces, face areas (the current study's 3-D view)")
        a.triggered.connect(lambda: self.measure())
        t.addAction(a)
        a = QAction(icon("mass"), "Mass Properties...", self)
        a.setToolTip("Mass, volume, centre of mass and moments of inertia with the materials applied")
        a.triggered.connect(lambda: self.mass_properties())
        t.addAction(a)
        h = self.menuBar().addMenu("&Help")
        a = QAction("Getting Started", self)
        a.setShortcut("F1")
        a.triggered.connect(lambda: self.user_guide())
        h.addAction(a)
        h.addSeparator()
        # through a lambda: 'triggered' hands its 'checked' flag (False) to a slot that takes an argument, which
        # solver_status would read as show=False - the menu item then built the dialog and never showed it
        h.addAction(QAction("Solvers and verification status", self, triggered=lambda: self.solver_status()))
        h.addAction(QAction("Install the Windows solver pack (every solver, no WSL)...", self,
                            triggered=lambda: self.windows_pack()))
        h.addAction(QAction("Install the solver pack (Linux solvers)...", self,
                            triggered=lambda: self.solver_pack(ask=True)))
        h.addAction(QAction("About", self, triggered=lambda: QMessageBox.about(
            self, APP, f"<h3>SolverStudio {__version__}</h3>One interface over open-source solvers. Every study type "
                       "is checked against published benchmarks, and results are cross-checked by independent "
                       "solvers where more than one is installed.<p>Free software under the GNU General Public "
                       "License, version 3 or (at your option) any later version (GPL-3.0-or-later). It comes with "
                       "NO WARRANTY. The licence text is in LICENSE next to the program and at "
                       "https://www.gnu.org/licenses/gpl-3.0.html; the source code is at "
                       "https://github.com/systemautom8/SolverStudio. Third-party components keep their own "
                       "licences (THIRD_PARTY_NOTICES.md).")))
        self._welcome()
        self.statusBar().showMessage("Ready")
        import threading
        self._warm = threading.Thread(target=_warm_imports, name="warm-up imports", daemon=True)
        self._warm.start()
        self._pack_thread = None
        if os.environ.get("SOLVERSTUDIO_BUNDLE") and not os.environ.get("SOLVERSTUDIO_NO_PACK_PROMPT"):
            QTimer.singleShot(2500, self._pack_check)

    def _welcome(self):
        from . import projects
        w = QWidget()
        v = QVBoxLayout(w)
        v.addStretch(1)
        t = QLabel("<h1>SolverStudio</h1><p>Structures, shells and frames, vibration, heat, fluid flow, impact, "
                   "manufacturing, particles, electromagnetics, light and more - on open-source solvers.<br>"
                   "Every result is cross-checked by independent solvers or exact answers.</p>")
        t.setAlignment(Qt.AlignCenter)
        t.setWordWrap(True)
        v.addWidget(t)
        row = QHBoxLayout()
        row.addStretch(1)
        for text, ic, slot in (("  New Study", "study", self.new_study), ("  Open Study...", "open", self.open_study)):
            b = QPushButton(icon(ic), text)
            b.setIconSize(QSize(40, 40))
            b.setFixedWidth(260)
            b.clicked.connect(lambda _=False, f=slot: f())
            row.addWidget(b)
        row.addStretch(1)
        v.addLayout(row)
        rec = projects.recent()
        if rec:
            lab = QLabel("<b>Recent studies</b>")
            lab.setAlignment(Qt.AlignCenter)
            v.addSpacing(18)
            v.addWidget(lab)
            for p in rec[:6]:
                b = QPushButton(f"{os.path.splitext(os.path.basename(p))[0]}   ({os.path.dirname(p)})")
                b.setFlat(True)
                b.setCursor(Qt.PointingHandCursor)
                b.setToolTip(p)
                b.setStyleSheet("QPushButton { color: #1565c0; text-align: center; } "
                                "QPushButton:hover { text-decoration: underline; }")
                b.clicked.connect(lambda _=False, q=p: self.open_study(q))
                v.addWidget(b, 0, Qt.AlignHCenter)
        v.addStretch(2)
        self.tabs.addTab(w, icon("study"), "Start")
        self._update_title()

    # ------------------------------------------------------------------ study files (projects.py)
    def _update_title(self):
        w = self.tabs.currentWidget() if hasattr(self, "tabs") else None
        inner = getattr(w, "inner", w)
        name = self.tabs.tabText(self.tabs.currentIndex()) if w is not None else ""
        f = getattr(inner, "_project_file", None) or getattr(inner, "project_path", None)
        title = APP if not name or name == "Start" else f"{name} - {APP}"
        if f:
            title = f"{name} ({os.path.basename(f)}) - {APP}"
        self.setWindowTitle(title)

    def _fill_recent(self):
        from . import projects
        m = self._recent_menu
        m.clear()
        rec = projects.recent()
        if not rec:
            a = m.addAction("(none yet)")
            a.setEnabled(False)
            return
        for p in rec:
            m.addAction(os.path.basename(p), lambda q=p: self.open_study(q)).setToolTip(p)

    def open_study(self, path=None):
        """File > Open Study: a SolverStudio study file, or a Flow / Impact project file. Returns the tab or None."""
        from PySide6.QtWidgets import QFileDialog
        from . import projects
        if not path:
            rec = projects.recent()
            start = os.path.dirname(rec[0]) if rec else projects.DEFAULT_DIR
            path, _ = QFileDialog.getOpenFileName(
                self, "Open study", start, "Studies (*.ssproj *.flow *.impact);;SolverStudio study (*.ssproj);;"
                                          "Flow study (*.flow);;Impact study (*.impact)")
        if not path:
            return None
        if not os.path.isfile(path):
            QMessageBox.warning(self, APP, f"{path} no longer exists.")
            projects.forget(path)
            return None
        for i in range(self.tabs.count()):           # already open: show it
            inner = getattr(self.tabs.widget(i), "inner", self.tabs.widget(i))
            f = getattr(inner, "_project_file", None) or getattr(inner, "project_path", None)
            if f and os.path.normcase(os.path.abspath(f)) == os.path.normcase(os.path.abspath(path)):
                self.tabs.setCurrentIndex(i)
                return self.tabs.widget(i)
        ext = os.path.splitext(path)[1].lower()
        try:
            if ext in (".flow", ".impact"):
                if ext == ".flow":
                    from flowstudio.gui import main as fm
                    w = fm.MainWindow()
                else:
                    from impactstudio.gui import main as im
                    im.MainWindow._welcome = lambda self: None
                    w = im.MainWindow()
                w.setWindowFlags(Qt.Widget)
                w.open_project(path)
                if getattr(w, "study", None) is None:
                    self._discard_window(w)
                    return None
                tab = self._add_flow_window(w) if ext == ".flow" else self._add_impact_window(w)
                projects.remember(path)
                return tab

            def ask_cad(old):
                from PySide6.QtWidgets import QFileDialog as _FD
                if QMessageBox.question(self, APP, f"The study's CAD file was not found:\n{old}\n\nLocate it?",
                                        QMessageBox.Yes | QMessageBox.Cancel, QMessageBox.Yes) != QMessageBox.Yes:
                    return ""
                q, _ = _FD.getOpenFileName(self, "Locate the CAD file", os.path.dirname(path),
                                           "CAD (*.step *.stp *.iges *.igs *.brep *.stl)")
                return q
            ws = projects.open_into(self, path, ask_cad=ask_cad)
        except ValueError as e:
            QMessageBox.warning(self, APP, str(e))
            return None
        except Exception:  # noqa: BLE001 - a file that cannot be opened is reported, never a crash
            rp = crash.report_exception("opening a study file")
            QMessageBox.warning(self, APP, f"{os.path.basename(path)} could not be opened. A report was saved to "
                                           f"{rp or crash.reports_dir()}.")
            return None
        self._update_title()
        self.statusBar().showMessage(f"Opened {path}", 10000)
        return ws

    def save_study(self, ws=None, as_new=False):
        """File > Save Study (As): the study shown (or `ws`) to its file. Returns the path, or None (cancelled)."""
        from PySide6.QtWidgets import QFileDialog
        from . import projects, recovery
        w = ws if ws is not None else self.tabs.currentWidget()
        inner = getattr(w, "inner", w)
        if inner is None or getattr(inner, "study", None) is None:
            QMessageBox.information(self, APP, "Open a study first: Save writes the study shown.")
            return None
        kind = recovery.kind_of(inner)
        if kind in ("flow", "impact"):                # their own project files
            ok = (inner.save_as() if as_new else inner.save_project()) if kind == "flow" else \
                inner.save_project(as_new=as_new)
            self._update_title()
            return getattr(inner, "project_path", None) if ok else None
        if hasattr(inner, "apply_open_panel") and not inner.apply_open_panel():
            return None                               # a property panel with invalid input: fix it first
        idx = next((i for i in range(self.tabs.count()) if self.tabs.widget(i) is w
                    or getattr(self.tabs.widget(i), "inner", None) is w), -1)
        title = self.tabs.tabText(idx) if idx >= 0 else getattr(inner.study, "name", "Study")
        path = None if as_new else getattr(inner, "_project_file", None)
        if not path:
            name = "".join(c if c.isalnum() or c in " -_" else "_" for c in str(getattr(inner.study, "name", title))).strip()
            start = os.path.join(os.path.dirname(getattr(inner, "_project_file", "") or "") or projects.DEFAULT_DIR,
                                 (name or "Study") + projects.EXT)
            os.makedirs(projects.DEFAULT_DIR, exist_ok=True)
            path, _ = QFileDialog.getSaveFileName(self, "Save study", start, projects.FILTER)
            if not path:
                return None
            if not path.lower().endswith(projects.EXT):
                path += projects.EXT
        try:
            projects.write(inner, path, title)
        except Exception as e:  # noqa: BLE001 - e.g. a read-only folder or a full disk
            QMessageBox.warning(self, APP, f"The study could not be saved to {path}:\n{e}")
            return None
        projects.attach(self, inner, path)
        self._update_title()
        self.statusBar().showMessage(f"Saved {path}", 10000)
        return path

    def dragEnterEvent(self, e):
        if e.mimeData().hasUrls() and any(u.toLocalFile().lower().endswith((".ssproj", ".flow", ".impact"))
                                          for u in e.mimeData().urls()):
            e.acceptProposedAction()

    def dropEvent(self, e):
        for u in e.mimeData().urls():
            p = u.toLocalFile()
            if p.lower().endswith((".ssproj", ".flow", ".impact")):
                self.open_study(p)

    def replace_cad(self):
        from . import structural_ws as _sw
        ws = self.tabs.currentWidget()
        if not isinstance(ws, _sw.StructuralWorkspace) or ws.geometry.get("kind") != "file":
            QMessageBox.information(self, "SolverStudio", "Open a study whose part is a CAD file first.")
            return
        ws.replace_cad()

    def design_study(self):
        """Design Study dialog for the structural / shell study shown (sweep_gui.py)."""
        from . import structural_ws as _sw
        from ..modules import sweep as _swp
        ws = self.tabs.currentWidget()
        if not isinstance(ws, _sw.StructuralWorkspace) or getattr(ws.study, "type", "") not in _swp.SWEEP_TYPES:
            QMessageBox.information(self, "SolverStudio", "Open a Static, Frequency, Buckling, Thermal, Fatigue, "
                                    "Thermal stress or Shell study first: the design study runs the study shown.")
            return
        ws.design_study()

    # ------------------------------------------------------------------ studies
    def new_study(self):
        d = NewStudyDialog(self)
        if d.exec() != QDialog.Accepted or not d.choice:
            return
        k = d.choice
        try:
            if k in ("static", "frequency", "buckling", "thermal", "nonlinear", "fatigue", "acoustic", "em_cavity",
                     "electric", "acoustic_harm", "contact", "thermal_stress", "piezo", "dynamic", "creep", "harmonic", "shock",
                     "vibroacoustic", "fullwave", "composite_damage"):
                self._new_structural(k)
            elif k == "manufacturing":              # casting / welding / additive (C5)
                self._new_structural(k)
            elif k == "mag3d":                      # 3-D magnetostatics on CAD (B10)
                self._new_structural(k)
            elif k == "shell":                      # shells on CAD faces (P1)
                self._new_structural(k)
            elif k == "composite":
                self._new_structural("static")
            elif k == "prestress_frequency":
                self._new_structural("frequency", prestress=True)
            elif k == "flow_structure":
                self._new_structural("static")
            elif k == "impact":
                self._new_impact()
            elif k == "flow":
                self._new_flow()
            elif k == "dem":
                self._new_dem()
            elif k == "sph3d":
                self._new_sph3d()
            elif k == "illumination":
                self._new_illum()
            elif k in ("rotor", "combustion", "battery", "multibody", "optimise", "antenna", "radiation", "magnetics",
                       "optics", "sph", "magnet", "rf_wall", "corrosion", "electronics", "flutter"):
                self._new_param(k)
        except Exception:  # noqa: BLE001 - reported in plain words, the traceback goes into the report
            crash.report_exception("New Study")

    def _new_param(self, k):
        """A parametric study (systems domains, optics, free surface): one tab with its own 3-D model."""
        from . import param_domains
        spec = param_domains.spec(k)
        stem = spec.study_name.rsplit(" ", 1)[0]
        n = 1
        names = {self.tabs.tabText(i) for i in range(self.tabs.count())}
        while f"{stem} {n}" in names:
            n += 1
        name = f"{stem} {n}"
        wd = self._unique_workdir(name)
        if k == "sph":
            from .sph_ws import SphWorkspace
            ws = SphWorkspace(wd, name=name)
        elif k == "optics":
            from .optics_ws import OpticsWorkspace
            ws = OpticsWorkspace(workdir=wd, name=name)
        elif k == "flutter":                       # transient fluid-structure interaction (B14)
            from .flutter_ws import FlutterWorkspace
            ws = FlutterWorkspace(workdir=wd, name=name)
        else:
            from .systems_ws import SystemsWorkspace
            ws = SystemsWorkspace(k, workdir=wd, name=name)
        self._add(ws, name, spec.icon)
        return ws

    def _current_ws(self):
        w = self.tabs.currentWidget()
        return getattr(w, "inner", w)

    def measure(self):
        """Tools > Measure on the current study's 3-D view."""
        v = getattr(self._current_ws(), "viewer", None)
        if v is None:
            QMessageBox.information(self, APP, "Open a study first: Measure works on its 3-D view.")
            return None
        from .tools import MeasureDialog
        old = getattr(v, "_measure_dlg", None)
        try:
            if old is not None and old.isVisible():       # one Measure per view: a second one would switch the
                old.raise_()                                # view's measuring off for both when it closed (2026-12-13)
                old.activateWindow()
                return old
        except RuntimeError:                              # (closed and deleted meanwhile)
            pass
        d = MeasureDialog(self, v)
        v._measure_dlg = d
        d.show()
        return d

    def mass_properties(self):
        """Tools > Mass Properties of the current study's parts, with their materials."""
        f = getattr(self._current_ws(), "mass_bodies", None)
        if f is None:
            QMessageBox.information(self, APP, "Mass properties are for parts with materials: open a structural "
                                               "or a drop test / impact study.")
            return None
        bodies = f()
        if not bodies:
            QMessageBox.information(self, APP, "The geometry is still loading.")
            return None
        from .tools import MassPropertiesDialog
        d = MassPropertiesDialog(self, bodies)
        d.show()
        return d

    def _unique_workdir(self, name):
        """Work folder for a new study: never one that an open study is using (two studies with the same name used
        to share - and fight over - one folder)."""
        base = os.path.join(BASE, "".join(c if c.isalnum() or c in "-_" else "_" for c in name) or "Study")
        used = set()
        for i in range(self.tabs.count()):
            w_ = self.tabs.widget(i)
            w_ = getattr(w_, "inner", w_)
            wdir = getattr(w_, "workdir", None)
            if isinstance(wdir, str):
                used.add(os.path.normcase(os.path.abspath(wdir)))
        wd, k = base, 2
        while os.path.normcase(os.path.abspath(wd)) in used:
            wd = f"{base}_{k}"
            k += 1
        return wd

    def _add(self, widget, title, ic):
        i = self.tabs.addTab(widget, icon(ic), title)
        self.tabs.setCurrentIndex(i)
        crash.refresh_studies()                   # an error report from a worker thread names the open studies
        sig = getattr(getattr(widget, "inner", widget), "title_changed", None)
        if sig is not None:                       # Rename in the study tree renames the tab
            sig.connect(lambda t, w=widget: self.tabs.setTabText(self.tabs.indexOf(w), t)
                        if self.tabs.indexOf(w) >= 0 else None)
        if self.tabs.count() > 1 and self.tabs.tabText(0) == "Start":
            self.tabs.removeTab(0)
        inner = getattr(widget, "inner", widget)
        if self._session_only(inner):             # its set-up as opened: the x of the tab asks only once it was changed
            inner._as_opened = self._set_up(inner)

    def _new_structural(self, k, prestress=False):
        from .structural_ws import NewStructDialog, StructuralWorkspace
        d = NewStructDialog(self, k)
        if d.exec() != QDialog.Accepted:
            return
        if prestress and d.study is not None:
            d.study.prestress = True
        if k == "dynamic":                       # sensible start values (the thermal default of 60 s is far too long)
            d.study.t_end, d.study.n_steps = 0.01, 200
        if k == "harmonic":                      # a smooth response curve (the natural frequencies are added anyway)
            d.study.n_freq = 100
        if k == "manufacturing":                 # a casting of aluminium poured at 700 degC, 2 min in 240 steps
            from ..core import materials as _mats
            al = _mats.get("Aluminum 6061-T6").to_dict()
            d.study.material = al
            d.study.conductivity, d.study.cp = float(al.get("k_wmk") or d.study.conductivity), \
                float(al.get("cp") or d.study.cp)
            d.study.mfg = {"process": "casting", "t_pour": 700.0, "t_mould": 20.0}
            d.study.transient, d.study.t_end, d.study.n_steps, d.study.t_init = True, 120.0, 240, 20.0
        if k == "vibroacoustic":                 # air, 4 coupled modes, a 20-point sweep, 2 % structural damping
            d.study.n_modes, d.study.n_freq = 4, 20
        if k == "composite_damage" and not d.study.ortho:   # a start laminate to edit: CFRP UD, [0/90]s on axis z
            from ..modules.structural import ortho as _or
            d.study.ortho = dict(_or.PRESETS["CFRP UD (T300/epoxy-like)"], dir1=[1, 0, 0], dir2=[0, 1, 0])
        if k == "shock" and not d.study.rs_table:   # a start spectrum to edit: rises to 10 g at 100 Hz, flat to 2 kHz
            d.study.rs_table = [[10.0, 1.0], [100.0, 10.0], [2000.0, 10.0]]
        wd = self._unique_workdir(d.study.name)
        if d.study.type == "fullwave":           # full-wave electromagnetics: its own panels and results (C7)
            from .fullwave_ws import FullwaveWorkspace as StructuralWorkspace  # noqa: F811
        if d.study.type == "mag3d":              # 3-D magnetostatics: its own panels and results (B10)
            from .mag3d_ws import Mag3dWorkspace as StructuralWorkspace  # noqa: F811
        ws = StructuralWorkspace(d.study, d.geometry, wd)
        ws.setWindowFlags(Qt.Widget)
        self._add(ws, d.study.name, "load")

    def _discard_window(self, w):
        """A workspace that was never shown as a study (its New Study dialog was cancelled): shut its 3-D views down and
        delete it."""
        self._close_views(w)
        w.deleteLater()

    @staticmethod
    def _close_views(w):
        """Finalize every 3-D view (VTK render window) inside a workspace before it is deleted - a render window that is
        only garbage-collected can leave its native window behind."""
        try:
            from pyvistaqt import QtInteractor
            views = ([w] if isinstance(w, QtInteractor) else []) + list(w.findChildren(QtInteractor))
        except Exception:  # noqa: BLE001
            views = []
        for v in views:
            try:
                v.close()
            except Exception:  # noqa: BLE001 - one view failing to close must not keep the others open
                pass

    def _new_impact(self):
        from impactstudio.gui import main as im
        im.MainWindow._welcome = lambda self: None
        w = im.MainWindow()
        w.setWindowFlags(Qt.Widget)
        # the study is chosen BEFORE the tab exists: cancelling the dialog used to leave an empty, black tab behind (and
        # the Start page, with its New Study button, was already gone)
        w.new_study()
        if getattr(w, "study", None) is None:
            self._discard_window(w)
            return
        self._add_impact_window(w)

    def _add_impact_window(self, w):
        wrap = Banner(w, "Drop / impact: OpenRadioss (OpenCourant). One part hitting the rigid floor is cross-checked "
                         "automatically by an independent explicit solver (verdict in Results). Studies with fixtures, "
                         "loads, contact between parts or element erosion are OpenRadioss only.", "#b26a00")
        self._add(wrap, "Impact", "drop")
        return wrap

    def _new_flow(self):
        from flowstudio.gui import main as fm
        w = fm.MainWindow()
        w.setWindowFlags(Qt.Widget)
        w.new_study()                       # chosen before the tab exists (see _new_impact)
        if getattr(w, "study", None) is None:
            self._discard_window(w)
            return
        self._add_flow_window(w)

    def _add_flow_window(self, w):
        from flowstudio import checks as _checks, foam as _foam
        _inst = _foam.find_install()
        if _inst and _inst.get("native"):
            wrap = Banner(w, "Flow: meshed and solved by OpenFOAM v2412 for Windows (Windows solver pack, one process) "
                             "+ SU2 cross-check. Benchmarks on this build: pipe -0.5 %, power-law pipe -0.4 %, sphere "
                             "drag Re 100 +3.7 %, lid-driven cavity Re 100 within 0.005 of Ghia. Parallel runs need "
                             "Microsoft MPI (administrator): large studies take 8-10 times as long as in WSL. Trust "
                             "results marked VERIFIED.", "#2e7d32")
        elif _foam.esi_env(_inst):
            wrap = Banner(w, "Flow: solved by OpenFOAM v2412 (mesh by OpenFOAM 13 snappyHexMesh) + SU2 cross-check. "
                             "Benchmarks on this solver: pipe -0.2 %, power-law pipe -0.3 %, sphere drag Re 100 +3 %, "
                             "lid-driven cavity Re 100 within 0.005 of Ghia. Trust results marked VERIFIED.", "#2e7d32")
        else:
            # (until 2026-12-25 OpenFOAM 13 alone solved behind this banner; now it is refused: checks.ONLY_13)
            wrap = Banner(w, "Flow: no study can be solved yet. " + (
                _checks.ONLY_13 if _inst else "OpenFOAM was not found (Help > Solvers shows how to install it)."), "#c62828")
        self._add(wrap, "Flow", "velocity")
        return wrap

    def _new_dem(self):
        from .dem_ws import NewDemDialog, DemWorkspace
        d = NewDemDialog(self)
        if d.exec() != QDialog.Accepted:
            return
        wd = self._unique_workdir(d.study.name)
        ws = DemWorkspace(d.study, wd)
        ws.setWindowFlags(Qt.Widget)
        self._add(ws, d.study.name, "body")

    def _new_sph3d(self):
        from .sph3d_ws import NewSph3dDialog, Sph3dWorkspace
        d = NewSph3dDialog(self)
        if d.exec() != QDialog.Accepted or d.study is None:
            return
        ws = Sph3dWorkspace(d.study, d.geometry, self._unique_workdir(d.study.name))
        ws.setWindowFlags(Qt.Widget)
        self._add(ws, d.study.name, "velocity")

    def _new_illum(self):
        from .illum_ws import NewIllumDialog, IllumWorkspace
        d = NewIllumDialog(self)
        if d.exec() != QDialog.Accepted or d.study is None:
            return None
        wd = self._unique_workdir(d.study.name)
        ws = IllumWorkspace(d.study, wd)
        ws.setWindowFlags(Qt.Widget)
        self._add(ws, d.study.name, "light")
        return ws

    # ------------------------------------------------------------------ run all (job queue)
    def run_all(self, show_summary=True, parallel=1):
        """Run every open study: structural types, Flow, Impact, Granular (DEM), Free surface (SPH), illumination and
        the parametric studies (magnetics, optics, combustion, rotor, battery, mechanism, optimisation, antenna,
        radiation). parallel = how many run side by side (1 = one after another, as before; each study already uses
        several solvers and processor cores). A study that is not ready is listed, not run; the summary lists the
        studies in tab order whatever order they finished in."""
        if self._queue is not None:
            QMessageBox.information(self, APP, "Run All is already in progress.")
            return
        jobs = []
        for i in range(self.tabs.count()):
            w_ = self.tabs.widget(i)
            w_ = getattr(w_, "inner", w_)
            kind = self._queue_kind(w_)
            if kind == "struct":
                jobs.append(w_)
            elif kind:
                w_._queue_name = (getattr(getattr(w_, "study", None), "name", "") or self.tabs.tabText(i)) \
                    if kind != "sph" else self.tabs.tabText(i)
                jobs.append(w_)
        if not jobs:
            QMessageBox.information(self, APP, "No study that Run All can run is open.")
            return
        self._queue = dict(jobs=jobs, nxt=0, running=0, rows={}, show=show_summary, par=max(1, int(parallel)))
        self.queue_rows = []
        self._queue_next()

    @staticmethod
    def _queue_kind(w_):
        """Which kind of study a tab holds, for Run All ('' = not queued)."""
        mod = type(w_).__module__
        cls = type(w_).__name__
        from .param_ws import ParamWorkspace
        if isinstance(w_, ParamWorkspace):
            return "param"
        if cls in ("StructuralWorkspace", "FullwaveWorkspace", "Mag3dWorkspace"):
            return "struct"
        if cls in ("DemWorkspace", "Sph3dWorkspace"):     # (the same run / verdict shape)
            return "dem"
        if cls == "IllumWorkspace":
            return "illum"
        if cls == "SphWorkspace":
            return "sph"
        if cls == "MainWindow" and mod.startswith("flowstudio"):
            return "flow"
        if cls == "MainWindow" and mod.startswith("impactstudio"):
            return "impact"
        return ""

    WORDS = {"verified": "VERIFIED", "disagree": "UNVERIFIED - solvers disagree",
             "single": "not cross-checked (one solver)", "unsupported": "not cross-checked (not supported)",
             "failed": "not cross-checked (second solver failed)", "error": "failed",
             "noisy": "UNVERIFIED - too few rays to check", "stopped": "stopped",
             "partial": "partly cross-checked (the study says what is not)",
             "unconverged": "NOT CONVERGED - no solution found",
             "flow": "the flow pressure behind it is not verified",
             "unfinished": "NOT FINISHED - the run was too short or its time step too large",
             "same_package": "consistent (two models of one package)", "standard": "the standard's model"}

    @staticmethod
    def _geo_issue(ws):
        """The geometry is not there yet: still loading, or its load failed (found 2026-12-13: a failed load was
        listed as "still loading" for good)."""
        err = getattr(ws, "geo_error", None)
        return [f"the geometry could not be loaded: {err}"] if err else ["the geometry is still loading"]

    def _queue_issues_other(self, ws, kind):
        """Why a Flow / Impact / DEM / parametric / illumination study cannot run now ([] = ready). No pop-ups."""
        if kind in ("param", "illum"):
            return list(ws.issues())
        if kind == "sph":
            try:
                ws.read()
            except ValueError as e:
                return [str(e)]
            from ..modules.sph import core as sph_core
            return [] if sph_core.plan() else ["no free-surface engine is installed (Windows solver pack: SPlisHSPlasH "
                                               "+ SolverStudio SPH; WSL: DualSPHysics + PySPH)"]
        if getattr(ws, "study", None) is None:
            return ["no study in this tab"]
        if kind == "dem" and hasattr(ws, "issues"):         # the 3-D free-surface study says what is missing itself
            return list(ws.issues())
        if kind == "dem":
            from .dem_ws import engines_available
            if ws.tess is None:
                return self._geo_issue(ws)
            return [] if engines_available() else ["no DEM engine is installed (Windows solver pack: LAMMPS + Kratos "
                                                   "DEM; WSL: LIGGGHTS + Yade)"]
        if kind == "flow":
            if ws.tess is None:
                return self._geo_issue(ws)
            from flowstudio import foam as _foam      # the remembered install (Windows solver pack first, then WSL):
            if not _foam.find_install():               # no fresh scan of every WSL distro in the window's thread
                return ["OpenFOAM was not found (neither the Windows solver pack nor WSL has it)"]
            return list(ws._preflight())
        if kind == "impact":
            if ws.mesh_for_picking() is None:
                return self._geo_issue(ws)
            if ws._check_solver(quiet=True) is None:
                return ["OpenRadioss was not found"]
            return list(ws._preflight())
        return ["unknown study kind"]

    def _queue_start_other(self, ws, kind, finish):
        """Start a Flow / Impact / DEM / SPH study; finish(status, detail) is called once when it has ended
        (for Flow and Impact: when the second solver's comparison has ended too). Returns None when it started (or
        already ended), else why it did not start - then finish is never called (review 2026-12-24: a run() that
        returned without starting left Run All waiting for good)."""
        not_started = "it did not start (open the study to see why)"
        if kind in ("flow", "impact"):
            def cb(status, detail):
                ws._queue_cb = None
                QTimer.singleShot(0, lambda: finish(status, detail))
            ws._queue_cb = cb
            try:
                ws.run_study()
            except Exception:
                ws._queue_cb = None
                raise
            if ws._queue_cb is cb and not self._running(ws):     # not ended, not running: it never started
                ws._queue_cb = None
                return not_started
            return None
        ws._quiet = True
        fired = []

        def done(*a):
            fired.append(1)
            try:
                ws.bridge.done.disconnect(done)
            except (RuntimeError, TypeError):
                pass

            def later():                           # after the workspace's own handler
                ws._quiet = False
                if kind == "dem":
                    res, err = a
                    if res is None:
                        return finish("stopped" if getattr(ws, "run_status", None) == "stopped" else "error",
                                      crash.plain(err or "unknown error").splitlines()[0])
                    status, names, rows = ws.verdict
                    ratios = [sp / tol for _k, _v, sp, tol in rows if sp is not None and tol]
                    return finish(status, f"{len(names)} engine(s)" +
                                  (f", largest difference / tolerance {max(ratios):.2g}" if ratios else ""))
                status, detail = getattr(ws, "outcome", None) or ("error", "no result")
                finish("error" if status == "failed" else status, detail)
            QTimer.singleShot(0, later)
        ws.bridge.done.connect(done)
        try:
            started = ws.run()
        except Exception:
            ws._quiet = False
            ws.bridge.done.disconnect(done)
            raise
        # (None = a workspace that does not say: it is running, or its end was already signalled, or it did not start)
        if not fired and (started is False or (started is None and not self._running(ws))):
            ws._quiet = False
            try:
                ws.bridge.done.disconnect(done)
            except (RuntimeError, TypeError):
                pass
            return getattr(ws, "not_run", None) or not_started
        return None

    def _queue_status(self):
        q = self._queue
        done = len(q["rows"])
        self.statusBar().showMessage(f"Run All: {done} of {len(q['jobs'])} done" +
                                     (f", {q['running']} running" if q["running"] else ""))

    def _queue_finished(self, i, row):
        """Job i has ended with this summary row: start the next one (or finish the queue)."""
        q = self._queue
        if q is None:
            return
        q["rows"][i] = row
        q["running"] -= 1
        self._queue_next()

    def _queue_next(self):
        """Start jobs until `par` are running (or none is left); when nothing runs and nothing is left, finish."""
        q = self._queue
        while q["running"] < q["par"] and q["nxt"] < len(q["jobs"]):
            i = q["nxt"]
            q["nxt"] += 1
            ws = q["jobs"][i]
            if self._queue_start(i, ws):
                q["running"] += 1
        if q["running"] == 0 and q["nxt"] >= len(q["jobs"]):
            self._queue_done()
        else:
            self._queue_status()

    def _queue_show(self, ws):
        """One at a time: bring the running study's tab to the front (side by side the user's view is kept)."""
        if self._queue["par"] > 1:
            return
        idx = next((j for j in range(self.tabs.count())
                    if getattr(self.tabs.widget(j), "inner", self.tabs.widget(j)) is ws), -1)
        if idx >= 0:
            self.tabs.setCurrentIndex(idx)

    def _queue_start(self, i, ws):
        """Start job i; True if it is running (its end calls _queue_finished), False if it was recorded right away."""
        q = self._queue
        kind = self._queue_kind(ws)
        if kind != "struct":
            name = ws._queue_name
            try:
                issues = (["it is already running"] if self._running(ws) else []) or \
                    self._queue_issues_other(ws, kind)
            except Exception as e:  # noqa: BLE001
                issues = [f"could not be checked: {e}"]
            if issues:
                q["rows"][i] = (name, "not run", "; ".join(issues), 0.0)
                return False
            self._queue_show(ws)
            t0 = time.time()

            def finish(status, detail, i=i, name=name, t0=t0):
                self._queue_finished(i, (name, self.WORDS.get(status, status), detail, time.time() - t0))
            try:
                why = self._queue_start_other(ws, kind, finish)
            except Exception as e:  # noqa: BLE001
                q["rows"][i] = (name, "failed", str(e), 0.0)
                return False
            if why:                                 # it did not start: nothing will end it
                q["rows"][i] = (name, "not run", why, 0.0)
                return False
            return True
        name = ws.study.name
        try:
            if self._running(ws):
                issues = ["it is already running"]
            elif ws.tess is None:
                issues = self._geo_issue(ws)
            else:
                issues, _names = ws.preflight()
        except Exception as e:  # noqa: BLE001
            issues = [f"could not be checked: {e}"]
        if issues:
            q["rows"][i] = (name, "not run", "; ".join(issues), 0.0)
            return False
        self._queue_show(ws)
        t0 = time.time()

        fired = []

        def done(payload, err, ws=ws, t0=t0, i=i):
            fired.append(1)
            try:
                ws.bridge.done.disconnect(done)
            except (RuntimeError, TypeError):
                pass
            # the workspace's own handler (verdict, results) is connected first; record after it has run
            QTimer.singleShot(0, lambda: self._queue_record(i, ws, payload is not None, err, time.time() - t0))
        ws.bridge.done.connect(done)
        ws._quiet = True                      # a failed run is listed in the summary, not shown as a pop-up
        ws.not_run = None
        try:
            started = ws.run()
        except Exception as e:  # noqa: BLE001
            ws._quiet = False
            try:
                ws.bridge.done.disconnect(done)
            except (RuntimeError, TypeError):
                pass
            q["rows"][i] = (name, "failed", str(e), 0.0)
            return False
        if not fired and (started is False or (started is None and not self._running(ws))):
            # it returned without starting (a panel's change reloads the geometry, a new issue ...): its end never
            # comes - listed now, the queue goes on (review 2026-12-24: Run All waited for good, Stop All could not
            # end it, and the study stayed quiet). None = a workspace that does not say: it is running or not.
            ws._quiet = False
            try:
                ws.bridge.done.disconnect(done)
            except (RuntimeError, TypeError):
                pass
            q["rows"][i] = (name, "not run", getattr(ws, "not_run", None) or "it did not start (open the study to "
                                                                              "see why)", 0.0)
            return False
        return True

    def _queue_record(self, i, ws, ok, err, seconds):
        q = self._queue
        if q is None:
            return
        ws._quiet = False
        name = ws.study.name
        if not ok:
            txt = crash.plain(err or "")
            first = txt.strip().splitlines()[0] if txt.strip() else "unknown error"
            row = (name, "stopped" if getattr(ws, "run_status", None) == "stopped" else "failed", first, seconds)
        else:
            status, names, _rows, worst = ws.verdict
            word = self.WORDS.get(status, status)
            if getattr(ws.study, "type", "") in ("fullwave", "mag3d"):      # worst = share of each output's tolerance
                dif = f", largest difference {worst * 100:.2g} % of its tolerance"
            else:
                dif = f", largest difference {worst * 100:.2g} %"
            detail = f"{len(names)} solver(s)" + (dif if len(names) > 1 else "")
            ad = getattr(ws, "adapt_info", None)
            if ad:
                detail += f"; adaptive mesh: {ad['history'][-1]['error'] * 100:.2f} % estimated error" + \
                          ("" if ad["status"] == "reached" else " (target not reached)")
            row = (name, word, detail, seconds)
        self._queue_finished(i, row)

    def _queue_done(self):
        q, self._queue = self._queue, None
        q["rows"] = [q["rows"][i] for i in sorted(q["rows"])]      # tab order, whatever order they finished in
        self.queue_rows = list(q["rows"])
        n_ok = sum(1 for r in q["rows"] if r[1] == "VERIFIED")
        self.statusBar().showMessage(f"Run All finished: {n_ok} of {len(q['rows'])} verified")
        if not q["show"]:
            return
        d = QDialog(self)
        d.setWindowTitle("Run All - summary")
        d.resize(900, 320)
        v = QVBoxLayout(d)
        t = QTableWidget(len(q["rows"]), 4)
        t.setHorizontalHeaderLabels(["Study", "Outcome", "Detail", "Time"])
        col = {"VERIFIED": "#1e7d32", "failed": "#c62828", "UNVERIFIED - solvers disagree": "#c62828",
               "stopped": "#546e7a", self.WORDS["unconverged"]: "#c62828"}
        for i, (name, status, detail, sec) in enumerate(q["rows"]):
            items = [QTableWidgetItem(name), QTableWidgetItem(status), QTableWidgetItem(detail),
                     QTableWidgetItem(f"{sec:.0f} s" if sec else "")]
            items[1].setForeground(Qt.white)
            from PySide6.QtGui import QColor
            items[1].setBackground(QColor(col.get(status, "#b26a00")))
            for j, it in enumerate(items):
                it.setToolTip(it.text())
                t.setItem(i, j, it)
        t.horizontalHeader().setSectionResizeMode(2, QHeaderView.Stretch)
        t.resizeColumnToContents(0)
        t.resizeColumnToContents(1)
        t.setEditTriggers(QAbstractItemView.NoEditTriggers)
        v.addWidget(t)
        self._queue_dialog = d
        d.show()

    def user_close_tab(self, i):
        """The x of a tab: a study without a project file is gone once it is closed, so work in it is asked about."""
        w = self.tabs.widget(i)
        inner = getattr(w, "inner", w)
        if self._queue is None and w is not None and not self._running(inner) and self._session_only(inner) \
                and self._has_work(inner):
            a = QMessageBox.question(self, APP, f"Save '{self.tabs.tabText(i)}' before closing it? It has not been "
                                                f"saved to a study file, so its set-up is lost when it is closed.",
                                     QMessageBox.Save | QMessageBox.Discard | QMessageBox.Cancel, QMessageBox.Save)
            if a == QMessageBox.Cancel or (a == QMessageBox.Save and self.save_study(w) is None):
                return
        self.close_tab(i)

    @staticmethod
    def _session_only(inner):
        """A study that lives only in this session (no project file of its own)."""
        return getattr(inner, "study", None) is not None and (
            getattr(inner, "session_only", False) or not hasattr(inner, "_maybe_save"))

    @staticmethod
    def _set_up(inner):
        """The study's set-up as text, to tell whether it was changed since it was opened ('' = cannot tell)."""
        import json
        from . import recovery
        try:
            # key-normalised: through JSON once, so a dict with int keys (a fingerprint made now) and the same dict
            # with str keys (read back from a file) give the same text (review 2026-12-24: sorted differently, every
            # reopened CAD study looked changed)
            return json.dumps(json.loads(json.dumps(recovery.to_record(inner, ""), default=str)), sort_keys=True)
        except Exception:  # noqa: BLE001
            return ""

    def _has_work(self, inner):
        if getattr(inner, "results", None) or getattr(inner, "out", None):
            return True
        was = getattr(inner, "_as_opened", None)
        return was is None or was != self._set_up(inner)

    def close_tab(self, i):
        if self._queue is not None:
            QMessageBox.information(self, APP, "Run All is in progress - close studies when it has finished (or use "
                                               "Study > Stop All Runs).")
            return
        w = self.tabs.widget(i)
        if w is None:
            return
        inner = getattr(w, "inner", w)
        if self._running(inner):
            if QMessageBox.question(self, APP, "This study is running. Stop the run and close the study?\n\n"
                                               "Only the solver processes this study started are ended.") \
                    != QMessageBox.Yes:
                return
            inner.stop_run("Stopped: the study was closed")
            inner._quiet = True                   # whatever the stopped run still reports, no pop-up
        if hasattr(inner, "_maybe_save") and not inner._maybe_save():
            return
        i = self.tabs.indexOf(w)
        if self.tabs.count() > 1:                 # show another study first, then take this one away
            self.tabs.setCurrentIndex(i - 1 if i > 0 else 1)
        self.tabs.removeTab(self.tabs.indexOf(w))
        self._close_views(w)                      # finalize its 3-D views before the widget is deleted
        w.deleteLater()
        if self.tabs.count() == 0:
            self._welcome()

    def user_exit(self):
        """File > Exit: the user's own close (asked about unsaved work, as the title bar's close button)."""
        self._user_exit = True
        try:
            self.close()
        finally:
            self._user_exit = False

    def closeEvent(self, ev):
        if getattr(self, "_pack_thread", None) is not None:
            QMessageBox.information(self, APP, "The solver pack is being installed - wait until it has finished, "
                                               "or press Cancel in its window first.")
            ev.ignore()
            return
        if getattr(self, "_wpack_guard", None) is not None and (ev.spontaneous() or getattr(self, "_user_exit", False)):
            if QMessageBox.question(self, APP, "The Windows solver pack is still being installed. Exit now and stop the "
                                               "installation? It can be started again from the Help menu.",
                                    QMessageBox.Yes | QMessageBox.No, QMessageBox.No) != QMessageBox.Yes:
                ev.ignore()
                return
        # the runs first, then the save questions (2026-12-27: a running Flow study that was never saved refused Save, because its
        # folder may not move under a run, and the exit was cancelled). Nothing is stopped before every question is answered.
        running = [self.tabs.tabText(i) for i in range(self.tabs.count())
                   if self._running(getattr(self.tabs.widget(i), "inner", self.tabs.widget(i)))]
        if running:
            if QMessageBox.question(self, APP, f"{len(running)} stud{'y is' if len(running) == 1 else 'ies are'} "
                                               f"running ({', '.join(running[:4])}). Stop and exit?\n\nOnly the "
                                               "solver processes this program started are ended.") \
                    != QMessageBox.Yes:
                ev.ignore()
                return
        # unsaved changes (found 2026-12-13: Exit discarded them without a word and then removed the autosave too):
        # Flow / Impact studies have project files - their own Save / Discard / Cancel; the other studies live only in
        # this session - they can be kept for the next start (the autosave stays and is offered back)
        keep = False
        plain, files = [], []
        asked = ev.spontaneous() or getattr(self, "_user_exit", False)   # the user's close (not a close() from code)
        for i in range(self.tabs.count() if asked else 0):
            inner = getattr(self.tabs.widget(i), "inner", self.tabs.widget(i))
            if self._session_only(inner):          # (parametric studies too: found 2026-12-21, they were not asked about)
                plain.append(self.tabs.tabText(i))
            elif hasattr(inner, "_maybe_save"):
                files.append(inner)
        if plain:
            a = QMessageBox.question(
                self, APP, f"{len(plain)} open stud{'y has' if len(plain) == 1 else 'ies have'} no project file "
                           f"({', '.join(plain[:4])}{', ...' if len(plain) > 4 else ''}).\n\nKeep "
                           f"{'it' if len(plain) == 1 else 'them'} for the next start (Yes), or discard (No)?",
                QMessageBox.Yes | QMessageBox.No | QMessageBox.Cancel, QMessageBox.Yes)
            if a == QMessageBox.Cancel:
                ev.ignore()
                return
            keep = a == QMessageBox.Yes
        for inner in files:                    # last: after these nothing else can cancel but another one of them
            was, path = self._running(inner), getattr(inner, "project_path", None)
            inner._closing = was               # (it is about to be stopped, so it may be saved under a new name)
            try:
                if not inner._maybe_save():
                    ev.ignore()
                    return
            finally:
                inner._closing = False
            if was and getattr(inner, "project_path", None) != path:
                inner.stop_run()               # its folder has moved: it ends now, also if the next question is cancelled
        if running:
            self.stop_all(quiet=True)
            from ..core import runctl
            self.statusBar().showMessage("Stopping the runs...")
            QApplication.processEvents()
            runctl.wait_all_stopped(20.0)         # their processes are ended before the program goes
        if self._autosave_timer is not None:
            self._autosave_timer.stop()
        if self.recovery is not None:
            if keep:                              # kept: saved now, offered back at the next start
                try:
                    self.autosave()
                except Exception:  # noqa: BLE001
                    pass
            else:                                 # a clean exit: nothing to offer back next time
                self.recovery.clean_exit()
        super().closeEvent(ev)

    # ------------------------------------------------------------------ Stop, autosave
    @staticmethod
    def _running(ws):
        f = getattr(ws, "is_running", None)
        try:
            return bool(f()) if callable(f) else False
        except Exception:  # noqa: BLE001
            return False

    def run_current(self):
        """Study > Run This Study (F5): the Run button of the study shown."""
        ws = self._current_ws()
        # Flow and Impact windows have run_study, not run (review 2026-12-24: F5 there said "Open a study first")
        f = getattr(ws, "run", None) if callable(getattr(ws, "run", None)) else getattr(ws, "run_study", None)
        if ws is None or not callable(f):
            self.statusBar().showMessage("Open a study first (File > New Study or Open Study)", 10000)
            return
        f()

    def user_guide(self):
        """Help > Getting Started (F1): the user guide (solverstudio/USER_GUIDE.md) in a window of its own."""
        from PySide6.QtWidgets import QTextBrowser, QDialogButtonBox
        # the guide lives in the package folder (the build copies the whole package: it is always there)
        path = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "USER_GUIDE.md")
        path = path if os.path.isfile(path) else None
        d = QDialog(self)
        d.setWindowTitle("SolverStudio - Getting Started")
        d.resize(980, 820)
        v = QVBoxLayout(d)
        tb = QTextBrowser()
        tb.setOpenExternalLinks(True)
        if path:
            with open(path, encoding="utf-8") as fh:
                tb.setMarkdown(fh.read())
        else:
            tb.setPlainText("The user guide (USER_GUIDE.md) is not part of this installation.")
        v.addWidget(tb)
        bb = QDialogButtonBox(QDialogButtonBox.Close)
        bb.rejected.connect(d.reject)
        v.addWidget(bb)
        d.setAttribute(Qt.WA_DeleteOnClose)
        d.show()
        self._guide = d

    def stop_current(self):
        """Study > Stop This Study's Run."""
        ws = self._current_ws()
        if self._running(ws):
            ws.stop_run("Stopped by the user")
            self.statusBar().showMessage("Stopped", 10000)
        else:
            self.statusBar().showMessage("This study is not running", 10000)

    def stop_all(self, quiet=False):
        """Study > Stop All Runs: Run All starts nothing more, and every running study is stopped (only the
        processes this program started for them are ended)."""
        q = self._queue
        if q is not None:
            while q["nxt"] < len(q["jobs"]):      # the studies not started yet are listed as not run
                i = q["nxt"]
                q["nxt"] += 1
                ws = q["jobs"][i]
                name = getattr(ws, "_queue_name", None) or getattr(getattr(ws, "study", None), "name", "") or "Study"
                q["rows"][i] = (name, "not run", "Run All was stopped", 0.0)
        n = 0
        for i in range(self.tabs.count()):
            ws = getattr(self.tabs.widget(i), "inner", self.tabs.widget(i))
            if self._running(ws):
                ws.stop_run("Stopped by the user")
                n += 1
        if q is not None and q["running"] == 0:
            self._queue_next()
        if not quiet:
            self.statusBar().showMessage(f"Stopped {n} run(s)" if n else "Nothing was running", 10000)
        return n

    def enable_recovery(self, rec):
        """Autosave every few minutes, before every run and after an unexpected error (recovery.Recovery)."""
        from ..core import runctl
        from .recovery import AUTOSAVE_MS
        self.recovery = rec
        t = QTimer(self)
        t.setInterval(AUTOSAVE_MS)
        t.timeout.connect(self.autosave)
        t.start()
        self._autosave_timer = t
        runctl.on_start.append(lambda _run: self.autosave() if self.recovery is rec else None)

    def autosave(self):
        if self.recovery is None:
            return
        try:
            self.recovery.save(self)
        except Exception:  # noqa: BLE001 - a full disk must not stop the work
            crash.note("autosave failed")

    # ------------------------------------------------------------------ solver pack (Linux solvers through WSL)
    def _pack_check(self):
        """All-in-one program on a PC without the solvers that are not built in: say so once per start, and offer the
        Linux solver pack - unless the Windows solver pack is there (it covers every study type without WSL)."""
        class Probe(QThread):
            found = Signal(bool)

            def run(self):
                try:
                    from ..core import native, wsl
                    self.found.emit(native.has("calculix") or bool(wsl.has("ccx")))
                except Exception:  # noqa: BLE001
                    self.found.emit(True)                      # never nag because the check itself failed
        self._pack_probe = Probe(self)
        self._pack_probe.found.connect(lambda ok: None if ok else self.solver_pack(ask=False))
        self._pack_probe.start()

    def solver_pack(self, ask=True, pack=None, name=None, done=None):
        """Install the solver pack. ask=False: called at start-up, so stay quiet unless there is something to offer.
        `pack`, `name` and `done` are for the tests (no dialogs when `done` is given)."""
        from ..core import solverpack as sp
        quiet = done is not None
        name = name or sp.NAME
        if self._pack_thread is not None:
            return
        ok, why = sp.wsl_ready()
        if not quiet and ok and sp.installed(name):
            if not ask:
                return
            try:
                sp.verify(name)
                QMessageBox.information(self, APP, "The solver pack is already installed.\n\nHelp > Solvers and "
                                                   "verification status lists what was found.")
                return
            except sp.PackError as e:
                if QMessageBox.question(self, APP, f"The installed solver pack is damaged:\n{e}\n\nRemove it and "
                                                   "install it again?") != QMessageBox.Yes:
                    return
                sp.remove(name)
        pack = pack or sp.find_pack()
        if not quiet and not ok:
            from ..core import native
            have = native.root()
            m = QMessageBox(QMessageBox.Information, APP,
                            ("The Windows solver pack is installed, so every study type runs without WSL. The Linux "
                             "solver pack only adds the codes that have no Windows build (Meep, GetDP, OpenMC, "
                             "LIGGGHTS, Yade, DualSPHysics, PySPH) as extra cross-checks. "
                             if have else
                             "Flow, Granular, Free surface, Nonlinear and the extra cross-checks need either the "
                             "Windows solver pack (a folder SolverStudio-WindowsPack next to the program - no "
                             "administrator needed) or the Linux solver pack. ")
                            + "The Linux pack runs through a Windows feature (WSL) that is not switched on yet on this "
                              "PC.", parent=self)
            m.setInformativeText("Switching it on needs an administrator and one restart of Windows. After the "
                                 "restart, start SolverStudio again and it will offer to install the solver pack.\n\n"
                                 + (why[:300] if why else ""))
            b = m.addButton("Switch it on", QMessageBox.AcceptRole)
            m.addButton("Not now", QMessageBox.RejectRole)
            m.exec()
            if m.clickedButton() is b and not sp.enable_wsl():
                QMessageBox.warning(self, APP, "Windows did not start the installation (the administrator prompt "
                                               "was refused). You can also run this yourself in an administrator "
                                               "terminal:\n\nwsl --install --no-distribution")
            return
        if pack is None:
            if ask:
                from PySide6.QtWidgets import QFileDialog
                pack, _ = QFileDialog.getOpenFileName(self, "Solver pack", os.path.expanduser("~"),
                                                      f"Solver pack ({sp.PACK_FILE} *.tar.xz)")
            else:
                self.statusBar().showMessage(f"Linux solvers are not installed - put {sp.PACK_FILE} next to the "
                                             "program, then Help > Install the solver pack", 30000)
            if not pack:
                return
        if not quiet:
            need = sp.space_needed(pack) / 1024 ** 3
            if QMessageBox.question(
                    self, APP, f"Install the Linux solvers from\n{pack}?\n\nThis takes about 10 minutes and "
                               f"{need:.0f} GB of disk space. Nothing is downloaded. Until it is installed, only "
                               "the Windows solvers are used.") != QMessageBox.Yes:
                return

        class Job(QThread):
            step = Signal(int, str)
            ended = Signal(str)

            def run(self):
                try:
                    sp.install(pack, name=name, progress=lambda f, t: self.step.emit(int(f * 1000), t),
                               cancelled=self.isInterruptionRequested)
                    self.ended.emit("")
                except sp.PackError as e:
                    self.ended.emit(str(e))
                except Exception as e:  # noqa: BLE001
                    self.ended.emit(f"{type(e).__name__}: {e}")

        dlg = QProgressDialog("Starting", "Cancel", 0, 1000, self)
        dlg.setWindowTitle("Installing the solver pack")
        dlg.setWindowModality(Qt.WindowModal)
        dlg.setMinimumDuration(0)
        dlg.setAutoClose(False)
        dlg.setAutoReset(False)
        dlg.setMinimumWidth(460)
        job = Job(self)
        self._pack_thread = job

        def step(v, t):
            dlg.setValue(min(v, 999))
            dlg.setLabelText(t)

        def ended(err):
            self._pack_thread = None
            dlg.reset()
            dlg.deleteLater()
            if quiet:
                done(err)
            elif err:
                QMessageBox.warning(self, APP, "The solver pack was not installed.\n\n" + err)
            else:
                QMessageBox.information(self, APP, "The solver pack is installed. Flow, Granular, Free surface, "
                                                   "Nonlinear and the extra cross-checks are now available.")
            self.statusBar().showMessage("Solver pack: " + (err.splitlines()[0] if err else "installed"), 15000)
        job.step.connect(step)
        job.ended.connect(ended)
        dlg.canceled.connect(job.requestInterruption)
        job.start()
        dlg.show()

    def windows_pack(self, dest=None, dry_run=None, done=None, only=None):
        """Help > Install the Windows solver pack: every solver that has a Windows build, downloaded from each
        project's official source into %LOCALAPPDATA%\\SolverStudio\\native (no administrator, nothing installed
        system-wide; core/packbuild.py). A log window with Stop (run control: Stop and the watchdog reach the builder
        and everything it starts). An installed pack without BattMo (built before 2026-12-14) is offered just that
        step, added in place (only="battmo": packbuild --only battmo - the rest of the pack is not touched, its
        manifest lists BattMo only once BattMo's self-test passed). dest / dry_run / done / only are for the tests (no
        questions when done is given)."""
        from ..core import native, packbuild, runctl
        from .runguard import RunGuard, stop_button
        quiet = done is not None
        dest = dest or os.path.join(os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), "SolverStudio", "native")
        if dry_run is None:
            dry_run = os.environ.get("SOLVERSTUDIO_PACK_DRYRUN") == "1"
        if getattr(self, "_wpack_guard", None) is not None:
            if not quiet:
                QMessageBox.information(self, APP, "The Windows solver pack is being installed already.")
            return
        if not quiet:
            if native.root() and not dry_run and only is None and not native.has("battmo"):
                ans = QMessageBox.question(
                    self, APP, f"The Windows solver pack installed in\n{native.root()}\nhas no BattMo (the battery "
                               "study's second solver).\n\nAdd Julia and BattMo.jl to it now (about 2.5 GB of disk, "
                               "10-40 minutes; the rest of the pack is not touched)?\n\nNo: build the whole pack again.",
                    QMessageBox.Yes | QMessageBox.No | QMessageBox.Cancel)
                if ans == QMessageBox.Cancel:
                    return
                if ans == QMessageBox.Yes:
                    only, dest = "battmo", native.root()
            if only is None and native.root() and not dry_run:
                if QMessageBox.question(self, APP, f"A Windows solver pack is installed already:\n{native.root()}\n\n"
                                                   "Build it again (it is replaced when the new one is complete)?"
                                        ) != QMessageBox.Yes:
                    return
            if only is None and not packbuild.find_7zip():
                QMessageBox.warning(self, APP, packbuild.NO_7ZIP + ".")
                return
            if only is None and QMessageBox.question(
                    self, APP, "Install the Windows solver pack?\n\nIt downloads CalculiX, FEniCSx, OpenFOAM, LAMMPS, "
                               "openEMS, NEC-2, Geant4, Julia with BattMo.jl and their data from each project's "
                               "official source (about 8 GB of disk, 40-120 minutes depending on the connection) "
                               "into\n" + dest + "\n\nNo "
                               "administrator rights; nothing is installed system-wide. You can keep working "
                               "meanwhile.") != QMessageBox.Yes:
                return
        dlg = QDialog(self)
        dlg.setWindowTitle("Installing the Windows solver pack")
        dlg.resize(760, 420)
        v = QVBoxLayout(dlg)
        v.addWidget(QLabel("Downloading and unpacking - the log shows each step. Stop ends it (a partly built pack "
                           "is not used)."))
        log_view = QPlainTextEdit()
        log_view.setReadOnly(True)
        v.addWidget(log_view, 1)
        row = QHBoxLayout()
        row.addStretch(1)
        stop_button(row, lambda: getattr(self, "_wpack_guard", None))
        v.addLayout(row)
        g = self._wpack_guard = RunGuard(self, "Windows solver pack", "pack")
        g.line.connect(log_view.appendPlainText)
        root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))   # (solverstudio's parent)
        # a whole pack is built beside the old one and replaces it when complete; one step is added in place
        tmp = dest + ".new" if not dry_run and only is None else dest

        def work(log):
            import subprocess
            with runctl.stage("solver pack"):
                p = runctl.popen([sys.executable, "-u", "-m", "solverstudio.core.packbuild", tmp]
                                 + (["--dry-run"] if dry_run else []) + (["--only", only] if only else []),
                                 stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, errors="replace",
                                 cwd=root)
                tail = []
                for line in p.stdout:
                    line = line.rstrip()
                    if line:
                        log(line)
                        tail = (tail + [line])[-6:]
                rc = p.wait()
            if rc != 0:
                raise RuntimeError("\n".join(tail) or f"the builder stopped (exit code {rc})")
            if not dry_run and only is None:
                packbuild.swap_in(tmp, dest)           # the new pack replaces the old one only when it is complete
            return dest

        def ended(payload, status, msg):
            self._wpack_guard = None
            try:
                native.refresh()
            except Exception:  # noqa: BLE001
                pass
            if quiet:
                done(status, msg)
            elif status == "done":
                QMessageBox.information(self, APP, ("Dry run finished - nothing was downloaded." if dry_run else
                                                    "BattMo was added to the Windows solver pack: battery studies are "
                                                    "now cross-checked by PyBaMM and BattMo." if only else
                                                    "The Windows solver pack is installed. Restart SolverStudio: "
                                                    "every study type then runs its full set of solvers."))
            elif status == "stopped":
                self.statusBar().showMessage("Windows solver pack: stopped", 15000)
            else:
                QMessageBox.warning(self, APP, "The Windows solver pack was not installed.\n\n" + crash.plain(msg))
            try:
                dlg.accept()
            except RuntimeError:
                pass
        g.ended.connect(ended)
        g.start(work)
        if not quiet:
            dlg.show()
        self._wpack_dlg = dlg
        return dlg

    def solver_status(self, show=True):
        """Every solver and where it runs: built into the program, the Windows solver pack, WSL, or not installed
        (core/solver_table.py). show=False builds the dialog without running it (the GUI test)."""
        from ..core import solver_table
        try:
            rows = solver_table.rows()
            head = solver_table.header()
        except Exception as e:  # noqa: BLE001 - the table must open even when a probe fails
            rows, head = [], (f"Could not list the solvers: {type(e).__name__}: {e}", "")
        d = QDialog(self)
        d.setWindowTitle("Solvers and where they run")
        d.resize(980, 620)
        v = QVBoxLayout(d)
        lab = QLabel("<br>".join(h for h in head if h) + "<br>A solver with a Windows build runs from the Windows "
                     "solver pack; WSL is used only for what the pack does not have. Each study type still needs two "
                     "independent solvers (or one solver and an exact answer for every output) to be VERIFIED.")
        lab.setWordWrap(True)
        v.addWidget(lab)
        t = QTableWidget(len(rows), 3)
        t.setHorizontalHeaderLabels(["Solver", "Used for", "Runs on this PC"])
        for i, r in enumerate(rows):
            for j, x in enumerate(r):
                t.setItem(i, j, QTableWidgetItem(x))
        t.horizontalHeader().setSectionResizeMode(1, QHeaderView.Stretch)
        t.resizeColumnToContents(0)
        t.resizeColumnToContents(2)
        t.setEditTriggers(QAbstractItemView.NoEditTriggers)
        v.addWidget(t)
        self._status_dialog = d
        if show:
            d.exec()
        return d


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    app.setApplicationName(APP)
    from ..core import runctl
    runctl.window_first()
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    if sys.platform == "win32":
        try:
            import ctypes
            ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID("SolverStudio.App")
        except Exception:  # noqa: BLE001
            pass
    try:
        w = MainWindow()
        w.show()
    except Exception:  # noqa: BLE001 - the window could not be built: say so in plain words (never a silent exit)
        path = crash.report_exception("starting the program")
        QMessageBox.critical(None, APP, f"SolverStudio could not start; a report was saved to "
                                        f"{path or crash.reports_dir()}")
        sys.exit(1)

    def to_front():
        """Windows often opens a newly started program's window BEHIND the one in use (focus-stealing
        protection) - which looks like 'it did not launch'. Put the window on top of the z-order."""
        w.raise_()
        w.activateWindow()
        if sys.platform == "win32":
            try:
                import ctypes
                h = int(w.winId())
                u = ctypes.windll.user32
                hw, vp = ctypes.c_void_p(h), ctypes.c_void_p                      # 64-bit handles
                u.SetWindowPos(hw, vp(-1), 0, 0, 0, 0, 0x0001 | 0x0002 | 0x0040)   # topmost
                u.SetWindowPos(hw, vp(-2), 0, 0, 0, 0, 0x0001 | 0x0002 | 0x0040)   # not topmost: stays in front
            except Exception:  # noqa: BLE001
                pass
    from PySide6.QtCore import QTimer
    QTimer.singleShot(200, to_front)
    QTimer.singleShot(1500, to_front)
    # a study file given on the command line (or opened from Explorer) opens once the window is up
    files = [a for a in sys.argv[1:] if a.lower().endswith((".ssproj", ".flow", ".impact")) and os.path.isfile(a)]
    for f_ in files:
        QTimer.singleShot(1200, lambda q=f_: w.open_study(q))

    # one hook for every unexpected error (sys.excepthook, threading.excepthook, Qt's messages): a full report in
    # %LOCALAPPDATA%/SolverStudio/reports, a short plain message, the program keeps running (gui/crash.py)
    crash.install(w, app)
    # the open studies are autosaved (every few minutes, before every run, after an error); a session that ended
    # without a clean exit is offered back once the window is up (gui/recovery.py)
    if not os.environ.get("SOLVERSTUDIO_NO_RECOVERY"):
        from .recovery import Recovery
        rec = Recovery()
        w.enable_recovery(rec)
        QTimer.singleShot(800, lambda: rec.offer(w))
    # a crash inside a native library (Qt, VTK, a solver binding) cannot be caught - but its Python call stack is
    # written to %LOCALAPPDATA%/SolverStudio/crash.log, so it can be found and fixed
    try:
        import faulthandler
        d = os.path.join(os.environ.get("LOCALAPPDATA", os.path.expanduser("~")), "SolverStudio")
        os.makedirs(d, exist_ok=True)
        app._crash_log = open(os.path.join(d, "crash.log"), "a", encoding="utf-8")
        faulthandler.enable(app._crash_log)
    except Exception:  # noqa: BLE001
        pass
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
