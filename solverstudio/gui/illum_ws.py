"""Illumination workspace: light sources given in lumens, mirrors, lenses, matte reflective surfaces and targets
applied to the faces and bodies of a CAD model; run on two independent light tracers (SolverStudio's own and
Mitsuba 3); illuminance maps (lux), light paths and a lit view that draws only what was computed."""
from __future__ import annotations

import csv
import os
import threading
import traceback

import numpy as np
from PySide6.QtCore import Qt, Signal, QObject, QSize
from PySide6.QtGui import QAction, QFont
from PySide6.QtWidgets import (QCheckBox, 
    QMainWindow, QToolBar, QTreeWidget, QTreeWidgetItem, QSplitter, QStackedWidget, QMessageBox, QDialog,
    QVBoxLayout, QHBoxLayout, QLabel, QComboBox, QDialogButtonBox, QFormLayout, QLineEdit, QPushButton,
    QFileDialog, QWidget, QTableWidget, QTableWidgetItem, QProgressBar, QPlainTextEdit, QAbstractItemView,
    QSpinBox, QMenu, QDoubleSpinBox,
)

from impactstudio.gui.icons import icon
from impactstudio.gui.panels import Panel, dspin
from impactstudio.gui.viewer import Viewer
from ..core import mesher
from ..modules.optics import illum_model as M, illum_scene as S, illum_trace as TR, illum_mitsuba as MI
from ..modules.optics import illum_example as EX

CURVATURE = 180          # elements per full circle on curved faces (2 degrees): lens and reflector shapes
MIN_RATIO = 0.002        # smallest facet = 0.2 % of the picking size, so small lenses get their own facets
VIEWS = ("Illuminance on the target (lux)", "Light paths (rays)", "Lit view (brightness)")
SCALES = ("Automatic", "Linear", "Logarithmic (dim light visible)")
ROLE_RGB = {"other": (150, 158, 168), "mirror": (214, 222, 232), "diffuse": (246, 243, 236), "lens": (150, 205, 230),
            "source": (255, 213, 74), "target": (186, 226, 190)}


def solvers_available():
    return ["SolverStudio light tracer"] + ([f"Mitsuba {MI.version()} light tracer"] if MI.available() else [])


class _Bridge(QObject):
    tess = Signal(object, str)
    line = Signal(str)
    done = Signal(object, str)


# ====================================================================== new study
class NewIllumDialog(QDialog):
    def __init__(self, parent):
        super().__init__(parent)
        self.setWindowTitle("New Illumination Study")
        lay = QFormLayout(self)
        self.name = QLineEdit("Illumination 1")
        lay.addRow("Name", self.name)
        self.src = QComboBox()
        self.src.addItem("Example: LED spotlight (reflector + lens) lighting a wall 2 m away", "example")
        self.src.addItem("CAD file (STEP, IGES, BREP, STL) - every part a solid", "file")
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
        note = QLabel("<span style='color:#555'>Then apply, from the toolbar: <b>Light Source</b> (lumens), "
                      "<b>Mirror</b>, <b>Lens</b>, <b>Reflective Surface</b> (matte) and <b>Target</b> (a flat face "
                      "where the light is measured). Every face not set absorbs all light.</span>")
        note.setWordWrap(True)
        lay.addRow(note)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self._ok)
        bb.rejected.connect(self.reject)
        lay.addRow(bb)
        self.study = None

    def _browse(self):
        p, _ = QFileDialog.getOpenFileName(self, "Model", os.path.expanduser("~"),
                                           "CAD (*.step *.stp *.iges *.igs *.brep *.stl);;STEP (*.step *.stp);;"
                                           "IGES (*.iges *.igs);;BREP (*.brep);;STL (*.stl)")
        if p:
            self.path.setText(p)
            self.src.setCurrentIndex(1)

    def _ok(self):
        if self.src.currentData() == "file":
            cad = self.path.text()
            if not os.path.isfile(cad):
                QMessageBox.warning(self, "New study", "Choose a geometry file.")
                return
            if cad.lower().endswith((".sldprt", ".sldasm")):
                QMessageBox.warning(self, "SOLIDWORKS file", "SOLIDWORKS part and assembly files cannot be opened "
                                    "directly. In SOLIDWORKS use File > Save As and choose STEP AP214 (*.step), then "
                                    "open that STEP file here.")
                return
            geo = {"kind": "file", "path": cad, "dims": {}, "scale_to_mm": 1.0, "source": cad}
        else:
            geo = EX.geometry()
        self.study = M.IllumStudy(name=self.name.text().strip() or "Illumination", geometry=geo)
        self.accept()


# ====================================================================== panels
class SourcePanel(Panel):
    wants_faces = True

    def __init__(self, ws, src: M.LightSource | None = None):
        super().__init__("Light Source", "light", ws)
        self.src = src
        f = self.group("Light")
        self.name = QLineEdit(src.name if src else f"Light source {len(ws.study.sources) + 1}")
        self.kind = QComboBox()
        for k, lab in M.SOURCE_TYPES.items():
            self.kind.addItem(icon("light"), lab, k)
        self.lm = dspin(src.lumens if src else 1000.0, 0.001, 1e9, 2, " lm", 100)
        f.addRow("Name", self.name)
        f.addRow("Type", self.kind)
        f.addRow("Luminous flux", self.lm)
        g = self.group("Position of the point (mm)")
        c = ws.model_centre()
        pos = src.position if src and src.kind == "point" else c
        self.pos = [dspin(float(v), -1e7, 1e7, 3, " mm", 10) for v in pos]
        for lab, w in zip("XYZ", self.pos):
            g.addRow(lab, w)
        self.pos_box = g.parentWidget()
        self.add_faces(src.faces if src else [], "Faces that give off the light")
        tip = QLabel("<span style='color:#555'><b>Luminous flux</b>: the total light the source gives off, in "
                     "lumens (the number on the lamp's or LED's data sheet). <b>Lambertian</b>: equal brightness "
                     "seen from every direction (most LEDs, frosted lamps). <b>Parallel beam</b>: every ray leaves "
                     "along the face's normal (sunlight, a laser, a collimated source). <b>Point</b>: the same "
                     "intensity in every direction, I = lumens / 4 pi candela.</span>")
        tip.setWordWrap(True)
        self.body.addWidget(tip)
        if src:
            self.kind.setCurrentIndex(self.kind.findData(src.kind))
        self.kind.currentIndexChanged.connect(self._mode)
        self._mode()

    def _mode(self):
        point = self.kind.currentData() == "point"
        self.pos_box.setVisible(point)
        self.faces.setVisible(not point)
        self.main.viewer.selectable = not point
        self.main.show_point_sources(extra=[v.value() for v in self.pos] if point else None)

    def apply(self):
        kind = self.kind.currentData()
        if self.lm.value() <= 0:
            raise ValueError("Enter the luminous flux in lumens (more than 0).")
        faces = [] if kind == "point" else list(self.faces.faces)
        if kind != "point" and not faces:
            raise ValueError("Select the face(s) that give off the light.")
        pos = [v.value() for v in self.pos]
        name = self.name.text().strip() or f"Light source {len(self.main.study.sources) + 1}"
        if self.src:
            self.src.name, self.src.kind, self.src.lumens, self.src.faces = name, kind, self.lm.value(), faces
            self.src.position = pos
        else:
            self.main.study.sources.append(M.LightSource(name, kind, self.lm.value(), faces, pos))


class SurfacePanel(Panel):
    """Mirror (specular) or Reflective Surface (matte, Lambertian)."""
    wants_faces = True

    def __init__(self, ws, kind, item: M.SurfaceSet | None = None):
        title = "Mirror" if kind == "mirror" else "Reflective Surface (matte)"
        super().__init__(title, "mirror" if kind == "mirror" else "matte", ws)
        self.kind_, self.item = kind, item
        self.presets = M.MIRRORS if kind == "mirror" else M.DIFFUSE
        lst = ws.study.mirrors if kind == "mirror" else ws.study.diffuse
        f = self.group("Surface")
        self.name = QLineEdit(item.name if item else f"{'Mirror' if kind == 'mirror' else 'Matte surface'} {len(lst) + 1}")
        self.mat = QComboBox()
        for k in self.presets:
            self.mat.addItem(k)
        self.mat.addItem(M.CUSTOM)
        self.refl = dspin(100.0 * (item.reflectance if item else list(self.presets.values())[0][0]), 0, 100, 2, " %", 1)
        self.srclab = QLabel()
        self.srclab.setWordWrap(True)
        f.addRow("Name", self.name)
        f.addRow("Material", self.mat)
        f.addRow("Reflectance", self.refl)
        f.addRow(self.srclab)
        self.add_faces(item.faces if item else [], "Faces with this surface")
        tip = QLabel("<span style='color:#555'>" + (
            "<b>Mirror</b>: specular - each ray leaves at the angle it came in (coated mirror, polished metal). "
            if kind == "mirror" else
            "<b>Matte</b> (Lambertian): reflected light leaves in every direction alike (paper, flat paint, "
            "a reflectance standard). ") +
            "The reflectance is the share of the light reflected; the rest is absorbed by the surface.</span>")
        tip.setWordWrap(True)
        self.body.addWidget(tip)
        self.mat.setCurrentText(item.preset if item and item.preset in self.presets else
                                (M.CUSTOM if item else list(self.presets)[0]))
        self.mat.currentTextChanged.connect(self._preset)
        self._preset(self.mat.currentText(), init=item is not None)

    def _preset(self, name, init=False):
        if name in self.presets:
            if not init:
                self.refl.setValue(100.0 * self.presets[name][0])
            self.refl.setEnabled(False)
            self.srclab.setText(f"<span style='color:#555'>Source: {self.presets[name][1]}</span>")
        else:
            self.refl.setEnabled(True)
            self.srclab.setText("<span style='color:#555'>Your own value (e.g. from the supplier's data sheet).</span>")

    def apply(self):
        if not self.faces.faces:
            raise ValueError("Select at least one face.")
        r = self.refl.value() / 100.0
        name = self.name.text().strip() or "Surface"
        preset = self.mat.currentText()
        if self.item:
            self.item.name, self.item.faces, self.item.reflectance, self.item.preset = name, list(self.faces.faces), r, preset
        else:
            lst = self.main.study.mirrors if self.kind_ == "mirror" else self.main.study.diffuse
            lst.append(M.SurfaceSet(name, self.kind_, list(self.faces.faces), r, preset))


class LensPanel(Panel):
    wants_faces = True

    def __init__(self, ws, lens: M.Lens | None = None):
        super().__init__("Lens", "lens", ws)
        self.lens = lens
        f = self.group("Glass")
        self.name = QLineEdit(lens.name if lens else f"Lens {len(ws.study.lenses) + 1}")
        self.glass = QComboBox()
        for k in M.GLASSES:
            self.glass.addItem(k)
        self.glass.addItem(M.CUSTOM)
        self.n = QDoubleSpinBox()
        self.n.setDecimals(4)
        self.n.setRange(1.0001, 4.0)
        self.n.setSingleStep(0.001)
        self.n.setValue(lens.n if lens else list(M.GLASSES.values())[0][0])
        self.srclab = QLabel()
        self.srclab.setWordWrap(True)
        f.addRow("Name", self.name)
        f.addRow("Glass", self.glass)
        f.addRow("Refractive index n", self.n)
        f.addRow(self.srclab)
        faces = []
        if lens and ws.tess is not None:
            faces = [int(fc) for fc, b in ws.tess.face_body if int(b) in lens.bodies]
        self.add_faces(faces, "Click a face of each lens body (the whole body becomes glass)")
        tip = QLabel("<span style='color:#555'>Every face of the body becomes a glass/air surface: light "
                     "refracts (Snell's law) and part of it reflects (Fresnel), with total internal reflection "
                     "where it applies. Clear glass, one colour: the index is the catalogue n<sub>d</sub> "
                     "(587.6 nm); no absorption inside. Polarisation is not followed: each surface reflects the "
                     "average of its s and p Fresnel reflectances (exact for one surface; a glass plate at 45 deg "
                     "passes 0.36 % too little). A lens must be a closed solid that touches no other part.</span>")
        tip.setWordWrap(True)
        self.body.addWidget(tip)
        self.glass.setCurrentText(lens.glass if lens and lens.glass in M.GLASSES else
                                  (M.CUSTOM if lens else list(M.GLASSES)[0]))
        self.glass.currentTextChanged.connect(self._preset)
        self._preset(self.glass.currentText(), init=lens is not None)

    def on_face(self, face, ctrl):
        """A click picks (or drops) the whole body, so it is clear what becomes glass."""
        t = self.main.tess
        if t is None:
            return
        b = t.body_of_face(int(face))
        body = [int(fc) for fc, bb in t.face_body if int(bb) == b]
        if int(face) in self.faces.faces:
            self.faces.set_faces([f for f in self.faces.faces if f not in body])
        else:
            self.faces.set_faces(list(self.faces.faces) + body)

    def _preset(self, name, init=False):
        if name in M.GLASSES:
            if not init:
                self.n.setValue(M.GLASSES[name][0])
            self.n.setEnabled(False)
            self.srclab.setText(f"<span style='color:#555'>Source: {M.GLASSES[name][1]}</span>")
        else:
            self.n.setEnabled(True)
            self.srclab.setText("<span style='color:#555'>Your own value (n<sub>d</sub> from the glass "
                                "maker's data sheet).</span>")

    def apply(self):
        t = self.main.tess
        bodies = sorted({t.body_of_face(int(f)) for f in self.faces.faces}) if t is not None else []
        if not bodies:
            raise ValueError("Click a face of the lens body.")
        name = self.name.text().strip() or "Lens"
        g = self.glass.currentText()
        if self.lens:
            self.lens.name, self.lens.bodies, self.lens.glass, self.lens.n = name, bodies, g, self.n.value()
        else:
            self.main.study.lenses.append(M.Lens(name, bodies, g, self.n.value()))


class TargetPanel(Panel):
    wants_faces = True

    def __init__(self, ws, tg: M.Target | None = None):
        super().__init__("Target", "target", ws)
        self.tg = tg
        f = self.group("Target")
        self.name = QLineEdit(tg.name if tg else f"Target {len(ws.study.targets) + 1}")
        f.addRow("Name", self.name)
        self.add_faces(tg.faces if tg else [], "Flat face(s) where the light is measured")
        tip = QLabel("<span style='color:#555'>The illuminance (lux = lumens per square metre) on these faces is "
                     "mapped on a grid of square cells (Settings). A target must be flat: one face, or faces in "
                     "one plane. It keeps its own surface: black, or matte if you made it a Reflective Surface "
                     "(a white wall then lights the room back).</span>")
        tip.setWordWrap(True)
        self.body.addWidget(tip)

    def apply(self):
        if not self.faces.faces:
            raise ValueError("Select at least one flat face.")
        name = self.name.text().strip() or "Target"
        if self.tg:
            self.tg.name, self.tg.faces = name, list(self.faces.faces)
        else:
            self.main.study.targets.append(M.Target(name, list(self.faces.faces)))


class SettingsPanel(Panel):
    def __init__(self, ws):
        super().__init__("Settings", "settings", ws)
        st = ws.study
        f = self.group("Rays")
        self.rays = QSpinBox()
        self.rays.setRange(10_000, 500_000_000)
        self.rays.setSingleStep(1_000_000)
        self.rays.setGroupSeparatorShown(True)
        self.rays.setValue(int(st.rays))
        self.cells = QSpinBox()
        self.cells.setRange(4, 400)
        self.cells.setValue(int(st.cells))
        self.seed = QSpinBox()
        self.seed.setRange(1, 1_000_000)
        self.seed.setValue(int(st.seed))
        f.addRow("Rays (SolverStudio tracer)", self.rays)
        f.addRow("Map cells across a target", self.cells)
        f.addRow("Random seed", self.seed)
        g = self.group("Physics")
        self.pol = QCheckBox("Follow polarisation through lenses (s and p separately)")
        self.pol.setChecked(bool(getattr(st, "polarized", False)))
        self.pol.setToolTip("Light that has crossed a tilted glass surface is partly polarised, and the next surface "
                            "treats s and p differently. Off: every surface uses the unpolarised average (0.4 % low "
                            "for a slab at 45 deg, 1.5 % at 60 deg).")
        g.addRow(self.pol)
        tip = QLabel("<span style='color:#555'>Mitsuba traces a quarter as many rays on the processor (as many on an "
                     "NVIDIA graphics card). Both are Monte Carlo methods: the answer carries a statistical uncertainty "
                     "that falls as 1 / sqrt(rays). The results say when there are too few rays on a target to check "
                     "the two solvers against each other; finer maps need more rays. With polarisation, Mitsuba's side "
                     "is a light loop of this app on Mitsuba's ray tracing and Mueller matrices (Mitsuba's own light "
                     "tracer does not follow polarisation).</span>")
        tip.setWordWrap(True)
        self.body.addWidget(tip)

    def apply(self):
        st = self.main.study
        st.rays, st.cells, st.seed = self.rays.value(), self.cells.value(), self.seed.value()
        st.polarized = self.pol.isChecked()


# ====================================================================== workspace
class IllumWorkspace(QMainWindow):
    def __init__(self, study: M.IllumStudy, workdir: str):
        super().__init__()
        self.study, self.workdir = study, workdir
        self.tess = None
        self.scene = None
        self.results = []
        self.verdict = None
        self.outcome = None
        self.panel = None
        self.results_panel = None
        self._quiet = False
        self._dlg = None
        self.bridge = _Bridge()
        self.bridge.tess.connect(self._tess_done)
        self.bridge.done.connect(self._run_done)
        self.viewer = Viewer(self)
        self.viewer.sig.face_clicked.connect(self._face)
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
        self.split = sp
        tb = QToolBar()
        tb.setIconSize(QSize(32, 32))
        tb.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
        tb.setMovable(False)
        self.addToolBar(tb)
        for text, ic, slot in (("Light Source", "light", lambda: self.show_panel(SourcePanel(self))),
                               ("Mirror", "mirror", lambda: self.show_panel(SurfacePanel(self, "mirror"))),
                               ("Lens", "lens", lambda: self.show_panel(LensPanel(self))),
                               ("Reflective Surface", "matte", lambda: self.show_panel(SurfacePanel(self, "diffuse"))),
                               ("Target", "target", lambda: self.show_panel(TargetPanel(self))),
                               ("Settings", "settings", lambda: self.show_panel(SettingsPanel(self))),
                               ("Run", "run", self.run), ("Results", "results", self.show_results)):
            a = QAction(icon(ic), text, self)
            a.triggered.connect(slot)
            tb.addAction(a)
        tb.addSeparator()
        tb.addAction(self.viewer.section_action(self))
        os.makedirs(workdir, exist_ok=True)
        self._tree()
        threading.Thread(target=self._load_geo, daemon=True).start()

    # ------------------------------------------------------------------ geometry
    def mesh_for_picking(self):
        return self.tess

    def model_centre(self):
        if self.tess is None:
            return [0.0, 0.0, 0.0]
        P = self.tess.nodes
        return [float(x) for x in 0.5 * (P.min(axis=0) + P.max(axis=0))]

    def _load_geo(self):
        try:
            t = mesher.run_mesher(self.study.geometry, "tess", 1.0, MIN_RATIO, os.path.join(self.workdir, "geometry"),
                                  curvature=CURVATURE)
            self.bridge.tess.emit(t, "")
        except Exception as e:  # noqa: BLE001
            self.bridge.tess.emit(None, str(e))

    def _tess_done(self, t, err):
        if t is None:
            if not self._quiet:
                QMessageBox.warning(self, "SolverStudio", f"Could not load the geometry:\n{err}")
            return
        self.tess = t
        st = self.study
        if st.geometry.get("source") == "example" and not (st.sources or st.mirrors or st.lenses or st.diffuse or
                                                           st.targets):
            try:
                EX.apply(st, t)
            except Exception as e:  # noqa: BLE001
                QMessageBox.warning(self, "SolverStudio", f"Could not set up the example:\n{e}")
        self._tree()
        self.redraw(reset=True)

    # ------------------------------------------------------------------ tree
    def _tree(self):
        t = self.tree
        t.clear()
        st = self.study
        root = QTreeWidgetItem(t, [f"{st.name} (Illumination)"])
        root.setIcon(0, icon("light"))
        f = QFont()
        f.setBold(True)
        root.setFont(0, f)

        def group(label, ic, kind, items):
            g = QTreeWidgetItem(root, [f"{label} ({len(items)})"])
            g.setIcon(0, icon(ic))
            g.setData(0, Qt.UserRole, ("add", kind))
            for i, it in enumerate(items):
                c = QTreeWidgetItem(g, [it.describe()])
                c.setIcon(0, icon(ic))
                c.setData(0, Qt.UserRole, (kind, i))
        group("Light sources", "light", "source", st.sources)
        group("Mirrors", "mirror", "mirror", st.mirrors)
        group("Lenses", "lens", "lens", st.lenses)
        group("Reflective surfaces (matte)", "matte", "diffuse", st.diffuse)
        group("Targets", "target", "target", st.targets)
        it = QTreeWidgetItem(root, ["Every other face: absorbs all light (black)"])
        it.setIcon(0, icon("body"))
        it = QTreeWidgetItem(root, [f"Settings: {st.rays:,} rays, map {st.cells} cells across"
                                    + (", polarisation followed" if getattr(st, "polarized", False) else "")])
        it.setIcon(0, icon("settings"))
        it.setData(0, Qt.UserRole, ("settings", 0))
        it = QTreeWidgetItem(root, ["Solvers: " + " + ".join(solvers_available())])
        it.setIcon(0, icon("settings"))
        lab = {"verified": " - VERIFIED", "disagree": " - UNVERIFIED (solvers disagree)",
               "noisy": " - UNVERIFIED (too few rays to check)",
               "single": " - single solver"}.get(self.verdict[0], "") if self.verdict else " (not run)"
        it = QTreeWidgetItem(root, ["Results" + lab])
        it.setIcon(0, icon("results"))
        it.setData(0, Qt.UserRole, ("results", 0))
        t.expandAll()

    def _items(self, kind):
        st = self.study
        return {"source": st.sources, "mirror": st.mirrors, "diffuse": st.diffuse, "lens": st.lenses,
                "target": st.targets}.get(kind)

    def _panel_for(self, kind, item=None):
        if kind == "source":
            return SourcePanel(self, item)
        if kind in ("mirror", "diffuse"):
            return SurfacePanel(self, kind, item)
        if kind == "lens":
            return LensPanel(self, item)
        if kind == "target":
            return TargetPanel(self, item)
        if kind == "settings":
            return SettingsPanel(self)
        return None

    def _edit_item(self, item, _c=0):
        d = item.data(0, Qt.UserRole)
        if not d:
            return
        kind, i = d
        if kind == "results":
            self.show_results()
        elif kind == "add":
            p = self._panel_for(i)
            if p:
                self.show_panel(p)
        else:
            lst = self._items(kind)
            p = self._panel_for(kind, lst[i] if lst is not None else None)
            if p:
                self.show_panel(p)

    def _tree_menu(self, pos):
        item = self.tree.itemAt(pos)
        d = item.data(0, Qt.UserRole) if item else None
        if not d:
            return
        kind, i = d
        m = QMenu(self)
        if kind == "add":
            m.addAction(icon("new"), "Add...", lambda: self._edit_item(item))
        elif kind in ("source", "mirror", "diffuse", "lens", "target"):
            m.addAction(icon("settings"), "Edit...", lambda: self._edit_item(item))
            m.addAction(icon("cancel"), "Delete", lambda: self.delete(kind, i))
        else:
            return
        m.exec(self.tree.viewport().mapToGlobal(pos))

    def delete(self, kind, i):
        lst = self._items(kind)
        if lst is not None and 0 <= i < len(lst):
            lst.pop(i)
            self.results, self.verdict, self.outcome = [], None, None
            self.close_results()
            self._tree()
            self.redraw()

    # ------------------------------------------------------------------ panels
    def show_panel(self, p):
        if self.tess is None or p is None:
            if p is not None:
                p.deleteLater()
            return
        self.close_results()
        self.close_panel()
        self.panel = p
        self.left.addWidget(p)
        self.left.setCurrentWidget(p)
        # close_panel() of the previous panel turned picking off and cleared the highlight: set both for this one
        if isinstance(p, SourcePanel):
            p._mode()
        else:
            self.viewer.selectable = p.wants_faces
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
            self.results, self.verdict, self.outcome = [], None, None
        self._tree()
        self.redraw()

    def _face(self, f, ctrl):
        if self.panel is not None and self.panel.faces is not None and self.panel.faces.isVisible():
            self.panel.on_face(f, ctrl)

    # ------------------------------------------------------------------ drawing
    def role_of_faces(self):
        """face tag -> role name for the colours of the set-up view."""
        st = self.study
        r = {}
        for d in st.diffuse:
            r.update({f: "diffuse" for f in d.faces})
        for m in st.mirrors:
            r.update({f: "mirror" for f in m.faces})
        if self.tess is not None:
            for le in st.lenses:
                r.update({int(f): "lens" for f, b in self.tess.face_body if int(b) in le.bodies})
        for tg in st.targets:
            r.update({f: "target" for f in tg.faces})
        for s in st.sources:
            if s.kind != "point":
                r.update({f: "source" for f in s.faces})
        return r

    def _colour_surface(self):
        """Colour the picking surface by what was applied to each face (direct RGB cell colours)."""
        v = self.viewer
        if v.surface is None or v.surface_actor is None:
            return
        roles = self.role_of_faces()
        tf = np.asarray(v.surface.cell_data["face"])
        rgb = np.tile(np.array(ROLE_RGB["other"], np.uint8), (len(tf), 1))
        for f, role in roles.items():
            rgb[tf == f] = ROLE_RGB[role]
        # the drawn surface is a copy (normals split at sharp edges) that is rebuilt on every update, so the colours
        # go on the picking surface itself and the actor is re-made with the same name (picking keeps working: the
        # copy keeps the cell order)
        v.surface.cell_data["role_rgb"] = rgb
        v.surface_actor = v.add_mesh(v.surface, scalars="role_rgb", rgb=True, smooth_shading=True,
                                     split_sharp_edges=True, pickable=True, specular=0.3, name="surface",
                                     reset_camera=False)

    def show_point_sources(self, extra=None):
        """Yellow balls at the point light sources (and at the one being edited)."""
        import pyvista as pv
        v = self.viewer
        for k in range(8):
            v.remove_actor(f"point_src{k}")
        pts = [s.position for s in self.study.sources if s.kind == "point"]
        if extra is not None:
            pts = pts + [extra]
        if self.tess is None:
            return
        P = self.tess.nodes
        r = 0.012 * float(np.linalg.norm(P.max(axis=0) - P.min(axis=0)))
        for k, p in enumerate(pts[:8]):
            v.add_mesh(pv.Sphere(radius=r, center=p), color="#ffcc00", pickable=False, name=f"point_src{k}",
                       reset_camera=False)
        v.render()

    def redraw(self, reset=False):
        if self.tess is None or self.results_panel is not None:
            return
        t = self.tess
        self.viewer.show_surface(t.nodes, t.tris, t.tri_face, reset=reset, face_body=getattr(t, "face_body", None))
        self._colour_surface()
        self.show_point_sources()
        if self.panel is not None and self.panel.faces is not None:
            self.viewer.set_selection(self.panel.faces.faces)
        self.viewer.render()

    # ------------------------------------------------------------------ run
    def build_scene(self):
        t = self.tess
        return S.build(t.nodes, t.tris, t.tri_face, t.face_body, t.bodies, self.study, t.body_names)

    def issues(self):
        """Why the study cannot run now ([] = ready). No pop-ups (Run All)."""
        if self.tess is None:
            return ["the geometry is still loading"]
        try:
            self.build_scene()
        except ValueError as e:
            return [str(e)]
        return []

    def run(self):
        if self.tess is None:
            if not self._quiet:
                QMessageBox.information(self, "SolverStudio", "The geometry is still loading.")
            return
        self.close_panel()
        self.close_results()
        try:
            sc = self.build_scene()
        except ValueError as e:
            if not self._quiet:
                QMessageBox.warning(self, "SolverStudio", str(e))
            self.bridge.done.emit(None, str(e))
            return
        st = self.study
        n_mi = max(100_000, int(st.rays) // 4)
        dlg = QDialog(self)
        dlg.setWindowTitle(f"Running {st.name}")
        dlg.resize(720, 360)
        v = QVBoxLayout(dlg)
        v.addWidget(QLabel(f"{sc.lumens_total:g} lm from {len(sc.sources)} source(s), {len(sc.tris):,} triangles; "
                           f"{st.rays:,} rays (SolverStudio) + the Mitsuba check ({st.rays:,} on an NVIDIA graphics "
                           f"card, {n_mi:,} on the processor)"))
        bar = QProgressBar()
        bar.setRange(0, 0)
        v.addWidget(bar)
        log = QPlainTextEdit()
        log.setReadOnly(True)
        v.addWidget(log, 1)
        self.bridge.line.connect(log.appendPlainText)
        self._dlg = dlg

        def work():
            try:
                pol = bool(getattr(st, "polarized", False))
                res = [TR.run(sc, int(st.rays), seed=int(st.seed), record_paths=400, log=self.bridge.line.emit,
                              polarized=pol)]
                if MI.available():
                    gpu = MI.gpu_available()          # a child process, once per session (never Mitsuba in here)
                    self.bridge.line.emit("Mitsuba light tracer (independent check)" +
                                          (f" on the graphics card ({MI.gpu_name()})..." if gpu else
                                           " on the processor..."))
                    # on the card the check is cheap: as many rays as SolverStudio's own (a tighter cross-check)
                    res.append(MI.run(sc, int(st.rays) if gpu else n_mi, seed=int(st.seed), workdir=self.workdir,
                                      log=self.bridge.line.emit, device="gpu" if gpu else "cpu", polarized=pol))
                self.bridge.done.emit((sc, res), "")
            except Exception as ex:  # noqa: BLE001
                self.bridge.done.emit(None, f"{ex}\n{traceback.format_exc()[-1500:]}")
        threading.Thread(target=work, daemon=True).start()
        dlg.show()

    def _run_done(self, payload, err):
        try:
            self.bridge.line.disconnect()
        except (RuntimeError, TypeError):
            pass
        if self._dlg is not None:
            self._dlg.close()
            self._dlg = None
        if payload is None:
            self.outcome = ("failed", (err or "unknown error").strip().splitlines()[0])
            if not self._quiet and self.tess is not None and err and "Traceback" in err:
                QMessageBox.warning(self, "SolverStudio", f"Run failed:\n{err}")
            return
        self.scene, self.results = payload
        self.verdict = M.verdict(self.scene, self.results)
        status, names, rows = self.verdict
        ratios = [sp / tol for _k, _v, sp, tol, _n in rows if sp is not None and tol]
        self.outcome = (status, f"{len(names)} solver(s)" +
                        (f", largest difference / tolerance {max(ratios):.2g}" if ratios else ""))
        self._tree()
        self.show_results()

    def show_results(self):
        if not self.results:
            if not self._quiet:
                QMessageBox.information(self, "SolverStudio", "Run the study first.")
            return
        self.close_panel()
        if self.results_panel is None:
            tot = sum(self.split.sizes())
            self.split.setSizes([min(560, tot // 2), tot - min(560, tot // 2)])    # room for the solver columns
            self.results_panel = IllumResultsPanel(self)
            self.left.addWidget(self.results_panel)
        self.left.setCurrentWidget(self.results_panel)

    def close_results(self):
        if self.results_panel is not None:
            self.left.removeWidget(self.results_panel)
            self.results_panel.deleteLater()
            self.results_panel = None
            self.left.setCurrentWidget(self.tree)
            tot = sum(self.split.sizes())
            self.split.setSizes([400, max(tot - 400, 400)])
            self.redraw()


# ====================================================================== results
STATUS_TEXT = {
    "verified": ("VERIFIED: the two light tracers agree on every checked output within its tolerance, and there "
                 "were enough rays to tell.", "#1e7d32"),
    "disagree": ("UNVERIFIED: the light tracers disagree beyond the tolerance. Do not use these numbers until the "
                 "cause is found.", "#c62828"),
    "noisy": ("UNVERIFIED: too few rays reached a target to check the two tracers against each other. Raise the "
              "number of rays (Settings) or use fewer map cells.", "#b26a00"),
    "single": ("NOT CROSS-CHECKED: only one light tracer is installed (Mitsuba is missing).", "#b26a00"),
}


class IllumResultsPanel(QWidget):
    def __init__(self, ws: IllumWorkspace):
        super().__init__()
        self.ws = ws
        lay = QVBoxLayout(self)
        status, names, rows = ws.verdict
        txt, col = STATUS_TEXT[status]
        ban = QLabel(f"<b>{txt}</b>")
        ban.setWordWrap(True)
        ban.setStyleSheet(f"color:white;background:{col};padding:8px;border-radius:4px;")
        lay.addWidget(ban)
        from PySide6.QtWidgets import QHeaderView
        one = len(ws.scene.targets) == 1
        tbl = QTableWidget(len(rows), len(names) + 2)
        tbl.setHorizontalHeaderLabels(["Output"] + [n.split(" light tracer")[0].replace("SolverStudio", "Own tracer")
                                                    for n in names] + ["Diff. / tol."])
        for i, (k, vals, spread, tol, noise) in enumerate(rows):
            lab = k.split(": ", 1)[1] if one and ": " in k else k       # one target: its name is in the box below
            it = QTableWidgetItem(lab[:1].upper() + lab[1:])
            it.setToolTip(k + ("" if noise is None else f"\nstatistical uncertainty of the difference: "
                                                         f"{noise * 100:.2g} %"))
            tbl.setItem(i, 0, it)
            for j, v in enumerate(vals):
                tbl.setItem(i, j + 1, QTableWidgetItem("-" if v is None or not np.isfinite(v) else f"{v:.5g}"))
            tbl.setItem(i, len(names) + 1, QTableWidgetItem(
                "" if spread is None else f"{spread * 100:.2g} %" + (f" / {tol * 100:g} %" if tol else " (info)")))
        hh = tbl.horizontalHeader()
        hh.setSectionResizeMode(0, QHeaderView.Stretch)
        for c in range(1, len(names) + 2):
            hh.setSectionResizeMode(c, QHeaderView.ResizeToContents)
        tbl.setWordWrap(True)
        tbl.resizeRowsToContents()
        tbl.verticalHeader().setVisible(False)
        tbl.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table = tbl
        lay.addWidget(tbl, 1)
        f = QFormLayout()
        self.target = QComboBox()
        for tg in ws.scene.targets:
            self.target.addItem(icon("target"), tg.name.strip("'"))
        self.view = QComboBox()
        for v in VIEWS:
            self.view.addItem(v)
        self.solver = QComboBox()
        for r in ws.results:
            self.solver.addItem(r.solver)
        self.scale = QComboBox()
        for s in SCALES:
            self.scale.addItem(s)
        f.addRow("Target", self.target)
        f.addRow("View", self.view)
        f.addRow("Solver", self.solver)
        f.addRow("Colour scale", self.scale)
        lay.addLayout(f)
        self._aimed = None
        self.caption = QLabel()
        self.caption.setWordWrap(True)
        self.caption.setStyleSheet("color:#333;background:#f3f6fa;border:1px solid #c9d3de;padding:6px;")
        lay.addWidget(self.caption)
        for text, ic, slot in (("Illuminance across the target (graph)", "graph", self.graph),
                               ("Where the light goes", "results", self.balance),
                               ("Export map (CSV)...", "save", lambda: self.export_csv()),
                               ("3-D Model (glTF)...", "save", lambda: self.export_gltf())):
            b = QPushButton(icon(ic), text)
            b.clicked.connect(slot)
            lay.addWidget(b)
        close = QPushButton(icon("ok"), "Close results")
        close.clicked.connect(ws.close_results)
        lay.addWidget(close)
        self.target.currentIndexChanged.connect(lambda *_: self.redraw())
        self.view.currentIndexChanged.connect(lambda *_: self.redraw())
        self.solver.currentIndexChanged.connect(lambda *_: self.redraw())
        self.scale.currentIndexChanged.connect(lambda *_: self.redraw())
        self.redraw(reset=True)

    # ------------------------------------------------------------------ helpers
    def _res(self):
        return self.ws.results[max(self.solver.currentIndex(), 0)]

    def _k(self):
        return max(self.target.currentIndex(), 0)

    def _model_poly(self):
        import pyvista as pv
        t = self.ws.tess
        sc = self.ws.scene
        cells = np.hstack([np.full((len(sc.tris), 1), 3), sc.tris]).ravel()
        poly = pv.PolyData(t.nodes, cells)
        poly.cell_data["face"] = sc.tri_face
        return poly

    def _map_grid(self, tg, values, lift):
        """Cells of target tg as quads just in front of its face, with cell values; uncovered cells removed."""
        import pyvista as pv
        nu, nv = tg.nu, tg.nv
        u = np.arange(nu + 1) * tg.du
        v = np.arange(nv + 1) * tg.dv
        U, V = np.meshgrid(u, v)
        P = tg.o + U[..., None] * tg.eu + V[..., None] * tg.ev + lift * tg.n
        pts = P.reshape(-1, 3)
        idx = np.arange((nu + 1) * (nv + 1)).reshape(nv + 1, nu + 1)
        quads = np.stack([idx[:-1, :-1], idx[:-1, 1:], idx[1:, 1:], idx[1:, :-1]], axis=-1).reshape(-1, 4)
        vals = np.asarray(values, float).ravel()
        keep = np.isfinite(vals)
        cells = np.hstack([np.full((int(keep.sum()), 1), 4), quads[keep]]).ravel()
        g = pv.PolyData(pts, cells)
        g.cell_data["v"] = vals[keep]
        return g

    def _cell_noise(self, tg, r, k):
        """Typical relative standard error of a lit cell (median over cells with light)."""
        f, s = r.maps[k], r.maps_se[k]
        m = (f > 0) & (tg.cov >= 0.999 * tg.du * tg.dv)
        return float(np.median(s[m] / f[m])) if m.any() else float("nan")

    # ------------------------------------------------------------------ views
    def _aim(self, tg, face_on):
        """Camera on the lit side of the target: square on for the map, three-quarter for the other views."""
        vw = self.ws.viewer
        c = tg.o + 0.5 * tg.nu * tg.du * tg.eu + 0.5 * tg.nv * tg.dv * tg.ev
        z = np.array([0.0, 0.0, 1.0])
        flat = abs(float(tg.n @ z)) > 0.9                  # a floor / ceiling / table top
        if face_on:
            d = tg.n
            up = tg.ev if flat else z
        else:
            d = tg.n + 0.55 * tg.eu + 0.45 * tg.ev
            d = d / np.linalg.norm(d)
            up = tg.n if flat else z
        D = max(self.ws.scene.diag, 1.0)
        vw.camera_position = [tuple(c + d * D), tuple(c), tuple(up)]
        if face_on:
            h = 0.5 * np.array([tg.nu * tg.du, tg.nv * tg.dv])
            corners = np.array([c + s * h[0] * tg.eu + t * h[1] * tg.ev for s in (-1, 1) for t in (-1, 1)])
            lo, hi = corners.min(axis=0), corners.max(axis=0)
            vw.reset_camera(bounds=(lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]))
        else:
            vw.reset_camera()

    def _log_scale(self, lux):
        """Colour scale: the user's choice, or automatically logarithmic when the brightest cells are more than 30
        times the average lit cell (a spot with a dim surround)."""
        s = self.scale.currentText()
        if s.startswith("Linear"):
            return False
        if s.startswith("Logarithmic"):
            return True
        lit = lux[np.isfinite(lux) & (lux > 0)]
        return bool(lit.size and float(lit.max()) > 30.0 * float(lit.mean()))

    def redraw(self, *_, reset=False):
        ws = self.ws
        vw = ws.viewer
        cam = vw.camera_position
        vw.clear_actors()
        if vw.scalar_bars:
            vw.remove_scalar_bar()
        sc = ws.scene
        k = self._k()
        tg = sc.targets[k]
        r = self._res()
        diag = sc.diag
        poly = self._model_poly()
        view = self.view.currentIndex()
        tgt_faces = np.isin(poly.cell_data["face"], tg.faces)
        lux = tg.lux(r.maps[k])
        peak, _pse = M.peak(tg, r.maps[k], r.maps_se[k])
        avg = r.target_flux[k] / tg.area * 1e6
        if view == 0:
            vw.add_mesh(poly.extract_cells(np.nonzero(~tgt_faces)[0]).extract_surface(), color="#b8c0ca", opacity=0.35,
                        pickable=False, name="model", reset_camera=False)
            g = self._map_grid(tg, lux, 1e-3 * diag)
            top = float(np.nanmax(lux)) if np.isfinite(lux).any() else 1.0
            log = self._log_scale(lux)
            vw.add_mesh(g, scalars="v", cmap="inferno", name="map", pickable=False, reset_camera=False,
                        clim=(max(top, 1e-12) * 1e-3, max(top, 1e-12)) if log else (0.0, max(top, 1e-12)),
                        log_scale=log,
                        scalar_bar_args=dict(title="Illuminance [lux]" + (" (log)" if log else ""), vertical=True,
                                             position_x=0.86, position_y=0.12, height=0.76, width=0.07,
                                             color="black"))
            noise = self._cell_noise(tg, r, k)
            p = M.patch_cells(tg)
            self.caption.setText(
                f"<b>Illuminance on '{tg.name.strip(chr(39))}'</b>, computed by the {r.solver} "
                f"({r.nphot:,} rays): average {avg:,.4g} lux, peak {peak:,.4g} lux (on {p} x {p}-cell patches, as "
                f"checked). Each cell is {tg.du:.3g} x {tg.dv:.3g} mm; a single cell carries about "
                f"{noise * 100:.2g} % statistical noise. Only the cells on the target are drawn. Colour scale: "
                + ("logarithmic, 3 decades below the brightest cell (darker cells are black)." if log else
                   "linear from 0."))
        elif view == 1:
            vw.add_mesh(poly, color="#b8c0ca", opacity=0.3, pickable=False, name="model", reset_camera=False)
            tr = ws.results[0]
            lines = self._paths(tr, diag)
            if lines is not None:
                vw.add_mesh(lines, scalars="share", cmap="plasma", clim=(0.0, 1.0), line_width=1.5,
                            name="rays", pickable=False, reset_camera=False,
                            scalar_bar_args=dict(title="Share of the ray's light", vertical=True, position_x=0.86,
                                                 position_y=0.12, height=0.76, width=0.07, color="black"))
            self.caption.setText(
                f"<b>Light paths</b>: {len(tr.npath)} of the {tr.nphot:,} rays the SolverStudio tracer followed "
                "(the same rays, spread over the run). Colour = share of its light the ray still carries "
                "(mirrors and matte surfaces absorb part). Rays that leave the model are drawn as short stubs.")
        else:
            self._lit(poly, tg, lux, peak, r)
        key = (k, view == 0)
        if reset or key != self._aimed:            # new target, or between the square-on map and the other views
            self._aim(tg, face_on=view == 0)
            self._aimed = key
        else:
            vw.camera_position = cam
        vw.render()

    def _paths(self, tr, diag):
        import pyvista as pv
        pts, lines, share = [], [], []
        n0 = 0
        for p, nv in zip(tr.paths, tr.npath):
            nv = int(nv)
            if nv < 2:
                continue
            seg = []
            for j in range(nv):
                if p[j, 3] < 0:                   # escaped: direction -> a stub
                    q = seg[-1][0] + p[j, :3] * 0.25 * diag
                    seg.append((q, seg[-1][1]))
                else:
                    seg.append((p[j, :3], p[j, 3] / tr.w0))
            for j in range(len(seg)):
                pts.append(seg[j][0])
                share.append(seg[j - 1][1] if j > 0 else seg[0][1])
            lines.append([len(seg)] + list(range(n0, n0 + len(seg))))
            n0 += len(seg)
        if not lines:
            return None
        poly = pv.PolyData(np.array(pts, float))
        poly.lines = np.hstack(lines)
        poly.point_data["share"] = np.clip(np.array(share), 0.0, 1.0)
        return poly

    def _lit(self, poly, tg, lux, peak, r):
        vw = self.ws.viewer
        roles = self.ws.role_of_faces()
        fa = poly.cell_data["face"]
        groups = {}
        for f in np.unique(fa):
            groups.setdefault(roles.get(int(f), "other"), []).append(int(f))
        looks = {"mirror": dict(color="#e6ebf2", specular=1.0, specular_power=80, ambient=0.15, diffuse=0.4),
                 "lens": dict(color="#b8e2f2", opacity=0.35, specular=0.9, specular_power=60),
                 "diffuse": dict(color="#efece5", specular=0.05),
                 "source": dict(color="#ffd54a", ambient=0.6),
                 "other": dict(color="#6f7782", specular=0.2),
                 "target": dict(color="#efece5", specular=0.05)}
        for role, fs in groups.items():
            sel = np.isin(fa, fs) & ~np.isin(fa, tg.faces)
            if sel.any():
                vw.add_mesh(poly.extract_cells(np.nonzero(sel)[0]).extract_surface(), pickable=False, name=f"lit_{role}",
                            reset_camera=False, smooth_shading=True, split_sharp_edges=True, **looks[role])
        g = self._map_grid(tg, lux, 1e-3 * self.ws.scene.diag)
        top = max(float(peak) if np.isfinite(peak) else float(np.nanmax(lux)), 1e-12)
        g.cell_data["v"] = np.clip(g.cell_data["v"] / top, 0.0, 1.0) ** (1 / 2.2)   # display gamma
        vw.add_mesh(g, scalars="v", cmap="gray", clim=(0.0, 1.0), show_scalar_bar=False, name="lit_target",
                    pickable=False, reset_camera=False, lighting=False)
        self.caption.setText(
            f"<b>Lit view</b>: the brightness of '{tg.name.strip(chr(39))}' is the illuminance computed by the "
            f"{r.solver} (white = {top:,.4g} lux, the checked peak; display gamma 2.2). The other surfaces are drawn "
            "by material only - their lighting was not computed. Mirrors silver, lenses clear blue, matte "
            "surfaces off-white, absorbers dark.")

    # ------------------------------------------------------------------ tools
    def graph(self):
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure
        ws = self.ws
        k = self._k()
        tg = ws.scene.targets[k]
        d = QDialog(self)
        d.setWindowTitle("Illuminance across the target")
        d.resize(900, 460)
        fig = Figure(tight_layout=True)
        ax1, ax2 = fig.add_subplot(121), fig.add_subplot(122)
        r0 = ws.results[0]
        lux0 = tg.lux(r0.maps[k])
        iv, iu = np.unravel_index(int(np.nanargmax(np.nan_to_num(lux0, nan=-1))), lux0.shape)
        for r in ws.results:
            lux = tg.lux(r.maps[k])
            se = r.maps_se[k] / np.where(tg.cov > 0, tg.cov, np.nan) * 1e6
            u = (np.arange(tg.nu) + 0.5) * tg.du
            v = (np.arange(tg.nv) + 0.5) * tg.dv
            lab = r.solver.split(" light tracer")[0]
            ax1.errorbar(u, lux[iv, :], yerr=se[iv, :], label=lab, lw=1, capsize=0, elinewidth=0.6)
            ax2.errorbar(v, lux[:, iu], yerr=se[:, iu], label=lab, lw=1, capsize=0, elinewidth=0.6)
        ax1.set_xlabel("Across the target, first in-plane axis [mm]")
        ax2.set_xlabel("Across the target, second in-plane axis [mm]")
        for ax in (ax1, ax2):
            ax.set_ylabel("Illuminance [lux]")
            ax.grid(True, alpha=0.3)
            ax.legend()
        fig.suptitle("Through the brightest cell; bars = one standard error (statistical)")
        v = QVBoxLayout(d)
        v.addWidget(FigureCanvasQTAgg(fig))
        d.show()
        return d

    def balance_rows(self):
        """(where, lumens) from the SolverStudio tracer's bookkeeping."""
        ws = self.ws
        sc, st = ws.scene, ws.study
        tr = ws.results[0]
        rows = [(f"Lands on target '{tg.name.strip(chr(39))}' (incident)", tr.target_flux[k])
                for k, tg in enumerate(sc.targets)]
        used = set()

        def absorbed(faces):
            return sum(tr.face_absorbed.get(int(f), 0.0) for f in faces)
        for m in st.mirrors:
            rows.append((f"Absorbed by mirror '{m.name}'", absorbed(m.faces)))
            used |= set(m.faces)
        for dd in st.diffuse:
            rows.append((f"Absorbed by matte surface '{dd.name}'", absorbed(dd.faces)))
            used |= set(dd.faces)
        for s in st.sources:
            if s.kind != "point":
                rows.append((f"Falls back on the emitting face(s) of '{s.name}'", absorbed(s.faces)))
                used |= set(s.faces)
        for tg in st.targets:
            used |= set(tg.faces)
        rest = sum(v for f, v in tr.face_absorbed.items() if f not in used)
        rows.append(("Absorbed by every other (black) face", rest))
        rows.append(("Leaves the model (escapes)", tr.escaped))
        if tr.lost > 0:
            rows.append(("Still bouncing after 1000 reflections (not followed further)", tr.lost))
        return rows

    def balance(self):
        rows = self.balance_rows()
        d = QDialog(self)
        d.setWindowTitle("Where the light goes")
        d.resize(620, 380)
        v = QVBoxLayout(d)
        lab = QLabel(f"From the SolverStudio light tracer only ({self.ws.results[0].nphot:,} rays; Mitsuba does not "
                     f"report this, so it is not cross-checked). Source: {self.ws.scene.lumens_total:g} lm. "
                     "Light that lands on a matte target is counted there and may be reflected on.")
        lab.setWordWrap(True)
        v.addWidget(lab)
        t = QTableWidget(len(rows), 3)
        t.setHorizontalHeaderLabels(["Where", "Lumens", "% of the source"])
        tot = self.ws.scene.lumens_total
        for i, (w, x) in enumerate(rows):
            t.setItem(i, 0, QTableWidgetItem(w))
            t.setItem(i, 1, QTableWidgetItem(f"{x:.4g}"))
            t.setItem(i, 2, QTableWidgetItem(f"{100 * x / tot:.3g}"))
        t.resizeColumnsToContents()
        t.horizontalHeader().setStretchLastSection(True)
        t.verticalHeader().setVisible(False)
        t.setEditTriggers(QAbstractItemView.NoEditTriggers)
        v.addWidget(t)
        d.show()
        return d

    def export_csv(self, path=None):
        ws = self.ws
        k = self._k()
        tg = ws.scene.targets[k]
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, "Export map", os.path.join(ws.workdir, "illuminance.csv"),
                                                  "CSV (*.csv)")
        if not path:
            return None
        c = tg.centers()
        with open(path, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["u_mm", "v_mm", "x_mm", "y_mm", "z_mm", "cell_area_mm2"] +
                       sum(([f"{r.solver} lux", f"{r.solver} std error lux"] for r in ws.results), []))
            luxs = [(tg.lux(r.maps[k]), r.maps_se[k] / np.where(tg.cov > 0, tg.cov, np.nan) * 1e6) for r in ws.results]
            for iv in range(tg.nv):
                for iu in range(tg.nu):
                    if tg.cov[iv, iu] <= 0:
                        continue
                    row = [f"{(iu + 0.5) * tg.du:.6g}", f"{(iv + 0.5) * tg.dv:.6g}"] + \
                          [f"{x:.6g}" for x in c[iv, iu]] + [f"{tg.cov[iv, iu]:.6g}"]
                    for lux, se in luxs:
                        row += [f"{lux[iv, iu]:.6g}", f"{se[iv, iu]:.3g}"]
                    w.writerow(row)
        return path

    def export_gltf(self, path=None):
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, "Export 3-D model", os.path.join(self.ws.workdir, "view.gltf"),
                                                  "glTF (*.gltf *.glb)")
        if path:
            path = self.ws.viewer.export_3d(path)
        return path
