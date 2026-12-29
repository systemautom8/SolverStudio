"""Illumination workspace: light sources given in lumens, mirrors, lenses, matte reflective surfaces and targets
applied to the faces and bodies of a CAD model; run on two independent light tracers (SolverStudio's own and
Mitsuba 3); illuminance maps (lux), light paths and a lit view that draws only what was computed."""
from __future__ import annotations

import csv
import os
import threading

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
from ..core import mesher, runctl
from ..modules.optics import illum_model as M, illum_scene as S, illum_trace as TR, illum_mitsuba as MI
from ..modules.optics import illum_example as EX
from ..modules.optics import illum_ies as IES, illum_spectra as SP
from . import crash
from .cad_unit import UnitBox, chosen_file, show_remarks
from .runguard import RunGuard, stop_button

CURVATURE = 180          # elements per full circle on curved faces (2 degrees): lens and reflector shapes
MIN_RATIO = 0.002        # smallest facet = 0.2 % of the picking size, so small lenses get their own facets
VIEWS = ("Illuminance on the target (lux)", "Light paths (rays)", "Lit view (brightness)",
         "Colour (as the eye sees it)")          # the last only after a colour run
SCALES = ("Automatic", "Linear", "Logarithmic (dim light visible)")
ROLE_RGB = {"other": (150, 158, 168), "mirror": (214, 222, 232), "diffuse": (246, 243, 236), "lens": (150, 205, 230),
            "source": (255, 213, 74), "target": (186, 226, 190)}
GEO_LOADING = "The geometry is still loading - try again when the model is shown."     # (review 2026-12-24)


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
        # typing or pasting a path chooses the file; a source chosen after that stays chosen
        self.path.textEdited.connect(lambda t: self.src.setCurrentIndex(self.src.findData("file")) if t.strip() else None)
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
        self.src.currentIndexChanged.connect(lambda *_a: self.unit.use(self.src.currentData() == "file"))
        note = QLabel("<span style='color:#555'>Then apply, from the toolbar: <b>Light Source</b> (lumens), "
                      "<b>Mirror</b>, <b>Lens</b>, <b>Reflective Surface</b> (matte) and <b>Target</b> (the face(s) "
                      "where the light is measured, flat or curved). Every face not set absorbs all light.</span>")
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
            cad = chosen_file(self, self.path, self.unit)
            if cad is None:
                return
            geo = {"kind": "file", "path": cad, "dims": {}, "scale_to_mm": self.unit.scale(), "source": cad}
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
        pos = src.position if src and src.kind in ("point", "ies") else c
        self.pos = [dspin(float(v), -1e7, 1e7, 3, " mm", 10) for v in pos]
        for lab, w in zip("XYZ", self.pos):
            g.addRow(lab, w)
        self.pos_box = g.parentWidget()
        h = self.group("Photometric file (IES LM-63, type C)")
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        self.ies_path = QLineEdit(getattr(src, "ies_path", "") if src else "")
        b = QPushButton("Browse...")
        b.clicked.connect(self._browse_ies)
        row.addWidget(self.ies_path, 1)
        row.addWidget(b)
        w = QWidget()
        w.setLayout(row)
        h.addRow("File", w)
        self.aim, wa = self._vec(getattr(src, "aim", None) if src else None, [0.0, 0.0, -1.0])
        self.zero, wz = self._vec(getattr(src, "zero_axis", None) if src else None, [1.0, 0.0, 0.0])
        h.addRow("Downward axis (nadir) X Y Z", wa)
        h.addRow("0-degree axis (length) X Y Z", wz)
        self.ies_info = QLabel()
        self.ies_info.setWordWrap(True)
        h.addRow(self.ies_info)
        self.ies_box = h.parentWidget()
        self.ies_path.editingFinished.connect(self._ies_info)
        cg = self.group("Colour (used when Settings > Colour and dispersion is on)")
        self.spec = QComboBox()
        for k, (lab, _u, _d) in SP.SPECTRA.items():
            self.spec.addItem(lab, k)
        self.spec_lab = QLabel("Value")
        self.spec_val = dspin(1.0, 1.0, 1e6, 1, "", 10)
        cg.addRow("Spectrum", self.spec)
        cg.addRow(self.spec_lab, self.spec_val)
        self.add_faces(src.faces if src else [], "Faces that give off the light")
        tip = QLabel("<span style='color:#555'><b>Luminous flux</b>: the total light the source gives off, in "
                     "lumens (the number on the lamp's or LED's data sheet). <b>Lambertian</b>: equal brightness "
                     "seen from every direction (most LEDs, frosted lamps). <b>Parallel beam</b>: every ray leaves "
                     "along the face's normal (sunlight, a laser, a collimated source). <b>Point</b>: the same "
                     "intensity in every direction, I = lumens / 4 pi candela. <b>Photometric file</b>: a "
                     "luminaire's measured light distribution (the .ies file from its maker); the lumens you enter "
                     "scale it. Aim it with its downward axis (the file's 0 deg vertical angle) and its 0-degree "
                     "axis (along the luminaire's length; horizontal angles turn anticlockwise seen from above). "
                     "<b>Colour</b>: white (equal energy), a blackbody at a colour temperature (an incandescent "
                     "lamp is about 2856 K), or a single wavelength.</span>")
        tip.setWordWrap(True)
        self.body.addWidget(tip)
        if src:
            self.kind.setCurrentIndex(self.kind.findData(src.kind))
            self.spec.setCurrentIndex(max(self.spec.findData(getattr(src, "spectrum", "white")), 0))
        self._spec_mode(init=src is not None)
        if src and getattr(src, "spectrum_value", 0.0):
            self.spec_val.setValue(float(src.spectrum_value))
        self.spec.currentIndexChanged.connect(lambda *_: self._spec_mode())
        self.kind.currentIndexChanged.connect(self._mode)
        self._mode()
        self._ies_info()

    @staticmethod
    def _vec(vals, default):
        row = QHBoxLayout()
        row.setContentsMargins(0, 0, 0, 0)
        spins = [dspin(float(v), -1e6, 1e6, 4, "", 0.1) for v in (vals if vals is not None else default)]
        for sp_ in spins:
            row.addWidget(sp_)
        w = QWidget()
        w.setLayout(row)
        return spins, w

    def _spec_mode(self, init=False):
        k = self.spec.currentData()
        _lab, unit, dflt = SP.SPECTRA[k]
        self.spec_val.setVisible(bool(unit))
        self.spec_lab.setVisible(bool(unit))
        if unit == "K":
            self.spec_lab.setText("Colour temperature")
            self.spec_val.setRange(500.0, 50000.0)
            self.spec_val.setSuffix(" K")
        elif unit == "nm":
            self.spec_lab.setText("Wavelength")
            self.spec_val.setRange(380.0, 780.0)
            self.spec_val.setSuffix(" nm")
        if unit and not init:
            self.spec_val.setValue(float(dflt))

    def _browse_ies(self):
        p, _ = QFileDialog.getOpenFileName(self, "Photometric file", os.path.dirname(self.ies_path.text()) or
                                           os.path.expanduser("~"), "IES photometric file (*.ies *.IES);;All files (*)")
        if p:
            self.ies_path.setText(p)
            self._ies_info()

    def _ies_info(self):
        path = self.ies_path.text().strip()
        if not path:
            self.ies_info.setText("<span style='color:#555'>Choose the luminaire's .ies file.</span>")
            return None
        try:
            ph = IES.read(path)
        except (OSError, ValueError) as e:
            self.ies_info.setText(f"<span style='color:#c62828'>{e}</span>")
            return None
        last = ph.h[-1]
        sym = ("the same all round" if len(ph.h) == 1 or last == 0 else "the same in each quadrant" if last == 90
               else "mirror image about one plane" if last == 180 else "no symmetry")
        own = ("absolute photometry (no lamp lumens)" if ph.lumens_per_lamp < 0 else
               f"{ph.n_lamps} x {ph.lumens_per_lamp:g} lm lamp(s)")
        self.ies_info.setText(f"<span style='color:#555'>{len(ph.v)} vertical x {len(ph.h)} horizontal angles, "
                              f"{sym}; the file: {own}, its candela values give {ph.flux():.4g} lm. Your luminous "
                              f"flux sets the total (the file's shape, your lumens).</span>")
        return ph

    def _mode(self):
        k = self.kind.currentData()
        point = k in ("point", "ies")
        self.pos_box.setVisible(point)
        self.ies_box.setVisible(k == "ies")
        self.faces.setVisible(not point)
        self.main.viewer.selectable = not point
        self.main.show_point_sources(extra=[v.value() for v in self.pos] if point else None)

    def apply(self):
        kind = self.kind.currentData()
        if self.lm.value() <= 0:
            raise ValueError("Enter the luminous flux in lumens (more than 0).")
        point = kind in ("point", "ies")
        faces = [] if point else list(self.faces.faces)
        if not point and not faces:
            raise ValueError("Select the face(s) that give off the light.")
        aim, zero = [v.value() for v in self.aim], [v.value() for v in self.zero]
        path = self.ies_path.text().strip()
        if kind == "ies":
            if not path or not os.path.isfile(path):
                raise ValueError("Choose the luminaire's photometric file (.ies).")
            if self._ies_info() is None:
                raise ValueError("The photometric file could not be read (see the message under it).")
            IES.frame(aim, zero)                      # a zero axis, or the 0-degree axis along the downward one
        pos = [v.value() for v in self.pos]
        name = self.name.text().strip() or f"Light source {len(self.main.study.sources) + 1}"
        spec = self.spec.currentData()
        sval = self.spec_val.value() if SP.SPECTRA[spec][1] else 0.0
        if not self.src:
            self.src = M.LightSource(name, kind, self.lm.value(), faces, pos)
            self.main.study.sources.append(self.src)
        s_ = self.src
        s_.name, s_.kind, s_.lumens, s_.faces, s_.position = name, kind, self.lm.value(), faces, pos
        s_.ies_path, s_.aim, s_.zero_axis = path, aim, zero
        s_.spectrum, s_.spectrum_value = spec, sval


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
                     "where it applies. Clear glass, no absorption inside. One colour: the index is the catalogue "
                     "n<sub>d</sub> (587.6 nm). With <b>Colour and dispersion</b> on (Settings), N-BK7 and fused "
                     "silica bend each wavelength by its own index (Sellmeier); other glasses keep n<sub>d</sub>. "
                     "Polarisation: by default each surface reflects the average of its s and p Fresnel "
                     "reflectances (a glass plate at 45 deg then passes 0.36 % too little); Settings can follow s "
                     "and p through every surface. A lens must be a closed solid that touches no other part.</span>")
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
        self.add_faces(tg.faces if tg else [], "Face(s) where the light is measured")
        tip = QLabel("<span style='color:#555'>The illuminance (lux = lumens per square metre) on these faces is "
                     "mapped. A flat target (one face, or faces in one plane) gets a grid of square cells "
                     "(Settings); a curved one (a dome, a cylinder, the inside of a sphere) is split into patches of "
                     "about 1 % of its area each, and the light that lands on each patch is counted where it lands. "
                     "Light counts on the side the face looks out of (into the air). It keeps its own surface: black, "
                     "or matte if you made it a Reflective Surface (a white wall then lights the room back).</span>")
        tip.setWordWrap(True)
        self.body.addWidget(tip)

    def apply(self):
        if not self.faces.faces:
            raise ValueError("Select at least one face.")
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
        self.col = QCheckBox("Colour and dispersion (wavelengths 380-780 nm)")
        self.col.setChecked(bool(getattr(st, "colour", False)))
        self.col.setToolTip("Each source's spectrum (Light Source > Colour) is split into 5 nm bands, N-BK7 and fused "
                            "silica lenses bend each wavelength by its own index, and the results add each target's "
                            "colour (CIE 1931 x, y) and a colour view. Off: one colour, every glass at n_d.")
        g.addRow(self.col)
        # (review 2026-12-24: "a quarter" alone was not true below 400,000 rays - the run's n_mi has a floor)
        tip = QLabel("<span style='color:#555'>Mitsuba traces a quarter as many rays on the processor, but at least "
                     "100,000 (as many on an NVIDIA graphics card). Both are Monte Carlo methods: the answer carries a "
                     "statistical uncertainty that falls as 1 / sqrt(rays). The results say when there are too few rays on a target to check "
                     "the two solvers against each other; finer maps need more rays. With polarisation, colour, a lamp "
                     "from a photometric file or a curved target, Mitsuba's side is a light loop of this app on "
                     "Mitsuba's ray tracing and Mueller matrices (Mitsuba's own light tracer does not follow "
                     "polarisation or dispersion, has no photometric lamp and measures on planes only).</span>")
        tip.setWordWrap(True)
        self.body.addWidget(tip)

    def apply(self):
        st = self.main.study
        st.rays, st.cells, st.seed = self.rays.value(), self.cells.value(), self.seed.value()
        st.polarized = self.pol.isChecked()
        st.colour = self.col.isChecked()


# ====================================================================== workspace
class IllumWorkspace(QMainWindow):
    def __init__(self, study: M.IllumStudy, workdir: str):
        super().__init__()
        self.study, self.workdir = study, workdir
        self.tess = None
        self.scene = None
        self.results = []
        self.verdict = None
        self.run_notes = []                      # what the last run's results must say (e.g. the Mitsuba check failed)
        self.outcome = None
        self.panel = None
        self.results_panel = None
        self._quiet = False
        self._dlg = None
        self._guard = None                       # the run going on (RunGuard), None when idle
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
        self.geo_error = None                 # (a new load: the last one's error no longer applies)
        try:
            t = mesher.run_mesher(self.study.geometry, "tess", 1.0, MIN_RATIO, os.path.join(self.workdir, "geometry"),
                                  curvature=CURVATURE)
            try:                                  # here, not in the window's thread at Run (seconds on a fine model)
                t._oriented = S.orientation(t.nodes, t.tris, t.tri_face, t.face_body, t.bodies)
            except Exception:  # noqa: BLE001 - build() then works it out itself (and reports what is wrong)
                pass
            self.bridge.tess.emit(t, "")
        except Exception as e:  # noqa: BLE001
            self.bridge.tess.emit(None, str(e))

    def _tess_done(self, t, err):
        self.geo_error = None if t is not None else crash.plain(err or "unknown error")   # (Run All reports it)
        if t is None:
            if not self._quiet:
                QMessageBox.warning(self, "SolverStudio", f"Could not load the geometry:\n{crash.plain(err)}")
            return
        self.tess = t
        if self.statusBar().currentMessage() == GEO_LOADING:
            self.statusBar().clearMessage()           # (it has loaded: the note of show_panel no longer applies)
        st = self.study
        if st.geometry.get("source") == "example" and not (st.sources or st.mirrors or st.lenses or st.diffuse or
                                                           st.targets):
            try:
                EX.apply(st, t)
            except Exception as e:  # noqa: BLE001
                if not self._quiet:                       # (Run All: no pop-up; found 2026-12-13)
                    QMessageBox.warning(self, "SolverStudio", f"Could not set up the example:\n{e}")
                self.statusBar().showMessage(f"Could not set up the example: {e}", 15000)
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
        show_remarks(root, self.tess)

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
                                    + (", polarisation followed" if getattr(st, "polarized", False) else "")
                                    + (", colour and dispersion" if getattr(st, "colour", False) else "")])
        it.setIcon(0, icon("settings"))
        it.setData(0, Qt.UserRole, ("settings", 0))
        it = QTreeWidgetItem(root, ["Solvers: " + " + ".join(solvers_available())])
        it.setIcon(0, icon("settings"))
        lab = {"verified": " - VERIFIED", "disagree": " - UNVERIFIED (solvers disagree)",
               "noisy": " - UNVERIFIED (too few rays to check)",
               "single": " - single solver"}.get(self.verdict[0], "") if self.verdict else \
            {"running": " (running...)", "stopped": " - stopped", "failed": " - run failed"}.get(self.run_status,
                                                                                                " (not run)")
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
        if self.is_running():
            return
        lst = self._items(kind)
        if lst is not None and 0 <= i < len(lst):
            lst.pop(i)
            self.results, self.verdict, self.outcome = [], None, None
            self.run_status = None                      # (the last run's status no longer applies; 2026-12-13)
            self.close_results()
            self._tree()
            self.redraw()

    # ------------------------------------------------------------------ panels
    def show_panel(self, p):
        if self.tess is None or p is None or self.is_running():
            if self.is_running() and not self._quiet:
                QMessageBox.information(self, "SolverStudio", "The study is running - stop the run (or wait for it "
                                                              "to finish) before changing it.")
            elif self.tess is None:       # (review 2026-12-24: the panel did not open, without a word)
                err = getattr(self, "geo_error", None)
                self.statusBar().showMessage(f"Could not load the geometry: {err}" if err else GEO_LOADING, 15000)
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
            self.run_status = None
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
            if s.kind not in ("point", "ies"):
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
        pts = [s.position for s in self.study.sources if s.kind in ("point", "ies")]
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
        return S.build(t.nodes, t.tris, t.tri_face, t.face_body, t.bodies, self.study, t.body_names,
                       oriented=getattr(t, "_oriented", None))

    def issues(self):
        """Why the study cannot run now ([] = ready). No pop-ups (Run All)."""
        if self.tess is None:
            err = getattr(self, "geo_error", None)
            return [f"the geometry could not be loaded: {err}"] if err else ["the geometry is still loading"]
        try:
            self.build_scene()
        except ValueError as e:
            return [str(e)]
        return []

    def run(self):
        if self.tess is None:
            if not self._quiet:
                err = getattr(self, "geo_error", None)      # (review 2026-12-24: a failed load said "still loading")
                QMessageBox.information(self, "SolverStudio", f"Could not load the geometry: {err}" if err else
                                        "The geometry is still loading.")
            return
        if self.is_running():
            if not self._quiet:
                QMessageBox.information(self, "SolverStudio", "The study is already running.")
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
        self.outcome = None                        # (a run that fails early must not report the last verdict)
        try:
            sc = self.build_scene()
        except ValueError as e:
            if not self._quiet:
                QMessageBox.warning(self, "SolverStudio", str(e))
            # refused before it started: not the last run's stopped / failed state (review 2026-12-24: _run_done then
            # showed a second error box, or said "stopped")
            self.run_status = None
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
        self.results, self.verdict = [], None
        g = self._guard = RunGuard(self, st.name, "illum")
        g.line.connect(log_view.appendPlainText)
        g.ended.connect(self._guard_ended)
        self.run_status = "running"
        self._tree()
        wd = self.workdir
        rays, seed, pol = int(st.rays), int(st.seed), bool(getattr(st, "polarized", False))

        def work(log):
            notes = []                            # what the results must say about the run (the run log is closed)
            with runctl.stage("SolverStudio light tracer"):
                res = [TR.run(sc, rays, seed=seed, record_paths=400, log=log, polarized=pol)]
            if MI.available():
                gpu = MI.gpu_available()          # a child process, once per session (never Mitsuba in here)
                log("Mitsuba light tracer (independent check)" +
                    (f" on the graphics card ({MI.gpu_name()})..." if gpu else " on the processor..."))
                # on the card the check is cheap: as many rays as SolverStudio's own (a tighter cross-check)
                try:
                    with runctl.stage("Mitsuba"):
                        res.append(MI.run(sc, rays if gpu else n_mi, seed=seed, workdir=wd, log=log,
                                          device="gpu" if gpu else "cpu", polarized=pol))
                except Exception as e:  # noqa: BLE001 - the own tracer's result stands, not cross-checked
                    # (found 2026-12-13: a failed check threw away the finished result of the first tracer)
                    log(f"Mitsuba check failed - the result is not cross-checked: {crash.plain(str(e))}")
                    # ... and the results say so, with the reason (review 2026-12-24: only the closed run log had
                    # it; the banner said Mitsuba was missing)
                    notes.append(f"The Mitsuba check did not finish: {crash.plain(str(e), 300)}")
            return (sc, res, notes)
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

    def _run_done(self, payload, err):
        if self._dlg is not None:
            self._dlg.close()
            self._dlg = None
        if payload is None:
            reason = crash.plain(err or "unknown error")
            if self.run_status == "stopped":
                self.outcome = ("stopped", reason.splitlines()[0])
                self.statusBar().showMessage(f"{self.study.name}: stopped - {reason}", 15000)
            elif self.run_status in ("running", "failed"):
                self.run_status = "failed"
                self.outcome = ("failed", reason.splitlines()[0])
                crash.run_failed(self, self.study.name, err, quiet=self._quiet)
            else:                                 # refused before it started (the message was shown by run())
                self.outcome = ("failed", reason.splitlines()[0])
            self._tree()
            return
        self.scene, self.results, self.run_notes = payload
        self.verdict = M.verdict(self.scene, self.results)
        status, names, rows = self.verdict
        ratios = [sp / tol for _k, _v, sp, tol, _n in rows if sp is not None and tol]
        self.outcome = (status, f"{len(names)} solver(s)" +
                        (f", largest difference / tolerance {max(ratios):.2g}" if ratios else "") +
                        "".join(f"; {n_[:1].lower()}{n_[1:]}" for n_ in self.run_notes))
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


def short_name(solver):
    """Column title for a solver: 'Own tracer', 'Mitsuba' or 'Mitsuba (loop)' (the full name is the tooltip)."""
    if solver.startswith("SolverStudio"):
        return "Own tracer"
    if solver.startswith("Mitsuba"):
        return "Mitsuba (loop)" if "loop" in solver else "Mitsuba"
    return solver.split(" light tracer")[0]


class IllumResultsPanel(QWidget):
    def __init__(self, ws: IllumWorkspace):
        super().__init__()
        self.ws = ws
        lay = QVBoxLayout(self)
        status, names, rows = ws.verdict
        txt, col = STATUS_TEXT[status]
        if status == "single" and MI.available():
            # Mitsuba is there but gave no result (review 2026-12-24: the banner said it was missing; the reason was
            # only in the closed run log)
            txt = "NOT CROSS-CHECKED: the Mitsuba check gave no result - only SolverStudio's own light tracer did."
        import html
        why = "".join(f"<br>{html.escape(n_)}" for n_ in getattr(ws, "run_notes", []))
        ban = QLabel(f"<b>{txt}</b>{why}")
        ban.setWordWrap(True)
        ban.setStyleSheet(f"color:white;background:{col};padding:8px;border-radius:4px;")
        lay.addWidget(ban)
        from . import evidence
        self.evidence = evidence.add(lay, "illumination", ws.study)
        from PySide6.QtWidgets import QHeaderView
        one = len(ws.scene.targets) == 1
        tbl = QTableWidget(len(rows), len(names) + 2)
        tbl.setHorizontalHeaderLabels(["Output"] + [short_name(n) for n in names] + ["Diff. / tol."])
        for j, n in enumerate(names):
            tbl.horizontalHeaderItem(j + 1).setToolTip(n)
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
        for v in VIEWS[:3] + (VIEWS[3:] if getattr(ws.scene, "spectral", False) else ()):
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

    def _map_grid(self, tg, values, lift, rgb=None):
        """Cells of target tg as quads just in front of its face, with cell values (and screen colours rgb, cells x
        3 in 0..1); uncovered cells removed. A curved target: its own triangles, lifted off the face along their
        normals, each with its patch's value."""
        import pyvista as pv
        if getattr(tg, "curved", False):
            sc = self.ws.scene
            T = sc.tris[tg.tris_idx]
            pts = (sc.nodes[T] + lift * sc.normal[tg.tris_idx][:, None, :]).reshape(-1, 3)
            vals = np.asarray(values, float).ravel()[tg.tri_cell]
            keep = np.isfinite(vals)
            idx = np.arange(3 * len(T)).reshape(-1, 3)[keep]
            g = pv.PolyData(pts, np.hstack([np.full((len(idx), 1), 3), idx]).ravel())
            g.cell_data["v"] = vals[keep]
            if rgb is not None:
                g.cell_data["rgb"] = (255 * np.asarray(rgb, float).reshape(-1, 3)[tg.tri_cell][keep]).astype(np.uint8)
            return g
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
        if rgb is not None:
            g.cell_data["rgb"] = (255 * np.asarray(rgb, float).reshape(-1, 3)[keep]).astype(np.uint8)
        return g

    def _cell_noise(self, tg, r, k):
        """Typical relative standard error of a lit cell (median over cells with light)."""
        f, s = r.maps[k], r.maps_se[k]
        # full cells only - a curved target's cells are its patches (du = dv = 1 is no area there: every lit patch
        # counts; found 2026-12-13 small domes showed "nan %")
        m = (f > 0) if getattr(tg, "curved", False) else (f > 0) & (tg.cov >= 0.999 * tg.du * tg.dv)
        return float(np.median(s[m] / f[m])) if m.any() else float("nan")

    # ------------------------------------------------------------------ views
    def _aim(self, tg, face_on):
        """Camera on the lit side of the target: square on for the map, three-quarter for the other views."""
        vw = self.ws.viewer
        z = np.array([0.0, 0.0, 1.0])
        if getattr(tg, "curved", False):
            # a curved target: a three-quarter view from the side its light comes from (its average normal), framed
            sc = self.ws.scene
            P = sc.nodes[np.unique(sc.tris[tg.tris_idx])]
            lo, hi = P.min(axis=0), P.max(axis=0)
            c = 0.5 * (lo + hi)
            n = tg.n if np.linalg.norm(tg.n) > 0.2 else np.array([0.6, -0.5, 0.62])   # closed: no single side
            side = np.cross(n, z) if abs(float(n @ z)) < 0.9 else np.array([1.0, 0.0, 0.0])
            d = n + 0.5 * side / max(np.linalg.norm(side), 1e-9) + 0.35 * z
            d = d / np.linalg.norm(d)
            D = max(sc.diag, 1.0)
            vw.camera_position = [tuple(c + d * D), tuple(c), tuple(z if abs(float(d @ z)) < 0.95 else (0, 1, 0))]
            vw.reset_camera(bounds=(lo[0], hi[0], lo[1], hi[1], lo[2], hi[2]))
            return
        c = tg.o + 0.5 * tg.nu * tg.du * tg.eu + 0.5 * tg.nv * tg.dv * tg.ev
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
            self._rest(poly, tgt_faces)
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
            if getattr(tg, "curved", False):
                cells_txt = (f"(on its {tg.nu} patches of about {tg.area / tg.nu:,.4g} mm<sup>2</sup>, "
                             f"{100.0 / tg.nu:.2g} % of the curved target each, as checked). A patch carries about "
                             f"{noise * 100:.2g} % statistical noise.")
            else:
                cells_txt = (f"(on {p} x {p}-cell patches, as checked). Each cell is {tg.du:.3g} x {tg.dv:.3g} mm; "
                             f"a single cell carries about {noise * 100:.2g} % statistical noise.")
            self.caption.setText(
                f"<b>Illuminance on '{tg.name.strip(chr(39))}'</b>, computed by the {r.solver} "
                f"({r.nphot:,} rays): average {avg:,.4g} lux, peak {peak:,.4g} lux {cells_txt} Only the target "
                "is drawn in colour. Colour scale: "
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
        elif view == 2:
            self._lit(poly, tg, lux, peak, r)
        else:
            self._rest(poly, tgt_faces)
            self._colour_view(tg, r, k, peak)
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

    def _rest(self, poly, tgt_faces):
        """The model without the target, see-through, for orientation - nothing when the target is the whole model
        (e.g. every face of a ball)."""
        ids = np.nonzero(~tgt_faces)[0]
        if len(ids):
            self.ws.viewer.add_mesh(poly.extract_cells(ids).extract_surface(), color="#b8c0ca", opacity=0.35,
                                    pickable=False, name="model", reset_camera=False)

    def _colour_view(self, tg, r, k, peak):
        """The target in the colours the eye would see: each cell's CIE XYZ converted to sRGB for the screen, the
        checked peak illuminance at full brightness."""
        with np.errstate(invalid="ignore", divide="ignore"):
            cov = np.where(tg.cov > 0, tg.cov, np.nan)
            X, Y, Z = r.maps_X[k] / cov, r.maps[k] / cov, r.maps_Z[k] / cov
        top = float(peak) / 1e6 if np.isfinite(peak) and peak > 0 else None
        rgb = SP.xyz_to_srgb(X, Y, Z, white_Y=top)
        g = self._map_grid(tg, Y * 1e6, 1e-3 * self.ws.scene.diag, rgb=rgb)
        self.ws.viewer.add_mesh(g, scalars="rgb", rgb=True, name="colour", pickable=False, reset_camera=False,
                                lighting=False)
        (x, y), (sx, sy) = r.chroma[k], r.chroma_se[k]
        if np.isfinite(sx) and np.isfinite(sy) and max(sx, sy) < 1e-9:
            err = (" - exact for this set-up: the light met no dispersive glass on its way, so it keeps its lamps' "
                   "colour")
        else:
            err = f" (+- {sx:.2g}, +- {sy:.2g})" if np.isfinite(sx) and np.isfinite(sy) else ""
        self.caption.setText(
            f"<b>Colour of '{tg.name.strip(chr(39))}'</b> as the eye would see it, from the {r.solver}: each cell's "
            f"CIE 1931 X Y Z turned into screen colours (sRGB, D65 white), the checked peak illuminance at full "
            f"brightness. Average colour of the target: x = {x:.4f}, y = {y:.4f}{err}. The screen colours are for "
            "looking only; the checked numbers are x and y in the table above.")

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
        if getattr(tg, "curved", False):
            ax = fig.add_subplot(111)
            lux0 = tg.lux(ws.results[0].maps[k]).ravel()
            order = np.argsort(-np.nan_to_num(lux0, nan=-1.0))
            x = np.arange(1, len(order) + 1)
            for r in ws.results:
                lux = tg.lux(r.maps[k]).ravel()[order]
                se = (r.maps_se[k] / np.where(tg.cov > 0, tg.cov, np.nan) * 1e6).ravel()[order]
                ax.errorbar(x, lux, yerr=se, label=short_name(r.solver), lw=1, capsize=0, elinewidth=0.6)
            ax.set_xlabel("Patch of the curved target, from the brightest to the dimmest (own tracer's order)")
            ax.set_ylabel("Illuminance [lux]")
            ax.grid(True, alpha=0.3)
            ax.legend()
            fig.suptitle("Every patch (about 1 % of the target each); bars = one standard error (statistical)")
            v = QVBoxLayout(d)
            v.addWidget(FigureCanvasQTAgg(fig))
            d.show()
            return d
        ax1, ax2 = fig.add_subplot(121), fig.add_subplot(122)
        r0 = ws.results[0]
        lux0 = tg.lux(r0.maps[k])
        iv, iu = np.unravel_index(int(np.nanargmax(np.nan_to_num(lux0, nan=-1))), lux0.shape)
        for r in ws.results:
            lux = tg.lux(r.maps[k])
            se = r.maps_se[k] / np.where(tg.cov > 0, tg.cov, np.nan) * 1e6
            u = (np.arange(tg.nu) + 0.5) * tg.du
            v = (np.arange(tg.nv) + 0.5) * tg.dv
            lab = short_name(r.solver)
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
            if s.kind not in ("point", "ies"):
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
        if getattr(tg, "curved", False):
            with open(path, "w", newline="", encoding="utf-8") as fh:
                w = csv.writer(fh)
                w.writerow(["patch", "x_mm", "y_mm", "z_mm", "patch_area_mm2"] +
                           sum(([f"{r.solver} lux", f"{r.solver} std error lux"] for r in ws.results), []))
                luxs = [(tg.lux(r.maps[k]).ravel(), (r.maps_se[k] / tg.cov * 1e6).ravel()) for r in ws.results]
                for i in range(tg.nu):
                    row = [str(i + 1)] + [f"{x:.6g}" for x in c[0, i]] + [f"{tg.cov.ravel()[i]:.6g}"]
                    for lux, se in luxs:
                        row += [f"{lux[i]:.6g}", f"{se[i]:.3g}"]
                    w.writerow(row)
            return path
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
