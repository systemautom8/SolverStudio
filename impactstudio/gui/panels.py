"""PropertyManager-style panels and dialogs."""
from __future__ import annotations

import math
import copy
import html
import os

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QPushButton, QToolButton, QListWidget, QListWidgetItem,
    QComboBox, QDoubleSpinBox, QSpinBox, QCheckBox, QGroupBox, QFormLayout, QDialog, QDialogButtonBox,
    QTreeWidget, QTreeWidgetItem, QLineEdit, QFileDialog, QRadioButton, QButtonGroup, QSlider, QFrame,
    QScrollArea, QMessageBox, QGridLayout, QSizePolicy,
)

from .. import materials, model
from .icons import icon

DIRS = [("-Z (down)", (0, 0, -1)), ("+Z (up)", (0, 0, 1)), ("-X", (-1, 0, 0)), ("+X", (1, 0, 0)),
        ("-Y", (0, -1, 0)), ("+Y", (0, 1, 0))]


def dspin(val=0.0, lo=-1e9, hi=1e9, dec=3, suffix="", step=1.0):
    s = QDoubleSpinBox()
    if lo > 0 and round(lo, dec) <= 0:
        # "must be positive", but the minimum rounds to 0 at these decimals and the box would accept 0: the minimum
        # becomes the smallest number it can show; a smaller value it is opened with gets the decimals it needs
        if 0 < val < 10.0 ** -dec:
            dec = min(int(math.ceil(-math.log10(val))) + 2, 15)
        lo = max(lo, 10.0 ** -dec)
    s.setDecimals(dec)
    s.setRange(lo, hi)
    s.setValue(val)
    s.setSingleStep(step)
    if suffix:
        s.setSuffix(" " + suffix)
    s.setKeyboardTracking(False)
    return s


class MeshControls(QWidget):
    """SOLIDWORKS-style mesh controls shared by every mesh panel (docs/research_ui_conventions.md 5.1): the Mesh
    Density slider (Coarse = 2 x, Fine = 1/2 x the default size; Reset), the mesher - Blended curvature-based
    (default), Curvature-based or Standard - and its sizes. Each control changes the Gmsh mesh:
      Blended:   sizes from the curvature (elements per circle), kept between the minimum and maximum size
      Curvature: the elements-per-circle rule wins over the minimum size (small radii get small elements)
      Standard:  one global size; curved faces are not refined"""
    changed = Signal()
    MESHERS = (("blended", "Blended curvature-based mesh"), ("curvature", "Curvature-based mesh"),
               ("standard", "Standard mesh"))

    def __init__(self, panel, default_size, size, mesher="blended", min_size=None, circle=12, min_ratio=0.4):
        super().__init__()
        self.default = max(float(default_size), 1e-6)
        self.ratio0 = min_ratio
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        g1 = QGroupBox("Mesh density")
        f1 = QFormLayout(g1)
        row = QHBoxLayout()
        row.addWidget(QLabel("Coarse"))
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setRange(0, 100)
        self.slider.setToolTip("Coarse = twice the default element size, Fine = half of it")
        row.addWidget(self.slider, 1)
        row.addWidget(QLabel("Fine"))
        self.reset = QPushButton("Reset")
        self.reset.setToolTip(f"Back to the default size ({self.default:.3g} mm)")
        row.addWidget(self.reset)
        w = QWidget()
        w.setLayout(row)
        f1.addRow(w)
        lay.addWidget(g1)
        g2 = QGroupBox("Mesh parameters")
        f2 = QFormLayout(g2)
        f2.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        self.kind = QComboBox()
        for k, lab in self.MESHERS:
            self.kind.addItem(lab, k)
        self.kind.setCurrentIndex(max(self.kind.findData(mesher), 0))
        f2.addRow("Mesher", self.kind)
        self.size_lab = QLabel("Maximum element size")
        self.size = dspin(size, 1e-4, 1e6, 4, "mm", 0.5)
        f2.addRow(self.size_lab, self.size)
        self.min_lab = QLabel("Minimum element size")
        self.min = dspin(min_size if min_size else min_ratio * size, 1e-5, 1e6, 4, "mm", 0.1)
        f2.addRow(self.min_lab, self.min)
        self.circle_lab = QLabel("Min number of elements in a circle")
        self.circle = QSpinBox()
        self.circle.setRange(4, 72)
        self.circle.setValue(int(circle))
        self.circle.setToolTip("Elements along a full circle on curved faces (12: one element per 30 degrees)")
        f2.addRow(self.circle_lab, self.circle)
        self.note = QLabel()
        self.note.setWordWrap(True)
        f2.addRow(self.note)
        lay.addWidget(g2)
        # the minimum follows the maximum (min_ratio x) until it is set by hand
        self._min_follows = abs(self.min.value() - min_ratio * self.size.value()) <= 1e-6 * max(self.size.value(), 1e-9)
        self.slider.valueChanged.connect(self._from_slider)
        self.size.valueChanged.connect(self._from_size)
        self.min.valueChanged.connect(self._min_edited)
        self.circle.valueChanged.connect(lambda _v: self.changed.emit())
        self.kind.currentIndexChanged.connect(self._sync)
        self.reset.clicked.connect(lambda: self.slider.setValue(50) if self.slider.value() != 50 else self._from_slider(50))
        self._from_size()
        self._sync()
        panel.body.addWidget(self)

    @staticmethod
    def factor(v):
        """Slider position 0..100 -> size factor 2 .. 1/2 (50 = the default size)."""
        return 2.0 ** ((50 - v) / 50.0)

    def _from_slider(self, v):
        r = self.min.value() / max(self.size.value(), 1e-12)
        s = self.default * self.factor(v)
        for w, val in ((self.size, s), (self.min, s * r)):
            w.blockSignals(True)
            w.setValue(val)
            w.blockSignals(False)
        self.changed.emit()

    def _min_edited(self, *_):
        self._min_follows = False
        self.changed.emit()

    def _from_size(self, *_):
        import math
        if self._min_follows:
            self.min.blockSignals(True)
            self.min.setValue(self.ratio0 * self.size.value())
            self.min.blockSignals(False)
        v = 50 - 50 * math.log2(max(self.size.value(), 1e-12) / self.default)
        self.slider.blockSignals(True)
        self.slider.setValue(int(round(min(max(v, 0), 100))))
        self.slider.blockSignals(False)
        self.changed.emit()

    def _sync(self, *_):
        k = self.kind.currentData()
        std = k == "standard"
        for w in (self.min_lab, self.min, self.circle_lab, self.circle):
            w.setVisible(not std)
        self.size_lab.setText("Global element size" if std else "Maximum element size")
        self.note.setText("<span style='color:#555'>" + {
            "blended": "Element sizes follow the curvature (elements per circle), always between the minimum and "
                       "the maximum size. The default.",
            "curvature": "Element sizes follow the curvature; on small radii the elements-per-circle rule wins over "
                         "the minimum size.",
            "standard": "One element size everywhere; curved faces are not refined (small holes and fillets get few "
                        "elements)."}[k] + "</span>")
        self.changed.emit()

    def values(self):
        """dict(size, mesher, min_size, circle) - raises ValueError if the sizes do not make sense."""
        k = self.kind.currentData()
        if k != "standard" and self.min.value() > self.size.value():
            raise ValueError("The minimum element size must not be larger than the maximum element size.")
        return {"size": self.size.value(), "mesher": k, "min_size": self.min.value(), "circle": self.circle.value()}

    @staticmethod
    def gmsh_args(mesher, size, min_size, circle, ratio0=0.4):
        """(min_ratio, curvature) for the mesher: what each mesher type means for Gmsh."""
        if mesher == "standard":
            return ratio0, 0
        r = (min_size / size) if (min_size and size) else ratio0
        if mesher == "curvature":
            r *= 0.1                 # the minimum does not stop the elements-per-circle rule
        return max(min(r, 1.0), 1e-3), int(circle)

    def is_default(self):
        v = self.values()
        return (v["mesher"] == "blended" and abs(v["size"] - self.default) <= 1e-9 * self.default and
                abs(v["min_size"] - self.ratio0 * self.default) <= 1e-9 * self.default and v["circle"] == 12)


class Header(QWidget):
    ok = Signal()
    cancel = Signal()

    def __init__(self, title, icon_name, show_ok=True):
        super().__init__()
        lay = QHBoxLayout(self)
        lay.setContentsMargins(4, 4, 4, 4)
        ic = QLabel()
        ic.setPixmap(icon(icon_name).pixmap(28, 28))
        lab = QLabel(title)
        f = QFont()
        f.setPointSize(11)
        f.setBold(True)
        lab.setFont(f)
        lay.addWidget(ic)
        lay.addWidget(lab, 1)
        if show_ok:
            for name, sig, tip in (("ok", self.ok, "OK (Enter)"), ("cancel", self.cancel, "Cancel (Esc)")):
                b = QToolButton()
                b.setIcon(icon(name))
                b.setIconSize(b.iconSize() * 1.3)
                b.setToolTip(tip)
                b.setAutoRaise(True)
                b.clicked.connect(sig.emit)
                lay.addWidget(b)


class FaceList(QWidget):
    """Blue selection box like SolidWorks' 'Faces, Edges, Vertices' field."""
    changed = Signal(list)

    def __init__(self, mesh_getter, label="Faces for this feature"):
        super().__init__()
        self.mesh_getter = mesh_getter
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        hint = QLabel(f"<b>{label}</b><br><span style='color:#555'>Click faces in the graphics area. "
                      "Click again to deselect. Select an item and press Delete to remove it.</span>")
        hint.setWordWrap(True)
        lay.addWidget(hint)
        self.list = QListWidget()
        self.list.setStyleSheet("QListWidget{background:#e8f1ff;border:1px solid #6aa0f0;}")
        self.list.setMinimumHeight(90)
        lay.addWidget(self.list)
        row = QHBoxLayout()
        clr = QPushButton("Clear selections")
        clr.clicked.connect(self.clear)
        row.addStretch(1)
        row.addWidget(clr)
        lay.addLayout(row)
        self.faces: list[int] = []
        self.list.installEventFilter(self)

    def eventFilter(self, obj, ev):
        from PySide6.QtCore import QEvent
        if obj is self.list and ev.type() == QEvent.KeyPress and ev.key() == Qt.Key_Delete:
            rows = sorted({i.row() for i in self.list.selectedIndexes()}, reverse=True)
            for r in rows:
                self.faces.pop(r)
            self._sync()
            return True
        return False

    def set_faces(self, faces):
        self.faces = list(dict.fromkeys(int(f) for f in faces))
        self._sync()

    def toggle(self, face, add_only=False):
        if face in self.faces:
            if not add_only:
                self.faces.remove(face)
        else:
            self.faces.append(face)
        self._sync()

    def clear(self):
        self.faces = []
        self._sync()

    def _sync(self):
        self.list.clear()
        mesh = self.mesh_getter()
        for f in self.faces:
            txt = f"Face<{f}>"
            if mesh is not None:
                b = mesh.body_of_face(f)
                if b in mesh.bodies:
                    txt += f"  @ {mesh.body_names[mesh.bodies.index(b)]}"
                if len(mesh.tets):
                    txt += f"   ({mesh.face_area([f]):.1f} mm²)"
            self.list.addItem(QListWidgetItem(icon("body"), txt))
        self.changed.emit(list(self.faces))


class DirectionPicker(QWidget):
    def __init__(self, vec=(0, 0, -1), allow_normal=False):
        super().__init__()
        lay = QGridLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        self.combo = QComboBox()
        if allow_normal:
            self.combo.addItem("Normal to selected faces (into the face)", "normal")
        for lab, v in DIRS:
            self.combo.addItem(lab, v)
        self.combo.addItem("Custom vector...", "custom")
        self.spins = [dspin(0, -1e6, 1e6, 4) for _ in range(3)]
        self.labels = [QLabel(lab) for lab in "XYZ"]
        lay.addWidget(self.combo, 0, 0, 1, 6)
        for k, (lab, s) in enumerate(zip(self.labels, self.spins)):
            lay.addWidget(lab, 1, 2 * k)
            lay.addWidget(s, 1, 2 * k + 1)
        self.combo.currentIndexChanged.connect(self._mode)
        self.set(vec)

    def _mode(self):
        custom = self.combo.currentData() == "custom"
        for s in self.spins + self.labels:          # the X / Y / Z labels too (they stood alone under a preset)
            s.setVisible(custom)
        self.parentWidget() and self.parentWidget().adjustSize()

    def set(self, vec, normal=False):
        if normal:
            i = self.combo.findData("normal")
            if i >= 0:
                self.combo.setCurrentIndex(i)
                return
        v = tuple(float(x) for x in vec)
        for i in range(self.combo.count()):
            d = self.combo.itemData(i)
            if isinstance(d, tuple) and np.allclose(d, v):
                self.combo.setCurrentIndex(i)
                self._mode()
                return
        self.combo.setCurrentIndex(self.combo.findData("custom"))
        for s, x in zip(self.spins, v):
            s.setValue(x)
        self._mode()

    def is_normal(self):
        return self.combo.currentData() == "normal"

    def get(self):
        d = self.combo.currentData()
        if d == "custom":
            return [s.value() for s in self.spins]
        if d == "normal":
            return [0.0, 0.0, 0.0]
        return list(d)


class Panel(QWidget):
    """Base PropertyManager panel. Subclasses fill self.body and implement apply()."""
    done = Signal(bool)          # True = OK
    wants_faces = False

    def __init__(self, title, icon_name, main):
        super().__init__()
        self.main = main
        outer = QVBoxLayout(self)
        outer.setContentsMargins(2, 2, 2, 2)
        self.header = Header(title, icon_name)
        self.header.ok.connect(self._ok)
        self.header.cancel.connect(lambda: self.done.emit(False))
        outer.addWidget(self.header)
        line = QFrame()
        line.setFrameShape(QFrame.HLine)
        outer.addWidget(line)
        scroll = QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        inner = QWidget()
        self.body = QVBoxLayout(inner)
        self.body.setAlignment(Qt.AlignTop)
        scroll.setWidget(inner)
        outer.addWidget(scroll, 1)
        self.faces: FaceList | None = None

    def keyPressEvent(self, e):
        if e.key() in (Qt.Key_Return, Qt.Key_Enter):
            self._ok()
        elif e.key() == Qt.Key_Escape:
            self.done.emit(False)
        else:
            super().keyPressEvent(e)

    def _ok(self):
        try:
            if self.apply() is not False:
                self.done.emit(True)
        except ValueError as e:
            QMessageBox.warning(self, "Check input", str(e))

    def apply(self):
        return True

    def group(self, title):
        g = QGroupBox(title)
        f = QFormLayout(g)
        f.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        # (2026-12-25: the Z field of a speed and of the floor's point lay outside a panel of the usual width)
        f.setRowWrapPolicy(QFormLayout.WrapLongRows)
        self.body.addWidget(g)
        return f

    def add_faces(self, faces, label="Faces"):
        self.faces = FaceList(lambda: self.main.mesh_for_picking(), label)
        self.faces.set_faces(faces)
        self.faces.changed.connect(self.main.viewer.set_selection)
        self.body.addWidget(self.faces)
        self.main.viewer.set_selection(faces)

    def on_face(self, face, ctrl):
        if self.faces is not None:
            self.faces.toggle(face)


# ======================================================================= fixtures
class FixturePanel(Panel):
    wants_faces = True

    def __init__(self, main, fixture: model.Fixture | None = None):
        super().__init__("Fixture", "fixture", main)
        self.fixture = fixture
        f = self.group("Type")
        self.kind = QComboBox()
        for k, lab in model.FIXTURE_TYPES.items():
            self.kind.addItem(icon("fixture"), lab, k)
        f.addRow(self.kind)
        self.name = QLineEdit(fixture.name if fixture else "")
        self.name.setPlaceholderText("(automatic)")
        f.addRow("Name", self.name)
        self.add_faces(fixture.faces if fixture else [])
        if fixture:
            self.kind.setCurrentIndex(self.kind.findData(fixture.kind))
        tip = QLabel("<span style='color:#555'><b>Fixed</b> holds every selected node. "
                     "<b>Roller/Slider</b> lets a flat face slide in its own plane "
                     "(face must be normal to X, Y or Z).</span>")
        tip.setWordWrap(True)
        self.body.addWidget(tip)

    def apply(self):
        if not self.faces.faces:
            raise ValueError("Select at least one face.")
        kind = self.kind.currentData()
        name = self.name.text().strip() or f"{model.FIXTURE_TYPES[kind].split(' (')[0]}-{len(self.main.study.fixtures) + 1}"
        if self.fixture:
            self.fixture.kind, self.fixture.faces, self.fixture.name = kind, list(self.faces.faces), name
        else:
            self.main.study.fixtures.append(model.Fixture(kind, list(self.faces.faces), name))


# ======================================================================= loads
class LoadPanel(Panel):
    wants_faces = True

    def __init__(self, main, load: model.Load | None = None, kind="force"):
        super().__init__("External Load", "load", main)
        self.load = load
        kind = load.kind if load else kind
        f = self.group("Type")
        self.kind = QComboBox()
        for k, lab in model.LOAD_TYPES.items():
            self.kind.addItem(icon({"force": "load", "pressure": "pressure", "velocity": "velocity",
                                    "displacement": "velocity"}[k]), lab, k)
        self.kind.setCurrentIndex(self.kind.findData(kind))
        f.addRow(self.kind)
        self.name = QLineEdit(load.name if load else "")
        self.name.setPlaceholderText("(automatic)")
        f.addRow("Name", self.name)
        self.add_faces(load.faces if load else [])

        g = self.group("Magnitude and direction")
        self.value = dspin(load.value if load else 1000.0, -1e12, 1e12, 4)
        self.value_lab = QLabel()
        g.addRow(self.value_lab, self.value)
        self.dir = DirectionPicker(load.direction if load else (0, 0, -1), allow_normal=True)
        if load and load.kind == "force" and not any(load.direction):
            self.dir.set((0, 0, 0), normal=True)
        self.dir_lab = QLabel("Direction")
        g.addRow(self.dir_lab, self.dir)
        self.motion_note = QLabel()
        self.motion_note.setWordWrap(True)
        g.addRow(self.motion_note)

        t = self.group("Variation with time")
        self.curve = QComboBox()
        for k, lab in model.TIME_CURVES.items():
            self.curve.addItem(lab, k)
        self.curve.setCurrentIndex(self.curve.findData(load.curve if load else "ramp_hold"))
        t.addRow(self.curve)
        self.rise = dspin(load.rise_ms if load else 0.5, 1e-6, 1e6, 4, "ms", 0.1)
        t.addRow("Rise / pulse time", self.rise)
        self.kind.currentIndexChanged.connect(self._kind_changed)
        self.curve.currentIndexChanged.connect(self._kind_changed)
        self._kind_changed()

    def _kind_changed(self):
        k = self.kind.currentData()
        self.value_lab.setText({"force": "Total force (N)", "pressure": "Pressure (MPa = N/mm²)",
                                "velocity": "Speed (m/s)", "displacement": "Distance (mm)"}[k])
        self.dir.setVisible(k != "pressure")
        self.dir_lab.setVisible(k != "pressure")
        self.motion_note.setVisible(k in ("velocity", "displacement"))
        # the rise time is used by the ramp-and-hold and half-sine curves only (review 2026-12-24: it was offered for
        # every displacement, but a Constant or Linear-ramp displacement ignores it - the deck ramps it over the run)
        ramped = k == "displacement" and self.curve.currentData() == "constant"
        i = self.curve.findData("constant")
        self.curve.setItemText(i, model.curve_label(k, "constant"))      # (it said Constant; 2026-12-25)
        self.motion_note.setText("<span style='color:#555'>Only this direction is driven: the faces stay free to move "
                                 "across it (to hold them sideways too, add a Fixture or a Roller)." +
                                 (" The distance is reached at the end of the run, at a steady speed (a sudden "
                                  "jump would need an infinite speed); for a quicker one use Ramp up over rise "
                                  "time." if ramped else "") + "</span>")
        self.rise.setEnabled(self.curve.currentData() in ("ramp_hold", "half_sine"))

    def apply(self):
        if not self.faces.faces:
            raise ValueError("Select at least one face.")
        k = self.kind.currentData()
        direction = self.dir.get()
        if k != "pressure" and self.dir.is_normal():
            mesh = self.main.mesh_for_picking()
            p = mesh.nodes
            n = np.zeros(3)
            # the volume mesh's boundary triangles are oriented outward (from their tetrahedra): use them as they
            # are. Only the preview tessellation needs the centre guess - wrong on concave faces such as a tube's
            # bore (found 2026-12-13: a "normal" load there pointed toward the axis)
            vol = getattr(self.main, "mesh", None)
            if vol is not None and len(getattr(vol, "tets", [])):
                mesh, p = vol, vol.nodes
            for fc in self.faces.faces:
                tris = mesh.face_tris([fc])
                nf = np.cross(p[tris[:, 1]] - p[tris[:, 0]], p[tris[:, 2]] - p[tris[:, 0]])
                if mesh is vol:
                    n += nf.sum(axis=0)
                    continue
                # orient each triangle away from its body's centre (the preview triangulation
                # is not consistently oriented)
                body = mesh.body_of_face(fc)
                bfaces = [f for f, b in mesh.face_body if b == body]
                bc = p[np.unique(mesh.face_tris(bfaces).ravel())].mean(axis=0)
                cen = p[tris].mean(axis=1)
                sgn = np.sign(((cen - bc) * nf).sum(axis=1))
                sgn[sgn == 0] = 1
                n += (nf * sgn[:, None]).sum(axis=0)
            if np.linalg.norm(n) < 1e-9:
                raise ValueError("The selected faces have no single normal; choose a direction.")
            # one direction for faces that point different ways is nobody's normal (2026-12-25: two faces at a right
            # angle got a push along their diagonal without a word). 0.97: a face bent by up to about 25 degrees in all
            # still counts as pointing one way
            tr = mesh.face_tris(self.faces.faces)
            whole = float(np.linalg.norm(np.cross(p[tr[:, 1]] - p[tr[:, 0]], p[tr[:, 2]] - p[tr[:, 0]]), axis=1).sum())
            if np.linalg.norm(n) < 0.97 * whole:
                raise ValueError("The selected faces point in different directions, so there is no single normal. "
                                 "Choose a direction from the list, or add one load per face" +
                                 (", or use Pressure, which pushes on every face along its own normal."
                                  if k == "force" else "."))
            direction = list(-n / np.linalg.norm(n))
        if k != "pressure" and np.linalg.norm(direction) < 1e-12:
            raise ValueError("The direction vector is zero.")
        name = self.name.text().strip() or f"{model.LOAD_TYPES[k].split(' (')[0]}-{len(self.main.study.loads) + 1}"
        vals = dict(kind=k, faces=list(self.faces.faces), value=self.value.value(), direction=list(direction),
                    curve=self.curve.currentData(), rise_ms=self.rise.value(), name=name)
        if self.load:
            for a, v in vals.items():
                setattr(self.load, a, v)
        else:
            self.main.study.loads.append(model.Load(**vals))


# ======================================================================= drop test
class DropPanel(Panel):
    def __init__(self, main):
        super().__init__("Drop Test Setup", "drop", main)
        d = main.study.drop
        f = self.group("Specify")
        self.r_h = QRadioButton("Drop height")
        self.r_v = QRadioButton("Velocity at impact")
        bg = QButtonGroup(self)
        bg.addButton(self.r_h)
        bg.addButton(self.r_v)
        (self.r_v if d.use_velocity else self.r_h).setChecked(True)
        f.addRow(self.r_h)
        self.h = dspin(d.height_mm, 0, 1e7, 2, "mm", 50)
        f.addRow("Height", self.h)
        self.h_from = QComboBox()
        self.h_from.addItem("Lowest point of the part", "lowest")
        self.h_from.addItem("Centroid of the part", "centroid")
        self.h_from.setCurrentIndex(1 if getattr(d, "height_from", "lowest") == "centroid" else 0)
        f.addRow("Measured from", self.h_from)
        f.addRow(self.r_v)
        self.v = dspin(d.impact_velocity, 0, 1e4, 3, "m/s", 0.5)
        f.addRow("Velocity", self.v)
        self.v_info = QLabel()
        f.addRow(self.v_info)
        g = self.group("Gravity")
        self.g = DirectionPicker(d.gravity_dir)
        g.addRow("Direction", self.g)
        g.addRow(QLabel("<span style='color:#555'>Standard gravity, 9.81 m/s².</span>"))
        o = self.group("Target")
        self.fric = dspin(d.friction, 0, 2, 3, "", 0.05)
        o.addRow("Friction coefficient", self.fric)
        tl = QLabel("<span style='color:#555'>A rigid target normal to gravity, touching the part's lowest point "
                    "(SOLIDWORKS: target orientation normal to gravity). It is not part of the set-up view - it is "
                    "drawn in the result animation. A drop test has no fixtures or external loads: the part falls "
                    "freely. The solution time after impact is in Result Options.</span>")
        tl.setWordWrap(True)
        o.addRow(tl)
        for w in (self.h, self.v):
            w.valueChanged.connect(self._upd)
        self.r_h.toggled.connect(self._upd)
        self.h_from.currentIndexChanged.connect(self._upd)
        self._upd()

    def _centroid_height(self):
        """Height of the part's centroid above its lowest point along gravity (mm), from the mesh, or None."""
        md = getattr(self.main, "mesh", None)
        if md is None or not len(getattr(md, "tets", [])):
            return None
        g = np.asarray(self.g.get(), float)
        if np.linalg.norm(g) < 1e-12:
            return None
        g = g / np.linalg.norm(g)
        # the included bodies only, as deck.resolve_drop solves it (found 2026-12-13: every body was used)
        from .. import deck
        try:
            sel = np.isin(md.tet_body, deck.active_bodies(self.main.study, md))
        except Exception:  # noqa: BLE001 - no body included: nothing to measure
            return None
        T = md.tets[sel][:, :4]
        X = md.nodes[T]
        vol = np.abs(np.einsum("ij,ij->i", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6.0
        cen = (X.mean(axis=1) * vol[:, None]).sum(axis=0) / vol.sum()
        used = md.nodes[np.unique(T.ravel())]
        lowest = used[np.argmax(used @ g)]
        return float((lowest - cen) @ g)

    def _upd(self):
        import math
        self.h.setEnabled(self.r_h.isChecked())
        self.h_from.setEnabled(self.r_h.isChecked())
        self.v.setEnabled(self.r_v.isChecked())
        if self.r_h.isChecked():
            fall = self.h.value()
            note = ""
            if self.h_from.currentData() == "centroid":
                dc = self._centroid_height()
                if dc is None:
                    self.v_info.setText("Impact velocity: computed from the centroid once the part is meshed")
                    return
                fall -= dc
                note = f" (fall {fall:.1f} mm: centroid {dc:.1f} mm above the lowest point)"
            v = math.sqrt(2 * 9.80665 * max(fall, 0.0) / 1000)
            self.v_info.setText(f"Impact velocity = {v:.3f} m/s{note}")
        else:
            h = self.v.value() ** 2 / (2 * 9.80665) * 1000
            self.v_info.setText(f"Equivalent drop height = {h:.1f} mm (lowest point)")

    def apply(self):
        d = self.main.study.drop
        # checked before anything is stored (found 2026-12-13: a refused Apply had already changed the study)
        if np.linalg.norm(self.g.get()) < 1e-12:
            raise ValueError("Gravity direction is zero.")
        if self.r_v.isChecked():
            # the part starts just above the target (deck.resolve_drop): gravity alone gives it this much by the touch
            # (review 2026-12-24: 0 m/s was accepted here and refused at Run with no way to act on it)
            vmin = math.sqrt(2.0 * 9.80665 * (max(d.gap_mm, 0.0) + 0.01) / 1000.0)
            if self.v.value() < vmin:
                raise ValueError(f"The velocity at impact must be at least {math.ceil(vmin * 1000) / 1000:.3f} m/s: "
                                 "the part starts just above the target and gravity gives it that much on its way "
                                 "down. For a part set down gently, use a small drop height instead.")
        if not self.r_v.isChecked() and self.h_from.currentData() == "centroid":
            dc = self._centroid_height()
            if dc is not None and self.h.value() < dc:
                raise ValueError(f"Drop height measured from the centroid must be at least the centroid's height above "
                                 f"the lowest point ({dc:.4g} mm).")
        d.use_velocity = self.r_v.isChecked()
        d.height_mm, d.impact_velocity = self.h.value(), self.v.value()
        d.height_from = self.h_from.currentData()
        d.gravity_dir = self.g.get()
        d.friction = self.fric.value()


# ======================================================================= impact / initial conditions
class ImpactPanel(Panel):
    def __init__(self, main):
        super().__init__("Initial Velocity & Rigid Floor", "impact", main)
        st = main.study
        self.rows = []
        g = self.group("Initial velocity of each body (m/s)")
        for b in st.bodies:
            w = QWidget()
            h = QHBoxLayout(w)
            h.setContentsMargins(0, 0, 0, 0)
            sp = [dspin(v, -1e4, 1e4, 3) for v in b.initial_velocity]
            for lab, s in zip("XYZ", sp):
                h.addWidget(QLabel(lab))
                h.addWidget(s)
            g.addRow(b.name, w)
            self.rows.append((b, sp))
        fl = st.floor
        f = self.group("Rigid floor / wall (infinite plane)")
        self.en = QCheckBox("Use a rigid floor")
        self.en.setChecked(fl.enabled)
        f.addRow(self.en)
        self.pt = [dspin(v, -1e7, 1e7, 3) for v in fl.point]
        w = QWidget()
        h = QHBoxLayout(w)
        h.setContentsMargins(0, 0, 0, 0)
        for lab, s in zip("XYZ", self.pt):
            h.addWidget(QLabel(lab))
            h.addWidget(s)
        f.addRow("Point on plane (mm)", w)
        self.nrm = DirectionPicker(fl.normal)
        f.addRow("Normal (side the part is on)", self.nrm)
        self.fric = dspin(fl.friction, 0, 2, 3, "", 0.05)
        f.addRow("Friction", self.fric)
        auto = QPushButton("Place under lowest point (against the normal)")
        auto.clicked.connect(self._auto)
        f.addRow(auto)
        o = self.group("Gravity")
        self.grav = QCheckBox("Include gravity (direction from the floor normal: -normal)")
        self.grav.setChecked(st.run.gravity)
        o.addRow(self.grav)

    def _auto(self):
        mesh = self.main.mesh_for_picking()
        if mesh is None:
            return
        n = np.asarray(self.nrm.get(), float)
        n = n / (np.linalg.norm(n) or 1)
        # under the bodies that are in the study, as the solver sees them: the volume mesh when there is one
        # (2026-12-25: an excluded body put the floor under itself, and the part fell past the time of the run)
        P = mesh.nodes
        tags = {b.tag for b in self.main.study.bodies if b.include}
        vol = getattr(self.main, "mesh", None)
        if vol is not None and len(getattr(vol, "tets", [])):
            sel = np.isin(vol.tet_body, list(tags))
            P = vol.nodes[np.unique(vol.tets[sel].ravel())] if sel.any() else vol.nodes
        else:
            faces = [int(f) for f, b in mesh.face_body if int(b) in tags]
            if faces:
                P = mesh.nodes[np.unique(mesh.face_tris(faces).ravel())]
        p = P[np.argmin(P @ n)] - n * 0.01
        for s, v in zip(self.pt, p):
            s.setValue(float(v))

    def apply(self):
        for b, sp in self.rows:
            b.initial_velocity = [s.value() for s in sp]
        fl = self.main.study.floor
        fl.enabled = self.en.isChecked()
        fl.point = [s.value() for s in self.pt]
        fl.normal = self.nrm.get()
        fl.friction = self.fric.value()
        self.main.study.run.gravity = self.grav.isChecked()
        if self.grav.isChecked():
            n = np.asarray(fl.normal, float)
            self.main.study.drop.gravity_dir = list(-n / (np.linalg.norm(n) or 1))


# ======================================================================= contact
class ContactPanel(Panel):
    def __init__(self, main):
        super().__init__("Contact", "contact", main)
        r = main.study.run
        f = self.group("Global contact (all bodies, including self-contact)")
        self.on = QCheckBox("Bodies can touch each other and themselves (recommended)")
        self.on.setChecked(r.self_contact)
        f.addRow(self.on)
        self.fric = dspin(r.contact_friction, 0, 2, 3, "", 0.05)
        f.addRow("Friction coefficient", self.fric)
        lab = QLabel("<span style='color:#555'>Bodies are never bonded: touching parts of an assembly "
                     "interact through contact only. Contact with the rigid floor is set in the "
                     "floor / drop setup. Switched off, parts pass through each other without a sign.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def apply(self):
        self.main.study.run.self_contact = self.on.isChecked()
        self.main.study.run.contact_friction = self.fric.value()


# ======================================================================= mesh
class MeshPanel(Panel):
    def __init__(self, main):
        super().__init__("Mesh", "mesh", main)
        self.header.ok.disconnect()
        self.header.ok.connect(self._ok)
        st = main.study
        self.diag = main.model_size()
        dflt = float(f"{self.diag / 30:.2g}") if self.diag > 0 else st.mesh.size_mm   # as a new study gets it
        self.mc = MeshControls(self, dflt, st.mesh.size_mm, getattr(st.mesh, "mesher", "blended"),
                               st.mesh.min_size_ratio * st.mesh.size_mm, getattr(st.mesh, "circle", 12), min_ratio=0.2)
        f = self.group("Elements")
        self.hq = QCheckBox("High-accuracy elements (better in bending, slower)")
        self.hq.setChecked(st.mesh.quadratic)
        self.hq.setToolTip("Tetra4 with rotational degrees of freedom and 4 integration points "
                           "(Radioss Itetra4=1). Recommended for thin or bending-dominated parts.")
        f.addRow(self.hq)
        from .. import deck
        brittle = self.brittle = [b.name for b in st.bodies if b.include and deck.is_brittle(b)]
        if brittle:
            note = QLabel(f"Brittle parts ({', '.join(brittle)}) always get standard elements: the high-accuracy ones break "
                          "too early (a glass cube at 35 instead of 45 MPa).")
            note.setWordWrap(True)
            note.setStyleSheet("color:#8a5300;")
            note.setVisible(self.hq.isChecked())
            self.hq.toggled.connect(note.setVisible)
            f.addRow(note)
        self.info = QLabel()
        self.info.setWordWrap(True)
        f.addRow(self.info)
        self.walls_lab = QLabel()                # what this element size means for the thin walls of this part
        self.walls_lab.setWordWrap(True)
        f.addRow(self.walls_lab)
        self.mc.changed.connect(self._est)
        self.hq.toggled.connect(self._est)
        self._est()
        # the measured errors (2026-12-25: it said "use at least 3 elements through thin walls", not what that leaves)
        from .. import walls
        too = [" / ".join(f"{100 * walls.stiffer(n, hq):.0f}" for n in (1, 2, 3, 5)) for hq in (False, True)]
        lab = QLabel(f"<span style='color:#555'>A wall that bends comes out too stiff with few elements through it: "
                     f"with 1 / 2 / 3 / 5 standard elements by {too[0]} %, with high-accuracy ones by {too[1]} %. Forces "
                     "then come out too high, dents too small. The check solver always uses standard elements. The "
                     "smallest element sets the solver's time step.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        self.go = QPushButton(icon("mesh"), "  Create Mesh")
        self.go.setMinimumHeight(34)
        self.go.clicked.connect(self._ok)
        self.body.addWidget(self.go)

    def _est(self):
        vol = self.main.model_volume()
        h = self.mc.size.value()
        n = vol / (h ** 3 / 8.48) if h > 0 else 0   # regular tets per cube ~ 6, gmsh ~ 8
        self.info.setText(f"Estimated ~{n:,.0f} elements" + ("  - large: runs will be slow" if n > 4e5 else ""))
        w, surf = None, self.main.tess
        if h > 0 and surf is not None and len(surf.tris) <= 40_000:       # (a larger surface would hold up the window)
            from .. import walls
            try:
                w = walls.sentence(surf, self.hq.isChecked() and not self.brittle, h,
                                   [b.tag for b in self.main.study.bodies if b.include], vol)
            except Exception:  # noqa: BLE001 - a surface it cannot read: the panel works without this line
                pass
        self.walls_lab.setText("" if w is None else w[1])
        self.walls_lab.setStyleSheet("" if w is None or w[0] else "color:#8a5300;")
        self.walls_lab.setVisible(w is not None)

    def apply(self):
        st = self.main.study
        v = self.mc.values()
        st.mesh.size_mm = v["size"]
        st.mesh.mesher, st.mesh.circle = v["mesher"], v["circle"]
        st.mesh.min_size_ratio = v["min_size"] / v["size"] if v["mesher"] != "standard" else 0.2
        st.mesh.quadratic = self.hq.isChecked()
        self.main.create_mesh()


# ======================================================================= run settings
class RunSettingsPanel(Panel):
    """Solution Settings; for a drop test the SOLIDWORKS 'Result Options': the solution time after impact (the free
    fall is not simulated) and the number of result frames."""

    def __init__(self, main):
        st = main.study
        self.drop = st.type == "drop"
        super().__init__("Result Options" if self.drop else "Solution Settings", "settings", main)
        r = st.run
        f = self.group("Time")
        if self.drop:
            self.t = dspin(st.drop.time_after_impact_ms, 1e-4, 1e5, 4, "ms", 0.5)
            self.t.setToolTip("Simulated time from the first touch of the target - the free fall before it is not "
                              "simulated (its speed is applied at the start)")
            f.addRow("Solution time after impact", self.t)
        else:
            self.t = dspin(r.end_time_ms, 1e-5, 1e6, 4, "ms", 0.5)
            f.addRow("End time", self.t)
        self.frames = QSpinBox()
        self.frames.setRange(2, 1000)
        self.frames.setValue(r.frames)
        f.addRow("Result frames", self.frames)
        s = self.group("Solver")
        from ..solver import default_threads
        self.threads = QSpinBox()
        self.threads.setRange(0, 256)
        self.threads.setValue(r.threads)
        lo, hi = default_threads(), default_threads(10 ** 9)
        self.threads.setSpecialValueText(f"Auto ({lo}, large models {hi})" if hi > lo else f"Auto ({lo})")
        s.addRow("CPU threads", self.threads)
        self.auto_ms = QCheckBox("Automatic mass scaling (smallest elements only, at most 0.5 % added mass)")
        self.auto_ms.setChecked(getattr(r, "auto_mass_scaling", True))
        s.addRow(self.auto_ms)
        self.ms = dspin(r.mass_scaling_dt_ms * 1e3, 0, 1e6, 4, "µs", 0.01)
        self.ms.setSpecialValueText("Off")
        s.addRow("Manual min. time step", self.ms)
        lab = QLabel("<span style='color:#555'>The explicit solver's time step is set by the smallest "
                     "element, so a few tiny elements can make a run take days. Automatic mass scaling "
                     "adds a little mass to those elements only. A manual minimum time step overrides it and has "
                     "no such limit: more than 1 % added mass makes forces and impulses too high. The amount is shown "
                     "before the run and with the results.</span>")
        lab.setWordWrap(True)
        s.addRow(lab)
        self.debris = QCheckBox("Broken-off material carries on as debris particles")
        self.debris.setChecked(getattr(r, "debris", True))
        self.debris.setToolTip("When an element fails, its mass and speed carry on as a particle (OpenRadioss "
                               "Sol2SPH): debris flies off and lands on the floor. Off: failed elements vanish.")
        s.addRow(self.debris)
        lab = QLabel("<span style='color:#555'>With debris, nothing after the first failure is cross-checked: the "
                     "check solver has no particles. Switch it off to have the whole run checked.</span>")
        lab.setWordWrap(True)
        s.addRow(lab)

    def apply(self):
        r = self.main.study.run
        if self.drop:
            if self.t.value() <= 0:
                raise ValueError("The solution time after impact must be positive.")
            self.main.study.drop.time_after_impact_ms = self.t.value()
        else:
            r.end_time_ms = self.t.value()
        r.frames = self.frames.value()
        r.threads = self.threads.value()
        r.mass_scaling_dt_ms = self.ms.value() / 1e3
        r.auto_mass_scaling = self.auto_ms.isChecked()
        r.debris = self.debris.isChecked()


# ======================================================================= material dialog
class MaterialDialog(QDialog):
    def __init__(self, parent, study: model.Study, preselect: list[int] | None = None):
        super().__init__(parent)
        self.setWindowTitle("Material")
        self.setWindowIcon(icon("material"))
        self.resize(940, 600)
        self.study = study
        lay = QHBoxLayout(self)
        left = QVBoxLayout()
        self.search = QLineEdit()
        self.search.setPlaceholderText(f"Search {len(materials.LIBRARY)} materials (e.g. 304, 6061, brass, 1.4301)")
        self.search.setClearButtonEnabled(True)
        left.addWidget(self.search)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabel("Materials: built-in + material libraries on this PC")
        cats = {}
        self._items = {}
        # built-in (curated / published) entries first in each folder
        order = sorted(materials.LIBRARY.items(), key=lambda kv: kv[0] not in materials.BUILT_IN)
        for name, m in order:
            if m.category not in cats:
                cats[m.category] = QTreeWidgetItem(self.tree, [m.category])
                cats[m.category].setIcon(0, icon("open"))
            it = QTreeWidgetItem(cats[m.category], [name])
            it.setIcon(0, icon("material"))
            it.setData(0, Qt.UserRole, name)
            it.setToolTip(0, m.note)
            self._items[name] = it
        for c in cats.values():
            c.setText(0, f"{c.text(0)} ({c.childCount()})")
            c.setExpanded(False)              # the current material's folder is opened in _load
        self.search.textChanged.connect(self._filter)
        left.addWidget(self.tree, 1)
        left.addWidget(QLabel("Apply to:"))
        self.targets = []
        for b in study.bodies:
            c = QCheckBox(b.name)
            c.setChecked(preselect is None or b.tag in preselect)
            left.addWidget(c)
            self.targets.append((b, c))
        lay.addLayout(left, 2)

        right = QVBoxLayout()
        g = QGroupBox("Properties")
        f = QFormLayout(g)
        self.name = QLineEdit()
        f.addRow("Name", self.name)
        self.fields = {
            "density": dspin(7850, 1, 1e6, 1, "kg/m³", 10),
            "E": dspin(200, 1e-4, 1e5, 3, "GPa", 1),
            "nu": dspin(0.3, 0, 0.4999, 4, "", 0.01),
            "yield_mpa": dspin(250, 0, 1e5, 1, "MPa", 5),
            "uts_mpa": dspin(400, 0, 1e5, 1, "MPa", 5),
            "eps_u": dspin(0.15, 0, 5, 4, "", 0.01),
            "fail_strain": dspin(0.3, 0, 50, 4, "", 0.01),
            "brittle_mpa": dspin(0, 0, 1e5, 1, "MPa", 5),
        }
        labels = {"density": "Mass density", "E": "Elastic modulus", "nu": "Poisson's ratio",
                  "yield_mpa": "Yield strength (0 = elastic only)", "uts_mpa": "Tensile strength",
                  "eps_u": "True strain at the tensile strength",
                  "fail_strain": "Plastic strain at failure (0 = never breaks)",
                  "brittle_mpa": "Breaking stress if brittle (0 = never breaks)"}
        self.fields["eps_u"].setToolTip(
            "The strain when the tension test reaches its highest load (uniform elongation), as true strain: "
            "ln(1 + elongation), 20 % elongation = 0.182.\nNot the elongation at break, which is larger.")
        self.fields["fail_strain"].setToolTip(
            "An element is taken out when its plastic strain (true strain) gets here. With a reduction of area Z from "
            "a tension test: about ln(1 / (1 - Z)).")
        self.fields["brittle_mpa"].setToolTip(
            "For a material without a yield strength (glass, ceramic, grey cast iron): an element is taken out where "
            "the largest tensile stress gets here. Pressure alone never breaks it.")
        for k, w in self.fields.items():
            f.addRow(labels[k], w)
        self.model_lab = QLabel()
        self.model_lab.setWordWrap(True)
        f.addRow(self.model_lab)
        self.source_lab = QLabel()
        self.source_lab.setWordWrap(True)
        self.source_lab.setStyleSheet("color:#7a4b00")
        for w in self.fields.values():
            w.valueChanged.connect(self._model_text)
            w.valueChanged.connect(self._edited)
        right.addWidget(g)
        right.addWidget(self.source_lab)
        note = QLabel("<span style='color:#555'>The numbers of a slow tension test at room temperature are used at any "
                      "speed; only the published Johnson-Cook sets get stronger with speed and softer with heat. "
                      "Library values are nominal handbook data: use your supplier's certified values for design "
                      "decisions.</span>")
        note.setWordWrap(True)
        right.addWidget(note)
        bb = QDialogButtonBox(QDialogButtonBox.Apply | QDialogButtonBox.Close)
        bb.button(QDialogButtonBox.Apply).clicked.connect(self._apply)
        bb.rejected.connect(self.reject)
        right.addStretch(1)
        right.addWidget(bb)
        lay.addLayout(right, 3)
        self.tree.currentItemChanged.connect(self._pick)
        first = next((b for b, c in self.targets if c.isChecked()), None)
        self._load(materials.Material.from_dict(first.material) if first else materials.get(materials.DEFAULT))
        self.applied = False

    def _edited(self, *_):
        n = getattr(self, "_note", "")
        if not n.startswith("Edited"):
            self._note = "Edited by user. Based on: " + n
            self.source_lab.setText(self._note)

    def _filter(self, text):
        words = text.lower().split()
        for i in range(self.tree.topLevelItemCount()):
            cat = self.tree.topLevelItem(i)
            shown = 0
            for j in range(cat.childCount()):
                it = cat.child(j)
                hay = (it.text(0) + " " + cat.text(0)).lower()
                ok = all(w in hay for w in words)
                it.setHidden(not ok)
                shown += ok
            cat.setHidden(shown == 0)
            cur = self.tree.currentItem()
            cat.setExpanded(bool(words) and 0 < shown <= 40 or (not words and cur is not None and cur.parent() is cat))

    def _pick(self, it, _prev=None):
        if it is None or it.data(0, Qt.UserRole) is None:
            return
        self._load(materials.get(it.data(0, Qt.UserRole)))

    def _load(self, m):
        it = getattr(self, "_items", {}).get(m.name)
        if it is not None and it.parent() is not None:          # show where it is in the tree
            it.parent().setExpanded(True)
            self.tree.blockSignals(True)
            self.tree.setCurrentItem(it)
            self.tree.blockSignals(False)
        self._cat = m.category
        self._note = m.note
        self.source_lab.setText(m.note)
        self.name.setText(m.name)
        for k, w in self.fields.items():
            w.blockSignals(True)
            w.setValue(getattr(m, k))
            w.blockSignals(False)
        self._model_text()

    def material(self):
        v = {k: w.value() for k, w in self.fields.items()}
        return materials.Material(name=self.name.text().strip() or "Custom", category=getattr(self, "_cat", "Custom"),
                                  note=getattr(self, "_note", ""), **v)

    def _model_text(self):
        """What the solvers make of the numbers (deck._mat_cards), in plain words."""
        m = self.material()
        elastic = m.yield_mpa <= 0
        for k in ("uts_mpa", "eps_u", "fail_strain"):          # without a yield strength they do nothing
            self.fields[k].setEnabled(not elastic)
        self.fields["brittle_mpa"].setEnabled(elastic)
        if elastic:
            from .. import jc as _jc
            bs = _jc.brittle_strength(m.name, m.to_dict())
            txt = (f"<b>Brittle.</b> Elastic until an element's largest tensile stress reaches {bs[0]:g} MPa; then the "
                   "element is taken out. Pressure alone never breaks it." if bs else
                   "<b>Elastic only.</b> The part springs back whatever the stress: no dent, no break. Enter a yield "
                   "strength to see permanent bending, or a breaking stress for a brittle material.")
        else:
            from .. import deck as _deck
            full, fail = _deck.published_sets(m)
            if full:
                txt = (f"<b>Published Johnson-Cook set</b>: ({full['A']:g} + {full['B']:g}·εp<sup>{full['n']:g}</sup>) MPa, "
                       f"stronger with speed (C = {full['C']:g}) and softer with heat (m = {full['m']:g}).")
            elif m.hardening().flat:
                txt = (f"<b>No hardening.</b> The stress stays at the yield strength, {m.yield_mpa:g} MPa"
                       + (": enter the strain at the tensile strength to use the tensile strength." if
                          m.uts_mpa > m.yield_mpa else "."))
            else:
                txt = (f"<b>Hardening curve through your numbers:</b> yields at {m.yield_mpa:g} MPa, reaches "
                       f"{m.uts_mpa:g} MPa at a strain of {m.eps_u:g}. In between it is an estimate: measured curves with "
                       "the same numbers differ from it by up to about 16 %.")
            note = materials.caution(m)                        # (the same words as under the results)
            if note:
                txt += f"<br><b>Not in the calculation.</b> {html.escape(note)}"
            if m.fail_strain > 0:
                if fail:
                    txt += ("<br><b>Breaks</b> at a published failure strain that depends on the kind of stress and on "
                            f"speed ({fail[2]}). The number above only switches it on.")
                    if fail[0][4] and not full:
                        txt += " Its temperature term has no effect here: this material does not heat up in the calculation."
                else:
                    txt += (f"<br><b>Breaks</b> where the plastic strain reaches {m.fail_strain:g}, in tension, shear and "
                            "compression alike.")
        self.model_lab.setText(txt)

    def _apply(self):
        m = self.material()
        if m.yield_mpa > 0 and m.uts_mpa < m.yield_mpa:
            QMessageBox.warning(self, "Material", "Tensile strength must be at least the yield strength.")
            return
        from ..hardening import least_strain
        if m.yield_mpa > 0 and m.uts_mpa > m.yield_mpa and 0 < m.eps_u < least_strain(m.uts_mpa, m.E, m.nu) - 1e-9:
            QMessageBox.warning(self, "Material", f"The strain at the tensile strength is too small: to reach "
                                f"{m.uts_mpa:g} MPa this material must stretch by at least "
                                f"{least_strain(m.uts_mpa, m.E, m.nu):.3g}. Enter a larger one (the uniform elongation "
                                "of the tension test).")
            return
        n = 0
        new = m.to_dict()
        for b, c in self.targets:
            if c.isChecked():
                # the same material (by name) keeps what this dialog does not show - its own brittle strength
                # (brittle_mpa), a thermal conductivity k_wmk (review 2026-12-24: they were dropped); another
                # material does not inherit them
                old = b.material if isinstance(b.material, dict) else {}
                keep = {k: v for k, v in old.items() if k not in new} if old.get("name") == new["name"] else {}
                b.material = {**keep, **new}
                n += 1
        self.applied = n > 0
        if n:
            self.accept()


# ======================================================================= new study
class NewStudyDialog(QDialog):
    def __init__(self, parent):
        super().__init__(parent)
        self.setWindowTitle("New Study")
        self.setWindowIcon(icon("study"))
        self.resize(640, 560)
        lay = QVBoxLayout(self)
        name_row = QHBoxLayout()
        name_row.addWidget(QLabel("Study name"))
        self.name = QLineEdit("Study 1")
        name_row.addWidget(self.name, 1)
        lay.addLayout(name_row)
        g = QGroupBox("Type")
        gl = QVBoxLayout(g)
        self.type_buttons = {}
        desc = {
            "drop": "Drop the part from a height onto a rigid floor (gravity, impact, bounce).",
            "impact": "Bodies with initial velocities hitting each other or a rigid wall.",
            "dynamic": "Fixtures plus time-varying forces, pressures or prescribed motion (crush, pull, press).",
        }
        bg = QButtonGroup(self)
        for k, lab in model.STUDY_TYPES.items():
            b = QToolButton()
            b.setCheckable(True)
            b.setIcon(icon(k))
            b.setIconSize(b.iconSize() * 2.2)
            b.setToolButtonStyle(Qt.ToolButtonTextBesideIcon)
            b.setText(f"  {lab}\n  {desc[k]}")
            b.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Fixed)
            b.setStyleSheet("QToolButton{text-align:left;padding:6px;} QToolButton:checked{background:#d6e6ff;"
                            "border:1px solid #2d7ff9;border-radius:4px;}")
            bg.addButton(b)
            gl.addWidget(b)
            self.type_buttons[k] = b
        self.type_buttons["drop"].setChecked(True)
        lay.addWidget(g)

        geo = QGroupBox("Geometry")
        gf = QFormLayout(geo)
        self.src = QComboBox()
        self.src.addItem("Open a CAD file (STEP / IGES / BREP / STL)...", "file")
        self.src.addItem("Box", "box")
        self.src.addItem("Cylinder", "cylinder")
        self.src.addItem("Tube", "tube")
        self.src.addItem("Sphere", "sphere")
        gf.addRow("Source", self.src)
        prow = QHBoxLayout()
        self.path = QLineEdit()
        self.path.setPlaceholderText("Export your SolidWorks part/assembly as STEP (*.step)")
        br = QPushButton("Browse...")
        br.clicked.connect(self._browse)
        prow.addWidget(self.path, 1)
        prow.addWidget(br)
        self.path_w = QWidget()
        self.path_w.setLayout(prow)
        gf.addRow("File", self.path_w)
        from solverstudio.gui.cad_unit import UnitBox      # one box and one check for every New Study dialog
        self.scale = UnitBox()                             # asked for only when the file does not state its unit
        self.scale.add_to(gf)
        self.scale.follow(self.path)
        self.dim_w = QWidget()
        dl = QGridLayout(self.dim_w)
        dl.setContentsMargins(0, 0, 0, 0)
        self.dims = {}
        for k, (key, lab, v) in enumerate([("x", "X", 50), ("y", "Y", 50), ("z", "Z / height", 50),
                                           ("r", "Radius", 25), ("h", "Height", 50), ("ro", "Outer R", 25),
                                           ("ri", "Inner R", 22)]):
            s = dspin(v, 0.001, 1e6, 3, "mm")
            lab_w = QLabel(lab)
            dl.addWidget(lab_w, k // 2, (k % 2) * 2)
            dl.addWidget(s, k // 2, (k % 2) * 2 + 1)
            self.dims[key] = (lab_w, s)
        gf.addRow("Dimensions", self.dim_w)
        lay.addWidget(geo)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self._accept)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self.src.currentIndexChanged.connect(self._src)
        self.path.textChanged.connect(self._src)
        self._src()

    def _browse(self):
        p, _ = QFileDialog.getOpenFileName(self, "Open CAD file", os.path.expanduser("~"),
                                           "CAD (*.step *.stp *.iges *.igs *.brep *.stl);;All files (*)")
        if p:
            self.path.setText(p)

    def _src(self):
        s = self.src.currentData()
        self.path_w.setVisible(s == "file")
        self.scale.use(s == "file")
        need = {"box": "xyz", "cylinder": ("r", "h"), "sphere": ("r",), "tube": ("ro", "ri", "h")}.get(s, ())
        self.dim_w.setVisible(bool(need))
        for k, (lab, sp) in self.dims.items():
            vis = k in need
            lab.setVisible(vis)
            sp.setVisible(vis)

    def _accept(self):
        if self.src.currentData() == "file":
            from solverstudio.gui.cad_unit import chosen_file
            if chosen_file(self, self.path, self.scale, "New Study") is None:
                return
        if self.src.currentData() == "tube" and self.dims["ri"][1].value() >= self.dims["ro"][1].value():
            # (review 2026-12-24: the cut left nothing and the load said "no solid bodies")
            QMessageBox.warning(self, "New Study", "The tube's inner radius must be smaller than its outer radius.")
            return
        self.accept()

    def result_study(self) -> model.Study:
        st = model.Study(name=self.name.text().strip() or "Study 1")
        st.type = next(k for k, b in self.type_buttons.items() if b.isChecked())
        s = self.src.currentData()
        if s == "file":
            p = self.path.text()
            st.geometry = model.Geometry(kind="file", path=p, scale_to_mm=self.scale.scale())
        else:
            st.geometry = model.Geometry(kind=s, dims={k: sp.value() for k, (_, sp) in self.dims.items()})
        if st.type == "dynamic":
            st.run.end_time_ms = 5.0
        if st.type == "impact":
            st.run.end_time_ms = 2.0
        return st
