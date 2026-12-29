"""PropertyManager-style panels and dialogs (SOLIDWORKS Flow Simulation layout)."""
from __future__ import annotations

import math
import os

from PySide6.QtCore import Qt, Signal
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QPushButton, QToolButton, QListWidget, QListWidgetItem,
    QComboBox, QDoubleSpinBox, QSpinBox, QCheckBox, QGroupBox, QFormLayout, QDialog, QDialogButtonBox,
    QTreeWidget, QTreeWidgetItem, QLineEdit, QFileDialog, QRadioButton, QButtonGroup, QSlider, QFrame,
    QScrollArea, QMessageBox,
)

from .. import checks, fluids, model
from .icons import icon

AXES = [("+X", (1, 0, 0)), ("-X", (-1, 0, 0)), ("+Y", (0, 1, 0)), ("-Y", (0, -1, 0)), ("+Z", (0, 0, 1)),
        ("-Z", (0, 0, -1))]
BC_ICON = {"inlet_velocity": "inlet", "inlet_volume_flow": "inlet", "inlet_mass_flow": "inlet",
           "outlet_pressure": "pressure_bc", "outlet_volume_flow": "outlet", "slip_wall": "wall",
           "inlet_total": "inlet", "outlet_supersonic": "outlet"}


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


def note(text):
    lab = QLabel(f"<span style='color:#555'>{text}</span>")
    lab.setWordWrap(True)
    return lab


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
    """Blue selection box like SOLIDWORKS' 'Faces to apply ...' field."""
    changed = Signal(list)

    def __init__(self, mesh_getter, label="Faces"):
        super().__init__()
        self.mesh_getter = mesh_getter
        lay = QVBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)
        lay.addWidget(QLabel(f"<b>{label}</b>"))
        lay.addWidget(note("Click faces in the graphics area; click again to deselect."))
        self.list = QListWidget()
        self.list.setStyleSheet("QListWidget{background:#e8f1ff;border:1px solid #6aa0f0;}")
        self.list.setMinimumHeight(90)
        lay.addWidget(self.list)
        row = QHBoxLayout()
        self.total = QLabel("")
        clr = QPushButton("Clear selections")
        clr.clicked.connect(self.clear)
        row.addWidget(self.total, 1)
        row.addWidget(clr)
        lay.addLayout(row)
        self.faces: list[int] = []

    def set_faces(self, faces):
        self.faces = list(dict.fromkeys(int(f) for f in faces))
        self._sync()

    def toggle(self, face):
        if face in self.faces:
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
        tot = 0.0
        for f in self.faces:
            txt = f"Face<{f}>"
            if mesh is not None:
                a = mesh.face_area([f])
                tot += a
                txt += f"   ({a:.4g} mm²)"
            self.list.addItem(QListWidgetItem(icon("body"), txt))
        self.total.setText(f"Total area {tot:.4g} mm²" if self.faces else "")
        self.changed.emit(list(self.faces))


class Panel(QWidget):
    """Base PropertyManager panel. Subclasses fill self.body and implement apply()."""
    done = Signal(bool)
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
        self.body.addWidget(g)
        return f

    def add_faces(self, faces, label="Faces"):
        self.faces = FaceList(lambda: self.main.tess, label)
        self.faces.set_faces(faces)
        self.faces.changed.connect(self.main.viewer.set_selection)
        self.body.addWidget(self.faces)
        self.main.viewer.set_selection(faces)


# ======================================================================= boundary condition
class BoundaryPanel(Panel):
    wants_faces = True

    def __init__(self, main, index=None, kind="inlet_velocity"):
        st = main.study
        self.index = index
        bc = st.boundaries[index] if index is not None else model.Boundary(kind, [], 0.0, "")
        super().__init__("Boundary Condition", BC_ICON.get(bc.kind, "inlet"), main)
        f = self.group("Type")
        self.kind = QComboBox()
        self.around = st.type == "external"
        self.can = checks.conditions(st)
        if index is None and bc.kind not in self.can:
            bc.kind = self.can[0]
        for k, (lab, unit, tip) in model.BC_TYPES.items():
            if k in self.can or k == bc.kind:
                self.kind.addItem(icon(BC_ICON[k]), lab, k)
        self.kind.setCurrentIndex(self.kind.findData(bc.kind))
        f.addRow(self.kind)
        self.tip = note("")
        f.addRow(self.tip)
        self.add_faces(bc.faces, "Faces to apply the boundary condition")
        g = self.group("Value")
        self.value = dspin(bc.value, -1e9, 1e9, 4)
        self.vlab = QLabel()
        g.addRow(self.vlab, self.value)
        n = self.group("Name")
        self.name = QLineEdit(bc.name)
        n.addRow(self.name)
        self.kind.currentIndexChanged.connect(self._kind)
        self._kind()
        if not self.can:
            self.body.addWidget(note("Flow around a part: speed and direction are set in Flow & Domain. Nothing can be set on the "
                                     "faces of the part, they all have friction. Close this panel and delete the condition: "
                                     "right-click it in the study tree."))
        elif self.around:
            self.body.addWidget(note("Flow around a part: speed and direction are set in Flow & Domain. On the faces of the "
                                     "part only an Ideal wall can be set: it takes the friction away there. All other faces "
                                     + ("are frictionless too (gas without viscosity)."
                                        if st.gas.enabled and not st.gas.viscous else "have friction.")))
        elif main.study.gas.enabled:
            # the walls as the gas case writes them (gas.py: no-slip and adiabatic with viscous gas) - this said
            # "frictionless" for viscous gas too (review 2026-12-24)
            walls = ("Faces without a boundary condition are no-slip, adiabatic walls (viscous gas); an Ideal wall is "
                     "frictionless." if main.study.gas.viscous else "All walls are frictionless.")
            self.body.addWidget(note("Compressible gas: pressures are ABSOLUTE (ambient = 101325 Pa). Subsonic "
                                     "inflow: total pressure inlet. Supersonic inflow: inlet velocity (above the "
                                     "speed of sound). Outflow: static pressure if subsonic, supersonic outlet if "
                                     "faster than sound. " + walls))
        else:
            self.body.addWidget(note("Faces without a boundary condition are walls (no slip). For internal "
                                     "flow every opening needs an inlet or a pressure condition; at least "
                                     "one opening must have a static pressure."))

    def _kind(self):
        k = self.kind.currentData()
        lab, unit, tip = model.bc_info(k, self.main.study)
        self.tip.setText(f"<span style='color:#555'>{tip}</span>")
        self.vlab.setText(lab.split(" (")[0])
        self.value.setSuffix(" " + unit if unit else "")
        self.value.setEnabled(bool(unit))
        if not self.name.text() or self.name.text().split("-")[0] in [v[0].split(" (")[0] for v in model.BC_TYPES.values()]:
            n = sum(1 for b in self.main.study.boundaries if b.kind == k) + (0 if self.index is not None else 1)
            self.name.setText(f"{lab.split(' (')[0]}-{max(n, 1)}")
        self.header.findChildren(QLabel)[0].setPixmap(icon(BC_ICON[k]).pixmap(28, 28))

    def apply(self):
        faces = self.faces.faces if self.faces else []
        if not faces:
            raise ValueError("Select at least one face.")
        k = self.kind.currentData()
        if k not in self.can:
            raise ValueError("In a flow around a part " + (
                "only an Ideal wall can be set on its faces. Choose Ideal wall, or delete" if self.can else
                "nothing can be set on its faces, they all have friction. Delete") + " this condition in the study tree.")
        if k.startswith("inlet") and self.value.value() <= 0:
            raise ValueError("Inflow must be positive.")
        if k in model.GAS_ONLY and not self.main.study.gas.enabled:
            raise ValueError("This condition is for compressible gas flow: switch it on first "
                             "(Fluid > Compressible gas).")
        bc = model.Boundary(k, list(faces), float(self.value.value()), self.name.text().strip() or k)
        st = self.main.study
        # a face can carry one condition only
        for i, b in enumerate(st.boundaries):
            if i != self.index:
                b.faces = [x for x in b.faces if x not in faces]
        if self.index is None:
            st.boundaries.append(bc)
        else:
            st.boundaries[self.index] = bc
        st.boundaries = [b for b in st.boundaries if b.faces]
        return True


# ======================================================================= external flow
class ExternalPanel(Panel):
    def __init__(self, main):
        super().__init__("Flow Around the Part", "domain", main)
        e = main.study.external
        f = self.group("Free stream")
        self.dir = QComboBox()
        for lab, v in AXES:
            self.dir.addItem(lab, v)
        i = next((k for k, (_, v) in enumerate(AXES) if list(v) == [round(x) for x in e.direction]), 0)
        self.dir.setCurrentIndex(i)
        f.addRow("Flow direction", self.dir)
        self.speed = dspin(e.speed, 1e-6, 1e4, 4, "m/s", 0.5)
        f.addRow("Speed", self.speed)
        if main.study.gas.enabled:
            from .. import gas as _gas
            a = _gas.state(main.study)["a"]
            self.mach = QLabel()
            f.addRow("Mach number", self.mach)
            upd = lambda *_: self.mach.setText(f"{self.speed.value() / a:.3f}   (speed of sound {a:.1f} m/s)")  # noqa: E731
            self.speed.valueChanged.connect(upd)
            upd()
        self.lift = QComboBox()
        for lab, v in AXES:
            self.lift.addItem(lab, v)
        j = next((k for k, (_, v) in enumerate(AXES) if list(v) == [round(x) for x in e.lift_direction]), 4)
        self.lift.setCurrentIndex(j)
        f.addRow("Lift direction", self.lift)
        g = self.group("Computational domain (in part lengths)")
        self.up = dspin(e.upstream, 1, 50, 1, "", 0.5)
        self.down = dspin(e.downstream, 2, 100, 1, "", 1)
        self.side = dspin(e.sides, 1, 50, 1, "", 0.5)
        g.addRow("Upstream", self.up)
        g.addRow("Downstream", self.down)
        g.addRow("Sides", self.side)
        r = self.group("Reference area (for Cd)")
        self.area = dspin(e.ref_area_mm2, 0, 1e12, 2, "mm²", 10)
        self.area.setSpecialValueText("Frontal area (automatic)")
        r.addRow(self.area)
        self.body.addWidget(note("The domain is a box aligned with the flow; its sides are frictionless. "
                                 "Larger domains are more accurate and slower."))

    def apply(self):
        e = self.main.study.external
        # checked before anything is stored (found 2026-12-13: a refused Apply had already changed the study)
        d_, l_ = list(self.dir.currentData()), list(self.lift.currentData())
        if abs(sum(a * b for a, b in zip(d_, l_))) > 0.5:
            raise ValueError("Lift direction must be perpendicular to the flow.")
        if self.main.study.gas.enabled:
            from .. import gas as _gas
            slow = _gas.too_slow(self.main.study, self.speed.value())
            if slow:
                raise ValueError(slow)
        e.direction, e.lift_direction = d_, l_
        e.speed, e.upstream, e.downstream, e.sides = (self.speed.value(), self.up.value(), self.down.value(),
                                                      self.side.value())
        e.ref_area_mm2 = self.area.value()
        return True


# ======================================================================= mesh
class MeshPanel(Panel):
    def __init__(self, main):
        super().__init__("Global Mesh", "mesh", main)
        m = main.study.mesh
        f = self.group("Level of initial mesh")
        row = QHBoxLayout()
        row.addWidget(QLabel("Coarse"))
        self.level = QSlider(Qt.Horizontal)
        self.level.setRange(1, 7)
        self.level.setValue(m.level)
        self.level.setTickPosition(QSlider.TicksBelow)
        row.addWidget(self.level, 1)
        row.addWidget(QLabel("Fine"))
        w = QWidget()
        w.setLayout(row)
        f.addRow(w)
        self.lvl_lab = QLabel()
        f.addRow(self.lvl_lab)
        a = self.group("Advanced")
        self.size = dspin(m.cell_size_mm, 0, 1e5, 4, "mm", 0.1)
        self.size.setSpecialValueText("From level")
        a.addRow("Cell size", self.size)
        self.layers = QSpinBox()
        self.layers.setRange(0, 10)
        self.layers.setValue(m.boundary_layers)
        self.layers.setSpecialValueText("Off")
        a.addRow("Wall layers", self.layers)
        if main.study.gas.enabled and not main.study.gas.viscous:
            self.layers.setEnabled(False)               # (kept in the study, not used: case.write_case)
            self.layers.setToolTip("A gas without friction has no layer at the wall.")
        self.check = QCheckBox("Check the mesh after the run")
        self.check.setChecked(bool(getattr(m, "check", True)))
        self.check.setToolTip("Solves the study once more with cells twice as large (about an eighth of the cells) and shows how "
                              "much the results change: that is about how far they still depend on the mesh.")
        a.addRow(self.check)
        self.est = note("")
        self.body.addWidget(self.est)
        self.warn = note("")                            # too few cells across the narrowest passage
        self.body.addWidget(self.warn)
        self.level.valueChanged.connect(self._est)
        self.size.valueChanged.connect(self._est)
        self._est()

    def _est(self):
        st = self.main.study
        st_mesh = st.mesh
        old = (st_mesh.level, st_mesh.cell_size_mm)
        st_mesh.level, st_mesh.cell_size_mm = self.level.value(), self.size.value()
        try:
            pl = self.main.plan_preview()
            if pl:
                txt = (f"Cell size {pl['cell_mm']:.3g} mm, roughly {pl['est_cells']:,.0f} cells (the mesher refines curved "
                       "faces, so the real count differs).")
                few = [t for t in checks.cautions(st, pl) if t.startswith(checks.GAP_TEXT)]
                if pl.get("gap_mm"):
                    lev = max(pl.get("narrow") or {0: 0})
                    txt += (f" Narrowest passage between two walls: {pl['gap_mm']:.3g} mm, about {pl['gap_cells']:.2g} cells across"
                            + (f" (cells up to {2 ** lev} times smaller there)" if lev else "") + ".")
                self.est.setText(f"<span style='color:#555'>{txt}</span>")
                self.warn.setText(f"<span style='color:#b23b00'><b>{few[0]}</b></span>" if few else "")
        finally:
            st_mesh.level, st_mesh.cell_size_mm = old
        self.lvl_lab.setText(f"Level {self.level.value()}")

    def apply(self):
        m = self.main.study.mesh
        m.level, m.cell_size_mm, m.boundary_layers = self.level.value(), self.size.value(), self.layers.value()
        if self.check.isEnabled():
            m.check = self.check.isChecked()
        return True


# ======================================================================= solver settings
def _gas_iterations(study):
    from .. import gas
    return gas.ITERATIONS[study.type]


class SolvePanel(Panel):
    def __init__(self, main):
        super().__init__("Calculation Control", "settings", main)
        s = main.study.solve
        f = self.group("Finishing")
        self.iters = QSpinBox()
        self.iters.setRange(10, 100000)
        self.iters.setValue(s.max_iterations)
        f.addRow("Maximum iterations", self.iters)
        # (up to 10 % until 2026-12-25: that stops a run while its results still move - checks.MAX_GOAL_TOL)
        self.goal = dspin(s.goal_tolerance * 100, 0.001, checks.MAX_GOAL_TOL * 100, 3, "%", 0.05)
        f.addRow("Goals converged when change <", self.goal)
        g = self.group("Flow")
        self.turb = QComboBox()
        for k, v in model.TURBULENCE.items():
            self.turb.addItem(v, k)
        self.turb.setCurrentIndex(self.turb.findData(s.turbulence))
        g.addRow("Flow type", self.turb)
        self.tmodel = QComboBox()
        for k, v in model.TURBULENCE_MODELS.items():
            self.tmodel.addItem(v, k)
        self.tmodel.setCurrentIndex(max(self.tmodel.findData(getattr(s, "turbulence_model", "kOmegaSST")), 0))
        g.addRow("Turbulence model", self.tmodel)
        self.turb.currentIndexChanged.connect(lambda *_: self.tmodel.setEnabled(self.turb.currentData() != "laminar"))
        self.tmodel.setEnabled(self.turb.currentData() != "laminar")
        self.warn = note("")                            # what this flow type means for this study (checks.py)
        self.body.addWidget(self.warn)
        self.turb.currentIndexChanged.connect(self._say)
        self._say()
        if main.study.gas.enabled:                      # (they do not apply: they stood there and could be chosen)
            g.parentWidget().setVisible(False)
            self.warn.setVisible(False)
        else:
            self.body.addWidget(note("Turbulence models use wall functions (no need to resolve the wall layer). Smooth "
                                     "pipe at Re 50,000, pressure drop against the Petukhov correlation: k-omega SST "
                                     "-3 %, k-epsilon -2 %, realizable k-epsilon -5 %, Spalart-Allmaras +3 %."))
        p = self.group("Computer")
        self.threads = QSpinBox()
        self.threads.setRange(0, 256)
        self.threads.setValue(s.threads)
        self.threads.setSpecialValueText("Automatic")
        p.addRow("Parallel processes", self.threads)
        from flowstudio import foam as _foam
        _inst = _foam.find_install()
        if _inst and _inst.get("native"):
            self.threads.setEnabled(False)          # kept in the study (a PC with WSL's OpenFOAM uses it)
            self.body.addWidget(note(_foam.SERIAL_NOTE))
        # what the study solves: a gas study was described as incompressible and isothermal (review 2026-12-24)
        gs = main.study.gas
        what = ("Steady-state, incompressible, isothermal." if not gs.enabled else
                "Compressible gas, " + ("with friction (laminar)" if gs.viscous else "without friction") + ", steady. It takes "
                f"thousands of small steps: keep at least {_gas_iterations(main.study):,} iterations.")
        self.body.addWidget(note(what + " The run stops when every goal (pressures, flow rates, forces) has settled, "
                                        "or at the iteration limit."))

    def _say(self, *_):
        """Under the flow type: the regime this study gets, and why the choice is refused or doubtful."""
        st = self.main.study
        if st.gas.enabled:
            return
        old = st.solve.turbulence
        st.solve.turbulence = self.turb.currentData()
        try:
            pl = self.main.plan_preview()
            bad = checks.refusals(st, pl)
            said = bad or [t for t in (checks.regime_cautions(st, pl) if pl else [])]
        finally:
            st.solve.turbulence = old
        if said:
            self.warn.setText(f"<span style='color:#b23b00'><b>{' '.join(said)}</b></span>")
        elif pl and pl.get("Re"):
            self.warn.setText(f"<span style='color:#555'>Reynolds number about {pl['Re']:,.3g}: solved as {pl['regime']} flow.</span>")
        else:
            self.warn.setText("")

    def apply(self):
        s = self.main.study.solve
        s.max_iterations = self.iters.value()
        s.goal_tolerance = self.goal.value() / 100
        s.turbulence = self.turb.currentData()
        s.turbulence_model = self.tmodel.currentData()
        s.threads = self.threads.value()
        return True


# ======================================================================= fluid
class FluidDialog(QDialog):
    def __init__(self, parent, study: model.Study):
        super().__init__(parent)
        self.setWindowTitle("Fluid")
        self.setWindowIcon(icon("fluid"))
        self.resize(860, 520)
        self.study = study
        lay = QHBoxLayout(self)
        self.tree = QTreeWidget()
        self.tree.setHeaderLabel("Fluids")
        cats = {}
        for name, f in fluids.LIBRARY.items():
            if f.category not in cats:
                cats[f.category] = QTreeWidgetItem(self.tree, [f.category])
            it = QTreeWidgetItem(cats[f.category], [name])
            it.setIcon(0, icon("fluid"))
            it.setData(0, Qt.UserRole, name)
        self.tree.expandAll()
        lay.addWidget(self.tree, 2)
        right = QVBoxLayout()
        g = QGroupBox("Properties")
        form = QFormLayout(g)
        self.name = QLineEdit()
        form.addRow("Name", self.name)
        self.model = QComboBox()
        for k, v in fluids.MODELS.items():
            self.model.addItem(v, k)
        form.addRow("Viscosity", self.model)
        self.rho = dspin(1000, 1e-3, 1e5, 4, "kg/m³", 1)
        self.mu = dspin(1e-3, 0, 1e6, 7, "Pa·s", 1e-4)
        self.K = dspin(0, 0, 1e6, 5, "Pa·sⁿ", 0.1)
        self.n = dspin(1, 0.05, 3, 4, "", 0.05)
        self.tau0 = dspin(0, 0, 1e6, 4, "Pa", 1)
        self.muinf = dspin(0, 0, 1e6, 6, "Pa·s", 1e-3)
        self.lam = dspin(0, 0, 1e6, 4, "s", 0.1)
        # limits of the power law: hidden until 2026-12-25 and silently those of the library entry picked before
        self.mumin = dspin(0, 0, 1e9, 6, "Pa·s", 1e-3)
        self.mumax = dspin(0, 0, 1e9, 4, "Pa·s", 10)
        self.cap_tip = ("Below its yield stress the paste is solved as very stiff instead of rigid. 0 = automatic: the viscosity it has "
                        "at 1 % of the flow's shear rate. A lower value lets the paste creep where it should stand still.")
        for w in (self.mumin, self.mumax):
            w.setSpecialValueText("None")
            w.setToolTip("Only if the real fluid has such a limit (the flat ends of its measured viscosity curve). 0 = none.")
        self.rows = {}
        for key, lab, w in (("rho", "Density", self.rho), ("mu", "Dynamic viscosity", self.mu),
                            ("K", "Consistency K", self.K), ("n", "Flow index n", self.n),
                            ("tau0", "Yield stress", self.tau0), ("muinf", "Infinite-shear viscosity", self.muinf),
                            ("lam", "Time constant λ", self.lam),
                            ("mumin", "Viscosity never below", self.mumin),
                            ("mumax", "Viscosity never above", self.mumax)):
            lab_w = QLabel(lab)
            form.addRow(lab_w, w)
            self.rows[key] = (lab_w, w)
        right.addWidget(g)
        self.src = note("")
        right.addWidget(self.src)
        gs = study.gas
        # (no "no friction" in the title: the viscous option below has friction - review 2026-12-24)
        self.gas_box = QGroupBox("Compressible gas (ideal gas: shocks, nozzles, supersonic flow)")
        self.gas_box.setCheckable(True)
        self.gas_box.setChecked(bool(gs.enabled))
        gf = QFormLayout(self.gas_box)
        self.g_gamma = dspin(gs.gamma, 1.01, 1.99, 4, "", 0.01)
        self.g_R = dspin(gs.R, 1, 1e5, 3, "J/(kg·K)", 1)
        self.g_T = dspin(gs.temperature, 1, 1e4, 2, "K", 1)
        self.g_p = dspin(gs.pressure, 1, 1e9, 1, "Pa abs", 1000)
        gf.addRow("Ratio of specific heats γ", self.g_gamma)
        gf.addRow("Gas constant R", self.g_R)
        gf.addRow("Temperature", self.g_T)
        gf.addRow("Pressure", self.g_p)
        from PySide6.QtWidgets import QCheckBox as _QCheckBox
        self.g_visc = _QCheckBox("Viscous gas: friction and heat conduction (walls no-slip, adiabatic)")
        self.g_visc.setChecked(bool(getattr(gs, "viscous", False)))
        if study.type == "external" and not self.g_visc.isChecked():        # refused at the start (gas_notes.refusals)
            self.g_visc.setEnabled(False)
            self.g_visc.setToolTip("Not available for the flow around a part: it has never been checked against a known result.")
        gf.addRow(self.g_visc)
        self.g_mu = dspin(getattr(gs, "mu", 1.81e-5) * 1e6, 1e-3, 1e6, 4, "µPa·s", 0.1)
        self.g_Pr = dspin(getattr(gs, "Pr", 0.71), 0.01, 100, 3, "", 0.01)
        gf.addRow("Gas viscosity", self.g_mu)
        gf.addRow("Prandtl number", self.g_Pr)
        from PySide6.QtWidgets import QComboBox as _QComboBox
        self.g_turb = _QComboBox()
        self.g_turb.addItem("Laminar", "laminar")
        self.g_turb.addItem("Turbulent: k-ω SST, wall functions", "kOmegaSST")
        self.g_turb.setCurrentIndex(max(self.g_turb.findData(getattr(gs, "turbulence", "laminar")), 0))
        from flowstudio import gas as _gasmod
        if not _gasmod.TURBULENT_GAS:            # failed its benchmark: shown, not selectable
            it = self.g_turb.model().item(1)
            it.setEnabled(False)
            it.setToolTip("Not available yet: failed the Mach 2 flat-plate benchmark (wall friction 28 % low).")
            self.g_turb.setCurrentIndex(0)
        self.g_ti = dspin(getattr(gs, "turb_intensity", 0.01) * 100, 0.01, 20, 2, "%", 0.5)
        gf.addRow("Boundary layers", self.g_turb)
        gf.addRow("Free-stream turbulence intensity", self.g_ti)

        def _vis(*_):
            on = self.g_visc.isChecked()
            for w in (self.g_mu, self.g_Pr, self.g_turb):
                w.setEnabled(on)
            # the intensity only matters for turbulent layers
            self.g_ti.setEnabled(on and self.g_turb.currentData() == "kOmegaSST")
        self.g_visc.toggled.connect(_vis)
        self.g_turb.currentIndexChanged.connect(_vis)
        _vis()
        # (this note told of accuracies of 15 to 28 % that had been measured before the solvers and the meshes changed; the
        # numbers now stand where they are read from the recorded tests: Help and the report - 2026-12-25)
        gf.addRow(note("Air: γ 1.4, R 287.05, viscosity 18.1 µPa·s, Prandtl number 0.71. The list of fluids is not used for a gas.<br>"
                       "Temperature and pressure are those of the free stream around a part, or of the gas at a supersonic inlet. "
                       "A total-pressure inlet takes its gas at this temperature, at rest.<br>"
                       "Without 'Viscous gas' there is no friction: good for pressures, shock waves, mass flow and pressure "
                       "forces. With it the walls slow the gas down in a thin layer. That layer must be smooth (laminar) and many "
                       "cells thick; a run where it is not is refused, with what to change.<br>"
                       "OpenFOAM solves a gas study, SU2 checks it. It gets at least 8,000 iterations (16,000 around a part)."))
        right.addWidget(self.gas_box)
        right.addStretch(1)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self._ok)
        bb.rejected.connect(self.reject)
        right.addWidget(bb)
        lay.addLayout(right, 3)
        self.model.currentIndexChanged.connect(self._vis)
        self.tree.currentItemChanged.connect(self._pick)
        self._load(study.fluid_obj())

    def _vis(self):
        m = self.model.currentData()
        show = {"newtonian": {"rho", "mu"}, "powerLaw": {"rho", "K", "n", "mumin", "mumax"},
                "HerschelBulkley": {"rho", "mu", "K", "n", "tau0"},
                "BirdCarreau": {"rho", "mu", "muinf", "lam", "n"}}[m]
        for k, (lab, w) in self.rows.items():
            lab.setVisible(k in show)
            w.setVisible(k in show)
        self.rows["mu"][0].setText({"newtonian": "Dynamic viscosity", "HerschelBulkley": "Viscosity cap (below yield)",
                                    "BirdCarreau": "Zero-shear viscosity"}.get(m, "Dynamic viscosity"))
        self.mu.setSpecialValueText("Automatic" if m == "HerschelBulkley" else "")
        self.mu.setToolTip(self.cap_tip if m == "HerschelBulkley" else "")

    def _pick(self, it, _prev=None):
        if it is not None and it.data(0, Qt.UserRole):
            self._load(fluids.get(it.data(0, Qt.UserRole)))

    def _load(self, f: fluids.Fluid):
        self.name.setText(f.name)
        self.model.setCurrentIndex(self.model.findData(f.model))
        self.rho.setValue(f.density)
        self.mu.setValue(f.viscosity)
        self.K.setValue(f.K)
        self.n.setValue(f.n)
        self.tau0.setValue(f.tau0)
        self.muinf.setValue(f.mu_inf)
        self.lam.setValue(f.lam)
        self.mumin.setValue(f.mu_min)
        self.mumax.setValue(f.mu_max)
        self._extra = (f.category, f.note)
        self.src.setText(f"<span style='color:#7a4b00'>{f.note}</span>" if f.note else "")
        self._vis()

    def fluid(self) -> fluids.Fluid:
        m = self.model.currentData()
        cat, nt = self._extra
        mu, limits = self.mu.value(), (0.0, 0.0)
        if m == "powerLaw":
            mu = max(self.K.value(), 1e-9)     # reference value only
            limits = (self.mumin.value(), self.mumax.value())
        return fluids.Fluid(self.name.text().strip() or "Custom fluid", self.rho.value(), mu, m, self.K.value(),
                            self.n.value(), self.tau0.value(), self.muinf.value(), self.lam.value(), *limits, cat, nt)

    def _ok(self):
        f = self.fluid()
        wrong = [] if self.gas_box.isChecked() else fluids.problems(f)      # (a gas study does not use these values)
        if wrong:
            QMessageBox.warning(self, "Fluid", " ".join(wrong))
            return
        self.study.fluid = f.to_dict()
        gs = self.study.gas
        gs.enabled = self.gas_box.isChecked()
        gs.gamma, gs.R, gs.temperature, gs.pressure = (self.g_gamma.value(), self.g_R.value(), self.g_T.value(),
                                                       self.g_p.value())
        gs.viscous, gs.mu, gs.Pr = self.g_visc.isChecked(), self.g_mu.value() * 1e-6, self.g_Pr.value()
        gs.turbulence, gs.turb_intensity = self.g_turb.currentData(), self.g_ti.value() / 100.0
        if gs.enabled:                                  # (the note in this dialog says so)
            s = self.study.solve
            s.max_iterations = max(s.max_iterations, _gas_iterations(self.study))
        self.accept()


# ======================================================================= new study
SHAPES = {
    "file": ("CAD file (STEP, IGES, STL)", {}),
    "cylinder": ("Pipe / cylinder (fluid volume)", {"r": ("Radius", 5.0), "h": ("Length", 200.0)}),
    "box": ("Box (channel / fluid volume)", {"x": ("Length X", 100.0), "y": ("Width Y", 20.0), "z": ("Height Z", 20.0)}),
    "sphere": ("Sphere", {"r": ("Radius", 10.0)}),
}


class NewStudyDialog(QDialog):
    def __init__(self, parent):
        super().__init__(parent)
        self.setWindowTitle("New Flow Study (Wizard)")
        self.setWindowIcon(icon("study"))
        self.resize(660, 600)
        lay = QVBoxLayout(self)
        row = QHBoxLayout()
        row.addWidget(QLabel("Study name"))
        self.name = QLineEdit("Flow 1")
        row.addWidget(self.name, 1)
        lay.addLayout(row)
        g = QGroupBox("Analysis type")
        gl = QVBoxLayout(g)
        self.types = QButtonGroup(self)
        for i, (k, (lab, tip)) in enumerate(model.ANALYSIS_TYPES.items()):
            rb = QRadioButton(lab)
            rb.setProperty("key", k)
            rb.setChecked(i == 0)
            self.types.addButton(rb)
            gl.addWidget(rb)
            gl.addWidget(note(tip))
        lay.addWidget(g)
        gg = QGroupBox("Geometry")
        gf = QFormLayout(gg)
        self.shape = QComboBox()
        for k, (lab, _) in SHAPES.items():
            self.shape.addItem(lab, k)
        gf.addRow("Source", self.shape)
        frow = QHBoxLayout()
        self.path = QLineEdit()
        self.path.setPlaceholderText("Choose a STEP/IGES/BREP/STL file")
        b = QPushButton("Browse...")
        b.clicked.connect(self._browse)
        frow.addWidget(self.path, 1)
        frow.addWidget(b)
        self.file_w = QWidget()
        self.file_w.setLayout(frow)
        gf.addRow("File", self.file_w)
        from solverstudio.gui.cad_unit import UnitBox      # one box and one check for every New Study dialog
        self.units = UnitBox()                             # asked for only when the file does not state its unit
        self.units.add_to(gf)
        self.units.follow(self.path)
        self.region = QComboBox()
        self.region.addItem("The part is the fluid volume (modelled as a solid)", False)
        self.region.addItem("Inside the part - its negative (openings closed with lids)", True)
        self.region.setToolTip("Inside the part: the app takes the space the part encloses, closes every opening "
                               "with a lid (as SOLIDWORKS Flow Simulation does after Create Lids) and solves the flow "
                               "in it. The lids become faces you pick as inlet and outlet.")
        gf.addRow("Fluid region", self.region)
        self.dims = {}
        for k, (_, dd) in SHAPES.items():
            for key, (lab, v) in dd.items():
                if key not in self.dims:
                    s = dspin(v, 1e-4, 1e6, 3, "mm", 1)
                    gf.addRow(lab, s)
                    self.dims[key] = (gf.labelForField(s), s)
        self.shape.currentIndexChanged.connect(self._shape)
        self.types.buttonToggled.connect(lambda *_a: self._shape())
        self.path.textChanged.connect(lambda *_a: self._shape())
        lay.addWidget(gg)
        fg = QGroupBox("Fluid")
        ff = QFormLayout(fg)
        self.fluid = QComboBox()
        for n in fluids.LIBRARY:
            self.fluid.addItem(icon("fluid"), n, n)
        self.fluid.setCurrentIndex(self.fluid.findData(fluids.DEFAULT))
        ff.addRow(self.fluid)
        lay.addWidget(fg)
        lay.addStretch(1)
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self._ok)
        bb.rejected.connect(self.reject)
        lay.addWidget(bb)
        self._shape()
        self.study = None

    def _shape(self):
        k = self.shape.currentData()
        self.file_w.setVisible(k == "file")
        lab = self.findChild(QFormLayout)
        for key, (lw, w) in self.dims.items():
            on = key in SHAPES[k][1]
            lw.setVisible(on)
            w.setVisible(on)
        is_stl = self.path.text().lower().endswith(".stl")
        self.units.use(k == "file")
        b = self.types.checkedButton() if hasattr(self, "types") else None
        internal = b is not None and b.property("key") == "internal"
        on = k == "file" and not is_stl and internal
        lab = self.findChild(QFormLayout)
        for w in (self.region, self.region.parentWidget().layout().labelForField(self.region)):
            if w is not None:
                w.setVisible(on)

    def _browse(self):
        p, _ = QFileDialog.getOpenFileName(self, "Open geometry", os.path.expanduser("~"),
                                           "CAD (*.step *.stp *.iges *.igs *.brep *.stl)")
        if p:
            self.path.setText(p)
            self._shape()

    def _ok(self):
        k = self.shape.currentData()
        st = model.Study(name=self.name.text().strip() or "Flow 1", type=self.types.checkedButton().property("key"))
        if k == "file":
            from solverstudio.gui.cad_unit import chosen_file
            if chosen_file(self, self.path, self.units) is None:
                return
            is_stl = self.path.text().lower().endswith(".stl")
            sc = self.units.scale()
            st.geometry = model.Geometry(kind="file", path=self.path.text(), scale_to_mm=sc,
                                         fluid_inside=bool(self.region.currentData()) and st.type == "internal"
                                         and not is_stl)
        else:
            st.geometry = model.Geometry(kind=k, dims={key: self.dims[key][1].value() for key in SHAPES[k][1]})
        st.fluid = fluids.get(self.fluid.currentData()).to_dict()
        if st.type == "external":
            st.mesh.level = 4
        self.study = st
        self.accept()
