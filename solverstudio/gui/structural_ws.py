"""Structural workspace: Static / Frequency / Buckling / Thermal, every run on all available solvers,
results cross-checked (verdict banner)."""
from __future__ import annotations

import math
import os
import threading
from dataclasses import asdict

import numpy as np
from PySide6.QtCore import Qt, Signal, QObject, QSize, QTimer
from PySide6.QtGui import QAction, QFont
from PySide6.QtWidgets import QApplication  # noqa: E402,F811
from PySide6.QtWidgets import (QStyle, 
    QMainWindow, QGridLayout, QToolBar, QToolButton, QMenu, QTreeWidget, QTreeWidgetItem, QSplitter, QStackedWidget,
    QMessageBox, QDialog, QVBoxLayout, QHBoxLayout, QLabel, QComboBox, QDialogButtonBox, QFormLayout,
    QLineEdit, QPushButton, QFileDialog, QGroupBox, QCheckBox, QWidget, QTableWidget, QTableWidgetItem,
    QHeaderView, QSlider, QProgressBar, QPlainTextEdit, QAbstractItemView, QDoubleSpinBox,
)

from impactstudio.gui.icons import icon
from impactstudio.gui.panels import Panel, DirectionPicker, dspin, MaterialDialog, MeshControls
from impactstudio.gui.viewer import Viewer
from ..core import mesher, materials
from ..modules.structural import model as sm, solvers, stress, multiphysics
from ..modules.structural.model import has_body_materials
from . import crash
from .cad_unit import UnitBox, ask as ask_unit, chosen_file, show_remarks
from .runguard import RunGuard, stop_button

TYPE_ICON = {"static": "load", "frequency": "graph", "buckling": "pressure", "thermal": "settings",
             "nonlinear": "contact", "fatigue": "graph", "acoustic": "velocity", "em_cavity": "settings",
             "electric": "settings", "acoustic_harm": "velocity", "contact": "contact",
             "thermal_stress": "load", "piezo": "settings", "dynamic": "graph", "creep": "graph", "harmonic": "graph",
             "shock": "graph", "vibroacoustic": "velocity", "fullwave": "settings", "composite_damage": "material"}

TYPE_ICON["manufacturing"] = "graph"           # manufacturing (C5)
TYPE_ICON["mag3d"] = "magnet"                   # 3-D magnetostatics (B10)
TYPE_ICON["shell"] = "material"                  # shells on CAD faces (P1)


def _load_types(st):
    if st.type == "manufacturing":                 # manufacturing (C5): the thermal loads of the process
        return dict(sm.THERMAL)
    if st.type == "thermal_stress":                 # coupled: mechanical, thermal and electrical loads in one menu
        return dict(sm.LOADS, **sm.THERMAL, voltage="Voltage (V) - Joule heating",
                    current="Current into the face (A) - Joule heating")
    if st.type == "harmonic":                       # the vibrating loads: their values are the amplitudes
        return {"force": "Force amplitude (total, N)", "pressure": "Pressure amplitude (MPa, into the face)"}
    if st.type == "piezo":
        return {"voltage": "Voltage on an electrode face (V)", "force": sm.LOADS["force"], "pressure": sm.LOADS["pressure"]}
    if st.type == "vibroacoustic":                  # structure loads and sound sources, all as amplitudes
        from .vibro_gui import LOADS as _VA_LOADS
        return dict(_VA_LOADS)
    if st.type == "shell":                          # shells: force on an edge / face, pressure, self weight
        return {"force": sm.LOADS["force"], "pressure": "Pressure (MPa, into the picked face)",
                "gravity": sm.LOADS["gravity"]}
    if st.type == "composite_damage":               # scaled by the load factor (no gravity)
        return {"force": sm.LOADS["force"], "pressure": sm.LOADS["pressure"]}
    return {"thermal": sm.THERMAL, "electric": sm.ELECTRIC, "acoustic_harm": sm.ACOUSTIC_LOADS}.get(st.type, sm.LOADS)


LOAD_UNITS = {"force": "N", "pressure": "MPa", "gravity": "m/s²", "temperature": "°C", "heat_flux": "W",
              "convection": "W/m²K", "voltage": "V", "current": "A", "velocity": "m/s"}


def switched_off(checks) -> set:
    """The solvers the user switched off. One that is not installed is not 'switched off': it is used as soon as it is
    installed (found 2026-12-21: pressing OK kept it off for good)."""
    if any(c.isEnabled() for c in checks.values()) and not any(c.isChecked() for c in checks.values()):
        raise ValueError("Keep at least one solver selected.")
    return {n for n, c in checks.items() if c.isEnabled() and not c.isChecked()}


def solver_notes(ws):
    """The solvers' own remarks on a run (what was approximated, an element too large ...) for the results panel."""
    import html as _html
    notes = list(dict.fromkeys(str(n) for r in ws.results for n in (getattr(r, "notes", None) or [])))
    if not notes:
        return None
    lab = QLabel("<b>Solver notes</b><br>" + "<br>".join("&bull; " + _html.escape(n) for n in notes))
    lab.setWordWrap(True)
    lab.setTextInteractionFlags(Qt.TextSelectableByMouse)
    lab.setStyleSheet("color:#455a64;background:#eceff1;padding:6px;border-radius:4px;")
    return lab


def creep_notes(ws, level):
    """What a creep result does not say (structural/creep.remarks) as a label: level "stop" in red, "note" quietly."""
    import html as _html
    from ..modules.structural import creep
    say = [t for lv, t in creep.remarks(getattr(ws, "_st_run", None) or ws.study, ws.results) if lv == level]
    if not say:
        return None
    head, style = {"stop": (creep.STOP, "color:white;background:#c62828;"),
                   "note": (creep.NOTE, "color:#1d2733;background:#eef3f8;")}[level]
    lab = QLabel(f"<b>{head}</b><br>" + "<br>".join("&bull; " + _html.escape(t) for t in say))
    lab.setWordWrap(True)
    lab.setTextInteractionFlags(Qt.TextSelectableByMouse)
    lab.setStyleSheet(style + "padding:6px;border-radius:4px;")
    return lab


def result_remarks(ws, level):
    """What the numbers do not say by themselves (structural/precheck.remarks, with what was unusual in the set-up) as a
    label under the verdict: "stop" in red, "warn" in amber, "note" quietly."""
    import html as _html
    from ..modules.structural import precheck
    say = [t for lv, t in (getattr(ws, "remarks", None) or []) if lv == level]
    if not say:
        return None
    head, style = {"stop": (precheck.STOP, "color:white;background:#c62828;"),
                   "warn": (precheck.WARN, "color:#5d3a00;background:#fff4e0;"),
                   "note": (precheck.NOTE, "color:#1d2733;background:#eef3f8;")}[level]
    lab = QLabel(f"<b>{head}</b><br>" + "<br>".join("&bull; " + _html.escape(t) for t in say))
    lab.setWordWrap(True)
    lab.setTextInteractionFlags(Qt.TextSelectableByMouse)
    lab.setStyleSheet(style + "padding:6px;border-radius:4px;")
    return lab


def fatigue_notes(ws):
    """What a fatigue result means for the part (structural/fatigue.notes) as a label: the warnings in bold."""
    import html as _html
    from ..modules.structural import fatigue
    try:
        say = fatigue.notes(getattr(ws, "_st_run", None) or ws.study, ws.mesh, ws.results)
    except ValueError:                                   # (results of a study that was changed since)
        say = []
    if not say:
        return None
    lab = QLabel("<br>".join("&bull; " + (f"<b>{_html.escape(t)}</b>" if warn else _html.escape(t)) for warn, t in say))
    lab.setWordWrap(True)
    lab.setTextInteractionFlags(Qt.TextSelectableByMouse)
    lab.setStyleSheet(("color:#5d3a00;background:#fff4e0;" if any(w for w, _t in say) else "color:#1d2733;background:#eef3f8;")
                      + "padding:6px;border-radius:4px;")
    return lab


def composite_note(ws):
    """What a composite result means for the part, as a label under the banner (composite_failure.under_results)."""
    import html as _html
    from ..modules.structural import composite_failure as cf, ortho
    st = getattr(ws, "_st_run", None) or ws.study
    if not st.ortho or st.type not in ("static", "frequency"):
        return None
    level, say = cf.under_results(st, ws.results) if st.type == "static" else ("open", [])
    if st.type == "frequency" or any(l.kind == "gravity" for l in st.loads):
        say = say + [ortho.density_text(st)]
    lab = QLabel("<b>Composite</b><br>" + "<br>".join("&bull; " + _html.escape(t) for t in say))
    lab.setWordWrap(True)
    lab.setTextInteractionFlags(Qt.TextSelectableByMouse)
    lab.setStyleSheet({"bad": "color:white;background:#c62828;"}.get(level, "color:#1d2733;background:#eef3f8;")
                      + "padding:6px;border-radius:4px;")
    return lab


def file_id(path) -> str:
    import hashlib
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def coupling_text(ws) -> str:
    """The two-way coupling summary of a run: per solver converged or not, iterations, residual, its message."""
    st = ws.study
    lines = []
    for r in ws.results:
        c = r.coupling
        if not c:
            continue
        h = c.get("history") or []
        last = f", last residual {h[-1][1]:.3g}" if h else ""
        steps = f" in {len(h)} time steps" if c.get("transient") else ""
        word = "converged" if c.get("converged") else "<b>NOT CONVERGED</b>"
        lines.append(f"{r.solver}: {word} - {c.get('iterations', len(h))} coupling iterations{steps}{last}"
                     + (f" ({c['message']})" if c.get("message") else ""))
    try:
        cs = multiphysics.settings(st)
        tol = f"tolerance {cs['tol']:g}, relaxation {cs['relax']:g}"
    except ValueError:
        tol = ""
    meas = next((r.coupling.get("measure") for r in ws.results if r.coupling and r.coupling.get("measure")), "")
    return ("<b>Two-way coupling</b> (current &harr; heat" + (" &harr; deformed shape" if
                                                              (st.coupling or {}).get("deform") else "")
            + " &rarr; stress, " + tol + ")<br>" + "<br>".join(lines)
            + "<br><span style='font-size:small'>Graph: each solver's own residual per iteration"
            + (" (per time step: the last iteration's)" if st.transient else "") + ". scikit-fem: " + meas
            + "; Elmer: its steady-state relative change of the temperature.</span>")


def _load_title(st):
    if st.type == "manufacturing":
        return "Thermal Loads"
    return {"thermal": "Thermal Loads", "electric": "Electrical Loads",
            "acoustic_harm": "Sound Sources", "thermal_stress": "Loads (mechanical, thermal, electrical)",
            "piezo": "Loads and Electrodes", "vibroacoustic": "Loads and Sound Sources"}.get(
        st.type, "External Loads")


def _load_panel_title(st):
    """The title of the panel of one load (review 2026-12-24: cutting the folder's last letter gave "Loads
    (mechanical, thermal, electrical")."""
    t = _load_title(st)
    return {"Loads (mechanical, thermal, electrical)": "Load (mechanical, thermal or electrical)",
            "Loads and Electrodes": "Load or Electrode", "Loads and Sound Sources": "Load or Sound Source"}.get(
        t, t[:-1] if t.endswith("s") else t)


class _Bridge(QObject):
    tess = Signal(object, str)
    tess_gen = Signal(object, str, int)          # a geometry load's result with its number (_load_geo)
    line = Signal(str)
    done = Signal(object, str)


_GEO_LOCK = threading.Lock()                     # numbers the geometry loads (StructuralWorkspace._load_geo)
_CACHE_MAGIC = b"SolverStudio results cache 2\n"   # a signed results cache: magic, pickle, HMAC-SHA256 of the pickle


def _cache_key() -> bytes:
    """This user's secret that signs the results caches (review 2026-12-24: a study file names its work folder, and
    a pickle planted there ran code when the study was opened). Made once, kept in %LOCALAPPDATA%\\SolverStudio."""
    import secrets
    d = os.path.join(os.environ.get("LOCALAPPDATA") or os.path.expanduser("~"), "SolverStudio")
    p = os.path.join(d, "results_cache.key")
    for _ in range(2):
        try:
            with open(p, "rb") as fh:
                k = fh.read()
            if len(k) >= 32:
                return k
        except OSError:
            pass
        os.makedirs(d, exist_ok=True)
        tmp = f"{p}.{os.getpid()}.tmp"
        with open(tmp, "wb") as fh:
            fh.write(secrets.token_bytes(32))
        try:
            os.replace(tmp, p)                   # (two programs at once: the last one's key is everyone's)
        except OSError:
            os.remove(tmp)
    raise OSError("the results cache key could not be made")


class _Body:        # adapter so ImpactStudio's MaterialDialog can edit the study's or one body's material
    def __init__(self, st, tag=None, name="Part"):
        self.st, self.name = st, name
        self.tag = tag if tag is not None else 1
        self.own = tag is not None                  # one body of several: it may have its own material

    @property
    def material(self):
        return sm.body_material(self.st, self.tag) if self.own else self.st.material

    @material.setter
    def material(self, v):
        if self.own:
            self.st.body_materials[str(self.tag)] = v
        else:
            self.st.material = v


class _MatStudy:
    """The bodies the material dialog lists: one (the study's material) for a single part, every body of an
    assembly (each may get its own material, as in SOLIDWORKS)."""

    def __init__(self, st, tess=None):
        if tess is not None and len(tess.bodies) > 1:
            self.bodies = [_Body(st, t, n) for t, n in zip(tess.bodies, tess.body_names)]
        else:
            self.bodies = [_Body(st)]


def _complete_material(m):
    """Thermal conductivity and expansion of a material picked in the shared dialog (it does not carry them), looked
    up by name in SolverStudio's library; left as they are for unknown / custom materials."""
    try:
        from ..core import materials as cm
        lib = cm.get(m.get("name", ""))
    except Exception:  # noqa: BLE001
        return m
    for k in ("k_wmk", "alpha", "cp"):
        if not m.get(k):
            v = float(getattr(lib, k, 0) or 0)
            if v > 0:
                m[k] = v
    return m


def fixture_kinds(study_type):
    """The fixture kinds a study type offers: acoustic studies the fluid's boundaries, vibro-acoustics both the
    structure's supports and the fluid's boundaries, the others the structure's supports."""
    if study_type == "vibroacoustic":
        return tuple(k for k in sm.FIXTURES if k != "hinge")
    if study_type == "shell":                       # shells: the edge supports of modules/shells/cad.py
        from ..modules.shells.study import KINDS_FIX
        return KINDS_FIX
    return {"acoustic": ("open",), "acoustic_harm": ("open", "absorbing")}.get(
        study_type, tuple(k for k in sm.FIXTURES if k not in ("open", "absorbing", "radiation", "hinge")))


# ---------------------------------------------------------------------------- panels
class FixturePanel(Panel):
    wants_faces = True

    def __init__(self, ws, index=None):
        super().__init__("Fixture", "fixture", ws)
        fx = ws.study.fixtures[index] if index is not None else sm.Fixture("fixed", [])
        self.index = index
        f = self.group("Type")
        self.kind = QComboBox()
        allowed = fixture_kinds(ws.study.type)
        for k, v in sm.FIXTURES.items():
            if k in allowed:
                self.kind.addItem(icon("fixture"), v, k)
        self.kind.setCurrentIndex(max(self.kind.findData(fx.kind), 0))
        f.addRow(self.kind)
        self.add_faces(fx.faces, "Faces (all other faces are rigid walls)"
                       if ws.study.type in ("acoustic", "acoustic_harm") else "Faces to fix")

    def apply(self):
        if not self.faces.faces:
            raise ValueError("Select at least one face.")
        fx = sm.Fixture(self.kind.currentData(), list(self.faces.faces), self.kind.currentText())
        if self.index is None:
            self.main.study.fixtures.append(fx)
        else:
            self.main.study.fixtures[self.index] = fx


class LoadPanel(Panel):
    wants_faces = True

    def __init__(self, ws, index=None, kind="force"):
        st = ws.study
        # a new gravity load starts at the earth's 9.81 m/s^2 (its value is in m/s^2: 1.0 was a tenth of g - review
        # 2026-12-24)
        ld = st.loads[index] if index is not None else sm.Load(kind, [], {"force": 100.0, "gravity": 9.81}.get(kind,
                                                                                                               1.0))
        super().__init__(_load_panel_title(st), "load", ws)
        self.index = index
        f = self.group("Type")
        self.kind = QComboBox()
        for k, v in _load_types(st).items():
            self.kind.addItem(v, k)
        self.kind.setCurrentIndex(max(self.kind.findData(ld.kind), 0))
        f.addRow(self.kind)
        self.add_faces(ld.faces, "Faces")
        g = self.group("Value")
        self.value = dspin(ld.value, -1e12, 1e12, 4)
        g.addRow("Value", self.value)
        self.value2 = dspin(ld.value2, -1e6, 1e6, 3, "°C")
        self.v2lab = QLabel("Ambient temperature")
        g.addRow(self.v2lab, self.value2)
        self.dir = DirectionPicker(ld.direction)
        self.dlab = QLabel("Direction")
        g.addRow(self.dlab, self.dir)
        self.kind.currentIndexChanged.connect(self._vis)
        self._vis()

    def _vis(self):
        k = self.kind.currentData()
        self.dir.setVisible(k in ("force", "gravity"))
        self.dlab.setVisible(k in ("force", "gravity"))
        self.v2lab.setVisible(k == "convection")
        self.value2.setVisible(k == "convection")
        if self.faces:
            self.faces.setVisible(k != "gravity")

    def apply(self):
        k = self.kind.currentData()
        faces = list(self.faces.faces) if self.faces else []
        if k != "gravity" and not faces:
            raise ValueError("Select at least one face.")
        ld = sm.Load(k, faces, self.value.value(), self.dir.get(), self.kind.currentText(), self.value2.value())
        if self.index is None:
            self.main.study.loads.append(ld)
        else:
            self.main.study.loads[self.index] = ld


class MeshPanel(Panel):
    def __init__(self, ws):
        super().__init__("Mesh", "mesh", ws)
        st = ws.study
        auto = ws.auto_mesh_size()
        size0 = st.mesh_size or auto
        self.mc = MeshControls(self, auto, size0, getattr(st, "mesher", "blended"),
                               getattr(st, "mesh_min", 0.0) or 0.4 * size0, getattr(st, "mesh_circle", 12), min_ratio=0.4)
        f = self.group("Element quality")
        self.quad = QCheckBox("High quality: 10-node tetrahedra (recommended); off = draft, 4-node")
        self.quad.setChecked(st.quadratic)
        f.addRow(self.quad)
        if st.type == "fatigue":                     # (measured: tests/bench_fatigue_ref.py H5)
            self.quad.setChecked(True)
            self.quad.setEnabled(False)
            f.addRow(QLabel("<span style='color:#555'>Always on in a fatigue study: draft elements show the peak stress"
                            "<br>too low, and the life would come out much too long.</span>"))
        g = self.group("Element type")
        self.etype = QComboBox()
        self.etype.addItem("Tetrahedra (any shape, all solvers) - default", "tet")
        self.etype.addItem("Hexahedra / bricks (27-node)", "hex")
        hex_ok = st.type in solvers.HEX_TYPES
        if not hex_ok:
            self.etype.model().item(1).setEnabled(False)
        self.etype.setCurrentIndex(1 if (st.element == "hex" and hex_ok) else 0)
        g.addRow(self.etype)
        hl = QLabel("<span style='color:#555'>Hexahedra: boxes and other six-faced blocks get a structured (mapped) "
                    "brick mesh; any other shape is split into bricks automatically (more distorted). Solved by "
                    "CalculiX (20-node bricks) and FEniCSx (Q2). Available for Static, Frequency and Thermal studies"
                    + ("." if hex_ok else " - not for this study type.") + "</span>")
        hl.setWordWrap(True)
        self.body.addWidget(hl)
        self.ad_ok = st.type in ("static", "fatigue")
        a = self.group("Adaptive refinement")
        self.adapt = QCheckBox("Refine the mesh automatically where the stress error is large")
        self.adapt.setChecked(bool(st.adaptive) and self.ad_ok)
        a.addRow(self.adapt)
        self.ad_target = dspin(st.adapt_target, 0.5, 50, 1, "%", 1)
        self.ad_passes = dspin(st.adapt_passes, 1, 8, 0, "", 1)
        a.addRow("Target estimated error", self.ad_target)
        a.addRow("Most refinements", self.ad_passes)
        al = QLabel("<span style='color:#555'>The study is solved, the stress error of every element is estimated "
                    "(smoothed stress against the element's own, Zienkiewicz-Zhu), the mesh is rebuilt finer where "
                    "it is large, and this repeats until the target is met. The element size above is the starting "
                    "(and largest) size. All solvers then run on the final mesh. A sharp inside corner or the edge "
                    "of a rigid fixture has an infinite exact stress: the target is then never met and the run says "
                    "so. Tetrahedra, Static and Fatigue studies"
                    + ("." if self.ad_ok else " - not for this study type.") + "</span>")
        al.setWordWrap(True)
        self.body.addWidget(al)

        def sync(*_):
            tet = self.etype.currentData() == "tet"
            for w_ in (self.mc.kind, self.mc.min, self.mc.circle):        # bricks: one size, no curvature rule
                w_.setEnabled(tet)
            self.quad.setEnabled(tet and st.type != "contact")
            self.adapt.setEnabled(tet and self.ad_ok)
            on = self.adapt.isEnabled() and self.adapt.isChecked()
            self.ad_target.setEnabled(on)
            self.ad_passes.setEnabled(on)
        self.etype.currentIndexChanged.connect(sync)
        self.adapt.toggled.connect(sync)
        sync()
        if st.type == "contact":
            self.quad.setChecked(False)
            self.quad.setEnabled(False)
            lab = QLabel("<span style='color:#555'>Contact studies use 4-node elements (Kratos' mortar contact needs "
                         "flat element faces). Use a fine mesh near the contact.</span>")
            lab.setWordWrap(True)
            self.body.addWidget(lab)

    def apply(self):
        v = self.mc.values()
        st = self.main.study
        if self.mc.is_default():                     # Automatic: the size follows the geometry
            st.mesh_size, st.mesh_min = 0.0, 0.0
        else:
            st.mesh_size = v["size"]
            st.mesh_min = v["min_size"] if v["mesher"] != "standard" else 0.0
        st.mesher, st.mesh_circle = v["mesher"], int(v["circle"])
        self.main.study.quadratic = self.quad.isChecked() and self.main.study.type != "contact"
        self.main.study.element = self.etype.currentData()
        self.main.study.adaptive = bool(self.adapt.isEnabled() and self.adapt.isChecked())
        self.main.study.adapt_target = self.ad_target.value()
        self.main.study.adapt_passes = int(self.ad_passes.value())


class SolverPanel(Panel):
    def __init__(self, ws):
        super().__init__("Solvers (cross-check)", "settings", ws)
        st = ws.study
        f = self.group(f"Solvers for {sm.STUDY_TYPES[st.type]}")
        self.checks = {}
        avail = solvers.available(st.type)
        listed = [(n, t) for n, (_, t, _) in solvers.ADAPTERS.items()]
        # these are solved as another type (solvers.available): until 2026-12-25 the panel listed no solver for them
        as_ = {"fatigue": "static", "electric": "thermal"}.get(st.type)
        if as_:
            listed = [(n, (st.type,)) for n, t in listed if as_ in t]
        if st.type == "thermal_stress":                # (the solvers that do both stages)
            listed = [(n, (st.type,)) for n in avail]
        if st.type == "vibroacoustic":                 # its own pair (structural/vibroacoustic.py)
            from ..modules.structural import vibroacoustic as _va
            avail = _va.available()
            listed = [(n, ("vibroacoustic",)) for n in _va.SOLVERS]
        if st.type == "composite_damage":              # its own pair (structural/composite_damage.py)
            from ..modules.structural import composite_damage as _cd
            avail = _cd.available()
            listed = [(n, ("composite_damage",)) for n in _cd.SOLVERS]
        if st.type == "manufacturing":                 # its own pair (modules/manufacturing/process.py)
            from ..modules.manufacturing import process as _mp
            avail = _mp.available(st)                  # (springback: FEniCSx + CalculiX)
            listed = [(n, ("manufacturing",)) for n in _mp.solvers_for(st)]
        why = {}
        if st.type == "shell":                         # its own three (modules/shells/run.py; review 2026-12-24: none
            from ..modules.shells import run as _shr, study as _shs      # were listed)
            inst = _shr.available()
            avail = _shs.available(st)                 # installed and able to run this analysis
            listed = [(n, ("shell",)) for n in _shr.ADAPTERS]
            why = {n: ("  (not installed)" if n not in inst else "  (no buckling / self weight in its shell solver)")
                   for n in _shr.ADAPTERS if n not in avail}
        for name, types in listed:
            if st.type not in types:
                continue
            c = QCheckBox(name + ("" if name in avail else why.get(name, "  (not installed)")))
            c.setEnabled(name in avail)
            c.setChecked(name in avail and name not in ws.disabled)
            f.addRow(c)
            self.checks[name] = c
        lab = QLabel("<span style='color:#555'>Every selected solver solves the same mesh independently. "
                     "If their answers differ by more than the tolerance the result is marked "
                     "UNVERIFIED.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        if st.type in ("frequency", "buckling"):
            g = self.group("Modes")
            self.n = dspin(st.n_modes if st.type == "frequency" else st.n_buckling, 1, 50, 0, "", 1)
            g.addRow("Number", self.n)

    def apply(self):
        self.main.disabled = switched_off(self.checks)
        if hasattr(self, "n"):
            if self.main.study.type == "frequency":
                self.main.study.n_modes = int(self.n.value())
            else:
                self.main.study.n_buckling = int(self.n.value())


class NonlinearPanel(Panel):
    def __init__(self, ws):
        super().__init__("Nonlinear settings", "contact", ws)
        st = ws.study
        E = st.material["E"] * 1000.0
        sy, et, H = sm.plastic_params(st, E)
        f = self.group("Material")
        self.plastic = QCheckBox("Elastic-plastic (bilinear, isotropic hardening)")
        self.plastic.setChecked(st.plastic)
        f.addRow(self.plastic)
        self.sy = dspin(st.yield_mpa or sy, 0, 1e5, 2, "MPa", 10)
        self.et = dspin(st.tangent_mpa or et, 0, 1e6, 1, "MPa", 100)
        f.addRow("Yield strength", self.sy)
        f.addRow("Tangent modulus after yield", self.et)
        h = self.group("Rubber-like material (hyperelastic)")
        hd = dict(sm.hyper_defaults(st.material), **(st.hyper or {}))
        self.hmodel = QComboBox()
        self.hmodel.addItem("Off (metal-like: elastic / elastic-plastic)", "")
        for k, v in sm.HYPER_MODELS.items():
            self.hmodel.addItem(v, k)
        self.hmodel.setCurrentIndex(max(self.hmodel.findData(st.hyper.get("model", "") if st.hyper else ""), 0))
        h.addRow("Model", self.hmodel)
        self.c10 = dspin(hd["C10"], 0, 1e6, 5, "MPa", 0.1)
        self.c01 = dspin(hd.get("C01", 0.0), 0, 1e6, 5, "MPa", 0.1)
        self.d1 = dspin(hd["D1"], 1e-9, 1e3, 7, "1/MPa", 0.01)
        h.addRow("C10", self.c10)
        h.addRow("C01 (Mooney-Rivlin)", self.c01)
        h.addRow("D1 (compressibility)", self.d1)
        self.hinfo = QLabel("")
        self.hinfo.setWordWrap(True)
        h.addRow(self.hinfo)
        for wdg in (self.c10, self.c01, self.d1):
            wdg.valueChanged.connect(self._hyper_info)
        self.hmodel.currentIndexChanged.connect(self._hyper_info)
        g = self.group("Geometry")
        self.nlgeom = QCheckBox("Large deflection / rotation")
        self.nlgeom.setChecked(st.nlgeom)
        g.addRow(self.nlgeom)
        self.inc = dspin(st.increments, 1, 1000, 0, "", 5)
        g.addRow("Load increments", self.inc)
        lab = QLabel("<span style='color:#555'>Defaults come from the material (yield, and a straight line to the "
                     "true tensile strength at the uniform elongation). Solvers used: plasticity - CalculiX, "
                     "FEniCSx; large deflection - CalculiX, Kratos, FEniCSx; plasticity together with large "
                     "deflection - CalculiX, FEniCSx (finite-strain plasticity: the yield strength and tangent "
                     "modulus are read as true stress against logarithmic plastic strain; stresses shown are true "
                     "stresses, plastic strains logarithmic); rubber-like - CalculiX, FEniCSx, strain "
                     "energy C10 (I1 - 3) + C01 (I2 - 3) + (J - 1)² / D1 on the volume-preserving invariants, "
                     "large deflection always on, forces keep their direction and size (dead loads).</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        self._hyper_info()

    def _hyper_info(self, *_):
        on = bool(self.hmodel.currentData())
        mr = self.hmodel.currentData() == "mooney_rivlin"
        self.c10.setEnabled(on)
        self.d1.setEnabled(on)
        self.c01.setEnabled(on and mr)
        for wdg in (self.plastic, self.sy, self.et, self.nlgeom):
            wdg.setEnabled(not on)
        if not on:
            self.hinfo.setText("")
            return
        mu = 2 * (self.c10.value() + (self.c01.value() if mr else 0.0))
        K = 2 / max(self.d1.value(), 1e-30)
        if mu <= 0:
            self.hinfo.setText("<span style='color:#b00'>C10 + C01 must be positive.</span>")
            return
        nu = (3 * K - 2 * mu) / (2 * (3 * K + mu))
        E = 9 * K * mu / (3 * K + mu)
        warn = ("" if K / mu <= 500 else " <span style='color:#b26a00'>Nearly incompressible (bulk / shear above 500): "
                "tetrahedra become too stiff - use a larger D1 unless the part is confined.</span>")
        self.hinfo.setText(f"<span style='color:#555'>Small-strain equivalent: shear modulus {mu:.4g} MPa, bulk modulus "
                           f"{K:.4g} MPa, Young's modulus {E:.4g} MPa, Poisson ratio {nu:.4f}.</span>{warn}")

    def apply(self):
        st = self.main.study
        model = self.hmodel.currentData()
        if model:
            mr = model == "mooney_rivlin"
            if self.c10.value() + (self.c01.value() if mr else 0.0) <= 0 or self.d1.value() <= 0:
                raise ValueError("Rubber-like material: C10 + C01 and D1 must be positive.")
            st.hyper = {"model": model, "C10": self.c10.value(), "C01": self.c01.value() if mr else 0.0,
                        "D1": self.d1.value()}
            st.plastic, st.nlgeom = False, True
            st.increments = int(self.inc.value())
            return
        if self.plastic.isChecked() and self.et.value() >= st.material["E"] * 1000.0:     # checked before storing
            raise ValueError("The tangent modulus must be below Young's modulus.")
        st.hyper = {}
        st.plastic, st.nlgeom = self.plastic.isChecked(), self.nlgeom.isChecked()
        st.yield_mpa, st.tangent_mpa, st.increments = self.sy.value(), self.et.value(), int(self.inc.value())


class FatiguePanel(Panel):
    def __init__(self, ws):
        super().__init__("Fatigue (S-N)", "graph", ws)
        from ..modules.structural import fatigue
        self._fat = fatigue
        st = ws.study

        def grey(text=""):
            lab = QLabel(f"<span style='color:#555'>{text}</span>" if text else "")
            lab.setWordWrap(True)
            return lab

        def choice(items, value):
            box = QComboBox()
            for k, v in items:
                box.addItem(v, k)
            box.setCurrentIndex(max(box.findData(value), 0))
            return box
        f = self.group("Loading")
        self.R = dspin(st.load_ratio, -1e3, 1.0, 3, "", 0.5)
        f.addRow("Load ratio R = smallest / largest", self.R)
        f.addRow(grey("-1: the load pulls and pushes equally hard. 0: it goes on and off. -3: it turns round and gets "
                      "three times as large. All loads of the study rise and fall together."))
        self.n = dspin(st.cycles, 1, 1e12, 0, "", 1e5)
        f.addRow("Design life (cycles or blocks)", self.n)
        self.method = choice(fatigue.METHODS.items(), st.fat_method)
        f.addRow("Mean-stress correction", self.method)
        self.minfo = grey()
        f.addRow(self.minfo)
        self.method.currentIndexChanged.connect(self._method)
        self._method()
        h = self.group("Load history (optional)")
        self.hist = QPlainTextEdit()
        self.hist.setPlaceholderText("Load history of one repeating block, as multiples of the applied load, "
                                     "e.g.  1  -0.5  0.8  0.2  0.6  -1\nEmpty = constant amplitude with R.")
        self.hist.setPlainText(" ".join(f"{v:.10g}" for v in st.fat_history))
        self.hist.setFixedHeight(80)
        h.addRow(self.hist)
        bl = QPushButton("Load from a text / CSV file...")
        bl.clicked.connect(self._load_history)
        h.addRow(bl)
        self.hinfo = grey()
        h.addRow(self.hinfo)
        self.dsum = dspin(st.fat_dsum, 0.05, 1.0, 2, "", 0.1)
        self.dsum.setToolTip("Miner's rule says 1. Under mixed loads parts broke at 0.3 (steel) to 0.5 (aluminium) on "
                             "average.")
        h.addRow("Damage at failure (Miner's rule: 1)", self.dsum)
        # the S-N line: an estimate, or the user's own points. Points are kept with the material they were entered for
        # (until 2026-12-25 a change of material kept the line of the old one, and the estimate was stored as points)
        mat, own, fam = st.material or {}, fatigue.own_points(st), fatigue.family(st.material)
        self.metal = fatigue.is_metal(mat)
        here = bool(own) and own.get("material") == mat.get("name") and \
            abs(float(own.get("uts") or 0) - float(mat.get("uts_mpa") or 0)) < 0.5
        g = self.group("S-N line (stress amplitude against cycles)")
        self.src = choice([("est", "Estimate from the tensile strength"), ("own", "My own measured points")],
                          "own" if here or not self.metal else "est")
        self.src.model().item(0).setEnabled(self.metal)
        g.addRow("Where from", self.src)
        known = fam if fam in fatigue.ESTIMATES else ""
        self.known = known
        self.fam = choice(([] if known else [("", "Choose the kind of metal...")]) +
                          [(k, v[0].capitalize()) for k, v in fatigue.ESTIMATES.items()],
                          (st.sn_custom or {}).get("family") if (st.sn_custom or {}).get("material") == mat.get("name")
                          else known)
        if self.fam.currentIndex() == 0 and known:
            self.fam.setCurrentIndex(self.fam.findData((st.sn_custom or {}).get("family") or known))
        g.addRow("Kind of metal", self.fam)
        self.surf = choice([(k, v[0]) for k, v in fatigue.SURFACES.items()], st.fat_surface)
        g.addRow("Surface (steel)", self.surf)
        c = own or {"N1": 1e3, "S1": 0.0, "N2": 1e6, "S2": 0.0, "endurance": False}
        self._own = [float(c.get(k, d)) for k, d in (("N1", 1e3), ("S1", 0.0), ("N2", 1e6), ("S2", 0.0))]
        self.N1, self.S1 = dspin(1e3, 1, 1e12, 0, "cycles", 1e3), dspin(0.0, 0, 1e5, 1, "MPa", 10)
        self.N2, self.S2 = dspin(1e6, 1, 1e12, 0, "cycles", 1e5), dspin(0.0, 0, 1e5, 1, "MPa", 10)
        self.endu = QCheckBox("Endurance limit: no damage below point 2")
        self.endu.setChecked(bool(c.get("endurance")))
        self.small = choice(fatigue.SMALL.items(), st.fat_small)
        g.addRow("Point 1: cycles", self.N1)
        g.addRow("Point 1: stress amplitude", self.S1)
        g.addRow("Point 2: cycles", self.N2)
        g.addRow("Point 2: stress amplitude", self.S2)
        g.addRow(self.endu)
        g.addRow("Smaller cycles beside larger ones", self.small)
        self.sinfo = grey()
        g.addRow(self.sinfo)
        self.old = "" if here or not own else (
            f"Your last points were entered for {own['material']}. " if own.get("material") else
            "The points of this study come from an older version. ")
        self.body.addWidget(grey("Stress = von Mises stress under the loads as entered, times the load at each moment. "
                                 "A spot that is squeezed is pulled when the load turns round: both are worked out and "
                                 "the shorter life counts. A load history is rainflow-counted (ASTM E1049) and its "
                                 "damage added up (Miner's rule); the life is then in blocks."))
        for sig in (self.src.currentIndexChanged, self.fam.currentIndexChanged, self.surf.currentIndexChanged,
                    self.endu.toggled):
            sig.connect(self._line)
        self.hist.textChanged.connect(self._hist_info)
        self._was_own = False
        self._hist_info()

    def _method(self, *_):
        text = self._fat.METHOD_NOTES.get(self.method.currentData(), "")
        self.minfo.setText(f"<span style='color:#b00'>{text}</span>" if text else "")

    def _sn(self):
        """What the panel's S-N group stands for, as the study stores it."""
        m = self.main.study.material or {}
        tag = {"material": m.get("name", ""), "uts": float(m.get("uts_mpa") or 0.0)}
        if self.src.currentData() == "own":
            return dict(N1=self.N1.value(), S1=self.S1.value(), N2=self.N2.value(), S2=self.S2.value(),
                        endurance=self.endu.isChecked(), **tag)
        fam = self.fam.currentData()
        return {} if fam == self.known else dict(family=fam, **tag)

    def _line(self, *_):
        own, st = self.src.currentData() == "own", self.main.study
        if own != self._was_own and not own:
            self._own = [w.value() for w in (self.N1, self.S1, self.N2, self.S2)]       # (back when it is chosen again)
        vals, text, bad = self._own, "", ""
        if own:
            text = (self.old + "Enter the line that nearly all test bars outlived, not their average: half of all "
                    "parts break before the average.")
            if not self.metal:
                text = f"{(st.material or {}).get('name', 'This material')} is not a metal: no estimate. " + text
        else:
            try:
                c = self._fat.default_curve(st.material or {}, self.surf.currentData(), self.fam.currentData() or None)
                vals = [c["N1"], c["S1"], c["N2"], c["S2"]]
                text = (self.old + "Nearly all measured laboratory bars lasted longer than this line. It keeps "
                        "falling beyond point 2: an estimate promises no unlimited life. Welds, rust, heat and "
                        "casting flaws are not in it.")
            except ValueError as e:
                vals, bad = [1e3, 0.0, 1e6, 0.0], str(e)
        if not own or not self._was_own:
            for w, v in zip((self.N1, self.S1, self.N2, self.S2), vals):
                w.setValue(v)
        self._was_own = own
        for w in (self.N1, self.S1, self.N2, self.S2, self.endu):
            w.setEnabled(own)
        self.fam.setEnabled(not own)
        self.surf.setEnabled(not own and (self.fam.currentData() or "") in self._fat.STEELS)
        self.small.setEnabled(own and self.endu.isChecked() and bool(self.hist.toPlainText().strip()))
        self.sinfo.setText(f"<span style='color:{'#b00' if bad else '#555'}'>{bad or text}</span>")

    def _load_history(self):
        p, _ = QFileDialog.getOpenFileName(self, "Load history", os.path.expanduser("~"),
                                           "Text / CSV (*.txt *.csv *.dat);;All files (*)")
        if not p:
            return
        try:
            with open(p, "r", encoding="utf-8-sig", errors="replace") as fh:
                vals, note = self._fat.read_history(fh.read())
        except (OSError, ValueError) as e:
            QMessageBox.warning(self, "SolverStudio", f"Could not read the load history:\n{e}")
            return
        self.hist.setPlainText(" ".join(f"{v:.10g}" for v in vals))
        if note:
            self.hinfo.setText(self.hinfo.text() + f"<span style='color:#555'> From the file: {note}.</span>")

    def _hist_info(self):
        txt = self.hist.toPlainText().strip()
        self.R.setEnabled(not txt)
        self.dsum.setEnabled(bool(txt))
        self._line()
        if not txt:
            self.hinfo.setText("")
            return
        try:
            vals = self._fat.parse_history(txt)
            cyc = self._fat.block_cycles(history=vals)
        except ValueError as e:
            self.hinfo.setText(f"<span style='color:#b00'>{e}</span>")
            return
        n, top = sum(c[2] for c in cyc), max(abs(v) for v in vals)
        self.hinfo.setText(f"<span style='color:#555'>{len(vals)} points, {n:g} cycles per block, largest range "
                           f"{max(c[0] for c in cyc):g} x the applied load.</span>" +
                           (f"<span style='color:#b00'> The numbers multiply the applied load: here by up to {top:g}. "
                            "If they are newtons, divide them by the load of the study.</span>" if top > 10 else ""))

    def apply(self):
        import copy
        st = self.main.study
        new = dict(fat_history=self._fat.parse_history(self.hist.toPlainText()), fat_method=self.method.currentData(),
                   load_ratio=self.R.value(), cycles=self.n.value(), sn_custom=self._sn(), fat_dsum=self.dsum.value(),
                   fat_surface=self.surf.currentData(), fat_small=self.small.currentData())
        trial = copy.copy(st)
        trial.__dict__.update(new)
        bad = self._fat.line_issue(trial)                # checked before storing
        if bad:
            raise ValueError(bad)
        st.__dict__.update(new)


class AcousticPanel(Panel):
    def __init__(self, ws):
        super().__init__("Fluid (acoustics)", "velocity", ws)
        st = ws.study
        f = self.group("Fluid in the volume")
        self.c = dspin(st.sound_speed, 1, 1e5, 2, "m/s", 1)
        self.rho = dspin(st.fluid_density, 1e-4, 1e5, 4, "kg/m³", 0.1)
        f.addRow("Speed of sound", self.c)
        f.addRow("Density", self.rho)
        self.harm = st.type == "acoustic_harm"
        if self.harm:
            g = self.group("Frequency sweep")
            self.f0 = dspin(st.f_start, 0.01, 1e7, 2, "Hz", 10)
            self.f1 = dspin(st.f_end, 0.01, 1e7, 2, "Hz", 10)
            self.n = dspin(st.n_freq, 1, 400, 0, "", 1)
            g.addRow("Start", self.f0)
            g.addRow("End", self.f1)
            g.addRow("Number of frequencies", self.n)
            h = self.group("Probe point (microphone), mm")
            self.pr = [dspin(x, -1e6, 1e6, 3, "mm", 1) for x in st.probe]
            for lab_, w in zip("XYZ", self.pr):
                h.addRow(lab_, w)
        else:
            g = self.group("Modes")
            self.n = dspin(st.n_modes, 1, 100, 0, "", 1)
            g.addRow("Number of modes", self.n)
        lab = QLabel("<span style='color:#555'>The solid is the air (or liquid) volume. Faces are rigid walls unless "
                     "marked open (p = 0) or anechoic (absorbs normally incident waves). "
                     "Air at 20 °C: 343 m/s, 1.204 kg/m³; water: 1481 m/s, 998 kg/m³. Keep the mesh size below "
                     "1/6 of the shortest wavelength (c / f).</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def apply(self):
        st = self.main.study
        if self.harm and self.f1.value() < self.f0.value():          # checked before storing
            raise ValueError("The end frequency must not be below the start frequency.")
        st.sound_speed, st.fluid_density = self.c.value(), self.rho.value()
        if self.harm:
            st.f_start, st.f_end, st.n_freq = self.f0.value(), self.f1.value(), int(self.n.value())
            st.probe = [w.value() for w in self.pr]
        else:
            st.n_modes = int(self.n.value())


class CavityPanel(Panel):
    def __init__(self, ws):
        super().__init__("RF cavity", "settings", ws)
        st = ws.study
        f = self.group("Filling material")
        self.er = dspin(st.eps_r, 1.0, 1e4, 4, "", 0.1)
        self.mr = dspin(st.mu_r, 1.0, 1e5, 4, "", 0.1)
        f.addRow("Relative permittivity", self.er)
        f.addRow("Relative permeability", self.mr)
        g = self.group("Modes")
        self.n = dspin(st.n_modes, 1, 50, 0, "", 1)
        g.addRow("Number of modes", self.n)
        lab = QLabel("<span style='color:#555'>The solid is the inside of the cavity; every face is a perfect "
                     "conductor (lossless). Results: resonant frequencies and the electric-field pattern.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def apply(self):
        st = self.main.study
        st.eps_r, st.mu_r, st.n_modes = self.er.value(), self.mr.value(), int(self.n.value())


class CompositePanel(Panel):
    def __init__(self, ws):
        super().__init__("Composite (orthotropic) material", "material", ws)
        from ..modules.structural import ortho
        st = ws.study
        o = dict(st.ortho) if st.ortho else dict(ortho.PRESETS["CFRP UD (T300/epoxy-like)"], dir1=[0, 0, 1], dir2=[1, 0, 0])
        self.on = QCheckBox("Part is orthotropic (composite / wood)")
        self.on.setChecked(bool(st.ortho))
        self.body.addWidget(self.on)
        f = self.group("Preset")
        self.preset = QComboBox()
        self.preset.addItem("(keep values below)")
        for k in ortho.PRESETS:
            self.preset.addItem(k)
        f.addRow(self.preset)
        self.src = QLabel("")
        self.src.setWordWrap(True)
        f.addRow(self.src)
        g = self.group("Engineering constants (1 = along the fibres, 2 = across them in the plane, 3 = through the thickness)")
        self.w = {}
        for k, lab, unit, dec in (("E1", "E1", "GPa", 4), ("E2", "E2", "GPa", 4), ("E3", "E3", "GPa", 4),
                                  ("nu12", "ν12", "", 4), ("nu13", "ν13", "", 4), ("nu23", "ν23", "", 4),
                                  ("G12", "G12", "GPa", 4), ("G13", "G13", "GPa", 4), ("G23", "G23", "GPa", 4),
                                  ("density", "Density (0 = the study material's)", "kg/m³", 1)):
            self.w[k] = dspin(float(o.get(k, 0) or 0), 0, 1e5, dec, unit, 10 if k == "density" else 0.1)
            self.w[k].valueChanged.connect(self._source)
            g.addRow(lab, self.w[k])
        self._source()
        d = self.group("Orientation (global axes)")
        self.d1 = [dspin(x, -1e3, 1e3, 4) for x in o["dir1"]]
        self.d2 = [dspin(x, -1e3, 1e3, 4) for x in o["dir2"]]
        for lab, ws_ in (("Fibre direction (1)", self.d1), ("In-plane direction (2)", self.d2)):
            row = QHBoxLayout()
            for x in ws_:
                row.addWidget(x)
            w = QWidget()
            w.setLayout(row)
            d.addRow(lab, w)
        n_ = len(ws.tess.bodies) if ws.tess is not None else 1
        if n_ > 1:
            lab = QLabel(f"All {n_} parts get this material and this fibre direction. Parts with fibres in other directions "
                         "need a study of their own.")
            lab.setWordWrap(True)
            d.addRow(lab)
        ly = self.group("Layup (optional): plies stacked along axis 3 = 1 × 2")
        self.layup = QPlainTextEdit()
        self.layup.setPlaceholderText("one ply per line, first ply at the low side of axis 3:\n"
                                      "thickness in mm, then the fibre angle in degrees\n0.25  0\n0.25  45\n0.25  -45\n0.25  90")
        self.layup.setFixedHeight(110)
        self.layup.setPlainText("\n".join(f"{t:g}  {a:g}" for t, a in (o.get("layup") or [])))
        ly.addRow(self.layup)
        self.lkind = QComboBox()
        self.lkind.addItem("Flat: stacked along axis 3, angles about axis 3 from direction 1", "flat")
        self.lkind.addItem("Wound on a cylinder: stacked radially, angles from the cylinder axis", "cylinder")
        self.lkind.addItem("Laid on a sphere (dome): stacked radially from the centre, angles from the meridian",
                           "sphere")
        self.lkind.addItem("Laid on an ellipsoidal dome: stacked along the normal of its inner surface", "ellipsoid")
        self.lkind.addItem("Laid on a torispherical dome (crown + knuckle): stacked along the inner surface's normal",
                           "torisphere")
        self.lkind.setCurrentIndex({"cylinder": 1, "sphere": 2, "ellipsoid": 3, "torisphere": 4}.get(
            o.get("layup_kind"), 0))
        ly.addRow(self.lkind)
        dm_ = o.get("dome") or {}
        self.dome_w = {k: dspin(float(dm_.get(k, 0) or 0), 0, 1e6, 4, "mm", 1) for k in ("a", "b", "R", "r")}
        for k, lab_ in (("a", "Dome base radius a (inner surface)"), ("b", "Ellipsoidal dome height b (inner)"),
                        ("R", "Torispherical crown radius R (inner)"), ("r", "Torispherical knuckle radius r (inner)")):
            ly.addRow(lab_, self.dome_w[k])
            self.dome_w[k].valueChanged.connect(self._layup_info)
        self.ax_p = [dspin(x, -1e6, 1e6, 4, "mm") for x in o.get("axis_point", [0.0, 0.0, 0.0])]
        self.ax_d = [dspin(x, -1e3, 1e3, 4) for x in o.get("axis_dir", [0.0, 0.0, 1.0])]
        for lab_, ws_ in (("Cylinder axis point / sphere centre / dome base centre", self.ax_p),
                          ("Cylinder axis / sphere or dome pole direction", self.ax_d)):
            row = QHBoxLayout()
            for x in ws_:
                row.addWidget(x)
            w = QWidget()
            w.setLayout(row)
            ly.addRow(lab_, w)
        for x in self.ax_p + self.ax_d:
            x.valueChanged.connect(self._layup_info)
        self.lkind.currentIndexChanged.connect(self._layup_info)
        self.layup_info = QLabel("")
        self.layup_info.setWordWrap(True)
        ly.addRow(self.layup_info)
        self.layup.textChanged.connect(self._layup_info)
        for x in self.d1 + self.d2:
            x.valueChanged.connect(self._layup_info)
        self._layup_info()
        from ..modules.structural import composite_failure as cf
        s = self.group("Strengths for the first-failure check (optional)")
        self.crit = QComboBox()
        for k, v in cf.CRITERIA.items():
            self.crit.addItem(v, k)
        self.crit.setCurrentIndex(max(self.crit.findData(o.get("criterion", "tsai_wu")), 0))
        s.addRow("Criterion", self.crit)
        self.sw = {}
        damage = st.type == "composite_damage"        # (it has a plane stress state per ply: no strengths through it)
        for k, lab in (("Xt", "Fibre direction, tension Xt"), ("Xc", "Fibre direction, compression Xc"),
                       ("Yt", "Across the fibre, tension Yt"), ("Yc", "Across the fibre, compression Yc"),
                       ("S12", "Shear along the fibre S12"), ("Zt", "Through the thickness, tension Zt (0 = Yt)"),
                       ("Zc", "Through the thickness, compression Zc (0 = Yc)"), ("S13", "Shear between plies S13 (0 = S12)"),
                       ("S23", f"Shear across the fibres S23 (0 = {'Yc / 2' if damage else 'automatic'})")):
            self.sw[k] = dspin(float(o.get(k, 0) or 0), 0, 1e6, 2, "MPa", 10)
            self.sw[k].valueChanged.connect(self._used)
            if not (damage and k in ("Zt", "Zc", "S13")):
                s.addRow(lab, self.sw[k])
        self.crit.currentIndexChanged.connect(self._used)
        for k in ("E2", "E3"):
            self.w[k].valueChanged.connect(self._used)
        self.used = QLabel("")
        self.used.setWordWrap(True)
        s.addRow(self.used)
        self._used()
        lab = QLabel("<span style='color:#555'>Without a layup the whole part has one fibre direction. With a layup every "
                     "ply has its own: its angle turns the fibres about axis 3, from direction 1 towards direction 2. The "
                     "plies must fill the part's thickness and are taken as perfectly glued: plies that come apart "
                     "(delamination) are not checked.<br>With the strengths entered, a static study tells at how many times "
                     "its loads the part first fails. No strengths are built in: enter your supplier's or measured values, "
                     "or leave them at 0 to skip the check.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        self.preset.currentTextChanged.connect(self._preset)

    def _source(self, *_):
        """Where the constants come from: shown as long as they are a preset's."""
        import html as _html
        from ..modules.structural import ortho
        v = {k: x.value() for k, x in self.w.items()}
        if len(v) < 10:
            return                                               # (the fields are still being made)
        hit = next((n for n, p in ortho.PRESETS.items() if all(abs(v[k] - x) < 1e-6 for k, x in p.items())), None)
        txt = (f"Typical values for a first estimate, not your supplier's. {ortho.PRESET_SOURCE[hit]}" if hit else
               "Your own values: take them from your supplier's data sheet or from tests.")
        self.src.setText(f"<span style='color:#555'>{_html.escape(txt)}</span>")

    def _used(self, *_):
        """What the strength check makes of the fields left at 0, or what it still needs."""
        import html as _html
        from ..modules.structural import composite_failure as cf
        o = {k: x.value() for k, x in list(self.sw.items()) + [(k, self.w[k]) for k in ("E2", "E3")]}
        o["criterion"] = self.crit.currentData()
        missing = [k for k in cf.KEYS if not o[k] > 0]
        if missing and any(x.value() > 0 for x in self.sw.values()):
            self.used.setText(f"<span style='color:#c62828'>Still needed for the check: {', '.join(missing)}.</span>")
        elif self.main.study.type == "composite_damage" or missing:
            self.used.setText("")
        elif cf.issues(o):
            self.used.setText(f"<span style='color:#c62828'>{_html.escape(cf.issues(o)[0])}</span>")
        else:
            f = cf.strengths(o)
            auto = [f"{k} {f[k]:.4g}" for k in cf.MORE_KEYS if not o[k] > 0]
            self.used.setText("<span style='color:#1e7d32'>" + (f"Left at 0, so the check uses {', '.join(auto)} MPa (a "
                              "unidirectional ply's values)." if auto else "All strengths are entered.") + "</span>")

    def _preset(self, name):
        from ..modules.structural import ortho
        if name in ortho.PRESETS:
            for k, v in ortho.PRESETS[name].items():
                self.w[k].setValue(v)

    def _read_layup(self):
        """[[thickness mm, angle deg], ...] from the text box (raises ValueError with the offending line)."""
        rows = []
        for n, line in enumerate(self.layup.toPlainText().splitlines(), 1):
            parts = line.replace(",", " ").replace(";", " ").replace("/", " ").split()
            if not parts:
                continue
            try:
                t, a = (float(parts[0]), float(parts[1])) if len(parts) == 2 else (None, None)
            except ValueError:
                t = None
            if t is None or t <= 0:
                raise ValueError(f"Layup, line {n} ('{line.strip()}'): give a positive thickness in mm and an angle "
                                 "in degrees, e.g. 0.25 45")
            rows.append([t, a])
        return rows

    def _dome(self):
        k = self.lkind.currentData()
        if k == "ellipsoid":
            return {"a": self.dome_w["a"].value(), "b": self.dome_w["b"].value()}
        if k == "torisphere":
            return {"a": self.dome_w["a"].value(), "R": self.dome_w["R"].value(), "r": self.dome_w["r"].value()}
        return None

    def _layup_dict(self, rows):
        o = {"dir1": [x.value() for x in self.d1], "dir2": [x.value() for x in self.d2], "layup": rows}
        if self.lkind.currentData() in ("cylinder", "sphere", "ellipsoid", "torisphere"):
            o.update(layup_kind=self.lkind.currentData(), axis_point=[x.value() for x in self.ax_p],
                     axis_dir=[x.value() for x in self.ax_d])
            if self._dome():
                o["dome"] = self._dome()
        return o

    def _layup_info(self, *_):
        from ..modules.structural import ortho, laminate
        if not hasattr(self, "layup_info"):
            return
        cyl = self.lkind.currentData() in ("cylinder", "sphere", "ellipsoid", "torisphere")
        for x in self.ax_p + self.ax_d:
            x.setEnabled(cyl)
        for k, w_ in self.dome_w.items():
            w_.setEnabled(self.lkind.currentData() == "ellipsoid" and k in ("a", "b")
                          or self.lkind.currentData() == "torisphere" and k in ("a", "R", "r"))
        try:
            rows = self._read_layup()
            if not rows:
                self.layup_info.setText("<span style='color:#555'>No layup: one fibre direction for the whole part.</span>")
                return
            o = self._layup_dict(rows)
            tess = self.main.tess
            if cyl:
                _p, n = laminate.cyl_axis(o)
                txt = (f"{laminate.describe(o)}; {'pole' if laminate.is_sphere(o) or laminate.is_dome(o) else 'axis'} "
                       "direction "
                       f"({n[0]:.3g}, {n[1]:.3g}, {n[2]:.3g})")
                if any(a % 90 for _t, a in rows):
                    txt += "; a positive angle winds like a normal (right-hand) screw"
                if tess is not None:
                    _n, b = laminate.stack(o, tess.nodes)
                    txt += (f"; the wall is {b[-1] - b[0]:.4g} mm thick" if laminate.is_dome(o) else
                            f"; the wall runs from radius {b[0]:.4g} to {b[-1]:.4g} mm")
            else:
                n = ortho.axes(o)[2]
                txt = f"{laminate.describe(o)}; stacked along ({n[0]:.3g}, {n[1]:.3g}, {n[2]:.3g})"
                if tess is not None:
                    z = tess.nodes @ n
                    txt += f"; the part is {z.max() - z.min():.4g} mm thick in that direction"
                    laminate.stack(o, tess.nodes)
            self.layup_info.setText(f"<span style='color:#1e7d32'>{txt}</span>")
        except ValueError as e:
            self.layup_info.setText(f"<span style='color:#c62828'>{e}</span>")

    def apply(self):
        from ..modules.structural import ortho, laminate
        st = self.main.study
        if not self.on.isChecked():
            st.ortho = {}
            return
        o = {k: w.value() for k, w in self.w.items()}
        bad = [k for k in ("E1", "E2", "E3", "G12", "G13", "G23") if not o[k] > 0]
        if bad:          # (a zero modulus divided by zero - found 2026-12-14 by gui_abuse_all, composite_damage)
            raise ValueError("Composite: the moduli must be positive (" + ", ".join(bad) + ").")
        o["dir1"] = [x.value() for x in self.d1]
        o["dir2"] = [x.value() for x in self.d2]
        ortho.local_C(o)
        ortho.axes(o)
        rows = self._read_layup()
        if rows:
            o["layup"] = rows
            if self.lkind.currentData() in ("cylinder", "sphere", "ellipsoid", "torisphere"):
                o.update(layup_kind=self.lkind.currentData(), axis_point=[x.value() for x in self.ax_p],
                         axis_dir=[x.value() for x in self.ax_d])
                if self._dome():
                    o["dome"] = self._dome()
                    laminate.dome_profile(o, 11)          # plain message for impossible dimensions
                laminate.cyl_axis(o)
            if self.main.tess is not None:
                laminate.stack(o, self.main.tess.nodes)       # the plies must fill the part
        sv = {k: w.value() for k, w in self.sw.items()}
        given = [k for k in sv if sv[k] > 0]     # (2026-12-25: S23 or Zt alone was dropped without a word)
        if given and not all(sv[k] > 0 for k in ("Xt", "Xc", "Yt", "Yc", "S12")):
            raise ValueError("Strengths: enter all of Xt, Xc, Yt, Yc and S12 (or leave all at 0 to skip the "
                             "first-failure check).")
        if given:
            o.update(sv, criterion=self.crit.currentData())
        st.ortho = o


class ContactPanel(Panel):
    """One contact pair: two face sets (A = slave, B = master) picked in the viewer, and the friction."""
    wants_faces = True

    def __init__(self, ws, index=None):
        super().__init__("Contact between parts", "contact", ws)
        st = ws.study
        self.index = index
        pr = st.contact_pairs[index] if index is not None else {"slave": [], "master": []}
        self.sets = {"slave": list(pr["slave"]), "master": list(pr["master"])}
        self.active = "slave"
        g = self.group("Pick faces for")
        self.which = QComboBox()
        self.which.addItem("Set A - faces of the first part (finer mesh / softer part)", "slave")
        self.which.addItem("Set B - faces of the second part", "master")
        g.addRow(self.which)
        self.add_faces(self.sets["slave"], "Faces of the selected set")
        self.count = QLabel("")
        self.body.addWidget(self.count)
        f = self.group("Friction (applies to all contacts of the study)")
        self.mu = dspin(st.friction, 0.0, 5.0, 3, "", 0.05)
        self.mu.setSpecialValueText("Frictionless")
        f.addRow("Coefficient", self.mu)
        lab = QLabel("<span style='color:#555'>The two sets may touch or have a gap; they can separate and slide. "
                     "Solvers: CalculiX (penalty, surface to surface) and Kratos (mortar, Lagrange multipliers). "
                     "Every part must be held against rigid-body motion by fixtures (contact alone does not hold a "
                     "frictionless part sideways).</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        self.which.currentIndexChanged.connect(self._switch)
        self.faces.changed.connect(self._count)
        self._count()

    def _count(self, *_):
        self.sets[self.active] = list(self.faces.faces)
        self.count.setText(f"Set A: {len(self.sets['slave'])} faces, Set B: {len(self.sets['master'])} faces")

    def _switch(self, *_):
        self.sets[self.active] = list(self.faces.faces)
        self.active = self.which.currentData()
        self.faces.set_faces(self.sets[self.active])
        self.main.viewer.set_selection(self.sets[self.active])
        self._count()

    def apply(self):
        self.sets[self.active] = list(self.faces.faces)
        a, b = self.sets["slave"], self.sets["master"]
        if not a or not b:
            raise ValueError("Pick at least one face for Set A and one for Set B.")
        if set(a) & set(b):
            raise ValueError("A face cannot be in both sets.")
        t = self.main.tess
        if {t.body_of_face(f) for f in a} & {t.body_of_face(f) for f in b}:
            raise ValueError("Set A and Set B must be on different parts.")
        st = self.main.study
        st.friction = self.mu.value()
        pr = {"slave": a, "master": b}
        if self.index is None:
            st.contact_pairs.append(pr)
        else:
            st.contact_pairs[self.index] = pr

    def delete(self):
        if self.index is not None:
            del self.main.study.contact_pairs[self.index]


def _point_tri_dist(p, T):
    """Distance from point p (3,) to the triangle T (3, 3)."""
    a, b, c = (np.asarray(x, float) for x in T)
    ab, ac, ap = b - a, c - a, np.asarray(p, float) - a
    n = np.cross(ab, ac)
    nn = float(n @ n)
    if nn <= 0:
        return float(np.linalg.norm(ap))
    # projection onto the plane, barycentric test; else the nearest edge
    q = p - (ap @ n) / nn * n
    v0, v1, v2 = ab, ac, q - a
    d00, d01, d11, d20, d21 = v0 @ v0, v0 @ v1, v1 @ v1, v2 @ v0, v2 @ v1
    den = d00 * d11 - d01 * d01
    v = (d11 * d20 - d01 * d21) / den
    w = (d00 * d21 - d01 * d20) / den
    if v >= 0 and w >= 0 and v + w <= 1:
        return float(np.linalg.norm(p - q))

    def seg(x, y):
        t = np.clip(((p - x) @ (y - x)) / max(float((y - x) @ (y - x)), 1e-300), 0.0, 1.0)
        return float(np.linalg.norm(p - (x + t * (y - x))))
    return min(seg(a, b), seg(b, c), seg(c, a))


def _full_crack_text(ws, frs) -> str:
    """Results of a full-model crack (it may turn): K at every tip per solver, kink angles, growth path, cycles."""
    import math as _m
    from ..modules.structural.mixed import MPA_SQRT_M
    c = ws.study.crack
    fulls = [(n, f["full"]) for n, f in frs if f.get("full")]
    if not fulls:
        return "<b>Crack (full model):</b> not evaluated."
    rows, agree = "", []
    n_tips = len(fulls[0][1]["steps"][0]["K"])
    for i in range(n_tips):
        ks = []
        for n, g in fulls:
            k = g["steps"][0]["K"][i]
            ks.append((k["KI"], k["KII"]))
            rows += (f"<tr><td>{n}</td><td>tip {i + 1}</td><td align='right'>{k['KI'] * MPA_SQRT_M:.4g}</td>"
                     f"<td align='right'>{k['KII'] * MPA_SQRT_M:+.4g}</td><td align='right'>{k['KIII'] * MPA_SQRT_M:+.3g}</td>"
                     f"<td align='right'>{_m.degrees(k['theta']):+.1f}&deg;</td>"
                     f"<td align='right'>{k['KI_jump'] * MPA_SQRT_M:.4g} / {k['KII_jump'] * MPA_SQRT_M:+.4g}</td>"
                     f"<td align='right'>{k['ring_spread'] * 100:.2f} %</td></tr>")
        if len(ks) >= 2:
            ks = np.array(ks)
            ref = max(float(np.abs(ks).max()), 1e-30)
            agree.append(float(np.ptp(ks, axis=0).max()) / ref)
    worst = max(agree) if agree else None
    if worst is None:
        verdict = "<span style='color:#b26a00'><b>One solver only - not cross-checked.</b></span>"
    elif worst <= 0.02:
        verdict = (f"<span style='color:#1e7d32'><b>VERIFIED: the {len(fulls)} solvers agree on K_I and K_II within "
                   f"{worst * 100:.2f} %.</b></span>")
    else:
        verdict = (f"<span style='color:#c62828'><b>UNVERIFIED: the solvers differ by {worst * 100:.1f} % on K - do "
                   "not use these values.</b></span>")
    out = (f"<b>Crack (full model, {c['kind']} crack, {c['length']:g} mm)</b> - stress intensity factors from the "
           "interaction integral (K from the crack-face jump as a check), kink angle by the maximum tangential "
           f"stress, {'plane strain' if c.get('state', 'plane_strain') == 'plane_strain' else 'plane stress'}. "
           f"{verdict}<table cellspacing='6'><tr><th>Solver</th><th>Tip</th><th>K_I (MPa&radic;m)</th><th>K_II</th>"
           "<th>K_III</th><th>kink</th><th>K_I / K_II from the jump</th><th>inner / outer ring</th></tr>"
           f"{rows}</table>")
    if any(k["closing"] for _n, g in fulls for k in g["steps"][0]["K"]):
        out += ("<br><span style='color:#c62828'><b>A tip has K_I below zero: the crack faces close there - the "
                "model has no contact between them, so the result is not valid.</b></span>")
    g0 = fulls[0][1]
    if len(g0["steps"]) > 1:
        head = "".join(f"<th>{n}: length (mm)</th><th>K_eq (MPa&radic;m)</th><th>kink</th>"
                       + ("<th>cycles</th>" if g["cycles"] else "") for n, g in fulls)
        body = ""
        for j in range(max(len(g["steps"]) for _n, g in fulls)):
            body += f"<tr><td align='right'>{j}</td>"
            for _n, g in fulls:
                if j < len(g["steps"]):
                    s = g["steps"][j]
                    lead = g.get("lead", 0)
                    k = s["K"][lead]
                    body += (f"<td align='right'>{s['lengths'][lead]:.4g}</td><td align='right'>{k['Keq'] * MPA_SQRT_M:.4g}</td>"
                             f"<td align='right'>{_m.degrees(k['theta']):+.1f}&deg;</td>"
                             + ((f"<td align='right'>{g['cycles'][j]:,.0f}</td>" if j < len(g["cycles"]) else
                                 "<td align='right'>stopped</td>") if g["cycles"] else ""))
                else:
                    body += "<td></td><td></td><td></td>" + ("<td></td>" if g["cycles"] else "")
            body += "</tr>"
        tips = "; ".join(f"{n}: " + ", ".join(f"tip {i + 1} at ({', '.join(f'{x:.3g}' for x in p[-1])})"
                                              for i, p in enumerate(g["paths"])) for n, g in fulls)
        spread = ""
        if len(fulls) >= 2:
            P = [np.array([p[-1] for p in g["paths"]], float) for _n, g in fulls]
            if all(len(p) == len(P[0]) for p in P):
                d = max(float(np.linalg.norm(p - P[0], axis=1).max()) for p in P[1:])
                spread = f" The solvers' crack tips end within {d:.3g} mm of each other."
        why = {"closing": " Stopped: a tip closes (K_I below zero).",
               "toughness": " Stopped: K_eq reached the fracture toughness."}.get(g0.get("reason"), "")
        out += (f"<br><b>Crack growth</b> (leading tip; every step: new mesh, solve, kink, advance):"
                f"<table cellspacing='6'><tr><th>step</th>{head}</tr>{body}</table>End of the path - {tips}.{spread}{why}")
    return out


def crack_text(ws) -> str:
    """Crack results of the finished run as rich text (Results panel and report)."""
    frs = [(r.solver.split(" ")[0], r.fracture) for r in (ws.results or []) if getattr(r, "fracture", None)]
    if frs and frs[0][1].get("full"):
        return _full_crack_text(ws, frs)
    if not frs:
        return "<b>Crack:</b> not evaluated. " + str(getattr(ws, "log_note", "") or "")
    f0 = frs[0][1]
    state = "plane strain" if f0["state"] == "plane_strain" else "plane stress"
    rows = "".join(
        f"<tr><td>{n}</td><td align='right'>{f['J_mean']:.5g}</td><td align='right'>{f['K_mean']:.4g}</td>"
        f"<td align='right'>{f['K'].min():.4g} .. {f['K'].max():.4g}</td><td align='right'>{f['K_opening']:.4g}</td>"
        f"<td align='right'>{f['path_spread'] * 100:.2f} %</td></tr>" for n, f in frs)
    warn = ""
    worst = max(f["path_spread"] for _n, f in frs)
    if worst > 0.03 or min(f["n_ring"] for _n, f in frs) < 30:
        warn = ("<br><span style='color:#c62828'><b>The two integration rings differ by "
                f"{worst * 100:.1f} % - the mesh at the crack front is too coarse for a reliable value: use a smaller "
                "element size, or a larger J-integral radius.</b></span>")
    return (f"<b>Crack</b> - front {f0['front_length']:.4g} mm, depth about {f0['depth']:.4g} mm, J-integral radius "
            f"{f0['r_out']:.3g} mm, K from J for {state}; mode I."
            "<table cellspacing='6'><tr><th>Solver</th><th>J mean (N/mm)</th><th>K_I mean (MPa&radic;m)</th>"
            "<th>K_I along the front</th><th>K_I from crack opening</th><th>inner / outer ring</th></tr>"
            f"{rows}</table>{warn}" + _embedded_text(ws, frs) + _growth_text(frs))


def _embedded_text(ws, frs) -> str:
    """A crack given by its size: what it is, and its K along the front against Irwin's exact solution."""
    from ..modules.structural import fracture
    c = ws.study.crack or {}
    if not fracture.is_embedded(c):
        return ""
    C, _e1, _e2, _n, cc, aa = fracture.embedded_axes(c)
    pen = abs(cc - aa) <= 1e-12 * cc
    what = (f"penny-shaped crack, radius {cc:g} mm" if pen else
            f"elliptical crack, semi-axes {cc:g} x {aa:g} mm (a/c = {aa / cc:.3g})")
    out = (f"<br><b>Crack given by its size</b>: {what}, centre ({', '.join(f'{x:.4g}' for x in C)}) mm; "
           f"{'the whole crack' if frs[0][1]['closed'] else 'the part of it in the model'} - K_I at "
           f"{len(np.atleast_1d(frs[0][1]['K']))} stations along the front.")
    f0 = frs[0][1]
    if f0.get("K_exact") is not None:
        diffs = []
        for n, f in frs:
            Kx = np.asarray(f["K_exact"], float)
            diffs.append(f"{n} {float(np.max(np.abs(np.asarray(f['K'], float) - Kx) / Kx)) * 100:.2f} %")
        Kx0 = np.asarray(f0["K_exact"], float)
        out += (f" Irwin's exact solution for this crack in an infinite body at the nominal stress {f0['sigma_nom']:.4g} "
                f"MPa (applied normal load / area of the crack plane): K_I {Kx0.min():.4g} .. {Kx0.max():.4g} "
                f"MPa&radic;m; largest difference along the front: {', '.join(diffs)}. (A reference: the computed "
                "values equal it only for a crack small against the part under uniform tension.)")
    else:
        out += " No exact curve: the loads are not plain forces / pressures giving a nominal tension across the crack."
    return out


def _growth_text(frs) -> str:
    """Crack-growth table (one row per crack length, one K / cycles column pair per solver)."""
    gs = [(n, f["growth"]) for n, f in frs if f.get("growth")]
    if not gs:
        return ""
    g0 = gs[0][1]
    s = g0["settings"]
    has_n = g0["cycles"] is not None
    head = "".join(f"<th>K_I {n}</th>" + (f"<th>cycles {n}</th>" if has_n else "") for n, _g in gs)
    body = ""
    for i, d in enumerate(g0["depth"]):
        body += f"<tr><td align='right'>{d:.4g}</td>" + "".join(
            f"<td align='right'>{g['K'][i]:.4g}</td>" + (f"<td align='right'>{g['cycles'][i]:,.0f}</td>" if has_n else "")
            for _n, g in gs) + "</tr>"
    end = ""
    if g0["reason"] == "toughness":
        end = (f"<br><b>K_I reaches the fracture toughness {s['Kc']:g} MPa&radic;m at a crack depth of "
               f"{g0['end_depth']:.4g} mm" + (f" after {g0['cycles'][-1]:,.0f} cycles" if has_n else "") + ".</b>")
    elif has_n:
        end = (f"<br><b>{g0['cycles'][-1]:,.0f} cycles to grow the crack from {g0['depth'][0]:.4g} to "
               f"{g0['depth'][-1]:.4g} mm</b> (not a life to failure: growth was computed up to this length only).")
    law = (f"Paris law C = {s['C']:g}, m = {s['m']:g}, R = {s['R']:g}" if has_n else "no Paris constants given")
    return (f"<br><b>Crack growth</b> - {s['steps']} steps of {s['da']:g} mm; {law}."
            f"<table cellspacing='6'><tr><th>crack depth (mm)</th>{head}</tr>{body}</table>{end}")


class CrackPanel(Panel):
    """Fracture mechanics: a crack in a symmetry plane (crack face + ligament picked, or a penny / elliptical crack
    given by its size), J-integral and K_I; or a full-model crack that may turn."""
    wants_faces = True

    def __init__(self, ws):
        super().__init__("Crack (fracture mechanics)", "contact", ws)
        c = ws.study.crack or {}
        self.sets = {"faces": list(c.get("faces", [])), "ligament": list(c.get("ligament", [])),
                     "plane": list(c.get("plane", []))}
        self.active = "plane" if c.get("model") == "embedded" else "faces"
        mg = self.group("Crack model")
        self.cmodel = QComboBox()
        self.cmodel.addItem("Half model - crack in a symmetry plane (mode I, grows straight)", "half")
        self.cmodel.addItem("Full model - the crack may turn (mixed mode, through the thickness)", "full")
        self.cmodel.addItem("Half model - penny-shaped or elliptical crack given by its size (no crack face needed "
                            "in the CAD)", "embedded")
        self.cmodel.setCurrentIndex(max(self.cmodel.findData(c.get("model") or "half"), 0))
        mg.addRow(self.cmodel)
        self._full_box = self._build_full(c)
        self._emb_box = self._build_embedded(c)
        g = self.group("Pick faces for")
        self._half_widgets = [g.parentWidget()]
        self.which = QComboBox()
        self.which.addItem("Crack face - the free crack surface", "faces")
        self.which.addItem("Ligament - unbroken material in the crack plane", "ligament")
        g.addRow(self.which)
        self.add_faces(self.sets[self.active], "Faces of the selected set")
        self.count = QLabel("")
        self.count.setWordWrap(True)
        self.body.addWidget(self.count)
        self._shared = [self.faces, self.count]           # half model and embedded crack
        f = self.group("Evaluation")
        self._eval_form = f
        self.radius = dspin(float(c.get("radius", 0) or 0), 0.0, 1e4, 4, "mm", 0.1)
        self.radius.setSpecialValueText("Automatic (0.3 x crack depth)")
        f.addRow("J-integral radius", self.radius)
        self.state = QComboBox()
        self.state.addItem("Plane strain (thick part, inside)", "plane_strain")
        self.state.addItem("Plane stress (thin sheet)", "plane_stress")
        self.state.setCurrentIndex(max(self.state.findData(c.get("state", "plane_strain")), 0))
        f.addRow("K from J", self.state)
        gr = c.get("growth") or {}
        gg = self.group("Fatigue crack growth (optional)")
        self.g_steps = dspin(float(gr.get("steps", 0) or 0), 0, 40, 0, "", 1)
        self.g_steps.setSpecialValueText("Off")
        self.g_da = dspin(float(gr.get("da", 1.0) or 1.0), 0.0, 1e4, 4, "mm", 0.5)
        self.g_C = QLineEdit(f"{float(gr.get('C', 0) or 0):g}")
        self.g_m = dspin(float(gr.get("m", 0) or 0), 0.0, 20.0, 3, "", 0.1)
        self.g_R = dspin(float(gr.get("R", 0) or 0), -10.0, 0.99, 3, "", 0.1)
        self.g_Kc = dspin(float(gr.get("Kc", 0) or 0), 0.0, 1e5, 3, "MPa√m", 5)
        self.g_Kc.setSpecialValueText("Not given")
        gg.addRow("Growth steps", self.g_steps)
        gg.addRow("Growth per step", self.g_da)
        gg.addRow("Paris C  [mm/cycle per (MPa√m)^m]", self.g_C)
        gg.addRow("Paris exponent m", self.g_m)
        gg.addRow("Load ratio R = min / max load", self.g_R)
        gg.addRow("Fracture toughness K_c", self.g_Kc)
        gl = QLabel("<span style='color:#555'>The crack is moved forward step by step in its own plane (new mesh and "
                    "solve at every step, on every solver) and K_I is computed at each length. With C and m the "
                    "cycles follow from the Paris law da/dN = C ΔK^m, ΔK = (1 − R) K_I at the study's loads (ΔK = "
                    "K_I for R &lt; 0); with K_c growth ends where K_I reaches it. Leave C and m at 0 for K_I "
                    "against crack length only. No C, m or K_c is built in - they are material test data. A straight "
                    "front moves parallel to itself; a curved front (penny, corner, surface crack) is followed point "
                    "by point - the point with the largest K advances by the step, the others by step × (ΔK / "
                    "ΔK_max)^m, so the shape can change. The crack stays in its plane; no threshold, no "
                    "retardation.</span>")
        gl.setWordWrap(True)
        self.body.addWidget(gl)
        gl_full = QLabel("<span style='color:#555'>Full model: at every step the crack turns by the maximum "
                         "tangential stress angle (Erdogan &amp; Sih) computed from K_I and K_II at each tip, and "
                         "grows by the step length (the tip with the largest equivalent K; the others by step × "
                         "(K_eq / K_eq,max)^m). New mesh and solve at every step, on every solver; cycles from the "
                         "Paris law with the equivalent K of the leading tip. The front stays straight through the "
                         "thickness (no twisting); the crack faces do not touch (a closing tip stops the run).</span>")
        gl_full.setWordWrap(True)
        self.body.addWidget(gl_full)
        self._shared.append(gl)
        self._full_widgets = [self._full_box, gl_full]
        lab = QLabel("<span style='color:#555'>Model the half of the part on one side of the crack plane. In that "
                     "plane the CAD needs two faces: the crack face (left free) and the ligament (give it a "
                     "Roller/Slider fixture - the symmetry condition). Their common edge is the crack front; the "
                     "mesh is refined along it automatically. A static study then reports the J-integral and the "
                     "mode-I stress intensity factor K_I along the front, from every solver, plus an independent "
                     "K_I from the crack opening. Mode I only (geometry and loads symmetric about the crack plane), "
                     "isotropic linear elastic, no crack-face pressure, no crack growth. Compare K_I with the "
                     "material's fracture toughness yourself - none is built in.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        self._half_widgets.append(lab)
        lab_e = QLabel("<span style='color:#555'>Model the part on one side of the crack plane - and, where the "
                       "crack's centre lies on them, the other symmetry planes too (a quarter of a penny in an eighth "
                       "of a block). Pick the model's face(s) in the crack plane and give them a Roller/Slider fixture "
                       "(the symmetry condition): the mesher cuts them along the ellipse - inside it they become the "
                       "free crack face, outside it the Roller holds them. A centre on an edge of those faces gives a "
                       "half or a quarter crack, a centre inside them the whole crack. The front is drawn in red. "
                       "Results: K_I along the front from every solver, plotted against the angle round the ellipse "
                       "(from its major axis), with Irwin's exact solution for the same crack in an infinite body "
                       "under the nominal stress (applied normal load / area of the crack plane) - equal to the "
                       "computed curve only for a crack small against the part under uniform tension. Mode I only; "
                       "no fracture toughness is built in.</span>")
        lab_e.setWordWrap(True)
        self.body.addWidget(lab_e)
        self._emb_widgets = [self._emb_box, lab_e]
        self.which.currentIndexChanged.connect(self._switch)
        self.faces.changed.connect(self._count)
        self.cmodel.currentIndexChanged.connect(self._model_switch)
        self._count()
        self._model_switch()

    def _build_embedded(self, c):
        """Inputs of a penny-shaped / elliptical crack given by its size (the crack-plane faces are picked below)."""
        e = c if c.get("model") == "embedded" else {}
        f = self.group("Crack given by its size (in a symmetry plane)")
        self._emb_form = f
        self.e_shape = QComboBox()
        self.e_shape.addItem("Penny-shaped (circular)", "penny")
        self.e_shape.addItem("Elliptical", "ellipse")
        self.e_shape.setCurrentIndex(1 if e.get("shape") == "ellipse" else 0)
        f.addRow("Shape", self.e_shape)
        self.e_center = [dspin(float(v), -1e6, 1e6, 4, "mm", 1.0) for v in (e.get("center") or [0.0, 0.0, 0.0])]
        self.e_dir = [dspin(float(v), -1e6, 1e6, 4, "", 0.1) for v in (e.get("dir") or [1.0, 0.0, 0.0])]
        rows = []
        for lab_, w3 in (("Centre x, y, z (on the crack plane)", self.e_center),
                         ("Direction of the first semi-axis", self.e_dir)):
            row = QWidget()
            hl = QHBoxLayout(row)
            hl.setContentsMargins(0, 0, 0, 0)
            for w in w3:
                hl.addWidget(w)
            f.addRow(lab_, row)
            rows.append(row)
        self._e_dir_row = rows[1]
        self.e_c = dspin(float(e.get("c", 5.0) or 5.0), 0.0, 1e6, 4, "mm", 0.5)
        self.e_a = dspin(float(e.get("a", 2.5) or 2.5), 0.0, 1e6, 4, "mm", 0.5)
        f.addRow("Radius", self.e_c)
        f.addRow("Semi-axis across it", self.e_a)
        self.e_shape.currentIndexChanged.connect(self._shape_switch)
        for w in self.e_center + self.e_dir + [self.e_c, self.e_a]:
            w.valueChanged.connect(self._count)
        self._shape_switch()
        return f.parentWidget()

    def _shape_switch(self, *_):
        pen = self.e_shape.currentData() == "penny"
        lab = self._emb_form.labelForField(self.e_c)
        if lab is not None:
            lab.setText("Radius" if pen else "Semi-axis along that direction")
        if hasattr(self._emb_form, "setRowVisible"):
            self._emb_form.setRowVisible(self.e_a, not pen)
            self._emb_form.setRowVisible(self._e_dir_row, not pen)
        else:
            self.e_a.setVisible(not pen)
            self._e_dir_row.setVisible(not pen)
        if hasattr(self, "count"):
            self._count()

    def _embedded_inputs(self):
        """The study's crack dict from the embedded-crack inputs (not yet checked against the geometry)."""
        pen = self.e_shape.currentData() == "penny"
        c_ = self.e_c.value()
        return {"model": "embedded", "shape": "penny" if pen else "ellipse",
                "plane": [int(f) for f in self.sets["plane"]], "center": [w.value() for w in self.e_center],
                "dir": [w.value() for w in self.e_dir], "c": c_, "a": c_ if pen else self.e_a.value(),
                "radius": self.radius.value(), "state": self.state.currentData()}

    def _build_full(self, c):
        """Inputs of a full-model crack (it may turn): kind, start point, direction, length, thickness axis."""
        f = self.group("Crack in the full part (it may turn)")
        self.f_kind = QComboBox()
        self.f_kind.addItem("Edge crack - from a point on the part's surface", "edge")
        self.f_kind.addItem("Centre crack - inside the part, two tips", "centre")
        self.f_kind.setCurrentIndex(1 if c.get("kind") == "centre" else 0)
        f.addRow("Kind", self.f_kind)
        s = c.get("start") or [0.0, 0.0, 0.0]
        d = c.get("dir") or [1.0, 0.0, 0.0]
        self.f_start = [dspin(float(v), -1e6, 1e6, 4, "mm", 1.0) for v in s]
        self.f_dir = [dspin(float(v), -1e6, 1e6, 4, "", 0.1) for v in d]
        for lab_, w3 in (("Start point (mouth / centre) x, y, z", self.f_start), ("Direction in the part", self.f_dir)):
            row = QWidget()
            hl = QHBoxLayout(row)
            hl.setContentsMargins(0, 0, 0, 0)
            for w in w3:
                hl.addWidget(w)
            f.addRow(lab_, row)
        self.f_len = dspin(float(c.get("length", 10.0) or 10.0), 0.0, 1e6, 4, "mm", 1.0)
        f.addRow("Length (edge: depth a; centre: total 2a)", self.f_len)
        self.f_axis = QComboBox()
        for nm, v in (("x", [1, 0, 0]), ("y", [0, 1, 0]), ("z", [0, 0, 1])):
            self.f_axis.addItem(f"Along {nm} - the crack runs through the whole part in this direction", v)
        ax = c.get("axis") or [0, 0, 1]
        self.f_axis.setCurrentIndex(int(np.argmax(np.abs(ax))))
        f.addRow("Through-thickness axis", self.f_axis)
        self.f_htip = dspin(float(c.get("h_tip", 0) or 0), 0.0, 1e4, 4, "mm", 0.1)
        self.f_htip.setSpecialValueText("Automatic (crack length / 20)")
        f.addRow("Element size at the tips", self.f_htip)
        return f.parentWidget()

    def _model_switch(self, *_):
        mode = self.cmodel.currentData()
        full, emb = mode == "full", mode == "embedded"
        # the face list holds the crack / ligament sets (half model) or the crack-plane faces (embedded crack)
        self.sets[self.active] = list(self.faces.faces)
        self.active = "plane" if emb else self.which.currentData()
        self.faces.set_faces(self.sets[self.active])
        self.main.viewer.set_selection(self.sets[self.active])
        for w in self._half_widgets:
            w.setVisible(mode == "half")
        for w in self._shared:
            w.setVisible(not full)
        for w in self._emb_widgets:
            w.setVisible(emb)
        for w in self._full_widgets:
            w.setVisible(full)
        if hasattr(self._eval_form, "setRowVisible"):
            self._eval_form.setRowVisible(self.radius, not full)
        self._count()

    def _count(self, *_):
        from ..modules.structural import fracture
        self.sets[self.active] = list(self.faces.faces)
        if self.cmodel.currentData() == "embedded":
            self._count_embedded()
            return
        self.main.viewer.show_preview_line(None)
        txt = f"Crack face: {len(self.sets['faces'])} faces, ligament: {len(self.sets['ligament'])} faces"
        col = "#555"
        if self.sets["faces"] and self.sets["ligament"] and self.main.tess is not None:
            try:
                g = fracture.geometry(self.main.tess, self.sets)
                txt += (f". Crack front {g['length']:.4g} mm long ({'closed loop' if g['closed'] else 'open line'}), "
                        f"crack depth about {g['depth']:.4g} mm")
                col = "#1e7d32"
            except ValueError as e:
                txt, col = str(e), "#c62828"
        self.count.setText(f"<span style='color:{col}'>{txt}</span>")

    def _count_embedded(self):
        """Read-out of the embedded crack's inputs (front, crack face, depth) and its front drawn in the 3-D view."""
        from ..modules.structural import fracture
        pts, closed = None, False
        txt, col = (f"Crack plane: {len(self.sets['plane'])} face(s) - pick the model's face(s) in the crack plane "
                    "(the symmetry plane the crack lies in)."), "#555"
        if self.sets["plane"] and self.main.tess is not None:
            try:
                fr = fracture.embedded_front(self.main.tess, self._embedded_inputs(), area_grid=80)
                span = 360.0 * len(fr["pts"]) / fracture.N_ELLIPSE
                part = ("the whole crack (closed front)" if fr["closed"] else
                        "a quarter of the crack" if abs(span - 90) < 2 else "half of the crack" if abs(span - 180) < 2
                        else f"{span:.0f} deg of the crack's edge")
                txt = (f"Crack plane: {len(self.sets['plane'])} face(s). In the model: {part}; front "
                       f"{fr['length']:.4g} mm long, crack face about {fr['area']:.4g} mm², depth about "
                       f"{fr['depth']:.3g} mm")
                col, pts, closed = "#1e7d32", fr["pts"], fr["closed"]
            except ValueError as e:
                txt, col = str(e), "#c62828"
        self.count.setText(f"<span style='color:{col}'>{txt}</span>")
        self.main.viewer.show_preview_line(pts, closed)

    def _switch(self, *_):
        if self.cmodel.currentData() != "half":
            return
        self.sets[self.active] = list(self.faces.faces)
        self.active = self.which.currentData()
        self.faces.set_faces(self.sets[self.active])
        self.main.viewer.set_selection(self.sets[self.active])
        self._count()

    def _growth_from_inputs(self):
        if int(self.g_steps.value()) <= 0:
            return None
        try:
            cc = float(self.g_C.text().strip().replace(",", ".") or 0)
        except ValueError:
            raise ValueError("Paris C: enter a number, e.g. 1e-8 (or 0 for K against crack length only).") from None
        if cc < 0 or not np.isfinite(cc):
            raise ValueError("Paris C must be zero or positive.")
        return {"steps": int(self.g_steps.value()), "da": self.g_da.value(), "C": cc,
                "m": self.g_m.value(), "R": self.g_R.value(), "Kc": self.g_Kc.value()}

    def _apply_full(self):
        from ..modules.structural import fracture, crack_path
        st = self.main.study
        start = np.array([w.value() for w in self.f_start])
        d = np.array([w.value() for w in self.f_dir])
        ax = np.asarray(self.f_axis.currentData(), float)
        length = self.f_len.value()
        if length <= 0:
            raise ValueError("Crack length: enter a length above 0.")
        d_in = d - (d @ ax) * ax
        if np.linalg.norm(d_in) < 1e-9 * max(np.linalg.norm(d), 1e-300):
            raise ValueError("Crack direction: it must not be along the through-thickness axis (the crack runs "
                             "through the thickness and grows across it).")
        c = {"model": "full", "kind": self.f_kind.currentData(), "start": [float(x) for x in start],
             "dir": [float(x) for x in d_in / np.linalg.norm(d_in)], "length": float(length),
             "axis": [float(x) for x in ax], "h_tip": self.f_htip.value(), "state": self.state.currentData()}
        tess = self.main.tess
        if tess is not None:
            lo, hi = tess.nodes.min(0), tess.nodes.max(0)
            ends = [p for path in crack_path.initial_paths(c["kind"], start, d_in, length, ax) for p in path[1:]]
            span = hi - lo
            for p in ends:
                if np.any(np.asarray(p) < lo - 1e-6 * span.max()) or np.any(np.asarray(p) > hi + 1e-6 * span.max()):
                    raise ValueError("The crack tip lies outside the part - check the start point, direction and "
                                     "length.")
            if c["kind"] == "edge":
                # the mouth must lie ON the surface: distance of the start point to the nearest surface triangles
                tri, P = tess.tris, tess.nodes
                near = np.argsort(np.linalg.norm(P[tri].mean(1) - start, axis=1))[:50]
                best = min(_point_tri_dist(start, P[tri[i]]) for i in near)
                if best > 1e-3 * span.max() + 1e-6:
                    raise ValueError(f"Edge crack: the start point is {best:.4g} mm from the part's surface - put "
                                     "it on the surface (the crack mouth).")
        gr = self._growth_from_inputs()
        if gr:
            c["growth"] = gr
            fracture.growth_settings({"growth": gr})          # the same checks of the numbers as the half model
        st.crack = c

    def _apply_embedded(self):
        from ..modules.structural import fracture
        self.sets["plane"] = list(self.faces.faces)
        c = self._embedded_inputs()
        if not c["plane"]:
            raise ValueError("Pick the face(s) of the model in the crack plane (the symmetry plane the crack lies in).")
        if c["c"] <= 0 or c["a"] <= 0:
            raise ValueError("Give the crack's size: radius / semi-axes above 0 mm.")
        c = fracture.prepare(self.main.tess, c)          # raises when the crack cannot be made there
        fr = fracture.embedded_front(self.main.tess, c)
        if c["radius"] and c["radius"] > 0.9 * fr["depth"]:
            raise ValueError(f"The J-integral radius is too large for a crack about {fr['depth']:.3g} mm deep: use at "
                             f"most {0.9 * fr['depth']:.3g} mm, or 0 for automatic.")
        gr = self._growth_from_inputs()
        if gr:
            c["growth"] = gr
            fracture.growth_settings(c)                      # raises on an inconsistent set of numbers
            ahead = fracture.embedded_ahead(self.main.tess, c, fr)
            rr = c["radius"] or 0.3 * fr["depth"]
            if gr["steps"] * gr["da"] > ahead - 1.5 * rr:
                raise ValueError(f"Crack growth: only {ahead:.4g} mm of ligament is ahead of the front and "
                                 f"{1.5 * rr:.3g} mm of it is needed for the J-integral - grow by at most "
                                 f"{max(ahead - 1.5 * rr, 0):.3g} mm in total.")
        self.main.study.crack = c

    def apply(self):
        from ..modules.structural import fracture
        if self.cmodel.currentData() == "full":
            self._apply_full()
            return
        if self.cmodel.currentData() == "embedded":
            self._apply_embedded()
            return
        self.sets[self.active] = list(self.faces.faces)
        a, b = self.sets["faces"], self.sets["ligament"]
        st = self.main.study
        if not a and not b:
            st.crack = {}
            return
        if not a or not b:
            raise ValueError("Pick at least one crack face and one ligament face (or clear both to remove the crack).")
        if set(a) & set(b):
            raise ValueError("A face cannot be both crack face and ligament.")
        c = {"faces": [int(x) for x in a], "ligament": [int(x) for x in b], "radius": self.radius.value(),
             "state": self.state.currentData()}
        g = fracture.geometry(self.main.tess, c)              # raises when there is no single front
        if c["radius"] and c["radius"] > 0.9 * g["depth"]:
            raise ValueError(f"The J-integral radius is too large for a crack about {g['depth']:.3g} mm deep: use at "
                             f"most {0.9 * g['depth']:.3g} mm, or 0 for automatic.")
        if int(self.g_steps.value()) > 0:
            try:
                cc = float(self.g_C.text().strip().replace(",", ".") or 0)
            except ValueError:
                raise ValueError("Paris C: enter a number, e.g. 1e-8 (or 0 for K against crack length only).") from None
            if cc < 0 or not np.isfinite(cc):
                raise ValueError("Paris C must be zero or positive.")
            c["growth"] = {"steps": int(self.g_steps.value()), "da": self.g_da.value(), "C": cc,
                           "m": self.g_m.value(), "R": self.g_R.value(), "Kc": self.g_Kc.value()}
            fracture.growth_settings(c)                       # raises on an inconsistent set of numbers
            ahead = fracture.ahead_of_front(self.main.tess, c)
            rr = c["radius"] or fracture.default_radius(g)
            if c["growth"]["steps"] * c["growth"]["da"] > ahead - 1.5 * rr:
                raise ValueError(f"Crack growth: only {ahead:.4g} mm of ligament is ahead of the front and "
                                 f"{1.5 * rr:.3g} mm of it is needed for the J-integral - grow by at most "
                                 f"{max(ahead - 1.5 * rr, 0):.3g} mm in total.")
        st.crack = c

    def delete(self):
        self.main.study.crack = {}


class ExpansionPanel(Panel):
    """Thermal properties of a coupled thermal -> stress study."""

    def __init__(self, ws):
        super().__init__("Thermal properties", "settings", ws)
        st = ws.study
        f = self.group("Material")
        self.k = dspin(st.conductivity, 1e-6, 1e5, 4, "W/m·K", 1.0)
        self.a = dspin(st.alpha * 1e6, 0.0, 1e4, 4, "x 1e-6 /K", 0.5)
        self.sig = dspin(st.sigma, 1e-12, 1e12, 6, "S/m", 1e6)
        f.addRow("Thermal conductivity", self.k)
        f.addRow("Thermal expansion", self.a)
        f.addRow("Electrical conductivity (Joule heating)", self.sig)
        g = self.group("Temperatures")
        self.tref = dspin(st.t_ref, -273.15, 1e5, 2, "°C", 5)
        self.tuni = dspin(st.t_uniform, -273.15, 1e5, 2, "°C", 5)
        g.addRow("Stress-free (reference) temperature", self.tref)
        g.addRow("Uniform part temperature", self.tuni)
        m = st.material
        bits = []
        if float(m.get("k_wmk", 0) or 0) > 0:
            bits.append(f"conductivity {float(m['k_wmk']):g} W/m·K")
        if float(m.get("alpha", 0) or 0) > 0:
            bits.append(f"expansion {float(m['alpha']) * 1e6:g} x 1e-6 /K")
        note = ("The selected material lists " + " and ".join(bits) + "." if bits else
                "The selected material lists no thermal data - enter the values.")
        lab = QLabel(f"<span style='color:#555'>{note} If the study has thermal loads (temperatures, heat power, "
                     "convection) the temperature field is solved first and used for the expansion; without thermal "
                     "loads the whole part is at the uniform temperature. Stage 1 (thermal) and stage 2 (stress) "
                     "run on the same solver, for every solver, and the final results are compared.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        # ---- temperature dependence and the two-way coupled solve (close-out C4, structural/multiphysics.py)
        cp = dict(st.coupling or {})
        td = self.group("Temperature dependence (optional)")
        self.t0 = dspin(float(cp.get("t0", 20.0)), -273.15, 1e4, 2, "°C", 5)
        self.rb = QLineEdit(f"{float(cp.get('rho_beta', 0.0)):g}")
        self.rb.setToolTip("Resistivity rho(T) = (1 / sigma) x (1 + beta (T - T0)); copper 0.00393 /K at 20 °C (NBS "
                           "Handbook 100). 0 = constant.")
        self.kb = QLineEdit(f"{float(cp.get('k_beta', 0.0)):g}")
        self.kb.setToolTip("Thermal conductivity k(T) = k x (1 + gamma (T - T0)). 0 = constant.")
        td.addRow("Conductivities given at T0", self.t0)
        td.addRow("Resistivity coefficient beta (1/K)", self.rb)
        td.addRow("Thermal conductivity coefficient gamma (1/K)", self.kb)
        self.etab = QPlainTextEdit()
        self.etab.setPlaceholderText("optional: one row per temperature, °C and E in GPa, e.g.\n20  200\n600  150")
        self.etab.setFixedHeight(64)
        self.etab.setPlainText("\n".join(f"{a:g}  {b:g}" for a, b in (cp.get("E_table") or [])))
        self.atab = QPlainTextEdit()
        self.atab.setPlaceholderText("optional: °C and the instantaneous expansion coefficient in 1e-6 /K, e.g.\n"
                                     "20  12\n600  15")
        self.atab.setFixedHeight(64)
        self.atab.setPlainText("\n".join(f"{a:g}  {b * 1e6:g}" for a, b in (cp.get("alpha_table") or [])))
        td.addRow("Young's modulus E(T)", self.etab)
        td.addRow("Expansion alpha(T)", self.atab)
        tw = self.group("Two-way coupling")
        self.two = QCheckBox("Solve current, heat and stress together until they stop changing")
        self.two.setChecked(multiphysics.is_twoway(st) if st.type == "thermal_stress" else False)
        self._two_touched = "on" in cp
        self.two.clicked.connect(lambda *_a: setattr(self, "_two_touched", True))
        for w_ in (self.rb, self.kb):
            w_.textChanged.connect(self._auto_two)
        for w_ in (self.etab, self.atab):
            w_.textChanged.connect(self._auto_two)
        tw.addRow(self.two)
        d = multiphysics.DEFAULTS
        self.iters = dspin(float(cp.get("iterations", d["iterations"])), 1, 2000, 0, "", 10)
        self.tol = QLineEdit(f"{float(cp.get('tol', d['tol'])):g}")
        self.relax = dspin(float(cp.get("relax", d["relax"])), 0.05, 1.0, 2, "", 0.05)
        self.deform = QCheckBox("Deformed shape fed back to the current and heat (steady)")
        self.deform.setChecked(bool(cp.get("deform")))
        self.deform.clicked.connect(lambda *_a: self._auto_two())
        tw.addRow("Most iterations", self.iters)
        tw.addRow("Tolerance (relative change)", self.tol)
        tw.addRow("Relaxation factor", self.relax)
        tw.addRow(self.deform)
        ot = self.group("Over time (optional)")
        self.trans = QCheckBox("Solve over time (backward Euler; the coupling iterated in every step)")
        self.trans.setChecked(bool(st.transient))
        self.tend = dspin(float(st.t_end), 1e-9, 1e9, 6, "s", 1)
        self.nst = dspin(float(st.n_steps), 1, 100000, 0, "", 10)
        self.tini = dspin(float(st.t_init), -273.15, 1e4, 2, "°C", 5)
        self.cpv = dspin(float(st.cp), 1e-3, 1e6, 3, "J/kg·K", 10)
        self.trans.clicked.connect(lambda *_a: self._auto_two())
        ot.addRow(self.trans)
        ot.addRow("End time", self.tend)
        ot.addRow("Time steps", self.nst)
        ot.addRow("Starting temperature", self.tini)
        ot.addRow("Specific heat", self.cpv)
        lab2 = QLabel("<span style='color:#555'>With two-way coupling the current and its Joule heat are recomputed "
                      "from the temperature at every iteration (resistivity and conductivity follow T), E(T) and the "
                      "thermal strain (the integral of alpha(T) from the reference temperature) are used by the "
                      "stress, and - when ticked - the current and heat are solved again on the expanded shape. Solved "
                      "by scikit-fem (SolverStudio's own iteration) and Elmer (its own coupled iteration) and "
                      "compared. A run that does not converge (e.g. thermal runaway: no steady state) is shown in red, "
                      "never as a result. It is switched on by itself when a property depends on temperature. Not "
                      "fed back: stress on resistivity, magnetic effects of the current.</span>")
        lab2.setWordWrap(True)
        self.body.addWidget(lab2)

    def _auto_two(self, *_a):
        """On by default when a property depends on temperature (until the user sets the switch)."""
        if self._two_touched:
            return
        try:
            dep = bool(float(self.rb.text() or 0) or float(self.kb.text() or 0) or self.etab.toPlainText().strip()
                       or self.atab.toPlainText().strip() or self.deform.isChecked() or self.trans.isChecked())
        except ValueError:
            return
        self.two.setChecked(dep)

    @staticmethod
    def _rows(text, what, scale=1.0):
        rows = []
        for n_, line in enumerate(text.splitlines(), 1):
            parts = line.replace(",", " ").replace(";", " ").split()
            if not parts:
                continue
            try:
                rows.append([float(parts[0]), float(parts[1]) * scale])
            except (ValueError, IndexError):
                raise ValueError(f"{what}, line {n_} ('{line.strip()}'): give a temperature in °C and a value.") \
                    from None
        return rows

    def apply(self):
        st = self.main.study
        try:
            rb, kb, tol = float(self.rb.text() or 0), float(self.kb.text() or 0), float(self.tol.text())
        except ValueError:
            raise ValueError("Thermal Properties: beta, gamma and the tolerance must be numbers (e.g. 0.0039, 1e-6).") \
                from None
        new = {"t0": self.t0.value(), "rho_beta": rb, "k_beta": kb,
               "E_table": self._rows(self.etab.toPlainText(), "E(T)"),
               "alpha_table": self._rows(self.atab.toPlainText(), "alpha(T)", 1e-6),
               "iterations": int(self.iters.value()), "tol": tol, "relax": self.relax.value(),
               "deform": self.deform.isChecked()}
        if self._two_touched:
            new["on"] = self.two.isChecked()
        elif not self.two.isChecked() and (multiphysics.depends_on_T(type("S", (), {"coupling": new})())
                                           or new["deform"] or self.trans.isChecked()):
            new["on"] = False

        class _S:
            pass
        probe = _S()
        probe.coupling = new
        multiphysics.settings(probe)                        # raises with the reason when a value is wrong
        st.coupling = new
        st.conductivity, st.alpha = self.k.value(), self.a.value() * 1e-6
        st.t_ref, st.t_uniform = self.tref.value(), self.tuni.value()
        st.sigma = self.sig.value()
        st.transient = self.trans.isChecked()
        st.t_end, st.n_steps, st.t_init, st.cp = self.tend.value(), int(self.nst.value()), self.tini.value(), \
            self.cpv.value()


class ConnectionsPanel(Panel):
    """How the parts of an assembly interact: one row per interface (faces where two parts touch)."""

    def __init__(self, ws):
        super().__init__("Connections", "contact", ws)
        st, t = ws.study, ws.tess
        if t is not None:
            # (not while the geometry loads: the panel is built before show_panel refuses it, and an empty interface
            # list wiped every connection - review 2026-12-24)
            sm.sync_connections(st, t.interfaces)
        names = dict(zip([int(b) for b in t.bodies], t.body_names)) if t is not None else {}
        types = sm.connection_types(st.type)            # only what this study type solves (SOLIDWORKS lists)
        has_r = "resistance" in types                   # thermal: a contact resistance per interface
        self.tbl = QTableWidget(len(st.connections), 3 if has_r else 2)
        self.tbl.setHorizontalHeaderLabels(["Between", "Connection"] + (["Resistance (m²·K/W)"] if has_r else []))
        self.tbl.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self.tbl.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.combos, self.rspins = [], []
        for i, c in enumerate(st.connections):
            it = QTableWidgetItem(f"{names.get(c['a'], 'Part ' + str(c['a']))}  -  {names.get(c['b'], 'Part ' + str(c['b']))}")
            it.setFlags(it.flags() & ~Qt.ItemIsEditable)
            self.tbl.setItem(i, 0, it)
            cb = QComboBox()
            for k, v in types.items():
                cb.addItem(v.split(" (")[0], k)
                cb.setItemData(cb.count() - 1, v, Qt.ToolTipRole)
            cb.setCurrentIndex(max(cb.findData(c.get("type", "bonded")), 0))
            self.tbl.setCellWidget(i, 1, cb)
            self.combos.append(cb)
            if has_r:
                sp = dspin(float(c.get("resistance", 1e-4)), 1e-8, 10.0, 8, "", 1e-5)
                sp.setToolTip("Temperature drop across the interface per heat flux through it (m²·K/W)")
                sp.setEnabled(cb.currentData() == "resistance")
                cb.currentIndexChanged.connect(lambda _=0, cb=cb, sp=sp: sp.setEnabled(cb.currentData() == "resistance"))
                self.tbl.setCellWidget(i, 2, sp)
                self.rspins.append(sp)
        self.tbl.resizeColumnToContents(1)
        self.tbl.itemSelectionChanged.connect(self._show)
        self.body.addWidget(self.tbl, 1)
        row = QHBoxLayout()
        free = types.get("free", "free").split(" (")[0]
        for text, k in (("All bonded", "bonded"), ("All contact", "contact"), (f"All {free.lower()}", "free")):
            if k not in types or (k == "free" and "contact" in types):
                continue
            b = QPushButton(text)
            b.clicked.connect(lambda _=False, kk=k: [c.setCurrentIndex(c.findData(kk)) for c in self.combos])
            row.addWidget(b)
        wdg = QWidget()
        wdg.setLayout(row)
        self.body.addWidget(wdg)
        self.mu = dspin(st.friction, 0.0, 5.0, 3, "", 0.05)
        self.mu.setSpecialValueText("Frictionless")
        if "contact" in types:
            f = self.group("Contact friction (all contact connections)")
            f.addRow("Coefficient", self.mu)
        if not st.connections:
            txt = "This model is a single part - there are no connections to define."
        elif st.type == "thermal":
            txt = ("Each row is a face where two parts touch. <b>Bonded</b> (default): heat flows across freely. "
                   "<b>Contact resistance</b>: the temperature drops across the face by the resistance times the heat "
                   "flux through it (SOLIDWORKS' distributed thermal resistance, m²·K/W) - solved by scikit-fem and "
                   "CalculiX. <b>Insulated</b>: no heat flows across. Select a row to see the face.")
        elif "contact" in types:
            txt = ("Each row is a face where two parts touch. <b>Bonded</b> (default): the parts move together there. "
                   "<b>Contact</b>: they may separate and slide but not pass through each other - a static study is "
                   "then solved by the two contact solvers with 4-node elements. <b>Free</b>: no interaction. Select a "
                   "row to see the face. Parts that do not touch are not connected.")
        elif st.type == "manufacturing":
            txt = ("Each row is a face where two parts touch. This study joins them there: heat and stress pass across. "
                   "Heat that crosses badly from a casting to its mould is the <b>interface coefficient</b> (Process). "
                   "Select a row to see the face.")
        else:
            txt = ("Each row is a face where two parts touch. <b>Bonded</b> (default): the parts move together there. "
                   "<b>Free</b>: no interaction. Contact is solved in Static studies only (as in SOLIDWORKS, a "
                   f"{sm.STUDY_TYPES[st.type].split(' (')[0]} study takes Bonded and Free). Select a row to see the "
                   "face.")
        lab = QLabel(f"<span style='color:#555'>{txt}</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def _show(self):
        r = self.tbl.currentRow()
        st = self.main.study
        if 0 <= r < len(st.connections):
            self.main.viewer.set_selection([int(st.connections[r]["face"])])

    def apply(self):
        st = self.main.study
        # everything is checked before anything is stored (2026-12-13: a refused Apply had already changed the study)
        for i, (c, cb) in enumerate(zip(st.connections, self.combos)):
            if cb.currentData() == "resistance" and not self.rspins[i].value() > 0:
                raise ValueError("A contact resistance must be above zero (use Bonded for none).")
        if st.type not in ("static", "contact") and any(cb.currentData() == "contact" for cb in self.combos):
            raise ValueError("Contact connections are solved in Static studies only. In this study type set each "
                             "connection to Bonded or Free.")
        for i, (c, cb) in enumerate(zip(st.connections, self.combos)):
            if cb.currentData() == "resistance":
                c["resistance"] = float(self.rspins[i].value())
            c["type"] = cb.currentData()
        st.friction = self.mu.value()


class PiezoPanel(Panel):
    """Piezoelectric / pyroelectric material: constants, poling direction, temperature change."""
    KEYS = (("c11", "c11 (E)", "GPa"), ("c12", "c12 (E)", "GPa"), ("c13", "c13 (E)", "GPa"), ("c33", "c33 (E)", "GPa"),
            ("c44", "c44 (E)", "GPa"), ("e31", "e31", "C/m²"), ("e33", "e33", "C/m²"), ("e15", "e15", "C/m²"),
            ("eps11", "ε11 / ε0 (S)", ""), ("eps33", "ε33 / ε0 (S)", ""), ("pyro", "Pyroelectric p (total)", "µC/m²K"),
            ("alpha", "Thermal expansion", "x 1e-6 /K"))

    def __init__(self, ws):
        super().__init__("Piezoelectric material", "material", ws)
        from ..modules.structural import piezo
        st = ws.study
        pz = dict(piezo.PRESETS[piezo.DEFAULT], **(st.piezo or {}))
        f = self.group("Preset (typical published values)")
        self.preset = QComboBox()
        self.preset.addItem("(keep values below)")
        for k in piezo.PRESETS:
            self.preset.addItem(k)
        f.addRow(self.preset)
        g = self.group("Constants (axis 3 = poling direction)")
        self.w = {}
        for k, lab, unit in self.KEYS:
            self.w[k] = dspin(pz.get(k, 0.0), -1e6, 1e6, 4, unit, 0.1)
            g.addRow(lab, self.w[k])
        h = self.group("Poling direction and temperature")
        self.dir = [dspin(x, -1e3, 1e3, 4) for x in st.pz_dir]
        row = QHBoxLayout()
        for x in self.dir:
            row.addWidget(x)
        wd = QWidget()
        wd.setLayout(row)
        h.addRow("Poling direction (global X, Y, Z)", wd)
        self.dT = dspin(st.pz_dT, -1e4, 1e4, 3, "K", 1.0)
        h.addRow("Uniform temperature change", self.dT)
        self.info = QLabel("")
        self.info.setWordWrap(True)
        self.body.addWidget(self.info)
        lab = QLabel("<span style='color:#555'>Electrodes are the faces you give a voltage to (Loads > Voltage); use "
                     "0 V on both for a short-circuited sensor - the result then lists the charge collected on each "
                     "electrode. A temperature change produces pyroelectric charge and thermal strain. Solvers: "
                     "scikit-fem and FEniCSx (coupled displacement + potential). Check the constants against the "
                     "datasheet of your material.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        self.preset.currentTextChanged.connect(self._preset)
        for w_ in self.w.values():
            w_.valueChanged.connect(self._info)
        self._info()

    def _values(self):
        return {k: w_.value() for k, w_ in self.w.items()}

    def _preset(self, name):
        from ..modules.structural import piezo
        if name in piezo.PRESETS:
            for k, v in piezo.PRESETS[name].items():
                if k in self.w:
                    self.w[k].setValue(v)

    def _info(self, *_):
        from ..modules.structural import piezo
        try:
            d = piezo.d_matrix(self._values()) * 1e12
            self.info.setText(f"<b>Derived:</b> d33 = {d[2, 2]:.0f} pC/N, d31 = {d[2, 0]:.0f} pC/N, d15 = {d[0, 4]:.0f} pC/N")
        except Exception as e:  # noqa: BLE001
            self.info.setText(f"<span style='color:#c62828'>{e}</span>")

    def apply(self):
        from ..modules.structural import piezo
        v = self._values()
        piezo.local_matrices(v)                              # raises ValueError if not admissible
        d = [x.value() for x in self.dir]
        if sum(x * x for x in d) < 1e-12:
            raise ValueError("The poling direction must not be zero.")
        st = self.main.study
        st.piezo, st.pz_dir, st.pz_dT = v, d, self.dT.value()


class DynamicsPanel(Panel):
    """Dynamics over time: how the loads vary in time, how long to simulate, damping."""

    def __init__(self, ws):
        super().__init__("Dynamics over time", "graph", ws)
        st = ws.study
        f = self.group("Loads over time (every External Load follows this)")
        self.func = QComboBox()
        for k, v in sm.DYN_FUNCS.items():
            self.func.addItem(v, k)
        self.func.setCurrentIndex(max(self.func.findData(st.dyn_func), 0))
        f.addRow(self.func)
        self.t1 = dspin(st.dyn_t1 * 1e3, 1e-6, 1e9, 4, "ms", 0.1)
        self.freq = dspin(st.dyn_freq, 1e-6, 1e9, 3, "Hz", 10)
        f.addRow("Rise time / pulse duration", self.t1)
        f.addRow("Frequency (harmonic)", self.freq)
        g = self.group("Time")
        self.tend = dspin(st.t_end * 1e3, 1e-6, 1e12, 4, "ms", 1)
        self.nst = dspin(st.n_steps, 2, 100000, 0, "", 50)
        g.addRow("Duration", self.tend)
        g.addRow("Time steps", self.nst)
        self.info = QLabel("")
        self.info.setWordWrap(True)
        self.body.addWidget(self.info)
        d = self.group("Damping (Rayleigh)")
        w = math.sqrt(st.damp_alpha / st.damp_beta) if st.damp_alpha > 0 and st.damp_beta > 0 else 0.0
        self.zeta = dspin(math.sqrt(st.damp_alpha * st.damp_beta) * 100 if w else 0.0, 0, 100, 3, "%", 0.5)
        self.zf = dspin(w / (2 * math.pi) if w else 100.0, 1e-6, 1e9, 3, "Hz", 10)
        d.addRow("Damping ratio", self.zeta)
        d.addRow("at frequency", self.zf)
        lab = QLabel("<span style='color:#555'>The part starts at rest. Run a <b>Frequency</b> study first: simulate "
                     "a few periods of the first natural frequency and use at least 100 steps per period of the "
                     "highest frequency that matters (the step is implicit and stable at any size, but a coarse step "
                     "smooths fast vibration). Damping: typical 0.2-2 % for metal parts, 2-7 % for bolted or "
                     "polymer assemblies; 0 = undamped. Solvers: scikit-fem, CalculiX, FEniCSx (all Newmark average "
                     "acceleration). The displacement history is recorded at the point farthest from the fixtures."
                     "</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        for w_ in (self.tend, self.nst, self.freq, self.t1):
            w_.valueChanged.connect(self._info)
        self.func.currentIndexChanged.connect(self._info)
        self._info()

    def _info(self, *_):
        k = self.func.currentData()
        self.t1.setEnabled(k in ("ramp", "pulse"))
        self.freq.setEnabled(k == "harmonic")
        dt = self.tend.value() / max(self.nst.value(), 1)
        if dt <= 0:
            self.info.setText("<span style='color:#c62828'>Enter a duration above zero.</span>")
            return
        txt = f"<b>Time step</b> {dt:.4g} ms: vibration up to about {1000.0 / (dt * 20):.4g} Hz is followed accurately " \
              f"(20 steps per period)."
        if k == "harmonic" and self.freq.value() > 1000.0 / (dt * 20):
            txt += " <span style='color:#c62828'>The load frequency is above that: use more time steps.</span>"
        if k in ("ramp", "pulse") and self.t1.value() < 5 * dt:
            txt += " <span style='color:#c62828'>The rise time / pulse is shorter than 5 time steps: use more steps.</span>"
        self.info.setText(txt)

    def apply(self):
        st = self.main.study
        if self.tend.value() <= 0 or self.nst.value() < 2:
            raise ValueError("Dynamics: the duration must be above zero and at least 2 time steps are needed.")
        z, w = self.zeta.value() / 100.0, 2 * math.pi * self.zf.value()
        if z > 0 and w <= 0:
            raise ValueError("Damping: give the frequency at which the damping ratio applies (above 0 Hz), or set "
                             "the damping ratio to 0.")
        st.dyn_func, st.dyn_t1, st.dyn_freq = self.func.currentData(), self.t1.value() * 1e-3, self.freq.value()
        st.t_end, st.n_steps = self.tend.value() * 1e-3, int(self.nst.value())
        # zeta(w) = alpha / (2 w) + beta w / 2: half of the requested ratio from each term at the chosen frequency
        st.damp_alpha, st.damp_beta = (z * w, z / w) if z > 0 else (0.0, 0.0)


class HistoryPlot(QWidget):
    """Small line plot of the probe displacement over time, with a marker at the time shown in the 3-D view."""

    def __init__(self, t, curves, unit="mm"):
        super().__init__()
        self.t, self.curves, self.unit, self.mark = np.asarray(t, float), curves, unit, None
        self.setMinimumHeight(150)

    def set_mark(self, t):
        self.mark = t
        self.update()

    def paintEvent(self, _):
        from PySide6.QtGui import QPainter, QPen, QColor, QPolygonF
        from PySide6.QtCore import QPointF
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        w, h = self.width(), self.height()
        l, r, tp, b = 58, 10, 18, 22
        p.fillRect(0, 0, w, h, QColor("white"))
        lo = min(float(np.min(c)) for _, c, _ in self.curves)
        hi = max(float(np.max(c)) for _, c, _ in self.curves)
        if hi - lo < 1e-30:
            hi = lo + 1.0
        t0, t1 = float(self.t[0]), float(self.t[-1]) or 1.0

        def X(t):
            return l + (t - t0) / (t1 - t0) * (w - l - r)

        def Y(v):
            return h - b - (v - lo) / (hi - lo) * (h - tp - b)
        p.setPen(QPen(QColor("#999"), 1))
        p.drawRect(l, tp, w - l - r, h - tp - b)
        if lo < 0 < hi:
            p.drawLine(l, int(Y(0)), w - r, int(Y(0)))
        p.setPen(QColor("#333"))
        p.drawText(2, tp + 10, f"{hi:.3g}")
        p.drawText(2, h - b, f"{lo:.3g}")
        p.drawText(l, h - 6, f"0")
        p.drawText(w - r - 90, h - 6, f"{t1 * 1e3:.4g} ms")
        x = l + 4
        for name, c, col in self.curves:
            p.setPen(QPen(QColor(col), 1.6))
            p.drawPolyline(QPolygonF([QPointF(X(tt), Y(v)) for tt, v in zip(self.t, c)]))
            p.drawText(x, tp - 5, name)
            x += 12 + p.fontMetrics().horizontalAdvance(name)
        p.setPen(QColor("#333"))
        p.drawText(x + 6, tp - 5, f"[{self.unit}]")
        if self.mark is not None:
            p.setPen(QPen(QColor("#c62828"), 1, Qt.DashLine))
            p.drawLine(int(X(self.mark)), tp, int(X(self.mark)), h - b)
        p.end()


def harmonic_summary(st) -> str:
    """One line for the study tree: sweep, damping, modes, random."""
    from ..modules.structural import harmonic as hm
    fixed, cut, lo, hi = hm.mode_rule(st)
    txt = (f"Harmonic: {st.f_start:g} - {st.f_end:g} Hz, {int(st.n_freq)} points, damping {st.harm_zeta * 100:g} %, "
           + (f"{fixed} modes" if fixed else f"modes up to {cut:.4g} Hz"))
    b = hm.psd_band(st)
    return txt + (f"; random: force PSD {b[0]:g} - {b[1]:g} Hz" if b else "")


def harmonic_text(ws) -> str:
    """Peak, natural frequencies in the sweep, worst instant and random RMS of every solver (results panel, report)."""
    st = ws.study
    lines = []
    for r in ws.results:
        h = r.harm or {}
        if h.get("h_peak") is None:
            continue
        fpk, apk = (float(x) for x in np.ravel(h["h_peak"])[:2])
        nat = [x for x in (r.freqs or []) if st.f_start <= x <= st.f_end]
        ph = float(np.degrees(float(h.get("phase", 0.0)))) % 180.0
        txt = (f"<b>{r.solver.split(' ')[0]}</b>: peak {apk:.4g} mm at {fpk:.5g} Hz; natural frequencies in the sweep "
               + (", ".join(f"{x:.5g}" for x in nat) + " Hz" if nat else "none") + f"; {len(r.freqs or [])} modes; "
               f"plots at the instant {ph:.1f}&deg; after the load's peak")
        if h.get("psd_rms") is not None:
            txt += (f"; random: RMS {float(np.ravel(h['psd_rms'])[0]):.4g} mm (1&sigma;), peak PSD "
                    f"{float(np.ravel(h['psd_peak'])[1]):.4g} mm&sup2;/Hz at {float(np.ravel(h['psd_peak'])[0]):.5g} Hz")
        lines.append(txt)
    return ("<br>".join(lines) + f"<br><span style='color:#555'>Modal superposition, damping ratio "
            f"{st.harm_zeta * 100:g} % in every mode. Amplitude = the largest displacement over a cycle; the stress plot "
            "is the instant when the response point moves most.</span>")


class HarmonicPanel(Panel):
    """Harmonic response: the frequency sweep, the damping, the modes, the response point, and the optional random
    vibration (PSD of the load factor)."""

    def __init__(self, ws):
        from ..modules.structural import harmonic as hm
        super().__init__("Harmonic (frequency response)", "graph", ws)
        st = ws.study
        f = self.group("Frequency sweep")
        self.f0 = dspin(st.f_start, 0.0, 1e7, 3, "Hz", 10)
        self.f1 = dspin(st.f_end, 0.0, 1e7, 3, "Hz", 10)
        self.n = dspin(st.n_freq, 2, 5000, 0, "", 10)
        f.addRow("Start", self.f0)
        f.addRow("End", self.f1)
        f.addRow("Points", self.n)
        d = self.group("Damping and modes")
        self.zeta = dspin(st.harm_zeta * 100.0, 0.0, 99.0, 3, "%", 0.5)
        self.modes = dspin(st.harm_modes, 0, hm.MODES_LIMIT, 0, "", 1)
        self.modes.setSpecialValueText("Automatic")
        d.addRow("Damping ratio (every mode)", self.zeta)
        d.addRow("Number of modes", self.modes)
        p = self.group("Response point (response curve, peak)")
        self.auto = QCheckBox("Automatic: the point farthest from the fixtures")
        self.auto.setChecked(not st.dyn_probe)
        p.addRow(self.auto)
        pr = list(st.dyn_probe) if st.dyn_probe else list(np.asarray(ws.tess.nodes).mean(0)) if ws.tess is not None \
            else [0.0, 0.0, 0.0]
        self.pr = [dspin(float(x), -1e9, 1e9, 3, "mm", 1) for x in pr]
        for lab_, w_ in zip("XYZ", self.pr):
            p.addRow(lab_, w_)
        r = self.group("Random vibration (optional)")
        self.rnd = QCheckBox("Also compute the random response (PSD of the loads)")
        self.rnd.setChecked(bool(st.harm_psd))
        r.addRow(self.rnd)
        self.kind = QComboBox()
        self.kind.addItem("Flat (white noise) between two frequencies", "flat")
        self.kind.addItem("Table: one 'frequency, PSD' pair per line", "table")
        r.addRow("Spectrum", self.kind)
        t = hm.psd_table(st)
        flat = t is None or (len(t) == 2 and abs(t[0, 1] - t[1, 1]) <= 1e-12 * max(abs(t[0, 1]), 1e-300))
        self.kind.setCurrentIndex(0 if flat else 1)
        self.level = dspin(float(t[0, 1]) if t is not None else 1.0, 0.0, 1e12, 6, "1/Hz", 0.1)
        self.pa = dspin(float(t[0, 0]) if t is not None else st.f_start, 0.0, 1e7, 3, "Hz", 10)
        self.pb = dspin(float(t[-1, 0]) if t is not None else st.f_end, 0.0, 1e7, 3, "Hz", 10)
        r.addRow("PSD level", self.level)
        r.addRow("From", self.pa)
        r.addRow("To", self.pb)
        self.table = QPlainTextEdit()
        self.table.setPlaceholderText("20, 0.01\n80, 0.04\n350, 0.04\n2000, 0.007")
        self.table.setFixedHeight(90)
        if t is not None and not flat:
            self.table.setPlainText("\n".join(f"{a:g}, {b:g}" for a, b in t))
        r.addRow(self.table)
        self.info = QLabel("")
        self.info.setWordWrap(True)
        self.body.addWidget(self.info)
        lab = QLabel("<span style='color:#555'>Every External Load vibrates as F sin(2&pi; f t) with its value as the "
                     "amplitude; the steady response is the sum over the lowest modes, each damped with the ratio above "
                     "(typical: 0.5-2 % for metal parts, 2-7 % for bolted or polymer assemblies). The sweep always "
                     "includes every natural frequency inside it, so no resonance peak is missed. Results: response "
                     "curve at the response point, the frequency and size of its peak, the displacement and stress at "
                     "the peak (at the instant of the cycle when the point moves most). Random: the loads are scaled "
                     "by a random factor with this PSD (fully correlated), so the force PSD is (load)&sup2; &times; the "
                     "value - with a 1 N force the value is the force PSD in N&sup2;/Hz. Results: response PSD and RMS "
                     "(1&sigma;) displacement at the response point. Solvers: scikit-fem, FEniCSx, CalculiX (each with "
                     "its own modes).</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        for w_ in (self.f0, self.f1, self.modes, self.zeta, self.pb):
            w_.valueChanged.connect(self._sync)
        for w_ in (self.auto, self.rnd):
            w_.toggled.connect(self._sync)
        self.kind.currentIndexChanged.connect(self._sync)
        self.table.textChanged.connect(self._sync)
        self._sync()

    def _sync(self, *_):
        from ..modules.structural import harmonic as hm
        for w_ in self.pr:
            w_.setEnabled(not self.auto.isChecked())
        on = self.rnd.isChecked()
        flat = self.kind.currentData() == "flat"
        self.kind.setEnabled(on)
        for w_ in (self.level, self.pa, self.pb):
            w_.setEnabled(on and flat)
        self.table.setEnabled(on and not flat)
        top = self.f1.value()
        if on and flat:
            top = max(top, self.pb.value())
        elif on:                                   # the table's last frequency, if it can be read yet
            try:
                top = max([top] + [float(l.replace(";", " ").replace(",", " ").split()[0])
                                   for l in self.table.toPlainText().splitlines() if l.strip()])
            except (ValueError, IndexError):
                pass
        z = self.zeta.value() / 100.0
        modes = (f"{int(self.modes.value())} modes" if self.modes.value() else
                 f"automatic: every mode up to {hm.CUTOFF * top:.4g} Hz (1.5 x the highest frequency), at least "
                 f"{hm.MODES_MIN}, at most {hm.MODES_MAX}")
        self.info.setText(f"<b>Modes:</b> {modes}. <b>Resonance width:</b> at {z * 100:g} % damping a peak at f is "
                          f"about {2 * z * 100:.3g} % of f wide (half-power points, 2 &zeta; f)."
                          + ("" if z > 0 else " <span style='color:#c62828'>Enter a damping ratio above 0: without "
                                              "damping the response at a natural frequency is infinite.</span>"))

    def _psd(self):
        """The PSD table [[f, S], ...] from the inputs ([] when random is off). Raises ValueError with a message."""
        if not self.rnd.isChecked():
            return []
        if self.kind.currentData() == "flat":
            a, b, s = self.pa.value(), self.pb.value(), self.level.value()
            if b <= a or s <= 0:
                raise ValueError("Random vibration: the PSD band must end above its start and the level must be above 0.")
            return [[a, s], [b, s]]
        rows = []
        for i, line in enumerate(self.table.toPlainText().splitlines(), 1):
            parts = [x for x in line.replace(";", " ").replace(",", " ").replace("\t", " ").split() if x]
            if not parts:
                continue
            try:
                if len(parts) != 2:
                    raise ValueError
                fq, s = float(parts[0]), float(parts[1])
                if not (np.isfinite(fq) and np.isfinite(s)):
                    raise ValueError
            except ValueError:
                raise ValueError(f"Random vibration, PSD table line {i}: write 'frequency, PSD' (two numbers).") from None
            rows.append([fq, s])
        if len(rows) < 2 or any(b[0] <= a[0] for a, b in zip(rows, rows[1:])) or rows[0][0] < 0 or \
                any(s < 0 for _f, s in rows) or not any(s > 0 for _f, s in rows):
            raise ValueError("Random vibration: give at least two lines with rising frequencies (0 Hz or above) and PSD "
                             "values of 0 or more (not all 0).")
        return rows

    def apply(self):
        st = self.main.study
        if not self.f1.value() > self.f0.value():
            raise ValueError("Harmonic: the sweep must end above its start frequency.")
        if not self.zeta.value() > 0:
            raise ValueError("Harmonic: enter a damping ratio above 0 % - without damping the response at a natural "
                             "frequency is infinite.")
        psd = self._psd()
        st.f_start, st.f_end, st.n_freq = self.f0.value(), self.f1.value(), int(self.n.value())
        st.harm_zeta, st.harm_modes = self.zeta.value() / 100.0, int(self.modes.value())
        st.dyn_probe = None if self.auto.isChecked() else [w_.value() for w_ in self.pr]
        st.harm_psd = psd


def shock_summary(st) -> str:
    """One line for the study tree: direction, spectrum, damping, combination, modes."""
    from ..modules.structural import spectrum as rs
    t = rs.table(st)
    fixed, cut, _lo, _hi = rs.mode_rule(st)
    unit = rs.UNITS.get(st.rs_unit, rs.UNITS["g"])[0]
    spec = (f"{len(t)} points {t[0, 0]:g} - {t[-1, 0]:g} Hz, up to {float(np.max(t[:, 1])):g} {unit}"
            if t is not None else "no spectrum yet")
    return (f"Response spectrum: base along {rs.direction_label(st)}; {spec}; damping {st.rs_zeta * 100:g} %; "
            f"{st.rs_comb.upper()}; " + (f"{fixed} modes" if fixed else f"modes up to {cut:.4g} Hz")
            + ("; missing mass" if st.rs_missing else ""))


def shock_text(ws) -> str:
    """Per solver: modes used, effective mass captured, missing-mass share, modes outside the spectrum (results panel,
    report); a warning when less than 90 % of the mass is captured."""
    from ..modules.structural import spectrum as rs
    st = ws.study
    lines, low = [], False
    dl = ["X", "Y", "Z"] if st.rs_three else [rs.direction_label(st)]
    for r in ws.results:
        s = r.shock or {}
        if "rs_frac" not in s:
            continue
        fr = [float(x) for x in np.ravel(s["rs_frac"])]
        low |= any(x < rs.MASS_WARN for x in fr)
        f = np.ravel(s["rs_f"])
        txt = (f"<b>{r.solver.split(' ')[0]}</b>: {len(f)} modes ({f[0]:.5g} to {f[-1]:.5g} Hz); effective mass "
               "captured " + ", ".join(f"{d} {x * 100:.1f} %" for d, x in zip(dl, fr)))
        if len(np.ravel(s.get("rs_mm", []))):
            txt += "; missing-mass term up to " + ", ".join(f"{x:.4g} mm" for x in np.ravel(s["rs_mm"]))
        if len(np.ravel(s.get("rs_out", []))):
            txt += (f"; {len(np.ravel(s['rs_out']))} mode(s) outside the spectrum's frequencies (the end value is "
                    "used)")
        lines.append(txt)
    unit = rs.UNITS.get(st.rs_unit, rs.UNITS["g"])[0]
    warn = ("<br><span style='color:#c62828'><b>Less than 90 % of the mass is captured</b> in an excited direction: "
            "raise the number of modes (Response Spectrum in the toolbar) or switch the missing-mass correction on - "
            "the modes left out carry the rest of the mass.</span>" if low else "")
    return ("<br>".join(lines) + warn + f"<br><span style='color:#555'>Base acceleration spectrum in {unit}, damping "
            f"{st.rs_zeta * 100:g} %, {rs.COMBINE.get(st.rs_comb, st.rs_comb)}; every solver uses its own modes and "
            "participation factors. Peak modal response = participation factor x Sa(f) / (2 pi f)^2 x mode shape; "
            "displacement, stress components and reactions are combined component by component; the von Mises "
            "stress is that of the combined components (all combined values are positive peaks).</span>")


def shock_mode_rows(ws, r):
    """Mode table of one solver (results panel, report)."""
    from ..modules.structural import spectrum as rs
    return rs.mode_table(ws.study, r)


class ShockPanel(Panel):
    """Response spectrum (shock): the base direction(s), the acceleration spectrum table, the damping, the modes, the
    combination method and the missing-mass option."""

    def __init__(self, ws):
        from ..modules.structural import spectrum as rs
        super().__init__("Response Spectrum (shock)", "graph", ws)
        st = ws.study
        b = self.group("Base excitation (the fixtures shake)")
        self.dir = DirectionPicker(st.rs_dir or [0.0, 1.0, 0.0])
        b.addRow("Direction", self.dir)
        self.three = QCheckBox("Along X, Y and Z (SRSS of the three)")
        self.three.setToolTip("The same spectrum shakes the base along X, Y and Z; the three results are combined by "
                              "SRSS (the directions are independent)")
        self.three.setChecked(bool(st.rs_three))
        b.addRow(self.three)
        s = self.group("Acceleration spectrum Sa(f)")
        self.unit = QComboBox()
        for k, (lab, _sc) in rs.UNITS.items():
            self.unit.addItem(lab, k)
        self.unit.setCurrentIndex(max(self.unit.findData(st.rs_unit), 0))
        s.addRow("Unit", self.unit)
        self.table = QPlainTextEdit()
        self.table.setPlaceholderText("10, 1\n100, 10\n2000, 10")
        self.table.setFixedHeight(110)
        t = rs.table(st)
        if t is not None:
            self.table.setPlainText("\n".join(f"{a:g}, {c:g}" for a, c in t))
        hint = QLabel("One 'frequency (Hz), acceleration' pair per line (straight lines on log-log axes between them):")
        hint.setWordWrap(True)
        s.addRow(hint)
        s.addRow(self.table)
        d = self.group("Damping, modes and combination")
        self.zeta = dspin(st.rs_zeta * 100.0, 0.0, 99.0, 3, "%", 0.5)
        d.addRow("Damping ratio", self.zeta)
        self.modes = dspin(st.rs_modes, 0, rs.MODES_LIMIT, 0, "", 1)
        self.modes.setSpecialValueText("Automatic")
        d.addRow("Number of modes", self.modes)
        self.comb = QComboBox()
        for k, lab in rs.COMBINE.items():
            self.comb.addItem(lab, k)
        self.comb.setCurrentIndex(max(self.comb.findData(st.rs_comb), 0))
        d.addRow("Combination", self.comb)
        self.missing = QCheckBox("Missing-mass correction")
        self.missing.setToolTip("The modes left out respond statically to the spectrum's last value (zero-period "
                                "acceleration); combined with the modal result by SRSS")
        self.missing.setChecked(bool(st.rs_missing))
        d.addRow(self.missing)
        self.info = QLabel("")
        self.info.setWordWrap(True)
        self.body.addWidget(self.info)
        lab = QLabel("<span style='color:#555'>The fixtures are the base: it shakes along the direction with the "
                     "acceleration spectrum (the peak response of a single oscillator with this damping at each "
                     "frequency, e.g. a shock or seismic design spectrum). Every mode responds with its participation "
                     "factor x Sa(f) / (2&pi;f)&sup2;; the modal peaks are combined by SRSS or CQC (CQC accounts for "
                     "modes with close frequencies, which SRSS treats as independent). Results: combined displacement, "
                     "von Mises stress of the combined stress components, base reaction, and a table of the modes "
                     "with their effective masses (aim for 90 % or more of the mass). No External Loads in this "
                     "study. Solvers: scikit-fem, FEniCSx, CalculiX (each with its own modes and participation "
                     "factors).</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        self.three.toggled.connect(self._sync)
        self.table.textChanged.connect(self._sync)
        self.modes.valueChanged.connect(self._sync)
        self._sync()

    def _rows(self):
        """The table [[f, Sa], ...] from the text. Raises ValueError with a message."""
        rows = []
        for i, line in enumerate(self.table.toPlainText().splitlines(), 1):
            parts = [x for x in line.replace(";", " ").replace(",", " ").replace("\t", " ").split() if x]
            if not parts:
                continue
            try:
                if len(parts) != 2:
                    raise ValueError
                fq, a = float(parts[0]), float(parts[1])
                if not (np.isfinite(fq) and np.isfinite(a)):
                    raise ValueError
            except ValueError:
                raise ValueError(f"Response spectrum, line {i}: write 'frequency, acceleration' (two numbers).") from None
            rows.append([fq, a])
        if len(rows) < 2 or any(b_[0] <= a_[0] for a_, b_ in zip(rows, rows[1:])) or rows[0][0] <= 0 or \
                any(a < 0 for _f, a in rows) or not any(a > 0 for _f, a in rows):
            raise ValueError("Response spectrum: give at least two lines with rising frequencies above 0 Hz and "
                             "accelerations of 0 or more (not all 0).")
        return rows

    def _sync(self, *_):
        from ..modules.structural import spectrum as rs
        self.dir.setEnabled(not self.three.isChecked())
        try:
            top = self._rows()[-1][0]
            modes = (f"{int(self.modes.value())} modes" if self.modes.value() else
                     f"automatic: every mode up to {top:g} Hz (the spectrum's last frequency), at least "
                     f"{rs.MODES_MIN}, at most {rs.MODES_MAX}")
            self.info.setText(f"<b>Modes:</b> {modes}. The results list the share of the mass the modes capture.")
        except ValueError as e:
            self.info.setText(f"<span style='color:#c62828'>{e}</span>")

    def apply(self):
        st = self.main.study
        if not self.zeta.value() > 0:
            raise ValueError("Response spectrum: enter the damping ratio the spectrum is given for (above 0 %).")
        rows = self._rows()
        d = self.dir.get()
        if not self.three.isChecked() and not np.linalg.norm(d) > 0:
            raise ValueError("Response spectrum: give a direction for the base excitation.")
        st.rs_table, st.rs_unit = rows, self.unit.currentData()
        if not self.three.isChecked():
            st.rs_dir = [float(x) for x in d]
        st.rs_three = self.three.isChecked()
        st.rs_zeta, st.rs_modes = self.zeta.value() / 100.0, int(self.modes.value())
        st.rs_comb, st.rs_missing = self.comb.currentData(), self.missing.isChecked()


class ResponsePlot(QWidget):
    """Response against frequency: one line per solver, the natural frequencies as dashed lines, the peak marked.
    logx / logy: logarithmic axes (a PSD is drawn on log-log axes)."""
    COLORS = ("#c62828", "#1565c0", "#2e7d32", "#6a1b9a")

    def __init__(self, curves, marks=(), unit="mm", logy=True, logx=False, ylabel="amplitude", xlabel="Hz",
                 decades=6):
        super().__init__()
        self.curves = [(n, np.asarray(f, float), np.asarray(y, float)) for n, f, y in curves]
        self.marks, self.unit, self.logy, self.logx, self.ylabel = list(marks), unit, logy, logx, ylabel
        self.xlabel, self.decades = xlabel, decades     # x axis unit; decades shown on a log y axis
        self.setMinimumHeight(170)

    def save_png(self, path, w=760, h=280):
        """The graph as a PNG of a fixed size (report). Returns True when written."""
        twin = ResponsePlot(self.curves, self.marks, self.unit, self.logy, self.logx, self.ylabel, self.xlabel,
                            self.decades)
        twin.resize(w, h)
        ok = twin.grab().save(path)
        twin.deleteLater()
        return bool(ok)

    def paintEvent(self, _):
        from PySide6.QtGui import QPainter, QPen, QColor, QPolygonF
        from PySide6.QtCore import QPointF
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        w, h = self.width(), self.height()
        l, r, tp, b = 62, 10, 20, 24
        p.fillRect(0, 0, w, h, QColor("white"))
        pts = [(f, y) for _n, f, y in self.curves]
        fx = np.concatenate([f for f, _y in pts]) if pts else np.array([0.0, 1.0])
        yy = np.concatenate([y for _f, y in pts]) if pts else np.array([0.0, 1.0])
        okx = fx > 0 if self.logx else np.isfinite(fx)
        oky = yy > 0 if self.logy else np.isfinite(yy)
        f0, f1 = (float(np.min(fx[okx])), float(np.max(fx[okx]))) if okx.any() else (0.0, 1.0)
        y0, y1 = (float(np.min(yy[oky])), float(np.max(yy[oky]))) if oky.any() else (0.0, 1.0)
        if self.logy:
            y0 = max(y0, y1 * 10.0 ** -self.decades)
        if f1 <= f0:
            f1 = f0 + 1.0
        if y1 <= y0:
            y1 = y0 * 2.0 if y0 > 0 else y0 + 1.0
        tx = (lambda v: np.log10(v)) if self.logx else (lambda v: v)
        ty = (lambda v: np.log10(v)) if self.logy else (lambda v: v)
        a0, a1, c0, c1 = tx(f0), tx(f1), ty(y0), ty(y1)

        def X(v):
            return l + (tx(max(v, f0)) - a0) / (a1 - a0) * (w - l - r)

        def Y(v):
            return h - b - (ty(max(v, y0)) - c0) / (c1 - c0) * (h - tp - b)
        p.setPen(QPen(QColor("#999"), 1))
        p.drawRect(l, tp, w - l - r, h - tp - b)
        p.setPen(QPen(QColor("#9e9e9e"), 1, Qt.DashLine))
        for k, fm in enumerate(self.marks):
            if f0 <= fm <= f1:
                p.drawLine(int(X(fm)), tp, int(X(fm)), h - b)
                p.drawText(int(X(fm)) + 2, tp + 12, f"f{k + 1}")
        x = l + 4
        for i, (name, f, y) in enumerate(self.curves):
            col = QColor(self.COLORS[i % len(self.COLORS)])
            sel = (f >= f0) & (f <= f1) & ((y > 0) if self.logy else np.isfinite(y))
            if sel.sum() >= 2:
                p.setPen(QPen(col, 1.6))
                p.drawPolyline(QPolygonF([QPointF(X(a), Y(c)) for a, c in zip(f[sel], y[sel])]))
                k = int(np.argmax(np.where(sel, y, -np.inf)))
                p.setBrush(col)
                p.drawEllipse(QPointF(X(f[k]), Y(y[k])), 3.5, 3.5)
                p.setBrush(Qt.NoBrush)
            p.setPen(col)
            p.drawText(x, tp - 6, name)
            x += 12 + p.fontMetrics().horizontalAdvance(name)
        p.setPen(QColor("#333"))
        p.drawText(x + 6, tp - 6, f"{self.ylabel} [{self.unit}]" if self.unit else self.ylabel)
        p.drawText(2, tp + 10, f"{y1:.3g}")
        p.drawText(2, h - b, f"{y0:.3g}")
        p.drawText(l, h - 6, f"{f0:.4g} {self.xlabel}")
        p.drawText(w - r - 70, h - 6, f"{f1:.4g} {self.xlabel}")
        p.end()


def _nice_ticks(lo, hi, n=6):
    """About n round tick values between lo and hi."""
    if not np.isfinite(lo) or not np.isfinite(hi) or hi <= lo:
        return []
    raw = (hi - lo) / max(n, 1)
    mag = 10 ** math.floor(math.log10(raw))
    step = next(m * mag for m in (1, 2, 2.5, 5, 10) if m * mag >= raw)
    t0 = math.ceil(lo / step - 1e-9) * step
    return [t0 + i * step for i in range(int((hi - t0) / step + 1e-9) + 1)]


def _angle_axis(phi, closed):
    """Station angles (rad, in the order along the front) as a continuous axis in degrees: unwrapped; an open front
    centred on 0 .. 360 deg as closely as it goes (a quarter crack: 0 .. 90), a closed one starting in 0 .. 360."""
    x = np.degrees(np.unwrap(np.asarray(phi, float)))
    if closed:
        return x - 360.0 * np.floor(x.min() / 360.0)
    return x - 360.0 * np.round(0.5 * (x.min() + x.max()) / 360.0)


def crack_front_curves(ws):
    """K_I along the front of a half-model crack, for the graph: dict(curves [(solver, x, K)], exact (x, K) or None,
    xlabel, sigma). A crack given by its size: x = the angle round the crack from its major axis (deg) and Irwin's
    exact curve when the loads give a nominal stress; otherwise x = the position along the front (mm), no exact curve.
    None when there is nothing to plot (no results, a full-model crack, or a front too short for stations)."""
    from ..modules.structural import fracture
    frs = [(r.solver.split(" ")[0], r.fracture) for r in (ws.results or []) if getattr(r, "fracture", None)
           and not r.fracture.get("full") and len(np.atleast_1d(r.fracture.get("K", []))) >= 2]
    if not frs:
        return None
    emb = fracture.is_embedded(ws.study.crack)
    curves = []
    for n, f in frs:
        K = np.asarray(f["K"], float)
        x = _angle_axis(f["phi"], f["closed"]) if emb and f.get("phi") is not None else np.asarray(f["s"], float)
        o = np.argsort(x)
        curves.append((n, x[o], K[o]))
    f0, exact = frs[0][1], None
    if emb and f0.get("sigma_nom"):
        _C, _e1, _e2, _n, c, a = fracture.embedded_axes(ws.study.crack)
        x0 = curves[0][1]
        lo, hi = (x0.min(), x0.min() + 360.0) if f0["closed"] else (x0.min(), x0.max())
        xs = np.linspace(lo, hi, 241)
        exact = (xs, fracture.irwin_k(np.radians(xs), a, c, f0["sigma_nom"]) * fracture.MPA_SQRT_M)
    return dict(curves=curves, exact=exact, sigma=f0.get("sigma_nom"),
                xlabel="angle round the crack from its major axis [deg]" if emb else "position along the front [mm]")


class CrackFrontPlot(QWidget):
    """K_I along the crack front: one line per solver (dots at the J-integral stations), the exact solution dashed
    when the crack has one."""
    COLORS = ("#c62828", "#1565c0", "#2e7d32", "#6a1b9a")

    def __init__(self, curves, exact=None, xlabel="position along the front [mm]"):
        super().__init__()
        self.curves = [(n, np.asarray(x, float), np.asarray(y, float)) for n, x, y in curves]
        self.exact = None if exact is None else (np.asarray(exact[0], float), np.asarray(exact[1], float))
        self.xlabel = xlabel
        self.setMinimumHeight(200)

    def save_png(self, path, w=760, h=300):
        """The graph as a PNG of a fixed size (report). Returns True when written."""
        twin = CrackFrontPlot(self.curves, self.exact, self.xlabel)
        twin.resize(w, h)
        ok = twin.grab().save(path)
        twin.deleteLater()
        return bool(ok)

    def paintEvent(self, _):
        from PySide6.QtGui import QPainter, QPen, QColor, QPolygonF
        from PySide6.QtCore import QPointF
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        w, h = self.width(), self.height()
        l, r, tp, b = 58, 12, 24, 40
        p.fillRect(0, 0, w, h, QColor("white"))
        xs = [x for _n, x, _y in self.curves] + ([self.exact[0]] if self.exact is not None else [])
        ys = [y for _n, _x, y in self.curves] + ([self.exact[1]] if self.exact is not None else [])
        X_ = np.concatenate(xs) if xs else np.array([0.0, 1.0])
        Y_ = np.concatenate(ys) if ys else np.array([0.0, 1.0])
        x0, x1 = float(np.nanmin(X_)), float(np.nanmax(X_))
        y0, y1 = float(np.nanmin(Y_)), float(np.nanmax(Y_))
        if x1 <= x0:
            x1 = x0 + 1.0
        pad = 0.1 * (y1 - y0) if y1 > y0 else 0.05 * max(abs(y1), 1e-30)
        y0, y1 = y0 - pad, y1 + pad

        def X(v):
            return l + (v - x0) / (x1 - x0) * (w - l - r)

        def Y(v):
            return h - b - (v - y0) / (y1 - y0) * (h - tp - b)
        p.setPen(QPen(QColor("#e3e7ec"), 1))
        for t in _nice_ticks(y0, y1, 5):
            p.drawLine(l, int(Y(t)), w - r, int(Y(t)))
        for t in _nice_ticks(x0, x1, 8):
            p.drawLine(int(X(t)), tp, int(X(t)), h - b)
        p.setPen(QPen(QColor("#999"), 1))
        p.drawRect(l, tp, w - l - r, h - tp - b)
        p.setPen(QColor("#333"))
        for t in _nice_ticks(y0, y1, 5):
            p.drawText(4, int(Y(t)) + 4, f"{t:.4g}")
        for t in _nice_ticks(x0, x1, 8):
            lab = f"{t:.4g}"
            p.drawText(int(X(t)) - p.fontMetrics().horizontalAdvance(lab) // 2, h - b + 14, lab)
        p.drawText((w - p.fontMetrics().horizontalAdvance(self.xlabel)) // 2, h - 6, self.xlabel)
        if self.exact is not None:
            pen = QPen(QColor("#222"), 1.6, Qt.DashLine)
            p.setPen(pen)
            p.drawPolyline(QPolygonF([QPointF(X(a), Y(c)) for a, c in zip(*self.exact)]))
        x = l + 4
        for i, (name, xx, yy) in enumerate(self.curves):
            # solvers that agree lie on top of each other: the earlier ones drawn wider, so every colour shows
            col = QColor(self.COLORS[i % len(self.COLORS)])
            p.setPen(QPen(col, max(3.4 - 1.0 * i, 1.2)))
            if len(xx) >= 2:
                p.drawPolyline(QPolygonF([QPointF(X(a), Y(c)) for a, c in zip(xx, yy)]))
            p.setBrush(col)
            rad = max(4.6 - 1.2 * i, 2.0)
            for a, c in zip(xx, yy):
                p.drawEllipse(QPointF(X(a), Y(c)), rad, rad)
            p.setBrush(Qt.NoBrush)
            p.drawText(x, tp - 7, name)
            x += 12 + p.fontMetrics().horizontalAdvance(name)
        if self.exact is not None:
            p.setPen(QPen(QColor("#222"), 1.6, Qt.DashLine))
            p.drawLine(x, tp - 11, x + 22, tp - 11)
            p.setPen(QColor("#222"))
            p.drawText(x + 26, tp - 7, "exact (Irwin, infinite body)")
            x += 30 + p.fontMetrics().horizontalAdvance("exact (Irwin, infinite body)")
        p.setPen(QColor("#333"))
        p.drawText(x + 8, tp - 7, "K_I [MPa√m]")
        p.end()


class PrestressPanel(Panel):
    """Frequency study: include the stiffening / softening effect of the applied loads."""

    def __init__(self, ws):
        super().__init__("Pre-stress (loaded part)", "load", ws)
        st = ws.study
        self.on = QCheckBox("Include the effect of the loads on the natural frequencies")
        self.on.setChecked(bool(st.prestress))
        self.body.addWidget(self.on)
        lab = QLabel("<span style='color:#555'>A loaded part vibrates differently: tension raises the frequencies "
                     "(a tightened string), compression lowers them (zero at the buckling load). With this on, the "
                     "study first solves the static case under the External Loads and adds the resulting stress "
                     "stiffness before computing the modes. Solvers: scikit-fem and FEniCSx.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def apply(self):
        self.main.study.prestress = self.on.isChecked()


# can the pressure of a Flow study be relied on (pfield.verdict_of)?
FLOW_COLOUR = {"ok": "#1e7d32", "open": "#b26a00", "bad": "#c62828", "unconverged": "#c62828"}


class FlowPressurePanel(Panel):
    """Fluid pressure from a finished Flow study, applied to chosen faces of the part (one-way flow -> structure)."""
    wants_faces = True

    def __init__(self, ws):
        super().__init__("Pressure from a Flow study", "velocity", ws)
        st = ws.study
        old = next((l for l in st.loads if l.kind == "pressure_field"), None)
        src = st.pfield_src if st.pfield_src.get("kind") == "flow" else {}
        f = self._form = self.group("Flow result")
        self.dir = QLineEdit(src.get("dir", ""))
        b = QPushButton("Browse...")
        b.clicked.connect(self._browse)
        row = QHBoxLayout()
        row.addWidget(self.dir, 1)
        row.addWidget(b)
        wd = QWidget()
        wd.setLayout(row)
        f.addRow("Flow study folder", wd)
        # What the Flow study says about itself: its fluid, its verdict, what the load does not contain. The density is
        # read there; the field is shown only when the folder does not say (until 2026-12-25 it stood at 998 kg/m³
        # whatever had been solved, and the load of an air flow came out 829 times too large)
        self.info = QLabel()
        self.info.setWordWrap(True)
        f.addRow(self.info)
        self.rho = dspin(float(src.get("rho") or 0.0), 0.0, 1e6, 3, "kg/m³", 1.0)
        self.rho.setToolTip("The density the Flow study was solved with. Its pressure is stored divided by that "
                            "number.")
        f.addRow("Fluid density", self.rho)
        self.p_out = dspin(101325.0 if src.get("p_ref") is None else float(src["p_ref"]), 0.0, 1e10, 0, "Pa", 1000.0)
        self.p_out.setToolTip("Absolute pressure on the side of the wall that the gas does not touch: 101325 Pa for "
                              "the open air, 0 for vacuum. Only the difference bends and stretches the wall.")
        self._p_typed = src.get("p_ref") is not None
        self.p_out.valueChanged.connect(lambda _v: setattr(self, "_p_typed", True))
        f.addRow("Pressure outside", self.p_out)
        self.scale = dspin(old.value if old else 1.0, -1e6, 1e6, 4, "x", 0.1)
        self.scale.setToolTip("1 = the pressure as the Flow study gives it. With 2 every stress and deflection "
                              "doubles.")
        f.addRow("Scale factor", self.scale)
        self.add_faces(old.faces if old else [], "Wetted faces (where the fluid presses on the part)")
        lab = QLabel("<span style='color:#555'>The pressure that the Flow study found on its walls is put on the "
                     "selected faces, pushing into the part. The part must stand in the same place, in the same units, "
                     "as in the Flow study; that is checked. Solvers: scikit-fem, CalculiX, FEniCSx.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        fs = st.fsi or {}
        tw = self.group("Two-way coupling (optional): the deflection changes the flow")
        self.two = QCheckBox("Re-run the flow on the deformed wall until it stops changing")
        self.two.setChecked(bool(fs.get("flow_project")))
        tw.addRow(self.two)
        self.proj = QLineEdit(fs.get("flow_project", ""))
        bp = QPushButton("Browse...")
        bp.clicked.connect(self._browse_proj)
        rowp = QHBoxLayout()
        rowp.addWidget(self.proj, 1)
        rowp.addWidget(bp)
        wp = QWidget()
        wp.setLayout(rowp)
        tw.addRow("Flow study file (.flow)", wp)
        self.it = dspin(float(fs.get("iterations", 8)), 1, 40, 0, "", 1)
        self.it.setToolTip("If the wall has not come to rest by then, the result is marked NOT CONVERGED.")
        self.relax = dspin(float(fs.get("relax", 0.7)), 0.05, 1.0, 2, "", 0.05)
        self.relax.setToolTip("How much of each new deflection is taken over: 1 = all of it. Smaller is steadier, and "
                              "slower.")
        self.ctol = dspin(float(fs.get("tol", 0.01)) * 100, 0.001, 50, 3, "%", 0.5)
        tw.addRow("Most iterations", self.it)
        tw.addRow("Relaxation factor", self.relax)
        tw.addRow("Stop when the wall moves less than", self.ctol)
        self.hist = QPlainTextEdit()
        self.hist.setPlaceholderText("optional - coupling over time: one line per instant, time in s and the "
                                     "inlet factor, e.g.  10  1.5")
        self.hist.setFixedHeight(80)
        self.hist.setPlainText(chr(10).join(f"{t:g}  {x:g}" for t, x in (fs.get("history") or [])))
        tw.addRow("Inlet history over time", self.hist)
        tl = QLabel("<span style='color:#555'>For parts that bend or widen so much that the flow changes (a soft hose, "
                    "a thin plate). The flow is run again on the deformed wall, then the part again under the new "
                    "pressure, until the wall comes to rest. Every round is a complete flow run, so this takes long; the "
                    "folder above is not needed. If the rounds swing to and fro, lower the relaxation factor. At the end "
                    "SU2 solves the flow on the deformed wall once more as a check.<br>It gives the state of rest: no "
                    "vibration, no flutter, no pressure waves. For liquids and slow air, not for gas studies. An inlet "
                    "history is solved as a row of such states; one that changes too fast for that is refused.</span>")
        tl.setWordWrap(True)
        self.body.addWidget(tl)
        # what was typed belongs to the folder it was typed for: another one starts afresh
        self.dir.textChanged.connect(lambda t, old_dir=str(src.get("dir") or ""): self._other_folder(
            src if t.strip() == old_dir else {}))
        for sig in (self.dir.textChanged, self.proj.textChanged, self.two.toggled, self.rho.valueChanged,
                    self.p_out.valueChanged):
            sig.connect(self._show_flow)
        self._show_flow()

    def _other_folder(self, src):
        """Density and outside pressure of the folder now chosen: as stored with it, else not typed yet."""
        for w, v in ((self.rho, float(src.get("rho") or 0.0)),
                     (self.p_out, 101325.0 if src.get("p_ref") is None else float(src["p_ref"]))):
            w.blockSignals(True)
            w.setValue(v)
            w.blockSignals(False)
        self._p_typed = src.get("p_ref") is not None

    def _record(self):
        """(what is known about the chosen flow or None, what is missing): from the file (two-way) or the folder."""
        from ..modules.structural import pfield
        if self.two.isChecked():
            st = pfield._dict(pfield._text(self.proj.text().strip())).get("study")
            return (pfield.flow_record("", setup=st), "") if st else (None, "Choose the Flow study file (.flow) below.")
        d = self.dir.text().strip()
        if not d:
            return None, "Choose the results folder of a Flow study that has been run."
        try:
            pfield.flow_volume_file(d)
        except RuntimeError:
            return None, "There is no flow result in this folder. Run the Flow study, then choose its results folder."
        return pfield.flow_record(d), ""

    def _show_flow(self, *_a):
        from ..modules.structural import pfield
        rec, missing = self._record()
        gas = bool(rec and rec["gas"])
        if gas and not self._p_typed:
            self.p_out.blockSignals(True)
            self.p_out.setValue(pfield.other_side(rec, {}))
            self.p_out.blockSignals(False)
        self._form.setRowVisible(self.rho, bool(rec) and not gas and not rec["density"])
        self._form.setRowVisible(self.p_out, gas and not self.two.isChecked())
        if rec is None:
            self.info.setText(f"<span style='color:#7a4b00'>{missing}</span>")
            return
        import html as _html
        if gas and self.two.isChecked():
            from ..modules.structural import fsi
            self.info.setText(f"<span style='color:#c62828'>{_html.escape(fsi.NO_GAS)}</span>")
            return
        head = ""
        if not self.two.isChecked():
            level, why = pfield.verdict_of(rec)
            head = f"<b style='color:{FLOW_COLOUR[level]}'>{_html.escape(why)}</b><br>"
        said = pfield.facts(rec, {"rho": self.rho.value(), "p_ref": self.p_out.value()})
        if not gas and not (rec["density"] or self.rho.value() > 0):
            said.insert(0, "The folder does not say which fluid was solved: type the density of that Flow study below.")
        self.info.setText("<span style='color:#333'>" + head + "<br>".join("&bull; " + _html.escape(t) for t in said) +
                          "</span>")

    def _browse(self):
        from PySide6.QtWidgets import QFileDialog
        d = QFileDialog.getExistingDirectory(self, "Flow study folder", self.dir.text() or os.path.expanduser("~"))
        if d:
            self.dir.setText(d)

    def _browse_proj(self):
        from PySide6.QtWidgets import QFileDialog
        p, _ = QFileDialog.getOpenFileName(self, "Flow study file", self.proj.text() or os.path.expanduser("~"),
                                           "FlowStudio (*.flow)")
        if p:
            self.proj.setText(p)

    def apply(self):
        from ..modules.structural import pfield, fsi
        faces = list(self.faces.faces) if self.faces else []
        if not faces:
            raise ValueError("Select at least one wetted face.")
        st = self.main.study
        if self.two.isChecked():
            if st.type != "static":
                raise ValueError("Two-way coupling is available in Static studies.")
            if abs(self.scale.value() - 1.0) > 1e-9:
                raise ValueError(fsi.SCALE_ONE)
            new = {"flow_project": self.proj.text().strip(), "iterations": int(self.it.value()),
                   "relax": self.relax.value(), "tol": self.ctol.value() / 100.0}
            hist = []
            for n_, line in enumerate(self.hist.toPlainText().splitlines(), 1):
                parts = line.replace(",", " ").replace(";", " ").split()
                if not parts:
                    continue
                try:
                    t_, x_ = float(parts[0]), float(parts[1])
                except (ValueError, IndexError):
                    raise ValueError(f"Inlet history, line {n_} ('{line.strip()}'): give a time in s and a factor, "
                                     "e.g. 10  1.5") from None
                hist.append([t_, x_])
            if hist:
                new["history"] = hist
            if not new["flow_project"]:
                raise ValueError("Two-way coupling: choose the Flow study file (.flow).")

            class _S:
                pass
            probe = _S()
            probe.fsi = new
            fsi.settings(probe)                                # raises with the reason when something is wrong
            st.fsi = new
            st.pfield_src = {"kind": "flow", "dir": self.dir.text().strip()}
            st.loads = [l for l in st.loads if l.kind != "pressure_field"]
            st.loads.append(sm.Load("pressure_field", faces, self.scale.value(), [0, 0, -1], "Pressure from Flow study"))
            return
        if self.scale.value() == 0:
            raise ValueError("With the scale factor 0 there is no load. Use 1 for the pressure as the Flow study gives "
                             "it.")
        rec, missing = self._record()
        if rec is None:
            raise ValueError(missing)
        src = {"kind": "flow", "dir": self.dir.text().strip()}
        if rec["gas"]:
            src["p_ref"] = self.p_out.value()
        elif rec["density"] or self.rho.value() > 0:
            src["rho"] = float(rec["density"] or self.rho.value())
        load = sm.Load("pressure_field", faces, self.scale.value(), [0, 0, -1], "Pressure from Flow study")
        t = self.main.tess
        bad = pfield.issues(sm.StructStudy(loads=[load], pfield_src=src),
                            t.nodes[t.face_nodes(faces)] if t is not None else None)
        if bad:
            raise ValueError(bad[0])
        st.fsi = {}
        st.pfield_src = src
        st.loads = [l for l in st.loads if l.kind != "pressure_field"] + [load]


class CreepPanel(Panel):
    """Creep study: the loads go on at t = 0 and stay; the part creeps by Norton's law at one temperature."""

    def __init__(self, ws):
        super().__init__("Creep (Norton)", "graph", ws)
        st = ws.study
        g = self.group("Time and temperature")
        self.hours = dspin(st.creep_hours, 1e-6, 1e7, 4, "h", 10)
        self.temp = dspin(st.creep_T, -273.15, 3000, 1, "°C", 10)
        self.E = dspin(st.creep_E, 0.0, 1000.0, 2, "GPa", 5)
        self.E.setSpecialValueText("as at room temperature")
        self.E.setToolTip("Hot metal is softer. The library's creep laws bring their own value; 0 takes the "
                          "material's.")
        g.addRow("Hold the loads for", self.hours)
        g.addRow("Temperature (whole part)", self.temp)
        g.addRow("Stiffness E at this temperature", self.E)
        m = self.group("Creep law: rate = A q^n t^m per hour (q = von Mises stress in MPa, t in hours)")
        self.A = QLineEdit(f"{st.creep_A:.6g}")
        self.n = dspin(st.creep_n, 1, 30, 4, "", 0.1)
        self.m = dspin(st.creep_m, -0.99, 5, 4, "", 0.05)
        m.addRow("A", self.A)
        m.addRow("n (stress exponent)", self.n)
        m.addRow("m (time exponent, 0 = steady creep)", self.m)
        self.lib = QPushButton(icon("material"), "  Use the material's published creep law at this temperature")
        self.lib.clicked.connect(self._library)
        m.addRow(self.lib)
        self.src = QLabel("")
        self.src.setWordWrap(True)
        m.addRow(self.src)
        lab = QLabel("<span style='color:#555'>The library has creep laws for 316 stainless (550 °C, up to 8,000 h), "
                     "6061-T6 aluminium (200 to 350 °C, up to 3 h) and 1018 / 1020 steel (350 to 650 °C, up to 4 h, "
                     "measured on a similar structural steel). For another metal enter A, n and m from a test or a "
                     "data sheet. Parts that touch are solved as one piece.<br>Not in this study: yielding, a part "
                     "that gets thinner, the quick last stage before it breaks, buckling, and the growth of the part "
                     "when it gets hot. For 316 and 6061 the result says after how long plain test bars broke. "
                     "Solvers: scikit-fem and CalculiX.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        self._src = self._lib = None
        if st.creep_src in materials.CREEP_SRC.values():
            self._src, self._lib = st.creep_src, self._law()
        self._show_src(st.creep_src)
        # the library's law follows the temperature (2026-12-25: the constants of the old temperature stayed, with the
        # library's name on them)
        self.temp.valueChanged.connect(lambda *_a: self._library() if self._src and self._law() == self._lib else None)

    def _law(self):
        try:
            return float(self.A.text()), self.n.value(), self.m.value()
        except ValueError:
            return None

    def _show_src(self, src, warn=""):
        self.src.setText(("<span style='color:#333'>Source: " + src + "</span>" if src else "") +
                         (f"<br><span style='color:#b26a00'>{warn}</span>" if warn else ""))

    def _library(self):
        """The library's law for the temperature in the panel; nothing is filled in where it was not measured."""
        name = self.main.study.material.get("name", "?")
        c = materials.creep_law(name, self.temp.value())
        if c is None:
            self._show_src("", f"The library has no creep law for {name}. Enter A, n and m from a test or a data "
                               "sheet.")
            return
        if not c["inside"]:
            lo, hi = c["temps"]
            self._show_src("", f"The library's creep law for {name} was measured at " +
                           (f"{lo:g} °C only" if lo == hi else f"{lo:g} to {hi:g} °C") +
                           f", not at {self.temp.value():g} °C. Change the temperature, or enter A, n and m from "
                           f"tests at yours. {c['elsewhere']}")
            return
        self.A.setText(f"{c['A']:.6g}")
        self.n.setValue(c["n"])
        self.m.setValue(c["m"])
        self.E.setValue(c["E"])
        self._src = c["src"]
        # the law as the fields hold it: edited afterwards, it is the user's (review 2026-12-24: the library's
        # source stayed on values typed over it)
        self._lib = self._law()
        lo, hi = c["stress"]
        self._show_src(c["src"] + f"<br>Measured at {lo:.0f} to {hi:.0f} MPa, in tests of up to {c['hours']:,.0f} h.")

    def apply(self):
        st = self.main.study
        try:
            A = float(self.A.text())
        except ValueError:
            raise ValueError("A must be a number (for example 3.125e-14).")
        if not (math.isfinite(A) and A > 0):
            raise ValueError("A must be a positive number (for example 3.125e-14).")
        vals = (A, self.n.value(), self.m.value())
        if self._src and vals == self._lib:
            st.creep_src = self._src
        elif vals != (st.creep_A, st.creep_n, st.creep_m):
            st.creep_src = "entered by the user"
        st.creep_A, st.creep_n, st.creep_m = A, self.n.value(), self.m.value()
        st.creep_hours, st.creep_T, st.creep_E = self.hours.value(), self.temp.value(), self.E.value()


class TransientPanel(Panel):
    """Thermal study over time: heating / cooling from a uniform initial temperature."""

    def __init__(self, ws):
        super().__init__("Transient (temperature over time)", "graph", ws)
        st = ws.study
        self.on = QCheckBox("Solve the temperature over time (otherwise: final steady state)")
        self.on.setChecked(bool(st.transient))
        self.body.addWidget(self.on)
        f = self.group("Time")
        self.tend = dspin(st.t_end, 1e-6, 1e9, 3, "s", 10)
        self.nst = dspin(st.n_steps, 1, 100000, 0, "", 10)
        f.addRow("Duration", self.tend)
        f.addRow("Time steps", self.nst)
        g = self.group("Start and material")
        self.t0 = dspin(st.t_init, -273.15, 1e5, 2, "°C", 5)
        self.cp = dspin(st.cp, 1e-3, 1e6, 2, "J/kg·K", 10)
        g.addRow("Initial temperature (whole part)", self.t0)
        g.addRow("Specific heat", self.cp)
        m = self.group("Melting and solidification")
        self.pc = QCheckBox("Include the latent heat (computes how much melts or freezes)")
        self.pc.setChecked(bool(getattr(st, "phase_change", False)))
        self.pc.setToolTip("Enthalpy method: between the solidus and the liquidus the material takes (or gives back) "
                           "its latent heat of fusion, so melting takes the time it really takes and the liquid "
                           "fraction is computed. Solved by scikit-fem and FEniCSx (CalculiX has no latent heat).")
        m.addRow(self.pc)
        self.pc_lab = QLabel("")
        self.pc_lab.setWordWrap(True)
        m.addRow(self.pc_lab)
        self.info = QLabel("")
        self.info.setWordWrap(True)
        self.body.addWidget(self.info)
        cps = materials.CP.get(st.material.get("name", ""))
        own = (f"{st.material.get('name')}: {cps[0]:g} J/kg·K ({cps[1]}), set when the material was applied. "
               if cps else "")
        lab = QLabel(f"<span style='color:#555'>{own}Typical specific heat: steel 460-500, aluminium 900, copper 385, "
                     "plastics 1200-2000, water 4180 J/kg·K. It is held constant (real metals need more heat per "
                     "degree when hot). Bodies with their own material use that material's value. The density "
                     "comes from the material. Thermal loads act from t = 0. Solvers: scikit-fem, CalculiX, FEniCSx "
                     "(all backward Euler); with latent heat scikit-fem and FEniCSx. More time steps = more accurate "
                     "history.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        for w_ in (self.tend, self.nst, self.cp):
            w_.valueChanged.connect(self._info)
        self.pc.toggled.connect(lambda *_a: self._pc_info())
        self._info()
        self._pc_info()

    def _bodies(self):
        t = self.main.tess
        return [int(b) for b in t.bodies] if t is not None and len(t.bodies) else [0]

    def _pc_info(self):
        """The melting data each body would use, with its source - or why it cannot melt."""
        st = self.main.study
        rows = []
        for b in self._bodies():
            mat = sm.body_material(st, b)
            pd = sm.phase_data(st, mat)
            nm = mat.get("name", "?")
            if pd:
                rows.append(f"<b>{nm}</b>: melts {pd[0]:g} - {pd[1]:g} °C, latent heat {pd[2] / 1000:g} kJ/kg "
                            f"({pd[3]})")
            else:
                rows.append(f"<b>{nm}</b>: no melting data (amorphous plastics and glass soften rather than melt; "
                            "other materials need a solidus, liquidus and latent heat)")
        self.pc_lab.setText("<span style='color:#333'>" + "<br>".join(dict.fromkeys(rows)) + "</span>")
        self.pc_lab.setVisible(self.pc.isChecked())

    def _info(self, *_):
        st = self.main.study
        try:
            alpha = st.conductivity / (st.material["density"] * self.cp.value())          # m^2/s
            bb = self.main.tess.nodes.max(0) - self.main.tess.nodes.min(0)
            Lc = float(sorted(bb)[1]) / 1000.0
            tau = Lc ** 2 / (alpha * 9.87)
            self.info.setText(f"<b>Diffusivity</b> {alpha * 1e6:.3g} mm²/s. A {Lc * 1000:.3g} mm section equalises in "
                              f"roughly {tau:.3g} s (thermal time constant); step = {self.tend.value() / max(self.nst.value(), 1):.3g} s.")
        except Exception:  # noqa: BLE001
            self.info.setText("")

    def apply(self):
        st = self.main.study
        if self.pc.isChecked():
            if not self.on.isChecked():
                raise ValueError("Melting needs the temperature over time: tick 'Solve the temperature over time'.")
            bad = sm.unknown_phase(st, self._bodies())
            if bad:
                raise ValueError("No melting data for " + ", ".join(sorted({n for _b, n in bad})) + ". Give the body a "
                                 "material that melts (a metal or a semi-crystalline plastic from the library), or "
                                 "switch the latent heat off.")
        st.transient, st.t_end, st.n_steps = self.on.isChecked(), self.tend.value(), int(self.nst.value())
        st.t_init, st.cp = self.t0.value(), self.cp.value()
        st.phase_change = self.pc.isChecked()


class ConductionPanel(Panel):
    def __init__(self, ws):
        st = ws.study
        super().__init__("Thermal conductivity" if st.type == "thermal" else "Electrical properties", "settings", ws)
        f = self.group("Material property")
        if st.type == "thermal":
            self.k = dspin(st.conductivity, 1e-6, 1e5, 4, "W/m·K", 1.0)
            f.addRow("Conductivity", self.k)
            kk = float(st.material.get("k_wmk", 0) or 0)
            note = (f"The selected material lists {kk:g} W/m·K." if kk > 0 else
                    "The selected material has no conductivity in its source - enter one.")
            lab = QLabel(f"<span style='color:#555'>{note}</span>")
            lab.setWordWrap(True)
            self.body.addWidget(lab)
        else:
            self.mode = QComboBox()
            self.mode.addItem("DC current flow (resistance)", "dc")
            self.mode.addItem("Electrostatics (capacitance)", "electrostatic")
            self.mode.addItem("Magnetic circuit (reluctance; flux stays in the core)", "magnetic")
            self.mode.setCurrentIndex(max(self.mode.findData(st.elec_mode), 0))
            f.addRow("Analysis", self.mode)
            self.sig = dspin(st.sigma, 1e-12, 1e12, 6, "S/m", 1e6)
            f.addRow("Electrical conductivity", self.sig)
            self.eps = dspin(st.eps_r, 1.0, 1e6, 4, "", 0.5)
            f.addRow("Relative permittivity", self.eps)
            self.mu = dspin(st.mu_part, 1.0, 1e7, 2, "", 100)
            f.addRow("Relative permeability (core)", self.mu)
            self._form = f
            self.mode.currentIndexChanged.connect(lambda *_a: self._mode_rows())
            self._mode_rows()
            lab = QLabel("<span style='color:#555'>Copper 5.8e7 S/m, aluminium 3.5e7, stainless 1.4e6, "
                         "graphite ~1e5. Electrostatics: the part is the dielectric between electrode faces "
                         "(other faces: no flux leaves). Magnetic circuit: 'Voltage' = magnetomotive force (A-turns) on "
                         "the pole faces, 'Current' = flux / mu0; no leakage into the air is modelled (valid when "
                         "mu_r >> 1 and there is no air gap). Solved by every thermal solver (same equation).</span>")
            lab.setWordWrap(True)
            self.body.addWidget(lab)

    def _mode_rows(self):
        """Only the property the chosen analysis uses (COMSOL / Ansys: electrostatics never asks for a conductivity,
        current flow never for a permittivity)."""
        mode = self.mode.currentData()
        for w, on in ((self.sig, mode == "dc"), (self.eps, mode == "electrostatic"), (self.mu, mode == "magnetic")):
            w.setVisible(on)
            lab = self._form.labelForField(w)
            if lab is not None:
                lab.setVisible(on)

    def apply(self):
        st = self.main.study
        if st.type == "thermal":
            st.conductivity = self.k.value()
        else:
            st.elec_mode, st.sigma, st.eps_r = self.mode.currentData(), self.sig.value(), self.eps.value()
            st.mu_part = self.mu.value()


class NewStructDialog(QDialog):
    def __init__(self, parent, stype="static"):
        super().__init__(parent)
        self.setWindowTitle("New Structural Study")
        lay = QFormLayout(self)
        # (rstrip: "Shells: thin parts ..." gave the name "Shells: 1" - review 2026-12-24)
        self.name = QLineEdit(sm.STUDY_TYPES[stype].split(" ")[0].rstrip(":") + " 1")
        lay.addRow("Name", self.name)
        self.type = QComboBox()
        for k, v in sm.STUDY_TYPES.items():
            self.type.addItem(icon(TYPE_ICON[k]), v, k)
        self.type.setCurrentIndex(self.type.findData(stype))
        lay.addRow("Type", self.type)
        self.src = QComboBox()
        for k, v in (("file", "CAD file (STEP, IGES, BREP, STL)"), ("box", "Box"), ("cylinder", "Cylinder"),
                     ("tube", "Tube")):
            self.src.addItem(v, k)
        lay.addRow("Geometry", self.src)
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
        self.dims = QLineEdit("100, 20, 10")
        lay.addRow("Dimensions (mm)", self.dims)
        lay.addRow(QLabel("<span style='color:#555'>Box: X, Y, Z. Cylinder: radius, height. "
                          "Tube: outer radius, inner radius, height.</span>"))
        bb = QDialogButtonBox(QDialogButtonBox.Ok | QDialogButtonBox.Cancel)
        bb.accepted.connect(self._ok)
        bb.rejected.connect(self.reject)
        lay.addRow(bb)
        self.study = None

    def _browse(self):
        p, _ = QFileDialog.getOpenFileName(self, "Geometry", os.path.expanduser("~"),
                                           "CAD (*.step *.stp *.iges *.igs *.brep *.stl);;STEP (*.step *.stp);;IGES (*.iges *.igs);;BREP (*.brep);;STL (*.stl)")
        if p:
            self.path.setText(p)
            self.src.setCurrentIndex(0)

    def _ok(self):
        k = self.src.currentData()
        try:
            vals = [float(x) for x in self.dims.text().replace(";", ",").split(",") if x.strip()]
        except ValueError:
            vals = []
        if k == "file":
            cad = chosen_file(self, self.path, self.unit)
            if cad is None:
                return
            geo = {"kind": "file", "path": cad, "dims": {}, "scale_to_mm": self.unit.scale(), "source": self.path.text(),
                   "fragment": True}
        else:
            need = {"box": ("x", "y", "z"), "cylinder": ("r", "h"), "tube": ("ro", "ri", "h")}[k]
            from ..core import dims
            bad = dims.problem(k, vals)       # (zero, negative and 1e308 mm were accepted until 2026-12-23)
            if bad:
                QMessageBox.warning(self, "New study", bad)
                return
            geo = {"kind": k, "path": "", "dims": dict(zip(need, vals)), "scale_to_mm": 1.0}
        st = sm.StructStudy(name=self.name.text().strip() or "Study", type=self.type.currentData(),
                            material=materials.get(materials.DEFAULT).to_dict())
        # the study's conductivity, expansion and specific heat are those of its material (sourced in the library)
        if float(st.material.get("k_wmk") or 0) > 0:
            st.conductivity = float(st.material["k_wmk"])
        if float(st.material.get("alpha") or 0) > 0:
            st.alpha = float(st.material["alpha"])
        if float(st.material.get("cp") or 0) > 0:
            st.cp = float(st.material["cp"])
        self.study, self.geometry = st, geo
        self.accept()


# ---------------------------------------------------------------------------- workspace
class StructuralWorkspace(QMainWindow):
    """One structural study (one tab of the SolverStudio window)."""
    title_changed = Signal(str)

    def __init__(self, study: sm.StructStudy, geometry: dict, workdir: str):
        super().__init__()
        self.study, self.geometry, self.workdir = study, geometry, workdir
        self.tess = None
        self.results = []           # list[StructResult]
        self.verdict = None
        self.convergence = None                  # result of the last mesh convergence check
        self.adapt_info = None                   # history of the last adaptive-refinement run
        self.remarks = []                        # what the results do not say by themselves: [(level, sentence)]
        self.mesh = None
        self.disabled = set()
        self.panel = None
        self.results_panel = None
        self._guard = None                       # the run going on (RunGuard), None when idle
        self._dlg = None
        self.run_status = None                   # None (not run) | running | done | failed | stopped
        self.bridge = _Bridge()
        self.bridge.tess.connect(self._tess_done)
        self.bridge.tess_gen.connect(self._tess_gen_done)
        self.bridge.done.connect(self._run_done)
        self.viewer = Viewer(self)
        self.viewer.sig.face_clicked.connect(self._face)
        self.tree = QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.setIconSize(QSize(20, 20))
        self.tree.itemDoubleClicked.connect(self._edit_item)
        self.tree.itemClicked.connect(self._tree_click)
        self.tree.setContextMenuPolicy(Qt.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(self._tree_menu)
        self.left = QStackedWidget()
        self.left.addWidget(self.tree)
        sp = QSplitter()
        sp.addWidget(self.left)
        sp.addWidget(self.viewer.make_pane())
        sp.setSizes([380, 1100])
        self.setCentralWidget(sp)
        self._toolbar()
        self._tree()
        os.makedirs(workdir, exist_ok=True)
        threading.Thread(target=self._load_geo, daemon=True).start()

    # ------------------------------------------------------------------ ui
    def _toolbar(self):
        tb = QToolBar()
        tb.setIconSize(QSize(32, 32))
        tb.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
        tb.setMovable(False)
        self.addToolBar(tb)

        def act(text, ic, slot):
            a = QAction(icon(ic), text, self)
            a.triggered.connect(slot)
            tb.addAction(a)
            return a
        if self.study.type == "em_cavity":
            act("Cavity", "settings", lambda: self.show_panel(CavityPanel(self)))
        elif self.study.type in ("acoustic", "acoustic_harm"):
            act("Fluid", "velocity", lambda: self.show_panel(AcousticPanel(self)))
            act("Open Faces" if self.study.type == "acoustic" else "Open / Anechoic", "fixture",
                lambda: self.show_panel(FixturePanel(self)))
        elif self.study.type == "vibroacoustic":
            from .vibro_gui import VibroPanel, PlatePanel
            act("Apply Material", "material", self.edit_material)
            act("Fluid", "velocity", lambda: self.show_panel(VibroPanel(self)))
            act("Plate", "material", lambda: self.show_panel(PlatePanel(self)))
        elif self.study.type == "manufacturing":
            from .mfg_gui import ProcessPanel
            act("Apply Material", "material", self.edit_material)
            act("Process", "graph", lambda: self.show_panel(ProcessPanel(self)))
        elif self.study.type == "shell":
            # the Shell Faces panel has a button too (preflight names it; it was reachable only from the tree -
            # review 2026-12-24)
            from .shell_gui import ShellPanel
            act("Apply Material", "material", self.edit_material)
            act("Shell Faces", "material", lambda: self.show_panel(ShellPanel(self)))
        else:
            act("Apply Material", "material", self.edit_material)
        if self.study.type not in ("thermal", "acoustic", "acoustic_harm", "em_cavity", "electric"):
            act("Fixtures", "fixture", lambda: self.show_panel(FixturePanel(self)))
        if self.study.type == "thermal_stress":
            act("Thermal Properties", "settings", lambda: self.show_panel(ExpansionPanel(self)))
        if self.study.type == "piezo":
            act("Piezo Material", "material", lambda: self.show_panel(PiezoPanel(self)))
        if self.study.type == "frequency":
            act("Pre-stress", "load", lambda: self.show_panel(PrestressPanel(self)))
        if self.study.type == "thermal":
            act("Transient", "graph", lambda: self.show_panel(TransientPanel(self)))
        if self.study.type == "dynamic":
            act("Dynamics", "graph", lambda: self.show_panel(DynamicsPanel(self)))
        if self.study.type == "harmonic":
            act("Harmonic", "graph", lambda: self.show_panel(HarmonicPanel(self)))
        if self.study.type == "shock":
            act("Response Spectrum", "graph", lambda: self.show_panel(ShockPanel(self)))
        if self.study.type == "creep":
            act("Creep", "graph", lambda: self.show_panel(CreepPanel(self)))
        if self.study.type in ("static", "thermal_stress"):
            act("Flow Pressure", "velocity", lambda: self.show_panel(FlowPressurePanel(self)))
        if self.study.type in ("thermal", "electric"):
            act("Conductivity" if self.study.type == "thermal" else "Electrical", "settings",
                lambda: self.show_panel(ConductionPanel(self)))
        lb = QToolButton()
        lb.setVisible(self.study.type not in ("acoustic", "em_cavity", "shock"))
        lb.setText(_load_title(self.study))
        lb.setIcon(icon("load"))
        lb.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
        lb.setPopupMode(QToolButton.InstantPopup)
        m = QMenu(lb)
        for k, v in _load_types(self.study).items():
            m.addAction(v, lambda _=False, kk=k: self.show_panel(LoadPanel(self, None, kk)))
        lb.setMenu(m)
        if self.study.type not in ("acoustic", "em_cavity", "shock"):     # shock: the base motion is the load
            tb.addWidget(lb)
        if self.study.type in ("static", "frequency", "composite_damage") or (self.study.type == "fatigue" and
                                                                              self.study.ortho):       # (to switch it off)
            act("Composite", "material", lambda: self.show_panel(CompositePanel(self)))
        if self.study.type == "composite_damage":
            from .damage_gui import DamagePanel
            act("Damage", "graph", lambda: self.show_panel(DamagePanel(self)))
        if self.study.type in ("static", "frequency", "buckling", "thermal", "thermal_stress", "nonlinear", "fatigue",
                               "contact", "harmonic"):
            act("Connections", "contact", lambda: self.show_panel(ConnectionsPanel(self)))
        if self.study.type == "contact":
            act("Contact Pair", "contact", lambda: self.show_panel(ContactPanel(self)))
        if self.study.type == "static":
            act("Crack", "contact", lambda: self.show_panel(CrackPanel(self)))
        if self.study.type == "nonlinear":
            act("Nonlinear", "contact", lambda: self.show_panel(NonlinearPanel(self)))
        if self.study.type == "fatigue":
            act("Fatigue", "graph", lambda: self.show_panel(FatiguePanel(self)))
        act("Mesh", "mesh", lambda: self.show_panel(MeshPanel(self)))
        act("Solvers", "settings", lambda: self.show_panel(SolverPanel(self)))
        tb.addSeparator()
        act("Run", "run", self.run)
        act("Results", "results", self.show_results)
        tb.addSeparator()
        tb.addAction(self.viewer.section_action(self))

    def _tree(self):
        t = self.tree
        t.clear()
        st = self.study
        root = QTreeWidgetItem(t, [f"{st.name} ({sm.STUDY_TYPES[st.type]})"])
        root.setIcon(0, icon(TYPE_ICON[st.type]))
        root.setData(0, Qt.UserRole, ("study", None))
        f = QFont()
        f.setBold(True)
        root.setFont(0, f)
        comp = bool(st.ortho) and st.type in solvers.ORTHO_TYPES
        if self.tess is not None and len(self.tess.bodies) > 1:
            # an assembly: every body with its material (its own, or the study's)
            parts = QTreeWidgetItem(root, ["Parts"])
            parts.setIcon(0, icon("material"))
            parts.setData(0, Qt.UserRole, ("material", None))
            for t_, n_ in zip(self.tess.bodies, self.tess.body_names):
                mb = sm.body_material(st, t_)
                bi = QTreeWidgetItem(parts, [f"{n_} ({'composite' if comp else mb.get('name', '?')})"])
                bi.setIcon(0, icon("body"))
                bi.setData(0, Qt.UserRole, ("body", int(t_)))
                bi.setToolTip(0, "Double-click (or right-click > Apply / Edit Material) to give this body its own "
                                 "material")
            show_remarks(parts, self.tess)
        else:
            it = QTreeWidgetItem(root, [f"Part ({'composite' if comp else st.material.get('name', '?')})"])
            it.setIcon(0, icon("material"))
            it.setData(0, Qt.UserRole, ("material", None))
            show_remarks(it, self.tess)
        if comp:
            # (until 2026-12-25 the tree showed only the material the composite replaces, e.g. steel)
            from ..modules.structural import laminate as _lam, ortho as _or
            it = QTreeWidgetItem(root, [_lam.summary(st)])
            it.setIcon(0, icon("material"))
            it.setData(0, Qt.UserRole, ("composite", None))
            it.setToolTip(0, f"This composite replaces the stiffness of the study material. {_or.density_text(st)} "
                             "Double-click to edit it.")
        if st.type == "dynamic":
            zt = math.sqrt(st.damp_alpha * st.damp_beta) * 100
            it = QTreeWidgetItem(root, [f"Dynamics: {st.dyn_func} load, {st.t_end * 1e3:g} ms in {st.n_steps} steps, "
                                        + (f"damping {zt:.3g} %" if zt else "undamped")])
            it.setIcon(0, icon("graph"))
            it.setData(0, Qt.UserRole, ("dynamics", None))
        if st.type == "harmonic":
            it = QTreeWidgetItem(root, [harmonic_summary(st)])
            it.setIcon(0, icon("graph"))
            it.setData(0, Qt.UserRole, ("harmonic", None))
        if st.type == "shock":
            it = QTreeWidgetItem(root, [shock_summary(st)])
            it.setIcon(0, icon("graph"))
            it.setData(0, Qt.UserRole, ("shock", None))
        if st.type == "shell":
            from . import shell_gui
            it = QTreeWidgetItem(root, [shell_gui.summary(st)])
            it.setIcon(0, icon("material"))
            it.setData(0, Qt.UserRole, ("shell", None))
        if st.type == "manufacturing":
            from . import mfg_gui
            it = QTreeWidgetItem(root, [mfg_gui.summary(st)])
            it.setIcon(0, icon("graph"))
            it.setData(0, Qt.UserRole, ("mfg", None))
        if st.type == "vibroacoustic":
            from . import vibro_gui
            from ..modules.structural import vibroacoustic as _va
            it = QTreeWidgetItem(root, [vibro_gui.summary(st)])
            it.setIcon(0, icon("velocity"))
            it.setData(0, Qt.UserRole, ("vibro", None))
            if self.tess is not None:
                fl_ = _va.fluid_bodies(st, self.tess)
                nm_ = dict(zip(self.tess.bodies, self.tess.body_names))
                it.setToolTip(0, "Fluid bodies: " + (", ".join(nm_.get(b, str(b)) for b in fl_) or "none"))
            pl = QTreeWidgetItem(root, ["Plates"])
            pl.setIcon(0, icon("material"))
            pl.setData(0, Qt.UserRole, ("plates", None))
            for i_, p_ in enumerate(_va.settings(st)["plates"]):
                c_ = QTreeWidgetItem(pl, [f"Plate {i_ + 1}: {float(p_.get('thickness', 0)):g} mm, "
                                          f"{_va.EDGES.get(p_.get('edge', 'simply'), '?').split(' (')[0].lower()} "
                                          f"({len(p_.get('faces', []))} faces)"])
                c_.setIcon(0, icon("material"))
                c_.setData(0, Qt.UserRole, ("plate", i_))
        if st.type == "composite_damage":
            from ..modules.structural import composite_damage as _cd
            it = QTreeWidgetItem(root, [_cd.summary(st)])
            it.setIcon(0, icon("graph"))
            it.setData(0, Qt.UserRole, ("damage", None))
        if st.type == "fatigue":
            from ..modules.structural import fatigue as _ft
            it = QTreeWidgetItem(root, [_ft.summary(st)])
            it.setIcon(0, icon("graph"))
            it.setData(0, Qt.UserRole, ("fatigue", None))
        if st.type == "creep":
            it = QTreeWidgetItem(root, [f"Creep: {st.creep_hours:g} h at {st.creep_T:g} °C, rate {st.creep_A:.3g} "
                                        f"q^{st.creep_n:g}" + (f" t^{st.creep_m:g}" if st.creep_m else "")])
            it.setIcon(0, icon("graph"))
            it.setData(0, Qt.UserRole, ("creep", None))
        if st.type == "thermal" and st.transient:
            it = QTreeWidgetItem(root, [f"Transient: {st.t_end:g} s in {st.n_steps} steps from {st.t_init:g} °C, "
                                        f"cp {st.cp:g} J/kg·K" + (", with latent heat (melting)"
                                                                  if getattr(st, "phase_change", False) else "")])
            it.setIcon(0, icon("graph"))
            it.setData(0, Qt.UserRole, ("transient", None))
        if st.type == "frequency" and st.prestress:
            it = QTreeWidgetItem(root, ["Pre-stress: the loads' stress stiffening is included"])
            it.setIcon(0, icon("load"))
            it.setData(0, Qt.UserRole, ("prestress", None))
        if st.type == "piezo":
            from ..modules.structural import piezo as _pz
            d33 = _pz.d_matrix(dict(_pz.PRESETS[_pz.DEFAULT], **(st.piezo or {})))[2, 2] * 1e12
            it = QTreeWidgetItem(root, [f"Piezo material: d33 {d33:.0f} pC/N, poling {[round(x, 3) for x in st.pz_dir]}, "
                                        f"temperature change {st.pz_dT:g} K"])
            it.setIcon(0, icon("material"))
            it.setData(0, Qt.UserRole, ("piezo", None))
        if st.type == "thermal_stress":
            it = QTreeWidgetItem(root, [f"Thermal: k {st.conductivity:g} W/m·K, expansion {st.alpha * 1e6:g}e-6 /K, "
                                        f"reference {st.t_ref:g} °C"])
            it.setIcon(0, icon("settings"))
            it.setData(0, Qt.UserRole, ("expansion", None))
            if multiphysics.is_twoway(st):
                try:
                    txt = multiphysics.summary(st)
                except ValueError as e:
                    txt = f"Two-way coupling: {e}"
                it = QTreeWidgetItem(root, [txt])
                it.setIcon(0, icon("graph"))
                it.setData(0, Qt.UserRole, ("expansion", None))
        # sheet-forming springback sets the strip's supports, its bend and its mesh itself (Process): Fixtures and
        # loads are listed only if some were added, marked as not used
        sb_ = st.type == "manufacturing" and (st.mfg or {}).get("process") in ("springback", "airbend")
        if st.type in ("thermal", "electric"):
            txt = (f"Thermal conductivity: {st.conductivity:g} W/m·K" if st.type == "thermal" else
                   f"Electrical conductivity: {st.sigma:g} S/m" if st.elec_mode == "dc" else
                   f"Relative permeability: {st.mu_part:g} (magnetic circuit)" if st.elec_mode == "magnetic" else
                   f"Relative permittivity: {st.eps_r:g}")
            it = QTreeWidgetItem(root, [txt])
            it.setIcon(0, icon("settings"))
            it.setData(0, Qt.UserRole, ("conduction", None))
        elif not sb_ or st.fixtures:
            fx = QTreeWidgetItem(root, ["Fixtures" + (" (not used: the forming process holds the sheet itself)" if sb_
                                                      else "")])
            fx.setIcon(0, icon("fixture"))
            fx.setData(0, Qt.UserRole, ("fixtures", None))
            for i, x in enumerate(st.fixtures):
                c = QTreeWidgetItem(fx, [f"{x.name or sm.FIXTURES[x.kind]} ({len(x.faces)} faces)"])
                c.setIcon(0, icon("fixture"))
                c.setData(0, Qt.UserRole, ("fixture", i))
        ld = None
        if not sb_ or st.loads:
            ld = QTreeWidgetItem(root, [_load_title(st) + (" (not used: the forming process bends the sheet)" if sb_
                                                           else "")])
            ld.setIcon(0, icon("load"))
            ld.setData(0, Qt.UserRole, ("loads", None))
        for i, x in enumerate(st.loads if ld is not None else []):
            u = LOAD_UNITS.get(x.kind, "")
            nm = (x.name or x.kind).split(" (")[0]          # "Force (total, N)" -> "Force": the unit follows the value
            c = QTreeWidgetItem(ld, [f"{nm} ({x.value:g}{' ' + u if u else ''}, {len(x.faces)} faces)"
                                     if x.faces else f"{nm} ({x.value:g}{' ' + u if u else ''})"])
            c.setIcon(0, icon("load"))
            c.setData(0, Qt.UserRole, ("load", i))
        if st.connections:
            nb = sum(1 for c in st.connections if c.get("type") == "bonded")
            nc = sum(1 for c in st.connections if c.get("type") == "contact")
            nr = sum(1 for c in st.connections if c.get("type") == "resistance")
            nf = len(st.connections) - nb - nc - nr
            if st.type == "thermal":
                txt = f"Connections ({nb} bonded, {nr} contact resistance, {nf} insulated)"
            else:
                txt = f"Connections ({nb} bonded, {nc} contact, {nf} free)"
            cn = QTreeWidgetItem(root, [txt])
            cn.setIcon(0, icon("contact"))
            cn.setData(0, Qt.UserRole, ("connections", None))
        if st.type == "contact":
            cp = QTreeWidgetItem(root, [f"Contact ({'frictionless' if st.friction <= 0 else f'friction {st.friction:g}'})"])
            cp.setIcon(0, icon("contact"))
            for i, x in enumerate(st.contact_pairs):
                c = QTreeWidgetItem(cp, [f"Pair {i + 1} ({len(x['slave'])} + {len(x['master'])} faces)"])
                c.setIcon(0, icon("contact"))
                c.setData(0, Qt.UserRole, ("contact", i))
        if st.type == "static" and st.crack:
            if st.crack.get("model") == "full":
                gsteps = (st.crack.get("growth") or {}).get("steps", 0)
                label = (f"Crack (full model, {st.crack.get('kind')} crack {st.crack.get('length', 0):g} mm"
                         + (f", {gsteps} growth steps" if gsteps else "") + ")")
            elif st.crack.get("model") == "embedded":
                c_ = st.crack
                gsteps = (c_.get("growth") or {}).get("steps", 0)
                pen = abs(float(c_.get("a", 0)) - float(c_.get("c", 0))) <= 1e-12 * max(float(c_.get("c", 0)), 1e-30)
                label = ("Crack (" + (f"penny-shaped, radius {float(c_['c']):g} mm" if pen else
                                      f"elliptical, semi-axes {float(c_['c']):g} x {float(c_['a']):g} mm")
                         + (f", {gsteps} growth steps" if gsteps else "") + ")")
            else:
                label = (f"Crack ({len(st.crack.get('faces', []))} crack + "
                         f"{len(st.crack.get('ligament', []))} ligament faces)")
            ck = QTreeWidgetItem(root, [label])
            ck.setIcon(0, icon("contact"))
            ck.setData(0, Qt.UserRole, ("crack", None))
        mesher_name = {"blended": "Blended curvature-based", "curvature": "Curvature-based", "standard": "Standard"}.get(
            getattr(st, "mesher", "blended"), "Blended curvature-based")
        if sb_ and (st.mfg or {}).get("process") == "airbend":
            # air bending: the sheet's own structured mesh, half of it in each solver (review 2026-12-24: the tree
            # showed the springback strip's numbers)
            try:
                from ..modules.manufacturing import airbend as _abm
                from ..modules.forming.vbend import sheet_mesh as _shm
                p_ = _abm.params(st)
                txt_ = (f"{len(_shm(p_)[1]):,} bricks in a plane-strain slice of half of it, {int(p_.n_t)} through "
                        "the thickness")
            except Exception:  # noqa: BLE001 - a set-up the Process panel has not checked yet
                txt_ = "set by the process"
            it = QTreeWidgetItem(root, [f"Mesh (the sheet's own: {txt_} - Process)"])
            it.setIcon(0, icon("mesh"))
            it.setData(0, Qt.UserRole, ("mfg", None))             # (set in the Process panel)
        elif sb_:
            from ..modules.manufacturing import springback as _sbm
            p_ = _sbm.params(st)
            n_ = _sbm.element_count(p_["L"], p_["t"], p_["nt"]) if min(p_["L"], p_["t"]) > 0 else 0
            it = QTreeWidgetItem(root, [f"Mesh (the strip's own: {n_:,} quadratic tetrahedra on half of it, "
                                        f"{p_['nt']} through the thickness - Process)"])
            it.setIcon(0, icon("mesh"))
            it.setData(0, Qt.UserRole, ("mfg", None))             # (set in the Process panel)
        else:
            it = QTreeWidgetItem(root, ["Mesh" + (f" ({self.mesh.summary()})" if self.mesh else
                                                  f" ({mesher_name}, " + (f"{st.mesh_size:g} mm" if st.mesh_size else
                                                                          "automatic size") + ")")])
            it.setIcon(0, icon("mesh"))
            it.setData(0, Qt.UserRole, ("mesh", None))
        avail =[n for n in solvers.available_for(st) if n not in self.disabled]
        txt = ", ".join(avail)
        if not avail:
            # a study type with its own solvers lists none until it is set up (available_for is [] while it has
            # issues): the installed ones, not "none installed" (review 2026-12-24)
            inst = self._own_solvers()
            txt = f"{', '.join(inst)} (once the study is set up)" if inst else "none installed"
        it = QTreeWidgetItem(root, [f"Solvers: {txt}"])
        it.setIcon(0, icon("settings"))
        it.setData(0, Qt.UserRole, ("solvers", None))
        stop = False
        if self.verdict and self.study.type == "creep":
            from ..modules.structural import creep
            stop = bool(creep.banner(getattr(self, "_st_run", None) or self.study, self.verdict[0], self.results, 0.0, ""))
        r = QTreeWidgetItem(root, ["Results" + (" - do not use yet (read why)" if stop else
                                                {"verified": " - VERIFIED", "disagree": " - UNVERIFIED (solvers disagree)",
                                                 "single": " - single solver (not cross-checked)",
                                                 "partial": " - partly cross-checked",
                                                 "flow": " - flow pressure not verified",
                                                 "unconverged": " - NOT CONVERGED (no solution)"}.get(
                                                     self.verdict[0], "") + (
                                                         {"stop": ", BUT IT CANNOT BE TRUE", "warn": ", with a warning"}.get(
                                                             next((lv for lv, _t in self.remarks if lv != "note"), ""), ""))
                                                if self.verdict else
                                                {"running": " (running...)", "stopped": " - stopped",
                                                 "failed": " - run failed"}.get(self.run_status, " (not run)"))])
        r.setIcon(0, icon("results"))
        r.setData(0, Qt.UserRole, ("results", None))
        t.expandAll()

    def _edit_item(self, item, _c=0):
        d = item.data(0, Qt.UserRole)
        if not d:
            return
        k, i = d
        if k == "material":
            self.edit_material()
        elif k == "body":
            self.edit_material(i)
        elif k == "conduction":
            self.show_panel(ConductionPanel(self))
        elif k == "composite":
            self.show_panel(CompositePanel(self))
        elif k == "expansion":
            self.show_panel(ExpansionPanel(self))
        elif k == "connections":
            self.show_panel(ConnectionsPanel(self))
        elif k == "piezo":
            self.show_panel(PiezoPanel(self))
        elif k == "prestress":
            self.show_panel(PrestressPanel(self))
        elif k == "transient":
            self.show_panel(TransientPanel(self))
        elif k == "creep":
            self.show_panel(CreepPanel(self))
        elif k == "fatigue":
            self.show_panel(FatiguePanel(self))
        elif k == "dynamics":
            self.show_panel(DynamicsPanel(self))
        elif k == "harmonic":
            self.show_panel(HarmonicPanel(self))
        elif k == "shock":
            self.show_panel(ShockPanel(self))
        elif k == "vibro":
            from .vibro_gui import VibroPanel
            self.show_panel(VibroPanel(self))
        elif k == "damage":
            from .damage_gui import DamagePanel
            self.show_panel(DamagePanel(self))
        elif k == "mfg":
            from .mfg_gui import ProcessPanel
            self.show_panel(ProcessPanel(self))
        elif k == "shell":
            from .shell_gui import ShellPanel
            self.show_panel(ShellPanel(self))
        elif k in ("plate", "plates"):
            from .vibro_gui import PlatePanel
            self.show_panel(PlatePanel(self, i))
        elif k == "contact":
            self.show_panel(ContactPanel(self, i))
        elif k == "crack":
            self.show_panel(CrackPanel(self))
        elif k == "fixture":
            self.show_panel(FixturePanel(self, i))
        elif k == "load" and self.study.loads[i].kind == "pressure_field":
            self.show_panel(FlowPressurePanel(self))
        elif k == "load":
            self.show_panel(LoadPanel(self, i))
        elif k == "results":
            self.show_results()
        elif k == "mesh":
            self.show_panel(MeshPanel(self))
        elif k == "solvers":
            self.show_panel(SolverPanel(self))
        elif k == "fixtures":
            self.show_panel(FixturePanel(self))
        elif k == "loads":
            self.show_panel(LoadPanel(self, None, next(iter(_load_types(self.study)))))

    def _tree_click(self, item, _c=0):
        """One click on a fixture or load shows its faces in the 3-D view (as SOLIDWORKS highlights them)."""
        if self.panel is not None or self.results_panel is not None or self.tess is None:
            return
        d = item.data(0, Qt.UserRole) or (None, None)
        k, i = d
        faces = ((self.study.shell or {}).get("faces", []) if k == "shell" else
                 self.study.fixtures[i].faces if k == "fixture" else
                 self.study.loads[i].faces if k == "load" else
                 ((self.study.vibro or {}).get("plates") or [{}] * (i + 1))[i].get("faces", [])
                 if k == "plate" else [])
        self.viewer.set_selection(faces)

    def _tree_menu(self, pos):
        item = self.tree.itemAt(pos)
        m = self.tree_menu_for(item) if item is not None else None
        if m is not None and not m.isEmpty():
            m.exec(self.tree.viewport().mapToGlobal(pos))

    def tree_menu_for(self, item):
        """The right-click menu of a tree item (as SOLIDWORKS Simulation): add from a folder, Edit Definition,
        Delete, Rename, Run. None if the item has none."""
        d = item.data(0, Qt.UserRole)
        if not d:
            return None
        k, i = d
        st = self.study
        m = QMenu(self)
        edit = lambda: self._edit_item(item)      # noqa: E731
        if k == "study":
            m.addAction(icon("run"), "Run", self.run)
            m.addAction("Rename...", self.rename)
            from ..modules import sweep as _swp
            if st.type in _swp.SWEEP_TYPES:
                m.addAction(icon("graph"), "Design Study...", self.design_study)
            if self.geometry.get("kind") == "file":
                m.addAction(icon("open"), "Replace CAD File (keep loads and fixtures)...", self.replace_cad)
            if self.results:
                m.addAction(icon("results"), "Show Results", self.show_results)
        elif k == "material":
            m.addAction(icon("material"), "Apply Material to All Bodies..." if self.tess is not None
                        and len(self.tess.bodies) > 1 else "Apply / Edit Material...", self.edit_material)
        elif k == "body":
            m.addAction(icon("material"), "Apply / Edit Material...", lambda: self.edit_material(i))
            if str(i) in st.body_materials:
                m.addAction("Use the Study's Material", lambda: self.use_study_material(i))
        elif k == "fixtures":
            allowed = fixture_kinds(st.type)
            for kk in allowed:
                m.addAction(icon("fixture"), sm.FIXTURES[kk], lambda _=False, kk=kk: self.add_fixture(kk))
        elif k == "fixture":
            m.addAction(icon("fixture"), "Edit Definition...", edit)
            m.addAction(icon("cancel"), "Delete", lambda: self._delete("fixture", i))
        elif k == "loads":
            for kk, lab in _load_types(st).items():
                m.addAction(icon("load"), lab, lambda _=False, kk=kk: self.show_panel(LoadPanel(self, None, kk)))
        elif k == "load":
            m.addAction(icon("load"), "Edit Definition...", edit)
            m.addAction(icon("cancel"), "Delete", lambda: self._delete("load", i))
        elif k == "contact":
            m.addAction(icon("contact"), "Edit Definition...", edit)
            m.addAction(icon("cancel"), "Delete", lambda: self._delete("contact", i))
        elif k == "composite":
            m.addAction(icon("material"), "Edit Definition...", edit)
            m.addAction(icon("cancel"), "Remove (use the study material)", lambda: self._delete("composite", None))
        elif k == "plates":
            m.addAction(icon("material"), "Add Plate...", edit)
        elif k == "plate":
            m.addAction(icon("material"), "Edit Definition...", edit)
            m.addAction(icon("cancel"), "Delete", lambda: self._delete("plate", i))
        elif k == "crack":
            m.addAction(icon("contact"), "Edit Definition...", edit)
            m.addAction(icon("cancel"), "Delete", lambda: self._delete("crack", None))
        elif k == "mesh":
            m.addAction(icon("mesh"), "Mesh Settings...", edit)
        elif k == "solvers":
            m.addAction(icon("settings"), "Choose Solvers...", edit)
        elif k == "results":
            m.addAction(icon("results"), "Show Results", self.show_results)
        else:
            m.addAction(icon("settings"), "Edit Definition...", edit)
        return m

    def add_fixture(self, kind):
        p = FixturePanel(self)
        p.kind.setCurrentIndex(max(p.kind.findData(kind), 0))
        self.show_panel(p)

    def _delete(self, kind, i):
        if self._busy():
            return
        st = self.study
        if kind == "fixture":
            st.fixtures.pop(i)
        elif kind == "load":
            st.loads.pop(i)
        elif kind == "contact":
            st.contact_pairs.pop(i)
        elif kind == "crack":
            st.crack = None
        elif kind == "composite":
            st.ortho = {}
        elif kind == "plate":
            v_ = dict(st.vibro or {})
            v_["plates"] = [p_ for j_, p_ in enumerate(v_.get("plates") or []) if j_ != i]
            st.vibro = v_
        self.close_panel()
        self._changed()

    def design_study(self):
        """Sweep a parameter of this study or find the value for a target (sweep_gui.DesignStudyDialog)."""
        if self._no_geometry() or not self.apply_open_panel():
            return
        from shiboken6 import isValid
        d = getattr(self, "_design", None)
        if d is not None and isValid(d):
            # one design study per study (review 2026-12-24: two dialogs ran at once in the same folders)
            d.refresh()
            d.show()
            d.raise_()
            d.activateWindow()
            return d
        from .sweep_gui import DesignStudyDialog
        d = DesignStudyDialog(self)
        d.setAttribute(Qt.WA_DeleteOnClose)
        self._design = d
        d.show()
        return d

    def rename(self, name=None):
        if name is None:
            from PySide6.QtWidgets import QInputDialog
            name, ok = QInputDialog.getText(self, "Rename study", "Name", text=self.study.name)
            if not ok:
                return
        if str(name).strip():
            self.study.name = str(name).strip()
            self._tree()
            self.title_changed.emit(self.study.name)

    def edit_material(self, tag=None):
        """Apply Material: to every body (toolbar, the Parts folder) or to one body of an assembly (that body in the
        tree) - as SOLIDWORKS Simulation."""
        if isinstance(tag, bool):                         # a toolbar / menu action's "checked" flag, not a body
            tag = None
        if self._busy():
            return
        st = self.study
        ms = _MatStudy(st, self.tess)
        old_study_mat = dict(st.material)
        if MaterialDialog(self, ms, preselect=[tag] if tag is not None else None).exec() != QDialog.Accepted:
            return
        multi = len(ms.bodies) > 1
        if multi:
            # every body the same material: that is the study's material again (no per-body entries)
            mats = [b.material for b in ms.bodies]
            if all(m_ == mats[0] for m_ in mats):
                st.material = dict(mats[0])
                st.body_materials = {}
            else:
                st.body_materials = {k: v for k, v in st.body_materials.items() if v != st.material}
            for v in st.body_materials.values():
                _complete_material(v)
        _complete_material(st.material)
        if st.material != old_study_mat:                  # the study's own material changed: its thermal values
            # one the new material's data lack becomes 0 = not known, and the study then asks for it (until 2026-12-25 the
            # value of the material before stayed: a plastic with steel's expansion, an eighth of its own)
            st.conductivity, st.alpha, st.cp = (float(st.material.get(k_, 0) or 0) for k_ in ("k_wmk", "alpha", "cp"))
            st.yield_mpa = st.tangent_mpa = 0.0           # (Nonlinear: 0 = the material's own)
        self._changed()

    def use_study_material(self, tag):
        """A body goes back to the study's material."""
        if self._busy():
            return
        self.study.body_materials.pop(str(tag), None)
        self._changed()

    def _busy(self):
        """True (and says so) while the study is running: its set-up is not changed under a run."""
        if self.is_running():
            if not getattr(self, "_quiet", False):
                QMessageBox.information(self, "SolverStudio", "The study is running - stop the run (or wait for it to "
                                                              "finish) before changing it.")
            return True
        return False

    def _no_geometry(self):
        """True (and says why) while there is no geometry: still loading, or its load failed."""
        if self.tess is not None:
            return False
        if not getattr(self, "_quiet", False):
            err = getattr(self, "geo_error", None)
            QMessageBox.information(self, "SolverStudio", f"The geometry could not be loaded:\n{err}\n\nCorrect the "
                                    "file and create the study again." if err else
                                    "The geometry is still loading - try again in a moment.")
        return True

    def apply_open_panel(self):
        """Before a run: the values typed into an open panel are what the user means to run (found 2026-12-21: Run
        closed the panel and solved the previous values). False = a value was refused (said why): do not run."""
        if self.panel is None:
            return True
        before = self._setup_key()
        try:
            if self.panel.apply() is False:
                return False
        except ValueError as e:
            if not getattr(self, "_quiet", False):
                QMessageBox.warning(self, "Check input", str(e))
                return False
            self.close_panel()                      # Run All: the stored values run, the panel's are dropped
            return True
        self.close_panel()
        if before is None or self._setup_key() != before:
            self._changed()
        else:
            # nothing changed (a panel opened only to look): the results stay (review 2026-12-24: Save and Design
            # Study threw them away)
            self.redraw()
        return True

    def _setup_key(self):
        """Everything a result depends on that a panel can change, as text (None = cannot tell: counts as changed)."""
        import json as _json
        try:
            return _json.dumps({"study": asdict(self.study), "geometry": self.geometry,
                                "disabled": sorted(self.disabled)}, sort_keys=True, default=str)
        except Exception:  # noqa: BLE001
            return None

    def show_panel(self, p):
        if self._no_geometry():
            p.deleteLater()
            return
        if self._busy():
            p.deleteLater()
            return
        self.close_results()
        self.close_panel()
        self.panel = p
        self.left.addWidget(p)
        self.left.setCurrentWidget(p)
        self.viewer.selectable = p.wants_faces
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
            self._changed()
        else:
            self.redraw()

    def _changed(self):
        if self.results_panel is not None:
            # the results go: so does their panel (review 2026-12-24: Apply Material with Results open left a panel
            # over an empty result list - the next combo, slider or export raised IndexError)
            self.close_results()
        self.results, self.verdict, self.remarks = [], None, []
        if self.run_status != "running":
            self.run_status = None
        self._tree()
        self.redraw()

    def _face(self, f, ctrl):
        if self.panel is not None and self.panel.faces is not None:
            self.panel.faces.toggle(f)

    def mesh_for_picking(self):
        return self.tess

    def mass_bodies(self):
        """Every body with its material, for Mass Properties: [(name, material, density kg/m3, volume mm3, centre,
        inertia at the centre for unit density, area mm2)]."""
        from .tools import body_props
        if self.tess is None:
            return []
        out = []
        from ..modules.structural.ortho import with_density
        st = with_density(solvers.without_stale_ortho(self.study))        # a composite with its own density
        for tag, name, V, c, I, A in body_props(self.tess):
            m = self.body_material(tag) if st.material == self.study.material else dict(st.material, name="Composite")
            out.append((name, m.get("name", "?"), float(m.get("density", 0.0) or 0.0), V, c, I, A))
        return out

    def body_material(self, tag):
        """The material of one body (the study's material; a body's own, if it has one)."""
        return (getattr(self.study, "body_materials", None) or {}).get(str(tag)) or self.study.material

    def auto_mesh_size(self):
        """The Automatic element size: a quarter of the smallest overall dimension or 1/60 of the diagonal, whichever
        is larger (what a run uses when no size is set). A driven acoustic study also keeps 6 elements per wavelength
        of its highest frequency (COMSOL's default is 5)."""
        if self.tess is None or not len(self.tess.nodes):
            return 1.0
        bb = self.tess.nodes.max(0) - self.tess.nodes.min(0)
        h = max(float(np.sort(bb)[0]) / 4, float(np.linalg.norm(bb)) / 60)
        st = self.study
        if st.type == "shell":
            # shells and frames: their own automatic size, the one Run uses (review 2026-12-24: the Mesh panel showed
            # the solid's)
            from ..modules.shells import study as _shs
            s_ = _shs.settings(st)
            if s_["kind"] == "frame":
                return _shs.frame_auto_size(self.tess)
            return _shs.auto_size(self.tess, s_["faces"], s_["t"]) or h
        if st.type == "acoustic_harm" and st.f_end > 0 and st.sound_speed > 0:
            h = min(h, st.sound_speed / st.f_end * 1000.0 / 6.0)
        if st.type == "vibroacoustic" and st.sound_speed > 0:
            from ..modules.structural import vibroacoustic as _va
            if len(_va.sweep(st)) and st.f_end > 0:
                h = min(h, st.sound_speed / st.f_end * 1000.0 / 6.0)
        if (st.ortho or {}).get("layup") and st.type in solvers.LAYUP_TYPES:
            from ..modules.structural import laminate       # (applied in the run only until 2026-12-25: the Mesh panel
            h = laminate.auto_size(st.ortho, h)             # showed another size than the one used)
        return h

    def _own_solvers(self):
        """The installed solvers of a study type that has its own set (shells, vibro-acoustics, composite damage,
        manufacturing, two-way coupling), before the study is set up; [] for the others."""
        st = self.study
        try:
            if st.type == "shell":
                from ..modules.shells import study as _shs
                names = _shs.available(st)
            elif st.type == "vibroacoustic":
                from ..modules.structural import vibroacoustic as _va
                names = _va.available()
            elif st.type == "composite_damage":
                from ..modules.structural import composite_damage as _cd
                names = _cd.available()
            elif st.type == "manufacturing":
                from ..modules.manufacturing import process as _mp
                names = _mp.available(st)
            elif multiphysics.is_twoway(st):
                names = multiphysics.available()
            else:
                names = []
        except Exception:  # noqa: BLE001 - a set-up that cannot be read yet: nothing listed
            names = []
        return [n for n in names if n not in self.disabled]

    def _shell_mesh_issue(self, st):
        """The element-count limit for a shell / frame mesh (review 2026-12-24: the solid's tetrahedron estimate
        refused fine shell sizes on thin sheets). Shells: quadrilaterals over the picked faces; frames: beam elements
        along the bodies. The display mesh has 6 tetrahedra per quadrilateral, so the solid limit / 6 applies.
        '' = within it."""
        from ..modules.shells import study as _shs
        s_ = _shs.settings(st)
        t = self.tess
        size = float(st.mesh_size)
        limit = mesher.MAX_TETS // 6
        try:
            if s_["kind"] == "frame":
                fb = np.asarray(t.face_body)
                L = 0.0
                for b in t.bodies:
                    nodes = t.face_nodes([int(f) for f in fb[fb[:, 1] == int(b), 0]])
                    if len(nodes):
                        L += float(np.max(np.ptp(t.nodes[nodes], axis=0)))
                n, what, ok = L / size, "beam elements", L / limit
            else:
                A = float(t.face_area(s_["faces"])) if s_["faces"] else 0.0
                n, what, ok = A / size ** 2, "shell elements", (A / limit) ** 0.5
        except Exception:  # noqa: BLE001 - nothing to estimate from: the mesher's own checks apply
            return ""
        if n <= limit:
            return ""
        return (f"Mesh: an element size of {size:g} mm means about {n:,.0f} {what} - more than this program will mesh "
                f"and solve ({limit:,}). Use {ok * 1.05:.3g} mm or larger (Mesh), or 0 for automatic.")

    # ------------------------------------------------------------------ geometry
    def _load_geo(self):
        # every load is numbered: only the latest one's result is taken (review 2026-12-24: a second Replace CAD while
        # the first file loaded raced it, and the stale result could win)
        with _GEO_LOCK:
            self._geo_gen = gen = getattr(self, "_geo_gen", 0) + 1
            geo = self.geometry
        self.geo_error = None                 # (a new load: the last one's error no longer applies)
        try:
            t = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(self.workdir, "geometry"))
            self.bridge.tess_gen.emit(t, "", gen)
        except Exception as e:  # noqa: BLE001
            self.bridge.tess_gen.emit(None, str(e), gen)

    def _tess_gen_done(self, t, err, gen):
        if gen != getattr(self, "_geo_gen", gen):
            return                                 # an older load, overtaken by a newer one
        self._tess_done(t, err)

    def _tess_done(self, t, err):
        self.geo_error = None if t is not None else crash.plain(err or "unknown error")   # (Run All reports it)
        back, self._geo_back = getattr(self, "_geo_back", None), None
        if t is None and back is not None:
            # a change of the geometry that cannot be built (a fluid sphere smaller than the model, a replacement CAD
            # file that does not load): the study as it was before it (found 2026-12-21: the study stayed without
            # geometry, and every panel was refused)
            self.geometry, self.study, self.tess = back[:3]
            why, self.geo_error = self.geo_error, None
            if not getattr(self, "_quiet", False):
                QMessageBox.warning(self, "SolverStudio", f"{why}\n\n" + (back[3] if len(back) > 3 else
                                                                          "The change was not made."))
            self._tree()
            self.redraw(reset=True)
            return
        if t is None:
            if getattr(self, "_quiet", False):            # Run All: no pop-up (the run reports it)
                self.statusBar().showMessage(f"Could not load the geometry: {crash.plain(err)}", 15000)
            else:
                QMessageBox.warning(self, "SolverStudio", f"Could not load the geometry:\n{crash.plain(err)}")
            return
        # the study as the window opened it (main._add / projects.attach took it before the geometry was in): if the
        # user changed nothing yet, it is taken again once the geometry's own updates are made - the fingerprint, the
        # connections - so an untouched study is not 'changed' (review 2026-12-24: every CAD study asked to be saved)
        first = not getattr(self, "_geo_seen", False)
        self._geo_seen = True
        snap_keys = [k for k in ("_as_opened", "_as_saved") if getattr(self, k, None) is not None]
        untouched = False
        if first and snap_keys:
            from .main import MainWindow
            now_ = MainWindow._set_up(self)
            untouched = bool(now_) and all(getattr(self, k) == now_ for k in snap_keys)
        self.tess = t
        self.cad_report = None
        self._cad_check(t)
        # always in step with this geometry's interfaces, none included (review 2026-12-24: a geometry without
        # interfaces kept the old connections)
        ifc = getattr(t, "interfaces", None)
        sm.sync_connections(self.study, ifc if ifc is not None else [])
        if untouched and self.cad_report is None:
            from .main import MainWindow
            now_ = MainWindow._set_up(self)
            for k in snap_keys:
                setattr(self, k, now_)
        restored = self._load_results_cache()            # opened again, nothing changed: the last results (C2)
        self._tree()                                     # the bodies (Parts) are known now
        if t.notes:                                      # what the import changed (also in the tree and the report)
            self.statusBar().showMessage(" ".join(t.notes), 30000)
        self.redraw(reset=True)
        if restored and not getattr(self, "_quiet", False):
            self.show_results()

    def _cad_check(self, t):
        """P3: the CAD file differs from the one the study was set up on -> its face picks are matched to the new
        faces (modules/cadmap.py) and the user is told what moved and what was lost. Then the fingerprint is renewed."""
        if t is None or self.geometry.get("kind") != "file" or not self.geometry.get("path"):
            return
        from ..modules import cadmap
        try:
            fid = file_id(self.geometry["path"])
            new_sig = cadmap.signatures(t)
        except Exception:  # noqa: BLE001 - a fingerprint that cannot be made: nothing to compare
            return
        old = getattr(self.study, "geo_sig", None) or {}
        self.cad_report = None
        ck_ = self.study.crack if isinstance(getattr(self.study, "crack", None), dict) else {}
        if old.get("faces") and old.get("file_id") != fid and (cadmap.used_faces(self.study) or self.study.connections
                                                                or ck_.get("plane")):
            # the connections' interface faces and an embedded crack's plane faces are matched by the same
            # fingerprints (cadmap.remap does not carry them), before remap rewrites the other faces
            rep2, lost2 = self._remap_links(old, new_sig, t)
            rep, lost = cadmap.remap(self.study, old, new_sig)
            rep, lost = rep + rep2, lost + lost2
            self.cad_report = (rep, lost)
            self.dirty = True
            nl = "\n"
            txt = ("The CAD file has changed since this study was set up. Its faces were matched to the new "
                   "geometry:" + nl + nl + "- " + ((nl + "- ").join(rep) if rep else
                                                  "every face unchanged (renumbering only)") + nl + nl +
                   ("Features that lost faces are kept without them: pick their faces again before running."
                    if lost else "Check the moved or resized ones before running."))
            if getattr(self, "_quiet", False):
                self.statusBar().showMessage("CAD file changed: faces matched" + (f", {lost} lost" if lost else ""),
                                             15000)
            else:
                QMessageBox.information(self, "SolverStudio", txt)
        self.study.geo_sig = dict(new_sig, file_id=fid)

    def _remap_links(self, old, new_sig, t):
        """The faces modules/cadmap.remap does not carry, matched by the same fingerprints (review 2026-12-24: after a
        CAD change a Contact connection moved to another interface - connections are kept by face number - or went
        back to Bonded, and an embedded crack kept its old plane faces): each connection goes to the interface between
        the same two (matched) bodies - by its face's fingerprint when the bodies are not matched - and the crack
        plane's faces are matched as the other picks are. A connection that is not found is removed, so the interface
        that now has its number starts Bonded. Returns (report lines, lost count)."""
        from ..modules import cadmap
        st = self.study
        ck = st.crack if isinstance(getattr(st, "crack", None), dict) else None
        plane = [int(f) for f in ((ck or {}).get("plane") or [])]
        conns = list(st.connections or [])
        if not plane and not conns:
            return [], 0
        rep, lost = [], 0
        if conns:
            fm = cadmap.match_faces(old, new_sig, sorted({int(c["face"]) for c in conns}))
            names = dict(zip([int(b) for b in t.bodies], t.body_names))
            onames = {int(k): f"Part {k}" for k in (old.get("bodies") or {})}
            ifc = getattr(t, "interfaces", None)
            new_if = {int(r_[0]): (int(r_[1]), int(r_[2])) for r_ in (ifc if ifc is not None else [])}
            bm = cadmap.match_bodies(old, new_sig)
            ofaces = old.get("faces") or {}
            nfaces = new_sig.get("faces") or {}

            def cen(sig_faces, f):
                s_ = sig_faces.get(f) or sig_faces.get(str(f)) or sig_faces.get(int(f)) or {}
                return np.asarray(s_.get("c", [np.nan] * 3), float)
            kept = []
            for c in conns:
                f, kind = int(c["face"]), str(c.get("type", "bonded"))
                a2, b2 = bm.get(int(c.get("a", -1))), bm.get(int(c.get("b", -1)))
                what = (f"Connection {names.get(a2, onames.get(int(c.get('a', -1)), '?'))} - "
                        f"{names.get(b2, onames.get(int(c.get('b', -1)), '?'))} ({kind})")
                # an interface is known by its two parts: the interface between the same two (matched) bodies - the
                # nearest one if they touch in several places. (Not by the face's own fingerprint first: it names one
                # of the two bodies at random, and a renumbered assembly then matched the neighbouring interface.)
                same = [g for g, ab in new_if.items() if None not in (a2, b2) and set(ab) == {a2, b2}]
                if same:
                    c0 = cen(ofaces, f)
                    fn = min(same, key=lambda g: float(np.nan_to_num(np.linalg.norm(cen(nfaces, g) - c0), nan=1e300)))
                else:
                    fn = fm.get(f, (None, 0, "lost"))[0]       # the parts not matched: the face's own fingerprint
                    fn = fn if fn in new_if else None
                if fn is None:
                    if kind != "bonded":
                        lost += 1
                        rep.append(f"{what}: interface face {f} NOT FOUND in the new geometry - set it again "
                                   "(Connections)")
                    continue
                if fn != f:
                    rep.append(f"{what}: interface face {f} -> {fn}")
                kept.append(dict(c, face=int(fn)))
            st.connections = kept
        if plane:
            # matched together with the faces remap() matches, one to one as it does (a plane face is usually the
            # Roller's face too: the same new face then)
            fm = cadmap.match_faces(old, new_sig, sorted(set(cadmap.used_faces(st)) | set(plane)))
            newp = []
            for f in plane:
                fn, _sc, status = fm.get(f, (None, 0, "lost"))
                if fn is None:
                    lost += 1
                    rep.append(f"Crack plane: face {f} NOT FOUND in the new geometry - pick it again (Crack)")
                    continue
                newp.append(int(fn))
                if status == "changed":
                    rep.append(f"Crack plane: face {f} -> {fn} (moved or resized; check it)")
                elif fn != f:
                    rep.append(f"Crack plane: face {f} -> {fn} (renumbered, unchanged)")
            ck["plane"] = newp
            if newp:
                from ..modules.structural import fracture
                try:
                    # what the mesher needs from the plane (its normal, the front's angles) comes from the new faces
                    st.crack = fracture.prepare(t, ck)
                except Exception as e:  # noqa: BLE001 - the Crack panel and the run's checks say it again
                    rep.append(f"Crack: {crash.plain(str(e))} - check it in the Crack panel")
        return rep, lost

    def replace_cad(self, path=None):
        """Use another CAD file (a new version of the part): the study's picks are carried over by face matching."""
        if path is None:
            from PySide6.QtWidgets import QFileDialog
            path, _ = QFileDialog.getOpenFileName(self, "Replace the CAD file", os.path.dirname(
                self.geometry.get("path") or ""), "CAD (*.step *.stp *.iges *.igs *.brep *.stl)")
        if not path:
            return
        if self.is_running():
            QMessageBox.information(self, "SolverStudio", "Wait for the run to end (or stop it) first.")
            return
        from ..core import cadfile
        if cadfile.problem(path):
            QMessageBox.warning(self, "SolverStudio", cadfile.problem(path))
            return
        # the new file's own unit: that of the old one would enlarge a STEP file that replaces an STL in inches 25.4 times
        failed = self.tess is None and bool(getattr(self, "geo_error", None))
        scale = ask_unit(self, path, self.geometry.get("scale_to_mm") or 1.0) if self.tess is not None or failed else 1.0
        if scale is None:
            return
        if self.tess is None and not failed:
            # (review 2026-12-24: a second replace while the first file loaded raced it. After a load that FAILED nothing
            # is running, and another file is the way to repair the study: found 2026-12-25, it was refused too)
            QMessageBox.information(self, "SolverStudio", "The geometry is still loading - replace the CAD file when "
                                                          "it is shown.")
            return
        import copy
        # the study as it is now, put back if the new file cannot be loaded (review 2026-12-24: a bad file left the
        # study on it, without geometry - "create the study again")
        back = (copy.deepcopy(self.geometry), copy.deepcopy(self.study), self.tess,
                f"The CAD file was not replaced: the study keeps {os.path.basename(self.geometry.get('path') or '')}"
                f" and its set-up.") if not failed else None      # (no geometry to go back to)
        if not failed and not (self.study.geo_sig or {}).get("faces"):
            from ..modules import cadmap
            self.study.geo_sig = dict(cadmap.signatures(self.tess), file_id="(before replace)")
        self.close_panel()
        self.close_results()
        self.results, self.verdict = [], None
        self.mesh = None                            # (the tree showed the old file's mesh)
        self.convergence = self.adapt_info = None
        self.run_status = None
        self._geo_back = back
        self.geometry = dict(self.geometry, kind="file", path=path, scale_to_mm=scale)
        self.tess = None
        self.dirty = True
        self._tree()
        import threading
        threading.Thread(target=self._load_geo, daemon=True).start()

    def redraw(self, reset=False):
        if self.tess is None or self.results_panel is not None:
            return
        t = self.tess
        tris_, tf_ = t.tris, t.tri_face
        if self.study.type == "vibroacoustic":
            # the outer face of a fluid sphere made around the model is not drawn: it would hide the model (its
            # radiation condition is automatic, nothing to pick there)
            from ..modules.structural import vibroacoustic as _va
            hide = _va.enclose_faces(self.study, t)
            if hide:
                keep = ~np.isin(tf_, hide)
                tris_, tf_ = tris_[keep], tf_[keep]
        self.viewer.show_surface(t.nodes, tris_, tf_, reset=reset, face_body=getattr(t, "face_body", None))
        self.viewer.clear_glyphs()
        for fx in self.study.fixtures:
            self.viewer.add_fixture_glyph(t, fx.faces)
        for ld in self.study.loads:
            if ld.kind == "gravity" or not ld.faces:
                continue
            pts = t.nodes[t.face_nodes(ld.faces)]
            if ld.kind == "force":
                self.viewer.add_arrow_glyph(pts, ld.direction)
            else:
                # the preview tessellation is not oriented: the outside is found, not taken from the triangles
                from impactstudio.gui.symbols import face_arrows
                self.viewer.add_pressure_glyph(*face_arrows(t.nodes, t.tris, t.tri_face, ld.faces, t.face_body))
        ck = self.study.crack or {}
        if self.study.type == "static" and ck.get("model") == "embedded" and "normal" in ck:
            # a crack given by its size exists only in the mesh: its front is drawn on the crack plane
            from ..modules.structural import fracture
            try:
                fr = fracture.embedded_front(t, ck, area=False)
                self.viewer.add_line_glyph(fr["pts"], closed=fr["closed"])
            except ValueError:
                pass
        self.viewer.render()

    # ------------------------------------------------------------------ run
    def preflight(self):
        st = self.study
        issues = []
        if has_body_materials(st):
            if st.type not in sm.BODY_MATERIAL_TYPES:
                issues.append(f"Different materials per body are solved in Static, Frequency, Buckling, Thermal, "
                              f"Dynamics, Thermal stress and Contact studies - not in a {sm.STUDY_TYPES[st.type]} study. "
                              "Apply one material to all bodies (right-click Parts > Apply Material to All Bodies).")
            if st.element == "hex":
                issues.append("Different materials per body need tetrahedral elements: choose Tetrahedra (Mesh > Element type).")
            if st.ortho:
                issues.append("Different materials per body cannot be combined with a composite (orthotropic) "
                              "material: switch the composite off, or use one material for all bodies.")
            for b, name, what in sm.unknown_thermal(st):
                issues.append(f"The {'thermal conductivity' if what == 'conductivity' else 'thermal expansion'} of "
                              f"{name} (body {b}) is not known. Give that body a library material that has it "
                              "(most library materials do), or use one material for all bodies and set it in "
                              "the study.")
            if any(l.kind in sm.ELECTRIC_LOADS for l in st.loads):
                issues.append("Joule heating (voltage / current loads) needs one material for all bodies: the "
                              "electrical conductivity is a study value, not a per-body material property.")
        if st.ortho and any(c.get("type") == "contact" for c in (st.connections or [])):
            # contact connections turn the study into a contact solve, which has no composite material - it would be
            # solved isotropic and shown with composite values (found 2026-12-13)
            issues.append("A composite (orthotropic) material cannot be combined with Contact connections: set the "
                          "connections to Bonded or Free, or switch the composite off.")
        if st.type == "fatigue":
            from ..modules.structural import fatigue as _ft
            issues += _ft.issues(st)
        if has_body_materials(st) and (st.adaptive or (st.crack and st.type == "static")):
            # the adaptive error estimate and the crack's J / K use one material (found 2026-12-13)
            issues.append("Adaptive refinement and crack studies use one material for the whole part: "
                          "apply one material to all bodies (right-click Parts > Apply Material to All Bodies).")
        if st.type == "thermal" and getattr(st, "phase_change", False) and st.element == "hex":
            issues.append("Melting (latent heat) is solved on tetrahedra only: choose Tetrahedra (Mesh > Element type).")
        if self.tess is not None:
            from ..modules.structural.common import roller_axis
            for fx in st.fixtures:
                if fx.kind == "roller" and fx.faces:
                    try:
                        roller_axis(self.tess, fx.faces)
                    except SystemExit:
                        issues.append(f"Roller/Slider '{fx.name or 'Roller'}': the solvers take a roller on a flat "
                                      "face normal to X, Y or Z only - pick flat faces, or use Fixed X / Y / Z.")
                    except Exception:  # noqa: BLE001 - the solvers check it again
                        pass
        if st.type == "thermal" and getattr(st, "phase_change", False):
            if not st.transient:
                issues.append("Melting (latent heat) needs the temperature over time: Transient > Solve the "
                              "temperature over time.")
            tags = [int(b) for b in self.tess.bodies] if self.tess is not None and len(self.tess.bodies) else [0]
            bad = sm.unknown_phase(st, tags)
            if bad:
                issues.append("No melting data (solidus, liquidus, latent heat) for " +
                              ", ".join(sorted({n for _b, n in bad})) + ": give the body a material that melts, or "
                              "switch the latent heat off (Transient).")
        if st.type == "creep":
            from ..modules.structural import creep as _cr
            issues += _cr.issues(st)
            if st.fixtures and self.tess is not None:
                issues += _cr.loose(st, self.tess)
        if st.type == "electric" and sum(1 for l in st.loads if l.kind == "voltage") < 1:
            issues.append("Apply a voltage to at least one face (and a second voltage or a current elsewhere).")
        if st.type == "electric" and len(st.loads) < 2:
            issues.append("An electric study needs two terminals: two voltages, or a voltage and a current.")
        if st.type == "acoustic_harm":
            if not any(l.kind == "velocity" for l in st.loads):
                issues.append("Add a sound source (a vibrating face).")
            lo, hi = self.tess.nodes.min(0), self.tess.nodes.max(0)
            if any(not (lo[i] <= st.probe[i] <= hi[i]) for i in range(3)):
                issues.append("The probe point is outside the part's bounding box (set it in Fluid).")
            if st.f_end < st.f_start:
                issues.append("The end frequency is below the start frequency: enter a higher end frequency (Fluid).")
        if st.type == "vibroacoustic":
            from ..modules.structural import vibroacoustic as _va
            issues += _va.issues(st, self.tess)
        if st.type == "composite_damage":             # its own checks (fixtures: not for a laminate coupon)
            from ..modules.structural import composite_damage as _cd
            issues += _cd.issues(st, self.tess)
        if st.type == "manufacturing":
            from ..modules.manufacturing import process as _mfg
            issues += _mfg.issues(st, self.tess)
        # (shells: their own rule - a free-free frequency study needs none; modules/shells/study.issues. Review
        # 2026-12-24: it was refused here)
        if st.type not in ("thermal", "acoustic", "acoustic_harm", "em_cavity", "electric", "vibroacoustic",
                           "composite_damage", "manufacturing", "shell") and not st.fixtures:
            issues.append("Add at least one fixture.")
        if st.type == "contact":
            if not st.contact_pairs:
                issues.append("Add a contact pair (Contact Pair in the toolbar).")
            if st.quadratic:
                st.quadratic = False
        if st.type == "dynamic" and (st.t_end <= 0 or st.n_steps < 2):
            issues.append("Dynamics: set a duration and at least 2 time steps (Dynamics in the toolbar).")
        if st.type == "harmonic":
            from ..modules.structural import harmonic as _hm
            issues += _hm.issues(st)
            if st.dyn_probe:
                lo, hi = self.tess.nodes.min(0), self.tess.nodes.max(0)
                if any(not (lo[i] - 1e-9 <= st.dyn_probe[i] <= hi[i] + 1e-9) for i in range(3)):
                    issues.append("Harmonic: the response point is outside the part's bounding box (set it in "
                                  "Harmonic, or choose Automatic).")
        if st.type == "shock":
            from ..modules.structural import spectrum as _rs
            issues += _rs.issues(st)
        if st.type in ("static", "buckling", "contact", "dynamic") and not st.loads:
            issues.append("Add at least one external load.")
        if st.element == "hex":
            if st.type not in solvers.HEX_TYPES:
                issues.append("Hexahedral elements are available for Static, Frequency and Thermal studies: choose "
                              "Tetrahedra in Mesh.")
            elif any(c.get("type") != "bonded" for c in st.connections) or st.ortho or st.prestress or \
                    any(l.kind in ("convection", "pressure_field") for l in st.loads):
                issues.append("With hexahedral elements use bonded connections, isotropic material and force / "
                              "pressure / gravity / temperature / heat-power loads (or choose Tetrahedra in Mesh).")
        if st.fsi and st.fsi.get("flow_project"):
            from ..modules.structural import fsi as _fsi
            # (each by itself: a Flow file that is not found hid all the others, 2026-12-27)
            try:
                _fsi.settings(st)
            except ValueError as e:
                issues.append(str(e))
            if st.type != "static" or not any(l.kind == "pressure_field" for l in st.loads):
                issues.append("Two-way coupling needs a Static study with the wetted faces set (Flow Pressure).")
            if any(l.kind == "pressure_field" and abs(l.value - 1.0) > 1e-9 for l in st.loads):
                issues.append(_fsi.SCALE_ONE)
            if st.adaptive or st.element == "hex" or st.crack or (st.ortho or {}).get("layup"):
                issues.append("Two-way coupling runs on a plain tetrahedral mesh: switch off adaptive "
                              "refinement, hexahedra, crack and layup for this study.")
            from flowstudio import foam as _foam
            if not _foam.find_install():
                issues.append("Two-way coupling needs OpenFOAM to re-run the flow (the Windows solver pack, "
                              "or OpenFOAM in WSL).")
        elif any(l.kind == "pressure_field" for l in st.loads):
            # the Flow study's folder, its fluid and the part's place in it, before anything is meshed (2026-12-25)
            from ..modules.structural import pfield as _pf
            wet_ = [f for l in st.loads if l.kind == "pressure_field" for f in l.faces]
            issues += _pf.issues(st, self.tess.nodes[self.tess.face_nodes(wet_)] if self.tess is not None else None)
        springback = st.type == "manufacturing" and (st.mfg or {}).get("process") in ("springback", "airbend")
        if st.mesh_size and st.mesh_size > 0 and self.tess is not None and st.type == "shell":
            bad_ = self._shell_mesh_issue(st)          # shells / frames: their own elements (review 2026-12-24)
            if bad_:
                issues.append(bad_)
        elif st.mesh_size and st.mesh_size > 0 and self.tess is not None and not springback:
            # (springback meshes its strip itself; the geometry may be reloading after the Process panel made it)
            n_est = mesher.estimate_tets(self.tess, st.mesh_size)
            if n_est > mesher.MAX_TETS:
                issues.append(f"Mesh: an element size of {st.mesh_size:g} mm means about {n_est:,.0f} elements - more "
                              f"than this program will mesh and solve ({mesher.MAX_TETS:,}). Use "
                              f"{mesher.size_for(self.tess) * 1.05:.3g} mm or larger (Mesh), or 0 for automatic.")
        if st.type == "static" and st.crack:
            from ..modules.structural import fracture
            try:
                if st.crack.get("model") == "full":
                    if st.contact_pairs or st.connections or len(getattr(self.tess, "bodies", [1])) > 1:
                        raise ValueError("Full-model crack: use one solid part without contact or connections.")
                else:
                    fracture.check(st, self.tess)
                if st.ortho or st.element == "hex" or st.adaptive or st.temp_field:
                    raise ValueError("Crack: isotropic material and plain tetrahedra are needed. Switch the composite, "
                                     "hexahedra, adaptive refinement and an imported temperature off (the mesh is refined "
                                     "along the front automatically).")
            except ValueError as e:
                issues.append(str(e))
        if st.ortho and st.type in ("static", "frequency"):
            from ..modules.structural import laminate as _lam
            issues += _lam.issues(st, self.tess, st.mesh_size or self.auto_mesh_size())
        if (st.ortho or {}).get("layup"):
            from ..modules.structural import laminate
            if st.type not in solvers.LAYUP_TYPES + ("composite_damage",) or st.prestress:
                issues.append("A layup (Composite) is available in Static and Frequency studies (without pre-stress): "
                              "remove the layup or use one of those study types.")
            elif st.element == "hex" or st.adaptive:
                issues.append("A layup needs plain tetrahedra: choose Tetrahedra and switch adaptive refinement off "
                              "(Mesh).")
            elif len({int(b) for b in self.tess.face_body[:, 1]}) > 1:
                issues.append("A layup needs a part that is one solid body.")
            else:
                try:
                    laminate.stack(st.ortho, self.tess.nodes)
                except ValueError as e:
                    issues += [str(e)] if str(e) not in issues else []       # (laminate.issues may have said it)
        if st.type == "frequency" and st.prestress and not any(l.kind in sm.MECH_LOADS for l in st.loads):
            issues.append("Pre-stress is on but the study has no loads: add External Loads or switch Pre-stress off.")
        if st.type == "piezo" and not any(l.kind == "voltage" for l in st.loads):
            issues.append("Give a voltage to at least one electrode face (0 V on both electrodes = shorted sensor).")
        if st.type == "thermal_stress":
            th = [l for l in st.loads if l.kind in sm.THERMAL_LOADS]
            if th and not any(l.kind in ("temperature", "convection") for l in th):
                issues.append("The thermal loads need at least one temperature or convection condition: add one.")
            el = [l for l in st.loads if l.kind in sm.ELECTRIC_LOADS]
            if el and not any(l.kind == "voltage" for l in el):
                issues.append("Joule heating: give a voltage to at least one face (the electrical reference).")
            if el and not st.transient and not any(l.kind in ("temperature", "convection") for l in th):
                issues.append("Joule heating needs a temperature or convection condition that carries the heat away "
                              "(or solve over time: Thermal Properties > Over time).")
            issues += multiphysics.issues(st)
            if not th and abs(st.t_uniform - st.t_ref) < 1e-9 and not any(l.kind in sm.MECH_LOADS for l in st.loads):
                issues.append("Nothing to solve: add loads, or set a part temperature different from the reference "
                              "temperature (Thermal Properties).")
        if st.type == "thermal" and not any(l.kind == "temperature" for l in st.loads) and \
                not any(l.kind == "convection" for l in st.loads):
            issues.append("A thermal study needs a temperature or a convection condition.")
        if st.type not in sm.CONTACT_TYPES and any(c.get("type") == "contact" for c in st.connections):
            issues.append("Contact connections are solved in Static studies only: set them to Bonded or Free "
                          "(Connections).")
        if st.type != "thermal" and any(c.get("type") == "resistance" for c in st.connections):
            issues.append("A contact resistance is a thermal connection: set it to Bonded or Free (Connections).")
        try:
            st_eff, _geo = sm.effective_study(st, self.geometry)
        except ValueError:                  # contact in another study type: the issue above says what to do
            st_eff = st
        if st.type == "shell":
            from ..modules.shells import study as _shs
            issues += _shs.issues(st)
        from ..modules import cadmap as _cm
        issues += [i for i in _cm.lost_issues(st) if i not in issues]
        if self.tess is not None:
            # held, loaded, and numbers that can be meant (2026-12-25: until then any one fixture was enough)
            from ..modules.structural import precheck
            issues += [i for i in precheck.problems(st, self.tess, self.auto_mesh_size()) if i not in issues]
        names = [n for n in solvers.available_for(st_eff) if n not in self.disabled]
        if not names and not (st.type == "shell" and issues):
            issues.append("No solver installed for this study type can be used: switch one on (Solvers in the tree), or "
                          "install the solver pack and check it (Tools).")
        return issues, names

    def cautions(self):
        """What the user should look at once more although the study can run, in plain words (structural/precheck.py). It
        stands in the run's log and beside the results."""
        from ..modules.structural import precheck
        return precheck.cautions(self.study, self.tess, self.auto_mesh_size()) if self.tess is not None else []

    def run(self):
        """Start the run. True when it started; False when it did not, with the reason in self.not_run (review
        2026-12-24: Run All waited for good for a run that returned without starting, and it popped up in quiet
        mode)."""
        quiet = getattr(self, "_quiet", False)
        self.not_run = None
        if self.is_running():
            self.not_run = "it is already running"
            if not quiet:
                QMessageBox.information(self, "SolverStudio", "The study is already running.")
            return False
        if self._no_geometry():
            err = getattr(self, "geo_error", None)
            self.not_run = f"the geometry could not be loaded: {err}" if err else "the geometry is still loading"
            return False
        if not self.apply_open_panel():
            self.not_run = "a value in the open panel was refused"
            return False
        if self.tess is None:                       # (the panel's change loads the geometry again)
            self.not_run = "the geometry is loading again (a change in the panel reloads it)"
            self.statusBar().showMessage("The geometry is loading again - press Run when it is shown.", 15000)
            return False
        issues, names = self.preflight()
        if issues:
            self.not_run = "; ".join(issues)
            if quiet:                               # Run All lists the reason in its summary
                self.statusBar().showMessage(f"{self.study.name}: not run - {self.not_run}"[:300], 15000)
            else:
                QMessageBox.warning(self, "SolverStudio", "Fix these before running:\n\n- " + "\n- ".join(issues))
            return False
        import copy as _copy
        # connections applied, on copies: effective_study returns the study itself when there are none, and the worker
        # reads `st` - after a Stop an old worker must not read the study as it is edited (review 2026-12-24)
        st, geo_run = sm.effective_study(_copy.deepcopy(self.study), _copy.deepcopy(self.geometry))
        self._st_run = st
        look = self.cautions()
        auto_size = self.auto_mesh_size()           # (read here, in the window's thread: the worker reads no window state)
        self.close_panel()
        self.close_results()
        self.results, self.verdict, self.remarks = [], None, []      # belong to the previous run
        self.convergence = None
        self.adapt_info = None
        self.fsi_info = None
        dlg = QDialog(self)
        dlg.setWindowTitle(f"Running {self.study.name}")
        dlg.resize(760, 420)
        v = QVBoxLayout(dlg)
        self._msg = QLabel("Meshing...")
        v.addWidget(self._msg)
        bar = QProgressBar()
        bar.setRange(0, 0)
        v.addWidget(bar)
        log_view = QPlainTextEdit()
        log_view.setReadOnly(True)
        v.addWidget(log_view, 1)
        for t_ in look:
            log_view.appendPlainText("Please check: " + t_)
        row = QHBoxLayout()
        row.addStretch(1)
        stop_button(row, lambda: self._guard)
        v.addLayout(row)
        self._dlg = dlg
        dlg.finished.connect(dlg.deleteLater)     # closed = gone (it held the whole run log; 2026-12-13)
        # ... and forgotten: a dialog closed by the user mid-run must not be touched when the run ends (found
        # 2026-12-13: _run_done raised on the deleted dialog and the results were lost)
        dlg.finished.connect(lambda *_a, d=dlg: setattr(self, "_dlg", None) if self._dlg is d else None)
        g = self._guard = RunGuard(self, self.study.name, "struct")
        g.line.connect(log_view.appendPlainText)
        g.ended.connect(self._guard_ended)
        self.run_status = "running"
        self._tree()

        # what the worker reads is a snapshot, what it finds goes back in the payload: after a Stop the old worker
        # can still run for a while and must not change this window's study or run state (2026-12-13)
        snap, geo_snap, tess_snap = _copy.deepcopy(self.study), _copy.deepcopy(self.geometry), self.tess
        side = {"look": look}

        def work(log):
            size = st.mesh_size or auto_size
            mr, curv = MeshControls.gmsh_args(getattr(st, "mesher", "blended"), size,
                                              getattr(st, "mesh_min", 0.0), getattr(st, "mesh_circle", 12), 0.4)
            full_crack = bool(st.type == "static" and st.crack and st.crack.get("model") == "full")
            cf = None
            springback = st.type == "manufacturing" and (st.mfg or {}).get("process") == "springback"
            if st.type == "shell":
                # shells: the picked faces meshed as a surface, moved to the mid-surface; the display mesh is that
                # surface thickened back to the sheet (modules/shells/study.py)
                from ..modules.shells import study as _shs
                s_ = _shs.settings(st)
                if s_["kind"] == "frame":
                    if not st.mesh_size:
                        size = _shs.frame_auto_size(tess_snap)
                    log(f"Frame: beams from the bodies (element length {size:.3g} mm)...")
                elif not st.mesh_size:
                    size = _shs.auto_size(tess_snap, s_["faces"], s_["t"]) or size
                if s_["kind"] != "frame":
                    log(f"Shell mesh (element size {size:.3g} mm, quadrilaterals on the picked faces)...")
                m = _shs.view_mesh(st, geo_run, size, os.path.join(self.workdir, "mesh"), log=log, curvature=curv,
                                   min_ratio=mr)
                # a frame member section CalculiX cannot take (or not right in torsion): it is left out, with why
                if getattr(m, "frame", False):
                    import json
                    from ..modules.shells import members as _mem, run as _shr
                    with np.load(m.shell_data, allow_pickle=False) as z_:      # (closed: review 2026-12-24)
                        d_ = {k_: z_[k_] for k_ in z_.files}
                    for k_ in ("members", "conns", "bcs", "forces"):
                        d_[k_] = json.loads(str(d_[k_]))
                    d_["conns"] = [np.asarray(c_, int) for c_ in d_["conns"]]
                    mdl_ = _mem.to_model(d_, st.material, analysis=s_["analysis"])
                    why_all = []
                    for n_ in list(names):
                        why_ = _shr.supports(n_, mdl_)
                        if why_:
                            names.remove(n_)
                            why_all.append(f"{n_}: {why_}")
                            log(f"{n_} is not used for this frame: {why_}")
                    if not names:
                        # every solver left out: say why (review 2026-12-24: it ended as "single solver" with no
                        # result, and Results said "Run the study first")
                        raise RuntimeError("No installed solver can run this frame: " + "; ".join(why_all))
            elif st.type == "manufacturing" and (st.mfg or {}).get("process") == "airbend":
                # air bending: each solver meshes its own half sheet; the results are shown on the whole sheet
                from ..modules.manufacturing import airbend as _ab
                m = _ab.view_mesh(st, os.path.join(self.workdir, "mesh"))
                log("Air bending: the sheet and the tools are set by the process (each solver its own half sheet)")
            elif springback:
                # sheet-forming springback: its own structured strip mesh (modules/manufacturing/springback.py); the
                # solvers solve half of it, the results are shown on the whole strip
                from ..modules.manufacturing import springback as _sb
                m = _sb.view_mesh(st, os.path.join(self.workdir, "mesh"))
                log("Strip mesh (structured quadratic tetrahedra; the solvers use half of it, symmetric about the "
                    "middle):")
            elif st.element == "hex":
                from ..core import hexmesh
                log(f"Meshing (element size {size:.3g} mm, 27-node hexahedra)...")
                m = hexmesh.run_hexmesher(geo_run, size, 0.4, os.path.join(self.workdir, "mesh"))
            elif snap.adaptive and snap.type in ("static", "fatigue") and st.type == snap.type:
                from ..modules.structural import adapt
                log(f"Adaptive meshing (starting element size {size:.3g} mm, target "
                                      f"{snap.adapt_target:g} % estimated error, at most "
                                      f"{snap.adapt_passes} refinements)...")
                from ..modules.structural.convergence import PREFERRED
                a = adapt.refine(snap, geo_snap, os.path.join(self.workdir, "adaptive"), size,
                                 solver=next((n for n in PREFERRED if n in names), names[0]),
                                 target=snap.adapt_target / 100.0, passes=snap.adapt_passes,
                                 log=log)
                m = a.pop("mesh")
                side["adapt"] = a
                log(a["text"])
            else:
                geo_m = geo_run
                if (st.ortho or {}).get("layup"):
                    from ..modules.structural import laminate
                    geo_m = laminate.geometry_with_layup(geo_run, st.ortho, tess_snap.nodes)
                    log(f"Layup {laminate.describe(st.ortho)}: the part is cut at the ply "
                                          "interfaces.")
                if full_crack:
                    from ..modules.structural import crack_path
                    cf = crack_path.setup(st.crack, tess_snap)
                    geo_m = dict(geo_m, crack_surface={"polys": cf["polys"]},
                                 refine=list(geo_m.get("refine") or []) + cf["refine"])
                    log(f"Crack (full model, {st.crack['kind']}): embedded in the part, mesh "
                                          f"refined to {cf['h_tip']:.3g} mm at the tips.")
                elif st.type == "static" and st.crack:
                    from ..modules.structural import fracture
                    if fracture.is_embedded(st.crack):
                        # a crack given by its size: the mesher cuts the crack plane along the ellipse
                        ref = fracture.embedded_refinement(tess_snap, st.crack)
                        geo_m = dict(geo_m, crack_cut=fracture.imprint(st.crack))
                        log("Crack: the crack plane is cut along the crack's edge (inside: free "
                                              "crack face, outside: the ligament).")
                    else:
                        ref = fracture.refinement(tess_snap, st.crack)
                    geo_m = dict(geo_m, refine=list(geo_m.get("refine") or []) + ref)
                    log(f"Crack: mesh refined along the front to {ref[0]['size']:.3g} mm "
                                          f"(J-integral radius {ref[0]['radius'] / 1.5:.3g} mm).")
                quad = st.quadratic or full_crack
                log(f"Meshing (element size {size:.3g} mm, "
                                      f"{'10' if quad else '4'}-node tetrahedra)...")
                m = mesher.run_mesher(geo_m, "mesh2" if quad else "mesh", size,
                                      min(mr, cf["h_tip"] / size) if full_crack else mr,
                                      os.path.join(self.workdir, "mesh"), curvature=curv)
            log(m.summary())
            if st.type == "static" and st.fsi and st.fsi.get("flow_project"):
                # two-way coupling: flow <-> structure iterations with one solver; then every solver solves the
                # structure under the converged wall pressure (the usual cross-check)
                import copy
                from ..core.vtk_safe import off_thread
                from ..modules.structural import fsi
                from ..modules.structural.convergence import PREFERRED
                solver1 = next((n for n in PREFERRED if n in names), names[0])
                # the flow runs, their VTK result reading and SU2's meshing: in a child process (no VTK in this
                # worker thread - it deadlocked the window, 2026-12-13)
                cpl = off_thread(fsi.run_coupling, copy.deepcopy(st), m.path, os.path.join(self.workdir, "coupling"),
                                 solver1, log=log)
                side["fsi"] = cpl["info"]
                c = {"pfield": cpl["pfield"]}
                fcs = side["fsi"]["flow_cross"]
                log(f"Flow on the deformed wall, OpenFOAM vs SU2: {fcs[0]} "
                                      f"(largest difference {fcs[2] * 100:.2f} %) - {fcs[3]}")
                st_s = copy.deepcopy(st)
                # whether the coupling came to rest and the flow was confirmed goes with the results, into their verdict
                st_s.pfield_src = {"kind": "given", "flow": fsi.state(side["fsi"])}
                st_s.fsi, st_s.pfield = {}, [float(v) for v in c["pfield"]]
                side["st_run"] = st_s
            else:
                st_s = st
            # the solvers side by side as memory allows (each its own process and folder: the same answers as one
            # at a time - close-out C2, 2026-12-14); results in the order of `names`
            from ..core import sidebyside

            def solve_one(n_):
                log(f"Solving with {n_}...")
                r_ = solvers.run(n_, st_s, m, os.path.join(self.workdir, n_.replace(" ", "_")))
                log(f"  {n_}: done in {r_.seconds:.1f} s")
                return r_
            # (name, result) of the solvers that finished: a failed one is left out, so the growth below must not
            # pair `names` with the results by position (review 2026-12-24: it ran / attached to the wrong solver)
            done_ = sidebyside.run_all(names, solve_one, sidebyside.estimate_bytes(len(m.nodes)), log=log, named=True)
            res = [r_ for _n, r_ in done_]
            if full_crack and cf is not None:
                # full-model crack: K_I, K_II, K_III at every tip; with growth steps every solver turns and
                # advances the crack itself (new mesh and solve per step)
                from ..modules.structural import fracture, crack_path
                gcfg = fracture.growth_settings(st.crack)
                E_, nu_ = st.material["E"] * 1000.0, st.material["nu"]
                for n, r in done_:
                    if gcfg:
                        log(f"Crack growth with {n}: turning and advancing the crack...")
                        paris = gcfg if gcfg["C"] > 0 else None
                        r.crackfull = crack_path.grow(
                            st, geo_run, cf["paths"], cf["axis"], st.crack["kind"], n, size, cf["h_tip"],
                            gcfg["steps"], gcfg["da"], os.path.join(self.workdir, "growth", n.replace(" ", "_")),
                            paris=paris if paris else ({"m": gcfg["m"]} if gcfg["m"] > 0 else None),
                            log=log)
                    else:
                        frs = crack_path.fronts(m, cf["paths"], cf["axis"])
                        ks = crack_path.evaluate(m, r.disp, frs, E_, nu_, cf["h_tip"],
                                                 st.crack.get("state", "plane_strain"))
                        r.crackfull = dict(steps=[dict(step=0, paths=cf["paths"], K=ks,
                                                       lengths=[crack_path.path_length(p, st.crack["kind"] == "edge")
                                                                for p in cf["paths"]])],
                                           paths=cf["paths"], cycles=None, reason="steps")
            elif st.type == "static" and st.crack:
                from ..modules.structural import fracture
                if fracture.growth_settings(st.crack):
                    # crack growth: every solver advances the crack itself (new mesh and solve per step)
                    log("Crack growth: re-meshing and solving at every crack length...")
                    for n, r in done_:
                        wd_g = os.path.join(self.workdir, "growth", n.replace(" ", "_"))
                        if fracture.is_embedded(st.crack):
                            # the front of the mesh above is the start front (a curved one: step 0 is solved
                            # again on the front's own refinement)
                            r.growth = fracture.grow_embedded(st, geo_run, m, wd_g, n, size,
                                                              log=log)
                            continue
                        first = fracture.evaluate(m, r.disp, st)
                        first["nodes"] = len(m.nodes)
                        r.growth = fracture.grow(st, geo_run, tess_snap, wd_g, n, size, first=first,
                                                 log=log)
            side["remarks"] = self._look_at(st_s, m, res)          # (here: the stresses of a large model take a while)
            return (m, res, side)
        g.start(work)
        dlg.show()
        return True

    # ------------------------------------------------------------------ run state (Stop, Run All, closing the tab)
    def is_running(self):
        conv = getattr(self, "_conv_guard", None)       # a mesh convergence check is a run of its own
        return (self._guard is not None and self._guard.running) or (conv is not None and conv.running) or \
            self._sweep_guard() is not None

    def stop_run(self, reason="Stopped by the user"):
        conv = getattr(self, "_conv_guard", None)
        if conv is not None and conv.running:
            conv.stop(reason)
        sw_ = self._sweep_guard()
        if sw_ is not None:
            sw_.stop(reason)
        if self._guard is not None:
            self._guard.stop(reason)

    def _sweep_guard(self):
        """The running design study of this study (sweep_gui), or None: a run of its own too - Stop All, closing the
        tab and Exit see it (review 2026-12-24: its solvers ran on, unseen, after its dialog was closed)."""
        d = getattr(self, "_design", None)
        if d is None:
            return None
        try:
            from shiboken6 import isValid
            if not isValid(d):
                return None
            g = d.guard
            return g if g is not None and g.running else None
        except RuntimeError:                            # (the dialog was deleted meanwhile)
            return None

    def _guard_ended(self, payload, status, msg):
        """The run's one end (result, failure, Stop or a hung solver), passed on as before through bridge.done (Run
        All listens there too)."""
        self._guard = None
        self.run_status = status
        self.bridge.done.emit(payload if status == "done" else None, msg or "unknown error")

    @staticmethod
    def _look_at(st, mesh, results):
        """Can these numbers be true? [(level, sentence)] (structural/precheck.remarks)."""
        from ..modules.structural import precheck
        try:
            return precheck.remarks(st, mesh, results)
        except Exception as e:  # noqa: BLE001 - the results stand without it, and the window says that it is missing
            return [("warn", f"Whether these numbers can be true was not checked ({e}).")]

    def _run_done(self, payload, err):
        if payload is None:
            if self._dlg is not None:
                self._dlg.close()
                self._dlg = None
            if self.run_status == "stopped":
                self.statusBar().showMessage(f"{self.study.name}: stopped - {crash.plain(err)}", 15000)
            else:
                self.run_status = "failed"
                # the reason in plain words (no traceback); Run All lists it in its summary instead of a pop-up
                crash.run_failed(self, self.study.name, err, quiet=getattr(self, "_quiet", False))
            self._tree()
            return
        self.mesh, self.results, side = payload
        self.adapt_info = side.get("adapt")
        self.fsi_info = side.get("fsi")
        if "st_run" in side:
            self._st_run = side["st_run"]
        # the first-failure index with the composite as it was solved (until 2026-12-25 with the study as it is now: a ply
        # angle or a strength edited while the run was on gave the new layup the old solution's index)
        from ..modules.structural import composite_failure
        composite_failure.add_index(getattr(self, "_st_run", None) or self.study, self.mesh, self.results)
        if self.study.type == "static" and (self.study.crack or {}).get("model") == "full":
            for r in self.results:
                r.fracture = {"full": getattr(r, "crackfull", None)} if getattr(r, "crackfull", None) else None
        elif self.study.type == "static" and self.study.crack and not getattr(self.mesh, "is_hex", False):
            from ..modules.structural import fracture
            for r in self.results:
                if r.disp is not None:
                    try:
                        r.fracture = fracture.evaluate(self.mesh, r.disp, self.study)
                        if getattr(r, "growth", None):
                            r.fracture["growth"] = r.growth
                    except Exception as e:  # noqa: BLE001 - shown in Results, the run itself is valid
                        r.fracture = None
                        self.log_note = f"Crack evaluation failed: {e}"
        self.verdict = solvers.verdict(getattr(self, "_st_run", None) or self.study, self.results)
        self.remarks = side["remarks"] if "remarks" in side else \
            self._look_at(getattr(self, "_st_run", None) or self.study, self.mesh, self.results)
        self.remarks = self.remarks + [("warn", t_) for t_ in side.get("look") or []]
        if self._dlg is not None:
            self._dlg.accept()
            self._dlg = None
        self._save_results_cache()
        self._tree()
        self.show_results()

    # ------------------------------------------------------------------ results cache (close-out C2)
    _RESULTS_CACHE = "results_cache.pkl"

    def _results_key(self):
        """A content hash of everything a result depends on: the study's settings, the geometry (its files' bytes),
        the solvers switched off, the solver code and the Windows solver pack. '' = not cacheable."""
        import dataclasses
        import hashlib
        import json as _json
        try:
            h = hashlib.sha256()
            h.update(_json.dumps(dataclasses.asdict(self.study), sort_keys=True, default=str).encode())
            h.update(mesher.mesh_key({"geometry": self.geometry}).encode())
            h.update(_json.dumps(sorted(self.disabled)).encode())
            base = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "modules")
            for root_, _d, files in sorted(os.walk(base)):
                for f_ in sorted(files):
                    if f_.endswith(".py"):
                        st_ = os.stat(os.path.join(root_, f_))
                        h.update(f"{f_}:{st_.st_size}:{int(st_.st_mtime)}".encode())
            from ..core import native
            h.update(_json.dumps(native.manifest(), sort_keys=True, default=str).encode())
            from ..modules.structural import pfield
            h.update(_json.dumps(pfield.fingerprint(self.study)).encode())       # the Flow study's files, for its pressure
            return h.hexdigest()
        except Exception:  # noqa: BLE001
            return ""

    def _save_results_cache(self):
        """After a run: its results kept beside the run, so the restored study shows them at once. The file is signed
        with this user's key (_cache_key): only a cache this program wrote is ever read back."""
        import hashlib
        import hmac
        import pickle
        key = self._results_key()
        if not key or not self.results or self.mesh is None:
            return
        try:
            mp = getattr(self.mesh, "path", None)
            rec = {"key": key, "mesh_path": mp, "mesh_id": file_id(mp) if mp else None, "results": self.results,
                   "adapt": getattr(self, "adapt_info", None), "fsi": getattr(self, "fsi_info", None),
                   "st_run": getattr(self, "_st_run", None), "remarks": self.remarks}
            tmp = os.path.join(self.workdir, self._RESULTS_CACHE + ".part")
            mac = hmac.new(_cache_key(), digestmod=hashlib.sha256)

            class _Signed:                          # pickle writes through it: the signature of every byte
                def __init__(self, fh):
                    self.fh = fh

                def write(self, b):
                    mac.update(b)
                    return self.fh.write(b)
            with open(tmp, "wb") as fh:
                fh.write(_CACHE_MAGIC)
                pickle.dump(rec, _Signed(fh), protocol=pickle.HIGHEST_PROTOCOL)
                fh.write(mac.digest())
            os.replace(tmp, os.path.join(self.workdir, self._RESULTS_CACHE))
        except Exception:  # noqa: BLE001 - a cache only
            pass

    def _load_results_cache(self):
        """A study opened again (restored after a restart) whose set-up, geometry, solvers and code are unchanged:
        its last results are shown at once instead of solving again. True when they were restored.
        The work folder may come from a study file (anyone's), and unpickling a planted file runs code: the cache is
        read only when its signature is this user's (review 2026-12-24)."""
        import hashlib
        import hmac
        import pickle
        p = os.path.join(self.workdir, self._RESULTS_CACHE)
        if self.results or not os.path.exists(p):
            return False
        try:
            with open(p, "rb") as fh:
                if fh.read(len(_CACHE_MAGIC)) != _CACHE_MAGIC:
                    return False                    # not a signed cache (or one of an older version): solve again
                n = os.fstat(fh.fileno()).st_size - len(_CACHE_MAGIC) - 32
                if n <= 0:
                    return False
                mac, left = hmac.new(_cache_key(), digestmod=hashlib.sha256), n
                while left > 0:
                    b = fh.read(min(1 << 20, left))
                    if not b:
                        return False
                    mac.update(b)
                    left -= len(b)
                if not hmac.compare_digest(fh.read(32), mac.digest()):
                    return False                    # not written by this user's program: never unpickled
                fh.seek(len(_CACHE_MAGIC))
                rec = pickle.load(fh)
            if rec.get("key") != self._results_key() or not rec.get("mesh_path") or not os.path.exists(rec["mesh_path"]):
                return False
            if rec.get("mesh_id") != file_id(rec["mesh_path"]):
                return False                        # the mesh file was written again since (a later, stopped run)
            from ..core.mesher import MeshData
            self.remarks = rec["remarks"]           # (first: a cache without them leaves nothing half loaded)
            self.mesh = MeshData(rec["mesh_path"])
            self.results = rec["results"]
            self.adapt_info, self.fsi_info = rec.get("adapt"), rec.get("fsi")
            if rec.get("st_run") is not None:
                self._st_run = rec["st_run"]
            self.verdict = solvers.verdict(getattr(self, "_st_run", None) or self.study, self.results)
            self.run_status = "done"
            self.statusBar().showMessage(f"{self.study.name}: results of the last run shown (nothing has changed since)",
                                         15000)
            return True
        except Exception:  # noqa: BLE001 - an unreadable cache: solve again
            return False

    # ------------------------------------------------------------------ results
    def show_results(self):
        if not self.results:
            QMessageBox.information(self, "SolverStudio", "Run the study first.")
            return
        self.close_panel()
        if self.results_panel is None:
            self.results_panel = StructResultsPanel(self)
            self.left.addWidget(self.results_panel)
        self.left.setCurrentWidget(self.results_panel)

    def close_results(self):
        if self.results_panel is not None:
            self.viewer.probe_mode = False
            for sig, slot in ((self.viewer.sig.point_clicked, self.results_panel._probe_click),
                              (self.viewer.sig.section_changed, self.results_panel._section_follow)):
                try:
                    sig.disconnect(slot)
                except (RuntimeError, TypeError):
                    pass
            self.left.removeWidget(self.results_panel)
            self.results_panel.deleteLater()
            self.results_panel = None
            self.left.setCurrentWidget(self.tree)
            self.redraw()


class ConvergenceDialog(QDialog):
    """Result of the mesh convergence check: values on three meshes, extrapolated value, error band."""

    def __init__(self, parent, res):
        super().__init__(parent)
        from ..modules.structural import convergence as cv
        self.setWindowTitle("Mesh convergence check")
        self.resize(980, 420)
        lay = QVBoxLayout(self)
        status, text = cv.summary(res)
        ban = QLabel(f"<b>{text}</b>")
        ban.setWordWrap(True)
        ban.setStyleSheet(f"color:white;background:{'#1e7d32' if status == 'converged' else '#b26a00'};padding:8px;"
                          "border-radius:4px;")
        lay.addWidget(ban)
        heads = ["Result"] + [f"{h:.3g} mm\n{c:,} cells" for h, c in zip(res["sizes"], res["cells"])] + \
            ["Extrapolated\n(zero element size)", "Est. error of\nthe finest mesh", "Behaviour"]
        self.table = tbl = QTableWidget(len(res["rows"]), len(heads))
        tbl.setHorizontalHeaderLabels(heads)
        for i, (k, vals, r) in enumerate(res["rows"]):
            tbl.setItem(i, 0, QTableWidgetItem(k))
            for j, v in enumerate(vals):
                tbl.setItem(i, j + 1, QTableWidgetItem(f"{v:.6g}"))
            n = len(vals)
            tbl.setItem(i, n + 1, QTableWidgetItem("-" if r["extrapolated"] is None else f"{r['extrapolated']:.6g}"))
            tbl.setItem(i, n + 2, QTableWidgetItem(f"± {r['gci'] * 100:.2g} %"))
            tbl.setItem(i, n + 3, QTableWidgetItem(cv.describe(r)))
        tbl.resizeColumnsToContents()
        tbl.horizontalHeader().setStretchLastSection(True)
        tbl.verticalHeader().setVisible(False)
        tbl.setEditTriggers(QAbstractItemView.NoEditTriggers)
        lay.addWidget(tbl, 1)
        note = QLabel(f"<span style='color:#555'>Solver: {res['solver']}, {res['seconds']:.0f} s. The estimated error is "
                      "the grid convergence index (Richardson extrapolation over the three meshes, safety factor "
                      "1.25); for a sequence that oscillates or does not settle it is 3 x the last change and no "
                      "extrapolated value is given. It measures the mesh error only - not the accuracy of the loads, "
                      "material data or idealisation. The check is added to the analysis report.</span>")
        note.setWordWrap(True)
        lay.addWidget(note)
        b = QPushButton("Close")
        b.clicked.connect(self.accept)
        lay.addWidget(b)


def _view_study(st):
    """The study as the results views see it: a shell study is shown as its analysis (static / frequency /
    buckling) - its results are those of that analysis on the shell's display mesh."""
    if getattr(st, "type", "") != "shell":
        return st
    import copy as _c
    v = _c.copy(st)
    v.type = (st.shell or {}).get("analysis", "static")
    if v.type == "frequency":
        v.n_modes = int((st.shell or {}).get("n_modes", 6))
    if v.type == "buckling":
        v.n_buckling = int((st.shell or {}).get("n_modes", 6))
    return v


class StructResultsPanel(QWidget):
    def showEvent(self, ev):
        super().showEvent(ev)
        self._flow_says()                    # (the Flow study may have run again in its own tab meanwhile)

    def _flow_says(self):
        """The sentences about the Flow study behind the pressure, amber when it has changed since this result."""
        flow, status = getattr(self, "_flow", (None, ""))
        if flow and self.flow_lab is not None:
            import html as _html
            from ..modules.structural import pfield
            self.flow_lab.setText("<b>Pressure from the Flow study</b><br>" + "<br>".join(
                "&bull; " + _html.escape(t) for t in pfield.under_results(flow, status)))
            self.flow_lab.setStyleSheet(f"color:#1d2733;background:{'#fde3c0' if pfield.outdated(flow) else '#eef3f8'};"
                                        "padding:6px;border-radius:4px;")

    def __init__(self, ws: StructuralWorkspace):
        super().__init__()
        self.ws = ws
        st = _view_study(ws.study)
        # the content scrolls (as the property panels do): with a crack's text, its K_I graph or a response curve it is
        # taller than a laptop window, and squeezed widgets were cut off (seen 2026-12-11 on the crack results)
        from PySide6.QtWidgets import QScrollArea, QFrame, QSizePolicy
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        self._scroll = QScrollArea()
        self._scroll.setWidgetResizable(True)
        self._scroll.setFrameShape(QFrame.NoFrame)
        self._scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        inner = QWidget()
        # as wide as the pane, never wider: the texts wrap to it as before (a scroll area otherwise widens its content
        # to the content's own minimum width and cuts it off on the right)
        inner.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        self._scroll.setWidget(inner)
        outer.addWidget(self._scroll)
        lay = QVBoxLayout(inner)
        status, names, rows, worst = ws.verdict
        # the tolerance of the study as it was solved (a Static study with contact connections runs as Contact)
        tol = solvers.tol_text((getattr(ws, "_st_run", None) or st).type)
        flow = next((r.flow for r in ws.results if getattr(r, "flow", None)), None)
        txt = {"verified": f"VERIFIED by {len(names)} independent solvers (largest difference {worst * 100:.2g} %, "
                           f"tolerance {tol})",
               "disagree": f"UNVERIFIED: the solvers disagree by {worst * 100:.3g} % (tolerance {tol}). "
                           f"Do not use these numbers until the cause is found.",
               "single": ("NOT CROSS-CHECKED: only one solver gave a result." if len(names) < 2 else
                          "NOT CROSS-CHECKED: the solvers gave no result in common to compare."),
               "partial": f"PARTLY CROSS-CHECKED: the solvers agree where both gave a value (largest difference "
                          f"{worst * 100:.2g} %, tolerance {tol}); some results came from one solver only (see the "
                          "table).",
               "unconverged": ("NOT CONVERGED: the damage solution was not found at every load increment - "
                               if st.type == "composite_damage" else
                               "NOT CONVERGED: the two-way coupled iteration found no solution - ") + "; ".join(
                   f"{s.split(' ')[0]}: {msg}" for s, msg in multiphysics.not_converged(ws.results)) +
                          ". The fields below are the last iterate, NOT a solution: do not use them.",
               "flow": ""}[status]
        col = {"verified": "#1e7d32", "disagree": "#c62828", "single": "#b26a00", "partial": "#b26a00",
               "unconverged": "#c62828", "flow": "#b26a00"}[status]
        if flow and (status == "flow" or flow["level"] == "unconverged"):
            from ..modules.structural import pfield
            txt, col = pfield.banner(flow, worst, tol), FLOW_COLOUR[flow["level"]]
        self.fat_lab = None
        if st.type == "fatigue":
            from ..modules.structural import fatigue as ft
            txt = ft.banner(st, status, rows, worst, tol, len(names)) or txt
            self.fat_lab = fatigue_notes(ws)
        self.look_labs = [result_remarks(ws, k) for k in ("stop", "warn", "note")]
        if self.look_labs[0] and status not in ("disagree", "unconverged"):
            # solvers that agree on a number that cannot be true (2026-12-25: green, "VERIFIED")
            txt, col = ("DO NOT USE: " + (f"the {len(names)} solvers agree, but " if len(names) > 1 else "") +
                        "this result cannot be true. The reason stands below."), "#c62828"
        if st.type == "creep":
            from ..modules.structural import creep
            say = creep.banner(getattr(ws, "_st_run", None) or st, status, ws.results, worst, tol)
            txt, col = (say, "#c62828") if say else (txt, col)
        ban = QLabel(f"<b>{txt}</b>")
        ban.setWordWrap(True)
        ban.setStyleSheet(f"color:white;background:{col};padding:8px;border-radius:4px;")
        lay.addWidget(ban)
        for lab in self.look_labs[:2]:
            if lab:
                lay.addWidget(lab)
        if self.fat_lab:
            lay.addWidget(self.fat_lab)
        self.creep_labs = [creep_notes(ws, k) for k in ("stop", "note")] if st.type == "creep" else [None, None]
        if self.creep_labs[0]:
            lay.addWidget(self.creep_labs[0])
        from . import evidence
        self.evidence = evidence.add(lay, (getattr(ws, "_st_run", None) or st).type, st, ws.mesh)
        if self.creep_labs[1]:
            lay.addWidget(self.creep_labs[1])
        if self.look_labs[2]:
            lay.addWidget(self.look_labs[2])
        self.comp_lab = composite_note(ws)
        if self.comp_lab:
            lay.addWidget(self.comp_lab)
        self.flow_lab, self._flow = None, (flow, status)
        if flow:                             # what the flow's pressure is made of, and what it leaves out
            self.flow_lab = QLabel()
            self.flow_lab.setWordWrap(True)
            self.flow_lab.setTextInteractionFlags(Qt.TextSelectableByMouse)
            self._flow_says()
            lay.addWidget(self.flow_lab)
        self.cpl_lab = self.cpl_plot = None
        nt = solver_notes(ws)
        if nt is not None:
            lay.addWidget(nt)
        cres = [r for r in ws.results if r.coupling and st.type != "composite_damage"]
        if cres:
            # two-way coupling: each solver's convergence history (residual per iteration, or per time step)
            self.cpl_lab = QLabel(coupling_text(ws))
            self.cpl_lab.setWordWrap(True)
            ok_all = all(r.coupling.get("converged") for r in cres)
            self.cpl_lab.setStyleSheet(f"color:white;background:{'#1e7d32' if ok_all else '#c62828'};padding:6px;"
                                       "border-radius:4px;")
            lay.addWidget(self.cpl_lab)
            curves = []
            for r, colr in zip(cres, ("#c62828", "#1565c0", "#2e7d32")):
                h = np.asarray(r.coupling.get("history") or [], float)
                if len(h):
                    curves.append((r.solver.split(" ")[0], h[:, 0], np.maximum(h[:, 1], 1e-16), colr))
            if curves:
                self.cpl_plot = ResponsePlot([(n, x, y) for n, x, y, _c in curves], marks=[], unit="",
                                             logy=True, ylabel="coupling residual (log)",
                                             xlabel="s" if st.transient else "(iteration)", decades=14)
                self.cpl_plot.setMinimumHeight(170)
                lay.addWidget(self.cpl_plot)
        ad = getattr(ws, "adapt_info", None)
        self.adapt_lab = None
        if ad:
            self.adapt_lab = QLabel(ad["text"] + ".")
            self.adapt_lab.setWordWrap(True)
            self.adapt_lab.setStyleSheet(f"color:white;background:{'#1e7d32' if ad['status'] == 'reached' else '#b26a00'};"
                                         "padding:6px;border-radius:4px;")
            lay.addWidget(self.adapt_lab)
        self.fsi_lab = None
        fi = getattr(ws, "fsi_info", None)
        if fi:
            hrows = "".join(f"<tr><td align='right'>{h['iteration']}</td><td align='right'>{h['max_disp']:.5g}</td>"
                            f"<td align='right'>{h['change']:.3g}</td></tr>" for h in fi["history"])
            fc = fi.get("flow_cross") or ("not run", [], 0.0, "")
            crows = "".join(f"<tr><td>{k}</td><td align='right'>{'-' if a is None else f'{a:.5g}'}</td>"
                            f"<td align='right'>{'-' if b is None else f'{b:.5g}'}</td>"
                            f"<td align='right'>{'-' if sp is None else f'{sp * 100:.2f} %'}</td></tr>"
                            for k, a, b, sp in fc[1])
            word = {"verified": "VERIFIED - OpenFOAM and SU2 agree", "disagree": "UNVERIFIED - OpenFOAM and SU2 disagree",
                    "unsupported": "not cross-checked", "failed": "not cross-checked (SU2 failed)",
                    "unconverged": "not confirmed"}.get(fc[0], fc[0])
            ser = fi.get("series")
            srows = ""
            if ser:
                srows = (f"<br>{ser['text']}<table cellspacing='6'><tr><th>time (s)</th><th>inlet factor</th>"
                         "<th>largest wall displacement (mm)</th><th>iterations</th><th>converged</th></tr>" +
                         "".join(f"<tr><td align='right'>{q['t']:g}</td><td align='right'>{q['factor']:g}</td>"
                                 f"<td align='right'>{q['max_disp']:.5g}</td><td align='right'>{q['iterations']}</td>"
                                 f"<td>{'yes' if q['converged'] else 'NO'}</td></tr>" for q in ser["points"]) +
                         "</table>The rest of this page shows the last instant.<br>")
            self.fsi_lab = QLabel(fi["text"] + srows + "<table cellspacing='6'><tr><th>iteration</th><th>largest wall "
                                  "displacement (mm)</th><th>change (mm)</th></tr>" + hrows + "</table>"
                                  f"<b>Flow on the deformed wall: {word}</b> ({fc[3]})"
                                  + ("<table cellspacing='6'><tr><th>goal</th><th>OpenFOAM</th><th>SU2</th>"
                                     "<th>difference</th></tr>" + crows + "</table>" if crows else ""))
            self.fsi_lab.setWordWrap(True)
            col = "#c62828" if not fi["converged"] else ("#1e7d32" if fc[0] == "verified" else "#b26a00")
            self.fsi_lab.setStyleSheet(f"color:white;background:{col};padding:6px;border-radius:4px;")
            lay.addWidget(self.fsi_lab)
        self.crack_lab = None
        if _view_study(ws.study).type == "static" and ws.study.crack:
            self.crack_lab = QLabel(crack_text(ws))
            self.crack_lab.setWordWrap(True)
            self.crack_lab.setStyleSheet("color:#1d2733;background:#eef3f8;padding:6px;border-radius:4px;")
            lay.addWidget(self.crack_lab)
        tbl = QTableWidget(len(rows), len(names) + 2)
        tbl.setMinimumHeight(min(60 + 30 * len(rows), 220))       # not squeezed to nothing inside the scroll area
        tbl.setHorizontalHeaderLabels(["Result"] + [n.split(" ")[0] for n in names] + ["Difference"])
        for i, (k, vals, spread) in enumerate(rows):
            tbl.setItem(i, 0, QTableWidgetItem(k))
            for j, v in enumerate(vals):
                word = ft.cell(st, k, v) if st.type == "fatigue" else None
                tbl.setItem(i, j + 1, QTableWidgetItem(word or ("-" if v is None else f"{v:.6g}")))
            tbl.setItem(i, len(names) + 1, QTableWidgetItem("" if spread is None else f"{spread * 100:.3g} %"))
        for i in range(tbl.rowCount()):
            tbl.item(i, 0).setToolTip(tbl.item(i, 0).text())
        tbl.resizeColumnsToContents()
        tbl.horizontalHeader().setStretchLastSection(True)
        tbl.verticalHeader().setVisible(False)
        tbl.setEditTriggers(QAbstractItemView.NoEditTriggers)
        lay.addWidget(tbl, 1)
        g = QGroupBox("Plot")
        f = QFormLayout(g)
        self.view = None
        if st.type in ("thermal", "thermal_stress"):
            self.view = QComboBox()
            self.view.addItem(icon("results"), "Simulation view (colour plot)", "sim")
            self.view.addItem(icon("body"), "Actual view (how the part looks: glow, softening, melting)", "actual")
            self.view.setToolTip("Actual view: the part in its material's look, glowing like a black body above "
                                 "525 °C (the Draper point), glossy where it is softened or molten, with the melting "
                                 "and softening temperatures drawn as lines. The section view shows the inside.")
            f.addRow("View", self.view)
        elif st.type == "creep":
            self.view = QComboBox()
            self.view.addItem(icon("results"), "Simulation view (colour plot)", "sim")
            self.view.addItem(icon("body"), "Actual view (the part as it creeps, true scale)", "actual")
            self.view.setToolTip("Actual view: the part at its true (unscaled) deformation at the slider's time, in "
                                 "its material's look, with its shape before loading as an outline")
            f.addRow("View", self.view)
        self.solver = QComboBox()
        for r in ws.results:
            self.solver.addItem(r.solver)
        f.addRow("Solver", self.solver)
        self.field = QComboBox()
        if st.type in ("static", "contact", "thermal_stress"):
            # a shell / frame study whose solvers gave no stress: displacement only (review 2026-12-24)
            if not (ws.study.type == "shell" and not any(
                    r.vm is not None and np.shape(r.vm) == (len(ws.mesh.nodes),) for r in ws.results)):
                self.field.addItem("von Mises stress [MPa]", "vm")
            self.field.addItem("Displacement [mm]", "disp")
            if ws.results and ws.results[0].fidx is not None:
                from ..modules.structural import composite_failure as cf
                ran = (getattr(ws, "_st_run", None) or st).ortho
                self.field.addItem(f"Composite failure index ({cf.CRITERIA.get(ran.get('criterion', 'tsai_wu'))})",
                                   "cf_idx")
            if st.type == "thermal_stress":
                self.field.addItem("Temperature [°C]", "temp")
                if ws.results and ws.results[0].volt is not None:
                    self.field.addItem("Electric potential [V]", "volt")
        elif st.type == "fatigue":
            self.field.addItem("Life [log10 blocks]" if st.fat_history else "Life [log10 cycles]", "f_life")
            self.field.addItem("Damage at the design life", "f_dmg")
            self.field.addItem("Load factor of safety (for the design life)", "f_fos")
            self.field.addItem("von Mises stress at full load [MPa]", "vm")
        elif st.type == "nonlinear":
            self.field.addItem("von Mises stress (solver) [MPa]", "nl_vm")
            if st.plastic:
                self.field.addItem("Equivalent plastic strain", "nl_peeq")
            self.field.addItem("Displacement [mm]", "disp")
        elif st.type in ("frequency", "buckling", "acoustic", "em_cavity"):
            n = len(ws.results[0].freqs or ws.results[0].factors or [])
            for i in range(n):
                self.field.addItem(f"Mode {i + 1}", ("mode", i))
        elif st.type == "piezo":
            self.field.addItem("Displacement [mm]", "disp")
            self.field.addItem("Electric potential [V]", "temp")
        elif st.type == "dynamic":
            self.field.addItem("Displacement over time [mm]", "dyn_u")
            self.field.addItem("von Mises stress over time [MPa]", "dyn_vm")
        elif st.type == "harmonic":
            self.field.addItem("Displacement amplitude at the peak [mm]", "h_amp")
            self.field.addItem("von Mises stress at the peak, worst instant [MPa]", "vm")
            self.field.addItem("Displacement at the peak, worst instant [mm]", "disp")
        elif st.type == "shock":
            self.field.addItem("Displacement, combined [mm]", "rs_u")
            self.field.addItem("von Mises stress of the combined components [MPa]", "rs_vm")
        elif st.type == "creep":
            self.field.addItem("Displacement over time [mm]", "creep_u")
            self.field.addItem("von Mises stress at the end [MPa] (after the creep)", "creep_vm")
            self.field.addItem("Creep strain at the end", "creep_e")
        elif st.type == "electric":
            self.field.addItem("Electric potential [V]", "temp")
        elif st.type == "acoustic_harm":
            from ..modules.structural.model import spl_db, spl_ref
            r0 = ws.results[0]
            pref = spl_ref(st)                  # 20 uPa in a gas, 1 uPa in a liquid
            for i, fq in enumerate(r0.freqs or []):
                spl = float(spl_db([r0.pprobe[i]], pref)[0]) if r0.pprobe is not None else float("nan")
                self.field.addItem(f"|p| at {fq:g} Hz [Pa]  (probe {spl:.1f} dB re {pref * 1e6:g} µPa)", ("hp", i))
        elif st.type == "composite_damage":
            from .damage_gui import FIELDS as _CDF
            self.field.addItem("Displacement at the largest load [mm]", "disp")    # (it may not be the ultimate one)
            for k_, lab_, _a in _CDF:
                self.field.addItem(lab_, k_)
        elif st.type == "vibroacoustic":
            v0 = (ws.results[0].vibro or {}) if ws.results else {}
            for i, fq in enumerate(v0.get("va_mf", [])):
                self.field.addItem(f"Coupled mode {i + 1}: {fq:.5g} Hz - structure", ("va_mu", i))
                self.field.addItem(f"Coupled mode {i + 1}: {fq:.5g} Hz - sound pressure", ("va_mp", i))
            for i, fq in enumerate(v0.get("va_f", [])):
                self.field.addItem(f"|p| at {fq:g} Hz [Pa]", ("va_p", i))
                self.field.addItem(f"Displacement at {fq:g} Hz (in phase with the load) [mm]", ("va_u", i))
        elif st.type == "manufacturing" and ws.results and (ws.results[0].mfg or {}).get("process") == "airbend":
            self.field.addItem("Displacement after release [mm] (released shape, true scale)", "ab_u")
        elif st.type == "manufacturing" and ws.results and (ws.results[0].mfg or {}).get("process") == "springback":
            # sheet-forming springback: the strip at its true shape (no exaggeration)
            self.field.addItem("Residual stress along the strip after release [MPa] (released shape)", "sb_res")
            self.field.addItem("Stress along the strip under load [MPa] (bent shape)", "sb_load")
            self.field.addItem("Residual von Mises stress [MPa] (released shape)", "sb_vm")
            self.field.addItem("Equivalent plastic strain (released shape)", "sb_pe")
            self.field.addItem("Displacement after release [mm] (released shape)", "sb_u")
            self.field.addItem("Displacement under load [mm] (bent shape)", "sb_ul")
        else:
            self.field.addItem("Temperature [°C]", "temp")
            if ws.results and ws.results[0].liquid_frames is not None:
                self.field.addItem("Liquid fraction (melting, latent heat included)", "liquid")
            if st.type == "manufacturing" and ws.results and ws.results[0].mfg:
                if ws.results[0].mfg.get("process") == "casting":
                    self.field.addItem("Solidification time [s] (0 = mould / never molten)", "mfg_ts")
                self.field.addItem("Peak temperature [°C]", "mfg_tp")
                if ws.results[0].mfg.get("mech_solver") and ws.results[0].disp is not None:
                    self.field.addItem("Residual von Mises stress [MPa] (the solver's own, plasticity included)",
                                       "mfg_vm")
                    self.field.addItem("Distortion [mm]", "mfg_u")
                    self.field.addItem("Equivalent plastic strain", "mfg_pe")
        f.addRow("Result", self.field)
        self.scale = QSlider(Qt.Horizontal)
        self.scale.setRange(0, 100)
        self.scale.setValue(50)
        f.addRow("Deformation scale", self.scale)
        # transient results: a time slider over the saved frames
        self.time = QSlider(Qt.Horizontal)
        self.time_lab = QLabel("")
        r0 = ws.results[0] if ws.results else None
        self.has_time = bool(r0 is not None and r0.frames is not None and len(r0.frames) > 1)
        if self.has_time:
            self.time.setRange(0, len(r0.frames) - 1)
            self.time.setValue(len(r0.frames) - 1)
            f.addRow("Time", self.time)
            f.addRow("", self.time_lab)
            self.time.valueChanged.connect(self.redraw)
        self.hist = None
        if st.type == "dynamic" and r0 is not None and r0.hist_u is not None:
            def curves(r):
                hu = np.asarray(r.hist_u)
                return [("X", hu[:, 0], "#c62828"), ("Y", hu[:, 1], "#2e7d32"), ("Z", hu[:, 2], "#1565c0")]
            self.hist = HistoryPlot(r0.hist_t, curves(r0))
            pn = ws.mesh.nodes[sm.dyn_probe_node(st, ws.mesh)]
            hl = QLabel()
            f.addRow(hl)
            f.addRow(self.hist)

            def follow(_i=None):
                # the history of the solver shown in the 3-D view (found 2026-12-13: always the first solver's)
                r = ws.results[self.solver.currentIndex()]
                if r.hist_u is None:
                    return
                self.hist.t, self.hist.curves = np.asarray(r.hist_t, float), curves(r)
                self.hist.update()
                hl.setText(f"Displacement of the point ({pn[0]:.4g}, {pn[1]:.4g}, {pn[2]:.4g}) mm over time "
                           f"({r.solver.split(' ')[0]}):")
            follow()
            self.solver.currentIndexChanged.connect(follow)
        self.resp = self.psd_plot = self.harm_lab = None
        if st.type == "harmonic" and r0 is not None and r0.harm:
            from ..modules.structural import harmonic as hm
            hr = [r for r in ws.results if r.harm]
            self.resp = ResponsePlot([(r.solver.split(" ")[0], r.harm["h_f"], hm.amplitude(r.harm["h_u"])) for r in hr],
                                     marks=r0.freqs or [], unit="mm", logy=True, ylabel="amplitude")
            pn = ws.mesh.nodes[int(np.ravel(r0.harm["h_probe"])[0])]
            f.addRow(QLabel(f"Displacement amplitude at the response point ({pn[0]:.4g}, {pn[1]:.4g}, {pn[2]:.4g}) mm "
                            "(dashed: natural frequencies):"))
            f.addRow(self.resp)
            if r0.harm.get("psd_f") is not None:
                self.psd_plot = ResponsePlot([(r.solver.split(" ")[0], r.harm["psd_f"], r.harm["psd_u"]) for r in hr
                                              if r.harm.get("psd_f") is not None], marks=r0.freqs or [],
                                             unit="mm²/Hz", logy=True, logx=True, ylabel="response PSD")
                f.addRow(QLabel("Random vibration: response PSD at the response point:"))
                f.addRow(self.psd_plot)
            self.harm_lab = QLabel(harmonic_text(ws))
            self.harm_lab.setWordWrap(True)
            f.addRow(self.harm_lab)
        self.rs_lab = self.rs_table = None
        if st.type == "shock" and r0 is not None and r0.shock:
            self.rs_lab = QLabel(shock_text(ws))
            self.rs_lab.setWordWrap(True)
            f.addRow(self.rs_lab)
            f.addRow(QLabel("Modes of the solver shown (participation factor, effective mass and its share of the "
                            "total mass, Sa):"))
            self.rs_table = QTableWidget()
            self.rs_table.setMinimumHeight(180)
            self.rs_table.verticalHeader().setVisible(False)
            self.rs_table.setEditTriggers(QAbstractItemView.NoEditTriggers)
            f.addRow(self.rs_table)
            self.solver.currentIndexChanged.connect(self._fill_modes)
            self._fill_modes()
        self.cd_lab, self.cd_plots = None, []
        if st.type == "composite_damage" and ws.results:
            from . import damage_gui
            self.cd_lab = QLabel(damage_gui.text(ws))
            self.cd_lab.setWordWrap(True)
            f.addRow(self.cd_lab)
            for title, unit, cv, xl in damage_gui.curves(ws):
                pl_ = ResponsePlot(cv, unit=unit, logy=False, ylabel=unit, xlabel=xl)
                f.addRow(QLabel(title + ":"))
                f.addRow(pl_)
                self.cd_plots.append(pl_)
        self.mfg_lab, self.mfg_plots = None, []
        if st.type == "manufacturing" and ws.results:
            from . import mfg_gui
            self.mfg_lab = QLabel(mfg_gui.text(ws))
            self.mfg_lab.setWordWrap(True)
            f.addRow(self.mfg_lab)
            for title, unit, cv, logy, xl in mfg_gui.curves(ws):
                pl_ = ResponsePlot(cv, marks=[], unit=unit, logy=logy, ylabel=unit, xlabel=xl)
                f.addRow(QLabel(title + ":"))
                f.addRow(pl_)
                self.mfg_plots.append(pl_)
        self.va_lab, self.va_plots = None, []
        if st.type == "vibroacoustic" and ws.results:
            from . import vibro_gui
            self.va_lab = QLabel(vibro_gui.text(ws))
            self.va_lab.setWordWrap(True)
            f.addRow(self.va_lab)
            marks = list((ws.results[0].vibro or {}).get("va_mf", []))
            for title, unit, cv, logy, xl in vibro_gui.curves(ws):
                pl_ = ResponsePlot(cv, marks=marks if xl == "Hz" else [], unit=unit, logy=logy, ylabel=unit, xlabel=xl)
                f.addRow(QLabel(title + ":"))
                f.addRow(pl_)
                self.va_plots.append(pl_)
        self.kplot = None
        if st.type == "static" and st.crack and st.crack.get("model") != "full":
            cv = crack_front_curves(ws)
            if cv is not None:
                # K along the curved / straight front, every solver, with the exact solution when the crack has one
                self.kplot = CrackFrontPlot(cv["curves"], cv["exact"], cv["xlabel"])
                lab_k = QLabel("K_I along the crack front, every solver (dots: the J-integral stations)"
                               + (f"; dashed: Irwin's exact solution for this crack in an infinite body at the nominal "
                                  f"stress {cv['sigma']:.4g} MPa" if cv["exact"] is not None else "") + ":")
                lab_k.setWordWrap(True)
                f.addRow(lab_k)
                f.addRow(self.kplot)
        if st.type in ("thermal", "electric", "acoustic", "acoustic_harm", "em_cavity") or (
                st.type == "manufacturing" and (st.mfg or {}).get("process") in ("springback", "airbend")):
            # (springback, air bending: drawn at the true shape - the slider only snapped back; review 2026-12-24)
            self.scale.setVisible(False)
            f.labelForField(self.scale).setVisible(False)
        lay.addWidget(g)
        self.actual_lab = QLabel("")
        self.actual_lab.setWordWrap(True)
        self.actual_lab.setStyleSheet("color:#1d2733;background:#eef3f8;padding:6px;border-radius:4px;")
        self.actual_lab.setVisible(False)
        lay.addWidget(self.actual_lab)
        if self.view is not None:
            self.view.currentIndexChanged.connect(lambda *_a: self._view_mode())
        # ---- result tools: section view, min / max markers, probe
        tg = QGroupBox("Tools")
        tf = QFormLayout(tg)
        self.section = QCheckBox("Section view (cut the model to see inside)")
        self.section.setToolTip("The plane, its position and the side shown are set in the bar above the 3-D view")
        self.section.setChecked(ws.viewer.section is not None)
        tf.addRow(self.section)
        self.minmax = QCheckBox("Mark the minimum and the maximum")
        tf.addRow(self.minmax)
        self.probe_btn = QPushButton(icon("results"), "  Probe: click points on the model")
        self.probe_btn.setCheckable(True)
        self.probe_btn.setToolTip("While this is on, a click on the model reads the plotted result at the nearest node")
        bclr = QPushButton("Clear")
        bclr.clicked.connect(self.clear_probes)
        rowp = QHBoxLayout()
        rowp.addWidget(self.probe_btn, 1)
        rowp.addWidget(bclr)
        wp = QWidget()
        wp.setLayout(rowp)
        tf.addRow(wp)
        self.probe_text = QPlainTextEdit()
        self.probe_text.setReadOnly(True)
        self.probe_text.setFixedHeight(70)
        self.probe_text.setPlaceholderText("Probed values appear here")
        tf.addRow(self.probe_text)
        lay.addWidget(tg)
        self.probes = []                        # node indices; values follow the plotted result and solver
        self._plot = None
        self._tree_cache = None
        self.probe_btn.toggled.connect(self._probe_toggle)
        ws.viewer.sig.point_clicked.connect(self._probe_click)
        self.minmax.toggled.connect(self.redraw)
        self.section.toggled.connect(self._section_toggled)
        ws.viewer.sig.section_changed.connect(self._section_follow)
        self._anim = None                       # animation factor while a video is recorded (None = final state)
        # ---- the animation in the window (the same frames as Export Video), no file needed (user 2026-12-13)
        self.play_btn = QPushButton(icon("run"), "  Play")
        self.play_btn.setCheckable(True)
        self.play_btn.setMinimumHeight(36)
        from impactstudio.gui.media import play_button
        play_button(self.play_btn)
        self.play_btn.toggled.connect(self._play_toggled)
        self.stop_btn = QPushButton(self.style().standardIcon(QStyle.SP_MediaStop), "")
        self.stop_btn.setMinimumHeight(36)
        self.stop_btn.setToolTip("Stop: back to the result as plotted")
        self.stop_btn.clicked.connect(self._play_reset)
        prow = QHBoxLayout()
        prow.addWidget(self.play_btn, 1)
        prow.addWidget(self.stop_btn)
        lay.addLayout(prow)
        self._play_timer = QTimer(self)
        self._play_timer.setInterval(62)                 # 16 frames a second, as the exported video
        self._play_timer.timeout.connect(self._play_step)
        self._frames = None
        self._frame_i = 0
        ex = QGroupBox("Export")
        el = QGridLayout(ex)
        bv = QPushButton(icon("run"), "  Export Video...")
        bv.setToolTip("Save an animation of this plot as an .mp4 video (or .gif)")
        bv.setMinimumHeight(36)
        bv.clicked.connect(lambda: self.export_video())
        br = QPushButton(icon("results"), "  Export Report...")
        br.setToolTip("Save a one-page analysis report (PDF and HTML): set-up, verdict, results table, plots")
        br.setMinimumHeight(36)
        br.clicked.connect(lambda: self.export_report())
        bx = QPushButton(icon("graph"), "  Values (CSV)...")
        bx.setToolTip("Save the plotted result at every node (coordinates, displacement, value) as a CSV table")
        bx.setMinimumHeight(36)
        bx.clicked.connect(lambda: self.export_csv())
        bg = QPushButton(icon("body"), "  3-D Model (glTF)...")
        bg.setToolTip("Save the 3-D view as shown (shape, colours, deformation) as a glTF file for other viewers, "
                      "browsers and slides")
        bg.setMinimumHeight(36)
        bg.clicked.connect(lambda: self.export_gltf())
        el.addWidget(bv, 0, 0)          # two by two: four in one row were cut to "Export Vide" (2026-12-13)
        el.addWidget(br, 0, 1)
        el.addWidget(bx, 1, 0)
        el.addWidget(bg, 1, 1)
        lay.addWidget(ex)
        bc = QPushButton(icon("mesh"), "  Mesh Convergence Check...")
        bc.setToolTip("Solve again on two finer meshes and estimate how much the results still depend on the mesh")
        bc.setMinimumHeight(32)
        bc.clicked.connect(lambda: self.convergence_check())
        lay.addWidget(bc)
        # springback and air bending mesh their sheet themselves (Process): a check on finer meshes of the part would
        # solve the same sheet three times - "Mesh-converged 0 %" (review 2026-12-24); a shell study's mesh is its
        # shell faces', which the check (solid meshes) does not make
        bc.setVisible(not (st.type == "manufacturing" and (st.mfg or {}).get("process") in ("springback", "airbend"))
                      and ws.study.type != "shell")
        close = QPushButton(icon("ok"), "Close results")
        close.clicked.connect(ws.close_results)
        lay.addWidget(close)
        for s in (self.solver.currentIndexChanged, self.field.currentIndexChanged):
            s.connect(lambda *_a: self.play_btn.setChecked(False))      # (an animation of another plot: stopped)
            s.connect(self.redraw)
        # the deformation slider: while it is dragged the drawn shape is moved in place (the full redraw took
        # ~240 ms a step on 11 k nodes - a jerky slider, 2026-12-13); a full redraw follows on release / a pause
        self._scale_timer = QTimer(self)
        self._scale_timer.setSingleShot(True)
        self._scale_timer.setInterval(60)
        self._scale_timer.timeout.connect(self.redraw)
        self.scale.valueChanged.connect(self._scale_changed)
        self.scale.sliderReleased.connect(self.redraw)
        self.redraw(reset=True)

    def _view_mode(self):
        actual = self.view is not None and self.view.currentData() == "actual"
        self.field.setEnabled(not actual)
        self.scale.setEnabled(not actual)
        self.actual_lab.setVisible(actual)
        self.redraw()

    def _redraw_actual_creep(self, reset=False):
        """Actual view of a creep result: the part at its true (unscaled) deformation at the slider's time, in its
        material's look, with its shape before loading as a thin outline."""
        import pyvista as pv
        from impactstudio.gui.viewer import material_look
        from .param_domains import solid
        ws, st = self.ws, _view_study(self.ws.study)
        r = ws.results[self.solver.currentIndex()]
        m = ws.mesh
        P = np.asarray(m.nodes, float)
        fr = np.asarray(r.frames) if r.frames is not None else np.asarray([r.disp])
        i = min(self.time.value(), len(fr) - 1) if getattr(self, "has_time", False) else len(fr) - 1
        tt = r.times or [0.0] * len(fr)
        self.time_lab.setText(f"t = {tt[i]:.4g} h of {tt[-1]:.4g} h")
        ctype = 24 if m.quadratic else 10
        cells = np.hstack([np.full((len(m.tets), 1), m.tets.shape[1]), m.tets]).ravel()
        now = pv.UnstructuredGrid(cells, np.full(len(m.tets), ctype, np.uint8), P + fr[i]).extract_surface()
        before = pv.UnstructuredGrid(cells, np.full(len(m.tets), ctype, np.uint8), P.copy()).extract_surface()
        look = material_look(st.material)
        shapes = [solid("part", now, look.get("color", "#b9c3cd"),
                        **{k: v for k, v in look.items() if k not in ("color", "smooth_shading")}),
                  {"name": "before", "mesh": before.extract_feature_edges(30), "style": dict(color="#3c4450",
                   line_width=1.5), "cap": None, "in_bounds": False}]
        umax = float(np.linalg.norm(fr[i], axis=1).max())
        el = float(np.linalg.norm(fr[0], axis=1).max()) if len(fr) > 1 else umax
        # the first stored frame is the instant the load went on only when it is at t = 0 (CalculiX writes its first
        # frame at its first time point; found 2026-12-13)
        first = "when the load went on" if float(tt[0]) == 0.0 else f"at t = {float(tt[0]):.4g} h"
        self._plot = None                                   # (probe / values need the simulation view)
        self.actual_lab.setText(
            f"<b>Computed by {r.solver}:</b> the part after {tt[i]:.4g} h under its loads at {st.creep_T:g} °C, at "
            f"true scale (the dark outline is its shape before loading). Largest movement {umax:.4g} mm ({first}: "
            f"{el:.4g} mm). Creep rate {st.creep_A:.3g} q<sup>{st.creep_n:g}</sup>"
            + (f" t<sup>{st.creep_m:g}</sup>" if st.creep_m else "") + f" per hour, q in MPa ({st.creep_src or 'entered'}). "
            "Not modelled: yielding, the part getting thinner, the quick last stage before it breaks, buckling, "
            "oxidation.")
        ws.viewer.show_shapes(shapes, reset=reset)

    def _redraw_actual(self, reset=False):
        """Actual view of a thermal result: the part as it would look at these temperatures - its material's colour,
        glowing like a black body above the Draper point, glossy where it is softened or (partly) molten, with the
        softening / melting temperatures drawn as lines; the section shows the inside. Not modelled: latent heat,
        the flow of the melt."""
        import pyvista as pv
        from impactstudio.gui.viewer import material_look, glow_colors, is_plastic, DRAPER_C
        from ..core import materials as cm
        ws, st = self.ws, _view_study(self.ws.study)
        r = ws.results[self.solver.currentIndex()]
        m = ws.mesh
        P = np.asarray(m.nodes, float)
        when = ""
        LF = None                                   # liquid fraction the solver computed (latent heat on)
        if getattr(self, "has_time", False) and r.frames is not None:
            i = min(self.time.value(), len(r.frames) - 1)
            T = np.asarray(r.frames[i], float)
            self.time_lab.setText(f"t = {r.times[i]:.4g} s of {r.times[-1]:.4g} s")
            when = f" at t = {r.times[i]:.4g} s"
            if r.liquid_frames is not None and len(r.liquid_frames) == len(r.frames):
                LF = np.asarray(r.liquid_frames[i], float)
        else:
            T = np.asarray(r.temp, float)
            if r.liquid is not None:
                LF = np.asarray(r.liquid, float)
        Pd = P
        if st.type == "thermal_stress" and r.disp is not None and np.shape(r.disp) == np.shape(P):
            Pd = P + np.asarray(r.disp, float)                               # true scale
        if getattr(m, "is_hex", False):
            cells, cbody, ctype = np.asarray(m.hexes)[:, :8], np.asarray(m.hex_body), 12
        else:
            cells, cbody, ctype = np.asarray(m.tets)[:, :4], np.asarray(m.tet_body), 10
        grid = pv.UnstructuredGrid(np.hstack([np.full((len(cells), 1), cells.shape[1]), cells]).ravel(),
                                   np.full(len(cells), ctype, np.uint8), Pd)
        grid.point_data["T"] = T
        Te = T[cells].mean(axis=1)
        if LF is not None:
            grid.point_data["LF"] = LF
            LFe = LF[cells].mean(axis=1)
        vol = np.abs(np.asarray(grid.compute_cell_sizes(length=False, area=False, volume=True).cell_data["Volume"]))
        finish = {"soft": (0.85, 60), "partial": (0.9, 70), "molten": (1.0, 100)}
        iso_col = {"liquidus": "#fff176", "solidus": "#ffb300", "soften": "#4fc3f7"}
        shapes, text = [], []
        for b in sorted(set(int(x) for x in cbody)):
            mat = ws.body_material(b) or {}
            look = material_look(mat)
            melt = cm.melting(mat)
            sel = cbody == b
            zone = np.where(sel, "solid", "").astype(object)
            computed = LF is not None and melt is not None and melt.get("solidus") is not None
            if computed:                                    # the solver's liquid fraction (latent heat on)
                zone[sel & (LFe > 0.01)] = "partial"
                zone[sel & (LFe >= 0.99)] = "molten"
            elif melt:
                if melt.get("soften") is not None:
                    zone[sel & (Te >= melt["soften"])] = "soft"
                if melt.get("solidus") is not None:
                    zone[sel & (Te >= melt["solidus"])] = "partial"
                    zone[sel & (Te >= melt["liquidus"])] = "molten"
            ids = np.nonzero(sel)[0]
            sub = grid.extract_cells(ids)
            plastic = is_plastic(mat)                       # a plastic chars long before it could glow: no glow

            def colours(t):
                return glow_colors(look["color"], np.minimum(t, DRAPER_C) if plastic else t)
            sub.point_data["RGB"] = colours(np.asarray(sub.point_data["T"]))
            # the zone temperatures, rising: the outer surface is split ALONG these isotherms (smooth zone edges,
            # no inner faces in the shading); the volume only fills the section's cut face
            steps = []
            key_s = "T"
            if computed:                                    # computed liquid fraction: 1 % and 99 % liquid lines
                steps, key_s = [(0.01, "partial", "solidus"), (0.99, "molten", "liquidus")], "LF"
            elif melt:
                if melt.get("soften") is not None:
                    steps.append((melt["soften"], "soft", "soften"))
                if melt.get("solidus") is not None:
                    if melt["liquidus"] > melt["solidus"]:
                        steps.append((melt["solidus"], "partial", "solidus"))
                    steps.append((melt["liquidus"], "molten", "liquidus"))
            steps.sort(key=lambda s: s[0])
            shapes.append({"name": f"actual_{b}_volume", "mesh": sub, "draw": False, "cap": "field",
                           "style": dict(scalars="RGB", rgb=True, pickable=True),
                           "cap_iso": [(tv, iso_col[key]) for tv, _z, key in steps], "cap_iso_scalars": key_s})
            surf = sub.extract_surface()
            pieces, rest, cur = [], surf, "solid"
            for tv, z, _key in steps:
                if not rest.n_points:
                    break
                tr = np.asarray(rest.point_data[key_s])
                if tr.max() <= tv:
                    break
                if tr.min() < tv:
                    pieces.append((cur, rest.clip_scalar(scalars=key_s, value=tv, invert=True)))
                    rest = rest.clip_scalar(scalars=key_s, value=tv, invert=False)
                cur = z
            pieces.append((cur, rest))
            for z, pc_mesh in pieces:
                if not pc_mesh.n_points:
                    continue
                pc_mesh.point_data["RGB"] = colours(np.asarray(pc_mesh.point_data["T"]))
                style = dict(scalars="RGB", rgb=True, smooth_shading=True, split_sharp_edges=True, pickable=True,
                             specular=look.get("specular", 0.5), specular_power=40)
                if z in finish:
                    style["specular"], style["specular_power"] = finish[z]
                elif look.get("opacity"):
                    style["opacity"] = look["opacity"]
                shapes.append({"name": f"actual_{b}_{z}", "mesh": pc_mesh, "style": style})
            ts = np.asarray(surf.point_data[key_s]) if surf.n_points else np.zeros(1)
            for tv, _z, key in steps:                       # melting / softening temperatures as lines
                if ts.min() < tv < ts.max():
                    iso = surf.contour([tv], scalars=key_s)
                    if iso.n_points:
                        shapes.append({"name": f"iso_{b}_{key}", "mesh": iso, "in_bounds": False,
                                       "style": dict(color=iso_col[key], line_width=3, pickable=False)})
            vb = float(vol[sel].sum()) or 1.0
            pc = {z: 100.0 * float(vol[sel & (zone == z)].sum()) / vb for z in ("soft", "partial", "molten")}
            glow = 100.0 * float(vol[sel & (Te >= DRAPER_C)].sum()) / vb
            nm = mat.get("name", "Material")
            if not melt:
                text.append(f"<b>{nm}</b>: no melting or softening data - only the glow is shown.")
                continue
            rule = []
            if computed:
                rule.append("liquid computed with its latent heat")
            if melt.get("solidus") is not None:
                rule.append(f"melts at {melt['liquidus']:g} °C" if melt["liquidus"] == melt["solidus"] else
                            f"molten above {melt['liquidus']:g} °C (liquidus), partly molten from "
                            f"{melt['solidus']:g} °C (solidus)")
            if melt.get("soften") is not None:
                rule.insert(0, f"softens at {melt['soften']:g} °C")
            now = [f"{lab} {pc[z]:.3g} % of its volume" for z, lab in (("molten", "molten"), ("partial", "partly molten"),
                                                                        ("soft", "softened")) if pc[z] > 0]
            if glow > 0 and not plastic:
                now.append(f"glowing {glow:.3g} %")
            text.append(f"<b>{nm}</b> ({melt.get('src', '')}): {', '.join(rule)}. " +
                        ("Now: " + ", ".join(now) + "." if now else "Nothing has softened or melted.") +
                        (" A plastic is not drawn glowing: well above its softening or melting range it chars and "
                         "decomposes, which is not modelled." if plastic and glow > 0 else ""))
        hot = int(np.argmax(T))
        drawn = {s["name"].rsplit("_", 1)[-1] for s in shapes if s["name"].startswith("iso_")}
        legend = [f"<span style='color:{c}'>{lab}</span>" for key, lab, c in
                  ((("liquidus", "fully liquid (99 %)", "#b8860b"), ("solidus", "melting starts (1 %)", "#e69500"))
                   if LF is not None else
                   (("liquidus", "liquidus / melting", "#b8860b"), ("solidus", "solidus", "#e69500")))
                  + (("soften", "softening", "#0288d1"),) if key in drawn]
        text.append(f"Hottest point {T[hot]:.4g} °C{when}." + (f" Lines: {', '.join(legend)}." if legend else "") +
                    (" The liquid is the solvers' own (latent heat included). Not modelled: the flow of the melt."
                     if LF is not None else
                     " Not modelled: the latent heat of melting (switch it on in Transient: a transient then reaches "
                     "melting when it really would) and the flow of the melt."))
        self.actual_lab.setText("<br>".join(text))
        ws.viewer.show_shapes(shapes, reset=reset)
        self._plot = dict(P=P, Pd=Pd, vals=T, label="Temperature", unit="°C", solver=r.solver, disp=None)
        self._tree_cache = None
        self._overlays()

    def _fill_modes(self, *_):
        """The mode table of the solver chosen above (response spectrum)."""
        from ..modules.structural import spectrum as rs
        ws = self.ws
        i = max(self.solver.currentIndex(), 0)
        if self.rs_table is None or i >= len(ws.results):
            return
        rows = shock_mode_rows(ws, ws.results[i])
        dl = ["X", "Y", "Z"] if ws.study.rs_three else [rs.direction_label(ws.study)]
        unit = rs.UNITS.get(ws.study.rs_unit, rs.UNITS["g"])[0]
        heads = ["Mode", "f (Hz)"] + [f"Γ {d}" for d in dl] + [f"m_eff {d} (t)" for d in dl] + \
            [f"share {d} (%)" for d in dl] + [f"Sa ({unit})"]
        t = self.rs_table
        t.clear()
        t.setColumnCount(len(heads))
        t.setRowCount(len(rows) + 1)
        t.setHorizontalHeaderLabels(heads)
        tot = [0.0] * len(dl)
        for k, (m, fq, g, me, sh, sa) in enumerate(rows):
            vals = [str(m), f"{fq:.5g}"] + [f"{x:.4g}" for x in g] + [f"{x:.4g}" for x in me] + \
                [f"{x:.2f}" for x in sh] + [f"{sa:.4g}"]
            for j, v in enumerate(vals):
                t.setItem(k, j, QTableWidgetItem(v))
            tot = [a + b for a, b in zip(tot, sh)]
        t.setItem(len(rows), 0, QTableWidgetItem("sum"))
        for j, x in enumerate(tot):
            t.setItem(len(rows), 2 + 2 * len(dl) + j, QTableWidgetItem(f"{x:.2f}"))
        t.resizeColumnsToContents()

    def redraw(self, *_, reset=False):
        import pyvista as pv
        if not self.ws.results or not 0 <= self.solver.currentIndex() < len(self.ws.results):
            return                                  # (the results were cleared under this panel: nothing to draw)
        if getattr(self, "view", None) is not None and self.view.currentData() == "actual":
            if _view_study(self.ws.study).type == "creep":
                return self._redraw_actual_creep(reset=reset)
            return self._redraw_actual(reset=reset)
        ws = self.ws
        r = ws.results[self.solver.currentIndex()]
        m = ws.mesh
        P = m.nodes
        if getattr(m, "is_hex", False):
            # bricks are drawn by their 8 corners (same corner order as VTK); results live on all 27 nodes
            cells = np.hstack([np.full((len(m.hexes), 1), 8), m.hexes[:, :8]]).ravel()
            grid = pv.UnstructuredGrid(cells, np.full(len(m.hexes), 12, np.uint8), P.copy())
        else:
            ctype = 24 if m.quadratic else 10
            n = m.tets.shape[1]
            cells = np.hstack([np.full((len(m.tets), 1), n), m.tets]).ravel()
            grid = pv.UnstructuredGrid(cells, np.full(len(m.tets), ctype, np.uint8), P.copy())
        key = self.field.currentData()
        bb = float(np.linalg.norm(P.max(0) - P.min(0)))
        novals = False                              # True: this solver gives no value of the field (nothing to read)
        if key in ("f_life", "f_dmg", "f_fos"):
            from ..modules.structural import fatigue as ft
            stt = ws.study
            N, _ = ft.study_life(r.vm, stt)
            if key == "f_life":
                vals, label, unit = np.log10(N), "Life", f"log10 {ft.life_unit(stt)}"
            elif key == "f_dmg":
                vals, label, unit = stt.cycles / N, "Damage", "n/N"
            else:
                vals = np.minimum(ft.study_safety(r.vm, stt), 100.0)
                label, unit = "Factor of safety", "(capped at 100)"
            grid.point_data["Displacement"] = np.zeros_like(P)
        elif isinstance(key, str) and key.startswith("cd_"):
            # composite damage: the plies' damage (nodal: the largest of the elements / plies at a node)
            from .damage_gui import FIELDS as _CDF
            lab_, arr_ = next((l_, a_) for k_, l_, a_ in _CDF if k_ == key)
            u = r.disp if r.disp is not None else np.zeros_like(P)
            vals = np.asarray((r.cdamage or {}).get(arr_, np.zeros(len(P))), float)
            label, unit = lab_.split(" (")[0], "0 intact .. 1 failed"
            grid.point_data["Displacement"] = u * (self.scale.value() / 100 * 0.08 * bb / (np.abs(u).max() or 1.0))
        elif key == "cf_idx":
            u = r.disp
            vals = r.fidx if r.fidx is not None else np.zeros(len(P))
            label, unit = "Failure index", "1 / strength ratio; fails at 1"
            grid.point_data["Displacement"] = u * (self.scale.value() / 100 * 0.08 * bb / (np.abs(u).max() or 1.0))
        elif key in ("nl_vm", "nl_peeq"):
            u = r.disp
            vals = r.vm if key == "nl_vm" else r.peeq
            if vals is None:
                vals = np.zeros(len(P))
            label, unit = ("von Mises", "MPa") if key == "nl_vm" else ("Equivalent plastic strain", "")
            sc = 1.0 if ws.study.nlgeom else self.scale.value() / 100 * 0.08 * bb / (np.abs(u).max() or 1.0)
            grid.point_data["Displacement"] = u * sc
        elif key in ("rs_u", "rs_vm"):
            # response spectrum: the combined values (positive peaks, structural/spectrum.finish); the shape is drawn
            # with the combined displacement components
            u = np.asarray(r.disp, float)
            if key == "rs_u":
                vals, label, unit = np.linalg.norm(u, axis=1), "Displacement, combined", "mm"
            else:
                vals, label, unit = np.asarray(r.vm, float), "von Mises of combined components", "MPa"
            grid.point_data["Displacement"] = u * (self.scale.value() / 100 * 0.08 * bb / (np.abs(u).max() or 1.0))
        elif _view_study(ws.study).type == "harmonic" and key in ("h_amp", "vm", "disp") and r.harm:
            # the complex field at the peak: amplitude (largest |u| over a cycle) or the real field Re(U e^{i theta}) at
            # the worst instant (a video plays the whole cycle, theta + 2 pi x the animation factor)
            from ..modules.structural import harmonic as hm
            U = np.asarray(r.harm["h_field"])
            th = float(r.harm.get("phase", 0.0))
            fpk = float(np.ravel(r.harm["h_peak"])[0])
            u0 = np.asarray(r.disp, float)
            fa = self._anim
            u = hm.real_field(U, th + 2.0 * np.pi * fa) if fa is not None else u0
            amp = hm.amplitude(U)
            if key == "h_amp":
                vals, label, unit = amp, f"Amplitude, {fpk:.5g} Hz", "mm"
                self._clim = (0.0, float(np.max(amp)))
            elif key == "disp":
                vals, label, unit = np.linalg.norm(u, axis=1), f"Displacement, {fpk:.5g} Hz", "mm"
                self._clim = (0.0, float(np.max(amp)))
            else:
                vals, _sy = stress.study_stress(ws.study, m, u)
                label, unit = f"von Mises, {fpk:.5g} Hz", "MPa"
                self._clim = (0.0, max(float(np.max(r.vm)) if r.vm is not None else 0.0, float(np.max(vals))))
            grid.point_data["Displacement"] = u * (self.scale.value() / 100 * 0.08 * bb / (float(np.abs(u0).max()) or 1.0))
        elif key in ("vm", "disp"):
            u = r.disp
            mat = ws.study.material
            ck = (self.solver.currentIndex(), id(r), repr(ws.study.material),
                  repr(getattr(ws.study, "body_materials", None)), repr(getattr(ws.study, "ortho", None)))
            cache = self.__dict__.setdefault("_vm_cache", {})
            shell_ = ws.study.type == "shell" or getattr(r, "shell", None) is not None
            if key == "vm" and shell_ and (r.vm is None or np.shape(r.vm) != (len(P),)):
                # a shell / frame solver that gives no stress (Elmer's shells: displacements and frequencies only,
                # CalculiX's frames: translations only): the display mesh's tetrahedra are only a picture of the sheet
                # or the members - their stress is not the part's, so nothing is shown for this solver (review
                # 2026-12-24: a wrong 'von Mises' field, probes, min / max and CSV)
                vals = np.zeros(len(P))
                label, unit = "von Mises: no stress from this solver", ""
                novals = True
            elif key == "vm" and ck in cache:
                # the stress of this solver's displacement does not change with the slider or the animation: once
                # per solver (it was recomputed on every redraw - 0.2 s of a 0.24 s slider step, 2026-12-13)
                vals = cache[ck]
                label, unit = "von Mises", "MPa"
            elif key == "vm":
                Ct = None
                # the material as solved: a composite left over on a study type without it was not used
                # (solvers.without_stale_ortho; found 2026-12-13 the stress here applied it anyway)
                o_ = solvers.without_stale_ortho(getattr(ws, "_st_run", None) or ws.study).ortho
                if o_:
                    from ..modules.structural.ortho import C_tensor
                    Ct = C_tensor(o_)
                if (r.coupling or getattr(r, "shell", None)) and r.vm is not None and np.shape(r.vm) == (len(P),):
                    # two-way coupled, or shells: the solver's own stress (shells: on each face, from the shell
                    # solver; the display mesh's tetrahedra are only a picture of the sheet)
                    # two-way coupled: the solver's own stress with E(T) and the thermal strain eps_th(T)
                    vals = np.asarray(r.vm, float)
                elif (o_ or {}).get("layup"):
                    from ..modules.structural import laminate      # ply by ply; larger value at an interface node
                    vals = laminate.nodal_von_mises(m, u, o_)
                elif has_body_materials(ws.study) and not getattr(m, "is_hex", False):
                    # each body with its own material (a joint node takes the larger of its bodies' values)
                    vals, _sy = stress.study_stress(ws.study, m, u, temp=r.temp if _view_study(ws.study).type == "thermal_stress"
                                                    and r.temp is not None else None)
                elif _view_study(ws.study).type == "thermal_stress" and r.temp is not None:
                    _, vals = stress.nodal_stress(P, m.tets, u, mat["E"] * 1000.0, mat["nu"],
                                                  dT=np.asarray(r.temp) - ws.study.t_ref, alpha=ws.study.alpha)
                elif getattr(m, "is_hex", False):
                    _, vals = stress.mesh_stress(m, u, mat["E"] * 1000.0, mat["nu"])
                else:
                    _, vals = stress.nodal_stress(P, m.tets, u, mat["E"] * 1000.0, mat["nu"], Ct)
                label, unit = "von Mises", "MPa"
                cache[ck] = np.asarray(vals)
            else:
                vals = np.linalg.norm(u, axis=1)
                label, unit = "Displacement", "mm"
            umax = np.abs(u).max() or 1.0
            sc = 1.0 if (_view_study(ws.study).type == "nonlinear" and ws.study.nlgeom) else self.scale.value() / 100 * 0.08 * bb / umax
            grid.point_data["Displacement"] = u * sc
        elif isinstance(key, tuple) and key[0] in ("va_mu", "va_mp", "va_u", "va_p"):
            # vibro-acoustics: coupled mode shapes (structure / pressure) and the sweep's fields (SI in the solvers)
            vv = r.vibro or {}
            i = key[1]
            arr = {"va_mu": "va_mu", "va_mp": "va_mp", "va_u": "va_ufield", "va_p": "va_pfield"}[key[0]]
            if arr not in vv or i >= len(vv[arr]):
                vals = np.zeros(len(P))
                label, unit = "not computed by this solver", ""
            elif key[0] in ("va_mu", "va_u"):
                # the structure only (a fluid around a radiating part would hide it); a plate-only model keeps the
                # fluid volume, whose plate face carries the deflection
                from ..modules.structural import vibroacoustic as _va
                solid_ = ~np.isin(m.tet_body, _va.fluid_bodies(ws.study, m))
                if solid_.any() and not getattr(m, "is_hex", False):
                    ts_ = m.tets[solid_]
                    grid = pv.UnstructuredGrid(np.hstack([np.full((len(ts_), 1), ts_.shape[1]), ts_]).ravel(),
                                               np.full(len(ts_), 24 if m.quadratic else 10, np.uint8), P.copy())
                md = np.asarray(vv[arr][i], float) * (1.0 if key[0] == "va_mu" else 1e3)
                vals = np.linalg.norm(md, axis=1)
                mx = float(np.abs(md).max()) or 1.0
                grid.point_data["Displacement"] = md * (self.scale.value() / 100 * 0.08 * bb / mx)
                if key[0] == "va_mu":
                    label, unit = f"Coupled mode {i + 1}: {vv['va_mf'][i]:.5g} Hz - structure", "relative"
                else:
                    label, unit = f"Displacement at {vv['va_f'][i]:g} Hz", "mm"
            elif key[0] == "va_mp":
                vals = np.asarray(vv[arr][i], float)
                label, unit = f"Coupled mode {i + 1}: {vv['va_mf'][i]:.5g} Hz - sound pressure", "relative"
            else:
                vals = np.asarray(vv[arr][i], float)
                label, unit = f"Sound pressure amplitude at {vv['va_f'][i]:g} Hz", "Pa"
        elif isinstance(key, tuple) and key[1] >= len(r.freqs if r.freqs is not None else (r.factors if r.factors
                                                                                          is not None else [])):
            # the list of modes comes from the first solver: this one found fewer (found 2026-12-13: IndexError)
            vals = np.zeros(len(P))
            label, unit = f"Mode {key[1] + 1}: not found by this solver", ""
        elif isinstance(key, tuple) and _view_study(ws.study).type == "em_cavity":
            if r.modes is None or len(r.modes) <= key[1]:
                vals = np.zeros(len(P))
                label, unit = f"Mode {key[1] + 1}: {r.freqs[key[1]] / 1e9:.5g} GHz (no field from this solver)", ""
            else:
                vals = np.linalg.norm(r.modes[key[1]], axis=1)
                label, unit = f"Mode {key[1] + 1}: {r.freqs[key[1]] / 1e9:.5g} GHz - |E|", "relative"
        elif isinstance(key, tuple) and key[0] == "hp":
            md = r.modes[key[1]] if r.modes is not None else np.zeros_like(P)
            vals = md[:, 2]
            label, unit = f"Pressure amplitude at {r.freqs[key[1]]:g} Hz", "Pa"
        elif isinstance(key, tuple) and _view_study(ws.study).type == "acoustic":
            md = r.modes[key[1]] if r.modes is not None else np.zeros_like(P)
            vals = md[:, 0]
            label, unit = f"Mode {key[1] + 1}: {r.freqs[key[1]]:.5g} Hz - pressure", "relative"
        elif isinstance(key, tuple):
            md = (r.modes[key[1]] if r.modes is not None else np.zeros_like(P))
            vals = np.linalg.norm(md, axis=1)
            grid.point_data["Displacement"] = md * (self.scale.value() / 100 * 0.1 * bb)
            val = (r.freqs or r.factors)[key[1]]
            label, unit = (f"Mode {key[1] + 1}: {val:.5g} Hz" if r.freqs else
                           f"Mode {key[1] + 1}: load factor {val:.5g}"), "relative"
        elif key in ("dyn_u", "dyn_vm"):
            fr = np.asarray(r.frames)
            i = min(self.time.value(), len(fr) - 1)
            u = fr[i]
            mags = np.linalg.norm(fr, axis=2)                    # (frames, nodes)
            umax = float(mags.max()) or 1.0
            mat = ws.study.material
            if key == "dyn_u":
                vals = mags[i]
                label, unit = f"Displacement at t = {r.times[i] * 1e3:.4g} ms", "mm"
                self._clim = (0.0, umax)
            else:
                vals, _sy = stress.study_stress(ws.study, m, u)
                label, unit = f"von Mises at t = {r.times[i] * 1e3:.4g} ms", "MPa"
                ck = (self.solver.currentIndex(), "vm")
                if getattr(self, "_vm_peak", (None, 0))[0] != ck:
                    # colour limit = peak stress of the frame with the largest displacement (same in every frame)
                    ip = int(np.argmax(mags.max(axis=1)))
                    self._vm_peak = (ck, float(np.max(stress.study_stress(ws.study, m, fr[ip])[0])))
                self._clim = (0.0, max(self._vm_peak[1], float(np.max(vals))))
            self.time_lab.setText(f"t = {r.times[i] * 1e3:.4g} ms of {r.times[-1] * 1e3:.4g} ms")
            if self.hist is not None:
                self.hist.set_mark(r.times[i])
            grid.point_data["Displacement"] = u * (self.scale.value() / 100 * 0.08 * bb / umax)
        elif key in ("creep_u", "creep_vm", "creep_e"):
            fr = np.asarray(r.frames) if r.frames is not None else np.asarray([r.disp])
            i = min(self.time.value(), len(fr) - 1) if getattr(self, "has_time", False) else len(fr) - 1
            mags = np.linalg.norm(fr, axis=2)
            umax = float(mags.max()) or 1.0
            tt = r.times or [0.0] * len(fr)
            self.time_lab.setText(f"t = {tt[i]:.4g} h of {tt[-1]:.4g} h")
            if key == "creep_u":
                vals = mags[i]
                u = fr[i]                                 # (the displacement shown: the CSV writes it)
                label, unit = f"Displacement at t = {tt[i]:.4g} h", "mm"
                self._clim = (0.0, umax)
                grid.point_data["Displacement"] = fr[i] * (self.scale.value() / 100 * 0.08 * bb / umax)
            else:
                vals = np.asarray(r.vm if key == "creep_vm" else r.ceeq, float)
                label, unit = (("von Mises after the creep", "MPa") if key == "creep_vm"
                               else ("Equivalent creep strain", "-"))
                grid.point_data["Displacement"] = fr[-1] * (self.scale.value() / 100 * 0.08 * bb / umax)
        elif key in ("mfg_ts", "mfg_tp"):
            mm_ = r.mfg or {}
            if key == "mfg_ts":
                vals = np.nan_to_num(np.asarray(mm_.get("t_solid", np.zeros(len(P))), float), nan=0.0)
                label, unit = "Solidification time (last to freeze = largest)", "s"
            else:
                vals = np.asarray(mm_.get("Tpeak", np.zeros(len(P))), float)
                label, unit = "Peak temperature", "°C"
        elif key in ("sb_res", "sb_load", "sb_vm", "sb_pe", "sb_u", "sb_ul"):
            # springback: the strip at its true shape - released, or bent under load
            mm_ = r.mfg or {}
            loaded = key in ("sb_load", "sb_ul")
            ud = np.asarray(mm_.get("u_load") if loaded else r.disp, float)
            grid.point_data["Displacement"] = ud
            if key in ("sb_res", "sb_load"):
                vals = np.asarray(mm_.get("stt_load" if loaded else "stt_end", np.zeros(len(P))), float)
                label, unit = ("Stress along the strip under load" if loaded else
                               "Residual stress along the strip after release"), "MPa"
            elif key == "sb_vm":
                vals, label, unit = np.asarray(r.vm, float), "Residual von Mises stress", "MPa"
            elif key == "sb_pe":
                vals, label, unit = np.asarray(r.peeq, float), "Equivalent plastic strain", "-"
            else:
                vals, label, unit = np.linalg.norm(ud, axis=1), ("Displacement under load" if loaded else
                                                                 "Displacement after release"), "mm"
        elif key == "ab_u":
            ud = np.asarray(r.disp if r.disp is not None else np.zeros((len(P), 3)), float)
            grid.point_data["Displacement"] = ud                 # the bent sheet at its true shape
            vals, label, unit = np.linalg.norm(ud, axis=1), "Displacement after release", "mm"
        elif key in ("mfg_vm", "mfg_u", "mfg_pe"):
            ud = np.asarray(r.disp if r.disp is not None else np.zeros((len(P), 3)), float)
            umax = float(np.abs(ud).max()) or 1.0
            grid.point_data["Displacement"] = ud * (self.scale.value() / 100 * 0.08 * bb / umax)
            if key == "mfg_vm":
                vals, label, unit = np.asarray(r.vm, float), "Residual von Mises stress", "MPa"
            elif key == "mfg_pe":
                vals, label, unit = np.asarray(r.peeq, float), "Equivalent plastic strain", "-"
            else:
                vals, label, unit = np.linalg.norm(ud, axis=1), "Distortion", "mm"
        elif key == "volt":
            vals = r.volt
            label, unit = "Electric potential", "V"
        elif key == "liquid" and r.liquid_frames is not None:
            i = min(self.time.value(), len(r.liquid_frames) - 1) if getattr(self, "has_time", False) else -1
            vals = np.asarray(r.liquid_frames[i], float)
            label, unit = (f"Liquid fraction at t = {r.times[i]:.4g} s" if r.times else "Liquid fraction"), "0 - 1"
            if r.times:
                self.time_lab.setText(f"t = {r.times[i]:.4g} s of {r.times[-1]:.4g} s")
            self._clim = (0.0, 1.0)
        elif key == "temp" and getattr(self, "has_time", False) and r.frames is not None:
            i = min(self.time.value(), len(r.frames) - 1)
            vals = r.frames[i]
            label, unit = f"Temperature at t = {r.times[i]:.4g} s", "°C"
            self.time_lab.setText(f"t = {r.times[i]:.4g} s of {r.times[-1]:.4g} s")
            self._clim = (float(np.min(r.frames)), float(np.max(r.frames)))       # same colours at every time
        else:
            vals = r.temp
            label, unit = ("Electric potential", "V") if _view_study(ws.study).type in ("electric", "piezo") else ("Temperature", "°C")
        lo, hi = float(np.min(vals)), float(np.max(vals))
        harm = _view_study(ws.study).type == "harmonic" and key in ("h_amp", "vm", "disp") and r.harm is not None
        if (key == "temp" and getattr(self, "has_time", False) or key in ("dyn_u", "dyn_vm", "liquid", "creep_u")
                or harm) and getattr(self, "_clim", None):
            lo, hi = self._clim
        fa = self._anim
        if fa is not None and not harm:          # (a harmonic video moves through the cycle itself, above)
            # video frame: the load (or the mode's phase) is at `fa` of its final value. Linear results scale with
            # it; the colour range stays that of the final state so the colours mean the same in every frame.
            if "Displacement" in grid.point_data:
                grid.point_data["Displacement"] = np.asarray(grid.point_data["Displacement"]) * fa
            lin = isinstance(key, tuple) or key in ("vm", "disp", "temp", "nl_vm", "nl_peeq")
            if lin and not (key == "temp" and _view_study(ws.study).type in ("thermal", "thermal_stress", "electric") and lo != 0):
                vals = np.asarray(vals) * abs(fa)
            elif key == "temp":                      # temperatures / potentials ramp from their minimum
                vals = lo + (np.asarray(vals) - lo) * abs(fa)
        if "Displacement" in grid.point_data:
            grid.points = P + np.asarray(grid.point_data["Displacement"])
            del grid.point_data["Displacement"]
        vals = np.asarray(vals, float)
        Pd = np.asarray(grid.points)
        # the displacement that goes with the plotted values: the slider's frame for a result over time, none for a
        # mode shape (found 2026-12-13: the CSV wrote the last frame beside values at the slider's time)
        if key in ("dyn_u", "dyn_vm", "creep_u") and "u" in locals():
            d_shown = u
        elif isinstance(key, tuple):
            d_shown = None
        else:
            d_shown = r.disp
        if getattr(self, "_capture", False):
            # a frame for the in-app animation (Play): the surface exactly as show_result builds it (quadratic
            # faces are subdivided, so its points are not mesh nodes), nothing drawn
            g = grid.copy()
            g.point_data["_vals"] = np.asarray(vals, float)
            fs = g.extract_surface()
            self._captured = (np.asarray(fs.points, float).copy(), np.asarray(fs.point_data["_vals"], float).copy())
            return
        # the drawn displacement rides along as point data (interpolated onto subdivided faces): the slider then
        # moves the drawn surface in place (_move_in_place)
        grid.point_data["_d"] = np.asarray(Pd - P, float)
        self._plot = dict(P=P, Pd=Pd, vals=vals, label=label, unit=unit, solver=r.solver, novals=novals,
                          disp=d_shown if (d_shown is not None and np.shape(d_shown) == np.shape(P)) else None,
                          # the drawn displacement is linear in the slider (not for large deflection: true scale)
                          scale=self.scale.value() if (self._anim is None and not getattr(ws.study, "nlgeom", False))
                          else None)
        self._tree_cache = None
        ws.viewer.show_result(grid, vals, "point", label, unit, (lo, hi if hi > lo else lo + 1e-12),
                              deform_scale=1.0, reset=reset)
        self._overlays()

    def _scale_changed(self, value):
        """Deformation slider moved: in place while dragged (no section - its cut shape is rebuilt), else redrawn
        after a short pause (keyboard, clicks)."""
        if self.scale.isSliderDown() and self._move_in_place(value):
            return
        self._scale_timer.start()

    def _move_in_place(self, value):
        pl = self._plot
        v = self.ws.viewer
        if (pl is None or not pl.get("scale") or v.section is not None or self._anim is not None
                or (getattr(self, "view", None) is not None and self.view.currentData() == "actual")):
            return False
        try:
            surf = v.actors["result"].GetMapper().GetInput()
            import pyvista as pv
            surf = pv.wrap(surf)
            d = np.asarray(surf.point_data["_d"])
        except Exception:  # noqa: BLE001 - no result actor / no displacement: the full redraw
            return False
        sb = pl.get("_surf_base")
        if sb is None or sb[0] != id(surf) or len(sb[1]) != len(d):
            sb = pl["_surf_base"] = (id(surf), np.asarray(surf.points, float) - d)      # the surface undeformed
        f = float(value) / float(pl["scale"])
        surf.points = sb[1] + d * f
        surf.Modified()
        v.render()
        return True

    # ------------------------------------------------------------------ animation in the window (Play)
    def _play_toggled(self, on):
        if on:
            self._play_start()
        else:
            self._play_stop()

    def _timed(self):
        return getattr(self, "has_time", False) and self.field.currentData() in ("temp", "dyn_u", "dyn_vm", "creep_u",
                                                                                 "liquid")

    def _play_start(self):
        from . import export
        timed = self._timed()
        fac = (list(range(self.time.maximum() + 1)) if timed else export._frames_factors(_view_study(self.ws.study).type, 48))
        v = self.ws.viewer
        frames = None
        actual = getattr(self, "view", None) is not None and self.view.currentData() == "actual"
        if v.section is None and not actual:
            # each frame's shape and values are computed once, one per tick in the first loop (the window never
            # waits for all of them), then replayed by moving the drawn surface
            try:
                surf = v.actors["result"].GetMapper().GetInput()
                import pyvista as pv
                surf = pv.wrap(surf)
                frames = ("lazy", surf, surf.n_points, fac, timed, [None] * len(fac))
            except Exception:  # noqa: BLE001 - no in-place frames: each frame is redrawn (as the video export)
                frames = None
        self._frames = frames if frames is not None else ("redraw", fac, timed)
        # after a Pause, Play goes on from the frame it stopped at (the same plot and frames only)
        key = (self.field.currentData(), self.solver.currentIndex(), len(fac), timed)
        resume = getattr(self, "_paused", None)
        self._frame_i = resume[1] if resume is not None and resume[0] == key else 0
        self._play_key, self._paused = key, None
        self._play_timer.start()

    def _play_step(self):
        fr = self._frames
        if fr is None:
            return
        v = self.ws.viewer
        try:
            if fr[0] == "redraw":
                _tag, fac, timed = fr
                f = fac[self._frame_i % len(fac)]
                if timed:
                    self.time.setValue(f)             # (its own signal redraws)
                else:
                    self._anim = f
                    self.redraw()
            else:
                _tag, surf, npts, fac, timed, cache = fr
                k = self._frame_i % len(fac)
                if cache[k] is None:
                    cache[k] = self._frame_data(fac[k], timed, npts)
                pts, vals = cache[k]
                surf.points = pts
                arr = surf.point_data["_vals"]          # written into the array the colours are mapped from
                arr[:] = vals
                surf.GetPointData().GetArray("_vals").Modified()
                surf.Modified()
                v.render()
        except Exception:  # noqa: BLE001
            if fr[0] == "lazy":                       # this plot cannot be moved in place: redraw each frame
                self._frames = ("redraw", fr[3], fr[4])
                return
            self.play_btn.setChecked(False)           # the plot changed under the animation: stop
            return
        self._frame_i += 1

    def _frame_data(self, f, timed, npts):
        """One animation frame's drawn points and values (the same computation as the plot, nothing drawn)."""
        t_was = self.time.value() if timed else None
        self._capture = True
        try:
            if timed:
                self.time.blockSignals(True)
                self.time.setValue(f)
                self.time.blockSignals(False)
            else:
                self._anim = f
            self._captured = None
            self.redraw()
            if self._captured is None:
                raise RuntimeError("no frame")
            pts, vals = self._captured
            if len(pts) != npts or len(vals) != npts:
                raise RuntimeError("the frame's surface differs from the drawn one")
            return pts, vals
        finally:
            self._capture = False
            self._anim = None
            if timed:
                self.time.blockSignals(True)
                self.time.setValue(t_was)
                self.time.blockSignals(False)

    def _play_stop(self):
        """Pause: the picture stays at the frame shown; Play goes on from there (Stop goes back to the plot)."""
        self._play_timer.stop()
        if self._frames is not None:
            self._paused = (getattr(self, "_play_key", None), self._frame_i)
        self._frames = None
        self._anim = None

    def _play_reset(self):
        """Stop: no animation, the result as plotted."""
        self._paused = None
        if self.play_btn.isChecked():
            self.play_btn.setChecked(False)
        self._paused = None
        try:
            self.redraw()
        except RuntimeError:                       # the panel is being closed
            pass

    # ------------------------------------------------------------------ result tools
    def _section_toggled(self, on):
        """The Tools checkbox turns the view's section on / off (the same tool as the toolbar's Section View)."""
        if bool(on) != (self.ws.viewer.section is not None):
            self.ws.viewer.set_section(on=bool(on), auto_side=bool(on))

    def _section_follow(self):
        try:
            on = self.ws.viewer.section is not None
            if self.section.isChecked() != on:
                self.section.blockSignals(True)
                self.section.setChecked(on)
                self.section.blockSignals(False)
        except RuntimeError:                       # this panel was closed
            pass

    def _overlays(self):
        """Min / max markers and probe labels (redrawn after every plot: the viewer clears its actors)."""
        pl = self._plot
        if pl is None:
            return
        v = self.ws.viewer
        none_ = bool(pl.get("novals"))              # this solver gives no value of the field: nothing to mark or read
        fmt = (lambda x: "-") if none_ else (lambda x: f"{x:.5g}")      # noqa: E731
        if self.minmax.isChecked() and len(pl["vals"]) and not none_:
            i0, i1 = int(np.nanargmin(pl["vals"])), int(np.nanargmax(pl["vals"]))
            v.add_point_labels(pl["Pd"][[i0, i1]], [f"min {fmt(pl['vals'][i0])}", f"max {fmt(pl['vals'][i1])}"],
                               name="minmax", font_size=13, point_color="black", point_size=9, shape_opacity=0.85,
                               always_visible=True, reset_camera=False, render=False)
        if self.probes:
            v.add_point_labels(pl["Pd"][self.probes], [f"{k + 1}: {fmt(pl['vals'][n])}" for k, n in enumerate(self.probes)],
                               name="probes", font_size=13, point_color="#c62828", point_size=9, shape_opacity=0.85,
                               always_visible=True, reset_camera=False, render=False)
        v.render()
        self._probe_list()

    def min_max(self):
        """((value, xyz), (value, xyz)) of the plotted result: minimum and maximum, at undeformed coordinates."""
        pl = self._plot
        if pl.get("novals"):                        # no value from this solver (shells / frames without stress)
            return (float("nan"), pl["P"][0]), (float("nan"), pl["P"][0])
        i0, i1 = int(np.nanargmin(pl["vals"])), int(np.nanargmax(pl["vals"]))
        return (float(pl["vals"][i0]), pl["P"][i0]), (float(pl["vals"][i1]), pl["P"][i1])

    def _probe_toggle(self, on):
        self.ws.viewer.probe_mode = bool(on)

    def _probe_click(self, xyz):
        if not self.probe_btn.isChecked() or self._plot is None:
            return
        self.add_probe(xyz, deformed=True)

    def add_probe(self, xyz, deformed=False):
        """Probe the node nearest to xyz (a point of the displayed, deformed model when deformed=True)."""
        from scipy.spatial import cKDTree
        pl = self._plot
        key = "Pd" if deformed else "P"
        if self._tree_cache is None or self._tree_cache[0] != key:
            self._tree_cache = (key, cKDTree(pl[key]))
        n = int(self._tree_cache[1].query(np.asarray(xyz, float))[1])
        if n not in self.probes:
            self.probes.append(n)
        self.redraw()
        return n

    def clear_probes(self):
        self.probes = []
        self.redraw()

    def _probe_list(self):
        pl = self._plot
        none_ = bool(pl.get("novals"))
        lines = [f"{k + 1}: ({pl['P'][n][0]:.4g}, {pl['P'][n][1]:.4g}, {pl['P'][n][2]:.4g}) mm   " +
                 (f"{pl['label']}" if none_ else f"{pl['label']} = {pl['vals'][n]:.6g} {pl['unit']}")
                 for k, n in enumerate(self.probes)]
        self.probe_text.setPlainText("\n".join(lines))

    def export_csv(self, path=None):
        """Plotted result at every node as CSV. Returns the path (None when cancelled)."""
        pl = self._plot
        if pl is None:
            return None
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, "Export values", self._default_path("_values.csv"), "CSV (*.csv)")
            if not path:
                return None
        u = pl["disp"]
        none_ = bool(pl.get("novals"))              # no value from this solver: the value column stays empty
        try:
            with open(path, "w", encoding="utf-8", newline="") as fh:
                fh.write(f"# {self.ws.study.name}; solver: {pl['solver']}; result: {pl['label']} [{pl['unit']}]\n")
                fh.write("node,x_mm,y_mm,z_mm" + (",ux_mm,uy_mm,uz_mm" if u is not None else "") + ",value\n")
                for i in range(len(pl["P"])):
                    row = [str(i + 1)] + [f"{c:.9g}" for c in pl["P"][i]]
                    if u is not None:
                        row += [f"{c:.9g}" for c in u[i]]
                    fh.write(",".join(row + ["" if none_ else f"{pl['vals'][i]:.9g}"]) + "\n")
        except OSError as e:
            # e.g. the file is open in Excel (review 2026-12-24: the error reached the crash dialog)
            if not getattr(self.ws, "_quiet", False):
                QMessageBox.warning(self, "Export values", f"The file could not be written (is it open in another "
                                                           f"program, such as Excel?):\n{e}")
            return None
        return path

    # ------------------------------------------------------------------ mesh convergence
    def base_size(self):
        """Element size (mm) the study is meshed with (the value Run uses: its automatic size, including the
        acoustic wavelength limit, and the layup's two-ply cap - found 2026-12-13 they were left out here)."""
        st = self.ws.study
        size = st.mesh_size or self.ws.auto_mesh_size()
        return size

    def convergence_check(self, blocking=False):
        """Re-solve on two finer meshes (one solver) and show the extrapolated values and error bands.
        blocking=True runs in this thread and returns the result (tests); otherwise a worker thread is used."""
        from ..modules.structural import convergence as cv
        ws = self.ws
        wd = os.path.join(ws.workdir, "convergence")
        solver = self.solver.currentText().split(" ")[0]
        solver = next((n for n in solvers.ADAPTERS if n.split(" ")[0] == solver), None)
        if blocking:
            ws.convergence = cv.check(ws.study, ws.geometry, wd, self.base_size(), solver=solver)
            return ws.convergence
        from PySide6.QtWidgets import QProgressDialog
        # a run of its own (three meshes and solves): Stop ends its solver processes, the watchdog watches it
        g = RunGuard(ws, f"{ws.study.name}: mesh convergence check", "convergence")
        ws._conv_guard = g                          # keep alive; closing the tab or Stop All stops it too
        dlg = QProgressDialog("Meshing and solving on three meshes...", "Stop", 0, 0, self)
        dlg.setWindowTitle("Mesh convergence check")
        dlg.setWindowModality(Qt.WindowModal)
        dlg.setMinimumDuration(0)
        dlg.setMinimumWidth(460)
        g.line.connect(dlg.setLabelText)
        dlg.canceled.connect(g.stop)

        def ended(res, status, msg):
            from shiboken6 import isValid
            if isValid(dlg):
                dlg.close()
            if not isValid(ws):                     # the study was closed meanwhile
                return
            parent = self if isValid(self) else ws  # the results may have been closed meanwhile
            if status == "done":
                ws.convergence = res
                if not getattr(ws, "_quiet", False):
                    ConvergenceDialog(parent, res).exec()
            elif status == "failed":
                crash.run_failed(parent, f"{ws.study.name} (mesh convergence check)", msg,
                                 quiet=getattr(ws, "_quiet", False))
            else:
                ws.statusBar().showMessage("Mesh convergence check stopped", 15000)
        g.ended.connect(ended)
        size = self.base_size()
        import copy as _copy                       # a snapshot: the study may be edited while this runs
        st_c, geo_c = _copy.deepcopy(ws.study), _copy.deepcopy(ws.geometry)
        g.start(lambda log: cv.check(st_c, geo_c, wd, size, solver=solver, log=log))
        dlg.show()

    # ------------------------------------------------------------------ export
    def export_gltf(self, path=None):
        """The 3-D view as shown -> .gltf. `path` given = no dialog (tests)."""
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, "Export 3-D model", self._default_path(".gltf"),
                                                  "glTF (*.gltf *.glb)")
        if path:
            try:
                path = self.ws.viewer.export_3d(path)
            except Exception as e:  # noqa: BLE001
                QMessageBox.warning(self, "Export 3-D model", f"The file could not be written:\n{e}")
                return None
        return path

    def _default_path(self, ext):
        name = "".join(c if c.isalnum() or c in "-_" else "_" for c in self.ws.study.name) or "study"
        return os.path.join(self.ws.workdir, f"{name}{ext}")

    def export_video(self, path=None):
        """Animation of the current plot -> .mp4 / .gif. `path` given = no dialog (tests)."""
        from PySide6.QtWidgets import QFileDialog, QProgressDialog
        from . import export
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, "Export video", self._default_path(".mp4"),
                                                  "MP4 video (*.mp4);;Animated GIF (*.gif)")
            if not path:
                return None
        dlg = QProgressDialog("Recording the animation...", None, 0, 48, self)
        dlg.setWindowTitle("Export video")
        dlg.setWindowModality(Qt.WindowModal)
        dlg.setMinimumDuration(0)
        try:
            out = export.export_video(self, path, frames=48, progress=lambda k, n: dlg.setValue(k))
        except Exception as e:  # noqa: BLE001
            dlg.close()
            QMessageBox.warning(self, "Export video", f"The video could not be written:\n{e}")
            return None
        dlg.close()
        if self.ws.window().isVisible() and not getattr(self, "_quiet", False):
            QMessageBox.information(self, "Export video", f"Video saved:\n{out}")
        return out

    def export_report(self, path=None):
        """One-page analysis report -> .pdf and .html. `path` given = no dialog (tests)."""
        from PySide6.QtWidgets import QFileDialog
        from . import export
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, "Export report", self._default_path("_report.pdf"),
                                                  "PDF report (*.pdf)")
            if not path:
                return None
        try:
            out = export.export_report(self, path)
        except Exception as e:  # noqa: BLE001
            QMessageBox.warning(self, "Export report", f"The report could not be written:\n{e}")
            return None
        if not getattr(self, "_quiet", False):
            QMessageBox.information(self, "Export report", f"Report saved:\n{out}\n(and the same as .html)")
        return out
