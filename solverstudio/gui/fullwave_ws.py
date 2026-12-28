"""Full-wave electromagnetics workspace (close-out item C7): the structural workspace's geometry, picking, 3-D view and
run machinery, with the full-wave study's own panels (Materials, Ports, Plane Wave, Boundaries, Frequency, Solvers),
tree and results (verdict banner, value table per solver, S-parameter / RCS / gain graphs, fields on the model and
on a cut plane - the view's Section tool)."""
from __future__ import annotations

import copy
import os

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QComboBox, QCheckBox, QLabel, QTableWidget, QTableWidgetItem, QTreeWidgetItem, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QFormLayout, QPushButton, QHeaderView, QAbstractItemView, QMessageBox, QDialog, QProgressBar,
    QPlainTextEdit, QLineEdit, QFileDialog,
)

from impactstudio.gui.icons import icon
from impactstudio.gui.panels import Panel, DirectionPicker, dspin
from ..modules.structural import model as sm
from ..modules.fullwave import fullwave as fwm, fw_core
from . import crash
from .runguard import RunGuard, stop_button
from .structural_ws import StructuralWorkspace, ResponsePlot

GHZ = 1e9


def fw_of(ws):
    """The study's full-wave settings dict (created on first use)."""
    if not isinstance(ws.study.fw, dict):
        ws.study.fw = {}
    return ws.study.fw


def _bodies(ws):
    t = ws.tess
    if t is None:
        return []
    return list(zip([int(b) for b in t.bodies], list(t.body_names)))


# ------------------------------------------------------------------------------------------------- panels
class FwMaterialsPanel(Panel):
    """What each body is (air, dielectric, conductor), and the study's mode (interior / open)."""

    def __init__(self, ws):
        super().__init__("Materials (electromagnetic)", "material", ws)
        fw = fw_of(ws)
        g = self.group("Study")
        self.mode = QComboBox()
        self.mode.addItem("Interior: the bodies are the field region (cavity, waveguide, filter)", "interior")
        self.mode.addItem("Open: the bodies sit in air (scattering, antenna) - air sphere made automatically", "open")
        self.mode.setCurrentIndex(max(self.mode.findData(fw.get("mode", "interior")), 0))
        g.addRow(self.mode)
        self.walls = QComboBox()
        self.walls.addItem("Perfect conductor", "pec")
        self.walls.addItem("Metal (surface impedance)", "metal")
        self.walls.setCurrentIndex(max(self.walls.findData(fw.get("walls", "pec")), 0))
        self.wall_sigma = dspin(float(fw.get("wall_sigma", 5.8e7)) / 1e6, 0.001, 1e3, 3, "MS/m")
        self.wl = QLabel("Walls (faces not set otherwise)")
        g.addRow(self.wl, self.walls)
        self.wsl = QLabel("Wall conductivity")
        g.addRow(self.wsl, self.wall_sigma)
        h = self.group("Bodies")
        self.rows = []
        self.table = QTableWidget(0, 5)
        self.table.setHorizontalHeaderLabels(["Body", "Kind", "eps_r", "tan δ", "σ (MS/m)"])
        self.table.verticalHeader().setVisible(False)
        for tag, name in _bodies(ws):
            k = (fw.get("bodies") or {}).get(str(tag)) or {"kind": "vacuum"}
            r = self.table.rowCount()
            self.table.insertRow(r)
            it = QTableWidgetItem(name)
            it.setFlags(it.flags() & ~Qt.ItemIsEditable)
            self.table.setItem(r, 0, it)
            cb = QComboBox()
            for kk, lab in fwm.BODY_KINDS.items():
                cb.addItem(lab, kk)
            cb.setCurrentIndex(max(cb.findData(k.get("kind", "vacuum")), 0))
            self.table.setCellWidget(r, 1, cb)
            er = dspin(float(k.get("eps_r", 1.0)), 1.0, 1e4, 4)
            td = dspin(float(k.get("tan_d", 0.0)), 0.0, 10.0, 5)
            sg = dspin(float(k.get("sigma", 5.8e7)) / 1e6, 0.001, 1e3, 3)
            for c, w in ((2, er), (3, td), (4, sg)):
                self.table.setCellWidget(r, c, w)
            self.rows.append((tag, cb, er, td, sg))
            cb.currentIndexChanged.connect(self._sync)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.setMinimumHeight(60 + 30 * max(len(self.rows), 1))
        h.addRow(self.table)
        lab = QLabel("<span style='color:#555'>Interior: each body is air or a dielectric inside metal walls; the "
                     "walls are perfect conductors or a metal (its loss: surface impedance, Leontovich). Open: "
                     "conductor bodies are holes in the air (perfect, or a metal by its surface impedance), "
                     "dielectric bodies are meshed; the air sphere around them ends in a first-order absorbing "
                     "boundary.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        self.mode.currentIndexChanged.connect(self._sync)
        self.walls.currentIndexChanged.connect(self._sync)
        self._sync()

    def _sync(self, *_):
        interior = self.mode.currentData() == "interior"
        for w in (self.walls, self.wl):
            w.setVisible(interior)
        for w in (self.wall_sigma, self.wsl):
            w.setVisible(interior and self.walls.currentData() == "metal")
        for tag, cb, er, td, sg in self.rows:
            k = cb.currentData()
            er.setEnabled(k in ("dielectric", "vacuum"))
            td.setEnabled(k == "dielectric")
            sg.setEnabled(k == "metal")

    def apply(self):
        fw = fw_of(self.main)
        mode = self.mode.currentData()
        bodies = {}
        for tag, cb, er, td, sg in self.rows:
            k = cb.currentData()
            if mode == "interior" and k in ("pec", "metal"):
                raise ValueError("In an interior study every body is a field region (air or a dielectric); set "
                                 "conductors as walls (Boundaries), or switch to Open.")
            d = {"kind": k}
            if k in ("dielectric", "vacuum"):
                d["eps_r"] = er.value()
            if k == "dielectric":
                d["tan_d"] = td.value()
            if k == "metal":
                d["sigma"] = sg.value() * 1e6
            bodies[str(tag)] = d
        if mode == "open" and all(v["kind"] == "vacuum" for v in bodies.values()) and not fw.get("ports"):
            raise ValueError("Open study: set at least one body to a conductor or a dielectric.")
        fw.update(mode=mode, bodies=bodies, walls=self.walls.currentData(), wall_sigma=self.wall_sigma.value() * 1e6)
        if mode != "open":
            fw["plane_wave"] = {}


class FwPortPanel(Panel):
    """A waveguide / coaxial port on a flat face: the mode is found from its shape."""
    wants_faces = True

    def __init__(self, ws, index=None):
        super().__init__("Port", "load", ws)
        fw = fw_of(ws)
        p = (fw.get("ports") or [])[index] if index is not None else {"faces": [], "name": ""}
        self.index = index
        g = self.group("Port")
        self.name = QLineEdit(p.get("name") or f"Port {len(fw.get('ports') or []) + 1 if index is None else index + 1}")
        g.addRow("Name", self.name)
        self.add_faces(p.get("faces", []), "Port face (a flat rectangle -> TE10, an annulus -> coaxial TEM)")
        self.info = QLabel("")
        self.info.setWordWrap(True)
        self.body.addWidget(self.info)
        self.faces.changed.connect(self._info)
        self._info()

    def _info(self, *_):
        faces = list(self.faces.faces)
        if not faces:
            self.info.setText("<span style='color:#555'>Pick the port face (a cross-section of the guide).</span>")
            return
        try:
            pm = fwm.detect_port(self.main.tess, faces)
            self.info.setText(f"<b>Mode:</b> {fwm.port_text(pm)}. The port carries one mode in and out; S-parameters "
                              "are referred to this face.")
        except ValueError as e:
            self.info.setText(f"<span style='color:#c62828'>{e}</span>")

    def apply(self):
        faces = list(self.faces.faces)
        if not faces:
            raise ValueError("Select the port face.")
        fwm.detect_port(self.main.tess, faces)
        fw = fw_of(self.main)
        ports = list(fw.get("ports") or [])
        p = {"faces": faces, "name": self.name.text().strip() or f"Port {len(ports) + 1}"}
        if self.index is None:
            ports.append(p)
        else:
            ports[self.index] = p
        fw["ports"] = ports


class FwPlaneWavePanel(Panel):
    """An incident plane wave (scattering): direction, polarisation, amplitude."""

    def __init__(self, ws):
        super().__init__("Incident Plane Wave", "load", ws)
        pw = fw_of(ws).get("plane_wave") or {"dir": [0, 0, -1], "pol": [1, 0, 0], "E0": 1.0}
        g = self.group("Plane wave")
        self.dir = DirectionPicker(pw.get("dir", [0, 0, -1]))
        g.addRow("Travels along", self.dir)
        self.pol = DirectionPicker(pw.get("pol", [1, 0, 0]))
        g.addRow("E field along", self.pol)
        self.e0 = dspin(float(pw.get("E0", 1.0)), 1e-9, 1e9, 4, "V/m")
        g.addRow("Amplitude", self.e0)
        lab = QLabel("<span style='color:#555'>Open studies: the wave comes in through the air sphere (total-field "
                     "formulation with the first-order absorbing boundary); the scattered field gives the radar "
                     "cross-section (monostatic, forward, and the E- and H-plane cuts).</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def apply(self):
        d, p = np.asarray(self.dir.get(), float), np.asarray(self.pol.get(), float)
        if np.linalg.norm(d) == 0 or np.linalg.norm(p) == 0:
            raise ValueError("Give a direction and a polarisation.")
        if abs(np.dot(d, p)) > 0.999 * np.linalg.norm(d) * np.linalg.norm(p):
            raise ValueError("The E field must be across the direction of travel.")
        fw = fw_of(self.main)
        if fw.get("mode") != "open":
            raise ValueError("A plane wave needs an open study (Materials: Open).")
        fw["plane_wave"] = {"dir": d.tolist(), "pol": p.tolist(), "E0": self.e0.value()}


class FwBoundaryPanel(Panel):
    """A boundary condition on faces: perfect conductor, metal by surface impedance, absorbing."""
    wants_faces = True

    def __init__(self, ws, index=None):
        super().__init__("Boundary", "fixture", ws)
        fw = fw_of(ws)
        b = (fw.get("boundaries") or [])[index] if index is not None else {"faces": [], "kind": "pec"}
        self.index = index
        g = self.group("Type")
        self.kind = QComboBox()
        for k, lab in fwm.FACE_KINDS.items():
            self.kind.addItem(lab, k)
        self.kind.setCurrentIndex(max(self.kind.findData(b.get("kind", "pec")), 0))
        g.addRow(self.kind)
        self.sigma = dspin(float(b.get("sigma", 5.8e7)) / 1e6, 0.001, 1e3, 3, "MS/m")
        self.sl = QLabel("Conductivity")
        g.addRow(self.sl, self.sigma)
        self.add_faces(b.get("faces", []), "Faces")
        self.kind.currentIndexChanged.connect(self._sync)
        self._sync()

    def _sync(self, *_):
        on = self.kind.currentData() == "metal"
        self.sigma.setVisible(on)
        self.sl.setVisible(on)

    def apply(self):
        faces = list(self.faces.faces)
        if not faces:
            raise ValueError("Select at least one face.")
        fw = fw_of(self.main)
        lst = list(fw.get("boundaries") or [])
        b = {"faces": faces, "kind": self.kind.currentData(), "name": self.kind.currentText()}
        if b["kind"] == "metal":
            b["sigma"] = self.sigma.value() * 1e6
        if self.index is None:
            lst.append(b)
        else:
            lst[self.index] = b
        fw["boundaries"] = lst


class FwFrequencyPanel(Panel):
    """Frequency sweep, resonances, and the element-size rule."""

    def __init__(self, ws):
        super().__init__("Frequency and Mesh", "graph", ws)
        fw = {**fwm.DEFAULTS, **fw_of(ws)}              # not settings(): a range it refuses must be repairable here
        g = self.group("Frequency sweep")
        self.f0 = dspin(fw["f_start"] / GHZ, 1e-6, 1e5, 4, "GHz")
        self.f1 = dspin(fw["f_end"] / GHZ, 1e-6, 1e5, 4, "GHz")
        self.n = dspin(fw["n_freq"], 1, 401, 0, "", 1)
        g.addRow("Start", self.f0)
        g.addRow("End", self.f1)
        g.addRow("Points", self.n)
        e = self.group("Resonances (closed cavity)")
        self.eig = QCheckBox("Find the resonances (eigenmodes) and their Q")
        self.eig.setChecked(bool(fw["eigen"]))
        e.addRow(self.eig)
        self.nm = dspin(fw["n_modes"], 1, 30, 0, "", 1)
        e.addRow("Number", self.nm)
        m = self.group("Mesh rule")
        self.epw = dspin(fw["epw"], 4, 30, 1, "", 1)
        m.addRow("Elements per wavelength", self.epw)
        self.circle = dspin(fw["circle"], 8, 96, 0, "", 4)
        m.addRow("Elements per circle (curved faces)", self.circle)
        self.margin = dspin(fw["air_margin"], 0.25, 3.0, 2, "wavelengths", 0.05)
        m.addRow("Air around the bodies (open)", self.margin)
        lab = QLabel("<span style='color:#555'>Element size h = λ / (elements per wavelength) in every region, λ the "
                     "wavelength in that material at the highest frequency (c / (f sqrt(eps_r mu_r))); port faces and "
                     "the far-field sphere get h / 2; curved faces at least the given elements per circle (32: the "
                     "geometry is faceted - 16 put a cylinder's resonance 1.1 % high); next to bodies in air at "
                     "most a fifth of their smallest size. Second-order "
                     "edge elements: 6 per wavelength keep the phase error of a guide below 0.5 % (benchmark W1), "
                     "8 (default) below 0.1 %. Resonances: the frequency range is used for this rule only.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def apply(self):
        if self.f1.value() < self.f0.value():
            raise ValueError("The end frequency is below the start.")
        fw = fw_of(self.main)
        fw.update(f_start=self.f0.value() * GHZ, f_end=self.f1.value() * GHZ, n_freq=int(self.n.value()),
                  eigen=self.eig.isChecked(), n_modes=int(self.nm.value()), epw=self.epw.value(),
                  circle=int(self.circle.value()),
                  air_margin=self.margin.value())


class FwSolverPanel(Panel):
    def __init__(self, ws):
        super().__init__("Solvers (cross-check)", "settings", ws)
        f = self.group("Solvers for full-wave electromagnetics")
        avail = fwm.available()
        self.checks = {}
        for name, what in (("FEniCSx", "N1curl (Nédélec) degree 2, SciPy"),
                           ("Elmer", "VectorHelmholtz, quadratic edge elements")):
            c = QCheckBox(f"{name} - {what}" + ("" if name in avail else "  (not installed)"))
            c.setEnabled(name in avail)
            c.setChecked(name in avail and name not in ws.disabled)
            f.addRow(c)
            self.checks[name] = c
        lab = QLabel("<span style='color:#555'>Both solve the same mesh independently; S-parameters, far field, RCS and "
                     "Q are computed from each one's own fields by the same code, and compared (tolerances: 1 % on "
                     "frequencies, 0.02 on |S|, 5 % on Q and RCS, 0.3 dB on gain).</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def apply(self):
        from .structural_ws import switched_off
        self.main.disabled = switched_off(self.checks)


# ------------------------------------------------------------------------------------------------- workspace
class FullwaveWorkspace(StructuralWorkspace):
    """One full-wave study (one tab)."""

    def _toolbar(self):
        from PySide6.QtWidgets import QToolBar
        from PySide6.QtGui import QAction
        from PySide6.QtCore import QSize
        tb = QToolBar()
        tb.setIconSize(QSize(32, 32))
        tb.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
        tb.setMovable(False)
        self.addToolBar(tb)
        self._actions = {}

        def act(text, ic, slot):
            a = QAction(icon(ic), text, self)
            a.triggered.connect(slot)
            tb.addAction(a)
            self._actions[text] = a
            return a
        act("Materials", "material", lambda: self.show_panel(FwMaterialsPanel(self)))
        act("Port", "load", lambda: self.show_panel(FwPortPanel(self)))
        act("Plane Wave", "load", lambda: self.show_panel(FwPlaneWavePanel(self)))
        act("Boundary", "fixture", lambda: self.show_panel(FwBoundaryPanel(self)))
        act("Frequency", "graph", lambda: self.show_panel(FwFrequencyPanel(self)))
        act("Solvers", "settings", lambda: self.show_panel(FwSolverPanel(self)))
        tb.addSeparator()
        act("Run", "run", self.run)
        act("Results", "results", self.show_results)
        tb.addSeparator()
        tb.addAction(self.viewer.section_action(self))

    def _tree(self):
        t = self.tree
        t.clear()
        st = self.study
        try:
            fw = fwm.settings(st)
        except ValueError:
            fw = dict(fwm.DEFAULTS, **(st.fw or {}))
        root = QTreeWidgetItem(t, [f"{st.name} ({sm.STUDY_TYPES['fullwave']})"])
        root.setIcon(0, icon("settings"))
        root.setData(0, Qt.UserRole, ("study", None))
        f = QFont()
        f.setBold(True)
        root.setFont(0, f)
        mode = "Interior (cavity / waveguide)" if fw["mode"] == "interior" else "Open (bodies in air, absorbing sphere)"
        it = QTreeWidgetItem(root, [f"Materials: {mode}"])
        it.setIcon(0, icon("material"))
        it.setData(0, Qt.UserRole, ("fw_mat", None))
        for tag, name in _bodies(self):
            k = (fw["bodies"].get(str(tag)) or {"kind": "vacuum"})
            kind = k.get("kind", "vacuum")
            txt = fwm.BODY_KINDS[kind].split(" (")[0]
            if kind in ("vacuum", "dielectric"):
                txt += f", eps_r {float(k.get('eps_r', 1.0)):g}"
            if kind == "dielectric" and float(k.get("tan_d", 0) or 0):
                txt += f", tan δ {float(k['tan_d']):g}"
            if kind == "metal":
                txt += f", {float(k.get('sigma', 0)) / 1e6:g} MS/m"
            c = QTreeWidgetItem(it, [f"{name}: {txt}"])
            c.setIcon(0, icon("body"))
            c.setData(0, Qt.UserRole, ("fw_mat", None))
        if fw["mode"] == "interior":
            w = "perfect conductor" if fw["walls"] == "pec" else f"metal {fw['wall_sigma'] / 1e6:g} MS/m"
            c = QTreeWidgetItem(it, [f"Walls: {w}"])
            c.setIcon(0, icon("fixture"))
            c.setData(0, Qt.UserRole, ("fw_mat", None))
        bd = QTreeWidgetItem(root, ["Boundaries"])
        bd.setIcon(0, icon("fixture"))
        bd.setData(0, Qt.UserRole, ("fw_bnds", None))
        for i, b in enumerate(fw.get("boundaries") or []):
            c = QTreeWidgetItem(bd, [f"{fwm.FACE_KINDS.get(b['kind'], b['kind'])}"
                                     + (f" {b['sigma'] / 1e6:g} MS/m" if b.get("kind") == "metal" else "")
                                     + f" ({len(b['faces'])} faces)"])
            c.setIcon(0, icon("fixture"))
            c.setData(0, Qt.UserRole, ("fw_bnd", i))
        ex = QTreeWidgetItem(root, ["Excitations"])
        ex.setIcon(0, icon("load"))
        ex.setData(0, Qt.UserRole, ("fw_exc", None))
        for i, p in enumerate(fw.get("ports") or []):
            txt = p.get("name") or f"Port {i + 1}"
            if self.tess is not None:
                try:
                    txt += ": " + fwm.port_text(fwm.detect_port(self.tess, p["faces"]))
                except ValueError as e:
                    txt += f" (invalid: {e})"
            c = QTreeWidgetItem(ex, [txt])
            c.setIcon(0, icon("load"))
            c.setData(0, Qt.UserRole, ("fw_port", i))
        if fw.get("plane_wave"):
            pw = fw["plane_wave"]
            c = QTreeWidgetItem(ex, [f"Plane wave along {[round(x, 3) for x in pw['dir']]}, E along "
                                     f"{[round(x, 3) for x in pw['pol']]}"])
            c.setIcon(0, icon("load"))
            c.setData(0, Qt.UserRole, ("fw_pw", None))
        fq = QTreeWidgetItem(root, [f"Frequency: {fw['f_start'] / GHZ:g}-{fw['f_end'] / GHZ:g} GHz, {fw['n_freq']} "
                                    "points" + (f"; resonances: {fw['n_modes']}" if fw["eigen"] else "")])
        fq.setIcon(0, icon("graph"))
        fq.setData(0, Qt.UserRole, ("fw_freq", None))
        ms = QTreeWidgetItem(root, ["Mesh" + (f" ({self.mesh.summary()})" if self.mesh else
                                              f" ({fw['epw']:g} elements per wavelength)")])
        ms.setIcon(0, icon("mesh"))
        ms.setData(0, Qt.UserRole, ("fw_freq", None))
        avail = [n for n in fwm.available() if n not in self.disabled]
        it = QTreeWidgetItem(root, [f"Solvers: {', '.join(avail) or 'none installed'}"])
        it.setIcon(0, icon("settings"))
        it.setData(0, Qt.UserRole, ("fw_solvers", None))
        r = QTreeWidgetItem(root, ["Results" + ({"verified": " - VERIFIED", "disagree": " - UNVERIFIED (solvers disagree)",
                                                 "single": " - single solver (not cross-checked)",
                                                 "partial": " - partly cross-checked"}.get(self.verdict[0], "")
                                                if self.verdict else
                                                {"running": " (running...)", "stopped": " - stopped",
                                                 "failed": " - run failed"}.get(self.run_status, " (not run)"))])
        r.setIcon(0, icon("results"))
        r.setData(0, Qt.UserRole, ("results", None))
        t.expandAll()

    def show_panel(self, p):
        super().show_panel(p)
        # the base closes the previous panel after this one was built, which clears the highlight its add_faces() set:
        # show its faces again (review 2026-12-24: an existing port's / boundary's faces were not highlighted)
        if self.panel is p and p.faces is not None:
            self.viewer.set_selection(p.faces.faces)

    def _edit_item(self, item, _c=0):
        d = item.data(0, Qt.UserRole)
        if not d:
            return
        k, i = d
        p = {"fw_mat": lambda: FwMaterialsPanel(self), "fw_bnd": lambda: FwBoundaryPanel(self, i),
             "fw_bnds": lambda: FwBoundaryPanel(self), "fw_port": lambda: FwPortPanel(self, i),
             "fw_exc": lambda: FwPortPanel(self), "fw_pw": lambda: FwPlaneWavePanel(self),
             "fw_freq": lambda: FwFrequencyPanel(self), "fw_solvers": lambda: FwSolverPanel(self)}.get(k)
        if p is not None:
            self.show_panel(p())
        elif k == "results":
            self.show_results()

    def _tree_click(self, item, _c=0):
        if self.panel is not None or self.results_panel is not None or self.tess is None:
            return
        k, i = item.data(0, Qt.UserRole) or (None, None)
        fw = fw_of(self)
        faces = ((fw.get("ports") or [])[i]["faces"] if k == "fw_port" else
                 (fw.get("boundaries") or [])[i]["faces"] if k == "fw_bnd" else [])
        self.viewer.set_selection(faces)

    def tree_menu_for(self, item):
        from PySide6.QtWidgets import QMenu
        d = item.data(0, Qt.UserRole)
        if not d:
            return None
        k, i = d
        m = QMenu(self)
        if k == "study":
            m.addAction(icon("run"), "Run", self.run)
            m.addAction("Rename...", self.rename)
            if self.results:
                m.addAction(icon("results"), "Show Results", self.show_results)
        elif k == "fw_exc":
            m.addAction(icon("load"), "Add Port...", lambda: self.show_panel(FwPortPanel(self)))
            m.addAction(icon("load"), "Incident Plane Wave...", lambda: self.show_panel(FwPlaneWavePanel(self)))
        elif k == "fw_bnds":
            m.addAction(icon("fixture"), "Add Boundary...", lambda: self.show_panel(FwBoundaryPanel(self)))
        elif k in ("fw_port", "fw_bnd", "fw_pw"):
            m.addAction(icon("settings"), "Edit Definition...", lambda: self._edit_item(item))
            m.addAction(icon("cancel"), "Delete", lambda: self.fw_delete(k, i))
        elif k == "results":
            m.addAction(icon("results"), "Show Results", self.show_results)
        else:
            m.addAction(icon("settings"), "Edit Definition...", lambda: self._edit_item(item))
        return m

    def fw_delete(self, kind, i):
        if self._busy():
            return
        fw = fw_of(self)
        if kind == "fw_port":
            fw["ports"] = [p for j, p in enumerate(fw.get("ports") or []) if j != i]
        elif kind == "fw_bnd":
            fw["boundaries"] = [b for j, b in enumerate(fw.get("boundaries") or []) if j != i]
        elif kind == "fw_pw":
            fw["plane_wave"] = {}
        self.close_panel()
        self._changed()

    def redraw(self, reset=False):
        if self.tess is None or self.results_panel is not None:
            return
        t = self.tess
        self.viewer.show_surface(t.nodes, t.tris, t.tri_face, reset=reset, face_body=getattr(t, "face_body", None))
        self.viewer.clear_glyphs()
        fw = fw_of(self)
        for p in fw.get("ports") or []:
            tri = t.face_tris(p["faces"])
            if len(tri):
                c = t.nodes[tri].mean(1)
                n = np.cross(t.nodes[tri[:, 1]] - t.nodes[tri[:, 0]], t.nodes[tri[:, 2]] - t.nodes[tri[:, 0]])
                n /= np.maximum(np.linalg.norm(n, axis=1), 1e-30)[:, None]
                self.viewer.add_pressure_glyph(c, n)
        for b in fw.get("boundaries") or []:
            self.viewer.add_fixture_glyph(t, b["faces"])
        if fw.get("plane_wave"):
            P = t.nodes
            ctr = 0.5 * (P.max(0) + P.min(0))
            d = np.asarray(fw["plane_wave"]["dir"], float)
            span = float(np.linalg.norm(P.max(0) - P.min(0)))
            self.viewer.add_arrow_glyph(np.array([ctr - d / np.linalg.norm(d) * 0.8 * span]), d)
        self.viewer.render()

    def preflight(self):
        issues = fwm.issues(self.study, self.tess)
        names = [n for n in fwm.available() if n not in self.disabled]
        if not names:
            issues.append("No full-wave solver installed (FEniCSx in the Windows solver pack, Elmer).")
        return issues, names

    def run(self):
        if self.is_running():
            if not getattr(self, "_quiet", False):
                QMessageBox.information(self, "SolverStudio", "The study is already running.")
            return
        if self._no_geometry() or not self.apply_open_panel():
            return
        issues, names = self.preflight()
        if issues:
            if getattr(self, "_quiet", False):
                self.geo_error = "; ".join(issues)
                self.run_status = "failed"
                self.bridge.done.emit(None, "; ".join(issues))
                return
            QMessageBox.warning(self, "SolverStudio", "Fix these before running:\n\n- " + "\n- ".join(issues))
            return
        self.close_panel()
        self.close_results()
        self.results, self.verdict = [], None
        dlg = QDialog(self)
        dlg.setWindowTitle(f"Running {self.study.name}")
        dlg.resize(760, 420)
        v = QVBoxLayout(dlg)
        v.addWidget(QLabel("Meshing and solving (full-wave)..."))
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
        g = self._guard = RunGuard(self, self.study.name, "struct")
        g.line.connect(log_view.appendPlainText)
        g.ended.connect(self._guard_ended)
        self.run_status = "running"
        self._tree()
        snap, geo, tess = copy.deepcopy(self.study), copy.deepcopy(self.geometry), self.tess
        snap.fw = dict(snap.fw or {})
        snap.fw["_face_owner"] = fwm.face_owner(tess)
        wd = self.workdir

        def work(log):
            fw = fwm.settings(snap)
            log(f"Meshing: {fw['epw']:g} elements per wavelength at {fw['f_end'] / GHZ:g} GHz"
                + (f", air {fw['air_margin']:g} wavelengths around the bodies" if fw["mode"] == "open" else ""))
            m = fwm.mesh_study(snap, geo, tess, wd, log=log)
            log(m.summary())
            def one(n):
                log(f"Solving with {n}...")
                r = fwm.run(n, snap, m, wd, log=log, tess=tess)
                log(f"  {n}: done in {r.seconds:.1f} s")
                return r
            from ..core import sidebyside
            res = sidebyside.run_all(names, one, 0, log=log, max_parallel=1)
            return (m, res, {})
        g.start(work)
        if not getattr(self, "_quiet", False):
            dlg.show()

    def _run_done(self, payload, err):
        if payload is None:
            if self._dlg is not None:
                self._dlg.close()
                self._dlg = None
            if self.run_status != "stopped":
                self.run_status = "failed"
                crash.run_failed(self, self.study.name, err, quiet=getattr(self, "_quiet", False))
            self._tree()
            return
        self.mesh, self.results, _side = payload
        self.verdict = fwm.verdict(self.study, self.results)
        if self._dlg is not None:
            self._dlg.accept()
            self._dlg = None
        self._tree()
        self.show_results()

    def show_results(self):
        if not self.results:
            if not getattr(self, "_quiet", False):
                QMessageBox.information(self, "SolverStudio", "Run the study first.")
            return
        self.close_panel()
        if self.results_panel is None:
            self.results_panel = FullwaveResultsPanel(self)
            self.left.addWidget(self.results_panel)
        self.left.setCurrentWidget(self.results_panel)

    def close_results(self):
        if self.results_panel is not None:
            self.left.removeWidget(self.results_panel)
            self.results_panel.deleteLater()
            self.results_panel = None
            self.left.setCurrentWidget(self.tree)
            self.redraw()


# ------------------------------------------------------------------------------------------------- results
def verdict_text(status, names, worst):
    return {"verified": f"VERIFIED by {len(names)} independent solvers (every output within its tolerance; the "
                        f"largest difference is {worst * 100:.0f} % of its tolerance)",
            "disagree": f"UNVERIFIED: the solvers disagree (the largest difference is {worst:.2g} x its tolerance). "
                        "Do not use these numbers until the cause is found.",
            "single": ("NOT CROSS-CHECKED: only one solver gave a result." if len(names) < 2 else
                       "NOT CROSS-CHECKED: the solvers gave no result in common to compare."),
            "partial": "PARTLY CROSS-CHECKED: the solvers agree where both gave a value; some results came from one "
                       "solver only (see the table)."}[status]


def touchstone(res, path):
    """Write the S-parameters as a Touchstone file (.sNp, # GHZ S RI R 50 - port impedances are the modes' own: the
    S-parameters are power-wave ones of the normalised modes)."""
    S, f = np.asarray(res["S"]), np.asarray(res["freqs"])
    n = S.shape[1]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write("! SolverStudio full-wave study: S-parameters of the port modes (power waves), exp(+j w t)\n")
        fh.write("# GHZ S RI R 50\n")
        for i in range(len(f)):
            s = S[i]
            if n <= 2:      # one line; the 2-port order: S11 S21 S12 S22
                zs = (s[0, 0], s[1, 0], s[0, 1], s[1, 1]) if n == 2 else (s[0, 0],)
                vals = [f"{x:.9g}" for z in zs for x in (z.real, z.imag)]
                fh.write(f"{f[i] / GHZ:.9g} " + " ".join(vals) + "\n")
                continue
            # 3 ports or more (Touchstone 1.1): the matrix row by row, each row on a new line, at most 4 pairs a line
            # (review 2026-12-24: the whole matrix was written on one line per frequency)
            lines = []
            for a in range(n):
                pairs = [f"{s[a, b].real:.9g} {s[a, b].imag:.9g}" for b in range(n)]
                lines += [" ".join(pairs[c:c + 4]) for c in range(0, n, 4)]
            fh.write(f"{f[i] / GHZ:.9g} " + lines[0] + "\n" + "".join(f"  {ln}\n" for ln in lines[1:]))
    return path


class FullwaveResultsPanel(QWidget):
    def __init__(self, ws):
        super().__init__()
        self.ws = ws
        from PySide6.QtWidgets import QScrollArea, QFrame, QSizePolicy
        outer = QVBoxLayout(self)
        outer.setContentsMargins(0, 0, 0, 0)
        sc = QScrollArea()
        sc.setWidgetResizable(True)
        sc.setFrameShape(QFrame.NoFrame)
        sc.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        inner = QWidget()
        inner.setSizePolicy(QSizePolicy.Ignored, QSizePolicy.Preferred)
        sc.setWidget(inner)
        outer.addWidget(sc)
        lay = QVBoxLayout(inner)
        status, names, rows, worst = ws.verdict
        col = {"verified": "#1e7d32", "disagree": "#c62828", "single": "#b26a00", "partial": "#b26a00"}[status]
        self.banner = QLabel(f"<b>{verdict_text(status, names, worst)}</b>")
        self.banner.setWordWrap(True)
        self.banner.setStyleSheet(f"color:white;background:{col};padding:8px;border-radius:4px;")
        lay.addWidget(self.banner)
        from . import evidence
        self.evidence = evidence.add(lay, "fullwave", ws.study)
        from .structural_ws import solver_notes
        nt = solver_notes(ws)
        if nt is not None:
            lay.addWidget(nt)
        pw = fwm.power_check(ws.results)
        self.power = QLabel(pw[1] if pw else "")
        self.power.setWordWrap(True)
        self.power.setStyleSheet("color:#546e7a;" if not pw or pw[0] else
                                 "color:white;background:#c62828;padding:8px;border-radius:4px;font-weight:bold;")
        self.power.setVisible(pw is not None)
        lay.addWidget(self.power)
        tbl = QTableWidget(len(rows), len(names) + 2)
        tbl.setMinimumHeight(min(60 + 30 * len(rows), 240))
        tbl.setHorizontalHeaderLabels(["Result"] + [n.split(" ")[0] for n in names] + ["Diff. (tol.)"])
        for i, (k, vals, spread) in enumerate(rows):
            tbl.setItem(i, 0, QTableWidgetItem(k))
            for j, v in enumerate(vals):
                tbl.setItem(i, j + 1, QTableWidgetItem("-" if v is None else f"{v:.6g}"))
            t_, ab = fwm.tol_of(k)
            txt = "" if spread is None else (f"{spread:.3g} ({t_:g})" if ab else f"{spread * 100:.3g} % ({t_ * 100:g} %)")
            tbl.setItem(i, len(names) + 1, QTableWidgetItem(txt))
        tbl.setTextElideMode(Qt.ElideNone)          # whole numbers and names (the table scrolls sideways)
        tbl.setWordWrap(False)
        for i in range(tbl.rowCount()):
            tbl.item(i, 0).setToolTip(tbl.item(i, 0).text())
        tbl.resizeColumnsToContents()
        tbl.verticalHeader().setVisible(False)
        tbl.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table = tbl
        lay.addWidget(tbl, 1)
        # ---- graph
        r0 = ws.results[0].fw or {}
        gg = QGroupBox("Graph")
        gl = QVBoxLayout(gg)
        self.graph_kind = QComboBox()
        if r0.get("S") is not None:
            self.graph_kind.addItem("S-parameters |S| (dB) against frequency", "S")
        if r0.get("rcs_E") is not None:
            self.graph_kind.addItem("Bistatic RCS, E-plane (dBsm) against angle from forward", "rcsE")
            self.graph_kind.addItem("Bistatic RCS, H-plane (dBsm) against angle from forward", "rcsH")
        if r0.get("gain_grid") is not None:
            self.graph_kind.addItem("Gain (dBi) in the phi = 0 plane against theta", "gain0")
            self.graph_kind.addItem("Gain (dBi) in the phi = 90° plane against theta", "gain90")
        if r0.get("eig_f") is not None:
            self.graph_kind.addItem("Resonances: Q against frequency", "Q")
        gl.addWidget(self.graph_kind)
        self.plot_box = QVBoxLayout()
        gl.addLayout(self.plot_box)
        self.plot = None
        lay.addWidget(gg)
        self.graph_kind.currentIndexChanged.connect(self._graph)
        self._graph()
        # ---- field view
        g = QGroupBox("Field on the model (use Section in the toolbar for a cut plane)")
        f = QFormLayout(g)
        self.solver = QComboBox()
        for r in ws.results:
            self.solver.addItem(r.solver)
        f.addRow("Solver", self.solver)
        self.what = QComboBox()
        nf = len(r0.get("freqs", []))
        if r0.get("E_view") is not None:
            iv = int(r0.get("view_index", 0))
            fv = float(r0["freqs"][iv]) / GHZ
            for j in range(len(r0["E_view"])):
                self.what.addItem(f"|E| at {fv:.4g} GHz, excitation {j + 1}", ("E", j))
                self.what.addItem(f"|H| at {fv:.4g} GHz, excitation {j + 1}", ("H", j))
        if r0.get("eig_f") is not None:
            for m_, fr in enumerate(r0["eig_f"]):
                self.what.addItem(f"|E| of resonance {m_ + 1} ({fr / GHZ:.5g} GHz)", ("mode", m_))
        f.addRow("Field", self.what)
        self.note = QLabel("")
        self.note.setWordWrap(True)
        f.addRow(self.note)
        lay.addWidget(g)
        row = QHBoxLayout()
        b = QPushButton(icon("export"), "Export S-parameters (Touchstone)...")
        b.setEnabled(r0.get("S") is not None)
        b.clicked.connect(lambda: self.export_touchstone())
        row.addWidget(b)
        row.addStretch(1)
        lay.addLayout(row)
        self.solver.currentIndexChanged.connect(self.redraw)
        self.what.currentIndexChanged.connect(self.redraw)
        self.redraw(reset=True)

    def _graph(self, *_):
        if self.plot is not None:
            self.plot_box.removeWidget(self.plot)
            self.plot.deleteLater()
            self.plot = None
        k = self.graph_kind.currentData()
        if k is None:
            return
        curves, xl, yl, unit = [], "GHz", "", "dB"
        for r in self.ws.results:
            res = r.fw or {}
            nm = r.solver.split(" ")[0]
            f = np.asarray(res.get("freqs", []), float) / GHZ
            if k == "S":
                S = np.asarray(res["S"])
                for a in range(S.shape[1]):            # port 1 driven: S11, S21, ... (the table has every S_ij)
                    curves.append((f"{nm} S{a + 1}1", f, 20 * np.log10(np.maximum(np.abs(S[:, a, 0]), 1e-12))))
                yl = "|S|"
            elif k in ("rcsE", "rcsH"):
                arr = np.asarray(res["rcs_" + k[-1]])
                iv = int(res.get("view_index", 0))
                curves.append((nm, np.asarray(res["rcs_angles"]), 10 * np.log10(np.maximum(arr[iv] * 1e-6, 1e-30))))
                xl, yl, unit = "deg", "RCS", "dBsm"
            elif k in ("gain0", "gain90"):
                G = np.asarray(res["gain_grid"])
                iv = int(res.get("view_index", 0))
                ph = np.asarray(res["ff_phi"])
                j = int(np.argmin(np.abs(ph - (0 if k == "gain0" else 90))))
                curves.append((nm, np.asarray(res["ff_theta"]), 10 * np.log10(np.maximum(G[iv][:, j], 1e-12))))
                xl, yl, unit = "deg", "gain", "dBi"
            elif k == "Q":
                curves.append((nm, np.asarray(res["eig_f"]) / GHZ, np.asarray(res["eig_Q"])))
                yl, unit = "Q", ""
        self.plot = ResponsePlot(curves, marks=[], unit=unit, logy=False, ylabel=yl, xlabel=xl)
        self.plot.setMinimumHeight(200)
        self.plot_box.addWidget(self.plot)

    def redraw(self, *_, reset=False):
        import pyvista as pv
        ws = self.ws
        m = ws.mesh
        r = ws.results[max(self.solver.currentIndex(), 0)]
        res = r.fw or {}
        key = self.what.currentData()
        if key is None:
            return
        P = m.nodes
        ctype = 24 if m.tets.shape[1] == 10 else 10
        cells = np.hstack([np.full((len(m.tets), 1), m.tets.shape[1]), m.tets]).ravel()
        grid = pv.UnstructuredGrid(cells, np.full(len(m.tets), ctype, np.uint8), P.copy())
        self.note.setText("")
        if key[0] in ("E", "H"):
            F = np.asarray(res["E_view" if key[0] == "E" else "H_view"])[key[1]]
            vals = np.linalg.norm(np.abs(F), axis=1)
            exc = (res.get("exc_kinds") or [])
            if key[1] < len(exc) and exc[key[1]] == "plane":
                unit = "V/m"                      # solved in the wave's own E0 (V/m): no factor (2026-12-21: was x 1000)
            else:
                unit = "V/m per V"
                vals = vals * 1000.0              # port excitation: V/mm -> V/m
            label = "|E|"
            if key[0] == "H":                     # stored as eta0 H
                label, unit = "|H|", unit.replace("V/m", "A/m", 1)
                vals = vals / 376.730313668
        else:
            E = np.asarray(res.get("eig_E"))[key[1]]
            vals = np.linalg.norm(np.abs(E), axis=1)
            if not res.get("eig_fields", True) or not np.any(vals):
                self.note.setText("<span style='color:#b26a00'>This solver gives the resonance's frequency and Q, "
                                  "not its field (Elmer's VectorHelmholtzCalcFields of this build has no eigenmode "
                                  "fields): choose FEniCSx above to see the mode.</span>")
            vals = vals / (vals.max() or 1.0)
            label, unit = "|E| (normalised)", "-"
        hi = float(np.max(vals)) if len(vals) else 1.0
        ws.viewer.show_result(grid, vals, "point", label, unit, (0.0, hi or 1.0), reset=reset)

    def export_touchstone(self, path=None):
        r = self.ws.results[max(self.solver.currentIndex(), 0)]
        S = (r.fw or {}).get("S")
        if S is None:
            return None
        n = S.shape[1]
        if path is None:
            path, _ = QFileDialog.getSaveFileName(self, "Touchstone", os.path.join(self.ws.workdir, f"{self.ws.study.name}.s{n}p"),
                                                  f"Touchstone (*.s{n}p)")
            if not path:
                return None
        return touchstone(r.fw, path)
