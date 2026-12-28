"""3-D magnetostatics workspace (close-out item B10): the structural workspace's geometry, picking, 3-D view and run
machinery, with the magnetostatic study's own panels (Materials, Applied Field, Probes and Forces, Mesh, Solvers),
tree and results (verdict banner, value table per solver, B / H on the model and on a cut plane - the view's Section
tool - probes, forces, energy)."""
from __future__ import annotations

import copy

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QComboBox, QCheckBox, QLabel, QTableWidget, QTableWidgetItem, QTreeWidgetItem, QWidget, QVBoxLayout, QHBoxLayout,
    QGroupBox, QFormLayout, QHeaderView, QAbstractItemView, QMessageBox, QDialog, QProgressBar, QPlainTextEdit,
    QStackedWidget,
)

from impactstudio.gui.icons import icon
from impactstudio.gui.panels import Panel, DirectionPicker, dspin
from ..modules.structural import model as sm
from ..modules.mag3d import mag3d as m3, bh as bhm
from ..modules.mag3d.m3mesh import AIR_TAG
from . import crash
from .runguard import RunGuard, stop_button
from .structural_ws import StructuralWorkspace

CUSTOM = "Custom table (H A/m, B T per line)"


def m3_of(ws):
    """The study's magnetostatic settings dict (created on first use)."""
    if not isinstance(ws.study.mag3d, dict):
        ws.study.mag3d = {}
    return ws.study.mag3d


def _bodies(ws):
    t = ws.tess
    if t is None:
        return []
    return list(zip([int(b) for b in t.bodies], list(t.body_names)))


def body_text(k):
    kind = k.get("kind", "air")
    if kind == "linear":
        return f"magnetic material, mu_r {float(k.get('mu_r', 1)):g}"
    if kind == "nonlinear":
        src = k.get("bh", "TEAM 13 steel (Nakata)")
        return f"soft iron, B-H curve: {src if isinstance(src, str) else f'custom ({len(src)} points)'}"
    if kind == "magnet":
        return f"magnet, Br {float(k.get('Br', 1.2)):g} T along {[round(x, 3) for x in k.get('dir', [0, 0, 1])]}"
    if kind == "coil":
        v = f"{float(k.get('NI', 0)):g} ampere-turns" if k.get("mode", "NI") == "NI" else \
            f"J {float(k.get('J', 0)):g} A/mm²"
        return f"coil, {v} around {[round(x, 3) for x in k.get('axis', [0, 0, 1])]}"
    return "air"


# ------------------------------------------------------------------------------------------------- panels
def parse_bh(text):
    """A B-H table as typed, one 'H B' pair per line (comma, semicolon, tab or space between them). Empty lines are
    skipped, and so is one line of column names at the top; any other line that is not two numbers is refused."""
    pts, seen = [], False
    for i, line in enumerate(text.splitlines(), 1):
        s = line.replace(",", " ").replace(";", " ").split()
        if not s:
            continue
        try:
            h, b = (float(x) for x in s[:2])
            if len(s) != 2 or not (np.isfinite(h) and np.isfinite(b)):
                raise ValueError
        except ValueError:
            if not seen and not any(ch.isdigit() for ch in line):
                seen = True
                continue
            raise ValueError(f"B-H table, line {i} ('{line.strip()[:40]}'): give two numbers, H (A/m) and B (T).") from None
        seen = True
        pts.append([h, b])
    if len(pts) < 2:
        raise ValueError("B-H table: give at least two points, one 'H B' pair per line.")
    return pts


class M3MaterialsPanel(Panel):
    """What each body is: air, magnetic material, soft iron (B-H curve), permanent magnet or coil."""

    def __init__(self, ws):
        super().__init__("Materials (magnetic)", "material", ws)
        m = m3_of(ws)
        self.data = {str(t): dict((m.get("bodies") or {}).get(str(t)) or {"kind": "air"}) for t, _n in _bodies(ws)}
        g = self.group("Bodies")
        self.table = QTableWidget(0, 2)
        self.table.setHorizontalHeaderLabels(["Body", "Kind"])
        self.table.verticalHeader().setVisible(False)
        self.tags = []
        self._mu_of = {}              # body -> {kind: its mu_r}, while the panel is open (_kind_changed)
        for tag, name in _bodies(ws):
            r = self.table.rowCount()
            self.table.insertRow(r)
            it = QTableWidgetItem(name)
            it.setFlags(it.flags() & ~Qt.ItemIsEditable)
            self.table.setItem(r, 0, it)
            cb = QComboBox()
            for kk, lab in m3.BODY_KINDS.items():
                cb.addItem(lab, kk)
            cb.setCurrentIndex(max(cb.findData(self.data[str(tag)].get("kind", "air")), 0))
            cb.currentIndexChanged.connect(lambda _i, r_=r: self._kind_changed(r_))
            self.table.setCellWidget(r, 1, cb)
            self.tags.append(str(tag))
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SingleSelection)
        self.table.setMinimumHeight(60 + 30 * max(len(self.tags), 1))
        g.addRow(self.table)
        # ---- details of the selected body
        d = self.group("Selected body")
        self.dlab = QLabel("")
        d.addRow(self.dlab)
        self.stack = QStackedWidget()
        d.addRow(self.stack)
        self.pages = {}
        # air
        w = QLabel("<span style='color:#555'>Air: mu_r = 1, no source.</span>")
        self.pages["air"] = self.stack.addWidget(w)
        # linear
        w = QWidget()
        f = QFormLayout(w)
        self.mu = dspin(1000.0, 1e-3, 1e7, 3)
        f.addRow("Relative permeability mu_r", self.mu)
        self.pages["linear"] = self.stack.addWidget(w)
        # nonlinear
        w = QWidget()
        f = QFormLayout(w)
        self.curve = QComboBox()
        for nm in bhm.PRESETS:
            self.curve.addItem(nm, nm)
        self.curve.addItem(CUSTOM, "custom")
        f.addRow("B-H curve", self.curve)
        self.table_txt = QPlainTextEdit()
        self.table_txt.setPlaceholderText("0 0\n100 0.5\n300 1.0\n1000 1.4\n10000 1.8")
        self.table_txt.setMaximumHeight(120)
        f.addRow(self.table_txt)
        self.curve.currentIndexChanged.connect(lambda *_: self.table_txt.setVisible(self.curve.currentData() == "custom"))
        self.pages["nonlinear"] = self.stack.addWidget(w)
        # magnet
        w = QWidget()
        f = QFormLayout(w)
        self.br = dspin(1.2, 0.0, 3.0, 4, "T")
        f.addRow("Remanence Br", self.br)
        self.mdir = DirectionPicker([0, 0, 1])
        f.addRow("Magnetised along", self.mdir)
        self.mu_m = dspin(1.05, 0.5, 100.0, 4)
        f.addRow("Recoil permeability mu_r", self.mu_m)
        self.pages["magnet"] = self.stack.addWidget(w)
        # coil
        w = QWidget()
        f = QFormLayout(w)
        self.cmode = QComboBox()
        self.cmode.addItem("Total ampere-turns NI (spread over the winding's cross-section)", "NI")
        self.cmode.addItem("Current density J (A/mm²)", "J")
        f.addRow(self.cmode)
        self.ni = dspin(1000.0, -1e9, 1e9, 3, "A-turns")
        f.addRow("Ampere-turns", self.ni)
        self.jd = dspin(1.0, -1e6, 1e6, 4, "A/mm²")
        f.addRow("Current density", self.jd)
        self.axis = DirectionPicker([0, 0, 1])
        f.addRow("Winding axis (right-hand rule)", self.axis)
        lab = QLabel("<span style='color:#555'>The current goes around the axis, through the axis point at the "
                     "centre of the coil body, along the body's own path: a circle, or a rounded rectangle whose "
                     "straight lengths are found from the body's shape.</span>")
        lab.setWordWrap(True)
        f.addRow(lab)
        self.cmode.currentIndexChanged.connect(self._coil_sync)
        self.pages["coil"] = self.stack.addWidget(w)
        self.cur = None
        self.table.currentCellChanged.connect(lambda r, *_: self._select(r))
        if self.tags:
            self.table.selectRow(0)
            self._select(0)

    def _coil_sync(self, *_):
        ni = self.cmode.currentData() == "NI"
        self.ni.setEnabled(ni)
        self.jd.setEnabled(not ni)

    def _kind_changed(self, r):
        # review 2026-12-24: the combo box already shows the new kind, so _store(r) read the old kind's page into the
        # new kind (another body's custom B-H table copied in; a table with a mistake raised out of this slot). The
        # page is stored under the kind it was filled in for; the new kind starts from this body's own values of it,
        # else the defaults.
        k = self.data[self.tags[r]]
        old, new = k.get("kind", "air"), self.table.cellWidget(r, 1).currentData()
        if self.cur == r:
            try:
                self._store(r, kind=old)
            except ValueError:
                pass                  # a B-H table with a mistake: kept as typed, shown again for that kind
        if old != new:
            # one key, two quantities: a material's mu_r, a magnet's recoil permeability. Each kind's own value is put
            # aside when the kind is left and comes back with it (found 2026-12-25: linear -> nonlinear -> magnet, as the
            # arrow keys step through the list, made a magnet of recoil permeability 100 out of a mu_r of 1000)
            mine = self._mu_of.setdefault(self.tags[r], {})
            if "mu_r" in k:
                mine[old] = k.pop("mu_r")
            if new in mine:
                k["mu_r"] = mine[new]
        k["kind"] = new
        self.table.selectRow(r)
        self._select(r)

    def _store(self, r, kind=None):
        """The detail widgets into the data of row r (kind: the kind the page was filled in for; None = the row's
        kind)."""
        if r is None or r < 0 or r >= len(self.tags):
            return
        k = self.data[self.tags[r]]
        kind = kind or self.table.cellWidget(r, 1).currentData()
        k["kind"] = kind
        if kind == "linear":
            k["mu_r"] = self.mu.value()
        elif kind == "nonlinear":
            k.pop("bh_text", None)    # (only here: a table typed for this body stays while it is another kind)
            if self.curve.currentData() == "custom":
                # the text as typed is kept: a table with a mistake is shown again and refused on OK (found
                # 2026-12-21: it was dropped and the study solved with the TEAM 13 steel)
                k["bh_text"], k["bh"] = self.table_txt.toPlainText(), []
                k["bh"] = parse_bh(k["bh_text"])
            else:
                k["bh"] = self.curve.currentData()
        elif kind == "magnet":
            k.update(Br=self.br.value(), dir=list(map(float, self.mdir.get())), mu_r=self.mu_m.value())
        elif kind == "coil":
            k.update(mode=self.cmode.currentData(), NI=self.ni.value(), J=self.jd.value(),
                     axis=list(map(float, self.axis.get())))

    def _select(self, r):
        if r is None or r < 0 or r >= len(self.tags):
            return
        if self.cur is not None and self.cur != r:
            try:
                self._store(self.cur)
            except ValueError:
                pass
        self.cur = r
        k = self.data[self.tags[r]]
        kind = self.table.cellWidget(r, 1).currentData()
        self.dlab.setText(f"<b>{self.table.item(r, 0).text()}</b>: {m3.BODY_KINDS[kind]}")
        self.stack.setCurrentIndex(self.pages[kind])
        if kind == "linear":
            self.mu.setValue(float(k.get("mu_r", 1000.0)))
        elif kind == "nonlinear":
            src = k.get("bh", "TEAM 13 steel (Nakata)")
            if isinstance(src, str):
                self.curve.setCurrentIndex(max(self.curve.findData(src), 0))
                self.table_txt.setPlainText("")
            else:
                self.curve.setCurrentIndex(self.curve.findData("custom"))
                self.table_txt.setPlainText(k["bh_text"] if "bh_text" in k else
                                            "\n".join(f"{h:g} {b:g}" for h, b in src))
            self.table_txt.setVisible(self.curve.currentData() == "custom")
        elif kind == "magnet":
            self.br.setValue(float(k.get("Br", 1.2)))
            self.mdir.set(k.get("dir", [0, 0, 1]))
            self.mu_m.setValue(float(k.get("mu_r", 1.05)))
        elif kind == "coil":
            self.cmode.setCurrentIndex(max(self.cmode.findData(k.get("mode", "NI")), 0))
            self.ni.setValue(float(k.get("NI", 1000.0)))
            self.jd.setValue(float(k.get("J", 1.0)))
            self.axis.set(k.get("axis", [0, 0, 1]))
            self._coil_sync()

    def apply(self):
        self._store(self.cur)
        bodies = {}
        for r, tag in enumerate(self.tags):
            k = dict(self.data[tag])
            k["kind"] = self.table.cellWidget(r, 1).currentData()
            txt = k.pop("bh_text", None)
            if k["kind"] == "nonlinear":
                try:
                    if txt is not None:
                        k["bh"] = parse_bh(txt)
                    k.setdefault("bh", "TEAM 13 steel (Nakata)")
                    m3.bh_points(k)
                except ValueError as e:
                    raise ValueError(f"{self.table.item(r, 0).text()}: {e}") from None
            if k["kind"] == "coil":
                if np.linalg.norm(k.get("axis", [0, 0, 1])) == 0:
                    raise ValueError("Give the coil's winding axis.")
                if (k.get("mode", "NI") == "NI" and not float(k.get("NI", 0))) or \
                        (k.get("mode") == "J" and not float(k.get("J", 0))):
                    raise ValueError("Give the coil's ampere-turns (or current density).")
            if k["kind"] == "magnet" and np.linalg.norm(k.get("dir", [0, 0, 1])) == 0:
                raise ValueError("Give the magnet's direction.")
            bodies[tag] = k
        m3_of(self.main)["bodies"] = bodies


class M3FieldPanel(Panel):
    """A uniform applied field (the field far away)."""

    def __init__(self, ws):
        super().__init__("Applied Field", "load", ws)
        B0 = np.asarray(m3_of(ws).get("B0") or [0, 0, 0], float)
        g = self.group("Uniform applied field B0")
        mag = float(np.linalg.norm(B0))
        self.dir = DirectionPicker((B0 / mag).tolist() if mag else [0, 0, 1])
        g.addRow("Along", self.dir)
        self.mag = dspin(mag, 0.0, 100.0, 5, "T")
        g.addRow("Flux density", self.mag)
        lab = QLabel("<span style='color:#555'>The field the bodies sit in, far from them (0 = none). It is held on "
                     "the outer air sphere (n x A = n x (B0 x r / 2)), so the sphere should be large enough that the "
                     "bodies' own field has died away there (Mesh: air sphere size).</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def apply(self):
        d = np.asarray(self.dir.get(), float)
        if self.mag.value() > 0 and np.linalg.norm(d) == 0:
            raise ValueError("Give the field's direction.")
        m3_of(self.main)["B0"] = (self.mag.value() * d / max(np.linalg.norm(d), 1e-300)).tolist()


class M3ProbePanel(Panel):
    """Probe points (B there) and the bodies whose force is computed."""

    def __init__(self, ws):
        super().__init__("Probes and Forces", "probe", ws)
        m = m3_of(ws)
        g = self.group("Probe points (x y z in mm, one per line)")
        self.txt = QPlainTextEdit("\n".join(" ".join(f"{c:g}" for c in p) for p in m.get("probes") or []))
        self.txt.setMaximumHeight(130)
        g.addRow(self.txt)
        f = self.group("Force on")
        self.checks = {}
        sel = m.get("forces")
        for tag, name in _bodies(ws):
            kind = ((m.get("bodies") or {}).get(str(tag)) or {}).get("kind", "air")
            c = QCheckBox(name)
            c.setChecked(tag in sel if sel is not None else kind not in ("air", "coil"))
            f.addRow(c)
            self.checks[tag] = c
        lab = QLabel("<span style='color:#555'>Force: Maxwell stress in the air around the body (volume 'eggshell' "
                     "form, a shell of 0.45 x the gap to the next body); the bodies inside need a gap of air.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def apply(self):
        pts = []
        for i, line in enumerate(self.txt.toPlainText().splitlines()):
            s = line.replace(",", " ").split()
            if not s:
                continue
            if len(s) != 3:
                raise ValueError(f"Probe line {i + 1}: give x y z.")
            try:
                pt = [float(x) for x in s]
                if not all(np.isfinite(pt)):
                    raise ValueError
            except ValueError:       # (review 2026-12-24: Python's "could not convert string to float" was shown)
                raise ValueError(f"Probe line {i + 1} ('{line.strip()[:40]}'): give x y z as three numbers "
                                 "in mm.") from None
            pts.append(pt)
        m = m3_of(self.main)
        m["probes"] = pts
        m["forces"] = [t for t, c in self.checks.items() if c.isChecked()]


class M3MeshPanel(Panel):
    def __init__(self, ws):
        super().__init__("Mesh and Air", "mesh", ws)
        m = m3.settings(ws.study)
        g = self.group("Mesh")
        self.h = dspin(float(m["h"]), 0.0, 1e5, 3, "mm")
        g.addRow("Element size in the bodies (0 = automatic)", self.h)
        self.circle = dspin(float(m["circle"]), 8, 96, 0, "", 4)
        g.addRow("Elements per circle (curved faces)", self.circle)
        self.grow = dspin(float(m["grow"]), 0.05, 1.0, 2, "", 0.05)
        g.addRow("Air: size growth per mm of distance", self.grow)
        self.order = QComboBox()
        self.order.addItem("Second order (default)", 2)
        self.order.addItem("First order (faster, coarser)", 1)
        self.order.setCurrentIndex(max(self.order.findData(int(m["order"])), 0))
        g.addRow("Edge elements", self.order)
        a = self.group("Air region")
        self.air = dspin(float(m["air_factor"]), 1.5, 50.0, 2, "x bounding radius", 0.5)
        a.addRow("Air sphere radius", self.air)
        lab = QLabel("<span style='color:#555'>The bodies sit in an air sphere made automatically; on its surface "
                     "the field lines are held tangential (or to the applied field). A sphere 4 x the bodies' "
                     "bounding radius changes the field at the bodies by about (1/4)^3 = 1.6 % of a dipole's; "
                     "make it larger for open magnets. Element size in the air: the size of the body next to it, "
                     "growing with the distance.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)
        # symmetry planes: one per axis, through the bodies' centre by default; the positive side is kept
        s = self.group("Symmetry planes (solve one side only)")
        have = {p["axis"]: p for p in m["symmetry"]}
        P = ws.tess.nodes if ws.tess is not None else np.zeros((1, 3))
        ctr = 0.5 * (P.max(0) + P.min(0))
        self.sym = {}
        for i, ax in enumerate("xyz"):
            cb = QComboBox()
            cb.addItem("none", None)
            for k, txt in m3.SYM_FIELDS.items():
                cb.addItem(txt, k)
            cur = have.get(ax)
            cb.setCurrentIndex(max(cb.findData(cur["field"]) if cur else 0, 0))
            at = dspin(float(cur["at"]) if cur and cur.get("at") is not None else float(ctr[i]), -1e6, 1e6, 3, "mm")
            row = QHBoxLayout()
            row.addWidget(cb, 1)
            row.addWidget(QLabel("at"))
            row.addWidget(at)
            s.addRow(f"Plane {ax} =", row)
            self.sym[ax] = (cb, at)
        lab = QLabel("<span style='color:#555'>Only the side of each plane towards + is meshed and solved (half the "
                     "elements per plane). Choose 'B normal' where the currents and magnets are mirror images "
                     "across the plane (a coil's mid-plane), 'B along' where the mirror reverses them (a plane "
                     "through a coil's axis). Energy and forces are reported for the whole model; probes on the "
                     "other side are mirrored.</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def apply(self):
        sym = [{"axis": ax, "at": at.value(), "field": cb.currentData(), "keep": 1}
               for ax, (cb, at) in self.sym.items() if cb.currentData()]
        m3_of(self.main).update(h=self.h.value(), circle=int(self.circle.value()), grow=self.grow.value(),
                                order=int(self.order.currentData()), air_factor=self.air.value(), symmetry=sym)


class M3SolverPanel(Panel):
    def __init__(self, ws):
        super().__init__("Solvers (cross-check)", "settings", ws)
        f = self.group("Solvers for 3-D magnetostatics")
        avail = m3.available()
        self.checks = {}
        for name, what in (("FEniCSx", "vector potential, Nédélec edge elements, own Newton (SciPy)"),
                           ("Elmer", "MagnetoDynamics WhitneyAV, edge elements")):
            c = QCheckBox(f"{name} - {what}" + ("" if name in avail else "  (not installed)"))
            c.setEnabled(name in avail)
            c.setChecked(name in avail and name not in ws.disabled)
            f.addRow(c)
            self.checks[name] = c
        lab = QLabel("<span style='color:#555'>Both solve the same mesh independently; probes, forces, energy and "
                     "the mean |B| of each body are computed from each one's own B by the same code and compared "
                     "(2 % on energy, 3 % on |B|, 5 % on forces).</span>")
        lab.setWordWrap(True)
        self.body.addWidget(lab)

    def apply(self):
        from .structural_ws import switched_off
        self.main.disabled = switched_off(self.checks)


# ------------------------------------------------------------------------------------------------- workspace
class Mag3dWorkspace(StructuralWorkspace):
    """One 3-D magnetostatic study (one tab)."""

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
        act("Materials", "material", lambda: self.show_panel(M3MaterialsPanel(self)))
        act("Applied Field", "load", lambda: self.show_panel(M3FieldPanel(self)))
        act("Probes / Forces", "probe", lambda: self.show_panel(M3ProbePanel(self)))
        act("Mesh", "mesh", lambda: self.show_panel(M3MeshPanel(self)))
        act("Solvers", "settings", lambda: self.show_panel(M3SolverPanel(self)))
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
            m = m3.settings(st)
        except ValueError:
            m = dict(m3.DEFAULTS, **(st.mag3d or {}))
        root = QTreeWidgetItem(t, [f"{st.name} ({sm.STUDY_TYPES['mag3d']})"])
        root.setIcon(0, icon("settings"))
        root.setData(0, Qt.UserRole, ("study", None))
        f = QFont()
        f.setBold(True)
        root.setFont(0, f)
        it = QTreeWidgetItem(root, ["Materials and sources"])
        it.setIcon(0, icon("material"))
        it.setData(0, Qt.UserRole, ("m3_mat", None))
        for tag, name in _bodies(self):
            c = QTreeWidgetItem(it, [f"{name}: {body_text(m['bodies'].get(str(tag)) or {'kind': 'air'})}"])
            c.setIcon(0, icon("body"))
            c.setData(0, Qt.UserRole, ("m3_mat", tag))
        B0 = np.asarray(m["B0"], float)
        c = QTreeWidgetItem(root, ["Applied field: " + (f"{np.linalg.norm(B0):g} T along "
                                                        f"{[round(x, 3) for x in (B0 / np.linalg.norm(B0))]}"
                                                        if np.linalg.norm(B0) else "none")])
        c.setIcon(0, icon("load"))
        c.setData(0, Qt.UserRole, ("m3_field", None))
        # (review 2026-12-24: "forces on every magnetic bodies")
        fs = m["forces"]
        nf = "every magnetic body" if fs is None else f"{len(fs)} bod{'y' if len(fs) == 1 else 'ies'}"
        c = QTreeWidgetItem(root, [f"Probes: {len(m['probes'])}; forces on {nf}"])
        c.setIcon(0, icon("probe"))
        c.setData(0, Qt.UserRole, ("m3_probe", None))
        ms = QTreeWidgetItem(root, ["Mesh" + (f" ({self.mesh.summary()})" if self.mesh else
                                              f" (air sphere {m['air_factor']:g} x the bounding radius)")])
        ms.setIcon(0, icon("mesh"))
        ms.setData(0, Qt.UserRole, ("m3_mesh", None))
        if m.get("symmetry"):
            c = QTreeWidgetItem(ms, ["Symmetry: " + ", ".join(
                f"{p['axis']} = {p['at']:g} mm" if p.get("at") is not None else f"{p['axis']} through the centre"
                for p in m["symmetry"]) + " - " + ", ".join(
                f"B {'normal to' if p['field'] == 'normal' else 'along'} {p['axis']}" for p in m["symmetry"])])
            c.setIcon(0, icon("mesh"))
            c.setData(0, Qt.UserRole, ("m3_mesh", None))
        avail = [n for n in m3.available() if n not in self.disabled]
        it = QTreeWidgetItem(root, [f"Solvers: {', '.join(avail) or 'none installed'}"])
        it.setIcon(0, icon("settings"))
        it.setData(0, Qt.UserRole, ("m3_solvers", None))
        r = QTreeWidgetItem(root, ["Results" + ({"verified": " - VERIFIED", "disagree": " - UNVERIFIED (solvers disagree)",
                                                 "single": " - single solver (not cross-checked)",
                                                 "partial": " - partly cross-checked"}.get(self.verdict[0], "")
                                                if self.verdict else
                                                {"running": " (running...)", "stopped": " - stopped",
                                                 "failed": " - run failed"}.get(self.run_status, " (not run)"))])
        r.setIcon(0, icon("results"))
        r.setData(0, Qt.UserRole, ("results", None))
        t.expandAll()

    def _panel_for(self, k):
        return {"m3_mat": lambda: M3MaterialsPanel(self), "m3_field": lambda: M3FieldPanel(self),
                "m3_probe": lambda: M3ProbePanel(self), "m3_mesh": lambda: M3MeshPanel(self),
                "m3_solvers": lambda: M3SolverPanel(self)}.get(k)

    def _edit_item(self, item, _c=0):
        d = item.data(0, Qt.UserRole)
        if not d:
            return
        k, _i = d
        p = self._panel_for(k)
        if p is not None:
            self.show_panel(p())
        elif k == "results":
            self.show_results()

    def _tree_click(self, item, _c=0):
        if self.panel is not None or self.results_panel is not None or self.tess is None:
            return
        k, i = item.data(0, Qt.UserRole) or (None, None)
        faces = []
        if k == "m3_mat" and i is not None:
            fb = np.asarray(self.tess.face_body)
            faces = [int(f) for f in fb[fb[:, 1] == int(i), 0]]
        self.viewer.set_selection(faces)

    def tree_menu_for(self, item):
        from PySide6.QtWidgets import QMenu
        d = item.data(0, Qt.UserRole)
        if not d:
            return None
        k, _i = d
        m = QMenu(self)
        if k == "study":
            m.addAction(icon("run"), "Run", self.run)
            m.addAction("Rename...", self.rename)
            if self.results:
                m.addAction(icon("results"), "Show Results", self.show_results)
        elif k == "results":
            m.addAction(icon("results"), "Show Results", self.show_results)
        else:
            m.addAction(icon("settings"), "Edit Definition...", lambda: self._edit_item(item))
        return m

    def redraw(self, reset=False):
        if self.tess is None or self.results_panel is not None:
            return
        t = self.tess
        self.viewer.show_surface(t.nodes, t.tris, t.tri_face, reset=reset, face_body=getattr(t, "face_body", None))
        self.viewer.clear_glyphs()
        m = m3_of(self)
        fb = np.asarray(t.face_body)
        for tag, k in (m.get("bodies") or {}).items():
            faces = [int(f) for f in fb[fb[:, 1] == int(tag), 0]]
            nodes = t.nodes[t.face_nodes(faces)] if faces else np.zeros((0, 3))
            if not len(nodes):
                continue
            c = 0.5 * (nodes.max(0) + nodes.min(0))
            if k.get("kind") == "magnet":
                self.viewer.add_arrow_glyph(np.array([c]), np.asarray(k.get("dir", [0, 0, 1]), float))
            elif k.get("kind") == "coil":
                self.viewer.add_arrow_glyph(np.array([c]), np.asarray(k.get("axis", [0, 0, 1]), float))
        B0 = np.asarray(m.get("B0") or [0, 0, 0], float)
        if np.linalg.norm(B0):
            P = t.nodes
            ctr = 0.5 * (P.max(0) + P.min(0))
            span = float(np.linalg.norm(P.max(0) - P.min(0)))
            self.viewer.add_arrow_glyph(np.array([ctr - B0 / np.linalg.norm(B0) * 0.8 * span]), B0)
        self.viewer.render()

    def preflight(self):
        issues = m3.issues(self.study, self.tess)
        names = [n for n in m3.available() if n not in self.disabled]
        if not names:
            issues.append("No magnetostatic solver installed (FEniCSx in the Windows solver pack, Elmer).")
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
        v.addWidget(QLabel("Meshing (bodies in an air sphere) and solving (3-D magnetostatics)..."))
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
        snap, geo = copy.deepcopy(self.study), copy.deepcopy(self.geometry)
        wd = self.workdir

        def work(log):
            m = m3.settings(snap)
            log(f"Meshing: air sphere {m['air_factor']:g} x the bodies' bounding radius")
            mesh = m3.mesh_study(snap, geo, wd, log=log)
            log(mesh.summary())
            def one(n):
                log(f"Solving with {n}...")
                r = m3.run(n, snap, mesh, wd, log=log)
                log(f"  {n}: done in {r.seconds:.1f} s")
                return r
            from ..core import sidebyside
            res = sidebyside.run_all(names, one, 0, log=log, max_parallel=1)
            return (mesh, res, {})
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
        self.verdict = m3.verdict(self.study, self.results)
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
            self.results_panel = Mag3dResultsPanel(self)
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
                       "solver only or could not be computed (see below)."}[status]


def summary_text(res):
    """Energy, forces, probes of one solver's result, as HTML lines."""
    names = res.get("names", {})
    L = [f"<b>Stored energy</b> {res['energy']:.6g} J"]
    sym = res.get("symmetry") or []
    if sym:
        part = {1: "half", 2: "a quarter"}.get(len(sym), "an eighth")
        L.append(f"<span style='color:#555'>Solved on {part} of the model (symmetry planes "
                 + ", ".join(f"{p['axis']} = {float(p['at']):g} mm" for p in sym)
                 + "); energy and forces are those of the whole model.</span>")
    for b, fv in (res.get("forces") or {}).items():
        F = np.asarray(fv[0])
        L.append(f"<b>Force on {names.get(int(b), b)}</b> ({F[0]:.4g}, {F[1]:.4g}, {F[2]:.4g}) N, "
                 f"|F| {np.linalg.norm(F):.4g} N (shell {fv[1]:.3g} mm)")
        if len(fv) > 3 and fv[3] < 2.0:
            L.append(f"<span style='color:#b26a00'>The air shell around {names.get(int(b), b)} is only "
                     f"{fv[3]:.1f} elements thick: the force needs a finer mesh in the gap (Mesh: element size).</span>")
    for b, why in (res.get("force_errors") or {}).items():
        L.append(f"<span style='color:#c62828'><b>Force on {names.get(int(b), b)}: not computed</b> - {why}</span>")
    pb = res.get("probe_B")
    if pb is not None:
        for i, (p, B) in enumerate(zip(res["probe_pts"], pb)):
            txt = "outside the mesh" if not np.all(np.isfinite(B)) else \
                f"B = ({B[0]:.5g}, {B[1]:.5g}, {B[2]:.5g}) T, |B| {np.linalg.norm(B):.5g} T"
            L.append(f"<b>Probe {i + 1}</b> at ({p[0]:g}, {p[1]:g}, {p[2]:g}) mm: {txt}")
    for b, v in (res.get("max_B") or {}).items():
        L.append(f"max |B| in {names.get(int(b), b)}: {v:.4g} T (mean {res['mean_B'][b]:.4g} T)")
    if res.get("newton"):
        L.append(f"nonlinear iterations: {res['newton']}")
    return "<br>".join(L)


class Mag3dResultsPanel(QWidget):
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
        self.evidence = evidence.add(lay, "mag3d", ws.study)
        from .structural_ws import solver_notes
        nt = solver_notes(ws)
        if nt is not None:
            lay.addWidget(nt)
        tbl = QTableWidget(len(rows), len(names) + 2)
        tbl.setMinimumHeight(min(60 + 30 * len(rows), 260))
        tbl.setHorizontalHeaderLabels(["Result"] + [n.split(" ")[0] for n in names] + ["Diff. (tol.)"])
        for i, (k, vals, spread) in enumerate(rows):
            tbl.setItem(i, 0, QTableWidgetItem(k))
            for j, v in enumerate(vals):
                tbl.setItem(i, j + 1, QTableWidgetItem("-" if v is None else f"{v:.6g}"))
            t_ = m3.tol_of(k)
            tbl.setItem(i, len(names) + 1, QTableWidgetItem("" if spread is None else
                                                            f"{spread * 100:.3g} % ({t_ * 100:g} %)"))
        tbl.setTextElideMode(Qt.ElideNone)
        tbl.setWordWrap(False)
        tbl.resizeColumnsToContents()
        tbl.verticalHeader().setVisible(False)
        tbl.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.table = tbl
        lay.addWidget(tbl, 1)
        g = QGroupBox("Field on the model (use Section in the toolbar for a cut plane)")
        f = QFormLayout(g)
        self.solver = QComboBox()
        for r in ws.results:
            self.solver.addItem(r.solver)
        f.addRow("Solver", self.solver)
        self.what = QComboBox()
        for lab, key in (("|B| flux density (T)", ("B", None)), ("|H| field strength (A/m)", ("H", None)),
                         ("Bx (T)", ("B", 0)), ("By (T)", ("B", 1)), ("Bz (T)", ("B", 2))):
            self.what.addItem(lab, key)
        f.addRow("Field", self.what)
        self.air = QCheckBox("Show the air")
        self.air.setChecked(False)
        f.addRow(self.air)
        lay.addWidget(g)
        self.info = QLabel("")
        self.info.setWordWrap(True)
        self.info.setTextInteractionFlags(Qt.TextSelectableByMouse)
        gi = QGroupBox("Energy, forces, probes")
        QVBoxLayout(gi).addWidget(self.info)
        lay.addWidget(gi)
        self.solver.currentIndexChanged.connect(self.redraw)
        self.what.currentIndexChanged.connect(self.redraw)
        self.air.toggled.connect(self.redraw)
        self.redraw(reset=True)

    def grid_values(self):
        """(pyvista grid, point values, label, unit) of the chosen field: nodes repeated per body (B and H jump at
        material faces)."""
        import pyvista as pv
        ws = self.ws
        m = ws.mesh
        r = ws.results[max(self.solver.currentIndex(), 0)]
        res = r.mag or {}
        which, comp = self.what.currentData()
        F = np.asarray(res["B_el" if which == "B" else "H_el"], float)
        keep = np.ones(len(m.tets), bool) if self.air.isChecked() else (m.tet_body != AIR_TAG)
        pts, vals, cells = [], [], []
        off = 0
        for b in m.bodies:
            mk = (m.tet_body == b) & keep
            if not mk.any():
                continue
            T = m.tets[mk]
            nodes, inv = np.unique(T.ravel(), return_inverse=True)
            acc = np.zeros((len(nodes), 3))
            cnt = np.zeros(len(nodes))
            np.add.at(acc, inv, F[mk].reshape(-1, 3))
            np.add.at(cnt, inv, 1.0)
            pts.append(m.nodes[nodes])
            vals.append(acc / cnt[:, None])
            cells.append(inv.reshape(T.shape) + off)
            off += len(nodes)
        P = np.concatenate(pts)
        V = np.concatenate(vals)
        C = np.concatenate(cells)
        ctype = 24 if C.shape[1] == 10 else 10
        grid = pv.UnstructuredGrid(np.hstack([np.full((len(C), 1), C.shape[1]), C]).ravel(),
                                   np.full(len(C), ctype, np.uint8), P)
        v = np.linalg.norm(V, axis=1) if comp is None else V[:, comp]
        label = ("|B|" if which == "B" else "|H|") if comp is None else f"B{'xyz'[comp]}"
        return grid, v, label, ("T" if which == "B" else "A/m")

    def redraw(self, *_, reset=False):
        ws = self.ws
        r = ws.results[max(self.solver.currentIndex(), 0)]
        self.info.setText(summary_text(r.mag or {}))
        grid, v, label, unit = self.grid_values()
        lo, hi = (float(np.min(v)), float(np.max(v))) if len(v) else (0.0, 1.0)
        if self.what.currentData()[1] is None:
            lo = 0.0
        ws.viewer.show_result(grid, v, "point", label, unit, (lo, hi if hi > lo else lo + 1.0), reset=reset)
