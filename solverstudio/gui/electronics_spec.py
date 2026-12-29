"""Electronics cooling (close-out C8) in the parametric study window: the board with its layer stack, the components
(each a heat source: a block of its own material or the two-resistor compact model from the datasheet), a finned heat
sink with an interface pad, and the cooling - natural or forced convection with radiation from published
correlations, or the air itself solved as a conjugate flow. Solved by scikit-fem, CalculiX and Elmer on one grid
(modules/electronics); the values table and the verdict come from modules.systems.domains.run."""
from __future__ import annotations

import copy

import numpy as np
import pyvista as pv

from ..modules.electronics import model as M, domain as ED
from . import param_domains as PD
from .param_domains import Meta, Group, View, Graph, solid, field, box, ok_results

ED.register()

BOARD_C, COMP_C, SINK_C, TIM_C, AIR_C = "#2f7d3a", "#30343a", "#c3cad2", "#e59bb5", "#9fc5e8"
MODEL_LABELS = {"2R": "Two-resistor model (Rjc, Rjb from the datasheet)",
                "block": "Block of its own material (power spread through it)"}


# ======================================================================= custom panel parts
def _layer_table(ws, panel):
    from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QTableWidget, QTableWidgetItem, QPushButton,
                                   QHeaderView, QLabel, QComboBox)

    class _W(QWidget):
        def __init__(self):
            super().__init__()
            lay = QVBoxLayout(self)
            lay.setContentsMargins(0, 0, 0, 0)
            lay.addWidget(QLabel("<b>Layer stack</b> (top to bottom)"))
            self.tbl = QTableWidget(0, 3)
            self.tbl.setHorizontalHeaderLabels(["Layer", "Thickness [µm]", "Copper coverage [%]"])
            self.tbl.horizontalHeader().setSectionResizeMode(QHeaderView.Stretch)
            self.tbl.verticalHeader().setVisible(False)
            self.tbl.setMinimumHeight(200)
            for L in ws.p["layers"]:
                self._row(L, preview=False)
            lay.addWidget(self.tbl)
            row = QHBoxLayout()
            for text, slot in (("Add copper layer", lambda: self._row({"kind": "copper", "t_um": 35.0,
                                                                          "coverage": 50.0})),
                               ("Add dielectric", lambda: self._row({"kind": "dielectric", "t_um": 200.0})),
                               ("Remove last", self._remove)):
                b = QPushButton(text)
                b.clicked.connect(slot)
                row.addWidget(b)
            lay.addLayout(row)
            self.tbl.itemChanged.connect(lambda _it: panel._preview())

        def _row(self, L, preview=True):
            self.tbl.blockSignals(True)
            r = self.tbl.rowCount()
            self.tbl.insertRow(r)
            cb = QComboBox()
            cb.addItem("Copper", "copper")
            cb.addItem("Dielectric (FR-4)", "dielectric")
            cb.setCurrentIndex(0 if L.get("kind") == "copper" else 1)
            cb.currentIndexChanged.connect(lambda _i: panel._preview())
            self.tbl.setCellWidget(r, 0, cb)
            self.tbl.setItem(r, 1, QTableWidgetItem(f"{float(L.get('t_um', 35.0)):g}"))
            self.tbl.setItem(r, 2, QTableWidgetItem(f"{float(L.get('coverage', 100.0)):g}"
                                                    if L.get("kind") == "copper" else "-"))
            self.tbl.blockSignals(False)
            if preview:
                panel._preview()

        def _remove(self):
            if self.tbl.rowCount() > 1:
                self.tbl.removeRow(self.tbl.rowCount() - 1)
                panel._preview()

        def values(self):
            out = []
            for r in range(self.tbl.rowCount()):
                kind = self.tbl.cellWidget(r, 0).currentData()
                try:
                    t = float(self.tbl.item(r, 1).text())
                except (AttributeError, ValueError):
                    raise ValueError(f"Layer {r + 1}: the thickness must be a number (µm).")
                if not 0 < t < 1e6:                       # (nan and inf are numbers to float())
                    raise ValueError(f"Layer {r + 1}: the thickness must be above 0 and below 1,000,000 µm.")
                L = {"kind": kind, "t_um": t}
                if kind == "copper":
                    try:
                        L["coverage"] = float(self.tbl.item(r, 2).text())
                    except (AttributeError, ValueError):
                        raise ValueError(f"Layer {r + 1}: the copper coverage must be a number (%).")
                out.append(L)
            return {"layers": out}
    return _W()


COMP_FIELDS = [("name", "Name", None, ""), ("x", "Centre x", (0.0, 1e4, 3), "mm"), ("y", "Centre y", (0.0, 1e4, 3), "mm"),
               ("L", "Length (x)", (0.01, 1e4, 3), "mm"), ("W", "Width (y)", (0.01, 1e4, 3), "mm"),
               ("H", "Height", (0.01, 1e3, 3), "mm"), ("P", "Power", (0.0, 1e4, 4), "W"),
               ("model", "Thermal model", None, ""), ("Rjc", "Junction to case Rjc", (0.0, 1e5, 4), "K/W"),
               ("Rjb", "Junction to board Rjb", (0.0, 1e5, 4), "K/W"),
               ("k", "Package conductivity (block)", (0.001, 1e4, 3), "W/(m·K)"),
               ("eps", "Emissivity", (0.0, 1.0, 3), ""), ("vias", "Thermal vias under it (0 = none)", (0, 10000, 0), ""),
               ("via_d", "Via drill diameter", (0.05, 10.0, 3), "mm"), ("via_t", "Via plating thickness", (1.0, 500.0, 1), "µm")]


def _comp_editor(ws, panel):
    from PySide6.QtWidgets import (QWidget, QVBoxLayout, QHBoxLayout, QPushButton, QLabel, QComboBox, QFormLayout,
                                   QLineEdit, QSpinBox)
    from impactstudio.gui.panels import dspin

    class _W(QWidget):
        def __init__(self):
            super().__init__()
            self.comps = copy.deepcopy(ws.p["comps"])
            self.cur = 0
            # the component under the heat sink, by its place in the list: a new name is followed, a removed one takes
            # the sink's seat with it (found 2026-12-21: both were refused until the sink was set to none elsewhere)
            self.sink = next((c for c in self.comps if str(c["name"]) == str(ws.p.get("sink_on", "none"))), None)
            lay = QVBoxLayout(self)
            lay.setContentsMargins(0, 0, 0, 0)
            row = QHBoxLayout()
            row.addWidget(QLabel("<b>Component</b>"))
            self.pick = QComboBox()
            row.addWidget(self.pick, 1)
            lay.addLayout(row)
            row2 = QHBoxLayout()
            for text, slot in (("Add", self._add), ("Remove", self._remove)):
                b = QPushButton(text)
                b.clicked.connect(slot)
                row2.addWidget(b)
            lay.addLayout(row2)
            self.form = QFormLayout()
            self.w = {}
            for k, lab, rng, unit in COMP_FIELDS:
                if k == "name":
                    w = QLineEdit()
                    w.editingFinished.connect(self._changed)
                elif k == "model":
                    w = QComboBox()
                    for m_, t in MODEL_LABELS.items():
                        w.addItem(t, m_)
                    w.currentIndexChanged.connect(self._changed)
                elif k == "vias":
                    w = QSpinBox()
                    w.setRange(0, 10000)
                    w.setKeyboardTracking(False)
                    w.valueChanged.connect(self._changed)
                else:
                    w = dspin(0.0, rng[0], rng[1], rng[2], unit)
                    w.valueChanged.connect(self._changed)
                self.form.addRow(lab, w)
                self.w[k] = w
            lay.addLayout(self.form)
            self.note = QLabel("")
            self.note.setWordWrap(True)
            self.note.setStyleSheet("color:#555;")
            lay.addWidget(self.note)
            self._fill_pick()
            self.pick.currentIndexChanged.connect(self._select)
            self._show()

        def _fill_pick(self):
            self.pick.blockSignals(True)
            self.pick.clear()
            for c in self.comps:
                self.pick.addItem(str(c["name"]))
            self.pick.setCurrentIndex(min(self.cur, len(self.comps) - 1))
            self.pick.blockSignals(False)

        def _show(self):
            if not self.comps:
                return
            c = self.comps[self.cur]
            for k, w in self.w.items():
                w.blockSignals(True)
                if k == "name":
                    w.setText(str(c["name"]))
                elif k == "model":
                    w.setCurrentIndex(max(w.findData(c["model"]), 0))
                elif k == "vias":
                    w.setValue(int(c.get("vias", 0)))
                else:
                    w.setValue(float(c.get(k, 0.0)))
                w.blockSignals(False)
            two = c["model"] == "2R"
            for k in ("Rjc", "Rjb"):
                self.w[k].setEnabled(two)
            self.w["k"].setEnabled(not two)
            for k in ("via_d", "via_t"):
                self.w[k].setEnabled(int(c.get("vias", 0)) > 0)
            self.note.setText(
                "Two-resistor model: the package is the junction node, joined to its top face (the case) through "
                "Rjc and to the board under it through Rjb; its sides carry no heat (JEDEC's two-resistor model). "
                "The junction temperature is an output." if two else
                "Block: the package is a solid of the given conductivity with its power spread evenly through it; "
                "the junction is taken as its hottest point.")

        def _changed(self, *_):
            if not self.comps:
                return
            c = self.comps[self.cur]
            for k, w in self.w.items():
                if k == "name":
                    c["name"] = w.text().strip() or c["name"]
                elif k == "model":
                    c["model"] = w.currentData()
                elif k == "vias":
                    c["vias"] = int(w.value())
                else:
                    c[k] = float(w.value())
            self.pick.setItemText(self.cur, str(c["name"]))
            self._show()
            panel._preview()

        def _select(self, i):
            if 0 <= i < len(self.comps):
                self.cur = i
                self._show()

        def _add(self):
            n = 1
            names = {str(c["name"]) for c in self.comps}
            while f"U{n}" in names:
                n += 1
            Lb, Wb = float(ws.p["board_L"]), float(ws.p["board_W"])
            self.comps.append({"name": f"U{n}", "x": Lb / 2, "y": Wb / 4, "L": 5.0, "W": 5.0, "H": 1.0, "P": 0.5,
                               "model": "block", "Rjc": 2.0, "Rjb": 10.0, "k": 0.9, "eps": 0.9, "vias": 0,
                               "via_d": 0.3, "via_t": 25.0})
            self.cur = len(self.comps) - 1
            self._fill_pick()
            self._show()
            panel._preview()

        def _remove(self):
            if len(self.comps) <= 1:
                return
            del self.comps[self.cur]
            self.cur = max(0, self.cur - 1)
            self._fill_pick()
            self._show()
            panel._preview()

        def values(self):
            on = next((str(c["name"]) for c in self.comps if c is self.sink), "none")
            return {"comps": copy.deepcopy(self.comps), "sink_on": on if self.sink is not None else
                    ws.p.get("sink_on", "none")}
    return _W()


def _sink_on(ws, panel):
    from PySide6.QtWidgets import QWidget, QHBoxLayout, QLabel, QComboBox

    class _W(QWidget):
        def __init__(self):
            super().__init__()
            lay = QHBoxLayout(self)
            lay.setContentsMargins(0, 0, 0, 0)
            lay.addWidget(QLabel("Sits on"))
            self.cb = QComboBox()
            self.cb.addItem("(no heat sink)", "none")
            for c in ws.p["comps"]:
                self.cb.addItem(str(c["name"]), str(c["name"]))
            self.cb.setCurrentIndex(max(self.cb.findData(str(ws.p.get("sink_on", "none"))), 0))
            self.cb.currentIndexChanged.connect(lambda _i: panel._preview())
            lay.addWidget(self.cb, 1)

        def values(self):
            return {"sink_on": self.cb.currentData()}
    return _W()


# ======================================================================= the spec
class ElectronicsSpec(PD.SystemsSpec):
    key, short, icon, study_name = "electronics", "Electronics cooling", "settings", "Electronics 1"
    names = {"elec_skfem": ("scikit-fem", "scikit-fem: trilinear hexahedra on the model's grid, its own assembly and "
                                          "direct solve (conduction)"),
             "elec_ccx": ("CalculiX", "CalculiX 2.2x: DC3D8 heat-transfer bricks, orthotropic *CONDUCTIVITY, *FILM, "
                                      "*DFLUX - its own input deck and solver (conduction)"),
             "elec_elmer": ("Elmer", "Elmer FEM: HeatSolver on 808 bricks, tensor conductivity, Robin boundaries "
                                     "(conduction)"),
             "elec_foam": ("OpenFOAM (conjugate)", "OpenFOAM v2412 chtMultiRegionSimpleFoam: the air solved "
                                                   "(Boussinesq buoyancy) with the solids - conjugate cooling only"),
             "elec_elmer_cht": ("Elmer (conjugate)", "Elmer FEM: Navier-Stokes (Boussinesq) + heat on one grid of "
                                                     "air and solids - conjugate cooling only")}

    def __init__(self):
        rng = {"board_L": dict(lo=1, hi=2000, dec=2), "board_W": dict(lo=1, hi=2000, dec=2),
               "k_cu": dict(lo=1, hi=2000, dec=1), "k_d_xy": dict(lo=0.01, hi=100, dec=3, step=0.05),
               "k_d_z": dict(lo=0.01, hi=100, dec=3, step=0.05), "board_eps": dict(lo=0, hi=1, dec=3, step=0.05),
               "Ta": dict(lo=-100, hi=200, dec=2), "U": dict(lo=0, hi=100, dec=3, step=0.5),
               "h_fixed": dict(lo=0.001, hi=1e6, dec=3), "edge_T": dict(lo=-100, hi=300, dec=2),
               "sink_L": dict(lo=0.1, hi=1000, dec=2), "sink_W": dict(lo=0.1, hi=1000, dec=2),
               "sink_t": dict(lo=0.01, hi=100, dec=3), "fins": dict(lo=0, hi=200, integer=True),
               "fin_t": dict(lo=0.01, hi=100, dec=3), "fin_h": dict(lo=0.0, hi=500, dec=2),
               "sink_k": dict(lo=0.1, hi=2000, dec=1), "sink_eps": dict(lo=0, hi=1, dec=3, step=0.05),
               "tim_t": dict(lo=1, hi=10000, dec=1), "tim_k": dict(lo=0.01, hi=1000, dec=3),
               "mesh_h": dict(lo=0.05, hi=100, dec=3, step=0.5), "mesh_hz": dict(lo=0.01, hi=100, dec=3, step=0.25),
               "board_cells": dict(lo=1, hi=20, integer=True), "comp_cells": dict(lo=1, hi=50, integer=True),
               "radiation": dict(lo=0, hi=1, integer=True), "edge_hold": dict(lo=0, hi=1, integer=True)}
        super().__init__(rng)
        self.meta["board_cells"].tip = (
            "Used when the board is one body: at least this many cells through its thickness, thinner towards the "
            "packages. With too few a small package comes out too cool, and the three solvers agree on it, because they "
            "share the grid. The conjugate option uses at least 8.")
        self.meta["radiation"] = Meta("Radiation to the surroundings", 1, choices=[1, 0], labels={1: "on", 0: "off"})
        self.meta["edge_hold"] = Meta("Board edges", 0, choices=[0, 1],
                                      labels={0: "cooled by the air", 1: "held at a temperature (clamped to a chassis)"})
        self.meta["board_model"] = Meta("Board in the mesh", "layers", choices=["layers", "orthotropic"],
                                        labels={"layers": "every layer meshed",
                                                "orthotropic": "one body, averaged conductivity (large parts only)"})
        self.meta["fin_dir"] = Meta("Fins run", "x", choices=["x", "y"],
                                    labels={"x": "along the board's length (x)",
                                            "y": "along the board's width (y; upright on a standing board)"})
        self.meta["cooling"] = Meta("Cooling", "natural", choices=["natural", "forced", "fixed", "conjugate"],
                                    labels={"natural": "Natural convection (still air, correlations)",
                                            "forced": "Forced convection (air speed along x, flat-plate correlation)",
                                            "fixed": "Given film coefficient h",
                                            "conjugate": "Conjugate: the air solved by flow solvers"})
        self.meta["orientation"] = Meta("Board orientation", "horizontal", choices=["horizontal", "vertical"],
                                        labels={"horizontal": "horizontal (components on top)",
                                                "vertical": "vertical (standing, y up)"})
        self.groups = [
            Group("board", "Board", "body", ["board_L", "board_W", "board_model", "k_cu", "k_d_xy", "k_d_z",
                                              "board_eps"], self._board_summary, widget=_layer_table,
                  note=self._board_note,
                  reset=lambda p, d: p.update(layers=copy.deepcopy(d["layers"]))),
            Group("comps", "Components", "load", [], self._comp_summary, widget=_comp_editor,
                  reset=lambda p, d: p.update(comps=copy.deepcopy(d["comps"])),
                  note="Each component stands on the board's top face (x, y = its centre). A heat sink, if any, "
                       "sits on one of them (Heat Sink)."),
            Group("sink", "Heat Sink", "settings", ["sink_L", "sink_W", "sink_t", "fins", "fin_dir", "fin_t", "fin_h",
                                                    "sink_k", "sink_eps", "tim_t", "tim_k"], self._sink_summary,
                  widget=_sink_on, reset=lambda p, d: p.update(sink_on=self._sink_reset(p, d)),
                  visible=lambda p, k: int(p["fins"]) > (1 if k == "fin_dir" else 0)
                  if k in ("fin_dir", "fin_t", "fin_h") else True, note=self._sink_note),
            Group("cooling", "Cooling", "velocity", ["cooling", "orientation", "Ta", "U", "h_fixed", "radiation",
                                                     "edge_hold", "edge_T"], self._cool_summary,
                  visible=self._cool_visible, note=self._cool_note),
            Group("mesh", "Mesh", "mesh", ["mesh_h", "mesh_hz", "board_cells", "comp_cells"],
                  lambda p: f"cells up to {p['mesh_h']:g} mm along the board, {p['mesh_hz']:g} mm in height",
                  note=self._mesh_note),
        ]

    @staticmethod
    def _sink_reset(p, d):
        """The component the heat sink sits on after Heat Sink > Reset to defaults: the one it sits on now if that is
        still a component, else the default one if the model has it, else none (review 2026-12-24: it went back to
        "U1" after U1 was renamed, and Run was refused)."""
        names = [str(c["name"]) for c in p["comps"]]
        for on in (p.get("sink_on"), d["sink_on"]):
            if str(on) in names:
                return str(on)
        return "none"

    # ------------------------------------------------------------------ values
    def defaults(self):
        d = super().defaults()
        m = M.defaults()
        for k in ("layers", "comps", "sink_on"):
            d[k] = copy.deepcopy(m[k])
        for k, v in m.items():
            d.setdefault(k, v)
        return d

    def check(self, p):
        return M.check(p)

    def missing(self, disabled):
        return []

    def report_extra(self, p):
        rows = []
        for i, L in enumerate(p["layers"]):
            rows.append((f"Board layer {i + 1}", f"{L['kind']}, {L['t_um']:g} µm" +
                         (f", {L['coverage']:g} % copper" if L["kind"] == "copper" else "")))
        for c in p["comps"]:
            rows.append((f"Component {c['name']}", f"{c['L']:g} x {c['W']:g} x {c['H']:g} mm at ({c['x']:g}, "
                                                   f"{c['y']:g}), {c['P']:g} W, " +
                         (f"two-resistor Rjc {c['Rjc']:g} K/W, Rjb {c['Rjb']:g} K/W" if c["model"] == "2R" else
                          f"block k {c['k']:g} W/(m K)") +
                         (f", {int(c['vias'])} vias Ø{c['via_d']:g} mm" if int(c.get("vias", 0)) else "")))
        rows.append(("Heat sink on", str(p.get("sink_on", "none"))))
        return rows

    @staticmethod
    def _board_summary(p):
        try:
            kin, kth, t, _ = M.board_k(p)
        except Exception:  # noqa: BLE001
            return "layer stack incomplete"
        return f"{p['board_L']:g} x {p['board_W']:g} x {t:.3g} mm, {len(p['layers'])} layers, k {kin:.3g} / {kth:.3g} W/(m K)"

    @staticmethod
    def _board_note(p):
        try:
            kin, kth, t, _ = M.board_k(p)
        except Exception as e:  # noqa: BLE001
            return f"Layer stack: {e}"
        txt = (f"The board is {t:.4g} mm thick. Averaged over its layers it conducts {kin:.4g} W/(m K) along the board "
               f"and {kth:.4g} W/(m K) through it. Copper coverage: the share of a layer that is copper, taken as an even "
               f"plane with holes - the best case. Enter 0 % for a layer of separate tracks.")
        if p.get("board_model") == "layers":
            return txt
        try:
            err = M.one_body_error(p)
        except Exception:  # noqa: BLE001 - values still being typed: the check names what is wrong
            return txt
        return txt + (" As one body the board has only these two averages, which suits large parts: against the layers "
                      "the rise of the board comes out " +
                      ", ".join(f"{100 * e:+.0f} % under {n}" for n, e in err) + ".")

    @staticmethod
    def _mesh_note(p):
        txt = ("A grid of bricks whose lines pass through every part's faces (all parts are boxes), so it fits the model "
               "exactly; finer beside every package that gives off heat. The same grid goes to every solver.")
        return txt + "".join(" " + t for t in ElectronicsSpec._coarse(p))

    @staticmethod
    def _coarse(p):
        """What to say when a large board leaves no room for the small cells its packages need ([] = it does)."""
        try:
            k = M.grid_lines(p)[3]
        except Exception:  # noqa: BLE001 - values still being typed: the check names what is wrong
            return []
        if k <= 1.5 or p["cooling"] == "conjugate":
            return []
        return ["This board is large for its small packages: the cells beside them are " +
                (f"{k:g} times as large as they should be" if k < 99 else "as large as everywhere else") +
                ", and those packages come out too cool. Model the piece of board around them, or raise the largest cell "
                "size along the board."]

    @staticmethod
    def _sink_note(p):
        txt = ("A base with straight fins, centred over its component; between them a thermal interface pad (its "
               "resistance = thickness / conductivity).")
        s = M.fin_gap(p) if str(p.get("sink_on", "none")) not in ("none", "") else None
        if s is not None and s > 0:
            txt += f" Clear gap between two fins: {s:.3g} mm."
            if p["cooling"] == "natural" and p["orientation"] == "vertical" and not M.fins_along_y(p):
                txt += (" The board stands and these fins lie across the rising air like shelves: nothing between them "
                        "is counted as cooled by air. Let them run along y.")
        return txt

    @staticmethod
    def _comp_summary(p):
        tot = sum(float(c["P"]) for c in p["comps"])
        return f"{len(p['comps'])}, {tot:g} W in total"

    @staticmethod
    def _sink_summary(p):
        if p.get("sink_on", "none") in ("none", None, ""):
            return "none"
        return f"on {p['sink_on']}: {p['sink_L']:g} x {p['sink_W']:g} mm base, {int(p['fins'])} fins {p['fin_h']:g} mm"

    @staticmethod
    def _cool_summary(p):
        t = {"natural": "natural convection", "forced": f"forced, {p['U']:g} m/s", "fixed": f"h = {p['h_fixed']:g}",
             "conjugate": "conjugate (air solved)"}[p["cooling"]]
        return f"{t}, air {p['Ta']:g} °C" + (", radiation" if int(p["radiation"]) and p["cooling"] != "conjugate" else "")

    @staticmethod
    def _cool_visible(p, k):
        if k == "U":
            return p["cooling"] in ("forced",)
        if k == "h_fixed":
            return p["cooling"] == "fixed"
        if k == "edge_T":
            return int(p["edge_hold"]) == 1
        if k == "radiation":
            return p["cooling"] != "conjugate"
        return True

    @staticmethod
    def _cool_note(p):
        c = p["cooling"]
        rad = (" Radiation: faces that see each other (fins) exchange heat, the rest goes to a room at the air's "
               "temperature." if int(p["radiation"]) else "")
        if c == "natural":
            return ("Still, open air. Every face is cooled by published formulas for its size, its direction and its "
                    "own temperature; between fins the lowest of three formulas counts, because close fins get little "
                    "air. Under a heat sink that is wider than its package the air stands still." + rad)
        if c == "forced":
            return ("Air flows along x at the given speed and meets every part fresh: a part behind a hot one gets "
                    "warmer than shown here. Flat-plate formulas; between fins a channel formula with the air that does "
                    "not go round the heat sink." + rad)
        if c == "fixed":
            return ("Every face in the open air gets this film coefficient, the fins too: for close fins enter a lower "
                    "value than for a plate." + rad)
        return ("The air around the board is solved with the solids (natural convection) by OpenFOAM and by Elmer on "
                "the same grid. The air is closed in a box with walls at the air temperature, 0.3 board lengths around the "
                "board and 0.5 above it. Radiation is not included.")

    def solve(self, p, workdir, disabled, progress):
        return super().solve(dict(p, _workdir=workdir), workdir, disabled, progress)

    def notes(self, p, status, res):
        """What the agreement of the solvers does not cover (the numbers: tests/bench_electronics_ref.py)."""
        c, out = p["cooling"], []
        if c == "conjugate":
            return ["The air was solved as a laminar flow in a closed box with walls at the air temperature, without "
                    "radiation: a result for this box, not for an open room."]
        out.append("The solvers share the grid, the cooling " + ("you gave" if c == "fixed" else "formulas") +
                   " and the package data: their agreement does not check these.")
        if c == "natural":
            out.append("Cooling by still air is an estimate: against six measured heat sinks the film coefficient came "
                       "out 4 % too high to 43 % too low, so parts turn out too hot rather than too cool.")
            if M.fin_gap(p) and p["orientation"] == "vertical" and not M.fins_along_y(p) and p["sink_on"] != "none":
                out.append("The fins lie across the rising air: nothing between them counts as cooled by air. Let them "
                           "run along y (Heat Sink).")
        if c == "forced":
            out.append("Every part is cooled by fresh air: a part behind a hot one gets warmer than shown.")
        if any(k["model"] == "2R" and float(k["P"]) > 0 for k in p["comps"]):
            out.append("The two-resistor model gives a junction temperature to about 10 to 30 %.")
        out += self._coarse(p)
        if p["board_model"] != "layers":
            bad = [f"{100 * e:.0f} % under {n}" for n, e in M.one_body_error(p) if e > 0.05]
            if bad:
                out.append("The board as one body makes the board too hot by about " + ", ".join(bad) +
                           ": 'every layer meshed' is closer.")
        return out

    # ------------------------------------------------------------------ 3-D
    def camera(self):
        return None

    def geometry(self, p, opacity=1.0):
        sh = []
        # a model that cannot be built raises: the window says "Cannot draw the model: ..." and keeps the last picture
        # (review 2026-12-24: an empty list was returned - a blank view without a word)
        bx = M.boxes(p)
        colours = {"board": BOARD_C, "components": COMP_C, "sink": SINK_C}
        for b, role, name in bx:
            col = TIM_C if name == "interface pad" else colours.get(role, SINK_C)
            sh.append(solid(f"{role}:{name}", box(b.lo[0], b.hi[0], b.lo[1], b.hi[1], b.lo[2], b.hi[2]), col,
                            opacity=opacity))
        for c in p["comps"]:
            if c["model"] == "2R":                      # a compact model: drawn as its package outline
                (x0, x1), (y0, y1) = M._footprint(c)
                sh.append(solid(f"2R:{c['name']}", box(x0, x1, y0, y1, 0.0, float(c["H"])), "#4a4f57", opacity=opacity))
        return sh

    def _field_shapes(self, r, clim):
        f = r["_field"]
        cells = np.c_[np.full(len(f["hexes"]), 8), f["hexes"]].ravel()
        ug = pv.UnstructuredGrid(cells, np.full(len(f["hexes"]), pv.CellType.HEXAHEDRON, np.uint8), f["nodes"])
        ug.point_data["T"] = np.asarray(f["T"], float)
        return [field("temperature", ug.extract_surface(), "T", clim, "Temperature [°C]", cmap="turbo")]

    def views(self, p, out):
        vs = [View("Model", lambda k: self.geometry(p))]
        rr = [r for r in ok_results(out) if "_field" in r]
        if not rr:
            return vs
        lo = min(float(np.min(r["_field"]["T"])) for r in rr)
        hi = max(float(np.max(r["_field"]["T"])) for r in rr)
        clim = (lo, hi if hi > lo else lo + 1e-9)
        for r in rr:
            nm = r["name"]
            two = [c["name"] for c in p["comps"] if c["model"] == "2R"]
            vs.append(View(f"Temperature ({nm})", lambda k, r=r: self._field_shapes(r, clim),
                           caption=f"Temperature computed by {nm} on the model's grid (the same colour scale for every "
                                   f"solver). " + (f"Two-resistor packages ({', '.join(two)}) are compact models: "
                                                   f"their junction and case temperatures are in the table, the "
                                                   f"package itself is not meshed." if two else "")))
        return vs

    def graphs(self, p, out):
        rr = [r for r in ok_results(out) if "_field" in r]
        if not rr:
            return []
        comps = [c["name"] for c in p["comps"]]
        cols = ["#1f6fd1", "#e07b16", "#2e9d48", "#8a3fc4", "#c62828"]

        def plot_t(ax, _k):
            w = 0.8 / max(len(rr), 1)
            x = np.arange(len(comps))
            for j, r in enumerate(rr):
                tj = [r.get(f"c{i}_Tj") for i in range(len(comps))]
                ax.bar(x + j * w - 0.4 + w / 2, tj, w, color=cols[j % len(cols)], label=f"{r['name']}: junction")
                tb = [r.get(f"c{i}_Tb") for i in range(len(comps))]
                ax.plot(x + j * w - 0.4 + w / 2, tb, "v", color="black", ms=5,
                        label="board under it" if j == 0 else None)
                tc = [r.get(f"c{i}_Tc") for i in range(len(comps))]
                ax.plot(x + j * w - 0.4 + w / 2, tc, "^", color="#555", ms=5, label="case" if j == 0 else None)
            ax.axhline(float(p["Ta"]), color="#1f6fd1", ls=":", lw=1, label="air")
            ax.set_xticks(x)
            ax.set_xticklabels(comps)
            ax.set_ylabel("temperature [°C]")
            ax.set_title("Component temperatures by solver")

        def series_t():
            s = []
            for r in rr:
                for key, lab in (("Tj", "junction"), ("Tc", "case"), ("Tb", "board")):
                    s.append((f"{r['name']} {lab}", (np.arange(len(comps)),
                                                     [r.get(f"c{i}_{key}") for i in range(len(comps))]),
                              ("component #", "temperature [degC]")))
            return s
        roles = [("Q_board", "board"), ("Q_components", "components"), ("Q_sink", "heat sink"), ("Q_held", "held edges")]
        present = [(k, lab) for k, lab in roles if any(r.get(k) is not None for r in rr)]

        def plot_q(ax, _k):
            w = 0.8 / max(len(rr), 1)
            x = np.arange(len(present))
            for j, r in enumerate(rr):
                ax.bar(x + j * w - 0.4 + w / 2, [np.nan if r.get(k) is None else r.get(k) for k, _ in present], w, color=cols[j % len(cols)],
                       label=r["name"])
            ax.set_xticks(x)
            ax.set_xticklabels([lab for _, lab in present])
            ax.set_ylabel("heat flow [W]")
            ax.set_title("Where the heat goes (to the air, or into held edges)")

        def series_q():
            return [(r["name"], (np.arange(len(present)), [r.get(k) or 0.0 for k, _ in present]),
                     ("path #", "heat [W]")) for r in rr]
        return [Graph("Component temperatures", plot_t, series_t), Graph("Heat flow split", plot_q, series_q)]
