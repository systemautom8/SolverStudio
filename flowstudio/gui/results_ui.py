"""Results PropertyManager: cut plots, surface plots, flow trajectories, probe, goals."""
from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QPushButton, QComboBox, QCheckBox, QGroupBox, QFormLayout,
    QSlider, QSpinBox, QTableWidget, QTableWidgetItem, QHeaderView, QButtonGroup, QRadioButton, QDialog,
    QFileDialog, QDoubleSpinBox, QAbstractItemView,
)

from .. import results as R
from .icons import icon
from .panels import Header, note

AXES = {"X": 0, "Y": 1, "Z": 2}


class ResultsPanel(QWidget):
    closed = Signal()

    def __init__(self, main, res: R.Results, plan: dict | None):
        super().__init__()
        self.main, self.res, self.plan = main, res, plan or {}
        outer = QVBoxLayout(self)
        outer.setContentsMargins(2, 2, 2, 2)
        h = Header("Results", "results", show_ok=True)
        h.ok.connect(self.closed.emit)
        h.cancel.connect(self.closed.emit)
        outer.addWidget(h)
        self.settle_lab = QLabel(res.unsettled)
        self.settle_lab.setWordWrap(True)
        self.settle_lab.setStyleSheet("color:white;background:#c62828;padding:6px;border-radius:4px;font-weight:bold;")
        self.settle_lab.setVisible(bool(res.unsettled))
        outer.addWidget(self.settle_lab)
        self.cross_lab = QLabel("")
        self.cross_lab.setWordWrap(True)
        self.cross_lab.setVisible(False)
        outer.addWidget(self.cross_lab)
        outer.addWidget(note(f"{res.n_cells:,} cells, {res.iterations} iterations. "
                             f"Fluid: {res.study.fluid_obj().name}."))

        g = QGroupBox("Display")
        gl = QVBoxLayout(g)
        self.mode = QButtonGroup(self)
        row = QHBoxLayout()
        for i, (key, lab, ic) in enumerate((("cut", "Cut Plot", "cut"), ("surface", "Surface Plot", "surfplot"),
                                            ("traj", "Flow Trajectories", "flow"))):
            rb = QRadioButton(lab)
            rb.setIcon(icon(ic))
            rb.setProperty("key", key)
            rb.setChecked(i == 0)
            self.mode.addButton(rb)
            row.addWidget(rb)
        gl.addLayout(row)
        form = QFormLayout()
        self.field = QComboBox()
        for k in res.available():
            lab, unit = res.label(k)
            self.field.addItem(f"{lab} [{unit}]" if unit else lab, k)
        form.addRow("Parameter", self.field)
        self.axis = QComboBox()
        self.axis.addItems(["X", "Y", "Z"])
        form.addRow("Section plane normal", self.axis)
        self.offset = QSlider(Qt.Horizontal)
        self.offset.setRange(0, 1000)
        self.offset.setValue(500)
        self.off_lab = QLabel()
        form.addRow("Plane position", self.offset)
        form.addRow("", self.off_lab)
        self.ntraj = QSpinBox()
        self.ntraj.setRange(4, 2000)
        self.ntraj.setValue(80)
        form.addRow("Number of trajectories", self.ntraj)
        self.edges = QCheckBox("Show mesh")
        form.addRow(self.edges)
        self.auto = QCheckBox("Automatic colour range")
        self.auto.setChecked(True)
        self.vmin = QDoubleSpinBox()
        self.vmax = QDoubleSpinBox()
        for s in (self.vmin, self.vmax):
            s.setRange(-1e12, 1e12)
            s.setDecimals(5)
            s.setEnabled(False)
        form.addRow(self.auto)
        mm = QHBoxLayout()
        mm.addWidget(self.vmin)
        mm.addWidget(QLabel("to"))
        mm.addWidget(self.vmax)
        w = QWidget()
        w.setLayout(mm)
        form.addRow("Range", w)
        gl.addLayout(form)
        outer.addWidget(g)

        gg = QGroupBox("Goals")
        gv = QVBoxLayout(gg)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(["Goal", "Value", "Unit"])
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QAbstractItemView.NoEditTriggers)
        gv.addWidget(self.table)
        outer.addWidget(gg, 1)

        p = QGroupBox("Probe")
        pv_ = QVBoxLayout(p)
        self.probe_btn = QPushButton(icon("probe"), "Probe: click a point on a cut plot")
        self.probe_btn.setCheckable(True)
        self.probe_lab = QLabel("")
        self.probe_lab.setWordWrap(True)
        pv_.addWidget(self.probe_btn)
        pv_.addWidget(self.probe_lab)
        outer.addWidget(p)

        row = QHBoxLayout()
        b1 = QPushButton(icon("goals"), "Convergence")
        b1.clicked.connect(self.show_convergence)
        b2 = QPushButton(icon("save"), "Save image")
        b2.clicked.connect(self.save_image)
        b3 = QPushButton(icon("report"), "Report")
        b3.clicked.connect(main.make_report)
        for b in (b1, b2, b3):
            row.addWidget(b)
        outer.addLayout(row)

        self._fill_goals()
        for sig in (self.field.currentIndexChanged, self.axis.currentIndexChanged, self.edges.toggled,
                    self.ntraj.valueChanged, self.auto.toggled, self.vmin.valueChanged, self.vmax.valueChanged):
            sig.connect(self.redraw)
        self.offset.valueChanged.connect(self.redraw)
        self.mode.buttonClicked.connect(self.redraw)
        self.auto.toggled.connect(lambda on: (self.vmin.setEnabled(not on), self.vmax.setEnabled(not on)))
        self.probe_btn.toggled.connect(self._probe_mode)
        main.viewer.sig.point_clicked.connect(self._probe)
        # sensible first view: velocity on the mid plane across the main flow direction
        if "U" in res.available():
            self.field.setCurrentIndex(self.field.findData("U"))
        self.axis.setCurrentIndex(self._default_axis())
        self.redraw(reset=True)

    def set_cross(self, cross):
        status, rows, worst, msg = cross
        col = {"verified": "#1e7d32", "disagree": "#c62828", "unconverged": "#c62828", "running": "#546e7a", "unsupported": "#b26a00",
               "failed": "#b26a00", "stopped": "#b26a00"}.get(status, "#b26a00")
        head = {"verified": f"VERIFIED: OpenFOAM and SU2 agree within {worst * 100:.2g} % (tolerance 5 %).",
                "disagree": f"UNVERIFIED: OpenFOAM and SU2 differ by {worst * 100:.3g} % (tolerance 5 %). "
                            "Do not use these numbers until the cause is found.",
                "unconverged": "NOT CONFIRMED: " + msg + ". The two results are close, but at least one was still "
                               "changing. Raise the iterations (Run settings) and run again.",
                "running": "Cross-check running: " + msg,
                "unsupported": "NOT CROSS-CHECKED: " + msg + " (OpenFOAM only).",
                "stopped": "NOT CROSS-CHECKED: the SU2 cross-check was stopped (OpenFOAM only).",
                "failed": "NOT CROSS-CHECKED: " + msg}.get(status, "NOT CROSS-CHECKED: " + msg)
        tbl = "".join(f"<tr><td>{k}</td><td align=right>{'-' if a is None else f'{a:.5g}'}</td>"
                      f"<td align=right>{'-' if b is None else f'{b:.5g}'}</td>"
                      f"<td align=right>{'' if sp is None else f'{sp * 100:.2g} %'}</td></tr>" for k, a, b, sp in rows)
        html = f"<b>{head}</b>" + (f"<table cellspacing=4><tr><th></th><th>OpenFOAM</th><th>SU2</th><th>diff</th></tr>"
                                   f"{tbl}</table>" if rows else "")
        self.cross_lab.setText(html)
        self.cross_lab.setStyleSheet(f"color:white;background:{col};padding:6px;border-radius:4px;")
        self.cross_lab.setVisible(True)

    # ------------------------------------------------------------------
    def _default_axis(self):
        st = self.res.study
        lo, hi = np.array(self.res.mesh.bounds).reshape(3, 2).T
        if st.type == "external":
            d = int(np.argmax(np.abs(st.external.direction)))
            return [i for i in range(3) if i != d][0]
        return int(np.argmin(hi - lo)) if (hi - lo).min() > 0 else 0

    def key(self):
        return self.mode.checkedButton().property("key")

    def plane(self):
        ax = AXES[self.axis.currentText()]
        lo, hi = np.array(self.res.mesh.bounds).reshape(3, 2).T
        pos = lo[ax] + (hi[ax] - lo[ax]) * self.offset.value() / 1000.0
        pt = (lo + hi) / 2
        pt[ax] = pos
        n = np.zeros(3)
        n[ax] = 1
        self.off_lab.setText(f"{self.axis.currentText()} = {pos:.4g} mm")
        return pt, n

    def _clim(self, key, vals):
        if not self.auto.isChecked() and self.vmax.value() > self.vmin.value():
            return (self.vmin.value(), self.vmax.value())
        lo, hi = self.res.range(key)
        if vals is not None and len(vals) and self.key() == "cut":
            lo, hi = float(np.nanmin(vals)), float(np.nanmax(vals))
        if hi <= lo:
            hi = lo + 1e-12
        for s, v in ((self.vmin, lo), (self.vmax, hi)):
            s.blockSignals(True)
            s.setValue(v)
            s.blockSignals(False)
        return (lo, hi)

    def ghost(self):
        import pyvista as pv
        walls = [m for n, m in self.res.patches.items() if n in ("walls", "body")]
        if not walls:
            return None
        g = walls[0].extract_surface()
        for m in walls[1:]:
            g = g.merge(m.extract_surface())
        return g

    def redraw(self, *_, reset=False):
        v = self.main.viewer
        key = self.field.currentData()
        lab, unit = self.res.label(key)
        mode = self.key()
        self.axis.setEnabled(mode == "cut")
        self.offset.setEnabled(mode == "cut")
        self.ntraj.setEnabled(mode == "traj")
        cam = v.begin_flow()
        g = self.ghost()
        if mode == "cut":
            pt, n = self.plane()
            s = self.res.section(pt, n)
            if g is not None:
                v.add_ghost(g)
            if s.n_cells:
                vals = self.res.values(key, s)
                v.add_field(s, vals, self._clim(key, vals), lab, unit, "cut", show_edges=self.edges.isChecked())
        elif mode == "surface":
            first = True
            for name, m in self.res.patches.items():
                if self.res.study.type == "external" and name in ("farfield", "inlet", "outlet"):
                    continue
                vals = self.res.values(key, m)
                if vals is None:
                    continue
                v.add_field(m, vals, self._clim(key, None), lab, unit, f"surf_{name}",
                            show_edges=self.edges.isChecked(), bar=first)
                first = False
        else:
            if g is not None:
                v.add_ghost(g, 0.25)
            sl = self.res.streamlines(self.res.seeds(self.ntraj.value(), self.plan))
            if sl is not None:
                U = np.asarray(sl.point_data["U"])
                if key in ("U", "Ux", "Uy", "Uz"):
                    comp = R.FIELDS[key][3]
                    vals = np.linalg.norm(U, axis=1) if comp == "mag" else U[:, comp]
                    flab, funit = lab, unit
                else:
                    vals, flab, funit = np.linalg.norm(U, axis=1), "Velocity", "m/s"
                    key = "U"
                v.add_field(sl, vals, self._clim(key, None), flab, funit, "traj", tubes=True, point=True)
        v.end_flow(cam, reset=reset)

    def _fill_goals(self):
        rows = self.res.goal_table(self.plan)
        self.table.setRowCount(len(rows))
        for r, (name, val, unit) in enumerate(rows):
            self.table.setItem(r, 0, QTableWidgetItem(name))
            it = QTableWidgetItem(f"{val:.5g}")
            it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
            self.table.setItem(r, 1, it)
            self.table.setItem(r, 2, QTableWidgetItem(unit))
        self.table.resizeRowsToContents()

    def _probe_mode(self, on):
        self.main.viewer.probe_mode = on

    def _probe(self, xyz):
        if not self.probe_btn.isChecked():
            return
        U = self.res.probe("U", xyz)
        p = self.res.probe("p", xyz)
        if U is None:
            self.probe_lab.setText("Point is outside the fluid.")
            return
        self.probe_lab.setText(f"At ({xyz[0]:.3f}, {xyz[1]:.3f}, {xyz[2]:.3f}) mm:<br>"
                               f"velocity {np.linalg.norm(U):.5g} m/s  ({U[0]:.4g}, {U[1]:.4g}, {U[2]:.4g})<br>"
                               f"pressure {float(p):.5g} Pa")

    def save_image(self):
        p, _ = QFileDialog.getSaveFileName(self, "Save image", "flow.png", "PNG (*.png)")
        if p:
            self.main.viewer.screenshot(p)

    def show_convergence(self):
        ConvergenceDialog(self, self.res).exec()

    def cleanup(self):
        try:
            self.main.viewer.sig.point_clicked.disconnect(self._probe)
        except (RuntimeError, TypeError):
            pass
        self.main.viewer.probe_mode = False


class ConvergenceDialog(QDialog):
    def __init__(self, parent, res: R.Results):
        super().__init__(parent)
        self.setWindowTitle("Convergence")
        self.resize(900, 520)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
        from matplotlib.figure import Figure
        fig = Figure(figsize=(9, 5), tight_layout=True)
        ax = fig.add_subplot(121)
        for k, v in res.residuals.items():
            if k != "Time":
                ax.semilogy(res.residuals["Time"], v, label=k)
        ax.set_xlabel("Iteration")
        ax.set_title("Residuals")
        ax.grid(True, which="both", alpha=0.3)
        if ax.lines:
            ax.legend()
        else:
            ax.text(0.5, 0.5, "Explicit density-based solver: no residuals.\nConvergence is judged by the goals.",
                    ha="center", va="center", transform=ax.transAxes, fontsize=9)
        ax2 = fig.add_subplot(122)
        for name, label in goal_series(res):
            it, vals = label
            ax2.plot(it, vals, label=name)
        ax2.set_xlabel("Iteration")
        ax2.set_title("Goals (normalised to final value)")
        ax2.grid(True, alpha=0.3)
        if ax2.lines:
            ax2.legend(fontsize=8)
        lay = QVBoxLayout(self)
        c = FigureCanvasQTAgg(fig)
        lay.addWidget(NavigationToolbar2QT(c, self))
        lay.addWidget(c)


def goal_series(res: R.Results):
    """[(label, (iterations, value / final))] for pressures, flow rates and the wall force."""
    import glob
    import os
    out = []
    labels = {f"bc{i}": b.name for i, b in enumerate(res.study.boundaries)}
    for d in sorted(glob.glob(os.path.join(res.workdir, "postProcessing", "*"))):
        name = os.path.basename(d)
        if name.startswith("forces"):
            # the wall force X over the iterations: v2412 writes force.dat (Time, total(3), pressure(3), viscous(3)) and
            # moment.dat side by side - read force.dat by name, its total; OpenFOAM 13's file has pressure(3) then
            # viscous(3), summed (found 2026-12-13: the sorted last file, moment.dat, was plotted, with the pressure
            # part counted twice)
            esi = sorted(glob.glob(os.path.join(d, "*", "force.dat")))
            if esi:
                rows = [r for r in R._last_numbers(esi[-1]) if len(r) >= 10]
                a = np.array([[r[0], r[1]] for r in rows])
            else:
                rows = res._dat(name)
                a = np.array([[r[0], r[1] + r[4]] for r in rows if len(r) >= 7])
        else:
            rows = res._dat(name)
            if not rows or name == "residuals":
                continue
            a = np.array([r[:2] for r in rows if len(r) >= 2])
        if len(a) < 2:
            continue
        final = a[-1, 1] if abs(a[-1, 1]) > 1e-30 else 1.0
        if name.startswith("avg_") and abs(a[-1, 1]) < 1e-12:
            continue      # an outlet held at 0 Pa
        tag = {"avg": "pressure", "flow": "flow rate", "forces": "force X"}[name.split("_")[0]]
        who = labels.get(name.split("_", 1)[1], name.split("_", 1)[1])
        out.append((f"{who} {tag}", (a[:, 0], a[:, 1] / final)))
    return out
