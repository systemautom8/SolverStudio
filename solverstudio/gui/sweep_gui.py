"""Design Study dialog (P2): sweep one parameter of the open study, or find the value that gives a target output.
Every value is a full run on every solver; each row carries its own verdict."""
from __future__ import annotations

import os

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QFormLayout, QComboBox, QLineEdit, QPushButton, QLabel, QTableWidget,
    QTableWidgetItem, QHeaderView, QPlainTextEdit, QRadioButton, QButtonGroup, QFileDialog, QMessageBox, QSplitter,
    QWidget, QSpinBox,
)

from impactstudio.gui.panels import dspin
from ..modules import sweep as sw
from .runguard import RunGuard, stop_button

VERDICT = {"verified": "VERIFIED", "disagree": "DISAGREE", "single": "single solver", "partial": "partly checked",
           "unconverged": "NOT CONVERGED", "flow": "flow not verified", None: "failed"}


def _values(text):
    out = []
    for tok in text.replace(";", ",").replace(" ", ",").split(","):
        if tok.strip():
            out.append(float(tok))
    return out


class DesignStudyDialog(QDialog):
    def __init__(self, ws):
        super().__init__(ws)
        self.ws = ws
        self.setWindowTitle(f"Design Study - {ws.study.name}")
        self.resize(1100, 760)
        self.rows, self.guard = [], None
        v = QVBoxLayout(self)
        f = QFormLayout()
        self.param = QComboBox()
        self.params = sw.parameters(ws.study, ws.geometry)
        for key, label, cur in self.params:
            self.param.addItem(f"{label}  (now {cur:g})", key)
        f.addRow("Parameter", self.param)
        self.mode_sweep = QRadioButton("Sweep: run each value")
        self.mode_find = QRadioButton("Find the value that gives a target output")
        self.mode_sweep.setChecked(True)
        grp = QButtonGroup(self)
        grp.addButton(self.mode_sweep)
        grp.addButton(self.mode_find)
        row = QHBoxLayout()
        row.addWidget(self.mode_sweep)
        row.addWidget(self.mode_find)
        f.addRow("Mode", row)
        self.lo, self.hi = dspin(0.0, -1e12, 1e12, 4), dspin(0.0, -1e12, 1e12, 4)
        self.steps = QSpinBox()
        self.steps.setRange(2, 50)
        self.steps.setValue(5)
        r2 = QHBoxLayout()
        for w_, t_ in ((self.lo, "from"), (self.hi, "to"), (self.steps, "values")):
            r2.addWidget(QLabel(t_))
            r2.addWidget(w_)
        f.addRow("Range", r2)
        self.list = QLineEdit()
        self.list.setPlaceholderText("or type the values (they replace the range): 1, 1.5, 2, 3")
        f.addRow("Values", self.list)
        self.output = QComboBox()               # (only names the study returns: a typed one failed after two solves)
        for o in self._outputs():
            self.output.addItem(o)
        self.target = dspin(0.0, -1e12, 1e12, 6)
        r3 = QHBoxLayout()
        r3.addWidget(self.output, 1)
        r3.addWidget(QLabel("target"))
        r3.addWidget(self.target)
        f.addRow("Output", r3)
        self.out_note = QLabel("")
        self.out_note.setWordWrap(True)
        self.out_note.setStyleSheet("color:#555;")
        f.addRow(self.out_note)
        self.output.currentIndexChanged.connect(self._vis)
        v.addLayout(f)
        self.param.currentIndexChanged.connect(self._range)
        self.mode_sweep.toggled.connect(self._vis)
        self._range()
        self._vis()
        b = QHBoxLayout()
        self.run_b = QPushButton("Run")
        self.run_b.clicked.connect(self.run)
        b.addWidget(self.run_b)
        stop_button(b, lambda: self.guard)
        self.csv_b = QPushButton("Save CSV...")
        self.csv_b.clicked.connect(self.save_csv)
        self.csv_b.setEnabled(False)
        b.addWidget(self.csv_b)
        b.addStretch(1)
        self.summary = QLabel("")
        self.summary.setWordWrap(True)
        v.addLayout(b)
        v.addWidget(self.summary)
        sp = QSplitter(Qt.Vertical)
        self.table = QTableWidget()
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        sp.addWidget(self.table)
        bottom = QSplitter(Qt.Horizontal)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure
        self.fig = Figure(figsize=(5, 3), tight_layout=True)
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.plot_out = QComboBox()
        self.plot_out.currentIndexChanged.connect(self.plot)
        left = QWidget()
        lv = QVBoxLayout(left)
        lv.setContentsMargins(0, 0, 0, 0)
        lv.addWidget(self.plot_out)
        lv.addWidget(self.canvas, 1)
        bottom.addWidget(left)
        self.log = QPlainTextEdit()
        self.log.setReadOnly(True)
        bottom.addWidget(self.log)
        sp.addWidget(bottom)
        v.addWidget(sp, 1)

    def refresh(self):
        """The parameter list as the study is now; False when the chosen parameter is no longer in it. (Found 2026-12-25:
        the keys are 'load:<number>' and the list was read once, so after a load was deleted the next one was swept under
        the deleted one's name.)"""
        if self.guard is not None and self.guard.running:
            return True
        now = sw.parameters(self.ws.study, self.ws.geometry)
        if now == self.params:
            return True
        was = self.params[self.param.currentIndex()][:2]
        self.params = now
        self.param.blockSignals(True)
        self.param.clear()
        for key, label, cur in now:
            self.param.addItem(f"{label}  (now {cur:g})", key)
        same = [i for i, p in enumerate(now) if p[:2] == was]
        self.param.setCurrentIndex(same[0] if same else 0)
        self.param.blockSignals(False)
        if not same:
            self._range()
        return bool(same)

    def _outputs(self):
        from ..modules.structural.model import key_outputs
        outs = []
        for r in (self.ws.results or [])[:1]:
            outs = list(key_outputs(getattr(self.ws, "_st_run", None) or self.ws.study, r))
        return outs or sw.output_names(self.ws.study)

    def _range(self, *_):
        key, _l, cur = self.params[self.param.currentIndex()]
        if cur:
            self.lo.setValue(round(cur * 0.5, 6))
            self.hi.setValue(round(cur * 1.5, 6))

    def _vis(self, *_):
        s = self.mode_sweep.isChecked()
        self.steps.setEnabled(s)
        self.list.setEnabled(s)
        self.output.setEnabled(not s)
        self.target.setEnabled(not s)
        names = [self.output.itemText(i) for i in range(self.output.count())]
        why = "the largest stress often sits at a clamped edge or a sharp corner and keeps growing with a finer mesh"
        if "von Mises" in self.output.currentText():
            self.out_note.setText(f"Take care: {why}. Look at the stress picture before you rely on the value found.")
        elif self.ws.study.type in ("static", "thermal_stress") and not any("von Mises" in n for n in names):
            self.out_note.setText(f"Stress is not offered as a target: {why}. Look at the stress picture of the design "
                                  "found.")
        else:
            self.out_note.setText("")
        self.out_note.setVisible(not s and bool(self.out_note.text()))

    def values(self):
        if self.list.text().strip():
            return _values(self.list.text())
        return list(np.linspace(self.lo.value(), self.hi.value(), self.steps.value()))

    def _controls(self):
        return (self.param, self.mode_sweep, self.mode_find, self.lo, self.hi, self.steps, self.list, self.output,
                self.target, self.run_b, self.csv_b)

    def _lock(self, running):
        """While it runs, the set-up of the run cannot be changed (review 2026-12-24: the controls stayed enabled and
        were read at the end - a summary and a CSV under another parameter's name)."""
        for w_ in self._controls():
            w_.setEnabled(not running)
        if not running:
            self._vis()
            self.csv_b.setEnabled(bool(self.rows))

    def run(self):
        if self.guard is not None and self.guard.running:
            return
        if self.ws.is_running():
            QMessageBox.information(self, "SolverStudio", "The study is running - wait for it to end (or stop it) "
                                                          "first.")
            return
        if not self.refresh():
            QMessageBox.information(self, "SolverStudio", "The study has changed and the parameter chosen here is no longer "
                                                          "in it. Choose the parameter and its values again.")
            return
        key = self.param.currentData()
        st, geo = self.ws.study, self.ws.geometry
        import copy
        st, geo = copy.deepcopy(st), copy.deepcopy(geo)
        issues, _names = self.ws.preflight()
        if issues:
            QMessageBox.warning(self, "SolverStudio", "Fix these in the study first:\n\n- " + "\n- ".join(issues))
            return
        why = sw.refusal(st)
        if why:
            QMessageBox.warning(self, "SolverStudio", why)
            return
        wd = os.path.join(self.ws.workdir, "design_study")
        disabled = tuple(getattr(self.ws, "disabled", ()) or ())
        find = self.mode_find.isChecked()
        try:
            vals = self.values()
        except ValueError:
            QMessageBox.warning(self, "SolverStudio", "The values must be numbers separated by commas.")
            return
        if not find and len(vals) < 1:
            # (review 2026-12-24: it returned without a word)
            QMessageBox.information(self, "SolverStudio", "Give the values to run: a range (from, to, number of "
                                                          "values) or a list such as 1, 1.5, 2.")
            return
        out_name, target = self.output.currentText(), self.target.value()
        label = self.param.currentText().split("  (now")[0]
        lo, hi = self.lo.value(), self.hi.value()
        # the run's own set-up, as the summary, the table, the chart and the CSV name it
        self._ran = {"key": key, "label": label, "output": out_name, "target": target}
        self.rows = []
        self.table.setRowCount(0)
        self.log.clear()
        self.summary.setText("Running...")
        g = self.guard = RunGuard(self, f"{self.ws.study.name}: design study", "sweep")
        self._lock(True)
        g.line.connect(self.log.appendPlainText)
        g.ended.connect(self._ended)

        def work(log):
            if find:
                x, rows, conv = sw.search(st, geo, key, lo, hi, out_name, target, wd, log=log, disabled=disabled)
                return {"rows": rows, "found": x, "converged": conv}
            return {"rows": sw.sweep(st, geo, key, vals, wd, log=log, disabled=disabled, label=label)}
        g.start(work)

    def _ended(self, payload, status, msg):
        try:
            self._lock(False)
        except RuntimeError:                         # the dialog is being deleted (its study was closed)
            return
        if payload is None:
            self.summary.setText(f"The design study {status}: {msg.splitlines()[0] if msg else ''}")
            return
        ran = self._ran
        self.rows = payload["rows"]
        self.fill()
        n_ok = sum(r["verdict"] == "verified" for r in self.rows)
        txt = f"{len(self.rows)} runs: {n_ok} VERIFIED"
        bad = [r for r in self.rows if r["verdict"] != "verified"]
        if bad:
            txt += (f"; {len(bad)} not verified (" + ", ".join(f"{r['value']:g}: {VERDICT.get(r['verdict'], r['verdict'])}"
                                                            for r in bad) + ") - do not use those rows")
        if "found" in payload:
            txt = (f"{'Found' if payload['converged'] else 'NOT converged - last value'} "
                   f"{ran['label']} = {payload['found']:.6g} for {ran['output']} = {ran['target']:g}. " + txt)
        self.summary.setText(txt)
        self.csv_b.setEnabled(bool(self.rows))

    def _run_label(self):
        """The swept parameter's name as the last run had it (the combo may show another one now)."""
        ran = getattr(self, "_ran", None)
        return ran["label"] if ran else self.param.currentText().split("  (")[0]

    def fill(self):
        outs = sorted({k for r in self.rows for k in r["outputs"]})
        solvers = sorted({s for r in self.rows for o in r["outputs"].values() for s in o})
        cols = [self._run_label(), "verdict"] + [f"{o}\n{s}" for o in outs for s in solvers]
        self.table.setColumnCount(len(cols))
        self.table.setHorizontalHeaderLabels(cols)
        self.table.setRowCount(len(self.rows))
        for i, r in enumerate(self.rows):
            cells = [f"{r['value']:.6g}", VERDICT.get(r["verdict"], str(r["verdict"])) if not r["error"] else
                     "failed: " + r["error"]]
            cells += [("" if r["outputs"].get(o, {}).get(s) is None else f"{r['outputs'][o][s]:.6g}")
                      for o in outs for s in solvers]
            for j, c in enumerate(cells):
                it = QTableWidgetItem(c)
                if j == 1:
                    it.setForeground(Qt.darkGreen if r["verdict"] == "verified" else Qt.red)
                self.table.setItem(i, j, it)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.plot_out.blockSignals(True)
        self.plot_out.clear()
        self.plot_out.addItems(outs)
        self.plot_out.blockSignals(False)
        self.plot()

    def plot(self, *_):
        self.fig.clear()
        ax = self.fig.add_subplot(111)
        o = self.plot_out.currentText()
        rows = sorted([r for r in self.rows if not r["error"]], key=lambda r: r["value"])
        solvers = sorted({s for r in rows for s in (r["outputs"].get(o) or {})})
        for s in solvers:
            xs = [r["value"] for r in rows if s in (r["outputs"].get(o) or {})]
            ys = [r["outputs"][o][s] for r in rows if s in (r["outputs"].get(o) or {})]
            ax.plot(xs, ys, "o-", label=s)
        bad = [r for r in rows if r["verdict"] != "verified"]
        for r in bad:
            ax.axvline(r["value"], color="red", alpha=0.3)
        ax.set_xlabel(self._run_label())
        ax.set_ylabel(o)
        if solvers:
            ax.legend(fontsize=8)
        ax.grid(alpha=0.3)
        self.canvas.draw_idle()

    def save_csv(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save the design study", os.path.join(
            self.ws.workdir, "design_study.csv"), "CSV (*.csv)")
        if not path:
            return None
        ran = getattr(self, "_ran", None)
        try:
            sw.write_csv(self.rows, ran["key"] if ran else self.param.currentData(), path)
        except OSError as e:
            # e.g. the file is open in Excel (review 2026-12-24: the error reached the crash dialog)
            QMessageBox.warning(self, "Save the design study", f"The file could not be written (is it open in another "
                                                               f"program, such as Excel?):\n{e}")
            return None
        return path

    # ------------------------------------------------------------------ closing while it runs
    def _may_close(self):
        """Closing the dialog while the design study runs: stop it first, or keep the dialog (review 2026-12-24:
        the dialog was deleted and its solvers ran on, unseen by Stop All and Exit)."""
        g = self.guard
        if g is None or not g.running:
            return True
        if QMessageBox.question(self, "SolverStudio", "The design study is still running. Stop it and close?",
                                QMessageBox.Yes | QMessageBox.No, QMessageBox.No) != QMessageBox.Yes:
            return False
        g.stop("Stopped: the design study was closed")
        return True

    def reject(self):
        if self._may_close():
            super().reject()

    def closeEvent(self, e):
        if self._may_close():
            super().closeEvent(e)
        else:
            e.ignore()
