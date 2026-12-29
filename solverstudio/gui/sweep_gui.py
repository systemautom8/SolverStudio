"""Design Study dialog (P2): sweep one parameter of the open study, or find the value that gives a target output.
Every value is a full run on every solver; each row carries its own verdict."""
from __future__ import annotations

import os

import numpy as np
from PySide6.QtCore import Qt, Signal
from PySide6.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QFormLayout, QComboBox, QLineEdit, QPushButton, QLabel, QTableWidget,
    QTableWidgetItem, QHeaderView, QPlainTextEdit, QRadioButton, QButtonGroup, QFileDialog, QMessageBox, QSplitter,
    QWidget, QSpinBox,
)

from impactstudio.gui.panels import dspin
from ..modules import sweep as sw
from .runguard import RunGuard, stop_button

VERDICT = sw.WORDS
GREEN, AMBER, RED = "#1e7d32", "#b26a00", "#c62828"            # (the colours of the verdict in Results)


def _values(text):
    out = []
    for tok in text.replace(";", ",").replace(" ", ",").split(","):
        if tok.strip():
            out.append(float(tok))
    return out


class DesignStudyDialog(QDialog):
    row_in = Signal(int, object)                 # (run number, row): a value was solved (from the run's thread)

    def __init__(self, ws):
        super().__init__(ws)
        self.ws = ws
        self.setWindowTitle(f"Design Study - {ws.study.name}")
        self.resize(1100, 760)
        self.rows, self.guard, self.found = [], None, None
        self._run_no = 0
        self.row_in.connect(self._row)
        v = QVBoxLayout(self)
        about = QLabel("Every value is a run of its own, with this study's mesh settings and solvers, and has its own "
                       "verdict. VERIFIED says that the solvers agree on that mesh, not that the elements are small "
                       "enough: sweep the element size, or run the Mesh Convergence Check, to see that.")
        about.setWordWrap(True)
        about.setStyleSheet("color:#555;")
        v.addWidget(about)
        f = QFormLayout()
        self.param = QComboBox()
        self.params = self._parameters()
        self._list_params()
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
        self.lo, self.hi = dspin(0.0, -1e12, 1e12, 6), dspin(0.0, -1e12, 1e12, 6)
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
        self.summary.setTextFormat(Qt.PlainText)
        self.summary.setTextInteractionFlags(Qt.TextSelectableByMouse)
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

    def _parameters(self):
        ws = self.ws
        return sw.parameters(ws.study, ws.geometry, None if ws.tess is None else ws.tess.bodies)

    def _list_params(self):
        for key, label, cur in self.params:
            now = f"{cur:g}" if cur or key != "mesh_size" else f"automatic, {self.ws.auto_mesh_size():.3g}"
            self.param.addItem(f"{label}  (now {now})", key)

    def refresh(self):
        """The parameter list as the study is now; False when the chosen parameter is no longer in it. (Found 2026-12-25:
        the keys are 'load:<number>' and the list was read once, so after a load was deleted the next one was swept under
        the deleted one's name.)"""
        if self.guard is not None and self.guard.running:
            return True
        now = self._parameters()
        if now == self.params:
            return True
        was = self.params[self.param.currentIndex()][:2]
        self.params = now
        self.param.blockSignals(True)
        self.param.clear()
        self._list_params()
        same = [i for i, p in enumerate(now) if p[:2] == was]
        self.param.setCurrentIndex(same[0] if same else 0)
        self.param.blockSignals(False)
        if not same:
            self._range()
        return bool(same)

    def _outputs(self):
        from ..modules.structural.model import key_outputs
        outs = sw.output_names(self.ws.study)
        for r in (self.ws.results or [])[:1]:           # (more names a run has shown: temperatures at an instant, ...)
            outs += [k for k in key_outputs(getattr(self.ws, "_st_run", None) or self.ws.study, r) if k not in outs]
        return outs

    def _range(self, *_):
        """Half to one and a half times the present value, pulled in to values that can be. (Until 2026-12-25 a
        parameter that is 0 now, the automatic element size for one, kept the numbers of the one shown before: 50 to 150
        after a force of 100 N.)"""
        key, _l, cur = self.params[self.param.currentIndex()]
        if key == "mesh_size" and not cur:
            cur = self.ws.auto_mesh_size()
        ends = sorted((0.5 * cur, 1.5 * cur))
        for i in (0, 1):
            for _ in range(8):
                if not cur or not sw.bad_value(self.ws.study, self.ws.geometry, key, ends[i]):
                    break
                ends[i] = 0.5 * (ends[i] + cur)
        self.lo.setValue(float(f"{ends[0]:.4g}"))
        self.hi.setValue(float(f"{ends[1]:.4g}"))

    def _vis(self, *_):
        s = self.mode_sweep.isChecked()
        self.steps.setEnabled(s)
        self.list.setEnabled(s)
        self.output.setEnabled(not s)
        self.target.setEnabled(not s)
        names = [self.output.itemText(i) for i in range(self.output.count())]
        o, note = self.output.currentText(), ""
        if o == sw.STRESS_FAR:
            note = ("A strip beside the fixtures is left out, because the computed stress has no fixed value there. "
                    "The result says how wide it is. Judge the support itself separately.")
        elif "von Mises" in o:
            note = ("Take care: the largest stress often sits at the edge of a fixture or in a sharp inner corner. "
                    "There it grows with every finer mesh, and the value found depends on the mesh too. The result "
                    "says when that is so.")
        elif self.ws.study.type == "static" and self.ws.study.ortho and not any("strength" in n for n in names):
            note = ("Stress is not offered for a composite: it fails by other rules than a metal. Enter its strengths "
                    "(Composite), and its strength ratio can be a target.")
        self.out_note.setText(note)
        self.out_note.setVisible(not s and bool(note))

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
        why = sw.refusal(st, key)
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
        # values that cannot be are named before anything is run (until 2026-12-25 they were solved)
        if find:
            why = sw.search_problem(st, geo, key, lo, hi, out_name, target)
        elif len(set(vals)) < len(vals):
            why = "Give different values: the same one twice is the same run twice."
        else:
            why = next((w for w in (sw.bad_value(st, geo, key, x) for x in vals) if w), "")
        if why:
            self.say(f"Not started: {why}", RED)
            return
        # the run's own set-up, as the summary, the table, the chart and the CSV name it
        self._ran = {"key": key, "label": label, "output": out_name if find else "", "target": target}
        self.rows, self.found = [], None
        self._run_no += 1
        self.fill()
        self.log.clear()
        self.say("Running...")
        g = self.guard = RunGuard(self, f"{self.ws.study.name}: design study", "sweep")
        self._lock(True)
        g.line.connect(self.log.appendPlainText)
        g.ended.connect(self._ended)

        no = self._run_no

        def on_row(row):
            try:
                self.row_in.emit(no, row)
            except RuntimeError:                     # the dialog was closed meanwhile
                pass

        def work(log):
            if find:
                return sw.find(st, geo, key, lo, hi, out_name, target, wd, log=log, disabled=disabled, label=label,
                               on_row=on_row)
            return {"rows": sw.sweep(st, geo, key, vals, wd, log=log, disabled=disabled, label=label, on_row=on_row)}
        g.start(work)

    def say(self, text, colour="", more=()):
        """What came out, above the table, and below it what to know about it."""
        self.summary.setText("\n".join([text] + [f"•  {t}" for t in more]))
        self.summary.setStyleSheet(f"color:white;background:{colour};padding:8px;border-radius:4px;" if colour else "")

    def _row(self, no, row):
        """A value was solved: it is in the table at once, and stays there when a later one fails or the study is
        stopped (until 2026-12-25 every finished run was lost then)."""
        if no == self._run_no and self.guard is not None and self.guard.running:
            self.rows.append(row)
            self.fill()

    def _ended(self, payload, status, msg):
        try:
            self._lock(False)
        except RuntimeError:                         # the dialog is being deleted (its study was closed)
            return
        if payload is None:
            n = len(self.rows)
            kept = f" {n} finished run{'s are' if n != 1 else ' is'} in the table." if n else ""
            why = (msg.splitlines() or [""])[0].rstrip(".")
            self.say(f"{why}.{kept}" if status == "stopped" and why else f"The design study {status}: {why}.{kept}",
                     AMBER if status == "stopped" else RED)
            return
        ran = self._ran
        self.rows = payload["rows"]
        self.found = payload if "status" in payload else None
        self.fill()
        self.csv_b.setEnabled(bool(self.rows))
        n_ok = sum(r["verdict"] == "verified" for r in self.rows)
        bad = [r for r in self.rows if r["verdict"] != "verified"]
        txt = f"{len(self.rows)} run{'s' if len(self.rows) != 1 else ''}: {n_ok} VERIFIED"
        if bad:
            txt += f"; {len(bad)} not verified (" + ", ".join(f"{r['value']:.6g}: {VERDICT.get(r['verdict'])}"
                                                            for r in bad) + ") - do not use those rows"
        txt += "."
        if self.found:
            col = {"unverified": RED, "failed": RED, "no result": RED}.get(self.found["status"], AMBER)
            self.say(self.found["text"], GREEN if self.found["sure"] else col, self.found["warnings"] + [txt])
            return
        more = []
        if sw.unchanged(self.rows) and ran["key"] != "mesh_size":
            more.append(f"None of the results changes with {ran['label']}: it does not matter in this study.")
        notes = [r for r in self.rows if r["stress_note"]]
        if notes:                                    # (the highest of them: the others say the same with less)
            top = max(notes, key=lambda r: max((sw.mean_output(r, o) for o in r["outputs"] if "Mises" in o), default=0))
            more.append(f"At {top['value']:.6g}: {top['stress_note']}")
        self.say(txt, RED if n_ok == 0 else AMBER if bad or len(more) > len(notes[:1]) else GREEN, more)

    def _run_label(self):
        """The swept parameter's name as the last run had it (the combo may show another one now)."""
        ran = getattr(self, "_ran", None)
        return ran["label"] if ran else self.param.currentText().split("  (")[0]

    def fill(self):
        have = {k for r in self.rows for k in r["outputs"]}
        order = sw.output_names(self.ws.study)
        outs = [k for k in order if k in have] + sorted(have - set(order))
        solvers = sorted({s for r in self.rows for o in r["outputs"].values() for s in o})
        cols = [self._run_label(), "verdict", "remarks"] + [f"{o}\nmean of the solvers" for o in outs] + [
            f"{o}\n{s}" for o in outs for s in solvers]
        self.table.setColumnCount(len(cols))
        self.table.setHorizontalHeaderLabels(cols)
        self.table.setRowCount(len(self.rows))
        for i, r in enumerate(self.rows):
            know = r["remarks"] + ([r["stress_note"]] if r["stress_note"] else [])
            apart = f" ({r['worst'] * 100:.2g} %)" if r["verdict"] in ("verified", "disagree") else ""
            cells = [f"{r['value']:.6g}", VERDICT.get(r["verdict"], str(r["verdict"])) + apart if not r["error"] else
                     "failed: " + r["error"], " ".join(t.split(". ")[0].rstrip(".") + "." for t in know)]
            means = [sw.mean_output(r, o) for o in outs]
            cells += ["" if np.isnan(x) else f"{x:.6g}" for x in means]
            cells += [("" if r["outputs"].get(o, {}).get(s) is None else f"{r['outputs'][o][s]:.6g}")
                      for o in outs for s in solvers]
            for j, c in enumerate(cells):
                it = QTableWidgetItem(c)
                if j == 1:
                    it.setForeground(Qt.darkGreen if r["verdict"] == "verified" else Qt.red)
                    if r["verdict"] in ("verified", "disagree"):
                        it.setToolTip("In brackets: the largest difference between the solvers")
                if j == 2 and know:
                    it.setToolTip("\n".join(know))
                self.table.setItem(i, j, it)
        self.table.horizontalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.horizontalHeader().setSectionResizeMode(2, QHeaderView.Interactive)
        self.table.setColumnWidth(2, 260 if any(r["remarks"] or r["stress_note"] for r in self.rows) else 70)
        shown = self.plot_out.currentText() or (getattr(self, "_ran", None) or {}).get("output", "")
        self.plot_out.blockSignals(True)
        self.plot_out.clear()
        self.plot_out.addItems(outs)
        self.plot_out.setCurrentIndex(max(self.plot_out.findText(shown), 0))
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
        for i, r in enumerate(bad):
            ax.axvline(r["value"], color="red", alpha=0.3, label="not verified" if i == 0 else None)
        ran = getattr(self, "_ran", None)
        if rows and ran and ran["output"] == o:             # a search: the target, and the value found
            ax.axhline(ran["target"], color="#555", ls="--", lw=1, label="target")
            if self.found and self.found["row"]:
                ax.plot([self.found["value"]], [sw.mean_output(self.found["row"], o)], "k*", ms=12, label="found")
        ax.set_xlabel(self._run_label())
        ax.set_ylabel(o)
        if rows:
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
            sw.write_csv(self.rows, ran["key"] if ran else self.param.currentData(), path, label=self._run_label(),
                         found=self.found)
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
