"""Parametric studies - magnetics, combustion, optics, rotor dynamics, batteries, mechanisms, optimisation, antennas,
radiation shielding, free-surface flow - in the same window as the structural studies: a toolbar, a feature tree whose
items open their properties, a 3-D CAD view of the model built from its dimensions (live while they are edited),
results in 3-D and as graphs, and the Section View. Each domain is described by a spec (param_domains.py); this module
is the window around it."""
from __future__ import annotations

import csv
import functools
import os

import numpy as np
from PySide6.QtCore import Qt, QSize, QObject, Signal, QTimer
from PySide6.QtGui import QAction, QFont
from PySide6.QtWidgets import (
    QMainWindow, QToolBar, QTreeWidget, QTreeWidgetItem, QSplitter, QStackedWidget, QWidget, QVBoxLayout,
    QHBoxLayout, QLabel, QComboBox, QSpinBox, QPushButton, QTableWidget, QTableWidgetItem, QAbstractItemView,
    QHeaderView, QMessageBox, QMenu, QSlider, QCheckBox, QFileDialog, QDialog, QToolButton, QSizePolicy, QGridLayout,
)

from impactstudio.gui.icons import icon
from impactstudio.gui.panels import Panel, dspin
from impactstudio.gui.viewer import Viewer
from . import crash
from .runguard import RunGuard

BASE = os.path.join(os.path.expanduser("~"), "Documents", "SolverStudio Projects")
STATUS_COLOUR = {"verified": "#1e7d32", "same_package": "#b26a00", "disagree": "#c62828", "single": "#b26a00",
                 "partial": "#b26a00", "unfinished": "#b26a00",
                 "error": "#c62828", "standard": "#37474f"}
STATUS_TEXT = {"verified": "VERIFIED: independent solvers agree.",
               "same_package": "CONSISTENT: two models of the same package agree (not fully independent).",
               "disagree": "UNVERIFIED: the solvers disagree - do not use this result.",
               "single": "NOT CROSS-CHECKED: only one solver gave a result.",
               "partial": "PARTLY CROSS-CHECKED: the solvers agree where both gave a value; some results came from "
                          "one solver only (see the table).",
               "unfinished": "NOT FINISHED: the run ended before the answer was there.",
               "error": "The run failed.",
               "stopped": "The run was stopped.",
               "standard": "STANDARD'S MODEL: a formula from a standard, not a simulation."}


def _legend(fig, ax):
    """One legend for a graph, including the curves of a second y-axis (twinx) if it has one."""
    hs, ls = [], []
    for a in fig.axes:
        h, lab = a.get_legend_handles_labels()
        hs += h
        ls += lab
    if hs:
        ax.legend(hs, ls, fontsize=8)



def _safe(path):
    """A file name the user's file dialog accepts (the view names hold '/' and ':')."""
    d, b = os.path.split(path)
    return os.path.join(d, "".join(c if c.isalnum() or c in " -_.()" else "_" for c in b))

class _Bridge(QObject):
    done = Signal(object)
    line = Signal(str)


# ======================================================================= property panels
def _cell(v):
    """A result value as shown: - when missing or undefined, "never" for an infinite time (e.g. no corrosion)."""
    if v is None or v != v:
        return "-"
    if v in (float("inf"), float("-inf")):
        return "never" if v > 0 else "-"
    return f"{v:.6g}"


def about_table(spec, rows):
    """The line under the table of results: what the Reference column is, and whether the fineness can be checked."""
    ref = f"Reference: {spec.reference}. " if any(r[4] is not None for r in rows) else ""
    return ref + spec.fineness


def caveats(out):
    """What stands under the verdict: failed solvers, solvers shown for reference only, and the study's own notes."""
    res = out.get("res", [])
    return ([f"{r['name']}: {r['error']}" for r in res if "error" in r] +
            [f"{r['name']}: {r['_advisory']}" for r in res if "_advisory" in r and "error" not in r] +
            [str(n) for n in out.get("notes", [])])


def _writes(title):
    """For the functions that save a file: say where it went, and say in words when it cannot be written - it is open in
    another program (a CSV in Excel), or the folder takes no files. (Until 2026-12-25 that error ended in the crash
    report, and a saved file was not mentioned at all.)"""
    def wrap(save):
        @functools.wraps(save)
        def guarded(self, path=None):
            try:
                path = save(self, path)
            except OSError as e:
                QMessageBox.warning(self, title, "The file could not be written (is it open in another program, such "
                                                 f"as Excel?):\n{e}")
                return None
            if path:
                self.ws.statusBar().showMessage(f"Saved {path}")
            return path
        return guarded
    return wrap


class ParamPanel(Panel):
    """The properties of one feature-tree item, with a live preview of the model while they are edited."""

    def __init__(self, ws, group):
        super().__init__(group.label, group.icon, ws)
        self.ws, self.g = ws, group
        self.w = {}
        # a custom widget (e.g. the optics lens table) may ask for a preview while it is being built: these exist
        # first, and _preview waits until the panel is complete
        self._built, self.custom, self._note, self._form, self.msg = False, None, None, None, None
        if group.params:
            f = self.group(group.box or group.label)
            for k in group.params:
                m = ws.spec.meta[k]
                if m.choices:
                    w = QComboBox()
                    for c in m.choices:
                        w.addItem(m.choice_label(c), c)
                    w.setCurrentIndex(max(w.findData(ws.p[k]), 0))
                    w.currentIndexChanged.connect(self._preview)
                elif m.integer:
                    w = QSpinBox()
                    w.setRange(int(m.lo), int(m.hi))
                    w.setValue(int(ws.p[k]))
                    if m.unit:
                        w.setSuffix(" " + m.unit)
                    w.setKeyboardTracking(False)
                    w.valueChanged.connect(self._preview)
                else:
                    w = dspin(float(ws.p[k]), m.lo, m.hi, m.dec, m.unit, m.step)
                    w.valueChanged.connect(self._preview)
                if m.tip:
                    w.setToolTip(m.tip)
                f.addRow(m.label, w)
                self.w[k] = w
        self.custom = group.widget(ws, self) if group.widget else None
        if self.custom is not None:
            self.body.addWidget(self.custom)
        if group.note:
            n = QLabel(group.note(ws.p) if callable(group.note) else group.note)
            n.setWordWrap(True)
            n.setStyleSheet("color:#555;")
            self.body.addWidget(n)
            self._note = n
        self.msg = QLabel("")
        self.msg.setWordWrap(True)
        self.msg.setStyleSheet("color:#c62828;")
        self.body.addWidget(self.msg)
        self._form = f if group.params else None
        self._draw_timer = QTimer(self)                 # several values changed at once: one drawing, not one each
        self._draw_timer.setSingleShot(True)
        self._draw_timer.setInterval(30)
        self._draw_timer.timeout.connect(self._draw_preview)
        self._built = True
        self._show_applicable()

    def _show_applicable(self):
        """Show only the values that apply to the current choices (e.g. no block length for a cylinder), each under
        the label that fits them (Group.label_for)."""
        if (self.g.visible is None and self.g.label_for is None) or self._form is None:
            return
        try:
            p = self._trial()
        except ValueError:
            return
        for k, w in self.w.items():
            on = bool(self.g.visible(p, k)) if self.g.visible is not None else True
            w.setVisible(on)
            lab = self._form.labelForField(w)
            if lab is not None:
                lab.setVisible(on)
                if self.g.label_for is not None:
                    lab.setText(self.g.label_for(p, k) or self.ws.spec.meta[k].label)

    def values(self):
        v = {}
        for k, w in self.w.items():
            v[k] = w.currentData() if isinstance(w, QComboBox) else w.value()
        if self.custom is not None:
            v.update(self.custom.values())
        return v

    def _trial(self):
        p = dict(self.ws.p)
        p.update(self.values())
        return p

    def _preview(self, *_):
        if not self._built:
            return
        self._show_applicable()
        try:
            p = self._trial()
        except ValueError as e:
            self.msg.setText(str(e))
            return
        if self._note is not None and callable(self.g.note):      # e.g. the antenna type changed: its own note
            self._note.setText(self.g.note(p))
        issues = self.ws.spec.validate(p)
        self.msg.setText("<br>".join(issues))
        if issues:
            self._draw_timer.stop()
        else:
            self._draw_timer.start()

    def _draw_preview(self):
        if self.ws.panel is not self:                   # closed meanwhile: the window shows the study's own values
            return
        try:
            p = self._trial()
        except ValueError:
            return
        if not self.ws.spec.validate(p):
            self.ws.redraw(p=p)

    def apply(self):
        p = self._trial()
        issues = self.ws.spec.validate(p)
        if issues:
            raise ValueError("\n".join(issues))
        self.ws.p = p
        return True


class SolversPanel(Panel):
    """Which solvers run (at least one); each is listed with what it is."""

    def __init__(self, ws):
        super().__init__("Solvers", "settings", ws)
        self.ws = ws
        f = self.group("Solvers that run this study")
        self.boxes = {}
        for name, what in ws.spec.solver_list():
            c = QCheckBox(name)
            c.setChecked(name not in ws.disabled)
            c.setToolTip(what)
            f.addRow(c)
            lab = QLabel(what)
            lab.setWordWrap(True)
            lab.setStyleSheet("color:#555;")
            f.addRow(lab)
            self.boxes[name] = c
        n = QLabel("Results are VERIFIED only when two independent solvers run and agree, or one solver matches an "
                   "exact answer.")
        n.setWordWrap(True)
        self.body.addWidget(n)

    def apply(self):
        off = {n for n, c in self.boxes.items() if not c.isChecked()}
        if len(off) == len(self.boxes):
            raise ValueError("Keep at least one solver.")
        self.ws.disabled = off
        return True


# ======================================================================= results panel
class ResultsPanel(Panel):
    """Verdict, the values of every solver, 3-D result plots (with a time / phase slider where they change) and
    graphs."""

    def __init__(self, ws):
        super().__init__("Results", "results", ws)
        self.ws = ws
        out = ws.out
        self.ban = QLabel("")
        self.ban.setWordWrap(True)
        st = out.get("status", "error")
        errs = caveats(out)
        self.ban.setText(f"<b>{out.get('headline') or STATUS_TEXT.get(st, st)}</b>" +
                         ("<br>" + "<br>".join(errs) if errs else ""))
        self.ban.setStyleSheet(f"color:white;background:{STATUS_COLOUR.get(st, '#546e7a')};padding:6px;"
                               "border-radius:4px;")
        self.body.addWidget(self.ban)
        from . import evidence
        self.evidence = evidence.add(self.body, ws.spec.key, ws.out_p)
        names = out.get("short") or out.get("names", [])
        rows = out.get("rows", [])
        has_ref = any(r[4] is not None for r in rows)            # no reference values: no Reference column
        self.tbl = QTableWidget(len(rows), len(names) + 2 + has_ref)
        self.tbl.setHorizontalHeaderLabels(["Result"] + names + ["Diff. / tol."] + (["Reference"] if has_ref else []))
        self.tbl.horizontalHeaderItem(len(names) + 1).setToolTip("Spread between the solvers / the tolerance allowed")
        if has_ref:
            self.tbl.horizontalHeaderItem(len(names) + 2).setToolTip(ws.spec.reference.capitalize())
        for j, full in enumerate(out.get("names", [])):                 # the full solver names on hover
            hi = self.tbl.horizontalHeaderItem(j + 1)
            if hi is not None:
                hi.setToolTip(full)
        self.tbl.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.tbl.verticalHeader().setVisible(False)
        for i, (lab, vals, sp, tol, ex) in enumerate(rows):
            it0 = QTableWidgetItem(lab)
            it0.setToolTip(lab)
            self.tbl.setItem(i, 0, it0)
            for j, v in enumerate(vals):
                it = QTableWidgetItem(_cell(v))
                it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.tbl.setItem(i, j + 1, it)
            self.tbl.setItem(i, len(names) + 1, QTableWidgetItem(
                "" if sp is None else (f"{sp:.2g} / {tol:g}" if tol else f"{sp:.2g} (info)")))
            if has_ref:
                self.tbl.setItem(i, len(names) + 2, QTableWidgetItem("-" if ex is None else f"{ex:.6g}"))
        self.tbl.setWordWrap(True)
        self.tbl.resizeColumnsToContents()
        self.tbl.setColumnWidth(0, max(min(self.tbl.columnWidth(0), 190), 120))
        self.tbl.horizontalHeader().setSectionResizeMode(0, QHeaderView.Interactive)
        self.tbl.horizontalHeader().setStretchLastSection(True)
        self.tbl.resizeRowsToContents()
        self.tbl.setMinimumHeight(min(60 + 30 * len(rows), 240))
        self.body.addWidget(self.tbl)
        self.about = QLabel(about_table(ws.spec, rows))
        self.about.setWordWrap(True)
        self.about.setStyleSheet("color:#555;")
        self.body.addWidget(self.about)
        # ---- 3-D plots
        self.views = ws.spec.views(ws.out_p, out)
        f = self.group("3-D plot")
        self.view = QComboBox()
        self.view.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.view.setMinimumContentsLength(16)
        for v in self.views:
            self.view.addItem(v.label)
        f.addRow("Show", self.view)
        self.caption = QLabel("")
        self.caption.setWordWrap(True)
        self.caption.setStyleSheet("color:#1d2733;background:#eef3f8;padding:6px;border-radius:4px;")
        self.caption.setVisible(False)
        f.addRow(self.caption)
        self.frame = QSlider(Qt.Horizontal)
        self.play = QToolButton()
        self.play.setIcon(icon("run"))
        from impactstudio.gui.media import play_button
        play_button(self.play)
        row = QHBoxLayout()
        row.addWidget(self.play)
        row.addWidget(self.frame, 1)
        self.frame_w = QWidget()
        self.frame_w.setLayout(row)
        f.addRow(self.frame_w)
        self.frame_lab = QLabel("")
        self.frame_lab.setWordWrap(True)
        f.addRow(self.frame_lab)
        self.timer = QTimer(self)
        self.timer.setInterval(60)
        self.timer.timeout.connect(self._tick)
        self.play.toggled.connect(lambda on: self.timer.start() if on else self.timer.stop())
        # ---- graphs
        self.graphs = ws.spec.graphs(ws.out_p, out)
        g = self.group("Graph")
        self.graph = QComboBox()
        self.graph.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
        self.graph.setMinimumContentsLength(16)
        for gr in self.graphs:
            self.graph.addItem(gr.label)
        g.addRow(self.graph)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.figure import Figure
        self.fig = Figure(figsize=(4.2, 3.0), tight_layout=True)
        self.canvas = FigureCanvasQTAgg(self.fig)
        self.canvas.setMinimumHeight(260)
        self.canvas.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Expanding)
        g.addRow(self.canvas)
        big = QPushButton(icon("graph"), "  Open the graph in a window")
        big.clicked.connect(self.open_graph)
        g.addRow(big)
        if not self.graphs:
            self.graph.parentWidget().setVisible(False)
        # ---- export (two in a row: five in a row made the panel 537 px wide in a column of 398, and the end of every
        # line of the verdict and its warnings was out of sight; found 2026-12-25)
        w = QWidget()
        grid = QGridLayout(w)
        grid.setContentsMargins(0, 0, 0, 0)
        for i, (text, ic, slot) in enumerate((
                ("Save Image...", "save", self.save_image), ("Video...", "run", self.export_video),
                ("3-D (glTF)...", "body", self.export_gltf), ("Values (CSV)...", "graph", self.export_csv),
                ("Report...", "report", self.export_report))):
            b = QPushButton(icon(ic), "  " + text)
            b.clicked.connect(lambda _=False, s=slot: s())
            grid.addWidget(b, i // 2, i % 2)
        self.body.addWidget(w)
        self.view.currentIndexChanged.connect(self._view_changed)
        self.frame.valueChanged.connect(lambda _v: self.redraw())
        self.graph.currentIndexChanged.connect(lambda _i: self.draw_graph())
        self._view_changed(reset=True)
        self.draw_graph()

    def apply(self):                     # the panel's OK closes the results
        return True

    def current_view(self):
        return self.views[self.view.currentIndex()] if self.views else None

    def _view_changed(self, *_, reset=False):
        v = self.current_view()
        n = v.frames if v is not None else 0
        cap = getattr(v, "caption", "") if v is not None else ""
        self.caption.setText(cap)
        self.caption.setVisible(bool(cap))
        last = getattr(self, "_last_view", None)
        if getattr(v, "fit", False) or getattr(last, "fit", False):
            reset = True                 # very different sizes (a 10 cm map vs a 2 m slab): fit the camera again
        self._last_view = v
        self.frame_w.setVisible(n > 1)
        self.frame_lab.setVisible(n > 1)
        self.frame.blockSignals(True)
        self.frame.setRange(0, max(n - 1, 0))
        self.frame.setValue(v.start if v is not None and v.start is not None else max(n - 1, 0))
        self.frame.blockSignals(False)
        if n <= 1:
            self.play.setChecked(False)
        self.redraw(reset=reset)

    def export_video(self, path=None):
        """The frames of the view shown, as an .mp4 / .gif (path given = no dialog: tests)."""
        from impactstudio.gui.media import export_video_dialog
        v = self.current_view()
        n = v.frames if v is not None else 0
        self.play.setChecked(False)
        was = self.frame.value()

        def show(k):
            self.frame.setValue(k)
            self.redraw()

        def restore():
            self.frame.setValue(was)
        base = os.path.join(self.ws.workdir or os.path.expanduser("~"), f"{self.ws.study.name}_{self.view.currentText()}")
        return export_video_dialog(self, self.ws.viewer, n, show, restore, _safe(base) + ".mp4", path=path,
                                   quiet=getattr(self.ws, "_quiet", False) or path is not None)

    def _tick(self):
        n = self.frame.maximum() + 1
        if n > 1:
            self.frame.setValue((self.frame.value() + 1) % n)

    def redraw(self, reset=False):
        v = self.current_view()
        if v is None:
            return
        k = self.frame.value()
        shapes = v.shapes(k)
        self.ws.viewer.show_shapes(shapes, reset=reset, camera=self.ws.spec.camera() if reset else None)
        if v.labels is not None:
            pts, texts = v.labels(k)
            if len(pts):
                self.ws.viewer.add_point_labels(np.asarray(pts, float), texts, name="probes_values", font_size=12,
                                                point_color="black", point_size=7, shape_opacity=0.8,
                                                always_visible=True, reset_camera=False, render=True)
        self.frame_lab.setText(v.frame_text(k) if v.frame_text else "")
        if self.graphs and self.graphs[self.graph.currentIndex()].follows_frame:
            self.draw_graph()

    def draw_graph(self, fig=None):
        if not self.graphs:
            return
        fig = fig or self.fig
        fig.clear()
        ax = fig.add_subplot(111)
        gr = self.graphs[self.graph.currentIndex()]
        gr.plot(ax, self.frame.value() if gr.follows_frame else None)
        ax.grid(True, alpha=0.3)
        _legend(fig, ax)
        if fig is self.fig:
            self.canvas.draw_idle()

    def open_graph(self):
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
        from matplotlib.figure import Figure
        d = QDialog(self)
        d.setWindowTitle(self.graph.currentText())
        d.resize(900, 600)
        fig = Figure(tight_layout=True)
        c = FigureCanvasQTAgg(fig)
        lay = QVBoxLayout(d)
        lay.addWidget(NavigationToolbar2QT(c, d))
        lay.addWidget(c)
        self.draw_graph(fig)
        c.draw()
        d.show()
        return d

    def export_gltf(self, path=None):
        """The 3-D view as shown -> .gltf (`path` given = no dialog, tests)."""
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, "Export 3-D model", os.path.join(self.ws.workdir, "view.gltf"),
                                                  "glTF (*.gltf *.glb)")
        if path:
            path = self.ws.viewer.export_3d(path)
        return path

    def save_image(self, path=None):
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, "Save image", os.path.join(self.ws.workdir, "view.png"),
                                                  "PNG (*.png)")
        if path:
            self.ws.viewer.screenshot(path)
        return path

    @_writes("Export values")
    def export_csv(self, path=None):
        """The results table and every graph's curves, in one CSV."""
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, "Export values", os.path.join(self.ws.workdir, "results.csv"),
                                                  "CSV (*.csv)")
        if not path:
            return None
        out = self.ws.out
        with open(path, "w", newline="", encoding="utf-8-sig") as fh:      # (with its mark: Excel shows ° and ² then)
            w = csv.writer(fh)
            w.writerow([self.ws.spec.title])
            # the verdict and its caveats travel with the numbers (2026-12-25: the file held the table alone, so the
            # numbers of solvers that disagreed looked like any others)
            st = out.get("status", "error")
            w.writerow(["Verdict", out.get("headline") or STATUS_TEXT.get(st, st)])
            for text in caveats(out) + [about_table(self.ws.spec, out.get("rows", []))]:
                w.writerow(["Note", text])
            w.writerow(["Result"] + out.get("names", []) + ["Difference", "Tolerance", "Reference"])
            for lab, vals, sp, tol, ex in out.get("rows", []):
                w.writerow([lab] + ["" if v is None else f"{v:.8g}" for v in vals] +
                           ["" if sp is None else f"{sp:.4g}", "" if not tol else f"{tol:g}",
                            "" if ex is None else f"{ex:.8g}"])
            for gr in self.graphs:
                for name, (x, y), (xl, yl) in gr.series():
                    w.writerow([])
                    w.writerow([f"{gr.label}: {name}"])
                    w.writerow([xl, yl])
                    for a, b in zip(np.asarray(x).ravel(), np.asarray(y).ravel()):
                        w.writerow([f"{float(a):.8g}", f"{float(b):.8g}"])
        return path

    @_writes("Export report")
    def export_report(self, path=None):
        """One-page HTML report: the model's parameters, verdict, values, evidence, 3-D view and graphs."""
        import html
        from . import evidence
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, "Export report", os.path.join(self.ws.workdir, "report.html"),
                                                  "HTML (*.html)")
        if not path:
            return None
        open(path, "a", encoding="utf-8").close()           # (one that cannot be written ends here, before any picture)
        d = os.path.dirname(os.path.abspath(path))
        stem = os.path.splitext(os.path.basename(path))[0]
        img3d = os.path.join(d, stem + "_3d.png")
        self.ws.viewer.screenshot(img3d)
        imgs = []
        from matplotlib.figure import Figure
        for i, gr in enumerate(self.graphs):
            fig = Figure(figsize=(7, 4), tight_layout=True)
            ax = fig.add_subplot(111)
            gr.plot(ax, self.frame.value() if gr.follows_frame else None)
            ax.grid(True, alpha=0.3)
            _legend(fig, ax)
            p = os.path.join(d, f"{stem}_graph{i + 1}.png")
            fig.savefig(p, dpi=110)
            imgs.append((gr.label, p))
        out, spec, ws = self.ws.out, self.ws.spec, self.ws

        def applies(k):
            """(shown, label): only the values that apply to the run's choices, under the label the panel gives."""
            for g in spec.groups:
                if k in g.params:
                    on = g.visible is None or bool(g.visible(ws.out_p, k))
                    lab = (g.label_for(ws.out_p, k) if g.label_for is not None else None) or spec.meta[k].label
                    return on, lab
            return True, spec.meta[k].label
        par = "".join(f"<tr><td>{html.escape(lab)}</td><td>{html.escape(spec.meta[k].show(ws.out_p[k]))}</td></tr>"
                      for k in spec.meta if k in ws.out_p for on, lab in [applies(k)] if on)
        if hasattr(spec, "report_extra"):            # inputs that are not simple values (e.g. the lens table)
            par += "".join(f"<tr><td>{html.escape(a)}</td><td>{html.escape(b)}</td></tr>"
                           for a, b in spec.report_extra(ws.out_p))
        # the Difference cell as the panel shows it: "x (info)" for a row without a tolerance (review 2026-12-24: blank)
        rows = "".join("<tr><td>" + html.escape(lab) + "</td>" + "".join(
            f"<td align=right>{_cell(v)}</td>" for v in vals) +
            f"<td>{'' if sp is None else f'{sp:.2g} / {tol:g}' if tol else f'{sp:.2g} (info)'}</td>"
            f"<td align=right>{'-' if ex is None else f'{ex:.6g}'}</td></tr>" for lab, vals, sp, tol, ex in out.get("rows", []))
        st = out.get("status", "error")
        # the same caveats as the results banner: solver errors, reference-only solvers, notes (found 2026-12-13:
        # the report printed the headline alone)
        errs = caveats(out)
        if out.get("detail"):
            errs.append(str(out["detail"]))
        cav = "".join(f"<br>{html.escape(str(e_))}" for e_ in errs)
        doc = (f"<html><head><meta charset='utf-8'><title>{html.escape(ws.study.name)}</title><style>"
               "body{font-family:Segoe UI,Arial;margin:24px;color:#1d232b}table{border-collapse:collapse}"
               "td,th{border:1px solid #cfd6de;padding:4px 8px}th{background:#eef1f5}</style></head><body>"
               f"<h1>{html.escape(ws.study.name)}</h1><p>{html.escape(spec.title)}</p>"
               f"<p style='color:white;background:{STATUS_COLOUR.get(st, '#546e7a')};padding:8px'>"
               f"<b>{html.escape(out.get('headline') or STATUS_TEXT.get(st, st))}</b>{cav}</p>"
               f"<h2>Model</h2><table>{par}</table>"
               f"<h2>Results</h2><table><tr><th>Result</th>" +
               "".join(f"<th>{html.escape(n)}</th>" for n in out.get("names", [])) +
               f"<th>Difference / tol.</th><th>Reference</th></tr>{rows}</table>"
               f"<p>{html.escape(about_table(spec, out.get('rows', [])))}</p>" +
               evidence.report_section(spec.key, ws.out_p) +
               f"<h2>3-D view: {html.escape(self.view.currentText())}</h2><img src='{os.path.basename(img3d)}' width=900>" +
               "".join(f"<h2>{html.escape(lab)}</h2><img src='{os.path.basename(p)}' width=700>" for lab, p in imgs) +
               "</body></html>")
        open(path, "w", encoding="utf-8").write(doc)
        return path

    def cleanup(self):
        self.timer.stop()


# ======================================================================= the window
class ParamWorkspace(QMainWindow):
    """One parametric study (one tab of the SolverStudio window)."""
    title_changed = Signal(str)

    def __init__(self, spec, workdir=None, name=None):
        super().__init__()
        from types import SimpleNamespace
        self.spec = spec
        self.p = spec.defaults()
        self.study = SimpleNamespace(name=name or spec.study_name)
        self.workdir = workdir or os.path.join(BASE, "".join(c if c.isalnum() or c in "-_" else "_"
                                                             for c in self.study.name))
        self.disabled = set()
        self.out = None                 # the last run's outcome (dict) and the parameters it ran with
        self.out_p = None
        self.outcome = None             # (status, detail) for Run All
        self.panel = None
        self.results_panel = None
        self._job = None
        self._quiet = False
        self.bridge = _Bridge()
        self.bridge.done.connect(self._run_done)
        self.bridge.line.connect(lambda s: self.statusBar().showMessage(s))
        self.viewer = Viewer(self)
        self.tree = QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.setIconSize(QSize(20, 20))
        self.tree.itemDoubleClicked.connect(self._edit_item)
        self.tree.setContextMenuPolicy(Qt.CustomContextMenu)
        self.tree.customContextMenuRequested.connect(self._tree_menu)
        self.left = QStackedWidget()
        self.left.addWidget(self.tree)
        self.left.setMinimumWidth(340)
        sp = QSplitter()
        sp.addWidget(self.left)
        sp.addWidget(self.viewer.make_pane())
        sp.setSizes([400, 1100])
        self.setCentralWidget(sp)
        self._toolbar()
        self._tree()
        self.statusBar().showMessage(spec.ready_text())
        self.redraw(reset=True)

    # ------------------------------------------------------------------ ui
    def _toolbar(self):
        tb = QToolBar()
        tb.setIconSize(QSize(32, 32))
        tb.setToolButtonStyle(Qt.ToolButtonTextUnderIcon)
        tb.setMovable(False)
        self.addToolBar(tb)

        def act(text, ic, slot, tip=None):
            a = QAction(icon(ic), text, self)
            a.triggered.connect(slot)
            if tip:
                a.setToolTip(tip)
            tb.addAction(a)
            return a
        for g in self.spec.groups:
            if g.toolbar:
                act(g.label, g.icon, lambda _=False, gg=g: self.edit_group(gg), g.tip)
        act("Solvers", "settings", lambda: self.show_panel(SolversPanel(self)), "Which solvers run this study")
        tb.addSeparator()
        self.a_run = act("Run", "run", self.run, "Run every solver and compare the answers")
        self.a_stop = act("Stop", "stop", self.stop_run, "Stop the run: ends the solver processes this study started "
                                                         "(nothing else)")
        self.a_stop.setEnabled(False)
        act("Results", "results", self.show_results)
        tb.addSeparator()
        tb.addAction(self.viewer.section_action(self))

    def _tree(self):
        t = self.tree
        t.clear()
        root = QTreeWidgetItem(t, [f"{self.study.name} ({self.spec.short})"])
        root.setIcon(0, icon(self.spec.icon))
        f = QFont()
        f.setBold(True)
        root.setFont(0, f)
        root.setData(0, Qt.UserRole, ("root", None))
        for g in self.spec.groups:
            it = QTreeWidgetItem(root, [f"{g.label}: {g.summary(self.p)}"])
            it.setIcon(0, icon(g.icon))
            it.setData(0, Qt.UserRole, ("group", g.key))
            it.setToolTip(0, "Double-click (or right-click > Edit) to change")
        avail = [n for n, _ in self.spec.solver_list() if n not in self.disabled]
        it = QTreeWidgetItem(root, [f"Solvers: {', '.join(avail) or 'none'}"])
        it.setIcon(0, icon("settings"))
        it.setData(0, Qt.UserRole, ("solvers", None))
        st = self.out.get("status") if self.out else None
        txt = {"verified": " - VERIFIED", "disagree": " - UNVERIFIED (solvers disagree)",
               "single": " - one solver (not cross-checked)", "same_package": " - consistent (same package)",
               "partial": " - partly cross-checked", "unfinished": " - NOT FINISHED",
               "error": " - run failed", "standard": " - the standard's model"}.get(st, "") if self.out else (
                   " (running...)" if self._job else {"stopped": " - stopped", "error": " - run failed"}.get(
                       (self.outcome or ("",))[0], " (not run)"))
        it = QTreeWidgetItem(root, ["Results" + txt])
        it.setIcon(0, icon("results"))
        it.setData(0, Qt.UserRole, ("results", None))
        t.expandAll()

    def _edit_item(self, item, _c=0):
        d = item.data(0, Qt.UserRole)
        if not d:
            return
        k, key = d
        if k == "group":
            self.edit_group(self.spec.group(key))
        elif k == "solvers":
            self.show_panel(SolversPanel(self))
        elif k == "results":
            self.show_results()

    def _tree_menu(self, pos):
        item = self.tree.itemAt(pos)
        m = self.tree_menu_for(item) if item is not None else None
        if m is not None and not m.isEmpty():
            m.exec(self.tree.viewport().mapToGlobal(pos))

    def tree_menu_for(self, item):
        """The right-click menu of a tree item (None if it has none)."""
        d = item.data(0, Qt.UserRole)
        if not d:
            return None
        k, key = d
        m = QMenu(self)
        if k == "group":
            g = self.spec.group(key)
            m.addAction(icon(g.icon), "Edit...", lambda: self.edit_group(g))
            if g.params:
                m.addAction("Reset to defaults", lambda: self.reset_group(g))
        elif k == "solvers":
            m.addAction(icon("settings"), "Edit...", lambda: self.show_panel(SolversPanel(self)))
        elif k == "results":
            m.addAction(icon("results"), "Show results", self.show_results)
            if self.out is not None:
                m.addAction("Clear results", self.clear_results)
        elif k == "root":
            m.addAction(icon("run"), "Run", self.run)
            m.addAction("Rename...", self.rename)
            m.addAction("Reset every value to its default", self.reset_all)
        return m

    def edit_group(self, g):
        self.show_panel(ParamPanel(self, g))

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

    def reset_group(self, g):
        if self._job is not None:            # never change the values under a run
            return
        d = self.spec.defaults()
        for k in g.params:
            self.p[k] = d[k]
        if g.reset:
            g.reset(self.p, d)
        self._changed()

    def reset_all(self):
        if self._job is not None:
            return
        self.p = self.spec.defaults()
        self._changed()

    def show_panel(self, p):
        if self._job is not None:
            if not self._quiet:
                QMessageBox.information(self, "SolverStudio", "The study is running - stop the run (or wait for it "
                                                              "to finish) before changing it.")
            p.deleteLater()
            return
        self.close_results()
        self.close_panel()
        self.panel = p
        self.left.addWidget(p)
        self.left.setCurrentWidget(p)
        p.done.connect(self._panel_done)

    def close_panel(self):
        if self.panel is not None:
            self.left.removeWidget(self.panel)
            self.panel.deleteLater()
            self.panel = None
        self.left.setCurrentWidget(self.tree)

    def _panel_done(self, ok):
        self.close_panel()
        if ok:
            self._changed()
        else:
            self.redraw()

    def _changed(self):
        """A value changed: the old results no longer belong to the model."""
        self.clear_results(redraw=False)
        self._tree()
        self.redraw()

    def clear_results(self, redraw=True):
        if self._job is not None:            # the run's result is on its way: keep the state as it is
            return
        self.close_results()
        self.out = self.out_p = None
        self.outcome = None
        self._tree()
        if redraw:
            self.redraw()

    # ------------------------------------------------------------------ 3-D
    def redraw(self, reset=False, p=None):
        if self.results_panel is not None and p is None:
            return
        try:
            shapes = self.spec.geometry(p or self.p)
        except Exception as e:  # noqa: BLE001 - a value the geometry cannot be built from: keep the last picture
            self.statusBar().showMessage(f"Cannot draw the model: {e}")
            return
        self.viewer.show_shapes(shapes, reset=reset, camera=self.spec.camera() if reset else None)

    # ------------------------------------------------------------------ run
    def issues(self):
        return list(self.spec.validate(self.p)) + list(self.spec.missing(self.disabled))

    def run(self):
        if self._job is not None:
            return
        from ..core import wsl
        if wsl.probing():                   # an "is it installed" check is still being asked in the background
            # (the first seconds after the program starts): the window does not wait for it - Run goes on by itself
            if not getattr(self, "_run_waits", False):
                self._run_waits = True
                self._cancel_wait = False
                self.statusBar().showMessage("Checking which solvers are installed ...")

                def again():
                    self._run_waits = False
                    if getattr(self, "_cancel_wait", False):      # stopped while it waited: it does not start
                        self._cancel_wait = False
                        return
                    self.run()
                QTimer.singleShot(200, self, again)
            return
        if self.panel is not None and not isinstance(self.panel, ResultsPanel):
            # values typed into an open panel are what the user means to run: apply them first (found 2026-12-13:
            # Run closed the panel and ran the previous values)
            try:
                if self.panel.apply() is not False:
                    self.close_panel()
                    self._changed()
            except ValueError as e:
                if not self._quiet:
                    QMessageBox.warning(self, "Check input", str(e))
                    return
                self.close_panel()                  # Run All: the stored values run, the panel's are dropped
        iss = self.issues()
        if iss:
            if not self._quiet:
                QMessageBox.warning(self, "SolverStudio", "Fix these before running:\n\n- " + "\n- ".join(iss))
            else:
                # Run All waits for this study's end: say why it did not run (found 2026-12-13: an issue that
                # appeared on the delayed retry returned silently and Run All waited for good)
                self.bridge.done.emit({"status": "error", "error": "Not run: " + "; ".join(iss), "_p": dict(self.p)})
            return
        self.close_panel()
        self.close_results()
        self.out = self.out_p = None
        self.outcome = None
        p, off, wd = dict(self.p), set(self.disabled), self.workdir
        os.makedirs(wd, exist_ok=True)
        g = self._job = RunGuard(self, self.study.name, self.spec.key)
        g.line.connect(lambda s: self.statusBar().showMessage(s))
        g.ended.connect(lambda payload, status, msg, p=p: self._guard_ended(payload, status, msg, p))
        self.a_run.setEnabled(False)
        self.a_stop.setEnabled(True)
        self._tree()
        self.statusBar().showMessage("Running " + ", ".join(n for n, _ in self.spec.solver_list() if n not in off) + " ...")
        g.start(lambda log: self.spec.solve(p, wd, off, log))

    # ------------------------------------------------------------------ run state (Stop, Run All, closing the tab)
    def is_running(self):
        # a Run that waits for the "is it installed" check counts as running: Stop All must reach it (2026-12-13)
        return (self._job is not None and self._job.running) or bool(getattr(self, "_run_waits", False))

    def stop_run(self, reason="Stopped by the user"):
        if self._job is not None:
            self._job.stop(reason)
        elif getattr(self, "_run_waits", False):
            # stopped before it started: it never starts, and whoever waits for its end (Run All) hears of it
            self._cancel_wait = True
            self._run_waits = False
            self.bridge.done.emit({"status": "stopped", "error": reason, "_p": dict(self.p)})

    def _guard_ended(self, payload, status, msg, p):
        """The run's one end, passed on as before through bridge.done (Run All listens there too)."""
        if status == "done":
            out = payload
        elif status == "stopped":
            out = {"status": "stopped", "error": crash.plain(msg)}
        else:
            out = {"status": "error", "error": msg}
        out["_p"] = p
        self.bridge.done.emit(out)

    def _run_done(self, out):
        self._job = None
        self.a_run.setEnabled(True)
        self.a_stop.setEnabled(False)
        p = out.pop("_p", dict(self.p))
        if out.get("status") == "stopped":
            self.out = self.out_p = None
            self.outcome = ("stopped", out.get("error", "Stopped by the user"))
            self._tree()
            self.statusBar().showMessage(f"The run was stopped: {out.get('error', '')}")
            return
        if out.get("status") == "error" and not out.get("res"):
            self.out = self.out_p = None
            reason = crash.plain(out.get("error", "unknown error"))
            self.outcome = ("error", reason.splitlines()[0])
            self._tree()
            self.statusBar().showMessage("The run failed.")
            # the reason in plain words, the full text (with any traceback) in a report; none during Run All
            crash.run_failed(self, self.study.name, out.get("error", "unknown error"), quiet=self._quiet)
            return
        self.out, self.out_p = out, p
        if out.get("status") == "verified" and not out.get("headline"):
            ok_ = [r for r in out.get("res", []) if "error" not in r and "_advisory" not in r]
            if len(ok_) == 1:
                # one solver checked against exact answers - not "independent solvers agree" (found 2026-12-13)
                out["headline"] = "VERIFIED: the solver matches the exact answer for every result."
        self.outcome = (out.get("status", "error"), out.get("detail", ""))
        self._tree()
        self.statusBar().showMessage((out.get("headline") or STATUS_TEXT.get(out.get("status"), "")) +
                                     (f"  ({out.get('detail')})" if out.get("detail") else ""))
        self.show_results(reset=True)

    # ------------------------------------------------------------------ results
    def show_results(self, reset=False):
        if self.out is None:
            if not self._quiet:
                QMessageBox.information(self, "SolverStudio", "No results yet - run the study first.")
            return
        self.close_panel()
        if self.results_panel is None:
            rp = ResultsPanel(self)
            rp.done.connect(lambda _ok: self.close_results())
            self.results_panel = rp
            self.left.addWidget(rp)
        self.left.setCurrentWidget(self.results_panel)

    def close_results(self):
        if self.results_panel is not None:
            self.results_panel.cleanup()
            self.left.removeWidget(self.results_panel)
            self.results_panel.deleteLater()
            self.results_panel = None
            self.left.setCurrentWidget(self.tree)
            self.redraw()

    # ------------------------------------------------------------------ tab
    session_only = True          # no project file: the main window asks before closing it, and offers to keep it

    def _maybe_save(self):
        return True

    def closeEvent(self, e):
        if self.results_panel is not None:
            self.results_panel.cleanup()
        super().closeEvent(e)
