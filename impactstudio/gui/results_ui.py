"""Results controls (plot type, animation, deformation) and graphs."""
from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QComboBox, QSlider, QToolButton, QCheckBox, QPushButton,
    QGroupBox, QFormLayout, QDialog, QTabWidget, QTableWidget, QTableWidgetItem, QHeaderView,
    QFileDialog, QStyle,
)

from .. import results
from .icons import icon
from .panels import Header


class ResultsPanel(QWidget):
    closed = Signal()
    graphs = Signal()
    report = Signal()
    probe = Signal(bool)

    def __init__(self, main, frames: results.Frames):
        super().__init__()
        self.main, self.frames = main, frames
        lay = QVBoxLayout(self)
        lay.setContentsMargins(2, 2, 2, 2)
        hdr = Header("Results", "results", show_ok=True)
        hdr.ok.connect(self.closed.emit)
        hdr.cancel.connect(self.closed.emit)
        lay.addWidget(hdr)
        self.cross_lab = QLabel("")
        self.cross_lab.setWordWrap(True)
        self.cross_lab.setVisible(False)
        lay.addWidget(self.cross_lab)
        if getattr(main, "cross", None) is not None:
            self.set_cross(main.cross)

        g = QGroupBox("Display")
        f = QFormLayout(g)
        self.view = QComboBox()
        self.view.addItem(icon("results"), "Simulation view (colour plot)", "sim")
        self.view.addItem(icon("body"), "Actual view (how the parts look: true scale, broken pieces gone)", "actual")
        self.view.setToolTip("Actual view: the parts at their true deformation, each in its material's look; elements "
                             "that reached the material's failure strain have broken off (eroded)")
        f.addRow("View", self.view)
        self.plot = QComboBox()
        avail = self._available()
        for k, (lab, unit, *_r) in results.PLOTS.items():
            if k in avail:
                self.plot.addItem(icon("results"), f"{lab}" + (f" [{unit}]" if unit != "-" else ""), k)
        f.addRow("Plot", self.plot)
        self.deform = QComboBox()
        for lab, v in (("True scale (1:1)", 1.0), ("Automatic", "auto"), ("x 2", 2.0), ("x 5", 5.0),
                       ("x 10", 10.0), ("x 100", 100.0), ("Undeformed (0)", 0.0)):
            self.deform.addItem(lab, v)
        f.addRow("Deformation", self.deform)
        self.range_mode = QComboBox()
        self.range_mode.addItem("Fixed over all frames", "all")
        self.range_mode.addItem("Per frame", "frame")
        f.addRow("Color range", self.range_mode)
        self.edges = QCheckBox("Show mesh")
        self.undeformed = QCheckBox("Show undeformed outline")
        f.addRow(self.edges)
        f.addRow(self.undeformed)
        lay.addWidget(g)
        # what the Actual view shows, who computed it and what it leaves out (a form row would clip the wrapped text)
        self.actual_lab = QLabel("")
        self.actual_lab.setWordWrap(True)
        self.actual_lab.setStyleSheet("color:#1d2733;background:#eef3f8;padding:6px;border-radius:4px;")
        self.actual_lab.setVisible(False)
        lay.addWidget(self.actual_lab)

        a = QGroupBox("Animation")
        al = QVBoxLayout(a)
        self.slider = QSlider(Qt.Horizontal)
        self.slider.setRange(0, max(len(frames) - 1, 0))
        self.slider.setValue(len(frames) - 1)
        al.addWidget(self.slider)
        row = QHBoxLayout()
        st = self.style()
        self.first = QToolButton()
        self.first.setIcon(st.standardIcon(QStyle.SP_MediaSkipBackward))
        self.play = QToolButton()
        from .media import play_button
        play_button(self.play)
        self.last = QToolButton()
        self.last.setIcon(st.standardIcon(QStyle.SP_MediaSkipForward))
        self.time_lab = QLabel()
        for b in (self.first, self.play, self.last):
            row.addWidget(b)
        row.addWidget(self.time_lab, 1)
        al.addLayout(row)
        lay.addWidget(a)

        s = QGroupBox("Peak values (all frames)")
        sl = QVBoxLayout(s)
        self.table = QTableWidget(0, 3)
        self.table.setHorizontalHeaderLabels(["Quantity", "Max", "at t (ms)"])
        self.table.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        self.table.verticalHeader().setVisible(False)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        sl.addWidget(self.table)
        lay.addWidget(s, 1)

        tools = QHBoxLayout()
        self.probe_btn = QPushButton(icon("probe"), "Probe")
        self.probe_btn.setCheckable(True)
        self.probe_btn.setToolTip("Click on the model to read the value and plot its history")
        gb = QPushButton(icon("graph"), "Graphs")
        rb = QPushButton(icon("report"), "Report")
        sv = QPushButton(icon("save"), "Image")
        tools.addWidget(self.probe_btn)
        tools.addWidget(gb)
        tools.addWidget(rb)
        tools.addWidget(sv)
        vb = QPushButton(icon("run"), "Video")
        vb.setToolTip("Save the animation over time as an .mp4 video (or .gif)")
        tools.addWidget(vb)
        vb.clicked.connect(lambda: self.export_video())
        g3 = QPushButton(icon("body"), "3-D")
        g3.setToolTip("Save the 3-D view as shown as a glTF file (for other viewers, browsers and slides)")
        tools.addWidget(g3)
        g3.clicked.connect(lambda: self.export_gltf())
        lay.addLayout(tools)
        self.probe_lab = QLabel("")
        self.probe_lab.setWordWrap(True)
        lay.addWidget(self.probe_lab)

        self.timer = QTimer(self)
        self.timer.setInterval(120)
        self.timer.timeout.connect(self._tick)
        self.view.currentIndexChanged.connect(lambda: self._view_mode())
        self.plot.currentIndexChanged.connect(lambda: self.update_view(reset=False))
        self.deform.currentIndexChanged.connect(lambda: self.update_view())
        self.range_mode.currentIndexChanged.connect(lambda: self.update_view())
        self.edges.toggled.connect(lambda: self.update_view())
        self.undeformed.toggled.connect(lambda: self.update_view())
        self.slider.valueChanged.connect(lambda: self.update_view())
        self.play.toggled.connect(lambda on: self.timer.start() if on else self.timer.stop())
        self.first.clicked.connect(lambda: self.slider.setValue(0))
        self.last.clicked.connect(lambda: self.slider.setValue(self.slider.maximum()))
        self.probe_btn.toggled.connect(self.probe.emit)
        gb.clicked.connect(self.graphs.emit)
        rb.clicked.connect(self.report.emit)
        sv.clicked.connect(self._save_image)
        self._fill_peaks()

    def _available(self):
        g = self.frames.mesh(len(self.frames) - 1)
        out = []
        for k, (_l, _u, src, field, *_r) in results.PLOTS.items():
            data = g.cell_data if src == "cell" else g.point_data
            if field in data:
                out.append(k)
        return out

    def _fill_peaks(self):
        rows = []
        for k in ("vm", "peeq", "disp", "vel", "acc", "cont"):
            if self.plot.findData(k) < 0:
                continue
            lab, unit, *_ = results.PLOTS[k]
            v, i, _loc = self.frames.peak(k)
            if k == "cont" and not v > 0:
                continue        # no contact interfaces (a drop onto the rigid target): its force is the floor row
            if np.isfinite(v):
                if k == "acc":
                    lab = "Nodal acceleration (raw, local)"
                rows.append((f"{lab}", f"{v:.4g} {unit if unit != '-' else ''}", f"{self.frames.times[i]:.4g}"))
        th = self.main.th
        if th is not None:
            for n, (t, a, _v) in th.body_acceleration(1000).items():
                k = int(np.argmax(a))
                from ..results import cfc_tag as _cfc_tag
                rows.append((f"Body accel. {n} ({_cfc_tag(t, 1000, short=True)})", f"{a[k]:.4g} g", f"{t[k]:.4g}"))
            ff = th.floor_force()
            if ff is not None and ff[1].max() > 0:
                k = int(np.argmax(ff[1]))
                rows.append(("Floor force", f"{ff[1][k]:.4g} N", f"{ff[0][k]:.4g}"))
                rows.append(("Floor impulse", f"{ff[2][-1]:.4g} N·s", f"{ff[0][-1]:.4g}"))
        self.table.setRowCount(len(rows))
        for r, row in enumerate(rows):
            for c, txt in enumerate(row):
                self.table.setItem(r, c, QTableWidgetItem(txt))

    def _tick(self):
        v = self.slider.value() + 1
        self.slider.setValue(0 if v > self.slider.maximum() else v)

    def _deform_scale(self, i):
        d = self.deform.currentData()
        if d != "auto":
            return float(d)
        g = self.frames.mesh(len(self.frames) - 1)
        if "Displacement" not in g.point_data:
            return 1.0
        dmax = float(np.max(np.linalg.norm(g.point_data["Displacement"], axis=1))) or 1e-12
        b = np.array(g.bounds).reshape(3, 2)
        diag = float(np.linalg.norm(b[:, 1] - b[:, 0]))
        return max(1.0, 0.08 * diag / dmax)

    def _view_mode(self):
        actual = self.view.currentData() == "actual"
        for w in (self.plot, self.deform, self.range_mode, self.undeformed):
            w.setEnabled(not actual)
        self.actual_lab.setVisible(actual)
        self.update_view()

    def _failure_text(self, bodies):
        """How each part's elements fail, with the source of the numbers."""
        from .. import jc
        bits = []
        for b in bodies:
            m = b.material
            nm, ef = m.get("name", "?"), float(m.get("fail_strain") or 0)
            brit = jc.brittle_strength(nm, m) if float(m.get("yield_mpa") or 0) <= 0 else None
            if brit:
                bits.append(f"{nm}: brittle - an element breaks off when its largest principal stress reaches "
                            f"{brit[0]:g} MPa ({brit[1]})")
                continue
            if ef <= 0:
                bits.append(f"{nm}: no failure set (it bends but never breaks)")
                continue
            fs = jc.fail_set(nm)
            if fs:
                D = fs[0]
                bits.append(f"{nm}: Johnson-Cook failure strain {jc.failure_strain(D, 1 / 3):.3g} in plain tension, "
                            f"{jc.failure_strain(D, 0):.3g} in shear, {jc.failure_strain(D, -1 / 3):.3g} in "
                            f"compression (published constants: {fs[2]})")
            else:
                bits.append(f"{nm}: one failure strain, {ef:g}, in every stress state (the library value)")
        return "; ".join(dict.fromkeys(bits))

    def _update_actual(self, i, reset=False):
        """Actual view: each part in its material's look at its true deformation; failed (eroded) elements gone,
        pieces that broke off in their own colours."""
        from .viewer import material_look
        st, md = self.main.study, self.main.mesh
        looks, bodies = {}, []
        try:
            from ..deck import active_bodies
            tags = active_bodies(st, md) if md is not None else [b.tag for b in st.bodies if b.include]
            by_tag = {b.tag: b for b in st.bodies}
            for k, t in enumerate(tags, start=1):
                if t in by_tag:
                    looks[k] = material_look(by_tag[t].material)
                    bodies.append(by_tag[t])
        except Exception:  # noqa: BLE001 - unknown parts keep the neutral look
            pass
        g = self.frames.mesh(i)
        try:
            piece, _share, shares = results.fragments(g)
        except Exception:  # noqa: BLE001 - never lose the view over the piece count
            piece, shares = None, {}
        self.main.viewer.show_parts(g, looks, reset=reset, pieces=piece)
        try:
            dpts, ddia, dpart = self.frames.debris(i)
        except Exception:  # noqa: BLE001 - frames without particles
            dpts, ddia, dpart = np.zeros((0, 3)), np.zeros(0), np.zeros(0, int)
        self.main.viewer.show_debris(dpts, ddia, dpart, looks)
        fl = self.main.floor_plane()
        if fl is not None:
            self.main.viewer.add_floor(*fl)
            self.main.viewer.render()
        gone, total = self.frames.broken(i)
        off = [s for v in shares.values() for s in v[1:]]
        self.time_lab.setText(f"t = {self.frames.times[i]:.4g} ms   ({i + 1}/{len(self.frames)})   true scale")
        pieces_txt = (f"{len(off)} piece{'s' if len(off) > 1 else ''} broke off (coloured; the biggest is "
                      f"{max(off) * 100:.2g} % of its part)" if off else "no piece broke off")
        if len(dpts):
            debris_txt = (f"{len(dpts):,} debris particles: the failed elements' mass and speed, carried on by the "
                          "solver as particles (they land on the floor and stay against the parts).")
        elif gone and getattr(st.run, "debris", True):
            debris_txt = "No debris in flight."
        else:
            debris_txt = "Not shown: the removed material (debris is off in Result Options)." if gone else ""
        self.actual_lab.setText(
            f"<b>Computed by OpenRadioss:</b> {gone:,} of {total:,} elements removed ({100.0 * gone / max(total, 1):.2g} "
            f"%), {pieces_txt}. An element is removed when its damage reaches 1 or it is crushed flat. {debris_txt}<br>"
            f"<b>Failure:</b> {self._failure_text(bodies)}.<br>Breaking depends on the element size - refine the mesh "
            "where it breaks.")
        self.main.statusBar().showMessage(
            f"Actual view, frame {i + 1}/{len(self.frames)}: " +
            (f"{gone:,} of {total:,} elements broke off ({100.0 * gone / max(total, 1):.2g} %), {pieces_txt}" if gone
             else "nothing broke (no element reached its failure strain)"))

    def update_view(self, reset=False):
        i = self.slider.value()
        if self.view.currentData() == "actual":
            return self._update_actual(i, reset=reset)
        k = self.plot.currentData()
        if k is None:
            return
        lab, unit, *_ = results.PLOTS[k]
        vals, src = self.frames.values(i, k)
        if self.range_mode.currentData() == "all":
            clim = self.frames.range(k)
        else:
            clim = (float(np.min(vals)), float(np.max(vals))) if vals is not None and len(vals) else (0, 1)
        if clim[1] <= clim[0]:
            clim = (clim[0], clim[0] + 1e-9)
        scale = self._deform_scale(i)
        self.main.viewer.show_result(self.frames.mesh(i), vals, src, lab, unit, clim, deform_scale=scale,
                                     show_edges=self.edges.isChecked(), undeformed=self.undeformed.isChecked(),
                                     reset=reset)
        fl = self.main.floor_plane()
        if fl is not None:
            self.main.viewer.add_floor(*fl)
            self.main.viewer.render()
        mx = f"   max {np.max(vals):.4g}" if vals is not None and len(vals) else ""
        self.time_lab.setText(f"t = {self.frames.times[i]:.4g} ms   ({i + 1}/{len(self.frames)})"
                              + (f"   deform x{scale:.3g}" if scale != 1 else ""))
        self.main.statusBar().showMessage(f"{lab}: frame {i + 1}/{len(self.frames)}{mx} {unit}")

    def export_video(self, path=None):
        """Every saved frame of the plot shown -> .mp4 / .gif (path given = no dialog: tests)."""
        import os
        from .media import export_video_dialog
        self.play.setChecked(False)
        was = self.slider.value()
        m = self.main
        base = os.path.join(m.workdir() if getattr(m, "study", None) else os.path.expanduser("~"),
                            f"{self.plot.currentText()}.mp4".replace("/", "_").replace(":", "_"))
        return export_video_dialog(self, m.viewer, self.slider.maximum() + 1, self.slider.setValue,
                                   lambda: self.slider.setValue(was), base, path=path, quiet=path is not None)

    def export_gltf(self, path=None):
        """The 3-D view as shown -> .gltf (`path` given = no dialog, tests)."""
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, "Export 3-D model", "result.gltf", "glTF (*.gltf *.glb)")
        if path:
            path = self.main.viewer.export_3d(path)
        return path

    def _save_image(self):
        p, _ = QFileDialog.getSaveFileName(self, "Save image", "result.png", "PNG (*.png)")
        if p:
            self.main.viewer.screenshot(p)


def _cross_html(cross):
    status, rows, msg = cross
    col = {"verified": "#1e7d32", "disagree": "#c62828", "running": "#546e7a", "unsupported": "#b26a00",
           "failed": "#b26a00", "stopped": "#b26a00"}.get(status, "#b26a00")
    head = {"verified": "VERIFIED: OpenRadioss and the independent explicit solver agree.",
            "disagree": "UNVERIFIED: OpenRadioss and the independent explicit solver disagree. "
                        "Do not use these numbers until the cause is found.",
            "running": "Cross-check running: " + msg,
            "unsupported": "NOT CROSS-CHECKED (OpenRadioss only): " + msg,
            "stopped": "NOT CROSS-CHECKED: the cross-check was stopped.",
            "failed": "NOT CROSS-CHECKED: " + msg}.get(status, "NOT CROSS-CHECKED: " + msg)
    tbl = "".join(f"<tr><td>{k}</td><td align=right>{a:.5g}</td><td align=right>{b:.5g}</td>"
                  f"<td align=right>{sp * 100:.2g} % / {(f'{tol * 100:g} %' if tol is not None else 'shown')}</td></tr>"
                  for k, a, b, sp, tol in rows)
    html = f"<b>{head}</b>" + (f"<table cellspacing=4><tr><th></th><th>OpenRadioss</th><th>Check</th>"
                               f"<th>diff / tol</th></tr>{tbl}</table>" if rows else "")
    return html, col


def _set_cross(self, cross):
    html, col = _cross_html(cross)
    self.cross_lab.setText(html)
    self.cross_lab.setStyleSheet(f"color:white;background:{col};padding:6px;border-radius:4px;")
    self.cross_lab.setVisible(True)


ResultsPanel.set_cross = _set_cross


class GraphDialog(QDialog):
    def __init__(self, parent, th: results.TimeHistory | None, frames: results.Frames | None, probe=None):
        super().__init__(parent)
        self.setWindowTitle("Graphs")
        self.setWindowIcon(icon("graph"))
        self.resize(900, 600)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg, NavigationToolbar2QT
        from matplotlib.figure import Figure
        lay = QVBoxLayout(self)
        tabs = QTabWidget()
        lay.addWidget(tabs)
        self._data = {}

        def tab(title, plotter):
            w = QWidget()
            v = QVBoxLayout(w)
            fig = Figure(figsize=(7, 4.5), tight_layout=True)
            can = FigureCanvasQTAgg(fig)
            v.addWidget(NavigationToolbar2QT(can, w))
            v.addWidget(can)
            ax = fig.add_subplot(111)
            series = plotter(ax)
            ax.grid(True, alpha=0.3)
            if ax.get_legend_handles_labels()[0]:
                ax.legend(fontsize=9)
            b = QPushButton("Export CSV...")
            b.clicked.connect(lambda: self._export(title, series))
            v.addWidget(b, 0, Qt.AlignRight)
            tabs.addTab(w, title)

        if th is not None:
            def energy(ax):
                out = []
                for lab, (t, v) in th.global_energy().items():
                    if np.max(np.abs(v)) > 0:
                        ax.plot(t, v, label=lab)
                        out.append((lab + " [J]", t, v))
                ax.set_xlabel("Time [ms]")
                ax.set_ylabel("Energy [J]")
                ax.set_title("Energy balance (hourglass energy should stay small)")
                return out
            tab("Energy", energy)
            ff = th.floor_force()
            if ff is not None:
                def floor(ax):
                    t, f, imp = ff
                    ax.plot(t, f, color="#d23a3a", label="Floor normal force")
                    ax.set_xlabel("Time [ms]")
                    ax.set_ylabel("Force [N]")
                    k = int(np.argmax(f))
                    ax.set_title(f"Rigid floor force (peak {f[k]:.4g} N at {t[k]:.4g} ms; "
                                 f"total impulse {imp[-1]:.4g} N·s)")
                    return [("Floor force [N]", t, f), ("Floor impulse [N s]", t, imp)]
                tab("Floor force", floor)
            acc = th.body_acceleration(1000)
            if acc:
                def body_acc(ax):
                    out = []
                    raw = th.body_acceleration(0)
                    for n, (t, a, _v) in acc.items():
                        if n in raw:
                            ax.plot(raw[n][0], raw[n][1], color="#b8c2cc", lw=0.8, label=f"{n} raw")
                        k = int(np.argmax(a))
                        from ..results import cfc_tag as _cfc_tag
                        tag = _cfc_tag(t, 1000, short=True)
                        ax.plot(t, a, lw=2, label=f"{n} {tag} (peak {a[k]:.4g} g at {t[k]:.3g} ms)")
                        out.append((f"{n} accel {tag} [g]", t, a))
                    ax.set_xlabel("Time [ms]")
                    ax.set_ylabel("Acceleration [g]")
                    ax.set_title("Whole-body (centre of mass) acceleration, SAE J211 CFC 1000")
                    return out
                tab("Body acceleration", body_acc)
            ke = th.part_series("KE")
            if ke:
                def parts(ax):
                    out = []
                    for n, v in ke.items():
                        ax.plot(th.t, v, label=f"{n} kinetic")
                        out.append((n + " KE [J]", th.t, v))
                    for n, v in th.part_series("IE").items():
                        ax.plot(th.t, v, "--", label=f"{n} internal")
                        out.append((n + " IE [J]", th.t, v))
                    ax.set_xlabel("Time [ms]")
                    ax.set_ylabel("Energy [J]")
                    ax.set_title("Energy per body")
                    return out
                tab("Bodies", parts)
        if probe is not None:
            lab, unit, t, v = probe

            def pr(ax):
                ax.plot(t, v, "o-", color="#1f6fd1")
                ax.set_xlabel("Time [ms]")
                ax.set_ylabel(f"{lab} [{unit}]")
                ax.set_title(f"Probe: {lab}")
                return [(f"{lab} [{unit}]", np.asarray(t), np.asarray(v))]
            tab("Probe", pr)
            tabs.setCurrentIndex(tabs.count() - 1)

    def _export(self, title, series):
        if not series:
            return
        p, _ = QFileDialog.getSaveFileName(self, "Export CSV", f"{title}.csv", "CSV (*.csv)")
        if not p:
            return
        with open(p, "w", encoding="utf-8") as fh:
            fh.write("time_ms," + ",".join(s[0] for s in series) + "\n")
            t = series[0][1]
            for i in range(len(t)):
                fh.write(f"{t[i]:.8g}," + ",".join(f"{s[2][i]:.8g}" if i < len(s[2]) else "" for s in series) + "\n")
