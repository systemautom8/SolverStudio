"""Results controls (plot type, animation, deformation) and graphs."""
from __future__ import annotations

import numpy as np
from PySide6.QtCore import Qt, QTimer, Signal
from PySide6.QtWidgets import (
    QWidget, QVBoxLayout, QHBoxLayout, QLabel, QComboBox, QSlider, QToolButton, QCheckBox, QPushButton,
    QGroupBox, QFormLayout, QDialog, QTabWidget, QTableWidget, QTableWidgetItem, QHeaderView,
    QFileDialog, QStyle, QScrollArea, QFrame, QAbstractScrollArea, QSizePolicy,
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
        # everything between the title and the buttons scrolls: on a screen of 1000 lines the notes were cut and the
        # table of peak values showed two of its rows (2026-12-25)
        outer, inner, scroll = lay, QWidget(), QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setFrameShape(QFrame.NoFrame)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        scroll.setWidget(inner)
        outer.addWidget(scroll, 1)
        lay = QVBoxLayout(inner)
        lay.setContentsMargins(0, 0, 2, 0)
        self.cross_lab = QLabel("")
        self.cross_lab.setWordWrap(True)
        self.cross_lab.setVisible(False)
        lay.addWidget(self.cross_lab)
        from solverstudio.gui import evidence
        self.evidence = evidence.add(lay, "impact", main.study)
        # what the run is checked for by itself: energy, added mass, ended too early (2026-12-25)
        self.checks_lab = QLabel("")
        self.checks_lab.setWordWrap(True)
        self.checks_lab.setVisible(False)
        lay.addWidget(self.checks_lab)
        if getattr(main, "cross", None) is not None:
            self.set_cross(main.cross)
        self._fill_checks()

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
        self.plot_note = QLabel("")
        self.plot_note.setWordWrap(True)
        self.plot_note.setStyleSheet("color:#8a5300;")
        self.plot_note.setVisible(False)
        f.addRow(self.plot_note)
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
        for q in (self.view, self.plot, self.deform, self.range_mode):     # their longest entry must not set the width
            q.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
            q.setMinimumContentsLength(12)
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
        self.table.verticalHeader().setSectionResizeMode(QHeaderView.ResizeToContents)
        self.table.setSizeAdjustPolicy(QAbstractScrollArea.AdjustToContents)        # as high as its rows
        self.table.setVerticalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        self.table.setSizePolicy(QSizePolicy.Expanding, QSizePolicy.Minimum)
        sl.addWidget(self.table)
        self.peak_note = QLabel("")
        self.peak_note.setWordWrap(True)
        self.peak_note.setStyleSheet("color:#8a5300;")
        self.peak_note.setVisible(False)
        sl.addWidget(self.peak_note)
        lay.addWidget(s)
        lay.addStretch(1)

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
        outer.addLayout(tools)
        self.probe_lab = QLabel("")
        self.probe_lab.setWordWrap(True)
        outer.addWidget(self.probe_lab)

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
            if k == "cont" and self._one_body() and not self.frames.peak("cont")[0] > 0:
                # one part on the rigid floor: this plot was all zeros while the part hit the floor (2026-12-25) - the
                # floor's force is in the table and under Graphs
                continue
            if field in data:
                out.append(k)
        return out

    def _one_body(self):
        return sum(1 for b in self.main.study.bodies if b.include) < 2

    def _fill_checks(self):
        """The run's own checks: grey when all is well, amber with what to do when not."""
        checks = run_checks_of(self.main)
        bad = [t for ok, t in checks if not ok]
        if not checks:
            return
        self.checks_lab.setText("<b>Checks of this run:</b> " + "<br>".join(
            (bad if bad else [t + "." for _ok, t in checks]) + material_notes(self.main.study)))
        self.checks_lab.setStyleSheet("padding:5px;border-radius:4px;" + (
            "color:#8a5300;background:#fdf5e6;" if bad else "color:#4a5560;background:#f0f2f4;"))
        self.checks_lab.setVisible(True)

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
                rows.append((f"{lab}", f"{v:.4g} {unit if unit != '-' else ''}", f"{self.frames.times[i]:.4g}"))
        for lab, v, unit, t in history_peaks(self.main.th):
            rows.append((lab, f"{v:.4g} {unit}", f"{t:.4g}"))
        note = " ".join(q for q in (short_pulse_note(self.main.th), broken_note(self.main.th)) if q)
        self.peak_note.setText(note)
        self.peak_note.setVisible(bool(note))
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
        # the last frame that still has elements (review 2026-12-24: one with every element eroded is empty)
        g = next((g_ for g_ in (self.frames.mesh(j) for j in range(len(self.frames) - 1, -1, -1)) if g_.n_points),
                 None)
        if g is None or "Displacement" not in g.point_data:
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
        from .. import jc, deck, materials
        bits = []
        for b in bodies:
            m = b.material
            nm, ef = m.get("name", "?"), float(m.get("fail_strain") or 0)
            brit = jc.brittle_strength(nm, m) if float(m.get("yield_mpa") or 0) <= 0 else None
            if brit:
                bits.append(f"{nm}: brittle - an element breaks off when its largest principal stress reaches "
                            f"{brit[0]:g} MPa ({brit[1]}); pressure alone never breaks it"
                            + ("; solved with standard elements" if main.study.mesh.quadratic else ""))
                continue
            if float(m.get("yield_mpa") or 0) <= 0:
                bits.append(f"{nm}: elastic only, it never dents and never breaks")
                continue
            if ef <= 0:
                bits.append(f"{nm}: no breaking strain, it bends but never breaks")
                continue
            # the failure the deck wrote (review 2026-12-24: the published set was named for the material's name
            # even when an edited failure strain had replaced it)
            try:
                fs = deck.published_sets(materials.Material.from_dict(m))[1]
            except Exception:  # noqa: BLE001 - an unreadable material: the constant strain below
                fs = None
            if fs:
                D = fs[0]
                bits.append(f"{nm}: Johnson-Cook failure strain {jc.failure_strain(D, 1 / 3):.3g} in plain tension, "
                            f"{jc.failure_strain(D, 0):.3g} in shear, {jc.failure_strain(D, -1 / 3):.3g} in "
                            f"compression (published constants: {fs[2]})")
            else:
                lib = materials.LIBRARY.get(nm)
                own = lib is None or abs(float(lib.fail_strain) - ef) > 1e-9
                bits.append(f"{nm}: one failure strain, {ef:g}, in every stress state, squeezing included "
                            f"({'as entered' if own else 'the library value'})")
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
        if not hasattr(self, "_crushed"):
            self._crushed = [t for _n, t in results.crushed(self.main.workdir())]
        n_flat = min(gone, sum(t <= self.frames.times[i] for t in self._crushed))
        flat = f"; {n_flat:,} of them crushed flat, not broken" if n_flat else ""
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
            debris_txt = ("The removed material is gone from the calculation too: its mass, its speed and its push on other "
                          f"parts are missing (debris is off in {'Result Options' if st.type == 'drop' else 'Solution Settings'})."
                          if gone else "")
        self.actual_lab.setText(
            f"<b>Computed by OpenRadioss:</b> {gone:,} of {total:,} elements removed ({100.0 * gone / max(total, 1):.2g} "
            f"%{flat}), {pieces_txt}. An element is removed when its damage reaches 1 or it is crushed flat. {debris_txt}<br>"
            f"<b>Failure:</b> {self._failure_text(bodies)}.<br>When and where a part breaks depends on the element size: "
            "compare a second, finer mesh before you rely on it.")
        self.main.statusBar().showMessage(
            f"Actual view, frame {i + 1}/{len(self.frames)}: " +
            (f"{gone:,} of {total:,} elements broke off ({100.0 * gone / max(total, 1):.2g} %), {pieces_txt}" if gone
             else "nothing broke (no element reached its failure strain)"))

    def update_view(self, reset=False):
        i = self.slider.value()
        note = PLOT_NOTES.get(self.plot.currentData(), "") if self.view.currentData() != "actual" else ""
        self.plot_note.setText(note)
        self.plot_note.setVisible(bool(note))
        if self.view.currentData() == "actual":
            return self._update_actual(i, reset=reset)
        k = self.plot.currentData()
        if k is None:
            return
        lab, unit, *_ = results.PLOTS[k]
        if self.frames.mesh(i).n_cells == 0:
            # every element has eroded by this frame: nothing to colour (review 2026-12-24: drawing the empty mesh
            # raised and the window showed a crash message)
            v = self.main.viewer
            v.clear_all()
            fl = self.main.floor_plane()
            if fl is not None:
                v.add_floor(*fl)
            v.render()
            self.time_lab.setText(f"t = {self.frames.times[i]:.4g} ms   ({i + 1}/{len(self.frames)})   "
                                  "all elements eroded")
            self.main.statusBar().showMessage(f"Frame {i + 1}/{len(self.frames)}: every element has eroded (failed) "
                                              "by this time - nothing is left to show. The Actual view shows the "
                                              "debris.")
            return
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
        """The 3-D view as shown -> .gltf (`path` given = no dialog, tests). None when it could not be written."""
        import os
        quiet = bool(path)
        if not path:
            path, _ = QFileDialog.getSaveFileName(self, "Export 3-D model", "result.gltf", "glTF (*.gltf *.glb)")
        if path:
            # a folder that is gone or read-only: said (review 2026-12-24) - VTK's exporter writes nothing then and
            # raises nothing, so the file is checked
            final = path if path.lower().endswith((".gltf", ".glb")) else path + ".gltf"
            before = os.path.getmtime(final) if os.path.isfile(final) else None
            try:
                path = self.main.viewer.export_3d(path)
                if not os.path.isfile(path) or os.path.getmtime(path) == before:
                    raise OSError("nothing was written - check that the folder exists and can be written to")
            except (OSError, ValueError, RuntimeError) as e:
                if not quiet:
                    from PySide6.QtWidgets import QMessageBox
                    QMessageBox.warning(self, "Export 3-D model", f"The 3-D model could not be saved:\n{final}\n\n{e}")
                return None
        return path

    def _save_image(self):
        p, _ = QFileDialog.getSaveFileName(self, "Save image", "result.png", "PNG (*.png)")
        if p:
            try:
                self.main.viewer.screenshot(p)
            except (OSError, ValueError) as e:          # (review 2026-12-24: a crash message)
                from PySide6.QtWidgets import QMessageBox
                QMessageBox.warning(self, "Save image", f"The image could not be saved:\n{p}\n\n{e}")


# one sentence under the plot's name, for the plots that are easily read for something else
PLOT_NOTES = {
    "acc": "The solver's value at each point, unfiltered: it jumps as waves pass and grows with a finer mesh. Judge "
           "the part by the acceleration of the whole body in the table below.",
    "cont": "The share of single points: it depends on the mesh. The whole force on a body is in the table below.",
}


def run_checks_of(main):
    """results.run_checks for the run the window shows (its true mass from the mesh and the materials)."""
    if getattr(main, "th", None) is None:
        return []
    mass = None
    try:
        from .. import deck
        if main.mesh is not None and len(main.mesh.tets):
            mass = float(deck.element_timesteps(main.study, main.mesh)[1].sum())
    except Exception:  # noqa: BLE001 - the mesh is gone: every check but the added mass
        pass
    st, out = main.study, []
    from .. import solver, walls
    try:
        # what a coarse mesh and the rule against crushed elements did to this run (2026-12-25: nothing said either)
        w = walls.sentence(main.mesh, deck.element_kinds(st) == {True}, bodies=[b.tag for b in st.bodies if b.include])
        c = results.crushed_check(results.crushed(main.workdir()), deck.element_masses(st, main.mesh)) if mass else None
        out += [q for q in (w, c) if q]
    except Exception:  # noqa: BLE001 - no mesh in memory: the other checks
        pass
    if solver.other_build(main.workdir()):
        out.append((False, "These results come from another build of OpenRadioss than the one this program was tested "
                           "with (Tools > Solver location)"))
    try:
        return out + results.run_checks(main.th, mass, floor=st.type == "drop" or st.floor.enabled)
    except (ValueError, IndexError, KeyError):           # a damaged time history: the results stand without checks
        return out


def material_notes(study):
    """What the materials of this study cannot show in any run (materials.caution), once each."""
    from .. import materials
    out = [materials.caution(materials.Material.from_dict(b.material)) for b in study.bodies if b.include]
    return list(dict.fromkeys(q for q in out if q))


def history_peaks(th):
    """[(label, value, unit, time ms)] of the peaks the time history gives: for each body the acceleration of the whole
    body, unfiltered (what lasts for `window` or longer) and filtered with CFC 1000, and the floor's force. The table
    and the report show the same rows. (Until 2026-12-25 only the CFC 1000 value was shown: it read 2,340 g for a steel
    bar that is stopped at 30,900 g within 0.017 ms.) The filtered value is left out when the run ends too early for it
    (results.cfc_known); short_pulse_note says so."""
    if th is None:
        return []
    out = []
    peaks = th.body_peaks()
    acc, unknown = th.body_acceleration(1000), th.cfc_open(1000)
    for n, (f, t, w, g_) in peaks.items():
        if f <= 0:
            continue
        us = f"{w * 1000:.3g} µs"
        out.append((f"{n}: acceleration, unfiltered (mean over {us})", g_, "g", t))
        if n in acc and n not in unknown:
            ta, a, _v = acc[n]
            k = int(np.argmax(a))
            out.append((f"{n}: acceleration, {results.cfc_tag(ta, 1000, short=True)}", float(a[k]), "g", float(ta[k])))
        if len(peaks) > 1:
            out.append((f"{n}: force, all forces together (mean over {us})", f, "N", t))
    ff = th.floor_force()
    if ff is not None and ff[1].max() > 0:
        pk, tp, w = results.window_peak(ff[0], ff[2])
        out.append((f"Floor force (mean over {w * 1000:.3g} µs)", pk, "N", tp))
        out.append(("Floor impulse", float(ff[2][-1]), "N·s", float(ff[0][-1])))
    return out


def broken_note(th):
    """Said when part of a body broke off: its acceleration and force are those of all its material."""
    lost = th.broken_off() if th is not None else {}
    if not lost:
        return ""
    return ("Broken off: " + ", ".join(f"{v * 100:.2g} % of {n}" for n, v in lost.items()) + ". The acceleration and "
            "the force of a body are those of all its material, the broken pieces included.")


def short_pulse_note(th):
    """Said when a body's peak is over too quickly for the CFC 1000 filter: the filtered value is then far too low. And
    when the run ends before the filtered value is known."""
    if th is None:
        return ""
    acc, unknown = th.body_acceleration(1000), th.cfc_open(1000)
    low = [n for n, (_f, _t, _w, g_) in th.body_peaks().items() if n in acc and n not in unknown and
           g_ > 1.2 * float(np.max(acc[n][1])) and "unfiltered" not in results.cfc_tag(acc[n][0], 1000)]
    out = []
    if low:
        out.append("This impact is over too quickly for the CFC 1000 filter, which cuts its peak (a 0.1 ms pulse keeps "
                   "28 %). Use the unfiltered acceleration.")
    if unknown:
        out.append("The run ends too early for the CFC 1000 filter, which also looks at the 0.5 ms that follow: this "
                   "value is left out. Use the unfiltered acceleration, or give the run more time after the impact.")
    return " ".join(out)


def _cross_html(cross):
    status, rows, msg = cross
    # the first line belongs to the check run; the others are for the reader (crosscheck._notes)
    msg, *notes = str(msg or "").split("\n")
    col = {"verified": "#1e7d32", "disagree": "#c62828", "running": "#546e7a", "unsupported": "#b26a00",
           "failed": "#b26a00", "stopped": "#b26a00"}.get(status, "#b26a00")
    head = {"verified": "VERIFIED: OpenRadioss and the independent explicit solver agree on the values below "
                        "(same mesh).",
            "disagree": "UNVERIFIED: OpenRadioss and the independent explicit solver disagree. "
                        "Do not use these numbers until the cause is found.",
            "running": "Cross-check running: " + msg,
            "unsupported": "NOT CROSS-CHECKED (OpenRadioss only): " + msg,
            "stopped": "NOT CROSS-CHECKED: the cross-check was stopped.",
            "failed": "NOT CROSS-CHECKED: " + msg}.get(status, "NOT CROSS-CHECKED: " + msg)
    tbl = "".join(f"<tr><td>{k}</td><td align=right>{a:.5g}</td><td align=right>{b:.5g}</td>"
                  f"<td align=right>{sp * 100:.3g} % / {(f'{tol * 100:g} %' if tol is not None else 'shown')}</td></tr>"
                  for k, a, b, sp, tol in rows)
    html = f"<b>{head}</b>" + (f"<table cellspacing=4><tr><th></th><th>OpenRadioss</th><th>Check</th>"
                               f"<th>diff / tol</th></tr>{tbl}</table>" if rows else "")
    if rows and status in ("verified", "disagree"):
        # (2026-12-25: stress, velocity, acceleration and forces stood under the green banner without a comparison)
        from solverstudio.modules.impact.crosscheck import not_compared
        html += f"Not compared: {not_compared(rows)}."
        html += "".join(f"<br>{n}" for n in notes)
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
                    tw, fw, w = results.window_force(t, imp)
                    us = f"{w * 1000:.3g} µs"
                    ax.plot(t, f, color="#b8c2cc", lw=0.8, label="raw (single time steps)")
                    ax.plot(tw, fw, color="#d23a3a", lw=2, label=f"mean over {us}")
                    ax.set_xlabel("Time [ms]")
                    ax.set_ylabel("Force [N]")
                    if len(fw):
                        k = int(np.argmax(fw))
                        ax.set_title(f"Rigid floor force (peak {fw[k]:.4g} N at {tw[k]:.4g} ms, mean over {us}; "
                                     f"total impulse {imp[-1]:.4g} N·s)")
                    # (2026-12-25: the file had neither this mean nor the unfiltered acceleration below, although the
                    # window's peaks are read from them)
                    out = [("Floor force raw [N]", t, f), ("Floor impulse [N s]", t, imp)]
                    if len(fw):
                        out.insert(1, (f"Floor force mean over {w * 1000:.3g} us [N]", t, np.interp(t, tw, fw)))
                    return out
                tab("Floor force", floor)
            acc = th.body_acceleration(1000)
            if acc:
                def body_acc(ax):
                    out = []
                    raw, unknown = th.body_acceleration(0), th.cfc_open(1000)
                    for n, (t, a, _v) in acc.items():
                        if n in raw:
                            ax.plot(raw[n][0], raw[n][1], color="#b8c2cc", lw=0.8, label=f"{n} raw")
                            out.append((f"{n} accel unfiltered [g]", t, np.interp(t, raw[n][0], raw[n][1])))
                        k = int(np.argmax(a))
                        from ..results import cfc_tag as _cfc_tag
                        tag = _cfc_tag(t, 1000, short=True)
                        ax.plot(t, a, lw=2, label=f"{n} {tag}" + ("" if n in unknown else
                                                                  f" (peak {a[k]:.4g} g at {t[k]:.3g} ms)"))
                        out.append((f"{n} accel {tag} [g]", t, a))
                    ax.set_xlabel("Time [ms]")
                    ax.set_ylabel("Acceleration [g]")
                    ax.set_title("Whole-body (centre of mass) acceleration, SAE J211 CFC 1000"
                                 + (f"\nThis {'run' if unknown else 'impact'} is too short for the filter: read the "
                                    "unfiltered curve" if short_pulse_note(th) else ""))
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
        try:
            import csv
            with open(p, "w", encoding="utf-8", newline="") as fh:
                # (quoted where a body's name holds a comma)
                csv.writer(fh, lineterminator="\n").writerow(["time_ms"] + [s[0] for s in series])
                t = series[0][1]
                for i in range(len(t)):
                    fh.write(f"{t[i]:.8g}," + ",".join(f"{s[2][i]:.8g}" if i < len(s[2]) else "" for s in series)
                             + "\n")
        except OSError as e:                            # (review 2026-12-24: a crash message)
            from PySide6.QtWidgets import QMessageBox
            QMessageBox.warning(self, "Export CSV", f"The file could not be written:\n{p}\n\n{e}\n\nIs it open in "
                                                    "another program (Excel)? Close it, or choose another name.")
