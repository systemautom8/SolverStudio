"""GUI of the shell study (P1): the Shell Faces panel and the tree summary. Fixtures, loads, material, mesh,
Run and the results are the structural workspace's own."""
from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import QComboBox, QLabel, QPushButton, QSpinBox

from impactstudio.gui.panels import Panel, dspin
from ..modules.shells import study as shs


def summary(st) -> str:
    s = shs.settings(st)
    if s["kind"] == "frame":
        an = shs.ANALYSES.get(s["analysis"], s["analysis"])
        return (f"Frame: every body a beam member, {an}" +
                (f", {int(s['n_modes'])} modes" if s["analysis"] != "static" else ""))
    nf = len(s["faces"])
    t = float(s["t"] or 0)
    an = shs.ANALYSES.get(s["analysis"], s["analysis"])
    return (f"Shell: {nf} face{'s' if nf != 1 else ''}, " + (f"{t:g} mm thick" if t > 0 else "thickness not set")
            + f", {an}" + (f", {int(s['n_modes'])} modes" if s["analysis"] != "static" else ""))


def guess_thickness(ws, faces):
    """t ~ V / A of the picked faces' body (a sheet of constant thickness: exact for a flat plate)."""
    t = ws.tess
    if t is None or not faces:
        return 0.0
    mp = getattr(t, "mass_props", None)
    if mp is None or not len(mp):
        return 0.0
    try:
        fb = np.asarray(t.face_body)
        body = int(fb[fb[:, 0] == int(faces[0]), 1][0])
        row = t.bodies.index(body)
        vol = float(mp[row, 0])
    except Exception:  # noqa: BLE001
        return 0.0
    return shs.thickness_guess(t, faces, vol) if np.isfinite(vol) else 0.0


class ShellPanel(Panel):
    """Pick the faces of ONE side of the thin part; thickness; analysis."""
    wants_faces = True

    def __init__(self, ws):
        super().__init__("Shell Faces", "material", ws)
        s = shs.settings(ws.study)
        k = self.group("Model as")
        self.kind = QComboBox()
        self.kind.addItem("Shell (a thin sheet or wall)", "shell")
        self.kind.addItem("Frame (every body is a beam member)", "frame")
        self.kind.setCurrentIndex(max(self.kind.findData(s["kind"]), 0))
        k.addRow(self.kind)
        g = self.group("Analysis")
        self.analysis = QComboBox()
        for k, v in shs.ANALYSES.items():
            self.analysis.addItem(v, k)
        self.analysis.setCurrentIndex(max(self.analysis.findData(s["analysis"]), 0))
        g.addRow(self.analysis)
        self.modes = QSpinBox()
        self.modes.setRange(1, 50)
        self.modes.setValue(int(s["n_modes"]))
        self.mlab = QLabel("Number of modes")
        g.addRow(self.mlab, self.modes)
        self.analysis.currentIndexChanged.connect(self._vis)
        self.add_faces(s["faces"], "Faces of ONE side of the sheet (they become the shell)")
        h = self.group("Thickness")
        self.thick_group = h.parentWidget()          # the group box (group() returns its form layout)
        self.t = dspin(float(s["t"] or 0.0), 0.0, 1e5, 4, "mm")
        h.addRow("Thickness", self.t)
        b = QPushButton("Measure (volume / area)")
        b.clicked.connect(self._measure)
        h.addRow(b)
        self.ref = QComboBox()
        self.ref.addItem("One side of a solid sheet (shell at mid-surface)", "mid")
        self.ref.addItem("Already the mid-surface (surface model)", "surface")
        self.ref.setCurrentIndex(max(self.ref.findData(s["ref"]), 0))
        h.addRow(self.ref)
        self.note = QLabel("Fixtures and loads: pick faces as for a solid. An end or edge face of the sheet holds or "
                           "loads the shell edge on it; a pressure may be put on either side of the sheet. "
                           "Solvers: CalculiX, Kratos and Elmer (Elmer: no buckling, no self weight).")
        self.note.setWordWrap(True)
        self.body.addWidget(self.note)
        self.fnote = QLabel("Frame: each body's axis, length and cross-section are measured from the CAD (area, "
                            "bending stiffness, torsion constant J); members meet where their axes meet. Fix or "
                            "load a member by picking its end face (acts on the end) or a side face (along it). "
                            "Solvers: Kratos and Elmer; CalculiX too for round bars and pipes (and for buckling).")
        self.fnote.setWordWrap(True)
        self.body.addWidget(self.fnote)
        self.kind.currentIndexChanged.connect(self._vis)
        for cb in (self.kind, self.analysis, self.ref):     # never wider than the pane (texts were cut off)
            cb.setSizeAdjustPolicy(QComboBox.AdjustToMinimumContentsLengthWithIcon)
            cb.setMinimumContentsLength(12)
        b.setToolTip("Thickness = the body's volume / the area of the picked faces (exact for a flat sheet)")
        self.kind.setToolTip("Shell: pick the faces of one side of a thin sheet. Frame: every body becomes a beam "
                             "along its axis, with its cross-section measured from the CAD.")
        self.ref.setToolTip("One side of a solid sheet: the shell is moved half the thickness into the part. "
                            "Already the mid-surface: the faces are used where they are.")
        self._vis()

    def _vis(self, *_):
        on = self.analysis.currentData() != "static"
        self.modes.setVisible(on)
        self.mlab.setVisible(on)
        frame = self.kind.currentData() == "frame"
        for w_ in (self.thick_group, self.note):
            w_.setVisible(not frame)
        if self.faces is not None:
            self.faces.setVisible(not frame)
        self.fnote.setVisible(frame)

    def _measure(self):
        t = guess_thickness(self.main, list(self.faces.faces) if self.faces else [])
        if t > 0:
            self.t.setValue(round(t, 4))
        else:
            from PySide6.QtWidgets import QMessageBox
            QMessageBox.information(self, "SolverStudio", "Pick the shell faces first (the part's volume is needed "
                                                          "too) - or type the thickness.")

    def apply(self):
        if self.kind.currentData() == "frame":
            # the shell picks and thickness are kept (a frame does not use them): switching back to Shell finds them
            # again (review 2026-12-24: OK with Frame threw them away)
            self.main.study.shell = {"kind": "frame", "faces": list(self.faces.faces) if self.faces else [],
                                     "t": float(self.t.value()), "ref": self.ref.currentData(),
                                     "analysis": self.analysis.currentData(), "n_modes": int(self.modes.value())}
            return
        faces = list(self.faces.faces) if self.faces else []
        if not faces:
            raise ValueError("Pick the faces of one side of the sheet.")
        if self.t.value() <= 0:
            raise ValueError("Give the thickness (or press Measure).")
        self.main.study.shell = {"kind": "shell", "faces": faces, "t": float(self.t.value()),
                                 "ref": self.ref.currentData(),
                                 "analysis": self.analysis.currentData(), "n_modes": int(self.modes.value())}
