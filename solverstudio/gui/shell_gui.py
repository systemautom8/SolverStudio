"""GUI of the shell study (P1): the Shell Faces panel and the tree summary. Fixtures, loads, material, mesh,
Run and the results are the structural workspace's own."""
from __future__ import annotations

import numpy as np
from PySide6.QtWidgets import QComboBox, QLabel, QPushButton, QSpinBox

from impactstudio.gui.panels import Panel, dspin
from ..modules.shells import study as shs


def summary(st) -> str:
    s = shs.settings(st)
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
        self.t = dspin(float(s["t"] or 0.0), 0.0, 1e5, 4, "mm")
        h.addRow("Thickness", self.t)
        b = QPushButton("Measure from the part (volume / area of the picked faces)")
        b.clicked.connect(self._measure)
        h.addRow(b)
        self.ref = QComboBox()
        self.ref.addItem("The faces are one side of a solid sheet: move the shell to the mid-surface", "mid")
        self.ref.addItem("The faces are the mid-surface already (a surface model)", "surface")
        self.ref.setCurrentIndex(max(self.ref.findData(s["ref"]), 0))
        h.addRow(self.ref)
        self.note = QLabel("Fixtures and loads: pick faces as for a solid. An end or edge face of the sheet holds or "
                           "loads the shell edge on it; a pressure may be put on either side of the sheet. "
                           "Solvers: CalculiX, Kratos and Elmer (Elmer: no buckling, no self weight).")
        self.note.setWordWrap(True)
        self.body.addWidget(self.note)
        self._vis()

    def _vis(self, *_):
        on = self.analysis.currentData() != "static"
        self.modes.setVisible(on)
        self.mlab.setVisible(on)

    def _measure(self):
        t = guess_thickness(self.main, list(self.faces.faces) if self.faces else [])
        if t > 0:
            self.t.setValue(round(t, 4))
        else:
            from PySide6.QtWidgets import QMessageBox
            QMessageBox.information(self, "SolverStudio", "Pick the shell faces first (the part's volume is needed "
                                                          "too) - or type the thickness.")

    def apply(self):
        faces = list(self.faces.faces) if self.faces else []
        if not faces:
            raise ValueError("Pick the faces of one side of the sheet.")
        if self.t.value() <= 0:
            raise ValueError("Give the thickness (or press Measure).")
        self.main.study.shell = {"faces": faces, "t": float(self.t.value()), "ref": self.ref.currentData(),
                                 "analysis": self.analysis.currentData(), "n_modes": int(self.modes.value())}
