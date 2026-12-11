"""Measure and Mass Properties - SOLIDWORKS' Tools > Evaluate tools - for any study's 3-D view.

Measure: click points or faces of the model. One point: its coordinates. Two points: their distance and dX, dY, dZ.
One face: its area (and normal, if flat). Two faces: their minimum distance, the distance of their centres and, for
parallel flat faces, the normal distance. A point and a face: the point's distance to the face.

Mass Properties: per body and for the whole model - material density, volume, surface area, mass, centre of mass,
moments of inertia at the centre of mass and the principal moments and axes. The volumes, centres and inertias are
exact (from the CAD kernel, OpenCASCADE); an STL model is integrated from its closed surface instead."""
from __future__ import annotations

import numpy as np
import pyvista as pv
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDialog, QVBoxLayout, QHBoxLayout, QLabel, QRadioButton, QButtonGroup, QPushButton, QTextBrowser, QTableWidget,
    QTableWidgetItem, QAbstractItemView, QHeaderView, QApplication,
)


# ======================================================================= geometry helpers
def face_triangles(surface, face):
    """(N, 3, 3) triangle corners of one CAD face of the drawn model."""
    sel = np.nonzero(np.asarray(surface.cell_data["face"]) == face)[0]
    tri = np.asarray(surface.faces).reshape(-1, 4)[sel, 1:]
    return np.asarray(surface.points)[tri]


def face_info(surface, face):
    """dict(area mm2, centre, normal (unit, or None if the face is not flat), poly (pv.PolyData))."""
    T = face_triangles(surface, face)
    cr = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    a = 0.5 * np.linalg.norm(cr, axis=1)
    area = float(a.sum())
    cen = (T.mean(axis=1) * a[:, None]).sum(axis=0) / max(area, 1e-300)
    n = cr / np.maximum(np.linalg.norm(cr, axis=1), 1e-300)[:, None]
    n0 = (n * a[:, None]).sum(axis=0)
    if np.linalg.norm(n0) < 1e-12:
        n0 = n[0]
    n0 = n0 / np.linalg.norm(n0)
    flat = bool(np.all(np.abs(n @ n0) > 0.99999)) and \
        float(np.abs((T.reshape(-1, 3) - cen) @ n0).max()) < 1e-6 * max(np.sqrt(area), 1e-9)
    faces = np.hstack([np.full((len(T), 1), 3), np.arange(3 * len(T)).reshape(-1, 3)]).ravel()
    poly = pv.PolyData(T.reshape(-1, 3), faces).clean()
    return {"area": area, "centre": cen, "normal": n0 if flat else None, "poly": poly}


def min_distance(a: pv.PolyData, b: pv.PolyData):
    """(distance, point on a, point on b): the minimum distance between two triangulated surfaces (closest point to
    the other surface from every vertex of a once-subdivided copy of each, both ways)."""
    from impactstudio.gui.viewer import _vtk
    vtk = _vtk()
    best = (np.inf, None, None)
    for src, dst, swap in ((a, b, False), (b, a, True)):
        pts = np.asarray(src.subdivide(1, "linear").points) if src.n_cells else np.asarray(src.points)
        loc = vtk.vtkCellLocator()
        loc.SetDataSet(dst)
        loc.BuildLocator()
        cp = [0.0, 0.0, 0.0]
        cid, sub, d2 = vtk.reference(0), vtk.reference(0), vtk.reference(0.0)
        for p in pts:
            loc.FindClosestPoint(p.tolist(), cp, cid, sub, d2)
            d = float(np.sqrt(max(float(d2), 0.0)))
            if d < best[0]:
                q = np.array(cp, float)
                best = (d, q if swap else p.copy(), p.copy() if swap else q)
    return best


def point_face_distance(p, poly: pv.PolyData):
    from impactstudio.gui.viewer import _vtk
    vtk = _vtk()
    loc = vtk.vtkCellLocator()
    loc.SetDataSet(poly)
    loc.BuildLocator()
    cp = [0.0, 0.0, 0.0]
    cid, sub, d2 = vtk.reference(0), vtk.reference(0), vtk.reference(0.0)
    loc.FindClosestPoint(np.asarray(p, float).tolist(), cp, cid, sub, d2)
    return float(np.sqrt(float(d2))), np.array(cp, float)


# ======================================================================= Measure
class MeasureDialog(QDialog):
    """Non-modal Measure window: while it is open, clicks on the 3-D view measure instead of selecting."""

    def __init__(self, parent, viewer):
        super().__init__(parent)
        self.v = viewer
        self.setWindowTitle("Measure")
        # freed when closed (Esc included): a closed one used to stay, holding the study's 3-D view and its surface
        self.setAttribute(Qt.WA_DeleteOnClose)
        self.setModal(False)
        self.resize(430, 360)
        lay = QVBoxLayout(self)
        row = QHBoxLayout()
        self.r_pts = QRadioButton("Points")
        self.r_faces = QRadioButton("Faces")
        self.r_pts.setChecked(True)
        bg = QButtonGroup(self)
        bg.addButton(self.r_pts)
        bg.addButton(self.r_faces)
        row.addWidget(QLabel("Measure between"))
        row.addWidget(self.r_pts)
        row.addWidget(self.r_faces)
        row.addStretch(1)
        lay.addLayout(row)
        self.hint = QLabel()
        self.hint.setWordWrap(True)
        self.hint.setStyleSheet("color:#555;")
        lay.addWidget(self.hint)
        self.out = QTextBrowser()
        lay.addWidget(self.out, 1)
        row2 = QHBoxLayout()
        for text, slot in (("Clear", self.clear), ("Copy", self.copy), ("Close", self.close)):
            b = QPushButton(text)
            b.clicked.connect(slot)
            row2.addWidget(b)
        lay.addLayout(row2)
        self.picks = []                      # [(xyz, face)]
        self.r_pts.toggled.connect(lambda _on: self.clear())
        viewer.sig.measure_picked.connect(self.pick)
        viewer.measure_mode = True
        self.clear()

    def faces_mode(self):
        return self.r_faces.isChecked()

    def clear(self):
        self.picks = []
        self._erase()
        self.v.set_selection([])
        self.hint.setText("Click a face of the model, then a second one." if self.faces_mode() else
                          "Click a point on the model, then a second one - a click near a corner measures from the "
                          "corner exactly. (A third click starts again.)")
        self.out.setHtml("")

    def _erase(self):
        for nm in ("probes_measure_line", "probes_measure_pts", "probes_measure_lbl"):
            if nm in self.v.renderer.actors:
                self.v.remove_actor(nm, reset_camera=False, render=False)
        self.v.render()

    def pick(self, xyz, face):
        if self.faces_mode():
            if face < 0:
                self.hint.setText("That is not a face of the model (results show no faces - measure faces in the "
                                  "set-up view).")
                return
            if len(self.picks) == 2 or any(f == face for _p, f in self.picks):
                self.picks = []
            self.picks.append((np.asarray(xyz, float), int(face)))
            self.v.set_selection([f for _p, f in self.picks])
        else:
            if len(self.picks) == 2:
                self.picks = []
            p, snapped = self.snap(np.asarray(xyz, float))
            self.picks.append((p, -2 if snapped else int(face)))
        self.update_result()

    def snap(self, p):
        """A click close to a corner of the model (a vertex where three or more CAD faces meet) measures from that
        exact corner, as SOLIDWORKS measures vertices; elsewhere the clicked point is used."""
        surf = self.v.surface
        if surf is None or surf.n_points == 0:
            return p, False
        if getattr(self, "_corners_of", None) is not surf:
            tri = np.asarray(surf.faces).reshape(-1, 4)[:, 1:]
            fc = np.repeat(np.asarray(surf.cell_data["face"]), 3)
            pairs = np.unique(np.c_[tri.ravel(), fc], axis=0)
            nodes, counts = np.unique(pairs[:, 0], return_counts=True)
            self._corners = np.asarray(surf.points)[nodes[counts >= 3]]
            self._corners_of = surf
            self._tol = 0.015 * float(np.linalg.norm(np.ptp(np.asarray(surf.points), axis=0)))
        if not len(self._corners):
            return p, False
        d = np.linalg.norm(self._corners - p, axis=1)
        k = int(np.argmin(d))
        return (self._corners[k].copy(), True) if d[k] <= self._tol else (p, False)

    def update_result(self):
        self._erase()
        rows = []
        line = None
        if self.faces_mode():
            infos = [face_info(self.v.surface, f) for _p, f in self.picks]
            for k, (fi, (_p, f)) in enumerate(zip(infos, self.picks)):
                rows.append(f"<b>Face {k + 1}</b> (face {f}): area {fi['area']:.6g} mm²" +
                            (f", flat, normal ({fi['normal'][0]:.4g}, {fi['normal'][1]:.4g}, {fi['normal'][2]:.4g})"
                             if fi["normal"] is not None else ", curved"))
            if len(infos) == 2:
                d, pa, pb = min_distance(infos[0]["poly"], infos[1]["poly"])
                c = infos[1]["centre"] - infos[0]["centre"]
                rows.append(f"<b>Minimum distance {d:.6g} mm</b>")
                rows.append(f"Centre distance {np.linalg.norm(c):.6g} mm (dX {c[0]:.6g}, dY {c[1]:.6g}, dZ {c[2]:.6g})")
                n1, n2 = infos[0]["normal"], infos[1]["normal"]
                if n1 is not None and n2 is not None and abs(float(n1 @ n2)) > 0.99999:
                    rows.append(f"Normal distance (parallel faces) {abs(float(c @ n1)):.6g} mm")
                rows.append(f"Total area {infos[0]['area'] + infos[1]['area']:.6g} mm²")
                line = (pa, pb, d)
        else:
            for k, (p, f) in enumerate(self.picks):
                rows.append(f"<b>Point {k + 1}</b>{' (vertex)' if f == -2 else ''}: X {p[0]:.6g}, Y {p[1]:.6g}, "
                            f"Z {p[2]:.6g} mm")
            if len(self.picks) == 2:
                a, b = self.picks[0][0], self.picks[1][0]
                d = b - a
                rows.append(f"<b>Distance {np.linalg.norm(d):.6g} mm</b>")
                rows.append(f"dX {d[0]:.6g}, dY {d[1]:.6g}, dZ {d[2]:.6g} mm")
                line = (a, b, float(np.linalg.norm(d)))
            if self.picks:
                pts = np.array([p for p, _f in self.picks])
                self.v.add_point_labels(pts, [str(k + 1) for k in range(len(pts))], name="probes_measure_pts",
                                        font_size=12, point_color="#c62828", point_size=10, shape_opacity=0.7,
                                        always_visible=True, reset_camera=False, render=False)
        if line is not None:
            a, b, d = line
            self.v.add_mesh(pv.Line(a, b), color="#c62828", line_width=3, name="probes_measure_line",
                            reset_camera=False, pickable=False)          # "probes..." actors are never cut
            self.v.add_point_labels(np.array([0.5 * (a + b)]), [f"{d:.4g} mm"], name="probes_measure_lbl",
                                    font_size=14, text_color="#c62828", shape_opacity=0.75, show_points=False,
                                    always_visible=True, reset_camera=False, render=False)
        self.out.setHtml("<br>".join(rows))
        self.v.render()
        self.result = rows

    def copy(self):
        QApplication.clipboard().setText(self.out.toPlainText())

    def _leave(self):
        """The 3-D view back to normal picking (once). Closed with Esc the dialog is only hidden (reject() does not
        send a close event): the view used to stay in measure mode, so clicks kept measuring instead of selecting
        faces for the panels (found by tests/gui_abuse_all.py)."""
        if getattr(self, "_left", False):
            return
        self._left = True
        try:
            self.v.measure_mode = False
            try:
                self.v.sig.measure_picked.disconnect(self.pick)
            except (RuntimeError, TypeError):
                pass
            self._erase()
            self.v.set_selection([])
        except RuntimeError:                 # the study (and its view) was closed first
            pass

    def done(self, r):
        self._leave()
        super().done(r)

    def closeEvent(self, e):
        self._leave()
        super().closeEvent(e)


# ======================================================================= Mass Properties
def body_props(md):
    """[(tag, name, volume mm3, centre (3,), inertia at the centre for unit density (3, 3), area mm2)] of every body
    of a mesh / tessellation: exact values when the mesher stored them, else from the closed surface."""
    out = []
    mp = getattr(md, "mass_props", None)
    for k, (tag, name) in enumerate(zip(md.bodies, md.body_names)):
        row = mp[k] if mp is not None and k < len(mp) else None
        if row is not None and np.all(np.isfinite(row)):
            out.append((tag, name, float(row[0]), row[1:4].copy(), row[4:13].reshape(3, 3).copy(), float(row[13])))
            continue
        faces = [f for f, b in np.asarray(md.face_body).reshape(-1, 2) if b == tag]
        T = md.nodes[md.tris[np.isin(md.tri_face, faces)]]
        out.append((tag, name) + surface_props(T))
    return out


def surface_props(T):
    """(volume, centre, inertia at the centre (unit density), area) of a closed triangulated surface (N, 3, 3),
    by tetrahedra from the origin (signed; the result is made positive)."""
    a, b, c = T[:, 0], T[:, 1], T[:, 2]
    v = np.einsum("ij,ij->i", a, np.cross(b, c)) / 6.0
    V = float(v.sum())
    s = 1.0 if V >= 0 else -1.0
    v, V = v * s, abs(V)
    area = float(0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1).sum())
    if V <= 0:
        return 0.0, np.zeros(3), np.zeros((3, 3)), area
    cen = (v[:, None] * (a + b + c) / 4.0).sum(axis=0) / V
    # second moments of each tetrahedron (0, a, b, c): integral x_i x_j dV = v/20 (sum_k p_ki p_kj + (sum p)_i (sum p)_j)
    S = a + b + c
    M = (np.einsum("n,ni,nj->ij", v, a, a) + np.einsum("n,ni,nj->ij", v, b, b) + np.einsum("n,ni,nj->ij", v, c, c)
         + np.einsum("n,ni,nj->ij", v, S, S)) / 20.0
    Mc = M - V * np.outer(cen, cen)                         # about the centre
    inertia = np.trace(Mc) * np.eye(3) - Mc
    return V, cen, inertia, area


class MassPropertiesDialog(QDialog):
    """Mass properties of every body and of the whole model, with the materials applied."""

    def __init__(self, parent, bodies):
        """bodies: [(name, material name, density kg/m3, volume mm3, centre (3,), inertia unit density, area mm2)]"""
        super().__init__(parent)
        self.setWindowTitle("Mass Properties")
        self.setAttribute(Qt.WA_DeleteOnClose)          # freed when closed (a closed one used to stay)
        self.resize(980, 560)
        self.bodies = bodies
        lay = QVBoxLayout(self)
        lay.addWidget(QLabel("<b>Mass properties</b> with the materials applied (output coordinate system: the "
                             "model's; units mm, g)."))
        cols = ["Body", "Material", "Density [kg/m³]", "Volume [mm³]", "Surface area [mm²]", "Mass [g]",
                "Centre of mass X [mm]", "Y [mm]", "Z [mm]"]
        self.tbl = QTableWidget(len(bodies) + (1 if len(bodies) > 1 else 0), len(cols))
        self.tbl.setHorizontalHeaderLabels(cols)
        self.tbl.setEditTriggers(QAbstractItemView.NoEditTriggers)
        self.tbl.setSelectionBehavior(QAbstractItemView.SelectRows)
        self.tbl.verticalHeader().setVisible(False)
        self.rows = []
        for name, mat, rho, V, c, I, A in bodies:
            g = rho * 1e-6                                   # kg/m3 -> g/mm3
            self.rows.append((name, mat, rho, V, A, V * g, c, I * g))
        if len(bodies) > 1:
            tot = self.total()
            self.rows.append(("Whole model", "-", tot[1] / tot[0] * 1e6 if tot[0] else 0.0, tot[0], tot[4], tot[1],
                              tot[2], tot[3]))
        for r, (name, mat, rho, V, A, m, c, I) in enumerate(self.rows):
            vals = [name, mat, f"{rho:.6g}", f"{V:.6g}", f"{A:.6g}", f"{m:.6g}", f"{c[0]:.6g}", f"{c[1]:.6g}",
                    f"{c[2]:.6g}"]
            for k, txt in enumerate(vals):
                it = QTableWidgetItem(txt)
                if k >= 2:
                    it.setTextAlignment(Qt.AlignRight | Qt.AlignVCenter)
                self.tbl.setItem(r, k, it)
        self.tbl.resizeColumnsToContents()
        self.tbl.horizontalHeader().setSectionResizeMode(0, QHeaderView.Stretch)
        lay.addWidget(self.tbl)
        self.detail = QTextBrowser()
        lay.addWidget(self.detail, 1)
        row = QHBoxLayout()
        cp = QPushButton("Copy")
        cp.clicked.connect(lambda: QApplication.clipboard().setText(self.text()))
        cl = QPushButton("Close")
        cl.clicked.connect(self.close)
        row.addStretch(1)
        row.addWidget(cp)
        row.addWidget(cl)
        lay.addLayout(row)
        self.tbl.currentCellChanged.connect(lambda r, *_: self.show_detail(r))
        self.tbl.selectRow(len(self.rows) - 1)
        self.show_detail(len(self.rows) - 1)

    def total(self):
        """(volume, mass g, centre, inertia at the centre g mm2, area) of all bodies together."""
        V = sum(b[3] for b in self.bodies)
        ms = [b[3] * b[2] * 1e-6 for b in self.bodies]
        M = sum(ms)
        if M <= 0:
            return V, 0.0, np.zeros(3), np.zeros((3, 3)), sum(b[6] for b in self.bodies)
        c = sum(m * np.asarray(b[4]) for m, b in zip(ms, self.bodies)) / M
        I = np.zeros((3, 3))
        for m, b in zip(ms, self.bodies):
            d = np.asarray(b[4]) - c
            I += np.asarray(b[5]) * b[2] * 1e-6 + m * (float(d @ d) * np.eye(3) - np.outer(d, d))
        return V, M, c, I, sum(b[6] for b in self.bodies)

    def show_detail(self, r):
        if not (0 <= r < len(self.rows)):
            return
        name, mat, rho, V, A, m, c, I = self.rows[r]
        w, vec = np.linalg.eigh(I)
        rows = [f"<b>{name}</b> - {mat}",
                f"Mass {m:.6g} g ({m / 1000:.6g} kg); volume {V:.6g} mm³ ({V / 1000:.6g} cm³); surface area {A:.6g} mm²",
                f"Centre of mass: X {c[0]:.6g}, Y {c[1]:.6g}, Z {c[2]:.6g} mm",
                "<b>Moments of inertia at the centre of mass</b> (g mm²):",
                f"Lxx {I[0, 0]:.6g} &nbsp; Lxy {I[0, 1]:.6g} &nbsp; Lxz {I[0, 2]:.6g}",
                f"Lyx {I[1, 0]:.6g} &nbsp; Lyy {I[1, 1]:.6g} &nbsp; Lyz {I[1, 2]:.6g}",
                f"Lzx {I[2, 0]:.6g} &nbsp; Lzy {I[2, 1]:.6g} &nbsp; Lzz {I[2, 2]:.6g}",
                "<b>Principal moments</b> (g mm²) and axes:"]
        for k in range(3):
            a = vec[:, k]
            rows.append(f"P{k + 1} {w[k]:.6g} &nbsp; axis ({a[0]:.4g}, {a[1]:.4g}, {a[2]:.4g})")
        rows.append("<span style='color:#555'>Volumes, centres and inertias are exact (CAD kernel) except for STL "
                    "models (integrated from their closed surface). The matrix is the inertia tensor: its "
                    "off-diagonal terms are minus the products of inertia (Lxy = -integral of x y dm).</span>")
        self.detail.setHtml("<br>".join(rows))

    def text(self):
        out = []
        for name, mat, rho, V, A, m, c, I in self.rows:
            out.append(f"{name}\t{mat}\tdensity {rho:.6g} kg/m3\tvolume {V:.6g} mm3\tarea {A:.6g} mm2\tmass {m:.6g} g\t"
                       f"centre {c[0]:.6g}, {c[1]:.6g}, {c[2]:.6g} mm\tIxx {I[0, 0]:.6g} Iyy {I[1, 1]:.6g} "
                       f"Izz {I[2, 2]:.6g} g mm2")
        return "\n".join(out)
