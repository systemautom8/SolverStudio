"""3-D view: geometry/mesh display, face picking, boundary-condition glyphs,
result contours, and the section view (the same tool in every study type)."""
from __future__ import annotations

import contextlib
import warnings

import os

import numpy as np
import pyvista as pv

try:
    from pyvista.core.errors import PyVistaFutureWarning as _PVFW
except ImportError:  # older/newer layouts
    _PVFW = FutureWarning
warnings.filterwarnings("ignore", category=_PVFW)
from pyvistaqt import QtInteractor
from PySide6.QtCore import Signal, QObject, Qt, QTimer
from PySide6.QtGui import QAction
from PySide6.QtWidgets import (
    QWidget, QHBoxLayout, QVBoxLayout, QLabel, QComboBox, QSlider, QDoubleSpinBox, QCheckBox, QToolButton,
)

FACE_COLOR = "#c9d1da"
SEL_COLOR = "#2d7ff9"
FIX_COLOR = "#2e9d48"
LOAD_COLOR = "#8a3fc4"
VEL_COLOR = "#138a8a"
CAP_COLOR = "#97a6b6"           # the cut face of a section view (setup)

# section planes as SOLIDWORKS names them: Right = YZ (normal X), Top = XZ (normal Y), Front = XY (normal Z)
SECTION_PLANES = (("Right plane (YZ)", 0), ("Top plane (XZ)", 1), ("Front plane (XY)", 2))
# actors the section never cuts: its own cut face, value labels, flow cut plots (they are planes already). Everything
# else - the model, results, fixture / load symbols, floors - is cut, so nothing floats where the model was removed.
_NOCLIP = ("sec_cap", "minmax", "probes", "cut")


def _vtk():
    """The few VTK classes used here, from their own modules. `import vtk` loads every one of VTK's 123 modules: 1.9 s
    the first time, in the window's thread - most of the pause when the first study opened (tests/gui_abuse_all.py)."""
    from types import SimpleNamespace
    from vtkmodules.vtkCommonCore import reference
    from vtkmodules.vtkCommonDataModel import vtkPlane, vtkCellTypes, vtkCellLocator
    from vtkmodules.vtkFiltersGeneral import vtkContourTriangulator
    from vtkmodules.vtkRenderingCore import vtkCellPicker, vtkActor
    return SimpleNamespace(reference=reference, vtkPlane=vtkPlane, vtkCellTypes=vtkCellTypes,
                           vtkCellLocator=vtkCellLocator, vtkContourTriangulator=vtkContourTriangulator,
                           vtkCellPicker=vtkCellPicker, vtkActor=vtkActor)


class _Sig(QObject):
    face_clicked = Signal(int, bool)      # face tag, ctrl held
    point_clicked = Signal(object)        # xyz (results probe)
    section_changed = Signal()            # section view turned on / off or moved
    measure_picked = Signal(object, int)  # xyz, face tag (-1: not a face of the model) - Measure tool


class Viewer(QtInteractor):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.sig = _Sig()
        self.set_background("#e9eef4", top="#ffffff")
        # FXAA, not SSAA: SSAA draws every view at several times its size, about 160 MB more for each open study tab
        # (measured 2026-12-24)
        self.enable_anti_aliasing("fxaa")
        self.add_axes(interactive=False, line_width=2, color="black")
        self.surface = None            # pv.PolyData with cell_data["face"]
        self.surface_actor = None
        self.selectable = False
        self.selected: set[int] = set()
        self.probe_mode = False
        self.measure_mode = False      # Measure tool open: clicks measure instead of selecting
        self._press = None
        self._glyph_actors = []
        self._glyph_n = 0
        self._sel_actor = None
        # section view: None (off) or dict(axis=0..2, frac=0..1, flip=bool); kept across setup and results
        self.section = None
        self._sec_plane = None         # vtkPlane while the section is on
        self._sec_bounds = None        # bounds of the model shown: the section position is measured in them
        self._vol = None               # (volume grid with "_vals", "point"/"cell", look) behind a result picture
        self._face_body = None         # (F, 2) face -> body: one closed cut face per body of an assembly
        self._body_surfs = None        # cache: closed surface of each body
        self._shapes = []              # parametric model: (shape, mesh) of the shapes that get a cut face
        self.cap_error = ""            # why the last cut face could not be built ("" = it was)
        self.pane = None               # the view with its section bar (make_pane)
        self.section_bar = None
        self._section_actions = []
        self._sec_timer = QTimer(self)
        self._sec_timer.setSingleShot(True)
        self._sec_timer.setInterval(25)
        self._sec_timer.timeout.connect(self._apply_section)
        self.iren.add_observer("LeftButtonPressEvent", self._on_press)
        self.iren.add_observer("LeftButtonReleaseEvent", self._on_release)
        vtk = _vtk()
        self._picker = vtk.vtkCellPicker()
        self._picker.SetTolerance(0.0005)

    # ------------------------------------------------------------------ drawing
    def add_mesh(self, mesh, *args, **kwargs):
        """pyvista's add_mesh; while a section view is on, the new actor is cut by it too."""
        actor = super().add_mesh(mesh, *args, **kwargs)
        if self._sec_plane is not None and actor is not None:
            self._clip_actor(actor, kwargs.get("name") or "")
        return actor

    @contextlib.contextmanager
    def _one_render(self):
        """Many actors added as one drawing: pyvista otherwise renders the scene again after every add_mesh (a
        board's 47 shapes: 47 renders per drawing, a window pause of seconds). The caller renders at the end."""
        before = self.suppress_rendering
        self.suppress_rendering = True
        try:
            yield
        finally:
            self.suppress_rendering = before

    # ------------------------------------------------------------------ geometry
    def show_surface(self, nodes, tris, tri_face, edges=False, reset=True, face_body=None):
        faces = np.hstack([np.full((len(tris), 1), 3), tris]).ravel()
        poly = pv.PolyData(np.asarray(nodes, float), faces)
        poly.cell_data["face"] = np.asarray(tri_face)
        self.clear_all()
        self.surface = poly
        self._face_body = None if face_body is None else np.asarray(face_body).reshape(-1, 2)
        self._body_surfs = None
        self.surface_actor = self.add_mesh(poly, color=FACE_COLOR, show_edges=edges, edge_color="#55606e",
                                           line_width=0.5, smooth_shading=not edges, split_sharp_edges=True, pickable=True,
                                           specular=0.3, name="surface")
        feat = poly.extract_feature_edges(boundary_edges=False, feature_edges=True, manifold_edges=False,
                                          non_manifold_edges=False, feature_angle=35)
        if feat.n_points:
            self.add_mesh(feat, color="#2b2f36", line_width=1.5, pickable=False, name="feature_edges")
        if reset:
            self.view_isometric()
            self.reset_camera()
        self._sec_bounds = poly.bounds
        self._refresh_selection()
        if self.section is not None:
            self._apply_section()

    def clear_all(self):
        self.clear_actors()
        self.remove_scalar_bar() if self.scalar_bars else None
        self.surface = None
        self.surface_actor = None
        self._glyph_actors = []
        self._sel_actor = None
        self._vol = None
        self._shapes = []

    def set_selection(self, faces):
        self.selected = set(int(f) for f in faces)
        self._refresh_selection()

    def _refresh_selection(self):
        if self._sel_actor is not None:
            self.remove_actor(self._sel_actor)
            self._sel_actor = None
        if self.surface is None or not self.selected:
            self.render()
            return
        m = np.isin(self.surface.cell_data["face"], list(self.selected))
        if m.any():
            sub = self.surface.extract_cells(np.nonzero(m)[0])
            self._sel_actor = self.add_mesh(sub, color=SEL_COLOR, opacity=0.85, pickable=False,
                                            name="selection", reset_camera=False)
        self.render()

    # ------------------------------------------------------------------ glyphs
    def _add_glyph(self, mesh, **kw):
        self._glyph_n += 1
        a = self.add_mesh(mesh, pickable=False, reset_camera=False, name=f"glyph{self._glyph_n}", **kw)
        self._glyph_actors.append(a)
        return a

    def clear_glyphs(self):
        for a in self._glyph_actors:
            self.remove_actor(a)
        self._glyph_actors = []

    def _scale(self):
        if self.surface is None:
            return 10.0
        b = np.array(self.surface.bounds).reshape(3, 2)
        return float(np.linalg.norm(b[:, 1] - b[:, 0])) / 14.0

    def add_fixture_glyph(self, surf, faces):
        """Held faces as SOLIDWORKS shows them: green arrows square to the face, tips on it, from outside the part."""
        from .symbols import face_arrows
        P, n = face_arrows(surf.nodes, surf.tris, surf.tri_face, faces, getattr(surf, "face_body", None))
        if len(P) == 0:
            return
        s = self._scale()
        arrow = pv.Arrow(start=(-1, 0, 0), direction=(1, 0, 0), tip_length=0.38, tip_radius=0.15, shaft_radius=0.05)
        cloud = pv.PolyData(P)
        cloud["v"] = -n
        self._add_glyph(cloud.glyph(geom=arrow, orient="v", scale=False, factor=s * 0.9), color=FIX_COLOR)

    def add_arrow_glyph(self, pts, direction, color=LOAD_COLOR, inward=False):
        if len(pts) == 0:
            return
        s = self._scale()
        pts = _subsample(pts, 40)
        d = np.asarray(direction, float)
        d = d / (np.linalg.norm(d) or 1)
        starts = pts - d * s * 1.4 if not inward else pts - d * s * 1.4
        arrow = pv.Arrow(start=(0, 0, 0), direction=(1, 0, 0), scale=s * 1.3, tip_length=0.3, shaft_radius=0.05)
        cloud = pv.PolyData(starts)
        cloud["v"] = np.tile(d, (len(starts), 1))
        g = cloud.glyph(geom=arrow, orient="v", scale=False)
        self._add_glyph(g, color=color)

    def add_pressure_glyph(self, centers, normals):
        if len(centers) == 0:
            return
        s = self._scale()
        idx = np.linspace(0, len(centers) - 1, min(len(centers), 40)).astype(int)
        c, n = centers[idx], normals[idx]
        starts = c + n * s * 1.4
        arrow = pv.Arrow(start=(0, 0, 0), direction=(1, 0, 0), scale=s * 1.3, tip_length=0.3, shaft_radius=0.05)
        cloud = pv.PolyData(starts)
        cloud["v"] = -n
        g = cloud.glyph(geom=arrow, orient="v", scale=False)
        self._add_glyph(g, color=LOAD_COLOR)

    def show_preview_line(self, pts, closed=False, color="#c62828", width=4.0):
        """One polyline that replaces the previous one (a panel's live drawing of what its inputs make); no points:
        removed."""
        if pts is None or len(pts) < 2:
            self.remove_actor("preview_line", render=False)
            self.render()
            return
        P = np.asarray(pts, float)
        if closed:
            P = np.vstack([P, P[:1]])
        self.add_mesh(pv.lines_from_points(P), color=color, line_width=width, render_lines_as_tubes=True,
                      pickable=False, reset_camera=False, name="preview_line")
        self.render()

    def add_line_glyph(self, pts, color="#c62828", width=4.0, closed=False):
        """A polyline drawn over the model (e.g. the front of a crack given by its size)."""
        P = np.asarray(pts, float)
        if len(P) < 2:
            return
        if closed:
            P = np.vstack([P, P[:1]])
        self._add_glyph(pv.lines_from_points(P), color=color, line_width=width, render_lines_as_tubes=True)

    def add_gravity_glyph(self, points, g):
        """The direction of gravity: one arrow beside the model (not on it), labelled g."""
        P = np.asarray(points, float)
        g = np.asarray(g, float)
        g = g / (np.linalg.norm(g) or 1.0)
        ctr = 0.5 * (P.max(0) + P.min(0))
        size = float(np.linalg.norm(P.max(0) - P.min(0))) or 1.0
        # beside the part on the viewer's right (seen from the current camera), square to gravity
        cam, foc, up = (np.asarray(x, float) for x in self.camera_position)
        side = np.cross(foc - cam, up)
        side = side - (side @ g) * g
        if np.linalg.norm(side) < 1e-9:
            side = np.cross(g, [1.0, 0.0, 0.0])
            if np.linalg.norm(side) < 0.3:
                side = np.cross(g, [0.0, 1.0, 0.0])
        side /= np.linalg.norm(side)
        half = 0.5 * float(np.ptp(P @ side))
        length = 0.35 * size
        start = ctr + side * (half + 0.18 * size) - g * 0.5 * length
        arrow = pv.Arrow(start=start, direction=g, scale=length, tip_length=0.25, tip_radius=0.09, shaft_radius=0.035)
        self._add_glyph(arrow, color="#e07b16")
        self.add_point_labels(np.array([start - g * 0.06 * size]), ["g"], name="minmax_gravity", font_size=16,
                              text_color="#e07b16", shape_opacity=0.0, show_points=False, always_visible=True,
                              reset_camera=False, render=False)

    def add_floor(self, point, normal):
        if self.surface is not None:
            b = np.array(self.surface.bounds).reshape(3, 2)
        else:
            b = np.array(self.bounds).reshape(3, 2)
            if not np.all(np.isfinite(b)):
                return
        size = float(np.linalg.norm(b[:, 1] - b[:, 0])) * 1.3
        plane = pv.Plane(center=point, direction=normal, i_size=size, j_size=size, i_resolution=8, j_resolution=8)
        self._add_glyph(plane, color="#9aa5b1", opacity=0.45, show_edges=True, edge_color="#6b7682")

    # ------------------------------------------------------------------ picking
    def _on_press(self, obj, ev):
        self._press = self.iren.interactor.GetEventPosition()

    def _on_release(self, obj, ev):
        if self._press is None:
            return
        pos = self.iren.interactor.GetEventPosition()
        moved = abs(pos[0] - self._press[0]) + abs(pos[1] - self._press[1])
        self._press = None
        if moved > 4:
            return
        ctrl = bool(self.iren.interactor.GetControlKey()) or bool(self.iren.interactor.GetShiftKey())
        self._picker.Pick(pos[0], pos[1], 0, self.renderer)
        cid = self._picker.GetCellId()
        if self.measure_mode:
            if cid >= 0:
                face = -1
                if self.surface is not None and self._picker.GetActor() is self.surface_actor:
                    try:
                        face = int(self.surface.cell_data["face"][cid])
                    except (IndexError, KeyError):
                        face = -1
                self.sig.measure_picked.emit(np.array(self._picker.GetPickPosition()), face)
            return
        if self.probe_mode:
            if cid >= 0:
                self.sig.point_clicked.emit(np.array(self._picker.GetPickPosition()))
            return
        if not self.selectable or self.surface is None:
            return
        if cid < 0 or self._picker.GetActor() is not self.surface_actor:     # e.g. a section's cut face
            return
        try:
            face = int(self.surface.cell_data["face"][cid])
        except (IndexError, KeyError):
            return
        self.sig.face_clicked.emit(face, ctrl)

    # ------------------------------------------------------------------ results
    def show_result(self, grid, values, src, label, unit, clim, deform_scale=1.0, show_edges=False,
                    undeformed=False, reset=False, cmap="jet"):
        grid = grid.copy()
        self.deform_scale = float(deform_scale)       # (picking on the drawn shape maps back with it)
        if deform_scale != 1.0 and "Displacement" in grid.point_data:
            d = np.asarray(grid.point_data["Displacement"])
            grid.points = np.asarray(grid.points) + (deform_scale - 1.0) * d
        surf = grid.extract_surface()
        title = f"{label} [{unit}]" if unit and unit != "-" else label
        cam = None if reset else self.camera_position
        self.clear_actors()
        self.remove_scalar_bar() if self.scalar_bars else None
        self.surface = None
        self.surface_actor = None
        self._vol = None
        self._shapes = []
        if values is not None:
            key = "_vals"
            if src == "cell":
                grid.cell_data[key] = values
            else:
                grid.point_data[key] = values
            surf = grid.extract_surface()
            look = dict(cmap=cmap, clim=clim, n_colors=12)
            self.add_mesh(surf, scalars=key, show_edges=show_edges,
                          edge_color="#333333", line_width=0.4, pickable=True,
                          preference=src,
                          scalar_bar_args=dict(title=title, vertical=True, position_x=0.86, position_y=0.12,
                                               height=0.76, width=0.07, n_labels=7, fmt="%.4g",
                                               title_font_size=14, label_font_size=12, color="black"),
                          name="result", **look)
            if _has_solid(grid):                    # a solid: the section shows the field inside it
                self._vol = (grid, src, look)
        else:
            self.add_mesh(surf, color=FACE_COLOR, show_edges=show_edges, name="result")
        if undeformed and "Displacement" in grid.point_data:
            g0 = grid.copy()
            g0.points = np.asarray(grid.points) - deform_scale * np.asarray(grid.point_data["Displacement"])
            self.add_mesh(g0.extract_surface(), style="wireframe", color="#7a8591", opacity=0.25,
                          pickable=False, name="undeformed")
        self._sec_bounds = grid.bounds if grid.n_points else None
        if cam is not None and not reset:
            self.camera_position = cam
        else:
            self.view_isometric()
            self.reset_camera()
        if self.section is not None:
            self._apply_section(render=False)
        self.render()

    # ------------------------------------------------------------------ section view
    def section_plane(self):
        """(origin, normal) of the section plane, or None when the section is off. The normal points into the
        part that stays visible: n . (x - origin) >= 0."""
        if not self.section or self._sec_bounds is None:
            return None
        b = np.asarray(self._sec_bounds, float).reshape(3, 2)
        if not np.all(np.isfinite(b)):
            return None
        ax = int(self.section["axis"])
        o = b.mean(axis=1)
        o[ax] = b[ax, 0] + self.section["frac"] * (b[ax, 1] - b[ax, 0])
        n = np.zeros(3)
        n[ax] = 1.0 if self.section["flip"] else -1.0
        return o, n

    def section_position(self):
        """Position of the plane along its normal axis (mm), and the model's range on that axis."""
        pl = self.section_plane()
        if pl is None:
            return None
        ax = int(self.section["axis"])
        b = np.asarray(self._sec_bounds, float).reshape(3, 2)
        return float(pl[0][ax]), float(b[ax, 0]), float(b[ax, 1])

    def _side_away_from_camera(self, axis, frac):
        """flip value that keeps the half of the model away from the camera, so its cut face faces the viewer."""
        if self._sec_bounds is None:
            return False
        b = np.asarray(self._sec_bounds, float).reshape(3, 2)
        o = b[axis, 0] + frac * (b[axis, 1] - b[axis, 0])
        cam = np.asarray(self.camera_position[0], float)
        return bool(cam[axis] < o)

    def set_section(self, on=None, axis=None, frac=None, flip=None, auto_side=False, defer=False):
        """Turn the section view on / off or move it. auto_side picks the side that faces the camera."""
        if on is False:
            self.section = None
        elif on or self.section is not None:
            cur = dict(self.section or {"axis": 0, "frac": 0.5, "flip": False})
            if axis is not None:
                cur["axis"] = int(axis)
            if frac is not None:
                cur["frac"] = float(min(max(frac, 0.0), 1.0))
            if flip is not None:
                cur["flip"] = bool(flip)
            if auto_side:
                cur["flip"] = self._side_away_from_camera(cur["axis"], cur["frac"])
            self.section = cur
        if defer:
            self._sec_timer.start()
        else:
            self._apply_section()
        self._sync_section_ui()
        self.sig.section_changed.emit()

    def _clip_actor(self, a, name=""):
        vtk = _vtk()
        if not isinstance(a, vtk.vtkActor) or str(name).startswith(_NOCLIP):
            return
        m = a.GetMapper()
        if m is None:
            return
        m.RemoveAllClippingPlanes()
        if self._sec_plane is not None:
            m.AddClippingPlane(self._sec_plane)

    def _apply_section(self, render=True):
        vtk = _vtk()
        self._sec_timer.stop()
        for nm in [n for n in self.renderer.actors if str(n).startswith("sec_cap")]:
            self.remove_actor(nm, reset_camera=False, render=False)
        pl = self.section_plane()
        self._sec_plane = None
        if pl is not None:
            self._sec_plane = vtk.vtkPlane()
            self._sec_plane.SetOrigin(*pl[0])
            self._sec_plane.SetNormal(*pl[1])
        for name, a in list(self.renderer.actors.items()):
            self._clip_actor(a, name)
        self.cap_error = ""
        if pl is not None:
            try:
                with self._one_render():
                    self._add_cap(*pl)
            except Exception as e:  # noqa: BLE001 - no cut face: the section still cuts the model
                self.cap_error = f"{type(e).__name__}: {e}"
        self._sync_section_ui()
        if render:
            self.render()

    def _body_surfaces(self):
        """Closed surface of each body (an assembly's bodies are capped one by one: a face shared by two bodies
        would otherwise split the cut face)."""
        if self._body_surfs is None:
            surf, fb = self.surface, self._face_body
            parts = []
            if fb is not None and len(fb) and len(set(int(b) for b in fb[:, 1])) > 1:
                faces = np.asarray(surf.cell_data["face"])
                for b in sorted(set(int(x) for x in fb[:, 1])):
                    ids = np.nonzero(np.isin(faces, fb[fb[:, 1] == b, 0]))[0]
                    if len(ids):
                        parts.append(surf.extract_cells(ids).extract_surface())
            self._body_surfs = parts or [surf]
        return self._body_surfs

    @staticmethod
    def _cut_face(surf, o, n):
        """(filled cut face, its outline) of a closed surface cut by the plane; (None, None) if it misses."""
        vtk = _vtk()
        s = surf.slice(normal=n, origin=o)
        if s.n_cells == 0:
            return None, None
        ct = vtk.vtkContourTriangulator()
        ct.SetInputData(s)
        ct.Update()
        c = pv.wrap(ct.GetOutput())
        return (c if c.n_cells else None), s

    def _add_cap(self, o, n):
        """The cut face: the result field on the plane (results), each shape's cross-section (parametric models)
        or the solid's cross-section, one per body (CAD set-up)."""
        if self._vol is not None:
            grid, src, look = self._vol
            s = grid.slice(normal=n, origin=o)
            if s.n_cells:
                QtInteractor.add_mesh(self, s, scalars="_vals", preference=src, name="sec_cap", show_scalar_bar=False,
                                      reset_camera=False, pickable=True, **look)
            return
        if self._shapes:
            for k, (shape, mesh) in enumerate(self._shapes):
                style = shape.get("style", {})
                if shape.get("cap") == "field":          # a volume carrying the plotted field
                    sl = mesh.slice(normal=n, origin=o)
                    if sl.n_cells:
                        look = {kk: vv for kk, vv in style.items() if kk in ("scalars", "cmap", "clim", "n_colors",
                                                                             "preference", "log_scale", "rgb")}
                        if look.get("rgb") and look.get("scalars") in sl.point_data:      # colours stay 0-255 bytes
                            sl.point_data[look["scalars"]] = np.clip(np.asarray(sl.point_data[look["scalars"]]),
                                                                     0, 255).astype(np.uint8)
                        QtInteractor.add_mesh(self, sl, name=f"sec_cap_{k}", show_scalar_bar=False,
                                              reset_camera=False, pickable=True, **look)
                        # lines of given values of a field on the cut face, e.g. the melting temperatures
                        iso_key = shape.get("cap_iso_scalars", "T")
                        for j, (val, col) in enumerate(shape.get("cap_iso", ())):
                            arr = np.asarray(sl.point_data[iso_key]) if iso_key in sl.point_data else None
                            if arr is not None and arr.min() < val < arr.max():
                                ln = sl.contour([val], scalars=iso_key)
                                if ln.n_points:
                                    QtInteractor.add_mesh(self, ln, color=col, line_width=3, name=f"sec_cap_iso{k}_{j}",
                                                          pickable=False, reset_camera=False)
                    continue
                cap, lines = self._cut_face(mesh, o, n)
                if cap is not None:
                    QtInteractor.add_mesh(self, cap, color=shape.get("cap_color") or style.get("color") or CAP_COLOR,
                                          name=f"sec_cap_{k}", pickable=True, reset_camera=False, ambient=0.25)
                if lines is not None:
                    QtInteractor.add_mesh(self, lines, color="#2b2f36", line_width=1.4, name=f"sec_cap_e{k}",
                                          pickable=False, reset_camera=False)
            return
        if self.surface is None:
            return
        caps, lines = [], []
        for part in self._body_surfaces():
            c, s = self._cut_face(part, o, n)
            if c is not None:
                caps.append(c)
            if s is not None:
                lines.append(s)
        if caps:
            cap = caps[0] if len(caps) == 1 else caps[0].merge(caps[1:])
            QtInteractor.add_mesh(self, cap, color=CAP_COLOR, name="sec_cap", pickable=True, reset_camera=False,
                                  ambient=0.2)
        if lines:
            edges = lines[0] if len(lines) == 1 else lines[0].merge(lines[1:])
            QtInteractor.add_mesh(self, edges, color="#2b2f36", line_width=1.6, name="sec_cap_edges", pickable=False,
                                  reset_camera=False)

    # ------------------------------------------------------------------ actual view
    PIECE_COLORS = ("#e07b39", "#3b8ed0", "#7bb662", "#c45ab3", "#e3b448", "#5bc0be", "#d1495b", "#8d6ccf")

    def export_3d(self, path):
        """The 3-D scene as shown (shapes, colours, the deformed result) as a glTF file (.gltf with its data inside,
        or .glb) that viewers, browsers and slide tools open. Colour bars and labels are 2-D and stay out."""
        path = str(path)
        if not path.lower().endswith((".gltf", ".glb")):
            path += ".gltf"
        self.export_gltf(path, inline_data=True)
        return path

    def show_debris(self, pts, dia, part, looks):
        """Debris particles at true size: a sphere of the solver's particle diameter at each particle, in the look of
        the part it came from."""
        for n in [n for n in self.renderer.actors if str(n).startswith("debris_")]:
            self.remove_actor(n, render=False)
        if not len(pts):
            return
        ball = pv.Sphere(radius=0.5, theta_resolution=8, phi_resolution=6)
        for k in sorted(set(int(x) for x in part)):
            sel = part == k
            cloud = pv.PolyData(np.asarray(pts, float)[sel])
            cloud.point_data["d"] = np.asarray(dia, float)[sel]
            glyphs = cloud.glyph(geom=ball, scale="d", orient=False)
            look = dict(color=FACE_COLOR, smooth_shading=True, specular=0.4, specular_power=30)
            look.update(looks.get(k, {}))
            look.pop("opacity", None)
            self.add_mesh(glyphs, name=f"debris_{k}", reset_camera=False, pickable=False, **look)

    def drawn_by_processor(self) -> bool:
        """No graphics card draws this window (Mesa's llvmpipe / softpipe, Microsoft's basic drivers)."""
        about = str(self.render_window.ReportCapabilities() or "").lower()
        return any(s in about for s in ("llvmpipe", "softpipe", "swiftshader", "gdi generic", "basic render"))

    def _ensure_studio(self, styles):
        """Image-based lighting for physically based surfaces (metals look like metal, not dark grey)."""
        if getattr(self, "_studio_on", False) or not any(st.get("pbr") for st in styles):
            return
        try:
            if self.drawn_by_processor():
                # the light's tables are integrated with 512 to 1024 samples per point: nothing for a graphics card, 25 s of a
                # window that does not answer where the processor draws (remote desktop, virtual PC; found 2026-12-29)
                lut, pre = self.renderer.GetEnvMapLookupTable(), self.renderer.GetEnvMapPrefiltered()
                lut.SetLUTSize(128)
                lut.SetLUTSamples(64)
                pre.SetPrefilterMaxSamples(32)
            self.set_environment_texture(studio_environment(), is_srgb=True)
            self._studio_on = True
        except Exception:  # noqa: BLE001 - an old GPU without image-based lighting keeps the plain finish
            self._studio_on = True

    def show_parts(self, grid, looks, reset=False, pieces=None):
        """The deformed model as it would look: each part (cell data PART_ID) in its material's look, no colour map.
        looks: {part id: dict(color=..., opacity=..., specular=...)}. pieces: piece id per cell (0 = the part's
        biggest piece, see results.fragments) - pieces that broke off get their own colours. The section view cuts
        each part and fills it."""
        cam = None if reset else self.camera_position
        self.clear_all()
        self.deform_scale = 1.0     # drawn at true scale: a probe click maps back 1:1 (review 2026-12-24: it kept the
                                    # scale of the last colour plot, e.g. x10, and probed another element)
        self._ensure_studio(list(looks.values()))
        pid = np.asarray(grid.cell_data["PART_ID"]) if "PART_ID" in grid.cell_data else np.ones(grid.n_cells, int)
        pc = np.zeros(grid.n_cells, int) if pieces is None else np.asarray(pieces, int)
        n_off = 0
        for k in sorted(set(int(x) for x in pid)):
            for j in sorted(set(int(x) for x in pc[pid == k])):
                sub = grid.extract_cells(np.nonzero((pid == k) & (pc == j))[0])
                surf = sub.extract_surface()
                look = dict(color=FACE_COLOR, smooth_shading=True, specular=0.4, specular_power=30)
                look.update(looks.get(k, {}))
                if j > 0:                                   # a piece that broke off: its own colour
                    look["color"] = self.PIECE_COLORS[n_off % len(self.PIECE_COLORS)]
                    n_off += 1
                name = f"part{k}" if j == 0 else f"part{k}_piece{j}"
                self.add_mesh(surf, name=name, reset_camera=False, pickable=True, split_sharp_edges=True, **look)
                self._shapes.append(({"name": name, "cap": "solid", "style": look,
                                      "cap_color": look.get("color")}, surf))
        self._sec_bounds = grid.bounds if grid.n_points else None
        if cam is not None and not reset:
            self.camera_position = cam
        else:
            self.view_isometric()
            self.reset_camera()
        if self.section is not None:
            self._apply_section(render=False)
        self.render()

    # ------------------------------------------------------------------ parametric models
    def show_shapes(self, shapes, reset=False, camera=None):
        """Draw a model made of shapes (parametric studies). Each shape is a dict: name, mesh (a closed surface or
        a volume), style (add_mesh keywords), cap ("solid": the section fills it with cap_color or its colour;
        "field": the mesh is a volume and the section shows its field; None: not filled), in_bounds (default
        True: counts for the section's position range)."""
        with self._one_render():
            self._draw_shapes(shapes, reset, camera)
        self.render()

    def _draw_shapes(self, shapes, reset, camera):
        cam = None if reset else self.camera_position
        self.clear_all()
        self._ensure_studio([dict(shp.get("style", {})) for shp in shapes])
        bnds = []
        for shp in shapes:
            mesh = shp["mesh"]
            if mesh is None or mesh.n_points == 0:
                continue
            surf = mesh if isinstance(mesh, pv.PolyData) else mesh.extract_surface()
            style = dict(shp.get("style", {}))
            style.setdefault("pickable", False)
            if shp.get("draw", True):                   # draw False: only fills the section's cut face
                self.add_mesh(surf, name=shp["name"], reset_camera=False, **style)
            if shp.get("cap"):
                self._shapes.append((shp, mesh if shp["cap"] == "field" else surf))
            if shp.get("in_bounds", True):
                bnds.append(np.asarray(surf.bounds, float).reshape(3, 2))
        if bnds:
            b = np.stack(bnds)
            self._sec_bounds = (b[:, 0, 0].min(), b[:, 0, 1].max(), b[:, 1, 0].min(), b[:, 1, 1].max(),
                                b[:, 2, 0].min(), b[:, 2, 1].max())
        else:
            self._sec_bounds = None
        if cam is not None:
            self.camera_position = cam
        elif camera is not None:                # (direction from the model to the camera, view-up), then fit
            d, up = (np.asarray(x, float) for x in camera)
            c = np.asarray(self.bounds, float).reshape(3, 2).mean(axis=1) if self._sec_bounds is None else \
                np.asarray(self._sec_bounds, float).reshape(3, 2).mean(axis=1)
            self.camera_position = [tuple(c + d / np.linalg.norm(d)), tuple(c), tuple(up)]
            self.reset_camera()
        else:
            self.view_isometric()
            self.reset_camera()
        if self.section is not None:
            self._apply_section(render=False)

    # ------------------------------------------------------------------ section view: controls
    def make_pane(self):
        """The 3-D view with its section bar above it. Put this (not the view itself) into the window."""
        if self.pane is None:
            w = QWidget()
            lay = QVBoxLayout(w)
            lay.setContentsMargins(0, 0, 0, 0)
            lay.setSpacing(0)
            self.section_bar = SectionBar(self)
            self.section_bar.setVisible(self.section is not None)
            lay.addWidget(self.section_bar)
            lay.addWidget(self, 1)
            self.pane = w
        return self.pane

    def section_action(self, parent):
        """A checkable 'Section View' toolbar / menu action for this view."""
        from .icons import icon
        a = QAction(icon("section"), "Section View", parent)
        a.setCheckable(True)
        a.setChecked(self.section is not None)
        a.setToolTip("Section View: cut the model with a plane to see inside (set-up and results)")
        a.toggled.connect(self._action_toggled)
        self._section_actions.append(a)
        return a

    def _action_toggled(self, on):
        if bool(on) != (self.section is not None):
            self.set_section(on=bool(on), auto_side=bool(on))

    def _sync_section_ui(self):
        on = self.section is not None
        for a in list(self._section_actions):
            try:
                if a.isChecked() != on:
                    a.blockSignals(True)
                    a.setChecked(on)
                    a.blockSignals(False)
            except RuntimeError:                       # its window was closed
                self._section_actions.remove(a)
        if self.section_bar is not None:
            self.section_bar.setVisible(on)
            if on:
                self.section_bar.sync()


class SectionBar(QWidget):
    """Section view controls, shown above the 3-D view while the section is on (the same in every study type)."""

    def __init__(self, viewer: Viewer):
        super().__init__()
        from .icons import icon
        self.v = viewer
        self.setObjectName("SectionBar")
        self.setAttribute(Qt.WA_StyledBackground, True)
        # colours from the palette, so the bar reads well in the app's light theme and in any other
        self.setStyleSheet("#SectionBar{background:palette(alternate-base);border-bottom:1px solid palette(mid);}")
        lay = QHBoxLayout(self)
        lay.setContentsMargins(10, 3, 4, 3)
        t = QLabel("Section View")
        t.setStyleSheet("font-weight:bold;")
        lay.addWidget(t)
        self.plane = QComboBox()
        for text, ax in SECTION_PLANES:
            self.plane.addItem(text, ax)
        self.plane.setToolTip("The plane the model is cut with")
        lay.addWidget(self.plane)
        self.pos = QSlider(Qt.Horizontal)
        self.pos.setRange(0, 1000)
        self.pos.setToolTip("Where the plane cuts the model")
        lay.addWidget(self.pos, 1)
        self.mm = QDoubleSpinBox()
        self.mm.setDecimals(3)
        self.mm.setSuffix(" mm")
        self.mm.setKeyboardTracking(False)
        self.mm.setMinimumWidth(110)
        self.mm.setToolTip("Distance of the plane from the origin, along its normal")
        lay.addWidget(self.mm)
        self.flip = QCheckBox("Flip side")
        self.flip.setToolTip("Show the other half of the model")
        lay.addWidget(self.flip)
        close = QToolButton()
        close.setIcon(icon("cancel"))
        close.setAutoRaise(True)
        close.setToolTip("Close the section view")
        close.clicked.connect(lambda: self.v.set_section(on=False))
        lay.addWidget(close)
        self.plane.currentIndexChanged.connect(
            lambda _i: self.v.set_section(axis=self.plane.currentData(), auto_side=True))
        self.pos.valueChanged.connect(lambda k: self.v.set_section(frac=k / 1000.0, defer=True))
        self.mm.valueChanged.connect(self._mm_changed)
        self.flip.toggled.connect(lambda on: self.v.set_section(flip=on))

    def _mm_changed(self, x):
        p = self.v.section_position()
        if p is None:
            return
        _, lo, hi = p
        if hi > lo:
            self.v.set_section(frac=(x - lo) / (hi - lo))

    def sync(self):
        s = self.v.section
        if not s:
            return
        ws = (self.plane, self.pos, self.mm, self.flip)
        for w in ws:
            w.blockSignals(True)
        try:
            self.plane.setCurrentIndex(max(self.plane.findData(int(s["axis"])), 0))
            self.pos.setValue(int(round(s["frac"] * 1000)))
            self.flip.setChecked(bool(s["flip"]))
            p = self.v.section_position()
            if p is not None:
                x, lo, hi = p
                self.mm.setRange(lo, hi)
                self.mm.setValue(x)
        finally:
            for w in ws:
                w.blockSignals(False)


def material_look(mat: dict) -> dict:
    """How a material looks in the actual view - colour, transparency and a physically based finish (metal or not,
    how rough) lit by a soft studio environment (studio_environment) - from its name and category. A display choice,
    not a physical property."""
    import re
    name = (mat.get("name", "") + " " + mat.get("category", "")).lower()
    # whole words: 'pla' must not match 'Plain Carbon Steel', 'abs' not 'absorber'
    # (colour, opacity, metallic, roughness, phong specular for views that do not use the physically based finish)
    table = ((r"glass", ("#bcdce8", 0.45, 0.0, 0.05, 0.6)), (r"polycarbonate|\(pc\)", ("#d7e6f0", 0.6, 0.0, 0.1, 0.5)),
             (r"\bpetg\b", ("#d9eef0", 0.7, 0.0, 0.1, 0.5)), (r"\babs\b", ("#e9e4d4", 1.0, 0.0, 0.55, 0.15)),
             (r"nylon|polyamide", ("#efeadb", 1.0, 0.0, 0.6, 0.15)), (r"acetal|\bpom\b", ("#f0efe9", 1.0, 0.0, 0.45, 0.2)),
             (r"\bpla\b", ("#e6e6e6", 1.0, 0.0, 0.5, 0.15)), (r"plastic|polymer", ("#e8e6e0", 1.0, 0.0, 0.55, 0.15)),
             (r"brass|bronze", ("#c9a64b", 1.0, 1.0, 0.35, 0.7)), (r"copper", ("#c27a3e", 1.0, 1.0, 0.35, 0.7)),
             (r"titanium", ("#a5a39b", 1.0, 1.0, 0.45, 0.6)), (r"magnesium", ("#b5b7b3", 1.0, 1.0, 0.5, 0.5)),
             (r"alumin", ("#c4c9ce", 1.0, 1.0, 0.35, 0.6)), (r"stainless", ("#a3aab1", 1.0, 1.0, 0.3, 0.7)),
             (r"steel|\biron\b", ("#8f979f", 1.0, 1.0, 0.45, 0.6)))
    col, op, metal, rough, spec = "#a7afb8", 1.0, 0.5, 0.5, 0.5
    for key, look in table:
        if re.search(key, name):
            col, op, metal, rough, spec = look
            break
    out = dict(color=col, pbr=True, metallic=metal, roughness=rough, specular=spec, specular_power=40,
               smooth_shading=True)
    if op < 1.0:
        out["opacity"] = op
    return out


_STUDIO = {}


def studio_environment():
    """A soft photo-studio surrounding for the physically based finish (metals reflect it): bright ceiling, mid-grey
    walls with two light panels, darker floor - generated here once (six 128 px images), no download."""
    if "tex" in _STUDIO:
        return _STUDIO["tex"]
    import tempfile
    from PIL import Image
    folder = os.path.join(tempfile.gettempdir(), "solverstudio_studio_env_v1")
    os.makedirs(folder, exist_ok=True)
    n = 128
    u = (np.arange(n) + 0.5) / n * 2 - 1
    U, V = np.meshgrid(u, -u)

    def face(x, y, z):
        r = np.sqrt(x * x + y * y + z * z)
        yy = y / r
        base = 0.55 + 0.35 * np.clip(yy, -1, 1)
        for cx, cz, s_, k in ((0.7, 0.7, 0.35, 0.6), (-0.8, 0.3, 0.45, 0.35)):
            d2 = (x / r - cx) ** 2 + (z / r - cz) ** 2 + (yy - 0.2) ** 2
            base = base + k * np.exp(-d2 / (2 * s_ * s_))
        img = np.clip(base, 0, 1)
        return (np.stack([img * 0.98, img * 0.99, img], axis=-1) * 255).astype(np.uint8)
    one = np.ones_like(U)
    faces = (("posx", (one, V, -U)), ("negx", (-one, V, U)), ("posy", (U, one, -V)), ("negy", (U, -one, V)),
             ("posz", (U, V, one)), ("negz", (-U, V, -one)))
    paths = []
    for k, d in faces:
        fp = os.path.join(folder, k + ".png")
        if not os.path.exists(fp):
            Image.fromarray(face(*d)).save(fp)
        paths.append(fp)
    _STUDIO["tex"] = pv.cubemap_from_filenames(paths)
    return _STUDIO["tex"]


def is_plastic(mat: dict) -> bool:
    """A polymer (by name or category): it chars and decomposes long before it could glow."""
    import re
    name = (mat.get("name", "") + " " + mat.get("category", "")).lower()
    return bool(re.search(r"plastic|polymer|polycarbonate|\(pc\)|\bpetg\b|\babs\b|nylon|polyamide|acetal|\bpom\b|"
                          r"\bpla\b|polyeth|polyprop|\bpvc\b|\bptfe\b|\bpeek\b|rubber|epoxy", name))


# Black-body colour (hue only) in sRGB, 500-2400 degC: Planck's law -> CIE 1931 2-degree observer -> linear sRGB scaled
# to its largest channel -> sRGB encoding. Computed with colour-science 0.4.6 on 2026-12-10 (not a runtime dependency).
GLOW = np.array([
    (500, 1.0, 0.0, 0.0), (600, 1.0, 0.0, 0.0), (700, 1.0, 0.031, 0.0), (800, 1.0, 0.177, 0.0),
    (900, 1.0, 0.25, 0.0), (1000, 1.0, 0.305, 0.0), (1100, 1.0, 0.351, 0.0), (1200, 1.0, 0.391, 0.0),
    (1300, 1.0, 0.426, 0.0), (1400, 1.0, 0.457, 0.0), (1500, 1.0, 0.486, 0.0), (1600, 1.0, 0.513, 0.0),
    (1700, 1.0, 0.537, 0.069), (1800, 1.0, 0.56, 0.128), (1900, 1.0, 0.582, 0.173), (2000, 1.0, 0.602, 0.212),
    (2100, 1.0, 0.621, 0.247), (2200, 1.0, 0.639, 0.28), (2300, 1.0, 0.656, 0.311), (2400, 1.0, 0.672, 0.34)])
DRAPER_C = 525.0        # the Draper point: hot solids start to glow visibly (798 K; Draper 1847)


def glow_colors(base, T) -> np.ndarray:
    """(N, 3) uint8 colours of a surface of colour `base` at temperatures T (degC): its own colour up to the Draper
    point, then glowing in the black-body hue (GLOW) - dull red at 525 degC, full orange near 1000 degC, paling toward
    white above 1300 degC. The hue is physical; how fast the glow outshines the surface is a display choice."""
    T = np.asarray(T, float).reshape(-1)
    b = np.asarray(pv.Color(base).float_rgb, float)
    hue = np.stack([np.interp(T, GLOW[:, 0], GLOW[:, k]) for k in (1, 2, 3)], axis=1)
    x = np.clip((T - DRAPER_C) / (1000.0 - DRAPER_C), 0.0, 1.0)
    w = (x * x * (3.0 - 2.0 * x))[:, None]
    c = b[None, :] * (1.0 - w) + hue * w
    c = c + (1.0 - c) * np.clip((T - 1300.0) / 1000.0, 0.0, 0.6)[:, None]
    return np.round(np.clip(c, 0.0, 1.0) * 255.0).astype(np.uint8)


def _has_solid(grid) -> bool:
    """True when the grid has 3-D cells (tets, bricks, ...), i.e. an inside a section can show."""
    vtk = _vtk()
    ct = getattr(grid, "celltypes", None)
    if ct is None or not len(ct):
        return False
    return any(vtk.vtkCellTypes.GetDimension(int(t)) == 3 for t in np.unique(np.asarray(ct)))


def _subsample(pts, n):
    pts = np.asarray(pts, float)
    if len(pts) <= n:
        return pts
    idx = np.linspace(0, len(pts) - 1, n).astype(int)
    return pts[idx]
