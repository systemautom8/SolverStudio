"""3-D view of a flow study: the shared SolverStudio view (geometry, face picking, glyphs, section view) plus the
flow results (cut plots, surface plots, flow trajectories)."""
from __future__ import annotations

import numpy as np

from impactstudio.gui.viewer import (  # noqa: F401 - re-exported for flowstudio modules
    Viewer as _SharedViewer, FACE_COLOR, SEL_COLOR, FIX_COLOR, LOAD_COLOR, VEL_COLOR, _subsample,
)


class Viewer(_SharedViewer):
    def __init__(self, parent=None):
        super().__init__(parent)
        self._ghost_bounds = None

    # ------------------------------------------------------------------ flow results
    def begin_flow(self):
        """Clear for a new flow-results picture, keeping the camera."""
        cam = self.camera_position
        self.clear_actors()
        self.remove_scalar_bar() if self.scalar_bars else None
        self.surface = None
        self.surface_actor = None
        self._glyph_actors = []
        self._sel_actor = None
        self._vol = None
        self._shapes = []
        self._ghost_bounds = None
        return cam

    def add_ghost(self, poly, opacity=0.18):
        """The part, see-through, so cut plots and streamlines inside it stay visible."""
        self.add_mesh(poly, color="#8d99a6", opacity=opacity, pickable=False, smooth_shading=True,
                      name="ghost", reset_camera=False)
        feat = poly.extract_feature_edges(boundary_edges=False, feature_edges=True, manifold_edges=False,
                                          non_manifold_edges=False, feature_angle=35)
        if feat.n_points:
            self.add_mesh(feat, color="#3b424c", line_width=1.2, pickable=False, name="ghost_edges",
                          reset_camera=False)
        self._ghost_bounds = poly.bounds

    def add_field(self, mesh, values, clim, label, unit, name, cmap="jet", show_edges=False, opacity=1.0,
                  bar=True, tubes=False, radius=None, point=False):
        m = mesh.copy()
        if point:
            m.point_data["_v"] = values
        else:
            m.cell_data["_v"] = values
        if tubes and m.n_points:
            if not point:
                m = m.cell_data_to_point_data()
            r = radius or 0.0018 * float(np.linalg.norm(np.ptp(np.array(m.bounds).reshape(3, 2), axis=1)))
            m = m.tube(radius=r, n_sides=8)
        title = f"{label} [{unit}]" if unit else label
        self.add_mesh(m, scalars="_v", cmap=cmap, clim=clim, show_edges=show_edges, edge_color="#333333",
                      line_width=0.3, opacity=opacity, pickable=True, name=name, reset_camera=False,
                      show_scalar_bar=bar, interpolate_before_map=True,
                      scalar_bar_args=dict(title=title, vertical=True, position_x=0.86, position_y=0.12,
                                           height=0.76, width=0.07, n_labels=7, fmt="%.4g",
                                           title_font_size=14, label_font_size=12, color="black"))

    def end_flow(self, cam, reset=False):
        # the section is measured in the part's bounds when the part is shown, else in everything drawn
        b = self._ghost_bounds if self._ghost_bounds is not None else self.bounds
        self._sec_bounds = b if np.all(np.isfinite(np.asarray(b, float))) else None
        if cam is not None and not reset:
            self.camera_position = cam
        else:
            self.view_isometric()
            self.reset_camera()
        if self.section is not None:
            self._apply_section(render=False)
        self.render()
