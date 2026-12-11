"""Built-in example for the illumination study: an LED spotlight 2 m above a white-painted board, shining down.

    LED        3 x 3 x 1 mm package; its bottom face (at the reflector's focus, 2 m up) gives off 800 lm, Lambertian
    Reflector  parabolic mirror opening downwards, focal length 6 mm, 8 .. 72 mm across, enhanced aluminium
    Lens       plano-convex N-BK7, 24 mm across, R 24.8 mm (f ~ 48 mm), flat side towards the LED
    Board      2.4 x 2.4 m, flat white paint (LRV 92), the target

It goes through the same CAD path as a user's STEP file (Gmsh OpenCASCADE solids -> tessellation). The lamp hangs
above the board so the standard isometric view (from above) looks at the lit side."""
from __future__ import annotations

import numpy as np

from . import illum_model as M

LUMENS = 800.0
HEIGHT = 2000.0          # LED face above the board, mm
CELLS = 100              # map cells across the board (24 mm cells: the spot is a few hundred mm across)
MIRROR = "Enhanced aluminium mirror"
GLASS = "N-BK7 (SCHOTT optical glass)"
PAINT = "Flat white paint (LRV 92)"


def geometry():
    h = HEIGHT
    return {"kind": "parts", "path": "", "scale_to_mm": 1.0, "source": "example",
            "dims": {"parts": [
                {"kind": "box", "name": "LED", "p0": [-1.5, -1.5, h], "size": [3.0, 3.0, 1.0]},
                {"kind": "paraboloid", "name": "Reflector", "focus": [0.0, 0.0, h], "f": 6.0, "r1": 4.0,
                 "r2": 36.0, "thick": 1.5, "dir": -1},
                {"kind": "lens_pcx", "name": "Lens", "axis_xy": [0.0, 0.0], "z_flat": h - 44.0, "R": 24.8,
                 "ct": 5.0, "D": 24.0, "dir": -1},
                {"kind": "box", "name": "Board", "p0": [-1200.0, -1200.0, -20.0], "size": [2400.0, 2400.0, 20.0]},
            ]}}


def _body(tess, name):
    for b, nm in zip(tess.bodies, tess.body_names):
        if nm == name:
            return int(b)
    raise ValueError(f"the example has no body '{name}'")


def _faces(tess, body):
    return sorted({int(f) for f, b in tess.face_body if int(b) == body})


def _nodes_of(tess, f):
    return tess.nodes[np.unique(tess.tris[tess.tri_face == f])]


def apply(st: M.IllumStudy, tess):
    """Fill an empty study with the example's light source, mirror, lens, painted board and target."""
    led, refl, lens, board = (_body(tess, n) for n in ("LED", "Reflector", "Lens", "Board"))
    bottom = min(_faces(tess, led), key=lambda f: _nodes_of(tess, f)[:, 2].mean())
    st.sources = [M.LightSource("LED", "lambert", LUMENS, [bottom])]

    def resid(f):                                     # distance of the face from the mirror paraboloid
        p = _nodes_of(tess, f)
        return float(np.abs(p[:, 2] - (HEIGHT - ((p[:, 0] ** 2 + p[:, 1] ** 2) / 24.0 - 6.0))).mean())
    mirror = min(_faces(tess, refl), key=resid)
    st.mirrors = [M.SurfaceSet("Reflector", "mirror", [mirror], M.MIRRORS[MIRROR][0], MIRROR)]
    st.lenses = [M.Lens("Lens", [lens], GLASS, M.GLASSES[GLASS][0])]
    top = max(_faces(tess, board), key=lambda f: _nodes_of(tess, f)[:, 2].mean())
    st.diffuse = [M.SurfaceSet("Board paint", "diffuse", [top], M.DIFFUSE[PAINT][0], PAINT)]
    st.targets = [M.Target("Board", [top])]
    st.cells = CELLS
    return st
