"""Exact triangulated shapes for the illumination benchmarks (no CAD): every shape is a closed solid whose faces get
their own tags, assembled into the arrays a tessellation gives (nodes, tris, tri_face, face_body, bodies)."""
from __future__ import annotations

import numpy as np


class Model:
    def __init__(self):
        self.nodes, self.tris, self.tri_face, self.face_body, self.bodies, self.names = [], [], [], [], [], []
        self.nn = 0
        self.nf = 0
        self.faces = {}          # (body name, face name) -> tag

    def add(self, name, nodes, faces):
        """faces: {face name: (K, 3) triangles into nodes}. Coincident nodes are welded (watertight solid)."""
        b = len(self.bodies) + 1
        self.bodies.append(b)
        self.names.append(name)
        nodes = np.asarray(nodes, float)
        scale = float(np.abs(nodes).max()) or 1.0
        key = np.round(nodes / (scale * 1e-10)).astype(np.int64)
        _u, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
        nodes = nodes[first]
        inv = inv.ravel()
        self.nodes.append(nodes)
        for fname, T in faces.items():
            self.nf += 1
            T = inv[np.asarray(T, np.int64)]
            self.tris.append(T + self.nn)
            self.tri_face.append(np.full(len(T), self.nf, np.int64))
            self.face_body.append((self.nf, b))
            self.faces[(name, fname)] = self.nf
        self.nn += len(nodes)
        return b

    def arrays(self):
        return (np.concatenate(self.nodes), np.concatenate(self.tris), np.concatenate(self.tri_face),
                np.array(self.face_body, np.int64), list(self.bodies), list(self.names))

    def face(self, body, name):
        return self.faces[(body, name)]


def box(m, name, p0, size, n=1, rot_y_deg=0.0, rot_x_deg=0.0):
    """Axis-aligned box p0 .. p0 + size; faces -x, +x, -y, +y, -z, +z, each an n x n grid of quads. rot_y_deg turns
    it about the y axis through its centre, rot_x_deg about the x axis (one of the two)."""
    if rot_y_deg or rot_x_deg:
        tmp = Model()
        box(tmp, "t", p0, size, n)
        N, T, F, _fb, _b, _n = tmp.arrays()
        c = np.asarray(p0, float) + 0.5 * np.asarray(size, float)
        a = np.radians(rot_y_deg or rot_x_deg)
        if rot_y_deg:
            Rm = np.array([[np.cos(a), 0, np.sin(a)], [0, 1, 0], [-np.sin(a), 0, np.cos(a)]])
        else:
            Rm = np.array([[1, 0, 0], [0, np.cos(a), -np.sin(a)], [0, np.sin(a), np.cos(a)]])
        N = (N - c) @ Rm.T + c
        return m.add(name, N, {nm: T[F == k + 1] for k, nm in enumerate(("-x", "+x", "-y", "+y", "-z", "+z"))})
    p0, s = np.asarray(p0, float), np.asarray(size, float)
    nodes, faces = [], {}
    for ax in range(3):
        for side in (0, 1):
            a1, a2 = [k for k in range(3) if k != ax]
            g = np.linspace(0, 1, n + 1)
            U, V = np.meshgrid(g, g, indexing="ij")
            P = np.zeros((n + 1, n + 1, 3))
            P[..., ax] = p0[ax] + side * s[ax]
            P[..., a1] = p0[a1] + U * s[a1]
            P[..., a2] = p0[a2] + V * s[a2]
            base = len(nodes) and sum(len(x) for x in nodes)
            idx = np.arange((n + 1) ** 2).reshape(n + 1, n + 1) + base
            T = []
            for i in range(n):
                for j in range(n):
                    T.append((idx[i, j], idx[i + 1, j], idx[i + 1, j + 1]))
                    T.append((idx[i, j], idx[i + 1, j + 1], idx[i, j + 1]))
            nodes.append(P.reshape(-1, 3))
            faces["-+"[side] + "xyz"[ax]] = T
    return m.add(name, np.concatenate(nodes), faces)


def hollow_box(m, name, p0, inner, wall):
    """Closed room: a box of inner size `inner` with walls `wall` thick (one body, two shells). Inner faces are
    named 'in-x' ... 'in+z', outer faces 'out-x' ..."""
    p0, inner = np.asarray(p0, float), np.asarray(inner, float)
    tmp = Model()
    box(tmp, "o", p0 - wall, inner + 2 * wall)
    box(tmp, "i", p0, inner)
    N, T, F, _fb, _b, _n = tmp.arrays()
    faces = {}
    for k, nm in enumerate(("-x", "+x", "-y", "+y", "-z", "+z")):
        faces["out" + nm] = T[F == k + 1]
        faces["in" + nm] = T[F == k + 7]
    return m.add(name, N, faces)


def _ring_grid(r, n_ang):
    """Points of a polar grid: centre + rings at radii r[1:], n_ang points each; triangles."""
    pts = [(0.0, 0.0)]
    tris = []
    for k in range(1, len(r)):
        for j in range(n_ang):
            a = 2 * np.pi * j / n_ang
            pts.append((r[k] * np.cos(a), r[k] * np.sin(a)))
    for j in range(n_ang):
        tris.append((0, 1 + j, 1 + (j + 1) % n_ang))
    for k in range(1, len(r) - 1):
        b0, b1 = 1 + (k - 1) * n_ang, 1 + k * n_ang
        for j in range(n_ang):
            j1 = (j + 1) % n_ang
            tris.append((b0 + j, b1 + j, b1 + j1))
            tris.append((b0 + j, b1 + j1, b0 + j1))
    return np.array(pts), np.array(tris)


def disc(m, name, centre, radius, thick, n_ang=128, n_r=24):
    """Cylinder (disc) on the z axis through centre, from z0 - thick to z0; faces 'top' (z0), 'bottom', 'side'."""
    c = np.asarray(centre, float)
    r = np.linspace(0, radius, n_r + 1)
    p2, t2 = _ring_grid(r, n_ang)
    n2 = len(p2)
    top = np.c_[p2 + c[:2], np.full(n2, c[2])]
    bot = np.c_[p2 + c[:2], np.full(n2, c[2] - thick)]
    nodes = np.vstack([top, bot])
    rim0 = 1 + (n_r - 1) * n_ang
    side = []
    for j in range(n_ang):
        j1 = (j + 1) % n_ang
        a, b = rim0 + j, rim0 + j1
        side.append((a, b, n2 + b))
        side.append((a, n2 + b, n2 + a))
    return m.add(name, nodes, {"top": t2, "bottom": t2[:, ::-1] + n2, "side": side})


def plano_convex(m, name, R, ct, D, z_vertex, n_ang=256, n_r=200):
    """Plano-convex lens on the z axis: spherical face (radius R) with its vertex at z_vertex facing -z, flat face
    at z_vertex + ct. Faces 'sphere', 'flat', 'edge'. Rings evenly spaced in radius (small facets on the axis)."""
    a = D / 2.0
    r = np.linspace(0, a, n_r + 1)
    p2, t2 = _ring_grid(r, n_ang)
    rr = np.hypot(p2[:, 0], p2[:, 1])
    sag = R - np.sqrt(R * R - rr * rr)
    sph = np.c_[p2, z_vertex + sag]
    flat = np.c_[p2, np.full(len(p2), z_vertex + ct)]
    n2 = len(p2)
    nodes = np.vstack([sph, flat])
    rim0 = 1 + (n_r - 1) * n_ang
    edge = []
    for j in range(n_ang):
        j1 = (j + 1) % n_ang
        p, q = rim0 + j, rim0 + j1
        edge.append((p, q, n2 + q))
        edge.append((p, n2 + q, n2 + p))
    return m.add(name, nodes, {"sphere": t2, "flat": t2[:, ::-1] + n2, "edge": edge})


def paraboloid(m, name, f, r1, r2, thick, n_ang=256, n_r=200):
    """Reflector z = r^2 / (4 f) (focus at (0, 0, f)) between radii r1 and r2, a shell `thick` thick behind the
    mirror face. Faces 'mirror' (inner, concave), 'back', 'hole', 'rim'."""
    r = np.linspace(r1, r2, n_r + 1)
    ang = 2 * np.pi * np.arange(n_ang) / n_ang
    R, A = np.meshgrid(r, ang, indexing="ij")
    X, Y = R * np.cos(A), R * np.sin(A)
    Z = R * R / (4 * f)
    front = np.c_[X.ravel(), Y.ravel(), Z.ravel()]
    back = np.c_[X.ravel(), Y.ravel(), Z.ravel() - thick]
    nodes = np.vstack([front, back])
    nb = len(front)
    idx = np.arange(nb).reshape(n_r + 1, n_ang)
    T = []
    for i in range(n_r):
        for j in range(n_ang):
            j1 = (j + 1) % n_ang
            T.append((idx[i, j], idx[i + 1, j], idx[i + 1, j1]))
            T.append((idx[i, j], idx[i + 1, j1], idx[i, j1]))
    T = np.array(T)
    hole, rim = [], []
    for j in range(n_ang):
        j1 = (j + 1) % n_ang
        a, b = idx[0, j], idx[0, j1]
        hole += [(a, nb + b, b), (a, nb + a, nb + b)]
        a, b = idx[n_r, j], idx[n_r, j1]
        rim += [(a, b, nb + b), (a, nb + b, nb + a)]
    return m.add(name, nodes, {"mirror": T, "back": T[:, ::-1] + nb, "hole": hole, "rim": rim})


def rect_solid_angle(a, b, d):
    """Solid angle of an a x b rectangle seen from a point at distance d on the normal through its centre."""
    return 4.0 * np.arctan(a * b / (4.0 * d * np.sqrt(d * d + (a * a + b * b) / 4.0)))


def _icosphere(level):
    """Unit icosphere: (nodes, triangles) after `level` midpoint subdivisions (20 * 4^level triangles)."""
    t = (1.0 + 5 ** 0.5) / 2.0
    P = [(-1, t, 0), (1, t, 0), (-1, -t, 0), (1, -t, 0), (0, -1, t), (0, 1, t), (0, -1, -t), (0, 1, -t),
         (t, 0, -1), (t, 0, 1), (-t, 0, -1), (-t, 0, 1)]
    P = [np.array(p, float) / np.linalg.norm(p) for p in P]
    F = [(0, 11, 5), (0, 5, 1), (0, 1, 7), (0, 7, 10), (0, 10, 11), (1, 5, 9), (5, 11, 4), (11, 10, 2), (10, 7, 6),
         (7, 1, 8), (3, 9, 4), (3, 4, 2), (3, 2, 6), (3, 6, 8), (3, 8, 9), (4, 9, 5), (2, 4, 11), (6, 2, 10),
         (8, 6, 7), (9, 8, 1)]
    for _ in range(level):
        cache, G = {}, []

        def mid(a, b):
            k = (min(a, b), max(a, b))
            if k not in cache:
                q = P[a] + P[b]
                P.append(q / np.linalg.norm(q))
                cache[k] = len(P) - 1
            return cache[k]
        for a, b, c in F:
            ab, bc, ca = mid(a, b), mid(b, c), mid(c, a)
            G += [(a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca)]
        F = G
    return np.array(P), np.array(F, np.int64)


def sphere_shell(m, name, centre, r_in, r_out, level=4):
    """Hollow sphere (one body, two shells): inner face 'in' (radius r_in), outer face 'out'."""
    P, F = _icosphere(level)
    c = np.asarray(centre, float)
    nodes = np.concatenate([c + r_out * P, c + r_in * P])
    return m.add(name, nodes, {"out": F, "in": F[:, ::-1] + len(P)})


def dome(m, name, centre, R, n_ang=96, n_pol=32):
    """Solid hemisphere on the plane z = centre z, bulging up: faces 'dome' (curved) and 'base' (flat disc)."""
    c = np.asarray(centre, float)
    pts = [c + np.array([0.0, 0.0, R])]
    for k in range(1, n_pol + 1):
        th = 0.5 * np.pi * k / n_pol
        for j in range(n_ang):
            a = 2 * np.pi * j / n_ang
            pts.append(c + R * np.array([np.sin(th) * np.cos(a), np.sin(th) * np.sin(a), np.cos(th)]))
    T = [(0, 1 + j, 1 + (j + 1) % n_ang) for j in range(n_ang)]
    for k in range(1, n_pol):
        b0, b1 = 1 + (k - 1) * n_ang, 1 + k * n_ang
        for j in range(n_ang):
            j1 = (j + 1) % n_ang
            T += [(b0 + j, b1 + j, b1 + j1), (b0 + j, b1 + j1, b0 + j1)]
    eq = 1 + (n_pol - 1) * n_ang
    ci = len(pts)
    pts.append(c.copy())
    B = [(ci, eq + (j + 1) % n_ang, eq + j) for j in range(n_ang)]
    return m.add(name, np.array(pts), {"dome": np.array(T, np.int64), "base": np.array(B, np.int64)})


def tri_solid_angle(p, a, b, c):
    """Solid angle (sr) of triangles a-b-c (arrays (n, 3)) seen from point p: Van Oosterom and Strackee's
    tan(omega / 2) = |a.(b x c)| / (|a||b||c| + (a.b)|c| + (a.c)|b| + (b.c)|a|), with a, b, c relative to p.
    Checked in the curved-target benchmark against Gauss quadrature of the inverse-square law."""
    A, B, C = a - p, b - p, c - p
    la, lb, lc = (np.linalg.norm(X, axis=1) for X in (A, B, C))
    num = np.abs(np.einsum("ij,ij->i", A, np.cross(B, C)))
    den = (la * lb * lc + np.einsum("ij,ij->i", A, B) * lc + np.einsum("ij,ij->i", A, C) * lb
           + np.einsum("ij,ij->i", B, C) * la)
    return 2.0 * np.arctan2(num, den)


def prism(m, name, apex_deg, side, length, base_centre):
    """Triangular glass prism, apex up: cross-section in the x-z plane (isosceles, apex angle apex_deg, the two
    sloping faces `side` long), extruded `length` along y and centred on base_centre (the middle of the base). Faces
    'left' (x < 0), 'right', 'base', 'front' (-y), 'back' (+y)."""
    a = np.radians(apex_deg) / 2.0
    c = np.asarray(base_centre, float)
    h = side * np.cos(a)                 # height of the apex above the base
    w = side * np.sin(a)                 # half base
    tri = [(-w, 0.0), (w, 0.0), (0.0, h)]
    y0, y1 = -length / 2.0, length / 2.0
    P = np.array([c + (x, y, z) for y in (y0, y1) for x, z in tri])
    # nodes: 0 1 2 at y0 (base-left, base-right, apex), 3 4 5 at y1
    faces = {"front": [(0, 1, 2)], "back": [(3, 5, 4)],
             "base": [(0, 3, 4), (0, 4, 1)], "right": [(1, 4, 5), (1, 5, 2)], "left": [(2, 5, 3), (2, 3, 0)]}
    return m.add(name, P, faces)
