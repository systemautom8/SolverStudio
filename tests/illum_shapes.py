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


def box(m, name, p0, size, n=1, rot_y_deg=0.0):
    """Axis-aligned box p0 .. p0 + size; faces -x, +x, -y, +y, -z, +z, each an n x n grid of quads. rot_y_deg turns
    it about the y axis through its centre."""
    if rot_y_deg:
        tmp = Model()
        box(tmp, "t", p0, size, n)
        N, T, F, _fb, _b, _n = tmp.arrays()
        c = np.asarray(p0, float) + 0.5 * np.asarray(size, float)
        a = np.radians(rot_y_deg)
        Rm = np.array([[np.cos(a), 0, np.sin(a)], [0, 1, 0], [-np.sin(a), 0, np.cos(a)]])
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
