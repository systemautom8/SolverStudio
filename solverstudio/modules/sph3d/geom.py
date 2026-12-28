"""Geometry of the bodies of a 3-D free-surface study, from the program's tessellation (mm): each body's closed surface
as triangles (STL / OBJ for the engines, metres), and its exact volume, centre and inertia (for floating bodies)."""
from __future__ import annotations

import struct

import numpy as np


# Round faces: facets to the full circle, and the smallest facet as a part of the picking size (1/40 of the model). 72
# facets leave out 0.13 % of a cylinder and about 0.2 % of a sphere. Until 2026-12-25 the window's picking mesh was used
# as it is (at least 12 facets): a cylinder of 80 mm lost 0.9 % of its volume and 1.8 % of its inertia, a small one more.
CURVATURE, MIN_RATIO = 72, 0.05


def load(geometry, workdir):
    """The study's geometry from the CAD model: the surface of every body as triangles, and from the CAD kernel the
    exact volume, centre and inertia of each (tess.mass_props; an STL file has none)."""
    from ...core import mesher
    return mesher.run_mesher(geometry, "tess", 2.0, MIN_RATIO, workdir, curvature=CURVATURE)


def solid(tess, body, density_kg_m3):
    """(mass kg, centre m, inertia about the centre kg m2) of a body as drawn: exact from the CAD kernel, from its
    triangles where there is none (an STL file)."""
    m = getattr(tess, "mass_props", None)
    k = list(tess.bodies).index(body)
    if m is not None and len(m) == len(tess.bodies) and np.isfinite(m[k]).all():
        return m[k, 0] * 1e-9 * density_kg_m3, m[k, 1:4] * 1e-3, m[k, 4:13].reshape(3, 3) * 1e-15 * density_kg_m3
    return mass_props(body_tris(tess, body), density_kg_m3)[:3]


def body_tris(tess, body):
    """(T, 3, 3) triangles of one body's surface, mm, oriented outward."""
    fb = np.asarray(tess.face_body)
    faces = [int(f) for f, b in fb if int(b) == int(body)]
    t = np.asarray(tess.tris)[np.isin(np.asarray(tess.tri_face), faces)][:, :3]
    T = np.asarray(tess.nodes, float)[t]
    # outward: the signed volume of a closed surface is positive with outward normals
    if signed_volume(T) < 0:
        T = T[:, ::-1]
    return T


def signed_volume(T):
    return float(np.einsum("ij,ij->i", T[:, 0], np.cross(T[:, 1], T[:, 2])).sum() / 6.0)


def crossings(T, x, y):
    """Where the upright lines at every (x[i], y[j]) cross the closed surface T: (line number i * len(y) + j, height, +1
    where a line going up enters the body / -1 where it leaves it)."""
    L, Z, S = [], [], []
    A = T[:, 0]
    p, q = T[:, 1] - A, T[:, 2] - A
    d = p[:, 0] * q[:, 1] - p[:, 1] * q[:, 0]                                    # twice the area seen from above
    i0, i1 = (np.searchsorted(x, f(T[:, :, 0], axis=1)) for f in (np.min, np.max))
    j0, j1 = (np.searchsorted(y, f(T[:, :, 1], axis=1)) for f in (np.min, np.max))
    for k in np.nonzero((np.abs(d) > 1e-12) & (i1 > i0) & (j1 > j0))[0]:
        a, b, c = T[k]
        X, Y = np.meshgrid(x[i0[k]:i1[k]], y[j0[k]:j1[k]], indexing="ij")
        u = ((X - a[0]) * (c[1] - a[1]) - (Y - a[1]) * (c[0] - a[0])) / d[k]
        v = ((Y - a[1]) * (b[0] - a[0]) - (X - a[0]) * (b[1] - a[1])) / d[k]
        i, j = np.nonzero((u >= 0) & (v >= 0) & (u + v < 1))
        L.append((i + i0[k]) * len(y) + j + j0[k])
        Z.append(a[2] + u[i, j] * (b[2] - a[2]) + v[i, j] * (c[2] - a[2]))
        S.append(np.full(len(i), -1 if d[k] > 0 else 1))
    if not L:
        return np.zeros(0, np.int64), np.zeros(0), np.zeros(0, np.int64)
    return np.concatenate(L).astype(np.int64), np.concatenate(Z), np.concatenate(S).astype(np.int64)


def contains(T, P):
    """Which of the points P lie inside the closed surface T (parity of the crossings of a ray along +x)."""
    out = np.zeros(len(P), bool)
    a, b, c = T[:, 0], T[:, 1], T[:, 2]
    e1, e2 = b - a, c - a
    d = np.array([1.0, 0.0001234, 0.0002345])
    d = d / np.linalg.norm(d)
    h = np.cross(d, e2)
    det = np.einsum("ij,ij->i", e1, h)
    ok = np.abs(det) > 1e-18
    inv = np.where(ok, 1.0 / np.where(ok, det, 1.0), 0.0)
    # points x every triangle at a time: about 5e6 point-triangle pairs per chunk whatever the CAD (a fixed 400 points
    # peaked at 2.6 GB with 50k triangles, and grew with the triangle count: review 2026-12-24)
    n = max(1, int(5e6 // max(len(T), 1)))
    for k in range(0, len(P), n):
        p = P[k:k + n, None, :]
        s = p - a[None]
        u = np.einsum("nmi,mi->nm", s, h) * inv
        q = np.cross(s, e1[None])
        v = np.einsum("i,nmi->nm", d, q) * inv
        t = np.einsum("nmi,mi->nm", q, e2) * inv
        hit = ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 0)
        out[k:k + n] = (hit.sum(1) % 2) == 1
    return out


def surface_points(T, h):
    """Points on every triangle of T no farther than about h apart."""
    out = [T.reshape(-1, 3)]
    for a, b, c in T:
        n = int(max(np.linalg.norm(b - a), np.linalg.norm(c - a), np.linalg.norm(c - b)) / h) + 1
        if n <= 1:
            continue
        u, v = np.meshgrid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1))
        m = (u + v) <= 1
        out.append(a + np.outer(u[m], b - a) + np.outer(v[m], c - a))
    return np.vstack(out)


def thickness(T, n=400, q=10.0):
    """Wall thickness of a closed body (mm): from points on its surface, the distance inward (against the outward normal)
    to the opposite surface; the q-th percentile over about n points (area weighted), so a thin plate reads its
    thickness and a cube its edge length."""
    rng = np.random.default_rng(0)
    A = 0.5 * np.linalg.norm(np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]), axis=1)
    if A.sum() <= 0:
        return 0.0
    k = rng.choice(len(T), size=min(n, 4 * len(T)), p=A / A.sum())
    u, v = rng.random(len(k)), rng.random(len(k))
    flip = u + v > 1
    u[flip], v[flip] = 1 - u[flip], 1 - v[flip]
    P = T[k, 0] + u[:, None] * (T[k, 1] - T[k, 0]) + v[:, None] * (T[k, 2] - T[k, 0])
    N = np.cross(T[k, 1] - T[k, 0], T[k, 2] - T[k, 0])
    D = -N / np.maximum(np.linalg.norm(N, axis=1), 1e-300)[:, None]                      # inward
    a, e1, e2 = T[:, 0], T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]
    out = np.full(len(P), np.inf)
    for i in range(0, len(P), 50):
        p, d = P[i:i + 50, None, :], D[i:i + 50, None, :]
        h = np.cross(d, e2[None])
        det = np.einsum("nmi,mi->nm", h, e1)
        ok = np.abs(det) > 1e-12
        inv = np.where(ok, 1.0 / np.where(ok, det, 1.0), 0.0)
        s_ = p - a[None]
        uu = np.einsum("nmi,nmi->nm", s_, h) * inv
        qq = np.cross(s_, e1[None])
        vv = np.einsum("nmi,nmi->nm", np.broadcast_to(d, qq.shape), qq) * inv
        tt = np.einsum("nmi,mi->nm", qq, e2) * inv
        hit = ok & (uu >= 0) & (vv >= 0) & (uu + vv <= 1) & (tt > 1e-6 * np.ptp(T))
        out[i:i + 50] = np.where(hit, tt, np.inf).min(1)
    out = out[np.isfinite(out)]
    return float(np.percentile(out, q)) if len(out) else 0.0


def mass_props(T, density_kg_m3):
    """Exact mass (kg), centre (m) and inertia tensor about the centre (kg m2) of the solid bounded by T (mm): the
    tetrahedra from the origin to every triangle (Tonon 2004 / divergence theorem)."""
    X = T * 1e-3
    a, b, c = X[:, 0], X[:, 1], X[:, 2]
    v = np.einsum("ij,ij->i", a, np.cross(b, c)) / 6.0                     # signed tetra volumes
    V = float(v.sum())
    if V <= 0:
        raise ValueError("the body's surface is not closed (no volume): it cannot float")
    cen = (v[:, None] * (a + b + c) / 4.0).sum(0) / V
    # second moments of each tetra (origin, a, b, c): integral of x_i x_j = v/20 (sum p_i p_j + (sum p)_i (sum p)_j)
    S = a + b + c
    C = (v[:, None, None] / 20.0) * (np.einsum("ni,nj->nij", a, a) + np.einsum("ni,nj->nij", b, b) +
                                     np.einsum("ni,nj->nij", c, c) + np.einsum("ni,nj->nij", S, S))
    C = C.sum(0) * density_kg_m3
    m = density_kg_m3 * V
    C = C - m * np.outer(cen, cen)                                        # about the centre
    I = np.trace(C) * np.eye(3) - C
    return m, cen, I, V


def write_stl(path, T_mm):
    """Binary STL in metres."""
    X = np.asarray(T_mm, float) * 1e-3
    n = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
    n = n / np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]
    with open(path, "wb") as fh:
        fh.write(b"SolverStudio body".ljust(80, b" "))
        fh.write(struct.pack("<I", len(X)))
        for k in range(len(X)):
            fh.write(struct.pack("<12fH", *n[k], *X[k, 0], *X[k, 1], *X[k, 2], 0))


def write_obj(path, T_mm, to_engine):
    """Wavefront OBJ in metres, every point through to_engine (the axes of SPlisHSPlasH: y up)."""
    X = to_engine(np.asarray(T_mm, float).reshape(-1, 3) * 1e-3)
    with open(path, "w") as fh:
        fh.write("".join(f"v {x:.9g} {y:.9g} {z:.9g}\n" for x, y, z in X))
        fh.write("".join(f"f {3 * k + 1} {3 * k + 2} {3 * k + 3}\n" for k in range(len(X) // 3)))


def pose(P0, P):
    """Rigid motion (R, t) with P ~ R P0 + t (Kabsch) - a body's pose from its particles or vertices."""
    c0, c = P0.mean(0), P.mean(0)
    H = (P0 - c0).T @ (P - c)
    U, _s, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1.0, 1.0, d]) @ U.T
    return R, c - R @ c0
