"""Radiation between the faces of a model made of boxes: how much of what a face sends out reaches each other face and
how much the room, and the exchange that follows for grey, diffuse faces (research section 18).

Until 2026-12-25 every face radiated to the room as if nothing stood in front of it: a black sink with 7 fins 15 mm high
on a 30 x 30 mm base gave off 2.8 times what it can (exact solution in tests/bench_electronics_ref.py R6).

view_factors: rays with the cosine distribution of a diffuse face, started evenly over the face (a fixed Sobol sequence,
    so the same model always gives the same numbers) and followed to the first box they hit.
exchange: from the view factors to the exchange areas G [mm^2] with heat i -> j = sigma G_ij (T_i^4 - T_j^4): emission,
    all reflections, and faces that only pass on what they get (emissivity 0).
"""
from __future__ import annotations

import numpy as np

SEED = 20261225
RAYS, RAYS_ALL = 4096, 1 << 20          # rays per face; and for all faces together (many fins: fewer rays per face)


def _sample(n, dim):
    from scipy.stats import qmc
    return qmc.Sobol(d=dim, scramble=True, seed=SEED).random(n)


def _start(face, u):
    """Start points (n, 3) and directions (n, 3) of the rays of a face: {"axis", "sign", "plane", "rects": (m, 4)}."""
    ax, sg = face["axis"], face["sign"]
    o = [a for a in range(3) if a != ax]
    r = np.asarray(face["rects"], float)
    area = (r[:, 1] - r[:, 0]) * (r[:, 3] - r[:, 2])
    cum = np.cumsum(area) / area.sum()
    k = np.minimum(np.searchsorted(cum, u[:, 0], side="right"), len(r) - 1)
    lo = np.concatenate([[0.0], cum[:-1]])[k]
    s = np.clip((u[:, 0] - lo) / (cum[k] - lo), 0.0, 1.0)       # the rest of the number places it along the piece
    P = np.empty((len(u), 3))
    P[:, ax] = face["plane"]
    P[:, o[0]] = r[k, 0] + s * (r[k, 1] - r[k, 0])
    P[:, o[1]] = r[k, 2] + u[:, 1] * (r[k, 3] - r[k, 2])
    # cosine law: the square of the sine evenly spread
    sin, phi = np.sqrt(u[:, 2]), 2.0 * np.pi * u[:, 3]
    D = np.empty((len(u), 3))
    D[:, ax] = sg * np.sqrt(np.maximum(1.0 - u[:, 2], 1e-12))
    D[:, o[0]], D[:, o[1]] = sin * np.cos(phi), sin * np.sin(phi)
    return P, np.where(np.abs(D) < 1e-12, 1e-12, D)


def _first_hit(P, D, lo, hi):
    """(box index or -1, side code 0..5, hit point) of the first box every ray meets. A box that touches the face where
    the ray starts is met at once (two packages side by side); the box the ray leaves lies behind it."""
    box, side = np.full(len(P), -1), np.zeros(len(P), np.int64)
    X = P.copy()
    size = max(int(4e5 // max(len(lo), 1)), 1)
    for a in range(0, len(P), size):
        p, d = P[a:a + size, None, :], D[a:a + size, None, :]
        t1, t2 = (lo[None] - p) / d, (hi[None] - p) / d
        near = np.minimum(t1, t2)
        tn, tf = near.max(2), np.maximum(t1, t2).min(2)
        tn = np.where((tn < tf) & (tn > -1e-7) & (tf > 1e-6), np.maximum(tn, 0.0), np.inf)
        b = tn.argmin(1)
        i = np.arange(len(b))
        hit = np.isfinite(tn[i, b])
        ax = near[i, b].argmax(1)
        box[a:a + size] = np.where(hit, b, -1)
        side[a:a + size] = 2 * ax + (d[i, 0, ax] < 0)                    # met from above: its upper side
        X[a:a + size] = p[:, 0] + d[:, 0] * np.where(hit, tn[i, b], 0.0)[:, None]
    return box, side, X


def view_factors(faces, boxes, rays=None):
    """faces: [{"axis", "sign", "plane" mm, "rects": (m, 4) u0 u1 v0 v1 in the other two axes, in axis order}];
    boxes: [(lo, hi)] everything that stands in the way. Returns (F, area mm^2): F[i, j] = the share of what face i
    sends out that reaches face j; the rest, 1 - sum_j, goes to the room."""
    n = len(faces)
    lo, hi = (np.array([np.asarray(b[k], float) for b in boxes]).reshape(-1, 3) for k in (0, 1))
    A = np.array([float(((r[:, 1] - r[:, 0]) * (r[:, 3] - r[:, 2])).sum())
                  for r in (np.asarray(f["rects"], float) for f in faces)])
    if rays is None:
        rays = RAYS
        while rays * n > RAYS_ALL and rays > 256:
            rays //= 2
    u = _sample(rays, 4)
    # the faces by their plane: which of them a hit point lies on
    planes = {}
    for j, f in enumerate(faces):
        planes.setdefault((2 * f["axis"] + (f["sign"] > 0), round(float(f["plane"]), 6)), []).append(j)
    X = np.zeros((n, n))                                    # A_i F_ij as counted from face i
    for i, f in enumerate(faces):
        P, D = _start(f, u)
        box, side, H = _first_hit(P, D, lo, hi)
        for s in range(6):
            on = np.nonzero((box >= 0) & (side == s))[0]
            if not len(on):
                continue
            ax = s // 2
            o = [a for a in range(3) if a != ax]
            pl = np.where(s % 2, hi[box[on], ax], lo[box[on], ax])
            for v in np.unique(np.round(pl, 6)):
                h = on[np.abs(pl - v) < 1e-5]
                for j in planes.get((s, float(v)), ()):
                    r = np.asarray(faces[j]["rects"], float)
                    a, b = H[h, o[0]][:, None], H[h, o[1]][:, None]
                    m = ((a >= r[None, :, 0]) & (a < r[None, :, 1]) & (b >= r[None, :, 2]) & (b < r[None, :, 3])).any(1)
                    X[i, j] += m.sum() * A[i] / rays
    # A_i F_ij = A_j F_ji holds exactly: the two counts are joined, the smaller face's (less scatter) with more weight
    w = A[None, :] / (A[:, None] + A[None, :])
    X = X * w + X.T * w.T
    np.fill_diagonal(X, 0.0)                                # a flat face does not see itself
    return X / A[:, None], A


def exchange(F, A, eps):
    """Exchange areas of grey, diffuse faces in a black room: (G (n, n), G_room (n,)) mm^2, heat from face i to face j =
    sigma G_ij (T_i^4 - T_j^4), to the room sigma G_room,i (T_i^4 - T_room^4) (T in kelvin)."""
    F, A, e = np.asarray(F, float), np.asarray(A, float), np.asarray(eps, float)
    n = len(A)
    room = np.maximum(1.0 - F.sum(1), 0.0)
    R = np.linalg.inv(np.eye(n) - (1.0 - e)[:, None] * F)   # leaving radiation J = R (e E + (1 - e) F_room E_room)
    G = (A * e)[:, None] * (F @ R) * e[None, :]
    Gr = A * e * (room + F @ (R @ ((1.0 - e) * room)))
    G = 0.5 * (G + G.T)
    np.fill_diagonal(G, 0.0)
    return G, Gr
