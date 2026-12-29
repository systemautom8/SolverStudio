"""The particles a 3-D free-surface study starts from, placed by the CAD geometry - the same for both engines.

A particle stands for a cube of water, or of a solid, one spacing wide. So the particles of a solid belong half a
spacing inside its faces and those of the water half a spacing inside the water's: across a wall they are one spacing
apart, with the CAD face in the middle.

Until 2026-12-25 each engine placed its own. DualSPHysics' GenCase drew the surface of every body on its grid: the first
layer of a solid lay ON the CAD face (or up to half a spacing outside it), so every solid was about half a spacing too
big all round and a floating box rode high; SPlisHSPlasH left a gap of 1.5 spacings between water and solids, so the
water of a 300 mm tank was 21 % short at 10 mm spacing and 11 % short at 5 mm.

Every body gets a grid of its own whose planes fit its faces, the wet ones first (offsets()). Where a face does not fit
the grid of the water, a water particle closer than half a spacing to the solid is left out; then the uppermost layer is
topped up, or thinned out, evenly until the number of particles comes to the volume of the CAD water (_level_off()): a
depth of 12.5 spacings is 12 full layers and one half full, which sinks in within the first moments of the run.
Lengths in mm.
"""
from __future__ import annotations

import numpy as np

from . import geom

NEAR = 0.49                              # x dp: the nearest a water particle may start to a solid's surface (half a
#                                          spacing, less a little for the rounding of a face that fits exactly)


def planes(T):
    """The flat faces of the closed surface T that are square to an axis: [(axis, position, area, middle points of up to
    50 of the triangles, outward direction +1 / -1)], one entry per plane and side."""
    n = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    a = np.linalg.norm(n, axis=1)
    n = n / np.maximum(a, 1e-300)[:, None]
    size = float(np.ptp(T.reshape(-1, 3), axis=0).max())
    out = []
    for k in range(3):
        for side in (1, -1):
            f = np.nonzero(side * n[:, k] > 1 - 1e-6)[0]
            p = T[f, :, k].mean(1)
            o = np.argsort(p)
            f, p = f[o], p[o]
            for q in np.split(np.arange(len(p)), np.nonzero(np.diff(p) > 1e-6 * size)[0] + 1) if len(p) else []:
                some = f[q[np.unique(np.linspace(0, len(q) - 1, 50).astype(int))]]
                out.append((k, float(p[q].mean()), 0.5 * float(a[f[q]].sum()), T[some].mean(1), side))
    return out


def offsets(T, dp, others=()):
    """Where the grid of the body T (one or several closed surfaces) starts, per axis: its planes of particles lie as
    near as they can to half a spacing inside the flat faces. Faces that touch one of `others` (the water for a solid,
    the solids for the water) count a hundred times: there the position matters."""
    P = T.reshape(-1, 3)
    lo, hi = P.min(0), P.max(0)
    s, total = np.zeros(3, complex), np.zeros(3)
    for k, p, area, mid, side in planes(T):
        q = mid.copy()
        q[:, k] += side * 0.5 * dp                                               # just outside the face
        wet = np.zeros(len(q), bool)
        for B in others:
            b = B.reshape(-1, 3)
            near = ((q > b.min(0)) & (q < b.max(0))).all(1)
            if near.any():
                wet[near] |= geom.contains(B, q[near])
        w = area * (0.01 + wet.mean())
        s[k] += w * np.exp(2j * np.pi * p / dp)                                  # the mean of positions on a circle
        total[k] += w
    out = np.empty(3)
    for k in range(3):
        if abs(s[k]) > 1e-3 * total[k]:
            out[k] = (np.angle(s[k]) / (2 * np.pi) + 0.5) * dp
        else:                                    # no flat face, or two that want the opposite: planes in the middle
            n = max(1, int(np.floor((hi[k] - lo[k]) / dp + 0.5)))
            out[k] = 0.5 * (lo[k] + hi[k]) - 0.5 * (n - 1) * dp
    return out


def inside(T, dp, start):
    """The points of the grid start + (i, j, k) dp inside the closed surface T. (Of two faces that lie exactly on planes
    of the grid the lower counts as inside, the upper as outside: a body n spacings wide always gets n planes.)"""
    P = T.reshape(-1, 3)
    lo, hi = P.min(0), P.max(0)
    ax = [np.arange(np.ceil((lo[k] - start[k]) / dp - 1e-6), np.floor((hi[k] - start[k]) / dp + 1e-6) + 1) * dp
          + start[k] for k in range(3)]
    if min(len(a) for a in ax) == 0:
        return np.zeros((0, 3))
    # (the lines a hair off the grid: one exactly on the edge between two triangles meets both of them or none)
    line, z, up = geom.crossings(T, ax[0] + 1.234e-5 * dp, ax[1] + 2.345e-5 * dp)
    total = np.bincount(line, up, len(ax[0]) * len(ax[1]))
    for b in np.nonzero(total)[0]:                                               # it met an edge all the same: again
        for e in (3.1e-5, 5.3e-5, 7.7e-5, 9.1e-5):
            _l, zb, ub = geom.crossings(T, ax[0][[b // len(ax[1])]] + e * dp, ax[1][[b % len(ax[1])]] + 1.7 * e * dp)
            if ub.sum() == 0:
                break
        else:
            raise ValueError("the surface of a body is not closed: its inside cannot be found")
        keep = line != b
        line, z, up = np.r_[line[keep], np.full(len(zb), b)], np.r_[z[keep], zb], np.r_[up[keep], ub]
    if not len(line):
        return np.zeros((0, 3))
    o = np.lexsort((z, line))
    line, z, depth = line[o], z[o], np.cumsum(up[o])                             # (every line ends at 0)
    go = np.nonzero((depth[:-1] > 0) & (line[:-1] == line[1:]))[0]               # the stretches inside the body
    k0 = np.ceil((z[go] - start[2]) / dp - 3.456e-5).astype(np.int64)
    n = np.maximum(np.ceil((z[go + 1] - start[2]) / dp - 3.456e-5).astype(np.int64) - k0, 0)
    first = np.cumsum(n) - n
    k = np.repeat(k0 - first, n) + np.arange(n.sum())
    xy = np.repeat(line[go], n)
    return np.column_stack([ax[0][xy // len(ax[1])], ax[1][xy % len(ax[1])], start[2] + k * dp])


def _key(X, start, dp):
    return np.round((X - start) / dp).astype(np.int64) @ np.array([1, 1 << 21, 1 << 42])


def _clear(X, start, solids, dp):
    """Which of the points X of the grid are in no solid and not too near to one."""
    from scipy.spatial import cKDTree
    ok = np.ones(len(X), bool)
    for T in solids:
        P = T.reshape(-1, 3)
        near = ok & ((X > P.min(0) - dp) & (X < P.max(0) + dp)).all(1)
        if not near.any():
            continue
        ok &= ~np.isin(_key(X, start, dp), _key(inside(T, dp, start), start, dp))
        k = np.nonzero(near & ok)[0]
        if len(k):
            S = geom.surface_points(T, 0.25 * dp)
            S = S[((S > X[k].min(0) - dp) & (S < X[k].max(0) + dp)).all(1)]
            if len(S):
                ok[k] = cKDTree(S).query(X[k], distance_upper_bound=dp)[0] >= NEAR * dp
    return ok


def _level_off(W, want, start, solids, dp):
    """W with particles added on top of its columns, or taken from their tops, evenly over the surface, until there are
    `want` of them (as far as there is room for them)."""
    for _ in range(4):
        more = want - len(W)
        if more == 0 or not len(W):
            break
        i = np.round((W - start) / dp).astype(np.int64)
        o = np.lexsort((i[:, 2], i[:, 1], i[:, 0]))
        top = o[np.r_[(i[o][1:, :2] != i[o][:-1, :2]).any(1), True]]             # the highest one of every column
        even = np.argsort((i[top, 0] * 0.7548776662466927 + i[top, 1] * 0.5698402909980532) % 1.0, kind="stable")
        top = top[even]                                                          # (an even spread, however many)
        if more < 0:
            W = np.delete(W, top[:-more], axis=0)
            continue
        N = W[top] + [0.0, 0.0, dp]
        N = N[_clear(N, start, solids, dp)]
        if not len(N):
            break
        W = np.vstack([W, N[:more]])
    return W


def fill(st, tess):
    """(water (n, 3), {tag: particles (m, 3)} of every wall, moving and floating body)."""
    from .known import cad_water
    dp = float(st.dp)
    tri = {b: geom.body_tris(tess, b) for b in tess.bodies if st.role(b).role != "ignore"}
    water = [T for b, T in tri.items() if st.role(b).role == "fluid"]
    solid = {b: T for b, T in tri.items() if st.role(b).role != "fluid"}
    parts = {b: inside(T, dp, offsets(T, dp, water)) for b, T in solid.items()}
    if not water:
        return np.zeros((0, 3)), parts
    start = offsets(np.vstack(water), dp, list(solid.values()))
    W = np.vstack([inside(T, dp, start) for T in water])
    W = W[np.unique(_key(W, start, dp), return_index=True)[1]]                   # (water bodies that overlap)
    W = W[_clear(W, start, solid.values(), dp)]
    return _level_off(W, int(round(cad_water(st, tess) / dp ** 3)), start, solid.values(), dp), parts


def write_points(path, X_mm):
    """Points (mm) as a legacy VTK file in metres - what GenCase's <frdrawpartsvtk> reads."""
    X = np.asarray(X_mm, float) * 1e-3
    with open(path, "w", encoding="ascii") as fh:
        fh.write(f"# vtk DataFile Version 3.0\nparticles\nASCII\nDATASET POLYDATA\nPOINTS {len(X)} double\n")
        fh.write("".join(f"{x:.9g} {y:.9g} {z:.9g}\n" for x, y, z in X))
        fh.write(f"VERTICES {len(X)} {2 * len(X)}\n" + "".join(f"1 {i}\n" for i in range(len(X))))
        # (GenCase refuses points without a value Mk; it takes the number from the <setmk...> before them, not this one)
        fh.write(f"POINT_DATA {len(X)}\nSCALARS Mk unsigned_char\nLOOKUP_TABLE default\n" + "0\n" * len(X))
