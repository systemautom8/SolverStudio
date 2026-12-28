"""Made-up models for checks of the window's logic: boxes meshed with numpy only (no mesher process, no CAD kernel).

boxes(folder, parts, ...) returns core.mesher.MeshData, as the program's mesher does: a volume mesh of 4- or 10-node
tetrahedra, or (tess=True) the picking tessellation, which has no tetrahedra. Every box has six faces, numbered in the
order -X, +X, -Y, +Y, -Z, +Z. Boxes that share a whole side of the same grid are imprinted (one face for both bodies,
MeshData.interfaces) unless shared=False."""
import os

import numpy as np

SIDES = ("-x", "+x", "-y", "+y", "-z", "+z")
_KUHN = ((0, 1, 3, 7), (0, 1, 5, 7), (0, 2, 3, 7), (0, 2, 6, 7), (0, 4, 5, 7), (0, 4, 6, 7))      # a cube in 6 tetrahedra


def _box(p0, size, n):
    """Nodes and tetrahedra (positive volume) of one box."""
    ax = [np.linspace(p0[i], p0[i] + size[i], n[i] + 1) for i in range(3)]
    X = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3)
    at = lambda i, j, k: (i * (n[1] + 1) + j) * (n[2] + 1) + k                                   # noqa: E731
    cells = np.array([(i, j, k) for i in range(n[0]) for j in range(n[1]) for k in range(n[2])])
    corner = np.stack([at(cells[:, 0] + (c >> 2 & 1), cells[:, 1] + (c >> 1 & 1), cells[:, 2] + (c & 1))
                       for c in range(8)], 1)
    T = np.concatenate([corner[:, t] for t in _KUHN])
    e = X[T[:, 1:]] - X[T[:, :1]]
    neg = np.linalg.det(e) < 0
    T[neg] = T[neg][:, [0, 2, 1, 3]]
    return X, T


def boxes(folder, parts, n=(2, 2, 6), quadratic=True, tess=False, shared=True, names=None):
    """parts: [(p0, size), ...] or [(p0, size, n), ...] in mm."""
    from solverstudio.core.mesher import MeshData, TET10_EDGES
    nodes, tets, body, off = [], [], [], 0
    for b, p in enumerate(parts):
        X, T = _box(p[0], p[1], p[2] if len(p) > 2 else n)
        nodes.append(X)
        tets.append(T + off)
        body += [b + 1] * len(T)
        off += len(X)
    X, T, body = np.concatenate(nodes), np.concatenate(tets), np.array(body)
    if shared and len(parts) > 1:                              # nodes in the same place become one
        key = np.round(X / 1e-6).astype(np.int64)
        _u, first, inv = np.unique(key, axis=0, return_index=True, return_inverse=True)
        X, T = X[first], np.ravel(inv)[T]
    F = np.concatenate([T[:, [1, 2, 3]], T[:, [0, 3, 2]], T[:, [0, 1, 3]], T[:, [0, 2, 1]]])      # outward
    own = np.tile(np.arange(len(T)), 4)
    _u, first, inv, cnt = np.unique(np.sort(F, 1), axis=0, return_index=True, return_inverse=True, return_counts=True)
    inv = np.ravel(inv)
    tris, tag, fb, pairs = [], [], [], []
    seen = {}
    for i, t in enumerate(F):
        two = own[inv == inv[i]] if cnt[inv[i]] == 2 else None
        if two is not None and body[two[0]] == body[two[1]]:
            continue                                           # inside one body
        b = body[own[i]]
        nv = np.cross(X[t[1]] - X[t[0]], X[t[2]] - X[t[0]])
        a = int(np.argmax(np.abs(nv)))
        f = 6 * (b - 1) + 2 * a + (2 if nv[a] > 0 else 1)
        if two is not None:                                    # between two bodies: the first one's face, for both
            other = body[two[0]] if body[two[0]] != b else body[two[1]]
            if other < b:
                continue
            seen[f] = (f, b, other)
        tris.append(t)
        tag.append(f)
    tag = np.array(tag)
    for f in np.unique(tag):
        fb.append((f, (f - 1) // 6 + 1))
        if f in seen:
            fb.append((f, seen[f][2]))
            pairs.append(seen[f])
    if quadratic and not tess:
        E = np.concatenate([np.sort(T[:, e], 1) for e in TET10_EDGES])
        u, inv = np.unique(E, axis=0, return_inverse=True)
        mid = len(X) + np.ravel(inv).reshape(6, len(T)).T
        X, T = np.concatenate([X, X[u].mean(1)]), np.hstack([T, mid])
    vol = [np.prod(p[1]) for p in parts]
    mp = np.array([np.concatenate([[v], np.add(p[0], np.multiply(0.5, p[1])), np.zeros(9), [0.0]])
                   for v, p in zip(vol, parts)])
    os.makedirs(folder, exist_ok=True)
    path = os.path.join(folder, f"boxes{len(parts)}{'t' if tess else 'q' if quadratic else 'l'}{len(X)}.npz")
    np.savez(path, nodes=X, tets=np.zeros((0, 4), np.int64) if tess else T, tet_body=np.zeros(0, int) if tess else body,
             tris=np.array(tris), tri_face=tag, face_body=np.array(fb), bodies=np.arange(1, len(parts) + 1),
             body_names=np.array(names or [f"Part {i + 1}" for i in range(len(parts))]),
             interfaces=np.array(pairs, np.int64).reshape(-1, 3), mass_props=mp)
    return MeshData(path)


def side(body, which):
    """The face number of one side ('-x' .. '+z') of a body (1, 2, ...)."""
    return 6 * (body - 1) + 1 + SIDES.index(which)
