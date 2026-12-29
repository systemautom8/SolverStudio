"""Where fixture and load symbols go on a face, and which way is out of the part (numpy only, no window needed)."""
from __future__ import annotations

import numpy as np

# a ray direction that lies in no usual face or edge plane
_RAY = np.array([0.5377, 0.2919, 0.7910])


def tri_normals(nodes, tris):
    n = np.cross(nodes[tris[:, 1]] - nodes[tris[:, 0]], nodes[tris[:, 2]] - nodes[tris[:, 0]])
    a = np.linalg.norm(n, axis=1)
    return n / np.maximum(a, 1e-300)[:, None], 0.5 * a


def _closed(tris):
    """True when every edge of the surface has two triangles (a solid's skin, not a sheet)."""
    e = np.sort(np.r_[tris[:, [0, 1]], tris[:, [1, 2]], tris[:, [2, 0]]], axis=1).astype(np.int64)
    _, c = np.unique(e[:, 0] * (int(tris.max()) + 1) + e[:, 1], return_counts=True)
    return bool((c % 2 == 0).all())


def _one_way(tris):
    """True when the triangles are one connected patch that all turn the same way: then one side test holds for all."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    t = np.unique(tris, return_inverse=True)[1].reshape(-1, 3)
    n = int(t.max()) + 1
    e = np.r_[t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]].astype(np.int64)
    k = e[:, 0] * n + e[:, 1]
    if len(np.unique(k)) != len(k):                        # an edge run through twice in one direction
        return False
    # triangles joined across an edge (not at a corner only: there each part may turn its own way)
    m = len(t)
    und = np.sort(e, axis=1)
    _, inv = np.unique(und[:, 0] * n + und[:, 1], return_inverse=True)
    ne, own = int(inv.max()) + 1, np.tile(np.arange(m), 3)
    g = coo_matrix((np.ones(3 * m), (own, m + inv.ravel())), shape=(m + ne, m + ne))
    return connected_components(g, directed=False)[0] == 1


def _inside_of(nodes, tris):
    """Function(points) -> which of them lie inside the closed surface: an odd number of crossings along one ray each. The
    surface is prepared once per body (2026-12-27: doing it again for every face, and testing every arrow, took 6 s of the
    window's time for 96 held faces on 100,000 triangles)."""
    d = _RAY / np.linalg.norm(_RAY)
    u = np.cross(d, [1.0, 0.0, 0.0])
    u /= np.linalg.norm(u)
    v = np.cross(d, u)
    X = np.c_[nodes @ u, nodes @ v, nodes @ d]
    T = X[tris]
    (x0, y0), (x1, y1) = T[:, :, :2].min(1).T.copy(), T[:, :, :2].max(1).T.copy()

    def inside(P):
        out = np.zeros(len(P), bool)
        for i, p in enumerate(np.c_[P @ u, P @ v, P @ d]):
            A, B, C = np.moveaxis(T[(x0 <= p[0]) & (x1 >= p[0]) & (y0 <= p[1]) & (y1 >= p[1])], 1, 0)
            det = (B[:, 0] - A[:, 0]) * (C[:, 1] - A[:, 1]) - (C[:, 0] - A[:, 0]) * (B[:, 1] - A[:, 1])
            ok = np.abs(det) > 1e-300
            A, B, C, det = A[ok], B[ok], C[ok], det[ok]
            s = ((p[0] - A[:, 0]) * (C[:, 1] - A[:, 1]) - (C[:, 0] - A[:, 0]) * (p[1] - A[:, 1])) / det
            t = ((B[:, 0] - A[:, 0]) * (p[1] - A[:, 1]) - (p[0] - A[:, 0]) * (B[:, 1] - A[:, 1])) / det
            z = A[:, 2] + s * (B[:, 2] - A[:, 2]) + t * (C[:, 2] - A[:, 2])
            out[i] = np.count_nonzero((s >= 0) & (t >= 0) & (s + t <= 1) & (z > p[2])) % 2 == 1
        return out
    return inside


def face_arrows(nodes, tris, tri_face, faces, face_body=None, n_max=40):
    """(points, outward unit normals) spread evenly over the faces, at least a few on each. The preview tessellation
    is not oriented, and a guess from the part's centre is wrong inside a hole, so the side is found by testing
    whether a point just off the face lies in the body that owns it. An open sheet keeps its triangles' own side."""
    nodes, tris, tri_face = np.asarray(nodes, float), np.asarray(tris), np.asarray(tri_face)
    by = np.argsort(tri_face, kind="stable")              # the triangles of each face, found once
    ids, first = np.unique(tri_face[by], return_index=True)
    of = dict(zip(ids.tolist(), np.split(by, first[1:])))
    faces = [f for f in faces if f in of]
    if not faces:
        return np.zeros((0, 3)), np.zeros((0, 3))
    n_all, a_all = tri_normals(nodes, tris)
    total = a_all[np.isin(tri_face, faces)].sum() or 1.0
    fb = np.asarray(face_body).reshape(-1, 2) if face_body is not None and len(face_body) else np.zeros((0, 2), int)
    skins, pts, nrm = {}, [], []
    for f in faces:
        k = of[f][a_all[of[f]] > 0]
        if not len(k):
            continue
        n = int(np.clip(round(n_max * a_all[k].sum() / total), 4, n_max))
        # many candidates evenly by area, then the n that lie farthest from each other
        m = 12 * n
        cum = np.cumsum(a_all[k])
        j = k[np.minimum(np.searchsorted(cum, (np.arange(m) + 0.5) / m * cum[-1]), len(k) - 1)]
        r1, r2 = np.sqrt((np.arange(m) * 0.7548776662) % 1.0), (np.arange(m) * 0.5698402910) % 1.0
        A, B, C = nodes[tris[j, 0]], nodes[tris[j, 1]], nodes[tris[j, 2]]
        Q = A * (1 - r1)[:, None] + B * (r1 * (1 - r2))[:, None] + C * (r1 * r2)[:, None]
        pick = [int(np.linalg.norm(Q - Q.mean(0), axis=1).argmax())]
        dist = np.linalg.norm(Q - Q[pick[0]], axis=1)
        while len(pick) < n:
            pick.append(int(dist.argmax()))
            dist = np.minimum(dist, np.linalg.norm(Q - Q[pick[-1]], axis=1))
        P, N = Q[pick], n_all[j[pick]].copy()
        own = fb[fb[:, 0] == f, 1]
        b = int(own[0]) if len(own) else None
        if b not in skins:
            t = tris if b is None else tris[np.isin(tri_face, fb[fb[:, 1] == b, 0])]
            skins[b] = _inside_of(nodes, t) if len(t) and _closed(t) else None
        if skins[b] is not None:
            eps = 1e-5 * float(np.linalg.norm(np.ptp(nodes, axis=0)))
            # tested at the centres of triangles: an arrow's tip can lie on a mesh node, where the ray runs along edges
            # (found 2026-12-25: 1 arrow of 640 pointed into the part). One test for a face that turns one way.
            if _one_way(tris[k]):
                i = k[a_all[k].argmax()]
                if skins[b]((nodes[tris[i]].mean(0) + eps * n_all[i])[None])[0]:
                    N *= -1.0
            else:
                c = j[pick]
                N[skins[b](nodes[tris[c]].mean(1) + eps * n_all[c])] *= -1.0
        pts.append(P)
        nrm.append(N)
    return (np.concatenate(pts), np.concatenate(nrm)) if pts else (np.zeros((0, 3)), np.zeros((0, 3)))
