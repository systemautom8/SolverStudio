"""Small tetrahedral meshes made without a mesher, for the checks of the mesh rules (check_mesh_quality.py,
check_hotspot.py): a grid of boxes, each box cut into 12 tetrahedra around its middle. Every face of a box is cut along
one diagonal; where the two boxes at a face are told to use DIFFERENT diagonals, a flat element of the four corners fills the
gap, as mesh generators leave them ("slivers"). Its thickness is whatever the test asks for, all else stays the same."""
import json
import os

import numpy as np

from solverstudio.core.mesher import MeshData, TET10_EDGES


def _oriented(P, t):
    """Corners in the order that gives a positive volume (P: nodes, t: (M, 4))."""
    v = np.einsum("mi,mi->m", P[t[:, 1]] - P[t[:, 0]], np.cross(P[t[:, 2]] - P[t[:, 0]], P[t[:, 3]] - P[t[:, 0]]))
    t = t.copy()
    neg = v < 0
    t[neg] = t[neg][:, [0, 2, 1, 3]]
    return t


def gamma(P, t):
    """Gmsh's quality "gamma" of straight tetrahedra: inscribed / circumscribed radius x 3 (1 = regular, 0 = flat)."""
    a, b, c, d = (P[t[:, k]] for k in range(4))
    vol = np.abs(np.einsum("mi,mi->m", b - a, np.cross(c - a, d - a))) / 6.0
    area = sum(0.5 * np.linalg.norm(np.cross(y - x, z - x), axis=1) for x, y, z in ((a, b, c), (a, b, d), (a, c, d), (b, c, d)))
    la, lb, lc = (np.linalg.norm(p, axis=1) for p in (b - a, c - a, d - a))
    lA, lB, lC = (np.linalg.norm(p, axis=1) for p in (d - c, d - b, c - b))
    x, y, z = la * lA, lb * lB, lc * lC
    circ = np.sqrt(np.maximum((x + y + z) * (x + y - z) * (y + z - x) * (z + x - y), 0.0))      # = 24 V R
    return 3.0 * (3.0 * vol / area) / np.maximum(circ / np.maximum(24.0 * vol, 1e-300), 1e-300)


def lattice(xs, ys, zs, keep=None, shape=None, flat=(), thick=0.0, face_of=None, quadratic=True, curved=False):
    """A mesh of the boxes between the grid lines xs, ys, zs.

    keep(x, y, z) -> False leaves out the box with that middle; shape(P) -> P bends the grid (nodes (N, 3)); curved: the
    mid-side nodes are bent too, otherwise the edges are straight. flat: faces of the grid that get a flat element, as
    (axis, i, j, k) = the face between box (i, j, k) and the next box along the axis; thick: its thickness, in units of
    the box (0.01 = the corners are moved by 0.5 % of the box, up and down). face_of(centre, normal) -> number of the
    surface a boundary triangle belongs to (default: the direction of its normal: 1 / 2 = -x / +x, 3 / 4, 5 / 6)."""
    g = [np.asarray(v, float) for v in (xs, ys, zs)]
    n = [len(v) for v in g]
    I, J, K = np.meshgrid(*(np.arange(m) for m in n), indexing="ij")
    P = np.stack([g[0][I], g[1][J], g[2][K]], -1).reshape(-1, 3)

    def node(i, j, k):
        return (i * n[1] + j) * n[2] + k

    step = np.array([np.diff(v).min() for v in g])
    flat = {tuple(int(q) for q in f) for f in flat}
    for ax, i, j, k in flat:                                   # two opposite corners up, the other two down
        hi = [i, j, k]
        hi[ax] += 1
        u, w = [a for a in range(3) if a != ax]
        for du in (0, 1):
            for dw in (0, 1):
                q = list(hi)
                q[u] += du
                q[w] += dw
                P[node(*q), ax] += (0.5 if du == dw else -0.5) * thick * step[ax]
    cells = [(i, j, k) for i in range(n[0] - 1) for j in range(n[1] - 1) for k in range(n[2] - 1)
             if keep is None or keep(*(0.5 * (g[a][q] + g[a][q + 1]) for a, q in enumerate((i, j, k))))]
    mids = np.array([[0.5 * (g[a][q] + g[a][q + 1]) for a, q in enumerate(c)] for c in cells])
    first = len(P)
    P = np.vstack([P, mids])
    tets, slivers = [], []
    for m, c in enumerate(cells):
        for ax in range(3):
            u, w = [a for a in range(3) if a != ax]
            for side in (0, 1):
                q = list(c)
                q[ax] += side
                at = []
                for du, dw in ((0, 0), (1, 0), (1, 1), (0, 1)):
                    p = list(q)
                    p[u] += du
                    p[w] += dw
                    at.append(node(*p))
                below = list(c)
                below[ax] -= 1 - side                          # the box on the lower side of this face
                turned = (sum(q) + ax) % 2 == 1
                if (ax, *below) in flat and side == 0:         # this box is the upper one: the other diagonal
                    turned = not turned
                    slivers.append(at)
                two = ((0, 1, 2), (0, 2, 3)) if not turned else ((0, 1, 3), (1, 2, 3))
                tets += [[first + m] + [at[z] for z in t] for t in two]
    n_box = len(tets)
    T = np.array(tets + slivers, np.int64)
    used = np.unique(T)
    lut = -np.ones(len(P), np.int64)
    lut[used] = np.arange(len(used))
    P, T = P[used], lut[T]
    T = _oriented(P, T)
    if quadratic:
        e = np.sort(np.concatenate([T[:, [a, b]] for a, b in TET10_EDGES]), axis=1)
        ue, inv = np.unique(e, axis=0, return_inverse=True)
        T = np.hstack([T, len(P) + inv.reshape(6, -1).T])
        straight = 0.5 * (P[ue[:, 0]] + P[ue[:, 1]])
        if shape is not None:
            Q = np.asarray(shape(P), float)
            P = np.vstack([Q, shape(straight) if curved else 0.5 * (Q[ue[:, 0]] + Q[ue[:, 1]])])
        else:
            P = np.vstack([P, straight])
    elif shape is not None:
        P = np.asarray(shape(P), float)
    # the free faces of the elements, turned outward
    F = np.concatenate([T[:, list(t)] for t in ((0, 2, 1), (0, 1, 3), (1, 2, 3), (0, 3, 2))])
    key = np.sort(F, axis=1)
    _, idx, cnt = np.unique(key, axis=0, return_index=True, return_counts=True)
    F = F[idx[cnt == 1]]
    nv = np.cross(P[F[:, 1]] - P[F[:, 0]], P[F[:, 2]] - P[F[:, 0]])
    nv /= np.linalg.norm(nv, axis=1)[:, None]
    if face_of is None:
        def face_of(c, v):
            a = int(np.argmax(np.abs(v)))
            return 2 * a + (2 if v[a] > 0 else 1)
    tag = np.array([int(face_of(c, v)) for c, v in zip(P[F].mean(axis=1), nv)], np.int64)
    return dict(nodes=P, tets=T, tris=F, tri_face=tag, sliver=np.arange(len(T)) >= n_box)


def save(m, path):
    """The mesh as the program's own mesh file, read back by the program's own class (what a solver gets)."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    f = np.unique(m["tri_face"])
    np.savez_compressed(path, nodes=m["nodes"], node_ids=np.arange(1, len(m["nodes"]) + 1), tets=m["tets"],
                        tet_body=np.ones(len(m["tets"]), np.int64), tris=m["tris"], tri_face=m["tri_face"],
                        face_body=np.stack([f, np.ones(len(f), np.int64)], 1), bodies=np.array([1]),
                        body_names=np.array(["Body 1"]), interfaces=np.zeros((0, 3), np.int64), notes=np.array(json.dumps([])))
    return MeshData(path)
