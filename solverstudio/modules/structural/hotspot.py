"""Places where the stress of the linear theory has no finite value, and what to read instead.

At a sharp inner corner, along the edge of a held face and where the outline of one part ends on another part the exact
stress grows without limit: close to the edge it goes as r^(lambda - 1), r = distance from the edge, lambda < 1. The value a
finite element model shows there is a measure of its element size: elements 1.5 times smaller give a value 1.5^(1 - lambda)
times higher, for ever (90 degree inner corner: lambda = 0.5445, + 20 % each time). Whether an edge is such a place follows
from its angle and from how the two faces are held (M. L. Williams, "Stress singularities resulting from various boundary
conditions in angular corners of plates in extension", J. Appl. Mech. 19 (1952) 526-528). For free faces lambda is the smallest
root of sin(lambda a) = +- lambda sin(a), a = angle through the material: O. A. Gonzalez-Estrada et al., arXiv:1203.1278
(2012), equations (9), (10) and section 5.2 (0.544483736782464 at 270 degrees; opened 2026-12-25). The table LIMIT_ANGLE is
checked against the wedge's own characteristic equation in tests/check_hotspot.py.

Until 2026-12-25 the program showed the highest stress of such a place like any other number, and the mesh convergence check
gave it an "error band".
"""
from __future__ import annotations

import numpy as np

# angle through the material (degrees) from which on the stress has no finite value, by how the two faces are held in the plane
# across the edge: "free", "normal" (held square to the face only: symmetry plane, roller), "slide" (held along the face only),
# "clamped". The clamped - free limit alone depends on Poisson's ratio: 57 degrees at 0.3, 46 at 0.49, 72 at 0.1.
LIMIT_ANGLE = {("free", "free"): 180.0, ("free", "normal"): 90.0, ("free", "slide"): 128.7, ("clamped", "free"): 57.0,
               ("normal", "normal"): 90.0, ("clamped", "normal"): 90.0, ("clamped", "clamped"): 180.0,
               ("clamped", "slide"): 90.0, ("normal", "slide"): 45.0, ("slide", "slide"): 90.0}
SLACK = 12.0               # degrees above the limit that still count as harmless: the growth is below 4 % per refinement there,
#                            and the angle is measured on the mesh (2 - 5 degrees off on coarse round faces)
SLACK_LINEAR = 40.0        # 4-node elements: a round face is a polygon with corners of up to 30 degrees at 12 per circle
CORNER, HELD, JOINT = 1, 2, 3
PLACE = {CORNER: "a sharp inner corner", HELD: "the edge of a held face", JOINT: "the edge where two parts meet"}
STRESS_TYPES = ("static", "contact", "nonlinear", "thermal_stress", "fatigue", "creep", "harmonic", "dynamic")

_SUB_TET10 = np.array([(0, 4, 6, 7), (4, 1, 5, 8), (6, 5, 2, 9), (7, 8, 9, 3), (4, 9, 5, 6), (4, 9, 6, 7), (4, 9, 7, 8),
                       (4, 9, 8, 5)])


# ---------------------------------------------------------------- the edges of the surface
def _facets(mesh):
    """Boundary facets as (corners (K, c), mid-side nodes (K, c) or None, CAD face (K,), outward normals at the middle of
    every side (K, c, 3))."""
    from ...core.mesher import SPLIT_OFFSET, TET10_EDGES
    P = np.asarray(mesh.nodes, float)
    inner = [int(f) for f in np.asarray(mesh.interfaces).reshape(-1, 3)[:, 0]] if len(mesh.interfaces) else []
    split = {int(f) - SPLIT_OFFSET for f in np.unique(mesh.tri_face) if f >= SPLIT_OFFSET}
    inner = [f for f in inner if f not in split]               # a bonded joint is inside the part, not on its surface
    if getattr(mesh, "is_hex", False):
        q = np.asarray(mesh.quads, np.int64)
        keep = ~np.isin(mesh.quad_face, inner)
        q, face, ref = q[keep], np.asarray(mesh.quad_face)[keep], np.asarray(mesh.quad_ref, float)
        from .stress import _l1d
        nor, mids = [], []
        for a in range(4):
            r = 0.5 * (ref[a] + ref[(a + 1) % 4])
            mids.append(int(np.argmin(np.linalg.norm(ref - r, axis=1))))
            d = np.zeros((9, 2))
            for k in range(9):
                (v0, g0), (v1, g1) = _l1d(ref[k, 0], r[0]), _l1d(ref[k, 1], r[1])
                d[k] = g0 * v1, v0 * g1
            t = np.einsum("kia,ib->kab", P[q], d)
            nor.append(np.cross(t[:, :, 0], t[:, :, 1]))
        nor = np.stack(nor, 1)
        # outward: away from the brick the facet belongs to (the nearest brick's middle)
        from scipy.spatial import cKDTree
        mid = P[np.asarray(mesh.hexes)].mean(axis=1)
        near = cKDTree(mid).query(P[q].mean(axis=1))[1]
        inward = np.einsum("ka,ka->k", nor.mean(axis=1), mid[near] - P[q].mean(axis=1)) > 0
        nor[inward] *= -1
        return q[:, :4], q[:, mids], face, _unit(nor)
    T = np.asarray(mesh.tris, np.int64)
    keep = ~np.isin(mesh.tri_face, inner)
    T, face = T[keep], np.asarray(mesh.tri_face)[keep]
    if mesh.tets.shape[1] != 10:
        n = np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]])
        return T, None, face, _unit(np.repeat(n[:, None, :], 3, 1))
    n = len(P)
    ea, eb = (np.concatenate([mesh.tets[:, e[s]] for e in TET10_EDGES]).astype(np.int64) for s in (0, 1))
    em = np.concatenate([mesh.tets[:, 4 + k] for k in range(6)]).astype(np.int64)
    key = np.minimum(ea, eb) * n + np.maximum(ea, eb)
    o = np.argsort(key, kind="stable")
    key, em = key[o], em[o]
    mids = np.stack([em[np.minimum(np.searchsorted(key, np.minimum(T[:, i], T[:, j]) * n + np.maximum(T[:, i], T[:, j])),
                                   len(key) - 1)] for i, j in ((0, 1), (1, 2), (2, 0))], 1)
    X = P[np.hstack([T, mids])]                                # (K, 6, 3): corners, then the middles of ab, bc, ca
    nor = []
    for l0, l1, l2 in ((0.5, 0.5, 0.0), (0.0, 0.5, 0.5), (0.5, 0.0, 0.5)):
        dx = np.array([1 - 4 * l0, 4 * l1 - 1, 0.0, 4 * (l0 - l1), 4 * l2, -4 * l2])
        de = np.array([1 - 4 * l0, 0.0, 4 * l2 - 1, -4 * l1, 4 * l1, 4 * (l0 - l2)])
        nor.append(np.cross(np.einsum("kia,i->ka", X, dx), np.einsum("kia,i->ka", X, de)))
    return T, mids, face, _unit(np.stack(nor, 1))


def _unit(v):
    return v / np.maximum(np.linalg.norm(v, axis=-1, keepdims=True), 1e-300)


def edges(mesh):
    """The edges between two different faces of the part: dict(nodes (E, 2), mid (E,) or None, faces (E, 2), angle (E,) =
    degrees through the material, n (E, 2, 3) outward normals, s (E, 2, 3) directions in the faces away from the edge)."""
    c, mids, face, nor = _facets(mesh)
    P, k = np.asarray(mesh.nodes, float), c.shape[1]
    a, b = c, np.roll(c, -1, axis=1)
    t = _unit(P[b] - P[a])
    s = _unit(np.cross(nor, t))                                 # in the face, square to the edge ...
    toward = P[c].mean(axis=1)[:, None, :] - 0.5 * (P[a] + P[b])
    s *= np.where(np.einsum("kia,kia->ki", s, toward) < 0, -1.0, 1.0)[:, :, None]            # ... and away from it
    lo, hi = np.minimum(a, b).ravel(), np.maximum(a, b).ravel()
    key = lo * len(P) + hi
    o = np.argsort(key, kind="stable")
    ks = key[o]
    first = np.flatnonzero(np.r_[True, ks[1:] != ks[:-1]])
    count = np.diff(np.r_[first, len(ks)])
    first = first[count == 2]
    i, j = o[first], o[first + 1]
    f = np.repeat(face, k)
    differ = f[i] != f[j]
    i, j = i[differ], j[differ]
    n1, n2, s1, s2 = nor.reshape(-1, 3)[i], nor.reshape(-1, 3)[j], s.reshape(-1, 3)[i], s.reshape(-1, 3)[j]
    ang = np.degrees(np.arccos(np.clip(np.einsum("ka,ka->k", s1, s2), -1.0, 1.0)))
    inner = np.einsum("ka,ka->k", s2, n1) + np.einsum("ka,ka->k", s1, n2) > 0                 # one face rises above the other
    return dict(nodes=np.stack([lo[i], hi[i]], 1), mid=None if mids is None else mids.ravel()[i],
                faces=np.stack([f[i], f[j]], 1), angle=np.where(inner, 360.0 - ang, ang), n=np.stack([n1, n2], 1),
                s=np.stack([s1, s2], 1))


def _held(study):
    """{face: (held axes as a set of 0 / 1 / 2, held square to itself)} from the study's fixtures."""
    out = {}
    for fx in getattr(study, "fixtures", None) or []:
        ax = {"fixed": {0, 1, 2}, "hinge": {0, 1, 2}, "fix_x": {0}, "fix_y": {1}, "fix_z": {2}}.get(fx.kind)
        if ax is None and fx.kind != "roller":
            continue
        for f in fx.faces:
            have = out.get(int(f), (set(), False))
            out[int(f)] = (have[0] | (ax or set()), have[1] or fx.kind == "roller")
    return out


def _condition(held, n, s, e):
    """(held along the edge, "free" / "normal" / "slide" / "clamped" across it) for one side of an edge with the normal n, the
    direction s in the face and e along the edge."""
    axes, own = held
    H = [np.eye(3)[a] for a in sorted(axes)] + ([n] if own else [])
    if not H:
        return False, "free"
    Q, R = np.linalg.qr(np.array(H).T)
    Q = Q[:, np.abs(np.diag(R)) > 0.02]
    on = [bool(np.linalg.norm(Q.T @ v) > 0.998) for v in (e, n, s)]
    if sum(on) != Q.shape[1]:                                   # held in a direction oblique to the face: as clamped
        return True, "clamped"
    return on[0], {(False, False): "free", (True, False): "normal", (False, True): "slide", (True, True): "clamped"}[tuple(on[1:])]


def unbounded(angle, one, two, slack=SLACK):
    """True where the stress has no finite value: angle through the material (degrees) and the conditions of the two faces,
    each (held along the edge, "free" / "normal" / "slide" / "clamped")."""
    along = 180.0 if one[0] == two[0] else 90.0                 # sliding along the edge (anti-plane): lambda = pi / a or pi / 2a
    pair = tuple(sorted((one[1], two[1])))
    across = LIMIT_ANGLE[pair]
    if pair in (("normal", "normal"), ("slide", "slide")) and abs(angle - 180.0) <= slack:
        across = 180.0                                          # one flat face in two pieces
    return angle > min(along, across) + slack


def places(study, mesh):
    """The edges of the model without a finite stress: dict(points (N, 3) along them, cause (N,), nodes: the mesh nodes on
    them, node_cause) - empty arrays where there are none."""
    E = edges(mesh)
    P = np.asarray(mesh.nodes, float)
    held = _held(study)
    slack = SLACK if (getattr(mesh, "is_hex", False) or mesh.tets.shape[1] == 10) else SLACK_LINEAR
    none = (set(), False)
    cause = np.zeros(len(E["angle"]), int)
    free = np.array([not (int(a) in held or int(b) in held) for a, b in E["faces"]], bool)
    cause[free & (E["angle"] > 180.0 + slack)] = CORNER
    for k in np.flatnonzero(~free):
        e = P[E["nodes"][k, 1]] - P[E["nodes"][k, 0]]
        e = e / max(np.linalg.norm(e), 1e-300)
        two = [_condition(held.get(int(f), none), E["n"][k, m], E["s"][k, m], e) for m, f in enumerate(E["faces"][k])]
        if held.get(int(E["faces"][k, 0]), none) == held.get(int(E["faces"][k, 1]), none) and two[0] == two[1] \
                and abs(E["angle"][k] - 180.0) <= slack:
            continue                                            # one held face in two pieces
        if unbounded(float(E["angle"][k]), *two, slack=slack):
            cause[k] = CORNER if two[0] == two[1] == (False, "free") else HELD
    on = cause > 0
    nodes, mid, cause = E["nodes"][on], None if E["mid"] is None else E["mid"][on], cause[on]
    pts, cs, ids, ic = [], [], [], []
    for a, b, c in ((nodes[:, 0], nodes[:, 1], cause),):
        pts += [P[a] * (1 - t) + P[b] * t for t in (0.0, 0.25, 0.5, 0.75, 1.0)]
        cs += [c] * 5
        ids += [a, b] + ([] if mid is None else [mid])
        ic += [c, c] + ([] if mid is None else [c])
    j_pts, j_nodes = _joints(study, mesh)
    pts.append(P[j_nodes] if len(j_nodes) else np.zeros((0, 3)))
    cs.append(np.full(len(j_nodes), JOINT))
    ids.append(j_nodes)
    ic.append(np.full(len(j_nodes), JOINT))
    ids, ic = np.concatenate(ids).astype(np.int64), np.concatenate(ic).astype(int)
    u, at = np.unique(ids, return_index=True)
    return dict(points=np.vstack(pts), cause=np.concatenate(cs).astype(int), nodes=u, node_cause=ic[at])


def _joints(study, mesh):
    """Nodes on the outline of the faces where two parts of different material are bonded, or where parts touch without a bond
    and one of them ends on the other: (points, nodes)."""
    from ...core.mesher import SPLIT_OFFSET
    none = np.zeros((0, 3)), np.zeros(0, np.int64)
    if getattr(mesh, "is_hex", False) or not len(mesh.interfaces):
        return none
    from .model import body_material
    out = []
    for f, a, b in np.asarray(mesh.interfaces).reshape(-1, 3):
        touching = bool(np.any(mesh.tri_face == int(f) + SPLIT_OFFSET))
        ma, mb = body_material(study, int(a)), body_material(study, int(b))
        if not touching and (ma.get("E"), ma.get("nu")) == (mb.get("E"), mb.get("nu")):
            continue
        for tag in ([int(f), int(f) + SPLIT_OFFSET] if touching else [int(f)]):
            t = mesh.tris[mesh.tri_face == tag]
            e = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
            u, c = np.unique(e, axis=0, return_counts=True)
            out.append(np.unique(u[c == 1]))
    if not out:
        return none
    n = np.unique(np.concatenate(out))
    return np.asarray(mesh.nodes)[n], n


# ---------------------------------------------------------------- where the peak sits, and the stress away from such places
def _cells(mesh):
    return np.asarray(mesh.hexes) if getattr(mesh, "is_hex", False) else np.asarray(mesh.tets)


def size_at(mesh, node):
    """Mean edge length (mm) of the elements at a node."""
    c, P = _cells(mesh), np.asarray(mesh.nodes, float)
    near = c[(c == node).any(axis=1)]
    if getattr(mesh, "is_hex", False):
        corner = np.flatnonzero(np.all(np.abs(np.asarray(mesh.hex_ref)) > 0.5, axis=1))
        X = P[near[:, corner]]
        return float(np.cbrt(np.mean(np.prod(np.ptp(X, axis=1), axis=1))))
    X = P[near[:, :4]]
    return float(np.mean([np.linalg.norm(X[:, i] - X[:, j], axis=1).mean() for i in range(4) for j in range(i)]))


def peak(study, mesh, vm, where=None):
    """The highest value of a nodal stress: dict(value, node, at (3,), size = the elements there, cause = 0 or CORNER / HELD /
    JOINT when it sits on such an edge or within one element of it)."""
    vm = np.asarray(vm, float)
    k = int(np.argmax(vm))
    where = where or places(study, mesh)
    h, at = size_at(mesh, k), np.asarray(mesh.nodes, float)[k]
    cause = 0
    if len(where["points"]):
        d = np.linalg.norm(where["points"] - at, axis=1)
        i = int(np.argmin(d))
        cause = int(where["cause"][i]) if d[i] <= 0.75 * h else 0
    return dict(value=float(vm[k]), node=k, at=at, size=h, cause=cause)


def away(mesh, where, distance):
    """Nodes farther than `distance` (mm) from every edge without a finite stress."""
    if not len(where["points"]):
        return np.ones(len(mesh.nodes), bool)
    from scipy.spatial import cKDTree
    return cKDTree(where["points"]).query(np.asarray(mesh.nodes, float), distance_upper_bound=distance)[0] > distance


def sample(mesh, values, points):
    """A nodal field at any points of the part (linear between ALL nodes of the elements, the mid-side ones included). A point
    a little outside - a round face is not in the same place on every mesh - gets the value of the nearest element."""
    P, c = np.asarray(mesh.nodes, float), _cells(mesh)
    values, points = np.asarray(values, float), np.asarray(points, float).reshape(-1, 3)
    if getattr(mesh, "is_hex", False):
        sub = _sub_hex27(np.asarray(mesh.hex_ref, float))
    else:
        sub = _SUB_TET10 if c.shape[1] == 10 else np.array([(0, 1, 2, 3)])
    from scipy.spatial import cKDTree
    used = np.unique(c)
    near = used[cKDTree(P[used]).query(points, k=min(6, len(used)))[1]]
    flat = c.ravel()
    o = np.argsort(flat, kind="stable")
    start = np.searchsorted(flat[o], np.arange(len(P) + 1))
    out = np.empty(len(points))
    for i, p in enumerate(points):
        el = np.unique(np.concatenate([o[start[n]:start[n + 1]] for n in near[i]]) // c.shape[1])
        t = c[el][:, sub].reshape(-1, 4)
        X = P[t]
        A = np.transpose(X[:, 1:] - X[:, :1], (0, 2, 1))
        det = np.linalg.det(A)
        ok = np.abs(det) > 1e-9 * np.abs(det).max()
        t, X, A = t[ok], X[ok], A[ok]
        w = np.linalg.solve(A, (p - X[:, 0])[:, :, None])[:, :, 0]
        w = np.hstack([1.0 - w.sum(axis=1, keepdims=True), w])
        b = int(np.argmax(w.min(axis=1)))
        wb = np.maximum(w[b], 0.0)
        out[i] = float(values[t[b]] @ (wb / wb.sum()))
    return out


def _sub_hex27(ref):
    """The 27-node brick as 48 tetrahedra between its nodes: eight small bricks, six tetrahedra each."""
    at = {tuple(int(round(v)) for v in r): i for i, r in enumerate(ref)}
    out = []
    for i in (-1, 0):
        for j in (-1, 0):
            for k in (-1, 0):
                for order in ((0, 1, 2), (0, 2, 1), (1, 0, 2), (1, 2, 0), (2, 0, 1), (2, 1, 0)):
                    p = [i, j, k]
                    path = [at[tuple(p)]]
                    for a in order:
                        p[a] += 1
                        path.append(at[tuple(p)])
                    out.append(path)
    return np.array(out)


def highest_away(meshes, fields, wheres, distance, most=300):
    """The highest stress farther than `distance` from the edges without a finite stress, read at the SAME points on every
    mesh (the highest nodes of each of them): list of values, coarse -> fine, and the place (3,). A maximum over each mesh's own
    nodes would jump with the place of the nodes, because the stress still falls off steeply there. None when nothing is left."""
    pts = []
    for m, vm, w in zip(meshes, fields, wheres):
        k = np.flatnonzero(away(m, w, distance))
        if not len(k):
            return None, None
        pts.append(np.asarray(m.nodes, float)[k[np.argsort(-np.asarray(vm)[k])[:most]]])
    pts = np.vstack(pts)
    got = [sample(m, vm, pts) for m, vm in zip(meshes, fields)]
    return [float(g.max()) for g in got], pts[int(np.argmax(got[-1]))]


def remark(study, mesh, vm, distance=None):
    """One sentence for a single run whose highest stress sits at such a place, '' otherwise. distance: how far away the
    second number is read (default: one element of the size there, at least a tenth of the way across ... see below)."""
    w = places(study, mesh)
    p = peak(study, mesh, vm, w)
    if not p["cause"]:
        return ""
    r = distance or p["size"]
    far = away(mesh, w, r)
    text = (f"The highest stress, {p['value']:.4g} MPa, sits on {PLACE[p['cause']]}. The theory gives no finite value there: the "
            "number grows with every finer mesh and says nothing about the part.")
    if far.any():
        text += f" More than {r:.3g} mm away from such edges the highest stress is {float(np.asarray(vm)[far].max()):.4g} MPa."
    return text + " For the stress in the corner itself, model the real fillet radius." if p["cause"] == CORNER else text
