"""Linear-elastic fracture mechanics for a static study: J-integral and mode-I stress intensity factor of a crack
that lies in a symmetry plane of the model.

How the crack is modelled (the usual symmetric model): only the half of the body on one side of the crack plane is
meshed. In that plane the model has two kinds of faces:
    crack face(s)   the free crack surface - no fixture, no load
    ligament        the unbroken material ahead of the crack - held by a Roller / symmetry fixture
The edge between the two is the crack front. study.crack = {"faces": [...], "ligament": [...], "radius": mm (0 =
automatic), "state": "plane_strain" | "plane_stress"}.

J is evaluated as a domain integral (Li, Shih & Needleman, Eng. Fracture Mech. 21 (1985) 405; Shih, Moran &
Nakamura, Int. J. Fracture 30 (1986) 79):
    J(s) = 2 / (integral of q along the front) x integral over V of (sigma_ij du_i/dx_k - W delta_kj) dQ_k/dx_j
with Q = q l, l the local direction of crack advance (in the crack plane, normal to the front, into the ligament),
q = 1 within the inner radius of the front and falling linearly to 0 at the outer radius, times a hat function
along the front for the local value at station s. The factor 2 is the other half of the body. Only the ring between
the two radii contributes, so the elements at the singular crack tip are not used.
It is computed on two different rings; their difference (J is path independent) is reported as a quality measure.

K_I = sqrt(J E'), E' = E / (1 - nu^2) (plane strain, the default: inside a thick part) or E (plane stress).
A second, independent estimate of K_I comes from the opening of the crack face behind the front,
    K_I = E' v sqrt(2 pi / r) / 4        (v = half opening at distance r),
extrapolated to r = 0 (displacement correlation); it is reported next to the J-based value.

Limits: mode I only (the crack plane must be a symmetry plane of geometry AND loading), isotropic linear elastic,
small strain, no crack-face pressure, no thermal strains, no crack growth. Tetrahedra.
"""
from __future__ import annotations

import numpy as np

from .stress import _dN10

MPA_SQRT_M = 1.0 / np.sqrt(1000.0)          # MPa sqrt(mm) -> MPa sqrt(m)
# 4-point Gauss rule for the tetrahedron (degree 2), barycentric (a, b, b, b)
_GA, _GB = 0.5854101966249685, 0.1381966011250105
_GP = np.array([[_GB, _GB, _GB], [_GA, _GB, _GB], [_GB, _GA, _GB], [_GB, _GB, _GA]])     # (r, s, t)
_DN4 = np.array([[-1, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)


def active(study) -> bool:
    c = getattr(study, "crack", None) or {}
    return bool(c.get("faces")) and bool(c.get("ligament"))


def front(mesh, crack_faces, ligament_faces):
    """Crack front as ordered corner-node ids: the edges shared by a crack-face triangle and a ligament triangle.
    Returns (node ids (n,), closed: bool). One connected front only."""
    def edges(faces):
        t = mesh.face_tris(faces)
        e = np.vstack([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]])
        return {tuple(sorted((int(a), int(b)))) for a, b in e}
    shared = edges(crack_faces) & edges(ligament_faces)
    if not shared:
        raise ValueError("Crack: the crack face and the ligament face do not share an edge (the crack front). Both "
                         "must lie in the crack plane and touch along the front.")
    nb = {}
    for a, b in shared:
        nb.setdefault(a, []).append(b)
        nb.setdefault(b, []).append(a)
    if any(len(v) > 2 for v in nb.values()):
        raise ValueError("Crack: the crack front branches - choose faces that meet along one line.")
    ends = [n for n, v in nb.items() if len(v) == 1]
    closed = not ends
    start = min(nb) if closed else min(ends)
    chain, prev = [start], None
    while True:
        nxt = [n for n in nb[chain[-1]] if n != prev]
        if not nxt or nxt[0] == start:
            break
        prev = chain[-1]
        chain.append(nxt[0])
    if len(chain) != len(nb):
        raise ValueError("Crack: the crack front is in several pieces - one connected front per study.")
    return np.array(chain, np.int64), closed


def _plane_normal(mesh, faces):
    """Unit outward normal of the (flat) faces, and the largest deviation of a triangle normal from it."""
    P, t = mesh.nodes, mesh.face_tris(faces)
    nn = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])
    n = nn.sum(0)
    n /= np.linalg.norm(n)
    dev = float(np.max(1.0 - (nn @ n) / np.linalg.norm(nn, axis=1)))
    return n, dev


def geometry(mesh, crack):
    """Front polyline with its local frame. dict(ids, pts (n,3), closed, seg_t (m,3) tangents, seg_l (m,3) advance
    directions, s (n,) arc length, length, normal (outward normal of the crack plane), depth (crack-face area /
    front length))."""
    ids, closed = front(mesh, crack["faces"], crack["ligament"])
    n, dev = _plane_normal(mesh, list(crack["faces"]) + list(crack["ligament"]))
    if dev > 1e-3:
        raise ValueError("Crack: the crack face and the ligament are not in one plane.")
    P = mesh.nodes[ids]
    a, b = (P, np.roll(P, -1, axis=0)) if closed else (P[:-1], P[1:])
    seg = b - a
    ln = np.linalg.norm(seg, axis=1)
    t = seg / ln[:, None]
    l = np.cross(n, t)
    # the advance direction points from the crack face into the ligament
    # (local test, so it also holds on a curved front: a point just ahead of each segment is nearer to the
    # ligament's triangles than a point just behind it)
    from scipy.spatial import cKDTree
    mid = 0.5 * (a + b)
    tree = cKDTree(mesh.nodes[mesh.face_tris(crack["ligament"])].mean(1))
    tree_c = cKDTree(mesh.nodes[mesh.face_tris(crack["faces"])].mean(1))
    step = 0.5 * float(ln.mean())
    ahead = tree.query(mid + step * l)[0] - tree_c.query(mid + step * l)[0]
    behind = tree.query(mid - step * l)[0] - tree_c.query(mid - step * l)[0]
    l = l * np.where(ahead <= behind, 1.0, -1.0)[:, None]
    s = np.r_[0.0, np.cumsum(ln)] if not closed else np.r_[0.0, np.cumsum(ln)[:-1]]
    length = float(ln.sum())
    return dict(ids=ids, pts=P, closed=closed, a=a, b=b, seg_t=t, seg_l=l, seg_len=ln, s=s, length=length, normal=n,
                depth=mesh.face_area(crack["faces"]) / length)


def _closest(g, X):
    """For points X (N,3): distance to the front, arc length of the closest front point, advance direction there."""
    N = len(X)
    best = np.full(N, np.inf)
    s_at = np.zeros(N)
    l_at = np.zeros((N, 3))
    s0 = np.r_[0.0, np.cumsum(g["seg_len"])]
    for k in range(len(g["a"])):
        ab = g["b"][k] - g["a"][k]
        u = np.clip(((X - g["a"][k]) @ ab) / (ab @ ab), 0.0, 1.0)
        d = np.linalg.norm(X - (g["a"][k] + u[:, None] * ab), axis=1)
        m = d < best
        best[m], s_at[m] = d[m], s0[k] + u[m] * g["seg_len"][k]
        l_at[m] = g["seg_l"][k]
    return best, s_at, l_at


def default_radius(g, mesh=None) -> float:
    """Outer radius of the integration ring: 30 % of the crack depth (crack-face area / front length)."""
    return 0.3 * float(g["depth"])


def refinement(tess, crack) -> list:
    """Local mesh refinement along the crack front for the mesher (geometry["refine"]): balls along the front with
    element size (outer radius) / 6, so each ring of the J-integral is several elements wide."""
    g = geometry(tess, crack)
    r2 = float(crack.get("radius") or 0) or default_radius(g)
    n = max(int(np.ceil(g["length"] / (0.75 * r2))), 1) + 1
    s0 = np.r_[0.0, np.cumsum(g["seg_len"])]
    out = []
    for s in np.linspace(0.0, g["length"], n):
        k = min(int(np.searchsorted(s0, s, side="right")) - 1, len(g["a"]) - 1)
        p = g["a"][k] + (s - s0[k]) / g["seg_len"][k] * (g["b"][k] - g["a"][k])
        out.append({"center": [float(x) for x in p], "radius": 1.5 * r2, "thickness": 3.0 * r2, "size": r2 / 6.0})
    return out


def _element_fields(mesh, disp, E, nu):
    """Per element and Gauss point: displacement gradient G (M, 4, 3, 3), stress (M, 4, 3, 3), strain energy
    density (M, 4), integration weight = det J / 24 (M, 4), and dNcorner/dx (M, 4 nodes, 3) (constant for straight
    -sided elements; evaluated at the centroid)."""
    T = mesh.tets
    X, U = mesh.nodes[T], np.asarray(disp, float)[T]
    lam, mu = E * nu / ((1 + nu) * (1 - 2 * nu)), E / (2 * (1 + nu))
    M = len(T)
    G = np.zeros((M, 4, 3, 3))
    S = np.zeros((M, 4, 3, 3))
    W = np.zeros((M, 4))
    wt = np.zeros((M, 4))
    quad = T.shape[1] == 10
    for q, (r, s, t) in enumerate(_GP):
        dN = _dN10(r, s, t) if quad else _DN4
        J = np.einsum("mia,ib->mab", X, dN)
        Ji = np.linalg.inv(J)
        dNx = np.einsum("ib,mba->mia", dN, Ji)
        g = np.einsum("mia,mib->mab", U, dNx)                       # du_a / dx_b
        e = 0.5 * (g + np.transpose(g, (0, 2, 1)))
        sg = 2 * mu * e + lam * np.trace(e, axis1=1, axis2=2)[:, None, None] * np.eye(3)
        G[:, q], S[:, q] = g, sg
        W[:, q] = 0.5 * np.einsum("mij,mij->m", sg, e)
        wt[:, q] = np.abs(np.linalg.det(J)) / 24.0
    Xc = mesh.nodes[T[:, :4]]
    Jc = np.einsum("mia,ib->mab", Xc, _DN4)
    dNc = np.einsum("ib,mba->mia", _DN4, np.linalg.inv(Jc))          # (M, 4, 3)
    return G, S, W, wt, dNc


def j_integral(mesh, disp, crack, E, nu, r_in, r_out, stations=None, fields=None, g=None):
    """J along the front (N/mm) on the ring r_in..r_out. Returns (s (K,), J (K,), J_mean)."""
    g = g or geometry(mesh, crack)
    G, S, W, wt, dNc = fields or _element_fields(mesh, disp, E, nu)
    corners = mesh.tets[:, :4]
    used = np.unique(corners)
    r, s_at, l_at = _closest(g, mesh.nodes[used])
    q_rad = np.clip((r_out - r) / (r_out - r_in), 0.0, 1.0)
    # elements that can contribute: at least one corner inside the outer radius
    rr = np.full(len(mesh.nodes), np.inf)
    rr[used] = r
    sel = np.nonzero((rr[corners] < r_out).any(axis=1))[0]
    Gs, Ss, Ws, ws, dN = G[sel], S[sel], W[sel], wt[sel], dNc[sel]
    # integrand tensor per element: A_kj = sum_q w (sigma_ij u_i,k - W delta_kj)
    A = np.einsum("mq,mqij,mqik->mkj", ws, Ss, Gs) - np.einsum("mq,mq->m", ws, Ws)[:, None, None] * np.eye(3)
    L = g["length"]
    K = stations or int(np.clip(round(L / r_out), 3, 15))
    closed = g["closed"]
    centres = np.linspace(0.0, L, K, endpoint=not closed)
    width = L / (K if closed else K - 1)
    qn_all = np.zeros(len(mesh.nodes))
    ln = np.zeros((len(mesh.nodes), 3))
    ln[used] = l_at
    sn = np.zeros(len(mesh.nodes))
    sn[used] = s_at

    def value(weight_s):
        """J for an along-front weight function (callable of arc length)."""
        qn_all[:] = 0.0
        qn_all[used] = q_rad * weight_s(s_at)
        Q = qn_all[:, None] * ln                                          # nodal vector field
        dQ = np.einsum("mik,mij->mkj", Q[corners[sel]], dN)               # dQ_k / dx_j per element
        num = float(np.einsum("mkj,mkj->", A, dQ))
        ss = np.linspace(0.0, L, 2001)
        den = float(np.trapezoid(weight_s(ss), ss)) if hasattr(np, "trapezoid") else float(np.trapz(weight_s(ss), ss))
        return 2.0 * num / den

    def hat(c):
        def f(s):
            d = np.abs(s - c)
            if closed:
                d = np.minimum(d, L - d)
            return np.clip(1.0 - d / width, 0.0, 1.0)
        return f
    Jm = value(lambda s: np.ones_like(s))
    if not stations and L < 2.5 * r_out:
        # a front shorter than the ring is wide (a through crack in a thin part): stations along it would be
        # narrower than the ring and only show mesh noise (measured: +-3 % on an exact field) - mean value only
        return np.array([0.5 * L]), np.array([Jm]), Jm
    Jk = np.array([value(hat(c)) for c in centres])
    return centres, Jk, Jm


def opening_k(mesh, disp, crack, E_eff, r_lo, r_hi, g=None):
    """K_I (MPa sqrt(mm)) from the crack-face opening, extrapolated to the front (least-squares line through the
    values at the crack-face nodes with r_lo < r < r_hi). Returns (K, number of nodes used)."""
    g = g or geometry(mesh, crack)
    ids = np.unique(mesh.face_tris(crack["faces"]))
    r, _s, _l = _closest(g, mesh.nodes[ids])
    v = np.asarray(disp, float)[ids] @ g["normal"]        # normal displacement of the crack face (half opening)
    m = (r > r_lo) & (r < r_hi)
    if m.sum() < 3:
        return float("nan"), int(m.sum())
    k = E_eff * np.abs(v[m]) * np.sqrt(2 * np.pi / r[m]) / 4.0
    c = np.polyfit(r[m], k, 1)
    return float(c[1]), int(m.sum())


def evaluate(mesh, disp, study) -> dict:
    """Fracture results of one static solution. dict(s, J (per station), J_mean, J_inner (mean on the inner ring),
    path_spread, K (per station, MPa sqrt(m)), K_mean, K_max, K_opening, r_out, front_length, state, n_ring)."""
    crack = study.crack
    E, nu = study.material["E"] * 1000.0, study.material["nu"]
    g = geometry(mesh, crack)
    r2 = float(crack.get("radius") or 0) or default_radius(g)
    fields = _element_fields(mesh, disp, E, nu)
    s, J, Jm = j_integral(mesh, disp, crack, E, nu, 0.6 * r2, r2, fields=fields, g=g)
    _s2, _J2, Jm2 = j_integral(mesh, disp, crack, E, nu, 0.3 * r2, 0.6 * r2, fields=fields, g=g)
    state = crack.get("state", "plane_strain")
    Ee = E / (1 - nu * nu) if state == "plane_strain" else E
    K = np.sqrt(np.maximum(J, 0.0) * Ee) * MPA_SQRT_M
    Ko, n_open = opening_k(mesh, disp, crack, Ee, 0.15 * r2, r2, g=g)
    rr, _sa, _la = _closest(g, mesh.nodes[np.unique(mesh.tets[:, :4])])
    return dict(s=s, J=J, J_mean=float(Jm), J_inner=float(Jm2),
                path_spread=float(abs(Jm - Jm2) / max(abs(Jm), 1e-300)),
                K=K, K_mean=float(np.sqrt(max(Jm, 0.0) * Ee) * MPA_SQRT_M), K_max=float(K.max()),
                K_opening=float(Ko * MPA_SQRT_M), n_open=n_open, r_out=r2, front_length=g["length"],
                depth=float(g["depth"]), state=state, closed=bool(g["closed"]),
                n_ring=int(((rr > 0.6 * r2) & (rr < r2)).sum()))


# ------------------------------------------------------------------------------------------ crack growth
# Fatigue crack growth, Paris law:  da/dN = C (dK)^m,  dK = (1 - R) K_max for R >= 0, = K_max for R < 0
# (K_max = K_I at the loads of the study; a/N in mm and cycles, dK in MPa sqrt(m) - the units C must be given in).
# The crack is advanced in equal steps in its own plane: the mesher cuts the ligament face at the new front
# position (core.mesher, geometry["crack_cut"]) and the strip behind it becomes crack face - free, like the rest
# of the crack - while the fixture stays on what is left of the ligament. K_I is computed again at every length
# by the J-integral; between the computed lengths ln K is interpolated linearly in ln(crack depth).
# A straight front moves parallel to itself (through cracks). A curved or closed front (penny, corner, surface
# crack) is followed point by point: the point with the largest K advances by the step length, every other point
# by step x (dK / dK_max)^m (Paris law; uniformly when no C, m are given), the new front is a spline through 24
# points, and the mesher cuts the ligament along it (curved_advance). The crack size of a curved front is the
# fitted radius of the start front plus the advance of the leading point; the cycles follow that point.
# Limits: the crack stays in its plane (no change of direction), constant-amplitude loading, no threshold and no
# retardation. Growth stops at the last step, or where K_max reaches the fracture toughness K_c if one is given.
# No C, m or K_c is built in.

def growth_settings(crack) -> dict | None:
    g = (crack or {}).get("growth") or {}
    if not g or int(g.get("steps", 0) or 0) < 1:
        return None
    out = dict(steps=int(g["steps"]), da=float(g.get("da", 0) or 0), C=float(g.get("C", 0) or 0),
               m=float(g.get("m", 0) or 0), R=float(g.get("R", 0) or 0), Kc=float(g.get("Kc", 0) or 0))
    if out["da"] <= 0:
        raise ValueError("Crack growth: the growth per step (mm) must be above zero.")
    if (out["C"] > 0) != (out["m"] > 0):
        raise ValueError("Crack growth: give both Paris constants C and m (or neither, for K against crack "
                         "length only).")
    if out["R"] >= 1:
        raise ValueError("Crack growth: the load ratio R must be below 1.")
    return out


def straight_front(tess, crack):
    """(front geometry, advance direction (3,), length of ligament ahead of the front in mm). Raises ValueError
    when the front is not one straight open line."""
    from ...core.mesher import GROW_OFFSET  # noqa: F401  (import check: the mesher supports the cut)
    g = geometry(tess, crack)
    l = g["seg_l"]
    if g["closed"] or np.abs(l - l[0]).max() > 1e-6 or np.abs(g["seg_t"] - g["seg_t"][0]).max() > 1e-6:
        raise ValueError("Crack growth needs a straight crack front (a through crack): this front is curved or "
                         "closed.")
    P = tess.nodes[np.unique(tess.face_tris(crack["ligament"]))]
    ahead = float(((P - g["pts"][0]) @ l[0]).max())
    return g, l[0], ahead


def advanced(tess, crack, adv, r2):
    """Set-up for the crack advanced by `adv` mm: (extra geometry keys for the mesher, crack dict)."""
    from ...core.mesher import GROW_OFFSET
    g, l, _ahead = straight_front(tess, crack)
    c = dict(crack, radius=r2)
    c.pop("growth", None)
    ref = []
    n = max(int(np.ceil(g["length"] / (0.75 * r2))), 1) + 1
    for s in np.linspace(0.0, 1.0, n):
        p = g["pts"][0] + s * (g["pts"][-1] - g["pts"][0]) + adv * l
        ref.append({"center": [float(x) for x in p], "radius": 1.5 * r2, "thickness": 3.0 * r2, "size": r2 / 6.0})
    extra = {"refine": ref}
    if adv > 0:
        extra["crack_cut"] = {"faces": [int(f) for f in crack["ligament"]],
                              "point": [float(x) for x in g["pts"][0] + adv * l], "normal": [float(x) for x in l]}
        c["faces"] = [int(f) for f in crack["faces"]] + [int(f) + GROW_OFFSET for f in crack["ligament"]]
    return extra, c


N_CTRL = 24


def is_straight(tess, crack):
    try:
        straight_front(tess, crack)
        return True
    except ValueError:
        return False


def _resample(P, closed, n=N_CTRL):
    """n points evenly spaced by arc length along the polyline P (closed: around the loop, no repeat)."""
    Q = np.vstack([P, P[:1]]) if closed else P
    d = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(Q, axis=0), axis=1))]
    u = np.linspace(0.0, d[-1], n + 1)[:-1] if closed else np.linspace(0.0, d[-1], n)
    return np.column_stack([np.interp(u, d, Q[:, k]) for k in range(3)])


def _normals(Q, closed, plane_n, g):
    """In-plane unit normal at every control point, pointing into the ligament (orientation from the mesh front
    geometry g, nearest segment)."""
    if closed:
        t = np.roll(Q, -1, axis=0) - np.roll(Q, 1, axis=0)
    else:
        t = np.gradient(Q, axis=0)
    t /= np.linalg.norm(t, axis=1)[:, None]
    l = np.cross(plane_n, t)
    l /= np.linalg.norm(l, axis=1)[:, None]
    _d, _s, l_ref = _closest(g, Q)
    return l * np.where(np.einsum("ij,ij->i", l, l_ref) >= 0, 1.0, -1.0)[:, None]


def circle_fit(P, plane_n):
    """Radius of the circle through the front points (least squares in the crack plane) and the relative spread of
    the points' distances from its centre."""
    e1 = P[-1] - P[0] if np.linalg.norm(P[-1] - P[0]) > 1e-9 else P[len(P) // 2] - P[0]
    e1 = e1 - (e1 @ plane_n) * plane_n
    e1 /= np.linalg.norm(e1)
    e2 = np.cross(plane_n, e1)
    x, y = (P - P[0]) @ e1, (P - P[0]) @ e2
    A = np.column_stack([2 * x, 2 * y, np.ones(len(x))])
    cx, cy, c0 = np.linalg.lstsq(A, x * x + y * y, rcond=None)[0]
    r = float(np.sqrt(max(c0 + cx * cx + cy * cy, 0.0)))
    dist = np.hypot(x - cx, y - cy)
    return r, float(np.abs(dist - r).max() / max(r, 1e-30)), P[0] + cx * e1 + cy * e2


UNIFORM_K = 0.97          # K along a circular front uniform to within the J-integral's accuracy -> grows as a circle


def curved_advance(tess, crack, Q, closed, r2, circle=None):
    """Set-up for a curved crack whose front runs through the control points Q (absolute, mm).
    circle = (centre (3,), radius): the front is that circle (cut along the exact cylinder)."""
    from ...core.mesher import GROW_OFFSET
    g = geometry(tess, crack)
    L = _normals(Q, closed, g["normal"], g)
    c = dict(crack, radius=r2)
    c.pop("growth", None)
    ref = _front_refine(Q, closed, r2)
    if circle is not None:
        # still a circle (to 0.2 %): cut along the exact cylinder, the crack inside or outside it
        cen, rad = np.asarray(circle[0], float), float(circle[1])
        mid = len(Q) // 2
        out_ = float(np.dot(L[mid], Q[mid] - cen)) > 0
        n_ = np.asarray(g["normal"], float)
        e1 = Q[mid] - cen
        e1 = e1 - np.dot(e1, n_) * n_
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(n_, e1)
        ang = np.arctan2((Q - cen) @ e2, (Q - cen) @ e1)
        margin = 0.35                      # rad beyond the front's ends: the arc must leave the part there
        cut = {"kind": "circle", "faces": [int(f) for f in crack["ligament"]], "center": [float(x) for x in cen],
               "radius": rad, "plane_normal": [float(x) for x in n_], "crack_inside": out_, "e1": e1.tolist(),
               "angles": [float(max(ang.min() - margin, -np.pi)), float(min(ang.max() + margin, np.pi))],
               "closed": bool(closed)}
    else:
        cut = {"kind": "curve", "faces": [int(f) for f in crack["ligament"]], "points": Q.tolist(), "l": L.tolist(),
               "closed": bool(closed), "plane_normal": [float(x) for x in g["normal"]]}
    extra = {"refine": ref, "crack_cut": cut}
    c["faces"] = [int(f) for f in crack["faces"]] + [int(f) + GROW_OFFSET for f in crack["ligament"]]
    return extra, c


def _front_refine(Q, closed, r2):
    """Refinement spheres along a front through Q (as for straight fronts: spacing 0.75 r, size r / 6)."""
    seg = np.linalg.norm(np.diff(np.vstack([Q, Q[:1]]) if closed else Q, axis=0), axis=1).sum()
    n = max(int(np.ceil(seg / (0.75 * r2))), 1) + 1
    P = _resample(Q, closed, n)
    return [{"center": [float(x) for x in p], "radius": 1.5 * r2, "thickness": 3.0 * r2, "size": r2 / 6.0} for p in P]


def _k_at(fr, mesh, crack, Q):
    """K (MPa sqrt(m)) of an evaluated solution at the control points: nearest front position, linear in arc length
    between the J stations."""
    g = geometry(mesh, crack)
    _d, s_at, _l = _closest(g, Q)
    s, K = np.asarray(fr["s"], float), np.asarray(fr["K"], float)
    if not g["closed"] and len(s) >= 4:
        # the end stations of an open front sit on its end surfaces (symmetry planes or free faces) with half
        # weight functions - not reliable (bench_fracture FR3 leaves them out too): use the inner stations and
        # carry their end values out to the front's ends
        s, K = s[1:-1], K[1:-1]
    if len(s) == 1:
        return np.full(len(Q), float(K[0]))
    o = np.argsort(s)
    return np.interp(s_at, s[o], K[o])


def ahead_of_front(tess, crack):
    """Ligament length (mm) ahead of the front: along the advance direction for a straight front, the smallest
    along the control points' normals for a curved one."""
    if is_straight(tess, crack):
        return straight_front(tess, crack)[2]
    g = geometry(tess, crack)
    return _ahead_curved(tess, crack, _resample(g["pts"], bool(g["closed"])), bool(g["closed"]))


def _ahead_curved(tess, crack, Q, closed):
    """Smallest length of ligament ahead of the front, measured along each control point's normal."""
    g = geometry(tess, crack)
    L = _normals(Q, closed, g["normal"], g)
    P = tess.nodes[np.unique(tess.face_tris(crack["ligament"]))]
    out = []
    for q, l in zip(Q, L):
        rel = P - q
        along = rel @ l
        side = np.linalg.norm(rel - np.outer(along, l), axis=1)
        sel = side < 0.25 * max(np.ptp(P, axis=0).max(), 1e-9)
        out.append(float(along[sel].max()) if sel.any() else 0.0)
    return min(out)


def delta_k(K, R):
    return np.asarray(K, float) * ((1.0 - R) if R >= 0 else 1.0)


def paris_cycles(depth, K, C, m, R, Kc=0.0):
    """Cycles to reach each computed crack depth (cumulative, first = 0) from K (MPa sqrt(m)) at those depths (mm):
    ln K against ln depth by a shape-preserving cubic through the points (a straight line with two points only),
    the integral of da / (C dK^m) by 400 sub-steps per interval.
    With Kc > 0 the integration ends where K reaches Kc. Returns (N (n,), depth at the end, reason)."""
    a, K = np.asarray(depth, float), np.asarray(K, float)
    N = np.zeros(len(a))
    curve = None
    if len(a) >= 3:                       # smooth, shape-preserving curve through ln K against ln a
        from scipy.interpolate import PchipInterpolator
        curve = PchipInterpolator(np.log(a), np.log(K))
    for i in range(len(a) - 1):
        x = np.linspace(a[i], a[i + 1], 401)
        if curve is not None:
            k = np.exp(curve(np.log(x)))
        else:
            p = np.log(K[i + 1] / K[i]) / np.log(a[i + 1] / a[i])
            k = K[i] * (x / a[i]) ** p
        if Kc > 0 and k.max() >= Kc:
            j = int(np.argmax(k >= Kc))
            f = 1.0 / (C * delta_k(k[:j + 1], R) ** m)
            N[i + 1:] = N[i] + (float(np.trapezoid(f, x[:j + 1])) if hasattr(np, "trapezoid") else float(np.trapz(f, x[:j + 1])))
            return N, float(x[j]), "toughness"
        f = 1.0 / (C * delta_k(k, R) ** m)
        N[i + 1] = N[i] + (float(np.trapezoid(f, x)) if hasattr(np, "trapezoid") else float(np.trapz(f, x)))
    return N, float(a[-1]), "steps"


def grow(study, geometry_dict, tess, workdir, solver, size, first=None, log=None) -> dict:
    """Advance the crack of a static study step by step with one solver.
    first: fracture.evaluate() result of the un-advanced crack if it was already solved (saves one solve).
    Returns dict(adv (mm, per step incl. 0), depth, K (MPa sqrt(m)), J, path_spread, nodes, cycles (or None),
    end_depth, reason ('steps' | 'toughness'), solver, settings)."""
    import copy
    import os
    from ...core import mesher
    from . import solvers
    gs = growth_settings(study.crack)
    if gs is None:
        raise ValueError("Crack growth is not switched on.")
    if not is_straight(tess, study.crack):
        # (the first solution is solved again: its J stations must be mapped on the solve mesh's own front)
        return _grow_curved(study, geometry_dict, tess, workdir, solver, size, gs, None, log)
    g0, _l, ahead = straight_front(tess, study.crack)
    r2 = float(study.crack.get("radius") or 0) or default_radius(g0)
    total = gs["steps"] * gs["da"]
    if total > ahead - 1.5 * r2:
        raise ValueError(f"Crack growth: {gs['steps']} steps of {gs['da']:g} mm = {total:g} mm, but only "
                         f"{ahead:.4g} mm of ligament is left and the J-integral needs {1.5 * r2:.3g} mm of it "
                         f"ahead of the front: grow by at most {max(ahead - 1.5 * r2, 0):.3g} mm in total.")
    say = log or (lambda s: None)
    rows = []
    for i in range(gs["steps"] + 1):
        adv = i * gs["da"]
        if i == 0 and first is not None:
            fr = first
        else:
            extra, c = advanced(tess, study.crack, adv, r2)
            wd = os.path.join(workdir, f"step{i:02d}")
            geo = dict(geometry_dict)
            geo["refine"] = list(geo.get("refine") or []) + extra["refine"]
            if "crack_cut" in extra:
                geo["crack_cut"] = extra["crack_cut"]
            m = mesher.run_mesher(geo, "mesh2" if study.quadratic else "mesh", size, 0.4, os.path.join(wd, "mesh"))
            st = copy.deepcopy(study)
            st.crack = c
            r = solvers.run(solver, st, m, os.path.join(wd, solver.replace(" ", "_")))
            fr = evaluate(m, r.disp, st)
            fr["nodes"] = len(m.nodes)
        rows.append((adv, fr["depth"], fr["K_mean"], fr["J_mean"], fr["path_spread"], fr.get("nodes", 0)))
        say(f"  {solver}: crack +{adv:.4g} mm (depth {fr['depth']:.4g} mm): K_I {fr['K_mean']:.4g} MPa sqrt(m), "
            f"rings {fr['path_spread'] * 100:.2f} % apart")
    a = np.array(rows)
    out = dict(adv=a[:, 0], depth=a[:, 1], K=a[:, 2], J=a[:, 3], path_spread=a[:, 4], nodes=a[:, 5], cycles=None,
               end_depth=float(a[-1, 1]), reason="steps", solver=solver, settings=gs)
    if gs["C"] > 0:
        N, end, why = paris_cycles(a[:, 1], a[:, 2], gs["C"], gs["m"], gs["R"], gs["Kc"])
        out.update(cycles=N, end_depth=end, reason=why)
    elif gs["Kc"] > 0 and a[:, 2].max() >= gs["Kc"]:
        j = int(np.argmax(a[:, 2] >= gs["Kc"]))
        out.update(end_depth=float(a[j, 1]), reason="toughness")
    return out


def _grow_curved(study, geometry_dict, tess, workdir, solver, size, gs, first, log):
    import copy
    import os
    from ...core import mesher
    from . import solvers
    say = log or (lambda s: None)
    g0 = geometry(tess, study.crack)
    r2 = float(study.crack.get("radius") or 0) or default_radius(g0)
    closed = bool(g0["closed"])
    Q = _resample(g0["pts"], closed)
    total = gs["steps"] * gs["da"]
    ahead = _ahead_curved(tess, study.crack, Q, closed)
    if total > ahead - 1.5 * r2:
        raise ValueError(f"Crack growth: {gs['steps']} steps of {gs['da']:g} mm = {total:g} mm, but only "
                         f"{ahead:.4g} mm of ligament is left ahead of the front and the J-integral needs {1.5 * r2:.3g}"
                         f" mm of it: grow by at most {max(ahead - 1.5 * r2, 0):.3g} mm in total.")
    rad, spread, cen0 = circle_fit(g0["pts"], g0["normal"])
    size0 = rad if spread < 0.05 else float(g0["depth"])
    circ = (cen0, rad) if spread < 2e-3 else None             # the front nodes lie on a circle
    rows, fronts = [], [Q.copy()]
    lead = 0.0
    for i in range(gs["steps"] + 1):
        if i == 0 and first is not None:
            fr, m, c = first, None, study.crack
        else:
            if i == 0:
                # the start: refined along the front like every later step (no cut)
                m, c = None, dict(study.crack, radius=r2)
                c.pop("growth", None)
                geo = dict(geometry_dict)
                geo["refine"] = list(geo.get("refine") or []) + _front_refine(Q, closed, r2)
            else:
                extra, c = curved_advance(tess, study.crack, Q, closed, r2, circle=circ)
                geo = dict(geometry_dict)
                geo["refine"] = list(geo.get("refine") or []) + extra["refine"]
                geo["crack_cut"] = extra["crack_cut"]
            wd = os.path.join(workdir, f"step{i:02d}")
            m = mesher.run_mesher(geo, "mesh2" if study.quadratic else "mesh", size, 0.4, os.path.join(wd, "mesh"))
            st = copy.deepcopy(study)
            st.crack = c
            r = solvers.run(solver, st, m, os.path.join(wd, solver.replace(" ", "_")))
            fr = evaluate(m, r.disp, st)
            fr["nodes"] = len(m.nodes)
        mesh_now = m if m is not None else tess
        Kq = _k_at(fr, mesh_now, c, Q)
        rows.append((lead, size0 + lead, float(Kq.max()), fr["J_mean"], fr["path_spread"], fr.get("nodes", 0),
                     float(Kq.min() / Kq.max())))
        say(f"  {solver}: front +{lead:.4g} mm at its leading point: K_I {Kq.min():.4g} .. {Kq.max():.4g} MPa sqrt(m),"
            f" rings {fr['path_spread'] * 100:.2f} % apart")
        if i == gs["steps"]:
            break
        if gs["C"] > 0 and gs["Kc"] > 0 and Kq.max() >= gs["Kc"]:
            break
        g_now = geometry(mesh_now, c)
        L = _normals(Q, closed, g_now["normal"], g_now)
        if circ is not None and Kq.min() / Kq.max() >= UNIFORM_K:
            # K uniform along a circular front (within the J-integral's accuracy): it grows as a circle
            cen, rr_ = circ
            circ = (cen, rr_ + gs["da"])
            v = Q - cen
            v = v - np.outer(v @ g_now["normal"], g_now["normal"])
            Q = cen + v / np.linalg.norm(v, axis=1)[:, None] * circ[1]
        else:
            circ = None
            w = (Kq / Kq.max()) ** gs["m"] if gs["C"] > 0 else np.ones(len(Kq))
            Q = Q + (gs["da"] * w)[:, None] * L
        lead += gs["da"]
        fronts.append(Q.copy())
    a = np.array(rows)
    out = dict(adv=a[:, 0], depth=a[:, 1], K=a[:, 2], J=a[:, 3], path_spread=a[:, 4], nodes=a[:, 5],
               K_ratio=a[:, 6], fronts=[f.tolist() for f in fronts], curved=True, size0=size0,
               cycles=None, end_depth=float(a[-1, 1]), reason="steps", solver=solver, settings=gs)
    if gs["C"] > 0:
        N, end, why = paris_cycles(a[:, 1], a[:, 2], gs["C"], gs["m"], gs["R"], gs["Kc"])
        out.update(cycles=N, end_depth=end, reason=why)
    elif gs["Kc"] > 0 and a[:, 2].max() >= gs["Kc"]:
        j = int(np.argmax(a[:, 2] >= gs["Kc"]))
        out.update(end_depth=float(a[j, 1]), reason="toughness")
    return out


def check(study, tess):
    """Raise ValueError when the crack set-up cannot be evaluated (called before the run)."""
    c = study.crack
    if not c.get("faces") or not c.get("ligament"):
        raise ValueError("Crack: pick the crack face(s) and the ligament face(s).")
    if set(c["faces"]) & set(c["ligament"]):
        raise ValueError("Crack: a face cannot be both crack face and ligament.")
    g = geometry(tess, c)
    held = {int(f) for fx in study.fixtures if fx.kind in ("roller", "fix_x", "fix_y", "fix_z") for f in fx.faces}
    if not set(int(f) for f in c["ligament"]) <= held:
        raise ValueError("Crack: the ligament is the symmetry plane ahead of the crack - give it a Roller/Slider "
                         "fixture (or Fixed X / Y / Z along its normal).")
    loaded = {int(f) for obj in list(study.fixtures) + list(study.loads) for f in obj.faces}
    if set(int(f) for f in c["faces"]) & loaded:
        raise ValueError("Crack: the crack face must be free - no fixture and no load on it.")
    r2 = float(c.get("radius") or 0)
    if r2 and r2 > 0.9 * g["depth"]:
        raise ValueError(f"Crack: the J-integral radius {r2:g} mm is too large for a crack about {g['depth']:.3g} mm "
                         "deep - use at most 0.9 x the depth (0 = automatic, 0.3 x the depth).")
    gs = growth_settings(c)
    if gs:
        ahead = ahead_of_front(tess, c)
        rr = r2 or default_radius(g)
        if gs["steps"] * gs["da"] > ahead - 1.5 * rr:
            raise ValueError(f"Crack growth: {gs['steps']} steps of {gs['da']:g} mm is more than the ligament allows "
                             f"({ahead:.4g} mm left, {1.5 * rr:.3g} mm of it needed ahead of the front): grow by at "
                             f"most {max(ahead - 1.5 * rr, 0):.3g} mm in total.")
        if gs["steps"] > 40:
            raise ValueError("Crack growth: at most 40 steps (every step is a new mesh and a solve per solver).")
    return g
