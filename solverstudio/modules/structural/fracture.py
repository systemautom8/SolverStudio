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

Along a curved front the direction of crack advance l is a smooth field: at every front node the normal of the front
there (in the crack plane), interpolated between the two nodes of the nearest front segment; at the ends of an open
front it lies in the surface the front ends on (a symmetry plane or a free face), so Q never points out of the body.

The crack can also be given by its size instead of CAD faces: an embedded penny-shaped or elliptical crack in a
symmetry plane (study.crack["model"] = "embedded", see "embedded crack by size" below); the mesher then cuts the
plane along the ellipse. Its exact K_I in an infinite body (Irwin) is reported next to the computed one.

Limits: mode I only (the crack plane must be a symmetry plane of geometry AND loading), isotropic linear elastic,
small strain, no crack-face pressure, no thermal strains (crack growth: see below). Tetrahedra.
"""
from __future__ import annotations

import numpy as np

from .stress import _dN10

MPA_SQRT_M = 1.0 / np.sqrt(1000.0)          # MPa sqrt(mm) -> MPa sqrt(m)
# the trapezoidal rule: numpy.trapezoid (NumPy 2; numpy.trapz is gone from the Windows venv's NumPy 2.5), trapz on an
# older NumPy (the WSL environments)
_trapz = getattr(np, "trapezoid", None) or np.trapz
# 4-point Gauss rule for the tetrahedron (degree 2), barycentric (a, b, b, b)
_GA, _GB = 0.5854101966249685, 0.1381966011250105
_GP = np.array([[_GB, _GB, _GB], [_GA, _GB, _GB], [_GB, _GA, _GB], [_GB, _GB, _GA]])     # (r, s, t)
_DN4 = np.array([[-1, -1, -1], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)


def active(study) -> bool:
    c = getattr(study, "crack", None) or {}
    if is_embedded(c):
        return bool(c.get("plane"))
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
    """Unit normal of the (flat) faces, and the largest deviation of a triangle normal from it. Every triangle's
    normal is turned to agree with the largest one's (as plane_of): the picking tessellation's triangles are not
    oriented, and summed as they were they cancelled - "not in one plane" for a flat crack plane (review 2026-12-24).
    On a solve mesh (triangles oriented outward) this is the outward normal, as before."""
    P, t = mesh.nodes, mesh.face_tris(faces)
    nn = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])
    ln = np.linalg.norm(nn, axis=1)
    nn = nn[ln > 0]
    nn = nn * np.where(nn @ nn[int(np.argmax(ln[ln > 0]))] >= 0, 1.0, -1.0)[:, None]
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
                depth=mesh.face_area(crack["faces"]) / length,
                node_l=_node_directions(mesh, crack, ids, P, closed, n, l))


def _node_directions(mesh, crack, ids, P, closed, n, seg_l):
    """Direction of crack advance at every front node: normal to the front there (central difference of the
    neighbouring nodes), in the crack plane, on the ligament side. At the ends of an open front it is turned into
    the surface the front ends on (the line where that surface meets the crack plane), so the virtual crack extension
    stays in the body - on a symmetry plane or a free face. On a straight front this is the segments' own direction."""
    if len(P) < 2:
        return seg_l.copy()
    if closed:
        tn = np.roll(P, -1, axis=0) - np.roll(P, 1, axis=0)
    else:
        tn = np.gradient(P, axis=0)
    tn /= np.linalg.norm(tn, axis=1)[:, None]
    nl = np.cross(n, tn)
    nl /= np.linalg.norm(nl, axis=1)[:, None]
    # the same side as the neighbouring segments (their direction was checked against the ligament)
    ref = (seg_l + np.roll(seg_l, 1, axis=0)) if closed else np.vstack([seg_l[:1], seg_l[:-1] + seg_l[1:], seg_l[-1:]])
    nl *= np.where(np.einsum("ij,ij->i", nl, ref) >= 0, 1.0, -1.0)[:, None]
    if not closed:
        own = set(int(f) for f in list(crack["faces"]) + list(crack["ligament"]))
        keep = ~np.isin(mesh.tri_face, list(own))
        for k in (0, len(P) - 1):
            m = _end_surface_normal(mesh, int(ids[k]), keep)
            if m is None:
                continue
            d = np.cross(n, m)                         # the line in both the crack plane and the end surface
            if np.linalg.norm(d) < 1e-6:
                continue
            d /= np.linalg.norm(d)
            nl[k] = d if d @ nl[k] >= 0 else -d
    return nl


def _end_surface_normal(mesh, node, keep):
    """Unit normal of the outer surface at an end node of the front (the boundary triangles there that are neither
    crack face nor ligament), or None when they do not form one plane (an edge or a corner of the part)."""
    sel = keep & (mesh.tris == node).any(axis=1)
    t = mesh.tris[sel]
    if not len(t):
        return None
    P = mesh.nodes
    nn = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])
    nn = nn[np.linalg.norm(nn, axis=1) > 0]
    if not len(nn):
        return None
    nn /= np.linalg.norm(nn, axis=1)[:, None]
    nn *= np.where(nn @ nn[0] >= 0, 1.0, -1.0)[:, None]
    m = nn.mean(axis=0)
    m /= np.linalg.norm(m)
    if float(np.min(nn @ m)) < 0.999:                 # not one plane (within 2.6 deg)
        return None
    return m


def _closest(g, X):
    """For points X (N,3): distance to the front, arc length of the closest front point, advance direction there
    (interpolated between the front nodes, geometry()["node_l"])."""
    N = len(X)
    best = np.full(N, np.inf)
    s_at = np.zeros(N)
    k_at = np.zeros(N, np.int64)
    u_at = np.zeros(N)
    s0 = np.r_[0.0, np.cumsum(g["seg_len"])]
    for k in range(len(g["a"])):
        ab = g["b"][k] - g["a"][k]
        u = np.clip(((X - g["a"][k]) @ ab) / (ab @ ab), 0.0, 1.0)
        d = np.linalg.norm(X - (g["a"][k] + u[:, None] * ab), axis=1)
        m = d < best
        best[m], s_at[m], k_at[m], u_at[m] = d[m], s0[k] + u[m] * g["seg_len"][k], k, u[m]
    nl = g.get("node_l")
    if nl is None:
        l_at = g["seg_l"][k_at]
    else:
        l_at = (1.0 - u_at)[:, None] * nl[k_at] + u_at[:, None] * nl[(k_at + 1) % len(nl)]
        l_at /= np.linalg.norm(l_at, axis=1)[:, None]
    return best, s_at, l_at


def front_point(g, s):
    """Points (K, 3) on the front polyline at arc lengths s (wrapping round a closed front)."""
    s = np.asarray(s, float)
    s0 = np.r_[0.0, np.cumsum(g["seg_len"])]
    if g["closed"]:
        s = np.mod(s, g["length"])
    k = np.clip(np.searchsorted(s0, s, side="right") - 1, 0, len(g["a"]) - 1)
    u = np.clip((s - s0[k]) / g["seg_len"][k], 0.0, 1.0)
    return g["a"][k] + u[:, None] * (g["b"][k] - g["a"][k])


def default_radius(g, mesh=None) -> float:
    """Outer radius of the integration ring: 30 % of the crack depth (crack-face area / front length)."""
    return 0.3 * float(g["depth"])


def refine_balls(points, r2) -> list:
    """Mesher refinement balls along a front through `points` for the J-integral radius r2: element size r2 / 6
    within 1.5 r2 (each ring several elements wide), then a grading ball of size r2 / 2 within 4 r2. Without the
    grading ball the size jumped from r2 / 6 to the part's element size within 3 r2 and K_I came out 1.2 % (penny)
    to 2.8 % (a/c = 0.5 ellipse) low along the whole front; with it 0.3 % and 0.45 % (bench_crack_curved_front,
    measured 2026-12-11). The fine balls come first (refine[0] describes the front's elements)."""
    P = [[float(x) for x in p] for p in points]
    return ([{"center": p, "radius": 1.5 * r2, "thickness": 3.0 * r2, "size": r2 / 6.0} for p in P]
            + [{"center": p, "radius": 4.0 * r2, "thickness": 6.0 * r2, "size": r2 / 2.0} for p in P])


def refinement(tess, crack) -> list:
    """Local mesh refinement along the crack front for the mesher (geometry["refine"]): balls along the front with
    element size (outer radius) / 6, so each ring of the J-integral is several elements wide (refine_balls)."""
    g = geometry(tess, crack)
    r2 = float(crack.get("radius") or 0) or default_radius(g)
    n = max(int(np.ceil(g["length"] / (0.75 * r2))), 1) + 1
    s0 = np.r_[0.0, np.cumsum(g["seg_len"])]
    pts = []
    for s in np.linspace(0.0, g["length"], n):
        k = min(int(np.searchsorted(s0, s, side="right")) - 1, len(g["a"]) - 1)
        pts.append(g["a"][k] + (s - s0[k]) / g["seg_len"][k] * (g["b"][k] - g["a"][k]))
    return refine_balls(pts, r2)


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
        den = float(_trapz(weight_s(ss), ss))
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
    path_spread, K (per station, MPa sqrt(m)), K_mean, K_max, K_min, K_opening, r_out, front_length, state, n_ring,
    pts (station points)); an embedded crack adds phi (parametric angle of every station, rad) and, when the loads
    give a nominal tension across the crack plane, sigma_nom (MPa) and K_exact (Irwin, infinite body, per station)."""
    crack = study.crack
    emb = is_embedded(crack)
    if emb:
        crack = face_crack(crack)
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
    out = dict(s=s, J=J, J_mean=float(Jm), J_inner=float(Jm2),
               path_spread=float(abs(Jm - Jm2) / max(abs(Jm), 1e-300)),
               K=K, K_mean=float(np.sqrt(max(Jm, 0.0) * Ee) * MPA_SQRT_M), K_max=float(K.max()), K_min=float(K.min()),
               K_opening=float(Ko * MPA_SQRT_M), n_open=n_open, r_out=r2, front_length=g["length"],
               depth=float(g["depth"]), state=state, closed=bool(g["closed"]),
               n_ring=int(((rr > 0.6 * r2) & (rr < r2)).sum()), pts=front_point(g, s))
    if emb:
        out["phi"] = phi_of(study.crack, out["pts"])
        sig = nominal_stress(study, mesh)
        if sig is not None and sig > 0:
            _C, _e1, _e2, _n, c, a = embedded_axes(study.crack)
            out.update(sigma_nom=sig, K_exact=irwin_k(out["phi"], a, c, sig) * MPA_SQRT_M)
    return out


# ------------------------------------------------------------------------------------------ embedded crack by size
# A penny-shaped or elliptical crack in a symmetry plane of the model, given by its size instead of CAD faces:
#     study.crack = {"model": "embedded", "plane": [faces of the model in the crack plane - the symmetry plane, held
#                    by a Roller], "center": [x, y, z] (on that plane), "dir": [x, y, z] (in the plane), "c": semi-axis
#                    along dir (mm), "a": semi-axis across it (mm; a = c: penny), "radius", "state", "growth" (as for
#                    the face-picked crack), and what prepare() derives from the geometry once: "normal", "angles"
#                    (parametric angles that span the front plus a margin), "closed"}
# The mesher cuts the plane faces along the ellipse (core.mesher crack_cut kind "ellipse"): inside it they become the
# free crack face (tag + GROW_OFFSET), outside it they stay the ligament, so their Roller holds only that part. From
# the mesh on it is the half model above with {"faces": [plane + GROW_OFFSET], "ligament": plane} (face_crack).
# A centre on the edge of the plane faces gives a half or a quarter of the crack (quarter / eighth models: the other
# symmetry planes cut it), a centre inside them the whole crack (closed front).
# The exact K_I of the same crack in an infinite body under remote tension s normal to it (Irwin 1962, from Green &
# Sneddon; NASA TM-83200 eqs. 1 and 10; Saouma eqs. 4.17-4.21 - docs/research_closeout_flow_fracture_battery.md 4.1-4.2):
#     K_I(phi) = s sqrt(pi a) / E(k) [ (a/c)^2 cos^2 phi + sin^2 phi ]^(1/4),   k^2 = 1 - (a/c)^2,  a <= c,
# phi the parametric angle from the major axis (point = centre + c cos phi e_major + a sin phi e_minor), E(k) the
# complete elliptic integral of the second kind; a penny (a = c): K_I = (2 / pi) s sqrt(pi a) all along the front.
# It is shown with s = the nominal tension across the crack plane (applied normal load / area of the plane in the
# model) - a reference, equal to the computed K only for a crack small against the part under uniform tension.

N_ELLIPSE = 1440            # points round the ellipse for the checks against the faces (0.25 deg apart)
CUT_MARGIN = 0.35           # rad the ellipse cut runs on beyond the ends of an open front (outside the part there)


def is_embedded(crack) -> bool:
    return isinstance(crack, dict) and crack.get("model") == "embedded"


def _unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def embedded_axes(crack):
    """(centre, e_major, e_minor, normal, c, a) of an embedded crack, c >= a (the semi-axes sorted), e_minor = normal
    x e_major."""
    n = _unit(crack["normal"])
    d = np.asarray(crack.get("dir") or [1.0, 0.0, 0.0], float)
    d = d - (d @ n) * n
    if np.linalg.norm(d) < 1e-9 * max(1.0, float(np.linalg.norm(crack.get("dir") or [1.0]))):
        if abs(float(crack["c"]) - float(crack.get("a") or crack["c"])) > 1e-12 * float(crack["c"]):
            raise ValueError("Crack: the direction of the first semi-axis must lie in the crack plane (it is normal "
                             "to the plane).")
        d = np.cross(n, [1.0, 0.0, 0.0] if abs(n[0]) < 0.9 else [0.0, 1.0, 0.0])     # a penny: any direction
    e1 = d / np.linalg.norm(d)
    e2 = np.cross(n, e1)
    c, a = float(crack["c"]), float(crack.get("a") or crack["c"])
    if a > c:
        e1, e2, c, a = e2, -e1, a, c
    return np.asarray(crack["center"], float), e1, e2, n, c, a


def ellipse_points(crack, phi):
    """Points (N, 3) of the crack's edge at the parametric angles phi (rad, from the major axis)."""
    C, e1, e2, _n, c, a = embedded_axes(crack)
    phi = np.asarray(phi, float)
    return C + np.outer(c * np.cos(phi), e1) + np.outer(a * np.sin(phi), e2)


def phi_of(crack, X):
    """Parametric angle (rad, 0 .. 2 pi, from the major axis) of points X at or near the crack's edge."""
    C, e1, e2, _n, c, a = embedded_axes(crack)
    V = np.asarray(X, float) - C
    return np.mod(np.arctan2((V @ e2) / a, (V @ e1) / c), 2 * np.pi)


def irwin_k(phi, a, c, sigma):
    """Exact K_I (MPa sqrt(mm)) along an elliptical crack, semi-axes a, c (mm, either order), in an infinite body
    under remote tension sigma (MPa) normal to it, at parametric angles phi from the major axis (Irwin 1962)."""
    from scipy.special import ellipe
    a, c = min(float(a), float(c)), max(float(a), float(c))
    Ek = float(ellipe(1.0 - (a / c) ** 2))              # scipy's argument is m = k^2
    phi = np.asarray(phi, float)
    return sigma * np.sqrt(np.pi * a) / Ek * ((a / c) ** 2 * np.cos(phi) ** 2 + np.sin(phi) ** 2) ** 0.25


def plane_of(tess, faces):
    """(point, unit normal, largest normal deviation, largest distance from the plane) of faces that must form one
    plane. The picking tessellation's triangles are not oriented: every normal is turned to agree with the largest."""
    P, t = tess.nodes, tess.face_tris(faces)
    if not len(t):
        raise ValueError("Crack: pick the face(s) of the model in the crack plane (the symmetry plane).")
    nn = np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])
    ln = np.linalg.norm(nn, axis=1)
    ok = ln > 0
    nn, t = nn[ok] / ln[ok][:, None], t[ok]
    k = int(np.argmax(ln[ok]))
    nn *= np.where(nn @ nn[k] >= 0, 1.0, -1.0)[:, None]
    n = nn.mean(axis=0)
    n /= np.linalg.norm(n)
    p0 = P[np.unique(t)].mean(axis=0)
    return p0, n, float(np.max(1.0 - nn @ n)), float(np.abs((P[np.unique(t)] - p0) @ n).max())


def _in_faces(tess, faces, X, n):
    """True where points X (N, 3) of the plane with normal n lie on the faces (inside one of their triangles)."""
    P, t = tess.nodes, tess.face_tris(faces)
    u = np.cross(n, [1.0, 0.0, 0.0])
    if np.linalg.norm(u) < 0.5:
        u = np.cross(n, [0.0, 1.0, 0.0])
    u /= np.linalg.norm(u)
    v = np.cross(n, u)
    A = np.stack([P[t] @ u, P[t] @ v], axis=-1)                   # (T, 3, 2)
    x = np.stack([np.asarray(X, float) @ u, np.asarray(X, float) @ v], axis=-1)
    a0, d1, d2 = A[:, 0], A[:, 1] - A[:, 0], A[:, 2] - A[:, 0]
    det = d1[:, 0] * d2[:, 1] - d1[:, 1] * d2[:, 0]
    keep = np.abs(det) > 0
    A, a0, d1, d2, det = A[keep], a0[keep], d1[keep], d2[keep], det[keep]
    out = np.zeros(len(x), bool)
    if not len(A):
        return out
    tol = 1e-7
    # the triangles binned on a grid over their extent: every point is tested against those of its cell only
    lo, hi = A.reshape(-1, 2).min(axis=0), A.reshape(-1, 2).max(axis=0)
    span = np.maximum(hi - lo, 1e-12)
    lo, hi = lo - 1e-9 * span, hi + 1e-9 * span
    nb = int(np.clip(np.sqrt(len(A)), 1, 256))
    cell = (hi - lo) / nb
    t_lo = np.clip(np.floor((A.min(axis=1) - lo) / cell).astype(int), 0, nb - 1)
    t_hi = np.clip(np.floor((A.max(axis=1) - lo) / cell).astype(int), 0, nb - 1)
    bins = {}
    for k in range(len(A)):
        for i in range(t_lo[k, 0], t_hi[k, 0] + 1):
            for j in range(t_lo[k, 1], t_hi[k, 1] + 1):
                bins.setdefault(i * nb + j, []).append(k)
    inb = np.all((x >= lo) & (x <= hi), axis=1)
    ij = np.clip(np.floor((x - lo) / cell).astype(int), 0, nb - 1)
    key = np.where(inb, ij[:, 0] * nb + ij[:, 1], -1)
    order = np.argsort(key, kind="stable")
    ks, first = np.unique(key[order], return_index=True)
    bounds = list(first) + [len(order)]
    for q, kk in enumerate(ks):
        tri = bins.get(int(kk)) if kk >= 0 else None
        if not tri:
            continue
        idx = order[bounds[q]:bounds[q + 1]]
        tri = np.asarray(tri)
        r = x[idx, None, :] - a0[None, tri]
        l1 = (r[..., 0] * d2[None, tri, 1] - r[..., 1] * d2[None, tri, 0]) / det[None, tri]
        l2 = (d1[None, tri, 0] * r[..., 1] - d1[None, tri, 1] * r[..., 0]) / det[None, tri]
        out[idx] = ((l1 >= -tol) & (l2 >= -tol) & (l1 + l2 <= 1 + tol)).any(axis=1)
    return out


def embedded_front(tess, crack, area=True, area_grid=240):
    """The part of the ellipse that lies on the plane faces: dict(pts (N, 3), phi (N,), closed, length, normal,
    angles [lo, hi] for the mesher's cut, area (crack face area, counted on area_grid^2 cells) and depth (area / front
    length) when area=True). Raises ValueError (a message for the user) when the crack cannot be made from these
    inputs."""
    plane = [int(f) for f in crack.get("plane") or []]
    if not plane:
        raise ValueError("Crack: pick the face(s) of the model in the crack plane (the symmetry plane).")
    if float(crack.get("c", 0) or 0) <= 0 or float(crack.get("a", 0) or 0) <= 0:
        raise ValueError("Crack: give the semi-axes (radius) of the crack, above 0 mm.")
    p0, n, dev, off = plane_of(tess, plane)
    size = float(np.ptp(tess.nodes, axis=0).max())
    if dev > 1e-3 or off > 1e-6 * size + 1e-9:
        raise ValueError("Crack: the picked faces are not one flat plane - the crack lies in a flat symmetry plane "
                         "of the model.")
    C = np.asarray(crack["center"], float)
    dist = abs(float((C - p0) @ n))
    if dist > 1e-6 * size + 1e-9:
        raise ValueError(f"Crack: the centre is {dist:.4g} mm off the plane of the picked face(s) - put it on that "
                         "plane.")
    phi = np.linspace(0.0, 2 * np.pi, N_ELLIPSE, endpoint=False)
    for _turn in range(2):
        cr = dict(crack, normal=[float(x) for x in n])
        Cc, e1, e2, _n, c, a = embedded_axes(cr)
        X = ellipse_points(cr, phi)
        ins = _in_faces(tess, plane, X, n)
        if not ins.any():
            raise ValueError("Crack: its edge does not cross the picked face(s) - check the centre and the size (a "
                             "crack larger than the face, or beside it).")
        # the normal's sign is free: choose it so that the angles of a part-front (half / quarter crack) count up
        # from the major axis into the part (a quarter crack: phi 0 .. 90 deg)
        if ins.all() or float(((X[ins] - Cc) @ e2).sum()) >= 0 or _turn:
            break
        n = -n
    closed = bool(ins.all())
    if closed:
        idx = np.arange(N_ELLIPSE)
        phis = phi
        lo, hi = -np.pi, np.pi
    else:
        starts = np.nonzero(ins & ~np.roll(ins, 1))[0]
        if len(starts) != 1:
            raise ValueError("Crack: its edge leaves and re-enters the picked face(s) - the crack front would be in "
                             "several pieces. Make the crack smaller or move it.")
        m = int(ins.sum())
        idx = (starts[0] + np.arange(m)) % N_ELLIPSE
        phis = phi[starts[0]] + 2 * np.pi / N_ELLIPSE * np.arange(m)            # increasing, may pass 2 pi
        step = 2 * np.pi / N_ELLIPSE
        lo, hi = float(phis[0] - step - CUT_MARGIN), float(phis[-1] + step + CUT_MARGIN)
        if hi - lo > 1.8 * np.pi:
            lo, hi = -np.pi, np.pi
    pts = X[idx]
    seg = np.linalg.norm(np.diff(np.vstack([pts, pts[:1]]) if closed else pts, axis=0), axis=1)
    out = dict(pts=pts, phi=np.mod(phis, 2 * np.pi), closed=closed, length=float(seg.sum()), normal=n,
               angles=[float(lo), float(hi)], semi=(c, a))
    if area:
        # crack face = the ellipse's inside on the faces: counted on a grid of cells over the ellipse
        k = int(area_grid)
        uu = (np.arange(k) + 0.5) / k * 2 - 1
        U, V = np.meshgrid(uu, uu)
        inside = U ** 2 + V ** 2 < 1.0
        G = Cc + np.outer(c * U[inside], e1) + np.outer(a * V[inside], e2)
        on = _in_faces(tess, plane, G, n)
        out["area"] = float(on.sum()) * (2 * c / k) * (2 * a / k)
        out["depth"] = out["area"] / max(out["length"], 1e-30)
    return out


def prepare(tess, crack):
    """Check an embedded crack against the geometry and store what the mesher needs ("normal", "angles", "closed").
    Returns the completed crack dict; raises ValueError with a message for the user."""
    fr = embedded_front(tess, crack, area=False)
    return dict(crack, normal=[float(x) for x in fr["normal"]], angles=[float(x) for x in fr["angles"]],
                closed=bool(fr["closed"]))


def face_crack(crack) -> dict:
    """The face-based crack of an embedded crack on its mesh: crack face = the plane faces inside the ellipse
    (tag + GROW_OFFSET), ligament = the rest of them."""
    from ...core.mesher import GROW_OFFSET
    plane = [int(f) for f in crack["plane"]]
    out = {"faces": [f + GROW_OFFSET for f in plane], "ligament": plane, "radius": float(crack.get("radius") or 0),
           "state": crack.get("state", "plane_strain")}
    if crack.get("growth"):
        out["growth"] = dict(crack["growth"])
    return out


def imprint(crack) -> dict:
    """The mesher's cut (geometry["crack_cut"], kind "ellipse") that makes an embedded crack's faces."""
    if "angles" not in crack or "normal" not in crack:
        raise ValueError("Crack: the embedded crack was not checked against the geometry (Crack panel > OK).")
    C, e1, _e2, n, c, a = embedded_axes(crack)
    return {"kind": "ellipse", "faces": [int(f) for f in crack["plane"]], "center": [float(x) for x in C],
            "e1": [float(x) for x in e1], "radius": float(c), "radius2": float(a),
            "plane_normal": [float(x) for x in n], "crack_inside": True,
            "angles": [float(x) for x in crack["angles"]], "closed": bool(crack.get("closed"))}


def embedded_refinement(tess, crack, fr=None) -> list:
    """Mesher refinement along an embedded crack's front (as refinement() for a face-picked crack)."""
    fr = fr or embedded_front(tess, crack)
    r2 = float(crack.get("radius") or 0) or 0.3 * fr["depth"]
    return _front_refine(fr["pts"], fr["closed"], r2)


def nominal_stress(study, mesh):
    """Nominal tension across the crack plane of an embedded crack (MPa): the applied loads' resultant along the
    plane's normal, pulling away from it, over the area of the plane in the model (ligament + crack face). None when
    a load is not a force or a pressure."""
    crack = face_crack(study.crack)
    P = mesh.nodes
    t = mesh.face_tris(list(crack["faces"]) + list(crack["ligament"]))
    if not len(t):
        return None
    nn = 0.5 * np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]])      # outward normal x area
    area = float(np.linalg.norm(nn, axis=1).sum())
    n_out = _unit(nn.sum(axis=0))
    F = np.zeros(3)
    for ld in study.loads:
        if ld.kind == "force":
            F += float(ld.value) * _unit(ld.direction)
        elif ld.kind == "pressure":
            tt = mesh.face_tris(ld.faces)
            F -= float(ld.value) * 0.5 * np.cross(P[tt[:, 1]] - P[tt[:, 0]], P[tt[:, 2]] - P[tt[:, 0]]).sum(axis=0)
        else:
            return None
    return float(-(F @ n_out) / area) if area > 0 else None


def embedded_ahead(tess, crack, fr):
    """Smallest length of ligament ahead of an embedded crack's front (mm), along the ellipse's outward normal."""
    plane = [int(f) for f in crack["plane"]]
    cr = dict(crack, normal=[float(x) for x in fr["normal"]])
    _C, e1, e2, n, c, a = embedded_axes(cr)
    sel = np.linspace(0, len(fr["pts"]) - 1, min(len(fr["pts"]), 36)).astype(int)
    phi = fr["phi"][sel]
    N = np.outer(np.cos(phi) / c, e1) + np.outer(np.sin(phi) / a, e2)
    N /= np.linalg.norm(N, axis=1)[:, None]
    size = float(np.ptp(tess.nodes, axis=0).max())
    d = np.linspace(0.0, size, 401)[1:]
    X = (fr["pts"][sel][:, None, :] + d[None, :, None] * N[:, None, :]).reshape(-1, 3)
    ins = _in_faces(tess, plane, X, n).reshape(len(sel), len(d))
    first_out = np.where(ins.all(axis=1), len(d), np.argmin(ins, axis=1))
    return float(min(d[k - 1] if k > 0 else 0.0 for k in first_out))


def grow_embedded(study, geometry_dict, mesh, workdir, solver, size, log=None) -> dict:
    """Crack growth of an embedded crack with one solver: the curved-front growth below on the crack as the mesher
    made it - `mesh` (a mesh with the ellipse cut) gives the start front; step 0 is meshed with the ellipse cut, every
    later step with the cut along the advanced front (everything inside it becomes crack face)."""
    import copy
    st = copy.deepcopy(study)
    st.crack = face_crack(study.crack)
    geo = dict(geometry_dict, crack_cut=imprint(study.crack))
    return grow(st, geo, mesh, workdir, solver, size, first=None, log=log)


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
    n = max(int(np.ceil(g["length"] / (0.75 * r2))), 1) + 1
    ref = refine_balls([g["pts"][0] + s * (g["pts"][-1] - g["pts"][0]) + adv * l for s in np.linspace(0.0, 1.0, n)], r2)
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
    """Refinement spheres along a front through Q (as for straight fronts: spacing 0.75 r, refine_balls)."""
    seg = np.linalg.norm(np.diff(np.vstack([Q, Q[:1]]) if closed else Q, axis=0), axis=1).sum()
    n = max(int(np.ceil(seg / (0.75 * r2))), 1) + 1
    return refine_balls(_resample(Q, closed, n), r2)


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
    if not np.all(np.isfinite(K) & (K > 0)):
        # review 2026-12-24: K = 0 (no opening) went into log(K) and 1 / K^m - cycles NaN / inf without a word
        i = int(np.argmax(~(np.isfinite(K) & (K > 0))))
        raise ValueError(f"Crack growth: K_I is zero at a crack depth of {a[i]:.4g} mm - the load does not open the "
                         "crack there (a compressive load, or one along the crack plane): there is no fatigue growth "
                         "to count.")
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
            N[i + 1:] = N[i] + float(_trapz(f, x[:j + 1]))
            return N, float(x[j]), "toughness"
        f = 1.0 / (C * delta_k(k, R) ** m)
        N[i + 1] = N[i] + float(_trapz(f, x))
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
        if not np.all(np.isfinite(Kq)) or float(Kq.max()) <= 0:
            # review 2026-12-24: K / K.max() was NaN here and moved the whole front to NaN (the next mesh failed)
            raise ValueError(f"Crack growth: K_I is zero all along the front (crack +{lead:.4g} mm) - the load does "
                             "not open the crack (a compressive load, or one along the crack plane): it does not grow.")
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


def _held_along(study, normal) -> set:
    """Faces held along the crack plane's normal: a Roller / Slider (the solvers take its axis from the face), or a
    Fixed X / Y / Z whose axis is that normal. Review 2026-12-24: any Fixed X / Y / Z was taken, so a ligament held
    in its own plane (not a symmetry condition) was computed with the half model's factor 2, without a word."""
    n = np.abs(np.asarray(normal, float))
    return {int(f) for fx in study.fixtures
            if fx.kind == "roller" or (fx.kind in ("fix_x", "fix_y", "fix_z") and n["xyz".index(fx.kind[-1])] > 0.999)
            for f in fx.faces}


def check(study, tess):
    """Raise ValueError when the crack set-up cannot be evaluated (called before the run)."""
    c = study.crack
    if is_embedded(c):
        return _check_embedded(study, tess)
    if not c.get("faces") or not c.get("ligament"):
        raise ValueError("Crack: pick the crack face(s) and the ligament face(s).")
    if set(c["faces"]) & set(c["ligament"]):
        raise ValueError("Crack: a face cannot be both crack face and ligament.")
    g = geometry(tess, c)
    held = _held_along(study, g["normal"])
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


def _check_embedded(study, tess):
    """check() for an embedded crack: the front from the inputs (embedded_front), the Roller on the plane, the radius
    and the room for growth. Returns the front dict."""
    c = study.crack
    fr = embedded_front(tess, c)
    if "angles" not in c or "normal" not in c:
        raise ValueError("Crack: open the Crack panel and press OK once (the crack is checked against the geometry).")
    plane = {int(f) for f in c["plane"]}
    held = _held_along(study, fr["normal"])
    if not plane <= held:
        raise ValueError("Crack: the crack plane is a symmetry plane of the model - give its face(s) a Roller/Slider "
                         "fixture (or Fixed X / Y / Z along its normal). Inside the crack the faces are left free "
                         "automatically.")
    r2 = float(c.get("radius") or 0)
    if r2 and r2 > 0.9 * fr["depth"]:
        raise ValueError(f"Crack: the J-integral radius {r2:g} mm is too large for a crack about {fr['depth']:.3g} mm "
                         "deep - use at most 0.9 x the depth (0 = automatic, 0.3 x the depth).")
    gs = growth_settings(c)
    if gs:
        ahead = embedded_ahead(tess, c, fr)
        rr = r2 or 0.3 * fr["depth"]
        if gs["steps"] * gs["da"] > ahead - 1.5 * rr:
            raise ValueError(f"Crack growth: {gs['steps']} steps of {gs['da']:g} mm is more than the ligament allows "
                             f"({ahead:.4g} mm left, {1.5 * rr:.3g} mm of it needed ahead of the front): grow by at "
                             f"most {max(ahead - 1.5 * rr, 0):.3g} mm in total.")
        if gs["steps"] > 40:
            raise ValueError("Crack growth: at most 40 steps (every step is a new mesh and a solve per solver).")
    return fr
