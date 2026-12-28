"""The automatic mesh: which element sizes a part gets when nobody touches the mesh, how many elements that makes, and
whether the solvers have the memory for it. One rule for the window, the design study, the convergence check and the tests
(until 2026-12-25 a quarter of the smallest side or 1/60 of the diagonal, whatever the part looked like: a 1 mm hole in a
100 mm block got three elements around it, and nobody had measured what that does to the stress).

What the rule looks at comes from the picking tessellation, which every opened part has:
  * the sides and the diagonal of the part's box, its volume and surface;
  * the wall thickness: straight lines through the part from points spread evenly over its surface;
  * the round faces: radius, area, and whether they are hollow (a bore, an inner fillet: there the stress peaks) or not.

What the numbers mean for the user is measured in tests/bench_auto_mesh.py; the element count is compared with real meshes in
tests/check_mesh_size.py."""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np

CIRCLE = 24                # elements around a full circle of a hollow face
WALL = 2.0                 # the largest element, in wall thicknesses
KEEP_RATIO = 0.4           # smallest / largest element of a part without small hollow radii (the "blended" mesher's default)
BUDGET = 60_000            # the automatic mesh stays near this many tetrahedra: a minute and about 2 GB for the slowest solver
GROWTH = 0.4               # away from a small feature the elements get larger by at most this much per mm (mesher._grow)
PER_VOLUME = 8.5           # tetrahedra of size h in a volume h^3
PER_AREA = 4.0             # tetrahedra of size h on a surface h^2 of a sheet with one layer of elements (both sides counted)


@dataclass(frozen=True)
class AutoMesh:
    """Largest and smallest element (mm), elements per circle, the expected number of tetrahedra, and plain sentences about
    what this mesh does not resolve."""
    size: float
    smallest: float
    circle: int
    elements: float = 0.0
    notes: tuple = field(default=())

    def gmsh(self):
        """(size, smallest / largest, elements per circle) as mesher.run_mesher takes them."""
        return self.size, self.smallest / self.size, self.circle

    def scaled(self, factor):
        """The same mesh with every element `factor` times as large - around the holes too."""
        return replace(self, size=self.size * factor, smallest=self.smallest * factor, circle=around(self.circle, factor))


def around(circle, factor):
    """Elements per circle when all elements get `factor` times as large (0 = sizes not taken from the curvature)."""
    return max(int(round(circle / factor)), 4) if circle else 0


# ---------------------------------------------------------------- what the tessellation says about the part
@dataclass
class Facts:
    sides: np.ndarray      # the box, sorted, mm
    diagonal: float
    volume: float
    surface: float
    wall: float            # mm: a tenth of the surface has a thinner wall than this
    rounds: np.ndarray     # one row per round face: radius (mm), area (mm2), 1 = hollow / 0 = not


def facts(tess, rays=400):
    P, T = np.asarray(tess.nodes, float), np.asarray(tess.tris, np.int64)[:, :3]
    face = np.asarray(tess.tri_face)
    # a face between two bonded bodies is inside the part
    inner = np.asarray(tess.interfaces).reshape(-1, 3)[:, 0] if len(getattr(tess, "interfaces", ())) else []
    keep = ~np.isin(face, inner)
    T, face = T[keep], face[keep]
    side = np.sort(P[T].reshape(-1, 3).max(0) - P[T].reshape(-1, 3).min(0)) if len(T) else np.zeros(3)
    X = P[T]
    nv = np.cross(X[:, 1] - X[:, 0], X[:, 2] - X[:, 0])
    area = 0.5 * np.linalg.norm(nv, axis=1)
    ok = area > 1e-12 * max(float(area.max(initial=0.0)), 1e-300)
    X, nv, area, face, T = X[ok], nv[ok] / (2 * area[ok])[:, None], area[ok], face[ok], T[ok]
    wall, inward = _walls(X, nv, area, face, rays)
    # volume: every triangle turned so that its normal points out (the tessellation's triangles are not)
    sign = np.ones(len(X))
    for f, s in inward.items():
        sign[face == f] = -s
    vol = abs(float(np.einsum("ij,ij->i", X[:, 0] - P.mean(0), nv).dot(area * sign))) / 3.0
    box = float(np.prod(np.maximum(side, 1e-12)))
    if not 1e-4 * box < vol <= 1.001 * box:
        vol = box
    return Facts(side, float(np.linalg.norm(side)), vol, float(area.sum()), wall, _rounds(tess, X, nv, area, face, T, inward))


def _walls(X, nv, area, face, rays):
    """(wall thickness that a tenth of the surface stays below, {face: +1 / -1 = the material lies along + / - its
    triangles' normals}): from points spread evenly over the surface, and one on every face, straight through the part."""
    if not len(X):
        return 0.0, {}
    c = np.cumsum(area)
    pick = np.searchsorted(c, (np.arange(rays) + 0.5) / rays * c[-1])
    largest = {}
    for k in np.argsort(area, kind="stable"):
        largest[int(face[k])] = int(k)
    extra = np.array(sorted(set(largest.values()) - set(pick.tolist())), np.int64)
    if len(extra) > 1500:                                       # (thousands of tiny faces: the largest ones)
        extra = extra[np.argsort(-area[extra])[:1500]]
    at = np.concatenate([np.minimum(pick, len(X) - 1), extra])
    O, D = X[at].mean(axis=1), nv[at]
    fwd, n_fwd, back, n_back = _through(X, O, D, at)
    inside = np.where(n_fwd % 2 == 1, np.where(n_back % 2 == 0, 1, 0), np.where(n_back % 2 == 1, -1, 0))
    t = np.where(inside > 0, fwd, np.where(inside < 0, back, np.nan))
    votes = {}
    for k, s in zip(at, inside):
        votes[int(face[k])] = votes.get(int(face[k]), 0) + int(s)
    t = np.sort(t[:rays][np.isfinite(t[:rays])])
    return (float(t[int(0.1 * len(t))]) if len(t) else 0.0), {f: (1 if v > 0 else -1) for f, v in votes.items() if v}


def _through(X, O, D, own, chunk=64):
    """Lines O + s D against the triangles X (Moeller - Trumbore): nearest hit and number of hits ahead and behind."""
    e1, e2 = X[:, 1] - X[:, 0], X[:, 2] - X[:, 0]
    tiny = 1e-9 * float(np.abs(X).max() or 1.0)
    out = [np.full(len(O), np.nan), np.zeros(len(O), int), np.full(len(O), np.nan), np.zeros(len(O), int)]
    for a in range(0, len(O), chunk):
        o, d = O[a:a + chunk], D[a:a + chunk]
        p = np.cross(d[:, None, :], e2[None])
        det = np.einsum("rta,ta->rt", p, e1)
        with np.errstate(divide="ignore", invalid="ignore"):
            inv = 1.0 / det
            s = o[:, None, :] - X[None, :, 0]
            u = np.einsum("rta,rta->rt", s, p) * inv
            q = np.cross(s, e1[None])
            v = np.einsum("ra,rta->rt", d, q) * inv
            t = np.einsum("ta,rta->rt", e2, q) * inv
        hit = (np.abs(det) > 1e-12) & (u >= 0) & (v >= 0) & (u + v <= 1)
        hit[np.arange(len(o)), own[a:a + chunk]] = False
        for sgn, i in ((1, 0), (-1, 2)):
            h = hit & (sgn * t > tiny)
            dist = np.where(h, sgn * t, np.inf)
            near = dist.min(axis=1)
            # a line through a triangle's edge hits two triangles at the same place: one hit
            order = np.sort(dist, axis=1)
            new = np.isfinite(order) & np.concatenate([np.ones((len(o), 1), bool), np.diff(np.where(
                np.isfinite(order), order, 0.0), axis=1) > 1e-7 * (1 + np.where(np.isfinite(order), order, 0.0)[:, 1:])], 1)
            out[i][a:a + chunk] = np.where(np.isfinite(near), near, np.nan)
            out[i + 1][a:a + chunk] = new.sum(axis=1)
    return out


def _rounds(tess, X, nv, area, face, T, inward):
    """Radius, area and "hollow" of every round face. From the CAD model where the mesher wrote it (MeshData.round_faces),
    from the angles between neighbouring triangles otherwise (STL, tests)."""
    got = getattr(tess, "round_faces", None)
    if got is not None and len(got):
        return np.asarray(got, float).reshape(-1, 4)[:, 1:]
    n = int(T.max(initial=0)) + 1
    a, b, c = T, np.roll(T, -1, axis=1), np.roll(T, -2, axis=1)
    key = (np.minimum(a, b) * n + np.maximum(a, b)).ravel()
    tri = np.repeat(np.arange(len(T)), 3)
    o = np.argsort(key, kind="stable")
    ks = key[o]
    first = np.flatnonzero(np.r_[True, ks[1:] != ks[:-1]])
    first = first[np.diff(np.r_[first, len(ks)]) == 2]
    i, j = o[first], o[first + 1]
    same = face[tri[i]] == face[tri[j]]
    i, j = i[same], j[same]
    if not len(i):
        return np.zeros((0, 3))
    # the two triangles at an edge: angle between them, distance of their circumcentres across the edge -> radius
    n1, n2 = nv[tri[i]], nv[tri[j]]
    flip = np.where(a.ravel()[i] == a.ravel()[j], -1.0, 1.0)      # the two run the edge the same way: opposite sides out
    cosang = np.clip(np.einsum("ka,ka->k", n1, n2) * flip, -1, 1)
    ang = np.arccos(cosang)
    x1, x2 = X[tri[i], i % 3], X[tri[i], (i + 1) % 3]
    L = np.linalg.norm(x2 - x1, axis=1)

    def cot(t, k):
        p, q, r = X[t, k], X[t, (k + 1) % 3], X[t, (k + 2) % 3]
        u, w = p - r, q - r
        return np.einsum("ka,ka->k", u, w) / np.maximum(np.linalg.norm(np.cross(u, w), axis=1), 1e-300)
    across = 0.5 * L * (cot(tri[i], i % 3) + cot(tri[j], j % 3))
    bent = (ang > math.radians(1.0)) & (across > 1e-9 * L)
    R = np.where(bent, across / (2 * np.sin(np.maximum(ang, 1e-9) / 2)), np.inf)
    # hollow: the neighbour's far corner stands out of this triangle's plane on the empty side
    far = X[tri[j], (j + 2) % 3]
    up = np.einsum("ka,ka->k", far - x1, n1)
    out = []
    f_of = face[tri[i]]
    for f in np.unique(f_of[bent]):
        m = (f_of == f) & bent
        mat = inward.get(int(f), 0)
        out.append((float(np.quantile(R[m], 0.1)), float(area[face == f].sum()),
                    1.0 if mat * float(np.sum(up[m])) < 0 else 0.0))
    return np.array(out, float).reshape(-1, 3)


# ---------------------------------------------------------------- number of elements
def estimate(fact, size, smallest, circle, growth=GROWTH):
    """Expected number of tetrahedra. Uniform part: by volume, or by surface where the wall is thinner than an element. Round
    faces with smaller elements: added over the distance in which the elements grow back to the full size."""
    if size <= 0:
        return 0.0
    n = max(PER_VOLUME * fact.volume / size ** 3, PER_AREA * fact.surface / size ** 2)
    most = max(PER_VOLUME * fact.volume / smallest ** 3, PER_AREA * fact.surface / smallest ** 2) if smallest > 0 else np.inf
    if not circle or not len(fact.rounds):
        return n
    for r, a, hollow in fact.rounds:
        s = min(max(2 * math.pi * r / circle, smallest), size)
        if s >= 0.97 * size:
            continue
        depth = (size - s) / growth
        if not hollow:
            depth = min(depth, r)
        d = np.linspace(0.0, depth, 60)
        h = s + growth * d
        ring = a * (1 + d / r) if hollow else a * np.maximum(1 - d / r, 0.0)
        long = a / (2 * math.pi * r) if hollow else np.inf       # how deep a bore is: through a sheet there is one layer only
        dens = PER_VOLUME / h ** 3 * np.maximum(1.0, 2 * PER_AREA / PER_VOLUME * h / long)
        n += float(np.trapezoid(ring * (dens - PER_VOLUME / size ** 3), d))
    return float(min(n, most))


# ---------------------------------------------------------------- the rule
def base_size(fact):
    """A quarter of the smallest side of the part's box or 1/60 of its diagonal, whichever is larger."""
    return max(float(fact.sides[0]) / 4, fact.diagonal / 60)


def automatic(tess, budget=BUDGET):
    """The mesh a part gets when nobody touches the mesh."""
    fact = tess if isinstance(tess, Facts) else facts(tess)
    notes = []
    size = base_size(fact)
    # thin walls: not more than WALL thicknesses long, as far as the budget goes
    if fact.wall > 0 and size > WALL * fact.wall:
        size = _within(lambda h: estimate(fact, h, KEEP_RATIO * h, 0), WALL * fact.wall, size, 0.5 * budget)
        if size > 1.05 * WALL * fact.wall:
            notes.append(f"walls of {fact.wall:.3g} mm get elements {size / fact.wall:.0f} times as long as they are thick: "
                         "for sheet metal use a Shell study")
    smallest = KEEP_RATIO * size
    hollow = fact.rounds[fact.rounds[:, 2] > 0.5, 0] if len(fact.rounds) else np.zeros(0)
    if len(hollow):
        want = 2 * math.pi * float(hollow.min()) / CIRCLE
        if want < smallest:
            smallest = _within(lambda s: estimate(fact, size, s, CIRCLE), max(want, 1e-3 * size), smallest, budget)
            if smallest > 1.05 * want:
                notes.append(f"holes and inner fillets with a radius below {smallest * CIRCLE / 2 / math.pi:.2g} mm get fewer "
                             f"than {CIRCLE} elements per circle: use a smaller size to read the stress there")
    return AutoMesh(size, smallest, CIRCLE, estimate(fact, size, smallest, CIRCLE), tuple(notes))


def _within(count, low, high, budget):
    """The smallest size between low and high whose expected number of elements stays within the budget (high at worst)."""
    if count(low) <= budget:
        return low
    if count(high) >= budget:
        return high
    a, b = math.log(low), math.log(high)
    for _ in range(40):
        m = 0.5 * (a + b)
        a, b = (a, m) if count(math.exp(m)) <= budget else (m, b)
    return math.exp(b)
