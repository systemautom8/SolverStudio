"""Answers of a 3-D free-surface study that are known without a simulation. compare.py holds every engine's result
against them, one engine at a time.

Why: both SPH engines err in the same direction at a coarse spacing (they hold the water a little off every surface), so
their agreement does not show it. Until 2026-12-25 a box that floats 50 mm deep was called VERIFIED at 34 and 31 mm.

  * A body at rest on the water displaces its own mass of water (Archimedes), and its weight and the lift act on one
    line: its depth and its tilt follow from the CAD body alone (hydrostatics).
  * A position on the water that a small push makes worse is no rest position (metacentric height below zero).
  * A moving body follows the motion given - every corner of it: a wheel turning about its own centre at the wrong
    speed, or the wrong way round, keeps its centre in place.
  * Water neither appears nor disappears: the particles at the start fill the water bodies of the model, and all of them
    are still in the model at the end.
  * Water in a tank stands, on average over its surface, at the level its volume comes to.

Limits (set 2026-12-25, before the first run was held against them):
  half a particle spacing for a level, a depth and the height of the farthest corner of a tilted body: a particle stands
  for a cube of water one spacing wide, so its surface is not known better than to half of it (bench F1 has judged the
  draft with the same limit since 2026-12-22); a tenth of a spacing for a motion that is given; 5 % for the amount of
  water at the start, the tolerance of this study's benchmarks (F1, F2, F4); 1 % for water that leaves the model: less
  than that changes a level by less than the spacing shows.
Lengths in mm, volumes in mm3, masses in kg.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from . import geom

RHO_WATER = 1000.0                       # kg/m3, both engines

LEVEL_DP = 0.5                           # allowed: level, depth, corner height, x the particle spacing
MOTION_DP = 0.1                          # allowed: distance from the motion given, x the particle spacing
START_WATER = 0.05                       # allowed: water at the start against the CAD bodies
LOST_WATER = 0.01                        # allowed: water that left the model
NEUTRAL = 0.005                          # a metacentric height within this part of the body's size counts as zero: a
#                                          round body may lie any way up (and its facets make it a little uneven)


@dataclass
class Check:
    """One result of one engine against its known answer."""
    key: str                             # the same for every engine: one row of the table
    label: str
    value: float
    exact: float
    allowed: float
    error: float
    wrong: str                           # what it means and what to do, when error > allowed

    @property
    def ok(self):
        return bool(self.error <= self.allowed)          # (NaN: not ok)


# ------------------------------------------------------------------------------------- hydrostatics of a closed body
def _wet(T, h):
    """(V, M) of the part of the closed body T (triangles, outward) below the level z = h: its volume, and its first
    moment about the level, the integral of z - h. Exact: by the divergence theorem with fields along z that vanish on
    the cut only the body's own surface counts; max(h - z, 0) and its square are integrated over each triangle in closed
    form."""
    g = np.sort(h - T[:, :, 2], axis=1)                                          # depth of the corners, ascending
    az = 0.5 * np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])[:, 2]              # area seen from above, signed
    a, b, c = g.T
    m1, m2 = np.zeros(len(T)), np.zeros(len(T))
    full = a >= 0
    m1[full] = (a + b + c)[full] / 3.0
    m2[full] = (a * a + b * b + c * c + a * b + b * c + c * a)[full] / 6.0
    one = ~full & (b <= 0) & (c > 0)                                             # one corner under water
    f = c[one] ** 2 / ((c - a)[one] * (c - b)[one])
    m1[one], m2[one] = c[one] / 3.0 * f, c[one] ** 2 / 6.0 * f
    two = ~full & (b > 0)                                                        # one corner above it
    f = a[two] ** 2 / ((a - b)[two] * (a - c)[two])
    m1[two] = (a + b + c)[two] / 3.0 - a[two] / 3.0 * f
    m2[two] = (a * a + b * b + c * c + a * b + b * c + c * a)[two] / 6.0 - a[two] ** 2 / 6.0 * f
    return float(-(az * m1).sum()), float(0.5 * (az * m2).sum())


def level_for(T, V):
    """The water level (mm) at which the closed body T has the volume V (mm3) under water."""
    lo, hi = float(T[:, :, 2].min()), float(T[:, :, 2].max())
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if _wet(T, mid)[0] < V:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def _turn(v):
    """Rotation matrix of the rotation vector v (rad)."""
    th = float(np.linalg.norm(v))
    if th < 1e-15:
        return np.eye(3)
    k = np.asarray(v, float) / th
    K = np.array([[0, -k[2], k[1]], [k[2], 0, -k[0]], [-k[1], k[0], 0]])
    return np.eye(3) + np.sin(th) * K + (1 - np.cos(th)) * K @ K


def hydrostatics(T, mass):
    """The rest position on still water of the closed body T (triangles where it is now) of the given mass (kg):

    level   the water level at which it displaces its own mass where it is now
    gm      metacentric height (mm) of its least stable direction there: below zero a small push turns it over
    lean    the small turn (rad, about x and y through its centre) from here to the position in which weight and lift
            act on one line; none about an axis with a metacentric height of about zero (a round body may lie any
            way up)
    None when the body is heavier than water: it sinks.

    At a fixed displaced mass the energy of the body and the water is m g (height of its centre of gravity - height of
    the centre of the displaced water): its slope over a turn is the lever arm between weight and lift, its curvature
    the metacentric height. Both by central differences over turns of 0.02 rad."""
    V, cen = geom.signed_volume(T), geom.mass_props(T, 1000.0)[1] * 1e3
    need = mass / RHO_WATER * 1e9
    if need >= V:
        return None

    def energy(ax, ay):                                           # mm (divided by m g)
        X = (T - cen) @ _turn([ax, ay, 0.0]).T + cen
        h = level_for(X, need)
        W, M = _wet(X, h)
        return cen[2] - (h + M / W)
    d = 0.02
    e0 = energy(0, 0)
    xp, xm, yp, ym = energy(d, 0), energy(-d, 0), energy(0, d), energy(0, -d)
    g = np.array([xp - xm, yp - ym]) / (2 * d)
    hxy = (energy(d, d) - energy(d, -d) - energy(-d, d) + energy(-d, -d)) / (4 * d * d)
    w, U = np.linalg.eigh(np.array([[(xp - 2 * e0 + xm) / d ** 2, hxy], [hxy, (yp - 2 * e0 + ym) / d ** 2]]))
    size = float(np.linalg.norm(np.ptp(T.reshape(-1, 3), axis=0)))
    a = U.T @ g
    stiff = w > NEUTRAL * size
    return dict(level=level_for(T, need), gm=float(w[0]), lean=U @ np.where(stiff, -a / np.where(stiff, w, 1.0), 0.0))


# ---------------------------------------------------------------------------------------------------------- the water
class Columns:
    """The dp x dp columns of the particles P (mm). Per column that holds any: xy its middle, top the height of its
    highest particle, full whether all four neighbours hold water too (a column at a wall may be cut by it)."""

    def __init__(self, P, dp):
        self.dp = dp
        self.i0 = np.floor(P[:, :2].min(0) / dp).astype(np.int64) - 1 if len(P) else np.zeros(2, np.int64)
        q = np.floor(P[:, :2] / dp).astype(np.int64) - self.i0
        self.n = q.max(0) + 2 if len(P) else np.array([1, 1])                    # (an empty rim all round)
        key = q[:, 0] * self.n[1] + q[:, 1]
        o = np.lexsort((P[:, 2], key))
        k = key[o]
        last = np.r_[k[1:] != k[:-1], True] if len(P) else np.zeros(0, bool)
        self.key, self.top, self.P, self.at = k[last], P[o][last, 2], P, q
        self.xy = (np.stack([self.key // self.n[1], self.key % self.n[1]], 1) + self.i0 + 0.5) * dp
        u = self.key
        self.full = np.isin(u + 1, u) & np.isin(u - 1, u) & np.isin(u + self.n[1], u) & np.isin(u - self.n[1], u)

    def level(self, use):
        """(mean height of the water surface over the columns `use`, its unevenness), mm; None where they are too few.

        By weight: what stands above a height 2 to 3 spacings below the surface, particles x their volume, per area.
        The highest particle of every column reads disordered water too low - by 0.15 spacings at a scatter of 0.3,
        by 0.25 on a real run (check C9, 2026-12-25). Water stands in layers along a wall: so that it does not matter
        where the edge of the region cuts them, a particle counts from 0 to 1 over the outermost spacing."""
        dp, n = self.dp, self.n
        R = np.zeros(n + 1, bool)
        R[self.key[use] // n[1], self.key[use] % n[1]] = True
        N = np.zeros(n + 1)                                                      # its corners with water all round
        N[1:, 1:] = R[1:, 1:] & R[:-1, 1:] & R[1:, :-1] & R[:-1, :-1]
        if N.sum() < 10:
            return None
        i, j = self.at.T
        u, v = (self.P[:, :2] / dp - self.i0 - self.at).T
        w = (1 - v) * ((1 - u) * N[i, j] + u * N[i + 1, j]) + v * ((1 - u) * N[i, j + 1] + u * N[i + 1, j + 1])
        k = w > 0
        o = np.argsort(self.P[k, 2])
        z, above = self.P[k, 2][o], np.r_[np.cumsum(w[k][o][::-1])[::-1], 0.0]
        z0 = np.median(self.top[use]) - dp * (2 + (np.arange(16) + 0.5) / 16)
        z0 = np.maximum(z0, z[0] - 0.5 * dp)                                     # (shallower water: from its floor)
        lev = float(np.mean(z0 + dp * above[np.searchsorted(z, z0)] / N.sum()))
        return lev, float(np.subtract(*np.percentile(self.top[use], [95, 5])))


class Lines:
    """Vertical lines through the model on a regular grid, and where they enter and leave each body: volumes of any CAD
    shape (water less the solids in it), exact in height, to about the grid's spacing at upright faces."""

    def __init__(self, tess, n=300):
        P = np.asarray(tess.nodes, float)
        self.lo, hi = P.min(0), P.max(0)
        self.s = float(max(hi[0] - self.lo[0], hi[1] - self.lo[1]) / n)
        # (a little off the middle of the cells: a line exactly on the edge between two triangles counts twice or never)
        self.nx = max(1, int(round((hi[0] - self.lo[0]) / self.s)))
        self.ny = max(1, int(round((hi[1] - self.lo[1]) / self.s)))
        self.dx, self.dy = (hi[0] - self.lo[0]) / self.nx, (hi[1] - self.lo[1]) / self.ny
        self.x = self.lo[0] + (np.arange(self.nx) + 0.5 + 1.234e-4) * self.dx
        self.y = self.lo[1] + (np.arange(self.ny) + 0.5 + 2.345e-4) * self.dy
        self.area = self.dx * self.dy

    def spans(self, bodies, inside=()):
        """(line, from, to) of every stretch of the lines that is outside all of bodies - and, when given, in one of
        inside."""
        L, Z, Sb, Si = [], [], [], []
        for T, is_solid in [(T, True) for T in bodies] + [(T, False) for T in inside]:
            a, z, s = geom.crossings(T, self.x, self.y)
            L.append(a)
            Z.append(z)
            Sb.append(s if is_solid else 0 * s)
            Si.append(0 * s if is_solid else s)
        if not L:
            return np.zeros(0, np.int64), np.zeros(0), np.zeros(0)
        L, Z, Sb, Si = (np.concatenate(q) for q in (L, Z, Sb, Si))
        o = np.lexsort((Z, L))
        L, Z, B, In = L[o], Z[o], np.cumsum(Sb[o]), np.cumsum(Si[o])
        same = np.r_[L[1:] == L[:-1], False]
        nxt = np.r_[Z[1:], np.inf]
        # above the last crossing of a line everything is open: a free stretch without an end
        free = (B == 0) & ((In > 0) & same if len(inside) else True)
        return L[free], Z[free], np.where(same, nxt, np.inf)[free]


def bodies_at(st, tess, r=None, k=-1):
    """{tag: triangles (mm)} of every solid body, where engine result r has it in frame k (None: as drawn)."""
    out = {}
    for b in tess.bodies:
        if st.role(b).role not in ("wall", "moving", "floating"):
            continue
        T = geom.body_tris(tess, b)
        if r is not None and b in (r.get("poses") or {}):
            R, t = r["poses"][b]
            T = T @ np.asarray(R[k]).T + np.asarray(t[k])
        out[b] = T
    return out


def cad_water(st, tess, lines=None):
    """Volume (mm3) of the water bodies less the solids standing in them (the start of the study)."""
    lines = lines or Lines(tess)
    water = [geom.body_tris(tess, b) for b in tess.bodies if st.role(b).role == "fluid"]
    _l, a, b = lines.spans(list(bodies_at(st, tess).values()), water)
    return float((b - a).sum() * lines.area)


def left_model(F, tess, dp):
    """How many of the particles F (mm) are outside the model: beyond its sides or below it by more than 2 spacings
    (above it they may fall back)."""
    P = np.asarray(tess.nodes, float)
    lo, hi = P.min(0) - 2 * dp, P.max(0) + 2 * dp
    return int(((F[:, :2] < lo[:2]).any(1) | (F[:, :2] > hi[:2]).any(1) | (F[:, 2] < lo[2])).sum())


def tail_frames(t, most=15):
    """Frames of the last 20 % of the run, at most `most` of them, evenly spread."""
    t = np.asarray(t, float)
    k = np.nonzero(t >= t[-1] - 0.2 * (t[-1] - t[0]) - 1e-9)[0]
    return k if len(k) <= most else k[np.unique(np.linspace(0, len(k) - 1, most).round().astype(int))]


def still_level(st, tess, r, V, lines):
    """(level of engine result r, level its water comes to), mm, of water that has come to rest at the end of the run:
    the mean height of its open surface against the level at which the space between the solids, where the water stands,
    holds the volume V (mm3). None while it is not at rest (its centre still rises or sinks, or its surface is more than
    3 spacings uneven)."""
    dp, frames = st.dp, tail_frames(r["t"])
    F = np.asarray(r["fluid"][-1], float) * 1e3
    if len(F) < 100:
        return None
    if np.ptp([1e3 * float(np.asarray(r["fluid"][k])[:, 2].mean(dtype=float)) for k in frames]) > 0.25 * dp:
        return None
    L, A, B = lines.spans(list(bodies_at(st, tess, r).values()))               # the free stretches, line by line upward
    lo = lines.lo
    n = np.ceil((F.max(0) - lo) / dp).astype(int) + 3
    if n.min() < 1 or float(n[0]) * n[1] * n[2] > 5e7:
        return None
    # those the water stands in: with a particle in them no more than two spacings to the side (the engines keep the
    # water up to about one spacing off a wall)
    wet = np.zeros(tuple(n + [4, 4, 1]), np.int32)
    q = np.floor((F - lo) / dp).astype(int)
    q = q[(q >= 0).all(1)]
    for i in range(5):
        for j in range(5):
            wet[q[:, 0] + i, q[:, 1] + j, q[:, 2] + 1] = 1
    wet = np.cumsum(wet, axis=2)
    ix = np.floor((lines.x[L // lines.ny] - lo[0]) / dp).astype(int) + 2
    iy = np.floor((lines.y[L % lines.ny] - lo[1]) / dp).astype(int) + 2
    here = (ix < wet.shape[0]) & (iy < wet.shape[1])
    za = np.clip(np.floor((A - lo[2]) / dp), 0, n[2]).astype(int)
    zb = np.clip(np.ceil((B - lo[2]) / dp), 0, n[2]).astype(int)
    has = np.zeros(len(L), bool)
    has[here] = (wet[ix[here], iy[here], zb[here]] > wet[ix[here], iy[here], za[here]])
    if not has.any():
        return None
    a, b = float(A[has].min()), float(F[:, 2].max() + 10 * dp)
    for _ in range(60):
        h = 0.5 * (a + b)
        if float((np.minimum(B[has], h) - A[has]).clip(0).sum()) * lines.area < V:
            a = h
        else:
            b = h
    moving = [t for t in bodies_at(st, tess) if st.role(t).role != "wall"]
    lev, uneven = [], []
    for k in frames:
        col = Columns(np.asarray(r["fluid"][k], float) * 1e3, dp)
        xy, top, full = col.xy, col.top, col.full
        at = bodies_at(st, tess, r, k) if moving else {}
        for t in moving:                                       # not the water under a body that floats or moves ...
            X = at[t].reshape(-1, 3)
            full &= ~((xy > X.min(0)[:2] - dp) & (xy < X.max(0)[:2] + dp)).all(1)
        # ... nor under a wall: the stretch it stands in ends close above it
        i, j = ((xy - lo[:2]) / [lines.dx, lines.dy]).astype(int).T
        full &= (i >= 0) & (i < lines.nx) & (j >= 0) & (j < lines.ny)
        ln = i * lines.ny + j
        m0, m1 = np.searchsorted(L, ln, "left"), np.searchsorted(L, ln, "right")
        for m in range(int((m1 - m0).max(initial=0))):
            g = np.minimum(m0 + m, len(L) - 1)
            full &= ~((m0 + m < m1) & (A[g] - dp <= top) & (top <= B[g]) & (B[g] - top < 3 * dp))
        got = col.level(full)
        if got is None:
            return None
        lev.append(got[0])
        uneven.append(got[1])
    if np.mean(uneven) > 3 * dp:
        return None
    return float(np.mean(lev)), 0.5 * (a + b)


# ------------------------------------------------------------------------------------------------ one engine's result
def names(tess):
    """{tag: name in the CAD model} of the bodies."""
    n = list(getattr(tess, "body_names", None) or [])
    return {b: (n[i] if i < len(n) and n[i] else f"Body {b}") for i, b in enumerate(tess.bodies)}


def motion_error(st, tess, r, tag):
    """Largest distance (mm), over the run, of any corner of the moving body from where the motion given puts it."""
    from .splish3d import motion_at
    q = st.role(tag)
    X = np.unique(geom.body_tris(tess, tag).reshape(-1, 3), axis=0)
    R, tr = r["poses"][tag]
    m = dict(motion=q.motion, velocity=q.velocity, rpm=q.rpm, axis_point=q.axis_point, axis_dir=q.axis_dir,
             amplitude=q.amplitude, frequency=q.frequency, direction=q.direction)
    worst = 0.0
    for k, t in enumerate(np.asarray(r["t"], float)):
        Rm, d = motion_at(m, float(t))
        off = X @ (np.asarray(R[k]) - Rm).T + np.asarray(tr[k]) - d * 1e3
        worst = max(worst, float(np.linalg.norm(off, axis=1).max()))
    return worst


def _afloat(st, tess, r, tag, name):
    """(checks, open questions) of one floating body in one engine's result."""
    from scipy.spatial import cKDTree
    dp, who, frames = st.dp, r["engine"].split(" (")[0], tail_frames(r["t"])
    T0 = geom.body_tris(tess, tag)
    mass, cen, _I = geom.solid(tess, tag, float(st.role(tag).density))
    R, tr = (np.asarray(x, float) for x in r["poses"][tag])
    X0 = np.unique(T0.reshape(-1, 3), axis=0)
    size = float(np.linalg.norm(np.ptp(X0, axis=0)))
    z = np.array([X0 @ R[k][2] + tr[k][2] for k in frames])                      # height of every corner, by frame
    swing = float(np.ptp(z, axis=0).max())
    # the gap to the nearest other solid at the end
    at = bodies_at(st, tess, r)
    S = geom.surface_points(at[tag], 0.5 * dp)
    lo, hi = S.min(0) - 3 * dp, S.max(0) + 3 * dp
    near = [np.zeros((0, 3))]
    for b, T in at.items():
        if b != tag:
            Q = geom.surface_points(T[((T.min(1) <= hi) & (T.max(1) >= lo)).all(1)], 0.5 * dp)
            near.append(Q[((Q >= lo) & (Q <= hi)).all(1)])
    near = np.vstack(near)
    gap = float(cKDTree(near).query(S)[0].min()) if len(near) else np.inf
    need, whole = mass / RHO_WATER * 1e9, geom.signed_volume(T0)
    if abs(need / whole - 1) < NEUTRAL:
        return [], [f"{who}: {name} is as heavy as the water it displaces: it can stay at any depth, so there is no "
                    f"rest position to check."]
    if need > whole:
        if swing > dp:
            return [], [f"{who}: {name} is heavier than water and still sinks at the end of the run. Use a longer end "
                        f"time (Settings)."]
        far, gap = "" if np.isfinite(gap) else "more than ", min(gap, 3 * dp)    # (looked for within 3 spacings)
        return [Check(f"{tag}.sunk", f"{name}: heavier than water - gap to the solid it lies on (mm)", gap, 0.0,
                      1.5 * dp, gap, f"{who}: {name} is heavier than water, but at the end it lies on nothing (the "
                                     f"nearest solid is {far}{gap:.3g} mm away). Use a longer end time or a smaller "
                                     f"particle spacing (Settings).")], []
    if swing > dp:
        return [], [f"{who}: {name} still moves up and down at the end (a corner by {swing:.3g} mm over the last 20 % "
                    f"of the run), so how deep it floats at rest could not be checked. Use a longer end time "
                    f"(Settings)."]
    if gap < 2 * dp:
        return [], [f"{who}: {name} touches another solid (gap {gap:.3g} mm), so its weight alone does not tell how "
                    f"deep it sits: this could not be checked."]
    high, deep, want = [], [], []
    for k in frames:
        T = T0 @ R[k].T + tr[k]
        col = Columns(np.asarray(r["fluid"][k], float) * 1e3, dp)
        d = cKDTree(geom.surface_points(T, 0.5 * dp)[:, :2]).query(col.xy)[0]    # from its outline seen from above
        got = col.level(col.full & (d > dp) & (d < max(10 * dp, 0.5 * size)))
        if got is None:
            return [], [f"{who}: there is too little open water around {name} to measure how deep it floats."]
        lev = got[0]
        to, low = level_for(T, need), float(T[:, :, 2].min())
        high.append(to - lev)
        deep.append(lev - low)
        want.append(to - low)
    e, deep, want = float(np.mean(high)), float(np.mean(deep)), float(np.mean(want))
    out = [Check(f"{tag}.depth", f"{name}: depth of its lowest point below the water (mm)", deep, want, LEVEL_DP * dp,
                 abs(e), f"{who}: {name} floats {abs(e):.3g} mm too {'high' if e > 0 else 'low'}. Its weight takes it "
                         f"{want:.4g} mm deep, the engine has it {deep:.4g} mm deep. Use a smaller particle spacing "
                         f"(Settings).")]
    # tilt and stability in its mean position over the end of the run
    U, _s, Vt = np.linalg.svd(R[frames].mean(0))
    c0 = cen * 1e3
    cm = R[frames].mean(0) @ c0 + tr[frames].mean(0)
    h = hydrostatics((T0 - c0) @ (U @ Vt).T + cm, mass)
    if h["gm"] < -NEUTRAL * size:
        out.append(Check(f"{tag}.stable", f"{name}: metacentric height (mm; below 0 it turns over)", h["gm"], 0.0, 0.0,
                         -h["gm"], f"{who}: {name} stands in a position it cannot keep: the smallest push turns it "
                                   f"over (metacentric height {h['gm']:.3g} mm, below zero). The run shows it upright "
                                   f"only because nothing has pushed it. Model it a little tilted to see where it "
                                   f"goes."))
    else:
        arm = float(np.linalg.norm(X0 - c0, axis=1).max())                       # centre to the farthest corner
        lean = float(np.degrees(np.linalg.norm(h["lean"])))
        out.append(Check(f"{tag}.lean", f"{name}: tilt away from its rest position (degrees)", lean, 0.0,
                         float(np.degrees(LEVEL_DP * dp / arm)), lean,
                         f"{who}: {name} leans {lean:.2g} degrees away from the position its weight takes. Use a "
                         f"smaller particle spacing (Settings)."))
    return out, []


def checks(st, tess, r, lines=None):
    """(checks, open questions): engine result r against every answer that is known, and in plain words what could not
    be checked."""
    dp, who, name = st.dp, r["engine"].split(" (")[0], names(tess)
    lines = lines or Lines(tess)
    out, todo = [], []
    for tag in (r.get("poses") or {}):
        role = st.role(tag).role
        if role == "moving":
            e = motion_error(st, tess, r, tag)
            out.append(Check(f"{tag}.motion", f"{name[tag]}: farthest any corner is from the motion given (mm)", e, 0.0,
                             MOTION_DP * dp + 1e-6, e, f"{who}: {name[tag]} is up to {e:.3g} mm off the motion given."))
        elif role == "floating":
            a, b = _afloat(st, tess, r, tag, name[tag])
            out += a
            todo += b
    if len(r["fluid"]) and len(r["fluid"][0]):
        V, n0 = cad_water(st, tess, lines), len(r["fluid"][0])
        v0 = n0 * dp ** 3
        out.append(Check("water.start", "water at the start (litres)", v0 * 1e-6, V * 1e-6, START_WATER * V * 1e-6,
                         abs(v0 - V) * 1e-6, f"{who} started with {100 * v0 / max(V, 1e-9):.0f} % of the water in the "
                                             f"model. Use a smaller particle spacing (Settings)."))
        F = np.asarray(r["fluid"][-1], float) * 1e3
        lost = 100.0 * (1.0 - (len(F) - left_model(F, tess, dp)) / n0)
        out.append(Check("water.lost", "water that left the model (% of the start)", lost, 0.0, 100 * LOST_WATER, lost,
                         f"{who}: {lost:.2g} % of the water left the model. Look at the picture: over a rim it is "
                         f"spilled; through a wall it is an error - use a smaller particle spacing (Settings)."))
        s = still_level(st, tess, r, V, lines)
        if s is not None:
            e = abs(s[0] - s[1])
            out.append(Check("water.level", "water at rest: level at the end (mm, z of the model)", s[0], s[1],
                             LEVEL_DP * dp, e, f"{who}: the water stands {e:.3g} mm too "
                                               f"{'high' if s[0] > s[1] else 'low'}. Use a smaller particle spacing "
                                               f"(Settings)."))
    return out, todo
