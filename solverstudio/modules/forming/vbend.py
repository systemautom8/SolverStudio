"""Air bending of a sheet in a V-die (P4a): the forming model shared by the forming solvers.

Plane strain, half model (symmetric about the punch's axis x = 0): the sheet is a structured slice one element wide
(y), n_t elements through the thickness (z, the bottom face resting on the die shoulders at z = 0), graded finer
under the punch. The punch (tip radius Rp, centre on x = 0) and the die shoulder (radius Rd, centre at x = W/2)
are rigid cylinders about y. The punch moves down by the stroke, then back up until it has left the sheet
(springback: release_travel); the sheet keeps its symmetry and is then free to float: CalculiX holds the one point where
it rests on the die shoulder, OpenRadioss needs nothing held.

Units: mm, N, MPa, tonne/mm^3, s.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, asdict

import numpy as np


@dataclass
class VBend:
    t: float = 0.8                   # sheet thickness
    L: float = 30.0                  # half length of the sheet (from the punch axis)
    W: float = 13.1                  # die opening (shoulder centre to shoulder centre)
    Rp: float = 3.2                  # punch tip radius
    Rd: float = 4.0                  # die shoulder radius
    stroke: float = 3.0              # punch travel after first touching the sheet
    E: float = 210000.0
    nu: float = 0.3
    # true stress - plastic strain table [[eps_p, sigma]] (empty = elastic)
    flow: list = field(default_factory=list)
    jc: tuple = ()                   # (a, b, n) when the flow table is the law a + b eps_p^n (jc_table)
    mu: float = 0.1                  # Coulomb friction, sheet - tools
    die_angle: float = 90.0          # included angle of the V (its flanks follow the shoulder radius)
    punch_angle: float = 89.0        # included angle of the punch (its flanks follow the tip radius)
    n_t: int = 6                     # elements through the thickness
    width: float = 35.0              # real sheet width (forces are scaled to it)
    rho: float = 7.85e-9

    def to_dict(self):
        return asdict(self)


def swift_table(K, n, sy, eps_max=0.5, npts=40):
    """[[eps_p, sigma]] of a power law sigma = K (eps0 + eps_p)^n that starts at the yield stress sy."""
    eps0 = (sy / K) ** (1.0 / n)
    e = np.r_[0.0, np.geomspace(1e-4, eps_max, npts - 1)]
    return [[float(x), float(K * (eps0 + x) ** n)] for x in e]


def jc_table(a, b, n, eps_max=0.6, npts=60):
    """[[eps_p, sigma]] of sigma = a + b eps_p^n (both forming solvers then use the same hardening exactly)."""
    e = np.r_[0.0, np.geomspace(1e-5, eps_max, npts - 1)]
    return [[float(x), float(a + b * x ** n)] for x in e]


def sheet_mesh(p: VBend):
    """Structured hex8 slice of the half sheet: nodes (n, 3), hexes (m, 8), plus the node index grid (ix, iy, iz)."""
    t, L = p.t, p.L
    h_fine = t / p.n_t                                # square elements under the punch
    x_f = min(1.5 * p.Rp + 2 * t, 0.6 * L)
    nx_f = max(int(round(x_f / h_fine)), 4)
    xs_f = np.linspace(0.0, x_f, nx_f + 1)
    # then grading to ~4 h towards the end
    xs = list(xs_f)
    h = h_fine
    while xs[-1] < L - 1e-9:
        h = min(h * 1.08, 4 * h_fine)
        xs.append(min(xs[-1] + h, L))
    xs = np.array(xs)
    zs = np.linspace(0.0, t, p.n_t + 1)
    ys = np.array([0.0, h_fine])
    X, Y, Z = np.meshgrid(xs, ys, zs, indexing="ij")
    P = np.c_[X.ravel(), Y.ravel(), Z.ravel()]
    nx, ny, nz = len(xs), 2, len(zs)

    def idx(i, j, k):
        return (i * ny + j) * nz + k
    H = []
    for i in range(nx - 1):
        for k in range(nz - 1):
            j = 0
            H.append([idx(i, j, k), idx(i + 1, j, k), idx(i + 1, j + 1, k), idx(i, j + 1, k),
                      idx(i, j, k + 1), idx(i + 1, j, k + 1), idx(i + 1, j + 1, k + 1), idx(i, j + 1, k + 1)])
    return P, np.array(H, int), (nx, ny, nz), idx


def leg_angle(p: "VBend", stroke=None) -> float:
    """Inclination (rad) of the sheet's leg at a stroke from the tools' geometry alone: the straight line that touches
    the punch tip's circle (radius Rp + t/2, for the mid-surface) from below and the shoulder's (Rd + t/2) from above,
    (W/2) sin(phi) - s cos(phi) = (Rp + Rd + t)(1 - cos(phi)). The solved sheets are 0.3 deg (0.8 mm stroke) to 0.9 deg
    (2 mm) steeper: the sheet between the tools is curved, not straight. (atan(s / (W/2)) is 1 deg and 5.7 deg short)"""
    s = p.stroke if stroke is None else float(stroke)
    R = p.Rp + p.Rd + p.t
    q = math.hypot(p.W / 2, R - s)
    return math.atan2(p.W / 2, R - s) - math.acos(min(R / q, 1.0))


def die_reach(p: "VBend") -> float:
    """The farthest point of the sheet (its original x, mm) that rests on the die shoulder at any time of the stroke:
    half the opening for the usual radii (the contact then only moves towards the punch), more for small radii, where
    the sheet is drawn in over the shoulder. The sheet beyond it carries no load."""
    phi = np.linspace(0.0, min(1.15 * leg_angle(p) + math.radians(1.0), math.radians(60.0)), 121)
    free = (p.W / 2 - (p.Rd + p.t / 2) * np.sin(phi)) / np.cos(phi)               # bent at the middle only
    wrapped = (p.Rp + p.t / 2) * phi + (p.W / 2 - (p.Rp + p.Rd + p.t) * np.sin(phi)) / np.cos(phi)   # round the tip
    return float(max(free.max(), wrapped.max()))


def elastic_stroke(p: "VBend") -> float:
    """About the punch travel (mm) that the sheet gives back when it is released: the force of a fully plastic section
    (flow stress at the surface strain of a sheet wrapped round the punch tip) over the elastic stiffness of the span
    W. inf for an elastic sheet. CalculiX's punch left the sheet after 0.051 mm (bench_forming F3, 0.041 here) and
    after 0.094 mm (F4, 0.091 here)."""
    if not p.flow:
        return math.inf
    eps = 2.0 / math.sqrt(3.0) * p.t / (2.0 * p.Rp + p.t)
    sig = float(np.interp(eps, [e for e, _s in p.flow], [s for _e, s in p.flow]))
    return 2.0 / math.sqrt(3.0) * sig * p.W ** 2 / (4.0 * p.E / (1.0 - p.nu ** 2) * p.t)


def release_travel(p: "VBend") -> float:
    """How far the punch goes back up (mm): about three times what the sheet needs to come free (elastic_stroke). Both
    solvers check that it has. The angle does not change after that (CalculiX: by less than 0.0003 deg over the rest of
    the way up), so the way back over the whole stroke - half of CalculiX's increments, half of OpenRadioss's cycles -
    bought nothing (2026-12-24)."""
    return min(2.0 * elastic_stroke(p) + 0.1 * p.t, p.stroke)


def tool_arc(centre_x, centre_z, R, a0, a1, w, n=60, thick=None):
    """A rigid tool as a thin curved slab (one element thick, hex8) whose OUTER face (radius R) is the contact
    surface: angles a0..a1 (rad, from +x towards +z) about the y axis. Returns (nodes, hexes)."""
    thick = thick or 0.2 * R
    ang = np.linspace(a0, a1, n + 1)
    pts = []
    for r in (R - thick, R):
        for y in (0.0, w):
            for a in ang:
                pts.append([centre_x + r * math.cos(a), y, centre_z + r * math.sin(a)])
    P = np.array(pts)
    m = n + 1

    def k(ir, iy, ia):
        return (ir * 2 + iy) * m + ia
    # inner face first, ordered so that its right-hand normal points to the outer face (a positive Jacobian):
    # tangent x y points inwards, so y first, then the tangent
    H = [[k(0, 0, a), k(0, 1, a), k(0, 1, a + 1), k(0, 0, a + 1), k(1, 0, a), k(1, 1, a), k(1, 1, a + 1),
          k(1, 0, a + 1)] for a in range(n)]
    return P, np.array(H, int)


def tool_profile(pts, w, thick):
    """A rigid tool as a slab (one element thick, hex8) behind a profile in the x-z plane. The profile is walked so
    that the sheet lies on the side n = y x t (t the walking direction); that face is the contact face S2 and the
    elements have a positive Jacobian (as tool_arc). Returns (nodes, hexes)."""
    pts = np.asarray(pts, float)
    t = np.gradient(pts, axis=0)
    t /= np.linalg.norm(t, axis=1)[:, None]
    n = np.c_[t[:, 1], -t[:, 0]]                       # y x t in (x, z)
    inner = pts - thick * n
    m = len(pts)
    P = []
    for layer in (inner, pts):
        for y in (0.0, w):
            for q in layer:
                P.append([q[0], y, q[1]])
    P = np.array(P)

    def k(ir, iy, ia):
        return (ir * 2 + iy) * m + ia
    H = [[k(0, 0, a), k(0, 1, a), k(0, 1, a + 1), k(0, 0, a + 1), k(1, 0, a), k(1, 1, a), k(1, 1, a + 1),
          k(1, 0, a + 1)] for a in range(m - 1)]
    return P, np.array(H, int)


def die_profile(p: "VBend", eps=0.0, h=None):
    """Die shoulder (radius Rd, centre (W/2, -Rd + eps)) from 10 deg outside over the top (a point exactly at 90 deg)
    to where its tangent meets the V flank, then the straight flank down towards the V's middle."""
    h = h or p.Rd * math.radians(0.5)
    c = np.array([p.W / 2, -p.Rd + eps])
    a_end = 90.0 + p.die_angle / 2                      # 135 deg for a 90 deg V
    a1 = np.linspace(10.0, 90.0, max(int((80 * math.pi / 180 * p.Rd) / h), 8) + 1)
    a2 = np.linspace(90.0, a_end, max(int(((a_end - 90) * math.pi / 180 * p.Rd) / h), 4) + 1)[1:]
    ang = np.radians(np.r_[a1, a2])
    arc = np.c_[c[0] + p.Rd * np.cos(ang), c[1] + p.Rd * np.sin(ang)]
    d = np.array([-math.sin(math.radians(a_end)), math.cos(math.radians(a_end))])   # the tangent there
    d = -d if d[0] > 0 else d
    L = max((arc[-1, 0] - 0.2) / abs(d[0]), 0.0)
    nf = max(int(L / (4 * h)), 2)
    flank = arc[-1] + np.outer(np.linspace(0, L, nf + 1)[1:], d)
    return np.r_[arc, flank]


def punch_profile(p: "VBend", eps=0.0, h=None, height=None):
    """Punch tip (radius Rp, centre (0, t + Rp - eps)) from its lowest point to where the tangent meets the flank,
    then the straight flank upwards."""
    h = h or p.Rp * math.radians(0.5)
    c = np.array([0.0, p.t + p.Rp - eps])
    a_end = -90.0 + (180.0 - p.punch_angle) / 2        # -45.5 deg for an 89 deg punch
    ang = np.radians(np.linspace(-90.0, a_end, max(int(((a_end + 90) * math.pi / 180 * p.Rp) / h), 8) + 1))
    arc = np.c_[c[0] + p.Rp * np.cos(ang), c[1] + p.Rp * np.sin(ang)]
    d = np.array([-math.sin(math.radians(a_end)), math.cos(math.radians(a_end))])
    d = d if d[1] > 0 else -d
    L = height or 4 * p.Rp + p.stroke
    nf = max(int(L / (4 * h)), 2)
    flank = arc[-1] + np.outer(np.linspace(0, L, nf + 1)[1:], d)
    return np.r_[arc, flank]


def bend_angle(Xmid, x_from):
    """Included angle (deg) between the two legs: 180 - 2 phi, phi the inclination of the straight leg (a line fitted
    to the deformed mid-surface points whose ORIGINAL x >= x_from)."""
    x, z = Xmid[:, 0], Xmid[:, 1]
    A = np.c_[x, np.ones_like(x)]
    slope = np.linalg.lstsq(A, z, rcond=None)[0][0]
    return 180.0 - 2.0 * math.degrees(math.atan(slope))
