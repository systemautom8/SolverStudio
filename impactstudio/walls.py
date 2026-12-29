"""How many elements lie through the thin walls of a part, and what that does to their bending.

A wall that bends needs several elements through its thickness: with too few it comes out too stiff - forces and
accelerations too high, bending and dents too small - and the stress at its surface is shown too low, because every
element shows the stress of its middle. The numbers are measured: a bar bent by OpenRadioss with 1, 2, 3 and 5 elements
through its thickness against beam theory, tests/bench_impact_materials.py W1 to W3 (that test fails when the numbers
below are no longer the measured ones). (2026-12-25: the Mesh panel asked for "at least 3 elements" and said nothing of
the error that leaves; nothing told a user that the default size put one element through a thin wall.)
"""
from __future__ import annotations

import math

import numpy as np

# elements through the wall: (standard elements, high-accuracy elements)
STIFFER = {1: (0.550, 0.084), 2: (0.472, 0.063), 3: (0.126, 0.038), 5: (0.057, 0.020)}   # bending stiffness, share above exact
STRESS = {1: (0.0, 0.33), 2: (0.012, 0.22), 3: (0.0, 0.09), 5: (0.0, 0.03)}    # largest stress shown, share below the exact
PLASTIC = {1: (0.527, 0.175), 2: (0.382, 0.213), 3: (0.212, 0.177), 5: (0.165, 0.138)}   # energy of plastic bending, above it
GOOD = 0.10                  # an error in stiffness that is small enough: 5 % in the force of an impact

THIN = 0.2                   # a wall is thin when its thickness is below this share of the body's diagonal
RAYS = 160                   # places looked at on each body
PARALLEL = math.cos(math.radians(30))
MOST = 1_500_000             # elements this program will mesh and solve (gui/main.py _preflight)


def _curve(table, n, hq):
    x = np.log(sorted(table))
    y = [table[k][1 if hq else 0] for k in sorted(table)]
    last = max(table)
    if n > last:                                          # beyond the table the error goes with the square of the size
        return y[-1] * (last / n) ** 2
    return float(np.interp(math.log(max(n, 1.0)), x, y))


def stiffer(n, hq=False):
    """Share by which bending comes out too stiff with n elements through the wall (below one: at least that)."""
    return _curve(STIFFER, n, hq)


def stress_low(n, hq=False):
    """Share by which the largest stress of a bent wall is shown too low."""
    return _curve(STRESS, n, hq)


def enough(hq=False):
    """The number of elements through a wall that keeps the bending stiffness within GOOD."""
    return next(n for n in range(1, 40) if stiffer(n, hq) <= GOOD)


def places(surf):
    """{body: [(thickness of the wall in mm, edge length of the triangles there in mm), ...]} at places spread evenly
    over the surface of every body: a line goes straight into the part to the other side of the wall; only places where
    that side runs along the first one count (not edges and corners). surf: a mesh or a display surface (MeshData)."""
    out = {}
    P = np.asarray(surf.nodes, float)
    owner = {int(f): int(b) for f, b in np.asarray(surf.face_body)}
    fid, inv = np.unique(surf.tri_face, return_inverse=True)
    tri_body = np.array([owner.get(int(f), -1) for f in fid])[inv]
    for body in surf.bodies:
        T = np.asarray(surf.tris)[tri_body == body][:, :3]
        if len(T) < 4:
            continue
        ids, T = np.unique(T, return_inverse=True)
        T, X = T.reshape(-1, 3), P[ids]
        A, B, C = X[T[:, 0]], X[T[:, 1]], X[T[:, 2]]
        nrm = np.cross(B - A, C - A)
        ar = np.linalg.norm(nrm, axis=1)
        nrm = nrm / np.maximum(ar, 1e-300)[:, None]
        edge = (np.linalg.norm(B - A, axis=1) + np.linalg.norm(C - B, axis=1) + np.linalg.norm(A - C, axis=1)) / 3
        near = 1e-6 * float(np.linalg.norm(np.ptp(X, axis=0)))
        i = np.arange(RAYS) + 0.5                         # always the same places for the same surface
        pick = np.minimum(np.searchsorted(np.cumsum(ar) / ar.sum(), i / RAYS), len(T) - 1)
        u, v = np.mod(i * 0.7548776662466927, 1.0), np.mod(i * 0.5698402909980532, 1.0)
        u, v = np.where(u + v > 1, 1 - u, u), np.where(u + v > 1, 1 - v, v)
        found = []
        for k, a, b in zip(pick, u, v):
            d = nrm[k]
            o = A[k] + a * (B[k] - A[k]) + b * (C[k] - A[k])
            e1 = np.cross(d, np.eye(3)[int(np.argmin(np.abs(d)))])
            e1 /= np.linalg.norm(e1)
            q = (X - o) @ np.stack([e1, np.cross(d, e1)], 1)          # seen along the line, which is the origin there
            x, y = q[:, 0][T], q[:, 1][T]
            s = x * y[:, [1, 2, 0]] - x[:, [1, 2, 0]] * y            # the origin is inside when the three have one sign
            c = np.nonzero((s >= 0).all(axis=1) | (s <= 0).all(axis=1))[0]
            den = nrm[c] @ d
            c, den = c[np.abs(den) > 1e-9], den[np.abs(den) > 1e-9]
            depth = np.einsum("ij,ij->i", A[c] - o, nrm[c]) / den
            # the inside of the part is the way that meets its surface an odd number of times
            ways = [way for way in (-1, 1) if (way * depth > near).sum() % 2 == 1]
            if len(ways) != 1:
                continue
            on = np.nonzero(ways[0] * depth > near)[0]
            j = on[int(np.argmin(np.abs(depth[on])))]
            if abs(den[j]) >= PARALLEL:
                found.append((float(abs(depth[j])), float(0.5 * (edge[k] + edge[c[j]]))))
        out[body] = found
    return out


def thinnest(surf, size=None, bodies=None):
    """(thickness in mm, elements through it) of the wall with the fewest elements, or None when no body has thin walls.
    size: the element size that will be used (display surface); without it the size of the mesh's own triangles there.
    The thinnest twentieth of a surface counts, so that one sharp edge does not. The places are kept with the mesh."""
    if surf is None or not len(getattr(surf, "tris", ())):
        return None
    if "_places" not in surf.__dict__:
        surf._places = places(surf)
    best = None
    owner = {int(f): int(b) for f, b in np.asarray(surf.face_body)}
    for body, found in surf._places.items():
        if (bodies is not None and body not in bodies) or len(found) < 0.05 * RAYS:
            continue
        nodes = np.unique(surf.face_tris([f for f, b in owner.items() if b == body]))
        diag = float(np.linalg.norm(np.ptp(np.asarray(surf.nodes, float)[nodes], axis=0)))
        t, h = np.array(found).T
        n = t / (size or h)
        thin = np.nonzero(t <= THIN * diag)[0]
        if len(thin) < 0.05 * RAYS:
            continue
        k = thin[np.argsort(n[thin])[int(0.05 * RAYS) - 1]]
        if best is None or n[k] < best[1]:
            best = float(t[k]), float(n[k])
    return best


def _pct(x):
    """A share as a round number of percent: the numbers carry no more than two digits."""
    p = 100 * x
    return f"{p:.0f}" if p < 20 else f"{round(p, -1):.0f}"


def sentence(surf, hq=False, size=None, bodies=None, volume=None):
    """(good, plain sentence) on the thin walls of a part, or None when it has none. volume (mm3): of the bodies, to
    tell when the elements it would take are more than the program can solve."""
    w = thinnest(surf, size, bodies)
    if w is None:
        return None
    t, n = w
    e = stiffer(n, hq)
    count = "less than one element" if n < 0.8 else "about one element" if n < 1.25 else f"about {n:.2g} elements"
    head = f"Thin walls: {count} through {t:.3g} mm"
    low = stress_low(n, hq)
    if e <= GOOD and n >= 0.8:                            # (below one element nothing was measured)
        return True, head + (" (enough: bending comes out right to about 10 %)" if low < 0.1 else
                             f" (enough for forces and bending, right to about 10 %; their largest stress is shown about {_pct(low)} "
                             "% too low)")
    s, s_hq = t / enough(False), t / enough(True)
    text = (f"{head}. When they bend they come out {'more than ' if n < 0.8 else 'about '}{_pct(e)} % too stiff"
            + (f", and their largest stress is shown about {_pct(low)} % too low. " if low >= 0.03 else ". "))
    if volume and 8.5 * volume / s_hq ** 3 > MOST:
        return False, text + ("Enough elements through them would be more than this program can solve: take bending, "
                              "forces and stress of these walls as a rough guide only.")
    fits = not volume or 8.5 * volume / s ** 3 <= MOST
    return False, text + ("Use " + (f"elements of {s:.2g} mm or " if fits and not hq else "")
                          + f"high-accuracy elements of {s_hq:.2g} mm (Mesh).")
