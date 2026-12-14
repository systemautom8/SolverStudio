"""The rectilinear hexahedral grid of an electronics model.

Every part of the model is an axis-aligned box (board, its layers, packages, interface pads, heat-sink base and fins,
the air box of the conjugate option), so a tensor grid whose lines pass through every box face fits the geometry
exactly; each cell takes the part it lies in (or none: a void that is not meshed). All solvers get the same grid.

Node order of a cell (VTK / CalculiX C3D8 / Elmer 808): 0 (i, j, k), 1 (i+1, j, k), 2 (i+1, j+1, k), 3 (i, j+1, k),
then 4-7 the same at k+1.
"""
from __future__ import annotations

import math

import numpy as np

# side codes: 0 x-, 1 x+, 2 y-, 3 y+, 4 z-, 5 z+ ; local corner nodes of each side (cyclic)
SIDE_NODES = ((0, 3, 7, 4), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7))
SIDE_NAMES = ("x-", "x+", "y-", "y+", "z-", "z+")


class Box:
    """A part (or a piece of one): body id, name, lower and upper corner (mm)."""

    def __init__(self, body, lo, hi, name=""):
        self.body, self.name = int(body), name
        self.lo, self.hi = np.asarray(lo, float), np.asarray(hi, float)
        if np.any(self.hi - self.lo <= 0):
            raise ValueError(f"{name or 'a part'} has no volume (check its dimensions)")


def _grow(a, b, h0, hmax, r=1.25, from_a=True):
    """Cells across [a, b] that start at h0 next to `a` (from_a) or `b` and grow by r up to hmax: interior lines."""
    L = b - a
    sizes, tot = [], 0.0
    h = h0
    while tot < L - 1e-9:
        sizes.append(h)
        tot += h
        h = min(h * r, hmax)
    sizes = np.asarray(sizes) * L / tot
    x = np.cumsum(sizes)[:-1]
    return list(a + x) if from_a else list(b - x[::-1])


def _axis_lines(stops, hmax, nmin=1, grade=None, near=None, hfar=None):
    """Grid lines through every stop, each interval cut in equal cells no longer than hmax (at least nmin).
    grade: {(lo, hi): ratio} - an interval whose cells grow geometrically from both ends towards the middle.
    near = (lo, hi), hfar: intervals outside lo..hi get cells that grow from hmax next to it up to hfar."""
    s = np.unique(np.round(np.asarray(stops, float), 9))
    out = [s[0]]
    for a, b in zip(s[:-1], s[1:]):
        if near is not None and hfar and (b <= near[0] + 1e-9 or a >= near[1] - 1e-9):
            out += _grow(a, b, hmax, hfar, from_a=a >= near[1] - 1e-9) + [b]
            continue
        n = max(int(math.ceil((b - a) / hmax - 1e-9)), int(nmin))
        g = None
        if grade:
            for (lo, hi), r in grade.items():
                if abs(lo - a) < 1e-9 and abs(hi - b) < 1e-9:
                    g = r
        if g and n >= 4:
            half = n // 2
            w = g ** np.arange(half)
            w = np.concatenate([w, w[::-1]]) if n % 2 == 0 else np.concatenate([w, [g ** half], w[::-1]])
            x = a + (b - a) * np.cumsum(w) / w.sum()
            out += list(x)
        else:
            out += list(np.linspace(a, b, n + 1)[1:])
    return np.asarray(out)


class Grid:
    """boxes: list of Box (a later box wins where boxes overlap); lo, hi: the grid's extent (default: the boxes');
    h: largest cell size per axis (mm); nmin: {body: (nx, ny, nz)} least cells across each box of that body;
    extra: extra stop coordinates per axis (3 lists)."""

    def __init__(self, boxes, h=(2.0, 2.0, 2.0), lo=None, hi=None, nmin=None, extra=None, grade=None, near=None,
                 h_far=None):
        self.boxes = list(boxes)
        lo = np.min([b.lo for b in boxes], axis=0) if lo is None else np.asarray(lo, float)
        hi = np.max([b.hi for b in boxes], axis=0) if hi is None else np.asarray(hi, float)
        nmin = nmin or {}
        axes = []
        for ax in range(3):
            stops = [lo[ax], hi[ax]] + [v for b in boxes for v in (b.lo[ax], b.hi[ax])]
            stops += list((extra or [[], [], []])[ax])
            if near is not None:
                stops += [near[0][ax], near[1][ax]]
            stops = [v for v in stops if lo[ax] - 1e-9 <= v <= hi[ax] + 1e-9]
            lines = _axis_lines(stops, h[ax], 1, (grade or [None, None, None])[ax],
                                near=None if near is None else (near[0][ax], near[1][ax]),
                                hfar=None if h_far is None else h_far[ax])
            # at least nmin cells across a box of a body that asks for it: refine its intervals
            for b in boxes:
                want = nmin.get(b.body)
                if not want:
                    continue
                i0, i1 = np.searchsorted(lines, b.lo[ax] - 1e-9), np.searchsorted(lines, b.hi[ax] + 1e-9) - 1
                have = i1 - i0
                if have < want[ax]:
                    k = int(math.ceil(want[ax] / max(have, 1)))
                    seg = [lines[i0]]
                    for a_, b_ in zip(lines[i0:i1], lines[i0 + 1:i1 + 1]):
                        seg += list(np.linspace(a_, b_, k + 1)[1:])
                    lines = np.concatenate([lines[:i0], seg, lines[i1 + 1:]])
            axes.append(np.unique(np.round(lines, 9)))
        self.x, self.y, self.z = axes
        nx, ny, nz = len(self.x) - 1, len(self.y) - 1, len(self.z) - 1
        self.shape = (nx, ny, nz)
        cb = -np.ones((nx, ny, nz), np.int64)
        for b in self.boxes:
            sl = []
            for ax, L in enumerate(axes):
                c = 0.5 * (L[:-1] + L[1:])
                idx = np.nonzero((c > b.lo[ax]) & (c < b.hi[ax]))[0]
                sl.append(slice(idx[0], idx[-1] + 1) if len(idx) else slice(0, 0))
            cb[tuple(sl)] = b.body
        self.cell_body = cb
        act = np.argwhere(cb >= 0)                    # (E, 3) i, j, k of every active cell, in C order
        self.ijk = act
        self.body = cb[cb >= 0]
        # nodes of the active cells
        off = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1]])
        corner = act[:, None, :] + off[None, :, :]                          # (E, 8, 3)
        full = (corner[..., 0] * (ny + 1) + corner[..., 1]) * (nz + 1) + corner[..., 2]
        used, inv = np.unique(full.ravel(), return_inverse=True)
        self.hexes = inv.reshape(-1, 8).astype(np.int64)
        ii = used // ((ny + 1) * (nz + 1))
        jj = (used // (nz + 1)) % (ny + 1)
        kk = used % (nz + 1)
        self.node_ijk = np.c_[ii, jj, kk]
        self.nodes = np.c_[self.x[ii], self.y[jj], self.z[kk]]
        self._cell_index = -np.ones((nx, ny, nz), np.int64)
        self._cell_index[act[:, 0], act[:, 1], act[:, 2]] = np.arange(len(act))
        d = [np.diff(self.x), np.diff(self.y), np.diff(self.z)]
        self.cell_size = np.c_[d[0][act[:, 0]], d[1][act[:, 1]], d[2][act[:, 2]]]
        self.volume = self.cell_size.prod(1)

    # ------------------------------------------------------------------ faces
    def _side_quads(self, cells, side):
        loc = SIDE_NODES[side]
        return self.hexes[cells][:, loc]

    def side_area(self, cells, side):
        ax = side // 2
        o = [a for a in range(3) if a != ax]
        return self.cell_size[cells, o[0]] * self.cell_size[cells, o[1]]

    def exposed(self):
        """Faces of the active cells with no active neighbour across them: (cells, sides) arrays."""
        nx, ny, nz = self.shape
        cb = self.cell_body
        cells, sides = [], []
        ijk = self.ijk
        for side in range(6):
            ax, sg = side // 2, (1 if side % 2 else -1)
            nb = ijk.copy()
            nb[:, ax] += sg
            lim = (nx, ny, nz)[ax]
            outside = (nb[:, ax] < 0) | (nb[:, ax] >= lim)
            inside = ~outside
            free = outside.copy()
            q = nb[inside]
            free[inside] = cb[q[:, 0], q[:, 1], q[:, 2]] < 0
            c = np.nonzero(free)[0]
            cells.append(c)
            sides.append(np.full(len(c), side))
        return np.concatenate(cells), np.concatenate(sides)

    def faces_on(self, bodies, side, plane, rect=None, exposed_only=False):
        """Cell faces of the given bodies on side `side` lying on the plane (coordinate along the side's axis) and,
        if rect = ((u0, u1), (v0, v1)) in the other two axes (in axis order), inside it. Returns (cells, sides)."""
        ax = side // 2
        L = (self.x, self.y, self.z)[ax]
        k = int(np.argmin(np.abs(L - plane)))
        if abs(L[k] - plane) > 1e-6:
            return np.zeros(0, np.int64), np.zeros(0, np.int64)
        idx = k - 1 if side % 2 else k                # the cell whose x+ face (or x- face) is on the plane
        sel = (self.ijk[:, ax] == idx) & np.isin(self.body, list(bodies))
        if rect is not None:
            o = [a for a in range(3) if a != ax]
            for (lo_, hi_), a in zip(rect, o):
                Lo = (self.x, self.y, self.z)[a]
                c = 0.5 * (Lo[self.ijk[:, a]] + Lo[self.ijk[:, a] + 1])
                sel &= (c > lo_) & (c < hi_)
        cells = np.nonzero(sel)[0]
        if exposed_only and len(cells):
            ec, es = self.exposed()
            ex = set(zip(ec[es == side].tolist(), [side] * int((es == side).sum())))
            cells = np.array([c for c in cells if (int(c), side) in ex], np.int64)
        return cells, np.full(len(cells), side)

    def face_integral(self, T, cells, sides):
        """Integral of the (trilinear) field T over the faces and their area: (int T dA, A). Bilinear on a rectangle:
        the area times the mean of its four corners - exact."""
        if not len(cells):
            return 0.0, 0.0
        cells, sides = np.asarray(cells), np.asarray(sides)
        q = self.quads(cells, sides)
        a = self._areas(cells, sides)
        return float(np.sum(a * T[q].mean(1))), float(a.sum())

    def _areas(self, cells, sides):
        ax = sides // 2
        s = self.cell_size[cells]
        out = np.empty(len(cells))
        for a in range(3):
            m = ax == a
            o = [b for b in range(3) if b != a]
            out[m] = s[m, o[0]] * s[m, o[1]]
        return out

    def areas(self, cells, sides):
        return self._areas(np.asarray(cells), np.asarray(sides))

    def quads(self, cells, sides):
        """(F, 4) node ids of the faces, cyclic."""
        sn = np.asarray(SIDE_NODES, np.int64)[np.asarray(sides, np.int64)].reshape(len(cells), 4)
        return self.hexes[np.asarray(cells, np.int64)[:, None], sn]

    def summary(self):
        return f"{len(self.nodes):,} nodes, {len(self.hexes):,} hexahedra ({self.shape[0]} x {self.shape[1]} x " \
               f"{self.shape[2]} grid)"
