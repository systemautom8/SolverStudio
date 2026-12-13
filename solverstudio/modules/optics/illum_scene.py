"""Illumination scene: the triangulated model with what the user applied to it (light sources, mirrors, matte
reflective surfaces, lens bodies, targets), in the arrays both light tracers read.

Everything not assigned absorbs all light (black). Faces of a lens body are glass/air interfaces; lens bodies
must be closed solids that touch nothing. Targets must be flat; their illuminance is binned on a grid of square
cells laid in the target's plane, and the area of the target inside every cell is measured on a fine raster, so a
cell on the edge of a round target has the right area."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from . import illum_trace as tr

RASTER = 8                 # sub-samples per cell side for the coverage raster


@dataclass
class TargetGrid:
    name: str
    faces: list
    o: np.ndarray          # plane origin (corner of cell (0, 0)), mm
    eu: np.ndarray         # in-plane unit axes and outward unit normal
    ev: np.ndarray
    n: np.ndarray
    du: float
    dv: float
    nu: int
    nv: int
    off: int = 0           # first cell in the flat bin array
    cov: np.ndarray = None  # (nv, nu) area of the target inside each cell, mm^2
    mask: np.ndarray = None  # (nv * RASTER, nu * RASTER) bool raster of the target
    area: float = 0.0      # mm^2 (exact, from the triangles)
    reflectance: float = 0.0   # the face's own matte reflectance (0 = black)
    # curved target: the cells are patches of the target's own triangles (nv = 1, nu = number of patches); a photon
    # landing on triangle j counts in cell tri_cell[j] (no projection onto a plane)
    curved: bool = False
    tris_idx: np.ndarray = None     # the target's triangles (scene order)
    tri_cell: np.ndarray = None     # their cell
    cell_xyz: np.ndarray = None     # (n, 3) cell centres (area-weighted)

    def centers(self):
        """(nv, nu, 3) cell centres in model coordinates."""
        if self.curved:
            return self.cell_xyz.reshape(1, -1, 3)
        u = (np.arange(self.nu) + 0.5) * self.du
        v = (np.arange(self.nv) + 0.5) * self.dv
        U, V = np.meshgrid(u, v)
        return self.o + U[..., None] * self.eu + V[..., None] * self.ev

    def lux(self, flux_cells):
        """Illuminance (lux) of every cell from its flux (lm); NaN where the target does not cover the cell."""
        with np.errstate(invalid="ignore", divide="ignore"):
            e = flux_cells / self.cov * 1e6
        e[self.cov <= 1e-9 * self.du * self.dv] = np.nan
        return e


@dataclass
class Source:
    kind: int              # tr.SRC_LAMBERT / SRC_BEAM / SRC_POINT / SRC_IES
    lumens: float
    tris: np.ndarray = None   # original triangle indices (face sources)
    pos: np.ndarray = None    # point sources
    name: str = ""
    area: float = 0.0
    bands: tuple = None       # colour runs: (lambda nm, probability, X/Y, Z/Y) of its spectrum (illum_spectra.bands)
    ies: object = None        # SRC_IES: illum_ies.Photometry
    frame: tuple = None       # SRC_IES: (nadir, zero axis, ninety axis) unit vectors


@dataclass
class Scene:
    nodes: np.ndarray
    tris: np.ndarray          # (M, 3) oriented outward (original order)
    normal: np.ndarray        # (M, 3)
    kind: np.ndarray          # (M,) ABSORB / MIRROR / DIFFUSE / GLASS
    refl: np.ndarray          # (M,) R or rho
    nglass: np.ndarray        # (M,) refractive index of the lens body (1 elsewhere)
    tri_face: np.ndarray      # (M,) face tag
    tgt: np.ndarray           # (M,) target index or -1
    src: np.ndarray           # (M,) light source index or -1
    face_tags: np.ndarray     # local face index -> tag
    face_local: np.ndarray    # (M,) local face index
    sources: list
    targets: list
    diag: float
    eps: float
    notes: list = field(default_factory=list)
    owner: dict = field(default_factory=dict)        # face -> what set its surface ("mirror 'Reflector'")
    body_faces: dict = field(default_factory=dict)   # body -> its faces
    closed: dict = field(default_factory=dict)       # body -> closed solid?
    spectral: bool = False                            # colour run: wavelengths, dispersion, X Y Z on the targets
    gid: np.ndarray = None                            # (M,) dispersive glass index into sell, -1 = constant n
    sell: np.ndarray = None                           # (G, 6) Sellmeier B1 B2 B3 C1 C2 C3 (um^2)
    _arrays: dict = None

    @property
    def lumens_total(self):
        return float(sum(s.lumens for s in self.sources))

    def arrays(self):
        """Arrays for the numba tracer, triangles in BVH order (built once)."""
        if self._arrays is not None:
            return self._arrays
        P, T = self.nodes, self.tris
        a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
        lo, hi = np.minimum(np.minimum(a, b), c), np.maximum(np.maximum(a, b), c)
        nlo, nhi, child, start, count, order = tr.build_bvh(lo, hi, 4)
        inv = np.empty(len(order), np.int64)
        inv[order] = np.arange(len(order))
        ar = dict(V0=np.ascontiguousarray(a[order]), E1=np.ascontiguousarray((b - a)[order]),
                  E2=np.ascontiguousarray((c - a)[order]), N=np.ascontiguousarray(self.normal[order]),
                  kind=self.kind[order].astype(np.int64), refl=self.refl[order].astype(float),
                  nglass=self.nglass[order].astype(float), face=self.face_local[order].astype(np.int64),
                  tgt=self.tgt[order].astype(np.int64), nlo=nlo, nhi=nhi, child=child, start=start, count=count)
        S = len(self.sources)
        lum = np.array([s.lumens for s in self.sources], float)
        ar["s_kind"] = np.array([s.kind for s in self.sources], np.int64)
        ar["s_cdf"] = np.cumsum(lum) / lum.sum()
        ar["s_cdf"][-1] = 1.0
        ar["s_pos"] = np.array([s.pos if s.pos is not None else (0.0, 0.0, 0.0) for s in self.sources], float).reshape(S, 3)
        off, tri, tcdf = [0], [], []
        for s in self.sources:
            if s.kind in (tr.SRC_POINT, tr.SRC_IES):
                off.append(off[-1])
                continue
            t = np.asarray(s.tris, np.int64)
            ar_ = 0.5 * np.linalg.norm(np.cross(b[t] - a[t], c[t] - a[t]), axis=1)
            cd = np.cumsum(ar_) / ar_.sum()
            cd[-1] = 1.0
            tri.append(inv[t])
            tcdf.append(cd)
            off.append(off[-1] + len(t))
        ar["s_off"] = np.array(off, np.int64)
        ar["s_tri"] = np.concatenate(tri) if tri else np.zeros(1, np.int64)
        ar["s_tcdf"] = np.concatenate(tcdf) if tcdf else np.ones(1)
        K = len(self.targets)
        ar["t_o"] = np.array([t.o for t in self.targets], float).reshape(K, 3)
        ar["t_u"] = np.array([t.eu for t in self.targets], float).reshape(K, 3)
        ar["t_v"] = np.array([t.ev for t in self.targets], float).reshape(K, 3)
        ar["t_du"] = np.array([t.du for t in self.targets], float)
        ar["t_dv"] = np.array([t.dv for t in self.targets], float)
        ar["t_nu"] = np.array([t.nu for t in self.targets], np.int64)
        ar["t_nv"] = np.array([t.nv for t in self.targets], np.int64)
        ar["t_off"] = np.array([t.off for t in self.targets], np.int64)
        ar["nbins"] = int(sum(t.nu * t.nv for t in self.targets))
        ar["nfaces"] = int(len(self.face_tags))
        ar["ntgt"] = K
        # colour runs: every source's bands as one table (offsets per source), the dispersive glass per triangle
        boff, lam, cdf, rx, rz, mx, mz = [0], [], [], [], [], [], []
        for sr in self.sources:
            bd = sr.bands if (self.spectral and sr.bands is not None) else (np.array([555.0]), np.array([1.0]),
                                                                            np.array([0.0]), np.array([0.0]))
            c = np.cumsum(bd[1]) / np.sum(bd[1])
            c[-1] = 1.0
            lam.append(bd[0]), cdf.append(c), rx.append(bd[2]), rz.append(bd[3])
            pr = np.asarray(bd[1], float) / np.sum(bd[1])
            mx.append(float(pr @ np.asarray(bd[2], float)))       # the source's own X/Y and Z/Y (mean over bands)
            mz.append(float(pr @ np.asarray(bd[3], float)))
            boff.append(boff[-1] + len(bd[0]))
        ar["b_mx"], ar["b_mz"] = np.array(mx, float), np.array(mz, float)
        ar["b_off"] = np.array(boff, np.int64)
        ar["b_lam"], ar["b_cdf"] = np.concatenate(lam).astype(float), np.concatenate(cdf).astype(float)
        ar["b_rx"], ar["b_rz"] = np.concatenate(rx).astype(float), np.concatenate(rz).astype(float)
        gid = self.gid if self.gid is not None else np.full(len(self.tris), -1, np.int64)
        ar["gid"] = np.asarray(gid, np.int64)[order]
        ar["sell"] = (np.asarray(self.sell, float).reshape(-1, 6) if self.sell is not None and len(self.sell)
                      else np.zeros((1, 6)))
        ar["spectral"] = bool(self.spectral)
        # photometric-file lamps: one sampling table per lamp (the same angular cells for all), the lamp's axes
        from . import illum_ies as ies
        s_ies, cdfs, frames = [], [], []
        for sr in self.sources:
            if sr.ies is not None:
                p_, ce, pe = sr.ies.sampling()
                c = np.cumsum(p_)
                c[-1] = 1.0
                s_ies.append(len(cdfs))
                cdfs.append(c)
                frames.append(np.concatenate([np.asarray(v, float) for v in sr.frame]))
            else:
                s_ies.append(-1)
                frames.append(np.zeros(9))
        ar["s_ies"] = np.array(s_ies, np.int64)
        ar["ies_cdf"] = np.concatenate(cdfs) if cdfs else np.ones(1)
        ar["ies_nc"] = int(ies.NT * ies.NP)
        ar["ies_ce"] = np.cos(np.radians(np.linspace(0.0, 180.0, ies.NT + 1)))
        ar["ies_pe"] = np.radians(np.linspace(0.0, 360.0, ies.NP + 1))
        ar["s_frame"] = np.array(frames, float).reshape(len(self.sources), 9)
        # curved targets: a cell per triangle (BVH order), the target's kind
        tcell = np.full(len(self.tris), -1, np.int64)
        for tg in self.targets:
            if tg.curved:
                tcell[tg.tris_idx] = tg.tri_cell
        ar["tcell"] = tcell[order]
        ar["t_kind"] = np.array([1 if tg.curved else 0 for tg in self.targets], np.int64)
        self._arrays = ar
        return ar


# ------------------------------------------------------------------ geometry helpers
def _edges(T):
    """Directed edges of triangles T (K, 3): (3K, 2) and the triangle of each."""
    e = np.concatenate([T[:, [0, 1]], T[:, [1, 2]], T[:, [2, 0]]])
    return e, np.tile(np.arange(len(T)), 3)


def _signed_volume(P, T):
    a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    cen = P[np.unique(T)].mean(axis=0)
    return float(np.einsum("ij,ij->i", a - cen, np.cross(b - cen, c - cen)).sum() / 6.0)


def orient_outward(nodes, tris, groups):
    """Orient the triangles of every closed group (body) consistently, with the normals pointing out of the solid
    material: away from the body on its outer shell and into the cavity on the shell of a hollow. groups: list of
    triangle index arrays. Returns (tris, closed flags); a group with open or non-manifold edges, or one that
    cannot be oriented, is reported as not closed (it then has no inside)."""
    tris = np.array(tris, np.int64, copy=True)
    closed = []
    P = np.asarray(nodes, float)
    for idx in groups:
        idx = np.asarray(idx, np.int64)
        if len(idx) == 0:
            closed.append(False)
            continue
        T = tris[idx]
        ok = True
        # triangle-level BFS: flip a neighbour that uses a shared edge in the same direction
        e, owner = _edges(T)
        key = np.minimum(e[:, 0], e[:, 1]) * (len(P) + 1) + np.maximum(e[:, 0], e[:, 1])
        srt = np.argsort(key, kind="mergesort")
        _u, first, cnt = np.unique(key[srt], return_index=True, return_counts=True)
        if np.any(cnt != 2):
            ok = False                                   # open or non-manifold: no inside/outside
        adj = [[] for _ in range(len(T))]
        for f in first[cnt == 2]:
            i, j = srt[f], srt[f + 1]
            ti, tj = owner[i], owner[j]
            same = e[i, 0] == e[j, 0]                    # same direction -> orientations disagree
            adj[ti].append((tj, same))
            adj[tj].append((ti, same))
        flip = np.full(len(T), -1, np.int8)
        comp = np.full(len(T), -1, np.int64)
        nc = 0
        for s in range(len(T)):
            if flip[s] >= 0:
                continue
            flip[s], comp[s] = 0, nc
            stack = [s]
            while stack:
                u = stack.pop()
                for v, same in adj[u]:
                    want = flip[u] ^ (1 if same else 0)
                    if flip[v] < 0:
                        flip[v], comp[v] = want, nc
                        stack.append(v)
                    elif flip[v] != want:
                        ok = False                       # not orientable
            nc += 1
        f = flip == 1
        T[f] = T[f][:, [0, 2, 1]]
        # every shell encloses positive volume ...
        shells = [np.nonzero(comp == c)[0] for c in range(nc)]
        vols = []
        for sh in shells:
            v = _signed_volume(P, T[sh])
            if v < 0:
                T[sh] = T[sh][:, [0, 2, 1]]
            vols.append(abs(v))
        # ... except a cavity: a shell inside an odd number of the body's other shells is turned inside out
        if ok and nc > 1:
            for c, sh in enumerate(shells):
                p = P[T[sh[0], 0]] * 0.5 + P[T[sh[0], 1]] * 0.25 + P[T[sh[0], 2]] * 0.25
                inside = sum(_inside_closed(P, T[o], p) for k, o in enumerate(shells) if k != c)
                if inside % 2 == 1:
                    T[sh] = T[sh][:, [0, 2, 1]]
        tris[idx] = T
        closed.append(bool(ok and sum(vols) > 0))
    return tris, closed


def _plane_frame(P, T, normal, faces_name):
    """Flat-face check and in-plane axes of a set of triangles. Returns (origin, eu, ev, n, area)."""
    a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    cr = np.cross(b - a, c - a)
    area = 0.5 * np.linalg.norm(cr, axis=1)
    n = (normal * area[:, None]).sum(axis=0)
    n /= np.linalg.norm(n)
    pts = P[np.unique(T)]
    size = float(np.linalg.norm(pts.max(0) - pts.min(0)))
    cen = (pts * 1.0).mean(axis=0)
    dev = np.abs((pts - cen) @ n).max()
    ang = np.degrees(np.arccos(np.clip(normal @ n, -1, 1))).max()
    if dev > 1e-4 * size + 1e-6 or ang > 0.5:
        raise ValueError(f"The target {faces_name} is not flat (deviation {dev:.3g} mm, normals differ by up to "
                         f"{ang:.2g} deg). A target must be one flat face or several faces in one plane.")
    ax = np.argmax(np.abs(n))
    if np.abs(n[ax]) > 0.9999:                   # axis-aligned face: in-plane axes along the model axes
        cand = [np.eye(3)[k] for k in range(3) if k != ax]
        ext = [np.ptp(pts @ e) for e in cand]
        eu = cand[int(np.argmax(ext))] if abs(ext[0] - ext[1]) > 1e-9 * size else cand[0]
    else:
        q = pts - cen
        q = q - np.outer(q @ n, n)
        w, v = np.linalg.eigh(q.T @ q)
        eu = v[:, -1]
    eu = eu - (eu @ n) * n
    eu /= np.linalg.norm(eu)
    ev = np.cross(n, eu)
    return eu, ev, n, float(area.sum()), pts


def _coverage(P, T, o, eu, ev, du, dv, nu, nv):
    """Area of the triangles (in-plane) inside every cell, from a RASTER x RASTER sub-sample per cell; also the
    boolean raster itself."""
    S = RASTER
    u = (np.arange(nu * S) + 0.5) * du / S
    v = (np.arange(nv * S) + 0.5) * dv / S
    mask = np.zeros((nv * S, nu * S), bool)
    q = P[T] - o                                   # (K, 3, 3)
    tu, tv = q @ eu, q @ ev                        # (K, 3)
    for k in range(len(T)):
        x0, x1, x2 = tu[k]
        y0, y1, y2 = tv[k]
        i0 = max(int(np.floor(min(x0, x1, x2) / (du / S))), 0)
        i1 = min(int(np.ceil(max(x0, x1, x2) / (du / S))), nu * S)
        j0 = max(int(np.floor(min(y0, y1, y2) / (dv / S))), 0)
        j1 = min(int(np.ceil(max(y0, y1, y2) / (dv / S))), nv * S)
        if i1 <= i0 or j1 <= j0:
            continue
        X, Y = np.meshgrid(u[i0:i1], v[j0:j1])
        d = (y1 - y2) * (x0 - x2) + (x2 - x1) * (y0 - y2)
        if abs(d) < 1e-300:
            continue
        l0 = ((y1 - y2) * (X - x2) + (x2 - x1) * (Y - y2)) / d
        l1 = ((y2 - y0) * (X - x2) + (x0 - x2) * (Y - y2)) / d
        inside = (l0 >= -1e-12) & (l1 >= -1e-12) & (1 - l0 - l1 >= -1e-12)
        mask[j0:j1, i0:i1] |= inside
    cov = mask.reshape(nv, S, nu, S).sum(axis=(1, 3)) * (du * dv / (S * S))
    return cov, mask


def _target_grid(P, T, normal, name, faces, cells):
    eu, ev, n, area, pts = _plane_frame(P, T, normal, name)
    pu, pv = pts @ eu, pts @ ev
    u0, u1, v0, v1 = pu.min(), pu.max(), pv.min(), pv.max()
    L = max(u1 - u0, v1 - v0)
    d = L / max(int(cells), 2)
    nu = max(int(np.ceil((u1 - u0) / d - 1e-9)), 1)
    nv = max(int(np.ceil((v1 - v0) / d - 1e-9)), 1)
    du, dv = (u1 - u0) / nu, (v1 - v0) / nv          # cells fit the face's extent exactly
    plane = float(pts.mean(axis=0) @ n)
    o = u0 * eu + v0 * ev + plane * n
    cov, mask = _coverage(P, T, o, eu, ev, du, dv, nu, nv)
    # the raster misses the exact area by its sub-sample resolution: scale so the cells add up to the true area
    if cov.sum() > 0:
        cov = cov * (area / cov.sum())
    return TargetGrid(name=name, faces=list(faces), o=o, eu=eu, ev=ev, n=n, du=du, dv=dv, nu=nu, nv=nv,
                      cov=cov, mask=mask, area=area)


def _curved_grid(P, T, normal, idx, name, faces, cells):
    """A target that is not flat: its triangles grouped into patches of about 1 % of its area each (k-means on the
    triangle centres, a fixed seed - the same patches every run), at most one patch per triangle."""
    from scipy.cluster.vq import kmeans2
    a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    area = 0.5 * np.linalg.norm(np.cross(b - a, c - a), axis=1)
    cen = (a + b + c) / 3.0
    n = int(np.clip(round(int(cells) ** 2 / 36.0), 25, 400))
    n = max(1, min(n, len(T)))
    if n == len(T):
        lab = np.arange(len(T))
    else:
        _c, lab = kmeans2(cen, n, seed=12345, minit="++")
    used = np.unique(lab)
    lab = np.searchsorted(used, lab)                    # cells numbered 0..n-1 without gaps
    n = len(used)
    cov = np.bincount(lab, weights=area, minlength=n)
    cxyz = np.stack([np.bincount(lab, weights=area * cen[:, k], minlength=n) for k in range(3)], axis=1) / cov[:, None]
    nm = (normal * area[:, None]).sum(axis=0)
    nm = nm / (np.linalg.norm(nm) or 1.0)
    return TargetGrid(name=name, faces=list(faces), o=cxyz.mean(axis=0), eu=np.array([1.0, 0, 0]),
                      ev=np.array([0, 1.0, 0]), n=nm, du=1.0, dv=1.0, nu=n, nv=1, cov=cov.reshape(1, n),
                      mask=np.ones((1, n), bool), area=float(area.sum()), curved=True, tris_idx=np.asarray(idx),
                      tri_cell=lab.astype(np.int64), cell_xyz=cxyz)


def _inside_closed(P, T, p):
    """True when point p is inside the closed triangle set T (ray parity along a skewed direction)."""
    d = np.array([0.5772156649, 0.3141592654, 0.7536594451])
    d /= np.linalg.norm(d)
    a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    e1, e2 = b - a, c - a
    pv = np.cross(d, e2)
    det = np.einsum("ij,ij->i", e1, pv)
    ok = np.abs(det) > 1e-300
    inv = np.where(ok, 1.0 / np.where(ok, det, 1.0), 0.0)
    tv = p - a
    u = np.einsum("ij,ij->i", tv, pv) * inv
    q = np.cross(tv, e1)
    v = (q @ d) * inv
    t = np.einsum("ij,ij->i", e2, q) * inv
    hit = ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 0)
    return bool(hit.sum() % 2 == 1)


# ------------------------------------------------------------------ build
def orientation(nodes, tris, tri_face, face_body, bodies):
    """The outward-oriented triangles and the closed flag of every body: (tris, closed). It depends on the
    tessellation only, not on the study - the window works it out once, in the thread that loads the geometry, and
    hands it to build() (it is a triangle-by-triangle walk: seconds on a fine model, which froze the window at Run)."""
    tri_face = np.asarray(tri_face, np.int64)
    fb = np.asarray(face_body, np.int64).reshape(-1, 2)
    body_faces = {int(b): sorted({int(f) for f, bb in fb if bb == b}) for b in bodies}
    groups = [np.nonzero(np.isin(tri_face, body_faces[int(b)]))[0] for b in bodies]
    return orient_outward(np.asarray(nodes, float), np.asarray(tris, np.int64), groups)


def build(nodes, tris, tri_face, face_body, bodies, study, body_names=None, oriented=None):
    """Scene from a tessellation and an illum_model.IllumStudy. Raises ValueError with a plain message when the
    set-up cannot be traced. oriented: the result of orientation() for this tessellation, if already known."""
    P = np.asarray(nodes, float)
    tris = np.asarray(tris, np.int64)
    tri_face = np.asarray(tri_face, np.int64)
    fb = np.asarray(face_body, np.int64).reshape(-1, 2)
    names = dict(zip(bodies, body_names)) if body_names is not None else {}
    bname = lambda b: names.get(b, f"Body {b}")                                    # noqa: E731
    body_faces = {int(b): sorted({int(f) for f, bb in fb if bb == b}) for b in bodies}
    groups = [np.nonzero(np.isin(tri_face, body_faces[int(b)]))[0] for b in bodies]
    if oriented is not None:
        tris, closed = np.array(oriented[0], np.int64, copy=True), list(oriented[1])
    else:
        tris, closed = orient_outward(P, tris, groups)
    closed_of = {int(b): c for b, c in zip(bodies, closed)}
    a, b_, c = P[tris[:, 0]], P[tris[:, 1]], P[tris[:, 2]]
    cr = np.cross(b_ - a, c - a)
    ln = np.linalg.norm(cr, axis=1)
    good = ln > 0
    normal = np.zeros_like(cr)
    normal[good] = cr[good] / ln[good, None]
    M = len(tris)
    kind = np.full(M, tr.ABSORB, np.int64)
    refl = np.zeros(M)
    nglass = np.ones(M)
    tgt = np.full(M, -1, np.int64)
    src = np.full(M, -1, np.int64)
    faces_all = np.unique(tri_face)
    loc = {int(f): i for i, f in enumerate(faces_all)}
    face_local = np.array([loc[int(f)] for f in tri_face], np.int64)
    owner = {}                                              # face -> what set its surface ("Mirror 'x'")

    def claim(faces, what):
        for f in faces:
            if f not in loc:
                raise ValueError(f"{what}: face {f} is not in the model (was the geometry changed?)")
            if f in owner and owner[f] != what:
                raise ValueError(f"Face {f} is set twice: {owner[f]} and {what}. Remove it from one of them.")
            owner[f] = what

    for m in study.mirrors:
        what = f"mirror '{m.name}'"
        claim(m.faces, what)
        sel = np.isin(tri_face, m.faces)
        kind[sel], refl[sel] = tr.MIRROR, float(m.reflectance)
    for d in study.diffuse:
        what = f"reflective surface '{d.name}'"
        claim(d.faces, what)
        sel = np.isin(tri_face, d.faces)
        kind[sel], refl[sel] = tr.DIFFUSE, float(d.reflectance)
    spectral = bool(getattr(study, "colour", False))
    gid = np.full(M, -1, np.int64)
    sell_names = []
    for le in study.lenses:
        disp = None
        if spectral:
            from .illum_model import GLASS_DISPERSION
            disp = GLASS_DISPERSION.get(le.glass)
            if disp is not None and disp not in sell_names:
                sell_names.append(disp)
        for bdy in le.bodies:
            if not closed_of.get(int(bdy), False):
                raise ValueError(f"Lens '{le.name}': the body {bname(bdy)} is not a closed solid, so it has no "
                                 "inside for the light to refract into.")
            fs = body_faces[int(bdy)]
            claim(fs, f"lens '{le.name}'")
            sel = np.isin(tri_face, fs)
            kind[sel], nglass[sel] = tr.GLASS, float(le.n)
            if disp is not None:
                gid[sel] = sell_names.index(disp)
    sources = []
    for k, s in enumerate(study.sources):
        if s.lumens <= 0:
            raise ValueError(f"Light source '{s.name}': enter its luminous flux in lumens (more than 0).")
        if s.kind in ("point", "ies"):
            p = np.asarray(s.position, float)
            for bdy, idx in zip(bodies, groups):
                if closed_of[int(bdy)] and _inside_closed(P, tris[idx], p):
                    raise ValueError(f"Light source '{s.name}': the point ({p[0]:g}, {p[1]:g}, {p[2]:g}) mm is "
                                     f"inside {bname(bdy)}. Move it into the air.")
            if s.kind == "ies":
                from . import illum_ies as ies
                if not getattr(s, "ies_path", ""):
                    raise ValueError(f"Light source '{s.name}': choose the lamp's photometric file (.ies).")
                try:
                    ph = ies.read(s.ies_path)
                    fr = ies.frame(getattr(s, "aim", [0, 0, -1]), getattr(s, "zero_axis", [1, 0, 0]))
                except OSError as e:
                    raise ValueError(f"Light source '{s.name}': the file could not be read ({e}).") from None
                except ValueError as e:
                    raise ValueError(f"Light source '{s.name}': {e}") from None
                sources.append(Source(tr.SRC_IES, float(s.lumens), pos=p, name=s.name, ies=ph, frame=fr,
                                      bands=_bands(s) if spectral else None))
            else:
                sources.append(Source(tr.SRC_POINT, float(s.lumens), pos=p, name=s.name,
                                      bands=_bands(s) if spectral else None))
            continue
        if not s.faces:
            raise ValueError(f"Light source '{s.name}': select the face(s) that give off the light.")
        for f in s.faces:
            if f in owner and not owner[f].startswith("light source"):
                raise ValueError(f"Face {f} gives off light and is also {owner[f]}. An emitting face absorbs the "
                                 "light that falls back on it; remove it from the other set.")
            owner[f] = f"light source '{s.name}'"
            b = [int(bb) for ff, bb in fb if ff == f]
            if b and not closed_of.get(b[0], False):
                raise ValueError(f"Light source '{s.name}': face {f} belongs to {bname(b[0])}, which is not a closed "
                                 "solid, so the side the light leaves from is not defined.")
        t = np.nonzero(np.isin(tri_face, s.faces))[0]
        src[t] = k
        sources.append(Source(tr.SRC_BEAM if s.kind == "beam" else tr.SRC_LAMBERT, float(s.lumens), tris=t,
                              name=s.name, area=float(0.5 * ln[t].sum()), bands=_bands(s) if spectral else None))
    if not sources:
        raise ValueError("Add a light source (Light Source in the toolbar): the lumens it gives off and where.")
    targets, off = [], 0
    for k, tg in enumerate(study.targets):
        if not tg.faces:
            raise ValueError(f"Target '{tg.name}': select the face(s) to measure the light on.")
        for f in tg.faces:
            o_ = owner.get(f, "")
            if o_.startswith("mirror") or o_.startswith("lens"):
                raise ValueError(f"Target '{tg.name}': face {f} is {o_}. A target is a surface the light lands "
                                 "on - a matte or black face.")
        t = np.nonzero(np.isin(tri_face, tg.faces))[0]
        try:
            g = _target_grid(P, tris[t], normal[t], f"'{tg.name}'", tg.faces, study.cells)
        except ValueError as e:
            if "not flat" not in str(e):
                raise
            g = _curved_grid(P, tris[t], normal[t], t, f"'{tg.name}'", tg.faces, study.cells)
        rho = refl[t]
        g.reflectance = float(rho.max()) if (kind[t] == tr.DIFFUSE).any() else 0.0
        if (kind[t] == tr.DIFFUSE).any() and np.ptp(rho[kind[t] == tr.DIFFUSE]) > 1e-12:
            raise ValueError(f"Target '{tg.name}': its faces have different reflectances; make them one "
                             "reflective surface or split the target.")
        if (kind[t] == tr.DIFFUSE).any() and not (kind[t] == tr.DIFFUSE).all():
            raise ValueError(f"Target '{tg.name}': some of its faces are matte reflective and some black; make "
                             "them the same or split the target.")
        g.off = off
        off += g.nu * g.nv
        tgt[t] = k
        targets.append(g)
    if not targets:
        raise ValueError("Add a target (Target in the toolbar): the face(s) where the light is measured.")
    lo, hi = P.min(axis=0), P.max(axis=0)
    for s in sources:
        if s.pos is not None:
            lo, hi = np.minimum(lo, s.pos), np.maximum(hi, s.pos)
    diag = float(np.linalg.norm(hi - lo)) or 1.0
    from .illum_spectra import GLASSES as _SELL
    sell = np.array([list(_SELL[g][0]) + list(_SELL[g][1]) for g in sell_names], float).reshape(-1, 6)
    sc = Scene(nodes=P, tris=tris, normal=normal, kind=kind, refl=refl, nglass=nglass, tri_face=tri_face,
               tgt=tgt, src=src, face_tags=faces_all, face_local=face_local, sources=sources, targets=targets,
               diag=diag, eps=1e-7 * max(diag, float(np.abs(np.r_[lo, hi]).max())),
               owner=owner, body_faces=body_faces, closed=closed_of, spectral=spectral, gid=gid, sell=sell)
    return sc


def _bands(s):
    from . import illum_spectra as sp
    try:
        return sp.bands(getattr(s, "spectrum", "white"), getattr(s, "spectrum_value", 0.0))
    except ValueError as e:
        raise ValueError(f"Light source '{s.name}': {e}") from None
