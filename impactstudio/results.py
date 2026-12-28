"""Read converted OpenCourant results (anim -> legacy VTK, T01 -> CSV) and
convert them to user units (MPa, N, m/s, mm, g)."""
from __future__ import annotations

import contextlib
import csv
import glob
import os
import re
import threading

import numpy as np

G = 9.80665e-3  # mm/ms^2

# plot id -> (label, unit, source, field, kind, scale)
PLOTS = {
    "vm":    ("von Mises stress", "MPa", "cell", "3DELEM_Von_Mises", "scalar", 1000.0),
    "peeq":  ("Plastic strain", "-", "cell", "3DELEM_Plastic_Strain", "scalar", 1.0),
    "disp":  ("Displacement magnitude", "mm", "point", "Displacement", "mag", 1.0),
    "dx":    ("Displacement X", "mm", "point", "Displacement", 0, 1.0),
    "dy":    ("Displacement Y", "mm", "point", "Displacement", 1, 1.0),
    "dz":    ("Displacement Z", "mm", "point", "Displacement", 2, 1.0),
    "vel":   ("Velocity magnitude", "m/s", "point", "Velocity", "mag", 1.0),
    # (2026-12-25: "Acceleration magnitude" said nothing of its being the solver's raw value at one point, which jumps
    # with every element the wave passes; the whole body's, filtered, is in TimeHistory.body_acceleration)
    "acc":   ("Acceleration at single points, unfiltered", "g", "point", "Acceleration", "mag", 1.0 / G),
    "cont":  ("Contact force between bodies, at single points", "N", "point", "Contact_Forces", "mag", 1000.0),
    # (kg-mm-ms model units: energy is J and mass kg, so the field is J/kg as written - it was scaled by 1e6 until
    # 2026-12-13; checked: sum(ENER rho V) = the INTERNAL ENERGY of the time history, 0.03690 J on the bar test)
    "sener": ("Specific energy", "J/kg", "cell", "3DELEM_Specific_Energy", "scalar", 1.0),
}


def resample_uniform(t, series):
    t = np.asarray(t, float)
    if len(t) < 2:
        return t, [np.asarray(s, float) for s in series]
    keep = np.concatenate([[True], np.diff(t) > 0])
    t = t[keep]
    dt = float(np.median(np.diff(t)))
    tu = np.arange(t[0], t[-1] + 0.5 * dt, dt)
    return tu, [np.interp(tu, t, np.asarray(s, float)[keep]) for s in series]


def window_force(t_ms, p, window_ms=None):
    """The force that lasted, over time: |p(t + w) - p(t)| / w from a momentum or impulse history p (N s; one column, or
    X, Y, Z). Returns (times of the windows' middles ms, force N, w ms). w: 3 samples and at least 0.002 ms, unless
    given. A force read as the plain slope between two samples follows the solver's single time steps instead (a rigid
    floor stops node after node)."""
    t, p = np.asarray(t_ms, float), np.asarray(p, float)
    p = p.reshape(len(t), -1)
    if len(t) < 3:
        return np.zeros(0), np.zeros(0), 0.0
    w = window_ms or max(0.002, 3.0 * float(np.max(np.diff(t))))
    a = np.arange(t[0], t[-1] - w, w / 20.0)
    if len(a) < 2:
        return np.zeros(0), np.zeros(0), w
    d = np.stack([np.interp(a + w, t, c) - np.interp(a, t, c) for c in p.T], axis=1)
    return a + 0.5 * w, np.linalg.norm(d, axis=1) / w * 1000.0, w


def window_peak(t_ms, p, window_ms=None):
    """(the largest value of window_force in N, its time ms, the window ms)."""
    a, f, w = window_force(t_ms, p, window_ms)
    if not len(f):
        return 0.0, 0.0, w
    k = int(np.argmax(f))
    return float(f[k]), float(a[k]), w


# What a run is held to by itself. Source: Altair, "Computation Checks" of the Radioss user guide (help.altair.com/
# hwsolvers/rad/topics/solvers/rad/computation_checks_r.htm, read 2026-12-25): energy error under 5 % for a good model
# and 15 % at the most; hourglass energy under 10 % of the total; added mass under 1 %, above 3 % the results are
# probably bad.
ENERGY_GOOD, ENERGY_MAX, HOURGLASS_MAX, MASS_GOOD, MASS_MAX = 0.05, 0.15, 0.10, 0.01, 0.03


def run_checks(th, true_mass=None, floor=False):
    """Checks of one run that need no second solver: [(ok, plain sentence)].
    th: its TimeHistory; true_mass: the bodies' mass from the mesh and the materials (kg); floor: a rigid floor is part
    of the study."""
    out = []
    bal = th.energy_balance()
    if bal is not None:
        share, sign = bal
        txt = f"Energy balance: {share * 100:.2g} % of the energy is unaccounted for"
        if share > ENERGY_MAX:
            out.append((False, txt + " (15 % is the most a run may miss): do not use these results. Refine the mesh or "
                                     "shorten the run."))
        elif share > ENERGY_GOOD or (sign > 0 and share > 0.02):
            out.append((False, txt + " (a good run stays below 5 %, and gains no energy): refine the mesh and "
                                     "compare."))
        else:
            out.append((True, txt + " (good: below 5 %)"))
    hg = th.hourglass_share()
    if hg is not None and hg > HOURGLASS_MAX:
        out.append((False, f"Hourglass energy: {hg * 100:.2g} % of the total (below 10 % is wanted): refine the mesh."))
    add = th.added_mass(true_mass) if true_mass else None
    if add is not None and add > 1e-4:
        txt = f"Added mass: the solver ran with {add * 100:.2g} % more mass than the parts have (mass scaling)"
        if add > MASS_MAX:
            out.append((False, txt + ". Above 3 % the results are probably wrong: momentum, impulse and forces come "
                                     "out too high. Use a smaller minimum time step (Solution Settings)."))
        elif add > MASS_GOOD:
            out.append((False, txt + ". Impulses and forces come out too high by about as much; below 1 % is wanted."))
        else:
            out.append((True, txt + " (small: below 1 %)"))
    if floor:
        ff = th.floor_force()
        if ff is not None and ff[2][-1] > 0:
            t, _f, imp = ff
            pk, _tp, w = window_peak(t, imp)
            end = (imp[-1] - float(np.interp(t[-1] - w, t, imp))) / w * 1000.0
            if pk > 0 and end > 0.02 * pk:
                out.append((False, f"The run ended while the part was still pressed on the floor ({end:.3g} N at the "
                                   "end): the rebound is not reached and a later peak is missed. Give it more time "
                                   "after the impact (Result Options)."))
        elif ff is not None:
            out.append((False, "The part did not reach the rigid floor in this run. Give it more time, or check the "
                               "floor's position."))
    return out


def cfc_tag(t_ms, cfc, short=False):
    """How a series filtered with cfc_filter is to be labelled: the class, or 'unfiltered' when it was sampled too
    coarsely for the filter (found 2026-12-13: such series were still labelled CFC 1000)."""
    t = np.asarray(t_ms, float)
    if len(t) >= 2 and (t[1] - t[0]) * 1e-3 * cfc * 10.0 > 1.0:
        return "unfiltered" if short else f"unfiltered - sampled too coarsely for CFC {cfc:g}"
    return f"CFC {cfc:g}" if short else f"SAE J211 CFC {cfc:g}"


def cfc_known(acc, dt_s, cfc):
    """Does the record (its components) go on long enough for the peak after the filter to be known? The filter also
    looks at what comes after a moment, about 0.5 ms ahead at CFC 1000; a run that ends sooner leaves that open. The
    peak must come out the same within 5 % whether the last level goes on or nothing pushes any more. (2026-12-25: a
    bar with a 0.01 ms push, run for 0.028 ms, had 139 g from one solver and 549 g from the other, from forces that
    agree within 0.5 %.)"""
    a, b = (float(np.linalg.norm([cfc_filter(c, dt_s, cfc, after) for c in acc], axis=0).max())
            for after in (None, 0.0))
    return abs(a - b) <= 0.05 * max(a, b)


def cfc_filter(x, dt_s, cfc, after=None):
    """SAE J211-1 (Appendix C) channel frequency class filter: 2-pole
    Butterworth run forward then backward (phaseless, 4-pole overall).
    dt_s = sample period in seconds; needs uniform sampling.
    2.0775: each of the two runs has its -3 dB point there, so that both together have theirs at 5/3 of the class
    (2.0775 = 5/3 / (sqrt 2 - 1)^(1/4)); checked against that response in tests/check_impact_results.py. The class
    also sets what gets through: a half-sine pulse of 1 ms keeps 99.8 % of its peak at CFC 1000, one of 0.3 ms
    70 %, one of 0.1 ms 28 % - a short pulse's real peak is the unfiltered one (window_peak).
    The record is taken as starting from zero (nothing acted before the run) and as going on with its last level, or
    with `after` (see cfc_known).
    (2026-12-25: the filter started with the first two samples as they were. A part that is on the floor from the first
    step has its largest jump there: the drop of tests/bench_impact.py read 546,000 g filtered, 337,000 unfiltered.)"""
    x = np.asarray(x, float)
    if len(x) < 4:
        return x
    if dt_s * cfc * 10.0 > 1.0:
        # sampled below 10 x the channel class (SAE J211's rule): the recursive filter is not valid there and becomes
        # unstable once wd dt / 2 passes pi / 2 - leave the series unfiltered (found 2026-12-13)
        return x
    wd = 2 * np.pi * cfc * 2.0775
    wa = np.sin(wd * dt_s / 2) / np.cos(wd * dt_s / 2)
    den = 1 + np.sqrt(2) * wa + wa ** 2
    a0 = wa ** 2 / den
    a1, a2 = 2 * a0, a0
    b1 = -2 * (wa ** 2 - 1) / den
    b2 = (-1 + np.sqrt(2) * wa - wa ** 2) / den

    from scipy.signal import lfilter, lfilter_zi
    num, den_ = [a0, a1, a2], [1.0, -b1, -b2]
    half = 0.5 / (cfc * dt_s)                              # samples in half a period of the class
    last = float(np.mean(x[-max(1, min(int(half), len(x) // 20)):])) if after is None else after
    y = lfilter(num, den_, np.concatenate([x, np.full(int(4 * half) + 2, last)]))          # forward, from rest
    return lfilter(num, den_, y[::-1], zi=lfilter_zi(num, den_) * y[-1])[0][::-1][:len(x)]          # and back


def fragments(grid):
    """The separate pieces of each part in a frame's mesh (eroded elements already gone): two elements belong to the
    same piece when they share a face (a corner or an edge is not enough to hold a piece on).
    Returns (piece id per cell, numbered per part from 0 = the part's biggest piece, volume share of the piece in its
    part per cell, {part id: [volume share of each piece, biggest first]})."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    n = grid.n_cells
    if n == 0:
        return np.zeros(0, int), np.zeros(0), {}
    cells = np.asarray(grid.cells_dict.get(10, np.zeros((0, 4), int)))
    ct = np.asarray(grid.celltypes)
    order = np.nonzero(ct == 10)[0]
    if 24 in grid.cells_dict:                                     # quadratic tets: their corner nodes
        q = np.asarray(grid.cells_dict[24])[:, :4]
        cells = np.vstack([cells, q]) if len(cells) else q
        order = np.concatenate([order, np.nonzero(ct == 24)[0]])
    if len(order) != n:                                           # other solids: one piece per part (not split)
        pid = np.asarray(grid.cell_data["PART_ID"]) if "PART_ID" in grid.cell_data else np.ones(n, int)
        return np.zeros(n, int), np.ones(n), {int(k): [1.0] for k in np.unique(pid)}
    tet = np.empty((n, 4), int)
    tet[order] = cells
    f = np.sort(np.concatenate([tet[:, [0, 1, 2]], tet[:, [0, 1, 3]], tet[:, [0, 2, 3]], tet[:, [1, 2, 3]]]), axis=1)
    owner = np.tile(np.arange(n), 4)
    _u, inv = np.unique(f, axis=0, return_inverse=True)
    inv = inv.ravel()
    srt = np.argsort(inv, kind="stable")
    same = inv[srt][1:] == inv[srt][:-1]
    a, b = owner[srt][1:][same], owner[srt][:-1][same]
    g = coo_matrix((np.ones(len(a)), (a, b)), shape=(n, n))
    _k, lab = connected_components(g, directed=False)
    P = np.asarray(grid.points)
    x = P[tet]
    vol = np.abs(np.einsum("ij,ij->i", x[:, 1] - x[:, 0], np.cross(x[:, 2] - x[:, 0], x[:, 3] - x[:, 0]))) / 6.0
    pid = np.asarray(grid.cell_data["PART_ID"]) if "PART_ID" in grid.cell_data else np.ones(n, int)
    piece, share, shares = np.zeros(n, int), np.zeros(n), {}
    for p in np.unique(pid):
        sel = np.nonzero(pid == p)[0]
        labs, inv_l = np.unique(lab[sel], return_inverse=True)
        v = np.bincount(inv_l, weights=vol[sel], minlength=len(labs))
        rank = np.argsort(-v)
        pos = np.empty(len(labs), int)
        pos[rank] = np.arange(len(labs))
        piece[sel] = pos[inv_l]
        tot = float(v.sum()) or 1.0
        share[sel] = v[inv_l] / tot
        shares[int(p)] = [float(x_) / tot for x_ in v[rank]]
    return piece, share, shares


_SOLID_TYPES = (10, 24, 12, 13, 14)          # tetra, quadratic tetra, hexa, wedge, pyramid


def read_legacy_vtk(path):
    """A legacy ASCII .vtk unstructured grid read with numpy only - no VTK object is made, so it is safe in a worker
    thread. (VTK objects made outside the window's thread deadlocked the program: the worker held Python's lock
    while waiting for VTK's garbage-collector lock, the window held that lock while a VTK observer waited for
    Python's - ImpactStudio results froze for good, found by tests/gui_abuse_all.py 2026-12-13.)
    Returns dict(points (n,3), offsets (m+1,), conn (k,), types (m,), point_data {name: array}, cell_data {...})."""
    with open(path, "rb") as fh:
        head = [fh.readline() for _ in range(4)]
        if head[2].strip().upper() != b"ASCII":
            raise ValueError(f"{os.path.basename(path)}: not an ASCII legacy VTK file")
        tok = fh.read().split()
    out = {"point_data": {}, "cell_data": {}}
    target, n_target, i, n = None, 0, 0, len(tok)

    def nums(k, dtype=float):
        nonlocal i
        a = np.array(tok[i:i + k], dtype=dtype)
        i += k
        return a

    def isnum(t):
        try:
            float(t)
            return True
        except ValueError:
            return False
    while i < n:
        kw = tok[i].upper()
        if kw == b"FIELD":
            k = int(tok[i + 2])
            i += 3
            for _ in range(k):
                name, nc, nt = tok[i].decode(), int(tok[i + 1]), int(tok[i + 2])
                i += 4
                a = nums(nc * nt).reshape(nt, nc) if nc > 1 else nums(nt)
                if target is not None:
                    out[target][name] = a
        elif kw == b"POINTS":
            np_ = int(tok[i + 1])
            i += 3
            out["points"] = nums(3 * np_).reshape(-1, 3)
        elif kw == b"CELLS":
            nc, size = int(tok[i + 1]), int(tok[i + 2])
            i += 3
            raw = nums(size, np.int64)
            off, conn, p = np.zeros(nc + 1, np.int64), [], 0
            for c in range(nc):
                k = int(raw[p])
                conn.append(raw[p + 1:p + 1 + k])
                off[c + 1] = off[c] + k
                p += k + 1
            out["offsets"], out["conn"] = off, (np.concatenate(conn) if conn else np.zeros(0, np.int64))
        elif kw == b"CELL_TYPES":
            k = int(tok[i + 1])
            i += 2
            out["types"] = nums(k, np.int64)
        elif kw in (b"POINT_DATA", b"CELL_DATA"):
            target = "point_data" if kw == b"POINT_DATA" else "cell_data"
            n_target = int(tok[i + 1])
            i += 2
        elif kw == b"SCALARS":
            name = tok[i + 1].decode()
            i += 3
            nc = 1
            if i < n and isnum(tok[i]):
                nc = int(tok[i])
                i += 1
            if i < n and tok[i].upper() == b"LOOKUP_TABLE":
                i += 2
            a = nums(nc * n_target)
            out[target][name] = a.reshape(n_target, nc) if nc > 1 else a
        elif kw in (b"VECTORS", b"NORMALS", b"TENSORS"):
            name = tok[i + 1].decode()
            i += 3
            w = 9 if kw == b"TENSORS" else 3
            out[target][name] = nums(w * n_target).reshape(n_target, w)
        elif kw == b"LOOKUP_TABLE":
            i += 3 + 4 * int(tok[i + 2])
        else:
            raise ValueError(f"{os.path.basename(path)}: unexpected '{tok[i].decode(errors='replace')}'")
    return out


def _frame_stats(path, plots):
    """For one frame file: per plot (min, max, xyz of the max, source) over the solid cells of real parts that are not
    eroded (as Frames.mesh keeps them) - numpy only, see read_legacy_vtk."""
    d = read_legacy_vtk(path)
    types, cd, pd = d["types"], d["cell_data"], d["point_data"]
    keep = np.isin(types, _SOLID_TYPES)
    if "PART_ID" in cd:
        keep &= np.asarray(cd["PART_ID"]) > 0
    if "EROSION_STATUS" in cd:
        keep &= np.asarray(cd["EROSION_STATUS"]) != 0
    cells = np.nonzero(keep)[0]
    off, conn, P = d["offsets"], d["conn"], d["points"]
    used = np.zeros(len(P), bool)
    for c in cells:
        used[conn[off[c]:off[c + 1]]] = True
    pts = np.nonzero(used)[0]
    out = {}
    for k in plots:
        label, unit, src, field, kind, scale = PLOTS[k]
        data = cd if src == "cell" else pd
        if field not in data:
            out[k] = None
            continue
        a = np.asarray(data[field], float)
        if kind == "mag":
            a = np.linalg.norm(a, axis=1)
        elif isinstance(kind, int):
            a = a[:, kind]
        sel = cells if src == "cell" else pts
        if not len(sel):
            out[k] = None
            continue
        v = a[sel] * scale
        j = int(np.argmax(v))
        if src == "cell":
            c = sel[j]
            loc = P[conn[off[c]:off[c + 1]]].mean(axis=0)
        else:
            loc = P[sel[j]]
        out[k] = (float(np.min(v)), float(v[j]), np.asarray(loc, float), src)
    return out


CRUSHED_MAX = 0.005          # share of the mass: as much as automatic mass scaling may add, the same error in a momentum


def crushed(workdir, job="model"):
    """[(element number, time in ms)] of the elements the solver removed because they were crushed flat
    (deck.DT_DELETE), not because their material broke: its listing names each one; the time is the last one printed before it.
    (2026-12-25: they were counted with the broken ones.)"""
    out, t = [], 0.0
    with contextlib.suppress(OSError):
        with open(os.path.join(workdir, f"{job}_0001.out"), errors="replace") as fh:
            for line in fh:
                if line.startswith("  -- DELETE SOLID ELEMENTS"):
                    out.append((int(line.split()[-1]), t))
                elif m := re.match(r"\s*\d+\s+([\d.]+(?:E[+-]\d+)?)\s+[\d.]+(?:E[+-]\d+)?\s+[A-Z]", line):
                    t = float(m.group(1))
    return out


def crushed_check(gone, masses):
    """(ok, plain sentence) on the elements crushed() gives; None when there are none. masses: deck.element_masses."""
    ids = np.array(sorted({n for n, _t in gone if 0 < n <= len(masses)}), int)
    if not len(ids):
        return None
    share = float(masses[ids - 1].sum() / masses.sum())
    txt = (f"{len(ids):,} element{'s were' if len(ids) > 1 else ' was'} crushed flat and removed, {share * 100:.2g} % of "
           "the mass")
    if share > CRUSHED_MAX:
        return False, txt + (": the part has lost material that did not break, and forces and impulses after that come "
                             "out too low. Compare a finer mesh before you use these results.")
    return True, txt + " (small: below 0.5 %)"


class Frames:
    def __init__(self, workdir: str, job: str = "model"):
        # (empty files - a conversion of a truncated animation file that failed - are not frames; 2026-12-13)
        # (A1000.vtk and on too: past A999 the solver writes four digits - review 2026-12-24)
        self.files = sorted((f for f in glob.glob(os.path.join(workdir, f"{job}A[0-9][0-9][0-9]*.vtk"))
                             if re.search(r"A\d{3,}\.vtk$", f) and os.path.getsize(f) > 0),
                            key=lambda f: int(re.search(r"A(\d+)\.vtk$", f).group(1)))
        self._cache = {}
        self.times = [self._read_time(f) for f in self.files]
        self._ranges = {}
        self._stats = None                  # scan(): per plot, per frame (min, max, index of the max, source)
        self._lock = threading.RLock()      # the results may be scanned in a worker thread (gui: results reading)

    def __len__(self):
        return len(self.files)

    @staticmethod
    def _read_time(path):
        with open(path, errors="replace") as fh:
            for _ in range(12):
                line = fh.readline()
                if line.startswith("TIME"):
                    return float(fh.readline().split()[0])
        return 0.0

    def mesh(self, i):
        with self._lock:
            return self._mesh(i)

    def _mesh(self, i):
        import pyvista as pv
        if i not in self._cache:
            g = pv.read(self.files[i])
            # keep only solid cells of real parts, drop eroded elements
            keep = np.ones(g.n_cells, bool)
            if "PART_ID" in g.cell_data:
                keep &= g.cell_data["PART_ID"] > 0
            if "EROSION_STATUS" in g.cell_data:
                keep &= g.cell_data["EROSION_STATUS"] != 0
            ct = np.asarray(g.celltypes)
            keep &= np.isin(ct, (10, 24, 12, 13, 14))  # tetra, quadratic tetra, hexa, wedge, pyramid
            if not keep.all():
                g = g.extract_cells(np.nonzero(keep)[0])
            if len(self._cache) > 6:
                self._cache.pop(next(iter(self._cache)))
            self._cache[i] = g
        return self._cache[i]

    def _raw(self, i):
        """Frame i's file as read (every cell, particles included) - the last three are kept: the actual view read
        the same file twice more per frame (debris, broken), part of a 2.1 s pause in the window."""
        import pyvista as pv
        with self._lock:
            raw = self.__dict__.setdefault("_raw_cache", {})
            if i not in raw:
                if len(raw) >= 3:
                    raw.pop(next(iter(raw)))
                raw[i] = pv.read(self.files[i])
            return raw[i]

    def debris(self, i):
        """The debris particles in flight at frame i: (positions (n, 3) mm, diameters (n,) mm, body part id per
        particle) - each one is the mass of a failed element carried on by the solver (Sol2SPH); dormant
        particles (inside elements that have not failed) are left out."""
        g = self._raw(i)
        if 1 not in g.cells_dict:
            return np.zeros((0, 3)), np.zeros(0), np.zeros(0, int)
        ct = np.asarray(g.celltypes)
        vert = np.nonzero(ct == 1)[0]
        on = np.ones(len(vert), bool)
        if "EROSION_STATUS" in g.cell_data:
            on &= np.asarray(g.cell_data["EROSION_STATUS"])[vert] == 1
        pid = np.asarray(g.cell_data["PART_ID"])[vert] if "PART_ID" in g.cell_data else np.zeros(len(vert), int)
        dia = (np.asarray(g.cell_data["SPHELEM_Diameter"])[vert] if "SPHELEM_Diameter" in g.cell_data
               else np.ones(len(vert)))
        pts = np.asarray(g.points)[np.asarray(g.cells_dict[1]).ravel()]
        from .deck import DEBRIS_ID, DEBRIS_ID_OLD
        pid = pid[on]
        return pts[on], dia[on], pid - np.where(pid > DEBRIS_ID, DEBRIS_ID, DEBRIS_ID_OLD)

    def broken(self, i):
        """(solid elements eroded by frame i, solid elements of the parts in all). An element is eroded - deleted -
        when its plastic strain reaches the material's failure strain, or when it is crushed flat (deck.DT_DELETE)."""
        if not hasattr(self, "_broken"):
            self._broken = {}
        if i not in self._broken:
            g = self._raw(i)
            solids = np.isin(np.asarray(g.celltypes), (10, 24, 12, 13, 14))
            if "PART_ID" in g.cell_data:
                solids &= g.cell_data["PART_ID"] > 0
            gone = np.zeros(g.n_cells, bool)
            if "EROSION_STATUS" in g.cell_data:
                gone = solids & (g.cell_data["EROSION_STATUS"] == 0)
            self._broken[i] = (int(gone.sum()), int(solids.sum()))
        return self._broken[i]

    def values(self, i, plot):
        return self._values_of(self.mesh(i), plot)

    @staticmethod
    def _values_of(g, plot):
        label, unit, src, field, kind, scale = PLOTS[plot]
        data = g.cell_data if src == "cell" else g.point_data
        if field not in data:
            return None, src
        a = np.asarray(data[field], float)
        if kind == "mag":
            a = np.linalg.norm(a, axis=1)
        elif isinstance(kind, int):
            a = a[:, kind]
        return a * scale, src

    def scan(self):
        """One pass over every frame: for every plot, per frame, its smallest and largest value and where the largest
        is - all that range() and peak() need. They used to read every frame again for each plot and each call (the
        frame cache holds 7): opening the results of a drop test read ~120 frame files in the window's thread and froze
        it for 13.6 s, its report 16.7 s (tests/gui_abuse_all.py). The values are the same."""
        if self._stats is None:
            # read without holding the frame lock (the window's mesh() calls must not wait seconds for it)
            st = {k: [] for k in PLOTS}
            for i in range(len(self)):
                # numpy only (no VTK object): scan() runs in worker threads (results reading, the impact
                # cross-check) - VTK there deadlocked the window (read_legacy_vtk)
                try:
                    fs = _frame_stats(self.files[i], PLOTS)
                except (ValueError, OSError, IndexError, KeyError):     # a damaged frame: no values, not a failure
                    fs = {k: None for k in PLOTS}
                for k in PLOTS:
                    st[k].append(fs[k])
            with self._lock:
                if self._stats is None:
                    self._stats = st
        return self._stats

    def range(self, plot):
        if plot not in self._ranges:
            lo, hi = np.inf, -np.inf
            for s in self.scan()[plot]:
                if s is not None:
                    lo, hi = min(lo, s[0]), max(hi, s[1])
            self._ranges[plot] = (lo, hi) if lo <= hi else (0.0, 1.0)
        return self._ranges[plot]

    def peak(self, plot):
        """(max value, frame index, xyz location) across all frames (the first frame that has it)."""
        best = (-np.inf, 0, None)
        for i, s in enumerate(self.scan()[plot]):
            if s is not None and s[1] > best[0]:
                best = (s[1], i, s[2])                 # s[2]: where the max is (cell centre or node), mm
        return best


# the rigid floor's columns: "<TH group title 'floor'> <wall id 1> <wall title 'rigid_floor'> var NN" (deck.py) - a
# body named "floor..." is not one of them (review 2026-12-24: its columns were read as the floor's impulse)
_FLOOR_COL = re.compile(r"^floor\s+1\s+rigid_floor\b")


class TimeHistory:
    def __init__(self, path: str):
        with open(path, newline="") as fh:
            rows = list(csv.reader(fh))
        if not rows or not rows[0]:
            # (review 2026-12-24: an empty file raised IndexError and the run's valid frames were dropped with it)
            raise ValueError(f"{os.path.basename(path)} is empty")
        self.header = [h.strip() for h in rows[0]]
        data = []
        for r in rows[1:]:
            try:
                data.append([float(x) for x in r[:len(self.header)]])
            except ValueError:
                continue
        self.data = np.array(data) if data else np.zeros((0, len(self.header)))
        self.t = self.data[:, 0] if len(self.data) else np.zeros(0)

    @staticmethod
    def find(workdir, job="model"):
        p = os.path.join(workdir, f"{job}T01.csv")
        return TimeHistory(p) if os.path.exists(p) else None

    def col(self, name):
        for k, h in enumerate(self.header):
            if h == name:
                return self.data[:, k]
        raise KeyError(name)

    def global_energy(self):
        """dict label -> (t ms, values J)."""
        out = {}
        for key, lab in [("KINETIC ENERGY", "Kinetic energy"), ("INTERNAL ENERGY", "Internal energy"),
                         ("CONTACT ENERGY", "Contact energy"), ("HOURGLASS ENERGY", "Hourglass energy"),
                         ("EXTERNAL WORK", "External work"), ("PLASTIC WORK", "Plastic work")]:
            try:
                out[lab] = (self.t, self.col(key))
            except KeyError:
                pass
        return out

    def _try(self, name):
        try:
            return self.col(name)
        except KeyError:
            return None

    def energy_balance(self):
        """(largest share of the run's energy that is unaccounted for, its sign: +1 energy came from nowhere, -1 energy
        got lost) - or None. Kinetic + internal + contact + hourglass energy must stay equal to what was there at the
        start plus the work done from outside (loads, driven faces, gravity, the floor's friction)."""
        ke, ie = self._try("KINETIC ENERGY"), self._try("INTERNAL ENERGY")
        if ke is None or ie is None or len(ke) < 2:
            return None
        e = ke + ie
        big = float(np.max(np.abs(e)))
        for k, s in (("CONTACT ENERGY", 1.0), ("HOURGLASS ENERGY", 1.0), ("EXTERNAL WORK", -1.0)):
            c = self._try(k)
            if c is not None:
                e = e + s * c
        miss = e - e[0]
        if not big > 0:
            return None
        k = int(np.argmax(np.abs(miss)))
        return float(abs(miss[k]) / big), (1 if miss[k] > 0 else -1)

    def hourglass_share(self):
        hg, ie, ke = self._try("HOURGLASS ENERGY"), self._try("INTERNAL ENERGY"), self._try("KINETIC ENERGY")
        if hg is None or ie is None or ke is None or not len(hg):
            return None
        tot = float(np.max(ie + ke + np.abs(hg)))
        return float(np.max(np.abs(hg))) / tot if tot > 0 else None

    def added_mass(self, true_mass):
        """The mass the solver added to hold its time step, as a share of the parts' true mass (kg): its MASS column
        counts it. (Not from its ADDED MASS column: with debris particles armed that one read -99.999 % on a run that
        had added 0.002 % - 2026-12-25.) None without the column."""
        m = self._try("MASS")
        if m is None or not len(m) or not true_mass > 0:
            return None
        return float(np.max(m)) / float(true_mass) - 1.0

    def floor_force(self):
        """Rigid-floor normal force (N) vs time, from the stored impulse history.

        Radioss stores wall *impulses* (kN*ms); the force is their time derivative.
        Returns (t, |F|, impulse N*s) or None."""
        cols = [k for k, h in enumerate(self.header) if _FLOOR_COL.match(h)]
        if len(cols) < 3:
            return None
        imp = self.data[:, cols[:3]]               # normal impulse X, Y, Z  (kN*ms = N*s)
        mag = np.linalg.norm(imp, axis=1)
        t = self.t
        if len(t) < 3:
            return None
        f = np.gradient(mag, t) * 1000.0             # kN -> N
        return t, np.maximum(f, 0.0), mag

    def body_acceleration(self, cfc=1000):
        """Rigid-body (centre-of-mass) acceleration of each body in g, from its momentum history and its mass at the
        start: a = dp/dt / m0, filtered with SAE J211 CFC `cfc` (0 = raw). Returns dict name -> (t_ms, |a| g,
        (ax, ay, az) g).
        The solver's part momentum counts every element, deleted ones too, with the velocity of its nodes; the part's
        MASS only those that still stand (measured on stored runs, with and without debris: tests/bench_impact_b5.py E1
        0.119968 N s for all elements, 0.0604737 for the standing ones, 0.119968 in the history). So the mass that
        belongs to this momentum is the one at the start. (2026-12-24 to 25 it was p / m(t): a cube pulled at 10 m/s
        "moved" at 36 m/s once half its elements were gone, and its acceleration came out twice too large.)"""
        out = {}
        mom = {c: self.part_series(c) for c in ("XMOM", "YMOM", "ZMOM", "MASS")}
        for name, m in mom["MASS"].items():
            if name not in mom["XMOM"] or not m[0] > 0:
                continue
            t, comps = resample_uniform(self.t, [mom[c][name] for c in ("XMOM", "YMOM", "ZMOM")])
            if len(t) < 5:
                continue
            dt = t[1] - t[0]
            acc = []
            for p in comps:
                a = np.gradient(p / float(m[0]), dt) / G         # kg*mm/ms / kg -> mm/ms; mm/ms^2 -> g
                if cfc:
                    a = cfc_filter(a, dt * 1e-3, cfc)
                acc.append(a)
            acc = np.array(acc)
            out[name] = (t, np.linalg.norm(acc, axis=0), acc)
        return out

    def cfc_open(self, cfc=1000):
        """The bodies whose filtered acceleration is not known when the run ends (cfc_known)."""
        return [n for n, (t, _a, c) in self.body_acceleration(0).items() if not cfc_known(c, (t[1] - t[0]) * 1e-3, cfc)]

    def body_peaks(self, window_ms=None):
        """dict name -> (largest lasting net force on the body in N, its time ms, the window ms, the same as the
        acceleration of the whole body in g). The net force is everything that acts on it - contact, floor, loads,
        supports, weight - from its momentum (window_peak): no filter, so a pulse too short for CFC 1000 is in it.
        (The momentum counts eroded elements too, the mass is the one at the start: see body_acceleration.)"""
        out = {}
        mom = {c: self.part_series(c) for c in ("XMOM", "YMOM", "ZMOM", "MASS")}
        for name, m in mom["MASS"].items():
            if name not in mom["XMOM"] or not m[0] > 0:
                continue
            f, t, w = window_peak(self.t, np.stack([mom[c][name] for c in ("XMOM", "YMOM", "ZMOM")], axis=1), window_ms)
            out[name] = (f, t, w, f / float(m[0]) / (G * 1e3))               # N; N / kg = m/s^2 -> g (9.80665 m/s^2)
        return out

    def broken_off(self):
        """dict name -> share of the body's mass that was deleted by the end of the run (bodies that lost any)."""
        return {n: 1.0 - float(m[-1]) / float(m[0]) for n, m in self.part_series("MASS").items()
                if n not in ("ADDED", "PERCENTAGE ADDED", "INLET", "OUTLET") and m[0] > 0 and m[-1] < (1 - 1e-6) * m[0]}

    def part_series(self, var):
        """dict part name -> values for var in (IE, KE, ...)."""
        out = {}
        for k, h in enumerate(self.header):
            m = re.match(r"(.+?)\s+" + re.escape(var) + r"$", h)
            if m and not _FLOOR_COL.match(h):           # (a body named "floor..." is a body: review 2026-12-24)
                out[m.group(1).strip()] = self.data[:, k]
        return out
