"""Shell and beam model shared by the shell / beam adapters (P1 of docs/PLAN_2026-12-24.md).

Units: mm, N, MPa, tonne/mm^3, s. Every node has 6 degrees of freedom: 1-3 translations, 4-6 rotations about
X, Y, Z (radians). Each adapter writes its own solver's input from this model: the element formulation, the
pressure and the mass are the solver's own, so the cross-check is between independent codes.

Pressure on a shell: positive p pushes along -n, n the element normal by the right-hand rule of its node order
(like "pressure into the face" of the solid studies when n points out of the body).
"""
from __future__ import annotations

import json
import math
from dataclasses import dataclass, field, asdict

import numpy as np

ANALYSES = ("static", "frequency", "buckling")


def section_props(sec: dict) -> dict:
    """Area, second moments (Iy about the local y axis, Iz about local z) and torsion constant J of a beam section.

    Local axes: x along the beam, y = the section's 'width' direction, z = its 'height' direction.
    rect b x h (b along y, h along z); circ d; pipe D, t; box b x h, wall t (thin-walled Bredt J).
    """
    k = sec["shape"]
    if k == "general":                   # measured from a CAD cross-section (section.properties)
        return {"A": float(sec["A"]), "Iy": float(sec["Iy"]), "Iz": float(sec["Iz"]), "J": float(sec["J"])}
    if k == "rect":
        b, h = float(sec["b"]), float(sec["h"])
        a, c = max(b, h), min(b, h)
        J = a * c ** 3 * (1 / 3 - 0.21 * c / a * (1 - c ** 4 / (12 * a ** 4)))     # Roark, table 10.7 case 4
        return {"A": b * h, "Iy": b * h ** 3 / 12, "Iz": h * b ** 3 / 12, "J": J}
    if k == "circ":
        d = float(sec["d"])
        I = math.pi * d ** 4 / 64
        return {"A": math.pi * d ** 2 / 4, "Iy": I, "Iz": I, "J": 2 * I}
    if k == "pipe":
        D, t = float(sec["D"]), float(sec["t"])
        d = D - 2 * t
        I = math.pi * (D ** 4 - d ** 4) / 64
        return {"A": math.pi * (D ** 2 - d ** 2) / 4, "Iy": I, "Iz": I, "J": 2 * I}
    if k == "box":
        b, h, t = float(sec["b"]), float(sec["h"]), float(sec["t"])
        bi, hi = b - 2 * t, h - 2 * t
        Am = (b - t) * (h - t)
        J = 4 * Am ** 2 * t / (2 * (b - t) + 2 * (h - t))
        return {"A": b * h - bi * hi, "Iy": (b * h ** 3 - bi * hi ** 3) / 12, "Iz": (h * b ** 3 - hi * bi ** 3) / 12,
                "J": J}
    raise ValueError(f"unknown section shape {k}")


@dataclass
class ShellModel:
    nodes: object = field(default_factory=list)        # (n, 3) mm
    shells: list = field(default_factory=list)         # [{"conn": (m, 3|4) 0-based, "t": mm, "name"}]
    beams: list = field(default_factory=list)          # [{"conn": (m, 2), "section": {...}, "orient": [x,y,z], "name"}]
    E: float = 210000.0                                 # MPa
    nu: float = 0.3
    rho: float = 7.85e-9                                # tonne/mm^3
    bcs: list = field(default_factory=list)            # [{"nodes": [...], "dofs": [1..6]}] held at zero
    forces: list = field(default_factory=list)         # [{"nodes": [...], "F": [Fx,Fy,Fz,Mx,My,Mz]}] per node
    pressures: list = field(default_factory=list)      # [{"group": i, "p": MPa}] on all elements of shell group i
    gravity: list = field(default_factory=lambda: [0.0, 0.0, 0.0])   # acceleration, mm/s^2 (self weight)
    analysis: str = "static"
    n_modes: int = 6
    order: int = 1                                      # 1 = 3/4-node shells, 2-node beams; 2 = quadratic
    # positions of edge mid-points on the true (curved) surface, [[a, b, x, y, z], ...] for edge a-b: solvers that
    # add mid-side nodes (CalculiX S8R / S6) put them there; edges not listed get the straight mid-point
    midside: list = field(default_factory=list)
    options: dict = field(default_factory=dict)          # per-solver settings, e.g. {"ccx_quadratic": False}
    name: str = "model"

    def to_json(self, path):
        d = asdict(self)
        d["nodes"] = np.asarray(self.nodes, float).tolist()
        for g in d["shells"] + d["beams"]:
            g["conn"] = np.asarray(g["conn"], int).tolist()
        for b in d["bcs"] + d["forces"]:
            b["nodes"] = [int(x) for x in b["nodes"]]
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(d, fh)

    @classmethod
    def from_json(cls, path):
        with open(path, encoding="utf-8") as fh:
            d = json.load(fh)
        m = cls(**d)
        m.nodes = np.asarray(m.nodes, float)
        for g in m.shells + m.beams:
            g["conn"] = np.asarray(g["conn"], int)
        return m


@dataclass
class ShellResult:
    solver: str
    disp: np.ndarray | None = None          # (n, 6) static: translations mm, rotations rad
    freqs: np.ndarray | None = None         # Hz
    modes: np.ndarray | None = None         # (k, n, 3) mode shapes, translations
    factors: np.ndarray | None = None       # buckling load factors
    reaction: np.ndarray | None = None      # total reaction force at the held nodes (3,)
    vm_top: np.ndarray | None = None        # (n,) von Mises stress on the +n surface of the shells, MPa (static)
    vm_bot: np.ndarray | None = None        # (n,) the same on the -n surface
    extra: dict = field(default_factory=dict)


def save_result(r: ShellResult, path):
    d = {k: v for k, v in asdict(r).items() if v is not None and k != "extra"}
    d["extra"] = json.dumps(r.extra)
    np.savez(path, **d)


def load_result(path) -> ShellResult:
    z = np.load(path, allow_pickle=False)
    r = ShellResult(solver=str(z["solver"]))
    for k in ("disp", "freqs", "modes", "factors", "reaction", "vm_top", "vm_bot"):
        if k in z:
            setattr(r, k, z[k])
    r.extra = json.loads(str(z["extra"]))
    return r


# ---------------------------------------------------------------- structured meshes for the benchmarks

def grid_quads(nx, ny):
    """Quads of an (nx+1) x (ny+1) node grid, row-major node numbering, counter-clockwise."""
    q = []
    for j in range(ny):
        for i in range(nx):
            a = j * (nx + 1) + i
            q.append([a, a + 1, a + nx + 2, a + nx + 1])
    return np.array(q, int)


def rect_plate(a, b, nx, ny):
    xs, ys = np.linspace(0, a, nx + 1), np.linspace(0, b, ny + 1)
    X, Y = np.meshgrid(xs, ys)
    P = np.c_[X.ravel(), Y.ravel(), np.zeros(X.size)]
    return P, grid_quads(nx, ny)


def quads_to_tris(q):
    return np.r_[q[:, [0, 1, 2]], q[:, [0, 2, 3]]]


def nodal_average(n_nodes, conns, values):
    """Element values (one per element, groups in order) -> node values, the plain average of the elements around
    that have one (NaN = no value)."""
    acc, cnt = np.zeros(n_nodes), np.zeros(n_nodes)
    k = 0
    for c in conns:
        c = np.asarray(c, int)
        v = np.asarray(values[k:k + len(c)], float)
        k += len(c)
        ok = np.isfinite(v)               # elements without a value (NaN) do not spoil their neighbours' nodes
        for j in range(c.shape[1]):       # (review 2026-12-24: a triangle's NaN reached every node around it)
            np.add.at(acc, c[ok, j], v[ok])
            np.add.at(cnt, c[ok, j], 1)
    out = np.full(n_nodes, np.nan)
    m = cnt > 0
    out[m] = acc[m] / cnt[m]
    return out


def von_mises(s):
    """s (..., 6): xx yy zz xy yz zx."""
    s = np.asarray(s, float)
    xx, yy, zz, xy, yz, zx = (s[..., i] for i in range(6))
    return np.sqrt(0.5 * ((xx - yy) ** 2 + (yy - zz) ** 2 + (zz - xx) ** 2) + 3 * (xy ** 2 + yz ** 2 + zx ** 2))
