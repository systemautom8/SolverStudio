"""Sheet forming: air bending in a V-die (P4a) as a manufacturing process - punch, die, friction, springback.

Solved by CalculiX (implicit, contact elements, true punch / die profiles: forming/vbend_ccx.py) and OpenRadioss
(explicit, rigid cylindrical walls: forming/vbend_rad.py) on the same plane-strain half sheet (forming/vbend.py).
The sheet's hardening is the law sigma = a + b eps_p^n (both solvers take it exactly). Results: the punch force
over the stroke, the included bend angle under load and after release, the springback, the shape. The 3-D view
shows the whole sheet (both halves, the real width) rebuilt from each solver's mid-surface.

Valid while the sheet stays on the punch tip radius and the die shoulder radius (OpenRadioss has no flanks): a
stroke that bends the sheet to within 5 deg of the tools' angles (bottoming) is refused before the run (geometric
estimate) and a solver result that ends there fails with that message.
"""
from __future__ import annotations

import math
import os
import time

import numpy as np

DEFAULTS = {"t": 0.8, "L": 30.0, "W": 13.1, "Rp": 3.2, "Rd": 4.0, "stroke": 2.0, "mu": 0.1, "width": 35.0,
            "die_angle": 90.0, "punch_angle": 89.0, "jc": [153.0, 441.6, 0.416], "n_t": 6}
SOLVERS = ("CalculiX", "OpenRadioss")


def settings(c: dict) -> dict:
    s = dict(DEFAULTS)
    s.update({k: v for k, v in (c.get("airbend") or {}).items() if v is not None})
    return s


def params(study):
    from ..forming.vbend import VBend, jc_table
    from .process import settings as _ps
    s = settings(_ps(study))
    mat = study.material or {}
    a, b, n = (float(x) for x in s["jc"])
    return VBend(t=float(s["t"]), L=float(s["L"]), W=float(s["W"]), Rp=float(s["Rp"]), Rd=float(s["Rd"]),
                 stroke=float(s["stroke"]), E=float(mat.get("E", 210.0)) * 1000.0, nu=float(mat.get("nu", 0.3)),
                 flow=jc_table(a, b, n), jc=(a, b, n), mu=float(s["mu"]), n_t=int(s["n_t"]),
                 width=float(s["width"]), die_angle=float(s["die_angle"]), punch_angle=float(s["punch_angle"]),
                 rho=float(mat.get("density", 7850.0)) * 1e-12)


def issues(study) -> list:
    p = params(study)
    out = []
    if p.t <= 0 or p.stroke <= 0 or p.W <= 0 or p.Rp <= 0 or p.Rd <= 0:
        out.append("Air bending: thickness, die opening, radii and stroke must be positive")
    if p.W / 2 <= max(p.Rp, p.Rd) + p.t:
        out.append("Air bending: the die opening is too small for the punch and shoulder radii (half the opening "
                   "must be more than the larger radius plus the sheet thickness)")
    if p.L <= p.W / 2 + p.Rd + 4 * p.t:
        out.append("Air bending: the sheet must reach well past the die shoulder (sheet half length)")
    a, b, n = p.jc
    if a <= 0 or b < 0 or n <= 0:
        out.append("Air bending: the hardening law a + b eps_p^n needs a > 0, b >= 0, n > 0")
    if p.W > 0 and p.stroke > 0:
        est = 180.0 - 2.0 * math.degrees(math.atan(p.stroke / (p.W / 2.0)))   # legs from the punch to the shoulders
        lim = max(p.die_angle, p.punch_angle) + 5.0
        if est < lim:
            out.append(f"Air bending: a {p.stroke:g} mm stroke bends the sheet to about {est:.0f} deg, within 5 deg of "
                       f"the tools' angles (the sheet bottoms) - this model covers air bending only: use a shorter "
                       "stroke")
    return out


def leg_period(p) -> float:
    """First bending period (ms) of the sheet's leg beyond the die shoulder, as a clamped strip (1.875^2 rule)."""
    lg = max(p.L - p.W / 2.0, p.t)
    w = 1.875 ** 2 * (p.t / lg ** 2) * math.sqrt(p.E / (12.0 * p.rho))      # E MPa, rho t/mm^3, lengths mm -> 1/s
    return 2.0 * math.pi / w * 1000.0


def available() -> list:
    out = []
    try:
        from ...core import native, wsl
        if native.has("calculix") or wsl.has("ccx"):
            out.append("CalculiX")
    except Exception:  # noqa: BLE001
        pass
    try:
        from impactstudio.solver import find_install
        if find_install():
            out.append("OpenRadioss")
    except Exception:  # noqa: BLE001
        pass
    return out


def display_mesh(p, folder):
    """The whole sheet (both halves, real width) as hexahedra cut into tetrahedra, one column of elements per
    mid-surface node of the solvers' half sheet: rows (i, side z+-, y 0/width). Returns (MeshData, map)."""
    from ...core.mesher import MeshData
    from ..forming.vbend import sheet_mesh
    Ps, Hs, (nx, ny, nz), idx = sheet_mesh(p)
    xs = Ps[[idx(i, 0, 0) for i in range(nx)], 0]
    xfull = np.r_[-xs[:0:-1], xs]
    src = np.r_[np.arange(nx - 1, 0, -1), np.arange(nx)]           # mid-surface node of each display column
    mir = np.r_[np.ones(nx - 1, bool), np.zeros(nx, bool)]
    m = len(xfull)
    P = []
    for i in range(m):
        for zs in (-0.5, 0.5):
            for y in (0.0, p.width):
                P.append([xfull[i], y, p.t / 2 + zs * p.t])
    P = np.array(P)

    def k(i, iz, iy):
        return (i * 2 + iz) * 2 + iy
    T, tris, tf = [], [], []
    for i in range(m - 1):
        c = [k(i, 0, 0), k(i + 1, 0, 0), k(i + 1, 0, 1), k(i, 0, 1), k(i, 1, 0), k(i + 1, 1, 0), k(i + 1, 1, 1), k(i, 1, 1)]
        for tet in ((0, 1, 3, 4), (1, 2, 3, 6), (1, 4, 5, 6), (3, 4, 6, 7), (1, 3, 4, 6)):
            T.append([c[j] for j in tet])
        for face, tag in (((4, 5, 6), 1), ((4, 6, 7), 1), ((0, 2, 1), 2), ((0, 3, 2), 2), ((0, 1, 5), 3),
                          ((0, 5, 4), 3), ((3, 6, 2), 4), ((3, 7, 6), 4)):
            tris.append([c[j] for j in face])
            tf.append(tag)
    path = os.path.join(folder, "airbend_display.npz")
    os.makedirs(folder, exist_ok=True)
    np.savez(path, nodes=P, tets=np.array(T, int), tet_body=np.ones(len(T), int), tris=np.array(tris, int),
             tri_face=np.array(tf, int), face_body=np.array([[1, 1], [2, 1], [3, 1], [4, 1]], int),
             bodies=np.array([1]), body_names=np.array(["Sheet"]))
    return MeshData(path), {"src": src, "mir": mir, "nx": nx, "P0": P, "xfull": xfull}


def display_disp(p, dmap, shape, x0=None):
    """Displacement of every display node from a solver's deformed mid-surface (x >= 0 half, (n, 3); x0 = the
    original x of its points): the column's mid point moves with it and its thickness offset turns with the local
    tangent (mirrored for x < 0). The solver's points are interpolated at the display columns' original x - indexed
    one to one, OpenRadioss' finer sheet (more columns) was drawn a third as long (review 2026-12-24)."""
    S = np.asarray(shape, float)[:, [0, 2]]
    if x0 is not None:
        x0 = np.asarray(x0, float)
        o = np.argsort(x0)
        xs = dmap["xfull"][dmap["nx"] - 1:]
        S = np.c_[np.interp(xs, x0[o], S[o, 0]), np.interp(xs, x0[o], S[o, 1])]
    src, mir, P0 = dmap["src"], dmap["mir"], dmap["P0"]
    tang = np.gradient(S, axis=0)
    ang = np.arctan2(tang[:, 1], tang[:, 0])
    u = np.zeros_like(P0)
    for col in range(len(src)):
        j = src[col]
        cx, cz = S[j]
        a = ang[j]
        if mir[col]:
            cx, a = -cx, -a
        for r in range(4):
            q = 4 * col + r
            off = P0[q, 2] - p.t / 2                        # +-t/2 across the thickness
            nx_, nz_ = -math.sin(a) * off, math.cos(a) * off
            u[q] = [cx + nx_ - P0[q, 0], 0.0, cz + nz_ - P0[q, 2]]
    return u


def view_mesh(study, folder):
    return display_mesh(params(study), folder)[0]


def run(name, study, workdir, log=None):
    from ..structural.model import StructResult
    from ..forming import vbend_ccx, vbend_rad
    p = params(study)
    os.makedirs(workdir, exist_ok=True)
    t0 = time.time()
    if name == "CalculiX":
        r = vbend_ccx.run(p, workdir, n_inc=150)
    elif name == "OpenRadioss":
        # quasi-static: the stroke takes at least 7 bending periods of the leg (a 0.25 ms stroke was 28 % stiff and
        # did not spring back, bench_forming); 0.2 m/s when that is slower already (review 2026-12-24)
        r = vbend_rad.run(p, workdir, speed=min(0.2, p.stroke / (7.0 * leg_period(p))))
    else:
        raise RuntimeError(f"Air bending: no solver {name}")
    limit = max(p.die_angle, p.punch_angle) + 5.0
    if r["angle_loaded"] < limit:
        raise RuntimeError(f"The bend under load ({r['angle_loaded']:.1f} deg) is within 5 deg of the tools' angles: "
                           "the sheet is bottoming, outside what this air-bending model covers - use a shorter stroke")
    m, dmap = display_mesh(p, os.path.join(workdir, "display"))
    res = StructResult(solver=r["solver"], nodes=m.nodes)
    res.disp = display_disp(p, dmap, r["shape_released"], r.get("x0")) if "shape_released" in r else None
    res.mfg = {"process": "airbend", "stroke": [float(x) for x in r["stroke"]],
               "force": [float(x) for x in r["force"]], "angle_loaded": float(r["angle_loaded"]),
               "angle_released": float(r["angle_released"]), "springback": float(r["springback"]),
               "max_force": float(np.max(r["force"])), "bottoming": False}
    res.seconds = time.time() - t0
    return res


def key_outputs(m) -> dict:
    return {"bend angle under load (°)": m["angle_loaded"], "bend angle after release (°)": m["angle_released"],
            "springback (°)": m["springback"], "largest punch force (N)": m["max_force"]}


def verdict_scale(study, key, outs) -> float:
    """The springback is a small difference of two large angles: it is judged on the size of the bend (180 deg minus
    the angle under load), as the pure-bending springback is judged on its own scale."""
    if key == "springback (°)":
        return max([180.0 - o["bend angle under load (°)"] for o in outs if "bend angle under load (°)" in o] + [0.0])
    return 0.0
