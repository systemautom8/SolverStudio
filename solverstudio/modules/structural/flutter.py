"""Flutter: flow-driven vibration of an elastic flap - transient fluid-structure interaction in 2-D (close-out B14).

A 2-D channel with a fixed cylinder and an elastic flap attached behind it (the Turek & Hron benchmark geometry,
every dimension editable). Incompressible Newtonian fluid, St. Venant-Kirchhoff structure (plane strain), parabolic
inflow with the benchmark's smooth start, traction-free outflow, no-slip walls. Two independent solvers
(docs/research_flutter.md section 5):

* FEniCSx (flutter_fenicsx.py, the Windows solver pack's DOLFINx 0.11): ONE monolithic ALE system for velocity,
  displacement and pressure (Taylor-Hood P2/P1 fluid, P2 displacement), Newton with the exact Jacobian, the
  time-shifted Crank-Nicolson scheme (theta = 1/2 + dt), harmonic mesh motion stiffened by 1/J;
* Elmer (flutter_elmer.py, ElmerSolver 26.1 native): FlowSolve (ALE) + ElasticSolve (finite elasticity) + MeshSolve,
  partitioned, iterated inside each time step by Elmer's own coupled-system loop with relaxation.

Outputs (the benchmark's, docs/research_flutter.md section 2): the displacement of point A (the middle of the flap's
free end) and the drag and lift on cylinder + flap; for an oscillating flap their mean, amplitude and frequency over
the last full period. A study is VERIFIED when the two solvers agree on every scored output, or one matches the
published value of a Turek-Hron case on every scored output (section 4 of the research file has the tolerances,
fixed before the first run).

Units: SI (m, kg, s, Pa); forces per unit depth (N/m).
"""
from __future__ import annotations

import json
import math
import os

import numpy as np

# ------------------------------------------------------------------------------------------------ the cases
GEOMETRY = dict(L=2.5, H=0.41, cx=0.2, cy=0.2, r=0.05, flap_l=0.35, flap_h=0.02)
FLUID = dict(rho_f=1000.0, nu_f=1.0e-3)
# the benchmark's three FSI tests and the two partial tests (each half alone): research file sections 1 and 3
CASES = {
    "FSI1": dict(U=0.2, rho_s=1000.0, mu_s=0.5e6, nu_s=0.4, kind="steady"),
    "FSI2": dict(U=1.0, rho_s=10000.0, mu_s=0.5e6, nu_s=0.4, kind="transient", t_end=15.0, dt=0.01),
    "FSI3": dict(U=2.0, rho_s=1000.0, mu_s=2.0e6, nu_s=0.4, kind="transient", t_end=10.0, dt=0.002),
    "CFD1": dict(U=0.2, rho_s=1000.0, mu_s=0.5e6, nu_s=0.4, kind="steady", rigid=True),
    "CSM1": dict(U=0.0, rho_s=1000.0, mu_s=0.5e6, nu_s=0.4, kind="steady", structure_only=True, g=2.0),
    # the dynamic partial tests (each half alone over time): the flap swinging under gravity, the flow around the
    # rigid flap (Re 200); added 2026-12-14 to locate a partitioned-coupling error, tolerances fixed before their runs
    "CSM3": dict(U=0.0, rho_s=1000.0, mu_s=0.5e6, nu_s=0.4, kind="transient", structure_only=True, g=2.0,
                 t_end=10.0, dt=0.005),
    "CFD3": dict(U=2.0, rho_s=1000.0, mu_s=0.5e6, nu_s=0.4, kind="transient", rigid=True, t_end=8.0, dt=0.005),
}
RAMP = 2.0                      # s: the benchmark's smooth start (1 - cos(pi t / 2)) / 2 for t < 2

# published values (FeatFlow, TU Dortmund; research file section 3) and the tolerances (section 4) - FIXED 2026-12-14
# before any solver run; never widened. (key, label, unit, reference, relative tolerance)
SCORED = {
    "CSM1": [("ux", "x-displacement of A", "m", -7.18767e-3, 0.03),
             ("uy", "y-displacement of A", "m", -66.1023e-3, 0.03)],
    "CFD1": [("drag", "drag (cylinder + flap)", "N/m", 14.2929, 0.03),
             ("lift", "lift (cylinder + flap)", "N/m", 1.11905, 0.05)],
    "FSI1": [("ux", "x-displacement of A", "m", 2.270493e-05, 0.05),
             ("uy", "y-displacement of A", "m", 8.208773e-04, 0.03),
             ("drag", "drag (cylinder + flap)", "N/m", 14.29426, 0.03),
             ("lift", "lift (cylinder + flap)", "N/m", 0.7637460, 0.05)],
    "FSI2": [("uy_amp", "y-displacement of A: amplitude", "m", 8.16e-2, 0.05),
             ("uy_freq", "frequency (y-displacement of A)", "Hz", 1.93, 0.03),
             ("ux_mean", "x-displacement of A: mean", "m", -1.485e-2, 0.10),
             ("ux_amp", "x-displacement of A: amplitude", "m", 1.270e-2, 0.10),
             ("drag_mean", "drag: mean", "N/m", 215.06, 0.05),
             ("drag_amp", "drag: amplitude", "N/m", 77.65, 0.15),
             ("lift_amp", "lift: amplitude", "N/m", 237.8, 0.10)],
    "CSM3": [("uy_mean", "y-displacement of A: mean", "m", -63.607e-3, 0.03),
             ("uy_amp", "y-displacement of A: amplitude", "m", 65.160e-3, 0.03),
             ("ux_mean", "x-displacement of A: mean", "m", -14.305e-3, 0.05),
             ("ux_amp", "x-displacement of A: amplitude", "m", 14.305e-3, 0.05),
             ("uy_freq", "frequency (y-displacement of A)", "Hz", 1.0995, 0.02)],
    "CFD3": [("drag_mean", "drag: mean", "N/m", 439.45, 0.05),
             ("drag_amp", "drag: amplitude", "N/m", 5.6183, 0.30),
             ("lift_amp", "lift: amplitude", "N/m", 437.81, 0.10),
             ("lift_freq", "frequency (lift)", "Hz", 4.3956, 0.03)],
    "FSI3": [("uy_amp", "y-displacement of A: amplitude", "m", 3.499e-2, 0.05),
             ("uy_freq", "frequency (y-displacement of A)", "Hz", 5.46, 0.03),
             ("ux_mean", "x-displacement of A: mean", "m", -2.88e-3, 0.15),
             ("ux_amp", "x-displacement of A: amplitude", "m", 2.72e-3, 0.15),
             ("drag_mean", "drag: mean", "N/m", 460.5, 0.05),
             ("drag_amp", "drag: amplitude", "N/m", 27.74, 0.20),
             ("lift_amp", "lift: amplitude", "N/m", 153.91, 0.10)],
}
# shown, not scored (near zero, or a multiple of a scored frequency): (key, label, unit, published value)
INFO = {
    "FSI2": [("uy_mean", "y-displacement of A: mean", "m", 1.30e-3), ("lift_mean", "lift: mean", "N/m", 0.61),
             ("drag_freq", "frequency (drag)", "Hz", 3.86), ("lift_freq", "frequency (lift)", "Hz", 1.93)],
    "FSI3": [("uy_mean", "y-displacement of A: mean", "m", 1.47e-3), ("lift_mean", "lift: mean", "N/m", 2.50),
             ("drag_freq", "frequency (drag)", "Hz", 10.93), ("lift_freq", "frequency (lift)", "Hz", 5.46)],
}
SOURCE = ("S. Turek, J. Hron: FSI benchmark, FeatFlow pages of TU Dortmund (finest published level; "
          "docs/research_flutter.md)")
# tolerances for a study that is not a published case: the two solvers must agree within these (relative to the
# larger magnitude of the two). Steady outputs as FSI1, periodic ones as FSI2.
TOL_STEADY = {"ux": 0.05, "uy": 0.03, "drag": 0.03, "lift": 0.05}
TOL_PERIODIC = {k: tol for k, _l, _u, _r, tol in SCORED["FSI2"]}


def preset(name):
    """The full parameter set (SI) of a published case."""
    p = dict(GEOMETRY)
    p.update(FLUID)
    p.update(dict(kind="steady", t_end=0.0, dt=0.0, rigid=False, structure_only=False, g=0.0, ramp=RAMP))
    p.update(CASES[name])
    p["case"] = name
    return p


def which_case(p, rtol=1e-9):
    """The published case these parameters are (None when any value differs from every case)."""
    for name in CASES:
        q = preset(name)
        keys = list(GEOMETRY) + list(FLUID) + ["U", "rho_s", "mu_s", "nu_s", "kind"]
        if bool(p.get("rigid")) != bool(q.get("rigid")) or bool(p.get("structure_only")) != bool(q.get("structure_only")):
            continue
        if all((p.get(k) == q[k]) if isinstance(q[k], str) else
               abs(float(p.get(k, math.nan)) - float(q[k])) <= rtol * max(abs(float(q[k])), 1e-30) for k in keys) and \
                abs(float(p.get("g", 0.0)) - float(q.get("g", 0.0))) <= 1e-12:
            if p.get("kind") == "steady" or abs(float(p.get("ramp", RAMP)) - RAMP) <= 1e-12:
                return name
    return None


def lame(p):
    """(lambda, mu) of the structure from the shear modulus and Poisson's ratio (research file section 1)."""
    mu, nu = float(p["mu_s"]), float(p["nu_s"])
    return 2.0 * mu * nu / (1.0 - 2.0 * nu), mu


def flap_x0(p):
    """x where the flap's top and bottom edges meet the cylinder."""
    return p["cx"] + math.sqrt(p["r"] ** 2 - (p["flap_h"] / 2.0) ** 2)


def point_a(p):
    return (p["cx"] + p["r"] + p["flap_l"], p["cy"])


def check(p):
    """Plain-language problems with a parameter set ([] = fine)."""
    out = []
    L, H, cx, cy, r, l, h = (float(p[k]) for k in ("L", "H", "cx", "cy", "r", "flap_l", "flap_h"))
    if h >= 2 * r * 0.9:
        out.append("The flap must be thinner than the cylinder (at most 0.9 x its diameter).")
    if not (r < cy < H - r) or cx - r <= 0.02 * L:
        out.append("The cylinder must lie inside the channel, clear of the walls and the inflow.")
    if min(cy - r, H - cy - r) < 0.1 * r:
        out.append("Leave a gap of at least 0.1 x the radius between the cylinder and the walls.")
    if cx + r + l >= 0.9 * L:
        out.append("The flap must end before 90 % of the channel length (room for the wake).")
    if min(cy - h / 2, H - cy - h / 2) < 2 * h:
        out.append("The flap is too close to a wall.")
    if p.get("kind") == "transient":
        if float(p.get("dt", 0)) <= 0 or float(p.get("t_end", 0)) <= float(p.get("dt", 0)):
            out.append("Give a time step and an end time longer than one step.")
        elif float(p["t_end"]) / float(p["dt"]) > 200000:
            out.append("More than 200,000 time steps - use a larger time step or a shorter run.")
    for k in ("rho_f", "nu_f", "rho_s", "mu_s"):
        if float(p.get(k, 1.0)) <= 0:
            out.append(f"{k} must be positive.")
    if not (0.0 <= float(p.get("nu_s", 0.3)) < 0.49):
        out.append("Poisson's ratio must be between 0 and 0.49 (a compressible solid).")
    return out


def reynolds(p):
    return float(p["U"]) * 2 * float(p["r"]) / float(p["nu_f"])


# ------------------------------------------------------------------------------------------------ the mesh
# level -> (elements across the flap thickness, elements around the cylinder, elements across the channel height)
LEVELS = {1: (2, 48, 8), 2: (3, 72, 12), 3: (4, 96, 16), 4: (6, 144, 24)}


def make_mesh(p, level, path):
    """Second-order triangle mesh (Gmsh) of fluid + flap; returns the dict saved to `path` (.npz):
    X (n, 2) nodes; tri (m, 6) Gmsh order (corners, then edges 0-1, 1-2, 2-0); tri_tag 1 fluid / 2 solid;
    edges (k, 3) boundary and interface edges (ends, middle) with edge_tag: 1 inlet, 2 outlet, 3 walls, 4 cylinder
    (wetted), 5 interface (flap / fluid), 6 flap root (on the cylinder); A node index of point A; corner node indices
    where the flap meets the cylinder."""
    import gmsh
    L, H, cx, cy, r, l, h = (float(p[k]) for k in ("L", "H", "cx", "cy", "r", "flap_l", "flap_h"))
    n_th, n_circ, n_H = LEVELS[int(level)]
    h_min = min(h / n_th, 2 * math.pi * r / n_circ)
    h_cyl = 2 * math.pi * r / n_circ
    h_far = H / n_H
    xa, ya = point_a(p)
    own = not gmsh.isInitialized()
    if own:
        gmsh.initialize(interruptible=False)
    try:
        gmsh.option.setNumber("General.Terminal", 0)
        gmsh.model.add("flutter")
        occ = gmsh.model.occ
        ch = occ.addRectangle(0, 0, 0, L, H)
        cyl = occ.addDisk(cx, cy, 0, r, r)
        flap = occ.addRectangle(cx, cy - h / 2, 0, xa - cx, h)
        pa = occ.addPoint(xa, ya, 0)
        occ.fragment([(2, ch)], [(2, cyl), (2, flap), (0, pa)])
        occ.synchronize()
        # drop what lies inside the cylinder
        for dim, tag in gmsh.model.getEntities(2):
            c = occ.getCenterOfMass(dim, tag)
            if math.hypot(c[0] - cx, c[1] - cy) < r * 0.999:
                occ.remove([(dim, tag)], recursive=True)
        occ.synchronize()
        surf = gmsh.model.getEntities(2)
        if len(surf) != 2:
            raise RuntimeError(f"meshing: expected a fluid and a flap surface, got {len(surf)}")
        areas = {t: occ.getMass(2, t) for _d, t in surf}
        solid = min(areas, key=areas.get)
        fluid = max(areas, key=areas.get)
        gmsh.model.addPhysicalGroup(2, [fluid], 1)
        gmsh.model.addPhysicalGroup(2, [solid], 2)
        groups = {k: [] for k in range(1, 7)}
        solid_curves = {abs(c[1]) for c in gmsh.model.getBoundary([(2, solid)], oriented=False)}
        fluid_curves = {abs(c[1]) for c in gmsh.model.getBoundary([(2, fluid)], oriented=False)}
        eps = 1e-7 * L
        for _d, c in gmsh.model.getEntities(1):
            bb = gmsh.model.getBoundingBox(1, c)
            x0, y0, x1, y1 = bb[0], bb[1], bb[3], bb[4]
            if c in solid_curves and c in fluid_curves:
                groups[5].append(c)
            elif c in solid_curves:
                groups[6].append(c)                              # the flap's root on the cylinder
            elif x1 < eps:
                groups[1].append(c)
            elif x0 > L - eps:
                groups[2].append(c)
            elif y1 < eps or y0 > H - eps:
                groups[3].append(c)
            else:
                groups[4].append(c)
        for k, cs in groups.items():
            if not cs:
                raise RuntimeError(f"meshing: boundary group {k} is empty")
            gmsh.model.addPhysicalGroup(1, cs, k)
        pts = [t for _d, t in gmsh.model.getEntities(0)
               if np.allclose(gmsh.model.getValue(0, t, []), (xa, ya, 0), atol=1e-9 * L)]
        if not pts:
            raise RuntimeError("meshing: point A is not a vertex of the geometry")
        gmsh.model.addPhysicalGroup(0, pts[:1], 7)
        # sizes: fine on the flap and the cylinder, growing to h_far
        f1 = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(f1, "CurvesList", groups[5] + groups[6])
        gmsh.model.mesh.field.setNumber(f1, "Sampling", 400)
        t1 = gmsh.model.mesh.field.add("Threshold")
        gmsh.model.mesh.field.setNumber(t1, "InField", f1)
        gmsh.model.mesh.field.setNumber(t1, "SizeMin", h_min)
        gmsh.model.mesh.field.setNumber(t1, "SizeMax", h_far)
        gmsh.model.mesh.field.setNumber(t1, "DistMin", 0.5 * h)
        gmsh.model.mesh.field.setNumber(t1, "DistMax", 0.5 * H)
        f2 = gmsh.model.mesh.field.add("Distance")
        gmsh.model.mesh.field.setNumbers(f2, "CurvesList", groups[4])
        gmsh.model.mesh.field.setNumber(f2, "Sampling", 400)
        t2 = gmsh.model.mesh.field.add("Threshold")
        gmsh.model.mesh.field.setNumber(t2, "InField", f2)
        gmsh.model.mesh.field.setNumber(t2, "SizeMin", h_cyl)
        gmsh.model.mesh.field.setNumber(t2, "SizeMax", h_far)
        gmsh.model.mesh.field.setNumber(t2, "DistMin", 0.2 * r)
        gmsh.model.mesh.field.setNumber(t2, "DistMax", 0.5 * H)
        mn = gmsh.model.mesh.field.add("Min")
        gmsh.model.mesh.field.setNumbers(mn, "FieldsList", [t1, t2])
        gmsh.model.mesh.field.setAsBackgroundMesh(mn)
        for k in ("Mesh.MeshSizeExtendFromBoundary", "Mesh.MeshSizeFromPoints", "Mesh.MeshSizeFromCurvature"):
            gmsh.option.setNumber(k, 0)
        gmsh.option.setNumber("Mesh.Algorithm", 6)               # Frontal-Delaunay
        gmsh.option.setNumber("Mesh.ElementOrder", 2)
        gmsh.option.setNumber("Mesh.HighOrderOptimize", 0)
        gmsh.option.setNumber("Mesh.SecondOrderLinear", 0)       # mid-edge nodes on the true circle
        gmsh.model.mesh.generate(2)
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        idx = {int(t): i for i, t in enumerate(tags)}
        X = np.asarray(xyz, float).reshape(-1, 3)[:, :2]
        tri, tri_tag = [], []
        for ptag in (1, 2):
            for ent in gmsh.model.getEntitiesForPhysicalGroup(2, ptag):
                et, _e, en = gmsh.model.mesh.getElements(2, ent)
                for t_, nodes in zip(et, en):
                    if t_ != 9:
                        raise RuntimeError("meshing: expected 6-node triangles")
                    nn = np.asarray([idx[int(n)] for n in nodes]).reshape(-1, 6)
                    tri.append(nn)
                    tri_tag.append(np.full(len(nn), ptag))
        edges, edge_tag = [], []
        for ptag in range(1, 7):
            for ent in gmsh.model.getEntitiesForPhysicalGroup(1, ptag):
                et, _e, en = gmsh.model.mesh.getElements(1, ent)
                for t_, nodes in zip(et, en):
                    nn = np.asarray([idx[int(n)] for n in nodes]).reshape(-1, 3)
                    edges.append(nn)
                    edge_tag.append(np.full(len(nn), ptag))
        an = gmsh.model.mesh.getNodesForPhysicalGroup(0, 7)[0]
        A = idx[int(an[0])]
    finally:
        gmsh.model.remove()
        if own:
            gmsh.finalize()
    tri = np.concatenate(tri)
    tri_tag = np.concatenate(tri_tag)
    edges = np.concatenate(edges)
    edge_tag = np.concatenate(edge_tag)
    # keep only used nodes, numbered 0..n-1
    used = np.unique(np.concatenate([tri.ravel(), edges.ravel(), [A]]))
    new = -np.ones(len(X), np.int64)
    new[used] = np.arange(len(used))
    X, tri, edges, A = X[used], new[tri], new[edges], int(new[A])
    # nodes where the flap meets the cylinder: ends of the root edges that are also on an interface edge
    root = set(edges[edge_tag == 6][:, :2].ravel().tolist())
    itf = set(edges[edge_tag == 5][:, :2].ravel().tolist())
    corners = np.array(sorted(root & itf), np.int64)
    out = dict(X=X, tri=tri.astype(np.int64), tri_tag=tri_tag.astype(np.int32), edges=edges.astype(np.int64),
               edge_tag=edge_tag.astype(np.int32), A=np.int64(A), corners=corners, level=np.int64(level),
               h_min=h_min, h_far=h_far)
    if path:
        np.savez(path, **out)
    return out


def make_mesh_child(p, level, path, timeout=1800):
    """make_mesh in a child Python (through core.runctl: Stop ends it): Gmsh keeps global state, and two studies may
    mesh at the same time (Run All, two at a time) - the program's own mesher does the same (core/mesher.py)."""
    import subprocess
    import sys
    from ...core import runctl
    job = os.path.splitext(path)[0] + "_mesh_job.json"
    save_json(job, dict(params={k: v for k, v in p.items() if isinstance(v, (int, float, str, bool))}, level=int(level),
                        path=os.path.abspath(path)))
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    exe = sys.executable
    if os.path.basename(exe).lower() == "pythonw.exe" and os.path.isfile(os.path.join(os.path.dirname(exe), "python.exe")):
        exe = os.path.join(os.path.dirname(exe), "python.exe")
    r = runctl.run([exe, "-m", "solverstudio.modules.structural.flutter", "mesh", job], cwd=root,
                   capture_output=True, text=True, timeout=timeout)
    if r.returncode != 0 or not os.path.isfile(path):
        raise RuntimeError("meshing failed: " + ((r.stderr or "") + (r.stdout or "")).strip()[-600:])
    return dict(np.load(path))


def mesh_stats(m):
    """(triangles, nodes, fluid triangles, flap triangles) of a mesh dict."""
    tt = np.asarray(m["tri_tag"])
    return len(tt), len(m["X"]), int((tt == 1).sum()), int((tt == 2).sum())


# ------------------------------------------------------------------------------------------------ evaluation
def crossings(t, y, level, band):
    """Times where y rises through `level` (linear interpolation), with hysteresis: after a crossing the signal must
    fall below level - band before the next one counts (a time-step-scale ripple on a force does not count twice)."""
    out, armed = [], False
    for i in range(1, len(y)):
        if y[i - 1] < level - band:
            armed = True
        if armed and y[i - 1] < level <= y[i]:
            a = (level - y[i - 1]) / (y[i] - y[i - 1]) if y[i] != y[i - 1] else 0.0
            out.append(t[i - 1] + a * (t[i] - t[i - 1]))
            armed = False
    return np.asarray(out)


SETTLED = 0.05             # the amplitudes of the last two periods may differ by this much in a periodic state


def periodic(t, y, n_avg=3, tail=0.4):
    """Mean, amplitude and frequency of a periodic signal as the benchmark defines them (research file section 2):
    max / min over the LAST full period; frequency 1 / T with T the mean of the last n_avg periods. The level for the
    period crossings is the mid-range of the last `tail` part of the record. Returns dict(mean, amp, freq, t0, t1,
    periods) or None when fewer than two full periods are in the record."""
    t, y = np.asarray(t, float), np.asarray(y, float)
    if len(t) < 8:
        return None
    sel = t >= t[-1] - tail * (t[-1] - t[0])
    lo, hi = float(y[sel].min()), float(y[sel].max())
    if hi - lo <= 1e-14 * max(abs(hi), abs(lo), 1e-300):
        return None
    tc = crossings(t[sel], y[sel], 0.5 * (hi + lo), 0.2 * (hi - lo))
    if len(tc) < 3:
        return None
    T = np.diff(tc)[-n_avg:]
    t0, t1 = tc[-2], tc[-1]
    w = (t >= t0) & (t <= t1)
    mx, mn = float(y[w].max()), float(y[w].min())
    before = (t >= tc[-3]) & (t <= t0)
    amp0 = 0.5 * float(y[before].max() - y[before].min())
    if abs(0.5 * (mx - mn) - amp0) > SETTLED * max(0.5 * (mx - mn), amp0):
        return None                          # still growing (or dying out): no periodic state yet
    return dict(mean=0.5 * (mx + mn), amp=0.5 * (mx - mn), freq=1.0 / float(T.mean()), t0=float(t0), t1=float(t1),
                periods=len(tc) - 1, spread=float(T.std() / T.mean()) if len(T) > 1 else 0.0)


def evaluate(res, p):
    """The outputs of one solver's run: steady -> ux, uy, drag, lift (last values); transient -> mean / amp / freq of
    each signal over the last period (keys ux_mean, ux_amp, ux_freq, ...) when the record holds a periodic state,
    plus the end values and extremes (always)."""
    out = {}
    t = np.asarray(res.get("t", []), float)
    sig = {k: np.asarray(res.get(k, []), float) for k in ("ux", "uy", "drag", "lift")}
    if p.get("kind") == "steady" or len(t) <= 1:
        for k, v in sig.items():
            if len(v):
                out[k] = float(v[-1])
        return out
    for k, v in sig.items():
        if not len(v):
            continue
        out[k + "_end"] = float(v[-1])
        out[k + "_max"] = float(v.max())
        out[k + "_min"] = float(v.min())
        pr = periodic(t, v)
        if pr is not None:
            out[k + "_mean"], out[k + "_amp"], out[k + "_freq"] = pr["mean"], pr["amp"], pr["freq"]
            out[k + "_window"] = (pr["t0"], pr["t1"])
    return out


def scored(p):
    """[(key, label, unit, reference or None, tolerance)] of a parameter set: the published case's rows, else the
    agreement tolerances of a steady / periodic study."""
    case = which_case(p)
    if case in SCORED:
        return [(k, lab, u, ref, tol) for k, lab, u, ref, tol in SCORED[case]], case
    if p.get("kind") == "steady":
        return [(k, lab, u, None, TOL_STEADY[k]) for k, lab, u, _r, _t in SCORED["FSI1"]], None
    return [(k, lab, u, None, TOL_PERIODIC[k]) for k, lab, u, _r, _t in SCORED["FSI2"]], None


END_ROWS = [("ux_end", "x-displacement of A at the end", "m"), ("uy_end", "y-displacement of A at the end", "m"),
            ("drag_end", "drag at the end", "N/m"), ("lift_end", "lift at the end", "N/m")]
TOL_END = 0.05            # short runs: the end values agree within 5 % of the run's scale (below)


def compare_end(ok, p):
    """A run over time too short for a periodic state: the solvers' states compared at the end time. Each spread is
    taken relative to the scale of its kind over the run - the largest force (drag or lift) for the forces, the
    largest displacement of A (at least 1 % of the flap's thickness) for the displacements - so a lateral force or
    displacement still near zero at the start of a run is not judged on its own tiny value."""
    def biggest(keys):
        return max([max(abs(r["out"].get(k + "_max", 0.0)), abs(r["out"].get(k + "_min", 0.0))) for r in ok
                    for k in keys] or [0.0])
    f_scale = biggest(("drag", "lift"))
    u_scale = max(biggest(("ux", "uy")), 0.01 * float(p.get("flap_h", 0.0)))
    rows, agree = [], True
    for key, lab, unit in END_ROWS:
        vals = [r["out"].get(key) for r in ok]
        have = [v for v in vals if v is not None]
        sp = None
        if len(have) >= 2:
            scale = f_scale if key.startswith(("drag", "lift")) else u_scale
            sp = (max(have) - min(have)) / max(scale, 1e-300)
            agree &= sp <= TOL_END
        else:
            agree = False
        rows.append((f"{lab} [{unit}]", vals, sp, TOL_END, None))
    return rows, agree


def compare(results, p):
    """Verdict over the solvers that ran. results: [dict(name, out (evaluate()), error?)].
    Returns dict(status, rows [(label, [values], spread / tol, tol, reference)], headline, notes, case)."""
    rows_def, case = scored(p)
    ok = [r for r in results if "error" not in r]
    rows, notes = [], []
    if p.get("kind") == "transient" and ok and any(r["out"].get(k) is None for r in ok for k, *_x in rows_def):
        # no periodic state in (some) records: compare the histories' end values instead
        rows, agree = compare_end(ok, p)
        notes.append("No settled periodic vibration in the record (too short, or the flap comes to rest): the "
                     "solvers are compared at the end time; run longer for the amplitude and frequency.")
        if len(ok) >= 2:
            status = "verified" if agree else "disagree"
            headline = ("VERIFIED: FEniCSx and Elmer agree on the state at the end time (no periodic state to score "
                        "yet)." if agree else None)
        else:
            status, headline = "single", None
        return dict(status=status, rows=rows, headline=headline, notes=notes, case=case)
    # a lift or a sideways displacement next to zero (a flap on the channel's axis) is judged on the drag / 1 % of the
    # flap's thickness, not on its own round-off
    small = {"lift": max([abs(r["out"].get("drag", r["out"].get("drag_mean", 0.0)) or 0.0) for r in ok] or [0.0]),
             "uy": 0.01 * float(p.get("flap_h", 0.0)), "ux": 0.01 * float(p.get("flap_h", 0.0))}
    for r in ok:
        n_bad = int((r.get("info") or {}).get("steps_at_limit", 0) or 0)
        if n_bad:
            notes.append(f"{r['name']}: {n_bad} time step(s) reached the limit of coupled iterations before they had "
                         "converged - use a smaller time step before relying on this result.")
    agree_all, ref_all = True, {r["name"]: True for r in ok}
    missing = False
    for key, lab, unit, ref, tol in rows_def:
        vals = [r["out"].get(key) for r in ok]
        have = [v for v in vals if v is not None]
        spread = None
        if len(have) >= 2:
            scale = abs(ref) if ref is not None else max([abs(v) for v in have] + [small.get(key.split("_")[0], 0.0)
                                                                                   if not key.endswith("freq") else 0.0])
            spread = (max(have) - min(have)) / max(scale, 1e-300)
            if spread > tol:
                agree_all = False
        else:
            agree_all = False
            missing = missing or len(have) < len(ok)
        for r, v in zip(ok, vals):
            if ref is None or v is None or abs(v - ref) > tol * abs(ref):
                ref_all[r["name"]] = False
        rows.append((f"{lab} [{unit}]", vals, spread, tol, ref))
    if case in INFO:
        for key, lab, unit, ref in INFO[case]:
            rows.append((f"{lab} [{unit}] (not scored)", [r["out"].get(key) for r in ok], None, 0.0, ref))
    if not ok:
        return dict(status="error", rows=rows, headline="The run failed on every solver.", notes=notes, case=case)
    matched = [n for n, good in ref_all.items() if good and case is not None]
    if len(ok) >= 2 and agree_all:
        status = "verified"
        headline = "VERIFIED: FEniCSx and Elmer agree on every scored output" + (
            f"; {', '.join(matched)} also match{'es' if len(matched) == 1 else ''} the published {case} values."
            if matched else ".")
    elif matched and len(matched) == len(ok):
        # one solver alone, or both (on opposite sides of the published value)
        status = "verified"
        headline = (f"VERIFIED: {' and '.join(matched)} match{'es' if len(matched) == 1 else ''} the published "
                    f"Turek-Hron {case} value of every scored output" +
                    ("" if len(ok) >= 2 else " (the other solver did not run)") + ".")
    elif matched:
        # (until 2026-12-21 this was shown as VERIFIED, with the disagreement in a note only)
        status = "disagree"
        others = [r["name"] for r in ok if r["name"] not in matched]
        headline = None
        notes.append(f"{matched[0]} matches the published Turek-Hron {case} value of every scored output; "
                     f"{' and '.join(others)} does not. Use {matched[0]}'s results only.")
    elif len(ok) >= 2:
        status = "disagree"
        headline = None
        if missing:
            notes.append("A solver's record holds no periodic state for some outputs (run longer).")
    else:
        status = "single"
        headline = None
    return dict(status=status, rows=rows, headline=headline, notes=notes, case=case)


# ------------------------------------------------------------------------------------------------ inflow
def inflow_factor(t, ramp=RAMP):
    """The benchmark's smooth start: (1 - cos(pi t / ramp)) / 2 for t < ramp (ramp = 2 s: cos(pi t / 2))."""
    if ramp <= 0 or t >= ramp:
        return 1.0
    return 0.5 * (1.0 - math.cos(math.pi * t / ramp))


def save_json(path, obj):
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(obj, fh)


def ensure_dir(d):
    os.makedirs(d, exist_ok=True)
    return d


# ------------------------------------------------------------------------------------------------ running
SOLVERS = {
    "fenicsx": ("FEniCSx", "FEniCSx (DOLFINx): one monolithic ALE system - Taylor-Hood fluid, St. Venant-Kirchhoff "
                           "structure, harmonic mesh motion; Newton, time-shifted Crank-Nicolson"),
    "elmer": ("Elmer", "Elmer (CSC): FlowSolve + ElasticSolve + MeshSolve, partitioned, iterated by Elmer's coupled "
                       "loop inside every time step"),
}


def mode_of(p):
    return "csm" if p.get("structure_only") else ("cfd" if p.get("rigid") else "fsi")


def stream(args, cwd, env, log=None, prefix="PROGRESS"):
    """Run a solver process of the study (through core.runctl: Stop ends its tree, its output is a sign of life),
    passing its progress lines to log; returns (returncode, every output line)."""
    import subprocess
    from ...core import runctl
    p = runctl.popen(args, cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                     stdin=subprocess.DEVNULL)
    lines = []
    try:
        for raw in iter(p.stdout.readline, b""):
            line = raw.decode("utf-8", "replace").rstrip()
            lines.append(line)
            runctl.touch()
            runctl.checkpoint()
            if log is not None and prefix and line.startswith(prefix):
                log(line[len(prefix):].strip())
        p.wait()
    except BaseException:
        if p.poll() is None:
            runctl._kill_tree(p, runctl.current())
        raise
    finally:
        try:
            p.stdout.close()
        except OSError:
            pass
    runctl.checkpoint()
    return p.returncode, lines


def fenicsx_available():
    from ...core import native
    return native.has("fenicsx") and native.has("gcc") and native.python() is not None


def run_fenicsx(p, mesh_path, workdir, log=None, frames=60, theta=None, f_guess=None, restart=False,
                checkpoint_every=100, **job_opts):
    """FEniCSx (flutter_fenicsx.py with the solver pack's Python). Returns the raw result dict (t, ux, uy, drag, lift,
    info, frames). restart: go on from the run folder's last checkpoint (written every checkpoint_every steps)."""
    from ...core import native
    if not fenicsx_available():
        raise RuntimeError("FEniCSx is not installed (Windows solver pack: Help > Install the Windows solver pack)")
    ensure_dir(workdir)
    job = dict(params={k: v for k, v in p.items() if isinstance(v, (int, float, str, bool))}, mesh=os.path.abspath(mesh_path),
               out=os.path.join(os.path.abspath(workdir), "fenicsx_out.json"), mode=mode_of(p), frames=int(frames),
               restart=bool(restart), checkpoint_every=int(checkpoint_every))
    job.update(job_opts)                      # solver options (e.g. ext / ext_chi: the mesh motion)
    if theta is not None:
        job["theta"] = float(theta)
    if f_guess:
        job["f_guess"] = float(f_guess)
    jp = os.path.join(workdir, "fenicsx_job.json")
    save_json(jp, job)
    script = os.path.join(os.path.dirname(os.path.abspath(__file__)), "flutter_fenicsx.py")
    if os.path.exists(job["out"]):
        os.remove(job["out"])
    rc, lines = stream([native.python(), "-E", "-s", "-u", script, jp], workdir,
                       native.env({"OMP_NUM_THREADS": "4"}), log=log)
    with open(os.path.join(workdir, "fenicsx.log"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines))
    if rc != 0 or not os.path.exists(job["out"]):
        raise RuntimeError("FEniCSx failed: " + " | ".join(lines[-8:])[-900:])
    with open(job["out"], encoding="utf-8") as fh:
        res = json.load(fh)
    i = res["info"]
    i["summary"] = (f"{i['cells']} triangles, {i['unknowns']} unknowns, {i['steps']} records, {i['newton']} Newton "
                    f"iterations, {i['factorizations']} factorisations, {i['wall_s']:.0f} s")
    return res


def run_elmer(p, mesh_path, workdir, log=None, frames=60, **kw):
    from . import flutter_elmer
    return flutter_elmer.run(p, mesh_path, workdir, log=log, frames=frames, **kw)


def solve(p, workdir, solvers=("fenicsx", "elmer"), level=2, log=None, frames=60):
    """Mesh once, run every solver asked for, evaluate, compare. Returns dict(status, headline, rows, notes, results
    [dict(name, key, out, raw, info | error)], mesh (path), case)."""
    say = log or (lambda s: None)
    ensure_dir(workdir)
    issues = check(p)
    if issues:
        raise ValueError(" ".join(issues))
    mesh_path = os.path.join(workdir, f"mesh_L{level}.npz")
    m = make_mesh_child(p, level, mesh_path)
    nt, nn, nf, ns = mesh_stats(m)
    say(f"mesh level {level}: {nt} triangles ({nf} fluid, {ns} flap), {nn} nodes")
    f_guess = None
    case = which_case(p)
    if case in ("FSI2", "FSI3"):
        f_guess = {"FSI2": 1.93, "FSI3": 5.46}[case]
    results = []
    for key in solvers:
        name = SOLVERS[key][0]
        say(f"{name} ...")
        try:
            if key == "fenicsx":
                raw = run_fenicsx(p, mesh_path, os.path.join(workdir, "fenicsx"),
                                  log=lambda s, n=name: say(f"{n}: {s}"), frames=frames, f_guess=f_guess)
            else:
                raw = run_elmer(p, mesh_path, os.path.join(workdir, "elmer"), log=lambda s, n=name: say(f"{n}: {s}"),
                                frames=frames, f_guess=f_guess)
            results.append(dict(name=name, key=key, out=evaluate(raw, p), raw=raw, info=raw.get("info", {})))
        except Exception as e:  # noqa: BLE001 - one solver's failure is reported, the other's result stands
            from ...core import runctl
            if isinstance(e, runctl.Stopped):
                raise
            results.append(dict(name=name, key=key, error=str(e)))
    cmp_ = compare(results, p)
    cmp_.update(results=results, mesh=mesh_path, level=level)
    return cmp_


if __name__ == "__main__":                 # python -m solverstudio.modules.structural.flutter mesh job.json
    import sys as _sys
    if len(_sys.argv) == 3 and _sys.argv[1] == "mesh":
        with open(_sys.argv[2], encoding="utf-8") as _fh:
            _job = json.load(_fh)
        make_mesh(_job["params"], _job["level"], _job["path"])
