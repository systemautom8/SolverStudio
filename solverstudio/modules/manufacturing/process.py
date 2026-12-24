"""Manufacturing study (close-out item C5): one study type, one process per sub-type, two independent solvers each.

Processes (study.mfg["process"]):
  casting   - solidification of a casting in a mould: the casting body (or bodies) poured at the pour temperature, the
              mould bodies at the mould temperature with their own material (sand, steel ...), perfect contact or an
              interface heat transfer coefficient h between casting and mould; latent heat from each material's melting
              data (enthalpy method). Outputs: solidification time of every point (map), the last point to freeze
              (shrinkage risk), the total solidification time, cooling curves at probe points.
  welding   - a moving heat source (Goldak double ellipsoid) along a path at a given speed and net power, transient heat
              with melting; outputs: peak temperature map, fusion zone (peak above the liquidus) width and depth,
              thermal cycles at probe points; residual stress / distortion stage: mech.py.
  am        - additive manufacturing (part scale): the part is built in layers along the build direction, each layer's
              elements join the model at their time at the deposition temperature on the build plate; thermal history
              and (mech.py) residual stress, distortion, the part cut from the plate.
  springback - sheet forming: a strip of a wide sheet bent in pure bending to a bend angle, then released; bending
              moment, bend angle after release, springback angle, R_i / R_f, residual stress (springback.py) - solved
              by FEniCSx (finite-strain J2 of the Nonlinear study) and CalculiX (*PLASTIC, NLGEOM), its own strip mesh.
The thermal stage of every other process is solved by scikit-fem (heat_skfem.py) and by FEniCSx (heat_fenicsx.py): two
independent implementations of the same equations (each assembles its own matrices from the mesh).
Units: mm, s, degC, W (as the Thermal study).
"""
from __future__ import annotations

import copy
import json
import os
import time

import numpy as np

SOLVERS = ("scikit-fem", "FEniCSx")
PROCESSES = {"casting": "Casting solidification (mould, pour temperature, interface heat transfer)",
             "welding": "Welding (moving heat source along a path; residual stress and distortion)",
             "am": "Additive manufacturing (layer-by-layer build on a plate; residual stress, distortion)",
             "springback": "Sheet forming springback (a strip bent in pure bending, then released)",
             "airbend": "Sheet forming: air bending in a V-die (punch, die, friction, springback)"}
DEFAULTS = {
    "process": "casting",
    # casting
    "cast_bodies": None,          # body tags of the casting (None = by name, else the first body)
    "t_pour": 700.0,              # degC
    "t_mould": 20.0,              # degC (initial temperature of the mould bodies)
    "ihtc": 0.0,                  # W/(m^2 K) between casting and mould; 0 = perfect contact
    "probes": [],                 # [[x, y, z] mm, ...] cooling curves
    # welding (Goldak double ellipsoid)
    "power": 2000.0,              # W, net (arc efficiency x U x I)
    "speed": 5.0,                 # mm/s
    "path": [],                   # [[x, y, z] mm, ...] polyline the source centre follows
    "depth_dir": [0.0, 0.0, -1.0],
    "a": 3.0, "b": 3.0, "cf": 3.0, "cr": 6.0, "ff": 0.6, "fr": 1.4,  # mm (half width, depth, front, rear), fractions
    "t_weld0": 0.0,               # s: the source starts moving
    # additive manufacturing
    "plate_bodies": None,         # body tags of the build plate (None = by name 'plate' / 'base' / 'substrate')
    "layer": 1.0,                 # mm, layer thickness
    "layer_time": 10.0,           # s, time per layer
    "build_dir": [0.0, 0.0, 1.0],
    "t_dep": 1400.0,              # degC, temperature of a freshly deposited layer
    # residual stress and distortion (welding, additive): thermo-elastic-plastic stage (mech.py)
    "mech": False,
    "mech_steps": 60,             # load steps = temperature frames handed from the thermal stage
}
from .springback import DEFAULTS as _SB_DEFAULTS  # noqa: E402 - sheet-forming springback: strip, bend, hardening
DEFAULTS.update(_SB_DEFAULTS)
# mould materials offered by the Process panel (sources: docs/research_manufacturing.md)
MOULDS = {
    "Silica sand mould": dict(name="Silica sand mould", density=1600.0, E=0.1, nu=0.3, yield_mpa=0, uts_mpa=0,
                              eps_u=0, k_wmk=0.6, alpha=0.0, cp=1000.0, category="Mould"),
}


def settings(st) -> dict:
    c = dict(DEFAULTS)
    c.update({k: v for k, v in (getattr(st, "mfg", None) or {}).items() if v is not None})
    return c


def is_springback(st) -> bool:
    return settings(st)["process"] == "springback"


def is_airbend(st) -> bool:
    return settings(st)["process"] == "airbend"


def solvers_for(st=None):
    """The solver pair of the study's process: FEniCSx + CalculiX for springback, scikit-fem + FEniCSx otherwise."""
    if st is not None and is_springback(st):
        from .springback import SOLVERS as _S
        return _S
    if st is not None and is_airbend(st):
        from .airbend import SOLVERS as _S
        return _S
    return SOLVERS


def available(st=None):
    if st is not None and is_springback(st):
        from . import springback
        return springback.available()
    if st is not None and is_airbend(st):
        from . import airbend
        return airbend.available()
    from ..structural.solvers import available as _av
    have = set(_av("thermal"))
    return [n for n in SOLVERS if n in have]


def _named(mesh, words):
    return [int(b) for b, nm in zip(mesh.bodies, mesh.body_names) if any(w in (nm or "").lower() for w in words)]


MOULD_WORDS = ("mould", "mold", "sand", "die", "chill", "core")
PLATE_WORDS = ("plate", "base", "substrate", "build")


def cast_bodies(st, mesh) -> list:
    """The casting bodies: chosen, else those whose name says so, else every body not named as a mould, else the
    first body."""
    c = settings(st)
    if c["cast_bodies"]:
        return [int(b) for b in c["cast_bodies"] if int(b) in mesh.bodies]
    named = _named(mesh, ("cast", "metal", "melt"))
    if named:
        return named
    rest = [int(b) for b in mesh.bodies if int(b) not in _named(mesh, MOULD_WORDS)]
    return rest[:1] if len(rest) != len(mesh.bodies) or len(mesh.bodies) == 1 else [int(mesh.bodies[0])]


def plate_bodies(st, mesh) -> list:
    c = settings(st)
    if c["plate_bodies"]:
        return [int(b) for b in c["plate_bodies"] if int(b) in mesh.bodies]
    return _named(mesh, PLATE_WORDS)


def effective(study, geometry):
    """(study, geometry to mesh): a casting with an interface heat transfer coefficient has its casting-mould
    interfaces split (two sides, q = h (T_a - T_b)); every other interface is bonded (one conformal mesh)."""
    from ...core.mesher import SPLIT_OFFSET
    c = settings(study)
    if c["process"] in ("springback", "airbend"):    # their own sheet meshes: nothing to change
        return copy.deepcopy(study), geometry
    geo = dict(geometry, fragment=True) if study.connections else geometry
    st = copy.deepcopy(study)
    st.tcr = []
    if c["process"] == "welding" and len(c["path"]) >= 2:
        geo = dict(geo, refine=list(geo.get("refine") or []) + weld_refinement(study))
    if c["process"] != "casting" or float(c["ihtc"]) <= 0 or not study.connections:
        return st, geo
    cast = set(int(b) for b in (c["cast_bodies"] or []))
    split, tcr = [], []
    for cn in study.connections:
        a, b = int(cn.get("a", -1)), int(cn.get("b", -1))
        if cast and ((a in cast) == (b in cast)):
            continue                     # casting-casting or mould-mould: bonded
        split.append(int(cn["face"]))
        tcr.append({"a": [int(cn["face"])], "b": [int(cn["face"]) + SPLIT_OFFSET], "h": float(c["ihtc"]) * 1e-6})
    st.tcr = tcr
    return st, dict(geo, fragment=True, split_faces=split)


def weld_refinement(st):
    """Mesh refinement balls along the weld path: quadratic elements of 0.7 of the source's smallest Gaussian width
    sigma = size / sqrt 6 (Goldak's exp(-3 x^2 / c^2)) inside two source lengths of the path. Mesh study 2026-12-14
    (tests/bench_manufacturing.py W4, a = b = cf = 2.5 mm): peak temperature 1706.5 / 1756.3 / 1756.3 degC and
    fusion depth 0.996 / 1.074 / 1.057 mm at 1.0 / 0.7 / 0.5 mm elements (= 1.0 / 0.7 / 0.5 sigma); the earlier
    half the source size (1.2 sigma) left the peak about 3 % and the depth about 6 % low."""
    c = settings(st)
    P = np.asarray(c["path"], float)
    sizes = [float(c[k]) for k in ("a", "b", "cf") if float(c[k]) > 0]
    h = 0.7 * min(sizes) / np.sqrt(6.0)
    R = 2.0 * max(float(c["a"]), float(c["b"]), float(c["cr"]), float(c["cf"]))
    out = []
    for p0, p1 in zip(P[:-1], P[1:]):
        n = max(int(np.ceil(np.linalg.norm(p1 - p0) / (0.5 * R))), 1)
        for t in np.linspace(0.0, 1.0, n + 1):
            out.append({"center": [float(v) for v in p0 + t * (p1 - p0)], "radius": R, "thickness": R,
                        "size": h})
    return out


def issues(st, mesh=None) -> list:
    """What stops the study from running (plain words)."""
    out = []
    c = settings(st)
    if c["process"] not in PROCESSES:
        return [f"Unknown manufacturing process '{c['process']}' (Process)."]
    if c["process"] == "springback":                 # no time, no thermal loads, no fixtures: the process sets them
        from . import springback
        return springback.issues(st)
    if c["process"] == "airbend":                    # the tools and the stroke are the process (airbend.py)
        from . import airbend
        return airbend.issues(st)
    if st.t_end <= 0 or int(st.n_steps) < 1:
        out.append("Set the process time and the number of time steps (Process).")
    if not any(l.kind in ("temperature", "convection") for l in st.loads) and c["process"] != "casting":
        out.append("Add a temperature or convection condition (Thermal Loads) so that the heat can leave the part.")
    if c["process"] == "casting":
        if mesh is not None:
            cb = cast_bodies(st, mesh)
            if not cb:
                out.append("Choose the casting body (Process).")
            from ..structural.model import body_material, phase_data
            stp = copy.deepcopy(st)
            stp.phase_change = True
            for b in cb:
                m = body_material(stp, b)
                if phase_data(stp, m) is None:
                    out.append(f"The casting material '{m.get('name', '?')}' has no melting data (solidus, liquidus, "
                               "latent heat): choose a metal from the library or give the material these values.")
            if len(mesh.bodies) > 1 and len(cb) == len(mesh.bodies):
                out.append("Every body is a casting: mark the mould body (Process).")
        if c["t_pour"] <= c["t_mould"]:
            out.append("The pour temperature must be above the mould temperature.")
    if c["process"] == "welding":
        if len(c["path"]) < 2:
            out.append("Give the weld path (at least two points, Process).")
        if c["power"] <= 0 or c["speed"] <= 0:
            out.append("The heat input and the travel speed must be positive.")
        if min(c["a"], c["cf"], c["cr"]) <= 0:
            out.append("The heat source sizes (width, front and rear length) must be positive.")
        if not out:
            need = weld_time(c)
            if st.t_end < need * (1 - 1e-9):
                out.append(f"The process time ({st.t_end:g} s) ends before the weld does: the source reaches the end of "
                           f"its path at {need:.4g} s (Process).")
            if mesh is not None and len(getattr(mesh, "tris", [])):
                # the source gives its full power to the part, wherever it is: off the surface it would heat the nearest
                # elements as if it touched them
                size = float(c["b"]) if float(c["b"]) > 0 else float(c["a"])
                dist = surface_distance(mesh, c["path"])
                if float(c["b"]) > 0 and dist.max() > 0.2 * size:
                    i = int(np.argmax(dist))
                    out.append(f"Weld path point {i + 1} is {dist[i]:.3g} mm from the part's surface: the path must lie on "
                               "the surface (Process).")
    if c["mech"] and c["process"] in ("welding", "am") and not any(
            f.kind in ("fixed", "fix_x", "fix_y", "fix_z") for f in st.fixtures):
        out.append("Residual stress needs fixtures that hold the part (Fixtures: Fixed, Fixed X / Y / Z).")
    if c["process"] == "am":
        if c["layer"] <= 0 or c["layer_time"] <= 0:
            out.append("The layer thickness and the time per layer must be positive.")
        if mesh is not None and not plate_bodies(st, mesh):
            out.append("Choose the build plate body (Process): the part is built on it.")
        elif mesh is not None and not out and len(getattr(mesh, "tris", [])):
            plate = plate_bodies(st, mesh)
            d = np.asarray(c["build_dir"], float)
            d = d / (np.linalg.norm(d) or 1.0)
            rest = [b for b in mesh.bodies if b not in plate]
            if rest:
                h = float((_surface(mesh, rest) @ d).max() - (_surface(mesh, plate) @ d).max())
                n_lay = max(int(np.ceil(h / float(c["layer"]) - 1e-6)), 1)
                last = (n_lay - 1) * float(c["layer_time"])
                if st.t_end <= last:
                    out.append(f"The process time ({st.t_end:g} s) ends before the part is built: the last of its {n_lay} "
                               f"layers is laid at {last:.4g} s (Process).")
                dt = st.t_end / max(int(st.n_steps), 1)
                if dt > float(c["layer_time"]) * (1 + 1e-9):
                    out.append(f"The time step ({dt:.3g} s) is longer than the time per layer ({c['layer_time']:g} s): several "
                               f"layers would be laid at once. Use at least {int(np.ceil(st.t_end / float(c['layer_time'])))} "
                               "time steps.")
    return out


# ---------------------------------------------------------------------------------------------------- the job
_SUB8 = ((0, 4, 6, 7), (1, 5, 4, 8), (2, 6, 5, 9), (3, 7, 8, 9),
         (4, 9, 5, 6), (4, 9, 6, 7), (4, 9, 7, 8), (4, 9, 8, 5))
_SUB4 = ((0, 3, 5), (1, 4, 3), (2, 5, 4), (3, 4, 5))
_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))


def linear_parts(mesh):
    """(T4, parent, t3, f3): the 10-node tets cut in 8 linear ones through their mid-side nodes (no new nodes), the
    boundary triangles cut in 4 (a linear mesh is returned as it is)."""
    tets = np.asarray(mesh.tets, np.int64)
    tris = np.asarray(mesh.tris, np.int64)[:, :3]
    tf = np.asarray(mesh.tri_face, np.int64)
    if tets.shape[1] != 10:
        return tets[:, :4].copy(), np.arange(len(tets)), tris, tf
    T4 = np.concatenate([tets[:, list(s)] for s in _SUB8])
    parent = np.tile(np.arange(len(tets)), len(_SUB8))
    N = int(tets.max()) + 1
    keys, mids = [], []
    for k, (a, b) in enumerate(_EDGES):
        lo, hi = np.minimum(tets[:, a], tets[:, b]), np.maximum(tets[:, a], tets[:, b])
        keys.append(lo * N + hi)
        mids.append(tets[:, 4 + k])
    keys, mids = np.concatenate(keys), np.concatenate(mids)
    order = np.argsort(keys)
    keys, mids = keys[order], mids[order]

    def mid(a, b):
        q = np.minimum(a, b) * N + np.maximum(a, b)
        i = np.searchsorted(keys, q)
        return mids[np.minimum(i, len(keys) - 1)]
    t6 = np.stack([tris[:, 0], tris[:, 1], tris[:, 2], mid(tris[:, 0], tris[:, 1]), mid(tris[:, 1], tris[:, 2]),
                   mid(tris[:, 2], tris[:, 0])], axis=1)
    t3 = np.concatenate([t6[:, list(s)] for s in _SUB4])
    f3 = np.tile(tf, len(_SUB4))
    return T4, parent, t3, f3


def body_nodes(mesh, bodies):
    tb = np.asarray(mesh.tet_body)
    sel = np.isin(tb, list(bodies))
    return np.unique(np.asarray(mesh.tets)[sel].ravel())


def nearest_nodes(mesh, pts, bodies=None):
    from scipy.spatial import cKDTree
    ids = body_nodes(mesh, bodies) if bodies else np.arange(len(mesh.nodes))
    if not len(pts) or not len(ids):
        return []
    _d, j = cKDTree(mesh.nodes[ids]).query(np.asarray(pts, float).reshape(-1, 3))
    return [int(x) for x in ids[np.atleast_1d(j)]]


def layer_times(st, mesh):
    """Activation time of every element (additive manufacturing): elements of the build plate are there from the start
    (-inf); a part element joins with the layer its centroid lies in, layer i (from the plate's top along the build
    direction, thickness `layer`) at time i x layer_time."""
    c = settings(st)
    tb = np.asarray(mesh.tet_body)
    plate = plate_bodies(st, mesh)
    d = np.asarray(c["build_dir"], float)
    d = d / np.linalg.norm(d)
    cen = mesh.nodes[np.asarray(mesh.tets)[:, :4]].mean(axis=1) @ d
    on_plate = np.isin(tb, plate)
    z0 = float((mesh.nodes[body_nodes(mesh, plate)] @ d).max()) if len(plate) else float(cen.min())
    lay = np.floor((cen - z0) / float(c["layer"])).astype(int)
    t = np.where(on_plate, -np.inf, np.maximum(lay, 0) * float(c["layer_time"]))
    return t, lay


def n_layers(st, mesh):
    t, lay = layer_times(st, mesh)
    part = np.isfinite(t)
    return int(lay[part].max()) + 1 if part.any() else 0


def interface_start(mesh, em, has, T4, parent, nodes, cb, t_pour, t_mould):
    """Start temperature of the nodes a casting shares with its mould (perfect contact, one conformal mesh). Both
    thermal solvers lump capacity and latent heat at the nodes (vertex rule), so a shared node carries a quarter of
    each metal AND each mould element around it. It is given the temperature at which its lumped enthalpy holds
    exactly what those pieces bring: the metal at the pour temperature, liquid (latent heat included), the mould at
    its own temperature. (The plain mean of the two temperatures used before started that node's share of the metal
    solid, its latent heat and superheat gone at t = 0: an energy loss of order (element size / casting modulus),
    -62 % on the coarse published plate C5, -20 % on a 1-D bar with 3 mm elements.)"""
    from ..structural.run_skfem import smooth_fraction
    nodes = np.asarray(nodes, np.int64)
    if not len(nodes):
        return np.zeros(0)
    X = mesh.nodes[T4]
    vol = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6.0
    N = len(mesh.nodes)
    metal = np.isin(np.asarray(mesh.tet_body)[parent], cb)
    rc = (em["dens"] * em["cp"])[parent] * vol / 4.0
    rl = np.where(has, em["dens"] * np.nan_to_num(em["L"]), 0.0)[parent] * vol / 4.0
    Cm, Cs, Lm, w, tsw, tlw = (np.zeros(N) for _ in range(6))
    for j in range(4):
        np.add.at(Cm, T4[metal, j], rc[metal])
        np.add.at(Cs, T4[~metal, j], rc[~metal])
        np.add.at(Lm, T4[:, j], rl)
        m_ = has[parent]
        np.add.at(w, T4[m_, j], vol[m_])
        np.add.at(tsw, T4[m_, j], (np.nan_to_num(em["Ts"])[parent] * vol)[m_])
        np.add.at(tlw, T4[m_, j], (np.nan_to_num(em["Tl"])[parent] * vol)[m_])
    Cm, Cs, Lm, w = Cm[nodes], Cs[nodes], Lm[nodes], w[nodes]
    on = w > 0
    ts = np.where(on, tsw[nodes] / np.where(on, w, 1.0), 0.0)
    rng = np.maximum(np.where(on, tlw[nodes] / np.where(on, w, 1.0), 1.0) - ts, 1e-9)
    target = Cm * t_pour + Lm * smooth_fraction(np.full(len(nodes), t_pour), ts, rng, on)[0] + Cs * t_mould

    def H(T):
        return (Cm + Cs) * T + Lm * smooth_fraction(T, ts, rng, on)[0]
    lo, hi = np.full(len(nodes), min(t_pour, t_mould)), np.full(len(nodes), max(t_pour, t_mould))
    for _ in range(80):                                   # H is increasing in T: bisection, exact to 1e-20 K
        mid = 0.5 * (lo + hi)
        up = H(mid) < target
        lo, hi = np.where(up, mid, lo), np.where(up, hi, mid)
    return 0.5 * (lo + hi)


def prepare_heat(st, mesh, workdir):
    """Write the thermal job (one for both solvers): mm, W, degC."""
    from ..structural.model import element_materials
    c = settings(st)
    os.makedirs(workdir, exist_ok=True)
    stp = copy.deepcopy(st)
    stp.phase_change = True
    em = element_materials(stp, mesh)
    has = np.isfinite(em["L"])
    if c["process"] == "casting":
        # the mould never melts in a casting study, whatever its material
        cb = cast_bodies(st, mesh)
        has &= np.isin(np.asarray(mesh.tet_body), cb)
    T4, parent, t3, f3 = linear_parts(mesh)
    N = len(mesh.nodes)
    T0 = np.full(N, float(st.t_init))
    n_fr = int(c["mech_steps"]) if (c["mech"] and c["process"] in ("welding", "am")) else 60
    job = {"t_end": float(st.t_end), "n_steps": int(st.n_steps), "n_frames": max(n_fr, 2),
           "loads": [{"kind": l.kind, "faces": [int(f) for f in l.faces], "value": float(l.value),
                      "value2": float(l.value2)} for l in st.loads if l.kind in ("temperature", "convection",
                                                                                  "heat_flux")],
           "tcr": [{"a": [int(f) for f in t["a"]], "b": [int(f) for f in t["b"]], "h": float(t["h"])}
                   for t in (st.tcr or [])]}
    t_on = np.full(len(mesh.tets), -np.inf)
    probes_xyz = [list(map(float, p)) for p in c["probes"]]
    if c["process"] == "casting":
        cb = cast_bodies(st, mesh)
        nc = body_nodes(mesh, cb)
        nm = body_nodes(mesh, [b for b in mesh.bodies if b not in cb])
        T0[nm] = float(c["t_mould"])
        T0[nc] = float(c["t_pour"])
        both = np.intersect1d(nc, nm)                       # bonded interface: shared by metal and mould at t = 0
        T0[both] = interface_start(mesh, em, has, T4, parent, both, cb, float(c["t_pour"]), float(c["t_mould"]))
        job["probes"] = nearest_nodes(mesh, probes_xyz)
    elif c["process"] == "welding":
        job["source"] = {"Q": float(c["power"]), "v": float(c["speed"]), "path": [list(map(float, p)) for p in c["path"]],
                         "depth_dir": list(map(float, c["depth_dir"])), "a": float(c["a"]), "b": float(c["b"]),
                         "cf": float(c["cf"]), "cr": float(c["cr"]), "ff": float(c["ff"]), "fr": float(c["fr"]),
                         "t0": float(c["t_weld0"])}
        job["probes"] = nearest_nodes(mesh, probes_xyz)
    elif c["process"] == "am":
        t_on, _lay = layer_times(st, mesh)
        job["act"] = {"T_dep": float(c["t_dep"])}
        job["probes"] = nearest_nodes(mesh, probes_xyz)
    npz = os.path.abspath(os.path.join(workdir, "mfg_heat.npz"))
    np.savez(npz, X=mesh.nodes, T4=T4, parent=parent, t3=t3, f3=f3, k=em["k"],
             rc=em["dens"] * em["cp"] * 1e-9, rl=np.where(has, em["dens"] * np.nan_to_num(em["L"]) * 1e-9, 0.0),
             Ts=np.where(has, np.nan_to_num(em["Ts"]), 0.0), Tl=np.where(has, np.nan_to_num(em["Tl"]), 1.0), has=has,
             T0=T0, t_on=t_on)
    job["npz"] = npz
    job["out"] = os.path.abspath(os.path.join(workdir, "mfg_heat_out.npz"))
    jp = os.path.join(workdir, "mfg_heat.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(job, fh)
    return jp


def run_heat(name, jp, workdir, log=None):
    """Run one thermal solver on a job file; returns the loaded result arrays (dict)."""
    import subprocess
    import sys
    from ...core import runctl
    jp, workdir = os.path.abspath(jp), os.path.abspath(workdir)
    job = json.load(open(jp, encoding="utf-8"))
    if os.path.exists(job["out"]):
        os.remove(job["out"])
    here = os.path.dirname(os.path.abspath(__file__))
    if name == "scikit-fem":
        root = os.path.dirname(os.path.dirname(os.path.dirname(here)))
        flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
        p = runctl.run([sys.executable, "-u", "-m", "solverstudio.modules.manufacturing.heat_skfem", jp],
                       capture_output=True, text=True, cwd=workdir, creationflags=flags,
                       env={**os.environ, "PYTHONPATH": root})
    elif name == "FEniCSx":
        from ...core import native
        p = native.run_python(os.path.join(here, "heat_fenicsx.py"), [os.path.abspath(jp)], cwd=workdir,
                              extra_env={"OMP_NUM_THREADS": "4"})
    else:
        raise ValueError(f"unknown manufacturing solver {name}")
    txt = (p.stdout or "") + (p.stderr or "")
    with open(os.path.join(workdir, f"heat_{name.replace(' ', '_')}.log"), "w", encoding="utf-8",
              errors="replace") as fh:
        fh.write(txt)
    if log:
        log(txt[-2000:])
    if p.returncode != 0 or not os.path.exists(job["out"]):
        tail = txt.strip().splitlines()[-15:]
        raise RuntimeError(f"{name} (manufacturing heat) failed:\n" + "\n".join(tail))
    z = np.load(job["out"], allow_pickle=False)
    return {k: z[k] for k in z.files}


def run(name, study, mesh, workdir, log=None):
    """One solver's manufacturing run -> StructResult (temperature frames, liquid fraction, r.mfg)."""
    from ..structural.model import StructResult
    t0 = time.time()
    c = settings(study)
    os.makedirs(workdir, exist_ok=True)
    if c["process"] == "springback":                 # its own strip mesh; results on the whole strip (display mesh)
        from . import springback
        return springback.run(name, study, workdir, log=log)
    if c["process"] == "airbend":                    # its own sheet and tools; results on the whole sheet
        from . import airbend
        return airbend.run(name, study, workdir, log=log)
    jp = prepare_heat(study, mesh, workdir)
    h = run_heat(name, jp, workdir, log)
    r = StructResult(solver=str(h["solver"]), nodes=mesh.nodes)
    r.temp = np.asarray(h["temp"], float)
    r.frames = np.asarray(h["frames"], float)
    r.times = [float(x) for x in h["times"]]
    if c["process"] in ("casting", "welding"):
        r.liquid = np.asarray(h["liquid"], float)
        r.liquid_frames = np.asarray(h["liquid_frames"], float)
    job = json.load(open(jp, encoding="utf-8"))
    r.mfg = {"process": c["process"], "t_solid": np.asarray(h["t_solid"], float), "Tpeak": np.asarray(h["Tpeak"], float),
             "was_liquid": np.asarray(h["was_liquid"], bool), "probe_t": np.asarray(h["probe_t"], float),
             "probe_T": np.asarray(h["probe_T"], float), "probe_nodes": list(job.get("probes", [])),
             "probe_xyz": [list(map(float, p)) for p in c["probes"]]}
    if c["process"] == "casting":
        r.mfg.update(casting_outputs(study, mesh, r.mfg))
    elif c["process"] == "welding":
        r.mfg.update(weld_outputs(study, mesh, r.mfg))
    r.notes = [str(x) for x in h.get("notes", [])]
    if c["mech"] and c["process"] in ("welding", "am"):
        # residual stress and distortion: scikit-fem's own J2 on scikit-fem's temperatures, CalculiX on FEniCSx's
        from . import mech
        ms = "scikit-fem" if name == "scikit-fem" else "CalculiX"
        if log:
            log(f"Residual stress ({ms}) on the {name} temperature history...")
        t_on = layer_times(study, mesh)[0] if c["process"] == "am" else np.full(len(mesh.tets), -np.inf)
        wd = os.path.join(workdir, "mech")
        mj = mech.prepare(study, mesh, r.frames, r.times, t_on, wd)
        mr = mech.run(ms, mj, wd, log)
        r.disp = np.asarray(mr["disp"], float)
        r.vm = np.asarray(mr["vm"], float)
        r.peeq = np.asarray(mr["peeq"], float)
        r.mfg["mech_solver"] = ms
        r.mfg["u_frames"] = np.asarray(mr["frames"], float)
        r.notes += [str(x) for x in mr.get("notes", [])]
        if ms == "CalculiX":
            r.solver = f"{r.solver} + CalculiX"
    r.seconds = time.time() - t0
    return r


# ---------------------------------------------------------------------------------------------------- outputs
def casting_outputs(st, mesh, m):
    """Total solidification time (the last casting node to pass the solidus), where that is (the last point to
    freeze: shrinkage risk), the fraction of the casting still liquid at the end."""
    cb = cast_bodies(st, mesh)
    nc = body_nodes(mesh, cb)
    ts = m["t_solid"][nc]
    done = np.isfinite(ts)
    out = {"cast_nodes": nc}
    liq_left = (~done) & m["was_liquid"][nc]
    out["still_liquid"] = float(liq_left.mean()) if len(nc) else 0.0
    if done.any() and not liq_left.any():
        i = int(np.argmax(np.where(done, ts, -np.inf)))
        out["t_total"] = float(ts[i])
        out["last_xyz"] = [float(v) for v in mesh.nodes[nc[i]]]
    return out


def weld_outputs(st, mesh, m):
    """Fusion zone: the nodes whose peak temperature reached the liquidus; its width (across the path) and depth
    (along the depth direction) measured from the path."""
    c = settings(st)
    Tp = m["Tpeak"]
    from ..structural.model import body_material, phase_data
    stp = copy.deepcopy(st)
    stp.phase_change = True
    pdat = [phase_data(stp, body_material(stp, int(b))) for b in mesh.bodies]
    tl = min([p[1] for p in pdat if p] or [np.inf])
    out = {"t_liquidus": float(tl), "Tmax": float(Tp.max())}
    fz = Tp >= tl
    out["fz_nodes"] = int(fz.sum())
    P = np.asarray(c["path"], float)
    if fz.any() and len(P) >= 2:
        # the fusion boundary (peak = liquidus) located on the element edges by linear interpolation of the peak
        # temperature, not at the last node inside it (that quantised the size to the element size)
        T4 = linear_parts(mesh)[0]
        ed = np.unique(np.sort(np.concatenate([T4[:, [a, b]] for a, b in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3),
                                                                         (2, 3))]), axis=1), axis=0)
        ta, tb_ = Tp[ed[:, 0]], Tp[ed[:, 1]]
        cut = (ta >= tl) != (tb_ >= tl)
        f_ = (tl - ta[cut]) / (tb_[cut] - ta[cut])
        pts = mesh.nodes[ed[cut, 0]] + f_[:, None] * (mesh.nodes[ed[cut, 1]] - mesh.nodes[ed[cut, 0]])
        side, deep = path_offsets(np.vstack([mesh.nodes[fz], pts]), P, c["depth_dir"])
        out["fz_width"] = float(2 * np.abs(side).max())
        out["fz_depth"] = float(deep.max())
    return out


def path_offsets(X, P, depth_dir):
    """(sideways offset, depth) of points X from the nearest piece of the weld path P, each piece in its own frame.
    (Found 2026-12-21: one direction, last point minus first, was used for the whole path - an L-shaped or closed path
    gave a meaningless fusion width.)"""
    X, P = np.asarray(X, float), np.asarray(P, float)
    n0 = np.asarray(depth_dir, float)
    n0 = n0 / (np.linalg.norm(n0) or 1.0)
    best, side, deep = np.full(len(X), np.inf), np.zeros(len(X)), np.zeros(len(X))
    m = len(P) - 1
    for i in range(m):
        s = P[i + 1] - P[i]
        L = float(np.linalg.norm(s))
        if L <= 0:
            continue
        d = s / L
        n = n0 - d * (n0 @ d)
        n = n / (np.linalg.norm(n) or 1.0)
        r = X - P[i]
        t = r @ d
        over = np.where(t < 0, t, np.where(t > L, t - L, 0.0))        # past an end of the piece
        w = r @ np.cross(n, d)
        # past a bend the point lies beside the corner itself; past the path's own two ends only the sideways part counts
        bend = ((t < 0) & (i > 0)) | ((t > L) & (i < m - 1))
        w_ = np.where(bend, np.hypot(w, over), np.abs(w))
        dist = np.linalg.norm(r - np.clip(t, 0, L)[:, None] * d, axis=1)
        k = dist < best
        best[k], side[k], deep[k] = dist[k], w_[k], (r @ n)[k]
    return side, deep


def _surface(mesh, bodies=None):
    """Triangles (corner coordinates) of the part's outer surface (of some bodies)."""
    fb = np.asarray(mesh.face_body)
    cnt = {}
    for f in fb[:, 0]:
        cnt[int(f)] = cnt.get(int(f), 0) + 1
    keep = [int(f) for f, b in fb if (cnt[int(f)] == 1 or bodies is not None) and (bodies is None or int(b) in bodies)]
    t = np.asarray(mesh.tris)[np.isin(np.asarray(mesh.tri_face), keep)][:, :3]
    return np.asarray(mesh.nodes, float)[t]


def surface_distance(mesh, pts):
    """Distance (mm) of each point to the part's outer surface."""
    tri = _surface(mesh)
    A, B, C = tri[:, 0], tri[:, 1], tri[:, 2]
    n = np.cross(B - A, C - A)
    n = n / np.maximum(np.linalg.norm(n, axis=1), 1e-300)[:, None]

    def seg(p, a, b):
        ab = b - a
        t = np.clip(((p - a) * ab).sum(1) / np.maximum((ab * ab).sum(1), 1e-300), 0, 1)
        return np.linalg.norm(p - a - t[:, None] * ab, axis=1)
    out = []
    for p in np.asarray(pts, float).reshape(-1, 3):
        d = np.minimum(np.minimum(seg(p, A, B), seg(p, B, C)), seg(p, C, A))
        h = ((p - A) * n).sum(1)
        q = p - h[:, None] * n
        ins = np.ones(len(tri), bool)
        for a, b in ((A, B), (B, C), (C, A)):
            ins &= (np.cross(b - a, q - a) * n).sum(1) >= -1e-12
        out.append(float(np.where(ins, np.minimum(np.abs(h), d), d).min()))
    return np.array(out)


def weld_time(c):
    P = np.asarray(c["path"], float).reshape(-1, 3)
    return float(c["t_weld0"]) + float(np.linalg.norm(np.diff(P, axis=0), axis=1).sum()) / float(c["speed"])


def key_outputs(study, r) -> dict:
    """The numbers compared between the two solvers."""
    out = {}
    m = getattr(r, "mfg", None) or {}
    if not m:
        return out
    proc = m.get("process")
    if proc == "springback":
        from . import springback
        return springback.key_outputs(m)
    if proc == "airbend":
        from . import airbend
        return airbend.key_outputs(m)
    for i, xyz in enumerate(m.get("probe_xyz", [])):
        if i < np.shape(m["probe_T"])[1]:
            lab = f"P{i + 1} ({', '.join(f'{v:g}' for v in xyz)})"
            out[f"temperature at {lab}, end (°C)"] = float(m["probe_T"][-1, i])
            out[f"peak temperature at {lab} (°C)"] = float(m["probe_T"][:, i].max())
    if proc == "casting":
        if "t_total" in m:
            out["total solidification time (s)"] = float(m["t_total"])
        for i, n in enumerate(m.get("probe_nodes", [])):
            ts = m["t_solid"][n]
            if np.isfinite(ts):
                out[f"solidification time at P{i + 1} (s)"] = float(ts)
    if proc == "welding":
        out["peak temperature (°C)"] = float(m["Tmax"])
        if "fz_width" in m:
            out["fusion zone width (mm)"] = float(m["fz_width"])
            out["fusion zone depth (mm)"] = float(m["fz_depth"])
    if proc == "am" and r.temp is not None:
        out["temperature at the end, max (°C)"] = float(np.max(r.temp))
    if m.get("mech_solver") and r.disp is not None:
        out["largest distortion (mm)"] = float(np.linalg.norm(r.disp, axis=1).max())
        for i, n in enumerate(m.get("probe_nodes", [])):
            out[f"displacement at P{i + 1} (mm)"] = float(np.linalg.norm(r.disp[n]))
            out[f"residual von Mises at P{i + 1} (MPa)"] = float(r.vm[n])
    return out


def summary(st) -> str:
    c = settings(st)
    p = c["process"]
    if p == "casting":
        s = f"Casting: pour {c['t_pour']:g} °C, mould {c['t_mould']:g} °C, "
        s += f"interface h {c['ihtc']:g} W/m²K" if c["ihtc"] > 0 else "perfect contact"
    elif p == "welding":
        s = (f"Welding: {c['power']:g} W at {c['speed']:g} mm/s, Goldak a {c['a']:g} b {c['b']:g} cf {c['cf']:g} "
             f"cr {c['cr']:g} mm, {len(c['path'])}-point path")
    elif p == "airbend":
        from .airbend import settings as _abs
        a = _abs(c)
        return (f"Air bending: sheet {a['t']:g} mm, die opening {a['W']:g} mm (shoulder R {a['Rd']:g}), punch R "
                f"{a['Rp']:g}, stroke {a['stroke']:g} mm, friction {a['mu']:g}; sigma = {a['jc'][0]:g} + "
                f"{a['jc'][1]:g} eps_p^{a['jc'][2]:g} MPa")
    elif p == "springback":
        return (f"Springback: strip {c['sb_L']:g} x {c['sb_b']:g} x {c['sb_t']:g} mm bent to {c['sb_angle']:g}° in pure "
                f"bending, then released; " + (f"hardening {c['sb_H']:g} MPa" if c["sb_H"] > 0 else "perfectly plastic"))
    else:
        s = f"Additive: layers {c['layer']:g} mm every {c['layer_time']:g} s, deposited at {c['t_dep']:g} °C"
    return s + f"; {st.t_end:g} s in {int(st.n_steps)} steps"
