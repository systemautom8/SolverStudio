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
              and (mech.py) residual stress and distortion of the part still on its plate (cutting it off is not
              modelled).
  springback - sheet forming: a strip of a wide sheet bent in pure bending to a bend angle, then released; bending
              moment, bend angle after release, springback angle, R_i / R_f, residual stress (springback.py) - solved
              by FEniCSx (finite-strain J2 of the Nonlinear study) and CalculiX (*PLASTIC, NLGEOM), its own strip mesh.
The thermal stage of every other process is solved by scikit-fem (heat_skfem.py) and by FEniCSx (heat_fenicsx.py): two
independent implementations of the same equations (each assembles its own matrices from the mesh).
Not modelled: radiation (mfg_gui.HELP gives the convection coefficient that stands in for it), flow in the melt, boiling,
gaps that open between casting and mould. Conductivity and specific heat change with temperature for the metals whose
published curve is known (hot.py), else they stay at their room-temperature values.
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
    "path_size": 0.0,             # mm: elements along the weld path; 0 = as small as the source needs (source_element)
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
    out = [n for n in SOLVERS if n in have]
    c = settings(st) if st is not None else {}
    if c.get("mech") and c.get("process") in ("welding", "am"):
        # residual stress: the FEniCSx chain hands its temperatures to CalculiX - without CalculiX it failed only after
        # the whole thermal solve (review 2026-12-24); the scikit-fem chain is its own
        from ..structural.run_calculix import available as _ccx
        if not _ccx():
            out = [n for n in out if n != "FEniCSx"]
    return out


def _named(mesh, words):
    return [int(b) for b, nm in zip(mesh.bodies, mesh.body_names) if any(w in (nm or "").lower() for w in words)]


MOULD_WORDS = ("mould", "mold", "sand", "die", "chill", "core")
PLATE_WORDS = ("plate", "base", "substrate", "build")
NO_CAST_IHTC = ("Tick the casting bodies (Process): with an interface heat transfer coefficient only the faces between "
                "the casting and the mould get it, so the casting must be chosen.")


def cast_bodies(st, mesh) -> list:
    """The casting bodies: chosen, else those whose name says so, else every body not named as a mould, else the
    first body."""
    c = settings(st)
    if c["cast_bodies"]:
        return [int(b) for b in c["cast_bodies"] if int(b) in mesh.bodies]
    # (found 2026-12-25: a "Metal mould" or a "Cast iron mould" was taken for the casting and poured. A name with mould
    # is a mould; "Sand casting", "Die casting" stay castings, a "Metal die" or a "Metal core" does not)
    mould = set(_named(mesh, ("mould", "mold")))
    named = [b for b in _named(mesh, ("cast",)) if b not in mould]
    named += [b for b in _named(mesh, ("metal", "melt")) if b not in _named(mesh, MOULD_WORDS) + named]
    if named:
        return named
    rest = [int(b) for b in mesh.bodies if int(b) not in _named(mesh, MOULD_WORDS)]
    # (review 2026-12-24: rest[:1] - a second casting in a named mould was taken for mould: its own metal at the mould
    # temperature, never melting)
    return rest if len(rest) != len(mesh.bodies) or len(mesh.bodies) == 1 else [int(mesh.bodies[0])]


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
    if not cast:
        # the casting-mould faces are chosen here, before the mesh is made, and the body names are not known yet
        # (review 2026-12-24: without the casting bodies EVERY interface was split, casting-casting and mould-mould
        # faces too, each given the interface coefficient); issues() says the same in the run's checks
        raise ValueError(NO_CAST_IHTC)
    split, tcr = [], []
    for cn in study.connections:
        a, b = int(cn.get("a", -1)), int(cn.get("b", -1))
        if (a in cast) == (b in cast):
            continue                     # casting-casting or mould-mould: bonded
        split.append(int(cn["face"]))
        tcr.append({"a": [int(cn["face"])], "b": [int(cn["face"]) + SPLIT_OFFSET], "h": float(c["ihtc"]) * 1e-6})
    st.tcr = tcr
    return st, dict(geo, fragment=True, split_faces=split)


def source_element(c) -> float:
    """Size (mm) of the quadratic elements the heat source needs along its path: 0.7 of its smallest Gaussian width sigma =
    size / sqrt 6 (Goldak's exp(-3 x^2 / c^2)). Mesh study 2026-12-14 (tests/bench_manufacturing.py W4, a = b = cf =
    2.5 mm): peak temperature 1706.5 / 1756.3 / 1756.3 degC and fusion depth 0.996 / 1.074 / 1.057 mm at 1.0 / 0.7 /
    0.5 mm elements (= 1.0 / 0.7 / 0.5 sigma); the earlier half the source size (1.2 sigma) left the peak about 3 % and the
    depth about 6 % low."""
    return 0.7 * min(float(c[k]) for k in ("a", "b", "cf") if float(c[k]) > 0) / np.sqrt(6.0)


def weld_refinement(st):
    """Mesh refinement balls along the weld path: the elements of source_element, or of the size the user gives
    (path_size), inside two source lengths of the path."""
    c = settings(st)
    P = np.asarray(c["path"], float)
    h = float(c["path_size"]) if float(c["path_size"]) > 0 else source_element(c)
    R = 2.0 * max(float(c["a"]), float(c["b"]), float(c["cr"]), float(c["cf"]))
    out = []
    for p0, p1 in zip(P[:-1], P[1:]):
        n = max(int(np.ceil(np.linalg.norm(p1 - p0) / (0.5 * R))), 1)
        for t in np.linspace(0.0, 1.0, n + 1):
            out.append({"center": [float(v) for v in p0 + t * (p1 - p0)], "radius": R, "thickness": R,
                        "size": h})
    return out


def weld_elements(st, mesh) -> float:
    """Rough number of elements that weld_refinement asks for: the part's volume within the refinement's radius of the path,
    8.5 elements per cube of their size (as mesher.estimate_tets). The volume from lines along the depth direction at four
    stations of every piece, twelve side by side: what of each lies inside the part and the radius. (Until 2026-12-25
    nothing counted them: 240 mm of weld with a 3 mm source means 700,000 elements, and the run just started.)"""
    c = settings(st)
    ref, tri = weld_refinement(st), _surface(mesh)
    h, R, P = ref[0]["size"], ref[0]["radius"], np.asarray(c["path"], float)
    n0 = np.asarray(c["depth_dir"], float)
    vol, m = 0.0, 12
    for p, q in zip(P[:-1], P[1:]):
        L = float(np.linalg.norm(q - p))
        d = (q - p) / L
        n = n0 - d * (n0 @ d)
        n = n / np.linalg.norm(n)
        w = np.cross(n, d)
        a, b, z = (tri - p) @ d, (tri - p) @ w, (tri - p) @ n                    # (triangles, 3 corners)
        for s in (np.arange(4) + 0.4871) / 4 * L:
            for y in ((np.arange(m) + 0.5093) / m * 2 - 1) * R:
                e = [(a[:, i] - s) * (b[:, j] - y) - (a[:, j] - s) * (b[:, i] - y) for i, j in ((1, 2), (2, 0), (0, 1))]
                on = ((e[0] > 0) & (e[1] > 0) & (e[2] > 0)) | ((e[0] < 0) & (e[1] < 0) & (e[2] < 0))
                t = np.sort(sum(e[i][on] * z[on, i] for i in range(3)) / sum(e[i][on] for i in range(3)))
                r = np.sqrt(R * R - y * y)
                for lo, hi in zip(t[::2], t[1::2]):
                    vol += max(min(hi, r) - max(lo, -r), 0.0) * (2 * R / m) * L / 4
    return 8.5 * vol / h ** 3


def path_issues(c) -> list:
    """The weld path's pieces against the depth direction: the source's frame (travel, across, depth) needs a piece
    of some length that does not run along the depth direction. (Review 2026-12-24: a piece along it gave the frame a
    zero normal - NaN: scikit-fem dropped the heat input without a word, FEniCSx loaded NaN.)"""
    n0 = np.asarray(c["depth_dir"], float).reshape(-1)
    if len(n0) != 3 or not np.linalg.norm(n0) > 0:
        return ["Give the depth direction of the heat source: x, y, z into the part (Process)."]
    n0 = n0 / np.linalg.norm(n0)
    P = np.asarray(c["path"], float).reshape(-1, 3)
    for i, (p, q) in enumerate(zip(P[:-1], P[1:])):
        L = float(np.linalg.norm(q - p))
        if L <= 1e-9 * max(float(np.ptp(P)), 1.0):
            return [f"Weld path points {i + 1} and {i + 2} are the same point: remove one (Process)."]
        if abs(float((q - p) @ n0)) / L > 0.99:
            return [f"Weld path piece {i + 1} (points {i + 1} to {i + 2}) runs along the depth direction "
                    f"({', '.join(f'{v:g}' for v in c['depth_dir'])}): the source travels over the surface and heats "
                    "into the part - give a depth direction across the path (Process)."]
    return []


def unknown_data(st, mesh) -> list:
    """The material values this study needs and a body's material does not have, one sentence per material. (Found
    2026-12-25: a body without a conductivity got 0, the study's own material kept the value of the metal chosen before
    it, and a weld in a steel without a yield strength ran on as elastic: both solvers agreed on thousands of MPa.)"""
    from ..structural.model import body_material
    c = settings(st)
    stress = c["mech"] and c["process"] in ("welding", "am")
    plate = plate_bodies(st, mesh) if c["process"] == "am" else []       # (a build plate may stay elastic)
    lack = {}
    for b in mesh.bodies:
        m = body_material(st, int(b))
        need = [("density", "density"), ("k_wmk", "thermal conductivity"), ("cp", "specific heat")]
        if stress:
            need += [("E", "elastic modulus"), ("alpha", "thermal expansion")]
            if int(b) not in plate and not (m is st.material and float(st.yield_mpa or 0) > 0):
                need.append(("yield_mpa", "yield strength"))
        miss = [lab for k, lab in need if not float(m.get(k) or 0) > 0]
        if miss:
            lack.setdefault(str(m.get("name", "?")), miss)
    return [f"The material '{n}' has no {', no '.join(miss)}: choose a metal from the library. (To change its strength, edit "
            "the library metal's numbers and keep its name.)" for n, miss in lack.items()]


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
    from ..structural.model import CONNECTION_TYPES, body_material, phase_data
    stp = copy.deepcopy(st)
    stp.phase_change = True
    if st.t_end <= 0 or int(st.n_steps) < 1:
        out.append("Set the process time and the number of time steps (Process).")
    names = dict(zip((int(b) for b in mesh.bodies), mesh.body_names)) if mesh is not None else {}
    for cn in st.connections:
        # one mesh for all parts: they are joined wherever they touch (found 2026-12-25: a connection set to Free was
        # taken as bonded without a word)
        if cn.get("type", "bonded") != "bonded":
            who = " - ".join(str(names.get(int(cn.get(s, -1)), f"part {cn.get(s, '?')}")) for s in ("a", "b"))
            lab = CONNECTION_TYPES.get(cn["type"], str(cn["type"]).capitalize()).split(" (")[0]
            out.append(f"Connection {who} is set to {lab}: this study joins the parts wherever they touch. Set it to Bonded "
                       "(Connections)" + ("; heat that crosses badly from the casting to the mould is the interface "
                                          "coefficient (Process)." if c["process"] == "casting" else "."))
    if mesh is not None:
        out += unknown_data(st, mesh)
        if c["process"] in ("welding", "am"):
            hot = {}
            for b in mesh.bodies:
                p = phase_data(stp, body_material(stp, int(b)))
                if p and st.t_init >= p[0]:
                    hot.setdefault(str(body_material(stp, int(b)).get("name", "?")), p[0])
            out += [f"The initial temperature ({st.t_init:g} °C) is not below the {ts:g} °C at which '{n}' begins to melt "
                    "(Process)." for n, ts in hot.items()]
    if not any(l.kind in ("temperature", "convection") for l in st.loads) and c["process"] != "casting":
        out.append("Add a temperature or convection condition (Thermal Loads) so that the heat can leave the part.")
    if c["process"] == "casting":
        if mesh is not None:
            cb = cast_bodies(st, mesh)
            if not cb:
                out.append("Choose the casting body (Process).")
            for m in {str(body_material(stp, b).get("name", "?")): body_material(stp, b) for b in cb}.values():
                p = phase_data(stp, m)
                if p is None:
                    out.append(f"The casting material '{m.get('name', '?')}' has no melting data (solidus, liquidus, "
                               "latent heat): choose a metal from the library.")
                elif c["t_pour"] <= p[0]:
                    # (found 2026-12-25: steel poured at the 700 degC a new study starts with ran on as a solid block)
                    out.append(f"The pour temperature ({c['t_pour']:g} °C) is too low for '{m.get('name', '?')}': it is solid "
                               f"below {p[0]:g} °C and fully liquid above {p[1]:g} °C (Process).")
            if len(mesh.bodies) > 1 and len(cb) == len(mesh.bodies):
                out.append("Every body is a casting: mark the mould body (Process).")
        if float(c["ihtc"]) > 0 and st.connections and not c["cast_bodies"]:
            out.append(NO_CAST_IHTC)
        if c["t_pour"] <= c["t_mould"]:
            out.append("The pour temperature must be above the mould temperature.")
    if c["process"] == "welding":
        if len(c["path"]) < 2:
            out.append("Give the weld path (at least two points, Process).")
        if c["power"] <= 0 or c["speed"] <= 0:
            out.append("The heat input and the travel speed must be positive.")
        if min(c["a"], c["cf"], c["cr"]) <= 0:
            out.append("The heat source sizes (width, front and rear length) must be positive.")
        if len(c["path"]) >= 2:
            out += path_issues(c)
        if mesh is not None:
            # the fusion zone is where the peak reached the liquidus, and the melt takes its latent heat (review
            # 2026-12-24: without melting data the run went on with no liquidus - no fusion zone, no word said)
            # Only where the weld is: a backing bar or a clamp away from the path need not have them (2026-12-27: any body
            # without them stopped the run, 435 of the 455 library materials); how hot it got is said with the results.
            near = weld_bodies(c, mesh)
            lack = list(dict.fromkeys(str(body_material(stp, int(b)).get("name", "?")) for b in near
                                      if phase_data(stp, body_material(stp, int(b))) is None))
            if lack:
                out.append(f"The material{'s' if len(lack) > 1 else ''} {', '.join(repr(x) for x in lack)} "
                           f"ha{'ve' if len(lack) > 1 else 's'} no melting data (solidus, liquidus, latent heat): a "
                           "weld melts the part, and its fusion zone and latent heat need them - choose a metal from "
                           "the library.")
        if not out:
            need = weld_time(c)
            if st.t_end < need * (1 - 1e-9):
                out.append(f"The process time ({st.t_end:g} s) ends before the weld does: the source reaches the end of "
                           f"its path at {need:.4g} s (Process).")
            else:
                out += step_issues(st)
            if mesh is not None and len(getattr(mesh, "tris", [])):
                # the source gives its full power to the part, wherever it is: off the surface it would heat the nearest
                # elements as if it touched them
                size = float(c["b"]) if float(c["b"]) > 0 else float(c["a"])
                dist = surface_distance(mesh, c["path"])
                if float(c["b"]) > 0 and dist.max() > 0.2 * size:
                    i = int(np.argmax(dist))
                    out.append(f"Weld path point {i + 1} is {dist[i]:.3g} mm from the part's surface: the path must lie on "
                               "the surface (Process).")
                n_el, most = weld_elements(st, mesh), MAX_PATH_STRESS if c["mech"] else MAX_PATH_HEAT
                if n_el > most:
                    h = weld_refinement(st)[0]["size"]
                    out.append(f"The weld path needs about {n_el:,.0f} elements of {h:.2g} mm, too many"
                               f"{' for residual stress' if c['mech'] else ''} (at most {most:,}). Set elements of "
                               f"{h * (n_el / most) ** (1 / 3) * 1.05:.2g} mm along the path (Process), or model a shorter "
                               "piece or one half of the weld.")
    if c["mech"] and c["process"] in ("welding", "am"):
        from .mech import HOLDS, loose
        if not any(f.kind in HOLDS for f in st.fixtures):
            out.append("Residual stress needs fixtures that hold the part (Fixtures: Fixed, Roller/Slider, Fixed X / Y / Z).")
        elif mesh is not None and len(getattr(mesh, "tris", [])):
            try:
                out += loose(st, mesh)
            except ValueError as e:                     # a fixture this stage does not take: said by name
                out.append(str(e))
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
                elif not laid_one_by_one(st, n_lay):
                    out.append(f"The time steps are longer than the time per layer ({c['layer_time']:g} s): several layers would "
                               "be laid at once. Use at least "
                               f"{enough(st, lambda s: laid_one_by_one(s, n_lay))} time steps (Process).")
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
    """The mesh node nearest to each probe point. A point farther from it than the elements there are long lies off
    the part and is refused (review 2026-12-24: it read the nearest node's values without a word)."""
    from scipy.spatial import cKDTree
    ids = body_nodes(mesh, bodies) if bodies else np.arange(len(mesh.nodes))
    if not len(pts) or not len(ids):
        return []
    P = np.asarray(pts, float).reshape(-1, 3)
    d, j = cKDTree(mesh.nodes[ids]).query(P)
    out = [int(x) for x in ids[np.atleast_1d(j)]]
    tets = np.asarray(mesh.tets)
    for i, (n, dist) in enumerate(zip(out, np.atleast_1d(d))):
        X = mesh.nodes[tets[np.any(tets == n, axis=1), :4]]                 # the elements at that node: corners
        h = max(float(np.linalg.norm(X[:, a] - X[:, b], axis=1).max()) for a, b in _EDGES) if len(X) else 0.0
        if dist > h:
            raise ValueError(f"Probe P{i + 1} ({', '.join(f'{v:g}' for v in P[i])}) is {dist:.3g} mm from the part "
                             f"(its nearest mesh node; the elements there are {h:.2g} mm): put the probe on or inside "
                             "the part (Process).")
    return out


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


def empty_layers(st, mesh) -> str:
    """Layers of the build without an element of their own ("" when every layer has some). An element belongs to the layer
    its centroid lies in: with elements larger than a layer some layers got none, and their metal was laid at once with a
    neighbour's (found 2026-12-25)."""
    t, lay = layer_times(st, mesh)
    part = np.isfinite(t)
    if not part.any():
        return ""
    have = np.unique(np.maximum(lay[part], 0))
    c = settings(st)
    d = np.asarray(c["build_dir"], float)
    d = d / np.linalg.norm(d)
    z = mesh.nodes @ d
    tb, plate = np.asarray(mesh.tet_body), plate_bodies(st, mesh)
    top = float(z[body_nodes(mesh, plate)].max()) if plate else float(z.min())
    n = max(int(np.ceil((float(z[body_nodes(mesh, set(tb[part].tolist()))].max()) - top) / float(c["layer"]) - 1e-6)), 1)
    miss = np.setdiff1d(np.arange(n), have)
    if not len(miss):
        return ""
    return (f"{len(miss)} of the {n} layers have no element of their own (the first: layer {miss[0] + 1}): the elements are "
            f"larger than a layer of {c['layer']:g} mm. Use an element size of {c['layer']:g} mm or less (Mesh), or thicker "
            "layers (Process) - several real layers may be laid as one if their time is added up.")


def n_layers(st, mesh):
    t, lay = layer_times(st, mesh)
    part = np.isfinite(t)
    return int(lay[part].max()) + 1 if part.any() else 0


def heat_tables(st, mesh):
    """(per element the number of its table or -1, the tables): conductivity and specific heat that change with temperature,
    for the metals with a published source (hot.heat)."""
    from . import hot
    from ..structural.model import body_conductivity, body_cp, body_material
    tb = np.asarray(mesh.tet_body)
    ids, tabs = -np.ones(len(tb), np.int64), []
    for b in np.unique(tb):
        m = body_material(st, int(b))
        t = hot.heat(m, body_conductivity(st, m), body_cp(st, m))
        if t:
            t = {q: t[q] for q in ("T", "k", "c")}
            if t not in tabs:
                tabs.append(t)
            ids[tb == b] = tabs.index(t)
    return ids, tabs


def interface_start(mesh, em, has, T4, parent, nodes, cb, t_pour, t_mould, tables=None):
    """Start temperature of the nodes a casting shares with its mould (perfect contact, one conformal mesh). Both
    thermal solvers lump capacity and latent heat at the nodes (vertex rule), so a shared node carries a quarter of
    each metal AND each mould element around it. It is given the temperature at which its lumped enthalpy holds
    exactly what those pieces bring: the metal at the pour temperature, liquid (latent heat included), the mould at
    its own temperature. (The plain mean of the two temperatures used before started that node's share of the metal
    solid, its latent heat and superheat gone at t = 0: an energy loss of order (element size / casting modulus),
    -62 % on the coarse published plate C5, -20 % on a 1-D bar with 3 mm elements.)"""
    from ..structural.run_skfem import smooth_fraction
    from .hot import Share
    nodes = np.asarray(nodes, np.int64)
    if not len(nodes):
        return np.zeros(0)
    X = mesh.nodes[T4]
    vol = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6.0
    N = len(mesh.nodes)
    metal = np.isin(np.asarray(mesh.tet_body)[parent], cb)
    rc = (em["dens"] * em["cp"])[parent] * vol / 4.0
    rl = np.where(has, em["dens"] * np.nan_to_num(em["L"]), 0.0)[parent] * vol / 4.0
    Lm, w, tsw, tlw = (np.zeros(N) for _ in range(4))
    # sensible heat of the metal's and the mould's share: capacity at room temperature x (T, or the integral of the specific
    # heat's share where it changes with temperature)
    ids, tabs = tables if tables is not None else (np.full(len(mesh.tets), -1), [])
    kinds = [(np.asarray(ids)[parent] == i, (lambda T: T) if i < 0 else Share(tabs[i]).h) for i in range(-1, len(tabs))]
    Cm, Cs = ([np.bincount(T4[side & on].ravel(), weights=np.repeat(rc[side & on], 4), minlength=N)[nodes]
               for on, _h in kinds] for side in (metal, ~metal))
    for j in range(4):
        np.add.at(Lm, T4[:, j], rl)
        m_ = has[parent]
        np.add.at(w, T4[m_, j], vol[m_])
        np.add.at(tsw, T4[m_, j], (np.nan_to_num(em["Ts"])[parent] * vol)[m_])
        np.add.at(tlw, T4[m_, j], (np.nan_to_num(em["Tl"])[parent] * vol)[m_])
    Lm, w = Lm[nodes], w[nodes]
    on = w > 0
    ts = np.where(on, tsw[nodes] / np.where(on, w, 1.0), 0.0)
    rng = np.maximum(np.where(on, tlw[nodes] / np.where(on, w, 1.0), 1.0) - ts, 1e-9)
    target = sum(a * h(t_pour) + b * h(t_mould) for a, b, (_on, h) in zip(Cm, Cs, kinds)) + Lm * smooth_fraction(
        np.full(len(nodes), t_pour), ts, rng, on)[0]

    def H(T):
        return sum((a + b) * h(T) for a, b, (_on, h) in zip(Cm, Cs, kinds)) + Lm * smooth_fraction(T, ts, rng, on)[0]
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
    t_steps, keep = time_grid(st, kept_frames(c), n_layers(st, mesh) if c["process"] == "am" else 0)
    # birth_frames: the temperatures at the moment a layer is laid are kept as well - the metal is free of stress THEN, at the
    # deposition temperature. (Until 2026-12-25 it was at the end of the load step the layer was laid in: with one load
    # step per layer it had cooled down by then, and a finished build had next to no stress; bench_manufacturing_ref.py R5)
    job = {"t_steps": [float(t) for t in t_steps], "frame_steps": [int(i) for i in keep],
           "birth_frames": bool(c["mech"] and c["process"] == "am"),
           "loads": [{"kind": l.kind, "faces": [int(f) for f in l.faces], "value": float(l.value),
                      "value2": float(l.value2)} for l in st.loads if l.kind in ("temperature", "convection",
                                                                                  "heat_flux")],
           "tcr": [{"a": [int(f) for f in t["a"]], "b": [int(f) for f in t["b"]], "h": float(t["h"])}
                   for t in (st.tcr or [])]}
    t_on = np.full(len(mesh.tets), -np.inf)
    ids, job["heat"] = heat_tables(st, mesh)
    probes_xyz = [list(map(float, p)) for p in c["probes"]]
    if c["process"] == "casting":
        cb = cast_bodies(st, mesh)
        nc = body_nodes(mesh, cb)
        nm = body_nodes(mesh, [b for b in mesh.bodies if b not in cb])
        T0[nm] = float(c["t_mould"])
        T0[nc] = float(c["t_pour"])
        both = np.intersect1d(nc, nm)                       # bonded interface: shared by metal and mould at t = 0
        T0[both] = interface_start(mesh, em, has, T4, parent, both, cb, float(c["t_pour"]), float(c["t_mould"]),
                                   (ids, job["heat"]))
        job["probes"] = nearest_nodes(mesh, probes_xyz)
    elif c["process"] == "welding":
        job["source"] = {"Q": float(c["power"]), "v": float(c["speed"]), "path": [list(map(float, p)) for p in c["path"]],
                         "depth_dir": list(map(float, c["depth_dir"])), "a": float(c["a"]), "b": float(c["b"]),
                         "cf": float(c["cf"]), "cr": float(c["cr"]), "ff": float(c["ff"]), "fr": float(c["fr"]),
                         "t0": float(c["t_weld0"])}
        job["probes"] = nearest_nodes(mesh, probes_xyz)
    elif c["process"] == "am":
        said = empty_layers(st, mesh)
        if said:
            raise ValueError(said)
        t_on, _lay = layer_times(st, mesh)
        job["act"] = {"T_dep": float(c["t_dep"])}
        job["probes"] = nearest_nodes(mesh, probes_xyz)
    npz = os.path.abspath(os.path.join(workdir, "mfg_heat.npz"))
    np.savez(npz, X=mesh.nodes, T4=T4, parent=parent, t3=t3, f3=f3, k=em["k"],
             rc=em["dens"] * em["cp"] * 1e-9, rl=np.where(has, em["dens"] * np.nan_to_num(em["L"]) * 1e-9, 0.0),
             Ts=np.where(has, np.nan_to_num(em["Ts"]), 0.0), Tl=np.where(has, np.nan_to_num(em["Tl"]), 1.0), has=has,
             T0=T0, t_on=t_on, heat_id=ids)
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
    if c["mech"] and c["process"] in ("welding", "am"):
        from . import mech                          # (before the thermal stage, which takes the most time)
        said = mech.loose(study, mesh)
        if said:
            raise ValueError(" ".join(said))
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
             "probe_xyz": [list(map(float, p)) for p in c["probes"]], "T_left": float(np.max(h["temp"]))}
    if c["process"] == "casting":
        r.mfg.update(casting_outputs(study, mesh, r.mfg))
    elif c["process"] == "welding":
        r.mfg.update(weld_outputs(study, mesh, r.mfg))
    r.mfg["said"] = remarks(study, mesh, r.mfg)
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
# metals that owe part of their strength to a heat treatment or to cold work: lost for good where they get hot
TREATED = ("AISI 1018 Steel, cold drawn", "AISI 4140 Steel, Q&T", "17-4PH Stainless, H900", "Aluminum 6061-T6",
           "Aluminum 7075-T6", "Aluminum 5052-H32", "Aluminum 3004-H19 (can body)")


def remarks(st, mesh, m) -> list:
    """What the user has to know to read these results: short sentences under the numbers (mfg_gui.text)."""
    from . import hot
    from ..structural.model import body_material, phase_data
    c = settings(st)
    out = []
    stp = copy.deepcopy(st)
    stp.phase_change = True
    mats = {str(body_material(st, int(b)).get("name", "?")): body_material(st, int(b)) for b in mesh.bodies}
    if c["process"] == "welding" and m.get("Tmax", 0) > m.get("t_liquidus", np.inf):
        out.append("Temperatures inside the melt are too high: metal that flows and boils is not modelled.")
    if c["process"] == "welding" and float(c["path_size"]) > 1.01 * source_element(c):
        out.append(f"The elements along the path ({c['path_size']:g} mm) are larger than this heat source needs "
                   f"({source_element(c):.2g} mm): the largest temperature and the fusion zone are less accurate.")
    if c["process"] == "casting" and "t_total" in m:
        k = int(np.searchsorted(np.asarray(m["probe_t"]), m["t_total"]))
        if k < FREEZE_STEPS:
            out.append(f"The casting was solid after only {k} time step{'s' if k != 1 else ''}: its solidification times are not "
                       f"accurate. Use more time steps or a shorter process time, so that it takes {FREEZE_STEPS} or more.")
    if c["process"] == "welding" and m.get("Tpeak") is not None:
        tb, no = np.asarray(mesh.tet_body), {}
        for b in mesh.bodies:
            x = body_material(st, int(b))
            if phase_data(stp, x) is None:
                n, T = str(x.get("name", "?")), float(np.asarray(m["Tpeak"])[np.unique(np.asarray(mesh.tets)[tb == b])].max())
                no[n] = max(no.get(n, T), T)
        out += [f"No melting data for {n}: it was taken as solid throughout and reached {T:.0f} °C. If it melts below that, "
                "the results near it are wrong." for n, T in no.items()]
    if c["process"] == "am":
        no = [n for n, x in mats.items() if phase_data(stp, x) is None]
        if no:
            out.append(f"No melting data for {', '.join(no)}: the layers were laid without latent heat.")
    if c["mech"] and c["process"] in ("welding", "am"):
        room = min([st.t_init] + [l.value2 for l in st.loads if l.kind == "convection"]
                   + [l.value for l in st.loads if l.kind == "temperature"])
        if m.get("T_left", -np.inf) > room + 30.0:
            # (found 2026-12-25: the stress of a part still at 800 degC was printed as residual stress)
            out.append(f"The part is not cold yet: its hottest point is still at {m['T_left']:.0f} °C at the end. Stress and "
                       "distortion go on changing until it is cold: give it a longer process time.")
        own = {n: hot.curve(x) for n, x in mats.items() if float(x.get("yield_mpa") or 0) > 0}
        no = [n for n, t in own.items() if t is None]
        if no:
            out.append(f"No published strength at high temperature for {', '.join(no)}: the room-temperature strength was used "
                       "up to melting, so the residual stress is not reliable near the hot zone.")
        like = [f"{n} ({t['src']})" for n, t in own.items() if t and not t["own"]]
        if like:
            out.append(f"The strength at high temperature is that of a similar metal: {', '.join(like)}.")
        soft = [n for n in own if n in TREATED]
        if soft:
            out.append(f"{', '.join(soft)}: the hot zone stays soft in reality (the heat treatment or cold work is lost); here it "
                       "gets its strength back, so stress next to the weld is too high.")
        out.append("Real plate is often stronger than the table's yield strength, and residual stress near a weld comes close to "
                   "the yield strength: enter your plate's own (Apply Material).")
    return out


def casting_outputs(st, mesh, m):
    """Total solidification time (the last casting node to pass the solidus), where that is (the last point to
    freeze: shrinkage risk), the share of the casting's volume still liquid or partly liquid at the end."""
    cb = cast_bodies(st, mesh)
    nc = body_nodes(mesh, cb)
    ts = m["t_solid"][nc]
    done = np.isfinite(ts)
    out = {"cast_nodes": nc}
    liq_left = (~done) & m["was_liquid"][nc]
    # by volume, each node with its quarter of the elements around it (until 2026-12-25 the share of the NODES: on a mesh
    # refined at one end a casting half frozen read 77 %; tests/check_review_1224_mfg.py M20)
    T4, parent, _t3, _f3 = linear_parts(mesh)
    X = mesh.nodes[T4]
    vol = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 24.0
    vol = np.where(np.isin(np.asarray(mesh.tet_body)[parent], cb), vol, 0.0)
    w = np.bincount(T4.ravel(), weights=np.repeat(vol, 4), minlength=len(mesh.nodes))[nc]
    out["still_liquid"] = float(w[liq_left].sum() / w.sum()) if len(nc) else 0.0
    if done.any() and not liq_left.any():
        i = int(np.argmax(np.where(done, ts, -np.inf)))
        out["t_total"] = float(ts[i])
        out["last_node"] = int(nc[i])
        out["last_xyz"] = [float(v) for v in mesh.nodes[nc[i]]]
    return out


def weld_outputs(st, mesh, m):
    """Fusion zone: where the peak temperature reached the liquidus of the metal there; its width (left of the path + right
    of it) and depth (along the depth direction) measured from the path.

    Changed 2026-12-25: every body is judged by its own liquidus (the lowest one of all bodies was used: next to an
    aluminium part a steel counted as molten from 652 degC on), and the width is left + right, not twice the larger side
    (a pool pushed to one side came out too wide). A path along the model's edge has metal on one side only: the width is
    then that side's reach, and fz_one_side says so."""
    c = settings(st)
    Tp = m["Tpeak"]
    from ..structural.model import body_material, phase_data
    stp = copy.deepcopy(st)
    stp.phase_change = True
    pdat = {int(b): phase_data(stp, body_material(stp, int(b))) for b in mesh.bodies}
    liq = {b: float(p[1]) for b, p in pdat.items() if p}
    out = {"t_liquidus": min(liq.values()) if liq else float("inf"), "t_liquidus_all": sorted(set(liq.values())),
           "Tmax": float(Tp.max())}
    P = np.asarray(c["path"], float)
    T4, parent, _t3, _f3 = linear_parts(mesh)
    tb = np.asarray(mesh.tet_body)[parent]
    molten, pts = np.zeros(len(mesh.nodes), bool), []
    for b, tl in liq.items():
        E4 = T4[tb == b]
        nb = np.unique(E4)
        nb = nb[Tp[nb] >= tl]
        molten[nb] = True
        pts.append(mesh.nodes[nb])
        # the fusion boundary (peak = liquidus) located on the element edges by linear interpolation of the peak
        # temperature, not at the last node inside it (that quantised the size to the element size)
        ed = np.unique(np.sort(np.concatenate([E4[:, [i, j]] for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3),
                                                                         (2, 3))]), axis=1), axis=0)
        ta, tb_ = Tp[ed[:, 0]], Tp[ed[:, 1]]
        cut = (ta >= tl) != (tb_ >= tl)
        f_ = (tl - ta[cut]) / (tb_[cut] - ta[cut])
        pts.append(mesh.nodes[ed[cut, 0]] + f_[:, None] * (mesh.nodes[ed[cut, 1]] - mesh.nodes[ed[cut, 0]]))
    out["fz_nodes"] = int(molten.sum())
    if molten.any() and len(P) >= 2:
        side, deep = path_offsets(np.vstack(pts), P, c["depth_dir"], signed=True)
        out["fz_width"] = float(max(side.max(), 0.0) + max(-side.min(), 0.0))
        out["fz_depth"] = float(deep.max())
        part = path_offsets(mesh.nodes, P, c["depth_dir"], signed=True)[0]
        out["fz_one_side"] = bool(min(part.max(), -part.min()) < 1e-3 * max(part.max(), -part.min()))
    return out


def path_offsets(X, P, depth_dir, signed=False):
    """(sideways offset, depth) of points X from the nearest piece of the weld path P, each piece in its own frame; signed:
    the offset is positive on one side of the path and negative on the other. (Found 2026-12-21: one direction, last point
    minus first, was used for the whole path - an L-shaped or closed path gave a meaningless fusion width.)"""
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
        w_ = np.where(bend, np.hypot(w, over), np.abs(w)) * (np.where(w < 0, -1.0, 1.0) if signed else 1.0)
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


def weld_bodies(c, mesh) -> list:
    """The bodies the weld can melt: with a surface within three source sizes of the path (the source's heat has fallen to
    e^-27 of its middle there). Every body when the path or the surface is not known yet."""
    P = np.asarray(c["path"], float).reshape(-1, 3)
    size = max(float(c["a"]), float(c["b"]))
    if len(P) < 2 or size <= 0 or not len(getattr(mesh, "tris", [])) or len(mesh.bodies) < 2:
        return [int(b) for b in mesh.bodies]
    pts = [P[-1:]]
    for p, q in zip(P[:-1], P[1:]):
        n = min(max(int(np.ceil(np.linalg.norm(q - p) / size)), 1), 500)
        pts.append(p + (q - p) * (np.arange(n) / n)[:, None])
    pts = np.concatenate(pts)
    return [int(b) for b in mesh.bodies if surface_distance(mesh, pts, [int(b)]).min() <= 3.0 * size]


def surface_distance(mesh, pts, bodies=None):
    """Distance (mm) of each point to the part's outer surface (to the whole surface of some bodies)."""
    tri = _surface(mesh, bodies)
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


GROW = 1.1               # in the cooling every time step is at most this many times as long as the one before


def time_grid(st, frames=60, layers=0):
    """(end time of each of the study's time steps, the numbers (from 1) of the steps whose temperatures are kept: `frames` of
    them, evenly spread over the steps, the last one included). Casting: equal steps. Welding: equal steps while the source
    is on - its start and its stop are ends of steps - and then steps that grow by up to 10 % each. Additive (layers: how
    many): the same number of equal steps for every layer but the last, then growing ones; the step before each new layer is
    kept too.

    (Until 2026-12-25 all steps were equal. A weld is done in seconds and cools for minutes: with 60 steps for 4 s of welding
    and 600 s of cooling the source passed in half a step, both solvers agreed, and nothing was said. And a step the source
    was on for only a part of took its full power: up to 4 % too much heat, tests/check_review_1224_mfg.py M30.)"""
    c = settings(st)
    n, t_end = max(int(st.n_steps), 1), float(st.t_end)
    t = np.arange(1, n + 1) * (t_end / n)
    t0, t1, parts = 0.0, 0.0, 1                         # equal steps up to t1 (t0: the source starts), growing ones after it
    if c["process"] == "welding" and len(c["path"]) >= 2 and c["speed"] > 0:
        t0, t1 = float(c["t_weld0"]), weld_time(c)
    elif c["process"] == "am" and layers > 1:
        t1, parts = (layers - 1) * float(c["layer_time"]), layers - 1
    rest = t_end - t1
    dwell = 0                                           # steps of one layer
    if t1 > 0 and rest > -1e-9 * t_end:
        nc = 0                                          # steps of the cooling: as few as GROW allows
        if rest > 1e-9 * t_end:
            nc = next((q for q in range(1, n) if t1 / (n - q) * GROW * (GROW ** q - 1) / (GROW - 1) >= rest), n)
        nw = (n - nc) // parts * parts
        if nw >= (2 if t0 > 0 else 1):
            dwell, nc = nw // parts, n - nw if nc else 0
            n0 = min(max(int(round(nw * t0 / t1)), 1), nw - 1) if t0 > 0 else 0
            t = np.r_[np.linspace(0.0, t0, n0 + 1)[1:], np.linspace(t0, t1, nw - n0 + 1)[1:]]
            if nc:
                dt = (t1 - t0) / (nw - n0)
                lo, hi = 0.0, 2.0
                for _ in range(60):                     # the growth with which nc steps fill the cooling time exactly
                    mid = 0.5 * (lo + hi)
                    lo, hi = (mid, hi) if dt * float(np.sum(mid ** np.arange(1, nc + 1))) < rest else (lo, mid)
                t = np.r_[t, t1 + np.cumsum(dt * hi ** np.arange(1, nc + 1))]
            t[-1] = t_end
    keep = np.round(np.linspace(0, len(t), min(max(int(frames), 1), len(t)) + 1)).astype(int)[1:]
    if parts > 1 and dwell:
        keep = np.r_[keep, dwell * np.arange(1, parts + 1)]
    return t, np.unique(keep)


def kept_frames(c) -> int:
    """How many temperature fields the thermal stage keeps: one per load step when stresses are asked for."""
    return max(int(c["mech_steps"]), 2) if c["mech"] and c["process"] in ("welding", "am") else 60


def travel(st):
    """(mm) how far the heat source moves in its longest time step and in its longest load step."""
    c = settings(st)
    t, keep = time_grid(st, kept_frames(c))
    t0, t1 = float(c["t_weld0"]), weld_time(c)
    s = float(c["speed"]) * (np.clip(np.r_[0.0, t], t0, t1) - t0)
    return float(np.diff(s).max()), float(np.diff(s[np.r_[0, keep]]).max())


# Elements along a weld path: what these solvers can take in hours on a workstation (measured, see report of 2026-12-25)
MAX_PATH_HEAT = 400_000
MAX_PATH_STRESS = 60_000

# How long a step may be. Both solvers take the same steps by the same rule, so they agree however long the steps are: the
# numbers come from the cases with an outside answer, tests/bench_manufacturing_ref.py R1, R3 and R7 (2026-12-25)
STEP_TRAVEL = 0.5        # travel of the heat source in one time step / its front (or rear) length
LOAD_TRAVEL = 1.0        # the same for one load step of the stress stage
FREEZE_STEPS = 20        # time steps until a casting is solid


def enough(st, ok, field="n_steps") -> int:
    """The smallest number of time steps (or load steps: "mech_steps"), from the study's own on, with which ok(study) holds."""
    s = copy.deepcopy(st)

    def good(n):
        if field == "n_steps":
            s.n_steps = n
        else:
            s.mfg = dict(s.mfg, mech_steps=n)
        return ok(s)
    lo = max(int(st.n_steps if field == "n_steps" else settings(st)[field]), 1)
    if good(lo):
        return lo
    hi = 2 * lo
    while not good(hi) and hi < 10 ** 6:
        lo, hi = hi, 2 * hi
    while hi - lo > 1:
        mid = (lo + hi) // 2
        lo, hi = (lo, mid) if good(mid) else (mid, hi)
    return hi


def step_issues(st) -> list:
    """A weld whose source moves too far in one time step or in one load step."""
    c = settings(st)
    size = min(float(c["cf"]), float(c["cr"]))
    out, s = [], copy.deepcopy(st)
    step = travel(s)[0]
    if step > STEP_TRAVEL * size * (1 + 1e-6):
        s.n_steps = enough(s, lambda q: travel(q)[0] <= STEP_TRAVEL * size * (1 + 1e-6))
        out.append(f"The heat source moves {step:.3g} mm in one time step, too far for a source of {size:g} mm front or rear "
                   f"length. Use at least {s.n_steps} time steps (Process).")
    load = travel(s)[1]
    if c["mech"] and load > LOAD_TRAVEL * size * (1 + 1e-6):
        # (as many load steps as time steps at most: when even those are too few, more time steps are asked for)
        n = enough(s, lambda q: travel(q)[1] <= LOAD_TRAVEL * size * (1 + 1e-6), "mech_steps")
        out.append(f"The heat source moves {load:.3g} mm in one load step of the residual stress stage, too far for a source of "
                   f"{size:g} mm front or rear length. Use at least {n} load steps (Process).")
    return out


def laid_one_by_one(st, layers) -> bool:
    """Does every layer after the first begin at the end of a time step of its own?"""
    t = time_grid(st, 2, layers)[0]
    due = np.arange(1, layers) * float(settings(st)["layer_time"])
    return all(np.abs(t - d).min() <= 1e-6 * d for d in due)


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
        if "still_liquid" in m:
            out["share still liquid at the end (%)"] = 100.0 * float(m["still_liquid"])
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
        out["temperature at the end, min (°C)"] = float(np.min(r.temp))
    if m.get("mech_solver") and r.disp is not None:
        out["largest distortion (mm)"] = float(np.linalg.norm(r.disp, axis=1).max())
        # (2026-12-25: shown in the window, but never compared: the README said every output was)
        out[VM_MAX] = float(np.max(r.vm))
        if r.peeq is not None:
            out["largest plastic strain (%)"] = 100.0 * float(np.max(r.peeq))
        for i, n in enumerate(m.get("probe_nodes", [])):
            out[f"displacement at P{i + 1} (mm)"] = float(np.linalg.norm(r.disp[n]))
            out[f"residual von Mises at P{i + 1} (MPa)"] = float(r.vm[n])
    return out


VM_MAX = "largest residual von Mises (MPa)"
LAST = "solidification time at the last point to freeze (s)"


def cross_outputs(study, results) -> dict:
    """Outputs that need more than one result, per solver name. Casting: when does each solver see the point freeze that the
    first solver calls the last one? The place itself cannot be compared as numbers - a symmetric casting has several last
    points - but a solver that finds another hot spot froze this one early."""
    out = {r.solver: {} for r in results}
    m = [getattr(r, "mfg", None) or {} for r in results]
    if len(results) > 1 and all(x.get("process") == "casting" for x in m) and all("t_total" in x for x in m):
        n = m[0].get("last_node")
        if n is not None:
            for r, x in zip(results, m):
                if np.isfinite(x["t_solid"][n]):
                    out[r.solver][LAST] = float(x["t_solid"][n])
    return out


def verdict_scale(study, key, outs) -> float:
    """The scale an output is judged on when its own value may lie near zero (0: its own value)."""
    if key.startswith("displacement at P"):              # a point that hardly moves: the part's largest distortion
        return max([0.0] + [abs(float(o.get("largest distortion (mm)") or 0)) for o in outs])
    if key.startswith("residual von Mises at P"):        # a point with little stress: the part's largest
        return max([0.0] + [abs(float(o.get(VM_MAX) or 0)) for o in outs])
    if key == "share still liquid at the end (%)":       # a share of the whole casting
        return 100.0
    if key == "largest plastic strain (%)":              # 0.2 % is the strain yield strength is defined by
        return 0.2
    return 0.0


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
