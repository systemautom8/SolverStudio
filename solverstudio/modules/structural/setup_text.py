"""The set-up of a study in words, for the report: every input its study type uses, with its unit and all its digits,
and a word where something in the study plays no part. Also which results are a solver's own (solvers_own).

Until 2026-12-25 the report listed few of the inputs: a force without its direction, a convection without the
temperature of the surroundings, fixtures and loads without the faces they are on, numbers cut to six digits
(1234567.8 N printed as 1.23457e+06), and nothing about time steps, yield curve, sweeps, electric and acoustic
properties, connections, cracks: 209 of 393 changed inputs left the report as it was. Whoever got a report could not
see what had been calculated. tests/check_report_numbers.py changes every input of every study type and asks for the
change in the report; a new field of the study model fails that test until it is said here.
"""
from __future__ import annotations

import os

import numpy as np

from . import model as sm

AMPLITUDE = ("harmonic", "vibroacoustic", "acoustic_harm")          # their loads swing: the values are amplitudes
NO_SOLID = ("acoustic", "acoustic_harm", "em_cavity", "electric", "piezo")      # the solid material plays no part
FORMING = ("springback", "airbend")                  # processes that hold, load and mesh their sheet themselves


# ----------------------------------------------------------------------------------------------------------- words
def num(v) -> str:
    """A number with all the digits it was typed with (ten at most)."""
    v = float(v)
    return f"{v:.10g}" if v else "0"


def vec(v) -> str:
    return "(" + ", ".join(num(x) for x in v) + ")"


def _measured(v) -> str:
    """A number worked out from the geometry (areas, centres): six digits, no -0."""
    return f"{float(v) + 0.0:.6g}" if abs(float(v)) > 1e-9 else "0"


def _count(n, one, many=None) -> str:
    return f"{int(n)} {one if int(n) == 1 else many or one + 's'}"


def _ids(ids) -> str:
    """'Face<5>, Face<6>', as the selection boxes write them; long lists as ranges: 'Face<1> to Face<40>, Face<44>'."""
    from ...core.mesher import SPLIT_OFFSET

    def one(f):
        return f"Face<{f}>" if f < SPLIT_OFFSET else f"Face<{f - SPLIT_OFFSET}> (its other side)"
    if len(ids) <= 12:
        return ", ".join(one(f) for f in ids)
    s, out = sorted(ids), []
    i = 0
    while i < len(s):
        j = i
        while j + 1 < len(s) and s[j + 1] == s[j] + 1:
            j += 1
        out.append(one(s[i]) if j == i else f"{one(s[i])} to {one(s[j])}" if j > i + 1 else f"{one(s[i])}, {one(s[j])}")
        i = j + 1
    return ", ".join(out)


def faces(mesh, ids, where=True) -> str:
    """The faces by the names the window shows, with their area and the middle of it: 'Face<5> @ Lower (100 mm², centre
    (0, 0, 0) mm)'."""
    ids = [int(f) for f in ids or []]
    if not ids:
        return "no face"
    if mesh is None:
        return _ids(ids)
    names = dict(zip([int(b) for b in mesh.bodies], mesh.body_names))
    groups: dict = {}
    for f in ids:
        groups.setdefault(names.get(mesh.body_of_face(f)), []).append(f)
    txt = ", ".join(_ids(fs) + (f" @ {b}" if b else "") for b, fs in groups.items())
    t = np.asarray(mesh.face_tris(ids))
    if not where or not len(t):
        return txt
    P = np.asarray(mesh.nodes, float)
    a = 0.5 * np.linalg.norm(np.cross(P[t[:, 1]] - P[t[:, 0]], P[t[:, 2]] - P[t[:, 0]]), axis=1)
    if not a.sum() > 0:
        return txt
    c = (a[:, None] * P[t].mean(1)).sum(0) / a.sum()
    try:
        area = float(mesh.face_area_curved(ids)) if len(mesh.tets) else float(a.sum())      # (as the solvers load it)
    except (ValueError, IndexError):
        area = float(a.sum())
    return (f"{txt} ({_measured(area)} mm²" + (" together" if len(ids) > 1 else "") + ", centre ("
            + ", ".join(_measured(x) for x in c) + ") mm)")


def bodies(mesh, tags) -> str:
    names = dict(zip([int(b) for b in mesh.bodies], mesh.body_names)) if mesh is not None else {}
    return ", ".join(names.get(int(b), f"body {b}") for b in tags) or "none"


def _direction(d) -> str:
    d = np.asarray(d if d is not None else [0, 0, 0], float)
    n = float(np.linalg.norm(d))
    return "(" + ", ".join(_measured(x / n) if n else "0" for x in d) + ")"


def _listed(pairs, unit_x, unit_y) -> str:
    """A table of points: '20 °C: 210 GPa, 400 °C: 180 GPa'."""
    return ", ".join(f"{num(a)} {unit_x}: {num(b)} {unit_y}".rstrip() for a, b in pairs)


def _steps(st, unit="s") -> str:
    n = max(int(st.n_steps), 1)
    return f"{num(st.t_end)} {unit} in {_count(n, 'time step')} of {_measured(float(st.t_end) / n)} {unit}"


def _sweep(st, what="frequencies") -> str:
    n = int(st.n_freq)
    if n <= 1:
        return f"{num(st.f_start)} Hz"
    return f"{n} {what}, evenly spaced from {num(st.f_start)} to {num(st.f_end)} Hz"


# ------------------------------------------------------------------------------------- the part, its materials, loads
def geometry(geo, mesh, notes=()) -> str:
    """The part: its file or its shape with the dimensions typed, its size over all (a drawing read in the wrong unit
    shows there) and what the import changed."""
    geo = geo or {}
    if geo.get("kind") == "file":
        path = str(geo.get("path") or "?")
        out = os.path.basename(path)
        src = os.path.basename(str(geo.get("source") or "")).strip("\"' ")
        if src and src != out:
            out += f" (made from {src})"
        k = float(geo.get("scale_to_mm") or 1.0)
        if k != 1.0:
            out += f", 1 unit of the file = {num(k)} mm"
    else:
        dims = geo.get("dims") or {}
        out = str(geo.get("kind", "?")) + (" " if dims else "") + ", ".join(
            f"{k} {num(v)}" for k, v in dims.items() if isinstance(v, (int, float))) + (" mm" if dims else "")
        if geo.get("kind") == "parts":
            out = _count(len(geo.get("parts") or []), "simple shape")
    if mesh is not None and len(mesh.nodes):
        size = np.ptp(np.asarray(mesh.nodes, float), axis=0)
        out += "; size over all " + " x ".join(_measured(x) for x in size) + " mm"
    said = " ".join(str(n) for n in notes or [])                    # faces joined, slivers removed
    return out + (f". Import: {said}" if said else "")


def _mechanical(m) -> str:
    sy = float(m.get("yield_mpa") or 0)
    return (f"{m.get('name', '?')}: E {num(m.get('E', 0))} GPa, Poisson's ratio {num(m.get('nu', 0))}, density "
            f"{num(m.get('density', 0))} kg/m³, " + (f"yield strength {num(sy)} MPa" if sy > 0 else
                                                      "no yield strength given"))


def _heat_data(st, m) -> str:
    """The thermal properties a body is solved with (its own, or the study's for the study material)."""
    out = [f"conductivity {num(sm.body_conductivity(st, m))} W/m·K"]
    if st.type == "thermal_stress":
        out.append(f"thermal expansion {num(sm.body_expansion(st, m) * 1e6)}e-6 per K")
    elif st.type == "manufacturing" and (st.mfg or {}).get("mech"):
        out.append(f"thermal expansion {num(sm.body_expansion(st, m) * 1e6)}e-6 per K, free of stress at "
                   f"{num(st.t_init)} °C")
    if st.transient or st.type == "manufacturing":
        out.append(f"specific heat {num(sm.body_cp(st, m))} J/kg·K")
        if st.type == "thermal":
            out.append(f"density {num(m.get('density', 0))} kg/m³")
    if getattr(st, "phase_change", False) or st.type == "manufacturing":
        p = sm.phase_data(st, m)
        if p:
            out.append(f"melts between {num(p[0])} and {num(p[1])} °C, latent heat {num(p[2] / 1000)} kJ/kg")
    return ", ".join(out)


def materials(st, mesh) -> list:
    if st.type in NO_SOLID:
        return []
    thermal = st.type in ("thermal", "thermal_stress") or (st.type == "manufacturing" and
                                                           (st.mfg or {}).get("process") not in FORMING)

    def text(m):
        if st.type == "thermal":                                      # (its strength and stiffness play no part)
            return f"{m.get('name', '?')}: {_heat_data(st, m)}"
        return _mechanical(m) + (", " + _heat_data(st, m) if thermal else "")
    if mesh is not None and sm.has_body_materials(st):
        names = dict(zip([int(b) for b in mesh.bodies], mesh.body_names))
        return [(f"Material of {names.get(int(b), b)}", text(sm.body_material(st, b))) for b in mesh.bodies]
    return [("Material", text(st.material))]


def fixtures(st, mesh) -> list:
    if not st.fixtures or st.type in ("thermal", "electric", "em_cavity"):
        return []
    if _alone(st):
        return [("Fixtures", _alone(st))]
    n = len(st.fixtures)
    return [("Fixture" + (f" {i + 1}" if n > 1 else ""),
             f"{sm.FIXTURES.get(f.kind, f.kind)} on {faces(mesh, f.faces)}") for i, f in enumerate(st.fixtures)]


def _alone(st) -> str:
    """Why the study's own fixtures and loads play no part ('' when they do)."""
    if st.type == "manufacturing" and (st.mfg or {}).get("process") in FORMING:
        return "not used: the forming process holds and bends its sheet itself"
    if st.type == "composite_damage" and (st.damage or {}).get("control") == "coupon":
        return "not used: the strength of the flat laminate alone is calculated"
    return ""


def load_text(st, ld, mesh) -> str:
    """One load: what, how much, which way, where."""
    k, v = ld.kind, num(ld.value)
    amp = " (amplitude)" if st.type in AMPLITUDE else ""
    on = f"on {faces(mesh, ld.faces)}" if ld.faces else "on the whole model"
    if k == "force":
        return f"{v} N in all{amp}, along {_direction(ld.direction)}, {on}"
    if k == "pressure":
        return (f"{v} MPa{amp}, " + ("pressing on the face" if ld.value >= 0 else "pulling at the face (negative)")
                + f", {on}")
    if k == "gravity":
        return f"{v} m/s² along {_direction(ld.direction)}, on the whole model"
    if k == "temperature":
        return f"held at {v} °C, {on}"
    if k == "heat_flux":
        return f"{v} W " + ("into the part" if ld.value >= 0 else "(negative: out of the part)") + f", {on}"
    if k == "convection":
        return f"{v} W/m²·K to surroundings at {num(ld.value2)} °C, {on}"
    if k == "velocity":
        return f"{v} m/s{amp}, square to the face and into the fluid, {on}"
    if k == "pressure_field":
        return f"the pressure of the Flow study x {v}, {on}"
    magnetic, static = st.type == "electric" and st.elec_mode == "magnetic", \
        st.type == "electric" and st.elec_mode == "electrostatic"
    if k == "voltage":
        return f"{v} {'A-turns of magnetomotive force' if magnetic else 'V'}, {on}"
    if k == "current":
        return (f"{v} " + ("A·m of magnetic flux / mu0 into the part" if magnetic else "C of charge" if static else
                           "A into the part") + f", {on}")
    return f"{v}, {on}"


LOAD_NAMES = {"heat_flux": "heat", "velocity": "moving face", "pressure_field": "flow pressure"}


def loads(st, mesh) -> list:
    if not st.loads:
        return []
    why = _alone(st)
    if st.type == "frequency" and not st.prestress:
        why = "not used: natural frequencies are those of the unloaded part (Pre-stress is off)"
    elif st.type == "shock":
        why = "not used: only the shaking of the supports loads the part"
    elif st.type in ("acoustic", "em_cavity"):
        why = "not used in this type of study"
    if why:
        return [("Loads", why)]
    n = len(st.loads)
    out = []
    for i, ld in enumerate(st.loads):
        name = LOAD_NAMES.get(ld.kind, ld.kind)
        if st.type == "electric" and st.elec_mode != "dc":
            name = {"voltage": "potential",
                    "current": "flux" if st.elec_mode == "magnetic" else "charge"}.get(ld.kind, name)
        out.append(("Load" + (f" {i + 1}" if n > 1 else "") + f": {name}", load_text(st, ld, mesh)))
    return out


def connections(st, mesh) -> list:
    """How the parts of an assembly are joined: one line per interface."""
    if not st.connections or _alone(st):
        return []
    names = dict(zip([int(b) for b in mesh.bodies], mesh.body_names)) if mesh is not None else {}
    types = sm.connection_types(st.type)
    out = []
    for c in st.connections:
        k = c.get("type", "bonded")
        txt = types.get(k, sm.CONNECTION_TYPES.get(k, k))
        if k == "resistance":
            txt = f"Contact resistance {num(c['resistance'])} m²·K/W"
        elif k == "contact":
            txt += ", " + ("no friction" if st.friction <= 0 else f"friction {num(st.friction)}")
        a, b = names.get(int(c["a"]), c["a"]), names.get(int(c["b"]), c["b"])
        out.append(f"{a} - {b} at Face<{int(c['face'])}>: {txt}")
    return [("Connections", "; ".join(out))]


def mesh_settings(st, mesh_text, size=None) -> str:
    """The mesh and how it was asked for. size: the element size of the run (mm), None when it is not known."""
    if (st.type == "manufacturing" and (st.mfg or {}).get("process") in FORMING
            or st.type == "shell" and not st.mesh_size):
        return mesh_text
    out = mesh_text
    if st.mesh_size:
        out += f"; largest element {num(st.mesh_size)} mm (set by the user)"
    elif size:
        out += f"; largest element {_measured(size)} mm (chosen by the program)"
    if st.element == "hex" or st.type == "shell":
        return out
    rule = {"curvature": "Curvature-based", "standard": "Standard"}.get(st.mesher, "Blended curvature-based")
    out += f"; {rule} mesh"
    if st.mesher != "standard":
        out += (f", at least {_count(st.mesh_circle, 'element')} in a circle, smallest element "
                + (f"{num(st.mesh_min)} mm" if st.mesh_min else "chosen by the program"))
    if st.adaptive and st.type in ("static", "fatigue"):
        out += (f"; refined where the stress error is large, until it is below {num(st.adapt_target)} % or after "
                f"{_count(st.adapt_passes, 'pass', 'passes')}")
    return out


# ------------------------------------------------------------------------------------------------ what a type adds
def _transient(st) -> list:
    if not st.transient:
        return [("Time", "steady state (the temperatures no longer change)")]
    out = [("Time", f"{_steps(st)}, starting at {num(st.t_init)} °C everywhere")]
    if st.type == "thermal" and st.phase_change:
        out.append(("Melting", f"latent heat included, over a melting range of at least {num(st.pc_interval)} K"))
    return out


def _thermal(st, mesh) -> list:
    return _transient(st)


def _coupling(st) -> list:
    from . import multiphysics
    if not multiphysics.is_twoway(st):
        return []
    c = multiphysics.settings(st)
    t0 = num(c["t0"])
    out = [f"the solvers repeat current, heat and stress until nothing changes by more than {num(c['tol'])} (at most "
           f"{_count(c['iterations'], 'round')}, relaxation {num(c['relax'])})"]
    if c["rho_beta"]:
        out.append(f"the electrical resistivity rises by {num(c['rho_beta'])} per K from its value at {t0} °C")
    if c["k_beta"]:
        out.append(f"the thermal conductivity changes by {num(c['k_beta'])} per K from its value at {t0} °C")
    if c["E_table"]:
        out.append(f"E over the temperature: {_listed(c['E_table'], '°C', 'GPa')}")
    if c["alpha_table"]:
        out.append("thermal expansion over the temperature: "
                   + _listed([(a, b * 1e6) for a, b in c["alpha_table"]], "°C", "e-6 per K").replace(" e-6", "e-6"))
    if c["deform"]:
        out.append("the deformed shape is used for the current and the heat")
    return [("Two-way coupling", "; ".join(out))]


def _thermal_stress(st, mesh) -> list:
    out = [("Free of stress at", f"{num(st.t_ref)} °C")]
    if not any(q.kind in sm.THERMAL_LOADS + sm.ELECTRIC_LOADS for q in st.loads) and not st.transient:
        out.append(("Temperature", f"the whole part at {num(st.t_uniform)} °C (no thermal loads)"))
    else:
        out += _transient(st)
    if any(q.kind in sm.ELECTRIC_LOADS for q in st.loads):
        out.append(("Electrical conductivity", f"{num(st.sigma)} S/m"))
    return out + _coupling(st)


def _dynamic(st, mesh) -> list:
    extra = {"ramp": f" (rise time {num(st.dyn_t1)} s)", "pulse": f" (duration {num(st.dyn_t1)} s)",
             "harmonic": f" ({num(st.dyn_freq)} Hz)"}.get(st.dyn_func, "")
    a, b = float(st.damp_alpha), float(st.damp_beta)
    out = [("Load over time", sm.DYN_FUNCS.get(st.dyn_func, st.dyn_func) + extra + "; it multiplies every load"),
           ("Time", f"{_steps(st)}, starting at rest"),
           ("Damping", f"Rayleigh damping, alpha {num(a)} 1/s and beta {num(b)} s" if a or b else "none")]
    if mesh is not None:
        p = mesh.nodes[sm.dyn_probe_node(st, mesh)]
        out.append(("History point", "(" + ", ".join(_measured(x) for x in p) + ") mm" + (
            f" (the node nearest to {vec(st.dyn_probe)} mm)" if st.dyn_probe else " (chosen by the program)")))
    return out


def _nonlinear(st, mesh) -> list:
    out = []
    if st.hyper:
        c10, c01, d1 = sm.hyper_params(st)
        out.append(("Material model", f"rubber-like, {sm.HYPER_MODELS.get(st.hyper.get('model'), '?')}: "
                    f"C10 {num(c10)} MPa" + (f", C01 {num(c01)} MPa" if c01 else "") + f", D1 {num(d1)} /MPa "
                    f"(shear modulus {2 * (c10 + c01):.4g} MPa, bulk modulus {2 / d1:.4g} MPa); large deflection; the "
                    "elastic constants of the material above are not used"))
    elif st.plastic:
        sy, et, _h = sm.plastic_params(st, float(st.material["E"]) * 1000.0)
        out.append(("Material model", f"yields at {num(sy)} MPa" + ("" if st.yield_mpa else " (of the material)")
                    + (f", then the stress rises with a slope of {num(et)} MPa" if st.tangent_mpa else
                       f", then the stress rises with a slope of {_measured(et)} MPa (from the material's tensile "
                       f"strength {num(st.material.get('uts_mpa', sy))} MPa at "
                       f"{num(100 * max(st.material.get('eps_u', 0.1), 0.01))} % strain)")))
    else:
        out.append(("Material model", "elastic (it never yields)"))
    if not st.hyper:
        out.append(("Large deflection", "on (the load acts on the deformed shape)" if st.nlgeom else
                    "off (small deflections)"))
    return out + [("Load steps", num(st.increments))]


def _contact(st, mesh) -> list:
    out = [("Contact" + (f" {i + 1}" if len(st.contact_pairs) > 1 else ""),
            f"{faces(mesh, p['slave'])} against {faces(mesh, p['master'])}") for i, p in enumerate(st.contact_pairs)]
    return out + [("Friction in the contact", "none" if st.friction <= 0 else f"coefficient {num(st.friction)}"),
                  ("Load steps", num(st.increments_contact))]


def _fluid(st) -> tuple:
    return "Fluid", f"speed of sound {num(st.sound_speed)} m/s, density {num(st.fluid_density)} kg/m³"


def _acoustic_harm(st, mesh) -> list:
    return [_fluid(st), ("Sweep", _sweep(st)), ("Microphone", f"{vec(st.probe)} mm")]


def _filling(st) -> tuple:
    return "Inside of the cavity", f"relative permittivity {num(st.eps_r)}, relative permeability {num(st.mu_r)}"


def _electric(st, mesh) -> list:
    return [{"electrostatic": ("Electric field", f"relative permittivity {num(st.eps_r)}"),
             "magnetic": ("Magnetic circuit",
                          f"relative permeability {num(st.mu_part)}; the flux stays in the core")}.get(
                 st.elec_mode, ("Direct current", f"electrical conductivity {num(st.sigma)} S/m"))]


PIEZO = (("c11", "GPa"), ("c12", "GPa"), ("c13", "GPa"), ("c33", "GPa"), ("c44", "GPa"), ("e31", "C/m²"),
         ("e33", "C/m²"), ("e15", "C/m²"), ("eps11", "(relative permittivity)"), ("eps33", "(relative permittivity)"),
         ("density", "kg/m³"), ("pyro", "µC/m²·K"), ("alpha", "e-6 per K (thermal expansion)"))


def _piezo(st, mesh) -> list:
    from . import piezo as pz
    c = dict(pz.PRESETS[pz.DEFAULT], **(st.piezo or {}))
    known = [k for k, _u in PIEZO]
    txt = ", ".join(f"{k} {num(c[k])} {u}".replace(" e-6", "e-6") for k, u in PIEZO if k in c)
    txt += "".join(f", {k} {v}" for k, v in c.items() if k not in known)
    return [("Piezoelectric material", txt), ("Poled along", _direction(st.pz_dir)),
            ("Temperature change", f"{num(st.pz_dT)} K, the same everywhere")]


def _creep(st, mesh) -> list:
    E = (f"{num(st.creep_E)} GPa" if st.creep_E > 0 else
         f"{num(st.material.get('E', 0))} GPa (the value at room temperature)")
    law = f"rate = {num(st.creep_A)} q^{num(st.creep_n)}" + (f" t^{num(st.creep_m)}" if st.creep_m else "")
    return [("Creep law", law + " per hour (q = von Mises stress in MPa, t in hours). Source: "
             + (st.creep_src or "entered by the user")),
            ("Held for", f"{num(st.creep_hours)} h at {num(st.creep_T)} °C, stiffness E = {E}")]


def _harmonic(st, mesh) -> list:
    from . import harmonic as hm
    fixed, cut, lo, _hi = hm.mode_rule(st)
    out = [("Sweep", _sweep(st) + ", and every natural frequency in between; the loads swing as sin(2 pi f t)"),
           ("Damping", f"{num(st.harm_zeta * 100)} % of critical in every mode"),
           ("Modes", _count(fixed, "mode") if fixed else f"every mode up to {_measured(cut)} Hz, at least {lo}")]
    p = hm.psd_table(st)
    if p is not None:
        out.append(("Random vibration", "the loads times a random factor with the spectrum "
                    + _listed(p, "Hz", "1/Hz") + " (between the points: straight lines in a log-log plot)"))
    if mesh is not None:
        q = mesh.nodes[sm.dyn_probe_node(st, mesh)]
        out.append(("Response point", "(" + ", ".join(_measured(x) for x in q) + ") mm" + (
            f" (the node nearest to {vec(st.dyn_probe)} mm)" if st.dyn_probe else " (chosen by the program)")))
    return out


def _shock(st, mesh) -> list:
    from . import spectrum as rs
    fixed, cut, lo, _hi = rs.mode_rule(st)
    unit = rs.UNITS.get(st.rs_unit, rs.UNITS["g"])[0]
    t = rs.table(st)
    return [("Shaking of the supports", f"along {rs.direction_label(st)}"
             + ("" if st.rs_three or max(abs(x) for x in rs.directions(st)[0]) > 1 - 1e-12 else
                f" = {_direction(st.rs_dir)}")),
            ("Response spectrum", ("none" if t is None else _listed(t, "Hz", unit))
             + f"; made for {num(st.rs_zeta * 100)} % damping"),
            ("Modes", (_count(fixed, "mode") if fixed else f"every mode up to {_measured(cut)} Hz, at least {lo}")
             + f"; added up by {rs.COMBINE.get(st.rs_comb, st.rs_comb)}"
             + ("; what the left-out modes carry is added (missing mass)" if st.rs_missing else ""))]


def _vibro(st, mesh) -> list:
    from . import vibroacoustic as va
    c = va.settings(st)
    f, d = _fluid(st)
    out = [(f, d + (f"; the fluid is {bodies(mesh, va.fluid_bodies(st, mesh))}" if mesh is not None else "")
            + ("; a fluid sphere was made around the model" if c["enclose"] else ""))]
    for i, p in enumerate(c["plates"]):
        out.append((f"Plate {i + 1}", f"{num(p.get('thickness', 0))} mm thick, "
                    f"{va.EDGES.get(p.get('edge', 'simply'), p.get('edge'))}, "
                    + (f"mesh refined {num(p['refine'])} times, " if p.get("refine") else "")
                    + f"on {faces(mesh, p.get('faces'))}"))
    if va.wants_modes(st):
        out.append(("Coupled modes", _count(st.n_modes, "mode")))
    if len(va.sweep(st)):
        out += [("Sweep", _sweep(st)), ("Damping", f"{num(st.harm_zeta * 100)} % of critical in the structure"),
                ("Microphone", f"{vec(st.probe)} mm")]
        if st.dyn_probe:
            out.append(("Response point", f"{vec(st.dyn_probe)} mm"))
        if c["center"]:
            out.append(("Centre of the radiation", f"{vec(c['center'])} mm"))
        if float(c["dir_radius"] or 0) > 0:
            out.append(("Directivity", f"on a ring of {num(c['dir_radius'])} mm radius about the axis "
                        f"{vec(c['dir_axis'])}, from the direction {vec(c['dir_ref'])} over {num(c['dir_span'])}° in "
                        f"steps of {num(c['dir_step'])}°"))
    return out


# (key, words, unit, when it is used)
_CDM = (("alpha", "shear share in Hashin's fibre rule", ""), ("ST", "shear strength across the fibres", "MPa"),
        ("Gft", "energy to break the fibres in tension", "N/mm"), ("Gfc", "in compression", "N/mm"),
        ("Gmt", "energy to crack the matrix in tension", "N/mm"), ("Gmc", "in compression", "N/mm"),
        ("visc", "viscosity of the damage", ""))


def _damage(st, mesh) -> list:
    from . import composite_damage as cd
    c = cd.settings(st)
    cdm = c["method"] == "cdm"
    crit = "Hashin" if cdm else cd.CRITERIA.get(c["criterion"], c["criterion"])
    txt = f"{cd.METHODS.get(c['method'], c['method'])}, first failure by {crit}"
    if cdm:
        txt += f", {cd.SOFTENING.get(c['softening'], c['softening'])} softening, crack band {c['crack_band']}"
        if float(c["lc"] or 0) > 0:
            txt += f", element length {num(c['lc'])} mm"
        txt += "".join(f", {w} {num(c[k])} {u}".rstrip() for k, w, u in _CDM if float(c.get(k) or 0))
    elif c["criterion"] == "puck":
        txt += "".join(f", {k} {num(c[k])}" for k in ("p_pl_t", "p_pl_c") if float(c.get(k) or 0))
    else:
        txt += "".join(f", {w} {num(c[k])} {u}".rstrip() for k, w, u in _CDM[:2] if float(c.get(k) or 0))
    if not cdm:
        txt += f"; plies within {num(100 * float(c['batch']))} % of the failure load break together"
    out = [("Damage model", txt)]
    if c["control"] == "coupon":
        out.append(("Load", "force per width (Nx, Ny, Nxy) = " + vec(c["N"]) + " N/mm on the flat laminate, raised in "
                    f"{_count(c['steps'], 'step')}"
                    + (f"; the strain {c['coupon_ctrl']} is driven" if c.get("coupon_ctrl") is not None else "")
                    + (f", up to {num(c['x_max'])}" if float(c["x_max"] or 0) else "")))
    elif c["control"] == "disp":
        out.append(("Load", f"the loaded face is moved by up to {num(c['x_max'])} mm in {_count(c['steps'], 'step')}"))
    else:
        out.append(("Load", f"the loads below are raised together in {_count(c['steps'], 'step')}"
                    + (f", up to {num(c['x_max'])} times their value" if float(c["x_max"] or 0) else "")))
    if any(float(c[k] or 0) for k in ("dT", "cte1", "cte2")):
        out.append(("Curing", f"temperature change {num(c['dT'])} K; expansion along the fibres "
                    f"{num(c['cte1'] or 0)}e-6, across them {num(c['cte2'] or 0)}e-6 per K"))
    return out


def _mfg(st, mesh) -> list:
    from ..manufacturing import process as mp
    c = mp.settings(st)
    p = c["process"]
    if p == "springback":
        from ..manufacturing import springback as sb
        q, s = sb.params(st), sb.settings(c)
        return [("Process", f"Springback: strip {num(q['L'])} x {num(q['b'])} x {num(q['t'])} mm, bent to "
                 f"{num(s['sb_angle'])}° by a pure moment, then released"),
                ("Strip material", f"yields at {num(q['sy'])} MPa" + ("" if float(s["sb_sy"]) else " (of the material)")
                 + ", " + (f"then hardens by {num(q['H'])} MPa per unit of plastic strain" if q["H"] > 0 else
                           "no hardening")),
                ("Steps", f"{_count(q['nt'], 'element')} through the thickness, {_count(q['inc'], 'bending step')}, "
                 f"{_count(q['rel'], 'release step')}")]
    if p == "airbend":
        from ..manufacturing import airbend as ab
        a = ab.settings(c)
        return [("Process", f"Air bending: sheet {num(a['L'])} x {num(a['width'])} x {num(a['t'])} mm, die opening "
                 f"{num(a['W'])} mm with {num(a['die_angle'])}° and shoulder radius {num(a['Rd'])} mm, punch "
                 f"{num(a['punch_angle'])}° with radius {num(a['Rp'])} mm, stroke {num(a['stroke'])} mm, friction "
                 f"{num(a['mu'])}"),
                ("Sheet material", f"flow stress {num(a['jc'][0])} + {num(a['jc'][1])} x (plastic strain)^"
                 f"{num(a['jc'][2])} MPa"),
                ("Steps", f"{_count(a['n_t'], 'element')} through the thickness")]
    pts = [vec(x) for x in c["probes"] or []]
    out = []
    if p == "casting":
        cast = mp.cast_bodies(st, mesh) if mesh is not None else (c["cast_bodies"] or [])
        out.append(("Process", f"Casting: {bodies(mesh, cast)} poured at {num(c['t_pour'])} °C, the mould at "
                    f"{num(c['t_mould'])} °C, " + ("perfect contact between them" if not c["ihtc"] > 0 else
                                                   f"heat transfer between them {num(c['ihtc'])} W/m²·K")))
    elif p == "welding":
        out += [("Process", f"Welding: {num(c['power'])} W net, {num(c['speed'])} mm/s, starting at "
                 f"{num(c['t_weld0'])} s"),
                ("Path of the arc", " - ".join(vec(x) for x in c["path"]) + f" mm, depth along {vec(c['depth_dir'])}"),
                ("Heat source", f"Goldak double ellipsoid: half width a {num(c['a'])} mm, depth b {num(c['b'])} mm, "
                 f"front length cf {num(c['cf'])} mm, rear length cr {num(c['cr'])} mm, shares ff {num(c['ff'])} and "
                 f"fr {num(c['fr'])}")]
    elif p == "am":
        plate = mp.plate_bodies(st, mesh) if mesh is not None else (c["plate_bodies"] or [])
        out.append(("Process", f"Additive: layers of {num(c['layer'])} mm every {num(c['layer_time'])} s, laid at "
                    f"{num(c['t_dep'])} °C, built along {vec(c['build_dir'])}; build plate: {bodies(mesh, plate)}"))
    else:
        out.append(("Process", str(p)))
    out.append(("Time", _steps(st) + ("" if p == "casting" else f", starting at {num(st.t_init)} °C")))
    if pts:
        out.append(("Measuring points", "; ".join(f"P{i + 1} {x} mm" for i, x in enumerate(pts))))
    if p in ("welding", "am"):
        out.append(("Distortion and residual stress", f"calculated in {_count(c['mech_steps'], 'step')}" if c["mech"]
                    else "not calculated"))
    return out


def _shell(st, mesh) -> list:
    from ..shells import study as shs
    s = shs.settings(st)
    an = shs.ANALYSES.get(s["analysis"], s["analysis"]) + (
        f", {_count(s['n_modes'], 'mode')}" if s["analysis"] != "static" else "")
    if s["kind"] == "frame":
        return [("Frame", "every body is a beam"), ("Analysis", an)]
    return [("Sheet", f"{num(s['t'])} mm thick, " + ("the picked faces are its middle" if s["ref"] == "mid" else
                                                      "the picked faces are its surface")
             + f": {faces(mesh, s['faces'])}"), ("Analysis", an)]


def crack(st, mesh) -> list:
    c = st.crack or {}
    if st.type != "static" or not c:
        return []
    state = {"plane_stress": "plane stress"}.get(c.get("state", "plane_strain"), "plane strain")
    ring = "" if c.get("model") == "full" else (
        "; J-integral radius " + (f"{num(c['radius'])} mm" if float(c.get("radius") or 0) else "chosen by the program"))
    if c.get("model") == "full":
        txt = (f"{'edge' if c.get('kind') == 'edge' else 'inner'} crack, {num(c['length'])} mm long, from "
               f"{vec(c['start'])} mm along {vec(c['dir'])}, through the part along {vec(c['axis'])}; elements at the "
               "tip "
               + (f"{num(c['h_tip'])} mm" if float(c.get("h_tip") or 0) else "chosen by the program"))
    elif c.get("model") == "embedded":
        size = (f"elliptical crack, semi-axes {num(c['c'])} mm along {vec(c['dir'])} and {num(c['a'])} mm across"
                if float(c["a"]) != float(c["c"]) else
                f"penny-shaped crack, radius {num(c['c'])} mm, set out from {vec(c['dir'])}")
        txt = f"{size}, centre {vec(c['center'])} mm, in the plane of {faces(mesh, c['plane'], False)}"
    else:
        txt = f"crack faces {faces(mesh, c.get('faces'))}, uncracked part of its plane {faces(mesh, c.get('ligament'))}"
    out = [("Crack", f"{txt}; {state}{ring}")]
    g = c.get("growth") or {}
    if int(g.get("steps") or 0) > 0:
        law = (f"Paris' law da/dN = {num(g['C'])} (dK)^{num(g['m'])} (mm per cycle, MPa sqrt(m))"
               if float(g.get("C") or 0) else
               "no growth law" + (f", exponent m {num(g['m'])}" if float(g.get("m") or 0) else ""))
        out.append(("Crack growth", f"{_count(g['steps'], 'step')} of {num(g['da'])} mm; {law}"
                    + (f"; load ratio R {num(g['R'])}" if g.get("R") is not None else "")
                    + (f"; fracture toughness {num(g['Kc'])} MPa sqrt(m)" if float(g.get("Kc") or 0) else "")))
    return out


def flow(st) -> list:
    """Where a flow pressure comes from, and the settings of a two-way coupling."""
    if not any(q.kind == "pressure_field" for q in st.loads):
        return []
    f, src = st.fsi or {}, st.pfield_src or {}
    if f.get("flow_project"):
        h = f.get("history") or []
        return [("Two-way coupling with the flow", f"Flow study {os.path.basename(str(f['flow_project']))}: flow and "
                 f"part are solved in turn until the wall moves by less than {num(100 * float(f.get('tol') or 0.01))} "
                 f"% of its movement (at most {_count(f.get('iterations') or 8, 'round')}, relaxation "
                 f"{num(f.get('relax') or 0.7)}"
                 + (f", walls matched within {num(f['match_mm'])} mm" if float(f.get("match_mm") or 0) else "") + ")"
                 + (f"; inlet flow over time: {_listed(h, 's', 'times')}" if h else ""))]
    if src.get("kind") != "flow":
        return []
    folder = os.path.normpath(str(src.get("dir") or "?"))
    return [("Flow study used", os.path.join(os.path.basename(os.path.dirname(folder)), os.path.basename(folder))
             + (f"; density {num(src['rho'])} kg/m³" if src.get("rho") is not None else "")
             + (f"; pressure on the part's other side {num(src['p_ref'])} Pa" if src.get("p_ref") is not None else ""))]


def _first(n, one, many=None) -> str:
    return f"the first {_count(n, one, many)} asked for"


def _frequency(st, mesh) -> list:
    return [("Modes", _first(st.n_modes, "natural frequency", "natural frequencies")),
            ("Pre-stress", "on: the loads below stiffen or soften the part" if st.prestress else "off")]


def _buckling(st, mesh) -> list:
    return [("Buckling", _first(st.n_buckling, "load factor") + "; a factor multiplies all loads below together")]


def _acoustic(st, mesh) -> list:
    return [_fluid(st), ("Modes", _first(st.n_modes, "mode"))]


def _em_cavity(st, mesh) -> list:
    return [_filling(st), ("Modes", _first(st.n_modes, "resonance"))]


def _fatigue(st, mesh) -> list:
    from . import fatigue as ft
    out = [("Fatigue", ft.describe(st))]
    c = st.sn_custom or {}
    if ft.own_points(st) is not None:
        out.append(("S-N points entered", f"{num(c['S1'])} MPa at {num(c['N1'])} cycles and {num(c['S2'])} MPa at "
                    f"{num(c['N2'])} cycles (stress amplitude at R = -1)"
                    + (f", for {c['material']}" if c.get("material") else "")))
    if st.fat_history:
        out.append(("Load history", ", ".join(num(x) for x in st.fat_history) + " times the applied loads: one block"))
    return out


OWN = {"fatigue": _fatigue, "frequency": _frequency, "buckling": _buckling, "acoustic": _acoustic,
       "em_cavity": _em_cavity, "thermal": _thermal, "thermal_stress": _thermal_stress, "dynamic": _dynamic,
       "nonlinear": _nonlinear, "contact": _contact, "acoustic_harm": _acoustic_harm, "electric": _electric,
       "piezo": _piezo, "creep": _creep, "harmonic": _harmonic, "shock": _shock, "vibroacoustic": _vibro,
       "composite_damage": _damage, "manufacturing": _mfg, "shell": _shell}


def study_rows(st, mesh) -> list:
    """[(title, text)] of the inputs only this study type has."""
    return OWN[st.type](st, mesh) if st.type in OWN else []


# --------------------------------------------------------------------------------------------- who worked a number out
# Results a solver returned itself (or the largest, smallest or mean value of what it returned), by the beginning of
# their names in the results table. Everything else - stress read from the movement, safety factors, lives, combined
# modes, stress intensity, resistances - is worked out by SolverStudio from what the solver returned, and so is marked
# in the report; a new kind of row is marked until it is listed here, never passed off as a solver's own.
_ITS_OWN = ("max displacement (mm)", "max displacement at the end", "reaction force", "max creep strain",
            "max plastic strain", "max von Mises stress at the end", "max von Mises stress at the start",
            "max von Mises stress on the faces", "mode ",
            "coupled mode ", "buckling factor ", "max temperature", "min temperature", "mean nodal temperature",
            "temperature at", "heat flow", "peak temperature", "liquid fraction", "potential range",
            "charge on electrode", "max potential", "min potential", "current (A)", "charge (C)", "magnetic flux",
            "voltage across", "|p| at", "|u| at", "radiated power", "directivity",
            "peak displacement at the probe", "RMS displacement at the probe (mm)",
            "peak displacement amplitude at the probe", "frequency of the peak", "largest distortion",
            "largest plastic strain", "displacement at P", "residual von Mises at P")


def solvers_own(study_type, label, coupled=False) -> bool:
    """Whether a row of the results table is the solver's own number. coupled: a two-way coupled study (its solvers work
    the stress out themselves, with their temperature-dependent stiffness)."""
    if label.startswith("max von Mises stress (MPa)"):
        return study_type == "nonlinear" or bool(coupled)
    return label.startswith(_ITS_OWN) and not label.startswith("mode shapes: ")     # (that row compares two solvers)
