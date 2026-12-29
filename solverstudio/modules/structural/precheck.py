"""What an engineer checks before and after a run, for every structural study (needs no window and no solver).

problems(st, mesh)           the set-up cannot be solved, or cannot be meant: the run is refused, with what to do instead
cautions(st, mesh)           it can be solved but is rarely meant: the run goes on, the sentence stands beside its results
remarks(st, mesh, results)   numbers that cannot be true, or that this kind of study does not cover

Solvers that agree prove nothing about the question they were asked. Until 2026-12-25 one fixture of any kind was
enough, a pressure typed in Pa instead of MPa was solved, and a part far beyond its yield strength stood under a green
VERIFIED (tests/check_before_run.py; the limits below are checked in tests/bench_before_run.py).
"""
from __future__ import annotations

import math

import numpy as np

from .common import free_motions, joined_parts, rigid_parts, rigid_rows, roller_axis
from .model import BODY_MATERIAL_TYPES, FIXTURES, MECH_LOADS, THERMAL_LOADS, body_material, has_body_materials

ABS_ZERO = -273.15          # °C (0 K)
EARTH = 9.80665             # m/s², standard gravity
# sound runs faster than this through no solid or liquid, m/s: K. Trachenko, B. Monserrat, C. J. Pickard, V. V. Brazhkin,
# Speed of sound from fundamental physical constants, Science Advances 6 (2020) eabc8662, https://arxiv.org/abs/2004.04818
V_SOUND = 36100.0
# largest displacement / size of the part above which small-displacement theory is no longer taken as right. The same 10 %
# as SOLIDWORKS Simulation: S. Perez, Large Displacement Static Studies, Hawk Ridge Systems 2016,
# https://hawkridgesys.com/blog/large-displacement-static-studies (what it costs a bent bar: bench_before_run.py B2)
LARGE = 0.10
# stress / Young's modulus that no solid reaches: its theoretical strength is about E / 10 (T. H. Courtney, Mechanical
# Behavior of Materials, 2005, by https://en.wikipedia.org/wiki/Theoretical_strength_of_a_solid)
IDEAL = 0.10
TOUCH = 0.01                # gap / size of the parts up to which two contact faces count as resting on each other
STEPS = 20                  # time steps per swing: a swing then comes out 0.8 % too long (x / arctan x with x = pi / steps
#                             for Newmark's average acceleration, bench_before_run.py B3)

UNITS = {"force": "N", "pressure": "MPa", "gravity": "m/s²", "temperature": "°C", "heat_flux": "W",
         "convection": "W/m²K", "voltage": "V", "current": "A", "velocity": "m/s"}
# (creep, manufacturing and the vibro-acoustic, damage and shell studies check their supports themselves)
HELD = ("static", "frequency", "buckling", "nonlinear", "fatigue", "harmonic", "shock", "piezo", "thermal_stress",
        "contact")
SOLID = ("static", "frequency", "buckling", "nonlinear", "fatigue", "harmonic", "shock", "thermal_stress", "contact",
         "dynamic", "creep")                                  # solved with the material's E and nu
MASS = ("frequency", "dynamic", "harmonic", "shock")
LOADED = ("static", "buckling", "nonlinear", "contact", "dynamic", "creep")
STOP = "Do not use these numbers"
WARN = "Read this first"
NOTE = "Good to know"


# ------------------------------------------------------------------------------------------------ small things
def _n(x) -> str:
    """A number for a sentence: 21,000 or 3.42."""
    x = float(x)
    return f"{x:,.0f}" if 100 <= abs(x) < 1e7 else f"{x:.3g}"


def _name(ld) -> str:
    """A load as the study tree writes it: Force (100 N)."""
    return f"{(ld.name or ld.kind).split(' (')[0]} ({ld.value:g} {UNITS.get(ld.kind, '')})".replace(" )", ")")


def _fix(fx) -> str:
    return (fx.name or FIXTURES.get(fx.kind, fx.kind)).split(" (")[0]


def _mat(m) -> str:
    return (m or {}).get("name") or "the material"


def _val(m, key) -> float:
    try:
        return float((m or {}).get(key) or 0.0)
    except (TypeError, ValueError):
        return 0.0


def _and(words) -> str:
    words = list(words)
    return words[0] if len(words) == 1 else ", ".join(words[:-1]) + " and " + words[-1]


def _analysis(st) -> str:
    """The study type; a shell study's own analysis (static, frequency or buckling)."""
    return (st.shell or {}).get("analysis", "static") if st.type == "shell" else st.type


def _as_solved(st):
    """The study as the solvers get it: a composite weighs what its own density says, and one left over from another study
    type is not used (solvers._run)."""
    from .ortho import with_density
    from .solvers import without_stale_ortho
    return with_density(without_stale_ortho(st))


def _bare(st, mesh) -> list:
    """No material at all: a study made by a script, or a damaged file. (It ended in "run_kratos failed: KeyError: 'E'",
    found 2026-12-25 by the main session.)"""
    if st.type not in SOLID + ("shell", "vibroacoustic"):
        return []
    own = st.body_materials or {} if st.type in BODY_MATERIAL_TYPES else {}
    names = dict(zip(mesh.bodies, mesh.body_names)) if mesh is not None else {}
    bodies = list(names) or [int(b) for b in own]
    without = [b for b in bodies if "E" not in (body_material(st, b) if own else st.material or {})]
    if len(without) == len(bodies) and "E" not in (st.material or {}):
        return ["No material is set. Choose one (Apply Material)."]
    return [f"The part '{names.get(b, b)}' has no material. Choose one (right-click it under Parts, Apply Material)."
            for b in without]


def _replaced(st) -> bool:
    """The material's E and nu are not used: a composite, or a rubber-like law, takes their place."""
    from .solvers import ORTHO_TYPES
    return bool(st.ortho and st.type in ORTHO_TYPES) or bool(st.type == "nonlinear" and st.hyper)


def materials_used(st, mesh=None) -> list:
    """The different materials of the parts, each once."""
    if st.type in BODY_MATERIAL_TYPES and has_body_materials(st):
        mats = [body_material(st, b) for b in mesh.bodies] if mesh is not None else \
            [st.material] + [m for m in st.body_materials.values() if m]
    else:
        mats = [st.material]
    return [m for i, m in enumerate(mats) if m not in mats[:i]]


def _size(mesh) -> float:
    return float(np.ptp(np.asarray(mesh.nodes, float), axis=0).max())


def _faces_of(mesh, bodies) -> list:
    fb = np.asarray(mesh.face_body).reshape(-1, 2)
    return [int(f) for f in np.unique(fb[np.isin(fb[:, 1], list(bodies)), 0])]


def _bodies_of(mesh, face) -> list:
    fb = np.asarray(mesh.face_body).reshape(-1, 2)
    return [int(b) for b in fb[fb[:, 0] == int(face), 1]]


def _some(idx, most=300):
    """At most `most` of these node numbers, evenly picked."""
    return idx if len(idx) <= most else idx[np.linspace(0, len(idx) - 1, most).astype(int)]


def _who(mesh, bodies) -> str:
    """'The part', or the named part(s) of an assembly."""
    if len(bodies) == len(mesh.bodies):
        return "The part"
    names = dict(zip(mesh.bodies, mesh.body_names))
    said = [f"'{names.get(b, b)}'" for b in sorted(bodies)]
    if len(said) == 1:
        return f"The part {said[0]}"
    return "The parts " + ", ".join(said[:3]) + (" ..." if len(said) > 3 else "")


def _normals(mesh, face):
    """(corner points (k, 3, 3), unit normals (k, 3), areas (k,)) of a face's triangles, as the mesh lists them."""
    T = np.asarray(mesh.nodes, float)[np.asarray(mesh.face_tris([face]))[:, :3]]
    nv = np.cross(T[:, 1] - T[:, 0], T[:, 2] - T[:, 0])
    a = np.linalg.norm(nv, axis=1)
    return T, nv / np.maximum(a, 1e-300)[:, None], 0.5 * a


def _outward(mesh, face, body) -> float:
    """+1 when the listed triangles of a face point out of the body, -1 when into it, 0 when it cannot be told. The picking
    model does not orient them: a ray from just beside the face's largest triangle meets the body's surface an odd number
    of times when it starts inside."""
    T, n, a = _normals(mesh, face)
    if not len(T) or a.max() <= 0:
        return 0.0
    i = int(np.argmax(a))
    p, d = T[i].mean(0) + n[i] * 1e-3 * math.sqrt(a[i]), np.array([0.5377, 0.3019, 0.7873])
    S = np.asarray(mesh.nodes, float)[np.asarray(mesh.face_tris(_faces_of(mesh, [body])))[:, :3]]
    e0, e1 = S[:, 1] - S[:, 0], S[:, 2] - S[:, 0]              # Moeller-Trumbore, every triangle at once
    h = np.cross(d, e1)
    det = np.einsum("ij,ij->i", e0, h)
    ok = np.abs(det) > 1e-300
    inv = 1.0 / np.where(ok, det, 1.0)
    s = p - S[:, 0]
    u = np.einsum("ij,ij->i", s, h) * inv
    q = np.cross(s, e0)
    v, t = (q @ d) * inv, np.einsum("ij,ij->i", e1, q) * inv
    hits = int((ok & (u >= 0) & (v >= 0) & (u + v <= 1) & (t > 0)).sum())
    return -1.0 if hits % 2 else 1.0


def _distance(x, T):
    """(distance of every point (n, 3) to the nearest of the triangles (m, 3, 3), that triangle's number)."""
    pick = np.arange(len(T))
    if len(T) > 2000:                                         # only the triangles near the points
        from scipy.spatial import cKDTree
        pick = np.unique(cKDTree(T.mean(1)).query(x, k=16)[1])
        T = T[pick]
    e0, e1 = T[:, 1] - T[:, 0], T[:, 2] - T[:, 0]
    n = np.cross(e0, e1)
    nn = np.maximum(np.einsum("ij,ij->i", n, n), 1e-300)
    out, who = np.empty(len(x)), np.empty(len(x), int)
    for i in range(0, len(x), 50):
        p = x[i:i + 50, None] - T[None, :, 0]
        v = np.einsum("kmi,mi->km", np.cross(p, e1[None]), n) / nn
        w = np.einsum("kmi,mi->km", np.cross(e0[None], p), n) / nn
        flat = np.abs(np.einsum("kmi,mi->km", p, n)) / np.sqrt(nn)
        d = np.where((v >= 0) & (w >= 0) & (v + w <= 1), flat, np.inf)
        for a, e in ((T[:, 0], e0), (T[:, 0], e1), (T[:, 1], T[:, 2] - T[:, 1])):
            r = x[i:i + 50, None] - a[None]
            t = np.clip(np.einsum("kmi,mi->km", r, e) / np.maximum(np.einsum("ij,ij->i", e, e), 1e-300), 0.0, 1.0)
            d = np.minimum(d, np.linalg.norm(r - t[:, :, None] * e[None], axis=2))
        out[i:i + 50], who[i:i + 50] = d.min(1), pick[d.argmin(1)]
    return out, who


def _bulge(mesh, faces) -> float:
    """How far the flat triangles of curved faces can lie from the true surface, mm (0 for flat faces): width of a triangle
    x its bend against the next one / 4 (twice the height of an arc over its chord)."""
    out, x = 0.0, np.asarray(mesh.nodes, float)
    for f in faces:
        t = np.asarray(mesh.face_tris([f]))[:, :3]
        _T, n, a = _normals(mesh, f)
        e = np.sort(np.concatenate([t[:, [0, 1]], t[:, [1, 2]], t[:, [2, 0]]]), axis=1)
        own = np.tile(np.arange(len(t)), 3)
        o = np.lexsort((e[:, 1], e[:, 0]))
        e, own = e[o], own[o]
        i = np.flatnonzero((e[1:] == e[:-1]).all(1))          # an edge between two triangles of the face
        if len(i):
            long = np.maximum(np.linalg.norm(x[e[i, 0]] - x[e[i, 1]], axis=1), 1e-300)
            bend = np.arccos(np.clip(np.abs((n[own[i]] * n[own[i + 1]]).sum(1)), 0.0, 1.0))
            wide = 2 * np.maximum(a[own[i]], a[own[i + 1]]) / long
            out = max(out, float((wide * np.where(bend > 1e-6, bend, 0.0)).max()) / 4)
    return out


# ------------------------------------------------------------------------------------------------ numbers alone
def impossible(st, mesh=None) -> list:
    """Numbers that cannot be, whatever the part looks like. solvers.run asks too: scripts, mesh checks and design studies
    do not pass the window."""
    st, t = _as_solved(st), st.type
    out = _bare(st, mesh)
    for ld in st.loads:
        if not all(math.isfinite(float(x)) for x in [ld.value, ld.value2 or 0.0] + list(ld.direction or [])):
            out.append(f"{_name(ld)}: its size or direction is not a number. Enter it again (External Loads).")
        elif ld.kind in ("force", "gravity") and not np.linalg.norm(np.asarray(ld.direction, float)) > 0:
            # (the solvers divided by the length of 0, 0, 0: found 2026-12-25)
            out.append(f"{_name(ld)} has no direction (0, 0, 0). Enter where it points, for example 0, 0, -1 for down "
                       "(External Loads).")
        elif ld.kind == "convection" and not ld.value > 0:
            out.append(f"{_name(ld)}: the convection coefficient must be above 0. Still air has about 5 to 10 W/m²K, a "
                       "fan gives more.")
    warm = [(_name(ld), ld.value) for ld in st.loads if ld.kind == "temperature"] + \
           [(f"The surroundings of {_name(ld)}", ld.value2) for ld in st.loads if ld.kind == "convection"]
    if t in ("thermal", "thermal_stress") and st.transient:
        warm.append(("The temperature at the start", st.t_init))
    if t == "thermal_stress":
        warm.append(("The reference temperature (Thermal Properties)", st.t_ref))
        if not any(ld.kind in THERMAL_LOADS for ld in st.loads):
            warm.append(("The part's temperature (Thermal Properties)", st.t_uniform))
    if t == "creep":
        warm.append(("The temperature in Creep", st.creep_T))
    out += [f"{what}: {T:g} °C is colder than absolute zero ({ABS_ZERO:g} °C). Check the number and its sign."
            for what, T in warm if float(T) < ABS_ZERO]
    weighs = any(ld.kind == "gravity" for ld in st.loads)
    for m in [m for m in materials_used(st, mesh) if "E" in (m or {})]:
        E, nu, rho = (_val(m, k) for k in ("E", "nu", "density"))
        if t in SOLID and not _replaced(st):
            if not (math.isfinite(E) and E > 0):
                out.append(f"{_mat(m)} has no stiffness (Young's modulus). Enter it (Apply Material).")
            if not -1.0 < nu < 0.5:
                out.append(f"Poisson's ratio of {_mat(m)} is {nu:g}. It must be below 0.5: at 0.5 a material cannot change "
                           "its volume at all, and the solvers divide by zero. Metals have about 0.3 (Apply Material). "
                           "For rubber use the rubber-like material of a Nonlinear study.")
        if (t in MASS or (weighs and t in SOLID)) and not rho > 0:
            out.append(f"The density of {_mat(m)} is 0, and this study needs it ({'vibration' if t in MASS else 'weight'}). "
                       "Enter it (Apply Material).")
    return out


# ------------------------------------------------------------------------------------------------ fixtures
def held_axes(st, mesh) -> dict:
    """{face: directions (0, 1, 2) in which the fixtures hold it}."""
    out = {}
    for fx in st.fixtures:
        if fx.kind in ("fixed", "hinge"):
            ax = {0, 1, 2}
        elif fx.kind == "roller":
            a = roller_axis(mesh, fx.faces, strict=False) if fx.faces else None
            ax = set() if a is None else {a}
        elif fx.kind in ("fix_x", "fix_y", "fix_z"):
            ax = {"xyz".index(fx.kind[-1])}
        else:
            continue
        for f in fx.faces:
            out.setdefault(int(f), set()).update(ax)
    return out


def _pushes(mesh, ld, face) -> set:
    """The directions (0, 1, 2) in which a force or pressure pushes on this face."""
    if ld.kind == "force":
        d = np.abs(np.asarray(ld.direction, float))
    else:
        n = _normals(mesh, face)[1]
        d = np.abs(n).max(0) if len(n) else np.ones(3)
    return {i for i in range(3) if d[i] > 1e-6 * max(float(d.max()), 1e-300)}


def _into_support(st, mesh, ld, held) -> float:
    """Share (0 to 1) of a force's or pressure's faces that are held in the very direction it pushes."""
    if ld.kind not in ("force", "pressure") or not ld.faces or not ld.value:
        return 0.0
    area = {int(f): mesh.face_area([f]) for f in ld.faces}
    lost = sum(a for f, a in area.items() if _pushes(mesh, ld, f) <= held.get(f, set()))
    return lost / sum(area.values()) if sum(area.values()) > 0 else 0.0


def pairs(st, mesh) -> list:
    """The faces on which parts rest on each other: [{no, a, b (bodies), x (points), n (normals out of a), gap}], from the
    contact pairs and from the connections set to Contact. x is empty when the faces are apart."""
    out, size, P, have = [], _size(mesh), np.asarray(mesh.nodes, float), set(mesh.faces)
    for no, pr in enumerate(st.contact_pairs or [] if st.type == "contact" else []):
        A, B = ([int(f) for f in pr.get(k, []) if int(f) in have] for k in ("slave", "master"))
        for a in sorted({b for f in A for b in _bodies_of(mesh, f)}):
            for b in sorted({b for f in B for b in _bodies_of(mesh, f)} - {a}):
                fa = [f for f in A if a in _bodies_of(mesh, f)]
                fb = [f for f in B if b in _bodies_of(mesh, f)]
                bulge = (_bulge(mesh, fa), _bulge(mesh, fb))
                # the normals of the flatter side: a facet of a ball lies askew on the plate that carries it
                flat, body, sign = (fb, b, -1.0) if bulge[1] <= bulge[0] else (fa, a, 1.0)
                Tn = np.concatenate([_normals(mesh, f)[0] for f in flat])
                nn = np.concatenate([sign * _outward(mesh, f, body) * _normals(mesh, f)[1] for f in flat])
                x, d = [], []
                for faces, others in ((fa, fb), (fb, fa)):
                    p = P[_some(mesh.face_nodes(faces))]
                    x.append(p)
                    d.append(_distance(p, P[np.asarray(mesh.face_tris(others))[:, :3]])[0])
                x, d = np.concatenate(x), np.concatenate(d)
                gap = max(float(d.min()) - sum(bulge), 0.0)
                x = x[d <= d.min() + TOUCH * size + sum(bulge)] if gap <= TOUCH * size else x[:0]
                out.append(dict(no=no + 1, a=a, b=b, gap=gap, x=x,
                                n=nn[_distance(x, Tn)[1]] if len(x) else np.zeros((0, 3))))
    for c in st.connections or []:
        f = int(c.get("face", -1))
        if c.get("type") == "contact" and f in have and len(_bodies_of(mesh, f)) == 2:
            a, b = _bodies_of(mesh, f)
            T, n, _a = _normals(mesh, f)
            x = P[_some(mesh.face_nodes([f]))]
            out.append(dict(no=0, a=a, b=b, gap=0.0, x=x, n=_outward(mesh, f, a) * n[_distance(x, T)[1]]))
    return out


def _is_contact(st) -> bool:
    return st.type == "contact" or (st.type == "static" and
                                    any(c.get("type") == "contact" for c in st.connections or []))


def _motions(st, mesh, rest=()) -> list:
    """[(bodies, ways)] that nothing holds. A contact stops a part along its normal, and with friction in every direction.
    ([] too for a roller on a curved face: that is refused with its own words.)"""
    try:
        return free_motions(st, mesh, [(p["a"], p["b"], p["x"], p["n"], float(st.friction or 0) > 0) for p in rest])
    except SystemExit:
        return []


def loose(st, mesh) -> list:
    """Parts that can still move as a whole, in plain words, with what to do ([] = all are held). In a contact study the
    faces that parts rest on hold them too, as far as a contact can: it stops a part, it does not pull it back, and without
    friction it lets it slide."""
    rest = pairs(st, mesh) if _is_contact(st) else []
    out, named = [], set()
    for bodies, ways in _motions(st, mesh, rest):
        named |= set(bodies)
        many = 1 < len(bodies) < len(mesh.bodies)
        out.append(f"{_who(mesh, bodies)} {'are' if many else 'is'} not held: {'they' if many else 'it'} can still "
                   f"{_and(ways)}." + _why_loose(st, mesh, bodies, rest))
    if st.type == "contact":
        held = {int(f) for fx in st.fixtures for f in fx.faces}
        for b in mesh.bodies:
            if b not in named and not held & set(_faces_of(mesh, [b])):
                out.append(f"{_who(mesh, [b])} has no fixture. The contact alone does not hold it while the solvers look "
                           "for the answer: add fixtures that stop it sideways, for example Fixed X and Fixed Y on its "
                           "side faces.")
    return out or (_pushed_off(st, mesh, rest) if rest else [])


def _why_loose(st, mesh, bodies, rest) -> str:
    """What to do about a part that is not held."""
    mine = set(_faces_of(mesh, bodies))
    apart = [p for p in rest if not len(p["x"]) and {p["a"], p["b"]} & set(bodies)]
    if apart:
        return (f" The faces of contact pair {apart[0]['no']} are {apart[0]['gap']:.3g} mm apart, so they do not hold it. "
                "Close the gap in the CAD file, or add fixtures.")
    fixed = any(mine & {int(f) for f in fx.faces} for fx in st.fixtures)
    if len(bodies) == len(mesh.bodies) or fixed or rest:
        return " Add fixtures that stop this, for example a Roller on a side face" + \
            (", or enter the friction of the contact." if rest and not float(st.friction or 0) > 0 else ".")
    if any(c.get("type", "bonded") != "bonded" and {int(c.get("a", -1)), int(c.get("b", -1))} & set(bodies)
           for c in st.connections or []):
        return " Its connection is not Bonded. Set it to Bonded (Connections), or give the part fixtures of its own."
    # an assembly's part that hangs in the air: how far is the next one?
    P, others = np.asarray(mesh.nodes, float), _faces_of(mesh, [b for b in mesh.bodies if b not in bodies])
    gap = min(_distance(P[_some(mesh.face_nodes(a))], P[np.asarray(mesh.face_tris(b))[:, :3]])[0].min()
              for a, b in ((mine, others), (others, mine)))
    return (" It has no fixture and shares no face with another part" +
            (f" (the nearest one is {gap:.2g} mm away)" if gap > 1e-6 * _size(mesh) else "") +
            ". Close the gap in the CAD file, or give the part fixtures of its own.")


def _load_on(st, mesh, bodies, c, size):
    """(resultant of the loads on a piece: force, and turning effect about c in units of 1 / size, N; sum of the loads'
    sizes); (None, 0) when it is not known before the run (the pressure of a Flow study)."""
    P, out, total = np.asarray(mesh.nodes, float), np.zeros(6), 0.0

    def add(x, F):
        nonlocal total
        out[:3] += F.sum(0)
        out[3:] += np.cross((x - c) / size, F).sum(0)
        total += float(np.linalg.norm(F, axis=1).sum())
    for ld in st.loads:
        d = np.asarray(ld.direction, float)
        d = d / (np.linalg.norm(d) or 1.0)
        if ld.kind == "pressure_field":
            return None, 0.0
        if ld.kind == "gravity":
            for b in bodies:
                mp = getattr(mesh, "mass_props", None)
                x = P[mesh.face_nodes(_faces_of(mesh, [b]))]
                i = list(mesh.bodies).index(b)
                V, xc = (mp[i][0], mp[i][1:4]) if mp is not None and np.isfinite(mp[i][:4]).all() else \
                    (float(np.prod(np.ptp(x, axis=0))), x.mean(0))
                add(np.asarray(xc, float)[None], (V * 1e-9 * _val(body_material(st, b), "density") * ld.value * d)[None])
        elif ld.kind in ("force", "pressure"):
            A = mesh.face_area(ld.faces)
            for f in ld.faces:
                b = next((b for b in _bodies_of(mesh, f) if b in bodies), None)
                if b is None or not A > 0:
                    continue
                T, n, a = _normals(mesh, f)
                add(T.mean(1), (ld.value / A * d)[None] * a[:, None] if ld.kind == "force" else
                    -ld.value * _outward(mesh, f, b) * n * a[:, None])
    return out, total


def _pushed_off(st, mesh, rest) -> list:
    """Parts the loads lift or push off the faces they rest on: a rigid motion that no fixture and no contact stops and on
    which the loads do work (a linear programme: the most work over the motions the contacts allow)."""
    from scipy.optimize import linprog
    if any(not np.any(p["n"]) for p in rest if len(p["x"])):
        return []                                             # a surface whose outside is not known
    parts = rigid_parts(st, mesh)
    at, m = {b: i for i, p in enumerate(parts) for b in p[0]}, 6 * len(parts)
    work, total, eq, ub = np.zeros(m), 0.0, [], []
    for i, (bodies, c, size, rows) in enumerate(parts):
        w, s = _load_on(st, mesh, bodies, c, size)
        if w is None:
            return []
        work[6 * i:6 * i + 6] = w
        total += s
        q = np.linalg.qr(rows)[1] if len(rows) > 6 else rows
        eq.append(np.hstack([np.zeros((len(q), 6 * i)), q, np.zeros((len(q), m - 6 * i - 6))]))
    for p in rest:
        i, j = at[p["a"]], at[p["b"]]
        if i == j or not len(p["x"]):
            continue

        def across(d):
            r = np.zeros((len(p["x"]), m))
            r[:, 6 * i:6 * i + 6] = rigid_rows(p["x"], d, *parts[i][1:3])
            r[:, 6 * j:6 * j + 6] = -rigid_rows(p["x"], d, *parts[j][1:3])
            return r
        ub.append(across(p["n"]))
        if float(st.friction or 0) > 0:                       # no sliding while the faces are together
            t1 = np.cross(p["n"], np.eye(3)[np.argmin(np.abs(p["n"]), axis=1)])
            t1 /= np.maximum(np.linalg.norm(t1, axis=1), 1e-300)[:, None]
            eq += [across(t1), across(np.cross(p["n"], t1))]
    if not ub or not total > 0:
        return []
    A, G = np.concatenate(ub), np.concatenate(eq)
    r = linprog(-work, A_ub=A, b_ub=np.zeros(len(A)), A_eq=G, b_eq=np.zeros(len(G)), bounds=(-1.0, 1.0), method="highs")
    if not r.success or -r.fun <= 0.01 * total:
        return []
    i = int(np.argmax([float(work[6 * k:6 * k + 6] @ r.x[6 * k:6 * k + 6]) for k in range(len(parts))]))
    s = r.x[6 * i:6 * i + 3]
    a = int(np.argmax(np.abs(s)))
    way = f" ({'-' if s[a] < 0 else '+'}{'XYZ'[a]})" if np.abs(s).max() > 1e-6 else ""
    return [f"{_who(mesh, parts[i][0])} is pushed off the part it rests on{way}, and no fixture stops it: a contact can "
            "only press, not hold. Turn the load round, or add a fixture."]


# ------------------------------------------------------------------------------------------------ before the run
def _picks(st, mesh) -> tuple:
    """(all faces are there, refused): faces the part does not have, that lie between two parts, or that got two
    temperatures."""
    out, have, there = [], set(mesh.faces), True
    contact = st.contact_pairs or [] if st.type == "contact" else []
    used = [(_fix(f), f.faces) for f in st.fixtures] + [(_name(x), x.faces) for x in st.loads if x.kind != "gravity"] + \
           [(f"Contact pair {i + 1}", list(p.get("slave", [])) + list(p.get("master", []))) for i, p in enumerate(contact)]
    for who, faces in used:
        gone = [str(int(f)) for f in faces if int(f) not in have]
        if gone:
            there = False
            out.append(f"{who} is on a face this part does not have (number {', '.join(gone[:3])}). Pick its faces again.")
    for i, p in enumerate(contact if there else []):
        A, B = ({int(f) for f in p.get(k, [])} for k in ("slave", "master"))
        a, b = ({q for f in s for q in _bodies_of(mesh, f)} for s in (A, B))
        if A & B:
            out.append(f"Contact pair {i + 1} has the same face on both sides. Pick the two faces that touch each other.")
        elif len(a | b) < 2:
            out.append(f"Contact pair {i + 1} has both sides on the same part. Pick one face of each of the two parts.")
    for ld in st.loads if there else []:
        if ld.kind in ("pressure", "pressure_field", "convection") and any(len(_bodies_of(mesh, f)) > 1 for f in ld.faces):
            out.append(f"{_name(ld)} is on a face between two parts: nothing can reach it from outside there. Pick outer "
                       "faces.")                              # (and which side it pushes on is not defined)
    for kind in ("temperature", "voltage"):
        on = {}
        for ld in st.loads:
            for f in ld.faces if ld.kind == kind else []:
                on.setdefault(int(f), set()).add(float(ld.value))
        two = next((sorted(v) for v in on.values() if len(v) > 1), None)
        if two:
            out.append(f"One face has two {kind}s ({_and(f'{v:g} {UNITS[kind]}' for v in two)}). A face can only have one: "
                       "remove it from one of the two loads.")
    return there, out


def _nothing(st, mesh) -> list:
    """Loads that do nothing: every result would be 0."""
    t = _analysis(st)
    if t == "nonlinear" and not st.loads:
        return ["Add at least one external load."]
    mech = [ld for ld in st.loads if ld.kind in MECH_LOADS]
    if not mech or t not in LOADED + ("fatigue", "harmonic"):
        return []
    if all(float(ld.value) == 0 for ld in mech):              # (fatigue and harmonic say it themselves)
        return ["Every load is 0, so every result would be 0 too. Enter the size of the load (External Loads)."] \
            if t in LOADED else []
    held = held_axes(st, mesh)
    if all(float(ld.value) == 0 or _into_support(st, mesh, ld, held) > 0.999 for ld in mech):
        return [f"{_and(_name(ld) for ld in mech)}: the load pushes on a face that is held in that direction. It goes "
                "straight into the support, and the part does not feel it. Put the load on another face, or hold another "
                "face."]
    return []


def _weakest(st, mesh, faces) -> tuple:
    """(yield strength MPa or 0, Young's modulus MPa, material) of the weakest part under these faces."""
    bodies = sorted({b for f in faces for b in _bodies_of(mesh, f)}) or list(mesh.bodies)
    ms = [body_material(st, b) if st.type in BODY_MATERIAL_TYPES else st.material for b in bodies]
    m = min(ms, key=lambda q: _val(q, "yield_mpa") or 1e30)
    return _val(m, "yield_mpa"), _val(m, "E") * 1000.0, m


def _pressed(st, mesh) -> tuple:
    """(refused, remarked): forces and pressures that no such part can take."""
    bad, say = [], []
    for ld in st.loads if st.type in SOLID + ("shell",) and not _replaced(st) else []:
        A = mesh.face_area(ld.faces) if ld.kind in ("force", "pressure") else 0.0
        if not A > 0:
            continue
        press = ld.kind == "pressure"
        p = abs(float(ld.value)) if press else abs(float(ld.value)) / A
        sy, E, m = _weakest(st, mesh, ld.faces)
        unit = "The unit here is MPa: 1 MPa = 1,000,000 Pa = 10 bar." if press else \
            "Check the number (in N) and the faces."
        what = f"{_name(ld)} is" if press else f"{_name(ld)} on {_n(A)} mm² is {_n(p)} MPa,"
        if E > 0 and p >= E:
            bad.append(f"{what} more than the stiffness of {_mat(m)} ({_n(E)} MPa): it would press the part to nothing. "
                       + unit)
        elif sy > 0 and p > sy:
            say.append(f"{what} {_n(p / sy)} times the yield strength of {_mat(m)} ({_n(sy)} MPa): the face gives way. "
                       + unit)
        elif not sy and E > 0 and p > 0.01 * E:
            say.append(f"{what} {_n(100 * p / E)} % of the stiffness of {_mat(m)} ({_n(E)} MPa). " + unit)
    return bad, say


def _steps(st) -> tuple:
    """(refused, remarked): a dynamic load that the time steps cannot follow."""
    bad, say = [], []
    if st.type != "dynamic" or not (st.t_end > 0 and st.n_steps >= 1):
        return bad, say
    dt, end = 1e3 * st.t_end / st.n_steps, 1e3 * st.t_end     # ms
    if st.dyn_func == "harmonic" and st.dyn_freq > 0:
        T = 1e3 / st.dyn_freq
        n, need = T / dt, math.ceil(STEPS * end / T - 1e-9)
        if n < 4:
            bad.append(f"One time step is {dt:.3g} ms, but the load swings once in {T:.3g} ms: the solvers would see "
                       f"another load than yours. Use at least {need:,} time steps, or a shorter duration (Dynamics).")
        elif n < STEPS * (1 - 1e-9):
            say.append(f"Only {n:.3g} time steps for each swing of the load: its peaks can be missed by up to "
                       f"{100 * (1 - math.cos(math.pi / n)):.2g} %. Use {need:,} time steps or more (Dynamics).")
        if end < T * (1 - 1e-9):
            say.append(f"The run ends ({end:.3g} ms) before the load has swung once ({T:.3g} ms). Use a longer duration "
                       "(Dynamics).")
    if st.dyn_func in ("pulse", "ramp") and st.dyn_t1 > 0:
        T, what = 1e3 * st.dyn_t1, "pulse" if st.dyn_func == "pulse" else "ramp"
        n, need = T / dt, math.ceil(10 * end / T - 1e-9)
        if n < 2 and what == "pulse":
            bad.append(f"The pulse lasts {T:.3g} ms and one time step {dt:.3g} ms: the pulse falls between two steps. Use "
                       f"at least {need:,} time steps, or a shorter duration (Dynamics).")
        elif n < 5 * (1 - 1e-9):
            say.append(f"Only {n:.2g} time steps for the {what} of the load. Use {need:,} time steps or more (Dynamics).")
        if T > end * (1 + 1e-9):
            say.append(f"The run ends ({end:.3g} ms) before the {what} does ({T:.3g} ms): the part never gets the full "
                       "load. Use a longer duration (Dynamics).")
    return bad, say


def _elements(st, mesh, auto) -> tuple:
    """(refused, remarked): an element size that does not fit the part."""
    h = float(st.mesh_size or 0)
    if not h > 0 or st.type in ("shell", "manufacturing"):
        return [], []
    fit = f"Use {auto:.3g} mm or less (Mesh), or 0 for automatic." if auto > 0 else "Use 0 for automatic (Mesh)."
    for b in mesh.bodies:
        x = np.asarray(mesh.nodes, float)[mesh.face_nodes(_faces_of(mesh, [b]))]
        ext = np.sort(np.ptp(x, axis=0))
        who = "part" if len(mesh.bodies) == 1 else _who(mesh, [b])[4:]
        if h > ext[2] * (1 + 1e-6):                  # (as large as the part: one element, coarse but no nonsense)
            return [f"The element size, {h:g} mm, is larger than the whole {who} ({ext[2]:.3g} mm). {fit}"], []
        if h > 2 * ext[0] and h > 1.01 * auto > 0:
            return [], [f"The elements ({h:g} mm) are much larger than the {who} is thick ({ext[0]:.3g} mm): deflection "
                        f"and stress are only rough. {fit}"]
    return [], []


def _heat(st, mesh) -> tuple:
    """(refused, remarked): heat data that are missing, and parts whose temperature (or voltage) nothing decides."""
    bad, say, t, m = [], [], st.type, st.material
    if t == "electric":
        key, what = {"electrostatic": ("eps_r", "relative permittivity"),
                     "magnetic": ("mu_part", "relative permeability")}.get(st.elec_mode, ("sigma",
                                                                                          "electrical conductivity"))
        if not float(getattr(st, key) or 0) > 0:
            bad.append(f"The {what} must be above 0. Enter it (Electrical).")
        gives, one, other = [ld for ld in st.loads if ld.kind == "voltage"], "voltage", "a voltage"
    elif t in ("thermal", "thermal_stress"):
        where = "Thermal Properties" if t == "thermal_stress" else "Conductivity"
        ask = [("k_wmk", st.conductivity, "thermal conductivity", 1.0, "W/m·K", where)]
        if t == "thermal_stress":
            ask.append(("alpha", st.alpha, "thermal expansion", 1e6, "x 1e-6 /K", where))
        if st.transient:
            ask.append(("cp", st.cp, "specific heat", 1.0, "J/kg·K", where if t == "thermal_stress" else "Transient"))
        for key, val, what, k, unit, where in ask if not has_body_materials(st) else []:
            if abs(float(val or 0)) <= (1e-3 if key == "k_wmk" else 0.0):
                bad.append(f"The {what} of {_mat(m)} is not known. Enter it ({where}).")
            elif not _val(m, key):
                # found 2026-12-25: a material without the value (40 of the library have no expansion) kept that of the
                # material before it, steel's for a plastic, without a word
                say.append(f"The library does not know the {what} of {_mat(m)}. This study uses {float(val) * k:.4g} "
                           f"{unit}: check that it is right for this material ({where}).")
        if st.transient and not _val(m, "density") > 0 and not has_body_materials(st):
            bad.append(f"The density of {_mat(m)} is 0, and heating over time needs it. Enter it (Apply Material).")
        gives, one, other = [ld for ld in st.loads if ld.kind in ("temperature", "convection")], "temperature", \
            "a temperature or convection"
        if st.transient or not any(ld.kind in THERMAL_LOADS for ld in st.loads):
            gives = []                                        # the temperature at the start, or one for the whole part
        given = {int(f): ld for ld in st.loads if ld.kind == "temperature" for f in ld.faces}
        for ld in st.loads:
            both = [given[int(f)] for f in ld.faces if int(f) in given] if ld.kind in ("convection", "heat_flux") else []
            if both:
                say.append(f"{_name(ld)} is on a face that {_name(both[0])} keeps at its temperature: it changes nothing "
                           "there.")
        hot = max([ld.value for ld in st.loads if ld.kind == "temperature"] +
                  [ld.value2 for ld in st.loads if ld.kind == "convection"] +
                  ([st.t_uniform] if t == "thermal_stress" and not gives and not st.transient else []), default=-1e9)
        T, how = melts(st)
        if T is not None and hot > T:
            say.append(f"{_n(hot)} °C is above the {_n(T)} °C at which {_mat(m)} {how}: this study does not know that.")
    else:
        return bad, say
    if gives:
        parts = joined_parts(mesh, {int(c["face"]) for c in st.connections or [] if c.get("type") == "free"})
        for p in parts if len(parts) > 1 else []:
            if not {int(f) for ld in gives for f in ld.faces} & set(_faces_of(mesh, p)):
                bad.append(f"{_who(mesh, p)} has no {one} and touches no part that has one: nothing decides its {one}. Add "
                           f"{other} on it, or close the gap to the next part in the CAD file.")
    return bad, say


def melts(st) -> tuple:
    """(°C at which the study's material softens or begins to melt, that word); (None, "") when it is not known, or when the
    study follows the melting itself."""
    from ...core import materials as cm
    if (st.type == "thermal" and st.phase_change) or has_body_materials(st):
        return None, ""
    d = cm.melting(st.material) or {}
    T = d.get("soften") or d.get("solidus")
    return (float(T), "softens" if d.get("soften") else "begins to melt") if T else (None, "")


def problems(st, mesh, auto=0.0) -> list:
    """Why this study must not run as it is, one plain sentence each with what to do ([] = nothing found here). mesh: the
    picking model or a solve mesh; auto: the program's own element size, mm."""
    out, st = impossible(st, mesh), _as_solved(st)
    there, more = _picks(st, mesh)
    out += more
    if there:
        out += _nothing(st, mesh)
        if st.type in HELD and st.fixtures:
            out += loose(st, mesh)
        out += _pressed(st, mesh)[0] + _heat(st, mesh)[0]
    out += _steps(st)[0] + _elements(st, mesh, auto)[0]
    if st.type == "nonlinear" and st.plastic and not st.hyper and not (st.yield_mpa or _val(st.material, "yield_mpa")) > 0:
        # (67 of the library's 455 materials: with a yield strength of 0 the whole part yields at once)
        out.append(f"The yield strength of {_mat(st.material)} is not known, and plasticity needs it. Enter it (Nonlinear), "
                   "or switch 'Elastic-plastic' off.")
    if st.type in SOLID and not _replaced(st) and not st.quadratic and st.element == "tet" and not _is_contact(st):
        for m in materials_used(st, mesh):
            if 0.49 < _val(m, "nu") < 0.5:                    # (how much too stiff: bench_before_run.py B4)
                out.append(f"Poisson's ratio of {_mat(m)} is {_val(m, 'nu'):g}. The 4-node draft elements lock with a "
                           "material that hardly changes its volume: the part comes out far too stiff. Tick 'High quality' "
                           "(Mesh).")
    return list(dict.fromkeys(out))


def cautions(st, mesh, auto=0.0) -> list:
    """What the user should look at once more, one plain sentence each. The run goes on."""
    st, out, have = _as_solved(st), [], set(mesh.faces)
    t = st.type
    if any(int(f) not in have for x in list(st.fixtures) + list(st.loads) for f in x.faces):
        return out                                            # (refused, with its own words)
    out += _pressed(st, mesh)[1] + _steps(st)[1] + _elements(st, mesh, auto)[1] + _heat(st, mesh)[1]
    held = held_axes(st, mesh)
    for ld in st.loads if t in SOLID else []:
        share = _into_support(st, mesh, ld, held)
        if share > 0.999:
            out.append(f"{_name(ld)} pushes on a face that is held in that direction: it goes straight into the support, "
                       "and the part does not feel it.")
        elif share > 0:
            out.append(f"{share * 100:.0f} % of {_name(ld)} is on faces that are held in its direction: that share goes "
                       "straight into the support.")
        for v, unit in ((1000 * EARTH, "mm/s²"), (EARTH / 0.0254, "in/s²"), (EARTH / 0.3048, "ft/s²"), (1.0, "g")):
            if ld.kind == "gravity" and abs(abs(ld.value) / v - 1) < 0.01:
                out.append(f"{_name(ld)}: {ld.value:g} is the earth's gravity in {unit}, and the unit here is m/s². For "
                           "the weight on earth enter 9.81.")
    seen = {}
    for ld in st.loads:
        d = np.asarray(ld.direction, float)
        d = tuple(np.round(d / (np.linalg.norm(d) or 1.0), 9)) if ld.kind in ("force", "gravity") else ()
        key = (ld.kind, tuple(sorted(int(f) for f in ld.faces)), float(ld.value), float(ld.value2 or 0), d)
        seen[key] = seen.get(key, 0) + 1
        if seen[key] == 2 and ld.kind not in ("temperature", "voltage"):
            out.append(f"{_name(ld)} is there twice, on the same faces: the part gets both. Delete one if that was not "
                       "meant.")
    grips = {}
    for fx in st.fixtures:
        for f in fx.faces if fx.kind in ("fixed", "roller", "fix_x", "fix_y", "fix_z") else []:
            grips.setdefault(int(f), []).append(fx)
    two = next((fs for fs in grips.values() if len(fs) > 1 and
                ("fixed" in [x.kind for x in fs] or len({x.kind for x in fs}) < len(fs))), None)
    if two:
        out.append(f"One face has two fixtures ({_and(_fix(x) for x in two)}): it is held in every direction that either "
                   "of them holds.")
    for m in materials_used(st, mesh) if t in SOLID + ("shell",) and not _replaced(st) else []:
        E, rho, nu = (_val(m, k) for k in ("E", "density", "nu"))
        v = math.sqrt(E * 1e9 / rho) if E > 0 and rho > 0 else 0.0
        if v > V_SOUND:
            out.append(f"No material has the numbers of {_mat(m)}: with {_n(E)} GPa and {_n(rho)} kg/m³ sound would run "
                       f"through it at {v / 1000:,.0f} km/s, and nothing carries it faster than 36. Steel has about 200 GPa "
                       "and 7,850 kg/m³: check the units (Apply Material).")
        if 0.49 < nu < 0.5 and (st.quadratic or st.element != "tet"):
            out.append(f"Poisson's ratio of {_mat(m)} is {nu:g}: the part hardly changes its volume, and the stresses are "
                       "less accurate then. For rubber use the rubber-like material of a Nonlinear study.")
    own, lib = float(st.yield_mpa or 0), _val(st.material, "yield_mpa")
    if t == "nonlinear" and st.plastic and not st.hyper and own and abs(own - lib) > 0.005 * max(own, lib):
        # (a yield strength stored for the material before stayed without a word: found 2026-12-25)
        out.append(f"The yield strength in Nonlinear is {_n(own)} MPa. " + (
            f"The library gives {_mat(st.material)} {_n(lib)} MPa." if lib else
            f"The library does not know that of {_mat(st.material)}.") + " Check that it is meant for this material.")
    if t == "frequency" and not st.prestress and st.loads:
        out.append("The loads do not count in this study: it finds the natural frequencies of the unloaded part. Switch "
                   "Pre-stress on to include them.")
    if _analysis(st) == "buckling" and any(ld.kind == "gravity" for ld in st.loads) and len(st.loads) > 1:
        out.append("The buckling factor multiplies every load, the weight too.")
    if t == "dynamic" and st.fixtures:
        out += [f"{_who(mesh, bodies)} is not held: it can still {_and(ways)}. The displacement then includes this movement "
                "of the whole part." for bodies, ways in _motions(st, mesh)]
    if t == "contact":
        out += [f"The faces of contact pair {p['no']} are {p['gap']:.3g} mm apart: the parts only meet if the loads close "
                "this gap. If they should touch from the start, correct the CAD file."
                for p in pairs(st, mesh) if p["gap"] > 1e-3 * _size(mesh)]
    return list(dict.fromkeys(out))


# ------------------------------------------------------------------------------------------------ after the run
def _strength(st, mesh):
    """Yield strength per node (MPa, 0 = not known), each body its own; the smaller one on a joint."""
    if getattr(mesh, "is_hex", False) or st.type not in BODY_MATERIAL_TYPES or not has_body_materials(st):
        return np.full(len(mesh.nodes), _val(st.material, "yield_mpa"))
    out = np.full(len(mesh.nodes), np.inf)
    for b in np.unique(mesh.tet_body):
        nb = np.unique(mesh.tets[mesh.tet_body == b])
        out[nb] = np.minimum(out[nb], _val(body_material(st, int(b)), "yield_mpa") or np.inf)
    out[~np.isfinite(out)] = 0.0
    return out


def _stress(st, mesh, r):
    """The von Mises stress a result stands for (MPa per node), at its worst moment; None when there is none."""
    from . import stress
    own = np.asarray(r.vm, float) if r.vm is not None and np.shape(r.vm) == (len(mesh.nodes),) else None
    if st.type in ("harmonic", "shock", "nonlinear", "shell") or (r.coupling and own is not None):
        return own
    d = r.disp
    if st.type == "dynamic" and r.frames is not None:
        fr = np.asarray(r.frames)
        d = fr[int(np.argmax(np.linalg.norm(fr, axis=2).max(axis=1)))]
    if d is None:
        return None
    return stress.study_stress(st, mesh, np.asarray(d, float), temp=r.temp if st.type == "thermal_stress" else None)[0]


def _share_above(mesh, ratio) -> float:
    """Share of the volume in which the mean of `ratio` over an element's nodes is above 1."""
    if getattr(mesh, "is_hex", False) or not len(mesh.tets):
        return float((ratio > 1).mean())
    X = np.asarray(mesh.nodes, float)[mesh.tets[:, :4]]
    vol = np.abs(np.linalg.det(X[:, 1:] - X[:, :1]))
    return float(vol[ratio[mesh.tets].mean(1) > 1].sum() / vol.sum())


def _moved(st, r):
    """The largest displacement of the run, mm; None when there is none."""
    if st.type == "dynamic" and r.frames is not None:
        return float(np.linalg.norm(np.asarray(r.frames), axis=2).max())
    if st.type == "harmonic" and r.harm and r.harm.get("h_field") is not None:
        return float(np.sqrt((np.abs(np.asarray(r.harm["h_field"])) ** 2).sum(-1)).max())
    return None if r.disp is None else float(np.linalg.norm(np.asarray(r.disp, float), axis=1).max())


def applied(st, mesh) -> tuple:
    """(sum of the loads as a vector, sum of their sizes, share of them that sits on held nodes) in N on the solve mesh;
    (None, 0, 0) when it is not known here."""
    F, total, direct, held = np.zeros(3), 0.0, 0.0, {}
    for f, ax in held_axes(st, mesh).items():
        for i in ax:
            held.setdefault(i, []).append(mesh.face_nodes([f]))
    held = {i: np.unique(np.concatenate(v)) for i, v in held.items()}
    for ld in st.loads:
        d = np.asarray(ld.direction, float)
        d = d / (np.linalg.norm(d) or 1.0)
        if ld.kind in ("force", "pressure"):
            A = mesh.face_area(ld.faces)
            for f in ld.faces if A > 0 else []:
                t = np.asarray(mesh.face_tris([f]))[:, :3]
                _T, n, a = _normals(mesh, f)
                q = (ld.value / A * d)[None] * a[:, None] if ld.kind == "force" else -ld.value * n * a[:, None]
                F += q.sum(0)
                total += float(np.linalg.norm(q, axis=1).sum())
                direct += sum(float(np.abs(q[:, i] * np.isin(t, v).mean(1)).sum()) for i, v in held.items())
        elif ld.kind == "gravity" and len(mesh.tets):
            from .model import element_materials
            X = np.asarray(mesh.nodes, float)[mesh.tets[:, :4]]
            vol = np.abs(np.linalg.det(X[:, 1:] - X[:, :1])) / 6.0
            W = float((element_materials(st, mesh)["rho"] * vol).sum()) * 1000.0 * ld.value
            F, total = F + W * d, total + abs(W)
            direct += abs(W) * sum(float((vol * np.isin(mesh.tets[:, :4], v).mean(1)).sum() / vol.sum())
                                   for i, v in held.items() if d[i])
        elif ld.kind in MECH_LOADS:
            return None, 0.0, 0.0
    return F, total, direct


def swing(hist, dt):
    """(period s, steps per period) of the strongest vibration in a displacement history solved with Newmark's average
    acceleration, or None. The scheme stretches a period T to T x / arctan(x), x = pi dt / T, at any step: the stretched one
    is read off the history's spectrum and turned back, so a step far too long is recognised too."""
    h = np.asarray(hist, float)
    if h.ndim != 2 or len(h) < 9:
        return None
    y = h[:, int(np.argmax(np.ptp(h, axis=0)))]
    k = np.arange(len(y))
    y = (y - np.polyval(np.polyfit(k, y, 1), k)) * np.hanning(len(y))
    S = np.abs(np.fft.rfft(y, 8 * len(y)))
    f = np.fft.rfftfreq(8 * len(y))                           # cycles per step, 0 to 0.5
    S[f * len(y) < 1.5] = 0.0                                 # less than 1.5 swings in the record: not a swing
    i = int(np.argmax(S))
    if not S[i] > 0 or f[i] <= 0:
        return None
    x = math.tan(math.pi * min(f[i], 0.4999))
    return math.pi * dt / x, math.pi / x


def remarks(st, mesh, results) -> list:
    """What the numbers do not say by themselves: [(level, sentence)]; level "stop" (they cannot be true), "warn" (this kind
    of study does not cover them) or "note". st: the study as it was solved."""
    st, stop, warn, note = _as_solved(st), [], [], []
    t = _analysis(st)
    rs = [r for r in results or [] if r is not None]
    if not rs or mesh is None:
        return []
    broken = sorted({r.solver.split(" ")[0] for r in rs for x in (r.disp, r.temp, r.vm, r.reaction)
                     if x is not None and not np.all(np.isfinite(np.asarray(x, float)))})
    if broken:
        return [("stop", f"{_and(broken)} returned values that are not numbers: the set-up has no solution. Check the "
                         "fixtures, the loads and the material.")]
    for add in (_say_movement, _say_strength, _say_supports, _say_vibration, _say_temperature):
        add(st, t, mesh, rs, stop, warn, note)
    if st.type in SOLID and not getattr(mesh, "is_hex", False) and len(mesh.tets) and not mesh.quadratic:
        what = {"frequency": "the frequencies come out too high", "buckling": "the buckling load comes out too high"}.get(
            t, "deflection and stress come out too small")
        say = f"4-node elements make a part that bends too stiff: {what} (by 2 to 14 % in this program's own beam tests). "
        if st.type == "contact":
            note.append(say + "Contact is solved with them only: use small elements, several through every wall that bends.")
        else:
            warn.append(say + "Tick 'High quality' (Mesh) before you use the numbers.")
    return [(lv, x) for lv, say in (("stop", stop), ("warn", warn), ("note", note)) for x in dict.fromkeys(say)]


def _say_movement(st, t, mesh, rs, stop, warn, note):
    if t not in SOLID + ("piezo",):
        return
    size, u = _size(mesh), max([m for m in (_moved(st, r) for r in rs) if m is not None], default=None)
    if u is None or (t == "dynamic" and _motions(st, mesh)):  # (a loose part flies away: said before the run)
        return
    follows = t == "nonlinear" and (st.nlgeom or bool(st.hyper))       # large movements are part of the solution
    if u >= size and not follows:
        stop.append(f"The part would move by {_n(u)} mm, more than its own size ({_n(size)} mm). That cannot be. Usually "
                    "the part is not really held, or a load, a length or the stiffness is in the wrong unit.")
    elif u >= size:
        warn.append(f"The part moves by {_n(u)} mm, more than its own size ({_n(size)} mm). Check that it is held and that "
                    "the load is right.")
    elif u >= LARGE * size and not follows:
        warn.append(f"The part moves by {_n(u)} mm, {100 * u / size:.0f} % of its size. This study takes movements as "
                    "small, up to about 10 %. " + ("Switch on 'Large deflection' (Nonlinear)." if t == "nonlinear" else
                                                   "Use a Nonlinear study with 'Large deflection' for the true shape and "
                                                   "stress."))
    elif u == 0 and t in LOADED + ("fatigue",):
        stop.append("Nothing moved at all. The loads do not reach the part: they push on held faces, or are 0.")
    for p in pairs(st, mesh) if t == "contact" else []:
        if p["gap"] > 2 * u:
            warn.append(f"The faces of contact pair {p['no']} never met: they are {p['gap']:.3g} mm apart, and nothing moves "
                        f"more than {_n(u)} mm.")


def _say_strength(st, t, mesh, rs, stop, warn, note):
    used = materials_used(st, mesh)
    if t == "nonlinear" and st.plastic and not st.hyper:
        pe = max([float(np.max(r.peeq)) for r in rs if r.peeq is not None], default=0.0)
        tear, neck = _val(st.material, "fail_strain"), _val(st.material, "eps_u")
        if tear and pe >= tear:
            stop.append(f"The metal is stretched by {100 * pe:.3g} % where it is stretched most. {_mat(st.material)} tears "
                        f"at about {100 * tear:.3g} %: the part would be broken.")
        elif neck and pe >= neck:
            warn.append(f"The metal is stretched by {100 * pe:.3g} % where it is stretched most. {_mat(st.material)} begins "
                        f"to neck at about {100 * neck:.3g} %: from there on it tears, which this study does not show.")
        return
    if t not in ("static", "contact", "thermal_stress", "dynamic", "harmonic", "shock", "nonlinear") or _replaced(st) or \
            st.crack:                                         # (fatigue, creep, composites and cracks say it themselves)
        return
    sy, worst = _strength(st, mesh), None
    for r in rs:
        vm = _stress(st, mesh, r)
        if vm is not None:
            q = np.where(sy > 0, vm / np.where(sy > 0, sy, 1.0), 0.0)
            if worst is None or (q.max(), vm.max()) > worst[:2]:
                worst = (float(q.max()), float(vm.max()), q)
    if worst is None:
        return
    k, top, q = worst                                         # share of the yield strength used, largest stress
    s, E = float(sy[int(np.argmax(q))]), 1000.0 * max(_val(m, "E") for m in used)
    m = next((x for x in used if _val(x, "yield_mpa") == s), st.material)
    if k > 1 and (k >= 10 or _share_above(mesh, q) > 0.5) or (E > 0 and top > IDEAL * E):
        stop.append((f"The stress reaches {_n(k * s)} MPa; {_mat(m)} yields at {_n(s)} MPa." if s > 0 else
                     f"The stress reaches {_n(top)} MPa, which no material carries.") +
                    " A part cannot get there: it would have bent or broken long before. Check the size and the unit of "
                    "the load.")
    elif k > 1:
        warn.append(f"The stress reaches {_n(k * s)} MPa, above the yield strength of {_mat(m)} ({_n(s)} MPa). There the "
                    "part is bent for good, and this study, which knows no yielding, is no longer right. Look where the "
                    "peak is: at a sharp inner corner or at the edge of a support the number only grows with a finer mesh.")
    elif s > 0 and k > 0:
        note.append(f"Factor of safety on yield: {1 / k:.3g} (yield strength of {_mat(m)}, {_n(s)} MPa, over the largest "
                    f"stress, {_n(k * s)} MPa). Breaking by fatigue and buckling are studies of their own.")
    lack = [x for x in used if not _val(x, "yield_mpa")]
    if lack:
        uts = [f"{_mat(x)} breaks at about {_n(_val(x, 'uts_mpa'))} MPa" for x in lack if _val(x, "uts_mpa")]
        over = any(0 < _val(x, "uts_mpa") < top for x in lack)
        (warn if over else note).append(
            f"The yield strength of {_and(_mat(x) for x in lack)} is not known: whether the part holds is not checked. " +
            (f"{_and(uts)}; the largest stress is {_n(top)} MPa." if uts else "Enter it (Apply Material)."))


def _say_supports(st, t, mesh, rs, stop, warn, note):
    """Do the supports carry the loads? (not with a pressure that turns with the part)"""
    turns = t == "nonlinear" and (st.nlgeom or bool(st.hyper)) and any(ld.kind == "pressure" for ld in st.loads)
    if st.type not in ("static", "nonlinear", "contact", "thermal_stress") or turns or getattr(mesh, "is_hex", False):
        return
    F, total, direct = applied(st, mesh)
    for r in rs if F is not None and total > 0 else []:
        R = None if r.reaction is None else np.asarray(r.reaction, float)
        if R is not None and min(np.linalg.norm(R + F), np.linalg.norm(R - F)) > 0.05 * total + direct:
            stop.append(f"{r.solver.split(' ')[0]}: the supports carry {_n(np.linalg.norm(R))} N, but the loads add up to "
                        f"{_n(np.linalg.norm(F))} N. A part of the load got lost. Check that the part is held.")


def _say_vibration(st, t, mesh, rs, stop, warn, note):
    used = materials_used(st, mesh)
    if t == "frequency" and all(_val(m, "density") > 0 and _val(m, "E") > 0 for m in used):
        v = 1000.0 * min(math.sqrt(_val(m, "E") * 1e9 / _val(m, "density")) for m in used)             # mm/s
        low = min([float(r.freqs[0]) for r in rs if r.freqs], default=None)
        if low is not None and not low > 1e-5 * v / _size(mesh):
            stop.append("The first natural frequency is 0 Hz. " + (
                "Under these loads the part has lost its stiffness: it buckles." if st.prestress else
                "The part is not fully held: it moves as a whole."))
    if t == "buckling":
        f = min([float(r.factors[0]) for r in rs if r.factors], default=None)
        if f is not None and 0 <= f < 1:
            stop.append(f"The part buckles at {_n(f)} times the loads you entered: it does not carry them.")
        elif f is not None and f >= 1:
            note.append(f"A perfectly straight part would buckle at {_n(f)} times the loads. Real parts are never perfect "
                        "and buckle earlier, and this study does not check whether the part yields first.")
    if t != "dynamic":
        return
    dt = st.t_end / max(int(st.n_steps), 1)
    hs = [np.asarray(r.hist_u, float) for r in rs if r.hist_u is not None and len(r.hist_u) > 9]
    sw = [w for w in (swing(h, dt) for h in hs) if w]
    if sw and min(n for _T, n in sw) < 10:
        T = min(sw, key=lambda w: w[1])[0]
        warn.append(f"The part swings once in {T * 1e3:.3g} ms, and one time step is {dt * 1e3:.3g} ms: too coarse, peaks are "
                    f"missed. Use {math.ceil(STEPS * st.t_end / T):,} time steps or more (Dynamics).")
    for h in hs:
        a = np.linalg.norm(h, axis=1)
        k = int(0.8 * len(a))
        if a[k:].max() > 1.02 * a[:k].max():
            warn.append("The movement is still growing when the run ends: the largest value may be yet to come. Use a "
                        "longer duration (Dynamics).")
            break


def _say_temperature(st, t, mesh, rs, stop, warn, note):
    T = [np.asarray(x, float) for r in rs for x in (r.temp, r.frames if t == "thermal" else None) if x is not None]
    if t not in ("thermal", "thermal_stress") or not T:
        return
    lo, hi = min(float(x.min()) for x in T), max(float(x.max()) for x in T)
    given = [ld.value for ld in st.loads if ld.kind == "temperature"] + \
        [ld.value2 for ld in st.loads if ld.kind == "convection"] + ([st.t_init] if st.transient else [])
    heat = [ld.value for ld in st.loads if ld.kind == "heat_flux"] + \
        [1.0 for ld in st.loads if ld.kind in ("current", "voltage")]
    if lo < ABS_ZERO:
        stop.append(f"The coldest place would have {_n(lo)} °C, below absolute zero ({ABS_ZERO:g} °C). Check the heat power "
                    "and the convection.")
    elif given:
        # without heat put in, no place is hotter than the hottest thing around it, and the other way round. 5 %: what the
        # 10-node elements overshoot beside a sudden change of temperature
        slack = max(0.05 * (max(given) - min(given)), 0.1)
        fix = " That cannot be: use smaller elements" + (" or longer time steps." if st.transient else ".")
        if lo < min(given) - slack and all(q >= 0 for q in heat):
            warn.append(f"The coldest place has {_n(lo)} °C, colder than anything around the part ({_n(min(given))} °C)."
                        + fix)
        if hi > max(given) + slack and all(q <= 0 for q in heat):
            warn.append(f"The hottest place has {_n(hi)} °C, hotter than anything around the part ({_n(max(given))} °C)."
                        + fix)
    Tm, how = melts(st)
    if Tm is not None and hi > Tm:
        warn.append(f"The hottest place has {_n(hi)} °C, and {_mat(st.material)} {how} at {_n(Tm)} °C. This study does not "
                    "know that" + (": tick 'latent heat' (Transient)." if t == "thermal" and how != "softens" else "."))
