"""Write OpenCourant / Radioss starter (_0000.rad) and engine (_0001.rad) decks.

Solver unit system: kg, mm, ms.
    length mm, time ms, mass kg  ->  velocity mm/ms (= m/s), accel mm/ms^2 (= 1000 m/s^2),
    force kN, stress GPa, density kg/mm^3, energy J (kN*mm).
"""
from __future__ import annotations

import math
import os

import numpy as np

from . import jc
from .materials import Material
from .model import Study
from .mesher import MeshData

G_MM_MS2 = 9.80665e-3       # standard gravity in mm/ms^2
MPA_TO_GPA = 1e-3
N_TO_KN = 1e-3
RHO_KGM3_TO_KGMM3 = 1e-9


def _i(v):
    return f"{int(v):10d}"


def _f(v):
    s = f"{float(v):20.10g}"
    if len(s) > 20:
        s = f"{float(v):20.6e}"
    return s


def _title(t):
    return (t or "untitled")[:100]


class DeckError(Exception):
    pass


class _W:
    def __init__(self):
        self.lines = []
        self._ids = {}

    def new_id(self, kind):
        self._ids[kind] = self._ids.get(kind, 0) + 1
        return self._ids[kind]

    def add(self, *ls):
        self.lines.extend(ls)

    def sep(self, title):
        self.add("#" + "-" * 99, f"#-  {title}", "#" + "-" * 99)

    def grnod(self, gid, title, nodes):
        self.add(f"/GRNOD/NODE/{gid}", _title(title))
        nodes = list(int(n) for n in nodes)
        for k in range(0, len(nodes), 10):
            self.add("".join(_i(n) for n in nodes[k:k + 10]))

    def funct(self, fid, title, pts):
        self.add(f"/FUNCT/{fid}", _title(title), "#                  X                   Y")
        for x, y in pts:
            self.add(_f(x) + _f(y))

    def text(self):
        return "\n".join(self.lines) + "\n"


def _curve_points(curve: str, rise: float, t_end: float):
    te = max(t_end, 1e-6)                  # the run's end time (ms)
    rise = max(rise, 1e-6)
    # the curve runs on past the end (the engine may step a little beyond it) - and past the rise time, or the
    # abscissa went backwards for a rise longer than the run (found 2026-12-13)
    t_end = max(te * 1.5 + 1.0, rise + 1.0)
    if curve == "constant":
        return [(0, 1), (t_end, 1)]
    if curve == "ramp":
        # full value AT the end of the run (found 2026-12-13: the ramp ended at te + 0.67 ms, so a 2 ms run reached
        # 75 % of the load or displacement)
        return [(0, 0), (te, 1), (t_end, 1)]
    if curve == "ramp_hold":
        return [(0, 0), (rise, 1), (t_end, 1)]
    if curve == "half_sine":
        n = 24
        pts = [(rise * k / n, math.sin(math.pi * k / n)) for k in range(n + 1)]
        pts[-1] = (rise, 0.0)
        pts.append((t_end, 0.0))
        return pts
    raise DeckError(f"unknown time curve {curve}")


def _unit(v):
    v = np.asarray(v, float)
    n = np.linalg.norm(v)
    if n < 1e-12:
        raise DeckError("A direction vector is zero")
    return v / n


def published_sets(m: Material):
    """(full Johnson-Cook set or None, published failure set or None) that apply to m. A published set is used only
    while the material is the library one: edited strength values (A, E, density) mean the user's own hardening,
    and an edited failure strain means the user's constant failure strain (found 2026-12-13: a published set was
    used whenever the NAME matched, so edits did nothing). A failure strain > 0 switches failure on; for a material
    whose library failure strain is 0 (the published Johnson-Cook entries) that switches on its published D1-D5."""
    from . import materials as _mats
    full = jc.full_set(m.name)
    lib0 = _mats.LIBRARY.get(m.name)

    def same(a, b):
        return abs(float(a) - float(b)) <= 1e-6 * max(1.0, abs(float(b)))
    if full and not (same(m.yield_mpa, full["A"]) and same(m.E, full["E"]) and same(m.density, full["rho"])
                     # the hardening shown (tensile strength, uniform elongation) unchanged too (found 2026-12-13)
                     and (lib0 is None or (same(m.uts_mpa, lib0.uts_mpa) and same(m.eps_u, lib0.eps_u)))):
        full = None
    fail = jc.fail_set(m.name) if m.fail_strain > 0 else None
    lib = _mats.LIBRARY.get(m.name)
    if fail and lib is not None and lib.fail_strain > 0 and abs(m.fail_strain - lib.fail_strain) > 1e-9:
        fail = None
    if fail and m.name in jc.FULL and full is None:
        fail = None                       # its D1-D5 belong to the published strength, not to edited values
    return full, fail


def _mat_cards(w: _W, mid: int, m: Material, brittle=True, raw=None):
    rho = m.density * RHO_KGM3_TO_KGMM3
    if m.yield_mpa <= 0:
        w.add(f"/MAT/ELAST/{mid}", _title(m.name),
              "#              RHO_I               RHO_0", _f(rho) + _f(0),
              "#                  E                  Nu", _f(m.E) + _f(m.nu))
        bs = jc.brittle_strength(m.name, raw or m.to_dict()) if brittle else None
        if bs:
            _brittle_cards(w, mid, bs[0])
        return
    full, fail_pub = published_sets(m)
    if full:
        # a published Johnson-Cook set: its own hardening, strain-rate term (on the plastic strain rate, flagVP = 1,
        # as Johnson & Cook define it) and thermal softening with adiabatic heating (rho cp in J/(mm^3 K))
        A, B, n = full["A"], full["B"], full["n"]
        c, eps0, vp = full["C"], full["eps0"] * 1e-3, 1                          # 1/s -> 1/ms
        mt, t_melt, rcp, t_r = full["m"], full["T_melt"], full["rho"] * full["cp"] * 1e-9, full["T_room"]
        eps_max = 1e30          # failure is the /FAIL card below: law 2's own limit would only zero a solid's shear
        w.add(f"/MAT/PLAS_JOHNS/{mid}", _title(m.name),
              "#              RHO_I", _f(rho) + _f(0),
              "#                  E                  Nu     Iflag    flagVP", _f(m.E) + _f(m.nu) + _i(0) + _i(vp),
              "#                  a                   b                   n           EPS_p_max            SIG_max0",
              _f(A * MPA_TO_GPA) + _f(B * MPA_TO_GPA) + _f(n) + _f(eps_max) + _f(0),
              "#                  c           EPS_DOT_0       ICC   Fsmooth               F_cut               Chard",
              _f(c) + _f(eps0) + _i(0) + _i(0) + _f(0) + _f(0),
              "#                  m              T_melt              rhoC_p                 T_r",
              _f(mt) + _f(t_melt) + _f(rcp) + _f(t_r))
    else:
        # the material's own three numbers: the hardening curve through them, point by point, without rate or
        # temperature terms (hardening.py; 2026-12-25: it was law 2 with a fit that did not give the numbers back)
        fid = HARDENING_ID + mid
        w.add(f"/MAT/LAW36/{mid}", _title(m.name),
              "#              RHO_I", _f(rho),
              "#                  E                  Nu           Eps_p_max               Eps_t               Eps_m",
              _f(m.E) + _f(m.nu) + _f(0) + _f(0) + _f(0),
              "#  N_funct  F_smooth              C_hard               F_cut               Eps_f                  VP",
              _i(1) + _i(0) + _f(0) + _f(0) + _f(0) + " " * 10 + _i(0),
              "#  fct_IDp              Fscale   Fct_IDE                EInf                  CE",
              _i(0) + _f(0) + _i(0) + _f(0) + _f(0),
              "# func_ID1", _i(fid), "#           Fscale_1", _f(MPA_TO_GPA), "#          Eps_dot_1", _f(0))
        w.funct(fid, f"hardening of {m.name}: true stress (MPa) over plastic strain", m.hardening().table())
    if m.fail_strain > 0:
        _fail_cards(w, mid, m.fail_strain, fail_pub)


DEBRIS_ID = 100000           # body part k: debris part / SPH property / material DEBRIS_ID + k, solid property
                             # 2 DEBRIS_ID + k (review 2026-12-24: it was 100 - from 101 bodies on, body ids met the
                             # debris ids; results written before then carry 100 + k, results.Frames.debris reads both)
DEBRIS_ID_OLD = 100
HARDENING_ID = 500000        # /FUNCT of material k's hardening curve: HARDENING_ID + k (the loads' curves count from 1)


STANDARD_PROP = 2            # property of the bodies that keep the standard element although "High-accuracy" is chosen
BRITTLE_STANDARD = True      # (False only to examine the other element: tests/bench_brittle.py)


def is_brittle(body) -> bool:
    """Does this body break at a largest principal stress (and never yield)?"""
    m = body.material
    return float(m.get("yield_mpa") or 0.0) <= 0.0 and jc.brittle_strength(m.get("name", ""), m) is not None


def high_accuracy(study: Study, body) -> bool:
    """Does this body get the high-accuracy element (rotations, 4 integration points)? Not a brittle one: its
    stress scatters from element to element (10.5 to 39.5 MPa in a cube pulled evenly to 32.4), and a brittle body breaks at
    the first peak. A glass cube pulled evenly broke at
    35.1 instead of 45 MPa, a bent bar at 0.81 of the exact pressure on every mesh; the standard element breaks at 44.9
    MPa and comes within 7 % in the bar (tests/bench_brittle.py, 2026-12-28)."""
    return bool(study.mesh.quadratic) and not (BRITTLE_STANDARD and is_brittle(body))


def element_kinds(study: Study) -> set:
    """{True, False}: which elements (high-accuracy or not) the bodies of the study get."""
    return {high_accuracy(study, b) for b in study.bodies if b.include} or {bool(study.mesh.quadratic)}


def _solid_prop(w: _W, pid: int, quadratic: bool, ndir: int = 0, sph_part: int = 0):
    """Solid property: TETRA4 with nodal pressure (Itetra4 3) or 6-dof / 4-point (1); with Ndir / sphpartID a failed
    element turns into SPH particles of that part (Sol2SPH)."""
    w.add(f"/PROP/SOLID/{pid}", "tetra4_nodal_pressure" if pid in (1, STANDARD_PROP) else f"tetra4_with_debris_{pid}",
          "#   Isolid    Ismstr      Iale     Icpre  Itetra10     Inpts   Itetra4    Iframe                  dn",
          _i(0) + _i(0) + _i(0) + _i(0) + _i(0) + _i(0) + _i(1 if quadratic else 3) + _i(0) + _f(0),
          "#                 qa                  qb                   h              Lambda                  Mu",
          _f(0) + _f(0) + _f(0) + _f(0) + _f(0),
          "#         deltaT_min            vdef_min            vdef_max             ASP_max             COL_min",
          _f(0) + _f(0) + _f(0) + _f(0) + _f(0),
          "#     Ndir sphpartID  Icontrol", _i(ndir) + _i(sph_part) + _i(0))


def _brittle_cards(w: _W, mid: int, sigma_t_mpa: float):
    """Brittle fracture: a solid is deleted when its largest principal stress reaches the tensile strength
    (/FAIL/GENE1 SigP1_max, one condition, one integration point) - checked by tests/bench_brittle.py."""
    z = _f(0)
    w.add(f"/FAIL/GENE1/{mid}",
          "#               Pmin                Pmax           SigP1_max            Time_max               dtmin",
          z + z + _f(sigma_t_mpa * MPA_TO_GPA) + z + z,
          "# fct_IDsm                    Eps_dot_sm             Sig_max                Sigr                   K",
          _i(0) + " " * 10 + z + z + z + z,
          "# fct_IDps                    Eps_dot_ps             Eps_max             Eps_eff             Eps_vol",
          _i(0) + " " * 10 + z + z + z + z,
          "#            Eps_min               Eps_s fct_IDg12 fct_IDg13 fct_IDe1c",
          z + z + _i(0) + _i(0) + _i(0),
          "#tab_IDfld      Itab         Eps_dot_fld     Nstep   Ismooth   Istrain                      Thinning",
          _i(0) + _i(0) + z + _i(0) + _i(0) + _i(0) + " " * 10 + z,
          "#            Volfrac          Pthickfail       NCS                      Temp_max                      FAILIP",
          z + z + _i(1) + " " * 10 + z + _i(1),
          "# fct_IDel                     Fscale_el              El_ref",
          _i(0) + " " * 10 + z + z)


def _fail_cards(w: _W, mid: int, eps_f: float, published=None):
    """Erosion: a solid is deleted when its damage sum(d eps_p / eps_f) reaches 1 (IFAIL_SO = 1).
    published = (D1..D5, reference strain rate 1/s, source): the stress-state dependent Johnson-Cook failure strain
    of that published set (impactstudio/jc.py), with the original model's spall floor (eps_f at sigma* = 1.5) as
    EPSF_MIN. Otherwise a constant failure strain eps_f (D1 = eps_f, D2..D5 = 0), the rule of LS-DYNA MAT_024 FAIL
    and of Ansys Explicit plastic-strain failure with erosion. Law 2's own EPS_p_max would only zero the solid's
    deviatoric stress and leave it in the mesh, where it is crushed flat and the time step collapses (seen
    2026-12-10: a PLA block at 60 m/s stalled at dt 6e-20 ms)."""
    if published:
        D, eps0_s, _src = published
        d, eps0, fmin = tuple(D), eps0_s * 1e-3, jc.epsf_min(D)                 # 1/s -> 1/ms
    else:
        d, eps0, fmin = (eps_f, 0.0, 0.0, 0.0, 0.0), 0.0, 0.0
    w.add(f"/FAIL/JOHNSON/{mid}",
          "#                 D1                  D2                  D3                  D4                  D5",
          "".join(_f(x) for x in d),
          "#      EPSILON_DOT_0  IFAIL_SH  IFAIL_SO            EPSF_MIN                DADV               IXFEM",
          _f(eps0) + _i(0) + _i(1) + _f(fmin) + _f(0) + " " * 10 + _i(0),
          "#FAILIP", _i(1))


def _area_weights(mesh: MeshData, faces):
    """Lumped nodal area of the selected faces (sums to the face area)."""
    t = mesh.face_tris(faces)
    p = mesh.nodes
    a = 0.5 * np.linalg.norm(np.cross(p[t[:, 1]] - p[t[:, 0]], p[t[:, 2]] - p[t[:, 0]]), axis=1)
    w = np.zeros(len(p))
    for k in range(3):
        np.add.at(w, t[:, k], a / 3.0)
    nodes = np.nonzero(w)[0]
    return nodes, w[nodes]


def _face_normal(mesh: MeshData, faces):
    t = mesh.face_tris(faces)
    p = mesh.nodes
    n = np.cross(p[t[:, 1]] - p[t[:, 0]], p[t[:, 2]] - p[t[:, 0]]).sum(axis=0)
    return _unit(n)


def flat_code(axis: int, rotations: bool) -> str:
    """/BCS code of a flat face whose normal is `axis` and which slides without friction: that direction is held. With the
    high-accuracy element (its nodes can rotate) also the two rotations that would tilt the face: they are zero there, as the
    face stays flat and carries no shear. Left free, an even pull twisted the nodes of the face, and the stress of the elements
    scattered from 10.5 to 39.5 MPa around 32.4 (tests/bench_brittle.py, 2026-12-28)."""
    hold = "".join("1" if a == axis else "0" for a in range(3))
    return hold + " " + ("".join("0" if a == axis else "1" for a in range(3)) if rotations else "000")


def roller_axes(mesh: MeshData, faces, name="") -> dict:
    """{axis 0..2: [faces]} of a Roller/Slider: each face holds the direction normal to it, which must be X, Y or Z
    (review 2026-12-24: the normals of all its faces were summed - two opposite faces cancelled to "a direction vector
    is zero", a face normal to X with one normal to Y was refused). The axis comes from |n| of the face's triangles,
    so it does not depend on their orientation."""
    out = {}
    p = mesh.nodes
    for f in faces:
        t = mesh.face_tris([f])
        if not len(t):
            continue
        n = np.cross(p[t[:, 1]] - p[t[:, 0]], p[t[:, 2]] - p[t[:, 0]])
        a = float(np.linalg.norm(n, axis=1).sum())
        if a <= 0:
            continue
        nn = np.abs(n).sum(axis=0) / a                  # area-weighted |normal| (a flat face: its normal, unsigned)
        ax = int(np.argmax(nn))
        if nn[ax] < math.cos(math.radians(2.0)):
            raise DeckError(f"Roller/Slider '{name}': a face is not normal to X, Y or Z (its normal is "
                            f"{np.round(nn, 3).tolist()}, sign aside). Use Fixed instead, or select only flat faces "
                            "normal to an axis.")
        out.setdefault(ax, []).append(int(f))
    return out


def resolve_drop(study: Study, mesh: MeshData):
    """Floor plane, impact speed (m/s) and the unit gravity vector for a drop test."""
    d = study.drop
    g = _unit(d.gravity_dir)
    sel = np.isin(mesh.tet_body, active_bodies(study, mesh))
    used = np.unique(mesh.tets[sel].ravel())
    lowest = mesh.nodes[used][np.argmax(mesh.nodes[used] @ g)]
    if d.use_velocity:
        v = d.impact_velocity
    else:
        fall = float(d.height_mm)
        if getattr(d, "height_from", "lowest") == "centroid":
            # the height is the centroid's: the lowest point falls by that minus the centroid-to-lowest distance
            T = mesh.tets[sel][:, :4]
            X = mesh.nodes[T]
            vol = np.abs(np.einsum("ij,ij->i", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6.0
            cen = (X.mean(axis=1) * vol[:, None]).sum(axis=0) / vol.sum()
            fall -= float((lowest - cen) @ g)
            if fall < 0:
                raise DeckError(f"Drop height {d.height_mm:g} mm measured from the centroid is less than the "
                                f"centroid's height above the lowest point ({float((lowest - cen) @ g):.4g} mm) - "
                                "the part would already be through the floor.")
        v = math.sqrt(2 * 9.80665 * fall / 1000.0)
    gap = max(d.gap_mm, 0.0) + 0.01
    point = lowest + g * gap
    # the part starts `gap` above the target and falls that bit under gravity too: it starts slower by exactly that,
    # so it HITS at v (found 2026-12-13: it hit at sqrt(2 g (h + gap)) - +4.9 % for 100 mm with a 10 mm gap)
    if d.use_velocity and v * v < 2.0 * 9.80665 * gap / 1000.0:
        # what the user can change: the speed (review 2026-12-24: "make the gap smaller" - there is no gap control in
        # the window, and the 0.01 mm the part always starts above the target set the limit, so 0 m/s got it too)
        vmin = math.sqrt(2.0 * 9.80665 * gap / 1000.0)
        raise DeckError(f"An impact speed of {v:g} m/s is too low: the part starts {gap:.3g} mm above the target and "
                        f"falling that far already gives it {vmin:.3g} m/s. Enter at least "
                        f"{math.ceil(vmin * 1000) / 1000:.3f} m/s (Drop Test Setup > Velocity at impact), or give a "
                        "drop height instead.")
    v = math.sqrt(max(v * v - 2.0 * 9.80665 * gap / 1000.0, 0.0))
    return point, -g, v, g


def check_floor(study: Study, mesh: MeshData, used, point, normal):
    """Refuse a rigid floor that cuts through a part at the start (2026-12-25: such a study ran; the nodes behind the
    floor were stopped or thrown back in the first step and the result meant nothing)."""
    deep = float((np.asarray(point, float) - mesh.nodes[used]).dot(normal).max())
    if deep > 0.05 * study.mesh.size_mm:
        raise DeckError(f"The rigid floor cuts through the part: its lowest point lies {deep:.4g} mm behind the floor "
                        "at the start. Use \"Place under lowest point\" (Initial Velocity & Rigid Floor), or turn the "
                        "floor's normal to the side the part is on.")


def drop_fall_ms(study: Study, mesh: MeshData):
    """Time (ms) the part needs to fall across the start gap: (v_impact - v_start) / g (found 2026-12-13: gap / v of
    the start speed - unbounded when the part starts at rest)."""
    v0 = resolve_drop(study, mesh)[2]
    gap = max(study.drop.gap_mm, 0.0) + 0.01
    v_imp = math.sqrt(v0 * v0 + 2.0 * 9.80665 * gap / 1000.0)
    return (v_imp - v0) / 9.80665 * 1000.0


def active_bodies(study: Study, mesh: MeshData):
    tags = [b.tag for b in study.bodies if b.include and b.tag in mesh.bodies]
    if not tags:
        raise DeckError("No bodies are included in the study")
    return tags


# ------------------------------------------------------------- time step
DT_CAL = 0.951            # solver tet4 time step = DT_CAL * min altitude / dilatational wave speed
                          # (matched to the starter's element time-step listing, 4 elements, 0.0 %)
MAX_ADDED_MASS = 0.005    # automatic mass scaling may add at most 0.5 % of the model mass


DT_DELETE = 100.0     # a solid whose time step falls to 1/DT_DELETE of the model's starting step is deleted


def element_timesteps(study: Study, mesh: MeshData):
    """Per-element stable time step (ms), element mass (kg) and centroid for the active bodies."""
    bodies = active_bodies(study, mesh)
    keep = np.isin(mesh.tet_body, bodies)
    T, tb = mesh.tets[keep], mesh.tet_body[keep]
    P = mesh.nodes[T]
    a, b, c, d = P[:, 0], P[:, 1], P[:, 2], P[:, 3]
    V = np.abs(np.einsum("ij,ij->i", b - a, np.cross(c - a, d - a))) / 6.0
    A = np.stack([0.5 * np.linalg.norm(np.cross(q - p, r - p), axis=1)
                  for p, q, r in ((b, c, d), (a, c, d), (a, b, d), (a, b, c))], 1)
    h = 3.0 * V / np.maximum(A.max(1), 1e-300)
    setup = {s.tag: s for s in study.bodies}
    cw = np.zeros(len(T))
    rho = np.zeros(len(T))
    for tag in np.unique(tb):
        m = setup[int(tag)].material
        E, nu, r = m["E"] * 1e9, m["nu"], m["density"]
        M = E * (1 - nu) / ((1 + nu) * (1 - 2 * nu))
        sel = tb == tag
        cw[sel] = np.sqrt(M / r)          # m/s == mm/ms
        rho[sel] = r * 1e-9               # kg/mm^3
    return DT_CAL * h / cw, rho * V, P.mean(1)


def element_masses(study: Study, mesh: MeshData):
    """Mass (kg) of every element in the order of the deck's element numbers 1, 2, ... (body by body)."""
    bodies = active_bodies(study, mesh)
    m, tb = element_timesteps(study, mesh)[1], mesh.tet_body[np.isin(mesh.tet_body, bodies)]
    return np.concatenate([m[tb == b] for b in bodies])


def timestep_plan(study: Study, mesh: MeshData) -> dict:
    """Natural time step, the time step the run uses and the cycle count.

    Automatic target: the largest time step whose added mass (sum m_e((dt_t/dt_e)^2 - 1) over the
    elements below it) stays within MAX_ADDED_MASS, never above the 2nd-percentile
    element (bulk of the model is never scaled). Scaling only switches on when it gains
    at least 1.5x.

    The step used is the one write() applies (review 2026-12-24: the plan always assumed automatic scaling - with it
    switched off, or a manual minimum time step, the run dialog still claimed it and the cycle count and the long-run
    warning used the scaled step): a manual minimum time step (run.mass_scaling_dt_ms > 0: the solver never steps
    below it), else the automatic target when run.auto_mass_scaling is on and it gains, else the natural step.
    "dt_min" is the element time step write() holds the model to (0: none), "mode" "manual", "auto" or "off".
    "added_mass_frac" is an upper bound: the solver scales nodes (/DT/NODA/CST), whose own step is longer than their
    elements' (tests/bench_impact_ref.py scaling: 6.0 % added where 10 % was planned, 2026-12-25).
    """
    dt, m, cen = element_timesteps(study, mesh)
    o = np.argsort(dt)
    dts, ms = dt[o], m[o]
    total = ms.sum()
    cap = float(np.percentile(dts, 2.0))
    # added(dt_t) for dt_t = dts[k]: sum_{i<k} m_i (dt_t^2/dt_i^2 - 1)
    w = np.cumsum(ms / dts ** 2)
    msum = np.cumsum(ms)
    k = np.arange(1, len(dts))
    added = dts[k] ** 2 * w[k - 1] - msum[k - 1]
    ok = (added <= MAX_ADDED_MASS * total) & (dts[k] <= cap)
    target = float(dts[k][ok].max()) if ok.any() else float(dts[0])
    gains = target > 1.5 * dts[0]
    run = study.run
    manual = float(getattr(run, "mass_scaling_dt_ms", 0.0) or 0.0)
    if manual > 0:
        # the solver's time step is 0.9 x the element step: never below `manual` means an element step of manual / 0.9
        mode, dt_min = "manual", manual / 0.9
    elif getattr(run, "auto_mass_scaling", True) and gains:
        mode, dt_min = "auto", target
    else:
        mode, dt_min = "off", 0.0
    target = max(dt_min, float(dts[0]))
    scaled = target > float(dts[0])                    # mass is added
    below = dts < target
    add = float((ms[below] * (target ** 2 / dts[below] ** 2 - 1)).sum()) if scaled else 0.0
    eff = 0.9 * target
    t_end = study.run.end_time_ms
    if study.type == "drop":
        try:
            t_end = float(study.drop.time_after_impact_ms) + drop_fall_ms(study, mesh)
        except Exception:
            pass
    return {"dt_natural": float(dts[0]) * 0.9, "dt_target": target, "dt_run": eff, "scaled": bool(scaled),
            "dt_min": float(dt_min), "mode": mode, "dt_manual": manual,
            "added_mass_frac": add / total if total else 0.0, "n_scaled": int(below.sum()) if scaled else 0,
            "cycles": int(np.ceil(t_end / eff)), "cycles_natural": int(np.ceil(t_end / (0.9 * dts[0]))),
            "worst_point": cen[o[0]].tolist(), "n_elements": int(len(dt)), "t_end": float(t_end)}


def step_for_mass(study: Study, mesh: MeshData, share: float) -> float:
    """The manual minimum time step (ms) that adds `share` of the model's mass."""
    dt, m, _c = element_timesteps(study, mesh)

    def added(d):
        b = dt < d
        return float((m[b] * (d ** 2 / dt[b] ** 2 - 1.0)).sum()) / float(m.sum())
    lo, hi = float(dt.min()), float(dt.min())
    while added(hi) < share:
        hi *= 2.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if added(mid) < share else (lo, mid)
    return 0.9 * lo


def write(study: Study, mesh: MeshData, workdir: str, job: str = "model"):
    if len(mesh.tets) == 0:
        raise DeckError("Create the mesh first (Mesh > Create Mesh)")
    os.makedirs(workdir, exist_ok=True)
    w = _W()
    run = study.run
    t_end = float(run.end_time_ms)
    if study.type == "drop":
        t_end = float(study.drop.time_after_impact_ms) + drop_fall_ms(study, mesh)
    if t_end <= 0:
        raise DeckError("End time must be positive")

    bodies = active_bodies(study, mesh)
    setup = {b.tag: b for b in study.bodies}
    keep = np.isin(mesh.tet_body, bodies)
    tets = mesh.tets[keep]
    tet_body = mesh.tet_body[keep]
    used = np.unique(tets.ravel())
    used_set = set(int(u) for u in used)

    def nid(i):  # 0-based mesh row -> deck node id
        return int(i) + 1

    w.add("#RADIOSS STARTER", f"# generated by ImpactStudio - study '{study.name}'",
          "/BEGIN", job, "      2026         0",
          "                  kg                  mm                  ms",
          "                  kg                  mm                  ms")
    w.add("/TITLE", _title(study.name))

    # ---------------------------------------------------------------- nodes
    w.sep("NODES")
    w.add("/NODE")
    P = mesh.nodes
    for i in used:
        w.add(_i(nid(i)) + _f(P[i, 0]) + _f(P[i, 1]) + _f(P[i, 2]))

    # ------------------------------------------------- materials, parts, elements
    w.sep("PROPERTY")
    _solid_prop(w, 1, study.mesh.quadratic)
    if study.mesh.quadratic and not all(high_accuracy(study, setup[b]) for b in bodies):
        _solid_prop(w, STANDARD_PROP, False)
    w.sep("MATERIALS / PARTS")
    part_of = {}
    breaks_of = {}
    debris_parts = []
    eid = 0
    for k, b in enumerate(bodies, start=1):
        bs = setup[b]
        m = Material.from_dict(bs.material)
        _mat_cards(w, k, m, raw=bs.material)
        prop = 1 if high_accuracy(study, bs) or not study.mesh.quadratic else STANDARD_PROP
        breaks = (m.fail_strain > 0 and m.yield_mpa > 0) or (m.yield_mpa <= 0 and
                                                             jc.brittle_strength(m.name, bs.material) is not None)
        breaks_of[b] = breaks
        if getattr(study.run, "debris", True) and breaks:
            # debris: each element that fails turns into one particle with its mass and speed (Sol2SPH, Ndir 1),
            # in a debris part of its own whose material is the same without the failure card (a particle inherits
            # the element's damage and would fail at once). Checked 2026-12-10: TETRA4 parents are accepted.
            prop, dp = 2 * DEBRIS_ID + k, DEBRIS_ID + k          # property ids share one namespace
            _solid_prop(w, prop, high_accuracy(study, bs), ndir=1, sph_part=dp)
            w.add(f"/PROP/SPH/{dp}", _title(f"debris_{bs.name}"),
                  "#                 Mp                  qa                  qb            Alpha_cs   skew_ID",
                  _f(0) + _f(0) + _f(0) + _f(0) + _i(0),
                  "#    Order                   h             Xi_Stab", _i(0) + _f(0) + _f(0))
            md = Material.from_dict(dict(bs.material, fail_strain=0.0))
            _mat_cards(w, dp, md, brittle=False)
            w.add(f"/PART/{dp}", _title(f"debris of {bs.name}"), "#  prop_ID    mat_ID  subset_ID",
                  _i(dp) + _i(dp) + _i(0))
            debris_parts.append(dp)
        w.add(f"/PART/{k}", _title(bs.name), "#  prop_ID    mat_ID  subset_ID", _i(prop) + _i(k) + _i(0))
        part_of[b] = k
        w.add(f"/TETRA4/{k}")
        for t in tets[tet_body == b]:
            eid += 1
            w.add(_i(eid) + "".join(_i(nid(n)) for n in t))

    gid = 1000
    # all-nodes group (gravity, rigid wall, etc.) - the debris particles too
    gid += 1
    g_all = gid
    ids_all = [part_of[b] for b in bodies] + debris_parts
    w.add(f"/GRNOD/PART/{g_all}", "all_parts", *["".join(_i(x) for x in ids_all[j:j + 10])
                                                 for j in range(0, len(ids_all), 10)])

    funct_id = 0

    def new_funct(title, pts):
        nonlocal funct_id
        funct_id += 1
        w.funct(funct_id, title, pts)
        return funct_id

    # ---------------------------------------------------------------- fixtures
    w.sep("BOUNDARY CONDITIONS")
    dof_codes = {"fixed": "111 111", "pin_x": "100 000", "pin_y": "010 000", "pin_z": "001 000"}
    for k, fx in enumerate(study.fixtures, start=1):
        nodes = [n for n in mesh.face_nodes(fx.faces) if n in used_set]
        if not nodes:
            continue
        if fx.kind == "roller":
            # one card per direction held: each face holds its own normal (roller_axes, review 2026-12-24)
            groups = []
            for ax, fcs in sorted(roller_axes(mesh, fx.faces, fx.name or k).items()):
                ns = [n for n in mesh.face_nodes(fcs) if n in used_set]
                if ns:
                    groups.append((flat_code(ax, bool(study.mesh.quadratic)), ns))
        else:
            code = dof_codes.get(fx.kind)
            if code is None:
                raise DeckError(f"unknown fixture type {fx.kind}")
            groups = [(code, nodes)]
        for j, (code, ns) in enumerate(groups):
            gid += 1
            bid = k if j == 0 else 100000 + 10 * k + j          # a second / third direction: ids of their own
            w.add(f"/BCS/{bid}", _title(fx.name or f"fixture_{k}"), "#  Tra rot   skew_ID  grnod_ID",
                  "   " + code + _i(0) + _i(gid))
            w.grnod(gid, f"fixture_{k}" if j == 0 else f"fixture_{k}_{j}", [nid(n) for n in ns])

    # ---------------------------------------------------------------- loads
    w.sep("LOADS")
    surf_id = 0
    face_owner = {}
    for f_, b_ in getattr(mesh, "face_body", []):
        face_owner.setdefault(int(f_), set()).add(int(b_))
    act = set(int(t_) for t_ in active_bodies(study, mesh))
    for k, ld in enumerate(study.loads, start=1):
        if not ld.faces:
            continue
        if face_owner:
            off = [f_ for f_ in ld.faces if not (face_owner.get(int(f_), set()) & act)]
            if off:
                # a load on a body that is not in the study would name nodes the deck does not have (found
                # 2026-12-13: written anyway); a prescribed velocity / displacement too (review 2026-12-24: its nodes
                # were dropped and the motion silently not applied, or the starter failed on an empty group)
                raise DeckError(f"Load {ld.name or ld.kind}: {len(off)} of its faces belong to a body that is not "
                                "included in the study - remove those faces or include the body.")
        pts = _curve_points(ld.curve, ld.rise_ms, t_end)
        fid = new_funct(f"load_{k}_{ld.curve}", pts)
        name = _title(ld.name or f"load_{k}")
        if ld.kind == "pressure":
            surf_id += 1
            sid = 5000 + surf_id
            # Positive pressure must push INTO the face. Radioss /PLOAD acts along the
            # segment normal (right-hand rule on n1-n2-n3), verified by the cantilever
            # case in tests/verify_static.py, so segments are written with INWARD normals.
            w.add(f"/PLOAD/{k}", name,
                  "#  surf_ID  functIDT sensor_ID                                          Ascale_x            Fscale_y",
                  _i(sid) + _i(fid) + _i(0) + " " * 30 + _f(0) + _f(ld.value * MPA_TO_GPA))
            w.add(f"/SURF/SEG/{sid}", f"pressure_{k}")
            for j, (a, b, c) in enumerate(mesh.face_tris(ld.faces), start=1):
                w.add(_i(j) + _i(nid(a)) + _i(nid(c)) + _i(nid(b)) + _i(nid(b)))
        elif ld.kind == "force":
            d = _unit(ld.direction)
            nodes, wts = _area_weights(mesh, ld.faces)
            wts = wts / wts.sum()
            # quantise nodal weights into bins; each bin keeps its exact total
            nb = min(16, len(nodes))
            edges = np.quantile(wts, np.linspace(0, 1, nb + 1))
            bins = np.clip(np.searchsorted(edges, wts, side="right") - 1, 0, nb - 1)
            ci = 0
            for bi in range(nb):
                sel = bins == bi
                if not sel.any():
                    continue
                per_node = wts[sel].sum() / sel.sum() * ld.value * N_TO_KN
                gid += 1
                w.grnod(gid, f"force_{k}_bin{bi}", [nid(n) for n in nodes[sel]])
                for ax, comp in zip("XYZ", d):
                    if abs(comp) < 1e-12:
                        continue
                    ci += 1
                    w.add(f"/CLOAD/{k * 1000 + ci}", name,
                          "#funct_IDT       Dir   skew_ID sensor_ID  grnod_ID                       Ascale_x            Fscale_y",
                          _i(fid) + f"{ax:>10s}" + _i(0) + _i(0) + _i(gid) + " " * 10 + _f(0) + _f(per_node * comp))
        elif ld.kind in ("velocity", "displacement"):
            d = _unit(ld.direction)
            nodes = [n for n in mesh.face_nodes(ld.faces) if n in used_set]
            if not nodes:
                raise DeckError(f"Load {ld.name or ld.kind}: its faces have no nodes in the study (they belong to a "
                                "body that is not included) - select faces of an included body.")
            gid += 1
            w.grnod(gid, f"{ld.kind}_{k}", [nid(n) for n in nodes])
            card = "IMPVEL" if ld.kind == "velocity" else "IMPDISP"
            if ld.kind == "displacement" and ld.curve == "constant":
                fid = new_funct(f"load_{k}_ramp", _curve_points("ramp", ld.rise_ms, t_end))
            # Only the chosen direction is driven; the face is free in the two directions across it (user decision
            # 2026-12-10 - it used to be held in X, Y and Z, which clamps the face like a gripped specimen end).
            # Along a model axis: one card. Any other direction: a fixed skew frame whose X' axis is d
            # (/SKEW/FIX: origin, then the Y' and Z' axis vectors; X' = Y' x Z' - checked on the solver by
            # tests/bench_impvel_dir.py).
            axis = int(np.argmax(np.abs(d)))
            if abs(abs(d[axis]) - 1.0) < 1e-9:
                skew, ax, scale = 0, "XYZ"[axis], ld.value * float(np.sign(d[axis]))
                if study.mesh.quadratic:            # a flat face driven along its normal stays flat (flat_code)
                    try:
                        flat = list(roller_axes(mesh, ld.faces)) == [axis]
                    except DeckError:               # a round or oblique face: its nodes may rotate
                        flat = False
                    if flat:
                        w.add(f"/BCS/{200000 + k}", f"{name}_stays_flat", "#  Tra rot   skew_ID  grnod_ID",
                              "   000 " + flat_code(axis, True)[4:] + _i(0) + _i(gid))
            else:
                skew, ax, scale = 9000 + k, "X", ld.value
                e2 = np.cross(d, np.eye(3)[int(np.argmin(np.abs(d)))])
                e2 /= np.linalg.norm(e2)
                e3 = np.cross(d, e2)                    # right-handed: e2 x e3 = d
                w.add(f"/SKEW/FIX/{skew}", f"{name}_direction",
                      "#                 OX                  OY                  OZ", _f(0) + _f(0) + _f(0),
                      "#                 X1                  Y1                  Z1", _f(e2[0]) + _f(e2[1]) + _f(e2[2]),
                      "#                 X2                  Y2                  Z2", _f(e3[0]) + _f(e3[1]) + _f(e3[2]))
            w.add(f"/{card}/{k * 10}", name,
                  "#funct_IDT       Dir   skew_ID sensor_ID  grnod_ID  frame_ID     Icoor",
                  _i(fid) + f"{ax:>10s}" + _i(skew) + _i(0) + _i(gid) + _i(0) + _i(0),
                  "#           Ascale_x            Fscale_Y              Tstart               Tstop",
                  _f(0) + _f(scale) + _f(0) + _f(0))
        else:
            raise DeckError(f"unknown load type {ld.kind}")

    # -------------------------------------------------- initial velocity, gravity, floor
    w.sep("INITIAL CONDITIONS / GRAVITY / FLOOR")
    use_gravity = study.run.gravity
    gvec = _unit(study.drop.gravity_dir)
    floor = None
    if study.type == "drop":
        point, normal, v, gvec = resolve_drop(study, mesh)
        use_gravity = True
        floor = (point, normal, study.drop.friction)
        w.add("/INIVEL/TRA/1", "drop_impact_velocity",
              "#                 Vx                  Vy                  Vz   Gnod_id   Skew_id",
              _f(v * gvec[0]) + _f(v * gvec[1]) + _f(v * gvec[2]) + _i(g_all) + _i(0),
              "#             tstart   sens_ID", _f(0) + _i(0))
    else:
        for k, b in enumerate(bodies, start=1):
            vel = np.asarray(setup[b].initial_velocity, float)
            if np.linalg.norm(vel) > 0:
                gid += 1
                w.add(f"/GRNOD/PART/{gid}", f"inivel_body_{k}", _i(part_of[b]) + (
                    _i(DEBRIS_ID + part_of[b]) if DEBRIS_ID + part_of[b] in debris_parts else ""))
                w.add(f"/INIVEL/TRA/{k}", f"inivel_{k}",
                      "#                 Vx                  Vy                  Vz   Gnod_id   Skew_id",
                      _f(vel[0]) + _f(vel[1]) + _f(vel[2]) + _i(gid) + _i(0),
                      "#             tstart   sens_ID", _f(0) + _i(0))
        if study.floor.enabled:
            floor = (np.asarray(study.floor.point, float), _unit(study.floor.normal), study.floor.friction)
            check_floor(study, mesh, used, floor[0], floor[1])
    if use_gravity:
        fid = new_funct("gravity_constant", [(0, 1), (t_end * 2 + 1, 1)])
        for j, (ax, comp) in enumerate(zip("XYZ", gvec)):
            if abs(comp) < 1e-12:
                continue
            w.add(f"/GRAV/{j + 1}", f"gravity_{ax}",
                  "#funct_IDT       Dir   skew_ID sensor_ID  grnod_ID                       Ascale_x            Fscale_y",
                  _i(fid) + f"{ax:>10s}" + _i(0) + _i(0) + _i(g_all) + " " * 10 + _f(0) + _f(G_MM_MS2 * comp))
    if floor is not None:
        p, n, fr = floor
        m1 = p + n
        w.add("/RWALL/PLANE/1", "rigid_floor",
              "#  node_ID     Slide  grnd_ID1  grnd_ID2", _i(0) + _i(2 if fr > 0 else 0) + _i(g_all) + _i(0),
              "#                  d                fric            Diameter                ffac       ifq",
              _f(0) + _f(fr) + _f(0) + _f(0) + _i(0),
              "#                 XM                  YM                  ZM", _f(p[0]) + _f(p[1]) + _f(p[2]),
              "#                XM1                 YM1                 ZM1", _f(m1[0]) + _f(m1[1]) + _f(m1[2]))

    # ---------------------------------------------------------------- contact
    if study.run.self_contact:
        w.sep("CONTACT")

        def lines(bs_):                               # ten ids per line, as every other list (2026-12-13: one line)
            ids = [_i(part_of[b]) for b in bs_]
            return ["".join(ids[k:k + 10]) for k in range(0, len(ids), 10)]
        # a part that can fail takes ALL its faces, the inside ones too: an inside face joins the contact when an
        # element beside it erodes (review 2026-12-24, checked on the solver: with the outside faces only - EXT - a
        # steel ball went through an eroding plate with intact plate nodes up to 0.7 mm inside it, and left at 458
        # m/s instead of 441). The other parts keep EXT: ALL costs ~35 % more memory on a solid part (same cycle time)
        whole = [b for b in bodies if not breaks_of[b]]
        failing = [b for b in bodies if breaks_of[b]]
        if whole and failing:
            w.add("/SURF/PART/EXT/9002", "external_faces", *lines(whole))
            w.add("/SURF/PART/ALL/9003", "all_faces_of_parts_that_can_fail", *lines(failing))
            w.add("/SURF/SURF/9001", "contact_faces", _i(9002) + _i(9003))
        elif failing:
            w.add("/SURF/PART/ALL/9001", "all_faces", *lines(failing))
        else:
            w.add("/SURF/PART/EXT/9001", "all_external", *lines(whole))
        w.add("/INTER/TYPE25/1", "general_contact",
              "# Surf_ID1  Surf_ID2      Istf      Ithe      Igap   Irem_i2                Idel     Iedge",
              _i(9001) + _i(0) + _i(0) + _i(0) + _i(0) + _i(0) + " " * 10 + _i(1) + _i(0),
              "# grnd_IDS                     Gap_scale          %mesh_size           Gap_max_s           Gap_max_m",
              _i(0) + " " * 10 + _f(0) + _f(0) + _f(0) + _f(0),
              "#              Stmin               Stmax     Igap0    Ishape          Edge_angle",
              _f(0) + _f(0) + _i(0) + _i(0) + _f(0),
              "#              Stfac                Fric           Tpressfit              Tstart               Tstop",
              _f(0) + _f(study.run.contact_friction) + _f(0) + _f(0) + _f(0),
              "#      IBC               IVIS2    Inacti               ViscS    Ithick                          Pmax",
              "       000" + " " * 10 + _i(0) + _i(0) + _f(0) + _i(0) + " " * 20 + _f(0),
              "#    Ifric    Ifiltr               Xfreq             sens_ID                                 fric_ID",
              _i(0) + _i(0) + _f(0) + _i(0) + " " * 30 + _i(0))

    # ---------------------------------------------------------------- time history
    w.sep("TIME HISTORY")
    w.add("/TH/PART/1", "parts", "#     var1      var2      var3      var4      var5      var6      var7      var8      var9     var10",
          "DEF", "#     Obj1      Obj2      Obj3      Obj4      Obj5      Obj6      Obj7      Obj8      Obj9     Obj10")
    ids = [part_of[b] for b in bodies]
    for k in range(0, len(ids), 10):
        w.add("".join(_i(x) for x in ids[k:k + 10]))
    if floor is not None:
        w.add("/TH/RWALL/2", "floor", "#     var1      var2      var3      var4      var5      var6      var7      var8      var9     var10",
              "DEF", "#     Obj1      Obj2      Obj3      Obj4      Obj5      Obj6      Obj7      Obj8      Obj9     Obj10", _i(1))
    w.add("/END")

    starter = os.path.join(workdir, f"{job}_0000.rad")
    with open(starter, "w", encoding="ascii", errors="replace", newline="\n") as fh:
        fh.write(w.text())

    # ---------------------------------------------------------------- engine
    frames = max(int(run.frames), 2)
    dt_anim = t_end / frames
    plan = timestep_plan(study, mesh)
    # the element time step the model is held to: the manual minimum (as manual / 0.9, so the solver's own step is
    # never below the value entered - review 2026-12-24: it was written as 0.9 x the value, against its label), else
    # the automatic target, else none (timestep_plan picks it: the run dialog states the same step)
    dt_min = plan["dt_min"]
    # the engine writes a frame at the first cycle at or after each frame time and stops at the end time, so the
    # frame at t_end itself was never written (results ended one frame early): run two steps past t_end - two of
    # the steps the run takes (review 2026-12-24: a manual minimum below the natural step gave less than one step)
    t_run = t_end + 2.0 * plan["dt_run"]
    eng = ["#RADIOSS ENGINE", f"/RUN/{job}/1", _f(t_run),
           "/ANIM/DT", _f(0) + _f(dt_anim),
           "/ANIM/VECT/DISP", "/ANIM/VECT/VEL", "/ANIM/VECT/ACC", "/ANIM/VECT/CONT",
           "/ANIM/ELEM/VONM", "/ANIM/ELEM/EPSP", "/ANIM/ELEM/ENER",
           # time-history interval: 1/1000 of the run, but at least 20 kHz - the CFC 1000 filter of the body
           # acceleration needs >= 10 x 1000 Hz (found 2026-12-13: past ~240 ms the Butterworth filter blew up)
           "/TFILE/4", _f(min(t_end / 1000.0, 0.05)),
           "/PRINT/-200", "/PARITH/ON"]
    if dt_min > 0:
        eng += ["/DT/NODA/CST/0", _f(0.9) + _f(0.9 * dt_min)]
    # a solid crushed to about 1 % of its size (time step 1/DT_DELETE of the starting one) is deleted instead of
    # stalling the run - LS-DYNA ERODE with DTMIN, Ansys Explicit erosion on minimum element time step
    eng += ["/DT/BRICK/DEL", _f(0.9) + _f(plan["dt_natural"] / DT_DELETE)]
    engine = os.path.join(workdir, f"{job}_0001.rad")
    with open(engine, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(eng) + "\n")
    return starter, engine, t_end
