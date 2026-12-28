"""Independent explicit-dynamics solver used to cross-check OpenRadioss on drop / impact / dynamic-load studies.

Written from scratch (no code shared with OpenRadioss):
  * central-difference time integration (velocity form, so the step may change), lumped mass, 4-node tetrahedra
    (corner nodes of the mesh); the stable step is recomputed every step from the current smallest altitude
  * corotational logarithmic strain per element (polar decomposition F = R U, Hencky strain ln U, nodal forces from
    P = R tau U^-1; until 2026-12-14 the small strain U - I), averaged nodal volumetric strain
    (Bonet & Burton ANP tetrahedron) so that plastic flow does not lock the linear tets
  * J2 plasticity, isotropic hardening, radial return: the curve through the material's yield strength, tensile strength
    and the strain at it, evaluated from its formula (OpenRadioss gets it as a table: impactstudio/hardening.py), or a
    published Johnson-Cook set with its strain-rate term (on the plastic strain rate) and its thermal softening with
    adiabatic heating (2026-12-25; such a study was refused before)
  * brittle bodies: elastic; an element is deleted when its largest principal stress reaches the breaking stress
    (the deck's /FAIL/GENE1; 2026-12-25, refused before)
  * erosion (B5, 2026-12-14): an element is deleted when its damage sum(d eps_p / eps_f) reaches 1, eps_f as the deck
    writes /FAIL/JOHNSON - a constant failure strain, or a published set's [D1 + D2 exp(D3 sigma*)] [1 + D4 ln(rate
    ratio)] [1 + D5 T*] floored at EPSF_MIN; and, as the deck's /DT/BRICK/DEL, when its time step falls to 1/DT_DELETE
    of the model's starting step (crushed flat)
  * fixtures (fixed, roller / slider, single directions) and loads (total force on faces, pressure normal to faces,
    prescribed velocity or displacement along a direction). The time curves, the split of a force over its nodes, the
    direction a roller holds and the speed of a drop are worked out here from the study, not taken from the deck
    writer (2026-12-25: they were, so a slip in the deck went into both solvers and the comparison still agreed)
  * contact between bodies (B5) and of a body with itself (2026-12-25): penalty node-to-surface, both ways, Coulomb
    friction (run.contact_friction), on every outside face - the inside faces that erosion opens too
  * bulk viscosity (2026-12-25): without it a wave front rings (the largest speed at a node of two bars that meet was
    8.2 m/s for the exact 5.0), and what the ringing leaves at single points is not a result
  * rigid planar floor: kinematic contact (penetrating nodes are put back on the plane, the normal approach velocity
    is removed, Coulomb friction on the tangential velocity); the floor impulse is the momentum removed.
Units: mm, ms, kg  ->  kN, GPa (as ImpactStudio).

Refused, never approximated: a study in which nothing acts on the bodies.
"""
from __future__ import annotations

import math
import os
import time

import numpy as np


class Unsupported(Exception):
    pass


# contact penalty: k = STFAC K A^2 / V of the element under the segment - the main-segment stiffness of the deck's
# /INTER/TYPE25 (Radioss manual: Km = Stfac B S^2 / V, Stfac default 1.0; the deck writes 0 = the default).
# (First written with LS-DYNA's SLSFAC 0.1: the softer interface held 4 % of the two-bar impact's energy, twice
# OpenRadioss's - tests/bench_impact_b5.py C1, 2026-12-14.)
STFAC = 1.0
# contact damping: this part of the penalty spring's critical damping (2026-12-25: without any, nodes bounced on the
# springs and took energy out of them: two equal bars that met at 50 m/s left with 40 % more kinetic energy)
CONTACT_DAMPING = 0.2
# bulk viscosity, linear and quadratic: the values Abaqus/Explicit uses (Abaqus 2016 Analysis User's Guide, 6.3.3 "Bulk
# viscosity"; OpenRadioss's default is 0.05 and 1.10: Altair Radioss, /PROP/TYPE14, qb and qa). It smears a sharp front
# over a few elements and is not part of the stresses shown.
BULK1, BULK2 = 0.06, 1.2


class Model:
    """What _setup found in the study, in solver units."""


def _faces_owner(mesh):
    own = {}
    for f_, b_ in getattr(mesh, "face_body", []):
        own.setdefault(int(f_), int(b_))
    return own


# the four faces of a tetrahedron of positive volume, corners in order so that the normal points outward; face k lies
# opposite corner k
_FACES = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])


def _face_keys(tri, nn):
    """One integer per triangle, the same whatever the order of its corners."""
    s = np.sort(np.asarray(tri, np.int64), axis=-1)
    return (s[..., 0] * nn + s[..., 1]) * nn + s[..., 2]


def _neighbours(T, nn):
    """(ne, 4): the element behind each face, -1 where there is none (an outside face)."""
    key = _face_keys(T[:, _FACES], nn).ravel()
    order = np.argsort(key, kind="stable")
    same = key[order][1:] == key[order][:-1]
    a, b = order[:-1][same], order[1:][same]
    out = -np.ones(len(key), np.int64)
    out[a], out[b] = b // 4, a // 4
    return out.reshape(-1, 4)


def _outward(tri, T, nn):
    """The triangles with their corners in the order that makes the normal point out of the element they belong to
    (read from the elements, not from the order the mesher wrote them in)."""
    key = _face_keys(T[:, _FACES], nn).ravel()
    order = np.argsort(key, kind="stable")
    want = _face_keys(tri, nn)
    at = np.searchsorted(key[order], want)
    hit = order[np.minimum(at, len(order) - 1)]
    if len(tri) and not np.array_equal(key[hit], want):
        raise Unsupported("a loaded face has a triangle with no element under it")
    return T[:, _FACES].reshape(-1, 3)[hit]


def _curve_fn(kind, rise, t_end):
    """The load's factor at the time t (ms), straight from the definition of the curve. (The deck hands OpenRadioss a
    half-sine as 24 straight pieces: at most 0.2 % of its peak below this one.)"""
    rise, t_end = max(float(rise), 1e-6), max(float(t_end), 1e-6)
    if kind == "constant":
        return lambda t: 1.0
    if kind == "ramp":
        return lambda t: min(max(t / t_end, 0.0), 1.0)
    if kind == "ramp_hold":
        return lambda t: min(max(t / rise, 0.0), 1.0)
    if kind == "half_sine":
        return lambda t: math.sin(math.pi * t / rise) if 0.0 < t < rise else 0.0
    raise Unsupported(f"the time curve {kind} is not modelled by the cross-check solver")


GRAV = 9.80665                # m/s^2, standard gravity


def _drop_start(study, X, T):
    """A drop test at its start: (a point of the floor, the floor's normal, the part's speed in m/s, the direction of
    gravity, the time to the touch in ms). The lowest point - or the centroid - falls the height entered and arrives at
    sqrt(2 g h); the part is set just above the floor and starts slower by what the last bit of the fall adds."""
    d = study.drop
    g = np.asarray(d.gravity_dir, float)
    g = g / np.linalg.norm(g)
    low = float((X @ g).max())
    if d.use_velocity:
        v_hit = float(d.impact_velocity)
    else:
        fall = float(d.height_mm)
        if getattr(d, "height_from", "lowest") == "centroid":
            P = X[T]
            vol = np.abs(np.linalg.det(P[:, 1:] - P[:, :1]))
            fall -= low - float((P.mean(axis=1) * vol[:, None]).sum(axis=0) @ g) / float(vol.sum())
        v_hit = math.sqrt(2.0 * GRAV * max(fall, 0.0) * 1e-3)
    gap = max(float(d.gap_mm), 0.0) + 0.01                    # mm above the floor at the start
    v0 = math.sqrt(max(v_hit ** 2 - 2.0 * GRAV * gap * 1e-3, 0.0))
    t_fall = (math.sqrt(v0 ** 2 + 2.0 * GRAV * gap * 1e-3) - v0) / GRAV * 1e3
    return g * (low + gap), -g, v0, g, t_fall


def _setup(study, mesh):
    from impactstudio import deck, jc as _jc, materials as _imats
    tags = deck.active_bodies(study, mesh)
    setup = {b.tag: b for b in study.bodies}
    sel = np.isin(mesh.tet_body, tags)
    T = mesh.tets[sel][:, :4]
    tb = mesh.tet_body[sel]
    used = np.unique(T)
    remap = -np.ones(len(mesh.nodes), np.int64)
    remap[used] = np.arange(len(used))
    T = remap[T]
    X = mesh.nodes[used].astype(float)
    neg = np.linalg.det(X[T[:, 1:]] - X[T[:, :1]]) < 0
    T[neg] = T[neg][:, [0, 2, 1, 3]]                    # every element with a positive volume (_FACES counts on it)
    md = Model()
    md.X, md.T, md.used, md.remap = X, T, used, remap
    md.tags = list(tags)
    md.names = [setup[t].name for t in tags]
    tg = np.asarray(tags, np.int64)
    order = np.argsort(tg)
    md.matb = np.ascontiguousarray(order[np.searchsorted(tg[order], tb)], np.int64)    # body index per element
    nb = len(tags)
    md.E, md.nu, md.rho = np.zeros(nb), np.zeros(nb), np.zeros(nb)
    md.kind = np.zeros(nb, np.int64)              # hardening: 0 elastic, 1 published Johnson-Cook set, 2 three numbers
    md.h = np.zeros((nb, 9))                      # its numbers (_kernels.flow)
    md.brittle = np.zeros(nb)                     # GPa: breaking stress of a brittle material (0: it does not break)
    md.fail = np.zeros(nb, np.int64)
    md.D = np.zeros((nb, 5))
    md.eps0 = np.zeros(nb)
    md.fmin = np.zeros(nb)
    md.mats = []
    for k, tag in enumerate(tags):
        body = setup[tag]
        mat = body.material
        M = _imats.Material.from_dict(mat)
        full, fail_pub = deck.published_sets(M)
        md.E[k], md.nu[k], md.rho[k] = M.E, M.nu, M.density * 1e-9          # GPa, -, kg/mm^3
        if M.yield_mpa <= 0:
            bs = _jc.brittle_strength(mat.get("name", ""), mat)
            md.brittle[k] = bs[0] * 1e-3 if bs else 0.0                     # MPa -> GPa
        else:
            if full:                                    # MPa -> GPa, 1/s -> 1/ms, rho cp in J/(mm^3 K) = GPa/K
                md.kind[k] = 1
                md.h[k] = (full["A"] * 1e-3, full["B"] * 1e-3, full["n"], full["C"], full["eps0"] * 1e-3, full["m"],
                           full["T_melt"], full["T_room"], full["rho"] * full["cp"] * 1e-9)
            else:
                md.kind[k] = 2
                md.h[k, :7] = M.hardening().packed()
            if M.fail_strain > 0:
                # exactly the /FAIL/JOHNSON card of deck._fail_cards
                md.fail[k] = 1
                if fail_pub:
                    D, eps0_s, _src = fail_pub
                    md.D[k] = D
                    md.eps0[k] = eps0_s * 1e-3                               # 1/s -> 1/ms
                    md.fmin[k] = _jc.epsf_min(D)
                else:
                    md.D[k] = (M.fail_strain, 0, 0, 0, 0)
        md.mats.append(M)
    md.G = md.E / (2 * (1 + md.nu))
    md.K = md.E / (3 * (1 - 2 * md.nu))
    nn = len(X)
    md.node_body = np.zeros(nn, np.int64)
    md.node_body[T.ravel()] = np.repeat(md.matb, 4)

    # ---- time: a drop runs from just above the floor, the time after the impact counts from the touch
    t_end = float(study.run.end_time_ms)
    if study.type == "drop":
        drop0 = _drop_start(study, X, T)
        t_end = float(study.drop.time_after_impact_ms) + drop0[4]
    md.t_end = t_end

    # ---- fixtures (deck: /BCS) -> a fixed-dof mask per node
    fix = np.zeros((nn, 3), bool)
    for k, fx in enumerate(study.fixtures, start=1):
        nodes = remap[[n for n in mesh.face_nodes(fx.faces) if remap[n] >= 0]] if len(fx.faces) else []
        if not len(nodes):
            continue
        if fx.kind == "fixed":
            fix[nodes] = True
        elif fx.kind in ("pin_x", "pin_y", "pin_z"):
            fix[nodes, "xyz".index(fx.kind[-1])] = True
        elif fx.kind == "roller":
            # every triangle holds the direction normal to it (2026-12-25: the normals of all the faces were summed -
            # two opposite faces cancelled and the check failed with "a direction vector is zero", two perpendicular
            # ones were left out with the words "the deck refuses it too", which was not true)
            tri = mesh.face_tris(fx.faces)
            tn = np.abs(np.cross(mesh.nodes[tri[:, 1]] - mesh.nodes[tri[:, 0]],
                                 mesh.nodes[tri[:, 2]] - mesh.nodes[tri[:, 0]]))
            tn = tn / np.maximum(np.linalg.norm(tn, axis=1), 1e-300)[:, None]
            ax = np.argmax(tn, axis=1)
            if (tn[np.arange(len(tri)), ax] < math.cos(math.radians(2.0))).any():
                raise Unsupported(f"Roller/Slider '{fx.name or k}': one of its faces is not normal to X, Y or Z")
            for j in range(3):
                nd = remap[np.unique(tri[ax == j])]
                fix[nd[nd >= 0], j] = True
        else:
            raise Unsupported(f"fixture type {fx.kind} is not modelled by the cross-check solver")
    md.fix = fix

    # ---- loads
    md.forces, md.pressures, md.prescribed = [], [], []
    owner = _faces_owner(mesh)
    act = set(int(t) for t in tags)
    for k, ld in enumerate(study.loads, start=1):
        if not ld.faces:
            continue
        if ld.kind in ("force", "pressure") and owner and any(owner.get(int(f)) not in act for f in ld.faces):
            raise Unsupported(f"load {ld.name or ld.kind}: faces on a body that is not in the study")
        # (a constant displacement cannot be: a step needs an infinite speed. It means "there by the end of the run")
        fn = _curve_fn("ramp" if ld.kind == "displacement" and ld.curve == "constant" else ld.curve, ld.rise_ms, t_end)
        d = np.asarray(ld.direction, float)
        if ld.kind != "pressure":
            if np.linalg.norm(d) < 1e-12:
                raise Unsupported(f"load {ld.name or ld.kind}: its direction is zero")
            d = d / np.linalg.norm(d)
        if ld.kind == "force":
            # each triangle hands a third of its share of the total to each of its corners (the deck writes the shares
            # in 16 groups of nearly equal ones, each group with its exact total)
            tri = remap[mesh.face_tris(ld.faces)]
            ar = np.linalg.norm(np.cross(X[tri[:, 1]] - X[tri[:, 0]], X[tri[:, 2]] - X[tri[:, 0]]), axis=1)
            w_ = np.bincount(tri.ravel(), np.repeat(ar / ar.sum() / 3.0, 3), nn)
            nodes = np.nonzero(w_)[0]
            md.forces.append((nodes, np.outer(w_[nodes] * ld.value * 1e-3, d), fn))            # N -> kN
        elif ld.kind == "pressure":
            tris = _outward(remap[mesh.face_tris(ld.faces)], T, nn)
            md.pressures.append((tris, ld.value * 1e-3, fn))                                   # MPa -> GPa
        elif ld.kind in ("velocity", "displacement"):
            nodes = remap[[n for n in mesh.face_nodes(ld.faces) if remap[n] >= 0]]
            md.prescribed.append((np.asarray(nodes, np.int64), d, float(ld.value), ld.kind, fn))
        else:
            raise Unsupported(f"load type {ld.kind} is not modelled by the cross-check solver")

    # ---- initial velocity, gravity, floor
    v0 = np.zeros((nn, 3))
    floor = None
    if study.type == "drop":
        point, normal, v, g, _tf = drop0
        v0[:] = g * v                                   # m/s = mm/ms
        floor = (np.asarray(point, float), np.asarray(normal, float), float(study.drop.friction))
        gdir = g
    else:
        gdir = np.asarray(study.drop.gravity_dir, float)
        gdir = gdir / (np.linalg.norm(gdir) or 1.0)     # gravity as the deck applies it: along drop.gravity_dir
        for k, tag in enumerate(tags):
            v0[md.node_body == k] = np.asarray(setup[tag].initial_velocity, float)
        if study.floor.enabled:
            nrm = np.asarray(study.floor.normal, float)
            floor = (np.asarray(study.floor.point, float), nrm / np.linalg.norm(nrm), float(study.floor.friction))
    use_g = study.run.gravity or study.type == "drop"
    md.grav = (GRAV * 1e-3 * gdir) if use_g else np.zeros(3)                # mm/ms^2
    md.v0 = v0
    md.floor = floor

    # ---- contact between bodies and of a body with itself (deck: /INTER/TYPE25 when run.self_contact); its faces are
    # taken from the elements in run(). (2026-12-25: a body's contact with itself was left out without a word)
    md.contact = bool(study.run.self_contact)
    md.mu_contact = float(study.run.contact_friction)
    md.breaks = bool(md.fail.any() or md.brittle.any())
    md.debris = bool(getattr(study.run, "debris", True)) and md.breaks             # deck: Sol2SPH on failing parts
    md.extended = bool(study.fixtures or study.loads or len(tags) > 1 or md.breaks)
    if floor is None and not (md.forces or md.pressures or md.prescribed or (md.contact and len(tags) > 1) or use_g):
        raise Unsupported("nothing acts on the bodies (no rigid floor, load, gravity or contact between bodies) - "
                          "nothing to compare")
    return md


# The kernels are short and called several times a step, and their threads spin while they wait. On every logical
# processor (22) they were slower (12,000 steps of a 1,300-element drop 44-58 s, 35-37 s on 4; 40,000 elements 7-11
# steps/s, 13-20 on 4) and made the whole PC stutter (2026-12-23). The results are the same to the last digit.
THREADS = 4


def run(study, mesh, frames=None, log=None, stop=None):
    """Returns dict: t (ms), impulse (N s, along the floor normal), floor force (N), ke (J), ie (J), v_n (m/s),
    momentum per body (N s), frames [(t, u (n,3) mm, vm MPa per node, peeq per node)], node map, info, and the
    scalar outputs the cross-check compares."""
    md = _setup(study, mesh)
    X, T = md.X, md.T
    ne, nn = len(T), len(X)
    Xe = X[T]
    D_ = np.stack([Xe[:, 1] - Xe[:, 0], Xe[:, 2] - Xe[:, 0], Xe[:, 3] - Xe[:, 0]], axis=2)   # columns
    V0 = np.linalg.det(D_) / 6.0
    if np.any(V0 <= 0):
        flip = V0 < 0
        T[flip] = T[flip][:, [0, 2, 1, 3]]
        Xe = X[T]
        D_ = np.stack([Xe[:, 1] - Xe[:, 0], Xe[:, 2] - Xe[:, 0], Xe[:, 3] - Xe[:, 0]], axis=2)
        V0 = np.linalg.det(D_) / 6.0
    Dinv = np.linalg.inv(D_)                        # rows = d(xi_k)/dX
    B0 = np.zeros((ne, 4, 3))
    B0[:, 1:, :] = Dinv
    B0[:, 0, :] = -Dinv.sum(axis=1)
    rho_e = md.rho[md.matb]
    mass = np.bincount(T.ravel(), np.repeat(rho_e * V0 / 4, 4), nn)
    cd_e = np.sqrt((md.K + 4 * md.G / 3) / md.rho)[md.matb]       # dilatational speed, mm/ms
    flat = T.ravel()
    T32 = np.ascontiguousarray(T)
    alive = np.ones(ne, np.int64)
    try:
        from . import _kernels as KN
    except Exception:  # noqa: BLE001 - numba missing: numpy reference path
        KN = None
    if os.environ.get("SS_EXPLICIT_NUMPY"):
        KN = None
    if KN is not None:
        import numba
        numba.set_num_threads(min(THREADS, numba.config.NUMBA_NUM_THREADS))     # (this thread's calls only)
    if KN is None and md.contact:
        if len(md.tags) > 1:
            raise Unsupported("contact between bodies needs the compiled kernels (numba), which are not available")
        md.contact = False                            # (a single body: its contact with itself is not looked for)
    if KN is None and (md.brittle.any() or (md.kind == 1).any()):
        raise Unsupported("a published Johnson-Cook material and a brittle one need the compiled kernels (numba), "
                          "which are not available")

    def altitudes(x):
        if KN is not None:
            h = np.empty(ne)
            KN.altitudes(x, T32, alive, h)
            return h
        xe = x[T]
        vol = np.abs(np.einsum("ij,ij->i", xe[:, 1] - xe[:, 0], np.cross(xe[:, 2] - xe[:, 0], xe[:, 3] - xe[:, 0]))) / 6
        ar = [0.5 * np.linalg.norm(np.cross(xe[:, b] - xe[:, a], xe[:, c] - xe[:, a]), axis=1)
              for a, b, c in ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2))]
        h = 3 * vol / np.maximum(np.max(ar, axis=0), 1e-300)
        return np.where(alive > 0, h, np.inf)

    from impactstudio import deck as _dk
    dte0 = altitudes(X) / cd_e
    dt_del = float(dte0.min()) / _dk.DT_DELETE        # the deck's /DT/BRICK/DEL limit
    dt = 0.85 * float(dte0.min()) * (math.sqrt(1.0 + BULK1 ** 2) - BULK1)
    t_end = md.t_end
    nframes = frames or study.run.frames
    frame_dt = t_end / max(nframes, 1)
    hist_dt = t_end / 4000.0

    # contact: every face of a live element that no other live element shares - the outside, and the inside faces that
    # erosion opens (2026-12-25: only the outside faces of the start were looked at, while the deck hands OpenRadioss
    # all the faces of a part that can fail). A node meets a face of its OWN body only where, in the undeformed part,
    # it stood in front of that face across a gap of a tenth of an element edge or more, or more than two edges away
    # from it: its surroundings and the far side of a thin wall are left alone (_kernels.contact).
    nbod = len(md.tags)
    own_on = [False]                                  # look for contact of a body with itself (switched on when needed)
    n_self = 0                                        # most nodes at once that touched their own body
    if md.contact:
        nbr = _neighbours(T, nn)
        fa = T[:, _FACES]                             # (ne, 4, 3) corners, normal outward
        Pf = X[fa]
        f_area = 0.5 * np.linalg.norm(np.cross(Pf[:, :, 1] - Pf[:, :, 0], Pf[:, :, 2] - Pf[:, :, 0]), axis=2)
        f_k = STFAC * md.K[md.matb][:, None] * f_area ** 2 / V0[:, None]
        f_edge = np.linalg.norm(Pf - np.roll(Pf, 1, axis=2), axis=3).max(axis=2)
        f_depth = np.repeat(0.5 * altitudes(X)[:, None], 4, axis=1)      # search depth: half the element under it
        of_body = [np.nonzero(md.node_body == k)[0] for k in range(nbod)]

        def surface():
            e_, k_ = np.nonzero((alive[:, None] > 0) & ((nbr < 0) | (alive[np.maximum(nbr, 0)] == 0)))
            tr = np.ascontiguousarray(fa[e_, k_], np.int64)
            sn, at = np.unique(tr, return_inverse=True)
            sn, at = sn.astype(np.int64), at.ravel()
            ed, dp = f_edge[e_, k_], f_depth[e_, k_]
            # the faces around each of these nodes: near[ptr[s]:ptr[s + 1]]
            return dict(near=(np.argsort(at, kind="stable") // 3).astype(np.int64),
                        ptr=np.concatenate([[0], np.cumsum(np.bincount(at, minlength=len(sn)))]).astype(np.int64),
                        tris=tr, tbody=md.matb[e_], kt=f_k[e_, k_], depth=dp, rex=2.0 * ed, snodes=sn,
                        sbody=md.node_body[sn], cell=float(ed.max() + 2 * dp.max()) if len(ed) else 1.0,
                        reach=0.1 * float(ed.min()) if len(ed) else np.inf)
        sf = surface()

        def own_faces_may_meet():
            """Has a body changed its shape so much that two of its own faces could have met? Below that the search is
            left out: a stiff part in a drop never needs it (a part that spins fast is searched for nothing)."""
            for nd in of_body:
                d_ = u[nd] - u[nd].mean(axis=0)
                if 2.0 * math.sqrt(float((d_ ** 2).sum(axis=1).max())) > sf["reach"]:
                    return True
            return False

        def contact_forces(x_, v_, dt_, f_, fd_):
            nonlocal n_self
            if nbod == 1 and not own_on[0]:
                return 0.0
            _n, e_, ns_ = KN.contact(x_, v_, mass, sf["snodes"], sf["sbody"], sf["ptr"], sf["near"], sf["tris"],
                                     sf["tbody"], sf["kt"], sf["depth"], md.mu_contact, CONTACT_DAMPING, dt_,
                                     sf["cell"], X, sf["rex"], own_on[0], f_, fd_)
            n_self = max(n_self, int(ns_))
            return e_
    # state
    u = np.zeros((nn, 3))
    v = md.v0.copy()
    eps_p = np.zeros((ne, 3, 3))
    peeq = np.zeros(ne)
    dmg = np.zeros(ne)
    temp = md.h[md.matb, 7].copy()                    # K: room temperature of a published set (0 for the others)
    sig = np.zeros((ne, 3, 3))
    I3 = np.eye(3)
    imp_n = 0.0
    n_fl = md.floor[1] if md.floor is not None else None
    hist = {k: [] for k in ("t", "imp", "ke", "ie", "v", "mom", "eroded", "ec", "wext", "ebal", "fcon")}
    frames_out = []
    W_int = W_ext = 0.0
    # work of gravity, of what takes energy away in the contact (damping, friction), of fixtures, driven faces and floor
    W_grav = W_dis = W_fix = 0.0
    held = np.unique(np.concatenate([np.nonzero(md.fix.any(axis=1))[0]] + [p_[0] for p_ in md.prescribed])).astype(int)
    m_held = mass[held][:, None]
    t = 0.0
    t0 = time.time()
    t_fail = np.full(ne, np.nan)
    peeq_fail = np.full(ne, np.nan)

    def scatter(fe):                                  # (ne,4,3) -> (nn,3)
        out = np.empty((nn, 3))
        for k in range(3):
            out[:, k] = np.bincount(flat, fe[:, :, k].ravel(), nn)
        return out

    def node_avg(ve):                                 # element value -> nodal (volume weighted, live elements)
        w = np.repeat(V0 * alive / 4, 4)
        Vn = np.bincount(flat, w, nn)
        s_ = np.bincount(flat, np.repeat(ve, 4) * w, nn)
        return np.where(Vn > 0, s_ / np.maximum(Vn, 1e-300), 0.0)

    Rb, epsb, thb_, Uib = np.zeros((ne, 3, 3)), np.zeros((ne, 3, 3)), np.zeros(ne), np.zeros((ne, 3, 3))
    feb, vmb = np.zeros((ne, 4, 3)), np.zeros(ne)
    killed = np.zeros(ne, np.int64)
    dt_now = [dt]
    h_now, th_was = dte0 * cd_e, np.zeros(ne)          # smallest altitude (mm) and ln J of the last step

    def internal(u):
        nonlocal sig
        if KN is None:
            return internal_numpy(u)
        KN.strain(X + u, T32, B0, alive, Rb, epsb, thb_, Uib)
        thn = node_avg(thb_)
        dth = np.where(alive > 0, thn[T].mean(axis=1) - thb_, 0.0)
        KN.stress(epsb, dth, eps_p, peeq, Rb, Uib, B0, V0, md.matb, md.G, md.K, md.kind, md.h, md.fail,
                  md.D, md.eps0, md.fmin, md.brittle, alive, dmg, temp, dt_now[0], sig, feb, vmb, killed)
        KN.viscous(thb_, th_was, dt_now[0], h_now, cd_e, rho_e, V0, Rb, Uib, B0, alive, BULK1, BULK2, feb)
        return scatter(feb)

    Ge, Ke = md.G[md.matb], md.K[md.matb]
    He = md.h[md.matb]
    ple, fle = md.kind[md.matb] > 0, md.fail[md.matb] > 0

    def flow_np(h, p):
        """_kernels.flow, kind 2, for arrays: flow stress and its slope over the plastic strain."""
        p0_, pu_ = h[:, 1], h[:, 2]
        g = np.exp(h[:, 5] * (pu_ - np.clip(p, p0_, pu_)) / (pu_ - p0_))
        hi = h[:, 3] * (np.maximum(p, pu_) / pu_) ** h[:, 6]
        return (np.where(p <= p0_, h[:, 0], np.where(p < pu_, h[:, 3] - h[:, 4] * (g - 1), hi)),
                np.where(p <= p0_, 0.0, np.where(p < pu_, h[:, 4] * h[:, 5] / (pu_ - p0_) * g,
                                                 h[:, 6] * hi / np.maximum(p, pu_))))

    def internal_numpy(u):
        nonlocal eps_p, peeq, sig
        x = (X + u)[T]
        F = np.einsum("eai,eaj->eij", x, B0)
        F[alive == 0] = I3
        W_, S_, Vt = np.linalg.svd(F)
        R = W_ @ Vt
        neg = np.linalg.det(R) < 0
        if np.any(neg):
            # (an inverted element: NaN, so the run's finite check refuses it - as the compiled path)
            R[neg] = np.nan
        U = np.einsum("eki,ekj->eij", R, F)
        U = 0.5 * (U + np.transpose(U, (0, 2, 1)))
        U[alive == 0] = I3
        bad = ~np.isfinite(U).all(axis=(1, 2))
        U[bad] = I3
        w, Q = np.linalg.eigh(U)
        eps = np.einsum("eik,ek,ejk->eij", Q, np.log(w), Q)            # Hencky strain ln U (2026-12-14)
        Ui = np.einsum("eik,ek,ejk->eij", Q, 1.0 / w, Q)
        eps[bad] = np.nan
        eps[alive == 0] = 0.0
        # averaged nodal volumetric strain (ANP)
        th = np.trace(eps, axis1=1, axis2=2)
        thn = node_avg(th)
        thb = np.where(alive > 0, thn[T].mean(axis=1), th)
        eps = eps + ((thb - th) / 3.0)[:, None, None] * I3
        ee = eps - eps_p
        tre = np.trace(ee, axis1=1, axis2=2)
        dev = ee - (tre / 3)[:, None, None] * I3
        s_tr = 2 * Ge[:, None, None] * dev
        q = np.sqrt(1.5 * np.einsum("eij,eij->e", s_tr, s_tr))
        killed[:] = 0
        yld = np.zeros(ne, bool)
        on = np.nonzero(ple & (alive > 0))[0]
        yld[on] = q[on] > flow_np(He[on], peeq[on])[0]
        dgall = np.zeros(ne)
        if np.any(yld):
            qy, py, h_, G3 = q[yld], peeq[yld].copy(), He[yld], 3 * Ge[yld]
            lo, hi = np.zeros_like(qy), (qy - flow_np(h_, py)[0]) / G3
            dg = hi.copy()
            for _ in range(80):                    # q - 3G dg = Y(p + dg): Newton, halved when it leaves [lo, hi]
                y_, hs = flow_np(h_, py + dg)
                r = qy - G3 * dg - y_
                lo, hi = np.where(r > 0, dg, lo), np.where(r > 0, hi, dg)
                step = r / (G3 + hs)
                small = np.abs(step) < 1e-14
                new = dg + step
                dg = np.where(small | ((new > lo) & (new < hi)), new, 0.5 * (lo + hi))
                if small.all():
                    break
            nrm = s_tr[yld] / qy[:, None, None]
            eps_p[yld] += 1.5 * dg[:, None, None] * nrm
            peeq[yld] = py + dg
            dgall[yld] = dg
            ee = eps - eps_p
            tre = np.trace(ee, axis1=1, axis2=2)
            dev = ee - (tre / 3)[:, None, None] * I3
            s_tr = 2 * Ge[:, None, None] * dev
        sig = s_tr + (Ke * tre)[:, None, None] * I3
        vm = np.sqrt(1.5 * np.einsum("eij,eij->e", s_tr, s_tr))
        fd = fle & (alive > 0) & (dgall > 0)
        if np.any(fd):
            tri = Ke[fd] * tre[fd] / np.maximum(vm[fd], 1e-300)
            Dm = md.D[md.matb[fd]]
            ef = Dm[:, 0] + Dm[:, 1] * np.exp(Dm[:, 2] * tri)
            e0 = md.eps0[md.matb[fd]]
            rate = np.where(e0 > 0, np.maximum(dgall[fd] / dt_now[0] / np.where(e0 > 0, e0, 1.0), 1.0), 1.0)
            ef = np.maximum(ef * (1 + Dm[:, 3] * np.log(rate)), md.fmin[md.matb[fd]])
            dmg[fd] += dgall[fd] / ef
            idx = np.nonzero(fd)[0][dmg[fd] >= 1.0]
            alive[idx] = 0
            killed[idx] = 1
        sig[alive == 0] = 0.0
        vm[alive == 0] = 0.0
        vmb[:] = vm
        r_ = np.where(alive > 0, (th - th_was) / dt_now[0], 0.0)       # bulk viscosity (_kernels.viscous)
        thb_[:] = np.where(alive > 0, th, 0.0)
        h_ = np.where(alive > 0, h_now, 0.0)
        sv = rho_e * h_ * (BULK1 * cd_e * r_ - np.where(r_ < 0, h_ * (BULK2 * r_) ** 2, 0.0))
        P = np.einsum("eij,ejk,ekl->eil", R, sig + sv[:, None, None] * I3, Ui)       # P = R tau U^-1
        P[alive == 0] = 0.0
        fe = V0[:, None, None] * np.einsum("eij,eaj->eai", P, B0)
        return scatter(fe)

    def external(x, t_):
        f = np.zeros((nn, 3))
        for nodes, fvec, fn in md.forces:
            np.add.at(f, nodes, fvec * fn(t_))
        for tris, p, fn in md.pressures:
            pv = p * fn(t_)
            if pv == 0.0:
                continue
            P = x[tris]
            av = 0.5 * np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])      # outward area vector (current)
            for k in range(3):
                np.add.at(f, tris[:, k], -pv * av / 3.0)                    # positive pressure pushes into the face
        return f

    def prescribe(vv, uu, t_mid, dt_):
        """Fixtures and prescribed motion on the velocity of the coming step (t_mid = its middle). Returns the kinetic
        energy this gives to the held nodes: the work of the supports and driven faces."""
        if not len(held):
            return 0.0
        before = float((m_held * vv[held] ** 2).sum())
        vv[md.fix] = 0.0
        for nodes, d, val, kind, fn in md.prescribed:
            if kind == "velocity":
                target = val * fn(t_mid)
            else:                       # displacement: the velocity that lands on the curve at the step's end
                target = (val * fn(t_mid + 0.5 * dt_) - uu[nodes] @ d) / dt_
            cur = vv[nodes] @ d
            vv[nodes] += np.outer(target - cur, d)
        return 0.5 * (float((m_held * vv[held] ** 2).sum()) - before)

    def body_momentum(vv):
        p = np.zeros((nbod, 3))
        for k in range(3):
            p[:, k] = np.bincount(md.node_body, mass * vv[:, k], nbod)
        return p

    f_int = internal(u)
    x_now = X + u
    f_ext = external(x_now, 0.0)
    f_con, f_dis = np.zeros((nn, 3)), np.zeros((nn, 3))
    e_con = 0.0
    if md.contact:
        e_con = contact_forces(x_now, v, dt, f_con, f_dis)
    a = (f_ext + f_con - f_int) / mass[:, None] + md.grav
    a[md.fix] = 0.0
    ke0 = 0.5 * float(np.sum(mass[:, None] * v ** 2))
    next_hist = 0.0
    next_frame = 0.0
    n_frame = 0
    next_log = 0.0
    step = 0
    disp_peak = 0.0
    vel_peak = 0.0
    vm_peak = 0.0
    vm_step, t_vm_step = 0.0, 0.0                     # the largest stress of any time step (not only the saved frames)
    peeq_frame_max = 0.0
    done = False
    while True:
        if stop is not None and stop():
            raise RuntimeError("stopped")
        last = t >= t_end - 1e-12 * max(t_end, 1.0)
        if t >= next_hist - 1e-15 or t >= next_frame - 1e-15 or last:
            if not np.isfinite(u).all():
                # elements turned inside out (crushed): an inverted element has no strain (its corotational Hencky
                # strain needs det F > 0), so the solver cannot follow the deformation any further - say so
                # (2026-12-10: Abaqus copper rod; the message said "small strains" until review 2026-12-24 - the
                # strain is Hencky since 2026-12-14)
                raise Unsupported(f"the check solver cannot follow this deformation: elements were crushed inside "
                                  f"out at t = {t:.4g} ms (an element turned inside out has no defined strain)")
            ke = 0.5 * float(np.sum(mass[:, None] * v ** 2))           # kg mm^2/ms^2 = J
            hist["t"].append(t)
            hist["imp"].append(imp_n)
            hist["ke"].append(ke)
            hist["ie"].append(W_int)
            hist["ec"].append(e_con)
            hist["wext"].append(W_ext)
            # what the contact has taken up must be in its springs or lost in it, and nothing may come out of it that
            # did not go in: from the springs' state, not from the forces' work, which would hide just that
            hist["ebal"].append(ke + W_int + e_con - ke0 - W_ext - W_grav - W_fix - min(W_dis, 0.0))
            hist["fcon"].append([np.bincount(md.node_body, f_con[:, k], nbod) for k in range(3)])
            hist["v"].append(float((mass[:, None] * v).sum(0) @ n_fl / mass.sum()) if n_fl is not None else 0.0)
            hist["mom"].append(body_momentum(v))
            hist["eroded"].append(int(ne - alive.sum()))
            next_hist = t + hist_dt
            if t >= next_frame - 1e-15 or last:
                s = sig
                dev = s - np.trace(s, axis1=1, axis2=2)[:, None, None] / 3 * I3
                vm_e = np.sqrt(1.5 * np.einsum("eij,eij->e", dev, dev)) * 1000.0
                frames_out.append((t, u.copy(), node_avg(vm_e), node_avg(peeq)))
                vm_peak = max(vm_peak, float(vm_e.max()))
                live_nodes = np.zeros(nn, bool)
                live_nodes[T[alive > 0].ravel()] = True
                if live_nodes.any():
                    disp_peak = max(disp_peak, float(np.linalg.norm(u[live_nodes], axis=1).max()))
                    vel_peak = max(vel_peak, float(np.linalg.norm(v[live_nodes], axis=1).max()))
                    peeq_frame_max = max(peeq_frame_max, float(peeq[alive > 0].max()))
                # at the whole multiples of the interval, as OpenRadioss saves them (2026-12-25: each one was counted
                # from the last, so they came later and later)
                while next_frame <= t + 1e-15:
                    n_frame += 1
                    next_frame = n_frame * frame_dt
            if log and t >= next_log:
                log(f"explicit check: t = {t:.4f} / {t_end:g} ms, {time.time() - t0:.0f} s")
                next_log = t + t_end / 10
        if last or done:
            break
        dt = min(dt_now[0], t_end - t) if t_end - t > 0.05 * dt_now[0] else dt_now[0]
        # central difference (velocity form)
        v_half = v + 0.5 * dt * a
        was, a_was = v_half.copy(), a
        prescribe(v_half, u, t + 0.5 * dt, dt)
        u_new = u + dt * v_half
        if md.floor is not None:
            p0, n, mu = md.floor
            x = X + u_new
            gap = (x - p0) @ n
            pen = gap < 0
            if np.any(pen):
                u_new[pen] -= np.outer(gap[pen], n)
                vn = v_half[pen] @ n
                app = vn < 0
                dvn = np.where(app, -vn, 0.0)
                vt = v_half[pen] - np.outer(vn, n)
                vtn = np.linalg.norm(vt, axis=1)
                red = np.minimum(vtn, mu * dvn)
                scale = np.where(vtn > 0, 1 - red / np.maximum(vtn, 1e-300), 1.0)
                v_half[pen] = vt * scale[:, None] + np.outer(np.where(app, 0.0, vn), n)
                imp_n += float(np.sum(mass[pen] * dvn))                  # kg mm/ms = N s
        dt_now[0] = dt
        f_new = internal(u_new)
        if killed.any():
            kk = np.nonzero(killed)[0]
            t_fail[kk] = t + dt
            peeq_fail[kk] = peeq[kk]
            if md.contact:
                sf = surface()
        vm_now = float(vmb.max()) if ne else 0.0
        if vm_now > vm_step:
            vm_step, t_vm_step = vm_now, t + dt
        x_new = X + u_new
        f_ext_new = external(x_new, t + dt)
        W_int += 0.5 * float(np.sum((f_int + f_new) * (u_new - u)))   # kN mm = J
        W_ext += 0.5 * float(np.sum((f_ext + f_ext_new) * (u_new - u)))
        if md.grav.any():
            W_grav += float((mass[:, None] * (u_new - u)).sum(axis=0) @ md.grav)
        if md.contact:
            f_was, f_con, f_dis = f_dis, np.zeros((nn, 3)), np.zeros((nn, 3))
            if step % 10 == 0:
                own_on[0] = own_faces_may_meet()
            e_con = contact_forces(x_new, v_half, dt, f_con, f_dis)
            W_dis += 0.5 * float(np.sum((f_was + f_dis) * (u_new - u)))
        f_int, f_ext = f_new, f_ext_new
        a = (f_ext + f_con - f_int) / mass[:, None] + md.grav
        a[md.fix] = 0.0
        # the work of fixtures, driven faces and floor in this step: what the kinetic energy changed by beyond the work
        # of the forces. It is 0 at a node whose speed (was = v_half) and way (u_new - u = dt v_half) nothing changed
        W_fix += 0.5 * float((mass[:, None] * (v_half ** 2 - was ** 2 + dt * (v_half * a + was * a_was)
                                               - (a + a_was) * (u_new - u))).sum())
        u = u_new
        v = v_half + 0.5 * dt * a
        W_fix += prescribe(v, u, t + dt, dt)
        t += dt
        step += 1
        # the next stable step from the current shape; an element crushed to 1/DT_DELETE of the starting step is
        # deleted, as the deck's /DT/BRICK/DEL does
        h_now = altitudes(X + u)
        dte = h_now / cd_e
        crushed = (alive > 0) & (dte < dt_del)
        if crushed.any():
            alive[crushed] = 0
            t_fail[crushed] = t
            peeq_fail[crushed] = peeq[crushed]
            if md.contact:
                sf = surface()
            dte = np.where(crushed, np.inf, dte)
        if alive.any():
            # damping makes the stable step shorter: by sqrt(1 + xi^2) - xi, xi the element's damping ratio (the same
            # section of the Abaqus guide)
            q_ = BULK1 + BULK2 ** 2 * np.where(alive > 0, dte, 0.0) * np.maximum(th_was - thb_, 0.0) / dt
            dt_now[0] = 0.85 * float((dte * (np.sqrt(1.0 + q_ * q_) - q_)).min())
            th_was[:] = thb_
        if not math.isfinite(dt_now[0]) or dt_now[0] <= 0:
            raise Unsupported(f"the check solver cannot follow this deformation at t = {t:.4g} ms "
                              "(element time step collapsed)")
    th = np.array(hist["t"])
    imp = np.array(hist["imp"])
    force = np.gradient(imp, th) * 1000.0 if len(th) > 2 else np.zeros_like(th)
    mom = np.array(hist["mom"])                       # (nt, nbod, 3) N s
    ke_h, ie_h = np.array(hist["ke"]), np.array(hist["ie"])
    v0n = md.v0[0] if study.type == "drop" else None
    first = md.v0[np.argmax(np.linalg.norm(md.v0, axis=1))] if nn else np.zeros(3)
    return {"t": th, "impulse": imp, "force": np.maximum(force, 0), "ke": ke_h, "ie": ie_h, "v_n": np.array(hist["v"]),
            "frames": frames_out, "nodes": X, "tets": T, "used": md.used, "mass": float(mass.sum()),
            "v0": v0n if v0n is not None else first, "normal": n_fl if n_fl is not None else np.array([0.0, 0, 1]),
            "floor": md.floor is not None, "extended": md.extended, "bodies": md.names, "momentum": mom,
            "body_mass": np.bincount(md.node_body, mass, nbod),
            "eroded": np.array(hist["eroded"]), "n_elements": ne, "erosion_modelled": md.breaks,
            "debris": md.debris,
            "t_fail": t_fail, "peeq_fail": peeq_fail, "w_ext": np.array(hist["wext"]),
            "contact_energy": np.array(hist["ec"]), "contact_loss": -W_dis, "disp_peak": disp_peak,
            "peeq_max": peeq_frame_max if (ne - alive.sum()) else float(peeq.max()),
            "g_n": float(np.dot(md.grav, n_fl)) * 1e3 if n_fl is not None else 0.0,   # gravity along the floor normal
            "vm_max": vm_peak, "vel_peak": vel_peak,
            "vm_floor": 1e-6 * float(md.E.max()) * 1000.0,             # MPa: below a millionth of E it is round-off
            "vm_step": vm_step * 1000.0, "t_vm_step": t_vm_step,       # MPa, ms: over every step, not only the frames
            "energy_balance": np.array(hist["ebal"]),                  # J: energy that came from or went nowhere
            "contact_force": np.array(hist["fcon"]).transpose(0, 2, 1) * 1000.0,      # (nt, bodies, 3) N
            "n_self": n_self,
            "hq": True in _dk.element_kinds(study),                           # OpenRadioss got its 6-dof elements, not this
            "info": f"{ne} tets, dt {dt_now[0] * 1000:.4f} us at the end, {step} steps, "
                    f"{ne - int(alive.sum())} eroded, {time.time() - t0:.0f} s"}
