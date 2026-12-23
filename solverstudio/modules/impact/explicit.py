"""Independent explicit-dynamics solver used to cross-check OpenRadioss on drop / impact / dynamic-load studies.

Written from scratch (no code shared with OpenRadioss):
  * central-difference time integration (velocity form, so the step may change), lumped mass, 4-node tetrahedra
    (corner nodes of the mesh); the stable step is recomputed every step from the current smallest altitude
  * corotational logarithmic strain per element (polar decomposition F = R U, Hencky strain ln U, nodal forces from
    P = R tau U^-1; until 2026-12-14 the small strain U - I), averaged nodal volumetric strain
    (Bonet & Burton ANP tetrahedron) so that plastic flow does not lock the linear tets
  * J2 plasticity, isotropic hardening sigma_y = A + B eps_p^n (the Johnson-Cook A, B, n of each body's material,
    without rate and temperature terms - the same terms ImpactStudio writes), radial return
  * erosion (B5, 2026-12-14): an element is deleted when its damage sum(d eps_p / eps_f) reaches 1, eps_f as the deck
    writes /FAIL/JOHNSON - a constant failure strain, or a published set's [D1 + D2 exp(D3 sigma*)] [1 + D4 ln(rate
    ratio)] floored at EPSF_MIN; and, as the deck's /DT/BRICK/DEL, when its time step falls to 1/DT_DELETE of the
    model's starting step (crushed flat)
  * fixtures (fixed, roller / slider, single directions) and loads (total force on faces, pressure normal to faces,
    prescribed velocity or displacement along a direction), each on the deck's own time curve (deck._curve_points)
  * contact between bodies (B5): penalty node-to-surface, both ways, Coulomb friction (run.contact_friction)
  * rigid planar floor: kinematic contact (penetrating nodes are put back on the plane, the normal approach velocity
    is removed, Coulomb friction on the tangential velocity); the floor impulse is the momentum removed.
Units: mm, ms, kg  ->  kN, GPa (as ImpactStudio).

Refused, never approximated: published Johnson-Cook strength sets (strain-rate and temperature terms), brittle
fracture (/FAIL/GENE1), a study in which nothing acts on the bodies.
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


class Model:
    """What _setup found in the study, in solver units."""


def _faces_owner(mesh):
    own = {}
    for f_, b_ in getattr(mesh, "face_body", []):
        own.setdefault(int(f_), int(b_))
    return own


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
    md = Model()
    md.X, md.T, md.used, md.remap = X, T, used, remap
    md.tags = list(tags)
    md.names = [setup[t].name for t in tags]
    tg = np.asarray(tags, np.int64)
    order = np.argsort(tg)
    md.matb = np.ascontiguousarray(order[np.searchsorted(tg[order], tb)], np.int64)    # body index per element
    nb = len(tags)
    md.E, md.nu, md.rho = np.zeros(nb), np.zeros(nb), np.zeros(nb)
    md.A, md.B, md.n = np.zeros(nb), np.zeros(nb), np.ones(nb)
    md.plastic = np.zeros(nb, np.int64)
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
        if full:                                    # (only while the published set is used)
            raise Unsupported(f"{body.name}: the strain-rate and temperature terms of a published Johnson-Cook "
                              "material are not modelled by the cross-check solver")
        if M.yield_mpa <= 0 and _jc.brittle_strength(mat.get("name", ""), mat):
            # OpenRadioss breaks it (/FAIL/GENE1); the check solver would keep it elastic (found 2026-12-13)
            raise Unsupported(f"{body.name}: brittle fracture is not modelled by the cross-check solver")
        md.E[k], md.nu[k], md.rho[k] = M.E, M.nu, M.density * 1e-9          # GPa, -, kg/mm^3
        if M.yield_mpa > 0:
            A, B, nh = M.jc_params()
            md.A[k], md.B[k], md.n[k] = A * 1e-3, B * 1e-3, nh              # MPa -> GPa
            md.plastic[k] = 1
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

    # ---- time and curves (the deck's end time and the deck's curve points)
    t_end = float(study.run.end_time_ms)
    if study.type == "drop":
        t_end = float(study.drop.time_after_impact_ms) + deck.drop_fall_ms(study, mesh)    # (as the deck; 2026-12-13)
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
            nrm = deck._face_normal(mesh, fx.faces)
            ax = int(np.argmax(np.abs(nrm)))
            if abs(nrm[ax]) < math.cos(math.radians(2.0)):
                raise Unsupported(f"Roller/Slider '{fx.name or k}': the face is not normal to X, Y or Z (the deck "
                                  "refuses it too)")
            fix[nodes, ax] = True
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
        pts = np.asarray(deck._curve_points(ld.curve, ld.rise_ms, t_end), float)
        ct, cy = pts[:, 0].copy(), pts[:, 1].copy()
        if ld.kind == "force":
            # the deck's nodal split: area weights, quantised into 16 bins, each bin keeping its exact total
            d = deck._unit(ld.direction)
            nodes, wts = deck._area_weights(mesh, ld.faces)
            wts = wts / wts.sum()
            nbin = min(16, len(nodes))
            edges = np.quantile(wts, np.linspace(0, 1, nbin + 1))
            bins = np.clip(np.searchsorted(edges, wts, side="right") - 1, 0, nbin - 1)
            per = np.zeros(len(nodes))
            for bi in range(nbin):
                s_ = bins == bi
                if s_.any():
                    per[s_] = wts[s_].sum() / s_.sum()
            fvec = np.outer(per * ld.value * 1e-3, d)                       # N -> kN
            md.forces.append((remap[nodes], fvec, ct, cy))
        elif ld.kind == "pressure":
            tris = remap[mesh.face_tris(ld.faces)]
            md.pressures.append((tris, ld.value * 1e-3, ct, cy))           # MPa -> GPa
        elif ld.kind in ("velocity", "displacement"):
            d = deck._unit(ld.direction)
            nodes = remap[[n for n in mesh.face_nodes(ld.faces) if remap[n] >= 0]]
            if ld.kind == "displacement" and ld.curve == "constant":
                pts = np.asarray(deck._curve_points("ramp", ld.rise_ms, t_end), float)   # as the deck
                ct, cy = pts[:, 0].copy(), pts[:, 1].copy()
            md.prescribed.append((np.asarray(nodes, np.int64), d, float(ld.value), ld.kind, ct, cy))
        else:
            raise Unsupported(f"load type {ld.kind} is not modelled by the cross-check solver")

    # ---- initial velocity, gravity, floor
    v0 = np.zeros((nn, 3))
    floor = None
    if study.type == "drop":
        point, normal, v, g = deck.resolve_drop(study, mesh)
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
    md.grav = (9.80665e-3 * gdir) if use_g else np.zeros(3)                 # mm/ms^2
    md.v0 = v0
    md.floor = floor

    # ---- contact between bodies (deck: /INTER/TYPE25 on all external faces when run.self_contact)
    md.contact = bool(study.run.self_contact) and len(tags) > 1
    md.mu_contact = float(study.run.contact_friction)
    if md.contact:
        keep = np.array([owner.get(int(f)) in act for f in mesh.tri_face], bool) if len(mesh.tri_face) else \
            np.zeros(0, bool)
        tr = remap[mesh.tris[keep]]
        tr = tr[(tr >= 0).all(axis=1)]
        md.ctris = np.ascontiguousarray(tr, np.int64)
        md.ctbody = md.node_body[tr[:, 0]] if len(tr) else np.zeros(0, np.int64)
        md.snodes = np.unique(tr.ravel()).astype(np.int64)
        md.sbody = md.node_body[md.snodes]
    md.debris = bool(getattr(study.run, "debris", True)) and bool(md.fail.any())   # deck: Sol2SPH on failing parts
    md.extended = bool(study.fixtures or study.loads or len(tags) > 1 or md.fail.any())
    if floor is None and not (md.forces or md.pressures or md.prescribed or md.contact or use_g):
        raise Unsupported("nothing acts on the bodies (no rigid floor, load, gravity or contact between bodies) - "
                          "nothing to compare")
    return md


def _curve(ct, cy, t):
    return float(np.interp(t, ct, cy))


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
        raise Unsupported("contact between bodies needs the compiled kernels (numba), which are not available")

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
    dt = 0.85 * float(dte0.min())
    t_end = md.t_end
    nframes = frames or study.run.frames
    frame_dt = t_end / max(nframes, 1)
    hist_dt = t_end / 4000.0

    # contact data
    if md.contact:
        ctris = md.ctris
        own = {}
        for e in range(ne):
            a, b, c, d = T[e]
            for tri in ((a, b, c), (a, b, d), (a, c, d), (b, c, d)):
                own[tuple(sorted(tri))] = e
        town = np.array([own.get(tuple(sorted(t)), -1) for t in ctris], np.int64)
        if np.any(town < 0):
            raise Unsupported("contact: a surface triangle has no element under it")
        P = X[ctris]
        area = 0.5 * np.linalg.norm(np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0]), axis=1)
        kt = STFAC * md.K[md.matb[town]] * area ** 2 / V0[town]
        edge = np.max(np.linalg.norm(P - np.roll(P, 1, axis=1), axis=2), axis=1)
        depth = 0.5 * altitudes(X)[town]                       # search depth: half the element under the segment
        cell = float(np.max(edge) + 2 * np.max(depth))
        snodes, sbody, tbody = md.snodes, md.sbody, md.ctbody
    # state
    u = np.zeros((nn, 3))
    v = md.v0.copy()
    eps_p = np.zeros((ne, 3, 3))
    peeq = np.zeros(ne)
    dmg = np.zeros(ne)
    sig = np.zeros((ne, 3, 3))
    I3 = np.eye(3)
    imp_n = 0.0
    n_fl = md.floor[1] if md.floor is not None else None
    hist = {k: [] for k in ("t", "imp", "ke", "ie", "v", "mom", "eroded", "ec", "wext")}
    frames_out = []
    W_int = W_ext = 0.0
    t = 0.0
    t0 = time.time()
    nbod = len(md.tags)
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

    def internal(u):
        nonlocal sig
        if KN is None:
            return internal_numpy(u)
        KN.strain(X + u, T32, B0, alive, Rb, epsb, thb_, Uib)
        thn = node_avg(thb_)
        dth = np.where(alive > 0, thn[T].mean(axis=1) - thb_, 0.0)
        KN.stress(epsb, dth, eps_p, peeq, Rb, Uib, B0, V0, md.matb, md.G, md.K, md.A, md.B, md.n, md.plastic, md.fail,
                  md.D, md.eps0, md.fmin, alive, dmg, dt_now[0], sig, feb, vmb, killed)
        return scatter(feb)

    Ge, Ke = md.G[md.matb], md.K[md.matb]
    Ae, Be, ne_h = md.A[md.matb], md.B[md.matb], md.n[md.matb]
    ple, fle = md.plastic[md.matb] > 0, md.fail[md.matb] > 0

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
        # yield at A on first loading (0^n = 0): the 1e-12 clamp belongs in the derivative only (found 2026-12-13:
        # A + B 1e-12^n - +60 MPa for 4140, n = 0.1 - delayed yielding against OpenRadioss's law 2)
        sy = Ae + Be * np.power(np.maximum(peeq, 0.0), ne_h)
        yld = ple & (alive > 0) & (q > sy)
        dgall = np.zeros(ne)
        if np.any(yld):
            qy, py = q[yld], peeq[yld].copy()
            G_, A_, B_, n_ = Ge[yld], Ae[yld], Be[yld], ne_h[yld]
            dg = np.zeros_like(qy)
            for _ in range(40):                    # Newton on q - 3G dg - sy(p + dg) = 0
                pe = np.maximum(py + dg, 1e-12)
                r = qy - 3 * G_ * dg - (A_ + B_ * np.maximum(py + dg, 0.0) ** n_)
                dr = -3 * G_ - B_ * n_ * pe ** (n_ - 1)
                step = r / dr
                dg = np.maximum(dg - step, 0.0)
                if np.max(np.abs(step)) < 1e-14:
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
        P = np.einsum("eij,ejk,ekl->eil", R, sig, Ui)                  # P = R tau U^-1
        P[alive == 0] = 0.0
        fe = V0[:, None, None] * np.einsum("eij,eaj->eai", P, B0)
        return scatter(fe)

    def external(x, t_):
        f = np.zeros((nn, 3))
        for nodes, fvec, ct, cy in md.forces:
            np.add.at(f, nodes, fvec * _curve(ct, cy, t_))
        for tris, p, ct, cy in md.pressures:
            pv = p * _curve(ct, cy, t_)
            if pv == 0.0:
                continue
            P = x[tris]
            av = 0.5 * np.cross(P[:, 1] - P[:, 0], P[:, 2] - P[:, 0])      # outward area vector (current)
            for k in range(3):
                np.add.at(f, tris[:, k], -pv * av / 3.0)                    # positive pressure pushes into the face
        return f

    def prescribe(vv, uu, t_mid, dt_):
        """Fixtures and prescribed motion on the velocity of the coming step (t_mid = its middle)."""
        vv[md.fix] = 0.0
        for nodes, d, val, kind, ct, cy in md.prescribed:
            if kind == "velocity":
                target = val * _curve(ct, cy, t_mid)
            else:                       # displacement: the velocity that lands on the curve at the step's end
                target = (val * _curve(ct, cy, t_mid + 0.5 * dt_) - uu[nodes] @ d) / dt_
            cur = vv[nodes] @ d
            vv[nodes] += np.outer(target - cur, d)

    def body_momentum(vv):
        p = np.zeros((nbod, 3))
        for k in range(3):
            p[:, k] = np.bincount(md.node_body, mass * vv[:, k], nbod)
        return p

    f_int = internal(u)
    x_now = X + u
    f_ext = external(x_now, 0.0)
    f_con = np.zeros((nn, 3))
    e_con = 0.0
    if md.contact:
        KN.contact(x_now, v, mass, snodes, sbody, ctris, tbody, alive[town].astype(np.int64), kt, depth,
                   md.mu_contact, dt, cell, f_con)
    a = (f_ext + f_con - f_int) / mass[:, None] + md.grav
    a[md.fix] = 0.0
    next_hist = 0.0
    next_frame = 0.0
    next_log = 0.0
    step = 0
    disp_peak = 0.0
    vm_peak = 0.0
    peeq_frame_max = 0.0
    done = False
    while True:
        if stop is not None and stop():
            raise RuntimeError("stopped")
        last = t >= t_end - 1e-12 * max(t_end, 1.0)
        if t >= next_hist - 1e-15 or t >= next_frame - 1e-15 or last:
            if not np.isfinite(u).all():
                # elements turned inside out (crushed): this solver uses small strains per element, so it cannot
                # follow the deformation any further - say so (2026-12-10: Abaqus copper rod)
                raise Unsupported(f"the check solver cannot follow this deformation: elements were crushed inside "
                                  f"out at t = {t:.4g} ms (it uses small strains per element)")
            ke = 0.5 * float(np.sum(mass[:, None] * v ** 2))           # kg mm^2/ms^2 = J
            hist["t"].append(t)
            hist["imp"].append(imp_n)
            hist["ke"].append(ke)
            hist["ie"].append(W_int)
            hist["ec"].append(e_con)
            hist["wext"].append(W_ext)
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
                    peeq_frame_max = max(peeq_frame_max, float(peeq[alive > 0].max()))
                next_frame = t + frame_dt
            if log and t >= next_log:
                log(f"explicit check: t = {t:.4f} / {t_end:g} ms, {time.time() - t0:.0f} s")
                next_log = t + t_end / 10
        if last or done:
            break
        dt = min(dt_now[0], t_end - t) if t_end - t > 0.05 * dt_now[0] else dt_now[0]
        # central difference (velocity form)
        v_half = v + 0.5 * dt * a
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
        x_new = X + u_new
        f_ext_new = external(x_new, t + dt)
        W_int += 0.5 * float(np.sum((f_int + f_new) * (u_new - u)))   # kN mm = J
        W_ext += 0.5 * float(np.sum((f_ext + f_ext_new) * (u_new - u)))
        f_con = np.zeros((nn, 3))
        if md.contact:
            _nc, e_con = KN.contact(x_new, v_half, mass, snodes, sbody, ctris, tbody,
                                    alive[town].astype(np.int64), kt, depth, md.mu_contact, dt, cell, f_con)
        f_int, f_ext = f_new, f_ext_new
        u = u_new
        a = (f_ext + f_con - f_int) / mass[:, None] + md.grav
        v = v_half + 0.5 * dt * a
        prescribe(v, u, t + dt, dt)
        a[md.fix] = 0.0
        t += dt
        step += 1
        # the next stable step from the current shape; an element crushed to 1/DT_DELETE of the starting step is
        # deleted, as the deck's /DT/BRICK/DEL does
        dte = altitudes(X + u) / cd_e
        crushed = (alive > 0) & (dte < dt_del)
        if crushed.any():
            alive[crushed] = 0
            t_fail[crushed] = t
            peeq_fail[crushed] = peeq[crushed]
            dte = np.where(crushed, np.inf, dte)
        if alive.any():
            dt_now[0] = 0.85 * float(dte.min())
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
            "eroded": np.array(hist["eroded"]), "n_elements": ne, "erosion_modelled": bool(md.fail.any()),
            "debris": md.debris,
            "t_fail": t_fail, "peeq_fail": peeq_fail, "w_ext": np.array(hist["wext"]),
            "contact_energy": np.array(hist["ec"]), "disp_peak": disp_peak,
            "peeq_max": peeq_frame_max if (ne - alive.sum()) else float(peeq.max()),
            "g_n": float(np.dot(md.grav, n_fl)) * 1e3 if n_fl is not None else 0.0,   # gravity along the floor normal
            "vm_max": vm_peak,
            "info": f"{ne} tets, dt {dt_now[0] * 1000:.4f} us at the end, {step} steps, "
                    f"{ne - int(alive.sum())} eroded, {time.time() - t0:.0f} s"}
