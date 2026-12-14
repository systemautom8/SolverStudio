"""Independent explicit-dynamics solver used to cross-check OpenRadioss on drop / impact-onto-floor studies.

Written from scratch (no code shared with OpenRadioss):
  * central-difference time integration, lumped mass, 4-node tetrahedra (corner nodes of the mesh)
  * corotational small strain per element (polar decomposition F = R U), averaged nodal volumetric strain
    (Bonet & Burton ANP tetrahedron) so that plastic flow does not lock the linear tets
  * J2 plasticity, isotropic hardening sigma_y = A + B eps_p^n (the Johnson-Cook A, B, n of the material,
    without rate and temperature terms - the same terms ImpactStudio writes), radial return
  * rigid planar floor: kinematic contact (penetrating nodes are put back on the plane, the normal
    approach velocity is removed, Coulomb friction on the tangential velocity); the floor impulse is the
    momentum removed.
Units: mm, ms, kg  ->  kN, GPa (as ImpactStudio).

Scope (anything else is refused, never approximated): bodies hitting the rigid floor, initial velocities,
optional gravity. No fixtures, loads or body-to-body contact.
"""
from __future__ import annotations

import math
import time

import numpy as np


class Unsupported(Exception):
    pass


def _setup(study, mesh):
    from impactstudio import deck
    if study.fixtures or study.loads:
        raise Unsupported("fixtures and loads are not modelled by the cross-check solver")
    tags = deck.active_bodies(study, mesh)
    if len(tags) > 1:
        raise Unsupported("contact between bodies is not modelled by the cross-check solver (one body only)")
    sel = np.isin(mesh.tet_body, tags)
    T = mesh.tets[sel][:, :4]
    used = np.unique(T)
    remap = -np.ones(len(mesh.nodes), np.int64)
    remap[used] = np.arange(len(used))
    T = remap[T]
    X = mesh.nodes[used].astype(float)
    body = [b for b in study.bodies if b.tag == tags[0]][0]
    from impactstudio import deck as _deck, materials as _imats
    if _deck.published_sets(_imats.Material.from_dict(body.material))[0]:   # (only while the published set is used)
        raise Unsupported("the strain-rate and temperature terms of a published Johnson-Cook material are not "
                          "modelled by the cross-check solver")
    from impactstudio import jc as _jc
    if float(body.material.get("yield_mpa") or 0) <= 0 and _jc.brittle_strength(body.material.get("name", ""),
                                                                                body.material):
        # OpenRadioss breaks it (/FAIL/GENE1); the check solver would keep it elastic (found 2026-12-13)
        raise Unsupported("brittle fracture (elements deleted) is not modelled by the cross-check solver")
    if study.type == "drop":
        point, normal, v, g = deck.resolve_drop(study, mesh)
        v0 = g * v                                 # m/s = mm/ms
        fric = study.drop.friction
    else:
        if not study.floor.enabled:
            raise Unsupported("an impact study without the rigid floor has nothing to hit")
        point = np.asarray(study.floor.point, float)
        normal = np.asarray(study.floor.normal, float)
        normal = normal / np.linalg.norm(normal)
        # gravity as the deck applies it: along drop.gravity_dir (found 2026-12-13: -floor normal was used here)
        g = np.asarray(study.drop.gravity_dir, float)
        g = g / (np.linalg.norm(g) or 1.0)
        v0 = np.asarray(body.initial_velocity, float)
        fric = study.floor.friction
    # a drop test always falls under gravity in the deck (deck.py: use_gravity = True for drops); the check does too
    use_g = study.run.gravity or study.type == "drop"
    grav = (9.80665e-3 * g) if use_g else np.zeros(3)   # mm/ms^2
    return X, T, used, body.material, point, normal, v0, fric, grav


def run(study, mesh, frames=None, log=None, stop=None):
    """Returns dict: t (ms), impulse (N s, along the floor normal), floor force (N), ke (J), ie (J),
    v_com (m/s), frames [(t, u (n,3) mm, vm MPa per node, peeq per node)], node map, info."""
    X, T, used, mat, p0, n, v0, mu, grav = _setup(study, mesh)
    E = mat["E"]                                   # GPa = kN/mm^2
    nu = mat["nu"]
    rho = mat["density"] * 1e-9                    # kg/mm^3
    from impactstudio.materials import Material
    M = Material.from_dict({k: v for k, v in mat.items() if k in Material.__dataclass_fields__})
    if M.yield_mpa > 0:
        A, B, nh = M.jc_params()
        A, B = A * 1e-3, B * 1e-3                  # MPa -> GPa
    else:
        A, B, nh = math.inf, 0.0, 1.0
    G = E / (2 * (1 + nu))
    K = E / (3 * (1 - 2 * nu))
    ne, nn = len(T), len(X)
    Xe = X[T]                                       # (ne,4,3)
    D = np.stack([Xe[:, 1] - Xe[:, 0], Xe[:, 2] - Xe[:, 0], Xe[:, 3] - Xe[:, 0]], axis=2)  # columns
    V0 = np.linalg.det(D) / 6.0
    if np.any(V0 <= 0):
        flip = V0 < 0
        T[flip] = T[flip][:, [0, 2, 1, 3]]
        Xe = X[T]
        D = np.stack([Xe[:, 1] - Xe[:, 0], Xe[:, 2] - Xe[:, 0], Xe[:, 3] - Xe[:, 0]], axis=2)
        V0 = np.linalg.det(D) / 6.0
    Dinv = np.linalg.inv(D)                         # rows = d(xi_k)/dX
    B0 = np.zeros((ne, 4, 3))
    B0[:, 1:, :] = Dinv
    B0[:, 0, :] = -Dinv.sum(axis=1)
    mass = np.bincount(T.ravel(), np.repeat(rho * V0 / 4, 4), nn)
    Vn = np.bincount(T.ravel(), np.repeat(V0 / 4, 4), nn)      # nodal volume for pressure averaging
    # stable time step: min altitude / dilatational speed
    areas = []
    for a, b, c in ((1, 2, 3), (0, 2, 3), (0, 1, 3), (0, 1, 2)):
        areas.append(0.5 * np.linalg.norm(np.cross(Xe[:, b] - Xe[:, a], Xe[:, c] - Xe[:, a]), axis=1))
    h = 3 * V0 / np.max(areas, axis=0)
    cd = math.sqrt((K + 4 * G / 3) / rho)           # mm/ms
    dt = 0.85 * float(h.min()) / cd
    t_end = study.run.end_time_ms
    if study.type == "drop":          # same end time as ImpactStudio's deck (deck.write)
        from impactstudio import deck as _dk
        t_end = float(study.drop.time_after_impact_ms) + _dk.drop_fall_ms(study, mesh)     # (as the deck; 2026-12-13)
    nsteps = int(math.ceil(t_end / dt))
    nframes = frames or study.run.frames
    frame_every = max(nsteps // max(nframes, 1), 1)
    hist_every = max(nsteps // 4000, 1)
    # state
    u = np.zeros((nn, 3))
    v = np.tile(v0, (nn, 1)).astype(float)
    eps_p = np.zeros((ne, 3, 3))
    peeq = np.zeros(ne)
    sig = np.zeros((ne, 3, 3))
    I3 = np.eye(3)
    imp_n = 0.0
    hist_t, hist_imp, hist_ke, hist_ie, hist_v = [], [], [], [], []
    frames_out = []
    W_int = 0.0
    f_int_prev = np.zeros((nn, 3))
    t = 0.0
    t0 = time.time()
    flat = T.ravel()

    def scatter(fe):                                  # (ne,4,3) -> (nn,3)
        out = np.empty((nn, 3))
        for k in range(3):
            out[:, k] = np.bincount(flat, fe[:, :, k].ravel(), nn)
        return out

    def node_avg(ve):                                 # element value -> nodal (volume weighted)
        return np.bincount(flat, np.repeat(ve * V0 / 4, 4), nn) / Vn

    import os
    try:
        from . import _kernels as KN
    except Exception:  # noqa: BLE001 - numba missing: numpy reference path
        KN = None
    if os.environ.get("SS_EXPLICIT_NUMPY"):
        KN = None
    Rb, epsb, thb_ = np.zeros((ne, 3, 3)), np.zeros((ne, 3, 3)), np.zeros(ne)
    feb, vmb = np.zeros((ne, 4, 3)), np.zeros(ne)
    T32 = np.ascontiguousarray(T)
    plastic = math.isfinite(A)
    Ap = A if plastic else 0.0

    def internal(u):
        nonlocal sig
        if KN is None:
            return internal_numpy(u)
        KN.strain(X + u, T32, B0, Rb, epsb, thb_)
        thn = node_avg(thb_)
        dth = thn[T].mean(axis=1) - thb_
        KN.stress(epsb, dth, eps_p, peeq, Rb, B0, V0, G, K, Ap, B, nh, plastic, sig, feb, vmb)
        return scatter(feb), None

    def internal_numpy(u):
        nonlocal eps_p, peeq, sig
        x = (X + u)[T]
        F = np.einsum("eai,eaj->eij", x, B0)
        W_, S_, Vt = np.linalg.svd(F)
        R = W_ @ Vt
        neg = np.linalg.det(R) < 0
        if np.any(neg):
            W_[neg, :, 2] *= -1
            R[neg] = W_[neg] @ Vt[neg]
        U = np.einsum("eki,ekj->eij", R, F)
        eps = 0.5 * (U + np.transpose(U, (0, 2, 1))) - I3
        # averaged nodal volumetric strain (ANP)
        th = np.trace(eps, axis1=1, axis2=2)
        thn = node_avg(th)
        thb = thn[T].mean(axis=1)
        eps = eps + ((thb - th) / 3.0)[:, None, None] * I3
        ee = eps - eps_p
        tre = np.trace(ee, axis1=1, axis2=2)
        dev = ee - (tre / 3)[:, None, None] * I3
        s_tr = 2 * G * dev
        q = np.sqrt(1.5 * np.einsum("eij,eij->e", s_tr, s_tr))
        if math.isfinite(A):
            # yield at A on first loading (0^n = 0): the 1e-12 clamp belongs in the derivative only (found 2026-12-13:
            # A + B 1e-12^n - +60 MPa for 4140, n = 0.1 - delayed yielding against OpenRadioss's law 2)
            sy = A + B * np.power(np.maximum(peeq, 0.0), nh)
            yld = q > sy
            if np.any(yld):
                qy, py = q[yld], peeq[yld].copy()
                dg = np.zeros_like(qy)
                for _ in range(25):                    # Newton on q - 3G dg - sy(p + dg) = 0
                    pe = np.maximum(py + dg, 1e-12)
                    r = qy - 3 * G * dg - (A + B * np.maximum(py + dg, 0.0) ** nh)
                    dr = -3 * G - B * nh * pe ** (nh - 1)
                    step = r / dr
                    dg = np.maximum(dg - step, 0.0)
                    if np.max(np.abs(step)) < 1e-14:
                        break
                nrm = s_tr[yld] / qy[:, None, None]
                eps_p[yld] += 1.5 * dg[:, None, None] * nrm
                peeq[yld] = py + dg
                ee = eps - eps_p
                tre = np.trace(ee, axis1=1, axis2=2)
                dev = ee - (tre / 3)[:, None, None] * I3
                s_tr = 2 * G * dev
        sig = s_tr + (K * tre)[:, None, None] * I3
        P = np.einsum("eij,ejk->eik", R, sig)
        fe = V0[:, None, None] * np.einsum("eij,eaj->eai", P, B0)
        return scatter(fe), eps

    vm_peak = 0.0
    f_int, _ = internal(u)
    a = -f_int / mass[:, None] + grav
    for step in range(nsteps + 1):
        if stop is not None and stop():
            raise RuntimeError("stopped")
        if step % hist_every == 0 or step % frame_every == 0 or step == nsteps:
            if not np.isfinite(u).all():
                # elements turned inside out (crushed): this solver keeps every element and uses small strains per
                # element, so it cannot follow the deformation any further - say so (2026-12-10: Abaqus copper rod)
                raise Unsupported(f"the check solver cannot follow this deformation: elements were crushed inside "
                                  f"out at t = {t:.4g} ms (it uses small strains per element and does not delete "
                                  f"elements)")
            ke = 0.5 * float(np.sum(mass[:, None] * v ** 2))           # kg mm^2/ms^2 = J
            hist_t.append(t)
            hist_imp.append(imp_n)
            hist_ke.append(ke)
            hist_ie.append(W_int)
            hist_v.append(float((mass[:, None] * v).sum(0) @ n / mass.sum()))
            if step % frame_every == 0:
                s = sig
                vm_e = np.sqrt(1.5 * np.einsum("eij,eij->e", s - np.trace(s, axis1=1, axis2=2)[:, None, None] / 3 * I3,
                                               s - np.trace(s, axis1=1, axis2=2)[:, None, None] / 3 * I3)) * 1000.0
                frames_out.append((t, u.copy(), node_avg(vm_e), node_avg(peeq)))
                vm_peak = max(vm_peak, float(vm_e.max()))
            if log and step % (frame_every * 5) == 0:
                log(f"explicit check: t = {t:.4f} / {t_end:g} ms, {time.time() - t0:.0f} s")
        if step == nsteps:
            break
        # central difference
        v_half = v + 0.5 * dt * a
        du = dt * v_half
        u_new = u + du
        # rigid floor (kinematic)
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
        f_new, _ = internal(u_new)
        W_int += 0.5 * float(np.sum((f_int + f_new) * (u_new - u)))   # kN mm = J
        f_int = f_new
        u = u_new
        a = -f_int / mass[:, None] + grav
        v = v_half + 0.5 * dt * a
        t += dt
    th = np.array(hist_t)
    imp = np.array(hist_imp)
    force = np.gradient(imp, th) * 1000.0 if len(th) > 2 else np.zeros_like(th)
    return {"t": th, "impulse": imp, "force": np.maximum(force, 0), "ke": np.array(hist_ke),
            "ie": np.array(hist_ie), "v_n": np.array(hist_v), "frames": frames_out, "nodes": X, "tets": T,
            "used": used, "mass": float(mass.sum()), "v0": v0, "normal": n, "peeq_max": float(peeq.max()),
            "g_n": float(np.dot(grav, n)) * 1e3,          # gravity along the floor normal, m/s^2
            "vm_max": vm_peak,
            "info": f"{ne} tets, dt {dt * 1000:.4f} us, {nsteps} steps, {time.time() - t0:.0f} s"}
