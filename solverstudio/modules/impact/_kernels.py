"""numba kernels for explicit.py (same mathematics as the numpy reference path in explicit.internal_numpy).

Per-element material data come in per body (index matb[e]); deleted (eroded) elements are skipped (alive[e] = 0).
"""
import math

import numpy as np
from numba import njit, prange


EXT = 0.02             # contact: a triangle reaches this part of its size beyond its edges
OPPOSE = 0.05          # contact: one of the node's own faces must look at the triangle by more than this (- cosine)


@njit(cache=True, inline="always")
def _inv3(a, out):
    det = (a[0, 0] * (a[1, 1] * a[2, 2] - a[1, 2] * a[2, 1]) - a[0, 1] * (a[1, 0] * a[2, 2] - a[1, 2] * a[2, 0])
           + a[0, 2] * (a[1, 0] * a[2, 1] - a[1, 1] * a[2, 0]))
    out[0, 0] = (a[1, 1] * a[2, 2] - a[1, 2] * a[2, 1]) / det
    out[0, 1] = (a[0, 2] * a[2, 1] - a[0, 1] * a[2, 2]) / det
    out[0, 2] = (a[0, 1] * a[1, 2] - a[0, 2] * a[1, 1]) / det
    out[1, 0] = (a[1, 2] * a[2, 0] - a[1, 0] * a[2, 2]) / det
    out[1, 1] = (a[0, 0] * a[2, 2] - a[0, 2] * a[2, 0]) / det
    out[1, 2] = (a[0, 2] * a[1, 0] - a[0, 0] * a[1, 2]) / det
    out[2, 0] = (a[1, 0] * a[2, 1] - a[1, 1] * a[2, 0]) / det
    out[2, 1] = (a[0, 1] * a[2, 0] - a[0, 0] * a[2, 1]) / det
    out[2, 2] = (a[0, 0] * a[1, 1] - a[0, 1] * a[1, 0]) / det
    return det


@njit(parallel=True, cache=True)
def strain(x, T, B0, alive, R_out, eps_out, th_out, Ui_out):
    """Per element: rotation R and logarithmic (Hencky) strain ln U of F = R U, its trace (ln J), and U^-1.
    (Until 2026-12-14 the strain was U - I: engineering strain, which ran 21 % ahead of the log strain at 50 %
    stretch - found by tests/bench_impact_b5.py E1, the first element deleted at 0.50 instead of 0.66 ms.)"""
    ne = T.shape[0]
    for e in prange(ne):
        if not alive[e]:
            th_out[e] = 0.0
            for i in range(3):
                for j in range(3):
                    R_out[e, i, j] = 1.0 if i == j else 0.0
                    eps_out[e, i, j] = 0.0
                    Ui_out[e, i, j] = 1.0 if i == j else 0.0
            continue
        F = np.zeros((3, 3))
        for a in range(4):
            n = T[e, a]
            for i in range(3):
                for j in range(3):
                    F[i, j] += x[n, i] * B0[e, a, j]
        detF = (F[0, 0] * (F[1, 1] * F[2, 2] - F[1, 2] * F[2, 1]) - F[0, 1] * (F[1, 0] * F[2, 2] - F[1, 2] * F[2, 0])
                + F[0, 2] * (F[1, 0] * F[2, 1] - F[1, 1] * F[2, 0]))
        if not detF > 0.0:
            # an element turned inside out: the polar iteration would converge to a mirror (det R = -1) and treat it
            # as a compressed one (found 2026-12-13). NaN makes the run's finite check refuse it, as the numpy path.
            th_out[e] = np.nan
            for i in range(3):
                for j in range(3):
                    R_out[e, i, j] = np.nan
                    eps_out[e, i, j] = np.nan
                    Ui_out[e, i, j] = np.nan
            continue
        # polar decomposition, Higham iteration R <- (R + R^-T) / 2
        R = F.copy()
        Ri = np.zeros((3, 3))
        for it in range(30):
            _inv3(R, Ri)
            diff = 0.0
            for i in range(3):
                for j in range(3):
                    v = 0.5 * (R[i, j] + Ri[j, i])
                    diff = max(diff, abs(v - R[i, j]))
                    R[i, j] = v
            if diff < 1e-13:
                break
        U = np.zeros((3, 3))
        for i in range(3):
            for j in range(3):
                u = 0.0
                ut = 0.0
                for k in range(3):
                    u += R[k, i] * F[k, j]
                    ut += R[k, j] * F[k, i]
                U[i, j] = 0.5 * (u + ut)
        w, Q = np.linalg.eigh(U)
        tr = 0.0
        for i in range(3):
            for j in range(3):
                lv = 0.0
                iv = 0.0
                for k in range(3):
                    lv += Q[i, k] * math.log(w[k]) * Q[j, k]
                    iv += Q[i, k] * Q[j, k] / w[k]
                eps_out[e, i, j] = lv
                Ui_out[e, i, j] = iv
            tr += eps_out[e, i, i]
        R_out[e] = R
        th_out[e] = tr


@njit(cache=True, inline="always")
def fail_strain(D, eps0, fmin, triax, rate, hot):
    """Johnson-Cook failure strain as ImpactStudio's /FAIL/JOHNSON card defines it: [D1 + D2 exp(D3 sigma*)]
    [1 + D4 ln(max(rate / eps0, 1))] [1 + D5 T*], floored at EPSF_MIN. rate: plastic strain rate (1/ms), eps0 in 1/ms
    (0: no rate term); hot: T*, 0 where the material has no temperature term."""
    ef = D[0] + D[1] * math.exp(D[2] * triax)
    if D[3] != 0.0 and eps0 > 0.0:
        ef *= 1.0 + D[3] * math.log(max(rate / eps0, 1.0))
    ef *= 1.0 + D[4] * hot
    return max(ef, fmin)


@njit(cache=True, inline="always")
def t_star(kind, h, temp):
    """(T - T_room) / (T_melt - T_room), 0 .. 1; 0 for a material without a temperature term."""
    if kind != 1 or h[6] <= h[7]:
        return 0.0
    return min(max((temp - h[7]) / (h[6] - h[7]), 0.0), 1.0)


@njit(cache=True, inline="always")
def flow(kind, h, p, rate, hot):
    """Flow stress (GPa) at the plastic strain p and its slope over p, at a plastic strain rate (1/ms) and T* = hot.
    kind 1: Johnson & Cook's (A + B p^n) (1 + C ln(max(rate / rate0, 1))) (1 - T*^m), h = [A, B, n, C, rate0, m, T_melt,
    T_room, rho cp]; kind 2: the curve through yield strength, tensile strength and the strain at it, h = [sy, p0, pu,
    st, c, x, q] (the formula of impactstudio/hardening.py; OpenRadioss gets it as a table).
    Third value: the slope over ln(rate)."""
    if kind == 2:
        if p <= h[1]:
            return h[0], 0.0, 0.0
        if p < h[2]:
            d = h[2] - h[1]
            g = math.exp(h[5] * (h[2] - p) / d)
            return h[3] - h[4] * (g - 1.0), h[4] * h[5] / d * g, 0.0
        y = h[3] * (p / h[2]) ** h[6]
        return y, h[6] * y / p, 0.0
    f = 1.0 - hot ** h[5] if hot > 0.0 else 1.0
    c = 0.0
    if h[3] != 0.0 and h[4] > 0.0 and rate > h[4]:
        c = h[3] * math.log(rate / h[4])
    # (0^n = 0: yield at A on first loading; 2026-12-13)
    s = h[0] + (h[1] * p ** h[2] if p > 0.0 else 0.0)
    y = s * (1.0 + c) * f
    return y, h[1] * h[2] * max(p, 1e-12) ** (h[2] - 1.0) * (1.0 + c) * f, (s * h[3] * f if c > 0.0 else 0.0)


@njit(cache=True, inline="always")
def plastic_step(kind, h, G, q, p0, dt, hot):
    """Plastic strain of this step (radial return): q - 3 G dg = Y(p0 + dg, dg / dt). The left side falls and the right
    side rises with dg, so there is one answer, between 0 and (q - Y(p0)) / 3 G: Newton, halved when it leaves that
    range."""
    y, slope, sr = flow(kind, h, p0, 0.0, hot)
    if q <= y:
        return 0.0
    lo, hi = 0.0, (q - y) / (3.0 * G)
    dg = hi
    for it in range(80):
        y, slope, sr = flow(kind, h, p0 + dg, dg / dt, hot)
        r = q - 3.0 * G * dg - y
        if r > 0.0:
            lo = dg
        else:
            hi = dg
        st = r / (3.0 * G + slope + sr / dg)
        if abs(st) < 1e-14:
            return dg + st
        dg += st
        if not (dg > lo and dg < hi):
            dg = 0.5 * (lo + hi)
    return dg


@njit(cache=True, inline="always")
def largest_principal(s):
    """Largest eigenvalue of a symmetric 3 x 3 tensor (closed form)."""
    m = (s[0, 0] + s[1, 1] + s[2, 2]) / 3.0
    a, b, c = s[0, 0] - m, s[1, 1] - m, s[2, 2] - m
    d, e, f = s[0, 1], s[1, 2], s[0, 2]
    p2 = (a * a + b * b + c * c + 2.0 * (d * d + e * e + f * f)) / 6.0
    if p2 <= 0.0:
        return m
    p = math.sqrt(p2)
    det = a * (b * c - e * e) - d * (d * c - e * f) + f * (d * e - b * f)
    r = min(max(0.5 * det / (p2 * p), -1.0), 1.0)
    return m + 2.0 * p * math.cos(math.acos(r) / 3.0)


@njit(parallel=True, cache=True)
def stress(eps, dth, eps_p, peeq, R, Ui, B0, V0, matb, Gb, Kb, kindb, hb, failb, Db, eps0b, fminb, brb, alive, dmg,
           temp, dt, sig_out, fe_out, vm_out, killed):
    ne = eps.shape[0]
    for e in prange(ne):
        killed[e] = 0
        if not alive[e]:
            vm_out[e] = 0.0
            for i in range(3):
                for j in range(3):
                    sig_out[e, i, j] = 0.0
            for a in range(4):
                for i in range(3):
                    fe_out[e, a, i] = 0.0
            continue
        b = matb[e]
        G, K = Gb[b], Kb[b]
        ee = np.zeros((3, 3))
        for i in range(3):
            for j in range(3):
                ee[i, j] = eps[e, i, j] + (dth[e] / 3.0 if i == j else 0.0) - eps_p[e, i, j]
        tre = ee[0, 0] + ee[1, 1] + ee[2, 2]
        s = np.zeros((3, 3))
        q2 = 0.0
        for i in range(3):
            for j in range(3):
                s[i, j] = 2 * G * (ee[i, j] - (tre / 3.0 if i == j else 0.0))
                q2 += s[i, j] * s[i, j]
        q = math.sqrt(1.5 * q2)
        dg = 0.0
        hot = 0.0
        if kindb[b]:
            p0 = peeq[e]
            hot = t_star(kindb[b], hb[b], temp[e])
            dg = plastic_step(kindb[b], hb[b], G, q, p0, dt, hot)
            if dg > 0.0:
                for i in range(3):
                    for j in range(3):
                        eps_p[e, i, j] += 1.5 * dg * s[i, j] / q
                peeq[e] = p0 + dg
                f = (q - 3 * G * dg) / q
                for i in range(3):
                    for j in range(3):
                        s[i, j] *= f
                q = q - 3 * G * dg
                if kindb[b] == 1 and hb[b, 8] > 0.0:
                    temp[e] += q * dg / hb[b, 8]            # all plastic work heats the element (adiabatic, as law 2)
                    hot = t_star(kindb[b], hb[b], temp[e])
        vm_out[e] = q
        for i in range(3):
            for j in range(3):
                sig_out[e, i, j] = s[i, j] + (K * tre if i == j else 0.0)
        # a brittle element goes when its largest principal stress (true stress, tension positive) reaches the strength
        gone = brb[b] > 0.0 and largest_principal(sig_out[e]) * math.exp(-tre) >= brb[b]
        if gone or (failb[b] and dg > 0.0):
            if not gone:
                # damage sum(d eps_p / eps_f(sigma*)), sigma* = mean stress / von Mises (tension positive)
                triax = (K * tre) / q if q > 0.0 else 0.0
                dmg[e] += dg / fail_strain(Db[b], eps0b[b], fminb[b], triax, dg / dt, hot)
            if gone or dmg[e] >= 1.0:
                alive[e] = 0
                killed[e] = 1
                vm_out[e] = 0.0
                for i in range(3):
                    for j in range(3):
                        sig_out[e, i, j] = 0.0
                for a in range(4):
                    for i in range(3):
                        fe_out[e, a, i] = 0.0
                continue
        # first Piola-Kirchhoff stress from the (Kirchhoff) Hencky stress: P = R tau U^-1 ; f_a = V0 P B0_a
        P = np.zeros((3, 3))
        for i in range(3):
            for j in range(3):
                acc = 0.0
                for k in range(3):
                    sk = 0.0
                    for l in range(3):
                        sk += sig_out[e, k, l] * Ui[e, l, j]
                    acc += R[e, i, k] * sk
                P[i, j] = acc
        for a in range(4):
            for i in range(3):
                acc = 0.0
                for j in range(3):
                    acc += P[i, j] * B0[e, a, j]
                fe_out[e, a, i] = V0[e] * acc


@njit(parallel=True, cache=True)
def viscous(th, th_old, dt, h, c, rho0, V0, R, Ui, B0, alive, b1, b2, fe):
    """Bulk viscosity: the pressure b1 rho c L r (both ways) and rho (b2 L r)^2 (in compression only) against the rate r
    of the element's volumetric strain, added to its nodal forces. th, th_old: ln J now and one step ago; L: the
    element's smallest altitude. As a Kirchhoff stress its density is the undeformed one."""
    for e in prange(th.shape[0]):
        if not alive[e]:
            continue
        r = (th[e] - th_old[e]) / dt
        if r == 0.0:
            continue
        s = b1 * rho0[e] * c[e] * h[e] * r
        if r < 0.0:
            s -= rho0[e] * (b2 * h[e] * r) ** 2
        s *= V0[e]
        for a in range(4):
            for i in range(3):
                acc = 0.0
                for k in range(3):
                    g = 0.0
                    for j in range(3):
                        g += Ui[e, k, j] * B0[e, a, j]
                    acc += R[e, i, k] * g
                fe[e, a, i] += s * acc


@njit(parallel=True, cache=True)
def altitudes(x, T, alive, h_out):
    """Smallest altitude of each live tetrahedron in the current configuration (3 V / largest face area)."""
    ne = T.shape[0]
    for e in prange(ne):
        if not alive[e]:
            h_out[e] = np.inf
            continue
        p0, p1, p2, p3 = T[e, 0], T[e, 1], T[e, 2], T[e, 3]
        a = np.empty(3)
        b = np.empty(3)
        c = np.empty(3)
        for i in range(3):
            a[i] = x[p1, i] - x[p0, i]
            b[i] = x[p2, i] - x[p0, i]
            c[i] = x[p3, i] - x[p0, i]
        vol = abs(a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
                  + a[2] * (b[0] * c[1] - b[1] * c[0])) / 6.0
        amax = 0.0
        for (q0, q1, q2) in ((p1, p2, p3), (p0, p2, p3), (p0, p1, p3), (p0, p1, p2)):
            ux = x[q1, 0] - x[q0, 0]
            uy = x[q1, 1] - x[q0, 1]
            uz = x[q1, 2] - x[q0, 2]
            vx = x[q2, 0] - x[q0, 0]
            vy = x[q2, 1] - x[q0, 1]
            vz = x[q2, 2] - x[q0, 2]
            cx = uy * vz - uz * vy
            cy = uz * vx - ux * vz
            cz = ux * vy - uy * vx
            amax = max(amax, 0.5 * math.sqrt(cx * cx + cy * cy + cz * cz))
        h_out[e] = 3.0 * vol / amax if amax > 0.0 else 0.0


@njit(cache=True)
def contact(x, v, mass, snodes, sbody, ptr, near, tris, tbody, kt, depth, mu, xi, dt, cell, x0, rex, own, f_out,
            f_dis):
    """Penalty node-to-surface contact between different bodies (both ways: every surface node of a body against the
    surface triangles of every other body) and, with own = True, of a body with itself. A node that has passed through
    a triangle by less than that triangle's search depth is pushed back along the triangle's outward normal with
    k * penetration, and against the speed at which the two close or open with the fraction xi of that spring's critical
    damping (never pulled back); the reaction goes to the triangle's corners by the barycentric weights of the contact
    point (momentum is conserved exactly). Coulomb friction mu on the relative sliding velocity, limited so that it
    cannot reverse the sliding in one step. Search: a uniform grid of cell size `cell` over the triangles' boxes (grown
    by their depth). A triangle counts only when one of the node's own faces (near[ptr[s]:ptr[s + 1]]) looks at it: a
    node on the rim of an end face lies on the plane of the other part's side face as well, was handed to that one and
    went through the end face (2026-12-25). Each triangle is taken EXT larger than it is, so that such a node is not
    lost between the two. A triangle of the node's own body counts only when, in the undeformed part x0, the node stood
    in front of it across a gap (by more than a tenth of rex / 2) or more than rex away: a node's own surroundings and
    the far side of a thin wall are never in contact (2026-12-25).
    f_dis: the part of f_out that takes energy away (damping, friction). Returns the number of contacting nodes, the
    penalty energy stored, k p^2 / 2 (J), and how many of the nodes touch their own body."""
    nt = tris.shape[0]
    ns = snodes.shape[0]
    if nt == 0 or ns == 0:
        return 0, 0.0, 0
    lo = np.empty(3)
    hi = np.empty(3)
    for i in range(3):
        lo[i] = 1e300
        hi[i] = -1e300
    for s in range(ns):
        for i in range(3):
            lo[i] = min(lo[i], x[snodes[s], i])
            hi[i] = max(hi[i], x[snodes[s], i])
    nc = np.empty(3, np.int64)
    for i in range(3):
        nc[i] = max(1, min(int((hi[i] - lo[i]) / cell) + 1, 256))
    ncell = nc[0] * nc[1] * nc[2]
    tlo = np.empty((nt, 3), np.int64)
    thi = np.empty((nt, 3), np.int64)
    count = np.zeros(ncell + 1, np.int64)
    for t in range(nt):
        for i in range(3):
            mn = min(x[tris[t, 0], i], x[tris[t, 1], i], x[tris[t, 2], i]) - depth[t]
            mx = max(x[tris[t, 0], i], x[tris[t, 1], i], x[tris[t, 2], i]) + depth[t]
            tlo[t, i] = max(0, min(int((mn - lo[i]) / cell), nc[i] - 1))
            thi[t, i] = max(0, min(int((mx - lo[i]) / cell), nc[i] - 1))
        for ia in range(tlo[t, 0], thi[t, 0] + 1):
            for ib in range(tlo[t, 1], thi[t, 1] + 1):
                for ic in range(tlo[t, 2], thi[t, 2] + 1):
                    count[(ia * nc[1] + ib) * nc[2] + ic + 1] += 1
    for c in range(ncell):
        count[c + 1] += count[c]
    fill = count[:-1].copy()
    lst = np.empty(count[ncell], np.int64)
    for t in range(nt):
        for ia in range(tlo[t, 0], thi[t, 0] + 1):
            for ib in range(tlo[t, 1], thi[t, 1] + 1):
                for ic in range(tlo[t, 2], thi[t, 2] + 1):
                    c = (ia * nc[1] + ib) * nc[2] + ic
                    lst[fill[c]] = t
                    fill[c] += 1
    ncon = 0
    nself = 0
    energy = 0.0
    nrm = np.zeros((nt, 3))
    for t in range(nt):
        a, b_, cc = tris[t, 0], tris[t, 1], tris[t, 2]
        e1x, e1y, e1z = x[b_, 0] - x[a, 0], x[b_, 1] - x[a, 1], x[b_, 2] - x[a, 2]
        e2x, e2y, e2z = x[cc, 0] - x[a, 0], x[cc, 1] - x[a, 1], x[cc, 2] - x[a, 2]
        nx, ny, nz = e1y * e2z - e1z * e2y, e1z * e2x - e1x * e2z, e1x * e2y - e1y * e2x
        nn = math.sqrt(nx * nx + ny * ny + nz * nz)
        if nn > 0.0:
            nrm[t, 0], nrm[t, 1], nrm[t, 2] = nx / nn, ny / nn, nz / nn
    for s in range(ns):
        n = snodes[s]
        cidx = np.empty(3, np.int64)
        for i in range(3):
            cidx[i] = max(0, min(int((x[n, i] - lo[i]) / cell), nc[i] - 1))
        c = (cidx[0] * nc[1] + cidx[1]) * nc[2] + cidx[2]
        best = -1
        bestd = -1e300
        bw0 = 0.0
        bw1 = 0.0
        bw2 = 0.0
        bnx = 0.0
        bny = 0.0
        bnz = 0.0
        for k in range(count[c], count[c + 1]):
            t = lst[k]
            a, b_, cc = tris[t, 0], tris[t, 1], tris[t, 2]
            mine = tbody[t] == sbody[s]
            if mine and not own:
                continue
            e1x = x[b_, 0] - x[a, 0]
            e1y = x[b_, 1] - x[a, 1]
            e1z = x[b_, 2] - x[a, 2]
            e2x = x[cc, 0] - x[a, 0]
            e2y = x[cc, 1] - x[a, 1]
            e2z = x[cc, 2] - x[a, 2]
            nx, ny, nz = nrm[t, 0], nrm[t, 1], nrm[t, 2]
            if nx == 0.0 and ny == 0.0 and nz == 0.0:
                continue
            px = x[n, 0] - x[a, 0]
            py = x[n, 1] - x[a, 1]
            pz = x[n, 2] - x[a, 2]
            d = px * nx + py * ny + pz * nz
            if d >= 0.0 or d < -depth[t] or d <= bestd:
                continue
            # barycentric coordinates of the projection
            qx = px - d * nx
            qy = py - d * ny
            qz = pz - d * nz
            d00 = e1x * e1x + e1y * e1y + e1z * e1z
            d01 = e1x * e2x + e1y * e2y + e1z * e2z
            d11 = e2x * e2x + e2y * e2y + e2z * e2z
            d20 = qx * e1x + qy * e1y + qz * e1z
            d21 = qx * e2x + qy * e2y + qz * e2z
            den = d00 * d11 - d01 * d01
            if den <= 0.0:
                continue
            w1 = (d11 * d20 - d01 * d21) / den
            w2 = (d00 * d21 - d01 * d20) / den
            w0 = 1.0 - w1 - w2
            if w0 < -EXT or w1 < -EXT or w2 < -EXT:
                continue
            looks = 1.0
            for i in range(ptr[s], ptr[s + 1]):
                o = near[i]
                looks = min(looks, nrm[o, 0] * nx + nrm[o, 1] * ny + nrm[o, 2] * nz)
            if looks > -OPPOSE:
                continue
            if mine:
                # the undeformed part: how far apart, and on which side of the triangle
                g1x, g1y, g1z = x0[b_, 0] - x0[a, 0], x0[b_, 1] - x0[a, 1], x0[b_, 2] - x0[a, 2]
                g2x, g2y, g2z = x0[cc, 0] - x0[a, 0], x0[cc, 1] - x0[a, 1], x0[cc, 2] - x0[a, 2]
                hx, hy, hz = g1y * g2z - g1z * g2y, g1z * g2x - g1x * g2z, g1x * g2y - g1y * g2x
                r2 = 0.0
                for i in range(3):
                    r2 += (x0[n, i] - (x0[a, i] + x0[b_, i] + x0[cc, i]) / 3.0) ** 2
                front = ((x0[n, 0] - x0[a, 0]) * hx + (x0[n, 1] - x0[a, 1]) * hy
                         + (x0[n, 2] - x0[a, 2]) * hz) / math.sqrt(hx * hx + hy * hy + hz * hz)
                if front < 0.05 * rex[t] and r2 < rex[t] * rex[t]:
                    continue
            best = t
            bestd = d
            bw0, bw1, bw2 = w0, w1, w2
            bnx, bny, bnz = nx, ny, nz
        if best < 0:
            continue
        t = best
        a, b_, cc = tris[t, 0], tris[t, 1], tris[t, 2]
        ms = mass[n]
        mm = min(mass[a], mass[b_], mass[cc])
        k = min(kt[t], 0.2 * min(ms, mm) / (dt * dt))
        pen = -bestd
        fn = k * pen
        energy += 0.5 * k * pen * pen
        rvx = v[n, 0] - (bw0 * v[a, 0] + bw1 * v[b_, 0] + bw2 * v[cc, 0])
        rvy = v[n, 1] - (bw0 * v[a, 1] + bw1 * v[b_, 1] + bw2 * v[cc, 1])
        rvz = v[n, 2] - (bw0 * v[a, 2] + bw1 * v[b_, 2] + bw2 * v[cc, 2])
        vn = rvx * bnx + rvy * bny + rvz * bnz
        # (the mass that moves against the node at the contact point: 1 / sum(w^2 / m))
        mt = 1.0 / (bw0 * bw0 / mass[a] + bw1 * bw1 / mass[b_] + bw2 * bw2 / mass[cc])
        fd = max(-2.0 * xi * math.sqrt(k * ms * mt / (ms + mt)) * vn, -fn)
        dx, dy, dz = fd * bnx, fd * bny, fd * bnz
        fn += fd
        if mu > 0.0:
            tx = rvx - vn * bnx
            ty = rvy - vn * bny
            tz = rvz - vn * bnz
            vt = math.sqrt(tx * tx + ty * ty + tz * tz)
            if vt > 0.0:
                ft = min(mu * fn, 0.5 * ms * vt / dt)
                dx -= ft * tx / vt
                dy -= ft * ty / vt
                dz -= ft * tz / vt
        for i, w_ in ((n, 1.0), (a, -bw0), (b_, -bw1), (cc, -bw2)):
            f_dis[i, 0] += w_ * dx
            f_dis[i, 1] += w_ * dy
            f_dis[i, 2] += w_ * dz
        fx, fy, fz = k * pen * bnx + dx, k * pen * bny + dy, k * pen * bnz + dz
        f_out[n, 0] += fx
        f_out[n, 1] += fy
        f_out[n, 2] += fz
        f_out[a, 0] -= bw0 * fx
        f_out[a, 1] -= bw0 * fy
        f_out[a, 2] -= bw0 * fz
        f_out[b_, 0] -= bw1 * fx
        f_out[b_, 1] -= bw1 * fy
        f_out[b_, 2] -= bw1 * fz
        f_out[cc, 0] -= bw2 * fx
        f_out[cc, 1] -= bw2 * fy
        f_out[cc, 2] -= bw2 * fz
        ncon += 1
        if tbody[t] == sbody[s]:
            nself += 1
    return ncon, energy, nself
