"""numba kernels for explicit.py (same mathematics as the numpy reference path in explicit.internal_numpy).

Per-element material data come in per body (index matb[e]); deleted (eroded) elements are skipped (alive[e] = 0).
"""
import math

import numpy as np
from numba import njit, prange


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
def fail_strain(D, eps0, fmin, triax, rate):
    """Johnson-Cook failure strain as ImpactStudio's /FAIL/JOHNSON card defines it: [D1 + D2 exp(D3 sigma*)]
    [1 + D4 ln(max(rate / eps0, 1))] [1 + D5 T*] with T* = 0 (no heating is written for these sets), floored at
    EPSF_MIN. rate: plastic strain rate (1/ms), eps0 in 1/ms (0: no rate term)."""
    ef = D[0] + D[1] * math.exp(D[2] * triax)
    if D[3] != 0.0 and eps0 > 0.0:
        ef *= 1.0 + D[3] * math.log(max(rate / eps0, 1.0))
    return max(ef, fmin)


@njit(parallel=True, cache=True)
def stress(eps, dth, eps_p, peeq, R, Ui, B0, V0, matb, Gb, Kb, Ab, Bb, nb, plb, failb, Db, eps0b, fminb, alive, dmg,
           dt, sig_out, fe_out, vm_out, killed):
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
        if plb[b]:
            A, B, nh = Ab[b], Bb[b], nb[b]
            p0 = peeq[e]
            sy = A + B * max(p0, 0.0) ** nh                # (0^n = 0: yield at A; 2026-12-13)
            if q > sy:
                for it in range(40):
                    pe = max(p0 + dg, 1e-12)
                    r = q - 3 * G * dg - (A + B * max(p0 + dg, 0.0) ** nh)
                    dr = -3 * G - B * nh * pe ** (nh - 1)
                    st = r / dr
                    dg = max(dg - st, 0.0)
                    if abs(st) < 1e-14:
                        break
                for i in range(3):
                    for j in range(3):
                        eps_p[e, i, j] += 1.5 * dg * s[i, j] / q
                peeq[e] = p0 + dg
                f = (q - 3 * G * dg) / q
                for i in range(3):
                    for j in range(3):
                        s[i, j] *= f
                q = q - 3 * G * dg
        vm_out[e] = q
        for i in range(3):
            for j in range(3):
                sig_out[e, i, j] = s[i, j] + (K * tre if i == j else 0.0)
        if failb[b] and dg > 0.0:
            # damage sum(d eps_p / eps_f(sigma*)), sigma* = mean stress / von Mises (tension positive)
            triax = (K * tre) / q if q > 0.0 else 0.0
            ef = fail_strain(Db[b], eps0b[b], fminb[b], triax, dg / dt)
            dmg[e] += dg / ef
            if dmg[e] >= 1.0:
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
def contact(x, v, mass, snodes, sbody, tris, tbody, talive, kt, depth, mu, dt, cell, f_out):
    """Penalty node-to-surface contact between different bodies (both ways: every surface node of a body against the
    surface triangles of every other body). A node that has passed through a live triangle of another body by less
    than that triangle's search depth is pushed back along the triangle's outward normal with k * penetration; the
    reaction goes to the triangle's corners by the barycentric weights of the contact point (momentum is conserved
    exactly). Coulomb friction mu on the relative sliding velocity, limited so that it cannot reverse the sliding in
    one step. Search: a uniform grid of cell size `cell` over the triangles' boxes (grown by their depth).
    Returns the number of contacting nodes and the penalty energy stored, k p^2 / 2 (J)."""
    nt = tris.shape[0]
    ns = snodes.shape[0]
    if nt == 0 or ns == 0:
        return 0, 0.0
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
        if not talive[t]:
            tlo[t, 0] = 1
            thi[t, 0] = 0
            continue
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
        if not talive[t]:
            continue
        for ia in range(tlo[t, 0], thi[t, 0] + 1):
            for ib in range(tlo[t, 1], thi[t, 1] + 1):
                for ic in range(tlo[t, 2], thi[t, 2] + 1):
                    c = (ia * nc[1] + ib) * nc[2] + ic
                    lst[fill[c]] = t
                    fill[c] += 1
    ncon = 0
    energy = 0.0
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
            if tbody[t] == sbody[s]:
                continue
            a, b_, cc = tris[t, 0], tris[t, 1], tris[t, 2]
            e1x = x[b_, 0] - x[a, 0]
            e1y = x[b_, 1] - x[a, 1]
            e1z = x[b_, 2] - x[a, 2]
            e2x = x[cc, 0] - x[a, 0]
            e2y = x[cc, 1] - x[a, 1]
            e2z = x[cc, 2] - x[a, 2]
            nx = e1y * e2z - e1z * e2y
            ny = e1z * e2x - e1x * e2z
            nz = e1x * e2y - e1y * e2x
            nn = math.sqrt(nx * nx + ny * ny + nz * nz)
            if nn <= 0.0:
                continue
            nx /= nn
            ny /= nn
            nz /= nn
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
            tol = -1e-6
            if w0 < tol or w1 < tol or w2 < tol:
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
        fx = fn * bnx
        fy = fn * bny
        fz = fn * bnz
        if mu > 0.0:
            rvx = v[n, 0] - (bw0 * v[a, 0] + bw1 * v[b_, 0] + bw2 * v[cc, 0])
            rvy = v[n, 1] - (bw0 * v[a, 1] + bw1 * v[b_, 1] + bw2 * v[cc, 1])
            rvz = v[n, 2] - (bw0 * v[a, 2] + bw1 * v[b_, 2] + bw2 * v[cc, 2])
            vn = rvx * bnx + rvy * bny + rvz * bnz
            tx = rvx - vn * bnx
            ty = rvy - vn * bny
            tz = rvz - vn * bnz
            vt = math.sqrt(tx * tx + ty * ty + tz * tz)
            if vt > 0.0:
                ft = min(mu * fn, 0.5 * ms * vt / dt)
                fx -= ft * tx / vt
                fy -= ft * ty / vt
                fz -= ft * tz / vt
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
    return ncon, energy
