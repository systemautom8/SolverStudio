"""SolverStudio light tracer: forward Monte Carlo photon tracing on the triangulated model.

Written for SolverStudio and independent of Mitsuba (its own BVH, intersection, emission sampling, Fresnel,
reflection and refraction). Light leaves the sources as photons that all carry the same luminous flux
(source lumens / number of photons) and is followed through mirrors (specular, reflectance R), matte surfaces
(Lambertian, reflectance rho), lens bodies (Snell's law + Fresnel, total internal reflection) and absorbers. Every
photon that reaches a target from its front side adds its flux to the target's map cell.

Polarisation (polarized=True): every photon carries its normalised Stokes vector (q, u, v) and a reference axis e1
(e2 = d x e1). At a lens surface the Stokes vector is turned into the (s, d x s) frame of the plane of incidence and
the Fresnel Mueller matrix of the event is applied - reflection [[a, b, 0, 0], [b, a, 0, 0], [0, 0, Re c, -Im c],
[0, 0, Im c, Re c]] with a = (Rs + Rp)/2, b = (Rs - Rp)/2, c = rs conj(rp) (complex under total internal reflection),
transmission the same with Ts = 1 - Rs, Tp = 1 - Rp and c = sqrt(Ts Tp); the photon reflects with the probability
a + b q (its flux is unchanged, the state is renormalised). A mirror keeps q and flips u, v (an ideal conductor:
rs = -1, rp = 1); a matte surface depolarises. Without the flag, every lens surface uses the unpolarised average
(Rs + Rp)/2, as before.

Units: millimetres and lumens; illuminance = lm / mm^2 * 1e6 = lux.
Random numbers: a counter-based generator per photon (splitmix64 seed -> xorshift64*), so a run gives the same
answer to the last digit whatever the number of threads.
"""
from __future__ import annotations

import numpy as np
from numba import njit, prange

ABSORB, MIRROR, DIFFUSE, GLASS = 0, 1, 2, 3
SRC_LAMBERT, SRC_BEAM, SRC_POINT, SRC_IES = 0, 1, 2, 3
MAX_DEPTH = 1000          # bounces; a photon still alive after this is counted as "lost"
RR_DEPTH = 32             # Russian roulette (unbiased) for weak photons after this many bounces
_U = np.uint64


# ------------------------------------------------------------------ random numbers
@njit(cache=True, inline="always")
def _splitmix(x):
    z = x + _U(0x9E3779B97F4A7C15)
    z = (z ^ (z >> _U(30))) * _U(0xBF58476D1CE4E5B9)
    z = (z ^ (z >> _U(27))) * _U(0x94D049BB133111EB)
    return z ^ (z >> _U(31))


@njit(cache=True, inline="always")
def _rand(st):
    x = st[0]
    x ^= x >> _U(12)
    x ^= x << _U(25)
    x ^= x >> _U(27)
    st[0] = x
    return float((x * _U(2685821657736338717)) >> _U(11)) * (1.0 / 9007199254740992.0)


# ------------------------------------------------------------------ BVH
@njit(cache=True)
def build_bvh(lo, hi, leaf=4):
    """Bounding-volume hierarchy over boxes lo/hi (M, 3), object-median split on the longest centroid axis.
    Returns (node_lo, node_hi, child, start, count, order): child[i] = index of the left child (right = +1) or -1
    for a leaf holding order[start:start+count]."""
    m = lo.shape[0]
    cen = 0.5 * (lo + hi)
    order = np.arange(m)
    cap = max(2 * m, 1)
    nlo = np.empty((cap, 3))
    nhi = np.empty((cap, 3))
    child = np.full(cap, -1, np.int64)
    start = np.zeros(cap, np.int64)
    count = np.zeros(cap, np.int64)
    st_n = np.empty(cap, np.int64)
    st_s = np.empty(cap, np.int64)
    st_e = np.empty(cap, np.int64)
    sp = 0
    st_n[0], st_s[0], st_e[0] = 0, 0, m
    sp = 1
    nn = 1
    while sp > 0:
        sp -= 1
        node, s, e = st_n[sp], st_s[sp], st_e[sp]
        for k in range(3):
            a, b = np.inf, -np.inf
            for j in range(s, e):
                t = order[j]
                if lo[t, k] < a:
                    a = lo[t, k]
                if hi[t, k] > b:
                    b = hi[t, k]
            nlo[node, k], nhi[node, k] = a, b
        start[node], count[node] = s, e - s
        if e - s <= leaf:
            continue
        ax, ext = 0, -1.0
        for k in range(3):
            a, b = np.inf, -np.inf
            for j in range(s, e):
                c = cen[order[j], k]
                if c < a:
                    a = c
                if c > b:
                    b = c
            if b - a > ext:
                ax, ext = k, b - a
        if ext <= 0.0:
            continue                                   # all centroids coincide: one (big) leaf
        keys = np.empty(e - s)
        for j in range(s, e):
            keys[j - s] = cen[order[j], ax]
        idx = np.argsort(keys, kind="mergesort")
        seg = order[s:e].copy()
        for j in range(e - s):
            order[s + j] = seg[idx[j]]
        mid = s + (e - s) // 2
        child[node] = nn
        st_n[sp], st_s[sp], st_e[sp] = nn, s, mid
        sp += 1
        st_n[sp], st_s[sp], st_e[sp] = nn + 1, mid, e
        sp += 1
        nn += 2
    return nlo[:nn].copy(), nhi[:nn].copy(), child[:nn].copy(), start[:nn].copy(), count[:nn].copy(), order


@njit(cache=True, inline="always")
def _box_hit(ox, oy, oz, ix, iy, iz, lo, hi, n, tmax):
    t0 = (lo[n, 0] - ox) * ix
    t1 = (hi[n, 0] - ox) * ix
    tn, tf = min(t0, t1), max(t0, t1)
    t0 = (lo[n, 1] - oy) * iy
    t1 = (hi[n, 1] - oy) * iy
    tn, tf = max(tn, min(t0, t1)), min(tf, max(t0, t1))
    t0 = (lo[n, 2] - oz) * iz
    t1 = (hi[n, 2] - oz) * iz
    tn, tf = max(tn, min(t0, t1)), min(tf, max(t0, t1))
    return tf >= max(tn, 0.0) and tn <= tmax


@njit(cache=True)
def intersect(ox, oy, oz, dx, dy, dz, skip, V0, E1, E2, nlo, nhi, child, start, count, stack):
    """Nearest triangle hit by the ray (origin o, unit direction d), ignoring triangle `skip`.
    Returns (t, triangle) or (inf, -1). Moller-Trumbore in double precision; edges count as inside."""
    ix = 1.0 / dx if dx != 0.0 else 1e300
    iy = 1.0 / dy if dy != 0.0 else 1e300
    iz = 1.0 / dz if dz != 0.0 else 1e300
    best, bt = np.inf, -1
    sp = 0
    stack[0] = 0
    sp = 1
    while sp > 0:
        sp -= 1
        n = stack[sp]
        if not _box_hit(ox, oy, oz, ix, iy, iz, nlo, nhi, n, best):
            continue
        c = child[n]
        if c >= 0:
            stack[sp] = c
            stack[sp + 1] = c + 1
            sp += 2
            continue
        for j in range(start[n], start[n] + count[n]):
            if j == skip:
                continue
            e1x, e1y, e1z = E1[j, 0], E1[j, 1], E1[j, 2]
            e2x, e2y, e2z = E2[j, 0], E2[j, 1], E2[j, 2]
            px = dy * e2z - dz * e2y
            py = dz * e2x - dx * e2z
            pz = dx * e2y - dy * e2x
            det = e1x * px + e1y * py + e1z * pz
            if det == 0.0:
                continue
            inv = 1.0 / det
            tx, ty, tz = ox - V0[j, 0], oy - V0[j, 1], oz - V0[j, 2]
            u = (tx * px + ty * py + tz * pz) * inv
            if u < -1e-12 or u > 1.0 + 1e-12:
                continue
            qx = ty * e1z - tz * e1y
            qy = tz * e1x - tx * e1z
            qz = tx * e1y - ty * e1x
            v = (dx * qx + dy * qy + dz * qz) * inv
            if v < -1e-12 or u + v > 1.0 + 1e-12:
                continue
            t = (e2x * qx + e2y * qy + e2z * qz) * inv
            if 0.0 < t < best:
                best, bt = t, j
    return best, bt


# ------------------------------------------------------------------ sampling helpers
@njit(cache=True, inline="always")
def _basis(nx, ny, nz):
    """Orthonormal tangents of unit n (Duff et al. 2017)."""
    s = 1.0 if nz >= 0.0 else -1.0
    a = -1.0 / (s + nz)
    b = nx * ny * a
    return (1.0 + s * nx * nx * a, s * b, -s * nx), (b, s + ny * ny * a, -ny)


@njit(cache=True, inline="always")
def _cosine_dir(nx, ny, nz, r1, r2):
    t, b = _basis(nx, ny, nz)
    phi = 2.0 * np.pi * r2
    sr = np.sqrt(r1)
    x, y, z = sr * np.cos(phi), sr * np.sin(phi), np.sqrt(max(0.0, 1.0 - r1))
    return (x * t[0] + y * b[0] + z * nx, x * t[1] + y * b[1] + z * ny, x * t[2] + y * b[2] + z * nz)


@njit(cache=True, inline="always")
def _rotate_stokes(q, u, dx, dy, dz, ex, ey, ez, sx, sy, sz):
    """Normalised Stokes (q, u) from the frame (e, d x e) to the frame (s, d x s) (s, e unit, both normal to d)."""
    e2x, e2y, e2z = dy * ez - dz * ey, dz * ex - dx * ez, dx * ey - dy * ex
    cp = ex * sx + ey * sy + ez * sz
    sp = e2x * sx + e2y * sy + e2z * sz
    c2, s2 = cp * cp - sp * sp, 2.0 * cp * sp
    return c2 * q + s2 * u, -s2 * q + c2 * u


@njit(cache=True, inline="always")
def _plane_normal(dx, dy, dz, fx, fy, fz, ex, ey, ez):
    """s = d x f normalised (normal to the plane of incidence); the current axis e at normal incidence."""
    sx, sy, sz = dy * fz - dz * fy, dz * fx - dx * fz, dx * fy - dy * fx
    sn = np.sqrt(sx * sx + sy * sy + sz * sz)
    if sn < 1e-12:
        return ex, ey, ez
    return sx / sn, sy / sn, sz / sn


@njit(cache=True, inline="always")
def _sellmeier(sell, g, lam_nm):
    """Refractive index of dispersive glass g at lam_nm (Sellmeier, wavelength in micrometres)."""
    l2 = (lam_nm * 1e-3) ** 2
    n2 = 1.0
    for i in range(3):
        n2 += sell[g, i] * l2 / (l2 - sell[g, 3 + i])
    return np.sqrt(n2)


@njit(cache=True, inline="always")
def _pick(cdf, a, b, r):
    """Index in [a, b) of the cumulative table cdf[a:b] (last entry 1) for a uniform number r."""
    lo, hi = a, b - 1
    while lo < hi:
        m = (lo + hi) // 2
        if cdf[m] < r:
            lo = m + 1
        else:
            hi = m
    return lo


# ------------------------------------------------------------------ one photon
@njit(cache=True)
def _follow(i, seed, w0, V0, E1, E2, N, kind, refl, nglass, face, tgt,
            nlo, nhi, child, start, count,
            s_kind, s_cdf, s_pos, s_off, s_tri, s_tcdf,
            t_o, t_u, t_v, t_du, t_dv, t_nu, t_nv, t_off,
            bins, bins2, fabs, tsum, out, stack, rec, path, eps, pol,
            spec, b_off, b_cdf, b_lam, b_rx, b_rz, b_mx, b_mz, gid, sell, binsX, binsZ, txyz,
            s_ies, ies_cdf, ies_nc, ies_ce, ies_pe, s_frame, t_kind, tcell):
    """Trace photon i. Adds into bins/bins2 (target cells), fabs (absorbed per face), tsum (this photon's flux
    per target, for the variance), out[0] escaped, out[1] lost. Records up to path.shape[0] vertices when rec.
    Returns the number of recorded vertices."""
    st = np.empty(1, np.uint64)
    st[0] = _splitmix(_U(seed) * _U(0x9E3779B97F4A7C15) + _U(i)) | _U(1)
    for k in range(tsum.shape[0]):
        tsum[k] = 0.0
    # ---- emission
    si = _pick(s_cdf, 0, s_cdf.shape[0], _rand(st))
    sk = s_kind[si]
    lam, rxx, rzz = 555.0, 0.0, 0.0                       # colour runs: wavelength band, X/Y and Z/Y of the photon
    if spec:
        # the wavelength is drawn only where it changes the path (a dispersive glass); until then the photon carries
        # its source's own colour - exact, as the path does not depend on the wavelength before that
        lam, rxx, rzz = -1.0, b_mx[si], b_mz[si]
    skip = -1
    if sk == SRC_POINT:
        ox, oy, oz = s_pos[si, 0], s_pos[si, 1], s_pos[si, 2]
        z = 1.0 - 2.0 * _rand(st)
        r = np.sqrt(max(0.0, 1.0 - z * z))
        ph = 2.0 * np.pi * _rand(st)
        dx, dy, dz = r * np.cos(ph), r * np.sin(ph), z
    elif sk == SRC_IES:
        # photometric file: a cell of the lamp's table (probability = intensity x solid angle), then a direction
        # uniform in solid angle inside it; theta from the lamp's nadir, phi from its zero axis towards its 90 axis
        ox, oy, oz = s_pos[si, 0], s_pos[si, 1], s_pos[si, 2]
        o0 = s_ies[si] * ies_nc
        cell = _pick(ies_cdf, o0, o0 + ies_nc, _rand(st)) - o0
        npp = ies_pe.shape[0] - 1
        it, ip = cell // npp, cell % npp
        ct = ies_ce[it] + (ies_ce[it + 1] - ies_ce[it]) * _rand(st)
        ph = ies_pe[ip] + (ies_pe[ip + 1] - ies_pe[ip]) * _rand(st)
        sn = np.sqrt(max(0.0, 1.0 - ct * ct))
        cp, sp_ = np.cos(ph), np.sin(ph)
        dx = ct * s_frame[si, 0] + sn * (cp * s_frame[si, 3] + sp_ * s_frame[si, 6])
        dy = ct * s_frame[si, 1] + sn * (cp * s_frame[si, 4] + sp_ * s_frame[si, 7])
        dz = ct * s_frame[si, 2] + sn * (cp * s_frame[si, 5] + sp_ * s_frame[si, 8])
    else:
        j = s_tri[_pick(s_tcdf, s_off[si], s_off[si + 1], _rand(st))]
        a = np.sqrt(_rand(st))
        b = _rand(st)
        uu, vv = a * (1.0 - b), a * b
        ox = V0[j, 0] + uu * E1[j, 0] + vv * E2[j, 0]
        oy = V0[j, 1] + uu * E1[j, 1] + vv * E2[j, 1]
        oz = V0[j, 2] + uu * E1[j, 2] + vv * E2[j, 2]
        nx, ny, nz = N[j, 0], N[j, 1], N[j, 2]
        if sk == SRC_BEAM:
            dx, dy, dz = nx, ny, nz
        else:
            dx, dy, dz = _cosine_dir(nx, ny, nz, _rand(st), _rand(st))
        ox, oy, oz = ox + nx * eps, oy + ny * eps, oz + nz * eps
        skip = j
    w = w0
    pq, pu, pv = 0.0, 0.0, 0.0                            # normalised Stokes vector (unpolarised at the source)
    e1x, e1y, e1z = _basis(dx, dy, dz)[0]
    nrec = 0
    if rec:
        path[0, 0], path[0, 1], path[0, 2], path[0, 3] = ox, oy, oz, w
        nrec = 1
    for depth in range(MAX_DEPTH):
        t, j = intersect(ox, oy, oz, dx, dy, dz, skip, V0, E1, E2, nlo, nhi, child, start, count, stack)
        if j < 0:
            out[0] += w
            if rec and nrec < path.shape[0]:
                path[nrec, 0], path[nrec, 1], path[nrec, 2], path[nrec, 3] = dx, dy, dz, -1.0   # escaped: direction
                nrec += 1
            return nrec
        px, py, pz = ox + t * dx, oy + t * dy, oz + t * dz
        if rec and nrec < path.shape[0]:
            path[nrec, 0], path[nrec, 1], path[nrec, 2], path[nrec, 3] = px, py, pz, w
            nrec += 1
        nx, ny, nz = N[j, 0], N[j, 1], N[j, 2]
        cs = dx * nx + dy * ny + dz * nz                 # < 0: arrives on the outward (front) side
        k = tgt[j]
        if k >= 0 and cs < 0.0:
            if t_kind[k] == 1:                            # curved target: the triangle's own patch
                c = t_off[k] + tcell[j]
            else:
                ru = (px - t_o[k, 0]) * t_u[k, 0] + (py - t_o[k, 1]) * t_u[k, 1] + (pz - t_o[k, 2]) * t_u[k, 2]
                rv = (px - t_o[k, 0]) * t_v[k, 0] + (py - t_o[k, 1]) * t_v[k, 1] + (pz - t_o[k, 2]) * t_v[k, 2]
                iu = min(max(int(np.floor(ru / t_du[k])), 0), t_nu[k] - 1)
                iv = min(max(int(np.floor(rv / t_dv[k])), 0), t_nv[k] - 1)
                c = t_off[k] + iv * t_nu[k] + iu
            bins[c] += w
            bins2[c] += w * w
            tsum[k] += w
            if spec:
                binsX[c] += w * rxx
                binsZ[c] += w * rzz
                txyz[k, 0] += w * rxx
                txyz[k, 1] += w
                txyz[k, 2] += w * rzz
        # side the photon came from: fx = normal pointing back into the incoming medium
        if cs < 0.0:
            fx, fy, fz = nx, ny, nz
        else:
            fx, fy, fz = -nx, -ny, -nz
        mk = kind[j]
        if mk == ABSORB:
            fabs[face[j]] += w
            return nrec
        elif mk == MIRROR:
            fabs[face[j]] += w * (1.0 - refl[j])
            w *= refl[j]
            if pol:                                       # ideal conductor: q kept, u and v flip
                sx, sy, sz = _plane_normal(dx, dy, dz, fx, fy, fz, e1x, e1y, e1z)
                pq, pu = _rotate_stokes(pq, pu, dx, dy, dz, e1x, e1y, e1z, sx, sy, sz)
                pu, pv = -pu, -pv
                e1x, e1y, e1z = sx, sy, sz
            dd = 2.0 * (dx * fx + dy * fy + dz * fz)
            dx, dy, dz = dx - dd * fx, dy - dd * fy, dz - dd * fz
            ox, oy, oz = px + fx * eps, py + fy * eps, pz + fz * eps
        elif mk == DIFFUSE:
            fabs[face[j]] += w * (1.0 - refl[j])
            w *= refl[j]
            dx, dy, dz = _cosine_dir(fx, fy, fz, _rand(st), _rand(st))
            ox, oy, oz = px + fx * eps, py + fy * eps, pz + fz * eps
            if pol:                                       # a matte surface depolarises
                pq, pu, pv = 0.0, 0.0, 0.0
                e1x, e1y, e1z = _basis(dx, dy, dz)[0]
        else:                                             # GLASS: entering when cs < 0
            ng = nglass[j]
            if spec and gid[j] >= 0:
                if lam < 0.0:                             # first dispersive glass: the photon's band, now
                    bi = _pick(b_cdf, b_off[si], b_off[si + 1], _rand(st))
                    lam, rxx, rzz = b_lam[bi], b_rx[bi], b_rz[bi]
                ng = _sellmeier(sell, gid[j], lam)        # dispersion: the photon's own wavelength
            if cs < 0.0:
                eta = 1.0 / ng
            else:
                eta = ng
            ci = -(dx * fx + dy * fy + dz * fz)          # cos of incidence (> 0)
            s2 = eta * eta * max(0.0, 1.0 - ci * ci)
            n1, n2 = 1.0, 1.0 / eta                       # only the ratio matters
            rs, rp = 1.0, 1.0
            if s2 >= 1.0:
                R = 1.0
                ct = 0.0
            else:
                ct = np.sqrt(1.0 - s2)
                rs = (n1 * ci - n2 * ct) / (n1 * ci + n2 * ct)
                rp = (n2 * ci - n1 * ct) / (n2 * ci + n1 * ct)
                R = 0.5 * (rs * rs + rp * rp)
            if pol:
                # the Stokes vector in the (s, d x s) frame of the plane of incidence, then the event's Mueller matrix
                sx, sy, sz = _plane_normal(dx, dy, dz, fx, fy, fz, e1x, e1y, e1z)
                pq, pu = _rotate_stokes(pq, pu, dx, dy, dz, e1x, e1y, e1z, sx, sy, sz)
                e1x, e1y, e1z = sx, sy, sz
                if s2 >= 1.0:                             # total internal reflection: |rs| = |rp| = 1, a phase lag
                    kap = np.sqrt(s2 - 1.0)
                    rsc = (n1 * ci - 1j * n2 * kap) / (n1 * ci + 1j * n2 * kap)
                    rpc = (n2 * ci - 1j * n1 * kap) / (n2 * ci + 1j * n1 * kap)
                    cc = rsc * np.conj(rpc)
                    a_r, b_r, cre, cim = 1.0, 0.0, cc.real, cc.imag
                else:
                    a_r, b_r, cre, cim = 0.5 * (rs * rs + rp * rp), 0.5 * (rs * rs - rp * rp), rs * rp, 0.0
                R = a_r + b_r * pq                        # reflectance of THIS photon's polarisation state
                if _rand(st) < R:
                    pq, pu, pv = (b_r + a_r * pq) / R, (cre * pu - cim * pv) / R, (cim * pu + cre * pv) / R
                else:
                    Ts, Tp = 1.0 - rs * rs, 1.0 - rp * rp
                    a_t, b_t, c_t = 0.5 * (Ts + Tp), 0.5 * (Ts - Tp), np.sqrt(Ts * Tp)
                    T_ = a_t + b_t * pq
                    pq, pu, pv = (b_t + a_t * pq) / T_, c_t * pu / T_, c_t * pv / T_
                    R = -1.0                              # transmit (the draw above decided)
            if (pol and R >= 0.0) or (not pol and _rand(st) < R):
                dd = -2.0 * ci
                dx, dy, dz = dx - dd * fx, dy - dd * fy, dz - dd * fz
                ox, oy, oz = px + fx * eps, py + fy * eps, pz + fz * eps
            else:
                a = eta * ci - ct
                dx, dy, dz = eta * dx + a * fx, eta * dy + a * fy, eta * dz + a * fz
                nn = np.sqrt(dx * dx + dy * dy + dz * dz)
                dx, dy, dz = dx / nn, dy / nn, dz / nn
                ox, oy, oz = px - fx * eps, py - fy * eps, pz - fz * eps
        skip = j
        if depth >= RR_DEPTH and w < 0.01 * w0:
            if _rand(st) < 0.5:
                return nrec                               # killed (unbiased: survivors carry twice the flux)
            w *= 2.0
    out[1] += w
    return nrec


@njit(parallel=True, cache=True)
def _trace_all(nphot, seed, nchunks, w0, V0, E1, E2, N, kind, refl, nglass, face, tgt,
               nlo, nhi, child, start, count, s_kind, s_cdf, s_pos, s_off, s_tri, s_tcdf,
               t_o, t_u, t_v, t_du, t_dv, t_nu, t_nv, t_off, nbins, nfaces, ntgt, eps, pol,
               spec, b_off, b_cdf, b_lam, b_rx, b_rz, b_mx, b_mz, gid, sell, s_ies, ies_cdf, ies_nc, ies_ce, ies_pe, s_frame,
               t_kind, tcell):
    bins = np.zeros((nchunks, max(nbins, 1)))
    bins2 = np.zeros((nchunks, max(nbins, 1)))
    nb_c = max(nbins, 1) if spec else 1
    binsX = np.zeros((nchunks, nb_c))
    binsZ = np.zeros((nchunks, nb_c))
    txyz = np.zeros((nchunks, max(ntgt, 1), 3))
    fabs = np.zeros((nchunks, max(nfaces, 1)))
    tsq = np.zeros((nchunks, max(ntgt, 1)))
    out = np.zeros((nchunks, 2))
    for c in prange(nchunks):
        stack = np.empty(256, np.int64)
        tsum = np.zeros(max(ntgt, 1))
        path = np.zeros((1, 4))
        i0 = (nphot * c) // nchunks
        i1 = (nphot * (c + 1)) // nchunks
        for i in range(i0, i1):
            _follow(i, seed, w0, V0, E1, E2, N, kind, refl, nglass, face, tgt, nlo, nhi, child, start, count,
                    s_kind, s_cdf, s_pos, s_off, s_tri, s_tcdf, t_o, t_u, t_v, t_du, t_dv, t_nu, t_nv, t_off,
                    bins[c], bins2[c], fabs[c], tsum, out[c], stack, False, path, eps, pol,
                    spec, b_off, b_cdf, b_lam, b_rx, b_rz, b_mx, b_mz, gid, sell, binsX[c], binsZ[c], txyz[c],
                    s_ies, ies_cdf, ies_nc, ies_ce, ies_pe, s_frame, t_kind, tcell)
            for k in range(ntgt):
                tsq[c, k] += tsum[k] * tsum[k]
    return (bins.sum(axis=0), bins, fabs.sum(axis=0), tsq.sum(axis=0), out.sum(axis=0),
            binsX.sum(axis=0), binsZ.sum(axis=0), txyz)


@njit(cache=True)
def _trace_paths(nrec, nphot, seed, w0, V0, E1, E2, N, kind, refl, nglass, face, tgt,
                 nlo, nhi, child, start, count, s_kind, s_cdf, s_pos, s_off, s_tri, s_tcdf,
                 t_o, t_u, t_v, t_du, t_dv, t_nu, t_nv, t_off, nbins, nfaces, ntgt, eps, pol,
                 spec, b_off, b_cdf, b_lam, b_rx, b_rz, b_mx, b_mz, gid, sell, s_ies, ies_cdf, ies_nc, ies_ce, ies_pe, s_frame,
                 t_kind, tcell, maxv):
    """Paths of nrec photons spread over the run's photon indices (the same photons the run traced)."""
    paths = np.zeros((nrec, maxv, 4))
    nv = np.zeros(nrec, np.int64)
    stack = np.empty(256, np.int64)
    bins = np.zeros(max(nbins, 1))
    bins2 = np.zeros(max(nbins, 1))
    binsX = np.zeros(max(nbins, 1))
    binsZ = np.zeros(max(nbins, 1))
    txyz = np.zeros((max(ntgt, 1), 3))
    fabs = np.zeros(max(nfaces, 1))
    tsum = np.zeros(max(ntgt, 1))
    out = np.zeros(2)
    for r in range(nrec):
        i = (r * nphot) // max(nrec, 1)
        nv[r] = _follow(i, seed, w0, V0, E1, E2, N, kind, refl, nglass, face, tgt, nlo, nhi, child, start,
                        count, s_kind, s_cdf, s_pos, s_off, s_tri, s_tcdf, t_o, t_u, t_v, t_du, t_dv, t_nu,
                        t_nv, t_off, bins, bins2, fabs, tsum, out, stack, True, paths[r], eps, pol,
                        spec, b_off, b_cdf, b_lam, b_rx, b_rz, b_mx, b_mz, gid, sell, binsX, binsZ, txyz,
                        s_ies, ies_cdf, ies_nc, ies_ce, ies_pe, s_frame, t_kind, tcell)
    return paths, nv


# ------------------------------------------------------------------ Python side
class TraceResult:
    """Output of one run of the SolverStudio tracer."""

    def __init__(self, scene, nphot, bins, bins2, fabs, tsq, out, paths, npath, seconds):
        self.solver = "SolverStudio light tracer"
        self.nphot = nphot
        self.seconds = seconds
        self.flux_total = float(scene.lumens_total)
        self.face_absorbed = {int(scene.face_tags[i]): float(fabs[i]) for i in range(len(scene.face_tags))}
        self.escaped = float(out[0])
        self.lost = float(out[1])
        self.paths, self.npath = paths, npath
        self.maps, self.maps_se, self.target_flux, self.target_se = [], [], [], []
        self.maps_X = self.maps_Z = self.chroma = self.chroma_se = None      # colour runs (add_colour)
        w0 = scene.lumens_total / nphot
        for k, tg in enumerate(scene.targets):
            b = bins[tg.off:tg.off + tg.nu * tg.nv].reshape(tg.nv, tg.nu)
            b2 = bins2[tg.off:tg.off + tg.nu * tg.nv].reshape(tg.nv, tg.nu)
            self.maps.append(b.copy())                                    # lm per cell
            self.maps_se.append(np.sqrt(np.maximum(b2 - b * b / nphot, 0.0)))   # standard error, lm per cell
            tot = float(b.sum())
            self.target_flux.append(tot)
            self.target_se.append(float(np.sqrt(max(tsq[k] - tot * tot / nphot, 0.0))))
        self.w0 = w0


def _threads():
    import numba
    return max(1, numba.get_num_threads())


def run(scene, nphot=2_000_000, seed=1, record_paths=300, log=None, polarized=False):
    """Trace nphot photons through the scene (illum_scene.Scene). Deterministic for a given seed. polarized: follow
    every photon's polarisation through the lens surfaces (see the module text)."""
    import time
    a = scene.arrays()
    t0 = time.time()
    nchunks = max(8, 8 * _threads())
    w0 = scene.lumens_total / nphot
    args = (a["V0"], a["E1"], a["E2"], a["N"], a["kind"], a["refl"], a["nglass"], a["face"], a["tgt"],
            a["nlo"], a["nhi"], a["child"], a["start"], a["count"],
            a["s_kind"], a["s_cdf"], a["s_pos"], a["s_off"], a["s_tri"], a["s_tcdf"],
            a["t_o"], a["t_u"], a["t_v"], a["t_du"], a["t_dv"], a["t_nu"], a["t_nv"], a["t_off"],
            int(a["nbins"]), int(a["nfaces"]), int(a["ntgt"]), float(scene.eps), bool(polarized),
            bool(a["spectral"]), a["b_off"], a["b_cdf"], a["b_lam"], a["b_rx"], a["b_rz"], a["b_mx"], a["b_mz"], a["gid"],
            a["sell"],
            a["s_ies"], a["ies_cdf"], int(a["ies_nc"]), a["ies_ce"], a["ies_pe"], a["s_frame"], a["t_kind"],
            a["tcell"])
    bins, chunk_bins, fabs, tsq, out, bX, bZ, txyz = _trace_all(int(nphot), int(seed), int(nchunks), float(w0), *args)
    # the map's standard error from the spread of the independent chunks (batch means): a photon that lands in the
    # same cell twice (diffuse bounces in a room) counts once per batch - summing w^2 per hit made the error look
    # smaller than it is (found 2026-12-13). Handed on as the equivalent second moment (se^2 + b^2 / n).
    nb = chunk_bins.shape[0]
    se2 = nb / max(nb - 1, 1) * ((chunk_bins - bins / nb) ** 2).sum(axis=0)
    bins2 = se2 + bins * bins / nphot
    paths, npath = (np.zeros((0, 1, 4)), np.zeros(0, np.int64))
    if record_paths:
        paths, npath = _trace_paths(int(record_paths), int(nphot), int(seed), float(w0), *args, 40)
    dt = time.time() - t0
    if log:
        log(f"  SolverStudio light tracer: {nphot:,} photons in {dt:.1f} s" + (", polarisation followed" if polarized else ""))
    res = TraceResult(scene, nphot, bins, bins2, fabs, tsq, out, paths, npath, dt)
    if scene.spectral:
        add_colour(res, scene, bX, bZ, txyz)
    return res


def add_colour(res, scene, bX, bZ, chunks):
    """Colour of a run: X and Z maps (lm-weighted, Y = the flux maps) and every target's average chromaticity (x, y)
    with its standard error from the spread over independent chunks (chunks: (n, targets, 3) X, Y, Z totals)."""
    res.maps_X, res.maps_Z, res.chroma, res.chroma_se = [], [], [], []
    for k, tg in enumerate(scene.targets):
        sl = slice(tg.off, tg.off + tg.nu * tg.nv)
        res.maps_X.append(np.asarray(bX[sl], float).reshape(tg.nv, tg.nu))
        res.maps_Z.append(np.asarray(bZ[sl], float).reshape(tg.nv, tg.nu))
        c = np.asarray(chunks, float)[:, k, :]
        tot = c.sum(axis=0)
        s_ = tot.sum()
        if s_ <= 0:
            res.chroma.append((float("nan"), float("nan")))
            res.chroma_se.append((float("nan"), float("nan")))
            continue
        x, y = tot[0] / s_, tot[1] / s_
        ok = c.sum(axis=1) > 0
        n = int(ok.sum())
        if n >= 2:
            # ratio estimates per chunk, weighted by the chunk's light (the run's estimate is the pooled ratio)
            w = c[ok].sum(axis=1)
            xs, ys = c[ok, 0] / w, c[ok, 1] / w
            wn = w / w.sum()
            sx = float(np.sqrt(np.sum(wn ** 2 * (xs - x) ** 2) * n / (n - 1)))
            sy = float(np.sqrt(np.sum(wn ** 2 * (ys - y) ** 2) * n / (n - 1)))
        else:
            sx = sy = float("nan")
        res.chroma.append((float(x), float(y)))
        res.chroma_se.append((sx, sy))
