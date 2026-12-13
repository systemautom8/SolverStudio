"""SolverStudio's own photon Monte Carlo - the second, independent code of the radiation study on a PC without WSL
(OpenMC, the other code, exists for Linux only). Written for this app (numba); it shares no code with Geant4 or OpenMC.

    python -m solverstudio.modules.radiation.own_mc job.json out.json

The job and the output are those of openmc_slab.py (pencil beam through one to three layers) and openmc_point.py
(isotropic point source inside a sphere of one material; a job with "r_edges_cm"). Data: the ENDF/B-VIII.0
photo-atomic files (EPICS2014) in OpenMC's HDF5 format, read by endf_data.py - the evaluation OpenMC loads, so the
exact attenuation answers of the study (xs_native.py) are this code's exact answers too.

Physics (sources in docs/research_no_wsl_radiation.md):
  coherent      form factor: x^2 sampled from the integrated form factor up to xbar^2 = (E/hc)^2, mu = 1 - 2 x^2 / xbar^2,
                accepted with probability (1 + mu^2) / 2 (anomalous scattering ignored)
  incoherent    Klein-Nishina by Kahn's rejection method, accepted with S(x) / S(xbar), x = (E/hc) sin(theta/2) (the
                incoherent scattering function; no Doppler broadening); E' = E / (1 + k (1 - mu)), k = E / m_e c^2
  photoelectric the subshell by its cross section; the photon is absorbed, the photo-electron deposits its energy where
                it is born; the vacancy relaxes by the file's transition probabilities - a radiative transition gives a
                fluorescence photon of the tabulated energy (the vacancy moves to the secondary subshell), a
                non-radiative one two new vacancies (Auger)
  pair          nuclear and electron field: the photon is absorbed; the positron annihilates where it is born - two
                0.511 MeV photons back to back in an isotropic direction (as OpenMC's local deposition and this study's
                Geant4 runs)
  photons below the cut (10 keV) are stopped; electrons are not followed (no bremsstrahlung), as in the other codes.
  Known difference from OpenMC and Geant4 Livermore (both have it): incoherent scattering here has no Doppler
  broadening and leaves no shell vacancy, so it makes no fluorescence - a small shift in the scattered / total dose
  and buildup in high-Z shields (e.g. lead K x-rays after Compton ionisation), inside the study's tolerances on the
  benchmarks (tests/bench_radiation_own_mc.py); noted 2026-12-13.
Tallies (track-length and surface-crossing estimates, per source photon), as the OpenMC scripts:
  beam   uncollided / scattered photons leaving the back face of the last layer, mean path inside the slab, the
         fluence on a thin x-z plane through the beam (a regular mesh one cell thick in y), the tracks of the first
         histories (points, energies, times)
  point  flux of all photons, of the photons still at the source energy and the flux weighted by E x mu_en/rho(air) in
         concentric spherical shells (the exact track length of every straight flight in every shell)
Random numbers: xoshiro256+ (Blackman & Vigna) seeded per history with splitmix64, so the answer does not depend on the
number of threads. Statistics: per-history sums of squares (counts, path), 20 batches (map, shells).
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import numpy as np
import numba as nb
from numba import njit, prange

ME_C2 = 510998.95069              # electron rest energy (eV), CODATA 2022 (NIST: 0.510 998 950 69 MeV)
HC = 12398.419843320026           # h c (eV Angstrom): h = 4.135667696...e-15 eV/Hz and c = 299792458 m/s, both exact
C_CM_NS = 29.9792458              # speed of light (cm/ns)
LOG_ZERO = -500.0                 # log of a zero cross section (OpenMC's convention)
# ENDF-6 subshell designators (MF=28): 1 K, 2 L1, 3 L2, 4 L3, 5 M1 ... 9 M5, 10 N1 ... 16 N7, 17 O1 ... 25 O9,
# 26 P1 ... 36 P11, 37 Q1 ... 39 Q3 (checked on the data: lead K <- L2 = 88011 - 15206 = 72805 eV, the file's line)
DESIGNATORS = ([None, "K", "L1", "L2", "L3"] + [f"M{i}" for i in range(1, 6)] + [f"N{i}" for i in range(1, 8)]
               + [f"O{i}" for i in range(1, 10)] + [f"P{i}" for i in range(1, 12)] + ["Q1", "Q2", "Q3"])
NB_BATCH = 20
VERSION = "1.0"
STACK = 256                       # photons waiting in one history (fluorescence and annihilation photons)


# ======================================================================================== data tables
def _read_element(f5, sym):
    """One element's photon data from its OpenMC HDF5 file."""
    g = f5[sym]
    E = g["energy"][()]
    n = len(E)
    pe = np.zeros(n)
    subs = []
    for name, sh in g["subshells"].items():
        ds = sh["xs"]
        thr = int(ds.attrs.get("threshold_idx", 0))
        x = np.zeros(n)
        x[thr:thr + len(ds)] = ds[()]
        pe += x
        tr = sh["transitions"][()] if "transitions" in sh else np.zeros((0, 4))
        subs.append({"name": name, "thr": thr, "xs": x, "binding": float(sh.attrs["binding_energy"]), "trans": tr})
    pp = np.zeros(n)
    for k in ("pair_production_electron", "pair_production_nuclear"):
        if k in g:
            pp += g[k]["xs"][()]
    return {"E": E, "coh": g["coherent"]["xs"][()], "inc": g["incoherent"]["xs"][()], "pe": pe, "pp": pp,
            "subs": subs,
            "isf": g["coherent"]["integrated_scattering_factor"][()],      # x^2 (1/A^2), integral of (F/Z)^2 dx^2
            "sf": g["incoherent"]["scattering_factor"][()]}                # x (1/A), S(x)


def _ln(a):
    a = np.asarray(a, float)
    out = np.full(len(a), LOG_ZERO)
    m = a > 0
    out[m] = np.log(a[m])
    return out


class Tables:
    """Every array the kernels need, flattened: elements (log energy grid, log cross sections), their subshells and
    transitions, the form-factor tables, and the materials as (element, atoms/b-cm) lists."""

    def __init__(self, library, materials):
        """library: endf_data.Library; materials: [(elements {El: atoms}, density g/cm3)], indexed by the kernels."""
        import h5py
        syms, dens = [], []
        for elements, rho in materials:
            d = library.element_densities(elements, rho)
            dens.append(d)
            syms += [s for s in d if s not in syms]
        self.syms = syms
        els = []
        for s in syms:
            with h5py.File(library.path(s, "photon"), "r") as f5:
                els.append(_read_element(f5, s))
        off = [0]
        for e in els:
            off.append(off[-1] + len(e["E"]))
        self.el_off = np.array(off, np.int64)
        self.lnE = np.concatenate([np.log(e["E"]) for e in els])
        self.lxs = np.vstack([np.concatenate([_ln(e[k]) for e in els]) for k in ("coh", "inc", "pe", "pp")])
        sub_off, s_thr, s_bind, s_lxs = [0], [], [], []
        t_off, t_sec, t_ter, t_E, t_cdf = [0], [], [], [], []
        for e in els:
            base = len(s_thr)
            ids = {sh["name"]: base + k for k, sh in enumerate(e["subs"])}
            for sh in e["subs"]:
                s_thr.append(sh["thr"])
                s_bind.append(sh["binding"])
                s_lxs.append(_ln(sh["xs"]))
                tr = np.asarray(sh["trans"], float).reshape(-1, 4)
                p = tr[:, 3] if len(tr) else np.zeros(0)
                cdf = np.cumsum(p) / p.sum() if len(p) and p.sum() > 0 else np.zeros(len(tr))
                for (sec, ter, en, _pr), c in zip(tr, cdf):
                    nm_s = DESIGNATORS[int(sec)] if 0 < int(sec) < len(DESIGNATORS) else ""
                    nm_t = DESIGNATORS[int(ter)] if 0 < int(ter) < len(DESIGNATORS) else ""
                    t_sec.append(ids.get(nm_s, -1))
                    t_ter.append(ids.get(nm_t, -1) if int(ter) > 0 else -2)        # -2: radiative transition
                    t_E.append(en)
                    t_cdf.append(c)
                t_off.append(len(t_E))
            sub_off.append(len(s_thr))
        self.sub_off = np.array(sub_off, np.int64)
        self.s_thr = np.array(s_thr, np.int64)
        self.s_bind = np.array(s_bind, float)
        self.s_lxs = np.concatenate(s_lxs) if s_lxs else np.zeros(0)       # each on its element's grid, in order
        self.s_xoff = np.r_[0, np.cumsum([len(a) for a in s_lxs])].astype(np.int64)
        self.t_off = np.array(t_off, np.int64)
        self.t_sec = np.array(t_sec, np.int64)
        self.t_ter = np.array(t_ter, np.int64)
        self.t_E = np.array(t_E, float)
        self.t_cdf = np.array(t_cdf, float)
        self.ff_off = np.r_[0, np.cumsum([e["isf"].shape[1] for e in els])].astype(np.int64)
        self.ff_x2 = np.concatenate([e["isf"][0] for e in els])
        self.ff_a = np.concatenate([e["isf"][1] for e in els])
        self.sf_off = np.r_[0, np.cumsum([e["sf"].shape[1] for e in els])].astype(np.int64)
        self.sf_x = np.concatenate([e["sf"][0] for e in els])
        self.sf_s = np.concatenate([e["sf"][1] for e in els])
        m_off, m_el, m_n = [0], [], []
        for d in dens:
            for s, n in d.items():
                m_el.append(syms.index(s))
                m_n.append(n)
            m_off.append(len(m_el))
        self.m_off = np.array(m_off, np.int64)
        self.m_el = np.array(m_el, np.int64)
        self.m_n = np.array(m_n, float)

    def args(self):
        return (self.el_off, self.lnE, self.lxs, self.sub_off, self.s_thr, self.s_bind, self.s_xoff, self.s_lxs,
                self.t_off, self.t_sec, self.t_ter, self.t_E, self.t_cdf, self.ff_off, self.ff_x2, self.ff_a,
                self.sf_off, self.sf_x, self.sf_s, self.m_off, self.m_el, self.m_n)

    def mu(self, m, E):
        """Macroscopic total of material m at E (1/cm), for the checks."""
        parts = np.zeros((self.m_off[m + 1] - self.m_off[m], 4))
        return _macro(m, E, self.el_off, self.lnE, self.lxs, self.m_off, self.m_el, self.m_n, parts)


# ======================================================================================== random numbers
@njit(cache=True)
def _rotl(x, k):
    return (x << np.uint64(k)) | (x >> np.uint64(64 - k))


@njit(cache=True)
def _rand(st):
    """Uniform in (0, 1) from xoshiro256+ (its top 53 bits)."""
    result = st[0] + st[3]
    t = st[1] << np.uint64(17)
    st[2] ^= st[0]
    st[3] ^= st[1]
    st[1] ^= st[2]
    st[0] ^= st[3]
    st[2] ^= t
    st[3] = _rotl(st[3], 45)
    return (float(result >> np.uint64(11)) + 1.0) * (1.0 / 9007199254740993.0)


@njit(cache=True)
def _seed(st, seed, h):
    """The state of history h: splitmix64 from (seed, h)."""
    x = (np.uint64(seed) * np.uint64(0x2545F4914F6CDD1D)) ^ (np.uint64(h) * np.uint64(0x9E3779B97F4A7C15))
    for i in range(4):
        x = x + np.uint64(0x9E3779B97F4A7C15)
        z = x
        z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
        z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
        st[i] = z ^ (z >> np.uint64(31))
    for _ in range(4):
        _rand(st)


# ======================================================================================== cross sections
@njit(cache=True)
def _find(lnE, lo, hi, x):
    """Global index i in [lo, hi - 2] with lnE[i] <= x < lnE[i + 1] (clamped to the table)."""
    if x <= lnE[lo]:
        return lo
    if x >= lnE[hi - 1]:
        return hi - 2
    a, b = lo, hi - 1
    while b - a > 1:
        m = (a + b) >> 1
        if lnE[m] <= x:
            a = m
        else:
            b = m
    return a


@njit(cache=True)
def _ll(lnE, ly, i, x, lo, hi):
    """log-log interpolation of a log table (entries lo..hi-1 of the concatenated arrays) at log energy x."""
    if x <= lnE[lo]:
        return math.exp(ly[lo])
    if x >= lnE[hi - 1]:
        return math.exp(ly[hi - 1])
    f = (x - lnE[i]) / (lnE[i + 1] - lnE[i])
    return math.exp(ly[i] + f * (ly[i + 1] - ly[i]))


@njit(cache=True)
def _macro(m, E, el_off, lnE, lxs, m_off, m_el, m_n, parts):
    """Total macroscopic cross section (1/cm) of material m at E; parts[k, j] = n_k sigma_kj (j: coherent,
    incoherent, photoelectric, pair) for its k-th element."""
    x = math.log(E)
    tot = 0.0
    for k in range(m_off[m], m_off[m + 1]):
        e = m_el[k]
        lo, hi = el_off[e], el_off[e + 1]
        i = _find(lnE, lo, hi, x)
        for j in range(4):
            v = m_n[k] * _ll(lnE, lxs[j], i, x, lo, hi)
            parts[k - m_off[m], j] = v
            tot += v
    return tot


# ======================================================================================== sampling
@njit(cache=True)
def _lin_y(xs, ys, lo, hi, x):
    """Linear interpolation y(x) in a table (entries lo..hi-1), clamped."""
    if x <= xs[lo]:
        return ys[lo]
    if x >= xs[hi - 1]:
        return ys[hi - 1]
    a, b = lo, hi - 1
    while b - a > 1:
        m = (a + b) >> 1
        if xs[m] <= x:
            a = m
        else:
            b = m
    return ys[a] + (x - xs[a]) / (xs[a + 1] - xs[a]) * (ys[a + 1] - ys[a])


@njit(cache=True)
def _lin_x(xs, ys, lo, hi, y):
    """x where a monotone increasing linear table reaches y."""
    if y <= ys[lo]:
        return xs[lo]
    if y >= ys[hi - 1]:
        return xs[hi - 1]
    a, b = lo, hi - 1
    while b - a > 1:
        m = (a + b) >> 1
        if ys[m] <= y:
            a = m
        else:
            b = m
    dy = ys[a + 1] - ys[a]
    if dy <= 0.0:
        return xs[a]
    return xs[a] + (y - ys[a]) / dy * (xs[a + 1] - xs[a])


@njit(cache=True)
def _sample_coherent(e, E, st, ff_off, ff_x2, ff_a):
    """Coherent scattering cosine: x^2 from the integrated form factor up to xbar^2 = (E/hc)^2,
    mu = 1 - 2 x^2 / xbar^2, accepted with probability (1 + mu^2) / 2."""
    lo, hi = ff_off[e], ff_off[e + 1]
    xb2 = (E / HC) ** 2
    amax = _lin_y(ff_x2, ff_a, lo, hi, xb2)
    while True:
        x2 = _lin_x(ff_x2, ff_a, lo, hi, _rand(st) * amax)
        mu = max(1.0 - 2.0 * x2 / xb2, -1.0)
        if 2.0 * _rand(st) <= 1.0 + mu * mu:
            return mu


@njit(cache=True)
def _sample_kn(k, st):
    """Klein-Nishina by Kahn's rejection method, k = E / m_e c^2: returns (mu, E / E')."""
    b = 1.0 + 2.0 * k
    while True:
        r1, r2, r3 = _rand(st), _rand(st), _rand(st)
        if r1 * (9.0 + 2.0 * k) <= b:
            x = 1.0 + 2.0 * k * r2
            if r3 <= 4.0 * (1.0 / x - 1.0 / (x * x)):
                return 1.0 - (x - 1.0) / k, x
        else:
            x = b / (1.0 + 2.0 * k * r2)
            mu = 1.0 - (x - 1.0) / k
            if r3 <= 0.5 * (mu * mu + 1.0 / x):
                return mu, x


@njit(cache=True)
def _sample_incoherent(e, E, st, sf_off, sf_x, sf_s):
    """Incoherent scattering: Klein-Nishina accepted with S(x) / S(xbar), x = (E/hc) sqrt((1 - mu) / 2)."""
    k = E / ME_C2
    lo, hi = sf_off[e], sf_off[e + 1]
    xb = E / HC
    smax = _lin_y(sf_x, sf_s, lo, hi, xb)
    while True:
        mu, x = _sample_kn(k, st)
        if smax <= 0.0 or _rand(st) * smax <= _lin_y(sf_x, sf_s, lo, hi, xb * math.sqrt(max(0.5 * (1.0 - mu), 0.0))):
            return mu, E / x


@njit(cache=True)
def _rotate(u, v, w, mu, st):
    """The direction turned by polar cosine mu, azimuth uniform (both standard forms, by |w|)."""
    phi = 2.0 * math.pi * _rand(st)
    s = math.sqrt(max(1.0 - mu * mu, 0.0))
    cp, sp = math.cos(phi), math.sin(phi)
    if abs(w) < 0.9999:
        a = math.sqrt(1.0 - w * w)
        un = mu * u + s * (u * w * cp - v * sp) / a
        vn = mu * v + s * (v * w * cp + u * sp) / a
        wn = mu * w - s * a * cp
    else:
        a = math.sqrt(1.0 - v * v)
        un = mu * u + s * (u * v * cp + w * sp) / a
        vn = mu * v - s * a * cp
        wn = mu * w + s * (v * w * cp - u * sp) / a
    nrm = math.sqrt(un * un + vn * vn + wn * wn)
    return un / nrm, vn / nrm, wn / nrm


@njit(cache=True)
def _isotropic(st):
    w = 2.0 * _rand(st) - 1.0
    phi = 2.0 * math.pi * _rand(st)
    s = math.sqrt(max(1.0 - w * w, 0.0))
    return s * math.cos(phi), s * math.sin(phi), w


@njit(cache=True)
def _push(stk, nst, x, y, z, u, v, w, E, t):
    if nst < stk.shape[0]:
        stk[nst, 0], stk[nst, 1], stk[nst, 2] = x, y, z
        stk[nst, 3], stk[nst, 4], stk[nst, 5] = u, v, w
        stk[nst, 6], stk[nst, 7] = E, t
        return nst + 1
    return nst


@njit(cache=True)
def _relax(sub0, s_bind, t_off, t_sec, t_ter, t_E, t_cdf, cut, st, stk, nst, x, y, z, t, vac):
    """Atomic relaxation of a vacancy in subshell sub0 (fluorescence photons above the cut are pushed). A vacancy
    bound by less than the cut cannot give a photon above it and is not followed."""
    nv = 1
    vac[0] = sub0
    while nv > 0:
        nv -= 1
        s = vac[nv]
        if s < 0 or s_bind[s] < cut:
            continue
        a, b = t_off[s], t_off[s + 1]
        if b == a:                                 # no transitions: a free electron is captured (photon = binding)
            u, v, w = _isotropic(st)
            nst = _push(stk, nst, x, y, z, u, v, w, s_bind[s], t)
            continue
        r = _rand(st)
        j = a
        while j < b - 1 and t_cdf[j] < r:
            j += 1
        if t_ter[j] == -2:                         # radiative: a photon; the vacancy moves to the secondary subshell
            if t_E[j] >= cut:
                u, v, w = _isotropic(st)
                nst = _push(stk, nst, x, y, z, u, v, w, t_E[j], t)
            if nv < vac.shape[0] and t_sec[j] >= 0:
                vac[nv] = t_sec[j]
                nv += 1
        else:                                      # non-radiative (Auger): two vacancies
            if nv < vac.shape[0] and t_sec[j] >= 0:
                vac[nv] = t_sec[j]
                nv += 1
            if nv < vac.shape[0] and t_ter[j] >= 0:
                vac[nv] = t_ter[j]
                nv += 1
    return nst


@njit(cache=True)
def _collide(m, E, parts, tot, st, el_off, lnE, sub_off, s_thr, s_bind, s_xoff, s_lxs, t_off, t_sec, t_ter, t_E,
             t_cdf, ff_off, ff_x2, ff_a, sf_off, sf_x, sf_s, m_off, m_el, cut, stk, nst, x, y, z, t, vac):
    """One interaction in material m at energy E (parts and tot from _macro at E). Returns (kind, mu, E', nst):
    kind 0 coherent, 1 incoherent, 2 absorbed (photoelectric or pair, secondaries pushed)."""
    r = _rand(st) * tot
    nel = m_off[m + 1] - m_off[m]
    ke, kp = nel - 1, 3
    acc = 0.0
    found = False
    for k in range(nel):
        for j in range(4):
            acc += parts[k, j]
            if r < acc:
                ke, kp = k, j
                found = True
                break
        if found:
            break
    e = m_el[m_off[m] + ke]
    if kp == 0:
        return 0, _sample_coherent(e, E, st, ff_off, ff_x2, ff_a), E, nst
    if kp == 1:
        mu, E2 = _sample_incoherent(e, E, st, sf_off, sf_x, sf_s)
        return 1, mu, E2, nst
    if kp == 2:                                    # photoelectric: the subshell by its cross section, then relaxation
        lx = math.log(E)
        lo, hi = el_off[e], el_off[e + 1]
        i = _find(lnE, lo, hi, lx)
        a, b = sub_off[e], sub_off[e + 1]
        tot_s = 0.0
        for s in range(a, b):
            if lx >= lnE[lo + s_thr[s]]:
                tot_s += _ll(lnE[lo:hi], s_lxs[s_xoff[s]:s_xoff[s + 1]], i - lo, lx, 0, hi - lo)
        rr = _rand(st) * tot_s
        acc = 0.0
        for s in range(a, b):
            if lx >= lnE[lo + s_thr[s]]:
                acc += _ll(lnE[lo:hi], s_lxs[s_xoff[s]:s_xoff[s + 1]], i - lo, lx, 0, hi - lo)
                if rr < acc:
                    nst = _relax(s, s_bind, t_off, t_sec, t_ter, t_E, t_cdf, cut, st, stk, nst, x, y, z, t, vac)
                    break
        return 2, 0.0, 0.0, nst
    u, v, w = _isotropic(st)                       # pair: the positron annihilates where it is born
    nst = _push(stk, nst, x, y, z, u, v, w, ME_C2, t)
    nst = _push(stk, nst, x, y, z, -u, -v, -w, ME_C2, t)
    return 2, 0.0, 0.0, nst


# ======================================================================================== the beam on a slab
@njit(cache=True)
def _score_map(x0, y0, z0, u, v, w, L, emap, X0, DX, NX, Z0, DZ, NZ, HY):
    """Track length of the segment (x0, y0, z0) + s (u, v, w), 0 <= s <= L, into the cells of the thin x-z mesh
    (|y| < HY), cut exactly at every cell wall."""
    t0, t1 = 0.0, L
    if abs(v) < 1e-300:
        if abs(y0) >= HY:
            return
    else:
        a, b = (-HY - y0) / v, (HY - y0) / v
        if a > b:
            a, b = b, a
        t0, t1 = max(t0, a), min(t1, b)
    X1, Z1 = X0 + NX * DX, Z0 + NZ * DZ
    if abs(u) < 1e-300:
        if x0 <= X0 or x0 >= X1:
            return
    else:
        a, b = (X0 - x0) / u, (X1 - x0) / u
        if a > b:
            a, b = b, a
        t0, t1 = max(t0, a), min(t1, b)
    if abs(w) < 1e-300:
        if z0 <= Z0 or z0 >= Z1:
            return
    else:
        a, b = (Z0 - z0) / w, (Z1 - z0) / w
        if a > b:
            a, b = b, a
        t0, t1 = max(t0, a), min(t1, b)
    if t1 <= t0:
        return
    eps = 1e-12 * (t1 - t0) + 1e-300
    s = t0
    while s < t1:
        sm = s + eps
        ix = min(max(int(math.floor((x0 + sm * u - X0) / DX)), 0), NX - 1)
        iz = min(max(int(math.floor((z0 + sm * w - Z0) / DZ)), 0), NZ - 1)
        nxt = t1
        if u > 0.0:
            nxt = min(nxt, (X0 + (ix + 1) * DX - x0) / u)
        elif u < 0.0:
            nxt = min(nxt, (X0 + ix * DX - x0) / u)
        if w > 0.0:
            nxt = min(nxt, (Z0 + (iz + 1) * DZ - z0) / w)
        elif w < 0.0:
            nxt = min(nxt, (Z0 + iz * DZ - z0) / w)
        if nxt <= s:
            nxt = min(t1, s + 1e-9 * (t1 - t0) + 1e-300)
        emap[iz, ix] += nxt - s
        s = nxt


@njit(cache=True)
def _rec(trk, ntrk, x, y, z, E, t, tid):
    k = ntrk[0]
    if k < trk.shape[0]:
        trk[k, 0], trk[k, 1], trk[k, 2], trk[k, 3], trk[k, 4], trk[k, 5] = x, y, z, E, t, tid
        ntrk[0] = k + 1


@njit(cache=True, parallel=True)
def _slab_kernel(N, nbatch, seed, E0, cut, lx, lmat, W, X0, DX, NX, Z0, DZ, NZ, HY, ntr, trk_max,
                 el_off, lnE, lxs, sub_off, s_thr, s_bind, s_xoff, s_lxs, t_off, t_sec, t_ter, t_E, t_cdf,
                 ff_off, ff_x2, ff_a, sf_off, sf_x, sf_s, m_off, m_el, m_n):
    nl = len(lmat)
    T = lx[nl]
    XA, XB = X0, X0 + NX * DX                    # the world: vacuum in front of and behind the slab
    sums = np.zeros((nbatch, 6))                 # uncollided, its square, scattered, its square, path, its square
    maps = np.zeros((nbatch, NZ, NX))
    trk = np.zeros((trk_max, 6))                 # x, y, z, E, t, track number
    ntrk = np.zeros(2, np.int64)                 # points written, tracks started
    maxel = 1
    for mm in range(len(m_off) - 1):
        maxel = max(maxel, m_off[mm + 1] - m_off[mm])
    per = N // nbatch
    for b in prange(nbatch):
        st = np.empty(4, np.uint64)
        stk = np.empty((STACK, 8))
        vac = np.empty(64, np.int64)
        parts = np.zeros((maxel, 4))
        emap = maps[b]
        for h in range(b * per, (b + 1) * per):
            _seed(st, seed, h)
            hu, hs, hp = 0.0, 0.0, 0.0
            rec = b == 0 and h < ntr
            nst = _push(stk, 0, X0 + 1.0, 0.0, 0.0, 1.0, 0.0, 0.0, E0, 0.0)
            first = True
            while nst > 0:
                nst -= 1
                x, y, z = stk[nst, 0], stk[nst, 1], stk[nst, 2]
                u, v, w = stk[nst, 3], stk[nst, 4], stk[nst, 5]
                E, t = stk[nst, 6], stk[nst, 7]
                coll = not first                     # only the source photon can leave 'uncollided'
                first = False
                tid = -1
                if rec and ntrk[0] < trk_max - 4096:
                    tid = ntrk[1]
                    ntrk[1] += 1
                    _rec(trk, ntrk, x, y, z, E, t, tid)
                if x < lx[0]:
                    reg = -1                         # -1 front vacuum, 0..nl-1 layers, nl back vacuum
                elif x >= T:
                    reg = nl
                else:
                    reg = 0
                    while reg < nl - 1 and x >= lx[reg + 1]:
                        reg += 1
                while True:
                    dside = 1e300                    # to leave the world (and the slab) sideways
                    if v > 0.0:
                        dside = min(dside, (W - y) / v)
                    elif v < 0.0:
                        dside = min(dside, (-W - y) / v)
                    if w > 0.0:
                        dside = min(dside, (W - z) / w)
                    elif w < 0.0:
                        dside = min(dside, (-W - z) / w)
                    if 0 <= reg < nl:
                        mu_t = _macro(lmat[reg], E, el_off, lnE, lxs, m_off, m_el, m_n, parts)
                        dcol = -math.log(_rand(st)) / mu_t
                        if u > 0.0:
                            dpl = (lx[reg + 1] - x) / u
                        elif u < 0.0:
                            dpl = (lx[reg] - x) / u
                        else:
                            dpl = 1e300
                        d = min(dcol, dpl, dside)
                        _score_map(x, y, z, u, v, w, d, emap, X0, DX, NX, Z0, DZ, NZ, HY)
                        hp += d
                        x += d * u
                        y += d * v
                        z += d * w
                        t += d / C_CM_NS
                        if dside <= dcol and dside <= dpl:
                            if tid >= 0:
                                _rec(trk, ntrk, x, y, z, E, t, tid)
                            break
                        if dpl <= dcol:              # a layer face
                            if u > 0.0:
                                x = lx[reg + 1]
                                if reg == nl - 1:    # the back face of the last layer: counted
                                    if not coll:
                                        hu += 1.0
                                    elif E > cut:
                                        hs += 1.0
                                reg += 1
                            else:
                                x = lx[reg]
                                reg -= 1
                            continue
                        kind, mu, E2, nst = _collide(lmat[reg], E, parts, mu_t, st, el_off, lnE, sub_off, s_thr,
                                                     s_bind, s_xoff, s_lxs, t_off, t_sec, t_ter, t_E, t_cdf, ff_off,
                                                     ff_x2, ff_a, sf_off, sf_x, sf_s, m_off, m_el, cut, stk, nst,
                                                     x, y, z, t, vac)
                        coll = True
                        if kind == 2:
                            if tid >= 0:
                                _rec(trk, ntrk, x, y, z, E, t, tid)
                            break
                        u, v, w = _rotate(u, v, w, mu, st)
                        E = E2
                        if tid >= 0:
                            _rec(trk, ntrk, x, y, z, E, t, tid)
                        if E < cut:
                            break
                    else:                            # vacuum: straight on, to the slab or out of the world
                        dpl, dout = 1e300, 1e300
                        if reg == -1:
                            if u > 0.0:
                                dpl = (lx[0] - x) / u
                            elif u < 0.0:
                                dout = (XA - x) / u
                        else:
                            if u < 0.0:
                                dpl = (T - x) / u
                            elif u > 0.0:
                                dout = (XB - x) / u
                        d = min(dpl, dout, dside)
                        _score_map(x, y, z, u, v, w, d, emap, X0, DX, NX, Z0, DZ, NZ, HY)
                        x += d * u
                        y += d * v
                        z += d * w
                        t += d / C_CM_NS
                        if tid >= 0:
                            _rec(trk, ntrk, x, y, z, E, t, tid)
                        if dpl < dout and dpl <= dside:
                            if reg == -1:
                                x = lx[0]
                                reg = 0
                            else:
                                x = T
                                reg = nl - 1
                            continue
                        break
            sums[b, 0] += hu
            sums[b, 1] += hu * hu
            sums[b, 2] += hs
            sums[b, 3] += hs * hs
            sums[b, 4] += hp
            sums[b, 5] += hp * hp
    return sums, maps, trk[:ntrk[0]].copy()


# ======================================================================================== the point source
@njit(cache=True)
def _bisect(edges, K, r):
    a, b = 0, K
    while b - a > 1:
        m = (a + b) >> 1
        if edges[m] <= r:
            a = m
        else:
            b = m
    return a


@njit(cache=True)
def _shells(x0, y0, z0, u, v, w, L, edges, K, a_all, a_full, a_expo, full, resp, pts):
    """Exact track length of the straight flight p0 + s d (0 <= s <= L, |d| = 1) in every spherical shell it
    crosses: the radius falls to its minimum at s* = -p0.d, then rises; each shell radius between the smallest and
    the largest radius of the flight is crossed once on the way in and once on the way out."""
    b = x0 * u + y0 * v + z0 * w
    c0 = x0 * x0 + y0 * y0 + z0 * z0
    sm = min(max(-b, 0.0), L)
    rmin = math.sqrt(max(c0 + 2.0 * b * sm + sm * sm, 0.0))
    r0 = math.sqrt(c0)
    r1 = math.sqrt(max(c0 + 2.0 * b * L + L * L, 0.0))
    rmax = max(r0, r1)
    n = 0
    pts[n] = 0.0
    n += 1
    k0 = _bisect(edges, K + 1, rmin) + 1 if rmin < edges[K] else K + 1
    for k in range(k0, K + 1):
        rk = edges[k]
        if rk >= rmax:
            break
        disc = b * b - (c0 - rk * rk)
        if disc > 0.0:
            q = math.sqrt(disc)
            s1, s2 = -b - q, -b + q
            if 0.0 < s1 < L:
                pts[n] = s1
                n += 1
            if 0.0 < s2 < L:
                pts[n] = s2
                n += 1
    pts[n] = L
    n += 1
    # insertion sort (a handful of points)
    for i in range(1, n):
        key = pts[i]
        j = i - 1
        while j >= 0 and pts[j] > key:
            pts[j + 1] = pts[j]
            j -= 1
        pts[j + 1] = key
    for i in range(n - 1):
        ds = pts[i + 1] - pts[i]
        if ds <= 0.0:
            continue
        sm_ = 0.5 * (pts[i] + pts[i + 1])
        xr, yr, zr = x0 + sm_ * u, y0 + sm_ * v, z0 + sm_ * w
        r = math.sqrt(xr * xr + yr * yr + zr * zr)
        if r >= edges[K]:
            continue
        a = _bisect(edges, K + 1, r)
        a_all[a] += ds
        if full:
            a_full[a] += ds
        a_expo[a] += ds * resp


@njit(cache=True)
def _response(E, rlnE, rlnR):
    """E x mu_en/rho(air), log-log between the table's points, clamped outside."""
    x = math.log(E)
    n = len(rlnE)
    if x <= rlnE[0]:
        return math.exp(rlnR[0])
    if x >= rlnE[n - 1]:
        return math.exp(rlnR[n - 1])
    a, b = 0, n - 1
    while b - a > 1:
        m = (a + b) >> 1
        if rlnE[m] <= x:
            a = m
        else:
            b = m
    f = (x - rlnE[a]) / (rlnE[a + 1] - rlnE[a])
    return math.exp(rlnR[a] + f * (rlnR[a + 1] - rlnR[a]))


@njit(cache=True, parallel=True)
def _point_kernel(N, nbatch, seed, E0, cut, Rout, edges, rlnE, rlnR,
                  el_off, lnE, lxs, sub_off, s_thr, s_bind, s_xoff, s_lxs, t_off, t_sec, t_ter, t_E, t_cdf,
                  ff_off, ff_x2, ff_a, sf_off, sf_x, sf_s, m_off, m_el, m_n):
    K = len(edges) - 1
    tal = np.zeros((nbatch, 3, K))
    per = N // nbatch
    for b in prange(nbatch):
        st = np.empty(4, np.uint64)
        stk = np.empty((STACK, 8))
        vac = np.empty(64, np.int64)
        parts = np.zeros((m_off[1] - m_off[0], 4))
        pts = np.empty(2 * K + 4)
        a_all, a_full, a_expo = tal[b, 0], tal[b, 1], tal[b, 2]
        for h in range(b * per, (b + 1) * per):
            _seed(st, seed, h)
            u0, v0, w0 = _isotropic(st)
            nst = _push(stk, 0, 0.0, 0.0, 0.0, u0, v0, w0, E0, 0.0)
            while nst > 0:
                nst -= 1
                x, y, z = stk[nst, 0], stk[nst, 1], stk[nst, 2]
                u, v, w = stk[nst, 3], stk[nst, 4], stk[nst, 5]
                E, t = stk[nst, 6], stk[nst, 7]
                while True:
                    mu_t = _macro(0, E, el_off, lnE, lxs, m_off, m_el, m_n, parts)
                    dcol = -math.log(_rand(st)) / mu_t
                    bq = x * u + y * v + z * w
                    cq = x * x + y * y + z * z - Rout * Rout
                    dout = -bq + math.sqrt(max(bq * bq - cq, 0.0))
                    d = min(dcol, dout)
                    _shells(x, y, z, u, v, w, d, edges, K, a_all, a_full, a_expo, abs(E - E0) <= 1e-9 * E0,
                            _response(E, rlnE, rlnR), pts)
                    x += d * u
                    y += d * v
                    z += d * w
                    if dout <= dcol:
                        break
                    kind, mu, E2, nst = _collide(0, E, parts, mu_t, st, el_off, lnE, sub_off, s_thr, s_bind, s_xoff,
                                                 s_lxs, t_off, t_sec, t_ter, t_E, t_cdf, ff_off, ff_x2, ff_a, sf_off,
                                                 sf_x, sf_s, m_off, m_el, cut, stk, nst, x, y, z, t, vac)
                    if kind == 2:
                        break
                    u, v, w = _rotate(u, v, w, mu, st)
                    E = E2
                    if E < cut:
                        break
    return tal


# ======================================================================================== sampler checks
@njit(cache=True)
def _kn_histogram(k, n, nbins, seed):
    st = np.empty(4, np.uint64)
    _seed(st, seed, 0)
    hcount = np.zeros(nbins)
    for _ in range(n):
        mu, _x = _sample_kn(k, st)
        j = min(int((mu + 1.0) * 0.5 * nbins), nbins - 1)
        hcount[j] += 1.0
    return hcount


@njit(cache=True)
def _relax_spectrum(sub0, n, seed, cut, s_bind, t_off, t_sec, t_ter, t_E, t_cdf):
    """Photons (energies) of n relaxations of a vacancy in subshell sub0 - for the check of the cascade."""
    st = np.empty(4, np.uint64)
    _seed(st, seed, 0)
    stk = np.empty((STACK, 8))
    vac = np.empty(64, np.int64)
    out = np.zeros(n * 8)
    m = 0
    for _ in range(n):
        nst = _relax(sub0, s_bind, t_off, t_sec, t_ter, t_E, t_cdf, cut, st, stk, 0, 0.0, 0.0, 0.0, 0.0, vac)
        for i in range(nst):
            if m < len(out):
                out[m] = stk[i, 6]
                m += 1
    return out[:m]


@njit(cache=True)
def _mu_samples(kind, e, E, n, seed, ff_off, ff_x2, ff_a, sf_off, sf_x, sf_s):
    """n sampled scattering cosines (kind 0 coherent, 1 incoherent) - for the checks of the samplers."""
    st = np.empty(4, np.uint64)
    _seed(st, seed, 0)
    out = np.empty(n)
    for i in range(n):
        if kind == 0:
            out[i] = _sample_coherent(e, E, st, ff_off, ff_x2, ff_a)
        else:
            out[i] = _sample_incoherent(e, E, st, sf_off, sf_x, sf_s)[0]
    return out


# ======================================================================================== drivers
def _library(job):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import endf_data as ED
    path = job.get("cross_sections_native") or ""
    if not path or not os.path.isfile(os.path.expanduser(path)):
        path = ED.default_library()
    if not path:
        raise SystemExit("own photon Monte Carlo: no ENDF/B-VIII.0 photon data (the Windows solver pack's nucdata "
                         "folder, or SOLVERSTUDIO_ENDF_HDF5)")
    return ED.Library(path)


def _threads(job):
    n = int(job.get("threads", 4) or 4)
    n = max(1, min(n, os.cpu_count() or 1, nb.config.NUMBA_NUM_THREADS))
    nb.set_num_threads(n)
    return n


def run_slab(job):
    lib = _library(job)
    layers = job.get("layers") or [{"material": job["material"], "elements": job["elements"],
                                     "density": job["density"], "thickness_cm": job["thickness_cm"]}]
    keys, mats, lmat = [], [], []
    for L in layers:
        key = (json.dumps(L["elements"], sort_keys=True), float(L["density"]))
        if key not in keys:
            keys.append(key)
            mats.append((L["elements"], float(L["density"])))
        lmat.append(keys.index(key))
    tb = Tables(lib, mats)
    lx = np.r_[0.0, np.cumsum([float(L["thickness_cm"]) for L in layers])]
    T = float(lx[-1])
    W = float(job["half_width_cm"])
    E0 = float(job["energy_mev"]) * 1e6
    cut = float(job["cut_ev"]) if "cut_ev" in job else float(job.get("cut_kev", 10.0)) * 1e3
    nbatch = NB_BATCH
    N = max(nbatch, (int(job["particles"]) // nbatch) * nbatch)
    NX, NZ = int(job.get("map_nx", 120)), int(job.get("map_nz", 61))
    ZW = float(job.get("map_half_z", max(min(T, W), 2.0)))
    DY = 2.0 * ZW / NZ
    X0, X1 = -2.0, T + 2.0
    ntr = int(job.get("tracks", 150))
    nth = _threads(job)
    t0 = time.time()
    sums, maps, trk = _slab_kernel(N, nbatch, int(job.get("seed", 1)), E0, cut, lx, np.array(lmat, np.int64), W,
                                   X0, (X1 - X0) / NX, NX, -ZW, 2.0 * ZW / NZ, NZ, DY / 2, ntr, 500000, *tb.args())
    sec = time.time() - t0
    S = sums.sum(axis=0)

    def mean_sd(s, s2):
        m = s / N
        return m, math.sqrt(max(s2 / N - m * m, 0.0) / max(N - 1, 1))
    unc, unc_sd = mean_sd(S[0], S[1])
    sca, sca_sd = mean_sd(S[2], S[3])
    pth, pth_sd = mean_sd(S[4], S[5])
    vol = (X1 - X0) / NX * DY * (2.0 * ZW / NZ)
    bm = maps / (N // nbatch) / vol                          # each batch's mean map, per source photon, 1/cm^2
    tracks = []
    if len(trk):
        ids = trk[:, 5].astype(np.int64)
        for i in np.unique(ids):
            sel = trk[ids == i]
            if len(sel) >= 2:
                tracks.append({"p": np.round(sel[:, 0:3], 5).tolist(), "E": sel[:, 3].tolist(),
                               "t": sel[:, 4].tolist()})
    return {"scattered": float(sca), "uncollided": float(unc), "scattered_sd": float(sca_sd),
            "uncollided_sd": float(unc_sd), "particles": N, "path_cm": float(pth), "path_cm_sd": float(pth_sd),
            "particle": "photon", "cut_ev": cut, "layers_x": lx.tolist(),
            "map": {"x": np.linspace(X0, X1, NX + 1).tolist(), "z": np.linspace(-ZW, ZW, NZ + 1).tolist(),
                    "mean": bm.mean(axis=0).tolist(), "sd": (bm.std(axis=0, ddof=1) / math.sqrt(nbatch)).tolist(),
                    "dy": DY},
            "tracks": tracks, "tracks_n": min(ntr, N), "version": VERSION, "seconds": sec, "threads": nth,
            "data": "ENDF/B-VIII.0 photo-atomic (OpenMC HDF5 files)"}


def run_point(job):
    lib = _library(job)
    tb = Tables(lib, [(job["elements"], float(job["density"]))])
    E0 = float(job["energy_mev"]) * 1e6
    cut = float(job.get("cut_ev", 1e4))
    edges = np.asarray(job["r_edges_cm"], float)
    Rout = float(job["R_out_cm"])
    nbatch = NB_BATCH
    N = max(nbatch, (int(job["particles"]) // nbatch) * nbatch)
    resp = job.get("response")
    if resp:
        e_mev = np.asarray(resp["E_mev"], float)
        R = e_mev * np.asarray(resp["mu_en_rho"], float)
        rlnE, rlnR = np.log(e_mev * 1e6), np.log(R)
    else:
        rlnE, rlnR = np.log(np.array([1.0, 1e12])), np.zeros(2)
    nth = _threads(job)
    t0 = time.time()
    tal = _point_kernel(N, nbatch, int(job.get("seed", 1)), E0, cut, Rout, edges, rlnE, rlnR, *tb.args())
    sec = time.time() - t0
    vol = 4.0 / 3.0 * math.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
    out = {"edges_cm": edges.tolist(), "R_out_cm": Rout, "particles": N, "energy_mev": job["energy_mev"],
           "cut_ev": cut, "version": VERSION, "seconds": sec, "threads": nth,
           "data": "ENDF/B-VIII.0 photo-atomic (OpenMC HDF5 files)"}
    for j, name in enumerate(("all", "full", "expo")):
        if name == "expo" and not resp:
            continue
        b = tal[:, j, :] / (N // nbatch) / vol[None, :]
        out[name] = b.mean(axis=0).tolist()
        out[name + "_sd"] = (b.std(axis=0, ddof=1) / math.sqrt(nbatch)).tolist()
    if resp:
        out["R_E0"] = float(np.exp(np.interp(math.log(E0 / 1e6), np.log(e_mev), np.log(R))))
    return out


def run(job):
    if "r_edges_cm" in job:
        return run_point(job)
    if job.get("particle", "photon") != "photon":
        raise SystemExit("the own Monte Carlo follows photons only")
    return run_slab(job)


def main(job_path, out_path):
    job = json.load(open(job_path, encoding="utf-8"))
    out = run(job)
    json.dump(out, open(out_path, "w", encoding="utf-8"))
    print("done", round(out.get("seconds", 0.0), 2), "s on", out.get("threads"), "threads")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
