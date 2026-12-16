"""Full-wave electromagnetics: the pieces both solvers share (numpy only, no SolverStudio imports, so the FEniCSx
script that runs in the Windows solver pack's Python can import it from this folder too).

Conventions (docs/research_fullwave.md):
* time dependence exp(-i omega t) inside the solvers (Elmer's VectorHelmholtz uses it); outgoing waves are exp(+i k r).
  S-parameters and fields are conjugated to the engineering exp(+j omega t) convention only when they are shown;
* lengths in mm, k0 = omega / c in 1/mm, E in V/mm; Hn = eta0 H (V/mm) so E and Hn carry the same units;
* weak form of curl(mu_r^-1 curl E) - k0^2 eps_r E = 0 with the boundary condition n x curl E + B E_t = L on a
  Robin boundary (n outward):   K - k0^2 M_eps - B G = -L-terms  (Elmer's sign; see fx_fullwave.py).

Port modes are normalised so that the integral of |e0|^2 over the port is 1 mm^2 x (1/mm^2) = 1: a mode of amplitude
a (V) carries the power |a|^2 / (2 Z_mode).
"""
from __future__ import annotations

import numpy as np

C0_MM = 299792458.0e3              # speed of light, mm/s (exact)
MU0 = 1.25663706127e-6             # vacuum permeability, N/A^2 (CODATA 2022, NIST; docs/research_fullwave.md)
ETA0 = MU0 * 299792458.0           # free-space wave impedance mu0 c, ohm
EPS0 = 1.0 / (MU0 * 299792458.0 ** 2)   # F/m


def _r(x):
    """A number as plain text for an expression (repr of a numpy float is 'np.float64(...)')."""
    return repr(float(x))


def k0_of(f_hz):
    return 2.0 * np.pi * np.asarray(f_hz, float) / C0_MM


# ---------------------------------------------------------------------------------------------------- port modes
def _unit(v):
    v = np.asarray(v, float)
    return v / np.linalg.norm(v)


def kc(port):
    """Cut-off wavenumber (1/mm) of the port mode: TE10 of a rectangular guide pi / a, TEM of a coaxial line 0."""
    if port["kind"] == "rect":
        return np.pi / float(port["a"])
    return 0.0


def beta(port, k0):
    """Propagation constant (1/mm) of the port mode at k0 (complex below cut-off: evanescent)."""
    er = float(port.get("eps_r", 1.0))
    return np.sqrt(complex(k0 * k0 * er - kc(port) ** 2))


def z_mode(port, k0):
    """Wave impedance of the mode (ohm): TE10 eta0 k0 / beta, TEM eta0 / sqrt(eps_r)."""
    if port["kind"] == "rect":
        return ETA0 * k0 / beta(port, k0)
    return ETA0 / np.sqrt(float(port.get("eps_r", 1.0)))


def mode_e(port, X):
    """Transverse mode field e0 at the points X (N, 3), normalised: integral of |e0|^2 over the port = 1."""
    X = np.asarray(X, float)
    if port["kind"] == "rect":
        a, b = float(port["a"]), float(port["b"])
        u, v = _unit(port["u"]), _unit(port["v"])
        s = (X - np.asarray(port["o"], float)) @ u
        amp = np.sqrt(2.0 / (a * b))
        return np.outer(amp * np.sin(np.pi * s / a), v)
    if port["kind"] == "coax":
        c, n = np.asarray(port["c"], float), _unit(port["n"])
        d = X - c
        d = d - np.outer(d @ n, n)
        r2 = np.maximum(np.einsum("ij,ij->i", d, d), 1e-300)
        amp = 1.0 / np.sqrt(2.0 * np.pi * np.log(float(port["ro"]) / float(port["ri"])))
        return amp * d / r2[:, None]
    raise ValueError(f"unknown port kind {port['kind']}")


def mode_expr(port):
    """The normalised mode as three expressions in x, y, z (text; for Elmer's MATC: tx(0), tx(1), tx(2))."""
    if port["kind"] == "rect":
        a, b = float(port["a"]), float(port["b"])
        u, v, o = _unit(port["u"]), _unit(port["v"]), np.asarray(port["o"], float)
        amp = np.sqrt(2.0 / (a * b))
        s = f"(({_r(u[0])})*(tx(0)-({_r(o[0])}))+({_r(u[1])})*(tx(1)-({_r(o[1])}))+({_r(u[2])})*(tx(2)-({_r(o[2])})))"
        return [f"({_r(amp * v[i])})*sin(pi*{s}/({_r(a)}))" for i in range(3)]
    if port["kind"] == "coax":
        c, n = np.asarray(port["c"], float), _unit(port["n"])
        amp = 1.0 / np.sqrt(2.0 * np.pi * np.log(float(port["ro"]) / float(port["ri"])))
        d = [f"(tx({i})-({_r(c[i])}))" for i in range(3)]
        dn = "(" + "+".join(f"({_r(n[i])})*{d[i]}" for i in range(3)) + ")"
        di = [f"({d[i]}-({_r(n[i])})*{dn})" for i in range(3)]
        r2 = "(" + "+".join(f"{x}^2" for x in di) + ")"
        return [f"({_r(amp)})*{di[i]}/{r2}" for i in range(3)]
    raise ValueError(f"unknown port kind {port['kind']}")


# ---------------------------------------------------------------------------------------------------- plane wave
def plane_wave(pw, X, k0, eps_r=1.0):
    """Incident plane wave E = E0 p exp(i k khat.r), Hn = eta0 H = khat x E (free space). X (N, 3) -> (E, Hn)."""
    kh, p = _unit(pw["dir"]), np.asarray(pw["pol"], float)
    p = p - kh * (p @ kh)
    p = _unit(p) * float(pw.get("E0", 1.0))
    ph = np.exp(1j * k0 * (np.asarray(X, float) @ kh))
    E = ph[:, None] * p[None, :]
    H = ph[:, None] * np.cross(kh, p)[None, :]
    return E, H


def plane_inc_expr(pw, k0):
    """The incident plane wave E = p exp(i k khat.r) as MATC expressions of tx(0..2) (Elmer's scattered-field
    conditions): (re[3], im[3], cos(phase), sin(phase), p)."""
    kh = _unit(pw["dir"])
    p = np.asarray(pw["pol"], float)
    p = _unit(p - kh * (p @ kh)) * float(pw.get("E0", 1.0))
    ph = "(" + "+".join(f"({_r(k0 * kh[i])})*tx({i})" for i in range(3)) + ")"
    cs, sn = f"cos({ph})", f"sin({ph})"
    return ([f"({_r(p[i])})*{cs}" for i in range(3)], [f"({_r(p[i])})*{sn}" for i in range(3)], cs, sn,
            [float(x) for x in p])


# ---------------------------------------------------------------------------------------------------- integrals
def tri_geom(P, T):
    """Areas and unit normals of the triangles T (K, 3) (normal by the corner order)."""
    a, b, c = P[T[:, 0]], P[T[:, 1]], P[T[:, 2]]
    n = np.cross(b - a, c - a)
    A = 0.5 * np.linalg.norm(n, axis=1)
    return A, n / np.maximum(2 * A, 1e-300)[:, None]


# 6-point degree-4 rule on the triangle (Dunavant 1985): (L1, L2, weight)
_D6 = [(0.445948490915965, 0.445948490915965, 0.223381589678011),
       (0.445948490915965, 0.108103018168070, 0.223381589678011),
       (0.108103018168070, 0.445948490915965, 0.223381589678011),
       (0.091576213509771, 0.091576213509771, 0.109951743655322),
       (0.091576213509771, 0.816847572980459, 0.109951743655322),
       (0.816847572980459, 0.091576213509771, 0.109951743655322)]


def _qp(P, T):
    """Quadrature points of the triangles T: (K, 3) corners or (K, 6) corners + mid-sides (ab, bc, ca), the field
    interpolated linearly or quadratically. Yields (x (K, 3), weight (K,), shape (n,)) - the value at x is
    sum_i shape[i] * F[T[:, i]]."""
    A, _ = tri_geom(P, T[:, :3])
    for l1, l2, w in _D6:
        l3 = 1.0 - l1 - l2
        x = l1 * P[T[:, 0]] + l2 * P[T[:, 1]] + l3 * P[T[:, 2]]
        if T.shape[1] == 6:
            N = np.array([l1 * (2 * l1 - 1), l2 * (2 * l2 - 1), l3 * (2 * l3 - 1), 4 * l1 * l2, 4 * l2 * l3,
                          4 * l3 * l1])
        else:
            N = np.array([l1, l2, l3])
        yield x, A * w, N


def _interp(F, T, N):
    return sum(N[i] * F[T[:, i]] for i in range(len(N)))


def port_amp(P, T, E, port):
    """Amplitude of the port mode in the nodal field E (N, 3) on the port triangles T ((K, 3) or (K, 6)): integral
    of E . e0 dS (e0 normalised: the amplitude of a pure mode a e0 is a)."""
    out = 0.0 + 0.0j
    for x, w, N in _qp(P, T):
        out += np.sum(w * np.einsum("ij,ij->i", _interp(E, T, N), mode_e(port, x)))
    return complex(out)


def sphere_dirs(n_theta=37, n_phi=72):
    """Unit directions on a theta (0..pi) x phi (0..2pi) grid: (theta, phi, r_hat (nt, np, 3))."""
    th = np.linspace(0.0, np.pi, n_theta)
    ph = np.linspace(0.0, 2 * np.pi, n_phi, endpoint=False)
    T, F = np.meshgrid(th, ph, indexing="ij")
    r = np.stack([np.sin(T) * np.cos(F), np.sin(T) * np.sin(F), np.cos(T)], axis=-1)
    return th, ph, r


def far_field(P, T, normals, E, Hn, k0, rhat):
    """Far field of the equivalent currents on a closed surface (Huygens / Stratton-Chu), exp(-i omega t):
        J = n x H, M = -n x E,  N = sum J exp(-i k rhat.r') dS,  L = sum M exp(-i k rhat.r') dS
        r E_theta exp(-ikr) -> (i k / 4 pi) (L_phi + eta0 N_theta),  r E_phi exp(-ikr) -> -(i k / 4 pi)(L_theta - eta0 N_phi)
    (Balanis, Antenna Theory 3rd ed. eq. 12-12a,b with j -> -i). With Hn = eta0 H, eta0 N = sum n x Hn ...
    rhat: (..., 3) directions. Returns (r E_theta, r E_phi) in V (field x distance, the exp(ikr) dropped)."""
    nrm = np.asarray(normals, float)
    sh = rhat.shape[:-1]
    R = rhat.reshape(-1, 3)
    th = np.arccos(np.clip(R[:, 2], -1, 1))
    ph = np.arctan2(R[:, 1], R[:, 0])
    eth = np.stack([np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)], axis=1)
    eph = np.stack([-np.sin(ph), np.cos(ph), np.zeros_like(ph)], axis=1)
    Nv = np.zeros((len(R), 3), complex)
    Lv = np.zeros((len(R), 3), complex)
    for x, w, Nf in _qp(P, T):
        e = _interp(E, T, Nf)
        h = _interp(Hn, T, Nf)
        Jn = np.cross(nrm, h) * w[:, None]                  # eta0 J dS
        Mm = -np.cross(nrm, e) * w[:, None]                 # M dS
        for s0 in range(0, len(R), 512):
            ph_ = np.exp(-1j * k0 * (R[s0:s0 + 512] @ x.T))  # (nd, K)
            Nv[s0:s0 + 512] += ph_ @ Jn
            Lv[s0:s0 + 512] += ph_ @ Mm
    Nth, Nph = np.einsum("ij,ij->i", Nv, eth), np.einsum("ij,ij->i", Nv, eph)
    Lth, Lph = np.einsum("ij,ij->i", Lv, eth), np.einsum("ij,ij->i", Lv, eph)
    c = 1j * k0 / (4 * np.pi)
    Et = c * (Lph + Nth)
    Ep = -c * (Lth - Nph)
    return Et.reshape(sh), Ep.reshape(sh)


def _tet_rule(n=3):
    """n^3 Gauss points on the tetrahedron (collapsed cube): barycentric coordinates (Q, 4), weights (sum 1)."""
    g, w = np.polynomial.legendre.leggauss(n)
    g, w = 0.5 * (g + 1), 0.5 * w
    a, b, c = (q.ravel() for q in np.meshgrid(g, g, g, indexing="ij"))
    wa, wb, wc = (q.ravel() for q in np.meshgrid(w, w, w, indexing="ij"))
    y, z = (1 - a) * b, (1 - a) * (1 - b) * c
    return np.stack([1 - a - y - z, a, y, z], 1), 6 * wa * wb * wc * (1 - a) ** 2 * (1 - b)


def _theta_phi(R):
    th, ph = np.arccos(np.clip(R[:, 2], -1, 1)), np.arctan2(R[:, 1], R[:, 0])
    return (np.stack([np.cos(th) * np.cos(ph), np.cos(th) * np.sin(ph), -np.sin(th)], axis=1),
            np.stack([-np.sin(ph), np.cos(ph), np.zeros_like(ph)], axis=1))


class ShellFarField:
    """Far field from the ELECTRIC field in the air shell r0 < |x - c| < r1 around the structure, exp(-i omega t).

    With a smooth step eta(r) (0 at r0, 1 at r1) the field eta E is an exact radiating field of free space whose
    source f = curl curl (eta E) - k^2 eta E lies in the shell, so the far field is the plain source integral
        r E . p exp(-ikr) -> (1 / 4 pi) int f . p exp(-i k rhat . x) dV      (p perpendicular to rhat);
    all derivatives are then moved from E to eta and the exponential by parts:
        = (1 / 4 pi) int exp(-i k rhat.x) p . [ (lap eta - 2 i k rhat.g) E - Hess(eta) E + i k (rhat.E) g ] dV,
    g = grad eta. Neither H nor any derivative of the finite-element field enters, and the integral averages the
    local error out. far_field() (E and H on one sphere) is first order in that error: on the same solutions the
    monopole of tests/bench_fullwave.py A1 radiated 3.5-7.3 % more power than it accepted, here 0.2-1.3 %; a metal
    sphere's RCS (ka 1) was 3.6 % off Mie, here 1.6 % (2026-12-16)."""

    def __init__(self, P, T10, center, r0, r1):
        c = np.asarray(center, float)
        r = np.linalg.norm(P[T10[:, :4]] - c, axis=2)
        self.T = T10[(r.max(1) > r0) & (r.min(1) < r1)]
        X = P[self.T[:, :4]]
        vol = np.abs(np.linalg.det(X[:, 1:] - X[:, :1])) / 6.0
        self.pts, self.r1 = [], float(r1)
        h = r1 - r0
        for l, w in zip(*_tet_rule()):
            N = np.r_[l * (2 * l - 1), [4 * l[a] * l[b] for a, b in _T10_EDGES]]
            x = np.einsum("i,eij->ej", l, X)
            rr = np.linalg.norm(x - c, axis=1)
            k = np.nonzero((rr > r0) & (rr < r1))[0]
            s = (rr[k] - r0) / h                                   # eta = 10 s^3 - 15 s^4 + 6 s^5
            d1, d2 = 30 * s ** 2 * (1 - s) ** 2 / h, 60 * s * (1 - s) * (1 - 2 * s) / h ** 2
            self.pts.append((k, N, x[k], (x[k] - c) / rr[k][:, None], rr[k], w * vol[k], d1, d2))
        self.c = c

    def direct(self, E, k0, rhat):
        """(r E_theta, r E_phi) at the unit directions rhat (..., 3)."""
        R = np.asarray(rhat, float).reshape(-1, 3)
        V = np.zeros((len(R), 3), complex)
        for k, N, x, u, r, w, d1, d2 in self.pts:
            e = np.einsum("i,eij->ej", N, E[self.T[k]])
            er = np.einsum("ij,ij->i", u, e)[:, None] * u
            # (lap eta - Hess eta) E, lap = d2 + 2 d1 / r, Hess = d2 uu + d1 / r (1 - uu)
            s0 = (w * d2)[:, None] * (e - er) + (w * d1 / r)[:, None] * (e + er)
            g = w * d1
            for a in range(0, len(R), 256):
                q = R[a:a + 256]
                ph = np.exp(-1j * k0 * (q @ x.T))
                V[a:a + 256] += ph @ s0 + 1j * k0 * (((ph * (q @ e.T)) * g) @ u - 2 * (((ph * (q @ u.T)) * g) @ e))
        V /= 4 * np.pi
        et, ep = _theta_phi(R)
        sh = np.shape(rhat)[:-1]
        return (V * et).sum(1).reshape(sh), (V * ep).sum(1).reshape(sh)

    def grid(self, E, k0, rhat):
        """The same on many directions: the far-field vector is band-limited on the sphere (degree ~ k r), so it is
        computed on a small Gauss grid, expanded in spherical harmonics and evaluated at rhat."""
        from scipy.special import lpmv, gammaln
        kr = k0 * (self.r1 + float(np.linalg.norm(self.c)))        # (phases are taken from the origin)
        L = int(np.ceil(kr + 6.0 * max(kr, 1.0) ** (1.0 / 3.0))) + 2
        R = np.asarray(rhat, float).reshape(-1, 3)
        if (L + 1) * (2 * L + 2) >= len(R):
            return self.direct(E, k0, rhat)
        z, wz = np.polynomial.legendre.leggauss(L + 1)
        f = 2 * np.pi * np.arange(2 * L + 2) / (2 * L + 2)
        Z, F = np.meshgrid(z, f, indexing="ij")
        s = np.sqrt(1 - Z ** 2)
        D = np.stack([s * np.cos(F), s * np.sin(F), Z], -1)
        Et, Ep = self.direct(E, k0, D)
        et, ep = _theta_phi(D.reshape(-1, 3))
        V = (Et.ravel()[:, None] * et + Ep.ravel()[:, None] * ep).reshape(L + 1, 2 * L + 2, 3)
        Fm = np.fft.fft(V, axis=1) / (2 * L + 2)                   # exp(+i m phi) coefficients
        ph = np.arctan2(R[:, 1], R[:, 0])
        ct, inv = np.unique(np.round(np.clip(R[:, 2], -1, 1), 12), return_inverse=True)
        out = np.zeros((len(R), 3), complex)
        for m in range(L + 1):
            l = np.arange(m, L + 1)
            nrm = np.exp(0.5 * (np.log((2 * l + 1) / 2.0) + gammaln(l - m + 1) - gammaln(l + m + 1)))[:, None]
            A, B = nrm * lpmv(m, l[:, None], z[None, :]), nrm * lpmv(m, l[:, None], ct[None, :])
            for mm in ((m, -m) if m else (0,)):
                out += ((B.T @ ((A * wz) @ Fm[:, mm]))[inv]) * np.exp(1j * mm * ph)[:, None]
        et, ep = _theta_phi(R)
        sh = np.shape(rhat)[:-1]
        return (out * et).sum(1).reshape(sh), (out * ep).sum(1).reshape(sh)


def rcs(Et, Ep, E0=1.0):
    """Radar cross-section sigma = 4 pi r^2 |Es|^2 / |Einc|^2 (mm^2) from the far field r E (V)."""
    return 4 * np.pi * (np.abs(Et) ** 2 + np.abs(Ep) ** 2) / abs(E0) ** 2


def radiated_power(Et, Ep, theta, phi):
    """Power through a sphere at infinity (W): integral of r^2 |E|^2 / (2 eta0) dOmega on the theta x phi grid
    (trapezoid in theta, periodic in phi)."""
    U = (np.abs(Et) ** 2 + np.abs(Ep) ** 2) / (2 * ETA0)
    w_t = np.sin(theta)
    tr = getattr(np, "trapezoid", None) or getattr(np, "trapz")     # NumPy 2 has only trapezoid
    return float(tr(U.mean(axis=1) * w_t, theta) * 2 * np.pi)


_T10_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))


def nodal_curl_tet10(P, T, E):
    """curl of a quadratic nodal field E (N, 3) on 10-node tetrahedra (corners + mid-edges in the order above),
    evaluated at every node of every element and averaged over the elements around a node (volume weights).
    Used for H = curl E / (i k0) of eigenmodes: the same code for every solver."""
    X = P[T[:, :4]]
    J = np.stack([X[:, 1] - X[:, 0], X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]], axis=1)
    Ji = np.linalg.inv(J)
    G = np.concatenate([-Ji.sum(axis=2, keepdims=True), Ji], axis=2)       # (M, 3, 4): grad L_k = G[:, :, k]
    vol = np.abs(np.linalg.det(J)) / 6.0
    lam = np.zeros((10, 4))
    for k in range(4):
        lam[k, k] = 1.0
    for e, (a, b) in enumerate(_T10_EDGES):
        lam[4 + e, a] = lam[4 + e, b] = 0.5
    Ee = E[T]                                                               # (M, 10, 3)
    out = np.zeros((len(P), 3), complex if np.iscomplexobj(E) else float)
    w = np.zeros(len(P))
    for q in range(10):
        l = lam[q]
        # gradients of the 10 shape functions at node q: (M, 3, 10)
        gN = [G[:, :, k] * (4 * l[k] - 1) for k in range(4)]
        gN += [4 * (l[b] * G[:, :, a] + l[a] * G[:, :, b]) for a, b in _T10_EDGES]
        gN = np.stack(gN, axis=2)
        D = np.einsum("mik,mkj->mij", gN, Ee)                               # dE_j/dx_i
        cu = np.stack([D[:, 1, 2] - D[:, 2, 1], D[:, 2, 0] - D[:, 0, 2], D[:, 0, 1] - D[:, 1, 0]], axis=1)
        np.add.at(out, T[:, q], cu * vol[:, None])
        np.add.at(w, T[:, q], vol)
    return out / np.maximum(w, 1e-300)[:, None]


def nodal_curl_tet(P, Tt, E):
    """Element curl of a nodal (P1) field on linear tetrahedra -> nodal average (N, 3). Used for H of the
    eigenmodes when a solver gives E only."""
    X = P[Tt]
    J = np.stack([X[:, 1] - X[:, 0], X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]], axis=1)   # rows = edges
    Ji = np.linalg.inv(J)                                    # grad phi_k = Ji[:, :, k-1]
    G = np.concatenate([-Ji.sum(axis=2, keepdims=True), Ji], axis=2)                  # (M, 3, 4)
    Ee = E[Tt]                                               # (M, 4, 3)
    D = np.einsum("mik,mkj->mij", G, Ee)                     # D[m, i, j] = d E_j / d x_i
    cu = np.stack([D[:, 1, 2] - D[:, 2, 1], D[:, 2, 0] - D[:, 0, 2], D[:, 0, 1] - D[:, 1, 0]], axis=1)
    vol = np.abs(np.linalg.det(J)) / 6.0
    out = np.zeros((len(P), 3), complex if np.iscomplexobj(E) else float)
    w = np.zeros(len(P))
    for k in range(4):
        np.add.at(out, Tt[:, k], cu * vol[:, None])
        np.add.at(w, Tt[:, k], vol)
    return out / np.maximum(w, 1e-300)[:, None]
