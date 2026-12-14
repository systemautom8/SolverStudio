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

C0_MM = 299792458.0e3              # speed of light, mm/s
ETA0 = 376.730313412               # free-space wave impedance, ohm (mu0 c; CODATA 2018 value of mu0 = 1.25663706212e-6)
EPS0 = 8.8541878128e-12            # F/m
MU0 = 1.25663706212e-6             # H/m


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


def plane_load_expr(pw, k0, center):
    """Robin load L of the total-field formulation on a spherical absorbing boundary (centre `center`). The
    first-order absorbing condition n x curl E + B E_t = L with B = i k (an outgoing exp(+ikr) wave has
    n x curl E = -i k E_t) is applied to the scattered field E - Einc:
        L = n x curl Einc + i k Einc_t = i k [n x (khat x p) - n x (n x p)] exp(i k khat.r)
    Returned as (re[3], im[3]) MATC expressions of tx(0..2); n = (x - c) / |x - c|."""
    kh, p = _unit(pw["dir"]), np.asarray(pw["pol"], float)
    p = _unit(p - kh * (p @ kh)) * float(pw.get("E0", 1.0))
    c = np.asarray(center, float)
    d = [f"(tx({i})-({_r(c[i])}))" for i in range(3)]
    rr = "sqrt(" + "+".join(f"{x}^2" for x in d) + ")"
    n = [f"({d[i]}/{rr})" for i in range(3)]
    q = np.cross(kh, p)                                     # khat x p
    # n x q and n x (n x p) = n (n.p) - p
    nxq = [f"({n[1]}*({_r(q[2])})-{n[2]}*({_r(q[1])}))", f"({n[2]}*({_r(q[0])})-{n[0]}*({_r(q[2])}))",
           f"({n[0]}*({_r(q[1])})-{n[1]}*({_r(q[0])}))"]
    ndp = "(" + "+".join(f"{n[i]}*({_r(p[i])})" for i in range(3)) + ")"
    nnp = [f"({n[i]}*{ndp}-({_r(p[i])}))" for i in range(3)]
    ph = "(" + "+".join(f"({_r(k0 * kh[i])})*tx({i})" for i in range(3)) + ")"
    # g = i k (nxq - nnp) exp(i ph): re = -k (nxq - nnp) sin(ph), im = k (nxq - nnp) cos(ph)
    re = [f"(-({_r(k0)})*({nxq[i]}-{nnp[i]})*sin({ph}))" for i in range(3)]
    im = [f"(({_r(k0)})*({nxq[i]}-{nnp[i]})*cos({ph}))" for i in range(3)]
    return re, im


def plane_load(pw, X, k0, center):
    """The same load as plane_load_expr, evaluated at points X (N, 3) -> complex (N, 3)."""
    kh, p = _unit(pw["dir"]), np.asarray(pw["pol"], float)
    p = _unit(p - kh * (p @ kh)) * float(pw.get("E0", 1.0))
    d = np.asarray(X, float) - np.asarray(center, float)
    n = d / np.linalg.norm(d, axis=1)[:, None]
    q = np.cross(kh, p)
    nxq = np.cross(n, q)
    nnp = n * (n @ p)[:, None] - p[None, :]
    ph = np.exp(1j * k0 * (np.asarray(X, float) @ kh))
    return 1j * k0 * (nxq - nnp) * ph[:, None]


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
