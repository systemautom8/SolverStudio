"""Method of moments for parallel straight wires (a Yagi-Uda array, a dipole) - written for this app as an independent
check of NEC-2 (NEC-2 point-matches the electric-field equation with its own three-term sinusoidal current functions;
this solver tests the mixed-potential equation with the same triangle functions it expands the current in).

Every wire i lies along z at (x_i, y_i), from -h_i to +h_i; its current is a sum of triangle functions T_n on N_i
equal segments (N_i even: a node at the feed, z = 0), zero at both ends. Galerkin testing of the mixed-potential
electric-field equation gives Z I = V with

    Z_mn = j omega mu  int int T_m(z) T_n(z') G(z - z') dz dz'  +  1 / (j omega eps)  int int T_m'(z) T_n'(z') G dz dz'

and V_m = V at the feed node (a delta-gap source tested by T_m). G = exp(-jkR) / (4 pi R): between two wires
R = sqrt(u^2 + d^2) (d = the distance between their axes); on a wire itself the EXACT thin-wire kernel, the current
spread evenly round the surface: G(u) = 1/(2 pi) int_0^2pi exp(-jkR)/(4 pi R) dphi, R = sqrt(u^2 + 4a^2 sin^2(phi/2)),
whose static part K(m) / (2 pi^2 sqrt(u^2 + 4a^2)) (m = 4a^2/(u^2 + 4a^2)) goes like ln(8a/|u|) / (4 pi^2 a) at
u = 0: that log is integrated exactly, the rest by Gauss-Legendre. Units: metres, hertz, ohm.

Far field of z-directed currents: E_theta ~ sin(theta) sum_i exp(jk r_hat . rho_i) int I_i(z) exp(jkz cos theta) dz.
Directivity D = 4 pi U / P_rad, P_rad from the far field over the whole sphere; the input power 1/2 Re(V I(0)*) must
equal it (the energy balance, reported as a check of the solution).

History (2026-12-10): a Hallén point-matching version converged only as N^-0.7 on the Yagi (the half segment at
each wire's tip was never tested) and, on the reduced kernel R = sqrt(u^2 + a^2), drifted through the answer as the
segments shrank below the radius - replaced by this Galerkin form.
"""
from __future__ import annotations

import math

import numpy as np

C0 = 299792458.0
ETA0 = 376.730313668
MU0 = 4e-7 * math.pi * 1.00000000055      # CODATA 2018: mu0 = 1.00000000055 x 4 pi 1e-7
EPS0 = 1.0 / (MU0 * C0 * C0)

_XG8, _WG8 = np.polynomial.legendre.leggauss(8)
_XG16, _WG16 = np.polynomial.legendre.leggauss(16)


def _pts(a, b, xg, wg):
    """Gauss points and weights on [a, b] for arrays a, b (broadcast over the last axis)."""
    a = np.asarray(a, float)[..., None]
    b = np.asarray(b, float)[..., None]
    return 0.5 * (b - a) * xg + 0.5 * (a + b), 0.5 * (b - a) * wg


class _SelfKernel:
    """The exact thin-wire kernel of one wire: G(u) = Gs(u) + Gd(u); Gs = K(m)/(2 pi^2 sqrt(u^2 + 4a^2)) (static),
    Gd = 1/pi int_0^pi (exp(-jkR) - 1)/(4 pi R) dphi (smooth, tabulated in |u| and interpolated)."""

    def __init__(self, a, k, umax):
        self.a, self.k = a, k
        xg, wg = _XG16, _WG16
        ph = 0.5 * math.pi * (xg + 1.0)
        self.s4 = 4 * a * a * np.sin(ph / 2) ** 2
        self.wph = 0.5 * math.pi * wg
        self.ut = np.linspace(0.0, umax * 1.001 + 1e-12, 6001)
        R = np.sqrt(self.ut[:, None] ** 2 + self.s4[None, :])
        f = np.where(R > 0, (np.exp(-1j * k * R) - 1.0) / np.where(R > 0, R, 1.0), -1j * k)
        self.gd = (f * self.wph).sum(1) / (4 * math.pi ** 2)
        self.lead = 1.0 / (4 * math.pi ** 2 * a)

    def static(self, u):
        from scipy.special import ellipk
        q2 = u * u + 4 * self.a * self.a
        return ellipk(4 * self.a * self.a / q2) / (2 * math.pi ** 2 * np.sqrt(q2))

    def dyn(self, u):
        au = np.abs(u)
        return np.interp(au, self.ut, self.gd.real) + 1j * np.interp(au, self.ut, self.gd.imag)

    def log_part(self, u):
        return self.lead * np.log(8 * self.a / np.abs(u))


def _F0(u):
    au = np.abs(u)
    return np.where(au > 0, u * np.log(np.where(au > 0, au, 1.0)) - u, 0.0)


def _F1(u):
    au = np.abs(u)
    return np.where(au > 0, 0.5 * u * u * np.log(np.where(au > 0, au, 1.0)) - 0.25 * u * u, 0.0)


def _inner_self(K, zo, so, zn):
    """For observation points zo (on segment so of the same wire) and every source segment s of the wire:
    P = int_s G dz', Q0 = int_s (z_{s+1} - z')/dz G dz', Q1 = int_s (z' - z_s)/dz G dz'.  Shapes (No, Ns)."""
    ns = len(zn) - 1
    dz = zn[1] - zn[0]
    a0, a1 = zn[:-1], zn[1:]
    No = len(zo)
    P = np.zeros((No, ns), complex)
    Q0 = np.zeros((No, ns), complex)
    Q1 = np.zeros((No, ns), complex)
    sidx = np.arange(ns)
    near = np.abs(sidx[None, :] - so[:, None]) <= 2                     # (No, Ns): log part done exactly
    # Gauss points of every source segment (Ns, 16); the observation point's own segment is split at zo
    zq, wq = _pts(a0, a1, _XG16, _WG16)
    for o in range(No):
        u = zq - zo[o]                                                   # (Ns, 16)
        G = K.static(u) + K.dyn(u)
        G = G - np.where(near[o][:, None], K.log_part(u), 0.0)
        own = so[o]
        # replace the own segment by two halves split at the observation point
        G_own = None
        parts = [(a0[own], zo[o]), (zo[o], a1[own])]
        zp = np.concatenate([_pts(p0, p1, _XG16, _WG16)[0] for p0, p1 in parts])
        wp = np.concatenate([_pts(p0, p1, _XG16, _WG16)[1] for p0, p1 in parts])
        up = zp - zo[o]
        G_own = K.static(up) + K.dyn(up) - K.log_part(up)
        Pw = (G * wq).sum(1)
        Q0w = (G * wq * (a1[:, None] - zq)).sum(1) / dz
        Q1w = (G * wq * (zq - a0[:, None])).sum(1) / dz
        Pw[own] = (G_own * wp).sum()
        Q0w[own] = (G_own * wp * (a1[own] - zp)).sum() / dz
        Q1w[own] = (G_own * wp * (zp - a0[own])).sum() / dz
        P[o], Q0[o], Q1[o] = Pw, Q0w, Q1w
    # the log asymptote, exactly, on the near segments: weights c0 + c1 u, u = z' - zo
    ua = a0[None, :] - zo[:, None]
    ub = a1[None, :] - zo[:, None]
    Il0, Il1 = _F0(ub) - _F0(ua), _F1(ub) - _F1(ua)
    Ii0, Ii1 = ub - ua, 0.5 * (ub * ub - ua * ua)
    l8a = math.log(8 * K.a)

    def logint(c0, c1):
        return K.lead * (l8a * (c0 * Ii0 + c1 * Ii1) - (c0 * Il0 + c1 * Il1))
    zob = zo[:, None]
    P += np.where(near, logint(1.0, 0.0), 0.0)
    Q0 += np.where(near, logint((a1[None, :] - zob) / dz, -1.0 / dz), 0.0)
    Q1 += np.where(near, logint((zob - a0[None, :]) / dz, 1.0 / dz), 0.0)
    return P, Q0, Q1


def _inner_reduced(zo, zn, a, k):
    """The solid-wire (reduced) kernel of a wire with itself, R = sqrt(u^2 + a^2): the current on the axis, the
    field on the surface - the model NEC-2's thin-wire kernel stands for (the current falls linearly to zero at a
    tip). 1/R is integrated exactly (asinh / R terms), (exp(-jkR) - 1)/R by Gauss-Legendre."""
    ns = len(zn) - 1
    dz = zn[1] - zn[0]
    a0, a1 = zn[:-1], zn[1:]
    zq, wq = _pts(a0, a1, _XG16, _WG16)                                 # (Ns, 16)
    u = zq[None, :, :] - zo[:, None, None]
    R = np.sqrt(u * u + a * a)
    Gs = (np.exp(-1j * k * R) - 1.0) / R * wq[None]
    P = Gs.sum(2)
    Q0 = (Gs * (a1[:, None] - zq)[None]).sum(2) / dz
    Q1 = (Gs * (zq - a0[:, None])[None]).sum(2) / dz
    ua = a0[None, :] - zo[:, None]
    ub = a1[None, :] - zo[:, None]
    Ra, Rb = np.sqrt(ua * ua + a * a), np.sqrt(ub * ub + a * a)
    L1 = np.arcsinh(ub / a) - np.arcsinh(ua / a)                        # int 1/R du
    Lu = Rb - Ra                                                         # int u/R du
    zob = zo[:, None]
    P = (P + L1) / (4 * math.pi)
    # weights in u = z' - zo: falling (a1 - zo - u)/dz, rising (zo - a0 + u)/dz
    Q0 = (Q0 + ((a1[None, :] - zob) * L1 - Lu) / dz) / (4 * math.pi)
    Q1 = (Q1 + ((zob - a0[None, :]) * L1 + Lu) / dz) / (4 * math.pi)
    return P, Q0, Q1


def _inner_mutual(zo, zn, d, k):
    ns = len(zn) - 1
    dz = zn[1] - zn[0]
    a0, a1 = zn[:-1], zn[1:]
    zq, wq = _pts(a0, a1, _XG8, _WG8)                                   # (Ns, 8)
    u = zq[None, :, :] - zo[:, None, None]
    R = np.sqrt(u * u + d * d)
    G = np.exp(-1j * k * R) / (4 * math.pi * R) * wq[None]
    P = G.sum(2)
    Q0 = (G * (a1[:, None] - zq)[None]).sum(2) / dz
    Q1 = (G * (zq - a0[:, None])[None]).sum(2) / dz
    return P, Q0, Q1


def _tri_integral(zc, dz, a, b):
    """Integral over [a, b] of the triangle function of half-width dz centred at zc (height 1)."""
    def F(z):
        u = np.clip((np.asarray(z, float) - zc) / dz, -1.0, 1.0)
        return dz * np.where(u < 0, 0.5 * (u + 1) ** 2, 0.5 + u - 0.5 * u * u)
    return F(b) - F(a)


def solve(wires, radius, f, feeds, segments=None, kernel="reduced", gap=0.0):
    """wires: [(x, y, half_length)] (m); radius (m); f (Hz); feeds: {wire index: voltage at its centre}.
    gap (m): 0 = a delta-gap source at the centre node (tested by its triangle); > 0 = the voltage spread as a uniform
    field V / gap over |z| < gap / 2 (each test triangle takes its share) - the feed of a fat wire.
    Returns (node currents per wire, ends included (zero), node positions per wire)."""
    k = 2 * math.pi * f / C0
    w = 2 * math.pi * f
    seg = seg_of(wires, radius, segments)
    nodes = [np.linspace(-h, h, n + 1) for (_x, _y, h), n in zip(wires, seg)]
    off = np.cumsum([0] + [n - 1 for n in seg])       # unknowns: the interior nodes of each wire
    nu = int(off[-1])
    Z = np.zeros((nu, nu), complex)
    V = np.zeros(nu, complex)
    for i, (xi, yi, hi) in enumerate(wires):
        zn_i = nodes[i]
        n_i = seg[i]
        dz_i = zn_i[1] - zn_i[0]
        # observation (test) points: 8 Gauss points on every test segment
        zo, wo = _pts(zn_i[:-1], zn_i[1:], _XG8, _WG8)                 # (Ns_i, 8)
        so = np.repeat(np.arange(n_i), len(_XG8))
        zo_f, wo_f = zo.ravel(), wo.ravel()
        a0i = np.repeat(zn_i[:-1], len(_XG8))
        a1i = np.repeat(zn_i[1:], len(_XG8))
        t_fall = (a1i - zo_f) / dz_i                     # test function on its segment: falling part (node so)
        t_rise = (zo_f - a0i) / dz_i                     # rising part (node so + 1)
        if feeds.get(i) and gap > 0:
            V[off[i]:off[i + 1]] = feeds[i] / gap * _tri_integral(zn_i[1:n_i], dz_i, -gap / 2, gap / 2)
        elif feeds.get(i):
            V[off[i] + n_i // 2 - 1] = feeds[i]          # node n_i/2 is z = 0 (interior node index n_i/2 - 1)
        # test node p (interior node 1..n_i-1 of wire i): rising part on segment p-1, falling part on segment p;
        # derivative +1/dz on p-1, -1/dz on p. Each observation point (on segment so) feeds two test nodes.
        No = len(zo_f)
        Wv = np.zeros((n_i + 1, No))                     # rows: all nodes 0..n_i (the ends are dropped below)
        Ws = np.zeros((n_i + 1, No))
        col = np.arange(No)
        Wv[so + 1, col] = wo_f * t_rise
        Wv[so, col] = wo_f * t_fall
        Ws[so + 1, col] = wo_f / dz_i
        Ws[so, col] = -wo_f / dz_i
        Wv, Ws = Wv[1:n_i], Ws[1:n_i]
        for j, (xj, yj, hj) in enumerate(wires):
            zn_j = nodes[j]
            n_j = seg[j]
            dz_j = zn_j[1] - zn_j[0]
            if i == j and kernel == "exact":
                K = _SelfKernel(radius, k, 2 * hi)
                P, Q0, Q1 = _inner_self(K, zo_f, so, zn_j)
            elif i == j:
                P, Q0, Q1 = _inner_reduced(zo_f, zn_j, radius, k)
            else:
                P, Q0, Q1 = _inner_mutual(zo_f, zn_j, math.hypot(xi - xj, yi - yj), k)
            # basis n (interior node q = 1..n_j-1 of wire j): rising on segment q-1 (Q1), falling on segment q (Q0);
            # derivative +1/dz on segment q-1, -1/dz on segment q
            Avec = Q1[:, :n_j - 1] + Q0[:, 1:]                               # int T_n G dz'   (No, n_j-1)
            Asc = (P[:, :n_j - 1] - P[:, 1:]) / dz_j                       # int T_n' G dz'  (No, n_j-1)
            blk = 1j * w * MU0 * (Wv @ Avec) + (1.0 / (1j * w * EPS0)) * (Ws @ Asc)
            Z[off[i]:off[i + 1], off[j]:off[j + 1]] = blk
    x = np.linalg.solve(Z, V)
    cur = [np.concatenate([[0.0], x[off[i]:off[i + 1]], [0.0]]) for i in range(len(wires))]
    return cur, nodes


def input_impedance(cur, nodes, feed, V=1.0):
    zn = nodes[feed]
    I0 = complex(cur[feed][len(zn) // 2])            # the centre node
    return V / I0, I0


def pattern(wires, cur, nodes, f, theta, phi):
    """|E_theta|^2 (to a constant) on the (theta, phi) grid (radians)."""
    k = 2 * math.pi * f / C0
    TH, PH = np.meshgrid(theta, phi, indexing="ij")
    E = np.zeros(TH.shape, complex)
    for (x, y, _h), I, zn in zip(wires, cur, nodes):
        zf = np.linspace(zn[0], zn[-1], 40 * (len(zn) - 1) + 1)
        If = np.interp(zf, zn, I.real) + 1j * np.interp(zf, zn, I.imag)
        ct = np.cos(theta)
        F = np.trapezoid(If[None, :] * np.exp(1j * k * zf[None, :] * ct[:, None]), zf, axis=1)        # (n_theta,)
        E += np.exp(1j * k * np.sin(TH) * (x * np.cos(PH) + y * np.sin(PH))) * F[:, None]
    E *= np.sin(TH)
    return np.abs(E) ** 2


def antenna(elements, radius, f0, driven, freqs=None, segments=None, kernel="reduced", gap=0.0):
    """A Yagi-Uda (or a single dipole): elements [(x m, length m)] along x, wires along z, fed at the centre of
    elements[driven] with 1 V (gap: see solve). Returns dict like nec_antenna.py's: f, R, X over freqs; at f0 the gain
    pattern of the horizontal plane (dBi, phi 0..360, forward = +x), forward / backward gain, R_f0, X_f0 and the
    energy balance."""
    wires = [(float(x), 0.0, float(L) / 2) for x, L in elements]
    freqs = list(freqs) if freqs is not None else [f0]
    R, X = [], []
    for f in freqs:
        cur, nodes = solve(wires, radius, f, {driven: 1.0}, segments, kernel, gap)
        Zin, _ = input_impedance(cur, nodes, driven)
        R.append(float(Zin.real))
        X.append(float(Zin.imag))
    cur, nodes = solve(wires, radius, f0, {driven: 1.0}, segments, kernel, gap)
    Zin, I0 = input_impedance(cur, nodes, driven)
    k = 2 * math.pi * f0 / C0
    th = np.radians(np.arange(0.0, 180.01, 1.0))
    ph = np.radians(np.arange(0.0, 360.01, 2.0))
    U = pattern(wires, cur, nodes, f0, th, ph)
    P = np.trapezoid(np.trapezoid(U, ph, axis=1) * np.sin(th), th)
    phi_c = np.radians(np.arange(0.0, 360.01, 1.0))
    Uc = pattern(wires, cur, nodes, f0, np.array([math.pi / 2]), phi_c)[0]
    cut = 10 * np.log10(np.maximum(4 * math.pi * Uc / P, 1e-12))
    p_rad = ETA0 * k * k / (32 * math.pi ** 2) * P   # far-field constant: |E|^2 r^2 / (2 eta) with E = j eta k I../(4 pi)
    p_in = 0.5 * (1.0 * np.conj(I0)).real
    return {"f": [float(f) for f in freqs], "R": R, "X": X, "R_f0": float(Zin.real), "X_f0": float(Zin.imag), "f0": f0,
            "pattern_phi_deg": list(range(361)), "pattern_dBi": cut.tolist(), "gain_fwd_dBi": float(cut[0]),
            "gain_back_dBi": float(cut[180]), "gain_max_dBi": float(cut.max()),
            "energy_balance": float(p_rad / p_in) if p_in else float("nan"), "segments": seg_of(wires, radius, segments)}


SEG_PER_RADIUS = 1.6     # segment length / wire radius (see seg_of)


def seg_of(wires, radius, segments=None):
    """Segments per wire: even (a node at the feed), about 1.6 wire radii long, 20 to 200. The solid-wire kernel
    is accurate down to segments about a radius long and goes astray below; at 1.6 radii both published Yagi
    designs agree with NEC-2 (99 / 31 segments) within 0.1 dB in gain (measured 2026-12-10: 5 elements 9.320 vs
    9.308 dBi at 120 segments, 3 elements 9.005 vs 9.00 at 80)."""
    out = []
    for (_x, _y, h) in wires:
        n = int(segments or min(200, max(20, int(round(2 * h / (SEG_PER_RADIUS * radius))))))
        out.append(n + n % 2)
    return out


if __name__ == "__main__":
    # child-process entry (systems/domains.py _child_json): keyword arguments of antenna() as JSON on stdin, the result
    # dict as one JSON line on stdout - keeps the long dense solves from holding the GUI's interpreter lock
    import json
    import sys
    kw = json.loads(sys.stdin.read())
    kw["elements"] = [tuple(e) for e in kw["elements"]]
    print(json.dumps(antenna(**kw)), flush=True)
