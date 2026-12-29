"""Composite plates, strips and tubes against exact three-dimensional elasticity (written 2026-12-25).

When the edges of a composite part are simply supported, sines along its surface satisfy the equations and the edge
conditions exactly, and only an ordinary differential equation across the thickness is left. Class Through solves it for
flat plates and for cylinders (polynomials of degree 7, two pieces per ply; the stiffness is the one written out in
bench_laminate_ref.py, nothing comes from the program). Group X shows that it returns the printed digits of five
published exact solutions:

[B1] S. Brischetto, Exact three-dimensional static analysis of single- and multi-layered plates and shells, Composites
     Part B 119 (2017) 230-252, https://iris.polito.it/retrieve/handle/11583/2669879/369680/Static-3D.pdf
     table 3: plate [0/90/0], b = 3a, of N. J. Pagano, J. Compos. Mater. 4 (1970) 20-34;  table 6: tube, hoop / axial / hoop
     fibres, of T. K. Varadan and K. Bhaskar, Compos. Struct. 17 (1991) 141-156. Both print the first authors' values next
     to Brischetto's own.
[B2] S. Brischetto, An exact 3D solution for free vibrations of multilayered cross-ply composite and sandwich plates and
     shells, Int. J. Appl. Mech. 6(6) (2014), https://iris.polito.it/retrieve/handle/11583/2580141/369542/Brischetto-3D-NL.pdf
     table 1: square plates of Messina, a / h = 10;  table 2: cylindrical panels of Huang.
[L]  A. Loredo, Exact 3D solution for static and damped harmonic response of simply supported general laminates,
     arXiv:1307.5285v2 (2014), https://arxiv.org/abs/1307.5285, tables 1 to 3: square plates [-15/15], [0/30/0] and
     [-10/0/40], deflection and frequencies (table 1 also prints the values of G. M. Kulikov and S. V. Plotnikova, 2012).

Groups (arguments: any of X A B C V Y; none = all)
X  the reference against the printed tables, nothing solved by the program.
A  Angle plies in bending: a wide strip [45/0/-30], span / thickness 4, under a sinusoidal pressure. It bends to a cylinder,
   but its plies also push it sideways, and that depends on the sign and the order of the angles. Far from its two sides
   the wave of [L] with no variation across the width is exact; there it is judged (A0 shows that the sides do not reach
   the middle: a strip 1.5 times as wide gives the same).
B  Pagano's plate through the program, a / h = 4 (three meshes) and 10: a quarter of it, sinusoidal pressure on the top.
   Displacement at every node, the six stresses of table 3, the first-failure ratio.
C  Strips in cylindrical bending under a sinusoidal pressure: C1 one unidirectional ply, C2 [0/90/0] with span / thickness
   4, C3 sixteen plies of 0.125 mm on elements 16, 8 and 4 plies wide, C4 what 4-node elements would give.
V  Natural frequencies: V1 Messina's [0/90/0/90] plate, V2 the same material as one ply.
Y  Tubes with simply supported ends: Y1, Y2 Varadan and Bhaskar's tube (R / h = 4 and 10) under a pressure cos(4 theta)
   sin(pi z / L) on the bore; Y3 the natural frequencies of a tube of the same plies.

Limits, set before the first run (2026-12-25 03:00), on the finest mesh of every case and for every solver:
  displacement 0.5 % of the largest one, at every node;
  stresses 2 % of the exact value at the same node, first-failure ratio 2 %: the difference the program accepts between
      two solvers before it calls a static result verified - a result it calls verified must not be further from the truth;
  frequencies 0.5 %, half of the 1 % the program accepts between two solvers;
  and the errors must fall from the coarsest mesh to the finest (or stay below 0.05 %, the noise of printed digits).
"""
import os
import sys
import time

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")        # small matrices: its threads only wait for each other (7 s a solve)
import numpy as np  # noqa: E402
from numpy.polynomial import legendre as leg  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))
import bench_laminate_ref as ref  # noqa: E402
from bench_laminate_ref import own_C, axes_of, bond, own_index, V, solve, mesh_block, STEEL  # noqa: E402
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.structural import model, solvers, ortho, laminate, stress  # noqa: E402

OUT = ref.OUT = os.path.join(ROOT, "tests", "_out", "laminate_exact")
DISP, SIG, FRQ, NOISE = 5e-3, 2e-2, 5e-3, 5e-4
check = ref.check

# [B1] table 2: E1 = 25 E2, G12 = G13 = E2 / 2, G23 = E2 / 5, nu = 0.25 (here E2 = 6.9 GPa)
PAGANO = dict(E1=172.5, E2=6.9, E3=6.9, nu12=0.25, nu13=0.25, nu23=0.25, G12=3.45, G13=3.45, G23=1.38, density=1600.0)
# [B2] section 5.1, the plate of Messina (there in 10^6 psi, here in GPa: only ratios count)
MESSINA = dict(E1=25.1, E2=4.8, E3=0.75, nu12=0.036, nu13=0.25, nu23=0.171, G12=1.36, G13=1.2, G23=0.47, density=1500.0)
STRENGTH = dict(ref.AS4_S)                                   # any strengths will do: the ratio is judged, not the ply


# --------------------------------------------------------------------------------------------- the exact solution
DEG = 7
_X, _W = leg.leggauss(DEG + 2)
_INV = np.linalg.inv(leg.legvander(-np.cos(np.pi * np.arange(DEG + 1) / DEG), DEG))
_DER = np.vstack([leg.legder(np.eye(DEG + 1)), np.zeros((1, DEG + 1))])


def _basis(xi):
    v = leg.legvander(np.atleast_1d(xi), DEG)
    return v @ _INV, v @ _DER @ _INV


class Through:
    """One wave of a simply supported part. Flat: u = U(z) cos px sin qy, v = V(z) sin px cos qy, w = W(z) sin px sin qy.
    Cylinder (r0 = inner radius, q = waves round the circumference): along the axis U cos qt cos pz', hoop V sin qt sin pz',
    radial W cos qt sin pz'. These two need plies at 0 or 90 degrees. Any angles, flat (oblique = True): a plane wave
    u = -U sin f, v = -V sin f, w = W cos f with f = px + qy. layup = [(thickness, angle from x / from the axis)] from the
    bottom / the inside."""

    def __init__(self, ply, layup, p, q=0.0, r0=None, rho=0.0, per=2, oblique=False):
        self.p, self.q, self.r0, self.per, self.side = p, q, r0, per, -1.0 if oblique else 1.0
        self.t = [t for t, _a in layup]
        self.z = np.r_[0.0, np.cumsum(self.t)]
        self.C = [own_C(ply, axes_of([1, 0, 0], [0, 1, 0], a)) for _t, a in layup]
        n = 3 * (per * len(layup) * DEG + 1)
        self.K, self.M = np.zeros((n, n)), np.zeros((n, n))
        for k in range(len(layup)):
            for i in range(per):
                h = self.t[k] / per
                B, N, r = self._ops(_X, self.z[k] + i * h, h)
                d = self._dof(k, i)
                w = _W * h / 2 * r
                self.K[np.ix_(d, d)] += np.tensordot(B, w[:, None, None] * (self.C[k] @ B), axes=((0, 1), (0, 1)))
                self.M[np.ix_(d, d)] += np.tensordot(N, rho * w[:, None, None] * N, axes=((0, 1), (0, 1)))
        # a cross-ply strip (q = 0) does not move sideways: V is not there
        self.free = np.arange(n) if q or oblique else np.setdiff1d(np.arange(n), np.arange(1, n, 3))

    def _dof(self, k, i):
        s = 3 * DEG * (k * self.per + i)
        return np.arange(s, s + 3 * (DEG + 1))

    def _ops(self, xi, z0, h):
        L, dL = _basis(xi)
        dL = dL * 2 / h
        r = np.ones(len(L)) if self.r0 is None else self.r0 + z0 + (np.atleast_1d(xi) + 1) * h / 2
        N = np.zeros((len(L), 3, 3 * (DEG + 1)))
        D = np.zeros_like(N)
        for c in range(3):
            N[:, c, c::3], D[:, c, c::3] = L, dL
        U, V_, W = N[:, 0], N[:, 1], N[:, 2]
        dU, dV, dW = D[:, 0], D[:, 1], D[:, 2]
        p, q, ir = self.p, self.q, 1 / r[:, None]
        if self.r0 is None:
            B = [-p * U, -q * V_, dW, dV + q * W, dU + p * W, self.side * (q * U + p * V_)]
        else:
            B = [-p * U, (q * V_ + W) * ir, dW, dV - V_ * ir - q * W * ir, dU + p * W, p * V_ - q * U * ir]
        return np.stack(B, axis=1), N, r

    def load(self, top=0.0, bottom=0.0):
        """Tractions in the direction of +z (outwards) on the last and on the first surface."""
        f = np.zeros(len(self.K))
        f[-1] = top * (1.0 if self.r0 is None else self.r0 + self.z[-1])
        f[2] = bottom * (1.0 if self.r0 is None else self.r0)
        self.u = np.zeros(len(f))
        self.u[self.free] = np.linalg.solve(self.K[np.ix_(self.free, self.free)], f[self.free])
        return self

    def amp(self, z, k):
        """Amplitudes in ply k at the heights z: displacements (n, 3), stresses (n, 6) in the order 11 22 33 23 13 12."""
        z = np.clip(np.atleast_1d(np.asarray(z, float)), self.z[k], self.z[k + 1])
        h = self.t[k] / self.per
        i = np.minimum(((z - self.z[k]) / h).astype(int), self.per - 1)
        d, s = np.zeros((len(z), 3)), np.zeros((len(z), 6))
        for j in range(self.per):
            a = i == j
            if a.any():
                z0 = self.z[k] + j * h
                B, N, _r = self._ops(2 * (z[a] - z0) / h - 1, z0, h)
                ue = self.u[self._dof(k, j)]
                d[a], s[a] = N @ ue, (B @ ue) @ self.C[k].T
        return d, s

    def omega(self, n=3):
        from scipy.linalg import eigh
        i = np.ix_(self.free, self.free)
        return np.sqrt(eigh(self.K[i], self.M[i], eigvals_only=True, subset_by_index=[0, n - 1]))


class Plate:
    """Field of one wave of pressure (pushing down on the top) on a plate; q = 0: a strip whose sides are held."""

    def __init__(self, ply, layup, p, q, pressure):
        self.t, self.p, self.q, self.layup = Through(ply, layup, p, q).load(top=-pressure), p, q, layup

    def at(self, X, k):
        """Displacement (n, 3) and stress (n, 6), global axes, of the points X in ply k."""
        d, a = self.t.amp(X[:, 2], k)
        sx, cx = np.sin(self.p * X[:, 0]), np.cos(self.p * X[:, 0])
        sy, cy = (np.sin(self.q * X[:, 1]), np.cos(self.q * X[:, 1])) if self.q else (np.ones(len(X)), np.zeros(len(X)))
        return d * np.c_[cx * sy, sx * cy, sx * sy], a * np.c_[sx * sy, sx * sy, sx * sy, sx * cy, cx * sy, cx * cy]

    def axes(self, X):
        return np.broadcast_to(np.eye(3), (len(X), 3, 3))


class Strip(Plate):
    """Field of a pressure sin px (pushing down on the top) on an infinitely wide strip of any plies: u = U cos px, v = V cos
    px, w = W sin px, the same at every y."""

    def __init__(self, ply, layup, p, pressure):
        self.t, self.p, self.layup = Through(ply, layup, p, oblique=True).load(top=-pressure), p, layup

    def at(self, X, k):
        d, a = self.t.amp(X[:, 2], k)
        s, c = np.sin(self.p * X[:, 0]), np.cos(self.p * X[:, 0])
        return d * np.c_[c, c, s], a * np.c_[s, s, s, c, c, s]


class Tube:
    """Field of a pressure cos(n theta) sin(pi z / L) on the bore of a tube whose ends (z = 0, L) keep their circle."""

    def __init__(self, ply, layup, L, n, ri, pressure):
        self.t, self.p, self.n, self.ri, self.layup = Through(ply, layup, np.pi / L, n, ri).load(
            bottom=pressure), np.pi / L, n, ri, layup

    def axes(self, X):
        t = np.arctan2(X[:, 1], X[:, 0])
        o, c, s = np.zeros(len(X)), np.cos(t), np.sin(t)
        return np.stack([np.stack([o, o, o + 1], 1), np.stack([-s, c, o], 1), np.stack([c, s, o], 1)], 1)

    def at(self, X, k):
        """Displacement (n, 3) in global axes, stress (n, 6) in the axes of the tube: along the axis, hoop, radial."""
        t = self.n * np.arctan2(X[:, 1], X[:, 0])
        d, a = self.t.amp(np.hypot(X[:, 0], X[:, 1]) - self.ri, k)
        c, s, cz, sz = np.cos(t), np.sin(t), np.cos(self.p * X[:, 2]), np.sin(self.p * X[:, 2])
        d = d * np.c_[c * cz, s * sz, c * sz]
        return np.einsum("ni,nij->nj", d, self.axes(X)), a * np.c_[c * sz, c * sz, c * sz, s * sz, c * cz, s * cz]


def exact_index(field, grid, strengths):
    """Largest first-failure index of the exact field over the points grid(z0, z1) of every ply."""
    out = 0.0
    for k, (_t, ang) in enumerate(field.layup):
        s = field.at(grid(field.t.z[k], field.t.z[k + 1]), k)[1]
        out = max(out, float(own_index(s @ bond(axes_of([1, 0, 0], [0, 1, 0], ang)).T, strengths).max()))
    return out


# ------------------------------------------------------------------------------------------------ X: printed values
def digits(got, want, unit, tag, what, allow=1.0):
    """Every number within one unit of the last printed digit."""
    e = max(abs(g - w) / u for g, w, u in zip(got, want, unit))
    check(tag, e <= allow, f"{what}: " + " ".join(f"{g:.6g}" for g in got) + f"; largest difference {e:.2f} units of the last "
          "printed digit")


def group_X():
    pag = {4: (1.14, -1.10, .109, -.119, .351, .0334, -.0269, .0281, 2.82),
           10: (.726, -.725, .0418, -.0435, .420, .0152, -.0120, .0123, .919),
           50: (.628, -.628, .0259, -.0259, .439, .0110, -.0084, .0084, .520),
           100: (.624, -.624, .0253, -.0253, .439, .0108, -.0083, .0083, .508)}
    unit = {4: (.01, .01, 1e-3, 1e-3, 1e-3, 1e-4, 1e-4, 1e-4, .01)}
    for S, want in pag.items():
        t = Through(PAGANO, [(1 / 3, 0), (1 / 3, 90), (1 / 3, 0)], np.pi / S, np.pi / (3 * S)).load(top=1.0)
        s = lambda z, k, c: float(t.amp(z, k)[1][0, c])
        got = (s(1, 2, 0) / S ** 2, s(0, 0, 0) / S ** 2, s(2 / 3, 1, 1) / S ** 2, s(1 / 3, 1, 1) / S ** 2, s(.5, 1, 4) / S,
               s(.5, 1, 3) / S, s(1, 2, 5) / S ** 2, s(0, 0, 5) / S ** 2,
               100 * 6900.0 * float(t.amp(.5, 1)[0][0, 2]) / S ** 4)
        digits(got, want, unit.get(S, (1e-3, 1e-3, 1e-4, 1e-4, 1e-3, 1e-4, 1e-4, 1e-4, 1e-3)), "X1",
               f"Pagano's plate, a / h = {S}")
    mes = (((0, 90), (1, 1), (.060274, .52994, .58275)), ((0, 90), (1, 2), (.14539, .62352, .95652)),
           ((0, 90, 0), (1, 1), (.067147, .50349, .63775)), ((0, 90, 0), (2, 1), (.17217, .58366, 1.1780)),
           ((0, 90, 0, 90), (1, 1), (.066210, .54596, .59996)), ((0, 90, 0, 90), (2, 2), (.20841, 1.0623, 1.1557)))
    for lay, (m, n), want in mes:
        t = Through(MESSINA, [(1 / len(lay), a) for a in lay], np.pi * m / 10, np.pi * n / 10, rho=1.0)
        digits(t.omega(3) / np.sqrt(4800.0), want, (1e-6 if want[0] < .1 else 1e-5, 1e-5, 1e-5 if want[2] < 1 else 1e-4),
               "X2", f"Messina's plate {list(lay)}, waves {m}, {n}")
    vb = {4: (4.009, -9.323, 6.545, -.2701, .1270, -.1609, .1081, .1736, -2.349, -.62),
          10: (1.223, -5.224, 4.683, -.0791, .0739, -.0729, .0374, .0826, -3.264, -1.27),
          100: (.4715, -3.507, 3.507, .0018, .0838, -.1038, -.0478, .1223, -3.127, -8.30)}
    for S, want in vb.items():
        h = 10.0 / S
        t = Through(PAGANO, [(h / 3, 90), (h / 3, 0), (h / 3, 90)], np.pi / 40, 4, 10 - h / 2).load(bottom=1.0)
        s = lambda z, k, c: float(t.amp(z * h, k)[1][0, c])
        got = (10 * 172500.0 * float(t.amp(h / 2, 1)[0][0, 2]) / (h * S ** 4), 10 * s(0, 0, 1) / S ** 2, 10 * s(1, 2, 1) / S ** 2,
               10 * s(0, 0, 0) / S ** 2, 10 * s(1, 2, 0) / S ** 2, 10 * s(0, 0, 5) / S ** 2, 10 * s(1, 2, 5) / S ** 2,
               10 * s(1 / 3, 1, 4) / S, 10 * s(.5, 1, 3) / S, s(.5, 1, 2))
        digits(got, want, (1e-4 if S > 50 else 1e-3, 1e-3, 1e-3, 1e-4, 1e-4, 1e-4, 1e-4, 1e-4, 1e-3, .01), "X3",
               f"Varadan and Bhaskar's tube, R / h = {S}")
    for NL, rows in {2: ((1, 1, 1.8971), (1, 2, 4.4492), (2, 1, 4.3485)), 4: ((1, 1, 2.3415), (1, 2, 4.9620)),
                     10: ((1, 1, 2.4930), (2, 1, 5.1853))}.items():
        got = [Through(PAGANO, [(.5 / NL, 90 if i % 2 == 0 else 0) for i in range(NL)], np.pi * n / 5, 2 * np.pi * m,
                       9.75, 1.0).omega(1)[0] * 10 / np.sqrt(6900.0) for m, n, _w in rows]
        digits(got, [w for _m, _n, w in rows], [1e-4] * len(rows), "X4", f"Huang's cylindrical panel, {NL} plies")
    # [L]: half the load on the top, half on the bottom; sin px sin qy is the sum of the plane waves (p, q) and (p, -q)
    lor = {(-15, 15): {2: (4.55480, 4.46950), 4: (1.70585, 7.45479), 10: (.802721, 11.0265), 100: (.622318, 12.6740)},
           (0, 30, 0): {2: (4.76247, 4.13153, 4.65351), 4: (1.72351, 7.13721, 7.83090), 10: (.656135, 11.8979, 12.6786),
                        100: (.425176, 14.9442, 15.7575)},
           (-10, 0, 40): {2: (4.64839, 4.18178, 4.70179), 4: (1.79519, 6.87796, 7.66547), 10: (.907571, 9.89646, 10.8833),
                          100: (.732640, 11.1703, 12.2682)}}
    for lay, rows in lor.items():
        for S, want in rows.items():
            ps, stack = np.pi / S, [(1 / len(lay), a) for a in lay]
            mid = len(lay) // 2
            waves = [Through(PAGANO, stack, ps, q, rho=1.0, oblique=True) for q in (ps, -ps)]
            om = sorted(t.omega(1)[0] * S * S / np.sqrt(6900.0) for t in waves)
            w = sum(float(t.load(top=0.5, bottom=0.5).amp(0.5, mid)[0][0, 2]) for t in waves) / 2
            got = [100 * 6900.0 * w / S ** 4] + om[:len(want) - 1]
            # (a / h = 100: 6 digits of so thin a plate are at the end of double precision in either solution)
            digits(got, want, [10.0 ** (int(np.floor(np.log10(x))) - 5) for x in want], "X5",
                   f"Loredo's plate {list(lay)}, a / h = {S}", 5.0 if S == 100 else 1.0)


# ------------------------------------------------------------------------------------------- the program against it
def errors(m, r, o, field, places, zone=None, moves=None, align=None):
    """(displacement error at the worst node, {place: stress error}, stress error of the worst node of all). zone, moves: the
    nodes whose stress and displacement are judged, when the exact field holds in a part of the model only;
    align(nodes, disp, zone): takes a rigid motion off that the exact field leaves open."""
    moves = zone if moves is None else moves
    disp = r.disp if align is None else align(m.nodes, r.disp, zone)
    if laminate.has_layup(o):
        parts = [(ids, s) for ids, s, _v in laminate.ply_stresses(m, r.disp, o)]
    else:
        parts = [(np.arange(len(m.nodes)), stress.nodal_stress(m.nodes, m.tets, r.disp, 1.0, 0.3, ortho.C_tensor(o))[0])]
    eu = big_u = es = big_s = 0.0
    out = {}
    for k, (ids, s) in enumerate(parts):
        a = ids if moves is None else ids[moves[ids]]
        u = field.at(m.nodes[a], k)[0]
        eu, big_u = max(eu, np.abs(disp[a] - u).max()), max(big_u, np.abs(u).max())
        if zone is not None:
            ids, s = ids[zone[ids]], s[zone[ids]]
        X = m.nodes[ids]
        s6 = field.at(X, k)[1]
        A = field.axes(X)
        g6 = np.einsum("nia,nab,njb->nij", A, s, A)[:, [i for i, _j in V], [j for _i, j in V]]
        es, big_s = max(es, np.abs(g6 - s6).max()), max(big_s, np.abs(s6).max())
        for name, (pt, ply, c) in places.items():
            if ply == k:
                i = int(np.argmin(((X - np.asarray(pt)) ** 2).sum(1)))          # judged where a node really is
                out[name] = abs(g6[i, c] / s6[i, c] - 1)
    return eu / big_u, out, es / big_s


def run_case(tag, what, sizes, build, field, places, index, where=None, moves=None, align=None):
    """One static case on several meshes: build(size) -> (study, mesh); where(nodes), moves(nodes) -> the nodes to judge (all)
    and align as in errors()."""
    trend = {}
    for j, size in enumerate(sizes):
        st, m = build(size)
        t0 = time.time()
        res, status, _rows = solve(st, m, f"{tag}_{size:g}")
        good, txt = len(res) >= 2 and status == "verified", []
        zone = np.ones(len(m.nodes), bool) if where is None else where(m.nodes)
        for r in res:
            eu, es, anywhere = errors(m, r, st.ortho, field, places, zone, None if moves is None else moves(m.nodes), align)
            worst = max(es, key=es.get)
            er = abs(1 / float(np.max(r.fidx[zone])) * index - 1)
            trend.setdefault(r.solver, []).append((eu, es[worst], er))
            good &= j < len(sizes) - 1 or (eu < DISP and es[worst] < SIG and er < SIG)
            txt.append(f"{r.solver} displacement {eu * 100:.3f} %, stresses {es[worst] * 100:.2f} % ({worst}; at any node "
                       f"{anywhere * 100:.2f} % of the largest stress), first-failure ratio {er * 100:.2f} %")
        check(tag, good, f"{what}, elements {size:g} mm ({len(m.tets)}): " + "; ".join(txt)
              + f"; verdict {status}; {time.time() - t0:.0f} s")
    check(tag, all(b <= max(a, NOISE) for e in trend.values() for a, b in zip(e[0], e[-1])),
          f"errors from the coarsest to the finest mesh (exact ratio {1 / index:.4g}): " + "; ".join(
              f"{s} " + ", ".join(f"{a * 100:.2f} -> {b * 100:.2f} %" for a, b in zip(e[0], e[-1])) for s, e in trend.items()))


def wave_pressure(st, m, faces, p):
    """A pressure given at the nodes (MPa, pushing into the faces)."""
    st.loads = [model.Load("pressure_field", faces, 1.0)]
    st.pfield = [float(x) for x in p]


def plate_builder(tag, o, layup, a, b, H, pressure, width=None, **kw):
    """Quarter of a plate a x b (or, b = None, half of a strip of the given width) with its symmetry planes."""
    if layup:
        o = dict(o, layup=[list(x) for x in layup])
    size_xy = [a / 2, width or b / 2, H]

    def build(size, mode="mesh2"):
        m, f = mesh_block(f"{tag}_{size:g}{'' if mode == 'mesh2' else '_4'}", np.eye(3), np.array(size_xy), size, mode, o)
        fx = [model.Fixture("fix_z", f[0][0]), model.Fixture("fix_x", f[0][1])]
        fx += ([model.Fixture("fix_y", f[1][0] + f[1][1])] if b is None else
               [model.Fixture("fix_y", f[0][0] + f[1][1]), model.Fixture("fix_x", f[1][0]), model.Fixture("fix_z", f[1][0])])
        st = model.StructStudy(name=tag, material=STEEL, ortho=o, fixtures=fx, quadratic=mode == "mesh2", **kw)
        if st.type == "static":
            wave_pressure(st, m, f[2][1], pressure * np.sin(np.pi * m.nodes[:, 0] / a) * (
                1.0 if b is None else np.sin(np.pi * m.nodes[:, 1] / b)))
        return st, m
    return build


def flat_grid(x1, y1, n=(61, 41, 9)):
    def grid(z0, z1):
        g = np.meshgrid(np.linspace(0, x1, n[0]), np.linspace(0, y1, n[1]), np.linspace(z0, z1, n[2]), indexing="ij")
        return np.stack([q.ravel() for q in g], 1)
    return grid


FLAT = dict(PAGANO, **STRENGTH, dir1=[1, 0, 0], dir2=[0, 1, 0])


def group_A():
    lay, S, p = [(0.8, 45.0), (0.8, 0.0), (0.8, -30.0)], 4, 8.0
    H, a = 2.4, 9.6
    F = Strip(PAGANO, lay, np.pi / a, p)
    o = dict(FLAT, layup=[list(x) for x in lay])

    def builder(b):
        def build(size):
            m, f = mesh_block(f"A{b:g}_{size:g}", np.eye(3), np.array([a / 2, b, H]), size, "mesh2", o)
            # mid-span (x = a / 2) moves down only; the sides are held against y, which disturbs less than free sides
            st = model.StructStudy(name="A", material=STEEL, ortho=o, fixtures=[
                model.Fixture("fix_z", f[0][0]), model.Fixture("fix_x", f[0][1]),
                model.Fixture("fix_y", f[0][1] + f[1][0] + f[1][1])])
            wave_pressure(st, m, f[2][1], p * np.sin(np.pi * m.nodes[:, 0] / a))
            return st, m
        return build
    b = 60.0
    y, z = b / 2, F.t.z
    places = {}
    for k, ang in enumerate((45, 0, -30)):
        for face, zz in (("bottom", z[k]), ("top", z[k + 1])):
            if k != 1:
                places[f"along the span, {ang} ply, {face}"] = ((a / 2, y, zz), k, 0)
                places[f"shear in the plane, {ang} ply, {face}"] = ((a / 2, y, zz), k, 5)
    places["shear through the thickness, middle"] = ((0, y, H / 2), 1, 4)
    places = {n: q for n, q in places.items() if abs(F.at(np.array([q[0]]), q[1])[1][0, q[2]]) > 1.0}

    def middle(width):
        return lambda X: np.abs(X[:, 1] - width / 2) < 2.0
    grid = flat_grid(a / 2, 0, (201, 1, 9))
    run_case("A1", "[45/0/-30], span / thickness 4, middle of a wide strip", (1.2, 0.8, 0.6), builder(b), F, places,
             exact_index(F, grid, STRENGTH), middle(b))
    # how much of the sides is left in the middle: the same elements, a wider strip
    got = {}
    for width in (b, 1.5 * b):
        st, m = builder(width)(1.2)
        r = solvers.run("scikit-fem", st, m, os.path.join(OUT, f"A0_{width:g}"))
        on = middle(width)(m.nodes)
        # the projection on the exact field: the mesh error is nearly the same in both, the influence of the sides is not
        u = np.vstack([F.at(m.nodes[on], k)[0][None] for k in range(3)])
        k = np.clip(np.searchsorted(z, m.nodes[on, 2] - 1e-9) - 1, 0, 2)
        u = u[k, np.arange(len(k))]
        got[width] = [float((r.disp[on][:, c] * u[:, c]).sum() / (u[:, c] ** 2).sum()) for c in range(3)]
    d = max(abs(p_ - q_) for p_, q_ in zip(*got.values()))
    check("A0", d < 1e-3, f"a strip {1.5 * b:g} instead of {b:g} mm wide changes u, v, w in the middle by at most {d * 100:.3f} % "
          "(limit 0.1 %: small beside the 0.5 % asked of the displacement)")


def group_B():
    lay = [(1.0, 0.0), (1.0, 90.0), (1.0, 0.0)]
    for S, sizes, p in ((4, (1.5, 1.0, 0.7), 8.0), (10, (1.5, 1.0), 2.0)):
        a, b = 3.0 * S, 9.0 * S
        F = Plate(PAGANO, lay, np.pi / a, np.pi / b, p)
        places = {"along x, top": ((a / 2, b / 2, 3), 2, 0), "along x, bottom": ((a / 2, b / 2, 0), 0, 0),
                  "along y, middle ply top": ((a / 2, b / 2, 2), 1, 1), "along y, middle ply bottom": ((a / 2, b / 2, 1), 1, 1),
                  "shear xz": ((0, b / 2, 1.5), 1, 4), "shear yz": ((a / 2, 0, 1.5), 1, 3), "shear xy": ((0, 0, 3), 2, 5)}
        run_case(f"B{S}", f"Pagano's plate [0/90/0], a / h = {S}", sizes, plate_builder(f"B{S}", FLAT, lay, a, b, 3.0, p),
                 F, places, exact_index(F, flat_grid(a / 2, b / 2), STRENGTH))


def group_C():
    def strip(tag, what, lay, S, sizes, p, width, layered=True):
        H = sum(t for t, _a in lay)
        a = S * H
        F = Plate(PAGANO, lay, np.pi / a, 0.0, p)
        k90 = next((k for k, (_t, g) in enumerate(lay) if g == 90), None)
        n, mid = len(lay), len(lay) // 2
        zk = F.t.z
        places = {"along the span, top": ((a / 2, 0, H), n - 1, 0), "along the span, bottom": ((a / 2, 0, 0), 0, 0),
                  "shear xz": ((0, 0, H / 2), mid, 4)}
        if k90 is not None:
            places["across the fibres of a 90 ply"] = ((a / 2, 0, zk[k90]), k90, 0)
        build = plate_builder(tag, FLAT, lay if layered else None, a, None, H, p, width)
        run_case(tag, what, sizes, build, F, places, exact_index(F, flat_grid(a / 2, 0, (201, 1, 9)), STRENGTH))
        return build, F
    b1, F1 = strip("C1", "one unidirectional ply, span / thickness 10", [(2.0, 0.0)], 10, (1.0, 0.6, 0.4), 3.0, 1.0, False)
    strip("C2", "[0/90/0], span / thickness 4", [(1.0, 0.0), (1.0, 90.0), (1.0, 0.0)], 4, (1.0, 0.7, 0.5), 8.0, 1.0)
    thin = [(0.125, x) for x in (0.0, 90.0) * 4 + (90.0, 0.0) * 4]
    b3, F3 = strip("C3", "[0/90]4s, 16 plies of 0.125 mm, span / thickness 10", thin, 10, (2.0, 1.0, 0.5), 3.0, 4.0)
    # C4: what the program refuses: 4-node elements (one constant strain per element) in bending
    for what, build, F, size in (("one ply", b1, F1, 0.4), ("[0/90]4s", b3, F3, 0.5)):
        st, m = build(size, "mesh")
        r = solvers.run("scikit-fem", st, m, os.path.join(OUT, f"C4_{size:g}"))
        mid = np.array([[np.pi / (2 * F.p), 0.0, F.t.z[-1] / 2]])
        w = np.abs(r.disp[:, 2]).max() / abs(F.at(mid, len(F.layup) // 2)[0][0, 2])
        check("C4", not solvers.available_for(st), f"4-node elements, {what}, {size:g} mm ({len(m.tets)}): the deflection would "
              f"be {(w - 1) * 100:+.1f} % off; the program {'refuses them' if not solvers.available_for(st) else 'ACCEPTS them'}")


def frequencies(tag, what, sizes, build, exact):
    trend = {}
    for j, size in enumerate(sizes):
        st, m = build(size)
        t0 = time.time()
        res, status, _rows = solve(st, m, f"{tag}_{size:g}")
        for r in res:
            trend.setdefault(r.solver, []).append(max(abs(f / e - 1) for f, e in zip(r.freqs, exact)))
        good = len(res) >= 2 and status == "verified" and (j < len(sizes) - 1 or all(e[-1] < FRQ for e in trend.values()))
        check(tag, good, f"{what}, elements {size:g} mm ({len(m.tets)}): exact " + ", ".join(f"{e:.1f}" for e in exact) + " Hz; "
              + "; ".join(f"{r.solver} " + ", ".join(f"{f:.1f}" for f in r.freqs[:len(exact)]) for r in res)
              + f"; verdict {status}; {time.time() - t0:.0f} s")
    check(tag, all(e[-1] <= max(e[0], NOISE) for e in trend.values()), "errors from the coarsest to the finest mesh: "
          + "; ".join(f"{s} {e[0] * 100:.3f} -> {e[-1] * 100:.3f} %" for s, e in trend.items()))


def group_V():
    rho = MESSINA["density"] * 1e-12
    o = dict(MESSINA, dir1=[1, 0, 0], dir2=[0, 1, 0])
    for tag, what, lay in (("V1", "Messina's plate [0/90/0/90], a / h = 10", [(0.25, x) for x in (0.0, 90.0, 0.0, 90.0)]),
                           ("V2", "the same material as one ply", [(1.0, 0.0)])):
        # the quarter model has the waves that are odd in both directions
        ex = sorted(w for m in (1, 3) for n in (1, 3) for w in Through(MESSINA, lay, np.pi * m / 10, np.pi * n / 10,
                                                                      rho=rho).omega(2))[:3]
        frequencies(tag, what, (0.8, 0.5, 0.35), plate_builder(tag, o, lay if len(lay) > 1 else None, 10.0, 10.0, 1.0, 0.0,
                                                              type="frequency", n_modes=4), [w / (2 * np.pi) for w in ex])


# --------------------------------------------------------------------------------------------------- Y: tubes
def tube_builder(tag, ply, layup, ri, half, pressure=None, n=4, **kw):
    """Quarter of half a tube: z = 0 keeps its circle (fix_x, fix_y), the other cut faces are symmetry planes."""
    H = sum(t for t, _a in layup)
    o = dict(ply, dir1=[0, 0, 1], dir2=[1, 0, 0], layup=[list(x) for x in layup], layup_kind="cylinder",
             axis_point=[0, 0, 0], axis_dir=[0, 0, 1])
    step = os.path.join(OUT, tag, "tube.step")

    def build(size):
        import gmsh
        if not os.path.exists(step):
            os.makedirs(os.path.dirname(step), exist_ok=True)
            gmsh.initialize()
            gmsh.option.setNumber("General.Terminal", 0)
            occ = gmsh.model.occ
            occ.cut([(3, occ.addCylinder(0, 0, 0, 0, 0, half, ri + H, angle=np.pi / 2))],
                    [(3, occ.addCylinder(0, 0, 0, 0, 0, half, ri, angle=np.pi / 2))])
            occ.synchronize()
            gmsh.write(step)
            gmsh.finalize()
        geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
        tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, tag, "geometry"))
        m = mesher.run_mesher(laminate.geometry_with_layup(geo, o, tess.nodes), "mesh2", size, 0.4,
                              os.path.join(OUT, f"{tag}_{size:g}", "mesh"))
        where = {}
        for q in m.faces:
            X = m.nodes[m.face_nodes([q])]
            r = np.hypot(X[:, 0], X[:, 1])
            for name, d in (("x0", X[:, 0]), ("y0", X[:, 1]), ("end", X[:, 2]), ("mid", X[:, 2] - half), ("bore", r - ri),
                            ("outside", r - ri - H)):
                if np.abs(d).max() < 1e-4:
                    where.setdefault(name, []).append(int(q))
        if len(where) != 6:
            raise RuntimeError(f"{tag}: tube faces not found: {where}")
        st = model.StructStudy(name=tag, material=STEEL, ortho=o, fixtures=[
            model.Fixture("fix_x", where["x0"] + where["end"]), model.Fixture("fix_y", where["y0"] + where["end"]),
            model.Fixture("fix_z", where["mid"])], **kw)
        if pressure:
            wave_pressure(st, m, where["bore"], pressure * np.cos(n * np.arctan2(m.nodes[:, 1], m.nodes[:, 0]))
                          * np.sin(np.pi * m.nodes[:, 2] / (2 * half)))
        return st, m
    return build


def group_Y():
    for tag, S, sizes, p in (("Y1", 4, (1.6, 1.1, 0.8), 4.0), ("Y2", 10, (0.9, 0.6), 1.0)):
        h, L = 10.0 / S, 40.0
        ri, lay = 10 - h / 2, [(h / 3, 90.0), (h / 3, 0.0), (h / 3, 90.0)]
        F = Tube(PAGANO, lay, L, 4, ri, p)
        at = lambda r, deg, z: (r * np.cos(np.radians(deg)), r * np.sin(np.radians(deg)), z)
        places = {"hoop, bore": (at(ri, 0, L / 2), 0, 1), "hoop, outside": (at(ri + h, 0, L / 2), 2, 1),
                  "along the axis, bore": (at(ri, 0, L / 2), 0, 0), "shear axis-hoop, bore": (at(ri, 22.5, 0), 0, 5),
                  "shear hoop-radial": (at(10.0, 22.5, L / 2), 1, 3)}

        def grid(z0, z1, ri=ri, L=L):
            r, t, z = (q.ravel() for q in np.meshgrid(ri + np.linspace(z0, z1, 9), np.radians(np.linspace(0, 45, 46)),
                                                      np.linspace(0, L / 2, 41), indexing="ij"))
            return np.stack([r * np.cos(t), r * np.sin(t), z], 1)
        run_case(tag, f"Varadan and Bhaskar's tube, R / h = {S}", sizes, tube_builder(
            tag, dict(PAGANO, **STRENGTH), lay, ri, L / 2, p), F, places, exact_index(F, grid, STRENGTH))
    lay = [(1 / 3, 90.0), (1 / 3, 0.0), (1 / 3, 90.0)]
    rho = PAGANO["density"] * 1e-12
    ex = sorted(w for m in (1, 3) for n in (0, 2, 4, 6) for w in Through(PAGANO, lay, np.pi * m / 20, n, 9.5, rho).omega(2))[:3]
    frequencies("Y3", "natural frequencies of the tube, R / h = 10, length 2 R", (1.0, 0.7, 0.5), tube_builder(
        "Y3", PAGANO, lay, 9.5, 10.0, type="frequency", n_modes=4), [w / (2 * np.pi) for w in ex])


GROUPS = {"X": group_X, "A": group_A, "B": group_B, "C": group_C, "V": group_V, "Y": group_Y}

if __name__ == "__main__":
    ref.GROUPS = GROUPS
    sys.exit(ref.main(sys.argv[1:]))
