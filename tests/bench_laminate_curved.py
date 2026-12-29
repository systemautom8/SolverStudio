"""Plies on tubes, spheres and domes at any angle, against solutions that share nothing with the program (2026-12-25).

The older tests of curved layups compare the program's solvers with each other as soon as a fibre has a direction of its
own (bench_laminate_tube.py LT3, bench_laminate_sphere.py LS2), or with thin-shell theory (bench_laminate_dome.py). They
share the mesh and the function that turns the fibres, so a wrong direction would be in all of them. Here:

[R]  M. J. Rousseau, M. W. Hyer, S. S. Tompkins, Stresses and Deformations in Angle-Ply Composite Tubes, NASA-Virginia
     Tech Interim Report 62 (CCMS-87-04), 1987, eqs. 31-33, 40, 41, 54-60: the exact solution of a long tube of wound
     plies, w = A1 r^k + A2 r^-k + (C12 - C13) / (C33 - C22) e r + (C26 - 2 C36) / (4 C33 - C22) g r^2, k = sqrt(C22 /
     C33), axial strain e and twist g from the axial force and the torque.
     https://ntrs.nasa.gov/api/citations/19870016715/downloads/19870016715.pdf
[Y]  S. C. Roy, Radial Deformations of Nonhomogeneous Spherically Anisotropic Elastic Media, J. Indian Inst. Sci. (1976)
     p. 303 ff., eqs. 3-6: hollow sphere whose stiffness depends on the radial direction only, r^2 u'' + 2 r u' - 2 (C22 +
     C23 - C12) / C11 u = 0. https://journal.iisc.ac.in/index.php/iisc/article/download/3801/3838
Class Revolution: any part of revolution made of plies, solved for one wave round the circumference with polynomials of
     degree 7 along the meridian and through every ply. It has its own mesh, its own fibre directions and the stiffness
     written out in bench_laminate_ref.py; the program is a finite-element code in x, y, z. Group R shows that it meets
     [R], [Y] and the tube of Varadan and Bhaskar (bench_laminate_exact.py), and what its own refinement still changes.

Groups (arguments: any of R T L S E K F; none = all)
R  the references against each other, nothing solved by the program.
T  A pressure tube with closed ends, plies [55/-55] from the axis, tilted in space and moved away from the origin: [R] in
   the middle of its length (one end is clamped, the other pulled by the pressure on the end cap).
L  An octant of a hollow sphere whose plies have no direction in their plane, under internal pressure: [Y].
S  A spherical zone [35/-55/90] on a tilted pole axis, clamped at one edge, under internal pressure: class Revolution.
E  An ellipsoidal 2:1 dome [0/45/-45] and  K  a torispherical dome [30/-60/90] on a tilted, moved axis, base clamped, polar
   opening free, internal pressure: class Revolution.
F  The first natural frequencies of the dome of E: class Revolution, waves 0 to 7 round the circumference.

Limits, set before the first run (2026-12-25 04:30), for every solver on the finest mesh:
  displacement 0.5 % of the largest one, at every node (T: every node of the middle, where [R] holds);
  stresses 2 % of the exact value at the same node, first-failure ratio 2 %, both away from the clamped and the free edge
      (nearer than two wall thicknesses to a clamped edge the elastic stress has no limit value): the difference the
      program accepts between two solvers before it calls a static result verified;
  frequencies 0.5 %, half of what the program accepts between two solvers;
  T: the axial strain 2 %, a strain as the stresses are;
  and the errors must fall from the coarsest mesh to the finest (or stay below 0.05 %).
"""
import os
import sys

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
import numpy as np  # noqa: E402
from numpy.polynomial import legendre as leg  # noqa: E402
from scipy.sparse import coo_matrix  # noqa: E402
from scipy.sparse.linalg import eigsh, splu  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))
import bench_laminate_exact as ex  # noqa: E402
import bench_laminate_ref as ref  # noqa: E402
from bench_laminate_exact import DEG, SIG, _basis, exact_index, frequencies, run_case  # noqa: E402
from bench_laminate_ref import AS4, AS4_S, STEEL, V, axes_of, own_C  # noqa: E402
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.structural import laminate, model  # noqa: E402

OUT = ref.OUT = ex.OUT = os.path.join(ROOT, "tests", "_out", "laminate_curved")
check = ref.check
_G, _W = leg.leggauss(DEG + 2)
_REF = -np.cos(np.pi * np.arange(DEG + 1) / DEG)
P = 10.0                                                       # MPa


# ------------------------------------------------------------------------------------------------ [R] wound tube
class Winding:
    """The interior of a long tube under the inner pressure p and the axial force F, without torque."""

    def __init__(self, ply, layup, ri, p, F):
        self.r, n = ri + np.r_[0.0, np.cumsum([t for t, _a in layup])], len(layup)
        self.C = [own_C(ply, axes_of([1, 0, 0], [0, 1, 0], a)) for _t, a in layup]        # 1 axial, 2 hoop, 3 radial
        M, b = np.zeros((2 * n + 2, 2 * n + 2)), np.zeros(2 * n + 2)
        M[0], b[0], M[1] = self.stress(0, self.r[0], 2), -p, self.stress(n - 1, self.r[-1], 2)
        for i in range(n - 1):
            q = self.r[i + 1]
            M[2 + 2 * i] = self.stress(i, q, 2) - self.stress(i + 1, q, 2)
            M[3 + 2 * i] = self.w(i, q) - self.w(i + 1, q)
        for i in range(n):
            h = (self.r[i + 1] - self.r[i]) / 2
            for x, v in zip(_G, _W):
                q = self.r[i] + (x + 1) * h
                M[-2] += v * h * 2 * np.pi * q * self.stress(i, q, 0)
                M[-1] += v * h * 2 * np.pi * q * q * self.stress(i, q, 5)
        b[-2] = F
        self.X = np.linalg.solve(M, b)
        self.eps, self.twist = self.X[-2:]

    def w(self, i, r, d=False):
        """Radial displacement in ply i (or its slope) as a row of the unknowns A1, A2 of every ply, e, g."""
        C, v = self.C[i], np.zeros(2 * len(self.C) + 2)
        k = np.sqrt(C[1, 1] / C[2, 2])
        a, b = (C[0, 1] - C[0, 2]) / (C[2, 2] - C[1, 1]), (C[1, 5] - 2 * C[2, 5]) / (4 * C[2, 2] - C[1, 1])
        v[2 * i:2 * i + 2] = (k * r ** (k - 1), -k * r ** (-k - 1)) if d else (r ** k, r ** -k)
        v[-2:] = (a, 2 * b * r) if d else (a * r, b * r * r)
        return v

    def stress(self, i, r, c):
        """Stress c (0 axial, 1 hoop, 2 radial, 5 shear axis-hoop) in ply i as such a row."""
        C = self.C[i]
        v = C[c, 1] * self.w(i, r) / r + C[c, 2] * self.w(i, r, True)
        v[-2] += C[c, 0]
        v[-1] += C[c, 5] * r
        return v


class Placed:
    """A field given in the part's own axes (rows of R, origin c)."""
    R, c = np.eye(3), np.zeros(3)

    def place(self, R, c):
        self.R, self.c = np.asarray(R, float), np.asarray(c, float)
        return self

    def local(self, X):
        return (np.atleast_2d(X) - self.c) @ self.R.T


class TubeField(Placed):
    """Winding as a field: stresses along the axis, hoop, radial; axial displacement and turn count from mid-length."""

    def __init__(self, wind, layup, half):
        self.w, self.layup, self.half = wind, layup, half
        self.t = type("t", (), {"z": wind.r - wind.r[0]})

    def axes(self, X):
        x = self.local(X)
        t = np.arctan2(x[:, 1], x[:, 0])
        o = np.zeros(len(x))
        return np.stack([np.stack([o, o, o + 1], 1), np.stack([-np.sin(t), np.cos(t), o], 1),
                         np.stack([np.cos(t), np.sin(t), o], 1)], 1) @ self.R

    def at(self, X, k):
        x = self.local(X)
        r = np.clip(np.hypot(x[:, 0], x[:, 1]), self.w.r[k], self.w.r[k + 1])
        q, back = np.unique(r.round(9), return_inverse=True)
        v = np.array([[self.w.w(k, a) @ self.w.X] + [self.w.stress(k, a, c) @ self.w.X for c in (0, 1, 2, 5)] for a in q])[back]
        d = np.c_[self.w.eps * (x[:, 2] - self.half), self.w.twist * r * (x[:, 2] - self.half), v[:, 0]]
        o = np.zeros(len(r))
        return np.einsum("ni,nij->nj", d, self.axes(X)), np.c_[v[:, 1], v[:, 2], v[:, 3], o, o, v[:, 4]]

    def align(self, X, disp, zone):
        """The clamped end holds the tube somewhere: take off the shift along the axis and the turn about it."""
        A, x = self.axes(X), self.local(X)
        r = np.hypot(x[:, 0], x[:, 1])
        g = np.einsum("nij,nj->ni", A, disp - np.einsum("ni,nij->nj", np.c_[self.w.eps * (x[:, 2] - self.half), self.w.twist
                                                                          * r * (x[:, 2] - self.half), 0 * r], A))
        shift, turn = g[zone, 0].mean(), (g[zone, 1] * r[zone]).sum() / (r[zone] ** 2).sum()
        return disp - np.einsum("ni,nij->nj", np.c_[np.full(len(r), shift), turn * r, 0 * r], A)


# -------------------------------------------------------------------------------------------- parts of revolution
class Meridian:
    """Inner meridian f(s) -> points (rho, z), unit outward normals; breaks: where the reference's elements end."""

    def __init__(self, f, breaks):
        self.f, self.breaks = f, np.asarray(breaks, float)

    def finer(self):
        b = self.breaks
        return Meridian(self.f, np.sort(np.r_[b, (b[1:] + b[:-1]) / 2]))

    def find(self, q):
        """(s, distance) of the points q (rho, z) along the normal: Newton on the foot of the perpendicular."""
        from scipy.spatial import cKDTree
        s = np.linspace(self.breaks[0], self.breaks[-1], 4001)
        s = s[cKDTree(self.f(s)[0]).query(q)[1]]
        slope = lambda v: np.imag(self.f(v + 1e-30j)[0]) / 1e-30
        g = lambda v: np.einsum("ni,ni->n", q - self.f(v)[0], slope(v))
        for _ in range(6):
            e = 1e-6
            s = np.clip(s - g(s) * 2 * e / (g(s + e) - g(s - e)), self.breaks[0], self.breaks[-1])
        X, N = self.f(s)
        return s, np.einsum("ni,ni->n", q - X, N)


def graded(a, b, first=None, last=None, middle=4):
    """Element ends from a to b: `middle` equal ones, and towards an edge elements that shrink to `first` / `last` (the
    stress at the corners of a clamped or of a layered free edge has no limit value; the solution next to it needs them)."""
    def run(h, room):
        x = [0.0]
        while h and x[-1] + h < room:
            x.append(x[-1] + h)
            h *= 2.0
        return np.array(x)
    p, q = run(first, (b - a) / 3), run(last, (b - a) / 3)
    return np.r_[a + p[:-1], np.linspace(a + p[-1], b - q[-1], middle + 1), (b - q[:-1])[::-1]]


def sphere(ri, s1, s2, small=0.02):
    return Meridian(lambda s: (ri * np.c_[np.sin(s), np.cos(s)], np.c_[np.sin(s), np.cos(s)]), graded(s1, s2, small, small))


def ellipse(a, b, rho, small=0.01):
    def f(s):
        g = np.c_[b * np.sin(s), a * np.cos(s)]
        return np.c_[a * np.sin(s), b * np.cos(s)], g / np.sqrt((g ** 2).sum(1))[:, None]
    return Meridian(f, graded(np.arcsin(rho / a), np.pi / 2, small, small))


def torisphere(a, R, r, rho, small=0.01):
    zc = -np.sqrt((R - r) ** 2 - (a - r) ** 2)
    beta = np.arctan2(a - r, -zc)

    def f(s):
        c = (s.real <= beta)[:, None]
        n = np.c_[np.sin(s), np.cos(s)]
        return np.where(c, R * n + [0.0, zc], r * n + [a - r, 0.0]), n
    # (small elements where the curvature jumps too, from the crown to the knuckle)
    return Meridian(f, np.r_[graded(np.arcsin(rho / R), beta, small, small / 2), graded(beta, np.pi / 2, small, 2 * small)[1:]])


def turns(N, back=False):
    """(n, 6, 6) at outward normals N (rho, z): stress components along (rho, theta, z) -> along (meridian, hoop, normal); back:
    the other way, which is also what turns a stiffness, C' = M C M^T (bench_laminate_ref.bond for many points)."""
    o = np.zeros(len(N))
    a = np.array([[-N[:, 1], o, N[:, 0]], [o, o + 1, o], [N[:, 0], o, N[:, 1]]])
    a = a.transpose(1, 0, 2) if back else a
    return np.array([[a[p, r] * a[q, s] + (a[p, s] * a[q, r] if r != s else 0.0) for r, s in V] for p, q in V]).transpose(2, 0, 1)


class Revolution(Placed):
    """Displacement (u_rho, u_theta, u_z) e^(i m theta) of a part of revolution; plies laid on the inner surface, angles from
    the meridian (which runs from the base to the pole) towards the hoop direction z x rho."""

    def __init__(self, ply, layup, line, m=0, rho=0.0):
        self.ply, self.layup, self.line, self.m = ply, layup, line, m
        self.h = [t for t, _a in layup]
        self.z = np.r_[0.0, np.cumsum(self.h)]
        self.t = type("t", (), {"z": self.z})
        self.kind = complex if m else float
        nb, nk = len(line.breaks) - 1, len(layup)
        self.ns, self.nn = nb * DEG + 1, nk * DEG + 1
        n = 3 * self.ns * self.nn
        ii, jj, kv, mv = [], [], [], []
        a, b = (q.ravel() for q in np.meshgrid(np.arange(len(_G)), np.arange(len(_G)), indexing="ij"))
        for j in range(nb):
            for k in range(nk):
                phi, B, C, det, r = self._ops(j, k, _G[a], _G[b])
                w = _W[a] * _W[b] * det * r
                K = np.einsum("gia,gib->ab", B.conj(), np.einsum("gij,gja,g->gia", C, B, w, optimize=True), optimize=True)
                d = self._dof(j, k)
                ii.append(np.repeat(d, len(d)))
                jj.append(np.tile(d, len(d)))
                kv.append(K.ravel())
                mv.append(np.kron(np.einsum("ga,g,gb->ab", phi, rho * w, phi), np.eye(3)).ravel())
        ij = (np.concatenate(ii), np.concatenate(jj))
        self.K = coo_matrix((np.concatenate(kv), ij), (n, n)).tocsc()
        self.M = coo_matrix((np.concatenate(mv), ij), (n, n)).tocsc()
        self.f, self.held = np.zeros(n, self.kind), np.zeros(n, bool)

    def _dof(self, j, k):
        q = np.arange(DEG + 1)
        nd = ((j * DEG + q)[:, None] * self.nn + (k * DEG + q)[None]).ravel()
        return (3 * nd[:, None] + np.arange(3)).ravel()

    def _ops(self, j, k, xi, eta):
        """At points of the reference element (j, k): shape functions, strain matrix (rho theta z, order 11 22 33 23 13 12),
        stiffness, |J|, rho."""
        s0, s1 = self.line.breaks[j:j + 2]
        (La, dLa), (Lb, dLb) = _basis(xi), _basis(eta)
        X, N = self.line.f(s0 + (_REF + 1) * (s1 - s0) / 2)
        X = X[:, None] + (self.z[k] + (_REF + 1) * self.h[k] / 2)[None, :, None] * N[:, None]
        x, xs, xn = (np.einsum("ga,gb,abc->gc", u, v, X) for u, v in ((La, Lb), (dLa, Lb), (La, dLb)))
        det = xs[:, 0] * xn[:, 1] - xs[:, 1] * xn[:, 0]
        phi, ps, pn = (np.einsum("ga,gb->gab", u, v).reshape(len(xi), -1) for u, v in ((La, Lb), (dLa, Lb), (La, dLb)))
        dr = (ps * xn[:, 1:] - pn * xs[:, 1:]) / det[:, None]
        dz = (pn * xs[:, :1] - ps * xn[:, :1]) / det[:, None]
        p, im = phi / x[:, :1], 1j * self.m if self.m else 0.0
        B = np.zeros((len(xi), 6, 3 * phi.shape[1]), self.kind)
        B[:, 0, 0::3], B[:, 1, 0::3], B[:, 1, 1::3], B[:, 2, 2::3] = dr, p, im * p, dz
        B[:, 3, 1::3], B[:, 3, 2::3], B[:, 4, 0::3], B[:, 4, 2::3] = dz, im * p, dz, dr
        B[:, 5, 0::3], B[:, 5, 1::3] = im * p, dr - p
        M = turns(self.line.f(s0 + (xi + 1) * (s1 - s0) / 2)[1], back=True)
        C = own_C(self.ply, axes_of([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], self.layup[k][1]))        # meridian, hoop, normal
        return phi, B, np.einsum("gij,jk,glk->gil", M, C, M, optimize=True), np.abs(det), x[:, 0]

    def edge(self, last):
        return 3 * ((self.ns - 1 if last else 0) * self.nn + np.arange(self.nn))

    def hold(self, last, comps=(0, 1, 2)):
        for c in comps:
            self.held[self.edge(last) + c] = True
        return self

    def pressure(self, p):
        """On the inner surface, pushing outwards: a number or a function of s."""
        L, dL = _basis(_G)
        for j in range(len(self.line.breaks) - 1):
            s0, s1 = self.line.breaks[j:j + 2]
            sg = s0 + (_G + 1) * (s1 - s0) / 2
            X = self.line.f(s0 + (_REF + 1) * (s1 - s0) / 2)[0]
            w = _W * np.hypot(*(dL @ X).T) * (L @ X)[:, 0] * (p(sg) if callable(p) else p)
            d = 3 * (j * DEG + np.arange(DEG + 1)) * self.nn
            N = self.line.f(sg)[1]
            self.f[d] += L.T @ (w * N[:, 0])
            self.f[d + 2] += L.T @ (w * N[:, 1])
        return self

    def solve(self):
        i = np.flatnonzero(~self.held)
        self.u = np.zeros(len(self.f), self.kind)
        self.u[i] = splu(self.K[i][:, i].tocsc()).solve(self.f[i])
        return self

    def freqs(self, n):
        i = np.flatnonzero(~self.held)
        w = eigsh(self.K[i][:, i], n, self.M[i][:, i], sigma=0, return_eigenvectors=False)
        return np.sqrt(np.sort(w.real)) / (2 * np.pi)

    def amp(self, s, n, k):
        """Displacement (rho, theta, z) and stress (6, rho theta z) amplitudes at meridian positions s, heights n of ply k."""
        b = self.line.breaks
        j = np.clip(np.searchsorted(b, s, "right") - 1, 0, len(b) - 2)
        U, S = np.zeros((len(s), 3), self.kind), np.zeros((len(s), 6), self.kind)
        for q in np.unique(j):
            a = np.flatnonzero(j == q)
            xi = 2 * (s[a] - b[q]) / (b[q + 1] - b[q]) - 1
            eta = np.clip(2 * (n[a] - self.z[k]) / self.h[k] - 1, -1, 1)
            phi, B, C, _d, _r = self._ops(q, k, xi, eta)
            ue = self.u[self._dof(q, k)]
            U[a], S[a] = phi @ ue.reshape(-1, 3), np.einsum("gij,gjc,c->gi", C, B, ue)
        return U, S

    # ---- as a field in space (no waves round the circumference): stresses along the meridian, hoop, normal
    def _where(self, X):
        x = self.local(X)
        t = np.arctan2(x[:, 1], x[:, 0])
        s, n = self.line.find(np.c_[np.hypot(x[:, 0], x[:, 1]), x[:, 2]])
        return s, n, np.cos(t), np.sin(t)

    def axes(self, X):
        s, _n, c, v = self._where(X)
        N, o = self.line.f(s)[1], np.zeros(len(s))
        return np.stack([np.stack([-N[:, 1] * c, -N[:, 1] * v, N[:, 0]], 1), np.stack([-v, c, o], 1),
                         np.stack([N[:, 0] * c, N[:, 0] * v, N[:, 1]], 1)], 1) @ self.R

    def at(self, X, k):
        s, n, c, v = self._where(X)
        U, S = self.amp(s, n, k)
        u = np.c_[U[:, 0] * c - U[:, 1] * v, U[:, 0] * v + U[:, 1] * c, U[:, 2]] @ self.R
        return u, np.einsum("gij,gj->gi", turns(self.line.f(s)[1]), S)


# ---------------------------------------------------------------------------------------- R: references by themselves
def group_R():
    # the closed form of [R] satisfies equilibrium, and class Revolution meets it far from the ends of a clamped tube
    ri, L, lay = 3.0, 20.0, [(0.5, 55.0), (0.5, -55.0)]
    F = P * np.pi * ri ** 2
    W = Winding(AS4, lay, ri, P, F)
    res = 0.0
    for i in range(2):
        for r in np.linspace(W.r[i] + 0.05, W.r[i + 1] - 0.05, 7):
            s = lambda q, c, i=i: W.stress(i, q, c) @ W.X
            res = max(res, abs((s(r + 1e-5, 2) - s(r - 1e-5, 2)) / 2e-5 + (s(r, 2) - s(r, 1)) / r))
    check("R1", res < 1e-6 * P, f"wound tube [55/-55]: equilibrium of the closed form, largest residual {res:.1e} MPa/mm "
          f"(axial strain {W.eps:.6g}, twist {W.twist:.4g} 1/mm)")
    rev = Revolution(AS4, lay, Meridian(lambda s: (np.c_[0 * s + ri, s], np.c_[0 * s + 1, 0 * s]), np.linspace(0, L, 21)))
    rev.hold(False).pressure(P)
    lb = _basis(_G)[0]
    for k in range(2):                                          # the pull on the end cap, spread over the end face
        d = 3 * ((rev.ns - 1) * rev.nn + k * DEG + np.arange(DEG + 1)) + 2
        rev.f[d] += lb.T @ (_W * 0.25 * (W.r[k] + (_G + 1) * 0.25) * F / (np.pi * (W.r[-1] ** 2 - ri ** 2)))
    rev.solve()
    field, worst = TubeField(W, lay, L / 2), 0.0
    for k in range(2):
        X = np.array([[r, 0.0, L / 2] for r in np.linspace(W.r[k], W.r[k + 1], 5)])
        got, want = rev.at(X, k), field.at(X, k)
        worst = max(worst, np.abs(got[1] - want[1]).max() / 38.0, np.abs(got[0][:, 0] - want[0][:, 0]).max() / 1.8e-3)
    check("R1", worst < 1e-3, f"the same tube by class Revolution, 20 mm long, one end clamped: at mid-length the largest "
          f"difference in stress and radial displacement is {worst * 100:.4f} %")
    # Varadan and Bhaskar's tube: four waves round the circumference, and a natural frequency
    h, S = 2.5, 4
    lay = [(h / 3, 90.0), (h / 3, 0.0), (h / 3, 90.0)]
    vb = ex.Tube(ex.PAGANO, lay, 40.0, 4, 10 - h / 2, 1.0)
    line = Meridian(lambda s: (np.c_[0 * s + 10 - h / 2, s], np.c_[0 * s + 1, 0 * s]), np.linspace(0, 40.0, 9))
    rev = Revolution(ex.PAGANO, lay, line, m=4).hold(False, (0, 1)).hold(True, (0, 1))
    rev.pressure(lambda s: np.sin(np.pi * s / 40.0)).solve()
    worst = 0.0
    for k in range(3):
        n, s = np.linspace(vb.t.z[k], vb.t.z[k + 1], 5), np.full(5, 13.0)
        U, T = rev.amp(s, n, k)
        d, a = vb.at(np.c_[10 - h / 2 + n, 0 * n, s], k)
        worst = max(worst, np.abs(U[:, 0].real - d[:, 0]).max() / np.abs(vb.t.u).max(),
                    np.abs(T[:, [2, 1, 0]].real - a[:, :3]).max() / 9.3)
    check("R2", worst < 1e-4, f"class Revolution against the exact solution of Varadan and Bhaskar's tube, R / h = {S}: largest "
          f"difference {worst * 100:.5f} %")
    # [Y]: a hemisphere of plies without a direction in their plane
    TI = dict(E1=60.0, E2=60.0, E3=9.0, nu12=0.05, nu13=0.3, nu23=0.3, G12=60 / 2.1, G13=3.5, G23=3.5)
    line = Meridian(lambda s: (10.0 * np.c_[np.sin(s), np.cos(s)], np.c_[np.sin(s), np.cos(s)]), np.linspace(0, np.pi / 2, 5))
    rev = Revolution(TI, [(1.0, 0.0), (1.0, 45.0), (1.0, 90.0)], line).hold(True, (2,)).hold(False, (0, 1)).pressure(P).solve()
    at, worst = roy(TI, 10.0, 13.0, P), 0.0
    for k in range(3):
        n = np.linspace(k, k + 1.0, 5)
        U, T = rev.amp(np.full(5, 0.8), n, k)
        u, sr, st = at(10.0 + n)
        worst = max(worst, np.abs(U[:, 0] * np.sin(0.8) + U[:, 2] * np.cos(0.8) - u).max() / u.max(),
                    np.abs(T[:, 1] - st).max() / st.max())
    check("R3", worst < 1e-4, f"class Revolution against the exact sphere of [Y]: largest difference {worst * 100:.5f} %")
    # what doubling the reference's own elements still changes
    for tag, F_ in (("S", zone_field), ("E", ellipsoid_field), ("K", torisphere_field)):
        a, b = F_(), F_(finer=True)
        q, N = a.line.f(np.linspace(*judged(a), 60))                 # (where the program is judged as well)
        q = np.r_[q, q + a.h[0] * N]
        X = np.c_[q[:, 0], 0 * q[:, 0], q[:, 1]] @ a.R + a.c
        u, v = a.at(X, 0), b.at(X, 0)
        d = (np.abs(u[0] - v[0]).max() / np.abs(v[0]).max(), np.abs(u[1] - v[1]).max() / np.abs(v[1]).max())
        check("R4", max(d) < 1e-3, f"reference of case {tag} with elements half as long: displacement changes by {d[0] * 100:.4f} %, "
              f"stress by {d[1] * 100:.4f} % of the largest")


def roy(ply, a, b, p):
    """[Y], eqs. 3-6: u, radial stress, hoop stress of the hollow sphere a < r < b, pressure p inside; ply axis 3 radial."""
    C = own_C(ply, np.eye(3))
    crr, crt, s = C[2, 2], C[0, 2], C[0, 0] + C[0, 1]
    k = (-1 + np.array([1, -1]) * np.sqrt(1 + 8 * (s - crt) / crr)) / 2
    sr = lambda r: (crr * k + 2 * crt) * np.asarray(r)[..., None] ** (k - 1)
    c = np.linalg.solve(np.stack([sr(a), sr(b)]), [-p, 0.0])
    return lambda r: ((np.asarray(r)[..., None] ** k) @ c, sr(r) @ c, ((crt * k + s) * np.asarray(r)[..., None] ** (k - 1)) @ c)


# ------------------------------------------------------------------------------------------ the program's side
def tilt(d):
    """Rows: the part's own x, y, z in space; z along d."""
    z = np.asarray(d, float) / np.linalg.norm(d)
    x = np.cross([0.0, 1.0, 0.0], z)
    x /= np.linalg.norm(x)
    return np.stack([x, np.cross(z, x), z])


def revolved(path, line, wall, R, c):
    """STEP file of the wall `wall` thick on the inner meridian `line`, once round, its axes the rows of R, origin c."""
    import gmsh
    if os.path.exists(path):
        return
    os.makedirs(os.path.dirname(path), exist_ok=True)
    s = np.unique(np.r_[np.linspace(line.breaks[0], line.breaks[-1], 241), line.breaks])
    s = s[np.r_[True, np.diff(s) > 1e-9 * (s[-1] - s[0])]]       # (a break beside an even point: OpenCASCADE refuses two points in one place)
    X, N = line.f(s)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    a, b = ([occ.addPoint(r, 0, z) for r, z in Y] for Y in (X, X + wall * N))
    loop = occ.addCurveLoop([occ.addSpline(a), occ.addLine(a[-1], b[-1]), -occ.addSpline(b), -occ.addLine(a[0], b[0])])
    f = occ.addPlaneSurface([loop])
    v = [q for q in occ.revolve([(2, f)], 0, 0, 0, 0, 0, 1, 2 * np.pi) if q[0] == 3]
    occ.remove([(2, f)], recursive=True)
    A = np.eye(4)
    A[:3, :3], A[:3, 3] = np.asarray(R).T, c
    occ.affineTransform(v, A.ravel().tolist())
    occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()


def faces_of(m, tests):
    """{name: faces whose nodes all pass the test}."""
    out = {}
    for q in m.faces:
        X = m.nodes[m.face_nodes([q])]
        for name, dist in tests.items():
            if np.abs(dist(X)).max() < 2e-3:
                out.setdefault(name, []).append(int(q))
    if len(out) != len(tests):
        raise RuntimeError(f"faces not found: {out}")
    return out


def shell_builder(tag, field, o, wall, **kw):
    """A shell of revolution, clamped at the end of its meridian (the base), pressed from inside."""
    line, step = field.line, os.path.join(OUT, tag, "part.step")

    def build(size):
        revolved(step, line, wall, field.R, field.c)
        geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
        tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, tag, "geometry"))
        m = mesher.run_mesher(laminate.geometry_with_layup(geo, o, tess.nodes), "mesh2", size, 0.4,
                              os.path.join(OUT, f"{tag}_{size:g}", "mesh"))
        X1, N1 = (q[0] for q in line.f(line.breaks[-1:]))

        def polar(X):
            x = field.local(X)
            return np.c_[np.hypot(x[:, 0], x[:, 1]), x[:, 2]]
        w = faces_of(m, {"inner": lambda X: line.find(polar(X))[1],
                         "base": lambda X: (polar(X) - X1) @ np.array([-N1[1], N1[0]])})
        st = model.StructStudy(name=tag, material=STEEL, ortho=o, fixtures=[model.Fixture("fixed", w["base"])], **kw)
        if st.type == "static":
            st.loads = [model.Load("pressure", w["inner"], P)]
        return st, m
    return build


def judged(field):
    """The meridian's ends (s1, s2) of the part whose stresses are judged: one wall thickness away from the free edge, two
    away from the clamped one."""
    s, wall = np.linspace(field.line.breaks[0], field.line.breaks[-1], 4001), field.z[-1]
    arc = np.r_[0, np.cumsum(np.hypot(*np.diff(field.line.f(s)[0], axis=0).T))]
    return np.interp([wall, arc[-1] - 2 * wall], arc, s)


def shell_case(tag, what, field, o, wall, sizes):
    """Places, zone and exact ratio of a clamped shell of revolution."""
    lay = field.layup
    s1, s2 = judged(field)

    def zone(X):
        q = field._where(X)[0]
        return (q >= s1) & (q <= s2)

    def grid(z0, z1):
        g, n = (q.ravel() for q in np.meshgrid(np.linspace(s1, s2, 161), np.linspace(z0, z1, 9), indexing="ij"))
        X, N = field.line.f(g)
        X = X + n[:, None] * N
        return np.c_[X[:, 0], 0 * g, X[:, 1]] @ field.R + field.c
    places, z = {}, field.t.z
    for part, a in (("near the opening", 0.25), ("near the base", 0.75)):
        X, N = (q[0] for q in field.line.f(np.array([s1 + a * (s2 - s1)])))
        for k, (_t, ang) in enumerate(lay):
            q = X + (z[k] if k == 0 else z[k + 1]) * N
            pt = np.array([q[0], 0.0, q[1]]) @ field.R + field.c
            v = field.at(pt[None], k)[1][0]
            big = np.abs(v).max()
            for c, name in ((0, "meridian"), (1, "hoop"), (5, "shear")):
                if abs(v[c]) > 0.2 * big:                         # (a stress that passes through zero has no relative error)
                    places[f"{name}, {ang:g} ply, {part}"] = (pt, k, c)
    run_case(tag, what, sizes, shell_builder(tag, field, o, wall), field, places, exact_index(field, grid, AS4_S), zone,
             lambda X: np.ones(len(X), bool))


def group_T():
    ri, L, lay, axis, c = 3.0, 20.0, [(0.5, 55.0), (0.5, -55.0)], np.array([0.48, 0.6, 0.64]), np.array([7.0, -4.0, 3.0])
    F = P * np.pi * ri ** 2
    W = Winding(AS4, lay, ri, P, F)
    field = TubeField(W, lay, L / 2).place(tilt(axis), c)
    o = dict(AS4, **AS4_S, dir1=[0, 0, 1], dir2=[1, 0, 0], layup=[list(x) for x in lay], layup_kind="cylinder",
             axis_point=(c + 5.0 * axis).tolist(), axis_dir=(2.0 * axis).tolist())
    step = os.path.join(OUT, "T", "tube.step")

    def build(size):
        import gmsh
        if not os.path.exists(step):
            os.makedirs(os.path.dirname(step), exist_ok=True)
            gmsh.initialize()
            gmsh.option.setNumber("General.Terminal", 0)
            occ = gmsh.model.occ
            occ.cut([(3, occ.addCylinder(*c, *(L * axis), ri + 1.0))], [(3, occ.addCylinder(*c, *(L * axis), ri))])
            occ.synchronize()
            gmsh.write(step)
            gmsh.finalize()
        geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
        tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "T", "geometry"))
        m = mesher.run_mesher(laminate.geometry_with_layup(geo, o, tess.nodes), "mesh2", size, 0.4,
                              os.path.join(OUT, f"T_{size:g}", "mesh"))
        w = faces_of(m, {"bore": lambda X: np.hypot(*field.local(X)[:, :2].T) - ri, "start": lambda X: field.local(X)[:, 2],
                         "end": lambda X: field.local(X)[:, 2] - L})
        return model.StructStudy(name="T", type="static", material=STEEL, ortho=o, fixtures=[model.Fixture("fixed", w["start"])],
                                 loads=[model.Load("pressure", w["bore"], P), model.Load("force", w["end"], F, axis.tolist())]), m
    middle = lambda X: np.abs(field.local(X)[:, 2] - L / 2) < 1.0
    places = {}
    for k, r in ((0, ri), (0, ri + 0.5), (1, ri + 0.5), (1, ri + 1.0)):
        pt = np.array([r, 0.0, L / 2]) @ field.R + c
        for comp, name in ((0, "axial"), (1, "hoop"), (5, "shear")):
            places[f"{name}, {lay[k][1]:g} ply, r {r:g}"] = (pt, k, comp)

    def grid(z0, z1):
        n = np.linspace(z0, z1, 41)
        return np.c_[ri + n, 0 * n, 0 * n + L / 2] @ field.R + c
    strain = {}

    def align(X, disp, zone):
        z = field.local(X)[zone, 2]
        e = float(np.polyfit(z, (disp[zone] @ axis), 1)[0])
        strain.setdefault(len(X), []).append(e / W.eps - 1)
        return field.align(X, disp, zone)
    run_case("T", "wound tube [55/-55], closed ends, axis tilted and moved, middle of its length", (0.9, 0.6, 0.45), build,
             field, places, exact_index(field, grid, AS4_S), middle, None, align)
    last = strain[max(strain)]
    check("T", max(map(abs, last)) < SIG, f"axial strain {W.eps:.6g}: " + "; ".join(
        " / ".join(f"{e * 100:+.3f} %" for e in v) for _n, v in sorted(strain.items())) + " on the meshes, coarse to fine")


def group_L():
    import bench_laminate_sphere as sph
    sph.OUT = os.path.join(OUT, "L")
    lay = [(1.0, 0.0), (1.0, 45.0), (1.0, 90.0)]
    at = roy(sph.TI, sph.RI, sph.RI + sph.WALL, sph.P)

    class Ball(Placed):
        layup, t = lay, type("t", (), {"z": np.arange(4.0)})

        def axes(self, X):
            r = X / np.linalg.norm(X, axis=1)[:, None]
            a = np.cross(np.where((np.abs(r[:, 2]) < 0.9)[:, None], [0.0, 0, 1], [1.0, 0, 0]), r)
            a /= np.linalg.norm(a, axis=1)[:, None]
            return np.stack([np.cross(a, r), a, r], 1)

        def at(self, X, k):
            r = np.linalg.norm(X, axis=1)
            u, sr, st = at(r)
            o = np.zeros(len(r))
            return X / r[:, None] * u[:, None], np.c_[st, st, sr, o, o, o]
    field, d = Ball(), np.ones(3) / np.sqrt(3)
    places = {"hoop, bore": (10 * d, 0, 1), "hoop, outside": (13 * d, 2, 1), "hoop, middle ply": (11 * d, 1, 0),
              "radial, bore": (10 * d, 0, 2)}

    def build(size):
        st, m, _t, _f = sph.model_for(dict(sph.TI, **AS4_S), lay, f"L_{size:g}", size)
        return st, m
    r = np.linspace(0, 1, 21)[:, None]
    run_case("L", "octant of a sphere, plies without a direction in their plane", (1.2, 0.8, 0.4), build, field, places,
             exact_index(field, lambda z0, z1: (10 + z0 + r * (z1 - z0)) * d, AS4_S))


def zone_field(finer=False):
    line = sphere(5.0, np.radians(40), np.radians(120))
    return Revolution(AS4, [(0.4, 35.0), (0.4, -55.0), (0.4, 90.0)], line.finer() if finer else line).hold(True).pressure(
        P).solve().place(tilt([0.6, 0.0, 0.8]), [-4.0, 6.0, 2.0])


def ellipsoid_field(finer=False):
    line = ellipse(8.0, 4.0, 2.0)
    return Revolution(AS4, [(0.2, 0.0), (0.2, 45.0), (0.2, -45.0)], line.finer() if finer else line).hold(True).pressure(
        P).solve()


def torisphere_field(finer=False):
    line = torisphere(8.0, 14.4, 2.72, 2.0)
    return Revolution(AS4, [(0.2, 30.0), (0.2, -60.0), (0.2, 90.0)], line.finer() if finer else line).hold(True).pressure(
        P).solve().place(tilt([0.0, 0.6, 0.8]), [3.0, -5.0, 1.0])


def layup_of(field, kind, **more):
    return dict(AS4, **AS4_S, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[list(x) for x in field.layup], layup_kind=kind,
                axis_point=np.asarray(field.c).tolist(), axis_dir=field.R[2].tolist(), **more)


def group_S():
    f = zone_field()
    shell_case("S", "spherical zone [35/-55/90], pole axis tilted and moved", f, layup_of(f, "sphere"), 1.2, (0.8, 0.5))


def group_E():
    f = ellipsoid_field()
    shell_case("E", "ellipsoidal 2:1 dome [0/45/-45]", f, layup_of(f, "ellipsoid", dome={"a": 8.0, "b": 4.0}), 0.6, (0.7, 0.45))


def group_K():
    f = torisphere_field()
    shell_case("K", "torispherical dome [30/-60/90], axis tilted and moved", f, layup_of(
        f, "torisphere", dome={"a": 8.0, "R": 14.4, "r": 2.72}), 0.6, (0.7, 0.45))


def group_F():
    f = ellipsoid_field()
    rho = AS4["density"] * 1e-12
    w = []
    for m in range(8):                                          # waves round the circumference: every m > 0 comes twice
        w += list(Revolution(AS4, f.layup, f.line, m, rho).hold(True).freqs(2)) * (2 if m else 1)
    w = sorted(w)[:4]
    frequencies("F", "the dome of E, base clamped", (0.7, 0.45), shell_builder(
        "E", f, layup_of(f, "ellipsoid", dome={"a": 8.0, "b": 4.0}), 0.6, type="frequency", n_modes=5), w)


GROUPS = {"R": group_R, "T": group_T, "L": group_L, "S": group_S, "E": group_E, "K": group_K, "F": group_F}

if __name__ == "__main__":
    ref.GROUPS = GROUPS
    sys.exit(ref.main(sys.argv[1:]))
