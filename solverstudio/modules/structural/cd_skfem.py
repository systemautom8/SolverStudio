"""scikit-fem solver of the composite damage study (structural/composite_damage.py has the job format and the
algorithm; structural/clt.py the ply criteria and damage laws, shared with the exact CLT reference).

    python -m solverstudio.modules.structural.cd_skfem cd_job.json

3-D: solid laminate, P2 (quadratic tetrahedra, the mesher's own mid-side nodes) or P1; every element lies in one ply
and carries that ply's material axes. 2-D: a flat laminate as a membrane (plane-stress CLT per element: the A matrix
of the whole layup, every ply with its own damage), P1 triangles.
The damage of an element (each ply of it in 2-D) is evaluated from the strain at its centroid and kept constant over
the element; it starts where the criterion is reached first, in a 10-node element at one of its four corners. The
stiffness is assembled by scikit-fem with the element's damaged tensor (4th-order tensor rotated to
global axes with the element's material axes). Linear algebra: SciPy (SuperLU).
Job extras (C6 follow-up): "softening" linear | exponential, "crack_band" lower | keep, "dT" (degC) and "cte"
[a1, a2, a3] (1 / degC): the temperature change is applied first with no load (the thermal stresses of the damaged
plies as element forces; the driven set free) on the supports of job "cure" (its own "fix" and "control"; without it the
study's), then the load moves the part from that cured shape; "aa" (Anderson memory, 0 = plain secant),
"cutbacks" (halvings of a step that does not converge under a driven displacement), "visc" (viscous regularisation,
a fraction of the load ramp). Optional mesh array "cb_lower" (M,) bool: only these elements take the crack band's
lowered strength (the zone where the crack is expected), the others keep theirs. Displacement control: control
"sign" (+-1, default +1) - the driven dofs move by sign x along control "comp" (the Force's own direction, review
2026-12-24); a negative "x_max" (a coupon strain into compression) is followed along its own direction.
"""
from __future__ import annotations

import json
import sys
import time

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla

from . import clt

TET10_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
_V = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
# A ply strained to this many times its own length is broken: only the millionth of stiffness that failed plies keep can
# hold a load there. Under a given load such a state is no equilibrium of the part. 2026-12-25: it passed for one. A
# [0/90]s coupon with continuum damage and 5 increments "carried" 5,000 times its ultimate load, on both solvers
APART = 100.0


def log(msg):
    print(msg, flush=True)


def voigt_to_tensor(C6):
    """(M, 6, 6) engineering-Voigt stiffness -> (M, 3, 3, 3, 3)."""
    M = len(C6)
    C = np.zeros((M, 3, 3, 3, 3))
    for a, (i, j) in enumerate(_V):
        for b, (k, l) in enumerate(_V):
            for (p, q) in {(i, j), (j, i)}:
                for (r, s) in {(k, l), (l, k)}:
                    C[:, p, q, r, s] = C6[:, a, b]
    return C


class Model:
    """Mesh, basis and the node -> dof map of one run."""

    def __init__(self, job, z):
        import skfem as fe
        self.fe = fe
        self.dim = int(job["dim"])
        X = np.asarray(z["X"], float)
        cells = np.asarray(z["cells"], np.int64)
        self.X, self.cells = X, cells
        nn = len(X)
        if self.dim == 3:
            corners = np.unique(cells[:, :4])
            cmap = -np.ones(nn, np.int64)
            cmap[corners] = np.arange(len(corners))
            m1 = fe.MeshTet(np.ascontiguousarray(X[corners].T), np.ascontiguousarray(cmap[cells[:, :4]].T))
            quad = cells.shape[1] == 10
            if quad:
                emid = {}
                for k, (a, b) in enumerate(TET10_EDGES):
                    A, B, Mn = cells[:, a], cells[:, b], cells[:, 4 + k]
                    emid.update(zip(zip(np.minimum(A, B).tolist(), np.maximum(A, B).tolist()), Mn.tolist()))
                ea, eb = corners[m1.edges[0]], corners[m1.edges[1]]
                mids = np.array([emid[(min(x, y), max(x, y))] for x, y in zip(ea.tolist(), eb.tolist())], np.int64)
                m = fe.MeshTet2(np.ascontiguousarray(np.hstack([X[corners].T, X[mids].T])), np.ascontiguousarray(m1.t))
                if not np.array_equal(m.edges, m1.edges):
                    raise SystemExit("internal: quadratic mesh edges differ from the linear ones")
                e = fe.ElementVector(fe.ElementTetP2())
            else:
                m, mids, e = m1, np.zeros(0, np.int64), fe.ElementVector(fe.ElementTetP1())
            self.m, self.m1, self.e = m, m1, e
            self.b = fe.Basis(m, e, intorder=2 if quad else 1)
            self.bc = fe.Basis(m, e, quadrature=(np.full((3, 1), 0.25), np.array([1.0 / 6.0])))
            dof = -np.ones((nn, 3), np.int64)
            for c in range(3):
                dof[corners, c] = self.b.nodal_dofs[c]
                if len(mids):
                    dof[mids, c] = self.b.edge_dofs[c]
            self.cmap = cmap
            self.fkey = {tuple(f): i for i, f in enumerate(np.sort(m1.facets, axis=0).T.tolist())}
        else:
            m = fe.MeshTri(np.ascontiguousarray(X[:, :2].T), np.ascontiguousarray(cells[:, :3].T))
            e = fe.ElementVector(fe.ElementTriP1())
            self.m = self.m1 = m
            self.e = e
            self.b = fe.Basis(m, e, intorder=1)
            self.bc = fe.Basis(m, e, quadrature=(np.full((2, 1), 1.0 / 3.0), np.array([0.5])))
            dof = np.stack([self.b.nodal_dofs[0], self.b.nodal_dofs[1]], axis=1)
        self.dof = dof
        self.N = self.b.N
        self.nel = self.m.t.shape[1]
        # element sizes
        if self.dim == 3:
            P = X[cells[:, :4]]
            self.size = np.abs(np.einsum("mi,mi->m", P[:, 1] - P[:, 0],
                                         np.cross(P[:, 2] - P[:, 0], P[:, 3] - P[:, 0]))) / 6.0
        else:
            P = X[cells[:, :3], :2]
            self.size = 0.5 * np.abs((P[:, 1, 0] - P[:, 0, 0]) * (P[:, 2, 1] - P[:, 0, 1])
                                     - (P[:, 2, 0] - P[:, 0, 0]) * (P[:, 1, 1] - P[:, 0, 1]))

    def facets(self, tris):
        loc = np.sort(self.cmap[np.asarray(tris)[:, :3]], axis=1)
        return np.array([self.fkey[tuple(t)] for t in loc.tolist()], np.int64)

    def _B(self):
        """Strain-displacement matrices of every element at every quadrature point from scikit-fem's basis
        functions: (M, nq, 6, nloc) in 3-D (engineering Voigt 11 22 33 23 13 12), (M, nq, 3, nloc) in 2-D."""
        if getattr(self, "Bm", None) is None:
            cols = []
            for phi in self.b.basis:
                G = np.asarray(phi[0].grad)                 # (dim, dim, nel, nq)
                if self.dim == 3:
                    v = [G[0, 0], G[1, 1], G[2, 2], G[1, 2] + G[2, 1], G[0, 2] + G[2, 0], G[0, 1] + G[1, 0]]
                else:
                    v = [G[0, 0], G[1, 1], G[0, 1] + G[1, 0]]
                cols.append(np.stack(v, axis=-1))           # (nel, nq, nv)
            self.Bm = np.stack(cols, axis=-1)
            self.dxm = np.asarray(self.b.dx)                # (nel, nq) weights x |J|
            ed = np.asarray(self.b.element_dofs)            # (nloc, nel)
            nloc = ed.shape[0]
            self.ed = ed.T
            self.rows = np.repeat(ed.T, nloc, axis=1).ravel()
            self.cols = np.tile(ed.T, (1, nloc)).ravel()
        return self.Bm

    def assemble_force(self, S):
        """Nodal forces of element-constant stresses: 3-D (M, 6) engineering Voigt 11 22 33 23 13 12 (stress), 2-D
        (M, 3) membrane resultants (N/mm): f_e = sum_q B^T S w |J| over scikit-fem's quadrature."""
        B = self._B()
        fe = np.einsum("eqai,ea,eq->ei", B, S, self.dxm, optimize=True)
        f = np.zeros(self.N)
        np.add.at(f, self.ed, fe)
        return f

    def assemble(self, Cel):
        """Stiffness for element tensors: 3-D (M, 3, 3, 3, 3) global, 2-D (M, 3, 3) membrane A (N/mm):
        K_e = sum_q B^T C B w |J| over scikit-fem's quadrature."""
        B = self._B()
        if self.dim == 3:
            C6 = np.empty((self.nel, 6, 6))
            for a, (i, j) in enumerate(_V):
                for b_, (k, l) in enumerate(_V):
                    C6[:, a, b_] = Cel[:, i, j, k, l]
        else:
            C6 = Cel
        Ke = np.einsum("eqai,eab,eqbj,eq->eij", B, C6, B, self.dxm, optimize=True)
        K = sps.coo_matrix((Ke.ravel(), (self.rows, self.cols)), shape=(self.N, self.N)).tocsr()
        return K

    def centroid_strain(self, u):
        """(M, 3, 3) global strain tensor at every element centroid (3-D), (M, 3) (ex, ey, gxy) in 2-D."""
        g = self.bc.interpolate(u).grad                   # (dim, dim, nel, 1)
        G = np.moveaxis(g[..., 0], -1, 0)                 # (M, dim, dim)
        eps = 0.5 * (G + np.swapaxes(G, 1, 2))
        if self.dim == 3:
            return eps
        return np.stack([eps[:, 0, 0], eps[:, 1, 1], 2 * eps[:, 0, 1]], axis=1)

    def corner_strain(self, u):
        """(M, 4, 3, 3) global strain tensors at the four corners of the 10-node tetrahedra: the strains at the
        quadrature points carried on linearly (a straight-sided element's strain is linear)."""
        e = np.einsum("eqai,ei->eqa", self._B(), u[self.ed], optimize=True)
        X = np.asarray(self.b.X)                                       # reference coordinates (3, nq)
        e = np.einsum("cq,eqa->eca", np.linalg.pinv(np.column_stack([1.0 - X.sum(axis=0), X.T])), e, optimize=True)
        out = np.empty(e.shape[:2] + (3, 3))
        for a, (i, j) in enumerate(_V):
            out[:, :, i, j] = out[:, :, j, i] = e[:, :, a] * (1.0 if a < 3 else 0.5)
        return out

    def load_vector(self, loads):
        fe = self.fe
        from skfem.helpers import dot
        f = np.zeros(self.N)
        for ld in loads:
            fb = fe.FacetBasis(self.m, self.e, facets=self.facets(np.asarray(ld["tris"], np.int64)))
            if ld["kind"] == "traction":
                t = np.asarray(ld["t"], float)

                @fe.LinearForm
                def tr(v, w, t=t):
                    return t[0] * v[0] + t[1] * v[1] + t[2] * v[2]
                f += tr.assemble(fb)
            else:
                @fe.LinearForm
                def pr(v, w, p=float(ld["p"])):
                    return -p * dot(w.n, v)          # outward normal; pressure pushes into the face
                f += pr.assemble(fb)
        return f


class Reduced:
    """u = T q: fixed dofs removed, in-plane dofs of a coupon's sides slaved to three macro strains (ex, ey, gxy),
    one driven set (control displacement or a macro strain) given by its unit vector g in q."""

    def __init__(self, model, job):
        N = model.N
        dof = model.dof
        fixed = set()
        for fx in job["fix"]:
            nodes = np.asarray(fx["nodes"], np.int64)
            for c in fx["comps"]:
                fixed.update(dof[nodes, int(c)].tolist())
        ctl = job["control"]
        slaved = {}
        self.macro = ctl["kind"] == "coupon"
        if self.macro:
            nodes = np.asarray(ctl["nodes"], np.int64)
            e1, e2 = np.asarray(ctl["e1"], float), np.asarray(ctl["e2"], float)
            x0 = np.asarray(ctl["x0"], float)
            d = model.X[nodes] - x0
            xi, eta = d @ e1, d @ e2
            for c in ctl["inplane"]:
                # u_c = e1_c (ex xi + g/2 eta) + e2_c (ey eta + g/2 xi)
                coef = np.stack([e1[c] * xi, e2[c] * eta, 0.5 * (e1[c] * eta + e2[c] * xi)], axis=1)
                for n_, cf in zip(nodes.tolist(), coef):
                    slaved[int(dof[n_, c])] = cf
            for n_ in ctl["pin"]:
                fixed.add(int(dof[int(n_), int(ctl["normal"])]))
        drv = []
        if ctl["kind"] == "disp":
            drv = sorted(set(dof[np.asarray(ctl["nodes"], np.int64), int(ctl["comp"])].tolist()))
        free = np.array(sorted(set(range(N)) - fixed - set(slaved)), np.int64)
        nq = len(free) + (3 if self.macro else 0)
        rows = list(free)
        cols = list(range(len(free)))
        vals = [1.0] * len(free)
        if self.macro:
            for dd, cf in slaved.items():
                for k in range(3):
                    if cf[k] != 0:
                        rows.append(dd)
                        cols.append(len(free) + k)
                        vals.append(float(cf[k]))
        self.T = sps.csr_matrix((vals, (rows, cols)), shape=(N, nq))
        pos = -np.ones(N, np.int64)
        pos[free] = np.arange(len(free))
        self.nq = nq
        self.g = np.zeros(nq)
        if ctl["kind"] == "disp":
            # review 2026-12-24: a driven dof that a fixture holds has no unknown (pos -1: g[-1] drove the last free
            # unknown instead) - composite_damage.job_for leaves such nodes out of the driven set
            if (pos[drv] < 0).any():
                raise SystemExit("composite damage: a driven node is also held by a fixture along the driven "
                                 "direction (leave it out of the driven set)")
            # (sign: the Force's direction along the axis - the driver and its reaction are along the Force)
            self.g[pos[drv]] = float(ctl.get("sign", 1.0))
        elif self.macro and ctl.get("ctrl") is not None:
            self.g[len(free) + int(ctl["ctrl"])] = 1.0
        self.d = np.nonzero(self.g)[0]
        self.o = np.nonzero(self.g == 0)[0]
        self.nfree = len(free)

    def _factor(self, A):
        """Direct solve of the unknown block A (sparse part by SuperLU in symmetric mode, macro strains by a Schur
        complement) -> function rhs -> x."""
        o = self.o
        sp = np.nonzero(o < self.nfree)[0]
        dn = np.nonzero(o >= self.nfree)[0]
        lu = spla.splu(A[sp][:, sp].tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                       options=dict(SymmetricMode=True))
        if len(dn):
            Ksd = A[sp][:, dn].toarray()
            Y = lu.solve(Ksd)
            S = A[dn][:, dn].toarray() - Ksd.T @ Y
        def apply(b):
            x = np.zeros(len(b))
            xs = lu.solve(b[sp])
            if len(dn):
                xd = np.linalg.solve(S, b[dn] - Ksd.T @ xs)
                xs = xs - Y @ xd
                x[dn] = xd
            x[sp] = xs
            return x
        return apply

    def solve_free(self, K, fr):
        """The driven set left free with no reaction (the temperature change before the load: the part expands
        freely): two solves with the same matrix, u = u(s = 0) + s* u(s = 1) with the reaction of the sum zero.
        Returns (u, 0, q, s*). Without a driven set: one solve."""
        ua, ra, qa = self.solve(K, fr, 0.0)
        if not len(self.d):
            return ua, 0.0, qa, 0.0
        ub, rb, qb = self.solve(K, np.zeros(self.nq), 1.0)
        s = -ra / rb
        return ua + s * ub, 0.0, qa + s * qb, s

    def solve(self, K, fr, s):
        """Displacements for the reduced load vector fr (nq,) and the driven value s. Returns (u, generalised
        reaction on the driven set, q) or raises RuntimeError on a singular matrix. The last direct
        factorisation is kept: the next system (the same mesh, a little more damage) is solved by conjugate gradients
        preconditioned with it, and factorised anew when that needs more than 40 iterations."""
        Kr = (self.T.T @ K @ self.T).tocsr()
        q = np.zeros(self.nq)
        q[self.d] = s * self.g[self.d]
        o = self.o
        A = Kr[o][:, o].tocsr()
        b = (fr - Kr[:, self.d] @ q[self.d])[o]
        x = None
        if getattr(self, "_pre", None) is not None and np.any(b):
            it = [0]

            def cb(_x):
                it[0] += 1
            M = spla.LinearOperator(A.shape, matvec=self._pre)
            x, info = spla.cg(A, b, x0=self._pre(b), rtol=1e-11, maxiter=40, M=M, callback=cb)
            if info != 0 or not np.all(np.isfinite(x)):
                x = None
        if x is None:
            self._pre = self._factor(A)
            x = self._pre(b)
            if not np.all(np.isfinite(x)) or np.linalg.norm(A @ x - b) > 1e-6 * max(np.linalg.norm(b), 1e-300):
                self._pre = None
                raise RuntimeError("singular stiffness")
        q[o] = x
        r = Kr[self.d] @ q - fr[self.d]
        return self.T @ q, float(self.g[self.d] @ r), q


def anderson(m):
    """Anderson acceleration (type II, Walker & Ni 2011) of the secant fixed-point iteration u <- G(u) = K(d(u))^-1 f:
    the next iterate mixes the last m images so that the combined residual G(u) - u is least in the 2-norm; the
    history restarts when the residual grows. m = 0: the plain secant iteration."""
    xs, gs = [], []

    def step(u, g):
        if m <= 0:
            return g
        r = g - u
        if len(xs) and np.linalg.norm(r) > 2.0 * np.linalg.norm(gs[-1] - xs[-1]):
            xs.clear()
            gs.clear()
        xs.append(u)
        gs.append(g)
        if len(xs) > m + 1:
            xs.pop(0)
            gs.pop(0)
        if len(xs) < 2:
            return g
        F = np.stack([b - a for a, b in zip(xs, gs)], axis=1)
        dF = np.diff(F, axis=1)
        dG = np.diff(np.stack(gs, axis=1), axis=1)
        gam = np.linalg.lstsq(dF, F[:, -1], rcond=None)[0]
        out = g - dG @ gam
        return out if np.all(np.isfinite(out)) else g
    return step


def main(job_path):
    t0 = time.time()
    job = json.load(open(job_path, encoding="utf-8"))
    z = np.load(job["mesh"])
    p = job["mat"]
    model = Model(job, z)
    dim = model.dim
    M = model.nel
    method, crit = job["method"], job["criterion"]
    law = job.get("softening", "linear")
    keep = job.get("crack_band", "lower") == "keep"
    dT = float(job.get("dT", 0) or 0)
    cte = np.asarray(job.get("cte", [0.0, 0.0, 0.0]), float)
    thermal = dT != 0 and bool(np.any(cte))
    ctl = job["control"]
    red = Reduced(model, job)
    # curing has supports of its own (composite_damage.cure_supports): a clamp or a grip closes on the cured part.
    # 2026-12-25: the fixtures of the loaded stage held the part while it shrank, although it was said to cure free
    sup0 = Reduced(model, job.get("cure") or job) if thermal else None
    u0 = np.zeros(model.N)                               # the cured shape; every load moves the part by v from there
    f_full = model.load_vector(job.get("loads", [])) if dim == 3 else np.zeros(model.N)
    f = red.T.T @ f_full
    if red.macro:
        f[red.nfree:] = float(ctl["area"]) * np.asarray(ctl["N"], float)
        if ctl.get("ctrl") is not None:
            f[red.nfree:] = 0.0
    load_ctrl = not len(red.d)
    # review 2026-12-24: a driven end value below zero (a coupon strain driven into compression; a driven
    # displacement of a job with a negative end): the unit solution is for +1, so the failure factors are found for
    # the driver's own direction (sg) and the driver is compared by its size - under a negative driver no ply failed,
    # and the first failure reported was that of the opposite direction (Xt in place of Xc)
    sg = -1.0 if not load_ctrl and float(job.get("x_max", 0) or 0) < 0 else 1.0
    log(f"scikit-fem: {M} elements, {model.N} dofs, {len(red.o)} unknowns; {method}, {crit}"
        f"{', ' + law + ' softening' if method == 'cdm' else ''}{f', dT {dT:g} degC' if thermal else ''}, "
        f"{'load' if load_ctrl else 'displacement'} control ({time.time() - t0:.1f} s)")
    Q = clt.Q0(p)
    eth = np.array([cte[0] * dT, cte[1] * dT, 0.0]) if thermal else np.zeros(3)   # ply axes (e11, e22, g12)
    # ---- points where damage lives: one per element (3-D), one per element and ply (2-D)
    if dim == 3:
        R = np.asarray(z["R"], float)                   # (M, 3, 3) rows = material axes 1, 2, 3
        npl = 1
        eth6 = np.array([cte[0], cte[1], cte[2], 0.0, 0.0, 0.0]) * dT if thermal else np.zeros(6)
    else:
        plies = [(float(t), float(a)) for t, a in job["plies"]]
        npl = len(plies)
        Tp = np.array([clt.T_strain(a) for _t, a in plies])
        tp = np.array([t for t, _a in plies])
    corners = dim == 3 and model.cells.shape[1] == 10   # 10-node elements: the criterion at their four corners
    lc = float(job.get("lc", 0) or 0)
    if lc > 0:
        Lc = np.full((M, 4), lc)
    elif dim == 3:
        # crack band: what the element measures across the crack, that is along the fibre (fibre modes: axis 1) or across
        # it (matrix modes: axis 2). Summed over the elements a flat crack cuts, V / this length is on average the crack's
        # area, so the energy given off is G x area (Govindjee, Kay & Simo 1995; Shen et al. 2026, eqs. 75-76; NASA/
        # TM-2006-214282 p. 22 asks for the element's projections too). 2026-12-25: it was the cube root of the volume,
        # which is 1.8 times too short in an even tetrahedron and up to 3.6 times in the flat ones of a thin ply - the
        # energy that much too large, the strength of a notched part up to its square root too high
        P4 = model.X[model.cells[:, :4]]
        w1, w2 = (np.ptp(np.einsum("mci,mi->mc", P4, R[:, k]), axis=1) for k in (0, 1))
        Lc = np.stack([w1, w1, w2, w2], axis=1)
    else:
        Lc = np.repeat((2.0 * np.sqrt(model.size / np.sqrt(3.0)))[:, None], 4, axis=1)
    Lc_pt = np.repeat(Lc, npl, axis=0)
    big = Lc_pt > clt.snap_limit(p)[None, :]            # (P, 4) element larger than the mode's crack band allows

    def in_plane(em, d4, mech=True):
        """(n, 3) ply strains (e11, e22, g12) that give the ply's own in-plane stresses in the plane-stress law, from
        the strain tensors em (n, 3, 3) in material axes: with a stress s33 through the thickness they are the strains
        plus (nu13 / E1, nu23 / E2) s33, exactly, damaged or not. mech: minus the free thermal strain.
        2026-12-25: s33 was left out: at the bore of the tube R6 (bench_damage_ref.py) under 200 MPa the ply was judged
        92 MPa off across its fibres, 25 MPa of tension instead of 67 of compression."""
        e = np.stack([em[:, 0, 0], em[:, 1, 1], 2 * em[:, 0, 1]], axis=1)
        e3 = em[:, 2, 2]
        if mech:
            e, e3 = e - eth, e3 - eth6[2]
        a = np.array([p["nu13"] / p["E1"], p["nu23"] / p["E2"]])
        out = e
        for _ in range(2):                               # (the second pass: the active damage goes by the stress signs)
            aQ = np.einsum("i,nij->nj", a, clt.ply_Q(p, d4, out @ Q.T)[:, :2, :2])
            s33 = (e3 + (aQ * e[:, :2]).sum(axis=1)) / (1.0 / p["E3"] - aQ @ a)
            out = e.copy()
            out[:, :2] += s33[:, None] * a
        return out

    def ply_strain(u, d4, mech=True):
        """(M * npl, 3) the ply strains at the element centroids for the damage d4, see in_plane()."""
        e = model.centroid_strain(u)
        if dim == 3:
            return in_plane(np.einsum("mip,mpq,mjq->mij", R, e, R, optimize=True), d4, mech)
        out = np.einsum("kij,mj->mki", Tp, e).reshape(-1, 3)
        return out - eth if mech else out

    def judged(u, d4, mech=True):
        """Effective in-plane stresses where the criterion is judged: the four corners of a 10-node element (its strain
        is linear, a ply bends with its largest stress at a corner; 2026-12-25: at the centroid alone the first failure of
        a bent laminate came out up to twice too high), else the centroid."""
        if not corners:
            return clt.effective(ply_strain(u, d4, mech), p, d4)
        em = np.einsum("mip,mcpq,mjq->mcij", R, model.corner_strain(u), R, optimize=True).reshape(-1, 3, 3)
        d16 = np.repeat(d4, 4, axis=0)
        return clt.effective(in_plane(em, d16, mech), p, d16)

    def worst(fac):
        """The smallest load factor of each damage point's judged points, mode by mode."""
        return fac.reshape(M, 4, 4).min(axis=1) if corners else fac

    def material(d4, e_pt):
        """Element stiffness tensors (3-D: (M, 3, 3, 3, 3) global; 2-D: (M, 3, 3) membrane A) from the damage of its
        points and their mechanical strains (sign of the effective stress), and the thermal stresses of the free
        thermal strain (3-D: (M, 6) global Voigt; 2-D: (M, 3) resultants) - None without a temperature change."""
        sh = e_pt @ Q.T
        act = np.stack(clt.active_v(d4, sh), axis=1)                        # (P, 3): df, dm, ds
        if dim == 3:
            E1, E2, E3 = p["E1"], p["E2"], p["E3"]
            n12, n13, n23 = p["nu12"], p["nu13"], p["nu23"]
            S = np.zeros((M, 6, 6))
            S[:, 0, 0] = 1.0 / ((1 - act[:, 0]) * E1)
            S[:, 1, 1] = 1.0 / ((1 - act[:, 1]) * E2)
            S[:, 2, 2] = 1.0 / E3
            S[:, 0, 1] = S[:, 1, 0] = -n12 / E1
            S[:, 0, 2] = S[:, 2, 0] = -n13 / E1
            S[:, 1, 2] = S[:, 2, 1] = -n23 / E2
            S[:, 3, 3] = 1.0 / ((1 - act[:, 1]) * p["G23"])
            S[:, 4, 4] = 1.0 / ((1 - act[:, 2]) * p["G13"])
            S[:, 5, 5] = 1.0 / ((1 - act[:, 2]) * p["G12"])
            C6 = np.linalg.inv(S)
            Cl = voigt_to_tensor(C6)
            t = np.einsum("mls,mijkl->mijks", R, Cl)
            t = np.einsum("mkr,mijks->mijrs", R, t)
            t = np.einsum("mjq,mijrs->miqrs", R, t)
            C = np.einsum("mip,miqrs->mpqrs", R, t)
            if not thermal:
                return C, None
            sm = C6 @ eth6                                                   # (M, 6) material axes
            st_ = np.zeros((M, 3, 3))
            for a, (i, j) in enumerate(_V):
                st_[:, i, j] = st_[:, j, i] = sm[:, a]
            sg = np.einsum("mip,mij,mjq->mpq", R, st_, R)                    # global = R^T s R
            return C, np.stack([sg[:, i, j] for i, j in _V], axis=1)
        Qd = clt.ply_Q(p, d4, sh).reshape(M, npl, 3, 3)
        A = np.einsum("k,kji,mkjl,klo->mio", tp, Tp, Qd, Tp)
        if not thermal:
            return A, None
        return A, np.einsum("k,kji,mkjl,l->mi", tp, Tp, Qd, eth)

    zero = np.zeros((M * npl, 3))

    def system(d4, e_pt, lam, cure=False):
        """(K, reduced right-hand side) for this damage. The loaded stage solves for v, the displacement from the cured
        shape u0: lam f plus the thermal forces, less what u0 carries already (K u0: they balance until more damage
        comes). cure: the temperature change alone, on the supports of the curing."""
        C, Sth = material(d4, e_pt)
        K = model.assemble(C)
        if cure:
            return K, sup0.T.T @ model.assemble_force(Sth)
        fr = lam * f
        if Sth is not None:
            fr = fr + red.T.T @ (model.assemble_force(Sth) - K @ u0)
        return K, fr

    def probe(v):
        pr = job["probe"]
        vv = v[model.dof[np.asarray(pr["nodes"], np.int64)]]
        # (one direction, or one per node: the inward normals of a pressure face)
        return float((vv * np.asarray(pr["dir"], float)[..., :model.dim]).sum(axis=1).mean())

    def measure(v, lam, reac, q):
        """(load, displacement) of a curve point (the displacement from the cured shape)."""
        if red.macro:
            mac = q[red.nfree:]
            if ctl.get("ctrl") is not None:
                return reac / float(ctl["area"]), float(mac[int(ctl["ctrl"])])
            k = int(np.argmax(np.abs(ctl["N"])))
            return lam * float(ctl["N"][k]), float(mac[k])
        return (lam if load_ctrl else reac), probe(v)

    d4 = np.zeros((M * npl, 4))
    # the crack band lowers the strength everywhere, nowhere (keep), or only in the marked elements (where cracks are
    # expected - a refined zone whose elements are still above a mode's crack band)
    st = clt.CDMState(M * npl, np.repeat(np.asarray(z["cb_lower"], bool), npl) if "cb_lower" in z.files else not keep)
    curve, events = [], []
    notes = []
    K, _fr = system(d4, zero, 0.0)
    unit = (f, 0.0) if load_ctrl else (0.0 * f, 1.0)
    u1, r1, q1 = red.solve(K, *unit)
    P1, U1 = measure(u1, 1.0, r1, q1)
    if thermal:
        u0 = sup0.solve_free(*system(d4, zero, 0.0, cure=True))[0]
    crit0 = "hashin" if method == "cdm" else crit
    sb0 = sg * judged(u1, d4, mech=False)
    sa0 = judged(u0, d4) if thermal else None                      # effective stress: cured, and per driver size
    fac0 = worst(clt.first_events(sa0, sb0, p, crit0) if thermal else clt.factors(sb0, p, crit0))
    k0 = int(np.argmin(fac0.min(axis=1)))
    x_fpf = sg * float(fac0.min())
    fpf_pt = (k0 % npl, int(np.argmin(fac0[k0])), k0 // npl)
    log(f"first failure at driver {x_fpf:.6g} (point {k0}, mode {clt.MODES[fpf_pt[1]]})")
    x_user = float(job.get("x_max", 0) or 0)
    x_mech = float(clt.factors(sb0, p, crit0).min())             # first failure without the curing stress (a size)
    x_max = x_user or (np.inf if method == "discount" else 20.0 * (x_fpf if x_fpf > 1e-3 * x_mech else x_mech))
    reached = True                             # load control: equilibrium was lost, not the end of the ramp
    stopped = ""                               # why a run ended before the laminate had failed ("events")
    curve.append((0.0, 0.0, 0.0, 0.0))
    u_peak, d_peak, best = u0.copy(), d4.copy(), -np.inf
    d_inv = d4.copy()                          # the peak's damage without the viscous delay
    converged = True
    bad = []                                   # driver values whose increment did not converge
    stats = {"iterations": 0, "cutbacks": 0, "forced": 0}
    visc = float(job.get("visc", 0) or 0) if method == "cdm" else 0.0   # viscous regularisation (time: driver / x_max)
    if method == "discount":
        x, u_ref, r_ref = 0.0, np.linalg.norm(u1), r1
        # what the curing stresses do at the unmoved driver: nothing until a ply has failed
        va, ra, qa = 0.0 * u1, 0.0, 0.0 * q1
        batch, limit = float(job.get("batch", 1e-6)), int(job.get("max_events", 2000))
        collapse = float(job.get("collapse", 1e3))       # the part is in pieces once it is this many times softer
        for it in range(limit):
            if it:
                K, fth = system(d4, zero, 0.0)
                try:
                    u1, r1, q1 = red.solve(K, *unit)
                    if thermal:
                        va, ra, qa = red.solve(K, fth, 0.0)
                except RuntimeError:
                    break
                if x != 0:                         # the same driver after the failures: the load dropped / moved
                    P, U = measure(va + u1 * x, x, ra + r1 * x, qa + q1 * x)
                    curve.append((x, P, U, 0.0))
            if load_ctrl and np.linalg.norm(u1) > collapse * u_ref:
                break
            # (2026-12-25: at 1e-6 the millionth of stiffness that broken plies keep could go on: with no end of the
            # displacement given it was "loaded" up to a second, larger peak at 20,000 times the strain)
            if not load_ctrl and abs(r1) * collapse < abs(r_ref):
                break
            # the failure factors are sizes of the driver along its own direction (sg; x keeps its sign)
            live = clt.discount_open(d4)
            sb = sg * judged(u1, d4, mech=False)
            if thermal:
                fac = worst(clt.first_events(judged(u0 + va, d4), sb, p, crit, x0=sg * x, batch=batch,
                                             live=np.repeat(live, 4, axis=0) if corners else live))
            else:
                fac = worst(clt.factors(sb, p, crit))
            fac = np.where(live, fac, np.inf)
            if not np.isfinite(fac).any():
                break
            xe = max(sg * x, float(fac.min()))
            if load_ctrl and min(xe, x_max) * np.abs(ply_strain(u1, d4, mech=False)).max() > APART:
                break
            if xe > sg * x_max:
                P, U = measure(va + u1 * x_max, x_max, ra + r1 * x_max, qa + q1 * x_max)
                curve.append((x_max, P, U, 0.0))
                break
            x = sg * xe
            P, U = measure(va + u1 * x, x, ra + r1 * x, qa + q1 * x)
            if abs(P) > best:
                best, u_peak, d_peak = abs(P), u0 + va + u1 * x, d4.copy()
            hit = fac <= sg * x * (1 + batch) if x != 0 else fac <= 0.0
            curve.append((x, P, U, float(hit.sum())))
            plies_hit = sorted({int(i) % npl if dim == 2 else int(i) for i in np.nonzero(hit.any(axis=1))[0]})
            events.append((x, P, int(hit[:, 0].sum() + hit[:, 1].sum()), int(hit[:, 2].sum() + hit[:, 3].sum())))
            clt.discount(d4, hit)
            if len(events) % 25 == 0:
                log(f"  event {len(events)}: driver {x:.6g}, load {P:.6g}, {len(plies_hit)} point(s)")
        else:
            # 2026-12-25: the run ended here without a word and the largest load so far was given as the ultimate
            reached, stopped = False, "events"
            notes.append(f"Stopped after {limit} failure events: the laminate still carries load.")
        u_end = u0 + va + u1 * x
    else:
        steps = int(job.get("steps", 50))
        tol, maxit = float(job.get("tol", 1e-6)), int(job.get("maxit", 30 if load_ctrl else 60))
        drop = float(job.get("drop", 0.05))
        dtol = float(job.get("dtol", 1e-6))             # largest change of a damage variable in the last iteration
        aa_m = int(job.get("aa", 5))                    # Anderson acceleration memory (0: plain secant iterations)
        n_cut = int(job.get("cutbacks", 6))             # displacement control: a step is halved up to n_cut times
        t_ref = abs(x_max) if np.isfinite(x_max) and x_max else 1.0

        def state_of(u, d):
            """The centroid's ply strains (they and G set the softening) and, in 10-node elements, the load factor at
            which each mode starts at the worst corner (None: at the centroid)."""
            return ply_strain(u, d), worst(clt.hashin_factor(judged(u, d), p)) if corners else None

        def equilibrium(xv, v_start, cure=False, dt=0.0):
            """Secant iterations at driver xv from v_start (Anderson-accelerated) -> (ok, v, reaction, q, d).
            cure: the temperature change alone (on its own supports, the driven set free, no load); dt: the pseudo-time
            of the step (viscous regularisation)."""
            base = 0.0 if cure else u0
            vt = v_start
            mix = anderson(aa_m)
            rn, qn, vn = 0.0, np.zeros((sup0 if cure else red).nq), vt
            vs = 0.0 if cure else visc
            d = st.dv
            for _ in range(maxit):
                stats["iterations"] += 1
                e, start = state_of(base + vt, d)
                d = clt.cdm_update(st, e, p, Lc_pt, law=law, visc=vs, dt=dt, lam0=start, d4=d)
                Kt, fr = system(d, e, xv if load_ctrl else 0.0, cure)
                try:
                    if cure:
                        vn, rn, qn, _s = sup0.solve_free(Kt, fr)
                    else:
                        vn, rn, qn = red.solve(Kt, fr, 0.0 if load_ctrl else xv)
                except RuntimeError:
                    return False, vt, rn, qn, d
                size = np.linalg.norm(base + vn)
                if not np.all(np.isfinite(vn)) or size > 1e4 * max(np.linalg.norm(base + vt), 1e-12):
                    return False, vn, rn, qn, d
                if np.linalg.norm(vn - vt) <= tol * max(size, 1e-30):
                    e, start = state_of(base + vn, d)
                    d2 = clt.cdm_update(st, e, p, Lc_pt, law=law, visc=vs, dt=dt, lam0=start, d4=d)
                    if np.max(np.abs(d2 - d)) <= dtol:
                        return cure or not load_ctrl or np.abs(e).max() <= APART, vn, rn, qn, d2
                vt = mix(vt, vn)
            return False, vn, rn, qn, d

        def commit(v, d, dt=0.0, cure=False):
            e, start = state_of(v if cure else u0 + v, d)
            return clt.cdm_update(st, e, p, Lc_pt, commit=True, law=law, visc=0.0 if cure else visc, dt=dt,
                                  lam0=start, d4=d)
        if thermal:                                     # the temperature change first, no load
            ok, u0, _r, _q, d = equilibrium(0.0, u0, cure=True)
            commit(u0, d, cure=True)
            if not ok:
                converged = False
                notes.append("The temperature change alone did not converge (secant iterations).")
            if (st.dv > 0).any():
                notes.append(f"{int((st.dv > 0).any(axis=1).sum())} damage point(s) already damaged by the "
                             "temperature change alone.")
        u_peak = u0.copy()
        if load_ctrl:
            # steps of x_fpf / steps, doubled after each converged one (at most 8 x) until the first step that does not
            # converge; from then on halved at each failure down to 1e-3 x_fpf: the last converged load is the peak
            # (curing alone can fail a ply: x_fpf = 0. The load scale is then that of the laminate without it)
            x_ref = x_fpf if x_fpf > 1e-3 * x_mech else x_mech
            # review 2026-12-24: the first point is where the first mode starts - at the crack band's lowered strength
            # (clt.energy_factor) in an element larger than the band allows. The run started at the full-strength
            # first failure: where the laminate cannot carry more once the lowered strength is reached, that undamaged
            # point was reported as the ultimate. With curing stresses the start is not in proportion to the load:
            # from the unloaded part then, whenever an element would start before x_fpf
            x0 = x_fpf
            if st.lower.any():
                e1 = ply_strain(u1, d4, mech=False)
                if thermal:
                    ea = ply_strain(u0, d4)
                    if any((clt.energy_factor(ea + s * x_fpf * e1, p, Lc_pt)[st.lower] <= 1).any()
                           for s in np.linspace(0.0, 1.0, 33)):
                        x0 = 0.0
                else:
                    x0 = min(x_fpf, float(clt.energy_factor(e1, p, Lc_pt)[st.lower].min()))
            x, h = x0, x_ref / max(steps, 1)
            h0, halved = h, False
            x_lim = x_max if x_user else 1e4 * x_mech        # 0 = until failure: no early end (2026-12-21: 20 x x_fpf)
            v = u1 * x
            P, U = measure(v, x, 0.0, q1 * x)
            curve.append((x, P, U, 0.0))
            best, u_peak, d_peak, d_inv = P, u0 + v, st.dv.copy(), st.d.copy()
            while x < x_lim and h > 1e-3 * x_ref:
                h = min(h, x_lim - x) if x_user else h
                ok, vn, rn, qn, d = equilibrium(x + h, v * (x + h) / x if x > 0 else v + u1 * h, dt=h / t_ref)
                if ok:
                    x += h
                    v = vn
                    commit(v, d, h / t_ref)
                    P, U = measure(v, x, rn, qn)
                    curve.append((x, P, U, float((st.dv > 0).sum())))
                    best, u_peak, d_peak, d_inv = P, u0 + v, st.dv.copy(), st.d.copy()
                    if not halved:
                        h = min(2.0 * h, max(8.0 * h0, 0.02 * x if x > 20.0 * x_ref else 0.0))
                else:
                    h *= 0.5
                    halved = True
            reached = h <= 1e-3 * x_ref
        else:
            # displacement / strain control: steps of x_max / steps; a step that does not converge is tried again
            # from the last converged state with half the length, down to 1 / 2^cutbacks of a step; if even that
            # does not converge, the step is taken unconverged (marked) and the run goes on. Once the load has
            # fallen below 90 % of its largest value (an unstable failure behind), a step is tried only once. The
            # peak is the largest load of the converged points.
            h0 = x_max / max(steps, 1)
            h, x = h0, 0.0
            v, v_prev, h_prev = 0.0 * u1, None, h0
            best_any = -np.inf
            P = 0.0
            while abs(x) < abs(x_max) * (1 - 1e-12):
                h = h if abs(x + h) <= abs(x_max) else x_max - x
                pred = v + u1 * h if v_prev is None else v + (v - v_prev) * (h / h_prev)
                ok, vn, rn, qn, d = equilibrium(x + h, pred, dt=abs(h) / t_ref)
                post = np.isfinite(best_any) and abs(P) < 0.9 * best_any
                if not ok and not post and abs(h) > abs(h0) / 2 ** n_cut * (1 + 1e-9):
                    h *= 0.5
                    stats["cutbacks"] += 1
                    continue
                if not ok:
                    converged = False
                    bad.append(float(x + h))
                    stats["forced"] += 1
                x += h
                v_prev, v, h_prev = v, vn, h
                commit(v, d, abs(h) / t_ref)
                P, U = measure(v, 0.0, rn, qn)
                curve.append((float(x), P, U, float((st.dv > 0).sum())))
                best_any = max(best_any, abs(P))
                if ok and abs(P) > best:
                    best, u_peak, d_peak, d_inv = abs(P), u0 + v, st.dv.copy(), st.d.copy()
                log(f"  step {len(curve) - 1}: driver {x:.6g}, load {P:.6g}, damaged points {int((st.dv > 0).sum())}"
                    f"{'' if ok else ' (not converged)'} ({time.time() - t0:.1f} s)")
                # after a converged step the step grows back towards its full length; after an unconverged one the
                # next step starts at full length again
                h = h * 2.0 if ok and abs(2.0 * h) <= abs(h0) * (1 + 1e-9) else h0
                if abs(P) < drop * max(best, best_any):  # the load has fallen away after the peak: the run is over
                    break
        u_end = u0 + v
        d4 = st.dv
        kept = (st.snap & ~st.lowered).any(axis=1)
        if kept.any():
            notes.append(f"{int(kept.sum())} damage point(s) larger than the crack band allows failed at once at their "
                         "full strength: they dissipate more than G - refine the mesh there.")
        if st.lowered.any():
            notes.append(f"{int(st.lowered.any(axis=1).sum())} damage point(s) started at a lowered strength: the "
                         "element is larger than its fracture energy allows - refine the mesh there.")
        log(f"  {stats['iterations']} secant iterations, {stats['cutbacks']} step halvings, {stats['forced']} "
            "unconverged step(s) taken")
    share = 0.0
    if visc > 0 and np.isfinite(best):
        # the part of the peak load that only the viscous delay carries: the work of the internal forces on v with the
        # delayed damage, against the same with the damage the strains ask for
        e = ply_strain(u_peak, d_peak)

        def work(d):
            C, Sth = material(d, e)
            F = model.assemble(C) @ u_peak
            return float((u_peak - u0) @ (F if Sth is None else F - model.assemble_force(Sth)))
        share = 1.0 - work(d_inv) / work(d_peak)
        log(f"  viscous share of the peak load {share:.3%}")
    cv = np.array(curve, float)
    if method == "cdm" and not load_ctrl and np.isfinite(best):
        # the peak: the largest load of the converged points
        okp = np.ones(len(cv), bool)
        for xb in bad:
            okp &= ~np.isclose(cv[:, 0], xb, rtol=1e-12, atol=0.0)
        ip = int(np.flatnonzero(okp)[np.argmax(np.abs(cv[okp, 1]))])
    else:
        ip = int(np.argmax(np.abs(cv[:, 1])))
    nodes_u = lambda u: np.stack([u[model.dof[:, c]] for c in range(model.dof.shape[1])], axis=1)  # noqa: E731
    out = dict(solver="scikit-fem", curve=cv, x_fpf=x_fpf, fpf_ply=fpf_pt[0] if dim == 2 else -1,
               fpf_elem=fpf_pt[2], fpf_mode=fpf_pt[1], peak=cv[ip], d_end=d4.reshape(M, npl, 4),
               d_peak=d_peak.reshape(M, npl, 4), u_peak=nodes_u(u_peak), u_end=nodes_u(u_end), u_cure=nodes_u(u0),
               reached=reached, stopped=stopped, visc_share=share, P1=P1, U1=U1,
               events=np.array(events, float).reshape(-1, 4), converged=converged, bad=np.array(bad, float),
               lc=Lc, big=big.reshape(M, npl, 4), snap=st.snap.reshape(M, npl, 4) if method == "cdm" else
               np.zeros((M, npl, 4), bool), stats=np.array([stats["iterations"], stats["cutbacks"], stats["forced"]]),
               notes=np.array(notes + [f"scikit-fem: {M} elements, {model.N} dofs, {time.time() - t0:.1f} s"]))
    np.savez(job["out"], **out)
    log(f"scikit-fem done in {time.time() - t0:.1f} s: peak load {cv[ip, 1]:.6g}")


if __name__ == "__main__":
    main(sys.argv[1])
