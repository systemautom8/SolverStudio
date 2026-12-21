"""scikit-fem solver of the composite damage study (structural/composite_damage.py has the job format and the
algorithm; structural/clt.py the ply criteria and damage laws, shared with the exact CLT reference).

    python -m solverstudio.modules.structural.cd_skfem cd_job.json

3-D: solid laminate, P2 (quadratic tetrahedra, the mesher's own mid-side nodes) or P1; every element lies in one ply
and carries that ply's material axes. 2-D: a flat laminate as a membrane (plane-stress CLT per element: the A matrix
of the whole layup, every ply with its own damage), P1 triangles.
The damage of an element (each ply of it in 2-D) is evaluated from the strain at its centroid and kept constant over
the element; the stiffness is assembled by scikit-fem with the element's damaged tensor (4th-order tensor rotated to
global axes with the element's material axes). Linear algebra: SciPy (SuperLU).
Job extras (C6 follow-up): "softening" linear | exponential, "crack_band" lower | keep, "dT" (degC) and "cte"
[a1, a2, a3] (1 / degC): the temperature change is applied first with no load (the thermal stresses of the damaged
plies as element forces; the driven set free), then the load; "aa" (Anderson memory, 0 = plain secant),
"cutbacks" (halvings of a step that does not converge under a driven displacement), "visc" (viscous regularisation,
a fraction of the load ramp). Optional mesh array "cb_lower" (M,) bool: only these elements take the crack band's
lowered strength (the zone where the crack is expected), the others keep theirs.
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
            self.g[pos[drv]] = 1.0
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
    f_full = model.load_vector(job.get("loads", [])) if dim == 3 else np.zeros(model.N)
    f = red.T.T @ f_full
    if red.macro:
        f[red.nfree:] = float(ctl["area"]) * np.asarray(ctl["N"], float)
        if ctl.get("ctrl") is not None:
            f[red.nfree:] = 0.0
    load_ctrl = not len(red.d)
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
    lc = float(job.get("lc", 0) or 0)
    Lc = np.full(M, lc) if lc > 0 else (np.cbrt(model.size) if dim == 3 else 2.0 * np.sqrt(model.size / np.sqrt(3.0)))
    Lc_pt = np.repeat(Lc, npl)
    big = Lc_pt[:, None] > clt.snap_limit(p)[None, :]   # (P, 4) element larger than the mode's crack band allows

    def ply_strain(u, mech=True):
        """(M * npl, 3) ply strains (e11, e22, g12) in material axes: mechanical (minus the free thermal strain)."""
        e = model.centroid_strain(u)
        if dim == 3:
            em = np.einsum("mip,mpq,mjq->mij", R, e, R)
            out = np.stack([em[:, 0, 0], em[:, 1, 1], 2 * em[:, 0, 1]], axis=1)
        else:
            out = np.einsum("kij,mj->mki", Tp, e).reshape(-1, 3)
        return out - eth if mech else out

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

    def system(d4, e_pt, lam):
        """(K, reduced right-hand side lam f + the thermal forces) for this damage."""
        C, Sth = material(d4, e_pt)
        K = model.assemble(C)
        fr = lam * f
        if Sth is not None:
            fr = fr + red.T.T @ model.assemble_force(Sth)
        return K, fr

    def probe(u):
        pr = job["probe"]
        uu = u[model.dof[np.asarray(pr["nodes"], np.int64)]]
        return float((uu @ np.asarray(pr["dir"], float)[:model.dim]).mean())

    U_th = [0.0, np.zeros(3)]                                              # probe / macro strains of the thermal state

    def measure(u, lam, reac, q):
        """(load, displacement) of a curve point (the displacement from the free thermal state)."""
        if red.macro:
            mac = q[red.nfree:] - U_th[1]
            if ctl.get("ctrl") is not None:
                return reac / float(ctl["area"]), float(mac[int(ctl["ctrl"])])
            k = int(np.argmax(np.abs(ctl["N"])))
            return lam * float(ctl["N"][k]), float(mac[k])
        return (lam if load_ctrl else reac), probe(u) - U_th[0]

    d4 = np.zeros((M * npl, 4))
    r_cb = clt.crack_band_r(p, Lc_pt, keep)
    if "cb_lower" in z.files:
        # the lowered strength only in the marked elements (where cracks are expected - a refined zone whose
        # elements are still above a mode's crack band); every other element keeps its strength
        low = np.repeat(np.asarray(z["cb_lower"], bool), npl)
        r_cb = np.where(low[:, None], clt.crack_band_r(p, Lc_pt, False), 1.0)
    st = clt.CDMState(M * npl, r_cb if method == "cdm" else None)
    curve, events = [], []
    notes = []
    K, _fr = system(d4, zero, 0.0)
    u1, r1, q1 = red.solve(K, f if load_ctrl else 0.0 * f, 0.0 if load_ctrl else 1.0)
    P1, U1 = measure(u1, 1.0, r1, q1)

    def thermal_state(d4_, e_pt):
        """The free part at dT with this damage (no load: load control at 0, the driven set free)."""
        K_, fr_ = system(d4_, e_pt, 0.0)
        return red.solve_free(K_, fr_)
    if thermal:
        u_th, _r, q_th, s_th = thermal_state(d4, zero)
    else:
        u_th, q_th, s_th = 0.0 * u1, 0.0 * q1, 0.0
    e1 = ply_strain(u1, mech=False)
    crit0 = "hashin" if method == "cdm" else crit
    if thermal:
        fac0 = clt.affine_events(ply_strain(u_th) @ Q.T, e1 @ Q.T, p, crit0)
    else:
        fac0 = clt.factors(e1 @ Q.T, p, crit0)
    k0 = int(np.argmin(fac0.min(axis=1)))
    x_fpf = float(fac0.min())
    fpf_pt = (k0 % npl, int(np.argmin(fac0[k0])), k0 // npl)
    log(f"first failure at driver {x_fpf:.6g} (point {k0}, mode {clt.MODES[fpf_pt[1]]})")
    x_user = float(job.get("x_max", 0) or 0)
    x_mech = float(clt.factors(e1 @ Q.T, p, crit0).min())        # first failure without the curing stress
    x_max = x_user or (np.inf if method == "discount" else 20.0 * (x_fpf if x_fpf > 1e-3 * x_mech else x_mech))
    reached = True                             # load control: equilibrium was lost, not the end of the ramp
    curve.append((0.0, 0.0, 0.0, 0.0))
    u_peak, d_peak, best = u_th.copy(), d4.copy(), -np.inf
    converged = True
    bad = []                                   # driver values whose increment did not converge
    stats = {"iterations": 0, "cutbacks": 0, "forced": 0}
    if method == "discount":
        x, u_ref, r_ref = 0.0, np.linalg.norm(u1), r1
        U_th[0] = probe(u_th) if not red.macro else 0.0
        U_th[1] = q_th[red.nfree:].copy() if red.macro else U_th[1]
        batch = float(job.get("batch", 1e-6))
        for it in range(int(job.get("max_events", 2000))):
            if it:
                K, _fr = system(d4, zero, 0.0)
                try:
                    u1, r1, q1 = red.solve(K, f if load_ctrl else 0.0 * f, 0.0 if load_ctrl else 1.0)
                    if thermal:
                        u_th, _r, q_th, s_th = thermal_state(d4, zero)
                except RuntimeError:
                    break
                if x > 0:                          # the same driver after the failures: the load dropped / moved
                    P, U = measure(u_th + u1 * x, x, r1 * x, q_th + q1 * x)
                    curve.append((x, P, U, 0.0))
            if load_ctrl and np.linalg.norm(u1) > float(job.get("collapse", 1e3)) * u_ref:
                break
            if not load_ctrl and abs(r1) < 1e-6 * abs(r_ref):
                break
            if thermal:
                fac = clt.affine_events(ply_strain(u_th) @ Q.T, ply_strain(u1, mech=False) @ Q.T, p, crit, x0=x)
            else:
                fac = clt.factors(ply_strain(u1) @ Q.T, p, crit)
            fac = np.where(clt.discount_open(d4), fac, np.inf)
            if not np.isfinite(fac).any():
                break
            xe = max(x, float(fac.min()))
            if xe > x_max:
                P, U = measure(u_th + u1 * x_max, x_max, r1 * x_max, q_th + q1 * x_max)
                curve.append((x_max, P, U, 0.0))
                break
            x = xe
            P, U = measure(u_th + u1 * x, x, r1 * x, q_th + q1 * x)
            if abs(P) > best:
                best, u_peak, d_peak = abs(P), u_th + u1 * x, d4.copy()
            hit = fac <= x * (1 + batch) if x > 0 else fac <= 0.0
            curve.append((x, P, U, float(hit.sum())))
            plies_hit = sorted({int(i) % npl if dim == 2 else int(i) for i in np.nonzero(hit.any(axis=1))[0]})
            events.append((x, P, int(hit[:, 0].sum() + hit[:, 1].sum()), int(hit[:, 2].sum() + hit[:, 3].sum())))
            clt.discount(d4, hit)
            if len(events) % 25 == 0:
                log(f"  event {len(events)}: driver {x:.6g}, load {P:.6g}, {len(plies_hit)} point(s)")
        u_end = u_th + u1 * x
    else:
        steps = int(job.get("steps", 50))
        tol, maxit = float(job.get("tol", 1e-6)), int(job.get("maxit", 30 if load_ctrl else 60))
        drop = float(job.get("drop", 0.05))
        dtol = float(job.get("dtol", 1e-6))             # largest change of a damage variable in the last iteration
        aa_m = int(job.get("aa", 5))                    # Anderson acceleration memory (0: plain secant iterations)
        n_cut = int(job.get("cutbacks", 6))             # displacement control: a step is halved up to n_cut times
        visc = float(job.get("visc", 0) or 0)           # viscous regularisation (pseudo-time: driver / x_max)
        t_ref = abs(x_max) if np.isfinite(x_max) and x_max else 1.0

        def equilibrium(xv, u_start, stage="load", dt=0.0):
            """Secant iterations at driver xv from u_start (Anderson-accelerated) -> (ok, u, reaction, q, d).
            stage "thermal": the temperature change alone (the driven set free, no load); dt: the pseudo-time of
            the step (viscous regularisation)."""
            ut = u_start
            mix = anderson(aa_m)
            rn, qn, un = 0.0, np.zeros(red.nq), ut
            vs = visc if stage == "load" else 0.0
            d = st.dv
            for _ in range(maxit):
                stats["iterations"] += 1
                e = ply_strain(ut)
                d = clt.cdm_update(st, e, p, Lc_pt, law=law, visc=vs, dt=dt)
                lam = xv if load_ctrl and stage == "load" else 0.0
                Kt, fr = system(d, e, lam)
                try:
                    if stage == "thermal":
                        un, rn, qn, _s = red.solve_free(Kt, fr)
                    else:
                        un, rn, qn = red.solve(Kt, fr, 0.0 if load_ctrl else s_th + xv)
                except RuntimeError:
                    return False, ut, rn, qn, d
                if not np.all(np.isfinite(un)) or np.linalg.norm(un) > 1e4 * max(np.linalg.norm(ut), 1e-12):
                    return False, un, rn, qn, d
                dn = np.linalg.norm(un - ut)
                if dn <= tol * max(np.linalg.norm(un), 1e-30):
                    d2 = clt.cdm_update(st, ply_strain(un), p, Lc_pt, law=law, visc=vs, dt=dt)
                    if np.max(np.abs(d2 - d)) <= dtol:
                        return True, un, rn, qn, d2
                ut = mix(ut, un)
            return False, un, rn, qn, d

        def commit(u, dt=0.0, stage="load"):
            return clt.cdm_update(st, ply_strain(u), p, Lc_pt, commit=True, law=law,
                                  visc=visc if stage == "load" else 0.0, dt=dt)
        if thermal:                                     # the temperature change first, no load
            ok, u_th, _r, q_th, _d = equilibrium(0.0, u_th, stage="thermal")
            commit(u_th, stage="thermal")
            if not ok:
                converged = False
                notes.append("The temperature change alone did not converge (secant iterations).")
            if (st.dv > 0).any():
                notes.append(f"{int((st.dv > 0).any(axis=1).sum())} damage point(s) already damaged by the "
                             "temperature change alone.")
            if not load_ctrl:
                s_th = float(red.g[red.d] @ q_th[red.d]) / float(red.g[red.d] @ red.g[red.d])
        U_th[0] = probe(u_th) if not red.macro else 0.0
        U_th[1] = q_th[red.nfree:].copy() if red.macro else U_th[1]
        u_peak = u_th.copy()
        if load_ctrl:
            # steps of x_fpf / steps, doubled after each converged one (at most 8 x) until the first step that does not
            # converge; from then on halved at each failure down to 1e-3 x_fpf: the last converged load is the peak
            # (curing alone can fail a ply: x_fpf = 0. The load scale is then that of the laminate without it)
            x_ref = x_fpf if x_fpf > 1e-3 * x_mech else x_mech
            x, h = x_fpf, x_ref / max(steps, 1)
            h0, halved = h, False
            x_lim = x_max if x_user else 1e4 * x_mech        # 0 = until failure: no early end (2026-12-21: 20 x x_fpf)
            u = u_th + u1 * x_fpf
            P, U = measure(u, x, 0.0, q_th + q1 * x)
            curve.append((x, P, U, 0.0))
            best, u_peak, d_peak = P, u.copy(), st.dv.copy()
            while x < x_lim and h > 1e-3 * x_ref:
                h = min(h, x_lim - x) if x_user else h
                ok, un, rn, qn, d = equilibrium(x + h, u_th + (u - u_th) * (x + h) / x if x > 0 else u + u1 * h,
                                                dt=h / t_ref)
                if ok:
                    x += h
                    u = un
                    commit(u, h / t_ref)
                    P, U = measure(u, x, rn, qn)
                    curve.append((x, P, U, float((st.dv > 0).sum())))
                    best, u_peak, d_peak = P, u.copy(), st.dv.copy()
                    if not halved:
                        h = min(2.0 * h, max(8.0 * h0, 0.02 * x if x > 20.0 * x_ref else 0.0))
                else:
                    h *= 0.5
                    halved = True
            reached = h <= 1e-3 * x_ref
            u_end = u
        else:
            # displacement / strain control: steps of x_max / steps; a step that does not converge is tried again
            # from the last converged state with half the length, down to 1 / 2^cutbacks of a step; if even that
            # does not converge, the step is taken unconverged (marked) and the run goes on. Once the load has
            # fallen below 90 % of its largest value (an unstable failure behind), a step is tried only once. The
            # peak is the largest load of the converged points.
            h0 = x_max / max(steps, 1)
            h, x = h0, 0.0
            u, u_prev, h_prev = u_th.copy(), None, h0
            best_any = -np.inf
            P = 0.0
            while abs(x) < abs(x_max) * (1 - 1e-12):
                h = h if abs(x + h) <= abs(x_max) else x_max - x
                pred = u + u1 * h if u_prev is None else u + (u - u_prev) * (h / h_prev)
                ok, un, rn, qn, d = equilibrium(x + h, pred, dt=abs(h) / t_ref)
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
                u_prev, u, h_prev = u, un, h
                commit(u, abs(h) / t_ref)
                P, U = measure(u, 0.0, rn, qn)
                curve.append((float(x), P, U, float((st.dv > 0).sum())))
                best_any = max(best_any, abs(P))
                if ok and abs(P) > best:
                    best, u_peak, d_peak = abs(P), u.copy(), st.dv.copy()
                log(f"  step {len(curve) - 1}: driver {x:.6g}, load {P:.6g}, damaged points {int((st.dv > 0).sum())}"
                    f"{'' if ok else ' (not converged)'} ({time.time() - t0:.1f} s)")
                # after a converged step the step grows back towards its full length; after an unconverged one the
                # next step starts at full length again
                h = h * 2.0 if ok and abs(2.0 * h) <= abs(h0) * (1 + 1e-9) else h0
                if abs(P) < drop * max(best, best_any):  # the load has fallen away after the peak: the run is over
                    break
            u_end = u
        d4 = st.dv
        if keep and (st.snap & big).any():
            notes.append(f"{int((st.snap & big).any(axis=1).sum())} damage point(s) larger than the crack band allows "
                         "(2 E G / X^2) failed at once at their full strength: they dissipate more than G - refine "
                         "the mesh there.")
        if (st.r < 1).any():
            notes.append(f"{int((st.r < 1).any(axis=1).sum())} damage point(s) start at a lowered strength "
                         "sqrt(2 E G / Lc): the element is larger than the crack band allows - refine the mesh.")
        log(f"  {stats['iterations']} secant iterations, {stats['cutbacks']} step halvings, {stats['forced']} "
            "unconverged step(s) taken")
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
               d_peak=d_peak.reshape(M, npl, 4), u_peak=nodes_u(u_peak), u_end=nodes_u(u_end),
               reached=reached, P1=P1, U1=U1, events=np.array(events, float).reshape(-1, 4), converged=converged, bad=np.array(bad, float),
               lc=Lc, big=big.reshape(M, npl, 4), snap=st.snap.reshape(M, npl, 4) if method == "cdm" else
               np.zeros((M, npl, 4), bool), stats=np.array([stats["iterations"], stats["cutbacks"], stats["forced"]]),
               notes=np.array(notes + [f"scikit-fem: {M} elements, {model.N} dofs, {time.time() - t0:.1f} s"]))
    np.savez(job["out"], **out)
    log(f"scikit-fem done in {time.time() - t0:.1f} s: peak load {cv[ip, 1]:.6g}")


if __name__ == "__main__":
    main(sys.argv[1])
