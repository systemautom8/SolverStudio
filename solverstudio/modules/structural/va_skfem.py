"""scikit-fem solver of the vibro-acoustic study (structural/vibroacoustic.py has the formulation).

python -m solverstudio.modules.structural.va_skfem va_job.json   (SolverStudio's own process)

Structure and fluid are two sub-meshes of the one conformal mesh, P2 on quadratic tetrahedra (skfem MeshTet2 with
the mesher's own mid-side nodes). The wet coupling int q (u . n_s) is assembled on the STRUCTURE's boundary facets
(outward normal = into the fluid) with a scalar P2 test function there, then moved onto the fluid's unknowns through
the shared global node numbers. Plates: Morley triangles (non-conforming Kirchhoff plate: vertex deflections + edge
normal slopes) on the plate face's own triangles, coupled to the fluid's P2 trace through int w q. SciPy: sparse LU
(SuperLU), ARPACK (shift-and-invert on the non-symmetric pencil).
"""
from __future__ import annotations

import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla

TET10_EDGES = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))


def log(msg):
    print(msg, flush=True)


def edge_mids(tets):
    """{(a, b) sorted global corner pair: global mid-side node}."""
    d = {}
    for k, (a, b) in enumerate(TET10_EDGES):
        A, B, Mn = tets[:, a], tets[:, b], tets[:, 4 + k]
        lo, hi = np.minimum(A, B), np.maximum(A, B)
        d.update(zip(zip(lo.tolist(), hi.tolist()), Mn.tolist()))
    return d


def factor(A):
    """Sparse LU (SuperLU) of a coupled matrix -> solve(b). Symmetrically scaled to a unit diagonal and factorised in
    SuperLU's symmetric mode (minimum degree on A + A^T, diagonal pivots unless one is 1000 x smaller than its
    column): the u-p matrices are structurally symmetric but their blocks differ by many orders of magnitude, and plain
    partial pivoting then destroys the fill-reducing order (measured 2026-12-13 on the plate cavity: > 100 s -> 0.5 s,
    the same answers). One step of iterative refinement."""
    A = A.tocsc()
    d = np.abs(A.diagonal())
    d[d == 0] = 1.0
    s = 1.0 / np.sqrt(d)
    S = sps.diags(s)
    lu = spla.splu((S @ A @ S).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=1e-3,
                   options=dict(SymmetricMode=True))

    def solve(b):
        x = s * lu.solve(s * b)
        return x + s * lu.solve(s * (b - A @ x))
    return solve


class Sub:
    """P2 on some tetrahedra of the global mesh (quadratic geometry); local P2 'nodes' <-> global node ids."""

    def __init__(self, fe, X, cells, emid):
        corners = np.unique(cells[:, :4])
        cmap = -np.ones(len(X), np.int64)
        cmap[corners] = np.arange(len(corners))
        m1 = fe.MeshTet(np.ascontiguousarray(X[corners].T), np.ascontiguousarray(cmap[cells[:, :4]].T))
        e = m1.edges
        a, b = corners[e[0]], corners[e[1]]
        mids = np.array([emid[(min(x, y), max(x, y))] for x, y in zip(a.tolist(), b.tolist())], np.int64)
        m2 = fe.MeshTet2(np.ascontiguousarray(np.hstack([X[corners].T, X[mids].T])), np.ascontiguousarray(m1.t))
        if not np.array_equal(m2.edges, m1.edges):
            raise SystemExit("internal: quadratic sub-mesh edges differ from the linear ones")
        self.m1, self.m, self.cmap = m1, m2, cmap
        self.gid = np.concatenate([corners, mids])
        self.loc = -np.ones(len(X), np.int64)
        self.loc[self.gid] = np.arange(len(self.gid))
        self.fkey = {tuple(f): i for i, f in enumerate(np.sort(m1.facets, axis=0).T.tolist())}
        # the sub-mesh's element i is cells[i] (MeshTet keeps the element order)

    def facets(self, tris):
        loc = np.sort(self.cmap[np.asarray(tris)], axis=1)
        if (loc < 0).any():
            raise SystemExit("internal: a face triangle is not on this sub-mesh")
        return np.array([self.fkey[tuple(t)] for t in loc.tolist()], np.int64)

    @staticmethod
    def dofs(basis, comp=0):
        """Dof index of every local P2 node (order of gid) for one component."""
        return np.concatenate([basis.nodal_dofs[comp], basis.edge_dofs[comp]])


def main(job_path):
    import skfem as fe
    from skfem.helpers import dot, ddot, grad, sym_grad, trace, dd
    t0 = time.time()
    job = json.load(open(job_path, encoding="utf-8"))
    z = np.load(job["mesh"])
    X, tets, fluid = z["X"], z["tets"].astype(np.int64), z["fluid"].astype(bool)
    tris, tri_face = z["tris"].astype(np.int64), z["tri_face"]
    c, rf = float(job["c"]), float(job["rho_f"])
    eta = float(job["eta"])
    emid = edge_mids(tets)

    def ftris(faces):
        return tris[np.isin(tri_face, list(faces))]

    def face_gids(faces):
        t = ftris(faces)
        ms = [emid[(min(a, b), max(a, b))] for t_ in t.tolist() for a, b in ((t_[0], t_[1]), (t_[1], t_[2]),
                                                                              (t_[2], t_[0]))]
        return np.unique(np.concatenate([t.ravel(), np.array(ms, np.int64)]))

    has_solid = bool((~fluid).any())
    F = Sub(fe, X, tets[fluid], emid)
    ef = fe.ElementTetP2()
    bf = fe.Basis(F.m, ef)
    fdof = Sub.dofs(bf)                   # fluid dof of each local node
    fdof_g = -np.ones(len(X), np.int64)
    fdof_g[F.gid] = fdof
    nf = bf.N

    @fe.BilinearForm
    def lap(u, v, w):
        return dot(grad(u), grad(v))

    @fe.BilinearForm
    def mass(u, v, w):
        return u * v

    @fe.LinearForm
    def one(v, w):
        return v
    H = lap.assemble(bf) / rf
    Q = mass.assemble(bf) / (rf * c * c)
    absf = job["absorbing"] + job["radiation"]
    B = sps.csr_matrix((nf, nf))
    G = sps.csr_matrix((nf, nf))
    if absf:
        B = mass.assemble(fe.FacetBasis(F.m, ef, facets=F.facets(ftris(absf)))) / (rf * c)
    if job["radiation"]:
        ctr = np.asarray(job["center"], float)

        @fe.BilinearForm
        def rad(u, v, w):
            R = np.sqrt((w.x[0] - ctr[0]) ** 2 + (w.x[1] - ctr[1]) ** 2 + (w.x[2] - ctr[2]) ** 2)
            return u * v / R
        G = rad.assemble(fe.FacetBasis(F.m, ef, facets=F.facets(ftris(job["radiation"])))) / rf
    log(f"scikit-fem: fluid {len(F.m.t.T)} tetrahedra, {nf} pressure dofs ({time.time() - t0:.1f} s)")

    # ---------------------------------------------------------------- structure (solid bodies)
    ns = 0
    Ks = Ms = Cs = None
    if has_solid:
        S = Sub(fe, X, tets[~fluid], emid)
        ev = fe.ElementVector(fe.ElementTetP2())
        bs = fe.Basis(S.m, ev)
        b0 = bs.with_element(fe.ElementTetP0())
        E, nu, rho = z["E"][~fluid], z["nu"][~fluid], z["rho"][~fluid]
        lam = E * nu / ((1 + nu) * (1 - 2 * nu))
        mu = E / (2 * (1 + nu))

        @fe.BilinearForm
        def elast(u, v, w):
            eu, evv = sym_grad(u), sym_grad(v)
            return 2.0 * w["mu"] * ddot(eu, evv) + w["lam"] * trace(eu) * trace(evv)

        @fe.BilinearForm
        def vmass(u, v, w):
            return w["rho"] * dot(u, v)
        Ks = elast.assemble(bs, mu=b0.interpolate(mu), lam=b0.interpolate(lam))
        Ms = vmass.assemble(bs, rho=b0.interpolate(rho))
        ns = bs.N
        sdof = [Sub.dofs(bs, k) for k in range(3)]
        sdof_g = -np.ones((3, len(X)), np.int64)
        for k in range(3):
            sdof_g[k, S.gid] = sdof[k]
        Cs = sps.csr_matrix((nf, ns))
        if job["wet"]:
            wf = S.facets(ftris(job["wet"]))
            fbu = fe.FacetBasis(S.m, ev, facets=wf)
            fbq = fe.FacetBasis(S.m, fe.ElementTetP2(), facets=wf)

            @fe.BilinearForm
            def coup(u, q, w):
                return dot(u, w.n) * q
            Cq = coup.assemble(fbu, fbq).tocoo()            # rows: scalar test on the solid side
            qg = np.empty(fbq.N, np.int64)
            qg[Sub.dofs(fbq)] = S.gid                        # solid-side scalar dof -> global node
            rows = fdof_g[qg[Cq.row]]
            keep = np.abs(Cq.data) > 1e-10 * np.abs(Cq.data).max()
            if (rows[keep] < 0).any():
                raise SystemExit("internal: a wet node is not a fluid node")
            Cs = sps.csr_matrix((Cq.data[keep], (rows[keep], Cq.col[keep])), shape=(nf, ns))
        log(f"scikit-fem: structure {len(S.m.t.T)} tetrahedra, {ns} displacement dofs; wet faces {job['wet']}")

    # ---------------------------------------------------------------- plates (Morley)
    plates = []
    for ip, p in enumerate(job["plates"]):
        t3 = ftris(p["faces"])
        n = np.asarray(p["n"], float)
        o = X[t3].reshape(-1, 3).mean(0)
        e1 = np.cross(n, [1.0, 0, 0]) if abs(n[0]) < 0.9 else np.cross(n, [0, 1.0, 0])
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(n, e1)
        vg = np.unique(t3)
        vmap = -np.ones(len(X), np.int64)
        vmap[vg] = np.arange(len(vg))
        p2 = np.stack([(X[vg] - o) @ e1, (X[vg] - o) @ e2])
        tl = vmap[t3]
        a, b_, cc = p2[:, tl[:, 0]], p2[:, tl[:, 1]], p2[:, tl[:, 2]]
        neg = (b_[0] - a[0]) * (cc[1] - a[1]) - (b_[1] - a[1]) * (cc[0] - a[0]) < 0
        tl[neg] = tl[neg][:, [0, 2, 1]]
        mt = fe.MeshTri(np.ascontiguousarray(p2), np.ascontiguousarray(tl.T))
        mtc = mt
        nref = int(p.get("refine", 1))
        mf = mt.refined(nref) if nref > 0 else mt          # the plate's own finer triangles (nested in the face's)
        bw = fe.Basis(mf, fe.ElementTriMorley())
        bqf = fe.Basis(mf, fe.ElementTriP2())
        D = p["E"] * p["t"] ** 3 / (12 * (1 - p["nu"] ** 2))
        pnu = p["nu"]

        @fe.BilinearForm
        def bend(u, v, w, D=D, pnu=pnu):
            return D * ((1 - pnu) * ddot(dd(u), dd(v)) + pnu * trace(dd(u)) * trace(dd(v)))
        Kp = bend.assemble(bw)
        Mp = (p["rho"] * p["t"]) * mass.assemble(bw)
        Cpf = mass.assemble(bw, bqf)                       # rows: P2 on the plate's fine triangles
        # the fluid's P2 trace on a face triangle is a quadratic, exactly a P2 function on the nested fine triangles:
        # interpolation matrix fine P2 dof <- the 6 fluid dofs of the face triangle containing it
        xq = bqf.doflocs
        el = mt.element_finder()(xq[0], xq[1])
        T = mt.t[:, el]
        Pc = mt.p
        A_ = np.stack([Pc[:, T[1]] - Pc[:, T[0]], Pc[:, T[2]] - Pc[:, T[0]]], axis=-1).transpose(1, 0, 2)
        l12 = np.linalg.solve(A_, (xq - Pc[:, T[0]]).T[..., None])[..., 0]
        lam3 = np.stack([1 - l12.sum(1), l12[:, 0], l12[:, 1]], axis=1)
        vals = np.stack([lam3[:, 0] * (2 * lam3[:, 0] - 1), lam3[:, 1] * (2 * lam3[:, 1] - 1),
                         lam3[:, 2] * (2 * lam3[:, 2] - 1), 4 * lam3[:, 0] * lam3[:, 1], 4 * lam3[:, 1] * lam3[:, 2],
                         4 * lam3[:, 2] * lam3[:, 0]], axis=1)
        cg = vg[T]                                          # (3, n) global corners of the containing face triangle
        mg = np.array([[emid[(min(a_, b2), max(a_, b2))] for a_, b2 in zip(cg[i].tolist(), cg[(i + 1) % 3].tolist())]
                       for i in range(3)])
        nodes6 = np.vstack([cg, mg]).T                      # (n, 6): corners 0 1 2, mids 01 12 20
        Iq = sps.csr_matrix((vals.ravel(), (np.repeat(np.arange(len(el)), 6), fdof_g[nodes6].ravel())),
                            shape=(bqf.N, nf))
        Iq.data[np.abs(Iq.data) < 1e-14] = 0.0
        Iq.eliminate_zeros()
        Cp = (Iq.T @ Cpf).tocsr()
        mt = mf
        bfac = mt.boundary_facets()
        bver = np.unique(mt.facets[:, bfac])
        fixd = list(bw.nodal_dofs[0][bver])
        if p["edge"] == "clamped":
            fixd += list(bw.facet_dofs[0][bfac])
        plates.append(dict(K=Kp, M=Mp, C=Cp, N=bw.N, fix=np.array(fixd, np.int64), bw=bw, vg=vg, vmap=vmap,
                           mt=mtc, n=n, one=one.assemble(bw)))
        log(f"scikit-fem: plate {ip + 1}: {mt.t.shape[1]} Morley triangles, D = {D:.6g} N m")

    # ---------------------------------------------------------------- global matrices [u, w..., p]
    nw = [pl["N"] for pl in plates]
    off_w = np.cumsum([ns] + nw)[:-1] if plates else []
    off_p = ns + sum(nw)
    ntot = off_p + nf
    blocks_K = [[None] * (2 + len(plates)) for _ in range(2 + len(plates))]
    blocks_M = [[None] * (2 + len(plates)) for _ in range(2 + len(plates))]
    blocks_S = [[None] * (2 + len(plates)) for _ in range(2 + len(plates))]     # structural stiffness (loss)
    Z0 = sps.csr_matrix((max(ns, 0), max(ns, 0)))
    blocks_K[0][0], blocks_M[0][0], blocks_S[0][0] = (Ks, Ms, Ks) if has_solid else (Z0, Z0, Z0)
    if has_solid:
        blocks_K[0][-1] = Cs.T
        blocks_M[-1][0] = -Cs
    else:
        blocks_K[0][-1] = sps.csr_matrix((0, nf))
    for i, pl in enumerate(plates):
        blocks_K[1 + i][1 + i] = pl["K"]
        blocks_S[1 + i][1 + i] = pl["K"]
        blocks_M[1 + i][1 + i] = pl["M"]
        blocks_K[1 + i][-1] = pl["C"].T
        blocks_M[-1][1 + i] = -pl["C"]
    blocks_K[-1][-1] = (H + G).tocsr()
    blocks_M[-1][-1] = Q
    blocks_S[-1][-1] = sps.csr_matrix((nf, nf))
    if not has_solid:
        blocks_K = [row[1:] for row in blocks_K[1:]]
        blocks_M = [row[1:] for row in blocks_M[1:]]
        blocks_S = [row[1:] for row in blocks_S[1:]]
    Kg = sps.bmat(blocks_K, format="csr")
    Mg = sps.bmat(blocks_M, format="csr")
    Sg = sps.bmat(blocks_S, format="csr")
    Bg = sps.bmat([[sps.csr_matrix((off_p, off_p)), None], [None, B]], format="csr") if off_p else B.tocsr()
    if Kg.shape != (ntot, ntot):
        raise SystemExit(f"internal: global size {Kg.shape} != {ntot}")

    # ---------------------------------------------------------------- held dofs and loads
    held = []
    for fx in job["fix"]:
        g = face_gids(fx["faces"])
        for k in fx["comps"]:
            d = sdof_g[k, g]
            held.append(d[d >= 0])
    for i, pl in enumerate(plates):
        held.append(off_w[i] + pl["fix"])
    if job["open"]:
        d = fdof_g[face_gids(job["open"])]
        held.append(off_p + d[d >= 0])
    held = np.unique(np.concatenate(held)) if held else np.zeros(0, np.int64)
    free = np.setdiff1d(np.arange(ntot), held)
    # unknowns in a node order (displacement and pressure of one node side by side, nodes in Cuthill-McKee order of
    # the mesh graph): SuperLU's minimum-degree ordering then factorises far faster than with scikit-fem's
    # vertices-then-edges numbering (measured 2026-12-13 on a 7467-dof radiation model: 39 s -> 9 s, same fill;
    # reverse Cuthill-McKee 16 s, Morton order 25 s)
    from scipy.sparse.csgraph import reverse_cuthill_mckee
    rr = np.repeat(tets, 10, axis=1).ravel()
    cc_ = np.tile(tets, (1, 10)).ravel()
    rank = np.empty(len(X), np.int64)
    rank[reverse_cuthill_mckee(sps.csr_matrix((np.ones(len(rr), np.int8), (rr, cc_)), shape=(len(X), len(X))),
                               symmetric_mode=True)[::-1]] = np.arange(len(X))
    key = np.full(ntot, np.inf)
    key[off_p + fdof] = 4.0 * rank[F.gid] + 3
    if has_solid:
        for k in range(3):
            key[sdof[k]] = 4.0 * rank[S.gid] + k
    from scipy.spatial import cKDTree
    for i, pl in enumerate(plates):
        # a plate unknown goes next to the face node nearest to it (between that node's displacement and pressure)
        mc, vg_ = pl["mt"], pl["vg"]
        a_, b_ = mc.facets
        mg = np.array([emid[(min(x1, y1), max(x1, y1))] for x1, y1 in zip(vg_[a_].tolist(), vg_[b_].tolist())])
        pos = np.hstack([mc.p, 0.5 * (mc.p[:, a_] + mc.p[:, b_])]).T
        near = np.concatenate([vg_, mg])[cKDTree(pos).query(pl["bw"].doflocs.T)[1]]
        key[off_w[i]:off_w[i] + nw[i]] = 4.0 * rank[near] + 2.5 + 0.5 * np.arange(nw[i]) / nw[i]
    free = free[np.argsort(key[free], kind="stable")]

    Fs = np.zeros(ntot)
    vsrc = []
    for ld in job["loads"]:
        if ld["kind"] == "velocity":
            fv = one.assemble(fe.FacetBasis(F.m, ef, facets=F.facets(ftris(ld["faces"]))))
            vsrc.append((ld["v"], fv))
        elif ld["kind"] == "plate":
            Fs[off_w[ld["plate"]]:off_w[ld["plate"]] + nw[ld["plate"]]] += ld["q"] * plates[ld["plate"]]["one"]
        elif ld["kind"] in ("traction", "pressure"):
            fbv = fe.FacetBasis(S.m, ev, facets=S.facets(ftris(ld["faces"])))
            if ld["kind"] == "traction":
                tv = np.asarray(ld["t"], float)

                @fe.LinearForm
                def trac(v, w, tv=tv):
                    return tv[0] * v[0] + tv[1] * v[1] + tv[2] * v[2]
            else:
                pv = float(ld["p"])

                @fe.LinearForm
                def trac(v, w, pv=pv):
                    return -pv * dot(w.n, v)
            Fs[:ns] += trac.assemble(fbv)

    # probes
    def u_at(x, gnode):
        """Complex displacement (3,) at a global node."""
        if job["probe_kind"] == "solid":
            return np.array([x[sdof_g[k, gnode]] for k in range(3)])
        i = job["probe_plate"]
        pl = plates[i]
        return x[off_w[i] + pl["bw"].nodal_dofs[0][pl["vmap"][gnode]]] * pl["n"]

    bprobe = fe.Basis(F.m1, ef)                    # same dof numbering as bf (same topology), linear geometry
    Pp = bprobe.probes(np.asarray(job["probe_p"], float).reshape(3, 1)) if job["freqs"] else None
    ring = np.asarray(job["ring"], float).reshape(-1, 3)
    Pr = bprobe.probes(ring.T.copy()) if len(ring) else None

    def fields(x):
        """(N, 3) displacement, (N,) pressure (complex) at every mesh node."""
        U = np.zeros((len(X), 3), complex)
        if has_solid:
            for k in range(3):
                U[S.gid, k] = x[sdof[k]]
        for i, pl in enumerate(plates):
            wv = x[off_w[i] + pl["bw"].nodal_dofs[0]][:len(pl["vg"])]     # the face's corners come first
            U[pl["vg"]] = np.outer(wv, pl["n"])
            mt = pl["mt"]
            a, b = mt.facets
            mids = [emid[(min(x1, y1), max(x1, y1))] for x1, y1 in zip(pl["vg"][a].tolist(), pl["vg"][b].tolist())]
            U[mids] = np.outer(0.5 * (wv[a] + wv[b]), pl["n"])
        Pn = np.zeros(len(X), complex)
        Pn[F.gid] = x[off_p + fdof]
        return U, Pn

    out = {"solver": np.array("scikit-fem P2 u-p" + (" + Morley plate" if plates else ""))}
    notes = []
    # ---------------------------------------------------------------- coupled modes
    nm = int(job["n_modes"])
    if nm > 0:
        t1 = time.time()
        Kr, Mr = Kg[free][:, free].tocsc(), Mg[free][:, free].tocsc()
        sig = -(2 * np.pi) ** 2
        lu_solve = factor(Kr - sig * Mr)
        log(f"scikit-fem: modes: {Kr.shape[0]} unknowns factorised ({time.time() - t1:.1f} s)")
        op = spla.LinearOperator(Kr.shape, matvec=lambda v: lu_solve(Mr @ v), dtype=float)
        k = min(nm + 8, Kr.shape[0] - 2)
        mu_, V = spla.eigs(op, k=k, which="LM", tol=1e-12, maxiter=20000)
        lam_ = sig + 1.0 / mu_
        ok = (np.abs(lam_.imag) < 1e-6 * np.abs(lam_.real).max()) & (lam_.real > 1e-8 * np.abs(lam_.real).max())
        o = np.argsort(lam_.real[ok])[:nm]
        lam_, V = lam_.real[ok][o], V[:, ok][:, o]
        fr = np.sqrt(lam_) / (2 * np.pi)
        mu_list, mp_list = [], []
        for j in range(len(fr)):
            v = V[:, j]
            v = v * np.exp(-1j * np.angle(v[np.argmax(np.abs(v))]))
            x = np.zeros(ntot, complex)
            x[free] = v
            U, Pn = fields(x)
            su = np.abs(U.real).max() or 1.0
            mu_list.append((U.real / su).astype(np.float32))
            mp_list.append((Pn.real / (np.abs(Pn.real).max() or 1.0)).astype(np.float32))
        out.update(va_mf=fr, va_mu=np.array(mu_list), va_mp=np.array(mp_list))
        notes.append(f"scikit-fem: {len(fr)} coupled modes by shift-and-invert ARPACK on the non-symmetric u-p pencil "
                     f"({time.time() - t1:.1f} s); the zero-frequency uniform-pressure solution is skipped.")
        log(f"scikit-fem: coupled modes {np.round(fr, 4).tolist()} Hz")

    # ---------------------------------------------------------------- frequency sweep
    freqs = np.asarray(job["freqs"], float)
    if len(freqs):
        ups, pps, pw, fsrc, rings, uf, pf = [], [], [], [], [], [], []
        Kf, Sf, Mf, Bf = (A[free][:, free] for A in (Kg, Sg, Mg, Bg))
        log(f"sweep: {Kf.shape[0]} unknowns, {Kf.nnz} non-zeros in K, {(Kf + Mf + Bf).nnz} in the system")
        for f in freqs:
            w = 2 * np.pi * f
            A = (Kf + 1j * eta * Sf - w * w * Mf + 1j * w * Bf).tocsc()
            rhs = Fs.astype(complex)
            for v0, fv in vsrc:
                rhs[off_p:] += 1j * w * v0 * fv
            x = np.zeros(ntot, complex)
            x[free] = factor(A)(rhs[free])
            p = x[off_p:]
            if job["probe_u"] is not None:
                ups.append(u_at(x, int(job["probe_u"])))
            pps.append(complex((Pp @ p)[0]))
            pw.append(0.5 * float(np.real(np.conj(p) @ (B @ p))))
            fsrc.append([complex(fv @ p) for _v0, fv in vsrc])
            if Pr is not None:
                rings.append(Pr @ p)
            U, Pn = fields(x)
            uf.append(U.real.astype(np.float32))
            pf.append(np.abs(Pn).astype(np.float32))
            log(f"scikit-fem: {f:g} Hz  |p| probe {abs(pps[-1]):.6g} Pa")
        out.update(va_f=freqs, va_up=np.array(ups, complex).reshape(-1, 3), va_pp=np.array(pps),
                   va_power=np.array(pw), va_fsrc=np.array(fsrc, complex).reshape(len(freqs), -1),
                   va_ring=np.array(rings, complex).reshape(len(freqs), -1),
                   va_ring_ang=np.asarray(job["ring_ang"], float), va_ufield=np.array(uf), va_pfield=np.array(pf))
    out["notes"] = np.array(notes + [f"scikit-fem: {ntot} unknowns, {time.time() - t0:.1f} s"])
    np.savez_compressed(job["out"], **out)
    log(f"scikit-fem: done in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main(sys.argv[1])
