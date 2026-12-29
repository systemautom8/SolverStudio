"""scikit-fem piezoelectric / pyroelectric solver (static): P2 displacement + P2 electric potential.

    [ K_uu   K_up ] [u]     [ f + f_thermal ]
    [ K_up^T -K_pp] [p]  =  [   -f_pyro     ]
Tensors come from structural.piezo.tensors (study.piezo_t). Called from run_skfem for study type "piezo".
"""
from __future__ import annotations

import numpy as np


def run(st, mesh, out):
    import scipy.sparse as sp
    import scipy.sparse.linalg as spla
    import skfem as fe
    from skfem.helpers import grad, sym_grad, dot
    P = mesh.nodes
    corners = np.unique(mesh.tets[:, :4].ravel())
    cmap = -np.ones(len(P), np.int64)
    cmap[corners] = np.arange(len(corners))
    m = fe.MeshTet(P[corners].T.copy(), cmap[mesh.tets[:, :4]].T.copy())
    fkey = {tuple(c): i for i, c in enumerate(np.sort(m.facets, axis=0).T)}

    def facets_of(faces):
        tris = np.sort(cmap[mesh.face_tris(faces)], axis=1)
        return np.array([fkey[tuple(t)] for t in tris], np.int64)
    ekey = {tuple(sorted(e)): i for i, e in enumerate(m.edges.T)}
    mids = []
    if mesh.quadratic:
        from ...core.mesher import TET10_EDGES
        for k, (a, b) in enumerate(TET10_EDGES):
            for ca, cb, mn in zip(cmap[mesh.tets[:, a]], cmap[mesh.tets[:, b]], mesh.tets[:, 4 + k]):
                mids.append((mn, ekey[tuple(sorted((ca, cb)))]))
    mids = np.unique(np.array(mids, np.int64).reshape(-1, 2), axis=0)
    from .run_skfem import curved
    m = curved(m, P, corners, mids)
    T = st.piezo_t
    C, E3, KP = np.array(T["C"]), np.array(T["e"]), np.array(T["kappa"])
    S0, D0 = np.array(T["s0"]), np.array(T["d0"])
    eu = fe.ElementVector(fe.ElementTetP2())
    bu = fe.Basis(m, eu)
    bp = bu.with_element(fe.ElementTetP2())

    @fe.BilinearForm
    def kuu(u, v, w):
        a, b = sym_grad(u), sym_grad(v)
        return sum(C[i, j, k, l] * a[k, l] * b[i, j] for i in range(3) for j in range(3) for k in range(3)
                   for l in range(3) if C[i, j, k, l] != 0)

    @fe.BilinearForm
    def kup(p, v, w):                       # trial = potential, test = displacement:  e_kij d_k(phi) eps_ij(v)
        g, b = grad(p), sym_grad(v)
        return sum(E3[k, i, j] * g[k] * b[i, j] for k in range(3) for i in range(3) for j in range(3) if E3[k, i, j] != 0)

    @fe.BilinearForm
    def kpp(p, q, w):
        g, h = grad(p), grad(q)
        return sum(KP[k, l] * g[k] * h[l] for k in range(3) for l in range(3) if KP[k, l] != 0)

    @fe.LinearForm
    def fth(v, w):
        b = sym_grad(v)
        return sum(S0[i, j] * b[i, j] for i in range(3) for j in range(3) if S0[i, j] != 0)

    @fe.LinearForm
    def fpy(q, w):
        g = grad(q)
        return sum(D0[k] * g[k] for k in range(3) if D0[k] != 0) + 0.0 * q

    Kuu, Kpp = kuu.assemble(bu), kpp.assemble(bp)
    Kup = kup.assemble(bp, bu)                                  # rows: displacement dofs, cols: potential dofs
    nu_, np_ = bu.N, bp.N
    f = fth.assemble(bu)
    g = -fpy.assemble(bp)
    for ld in st.loads:
        if ld.kind == "voltage":
            continue
        fb = fe.FacetBasis(m, eu, facets=facets_of(ld.faces))
        if ld.kind == "force":
            d = np.asarray(ld.direction, float)
            tr = d / np.linalg.norm(d) * ld.value / float(np.sum(fb.dx))

            @fe.LinearForm
            def trac(v, w, tr=tr):
                return tr[0] * v[0] + tr[1] * v[1] + tr[2] * v[2]
            f += trac.assemble(fb)
        elif ld.kind == "pressure":
            @fe.LinearForm
            def pres(v, w, p=ld.value):
                return -p * dot(w.n, v)
            f += pres.assemble(fb)
        else:
            raise SystemExit(f"piezo study: load {ld.kind} is not supported")
    Du = []
    for fx in st.fixtures:
        dofs = bu.get_dofs(facets=facets_of(fx.faces))
        if fx.kind == "fixed":
            Du.append(dofs.all())
        else:
            if fx.kind == "roller":
                from .common import roller_axis
                ax = roller_axis(mesh, fx.faces)
            else:
                ax = "xyz".index(fx.kind[-1])
            Du.append(dofs.all(f"u^{ax + 1}"))
    Du = np.unique(np.concatenate(Du)) if Du else np.array([], np.int64)
    x = np.zeros(nu_ + np_)
    Dp, groups = [], []
    for ld in st.loads:
        if ld.kind == "voltage":
            dofs = bp.get_dofs(facets=facets_of(ld.faces)).all()
            x[nu_ + dofs] = ld.value
            Dp.append(dofs)
            groups.append(dofs)
    Dp = np.unique(np.concatenate(Dp)) if Dp else np.array([], np.int64)
    A = sp.bmat([[Kuu, Kup], [Kup.T, -Kpp]], format="csr")
    rhs = np.concatenate([f, g])
    D = np.concatenate([Du, nu_ + Dp])
    free = np.setdiff1d(np.arange(nu_ + np_), D)
    x[free] = spla.spsolve(A[free][:, free].tocsc(), rhs[free] - A[free][:, D] @ x[D])
    r = A @ x - rhs
    # the electric row's residual summed over an electrode is the integral of D . n_out there; the free charge on the
    # electrode is minus that (review 2026-12-24: a capacitor's electrode at +V reported -C V)
    charges = [-float(r[nu_ + d].sum()) * 1e-3 for d in groups]          # mC -> C, per voltage electrode

    def to_nodes(basis, vec, comps):
        res = np.zeros((len(P), comps))
        for c in range(comps):
            res[corners, c] = vec[basis.nodal_dofs[c]]
            if len(mids):
                res[mids[:, 0], c] = vec[basis.edge_dofs[c][mids[:, 1]]]
        return res if comps > 1 else res[:, 0]
    R = np.zeros(3)
    for c in range(3):
        allc = np.concatenate([bu.nodal_dofs[c], bu.edge_dofs[c]])
        R[c] = r[np.intersect1d(allc, Du)].sum()
    np.savez_compressed(out, solver="scikit-fem P2 (u, phi)", nodes=P, disp=to_nodes(bu, x[:nu_], 3),
                        temp=to_nodes(bp, x[nu_:], 1), reaction=R, charges=np.array(charges))
