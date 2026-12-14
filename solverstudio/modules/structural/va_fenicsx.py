"""FEniCSx solver of the vibro-acoustic study (structural/vibroacoustic.py has the formulation). Self-contained (no
SolverStudio imports): runs with the Python of the Windows solver pack (DOLFINx 0.11, forms compiled by the pack's
GCC through ss_jit.py; SciPy does the linear algebra).

    python va_fenicsx.py va_job.json

ONE mesh (P2 geometry) with cell tags solid / fluid; displacement and pressure are P2 fields on the whole mesh whose
forms are integrated over their own cells only, and the unknowns kept are the dofs of those cells. The wet interface
is found from the tags (interior facets between a solid and a fluid cell) and the coupling is the interior-facet
integral  q (u . n_s) dS  with n_s = chi('+') n('+') + chi('-') n('-')  (chi = 1 in solid cells: the normal out of
the solid whichever side DOLFINx calls '+'). Plates: continuous P2 deflection with interior penalty (C0-IP Kirchhoff
plate: Engel et al. 2002 / Brenner), on their own 2-D mesh, coupled to the fluid's P2 trace dof by dof.
"""
import json
import os
import sys
import time

import numpy as np


def log(msg):
    print(msg, flush=True)


def factor(A):
    """Sparse LU (SuperLU) of a coupled matrix -> solve(b). Symmetrically scaled to a unit diagonal and factorised in
    SuperLU's symmetric mode (minimum degree on A + A^T, diagonal pivots unless one is 1000 x smaller than its
    column): the u-p matrices are structurally symmetric but their blocks differ by many orders of magnitude, and plain
    partial pivoting then destroys the fill-reducing order (measured 2026-12-13 on the plate cavity: > 100 s -> 0.5 s,
    the same answers). One step of iterative refinement."""
    import scipy.sparse as _sps
    import scipy.sparse.linalg as _spla
    A = A.tocsc()
    d = np.abs(A.diagonal())
    d[d == 0] = 1.0
    s = 1.0 / np.sqrt(d)
    S = _sps.diags(s)
    lu = _spla.splu((S @ A @ S).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=1e-3,
                   options=dict(SymmetricMode=True))

    def solve(b):
        x = s * lu.solve(s * b)
        return x + s * lu.solve(s * (b - A @ x))
    return solve


def main(job_path):
    here = os.path.dirname(os.path.abspath(__file__))
    if here not in sys.path:
        sys.path.insert(0, here)
    if sys.platform == "win32":
        import ss_jit
        ss_jit.install()
    from mpi4py import MPI
    import basix.ufl
    import ufl
    import dolfinx
    from dolfinx import fem, mesh as dmesh, cpp, geometry
    import scipy.sparse as sps
    import scipy.sparse.linalg as spla
    from scipy.spatial import cKDTree

    t0 = time.time()
    job = json.load(open(job_path, encoding="utf-8"))
    z = np.load(job["mesh"])
    X, tets, fluid_in = z["X"], z["tets"].astype(np.int64), z["fluid"].astype(bool)
    tris, tri_face = z["tris"].astype(np.int64), z["tri_face"]
    c, rf, eta = float(job["c"]), float(job["rho_f"]), float(job["eta"])
    L = float(np.linalg.norm(X.max(0) - X.min(0)))

    perm = cpp.io.perm_vtk(dmesh.CellType.tetrahedron, 10)
    msh = dmesh.create_mesh(MPI.COMM_SELF, tets[:, perm], basix.ufl.element("Lagrange", "tetrahedron", 2, shape=(3,)),
                            X)
    tdim = 3
    ncell = msh.topology.index_map(tdim).size_local
    orig = np.asarray(msh.topology.original_cell_index)[:ncell]
    is_fl = fluid_in[orig]
    ct = dmesh.meshtags(msh, tdim, np.arange(ncell, dtype=np.int32), np.where(is_fl, 2, 1).astype(np.int32))
    dx = ufl.Measure("dx", domain=msh, subdomain_data=ct)

    V0 = fem.functionspace(msh, ("DG", 0))

    def dg0(vals_input_order):
        fn = fem.Function(V0)
        cd = np.asarray(V0.dofmap.list).reshape(-1)[:ncell]
        fn.x.array[cd] = np.asarray(vals_input_order, float)[orig]
        return fn
    chi = dg0((~fluid_in).astype(float))

    # ---- facets: exterior ones tagged with our CAD face ids; interior wet ones from the cell tags
    msh.topology.create_connectivity(tdim - 1, tdim)
    bfac = dmesh.exterior_facet_indices(msh.topology)
    f2v = dmesh.entities_to_geometry(msh, tdim - 1, bfac)[:, :3]
    fc = msh.geometry.x[f2v].mean(axis=1)
    d, idx = cKDTree(X[tris].mean(axis=1)).query(fc)
    if d.max() > 1e-6 * L:
        raise SystemExit(f"facet/face matching failed (max distance {d.max():.3g})")
    ftags = dmesh.meshtags(msh, tdim - 1, bfac.astype(np.int32), tri_face[idx].astype(np.int32))
    ds = ufl.Measure("ds", domain=msh, subdomain_data=ftags)
    f2c = msh.topology.connectivity(tdim - 1, tdim)
    offs, arr = np.asarray(f2c.offsets), np.asarray(f2c.array)
    two = np.nonzero(np.diff(offs) == 2)[0]
    ca, cb = arr[offs[two]], arr[offs[two] + 1]
    wetf = two[is_fl[ca] != is_fl[cb]].astype(np.int32)
    # the wet facets carry their CAD face ids too (loads / supports may sit on a wet face of the structure)
    wcad = np.full(len(wetf), 10, np.int32)
    if len(wetf):
        w2v = dmesh.entities_to_geometry(msh, tdim - 1, wetf)[:, :3]
        dw, iw = cKDTree(X[tris].mean(axis=1)).query(msh.geometry.x[w2v].mean(axis=1))
        if dw.max() > 1e-6 * L:
            raise SystemExit(f"wet facet / face matching failed (max distance {dw.max():.3g})")
        wcad = tri_face[iw].astype(np.int32)
    order = np.argsort(wetf)
    itags = dmesh.meshtags(msh, tdim - 1, wetf[order], wcad[order])
    dS = ufl.Measure("dS", domain=msh, subdomain_data=itags)
    wet_ids = sorted({int(x) for x in wcad})

    def dsum(faces):
        faces = [int(f) for f in faces]
        return sum((ds(f) for f in faces[1:]), ds(faces[0]))

    def dSsum(faces):
        faces = [int(f) for f in faces]
        return sum((dS(f) for f in faces[1:]), dS(faces[0]))

    def facets_of(faces):
        return np.concatenate([ftags.find(int(f)) for f in faces] +
                              [itags.find(int(f)) for f in faces]).astype(np.int32)

    def csr(a):
        return fem.assemble_matrix(fem.form(a)).to_scipy().tocsr()

    V = fem.functionspace(msh, ("Lagrange", 2, (3,)))
    W = fem.functionspace(msh, ("Lagrange", 2))
    p_, q_ = ufl.TrialFunction(W), ufl.TestFunction(W)
    vl = np.asarray(W.dofmap.list)
    fl_dofs = np.unique(vl[is_fl])                          # the pressure unknowns: dofs of fluid cells
    nf = len(fl_dofs)
    fpos = -np.ones(W.dofmap.index_map.size_local, np.int64)
    fpos[fl_dofs] = np.arange(nf)
    H = csr(ufl.inner(ufl.grad(p_), ufl.grad(q_)) / rf * dx(2))[fl_dofs][:, fl_dofs]
    Q = csr(p_ * q_ / (rf * c * c) * dx(2))[fl_dofs][:, fl_dofs]
    absf = job["absorbing"] + job["radiation"]
    B = csr(p_ * q_ / (rf * c) * dsum(absf))[fl_dofs][:, fl_dofs] if absf else sps.csr_matrix((nf, nf))
    G = sps.csr_matrix((nf, nf))
    if job["radiation"]:
        xs = ufl.SpatialCoordinate(msh)
        cv = ufl.as_vector([float(v) for v in job["center"]])
        R = ufl.sqrt(ufl.dot(xs - cv, xs - cv))
        G = csr(p_ * q_ / (rf * R) * dsum(job["radiation"]))[fl_dofs][:, fl_dofs]
    log(f"FEniCSx: {int(is_fl.sum())} fluid cells, {nf} pressure dofs, {len(wetf)} wet facets ({time.time() - t0:.1f} s)")

    has_solid = bool((~is_fl).any())
    ns = 0
    if has_solid:
        u_, v_ = ufl.TrialFunction(V), ufl.TestFunction(V)
        E, nu, rho = (dg0(z[k]) for k in ("E", "nu", "rho"))
        lam = E * nu / ((1 + nu) * (1 - 2 * nu))
        mu = E / (2 * (1 + nu))

        def eps(w):
            return ufl.sym(ufl.grad(w))

        def sig(w):
            return 2 * mu * eps(w) + lam * ufl.tr(eps(w)) * ufl.Identity(3)
        sl = np.unique(np.asarray(V.dofmap.list)[~is_fl])
        s_dofs = (3 * sl[:, None] + np.arange(3)[None, :]).ravel()          # unrolled: block * 3 + component
        ns = len(s_dofs)
        spos = -np.ones(3 * V.dofmap.index_map.size_local, np.int64)
        spos[s_dofs] = np.arange(ns)
        Ks = csr(ufl.inner(sig(u_), eps(v_)) * dx(1))[s_dofs][:, s_dofs]
        Ms = csr(rho * ufl.inner(u_, v_) * dx(1))[s_dofs][:, s_dofs]
        n = ufl.FacetNormal(msh)
        nsol = chi("+") * n("+") + chi("-") * n("-")
        if len(wetf):
            # DOLFINx assembles no matrix with a scalar test and a vector trial ('non-square block size'): one
            # scalar-scalar matrix per component, its columns moved from W's dofs to V's (same P2 dofs, matched by
            # their coordinates)
            wb = cKDTree(V.tabulate_dof_coordinates()).query(W.tabulate_dof_coordinates())[1]
            Cfull = sps.csr_matrix((W.dofmap.index_map.size_local, 3 * V.dofmap.index_map.size_local))
            for k in range(3):
                Ck = csr(q_("+") * p_("+") * nsol[k] * dSsum(wet_ids)).tocoo()
                Cfull = Cfull + sps.csr_matrix((Ck.data, (Ck.row, 3 * wb[Ck.col] + k)), shape=Cfull.shape)
            Cs = Cfull.tocsr()[fl_dofs][:, s_dofs]
        else:
            Cs = sps.csr_matrix((nf, ns))
        log(f"FEniCSx: {int((~is_fl).sum())} solid cells, {ns} displacement dofs")

    # ---- plates: C0 interior penalty Kirchhoff plate on the plate's own 2-D mesh
    Wc = W.tabulate_dof_coordinates()
    plates = []
    for ip, p in enumerate(job["plates"]):
        t3 = tris[np.isin(tri_face, p["faces"])]
        nrm = np.asarray(p["n"], float)
        o = X[t3].reshape(-1, 3).mean(0)
        e1 = np.cross(nrm, [0.0, 0, 1.0]) if abs(nrm[2]) < 0.9 else np.cross(nrm, [1.0, 0, 0])
        e1 /= np.linalg.norm(e1)
        e2 = np.cross(nrm, e1)
        vg = np.unique(t3)
        vmap = -np.ones(len(X), np.int64)
        vmap[vg] = np.arange(len(vg))
        p2 = np.stack([(X[vg] - o) @ e1, (X[vg] - o) @ e2], axis=1)
        pm = dmesh.create_mesh(MPI.COMM_SELF, vmap[t3], basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)), p2)
        for _ in range(int(p.get("refine", 1))):        # the plate's own finer triangles (nested in the face's)
            pm.topology.create_entities(1)
            pm = dmesh.refine(pm)[0]
        Wp = fem.functionspace(pm, ("Lagrange", 2))
        w_, z_ = ufl.TrialFunction(Wp), ufl.TestFunction(Wp)
        D = p["E"] * p["t"] ** 3 / (12 * (1 - p["nu"] ** 2))
        pn = p["nu"]
        I2 = ufl.Identity(2)

        def Mom(w):
            return D * ((1 - pn) * ufl.grad(ufl.grad(w)) + pn * ufl.div(ufl.grad(w)) * I2)
        n2 = ufl.FacetNormal(pm)
        h = ufl.CellDiameter(pm)
        alpha = 8.0

        def mnn(w):
            return ufl.dot(ufl.dot(Mom(w), n2), n2)
        a = (ufl.inner(Mom(w_), ufl.grad(ufl.grad(z_))) * ufl.dx
             - ufl.avg(mnn(w_)) * ufl.jump(ufl.grad(z_), n2) * ufl.dS
             - ufl.jump(ufl.grad(w_), n2) * ufl.avg(mnn(z_)) * ufl.dS
             + alpha * D / ufl.avg(h) * ufl.jump(ufl.grad(w_), n2) * ufl.jump(ufl.grad(z_), n2) * ufl.dS)
        if p["edge"] == "clamped":
            a = a + (- mnn(w_) * ufl.dot(ufl.grad(z_), n2) * ufl.ds - ufl.dot(ufl.grad(w_), n2) * mnn(z_) * ufl.ds
                     + alpha * D / h * ufl.dot(ufl.grad(w_), n2) * ufl.dot(ufl.grad(z_), n2) * ufl.ds)
        Kp = csr(a)
        Mw = csr(w_ * z_ * ufl.dx)
        Mp = (p["rho"] * p["t"]) * Mw
        one = fem.assemble_vector(fem.form(z_ * ufl.dx)).array.copy()
        pm.topology.create_connectivity(1, 2)
        bdry = fem.locate_dofs_topological(Wp, 1, dmesh.exterior_facet_indices(pm.topology))
        # the fluid's P2 trace on a face triangle is a quadratic, i.e. exactly a P2 function on the nested finer plate
        # triangles: each plate dof takes the 6 fluid dofs of the face triangle around it (barycentric P2 weights)
        pc = Wp.tabulate_dof_coordinates()[:, :2]
        p3 = o + np.outer(pc[:, 0], e1) + np.outer(pc[:, 1], e2)
        tl = vmap[t3]
        cen = p2[tl].mean(axis=1)
        _d, near = cKDTree(cen).query(pc, k=min(12, len(tl)))
        lam_best = np.full((len(pc), 3), np.nan)
        tri_of = -np.ones(len(pc), np.int64)
        for j in range(near.shape[1]):
            tt = tl[near[:, j]]
            a0, a1, a2 = p2[tt[:, 0]], p2[tt[:, 1]], p2[tt[:, 2]]
            det = (a1[:, 0] - a0[:, 0]) * (a2[:, 1] - a0[:, 1]) - (a1[:, 1] - a0[:, 1]) * (a2[:, 0] - a0[:, 0])
            l1 = ((pc[:, 0] - a0[:, 0]) * (a2[:, 1] - a0[:, 1]) - (pc[:, 1] - a0[:, 1]) * (a2[:, 0] - a0[:, 0])) / det
            l2 = ((a1[:, 0] - a0[:, 0]) * (pc[:, 1] - a0[:, 1]) - (a1[:, 1] - a0[:, 1]) * (pc[:, 0] - a0[:, 0])) / det
            lm = np.stack([1 - l1 - l2, l1, l2], axis=1)
            new_ = (tri_of < 0) & (lm.min(1) > -1e-9)
            tri_of[new_] = near[new_, j]
            lam_best[new_] = lm[new_]
        if (tri_of < 0).any():
            raise SystemExit(f"plate {ip + 1}: a plate point lies in no face triangle")
        tt = t3[tri_of]
        c3 = X[tt]                                                  # (n, 3 corners, xyz)
        pts6 = np.concatenate([c3, 0.5 * (c3 + c3[:, [1, 2, 0]])], axis=1)      # corners, mids 01 12 20
        dd, ii = cKDTree(Wc).query(pts6.reshape(-1, 3))
        if dd.max() > 1e-7 * L:
            raise SystemExit(f"plate {ip + 1}: plate / fluid node matching failed ({dd.max():.3g})")
        cols = fpos[ii].reshape(-1, 6)
        lb = lam_best
        vals = np.stack([lb[:, 0] * (2 * lb[:, 0] - 1), lb[:, 1] * (2 * lb[:, 1] - 1), lb[:, 2] * (2 * lb[:, 2] - 1),
                         4 * lb[:, 0] * lb[:, 1], 4 * lb[:, 1] * lb[:, 2], 4 * lb[:, 2] * lb[:, 0]], axis=1)
        vals[np.abs(vals) < 1e-14] = 0.0
        Iq = sps.csr_matrix((vals.ravel(), (np.repeat(np.arange(len(pc)), 6), cols.ravel())), shape=(len(pc), nf))
        Cp = Iq.T @ Mw
        vc = cKDTree(pc).query(p2)[1]                        # plate dof at each corner node (vg order)
        dX, iX = cKDTree(p3).query(X)                        # every mesh node on the plate (corner and mid-side)
        pnodes = np.nonzero(dX < 1e-7 * L)[0]
        plates.append(dict(K=Kp, M=Mp, C=Cp.tocsr(), N=Wp.dofmap.index_map.size_local, fix=np.asarray(bdry, np.int64),
                           one=one, n=nrm, vg=vg, vdof=vc, pnodes=pnodes, pdofs=iX[pnodes], vmap=vmap, t3=t3))
        log(f"FEniCSx: plate {ip + 1}: {len(t3)} P2 triangles (C0-IP), D = {D:.6g} N m")

    nw = [pl["N"] for pl in plates]
    off_w = list(np.cumsum([ns] + nw)[:-1]) if plates else []
    off_p = ns + sum(nw)
    ntot = off_p + nf
    nb = 2 + len(plates)
    bk = [[None] * nb for _ in range(nb)]
    bm = [[None] * nb for _ in range(nb)]
    bsx = [[None] * nb for _ in range(nb)]
    zs = sps.csr_matrix((ns, ns))
    bk[0][0], bm[0][0], bsx[0][0] = (Ks, Ms, Ks) if has_solid else (zs, zs, zs)
    if has_solid:
        bk[0][-1] = Cs.T
        bm[-1][0] = -Cs
    for i, pl in enumerate(plates):
        bk[1 + i][1 + i] = pl["K"]
        bsx[1 + i][1 + i] = pl["K"]
        bm[1 + i][1 + i] = pl["M"]
        bk[1 + i][-1] = pl["C"].T
        bm[-1][1 + i] = -pl["C"]
    bk[-1][-1] = (H + G).tocsr()
    bm[-1][-1] = Q
    bsx[-1][-1] = sps.csr_matrix((nf, nf))
    if not has_solid:
        bk, bm, bsx = ([row[1:] for row in b[1:]] for b in (bk, bm, bsx))
    Kg, Mg, Sg = (sps.bmat(b, format="csr") for b in (bk, bm, bsx))
    Bg = sps.block_diag([sps.csr_matrix((off_p, off_p)), B], format="csr") if off_p else B.tocsr()

    held = []
    for fx in job["fix"]:
        blk = fem.locate_dofs_topological(V, tdim - 1, facets_of(fx["faces"]))
        for k in fx["comps"]:
            d_ = spos[3 * np.asarray(blk) + k]
            held.append(d_[d_ >= 0])
    for i, pl in enumerate(plates):
        held.append(off_w[i] + pl["fix"])
    if job["open"]:
        d_ = fpos[fem.locate_dofs_topological(W, tdim - 1, facets_of(job["open"]))]
        held.append(off_p + d_[d_ >= 0])
    held = np.unique(np.concatenate(held)) if held else np.zeros(0, np.int64)
    free = np.setdiff1d(np.arange(ntot), held)

    Fs = np.zeros(ntot)
    vsrc = []
    for ld in job["loads"]:
        if ld["kind"] == "velocity":
            fv = fem.assemble_vector(fem.form(q_ * dsum(ld["faces"]))).array[fl_dofs].copy()
            vsrc.append((ld["v"], fv))
        elif ld["kind"] == "plate":
            i = ld["plate"]
            Fs[off_w[i]:off_w[i] + nw[i]] += ld["q"] * plates[i]["one"]
        else:
            v_ = ufl.TestFunction(V)
            ext = [f for f in ld["faces"] if len(ftags.find(int(f)))]
            wet = [f for f in ld["faces"] if f not in ext]
            vec = np.zeros(3 * V.dofmap.index_map.size_local)
            if ext:
                if ld["kind"] == "traction":
                    form = ufl.inner(ufl.as_vector([float(t) for t in ld["t"]]), v_) * dsum(ext)
                else:
                    form = -float(ld["p"]) * ufl.inner(ufl.FacetNormal(msh), v_) * dsum(ext)
                vec += fem.assemble_vector(fem.form(form)).array
            if wet:
                # a load on a wet face acts on the structure's side of it (normal: out of the structure)
                vs = chi("+") * v_("+") + chi("-") * v_("-")
                if ld["kind"] == "traction":
                    form = ufl.inner(ufl.as_vector([float(t) for t in ld["t"]]), vs) * dSsum(wet)
                else:
                    form = -float(ld["p"]) * ufl.inner(nsol, vs) * dSsum(wet)
                vec += fem.assemble_vector(fem.form(form)).array
            Fs[:ns] += vec[s_dofs]

    # probes: pressure as a FE function evaluated in a fluid cell; structure displacement at a mesh node
    bbt = geometry.bb_tree(msh, tdim)

    def fluid_cells(pts):
        pts = np.asarray(pts, float).reshape(-1, 3)
        coll = geometry.compute_colliding_cells(msh, geometry.compute_collisions_points(bbt, pts), pts)
        out = []
        for i in range(len(pts)):
            cs = [int(x) for x in coll.links(i) if is_fl[int(x)]]
            if not cs:
                raise SystemExit(f"point {pts[i]} is not in the fluid")
            out.append(cs[0])
        return pts, np.array(out, np.int32)
    ppt, pcell = fluid_cells(job["probe_p"]) if job["freqs"] else (None, None)
    ring = np.asarray(job["ring"], float).reshape(-1, 3)
    rpt, rcell = fluid_cells(ring) if len(ring) else (None, None)
    fr_, fi_ = fem.Function(W), fem.Function(W)

    def p_eval(p, pts, cells):
        fr_.x.array[:] = 0.0
        fi_.x.array[:] = 0.0
        fr_.x.array[fl_dofs] = p.real
        fi_.x.array[fl_dofs] = p.imag
        n_ = len(pts)
        return (np.asarray(fr_.eval(pts, cells)).reshape(n_, -1)[:, 0]
                + 1j * np.asarray(fi_.eval(pts, cells)).reshape(n_, -1)[:, 0])

    Vc = V.tabulate_dof_coordinates()
    dn, node_W = cKDTree(Wc).query(X)
    dv, node_V = cKDTree(Vc).query(X)
    if max(dn.max(), dv.max()) > 1e-6 * L:
        raise SystemExit("dof/node matching failed")
    in_fl = np.zeros(len(X), bool)
    in_fl[np.unique(tets[fluid_in])] = True
    in_so = np.zeros(len(X), bool)
    in_so[np.unique(tets[~fluid_in])] = True

    def fields(x):
        U = np.zeros((len(X), 3), complex)
        if has_solid:
            for k in range(3):
                d_ = spos[3 * node_V + k]
                ok = in_so & (d_ >= 0)
                U[ok, k] = x[d_[ok]]
        for i, pl in enumerate(plates):
            wv = x[off_w[i]:off_w[i] + nw[i]]
            U[pl["pnodes"]] = np.outer(wv[pl["pdofs"]], pl["n"])
        Pn = np.zeros(len(X), complex)
        d_ = fpos[node_W]
        ok = in_fl & (d_ >= 0)
        Pn[ok] = x[off_p + d_[ok]]
        return U, Pn

    def u_at(x, g):
        if job["probe_kind"] == "solid":
            return np.array([x[spos[3 * node_V[g] + k]] for k in range(3)])
        i = job["probe_plate"]
        pl = plates[i]
        return x[off_w[i] + pl["vdof"][pl["vmap"][g]]] * pl["n"]

    out = {"solver": np.array(f"FEniCSx {dolfinx.__version__} P2 u-p" + (" + C0-IP plate" if plates else ""))}
    notes = []
    nm = int(job["n_modes"])
    if nm > 0:
        t1 = time.time()
        Kr, Mr = Kg[free][:, free].tocsc(), Mg[free][:, free].tocsc()
        sg = -(2 * np.pi) ** 2
        lu_solve = factor(Kr - sg * Mr)
        op = spla.LinearOperator(Kr.shape, matvec=lambda v: lu_solve(Mr @ v), dtype=float)
        mu_, Vv = spla.eigs(op, k=min(nm + 8, Kr.shape[0] - 2), which="LM", tol=1e-12, maxiter=20000)
        lam_ = sg + 1.0 / mu_
        big = np.abs(lam_.real).max()
        ok = (np.abs(lam_.imag) < 1e-6 * big) & (lam_.real > 1e-8 * big)
        o = np.argsort(lam_.real[ok])[:nm]
        lam_, Vv = lam_.real[ok][o], Vv[:, ok][:, o]
        frq = np.sqrt(lam_) / (2 * np.pi)
        mus, mps = [], []
        for j in range(len(frq)):
            v = Vv[:, j] * np.exp(-1j * np.angle(Vv[np.argmax(np.abs(Vv[:, j])), j]))
            x = np.zeros(ntot, complex)
            x[free] = v
            U, Pn = fields(x)
            mus.append((U.real / (np.abs(U.real).max() or 1.0)).astype(np.float32))
            mps.append((Pn.real / (np.abs(Pn.real).max() or 1.0)).astype(np.float32))
        out.update(va_mf=frq, va_mu=np.array(mus), va_mp=np.array(mps))
        notes.append(f"FEniCSx: {len(frq)} coupled modes (shift-and-invert ARPACK through SciPy, {time.time() - t1:.1f} s)")
        log(f"FEniCSx: coupled modes {np.round(frq, 4).tolist()} Hz")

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
            pps.append(complex(p_eval(p, ppt, pcell)[0]))
            pw.append(0.5 * float(np.real(np.conj(p) @ (B @ p))))
            fsrc.append([complex(fv @ p) for _v, fv in vsrc])
            if rpt is not None:
                rings.append(p_eval(p, rpt, rcell))
            U, Pn = fields(x)
            uf.append(U.real.astype(np.float32))
            pf.append(np.abs(Pn).astype(np.float32))
            log(f"FEniCSx: {f:g} Hz  |p| probe {abs(pps[-1]):.6g} Pa")
        out.update(va_f=freqs, va_up=np.array(ups, complex).reshape(-1, 3), va_pp=np.array(pps),
                   va_power=np.array(pw), va_fsrc=np.array(fsrc, complex).reshape(len(freqs), -1),
                   va_ring=np.array(rings, complex).reshape(len(freqs), -1),
                   va_ring_ang=np.asarray(job["ring_ang"], float), va_ufield=np.array(uf), va_pfield=np.array(pf))
    out["notes"] = np.array(notes + [f"FEniCSx: {ntot} unknowns, {time.time() - t0:.1f} s"])
    np.savez_compressed(job["out"], **out)
    log(f"FEniCSx: done in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main(sys.argv[1])
