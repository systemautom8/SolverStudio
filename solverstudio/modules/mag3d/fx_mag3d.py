"""FEniCSx 3-D magnetostatic solver: magnetic vector potential A on Nedelec (N1curl, first kind) edge elements.

Runs with the Python of the Windows solver pack (conda-forge DOLFINx 0.11, no PETSc: DOLFINx assembles, SciPy solves)
or WSL's DOLFINx. Self-contained apart from bh.py (this folder) and ss_jit.py (../structural, the GCC form compiler on
Windows):

    python fx_mag3d.py job.json

Equation (SI units, the mesh scaled from mm to m):  curl( nu(|B|) curl A ) = J + curl( nu_m Br ),  B = curl A
    weak form: integral nu curl A . curl v = integral J . v + sum_magnets integral nu_m Br . curl v
    linear material nu = 1 / (mu0 mu_r); magnet (linear recoil): H = nu_m (B - Br); B-H curve: nu(|B|) = H(B) / B
    (Newton: tangent nu I + 2 dnu/d(b^2) B (x) B, quadrature-point values), outer sphere: n x A = n x (B0 x r / 2)
    (B0 the applied uniform field, 0 = flux kept inside).
Gauge: the curl-curl operator is singular on gradients. The coil source is made discretely divergence-free first
(J -> J - grad p with p in H1_0 of the same degree, so its load has no gradient part); the singular but consistent
system is then solved by conjugate gradients (Jacobi), which stay in the range of the operator - no gauge needed for
the curl. Fallback when CG does not converge: sparse LU of K + eps M, eps 1e-9 of the curl-curl scale.
Output: B at the 10 nodes of every tetrahedron (element by element, so the jumps of B at material faces are kept).
"""
import json
import os
import sys
import time

import numpy as np



def _free_bytes():
    """Free physical memory in bytes (Windows: GlobalMemoryStatusEx; None elsewhere or on failure)."""
    try:
        import ctypes

        class _MS(ctypes.Structure):
            _fields_ = [("dwLength", ctypes.c_ulong), ("dwMemoryLoad", ctypes.c_ulong),
                        ("ullTotalPhys", ctypes.c_ulonglong), ("ullAvailPhys", ctypes.c_ulonglong),
                        ("ullTotalPageFile", ctypes.c_ulonglong), ("ullAvailPageFile", ctypes.c_ulonglong),
                        ("ullTotalVirtual", ctypes.c_ulonglong), ("ullAvailVirtual", ctypes.c_ulonglong),
                        ("ullAvailExtendedVirtual", ctypes.c_ulonglong)]
        ms = _MS()
        ms.dwLength = ctypes.sizeof(_MS)
        if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(ms)):
            return float(ms.ullAvailPhys)
    except Exception:  # noqa: BLE001
        pass
    return None

def _setup():
    here = os.path.dirname(os.path.abspath(__file__))
    for d in (here, os.path.join(os.path.dirname(here), "structural")):
        if d not in sys.path:
            sys.path.insert(0, d)
    if sys.platform == "win32":
        import ss_jit
        ss_jit.install()


def say(*a):
    print(" ".join(str(x) for x in a), flush=True)


def coil_dir_np(p, c):
    """Unit current direction of a coil (numpy, points in mm): around the axis a, tangent to the offsets of a rounded
    rectangle with straight half-lengths sx (along e1) and sy (along e2) - a circle when both are 0."""
    a, e1, e2 = (np.asarray(c[k], float) for k in ("axis", "e1", "e2"))
    d = p - np.asarray(c["center"], float)
    u, w = d @ e1, d @ e2
    nu_ = u - np.clip(u, -c["sx"], c["sx"])
    nw = w - np.clip(w, -c["sy"], c["sy"])
    n = np.outer(nu_, e1) + np.outer(nw, e2)
    t = np.cross(a, n)
    return t / np.maximum(np.linalg.norm(t, axis=1), 1e-300)[:, None]


def main(job_path):
    _setup()
    from mpi4py import MPI
    import basix
    import basix.ufl
    import ufl
    import dolfinx
    from dolfinx import fem, mesh as dmesh
    import scipy.sparse as sps
    import scipy.sparse.linalg as spla
    from scipy.spatial import cKDTree
    import bh as bhm

    t0 = time.time()
    job = json.load(open(job_path, encoding="utf-8"))
    MU0 = bhm.MU0
    z = np.load(job["mesh"])
    Xmm, tets, tb = z["nodes"], z["tets"], z["tet_body"]
    X = Xmm * 1e-3
    order = int(job.get("order", 2))
    domain_el = basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,))
    msh = dmesh.create_mesh(MPI.COMM_SELF, tets[:, :4].astype(np.int64), domain_el, X)
    tdim = 3
    msh.topology.create_connectivity(tdim - 1, tdim)
    ncell = msh.topology.index_map(tdim).size_local
    oci = np.asarray(msh.topology.original_cell_index)[:ncell]
    regions = job["regions"]
    tags = sorted(int(r) for r in regions)
    rid = {r: i + 1 for i, r in enumerate(tags)}
    cell_reg = np.array([rid[int(tb[i])] for i in oci], np.int32)
    ct = dmesh.meshtags(msh, tdim, np.arange(ncell, dtype=np.int32), cell_reg)
    qd = 2 * order
    dx = ufl.Measure("dx", domain=msh, subdomain_data=ct)
    dxq = ufl.Measure("dx", domain=msh, subdomain_data=ct, metadata={"quadrature_degree": qd})
    V = fem.functionspace(msh, ("N1curl", order))
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    xc = ufl.SpatialCoordinate(msh)

    def mat(form):
        return fem.assemble_matrix(fem.form(form)).to_scipy().tocsr()

    def vec(form):
        return np.array(fem.assemble_vector(fem.form(form)).array, copy=True)

    lin = [r for r in tags if regions[str(r)]["kind"] != "nonlinear"]
    nonl = [r for r in tags if regions[str(r)]["kind"] == "nonlinear"]
    nu_of = {r: 1.0 / (MU0 * float(regions[str(r)].get("mu_r", 1.0) or 1.0)) for r in lin}
    K = None
    for r in lin:
        Kr = mat(nu_of[r] * ufl.inner(ufl.curl(u), ufl.curl(v)) * dx(rid[r]))
        K = Kr if K is None else K + Kr
    M = mat(ufl.inner(u, v) * ufl.dx)
    ndof = M.shape[0]
    if K is None:
        K = sps.csr_matrix((ndof, ndof))
    bfac = dmesh.exterior_facet_indices(msh.topology)
    held = fem.locate_dofs_topological(V, tdim - 1, bfac)
    free = np.setdiff1d(np.arange(ndof), held)
    # ---- loads
    f = np.zeros(ndof)
    coils = [r for r in tags if regions[str(r)]["kind"] == "coil"]
    if coils:
        def jexpr(c):
            a, e1, e2 = (np.asarray(c[k], float) for k in ("axis", "e1", "e2"))
            cen = np.asarray(c["center"], float) * 1e-3
            d = xc - ufl.as_vector([float(q) for q in cen])
            uu = ufl.dot(d, ufl.as_vector([float(q) for q in e1]))
            ww = ufl.dot(d, ufl.as_vector([float(q) for q in e2]))
            sx, sy = float(c["sx"]) * 1e-3, float(c["sy"]) * 1e-3

            def clip(s, h):
                return 0.5 * (abs(s + h) - abs(s - h))
            n1, n2 = uu - clip(uu, sx), ww - clip(ww, sy)
            nv = n1 * ufl.as_vector([float(q) for q in e1]) + n2 * ufl.as_vector([float(q) for q in e2])
            t = ufl.cross(ufl.as_vector([float(q) for q in a]), nv)
            return float(c["J0"]) * t / ufl.sqrt(ufl.dot(t, t))
        fJ = None
        for r in coils:
            term = ufl.inner(jexpr(regions[str(r)]["coil"]), v) * dxq(rid[r])
            fJ = term if fJ is None else fJ + term
        t1 = time.time()
        fj = vec(fJ)
        say(f"  coil load: {time.time() - t1:.1f} s")
        # discrete divergence-free part: p in H1_0 (degree = order), (grad p, grad q) = (J, grad q)
        L = fem.functionspace(msh, ("Lagrange", order))
        pt, qt = ufl.TrialFunction(L), ufl.TestFunction(L)
        KL = mat(ufl.inner(ufl.grad(pt), ufl.grad(qt)) * ufl.dx)
        rJ = None
        for r in coils:
            term = ufl.inner(jexpr(regions[str(r)]["coil"]), ufl.grad(qt)) * dxq(rid[r])
            rJ = term if rJ is None else rJ + term
        bL = vec(rJ)
        heldL = fem.locate_dofs_topological(L, tdim - 1, bfac)
        freeL = np.setdiff1d(np.arange(KL.shape[0]), heldL)
        p = np.zeros(KL.shape[0])
        t1 = time.time()
        KLf = KL[freeL][:, freeL].tocsr()
        p[freeL], infoL = spla.cg(KLf, bL[freeL], M=sps.diags(1.0 / KLf.diagonal()), rtol=1e-12, atol=0.0,
                                  maxiter=20000)
        if infoL != 0:
            p[freeL] = spla.spsolve(KLf.tocsc(), bL[freeL])
        say(f"  source projection: {len(freeL)} unknowns, {time.time() - t1:.1f} s")
        C = mat(ufl.inner(ufl.grad(pt), v) * ufl.dx)          # (ndof, nL)
        fj = fj - C @ p
        f += fj
        say(f"coil source: divergence part removed (|grad p| load {np.linalg.norm(C @ p) / max(np.linalg.norm(fj), 1e-300):.2e} of the rest)")
    for r in tags:
        g = regions[str(r)]
        if g["kind"] == "magnet":
            Br = ufl.as_vector([float(q) for q in g["Br"]])
            f += vec(nu_of[r] * ufl.inner(Br, ufl.curl(v)) * dx(rid[r]))
    # ---- boundary values: n x A = n x (B0 x r / 2) on the outer sphere
    B0 = np.asarray(job.get("B0", [0, 0, 0]), float)
    x = np.zeros(ndof)
    if np.linalg.norm(B0) > 0:
        g = fem.Function(V)
        g.interpolate(lambda p_: 0.5 * np.cross(B0[None, :], p_.T).T)
        x[held] = np.asarray(g.x.array)[held]
    # regularisation scale: eps M at 1e-9 of the curl-curl scale (median edge h: K ~ nu h, M ~ h^3)
    e = msh.topology.index_map(1).size_local
    edges = np.sort(np.concatenate([tets[:, [0, 1]], tets[:, [0, 2]], tets[:, [0, 3]], tets[:, [1, 2]],
                                    tets[:, [1, 3]], tets[:, [2, 3]]]), axis=1)
    h_med = float(np.median(np.linalg.norm(X[edges[::7, 0]] - X[edges[::7, 1]], axis=1)))
    nu_max = max([1.0 / MU0] + [nu_of[r] for r in lin])
    eps = 1e-9 * nu_max / h_med ** 2
    say(f"FEniCSx {dolfinx.__version__}: N1curl degree {order}, {ndof} dofs ({len(free)} free), {len(tets)} "
        f"tetrahedra, {e} edges; assembly {time.time() - t0:.1f} s")

    Mdiag = M.diagonal()

    def solve(A, b, rtol=1e-11, atol=0.0):
        """Conjugate gradients on the singular, consistent system (the load has no gradient part, so CG stays in the
        range of the curl-curl operator; a LU of the regularised system had 79 M fill entries for 53 k unknowns),
        Jacobi preconditioner (diag(A) + eps diag(M): gradient-like basis functions have no curl). If CG does not
        converge: sparse LU of A + eps M."""
        t1 = time.time()
        Af = A[free][:, free].tocsr()
        dg = Af.diagonal() + eps * Mdiag[free]
        nb = float(np.linalg.norm(b)) or 1.0
        n_it = [0]

        def cb(_x):
            n_it[0] += 1
        y, info = spla.cg(Af, b, M=sps.diags(1.0 / dg), rtol=rtol, atol=atol, maxiter=40000, callback=cb)
        res = float(np.linalg.norm(Af @ y - b)) / nb
        if info == 0 and res < 10 * max(rtol, atol / nb):
            say(f"  CG {len(b)} unknowns: {n_it[0]} iterations, {time.time() - t1:.1f} s (residual {res:.1e})")
            return y
        say(f"  CG did not converge ({n_it[0]} iterations, residual {res:.1e}): sparse LU")
        # the LU's fill grows ~ N^1.5 (79 M entries for 53 k unknowns, measured): a big mesh would page the whole PC
        # (TEAM 13, ~650 k unknowns, took 13.7 GB and left 0.3 GB free, 2026-12-14) - refuse it in plain words first
        need = 24.0 * 6.5 * float(len(b)) ** 1.5
        have = _free_bytes()
        if have is not None and need > 0.6 * have:
            raise SystemExit(f"FEniCSx: CG did not converge ({n_it[0]} iterations) and a direct solve of "
                             f"{len(b):,} unknowns needs about {need / 1e9:.0f} GB of memory ({have / 1e9:.1f} GB "
                             "free) - use a coarser mesh (no result from FEniCSx: the study is not cross-checked)")
        Ar = (A + eps * M)[free][:, free].tocsc()
        lu = spla.splu(Ar, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0, options=dict(SymmetricMode=True))
        y = lu.solve(b)
        say(f"  LU solve {len(b)} unknowns: {time.time() - t1:.1f} s (fill {lu.L.nnz + lu.U.nnz})")
        return y

    iters = 0
    if not nonl:
        b = f - K @ x
        x[free] = solve(K, b[free])
    else:
        # quadrature-point coefficients on the nonlinear regions
        cell = basix.CellType.tetrahedron
        qpts, _qw = basix.make_quadrature(cell, qd)
        Qs = fem.functionspace(msh, basix.ufl.quadrature_element("tetrahedron", value_shape=(), degree=qd))
        Qt = fem.functionspace(msh, basix.ufl.quadrature_element("tetrahedron", value_shape=(3, 3), degree=qd))
        nu_q, T_q = fem.Function(Qs), fem.Function(Qt)
        Ah = fem.Function(V)
        Bexpr = fem.Expression(ufl.curl(Ah), qpts)
        cells_nl = np.where(np.isin(cell_reg, [rid[r] for r in nonl]))[0].astype(np.int32)
        curves = {r: bhm.BHCurve(regions[str(r)]["bh"]) for r in nonl}
        reg_of_cell = cell_reg[cells_nl]
        dq_s = np.asarray(Qs.dofmap.list)[cells_nl]
        dq_t = np.asarray(Qt.dofmap.list)[cells_nl]
        npt = len(qpts)

        def coeffs(newton=True):
            Ah.x.array[:] = x
            Bq = np.asarray(Bexpr.eval(msh, cells_nl)).reshape(len(cells_nl), npt, 3)
            bmag = np.linalg.norm(Bq, axis=2)
            nu_v = np.zeros_like(bmag)
            dn = np.zeros_like(bmag)
            for r, cv in curves.items():
                m_ = reg_of_cell == rid[r]
                nu_v[m_] = cv.nu(bmag[m_])
                dn[m_] = cv.dnu_db2(bmag[m_])
            nu_q.x.array[dq_s.ravel()] = nu_v.ravel()
            Tv = nu_v[..., None, None] * np.eye(3)[None, None]
            if newton:
                Tv = Tv + 2 * dn[..., None, None] * Bq[..., :, None] * Bq[..., None, :]
            T_q.x.array.reshape(-1, 9)[dq_t.ravel()] = Tv.reshape(-1, 9)
            return bmag

        a_res = sum((nu_q * ufl.inner(ufl.curl(Ah), ufl.curl(v)) * dxq(rid[r]) for r in nonl[1:]),
                    nu_q * ufl.inner(ufl.curl(Ah), ufl.curl(v)) * dxq(rid[nonl[0]]))
        a_jac = sum((ufl.inner(T_q * ufl.curl(u), ufl.curl(v)) * dxq(rid[r]) for r in nonl[1:]),
                    ufl.inner(T_q * ufl.curl(u), ufl.curl(v)) * dxq(rid[nonl[0]]))
        res_form, jac_form = fem.form(a_res), fem.form(a_jac)

        def residual():
            coeffs(newton=False)
            rn = np.array(fem.assemble_vector(res_form).array, copy=True)
            return K @ x + rn - f

        # start: the curve's largest permeability (the linear solve), then Newton with a backtracking line search
        for r, cv in curves.items():
            nu_q.x.array[dq_s[reg_of_cell == rid[r]].ravel()] = float(np.min(cv.H[1:] / cv.B[1:]))
        x0 = x.copy()
        Kp = K + mat(sum((nu_q * ufl.inner(ufl.curl(u), ufl.curl(v)) * dxq(rid[r]) for r in nonl[1:]),
                         nu_q * ufl.inner(ufl.curl(u), ufl.curl(v)) * dxq(rid[nonl[0]])))
        b = f - Kp @ x0
        x[free] = solve(Kp, b[free])
        # the size of the loads (the sources and the applied field's lifting) the residual is measured against
        fn = float(np.linalg.norm(b[free])) or float(np.linalg.norm(f[free])) or 1.0
        r = residual()
        rn0 = float(np.linalg.norm(r[free]))
        tol = float(job.get("newton_tol", 1e-8))
        for it in range(int(job.get("newton_max", 60))):
            iters = it + 1
            coeffs(newton=True)
            Jm = K + fem.assemble_matrix(jac_form).to_scipy().tocsr()
            d = np.zeros(ndof)
            d[free] = solve(Jm, -r[free], rtol=1e-8, atol=1e-3 * tol * fn)
            alpha, rn_old = 1.0, float(np.linalg.norm(r[free]))
            xs = x.copy()
            for _ls in range(8):
                x[:] = xs + alpha * d
                r = residual()
                if float(np.linalg.norm(r[free])) < rn_old or alpha < 0.02:
                    break
                alpha *= 0.5
            rel = float(np.linalg.norm(r[free])) / fn
            step = alpha * float(np.linalg.norm(d)) / max(float(np.linalg.norm(x)), 1e-300)
            say(f"  Newton {iters}: residual {rel:.3e} (start {rn0 / fn:.3e}), step {step:.3e}, alpha {alpha:g}")
            if rel < tol or step < 1e-9:
                break
        else:
            raise SystemExit(f"Newton did not converge in {iters} iterations (residual {rel:.3e})")
    # ---- B at the 10 nodes of every element (element by element)
    Ah = fem.Function(V)
    Ah.x.array[:] = x
    ref10 = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [.5, 0, 0], [.5, .5, 0], [0, .5, 0],
                      [0, 0, .5], [.5, 0, .5], [0, .5, .5]], float)
    cells = np.arange(ncell, dtype=np.int32)
    Bn = np.asarray(fem.Expression(ufl.curl(Ah), ref10).eval(msh, cells)).reshape(ncell, 10, 3)
    Pn = np.asarray(fem.Expression(xc, ref10).eval(msh, cells)).reshape(ncell, 10, 3)
    # match the evaluation points to our node order of each element (straight edges: the same ten points)
    ours = X[tets[oci]]                                               # (ncell, 10, 3)
    dist = np.linalg.norm(ours[:, :, None, :] - Pn[:, None, :, :], axis=3)
    perm = np.argmin(dist, axis=2)
    L_ = float(np.ptp(X))
    if np.take_along_axis(dist, perm[:, :, None], axis=2).max() > 1e-6 * L_:
        raise SystemExit("element node matching failed")
    Bel = np.zeros((len(tets), 10, 3))
    Bel[oci] = np.take_along_axis(Bn, perm[:, :, None], axis=1)
    np.savez_compressed(job["out"], B_el=Bel, solver=f"FEniCSx {dolfinx.__version__} N1curl-{order}",
                        ndof=ndof, newton=iters, seconds=time.time() - t0)
    say(f"done in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main(sys.argv[1])
