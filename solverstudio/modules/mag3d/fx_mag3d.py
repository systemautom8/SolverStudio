"""FEniCSx 3-D magnetostatic solver: magnetic vector potential A on Nedelec (N1curl, first kind) edge elements.

Runs with the Python of the Windows solver pack (conda-forge DOLFINx 0.11, no PETSc: DOLFINx assembles, SciPy solves)
or WSL's DOLFINx. Self-contained apart from bh.py (this folder) and ss_jit.py (../structural, the GCC form compiler on
Windows):

    python fx_mag3d.py job.json

Equation (SI units, the mesh scaled from mm to m):  curl( nu(|B|) curl A ) = J + curl( nu_m Br ),  B = curl A
    weak form: integral nu curl A . curl v = integral J . v + sum_magnets integral nu_m Br . curl v
    linear material nu = 1 / (mu0 mu_r); magnet (linear recoil): H = nu_m (B - Br); B-H curve: nu(|B|) = H(B) / B
    (Newton: tangent nu I + 2 dnu/d(b^2) B (x) B, quadrature-point values), outer sphere: n x A = n x (B0 x r / 2)
    (B0 the applied uniform field, 0 = flux kept inside); symmetry planes (job "symmetry"): 'normal' (B normal to the
    plane: H x n = 0, the natural condition - nothing held) or 'tangential' (B . n = 0: n x A held like the sphere).

Gauge and linear algebra. The curl-curl operator is singular on discrete gradients (G, the discrete gradient of the
Lagrange space of the same degree, held on the same boundary). No gauge is imposed: every load is made exactly
consistent - orthogonal to the gradients - by f -> f - C KL^-1 G^T f (KL the Lagrange stiffness, C = M G the mixed
mass matrix; twice, so G^T f is round-off), and the singular, consistent system is solved by our own preconditioned
conjugate gradients, which stay in the range of the operator. (2026-12-14: with f consistent only to the Poisson
solve's 1e-12, the absolute gradient part of the Newton loads stayed fixed while the loads shrank; once CG's target
fell below it, CG could not converge and diverged - TEAM 13, 752 k unknowns, Newton 7: residual 7.6e3 after 40,000
iterations. Reproduced at 211 k unknowns: tests/b10_repro_cg.py.)
Preconditioner: auxiliary space (Hiptmair-Xu, as hypre's AMS, which this pack does not have): a symmetric V-cycle of
l1-Jacobi on the edge space, the lowest-order edge space (degree 2: interpolation N1curl-1 -> N1curl-2, Galerkin
operator P^T A P) and its vector-nodal auxiliary space Pi (vector P1 -> N1curl-1, the operator Pi^T A1 Pi factorised by
SuperLU: about 3 x the mesh's vertices); the gradient part of HX is left out (the system is singular there and
consistent, as in AMS for zero conductivity). Plain Jacobi CG is kept as "linear_solver": "jacobi".
Nonlinear: Newton with a line search on the energy (the functional is convex for a rising B-H curve: the step length
is where the directional derivative d . r(x + a d) changes sign), inexact solves (tolerance following the residual);
if a Newton solve fails, a Picard step (secant reluctivity, SPD) instead.
Memory: one matrix at a time (the linear regions are re-assembled with the tangent); a run that would need more than
the free memory (or job "mem_cap_gb") is refused before it starts.
Output: B at the 10 nodes of every tetrahedron (element by element, so the jumps of B at material faces are kept).
"""
import json
import os
import sys
import time

import numpy as np


def _free_bytes():
    """Free physical memory in bytes (Windows: GlobalMemoryStatusEx; Linux: MemAvailable; None on failure)."""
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
    try:
        with open("/proc/meminfo") as fh:
            for line in fh:
                if line.startswith("MemAvailable:"):
                    return float(line.split()[1]) * 1024.0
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


# ------------------------------------------------------------------------------------------------- linear algebra
def pcg(A, b, prec, rtol=1e-8, atol=0.0, maxiter=20000, check=10):
    """Preconditioned conjugate gradients for A x = b with A symmetric positive SEMI-definite and b in its range.
    The true residual b - A x is computed every `check` iterations (and whenever the recursive one claims
    convergence); the best iterate is kept. Returns (x, iterations, true residual / |b|, status): 'ok', 'maxiter',
    'stalled' (no halving of the true residual for a long stretch, or a rise to 100 x its best: the best iterate is
    returned) or 'breakdown' (p . A p <= 0)."""
    nb = float(np.linalg.norm(b))
    pcg.rise = 1.0                                  # the last solve's largest true residual after its best / best
    if nb == 0.0:
        return np.zeros_like(b), 0, 0.0, "ok"
    target = max(rtol * nb, atol)
    x = np.zeros_like(b)
    r = b.copy()
    z = prec(r)
    p = z.copy()
    rz = float(r @ z)
    best, best_x, best_it, ref = nb, x.copy(), 0, nb
    status, k, rt = "maxiter", 0, nb
    for k in range(1, maxiter + 1):
        Ap = A @ p
        pAp = float(p @ Ap)
        if not pAp > 0.0:
            status = "breakdown"
            break
        alpha = rz / pAp
        x += alpha * p
        r -= alpha * Ap
        conv = float(np.linalg.norm(r)) <= target
        if conv or k % check == 0:
            rt = float(np.linalg.norm(b - A @ x))
            if rt < 0.5 * ref:                      # progress: the true residual halved since the last mark
                ref, best_it = rt, k
            if rt < best:
                best, best_x = rt, x.copy()
            pcg.rise = max(pcg.rise, rt / best)
            if rt <= target:
                status = "ok"
                break
            if rt > 100.0 * best or k - best_it > max(1500, k // 2):
                status = "stalled"
                break
            if conv:                                # the recursive residual drifted: restart it from the true one
                r = b - A @ x
        z = prec(r)
        rz_new = float(r @ z)
        p *= rz_new / rz
        p += z
        rz = rz_new
    if status == "ok":
        return x, k, rt / nb, status
    return best_x, k, best / nb, status


def l1_diag(A):
    """l1-Jacobi diagonal: the row sums of |a_ij| (a convergent smoother for any symmetric positive semi-definite
    matrix, no damping factor). In row blocks (no copy of the whole matrix)."""
    n = A.shape[0]
    d = np.zeros(n)
    ip = A.indptr
    step = 100_000
    for s in range(0, n, step):
        e = min(s + step, n)
        rows = np.repeat(np.arange(e - s), np.diff(ip[s:e + 1]))
        d[s:e] = np.bincount(rows, weights=np.abs(A.data[ip[s]:ip[e]]), minlength=e - s)
    d[d == 0.0] = 1.0
    return d


class AuxSpace:
    """Hiptmair-Xu auxiliary-space preconditioner (as hypre AMS) for the singular curl-curl operator A (free dofs).
    P: lowest-order edges -> the solve's edges (None when the solve is lowest order); Pi: vector P1 (interior vertices,
    node-major x y z) -> lowest-order edges. The auxiliary operator: Ls given = the reluctivity-weighted scalar P1
    Laplacian on those vertices, one solve per component (HX's vector Laplacian: sparse, cheap to factorise), or None =
    the Galerkin Pi^T A1 Pi (as AMS; much more fill). mode 'mult': symmetric V-cycle (smooth, coarse, smooth on each
    level); 'add': additive (no extra products with A)."""

    def __init__(self, A, P, Pi, mode="mult", Ls=None):
        import scipy.sparse as sps
        import scipy.sparse.linalg as spla
        t0 = time.time()
        self.A, self.P, self.Pi, self.mode = A, P, Pi, mode
        self.D = l1_diag(A)
        self.A1 = A if P is None else (P.T @ (A @ P)).tocsr()
        self.D1 = self.D if P is None else l1_diag(self.A1)
        self.per_comp = Ls is not None
        Av = Ls.tocsc() if self.per_comp else (Pi.T @ (self.A1 @ Pi)).tocsc()
        dv = Av.diagonal()
        Av = (Av + sps.diags(1e-12 * float(np.abs(dv).max()) * np.ones(Av.shape[0]))).tocsc()
        self.lu = spla.splu(Av, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                            options=dict(SymmetricMode=True))
        self.n_aux = Av.shape[0] * (3 if self.per_comp else 1)
        self.fill = int(self.lu.L.nnz + self.lu.U.nnz)
        self.seconds = time.time() - t0

    def _aux(self, c):
        y = self.Pi.T @ c
        if self.per_comp:
            y = self.lu.solve(np.ascontiguousarray(y.reshape(-1, 3))).ravel()
        else:
            y = self.lu.solve(y)
        return self.Pi @ y

    def _level1(self, c):
        if self.mode == "add":
            return c / self.D1 + self._aux(c)
        e = c / self.D1
        e += self._aux(c - self.A1 @ e)
        e += (c - self.A1 @ e) / self.D1
        return e

    def __call__(self, r):
        if self.P is None:
            return self._level1(r)
        if self.mode == "add":
            return r / self.D + self.P @ self._level1(self.P.T @ r)
        e = r / self.D
        e += self.P @ self._level1(self.P.T @ (r - self.A @ e))
        e += (r - self.A @ e) / self.D
        return e


def restrict(A, rows, cols):
    """A[rows][:, cols] as CSR (blocked matrices - the vector P1 interpolation - come as BSR)."""
    return A.tocsr()[rows][:, cols].tocsr()


# ------------------------------------------------------------------------------------------------- solver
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
    import bh as bhm

    t0 = time.time()
    job = json.load(open(job_path, encoding="utf-8"))
    MU0 = bhm.MU0
    z = np.load(job["mesh"])
    Xmm, tets, tb = z["nodes"], z["tets"], z["tet_body"]
    X = Xmm * 1e-3
    order = int(job.get("order", 2))
    solver_kind = str(job.get("linear_solver", "ams"))
    hx_mode = str(job.get("hx_mode", "add"))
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
    qd = int(job.get("quad_degree", 0) or 2 * order)     # quadrature of the coil load and the B-H curve terms
    dx = ufl.Measure("dx", domain=msh, subdomain_data=ct)
    dxq = ufl.Measure("dx", domain=msh, subdomain_data=ct, metadata={"quadrature_degree": qd})
    V = fem.functionspace(msh, ("N1curl", order))
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    xc = ufl.SpatialCoordinate(msh)
    ndof = V.dofmap.index_map.size_local * V.dofmap.index_map_bs

    # ---- memory: refuse before assembling what would not fit. At most about four matrices of the operator's size are
    # alive at once (the assembled one, its restriction to the free unknowns, the preconditioner's products), 12 bytes
    # per nonzero, plus the mesh, forms and vectors. Measured 2026-12-14: 43 nonzeros per row for degree 2 (TEAM 13
    # half model, 398,360 unknowns, 61,653 elements: peak 1.15 GB; this estimate 1.47 GB).
    nnz_row = 45.0 if order == 2 else 17.0
    need = ndof * nnz_row * 12.0 * 4.0 + ncell * 4000.0 + 4e8
    have = _free_bytes()
    cap = float(job.get("mem_cap_gb", 0) or 0) * 1e9
    limit = min([x for x in (0.7 * have if have else None, cap or None) if x is not None] or [np.inf])
    say(f"memory: about {need / 1e9:.1f} GB needed for {ndof:,} unknowns"
        + (f" ({have / 1e9:.1f} GB free)" if have else ""))
    if need > limit:
        raise SystemExit(f"FEniCSx: this mesh needs about {need / 1e9:.1f} GB of memory ({ndof:,} unknowns) and "
                         f"{limit / 1e9:.1f} GB can be used - use a coarser mesh, first-order elements or a symmetry "
                         "plane (no result from FEniCSx: the study is not cross-checked)")

    # ---- boundary: held = every exterior facet except those on a 'normal' symmetry plane
    bfac = dmesh.exterior_facet_indices(msh.topology)
    sym = job.get("symmetry") or []
    L_ = float(np.ptp(X, axis=0).max())
    if sym and len(bfac):
        g_idx = dmesh.entities_to_geometry(msh, tdim - 1, bfac)
        Fx = msh.geometry.x[g_idx]                                       # (nf, 3, 3)
        on_natural = np.zeros(len(bfac), bool)
        for s in sym:
            if s.get("field", "normal") != "normal":
                continue
            n = np.asarray(s["normal"], float)
            n /= np.linalg.norm(n)
            p0 = np.asarray(s["point"], float) * 1e-3
            on_natural |= np.abs((Fx - p0) @ n).max(axis=1) < 1e-7 * L_
        held_fac = bfac[~on_natural]
        say(f"symmetry: {int(on_natural.sum())} boundary faces on 'B normal' planes left free, "
            f"{len(held_fac)} held")
    else:
        held_fac = bfac
    held = fem.locate_dofs_topological(V, tdim - 1, held_fac)
    free = np.setdiff1d(np.arange(ndof), held)

    def mat(form):
        return fem.assemble_matrix(fem.form(form)).to_scipy().tocsr()

    def vec(form):
        return np.array(fem.assemble_vector(fem.form(form)).array, copy=True)

    lin = [r for r in tags if regions[str(r)]["kind"] != "nonlinear"]
    nonl = [r for r in tags if regions[str(r)]["kind"] == "nonlinear"]
    nu_of = {r: 1.0 / (MU0 * float(regions[str(r)].get("mu_r", 1.0) or 1.0)) for r in lin}

    # ---- discrete gradient of the Lagrange space of the same degree (null space of the operator on the free dofs)
    LQ = fem.functionspace(msh, ("Lagrange", order))
    heldQ = fem.locate_dofs_topological(LQ, tdim - 1, held_fac)
    freeQ = np.setdiff1d(np.arange(LQ.dofmap.index_map.size_local), heldQ)
    G = restrict(fem.discrete_gradient(LQ, V).to_scipy(), free, freeQ)
    pt, qt = ufl.TrialFunction(LQ), ufl.TestFunction(LQ)
    KL = restrict(mat(ufl.inner(ufl.grad(pt), ufl.grad(qt)) * ufl.dx), freeQ, freeQ)
    C = restrict(mat(ufl.inner(ufl.grad(pt), v) * ufl.dx), free, freeQ)          # = M G
    dKL = KL.diagonal()

    def poisson(g, rtol):
        y, it, res, st = pcg(KL, g, lambda r_: r_ / dKL, rtol=rtol, maxiter=50000, check=25)
        return y, it, res, st

    def consistent(fv, label, passes=int(job.get("proj_passes", 2))):
        """fv (free dofs) minus its gradient part: G^T f -> 0 (f - C y, KL y = G^T f), twice (one pass leaves the
        Poisson solve's 1e-12 - what failed TEAM 13 on 2026-12-14; job proj_passes = 1 reproduces it)."""
        g0 = float(np.linalg.norm(G.T @ fv))
        if g0 == 0.0:
            return fv
        t1 = time.time()
        its = []
        for _ in range(passes):
            g = G.T @ fv
            if not np.any(g):
                break
            y, it, _res, _st = poisson(g, 1e-12)
            fv = fv - C @ y
            its.append(it)
        g1 = float(np.linalg.norm(G.T @ fv))
        say(f"  {label}: gradient part |G^T f| {g0:.2e} -> {g1:.2e} ({'+'.join(str(i) for i in its)} CG "
            f"iterations, {time.time() - t1:.1f} s)")
        return fv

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
        f += fj
    for r in tags:
        g_ = regions[str(r)]
        if g_["kind"] == "magnet":
            Br = ufl.as_vector([float(q) for q in g_["Br"]])
            f += vec(nu_of[r] * ufl.inner(Br, ufl.curl(v)) * dx(rid[r]))
    # ---- boundary values: n x A = n x (B0 x r / 2) on the outer sphere (and the 'tangential' symmetry planes)
    B0 = np.asarray(job.get("B0", [0, 0, 0]), float)
    x = np.zeros(ndof)
    if np.linalg.norm(B0) > 0:
        g = fem.Function(V)
        g.interpolate(lambda p_: 0.5 * np.cross(B0[None, :], p_.T).T)
        x[held] = np.asarray(g.x.array)[held]
    ff = consistent(f[free], "sources made divergence-free") if np.any(f[free]) else f[free]
    f = np.zeros(ndof)
    f[free] = ff

    say(f"FEniCSx {dolfinx.__version__}: N1curl degree {order}, {ndof} dofs ({len(free)} free), {len(tets)} "
        f"tetrahedra; {len(freeQ)} gradient (Lagrange) unknowns; assembly {time.time() - t0:.1f} s")

    # ---- the lowest-order spaces of the auxiliary-space preconditioner
    hx = None
    if solver_kind == "ams":
        t1 = time.time()
        V1 = V if order == 1 else fem.functionspace(msh, ("N1curl", 1))
        held1 = fem.locate_dofs_topological(V1, tdim - 1, held_fac)
        n1 = V1.dofmap.index_map.size_local
        free1 = np.setdiff1d(np.arange(n1), held1)
        P = None if order == 1 else restrict(fem.interpolation_matrix(V1, V).to_scipy(), free, free1)
        W1 = fem.functionspace(msh, ("Lagrange", 1, (3,)))
        heldW = fem.locate_dofs_topological(W1, tdim - 1, held_fac)
        nW = W1.dofmap.index_map.size_local
        freeW = np.setdiff1d(np.arange(nW), heldW)
        freeW3 = (3 * freeW[:, None] + np.arange(3)[None, :]).ravel()
        Pi = restrict(fem.interpolation_matrix(W1, V1).to_scipy(), free1, freeW3)
        hx = dict(P=P, Pi=Pi, aux=str(job.get("aux", "laplace")))
        if hx["aux"] == "laplace":
            # the scalar P1 space must number the vertices as the vector one does (its blocks)
            Q1 = fem.functionspace(msh, ("Lagrange", 1))
            if not np.array_equal(np.asarray(Q1.dofmap.list), np.asarray(W1.dofmap.list)):
                raise SystemExit("FEniCSx: vertex numbering of the scalar and vector P1 spaces differ")
            DG0 = fem.functionspace(msh, ("DG", 0))
            nu_c = fem.Function(DG0)
            p1, q1 = ufl.TrialFunction(Q1), ufl.TestFunction(Q1)
            hx["ls_form"] = fem.form(nu_c * ufl.inner(ufl.grad(p1), ufl.grad(q1)) * ufl.dx)
            hx["nu_c"] = nu_c
            hx["freeW"] = freeW
        say(f"  auxiliary spaces: {len(free1)} lowest-order edges, {len(freeW3)} vertex unknowns, auxiliary "
            f"operator {hx['aux']} ({time.time() - t1:.1f} s)")
    # reluctivity of every cell (the weight of the auxiliary Laplacian): the linear regions' own; the nonlinear ones
    # follow the current state (cell mean of the quadrature-point values)
    nu_cell = np.array([nu_of.get(tags[c - 1], 1.0 / MU0) for c in cell_reg], float)

    stats = {"cg": [], "pcg_seconds": 0.0, "setup_seconds": 0.0}

    def aux_laplacian():
        if hx is None or hx["aux"] != "laplace":
            return None
        dofs = np.asarray(hx["nu_c"].function_space.dofmap.list).ravel()
        hx["nu_c"].x.array[dofs] = nu_cell
        Lm = fem.assemble_matrix(hx["ls_form"])
        Ls = restrict(Lm.to_scipy(), hx["freeW"], hx["freeW"])
        del Lm
        return Ls

    def solve(A, b, rtol=1e-10, atol=0.0, what="solve"):
        """A (free x free) y = b (b consistent): PCG with the auxiliary-space (or Jacobi) preconditioner. Returns
        (y, ok)."""
        t1 = time.time()
        if hx is not None:
            t2 = time.time()
            prec = AuxSpace(A, hx["P"], hx["Pi"], hx_mode, aux_laplacian())
            setup = time.time() - t2
            label = f"AMS-{hx_mode}/{hx['aux']} (aux {prec.n_aux}, fill {prec.fill / 1e6:.1f} M, setup {setup:.1f} s)"
        else:
            dg = A.diagonal().copy()
            dg[dg <= 0] = 1.0
            prec = (lambda r_: r_ / dg)
            setup = 0.0
            label = "Jacobi"
        y, it, res, st = pcg(A, b, prec, rtol=rtol, atol=atol, maxiter=int(job.get("cg_max", 20000)))
        dt = time.time() - t1
        stats["cg"].append(it)
        stats["pcg_seconds"] += dt - setup
        stats["setup_seconds"] += setup
        ok = st == "ok" or res < 10 * max(rtol, atol / (float(np.linalg.norm(b)) or 1.0))
        say(f"  {what}: CG {len(b)} unknowns, {A.nnz / len(b):.0f} nonzeros per row, {label}: {it} iterations, "
            f"{dt:.1f} s, residual {res:.1e} ({st}" + (f", the true residual rose to {pcg.rise:.1e} x its best"
                                                         if pcg.rise > 10 else "") + ")")
        return y, ok

    def direct(A, b):
        """Sparse LU of A + eps M (regularised on the gradients) - only when it fits: its fill grows ~ N^1.5 (79 M
        entries for 53 k unknowns; TEAM 13's 650 k unknowns took 13.7 GB and paged the PC, 2026-12-14)."""
        need_lu = 24.0 * 6.5 * float(len(b)) ** 1.5
        have_ = _free_bytes()
        if have_ is not None and need_lu > 0.6 * have_ or (cap and need_lu > cap):
            return None
        Mf = restrict(mat(ufl.inner(u, v) * ufl.dx), free, free)
        # regularisation eps M at 1e-9 of the curl-curl scale (median edge h: K ~ nu h, M ~ h^3)
        h_med = float(np.median(np.linalg.norm(X[tets[::7, 0]] - X[tets[::7, 1]], axis=1)))
        eps = 1e-9 * max([1.0 / MU0] + [nu_of[r] for r in lin]) / max(h_med, 1e-12) ** 2
        t1 = time.time()
        lu = spla.splu((A + eps * Mf).tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                       options=dict(SymmetricMode=True))
        y = lu.solve(b)
        say(f"  LU solve {len(b)} unknowns: {time.time() - t1:.1f} s (fill {lu.L.nnz + lu.U.nnz})")
        return y

    iters = 0
    lin_form = None
    for r in lin:
        term = nu_of[r] * ufl.inner(ufl.curl(u), ufl.curl(v)) * dx(rid[r])
        lin_form = term if lin_form is None else lin_form + term
    if not nonl:
        Kh = mat(lin_form)
        b = f[free] - (Kh @ x)[free]
        K = restrict(Kh, free, free)
        del Kh
        b = consistent(b, "load with the boundary values") if np.linalg.norm(B0) > 0 else b
        y, ok = solve(K, b, rtol=1e-10, what="linear")
        if not ok:
            y2 = direct(K, b)
            if y2 is None:
                raise SystemExit("FEniCSx: the iterative solve did not converge and a direct solve does not fit in "
                                 "memory - use a coarser mesh (no result from FEniCSx)")
            y = y2
        x[free] = y
        del K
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
            for r_, cv in curves.items():
                m_ = reg_of_cell == rid[r_]
                nu_v[m_] = cv.nu(bmag[m_])
                if newton:
                    dn[m_] = cv.dnu_db2(bmag[m_])
            nu_q.x.array[dq_s.ravel()] = nu_v.ravel()
            nu_cell[cells_nl] = nu_v.mean(axis=1)
            if newton:
                Tv = nu_v[..., None, None] * np.eye(3)[None, None] + 2 * dn[..., None, None] * Bq[..., :, None] * \
                    Bq[..., None, :]
                T_q.x.array.reshape(-1, 9)[dq_t.ravel()] = Tv.reshape(-1, 9)
            return bmag

        def nl_sum(fn_):
            out = None
            for r_ in nonl:
                t_ = fn_(r_)
                out = t_ if out is None else out + t_
            return out

        a_nl_sec = nl_sum(lambda r_: nu_q * ufl.inner(ufl.curl(u), ufl.curl(v)) * dxq(rid[r_]))
        a_nl_jac = nl_sum(lambda r_: ufl.inner(T_q * ufl.curl(u), ufl.curl(v)) * dxq(rid[r_]))
        L_res = nl_sum(lambda r_: nu_q * ufl.inner(ufl.curl(Ah), ufl.curl(v)) * dxq(rid[r_]))
        if lin_form is not None:
            L_res = L_res + ufl.action(lin_form, Ah)
        jac_form = fem.form(a_nl_jac if lin_form is None else lin_form + a_nl_jac)
        sec_form = fem.form(a_nl_sec if lin_form is None else lin_form + a_nl_sec)
        res_form = fem.form(L_res)

        def assemble_free(form):
            Am = fem.assemble_matrix(form)
            As = restrict(Am.to_scipy(), free, free)
            del Am
            return As

        def residual(xv):
            """r(x) = A(x) x - f on every dof (nu at x); the coefficients are left at x."""
            x[:] = xv
            coeffs(newton=False)
            return np.array(fem.assemble_vector(res_form).array, copy=True) - f

        # start: the curve's largest permeability (a linear solve), then Newton
        for r_, cv in curves.items():
            nu_q.x.array[dq_s[reg_of_cell == rid[r_]].ravel()] = float(np.min(cv.H[1:] / cv.B[1:]))
            nu_cell[cells_nl[reg_of_cell == rid[r_]]] = float(np.min(cv.H[1:] / cv.B[1:]))
        x0 = x.copy()
        A0 = fem.assemble_matrix(sec_form).to_scipy()
        b = f[free] - (A0 @ x0)[free]
        A0 = restrict(A0, free, free)
        if np.linalg.norm(B0) > 0:
            b = consistent(b, "load with the boundary values")
        y, ok = solve(A0, b, rtol=1e-8, what="start (largest permeability)")
        del A0
        if not ok:
            raise SystemExit("FEniCSx: the starting solve did not converge (no result from FEniCSx)")
        x[free] += y
        # the size of the loads (the sources and the applied field's lifting) the residual is measured against
        fn = float(np.linalg.norm(b)) or float(np.linalg.norm(f[free])) or 1.0
        r = residual(x.copy())
        rel = rn0 = float(np.linalg.norm(r[free])) / fn
        tol = float(job.get("newton_tol", 1e-8))
        newton_max = int(job.get("newton_max", 60))
        n_picard = 0
        for it in range(newton_max):
            iters = it + 1
            # inexact Newton: the linear tolerance follows the residual (quadratic convergence kept)
            lt = float(job["newton_cg_rtol"]) if job.get("newton_cg_rtol") else min(1e-3, max(1e-10, 0.1 * rel))
            coeffs(newton=True)
            J = assemble_free(jac_form)
            rhs = -r[free]
            d_free, ok = solve(J, rhs, rtol=lt, atol=1e-3 * tol * fn, what=f"Newton {iters}")
            del J
            kind = "Newton"
            if not ok or float(d_free @ rhs) <= 0:
                # Picard (secant reluctivity, SPD): d = A_s(x)^-1 (f - A_s(x) x) = -A_s^-1 r
                coeffs(newton=False)
                As = assemble_free(sec_form)
                d_free, ok = solve(As, rhs, rtol=max(lt, 1e-6), atol=1e-3 * tol * fn, what=f"Picard {iters}")
                del As
                kind, n_picard = "Picard", n_picard + 1
                if not ok and float(d_free @ rhs) <= 0:
                    raise SystemExit(f"FEniCSx: Newton step {iters} failed (linear solve did not converge, the "
                                     "Picard step neither) - no result from FEniCSx")
            d = np.zeros(ndof)
            d[free] = d_free
            # line search on the energy: phi'(a) = d . r(x + a d), rising in a (convex functional); phi'(0) < 0
            xs = x.copy()
            g0 = float(d[free] @ r[free])
            a_lo, g_lo, a_hi, g_hi = 0.0, g0, None, None
            alpha, n_ls = 1.0, 0
            while True:
                n_ls += 1
                r_try = residual(xs + alpha * d)
                g_a = float(d[free] @ r_try[free])
                # accept: near the minimum, or still going down at the full step (no extrapolation)
                if abs(g_a) <= 0.3 * abs(g0) or (g_a <= 0.0 and a_hi is None) or n_ls >= 12:
                    break
                if g_a > 0.0:
                    a_hi, g_hi = alpha, g_a
                else:
                    a_lo, g_lo = alpha, g_a
                # the minimum lies in (a_lo, a_hi): secant on phi', kept inside the middle 80 % of the bracket
                w_ = a_hi - a_lo
                a_new = a_lo - g_lo * w_ / (g_hi - g_lo)
                alpha = min(max(a_new, a_lo + 0.1 * w_), a_hi - 0.1 * w_)
            r = r_try
            rel = float(np.linalg.norm(r[free])) / fn
            step = alpha * float(np.linalg.norm(d)) / max(float(np.linalg.norm(x)), 1e-300)
            say(f"  {kind} {iters}: residual {rel:.3e} (start {rn0:.3e}), step {step:.3e}, alpha {alpha:.3g} "
                f"({n_ls} residual evaluations)")
            if rel < tol:
                break
            if step < 1e-10:
                # the update is at round-off: an answer only if the equations are met there too (review 2026-12-24:
                # a stalled Newton was counted as converged whatever its residual)
                if rel < 10.0 * tol:
                    say(f"  Newton: the update is at round-off with the residual {rel:.3e} (tolerance {tol:.1e}): "
                        "accepted")
                    break
                raise SystemExit(f"FEniCSx: Newton stalled at step {iters} - the update is at round-off but the "
                                 f"residual is {rel:.3e} (tolerance {tol:.1e}); no result from FEniCSx")
        else:
            raise SystemExit(f"Newton did not converge in {iters} iterations (residual {rel:.3e})")
        say(f"  nonlinear: {iters} steps ({n_picard} Picard), CG iterations {stats['cg']}, CG {stats['pcg_seconds']:.0f} s"
            f" + preconditioner set-up {stats['setup_seconds']:.0f} s")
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
    perm = np.zeros((ncell, 10), np.int64)
    for s0 in range(0, ncell, 50000):
        s1 = min(s0 + 50000, ncell)
        dist = np.linalg.norm(ours[s0:s1, :, None, :] - Pn[s0:s1, None, :, :], axis=3)
        perm[s0:s1] = np.argmin(dist, axis=2)
        if np.take_along_axis(dist, perm[s0:s1, :, None], axis=2).max() > 1e-6 * L_:
            raise SystemExit("element node matching failed")
    Bel = np.zeros((len(tets), 10, 3))
    Bel[oci] = np.take_along_axis(Bn, perm[:, :, None], axis=1)
    np.savez_compressed(job["out"], B_el=Bel, solver=f"FEniCSx {dolfinx.__version__} N1curl-{order}",
                        ndof=ndof, newton=iters, seconds=time.time() - t0, cg=np.asarray(stats["cg"], int))
    say(f"done in {time.time() - t0:.1f} s")


if __name__ == "__main__":
    main(sys.argv[1])
