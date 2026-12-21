"""FEniCSx full-wave solver (time-harmonic Maxwell, E field, Nedelec first-kind N1curl elements).

Runs with the Python of the Windows solver pack (conda-forge DOLFINx 0.11, no PETSc) or WSL's DOLFINx. Self-contained
apart from fw_core.py (this folder) and ss_jit.py (../structural, the GCC form compiler on Windows):

    python fx_fullwave.py job.json

DOLFINx on Windows is built without complex kernels (FFCx refuses C99 _Complex on win32), so every form is REAL and the
complex system is put together with SciPy from real matrices with complex factors:

    A(k0) = K - k0^2 sum_b eps_b(k0) M_b - sum_g B_g(k0) G_g ,   A E = -sum L-terms
    K = (1/mu_r) curl u . curl v,  M_b = u . v on body b,  G_g = (n x u).(n x v) on boundary group g

(exp(-i omega t); Elmer VectorHelmholtz's form and sign, fw_core.py). Perfect conductors: the tangential trace is held
at zero (their dofs are removed). Eigenmodes of closed cavities: K x = k0^2 M x by shift-and-invert (ARPACK).
Every solution is L2-projected onto nodal (P2) fields E and Hn = eta0 H = curl E / (i k0 mu_r) at the mesh nodes -
the same nodal fields Elmer's VectorHelmholtzCalcFields gives, so both solvers are post-processed by the same code.
"""
import json
import os
import sys
import time

import numpy as np


EIG_NULL = 1e-4               # x the shift: below it an eigenvalue k^2 is the null space (a gradient field), not a mode


def _setup():
    here = os.path.dirname(os.path.abspath(__file__))
    for d in (here, os.path.join(os.path.dirname(here), "structural")):
        if d not in sys.path:
            sys.path.insert(0, d)
    if sys.platform == "win32":
        import ss_jit
        ss_jit.install()


_LOG = []


def say(*a, **_kw):
    """Print and append to <out>.progress.log (the run's progress is readable while it runs)."""
    msg = " ".join(str(x) for x in a)
    print(msg, flush=True)
    if _LOG:
        with open(_LOG[0], "a", encoding="utf-8") as fh:
            fh.write(msg + "\n")


class _Iter:
    """GMRES with an incomplete-LU preconditioner (SuperLU's ILUTP), for systems where the full LU is slow; a solve
    that does not reach the tolerance falls back to the full LU (never an unconverged answer)."""

    def __init__(self, A, spla, sps):
        self.A, self.spla, self.sps = A, spla, sps
        self.ilu = spla.spilu(A, drop_tol=1e-5, fill_factor=12, permc_spec="MMD_AT_PLUS_A")
        self.M = spla.LinearOperator(A.shape, self.ilu.solve, dtype=complex)
        self.lu = None
        self.iters = []

    def solve(self, b):
        n_it = [0]

        def cb(_r):
            n_it[0] += 1
        nb = float(np.linalg.norm(b)) or 1.0
        x, info = self.spla.gmres(self.A, b, M=self.M, rtol=1e-10, atol=0.0, restart=150, maxiter=2,
                                  callback=cb, callback_type="pr_norm")
        if info != 0 or np.linalg.norm(self.A @ x - b) > 1e-8 * nb:
            if self.lu is None:
                say(f"    GMRES did not converge in {n_it[0]} iterations: full LU")
                self.lu = _lu(self.A, self.spla)
            return self.lu.solve(b)
        self.iters.append(n_it[0])
        return x


def _free_bytes():
    try:
        import psutil
        return float(psutil.virtual_memory().available)
    except Exception:  # noqa: BLE001
        return 0.0


def _lu(A, spla):
    """Sparse LU of the (complex symmetric) system: symmetric mode - the fill-reducing order of A + A^T kept and
    pivots taken on the diagonal while they are not too small - which keeps the fill of a symmetric pattern low
    (SuperLU's default partial pivoting destroys the ordering)."""
    # refuse what would not fit instead of paging the computer. Factors measured on antenna meshes: 84 million entries for
    # 97,000 unknowns = 19 n^(4/3); 24 bytes each, half as much again while factorising
    need = 20.0 * A.shape[0] ** (4 / 3) * 24.0 * 1.5
    have = _free_bytes()
    if have and need > 0.85 * have:
        raise SystemExit(f"FEniCSx: this mesh ({A.shape[0]:,} unknowns) needs about {need / 1e9:.1f} GB of memory and "
                         f"{have / 1e9:.1f} GB is free - use fewer elements per wavelength, first-order elements or a "
                         "smaller model, or close other programs")
    return spla.splu(A, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.01,
                     options=dict(SymmetricMode=True))


def _factor(A, spla, sps, method):
    if method == "ilu":
        return _Iter(A, spla, sps)
    return _lu(A, spla)


def main(job_path):
    _setup()
    from mpi4py import MPI
    import basix.ufl
    import ufl
    import dolfinx
    from dolfinx import fem, mesh as dmesh, cpp
    import scipy.sparse as sps
    import scipy.sparse.linalg as spla
    from scipy.spatial import cKDTree

    t0 = time.time()
    job = json.load(open(job_path, encoding="utf-8"))
    _LOG[:] = [job["out"] + ".progress.log"]
    open(_LOG[0], "w").close()
    z = np.load(job["mesh"])
    X, tets, tb, tris, tf = z["nodes"], z["tets"][:, :4], z["tet_body"], z["tris"], z["tri_face"]
    order = int(job.get("order", 2))
    cells = tets.astype(np.int64)
    domain_el = basix.ufl.element("Lagrange", "tetrahedron", 1, shape=(3,))
    msh = dmesh.create_mesh(MPI.COMM_SELF, cells, domain_el, X)
    tdim = 3
    msh.topology.create_connectivity(tdim - 1, tdim)
    # cell tags: the region (body) of every element
    ncell = msh.topology.index_map(tdim).size_local
    oci = np.asarray(msh.topology.original_cell_index)[:ncell]
    regions = sorted(int(r) for r in job["regions"])
    rid = {r: i + 1 for i, r in enumerate(regions)}
    ct = dmesh.meshtags(msh, tdim, np.arange(ncell, dtype=np.int32),
                        np.array([rid[int(tb[i])] for i in oci], np.int32))
    dx = ufl.Measure("dx", domain=msh, subdomain_data=ct)
    # boundary facets tagged with the CAD face numbers (facet centroid == our triangle centroid)
    bfac = dmesh.exterior_facet_indices(msh.topology)
    f2v = dmesh.entities_to_geometry(msh, tdim - 1, bfac)[:, :3]
    fc = msh.geometry.x[f2v].mean(axis=1)
    tc = X[tris].mean(axis=1)
    d, idx = cKDTree(tc).query(fc)
    L = float(np.linalg.norm(X.max(0) - X.min(0)))
    if d.max() > 1e-6 * L:
        raise SystemExit(f"facet/face matching failed (max distance {d.max():.3g})")
    ftag = tf[idx].astype(np.int64)
    # face numbers above int32: renumber for the meshtags
    fu = sorted(set(int(x) for x in ftag))
    fid = {f: i + 1 for i, f in enumerate(fu)}
    order_f = np.argsort(bfac)
    mt = dmesh.meshtags(msh, tdim - 1, bfac[order_f], np.array([fid[int(x)] for x in ftag[order_f]], np.int32))
    ds = ufl.Measure("ds", domain=msh, subdomain_data=mt)

    def dsum(faces):
        ids = [fid[int(f)] for f in faces if int(f) in fid]
        if not ids:
            return None
        return sum((ds(i) for i in ids[1:]), ds(ids[0]))

    V = fem.functionspace(msh, ("N1curl", order))
    u, v = ufl.TrialFunction(V), ufl.TestFunction(V)
    n = ufl.FacetNormal(msh)

    def mat(form):
        A = fem.assemble_matrix(fem.form(form))
        return A.to_scipy().tocsr()

    def vec(form):
        b = fem.assemble_vector(fem.form(form))
        return np.array(b.array, copy=True)

    mu = {r: float(job["regions"][str(r)].get("mu", 1.0)) for r in regions}
    K = None
    for r in regions:
        Kr = mat(ufl.inner(ufl.curl(u), ufl.curl(v)) / mu[r] * dx(rid[r]))
        K = Kr if K is None else K + Kr
    Mb = {r: mat(ufl.inner(u, v) * dx(rid[r])) for r in regions}
    groups = []
    for g in job.get("robin", []):
        m_ = dsum(g["faces"])
        if m_ is None:
            continue
        groups.append((mat(ufl.inner(ufl.cross(n, u), ufl.cross(n, v)) * m_), g))
    ndof = K.shape[0]
    pec = [fid[int(f)] for f in job.get("pec", []) if int(f) in fid]
    held = np.zeros(0, np.int32)
    if pec:
        held = fem.locate_dofs_topological(V, tdim - 1, mt.indices[np.isin(mt.values, pec)])
    free = np.setdiff1d(np.arange(ndof), held)
    say(f"FEniCSx {dolfinx.__version__}: N1curl degree {order}, {ndof} dofs ({len(free)} free), "
          f"{len(tets)} tetrahedra, assembly {time.time() - t0:.1f} s", flush=True)

    # nodal (P1) projection: E -> P1 vector, Hn from curl E
    # nodal fields: P2 on the linear geometry = the mesh's corner + straight mid-edge nodes (fwmesh.py); one scalar
    # space per component (DOLFINx's Python assembler takes no mixed block sizes)
    W = fem.functionspace(msh, ("Lagrange", 2))
    w, wt = ufl.TestFunction(W), ufl.TrialFunction(W)
    Mw = mat(wt * w * ufl.dx)
    luW = spla.splu(sps.csc_matrix(Mw))
    CE = [mat(u[c] * w * ufl.dx) for c in range(3)]                 # (nW, ndof) each
    CH = []
    for c in range(3):
        acc = None
        for r in regions:
            c_ = mat(ufl.curl(u)[c] * w / mu[r] * dx(rid[r]))
            acc = c_ if acc is None else acc + c_
        CH.append(acc)
    coords = W.tabulate_dof_coordinates()
    dd, nidx = cKDTree(coords).query(X)
    if dd.max() > 1e-6 * L:
        raise SystemExit("dof/node matching failed")

    def nodal(x, k0):
        e = np.stack([luW.solve(C @ x.real) + 1j * luW.solve(C @ x.imag) for C in CE], axis=1)
        h = np.stack([luW.solve(C @ x.real) + 1j * luW.solve(C @ x.imag) for C in CH], axis=1) / (1j * k0)
        return e[nidx], h[nidx]

    out = {"solver": f"FEniCSx {dolfinx.__version__} N1curl-{order}", "ndof": ndof}
    # ---------------------------------------------------------------- eigenmodes (closed cavity)
    eg = job.get("eigen")
    if eg:
        # (K - sum B G) x = k0^2 (sum eps M) x: walls of finite conductivity (Robin B at the reference wavenumber)
        # and lossy dielectrics make it complex (non-Hermitian); lossless: the symmetric solver
        Kc = K.astype(complex)
        for G, g in groups:
            Kc = Kc - complex(*g["B"][0]) * G
        Mc = sum(Mb[r] * complex(*job["regions"][str(r)]["eps"][0]) for r in regions)
        lossy = bool(groups) or any(abs(job["regions"][str(r)]["eps"][0][1]) > 0 for r in regions)
        Kf = (Kc if lossy else K)[free][:, free].tocsc()
        Mf = (Mc if lossy else Mc.real)[free][:, free].tocsc()
        nev, sig = int(eg["n"]), float(eg["shift"])
        extra = 12
        while True:
            kk = min(nev + extra, len(free) - 2)
            if lossy:
                vals, vecs = spla.eigs(Kf, k=kk, M=Mf, sigma=sig, which="LM", tol=1e-10)
            else:
                vals, vecs = spla.eigsh(Kf, k=kk, M=Mf, sigma=sig, which="LM", tol=1e-10)
            # the null space (gradients, k^2 = 0 to round-off) is dropped, nothing else. The values found are the nearest
            # to the shift: every one below 2 x the shift is among them once the farthest lies at least as far as 0
            # (found 2026-12-21: modes below 0.05 x the shift were dropped - the lowest ones of a re-entrant cavity)
            keep = [i for i in range(len(vals)) if vals[i].real > EIG_NULL * sig]
            complete = float(np.max(np.abs(vals - sig))) >= sig * (1 - 1e-3)
            if (len(keep) >= nev and complete) or extra >= 300:
                break
            extra *= 3
        keep = sorted(keep, key=lambda i: vals[i].real)[:nev]
        lams = [complex(vals[i]) for i in keep]
        xs = [vecs[:, i] for i in keep]
        metal = [(G, g) for G, g in groups if g.get("kind") == "metal"]
        if metal:
            # the walls' impedance depends on frequency (Zs ~ sqrt(omega)): each mode once more with the Robin term
            # at its own wavenumber, the eigenvalue nearest the first estimate (a fixed-point step; Im k << Re k)
            import fw_core
            # (modes closer than 1e-3 - a sphere's three-fold mode split by the faceted wall - are refined together,
            # or one refinement per mode could return the same mode twice)
            order_ = sorted(range(len(lams)), key=lambda q: lams[q].real)
            clusters, cur = [], [order_[0]]
            for q in order_[1:]:
                if lams[q].real - lams[cur[-1]].real < 1e-3 * lams[q].real:
                    cur.append(q)
                else:
                    clusters.append(cur)
                    cur = [q]
            clusters.append(cur)
            for cl in clusters:
                lam0 = complex(np.mean([lams[q] for q in cl]))
                kq = float(np.sqrt(lam0.real))
                Kq = K.astype(complex)
                for G, g in groups:
                    if g.get("kind") == "metal":
                        zs = (1 - 1j) * np.sqrt(kq * fw_core.C0_MM * fw_core.MU0 / (2 * float(g["sigma"])))
                        Kq = Kq - (1j * kq * fw_core.ETA0 / zs) * G
                    else:
                        Kq = Kq - complex(*g["B"][0]) * G
                v1, x1 = spla.eigs(Kq[free][:, free].tocsc(), k=len(cl), M=Mf, sigma=lam0, which="LM", tol=1e-12)
                o1 = np.argsort(v1.real)
                for q, j in zip(sorted(cl, key=lambda q: lams[q].real), o1):
                    lams[q], xs[q] = complex(v1[j]), x1[:, j]
            out["eig_at_own_k"] = True
        out["eig_k2"] = np.array(lams)
        Es, Hs = [], []
        for lam_, xv in zip(lams, xs):
            x = np.zeros(ndof, complex)
            x[free] = xv
            e, h = nodal(x, np.sqrt(lam_.real))
            Es.append(e)
            Hs.append(h)
        out["eig_E"], out["eig_H"] = np.array(Es, np.complex64), np.array(Hs, np.complex64)
        say(f"eigenmodes: {np.sqrt(out['eig_k2'])} 1/mm ({time.time() - t0:.1f} s)")
    # ---------------------------------------------------------------- driven sweep
    k0s = [float(k) for k in job.get("k0", [])]
    excs = job.get("exc", [])
    if k0s and excs:
        xc = ufl.SpatialCoordinate(msh)
        # port loads: the mode e0 is real -> one vector per port term (its complex amplitude per frequency later)
        cache = {}

        def e0_of(p):
            if p["kind"] == "rect":
                uu, vv, o = (np.asarray(p[k_], float) for k_ in ("u", "v", "o"))
                uu, vv = uu / np.linalg.norm(uu), vv / np.linalg.norm(vv)
                s = sum(float(uu[i]) * (xc[i] - float(o[i])) for i in range(3))
                amp = float(np.sqrt(2.0 / (float(p["a"]) * float(p["b"]))))
                return amp * ufl.sin(np.pi * s / float(p["a"])) * ufl.as_vector([float(x_) for x_ in vv])
            c, nn = np.asarray(p["c"], float), np.asarray(p["n"], float)
            nn = nn / np.linalg.norm(nn)
            dv = xc - ufl.as_vector([float(x_) for x_ in c])
            nv = ufl.as_vector([float(x_) for x_ in nn])
            dv = dv - ufl.dot(dv, nv) * nv
            amp = float(1.0 / np.sqrt(2 * np.pi * np.log(float(p["ro"]) / float(p["ri"]))))
            return amp * dv / ufl.dot(dv, dv)

        def port_vec(term):
            key = json.dumps(term["port"], sort_keys=True) + str(term["faces"])
            if key not in cache:
                cache[key] = vec(ufl.inner(e0_of(term["port"]), ufl.cross(ufl.cross(n, v), n)) * dsum(term["faces"]))
            return cache[key]

        def port_int(term, fr, fi):
            e0 = e0_of(term["port"])
            m_ = dsum(term["faces"])
            return complex(fem.assemble_scalar(fem.form(ufl.inner(fr, e0) * m_)),
                           fem.assemble_scalar(fem.form(ufl.inner(fi, e0) * m_)))

        # incident plane wave: SCATTERED-FIELD formulation (the incident wave is never propagated through the mesh,
        # so its own discretisation error does not show up as scattering): unknown Es = E - Einc with
        #   perfect conductors: Es_t = -Einc_t (held dofs, interpolated);  dielectrics: source k0^2 (eps - 1) Einc;
        #   absorbing sphere: homogeneous.  (A total-field run left |r Es| = 1.15 V of spurious backscatter in an
        #   empty sphere at 5 elements per wavelength, 12 % of a ka = 1 conductor's; 2026-12-13.)
        kc_ = fem.Constant(msh, 0.0)
        khat_ = fem.Constant(msh, np.zeros(3))
        pol_ = fem.Constant(msh, np.zeros(3))
        src_forms = {}

        def plane_setup(pw, k0):
            kh = np.asarray(pw["dir"], float)
            kh = kh / np.linalg.norm(kh)
            p = np.asarray(pw["pol"], float)
            p = p - kh * (p @ kh)
            p = p / np.linalg.norm(p) * float(pw.get("E0", 1.0))
            kc_.value = k0
            khat_.value[:] = kh
            pol_.value[:] = p
            return kh, p

        def plane_source(i, k0):
            """sum over dielectric regions of k0^2 (eps_r - 1) integral Einc . v (complex)."""
            ph = kc_ * ufl.dot(khat_, xc)
            out_ = np.zeros(ndof, complex)
            for r in regions:
                er = complex(*job["regions"][str(r)]["eps"][i])
                if abs(er - 1.0) < 1e-14:
                    continue
                if r not in src_forms:
                    src_forms[r] = (fem.form(ufl.cos(ph) * ufl.inner(pol_, v) * dx(rid[r])),
                                    fem.form(ufl.sin(ph) * ufl.inner(pol_, v) * dx(rid[r])))
                fr_, fi_ = src_forms[r]
                vr = np.array(fem.assemble_vector(fr_).array, copy=True)
                vi = np.array(fem.assemble_vector(fi_).array, copy=True)
                out_ += k0 * k0 * (er - 1.0) * (vr + 1j * vi)
            return out_

        def plane_dirichlet(kh, p, k0):
            """-Einc interpolated into the edge space (only the held, conductor dofs are used)."""
            gr, gi = fem.Function(V), fem.Function(V)
            gr.interpolate(lambda x: -np.outer(p, np.cos(k0 * (kh @ x))))
            gi.interpolate(lambda x: -np.outer(p, np.sin(k0 * (kh @ x))))
            return np.asarray(gr.x.array) + 1j * np.asarray(gi.x.array)

        def inc_nodal(kh, p, k0):
            ph = np.exp(1j * k0 * (X @ kh))
            return ph[:, None] * p[None, :], ph[:, None] * np.cross(kh, p)[None, :]

        nN = len(X)
        method = job.get("linear", os.environ.get("FX_LINEAR", "auto"))
        if method == "auto":
            method = "direct" if len(free) <= 150000 else "ilu"
        Eall = np.zeros((len(k0s), len(excs), nN, 3), np.complex64)
        Hall = np.zeros_like(Eall)
        for i, k0 in enumerate(k0s):
            A = K.astype(complex)
            for r in regions:
                er = complex(*job["regions"][str(r)]["eps"][i])
                A = A - k0 * k0 * er * Mb[r]
            for G, g in groups:
                A = A - complex(*g["B"][i]) * G
            A = A.tocsr()
            Af = sps.csc_matrix(A[free][:, free])
            if os.environ.get("FX_DUMP"):
                sps.save_npz(os.environ["FX_DUMP"], Af)
            t1 = time.time()
            lu = _factor(Af, spla, sps, method)
            for j, ex in enumerate(excs):
                b = np.zeros(ndof, complex)
                x = np.zeros(ndof, complex)
                plane = None
                for term in ex["terms"]:
                    if term["kind"] == "port":
                        b -= complex(*term["amp"][i]) * port_vec(term)
                    elif term["kind"] == "plane":
                        plane = plane_setup(term["pw"], k0)
                        b += plane_source(i, k0)
                        if len(held):
                            x[held] = plane_dirichlet(plane[0], plane[1], k0)[held]
                if plane is not None and len(held):
                    b = b - A[:, held] @ x[held]            # lifting of the held (conductor) values
                x[free] = lu.solve(b[free])
                Eall[i, j], Hall[i, j] = nodal(x, k0)
                if plane is not None:                       # total field = scattered + incident
                    ei, hi = inc_nodal(plane[0], plane[1], k0)
                    Eall[i, j] += ei
                    Hall[i, j] += hi
                if os.environ.get("FX_PORTCHECK"):
                    # diagnostic: the port amplitudes from the finite-element field itself (no nodal projection)
                    fr, fi = fem.Function(V), fem.Function(V)
                    fr.x.array[:], fi.x.array[:] = x.real, x.imag
                    amps = [port_int(t_, fr, fi) for e_ in excs for t_ in e_["terms"] if t_["kind"] == "port"]
                    say("    port integrals (FE field):", [f"{abs(a_):.5f}" for a_ in amps])
            say(f"  k0 {k0:.6g}/mm: {'ILU-GMRES' if isinstance(lu, _Iter) else 'LU'} "
                  f"{('(iterations ' + str(lu.iters) + ') ') if isinstance(lu, _Iter) else ''}"
                  f"solved {len(excs)} excitation(s) in {time.time() - t1:.1f} s", flush=True)
        out["E"], out["H"] = Eall, Hall
    out["seconds"] = time.time() - t0
    np.savez_compressed(job["out"], **out)


if __name__ == "__main__":
    main(sys.argv[1])
