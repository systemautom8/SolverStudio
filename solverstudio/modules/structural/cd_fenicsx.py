"""FEniCSx solver of the composite damage study (structural/composite_damage.py has the job format and the algorithm).
Self-contained (no SolverStudio imports): runs with the Python of the Windows solver pack (DOLFINx 0.11, forms compiled
by the pack's GCC through ss_jit.py; SciPy does the linear algebra).

    python cd_fenicsx.py cd_job.json

Written separately from the scikit-fem solver (cd_skfem.py) and the CLT reference (clt.py): its own ply law (Hashin
and Puck initiation, ply discount, Lapczyk-Hurtado softening), its own rotation of the stiffness (Bond matrix of the
element's material axes), the stiffness form in UFL with the damaged stiffness as a piecewise-constant (DG0) 6 x 6
(3-D) or 3 x 3 (2-D membrane A) tensor, strains at the element centroids from a DOLFINx Expression, element volumes
from an assembled DG0 form, loads as facet integrals over tagged facets.
C6 follow-up: exponential softening (Maimi et al.), the crack band choice (lower / keep the strength), residual
thermal stress (a DG0 thermal-stress field in a UFL load form; the first failure on the thermal + load path from the
exact roots of Hashin's quadratics, Puck by bisection), Anderson-mixed secant iterations and step halving under a
driven displacement, viscous regularisation ("visc"), the optional mesh array "cb_lower" (only those elements take
the crack band's lowered strength) - written independently of cd_skfem.py / clt.py.
"""
import json
import os
import sys
import time

import numpy as np
import scipy.sparse as sps
import scipy.sparse.linalg as spla

DMAX = 1.0 - 1e-6


def log(msg):
    print(msg, flush=True)


# ------------------------------------------------------------------------------------------ ply law (own copy)
class Ply:
    def __init__(self, m):
        self.m = m
        E1, E2, n12, G = m["E1"], m["E2"], m["nu12"], m["G12"]
        n21 = n12 * E2 / E1
        dd = 1.0 - n12 * n21
        self.Q = np.array([[E1 / dd, n12 * E2 / dd, 0.0], [n12 * E2 / dd, E2 / dd, 0.0], [0.0, 0.0, G]])

    def Qd(self, df, dm, ds):
        """Damaged plane-stress stiffness (MLT): (1/D) [[(1-df) E1, (1-df)(1-dm) nu21 E1, 0], [.., (1-dm) E2, 0],
        [0, 0, D (1-ds) G]], D = 1 - (1-df)(1-dm) nu12 nu21; arrays (n,) -> (n, 3, 3)."""
        m = self.m
        E1, E2, n12, G = m["E1"], m["E2"], m["nu12"], m["G12"]
        n21 = n12 * E2 / E1
        a, b = 1 - df, 1 - dm
        D = 1 - a * b * n12 * n21
        out = np.zeros(np.shape(df) + (3, 3))
        out[..., 0, 0] = a * E1 / D
        out[..., 1, 1] = b * E2 / D
        out[..., 0, 1] = out[..., 1, 0] = a * b * n21 * E1 / D
        out[..., 2, 2] = (1 - ds) * G
        return out

    def lam_hashin(self, s):
        """Load factor of the four Hashin modes (n, 4) for effective stresses s (n, 3)."""
        m = self.m
        s1, s2, t = s[:, 0], s[:, 1], s[:, 2]
        out = np.full((len(s), 4), np.inf)
        with np.errstate(divide="ignore", invalid="ignore"):
            q = (s1 / m["Xt"]) ** 2 + m["alpha"] * (t / m["S12"]) ** 2
            out[:, 0] = np.where((s1 >= 0) & (q > 0), q ** -0.5, np.inf)
            out[:, 1] = np.where(s1 < 0, m["Xc"] / np.abs(np.where(s1 < 0, s1, -1.0)), np.inf)
            q = (s2 / m["Yt"]) ** 2 + (t / m["S12"]) ** 2
            out[:, 2] = np.where((s2 >= 0) & (q > 0), q ** -0.5, np.inf)
            A = (s2 / (2 * m["ST"])) ** 2 + (t / m["S12"]) ** 2
            B = ((m["Yc"] / (2 * m["ST"])) ** 2 - 1) * s2 / m["Yc"]
            root = 2.0 / (B + np.sqrt(B * B + 4 * A))           # = (-B + sqrt(B^2 + 4A)) / (2A), stable
            out[:, 3] = np.where(s2 < 0, root, np.inf)
        return out

    def F_hashin(self, s):
        m = self.m
        s1, s2, t = s[:, 0], s[:, 1], s[:, 2]
        F = np.zeros((len(s), 4))
        F[:, 0] = np.where(s1 >= 0, (s1 / m["Xt"]) ** 2 + m["alpha"] * (t / m["S12"]) ** 2, 0)
        F[:, 1] = np.where(s1 < 0, (s1 / m["Xc"]) ** 2, 0)
        F[:, 2] = np.where(s2 >= 0, (s2 / m["Yt"]) ** 2 + (t / m["S12"]) ** 2, 0)
        F[:, 3] = np.where(s2 < 0, (s2 / (2 * m["ST"])) ** 2 + ((m["Yc"] / (2 * m["ST"])) ** 2 - 1) * s2 / m["Yc"]
                           + (t / m["S12"]) ** 2, 0)
        return F

    def lam_puck(self, s):
        """Load factors in the mode order (ft, fc, mt, mc): fibre fracture |s1| / X, inter-fibre fracture A (s2 >= 0),
        B or C (s2 < 0) - all of degree 1 in the stresses."""
        m = self.m
        s1, s2, t = s[:, 0], s[:, 1], np.abs(s[:, 2])
        S, Yt, Yc, pp, pm = m["S12"], m["Yt"], m["Yc"], m["p_pl_t"], m["p_pl_c"]
        RA = S / (2 * pm) * (np.sqrt(1 + 2 * pm * Yc / S) - 1)
        pnn = pm * RA / S
        tc = S * np.sqrt(1 + 2 * pnn)
        out = np.full((len(s), 4), np.inf)
        with np.errstate(divide="ignore", invalid="ignore"):
            out[:, 0] = np.where(s1 > 0, m["Xt"] / np.where(s1 > 0, s1, 1.0), np.inf)
            out[:, 1] = np.where(s1 < 0, m["Xc"] / np.where(s1 < 0, -s1, 1.0), np.inf)
            fa = np.sqrt((t / S) ** 2 + ((1 - pp * Yt / S) * s2 / Yt) ** 2) + pp * s2 / S
            fb = (np.sqrt(t ** 2 + (pm * s2) ** 2) + pm * s2) / S
            neg = np.where(s2 < 0, -s2, 1.0)
            fc = ((t / (2 * (1 + pnn) * S)) ** 2 + (s2 / Yc) ** 2) * Yc / neg
            modeB = np.abs(s2) * tc <= RA * t
            out[:, 2] = np.where((s2 >= 0) & (fa > 0), 1.0 / np.where(fa > 0, fa, 1.0), np.inf)
            fneg = np.where(modeB, fb, fc)
            out[:, 3] = np.where((s2 < 0) & (fneg > 0), 1.0 / np.where(fneg > 0, fneg, 1.0), np.inf)
        return out


    def first_failure(self, sa, sb, which, x0=0.0):
        """(n, 4) the smallest load factor x >= x0 at which each mode fails when the effective stress is
        sa + x sb (residual thermal stress + load): Hashin exactly - each mode is a quadratic in x on the interval
        where its sign condition holds (a convex quadratic: the stress leaves the mode's ellipse at its larger root);
        Puck by bisection of its exposure on that interval (convex too: it is left once)."""
        n = len(sa)
        out = np.full((n, 4), np.inf)
        for m in range(4):
            c = 0 if m < 2 else 1
            a_c, b_c = sa[:, c], sb[:, c]
            # active interval [lo, hi] of the mode: s_c >= 0 for ft / mt, s_c < 0 for fc / mc
            lo = np.full(n, float(x0))
            hi = np.full(n, np.inf)
            with np.errstate(divide="ignore", invalid="ignore"):
                xz = -a_c / b_c
            want_pos = m in (0, 2)
            grows = b_c > 0 if want_pos else b_c < 0
            ends = b_c < 0 if want_pos else b_c > 0
            lo = np.where(grows, np.maximum(lo, xz), lo)
            hi = np.where(ends, np.minimum(hi, xz), hi)
            never = (b_c == 0) & ((a_c < 0) if want_pos else (a_c >= 0))
            ok = (lo < hi) & ~never
            if which == "hashin":
                out[:, m] = self._hashin_root(m, sa, sb, lo, hi, ok)
            else:
                out[:, m] = self._bisect(m, sa, sb, lo, hi, ok, x0)
        return out

    def _hashin_root(self, m, sa, sb, lo, hi, ok):
        """Mode m of Hashin along sa + x sb: F(x) = qa x^2 + qb x + qc (F = 1 at failure)."""
        p = self.m
        a1, a2, a3 = sa[:, 0], sa[:, 1], sa[:, 2]
        b1, b2, b3 = sb[:, 0], sb[:, 1], sb[:, 2]
        S, al = p["S12"], p["alpha"]
        if m == 0:
            qa = (b1 / p["Xt"]) ** 2 + al * (b3 / S) ** 2
            qb = 2 * (a1 * b1 / p["Xt"] ** 2 + al * a3 * b3 / S ** 2)
            qc = (a1 / p["Xt"]) ** 2 + al * (a3 / S) ** 2
        elif m == 1:
            qa, qb, qc = (b1 / p["Xc"]) ** 2, 2 * a1 * b1 / p["Xc"] ** 2, (a1 / p["Xc"]) ** 2
        elif m == 2:
            qa = (b2 / p["Yt"]) ** 2 + (b3 / S) ** 2
            qb = 2 * (a2 * b2 / p["Yt"] ** 2 + a3 * b3 / S ** 2)
            qc = (a2 / p["Yt"]) ** 2 + (a3 / S) ** 2
        else:
            k2 = 1.0 / (2 * p["ST"]) ** 2
            k1 = ((p["Yc"] / (2 * p["ST"])) ** 2 - 1) / p["Yc"]
            qa = k2 * b2 ** 2 + (b3 / S) ** 2
            qb = 2 * k2 * a2 * b2 + k1 * b2 + 2 * a3 * b3 / S ** 2
            qc = k2 * a2 ** 2 + k1 * a2 + (a3 / S) ** 2
        xs = np.where(ok, lo, 0.0)
        F_lo = qa * xs ** 2 + qb * xs + qc
        res = np.full(len(lo), np.inf)
        res = np.where(ok & (F_lo >= 1.0), lo, res)
        with np.errstate(divide="ignore", invalid="ignore"):
            disc = qb * qb - 4 * qa * (qc - 1.0)
            big = np.where(qa > 0, (-qb + np.sqrt(np.maximum(disc, 0.0))) / (2 * qa),
                           np.where(qb > 0, (1.0 - qc) / qb, np.inf))
        big = np.where((qa > 0) & (disc < 0), np.inf, big)
        cross = ok & (F_lo < 1.0) & (big >= lo) & (big < hi)
        return np.where(cross, big, res)

    def _bisect(self, m, sa, sb, lo, hi, ok, x0):
        """Mode m of Puck along sa + x sb: its exposure (1 / load factor) leaves 1 once on [lo, hi)."""
        def expo(x):
            lam = self.lam_puck(sa + x[:, None] * sb)[:, m]
            return np.where(np.isfinite(lam), 1.0 / lam, 0.0)
        tiny = 1e-13 * np.maximum(np.abs(np.where(ok, lo, 0.0)), 1.0)
        xa = np.where(ok, np.where(lo > x0, lo + tiny, lo), 0.0)
        top = np.where(ok, np.minimum(hi, 1e12) - tiny, 0.0)
        res = np.full(len(lo), np.inf)
        e_a = expo(xa)
        res = np.where(ok & (e_a >= 1.0), np.where(ok, lo, 0.0), res)
        live = ok & (e_a < 1.0)
        width = np.ones(len(lo))
        xb = np.minimum(xa + width, top)
        found = np.zeros(len(lo), bool)
        for _ in range(300):
            if not live.any():
                break
            e_b = expo(np.where(live, xb, xa))
            hit = live & (e_b >= 1.0)
            found |= hit
            stop = live & ~hit & (xb >= top)
            live &= ~hit & ~stop
            xa = np.where(live, xb, xa)
            width = np.where(live, width * 2.0, width)
            xb = np.where(live, np.minimum(xa + width, top), xb)
        for _ in range(300):
            if not found.any():
                break
            mid = 0.5 * (xa + xb)
            em = expo(np.where(found, mid, xa))
            up = found & (em >= 1.0)
            xb = np.where(up, mid, xb)
            xa = np.where(found & ~up, mid, xa)
            if not np.any(found & (xb - xa > 1e-15 * np.abs(xb))):
                break
        return np.where(found, xb, res)


def mode_damage(d4, s):
    """(df, dm, ds) arrays from the mode damages (n, 4) and the effective stress signs."""
    df = np.where(s[:, 0] >= 0, d4[:, 0], d4[:, 1])
    dm = np.where(s[:, 1] >= 0, d4[:, 2], d4[:, 3])
    ds = np.minimum(1 - np.prod(1 - d4, axis=1), DMAX)
    return df, dm, ds


def cdm_damage(hist, e, s, ply, Lc, commit, law="linear", eta=0.0, dt=0.0):
    """Softening per mode in the equivalent displacement: initiation where Hashin's index reaches 1 (delta0, sigma0
    on the initiation surface), delta_f = 2 G / sigma0; law "linear" (Lapczyk-Hurtado / Abaqus): stress falls
    linearly to zero at delta_f; law "exponential" (Maimi et al., NASA/TM-2006-214282 eqs. 33, 38): the stress falls
    as exp(-A (delta / delta0 - 1)) with A chosen for the same energy G per unit crack area,
    A = 2 sigma0 delta0 / (2 G - sigma0 delta0). A too large element has its strength lowered to sqrt(2 E G / Lc)
    (crack band, research 10) - or keeps it (hist["r"] = 1) - and drops at once when its energy cannot hold."""
    m = ply.m
    pos = lambda x: np.maximum(x, 0)  # noqa: E731
    e1, e2, g = e[:, 0], e[:, 1], e[:, 2]
    s1, s2, t = s[:, 0], s[:, 1], s[:, 2]
    delta = np.column_stack([np.hypot(pos(e1), np.sqrt(m["alpha"]) * g), pos(-e1), np.hypot(pos(e2), g),
                             np.hypot(pos(-e2), g)]) * Lc[:, None]
    work = np.column_stack([pos(s1) * pos(e1) + m["alpha"] * t * g, pos(-s1) * pos(-e1), pos(s2) * pos(e2) + t * g,
                            pos(-s2) * pos(-e2) + t * g])
    with np.errstate(divide="ignore", invalid="ignore"):
        seq = np.where(delta > 0, work * Lc[:, None] / delta, 0.0)
    lam = ply.lam_hashin(s) * hist["r"]
    F = np.where(np.isfinite(lam) & (lam > 0), 1.0 / np.where(np.isfinite(lam) & (lam > 0), lam, 1.0) ** 2, 0.0)
    start = (hist["d0"] == 0) & (F >= 1.0) & (delta > 0)
    lam = np.where(np.isfinite(lam), lam, 1.0)
    d0 = np.where(start, delta * lam, hist["d0"])
    G = np.array([m["Gft"], m["Gfc"], m["Gmt"], m["Gmc"]])
    with np.errstate(divide="ignore", invalid="ignore"):
        dfl = np.where(start, 2 * G / np.maximum(seq * lam, 1e-300), hist["df"])
    drop = np.where(start, dfl <= d0 * (1 + 1e-9), hist["drop"])
    dfl = np.where(start & drop, d0, dfl)
    loading = (d0 > 0) & (delta > d0)
    if law == "exponential":
        # the energy of the law: sigma0 delta0 / 2 + sigma0 delta0 / A = G = sigma0 delta_f / 2
        with np.errstate(divide="ignore", invalid="ignore", over="ignore"):
            A = np.where(dfl > d0, 2.0 * d0 / np.where(dfl > d0, dfl - d0, 1.0), np.inf)
            ratio = np.where(loading, delta / np.where(d0 > 0, d0, 1.0), 1.0)
            dn = 1.0 - np.exp(-A * (ratio - 1.0)) / ratio
        dn = np.where(loading, np.where(drop, DMAX, dn), 0.0)
    else:
        with np.errstate(divide="ignore", invalid="ignore"):
            dn = dfl * (delta - d0) / (np.maximum(delta, 1e-300) * np.maximum(dfl - d0, 1e-300))
        dn = np.where(loading, np.where(drop | (delta >= dfl), DMAX, dn), 0.0)
    d = np.minimum(np.maximum(hist["d"], dn), DMAX)
    # fibres fully failed: the point is removed (every mode at DMAX; the Abaqus/Explicit failure rule)
    d[(d[:, 0] >= DMAX) | (d[:, 1] >= DMAX)] = DMAX
    # viscous regularisation (Abaqus: d_v' = (d - d_v) / eta), one backward-Euler step of pseudo-time dt; the stiffness
    # takes d_v, the history keeps the inviscid d
    if eta > 0 and dt > 0:
        w = (dt / eta) / (1.0 + dt / eta)
        dv = np.minimum(np.maximum(hist["dv"] + w * (d - hist["dv"]), hist["dv"]), DMAX)
    else:
        dv = d
    if commit:
        hist.update(d=d, d0=d0, df=dfl, drop=drop, dv=dv)
    return dv


def bond(R):
    """(M, 6, 6) engineering-strain transformation global -> material axes (rows of R = material axes), Voigt order
    11 22 33 23 13 12: eps_mat = Te eps_glob."""
    M = len(R)
    Te = np.zeros((M, 6, 6))
    pairs = [(0, 0), (1, 1), (2, 2), (1, 2), (0, 2), (0, 1)]
    for a, (i, j) in enumerate(pairs):
        for b, (k, l) in enumerate(pairs):
            if k == l:
                v = R[:, i, k] * R[:, j, k]                 # eps_kk enters once
            else:
                v = 0.5 * (R[:, i, k] * R[:, j, l] + R[:, i, l] * R[:, j, k])   # gamma_kl = 2 eps_kl
            Te[:, a, b] = v if a < 3 else 2 * v            # gamma_ij = 2 eps_ij
    return Te


# ------------------------------------------------------------------------------------------ main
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
    from dolfinx import fem, mesh as dmesh, cpp
    from scipy.spatial import cKDTree

    t0 = time.time()
    job = json.load(open(job_path, encoding="utf-8"))
    z = np.load(job["mesh"])
    X = np.asarray(z["X"], float)
    cells = np.asarray(z["cells"], np.int64)
    m = job["mat"]
    ply = Ply(m)
    dim = int(job["dim"])
    method, crit = job["method"], job["criterion"]
    law = job.get("softening", "linear")
    keep = job.get("crack_band", "lower") == "keep"
    ctl = job["control"]
    if dim == 3:
        deg = 2 if cells.shape[1] == 10 else 1
        ct = dmesh.CellType.tetrahedron
        cin = cells[:, cpp.io.perm_vtk(ct, 10)] if deg == 2 else cells
        msh = dmesh.create_mesh(MPI.COMM_SELF, cin, basix.ufl.element("Lagrange", "tetrahedron", deg, shape=(3,)), X)
    else:
        deg = 1
        msh = dmesh.create_mesh(MPI.COMM_SELF, cells[:, :3], basix.ufl.element("Lagrange", "triangle", 1, shape=(2,)),
                                np.ascontiguousarray(X[:, :2]))
    tdim = msh.topology.dim
    ncell = msh.topology.index_map(tdim).size_local
    orig = np.asarray(msh.topology.original_cell_index)[:ncell]          # our element of each DOLFINx cell
    V = fem.functionspace(msh, ("Lagrange", deg, (dim,)))
    nb = V.dofmap.index_map.size_local
    N = nb * dim
    # our node -> DOLFINx block, by coordinates
    dc = V.tabulate_dof_coordinates()[:nb, :dim]
    dist, blk = cKDTree(dc).query(X[:, :dim])
    L = float(np.linalg.norm(X.max(0) - X.min(0)))
    if dist.max() > 1e-8 * L:
        raise SystemExit(f"node / dof matching failed ({dist.max():.3g})")

    def dofs(nodes, c):
        return blk[np.asarray(nodes, np.int64)] * dim + int(c)

    # ---- stiffness form with a DG0 tensor
    nv = 6 if dim == 3 else 3
    W = fem.functionspace(msh, ("DG", 0, (nv, nv)))
    Cf = fem.Function(W)
    u_, v_ = ufl.TrialFunction(V), ufl.TestFunction(V)

    def voigt(w):
        e = ufl.sym(ufl.grad(w))
        if dim == 3:
            return ufl.as_vector([e[0, 0], e[1, 1], e[2, 2], 2 * e[1, 2], 2 * e[0, 2], 2 * e[0, 1]])
        return ufl.as_vector([e[0, 0], e[1, 1], 2 * e[0, 1]])
    a_form = fem.form(ufl.inner(ufl.dot(Cf, voigt(u_)), voigt(v_)) * ufl.dx)
    wcell = np.asarray(W.dofmap.list).reshape(-1)[:ncell]               # DG0 block of each cell

    def set_C(Cel):
        """Cel (M, nv, nv) in OUR element order."""
        arr = Cf.x.array.reshape(-1, nv * nv)
        arr[wcell] = Cel[orig].reshape(ncell, nv * nv)
        Cf.x.scatter_forward()

    def stiffness():
        return fem.assemble_matrix(a_form).to_scipy().tocsr()[:N][:, :N]
    # thermal load: the stress of the free thermal strain as a DG0 vector field, sum_e int sigma_th : eps(v) dx
    Sf = fem.Function(fem.functionspace(msh, ("DG", 0, (nv,))))
    th_form = fem.form(ufl.inner(Sf, voigt(v_)) * ufl.dx)
    scell = np.asarray(Sf.function_space.dofmap.list).reshape(-1)[:ncell]

    def thermal_load(Sel):
        """Sel (M, nv) in OUR element order -> the nodal load vector (N,)."""
        arr = Sf.x.array.reshape(-1, nv)
        arr[scell] = Sel[orig]
        Sf.x.scatter_forward()
        return fem.assemble_vector(th_form).array[:N].copy()
    # element sizes (volume / area) from an assembled form
    V0 = fem.functionspace(msh, ("DG", 0))
    vol_c = fem.assemble_vector(fem.form(ufl.TestFunction(V0) * ufl.dx)).array
    size = np.zeros(len(cells))
    size[orig] = vol_c[np.asarray(V0.dofmap.list).reshape(-1)[:ncell]]
    # centroid strains
    uh = fem.Function(V)
    ref = np.array([[0.25, 0.25, 0.25]]) if dim == 3 else np.array([[1 / 3, 1 / 3]])
    eps_expr = fem.Expression(ufl.sym(ufl.grad(uh)), ref)
    cidx = np.arange(ncell, dtype=np.int32)

    def strain(u):
        """(M, dim, dim) global strains at the centroids, our element order."""
        uh.x.array[:N] = u
        uh.x.scatter_forward()
        ev = np.asarray(eps_expr.eval(msh, cidx)).reshape(ncell, -1)[:, :dim * dim].reshape(ncell, dim, dim)
        out = np.zeros((len(cells), dim, dim))
        out[orig] = ev
        return out

    # ---- loads (3-D): facet integrals on facets tagged by matching their centroids
    f_full = np.zeros(N)
    if dim == 3 and job.get("loads"):
        msh.topology.create_connectivity(tdim - 1, tdim)
        bfac = dmesh.exterior_facet_indices(msh.topology)
        f2v = dmesh.entities_to_geometry(msh, tdim - 1, bfac)[:, :3]
        fcen = msh.geometry.x[f2v].mean(axis=1)
        tree = cKDTree(fcen)
        tags = np.zeros(len(bfac), np.int32)
        for i, ld in enumerate(job["loads"]):
            tri = np.asarray(ld["tris"], np.int64)
            d_, ix = tree.query(X[tri[:, :3]].mean(axis=1))
            if d_.max() > 1e-6 * L:
                raise SystemExit("load facet matching failed")
            tags[ix] = i + 1
        sel = tags > 0
        order = np.argsort(bfac[sel])
        ft = dmesh.meshtags(msh, tdim - 1, bfac[sel][order].astype(np.int32), tags[sel][order])
        ds = ufl.Measure("ds", domain=msh, subdomain_data=ft)
        n = ufl.FacetNormal(msh)
        for i, ld in enumerate(job["loads"]):
            if ld["kind"] == "traction":
                form = ufl.dot(ufl.as_vector([float(x) for x in ld["t"]]), v_) * ds(i + 1)
            else:
                form = -float(ld["p"]) * ufl.dot(n, v_) * ds(i + 1)
            f_full += fem.assemble_vector(fem.form(form)).array[:N]

    # ---- constraints: u = T q (fixed dofs out, coupon sides slaved to three macro strains)
    fixed = set()
    for fx in job["fix"]:
        for c in fx["comps"]:
            fixed.update(dofs(fx["nodes"], c).tolist())
    slaves = {}
    macro = ctl["kind"] == "coupon"
    if macro:
        nd = np.asarray(ctl["nodes"], np.int64)
        e1, e2, x0 = (np.asarray(ctl[k], float) for k in ("e1", "e2", "x0"))
        xi, eta = (X[nd] - x0) @ e1, (X[nd] - x0) @ e2
        for c in ctl["inplane"]:
            for k, dd in enumerate(dofs(nd, c).tolist()):
                slaves[dd] = (e1[c] * xi[k], e2[c] * eta[k], 0.5 * (e1[c] * eta[k] + e2[c] * xi[k]))
        fixed.update(dofs(ctl["pin"], ctl["normal"]).tolist())
    free = np.setdiff1d(np.arange(N), np.array(sorted(fixed | set(slaves)), np.int64))
    nfree = len(free)
    nq = nfree + (3 if macro else 0)
    r_, c_, v_l = list(free), list(range(nfree)), [1.0] * nfree
    for dd, cf in slaves.items():
        for k in range(3):
            if cf[k]:
                r_.append(dd)
                c_.append(nfree + k)
                v_l.append(cf[k])
    T = sps.csr_matrix((v_l, (r_, c_)), shape=(N, nq))
    g = np.zeros(nq)
    if ctl["kind"] == "disp":
        pos = -np.ones(N, np.int64)
        pos[free] = np.arange(nfree)
        g[pos[np.unique(dofs(ctl["nodes"], ctl["comp"]))]] = 1.0
    elif macro and ctl.get("ctrl") is not None:
        g[nfree + int(ctl["ctrl"])] = 1.0
    drv = np.nonzero(g)[0]
    unk = np.nonzero(g == 0)[0]
    fr = T.T @ f_full
    if macro:
        fr[nfree:] = 0.0 if ctl.get("ctrl") is not None else float(ctl["area"]) * np.asarray(ctl["N"], float)
    load_ctrl = len(drv) == 0
    cache = {}

    def direct(A):
        sp_ = np.nonzero(unk < nfree)[0]
        mc = np.nonzero(unk >= nfree)[0]
        lu = spla.splu(A[sp_][:, sp_].tocsc(), permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0,
                       options=dict(SymmetricMode=True))
        B = A[sp_][:, mc].toarray()
        Z = lu.solve(B) if len(mc) else None
        Sc = A[mc][:, mc].toarray() - B.T @ Z if len(mc) else None

        def op(b):
            y = np.empty(len(b))
            ys = lu.solve(b[sp_])
            if len(mc):
                ym = np.linalg.solve(Sc, b[mc] - B.T @ ys)
                ys = ys - Z @ ym
                y[mc] = ym
            y[sp_] = ys
            return y
        return op

    def solve(K, rhs, s):
        """q for the reduced load rhs (nq,) and the driven value s -> (u, reaction on the driven set, q)."""
        Kq = (T.T @ K @ T).tocsr()
        q = np.zeros(nq)
        q[drv] = s * g[drv]
        A = Kq[unk][:, unk].tocsr()
        b = (rhs - Kq[:, drv] @ q[drv])[unk]
        x = None
        if "op" in cache and np.any(b):
            x, info = spla.cg(A, b, x0=cache["op"](b), rtol=1e-11, maxiter=40,
                              M=spla.LinearOperator(A.shape, matvec=cache["op"]))
            if info != 0 or not np.all(np.isfinite(x)):
                x = None
        if x is None:
            cache["op"] = direct(A)
            x = cache["op"](b)
            if not np.all(np.isfinite(x)) or np.linalg.norm(A @ x - b) > 1e-6 * max(np.linalg.norm(b), 1e-300):
                cache.pop("op")
                raise RuntimeError("singular")
        q[unk] = x
        return T @ q, float(g[drv] @ (Kq[drv] @ q - rhs[drv])), q

    def solve_unloaded(K, rhs):
        """The temperature change with no load: the driven set moves freely (its reaction zero) - superposition
        of the solve with the driven set held and the solve with it moved by one -> (u, 0, q, its value)."""
        u0, r0, q0 = solve(K, rhs, 0.0)
        if load_ctrl:
            return u0, 0.0, q0, 0.0
        u1_, r1_, q1_ = solve(K, 0.0 * rhs, 1.0)
        k = -r0 / r1_
        return u0 + k * u1_, 0.0, q0 + k * q1_, k

    # ---- damage points and their material frames
    M = len(cells)
    if dim == 3:
        R = np.asarray(z["R"], float)
        Te = bond(R)                                       # (M, 6, 6) global -> material
        npl = 1
    else:
        plies = [(float(t), float(a)) for t, a in job["plies"]]
        npl = len(plies)
        th = np.radians([a for _t, a in plies])
        c, s_ = np.cos(th), np.sin(th)
        Tp = np.stack([np.stack([c * c, s_ * s_, c * s_], -1), np.stack([s_ * s_, c * c, -c * s_], -1),
                       np.stack([-2 * c * s_, 2 * c * s_, c * c - s_ * s_], -1)], 1)          # (npl, 3, 3)
        tk = np.array([t for t, _a in plies])
    lc = float(job.get("lc", 0) or 0)
    Lc = np.full(M, lc) if lc > 0 else (np.cbrt(size) if dim == 3 else 2.0 * np.sqrt(size / np.sqrt(3.0)))
    Lcp = np.repeat(Lc, npl)
    E_mode = np.array([m["E1"], m["E1"], m["E2"], m["E2"]])
    X_mode = np.array([m["Xt"], m["Xc"], m["Yt"], m["Yc"]])
    G_mode = np.array([m["Gft"], m["Gfc"], m["Gmt"], m["Gmc"]])
    with np.errstate(divide="ignore", invalid="ignore"):
        limit = np.nan_to_num(2 * E_mode * G_mode / X_mode ** 2, nan=np.inf)      # snap-back limit of each mode
    too_big = Lcp[:, None] > limit[None, :]
    # crack band: a mode whose element is too large for its fracture energy starts at the lowered strength
    # sqrt(2 E G / Lc) (research 10, eq. 41) - its load factor is scaled by that ratio; "keep": the strength stays
    # and such an element drops at once when it is reached
    lowered = np.full(M * npl, method == "cdm" and not keep)
    if method == "cdm" and "cb_lower" in z.files:
        # only the marked elements (where the crack is expected) start at the lowered strength
        lowered = np.repeat(np.asarray(z["cb_lower"], bool), npl)
    with np.errstate(divide="ignore", invalid="ignore"):
        rr = np.where(lowered[:, None], np.minimum(np.nan_to_num(np.sqrt(limit[None, :] / Lcp[:, None]), nan=1.0),
                                                   1.0), 1.0)
    hist = {"d": np.zeros((M * npl, 4)), "d0": np.zeros((M * npl, 4)), "df": np.zeros((M * npl, 4)),
            "drop": np.zeros((M * npl, 4), bool), "r": rr, "dv": np.zeros((M * npl, 4))}
    # free thermal strain in the ply axes (e11, e22, g12) and, in 3-D, the full 6-vector
    a1, a2, a3 = (float(x) for x in job.get("cte", [0.0, 0.0, 0.0]))
    dT = float(job.get("dT", 0) or 0)
    heat = dT != 0 and any((a1, a2, a3))
    eps_T = np.array([a1 * dT, a2 * dT, 0.0]) if heat else np.zeros(3)
    eps_T6 = np.array([a1 * dT, a2 * dT, a3 * dT, 0.0, 0.0, 0.0]) if heat else np.zeros(6)

    def ply_e(u, thermal=True):
        """Ply strains (e11, e22, g12) of every damage point: mechanical (the free thermal strain taken off)."""
        e = strain(u)
        if dim == 3:
            ev = np.stack([e[:, 0, 0], e[:, 1, 1], e[:, 2, 2], 2 * e[:, 1, 2], 2 * e[:, 0, 2], 2 * e[:, 0, 1]], 1)
            em = np.einsum("mab,mb->ma", Te, ev)[:, [0, 1, 5]]
        else:
            ev = np.stack([e[:, 0, 0], e[:, 1, 1], 2 * e[:, 0, 1]], 1)
            em = np.einsum("kab,mb->mka", Tp, ev).reshape(-1, 3)
        return em - eps_T if thermal else em

    def C_elem(d4, e):
        """Element stiffness (global, Voigt) and, with a temperature change, its thermal stress (global Voigt; in
        2-D the resultant sum_k t_k T_k^T Q_k eps_T) for the mode damages and the mechanical strains e."""
        sh = e @ ply.Q.T
        df, dm, ds = mode_damage(d4, sh)
        if dim == 3:
            S = np.zeros((M, 6, 6))
            S[:, 0, 0] = 1 / ((1 - df) * m["E1"])
            S[:, 1, 1] = 1 / ((1 - dm) * m["E2"])
            S[:, 2, 2] = 1 / m["E3"]
            S[:, 0, 1] = S[:, 1, 0] = -m["nu12"] / m["E1"]
            S[:, 0, 2] = S[:, 2, 0] = -m["nu13"] / m["E1"]
            S[:, 1, 2] = S[:, 2, 1] = -m["nu23"] / m["E2"]
            S[:, 3, 3] = 1 / ((1 - dm) * m["G23"])
            S[:, 4, 4] = 1 / ((1 - ds) * m["G13"])
            S[:, 5, 5] = 1 / ((1 - ds) * m["G12"])
            Cm = np.linalg.inv(S)
            Cg = np.einsum("mai,mab,mbj->mij", Te, Cm, Te)            # C_glob = Te^T C_mat Te
            # sigma_glob = Te^T sigma_mat (work conjugate of eps_mat = Te eps_glob)
            Sg = np.einsum("mai,ma->mi", Te, Cm @ eps_T6) if heat else None
            return Cg, Sg
        Qd = ply.Qd(df, dm, ds).reshape(M, npl, 3, 3)
        Ael = np.einsum("k,kai,mkab,kbj->mij", tk, Tp, Qd, Tp)
        Nth = np.einsum("k,kai,mkab,b->mi", tk, Tp, Qd, eps_T) if heat else None
        return Ael, Nth

    def assemble(d4, e, x_load):
        """(K, reduced right-hand side x_load times the load + the thermal load) for this damage."""
        Cg, Sg = C_elem(d4, e)
        set_C(Cg)
        rhs = x_load * fr
        if Sg is not None:
            rhs = rhs + T.T @ thermal_load(Sg)
        return stiffness(), rhs

    def lam_of(e, which):
        sh = e @ ply.Q.T
        return ply.lam_hashin(sh) if which == "hashin" else ply.lam_puck(sh)

    def probe_disp(u):
        pr = job["probe"]
        return float(np.mean(sum(u[dofs(pr["nodes"], c_)] * float(pr["dir"][c_]) for c_ in range(dim))))

    ref0 = {"U": 0.0, "mac": np.zeros(3)}                  # the free thermal state (displacements from it)

    def point(u, x, reac, q):
        if macro:
            mac = q[nfree:] - ref0["mac"]
            if ctl.get("ctrl") is not None:
                return reac / float(ctl["area"]), float(mac[int(ctl["ctrl"])])
            k = int(np.argmax(np.abs(ctl["N"])))
            return x * float(ctl["N"][k]), float(mac[k])
        return (x if load_ctrl else reac), probe_disp(u) - ref0["U"]

    log(f"FEniCSx: {M} elements, {N} dofs, {len(unk)} unknowns; {method}, {crit}"
        f"{', ' + law + ' softening' if method == 'cdm' else ''}{f', dT {dT:g} degC' if heat else ''} "
        f"({time.time() - t0:.1f} s)")
    d4 = np.zeros((M * npl, 4))
    e0 = np.zeros((M * npl, 3))
    unit = (1.0, 0.0) if load_ctrl else (0.0, 1.0)
    K0, rhs_unit = assemble(d4, e0, unit[0])
    if heat:
        rhs_unit = unit[0] * fr                            # the unit solve carries no thermal load
    u1, r1, q1 = solve(K0, rhs_unit, unit[1])
    P1, U1 = point(u1, 1.0, r1, q1)

    def unloaded(d4_, e_):
        K_, rhs_ = assemble(d4_, e_, 0.0)
        return solve_unloaded(K_, rhs_)
    if heat:
        uT, _r, qT, sT = unloaded(d4, e0)
    else:
        uT, qT, sT = 0 * u1, 0 * q1, 0.0
    which0 = "hashin" if method == "cdm" else crit
    if heat:
        lam0 = ply.first_failure(ply_e(uT) @ ply.Q.T, ply_e(u1, thermal=False) @ ply.Q.T, which0)
    else:
        lam0 = lam_of(ply_e(u1), which0)
    k0 = int(np.argmin(lam0.min(axis=1)))
    x_fpf = float(lam0.min())
    log(f"first failure at driver {x_fpf:.6g}")
    user_max = float(job.get("x_max", 0) or 0)
    x_mech = float(lam_of(ply_e(u1, thermal=False) if heat else ply_e(u1), which0).min())   # without the curing stress
    x_max = user_max or (np.inf if method == "discount" else 20 * (x_fpf if x_fpf > 1e-3 * x_mech else x_mech))
    lost = True                                             # load control: equilibrium lost, not the ramp's end
    curve = [(0.0, 0.0, 0.0, 0.0)]
    events = []
    best, u_pk, d_pk = -np.inf, uT.copy(), d4.copy()
    ok_all = True
    bad = []
    notes = []
    counts = [0, 0, 0]                                     # secant iterations, step halvings, unconverged steps
    if method == "discount":
        x, u_ref, r_ref = 0.0, np.linalg.norm(u1), r1
        ref0["U"] = probe_disp(uT) if not macro else 0.0
        ref0["mac"] = qT[nfree:].copy() if macro else ref0["mac"]
        tol = float(job.get("batch", 1e-6))
        for it in range(int(job.get("max_events", 2000))):
            if it:
                try:
                    K_, _rhs = assemble(d4, e0, 0.0)
                    u1, r1, q1 = solve(K_, unit[0] * fr, unit[1])
                    if heat:
                        uT, _r, qT, sT = unloaded(d4, e0)
                except RuntimeError:
                    break
                if x > 0:
                    curve.append((x,) + point(uT + u1 * x, x, r1 * x, qT + q1 * x) + (0.0,))
            if load_ctrl and np.linalg.norm(u1) > float(job.get("collapse", 1e3)) * u_ref:
                break
            if not load_ctrl and abs(r1) < 1e-6 * abs(r_ref):
                break
            if heat:
                lam = ply.first_failure(ply_e(uT) @ ply.Q.T, ply_e(u1, thermal=False) @ ply.Q.T, crit, x0=x)
            else:
                lam = lam_of(ply_e(u1), crit)
            fib_dead = d4[:, 0] >= 0.5
            mat_dead = d4[:, 2] >= 0.5
            lam[fib_dead, 0:2] = np.inf
            lam[mat_dead, 2:4] = np.inf
            if not np.isfinite(lam).any():
                break
            xn = max(x, float(lam.min()))
            if xn > x_max:
                curve.append((x_max,) + point(uT + u1 * x_max, x_max, r1 * x_max, qT + q1 * x_max) + (0.0,))
                break
            x = xn
            P, U = point(uT + u1 * x, x, r1 * x, qT + q1 * x)
            if abs(P) > best:
                best, u_pk, d_pk = abs(P), uT + u1 * x, d4.copy()
            hit = lam <= x * (1 + tol) if x > 0 else lam <= 0.0
            curve.append((x, P, U, float(hit.sum())))
            events.append((x, P, float(hit[:, :2].sum()), float(hit[:, 2:].sum())))
            fh = hit[:, 0] | hit[:, 1]
            mh = hit[:, 2] | hit[:, 3]
            d4[fh, 0:2] = DMAX
            d4[mh, 2:4] = DMAX
        u_end = uT + u1 * x
    else:
        steps = int(job.get("steps", 50))
        tol, maxit = float(job.get("tol", 1e-6)), int(job.get("maxit", 30 if load_ctrl else 60))
        drop = float(job.get("drop", 0.05))
        dtol = float(job.get("dtol", 1e-6))             # largest change of a damage variable in the last iteration
        depth = int(job.get("aa", 5))                   # Anderson mixing depth (0 = plain secant iterations)
        halvings = int(job.get("cutbacks", 6))
        eta = float(job.get("visc", 0) or 0)            # viscous regularisation, pseudo-time = driver / |x_max|
        span = abs(x_max) if np.isfinite(x_max) and x_max else 1.0

        def settle(xv, u_start, unloaded_stage=False, dt=0.0):
            """Secant iterations at the driver value xv, each new iterate mixed (Anderson, type II) from the last
            `depth` iterates and their secant solutions -> (converged, u, reaction, q). dt: the step's pseudo-time
            (viscous regularisation; none in the temperature change)."""
            ut = u_start
            rn, qn, un = 0.0, np.zeros(nq), u_start
            U_hist, G_hist = [], []
            vis = 0.0 if unloaded_stage else eta
            for _ in range(maxit):
                counts[0] += 1
                e = ply_e(ut)
                d = cdm_damage(hist, e, e @ ply.Q.T, ply, Lcp, False, law, vis, dt)
                try:
                    if unloaded_stage:
                        K_, rhs_ = assemble(d, e, 0.0)
                        un, rn, qn, _k = solve_unloaded(K_, rhs_)
                    else:
                        K_, rhs_ = assemble(d, e, xv if load_ctrl else 0.0)
                        un, rn, qn = solve(K_, rhs_, 0.0 if load_ctrl else sT + xv)
                except RuntimeError:
                    return False, ut, rn, qn
                if not np.all(np.isfinite(un)) or np.linalg.norm(un) > 1e4 * max(np.linalg.norm(ut), 1e-12):
                    return False, un, rn, qn
                step = np.linalg.norm(un - ut)
                if step <= tol * max(np.linalg.norm(un), 1e-30):
                    e2 = ply_e(un)
                    d2 = cdm_damage(hist, e2, e2 @ ply.Q.T, ply, Lcp, False, law, vis, dt)
                    if np.abs(d2 - d).max() <= dtol:
                        return True, un, rn, qn
                if depth > 0:
                    if U_hist and step > 2.0 * np.linalg.norm(G_hist[-1] - U_hist[-1]):
                        U_hist, G_hist = [], []           # the residual grew: start the mixing afresh
                    U_hist = (U_hist + [ut])[-(depth + 1):]
                    G_hist = (G_hist + [un])[-(depth + 1):]
                    if len(U_hist) >= 2:
                        Rk = np.column_stack([gk - uk for uk, gk in zip(U_hist, G_hist)])
                        Gk = np.column_stack(G_hist)
                        coef, *_ = np.linalg.lstsq(Rk[:, 1:] - Rk[:, :-1], Rk[:, -1], rcond=None)
                        mixed = un - (Gk[:, 1:] - Gk[:, :-1]) @ coef
                        ut = mixed if np.all(np.isfinite(mixed)) else un
                    else:
                        ut = un
                else:
                    ut = un
            return False, un, rn, qn

        def commit(u, dt=0.0, unloaded_stage=False):
            e = ply_e(u)
            return cdm_damage(hist, e, e @ ply.Q.T, ply, Lcp, True, law, 0.0 if unloaded_stage else eta, dt)
        if heat:
            okT, uT, _r, qT = settle(0.0, uT, unloaded_stage=True)
            commit(uT, unloaded_stage=True)
            if not okT:
                ok_all = False
                notes.append("The temperature change alone did not converge (secant iterations).")
            if (hist["dv"] > 0).any():
                notes.append(f"{int((hist['dv'] > 0).any(axis=1).sum())} damage point(s) already damaged by the "
                             "temperature change alone.")
            if not load_ctrl:
                sT = float(qT[drv] @ g[drv]) / float(g[drv] @ g[drv])
        ref0["U"] = probe_disp(uT) if not macro else 0.0
        ref0["mac"] = qT[nfree:].copy() if macro else ref0["mac"]
        u_pk = uT.copy()
        if load_ctrl:
            # the first point: where the first mode initiates (crack band: possibly below the full strength)
            x = x_fpf
            x_ref = x_fpf if x_fpf > 1e-3 * x_mech else x_mech      # (curing alone can fail a ply: x_fpf = 0)
            h = x_ref / max(steps, 1)
            grow_cap, halved = 8 * h, False
            top = user_max if user_max else 1e4 * x_mech            # 0 = until failure (until 2026-12-21: 20 x x_fpf)
            u = uT + u1 * x
            curve.append((x,) + point(u, x, 0.0, qT + q1 * x) + (0.0,))
            best, u_pk, d_pk = curve[-1][1], u.copy(), hist["dv"].copy()
            while x < top and h > 1e-3 * x_ref:
                if user_max:
                    h = min(h, top - x)
                ok, un, rn, qn = settle(x + h, uT + (u - uT) * (x + h) / x if x > 0 else u + u1 * h, dt=h / span)
                if ok:
                    x += h
                    u = un
                    commit(u, h / span)
                    curve.append((x,) + point(u, x, rn, qn) + (float((hist["dv"] > 0).sum()),))
                    best, u_pk, d_pk = curve[-1][1], u.copy(), hist["dv"].copy()
                    if not halved:
                        h = min(h * 2, max(grow_cap, 0.02 * x if x > 20 * x_ref else 0.0))
                else:
                    h *= 0.5
                    halved = True
            lost = h <= 1e-3 * x_ref
            u_end = u
        else:
            # driven displacement / strain: full steps of x_max / steps; a step that does not converge is retried
            # from the last converged state at half the length (at most `halvings` times); a step that still does
            # not converge is taken as it is (marked). After the load has fallen below 90 % of its largest value
            # (an unstable failure behind) each step is tried once. The ultimate load = the largest load of the
            # converged points.
            full = x_max / max(steps, 1)
            hstep, xv = full, 0.0
            u, u_old, h_old = uT.copy(), None, full
            seen = -np.inf
            P = 0.0
            while abs(xv) < abs(x_max) * (1 - 1e-12):
                if abs(xv + hstep) > abs(x_max):
                    hstep = x_max - xv
                guess = u + u1 * hstep if u_old is None else u + (u - u_old) * (hstep / h_old)
                ok, un, rn, qn = settle(xv + hstep, guess, dt=abs(hstep) / span)
                fallen = np.isfinite(seen) and abs(P) < 0.9 * seen
                if not ok and not fallen and abs(hstep) > abs(full) * 0.5 ** halvings * (1 + 1e-9):
                    hstep *= 0.5
                    counts[1] += 1
                    continue
                if not ok:
                    ok_all = False
                    bad.append(float(xv + hstep))
                    counts[2] += 1
                xv += hstep
                u_old, u, h_old = u, un, hstep
                commit(u, abs(hstep) / span)
                P, U = point(u, 0.0, rn, qn)
                curve.append((float(xv), P, U, float((hist["dv"] > 0).sum())))
                seen = max(seen, abs(P))
                if ok and abs(P) > best:
                    best, u_pk, d_pk = abs(P), u.copy(), hist["dv"].copy()
                log(f"  step {len(curve) - 1}: driver {xv:.6g}, load {P:.6g}, damaged points "
                    f"{int((hist['dv'] > 0).sum())}{'' if ok else ' (not converged)'} ({time.time() - t0:.1f} s)")
                hstep = full if not ok or abs(2 * hstep) > abs(full) * (1 + 1e-9) else 2 * hstep
                if abs(P) < drop * max(best, seen):   # fallen away after the peak: done
                    break
            u_end = u
        d4 = hist["dv"]
        if keep and (hist["drop"] & too_big).any():
            notes.append(f"{int((hist['drop'] & too_big).any(axis=1).sum())} damage point(s) larger than the crack "
                         "band allows (2 E G / X^2) failed at once at their full strength: they dissipate more than "
                         "G - refine the mesh there.")
        elif hist["drop"].any():
            notes.append(f"{int(hist['drop'].any(axis=1).sum())} damage point(s) dropped at once (element too large "
                         "for the fracture energy even at the lowered strength).")
        if (hist["r"] < 1).any():
            notes.append(f"{int((hist['r'] < 1).any(axis=1).sum())} damage point(s) start at a lowered strength "
                         "sqrt(2 E G / Lc): the element is larger than the crack band allows - refine the mesh.")
        log(f"  {counts[0]} secant iterations, {counts[1]} step halvings, {counts[2]} unconverged step(s) taken")
    cv = np.array(curve, float)
    if method == "cdm" and not load_ctrl and np.isfinite(best):
        conv = np.ones(len(cv), bool)
        for xb in bad:
            conv &= cv[:, 0] != xb
        ip = int(np.flatnonzero(conv)[np.argmax(np.abs(cv[conv, 1]))])
    else:
        ip = int(np.argmax(np.abs(cv[:, 1])))

    def nodal(u):
        return np.stack([u[blk * dim + c_] for c_ in range(dim)], axis=1)
    np.savez(job["out"], solver="FEniCSx", curve=cv, x_fpf=x_fpf, fpf_ply=(k0 % npl) if dim == 2 else -1,
             fpf_elem=k0 // npl, fpf_mode=int(np.argmin(lam0[k0])), peak=cv[ip], d_end=d4.reshape(M, npl, 4),
             d_peak=d_pk.reshape(M, npl, 4), u_peak=nodal(u_pk), u_end=nodal(u_end), P1=P1, U1=U1, reached=lost,
             events=np.array(events, float).reshape(-1, 4), converged=ok_all, bad=np.array(bad, float), lc=Lc,
             big=too_big.reshape(M, npl, 4), snap=(hist["drop"] if method == "cdm" else
                                                    np.zeros((M * npl, 4), bool)).reshape(M, npl, 4),
             stats=np.array(counts),
             notes=np.array(notes + [f"FEniCSx (DOLFINx 0.11): {M} elements, {N} dofs, {time.time() - t0:.1f} s"]))
    log(f"FEniCSx done in {time.time() - t0:.1f} s: peak load {cv[ip, 1]:.6g}")


if __name__ == "__main__":
    main(sys.argv[1])
