"""FEniCSx (DOLFINx) solver of the springback process (springback.py) - independent of the CalculiX solver except
for the shared mesh.

    python springback_fenicsx.py job.json      (the Python of the Windows solver pack: DOLFINx 0.11, SciPy algebra)

  * P2 tetrahedra on the 10-node mesh, total Lagrangian, the finite-strain J2 material of the Nonlinear study
    (structural/fenicsx_nl.FiniteStrainJ2: multiplicative split, Hencky elastic strain, exponential-map return, yield on
    the true stress, linear isotropic hardening) - reused, not a second implementation;
  * its own Newton iteration on SciPy matrices with the constraints eliminated (u = T u_r + g): u_y = 0 on the two cut
    faces, u_z = 0 on the middle section's mid-thickness line, one u_x for the whole middle section (master-slave),
    and on the end section a nodal basis turned with the plane (normal n = (cos a, 0, sin a), in-plane m =
    (-sin a, 0, cos a) and e_y): the normal component prescribed so that the node lies in the plane through the end's
    middle line, the two in-plane components free;
  * bent in `inc` equal increments of the plane's turn a (predictor: the last increment's change, projected onto the
    new plane), each to a residual of 1e-9 of sigma_y t w;
  * released in `rel` increments: the end conditions removed and the end's reactions (the internal forces there at the
    end of the bend) applied as dead loads ramped to zero; the middle plane held where it is. The release is elastic
    unless reverse yielding occurs (then the ramp is the unloading path);
  * moment = the reactions of the end plane about y; stresses: Cauchy at the quadrature points, extrapolated linearly
    to the corners of each element (as CalculiX does) and averaged at the nodes, mid-side nodes = mean of their edge's
    corners.
"""
import json
import os
import sys
import time

import numpy as np


def _setup():
    here = os.path.dirname(os.path.abspath(__file__))
    sd = os.path.join(os.path.dirname(here), "structural")
    if sd not in sys.path:
        sys.path.insert(0, sd)
    if sys.platform == "win32":
        import ss_jit
        ss_jit.install()


# ------------------------------------------------------------------------------------- Windows side (the launcher)
def run(md, sets, p, workdir, log=None):
    """Write the job, run this file with the solver pack's Python, read the result."""
    from ...core import native
    t0 = time.time()
    workdir = os.path.abspath(workdir)
    os.makedirs(workdir, exist_ok=True)
    npz = os.path.join(workdir, "sb_job.npz")
    np.savez(npz, X=md["nodes"], tets=md["tets"], side=sets["side"], mid=sets["mid"], zsup=sets["zsup"],
             end=sets["end"], master=np.array([sets["master"]]))
    out = os.path.join(workdir, "sb_fenicsx_out.npz")
    if os.path.exists(out):
        os.remove(out)
    job = dict(npz=npz, out=out, E=p["E"], nu=p["nu"], sy=p["sy"], H=p["H"], theta_e=p["theta_e"], L2=md["L2"],
               t=md["t"], w=md["w"], inc=int(p["inc"]), rel=int(p["rel"]))
    jp = os.path.join(workdir, "sb_job.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(job, fh)
    if log:
        log(f"FEniCSx: {len(md['tets'])} P2 tetrahedra, {job['inc']} bending increments, {job['rel']} release "
            "increments")
    r = native.run_python(os.path.abspath(__file__), [jp], cwd=workdir, extra_env={"OMP_NUM_THREADS": "4"})
    txt = (r.stdout or "") + (r.stderr or "")
    with open(os.path.join(workdir, "sb_fenicsx.log"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write(txt)
    if log:
        log(txt[-1500:])
    if r.returncode != 0 or not os.path.exists(out):
        raise RuntimeError("FEniCSx (springback) failed:\n" + "\n".join(txt.strip().splitlines()[-15:]))
    with np.load(out) as z:                     # (closed before the files are removed: Windows keeps them open)
        res = {k: z[k] for k in z.files}
    for f in (npz, out):
        try:
            os.remove(f)
        except OSError:
            pass
    return dict(solver=str(res["solver"]), u_load=res["u_load"], u_end=res["u_end"], s_load=res["s_load"],
                s_end=res["s_end"], peeq=res["peeq"], M_slice=float(res["M_slice"]), notes=str(res["notes"]),
                seconds=time.time() - t0)


# ------------------------------------------------------------------------------- solver side (the pack's Python)
def main(job_path):
    _setup()
    import basix.ufl
    import dolfinx
    import scipy.sparse as sps
    import scipy.sparse.linalg as spla
    import ufl
    from dolfinx import cpp, fem, la, mesh as dmesh
    from mpi4py import MPI
    from scipy.spatial import cKDTree
    from fenicsx_nl import FiniteStrainJ2
    t_start = time.time()
    with open(job_path, encoding="utf-8") as fh:
        job = json.load(fh)
    z = np.load(job["npz"])
    X = np.asarray(z["X"], float)
    tets = np.asarray(z["tets"], np.int64)
    side, mid, zsup, end = (np.asarray(z[k], np.int64) for k in ("side", "mid", "zsup", "end"))
    E, nu, sy, H = (float(job[k]) for k in ("E", "nu", "sy", "H"))
    the, L2, t, w = float(job["theta_e"]), float(job["L2"]), float(job["t"]), float(job["w"])
    n_inc, n_rel = int(job["inc"]), int(job["rel"])
    mu, K = E / (2 * (1 + nu)), E / (3 * (1 - 2 * nu))
    progress = open(os.path.join(os.path.dirname(os.path.abspath(job["out"])), "sb_fenicsx_progress.log"), "w",
                    encoding="utf-8")

    def say(msg):
        """A line on the console and in the progress file (read while the run goes on)."""
        print(msg, flush=True)
        progress.write(f"{time.time() - t_start:8.1f} s  {msg}\n")
        progress.flush()
    perm = cpp.io.perm_vtk(dmesh.CellType.tetrahedron, 10)
    msh = dmesh.create_mesh(MPI.COMM_SELF, tets[:, perm], basix.ufl.element("Lagrange", "tetrahedron", 2, shape=(3,)), X)
    V = fem.functionspace(msh, ("Lagrange", 2, (3,)))
    u = fem.Function(V)
    v, du = ufl.TestFunction(V), ufl.TrialFunction(V)
    mat = FiniteStrainJ2(msh, u, mu, K, sy, H, qdeg=2)
    dx = ufl.dx(metadata={"quadrature_degree": 2})
    fint, Jac = mat.forms(v, du, dx)
    Ff, Jf = fem.form(fint), fem.form(Jac)
    # dof blocks <-> mesh nodes
    dc = V.tabulate_dof_coordinates()
    dist, node_of_blk = cKDTree(X).query(dc)
    if dist.max() > 1e-8 * max(L2, t):
        raise SystemExit("springback: dof / node matching failed")
    nb = len(dc)
    blk_of_node = np.full(len(X), -1, np.int64)
    blk_of_node[node_of_blk] = np.arange(nb)
    if (blk_of_node < 0).any():
        raise SystemExit("springback: a mesh node has no dof")
    nfull = 3 * nb
    bs, bz = blk_of_node[side], blk_of_node[zsup]
    bm, be_ = blk_of_node[mid], blk_of_node[end]                 # (the middle plane's u_x: one unknown)
    end_side = np.isin(end, side)
    fixed = np.zeros(nfull, bool)
    fixed[3 * bs + 1] = True
    fixed[3 * bz + 2] = True
    Zend = X[end, 2]

    def system(theta, mode):
        """The constraint basis T (u = U_constrained + T u_reduced for every Newton update). mode 'bend': the end
        nodes' in-plane components of the plane at angle theta, the middle plane's u_x as one unknown; 'release': the
        end free, the middle plane held where it is."""
        special = fixed.copy()
        special[3 * bm] = True                                      # middle plane u_x (tied or held)
        if mode == "bend":
            special[3 * be_] = True
            special[3 * be_ + 1] = True
            special[3 * be_ + 2] = True
        plain = np.nonzero(~special)[0]
        rows, cols, vals = [plain], [np.arange(len(plain))], [np.ones(len(plain))]
        nr = len(plain)
        if mode == "bend":
            rows.append(3 * bm)                                     # master u_x -> every middle-plane u_x
            cols.append(np.full(len(bm), nr))
            vals.append(np.ones(len(bm)))
            nr += 1
            c, s = np.cos(theta), np.sin(theta)
            k = np.arange(len(be_))
            rows += [3 * be_, 3 * be_ + 2]                          # w2 along m = (-s, 0, c)
            cols += [nr + k, nr + k]
            vals += [np.full(len(k), -s), np.full(len(k), c)]
            nr += len(k)
            free_y = np.nonzero(~end_side)[0]                       # w1 along e_y (not on the cut faces)
            rows.append(3 * be_[free_y] + 1)
            cols.append(nr + np.arange(len(free_y)))
            vals.append(np.ones(len(free_y)))
            nr += len(free_y)
        T = sps.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(nfull, nr))
        return T

    def project(U, theta):
        """Move the end nodes onto the plane at angle theta (normal component prescribed, in-plane kept)."""
        n = np.array([np.cos(theta), 0.0, np.sin(theta)])
        ue = U.reshape(-1, 3)[be_]
        s_req = -np.sin(theta) * Zend                               # n . (X + u - C) = 0, C = (L/2, y, 0)
        ue = ue + (s_req - ue @ n)[:, None] * n[None, :]
        Ur = U.reshape(-1, 3).copy()
        Ur[be_] = ue
        return Ur.ravel()

    phase = {"tangent_ftol": 0.0}                                   # release: elastic slope on the yield surface

    def assemble():
        mat.update(False, tangent_ftol=phase["tangent_ftol"])
        A = fem.assemble_matrix(Jf)
        A.scatter_reverse()
        b = fem.assemble_vector(Ff)
        b.scatter_reverse(la.InsertMode.add)
        return A.to_scipy().tocsr(), b.array.copy()

    fscale = sy * t * w
    log_its = []
    debug = bool(os.environ.get("SB_DEBUG"))

    class NoConvergence(Exception):
        pass

    def solve_reduced(T, Kf, r):
        Kr = (T.T @ Kf @ T).tocsc()
        try:
            return spla.splu(Kr, permc_spec="MMD_AT_PLUS_A").solve(-r)
        except RuntimeError as e:                                   # singular: a failed (diverged) iterate
            raise NoConvergence(str(e)) from None

    def newton(T, fext, tag, dg=None):
        """Newton from the current (converged) u. dg: the jump of the constrained components (the end nodes moved
        onto the turned plane) - spread through the strip by the converged tangent in the first step (lifting), so
        the first iterate is already the bent strip, not a step at the end nodes. Backtracking when an update makes
        the residual grow tenfold; NoConvergence after 25 iterations (the caller halves the increment)."""
        rn_prev = None
        U0 = None
        for it in range(26):
            Kf, F = assemble()
            if it == 0 and dg is not None:
                r = T.T @ (F + Kf @ dg - fext)
                d = solve_reduced(T, Kf, r)
                u.x.array[:] += dg + T @ d
                u.x.scatter_forward()
                continue
            r = T.T @ (F - fext)
            rn = float(np.abs(r).max())
            if not np.isfinite(rn):
                raise NoConvergence("not finite")
            if debug:
                full = T @ r
                j = int(np.argmax(np.abs(full)))
                say(f"  {tag} it {it}: |r| {rn:.3e} N, |u| {np.abs(u.x.array).max():.4e}, yielding points "
                    f"{mat.n_yield}, largest residual at node {np.round(X[node_of_blk[j // 3]], 3).tolist()} "
                    f"component {j % 3}")
            if rn < 1e-9 * fscale:
                return it
            if rn_prev is not None and rn > 10 * rn_prev and U0 is not None:
                # the last update overshot: halve it (at most 6 times), then go on from there
                for _h in range(6):
                    step = u.x.array - U0
                    u.x.array[:] = U0 + 0.5 * step
                    u.x.scatter_forward()
                    Kf, F = assemble()
                    r = T.T @ (F - fext)
                    rn = float(np.abs(r).max())
                    if rn <= 10 * rn_prev:
                        break
                else:
                    raise NoConvergence("line search failed")
            d = solve_reduced(T, Kf, r)
            U0 = u.x.array.copy()
            rn_prev = rn
            u.x.array[:] += T @ d
            u.x.scatter_forward()
        raise NoConvergence(f"residual {rn:.3e} N after 25 iterations")

    hist = [(0.0, np.zeros(nfull))]                                 # committed states (bend angle, u)

    def bend_to(th_a, th_b, depth=0):
        """From the converged state at th_a to th_b (committed). Predictor: the secant through the last two committed
        states (the bend goes on as it went; the first increment: the converged state), the end nodes' remaining
        distance from the turned plane spread through the strip by the tangent (lifting). An increment that does not
        converge is halved (at most 6 times)."""
        U_conv = u.x.array.copy()
        T = system(th_b, "bend")
        dg = None
        U_start = U_conv
        if len(hist) >= 2 and abs(hist[-1][0] - th_a) < 1e-14:
            # the secant through the last two committed states; its end nodes are NOT moved onto the plane (the end
            # slides along the turned plane as the arc rises: a linear extrapolation misses that by ~1e-2 mm, and
            # moving the end nodes alone made a strain spike that yielded the end elements, seen 2026-12-14) - the
            # remaining jump is lifted through the strip like the turn itself
            (t1, U1), (t2, U2) = hist[-2], hist[-1]
            U_start = U2 + (U2 - U1) * (th_b - t2) / (t2 - t1)
            u.x.array[:] = U_start
            u.x.scatter_forward()
        dg = project(U_start, th_b) - U_start
        try:
            its = newton(T, 0.0, f"bending to {np.degrees(th_b):.4f} deg", dg)
        except NoConvergence as e:
            say(f"  no convergence bending to {np.degrees(th_b):.4f} deg ({e}): the increment is halved")
            if depth >= 6:
                raise SystemExit(f"springback FEniCSx: no convergence bending to {np.degrees(th_b):.4f} deg ({e})")
            u.x.array[:] = U_conv
            u.x.scatter_forward()
            mid_ = 0.5 * (th_a + th_b)
            return bend_to(th_a, mid_, depth + 1) + bend_to(mid_, th_b, depth + 1)
        mat.update(True)
        hist.append((th_b, u.x.array.copy()))
        return its

    # ---- bending
    for k in range(1, n_inc + 1):
        its = bend_to(the * (k - 1) / n_inc, the * k / n_inc)
        log_its.append(its)
        say(f"bending increment {k}/{n_inc}: angle {np.degrees(the * k / n_inc):.4f} deg, {its} Newton iterations")
    Kf, F = assemble()
    U_load = u.x.array.copy()
    s_load = mat.cauchy().copy()
    f_end = np.zeros(nfull)
    for c in range(3):
        f_end[3 * be_ + c] = F[3 * be_ + c]
    xe = (X[end] + U_load.reshape(-1, 3)[be_])
    fe = F.reshape(-1, 3)[be_]
    xc = xe.mean(0)                                                 # about the end section's centre (bending moment)
    M = float(((xe[:, 2] - xc[2]) * fe[:, 0] - (xe[:, 0] - xc[0]) * fe[:, 2]).sum())
    net = float(np.abs(fe.sum(0)[[0, 2]]).max())                    # (x, z: the cut faces' y reactions excluded)
    # ---- release: every point unloads - a point on the yield surface gets the elastic slope in the tangent (reverse
    # yielding beyond 1 % of the yield stress still gets the plastic one)
    phase["tangent_ftol"] = 0.01 * sy
    T = system(0.0, "release")
    for k in range(1, n_rel + 1):
        s = k / n_rel
        try:
            its = newton(T, (1.0 - s) * f_end, f"release increment {k}")
        except NoConvergence as e:
            raise SystemExit(f"springback FEniCSx: the release did not converge ({e})") from None
        mat.update(True)
        say(f"release increment {k}/{n_rel}: end reactions at {100 * (1 - s):.0f} %, {its} Newton iterations")
    U_end = u.x.array.copy()
    s_end = mat.cauchy().copy()
    # ---- nodal values: quadrature points -> element corners (linear fit, as CalculiX) -> node means
    pts = mat.pts
    Aq = np.hstack([np.ones((len(pts), 1)), pts])                  # (nq, 4)
    Nv = np.hstack([np.ones((4, 1)), np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], float)])
    Ext = Nv @ np.linalg.inv(Aq)                                    # corner values = Ext @ qp values
    ncell, nq = mat.ncell, mat.nq
    gdm = np.asarray(msh.geometry.dofmap)[:ncell, :4]
    igi = np.asarray(msh.geometry.input_global_indices)
    corner_node = igi[gdm]                                          # (ncell, 4) input node ids

    def to_nodes(qv):
        qv = np.asarray(qv, float).reshape(ncell, nq, -1)
        cv = np.einsum("kq,cqj->ckj", Ext, qv)                     # (ncell, 4, m)
        acc = np.zeros((len(X), qv.shape[2]))
        cnt = np.zeros(len(X))
        for k in range(4):
            np.add.at(acc, corner_node[:, k], cv[:, k])
            np.add.at(cnt, corner_node[:, k], 1)
        ok = cnt > 0
        acc[ok] /= cnt[ok, None]
        edges = ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3))
        for j, (a, b_) in enumerate(edges):
            acc[tets[:, 4 + j]] = 0.5 * (acc[tets[:, a]] + acc[tets[:, b_]])
        return acc

    def six(s):
        return np.stack([s[:, 0, 0], s[:, 1, 1], s[:, 2, 2], s[:, 0, 1], s[:, 1, 2], s[:, 2, 0]], 1)
    node_u = node_of_blk                                            # block b -> node
    ul = np.zeros((len(X), 3))
    ue = np.zeros((len(X), 3))
    ul[node_u] = U_load.reshape(-1, 3)
    ue[node_u] = U_end.reshape(-1, 3)
    out = dict(solver=f"FEniCSx {dolfinx.__version__} P2", u_load=ul, u_end=ue, s_load=to_nodes(six(s_load)),
               s_end=to_nodes(six(s_end)), peeq=to_nodes(mat.alpha)[:, 0], M_slice=M,
               notes=f"FEniCSx P2 finite-strain J2: {n_inc} bending increments ({int(np.sum(log_its))} Newton "
                     f"iterations), {n_rel} release increments; end plane net force {net:.2e} N; "
                     f"{time.time() - t_start:.1f} s")
    np.savez(job["out"], **out)
    say(out["notes"])
    progress.close()


if __name__ == "__main__":
    main(sys.argv[1])
