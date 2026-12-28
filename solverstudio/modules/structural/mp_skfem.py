"""Two-way coupled electric current + heat + structure on scikit-fem (SolverStudio's own staggered iteration).

P2 tetrahedra with the mesh's curved edges (as run_skfem). Every property is evaluated at the integration points
from the interpolated temperature (sigma(T), k(T), E(T), eps_th(T) - multiphysics.py), so the Joule heat
sigma(T) |grad V|^2 enters the heat equation exactly where it is computed (no nodal projection).

Steady state - Picard iteration on the temperature, under-relaxed:
    V_k   : div(sigma(T_k) grad V) = 0         (voltages held, currents into faces)
    T*    : div(k(T_k) grad T) + sigma(T_k) |grad V_k|^2 = 0 (+ temperatures, heat power, convection)
    T_k+1 = T_k + omega (T* - T_k)
    [deformed shape fed back: u_k+1 from T_k+1, the next V and T solved on the mesh moved by u_k+1]
    residual = max |T* - T_k| / max(max |T* - T0|, range of T*)   (and the same for u when it is fed back)
Over time - backward Euler, the same iteration within every step (residual on that step's solution).
The structure is solved at the converged temperature (at the end time over time).

For a current-driven wire with rho rising linearly with T this iteration contracts by (m L / pi)^2 per step
(m^2 = J^2 rho0 beta / k): it converges exactly when a steady state exists, and diverges past thermal runaway - the
run then stops and says so.

    python -m solverstudio.modules.structural.mp_skfem job.json
"""
from __future__ import annotations

import functools
import json
import sys

import numpy as np

from .common import load_job
from . import multiphysics as mp

INTORDER = 4


class Stop(Exception):
    """The coupled iteration cannot go on (non-physical property, divergence)."""


def main(job_path):
    import skfem as fe
    from skfem.helpers import dot, grad, sym_grad, trace, ddot
    from .run_skfem import assembly_threads, curved, solve_static
    nt = assembly_threads()
    BF = functools.partial(fe.BilinearForm, nthreads=nt)
    LF = functools.partial(fe.LinearForm, nthreads=nt)
    st, mesh, out = load_job(job_path)
    c = mp.settings(st)
    P = mesh.nodes
    corners = np.unique(mesh.tets[:, :4].ravel())
    cmap = -np.ones(len(P), np.int64)
    cmap[corners] = np.arange(len(corners))
    T4 = cmap[mesh.tets[:, :4]].T.copy()
    m0 = fe.MeshTet(P[corners].T.copy(), T4)
    fkey = {tuple(f): i for i, f in enumerate(np.sort(m0.facets, axis=0).T)}

    def facets_of(faces):
        tris = np.sort(cmap[mesh.face_tris(faces)], axis=1)
        return np.array([fkey[tuple(t)] for t in tris], np.int64)
    ekey = {tuple(sorted(e)): i for i, e in enumerate(m0.edges.T)}
    mids = []
    if mesh.quadratic:
        from ...core.mesher import TET10_EDGES
        for k, (a, b_) in enumerate(TET10_EDGES):
            for ca, cb, mn in zip(cmap[mesh.tets[:, a]], cmap[mesh.tets[:, b_]], mesh.tets[:, 4 + k]):
                mids.append((mn, ekey[tuple(sorted((ca, cb)))]))
    mids = np.unique(np.array(mids, np.int64).reshape(-1, 2), axis=0)
    m0 = curved(m0, P, corners, mids)
    el = fe.ElementTetP2()
    ev = fe.ElementVector(el)
    b0 = fe.Basis(m0, el, intorder=INTORDER)
    bv = fe.Basis(m0, ev, intorder=INTORDER)

    def to_nodes(basis, x, comps):
        res = np.zeros((len(P), comps))
        for k in range(comps):
            res[corners, k] = x[basis.nodal_dofs[k]]
            if len(mids):
                res[mids[:, 0], k] = x[basis.edge_dofs[k][mids[:, 1]]]
        return res if comps > 1 else res[:, 0]

    @BF
    def cond(u, v, w):
        return w["s"] * dot(grad(u), grad(v))

    @BF
    def mass(u, v, w):
        return w["s"] * u * v

    @LF
    def src(v, w):
        return w["q"] * v

    @fe.Functional
    def integral(w):
        return w["q"]

    sig_faces = [ld for ld in st.loads if ld.kind in ("voltage", "current")]
    th_loads = [ld for ld in st.loads if ld.kind in ("temperature", "heat_flux", "convection")]
    k0 = float(st.conductivity)
    rc = float(st.material["density"]) * float(st.cp) * 1e-9           # J/(mm^3 K)

    def dirichlet(basis, kind):
        D, val, groups = [], np.zeros(basis.N), []
        for ld in st.loads:
            if ld.kind == kind:
                d = basis.get_dofs(facets=facets_of(ld.faces)).all()
                D.append(d)
                groups.append(d)
                val[d] = ld.value
        D = np.unique(np.concatenate(D)) if D else np.array([], np.int64)
        return D, val, groups

    def solve_lin(K, f, D, val):
        return fe.solve(*fe.condense(K, f, x=val, D=D)) if len(D) else fe.solve(K, f)

    def basis_on(u_nodes):
        """P2 basis on the mesh moved by the nodal displacement - or the undeformed one."""
        if u_nodes is None:
            return b0
        Pu = P + u_nodes
        m = curved(fe.MeshTet(Pu[corners].T.copy(), T4), Pu, corners, mids)
        return fe.Basis(m, el, intorder=INTORDER)

    def facet_basis(basis, faces):
        return fe.FacetBasis(basis.mesh, el, facets=facets_of(faces))

    def electric(basis, T):
        """V, Joule heat at the integration points (W/mm^3), its integral (W), the terminal current (A)."""
        Tq = basis.interpolate(T).value
        s = mp.sigma_of(c, st.sigma, Tq)
        if not np.all(np.isfinite(s)):
            raise Stop(f"the resistivity law 1 + beta (T - T0) reaches zero or below (T = {np.nanmax(Tq):.4g} °C): no "
                       "physical steady state")
        s = s * 1e-3                                                 # S/mm
        K = cond.assemble(basis, s=s)
        f = np.zeros(basis.N)
        for ld in sig_faces:
            if ld.kind == "current":
                fb = facet_basis(basis, ld.faces)
                f += src.assemble(fb, q=ld.value / _area(fb))      # uniform current density, total I
        D, val, groups = dirichlet(basis, "voltage")
        V = solve_lin(K, f, D, val)
        r = K @ V - f
        # the current through the part: half of everything that passes the terminals (held faces and current loads)
        cur = 0.5 * (sum(abs(float(r[g].sum())) for g in groups)
                     + sum(abs(ld.value) for ld in sig_faces if ld.kind == "current"))
        gv = basis.interpolate(V).grad
        q = s * (gv[0] ** 2 + gv[1] ** 2 + gv[2] ** 2)
        return V, q, float(integral.assemble(basis, q=q)), cur

    def _area(fb):
        return float(fe.Functional(lambda w: 1.0 + 0.0 * w.x[0]).assemble(fb))

    def thermal(basis, T, q, T_old=None, dt=None):
        Tq = basis.interpolate(T).value
        k = mp.k_of(c, k0, Tq)
        if not np.all(np.isfinite(k)):
            raise Stop("the conductivity law k0 (1 + gamma (T - T0)) reaches zero or below: no physical solution")
        K = cond.assemble(basis, s=k * 1e-3)
        f = src.assemble(basis, q=q) if q is not None else np.zeros(basis.N)
        for ld in th_loads:
            if ld.kind == "heat_flux":
                fb = facet_basis(basis, ld.faces)
                f += src.assemble(fb, q=ld.value / _area(fb))
            elif ld.kind == "convection":
                fb = facet_basis(basis, ld.faces)
                h = ld.value * 1e-6
                K = K + mass.assemble(fb, s=h)
                f += src.assemble(fb, q=h * ld.value2)
        heat_K, heat_f = K, f
        if dt is not None:
            Mc = mass.assemble(basis, s=rc)
            K = K + Mc / dt
            f = f + Mc @ T_old / dt
        D, val, groups = dirichlet(basis, "temperature")
        Tn = solve_lin(K, f, D, val)
        r = heat_K @ Tn - heat_f
        heat = float(sum(x for x in (float(r[g].sum()) for g in groups) if x > 0)) if groups else None
        return Tn, heat

    E0, nu = float(st.material["E"]), float(st.material["nu"])

    @BF
    def elast(u, v, w):
        eu, ev_ = sym_grad(u), sym_grad(v)
        return w["lam"] * trace(eu) * trace(ev_) + 2.0 * w["mu"] * ddot(eu, ev_)

    @LF
    def therm(v, w):
        return w["kth"] * (grad(v)[0, 0] + grad(v)[1, 1] + grad(v)[2, 2])

    # fixtures and mechanical loads (as run_skfem)
    Dm = []
    for fx in st.fixtures:
        dofs = bv.get_dofs(facets=facets_of(fx.faces))
        if fx.kind == "fixed":
            Dm.append(dofs.all())
        else:
            if fx.kind == "roller":
                from .common import roller_axis
                ax = roller_axis(mesh, fx.faces)
            else:
                ax = "xyz".index(fx.kind[-1])
            Dm.append(dofs.all(f"u^{ax + 1}"))
    Dm = np.unique(np.concatenate(Dm)) if Dm else np.array([], np.int64)
    fmech = np.zeros(bv.N)
    for ld in st.loads:
        if ld.kind == "gravity":
            g = np.asarray(ld.direction, float)
            g = g / np.linalg.norm(g) * ld.value * 1000.0
            rho = float(st.material["density"]) * 1e-12
            fmech += LF(lambda v, w, g=g: rho * (g[0] * v[0] + g[1] * v[1] + g[2] * v[2])).assemble(bv)
        elif ld.kind == "force":
            fb = fe.FacetBasis(m0, ev, facets=facets_of(ld.faces))
            d = np.asarray(ld.direction, float)
            tr = d / np.linalg.norm(d) * ld.value / float(np.sum(fb.dx))
            fmech += LF(lambda v, w, tr=tr: tr[0] * v[0] + tr[1] * v[1] + tr[2] * v[2]).assemble(fb)
        elif ld.kind == "pressure":
            fb = fe.FacetBasis(m0, ev, facets=facets_of(ld.faces))
            fmech += LF(lambda v, w, p=ld.value: -p * dot(w.n, v)).assemble(fb)

    def structure(T):
        """Displacement (dofs), nodal von Mises (MPa), reaction (N) at the temperature T (P2 dofs)."""
        Tq = b0.interpolate(T).value
        E = mp.E_of(c, E0, Tq) * 1000.0
        lam = E * nu / ((1 + nu) * (1 - 2 * nu))
        mu = E / (2 * (1 + nu))
        eth = mp.eps_th(c, float(st.alpha), float(st.t_ref), Tq)
        K = elast.assemble(bv, lam=lam, mu=mu)
        f = fmech + therm.assemble(bv, kth=(3 * lam + 2 * mu) * eth)
        u = solve_static(fe, bv, K, f, Dm)
        r = K @ u - f
        R = np.zeros(3)
        for k in range(3):
            allc = np.concatenate([bv.nodal_dofs[k], bv.edge_dofs[k]])
            R[k] = r[np.intersect1d(allc, Dm)].sum()
        G = bv.interpolate(u).grad                                   # (3, 3, nel, nqp)
        eps = 0.5 * (G + np.swapaxes(G, 0, 1))
        tr_ = eps[0, 0] + eps[1, 1] + eps[2, 2]
        S = 2 * mu * eps
        for i in range(3):
            S[i, i] = S[i, i] + lam * tr_ - (3 * lam + 2 * mu) * eth
        vm = np.sqrt(0.5 * ((S[0, 0] - S[1, 1]) ** 2 + (S[1, 1] - S[2, 2]) ** 2 + (S[2, 2] - S[0, 0]) ** 2)
                     + 3 * (S[0, 1] ** 2 + S[1, 2] ** 2 + S[2, 0] ** 2))
        M = mass.assemble(b0, s=1.0)
        vmn = fe.solve(M, src.assemble(b0, q=vm))                   # L2 projection on P2
        return u, to_nodes(b0, vmn, 1), R

    def nodes_to_dofs(x):
        v = np.zeros(b0.N)
        v[b0.nodal_dofs[0]] = x[corners]
        if len(mids):
            v[b0.edge_dofs[0][mids[:, 1]]] = x[mids[:, 0]]
        else:
            v[b0.edge_dofs[0]] = 0.5 * (x[corners][m0.edges[0]] + x[corners][m0.edges[1]])
        return v

    def residual(Tn, Tk, ref):
        scale = max(float(np.max(np.abs(Tn - c["t0"]))), float(np.ptp(Tn)),
                    float(np.max(np.abs(Tn - ref))) if ref is not None else 0.0, 1e-9)
        return float(np.max(np.abs(Tn - Tk))) / scale

    relax, tol, nmax = c["relax"], c["tol"], c["iterations"]
    cpl = {"converged": False, "iterations": 0, "history": [], "transient": bool(st.transient),
           "measure": "largest temperature change of an iteration / largest temperature rise"
                      + (" (and the same for the displacement)" if c["deform"] else ""), "message": ""}
    res = {"solver": "scikit-fem P2 tetra (two-way)", "nodes": P}
    has_el = bool(sig_faces)
    T = np.full(b0.N, float(st.t_init if st.transient else c["t0"]))
    Dt, valt, _ = dirichlet(b0, "temperature")
    if not st.transient and not th_loads:
        # no thermal loads: the part is at the uniform temperature (as the one-way chain)
        T = np.full(b0.N, float(st.t_uniform))
        has_el = False
    if len(Dt) and not st.transient:
        T[Dt] = valt[Dt]
    V = q = None
    Pw = cur = heat = None
    u_nodes = None
    frames, times = [], []
    hist = []
    try:
        if not st.transient:
            if th_loads:
                grow, step_abs = 0, []
                for it in range(1, nmax + 1):
                    basis = basis_on(u_nodes)
                    if has_el:
                        V, q, Pw, cur = electric(basis, T)
                    Ts, heat = thermal(basis, T, q)
                    r_ = residual(Ts, T, None)
                    step_abs.append(float(np.max(np.abs(Ts - T))))
                    T = T + relax * (Ts - T)
                    if c["deform"]:
                        u, _vm, _R = structure(T)
                        un = to_nodes(bv, u, 3)
                        du = 0.0 if u_nodes is None else float(np.max(np.abs(un - u_nodes)))
                        r_ = max(r_, du / max(float(np.max(np.abs(un))), 1e-30) if u_nodes is not None else 1.0)
                        u_nodes = un
                    hist.append([it, r_])
                    print(f"coupling iteration {it}: residual {r_:.3e}  T max {np.max(T):.6g}", flush=True)
                    if r_ < tol and it > 1:
                        cpl["converged"] = True
                        break
                    # diverging: the temperature change of an iteration grows from one iteration to the next (a
                    # converging iteration shrinks it geometrically)
                    grow = grow + 1 if len(step_abs) > 1 and step_abs[-1] > step_abs[-2] else 0
                    if (it >= 8 and grow >= 6) or np.max(np.abs(T)) > 1e6:
                        raise Stop("the iteration diverges - the temperature grows at every iteration: no steady "
                                   "state (thermal runaway: the Joule heat rises with the temperature faster than "
                                   "the heat can leave)")
                cpl["history"], cpl["iterations"] = hist, len(hist)
                if not cpl["converged"]:
                    cpl["message"] = (f"not converged after {len(hist)} iterations (residual {hist[-1][1]:.3g}, "
                                      f"tolerance {tol:g})")
                if has_el:                               # V and the heat at the converged temperature
                    V, q, Pw, cur = electric(basis_on(u_nodes), T)
            else:
                cpl.update(converged=True, iterations=1, history=[[1, 0.0]])
        else:
            n = max(int(st.n_steps), 1)
            dt = float(st.t_end) / n
            every = mp.frame_every(n)
            T = np.full(b0.N, float(st.t_init))
            frames, times = [to_nodes(b0, T, 1)], [0.0]
            cpl["converged"] = True
            for step in range(1, n + 1):
                T_old = T.copy()
                ok = False
                for it in range(1, nmax + 1):
                    if has_el:
                        V, q, Pw, cur = electric(b0, T)
                    Ts, heat = thermal(b0, T, q, T_old, dt)
                    r_ = residual(Ts, T, T_old)
                    T = T + relax * (Ts - T)
                    if r_ < tol:
                        ok = True
                        break
                    if np.max(np.abs(T)) > 1e6:
                        raise Stop(f"the temperature grows without bound in step {step}")
                hist.append([step * dt, r_, it])
                if not ok:
                    cpl["converged"] = False
                    cpl["message"] = (f"the coupling did not converge within step {step} (t = {step * dt:.4g} s) "
                                      f"after {it} iterations (residual {r_:.3g}) - use more iterations or smaller "
                                      "time steps")
                    break
                if step % every == 0 or step == n:
                    frames.append(to_nodes(b0, T, 1))
                    times.append(step * dt)
            cpl["history"], cpl["iterations"] = hist, int(sum(h[2] for h in hist))
            if has_el:
                V, q, Pw, cur = electric(b0, T)
            res.update(frames=np.array(frames), times=np.array(times))
    except Stop as e:
        cpl["converged"] = False
        cpl["message"] = str(e)
        cpl["history"] = hist
        cpl["iterations"] = len(hist)
    if np.all(np.isfinite(T)) and np.max(np.abs(T)) < 1e6:
        u, vm, R = structure(T)
        res.update(disp=to_nodes(bv, u, 3), vm=vm, reaction=R)
    res["temp"] = to_nodes(b0, T, 1)
    if V is not None:
        res.update(volt=to_nodes(b0, V, 1), joule_w=Pw, current_a=cur)
    if heat is not None:
        res["heat"] = heat
    res["coupling"] = json.dumps(cpl)
    np.savez_compressed(out, **res)
    print(f"two-way coupling: {'converged' if cpl['converged'] else 'NOT converged'} after "
          f"{cpl['iterations']} iterations {cpl['message']}", flush=True)


if __name__ == "__main__":
    main(sys.argv[1])
