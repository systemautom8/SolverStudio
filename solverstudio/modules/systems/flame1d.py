"""A second solver for the laminar flame (2026-12-25): until then the flame speed came from Cantera's FreeFlame alone, a
number from one program next to a flame temperature that three had checked.

The flame travels through a tube of fresh gas; in the frame of the flame, with M the mass flow per area (kg/m2/s), at
constant pressure:

    rho dY_k/dt  = -M dY_k/dx - dj_k/dx + w_k W_k
    rho cp dT/dt = -M cp dT/dx + d/dx(lambda dT/dx) - (sum j_k cp_k) dT/dx - sum h_k w_k W_k
    j_k = -rho W_k/W D_k dX_k/dx, corrected so that the fluxes add up to nothing

and the flame speed is M / rho(fresh gas) once nothing changes any more. Reaction rates w, heat capacities, enthalpies,
conductivity lambda and diffusion coefficients D come from the same GRI-Mech 3.0 data as Cantera's flame, through
Cantera's functions for one gas state. Everything else is independent of it: finite volumes with second-order
differences for the flow (Cantera: first-order upwind), an own grid that follows the profiles, linearly implicit time
steps from a guessed profile until the steady flame is reached (Cantera: damped Newton with a freed temperature), and M
found from the condition that the flame stays where it is.

So the two check each other's numbers, not the chemistry: that is compared with measured flame speeds in
tests/bench_combustion_ref.py.

    python -m solverstudio.modules.systems.flame1d       (a JSON job on stdin, one JSON line of result on stdout)
"""
from __future__ import annotations

import json
import math
import os
import subprocess
import sys

import numpy as np


# ------------------------------------------------------------------ the gas, state by state
class _Gas:
    def __init__(self, p):
        from . import domains as D
        self.g = D._gas(p)
        self.P, self.W, self.K = self.g.P, np.asarray(self.g.molecular_weights), self.g.n_species
        self.T0, self.Y0, self.rho0 = self.g.T, np.asarray(self.g.Y), self.g.density
        self.lam0, self.cp0 = self.g.thermal_conductivity, self.g.cp_mass
        b = D._gas(p)
        b.equilibrate("HP")
        self.Tb, self.Yb = b.T, np.asarray(b.Y)

    def set(self, u):
        self.g.set_unnormalized_mass_fractions(u[1:])
        self.g.TP = u[0], self.P

    def nodes(self, U, jac):
        """At every node: density, cp, cp of the species (J/kg/K), the rates of change by reaction (dT/dt, dY/dt) and,
        if asked for, their derivatives (from Cantera's rate derivatives by concentration and temperature)."""
        n, K, W = len(U), self.K, self.W
        rho, cp, cpk, src = np.empty(n), np.empty(n), np.empty((n, K)), np.empty((n, K + 1))
        J = np.empty((n, K + 1, K + 1)) if jac else None
        g = self.g
        for i, u in enumerate(U):
            self.set(u)
            w, h = g.net_production_rates, g.partial_molar_enthalpies
            r, c, T, cm = g.density, g.cp_mass, u[0], g.partial_molar_cp
            rho[i], cp[i], cpk[i] = r, c, cm / W
            s = src[i]
            s[0], s[1:] = -(h @ w) / (r * c), w * W / r
            if jac:
                dc, wm = np.asarray(g.net_production_rates_ddCi), g.mean_molecular_weight
                a = dc @ g.concentrations
                dY = dc * (r / W) - np.outer(a, wm / W)           # d(w_k)/d(Y_j) at constant pressure
                dT = np.asarray(g.net_production_rates_ddT) - a / T
                b = J[i]
                b[1:, 1:] = (W / r)[:, None] * dY + np.outer(s[1:], wm / W)
                b[1:, 0] = W / r * dT + s[1:] / T
                b[0, 1:] = -(h @ dY) / (r * c) + s[0] * (wm / W - cpk[i] / c)
                b[0, 0] = -(h @ dT + cm @ w) / (r * c) + s[0] / T
        return rho, cp, cpk, src, J

    def faces(self, U):
        """Half way between the nodes: conductivity, rho W_k/W D_k and the composition."""
        n = len(U) - 1
        lam, G, Ym = np.empty(n), np.empty((n, self.K)), 0.5 * (U[1:] + U[:-1])
        for i in range(n):
            self.set(Ym[i])
            lam[i] = self.g.thermal_conductivity
            G[i] = self.g.density * self.W / self.g.mean_molecular_weight * self.g.mix_diff_coeffs
        return lam, G, Ym[:, 1:]


# ------------------------------------------------------------------ one time step
def _solve_blocks(A, B, C, R):
    """Block tridiagonal system A_i x_(i-1) + B_i x_i + C_i x_(i+1) = R_i (R with several right-hand sides)."""
    n = len(B)
    Cp, Rp = [None] * n, [None] * n
    Cp[0], Rp[0] = np.linalg.solve(B[0], C[0]), np.linalg.solve(B[0], R[0])
    for i in range(1, n):
        S = np.linalg.solve(B[i] - A[i] @ Cp[i - 1], np.hstack([C[i], R[i] - A[i] @ Rp[i - 1]]))
        Cp[i], Rp[i] = S[:, :C[i].shape[1]], S[:, C[i].shape[1]:]
    for i in range(n - 2, -1, -1):
        Rp[i] = Rp[i] - Cp[i] @ Rp[i + 1]
    return np.array(Rp)


def _mixed(G, Ym, X, s):
    """Derivative by Y of the diffusion flux G dX - Ym sum(G dX), with X_k = Y_k W / W_k, so that
    dX_k/dY_l = (k = l) s_k - X_k s_l, s_k = W / W_k."""
    GX = G * X
    out = (Ym * GX.sum(axis=1, keepdims=True) - GX)[:, :, None] * s[:, None, :] - Ym[:, :, None] * (G * s)[:, None, :]
    k = np.arange(G.shape[1])
    out[:, k, k] += G * s
    return out


def _march(gas, x, U, M, tol=1e-6, max_steps=400):
    """Time steps to the steady flame on the grid x: (U, M, number of steps)."""
    W, n, m = gas.W, len(x), gas.K + 1
    dx = np.diff(x)
    dm, dp, db = dx[:-1], dx[1:], 0.5 * (dx[:-1] + dx[1:])
    Tfix = gas.T0 + 0.35 * (gas.Tb - gas.T0)
    f = int(np.argmin(np.abs(U[:, 0] - Tfix)))                    # the flame is held at this node
    Tfix = U[f, 0]
    scale = np.maximum(np.maximum(gas.Y0, gas.Yb), 1e-3)
    dt, quiet = 2e-6, 0
    tflame = gas.lam0 / gas.cp0 / gas.rho0 / (M / gas.rho0) ** 2
    eye = np.eye(m)
    for step in range(max_steps):
        rho, cp, cpk, src, J = gas.nodes(U, True)
        lam, G, Ym = gas.faces(U)
        sW = 1.0 / (U[:, 1:] / W).sum(axis=1)[:, None] / W         # mean molecular weight / molecular weight
        X = U[:, 1:] * sW
        # difference formula of the flow term: second order where the cell is fine enough, upwind where it is not
        # (in between a mixture: a switch would keep the last digits from settling)
        fine = np.clip(4.0 - 2.0 * M * cp[1:-1] * np.maximum(dm, dp) / np.minimum(lam[:-1], lam[1:]), 0.0, 1.0)
        cl = -fine * dp / (dm * (dm + dp)) - (1.0 - fine) / dm
        cc = fine * (dp - dm) / (dm * dp) + (1.0 - fine) / dm
        cr = fine * dm / (dp * (dm + dp))
        grad = cl[:, None] * U[:-2] + cc[:, None] * U[1:-1] + cr[:, None] * U[2:]
        # diffusion: j = -(G dX - Ym sum(G dX)) (the fluxes add up to nothing)
        G /= dx[:, None]
        j = G * np.diff(X, axis=0)
        j = Ym * j.sum(axis=1, keepdims=True) - j
        q = (0.5 * (j[:-1] + j[1:]) * cpk[1:-1]).sum(axis=1)
        heat = (lam[1:] * np.diff(U[:, 0])[1:] / dp - lam[:-1] * np.diff(U[:, 0])[:-1] / dm) / db
        r, rc = rho[1:-1], rho[1:-1] * cp[1:-1]
        F = np.empty((n - 2, m))
        F[:, 0] = (-(M * cp[1:-1] + q) * grad[:, 0] + heat) / rc + src[1:-1, 0]
        F[:, 1:] = (-M * grad[:, 1:] - np.diff(j, axis=0) / db[:, None]) / r[:, None] + src[1:-1, 1:]
        # the same, linearised
        A, B, C = np.zeros((n - 2, m, m)), eye / dt - J[1:-1], np.zeros((n - 2, m, m))
        GL, GR, YL, YR = G[:-1] / (r * db)[:, None], G[1:] / (r * db)[:, None], Ym[:-1], Ym[1:]
        A[:, 1:, 1:], C[:, 1:, 1:] = -_mixed(GL, YL, X[:-2], sW[:-2]), -_mixed(GR, YR, X[2:], sW[2:])
        B[:, 1:, 1:] += _mixed(GL, YL, X[1:-1], sW[1:-1]) + _mixed(GR, YR, X[1:-1], sW[1:-1])
        k = np.arange(1, m)
        for Q, c in ((A, cl), (B, cc), (C, cr)):
            Q[:, k, k] += (M * c / r)[:, None]
            Q[:, 0, 0] += (M * cp[1:-1] + q) * c / rc
        A[:, 0, 0] -= lam[:-1] / dm / db / rc
        C[:, 0, 0] -= lam[1:] / dp / db / rc
        B[:, 0, 0] += (lam[:-1] / dm + lam[1:] / dp) / db / rc
        B[-1] += C[-1]                                            # hot end: nothing changes along x
        F_M = -grad / r[:, None]                                  # d F / d M
        d = _solve_blocks(A, B, C, np.stack([F, F_M], axis=2))
        dM = -(d[f - 1, 0, 0] + U[f, 0] - Tfix) / d[f - 1, 0, 1]
        dM = float(np.clip(dM, -0.5 * M, M))
        D = d[:, :, 0] + d[:, :, 1] * dM
        size = max(np.abs(D[:, 0]).max() / (gas.Tb - gas.T0), (np.abs(D[:, 1:]) / scale).max())
        if not np.isfinite(size) or size > 0.5:
            dt *= 0.25                                            # too far for one step
            if dt < 1e-12:
                raise RuntimeError("the flame calculation did not find a solution")
            continue
        U = U.copy()
        U[1:-1] += D
        U[1:-1, 1:] = np.maximum(U[1:-1, 1:], 0.0)
        U[1:-1, 1:] /= U[1:-1, 1:].sum(axis=1, keepdims=True)
        U[-1] = U[-2]
        M += dM
        quiet = quiet + 1 if dt > 20.0 * tflame and abs(dM) < tol * M and size < 1e-3 else 0
        if quiet >= 3:
            return U, M, step + 1
        dt = min(dt * min(2.0, 0.1 / max(size, 1e-9)), 1e3 * tflame)
    raise RuntimeError(f"the flame calculation was still changing after {max_steps} steps")


# ------------------------------------------------------------------ the grid
def _grid(gas, x, U, n, cold, hot):
    """n nodes that share out the changes of temperature and composition (and their bends) evenly; neighbouring cells
    differ by at most a quarter. cold, hot: lengths before and behind the steepest place."""
    s = int(np.argmax(np.gradient(U[:, 0], x)))
    a, b = x[s] - cold, x[s] + hot
    fine = np.unique(np.r_[np.linspace(a, b, 4001), x[(x > a) & (x < b)]])
    w = np.full(len(fine), 0.25 / (b - a))
    keep = [0] + [1 + k for k in np.nonzero(U[:, 1:].max(axis=0) > 1e-5)[0]]
    share = 1.0 / len(keep)
    for c in keep:
        v = np.interp(fine, x, U[:, c])
        g = np.abs(np.gradient(v, fine))
        big = 1.0 if c == 0 else share * 2.0
        w += big * g / max(np.trapezoid(g, fine), 1e-300)
        bend = np.abs(np.gradient(np.convolve(np.gradient(v, fine), np.ones(5) / 5, "same"), fine))
        w += 0.7 * big * bend / max(np.trapezoid(bend, fine), 1e-300)
    # cells grow by at most a quarter from one to the next: the density must not fall faster than that
    for _ in range(2):
        for i in range(1, len(fine)):
            w[i] = max(w[i], w[i - 1] / (1.0 + 0.25 * (fine[i] - fine[i - 1]) * w[i - 1] * n / 4.0))
        w = w[::-1]
        fine = -fine[::-1]
    c = np.r_[0.0, np.cumsum(0.5 * (w[1:] + w[:-1]) * np.diff(fine))]
    new = np.interp(np.linspace(0.0, c[-1], n), c, fine)
    new[0], new[-1] = a, b
    return new


def _onto(x, U, new):
    from scipy.interpolate import PchipInterpolator
    inside = np.clip(new, x[0], x[-1])
    V = np.maximum(PchipInterpolator(x, U, axis=0)(inside), 0.0)
    V[:, 1:] /= V[:, 1:].sum(axis=1, keepdims=True)
    return V


def _thickness(gas, x, U):
    """Thermal thickness of the flame (m): temperature rise over the steepest slope."""
    return (gas.Tb - gas.T0) / np.abs(np.gradient(U[:, 0], x)).max()


# ------------------------------------------------------------------ the study
def solve(p, nodes=(80, 120, 240)):
    """Flame speed (m/s), thermal thickness (mm) and profiles, on grids of nodes[-2] and nodes[-1] points: the finer one
    is the result, the difference shows its error."""
    gas = _Gas(p)
    # a first guess of the speed only sets the scale of the first grid
    s0 = {"H2": 1.5}.get(p["fuel"], 0.3) * (gas.T0 / 300.0) ** 1.7 * (gas.P / 101325.0) ** -0.4
    Tm = 0.5 * (gas.T0 + gas.Tb)
    d = 4.0 * gas.lam0 / gas.cp0 / gas.rho0 / s0 * (Tm / gas.T0) ** 0.7
    x = d * np.r_[-np.geomspace(12.0, 1.6, 12), np.linspace(-1.5, 1.5, nodes[0] - 28), np.geomspace(1.6, 40.0, 16)]
    z = 0.5 * (1.0 + np.tanh(2.0 * x / d))[:, None]
    U = (1 - z) * np.r_[gas.T0, gas.Y0] + z * np.r_[gas.Tb, gas.Yb]
    U[0], U[-1] = np.r_[gas.T0, gas.Y0], U[-2]
    M, S, steps = gas.rho0 * s0, [], []
    U, M, k = _march(gas, x, U, M, tol=1e-3)
    for lev, n in enumerate(nodes[1:]):
        for _ in range(2 if lev == 0 else 1):                     # the first grid is laid twice: the guess was rough
            dT = _thickness(gas, x, U)
            new = _grid(gas, x, U, n, 12.0 * dT + 3.0 * gas.lam0 / gas.cp0 / M, 60.0 * dT)
            U = _onto(x, U, new)
            U[0], x = np.r_[gas.T0, gas.Y0], new
            U, M, k = _march(gas, x, U, M)
        S.append(M / gas.rho0)
        steps.append(k)
    err = S[-1] / S[-2] - 1.0
    if abs(err) > 0.03:
        raise RuntimeError(f"the flame speed still changed by {100 * err:.1f} % on the finer grid")
    x = x - x[int(np.argmin(np.abs(U[:, 0] - 0.5 * (gas.T0 + gas.Tb))))]
    X = U[:, 1:] / gas.W
    X /= X.sum(axis=1, keepdims=True)
    rho, cp, _cpk, src, _J = gas.nodes(U, False)
    # gas velocity (the mass flow is the same everywhere) and the heat the reactions set free
    out = {"SL": S[-1], "SL_coarse": S[-2], "delta_mm": 1000 * _thickness(gas, x, U), "steps": steps, "nodes": len(x),
           "x_mm": 1000 * x, "T": U[:, 0], "u": M / rho, "hrr": src[:, 0] * rho * cp}
    for sp in (p["fuel"], "O2", "CO2", "H2O", "CO", "NO"):
        if sp in gas.g.species_names:
            out["X_" + sp] = X[:, gas.g.species_index(sp)]
    return out


def run(p):
    """solve(p) in a child process on one processor thread: Stop ends it, and the window keeps its own thread."""
    from ...core import runctl
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    env = {**os.environ, "OMP_NUM_THREADS": "1", "OPENBLAS_NUM_THREADS": "1", "MKL_NUM_THREADS": "1"}
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    r = runctl.run([sys.executable, "-m", "solverstudio.modules.systems.flame1d"], input=json.dumps(p),
                   capture_output=True, text=True, cwd=root, creationflags=flags, env=env)
    line = next((ln for ln in (r.stdout or "").splitlines()[::-1] if ln.startswith("{")), None)
    if r.returncode != 0 or line is None:
        raise RuntimeError(" | ".join((r.stderr or r.stdout or "").strip().splitlines()[-2:]) or "no result")
    out = json.loads(line)
    if "error" in out:
        raise RuntimeError(out["error"])
    return {k: (np.asarray(v, float) if isinstance(v, list) and k != "steps" else v) for k, v in out.items()}


def _child():
    p = json.loads(sys.stdin.read())
    try:
        out = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in solve(p).items()}
        if not math.isfinite(out["SL"]):
            out = {"error": "no flame speed"}
    except RuntimeError as e:
        out = {"error": str(e)}
    print(json.dumps(out), flush=True)


if __name__ == "__main__":
    _child()
