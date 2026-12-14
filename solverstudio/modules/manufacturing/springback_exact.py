"""Exact answers for the sheet-forming springback sub-type (close-out C5, process 4): pure bending of a wide strip
(plane strain) to a prescribed bend, then released. Sources and derivations: docs/research_manufacturing.md D1, F11.

Two references:

closed_form()  the classical small-strain answer with the plane-strain moduli: every fibre in plane strain with
    E' = E / (1 - nu^2) up to the plane-strain yield stress S = 2 sigma_y / sqrt 3, then perfectly plastic (or linearly
    hardening with the plane-strain plastic modulus 4 H / 3); plane sections; no stress through the thickness.
    Moment per unit width M = S t^2 / 4 (1 - (kappa_e / kappa)^2 / 3) (elastic - perfectly plastic), elastic unloading
    dkappa = 12 M / (E' t^3), R_i / R_f = 1 - 3 x + 4 x^3 with x = R_i S / (E' t) (Gardiner's form).

exact()        the same strip without those two simplifications - the problem the two springback solvers solve:
    finite-strain J2 (multiplicative plasticity, Hencky elastic strain, yield on the true stress, linear isotropic
    hardening - fenicsx_nl.py / CalculiX *PLASTIC with NLGEOM), uniform pure bending of the plane-strain strip into a
    circular arc: fibre zeta (reference distance from the inner face) at radius r(zeta), tangential stretch
    lambda_t = kappa0 r (kappa0 = bend angle per unit reference length), radial stretch dr/dzeta; the principal axes are
    fixed in the material, so the exponential-map return is the small-strain radial return in principal logarithmic
    strains. r(zeta) from the virtual work int (tau_t d ln lambda_t + tau_r d ln lambda_r) dzeta = 0 (the strong form is
    the radial equilibrium d(r sigma_r)/dr = sigma_t with sigma_r = 0 on both faces), linear elements in zeta, one
    fibre at each element centre, analytic tangent, Newton; loaded in `steps` increments of kappa0 (the return of each
    fibre path-exact for its piecewise-proportional log-strain path), released with kappa0 free and no moment. This is
    a 1-D computation of the exact solution (no assumption beyond uniform bending, which the boundary conditions of
    the 3-D models enforce); discretisation error O(1 / n^2) (checked by halving).
Units: mm, MPa (N/mm^2), moments per unit width in N mm / mm.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.linalg import solve_banded

SQ6 = math.sqrt(6.0)


def plane_strain_moduli(E, nu, sy, H):
    """(E', S, P', Et'): plane-strain modulus, yield stress, plastic modulus and tangent modulus of a fibre."""
    Ep = E / (1.0 - nu * nu)
    S = 2.0 * sy / math.sqrt(3.0)
    P = 4.0 * H / 3.0
    Et = Ep * P / (Ep + P) if P > 0 else 0.0
    return Ep, S, P, Et


def closed_form(t, E, nu, sy, H, kappa):
    """Classical small-strain plane-strain answer at curvature kappa (1/mm) of the mid surface (bilinear fibre law
    sigma = E' eps up to S, then S + Et' (eps - S / E')). Returns M (N mm / mm), dkappa, kappa_f, ratio R_i / R_f,
    residual stress at the outer (tension) face (MPa; the inner face has the opposite sign), surface stress under
    load."""
    Ep, S, P, Et = plane_strain_moduli(E, nu, sy, H)
    ey = S / Ep
    k = abs(float(kappa))
    c = ey / max(k, 1e-300)                      # half-depth of the elastic core
    h = t
    if c >= h / 2:                               # still elastic
        M = Ep * k * h ** 3 / 12.0
        s_out = Ep * k * h / 2
    else:
        M = 2.0 * (Ep * k * c ** 3 / 3.0 + (S - Et * ey) * (h * h / 4.0 - c * c) / 2.0 + Et * k * (h ** 3 / 8.0 - c ** 3) / 3.0)
        s_out = S + Et * (k * h / 2.0 - ey)
    dk = 12.0 * M / (Ep * t ** 3)
    return dict(M=M, dkappa=dk, kappa_f=k - dk, ratio=(k - dk) / k, res_outer=s_out - 6.0 * M / t ** 2,
                s_outer=s_out, kappa_e=2.0 * S / (Ep * t), x=S / (Ep * t * k))


def gardiner(t, E, nu, sy, R_i):
    """R_i / R_f = 4 x^3 - 3 x + 1, x = R_i S / (E' t) - the elastic - perfectly plastic closed form (plane strain)."""
    Ep, S, _P, _Et = plane_strain_moduli(E, nu, sy, 0.0)
    x = R_i * S / (Ep * t)
    return 4 * x ** 3 - 3 * x + 1


# ------------------------------------------------------------------------------------------------- the exact strip
def fibre(a, b, ep, al, mu, K, sy, H, tangent=False, ftol=0.0):
    """Return map of fibres with principal log strains (a, b, 0) (tangential, radial, width) from the committed
    plastic log strain ep (..., 3) and alpha (...): Kirchhoff tau (..., 3), new ep, new alpha, and (tangent) dtau/d(a, b)
    (..., 3, 2). Von Mises on the true stress tau / J, J = exp(a + b), linear hardening sigma_y + H alpha. The tangent
    is the plastic one only where the trial stress is above the yield surface by more than ftol (MPa): a fibre just ON
    the surface (a committed state, the first iterate of an unloading) gets the elastic slope - the release unloads."""
    e = np.stack([a, b, np.zeros_like(a)], -1) - ep
    tr = e.sum(-1)
    J = np.exp(a + b)
    dev = e - tr[..., None] / 3.0
    nd = np.sqrt((dev * dev).sum(-1))
    n = dev / np.maximum(nd, 1e-300)[..., None]
    q = SQ6 * mu * nd
    Y = sy + H * al
    f = q / J - Y
    yld = f > 0
    D = 3.0 * mu / J + H
    dg = np.where(yld, f / D, 0.0)
    tau = K * tr[..., None] + 2.0 * mu * dev - (SQ6 * mu * dg)[..., None] * n
    ep_new = ep + (math.sqrt(1.5) * dg)[..., None] * n
    out = (tau, ep_new, al + dg)
    if not tangent:
        return out
    I3 = np.eye(3)
    one = np.ones(3)
    Pdev = I3 - np.outer(one, one) / 3.0
    C = K * np.outer(one, one) + 2.0 * mu * Pdev                       # elastic
    C = np.broadcast_to(C, e.shape[:-1] + (3, 3)).copy()
    # plastic correction: - sqrt6 mu [n (x) dg' + dg (P - n n) / |dev|]
    df = (SQ6 * mu * n) / J[..., None] - (q / J)[..., None] * one
    ddg = df / D[..., None] + (f * 3.0 * mu / J / D ** 2)[..., None] * one
    nn = np.einsum("...i,...j->...ij", n, n)
    corr = SQ6 * mu * (np.einsum("...i,...j->...ij", n, ddg)
                       + (dg / np.maximum(nd, 1e-300))[..., None, None] * (Pdev - nn))
    C = C - np.where((f > ftol)[..., None, None], corr, 0.0)
    return out + (C[..., :, :2],)


class Strip1D:
    """Plane-strain strip of thickness t in uniform bending, n linear elements through the thickness (one fibre at
    each element centre), unknowns w_j = r_j - 1 / kappa0 at the nodes (zeta_j = j t / n from the inner face)."""

    def __init__(self, t, E, nu, sy, H, n=400):
        self.t, self.E, self.nu, self.sy, self.H, self.n = float(t), float(E), float(nu), float(sy), float(H), int(n)
        self.mu = E / (2.0 * (1.0 + nu))
        self.K = E / (3.0 * (1.0 - 2.0 * nu))
        self.h = self.t / self.n
        self.zeta = np.linspace(0.0, self.t, self.n + 1)
        self.zc = 0.5 * (self.zeta[:-1] + self.zeta[1:])
        self.ep = np.zeros((self.n, 3))
        self.al = np.zeros(self.n)
        self.w = self.zeta - self.t / 2.0          # unbent: the mid fibre unstretched
        self.k0 = 0.0

    # element quantities
    def _fibres(self, w, k0, tangent=True, ftol=0.0):
        wc = 0.5 * (w[:-1] + w[1:])
        lt = 1.0 + k0 * wc
        lr = (w[1:] - w[:-1]) / self.h
        if np.any(lt <= 0) or np.any(lr <= 0):
            raise FloatingPointError("a fibre folded (stretch <= 0)")
        res = fibre(np.log(lt), np.log(lr), self.ep, self.al, self.mu, self.K, self.sy, self.H, tangent, ftol)
        return (wc, lt, lr) + res

    def system(self, w, k0, with_k=False, ftol=0.0):
        """Residual R (n+1), banded tangent (3, n+1) and, with_k, dR/dk0 (n+1), G, dG/dw (n+1), dG/dk0."""
        h, n = self.h, self.n
        wc, lt, lr, tau, _ep, _al, C = self._fibres(w, k0, True, ftol)
        A = tau[:, 0] / lt
        B = tau[:, 1] / lr
        R = np.zeros(n + 1)
        R[:-1] += 0.5 * h * k0 * A - B
        R[1:] += 0.5 * h * k0 * A + B
        # derivatives w.r.t. the element's nodes (a: j, b: j+1)
        da = k0 / (2.0 * lt)                                   # d ln lt / dw_a = d ln lt / dw_b
        db = 1.0 / (h * lr)                                    # d ln lr / dw_b = - d ln lr / dw_a
        dA_a = (C[:, 0, 0] * da - C[:, 0, 1] * db) / lt - A * k0 / (2.0 * lt)
        dA_b = (C[:, 0, 0] * da + C[:, 0, 1] * db) / lt - A * k0 / (2.0 * lt)
        dB_a = (C[:, 1, 0] * da - C[:, 1, 1] * db) / lr + B / (h * lr)
        dB_b = (C[:, 1, 0] * da + C[:, 1, 1] * db) / lr - B / (h * lr)
        # element matrix rows: Ra = 0.5 h k0 A - B, Rb = 0.5 h k0 A + B
        kaa = 0.5 * h * k0 * dA_a - dB_a
        kab = 0.5 * h * k0 * dA_b - dB_b
        kba = 0.5 * h * k0 * dA_a + dB_a
        kbb = 0.5 * h * k0 * dA_b + dB_b
        Ab = np.zeros((3, n + 1))                              # banded (upper, diag, lower)
        Ab[1, :-1] += kaa
        Ab[1, 1:] += kbb
        Ab[0, 1:] += kab                                       # row a, column b (upper diagonal)
        Ab[2, :-1] += kba                                      # row b, column a (lower diagonal)
        if not with_k:
            return R, Ab
        dlt_k = wc / lt                                        # d ln lt / dk0 at fixed w
        dA_k = C[:, 0, 0] * dlt_k / lt - A * wc / lt
        dB_k = C[:, 1, 0] * dlt_k / lr
        Rk = np.zeros(n + 1)
        Rk[:-1] += 0.5 * h * A + 0.5 * h * k0 * dA_k - dB_k
        Rk[1:] += 0.5 * h * A + 0.5 * h * k0 * dA_k + dB_k
        G = float((h * A * wc).sum())
        Gw = np.zeros(n + 1)
        Gw[:-1] += h * (dA_a * wc + 0.5 * A)
        Gw[1:] += h * (dA_b * wc + 0.5 * A)
        Gk = float((h * dA_k * wc).sum())
        return R, Ab, Rk, G, Gw, Gk

    def _converged(self, R, dx):
        """The Newton update is at round-off (1e-12 of the thickness) and the residual small against the yield
        stress (its floor is round-off: w differences of h out of values of order t, ~1e-9 MPa)."""
        return np.abs(dx).max() < 1e-12 * self.t and np.abs(R).max() < 1e-6 * max(self.sy, 1e-30)

    def load_to(self, k_target, steps=100):
        """Bend from the current kappa0 to k_target in `steps` equal increments (each fibre's state committed)."""
        k_start = self.k0
        w = self.w.copy()
        for s in range(1, steps + 1):
            k0 = k_start + (k_target - k_start) * s / steps
            # predictor: the unstretched fibre stays at the same zeta -> keep w (r follows 1 / k0)
            for _it in range(60):
                R, Ab = self.system(w, k0)
                dw = solve_banded((1, 1), Ab, -R)
                w = w + dw
                if self._converged(R, dw):
                    break
            else:
                raise RuntimeError(f"springback exact: bending step {s} did not converge")
            self._commit(w, k0)
        return self

    def _commit(self, w, k0):
        wc, lt, lr, tau, ep, al = self._fibres(w, k0, tangent=False)
        self.ep, self.al, self.w, self.k0 = ep, al, w, k0

    def release(self):
        """Remove the moment: kappa0 free, G = 0 (bordered banded Newton). The fibres unload elastically unless the
        reverse loading yields them again (handled by the same return map)."""
        w, k0 = self.w.copy(), self.k0
        for _it in range(80):
            R, Ab, Rk, G, Gw, Gk = self.system(w, k0, with_k=True, ftol=1e-6 * self.sy)
            y1 = solve_banded((1, 1), Ab, -R)
            y2 = solve_banded((1, 1), Ab, Rk)
            dk = (-G - Gw @ y1) / (Gk - Gw @ y2)
            dw = y1 - y2 * dk
            w, k0 = w + dw, k0 + dk
            if self._converged(np.r_[R, G / self.t ** 2], np.r_[dw, dk * self.t * self.t]):
                break
        else:
            raise RuntimeError("springback exact: the release did not converge")
        self._commit(w, k0)
        return self

    # outputs
    def stresses(self):
        """Cauchy stresses (n, 3) at the element centres (tangential, radial, width)."""
        wc, lt, lr, tau, _ep, _al = self._fibres(self.w, self.k0, tangent=False)
        return tau / (lt * lr)[:, None]

    def moment(self):
        """Bending moment per unit width (N mm / mm) about the mid fibre: int sigma_t (r - r_mid) dr."""
        wc, lt, lr, tau, _ep, _al = self._fibres(self.w, self.k0, tangent=False)
        sig = tau[:, 0] / (lt * lr)
        w_mid = np.interp(self.t / 2.0, self.zeta, self.w)
        return float((sig * (wc - w_mid) * lr * self.h).sum())

    def surface_stress(self):
        """Tangential Cauchy stress at the inner (zeta = 0) and outer (zeta = t) faces: the fibre centres extrapolated
        linearly (exact for the linear residual profile of the plastic zone, O(h^2) otherwise)."""
        s = self.stresses()[:, 0]
        return 1.5 * s[0] - 0.5 * s[1], 1.5 * s[-1] - 0.5 * s[-2]

    def radius(self, zeta):
        return 1.0 / self.k0 + float(np.interp(zeta, self.zeta, self.w))


def exact(t, E, nu, sy, H, kappa, n=400, steps=100):
    """Bend the strip to kappa0 = kappa (bend angle per unit reference length, 1/mm), release. Returns a dict:
    M (N mm / mm under load), k_i, k_f (angle per unit length), R_i, R_f (mid-thickness radius, mm), ratio
    (R_i / R_f), angle_ratio (k_f / k_i), res_inner / res_outer (residual tangential stress at the faces, MPa),
    s_inner / s_outer (under load), zeta (n element centres), sig_load / sig_res (tangential stress profiles), M_f
    (moment left after the release - zero to round-off)."""
    s = Strip1D(t, E, nu, sy, H, n)
    s.load_to(kappa, steps)
    M = s.moment()
    s_in, s_out = s.surface_stress()
    sig_load = s.stresses()[:, 0].copy()
    R_i = s.radius(t / 2.0)
    k_i = s.k0
    s.release()
    r_in, r_out = s.surface_stress()
    return dict(M=M, k_i=k_i, k_f=s.k0, R_i=R_i, R_f=s.radius(t / 2.0), ratio=R_i / s.radius(t / 2.0),
                angle_ratio=s.k0 / k_i, s_inner=s_in, s_outer=s_out, res_inner=r_in, res_outer=r_out,
                zeta=s.zc.copy(), sig_load=sig_load, sig_res=s.stresses()[:, 0].copy(), M_f=s.moment())
