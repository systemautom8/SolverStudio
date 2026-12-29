"""SolverStudio SPH: the program's own weakly compressible SPH (WCSPH) for the 2-D free-surface study - Windows-native,
no WSL. Written from the published equations (no code taken from another SPH program); every formula and constant is
quoted with its source in docs/research_no_wsl.md, section 9:

  kernel        Wendland C2 in 2-D: W = aD (1 - q/2)^4 (2q + 1), 0 <= q = r/h <= 2, aD = 7 / (4 pi h^2)
                (Wendland 1995, as written in the DualSPHysics papers); h = sqrt(2) dp (DualSPHysics coefh 1.0 in 2-D)
  pressure      Tait equation of state P = B ((rho / rho0)^7 - 1), B = c0^2 rho0 / 7, c0 = 20 sqrt(g H)
                (Monaghan 1994; Batchelor 1974); H = the water column's height
  momentum      dv_a/dt = - sum_b m_b (P_a / rho_a^2 + P_b / rho_b^2 + Pi_ab) grad_a W_ab + g      (Monaghan 1992)
  viscosity     Pi_ab = - alpha c0 mu_ab / rho_ab (v_ab . r_ab < 0), mu_ab = h v_ab . r_ab / (r_ab^2 + 0.01 h^2),
                alpha = 0.02 (Monaghan 1992 artificial viscosity; alpha as in the DualSPHysics case of this study)
  density       drho_a/dt = sum_b m_b v_ab . grad_a W_ab + D_a; density diffusion D_a = delta h c0 lap(rho)_a on fluid
                pairs, the Laplacian in Brookshaw's form 2 sum_b V_b (f_a - f_b) r_ab . grad_a W_ab / r_ab^2, with the
                hydrostatic part removed (delta-SPH, Molteni & Colagrossi 2009; Fourtakas et al. 2019), delta = 0.1
  walls         mirrored ghost particles (the "Mirrored-Particles" kind of fluid extension): every fluid particle
                within 2h of the floor or a side wall has an image across it (two at a corner) with the normal
                velocity reversed - a free-slip wall - and, under the floor, the hydrostatic pressure continued through
                the wall (+ 2 rho0 g z). The tank's walls are straight, so the images are exact. (Option WALLS = "dbc":
                dynamic boundary particles, Crespo, Gomez-Gesteira & Dalrymple 2007 - three fixed layers; it
                converges more slowly: 3.5 % behind at dp 0.05 m, see docs/research_no_wsl.md, section 9.)
  time          symplectic position Verlet (drift - kick - drift; Leimkuhler, Reich & Skeel 1996), one force evaluation
                per step at the half step; variable step dt = 0.2 min(sqrt(h / |f_a|), h / (c0 + max |mu_ab|))
                (Monaghan & Kos 1999)
  removed       a particle that leaves the domain or whose density leaves 700 - 1300 kg/m^3 (as the DualSPHysics case)

    python -m solverstudio.modules.sph.own_sph job.json       (job: SphStudy fields + outdir; writes frames.npz)
It runs in a child process: numba's compiled loops would otherwise hold the program's interpreter lock.
"""
from __future__ import annotations

import json
import math
import os
import sys
import time

import numba as nb
import numpy as np

RHO0 = 1000.0          # kg/m^3
GAMMA = 7.0
GRAV = 9.81            # m/s^2
COEF_SOUND = 20.0      # c0 = COEF_SOUND sqrt(g H)
COEF_H = 1.0           # h = COEF_H sqrt(2) dp in 2-D
ALPHA = 0.02           # artificial viscosity between fluid particles
ALPHA_WALL = 0.02      # ... between a fluid and a wall particle
DELTA = 0.1            # density diffusion
CFL = 0.2
WALLS = "mirror"       # "mirror": free-slip mirror images of the fluid; "dbc": dynamic wall particles (3 layers)
WALL_LAYERS = 3
RHO_MIN, RHO_MAX = 700.0, 1300.0


@nb.njit(cache=True)
def build_cells(x, z, alive, xmin, zmin, cs, ncx, ncz, cell_of, order, cstart):
    """Cell list (cells 2h wide): order[cstart[c]:cstart[c + 1]] are the particles of cell c."""
    n = x.shape[0]
    ncell = ncx * ncz
    counts = np.zeros(ncell + 1, np.int64)
    for i in range(n):
        c = -1
        if alive[i]:
            ix = int(math.floor((x[i] - xmin) / cs))
            iz = int(math.floor((z[i] - zmin) / cs))
            if 0 <= ix < ncx and 0 <= iz < ncz:
                c = iz * ncx + ix
        cell_of[i] = c
        if c >= 0:
            counts[c + 1] += 1
    for c in range(ncell):
        counts[c + 1] += counts[c]
    for c in range(ncell + 1):
        cstart[c] = counts[c]
    fill = counts[:ncell].copy()
    for i in range(n):
        c = cell_of[i]
        if c >= 0:
            order[fill[c]] = i
            fill[c] += 1


@nb.njit(cache=True)
def make_ghosts(x, z, vx, vz, rho, prs, alive, nf, L, H, reach, B, gx, gz, gvx, gvz, grho, gprs):
    """Mirror images of the fluid particles within `reach` of the floor (z = 0) and of the side walls (x = 0, x = L,
    up to the tank's height H): free-slip walls (the normal velocity reversed, the tangential kept). An image under the
    floor carries the hydrostatic pressure continued through it (+ 2 rho0 g z of its particle). Returns the count."""
    ng = 0
    for i in range(nf):
        if not alive[i]:
            continue
        nearf = z[i] < reach and 0.0 <= x[i] <= L
        nearl = x[i] < reach and z[i] < H
        nearr = x[i] > L - reach and z[i] < H
        for kind in range(5):          # floor, left, right, floor-left corner, floor-right corner
            if kind == 0 and not nearf:
                continue
            if kind == 1 and not nearl:
                continue
            if kind == 2 and not nearr:
                continue
            if kind == 3 and not (nearf and nearl):
                continue
            if kind == 4 and not (nearf and nearr):
                continue
            if ng >= gx.shape[0]:                # a tank narrower than 4 h: no room for more images
                return ng
            px, pz, ux, uz = x[i], z[i], vx[i], vz[i]
            if kind == 1 or kind == 3:
                px, ux = -px, -ux
            if kind == 2 or kind == 4:
                px, ux = 2.0 * L - px, -ux
            p = prs[i]
            if kind == 0 or kind >= 3:
                pz, uz = -pz, -uz
                p = p + 2.0 * RHO0 * GRAV * z[i]
            gx[ng] = px
            gz[ng] = pz
            gvx[ng] = ux
            gvz[ng] = uz
            gprs[ng] = p
            grho[ng] = RHO0 * (1.0 + p / B) ** (1.0 / GAMMA) if p > -B else rho[i]
            ng += 1
    return ng


@nb.njit(cache=True)
def reflect(x, z, vx, vz, alive, nf, L, H):
    """A fluid particle that has crossed a mirror wall in one step is put back across it (free slip)."""
    for i in range(nf):
        if not alive[i]:
            continue
        if z[i] < 0.0 and 0.0 <= x[i] <= L:
            z[i] = -z[i]
            if vz[i] < 0.0:
                vz[i] = -vz[i]
        if z[i] < H:
            if x[i] < 0.0 and x[i] > -0.5:
                x[i] = -x[i]
                if vx[i] < 0.0:
                    vx[i] = -vx[i]
            elif x[i] > L and x[i] < L + 0.5:
                x[i] = 2.0 * L - x[i]
                if vx[i] > 0.0:
                    vx[i] = -vx[i]


@nb.njit(parallel=True, cache=True)
def interact(x, z, vx, vz, rho, prs, kind, mass, h, ad, c0, B, delta, alpha, alpha_w, cell_of, order, cstart, ncx,
             ncz, ax, az, drho, mumax):
    """Accelerations (fluid), density rates (fluid and wall particles) and the largest |mu_ab| of every particle.
    kind: 1 fluid, 0 wall particle (dynamic boundary), 2 mirror image (a neighbour only, nothing computed for it)."""
    n = x.shape[0]
    sup2 = 4.0 * h * h
    eta2 = 0.01 * h * h
    inv_g = 1.0 / GAMMA
    for a in nb.prange(n):
        ax[a] = 0.0
        az[a] = 0.0
        drho[a] = 0.0
        mumax[a] = 0.0
        ca = cell_of[a]
        if ca < 0 or kind[a] == 2:
            continue
        fa = kind[a] == 1
        cx = ca % ncx
        cz = ca // ncx
        pa = prs[a] / (rho[a] * rho[a])
        sax = 0.0
        saz = 0.0
        sdr = 0.0
        smu = 0.0
        for jz in range(max(cz - 1, 0), min(cz + 2, ncz)):
            for jx in range(max(cx - 1, 0), min(cx + 2, ncx)):
                c = jz * ncx + jx
                for k in range(cstart[c], cstart[c + 1]):
                    b = order[k]
                    if b == a or (not fa and kind[b] != 1):
                        continue
                    dx = x[a] - x[b]
                    dz = z[a] - z[b]
                    r2 = dx * dx + dz * dz
                    if r2 >= sup2 or r2 < 1e-24:
                        continue
                    r = math.sqrt(r2)
                    q = r / h
                    t = 1.0 - 0.5 * q
                    fr = -5.0 * ad * q * t * t * t / (h * r)          # (dW/dr) / r: grad_a W_ab = r_ab * fr
                    gx = dx * fr
                    gz = dz * fr
                    dvx = vx[a] - vx[b]
                    dvz = vz[a] - vz[b]
                    sdr += mass * (dvx * gx + dvz * gz)
                    if fa and kind[b] == 1 and delta > 0.0:
                        # rho_b^H - rho_a^H of a hydrostatic column (b deeper when z_b < z_a)
                        rh = RHO0 * ((1.0 + RHO0 * GRAV * (z[a] - z[b]) / B) ** inv_g - 1.0)
                        sdr += 2.0 * delta * h * c0 * ((rho[a] - rho[b]) + rh) * (dx * gx + dz * gz) / r2 \
                            * mass / rho[b]
                    if fa:
                        pij = pa + prs[b] / (rho[b] * rho[b])
                        vr = dvx * dx + dvz * dz
                        if vr < 0.0:
                            mu = h * vr / (r2 + eta2)
                            al = alpha_w if kind[b] == 0 else alpha
                            pij += -al * c0 * mu / (0.5 * (rho[a] + rho[b]))
                            if -mu > smu:
                                smu = -mu
                        sax += -mass * pij * gx
                        saz += -mass * pij * gz
        if fa:
            ax[a] = sax
            az[a] = saz - GRAV
        drho[a] = sdr
        mumax[a] = smu


@nb.njit(cache=True)
def pressure(rho, kind, prs, B):
    """Tait equation of state; a wall particle's density never drops below rho0."""
    for i in range(rho.shape[0]):
        if kind[i] == 0 and rho[i] < RHO0:
            rho[i] = RHO0
        prs[i] = B * ((rho[i] / RHO0) ** GAMMA - 1.0)


def setup(st):
    """Particles of the study: fluid on a dp grid filling the column, three wall layers outside the tank (floor and
    both side walls up to the tank's height; the top is open)."""
    dp = float(st["dx"])
    L, H = float(st["tank_l"]), float(st["tank_h"])
    x0, w, hc = float(st["block_x0"]), float(st["block_w"]), float(st["block_h"])
    nw, nh = int(round(w / dp)), int(round(hc / dp))
    fx, fz = np.meshgrid(x0 + (np.arange(nw) + 0.5) * dp, (np.arange(nh) + 0.5) * dp, indexing="ij")
    k = np.arange(WALL_LAYERS) + 0.5
    nxw = int(round(L / dp))
    bot_x = np.r_[-k[::-1] * dp, (np.arange(nxw) + 0.5) * dp, L + k * dp]
    bx, bz = np.meshgrid(bot_x, -k * dp, indexing="ij")
    walls_x, walls_z = [bx.ravel()], [bz.ravel()]
    zs = (np.arange(int(round(H / dp))) + 0.5) * dp
    for xw in (-k * dp, L + k * dp):
        X, Z = np.meshgrid(xw, zs, indexing="ij")
        walls_x.append(X.ravel())
        walls_z.append(Z.ravel())
    return fx.ravel(), fz.ravel(), np.concatenate(walls_x), np.concatenate(walls_z)


def run(st, log=print):
    """Simulate the study (dict of SphStudy fields); returns (times, [x per frame], [z per frame]) of the fluid."""
    t_start = time.time()
    opt = dict(st.get("_own") or {})          # experiments only (tests/_out): {"WALLS": "dbc", "ALPHA": ..}
    walls = opt.get("WALLS", WALLS)
    alpha, alpha_w = float(opt.get("ALPHA", ALPHA)), float(opt.get("ALPHA_WALL", ALPHA_WALL))
    dp = float(st["dx"])
    L, H = float(st["tank_l"]), float(st["tank_h"])
    hc = float(st["block_h"])
    tf, dto = float(st["tf"]), float(st["out_dt"])
    h = COEF_H * math.sqrt(2.0) * dp
    ad = 7.0 / (4.0 * math.pi * h * h)
    c0 = COEF_SOUND * math.sqrt(GRAV * hc)
    B = c0 * c0 * RHO0 / GAMMA
    mass = RHO0 * dp * dp
    fx, fz, wx, wz = setup(st)
    if walls == "mirror":
        wx, wz = wx[:0], wz[:0]
    nf, nw = len(fx), len(wx)
    n = nf + nw                                       # the real particles: fluid, then wall particles (dbc)
    x = np.r_[fx, wx].astype(np.float64)
    z = np.r_[fz, wz].astype(np.float64)
    kind_real = np.r_[np.ones(nf, np.int8), np.zeros(nw, np.int8)]
    alive = np.ones(nf, np.bool_)                     # fluid particles still in the run
    vx = np.zeros(n)
    vz = np.zeros(n)
    # hydrostatic start: the fluid, and the wall particles under / beside the column
    x0, w = float(st["block_x0"]), float(st["block_w"])
    near = (kind_real == 1) | ((x > x0 - (WALL_LAYERS + 1) * dp) & (x < x0 + w + (WALL_LAYERS + 1) * dp))
    depth = np.where(near, np.clip(hc - z, 0.0, None), 0.0)
    rho = RHO0 * (1.0 + RHO0 * GRAV * depth / B) ** (1.0 / GAMMA)
    # cell grid: the walls (or the mirror images), and up to 1.5 x the tank's height (the DualSPHysics case's domain)
    pad = ((WALL_LAYERS + 1) * dp if walls == "dbc" else dp) + 2 * h
    xmin, xmax = -pad, L + pad
    zmin, zmax = -pad, 1.5 * H + pad
    cs = 2.0 * h
    ncx = int(math.ceil((xmax - xmin) / cs))
    ncz = int(math.ceil((zmax - zmin) / cs))
    nmax = n + (3 * nf if walls == "mirror" else 0)
    X, Z, VX, VZ, R, P = (np.zeros(nmax) for _ in range(6))
    K = np.zeros(nmax, np.int8)
    A = np.ones(nmax, np.bool_)
    cell_of = np.empty(nmax, np.int64)
    order = np.empty(nmax, np.int64)
    cstart = np.empty(ncx * ncz + 1, np.int64)
    ax, az, dr, mum = (np.zeros(nmax) for _ in range(4))
    ng_max = [0]

    def evaluate(xr, zr, vxr, vzr, rr):
        X[:n], Z[:n], VX[:n], VZ[:n], R[:n], K[:n] = xr, zr, vxr, vzr, rr, kind_real
        A[:nf] = alive
        pressure(R[:n], K[:n], P[:n], B)
        m = n
        if walls == "mirror":
            ng = make_ghosts(xr, zr, vxr, vzr, rr, P[:nf], alive, nf, L, H, 2.0 * h, B, X[n:], Z[n:], VX[n:], VZ[n:],
                             R[n:], P[n:])
            K[n:n + ng] = 2
            A[n:n + ng] = True
            m = n + ng
            ng_max[0] = max(ng_max[0], ng)
        build_cells(X[:m], Z[:m], A[:m], xmin, zmin, cs, ncx, ncz, cell_of[:m], order[:m], cstart)
        interact(X[:m], Z[:m], VX[:m], VZ[:m], R[:m], P[:m], K[:m], mass, h, ad, c0, B, DELTA, alpha, alpha_w,
                 cell_of[:m], order[:m], cstart, ncx, ncz, ax[:m], az[:m], dr[:m], mum[:m])

    ts, xs, zs = [0.0], [x[:nf].copy()], [z[:nf].copy()]
    t, nxt, steps = 0.0, dto, 0
    evaluate(x, z, vx, vz, rho)
    mov = (kind_real == 1).astype(np.float64)
    while t < tf - 1e-12:
        fa = ax[:nf][alive]
        fb = az[:nf][alive]
        fmax = float(np.sqrt(fa ** 2 + fb ** 2).max()) if len(fa) else 0.0
        dt = CFL * min(math.sqrt(h / fmax) if fmax > 0 else 1e9, h / (c0 + float(mum[:nf].max())))
        dt = min(dt, nxt - t, tf - t)
        # drift: positions to the half step; velocity and density there from the last rates (walls stay)
        xh = x + 0.5 * dt * vx * mov
        zh = z + 0.5 * dt * vz * mov
        rhoh = rho + 0.5 * dt * dr[:n]
        evaluate(xh, zh, vx + 0.5 * dt * ax[:n], vz + 0.5 * dt * az[:n], rhoh)
        # kick with the half-step forces, drift to the end of the step; density by DualSPHysics' symplectic form
        vxn = (vx + dt * ax[:n]) * mov
        vzn = (vz + dt * az[:n]) * mov
        x = xh + 0.5 * dt * vxn
        z = zh + 0.5 * dt * vzn
        vx, vz = vxn, vzn
        eps = -(dr[:n] / rhoh) * dt
        rho = rho * (2.0 - eps) / (2.0 + eps)
        if walls == "dbc":
            rho[nf:] = np.maximum(rho[nf:], RHO0)
        else:
            reflect(x, z, vx, vz, alive, nf, L, H)
        t += dt
        steps += 1
        xf, zf, rf = x[:nf], z[:nf], rho[:nf]
        out = alive & ((xf < xmin) | (xf > xmax) | (zf < zmin) | (zf > zmax) | (rf < RHO_MIN) | (rf > RHO_MAX))
        if out.any():
            alive &= ~out
            mov[:nf][out] = 0.0
            vx[:nf][out] = 0.0
            vz[:nf][out] = 0.0
        if t >= nxt - 1e-9 * dto or t >= tf - 1e-12:
            ts.append(t)
            xs.append(x[:nf][alive].copy())
            zs.append(z[:nf][alive].copy())
            nxt += dto
            if len(ts) % 10 == 0:
                log(f"SolverStudio SPH: t = {t:.3f} s, {steps} steps, {int(alive.sum())} fluid particles")
    wtxt = f"{nw} wall particles" if walls == "dbc" else f"mirror walls (up to {ng_max[0]} images)"
    log(f"SolverStudio SPH: {steps} steps, {nf} fluid particles, {wtxt}, h {h:.5g} m, c0 {c0:.4g} m/s, "
        f"{time.time() - t_start:.1f} s")
    return np.array(ts), xs, zs


def main(job_path):
    job = json.load(open(job_path, encoding="utf-8"))
    out = job["outdir"]
    os.makedirs(out, exist_ok=True)
    ts, xs, zs = run(job, log=lambda s: print(s, flush=True))
    o = np.empty(len(xs), object)
    o2 = np.empty(len(zs), object)
    o[:], o2[:] = xs, zs
    # under a temporary name, then renamed: a run killed while writing left a frames.npz cut short that the next run
    # took for a finished one (review 2026-12-24)
    tmp = os.path.join(out, "frames.part.npz")
    np.savez(tmp, t=ts, x=o, y=o2, n_fluid=len(xs[0]))
    os.replace(tmp, os.path.join(out, "frames.npz"))


if __name__ == "__main__":
    main(sys.argv[1])
