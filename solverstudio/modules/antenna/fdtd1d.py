"""Own 1-D FDTD (Yee) for a plane wave at normal incidence through a uniform wall - written for this app as the
Windows-native second solver of the "Radio through a wall" study (Meep, its first second solver, has no Windows
build). Runs in this process; NumPy only.

The wave: E_x(z, t), H_y(z, t); the wall: relative permittivity eps_r and conductivity sigma (S/m), thickness d (m),
air on both sides. Yee's scheme with the conductivity term averaged in time (J. B. Schneider, "Understanding the
Finite-Difference Time-Domain Method", Ch. 3, Eq. 3.52: E^{q+1} = (1 - sigma dt/(2 eps)) / (1 + sigma dt/(2 eps)) E^q
+ (dt/(eps dz)) / (1 + sigma dt/(2 eps)) (H^{q+1/2}[m+1/2] - H^{q+1/2}[m-1/2])). Time step dt = dz / c (Courant number
1 in air) and the "simple ABC" of the same chapter at both ends (the new end value is the old value of its neighbour,
exact for a Courant number of one in free space); inside the wall the grid has at least 60 cells per wavelength at the
top frequency. An E node that lies on a face of the wall takes the mean of the two permittivities and half the
conductivity (this app's choice; checked against the exact slab, tests/bench_rf_wall.py). Sources:
docs/research_no_wsl.md.

A broadband pulse (a Gaussian-modulated sine) is launched from the left; the run with the wall and the run without it
are both recorded at a plane in front of the wall and one behind it. Their Fourier transforms (summed every step)
give, at each frequency, T = |E_wall(behind)|^2 / |E_empty(behind)|^2 and R = |E_wall(front) - E_empty(front)|^2 /
|E_empty(front)|^2 - the same two-run method as Meep's flux normalisation. The steady wave at the study frequency is
the same running transform taken at every grid point (the field the solver computed, shown in the actual view).
"""
from __future__ import annotations

import math

import numpy as np

C0 = 299792458.0
EPS0 = 8.8541878128e-12
MU0 = 1.25663706212e-6


def wall(f_start, f_end, thickness, eps_r, sigma, n_freq=61, f0=None, cells_per_wavelength=60.0):
    """Transmitted and reflected power fractions of the wall over [f_start, f_end] (Hz), and its steady field at f0.
    Returns a dict like the Meep script's: freq, T, R, z (m, wall centred on 0), phase_deg, Ex (24 snapshots, each
    normalised by the arriving wave's amplitude)."""
    f0 = f0 or 0.5 * (f_start + f_end)
    lam_air = C0 / f_end
    lam_in = lam_air / math.sqrt(max(eps_r, 1.0))
    dz = min(lam_in / cells_per_wavelength, max(thickness, 1e-6) / 24.0, lam_air / 120.0)
    gap = 0.5 * C0 / f_start                               # source / monitors to the wall (as Meep's set-up)
    n_wall = max(int(round(thickness / dz)), 1)
    dz = thickness / n_wall if thickness > 0 else dz
    n_gap = int(math.ceil(gap / dz))
    n_side = 2 * n_gap + 4
    nz = 2 * n_side + n_wall + 1                          # E nodes 0..nz-1
    dt = dz / C0
    z = (np.arange(nz) - n_side - n_wall / 2.0) * dz        # wall from -d/2 to +d/2
    k_src = 2
    k_ref = n_side - n_gap
    k_tra = n_side + n_wall + n_gap
    # pulse: Gaussian-modulated sine covering the band
    fc, bw = 0.5 * (f_start + f_end), (f_end - f_start) * 1.5 + 0.2 * f_end
    tau = 2.0 / (math.pi * bw)
    t0 = 4.5 * tau
    freqs = np.linspace(f_start, f_end, int(n_freq))
    # steps: the pulse, a transit through the domain, and the decay of the echoes inside the wall
    transit = nz * dt
    loss_t = 2 * EPS0 * eps_r / max(sigma, 1e-12)                # field decay time inside the wall
    bounce = 2 * thickness * math.sqrt(eps_r) / C0
    t_end = 2 * t0 + 2.5 * transit + min(40 * bounce + 10 * loss_t, 400 * bounce + 2 * transit)
    n_steps = int(math.ceil(t_end / dt))

    def run(with_wall, keep_field):
        eps = np.full(nz, EPS0)
        sig = np.zeros(nz)
        if with_wall:
            i0, i1 = n_side, n_side + n_wall                  # E nodes inside the wall (interfaces get the mean)
            eps[i0 + 1:i1] = EPS0 * eps_r
            sig[i0 + 1:i1] = sigma
            for i in (i0, i1):
                eps[i] = 0.5 * EPS0 * (1.0 + eps_r)
                sig[i] = 0.5 * sigma
        ca = (1 - sig * dt / (2 * eps)) / (1 + sig * dt / (2 * eps))
        cb = (dt / (eps * dz)) / (1 + sig * dt / (2 * eps))
        ch = dt / (MU0 * dz)
        E = np.zeros(nz)
        H = np.zeros(nz - 1)
        w = 2 * math.pi * freqs
        dft_ref = np.zeros(len(freqs), complex)
        dft_tra = np.zeros(len(freqs), complex)
        dft_all = np.zeros(nz, complex) if keep_field else None
        rot = np.exp(-1j * w * dt)
        ph = np.ones(len(freqs), complex)
        rot0, ph0 = np.exp(-1j * 2 * math.pi * f0 * dt), 1.0 + 0j
        for n in range(n_steps):
            H += ch * (E[1:] - E[:-1])
            e1, em2 = E[1], E[-2]
            E[1:-1] = ca[1:-1] * E[1:-1] + cb[1:-1] * (H[1:] - H[:-1])
            E[0], E[-1] = e1, em2                              # Mur, Courant number 1: exact in 1-D air
            t = (n + 1) * dt
            E[k_src] += math.exp(-((t - t0) / tau) ** 2) * math.sin(2 * math.pi * fc * (t - t0))
            ph = ph * rot
            dft_ref += E[k_ref] * ph
            dft_tra += E[k_tra] * ph
            if keep_field:
                ph0 = ph0 * rot0
                dft_all += E * ph0
        return dft_ref, dft_tra, dft_all

    r0, t0_, a0 = run(False, True)
    r1, t1, a1 = run(True, True)
    T = np.abs(t1) ** 2 / np.abs(t0_) ** 2
    R = np.abs(r1 - r0) ** 2 / np.abs(r0) ** 2
    inc = float(np.abs(a0[k_tra])) or 1.0                       # the arriving wave's amplitude at f0
    sel = slice(k_src + 2, nz - 2)
    phases = [15.0 * i for i in range(24)]
    Ex = np.array([np.real(a1[sel] * np.exp(1j * math.radians(p))) / inc for p in phases])
    return {"freq": freqs.tolist(), "T": T.tolist(), "R": R.tolist(), "z": z[sel].tolist(), "phase_deg": phases,
            "Ex": Ex.astype(np.float32).tolist(), "cells": int(nz), "dz": dz, "steps": n_steps}


if __name__ == "__main__":
    # child-process entry (systems/domains.py _child_json): keyword arguments of wall() as JSON on stdin, the result
    # as one JSON line on stdout (the time loop would otherwise hold the GUI's interpreter lock)
    import json
    import sys
    print(json.dumps(wall(**json.loads(sys.stdin.read()))), flush=True)
