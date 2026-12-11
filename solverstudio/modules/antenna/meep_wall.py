"""Meep FDTD (1-D): a plane wave at normal incidence through a wall - runs INSIDE WSL with python3.
    python3 meep_wall.py job.json out.json
Wall: relative permittivity eps_r (real part) and conductivity sigma (S/m), thickness d (m); air on both sides.
Meep units: a = 1 m, c = 1, so the frequency is f / c (1/m) and Meep's D-conductivity is sigma_D = sigma Z0 / eps_r
(eps(w) = eps_r (1 + i sigma_D / w) = eps_r + i sigma / (w eps0)). A broadband Gaussian pulse; the transmitted and
reflected power fluxes are normalised by a run without the wall (Meep's two-run flux method).
Out: frequency (Hz), transmitted and reflected power fractions, and field snapshots Ex(z) for the actual view.
"""
import json
import sys

import numpy as np
import meep as mp

job = json.load(open(sys.argv[1]))
C, Z0 = 299792458.0, 376.730313668
f0, f1 = job["f_start"], job["f_end"]                  # Hz
d, eps_r, sig = job["thickness"], job["eps_r"], job["sigma"]
fc, df = 0.5 * (f0 + f1) / C, (f1 - f0) / C * 1.5       # Meep frequencies (1/m)
lam_min = C / f1
inside = lam_min / np.sqrt(eps_r)
res = job.get("resolution") or max(40.0 / inside, 24.0 / max(d, 1e-6), 60.0 / lam_min)     # >= 24 cells across the wall
pml = 1.0 * C / f0
gap = 0.5 * C / f0                                       # source / monitors to wall
L = 2 * pml + 2 * gap + d + 2 * gap
cell = mp.Vector3(0, 0, L)
z_src = -L / 2 + pml + 0.25 * gap
z_ref = -d / 2 - gap
z_tra = d / 2 + gap
nf = int(job.get("n_freq", 81))
src = [mp.Source(mp.GaussianSource(fc, fwidth=df), component=mp.Ex, center=mp.Vector3(0, 0, z_src))]
wall = [mp.Block(center=mp.Vector3(0, 0, 0), size=mp.Vector3(mp.inf, mp.inf, d),
                 material=mp.Medium(epsilon=eps_r, D_conductivity=sig * Z0 / eps_r))]


def run(geometry, flux_refl=None, snapshots=False):
    sim = mp.Simulation(cell_size=cell, geometry=geometry, sources=src, resolution=res, dimensions=1,
                        boundary_layers=[mp.PML(pml)])
    fr_ref = sim.add_flux(fc, df, nf, mp.FluxRegion(center=mp.Vector3(0, 0, z_ref)))
    fr_tra = sim.add_flux(fc, df, nf, mp.FluxRegion(center=mp.Vector3(0, 0, z_tra)))
    if flux_refl is not None:
        sim.load_minus_flux_data(fr_ref, flux_refl)
    snaps, times = [], []
    if snapshots:
        def grab(s):
            snaps.append(np.real(s.get_array(center=mp.Vector3(0, 0, 0), size=mp.Vector3(0, 0, L - 2 * pml),
                                             component=mp.Ex)).astype(np.float32).tolist())
            times.append(s.meep_time())
        steps = [mp.at_every(1.0 / fc / 24.0, grab)]
    else:
        steps = []
    sim.run(*steps, until_after_sources=mp.stop_when_fields_decayed(2.0 / fc, mp.Ex, mp.Vector3(0, 0, z_tra), 1e-6))
    return sim, fr_ref, fr_tra, snaps, times


sim0, r0, t0, _s, _t = run([])
inc = np.array(mp.get_fluxes(t0))
refl_data = sim0.get_flux_data(r0)
freqs = np.array(mp.get_flux_freqs(t0)) * C
sim1, r1, t1, _s, _t = run(wall, refl_data)
T = np.array(mp.get_fluxes(t1)) / inc
R = -np.array(mp.get_fluxes(r1)) / inc
keep = (freqs >= f0) & (freqs <= f1)


def cw(geometry):
    """A steady wave at the study frequency: run until it has settled, then 24 snapshots over one period."""
    fs = job.get("f0", 0.5 * (f0 + f1)) / C
    s = mp.Simulation(cell_size=cell, geometry=geometry, resolution=res, dimensions=1, boundary_layers=[mp.PML(pml)],
                      sources=[mp.Source(mp.ContinuousSource(fs, width=3.0 / fs), component=mp.Ex,
                                         center=mp.Vector3(0, 0, z_src))])
    s.run(until=(L / 1.0) * np.sqrt(eps_r) * 4 + 40.0 / fs)
    shots = []
    for _ in range(24):
        shots.append(np.real(s.get_array(center=mp.Vector3(0, 0, 0), size=mp.Vector3(0, 0, L - 2 * pml),
                                          component=mp.Ex)))
        s.run(until=1.0 / fs / 24.0)
    return np.array(shots)


cw0, cw1 = cw([]), cw(wall)
zs = np.linspace(-(L - 2 * pml) / 2, (L - 2 * pml) / 2, cw1.shape[1])
amp0 = float(np.max(np.abs(cw0[:, zs > d / 2 + 0.25 * gap]))) or 1.0       # the arriving wave's amplitude
json.dump({"freq": freqs[keep].tolist(), "T": T[keep].tolist(), "R": R[keep].tolist(),
           "z": zs.tolist(), "phase_deg": [15.0 * i for i in range(24)], "Ex": (cw1 / amp0).astype(np.float32).tolist(),
           "resolution": float(res), "version": mp.__version__}, open(sys.argv[2], "w"))
print("done", len(freqs[keep]), float(np.min(T[keep])), float(np.max(T[keep])))
