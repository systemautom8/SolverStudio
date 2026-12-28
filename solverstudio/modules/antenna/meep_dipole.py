"""Meep FDTD (cylindrical coordinates, m = 0): centre-fed straight dipole - runs INSIDE WSL with python3.
    python3 meep_dipole.py job.json out.json
The wire is a perfect-conductor cylinder on the axis with a one-cell feed gap at the centre. A broadband
Ez pulse in the gap drives it; V(t) = -integral Ez dz across the gap, I(t) = 2 pi r H_phi just outside the wire
at the gap. Z(f) = V(f) / I(f). Lengths in metres (Meep unit a = 1 m, c = 1).
"""
import json
import sys

import numpy as np
import meep as mp

job = json.load(open(sys.argv[1]))
L, a = job["length"], job["radius"]
f0, f1 = job["f_start"], job["f_end"]            # Hz
C = 299792458.0
res = job.get("resolution") or max(4.0 / a, 200.0)          # >= 4 cells across the wire radius
dx = 1.0 / res
gap = 2 * dx
lam_max = C / f0
pml = 0.5 * lam_max if lam_max < 1.5 else 0.75
pad = 0.5 * (C / (0.5 * (f0 + f1)))
sr = a + pad + pml
sz = L + 2 * pad + 2 * pml
cell = mp.Vector3(sr, 0, sz)
geom = [mp.Block(center=mp.Vector3(a / 2, 0, (L + gap) / 4 + gap / 4), size=mp.Vector3(a, mp.inf, (L - gap) / 2),
                 material=mp.perfect_electric_conductor),
        mp.Block(center=mp.Vector3(a / 2, 0, -(L + gap) / 4 - gap / 4), size=mp.Vector3(a, mp.inf, (L - gap) / 2),
                 material=mp.perfect_electric_conductor)]
fc = 0.5 * (f0 + f1) / C                          # Meep frequency units (c = 1, lengths in m)
df = (f1 - f0) / C * 2.0
src = [mp.Source(mp.GaussianSource(fc, fwidth=df), component=mp.Ez, center=mp.Vector3(a / 2, 0, 0),
                 size=mp.Vector3(a, 0, gap))]
sim = mp.Simulation(cell_size=cell, geometry=geom, sources=src, resolution=res, dimensions=mp.CYLINDRICAL, m=0,
                    boundary_layers=[mp.PML(pml, direction=mp.R, side=mp.High), mp.PML(pml, direction=mp.Z)])
ts, V, I = [], [], []
r_probe = a + 1.5 * dx


def rec(s):
    ez = s.get_array(center=mp.Vector3(a / 2, 0, 0), size=mp.Vector3(0, 0, gap), component=mp.Ez)
    V.append(-float(np.sum(np.real(ez))) * dx if np.ndim(ez) else -float(np.real(ez)) * gap)
    hp = s.get_field_point(mp.Hp, mp.Vector3(r_probe, 0, 0))
    I.append(2 * np.pi * r_probe * float(np.real(hp)))
    ts.append(s.meep_time())


dt_s = 0.5 * dx
sim.run(mp.at_every(dt_s, rec), until_after_sources=mp.stop_when_fields_decayed(2.0, mp.Ez, mp.Vector3(a + 2 * dx, 0, L / 4), 1e-5))
ts, V, I = np.array(ts), np.array(V), np.array(I)
freqs = np.linspace(f0, f1, int(job.get("n_freq", 101)))
Z0 = 376.730313668                                # H in Meep units: E / H = 1 in vacuum -> ohms via Z0
Z = []
for f in freqs:
    w = 2 * np.pi * f / C
    ph = np.exp(1j * w * ts)                      # Meep convention exp(-i w t): transform with +i w t
    # H is half a step EARLIER: at meep_time() Meep's H is at t - dt/2 (measured on Meep 1.29 with a 1-D vacuum plane
    # wave, E and H at one point: the phase of H/E is 0.01-0.12 deg with t - dt/2, and w dt = 5-13 deg with the
    # t + dt/2 this read until review 2026-12-24)
    Vf, If = np.sum(V * ph), np.sum(I * np.exp(1j * w * (ts - 0.5 * sim.fields.dt)))
    Z.append(Z0 * Vf / If)
# Meep's time convention is exp(-i w t); antenna engineering uses exp(+j w t): Z_eng = conj(Z_meep)
Z = np.conj(np.array(Z))
json.dump({"f": freqs.tolist(), "R": Z.real.tolist(), "X": Z.imag.tolist(), "resolution": res,
           "steps": int(len(ts))}, open(sys.argv[2], "w"))
print("done", len(ts), "samples, resolution", res)
