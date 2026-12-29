"""Meep FDTD (cylindrical coordinates, m = 0): a monopole on an infinite perfectly conducting ground plane - runs
INSIDE WSL with python3.
    python3 meep_monopole.py job.json out.json

The same model as meep_dipole.py cut in half at its feed: the ground plane is a perfect-conductor block under z = z_g
that runs into the radial absorbing layer (an infinite plane), the wire is a perfect-conductor cylinder on the axis
from 1.5 cells above the plane to the height h, and the feed is the one-cell gap at its base. By image theory the
monopole is exactly half of the dipole that has twice its height and twice its gap: Z_monopole = Z_dipole / 2
(Nikolova, Lecture 9, Eq. 9.66 - docs/research_closeout_em_radiation.md, 1a). Lengths in metres (Meep unit
a = 1 m, c = 1).
job: height (m), radius (m), f_start, f_end (Hz), n_freq, resolution (optional)
"""
import json
import sys

import numpy as np
import meep as mp

job = json.load(open(sys.argv[1]))
h, a = job["height"], job["radius"]
f0, f1 = job["f_start"], job["f_end"]
C = 299792458.0
res = job.get("resolution") or max(4.0 / a, 200.0)          # the dipole's rule: >= 4 cells across the wire radius
dx = 1.0 / res
lam_max = C / f0
pml = 0.5 * lam_max if lam_max < 1.5 else 0.75
pad = 0.5 * (C / (0.5 * (f0 + f1)))
below = 4 * dx                                               # perfect conductor under the plane (inside the cell)
sr = a + pad + pml
sz = below + h + pad + pml
z_g = -sz / 2 + below                                        # the ground plane's surface
geom = [mp.Block(center=mp.Vector3(sr / 2, 0, -sz / 2 + below / 2), size=mp.Vector3(mp.inf, mp.inf, below),
                 material=mp.perfect_electric_conductor),
        # the dipole's upper arm, from 0.75 x its 2-cell gap = 1.5 cells, to h + 0.5 cell above the feed centre
        mp.Block(center=mp.Vector3(a / 2, 0, z_g + (1.5 * dx + h + 0.5 * dx) / 2), size=mp.Vector3(a, mp.inf, h - dx),
                 material=mp.perfect_electric_conductor)]
fc = 0.5 * (f0 + f1) / C
df = (f1 - f0) / C * 2.0
src = [mp.Source(mp.GaussianSource(fc, fwidth=df), component=mp.Ez, center=mp.Vector3(a / 2, 0, z_g + dx / 2),
                 size=mp.Vector3(a, 0, dx))]
sim = mp.Simulation(cell_size=mp.Vector3(sr, 0, sz), geometry=geom, sources=src, resolution=res,
                    dimensions=mp.CYLINDRICAL, m=0,
                    boundary_layers=[mp.PML(pml, direction=mp.R, side=mp.High),
                                     mp.PML(pml, direction=mp.Z, side=mp.High)])
ts, V, I = [], [], []
r_probe = a + 1.5 * dx


def rec(s):
    ez = s.get_array(center=mp.Vector3(a / 2, 0, z_g + dx / 2), size=mp.Vector3(0, 0, dx), component=mp.Ez)
    V.append(-float(np.sum(np.real(ez))) * dx if np.ndim(ez) else -float(np.real(ez)) * dx)
    hp = s.get_field_point(mp.Hp, mp.Vector3(r_probe, 0, z_g + dx / 2))
    I.append(2 * np.pi * r_probe * float(np.real(hp)))
    ts.append(s.meep_time())


sim.run(mp.at_every(0.5 * dx, rec),
        until_after_sources=mp.stop_when_fields_decayed(2.0, mp.Ez, mp.Vector3(a + 2 * dx, 0, z_g + h / 2), 1e-5))
ts, V, I = np.array(ts), np.array(V), np.array(I)
freqs = np.linspace(f0, f1, int(job.get("n_freq", 101)))
Z0 = 376.730313668
Z = []
for f in freqs:
    w = 2 * np.pi * f / C
    Vf = np.sum(V * np.exp(1j * w * ts))
    # H is half a step EARLIER (at meep_time() Meep's H is at t - dt/2; the + was wrong until review 2026-12-24: see
    # meep_dipole.py)
    If = np.sum(I * np.exp(1j * w * (ts - 0.5 * sim.fields.dt)))
    Z.append(Z0 * Vf / If)
Z = np.conj(np.array(Z))
json.dump({"f": freqs.tolist(), "R": Z.real.tolist(), "X": Z.imag.tolist(), "resolution": res,
           "steps": int(len(ts))}, open(sys.argv[2], "w"))
print("done", len(ts), "samples, resolution", res)
