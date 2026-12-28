"""openEMS (EC-FDTD, Cartesian): a plane wave at normal incidence through a wall - runs INSIDE WSL, 'oems' conda env.
    ~/miniconda3/envs/oems/bin/python openems_wall.py job.json out.json
A uniform TEM wave (Ey, Hx) travelling along z: PEC walls normal to y and PMC walls normal to x hold it uniform,
8-cell PMLs close z. A soft Ey sheet launches a Gaussian pulse; the wall is a material block (eps_r, kappa = sigma
S/m). Two runs, without and with the wall: transmitted power = |Ey_wall / Ey_empty|^2 behind the wall; reflected
power = |(Ey_wall - Ey_empty) / Ey_empty|^2 in front of it (the empty run's field is the incident wave).
A second, independent FDTD code beside Meep; both are checked against the exact slab (transfer-matrix) solution.
"""
import json
import os
import shutil
import sys
import tempfile

import numpy as np
from CSXCAD import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import C0

job = json.load(open(sys.argv[1]))
OUT_PATH = os.path.abspath(sys.argv[2])
f0, f1 = job["f_start"], job["f_end"]
d = job["thickness"] * 1e3                               # mm
eps_r, sig = job["eps_r"], job["sigma"]
lam_min = C0 / f1 * 1e3                                  # mm
dz = min(lam_min / np.sqrt(eps_r) / float(job.get("cells_per_lambda", 40)), d / 24.0)     # >= 24 cells across the wall
gap = 0.5 * C0 / f0 * 1e3                                # source / probes to the wall
z_src, z_ref, z_tra = -d / 2 - 2 * gap, -d / 2 - gap, d / 2 + gap
zmin, zmax = z_src - gap, z_tra + gap


def run(with_wall):
    FDTD = openEMS(NrTS=2000000, EndCriteria=1e-6)
    FDTD.SetGaussExcite(0.5 * (f0 + f1), 0.75 * (f1 - f0))
    FDTD.SetBoundaryCond(["PMC", "PMC", "PEC", "PEC", "PML_8", "PML_8"])
    CSX = ContinuousStructure()
    FDTD.SetCSX(CSX)
    mesh = CSX.GetGrid()
    mesh.SetDeltaUnit(1e-3)
    mesh.AddLine("x", [-dz, 0.0, dz])
    mesh.AddLine("y", [-dz, 0.0, dz])
    # lines through the wall faces, the source and the probes, each interval between them cut into equal cells of
    # at most dz: a uniform grid with those lines merged in can leave a sliver cell next to a face, whose tiny time
    # step ended the run (NrTS) before the pulse had passed (found 2026-12-10: 1.25 cm plasterboard read 2.27 dB
    # instead of 0.92)
    fixed = np.unique([zmin, z_src, z_ref, -d / 2, d / 2, z_tra, zmax])
    z = np.unique(np.concatenate([np.linspace(a, b, max(int(np.ceil((b - a) / dz)), 1) + 1)
                                  for a, b in zip(fixed[:-1], fixed[1:])]))
    mesh.AddLine("z", z)
    exc = CSX.AddExcitation("excite", exc_type=0, exc_val=[0, 1, 0])
    exc.AddBox([-dz, -dz, z_src], [dz, dz, z_src])
    if with_wall:
        m = CSX.AddMaterial("wall", epsilon=eps_r, kappa=sig)
        m.AddBox([-dz, -dz, -d / 2], [dz, dz, d / 2], priority=10)
    for nm, zp in (("e_ref", z_ref), ("e_tra", z_tra)):
        p = CSX.AddProbe(nm, p_type=2)
        p.AddBox([0, 0, zp], [0, 0, zp])
    work = tempfile.mkdtemp(prefix="oems_wall_", dir=os.path.expanduser("~"))
    here = os.getcwd()
    try:
        FDTD.Run(work, verbose=0, cleanup=True, numThreads=int(job.get("threads", 0)) or 2)
        out = {}
        for nm in ("e_ref", "e_tra"):
            a = np.loadtxt(os.path.join(work, nm), comments="%")
            out[nm] = (a[:, 0], a[:, 2])                 # time (s), Ey
    finally:
        # gone whether the run worked or not. Windows deletes neither an open file nor a process's working directory:
        # the engine is reset first (it holds the probe files open until then), and FDTD.Run made the folder the
        # working directory - 112 oems_wall_* folders were left in the home folder (review 2026-12-24; until then a
        # failed run skipped the delete as well)
        FDTD.Reset()
        os.chdir(here)
        shutil.rmtree(work, ignore_errors=True)
    return out, len(z)


def spectrum(t, v, freqs):
    dt = np.diff(t).mean()
    return np.array([np.sum(v * np.exp(-2j * np.pi * f * t)) * dt for f in freqs])


freqs = np.linspace(f0, f1, int(job.get("n_freq", 81)))
empty, nz = run(False)
wall, _nz = run(True)
E0r = spectrum(*empty["e_ref"], freqs)
E0t = spectrum(*empty["e_tra"], freqs)
E1r = spectrum(*wall["e_ref"], freqs)
E1t = spectrum(*wall["e_tra"], freqs)
T = np.abs(E1t / E0t) ** 2
R = np.abs((E1r - E0r) / E0r) ** 2
json.dump({"freq": freqs.tolist(), "T": T.tolist(), "R": R.tolist(), "cells_z": int(nz), "dz_mm": float(dz)},
          open(OUT_PATH, "w"))
print("done", nz, float(T.min()), float(T.max()))
