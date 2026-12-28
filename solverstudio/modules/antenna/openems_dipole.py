"""openEMS (FDTD, Cartesian, EC-FDTD): centre-fed straight dipole - runs INSIDE WSL with the 'oems' conda env.
    ~/miniconda3/envs/oems/bin/python openems_dipole.py job.json out.json
Two perfect-conductor cylinders on the z axis with a feed gap at the centre; a 50-ohm lumped port fills the gap
(over the wire's cross-section) and is driven by a Gaussian pulse covering the sweep. Z(f) = V(f) / I(f) at the
port. Open space: 8-cell PML a quarter wavelength (longest) from the wire. Lengths in mm inside openEMS.
A third, independent method beside NEC-2 (method of moments, thin wire) and Meep (FDTD in cylindrical coordinates).
"""
import json
import os
import sys
import tempfile

import numpy as np
from CSXCAD import ContinuousStructure
from openEMS import openEMS
from openEMS.physical_constants import C0

job = json.load(open(sys.argv[1]))
OUT_PATH = os.path.abspath(sys.argv[2])          # openEMS changes the working directory while it runs
L = job["length"] * 1e3                 # mm
a = job["radius"] * 1e3
f_lo, f_hi = job["f_start"], job["f_end"]
n_f = int(job.get("n_freq", 101))
gap = float(job.get("gap_mm") or max(min(0.2 * a, L / 250.0), 0.5))      # feed gap length (mm)
fine = float(job.get("fine_mm") or max(min(a / 8.0, gap / 2.0), 0.25))

FDTD = openEMS(NrTS=400000, EndCriteria=1e-5)
FDTD.SetGaussExcite(0.5 * (f_lo + f_hi), 0.5 * (f_hi - f_lo))
FDTD.SetBoundaryCond(["PML_8"] * 6)
CSX = ContinuousStructure()
FDTD.SetCSX(CSX)
mesh = CSX.GetGrid()
mesh.SetDeltaUnit(1e-3)

lam_min = C0 / f_hi * 1e3               # mm
lam_max = C0 / f_lo * 1e3
pad = lam_max / 4.0
pec = CSX.AddMetal("wire")
pec.AddCylinder(start=[0, 0, gap / 2], stop=[0, 0, L / 2], radius=a, priority=10)
pec.AddCylinder(start=[0, 0, -gap / 2], stop=[0, 0, -L / 2], radius=a, priority=10)
h = a / np.sqrt(2.0) if job.get("port") == "inner" else a     # port square: inside the wire, or around it
port = FDTD.AddLumpedPort(1, 50.0, [-h, -h, -gap / 2], [h, h, gap / 2], "z", 1.0, priority=5)

# mesh: fine lines through the wire and the gap, graded out to lambda_min / 20 in the open space
xy = np.concatenate([np.linspace(-a, a, max(int(round(2 * a / fine)), 4) + 1), [-h, h, -a - pad, a + pad]])
mesh.AddLine("x", xy)
mesh.AddLine("y", xy)
zz = np.concatenate([np.linspace(-gap / 2, gap / 2, max(int(round(gap / fine)), 2) + 1),
                     [-L / 2, L / 2, -L / 2 - pad, L / 2 + pad]])
mesh.AddLine("z", zz)
mesh.SmoothMeshLines("all", lam_min / float(job.get("cells_per_lambda", 20)), 1.3)

import shutil  # noqa: E402
work = tempfile.mkdtemp(prefix="oems_dipole_", dir=os.path.expanduser("~"))
nth = int(job.get("threads", 0)) or min(6, os.cpu_count() or 4)      # small grids: more threads only add overhead
here = os.getcwd()
try:
    FDTD.Run(work, verbose=0, cleanup=True, numThreads=nth)
    freqs = np.linspace(f_lo, f_hi, n_f)
    port.CalcPort(work, freqs)
    nx, ny, nz = (len(mesh.GetLines(d)) for d in "xyz")     # (here: the reset below frees the CSX and its mesh)
finally:
    # the probe files go whether the run worked or not. Windows deletes neither an open file nor a process's working
    # directory: the engine is reset first (it holds the probe files open until then), and FDTD.Run made the folder
    # the working directory - every run left its folder with the two probe files in the home folder (18 found, and
    # 112 of openems_wall.py; review 2026-12-24 - until then a failed run skipped the delete as well)
    FDTD.Reset()
    os.chdir(here)
    shutil.rmtree(work, ignore_errors=True)
Z = port.uf_tot / port.if_tot
json.dump({"f": freqs.tolist(), "R": np.real(Z).tolist(), "X": np.imag(Z).tolist(), "cells": int(nx * ny * nz),
           "gap_mm": gap, "fine_mm": fine}, open(OUT_PATH, "w"))
print("done", nx * ny * nz, "cells")
