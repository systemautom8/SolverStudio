"""NEC-2 (PyNEC, method of moments): centre-fed straight dipole - runs INSIDE WSL in the 'em' conda env.
    python nec_dipole.py job.json out.json
"""
import json
import sys

import numpy as np
from PyNEC import nec_context

job = json.load(open(sys.argv[1]))
L, a = job["length"], job["radius"]
f0, f1, n = job["f_start"], job["f_end"], int(job.get("n_freq", 101))
nseg = int(job.get("segments") or max(11, int(L / (2.5 * a)) // 2 * 2 + 1))     # odd; segment >= 2.5 radii long
if nseg % 2 == 0:
    nseg += 1
freqs = np.linspace(f0, f1, n)
R, X = [], []
for f in freqs:
    ctx = nec_context()
    g = ctx.get_geometry()
    g.wire(1, nseg, 0, 0, -L / 2, 0, 0, L / 2, a, 1.0, 1.0)
    ctx.geometry_complete(0)
    ctx.set_extended_thin_wire_kernel(True)
    ctx.ex_card(0, 1, (nseg + 1) // 2, 0, 1.0, 0, 0, 0, 0, 0)
    ctx.fr_card(0, 1, f / 1e6, 0)
    ctx.xq_card(0)
    z = ctx.get_input_parameters(0).get_impedance()[0]
    R.append(float(np.real(z)))
    X.append(float(np.imag(z)))
json.dump({"f": freqs.tolist(), "R": R, "X": X, "segments": nseg}, open(sys.argv[2], "w"))
print("done", nseg, "segments")
