"""PySPH (WCSPH) free-surface case - runs INSIDE WSL with the 'sph' conda env:
    python pysph_case.py job.json   (job: see sph/core.py write_job)

Same WCSPH set-up as PySPH's dam_break_2d example (Wendland quintic, PEC integrator, alpha 0.1, c0 = 10 v_ref,
gamma 7, hdx 1.3) but with the particle mass and smoothing length taken from THIS run's spacing (the example
keeps its module-level dx = 0.03 for m and h when --dx is changed).
Output: <outdir>/frames.npz with t, and x/y of the fluid particles per frame (object arrays).
"""
import json
import os
import sys

import numpy as np

from pysph.base.kernels import WendlandQuintic
from pysph.base.utils import get_particle_array
from pysph.solver.application import Application
from pysph.sph.scheme import WCSPHScheme
from pysph.sph.integrator import PECIntegrator
from pysph.tools.geometry import get_2d_tank, get_2d_block

JOB = json.load(open(sys.argv[1]))
sys.argv = [sys.argv[0], "--openmp", "-d", os.path.join(JOB["outdir"], "pysph_db"), "--pfreq", "100000"]

DX = JOB["dx"]
RHO = 1000.0
G = 9.81
HDX = 1.3
H = HDX * DX
VREF = np.sqrt(2 * G * JOB["block_h"])
C0 = 10.0 * VREF


class Case(Application):
    def configure_scheme(self):
        self.scheme.configure_solver(
            tf=JOB["tf"], integrator_cls=PECIntegrator, kernel=WendlandQuintic(dim=2), adaptive_timestep=True,
            n_damp=50, fixed_h=False, dt=0.125 * H / C0,
            output_at_times=list(np.arange(JOB["out_dt"], JOB["tf"] + 1e-9, JOB["out_dt"])))

    def create_scheme(self):
        return WCSPHScheme(['fluid'], ['boundary'], dim=2, rho0=RHO, c0=C0, h0=H, hdx=HDX, gy=-G,
                           alpha=0.1, beta=0.0, gamma=7.0, hg_correction=True, update_h=True)

    def create_particles(self):
        L, Ht = JOB["tank_l"], JOB["tank_h"]
        xt, yt = get_2d_tank(dx=DX, length=L, height=Ht, base_center=[L / 2, 0], num_layers=4)
        w, h = JOB["block_w"], JOB["block_h"]
        # PySPH's own block layout (edges included, shifted one spacing off the walls). Removing the top row and
        # right column to copy DualSPHysics' 5000-particle set makes PySPH 1.0b2 segfault in compute_accelerations
        # (reproducible, 2026-12-06), so the engines' initial fronts differ by one spacing; sph/core.front_history
        # measures the front from each engine's own initial edge.
        xf, yf = get_2d_block(dx=DX, length=w, height=h, center=[JOB["block_x0"] + w / 2, h / 2])
        xf += DX
        yf += DX
        m = DX * DX * RHO
        fluid = get_particle_array(name='fluid', x=xf, y=yf, h=H, m=m, rho=RHO)
        boundary = get_particle_array(name='boundary', x=xt, y=yt, h=H, m=m, rho=RHO)
        self.scheme.setup_properties([fluid, boundary])
        return [fluid, boundary]


if __name__ == "__main__":
    app = Case()
    app.run()
    from pysph.solver.utils import iter_output, get_files
    files = get_files(os.path.join(JOB["outdir"], "pysph_db"), "pysph_case")
    ts, xs, ys = [], [], []
    for sd, arr in iter_output(files, 'fluid'):
        ts.append(sd['t'])
        xs.append(np.array(arr.get('x')))
        ys.append(np.array(arr.get('y')))
    o = np.empty(len(xs), object)
    o2 = np.empty(len(ys), object)
    o[:], o2[:] = xs, ys
    # under a temporary name, then renamed: a run killed while writing left a frames.npz cut short that the next run
    # took for a finished one (review 2026-12-24)
    tmp = os.path.join(JOB["outdir"], "frames.part.npz")
    np.savez(tmp, t=np.array(ts), x=o, y=o2, n_fluid=len(xs[0]) if xs else 0)
    os.replace(tmp, os.path.join(JOB["outdir"], "frames.npz"))
    print("frames", len(ts))
