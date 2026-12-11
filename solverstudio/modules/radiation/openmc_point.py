"""OpenMC: an isotropic point source of mono-energetic photons at the centre of a large sphere of one material (an
infinite medium for the distances reported) - runs INSIDE WSL in the 'rad' conda env.
    python openmc_point.py job.json out.json
Pure photon transport (electrons deposit locally: no bremsstrahlung), ENDF/B-VIII.0 photo-atomic data; photons below
the cut (10 keV) are stopped. Tallies on concentric spherical shells (cells; track-length estimates; per source
photon, 1/cm^2):
  all    the flux of every photon,
  full   the flux of the photons still at the source energy - 'uncollided' in the sense of the published buildup
         factors: coherent (Rayleigh) scattering keeps the energy, turns the photon by a degree or two and is not
         counted as a collision (NUREG/CR-5740 neglects it and uses mu without coherent scattering),
  expo   the flux weighted by the exposure response E x mu_en/rho(air) (log-log between the table's points), when the
         job gives the table.
job: energy_mev, material, elements, density, r_edges_cm (shell radii, from 0), R_out_cm (the medium's radius),
     particles, cut_ev, seed, threads, cross_sections, workdir, response {"E_mev": [...], "mu_en_rho": [...]} or null
"""
import json
import math
import os
import sys
import time

import numpy as np
import openmc

os.environ["PATH"] = os.path.dirname(sys.executable) + os.pathsep + os.environ.get("PATH", "")   # the openmc binary
job = json.load(open(sys.argv[1]))
out_path = os.path.abspath(sys.argv[2])
wd = os.path.expanduser(job["workdir"]) + f"_{os.getpid()}"
os.makedirs(wd, exist_ok=True)
os.chdir(wd)
openmc.config["cross_sections"] = os.path.expanduser(job["cross_sections"])
E0 = float(job["energy_mev"]) * 1e6
CUT = float(job.get("cut_ev", 1e4))
edges = np.asarray(job["r_edges_cm"], float)
R_out = float(job["R_out_cm"])
m = openmc.Material(name=job["material"])
for el, frac in job["elements"].items():
    m.add_element(el, frac, "ao")
m.set_density("g/cm3", job["density"])
spheres = [openmc.Sphere(r=float(r)) for r in edges[1:]]
outer = openmc.Sphere(r=R_out, boundary_type="vacuum")
shells = []
inner = None
for s in spheres:
    shells.append(openmc.Cell(fill=m, region=-s if inner is None else (+inner & -s)))
    inner = s
rest = openmc.Cell(fill=m, region=+inner & -outer)
geom = openmc.Geometry(shells + [rest])
st = openmc.Settings()
st.run_mode = "fixed source"
st.batches = 10
st.particles = int(job["particles"] // 10)
st.photon_transport = True
st.electron_treatment = "led"
st.cutoff = {"energy_photon": CUT}
st.source = openmc.IndependentSource(space=openmc.stats.Point((0.0, 0.0, 0.0)), angle=openmc.stats.Isotropic(),
                                     energy=openmc.stats.Discrete([E0], [1.0]), particle="photon")
st.seed = int(job.get("seed", 1))
cf = openmc.CellFilter(shells)
pf = openmc.ParticleFilter(["photon"])
t_all = openmc.Tally(name="all")
t_all.filters = [cf, pf]
t_all.scores = ["flux"]
t_full = openmc.Tally(name="full")
t_full.filters = [cf, pf, openmc.EnergyFilter([E0 * (1 - 1e-6), E0 * (1 + 1e-6)])]
t_full.scores = ["flux"]
tallies = [t_all, t_full]
resp = job.get("response")
if resp:
    e_mev = np.asarray(resp["E_mev"], float)
    R = e_mev * np.asarray(resp["mu_en_rho"], float)                     # MeV cm2/g: E x mu_en/rho(air)
    ef = openmc.EnergyFunctionFilter(e_mev * 1e6, R)
    ef.interpolation = "log-log"
    t_expo = openmc.Tally(name="expo")
    t_expo.filters = [cf, pf, ef]
    t_expo.scores = ["flux"]
    tallies.append(t_expo)
model = openmc.Model(geometry=geom, materials=openmc.Materials([m]), settings=st, tallies=openmc.Tallies(tallies))
t0 = time.time()
sp = model.run(output=False, threads=int(job.get("threads", 8)))
vol = 4.0 / 3.0 * math.pi * (edges[1:] ** 3 - edges[:-1] ** 3)
out = {"edges_cm": edges.tolist(), "R_out_cm": R_out, "particles": int(st.particles * st.batches),
       "energy_mev": job["energy_mev"], "cut_ev": CUT, "version": openmc.__version__, "seconds": time.time() - t0}
with openmc.StatePoint(sp) as spf:
    for name in [t.name for t in tallies]:
        t = spf.get_tally(name=name)
        out[name] = (t.mean.ravel() / vol).tolist()                       # per source photon, 1/cm^2 (x response)
        out[name + "_sd"] = (t.std_dev.ravel() / vol).tolist()
if resp:
    out["R_E0"] = float(np.exp(np.interp(math.log(job["energy_mev"]), np.log(e_mev), np.log(R))))
json.dump(out, open(out_path, "w"))
print("done", out["seconds"])
import shutil
os.chdir("/")
shutil.rmtree(wd, ignore_errors=True)
