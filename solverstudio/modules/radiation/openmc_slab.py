"""OpenMC: mono-energetic photon pencil beam through a slab - runs INSIDE WSL in the 'rad' conda env.
    python openmc_slab.py job.json out.json
Pure photon transport (electrons deposit locally: no bremsstrahlung), ENDF/B-VIII.0 photo-atomic data.
Tally: photon current through the back face in two energy bins: scattered (cut .. E0) and uncollided (E0).
"""
import json
import os
import sys

import numpy as np
import openmc

os.environ["PATH"] = os.path.dirname(sys.executable) + os.pathsep + os.environ.get("PATH", "")   # the openmc binary
job = json.load(open(sys.argv[1]))
out_path = os.path.abspath(sys.argv[2])
wd = os.path.expanduser(job["workdir"]) + f"_{os.getpid()}"
os.makedirs(wd, exist_ok=True)
os.chdir(wd)
openmc.config["cross_sections"] = os.path.expanduser(job["cross_sections"])
E0 = job["energy_mev"] * 1e6
t, W = job["thickness_cm"], job["half_width_cm"]
m = openmc.Material(name=job["material"])
for el, frac in job["elements"].items():
    m.add_element(el, frac, "ao")
m.set_density("g/cm3", job["density"])
mats = openmc.Materials([m])
x_in, x_out = openmc.XPlane(0.0), openmc.XPlane(t)
x_lo, x_hi = openmc.XPlane(-2.0, boundary_type="vacuum"), openmc.XPlane(t + 2.0, boundary_type="vacuum")
y0, y1 = openmc.YPlane(-W, boundary_type="vacuum"), openmc.YPlane(W, boundary_type="vacuum")
z0, z1 = openmc.ZPlane(-W, boundary_type="vacuum"), openmc.ZPlane(W, boundary_type="vacuum")
lat = +y0 & -y1 & +z0 & -z1
slab = openmc.Cell(fill=m, region=+x_in & -x_out & lat)
front = openmc.Cell(region=+x_lo & -x_in & lat)
back = openmc.Cell(region=+x_out & -x_hi & lat)
geom = openmc.Geometry([slab, front, back])
s = openmc.Settings()
s.run_mode = "fixed source"
s.particles = int(job["particles"] // 10)
s.batches = 10
s.photon_transport = True
s.electron_treatment = "led"
s.cutoff = {"energy_photon": job["cut_kev"] * 1e3}
s.source = openmc.IndependentSource(space=openmc.stats.Point((-1.0, 0.0, 0.0)),
                                    angle=openmc.stats.Monodirectional((1.0, 0.0, 0.0)),
                                    energy=openmc.stats.Discrete([E0], [1.0]), particle="photon")
s.seed = int(job.get("seed", 1))
tal = openmc.Tally(name="back")
# uncollided = full energy AND still travelling along +x (coherent scattering keeps the energy):
# direction +x is polar angle pi/2 (from z) and azimuth 0
EPS = 1e-5
tal.filters = [openmc.SurfaceFilter([x_out]), openmc.ParticleFilter(["photon"]),
               openmc.EnergyFilter([job["cut_kev"] * 1e3, E0 * (1 - 1e-6), E0 * (1 + 1e-6)]),
               openmc.PolarFilter([0.0, np.pi / 2 - EPS, np.pi / 2 + EPS, np.pi]),
               openmc.AzimuthalFilter([-np.pi, -EPS, EPS, np.pi])]
tal.scores = ["current"]
# the photon flux on a plane through the beam (side view): a regular x-z mesh one cell thick in y, centred on y = 0;
# 'flux' = track length per source photon in a cell, / its volume = fluence per source photon (1/cm^2)
NX, NZ = int(job.get("map_nx", 120)), int(job.get("map_nz", 61))      # odd: the beam runs through a cell centre
ZW = float(job.get("map_half_z", max(min(t, W), 2.0)))
DY = 2.0 * ZW / NZ
mesh = openmc.RegularMesh()
mesh.lower_left = [-2.0, -DY / 2, -ZW]
mesh.upper_right = [t + 2.0, DY / 2, ZW]
mesh.dimension = [NX, 1, NZ]
fmap = openmc.Tally(name="map")
fmap.filters = [openmc.MeshFilter(mesh), openmc.ParticleFilter(["photon"])]
fmap.scores = ["flux"]
# mean photon path inside the slab per source photon (track-length estimate, cm) - compared with Geant4
path = openmc.Tally(name="path")
path.filters = [openmc.CellFilter([slab]), openmc.ParticleFilter(["photon"])]
path.scores = ["flux"]
NTR = int(job.get("tracks", 150))
s.max_tracks = NTR
model = openmc.Model(geometry=geom, materials=mats, settings=s, tallies=openmc.Tallies([tal, fmap, path]))
sp = model.run(output=False, threads=int(job.get("threads", 8)), tracks=NTR > 0)
with openmc.StatePoint(sp) as st:
    tt = st.get_tally(name="back")
    mean = tt.mean.reshape(2, 3, 3)               # energy bin, polar bin, azimuth bin
    var = (tt.std_dev ** 2).reshape(2, 3, 3)
    tm = st.get_tally(name="map")
    vol = (t + 4.0) / NX * DY * (2.0 * ZW / NZ)
    fm = tm.mean.reshape(NZ, NX) / vol            # mesh bins: x fastest, then y (1), then z
    fs = tm.std_dev.reshape(NZ, NX) / vol
    tp = st.get_tally(name="path")
    pth, pth_sd = float(tp.mean.ravel()[0]), float(tp.std_dev.ravel()[0])
unc, unc_v = mean[1, 1, 1], var[1, 1, 1]
sca, sca_v = mean.sum() - unc, var.sum() - unc_v
tracks = []
n_src = 0
if NTR > 0:
    import glob as _glob
    for fn in sorted(_glob.glob("tracks*.h5")):
        for trk in openmc.Tracks(fn):
            n_src += 1
            for pt in trk.particle_tracks:
                if not str(pt.particle).lower().endswith("photon"):
                    continue
                r = pt.states["r"]
                xyz = np.column_stack([r["x"], r["y"], r["z"]]) if r.dtype.names else np.asarray(r, float)
                tracks.append({"p": np.round(xyz, 5).tolist(), "E": np.asarray(pt.states["E"], float).tolist(),
                               "t": (np.asarray(pt.states["time"], float) * 1e9).tolist()})       # s -> ns
            if len(tracks) >= 4 * NTR:
                break
json.dump({"scattered": float(sca), "uncollided": float(unc), "scattered_sd": float(np.sqrt(sca_v)),
           "uncollided_sd": float(np.sqrt(unc_v)), "particles": int(s.particles * s.batches),
           "path_cm": pth, "path_cm_sd": pth_sd,
           "map": {"x": np.linspace(-2.0, t + 2.0, NX + 1).tolist(), "z": np.linspace(-ZW, ZW, NZ + 1).tolist(),
                   "mean": fm.tolist(), "sd": fs.tolist(), "dy": DY},
           "tracks": tracks, "tracks_n": n_src, "version": openmc.__version__}, open(out_path, "w"))
print("done", unc, sca)
import shutil
os.chdir("/")
shutil.rmtree(wd, ignore_errors=True)
