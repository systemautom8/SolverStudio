"""Geant4 (geant4_pybind): mono-energetic photon pencil beam through a slab - runs INSIDE WSL, 'rad' conda env.
    python geant4_slab.py job.json out.json
Livermore low-energy EM physics with fluorescence; electrons and positrons are stopped where they are born
(local deposition, no bremsstrahlung) so the transport physics equals the OpenMC run. Photons leaving the
slab through the back face are counted: uncollided (E = E0) and scattered (cut < E < E0).
"""
import json
import sys

from geant4_pybind import *  # noqa: F401,F403

import numpy as np

job = json.load(open(sys.argv[1]))
E0, T, W = job["energy_mev"], job["thickness_cm"], job["half_width_cm"]
CUT = job["cut_kev"] * 1e-3
COUNT = {"unc": 0, "sca": 0}
# the same outputs as the OpenMC run: photon fluence on a plane through the beam (a regular x-z mesh one cell thick
# in y), the mean photon path inside the slab, and the tracks of the first photons
NX, NZ = int(job.get("map_nx", 120)), int(job.get("map_nz", 61))      # odd: the beam runs through a cell centre
ZW = float(job.get("map_half_z", max(min(T, W), 2.0)))
DY = 2.0 * ZW / NZ
X0, X1 = -2.0, T + 2.0
MAP = np.zeros((NZ, NX))
MAP2 = np.zeros((NZ, NX))                     # per-event sums for the statistical error (batch by event)
EV_MAP = np.zeros((NZ, NX))
PATH = [0.0, 0.0, 0.0]                        # slab path: total, sum of squares per event, current event
NTR = int(job.get("tracks", 150))
TRACKS = {}


XE = np.linspace(X0, X1, NX + 1)
ZE = np.linspace(-ZW, ZW, NZ + 1)
YE = np.array([-DY / 2, DY / 2])


def _score(p0, p1, length):
    """Track length of a straight photon segment p0 -> p1 (cm) into the mesh cells it crosses: the segment is cut
    exactly where it crosses a cell wall (x, y or z), and each piece goes to the cell holding its middle - the
    same track-length estimate as OpenMC's mesh tally."""
    d = p1 - p0
    cuts = [np.array([0.0, 1.0])]
    for ax, edges in ((0, XE), (1, YE), (2, ZE)):
        if d[ax] != 0.0:
            t = (edges - p0[ax]) / d[ax]
            cuts.append(t[(t > 0.0) & (t < 1.0)])
    t = np.unique(np.concatenate(cuts))
    mid = 0.5 * (t[:-1] + t[1:])
    pts = p0[None, :] + mid[:, None] * d[None, :]
    ok = (np.abs(pts[:, 1]) < DY / 2) & (pts[:, 0] > X0) & (pts[:, 0] < X1) & (np.abs(pts[:, 2]) < ZW)
    if ok.any():
        ix = np.searchsorted(XE, pts[ok, 0]) - 1
        iz = np.searchsorted(ZE, pts[ok, 2]) - 1
        np.add.at(EV_MAP, (np.clip(iz, 0, NZ - 1), np.clip(ix, 0, NX - 1)), np.diff(t)[ok] * length)


class Det(G4VUserDetectorConstruction):
    def Construct(self):
        nist = G4NistManager.Instance()
        vac = nist.FindOrBuildMaterial("G4_Galactic")
        mat = nist.FindOrBuildMaterial(job["g4_material"])
        if abs(mat.GetDensity() / (g / cm3) - job["density"]) > 1e-3 * job["density"]:
            raise SystemExit(f"density mismatch: Geant4 {mat.GetDensity() / (g / cm3)} vs {job['density']}")
        sw = G4Box("World", (T + 5) * cm, (W + 1) * cm, (W + 1) * cm)      # centred on the origin (required)
        self.lw = G4LogicalVolume(sw, vac, "World")
        pw = G4PVPlacement(None, G4ThreeVector(0, 0, 0), self.lw, "World", None, False, 0, True)
        ss = G4Box("Slab", T / 2 * cm, W * cm, W * cm)
        self.ls = G4LogicalVolume(ss, mat, "Slab")
        G4PVPlacement(None, G4ThreeVector(T / 2 * cm, 0, 0), self.ls, "Slab", self.lw, False, 0, True)   # x = 0 .. T
        return pw


class Gen(G4VUserPrimaryGeneratorAction):
    def __init__(self):
        super().__init__()
        self.gun = G4ParticleGun(1)
        self.gun.SetParticleDefinition(G4Gamma.Definition())
        self.gun.SetParticleEnergy(E0 * MeV)
        self.gun.SetParticlePosition(G4ThreeVector(-1.0 * cm, 0, 0))
        self.gun.SetParticleMomentumDirection(G4ThreeVector(1, 0, 0))

    def GeneratePrimaries(self, event):
        self.gun.GeneratePrimaryVertex(event)


class Stack(G4UserStackingAction):
    def ClassifyNewTrack(self, track):
        if track.GetDefinition() != G4Gamma.Definition():
            return G4ClassificationOfNewTrack.fKill          # charged secondaries: local deposition
        return G4ClassificationOfNewTrack.fUrgent


class Step(G4UserSteppingAction):
    def UserSteppingAction(self, step):
        post = step.GetPostStepPoint()
        pre = step.GetPreStepPoint()
        if step.GetTrack().GetDefinition() == G4Gamma.Definition():
            a, b = pre.GetPosition(), post.GetPosition()
            p0 = np.array([a.x, a.y, a.z]) / cm
            p1 = np.array([b.x, b.y, b.z]) / cm
            ln = step.GetStepLength() / cm
            _score(p0, p1, ln)
            if pre.GetMaterial().GetName() == job["g4_material"]:
                PATH[2] += ln
            ev = G4RunManager.GetRunManager().GetCurrentEvent().GetEventID()
            if ev < NTR:
                key = (ev, step.GetTrack().GetTrackID())
                tr = TRACKS.setdefault(key, {"p": [p0.round(5).tolist()], "E": [pre.GetKineticEnergy() / eV],
                                             "t": [pre.GetGlobalTime() / ns]})
                tr["p"].append(p1.round(5).tolist())
                tr["E"].append(post.GetKineticEnergy() / eV)
                tr["t"].append(post.GetGlobalTime() / ns)
        if post.GetStepStatus() != G4StepStatus.fGeomBoundary:
            return
        if pre.GetMaterial().GetName() != job["g4_material"]:      # the step did not end inside the slab
            return
        if post.GetPosition().x / cm < T - 1e-7:
            return                                           # left through the front or the sides
        e = post.GetKineticEnergy() / MeV
        # uncollided = full energy AND still travelling along +x (coherent scattering keeps the energy)
        if abs(e - E0) <= 1e-6 * E0 and post.GetMomentumDirection().x > 1.0 - 1e-9:
            COUNT["unc"] += 1
        elif e > CUT:
            COUNT["sca"] += 1


class Event(G4UserEventAction):
    """Per-event totals, for the means and their statistical errors."""

    def BeginOfEventAction(self, event):
        EV_MAP[:] = 0.0
        PATH[2] = 0.0

    def EndOfEventAction(self, event):
        MAP[:] += EV_MAP
        MAP2[:] += EV_MAP ** 2
        PATH[0] += PATH[2]
        PATH[1] += PATH[2] ** 2


class Init(G4VUserActionInitialization):
    def Build(self):
        self.SetUserAction(Gen())
        self.SetUserAction(Stack())
        self.SetUserAction(Step())
        self.SetUserAction(Event())


rm = G4RunManagerFactory.CreateRunManager(G4RunManagerType.Serial)
rm.SetUserInitialization(Det())
class Physics(G4VModularPhysicsList):               # electromagnetic only: Livermore low-energy models
    def __init__(self):
        super().__init__()
        self.RegisterPhysics(G4EmLivermorePhysics())


pl = Physics()
rm.SetUserInitialization(pl)
rm.SetUserInitialization(Init())
ui = G4UImanager.GetUIpointer()
ui.ApplyCommand("/process/em/fluo true")
ui.ApplyCommand("/process/em/lowestElectronEnergy 1 keV")
ui.ApplyCommand(f"/random/setSeeds {int(job.get('seed', 1)) + 12345} {int(job.get('seed', 1)) + 54321}")
ui.ApplyCommand("/run/verbose 0")
rm.Initialize()
N = int(job["particles"])
rm.BeamOn(N)
import math
u, s = COUNT["unc"] / N, COUNT["sca"] / N
vol = (X1 - X0) / NX * DY * (2.0 * ZW / NZ)
mean = MAP / N
sd = np.sqrt(np.maximum(MAP2 / N - mean ** 2, 0.0) / max(N - 1, 1))
pm = PATH[0] / N
psd = math.sqrt(max(PATH[1] / N - pm ** 2, 0.0) / max(N - 1, 1))
json.dump({"uncollided": u, "scattered": s, "uncollided_sd": math.sqrt(max(COUNT["unc"], 1)) / N,
           "scattered_sd": math.sqrt(max(COUNT["sca"], 1)) / N, "particles": N,
           "path_cm": pm, "path_cm_sd": psd,
           "map": {"x": np.linspace(X0, X1, NX + 1).tolist(), "z": np.linspace(-ZW, ZW, NZ + 1).tolist(),
                   "mean": (mean / vol).tolist(), "sd": (sd / vol).tolist(), "dy": DY},
           "tracks": [TRACKS[k] for k in sorted(TRACKS)], "tracks_n": len({k[0] for k in TRACKS})},
          open(sys.argv[2], "w"))
print("done", COUNT)
