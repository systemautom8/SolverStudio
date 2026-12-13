"""Geant4 (geant4_pybind): an isotropic point source of mono-energetic photons at the centre of a large sphere of one
material (an infinite medium for the distances reported) - runs with the Windows solver pack's Python (core/native.py
sets the data-set paths) or INSIDE WSL, 'rad' conda env.
    python geant4_point.py job.json out.json
Livermore low-energy EM physics with fluorescence (also below the production cut, as OpenMC makes it); electrons are
stopped where they are born (local deposition, no bremsstrahlung) and positrons annihilate there (two 0.511 MeV
photons); photons below the cut (10 keV) are stopped - the transport physics of the OpenMC run. The sphere is one volume (no shells in the geometry): every
photon step is recorded and the exact length of the straight step inside each spherical shell is added up (the
quadratic |p0 + s d| = r solved for every shell radius) - an independent track-length tally, the same quantities as
openmc_point.py: 'all', 'full' (still at the source energy; coherent scattering is not a collision) and 'expo'.
Statistical errors from 20 batches of histories.
"""
import json
import math
import sys
import time

from geant4_pybind import *  # noqa: F401,F403

import numpy as np

job = json.load(open(sys.argv[1]))
E0 = float(job["energy_mev"])
CUT = float(job.get("cut_ev", 1e4)) * 1e-6                       # MeV
EDGES = np.asarray(job["r_edges_cm"], float)
R2 = EDGES[1:] ** 2
K = len(EDGES) - 1
R_OUT = float(job["R_out_cm"])
N = int(job["particles"])
NB = 20
PER_BATCH = max(N // NB, 1)
resp = job.get("response")
if resp:
    LE = np.log(np.asarray(resp["E_mev"], float))
    LR = np.log(np.asarray(resp["E_mev"], float) * np.asarray(resp["mu_en_rho"], float))
SEG = []                                                           # x0 y0 z0 x1 y1 z1 E of every photon step
ACC = {"all": np.zeros((NB, K)), "full": np.zeros((NB, K)), "expo": np.zeros((NB, K))}
STATE = {"batch": 0, "in_batch": 0, "steps": 0}


def _response(E):
    return np.exp(np.interp(np.log(E), LE, LR))


def _flush():
    """Add the recorded steps to the current batch: the exact length of each step inside each shell."""
    if not SEG:
        return
    A = np.asarray(SEG, float)
    SEG.clear()
    b_i = min(STATE["batch"], NB - 1)
    for c0 in range(0, len(A), 20000):
        a = A[c0:c0 + 20000]
        P0, P1, E = a[:, 0:3], a[:, 3:6], a[:, 6]
        d = P1 - P0
        aa = np.einsum("ij,ij->i", d, d)
        ok = aa > 0
        P0, d, aa, E = P0[ok], d[ok], aa[ok], E[ok]
        n = len(aa)
        if not n:
            continue
        bb = 2.0 * np.einsum("ij,ij->i", P0, d)
        cc = np.einsum("ij,ij->i", P0, P0)
        disc = bb[:, None] ** 2 - 4.0 * aa[:, None] * (cc[:, None] - R2[None, :])
        sq = np.sqrt(np.maximum(disc, 0.0))
        s1 = (-bb[:, None] - sq) / (2.0 * aa[:, None])
        s2 = (-bb[:, None] + sq) / (2.0 * aa[:, None])
        good = disc > 0.0
        s1 = np.where(good & (s1 > 0.0) & (s1 < 1.0), s1, np.nan)
        s2 = np.where(good & (s2 > 0.0) & (s2 < 1.0), s2, np.nan)
        S = np.concatenate([np.zeros((n, 1)), s1, s2, np.ones((n, 1))], axis=1)
        S.sort(axis=1)                                             # the crossings in order; NaN (none) last
        ds = np.diff(S, axis=1)
        valid = np.isfinite(ds) & (ds > 0.0)
        rows, cols = np.nonzero(valid)
        mid = 0.5 * (S[rows, cols] + S[rows, cols + 1])
        rm = np.linalg.norm(P0[rows] + mid[:, None] * d[rows], axis=1)
        k = np.searchsorted(EDGES, rm) - 1                         # the shell holding the piece's middle
        L = ds[rows, cols] * np.sqrt(aa[rows])
        inr = (k >= 0) & (k < K)
        k, L, Er = k[inr], L[inr], E[rows][inr]
        np.add.at(ACC["all"][b_i], k, L)
        full = np.abs(Er - E0) <= 1e-6 * E0
        np.add.at(ACC["full"][b_i], k[full], L[full])
        if resp:
            np.add.at(ACC["expo"][b_i], k, L * _response(Er))


class Det(G4VUserDetectorConstruction):
    def Construct(self):
        nist = G4NistManager.Instance()
        if job.get("g4_material"):
            mat = nist.FindOrBuildMaterial(job["g4_material"])
            if abs(mat.GetDensity() / (g / cm3) - job["density"]) > 1e-3 * job["density"]:
                raise SystemExit(f"density mismatch: Geant4 {mat.GetDensity() / (g / cm3)} vs {job['density']}")
        else:
            mat = G4Material(f"{job['material']}_built", job["density"] * g / cm3, len(job["elements"]))
            for el, n in job["elements"].items():
                mat.AddElement(nist.FindOrBuildElement(el), int(n))
        self.solid = G4Orb("Medium", R_OUT * cm)                    # the world is the medium itself
        self.lv = G4LogicalVolume(self.solid, mat, "Medium")
        return G4PVPlacement(None, G4ThreeVector(), self.lv, "Medium", None, False, 0, True)


class Gen(G4VUserPrimaryGeneratorAction):
    def __init__(self):
        super().__init__()
        self.gun = G4ParticleGun(1)
        self.gun.SetParticleDefinition(G4Gamma.Definition())
        self.gun.SetParticleEnergy(E0 * MeV)
        self.gun.SetParticlePosition(G4ThreeVector(0, 0, 0))

    def GeneratePrimaries(self, event):
        self.gun.SetParticleMomentumDirection(G4RandomDirection())  # isotropic
        self.gun.GeneratePrimaryVertex(event)


class Stack(G4UserStackingAction):
    def ClassifyNewTrack(self, track):
        d = track.GetDefinition()
        if d == GAMMA:
            if track.GetKineticEnergy() < CUT * MeV:    # born below the cut: never transported (as OpenMC / own_mc)
                return G4ClassificationOfNewTrack.fKill
            return G4ClassificationOfNewTrack.fUrgent
        if d == POSITRON:            # as OpenMC: annihilates where it is born (at rest: two 0.511 MeV photons)
            track.SetKineticEnergy(0.0)
            return G4ClassificationOfNewTrack.fUrgent
        return G4ClassificationOfNewTrack.fKill                     # electrons: local deposition


class Step(G4UserSteppingAction):
    def UserSteppingAction(self, step):
        track = step.GetTrack()
        if track.GetDefinition() != GAMMA:
            return
        pre, post = step.GetPreStepPoint(), step.GetPostStepPoint()
        a, b = pre.GetPosition(), post.GetPosition()
        SEG.append((a.x / cm, a.y / cm, a.z / cm, b.x / cm, b.y / cm, b.z / cm, pre.GetKineticEnergy() / MeV))
        STATE["steps"] += 1
        if post.GetKineticEnergy() / MeV < CUT and track.GetTrackStatus() == G4TrackStatus.fAlive:
            track.SetTrackStatus(G4TrackStatus.fStopAndKill)       # below the cut: stopped, as in OpenMC


class Event(G4UserEventAction):
    def EndOfEventAction(self, event):
        STATE["in_batch"] += 1
        if len(SEG) > 200000:
            _flush()
        if STATE["in_batch"] >= PER_BATCH:
            _flush()
            STATE["batch"] += 1
            STATE["in_batch"] = 0


class Init(G4VUserActionInitialization):
    def Build(self):
        self.SetUserAction(Gen())
        self.SetUserAction(Stack())
        self.SetUserAction(Step())
        self.SetUserAction(Event())


class PhotonPhysics(G4VModularPhysicsList):        # electromagnetic only: Livermore low-energy models
    def __init__(self):
        super().__init__()
        self.RegisterPhysics(G4EmLivermorePhysics())


rm = G4RunManagerFactory.CreateRunManager(G4RunManagerType.Serial)
DETC = Det()
rm.SetUserInitialization(DETC)
rm.SetUserInitialization(PhotonPhysics())
GAMMA = G4Gamma.Definition()                         # looked up once the physics list is set (Geant4 requires it)
POSITRON = G4Positron.Definition()
rm.SetUserInitialization(Init())
ui = G4UImanager.GetUIpointer()
ui.ApplyCommand("/process/em/fluo true")
ui.ApplyCommand("/process/em/deexcitationIgnoreCut true")     # lead K x-rays (75-88 keV) lie below the 0.7 mm cut
ui.ApplyCommand("/process/em/lowestElectronEnergy 1 keV")
ui.ApplyCommand(f"/random/setSeeds {int(job.get('seed', 1)) + 12345} {int(job.get('seed', 1)) + 54321}")
ui.ApplyCommand("/run/verbose 0")
t0 = time.time()
rm.Initialize()
N_RUN = PER_BATCH * NB
rm.BeamOn(N_RUN)
_flush()
t1 = time.time()
# Geant4's own attenuation coefficients at the source energy (1/cm), for the record
calc = G4EmCalculator()
mat = DETC.lv.GetMaterial()
mu = {}
for pn in ("phot", "compt", "conv", "Rayl"):
    try:
        mu[pn] = calc.ComputeCrossSectionPerVolume(E0 * MeV, GAMMA, pn, mat) * cm
    except Exception:  # noqa: BLE001
        pass
vol = 4.0 / 3.0 * math.pi * (EDGES[1:] ** 3 - EDGES[:-1] ** 3)
out = {"edges_cm": EDGES.tolist(), "R_out_cm": R_OUT, "particles": N_RUN, "energy_mev": E0, "cut_ev": CUT * 1e6,
       "seconds": t1 - t0, "steps_per_history": STATE["steps"] / N_RUN, "g4_mu_per_cm": mu}
for name in (("all", "full", "expo") if resp else ("all", "full")):
    per = ACC[name] / PER_BATCH / vol[None, :]                      # each batch's mean, per source photon, 1/cm^2
    out[name] = per.mean(axis=0).tolist()
    out[name + "_sd"] = (per.std(axis=0, ddof=1) / math.sqrt(NB)).tolist()
if resp:
    out["R_E0"] = float(_response(np.array([E0]))[0])
json.dump(out, open(sys.argv[2], "w"))
print("done", out["seconds"], out["steps_per_history"])
