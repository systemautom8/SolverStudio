"""Geant4 (geant4_pybind): mono-energetic pencil beam of photons or neutrons through a slab of one to three layers -
runs with the Windows solver pack's Python (core/native.py sets the data-set paths) or INSIDE WSL, 'rad' conda env.
    python geant4_slab.py job.json out.json
photon:  Livermore low-energy EM physics with fluorescence (also below the production cut, as OpenMC makes it);
         electrons are stopped where they are born (local deposition, no bremsstrahlung) and positrons annihilate
         there (two 0.511 MeV photons), so the transport physics equals OpenMC's 'led' run; photons below the cut
         (10 keV) are stopped, as in OpenMC.
neutron: the hadronic part of QGSP_BIC_HP - high-precision (HP) neutron models on G4NDL data below 20 MeV (elastic,
         inelastic, capture, fission) - without its neutron time cut; every particle but neutrons is stopped where it
         is made (no photon transport, as in the OpenMC run); neutrons below the cut (1 eV) are stopped.
Particles leaving the last layer through the back face are counted: uncollided (E = E0, still along +x) and
scattered (cut < E < E0).
"""
import json
import sys

from geant4_pybind import *  # noqa: F401,F403

import numpy as np

job = json.load(open(sys.argv[1]))
PART = job.get("particle", "photon")
E0, W = job["energy_mev"], job["half_width_cm"]
CUT = (float(job["cut_ev"]) if "cut_ev" in job else float(job["cut_kev"]) * 1e3) * 1e-6       # MeV
LAYERS = job.get("layers") or [{"material": job["material"], "elements": job["elements"], "density": job["density"],
                                "thickness_cm": job["thickness_cm"], "g4_material": job["g4_material"]}]
XS = np.r_[0.0, np.cumsum([float(L["thickness_cm"]) for L in LAYERS])]
T = float(XS[-1])
COUNT = {"unc": 0, "sca": 0, "unc2": 0, "sca2": 0}     # totals and sums of squares of the per-history counts
EVC = [0, 0]                                             # this history: uncollided, scattered
# the same outputs as the OpenMC run: the fluence on a plane through the beam (a regular x-z mesh one cell thick in
# y), the mean path inside the slab, and the tracks of the first particles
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
HY = DY / 2


XE = np.linspace(X0, X1, NX + 1)
ZE = np.linspace(-ZW, ZW, NZ + 1)
YE = np.array([-DY / 2, DY / 2])
SEGS = []                                     # this history's steps that touch the map's plane: p0, p1, length
EVID = [0]                                    # this history's number (set when it starts)


def _score_event():
    """Track length of every recorded straight segment p0 -> p1 (cm) into the mesh cells it crosses, all segments of
    the history at once: each segment is cut exactly where it crosses a cell wall (x, y or z), and each piece goes to
    the cell holding its middle - the same track-length estimate as OpenMC's mesh tally."""
    if not SEGS:
        return
    A = np.asarray(SEGS, float)
    SEGS.clear()
    P0, P1, L = A[:, 0:3], A[:, 3:6], A[:, 6]
    d = P1 - P0
    cols = [np.zeros((len(A), 1)), np.ones((len(A), 1))]
    with np.errstate(divide="ignore", invalid="ignore"):
        for ax, edges in ((0, XE), (1, YE), (2, ZE)):
            t = (edges[None, :] - P0[:, ax:ax + 1]) / d[:, ax:ax + 1]
            t[~((t > 0.0) & (t < 1.0))] = np.nan              # no crossing inside the segment (or d = 0)
            cols.append(t)
    T = np.sort(np.concatenate(cols, axis=1), axis=1)       # every crossing in order; NaN last
    dt = np.diff(T, axis=1)
    valid = np.isfinite(dt) & (dt > 0.0)                      # repeated crossings (a corner) give no piece
    r, c = np.nonzero(valid)
    mid = 0.5 * (T[r, c] + T[r, c + 1])
    pts = P0[r] + mid[:, None] * d[r]
    ok = (np.abs(pts[:, 1]) < DY / 2) & (pts[:, 0] > X0) & (pts[:, 0] < X1) & (np.abs(pts[:, 2]) < ZW)
    if ok.any():
        ix = np.searchsorted(XE, pts[ok, 0]) - 1
        iz = np.searchsorted(ZE, pts[ok, 2]) - 1
        np.add.at(EV_MAP, (np.clip(iz, 0, NZ - 1), np.clip(ix, 0, NX - 1)), dt[r[ok], c[ok]] * L[r[ok]])


def _material(L, nist):
    """The layer's Geant4 material: the NIST one (its density must equal the job's), or built from its atoms."""
    if L.get("g4_material"):
        mat = nist.FindOrBuildMaterial(L["g4_material"])
        if abs(mat.GetDensity() / (g / cm3) - L["density"]) > 1e-3 * L["density"]:
            raise SystemExit(f"density mismatch: Geant4 {mat.GetDensity() / (g / cm3)} vs {L['density']}")
        return mat
    mat = G4Material(f"{L['material']}_built", L["density"] * g / cm3, len(L["elements"]))
    for el, n in L["elements"].items():
        mat.AddElement(nist.FindOrBuildElement(el), int(n))
    return mat


class Det(G4VUserDetectorConstruction):
    def Construct(self):
        nist = G4NistManager.Instance()
        vac = nist.FindOrBuildMaterial("G4_Galactic")
        sw = G4Box("World", (T + 5) * cm, (W + 1) * cm, (W + 1) * cm)      # centred on the origin (required)
        self.lw = G4LogicalVolume(sw, vac, "World")
        pw = G4PVPlacement(None, G4ThreeVector(0, 0, 0), self.lw, "World", None, False, 0, True)
        self.keep = []
        built = {}
        for i, L in enumerate(LAYERS):
            key = (L["material"], L.get("g4_material"))
            if key not in built:
                built[key] = _material(L, nist)
            th = float(L["thickness_cm"])
            sl = G4Box(f"Layer{i}", th / 2 * cm, W * cm, W * cm)
            ll = G4LogicalVolume(sl, built[key], f"Layer{i}")
            G4PVPlacement(None, G4ThreeVector((XS[i] + th / 2) * cm, 0, 0), ll, f"Layer{i}", self.lw, False, i + 1,
                          True)                                                # x = XS[i] .. XS[i + 1]
            self.keep += [sl, ll]
        return pw


DEF = None             # the beam particle's definition - looked up once the physics list is set (Geant4 requires it)


class Gen(G4VUserPrimaryGeneratorAction):
    def __init__(self):
        super().__init__()
        self.gun = G4ParticleGun(1)
        self.gun.SetParticleDefinition(DEF)
        self.gun.SetParticleEnergy(E0 * MeV)
        self.gun.SetParticlePosition(G4ThreeVector(-1.0 * cm, 0, 0))
        self.gun.SetParticleMomentumDirection(G4ThreeVector(1, 0, 0))

    def GeneratePrimaries(self, event):
        self.gun.GeneratePrimaryVertex(event)


FIRST_ONLY = bool(job.get("uncollided_only", False))
# uncollided_only: a check of the uncollided fraction alone, with many particles - each primary is stopped at its
# first interaction (what follows cannot change whether it gets through uncollided), no secondaries, no map, no
# tracks; the scattered count is then meaningless and not reported
if FIRST_ONLY:
    NTR = 0
STEPS = [0]


class Stack(G4UserStackingAction):
    def ClassifyNewTrack(self, track):
        d = track.GetDefinition()
        if FIRST_ONLY:
            return (G4ClassificationOfNewTrack.fUrgent if d == DEF and track.GetParentID() == 0
                    else G4ClassificationOfNewTrack.fKill)
        if d == DEF:
            if PART == "photon" and track.GetKineticEnergy() < CUT * MeV:
                # born below the cut (Fe K-alpha 6.4 keV, Pb M lines): never transported, as OpenMC and own_mc never
                # make it (found 2026-12-13: it was stepped once and scored before being stopped)
                return G4ClassificationOfNewTrack.fKill
            return G4ClassificationOfNewTrack.fUrgent
        if PART == "photon" and d == POSITRON:
            # as OpenMC's local deposition: the positron annihilates where it is born - with no kinetic energy it
            # goes straight to annihilation at rest, two 0.511 MeV photons back to back
            track.SetKineticEnergy(0.0)
            return G4ClassificationOfNewTrack.fUrgent
        return G4ClassificationOfNewTrack.fKill              # every other particle: stopped where it is made


class Step(G4UserSteppingAction):
    def UserSteppingAction(self, step):
        track = step.GetTrack()
        if track.GetDefinition() != DEF:
            return
        STEPS[0] += 1
        post = step.GetPostStepPoint()
        pre = step.GetPreStepPoint()
        if FIRST_ONLY:
            if post.GetStepStatus() == G4StepStatus.fGeomBoundary:
                b = post.GetPosition()
                if b.x / cm >= T - 1e-7 and pre.GetMaterial().GetName() != "G4_Galactic":
                    e = post.GetKineticEnergy() / MeV
                    if abs(e - E0) <= 1e-6 * E0 and post.GetMomentumDirection().x > 1.0 - 1e-9:
                        EVC[0] += 1
            elif post.GetStepStatus() != G4StepStatus.fWorldBoundary:
                track.SetTrackStatus(G4TrackStatus.fStopAndKill)               # its first interaction
            return
        a, b = pre.GetPosition(), post.GetPosition()
        ya, yb = a.y / cm, b.y / cm
        ln = step.GetStepLength() / cm
        if not ((ya > HY and yb > HY) or (ya < -HY and yb < -HY)):     # the step touches the map's thin plane
            SEGS.append((a.x / cm, ya, a.z / cm, b.x / cm, yb, b.z / cm, ln))   # scored at the end of the history
        # inside a layer: every layer is a real material and the world is vacuum (geant4_pybind's G4StepPoint has no
        # GetPhysicalVolume)
        in_slab = pre.GetMaterial().GetName() != "G4_Galactic"
        if in_slab:
            PATH[2] += ln
        ev = EVID[0]
        if ev < NTR:
            p0 = np.array([a.x, a.y, a.z]) / cm
            p1 = np.array([b.x, b.y, b.z]) / cm
            key = (ev, track.GetTrackID())
            tr = TRACKS.setdefault(key, {"p": [p0.round(5).tolist()], "E": [pre.GetKineticEnergy() / eV],
                                         "t": [pre.GetGlobalTime() / ns]})
            tr["p"].append(p1.round(5).tolist())
            tr["E"].append(post.GetKineticEnergy() / eV)
            tr["t"].append(post.GetGlobalTime() / ns)
        e = post.GetKineticEnergy() / MeV
        if post.GetStepStatus() == G4StepStatus.fGeomBoundary and in_slab and b.x / cm >= T - 1e-7:
            # left the last layer through the back face: uncollided = full energy AND still travelling along +x
            # (photon coherent scattering keeps the energy)
            if abs(e - E0) <= 1e-6 * E0 and post.GetMomentumDirection().x > 1.0 - 1e-9:
                EVC[0] += 1
            elif e > CUT:
                EVC[1] += 1
        if e < CUT and track.GetTrackStatus() == G4TrackStatus.fAlive:
            track.SetTrackStatus(G4TrackStatus.fStopAndKill)                 # below the cut: stopped, as in OpenMC


class Event(G4UserEventAction):
    """Per-event totals, for the means and their statistical errors."""

    def BeginOfEventAction(self, event):
        EVC[0] = EVC[1] = 0
        EVID[0] = event.GetEventID()
        SEGS.clear()
        if not FIRST_ONLY:
            EV_MAP[:] = 0.0
        PATH[2] = 0.0

    def EndOfEventAction(self, event):
        COUNT["unc"] += EVC[0]
        COUNT["unc2"] += EVC[0] ** 2
        COUNT["sca"] += EVC[1]
        COUNT["sca2"] += EVC[1] ** 2
        if not FIRST_ONLY:
            _score_event()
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


class PhotonPhysics(G4VModularPhysicsList):        # electromagnetic only: Livermore low-energy models
    def __init__(self):
        super().__init__()
        self.RegisterPhysics(G4EmLivermorePhysics())


class NeutronPhysics(G4VModularPhysicsList):
    """QGSP_BIC_HP without its electromagnetic part and its neutron time cut (10 us): HP neutron models on G4NDL below
    20 MeV (G4HadronElasticPhysicsHP, G4HadronPhysicsQGSP_BIC_HP), with the decay, stopping and ion constructors
    the hadronic final states need."""

    def __init__(self):
        super().__init__()
        self.RegisterPhysics(G4DecayPhysics())
        self.RegisterPhysics(G4HadronElasticPhysicsHP())
        self.RegisterPhysics(G4HadronPhysicsQGSP_BIC_HP())
        self.RegisterPhysics(G4StoppingPhysics())
        self.RegisterPhysics(G4IonPhysics())


rm = G4RunManagerFactory.CreateRunManager(G4RunManagerType.Serial)
rm.SetUserInitialization(Det())
pl = PhotonPhysics() if PART == "photon" else NeutronPhysics()
rm.SetUserInitialization(pl)
DEF = G4Gamma.Definition() if PART == "photon" else G4Neutron.Definition()
POSITRON = G4Positron.Definition()
rm.SetUserInitialization(Init())
ui = G4UImanager.GetUIpointer()
if PART == "photon":
    ui.ApplyCommand("/process/em/fluo true")
    ui.ApplyCommand("/process/em/deexcitationIgnoreCut true")     # lead K x-rays (75-88 keV) lie below the 0.7 mm cut
    ui.ApplyCommand("/process/em/lowestElectronEnergy 1 keV")
ui.ApplyCommand(f"/random/setSeeds {int(job.get('seed', 1)) + 12345} {int(job.get('seed', 1)) + 54321}")
ui.ApplyCommand("/run/verbose 0")
import time
_t0 = time.time()
rm.Initialize()
_t1 = time.time()
N = int(job["particles"])
rm.BeamOn(N)
_t2 = time.time()
print(f"timing: initialise {_t1 - _t0:.1f} s, transport {_t2 - _t1:.1f} s, {STEPS[0] / N:.1f} steps per history")
import math
u, s = COUNT["unc"] / N, COUNT["sca"] / N


def _sd(total, total_sq):
    """Standard error of a per-history mean from the sums of the counts and of their squares."""
    m = total / N
    return math.sqrt(max(total_sq / N - m * m, 0.0) / max(N - 1, 1))


vol = (X1 - X0) / NX * DY * (2.0 * ZW / NZ)
mean = MAP / N
sd = np.sqrt(np.maximum(MAP2 / N - mean ** 2, 0.0) / max(N - 1, 1))
pm = PATH[0] / N
psd = math.sqrt(max(PATH[1] / N - pm ** 2, 0.0) / max(N - 1, 1))
json.dump({"uncollided": u, "scattered": s, "uncollided_sd": _sd(COUNT["unc"], COUNT["unc2"]),
           "scattered_sd": _sd(COUNT["sca"], COUNT["sca2"]), "particles": N, "particle": PART,
           "uncollided_only": FIRST_ONLY, "steps_per_history": STEPS[0] / N,
           "timing_s": {"initialise": _t1 - _t0, "transport": _t2 - _t1},
           "path_cm": pm, "path_cm_sd": psd, "layers_x": XS.tolist(),
           "map": {"x": np.linspace(X0, X1, NX + 1).tolist(), "z": np.linspace(-ZW, ZW, NZ + 1).tolist(),
                   "mean": (mean / vol).tolist(), "sd": (sd / vol).tolist(), "dy": DY},
           "tracks": [TRACKS[k] for k in sorted(TRACKS)], "tracks_n": len({k[0] for k in TRACKS})},
          open(sys.argv[2], "w"))
print("done", COUNT)
