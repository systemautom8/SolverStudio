"""Linear structural studies: static, frequency, buckling, steady thermal.

Units inside the solvers: mm, N, MPa (N/mm^2), tonne/mm^3, s  ->  frequencies in Hz.
GUI/material library units: E in GPa, density in kg/m^3 (converted here).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

STUDY_TYPES = {
    "static": "Static",
    "frequency": "Frequency",
    "dynamic": "Dynamics over time (linear transient response)",
    "buckling": "Buckling",
    "thermal": "Thermal (steady state)",
    "nonlinear": "Nonlinear (plasticity / large deflection)",
    "fatigue": "Fatigue (stress-life, constant or variable amplitude)",
    "acoustic": "Acoustic modes (air volume)",
    "acoustic_harm": "Acoustic response (driven, frequency sweep)",
    "contact": "Contact between parts (static, frictionless or Coulomb friction)",
    "thermal_stress": "Coupled: thermal -> stress (thermal expansion)",
    "piezo": "Piezoelectric / pyroelectric (static)",
    "em_cavity": "RF cavity resonances (metal-walled volume)",
    "electric": "Electric field / current (DC conduction, electrostatics)",
    "creep": "Creep over time (Norton, load held at a high temperature)",
    "harmonic": "Harmonic response (frequency sweep, modal damping; random vibration)",
    "shock": "Response spectrum (shock: base acceleration spectrum, SRSS / CQC)",
    "vibroacoustic": "Vibro-acoustics (sound coupled to structure: coupled modes, frequency sweep, radiation)",
    "fullwave": "Full-wave electromagnetics (S-parameters, resonances, far field, RCS)",
    "composite_damage": "Composite damage (progressive ply failure: first-ply and ultimate load)",
    "manufacturing": "Manufacturing (casting solidification, welding, additive manufacturing, sheet-forming springback)",
}
STUDY_TYPES["mag3d"] = "Magnetostatics on any CAD shape (3-D, with air: magnets, coils, iron)"   # B10
STUDY_TYPES["shell"] = "Shells: thin parts (sheet metal, walls) - static, frequency, buckling"    # P1
ELECTRIC = {"voltage": "Voltage (V)", "current": "Current into the face (A) / charge (C, electrostatics)"}
EPS0 = 8.8541878128e-12
MU0 = 1.25663706212e-6
FIXTURES = {"fixed": "Fixed geometry", "hinge": "Hinge (positions held, free to rotate; shells)",
            "roller": "Roller/Slider (normal fixed)", "fix_x": "Fixed X",
            "fix_y": "Fixed Y", "fix_z": "Fixed Z", "open": "Open (pressure release, p = 0)",
            "absorbing": "Anechoic (absorbs plane waves, rho c)",
            "radiation": "Open space (radiation boundary, outgoing spherical waves)"}
ACOUSTIC_LOADS = {"velocity": "Vibrating face (normal velocity amplitude, m/s, into the fluid)"}
LOADS = {"force": "Force (total, N)", "pressure": "Pressure (MPa, into the face)", "gravity": "Gravity (m/s²)"}
THERMAL = {"temperature": "Temperature (°C)", "heat_flux": "Heat power (W, into the face)",
           "convection": "Convection (h W/m²K, ambient °C)"}


@dataclass
class Fixture:
    kind: str
    faces: list
    name: str = ""


@dataclass
class Load:
    kind: str
    faces: list
    value: float
    direction: list = field(default_factory=lambda: [0.0, 0.0, -1.0])
    name: str = ""
    value2: float = 0.0          # convection: ambient temperature


@dataclass
class StructStudy:
    name: str = "Static 1"
    type: str = "static"
    material: dict = field(default_factory=dict)        # core.materials.Material dict (E GPa, density kg/m3)
    conductivity: float = 50.0                           # W/m K (thermal)
    fixtures: list = field(default_factory=list)
    loads: list = field(default_factory=list)
    mesh_size: float = 0.0                               # mm, 0 = automatic
    # mesher as SOLIDWORKS: "blended" (curvature-based, sizes kept within [min, max]; the default), "curvature"
    # (the elements-per-circle rule wins over the minimum size) or "standard" (one global size)
    mesher: str = "blended"
    mesh_min: float = 0.0                                # minimum element size, mm; 0 = 0.4 x the maximum
    mesh_circle: int = 12                                # min number of elements in a circle (curved faces)
    quadratic: bool = True
    element: str = "tet"                                 # "tet" (4 / 10-node) or "hex" (27-node bricks)
    # adaptive refinement (static / fatigue, tetrahedra): mesh_size is the starting size (structural/adapt.py)
    adaptive: bool = False
    adapt_target: float = 5.0                            # % estimated stress error (energy norm)
    adapt_passes: int = 4                                # most remeshes
    n_modes: int = 6
    n_buckling: int = 3
    # nonlinear
    plastic: bool = True                                 # bilinear elastic-plastic, isotropic hardening
    yield_mpa: float = 0.0                               # 0 = take from the material
    tangent_mpa: float = 0.0                             # post-yield slope of the true stress-strain curve
    nlgeom: bool = False                                 # large deflection / rotation
    increments: int = 20
    # rubber-like material (nonlinear study): {} = off, else {"model": "neo_hookean" | "mooney_rivlin",
    # "C10", "C01" (MPa), "D1" (1/MPa)} with the strain energy
    #   W = C10 (I1bar - 3) + C01 (I2bar - 3) + (J - 1)^2 / D1
    # (initial shear modulus 2 (C10 + C01), initial bulk modulus 2 / D1). Large deflection is always on.
    hyper: dict = field(default_factory=dict)
    # fatigue
    load_ratio: float = -1.0                             # R = min/max load
    cycles: float = 1e6                                  # design life (cycles)
    # S-N line: {} = estimated from the material; {"family", "material", "uts"} = estimated for the kind of metal the
    # user chose; {"N1", "S1", "N2", "S2", "endurance", "material", "uts"} = the user's points and what they are for
    sn_custom: dict = field(default_factory=dict)
    fat_surface: str = "machined"                        # surface of a steel part, for the estimate (fatigue.SURFACES)
    fat_small: str = "elementary"                        # cycles below the endurance limit (fatigue.SMALL)
    fat_dsum: float = 0.3                                # Miner's sum at which a load history breaks the part
    fat_method: str = "goodman"                          # mean-stress correction (fatigue.METHODS)
    fat_history: list = field(default_factory=list)      # variable amplitude: load multipliers of one repeating
    #                                                      block (empty = constant amplitude with load_ratio);
    #                                                      `cycles` is then the design life in blocks
    # acoustics (the solid is the air/fluid volume; fixtures of kind "open" = pressure release faces)
    sound_speed: float = 343.0                           # m/s
    fluid_density: float = 1.204                         # kg/m^3
    # acoustic response: frequency sweep and probe point (mm)
    f_start: float = 100.0
    f_end: float = 1000.0
    n_freq: int = 10
    probe: list = field(default_factory=lambda: [0.0, 0.0, 0.0])
    # RF cavity (the solid is the inside of a perfectly conducting cavity)
    eps_r: float = 1.0
    mu_r: float = 1.0
    # composites: orthotropic part (empty = isotropic material). Keys: E1..G23 (GPa), dir1, dir2; optional
    # strengths Xt Xc Yt Yc S12 S23 (MPa) and "criterion" for the first-failure check (composite_failure.py)
    ortho: dict = field(default_factory=dict)
    # fracture (static study): crack in a symmetry plane, {"faces": [crack faces], "ligament": [faces], "radius": mm
    # (0 = automatic), "state": "plane_strain" | "plane_stress"}; or an embedded penny / elliptical crack given by its
    # size, {"model": "embedded", "plane", "center", "dir", "c", "a", ...}; or a full-model crack that may turn,
    # {"model": "full", ...} - see structural/fracture.py and crack_path.py
    crack: dict = field(default_factory=dict)
    # two-way coupling with a Flow study (static study with a pressure-field load): {"flow_project": .flow file,
    # "iterations", "relax", "tol", "match_mm", "rho"} - see structural/fsi.py
    fsi: dict = field(default_factory=dict)
    # electric: "dc" (sigma, S/m) or "electrostatic" (relative permittivity eps_r of the part)
    elec_mode: str = "dc"                                # "dc" | "electrostatic" | "magnetic" (circuit)
    mu_part: float = 2000.0
    # contact between parts: pairs {"slave": [faces], "master": [faces]}, Coulomb friction (0 = frictionless),
    # optional material per body {"<body tag>": material dict} (bodies not listed use `material`)
    # shells (P1, modules/shells/study.py): {"faces", "t", "ref", "analysis", "n_modes"}
    shell: dict = field(default_factory=dict)
    # fingerprint of the CAD faces the study was set up on (modules/cadmap.py) with the file's hash: a changed file
    # is remapped face by face when it is loaded (P3)
    geo_sig: dict = field(default_factory=dict)
    contact_pairs: list = field(default_factory=list)
    friction: float = 0.0
    body_materials: dict = field(default_factory=dict)
    increments_contact: int = 5
    # thermal expansion (coupled thermal -> stress): CTE (1/K), stress-free temperature (degC) and the nodal
    # temperature field (degC, mesh node order) handed from the thermal stage to the static stage
    # connections of an assembly: one entry per interface (shared face of two parts), type bonded | contact | free |
    # resistance (thermal: a contact resistance "resistance" in m^2 K/W - SOLIDWORKS' distributed thermal resistance)
    connections: list = field(default_factory=list)       # {"face", "a", "b", "type"[, "resistance"]}
    # thermal contact resistances handed to the solvers (filled by effective_study from the connections):
    # [{"a": [faces], "b": [faces], "h": conductance W/(mm^2 K)}] - the two sides of a split interface
    tcr: list = field(default_factory=list)
    # piezoelectric / pyroelectric: constants (structural.piezo.PRESETS keys), poling direction, uniform
    # temperature change (pyroelectric charge + thermal strain); piezo_t = tensors handed to the solvers
    # transient thermal: temperature over time from a uniform initial temperature (backward Euler in every solver)
    transient: bool = False
    t_end: float = 60.0                                  # s
    n_steps: int = 100
    t_init: float = 20.0                                 # degC
    cp: float = 460.0                                    # specific heat J/(kg K)
    # transient thermal with melting / solidification: latent heat released or taken between the solidus and the
    # liquidus of each body's material (enthalpy method); the liquid fraction is computed, not inferred
    phase_change: bool = False
    pc_interval: float = 1.0                             # K: narrowest melting range (pure metals, polymer Tm)
    # dynamics over time: implicit Newmark (average acceleration, no numerical damping) from rest; every load is
    # multiplied by one time function. Uses t_end and n_steps above.
    dyn_func: str = "step"                               # step | ramp | pulse | harmonic
    dyn_t1: float = 0.001                                # s: rise time (ramp) or duration (half-sine pulse)
    dyn_freq: float = 100.0                              # Hz (harmonic)
    damp_alpha: float = 0.0                              # Rayleigh damping C = alpha M + beta K (1/s)
    damp_beta: float = 0.0                               # (s)
    dyn_probe: list | None = None                        # history point (mm); None = node farthest from the fixtures
    # harmonic response (steady state under loads that vary as sin(2 pi f t), modal superposition with modal damping;
    # structural/harmonic.py): the External Loads are the amplitudes, the sweep is f_start .. f_end with n_freq points
    # (the fields of the acoustic response, plus every natural frequency inside), dyn_probe is the response point
    harm_zeta: float = 0.02                              # modal damping ratio, the same in every mode (default 2 %
    #                                                      as NAFEMS 5H / 5R, docs/research_closeout_structural.md 1.1, 2.1)
    harm_modes: int = 0                                  # modes used; 0 = automatic (harmonic.auto_modes)
    # random vibration (optional): one-sided PSD of the load factor, [[f Hz, S 1/Hz], ...] (log-log between points);
    # the loads above are multiplied by a stationary random factor with this spectrum, fully correlated, so the force
    # PSD is (load)^2 x S. [] = no random analysis
    harm_psd: list = field(default_factory=list)
    # response spectrum (shock, structural/spectrum.py): the fixtures are the base, shaken along rs_dir (or along X, Y
    # and Z with the same spectrum, combined by SRSS, rs_three) with the acceleration spectrum rs_table [[f Hz, Sa], ...]
    # (log-log between points) in rs_unit ("g" | "ms2") for the damping ratio rs_zeta; modes combined by rs_comb
    # ("srss" | "cqc"); rs_modes 0 = every mode up to the spectrum's last frequency; rs_missing: missing-mass term
    rs_table: list = field(default_factory=list)
    rs_unit: str = "g"
    rs_dir: list = field(default_factory=lambda: [0.0, 1.0, 0.0])
    rs_three: bool = False
    rs_zeta: float = 0.05
    rs_comb: str = "cqc"
    rs_modes: int = 0
    rs_missing: bool = False
    # creep: the loads are applied at t = 0 and held; Norton creep rate A q^n t^m (q = von Mises stress in MPa,
    # time in hours, A at the study's temperature); creep_src says where the constants came from
    creep_A: float = 0.0                                 # 1/h per MPa^n
    creep_n: float = 5.0
    creep_m: float = 0.0                                 # time hardening exponent (0 = steady creep)
    creep_hours: float = 1000.0
    creep_T: float = 550.0                               # degC, the temperature the constants are for
    creep_E: float = 0.0                                 # GPa, Young's modulus at creep_T; 0 = the material's (room temp.)
    creep_src: str = ""
    # frequency study with the loads' stress-stiffening included (coupled static -> frequency)
    prestress: bool = False
    piezo: dict = field(default_factory=dict)
    pz_dir: list = field(default_factory=lambda: [0.0, 0.0, 1.0])
    pz_dT: float = 0.0
    piezo_t: dict = field(default_factory=dict)
    alpha: float = 1.2e-5
    t_ref: float = 20.0
    temp_field: list = field(default_factory=list)
    heat_source: list = field(default_factory=list)      # nodal volumetric heat source W/mm^3 (Joule heating)
    # pressure field (flow -> structure): source description and the nodal values (MPa) on the solve mesh
    pfield_src: dict = field(default_factory=dict)
    pfield: list = field(default_factory=list)
    t_uniform: float = 120.0                             # uniform part temperature when no thermal loads are given                              # relative permeability of the core (magnetic circuit)
    sigma: float = 5.8e7
    # two-way coupled electric current + heat + structure (thermal_stress studies; structural/multiphysics.py):
    # {"on": True | False | absent = on when a property depends on temperature, "iterations", "tol", "relax",
    #  "rho_beta" (1/K: resistivity 1/sigma x (1 + rho_beta (T - t0))), "t0" (degC, where sigma and k are given),
    #  "k_beta" (1/K: k (1 + k_beta (T - t0))), "E_table" [[degC, GPa]], "alpha_table" [[degC, 1/K]] (instantaneous),
    #  "deform" (the deformed shape fed back to the current and heat solves)}
    coupling: dict = field(default_factory=dict)
    # vibro-acoustics (structural/vibroacoustic.py): {"fluid_bodies": [body tags] (None = by name), "plates":
    # [{"faces", "thickness" mm, "edge" simply | clamped, "refine"}], "center" (radiation centre, mm), "dir_radius"
    # (directivity ring, mm; 0 = none), "dir_axis", "dir_ref", "dir_span", "dir_step" (deg), "modes"}
    vibro: dict = field(default_factory=dict)
    # full-wave electromagnetics (modules/fullwave/fullwave.py DEFAULTS): mode, body kinds, face kinds, ports, plane
    # wave, frequency sweep, resonances, elements per wavelength, air margin
    fw: dict = field(default_factory=dict)
    # composite damage (structural/composite_damage.py DEFAULTS): {"method" discount | cdm, "criterion" hashin |
    # puck, "control" load | disp | coupon, "x_max", "steps", "lc" mm, fracture energies "Gft" "Gfc" "Gmt" "Gmc"
    # N/mm, Hashin "alpha" "ST", Puck "p_pl_t" "p_pl_c", coupon "N" [Nx, Ny, Nxy] N/mm, "coupon_ctrl"}
    damage: dict = field(default_factory=dict)
    # manufacturing (modules/manufacturing/process.py DEFAULTS): process, casting / welding / additive settings
    mfg: dict = field(default_factory=dict)
    # 3-D magnetostatics (modules/mag3d/mag3d.py DEFAULTS): body kinds (air, linear, B-H curve, magnet, coil), the
    # applied field, probes, forces, mesh size and air sphere (B10)
    mag3d: dict = field(default_factory=dict)


# ---------------------------------------------------------------- common result
@dataclass
class StructResult:
    solver: str
    nodes: np.ndarray                     # (N,3) mm, the mesh the solver used (corner + mid nodes)
    disp: np.ndarray | None = None        # (N,3) mm
    vm: np.ndarray | None = None          # (N,) MPa nodal von Mises (solver's own recovery when given)
    peeq: np.ndarray | None = None        # (N,) equivalent plastic strain (nonlinear)
    ceeq: np.ndarray | None = None        # (N,) equivalent creep strain (creep)
    vm0: np.ndarray | None = None         # (N,) MPa von Mises stress as the loads go on, before any creep (creep)
    fidx: np.ndarray | None = None        # (N,) composite failure index 1 / strength ratio (static, orthotropic)
    fracture: dict | None = None          # crack results (structural/fracture.evaluate): J, K_I along the front
    reaction: np.ndarray | None = None    # (3,) N, sum of reactions at fixtures
    freqs: list | None = None             # Hz
    modes: list | None = None             # list of (N,3) normalised shapes
    factors: list | None = None           # buckling load factors
    temp: np.ndarray | None = None        # (N,) degC
    pprobe: list | None = None            # acoustic response: |p| at the probe per frequency (Pa amplitude)
    charges: list | None = None           # piezo: charge on each voltage electrode (C), in load order
    frames: np.ndarray | None = None      # transient: (n_frames, N) field history
    times: list | None = None             # transient: time of each frame (s)
    liquid: np.ndarray | None = None      # phase change: (N,) liquid fraction 0..1 at the end
    liquid_frames: np.ndarray | None = None   # phase change: (n_frames, N) liquid fraction with `frames`
    hist_t: list | None = None            # dynamics: time of every step (s)
    hist_u: np.ndarray | None = None      # dynamics: (n_steps + 1, 3) displacement of the probe node (mm)
    volt: np.ndarray | None = None        # Joule chain: electric potential (V) per node
    joule_w: float | None = None          # Joule chain: integrated heat source (W)
    current_a: float | None = None        # Joule chain: current through the voltage faces (A)
    heat: float | None = None             # W through the temperature faces (sum)
    # two-way coupled study (structural/multiphysics.py): {"converged", "iterations", "history" [[iteration or step,
    # residual(, iterations of the step)]], "measure" (what the residual is), "message", "transient"}
    coupling: dict | None = None
    # harmonic response (structural/harmonic.py RESULT_KEYS): sweep h_f (Hz), complex probe displacement h_u (n, 3),
    # h_peak [f, amplitude], complex field at the peak h_field (N, 3), h_probe; random: psd_f, psd_u (mm^2/Hz),
    # psd_rms (mm), psd_peak [f, PSD]. disp is then the real field at the worst phase, vm its von Mises stress.
    harm: dict | None = None
    # response spectrum (structural/spectrum.py): the solver's own modal data (rs_f, rs_gam (n, 3), rs_meff (n, 3),
    # rs_mtot, rs_react (n, 3)) and, after spectrum.finish, the spectrum values rs_sa, the peak modal coordinates rs_q,
    # the effective mass captured rs_frac; disp / vm / reaction are then the combined results
    shock: dict | None = None
    vibro: dict | None = None             # vibro-acoustics: the sweep and coupled modes (vibroacoustic.RESULT_KEYS)
    # full-wave study (modules/fullwave/fullwave.evaluate): S-parameters, resonances and Q, far field, RCS, fields
    fw: dict | None = None
    cdamage: dict | None = None           # composite damage: load-displacement curve, first-ply / ultimate, damage
    # manufacturing study (modules/manufacturing/process.run): solidification times, peak temperatures, cooling
    # curves, fusion zone, residual stress / distortion stage
    mfg: dict | None = None
    mag: dict | None = None               # 3-D magnetostatics (modules/mag3d/mag3d.evaluate): B, H, forces, energy
    # pressure from a Flow study (pfield.state): "level" ok | bad | open | unconverged, "why" and "lines" (sentences for
    # the user), "files" it was read from. The solvers share that pressure: their agreement says nothing about it
    flow: dict | None = None
    notes: list = field(default_factory=list)
    seconds: float = 0.0


DYN_FUNCS = {"step": "Step: applied suddenly at t = 0, then held",
             "ramp": "Ramp: rises linearly over the rise time, then held",
             "pulse": "Half-sine pulse: one bump of the given duration, then zero",
             "harmonic": "Harmonic: sine at the given frequency"}


def dyn_times(study):
    """Step times 0 .. t_end (n_steps + 1 values)."""
    return np.linspace(0.0, float(study.t_end), max(int(study.n_steps), 1) + 1)


def dyn_amplitude(study, t):
    """Load multiplier g(t) of the dynamics study."""
    t = np.asarray(t, float)
    f = study.dyn_func
    if f == "ramp":
        return np.clip(t / max(study.dyn_t1, 1e-30), 0.0, 1.0)
    if f == "pulse":
        return np.where(t < study.dyn_t1, np.sin(np.pi * t / max(study.dyn_t1, 1e-30)), 0.0)
    if f == "harmonic":
        return np.sin(2 * np.pi * study.dyn_freq * t)
    return np.ones_like(t)


def dyn_probe_node(study, mesh):
    """Index of the mesh node whose displacement history is recorded: the corner node nearest to dyn_probe, or
    (default) the corner node farthest from the centroid of the fixed faces. Same node in every solver."""
    P = np.asarray(mesh.nodes)
    cells = mesh.hexes[:, :8] if getattr(mesh, "is_hex", False) else mesh.tets[:, :4]
    corner = np.unique(cells)
    if study.dyn_probe:
        return int(corner[np.argmin(np.linalg.norm(P[corner] - np.asarray(study.dyn_probe, float), axis=1))])
    faces = [f for fx in study.fixtures for f in fx.faces]
    c = P[np.unique(mesh.face_tris(faces))].mean(0) if faces else P.mean(0)
    return int(corner[np.argmax(np.linalg.norm(P[corner] - c, axis=1))])


def plastic_params(study, E):
    """(yield MPa, tangent modulus Et MPa, plastic hardening modulus H = E Et / (E - Et))."""
    m = study.material
    sy = study.yield_mpa or m.get("yield_mpa", 0.0)
    et = study.tangent_mpa
    if not et:
        # straight line from yield to the true UTS at the uniform elongation
        eu = max(m.get("eps_u", 0.1), 0.01)
        su = m.get("uts_mpa", sy) * np.exp(eu)
        et = max((su - sy) / max(eu - sy / E, 1e-3), 0.0)
    return sy, et, E * et / (E - et)


HYPER_MODELS = {"neo_hookean": "Neo-Hookean", "mooney_rivlin": "Mooney-Rivlin"}


def hyper_defaults(material):
    """Constants that reproduce the material's small-strain E and nu: C10 = mu / 2, C01 = 0, D1 = 2 / K."""
    E, nu = material["E"] * 1000.0, min(material["nu"], 0.4995)
    return {"model": "neo_hookean", "C10": E / (4 * (1 + nu)), "C01": 0.0, "D1": 6 * (1 - 2 * nu) / E}


def hyper_params(study):
    """(C10, C01, D1) of a rubber-like study in MPa and 1/MPa; C01 = 0 for neo-Hookean."""
    h = study.hyper
    c01 = float(h.get("C01", 0.0)) if h.get("model") == "mooney_rivlin" else 0.0
    c10, d1 = float(h["C10"]), float(h["D1"])
    if c10 + c01 <= 0 or d1 <= 0:
        raise ValueError("Rubber-like material: C10 + C01 and D1 must be positive.")
    return c10, c01, d1


def hyper_energy(c10, c01, d1, l1, l2, l3):
    """Strain energy density (MPa) at principal stretches - the definition both solvers implement."""
    J = l1 * l2 * l3
    i1 = l1 ** 2 + l2 ** 2 + l3 ** 2
    i2 = (l1 * l2) ** 2 + (l2 * l3) ** 2 + (l3 * l1) ** 2
    return c10 * (J ** (-2 / 3) * i1 - 3) + c01 * (J ** (-4 / 3) * i2 - 3) + (J - 1) ** 2 / d1


C0_MM = 299792458.0e3          # speed of light, mm/s


def em_shift(nodes, eps_r=1.0, mu_r=1.0):
    """k^2 target (1/mm^2) for the eigen solvers: 0.7 x the lowest mode of the bounding box (TE101 of the
    two largest dimensions) - keeps shift-invert away from the huge null space of gradient fields."""
    L = np.sort(nodes.max(0) - nodes.min(0))[::-1]
    # the eigenvalue is k0^2 = k^2 / (eps_r mu_r): a filled cavity resonates lower by sqrt(eps_r mu_r)
    return 0.7 * np.pi ** 2 * (1 / L[0] ** 2 + 1 / L[1] ** 2) / (float(eps_r) * float(mu_r))


def mm_units(material: dict):
    """(E MPa, nu, rho t/mm^3)"""
    return material["E"] * 1000.0, material["nu"], material["density"] * 1e-12


def key_outputs(study: StructStudy, r: StructResult) -> dict:
    """The numbers compared between solvers (name -> value)."""
    out = {}
    if study.type == "fullwave":
        from ..fullwave import fullwave as _fw
        return _fw.key_outputs(study, r)
    if study.type == "manufacturing":
        from ..manufacturing import process as _mfg
        return _mfg.key_outputs(study, r)
    if study.type == "mag3d":
        from ..mag3d import mag3d as _m3
        return _m3.key_outputs(study, r)
    if study.type == "shell":
        from ..shells import study as _sh
        return _sh.key_outputs(study, r)
    if study.type == "creep" and r.disp is not None:
        out["max displacement at the end (mm)"] = float(np.linalg.norm(r.disp, axis=1).max())
        if r.vm is not None:
            out["max von Mises stress at the end (MPa)"] = float(np.max(r.vm))
        if r.ceeq is not None:
            out["max creep strain at the end"] = float(np.max(r.ceeq))
    if study.type == "nonlinear" and r.disp is not None:
        out["max displacement (mm)"] = float(np.linalg.norm(r.disp, axis=1).max())
        if r.reaction is not None:
            out["reaction force (N)"] = float(np.linalg.norm(r.reaction))
        if r.peeq is not None and study.plastic and not study.hyper:
            out["max plastic strain"] = float(np.max(r.peeq))
    if study.type == "fatigue" and r.vm is not None:
        from .fatigue import outputs as fatigue_outputs
        out.update(fatigue_outputs(study, r.vm))
    if study.type == "piezo" and r.disp is not None:
        out["max displacement (mm)"] = float(np.linalg.norm(r.disp, axis=1).max())
        vs = [l.value for l in study.loads if l.kind == "voltage"]
        if r.temp is not None and vs and max(vs) > min(vs):       # shorted electrodes: the range is round-off
            out["potential range (V)"] = float(np.max(r.temp) - np.min(r.temp))
        for i, q in enumerate(r.charges or []):
            out[f"charge on electrode {i + 1} (nC)"] = float(q) * 1e9
    if study.type == "thermal_stress" and r.disp is not None:
        out["max displacement (mm)"] = float(np.linalg.norm(r.disp, axis=1).max())
        if r.temp is not None:
            out["max temperature (°C)"] = float(r.temp.max())
            out["min temperature (°C)"] = float(r.temp.min())
        if r.joule_w is not None:
            out["Joule heating power (W)"] = float(r.joule_w)
        if r.current_a is not None:
            out["current (A)"] = float(r.current_a)
        if r.volt is not None and any(l.kind == "current" for l in study.loads):
            # driven by a current: the voltage it needs follows the (heated) resistance
            out["voltage across the part (V)"] = float(np.max(r.volt) - np.min(r.volt))
        if r.coupling and r.coupling.get("transient") and r.frames is not None and len(r.frames) > 2 and r.times:
            mid = len(r.frames) // 2
            out[f"max temperature at t = {r.times[mid]:g} s (°C)"] = float(np.max(r.frames[mid]))
        # (the net reaction of a self-equilibrated thermal state is ~0: comparing it would compare round-off)
        if r.reaction is not None and any(l.kind in MECH_LOADS for l in study.loads):  # (2026-12-25: flow pressure too)
            out["reaction force (N)"] = float(np.linalg.norm(r.reaction))
    if study.type == "contact" and r.disp is not None:
        out["max displacement (mm)"] = float(np.linalg.norm(r.disp, axis=1).max())
        if r.reaction is not None:
            out["reaction force (N)"] = float(np.linalg.norm(r.reaction))
    if study.type == "static" and r.fidx is not None:
        out["composite strength ratio (load factor at first failure)"] = float(1.0 / np.max(r.fidx))
    if study.type == "static" and r.fracture and r.fracture.get("full"):
        # full-model crack (structural/crack_path.py): K at every tip at the start, and the growth end values
        g = r.fracture["full"]
        msqm = 1.0 / np.sqrt(1000.0)
        for i, k in enumerate(g["steps"][0]["K"]):
            out[f"K_I at crack tip {i + 1} (MPa sqrt(m))"] = float(k["KI"]) * msqm
            out[f"|K_II| at crack tip {i + 1} (MPa sqrt(m))"] = abs(float(k["KII"])) * msqm
        if len(g["steps"]) > 1:
            lead = int(g.get("lead", 0))
            out["equivalent K of the leading tip at the last step (MPa sqrt(m))"] = \
                float(g["steps"][-1]["K"][lead]["Keq"]) * msqm
            if g.get("cycles"):
                out["crack growth cycles over the computed path"] = float(g["cycles"][-1])
    elif study.type == "static" and r.fracture:
        out["J-integral, mean along the crack front (N/mm)"] = float(r.fracture["J_mean"])
        out["stress intensity factor K_I, largest along the front (MPa sqrt(m))"] = float(r.fracture["K_max"])
        if (study.crack or {}).get("model") == "embedded" and r.fracture.get("K_min") is not None:
            # an elliptical crack: the other end of the K curve (the major-axis end) is a design value too
            out["stress intensity factor K_I, smallest along the front (MPa sqrt(m))"] = float(r.fracture["K_min"])
        g = r.fracture.get("growth")
        if g:
            out["K_I at the last computed crack length (MPa sqrt(m))"] = float(g["K"][-1])
            if g["cycles"] is not None:
                out["crack growth cycles" + (" to the fracture toughness" if g["reason"] == "toughness" else
                                             " over the computed growth")] = float(g["cycles"][-1])
    if study.type in ("static", "fatigue") and r.disp is not None:
        out["max displacement (mm)"] = float(np.linalg.norm(r.disp, axis=1).max())
        if r.reaction is not None:
            # a self-balanced load (internal pressure, equal and opposite forces) has no net reaction: the solvers
            # then return round-off, which must not be compared (solvers.load_scale)
            scale = getattr(r, "load_scale", None)
            if scale is None or float(np.linalg.norm(r.reaction)) > 1e-3 * scale:
                out["reaction force (N)"] = float(np.linalg.norm(r.reaction))
    if study.type == "dynamic" and r.hist_u is not None:
        h = np.linalg.norm(np.asarray(r.hist_u), axis=1)
        out["peak displacement at the probe (mm)"] = float(h.max())
        out["RMS displacement at the probe (mm)"] = float(np.sqrt(np.mean(h ** 2)))
    if study.type == "harmonic" and r.harm and r.harm.get("h_peak") is not None:
        # each solver's own peak of the probe's displacement amplitude (largest |u(t)| over a cycle) and its frequency;
        # the stress is that of the real field at the worst phase (structural/harmonic.finish)
        fpk, apk = (float(x) for x in np.ravel(r.harm["h_peak"])[:2])
        out["peak displacement amplitude at the probe (mm)"] = apk
        out["frequency of the peak (Hz)"] = fpk
        if r.vm is not None:
            out["max von Mises stress at the peak, worst phase (MPa)"] = float(np.max(r.vm))
        if r.harm.get("psd_rms") is not None:
            out["RMS displacement at the probe, random (mm)"] = float(np.ravel(r.harm["psd_rms"])[0])
            out["peak response PSD at the probe (mm²/Hz)"] = float(np.ravel(r.harm["psd_peak"])[1])
    if study.type == "shock" and r.shock and r.disp is not None:
        # each solver's own modes and participation factors, combined the same way (structural/spectrum.finish)
        out["max displacement, combined (mm)"] = float(np.linalg.norm(r.disp, axis=1).max())
        if r.vm is not None:
            out["max von Mises stress of the combined components (MPa)"] = float(np.max(r.vm))
        if r.reaction is not None:
            out["base reaction, combined (N)"] = float(np.linalg.norm(r.reaction))
        fr = np.ravel(r.shock.get("rs_frac", []))
        lab = ["X", "Y", "Z"] if len(fr) == 3 else [""]
        for k, x in enumerate(fr):
            # compared where the modes carry a real share: a direction the modes hardly move in (the axial direction
            # of a slender part, 1e-9 %) is round-off in every solver (its own relative spread would be meaningless)
            if 100.0 * float(x) >= 5.0:
                out["effective mass captured" + (f", {lab[k]}" if lab[k] else "") + " (%)"] = 100.0 * float(x)
        if r.freqs:
            out["mode 1 (Hz)"] = float(r.freqs[0])
    if study.type in ("frequency", "acoustic", "em_cavity") and r.freqs:
        for i, f in enumerate(r.freqs):
            out[f"mode {i + 1} (Hz)"] = float(f)
    if study.type == "buckling" and r.factors:
        for i, f in enumerate(r.factors):
            out[f"buckling factor {i + 1}"] = float(f)
    if study.type == "vibroacoustic":
        from .vibroacoustic import key_outputs as _va_keys
        out.update(_va_keys(study, r))
    if study.type == "composite_damage":
        from .composite_damage import key_outputs as _cd_keys
        out.update(_cd_keys(study, r))
    if study.type == "acoustic_harm" and r.pprobe is not None:
        for f, p in zip(r.freqs, r.pprobe):
            out[f"|p| at probe, {f:g} Hz (Pa)"] = float(p)
    if study.type == "electric" and r.temp is not None:
        vs = [l.value for l in study.loads if l.kind == "voltage"]
        out["max potential (V)"] = float(r.temp.max())
        out["min potential (V)"] = float(r.temp.min())
        if r.heat is not None:
            if study.elec_mode == "dc":
                out["current (A)"] = float(r.heat)
                if len(vs) >= 2 and r.heat > 0:
                    out["resistance (ohm)"] = float((max(vs) - min(vs)) / r.heat)
            elif study.elec_mode == "magnetic":
                phi = float(r.heat) * MU0                # Wb (the solvers ran with k = mu_r, potential = MMF in A)
                out["magnetic flux (Wb)"] = phi
                if len(vs) >= 2 and phi > 0:
                    out["reluctance (A/Wb)"] = (max(vs) - min(vs)) / phi
            else:
                q = float(r.heat) * EPS0
                out["charge (C)"] = q
                if len(vs) >= 2 and max(vs) > min(vs):
                    out["capacitance (pF)"] = q / (max(vs) - min(vs)) * 1e12
    if study.type == "thermal" and study.transient and r.frames is not None and len(r.frames) > 2:
        mid = len(r.frames) // 2
        out[f"max temperature at t = {r.times[mid]:g} s (°C)"] = float(np.max(r.frames[mid]))
        out[f"min temperature at t = {r.times[mid]:g} s (°C)"] = float(np.min(r.frames[mid]))
        out[f"mean nodal temperature at t = {r.times[-1]:g} s (°C)"] = float(np.mean(r.frames[-1]))
    if study.type == "thermal" and r.temp is not None:
        out["max temperature (°C)"] = float(r.temp.max())
        out["min temperature (°C)"] = float(r.temp.min())
        if r.heat is not None:
            out["heat flow (W)"] = float(r.heat)
    if study.type == "thermal" and r.liquid_frames is not None and len(r.liquid_frames) > 2 and r.times:
        mid = len(r.liquid_frames) // 2                  # the melt itself, not only temperatures
        out[f"liquid fraction, mean over the nodes, at t = {r.times[mid]:g} s (%)"] = \
            100.0 * float(np.mean(r.liquid_frames[mid]))
        out[f"liquid fraction, mean over the nodes, at t = {r.times[-1]:g} s (%)"] = \
            100.0 * float(np.mean(r.liquid_frames[-1]))
    return out


def spl_ref(study) -> float:
    """Reference pressure of the sound pressure level: 20 uPa in a gas, 1 uPa in a liquid (underwater acoustics)."""
    return 1e-6 if float(getattr(study, "fluid_density", 1.2) or 1.2) > 100.0 else 20e-6


def spl_db(p_amp, p_ref=20e-6):
    """Sound pressure level of a harmonic pressure amplitude (Pa): 20 log10(p_rms / p_ref), p_ref 20 uPa in air."""
    return 20.0 * np.log10(np.maximum(np.asarray(p_amp, float) / np.sqrt(2.0), 1e-30) / p_ref)


def body_material(study, body):
    """Material dict of a body: its own (Parts > a body > Apply Material) or the study's."""
    return study.body_materials.get(str(int(body)), study.material)


# study types that solve with a different material per body (tetrahedra; the per-body solver paths and their
# benchmarks: tests/bench_multimaterial.py)
BODY_MATERIAL_TYPES = ("static", "fatigue", "frequency", "buckling", "thermal", "dynamic", "thermal_stress", "contact",
                       "vibroacoustic")
BODY_MATERIAL_TYPES = BODY_MATERIAL_TYPES + ("manufacturing",)       # casting + mould, plate + part (C5)


def has_body_materials(study):
    """True when at least one body has a material of its own that differs from the study's."""
    bm = getattr(study, "body_materials", None) or {}
    return any(m and m != study.material for m in bm.values())


def body_conductivity(study, mat):
    """Thermal conductivity W/(m K) of a body: the study's value for the study material (it may have been set by
    hand), else the material's own - 0 when that is unknown (the run is then refused: see unknown_thermal)."""
    if mat is study.material or mat == study.material:
        return float(study.conductivity)
    return float(mat.get("k_wmk") or 0.0)


def body_expansion(study, mat):
    """Thermal expansion coefficient 1/K of a body (as body_conductivity; 0 when unknown)."""
    if mat is study.material or mat == study.material:
        return float(study.alpha)
    return float(mat.get("alpha") or 0.0)


def body_cp(study, mat):
    """Specific heat J/(kg K) of a body: the study's value for the study material (set in Transient, from the
    material when it has one), else the material's own, else the study's value."""
    if mat is study.material or mat == study.material:
        return float(study.cp)
    return float(mat.get("cp") or 0.0) or float(study.cp)


def unknown_thermal(study):
    """[(body, material name, 'conductivity' | 'expansion')] of bodies whose own material lacks a value the study
    needs (thermal: conductivity; thermal stress: both)."""
    out = []
    if study.type not in ("thermal", "thermal_stress"):
        return out
    for b, m in (getattr(study, "body_materials", None) or {}).items():
        if not m or m == study.material:
            continue
        if not float(m.get("k_wmk") or 0):
            out.append((b, m.get("name", "?"), "conductivity"))
        if study.type == "thermal_stress" and not float(m.get("alpha") or 0):
            out.append((b, m.get("name", "?"), "expansion"))
    return out


def phase_data(study, mat):
    """(solidus degC, liquidus degC, latent heat J/kg, source) of a material for melting, or None when it does not
    melt (amorphous plastics and glass soften) or a value is missing. A range narrower than study.pc_interval is
    widened to it around its middle (a pure metal melts at one temperature; the enthalpy method needs a range)."""
    from ...core import materials as cm
    melt = cm.melting(mat)
    lat = cm.latent_heat(mat)
    if not melt or melt.get("solidus") is None or not lat:
        return None
    ts, tl = float(melt["solidus"]), float(melt["liquidus"])
    w = max(float(getattr(study, "pc_interval", 1.0) or 1.0), 1e-6)
    if tl - ts < w:
        mid = 0.5 * (ts + tl)
        ts, tl = mid - 0.5 * w, mid + 0.5 * w
    return ts, tl, float(lat[0]), f"{melt.get('src', '')}; latent heat {lat[1]}"


def unknown_phase(study, body_tags):
    """The bodies (of `body_tags`) whose material has no melting data: [(body tag, material name)]."""
    out = []
    for t in body_tags:
        m = body_material(study, int(t))
        if phase_data(study, m) is None:
            out.append((int(t), m.get("name", "?")))
    return out


def element_materials(study, mesh):
    """Per element (mesh.tets order): E (MPa), nu, rho (t/mm^3), k (W/(mm K)), alpha (1/K), dens (kg/m^3), cp
    (J/(kg K)) - each element from its body's material; with phase change also Ts, Tl (degC) and L (J/kg), NaN where
    the material does not melt."""
    tb = np.asarray(getattr(mesh, "tet_body", np.zeros(len(mesh.tets), int)))
    out = {k: np.empty(len(tb)) for k in ("E", "nu", "rho", "k", "alpha", "dens", "cp", "Ts", "Tl", "L")}
    for b in np.unique(tb):
        m = body_material(study, int(b))
        sel = tb == b
        E, nu, rho = mm_units(m)
        out["E"][sel], out["nu"][sel], out["rho"][sel] = E, nu, rho
        out["k"][sel] = body_conductivity(study, m) * 1e-3
        out["alpha"][sel] = body_expansion(study, m)
        out["dens"][sel] = float(m["density"])
        out["cp"][sel] = body_cp(study, m)
        pd = phase_data(study, m) if getattr(study, "phase_change", False) else None
        out["Ts"][sel], out["Tl"][sel], out["L"][sel] = (pd[0], pd[1], pd[2]) if pd else (np.nan, np.nan, np.nan)
    return out


MECH_LOADS = ("force", "pressure", "gravity", "pressure_field")
THERMAL_LOADS = ("temperature", "heat_flux", "convection")


CONNECTION_TYPES = {"bonded": "Bonded (parts move together)", "contact": "Contact (no penetration, can separate / slide)",
                    "free": "Free (no interaction, parts may pass through each other)"}
CONTACT_TYPES = ("static", "contact")       # the study types whose solvers take contact interfaces


def connection_types(study_type: str) -> dict:
    """The interactions a study type solves - as SOLIDWORKS offers them: contact only where it is solved (Static;
    Frequency, Buckling and Dynamics take Bonded and Free only); a thermal study's Free interface is Insulated;
    Manufacturing takes Bonded only."""
    if study_type in CONTACT_TYPES:
        return dict(CONNECTION_TYPES)
    if study_type == "thermal":
        return {"bonded": "Bonded (heat flows freely across)",
                "resistance": "Contact resistance (a temperature drop across it: resistance x heat flux)",
                "free": "Insulated (no heat flows across)"}
    if study_type == "manufacturing":
        # one mesh for all parts, joined wherever they touch: Free was offered here and taken as bonded without a word
        # (found 2026-12-25)
        return {"bonded": CONNECTION_TYPES["bonded"]}
    return {k: CONNECTION_TYPES[k] for k in ("bonded", "free")}


def sync_connections(study, interfaces):
    """Keep study.connections in step with the assembly's interfaces (new ones start as bonded, like SOLIDWORKS'
    global bonded contact; entries for interfaces that no longer exist are dropped)."""
    have = {int(c["face"]): c for c in study.connections}
    out = []
    for f, a, b in [[int(x) for x in row] for row in interfaces]:
        c = have.get(f) or {"face": f, "a": a, "b": b, "type": "bonded"}
        c.update(a=a, b=b)
        out.append(c)
    study.connections = out
    return out


def effective_study(study, geometry):
    """(study to solve, geometry to mesh) with the connections applied: interfaces that are not bonded are split in
    the mesh; contact interfaces become contact pairs and a static study is then solved by the contact solvers."""
    import copy
    from ...core.mesher import SPLIT_OFFSET
    if study.type == "manufacturing":         # casting-mould interfaces split when an interface coefficient is given
        from ..manufacturing import process as _mfg
        return _mfg.effective(study, geometry)
    split = [int(c["face"]) for c in study.connections if c.get("type") != "bonded"]
    if not study.connections:
        return study, geometry
    geo = dict(geometry, fragment=True, split_faces=split)
    res = [c for c in study.connections if c.get("type") == "resistance"]
    if res:
        if study.type != "thermal":
            raise ValueError("A contact resistance is a thermal connection: in this study type set it to Bonded or Free.")
        st = copy.deepcopy(study)
        # the two sides of the split interface; h = 1 / R'' (W/(m^2 K)) in W/(mm^2 K)
        st.tcr = [{"a": [int(c["face"])], "b": [int(c["face"]) + SPLIT_OFFSET],
                   "h": 1e-6 / float(c["resistance"])} for c in res]
        return st, geo
    contact = [c for c in study.connections if c.get("type") == "contact"]
    if not contact:
        return study, geo
    if study.type not in CONTACT_TYPES:
        # never solve another study type as a static contact problem (it would silently become one)
        raise ValueError(f"Contact connections are solved in Static studies only, not in a "
                         f"{STUDY_TYPES.get(study.type, study.type)} study: set them to Bonded or Free.")
    st = copy.deepcopy(study)
    st.type = "contact"
    st.quadratic = False
    st.contact_pairs = list(study.contact_pairs) + [{"slave": [int(c["face"]) + SPLIT_OFFSET], "master": [int(c["face"])]}
                                                    for c in contact]
    return st, geo

ELECTRIC_LOADS = ("voltage", "current")
