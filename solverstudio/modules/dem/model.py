"""Granular (DEM) study: spheres inside a container solid; faces marked as outlets stay open.

Units in the study: mm, kg/m^3, Pa, s. Engines run in SI (m).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, asdict

import numpy as np

# name: density kg/m3, E Pa (real), nu, restitution, friction (two particles of the material on each other). Every value
# with its source: docs/research_dem_materials.md. Until 2026-12-25 they had none, and friction was about twice (glass
# 0.3, plastic 0.4) to three times (steel 0.3) what has been measured.
MATERIALS = {
    "Glass beads": (2500, 63e9, 0.22, 0.97, 0.18),
    "Steel shot": (7800, 200e9, 0.3, 0.95, 0.10),
    "Dry sand (spherical approx.)": (2650, 70e9, 0.25, 0.75, 0.5),
    "Plastic pellets (PP)": (947, 1.5e9, 0.4, 0.87, 0.19),
    "Wheat / grain (spherical approx.)": (1300, 0.3e9, 0.4, 0.5, 0.47),
}
# what the window says about them
ABOUT = {
    "Glass beads": "Friction and restitution as measured on used 3 mm beads. New, clean beads slide more easily (0.05 "
                   "to 0.12).",
    "Steel shot": "Friction and restitution as measured on smooth 5 mm steel balls. Rusty or broken shot has more "
                  "friction.",
    "Dry sand (spherical approx.)": "Friction 0.5 is not measured: between two sand grains it is about 0.19. The "
                                    "higher value stands in for their rough shape. Compare with a test of your sand.",
    "Plastic pellets (PP)": "Friction and restitution as measured on smooth 4 mm polypropylene balls.",
    "Wheat / grain (spherical approx.)": "Friction as measured between wheat grains, restitution on a metal plate (0.6 "
                                         "for slow, dry grains, down to 0.3 for fast or moist ones).",
}


@dataclass
class DemStudy:
    name: str = "Granular 1"
    geometry: dict = field(default_factory=dict)    # container solid
    outlets: list = field(default_factory=list)     # open faces
    count: int = 1000
    diameter_mm: float = 4.0
    size_spread: float = 0.0                        # +/- fraction of diameter (uniform)
    material: str = "Glass beads"
    density: float = 2500.0
    young: float = 63e9
    poisson: float = 0.22
    restitution: float = 0.97
    friction: float = 0.18
    # particle-wall contact (the container); None = the same as particle-particle (studies saved before 2026-12-10)
    wall_restitution: float | None = None
    wall_friction: float | None = None
    soften_to: float = 5e7                          # Pa; 0 = use real modulus (slow)
    gravity: list = field(default_factory=lambda: [0.0, 0.0, -9.81])
    end_time: float = 1.0                           # s
    frames: int = 50
    fill_fraction: float = 0.55                     # not used by anything; kept so that saved studies still load
    seed: int = 1

    def to_dict(self):
        return asdict(self)

    @staticmethod
    def from_dict(d):
        return DemStudy(**d)

    def contact_E(self):
        return min(self.young, self.soften_to) if self.soften_to > 0 else self.young

    def up(self):
        """Unit vector against gravity (+Z without gravity): heights are measured along it."""
        g = np.asarray(self.gravity, float)
        n = float(np.linalg.norm(g))
        return -g / n if n > 0 else np.array([0.0, 0.0, 1.0])

    def e_wall(self):
        """Restitution of a particle hitting the container."""
        return self.restitution if self.wall_restitution is None else self.wall_restitution

    def mu_wall(self):
        """Friction between a particle and the container."""
        return self.friction if self.wall_friction is None else self.wall_friction

    def timestep(self):
        """20 % of the Rayleigh time of the smallest particle (both engines use the same dt)."""
        r = self.diameter_mm * (1 - self.size_spread) / 2000.0
        G = self.contact_E() / (2 * (1 + self.poisson))
        tr = math.pi * r * math.sqrt(self.density / G) / (0.1631 * self.poisson + 0.8766)
        return 0.2 * tr


SOFTEST = 0.5       # largest press-in of a falling particle, as a part of its radius, that a run is started with
PRESSED = 0.005     # largest press-in at the bottom of a bed, as a part of the diameter (settling()): published limit


def mpa(x):
    """Pa as MPa in words, two digits, rounded up: what is suggested must be enough."""
    e = 10.0 ** (math.floor(math.log10(x / 1e6)) - 1)
    return f"{math.ceil(x / 1e6 / e - 1e-9) * e:.6g} MPa"


def impact(study: DemStudy, height: float):
    """How deep a particle that has fallen `height` (m) is pressed into the floor, as a part of its radius, and the
    contact stiffness (Pa) that keeps this at SOFTEST. Hertz contact with a rigid plane, no loss of energy: the kinetic
    energy m v^2 / 2 equals (8/15) E* sqrt(R) x^(5/2), so x / R = (5 pi rho v^2 / (4 E*))^(2/5) with E* = E / (2 (1 -
    nu^2)) (particle and wall have the same material constants here). Checked against a run: tests/bench_dem_ref.py R1.
    """
    v2 = 2.0 * float(np.linalg.norm(study.gravity)) * max(height, 0.0)
    a = 5.0 * math.pi / 4.0 * study.density * v2 * 2.0 * (1.0 - study.poisson ** 2)
    return (a / study.contact_E()) ** 0.4, a / SOFTEST ** 2.5


def settling(study: DemStudy, depth: float):
    """How far the particles at the bottom of a bed of `depth` (m) are pressed into each other, as a part of the
    diameter, and the contact stiffness (Pa) that keeps this at PRESSED. (P / E*)^(2/3) with the pressure P of the bed's
    own weight (packing 0.6, nothing carried by the walls): Y. He, A. Hassanpour, M. Alizadeh Behjani, A. E. Bayly,
    Appl. Math. Modelling 90 (2021) 817-844, eq. 66 and sect. 3.3.1: up to 0.5 % the packing density of dry particles
    keeps within 5 % of the original stiffness' (https://eprints.whiterose.ac.uk/165865/)."""
    P = 0.6 * study.density * float(np.linalg.norm(study.gravity)) * max(depth, 0.0) * 2.0 * (1.0 - study.poisson ** 2)
    return (P / study.contact_E()) ** (2.0 / 3.0), P / PRESSED ** 1.5


def initial_particles(study: DemStudy, surface_poly, rng=None):
    """Non-overlapping start positions (m) on a jittered cubic lattice inside the container, filling
    from the top down. Returns (positions (N,3) m, radii (N,) m). surface_poly: the walls AS THE ENGINES GET THEM. Until
    2026-12-25 it was the finer surface of the picture: in a round container of 240 mm one of 2500 balls of 4 mm started
    0.07 mm deep in the engines' 36-sided wall, which pushes it off at about 0.8 m/s (tests/check_dem.py K4)."""
    import pyvista as pv
    rng = rng or np.random.default_rng(study.seed)
    d = study.diameter_mm / 1000.0
    dmax = d * (1 + study.size_spread)
    gap = dmax * 1.05
    P = np.asarray(surface_poly.points) / 1000.0
    lo, hi = P.min(0) + dmax, P.max(0) - dmax
    # one row in the middle where the container is less than two diameters wide (until 2026-12-25 "Particles are larger
    # than the container" for a 4 mm ball in a 7 mm tube, tests/check_dem.py K4)
    axes = [np.arange(lo[i], hi[i], gap) if hi[i] > lo[i] else np.array([(lo[i] + hi[i]) / 2]) for i in range(3)]
    X, Y, Z = np.meshgrid(*axes, indexing="ij")
    pts = np.c_[X.ravel(), Y.ravel(), Z.ravel()]
    pts = pts[np.argsort(-(pts @ study.up()), kind="stable")]  # top first (against gravity, whichever way it points)
    sel = pv.PolyData(pts * 1000.0).select_interior_points(surface_poly, check_surface=False)
    inside = pts[sel["selected_points"].astype(bool)]
    if len(inside):
        # keep points whose distance to the walls exceeds a radius
        far = pv.PolyData(inside * 1000.0).compute_implicit_distance(surface_poly)["implicit_distance"]
        inside = inside[np.abs(far) / 1000.0 > dmax * 0.55]
    if not len(inside):
        raise ValueError("The particles are larger than the container.")
    if len(inside) < study.count:
        raise ValueError(f"Only {len(inside)} particles fit at this size; reduce the count or the diameter")
    pos = inside[:study.count] + (rng.random((study.count, 3)) - 0.5) * (gap - dmax) * 0.9
    radii = d / 2 * (1 + study.size_spread * (2 * rng.random(study.count) - 1))
    return pos, radii


@dataclass
class DemResult:
    engine: str
    times: np.ndarray                 # (F,)
    pos: np.ndarray                   # (F, N, 3) m, NaN once a particle has left
    vel: np.ndarray                   # (F, N, 3) m/s
    radii: np.ndarray                 # (N,)
    seconds: float = 0.0
    notes: list = field(default_factory=list)
    threads: int = 1                  # cores the engine ran on (run_dem.dem_threads)
    floor: float | None = None        # the container's lowest point along DemStudy.up() (m); None: before 2026-12-25
    inside: np.ndarray | None = None  # (F, N) bool: the centre is in the container (run_dem.inside); None as for floor
    opening: float | None = None      # width of the narrowest opening (m); None as for floor, or no opening
    strays: int = 0                   # particles that left other than through an opening (run_dem.strays)

    def within(self):
        """(F, N) bool: the particles in the container. A particle that has fallen out is still computed for a while
        (`pos` is NaN only once it has left the engines' box): until 2026-12-25 it counted as inside until then, so
        silos seemed to empty later than they do (tests/check_dem.py K5)."""
        there = ~np.isnan(self.pos[:, :, 0])
        return there if self.inside is None else there & self.inside

    def retained(self):
        return self.within().sum(1)


def _when(times, gone, level):
    """The time the outflow `gone` reaches `level`, straight between the stored frames. (Until 2026-12-25 the next
    frame's time: with few frames up to a whole frame late, tests/check_dem.py K8.)"""
    gone = np.maximum.accumulate(np.asarray(gone, float))
    k = int(np.argmax(gone >= level))
    if k == 0:
        return float(times[0])
    a, b = gone[k - 1], gone[k]
    return float(times[k - 1] + (times[k] - times[k - 1]) * (level - a) / (b - a))


def discharge_rate(study: DemStudy, r: DemResult):
    """Mass that flows out per second (kg/s) while the flow is steady - from 20 % to 70 % of all that flowed out, away
    from the start and the last bits - or None: fewer than 50 particles or fewer than three frames in that stretch."""
    w = r.within()
    m = study.density * 4.0 / 3.0 * math.pi * np.asarray(r.radii, float) ** 3
    gone = ((w[0][None, :] & ~w) * m[None, :]).sum(1)
    if 0.5 * (w[0] & ~w[-1]).sum() < 50:
        return None
    a, b = _when(r.times, gone, 0.2 * gone[-1]), _when(r.times, gone, 0.7 * gone[-1])
    if b - a < 3.0 * float(np.diff(r.times).max()):
        return None
    return 0.5 * float(gone[-1]) / (b - a)


def flowing(r: DemResult):
    """Particles were still leaving in the last tenth of the run."""
    n = r.retained()
    k = max(1, len(n) // 10)
    return bool(n[-1] > 0 and n[-1 - k] > n[-1])


def key_outputs(study: DemStudy, r: DemResult, inside_test=None):
    n = r.retained()
    last = r.within()[-1]
    out = {"particles retained at end": float(n[-1])}
    if last.any():
        # above the container's lowest point, against gravity - not above the CAD origin: a relative tolerance on an
        # absolute coordinate means nothing for a container far from it (2026-12-13). Until 2026-12-25 it was measured
        # from the lowest START particle, near the top: a settled bed read -52.9 mm (tests/check_dem.py K1)
        up = study.up()
        floor = r.floor
        if floor is None:                                    # an older result: the lowest point a particle reached
            floor = float(np.nanmin(r.pos @ up - r.radii))
        m = np.asarray(r.radii, float)[last] ** 3            # (one density: the mass goes with the cube of the size)
        out["centre of mass height (mm)"] = float(((r.pos[-1, last] @ up) * m).sum() / m.sum() - floor) * 1000
        ke = 0.5 * (r.vel[-1, last] ** 2).sum(1)
        out["mean speed at end (mm/s)"] = float(np.sqrt(2 * ke).mean() * 1000)
    if study.outlets:
        gone = float(n[0] - n[-1])
        out["particles discharged"] = gone
        if gone > 0:
            out["time to discharge half of the outflow (s)"] = _when(r.times, n[0] - n, 0.5 * gone)
        q = discharge_rate(study, r)
        if q is not None:
            out["discharge rate (g/s)"] = q * 1000.0
    return out


def remarks(study: DemStudy, results) -> list:
    """What the user must know to read these results: [text]. Shown under the verdict."""
    out = []
    d = study.diameter_mm / 1000.0
    g = float(np.linalg.norm(study.gravity))
    outs = [key_outputs(study, r) for r in results]
    n = max((r.strays for r in results), default=0)
    if n:
        out.append(f"{n} particle(s) left the container other than through an opening: do not trust the numbers. Raise "
                   "the contact stiffness limit (Particles).")
    v = max([o.get("mean speed at end (mm/s)", 0.0) for o in outs], default=0.0)
    moving = v > 20.0 * math.sqrt(max(g * d, 1e-12))         # more than 2 % of sqrt(g d)
    if study.outlets and any(flowing(r) for r in results):
        out.append("Particles were still flowing out when the run ended: the numbers inside and outside are those of "
                   "that moment, and half of the outflow means half of what was out by then.")
    elif moving:
        out.append(f"The particles still move at the end (mean speed {v:.3g} mm/s): heights are those of that moment, "
                   "not of a settled bed. Give the run more time.")
    wide = min([r.opening for r in results if r.opening], default=None)
    if wide is not None and wide < 6.0 * d:
        # measured with glass spheres: R. S. Sharma, A. Leonelli, K. Zhao, E. Meiburg, A. Sauret, "Gravity-driven flux
        # of particles through apertures" (2025), https://arxiv.org/abs/2509.14415, p. 4: "For D/d <~ 6, grains clog
        # stochastically, and for D/d <~ 3, no flux occurs"
        out.append(f"The narrowest opening is {wide / d:.1f} particle diameters wide. Below about 6 the particles can "
                   "block it at any moment, below about 3 nothing flows: another run can end quite differently.")
    com = max([o.get("centre of mass height (mm)", 0.0) for o in outs], default=0.0) / 1000.0
    press, need = settling(study, 2.0 * com)        # (a bed of constant width is twice as deep as its centre is high)
    if press > PRESSED and not moving and study.contact_E() < study.young * (1 - 1e-9):
        out.append("The contacts are too soft for a bed this deep: at the bottom the particles are pressed into each "
                   f"other by about {press * 100:.2g} % of their size (published limit 0.5 %), so the bed comes out "
                   f"too low. Set the contact stiffness limit to {mpa(need)} or more.")
    if study.contact_E() < study.young * (1 - 1e-9):
        out.append(f"Contact stiffness used: {study.contact_E() / 1e6:g} MPa, not the material's "
                   f"{study.young / 1e6:g} MPa (Particles > Contact stiffness limit).")
    if d * (1.0 - study.size_spread) < 0.0005:
        # C. Mankoc, A. Janda, R. Arevalo, J. M. Pastor, I. Zuriguel, A. Garcimartin, D. Maza, "The flow rate of
        # granular materials through an orifice", Granular Matter 9 (2007) 407-414, https://arxiv.org/abs/0707.4550, p.
        # 2: for the flow of powders "when the size of the particle is smaller than 0.5 mm" the law needs a term for the
        # air in between
        out.append("There is no air in this study. Below 0.5 mm the air between the particles changes how they flow: "
                   "do not use these numbers for such a powder.")
    # measured on 1 mm glass beads 25.2 +/- 0.8 degrees, simulated without rolling resistance 17.3:
    # docs/research_dem_materials.md
    out.append("The particles are smooth, dry spheres without rolling resistance, so heaps come out flatter than real "
               "ones (glass beads stand at about 17 degrees instead of the measured 25). This study reports no forces "
               "(no wall pressure on a silo).")
    return out


TOL = {"particles retained at end": 0.05, "centre of mass height (mm)": 0.05,
       "mean speed at end (mm/s)": None, "time to discharge half of the outflow (s)": 0.15,
       "particles discharged": 0.10, "discharge rate (g/s)": 0.10}
# needs enough particles: that one engine just misses the number is no disagreement
MAY_LACK = ("discharge rate (g/s)",)
