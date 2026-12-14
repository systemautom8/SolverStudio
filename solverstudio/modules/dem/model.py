"""Granular (DEM) study: spheres inside a container solid; faces marked as outlets stay open.

Units in the study: mm, kg/m^3, Pa, s. Engines run in SI (m).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, asdict

import numpy as np

MATERIALS = {   # name: density kg/m3, E Pa (real), nu, restitution, friction
    "Glass beads": (2500, 63e9, 0.22, 0.9, 0.3),
    "Steel shot": (7800, 200e9, 0.3, 0.8, 0.3),
    "Dry sand (spherical approx.)": (2650, 70e9, 0.25, 0.6, 0.5),
    "Plastic pellets (PP)": (900, 1.5e9, 0.4, 0.7, 0.4),
    "Wheat / grain (spherical approx.)": (1300, 0.3e9, 0.4, 0.5, 0.45),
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
    restitution: float = 0.9
    friction: float = 0.3
    # particle-wall contact (the container); None = the same as particle-particle (studies saved before 2026-12-10)
    wall_restitution: float | None = None
    wall_friction: float | None = None
    soften_to: float = 5e7                          # Pa; 0 = use real modulus (slow)
    gravity: list = field(default_factory=lambda: [0.0, 0.0, -9.81])
    end_time: float = 1.0                           # s
    frames: int = 50
    fill_fraction: float = 0.55                     # packing of the initial lattice region (top of container)
    seed: int = 1

    def to_dict(self):
        return asdict(self)

    @staticmethod
    def from_dict(d):
        return DemStudy(**d)

    def contact_E(self):
        return min(self.young, self.soften_to) if self.soften_to > 0 else self.young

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


def initial_particles(study: DemStudy, surface_poly, rng=None):
    """Non-overlapping start positions (m) on a jittered cubic lattice inside the container, filling
    from the top down. Returns (positions (N,3) m, radii (N,) m)."""
    import pyvista as pv
    rng = rng or np.random.default_rng(study.seed)
    d = study.diameter_mm / 1000.0
    dmax = d * (1 + study.size_spread)
    gap = dmax * 1.05
    P = np.asarray(surface_poly.points) / 1000.0
    lo, hi = P.min(0) + dmax, P.max(0) - dmax
    axes = [np.arange(lo[i], hi[i], gap) for i in range(3)]
    if any(len(a) == 0 for a in axes):
        raise ValueError("Particles are larger than the container")
    X, Y, Z = np.meshgrid(*axes, indexing="ij")
    pts = np.c_[X.ravel(), Y.ravel(), Z.ravel()]
    pts = pts[np.argsort(-pts[:, 2], kind="stable")]           # top first
    sel = pv.PolyData(pts * 1000.0).select_interior_points(surface_poly, check_surface=False)
    inside = pts[sel["selected_points"].astype(bool)]
    # keep points whose distance to the walls exceeds a radius
    dist = np.abs(pv.PolyData(inside * 1000.0).compute_implicit_distance(surface_poly)["implicit_distance"]) / 1000.0
    inside = inside[dist > dmax * 0.55]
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

    def retained(self):
        return (~np.isnan(self.pos[:, :, 0])).sum(1)


def key_outputs(study: DemStudy, r: DemResult, inside_test=None):
    n = r.retained()
    last = ~np.isnan(r.pos[-1, :, 0])
    out = {"particles retained at end": float(n[-1])}
    if last.any():
        z = r.pos[-1, last, 2]
        # above the container's floor (the lowest start particle less its radius - the same for every engine), not
        # above the CAD origin: a relative tolerance on an absolute coordinate meant nothing for a container far from
        # the origin (found 2026-12-13)
        z0 = r.pos[0, :, 2]
        i0 = int(np.nanargmin(z0))
        floor = float(z0[i0] - r.radii[i0])
        out["centre of mass height (mm)"] = float((z.mean() - floor) * 1000)
        ke = 0.5 * (r.vel[-1, last] ** 2).sum(1)
        out["mean speed at end (mm/s)"] = float(np.sqrt(2 * ke).mean() * 1000)
    if study.outlets:
        N0 = n[0]
        half = np.nonzero(n <= N0 - 0.5 * (N0 - n[-1]))[0] if n[-1] < N0 else []
        if len(half):
            out["time to discharge half of the outflow (s)"] = float(r.times[half[0]])
        # mean discharge rate over the period with flow
        out["particles discharged"] = float(N0 - n[-1])
    return out


TOL = {"particles retained at end": 0.05, "centre of mass height (mm)": 0.05,
       "mean speed at end (mm/s)": None, "time to discharge half of the outflow (s)": 0.15,
       "particles discharged": 0.10}
