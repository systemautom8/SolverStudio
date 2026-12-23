"""3-D free-surface study on CAD (SPH): every body of the model has a role - the water it starts as, a fixed wall, a body
that moves as given, or a body that floats freely - and two independent SPH engines solve it:

  DualSPHysics 6.0 (weakly compressible SPH, GPU with CUDA or CPU; dsph.py) - an unofficial build made by SolverStudio
  from the official source (packaging/build_dualsphysics.py; LGPL-2.1)
  SPlisHSPlasH 3.0 (divergence-free SPH, incompressible; floating bodies by its position-based rigid-body solver;
  splish3d.py, in the Windows solver pack's Python)

Units: the CAD model in mm (as every study), the engines in metres and seconds. Gravity along -z of the model.
"""
from __future__ import annotations

import math
from dataclasses import asdict, dataclass, field

ROLES = {"fluid": "Water at the start (the body's volume is filled)",
         "wall": "Fixed wall (tank, obstacle)",
         "moving": "Moving body (motion as given)",
         "floating": "Floating body (moves freely: its weight against the water)",
         "ignore": "Not in the study"}
MOTIONS = {"translate": "Moves at a constant velocity", "rotate": "Turns at a constant speed about an axis",
           "oscillate": "Moves back and forth (sine), e.g. a wave paddle"}


MIN_WALL_DP = 4.0        # the particles see about 2 h = 4.2 dp far: a thinner solid lets the water through (bench F1:
#                          20 mm walls at dp 10 lost over 10 % of the water, 2026-12-22)


@dataclass
class BodyRole:
    role: str = "wall"
    density: float = 500.0                  # kg/m3 (floating)
    motion: str = "translate"               # moving: translate | rotate | oscillate
    velocity: list = field(default_factory=lambda: [0.0, 0.0, 0.0])   # m/s (translate)
    rpm: float = 0.0                        # rotate
    axis_point: list = field(default_factory=lambda: [0.0, 0.0, 0.0])   # mm
    axis_dir: list = field(default_factory=lambda: [0.0, 0.0, 1.0])
    amplitude: float = 0.0                  # mm (oscillate)
    frequency: float = 1.0                  # Hz (oscillate)
    direction: list = field(default_factory=lambda: [1.0, 0.0, 0.0])    # oscillate


@dataclass
class Sph3dStudy:
    name: str = "Free surface 1"
    bodies: dict = field(default_factory=dict)        # body tag (str) -> BodyRole as dict
    dp: float = 10.0                                  # particle spacing, mm
    t_end: float = 1.0                                # s
    out_dt: float = 0.02                              # s between saved frames
    gpu: bool = True                                  # DualSPHysics on the graphics card when there is one
    probes: list = field(default_factory=list)        # [[x, y] mm, ...] water height gauges
    margin: float = 0.5                               # domain above the highest body, x its height (splash room)

    def to_dict(self):
        return asdict(self)

    @staticmethod
    def from_dict(d):
        names = {f for f in Sph3dStudy.__dataclass_fields__}
        st = Sph3dStudy(**{k: v for k, v in d.items() if k in names})
        st.bodies = {str(k): dict(v) for k, v in (st.bodies or {}).items()}
        return st

    def role(self, tag) -> BodyRole:
        d = dict(self.bodies.get(str(tag)) or {})
        names = set(BodyRole.__dataclass_fields__)
        return BodyRole(**{k: v for k, v in d.items() if k in names})


def issues(st: Sph3dStudy, tess=None) -> list:
    """What stops a run, in plain words."""
    out = []
    if not st.dp > 0 or not st.t_end > 0 or not 0 < st.out_dt <= st.t_end:
        out.append("Set the particle spacing, the end time and a frame interval no longer than the end time (Settings).")
    roles = {t: st.role(t) for t in (tess.bodies if tess is not None else [int(k) for k in st.bodies])}
    if not any(r.role == "fluid" for r in roles.values()):
        out.append("Mark the body that is the water at the start (Bodies: role 'Water').")
    if not any(r.role in ("wall",) for r in roles.values()):
        out.append("Mark the tank or the floor as a fixed wall (Bodies): water with nothing under it falls away.")
    for t, r in roles.items():
        if r.role == "floating" and not 10.0 <= float(r.density) <= 20000.0:
            out.append(f"Body {t}: a floating body's density must be between 10 and 20,000 kg/m3.")
        if r.role == "moving":
            if r.motion == "rotate" and (not math.isfinite(r.rpm) or r.rpm == 0 or not any(r.axis_dir)):
                out.append(f"Body {t}: give the speed (rpm, not 0) and the axis of the rotation (a body that does "
                           f"not move is a fixed wall).")
            if r.motion == "translate" and not (all(math.isfinite(float(v)) for v in r.velocity)
                                                and any(float(v) for v in r.velocity)):
                out.append(f"Body {t}: give its velocity (not 0: a body that does not move is a fixed wall).")
            if r.motion == "oscillate" and not (r.amplitude > 0 and r.frequency > 0 and any(r.direction)):
                out.append(f"Body {t}: give the amplitude, the frequency and the direction of the motion.")
    if tess is not None and st.dp > 0:
        import numpy as np
        from .geom import body_tris, thickness
        for t, r in roles.items():
            if r.role not in ("wall", "moving", "floating"):
                continue
            T = body_tris(tess, t)
            if not len(T):
                continue
            thick = thickness(T)
            if thick < MIN_WALL_DP * st.dp:
                out.append(f"Body {t} is about {thick:.3g} mm thick: a solid in this study must be at least "
                           f"{MIN_WALL_DP:g} particle spacings ({MIN_WALL_DP * st.dp:g} mm) thick, or water leaks "
                           "through it. Use a smaller particle spacing or a thicker body.")
        size = float(np.ptp(np.asarray(tess.nodes), axis=0).max())
        n = particles_estimate(st, tess)
        if n > 8e6:
            out.append(f"About {n / 1e6:.1f} million particles: too many for this computer. Use a larger particle "
                       f"spacing (Settings).")
        if st.dp > size / 10:
            out.append(f"The particle spacing ({st.dp:g} mm) is too coarse for a model {size:.4g} mm across: use at most "
                       f"{size / 10:.3g} mm.")
    return out


def particles_estimate(st, tess):
    """Rough particle count: the fluid bodies' bounding volumes / dp^3, plus the walls' surfaces x 2 layers."""
    import numpy as np
    P = np.asarray(tess.nodes, float)
    fb = np.asarray(tess.face_body)
    n = 0.0
    for b in tess.bodies:
        r = st.role(b)
        if r.role == "ignore":
            continue
        faces = [int(f) for f, bb in fb if int(bb) == int(b)]
        tri = np.asarray(tess.tris)[np.isin(np.asarray(tess.tri_face), faces)][:, :3]
        if not len(tri):
            continue
        V = P[np.unique(tri)]
        if r.role == "fluid":
            n += float(np.prod(np.ptp(V, axis=0) + st.dp)) / st.dp ** 3
        else:
            A = P[tri]
            area = 0.5 * np.linalg.norm(np.cross(A[:, 1] - A[:, 0], A[:, 2] - A[:, 0]), axis=1).sum()
            n += 2.0 * area / st.dp ** 2
    return n
