"""Study model: everything the user sets up, JSON-serialisable.

Units in this file are *user* units: mm, ms, m/s, N, MPa, kg/m^3, g = 9.81 m/s^2.
deck.py converts to solver units (kg, mm, ms).
"""
from __future__ import annotations

import dataclasses
import json
import os
from dataclasses import dataclass, field, asdict

from . import materials

STUDY_TYPES = {
    "drop": "Drop Test",
    "impact": "Impact",
    "dynamic": "Dynamic Load / Crush",
}

FIXTURE_TYPES = {
    "fixed": "Fixed Geometry",
    "roller": "Roller/Slider (no motion normal to face)",
    "pin_x": "Fix X only",
    "pin_y": "Fix Y only",
    "pin_z": "Fix Z only",
}

LOAD_TYPES = {
    "force": "Force (total, on faces)",
    "pressure": "Pressure (normal to faces)",
    "velocity": "Prescribed Velocity (faces)",
    "displacement": "Prescribed Displacement (faces)",
}

TIME_CURVES = {
    "constant": "Constant",
    "ramp": "Linear ramp to full value at end",
    "ramp_hold": "Ramp up over rise time, then hold",
    "half_sine": "Half-sine pulse (duration = rise time)",
}


def curve_label(kind: str, curve: str) -> str:
    """The words for a load's time curve. A displacement cannot jump (that needs an infinite speed): what was offered
    and reported as a "Constant" one is reached by a straight ramp over the run, and is called that (2026-12-25)."""
    if kind == "displacement" and curve == "constant":
        return "Steady motion that reaches the distance at the end of the run"
    return TIME_CURVES[curve]



def _known(cls, d):
    """cls(**d) without the fields this version does not know (a file saved by a later version opens; found
    2026-12-21: it was refused with a Python error)."""
    names = {f.name for f in dataclasses.fields(cls)}
    return cls(**{k: v for k, v in d.items() if k in names})


def _write_json(path, obj):
    """The project file is replaced only by a complete one: a full disk or a power cut never empties the only copy."""
    part = path + ".part"
    try:
        with open(part, "w", encoding="utf-8") as fh:
            json.dump(obj, fh, indent=2)
            fh.flush()
            os.fsync(fh.fileno())
        os.replace(part, path)
    finally:
        if os.path.exists(part):
            os.remove(part)


@dataclass
class Geometry:
    kind: str = "box"            # box | cylinder | sphere | tube | file
    path: str = ""               # for kind == file (STEP/IGES/STL/BREP)
    dims: dict = field(default_factory=lambda: {"x": 50.0, "y": 50.0, "z": 50.0})
    scale_to_mm: float = 1.0     # STEP files are read in their own units by gmsh (mm assumed)


@dataclass
class BodySetup:
    tag: int                     # gmsh volume tag
    name: str
    material: dict = field(default_factory=lambda: materials.get(materials.DEFAULT).to_dict())
    initial_velocity: list = field(default_factory=lambda: [0.0, 0.0, 0.0])  # m/s (impact study)
    include: bool = True


@dataclass
class Fixture:
    kind: str
    faces: list
    name: str = ""


@dataclass
class Load:
    kind: str                    # force | pressure | velocity | displacement
    faces: list
    value: float                 # N, MPa, m/s, mm
    direction: list = field(default_factory=lambda: [0.0, 0.0, -1.0])  # ignored for pressure
    curve: str = "constant"
    rise_ms: float = 0.5
    name: str = ""


@dataclass
class DropSetup:
    height_mm: float = 1000.0
    # as in SolidWorks Simulation's Drop Test Setup: the height is measured from the part's lowest point (the fall
    # distance) or from its centroid (the fall distance is then the height minus centroid-to-lowest-point)
    height_from: str = "lowest"        # lowest | centroid
    use_velocity: bool = False
    impact_velocity: float = 4.43      # m/s
    gravity_dir: list = field(default_factory=lambda: [0.0, 0.0, -1.0])
    gap_mm: float = 0.0                # extra gap between part and floor at start
    friction: float = 0.2
    time_after_impact_ms: float = 2.0


@dataclass
class Floor:
    enabled: bool = False
    point: list = field(default_factory=lambda: [0.0, 0.0, 0.0])
    normal: list = field(default_factory=lambda: [0.0, 0.0, 1.0])
    friction: float = 0.2


@dataclass
class MeshSettings:
    size_mm: float = 5.0
    min_size_ratio: float = 0.2
    mesher: str = "blended"      # blended | curvature | standard (as SOLIDWORKS' mesh types)
    circle: int = 12             # min number of elements in a circle (curved faces)
    quadratic: bool = False      # True: /TETRA4 Itetra4=1 (6 dof/node, 4 Gauss pts, better in bending)


@dataclass
class RunSettings:
    end_time_ms: float = 2.0
    frames: int = 40
    threads: int = 0             # 0 = auto (half the logical cores)
    mass_scaling_dt_ms: float = 0.0   # manual minimum time step; 0 = off
    auto_mass_scaling: bool = True    # add mass only to the few tiny elements (<= 0.5 % of total)
    gravity: bool = False        # dynamic/impact studies: add gravity along drop.gravity_dir
    self_contact: bool = True
    debris: bool = True               # material removed by failure carries on as particles (Sol2SPH)
    contact_friction: float = 0.2


@dataclass
class Study:
    name: str = "Study 1"
    type: str = "drop"
    geometry: Geometry = field(default_factory=Geometry)
    bodies: list = field(default_factory=list)     # list[BodySetup]
    fixtures: list = field(default_factory=list)   # list[Fixture]
    loads: list = field(default_factory=list)      # list[Load]
    drop: DropSetup = field(default_factory=DropSetup)
    floor: Floor = field(default_factory=Floor)
    mesh: MeshSettings = field(default_factory=MeshSettings)
    run: RunSettings = field(default_factory=RunSettings)

    # ---------------------------------------------------------------- io
    def to_dict(self):
        return asdict(self)

    @staticmethod
    def from_dict(d: dict) -> "Study":
        s = Study()
        s.name = d.get("name", s.name)
        s.type = d.get("type", s.type)
        s.geometry = _known(Geometry, d.get("geometry", {}))
        s.bodies = [_known(BodySetup, b) for b in d.get("bodies", [])]
        s.fixtures = [_known(Fixture, f) for f in d.get("fixtures", [])]
        s.loads = [_known(Load, l) for l in d.get("loads", [])]
        s.drop = _known(DropSetup, d.get("drop", {}))
        s.floor = _known(Floor, d.get("floor", {}))
        s.mesh = _known(MeshSettings, d.get("mesh", {}))
        s.run = _known(RunSettings, d.get("run", {}))
        return s

    def save(self, path: str):
        _write_json(path, {"impactstudio": 1, "study": self.to_dict()})

    @staticmethod
    def load(path: str) -> "Study":
        with open(path, encoding="utf-8") as fh:
            d = json.load(fh)
        return Study.from_dict(d["study"])

    def work_dir(self, project_path: str | None) -> str:
        safe = "".join(c if c.isalnum() or c in "-_ " else "_" for c in self.name).strip() or "study"
        # an unsaved study's folder is named after the study too: the safe name (review 2026-12-24: the raw name -
        # "Drop: 1 m" gave WinError 123 and the geometry never loaded, "5 m/s" made nested folders)
        base = os.path.splitext(project_path)[0] if project_path else os.path.join(
            os.path.expanduser("~"), "Documents", "ImpactStudio Projects", safe)
        return os.path.join(base + "_results", safe.replace(" ", "_"))
