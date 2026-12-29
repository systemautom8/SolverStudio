"""Study definition, saved as JSON (.flow files)."""
from __future__ import annotations

import dataclasses
import json
import os
from dataclasses import dataclass, field, asdict

from . import fluids

ANALYSIS_TYPES = {
    "internal": ("Internal flow", "Flow through a part: pipes, valves, manifolds, channels, nozzles. "
                 "Open the part itself and choose Fluid region: Inside the part - the app takes its negative, "
                 "closing the openings with lids - or open a fluid volume modelled as a solid. Then pick the "
                 "inlet and outlet faces."),
    "external": ("External flow", "Flow around a part: drag and lift, wind or water loads. "
                 "A wind-tunnel box is built around the part automatically."),
}

BC_TYPES = {
    "inlet_velocity": ("Inlet velocity", "m/s", "Uniform speed into the face, normal to it."),
    "inlet_volume_flow": ("Inlet volume flow", "L/min", "Total flow rate into the face."),
    "inlet_mass_flow": ("Inlet mass flow", "kg/s", "Total mass flow into the face."),
    "outlet_pressure": ("Static pressure (outlet)", "Pa", "Gauge static pressure; 0 = ambient."),
    # what the run's check asks for (case.write_case, the window's pre-flight): an inlet and a static-pressure opening
    # besides - the tip said a pressure opening was enough, and the run was then refused (review 2026-12-24)
    "outlet_volume_flow": ("Outlet volume flow", "L/min", "Flow rate out of the face. The study also needs an inlet "
                           "and an opening with a static pressure."),
    "slip_wall": ("Ideal (frictionless) wall", "", "No friction: for a plane of symmetry or a flat free surface."),
    "inlet_total": ("Total pressure inlet (gas)", "Pa abs", "Compressible gas only. Reservoir conditions: total "
                    "(stagnation) pressure, absolute; the total temperature is the gas temperature."),
    "outlet_supersonic": ("Supersonic outlet (gas)", "", "Compressible gas only. Nothing is imposed: correct "
                          "when the gas leaves faster than sound."),
}


def bc_info(kind, study=None):
    """(label, unit, tip) of a boundary-condition type for this study: with compressible gas the outlet pressure is
    absolute (found 2026-12-13: it was still labelled gauge, "0 = ambient")."""
    lab, unit, tip = BC_TYPES[kind]
    gas = getattr(getattr(study, "gas", None), "enabled", False)
    if gas and kind == "outlet_pressure":
        return lab, "Pa abs", "Absolute static pressure (compressible gas), e.g. 101325 Pa at sea level."
    return lab, unit, tip

GAS_ONLY = ("inlet_total", "outlet_supersonic")
TURBULENCE = {"auto": "Automatic (from Reynolds number)", "laminar": "Laminar only",
              "turbulent": "Turbulent (model chosen below)"}
# RANS models, all with wall functions (first cell in the log layer, y+ 30-300). Name = OpenFOAM model name.
TURBULENCE_MODELS = {
    "kOmegaSST": "k-omega SST (default: best all-round, separation, adverse pressure gradients)",
    "kEpsilon": "k-epsilon (standard: free shear flows, fully turbulent internal flow)",
    "realizableKE": "Realizable k-epsilon (jets, swirl, mild separation)",
    "SpalartAllmaras": "Spalart-Allmaras (one equation: attached external aerodynamics)",
}
TURB_FIELDS = {"kOmegaSST": ("k", "omega"), "kEpsilon": ("k", "epsilon"), "realizableKE": ("k", "epsilon"),
               "SpalartAllmaras": ("nuTilda",)}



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
    kind: str = "file"            # file | pipe | box | sphere | cylinder
    path: str = ""
    dims: dict = field(default_factory=dict)
    scale_to_mm: float = 1.0
    # internal flow, CAD file: the fluid is the space inside the part - its negative, openings closed with lids
    fluid_inside: bool = False


@dataclass
class Boundary:
    kind: str
    faces: list
    value: float = 0.0
    name: str = ""


@dataclass
class ExternalFlow:
    direction: list = field(default_factory=lambda: [1.0, 0.0, 0.0])
    speed: float = 1.0               # m/s
    upstream: float = 3.0            # domain extents in body lengths
    downstream: float = 8.0
    sides: float = 3.0
    ref_area_mm2: float = 0.0        # 0 = frontal area computed from the part
    lift_direction: list = field(default_factory=lambda: [0.0, 0.0, 1.0])


@dataclass
class MeshSettings:
    level: int = 3                   # 1 (coarse) .. 7 (fine), like the global mesh level
    cell_size_mm: float = 0.0        # 0 = from level; else overrides the base size
    boundary_layers: int = 0         # prism layers on walls (0 = off)
    check: bool = True               # after the run: once more with cells twice as large (meshcheck.py)


@dataclass
class SolveSettings:
    steady: bool = True
    max_iterations: int = 1000
    end_time_s: float = 1.0          # transient only
    time_step_s: float = 0.0         # transient: 0 = automatic (Courant 1)
    threads: int = 0                 # 0 = auto
    turbulence: str = "auto"
    turbulence_model: str = "kOmegaSST"   # one of TURBULENCE_MODELS (used when the flow is turbulent)
    convergence: float = 1e-6        # initial-residual target (safety stop; goals normally decide)
    goal_tolerance: float = 1e-3     # stop when every goal changes < 0.1 % over the trailing window


@dataclass
class GasSettings:
    """Compressible ideal gas (inviscid). Pressures absolute."""
    enabled: bool = False
    gamma: float = 1.4               # ratio of specific heats
    R: float = 287.05                # specific gas constant, J/(kg K)
    temperature: float = 288.15      # K: static temperature of the free stream / supersonic inlet, total
    #                                  (reservoir) temperature of total-pressure inlets, initial temperature
    pressure: float = 101325.0       # Pa abs: static pressure of the free stream / supersonic inlet, initial pressure
    # viscous gas (laminar Navier-Stokes): friction and heat conduction, walls no-slip and adiabatic. Off = inviscid.
    viscous: bool = False
    mu: float = 1.81e-5              # dynamic viscosity, Pa s (constant)
    Pr: float = 0.71                 # Prandtl number (thermal conductivity = mu cp / Pr)
    # viscous gas only: "laminar" or "kOmegaSST" (RANS, wall functions on no-slip walls; free-stream turbulence
    # intensity turb_intensity, eddy-viscosity ratio 10 at the inlets)
    turbulence: str = "laminar"
    turb_intensity: float = 0.01


@dataclass
class Study:
    name: str = "Flow 1"
    type: str = "internal"
    geometry: Geometry = field(default_factory=Geometry)
    fluid: dict = field(default_factory=lambda: fluids.get(fluids.DEFAULT).to_dict())
    boundaries: list = field(default_factory=list)          # list[Boundary]
    external: ExternalFlow = field(default_factory=ExternalFlow)
    mesh: MeshSettings = field(default_factory=MeshSettings)
    solve: SolveSettings = field(default_factory=SolveSettings)
    gas: GasSettings = field(default_factory=GasSettings)
    # the faces the boundary conditions were picked on, as saved: {"n": faces, "faces": {id: [area mm2, x, y, z]}}.
    # Compared when the geometry is loaded again (gui/main.py): a CAD file exported again renumbers its faces, and
    # the conditions moved to other faces without a word (review 2026-12-24). Not part of the set-up of results.
    geo_sig: dict = field(default_factory=dict)

    # ------------------------------------------------------------------ io
    def to_dict(self):
        return asdict(self)

    @staticmethod
    def from_dict(d):
        s = Study()
        s.name, s.type = d.get("name", s.name), d.get("type", s.type)
        s.geometry = _known(Geometry, d.get("geometry", {}))
        s.fluid = d.get("fluid", s.fluid)
        s.boundaries = [_known(Boundary, b) for b in d.get("boundaries", [])]
        s.external = _known(ExternalFlow, d.get("external", {}))
        s.mesh = _known(MeshSettings, d.get("mesh", {}))
        s.solve = _known(SolveSettings, d.get("solve", {}))
        s.gas = _known(GasSettings, d.get("gas", {}))
        s.geo_sig = d.get("geo_sig") or {}
        return s

    def save(self, path):
        _write_json(path, {"flowstudio": 1, "study": self.to_dict()})

    @staticmethod
    def load(path):
        with open(path, encoding="utf-8") as fh:
            return Study.from_dict(json.load(fh)["study"])

    def fluid_obj(self) -> fluids.Fluid:
        return fluids.Fluid.from_dict(self.fluid)

    def work_dir(self, project_path: str | None) -> str:
        base = os.path.splitext(project_path)[0] + "_results" if project_path else os.path.join(
            os.path.expanduser("~"), "Documents", "FlowStudio Projects", "unsaved_results")
        return os.path.join(base, "".join(c if c.isalnum() or c in "-_" else "_" for c in self.name))

    def patch_names(self) -> dict[int, str]:
        """Face id -> OpenFOAM patch name for faces with a boundary condition."""
        out = {}
        for i, b in enumerate(self.boundaries):
            for f in b.faces:
                out[int(f)] = f"bc{i}"
        return out
