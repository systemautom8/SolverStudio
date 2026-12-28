"""What a finished study really used, beyond its settings: worked out from the study with its defaults filled in, its mesh and
its results. The conditions of the validation matrix (solverstudio/validation/*.json) read it as "facts.<name>".

One module per group of studies, each with

    def facts(key, study, mesh, results) -> dict

  key      the study's key in the matrix ("static", "impact", "flow", ...)
  mesh     the mesh the window shows, or None; results: what the window's results panel holds, or None
  returns  names with numbers, words or lists of words. A name that cannot be worked out is left out - never guessed.
           "effective": {"fw": {...}}: settings with their defaults, in place of the study's own entry of that name.

An error here never reaches the user as an error, and never as a better grade: see validation.facts()."""
from __future__ import annotations

import importlib

GROUPS = {                                  # module -> the studies it knows; "all": every kind of study
    "strength": ("static", "nonlinear", "contact", "buckling", "thermal", "thermal_stress", "all"),
    "life": ("static", "fatigue", "creep", "corrosion", "composite", "composite_damage", "damage", "flowp", "flutter", "impact"),
    "events": ("impact", "dem", "sph", "sph3d", "manufacturing"),
    "flow": ("flow", "electronics", "elec", "rotor", "combustion", "battery", "param", "optimise"),
    "vibration": ("frequency", "dynamic", "harmonic", "shock", "acoustic", "acoustic_harm", "vibroacoustic", "piezo", "electric",
                  "em_cavity", "shell"),
    "waves": ("mag3d", "magnetics", "magnet", "fullwave", "em_cavity", "antenna", "optics", "rf_wall", "illumination", "radiation"),
}


def of(key):
    """The modules that know something about this kind of study (one that is not written yet is skipped)."""
    out = []
    for name, keys in GROUPS.items():
        if key in keys or "all" in keys:
            full = f"{__name__}.{name}"
            try:
                out.append(importlib.import_module(full))
            except ModuleNotFoundError as e:
                if e.name != full:
                    raise
    return out
