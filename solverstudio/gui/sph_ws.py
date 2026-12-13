"""Free-surface study (2-D water column in a tank): the parametric workspace with the tank in 3-D and the particles
animated (param_ws / param_domains). Two SPH engines run: without WSL SPlisHSPlasH (Windows solver pack) and
SolverStudio's own SPH; with WSL and no Windows solver pack DualSPHysics and PySPH (sph/core.available)."""
from __future__ import annotations

import os

from . import param_domains
from .param_ws import ParamWorkspace


class SphWorkspace(ParamWorkspace):
    def __init__(self, workdir, name=None):
        super().__init__(param_domains.spec("sph"), workdir=workdir,
                         name=name or os.path.basename(os.path.normpath(workdir)).replace("_", " "))
        # only the pair that runs is switched on (Solvers panel: all four engines, each saying whether it needs WSL)
        try:
            self.disabled = set(self.spec.core.default_off())
        except Exception:  # noqa: BLE001 - never stop the tab from opening; Run reports what is missing
            self.disabled = set()
        self._tree()
