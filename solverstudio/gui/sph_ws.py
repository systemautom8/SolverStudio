"""Free-surface study (2-D water column in a tank -> DualSPHysics and PySPH): the parametric workspace with the
tank in 3-D and the particles animated (param_ws / param_domains)."""
from __future__ import annotations

import os

from . import param_domains
from .param_ws import ParamWorkspace


class SphWorkspace(ParamWorkspace):
    def __init__(self, workdir, name=None):
        super().__init__(param_domains.spec("sph"), workdir=workdir,
                         name=name or os.path.basename(os.path.normpath(workdir)).replace("_", " "))
