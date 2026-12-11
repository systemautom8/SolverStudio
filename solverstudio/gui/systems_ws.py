"""System-level studies - rotor dynamics, combustion, batteries, mechanisms, design optimisation, antennas,
radiation shielding, magnetics: the parametric workspace (param_ws) with each domain's 3-D model (param_domains)."""
from __future__ import annotations

from . import param_domains
from .param_ws import ParamWorkspace


class SystemsWorkspace(ParamWorkspace):
    def __init__(self, key, workdir=None, name=None):
        super().__init__(param_domains.spec(key), workdir=workdir, name=name)
        self.key = key
