"""Optics study (lens prescription -> Optiland and ray-optics): the parametric workspace with the lens drawn in 3-D
and the traced rays (param_ws / param_domains)."""
from __future__ import annotations

from . import param_domains
from .param_ws import ParamWorkspace


class OpticsWorkspace(ParamWorkspace):
    def __init__(self, study=None, workdir=None, name=None):
        super().__init__(param_domains.spec("optics"), workdir=workdir, name=name)
        if study is not None:              # a modules.optics.core.OpticsStudy
            self.p.update(surfaces=[dict(s) for s in study.surfaces], stop=int(study.stop), epd=float(study.epd),
                          wavelength_nm=float(study.wavelength_nm), field_deg=float(study.field_deg))
            self._tree()
            self.redraw(reset=True)
