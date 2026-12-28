"""Lens systems traced by two independent ray tracers: Optiland and ray-optics.

Study: object at infinity; surfaces in order after the object: radius (mm, 0 = flat), thickness to the next
surface (mm), material ("air", a Schott catalog name such as "N-BK7", or a number = refractive index).
The last surface's thickness is ignored - the image plane is placed at the paraxial focus.
Outputs: EFL, BFL (paraxial), RMS spot radius on axis at the paraxial focus (real rays, spherical
aberration), and a ray fan for plotting.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, asdict

import numpy as np


@dataclass
class OpticsStudy:
    name: str = "Lens 1"
    surfaces: list = field(default_factory=lambda: [
        {"radius": 50.0, "thickness": 5.0, "material": "N-BK7"},
        {"radius": -50.0, "thickness": 45.0, "material": "air"}])
    stop: int = 0                   # index of the stop surface (in `surfaces`)
    epd: float = 10.0               # entrance pupil diameter, mm
    wavelength_nm: float = 587.56
    field_deg: float = 0.0

    def to_dict(self):
        return asdict(self)


def _num(mat):
    try:
        return float(mat)
    except (TypeError, ValueError):
        return None


def run_optiland(st: OpticsStudy, n_rings=12):
    from optiland import optic
    from optiland.materials import IdealMaterial
    L = optic.Optic()
    L.surfaces.add(index=0, radius=math.inf, thickness=math.inf)
    for i, s in enumerate(st.surfaces):
        r = s["radius"] if s["radius"] else math.inf
        mat = s["material"]
        kw = {}
        if mat and mat.lower() != "air":
            n = _num(mat)
            kw["material"] = IdealMaterial(n=n) if n else mat
        last = i == len(st.surfaces) - 1
        L.surfaces.add(index=i + 1, radius=r, thickness=(0.0 if last else s["thickness"]),
                       is_stop=(i == st.stop), **kw)
    L.surfaces.add(index=len(st.surfaces) + 1)
    L.set_aperture(aperture_type="EPD", value=st.epd)
    L.fields.set_type(field_type="angle")
    L.fields.add(y=st.field_deg)
    L.wavelengths.add(value=st.wavelength_nm / 1000.0, is_primary=True)
    efl = float(L.paraxial.f2())
    L.image_solve()                                     # image plane at the paraxial focus
    bfl = float(L.surfaces[len(st.surfaces)].thickness)
    # real rays over the pupil (uniform rings) at the study's field angle - the same field point ray-optics traces
    # (found 2026-12-13: Optiland traced on axis, ray-optics at field_deg, so an off-axis spot was compared with an
    # on-axis one). Normalised field: Optiland divides by the largest field's size, so Hy is the sign of field_deg (2026-12-27:
    # with Hy = 1 a field of -5 degrees was traced at +5, and the picture's incoming rays met it with a kink).
    Hy = float(np.sign(st.field_deg))
    hy, hx = [], []
    for k in range(1, n_rings + 1):
        rr = k / n_rings
        m = 6 * k
        for j in range(m):
            a = 2 * math.pi * j / m
            hx.append(rr * math.cos(a))
            hy.append(rr * math.sin(a))
    hx, hy = np.array([0.0] + hx), np.array([0.0] + hy)
    L.trace_generic(Hx=0.0, Hy=Hy, Px=hx, Py=hy, wavelength=st.wavelength_nm / 1000.0)
    x = np.asarray(L.surface_group.x[-1]).ravel()
    y = np.asarray(L.surface_group.y[-1]).ravel()
    rms = float(np.sqrt(np.mean((x - x.mean()) ** 2 + (y - y.mean()) ** 2)))
    # meridional fan for the plot
    py = np.linspace(-1, 1, 11)
    L.trace_generic(Hx=0.0, Hy=Hy, Px=np.zeros_like(py), Py=py, wavelength=st.wavelength_nm / 1000.0)
    zs = np.asarray(L.surface_group.z)[1:]
    ys = np.asarray(L.surface_group.y)[1:]
    return {"solver": "Optiland", "efl": efl, "bfl": bfl, "rms_spot_um": rms * 1000.0, "fan_z": zs, "fan_y": ys}


def run_rayoptics(st: OpticsStudy, n_rings=12):
    from rayoptics.environment import OpticalModel, PupilSpec, FieldSpec, WvlSpec
    from rayoptics.raytr.trace import trace_base
    opm = OpticalModel()
    sm, osp = opm["seq_model"], opm["optical_spec"]
    osp["pupil"] = PupilSpec(osp, key=["object", "epd"], value=st.epd)
    osp["fov"] = FieldSpec(osp, key=["object", "angle"], flds=[st.field_deg])
    osp["wvls"] = WvlSpec([(st.wavelength_nm, 1.0)], ref_wl=0)
    opm.radius_mode = True
    sm.gaps[0].thi = 1e10
    for i, s in enumerate(st.surfaces):
        r = s["radius"] if s["radius"] else 0.0
        mat = s["material"]
        th = s["thickness"]
        if mat and mat.lower() != "air":
            n = _num(mat)
            sm.add_surface([r, th, n] if n else [r, th, mat, "Schott"])
        else:
            sm.add_surface([r, th])
        if i == st.stop:
            sm.set_stop()
    opm.update_model()
    fod = opm["analysis_results"]["parax_data"].fod
    efl, bfl = float(fod.efl), float(fod.bfl)
    sm.gaps[-1].thi = bfl                               # image plane at the paraxial focus
    opm.update_model()
    fld = osp["fov"].fields[0]
    wvl = osp["wvls"].central_wvl
    pts = [(0.0, 0.0)]
    for k in range(1, n_rings + 1):
        rr = k / n_rings
        m = 6 * k
        for j in range(m):
            a = 2 * math.pi * j / m
            pts.append((rr * math.cos(a), rr * math.sin(a)))
    xy = []
    for px, py in pts:
        ray = trace_base(opm, [px, py], fld, wvl)[0]
        p = ray[-1][0]
        xy.append((p[0], p[1]))
    xy = np.array(xy)
    rms = float(np.sqrt(np.mean(((xy - xy.mean(0)) ** 2).sum(1))))
    return {"solver": "ray-optics", "efl": efl, "bfl": bfl, "rms_spot_um": rms * 1000.0}


SOLVERS = {"Optiland": run_optiland, "ray-optics": run_rayoptics}
TOL = {"efl": 1e-4, "bfl": 1e-4, "rms_spot_um": 0.02}
LABELS = {"efl": "Effective focal length (mm)", "bfl": "Back focal length (mm)",
          "rms_spot_um": "RMS spot radius at paraxial focus (um)"}


def verdict(results):
    rows, worst = [], 0.0
    for k in ("efl", "bfl", "rms_spot_um"):
        vals = [r.get(k) for r in results]
        v = [x for x in vals if x is not None]
        sp = (max(v) - min(v)) / (max(abs(x) for x in v) or 1) if len(v) >= 2 else None
        if sp is not None:
            worst = max(worst, sp / TOL[k])
        rows.append((LABELS[k], vals, sp, TOL[k]))
    status = "single" if len(results) < 2 else ("verified" if worst <= 1 else "disagree")
    return status, [r["solver"] for r in results], rows
