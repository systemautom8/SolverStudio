"""Illumination study: light sources given in lumens, mirrors, matte reflective surfaces and lenses applied to the
parts of a CAD model, and flat targets where the illuminance (lux) is measured.

Solved by two independent light tracers (illum_trace: SolverStudio's own; illum_mitsuba: Mitsuba 3) and checked
against exact answers in tests/bench_illumination.py. Options (both tracers alike):
  * colour (study.colour): the light is split into 5 nm wavelength bands from each source's spectrum (equal-energy
    white, a blackbody, or one wavelength); N-BK7 and fused silica then disperse (Sellmeier), the targets give the
    colour (CIE x, y) as well as the illuminance. Off: one colour, every glass at its catalogue n_d (587.56 nm);
  * polarisation (study.polarized): s and p followed through every lens surface. Off: every surface reflects the
    average of its s and p Fresnel reflectances - exact for one surface; light that meets several tilted surfaces in a
    row is slightly off (an N-BK7 plate at 45 deg passes 0.9001 of the light instead of 0.9033, -0.36 %).
What the model leaves out:
  * absorption inside lenses (clear glass) and scattering by rough surfaces (mirrors are perfectly specular, matte
    surfaces perfectly Lambertian).
Every constant below is quoted with its source in docs/research_illumination.md (section 7: summary table)."""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

SOURCE_TYPES = {
    "lambert": "Emitting face(s): LED or lamp surface (Lambertian)",
    "beam": "Emitting face(s): parallel beam (sunlight, laser, collimated)",
    "point": "Point: bare bulb, equal in all directions",
    "ies": "Point: luminaire from its photometric file (IES LM-63, type C)",
}

# name: (n_d, source note) - refractive index at 587.56 nm (float glass: 589.3 nm) from the maker's data sheet
GLASSES = {
    "N-BK7 (SCHOTT optical glass)": (1.5168, "SCHOTT N-BK7 data sheet (01-Dec-2023): nd = 1.51680"),
    "Fused silica (Heraeus Suprasil)": (1.4585, "Heraeus 'Quartz Glass for Optics' (12.2019): nd at 587.56 nm, "
                                                "20 C = 1.4585 (Suprasil family)"),
    "PMMA / acrylic (PLEXIGLAS)": (1.491, "PLEXIGLAS GS/XT technical information 211-1 (04/25): refractive index "
                                          "nD20 = 1.491 (ISO 489); Sultanova et al. 2009: 1.491 at 587.6 nm"),
    "Polycarbonate": (1.585, "Sultanova, Kasarova, Nikolov, Acta Phys. Pol. A 116, 585 (2009): PC 1.585 at "
                             "587.6 nm, 20 C (a SABIC LEXAN OQ4320 sheet gives 1.586, ISO 489)"),
    "Float (window) glass (Pilkington)": (1.523, "Pilkington technical bulletin ATS-129 (04/2025): index of "
                                                 "refraction 1.523 at 589.3 nm (sodium D line)"),
}

# name: (reflectance, source note) - specular (mirror) reflectance over the visible band, the vendor's minimum
MIRRORS = {
    "Protected aluminium mirror": (0.85, "Edmund Optics 'Metallic Mirror Coatings': protected aluminium "
                                         "Ravg > 85 % over 400-700 nm"),
    "Enhanced aluminium mirror": (0.95, "Edmund Optics 'Metallic Mirror Coatings': enhanced aluminium "
                                        "Ravg > 95 % over 450-650 nm"),
    "Protected silver mirror": (0.98, "Edmund Optics 'Metallic Mirror Coatings': protected silver "
                                      "Ravg > 98 % over 450-800 nm"),
    "Lighting reflector sheet (Alanod MIRO 4)": (0.94, "Alanod MIRO 4 data sheet: total light reflection > 94 % "
                                                       "(DIN 5036-3, 8 deg), of which diffuse < 12 % - modelled "
                                                       "here as all specular"),
    "Silver reflector sheet (Alanod MIRO-SILVER 4)": (0.98, "Alanod MIRO-SILVER 4 data sheet: total light "
                                                            "reflection >= 98 % (diffuse <= 12 %) - modelled here "
                                                            "as all specular"),
}

# name: (reflectance, source note) - matte (Lambertian) reflectance in the visible band
DIFFUSE = {
    "Spectralon reflectance standard (Labsphere)": (0.99, "Labsphere Spectralon tech guide: reflectance generally "
                                                          "> 99 % from 400 to 1500 nm (its table: 0.98 at 400 nm)"),
    "Barium sulphate coating (Labsphere Spectraflect)": (0.98, "Labsphere reflectance coatings guide (2024): > 98 % "
                                                               "from 400 to 1100 nm above 0.4 mm (2019 sheet: > 96 %)"),
    "Flat white paint (LRV 92)": (0.92, "Sherwin-Williams Premium Ceiling Paint, flat white, data sheet 10/2023: "
                                        "Light Reflectance Value 92 (LRV = CIE Y, a luminous reflectance); treated "
                                        "as Lambertian (no source gives its angular behaviour)"),
}

CUSTOM = "Custom value"


# glasses with dispersion data (illum_spectra.GLASSES, Sellmeier); the others keep their n_d at every wavelength
GLASS_DISPERSION = {"N-BK7 (SCHOTT optical glass)": "N-BK7", "Fused silica (Heraeus Suprasil)": "Fused silica"}


@dataclass
class LightSource:
    name: str = "Light source 1"
    kind: str = "lambert"                      # SOURCE_TYPES key
    lumens: float = 1000.0
    faces: list = field(default_factory=list)
    position: list = field(default_factory=lambda: [0.0, 0.0, 0.0])
    spectrum: str = "white"                    # illum_spectra.SPECTRA key - used when the study follows colour
    spectrum_value: float = 0.0                # blackbody temperature K / wavelength nm
    # "ies": the photometric file, the lamp's downward (nadir) axis and its zero-degree horizontal axis (the length
    # of the luminaire); the study's lumens scale the file's distribution
    ies_path: str = ""
    aim: list = field(default_factory=lambda: [0.0, 0.0, -1.0])
    zero_axis: list = field(default_factory=lambda: [1.0, 0.0, 0.0])

    def describe(self):
        import os as _os
        where = (f"point at ({', '.join(f'{x:g}' for x in self.position)}) mm" if self.kind in ("point", "ies")
                 else f"{len(self.faces)} face(s)" + (", parallel beam" if self.kind == "beam" else ""))
        if self.kind == "ies":
            where += f", {_os.path.basename(self.ies_path) or 'no file'}"
        col = {"blackbody": f", blackbody {self.spectrum_value:g} K", "mono": f", {self.spectrum_value:g} nm"}.get(
            self.spectrum, "")
        return f"{self.name}: {self.lumens:g} lm, {where}{col}"


@dataclass
class SurfaceSet:
    name: str = "Mirror 1"
    kind: str = "mirror"                       # "mirror" (specular) | "diffuse" (matte)
    faces: list = field(default_factory=list)
    reflectance: float = 0.9
    preset: str = CUSTOM

    def describe(self):
        return f"{self.name}: {self.reflectance * 100:.4g} %, {len(self.faces)} face(s)"


@dataclass
class Lens:
    name: str = "Lens 1"
    bodies: list = field(default_factory=list)
    glass: str = "N-BK7 (SCHOTT optical glass)"
    n: float = 1.5168

    def describe(self):
        return f"{self.name}: {self.glass.split(' (')[0]}, n = {self.n:.5g}, {len(self.bodies)} bod{'y' if len(self.bodies) == 1 else 'ies'}"


@dataclass
class Target:
    name: str = "Target 1"
    faces: list = field(default_factory=list)

    def describe(self):
        return f"{self.name}: {len(self.faces)} face(s)"


@dataclass
class IllumStudy:
    name: str = "Illumination 1"
    geometry: dict = field(default_factory=dict)
    sources: list = field(default_factory=list)
    mirrors: list = field(default_factory=list)
    diffuse: list = field(default_factory=list)
    lenses: list = field(default_factory=list)
    targets: list = field(default_factory=list)
    rays: int = 2_000_000                      # photons for the SolverStudio tracer (Mitsuba gets half)
    cells: int = 60                            # map cells across the longer side of a target
    seed: int = 1
    # follow the light's polarisation through the lens surfaces (Fresnel s and p separately): both tracers then
    # carry a Stokes vector; Mitsuba's side runs the app's light loop on Mitsuba's Mueller functions (illum_jit)
    polarized: bool = False
    # split the light into wavelengths (source spectra, glass dispersion, target colour) - see the module text
    colour: bool = False


# ------------------------------------------------------------------ outputs and the cross-check
TOL = {"light on the target (lm)": 0.02, "average illuminance (lux)": 0.02,
       "peak illuminance (lux)": 0.05,
       # colour runs: the target's average chromaticity (1 % of x or y - about 0.004 at white)
       "colour x (CIE 1931)": 0.01, "colour y (CIE 1931)": 0.01}
NOISE_FACTOR = 3.0          # a comparison needs 3 x its statistical uncertainty to fit inside the tolerance


def patch_cells(tg):
    """Side of the square patch (in cells) the peak and uniformity are taken on: a tenth of the target's longer
    side, at least 3 cells - one cell holds too few photons to be checked, the patch holds about 1 % of the target."""
    return max(3, int(round(max(tg.nu, tg.nv) / 10.0)))


def _box(a, p):
    """Sums over every p x p window that lies inside the grid (integral image); shape (nv - p + 1, nu - p + 1)."""
    a = np.nan_to_num(np.asarray(a, float))
    c = np.zeros((a.shape[0] + 1, a.shape[1] + 1))
    c[1:, 1:] = a.cumsum(0).cumsum(1)
    return c[p:, p:] - c[:-p, p:] - c[p:, :-p] + c[:-p, :-p]


def _patches(tg, flux, se=None):
    if getattr(tg, "curved", False):          # a curved target's cells are already patches of ~1 % of its area
        return np.ones(np.shape(flux), bool), np.asarray(flux, float), tg.cov, (se ** 2 if se is not None else None)
    p = min(patch_cells(tg), tg.nu, tg.nv)
    full = tg.cov >= 0.999 * tg.du * tg.dv
    ok = _box(full.astype(float), p) >= p * p - 0.5                # patches the target covers completely
    if not ok.any():
        return None
    fs, cs = _box(flux, p), _box(tg.cov, p)
    ss = _box(se ** 2, p) if se is not None else None
    return ok, fs, cs, ss


def peak(tg, flux, se):
    """Peak illuminance (lux) over square patches of patch_cells(tg) cells fully on the target, and its standard
    error."""
    r = _patches(tg, flux, se)
    if r is None:
        return float("nan"), float("nan")
    ok, fs, cs, ss = r
    e = np.where(ok, fs / np.where(cs > 0, cs, 1.0), -np.inf) * 1e6
    i = np.unravel_index(int(np.argmax(e)), e.shape)
    return float(e[i]), float(np.sqrt(ss[i]) / cs[i] * 1e6)


def uniformity(tg, flux):
    """Minimum over average illuminance of the patches fully on the target (a lighting-design figure)."""
    r = _patches(tg, flux)
    if r is None:
        return float("nan")
    ok, fs, cs, _ss = r
    e = fs[ok] / cs[ok]
    return float(e.min() / e.mean()) if e.mean() > 0 else float("nan")


def key_outputs(scene, res):
    """{output: (value, standard error or None)} for one solver's result."""
    out = {}
    tot = 0.0
    for k, tg in enumerate(scene.targets):
        f, s = res.target_flux[k], res.target_se[k]
        tot += f
        nm = tg.name.strip("'")
        out[f"{nm}: light on the target (lm)"] = (f, s)
        out[f"{nm}: average illuminance (lux)"] = (f / tg.area * 1e6, s / tg.area * 1e6)
        out[f"{nm}: peak illuminance (lux)"] = peak(tg, res.maps[k], res.maps_se[k])
        out[f"{nm}: uniformity (min / average)"] = (uniformity(tg, res.maps[k]), None)
        if getattr(res, "chroma", None) is not None:
            (x, y), (sx, sy) = res.chroma[k], res.chroma_se[k]
            out[f"{nm}: colour x (CIE 1931)"] = (x, sx if np.isfinite(sx) else None)
            out[f"{nm}: colour y (CIE 1931)"] = (y, sy if np.isfinite(sy) else None)
    out["share of the source light that reaches the targets (%)"] = (100.0 * tot / scene.lumens_total, None)
    return out


def tol_for(key):
    for k, v in TOL.items():
        if key.endswith(k):
            return v
    return None


def verdict(scene, results):
    """(status, solver names, rows). status: verified | disagree | noisy | single.
    rows: (output, [values], spread, tol, noise) - noise = relative standard error of the difference."""
    outs = [key_outputs(scene, r) for r in results]
    names = [r.solver for r in results]
    keys = list(outs[0].keys()) if outs else []
    rows, worst, noisy = [], 0.0, False
    real_miss, lone = False, False
    for k in keys:
        vals = [o[k][0] for o in outs]
        ses = [o[k][1] for o in outs]
        tol = tol_for(k)
        spread = noise = None
        v = [x for x in vals if x is not None and np.isfinite(x)]
        if len(v) >= 2:
            ref = max(abs(x) for x in v) or 1.0
            spread = (max(v) - min(v)) / ref
            if all(s is not None for s in ses):
                noise = float(np.sqrt(sum(s * s for s in ses))) / ref
            if tol:
                worst = max(worst, spread / tol)
                row_noisy = noise is not None and NOISE_FACTOR * noise > tol
                noisy |= row_noisy
                # out of tolerance on a row measured precisely enough: a real disagreement, whatever other rows'
                # noise (found 2026-12-13: one noisy row turned a 20 % disagreement into "too few rays")
                real_miss |= spread > tol and not row_noisy
        elif tol and len(v) == 1 and len(results) >= 2:
            lone = True                         # a scored output only one tracer gave
        rows.append((k, vals, spread, tol, noise))
    if len(results) < 2:
        status = "single"
    elif real_miss:
        status = "disagree"
    elif noisy:
        status = "noisy"
    elif worst > 1.0 or lone:
        status = "disagree"
    else:
        status = "verified"
    return status, names, rows
