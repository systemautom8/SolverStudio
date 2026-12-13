"""ENDF/B-VIII.0 data in OpenMC's HDF5 format, read with h5py alone (no OpenMC) - self-contained, used on Windows where
OpenMC does not exist: by xs_native.py (the exact attenuation coefficients) and own_mc.py (SolverStudio's own photon
Monte Carlo). Reproduces what radiation/xs_lib.py computes with OpenMC's Python API in WSL (checked to 1e-12, see
tests/bench_radiation_own_mc.py):

  materials   OpenMC's add_element: natural abundances (OpenMC 0.15.3 data.py, IUPAC 2013: Meija, Coplen et al.,
              Pure Appl. Chem. 88 (2016) 293), every nuclide of the element that the library has, atom densities from
              g/cm3 with the atomic weight ratio x neutron mass (OpenMC's constants.h)
  neutrons    Sigma_t at 294 K: the sum of the non-redundant reactions, linear in energy between the file's points
              (OpenMC's Tabulated1D, interpolation 2, values clamped outside the table)
  photons     mu with and without coherent scattering: coherent + incoherent + photoelectric (sum of the subshells) +
              pair (nuclear and electron field), log-log between the file's points with zeros replaced by exp(-500)
              (OpenMC's IncidentPhoton.from_hdf5)
"""
from __future__ import annotations

import math
import os
import xml.etree.ElementTree as ET

import numpy as np

N_AVOGADRO = 0.602214076            # 1e24 / mol, OpenMC 0.15.3 include/openmc/constants.h (CODATA 2018)
MASS_NEUTRON = 1.00866491595        # u, OpenMC 0.15.3 include/openmc/constants.h
# natural abundances (atom fractions) of the shield elements, OpenMC 0.15.3 openmc/data/data.py NATURAL_ABUNDANCE
# ("Isotopic abundances from Meija J, Coplen T B, et al, 'Isotopic compositions of the elements 2013 (IUPAC
# Technical Report)', Pure. Appl. Chem. 88 (3), pp. 293-306 (2013)")
NATURAL_ABUNDANCE = {
    "H": {"H1": 0.99984426, "H2": 0.00015574},
    "C": {"C12": 0.988922, "C13": 0.011078},
    "O": {"O16": 0.9976206, "O17": 0.000379, "O18": 0.0020004},
    "Al": {"Al27": 1.0},
    "Fe": {"Fe54": 0.05845, "Fe56": 0.91754, "Fe57": 0.02119, "Fe58": 0.00282},
    "Pb": {"Pb204": 0.014, "Pb206": 0.241, "Pb207": 0.221, "Pb208": 0.524},
}
Z_OF = {"H": 1, "C": 6, "O": 8, "Al": 13, "Fe": 26, "Pb": 82}
LOG_ZERO = -500.0                   # OpenMC: "Replace zero elements to small non-zero to enable log-log"


def _h5():
    import h5py
    return h5py


class Library:
    """An OpenMC cross_sections.xml and the files it lists."""

    def __init__(self, xml_path):
        self.xml = os.path.abspath(os.path.expanduser(xml_path))
        self.base = os.path.dirname(self.xml)
        self.paths = {}
        for lib in ET.parse(self.xml).getroot().findall("library"):
            for m in lib.get("materials", "").split():
                self.paths[(m, lib.get("type"))] = os.path.join(self.base, lib.get("path"))
        self._awr = {}

    def path(self, name, kind):
        try:
            return self.paths[(name, kind)]
        except KeyError:
            raise KeyError(f"{name} ({kind}) is not in {self.xml}") from None

    def has(self, name, kind):
        return (name, kind) in self.paths

    def awr(self, nuclide):
        if nuclide not in self._awr:
            with _h5().File(self.path(nuclide, "neutron"), "r") as f:
                self._awr[nuclide] = float(f[nuclide].attrs["atomic_weight_ratio"])
        return self._awr[nuclide]

    # ------------------------------------------------------------------ materials
    def nuclides(self, elements, density):
        """[(nuclide, atoms/b-cm)] as OpenMC builds the material (add_element(el, atoms, 'ao') + set_density)."""
        pairs = []
        for el, n in elements.items():
            for nuc, ab in NATURAL_ABUNDANCE[el].items():
                if self.has(nuc, "neutron"):
                    pairs.append((nuc, float(n) * ab))
        tot = sum(f for _n, f in pairs)
        x = [(nm, f / tot) for nm, f in pairs]
        n_tot = density * N_AVOGADRO / MASS_NEUTRON / sum(f * self.awr(nm) for nm, f in x)
        return [(nm, f * n_tot) for nm, f in x]

    def element_densities(self, elements, density):
        """{element symbol: atoms/b-cm} - the nuclides of each element summed (how OpenMC's photon physics sees them)."""
        out = {}
        for nm, n in self.nuclides(elements, density):
            el = nm.rstrip("0123456789")
            out[el] = out.get(el, 0.0) + n
        return out

    # ------------------------------------------------------------------ neutrons
    def neutron_sigma(self, nuclide, e_ev, temp="294K"):
        """Microscopic total (b) at e_ev: sum of the non-redundant reactions at the temperature (lin-lin, clamped)."""
        with _h5().File(self.path(nuclide, "neutron"), "r") as f:
            g = f[nuclide]
            temps = list(g["energy"].keys())
            T = min(temps, key=lambda t: abs(float(t.rstrip("K")) - float(temp.rstrip("K"))))
            eg = g["energy"][T][()]
            s = 0.0
            for _rn, rg in g["reactions"].items():
                if int(rg.attrs.get("redundant", 0)) or T not in rg:
                    continue
                ds = rg[T]["xs"]
                thr = int(ds.attrs.get("threshold_idx", 0))
                s += _lin(eg[thr:thr + len(ds)], ds[()], e_ev)
            return s, T

    def neutron_sigma_t(self, elements, density, e_ev):
        rows, total = [], 0.0
        for nm, n in self.nuclides(elements, density):
            s, T = self.neutron_sigma(nm, e_ev)
            rows.append({"nuclide": nm, "atoms_per_bcm": n, "sigma_b": s, "temperature": T})
            total += n * s
        return total, rows

    # ------------------------------------------------------------------ photons
    def photon_parts(self, symbol, e_ev):
        """Microscopic coherent / incoherent / photoelectric (subshell sum) / pair cross sections (b) at e_ev."""
        with _h5().File(self.path(symbol, "photon"), "r") as f:
            g = f[symbol]
            E = g["energy"][()]
            part = {"coherent": _loglog(E, g["coherent"]["xs"][()], e_ev),
                    "incoherent": _loglog(E, g["incoherent"]["xs"][()], e_ev), "photoelectric": 0.0, "pair": 0.0}
            for sh in g["subshells"].values():
                ds = sh["xs"]
                thr = int(ds.attrs.get("threshold_idx", 0))
                if thr > 0 and e_ev < E[thr]:
                    continue                  # below this subshell's edge it has no cross section (as OpenMC's
                    #                           transport and own_mc; found 2026-12-13: clamped to its edge value)
                part["photoelectric"] += _loglog(E[thr:thr + len(ds)], ds[()], e_ev)
            for k in ("pair_production_electron", "pair_production_nuclear"):
                if k in g:
                    part["pair"] += _loglog(E, g[k]["xs"][()], e_ev)
            return part

    def photon_mu(self, elements, density, e_ev):
        """(mu, mu without coherent scattering, macroscopic parts, per-element rows), 1/cm."""
        tot = {"coherent": 0.0, "incoherent": 0.0, "photoelectric": 0.0, "pair": 0.0}
        rows = []
        for el, n in self.element_densities(elements, density).items():
            part = self.photon_parts(el, e_ev)
            rows.append({"element": el, "atoms_per_bcm": n, **{k + "_b": v for k, v in part.items()}})
            for k, v in part.items():
                tot[k] += n * v
        mu = sum(tot.values())
        return mu, mu - tot["coherent"], tot, rows


def _lin(x, y, e):
    """OpenMC Tabulated1D, linear-linear, scalar call: clamped to the end values outside the table."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    if e <= x[0]:
        return float(y[0])
    if e >= x[-1]:
        return float(y[-1])
    i = int(np.searchsorted(x, e, side="right")) - 1
    return float(y[i] + (e - x[i]) / (x[i + 1] - x[i]) * (y[i + 1] - y[i]))


def _loglog(x, y, e):
    """OpenMC Tabulated1D, log-log (zeros replaced by exp(-500)), scalar call: clamped outside the table."""
    x = np.asarray(x, float)
    y = np.array(y, float)
    y[y == 0.0] = math.exp(LOG_ZERO)
    if e <= x[0]:
        return float(y[0])
    if e >= x[-1]:
        return float(y[-1])
    i = int(np.searchsorted(x, e, side="right")) - 1
    return float(y[i] * math.exp(math.log(e / x[i]) / math.log(x[i + 1] / x[i]) * math.log(y[i + 1] / y[i])))


def default_library():
    """cross_sections.xml of the ENDF/B-VIII.0 subset: SOLVERSTUDIO_ENDF_HDF5 (a cross_sections.xml or its folder),
    else the Windows solver pack's nucdata folder; None when neither exists."""
    env = os.environ.get("SOLVERSTUDIO_ENDF_HDF5", "")
    cands = []
    if env:
        cands.append(env if env.lower().endswith(".xml") else os.path.join(env, "cross_sections.xml"))
    try:
        from ...core import native               # only when imported as part of SolverStudio
        p = native.path("nucdata")               # the pack's manifest entry, when it has one
        if p:
            cands.append(p)
        r = native.root()
        if r:
            cands.append(os.path.join(r, "nucdata", "endfb-viii.0-hdf5", "cross_sections.xml"))
    except ImportError:
        pass
    return next((c for c in cands if c and os.path.isfile(c)), None)
