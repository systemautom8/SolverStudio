"""Total cross sections of the shield materials from the nuclear data the two codes load - runs INSIDE WSL, 'rad' env.
    python xs_lib.py job.json out.json

These are the exact attenuation coefficients of each data set (no Monte Carlo):

neutron  Sigma_t (1/cm) from the ENDF/B-VIII.0 HDF5 files OpenMC loads, at 294 K: the sum of the non-redundant
         reactions of each nuclide (how OpenMC builds its total), linear in energy between the file's points; atom
         densities as OpenMC computes them from g/cm3 (natural abundances, atomic weight ratio x neutron mass).
         And Sigma_t from G4NDL 4.7.1, the data of Geant4's high-precision (HP) neutron models: elastic + inelastic
         + capture (+ fission) of each isotope, linear between points, a missing isotope replaced by the element's
         natural file ('nat') when there is one, the isotope mix and atom densities of the Geant4 material.
photon   mu (1/cm) with and without coherent (Rayleigh) scattering from the ENDF/B-VIII.0 photo-atomic HDF5 files
         OpenMC loads (coherent + incoherent + photoelectric + pair; log-log between points as OpenMC does).

job: {"particle": "neutron"|"photon", "energy_mev": E, "cross_sections": path,
      "materials": {key: {"elements": {El: atoms}, "density": g/cm3, "g4": "G4_name" or null}}}
"""
import json
import os
import sys
import zlib

import numpy as np
import openmc
import openmc.data

job = json.load(open(sys.argv[1]))
E = float(job["energy_mev"]) * 1e6                      # eV
xs_path = os.path.expanduser(job["cross_sections"])
openmc.config["cross_sections"] = xs_path
LIB = openmc.data.DataLibrary.from_xml(xs_path)
N_AVOGADRO = 0.602214076                                # 1e24 / mol, OpenMC 0.15.3 constants.h (CODATA 2018)
MASS_NEUTRON = 1.00866491595                            # amu, OpenMC's constants.h
G4_NAMES = {1: "Hydrogen", 6: "Carbon", 8: "Oxygen", 13: "Aluminum", 26: "Iron", 82: "Lead"}


def _path(name, kind):
    for lib in LIB.libraries:
        if lib["type"] == kind and name in lib["materials"]:
            return lib["path"]
    raise KeyError(f"{name} ({kind}) is not in {xs_path}")


def openmc_nuclides(elements, density):
    """The material as OpenMC expands it: [(nuclide, atoms/b-cm)] (C++ normalisation, AWR x neutron mass)."""
    m = openmc.Material()
    for el, n in elements.items():
        m.add_element(el, float(n), "ao")
    nucs = [(nt.name, nt.percent) for nt in m.nuclides]
    awr = {nm: openmc.data.IncidentNeutron.from_hdf5(_path(nm, "neutron")).atomic_weight_ratio for nm, _ in nucs}
    tot = sum(f for _, f in nucs)
    x = {nm: f / tot for nm, f in nucs}
    n_tot = density * N_AVOGADRO / MASS_NEUTRON / sum(x[nm] * awr[nm] for nm in x)
    return [(nm, x[nm] * n_tot) for nm, _ in nucs], awr


def endf_neutron(elements, density):
    nucs, _awr = openmc_nuclides(elements, density)
    rows, total = [], 0.0
    for nm, n in nucs:
        d = openmc.data.IncidentNeutron.from_hdf5(_path(nm, "neutron"))
        T = min(d.temperatures, key=lambda t: abs(float(t.rstrip("K")) - 294.0))
        s = sum(float(rx.xs[T](E)) for mt, rx in d.reactions.items() if not rx.redundant and T in rx.xs)
        rows.append({"nuclide": nm, "atoms_per_bcm": n, "sigma_b": s, "temperature": T})
        total += n * s
    return total, rows


def endf_photon(elements, density):
    nucs, _awr = openmc_nuclides(elements, density)
    per_el = {}
    for nm, n in nucs:
        el = openmc.data.zam(nm)[0]
        per_el[el] = per_el.get(el, 0.0) + n
    tot = {"coherent": 0.0, "incoherent": 0.0, "photoelectric": 0.0, "pair": 0.0}
    rows = []
    for Z, n in per_el.items():
        sym = openmc.data.ATOMIC_SYMBOL[Z]
        d = openmc.data.IncidentPhoton.from_hdf5(_path(sym, "photon"))
        part = {"coherent": float(d.reactions[502].xs(E)) if 502 in d.reactions else 0.0,
                "incoherent": float(d.reactions[504].xs(E)) if 504 in d.reactions else 0.0,
                "photoelectric": sum(float(rx.xs(E)) for mt, rx in d.reactions.items() if 534 <= mt <= 572),
                "pair": sum(float(d.reactions[mt].xs(E)) for mt in (515, 517) if mt in d.reactions)}
        rows.append({"element": sym, "atoms_per_bcm": n, **{k + "_b": v for k, v in part.items()}})
        for k, v in part.items():
            tot[k] += n * v
    mu = sum(tot.values())
    return mu, mu - tot["coherent"], tot, rows


# ---- G4NDL (Geant4 HP neutron data)
def _g4ndl_dir():
    d = os.environ.get("G4NEUTRONHPDATA")
    if d and os.path.isdir(d):
        return d
    base = os.path.expanduser("~/.geant4_pybind")
    cands = sorted(x for x in os.listdir(base) if x.startswith("G4NDL"))
    return os.path.join(base, cands[-1])


def _g4_vec(path):
    toks = zlib.decompress(open(path, "rb").read()).decode().split()
    n = int(toks[2])                                    # two header integers, the point count, then (E eV, xs b)
    v = np.array(toks[3:3 + 2 * n], float).reshape(n, 2)
    return v[:, 0], v[:, 1]


def g4ndl_isotope(Z, A):
    """sigma_t (b) of one isotope at E from the G4NDL files, and which files were used."""
    g = _g4ndl_dir()
    nm = G4_NAMES[Z]
    s, used = 0.0, []
    for ch in ("Elastic", "Inelastic", "Capture", "Fission"):
        d = os.path.join(g, ch, "CrossSection")
        p = os.path.join(d, f"{Z}_{A}_{nm}.z")
        if not os.path.exists(p):
            p = os.path.join(d, f"{Z}_nat_{nm}.z")
        if not os.path.exists(p):
            used.append(f"{ch}: none")
            continue
        e, x = _g4_vec(p)
        s += float(np.interp(E, e, x, left=0.0, right=0.0))
        used.append(f"{ch}: {os.path.basename(p)}")
    return s, used


def g4ndl_neutron(elements, density, g4name):
    """Sigma_t (1/cm) of the Geant4 material (NIST name, or built from atoms + density) from G4NDL."""
    import geant4_pybind as G
    nist = G.G4NistManager.Instance()
    if g4name:
        mat = nist.FindOrBuildMaterial(g4name)
    else:
        mat = G.G4Material(f"mat_{abs(hash(json.dumps(elements, sort_keys=True))) % 10 ** 8}",
                           density * G.g / G.cm3, len(elements))
        for el, n in elements.items():
            mat.AddElement(nist.FindOrBuildElement(el), int(n))
    nv = mat.GetVecNbOfAtomsPerVolume()
    rows, total = [], 0.0
    for i in range(mat.GetNumberOfElements()):
        elm = mat.GetElement(i)
        n_el = nv[i] * G.cm3 * 1e-24                      # atoms / b-cm
        # (geant4_pybind returns only the first value of G4Element::GetRelativeAbundanceVector(); a NIST element's
        # isotope mix is the NIST natural abundance, which G4NistManager gives isotope by isotope)
        for j in range(elm.GetNumberOfIsotopes()):
            iso = elm.GetIsotope(j)
            Z, N = int(iso.GetZ()), int(iso.GetN())
            ab = nist.GetIsotopeAbundance(Z, N)
            s, used = g4ndl_isotope(Z, N)
            rows.append({"isotope": f"{elm.GetSymbol()}{N}", "atoms_per_bcm": n_el * ab, "abundance": ab,
                         "sigma_b": s, "files": used})
            total += n_el * ab * s
    return total, rows, mat.GetDensity() / (G.g / G.cm3)


out = {"energy_mev": job["energy_mev"], "particle": job["particle"], "materials": {}}
for key, m in job["materials"].items():
    if job["particle"] == "neutron":
        st, rows = endf_neutron(m["elements"], m["density"])
        r = {"endf": st, "endf_nuclides": rows}
        try:
            sg, grows, rho_g4 = g4ndl_neutron(m["elements"], m["density"], m.get("g4"))
            r.update({"g4ndl": sg, "g4ndl_isotopes": grows, "g4_density": rho_g4, "g4ndl_dir": _g4ndl_dir()})
        except Exception as e:  # noqa: BLE001 - the G4NDL figure is information; the exact answer is the ENDF one
            r["g4ndl_error"] = f"{type(e).__name__}: {e}"
        out["materials"][key] = r
    else:
        mu, mu_nc, parts, rows = endf_photon(m["elements"], m["density"])
        out["materials"][key] = {"endf": mu, "endf_nc": mu_nc, "parts": parts, "elements": rows}
json.dump(out, open(sys.argv[2], "w"), indent=1)
print("done")
