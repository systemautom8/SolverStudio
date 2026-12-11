"""Total cross sections of the shield materials from the nuclear data the codes load - the Windows counterpart of
xs_lib.py (which needs OpenMC's Python API, Linux only). Runs with the Windows solver pack's Python:
    python xs_native.py job.json out.json
Same job and output as xs_lib.py:
  neutron  Sigma_t of ENDF/B-VIII.0 at 294 K (OpenMC's HDF5 files, read by endf_data.py exactly as OpenMC's API does)
           and of G4NDL 4.7.1 (Geant4's HP data files, the Geant4 material's isotopes - geant4_pybind)
  photon   mu with and without coherent scattering of ENDF/B-VIII.0 (OpenMC's photo-atomic HDF5 files)
job: {"particle": "neutron"|"photon", "energy_mev": E, "cross_sections": path of cross_sections.xml,
      "materials": {key: {"elements": {El: atoms}, "density": g/cm3, "g4": "G4_name" or null}}}
"""
import json
import os
import sys
import zlib

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import endf_data as ED  # noqa: E402

G4_NAMES = {1: "Hydrogen", 6: "Carbon", 8: "Oxygen", 13: "Aluminum", 26: "Iron", 82: "Lead"}


def _g4ndl_dir():
    d = os.environ.get("G4NEUTRONHPDATA")
    if d and os.path.isdir(d):
        return d
    base = os.environ.get("GEANT4_DATA_DIR") or os.path.expanduser("~/.geant4_pybind")
    cands = sorted(x for x in os.listdir(base) if x.startswith("G4NDL"))
    return os.path.join(base, cands[-1])


def _g4_vec(path):
    toks = zlib.decompress(open(path, "rb").read()).decode().split()
    n = int(toks[2])                                    # two header integers, the point count, then (E eV, xs b)
    v = np.array(toks[3:3 + 2 * n], float).reshape(n, 2)
    return v[:, 0], v[:, 1]


def g4ndl_isotope(Z, A, E):
    """sigma_t (b) of one isotope at E (eV) from the G4NDL files, and which files were used (as xs_lib.py)."""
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


def g4ndl_neutron(elements, density, g4name, E):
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
        for j in range(elm.GetNumberOfIsotopes()):
            iso = elm.GetIsotope(j)
            Z, N = int(iso.GetZ()), int(iso.GetN())
            ab = nist.GetIsotopeAbundance(Z, N)
            s, used = g4ndl_isotope(Z, N, E)
            rows.append({"isotope": f"{elm.GetSymbol()}{N}", "atoms_per_bcm": n_el * ab, "abundance": ab,
                         "sigma_b": s, "files": used})
            total += n_el * ab * s
    return total, rows, mat.GetDensity() / (G.g / G.cm3)


def main(job_path, out_path):
    job = json.load(open(job_path, encoding="utf-8"))
    E = float(job["energy_mev"]) * 1e6
    lib = ED.Library(job["cross_sections"])
    out = {"energy_mev": job["energy_mev"], "particle": job["particle"], "materials": {}, "reader": "endf_data (h5py)"}
    for key, m in job["materials"].items():
        if job["particle"] == "neutron":
            st, rows = lib.neutron_sigma_t(m["elements"], m["density"], E)
            r = {"endf": st, "endf_nuclides": rows}
            try:
                sg, grows, rho_g4 = g4ndl_neutron(m["elements"], m["density"], m.get("g4"), E)
                r.update({"g4ndl": sg, "g4ndl_isotopes": grows, "g4_density": rho_g4, "g4ndl_dir": _g4ndl_dir()})
            except Exception as e:  # noqa: BLE001 - the G4NDL figure is information; the exact answer is the ENDF one
                r["g4ndl_error"] = f"{type(e).__name__}: {e}"
            out["materials"][key] = r
        else:
            mu, mu_nc, parts, rows = lib.photon_mu(m["elements"], m["density"], E)
            out["materials"][key] = {"endf": mu, "endf_nc": mu_nc, "parts": parts, "elements": rows}
    json.dump(out, open(out_path, "w", encoding="utf-8"), indent=1)
    print("done")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
