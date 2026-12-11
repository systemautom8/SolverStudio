"""Make the small ENDF/B-VIII.0 data set the Windows solver pack carries for the radiation study (self-contained, any
Python with h5py and numpy; used when the pack is built, never by the program at run time):

    python endf_subset.py <OpenMC HDF5 library folder (has cross_sections.xml)> <out folder>

From OpenMC's official ENDF/B-VIII.0 HDF5 library (https://openmc.org/data/):
  photon/<El>.h5   the photo-atomic files of the shield elements, copied whole (cross sections, form factors, scattering
                   functions, subshells with their atomic relaxation) - SolverStudio's own photon Monte Carlo
                   (radiation/own_mc.py) and the exact attenuation coefficients (radiation/endf_xs.py) read them
  neutron/<Nuc>.h5 the incident-neutron files of the shield nuclides, but only what the exact neutron answer needs: the
                   nuclide's attributes (Z, A, atomic weight ratio), the 294 K energy grid and every reaction's 294 K cross
                   section with its attributes (MT, redundant, threshold) - the same bytes as the full file for those
                   data sets; angular / energy distributions and the other temperatures are left out
  cross_sections.xml listing exactly these files
"""
import os
import shutil
import sys

import h5py

NEUTRON = ["H1", "H2", "C12", "C13", "O16", "O17", "O18", "Al27", "Fe54", "Fe56", "Fe57", "Fe58", "Pb204", "Pb206",
           "Pb207", "Pb208"]
PHOTON = ["H", "C", "O", "Al", "Fe", "Pb"]
TEMP = "294K"


def neutron_subset(src, dst, name):
    with h5py.File(src, "r") as fi, h5py.File(dst, "w") as fo:
        for k, v in fi.attrs.items():
            fo.attrs[k] = v
        gi = fi[name]
        go = fo.create_group(name)
        for k, v in gi.attrs.items():
            go.attrs[k] = v
        go.create_group("energy")
        gi.copy(gi["energy"][TEMP], go["energy"], name=TEMP)
        if "kTs" in gi and TEMP in gi["kTs"]:
            go.create_group("kTs")
            gi.copy(gi["kTs"][TEMP], go["kTs"], name=TEMP)
        ro = go.create_group("reactions")
        for rname, rg in gi["reactions"].items():
            r2 = ro.create_group(rname)
            for k, v in rg.attrs.items():
                r2.attrs[k] = v
            if TEMP in rg:
                t2 = r2.create_group(TEMP)
                rg.copy(rg[TEMP]["xs"], t2, name="xs")


def main(lib, out):
    os.makedirs(os.path.join(out, "neutron"), exist_ok=True)
    os.makedirs(os.path.join(out, "photon"), exist_ok=True)
    lines = ["<?xml version='1.0' encoding='UTF-8'?>", "<cross_sections>"]
    for n in NEUTRON:
        neutron_subset(os.path.join(lib, "neutron", f"{n}.h5"), os.path.join(out, "neutron", f"{n}.h5"), n)
        lines.append(f'  <library materials="{n}" path="neutron/{n}.h5" type="neutron"/>')
    for e in PHOTON:
        shutil.copyfile(os.path.join(lib, "photon", f"{e}.h5"), os.path.join(out, "photon", f"{e}.h5"))
        lines.append(f'  <library materials="{e}" path="photon/{e}.h5" type="photon"/>')
    lines.append("</cross_sections>")
    with open(os.path.join(out, "cross_sections.xml"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("written", out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
