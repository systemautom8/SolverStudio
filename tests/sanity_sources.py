"""Source sanity: every Python file compiles and every GUI / module package imports.
A syntax error in any of them means the app or a study type cannot start - this must run before anything else."""
import glob
import importlib
import os
import py_compile
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
os.chdir(ROOT)
bad = 0
files = [f for d in ("solverstudio", "impactstudio", "flowstudio", "tests") for f in glob.glob(d + "/**/*.py", recursive=True)]
for f in files:
    try:
        py_compile.compile(f, doraise=True)
    except py_compile.PyCompileError as e:
        bad += 1
        print("SYNTAX ERROR", f, str(e)[:300])
print(f"{len(files)} files compiled, {bad} with errors")
# scripts that run with their own interpreter - in WSL, or the Python of the Windows solver pack (core/native.py) -
# and import that interpreter's solver packages (dolfinx, meep, PyNEC, CSXCAD, openmc, geant4_pybind ...) at the top
WSL_ONLY = ("fenicsx_wsl", "fenicsx_nl", "fenicsx_axi", "getdp_axi", "pysph_case", "meep_dipole", "nec_dipole", "openems_dipole",
            "openmc_slab", "geant4_slab", "meep_wall", "openems_wall",
            "openmc_point", "geant4_point", "xs_lib", "meep_monopole", "nec_antenna")
mods = []
for f in glob.glob("solverstudio/**/*.py", recursive=True):
    m = f[:-3].replace(os.sep, ".").replace("/", ".")
    if m.endswith("__main__") or m.split(".")[-1] in WSL_ONLY or m.split(".")[-1].startswith("run_"):
        continue
    mods.append(m[:-9] if m.endswith(".__init__") else m)
mods += ["impactstudio.gui.main", "impactstudio.gui.panels", "flowstudio.gui.main", "solverstudio.__main__"]
ibad = 0
for m in sorted(set(mods)):
    try:
        importlib.import_module(m)
    except Exception as e:  # noqa: BLE001
        ibad += 1
        print("IMPORT ERROR", m, f"{type(e).__name__}: {e}"[:300])
print(f"{len(set(mods))} modules imported, {ibad} with errors")
print("ALL PASS" if bad == 0 and ibad == 0 else "SOME FAIL")
sys.exit(0 if bad == 0 and ibad == 0 else 1)
