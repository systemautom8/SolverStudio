"""Every solver SolverStudio knows and where it runs on this PC - the Help > Solvers and verification status table
and the self-test of the all-in-one package.

Where: "Windows (built in)" - inside the program itself (Python packages, bundled Windows programs, own codes);
"Windows (solver pack)" - the Windows solver pack (core/native.py); "WSL" - the Linux solvers under WSL (core/wsl.py,
core/solverpack.py); "not installed". A solver with a Windows build is used from the pack whenever the pack has it,
WSL only otherwise; SOLVERSTUDIO_NO_WSL=1 hides WSL (the clean-PC check).

    python -m solverstudio.core.solver_table
"""
from __future__ import annotations

import importlib.util
import os

BUILTIN, PACK, WSL, MISSING = "Windows (built in)", "Windows (solver pack)", "WSL", "not installed"


def _mod(name):
    try:
        return importlib.util.find_spec(name) is not None
    except (ImportError, ValueError):
        return False


def _wsl_probe():
    """One call into WSL: which Linux-only codes the solver distro has (cached for this run). {} without WSL. Only an
    answer is cached: a probe that failed (WSL slow to start, a hiccup) is asked again - it used to leave every Linux
    code "not installed" for the rest of the session (review 2026-12-24). It is asked again in the background: rows()
    needs it 7 times (12 without the Windows solver pack), and with a WSL that hangs the window stood still for 120 s
    each time (2026-12-25)."""
    from . import wsl
    if "_probe" in _CACHE:
        return _CACHE["_probe"]
    if wsl.later("solver table", _ask_wsl):
        return {}
    return _ask_wsl()


def _ask_wsl():
    from . import wsl
    out = {}
    d = wsl.distro_for("ccx")               # (no distro: not cached here - core.wsl remembers a sure "none" itself)
    if d:
        checks = {"meep": "python3 -c 'import meep' 2>/dev/null",
                  "getdp": "command -v getdp >/dev/null",
                  "liggghts": "command -v liggghts >/dev/null",
                  "yade": "command -v yade >/dev/null",
                  "dualsphysics": "test -x ~/DualSPHysics/bin/linux/DualSPHysics5.4CPU_linux64",
                  "pysph": "test -x ~/miniconda3/envs/sph/bin/python",
                  "openmc": "test -x ~/miniconda3/envs/rad/bin/python",
                  "geant4": "test -x ~/miniconda3/envs/rad/bin/python",
                  "nec": "test -x ~/miniconda3/envs/em/bin/python",
                  "openems": "test -x ~/miniconda3/envs/oems/bin/python",
                  "fenicsx": "python3 -c 'import dolfinx' 2>/dev/null",
                  "calculix": "command -v ccx >/dev/null",
                  "openfoam": "ls /opt/openfoam*/etc/bashrc >/dev/null 2>&1"}
        script = "; ".join(f"if {c}; then echo {k}; fi" for k, c in checks.items())
        try:
            r = wsl.run(d, script, timeout=120)
        except Exception:  # noqa: BLE001
            r = None
        if r is None or r.returncode != 0:  # (the script itself always ends with 0: wsl.exe or bash failed)
            wsl.no_answer("solver table")
            return {}
        out = {k: True for k in r.stdout.split() if k in checks}
        _CACHE["_probe"] = out
        wsl.answered("solver table")
    return out


_CACHE: dict = {}


def _where(native_comp=None, wsl_key=None, builtin=False):
    from . import native
    if builtin:
        return BUILTIN
    if native_comp and native.has(native_comp):
        v = native.version(native_comp)
        return PACK + (f", {v}" if v else "")
    if wsl_key and _wsl_probe().get(wsl_key):
        return WSL
    if wsl_key and not native_comp:
        return MISSING + " - needs WSL (no Windows build)"
    return MISSING


def rows():
    """[(solver, used for, where)] - one row per solver."""
    out = []

    def add(name, used, where):
        out.append((name, used, where))

    from ..modules.structural import solvers as ss
    add("Kratos Multiphysics", "Structural: static, frequency, nonlinear, contact", _where(builtin=ss.ADAPTERS["Kratos"][2]())
        if ss.ADAPTERS["Kratos"][2]() else MISSING)
    add("scikit-fem", "Structural, thermal, acoustics, RF cavity, piezo, harmonic, response spectrum; magnetics", BUILTIN if _mod("skfem")
        else MISSING)
    try:
        from ..modules.structural.run_elmer import available as elmer_ok
        add("Elmer", "Structural: static, frequency, thermal, electric", BUILTIN if elmer_ok() else MISSING)
    except Exception:  # noqa: BLE001
        add("Elmer", "Structural: static, frequency, thermal, electric", MISSING)
    add("CalculiX", "Structural: static, frequency, thermal, nonlinear, contact, dynamics, creep, harmonic, response spectrum, hexahedra, "
                    "laminates", _where("calculix", "calculix"))
    from . import native
    fx = _where("fenicsx", "fenicsx")
    if fx.startswith(PACK) and not native.has("gcc"):
        fx = MISSING + " (the pack has no form compiler)"
    add("FEniCSx (DOLFINx)", "Structural: frequency, buckling, nonlinear, piezo, acoustics, RF cavity, dynamics, "
                             "harmonic, response spectrum, melting; magnetics", fx)
    try:
        from impactstudio import solver as isol
        add("OpenRadioss (OpenCourant)", "Drop / impact", BUILTIN if isol.find_install() else MISSING)
    except Exception:  # noqa: BLE001
        add("OpenRadioss (OpenCourant)", "Drop / impact", MISSING)
    add("Explicit solver (own)", "Drop / impact: second solver", BUILTIN)
    try:
        from ..modules.cfd import su2
        add("SU2", "Flow: second solver; gas flow", BUILTIN if su2.find_su2() else MISSING)
    except Exception:  # noqa: BLE001
        add("SU2", "Flow: second solver; gas flow", MISSING)
    of = _where("openfoam")
    if of.startswith(PACK):
        of += " - one process (parallel runs need Microsoft MPI)"
    if of == MISSING:
        try:
            from flowstudio import foam
            of = WSL if foam.find_install() else MISSING
        except Exception:  # noqa: BLE001
            pass
    add("OpenFOAM", "Flow (meshing and solving); fluid-structure coupling", of)
    from ..modules.dem.run_dem import lammps_exe     # the same lookup the Granular study uses (2026-12-13)
    add("LAMMPS", "Granular (DEM); with Kratos DEM the pair without WSL",
        _where("lammps") if native.has("lammps") or not lammps_exe() else PACK)
    add("Kratos DEMApplication", "Granular (DEM)", _where("kratos_dem"))
    add("LIGGGHTS", "Granular (DEM)", _where(None, "liggghts"))
    add("Yade", "Granular (DEM)", _where(None, "yade"))
    add("SPlisHSPlasH", "Free surface (SPH)", _where("splishsplash"))
    # the 3-D free-surface study runs DualSPHysics' Windows build (the package's, the Windows solver pack's or a local
    # build: sph3d/dsph.py); only the 2-D study's DualSPHysics 5.4 is the Linux program (review 2026-12-24: the row
    # read "not installed - needs WSL" next to the Windows build the 3-D study uses)
    try:
        from ..modules.sph3d import dsph
        dh = dsph.home()
    except Exception:  # noqa: BLE001
        dh = None
    dw = _where(None, "dualsphysics")
    if dh:
        pr = native.root()
        place = PACK if pr and os.path.normcase(dh).startswith(os.path.normcase(os.path.join(pr, ""))) else BUILTIN
        dw = f"{place}, 6.0 (3-D study)" + ("; WSL, 5.4 (2-D study)" if dw == WSL else
                                            " - the 2-D study's DualSPHysics 5.4 needs WSL")
    add("DualSPHysics", "Free surface (SPH)", dw)
    add("PySPH", "Free surface (SPH)", _where(None, "pysph"))
    add("NEC-2 (PyNEC)", "Antennas", _where("pynec", "nec"))
    add("Wire method of moments (own)", "Antennas: second solver (dipole, monopole, Yagi-Uda)", BUILTIN)
    add("Meep", "Antennas (dipole, monopole); radio through a wall", _where(None, "meep"))
    add("openEMS", "Radio through a wall; antennas (reference)", _where("openems", "openems"))
    add("1-D FDTD (own)", "Radio through a wall: second solver", BUILTIN)
    add("GetDP", "Magnetics", _where(None, "getdp"))
    add("Geant4 (geant4_pybind)", "Radiation shielding", _where("geant4", "geant4"))
    try:
        from ..modules.systems import domains as D
        own = BUILTIN + " + ENDF/B-VIII.0 data of the solver pack" if D.rad_own_available() else \
            MISSING + " - needs the Windows solver pack (its ENDF/B-VIII.0 data)"
    except Exception:  # noqa: BLE001
        own = MISSING
    add("SolverStudio MC (own photon Monte Carlo)", "Radiation shielding: gamma rays, second code without WSL", own)
    add("OpenMC", "Radiation shielding (the second neutron code)", _where(None, "openmc"))
    add("Mitsuba 3", "Illumination: second light tracer", BUILTIN if _mod("mitsuba") else MISSING)
    add("Light tracer (own)", "Illumination", BUILTIN)
    add("Cantera + NASA CEA", "Combustion", BUILTIN if _mod("cantera") and _mod("cea") else MISSING)
    add("PyBaMM", "Batteries", BUILTIN if _mod("pybamm") else MISSING)
    bm = _where("battmo")
    if bm == MISSING:
        bm += " - needs the Windows solver pack (Julia + BattMo.jl)"
    add("BattMo.jl (Julia)", "Batteries: second solver (Doyle-Fuller-Newman / P2D)", bm)
    add("ROSS + beam FE (own)", "Rotor dynamics", BUILTIN if _mod("ross") else MISSING)
    add("Exudyn + SciPy", "Mechanisms", BUILTIN if _mod("exudyn") else MISSING)
    add("Optiland + ray-optics", "Optics (lenses)", BUILTIN if _mod("optiland") else MISSING)
    return out


def header():
    """Two lines for the top of the table: where the Windows solver pack is, and whether WSL is there."""
    from . import native, wsl
    r = native.root()
    if r:
        built = native.manifest().get("built", "")
        pack = f"Windows solver pack: {r}" + (f" (built {built})" if built else "")
    else:
        pack = ("Windows solver pack: not found - put the SolverStudio-WindowsPack folder next to the program or in "
                + os.path.join(os.environ.get("LOCALAPPDATA", "~"), "SolverStudio", "native"))
    if wsl.disabled():
        w = "WSL: switched off (SOLVERSTUDIO_NO_WSL) - as on a PC without it"
    else:
        w = "WSL: " + ("the Linux solvers are installed" if wsl.distro_for("ccx") else "not available on this PC")
        if wsl.unanswered():                # (not the same as "not installed", which the rows below then say)
            w += (". WSL did not answer in time, so solvers that run there may be missing from this list: open it again in "
                  "a minute")
    return pack, w


if __name__ == "__main__":
    for line in header():
        print(line)
    for n, u, w in rows():
        print(f"{n:32s} {w:32s} {u}")
