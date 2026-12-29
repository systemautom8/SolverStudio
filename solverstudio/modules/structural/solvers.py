"""Registry of structural solver adapters and the cross-check verdict."""
from __future__ import annotations

import importlib.util
import math
import os
import re
import shutil

from .common import run_child
from .model import key_outputs

ADAPTERS = {
    # name: (module, study types, availability check)
    "Kratos": ("solverstudio.modules.structural.run_kratos", ("static", "frequency", "nonlinear", "contact"),
               lambda: importlib.util.find_spec("KratosMultiphysics") is not None),
    "scikit-fem": ("solverstudio.modules.structural.run_skfem", ("static", "frequency", "buckling", "thermal",
                                                                  "acoustic", "acoustic_harm", "em_cavity", "piezo",
                                                                  "dynamic", "creep", "harmonic", "shock"),
                   lambda: importlib.util.find_spec("skfem") is not None),
    # CalculiX *BUCKLE failed the C3 benchmark (spurious factors 1.67 / 12.2 / 0.55 that change with the
    # eigensolver accuracy, while the true Euler mode 41.0 appears only as a higher mode) -> not enabled
    # for buckling. Static / frequency / thermal pass and agree with the other solvers to 5 digits.
    # Harmonic: *FREQUENCY, STORAGE=YES + *STEADY STATE DYNAMICS with *MODAL DAMPING (run_calculix.harmonic_run).
    # CalculiX and FEniCSx: the Windows-native builds of the Windows solver pack (core/native.py) when installed,
    # else the WSL ones
    "CalculiX": ("solverstudio.modules.structural.run_calculix", ("static", "frequency", "thermal", "nonlinear",
                                                                  "contact", "dynamic", "creep", "harmonic", "shock"),
                 lambda: _native("calculix") or _wsl_has("ccx")),
    "FEniCSx": ("solverstudio.modules.structural.run_fenicsx", ("static", "frequency", "buckling", "thermal", "nonlinear",
                                                                "acoustic", "acoustic_harm", "em_cavity", "piezo",
                                                                "dynamic", "harmonic", "shock"),
                lambda: _native("fenicsx") and _native("gcc") or (_wsl_has("ccx") and _wsl_py("dolfinx"))),
    # Elmer (CSC) runs natively on Windows: with Kratos and scikit-fem it keeps static / frequency / thermal
    # cross-checked by an independent code on a PC without WSL (benchmarks: tests/bench_elmer.py)
    "Elmer": ("solverstudio.modules.structural.run_elmer", ("static", "frequency", "thermal"),
              lambda: _elmer()),
}


def _elmer():
    from .run_elmer import available as _a
    return _a()


def _native(component):
    """The Windows solver pack has this component (core/native.py)."""
    try:
        from ...core import native
        return native.has(component)
    except Exception:  # noqa: BLE001
        return False


NATIVE_COMPONENT = {"CalculiX": "calculix", "FEniCSx": "fenicsx"}     # the solvers that have a WSL build too


def where(name):
    """'Windows' or 'WSL' - where an installed structural solver runs ('' when it is not installed)."""
    try:
        if not ADAPTERS[name][2]():
            return ""
    except Exception:  # noqa: BLE001
        return ""
    comp = NATIVE_COMPONENT.get(name)
    return "Windows" if comp is None or _native(comp) else "WSL"


# Only a "yes" is kept here. A "no" is core/wsl.py's to remember: it knows whether WSL said no or did not answer at all (until
# 2026-12-25 one `wsl -l -q` that failed left CalculiX and FEniCSx missing here until the program was started again, although
# core/wsl.py had asked again and found them - on a PC without the Windows solver pack).
_wsl_cache = {}


def _wsl_py(mod):
    key = "py:" + mod
    if not _wsl_cache.get(key):
        try:
            from ...core import wsl
            d = wsl.distro_for("ccx")
            # remembered across sessions: the check starts WSL's Python and imports the package (seconds), and it is
            # asked when a study's tree is drawn in the window
            if not d or not wsl.remembered(
                    f"{d}:{key}", lambda: wsl.yes(wsl.run(d, f"python3 -c 'import {mod}'", timeout=120))):
                return False
            _wsl_cache[key] = True
        except Exception:  # noqa: BLE001
            return False
    return True


def _wsl_has(prog):
    if not _wsl_cache.get(prog):
        try:
            from ...core import wsl
            if not wsl.has(prog):
                return False
            _wsl_cache[prog] = True
        except Exception:  # noqa: BLE001
            return False
    return True


def available(study_type):
    if study_type == "fatigue":            # a fatigue study solves the static case
        study_type = "static"
    if study_type == "electric":           # solved as its thermal analogue (thermal_analogue)
        study_type = "thermal"
    if study_type == "thermal_stress":     # needs a solver that does both stages; Kratos has no thermal stage
        return [n for n in available("thermal") if n in available("static") and n != "Elmer"]
    out = []
    for name, (mod, types, check) in ADAPTERS.items():
        if study_type in types and importlib.util.find_spec(mod) is not None and check():
            out.append(name)
    return out


# Finer limits than the study type (each from a benchmark result):
#  * Kratos SmallStrainJ2Plasticity3DLaw failed N1 (hardening 0.727 x the specified modulus, no plastic
#    strain output) -> Kratos is not used for plasticity; it passes N2 (large-deflection elastic).
#  * Kratos and FEniCSx: no pressure loads in nonlinear studies.
def _body_mats(st):
    from .model import has_body_materials
    return has_body_materials(st)


LIMITS = {
    "Kratos": lambda st: not st.tcr and not (st.type == "nonlinear" and (st.plastic or st.hyper
                                                          or any(l.kind == "pressure" for l in st.loads)))
    and not st.ortho and not (st.type == "frequency" and st.prestress)
    and not any(l.kind == "pressure_field" for l in st.loads)
    # the adapter has no temperatures: a static study with a temperature field (thermal expansion) would be solved
    # with no thermal load at all (NAFEMS LE11, 2026-12-10: sigma_zz -120.75 = the fully restrained value)
    and not st.temp_field
    and not (_body_mats(st) and st.type != "contact"),     # one material for the whole model (contact: own adapter)
    "CalculiX": lambda st: not (st.ortho and st.type in ("nonlinear", "buckling", "creep"))
    # one creep law, one metal (2026-12-25: with a material per body CalculiX got no *CREEP card at all and gave the
    # elastic answer for ever)
    and not (st.type == "creep" and _body_mats(st))
    and not (st.type == "frequency" and st.prestress)
    # no latent heat in CalculiX (its binary has no such keyword - *LATENT HEAT is Abaqus'); a temperature-dependent
    # specific heat steps over a narrow melting range, so melting studies are solved by scikit-fem and FEniCSx
    and not (st.type == "thermal" and st.transient and getattr(st, "phase_change", False)),
    "scikit-fem": lambda st: not (st.ortho and st.type in ("buckling", "nonlinear", "creep"))
    and not (st.type == "creep" and _body_mats(st)),
    # a thermal contact resistance (split interface + conductance) is solved by scikit-fem (its own interface term)
    # and CalculiX (*GAP CONDUCTANCE on a tied contact pair) only
    "Elmer": lambda st: not st.tcr and not st.ortho and not st.prestress and not st.transient and not st.heat_source
    and not st.temp_field and not st.contact_pairs and not (st.crack and st.crack.get("model") != "full")
    and not st.fsi and not (_body_mats(st) and st.type not in ("static", "fatigue", "frequency", "thermal"))
    and not any(l.kind == "pressure_field" for l in st.loads)
    and not any(c.get("type") == "contact" for c in (st.connections or []))
    and all(f.kind in ("fixed", "fix_x", "fix_y", "fix_z", "roller") for f in st.fixtures),
    # plasticity with large deflection: own finite-strain J2 (fenicsx_nl.py, B4 2026-12-14; before, FEniCSx was
    # excluded and its nonlinear module would have dropped the plasticity)
    "FEniCSx": lambda st: not st.tcr and not (st.ortho and st.type == "nonlinear") and not (st.type == "nonlinear" and
                                                           any(l.kind == "pressure" for l in st.loads)),
}


HEX_SOLVERS = ("CalculiX", "FEniCSx")                 # hexahedral meshes: 20-node bricks / Q2
HEX_TYPES = ("static", "frequency", "thermal")
LAYUP_SOLVERS = ("CalculiX", "scikit-fem", "FEniCSx")
LAYUP_TYPES = ("static", "frequency")


ORTHO_TYPES = ("static", "frequency", "fatigue", "composite_damage")      # the study types that offer the Composite panel


def without_stale_ortho(study):
    """A composite material is offered (and shown) in Static, Frequency and Fatigue studies only. One left over from
    before the study type was changed is not used - the study is solved with the isotropic material it shows (found
    2026-12-13: thermal stress / harmonic used a hidden orthotropic tensor in some solvers and not in others)."""
    if getattr(study, "ortho", None) and study.type not in ORTHO_TYPES:
        import copy
        study = copy.deepcopy(study)
        study.ortho = {}
    return study


def available_for(study):
    """Solvers that are installed, support the study type and pass the limits above."""
    study = without_stale_ortho(study)
    if study.type == "vibroacoustic":
        # sound coupled to structure: its own pair of solvers (structural/vibroacoustic.py)
        from . import vibroacoustic
        return vibroacoustic.available() if not vibroacoustic.issues(study) else []
    if study.type == "fullwave":
        # full-wave electromagnetics: its own pair (modules/fullwave: FEniCSx N1curl + Elmer VectorHelmholtz)
        from ..fullwave import fullwave
        return fullwave.available()
    if study.type == "shell":
        # shells: their own solvers (modules/shells: CalculiX S8R, Kratos thin shells, Elmer ShellSolver)
        from ..shells import study as _sh
        return _sh.available(study) if not _sh.issues(study) else []
    if study.type == "mag3d":
        # 3-D magnetostatics: its own pair (modules/mag3d: FEniCSx N1curl + Elmer WhitneyAV)
        from ..mag3d import mag3d as _m3
        return _m3.available()
    if study.type == "composite_damage":
        # progressive ply damage of a laminate: its own pair of solvers (structural/composite_damage.py)
        from . import composite_damage
        return composite_damage.available() if not composite_damage.issues(study) else []
    if study.type == "manufacturing":
        # casting / welding / additive manufacturing: its own pair (modules/manufacturing: scikit-fem + FEniCSx);
        # sheet-forming springback: FEniCSx + CalculiX (modules/manufacturing/springback.py)
        from ..manufacturing import process as _mfg
        return _mfg.available(study) if not _mfg.issues(study) else []
    from . import multiphysics
    if multiphysics.is_twoway(study):
        # two-way coupled electric + heat + structure: its own pair of solvers (structural/multiphysics.py); the
        # one-way chain solvers cannot take temperature-dependent properties
        return multiphysics.available() if not multiphysics.issues(study) else []
    if getattr(study, "ortho", None) and not getattr(study, "quadratic", True) and getattr(study, "element", "tet") == "tet":
        return []           # 4-node elements lock in bending, worst of all in a composite (laminate.issues says so; 2026-12-25)
    if (getattr(study, "ortho", None) or {}).get("layup"):
        # layered laminate (structural/laminate.py): static and frequency, tetrahedra, on the three solvers that
        # take a stiffness per element
        if study.type not in LAYUP_TYPES or getattr(study, "element", "tet") == "hex" or study.prestress:
            return []
        return [n for n in available(study.type) if n in LAYUP_SOLVERS and LIMITS.get(n, lambda st: True)(study)]
    if getattr(study, "element", "tet") == "hex":
        if study.type not in HEX_TYPES or (study.type == "thermal" and getattr(study, "phase_change", False)):
            return []                         # (melting / solidification is built on tetrahedra only)
        return [n for n in available(study.type) if n in HEX_SOLVERS and LIMITS.get(n, lambda st: True)(study)]
    return [n for n in available(study.type) if LIMITS.get(n, lambda st: True)(study)]


def run(name, study, mesh, workdir, log=None):
    from ...core import runctl
    with runctl.stage(name):                  # the hang watchdog's limit is this solver's
        flow = None
        if any(l.kind == "pressure_field" for l in study.loads):
            import copy
            from . import pfield
            if (study.fsi or {}).get("flow_project") and (study.pfield_src or {}).get("kind") != "given":
                # (until 2026-12-25 a mesh check or a design study of a two-way study solved it as a one-way one)
                raise RuntimeError("Two-way coupling with a flow is solved by Run only. For a mesh convergence check "
                                   "or a design study switch the two-way coupling off (Flow Pressure).")
            study = pfield.resolve(copy.deepcopy(study), mesh)        # evaluate the pressure source on this mesh
            flow = study.__dict__.pop("_flow", None)
        r = _run(name, study, mesh, workdir, log)
        if study.type == "fatigue":           # the stress its life is worked out from (until 2026-12-25 only the window
            from . import fatigue             # made it: a design study of a fatigue study showed no life at all)
            fatigue.fill_stress(study, mesh, [r])
        from . import composite_failure       # the first failure of a composite (until 2026-12-25 only the window worked it
        composite_failure.add_index(study, mesh, [r])      # out: mesh check and design study knew the displacement alone)
        if getattr(r, "load_scale", None) is None:       # (a thermal stress study had none, and a load lost in it was not
            try:                                         # noticed: 2026-12-27)
                r.load_scale = load_scale(study, mesh)
            except Exception:  # noqa: BLE001 - as in _run
                r.load_scale = None
        from . import compare                 # its stress, its largest values, the load it should carry: for the verdict
        compare.prepare(study, mesh, r)
        if flow:
            r.flow = flow                     # which flow the load came from, and whether it can be relied on
        return r


def _run(name, study, mesh, workdir, log=None):
    if study.type == "vibroacoustic":
        from . import vibroacoustic
        return vibroacoustic.run(name, study, mesh, workdir, log)
    if study.type == "fullwave":
        from ..fullwave import fullwave
        return fullwave.run(name, study, mesh, workdir, log=log)
    if study.type == "mag3d":
        from ..mag3d import mag3d as _m3
        return _m3.run(name, study, mesh, workdir, log=log)
    if study.type == "shell":
        from ..shells import study as _sh
        return _sh.run(name, study, mesh, workdir, log=log)
    if study.type == "composite_damage":
        from . import composite_damage
        return composite_damage.run(name, study, mesh, workdir, log)
    if study.type == "manufacturing":
        from ..manufacturing import process as _mfg
        return _mfg.run(name, study, mesh, workdir, log=log)
    mod = ADAPTERS[name][0]
    from .ortho import with_density
    study = with_density(without_stale_ortho(study))      # a composite part weighs what its own density says
    if study.type == "fatigue":              # (the window's checks, for scripts and design studies too: 2026-12-25)
        import copy
        from . import fatigue
        bad = fatigue.issues(study)
        if bad:
            raise ValueError("Fatigue: " + " ".join(bad))
        study = copy.deepcopy(study)
        study.type = "static"
    if study.type == "electric":
        study = thermal_analogue(study)
    if study.type == "creep":                 # the same checks as in the window, for scripts, sweeps and optimisation
        from . import creep
        bad = creep.issues(study, mesh) + (creep.loose(study, mesh) if mesh is not None else [])
        if bad:
            raise ValueError("Creep: " + " ".join(bad))
        study = creep.for_solvers(study)
    if study.type == "thermal_stress":
        from . import multiphysics
        if multiphysics.is_twoway(study):
            r = multiphysics.run(name, study, mesh, workdir, log)
            try:
                r.load_scale = load_scale(study, mesh)
            except Exception:  # noqa: BLE001
                r.load_scale = None
            return r
        return run_thermal_stress(name, study, mesh, workdir, log)
    if study.type == "piezo":                # the material tensors (input data) are computed once, here
        import copy
        from . import piezo
        study = copy.deepcopy(study)
        pz = study.piezo or piezo.PRESETS[piezo.DEFAULT]
        study.piezo_t = piezo.tensors(pz, study.pz_dir, study.pz_dT)
    r = run_child(mod, study, mesh.path, workdir, log=log)
    if study.type == "harmonic" and r.harm:
        from . import harmonic                   # worst-phase field at the peak and its stress (same for every solver)
        harmonic.finish(study, mesh, r)
    if study.type == "shock" and r.shock:
        from . import spectrum                   # modal responses combined (SRSS / CQC), the same for every solver
        spectrum.finish(study, mesh, r)
    try:
        r.load_scale = load_scale(study, mesh)
    except Exception:  # noqa: BLE001 - only used to decide whether the reaction is worth comparing
        r.load_scale = None
    return r


def load_scale(study, mesh) -> float:
    """Sum of the magnitudes of all applied mechanical loads (N): forces, pressure x area, weight. Used to tell a
    real support reaction from the round-off of a self-balanced load (a tube under internal pressure, a part
    squeezed between two equal forces): there the net reaction is ~0 in every solver and comparing those zeros
    would call a correct result 'solvers disagree' (found 2026-12-08: 73 % 'difference' on the coupled tube)."""
    import numpy as np
    total = 0.0
    for ld in study.loads:
        if ld.kind == "force":
            total += abs(ld.value)
        elif ld.kind == "pressure":
            total += abs(ld.value) * mesh.face_area(ld.faces)
        elif ld.kind == "pressure_field" and len(study.pfield):
            p = np.abs(np.asarray(study.pfield, float)[mesh.face_nodes(ld.faces)])
            total += float(p.mean()) * abs(ld.value) * mesh.face_area(ld.faces)
        elif ld.kind == "gravity" and not getattr(mesh, "is_hex", False) and len(mesh.tets):
            X = mesh.nodes[mesh.tets[:, :4]]
            vol = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6.0
            from .model import element_materials        # each body its own density (t/mm^3)
            total += float((element_materials(study, mesh)["rho"] * vol).sum()) * abs(ld.value) * 1000.0
    return float(total)


def run_thermal_stress(name, study, mesh, workdir, log=None):
    """Coupled thermal -> stress on ONE solver: its own steady temperature field becomes the thermal-expansion
    load of its own static solve (the chain stays independent per solver, so the final cross-check covers both
    stages). If the study has no thermal loads the part is at the uniform temperature `study.t_uniform`."""
    import copy
    import os
    import numpy as np
    from .model import MECH_LOADS, THERMAL_LOADS
    mod = ADAPTERS[name][0]
    from .model import ELECTRIC_LOADS
    r0, q = None, None
    if any(l.kind in ELECTRIC_LOADS for l in study.loads):
        # stage 0, Joule heating: current flow (the thermal analogue) -> heat source sigma |grad V|^2
        from .model import has_body_materials
        if has_body_materials(study):          # (found 2026-12-13: the other bodies' k was used as their sigma)
            raise RuntimeError("Joule heating needs one material for all bodies (the electrical conductivity is a "
                               "study value, not a per-body material property).")
        from . import stress
        el = copy.deepcopy(study)
        el.type = "thermal"
        el.fixtures = []
        el.conductivity = study.sigma
        el.heat_source = []
        el.loads = [l for l in copy.deepcopy(study.loads) if l.kind in ELECTRIC_LOADS]
        for l in el.loads:
            l.kind = {"voltage": "temperature", "current": "heat_flux"}[l.kind]
        r0 = run_child(mod, el, mesh.path, os.path.join(workdir, "electric"), log=log)
        g = stress.nodal_gradient(mesh.nodes, mesh.tets, r0.temp)          # V/mm
        q = study.sigma * 1e-3 * np.einsum("ni,ni->n", g, g)              # W/mm^3
        if not any(l.kind in ("temperature", "convection") for l in study.loads):
            raise RuntimeError("Joule heating needs a temperature or convection condition that carries the "
                               "heat away (otherwise the steady temperature is unbounded).")
    th = copy.deepcopy(study)
    th.type = "thermal"
    th.loads = [l for l in study.loads if l.kind in THERMAL_LOADS]
    th.fixtures = []
    th.heat_source = [float(x) for x in q] if q is not None else []
    r1 = None
    if th.loads:
        r1 = run_child(mod, th, mesh.path, os.path.join(workdir, "thermal"), log=log)
        temp = np.asarray(r1.temp, float)
    else:
        temp = np.full(len(mesh.nodes), float(study.t_uniform))
    sta = copy.deepcopy(study)
    sta.type = "static"
    sta.loads = [l for l in study.loads if l.kind in MECH_LOADS]
    sta.temp_field = [float(x) for x in temp]
    r2 = run_child(mod, sta, mesh.path, os.path.join(workdir, "static"), log=log)
    r2.temp = temp
    if r0 is not None:
        from . import stress as _s
        r2.volt, r2.current_a = np.asarray(r0.temp, float), r0.heat
        r2.joule_w = _s.integrate_nodal(mesh.nodes, mesh.tets, q)
        r2.seconds += r0.seconds
    if r1 is not None:
        r2.heat = r1.heat
        r2.seconds += r1.seconds
    return r2


from .model import EPS0, MU0  # noqa: E402


def thermal_analogue(study):
    """Steady conduction of charge obeys the same equation as heat conduction:
    div(sigma grad V) = 0  <->  div(k grad T) = 0,  current I <-> heat flow, voltage <-> temperature.
    Electrostatics: div(eps grad V) = 0 with eps = eps0 eps_r; the solvers run with k = eps_r and the
    'heat flow' they return is Q / eps0 (converted back in model.key_outputs)."""
    import copy
    st = copy.deepcopy(study)
    st.type = "thermal"
    st.conductivity = {"dc": st.sigma, "electrostatic": st.eps_r, "magnetic": st.mu_part}[st.elec_mode]
    scale = {"dc": 1.0, "electrostatic": EPS0, "magnetic": MU0}[st.elec_mode]
    for l in st.loads:
        l.kind = {"voltage": "temperature", "current": "heat_flux"}[l.kind]
        if l.kind == "heat_flux":
            l.value = l.value / scale
    return st


TOL = {"dynamic": 0.02, "piezo": 0.01, "thermal_stress": 0.02, "contact": 0.03, "acoustic_harm": 0.02, "electric": 0.01, "em_cavity": 0.015, "acoustic": 0.01, "fatigue": 0.02, "static": 0.02, "frequency": 0.01, "buckling": 0.02, "thermal": 0.01, "nonlinear": 0.03, "creep": 0.03,
       # harmonic: amplitudes, stresses and the random RMS within 3 %. A resonant amplitude is the static share of the
       # mode times 1 / (2 zeta) (research 1.4: "At w = wn: |X| = (F0/k)/(2 zeta)"), so it carries the static
       # tolerance (2 %) of the generalised force and mode shape; the stress at the peak adds the stress recovery and the
       # worst-phase choice, the RMS (proportional to the peak x sqrt(f), research 2.4) adds the frequency - 3 % as the
       # other derived dynamic results (contact, nonlinear, creep).
       "harmonic": 0.03,
       # response spectrum: combined displacement, stress and reaction from each solver's own modes and participation
       # factors - the static tolerance of the mode shapes plus the stress recovery of every mode, as harmonic
       "shock": 0.03,
       # vibro-acoustics: displacement / pressure amplitudes and radiated power of the two monolithic u-p solvers
       # (independent assembly, different plate elements: Morley vs C0-IP, which converge from either side - 0.7 % apart
       # on the Liao cavity-backed plate at the default plate refinement); frequencies 1 %
       "vibroacoustic": 0.03,
       # composite damage: first-ply and ultimate loads of the two implicit damage solvers (the ultimate of continuum
       # damage under load control is found by halving the load step to 1e-3 x the first-ply load; ply discount
       # fails the elements within 1 % of the next failure load together)
       "composite_damage": 0.03}
# Tighter limits for some outputs (name ending -> tolerance): the frequency of the peak is the natural frequency of the
# dominant mode (shifted by zeta^2 at most), computed by each solver's own eigen solve - the Frequency study's 1 %.
KEY_TOL = {"harmonic": {"(Hz)": 0.01}, "shock": {"(Hz)": 0.01, "(%)": 0.01}, "vibroacoustic": {"(Hz)": 0.01}}
# manufacturing (C5): temperatures, solidification times, fusion zone size of two independent enthalpy solvers (and the
# residual stress of two independent elastic-plastic solvers) - 3 % as the other derived transient results
TOL["manufacturing"] = 0.03
# shells (P1): three different shell formulations on one mesh - 3 % on displacement and surface stress, 2 % on
# frequencies (bench_shells: plates within 0.1-1.3 %; CalculiX's expanded shells off by 7.8 % on a thin doubly curved
# shell, which then shows as 'disagree')
TOL["shell"] = 0.03
KEY_TOL["shell"] = {"(Hz)": 0.02}
# residual stress and distortion: 5 % - the two thermo-plastic solvers agree to 0.001 % on the same temperature history
# (bench_manufacturing W3); the band covers the thermal stage's own discretisation difference near the weld pool, which
# the path-dependent plastic zone carries into the residual state
KEY_TOL["manufacturing"] = {"(MPa)": 0.05, "plastic strain (%)": 0.05, "(mm)": 0.05, "(°C)": 0.03, "(s)": 0.03,
                            # sheet-forming springback (FEniCSx vs CalculiX, the same strip mesh): the angles 2 % (the
                            # springback angle is a difference of two close angles), R_i / R_f 1 %; moment 3 % (TOL);
                            # residual stresses 5 % as above (bench S1 / S2 score them against the exact answer)
                            "(°)": 0.02, "R_i / R_f": 0.01,
                            # air bending (P4a, CalculiX implicit vs OpenRadioss explicit, each its own mesh and
                            # contact): punch force 10 % - bench_forming: within 2 % on the exact limit load, 5-8 % apart
                            # with hardening at a 2 mm stroke (angles 2.0-2.6 deg apart, inside the 2 % above)
                            "(N)": 0.10}


def key_tol(study_type, key):
    """Tolerance of one compared output."""
    for end, t in KEY_TOL.get(study_type, {}).items():
        if key.endswith(end):
            return t
    return TOL.get(study_type, 0.02)


def tol_text(study_type):
    """The tolerance as shown in the verdict banner and the report, e.g. '3 % (1 % on frequencies)'."""
    if study_type == "fullwave":
        return "1 % on frequencies, 0.02 on |S|, 5 % on Q and RCS, 0.3 dB on gain"
    if study_type == "mag3d":
        return "2 % on energy, 3 % on |B|, 5 % on forces"
    txt = f"{TOL.get(study_type, 0.02) * 100:g} %"
    extra = [f"{t * 100:g} % on frequencies" if end == "(Hz)" else
             f"{t * 100:g} % on the effective mass captured" if end == "(%)" else f"{t * 100:g} % on '{end}'"
             for end, t in KEY_TOL.get(study_type, {}).items()]
    return txt + (f" ({', '.join(extra)})" if extra else "")


from ...core.agree import clean, spread as _spread  # noqa: E402
from .fatigue import lives_agree  # noqa: E402


def look(study, results):
    """The comparison of the whole fields, the slow part of a verdict on a large model."""
    from . import compare
    return compare.look(study, results, TOL.get(study.type, 0.02))


class Verdict(tuple):
    """(status, solver names, table rows, worst spread) as before, with what the comparison of whole fields found in .look
    (compare.Look), which verdict_text.py puts into words."""
    look = None


def _with_look(v, o, limit_of):
    """A verdict with its look: every row's spread and limit, the rows over their limit."""
    v = Verdict(v)
    for k, _vals, sp in v[2]:
        if sp is not None:
            o.spreads[k], o.limits[k] = sp, limit_of(k)
    o.bad = [k for k, sp in o.spreads.items() if not sp <= o.limits[k] and k not in o.soft]
    v.look = o
    return v


def verdict(study, results, seen=None):
    """Compare what the solvers gave: whole fields where they share a mesh (compare.py), else the key outputs. Returns a
    Verdict (status, solver names, table rows, worst spread).

    status: 'verified' (>= 2 solvers agree within every limit), 'disagree', 'partial', 'single', 'unconverged' (a two-way
    coupled solve did not converge - multiphysics.py, fsi.py), or 'flow': they agree, but the pressure they were all given
    comes from a Flow study that is not verified (StructResult.flow says what is wrong).
    seen: look(study, results) worked out before (the window does it in the run's thread; used up here)."""
    from . import compare
    o = seen or look(study, results)
    counted = [r for r in results if r.solver not in o.copies]
    if study.type == "fullwave":            # each output its own tolerance (|S| absolute, gain in dB)
        from ..fullwave import fullwave
        return _with_look(fullwave.verdict(study, counted), o, lambda k: fullwave.tol_of(k)[0])
    if study.type == "mag3d":               # energy 2 %, |B| 3 %, forces 5 % (of the body's force scale)
        from ..mag3d import mag3d as _m3
        return _with_look(_m3.verdict(study, counted), o, _m3.tol_of)
    outs = {r.solver: {**key_outputs(study, r), **compare.outputs(study, r)} for r in results}
    if study.type == "manufacturing":       # outputs that need both results (a casting's last point to freeze)
        from ..manufacturing import process as _mp
        for s_, more in _mp.cross_outputs(study, results).items():
            outs[s_].update(more)

    def natural(k):     # "mode 10" after "mode 9", "600 Hz" before "1100 Hz"
        return [float(t) if re.fullmatch(r"[0-9.]+", t) else t for t in re.findall(r"[0-9.]+|[^0-9.]+", k)]

    def limit_of(k):
        return compare.ROW_TOL.get(k) or key_tol(study.type, k)
    keys = sorted(set().union(*[q.keys() for q in outs.values()]), key=natural) if outs else []
    rows, soft_at = [], (o.gaps.get(compare.VM) or o.gaps.get(compare.VM_DYN) or {})
    for k in keys:
        vals = [outs[s].get(k) for s in outs]
        if compare.must_exist(k) and all(x is None or not math.isfinite(x) for x in vals):
            o.lost.append(k)                # (every solver failed alike: until 2026-12-27 the row was left out)
        vals = clean(vals)
        v = [x for x, s in zip(vals, outs) if x is not None and s not in o.copies]
        if k == compare.CARRIED:            # judged against the load itself, one solver is enough
            spread = o.gaps[k]["gap"] if k in o.gaps else None
        elif len(v) >= 2:
            ref = max(abs(x) for x in v) or 1.0
            if k.startswith("|K_II| at crack tip"):
                # K_II next to zero (a crack nearly in mode I): judged on the scale of that tip's K_I
                ki = [outs[s].get(k.replace("|K_II|", "K_I")) for s in outs]
                ref = max([ref] + [abs(x) for x in ki if x is not None])
            if k.startswith("directivity: "):
                # a pressure near a null of the pattern is judged on the scale of the whole pattern (as K_II above)
                ref = max([ref] + [abs(x) for kk in keys if kk.startswith("directivity: ")
                                   for x in (outs[s_].get(kk) for s_ in outs) if x is not None])
            if k == compare.FOS:
                # a part without stress (heated evenly, free to grow): the factor of safety is the strength over round-off, 1e4
                # in one solver and 1e12 in the next. Judged on the same least stress as the row of the stress itself
                top = max([abs(x) for x in (outs[s].get(compare.VM) for s in outs) if x is not None and math.isfinite(x)] + [0.0])
                if 0.0 < top < compare.FLOOR * o.hot:
                    ref *= compare.FLOOR * o.hot / top
            if study.type == "manufacturing":
                # a point that hardly moves, a point with little stress, ...: judged on the scale of the whole part
                ref = max(ref, _mp.verdict_scale(study, k, list(outs.values())))
                if _mp.is_airbend(study):
                    from ..manufacturing import airbend as _ab
                    ref = max(ref, _ab.verdict_scale(study, k, list(outs.values())))
                if _mp.is_springback(study):
                    # a bend that hardly yields: the angle after release, R_i / R_f and the residual stresses near
                    # zero are judged on the scale of what they are part of (springback.verdict_scale)
                    from ..manufacturing import springback as _sb
                    ref = max(ref, _sb.verdict_scale(study, k, list(outs.values())))
            spread = _spread(v, compare.ref_of(study, k, ref, o.span, o.hot))
            g = o.gaps.get(k)
            if g:                           # the whole field: a movement to the wrong side has the same largest value
                spread = max(spread, g["gap"])
            if k in (compare.VM, compare.VM_DYN, compare.FOS, compare.FOS_DYN) and spread > limit_of(k) and \
                    soft_at.get("soft") and spread <= soft_at.get("apart", 0.0):
                o.soft.append(k)            # the elements that meet there differ even more: the mesh, not a solver
        else:
            spread = None
        rows.append((k, vals, spread))
    g = o.gaps.get(compare.SHAPES)
    if g:                                   # a row of its own: how far each solver's shapes are from the closest other's
        near = o.near.get(compare.SHAPES, {})
        rows.append((compare.SHAPES, [100.0 * near[s] if s in near else None for s in outs], g["gap"]))
    v = _with_look((None, list(outs), rows, 0.0), o, limit_of)
    life = [k for k in o.spreads if study.type == "fatigue" and "life" in k]
    # life is ~ stress^(1/b) (|1/b| ~ 12): judge agreement on the stresses, name the lives (fatigue.banner)
    o.bad = [k for k in o.bad if k not in life]
    # (rows with a limit of their own are not part of 'worst': the banner sets it beside the study's tolerance)
    worst = max([sp for k, sp in o.spreads.items() if k not in life and k not in compare.ROW_TOL] + [0.0])
    compared = [k for k in o.spreads if k != compare.CARRIED]
    lone = [k for k, x, sp in rows if sp is None and any(y is not None for y in x)]
    if any(r.coupling is not None and not r.coupling.get("converged", False) for r in results):
        # a two-way coupled solve that did not converge: its fields are the last iterate, not a solution (C4)
        status = "unconverged"
    elif o.lost or o.dead or compare.CARRIED in o.bad:
        status = "disagree"                 # seen without a second solver: no number, no movement, a load that got lost
    elif len(counted) < 2 or not compared:
        # nothing that two solvers both gave (found 2026-12-13: two solvers with no common output were "verified")
        status = "single"
    elif o.bad:
        status = "disagree"
    elif lone or o.soft:
        # some outputs came from one solver only (e.g. a mode one eigen solver did not find): not all cross-checked
        status = "partial"
    elif study.type == "fatigue" and not lives_agree(next((x for k, x, _sp in rows if "life" in k), [])):
        # the stresses agree, the lives do not: a flat S-N line, or one solver under the endurance limit and the next
        # above it (until 2026-12-25 VERIFIED stood over "unlimited" beside 1 million cycles)
        status = "partial"
    else:
        status = "verified"
    flow = next((r.flow for r in results if getattr(r, "flow", None)), None)
    if flow and flow["level"] == "unconverged":
        status = "unconverged"
    elif flow and flow["level"] != "ok" and status in ("verified", "partial"):
        # (until 2026-12-25 a flow run on one solver, or one that ended UNVERIFIED, gave a green banner here)
        status = "flow"
    out = Verdict((status, list(outs), rows, worst))
    out.look = o
    if status in ("disagree", "partial") and os.environ.get("SOLVERSTUDIO_SAY_WHY"):      # (the logs of the tests on GitHub)
        print("  why:", {k: (round(o.spreads[k], 4), o.limits[k], {a: b for a, b in (o.gaps.get(k) or {}).items()
                                                                  if a in ("body", "node", "mode", "pair", "apart", "why", "at", "seen", "meet", "moved",
                                                                           "axis")})
                         for k in o.bad}, {k: x for k, x, _sp in rows if k in o.bad}, "lost", o.lost, "dead", o.dead, "copies", o.copies, flush=True)
    return out
