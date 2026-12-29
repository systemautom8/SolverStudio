"""BattMo.jl (SINTEF) - the battery study's second, independent solver (close-out item B7).

BattMo.jl is a Julia package: the Windows solver pack (core/packbuild.py) holds the official portable Julia and a
Julia environment with BattMo from the General registry, every version pinned by battmo/Manifest.toml. Each study
run starts one Julia child process (battmo/battmo_run.jl, job.json -> out.json) - the same pattern as the other
solvers of the pack: it can be stopped like them, and Julia is never loaded into the program's own process.

The same cell in both solvers: BattMo's own `chen_2020` set is the starting point and every value the P2D
(Doyle-Fuller-Newman) equations use is overwritten with PyBaMM's Chen2020 value (pybamm_overrides). Where BattMo's
set differs from PyBaMM's (docs/research_battmo_b7.md, "Same parameter set"):
  * effective electronic conductivity: PyBaMM applies none to the solid (Bruggeman coefficient (electrode) 0), BattMo
    multiplies by (volume fraction)^1.5 -> BattMo is given sigma / vf^1.5;
  * positive surface area per volume: BattMo's file has the negative electrode's 383959 1/m for both; PyBaMM uses
    3 eps / R = 382184 1/m;
  * positive active volume fraction: 3292 / 4950 = 0.66505 in BattMo's file, 0.665 in PyBaMM;
  * reaction rate constants: BattMo k = PyBaMM m_ref / F, rounded to 4 digits in BattMo's file;
  * the stoichiometry window (0 and 100 % charge): window() below, for both solvers;
  * the current: BattMo's C-rate refers to its own computed capacity -> the job gives the current in amperes
    (C-rate x PyBaMM's nominal 5 Ah), and the driver checks the current BattMo applies;
  * BattMo's default model settings ramp the current up over 10 s; PyBaMM applies a step -> the ramp is switched off.
Identical already: thicknesses, area, particle radii, diffusivities, maximum concentrations, porosities, open-circuit
potentials, electrolyte conductivity and diffusivity (Nyman 2008), transference number, Bruggeman 1.5 in the
electrolyte, charge-transfer coefficient 0.5, 298.15 K, no SEI, no current collectors, no double layer.
Grid: both solvers the same (domains.batt_grid): 20 cells in each electrode and the separator, 40 per particle up to
1C and 80 above (Chen 2020's 10 per particle were too coarse for a 10 mV comparison - research file section 9).
"""
from __future__ import annotations

import json
import math
import os
import shutil
import uuid

PROJECT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "battmo")   # the Julia project shipped with us
BATTMO_F = 96485.3329          # BattMo.jl's Faraday constant (src/utils/physical_constants.jl)
DENSITY = {"NegativeElectrode": 2260.0, "PositiveElectrode": 4950.0}  # BattMo chen_2020 active-material densities
BRUGGEMAN_COATING = 1.5        # BattMo chen_2020 coating Bruggeman coefficient (used on the solid conductivity)
STEPS = 600                    # BattMo time steps over a full discharge at the chosen rate
NAME = "BattMo"


class NotInstalled(RuntimeError):
    plain = True             # domains.run shows the message alone (no exception type name)


# ------------------------------------------------------------------ where it is
def find():
    """(julia.exe, project folder) of BattMo in the Windows solver pack, or None."""
    from ...core import native
    c = native.component("battmo")
    if not c:
        return None
    return c["path"], c["home"]


def available() -> bool:
    try:
        return find() is not None
    except Exception:  # noqa: BLE001
        return False


def version() -> str:
    from ...core import native
    return native.version("battmo")


def julia_env(home, offline=True, precompile_tasks=None) -> dict:
    """Environment of a Julia child: its package depot is <home>\\depot (the trailing separator adds Julia's own
    bundled depot - never the user's ~/.julia), no network at run time, one thread."""
    e = dict(os.environ)
    for k in ("JULIA_PROJECT", "JULIA_LOAD_PATH", "JULIA_DEPOT_PATH", "JULIA_BINDIR", "PYTHONPATH", "PYTHONHOME"):
        e.pop(k, None)
    e["JULIA_DEPOT_PATH"] = os.path.join(home, "depot") + os.pathsep
    e["JULIA_NUM_THREADS"] = "1"
    e["JULIA_PKG_PRECOMPILE_AUTO"] = "0"
    e["OPENBLAS_NUM_THREADS"] = "1"
    if offline:
        e["JULIA_PKG_OFFLINE"] = "true"
    if precompile_tasks:
        e["JULIA_NUM_PRECOMPILE_TASKS"] = str(precompile_tasks)
    return e


def copy_project(home):
    """The Julia project of this program version into the pack's battmo folder (the depot there is kept). The driver
    package goes into the depot (depot\\dev\\SolverStudioBattMo, Pkg's usual place for developed packages): Julia
    records a source inside a depot relative to it ("@depot"), so the precompiled driver stays valid when the pack
    folder is renamed or copied (the GUI builds into <pack>.new and renames it)."""
    os.makedirs(home, exist_ok=True)
    for f in ("Project.toml", "Manifest.toml", "battmo_run.jl"):
        src = os.path.join(PROJECT, f)
        if os.path.isfile(src):
            shutil.copyfile(src, os.path.join(home, f))
    pkg = os.path.join(home, "depot", "dev", "SolverStudioBattMo")
    src = os.path.join(PROJECT, "SolverStudioBattMo")
    same = os.path.isdir(pkg) and all(
        os.path.isfile(os.path.join(pkg, r, f)) and open(os.path.join(src, r, f), "rb").read()
        == open(os.path.join(pkg, r, f), "rb").read()
        for r, _d, fs in ((os.path.relpath(a, src), b, c) for a, b, c in os.walk(src)) for f in fs)
    if not same:                 # (unchanged files are left alone: nothing to recompile)
        shutil.rmtree(pkg, ignore_errors=True)
        shutil.copytree(src, pkg, ignore=shutil.ignore_patterns("__pycache__", "*.pyc"))
    old = os.path.join(home, "SolverStudioBattMo")              # (the first layout, before 2026-12-14 evening)
    if os.path.isdir(old):
        shutil.rmtree(old, ignore_errors=True)


# ------------------------------------------------------------------ the same cell as PyBaMM's
def _f(v):
    return float(v.evaluate()) if hasattr(v, "evaluate") else float(v)


def exchange_coefficient(pv, dom):
    """m_ref of PyBaMM's exchange-current function, j0 = m_ref sqrt(c_e c_s (c_max - c_s)) at 298.15 K, read by
    evaluating PyBaMM's own function (A/m2 (m3/mol)^1.5)."""
    cmax = float(pv[f"Maximum concentration in {dom.lower()} electrode [mol.m-3]"])
    ce, cs = 1000.0, 0.5 * cmax
    j = _f(pv[f"{dom} electrode exchange-current density [A.m-2]"](ce, cs, cmax, 298.15))
    return j / math.sqrt(ce * cs * (cmax - cs))


def window(pv):
    """The electrodes' states of charge at 0 and 100 %: (x_0, x_100, y_100, y_0). 0 %: at rest at the set's lowest
    voltage (2.5 V, PyBaMM's own limit). 100 %: the parameter set's initial state, Chen et al. 2020's full cell, at rest
    at 4.181 V. Real cells rest at 4.172 to 4.180 V two hours after a full charge to 4.2 V (16 cells, data of Brosa
    Planella et al. 2021, tests/make_lgm50_rates_data.py). Until 2026-12-25 100 % was PyBaMM's upper limit, 4.2 V at
    rest, which no charger reaches: every discharge from 100 % gave 1 % too much."""
    import pybamm
    x0, _x, _y, y0 = pybamm.lithium_ion.get_min_max_stoichiometries(pv)
    x100, y100 = (float(pv[f"Initial concentration in {d} electrode [mol.m-3]"])
                  / float(pv[f"Maximum concentration in {d} electrode [mol.m-3]"]) for d in ("negative", "positive"))
    return float(x0), x100, y100, float(y0)


def pybamm_charge(pv, soc):
    """PyBaMM's initial_soc for our state of charge soc (0 to 1): its own scale ends at 4.2 V at rest."""
    import pybamm
    x0, x42, _y42, _y0 = (float(v) for v in pybamm.lithium_ion.get_min_max_stoichiometries(pv))
    return soc * (window(pv)[1] - x0) / (x42 - x0)


def pybamm_overrides(pv, win=None):
    """[(path in BattMo's cell parameters, value)] that make BattMo's chen_2020 cell PyBaMM's Chen2020 cell."""
    if abs(float(pv["Thermodynamic factor"]) - 1.0) > 1e-12:
        raise ValueError("BattMo's electrolyte has no thermodynamic factor: only 1 can be mapped")
    win = win or window(pv)
    ov = []
    ref = {"NegativeElectrode": "Negative", "PositiveElectrode": "Positive"}
    theta = {"NegativeElectrode": (win[0], win[1]), "PositiveElectrode": (win[3], win[2])}
    b_el = {}
    for el, dom in ref.items():
        d = dom.lower()
        vf = float(pv[f"{dom} electrode active material volume fraction"])
        por = float(pv[f"{dom} electrode porosity"])
        if abs(vf + por - 1.0) > 1e-9:
            raise ValueError(f"{dom} electrode: porosity + active volume fraction must be 1 for BattMo's coating")
        R = float(pv[f"{dom} particle radius [m]"])
        b_s = float(pv[f"{dom} electrode Bruggeman coefficient (electrode)"])
        sigma = float(pv[f"{dom} electrode conductivity [S.m-1]"])
        D = pv[f"{dom} particle diffusivity [m2.s-1]"]
        if callable(D):
            raise ValueError(f"{dom} particle diffusivity is a function: only a constant can be mapped")
        b_el[el] = float(pv[f"{dom} electrode Bruggeman coefficient (electrolyte)"])
        am = [el, "ActiveMaterial"]
        ov += [([el, "Coating", "EffectiveDensity"], vf * DENSITY[el]),
               ([el, "Coating", "Thickness"], float(pv[f"{dom} electrode thickness [m]"])),
               ([el, "Coating", "BruggemanCoefficient"], BRUGGEMAN_COATING),
               (am + ["Density"], DENSITY[el]),
               (am + ["MassFraction"], 1.0),
               ([el, "Binder", "MassFraction"], 0.0),
               ([el, "ConductiveAdditive", "MassFraction"], 0.0),
               # BattMo: effective conductivity = vf^1.5 x this; PyBaMM: sigma x vf^b_s (b_s = 0 for Chen2020)
               (am + ["ElectronicConductivity"], sigma * vf ** b_s / vf ** BRUGGEMAN_COATING),
               (am + ["VolumetricSurfaceArea"], 3.0 * vf / R),
               (am + ["ParticleRadius"], R),
               (am + ["DiffusionCoefficient"], float(D)),
               (am + ["MaximumConcentration"], float(pv[f"Maximum concentration in {d} electrode [mol.m-3]"])),
               (am + ["StoichiometricCoefficientAtSOC0"], theta[el][0]),
               (am + ["StoichiometricCoefficientAtSOC100"], theta[el][1]),
               (am + ["ReactionRateConstant"], exchange_coefficient(pv, dom) / BATTMO_F),
               (am + ["ChargeTransferCoefficient"], float(pv[f"{dom} electrode charge transfer coefficient"])),
               (am + ["NumberOfElectronsTransfered"], 1.0)]
    b_sep = float(pv["Separator Bruggeman coefficient (electrolyte)"])
    bs = (b_el["NegativeElectrode"], b_sep, b_el["PositiveElectrode"])
    brug = bs[0] if max(bs) - min(bs) < 1e-12 else {"NegativeElectrode": bs[0], "Separator": bs[1],
                                                        "PositiveElectrode": bs[2]}
    ov += [(["Separator", "Porosity"], float(pv["Separator porosity"])),
           (["Separator", "Thickness"], float(pv["Separator thickness [m]"])),
           (["Separator", "BruggemanCoefficient"], b_sep),
           (["Electrolyte", "BruggemanCoefficient"], brug),
           (["Electrolyte", "Concentration"], float(pv["Initial concentration in electrolyte [mol.m-3]"])),
           (["Electrolyte", "TransferenceNumber"], float(pv["Cation transference number"])),
           (["Electrolyte", "ChargeNumber"], 1.0),
           (["Cell", "ElectrodeGeometricSurfaceArea"],
            float(pv["Electrode height [m]"]) * float(pv["Electrode width [m]"]))]
    return ov


def parameter_values():
    import pybamm
    return pybamm.ParameterValues("Chen2020")


def case_for(p, pv=None, label="", soc0=None, dt_s=None, win=None, extra=None):
    """The BattMo job of a study's values (SOC0 %, C_rate, V_cut) - PyBaMM's cell and initial state."""
    from . import domains as D
    pv = pv or parameter_values()
    win = win or window(pv)
    q_nom = float(pv["Nominal cell capacity [A.h]"])
    current = float(p["C_rate"]) * q_nom
    soc = float(p.get("SOC0", 100.0)) / 100.0 if soc0 is None else float(soc0)
    if dt_s is None:     # ~STEPS steps over the expected discharge; BattMo's schema: TimeStepDuration minimum = 1 s
        dt_s = max(1.0, soc * 1.02 * q_nom * 3600.0 / current / STEPS)
    case = {"label": label or f"{float(p['C_rate']):g}C", "current_A": current, "soc0": soc,
            "v_cut": float(p["V_cut"]), "v_max": 4.4, "dt_s": dt_s, "T_K": 298.15, "ramp": False,
            "grid": D.batt_grid(p["C_rate"]), "overrides": [[list(k), v] for k, v in pybamm_overrides(pv, win)]}
    if extra:
        case.update(extra)
    return case


def open_circuit_voltage(pv, case):
    """The cell's open-circuit voltage at the case's initial state (PyBaMM's open-circuit potentials - the same
    functions BattMo evaluates), V."""
    ov = {tuple(k): v for k, v in case["overrides"]}
    s = case["soc0"]
    x = ov[("NegativeElectrode", "ActiveMaterial", "StoichiometricCoefficientAtSOC0")]
    x += s * (ov[("NegativeElectrode", "ActiveMaterial", "StoichiometricCoefficientAtSOC100")] - x)
    y = ov[("PositiveElectrode", "ActiveMaterial", "StoichiometricCoefficientAtSOC0")]
    y += s * (ov[("PositiveElectrode", "ActiveMaterial", "StoichiometricCoefficientAtSOC100")] - y)
    return _f(pv["Positive electrode OCP [V]"](y)) - _f(pv["Negative electrode OCP [V]"](x))


# ------------------------------------------------------------------ running Julia
def run_job(cases, timeout=None, tag="battmo"):
    """Run BattMo on the cases in one Julia child; returns the out dict (raises NotInstalled / RuntimeError)."""
    loc = find()
    if loc is None:
        raise NotInstalled("BattMo is not installed - Help > Install the Windows solver pack adds Julia and "
                           "BattMo.jl (the battery study's second solver)")
    exe, home = loc
    from ...core import runctl
    wd = os.path.join(os.path.expanduser("~"), ".solverstudio_runs", f"{tag}_{uuid.uuid4().hex[:8]}")
    os.makedirs(wd, exist_ok=True)
    jp, op = os.path.join(wd, "job.json"), os.path.join(wd, "out.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump({"cases": cases}, fh)
    with runctl.stage("battmo"):
        r = runctl.run([exe, f"--project={home}", "--startup-file=no", "--history-file=no", "--color=no",
                        os.path.join(home, "battmo_run.jl"), jp, op], cwd=wd, env=julia_env(home),
                       capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=timeout)
    log = (r.stdout or "") + (r.stderr or "")
    with open(os.path.join(wd, "run.log"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write(log)
    if r.returncode != 0 or not os.path.exists(op):
        lines = [ln.strip() for ln in log.strip().splitlines() if ln.strip()]
        # Julia's error message first (its stack trace follows it), then the end of the log
        err = next((i for i, ln in enumerate(lines) if ln.startswith("ERROR")), None)
        head = " ".join(lines[err:err + 4]) if err is not None else ""
        # what it refuses in the entered values stands in warnings before the error (a box drawn with these signs)
        warned = [ln.strip("\u250c\u2502\u2514 ") for ln in lines[:err] if ln[0] in "\u250c\u2502"]
        if warned:
            head += " BattMo's warnings: " + " ".join(warned)[-900:]
        tail = " | ".join(lines[-4:])
        raise RuntimeError(f"BattMo failed (exit code {r.returncode}): {head[:1700]} ... {tail[-300:]}")
    with open(op, encoding="utf-8") as fh:
        out = json.load(fh)
    shutil.rmtree(wd, ignore_errors=True)
    return out


def end_of_discharge(t, V, Q, v_cut, dt=None):
    """(time [s], capacity [Ah], how) at the cut-off: linear between the two states around it; when the output
    stops one step short of it, the last two states are extended (at most one step)."""
    import numpy as np
    t, V, Q = (np.asarray(a, float) for a in (t, V, Q))
    below = np.nonzero(V <= v_cut)[0]
    if len(t) == 0:
        # only the state at rest came back: BattMo's nonlinear solver could not take the first step (found
        # 2026-12-14 at 5C with 80 cells per particle) - an error, never a result
        raise RuntimeError("BattMo's nonlinear solver did not converge on the first time step (the current step from "
                           "rest is too large for it at this rate) - no result")
    if len(below) and below[0] == 0:
        # (the phrase is what domains.batt_battmo turns into the study's plain "already at the cut-off" reason)
        raise RuntimeError("no valid states: the cell reached the cut-off voltage in its first step")
    if len(t) < 2:
        raise RuntimeError(f"BattMo stopped after its first step at {V[-1]:.4f} V, above the cut-off {v_cut:g} V")
    if len(below):
        i = int(below[0])
        f = (V[i - 1] - v_cut) / (V[i - 1] - V[i]) if V[i - 1] != V[i] else 1.0
        return t[i - 1] + f * (t[i] - t[i - 1]), Q[i - 1] + f * (Q[i] - Q[i - 1]), "interpolated"
    if V[-2] <= V[-1]:
        raise RuntimeError(f"BattMo stopped at {V[-1]:.4f} V before reaching the cut-off {v_cut:g} V")
    step = t[-1] - t[-2]
    dtt = min((V[-1] - v_cut) * step / (V[-2] - V[-1]), dt or step)
    if V[-1] - v_cut > 0.05:
        # (seen at 3C: the electrolyte runs empty near the end and BattMo's Newton solver stops; more time-step cuts
        # did not help - docs/research_battmo_b7.md section 10)
        raise RuntimeError(f"BattMo's solver stopped at {V[-1]:.4f} V, {1000 * (V[-1] - v_cut):.0f} mV above the "
                           f"cut-off, after {Q[-1]:.4g} Ah (at high rates the electrolyte runs empty and BattMo's "
                           "Newton solver cannot go on) - no result")
    rate = (Q[-1] - Q[-2]) / step
    return t[-1] + dtt, Q[-1] + rate * dtt, "extended over the last step"


def series_of(case_out):
    """(t [s], V, I, Q [Ah]) of the loaded cell. BattMo's first state is the cell at rest (t = 0, no current: its
    open-circuit voltage) - left out of the curve; the charge is counted the way BattMo's backward-Euler steps pass
    it (each step at its end-of-step current)."""
    import numpy as np
    t = np.asarray(case_out["t_s"], float)
    V = np.asarray(case_out["V"], float)
    I = np.asarray(case_out["I"], float)
    Q = np.r_[0.0, np.cumsum(I[1:] * np.diff(t))] / 3600.0
    if len(t) and t[0] == 0.0:            # (also when it is the only state: then no step was taken at all)
        return t[1:], V[1:], I[1:], Q[1:]
    return t, V, I, Q


def result_of(case_out, case, nominal_Ah, name=None):
    """A domains.py result (same keys as PyBaMM's) from one BattMo case."""
    import numpy as np
    from . import domains as D
    t, V, I, Q = series_of(case_out)
    t_end, q_end, how = end_of_discharge(t, V, Q, case["v_cut"], case.get("dt_s"))
    keep = t < t_end
    tt = np.r_[t[keep], t_end]
    VV = np.r_[V[keep], case["v_cut"]]
    QQ = np.r_[Q[keep], q_end]
    II = np.r_[I[keep], I[keep][-1] if keep.any() else case["current_A"]]
    # energy from t = 0: the first step at its own (loaded) voltage
    energy = D.batt_energy(np.r_[0.0, tt] / 3600.0, np.r_[VV[0], VV], np.r_[II[0], II])
    return {"name": name or NAME,
            "capacity_Ah": float(q_end), "time_h": float(t_end / 3600.0), "energy_Wh": energy,
            "V_avg": energy / q_end if q_end > 0 else float("nan"),
            "_plot": (QQ, VV, "Voltage [V] vs discharged capacity [Ah]"),
            "_series": {"t_h": tt / 3600.0, "V": VV, "Q_Ah": QQ, "nominal_Ah": float(nominal_Ah),
                        "cell_Ah": (case_out.get("effective") or {}).get("cell_capacity_Ah")},
            "_battmo": {"seconds": case_out.get("seconds"), "steps": case_out.get("steps"), "end": how,
                        "current_A": case_out.get("I_set"), "effective": case_out.get("effective", {})}}


LOWEST_CUT = 2.5            # V, the maker's lowest voltage of this cell


def solve(p):
    """The battery study's BattMo solver: one constant-current discharge of PyBaMM's Chen2020 cell."""
    pv = parameter_values()
    case = case_for(p, pv)
    if open_circuit_voltage(pv, case) <= case["v_cut"]:
        # (the phrase is what domains.batt_battmo turns into the study's plain "already at the cut-off" reason)
        raise RuntimeError("no valid states: the open-circuit voltage at the initial state is below the cut-off")
    out = run_job([case])
    c = out["cases"][0]
    name = f"{NAME} {out.get('battmo_version', '')} P2D".strip()
    if len(series_of(c)[0]) == 0 and case["v_cut"] > LOWEST_CUT:
        # No first step: also what happens when the load pulls the cell below the cut-off at once (100 % charge, 4 V at 2C:
        # PyBaMM said so, BattMo only that its solver did not converge, 2026-12-28). Run to a lower voltage, the curve itself
        # tells which: end_of_discharge reads the cut-off asked for from it.
        c = run_job([dict(case, v_cut=LOWEST_CUT)])["cases"][0]
    return result_of(c, case, float(pv["Nominal cell capacity [A.h]"]), name=name)
