"""System-level domains (no CAD): each DOMAIN has parameters, solvers (independent where possible), outputs,
tolerances and an analytic/reference check used by the benchmarks.

Every solver returns {"name": str, <output key>: value, ..., optional "_plot": (x, y, label)}.
"""
from __future__ import annotations

import math
import os

import numpy as np


# ======================================================================= rotor dynamics
def rotor_ross(p):
    from . import rotor as R
    return R.ross_in_child({k: (float(v) if isinstance(v, (int, float)) else v) for k, v in p.items()})


def rotor_beam(p):
    from . import rotor as R
    ly = R.layout(p)
    mats = R.fe_matrices(ly)
    out = R.sweep("Beam FE (own)", p, lambda s: R.fe_whirl(ly, s, mats=mats), lambda: R.fe_criticals(ly, mats))
    x, shapes, f = R.fe_modes(ly, mats)                  # mode shapes at rest for the views
    out["_modes"] = {"x_m": x, "shapes": shapes, "f": f}
    return out


def rotor_exact(p):
    """A pinned shaft without a disk has an exact answer (beam with shear, rotary inertia and the shaft's own gyroscopic
    effect: rotor.pinned_whirl). Until 2026-12-25 this was the slender-beam formula, as wrong for a thick shaft as the
    two solvers were."""
    if p["disk_kg"] > 0 or float(p.get("bearing_kN_mm", 0.0)) > 0 or float(p.get("overhang_mm", 0.0)) > 0:
        return None
    from . import rotor as R
    ly = R.layout(p)
    (fw1, bw1), (fw2, _bw2) = R.pinned_critical(ly, 1), R.pinned_critical(ly, 2)
    return {"f1": R.pinned_whirl(ly, 1, 0.0)[0] / (2 * math.pi), "f2": R.pinned_whirl(ly, 2, 0.0)[0] / (2 * math.pi),
            "Nc1": fw1 / R.RPM, "Nc2": fw2 / R.RPM, "Nb1": bw1 / R.RPM}


ROTOR_LINES_TOL = 0.5                                    # % - as for the frequencies at rest


def rotor_compare(p, res):
    """The Campbell lines of the solvers, as one more scored row of the verdict: the largest difference in % of the
    first two forward and the first two backward whirl frequencies over the whole sweep (until 2026-12-25 the lines were
    drawn but nobody compared them)."""
    def lines(r):
        return [np.asarray(r["_campbell"][k], float)[:, :2] for k in ("forward_hz", "backward_hz")]
    have = [r for r in res if "error" not in r and "_advisory" not in r and "_campbell" in r]
    if len(have) < 2:
        return []
    ref, vals = lines(have[0]), []
    for r in res:
        if not any(r is h for h in have):
            vals.append(None)
            continue
        d = [abs(a / b - 1.0) if a.shape == b.shape else np.array([np.inf]) for a, b in zip(lines(r), ref)]
        d = max(float(np.max(np.where(np.isfinite(x), x, np.inf))) for x in d)       # a missing line is a difference
        vals.append(100.0 * d)
    return [("Largest difference between the Campbell lines (first two forward and backward) [%]", vals,
             max(v for v in vals if v is not None), ROTOR_LINES_TOL)]


# ======================================================================= combustion
def _gas(p, mech="gri30.yaml"):
    import cantera as ct
    g = ct.Solution(mech)
    g.set_equivalence_ratio(p["phi"], p["fuel"], {"O2": 1.0, "N2": 3.76})
    g.TP = p["T0_K"], p["P_atm"] * ct.one_atm
    return g


def comb_gibbs(p):
    g = _gas(p)
    g.equilibrate("HP", solver="gibbs")
    return {"name": "Cantera equilibrium (gibbs)", "Tad": float(g.T)}


def comb_vcs(p):
    g = _gas(p)
    g.equilibrate("HP", solver="vcs")
    out = {"name": "Cantera equilibrium (vcs)", "Tad": float(g.T)}
    if p.get("flame_speed", 1):
        import cantera as ct
        f = ct.FreeFlame(_gas(p), width=0.03)
        f.set_refine_criteria(ratio=3, slope=0.07, curve=0.14)
        f.solve(loglevel=0, auto=True)
        out["SL"] = float(f.velocity[0])
        out["_plot"] = (f.grid * 1000, f.T, "Flame temperature [K] vs x [mm]")
        prof = {"x_mm": np.asarray(f.grid) * 1000, "T": np.asarray(f.T), "u": np.asarray(f.velocity),
                "hrr": np.asarray(f.heat_release_rate)}
        for sp in (p["fuel"], "O2", "CO2", "H2O", "CO", "NO"):
            if sp in f.gas.species_names:
                prof["X_" + sp] = np.asarray(f.X[f.gas.species_index(sp)])
        out["_profile"] = prof
    return out


def comb_cea(p):
    """NASA CEA (Chemical Equilibrium with Applications, the modernised open-source release, pip `cea`): an
    independent equilibrium code with NASA's own thermodynamic data and every product species the elements allow.
    Same problem as the Cantera solvers: fuel + O2 + 3.76 N2 (by moles) at the equivalence ratio, reactants at T0,
    constant enthalpy and pressure (HP)."""
    import cea
    fuel = p["fuel"]
    reac = cea.Mixture([fuel, "O2", "N2"])
    prod = cea.Mixture([fuel, "O2", "N2"], products_from_reactants=True)
    fu_w = reac.moles_to_weights(np.array([1.0, 0.0, 0.0]))
    ox_w = reac.moles_to_weights(np.array([0.0, 1.0, 3.76]))
    w = reac.of_ratio_to_weights(ox_w, fu_w, reac.weight_eq_ratio_to_of_ratio(ox_w, fu_w, float(p["phi"])))
    h0 = reac.calc_property(cea.ENTHALPY, w, float(p["T0_K"])) / cea.R
    solver = cea.EqSolver(prod, reactants=reac)
    sol = cea.EqSolution(solver)
    solver.solve(sol, cea.HP, h0, cea.units.atm_to_bar(float(p["P_atm"])), w)
    if not sol.converged:
        raise RuntimeError("CEA equilibrium did not converge")
    return {"name": f"NASA CEA {cea.__version__} equilibrium", "Tad": float(sol.T)}


def comb_exact(p):
    # reference values for stoichiometric methane/air at 300 K, 1 atm (GRI-Mech 3.0 literature values)
    if p["fuel"] == "CH4" and abs(p["phi"] - 1) < 1e-9 and abs(p["T0_K"] - 300) < 1 and abs(p["P_atm"] - 1) < 1e-9:
        return {"Tad": 2225.5, "SL": 0.38}
    return None


# ======================================================================= batteries
# The grid of both DFN solvers (BattMo.jl gets the same, battmo_jl.case_for): 20 cells in each electrode and in the
# separator (Chen et al. 2020's own discretisation), and in each particle 40 cells up to 1C, 80 above - Chen 2020's 10
# cells per particle err by 21-31 mV in the first minute of a 1C discharge (the two codes take the surface
# concentration from the cell next to the surface in different first-order ways; measured 2026-12-14:
# docs/research_battmo_b7.md section 9): 40 cells bring that to 3-4 mV at 1C, 2C needs 80
BATT_PARTICLE_CELLS = ((1.0, 40), (float("inf"), 80))       # (C-rate up to, cells per particle)
BATT_POINTS = 600            # output points over a full discharge (the voltage curves are compared point by point)

# How fast the window lets a cell be discharged, and what it says about real cells (2026-12-25: 5C could be entered,
# although at 3C BattMo stops at 2.61 V after 1.84 of PyBaMM's 2.33 Ah and at 5C it cannot take its first step, and
# nothing said that the cell is held at 25 degC while a real one reaches 57 degC at 2C).
BATT_MAX_RATE = 2.0
BATT_1C = 5.0                # A: the nominal capacity of Chen 2020's parameter set, 5 Ah, in an hour
BATT_RATED = 7.275           # A, the maker's limit at 5 to 60 degC: LG Chem, INR21700 M50 18.20Wh, 2016-08-23, item 2.9
# Real LG M50 cells in 25 degC air, full charge to 2.5 V: rate -> number of cells, lowest / mean / highest capacity and
# energy, highest surface temperature [degC]. Published data: tests/make_lgm50_rates_data.py; tests/bench_battery_ref.py
# works this table out again from the data.
BATT_MEASURED = {0.1: {"cells": 7, "Ah": (4.93, 4.97, 5.00), "Wh": (18.0, 18.2, 18.3), "T": 29},
                 0.5: {"cells": 7, "Ah": (4.78, 4.86, 4.93), "Wh": (17.1, 17.4, 17.6), "T": 35},
                 1.0: {"cells": 7, "Ah": (4.78, 4.87, 4.93), "Wh": (16.6, 16.9, 17.1), "T": 46},
                 1.5: {"cells": 3, "Ah": (4.92, 4.93, 4.93), "Wh": (16.6, 16.7, 16.7), "T": 58},
                 2.0: {"cells": 4, "Ah": (4.83, 4.85, 4.87), "Wh": (15.9, 16.0, 16.1), "T": 58}}
BATT_SHORT = 6               # %: so much less than the calculation the weakest of these cells gave at most (0.5C)


def batt_notes(p, status, res=()):
    """What the user must know next to the result: what VERIFIED covers, what real cells gave, that heat is missing."""
    c = float(p["C_rate"])
    out = []
    if status == "verified":
        out.append("Both programs use the same published data of this one cell: they confirm the calculation, not "
                   "another cell or an aged one.")
    m = next((BATT_MEASURED[r] for r in BATT_MEASURED if abs(r - c) < 1e-9), None)
    ok = [r for r in res if "error" not in r and "_advisory" not in r and r.get("capacity_Ah")]
    if m and ok and abs(float(p.get("SOC0", 100.0)) - 100.0) < 1e-9 and abs(float(p["V_cut"]) - 2.5) < 1e-9:
        def than(k, key, what):
            d = 100.0 * (float(np.mean([r[key] for r in ok])) / m[k][1] - 1.0)
            return f"{abs(d):.0f} % {'more' if d > 0 else 'less'} {what}" if abs(d) >= 0.5 else f"the same {what}"
        out.append(f"Real cells at this rate gave {m['Ah'][0]:.2f} to {m['Ah'][2]:.2f} Ah and {m['Wh'][0]:.1f} to "
                   f"{m['Wh'][2]:.1f} Wh ({m['cells']} cells, published tests). The calculation gives "
                   f"{than('Ah', 'capacity_Ah', 'charge')} and {than('Wh', 'energy_Wh', 'energy')} than their average.")
    else:
        out.append(f"Real cells gave up to {BATT_SHORT} % less charge and energy than this calculation in published "
                   "tests (full discharges at 0.1C to 2C). Keep a reserve.")
    r = next((r for r in sorted(BATT_MEASURED) if r >= c - 1e-9), max(BATT_MEASURED))
    out.append("Heating is not calculated: the cell is held at 25 °C. Real cells reached up to "
               f"{BATT_MEASURED[r]['T']} °C on the surface at {r:g}C in 25 °C air; the maker's limit is 60 °C. "
               "Plan the cooling.")
    if c * BATT_1C > BATT_RATED:
        out.append(f"{c * BATT_1C:g} A is more than the 7.3 A the maker allows in steady use.")
    return out


def batt_grid(c_rate):
    n = next(n for c, n in BATT_PARTICLE_CELLS if float(c_rate) <= c + 1e-12)
    return {"x_n": 20, "x_s": 20, "x_p": 20, "r_n": n, "r_p": n}


def batt_cutoff_message(p):
    return (f"At {float(p.get('SOC0', 100.0)):g} % initial charge the cell is already at or below the cut-off "
            f"voltage of {p['V_cut']:g} V under a {p['C_rate']:g}C load - raise the initial charge or lower the "
            "cut-off voltage.")


def batt_charge(pv):
    """Charge between the states the window calls 0 % and 100 % [Ah] (battmo_jl.window): the scale of the initial
    charge. 5.099 Ah for Chen 2020's cell, not the nominal 5 Ah (2026-12-25: the picture of the charge used the nominal
    value and stood too low at the end of a full discharge)."""
    from . import battmo_jl
    x0, x100, _y100, _y0 = battmo_jl.window(pv)
    return float((x100 - x0) * pv["Maximum concentration in negative electrode [mol.m-3]"]
                 * pv["Negative electrode active material volume fraction"] * pv["Negative electrode thickness [m]"]
                 * pv["Electrode height [m]"] * pv["Electrode width [m]"] * battmo_jl.BATTMO_F / 3600.0)


def batt_energy(t_h, V, I):
    """Energy delivered [Wh]: trapezoidal integral of voltage x current over the solver's own output times."""
    t_h, V, I = (np.asarray(a, float) for a in (t_h, V, I))
    return float(np.sum(0.5 * (V[1:] * I[1:] + V[:-1] * I[:-1]) * np.diff(t_h)))


def _pybamm(p, model_name, pv=None, initial=None):
    """PyBaMM's discharge: a constant current (C-rate x the nominal capacity) that ends at the cut-off voltage (the
    model's voltage event), output at ~BATT_POINTS times plus every 0.25 s in the first minute - the voltage falls
    steeply in the first seconds, and the comparison with BattMo interpolates between output points (found
    2026-12-14: one point every 6 s added ~4.5 mV of interpolation error at 1C; docs/research_battmo_b7.md).
    initial: None = the study's initial state of charge (battmo_jl.window), "set" = the parameter set's own initial
    concentrations (Chen 2020's full cell: the window's 100 % since 2026-12-25)."""
    import pybamm
    from . import battmo_jl
    model = {"DFN": pybamm.lithium_ion.DFN, "SPMe": pybamm.lithium_ion.SPMe, "SPM": pybamm.lithium_ion.SPM}[model_name]()
    pv = (pv or pybamm.ParameterValues("Chen2020")).copy()
    q_nom = float(pv["Nominal cell capacity [A.h]"])
    soc = float(p.get("SOC0", 100.0)) / 100.0
    current = float(p["C_rate"]) * q_nom
    pv.update({"Current function [A]": current, "Lower voltage cut-off [V]": float(p["V_cut"])})
    t_end = max(soc, 0.05) * 1.25 * q_nom * 3600.0 / current           # beyond any discharge from this charge
    t_eval = np.unique(np.r_[np.arange(0.0, min(60.0, t_end), 0.25), np.linspace(0.0, t_end, BATT_POINTS + 1)])
    sim = pybamm.Simulation(model, parameter_values=pv, var_pts=batt_grid(p["C_rate"]))
    # the initial state of charge sets the starting electrode concentrations (PyBaMM, from the cell's OCV data)
    try:
        sol = (sim.solve(t_eval) if initial == "set" else
               sim.solve(t_eval, initial_soc=battmo_jl.pybamm_charge(pv, soc)))
    except pybamm.SolverError as e:
        if "initial conditions" in str(e) or "non-positive" in str(e):
            # the voltage event already holds at the start: the cell is at or below the cut-off under the load
            raise ValueError(batt_cutoff_message(p)) from None
        raise
    if sol is None or type(sol).__name__ == "EmptySolution" or not hasattr(sol, "__getitem__"):
        # PyBaMM skips a discharge that cannot start: the cell is already at or below the cut-off (found 2026-12-13:
        # this ended in "TypeError: 'EmptySolution' object is not subscriptable")
        raise ValueError(batt_cutoff_message(p))
    if "Minimum voltage" not in str(getattr(sol, "termination", "")):
        raise RuntimeError(f"PyBaMM stopped before the cut-off voltage ({getattr(sol, 'termination', '?')})")
    t = np.asarray(sol["Time [h]"].entries)
    V = np.asarray(sol["Voltage [V]"].entries)
    Q = np.asarray(sol["Discharge capacity [A.h]"].entries)
    I = np.asarray(sol["Current [A]"].entries)
    e = batt_energy(t, V, I)
    return {"name": f"PyBaMM {model_name}", "capacity_Ah": float(Q[-1]), "time_h": float(t[-1]), "energy_Wh": e,
            "V_avg": e / float(Q[-1]) if Q[-1] > 0 else float("nan"),
            "_plot": (Q, V, "Voltage [V] vs discharged capacity [Ah]"),
            "_series": {"t_h": t, "V": V, "Q_Ah": Q, "nominal_Ah": q_nom, "cell_Ah": batt_charge(pv)}}


def batt_dfn(p):
    # in a child process: PyBaMM's solver holds the interpreter lock for seconds (pybamm_run.py)
    from . import pybamm_run
    return pybamm_run.run(p, "DFN")


def batt_spme(p):
    from . import pybamm_run
    return pybamm_run.run(p, "SPMe")


# a reduced model of the same package (single particle with electrolyte): shown next to the two DFN solvers, never
# counted in the verdict - at high rates it parts from the full model by more than the tolerance by design
batt_spme.advisory = ("a reduced model of the same package (single particle with electrolyte), shown for "
                      "reference - the verdict compares the two full (DFN) solvers")


def batt_battmo(p):
    """BattMo.jl (SINTEF), the second, independent DFN solver - Julia from the Windows solver pack, the same cell
    and initial state as PyBaMM's (battmo_jl.py)."""
    from . import battmo_jl
    try:
        return battmo_jl.solve(p)
    except RuntimeError as e:
        if "no valid states" in str(e):         # BattMo: the cell could not take a single step above the cut-off
            raise ValueError(batt_cutoff_message(p)) from None
        raise


batt_battmo.label = "BattMo"

BATT_CURVE_FRACTION = 0.95   # the voltage curves are compared up to 95 % of the shorter discharge (the end is scored
BATT_CURVE_TOL_MV = 10.0     # by the capacity); tolerance fixed before the first run - docs/research_battmo_b7.md


def batt_curve_diff(a, b, frac=BATT_CURVE_FRACTION):
    """Largest |V_a - V_b| [mV] at the same discharged capacity, from the first capacity both curves have to frac of
    the shorter discharge (each curve linear between its own output points)."""
    Qa, Va, Qb, Vb = (np.asarray(x, float) for x in (a["Q_Ah"], a["V"], b["Q_Ah"], b["V"]))
    q0 = max(Qa[0], Qb[0])
    q1 = frac * min(Qa[-1], Qb[-1])
    if q1 <= q0:
        return float("nan")
    q = np.linspace(q0, q1, 4000)
    return float(1000.0 * np.max(np.abs(np.interp(q, Qa, Va) - np.interp(q, Qb, Vb))))


def batt_compare(p, res):
    """The voltage curves of the solvers against PyBaMM's DFN, as one more scored row of the verdict (a reference-only
    solver's difference is shown, not counted)."""
    ref = next((r for r in res if r.get("_fn") == "batt_dfn" and "error" not in r and "_series" in r), None)
    if ref is None:
        return []
    vals, counted = [], []
    for r in res:
        if "error" in r or "_series" not in r:
            vals.append(None)
        elif r is ref:
            vals.append(0.0)
        else:
            d = batt_curve_diff(ref["_series"], r["_series"])
            vals.append(d)
            if "_advisory" not in r and np.isfinite(d):
                counted.append(d)
    if not counted:
        return []
    pct = round(100 * BATT_CURVE_FRACTION)
    return [(f"Largest voltage difference from PyBaMM DFN (0-{pct} % of the discharge) [mV]", vals, max(counted),
             BATT_CURVE_TOL_MV)]


def batt_exact(p):
    # LG M50 (Chen2020): nominal 5 Ah; at C/20 the delivered capacity approaches the nominal one
    return None


# ======================================================================= multibody
def _pend_exact(L, th0, g=9.81):
    from scipy.special import ellipk
    return 4 * math.sqrt(L / g) * ellipk(math.sin(th0 / 2) ** 2)


def mb_scipy(p):
    from scipy.integrate import solve_ivp
    L, th0, g = p["L_m"], math.radians(p["theta0_deg"]), 9.81

    def rhs(t, y):
        return [y[1], -g / L * math.sin(y[0])]
    ev = lambda t, y: y[1]
    ev.direction = 1
    sol = solve_ivp(rhs, [0, 10 * _pend_exact(L, th0)], [th0, 0.0], rtol=1e-11, atol=1e-12, events=ev,
                    dense_output=True)
    te = sol.t_events[0]          # omega crosses zero upward once per period (at the far swing)
    T = float(te[1] - te[0]) if len(te) >= 2 else float("nan")
    tt = np.linspace(0, 3 * T, 600)
    return {"name": "SciPy ODE (angle form)", "period": T, "_plot": (tt, np.degrees(sol.sol(tt)[0]),
                                                                       "Angle [deg] vs time [s]")}


def mb_exudyn(p):
    import exudyn as exu
    from exudyn.utilities import (MassPoint, NodePoint, MarkerNodePosition, ObjectGround, MarkerBodyPosition,
                                  DistanceConstraint, LoadCoordinate, MarkerNodeCoordinate)
    L, th0, g = p["L_m"], math.radians(p["theta0_deg"]), 9.81
    SC = exu.SystemContainer()
    mbs = SC.AddSystem()
    x0, y0 = L * math.sin(th0), -L * math.cos(th0)
    n = mbs.AddNode(NodePoint(referenceCoordinates=[x0, y0, 0]))
    mbs.AddObject(MassPoint(physicsMass=1.0, nodeNumber=n))
    gnd = mbs.AddObject(ObjectGround(referencePosition=[0, 0, 0]))
    mG = mbs.AddMarker(MarkerBodyPosition(bodyNumber=gnd, localPosition=[0, 0, 0]))
    mN = mbs.AddMarker(MarkerNodePosition(nodeNumber=n))
    mbs.AddObject(DistanceConstraint(markerNumbers=[mG, mN], distance=L))
    mc = mbs.AddMarker(MarkerNodeCoordinate(nodeNumber=n, coordinate=1))
    mbs.AddLoad(LoadCoordinate(markerNumber=mc, load=-g))
    mcz = mbs.AddMarker(MarkerNodeCoordinate(nodeNumber=n, coordinate=2))
    mbs.Assemble()
    Tex = _pend_exact(L, th0)
    sim = exu.SimulationSettings()
    steps = 20000
    sim.timeIntegration.numberOfSteps = steps
    sim.timeIntegration.endTime = 2.4 * Tex
    sim.timeIntegration.verboseMode = 0
    sim.solutionSettings.writeSolutionToFile = False
    sim.timeIntegration.generalizedAlpha.spectralRadius = 1.0
    sim.timeIntegration.newton.relativeTolerance = 1e-12
    sim.displayStatistics = False
    ths, ts = [], []

    def pre(mbs_, t):
        q = mbs_.GetNodeOutput(n, exu.OutputVariableType.Position)
        ths.append(math.atan2(q[0], -q[1]))           # swing angle from the vertical
        ts.append(t)
        return True
    mbs.SetPreStepUserFunction(pre)
    exu.SolveDynamic(mbs, sim)
    th, ts = np.array(ths), np.array(ts)
    # downward zero crossings of the angle (once per period), linearly interpolated
    idx = np.nonzero((th[:-1] > 0) & (th[1:] <= 0))[0]
    if len(idx) < 2:
        return {"name": "Exudyn", "period": float("nan")}
    tc = [ts[i] + th[i] / (th[i] - th[i + 1]) * (ts[i + 1] - ts[i]) for i in idx[:2]]
    tp = tc[1] - tc[0]
    keep = ts <= 2.4 * Tex
    step = max(1, int(keep.sum()) // 600)
    return {"name": "Exudyn (constrained mass point)", "period": float(tp),
            "_plot": (ts[keep][::step], np.degrees(th[keep][::step]), "Angle [deg] vs time [s]")}


def mb_exact(p):
    return {"period": _pend_exact(p["L_m"], math.radians(p["theta0_deg"]))}


# ======================================================================= optimisation
# The lightest solid rectangular cantilever (width b, height h, load F down at the tip). Until 2026-12-25 only the
# bending stress and the bending part of the deflection were limited: a 4 x 70.7 mm section was called VERIFIED that
# tips over sideways at about half its load, and nothing said so.
CANT_LIMITS = (("stress", "S_MPa", "the bending stress at the wall", "MPa"),
               ("defl", "dmax_mm", "the tip deflection", "mm"), ("side", "SF_side", "sideways buckling", ""))


def cant_values(p, b, h):
    """What a b x h cantilever does under the tip load (numbers or arrays):
    stress: bending stress at the wall, 6 F L / (b h^2) [MPa]
    defl:   tip deflection [mm], bending plus shear: F L^3 / (3 E I) + F L / (kappa A G) with kappa = 5/6 (the
            Timoshenko-Ehrenfest cantilever: https://en.wikipedia.org/wiki/Timoshenko-Ehrenfest_beam_theory)
    side:   the load that makes it tip over sideways / the tip load: 4.013 sqrt(E Iz G J) / L^2 for a load at
            mid-height, times 1 - (h/2) / L sqrt(E Iz / (G J)) because here it sits on the top edge - L. N. Virgin,
            P. S. Harvey Jr., "A lateral-torsional buckling demonstration model using 3D printing", Engineering
            Structures 280 (2023) 115682, eq. (1) and (2), https://par.nsf.gov/servlets/purl/10410704. A section wider
            than high does not tip over; the formula still gives it a finite load, which is on the safe side.
    J, long x short^3 (1/3 - 0.21 s (1 - s^4 / 12)) with s = short / long, errs by less than 4 % (Young and Budynas,
    Roark's Formulas, 7th edition, as given on https://en.wikipedia.org/wiki/Torsion_constant)."""
    F, L, E = float(p["F_N"]), float(p["L_mm"]), float(p["E_GPa"]) * 1000.0
    b, h = np.asarray(b, float), np.asarray(h, float)
    G = E / (2.0 * (1.0 + float(p["nu"])))
    lng, sht = np.maximum(b, h), np.minimum(b, h)
    s = sht / lng
    J = lng * sht ** 3 * (1.0 / 3.0 - 0.21 * s * (1.0 - s ** 4 / 12.0))
    Iz = h * b ** 3 / 12.0
    top = np.maximum(1.0 - 0.5 * h / L * np.sqrt(E * Iz / (G * J)), 0.05)
    return {"stress": 6.0 * F * L / (b * h ** 2),
            "defl": F * L ** 3 / (3.0 * E * b * h ** 3 / 12.0) + 1.2 * F * L / (G * b * h),
            "side": 4.013 * np.sqrt(E * Iz * G * J) / L ** 2 * top / F}


def cant_margins(p, b, h):
    """One margin per limit, 0 on the limit, 0.01 = 1 % to spare. The logarithm keeps them of one size from the
    smallest section to the largest."""
    v = cant_values(p, b, h)
    return [np.log(float(p["S_MPa"]) / v["stress"]), np.log(float(p["dmax_mm"]) / v["defl"]),
            np.log(v["side"] / float(p["SF_side"]))]


def _cant_result(name, p, b, h, area):
    v = cant_values(p, b, h)
    return {"name": name, "area": float(area), "b": float(b), "h": float(h), **{k: float(x) for k, x in v.items()}}


def _cant_optimise(p, method):
    lo, hi = [p["bmin"], p["hmin"]], [p["bmax"], p["hmax"]]
    x, area = method(lambda x: x[0] * x[1], lambda x: np.array(cant_margins(p, x[0], x[1])), lo, hi)
    return x[0], x[1], area


def opt_scipy(p):
    from . import optim
    return _cant_result("SciPy SLSQP", p, *_cant_optimise(p, optim.slsqp))


def opt_pymoo(p):
    from . import optim
    return _cant_result("pymoo GA (+COBYLA polish)", p, *_cant_optimise(p, optim.genetic))


def _root(f, a, b):
    """x in [a, b] where f changes its sign (false position, Illinois rule). The panel asks for the best section at
    every number typed: loading SciPy's root finders for that held the window for seconds (2026-12-25)."""
    fa, fb, x, kept = f(a), f(b), a, 0
    for _ in range(200):
        last, x = x, (a * fb - b * fa) / (fb - fa)
        if not a < x < b:
            x = 0.5 * (a + b)
        fx = f(x)
        if fx == 0.0 or abs(x - last) <= 1e-15 * abs(x) or b - a <= 1e-15 * abs(b):
            break
        if (fx > 0.0) == (fa > 0.0):
            a, fa, fb, kept = x, fx, fb * (0.5 if kept == 1 else 1.0), 1
        else:
            b, fb, fa, kept = x, fx, fa * (0.5 if kept == -1 else 1.0), -1
    return x


def opt_exact(p):
    """The best section of the formulas in cant_values, without an optimiser. At a given height each limit asks for a
    least width; the area h x b falls with h where stress or deflection rules and rises where the smallest width or
    sideways buckling rules (b ~ h^-1/3), so the best height is where the two meet, or a bound. None: no section fits.
    (Until 2026-12-25 this knew only optima at the smallest width and gave nothing when the largest height ruled.)"""
    F, L, E = float(p["F_N"]), float(p["L_mm"]), float(p["E_GPa"]) * 1000.0
    G = E / (2.0 * (1.0 + float(p["nu"])))

    def b_side(h):
        def need(lb):
            return float(cant_margins(p, math.exp(lb), h)[2])
        wide = math.log(1.5 * L)        # (the load it tips over at rises with the width up to 1.6 times the length)
        if need(wide) < 0.0:
            return 1e6 * L              # a very low beam: no width is enough
        return math.exp(_root(need, math.log(1e-9 * h), wide))

    def falling(h):
        return h * max(6.0 * F * L / (float(p["S_MPa"]) * h ** 2),
                       (4.0 * F * L ** 3 / (E * h ** 3) + 1.2 * F * L / (G * h)) / float(p["dmax_mm"]))

    def rising(h):
        return h * max(float(p["bmin"]), b_side(h))
    lo, hi = float(p["hmin"]), float(p["hmax"])

    def width(h):
        return max(falling(h), rising(h)) / h
    if width(hi) > float(p["bmax"]) * (1.0 + 1e-12):
        return None                                     # the least width falls with the height: nothing fits
    if width(lo) > float(p["bmax"]):
        lo = math.exp(_root(lambda x: math.log(width(math.exp(x)) / float(p["bmax"])), math.log(lo), math.log(hi)))
    if rising(lo) >= falling(lo):
        h = lo
    elif rising(hi) <= falling(hi):
        h = hi
    else:
        h = math.exp(_root(lambda x: math.log(rising(math.exp(x)) / falling(math.exp(x))), math.log(lo), math.log(hi)))
    b = width(h)
    v = cant_values(p, b, h)
    return {"area": b * h, "b": b, "h": h, **{k: float(x) for k, x in v.items()}}


def cant_ruled_by(p, b, h, tol=1e-3):
    """The limits and bounds the section b x h sits on, in plain words: they decide its size."""
    out = [name for g, (_k, _p, name, _u) in zip(cant_margins(p, b, h), CANT_LIMITS) if abs(float(g)) <= tol]
    for x, k, name in ((b, "bmin", "the smallest width"), (b, "bmax", "the largest width"),
                       (h, "hmin", "the smallest height"), (h, "hmax", "the largest height")):
        if abs(x - float(p[k])) <= tol * float(p[k]):
            out.append(name)
    return out


def cant_notes(p, res):
    """What the user must know next to the best section: what decided it, and what nobody has checked."""
    ok = [r for r in res if "error" not in r]
    out = []
    if not ok:
        return out
    r = ok[0]
    b, h, L = r["b"], r["h"], float(p["L_mm"])
    ruled = cant_ruled_by(p, b, h)
    if ruled:
        out.append("What decides the size: " + (" and ".join(ruled) if len(ruled) < 3 else ", ".join(ruled)) + ".")
    if max(b, h) > L / 5.0:
        out.append("The beam is short for its section (less than five times as long as high or wide): these formulas "
                   "lose accuracy there. Check it with a Static study.")
    if r["defl"] > L / 10.0:
        out.append("The tip moves more than a tenth of the length: the formulas are made for small movements. Check it "
                   "with a Static study with large displacements.")
    out.append("Not checked: the joint at the wall, holes and notches, loads that repeat, sideways loads and the "
               "beam's own weight. Check the chosen section with a Static and a Buckling study before you build it.")
    return out


# ======================================================================= WSL helpers (antenna, radiation)
def _wsl_job(python, script_rel, job, tag, timeout=6 * 3600):
    """Run a self-contained script inside WSL: python <script> job.json out.json. Returns the out dict."""
    import json
    import os
    import uuid
    from ...core import wsl
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))          # .../solverstudio/modules
    wd = os.path.join(os.path.expanduser("~"), ".solverstudio_runs", f"{tag}_{uuid.uuid4().hex[:8]}")
    os.makedirs(wd, exist_ok=True)
    jp, op = os.path.join(wd, "job.json"), os.path.join(wd, "out.json")
    json.dump(job, open(jp, "w"))
    distro = wsl.distro_for("ccx") or "Ubuntu"
    cmd = (f"cd {wsl.q(wd)} && {python} {wsl.q(os.path.join(here, script_rel))} job.json out.json "
           f"> run.log 2>&1")
    r = wsl.run(distro, cmd, timeout=timeout)
    if r.returncode != 0 or not os.path.exists(op):
        lp = os.path.join(wd, "run.log")
        tail = "".join(open(lp, errors="replace").readlines()[-12:]) if os.path.exists(lp) else (r.stderr or "")
        raise RuntimeError(f"{os.path.basename(script_rel)} failed (rc {r.returncode}): {tail[-900:]}")
    return json.load(open(op))


def _solver_job(component, wsl_python, script_rel, job, tag, timeout=6 * 3600):
    """Run a self-contained solver script (python <script> job.json out.json) with the Python of the Windows solver
    pack when the pack has `component` (core/native.py), else inside WSL with `wsl_python`."""
    from ...core import native
    if native.has(component):
        here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))      # .../solverstudio/modules
        return native.run_job(os.path.join(here, script_rel), job, tag, timeout=timeout)
    return _wsl_job(wsl_python, script_rel, job, tag, timeout)


def wsl_solvers():
    """The WSL solver distro is there (Meep, GetDP and the other Linux-only codes live in it) - False on a PC without
    WSL or with SOLVERSTUDIO_NO_WSL=1."""
    try:
        from ...core import wsl
        return wsl.distro_for("ccx") is not None
    except Exception:  # noqa: BLE001
        return False


def _child_json(module, payload, what):
    """Run one of the app's own solvers in a child process of this Python: python -m <module> with the payload as JSON
    on stdin, the result as the last JSON line on stdout. A long NumPy / scikit-fem run in the GUI's own process holds
    the interpreter lock and freezes the window (tests/gui_smoke_param.py P4a allows 2 s), as ROSS did (rotor.py)."""
    import json
    import subprocess
    import sys
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    from ...core import runctl                 # Stop ends it; its output is a sign of life (2026-12-13)
    r = runctl.run([sys.executable, "-m", module], input=json.dumps(payload), capture_output=True, text=True,
                       cwd=root, creationflags=flags)
    line = next((ln for ln in r.stdout.splitlines()[::-1] if ln.startswith("{")), None)
    if r.returncode != 0 or line is None:
        tail = (r.stderr or r.stdout).strip().splitlines()[-3:]
        if not tail:                     # (found 2026-12-22: an empty reason when the process was ended from outside)
            tail = [f"the solver process ended without a message (exit code {r.returncode}): it was stopped from "
                    f"outside or ran out of memory - close other programs and run again"]
        raise RuntimeError(f"{what} failed: " + " | ".join(tail))
    return json.loads(line)


NEC_WSL_PY = "~/miniconda3/envs/em/bin/python"
OEMS_WSL_PY = "~/miniconda3/envs/oems/bin/python"


def nec_job(job, tag="nec"):
    """NEC-2 (PyNEC): the Windows solver pack's PyNEC 2.4.1, else the 'em' environment in WSL."""
    return _solver_job("pynec", NEC_WSL_PY, os.path.join("antenna", "nec_antenna.py"), job, tag)


# ======================================================================= antennas
C_LIGHT = 299792458.0
ETA0 = 376.730313668                    # impedance of free space (ohm), CODATA mu0 c
ANT_KINDS = ["dipole", "monopole", "loop", "yagi"]
ANT_KIND_LABELS = {"dipole": "Dipole (centre-fed)", "monopole": "Monopole on a ground plane",
                   "loop": "Small loop (uniform current)", "yagi": "Yagi-Uda (published design)"}
# Yagi-Uda designs, in wavelengths at the design frequency (docs/research_closeout_em_radiation.md, 1c):
#   Stutzman & Thiele Table 8.1, 5 elements, spacing 0.15, conductor diameter 0.005; the NEC-2 run of this row in
#   the University of Utah ECE 5324 NEC lecture (99 segments, radius 0.0025, centre feed) gives 9.31 dBi and
#   9.03 + j28.9 ohm - reproduced here to the digit (2026-12-10)
#   NBS Technical Note 688 (Viezbicke 1976) Table 1, 0.4-wavelength column: reflector 0.482, director 0.424,
#   spacing 0.2, diameter 0.0085, measured 7.1 dB over a half-wave dipole (+-0.5 dB). The report gives no driven-
#   element length (it used a folded dipole matched to 50 ohm); 0.47 wavelength is this app's choice (stated).
YAGI_DESIGNS = {
    "5 elements (Stutzman & Thiele)": {"x": [0.0, 0.15, 0.30, 0.45, 0.60], "L": [0.505, 0.476, 0.456, 0.456, 0.456],
                                       "driven": 1, "radius": 0.0025, "segments": 99},
    "3 elements (NBS TN 688)": {"x": [-0.2, 0.0, 0.2], "L": [0.482, 0.47, 0.424], "driven": 1, "radius": 0.00425,
                                "segments": 31, "measured_dBd": 7.1},
}


def _ant_kind(p):
    return p.get("kind", "dipole")


def yagi_elements(p):
    """[(x m, length m)], driven index, radius m, f0 Hz of the chosen Yagi design."""
    d = YAGI_DESIGNS[p.get("design") or next(iter(YAGI_DESIGNS))]
    f0 = p["f0_MHz"] * 1e6
    lam = C_LIGHT / f0
    return [(x * lam, L * lam) for x, L in zip(d["x"], d["L"])], d["driven"], d["radius"] * lam, f0, d


def _ant_job(p):
    kind = _ant_kind(p)
    j = {"kind": kind, "f_start": p["f_start_MHz"] * 1e6, "f_end": p["f_end_MHz"] * 1e6, "n_freq": 101}
    if kind == "dipole":
        j.update(length=p["L_m"], radius=p["radius_mm"] / 1000.0)
    elif kind == "monopole":
        j.update(height=p["h_m"], radius=p["radius_mm"] / 1000.0)
    elif kind == "loop":
        j.update(diameter=p["loop_d_mm"] / 1000.0, radius=p["loop_wire_mm"] / 1000.0, n_freq=21)
    else:
        els, drv, a, f0, d = yagi_elements(p)
        j.update(elements=[list(e) for e in els], driven=drv, radius=a, f0=f0, f_start=0.9 * f0, f_end=1.1 * f0,
                 n_freq=21, segments=d["segments"])
    return j


def _ant_result(name, d, kind="dipole"):
    f, Rr = np.array(d["f"]), np.array(d["R"])
    X = np.array(d["X"]) if d.get("X") is not None else None
    out = {"name": name, "_plot": (f / 1e6, Rr, "Input resistance R [ohm] vs f [MHz]"),
           "_curves": {"f_MHz": f / 1e6, "R": Rr, "X": X}}
    fm = 0.5 * (f[0] + f[-1])
    if kind == "loop":
        out["Rrad_mid"] = float(np.interp(fm, f, Rr))
        return out
    if kind == "yagi":
        out.update(G_fwd=d["gain_fwd_dBi"], FB=d["gain_fwd_dBi"] - d["gain_back_dBi"],
                   _pattern=(np.array(d["pattern_phi_deg"]), np.array(d["pattern_dBi"])))
        if "R_f0" in d:
            out.update(R_f0=d["R_f0"], X_f0=d["X_f0"])
        return out
    idx = np.nonzero((X[:-1] < 0) & (X[1:] >= 0))[0]
    if len(idx):
        i = idx[0]
        fr = f[i] - X[i] * (f[i + 1] - f[i]) / (X[i + 1] - X[i])
        out["f_res"] = float(fr / 1e6)
        out["R_res"] = float(np.interp(fr, f, Rr))
    out["R_mid"] = float(np.interp(fm, f, Rr))
    if "average_gain" in d:
        out["_average_gain"] = d["average_gain"]
    return out


def ant_nec(p):
    kind = _ant_kind(p)
    return _ant_result("NEC-2 (method of moments)" + (", a source on every side" if kind == "loop" else ""),
                       nec_job(_ant_job(p)), kind)


def ant_nec_gap(p):
    """Loops only: NEC-2 with one feed gap - a real loop's current is not uniform (shown, not counted)."""
    if _ant_kind(p) != "loop":
        return None
    return _ant_result("NEC-2, one feed gap", nec_job(dict(_ant_job(p), feed="gap")), "loop")


ant_nec_gap.advisory = ("shown for reference: a real loop fed at one gap does not carry the same current all round, so "
                        "its resistance reads higher than the small-loop (uniform current) value - by about "
                        "12.5 (C / wavelength)^2 (NEC-2, measured 2026-12-10; the same on 12 to 72 sides)")


def ant_meep(p):
    kind = _ant_kind(p)
    script = {"dipole": "meep_dipole.py", "monopole": "meep_monopole.py"}.get(kind)
    if script is None:
        # Yagi: not axisymmetric (Meep runs here in cylindrical coordinates). Small loop: a ring current is
        # axisymmetric, but its radiation resistance is ~1e-4 of its reactance, so the induced-EMF reading at the
        # ring is ill-conditioned (tried 2026-12-10: 100x off) - the loop is checked against the exact formula.
        return None
    if not wsl_solvers():
        # Meep has no Windows build (conda-forge pymeep: Linux / macOS only); without WSL the dipole and monopole are
        # cross-checked by NEC-2 and the app's own wire method of moments (ant_mom)
        return None
    return _ant_result("Meep (FDTD, cylindrical)", _wsl_job("python3", os.path.join("antenna", script), _ant_job(p),
                                                            "meep"), kind)


def ant_openems(p):
    if _ant_kind(p) != "dipole":
        # a Yagi on openEMS was tried 2026-12-10: its one-cell-thick wires act about one cell longer than drawn (a
        # thin-wire dipole resonated 3.5 % low against NEC-2), which turns the directors into reflectors - so the
        # Yagi's second solver is the app's own wire method of moments (ant_mom)
        return None
    return _ant_result("openEMS (FDTD, Cartesian)", _solver_job("openems", OEMS_WSL_PY,
                                                                os.path.join("antenna", "openems_dipole.py"),
                                                                _ant_job(p), "oems"), "dipole")


def ant_mom(p):
    """The app's own wire method of moments (modules/antenna/hallen.py: Galerkin, triangle currents) - independent of
    NEC-2's formulation; runs on any PC (Windows, no WSL), in a child process of this Python. The Yagi-Uda; the dipole;
    the monopole as half the dipole of twice its height (image theory over the infinite perfect ground NEC-2's monopole
    stands on too: Nikolova Lecture 9 Eq. 9.66, Z_monopole = Z_dipole / 2). The loop has its exact answer instead."""
    kind = _ant_kind(p)
    if kind not in ("yagi", "dipole", "monopole"):
        return None
    mod = "solverstudio.modules.antenna.hallen"
    if kind == "yagi":
        els, drv, a, f0, _d = yagi_elements(p)
        d = _child_json(mod, {"elements": [list(e) for e in els], "radius": a, "f0": f0, "driven": drv,
                              "freqs": [f0 * (0.9 + 0.02 * i) for i in range(11)]}, "the wire method of moments")
        return _ant_result("Wire method of moments (own)", d, "yagi")
    j = _ant_job(p)
    L = j["length"] if kind == "dipole" else 2.0 * j["height"]
    freqs = np.linspace(j["f_start"], j["f_end"], int(j["n_freq"]))
    # a single (often fat) wire: the exact thin-wire kernel (current on the cylinder's surface) and a feed gap one wire
    # diameter wide (a uniform field over it) - a zero-width gap on a fat wire adds a gap capacitance that shifts the
    # resonance up (default dipole, radius 10 mm: 278.6 MHz with a zero gap, 276.4 MHz with a 20 mm gap; NEC-2
    # 272.6 with its 23.8 mm source segment, Meep 272.6 - measured 2026-12-11)
    d = _child_json(mod, {"elements": [[0.0, L]], "radius": j["radius"], "f0": float(freqs[len(freqs) // 2]),
                          "driven": 0, "freqs": freqs.tolist(), "kernel": "exact", "gap": 2.0 * j["radius"]},
                    "the wire method of moments")
    if kind == "monopole":
        d = dict(d, R=[r / 2.0 for r in d["R"]], X=[x / 2.0 for x in d["X"]])
    return _ant_result("Wire method of moments (own)", d, kind)


def loop_rrad_exact(f, b):
    """Radiation resistance (ohm) of a circular loop of radius b (m) carrying the same current all round, at f (Hz):
    R = (pi eta (beta b)^2 / 2) * integral_0^pi J1(beta b sin t)^2 sin t dt (Nikolova, Lecture 12, Eq. 12.28 with
    (omega mu)^2 = beta^2 eta^2; small loop limit 20 pi^2 (C / lambda)^4 - research_closeout_em_radiation.md, 1b)."""
    from scipy import integrate, special
    bb = 2 * math.pi * f / C_LIGHT * b
    val, _ = integrate.quad(lambda t: special.j1(bb * math.sin(t)) ** 2 * math.sin(t), 0.0, math.pi, limit=200)
    return math.pi * ETA0 * bb * bb / 2 * val


# openEMS is run and shown, but it is not counted in the verdict. On the default fat dipole (radius 10 mm,
# L 0.5 m), its resonance agrees with NEC-2 within 0.2 % (272.2 vs 272.6 MHz, 0.625 mm cells, 40 cells per
# wavelength). Its resistance above resonance, however, is 24 % high (R at mid-sweep 132 vs NEC 107 / Meep 100 ohm)
# and does not converge to NEC with mesh refinement (mesh study 2026-12-08). The lumped port on a Cartesian grid
# does not model the feed gap of a fat cylinder the way the thin-wire (NEC) and cylindrical (Meep) models do.
# With the app's default grid (2026-12-09 systems benchmark) its resonance is also 4 % low (261.6 MHz vs 272.6).
ant_openems.advisory = lambda p: (None if _ant_kind(p) == "yagi" else
                                  "shown for reference only, not counted in the verdict: with its lumped feed port "
                                  "on a Cartesian grid it reads the resonance about 4 % low and the resistance above "
                                  "resonance about 25 % high on fat wires")


def ant_exact(p):
    """The small loop: the uniform-current radiation resistance at mid-sweep (exact). The others have no closed form
    for a wire of finite radius (the monopole = half the dipole of twice its height, by image theory, is checked in
    tests/bench_antennas.py)."""
    if _ant_kind(p) == "loop":
        return {"Rrad_mid": loop_rrad_exact(0.5 * (p["f_start_MHz"] + p["f_end_MHz"]) * 1e6, p["loop_d_mm"] / 2000.0)}
    return None


# ======================================================================= radiation shielding
# A gamma-ray or neutron pencil beam through a slab of one to three layers, or an isotropic 1 MeV gamma point source
# in an (effectively infinite) medium; OpenMC (WSL) and Geant4, or on Windows without WSL Geant4 and SolverStudio's own
# photon Monte Carlo (gamma rays; neutrons: Geant4 + the exact uncollided answer). Every constant below is quoted with
# its URL in docs/research_closeout_em_radiation.md (Topic 2 and "B9 implementation") and docs/research_no_wsl_radiation.md.
RAD_MATERIALS = {      # name: (elements by atom fraction, density g/cm3, Geant4 NIST material - None: built from atoms)
    "iron": ({"Fe": 1.0}, 7.874, "G4_Fe"),
    "lead": ({"Pb": 1.0}, 11.35, "G4_Pb"),
    "aluminium": ({"Al": 1.0}, 2.699, "G4_Al"),
    "water": ({"H": 2.0, "O": 1.0}, 1.0, "G4_WATER"),
    # NIST X-ray Table 2 density 9.300E-01; Geant4's G4_POLYETHYLENE is 0.94 g/cm3, so Geant4 builds it from C + 2 H
    "polyethylene": ({"C": 1.0, "H": 2.0}, 0.930, None),
}
RAD_LABELS = {"iron": "Iron", "lead": "Lead", "aluminium": "Aluminium", "water": "Water",
              "polyethylene": "Polyethylene"}
RAD_NEUTRON_MATERIALS = ("water", "polyethylene", "iron", "lead")       # benchmarked: tests/bench_radiation_b9.py
RAD_POINT_MATERIALS = ("water", "iron", "lead")                          # the published 1 MeV buildup factors
# NIST XCOM / Hubbell & Seltzer mass attenuation coefficients mu/rho (cm2/g), read from the NIST tables 2026-12-06
# (polyethylene: ComTab/polyethylene.html, read 2026-12-10)
NIST_MU = {"iron": {0.5: 8.414e-2, 1.0: 5.995e-2, 2.0: 4.265e-2}, "lead": {0.5: 1.614e-1, 1.0: 7.102e-2, 2.0: 4.606e-2},
           "aluminium": {0.5: 8.445e-2, 1.0: 6.146e-2, 2.0: 4.324e-2}, "water": {0.5: 9.687e-2, 1.0: 7.072e-2, 2.0: 4.942e-2},
           "polyethylene": {0.5: 9.947e-2, 1.0: 7.262e-2, 2.0: 5.064e-2}}
ENDF = "~/nucdata/endfb80/endf-b8.0-hdf5/endfb-viii.0-hdf5/cross_sections.xml"
RAD_PY = "~/miniconda3/envs/rad/bin/python"
RAD_G_CUT_EV = 1e4          # photons below 10 keV are stopped in both codes
RAD_N_CUT_EV = 1.0          # neutrons below 1 eV are stopped in both codes (neither has the water / polyethylene
#                             thermal-scattering data switched on, so thermal neutrons are left out of both)
RAD_POINT_MEV = 1.0         # the point source: 1 MeV gamma rays, the energy of the published buildup factors
# NUREG/CR-5740 (ANS-6.4.3 data) Table 3, exposure buildup factors, point isotropic source in an infinite medium,
# 1 MeV, at R mean free paths (mu without coherent scattering) - research 2b, CONFIRMED
NUREG_B_1MEV = {
    "water": {0.5: 1.47, 1.0: 2.08, 2.0: 3.62, 3.0: 5.50, 4.0: 7.68, 5.0: 10.1, 6.0: 12.8, 7.0: 15.8, 8.0: 19.0,
              10.0: 26.1},
    "iron": {0.5: 1.41, 1.0: 1.85, 2.0: 2.85, 3.0: 4.00, 4.0: 5.30, 5.0: 6.74, 6.0: 8.31, 7.0: 10.0, 8.0: 11.8,
             10.0: 15.8},
    "lead": {0.5: 1.20, 1.0: 1.38, 2.0: 1.68, 3.0: 1.95, 4.0: 2.19, 5.0: 2.43, 6.0: 2.66, 7.0: 2.89, 8.0: 3.10,
             10.0: 3.51}}
# Goldstein & Wilkins (1954) dose buildup, ANL-6000 Table 5.6, 1 MeV - the second published set (research 2b)
GW_B_1MEV = {"water": {1.0: 2.13, 2.0: 3.71, 4.0: 7.68, 7.0: 16.2, 10.0: 27.1},
             "iron": {1.0: 1.87, 2.0: 2.89, 4.0: 5.39, 7.0: 10.2, 10.0: 16.2},
             "lead": {1.0: 1.37, 2.0: 1.69, 4.0: 2.26, 7.0: 3.02, 10.0: 3.74}}
# NUREG/CR-5740 Table 1a mu/rho without coherent scattering at 1 MeV (cm2/g) - information beside the exact value
NUREG_MU_NC_1MEV = {"water": 7.062e-2, "iron": 5.957e-2, "lead": 6.844e-2}
# NIST mass energy-absorption coefficient of dry air (near sea level), mu_en/rho (cm2/g), 10 keV - 2 MeV
# (physics.nist.gov/PhysRefData/XrayMassCoef/ComTab/air.html): the exposure response is E x mu_en/rho
AIR_MU_EN = ((1.0e-2, 4.742), (1.5e-2, 1.334), (2.0e-2, 5.389e-1), (3.0e-2, 1.537e-1), (4.0e-2, 6.833e-2),
             (5.0e-2, 4.098e-2), (6.0e-2, 3.041e-2), (8.0e-2, 2.407e-2), (1.0e-1, 2.325e-2), (1.5e-1, 2.496e-2),
             (2.0e-1, 2.672e-2), (3.0e-1, 2.872e-2), (4.0e-1, 2.949e-2), (5.0e-1, 2.966e-2), (6.0e-1, 2.953e-2),
             (8.0e-1, 2.882e-2), (1.0, 2.789e-2), (1.25, 2.666e-2), (1.5, 2.547e-2), (2.0, 2.345e-2))
# JENDL-5 Sigma_t at 14 MeV (research 2a, my calc from the JAEA tables) - an independent evaluation, information only
JENDL5_SIGMA_T_14MEV = {"water": 0.09982, "polyethylene": 0.10705, "iron": 0.22134, "lead": 0.17472}
_XS_CACHE: dict = {}


def rad_kind(p):
    """'neutron' or 'photon' - the particle the study follows."""
    return "neutron" if p.get("ptype") == "neutron" else "photon"


def rad_is_point(p):
    return p.get("source") == "point"


def rad_histories(p):
    """Source particles (histories) the run follows: photons and neutrons have their own counts."""
    return int(p.get("n_particles", 50000)) if rad_kind(p) == "neutron" else int(p["particles"])


def rad_energy(p):
    """Source energy (MeV)."""
    if rad_is_point(p):
        return RAD_POINT_MEV
    return float(p.get("n_energy_MeV", 14.1)) if rad_kind(p) == "neutron" else float(p["energy_MeV"])


def rad_layers(p):
    """[(material, thickness cm)] of the slab, front (beam side) to back."""
    n = int(p.get("n_layers", 1) or 1)
    out = [(p["material"], float(p["thickness_cm"]))]
    for i in range(2, n + 1):
        out.append((p[f"material{i}"], float(p[f"thickness{i}_cm"])))
    return out


def rad_endf_native():
    """cross_sections.xml of the ENDF/B-VIII.0 data the Windows solver pack carries (radiation/endf_subset.py makes
    it from OpenMC's official HDF5 library), or None - then the WSL library is used."""
    try:
        from ..radiation import endf_data
        return endf_data.default_library()
    except Exception:  # noqa: BLE001
        return None


def _rad_script(name):
    return os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "radiation", name)


def rad_xs(particle, energy_mev, materials):
    """Total attenuation (1/cm) of each material at the energy from the data the codes load (cached):
    neutron {material: {"endf": Sigma_t of ENDF/B-VIII.0 (OpenMC's data), "g4ndl": Sigma_t of G4NDL (Geant4 HP)}},
    photon {material: {"endf": mu, "endf_nc": mu without coherent scattering}} (ENDF/B-VIII.0).
    Windows solver pack: photons read here (radiation/endf_data.py), neutrons by radiation/xs_native.py with the pack's
    Python (G4NDL through its Geant4); without the pack: radiation/xs_lib.py in WSL (OpenMC's Python API). Both read
    the same files and agree to the last digit (tests/bench_radiation_own_mc.py X1)."""
    mats = tuple(sorted(set(materials)))
    key = (particle, round(float(energy_mev), 9), mats)
    if key not in _XS_CACHE:
        job = {"particle": particle, "energy_mev": float(energy_mev), "cross_sections": ENDF,
               "materials": {m: {"elements": RAD_MATERIALS[m][0], "density": RAD_MATERIALS[m][1],
                                 "g4": RAD_MATERIALS[m][2]} for m in mats}}
        lib = rad_endf_native()
        from ...core import native
        if lib and particle == "photon":
            from ..radiation import endf_data
            L = endf_data.Library(lib)
            res = {}
            for m in mats:
                mu, mu_nc, parts, rows = L.photon_mu(RAD_MATERIALS[m][0], RAD_MATERIALS[m][1], float(energy_mev) * 1e6)
                res[m] = {"endf": mu, "endf_nc": mu_nc, "parts": parts, "elements": rows}
            _XS_CACHE[key] = res
        elif lib and native.has("geant4"):
            job["cross_sections"] = lib
            _XS_CACHE[key] = native.run_job(_rad_script("xs_native.py"), job, "xs", timeout=1800)["materials"]
        else:
            _XS_CACHE[key] = _wsl_job(RAD_PY, os.path.join("radiation", "xs_lib.py"), job, "xs",
                                      timeout=1800)["materials"]
    return _XS_CACHE[key]


def rad_xs_cached(particle, energy_mev, materials):
    """rad_xs only if it has been computed already (never starts WSL: for drawing and labels)."""
    return _XS_CACHE.get((particle, round(float(energy_mev), 9), tuple(sorted(set(materials)))))


def rad_library_shift(p):
    """Neutron beam: the uncollided transmission Geant4's library (G4NDL) gives over OpenMC's (ENDF/B-VIII.0),
    exp(-sum (Sigma_G4NDL - Sigma_ENDF) t) - None until the cross sections have been read."""
    if rad_is_point(p) or rad_kind(p) != "neutron":
        return None
    lay = rad_layers(p)
    xs = rad_xs_cached("neutron", rad_energy(p), [m for m, _ in lay])
    if not xs or any("g4ndl" not in xs[m] for m, _ in lay):
        return None
    return math.exp(-sum((xs[m]["g4ndl"] - xs[m]["endf"]) * t for m, t in lay))


def rad_mu_point(p):
    """Point source: mu without coherent scattering (1/cm) of the medium at 1 MeV, ENDF/B-VIII.0 (as OpenMC loads)."""
    m = p["material"]
    return rad_xs("photon", RAD_POINT_MEV, [m])[m]["endf_nc"]


def rad_air_response():
    return {"E_mev": [e for e, _ in AIR_MU_EN], "mu_en_rho": [v for _, v in AIR_MU_EN]}


def _rad_job(p):
    kind = rad_kind(p)
    layers = [{"material": m, "elements": RAD_MATERIALS[m][0], "density": RAD_MATERIALS[m][1], "thickness_cm": t,
               "g4_material": RAD_MATERIALS[m][2]} for m, t in rad_layers(p)]
    return {"particle": kind, "energy_mev": rad_energy(p), "layers": layers, "half_width_cm": 100.0,
            "particles": rad_histories(p), "cut_ev": RAD_N_CUT_EV if kind == "neutron" else RAD_G_CUT_EV,
            "seed": 1, "threads": 8, "cross_sections": ENDF,
            "workdir": "~/ss_runs/openmc_slab"}         # openmc_slab.py appends its process id: runs never share it


def _rad_point_job(p):
    """Shells 0.1 mean free path wide, centred on whole tenths (the first is 0 - 0.05), out to one mfp past the
    distance asked for (or to p['_profile_mfp'] if further); the medium reaches 5 mfp further (an infinite medium for
    these distances)."""
    m = p["material"]
    mu = rad_mu_point(p)
    r = float(p["r_mfp"])
    K = int(round(10 * max(r + 1.0, float(p.get("_profile_mfp", 0.0)))))
    k = np.arange(1, K + 1)
    edges = np.r_[0.0, (k - 0.5) * 0.1 / mu]
    el, rho, g4 = RAD_MATERIALS[m]
    return {"energy_mev": RAD_POINT_MEV, "material": m, "elements": el, "density": rho, "g4_material": g4,
            "r_edges_cm": edges.tolist(), "R_out_cm": float(edges[-1] + 5.0 / mu), "particles": int(p["particles"]),
            "cut_ev": RAD_G_CUT_EV, "seed": 1, "threads": 8, "cross_sections": ENDF,
            "workdir": "~/ss_runs/openmc_point", "response": rad_air_response(), "mu_nc": mu, "r_mfp": r}


def rad_point_exact_shells(edges, mu):
    """Exact uncollided flux averaged over each shell, per source particle (1/cm^2):
    (1/V) integral of exp(-mu r) / (4 pi r^2) dV = (exp(-mu r1) - exp(-mu r2)) / (mu V)."""
    e = np.asarray(edges, float)
    r1, r2 = e[:-1], e[1:]
    V = 4.0 / 3.0 * math.pi * (r2 ** 3 - r1 ** 3)
    return (np.exp(-mu * r1) - np.exp(-mu * r2)) / (mu * V)


def _rad_result(name, d, p=None):
    tot = d["uncollided"] + d["scattered"]
    out = {"name": name, "uncollided": d["uncollided"], "total": tot,
           "_sd": {"uncollided": d["uncollided_sd"], "total": math.hypot(d["uncollided_sd"], d["scattered_sd"])}}
    if "path_cm" in d:                         # computed by both codes (track-length estimates)
        out["path_cm"] = d["path_cm"]
        out["_sd"]["path_cm"] = d.get("path_cm_sd", 0.0)
    for k in ("map", "tracks", "tracks_n", "layers_x"):   # the actual view: computed fluence map and real histories
        if k in d:
            out["_" + k] = d[k]
    m = d.get("map")
    if m and p is not None:                    # the map's beam-axis cell just behind the slab, compared too
        x = np.asarray(m["x"], float)
        zc = len(m["mean"]) // 2               # odd row count: the beam runs through this row's middle
        T = sum(t for _m, t in rad_layers(p))
        i = int(np.searchsorted(x, T - 1e-9))
        if 0 <= i < len(x) - 1:
            out["behind"] = float(m["mean"][zc][i])
            out["_sd"]["behind"] = float(m["sd"][zc][i])
    return out


def _rad_point_result(name, d, job):
    """The flux at the distance asked for (the shell centred on it) and the radial profile."""
    mu = float(job["mu_nc"])
    edges = np.asarray(d["edges_cm"], float)
    ex = rad_point_exact_shells(edges, mu)
    j = int(round(10 * float(job["r_mfp"])))
    al, asd = np.asarray(d["all"], float), np.asarray(d["all_sd"], float)
    fu, fsd = np.asarray(d["full"], float), np.asarray(d["full_sd"], float)
    out = {"name": name, "phi_unc": float(fu[j]), "phi_tot": float(al[j]), "B_flux": float(al[j] / ex[j]),
           "_sd": {"phi_unc": float(fsd[j]), "phi_tot": float(asd[j]), "B_flux": float(asd[j] / ex[j])}}
    prof = {"edges_cm": edges.tolist(), "r_cm": (0.5 * (edges[:-1] + edges[1:])).tolist(), "mu_nc": mu,
            "all": al.tolist(), "all_sd": asd.tolist(), "full": fu.tolist(), "full_sd": fsd.tolist(),
            "exact_unc": ex.tolist(), "j": j, "particles": d.get("particles")}
    if "expo" in d:
        R0 = float(d["R_E0"])
        xp, xsd = np.asarray(d["expo"], float), np.asarray(d["expo_sd"], float)
        out["B_exp"] = float(xp[j] / (ex[j] * R0))
        out["_sd"]["B_exp"] = float(xsd[j] / (ex[j] * R0))
        prof.update({"B_exp": (xp / (ex * R0)).tolist(), "B_exp_sd": (xsd / (ex * R0)).tolist()})
    out["_profile"] = prof
    return out


OWN_MC_NAME = "SolverStudio MC (own photon Monte Carlo, ENDF/B-VIII.0)"


def rad_own_available():
    """The own photon Monte Carlo can run: its data (the Windows solver pack's ENDF/B-VIII.0 photon files) is there."""
    return rad_endf_native() is not None


def rad_openmc_available():
    """OpenMC exists for Linux only: it runs when the WSL solver distro is there (not with SOLVERSTUDIO_NO_WSL=1)."""
    return wsl_solvers()


def rad_openmc(p):
    """OpenMC (WSL). With the Windows solver pack the photon studies are run by the own Monte Carlo (rad_own) instead
    - the Windows-native code is used whenever it is installed - so OpenMC then runs the neutron studies only; it is
    left out (None) where it cannot run."""
    if rad_kind(p) == "photon" and rad_own_available():
        return None
    if not rad_openmc_available():
        return None
    if rad_is_point(p):
        job = _rad_point_job(p)
        return _rad_point_result("OpenMC 0.15 (ENDF/B-VIII.0)",
                                 _wsl_job(RAD_PY, os.path.join("radiation", "openmc_point.py"), job, "openmc"), job)
    return _rad_result("OpenMC 0.15 (ENDF/B-VIII.0)",
                       _wsl_job(RAD_PY, os.path.join("radiation", "openmc_slab.py"), _rad_job(p), "openmc"), p)


def _own_job(job, tag="own_mc", timeout=6 * 3600):
    """Run radiation/own_mc.py in a child process of this program's Python (numba holds the interpreter while it
    runs): job.json -> out.json in a fresh folder under ~/.solverstudio_runs."""
    import json
    import subprocess
    import sys
    import uuid
    wd = os.path.join(os.path.expanduser("~"), ".solverstudio_runs", f"{tag}_{uuid.uuid4().hex[:8]}")
    os.makedirs(wd, exist_ok=True)
    jp, op = os.path.join(wd, "job.json"), os.path.join(wd, "out.json")
    with open(jp, "w", encoding="utf-8") as fh:
        json.dump(job, fh)
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
    flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
    from ...core import runctl                 # Stop ends it; its output is a sign of life (2026-12-13)
    r = runctl.run([sys.executable, "-m", "solverstudio.modules.radiation.own_mc", jp, op], cwd=root,
                       capture_output=True, text=True, errors="replace", timeout=timeout, creationflags=flags,
                       stdin=subprocess.DEVNULL)
    with open(os.path.join(wd, "run.log"), "w", encoding="utf-8", errors="replace") as fh:
        fh.write((r.stdout or "") + (r.stderr or ""))
    if r.returncode != 0 or not os.path.exists(op):
        tail = "".join(((r.stdout or "") + (r.stderr or "")).splitlines(True)[-12:])
        raise RuntimeError(f"own_mc.py failed (rc {r.returncode}): {tail[-900:]}")
    with open(op, encoding="utf-8") as fh:
        return json.load(fh)


def rad_own(p):
    """SolverStudio's own photon Monte Carlo (radiation/own_mc.py, ENDF/B-VIII.0 photon data of the Windows solver
    pack): the second code next to Geant4 for gamma rays on a PC without WSL. Photons only (None for neutrons)."""
    if rad_kind(p) != "photon" or not rad_own_available():
        return None
    lib = rad_endf_native()
    if rad_is_point(p):
        job = dict(_rad_point_job(p), cross_sections_native=lib)
        return _rad_point_result(OWN_MC_NAME, _own_job(job), job)
    return _rad_result(OWN_MC_NAME, _own_job(dict(_rad_job(p), cross_sections_native=lib)), p)


def rad_geant4(p):
    """Geant4 (geant4_pybind): the Windows solver pack's when it has it, else the 'rad' environment in WSL."""
    if rad_is_point(p):
        job = _rad_point_job(p)
        return _rad_point_result("Geant4 (Livermore EM)",
                                 _solver_job("geant4", RAD_PY, os.path.join("radiation", "geant4_point.py"), job,
                                             "geant4"), job)
    name = "Geant4 (HP neutrons, G4NDL 4.7.1)" if rad_kind(p) == "neutron" else "Geant4 (Livermore EM)"
    return _rad_result(name, _solver_job("geant4", RAD_PY, os.path.join("radiation", "geant4_slab.py"), _rad_job(p),
                                         "geant4"), p)


def rad_without_wsl_note(p):
    """What the study cannot cross-check on this PC, in plain words ('' when nothing is missing): neutrons need OpenMC,
    which exists for Linux only (WSL)."""
    if rad_kind(p) == "neutron" and not rad_openmc_available():
        return ("Neutrons: OpenMC, the second neutron code, runs only under WSL (it exists for Linux only) and WSL is "
                "not available here - Geant4 runs alone. Its uncollided transmission is checked against the exact "
                "answer; the neutrons leaving the slab, their path and the fluence behind it are not cross-checked.")
    return ""


def rad_exact(p):
    """Beam: uncollided transmission exp(-sum mu_i t_i) - photons with NIST mu (with coherent scattering: the
    tally's 'uncollided' photon has not even been turned), neutrons with Sigma_t of the ENDF/B-VIII.0 data OpenMC loads
    (the exact answer for that data set). Point source: the uncollided flux averaged over the shell at the distance,
    mu without coherent scattering of the ENDF/B-VIII.0 photo-atomic data; and the published NUREG/CR-5740 exposure
    buildup factor when the distance is one it tabulates."""
    try:
        if rad_is_point(p):
            m = p["material"]
            if m not in RAD_POINT_MATERIALS or rad_kind(p) != "photon":
                return None
            mu = rad_mu_point(p)
            r = float(p["r_mfp"])
            j = int(round(10 * r))
            edges = [max((j - 0.5) * 0.1 / mu, 0.0), (j + 0.5) * 0.1 / mu]
            out = {"phi_unc": float(rad_point_exact_shells(edges, mu)[0])}
            b = NUREG_B_1MEV.get(m, {}).get(round(r, 6))
            if b is not None:
                out["B_exp"] = b
            return out
        lay = rad_layers(p)
        if rad_kind(p) == "neutron":
            xs = rad_xs("neutron", rad_energy(p), [m for m, _ in lay])
            return {"uncollided": math.exp(-sum(xs[m]["endf"] * t for m, t in lay))}
        E = round(rad_energy(p), 6)
        mus = [NIST_MU.get(m, {}).get(E) for m, _ in lay]
        if any(mu is None for mu in mus):
            return None
        return {"uncollided": math.exp(-sum(mu * RAD_MATERIALS[m][1] * t for mu, (m, t) in zip(mus, lay)))}
    except Exception:  # noqa: BLE001 - no reference value (the cross sections could not be read); the solvers still run
        return None


RAD_N_TOTAL_TOL = 0.03      # neutron beam: the codes' totals (all neutrons > 1 eV) - see tests/bench_radiation_b9.py


def rad_outputs(p):
    """The study's outputs for its source and particle: {key: (label, unit, tolerance)} (D.run uses these)."""
    if rad_is_point(p):
        return {"phi_unc": ("Uncollided flux at the distance (photons still at 1 MeV, per source photon)", "1/cm²",
                            0.02),
                "phi_tot": ("Flux of all photons > 10 keV at the distance (per source photon)", "1/cm²", 0.03),
                "B_exp": ("Exposure buildup factor at the distance", "", 0.03),
                "B_flux": ("Flux buildup factor (all photons / uncollided)", "", None)}
    if rad_kind(p) == "neutron":
        tol_unc = 0.02
        shift = rad_library_shift(p)
        if shift is not None:     # the two libraries' Sigma_t differ: their measured effect is allowed on top
            tol_unc += abs(shift - 1.0)
        return {"uncollided": ("Uncollided transmission (per source neutron)", "", tol_unc),
                "total": ("Neutrons leaving the back face > 1 eV (per source neutron)", "", RAD_N_TOTAL_TOL),
                "path_cm": ("Mean neutron path inside the slab (per source neutron)", "cm", 0.03),
                "behind": ("Neutron fluence on the beam axis just behind the slab (per source neutron)", "1/cm²",
                           0.03)}
    return DOMAINS["radiation"]["outputs"]


# ======================================================================= radio through a wall (plane wave, normal incidence)
EPS0 = 8.8541878128e-12
# ITU-R P.2040 building materials: relative permittivity a f^b and conductivity c f^d (S/m), f in GHz, with the
# frequency range each fit holds for - filled from docs/research_rf_brittle.md (each row quoted there)
_P2040 = "ITU-R P.2040-4 (09/2025) Table 3"
RF_MATERIALS: dict = {               # a, b, c, d, valid from, to (GHz), source; metal and ground rows left out
    "Concrete": (5.24, 0.0, 0.0462, 0.7822, 1.0, 100.0, _P2040),
    "Brick": (3.91, 0.0, 0.0238, 0.16, 1.0, 40.0, _P2040),
    "Plasterboard": (2.73, 0.0, 0.0085, 0.9395, 1.0, 100.0, _P2040),
    "Wood": (1.99, 0.0, 0.0047, 1.0718, 0.001, 100.0, _P2040),
    "Glass": (6.31, 0.0, 0.0036, 1.3394, 0.1, 100.0, _P2040),
    "Ceiling board": (1.48, 0.0, 0.0011, 1.0750, 1.0, 100.0, _P2040),
    "Chipboard": (2.58, 0.0, 0.0217, 0.7800, 1.0, 100.0, _P2040),
    "Plywood": (2.71, 0.0, 0.33, 0.0, 1.0, 40.0, _P2040),
    "Marble": (7.074, 0.0, 0.0055, 0.9262, 1.0, 60.0, _P2040),
    "Floorboard": (3.66, 0.0, 0.0044, 1.3515, 50.0, 100.0, _P2040),
}


def rf_props(material, f_hz):
    """(relative permittivity, conductivity S/m) of a wall material at f (ITU-R P.2040 fits)."""
    a, b, c, d = RF_MATERIALS[material][:4]
    fg = f_hz / 1e9
    return a * fg ** b, c * fg ** d


def rf_slab(f_hz, eps_r, sigma, d_m):
    """Exact transmitted and reflected power fractions of a uniform wall (eps_r, sigma, thickness d) in air at
    normal incidence: the wall's characteristic (transfer) matrix, n = sqrt(eps_r - j sigma / (w eps0))."""
    w = 2 * math.pi * np.asarray(f_hz, float)
    n = np.sqrt(eps_r - 1j * sigma / (w * EPS0))
    dl = w / 299792458.0 * n * d_m
    m11, m12, m21, m22 = np.cos(dl), 1j * np.sin(dl) / n, 1j * n * np.sin(dl), np.cos(dl)
    den = m11 + m12 + m21 + m22
    return np.abs(2 / den) ** 2, np.abs((m11 + m12 - m21 - m22) / den) ** 2


RF_BAND = 0.15               # the solvers run f +- 15 % with the properties held at f (both FDTD codes and the exact)


def _rf_job(p):
    f = float(p["freq_GHz"]) * 1e9
    eps_r, sig = rf_props(p["material"], f)
    return {"f_start": f * (1 - RF_BAND), "f_end": f * (1 + RF_BAND), "thickness": p["thickness_cm"] / 100.0,
            "eps_r": eps_r, "sigma": sig, "n_freq": 61, "f0": f}


def _rf_result(name, d, p):
    f = float(p["freq_GHz"]) * 1e9
    fr, T, R = (np.asarray(d[k], float) for k in ("freq", "T", "R"))
    t, r = float(np.interp(f, fr, T)), float(np.interp(f, fr, R))
    out = {"name": name, "T": 100.0 * t, "R": 100.0 * r, "loss": -10.0 * math.log10(max(t, 1e-30)),
           "_band": {"freq": fr.tolist(), "T": T.tolist(), "R": R.tolist()}}
    if "Ex" in d:                                  # the actual view: the solver's own field along the wave's path
        out["_field"] = {"z": d["z"], "phase_deg": d["phase_deg"], "Ex": d["Ex"]}
    return out


def rf_meep(p):
    if not wsl_solvers():
        return None             # Meep has no Windows build: without WSL openEMS and the own 1-D FDTD (rf_fdtd) run
    return _rf_result("Meep (FDTD, 1-D)", _wsl_job("python3", os.path.join("antenna", "meep_wall.py"), _rf_job(p),
                                                   "meep_wall"), p)


def rf_openems(p):
    return _rf_result("openEMS (FDTD, TEM cell)", _solver_job("openems", OEMS_WSL_PY,
                                                              os.path.join("antenna", "openems_wall.py"), _rf_job(p),
                                                              "oems_wall"), p)


def rf_fdtd(p):
    """The app's own 1-D FDTD (modules/antenna/fdtd1d.py, Yee scheme with the conductivity averaged in time): runs in
    this process on any PC - with openEMS the Windows-native pair; Meep joins when WSL has it."""
    j = _rf_job(p)
    d = _child_json("solverstudio.modules.antenna.fdtd1d",
                    {"f_start": j["f_start"], "f_end": j["f_end"], "thickness": j["thickness"], "eps_r": j["eps_r"],
                     "sigma": j["sigma"], "n_freq": j["n_freq"], "f0": j["f0"]}, "the own 1-D FDTD")
    return _rf_result("Own FDTD (1-D, Yee)", d, p)


def rf_exact(p):
    f = float(p["freq_GHz"]) * 1e9
    eps_r, sig = rf_props(p["material"], f)
    t, r = rf_slab(f, eps_r, sig, p["thickness_cm"] / 100.0)
    return {"T": 100.0 * float(t), "R": 100.0 * float(r), "loss": -10.0 * math.log10(max(float(t), 1e-30))}


# ======================================================================= magnetics (axisymmetric coil + core in air)
def _mag_job(p):
    return {"r1": p["r1_mm"] / 1000, "r2": p["r2_mm"] / 1000, "h": p["h_mm"] / 1000, "NI": p["NI"],
            "core_r": p["core_r_mm"] / 1000, "core_h": p["core_h_mm"] / 1000, "mu_r": p["mu_r"],
            "z_probe": p["z_probe_mm"] / 1000}


def _mag_dir(p):
    """Mesh the coil once per parameter set (Gmsh, on Windows); both solvers read that same mesh."""
    import hashlib
    import json
    import subprocess
    import sys
    job = _mag_job(p)
    if not (0 < job["r1"] < job["r2"]) or job["h"] <= 0:
        raise ValueError("The coil needs 0 < inner radius < outer radius and a positive height")
    if job["core_r"] > 0 and job["core_h"] > 0 and job["core_r"] >= job["r1"]:
        raise ValueError("The core radius must be smaller than the coil's inner radius")
    # the probe must lie in the meshed air (mesh.py: radius 12 x the coil's size) - outside it a solver read 0 or
    # failed (found 2026-12-13)
    rout = 12.0 * max(job["r2"], job["h"] / 2, job["core_h"] / 2)
    if abs(job["z_probe"]) >= 0.9 * rout:
        raise ValueError(f"The probe point must be within {0.9 * rout * 1000:.4g} mm of the coil centre (the "
                         "computed air region)")
    # the mesher's own code is part of the key: a changed mesher must not reuse an old mesh (2026-12-13)
    here_mesh = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "magnetics", "mesh.py")
    code = hashlib.sha1(open(here_mesh, "rb").read()).hexdigest()[:8]
    key = hashlib.sha1((json.dumps(job, sort_keys=True) + code).encode()).hexdigest()[:12]
    wd = os.path.join(os.path.expanduser("~"), ".solverstudio_runs", f"mag_{key}")
    if not (os.path.exists(os.path.join(wd, "mesh.npz")) and os.path.exists(os.path.join(wd, "mesh.msh"))):
        os.makedirs(wd, exist_ok=True)
        json.dump(job, open(os.path.join(wd, "job.json"), "w"))
        root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
        flags = subprocess.CREATE_NO_WINDOW if sys.platform == "win32" else 0
        from ...core import runctl          # inside a run: Stop ends the mesher too
        r = runctl.run([sys.executable, "-m", "solverstudio.modules.magnetics.mesh",
                        os.path.join(wd, "job.json"), wd], capture_output=True, text=True, cwd=root,
                       creationflags=flags)
        if r.returncode != 0:
            raise RuntimeError("magnetics mesh failed: " + (r.stderr or r.stdout)[-600:])
    return wd


_MAG_LOCK = __import__("threading").RLock()


def _mag_run(p, script, out_name, component=None):
    """Run a magnetics script in the mesh folder: with the Windows solver pack's Python when the pack has
    `component`, else with python3 in WSL. One at a time: two studies with the same values share the folder (Run
    All runs studies side by side; found 2026-12-13 they rewrote each other's files)."""
    with _MAG_LOCK:
        return _mag_run_locked(p, script, out_name, component)


def _mag_run_locked(p, script, out_name, component=None):
    import json
    from ...core import native, wsl
    wd = _mag_dir(p)
    here = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    op = os.path.join(wd, out_name)
    if os.path.exists(op):
        os.remove(op)
    if component and native.has(component):
        r = native.run_python(os.path.join(here, "magnetics", script), ["job.json", out_name], cwd=wd, timeout=3600)
        with open(op + ".log", "w", encoding="utf-8", errors="replace") as fh:
            fh.write((r.stdout or "") + (r.stderr or ""))
    else:
        distro = wsl.distro_for("ccx") or "Ubuntu"
        r = wsl.run(distro, f"{wsl.fenicsx_ready(wd)}cd {wsl.q(wd)} && python3 "
                            f"{wsl.q(os.path.join(here, 'magnetics', script))} job.json {out_name} > {out_name}.log 2>&1",
                    timeout=3600)
    if r.returncode != 0 or not os.path.exists(op):
        lp = op + ".log"
        tail = "".join(open(lp, errors="replace").readlines()[-10:]) if os.path.exists(lp) else ""
        raise RuntimeError(f"{script} failed: {tail[-800:]}")
    return json.load(open(op))


def mag_getdp(p):
    if not wsl_solvers():
        # GetDP's Windows binaries are published only on getdp.info, which refused connections when the Windows solver
        # pack was built (2026-12-11) - without WSL the coil is solved by FEniCSx and scikit-fem (mag_skfem)
        return None
    d = _mag_run(p, "getdp_axi.py", "getdp.json")
    return {"name": "GetDP 3.5 (1-form, 1st order)", "B0": d["B0"] * 1000, "Bz": d["Bz"] * 1000, "W": d["W"]}


def mag_fenicsx(p):
    d = _mag_run(p, "fenicsx_axi.py", "fenicsx.json", component="fenicsx")
    return {"name": "FEniCSx (A_phi, P2)", "B0": d["B0"] * 1000, "Bz": d["Bz"] * 1000, "W": d["W"]}


def mag_skfem(p):
    """scikit-fem in this process (modules/magnetics/skfem_axi.py): the same axisymmetric A_phi problem on the same
    mesh, written for scikit-fem on its own - with FEniCSx the Windows-native pair; GetDP joins when WSL has it."""
    wd = _mag_dir(p)
    d = _child_json("solverstudio.modules.magnetics.skfem_axi", {"job": _mag_job(p),
                                                                 "mesh_path": os.path.join(wd, "mesh.npz")},
                    "scikit-fem (magnetics)")
    return {"name": "scikit-fem (A_phi, P2)", "B0": d["B0"] * 1000, "Bz": d["Bz"] * 1000, "W": d["W"]}


def mag_exact(p):
    """On-axis field of a thick air-core solenoid (uniform current density), exact."""
    j = _mag_job(p)
    if j["core_r"] > 0 and j["core_h"] > 0 and j["mu_r"] != 1.0:
        return None
    mu0 = 4e-7 * math.pi
    r1, r2, h = j["r1"], j["r2"], j["h"]
    J = abs(j["NI"]) / ((r2 - r1) * h)      # the solvers report the field of |NI| (found 2026-12-13: sign mismatch)

    def B(z):
        t = 0.0
        for a in (h / 2 - z, h / 2 + z):
            t += a * math.log((r2 + math.hypot(r2, a)) / (r1 + math.hypot(r1, a)))
        return mu0 * J / 2 * t
    return {"B0": B(0.0) * 1000, "Bz": B(j["z_probe"]) * 1000}


DOMAINS = {
    "rotor": {
        "title": "Rotor dynamics (bearings, speed: Campbell diagram and critical speeds)",
        "params": [("L_m", "Shaft length", 1.0, "m"), ("d_mm", "Shaft diameter", 20.0, "mm"),
                   ("E_GPa", "Young's modulus", 200.0, "GPa"), ("nu", "Poisson's ratio", 0.3, ""),
                   ("rho", "Density", 7850.0, "kg/m³"),
                   ("disk_kg", "Disk mass (0 = none)", 0.0, "kg"),
                   ("disk_d_mm", "Disk diameter", 100.0, "mm"),
                   ("disk_w_mm", "Disk thickness (0 = from its mass)", 0.0, "mm"),
                   ("overhang_mm", "Disk overhang beyond the second bearing (0 = disk at mid-span)", 0.0, "mm"),
                   ("bearing_kN_mm", "Bearing stiffness (0 = rigid)", 0.0, "kN/mm"),
                   ("speed_max_rpm", "Highest speed of the sweep", 20000.0, "rpm"),
                   ("elements", "Shaft elements", 20, "")],
        "solvers": [rotor_ross, rotor_beam], "exact": rotor_exact,
        "outputs": {"f1": ("First bending frequency at rest", "Hz", 0.005),
                    "f2": ("Second bending frequency at rest", "Hz", 0.005),
                    "Nc1": ("First critical speed (forward whirl)", "rpm", 0.01),
                    "Nc2": ("Second critical speed (forward whirl)", "rpm", 0.01),
                    "Nb1": ("First critical speed of backward whirl", "rpm", 0.01)},
        "compare": rotor_compare,
    },
    "combustion": {
        "title": "Combustion (premixed fuel/air: Cantera GRI-Mech 3.0 + NASA CEA)",
        "params": [("phi", "Equivalence ratio", 1.0, ""), ("T0_K", "Initial temperature", 300.0, "K"),
                   ("P_atm", "Pressure", 1.0, "atm"), ("flame_speed", "Also compute the laminar flame speed (1/0)", 1, "")],
        "choices": {"fuel": ["CH4", "H2", "C3H8", "C2H6"]},
        # the flame temperature is checked by two independent codes (Cantera and NASA CEA); the flame speed is
        # Cantera's alone (CEA has no flame model) and is shown as information, never as verified
        "solvers": [comb_gibbs, comb_vcs, comb_cea], "exact": comb_exact,
        # which package each solver is: two Cantera solvers alone are one package (found 2026-12-13: with CEA off
        # or failed they were called "verified")
        "package": {"comb_gibbs": "Cantera", "comb_vcs": "Cantera", "comb_cea": "NASA CEA"},
        "outputs": {"Tad": ("Adiabatic flame temperature", "K", 0.001),
                    "SL": ("Laminar flame speed (Cantera only - not cross-checked)", "m/s", None)},
    },
    "battery": {
        "title": "Battery discharge (PyBaMM + BattMo, LG M50 / Chen 2020 parameters)",
        "params": [("SOC0", "Initial state of charge", 100.0, "%"), ("C_rate", "Discharge rate", 1.0, "C"),
                   ("V_cut", "Cut-off voltage", 2.5, "V")],
        # PyBaMM's DFN and BattMo.jl's P2D (the same Doyle-Fuller-Newman model, two independent codes, the same cell);
        # SPMe is shown for reference (batt_spme.advisory). Tolerances: docs/research_battmo_b7.md ("Tolerances")
        "solvers": [batt_dfn, batt_battmo, batt_spme], "exact": batt_exact,
        "package": {"batt_dfn": "PyBaMM", "batt_spme": "PyBaMM", "batt_battmo": "BattMo"},
        "outputs": {"capacity_Ah": ("Delivered capacity", "Ah", 0.01), "time_h": ("Discharge time", "h", 0.01),
                    "energy_Wh": ("Delivered energy", "Wh", 0.01),
                    "V_avg": ("Average voltage (energy / capacity)", "V", 0.003)},
        # the whole voltage curve too: largest difference in mV against a 10 mV tolerance (an absolute row)
        "compare": batt_compare,
    },
    "multibody": {
        "title": "Mechanism (pendulum, large amplitude)",
        "params": [("L_m", "Length", 1.0, "m"), ("theta0_deg", "Release angle", 60.0, "°")],
        "solvers": [mb_exudyn, mb_scipy], "exact": mb_exact,
        "outputs": {"period": ("Period", "s", 0.001)},
    },
    "optimise": {
        "title": "Design optimisation (minimum-mass rectangular cantilever)",
        "params": [("F_N", "Tip load", 1000.0, "N"), ("L_mm", "Length", 500.0, "mm"), ("E_GPa", "Young's modulus", 70.0, "GPa"),
                   ("nu", "Poisson's ratio", 0.33, ""),
                   ("S_MPa", "Allowable stress", 150.0, "MPa"), ("dmax_mm", "Allowable tip deflection", 10.0, "mm"),
                   ("SF_side", "Safety against sideways buckling", 2.0, ""),
                   ("bmin", "Width min", 10.0, "mm"), ("bmax", "Width max", 60.0, "mm"),
                   ("hmin", "Height min", 10.0, "mm"), ("hmax", "Height max", 120.0, "mm")],
        "solvers": [opt_scipy, opt_pymoo], "exact": opt_exact,
        # width and height are scored too (2026-12-25): the best section is a sharp corner of the design space
        # (opt_exact), so two optimisers with the same area and other widths are not both right
        "outputs": {"area": ("Minimum section area (mass per length)", "mm²", 0.002), "b": ("Width", "mm", 0.01),
                    "h": ("Height", "mm", 0.01), "stress": ("Bending stress at the wall", "MPa", None),
                    "defl": ("Tip deflection", "mm", None),
                    "side": ("Sideways buckling load / tip load", "", None)},
    },
    "antenna": {
        "title": "Antenna: dipole, monopole on a ground plane, small loop, Yagi-Uda (impedance, resonance, gain)",
        "params": [("L_m", "Dipole length (tip to tip)", 0.5, "m"),
                   ("h_m", "Monopole height above the ground plane", 0.25, "m"),
                   ("radius_mm", "Wire radius", 10.0, "mm"),
                   ("loop_d_mm", "Loop diameter", 30.0, "mm"), ("loop_wire_mm", "Loop wire radius", 0.5, "mm"),
                   ("f0_MHz", "Design frequency", 300.0, "MHz"),
                   ("f_start_MHz", "Sweep start", 200.0, "MHz"), ("f_end_MHz", "Sweep end", 400.0, "MHz")],
        "choices": {"kind": ANT_KINDS, "design": list(YAGI_DESIGNS)},
        "solvers": [ant_nec, ant_meep, ant_openems, ant_mom, ant_nec_gap], "exact": ant_exact,
        "outputs": {"f_res": ("First resonance (X = 0)", "MHz", 0.03), "R_res": ("Resistance at resonance", "ohm", 0.10),
                    "R_mid": ("Resistance at mid-sweep", "ohm", 0.10),
                    "Rrad_mid": ("Radiation resistance at mid-sweep (same current all round)", "ohm", 0.01),
                    "G_fwd": ("Forward gain (directivity)", "dBi", 0.04),
                    "FB": ("Front-to-back ratio", "dB", None),
                    "R_f0": ("Input resistance at the design frequency", "ohm", None),
                    "X_f0": ("Input reactance at the design frequency", "ohm", None)},
    },
    "rf_wall": {
        "title": "Radio through a wall: a plane wave straight onto a uniform wall",
        "params": [("freq_GHz", "Frequency", 2.4, "GHz"), ("thickness_cm", "Wall thickness", 20.0, "cm")],
        "choices": {"material": list(RF_MATERIALS)},
        "solvers": [rf_meep, rf_openems, rf_fdtd], "exact": rf_exact,
        # compared: the power fractions (linear); the loss in dB is shown, not scored (its relative difference
        # blows up as a thin wall's loss goes to 0 dB)
        "outputs": {"T": ("Power that gets through", "%", 0.02),
                    "R": ("Power reflected", "%", 0.03),
                    "loss": ("Loss through the wall", "dB", 0)},
    },
    "radiation": {
        "title": "Radiation shielding: a gamma-ray or neutron beam through a slab of up to three layers, or a gamma "
                 "point source in a medium",
        "params": [("energy_MeV", "Photon energy", 1.0, "MeV"), ("thickness_cm", "Slab thickness", 5.0, "cm"),
                   ("particles", "Source photons (histories)", 400000, ""),
                   ("n_energy_MeV", "Neutron energy", 14.1, "MeV"),
                   # Geant4's HP neutron models take ~3 ms a history (10 cm iron): fewer histories by default
                   ("n_particles", "Source neutrons (histories)", 50000, ""),
                   ("thickness2_cm", "Layer 2 thickness", 2.0, "cm"), ("thickness3_cm", "Layer 3 thickness", 10.0, "cm"),
                   ("r_mfp", "Distance from the source", 4.0, "mean free paths")],
        "choices": {"material": list(RAD_MATERIALS), "ptype": ["gamma", "neutron"], "source": ["beam", "point"],
                    "n_layers": [1, 2, 3], "material2": list(RAD_MATERIALS), "material3": list(RAD_MATERIALS)},
        "choice_defaults": {"material2": "lead", "material3": "water"},
        # OpenMC (WSL) or, with the Windows solver pack, the own photon Monte Carlo for gamma rays; Geant4 always
        "solvers": [rad_openmc, rad_own, rad_geant4], "exact": rad_exact, "outputs_for": rad_outputs,
        # the gamma beam's outputs (rad_outputs gives the neutron beam's and the point source's)
        "outputs": {"uncollided": ("Uncollided transmission (per source photon)", "", 0.02),
                    "total": ("Photons leaving the back face > 10 keV (per source photon)", "", 0.03),
                    "path_cm": ("Mean photon path inside the slab (per source photon)", "cm", 0.03),
                    "behind": ("Photon fluence on the beam axis just behind the slab (per source photon)", "1/cm²",
                               0.03)},
    },
    "magnetics": {
        "title": "Magnetics: coil / solenoid with optional iron core, in air (axisymmetric)",
        "params": [("r1_mm", "Coil inner radius", 20.0, "mm"), ("r2_mm", "Coil outer radius", 30.0, "mm"),
                   ("h_mm", "Coil height", 40.0, "mm"), ("NI", "Ampere-turns", 1000.0, "A"),
                   ("core_r_mm", "Core radius (0 = air core)", 0.0, "mm"), ("core_h_mm", "Core length", 0.0, "mm"),
                   ("mu_r", "Core relative permeability (linear)", 1000.0, ""),
                   ("z_probe_mm", "Second probe: distance along the axis", 30.0, "mm")],
        "solvers": [mag_getdp, mag_fenicsx, mag_skfem], "exact": mag_exact,
        "outputs": {"B0": ("Flux density at the centre", "mT", 0.01),
                    "Bz": ("Flux density on the axis at the probe", "mT", 0.02),
                    "W": ("Stored magnetic energy", "J", 0.02)},
    },
}


def defaults(key):
    d = {k: v for k, _, v, _ in DOMAINS[key]["params"]}
    for k, opts in DOMAINS[key].get("choices", {}).items():
        d[k] = DOMAINS[key].get("choice_defaults", {}).get(k, opts[0])
    return d


def outputs(key, p):
    """The outputs of a domain for these values: {key: (label, unit, tolerance)} - most domains have one fixed set,
    a domain with 'outputs_for' gives the set that fits the values (radiation: beam or point source, photon or
    neutron)."""
    dom = DOMAINS[key]
    return dom["outputs_for"](p) if "outputs_for" in dom else dom["outputs"]


# domains whose reference holds only in a limit (a small loop's uniform current, fitted buildup tables, a literature
# flame temperature): two solvers that agree are not failed against it - it still scores a lone solver (2026-12-13)
_LIMIT_REFERENCE = {"antenna", "radiation", "combustion"}


from ...core.agree import clean, spread as _spread  # noqa: E402


def run(key, p, skip=()):
    """Run the domain's solvers (all but those named in skip: function names) and compare them."""
    dom = DOMAINS[key]
    res = []
    for f in dom["solvers"]:
        if f.__name__ in skip:
            continue
        try:
            r = f(p)
        except Exception as e:  # noqa: BLE001
            # (a solver may carry a display label: the banner then reads "BattMo: ..." instead of the function name;
            # an exception marked plain - e.g. "not installed" - is shown as its message alone)
            msg = str(e) if getattr(e, "plain", False) else f"{type(e).__name__}: {e}"
            r = {"name": getattr(f, "label", f.__name__), "error": msg}
        if r is None:                       # this solver does not model this case (e.g. a Yagi in Meep's r-z plane)
            continue
        adv = getattr(f, "advisory", None)
        if callable(adv):
            adv = adv(p)
        if adv:                             # shown, but never counted in the verdict
            r["_advisory"] = adv
            r["name"] = r["name"] + " [reference only]"
        r["_fn"] = f.__name__
        res.append(r)
    exact = dom["exact"](p)
    rows, worst = [], 0.0
    ok = [r for r in res if "error" not in r and "_advisory" not in r]
    vs_exact = []                           # one solver + an exact answer: how far it is from it (/ tolerance)
    unchecked = 0                           # scored outputs of a lone solver that have no exact answer
    for k, (lab, unit, tol) in outputs(key, p).items():
        vals = clean([r.get(k) for r in res])
        ex = exact.get(k) if exact else None
        if all(x is None for x in vals) and ex is None:
            continue                        # an output of another case of this domain (e.g. a Yagi's gain)
        v = [x for r, x in zip(res, vals) if "_advisory" not in r and x is not None]
        # a temperature in degC is judged on its rise over the surroundings, not on the Celsius number (2026-12-21: 3 %
        # of 105 degC in air of 85 degC allowed 16 % of the rise)
        off = float(dom["zero_of"](p, unit)) if "zero_of" in dom else 0.0
        sp = _spread(v, max(abs(x - off) for x in v) or 1) if len(v) >= 2 else None
        sds = [r["_sd"][k] for r in res if "_sd" in r and k in r["_sd"]]
        if tol and len(sds) >= 2 and v:      # Monte Carlo: never tighter than 3 combined standard deviations
            tol = max(tol, 3.0 * math.sqrt(sum(x * x for x in sds)) / (max(abs(x) for x in v) or 1))
        if sp is not None and tol:
            worst = max(worst, sp / tol)
        if len(v) == 1 and tol:
            if ex is not None:
                vs_exact.append(_spread([v[0], ex], max(abs(v[0] - off), abs(ex - off)) or 1) / tol)
            else:
                unchecked += 1
        elif len(v) >= 2 and tol and ex is not None and key not in _LIMIT_REFERENCE:
            # with an exact answer every solver is held to it too: two solvers that share a weak form can agree
            # with each other and both be wrong (found 2026-12-13: that was only looked at with one solver)
            vs_exact.append(max(_spread([x, ex], max(abs(x - off), abs(ex - off)) or 1) for x in v) / tol)
        rows.append((f"{lab} [{unit}]" if unit else lab, vals, sp, tol, ex))
    if dom.get("compare") is not None:
        # a domain's own comparison of whole curves (battery: the voltage curves), as rows with an absolute
        # difference and tolerance, one value per result; counted in the verdict like the outputs
        for lab, vals, sp, tol in dom["compare"](p, res):
            if sp is not None and tol:
                worst = max(worst, sp / tol)
            rows.append((lab, vals, sp, tol, None))
    if not ok:
        # no solver gave a result (all failed, or none models this case): a failed run, not "one solver"
        # (found 2026-12-13: the banner said "only one solver gave a result")
        status = "error"
    elif len(ok) < 2:
        # the project's rule: two independent solvers, or one solver and an exact answer for EVERY scored output
        if len(ok) == 1 and vs_exact and not unchecked:
            status = "verified" if max(vs_exact) <= 1 else "disagree"
        else:
            status = "single"
    elif worst > 1 or (vs_exact and max(vs_exact) > 1):
        status = "disagree"
    elif dom.get("same_package") or len({dom.get("package", {}).get(r.get("_fn"), r.get("_fn")) for r in ok}) < 2:
        status = "same_package"
    elif unchecked:
        # a scored output that only one solver gave (and no exact answer) is not cross-checked: never "verified"
        # (found 2026-12-13: a critical speed found by one rotor model, an antenna resonance crossed by one sweep)
        status = "partial"
    else:
        status = "verified"
    return status, res, rows
