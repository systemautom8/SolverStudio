"""The battery study against references that are not one of its own solvers: a published solution of the same equations,
the exact answer of an infinitely slow discharge, and measured discharges of the real cell from 0.1C to 2C. PyBaMM's
DFN and BattMo are each held to the reference on their own. Every limit below was fixed on 2026-12-25 before the first
run of this file (known then, from bench_battery_battmo.py's runs: the window's 0.5C and 1C are 2.9 % and 1.2 % above
Chen 2020's three cells).

T  the table of real cells that the window quotes (domains.BATT_MEASURED), worked out again from the measured data.
S  the start: 100 % in the window is the parameter set's own full cell (Chen et al. 2020), 1C, PyBaMM alone. Limit
   1e-5 of capacity and energy: the same start written in two ways. (Until 2026-12-25 it was a cell at rest at 4.2 V.)

E  the equations. A published COMSOL solution of the Doyle-Fuller-Newman (DFN) equations for the cell of Marquis et al.
   2019 with 1 m2 of electrode, 24 A at 1C, at 0.1C, 0.5C, 1C, 2C and 3C
   (tests/data/comsol_dfn_marquis2019.csv, from https://github.com/pybamm-team/pybamm-data release v1.0.1; the set-up is
   PyBaMM's published notebook "compare-comsol-discharge-curve", opened 2026-12-25: solid conductivities 126 and
   16.6 S/m). Two particle grids, 40 and 80 cells.
   Limits: largest voltage difference at COMSOL's own output times over 0.5-95 % of the 24 Ah: 10 mV; energy over the
   same range: 0.3 %. Reason: these are the tolerances the study itself uses to call its two solvers equal - a solver
   further than that from the published solution could not be called confirmed by it.
X  the exact limit of a slow discharge. Without current a cell delivers exactly
       Q = F A L eps c_max (x_start - x_end) = (s_start - s_end) Q_cell   and   E = integral of U dQ,
   U the open-circuit voltage (positive minus negative electrode potential) and s_end where U falls to the cut-off.
   (The charge: Faraday's law, written so in Ionworks, "Geometry & Capacity", section "The Capacity Equation",
   https://docs.ionworks.com/guide/calculations/geometry-capacity; the voltage at rest: PyBaMM, "Electrode State of
   Health", https://docs.pybamm.org/en/stable/source/examples/notebooks/models/electrode-state-of-health.html; both
   opened 2026-12-25.)
   Discharges at C/20 (the window's slowest), C/40 and C/80, extrapolated to no current (the loss is proportional to
   the current: 2 q(C/80) - q(C/40)), for three settings: 100 % to 2.5 V, 100 % to 3.4 V, 60 % to 3.0 V.
   Limits: capacity, energy and average voltage 0.3 % of the exact value (the study's tightest own tolerance), and the
   loss must fall by a factor of 1.7 to 2.3 each time the current is halved (2 in theory).
M  the real cell. LG M50 cells measured at 25 degC from a full charge to 2.5 V (tests/data/lgm50_measured_rates.csv and
   chen2020_lgm50_discharges.csv; sources in tests/make_lgm50_rates_data.py): 7 cells at 0.1C, 0.5C and 1C, 3 at 1.5C,
   4 at 2C, against the window's own set-up (100 %, 2.5 V, 25 degC held), nothing fitted.
   Limits: capacity and energy 3.3 % of the measured mean. Reason: the maker's data sheet (LG Chem, INR21700 M50
   18.20Wh, LRB-PS-CY18.2Wh-M50, 2016-08-23, item 2.1) gives 18.20 Wh nominal and 17.60 Wh guaranteed, 3.3 % less: a
   prediction inside that is as good as the maker's own promise for one cell. Voltage: 50 mV RMS over 0-95 % of the
   discharge, the accuracy published for this model and cell (Brosa Planella et al. 2021, table 5: 73, 50 and 36 mV at
   0.5C, 1C and 2C with fitted diffusivity and heat).
   A rate outside a limit is reported as such, and the window must say how far the calculation lies from the cells'
   average there. For every other setting it says that real cells gave up to BATT_SHORT % less: this must be the whole
   per cent above the weakest cell of all.
   First comparison (PyBaMM alone, 2026-12-25): 0.1C +3.4 % Ah, +4.4 % Wh, 67 mV; 0.5C +4.2 %, +5.2 %, 63 mV; 1C +2.4 %,
   +3.6 %, 58 mV; 1.5C -0.4 %, +0.4 %, 34 mV; 2C -1.4 %, -1.0 %, 31 mV. One cause was the program's: its 100 % was a
   cell at rest at 4.2 V, while the measured cells rested at 4.172 to 4.180 V after their full charge; it is the
   parameter set's own full cell (4.181 V) since then. The rest is in the published parameters (the paper of 2021 finds
   73 mV at 0.5C with them) and in the missing heat. No limit was changed.
W  the window's whole range through the program's own path (domains.run): full discharges at C/20 and 2C, starts at 50 %
   and 20 %, cut-offs at 3.0 V and 3.4 V must come out VERIFIED (the study's own tolerances: 1 % capacity, time and
   energy, 0.3 % average voltage, 10 mV over 95 % of the curve); the corners of the fields must be VERIFIED or say in
   plain words why there is no result. The reduced model (SPMe, reference only) must meet the full one at C/20 within
   the same tolerances (it is the full model's limit for slow discharges) and part from it as the rate rises.
   Then both solvers on a grid twice as fine in the electrodes, the separator and the particles, with half the time
   step, at C/20, 1C and 2C. Limits: capacity and energy may change by 0.5 %, the voltage by 5 mV over 0-95 %. Reason:
   half the tolerance the two solvers are compared with, so their agreement cannot rest on the shared grid.
V  the verdict must notice a wrong solver. BattMo is given a cell that differs in one value - the negative electrode 2 %
   thinner; the reaction at both electrodes half as fast - at 1C: the study must not say VERIFIED.

    python tests/bench_battery_ref.py [T] [S] [E] [X] [M] [W] [V]      (no letter: all)
"""
import csv
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

from solverstudio.modules.systems import battmo_jl as B  # noqa: E402
from solverstudio.modules.systems import domains as D  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
COMSOL = os.path.join(HERE, "data", "comsol_dfn_marquis2019.csv")
RATES = os.path.join(HERE, "data", "lgm50_measured_rates.csv")
CHEN = os.path.join(HERE, "data", "chen2020_lgm50_discharges.csv")
E_MV, E_ENERGY = 10.0, 0.003
X_REL, X_RATIO = 0.003, (1.7, 2.3)
M_REL, M_RMS_MV = 0.033, 50.0
W_REL, W_MV = 0.005, 5.0
FARADAY = 96485.33212
fails, tests = [], 0


def check(name, good, text=""):
    global tests
    tests += 1
    if not good:
        fails.append(name)
    print(f"{'PASS' if good else 'FAIL'}  {name}: {text}", flush=True)
    return good


def table(path):
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(ln for ln in fh if not ln.startswith("#")))


def grid(n_particle, n_electrode=20):
    return {"x_n": n_electrode, "x_s": n_electrode, "x_p": n_electrode, "r_n": n_particle, "r_p": n_particle}


def pybamm_curve(p, g, pv=None, initial=None):
    """The study's PyBaMM DFN solve on the grid g."""
    old = D.batt_grid
    D.batt_grid = lambda _c: g
    try:
        return D._pybamm(p, "DFN", pv=pv, initial=initial)
    finally:
        D.batt_grid = old


# ------------------------------------------------------------------ E: a published solution of the equations
def ev(v):
    return float(v.evaluate()) if hasattr(v, "evaluate") else float(v)


MARQUIS_STRINGS = {          # PyBaMM's Marquis2019 functions, written for BattMo (compared below at 40 points each)
    "ne_ocp": "0.194 + 1.5*exp(-120.0*(c/cmax)) + 0.0351*tanh(((c/cmax) - 0.286)/0.083) "
              "- 0.0045*tanh(((c/cmax) - 0.849)/0.119) - 0.035*tanh(((c/cmax) - 0.9233)/0.05) "
              "- 0.0147*tanh(((c/cmax) - 0.5)/0.034) - 0.102*tanh(((c/cmax) - 0.194)/0.142) "
              "- 0.022*tanh(((c/cmax) - 0.9)/0.0164) - 0.011*tanh(((c/cmax) - 0.124)/0.0226) "
              "+ 0.0155*tanh(((c/cmax) - 0.105)/0.029)",
    "pe_ocp": "2.16216 + 0.07645*tanh(30.834 - 54.4806*(1.062*c/cmax)) + 2.1581*tanh(52.294 - 50.294*(1.062*c/cmax)) "
              "- 0.14169*tanh(11.0923 - 19.8543*(1.062*c/cmax)) + 0.2051*tanh(1.4684 - 5.4888*(1.062*c/cmax)) "
              "+ 0.2531*tanh((-(1.062*c/cmax) + 0.56478)/0.1316) - 0.02167*tanh(((1.062*c/cmax) - 0.525)/0.006)",
    "conductivity": "0.0911 + 1.9101*(c/1000) - 1.052*(c/1000)^2 + 0.1554*(c/1000)^3",
    "diffusivity": "5.34e-10*exp(-0.65*c/1000)"}


def marquis():
    """PyBaMM's Marquis2019 set as its COMSOL notebook changes it."""
    import pybamm
    pv = pybamm.ParameterValues("Marquis2019")
    pv.update({"Electrode width [m]": 1.0, "Electrode height [m]": 1.0, "Nominal cell capacity [A.h]": 24.0,
               "Negative electrode conductivity [S.m-1]": 126.0, "Positive electrode conductivity [S.m-1]": 16.6})
    return pv


def marquis_overrides(pv):
    """The same cell for BattMo. Its solid has an inactive share (10 % and 20 % of the coating): BattMo's binder, with
    the active material's density, so that mass and volume shares are the same."""
    pvb = pv.copy()
    share = {}
    for dom in ("Negative", "Positive"):
        solid = 1.0 - pv[f"{dom} electrode porosity"]
        share[dom] = pv[f"{dom} electrode active material volume fraction"] / solid
        pvb.update({f"{dom} particle diffusivity [m2.s-1]": ev(pv[f"{dom} particle diffusivity [m2.s-1]"](0.5, 298.15)),
                    f"{dom} electrode active material volume fraction": solid})
    x0, y0 = (pv[f"Initial concentration in {d} electrode [mol.m-3]"] /
              pv[f"Maximum concentration in {d} electrode [mol.m-3]"] for d in ("negative", "positive"))
    ov = B.pybamm_overrides(pvb, (0.01, x0, y0, 0.99))
    out = {tuple(k): v for k, v in ov}
    for el, dom, ocp in (("NegativeElectrode", "Negative", "ne_ocp"), ("PositiveElectrode", "Positive", "pe_ocp")):
        a = pv[f"{dom} electrode active material volume fraction"]
        solid = 1.0 - pv[f"{dom} electrode porosity"]
        # COMSOL and PyBaMM: conductivity x (active share of the volume)^1.5; BattMo: (solid share)^1.5 x its own value
        sigma = pv[f"{dom} electrode conductivity [S.m-1]"] * a ** 1.5 / solid ** 1.5
        out.update({(el, "ActiveMaterial", "MassFraction"): share[dom],
                    (el, "Binder", "MassFraction"): 1.0 - share[dom],
                    (el, "Binder", "Density"): B.DENSITY[el], (el, "Binder", "ElectronicConductivity"): sigma,
                    (el, "ActiveMaterial", "ElectronicConductivity"): sigma,
                    (el, "ActiveMaterial", "VolumetricSurfaceArea"): 3.0 * a / pv[f"{dom} particle radius [m]"],
                    (el, "ActiveMaterial", "OpenCircuitPotential"): MARQUIS_STRINGS[ocp]})
    # This cell's separator is all electrolyte (porosity 1); BattMo refuses more than 0.95. With 0.95 and the smallest exponent
    # it takes, 0.5, its conductivity is 0.975 of the true one: the 25 um carry 72 A/m2 (3C) with 1.9 mV at about 1 S/m, so the
    # voltage moves by about 0.05 mV, against the limit of 10 mV.
    out[("Separator", "Porosity")], out[("Separator", "BruggemanCoefficient")] = 0.95, 0.5
    out[("Electrolyte", "IonicConductivity")] = MARQUIS_STRINGS["conductivity"]
    out[("Electrolyte", "DiffusionCoefficient")] = MARQUIS_STRINGS["diffusivity"]
    # the strings against PyBaMM's own functions
    ns = {"__builtins__": {}, "exp": np.exp, "tanh": np.tanh}
    worst = 0.0
    for s in np.linspace(0.03, 0.97, 40):
        c = 3000.0 * float(s)
        for name, b, kw in (("ne_ocp", pv["Negative electrode OCP [V]"](float(s)), dict(c=s, cmax=1.0)),
                            ("pe_ocp", pv["Positive electrode OCP [V]"](float(s)), dict(c=s, cmax=1.0)),
                            ("conductivity", pv["Electrolyte conductivity [S.m-1]"](c, 298.15), dict(c=c)),
                            ("diffusivity", pv["Electrolyte diffusivity [m2.s-1]"](c, 298.15), dict(c=c))):
            a = eval(MARQUIS_STRINGS[name].replace("^", "**"), dict(ns), kw)      # noqa: S307 - the strings above
            worst = max(worst, abs(a - ev(b)) / max(abs(ev(b)), 1e-300))
    check("E0 BattMo's open-circuit, conductivity and diffusivity formulas are PyBaMM's (Marquis 2019)", worst < 1e-12,
          f"largest relative difference {worst:.1e} at 40 points each")
    return [[list(k), v] for k, v in out.items()]


def part_e():
    print("\nE  the equations: COMSOL's published solution (Marquis 2019's cell, 24 A at 1C)")
    ref = {}
    for r in table(COMSOL):
        ref.setdefault(float(r["rate"]), []).append((float(r["t_s"]), float(r["V"])))
    ref = {c: np.asarray(v) for c, v in ref.items()}
    pv = marquis()
    ov = marquis_overrides(pv)
    runs = [(c, n) for n in (40, 80) for c in ref]
    cases = [{"label": f"Marquis {c:g}C, {n} cells per particle", "current_A": 24.0 * c, "soc0": 1.0, "v_cut": 2.0,
              "v_max": 4.4, "dt_s": max(1.0, 3600.0 / c / 600), "T_K": 298.15, "ramp": False, "grid": grid(n),
              "overrides": ov} for c, n in runs]
    out = B.run_job(cases, tag="battmo_ref")
    curves = {}
    for (c, n), case, co in zip(runs, cases, out["cases"]):
        t, V, _I, _Q = B.series_of(co)
        curves[("BattMo", c, n)] = (t, V)
        if abs(co["I_set"] - case["current_A"]) > 1e-9 * case["current_A"]:
            check("E0 BattMo's current", False, f"{co['I_set']} A instead of {case['current_A']} A")
    for n in (40, 80):
        for c in ref:
            r = pybamm_curve({"SOC0": 100.0, "C_rate": c, "V_cut": 2.0}, grid(n), pv=pv, initial="set")
            curves[("PyBaMM DFN", c, n)] = (r["_series"]["t_h"] * 3600.0, r["_series"]["V"])
    for name in ("PyBaMM DFN", "BattMo"):
        for c, d in ref.items():
            use = (d[:, 0] > 0) & (d[:, 0] <= 0.95 * d[-1, 0])
            t, V = d[use].T
            got = {}
            for n in (40, 80):
                tt, vv = curves[(name, c, n)]
                if tt[-1] < t[-1]:
                    got[n] = (float("inf"),) * 4
                    continue
                dv = 1000.0 * (np.interp(t, tt, vv) - V)
                e, e0 = (float(np.sum(0.5 * (w[1:] + w[:-1]) * np.diff(t))) for w in (np.interp(t, tt, vv), V))
                k = int(np.argmax(np.abs(dv)))
                got[n] = (float(np.abs(dv).max()), math.sqrt(float(np.mean(dv ** 2))), (e - e0) / e0, t[k] / d[-1, 0])
            n = D.batt_grid(c)["r_n"]                       # the study's own grid at this rate is the one judged
            g = got[n]
            check(f"E  {name} {c:g}C against COMSOL", g[0] <= E_MV and abs(g[2]) <= E_ENERGY,
                  f"largest difference {g[0]:.2f} mV at {100 * g[3]:.0f} % of the discharge, RMS {g[1]:.2f} mV "
                  f"(limit {E_MV:g} mV), energy {100 * g[2]:+.3f} % (limit {100 * E_ENERGY:g} %); 40 / 80 cells per "
                  f"particle: largest {got[40][0]:.2f} / {got[80][0]:.2f} mV, RMS {got[40][1]:.2f} / "
                  f"{got[80][1]:.2f} mV")


# ------------------------------------------------------------------ X: the exact limit of a slow discharge
class Cell:
    """Chen 2020's cell at rest: the charge and energy between two states, from the same open-circuit potentials."""

    def __init__(self, pv):
        x0, x1, y1, y0 = B.window(pv)
        self.x, self.y, self.pv = (x0, x1), (y0, y1), pv
        area = pv["Electrode height [m]"] * pv["Electrode width [m]"]
        q = [abs(w[1] - w[0]) * pv[f"Maximum concentration in {d.lower()} electrode [mol.m-3]"]
             * pv[f"{d} electrode active material volume fraction"] * pv[f"{d} electrode thickness [m]"] * area
             * FARADAY / 3600.0 for d, w in (("Negative", self.x), ("Positive", self.y))]
        self.q, self.q_both = q[0], q

    def U(self, s):
        x, y = (w[0] + s * (w[1] - w[0]) for w in (self.x, self.y))
        return ev(self.pv["Positive electrode OCP [V]"](y)) - ev(self.pv["Negative electrode OCP [V]"](x))

    def slow(self, s0, v_cut):
        from scipy.integrate import quad
        from scipy.optimize import brentq
        s1 = 0.0 if self.U(0.0) >= v_cut - 1e-9 else brentq(lambda s: self.U(s) - v_cut, 1e-9, s0, xtol=1e-13)
        e = quad(self.U, s1, s0, epsabs=1e-10, epsrel=1e-10, limit=400,
                 points=[0.02, 0.1, 0.5] if s1 < 0.02 else None)[0]
        return {"capacity_Ah": (s0 - s1) * self.q, "energy_Wh": e * self.q, "V_avg": e / (s0 - s1)}


def part_x():
    print("\nX  the exact limit of a slow discharge")
    pv = B.parameter_values()
    cell = Cell(pv)
    print(f"      charge between 0 % and 100 %: negative electrode {cell.q_both[0]:.5f} Ah, positive "
          f"{cell.q_both[1]:.5f} Ah; open-circuit voltage {cell.U(1.0):.4f} V full, {cell.U(0.0):.4f} V empty")
    settings = [(100.0, 2.5), (100.0, 3.4), (60.0, 3.0)]
    rates = (0.05, 0.025, 0.0125)
    ps = [{"SOC0": s, "C_rate": c, "V_cut": v} for s, v in settings for c in rates]
    cases = [B.case_for(p, pv) for p in ps]
    out = B.run_job(cases, tag="battmo_ref")
    res = {("BattMo", p["SOC0"], p["V_cut"], p["C_rate"]): B.result_of(co, case, 5.0)
           for p, case, co in zip(ps, cases, out["cases"])}
    for p in ps:
        res[("PyBaMM DFN", p["SOC0"], p["V_cut"], p["C_rate"])] = D._pybamm(p, "DFN")
    for name in ("PyBaMM DFN", "BattMo"):
        for s, v in settings:
            ex = cell.slow(s / 100.0, v)
            text, good = [], True
            for k, unit in (("capacity_Ah", "Ah"), ("energy_Wh", "Wh"), ("V_avg", "V")):
                q = [res[(name, s, v, c)][k] for c in rates]
                q0 = 2.0 * q[2] - q[1]
                loss = [ex[k] - a for a in q]
                ratio = [loss[0] / loss[1], loss[1] / loss[2]]
                err = (q0 - ex[k]) / ex[k]
                good &= abs(err) <= X_REL and all(X_RATIO[0] <= r <= X_RATIO[1] for r in ratio)
                text.append(f"{k} {q[0]:.5f}, {q[1]:.5f}, {q[2]:.5f} -> {q0:.5f} {unit}, exact {ex[k]:.5f} "
                            f"({100 * err:+.3f} %; loss falls {ratio[0]:.2f}x, {ratio[1]:.2f}x)")
            check(f"X  {name}, {s:g} % to {v:g} V at C/20, C/40, C/80 -> no current", good,
                  "; ".join(text) + f" (limit {100 * X_REL:g} %, {X_RATIO[0]:g}-{X_RATIO[1]:g}x)")


# ------------------------------------------------------------------ T and M: the real cell
def measured():
    """{rate: {cell: columns t, Q, V, I, T, E}} of both measured sets, the rate as a number."""
    out = {}
    for path, name in ((RATES, None), (CHEN, "Chen")):
        for r in table(path):
            c = {"C/10": 0.1, "C/2": 0.5}.get(r["rate"]) or float(r["rate"].rstrip("C"))
            row = [r.get(k) for k in ("t_s", "Q_Ah", "V", "I_A", "T_cell_C", "E_Wh")]
            out.setdefault(c, {}).setdefault((name or r["set"], r["cell"]), []).append(
                [float("nan") if x in (None, "") else float(x) for x in row])
    return {c: {k: np.asarray(v) for k, v in cells.items()} for c, cells in sorted(out.items())}


def sums(a):
    """Charge [Ah], energy [Wh] and highest surface temperature [degC] (nan: not measured) of one discharge."""
    q, v = a[:, 1], a[:, 2]
    e = float(a[-1, 5]) if np.isfinite(a[-1, 5]) else float(np.sum(0.5 * (v[1:] + v[:-1]) * np.diff(q)))
    return float(q[-1]), e, float(np.nanmax(a[:, 4])) if np.isfinite(a[:, 4]).any() else float("nan")


def part_t():
    print("\nT  the table of real cells that the window quotes")
    data = measured()
    check("T  the rates of the table", sorted(D.BATT_MEASURED) == sorted(data), f"{sorted(data)}")
    for c, cells in data.items():
        n, t = np.array([sums(a) for a in cells.values()]), D.BATT_MEASURED[c]
        want = {k: (n[:, i].min(), n[:, i].mean(), n[:, i].max()) for i, k in enumerate(("Ah", "Wh"))}
        # (the table's own last digit)
        off = max(max(abs(a - b) / half for a, b in zip(want[k], t[k])) for k, half in (("Ah", 0.005), ("Wh", 0.05)))
        T = float(np.nanmax(n[:, 2]))
        check(f"T  {c:g}C, {len(cells)} cells",
              len(cells) == t["cells"] and off <= 1.0 + 1e-9 and abs(T - t["T"]) <= 0.5 + 1e-9,
              ", ".join(f"{k} " + " / ".join(f"{a:.3f}" for a in want[k]) for k in want) + f", {T:.1f} degC; table: "
              f"{t['cells']} cells, {t['Ah']} Ah, {t['Wh']} Wh, {t['T']} degC")


def part_s():
    print("\nS  the start")
    p = {"SOC0": 100.0, "C_rate": 1.0, "V_cut": 2.5}
    a, b = D._pybamm(p, "DFN"), D._pybamm(p, "DFN", initial="set")
    d = max(abs(a[k] / b[k] - 1.0) for k in ("capacity_Ah", "energy_Wh"))
    check("S  100 % is the parameter set's own full cell", d < 1e-5, f"1C: {a['capacity_Ah']:.6f} Ah against "
          f"{b['capacity_Ah']:.6f} Ah, largest relative difference {d:.1e}")


def part_m():
    print("\nM  the real cell (LG M50, 25 degC chamber), the window's own set-up")
    data = measured()
    pv = B.parameter_values()
    ps = {c: {"SOC0": 100.0, "C_rate": c, "V_cut": 2.5} for c in data}
    cases = [B.case_for(p, pv) for p in ps.values()]
    out = B.run_job(cases, tag="battmo_ref")
    bm = {c: B.result_of(co, case, 5.0) for c, case, co in zip(ps, cases, out["cases"])}
    short = 0.0
    for c, cells in data.items():
        n = np.array([sums(a) for a in cells.values()])
        q_m, e_m = float(n[:, 0].mean()), float(n[:, 1].mean())
        both = {"PyBaMM DFN": D._pybamm(ps[c], "DFN"), "BattMo": bm[c]}
        note = " ".join(D.batt_notes(ps[c], "verified", list(both.values())))
        said = True
        for key, mean, what, i in (("capacity_Ah", q_m, "charge", 0), ("energy_Wh", e_m, "energy", 1)):
            calc = float(np.mean([r[key] for r in both.values()]))
            d = 100.0 * (calc / mean - 1.0)
            text = f"{abs(d):.0f} % {'more' if d > 0 else 'less'} {what}" if abs(d) >= 0.5 else f"the same {what}"
            said &= text in note
            short = max(short, 100.0 * (1.0 - n[:, i].min() / calc))
        for name, r in both.items():
            Q, V = np.asarray(r["_series"]["Q_Ah"]), np.asarray(r["_series"]["V"])
            q = np.linspace(0.005 * q_m, 0.95 * min(n[:, 0].min(), r["capacity_Ah"]), 1500)
            vm = np.mean([np.interp(q, a[:, 1], a[:, 2]) for a in cells.values()], axis=0)
            dv = 1000.0 * (np.interp(q, Q, V) - vm)
            rms = math.sqrt(float(np.mean(dv ** 2)))
            dq, de = r["capacity_Ah"] / q_m - 1.0, r["energy_Wh"] / e_m - 1.0
            inside = abs(dq) <= M_REL and abs(de) <= M_REL and rms <= M_RMS_MV
            check(f"M  {name} {c:g}C against {len(cells)} real cells"
                  + ("" if inside else " - OUTSIDE the limits" + (", said in the window" if said else "")),
                  inside or said,
                  f"{r['capacity_Ah']:.3f} Ah, measured {q_m:.3f} ({100 * dq:+.1f} %), {r['energy_Wh']:.2f} Wh, "
                  f"measured {e_m:.2f} ({100 * de:+.1f} %), voltage {rms:.0f} mV RMS, mean {np.mean(dv):+.0f} mV "
                  f"(limits {100 * M_REL:g} %, {M_RMS_MV:g} mV)")
        print(f"      window: {note}")
    other = " ".join(D.batt_notes({"SOC0": 80.0, "C_rate": 0.7, "V_cut": 3.0}, "verified", []))
    check("M  what the window says for every other setting", D.BATT_SHORT - 1 < short <= D.BATT_SHORT
          and f"up to {D.BATT_SHORT} % less charge and energy" in other,
          f"weakest cell {short:.1f} % below the calculation; window: {other}")


# ------------------------------------------------------------------ W: the window's range, V: a wrong solver
def study(**p):
    p = dict(D.defaults("battery"), **p)
    t0 = time.time()
    st, res, rows = D.run("battery", p)
    by = {r.get("_fn"): r for r in res}
    text = "; ".join(f"{lab} {' / '.join('-' if v is None else f'{v:.5g}' for v in vals)}"
                     + ("" if sp is None or not tol else f" ({sp:.2g} of {tol:g})") for lab, vals, sp, tol, _e in rows)
    return st, by, f"{st}, {time.time() - t0:.0f} s; {text}"


def part_w():
    print("\nW  the window's range, through the program's own path (table: PyBaMM DFN / BattMo / SPMe for reference)")
    spme = {}
    for soc, c, v in ((100.0, 0.05, 2.5), (100.0, 2.0, 2.5), (50.0, 1.0, 3.0), (20.0, 0.5, 2.5), (100.0, 1.0, 3.4)):
        st, by, text = study(SOC0=soc, C_rate=c, V_cut=v)
        check(f"W  {soc:g} % to {v:g} V at {c:g}C is VERIFIED", st == "verified", text)
        a, b = by.get("batt_dfn", {}), by.get("batt_spme", {})
        if soc == 100.0 and v == 2.5 and "capacity_Ah" in a and "capacity_Ah" in b:
            spme[c] = (b["capacity_Ah"] / a["capacity_Ah"] - 1.0, D.batt_curve_diff(a["_series"], b["_series"]))
    if len(spme) == 2:
        (q0, v0), (q1, v1) = spme[0.05], spme[2.0]
        check("W  the reduced model meets the full one at C/20 and parts from it at 2C",
              abs(q0) <= 0.01 and v0 <= D.BATT_CURVE_TOL_MV and v1 > v0,
              f"capacity {100 * q0:+.2f} % and {100 * q1:+.2f} %, curve {v0:.1f} mV and {v1:.1f} mV")
    for soc, c, v in ((5.0, 0.05, 2.5), (5.0, 2.0, 2.5), (100.0, 0.05, 4.0), (100.0, 2.0, 4.0), (5.0, 0.05, 4.0)):
        st, by, text = study(SOC0=soc, C_rate=c, V_cut=v)
        errs = [r["error"] for r in by.values() if "error" in r]
        plain = st == "error" and all("already at or below the cut-off" in e for e in errs)
        check(f"W  corner {soc:g} % to {v:g} V at {c:g}C", st == "verified" or plain, f"{text}; {errs}")
    pv = B.parameter_values()
    rates = (0.05, 1.0, 2.0)
    cases = []
    for c in rates:
        case = B.case_for({"SOC0": 100.0, "C_rate": c, "V_cut": 2.5}, pv)
        cases += [case, dict(case, grid=grid(2 * case["grid"]["r_n"], 40), dt_s=max(1.0, case["dt_s"] / 2))]
    out = B.run_job(cases, tag="battmo_ref")
    bm = [B.result_of(co, case, 5.0) for case, co in zip(cases, out["cases"])]
    for k, c in enumerate(rates):
        p, g = {"SOC0": 100.0, "C_rate": c, "V_cut": 2.5}, D.batt_grid(c)
        py = (pybamm_curve(p, g), pybamm_curve(p, grid(2 * g["r_n"], 40)))
        for name, (a, b) in (("PyBaMM DFN", py), ("BattMo", (bm[2 * k], bm[2 * k + 1]))):
            dq, de = (b[x] / a[x] - 1.0 for x in ("capacity_Ah", "energy_Wh"))
            dv = D.batt_curve_diff(a["_series"], b["_series"])
            check(f"W  {name} {c:g}C on a grid twice as fine", max(abs(dq), abs(de)) <= W_REL and dv <= W_MV,
                  f"capacity {a['capacity_Ah']:.5f} -> {b['capacity_Ah']:.5f} Ah ({100 * dq:+.3f} %), energy "
                  f"{100 * de:+.3f} % (limit {100 * W_REL:g} %), voltage {dv:.2f} mV (limit {W_MV:g} mV)")


def part_v():
    print("\nV  one solver given a wrong cell, at 1C")
    real = B.pybamm_overrides
    st, _by, text = study(C_rate=1.0)
    check("V  both given the same cell", st == "verified", text)
    thick = ["NegativeElectrode", "Coating", "Thickness"]
    for name, hit, f in (("the negative electrode 2 % thinner", lambda k: k == thick, 0.98),
                         ("both reactions half as fast", lambda k: k[-1] == "ReactionRateConstant", 0.5)):
        n = []

        def wrong(pv, win=None, hit=hit, f=f, n=n):
            ov = [(list(k), v * f if hit(list(k)) else v) for k, v in real(pv, win)]
            n.append(sum(hit(list(k)) for k, _v in ov))
            return ov
        B.pybamm_overrides = wrong
        try:
            st, _by, text = study(C_rate=1.0)
        finally:
            B.pybamm_overrides = real
        check(f"V  BattMo with {name}", st == "disagree" and n and n[0] >= 1, text)


def main():
    parts = [a.upper() for a in sys.argv[1:]] or ["T", "S", "E", "X", "M", "W", "V"]
    if set(parts) <= {"T", "S"}:                # (no second solver needed)
        for k, f in (("T", part_t), ("S", part_s)):
            if k in parts:
                f()
        print(f"\n{tests - len(fails)} of {tests} passed" + (f"; FAILED: {fails}" if fails else " - ALL PASS"))
        return 1 if fails else 0
    if not B.available():
        print("SKIPPED: BattMo is not installed (Help > Install the Windows solver pack) - nothing proven here")
        return 0
    print(f"BattMo {B.version()}")
    t0 = time.time()
    for k, f in (("T", part_t), ("S", part_s), ("E", part_e), ("X", part_x), ("M", part_m), ("W", part_w),
                 ("V", part_v)):
        if k in parts:
            f()
            print(f"      ({time.time() - t0:.0f} s)")
    print(f"\n{tests - len(fails)} of {tests} passed" + (f"; FAILED: {fails}" if fails else " - ALL PASS"))
    return 1 if fails else 0


if __name__ == "__main__":
    sys.exit(main())
