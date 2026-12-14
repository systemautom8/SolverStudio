"""B7 benchmark: the battery study's second solver - BattMo.jl (SINTEF) against PyBaMM's DFN on Chen et al. 2020's
LG M50 cell, and each against Chen 2020's measured discharges. Tolerances fixed before the first run
(docs/research_battmo_b7.md section 7, committed 5306824 before any BattMo result existed).

P0 the same parameter set: what BattMo uses after SolverStudio's overrides (echoed by the driver) equals PyBaMM's
   Chen2020 values to 1e-9 (volume fractions, porosities, surface areas, effective solid conductivities, exchange-
   current coefficients, diffusivities, radii, maximum concentrations, stoichiometry window, thicknesses, area,
   transference number, Bruggeman, the applied current); the functions both evaluate - the two open-circuit
   potentials and the electrolyte conductivity and diffusivity - agree to 1e-12 at 40 points each
B1 0.5C and B2 1C, from 100 % SOC to 2.5 V, through the study itself (domains.run "battery"):
   T1 capacity to the cut-off, PyBaMM DFN vs BattMo, within 1 %;
   T2 largest voltage difference at the same discharged capacity over 0-95 % of the discharge within 10 mV;
   the study's verdict VERIFIED (its value table: capacity, time, energy 1 %, average voltage 0.3 %, the curve row)
D1 C/2 and D2 1C against the measured mean of three cells (Zenodo 4032561), the paper's own set-up (initial state
   0.9014 / 0.27, negative diffusivity 1.3e-14 at C/2 and 3.3e-14 at 1C, isothermal 298.15 K, 20 / 10 grid), each
   solver: voltage RMSE over the common discharge within 46 mV (C/2) / 50 mV (1C), largest difference within the
   paper's peak error 302 / 271 mV, capacity to 2.5 V within 2 % of the measured mean
Light: 4 BattMo discharges (3 Julia processes), 4 PyBaMM DFN + 2 SPMe runs.
    python tests/bench_battery_battmo.py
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
DATA = os.path.join(HERE, "data", "chen2020_lgm50_discharges.csv")
T1_CAP = 0.01
T2_MV = 10.0
D1_RMSE_MV = {"C/2": 46.0, "1C": 50.0}
D2_PEAK_MV = {"C/2": 302.0, "1C": 271.0}
D3_CAP = 0.02
D_N = {"C/2": 1.3e-14, "1C": 3.3e-14}       # Chen 2020 Table IX caption: negative diffusivity per rate
ok = True


def check(name, good, text=""):
    global ok
    ok &= bool(good)
    print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)


def rel(a, b):
    return abs(a - b) / max(abs(a), abs(b), 1e-300)


# ------------------------------------------------------------------ P0: the same parameter set
def p0(res_battmo, pv, p):
    eff = res_battmo["_battmo"]["effective"]
    win = B.window(pv)
    F = B.BATTMO_F
    exp = {
        "ne_volume_fraction": pv["Negative electrode active material volume fraction"],
        "pe_volume_fraction": pv["Positive electrode active material volume fraction"],
        "ne_volumetric_surface_area": 3 * pv["Negative electrode active material volume fraction"]
                                      / pv["Negative particle radius [m]"],
        "pe_volumetric_surface_area": 3 * pv["Positive electrode active material volume fraction"]
                                      / pv["Positive particle radius [m]"],
        "ne_effective_electronic_conductivity": pv["Negative electrode conductivity [S.m-1]"]
                                                * pv["Negative electrode active material volume fraction"]
                                                ** pv["Negative electrode Bruggeman coefficient (electrode)"],
        "pe_effective_electronic_conductivity": pv["Positive electrode conductivity [S.m-1]"]
                                                * pv["Positive electrode active material volume fraction"]
                                                ** pv["Positive electrode Bruggeman coefficient (electrode)"],
        "ne_maximum_concentration": pv["Maximum concentration in negative electrode [mol.m-3]"],
        "pe_maximum_concentration": pv["Maximum concentration in positive electrode [mol.m-3]"],
        "ne_theta0": win[0], "ne_theta100": win[1], "pe_theta100": win[2], "pe_theta0": win[3],
        "ne_charge_transfer_coefficient": pv["Negative electrode charge transfer coefficient"],
        "pe_charge_transfer_coefficient": pv["Positive electrode charge transfer coefficient"],
        "ne_electrons": 1.0, "pe_electrons": 1.0,
        "transference_number": pv["Cation transference number"],
        "ne_diffusion_coefficient": pv["Negative particle diffusivity [m2.s-1]"],
        "pe_diffusion_coefficient": pv["Positive particle diffusivity [m2.s-1]"],
        "ne_particle_radius": pv["Negative particle radius [m]"],
        "pe_particle_radius": pv["Positive particle radius [m]"],
        "ne_thickness": pv["Negative electrode thickness [m]"], "pe_thickness": pv["Positive electrode thickness [m]"],
        "separator_thickness": pv["Separator thickness [m]"], "separator_porosity": pv["Separator porosity"],
        "area": pv["Electrode height [m]"] * pv["Electrode width [m]"],
        "electrolyte_concentration": pv["Initial concentration in electrolyte [mol.m-3]"],
    }
    bad, n = [], 0
    for k, v in exp.items():
        got = eff.get(k)
        n += 1
        if got is None or rel(float(got), float(v)) > 1e-9:
            bad.append(f"{k}: BattMo {got} vs PyBaMM {v}")
    # exchange current: BattMo j0 = k F sqrt(...), PyBaMM j0 = m_ref sqrt(...)
    for dom, key in (("Negative", "ne_reaction_rate_constant"), ("Positive", "pe_reaction_rate_constant")):
        n += 1
        mref = B.exchange_coefficient(pv, dom)
        got = eff.get(key)
        if got is None or rel(float(got) * F, mref) > 1e-9:
            bad.append(f"{key}: BattMo k F = {None if got is None else float(got) * F} vs PyBaMM m_ref {mref}")
    # porosities: BattMo's electrolyte fractions per cell (neg / sep / pos regions)
    vfe = np.asarray(eff.get("electrolyte_volume_fractions") or [], float)
    want = sorted({round(1 - pv["Negative electrode active material volume fraction"], 12), pv["Separator porosity"],
                   round(1 - pv["Positive electrode active material volume fraction"], 12)})
    n += 1
    if not len(vfe) or any(min(abs(x - w) for w in want) > 1e-9 for x in vfe):
        bad.append(f"electrolyte volume fractions {sorted(set(np.round(vfe, 9)))} vs PyBaMM porosities {want}")
    br = np.asarray(eff.get("electrolyte_bruggeman") or [], float)
    n += 1
    if not len(br) or np.abs(br - pv["Negative electrode Bruggeman coefficient (electrolyte)"]).max() > 1e-12:
        bad.append(f"electrolyte Bruggeman {sorted(set(br))}")
    n += 1
    i_want = float(p["C_rate"]) * float(pv["Nominal cell capacity [A.h]"])
    i_got = res_battmo["_battmo"].get("current_A")
    if i_got is None or rel(float(i_got), i_want) > 1e-9:
        bad.append(f"current BattMo {i_got} A vs {i_want} A")
    check("P0a every value BattMo uses = PyBaMM's Chen2020 value (1e-9)", not bad,
          f"{n - len(bad)} of {n} equal" + (f"; {bad}" if bad else ""))
    # the functions: BattMo's expression strings evaluated here vs PyBaMM's functions
    fbad = []
    ns = {"__builtins__": {}, "exp": np.exp, "tanh": np.tanh, "sqrt": np.sqrt}

    def ev(expr, **kw):
        return eval(str(expr).replace("^", "**"), dict(ns), kw)       # noqa: S307 - the pack's own BattMo files
    for dom, key, cmk in (("Negative", "ne_ocp", "ne_maximum_concentration"),
                          ("Positive", "pe_ocp", "pe_maximum_concentration")):
        cm = float(eff[cmk])
        for s in np.linspace(0.02, 0.98, 40):
            a = float(ev(eff[key], c=s * cm, cmax=cm))
            b = float(D_f(pv[f"{dom} electrode OCP [V]"](float(s))))
            if abs(a - b) > 1e-12:
                fbad.append(f"{key}({s:.3f}) {a} vs {b}")
    for key, pk in (("electrolyte_conductivity", "Electrolyte conductivity [S.m-1]"),
                    ("electrolyte_diffusivity", "Electrolyte diffusivity [m2.s-1]")):
        for c in np.linspace(100.0, 3000.0, 40):
            a = float(ev(eff[key], c=c))
            b = float(D_f(pv[pk](float(c), 298.15)))
            if rel(a, b) > 1e-12:
                fbad.append(f"{key}({c:.0f}) {a} vs {b}")
    check("P0b the functions both evaluate (OCPs, electrolyte conductivity and diffusivity) agree (1e-12, 160 points)",
          not fbad, "; ".join(fbad[:4]))
    print(f"      (Faraday constant: BattMo {eff.get('faraday_constant')}, PyBaMM 96485.33212331001 - "
          f"relative {rel(float(eff.get('faraday_constant') or F), 96485.33212331001):.1e}, left as is)")


def D_f(v):
    return float(v.evaluate()) if hasattr(v, "evaluate") else float(v)


# ------------------------------------------------------------------ B1-B2: the study, PyBaMM DFN vs BattMo
def study_case(tag, c_rate, pv):
    p = dict(D.defaults("battery"), SOC0=100.0, C_rate=c_rate, V_cut=2.5)
    t0 = time.time()
    st, res, rows = D.run("battery", p)
    dt = time.time() - t0
    by = {r.get("_fn"): r for r in res}
    for r in res:
        if "error" in r:
            print(f"      {r['name']}: ERROR {r['error'][:300]}")
    dfn, bm, spme = by.get("batt_dfn"), by.get("batt_battmo"), by.get("batt_spme")
    if not dfn or not bm or "error" in dfn or "error" in bm:
        check(f"{tag} {c_rate:g}C both solvers ran", False, f"status {st}")
        return None
    qp, qb = dfn["capacity_Ah"], bm["capacity_Ah"]
    dv = D.batt_curve_diff(dfn["_series"], bm["_series"])
    info = bm["_battmo"]
    print(f"      PyBaMM DFN {qp:.5f} Ah {dfn['time_h'] * 60:.3f} min {dfn['energy_Wh']:.5f} Wh avg "
          f"{dfn['V_avg']:.5f} V | BattMo {qb:.5f} Ah {bm['time_h'] * 60:.3f} min {bm['energy_Wh']:.5f} Wh avg "
          f"{bm['V_avg']:.5f} V ({info['steps']} states, end {info['end']}, solve {info['seconds']:.2f} s) | "
          + (f"SPMe (reference) {spme['capacity_Ah']:.5f} Ah, curve {D.batt_curve_diff(dfn['_series'], spme['_series']):.2f} mV | "
             if spme and "error" not in spme else "") + f"study run {dt:.1f} s")
    check(f"{tag} {c_rate:g}C T1 capacity to 2.5 V: PyBaMM DFN {qp:.5f} Ah vs BattMo {qb:.5f} Ah", rel(qp, qb) <= T1_CAP,
          f"{100 * (qb - qp) / qp:+.3f} % (tolerance {100 * T1_CAP:g} %)")
    # the largest voltage difference and where it is
    Qa, Va, Qb, Vb = (np.asarray(x, float) for x in (dfn["_series"]["Q_Ah"], dfn["_series"]["V"],
                                                     bm["_series"]["Q_Ah"], bm["_series"]["V"]))
    q = np.linspace(max(Qa[0], Qb[0]), D.BATT_CURVE_FRACTION * min(Qa[-1], Qb[-1]), 4000)
    d = 1000 * (np.interp(q, Qb, Vb) - np.interp(q, Qa, Va))
    k = int(np.argmax(np.abs(d)))
    check(f"{tag} {c_rate:g}C T2 voltage curve, largest difference over 0-95 % of the discharge", dv <= T2_MV,
          f"{dv:.3f} mV at {q[k]:.3f} Ah (BattMo - PyBaMM {d[k]:+.3f} mV; tolerance {T2_MV:g} mV); mean "
          f"{np.mean(d):+.3f} mV, RMS {math.sqrt(np.mean(d ** 2)):.3f} mV")
    check(f"{tag} {c_rate:g}C the study's verdict", st == "verified",
          f"{st}; table: " + "; ".join(f"{lab} {['-' if v is None else f'{v:.6g}' for v in vals]} "
                                       f"{'' if sp is None else f'({sp:.2g} / {tol:g})'}"
                                       for lab, vals, sp, tol, _e in rows))
    return bm


# ------------------------------------------------------------------ D1-D2: against the measurements
def measured(rate):
    rows = {}
    with open(DATA, encoding="utf-8") as fh:
        lines = [ln for ln in fh if not ln.startswith("#")]
    for r in csv.DictReader(lines):
        if r["rate"] == rate:
            rows.setdefault(r["cell"], []).append((float(r["t_s"]), float(r["V"]), float(r["Q_Ah"])))
    cells = {c: np.asarray(v) for c, v in rows.items()}
    t_end = min(v[-1, 0] for v in cells.values())
    t = np.arange(0.0, t_end, 5.0)
    V = np.mean([np.interp(t, v[:, 0], v[:, 1]) for v in cells.values()], axis=0)
    caps = [float(v[-1, 2]) for v in cells.values()]
    return t, V, float(np.mean(caps)), caps


def vs_data(tag, rate, name, t_m, V_m, q_m, t_s, V_s, q_s):
    t0 = max(float(t_m[0]), float(t_s[0]))
    t1 = min(float(t_m[-1]), float(t_s[-1]))
    tt = np.arange(t0, t1, 5.0)
    d = 1000 * (np.interp(tt, t_s, V_s) - np.interp(tt, t_m, V_m))
    rmse = math.sqrt(float(np.mean(d ** 2)))
    peak = float(np.max(np.abs(d)))
    k = int(np.argmax(np.abs(d)))
    check(f"{tag} {rate} {name} vs measured (mean of 3 cells) D1 voltage RMSE over the discharge",
          rmse <= D1_RMSE_MV[rate], f"{rmse:.1f} mV (tolerance {D1_RMSE_MV[rate]:g} mV; {len(tt)} points, "
                                     f"{t0:.0f}-{t1:.0f} s)")
    check(f"{tag} {rate} {name} D2 largest voltage difference", peak <= D2_PEAK_MV[rate],
          f"{peak:.1f} mV at {tt[k] / 60:.1f} min ({d[k]:+.1f} mV; published peak {D2_PEAK_MV[rate]:g} mV)")
    check(f"{tag} {rate} {name} D3 capacity to 2.5 V", rel(q_s, q_m) <= D3_CAP,
          f"{q_s:.4f} Ah vs measured {q_m:.4f} Ah ({100 * (q_s - q_m) / q_m:+.2f} %, tolerance {100 * D3_CAP:g} %)")


def data_cases():
    import pybamm
    cases, pvs, ps = [], {}, {}
    for rate, c in (("C/2", 0.5), ("1C", 1.0)):
        pv = pybamm.ParameterValues("Chen2020")
        pv.update({"Negative particle diffusivity [m2.s-1]": D_N[rate]})
        win = B.window(pv)
        # the paper's initial condition: the set's own 100 % SOC (29866 / 17038 mol/m3)
        x100 = pv["Initial concentration in negative electrode [mol.m-3]"] / pv[
            "Maximum concentration in negative electrode [mol.m-3]"]
        y100 = pv["Initial concentration in positive electrode [mol.m-3]"] / pv[
            "Maximum concentration in positive electrode [mol.m-3]"]
        p = dict(D.defaults("battery"), SOC0=100.0, C_rate=c, V_cut=2.5)
        cases.append(B.case_for(p, pv, label=f"Chen 2020 {rate}", soc0=1.0, win=(win[0], x100, y100, win[3])))
        pvs[rate], ps[rate] = pv, p
    return cases, pvs, ps


def main():
    if not B.available():
        print("SKIPPED: BattMo is not installed (Help > Install the Windows solver pack, or packbuild --only battmo) - "
              "the battery study is PyBaMM's alone, not cross-checked")
        return 0
    print(f"BattMo {B.version()} from {B.find()[1]}")
    pv = B.parameter_values()
    bms = {}
    for tag, c in (("B1", 0.5), ("B2", 1.0)):
        bms[tag] = study_case(tag, c, pv)
    if bms["B1"] is not None:
        p0(bms["B1"], pv, dict(D.defaults("battery"), C_rate=0.5))
    # D1-D2: both solvers from the paper's initial state, per-rate negative diffusivity
    cases, pvs, ps = data_cases()
    t0 = time.time()
    out = B.run_job(cases, tag="battmo_bench")
    print(f"      BattMo {out.get('battmo_version')} on Julia {out.get('julia_version')}: 2 data cases in "
          f"{time.time() - t0:.1f} s (solves {', '.join(f'{c['seconds']:.2f}' for c in out['cases'])} s)")
    for (tag, rate), case, co in zip((("D1", "C/2"), ("D2", "1C")), cases, out["cases"]):
        t_m, V_m, q_m, caps = measured(rate)
        print(f"      measured {rate}: capacity {', '.join(f'{q:.4f}' for q in caps)} Ah (mean {q_m:.4f})")
        pyb = D._pybamm(ps[rate], "DFN", pv=pvs[rate], initial="set")
        bm = B.result_of(co, case, 5.0)
        for name, r in (("PyBaMM DFN", pyb), ("BattMo", bm)):
            s = r["_series"]
            vs_data(tag, rate, name, t_m, V_m, q_m, np.asarray(s["t_h"]) * 3600, np.asarray(s["V"]), r["capacity_Ah"])
        print(f"      {rate} from the paper's initial state: PyBaMM {pyb['capacity_Ah']:.4f} Ah, BattMo "
              f"{bm['capacity_Ah']:.4f} Ah ({100 * (bm['capacity_Ah'] - pyb['capacity_Ah']) / pyb['capacity_Ah']:+.3f} %), "
              f"curve {D.batt_curve_diff(pyb['_series'], bm['_series']):.3f} mV")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
