"""System-level domain benchmarks (two solvers each, plus a reference).

R1 pinned steel shaft L 1 m, d 20 mm: f_n = (n pi)^2/(2 pi L^2) sqrt(EI/rho A) -> 39.6433, 158.573 Hz (0.1 %)
P1 pendulum L 1 m at 10, 60, 150 deg: exact period 4 sqrt(L/g) K(sin^2(th/2)) (0.05 %)
C1 CH4/air phi 1, 300 K, 1 atm: Tad 2225.5 K (GRI 3.0, 0.1 %), S_L 0.38 m/s (literature 0.36-0.38, 10 %)
B1 LG M50 at C/20 to 2.5 V: delivered capacity within 3 % of the 5.0 Ah nominal (+ PyBaMM DFN vs BattMo.jl agree:
   capacity 1 %, voltage curve 10 mV - VERIFIED; without BattMo in the solver pack: PyBaMM alone, not cross-checked;
   SPMe is reference only; the full B7 benchmark is tests/bench_battery_battmo.py)
X1 min-mass cantilever: closed form b = bmin, h = max(stress, deflection) -> area 447.214 mm^2 (0.1 %)
M1-M3 coil in air (FEniCSx + scikit-fem on any PC, GetDP too with WSL): exact on-axis field of a thick solenoid
   (1 %); iron core: solvers agree
G1-G2 gamma slab (Geant4 + SolverStudio MC without WSL, or OpenMC with WSL): uncollided fraction = exp(-mu t), NIST
   mu/rho Fe 5.995e-2, water 7.072e-2 (3 %)
A1 dipole (NEC-2 + the own wire method of moments on any PC, Meep too with WSL): resonance agrees 3 %, at L/lambda
   0.44-0.49 (openEMS is run and its resonance is checked against the same reference, but it is reference-only and
   not counted in the verdict; see domains.ant_openems)
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.modules.systems import domains as D  # noqa: E402

ok = True


def check(tag, key, p, refs, allowed=("verified", "same_package")):
    global ok
    st, res, rows = D.run(key, p)
    for r in res:
        if "error" in r:
            print(f"{tag} {r['name']} ERROR {r['error'][:200]}")
    good_all = st in allowed
    for lab, vals, sp, tol, ex in rows:
        # (a domain's own comparison row - the battery's voltage curves - has no output key: printed, judged by the
        # verdict)
        k = next((kk for kk, v in D.DOMAINS[key]["outputs"].items() if lab.startswith(v[0])), None)
        if k in refs:
            ref, rt = refs[k]
            for v, r in zip(vals, res):
                if v is None or "_advisory" in r:      # reference-only solvers are shown, not judged
                    continue
                g = abs(v - ref) / abs(ref) <= rt
                good_all &= g
        spread = '-' if sp is None else (f'{sp * 100:.3g} %' if k is not None else f'{sp:.3g} (tolerance {tol:g})')
        print(f"{tag} {lab}: {['-' if v is None else f'{v:.6g}' for v in vals]} ref "
              f"{refs[k][0] if k in refs else '-'} spread {spread}")
    print(f"{tag} status {st}  {'PASS' if good_all else 'FAIL'}")
    ok &= good_all


p = D.defaults("rotor")
ex = D.rotor_exact(p)
check("R1", "rotor", p, {"f1": (ex["f1"], 1e-3), "f2": (ex["f2"], 1e-3)})
for th in (10, 60, 150):
    p = D.defaults("multibody")
    p["theta0_deg"] = th
    check(f"P1/{th}", "multibody", p, {"period": (D.mb_exact(p)["period"], 5e-4)})
check("C1", "combustion", D.defaults("combustion"), {"Tad": (2225.5, 1e-3), "SL": (0.38, 0.1)})
p = D.defaults("battery")
p["C_rate"] = 0.05
from solverstudio.modules.systems import battmo_jl  # noqa: E402
if battmo_jl.available():
    check("B1", "battery", p, {"capacity_Ah": (5.0, 0.03)}, allowed=("verified",))
else:
    print("B1 note: BattMo is not installed - PyBaMM's DFN alone, the study says 'not cross-checked'")
    check("B1", "battery", p, {"capacity_Ah": (5.0, 0.03)}, allowed=("single",))
p = D.defaults("optimise")
ex = D.opt_exact(p)
check("X1", "optimise", p, {"area": (ex["area"], 1e-3), "h": (ex["h"], 1e-3)})
# ---- magnetics: GetDP vs FEniCSx vs the exact thick-solenoid on-axis field
p = D.defaults("magnetics")
ex = D.mag_exact(p)
check("M1 coil r 20-30 mm, h 40 mm, 1000 A-turns", "magnetics", p, {"B0": (ex["B0"], 0.01), "Bz": (ex["Bz"], 0.01)})
p = D.defaults("magnetics")
p.update({"r1_mm": 10.0, "r2_mm": 11.0, "h_mm": 200.0, "z_probe_mm": 100.0})
ex = D.mag_exact(p)
check("M2 thin long solenoid (end field = half)", "magnetics", p, {"B0": (ex["B0"], 0.01), "Bz": (ex["Bz"], 0.01)})
p = D.defaults("magnetics")
p.update({"core_r_mm": 15.0, "core_h_mm": 60.0})
check("M3 iron core mu_r 1000 (solvers only)", "magnetics", p, {})
# ---- radiation: OpenMC vs Geant4 vs exp(-mu t) with NIST mu/rho(Fe, 1 MeV) = 5.995e-2 cm2/g
p = D.defaults("radiation")
check("G1 1 MeV photons, 5 cm iron", "radiation", p, {"uncollided": (D.rad_exact(p)["uncollided"], 0.03)})
p = D.defaults("radiation")
p.update({"material": "water", "thickness_cm": 20.0})
check("G2 1 MeV photons, 20 cm water", "radiation", p, {"uncollided": (D.rad_exact(p)["uncollided"], 0.03)})
# ---- antenna: NEC-2 vs Meep; a fat half-wave dipole resonates at L / lambda = 0.44 .. 0.49
p = D.defaults("antenna")
lam_ref = 299.792458 / p["L_m"] * 0.465          # MHz at L / lambda = 0.465 (+- 5.5 %)
check("A1 dipole 0.5 m, radius 10 mm", "antenna", p, {"f_res": (lam_ref, 0.055)})
print("ALL PASS" if ok else "SOME FAIL")
sys.exit(0 if ok else 1)
