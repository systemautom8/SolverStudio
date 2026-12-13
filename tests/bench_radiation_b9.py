"""Radiation shielding B9 benchmarks: neutrons, slabs of several layers, a point source.

The two codes: Geant4 and OpenMC (WSL) - or, with the Windows solver pack (C1, always with SOLVERSTUDIO_NO_WSL=1),
Geant4 and SolverStudio's own photon Monte Carlo for gamma rays. OpenMC exists for Linux only: without WSL the checks
of OpenMC itself (N1a-N4a, L2a) are skipped (said so), and a neutron study runs on Geant4 alone - then "d" / "c"
check that it is honestly 'not cross-checked' (never VERIFIED) and says that OpenMC needs WSL, while every exact answer
(Sigma_t of ENDF/B-VIII.0 and G4NDL, read natively) and Geant4's own checks run as before.

Exact and published references (quoted with their URLs in docs/research_closeout_em_radiation.md, "B9 implementation"):
N1-N4  14.1 MeV neutron pencil beam on 20 cm water, 20 cm polyethylene, 10 cm iron, 10 cm lead.
       Exact uncollided transmission T = exp(-Sigma_t x) (ANL-6000 eq. 3.26), Sigma_t from the ENDF/B-VIII.0 data
       OpenMC loads (radiation/xs_lib.py: every non-redundant reaction at 294 K, OpenMC's atom densities).
       a  OpenMC's uncollided transmission (1e6 histories) = exact, within 3 sigma + 0.1 %
       b  Geant4 (HP neutrons on G4NDL 4.7.1 = JEFF-3.3), 1e6 histories each stopped at its first collision:
          = exp(-Sigma_G4NDL x), Sigma_G4NDL read from the G4NDL files, within 3 sigma + 0.1 % (Geant4 uses the
          data as read)
       c  Geant4 vs the ENDF/B-VIII.0 exact answer: within the measured library difference |exp(-dSigma x) - 1|
          + 3 sigma + 0.1 % (printed)
       d  the study (OpenMC + Geant4, every output) VERIFIED; the totals (all neutrons > 1 eV) agree within
          RAD_N_TOTAL_TOL
       JENDL-5 Sigma_t at 14 MeV is printed beside them as an independent evaluation (information).
L1     1 MeV gamma beam through 2 cm iron + 1 cm lead + 5 cm water: exact exp(-sum mu_i t_i) (BYU slides, research 2c)
       a  with mu of the photo-atomic data both codes load (ENDF/B-VIII.0), each code within 3 sigma + 0.1 %
       b  with NIST mu/rho (the study's reference column), within 3 % (+ 3 sigma) as the one-layer benchmarks G1-G2
       c  the study VERIFIED
L3     2 MeV gamma beam through 5 cm lead (pair production): OpenMC turns each positron into two 0.511 MeV photons
       where it is born (local deposition); Geant4 now does the same (the positron starts at rest and annihilates)
       a  the totals agree within 3 sigma + 0.5 % (before the fix Geant4 lost the annihilation photons: -2.8 %)
       b  both uncollided = exact with NIST mu (3 % + 3 sigma);  c  the study VERIFIED
L2     14.1 MeV neutron beam through 10 cm polyethylene + 5 cm iron + 5 cm lead: exact exp(-sum Sigma_i t_i)
       a  OpenMC (1e6 histories) = exact with ENDF/B-VIII.0, 3 sigma + 0.1 %
       b  Geant4 (1e6 histories stopped at the first collision) = exact with G4NDL, 3 sigma + 0.1 %
       c  the study VERIFIED
P1-P3  1 MeV isotropic gamma point source in water, iron, lead (out to 10 mean free paths):
       a  uncollided flux (photons still at 1 MeV) in the shells at 1, 2, 4 mfp = S exp(-mu r) / (4 pi r^2)
          averaged over the shell (mu without coherent scattering, ENDF/B-VIII.0), both codes, within 3 sigma + 0.5 %
       b  the study VERIFIED at 4 mfp (uncollided, total flux and exposure buildup of the two codes agree)
       c  exposure buildup factor (response E mu_en/rho of air, NIST) at 1, 2, 4, 7, 10 mfp vs NUREG/CR-5740
          Table 3, both codes, within 3 sigma + the larger of 5 % and the spread between NUREG/CR-5740 and the
          Goldstein-Wilkins (1954) set where both give the point
    python tests/bench_radiation_b9.py [n1 n2 ... l1 l2 p1 ...]      (B9_QUICK=1: fewer histories, a smoke run)
"""
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

from solverstudio.modules.systems import domains as D  # noqa: E402

QUICK = os.environ.get("B9_QUICK", "0") == "1"
ok = True


def check(name, good, text=""):
    global ok
    ok &= bool(good)
    print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)


def within(v, ref, sd, rel_extra):
    """|v - ref| <= 3 sd + rel_extra |ref|."""
    return abs(v - ref) <= 3.0 * sd + rel_extra * abs(ref)


def study(p):
    t0 = time.time()
    st, res, rows = D.run("radiation", p)
    for r in res:
        if "error" in r:
            print("   ERROR", r["name"], r["error"][:400])
    for lab, vals, sp, tol, ex in rows:
        print(f"   {lab}: {['-' if v is None else f'{v:.6g}' for v in vals]} spread "
              f"{'-' if sp is None else f'{sp * 100:.3g} %'} tol {'-' if not tol else f'{tol * 100:.3g} %'} "
              f"ref {'-' if ex is None else f'{ex:.6g}'}")
    print(f"   status {st} ({time.time() - t0:.0f} s)")
    return st, res, rows


OMC = D.rad_openmc_available()          # OpenMC (Linux only) can run: the WSL solver distro is there
SKIPS = []


def skip(name, why):
    SKIPS.append(name)
    print(f"{name}: SKIP - {why}", flush=True)


def g4_uncollided(p, n):
    """Geant4's uncollided transmission from n histories, each stopped at its first interaction (the Windows solver
    pack's Geant4 when it has one, else WSL's)."""
    job = D._rad_job(p)
    job.update(particles=int(n), uncollided_only=True, tracks=0)
    d = D._solver_job("geant4", D.RAD_PY, os.path.join("radiation", "geant4_slab.py"), job, "geant4_unc")
    return d["uncollided"], d["uncollided_sd"], d.get("timing_s", {})


def omc_uncollided(p, n):
    """OpenMC's uncollided transmission from a full run of n histories (OpenMC is fast enough to run them all)."""
    job = D._rad_job(p)
    job.update(particles=int(n), tracks=0)
    t0 = time.time()
    d = D._wsl_job(D.RAD_PY, os.path.join("radiation", "openmc_slab.py"), job, "openmc_unc")
    return d["uncollided"], d["uncollided_sd"], time.time() - t0


def single_ok(st, p):
    """Without OpenMC a neutron study runs on Geant4 alone: it must say 'single' (not cross-checked), with the note."""
    return st == "single" and "only under WSL" in D.rad_without_wsl_note(p)


def neutron_case(tag, mat, x):
    p = D.defaults("radiation")
    p.update(ptype="neutron", n_energy_MeV=14.1, material=mat, thickness_cm=x, n_layers=1,
             n_particles=10000 if QUICK else 50000)
    xs = D.rad_xs("neutron", 14.1, [mat])[mat]
    s_e, s_g = xs["endf"], xs["g4ndl"]
    T_e, T_g = math.exp(-s_e * x), math.exp(-s_g * x)
    lib = abs(T_g / T_e - 1.0)
    jendl = D.JENDL5_SIGMA_T_14MEV.get(mat)
    print(f"{tag} {x:g} cm {mat}, 14.1 MeV neutrons: Sigma_t ENDF/B-VIII.0 {s_e:.6f} /cm, G4NDL 4.7.1 {s_g:.6f} /cm "
          f"({100 * (s_g / s_e - 1):+.3f} %); JENDL-5 at 14.0 MeV {jendl} /cm (information, "
          f"{100 * (jendl / s_e - 1):+.2f} %); exact T ENDF {T_e:.6f}, G4NDL {T_g:.6f}; library difference in T "
          f"{100 * lib:.3f} %", flush=True)
    st, res, rows = study(p)
    by = {r["name"].split(" (")[0]: r for r in res if "error" not in r}
    n_unc = 50000 if QUICK else 1000000
    if OMC:
        o, osd, ot = omc_uncollided(p, n_unc)
        check(f"{tag}a OpenMC uncollided ({n_unc:,} histories) = exp(-Sigma_t x) (ENDF/B-VIII.0), 3 sigma + 0.1 %",
              within(o, T_e, osd, 1e-3), f"{o:.6f} +- {osd:.6f} vs {T_e:.6f} ({100 * (o / T_e - 1):+.3f} %), {ot:.0f} s")
    else:
        skip(f"{tag}a OpenMC uncollided", "OpenMC exists for Linux only and WSL is not available")
    u, usd, tim = g4_uncollided(p, n_unc)
    check(f"{tag}b Geant4 uncollided ({n_unc:,} histories) = exp(-Sigma_G4NDL x), 3 sigma + 0.1 %",
          within(u, T_g, usd, 1e-3),
          f"{u:.6f} +- {usd:.6f} vs {T_g:.6f} ({100 * (u / T_g - 1):+.3f} %), {tim.get('transport', 0):.0f} s")
    check(f"{tag}c Geant4 vs the ENDF/B-VIII.0 exact answer within the library difference {100 * lib:.3f} % "
          "+ 3 sigma + 0.1 %", within(u, T_e, usd, lib + 1e-3),
          f"{u:.6f} vs {T_e:.6f} ({100 * (u / T_e - 1):+.3f} %)")
    tot = {k: r["total"] for k, r in by.items()}
    if OMC:
        check(f"{tag}d study VERIFIED (OpenMC + Geant4; totals > 1 eV within {100 * D.RAD_N_TOTAL_TOL:g} %)",
              st == "verified", f"{st}; totals {tot}")
    else:
        check(f"{tag}d without WSL: Geant4 alone, the study is 'not cross-checked' (never VERIFIED) and says that "
              "OpenMC needs WSL", single_ok(st, p) and list(by) == ["Geant4"], f"{st}; codes {list(by)}; totals {tot}")


def main(sel):
    t_all = time.time()
    if any(s.startswith("n") for s in sel):
        for tag, mat, x in (("N1", "water", 20.0), ("N2", "polyethylene", 20.0), ("N3", "iron", 10.0),
                            ("N4", "lead", 10.0)):
            if tag.lower() in sel:
                neutron_case(tag, mat, x)
    if "l1" in sel:
        p = D.defaults("radiation")
        p.update(ptype="gamma", energy_MeV=1.0, n_layers=3, material="iron", thickness_cm=2.0, material2="lead",
                 thickness2_cm=1.0, material3="water", thickness3_cm=5.0, particles=40000 if QUICK else 400000)
        lay = D.rad_layers(p)
        ex = D.rad_exact(p)["uncollided"]
        mu = {m: D.NIST_MU[m][1.0] * D.RAD_MATERIALS[m][1] for m, _ in lay}
        # the same with the photo-atomic data both codes load (ENDF/B-VIII.0 = EPICS2014, mu with coherent
        # scattering: the tally's uncollided photon has not even been turned)
        xs = D.rad_xs("photon", 1.0, [m for m, _ in lay])
        ex_e = math.exp(-sum(xs[m]["endf"] * t for m, t in lay))
        print("L1 1 MeV gammas, 2 cm iron + 1 cm lead + 5 cm water: exact exp(-sum mu_i t_i) with NIST mu = exp(-(" +
              " + ".join(f"{mu[m]:.5f} x {t:g}" for m, t in lay) + f")) = {ex:.6f}; with the codes' ENDF/B-VIII.0 mu "
              "exp(-(" + " + ".join(f"{xs[m]['endf']:.5f} x {t:g}" for m, t in lay) + f")) = {ex_e:.6f} "
              f"({100 * (ex_e / ex - 1):+.2f} %)", flush=True)
        st, res, rows = study(p)
        good = [r for r in res if "error" not in r]
        for r in good:
            nm = r["name"].split(" (")[0]
            check(f"L1a {nm} uncollided = exp(-sum mu_i t_i) with the codes' own data (ENDF/B-VIII.0), 3 sigma + 0.1 %",
                  within(r["uncollided"], ex_e, r["_sd"]["uncollided"], 1e-3),
                  f"{r['uncollided']:.6f} +- {r['_sd']['uncollided']:.6f} vs {ex_e:.6f} "
                  f"({100 * (r['uncollided'] / ex_e - 1):+.3f} %)")
            check(f"L1b {nm} uncollided = exact with NIST mu (the study's reference), 3 % as G1-G2",
                  within(r["uncollided"], ex, r["_sd"]["uncollided"], 0.03),
                  f"{r['uncollided']:.6f} vs {ex:.6f} ({100 * (r['uncollided'] / ex - 1):+.3f} %)")
        check("L1c study VERIFIED", st == "verified" and len(good) == 2, st)
    if "l3" in sel:
        p = D.defaults("radiation")
        p.update(ptype="gamma", energy_MeV=2.0, n_layers=1, material="lead", thickness_cm=5.0,
                 particles=40000 if QUICK else 300000)
        ex = D.rad_exact(p)["uncollided"]
        print(f"L3 2 MeV gammas, 5 cm lead (pair production: OpenMC's local deposition turns every positron into two "
              f"0.511 MeV photons where it is born; Geant4 now does the same): exact uncollided "
              f"exp(-{D.NIST_MU['lead'][2.0]} x 11.35 x 5) = {ex:.6f}", flush=True)
        st, res, rows = study(p)
        by = {r["name"].split(" (")[0]: r for r in res if "error" not in r}
        g4 = by.get("Geant4")
        om_nm = next((k for k in by if k != "Geant4"), None)          # OpenMC 0.15 (WSL) or SolverStudio MC (pack)
        om = by.get(om_nm) if om_nm else None
        if om and g4:
            sd = math.hypot(om["_sd"]["total"], g4["_sd"]["total"])
            check(f"L3a totals (with the annihilation photons) agree, {om_nm} vs Geant4, 3 sigma + 0.5 %",
                  abs(g4["total"] - om["total"]) <= 3 * sd + 0.005 * om["total"],
                  f"{om_nm} {om['total']:.5f}, Geant4 {g4['total']:.5f} ({100 * (g4['total'] / om['total'] - 1):+.2f} %, "
                  f"sigma {100 * sd / om['total']:.2f} %)")
            for nm, r in ((om_nm, om), ("Geant4", g4)):
                check(f"L3b {nm} uncollided = exact with NIST mu, 3 % + 3 sigma",
                      within(r["uncollided"], ex, r["_sd"]["uncollided"], 0.03),
                      f"{r['uncollided']:.6f} vs {ex:.6f} ({100 * (r['uncollided'] / ex - 1):+.2f} %)")
        check("L3c study VERIFIED", st == "verified" and om is not None and g4 is not None, st)
    if "l2" in sel:
        p = D.defaults("radiation")
        p.update(ptype="neutron", n_energy_MeV=14.1, n_layers=3, material="polyethylene", thickness_cm=10.0,
                 material2="iron", thickness2_cm=5.0, material3="lead", thickness3_cm=5.0,
                 n_particles=10000 if QUICK else 50000)
        ex = D.rad_exact(p)["uncollided"]
        xs = D.rad_xs("neutron", 14.1, ["polyethylene", "iron", "lead"])
        print("L2 14.1 MeV neutrons, 10 cm polyethylene + 5 cm iron + 5 cm lead: exact exp(-sum Sigma_i t_i) = "
              f"exp(-({xs['polyethylene']['endf']:.6f} x 10 + {xs['iron']['endf']:.6f} x 5 + "
              f"{xs['lead']['endf']:.6f} x 5)) = {ex:.6f}; Geant4's library: "
              f"{math.exp(-(xs['polyethylene']['g4ndl'] * 10 + xs['iron']['g4ndl'] * 5 + xs['lead']['g4ndl'] * 5)):.6f}",
              flush=True)
        ex_g = math.exp(-(xs['polyethylene']['g4ndl'] * 10 + xs['iron']['g4ndl'] * 5 + xs['lead']['g4ndl'] * 5))
        st, res, rows = study(p)
        n_unc = 50000 if QUICK else 1000000
        if OMC:
            o, osd, ot = omc_uncollided(p, n_unc)
            check(f"L2a OpenMC uncollided ({n_unc:,} histories) = exact (ENDF/B-VIII.0), 3 sigma + 0.1 %",
                  within(o, ex, osd, 1e-3), f"{o:.6f} +- {osd:.6f} vs {ex:.6f} ({100 * (o / ex - 1):+.3f} %), {ot:.0f} s")
        else:
            skip("L2a OpenMC uncollided", "OpenMC exists for Linux only and WSL is not available")
        u, usd, tim = g4_uncollided(p, n_unc)
        check(f"L2b Geant4 uncollided ({n_unc:,} histories, stopped at the first collision) = exp(-sum Sigma_G4NDL t), "
              "3 sigma + 0.1 %", within(u, ex_g, usd, 1e-3),
              f"{u:.6f} +- {usd:.6f} vs {ex_g:.6f} ({100 * (u / ex_g - 1):+.3f} %), {tim.get('transport', 0):.0f} s")
        if OMC:
            check("L2c study VERIFIED", st == "verified", st)
        else:
            check("L2c without WSL: Geant4 alone, 'not cross-checked' (never VERIFIED), says that OpenMC needs WSL",
                  single_ok(st, p), st)
    for tag, mat in (("P1", "water"), ("P2", "iron"), ("P3", "lead")):
        if tag.lower() not in sel:
            continue
        p = D.defaults("radiation")
        # the study at 4 mfp, its shells reaching 11 mfp (one run per code gives the verdict and the profile)
        p.update(ptype="gamma", source="point", material=mat, r_mfp=4.0, _profile_mfp=11.0,
                 particles=50000 if QUICK else 1000000)
        mu = D.rad_mu_point(p)
        print(f"{tag} 1 MeV point source in {mat}: mu without coherent scattering (ENDF/B-VIII.0) {mu:.6f} /cm, mean "
              f"free path {1 / mu:.4f} cm; NUREG/CR-5740 Table 1a mu/rho {D.NUREG_MU_NC_1MEV[mat]} cm2/g -> "
              f"{D.NUREG_MU_NC_1MEV[mat] * D.RAD_MATERIALS[mat][1]:.6f} /cm "
              f"({100 * (D.NUREG_MU_NC_1MEV[mat] * D.RAD_MATERIALS[mat][1] / mu - 1):+.2f} %, information)",
              flush=True)
        st, res, rows = study(p)
        check(f"{tag}b study VERIFIED at 4 mfp", st == "verified", st)
        good = [r for r in res if "error" not in r]
        check(f"{tag} both codes ran", len(good) == 2, str([r["name"] for r in good]))
        for r in good:
            pr = r["_profile"]
            nm = r["name"].split(" (")[0]
            ex = np.asarray(pr["exact_unc"])
            for n in (1, 2, 4):
                j = 10 * n
                check(f"{tag}a {nm} uncollided flux at {n} mfp = exact, 3 sigma + 0.5 %",
                      within(pr["full"][j], ex[j], pr["full_sd"][j], 5e-3),
                      f"{pr['full'][j]:.5e} +- {pr['full_sd'][j]:.2e} vs {ex[j]:.5e} "
                      f"({100 * (pr['full'][j] / ex[j] - 1):+.2f} %)")
            for n in (1.0, 2.0, 4.0, 7.0, 10.0):
                j = int(round(10 * n))
                B, Bsd = pr["B_exp"][j], pr["B_exp_sd"][j]
                ref = D.NUREG_B_1MEV[mat][n]
                gw = D.GW_B_1MEV[mat].get(n)
                spread = abs(gw / ref - 1.0) if gw else 0.0
                tol = max(0.05, spread)
                check(f"{tag}c {nm} exposure buildup at {n:g} mfp vs NUREG/CR-5740 {ref:g} (tol {100 * tol:.1f} % "
                      "+ 3 sigma)", within(B, ref, Bsd, tol),
                      f"B = {B:.4g} +- {Bsd:.2g} ({100 * (B / ref - 1):+.2f} %)"
                      + (f"; Goldstein-Wilkins 1954: {gw:g}" if gw else ""))
    print(f"total {time.time() - t_all:.0f} s")
    if SKIPS:
        print(f"not run here (OpenMC needs WSL): {', '.join(SKIPS)}")
    print("ALL PASS" if ok else "SOME FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    args = [a.lower() for a in sys.argv[1:]]
    main(args or ["n1", "n2", "n3", "n4", "l1", "l3", "l2", "p1", "p2", "p3"])
