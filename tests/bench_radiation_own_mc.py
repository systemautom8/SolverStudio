"""SolverStudio's own photon Monte Carlo (radiation/own_mc.py) and the Windows-native nuclear data reading (radiation/
endf_data.py, xs_native.py) - the parts of the radiation study that replace OpenMC on a PC without WSL (C1).

  X1  ENDF/B-VIII.0 read natively (h5py, no OpenMC) = OpenMC's own Python API (radiation/xs_lib.py in WSL, run
      2026-12-11; the values are the B9-3 / B9-4 tables of docs/research_closeout_em_radiation.md): Sigma_t at 14.1 MeV
      of water, polyethylene, iron, lead; mu with and without coherent scattering at 0.1 and 1 MeV of every shield
      material - relative difference below 1e-12
  X2  G4NDL 4.7.1 Sigma_t at 14.1 MeV read with the Windows solver pack's Geant4 (xs_native.py) = the WSL reading
      (below 1e-12)
  S1  Klein-Nishina sampling (Kahn's rejection method) against the exact distribution, k = E / m_e c^2 = 0.02, 0.2, 2,
      20: chi-square per bin below 1.5 (2e6 samples, 40 bins)
  S2  the incoherent scattering function's variable: pi r_e^2 integral of eps^2 (eps + 1/eps - 1 + mu^2) S(x) dmu with
      x = (E/hc) sqrt((1 - mu) / 2) [1/A] reproduces the file's incoherent cross section (H, O, Fe, Pb at 0.1, 1 MeV)
      within 0.5 % - so the momentum transfer the sampler uses is the file's
  S3  the same for coherent scattering: pi r_e^2 integral of (1 + mu^2) |F(x) + f' + i f''|^2 dmu (the file's form
      factor and anomalous scattering factors) = the file's coherent cross section within 1 % at 1 and 2 MeV; the
      sampled angles use F^2 alone (anomalous scattering ignored, as OpenMC does) - the difference is printed
  S4  sampled coherent and incoherent cosines against those distributions (lead 0.1 / 1 MeV, oxygen 1 MeV): chi-square
      per bin below 1.5
  S5  relaxation: K-shell x-rays per lead K vacancy = the sum of the file's K radiative transition probabilities
      (4 sigma)
  M1  1 MeV pencil beam through 5 cm iron: uncollided = exp(-mu t) of the same data, 3 sigma + 0.1 %
  M2  1 MeV point source in water: uncollided flux in the shells at 1, 2, 4 mfp = the exact shell average, 3 sigma +
      0.5 %; exposure buildup at 1, 2, 4 mfp vs NUREG/CR-5740 Table 3 within 3 sigma + 5 %
  M3  the same answer on 1 and on 4 threads (bit for bit: each history has its own random-number stream)
    python tests/bench_radiation_own_mc.py
"""
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from scipy import integrate  # noqa: E402

from solverstudio.modules.radiation import endf_data as ED, own_mc as M  # noqa: E402
from solverstudio.modules.systems import domains as D  # noqa: E402

ok = True
R_E = 2.8179403205e-13            # classical electron radius (cm), CODATA 2022 (NIST: 2.817 940 3205 x 10^-15 m)
PI_RE2_B = math.pi * R_E ** 2 / 1e-24        # pi r_e^2 in barn
# OpenMC 0.15.3 Python API (radiation/xs_lib.py in WSL, 2026-12-11): ENDF/B-VIII.0 Sigma_t (1/cm) at 14.1 MeV and
# G4NDL 4.7.1 Sigma_t; mu and mu without coherent scattering (1/cm) at 1 MeV and 0.1 MeV
REF_N14 = {"water": (0.09889241003969955, 0.098905471428639), "polyethylene": (0.1073374952598681, 0.10735757209195695),
           "iron": (0.2186372385918987, 0.21958815934816142), "lead": (0.1762529278078157, 0.17571558925721548)}
REF_G1 = {"water": (0.0706366654615049, 0.07058019071044616), "polyethylene": (0.06748448431644628, 0.06745341712876406),
          "iron": (0.47141857743759363, 0.46799467299495706), "lead": (0.8030979726969084, 0.7715412971626551),
          "aluminium": (0.16571746283226238, 0.1653285445114858)}
REF_G01 = {"water": (0.17063692804789324, 0.1652894996349059), "polyethylene": (0.15987492959147306, 0.15686376565614052),
           "iron": (2.936900701111636, 2.6321444212558087), "lead": (62.987889339373574, 60.80104376749693),
           "aluminium": (0.46042540915432073, 0.4243413498709734)}


def check(name, good, text=""):
    global ok
    ok &= bool(good)
    print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)


def main():
    t_all = time.time()
    path = ED.default_library()
    if not path:
        print("SKIPPED: the Windows solver pack's ENDF/B-VIII.0 data (nucdata) is not installed")
        print("ALL PASS")
        return 0
    lib = ED.Library(path)
    # ---------------------------------------------------------------- X1
    worst = 0.0
    for m, (st, _g) in REF_N14.items():
        v, _rows = lib.neutron_sigma_t(D.RAD_MATERIALS[m][0], D.RAD_MATERIALS[m][1], 14.1e6)
        worst = max(worst, abs(v / st - 1))
    for E, ref in ((1.0e6, REF_G1), (0.1e6, REF_G01)):
        for m, (mu_r, nc_r) in ref.items():
            mu, nc, _p, _r = lib.photon_mu(D.RAD_MATERIALS[m][0], D.RAD_MATERIALS[m][1], E)
            worst = max(worst, abs(mu / mu_r - 1), abs(nc / nc_r - 1))
    check("X1 ENDF/B-VIII.0 read natively = OpenMC's Python API (neutron Sigma_t 14.1 MeV, photon mu 0.1 / 1 MeV)",
          worst < 1e-12, f"largest relative difference {worst:.1e} over 4 + 2 x 2 x 5 values")
    # ---------------------------------------------------------------- X2
    from solverstudio.core import native
    if native.has("geant4"):
        xs = D.rad_xs("neutron", 14.1, list(REF_N14))
        w2 = max(abs(xs[m]["g4ndl"] / g - 1) for m, (_s, g) in REF_N14.items())
        w3 = max(abs(xs[m]["endf"] / s - 1) for m, (s, _g) in REF_N14.items())
        check("X2 G4NDL 4.7.1 Sigma_t at 14.1 MeV with the pack's Geant4 = the WSL reading; ENDF via rad_xs too",
              w2 < 1e-12 and w3 < 1e-12, f"largest relative difference G4NDL {w2:.1e}, ENDF {w3:.1e}")
    else:
        print("X2: the Windows solver pack has no Geant4 - not checked here")
    # ---------------------------------------------------------------- S1 Klein-Nishina
    nb = 40
    edges = np.linspace(-1, 1, nb + 1)
    for k in (0.02, 0.2, 2.0, 20.0):
        h = M._kn_histogram(k, 2_000_000, nb, 11)

        def pdf(mu, k=k):
            eps = 1.0 / (1.0 + k * (1.0 - mu))
            return eps * eps * (eps + 1.0 / eps - 1.0 + mu * mu)
        tot = integrate.quad(pdf, -1, 1)[0]
        exp = np.array([integrate.quad(pdf, a, b)[0] for a, b in zip(edges[:-1], edges[1:])]) / tot * h.sum()
        chi = float(np.sum((h - exp) ** 2 / exp) / nb)
        check(f"S1 Klein-Nishina sampling at k = {k:g} against the exact distribution", chi < 1.5,
              f"chi-square per bin {chi:.2f} (2e6 samples)")
    # ---------------------------------------------------------------- S2 / S3 / S4
    import h5py
    for sym in ("H", "O", "Fe", "Pb"):
        with h5py.File(lib.path(sym, "photon"), "r") as f:
            g = f[sym]
            Eg = g["energy"][()]
            sf = g["incoherent"]["scattering_factor"][()]
            ff = g["coherent"]["scattering_factor"][()]
            for E in (1e5, 1e6):
                k = E / M.ME_C2
                xb = E / M.HC

                def f_inc(mu):
                    eps = 1.0 / (1.0 + k * (1.0 - mu))
                    x = xb * math.sqrt(max(0.5 * (1.0 - mu), 0.0))
                    return eps * eps * (eps + 1.0 / eps - 1.0 + mu * mu) * np.interp(x, sf[0], sf[1])
                s_int = PI_RE2_B * integrate.quad(f_inc, -1, 1, limit=400, points=[0.9, 0.99, 0.999])[0]
                s_tab = ED._loglog(Eg, g["incoherent"]["xs"][()], E)
                check(f"S2 {sym} {E / 1e6:g} MeV: integral of Klein-Nishina x S(x) = the file's incoherent "
                      "cross section (0.5 %)", abs(s_int / s_tab - 1) < 0.005,
                      f"{s_int:.6g} vs {s_tab:.6g} b ({100 * (s_int / s_tab - 1):+.3f} %)")
            ar, ai = g["coherent"]["anomalous_real"][()], g["coherent"]["anomalous_imag"][()]
            for E in (1e6, 2e6):
                xb = E / M.HC
                f1, f2 = float(np.interp(E, ar[0], ar[1])), float(np.interp(E, ai[0], ai[1]))

                def g_coh(x, a=0.0, b=0.0):       # in the variable x: mu = 1 - 2 x^2 / xbar^2
                    mu = 1.0 - 2.0 * x * x / (xb * xb)
                    F = np.interp(x, ff[0], ff[1])
                    return (1.0 + mu * mu) * ((F + a) ** 2 + b * b) * 4.0 * x / (xb * xb)
                pts = [q for q in (0.01, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 40) if q < xb]
                c_ff = PI_RE2_B * integrate.quad(g_coh, 0.0, xb, limit=1000, points=pts)[0]
                c_int = PI_RE2_B * integrate.quad(lambda x_: g_coh(x_, f1, f2), 0.0, xb, limit=1000, points=pts)[0]
                c_tab = ED._loglog(Eg, g["coherent"]["xs"][()], E)
                check(f"S3 {sym} {E / 1e6:g} MeV: integral of (1 + mu^2) |F(x) + f' + i f''|^2 = the file's coherent "
                      "cross section (1 %)", abs(c_int / c_tab - 1) < 0.01,
                      f"{c_int:.6g} vs {c_tab:.6g} b ({100 * (c_int / c_tab - 1):+.2f} %); with F^2 alone (the "
                      f"angular distribution sampled, anomalous scattering ignored as in OpenMC) "
                      f"{100 * (c_ff / c_tab - 1):+.2f} %")
    tb = M.Tables(lib, [({"Pb": 1.0}, 11.35), ({"O": 1.0}, 1.0)])
    for sym, E in (("Pb", 1e5), ("Pb", 1e6), ("O", 1e6)):
        e = tb.syms.index(sym)
        with h5py.File(lib.path(sym, "photon"), "r") as f:
            sf = f[sym]["incoherent"]["scattering_factor"][()]
            ff = f[sym]["coherent"]["scattering_factor"][()]
        k, xb = E / M.ME_C2, E / M.HC
        for kind, name in ((1, "incoherent"), (0, "coherent")):
            mus = M._mu_samples(kind, e, E, 1_000_000, 5, tb.ff_off, tb.ff_x2, tb.ff_a, tb.sf_off, tb.sf_x, tb.sf_s)
            xs_ = xb * np.sqrt(np.maximum(0.5 * (1.0 - mus), 0.0))           # momentum transfer of every sample

            def pdf_x(x, kind=kind):                  # density in x (mu = 1 - 2 x^2 / xbar^2, |dmu/dx| = 4 x / xbar^2)
                mu = 1.0 - 2.0 * x * x / (xb * xb)
                jac = 4.0 * x / (xb * xb)
                if kind == 1:
                    eps = 1.0 / (1.0 + k * (1.0 - mu))
                    return eps * eps * (eps + 1.0 / eps - 1.0 + mu * mu) * np.interp(x, sf[0], sf[1]) * jac
                return (1.0 + mu * mu) * np.interp(x, ff[0], ff[1]) ** 2 * jac
            hi = float(np.quantile(xs_, 0.999))     # 40 bins in x up to where 99.9 % of the samples lie
            ed = np.linspace(0.0, hi, nb + 1)
            h = np.histogram(xs_, ed)[0].astype(float)
            pts = [q for q in (0.01, 0.05, 0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 40) if q < xb]
            tot = integrate.quad(pdf_x, 0.0, xb, limit=1000, points=pts)[0]
            exp = np.array([integrate.quad(pdf_x, a, b, limit=200)[0] for a, b in zip(ed[:-1], ed[1:])]) / tot
            exp *= len(xs_)
            m_ = exp > 5
            chi = float(np.sum((h[m_] - exp[m_]) ** 2 / exp[m_]) / max(m_.sum(), 1))
            check(f"S4 {name} angle sampling, {sym} {E / 1e6:g} MeV, against its distribution (in x = sin(theta/2) "
                  "/ lambda)", chi < 1.5, f"chi-square per bin {chi:.2f} over {int(m_.sum())} bins (1e6 samples), "
                                          f"x up to {hi:.3g} / A")
    # ---------------------------------------------------------------- S5 relaxation
    e = tb.syms.index("Pb")
    kid = int(tb.sub_off[e])                       # the first subshell of lead is K
    a, b = tb.t_off[kid], tb.t_off[kid + 1]
    rad = tb.t_ter[a:b] == -2
    p_k = float(np.sum(np.diff(np.r_[0.0, tb.t_cdf[a:b]])[rad]))
    n = 400000
    ph = M._relax_spectrum(kid, n, 3, 1e4, tb.s_bind, tb.t_off, tb.t_sec, tb.t_ter, tb.t_E, tb.t_cdf)
    nk = int(np.sum(ph > 60e3))
    sd = math.sqrt(n * p_k * (1 - p_k))
    check("S5 lead K vacancy: K x-rays per vacancy = the file's K radiative probabilities", abs(nk - n * p_k) <= 4 * sd,
          f"{nk / n:.5f} vs {p_k:.5f} (sigma {sd / n:.5f}); L x-rays above 10 keV per K vacancy {np.sum((ph >= 1e4) & (ph < 20e3)) / n:.4f}")
    # ---------------------------------------------------------------- M1 beam, M3 threads
    p = D.defaults("radiation")
    job = dict(D._rad_job(p), particles=1_000_000, threads=4, tracks=0, cross_sections_native=path)
    t0 = time.time()
    r4 = M.run(job)
    mu = lib.photon_mu({"Fe": 1.0}, 7.874, 1e6)[0]
    ex = math.exp(-mu * 5.0)
    check("M1 1 MeV beam, 5 cm iron: uncollided = exp(-mu t) of ENDF/B-VIII.0, 3 sigma + 0.1 %",
          abs(r4["uncollided"] - ex) <= 3 * r4["uncollided_sd"] + 1e-3 * ex,
          f"{r4['uncollided']:.6f} +- {r4['uncollided_sd']:.6f} vs {ex:.6f} ({100 * (r4['uncollided'] / ex - 1):+.3f} %), "
          f"total {r4['uncollided'] + r4['scattered']:.5f}, path {r4['path_cm']:.5f} cm, {time.time() - t0:.0f} s")
    small = dict(job, particles=40000)
    a4 = M.run(dict(small, threads=4))
    a1 = M.run(dict(small, threads=1))
    same = all(a4[k] == a1[k] for k in ("uncollided", "scattered", "path_cm")) and a4["map"]["mean"] == a1["map"]["mean"]
    check("M3 the same answer on 1 and 4 threads, bit for bit", same,
          f"uncollided {a1['uncollided']} / {a4['uncollided']}, path {a1['path_cm']} / {a4['path_cm']}")
    # ---------------------------------------------------------------- M2 point source
    pp = D.defaults("radiation")
    pp.update(ptype="gamma", source="point", material="water", r_mfp=4.0, _profile_mfp=5.0, particles=1_000_000)
    jp = dict(D._rad_point_job(pp), threads=4, cross_sections_native=path)
    t0 = time.time()
    rp = M.run(jp)
    exs = D.rad_point_exact_shells(rp["edges_cm"], jp["mu_nc"])
    for n_ in (1, 2, 4):
        j = 10 * n_
        f_, s_ = rp["full"][j], rp["full_sd"][j]
        check(f"M2 water point source: uncollided flux at {n_} mfp = exact shell average, 3 sigma + 0.5 %",
              abs(f_ - exs[j]) <= 3 * s_ + 5e-3 * exs[j], f"{f_:.5e} +- {s_:.1e} vs {exs[j]:.5e} ({100 * (f_ / exs[j] - 1):+.2f} %)")
        B = rp["expo"][j] / (exs[j] * rp["R_E0"])
        Bs = rp["expo_sd"][j] / (exs[j] * rp["R_E0"])
        ref = D.NUREG_B_1MEV["water"][float(n_)]
        check(f"M2 water exposure buildup at {n_} mfp vs NUREG/CR-5740 {ref:g}, 3 sigma + 5 %",
              abs(B - ref) <= 3 * Bs + 0.05 * ref, f"{B:.4f} +- {Bs:.3f} ({100 * (B / ref - 1):+.2f} %)")
    print(f"   point source: {rp['particles']:,} histories in {time.time() - t0:.0f} s on {rp['threads']} threads")
    print(f"total {time.time() - t_all:.0f} s")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    sys.exit(main())
