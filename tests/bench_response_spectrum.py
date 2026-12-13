"""Response spectrum (shock) - every solver against exact and published answers. Sources: docs/research_response_spectrum.md
(RS n = its sections; every number quoted there).

R0  CQC coefficients (spectrum.rho_cqc) against E. L. Wilson's Table 15.1 (zeta = 0.05, w = 13.87, 13.93, 43.99,
    44.19, 54.42 rad/s; RS 2): rho_12 0.998, rho_13 0.006, rho_34 0.998, rho_35 0.180, rho_45 0.186 ... to the printed
    3 decimals (rho_35 computes to 0.179 - the printed w are rounded; tolerance 0.0015).
R1  Two close modes, exact by hand (RS 6): two 1 t masses on ground springs 100 and 104 N/mm, coupled by 2 N/mm, base
    along both. The 2 x 2 eigenproblem in closed form, Gamma = phi^T M r, mass-1 response u_i = phi Gamma Sa / w^2, and
    sqrt(u1^2 + u2^2 + 2 rho u1 u2) written out by hand: spectrum.combine must give the same to 1e-12; CQC differs from
    SRSS by the cross term (printed; it is large here because the frequencies are 2.8 % apart).
R2  Slender steel cantilever (solid, 10 mm deep in Y, 20 mm wide, L = 400 mm, L/h = 40) under a flat spectrum (10 g,
    1-5000 Hz, zeta 5 %) along Y, every installed solver. Exact Euler-Bernoulli modal values (RS 1): effective mass
    fractions (2 sigma_n / beta_n L)^2 = 0.6131, 0.1883, 0.0647, 0.0331 (Irvine Table D-2), tip participation
    Gamma phi(L) = 4 sigma_n / (beta_n L) (1.566 for mode 1), frequencies beta_n^2 sqrt(EI / rho A) / (2 pi);
    SRSS and CQC tip displacement and base shear over the Y-bending modes below 5000 Hz from those values. Tolerances:
    f1, mass fraction 1, tip participation 1 %; modes 2-4 frequencies and fractions 3 %; SRSS / CQC tip displacement 1 %,
    base shear 2 %. The 3-D model's shear and rotary inertia lower mode n's frequency by about (beta_n r)^2 (1 + E/kG) / 2
    (r = h / sqrt 12) - 0.04 % for mode 1, 1.3 % for mode 4 (printed with each mode). Missing mass (1 mode + missing
    mass, ZPA = 10 g): tip sqrt(u1^2 + (u_static - u1)^2), u_static = rho A Sa L^4 / (8 EI), base shear
    M Sa sqrt(m1^2 + (1 - m1)^2) - exact within 1 % / 2 %. CQC vs SRSS: well separated modes (f2/f1 = 6.3), the same
    within 0.3 %.
R3  Ansys VM70 / Biggs (RS 3): simply supported beam, both supports moving vertically, displacement spectrum 0.44 in
    from 0.1 to 10 Hz, E 30e6 psi, m 0.2 lb-s^2/in^2, I = 1000/3 in^4, h 14 in, L 240 in. Targets: f 6.0979 Hz, deflection
    0.56000 in, stress 20158 psi (Ansys 6.09594 / 0.56016 / 20399). A 3-D half beam (rectangle b = 12 I / h^3 =
    1.4577 in, density m / (b h)), nu = 0 as the beam theory: the end face held in Y (the moving support,
    free to rotate), the midspan face a symmetry plane, one side face held across (inactive for vertical bending with
    nu = 0; it removes the sideways and twisting modes of the thin web, which take no part in a vertical shake); the spectrum entered as accelerations Sa = (2 pi f)^2 Sd
    (m/s^2) - a straight line on log-log axes, so the log-log table reproduces Sd exactly. The target is the fundamental
    mode ("the fundamental displacement"): rs_modes = 1. Tolerances: f 1 % (the solid includes shear deformation: about
    -0.5 % at L/h = 17), deflection 1 %, von Mises 3 % (the published codes differ by 1.2 %).
R4  Close modes in a 3-D model: square cantilever 10 x 10 x 400 mm, base along (1, 1, 0)/sqrt 2. Every bending mode is
    a near-degenerate pair (X and Y) whose orientation the eigen solver picks; CQC (rho -> 1 for the pair) gives the
    pair's algebraic sum, so the combined tip displacement equals the 1-D cantilever answer along the diagonal (exact,
    as in R2) whatever the pair's orientation: |u| and each of its X, Y components (|u| / sqrt 2) within 1 %; the same
    data with every pair turned by 22.5 deg in its eigenspace (equally valid eigenvectors) gives the same components
    within 0.1 %. SRSS of the same modes is printed: each component gets both modes of a pair and SRSS adds them as if
    independent, so the components are off by the missing cross term (their resultant happens to be right: the two
    shapes of a pair are orthogonal at the tip).
Every 3-D case: verdict VERIFIED across the solvers (spectrum study tolerance).
"""
import copy
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, spectrum  # noqa: E402
from solverstudio.modules.structural.common import run_child  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "response_spectrum")
STEEL = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
G = spectrum.G_MM
BETA_L = np.array([1.8751040687, 4.6940911330, 7.8547574382, 10.9955407349, 14.1371683910, 17.2787595321,
                   20.4203522457, 23.5619449020])
IRVINE = (0.6131, 0.1883, 0.06474, 0.03306)                  # RS 1, Table D-2


def pct(a, b):
    return (a / b - 1.0) * 100.0


def sigma(bl):
    return (np.sinh(bl) - np.sin(bl)) / (np.cosh(bl) + np.cos(bl))


def eb_cantilever(E, rho, b, h, L, sa, zeta, fmax):
    """Exact Euler-Bernoulli cantilever under a flat base spectrum sa (mm/s^2) along its bending direction (depth h):
    frequencies, mass fractions, tip participation, SRSS / CQC tip displacement and base shear over the modes <= fmax."""
    A, I = b * h, b * h ** 3 / 12.0
    f = BETA_L ** 2 / (2 * np.pi * L ** 2) * np.sqrt(E * I / (rho * A))
    keep = f <= fmax
    f, bl = f[keep], BETA_L[keep]
    s = sigma(bl)
    frac = (2 * s / bl) ** 2
    tip = 4 * s / bl * (-1.0) ** np.arange(len(bl))         # Gamma phi(L), alternating sign
    M = rho * A * L
    w = 2 * np.pi * f
    u = tip * sa / w ** 2
    V = frac * M * sa
    rho_ = spectrum.rho_cqc(f, zeta)
    return dict(f=f, frac=frac, tip=tip, M=M, srss_u=np.sqrt(np.sum(u * u)), srss_V=np.sqrt(np.sum(V * V)),
                cqc_u=np.sqrt(u @ rho_ @ u), cqc_V=np.sqrt(V @ rho_ @ V), u=u, V=V,
                ustat=rho * A * sa * L ** 4 / (8 * E * I))


def case_r0():
    w = np.array([13.87, 13.93, 43.99, 44.19, 54.42])
    pub = np.array([[1.000, 0.998, 0.006, 0.006, 0.004], [0.998, 1.000, 0.006, 0.006, 0.004],
                    [0.006, 0.006, 1.000, 0.998, 0.180], [0.006, 0.006, 0.998, 1.000, 0.186],
                    [0.004, 0.004, 0.180, 0.186, 1.000]])
    r = spectrum.rho_cqc(w / (2 * np.pi), 0.05)
    err = float(np.max(np.abs(r - pub)))
    good = err <= 0.0015
    print(f"R0 CQC coefficients vs Wilson Table 15.1: largest difference {err:.4f} (rho_12 {r[0, 1]:.4f}, rho_35 "
          f"{r[2, 4]:.4f}, rho_45 {r[3, 4]:.4f})  {'PASS' if good else 'FAIL'}")
    return good


def case_r1():
    k1, k2, kc, sa, z = 100.0, 104.0, 2.0, 1000.0, 0.05
    a, d, b = k1 + kc, k2 + kc, -kc                          # K = [[a, b], [b, d]], M = I (1 t masses)
    disc = np.sqrt((a - d) ** 2 + 4 * b * b)
    lam = np.array([(a + d - disc) / 2, (a + d + disc) / 2])
    phis = []
    for L_ in lam:                                           # (K - lam I) phi = 0 -> phi = (b, L - a), unit length
        v = np.array([b, L_ - a])
        phis.append(v / np.hypot(*v))
    phis = np.array(phis)                                    # (mode, dof), mass-normalised (M = I)
    gam = phis @ np.ones(2)
    u = phis * (gam * sa / lam)[:, None]                     # peak modal displacements (mode, dof)
    w = np.sqrt(lam)
    r = w[0] / w[1]
    rho = 8 * z * z * (1 + r) * r ** 1.5 / ((1 - r * r) ** 2 + 4 * z * z * r * (1 + r) ** 2)
    cqc_hand = np.sqrt(u[0] ** 2 + u[1] ** 2 + 2 * rho * u[0] * u[1])
    srss_hand = np.sqrt(u[0] ** 2 + u[1] ** 2)
    f = w / (2 * np.pi)
    cqc = spectrum.combine(u, f, z, "cqc")
    srss = spectrum.combine(u, f, z, "srss")
    e = max(float(np.max(np.abs(cqc / cqc_hand - 1))), float(np.max(np.abs(srss / srss_hand - 1))))
    good = e <= 1e-12 and abs(rho - spectrum.rho_cqc(f, z)[0, 1]) <= 1e-14
    print(f"R1 two close modes ({f[0]:.4f} / {f[1]:.4f} Hz, rho {rho:.4f}): mass 1 CQC {cqc[0]:.5f} mm (hand "
          f"{cqc_hand[0]:.5f}), SRSS {srss[0]:.5f} (hand {srss_hand[0]:.5f}); mass 2 CQC {cqc[1]:.5f}, SRSS {srss[1]:.5f}; "
          f"cross term changes mass 1 by {pct(cqc[0], srss[0]):+.1f} %, mass 2 by {pct(cqc[1], srss[1]):+.1f} %; "
          f"largest difference from the hand values {e:.1e}  {'PASS' if good else 'FAIL'}")
    return good


def raw_runs(st, m, tag):
    """Each solver's own modal data (the child process of solvers.run), kept to combine it several ways."""
    out = []
    for name in solvers.available_for(st):
        t0 = time.time()
        r = run_child(solvers.ADAPTERS[name][0], st, m.path, os.path.join(OUT, f"{tag}_{name}"))
        out.append((name, r, time.time() - t0))
    return out


def finish(st, m, r, nmodes=None, **kw):
    """spectrum.finish on a copy of the solver's data, with study changes kw and optionally only the first modes."""
    s2 = copy.deepcopy(st)
    for k, v in kw.items():
        setattr(s2, k, v)
    r2 = copy.copy(r)
    r2.shock = {k: np.asarray(v).copy() for k, v in r.shock.items()}
    if nmodes:
        for k in ("rs_f", "rs_phi", "rs_gam", "rs_meff", "rs_react"):
            r2.shock[k] = r2.shock[k][:nmodes]
        r2.freqs = list(r2.shock["rs_f"])
    return spectrum.finish(s2, m, r2)


def tip_node(m, L):
    P = m.nodes
    return np.nonzero(np.abs(P[:, 2] - L) < 1e-6)[0]


def case_r2():
    L, b, h, sa_g, z = 400.0, 20.0, 10.0, 10.0, 0.05
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": b, "y": h, "z": L}, "scale_to_mm": 1.0},
                          "mesh2", 5.0, 0.5, os.path.join(OUT, "cantilever"))
    E, rho = STEEL["E"] * 1000.0, STEEL["density"] * 1e-12
    st = model.StructStudy(type="shock", material=STEEL, fixtures=[model.Fixture("fixed", [m.find_face([0, 0, 0])])],
                           rs_table=[[1.0, sa_g], [5000.0, sa_g]], rs_unit="g", rs_dir=[0.0, 1.0, 0.0], rs_zeta=z,
                           rs_comb="srss")
    ex = eb_cantilever(E, rho, b, h, L, sa_g * G, z, 5000.0)
    r_ = h / np.sqrt(12.0)
    print(f"R2 cantilever {b:g} x {h:g} x {L:g} mm: {len(m.nodes)} nodes; exact Y-bending modes below 5000 Hz: "
          + ", ".join(f"{x:.2f}" for x in ex["f"]) + " Hz; mass fractions " + ", ".join(f"{x:.4f}" for x in ex["frac"])
          + f" (Irvine {IRVINE}); tip participation mode 1 {ex['tip'][0]:.4f}")
    tips = tip_node(m, L)
    ok, res_srss, res_cqc = True, [], []
    for name, r, sec in raw_runs(st, m, "r2"):
        gy = np.asarray(r.shock["rs_gam"])[:, 1]
        mt = float(np.mean(np.ravel(r.shock["rs_mtot"])[:3]))
        fr_ = np.asarray(r.shock["rs_f"])
        ymodes = [i for i in np.argsort(-gy ** 2) if gy[i] ** 2 / mt > 0.01]
        ymodes = sorted(ymodes)[:4]
        rows, g_modes = [], True
        for k, i in enumerate(ymodes):
            fx, frac_fe = float(fr_[i]), float(gy[i] ** 2 / mt)
            corr = (BETA_L[k] / L * r_) ** 2 * (1 + E / (5.0 / 6.0 * E / (2 * (1 + 0.3)))) / 2 * 100
            tol = 1.0 if k == 0 else 3.0
            g = abs(pct(fx, ex["f"][k])) <= tol and abs(pct(frac_fe, ex["frac"][k])) <= tol
            g_modes &= g
            rows.append(f"mode {i + 1}: {fx:.2f} Hz ({pct(fx, ex['f'][k]):+.2f} %, shear/rotary estimate "
                        f"-{corr:.2f} %), fraction {frac_fe:.4f} ({pct(frac_fe, ex['frac'][k]):+.2f} %)")
        r1 = finish(st, m, r, nmodes=1)                       # mode 1 alone: tip participation
        w1 = 2 * np.pi * fr_[0]
        tip1 = float(np.max(np.linalg.norm(r1.disp[tips], axis=1))) * w1 ** 2 / (sa_g * G)
        g_tip = abs(pct(tip1, abs(ex["tip"][0]))) <= 1.0 and len(ymodes) == 4 and ymodes[0] == 0
        rs = finish(st, m, r)
        rc = finish(st, m, r, rs_comb="cqc")
        us, uc = (float(np.max(np.linalg.norm(x.disp[tips], axis=1))) for x in (rs, rc))
        Vs, Vc = (float(np.linalg.norm(x.reaction)) for x in (rs, rc))
        e = [pct(us, ex["srss_u"]), pct(Vs, ex["srss_V"]), pct(uc, ex["cqc_u"]), pct(Vc, ex["cqc_V"])]
        g_comb = abs(e[0]) <= 1 and abs(e[1]) <= 2 and abs(e[2]) <= 1 and abs(e[3]) <= 2 and \
            abs(pct(uc, us)) <= 0.3 and abs(pct(Vc, Vs)) <= 0.3
        rm = finish(st, m, r, nmodes=1, rs_missing=True)        # 1 mode + missing mass (ZPA = Sa: flat spectrum)
        um, Vm = float(np.max(np.linalg.norm(rm.disp[tips], axis=1))), float(np.linalg.norm(rm.reaction))
        u1 = abs(ex["u"][0])
        um_ex = np.hypot(u1, ex["ustat"] - u1)
        Vm_ex = ex["M"] * sa_g * G * np.hypot(ex["frac"][0], 1 - ex["frac"][0])
        g_mm = abs(pct(um, um_ex)) <= 1 and abs(pct(Vm, Vm_ex)) <= 2
        good = g_modes and g_tip and g_comb and g_mm
        ok &= good
        print(f"R2 {name:10s} {len(fr_)} modes up to {fr_[-1]:.0f} Hz [{sec:.0f} s]; Y-bending " + "; ".join(rows))
        print(f"R2 {name:10s} tip participation mode 1 {tip1:.4f} (exact {abs(ex['tip'][0]):.4f}, "
              f"{pct(tip1, abs(ex['tip'][0])):+.2f} %); SRSS tip {us:.5f} mm (exact {ex['srss_u']:.5f}, {e[0]:+.2f} %), "
              f"base shear {Vs:.3f} N ({ex['srss_V']:.3f}, {e[1]:+.2f} %); CQC tip {uc:.5f} ({ex['cqc_u']:.5f}, "
              f"{e[2]:+.2f} %), base shear {Vc:.3f} ({ex['cqc_V']:.3f}, {e[3]:+.2f} %); CQC - SRSS {pct(uc, us):+.3f} / "
              f"{pct(Vc, Vs):+.3f} %; 1 mode + missing mass: tip {um:.5f} (exact {um_ex:.5f}, {pct(um, um_ex):+.2f} %), "
              f"base shear {Vm:.3f} ({Vm_ex:.3f}, {pct(Vm, Vm_ex):+.2f} %); captured "
              f"{100 * float(rs.shock['rs_frac'][0]):.2f} % of the mass  {'PASS' if good else 'FAIL'}")
        rs.freqs, rc.freqs = list(fr_), list(fr_)
        res_srss.append(rs)
        res_cqc.append(rc)
    v = solvers.verdict(st, res_srss)
    stc = copy.deepcopy(st)
    stc.rs_comb = "cqc"
    vc = solvers.verdict(stc, res_cqc)
    good = len(res_srss) >= 2 and v[0] == "verified" and vc[0] == "verified"
    print(f"R2 verdict SRSS {v[0]} (worst spread {v[3] * 100:.3f} %), CQC {vc[0]} ({vc[3] * 100:.3f} %), "
          f"{len(res_srss)} solvers  {'PASS' if good else 'FAIL'}")
    return ok and good


def case_r3():
    IN = 25.4
    E_psi, mlen, I_in, h_in, L_in, sd_in = 30e6, 0.2, 1000.0 / 3.0, 14.0, 240.0, 0.44
    b_in = 12 * I_in / h_in ** 3
    rho_in = mlen / (b_in * h_in)                            # lb-s^2/in^4
    LBF, IN4 = 4.4482216152605, (0.0254) ** 4
    mat = materials.Material("VM70 steel", rho_in * LBF / IN4, E_psi * 6894.757293168e-9, 0.0, 0, 0, 0).to_dict()
    half, b, h = L_in * IN / 2, b_in * IN, h_in * IN
    # the box is centred on the z axis (x, y) and runs from z = 0 (support) to z = L/2 (midspan, symmetry plane)
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": b, "y": h, "z": half}, "scale_to_mm": 1.0},
                          "mesh2", 30.0, 0.5, os.path.join(OUT, "vm70"))
    end, mid, side = m.find_face([0, 0, 0]), m.find_face([0, 0, half]), m.find_face([-b / 2, 0, half / 2])
    sd = sd_in * 0.0254                                      # m
    tab = [[fq, (2 * np.pi * fq) ** 2 * sd] for fq in (0.1, 10.0)]
    st = model.StructStudy(type="shock", material=mat,
                           fixtures=[model.Fixture("fix_y", [end]), model.Fixture("fix_z", [mid]),
                                     model.Fixture("fix_x", [side])],
                           rs_table=tab, rs_unit="ms2", rs_dir=[0.0, 1.0, 0.0], rs_zeta=0.02, rs_comb="srss", rs_modes=1)
    T_F, T_D, T_S = 6.0979, 0.56000, 20158.0
    print(f"R3 VM70 half beam {b:.2f} x {h:.1f} x {half:.1f} mm, density {mat['density']:.6g} kg/m^3, E "
          f"{mat['E']:.6g} GPa, nu 0: {len(m.nodes)} nodes; spectrum (m/s^2) {tab[0][1]:.6g} at 0.1 Hz, {tab[1][1]:.6g} "
          "at 10 Hz")
    ok, res = True, []
    for name in solvers.available_for(st):
        t0 = time.time()
        r = solvers.run(name, st, m, os.path.join(OUT, f"vm70_{name}"))
        f1 = float(r.freqs[0])
        mid_n = np.nonzero(np.abs(m.nodes[:, 2] - half) < 1e-6)[0]
        d_in = float(np.max(np.abs(r.disp[mid_n, 1]))) / IN
        s_psi = float(np.max(r.vm)) / 0.006894757293168
        gam = float(np.ravel(r.shock["rs_gam"])[1])
        e = (pct(f1, T_F), pct(d_in, T_D), pct(s_psi, T_S))
        good = abs(e[0]) <= 1 and abs(e[1]) <= 1 and abs(e[2]) <= 3
        ok &= good
        res.append(r)
        print(f"R3 {name:10s} f1 {f1:.4f} Hz (target {T_F}, {e[0]:+.2f} %), midspan deflection {d_in:.5f} in (target "
              f"{T_D}, {e[1]:+.2f} %), max von Mises {s_psi:.0f} psi (target {T_S:.0f}, {e[2]:+.2f} %; Ansys 20399); "
              f"Gamma (half model) {gam:.5g}, mass captured {100 * float(r.shock['rs_frac'][0]):.2f} % "
              f"[{time.time() - t0:.0f} s]  {'PASS' if good else 'FAIL'}")
    v = solvers.verdict(st, res)
    good = len(res) >= 2 and v[0] == "verified"
    print(f"R3 verdict {v[0]} ({len(res)} solvers, worst spread {v[3] * 100:.3f} %)  {'PASS' if good else 'FAIL'}")
    return ok and good


def rotate_pairs(r, tol=1e-3):
    """A copy of a solver's modal data with every near-degenerate pair (frequencies within tol) turned by 22.5 degrees
    in its eigenspace - (c phi_a + s phi_b, -s phi_a + c phi_b), still mass-normalised eigenvectors.
    Participation factors, reactions and static fields follow linearly; effective masses = Gamma^2."""
    r2 = copy.copy(r)
    s = {k: np.asarray(v, float).copy() for k, v in r.shock.items()}
    f = s["rs_f"]
    i = 0
    while i < len(f) - 1:
        if abs(f[i + 1] / f[i] - 1) < tol:
            for k in ("rs_phi", "rs_gam", "rs_react"):
                a_, b_ = s[k][i].copy(), s[k][i + 1].copy()
                c_, s_ = np.cos(np.pi / 8), np.sin(np.pi / 8)
                s[k][i], s[k][i + 1] = c_ * a_ + s_ * b_, -s_ * a_ + c_ * b_
            i += 2
        else:
            i += 1
    s["rs_meff"] = s["rs_gam"] ** 2
    r2.shock = s
    return r2


def case_r4():
    L, a, sa_g, z = 400.0, 10.0, 10.0, 0.05
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": a, "y": a, "z": L}, "scale_to_mm": 1.0},
                          "mesh2", 5.0, 0.5, os.path.join(OUT, "square"))
    E, rho = STEEL["E"] * 1000.0, STEEL["density"] * 1e-12
    d = [float(np.sqrt(0.5)), float(np.sqrt(0.5)), 0.0]
    st = model.StructStudy(type="shock", material=STEEL, fixtures=[model.Fixture("fixed", [m.find_face([0, 0, 0])])],
                           rs_table=[[1.0, sa_g], [3000.0, sa_g]], rs_unit="g", rs_dir=d, rs_zeta=z, rs_comb="cqc")
    ex = eb_cantilever(E, rho, a, a, L, sa_g * G, z, 3000.0)
    tips = tip_node(m, L)
    ok, res = True, []
    for name, r, sec in raw_runs(st, m, "r4"):
        rc = finish(st, m, r)
        rs = finish(st, m, r, rs_comb="srss")
        rcr = finish(st, m, rotate_pairs(r))     # the same eigenspaces, each pair turned by 22.5 degrees

        def comps(x):                             # combined tip displacement: |u| and its X, Y components
            u = x.disp[tips]
            return float(np.max(np.linalg.norm(u, axis=1))), float(np.max(u[:, 0])), float(np.max(u[:, 1]))
        (uc, ucx, ucy), (us, usx, usy), (ur, urx, ury) = comps(rc), comps(rs), comps(rcr)
        exc = ex["cqc_u"] / np.sqrt(2)            # each component of the 1-D answer along the diagonal
        f = np.asarray(r.shock["rs_f"])
        split = float(np.abs(f[1] / f[0] - 1))
        e_c = max(abs(pct(x, exc)) for x in (ucx, ucy))
        e_s = max(abs(pct(x, exc)) for x in (usx, usy))
        e_r = max(abs(pct(a_, b_)) for a_, b_ in ((urx, ucx), (ury, ucy)))
        good = abs(pct(uc, ex["cqc_u"])) <= 1.0 and e_c <= 1.0 and e_r <= 0.1
        ok &= good
        rc.freqs = list(f)
        res.append(rc)
        print(f"R4 {name:10s} first pair {f[0]:.4f} / {f[1]:.4f} Hz (split {split * 100:.3g} %); CQC tip |u| {uc:.5f} mm "
              f"(exact 1-D {ex['cqc_u']:.5f}, {pct(uc, ex['cqc_u']):+.2f} %), X / Y {ucx:.5f} / {ucy:.5f} (exact "
              f"{exc:.5f} each, largest {e_c:.2f} %); pair turned by 22.5 deg: CQC X / Y change {e_r:.4f} %; SRSS X / Y "
              f"{usx:.5f} / {usy:.5f} (up to {e_s:.1f} % off - the missing cross term; |u| {us:.5f})  "
              f"[{sec:.0f} s]  {'PASS' if good else 'FAIL'}")
    v = solvers.verdict(st, res)
    good = len(res) >= 2 and v[0] == "verified"
    print(f"R4 verdict {v[0]} ({len(res)} solvers, worst spread {v[3] * 100:.3f} %)  {'PASS' if good else 'FAIL'}")
    return ok and good


def main(only=None):
    os.makedirs(OUT, exist_ok=True)
    ok = True
    for tag, fn in (("R0", case_r0), ("R1", case_r1), ("R2", case_r2), ("R3", case_r3), ("R4", case_r4)):
        if not only or tag in only:
            ok &= fn()
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
