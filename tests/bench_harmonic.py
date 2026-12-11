"""Harmonic response (frequency sweep, modal damping) and random vibration (force PSD) - every solver against published
or exact answers. All numbers from docs/research_closeout_structural.md (section numbers quoted).

H1  NAFEMS R0016 Test 5H, deep simply supported beam, harmonic (research 1.1). Span "10.0 m", square section "2.0 m" x
    "2.0 m", "Young's modulus = 200 GPa, Poisson's ratio = 0.3, density = 8000 kg/m^3", "F0 = 1 MN/m over whole length of
    beam", "f = 40 to 45 Hz", "zeta = 2%", "16 modes" (5R). Targets (Abaqus Table 4.5.2-1, Altair): peak displacement
    13.45 mm, peak stress 241.9 N/mm^2, frequency 42.65 Hz. The target is the beam answer with shear deformation; an
    Euler-Bernoulli beam gives 12.25 mm at 45.3 Hz ("Use Timoshenko beams or solids for this target"), so this is a 3-D
    solid model, 10-node tetrahedra:
      * half the span (x 2 m wide, y 2 m deep, z 5 m to midspan): the midspan face is a symmetry plane (uz = 0), the
        end face a simple support of the whole section (ux = uy = 0, free to rotate and warp - "uy = uz = 0 at B");
        the load is 1 MN/m over the 2 m wide top face = 0.5 N/mm^2 pressure;
      * response point: the bottom corner of the midspan section, where the y displacement equals the deflection of
        the beam axis (for a square section the Poisson terms nu k (y^2 - x^2) / 2 of the cross-section cancel at the
        corner; checked in the model: corner 13.340 mm, least-squares centroid 13.336, face centre 13.159, side 13.513);
      * the stress compared is the largest von Mises stress of the real field at the worst phase of the peak.
    Tolerances: frequency 0.5 %, displacement and stress 2 %. A 3-D solid differs from the beam theory behind the
    target by about 1 % - the published 3-D solids: Abaqus C3D20 13.38 (-0.52 %) / 242.62 (+0.30 %) / 42.65 Hz,
    C3D10 13.13 (-2.38 %) / 243.66 (+0.73 %) / 42.75 Hz (+0.23 %) (research 1.1). The mesh is converged: scikit-fem
    on a 250 mm mesh changes the answers by less than 0.1 % (printed).
H2  Exact single-mode check = Ansys VM86 on a solid (research 1.4): a cantilever's first mode alone (harm_modes = 1) is
    a damped SDOF with the solver's own modal stiffness, so the probe amplitude and phase relative to the quasi-static
    value must follow X / (F0/k) = 1 / sqrt[(1 - r^2)^2 + (2 zeta r)^2], tan(phi) = 2 zeta r / (1 - r^2) (MIT 2.003J
    L21) at every sweep point, with zeta = 0.30 = c / (2 sqrt(k m)) of VM86: at r = 1 the ratio is
    1 / (2 zeta) = 1.6667 (VM86 "A_o, in | 0.0833" with F/k = 10/200 = 0.05 in) and the angle -90 deg (VM86 "angle,
    deg | -90.0"); the peak is at r = sqrt(1 - 2 zeta^2) with 1 / (2 zeta sqrt(1 - zeta^2)) (my calc from the same
    formula). Exact for any mesh: amplitude ratio within 1e-5, phase within 1e-4 rad (CalculiX prints 7 digits).
H3  NAFEMS R0016 Test 5R / Ansys VM19, random (research 2.1): the 5H load with "unit white noise power spectral density
    in the frequency region between 0 Hz and 1000 Hz, using the fully correlated type of random loading", "16 modes with
    direct damping. zeta = 2%". Targets: peak displacement PSD 180.90 mm^2/Hz and peak stress PSD 58515.60 (N/mm^2)^2/Hz
    at 42.65 Hz - "the peak PSD therefore equals the square of the 5H peak" (my calc in the research), so the 4 %
    tolerance is twice the 2 % of H1; frequency 0.5 %. The stress PSD is checked as (peak stress)^2 x 1/Hz.
    RMS by integration: for one mode under white noise from 0 to infinity Miles' equation (research 2.4, "YRMS =
    sqrt( Q [ASDinput] / (32 pi^3 (fn)^3) )", Q = 1/(2 zeta)) is exact; with a force PSD S0 and the peak |X| = Q F/k
    (1.4) it reads sigma = |X(fn)| sqrt(pi zeta fn S0) (my calc). From the 5H targets: 13.45 x sqrt(pi x 0.02 x 42.65) =
    22.018 mm, tolerance 2 % as the displacement; and with each solver's own |X(f1)| and f1 within 0.5 % (the higher
    modes and the 1000 Hz band end change it by about 0.02 %).
Every case: all installed solvers, verdict VERIFIED (the solvers agree within the study tolerance).
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, harmonic, stress  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "harmonic")
# NAFEMS 5H (research 1.1)
NAF = materials.Material("NAFEMS 5H steel", 8000, 200.0, 0.3, 0, 0, 0).to_dict()
HALF, SEC, Q0 = 5000.0, 2000.0, 1.0e6 * 1e-3 / 2000.0          # mm; mm; 1 MN/m = 1000 N/mm over 2000 mm = 0.5 MPa
T_DISP, T_STRESS, T_FREQ = 13.45, 241.9, 42.65
T_PSD_U, T_PSD_S = 180.90, 58515.60                             # research 2.1
ZETA = 0.02
MESH, MESH_FINE = 400.0, 250.0
# VM86 (research 1.4)
VM86_ZETA = 6.0 / (2.0 * np.sqrt(200.0 * 0.5))                  # c / (2 sqrt(k m)) = 0.30
VM86_RATIO = 0.0833 / (10.0 / 200.0)                            # A_o / (F/k) = 1.666
STEEL = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()


def beam_study(m, psd=False):
    end, sym, top = m.find_face([0, 0, 0]), m.find_face([0, 0, HALF]), m.find_face([0, SEC / 2, HALF / 2])
    return model.StructStudy(
        type="harmonic", material=NAF,
        fixtures=[model.Fixture("fix_x", [end]), model.Fixture("fix_y", [end]), model.Fixture("fix_z", [sym])],
        loads=[model.Load("pressure", [top], Q0)], f_start=40.0, f_end=45.0, n_freq=51, harm_zeta=ZETA,
        harm_modes=16, dyn_probe=[SEC / 2, -SEC / 2, HALF], harm_psd=[[0.0, 1.0], [1000.0, 1.0]] if psd else [])


def pct(a, b):
    return (a / b - 1.0) * 100.0


def beam_mesh(h):
    return mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": SEC, "y": SEC, "z": HALF}, "scale_to_mm": 1.0},
                             "mesh2", h, 1.0, os.path.join(OUT, f"beam_{h:g}"))


def case_5h():
    """H1 + H3 on one study (sweep 40-45 Hz and the 0-1000 Hz PSD) per solver."""
    m = beam_mesh(MESH)
    st = beam_study(m, psd=True)
    ok1 = ok3 = True
    res = []
    print(f"5H half model: {len(m.nodes)} nodes, {len(m.tets)} 10-node tetrahedra (element size {MESH:g} mm)")
    for name in solvers.available_for(st):
        t0 = time.time()
        r = solvers.run(name, st, m, os.path.join(OUT, f"5h_{name}"))
        h = r.harm
        fpk, apk = (float(x) for x in h["h_peak"])
        uy = np.abs(h["h_u"][:, 1])
        k = int(np.argmax(uy))
        vm = float(np.max(r.vm))
        p = int(h["h_probe"][0])
        S, _vm = stress.nodal_stress(m.nodes, m.tets, r.disp, NAF["E"] * 1000.0, NAF["nu"])
        szz = abs(float(S[p, 2, 2]))
        e_f, e_u, e_a, e_s = pct(fpk, T_FREQ), pct(uy[k], T_DISP), pct(apk, T_DISP), pct(vm, T_STRESS)
        g1 = abs(e_f) <= 0.5 and abs(e_u) <= 2.0 and abs(e_a) <= 2.0 and abs(e_s) <= 2.0
        ok1 &= g1
        print(f"H1 {name:10s} peak at {fpk:.4f} Hz (target {T_FREQ}, {e_f:+.3f} %)  |uy| {uy[k]:.4f} mm (target "
              f"{T_DISP}, {e_u:+.2f} %)  amplitude {apk:.4f} mm ({e_a:+.2f} %)  von Mises {vm:.2f} N/mm2 (target "
              f"{T_STRESS}, {e_s:+.2f} %)  [bending stress at the probe corner {szz:.2f}; f1 {r.freqs[0]:.4f} Hz; "
              f"{time.time() - t0:.0f} s]  {'PASS' if g1 else 'FAIL'}")
        pf, pu = (float(x) for x in h["psd_peak"])
        rms = float(h["psd_rms"][0])
        i1 = int(np.argmin(np.abs(h["h_f"] - r.freqs[0])))          # f1 is a sweep point
        own = float(harmonic.amplitude(h["h_u"][i1])) * np.sqrt(np.pi * ZETA * r.freqs[0])
        ref = T_DISP * np.sqrt(np.pi * ZETA * T_FREQ)
        e_pu, e_ps, e_pf = pct(pu, T_PSD_U), pct(vm ** 2, T_PSD_S), pct(pf, T_FREQ)
        e_r, e_o = pct(rms, ref), pct(rms, own)
        g3 = abs(e_pu) <= 4.0 and abs(e_ps) <= 4.0 and abs(e_pf) <= 0.5 and abs(e_r) <= 2.0 and abs(e_o) <= 0.5
        ok3 &= g3
        print(f"H3 {name:10s} peak PSD {pu:.2f} mm2/Hz at {pf:.4f} Hz (target {T_PSD_U} at {T_FREQ}, {e_pu:+.2f} %, "
              f"{e_pf:+.3f} %)  stress PSD {vm ** 2:.0f} (N/mm2)2/Hz (target {T_PSD_S}, {e_ps:+.2f} %)  RMS {rms:.4f} mm "
              f"(5H targets with Miles {ref:.4f}, {e_r:+.2f} %; own |X(f1)| sqrt(pi zeta f1) {own:.4f}, {e_o:+.3f} %)  "
              f"{'PASS' if g3 else 'FAIL'}")
        res.append(r)
    v = solvers.verdict(st, res)
    good = len(res) >= 2 and v[0] == "verified"
    print(f"H1/H3 verdict {v[0]} ({len(res)} solvers, worst spread {v[3] * 100:.4f} %)  {'PASS' if good else 'FAIL'}")
    # mesh convergence (scikit-fem, the solver with the cheapest run)
    mf = beam_mesh(MESH_FINE)
    rf = solvers.run("scikit-fem", beam_study(mf), mf, os.path.join(OUT, "5h_fine"))
    r0 = next(r for r in res if r.solver.startswith("scikit-fem"))
    ch = [pct(float(rf.harm["h_peak"][i]), float(r0.harm["h_peak"][i])) for i in (0, 1)] + \
        [pct(float(np.max(rf.vm)), float(np.max(r0.vm)))]
    gc = max(abs(c) for c in ch) < 0.2
    print(f"H1 mesh convergence (scikit-fem {MESH:g} -> {MESH_FINE:g} mm, {len(m.nodes)} -> {len(mf.nodes)} nodes): "
          f"peak frequency {ch[0]:+.4f} %, amplitude {ch[1]:+.4f} %, von Mises {ch[2]:+.4f} %; fine-mesh errors vs NAFEMS "
          f"{pct(float(rf.harm['h_peak'][0]), T_FREQ):+.3f} % / {pct(float(np.max(np.abs(rf.harm['h_u'][:, 1]))), T_DISP):+.2f} "
          f"% / {pct(float(np.max(rf.vm)), T_STRESS):+.2f} %  {'PASS' if gc else 'FAIL'}")
    return ok1 and ok3 and good and gc


def case_sdof():
    """H2: one mode = a damped SDOF (VM86 damping)."""
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 6, "z": 100}, "scale_to_mm": 1.0},
                          "mesh2", 5.0, 0.5, os.path.join(OUT, "cantilever"))
    root, tip = m.find_face([0, 0, 0]), m.find_face([0, 0, 100])
    st = model.StructStudy(type="harmonic", material=STEEL, fixtures=[model.Fixture("fixed", [root])],
                           loads=[model.Load("force", [tip], 10.0, [0, 1, 0])], f_start=1.0, f_end=1500.0, n_freq=60,
                           harm_zeta=VM86_ZETA, harm_modes=1)
    z = VM86_ZETA

    def dmf(r):
        return 1.0 / np.sqrt((1 - r * r) ** 2 + (2 * z * r) ** 2)
    ok, res = True, []
    for name in solvers.available_for(st):
        r = solvers.run(name, st, m, os.path.join(OUT, f"sdof_{name}"))
        h = r.harm
        f, U = np.asarray(h["h_f"], float), np.asarray(h["h_u"])
        f1 = float(r.freqs[0])
        rr = f / f1
        amp = harmonic.amplitude(U)
        c = int(np.argmax(np.abs(U[0])))
        e_amp = float(np.max(np.abs((amp / amp[0]) / (dmf(rr) / dmf(rr[0])) - 1.0)))
        ph = np.angle(U[:, c] / U[0, c])
        ph_ref = -np.arctan2(2 * z * rr, 1 - rr * rr) + np.arctan2(2 * z * rr[0], 1 - rr[0] ** 2)
        e_ph = float(np.max(np.abs(np.angle(np.exp(1j * (ph - ph_ref))))))
        i1 = int(np.argmin(np.abs(f - f1)))
        stat = amp[0] / dmf(rr[0])                                   # the quasi-static single-mode amplitude F/k
        ratio1 = amp[i1] / stat
        ang1 = np.degrees(np.angle(U[i1, c] / U[0, c]) - np.arctan2(2 * z * rr[0], 1 - rr[0] ** 2))
        fpk, apk = (float(x) for x in h["h_peak"])
        pk_r, pk_a = np.sqrt(1 - 2 * z * z), 1.0 / (2 * z * np.sqrt(1 - z * z))
        e_pk = max(abs(fpk / f1 / pk_r - 1), abs(apk / stat / pk_a - 1))
        good = (e_amp <= 1e-5 and e_ph <= 1e-4 and abs(f[i1] / f1 - 1) < 1e-9 and abs(ratio1 / VM86_RATIO - 1) < 1e-3
                and abs(ang1 + 90.0) < 0.01 and e_pk <= 5e-6 and len(f) >= 10)
        ok &= good
        print(f"H2 {name:10s} f1 {f1:.3f} Hz, {len(f)} points: largest error of X/X0 vs 1/sqrt((1-r2)2+(2 zeta r)2) "
              f"{e_amp:.1e}, of the phase {e_ph:.1e} rad; at r = 1: X/(F/k) {ratio1:.5f} (VM86 {VM86_RATIO:.5f}), angle "
              f"{ang1:.4f} deg (VM86 -90.0); peak at r {fpk / f1:.6f} ({pk_r:.6f}) with {apk / stat:.6f} ({pk_a:.6f})  "
              f"{'PASS' if good else 'FAIL'}")
        res.append(r)
    v = solvers.verdict(st, res)
    good = len(res) >= 2 and v[0] == "verified"
    print(f"H2 verdict {v[0]} ({len(res)} solvers, worst spread {v[3] * 100:.4f} %)  {'PASS' if good else 'FAIL'}")
    return ok and good


def main(only=None):
    os.makedirs(OUT, exist_ok=True)
    ok = True
    if not only or "H2" in only:
        ok &= case_sdof()
    if not only or "H1" in only or "H3" in only:
        ok &= case_5h()
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
