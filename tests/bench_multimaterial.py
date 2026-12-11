"""Different materials per body (request 2026-12-10: "apply different materials to different solid bodies in the same
assembly"), on every solver that takes them. A bar 10 x 10 x 100 mm made of two bonded bodies, A (x 0..50) and
B (x 50..100); Poisson's ratio 0 in both, so every case below is exactly one-dimensional:
  B1 static, axial: x = 0 held axially, sides on rollers, 1000 N pulling the end x = 100:
     tip u = F / A (L_A / E_A + L_B / E_B) = 10 (50 / 200000 + 50 / 70000) = 9.642857e-3 mm, reaction 1000 N
  B2 static, weight: x = 0 fixed, gravity 9.81 m/s2 along -Z; A 7850 kg/m3, B 2700 kg/m3:
     reaction = g (rho_A + rho_B) V = 9.81 x (7850 + 2700) x 5e-6 = 0.5174775 N
  B3 thermal, series slabs: 100 degC at x = 0, 0 degC at x = 100, k_A 50, k_B 200 W/mK:
     Q = dT A / (L_A / k_A + L_B / k_B) = 100 x 1e-4 / 0.00125 = 8.000 W; T at the joint = 100 - Q L_A / (k_A A) = 20 degC
  B4 frequency, axial: x = 0 fixed, the sides on rollers (no bending), A steel (200 GPa, 7850), B (100 GPa, 8500):
     first axial mode from E_A k_A cot(k_A L_A) = E_B k_B tan(k_B L_B), k = omega / c, c = sqrt(E / rho)
  B5 Kratos (one material per model) is left out of these studies, with the reason in the verdict.
Tolerance 0.1 % (the fields are linear in x: the elements represent them exactly; the frequency to 0.2 %).
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "multimaterial")


def mat(name, rho, E, k=0.0):
    m = materials.Material(name, rho, E, 0.0, 0, 0, 0).to_dict()
    m["k_wmk"] = k
    return m


def main(which=None):
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True,
           "dims": {"parts": [{"kind": "box", "p0": [0, -5, -5], "size": [50, 10, 10]},
                              {"kind": "box", "p0": [50, -5, -5], "size": [50, 10, 10]}]}}
    m = mesher.run_mesher(geo, "mesh2", 5.0, 0.5, os.path.join(OUT, "bar"))
    cen = m.nodes[m.tets[:, :4]].mean(axis=1)
    tagA = int(np.bincount(m.tet_body[cen[:, 0] < 50]).argmax())
    tagB = int(np.bincount(m.tet_body[cen[:, 0] > 50]).argmax())
    f0, fL = m.find_face([0, 0, 0]), m.find_face([100, 0, 0])
    sides_y = [m.find_face([x, s, 0]) for x in (25, 75) for s in (-5, 5)]
    sides_z = [m.find_face([x, 0, s]) for x in (25, 75) for s in (-5, 5)]
    rollers = [model.Fixture("fix_y", sides_y), model.Fixture("fix_z", sides_z)]
    ok = True
    rows = []

    def run(st, kind):
        names = [n for n in solvers.available_for(st)] if hasattr(solvers, "available_for") else solvers.available(kind)
        out = {}
        for n in names:
            if which and n not in which:
                continue
            out[n] = solvers.run(n, st, m, os.path.join(OUT, f"{st.name}_{n}"))
        return out

    steel, alu = mat("steel", 7850, 200.0, 50.0), mat("aluminium", 2700, 70.0, 200.0)
    # ---- B1
    st = model.StructStudy(name="B1", type="static", material=dict(steel),
                           fixtures=[model.Fixture("fix_x", [f0])] + rollers,
                           loads=[model.Load("force", [fL], 1000.0, [1, 0, 0])],
                           body_materials={str(tagB): dict(alu)})
    want = 10.0 * (50 / 200000.0 + 50 / 70000.0)
    for n, r in run(st, "static").items():
        tip = r.disp[m.face_nodes([fL]), 0].mean()
        rr = np.linalg.norm(r.reaction) if r.reaction is not None else float("nan")
        good = abs(tip - want) / want < 1e-3 and abs(rr - 1000.0) < 1.0
        ok &= good
        rows.append(f"B1 {n:10s} tip {tip:.7e} mm (exact {want:.7e}, {(tip / want - 1) * 100:+.4f} %), reaction "
                    f"{rr:.3f} N  {'PASS' if good else 'FAIL'}")
    # ---- B2
    st = model.StructStudy(name="B2", type="static", material=dict(steel), fixtures=[model.Fixture("fixed", [f0])],
                           loads=[model.Load("gravity", [], 9.81, [0, 0, -1])], body_materials={str(tagB): dict(alu)})
    want2 = 9.81 * (7850 + 2700) * 5e-6
    for n, r in run(st, "static").items():
        rr = np.linalg.norm(r.reaction) if r.reaction is not None else float("nan")
        good = abs(rr - want2) / want2 < 1e-3
        ok &= good
        rows.append(f"B2 {n:10s} reaction {rr:.7f} N (exact {want2:.7f}, {(rr / want2 - 1) * 100:+.4f} %)  "
                    f"{'PASS' if good else 'FAIL'}")
    # ---- B3
    st = model.StructStudy(name="B3", type="thermal", material=dict(steel), conductivity=50.0,
                           loads=[model.Load("temperature", [f0], 100.0), model.Load("temperature", [fL], 0.0)],
                           body_materials={str(tagB): dict(alu)})
    joint = np.nonzero(np.abs(m.nodes[:, 0] - 50.0) < 1e-6)[0]
    for n, r in run(st, "thermal").items():
        tj = float(np.mean(r.temp[joint]))
        good = abs(r.heat - 8.0) < 8e-3 and abs(tj - 20.0) < 0.02
        ok &= good
        rows.append(f"B3 {n:10s} heat {r.heat:.5f} W (exact 8.00000), joint {tj:.5f} degC (exact 20)  "
                    f"{'PASS' if good else 'FAIL'}")
    # ---- B4
    brass = mat("stiff heavy", 8500, 100.0)
    st = model.StructStudy(name="B4", type="frequency", material=dict(steel), n_modes=1,
                           fixtures=[model.Fixture("fixed", [f0])] + rollers, body_materials={str(tagB): dict(brass)})
    EA, rA, EB, rB, L = 200e9, 7850.0, 100e9, 8500.0, 0.05
    cA, cB = math.sqrt(EA / rA), math.sqrt(EB / rB)

    def g(w):
        kA, kB = w / cA, w / cB
        return EA * kA * math.cos(kA * L) * math.cos(kB * L) - EB * kB * math.sin(kB * L) * math.sin(kA * L)
    lo, hi = 1.0, 2 * math.pi * 1e5
    ws = np.linspace(lo, hi, 20001)
    gv = [g(x) for x in ws]
    k = next(i for i in range(len(ws) - 1) if gv[i] * gv[i + 1] < 0)
    a, b = ws[k], ws[k + 1]
    for _ in range(100):
        c = 0.5 * (a + b)
        a, b = (c, b) if g(a) * g(c) > 0 else (a, c)
    f_ex = 0.5 * (a + b) / (2 * math.pi)
    for n, r in run(st, "frequency").items():
        f1 = float(r.freqs[0])
        good = abs(f1 - f_ex) / f_ex < 2e-3
        ok &= good
        rows.append(f"B4 {n:10s} f1 {f1:.2f} Hz (exact axial {f_ex:.2f} Hz, {(f1 / f_ex - 1) * 100:+.3f} %)  "
                    f"{'PASS' if good else 'FAIL'}")
    # ---- B5
    from solverstudio.modules.structural.solvers import LIMITS
    kr = LIMITS["Kratos"](model.StructStudy(name="x", type="static", material=dict(steel),
                                            body_materials={str(tagB): dict(alu)}))
    ok &= not kr
    rows.append(f"B5 Kratos left out of per-body material studies: {not kr}  {'PASS' if not kr else 'FAIL'}")
    print(m.summary(), f"bodies A={tagA} B={tagB}")
    print("\n".join(rows))
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
