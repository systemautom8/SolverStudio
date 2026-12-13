"""Coupled (multiphysics) benchmarks. Steel bar 10 x 10 x 100 mm, E 200 GPa, nu 0.3, alpha 1.2e-5 /K, T_ref 20 C.

T1 uniform 120 C, free to expand (statically determinate rollers): elongation = alpha dT L = 0.12000 mm, lateral
   alpha dT 10 = 0.01200 mm, no stress.
T2 uniform 120 C, both ends held in z (rollers on the sides): sigma_z = -E alpha dT = -240 MPa -> reaction on an end
   (checked from the recovered stress; the two end reactions cancel), zero axial displacement, lateral growth
   (1 + nu) alpha dT x 10 = 0.01560 mm.
T3 conduction 20 C -> 220 C along the bar (thermal stage on each solver), free to expand: end displacement
   = alpha x integral(T - T_ref) dz = alpha x 100 K x 100 mm = 0.12000 mm (linear temperature -> no stress).
Tolerance 0.5 % vs exact; all solvers within 2 % of each other.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "coupled")
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()


def szz(m, r, st):
    """Mean axial stress from the displacement field: sigma = C : (eps - alpha dT I) (stress.thermal_nodal_stress)."""
    from solverstudio.modules.structural import stress
    S, _ = stress.nodal_stress(m.nodes, m.tets, r.disp, st.material["E"] * 1000.0, st.material["nu"],
                               dT=np.asarray(r.temp) - st.t_ref, alpha=st.alpha)
    return float(S[:, 2, 2].mean())


def thermal_stress():
    ok = True
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0},
                          "mesh2", 4.0, 0.5, os.path.join(OUT, "bar"))
    f = m.find_face
    z0, z1, xm, ym, xp = f([0, 0, 0]), f([0, 0, 100]), f([-5, 0, 50]), f([0, -5, 50]), f([5, 0, 50])
    rollers = [model.Fixture("fix_z", [z0]), model.Fixture("fix_x", [xm]), model.Fixture("fix_y", [ym])]
    cases = [
        ("T1 free expansion", dict(fixtures=rollers, loads=[], t_uniform=120.0),
         {"uz": 0.12, "ux": 0.012}),
        ("T2 ends held", dict(fixtures=rollers + [model.Fixture("fix_z", [z1])], loads=[], t_uniform=120.0),
         {"uz": 0.0, "ux": 1.3 * 1.2e-5 * 100 * 10, "szz": -240.0}),
        ("T3 conduction gradient", dict(fixtures=rollers, loads=[model.Load("temperature", [z0], 20.0),
                                                                  model.Load("temperature", [z1], 220.0)]),
         {"uz": 0.12, "Tmax": 220.0}),
    ]
    for tag, kw, exact in cases:
        st = model.StructStudy(type="thermal_stress", material=MAT, alpha=1.2e-5, t_ref=20.0, **kw)
        res = []
        for name in solvers.available_for(st):
            r = solvers.run(name, st, m, os.path.join(OUT, f"{tag[:2]}_{name}"))
            got = {"uz": r.disp[m.face_nodes([z1]), 2].mean(), "ux": r.disp[m.face_nodes([xp]), 0].mean(),
                   "Tmax": float(np.max(r.temp)), "szz": szz(m, r, st)}
            errs = []
            for k, ex in exact.items():
                errs.append(abs(got[k] - ex) / (abs(ex) if abs(ex) > 1e-9 else 0.12))
            good = max(errs) < 0.005
            ok &= good
            res.append(r)
            print(f"{tag:24s} {name:10s} " + "  ".join(f"{k} {got[k]:.6g} (exact {ex:.6g})" for k, ex in exact.items())
                  + f"  {'PASS' if good else 'FAIL'}")
        v = solvers.verdict(st, res)[0] if len(res) >= 2 else "single"
        print(f"{tag:24s} verdict {v}  ({len(res)} solvers)")
        ok &= v == "verified"
    return ok




def beam_axial_f1(E, I, rhoA, L, N):
    """Exact first natural frequency (Hz) of an Euler-Bernoulli cantilever carrying a constant-direction axial tip
    force N (tension +):  E I w_xxxx - N w_xx + rhoA w_tt = 0,  w(0) = w_x(0) = 0,  w_xx(L) = 0,
    E I w_xxx(L) - N w_x(L) = 0. The characteristic determinant is solved numerically."""
    from scipy.optimize import brentq

    def det(om):
        k = N / (E * I)
        q = np.sqrt(k * k + 4 * rhoA * om * om / (E * I))
        al, be = np.sqrt((k + q) / 2), np.sqrt((q - k) / 2)
        ch, sh, c, s_ = np.cosh(al * L), np.sinh(al * L), np.cos(be * L), np.sin(be * L)
        # w = A (cosh al x - cos be x) + B (sinh al x - (al / be) sin be x)   (satisfies the root conditions)
        m11 = al * al * ch + be * be * c
        m12 = al * al * sh + al * be * s_
        v11 = E * I * (al ** 3 * sh - be ** 3 * s_) - N * (al * sh + be * s_)
        v12 = E * I * (al ** 3 * ch + al * be * be * c) - N * (al * ch - al * c)
        return (m11 * v12 - m12 * v11) / (ch * ch)
    om = np.linspace(1.0, 2 * np.pi * 2000, 4000)
    d = np.array([det(x) for x in om])
    i = np.nonzero(np.sign(d[:-1]) != np.sign(d[1:]))[0][0]
    return brentq(det, om[i], om[i + 1]) / (2 * np.pi)


def prestressed_frequency():
    """S1 static -> frequency (stress stiffening): steel cantilever 10 x 10 x 200 mm, axial dead load N at the tip.
    Galef's relation f^2 / f0^2 = 1 + N / P_cr, P_cr = pi^2 E I / (4 L^2) = 10 281 N (accurate to ~2 % for the first
    mode - 3 % off at this tension, so NOT used): the reference is the exact beam solution beam_axial_f1. f0 from the same solver without
    pre-stress. Tolerance 1 % on the ratio; the two solvers within 1 % of each other."""
    ok = True
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 200}, "scale_to_mm": 1.0},
                          "mesh2", 5.0, 0.5, os.path.join(OUT, "beam"))
    root, tip = m.find_face([0, 0, 0]), m.find_face([0, 0, 200])
    Pcr = np.pi ** 2 * 200000.0 * (10 ** 4 / 12) / (4 * 200.0 ** 2)
    base = dict(type="frequency", material=MAT, fixtures=[model.Fixture("fixed", [root])], n_modes=2)
    f0 = {}
    for name in solvers.available_for(model.StructStudy(prestress=True, **base)):
        f0[name] = solvers.run(name, model.StructStudy(**base), m, os.path.join(OUT, f"S0_{name}")).freqs[0]
    rhoA = 7850e-12 * 100.0                                              # t/mm
    fb0 = beam_axial_f1(200000.0, 10 ** 4 / 12, rhoA, 200.0, 0.0)
    print(f"S1 beam theory: unloaded f1 {fb0:.2f} Hz (3-D FE {list(f0.values())[0]:.2f})")
    for tag, N in (("tension +Pcr", Pcr), ("compression -Pcr/2", -Pcr / 2)):
        ratio = beam_axial_f1(200000.0, 10 ** 4 / 12, rhoA, 200.0, N) / fb0
        st = model.StructStudy(prestress=True, loads=[model.Load("force", [tip], abs(N), [0, 0, 1.0 if N > 0 else -1.0])], **base)
        res, got = [], {}
        for name in solvers.available_for(st):
            r = solvers.run(name, st, m, os.path.join(OUT, f"S1_{name}_{'t' if N > 0 else 'c'}"))
            got[name] = r.freqs[0] / f0[name]
            res.append(r)
            good = abs(got[name] - ratio) / ratio < 0.01
            ok &= good
            print(f"S1 {tag:20s} {name:10s} f1 {r.freqs[0]:.2f} Hz (unloaded {f0[name]:.2f}) ratio {got[name]:.4f} "
                  f"(exact beam theory {ratio:.4f})  {'PASS' if good else 'FAIL'}")
        v = solvers.verdict(st, res)[0] if len(res) >= 2 else "single"
        ok &= v == "verified"
        print(f"S1 {tag:20s} verdict {v} ({len(res)} solvers)")
    # S2 the same beam in unidirectional CFRP, fibres along the beam (E1 = 135 GPa along z): bending and the axial
    # pre-stress follow E1. Regression for 2026-12-13: scikit-fem built the pre-stress from the isotropic E, nu.
    cf = dict(E1=135, E2=10, E3=10, nu12=0.3, nu13=0.3, nu23=0.45, G12=5.0, G13=5.0, G23=3.45,
              dir1=[0, 0, 1], dir2=[1, 0, 0])
    Pc = np.pi ** 2 * 135000.0 * (10 ** 4 / 12) / (4 * 200.0 ** 2)
    rho_c = MAT["density"] * 1e-12 * 100.0
    ratio = beam_axial_f1(135000.0, 10 ** 4 / 12, rho_c, 200.0, Pc) / beam_axial_f1(135000.0, 10 ** 4 / 12, rho_c, 200.0, 0.0)
    basec = dict(base, ortho=cf)
    st = model.StructStudy(prestress=True, loads=[model.Load("force", [tip], Pc, [0, 0, 1.0])], **basec)
    res, got = [], {}
    for name in solvers.available_for(st):
        f0c = solvers.run(name, model.StructStudy(**basec), m, os.path.join(OUT, f"S2_{name}_0")).freqs[0]
        r = solvers.run(name, st, m, os.path.join(OUT, f"S2_{name}_t"))
        got[name] = r.freqs[0] / f0c
        res.append(r)
        good = abs(got[name] - ratio) / ratio < 0.01
        ok &= good
        print(f"S2 CFRP tension +Pcr  {name:10s} f1 {r.freqs[0]:.2f} Hz (unloaded {f0c:.2f}) ratio {got[name]:.4f} "
              f"(exact beam theory {ratio:.4f})  {'PASS' if good else 'FAIL'}")
    v = solvers.verdict(st, res)[0] if len(res) >= 2 else "single"
    ok &= v == "verified" and len(res) >= 2
    print(f"S2 CFRP verdict {v} ({len(res)} solvers)")
    return ok


def joule_heating():
    """J1 electric -> thermal -> stress: copper-like bar 10 x 10 x 100 mm, sigma 5.8e7 S/m, k 400 W/mK, 0.1 V end to
    end, both ends held at 20 C, free to expand (alpha 1.7e-5 /K, T_ref 20 C).
      current I = V / R = 5800 A,  power P = V^2 / R = 580 W,  uniform source q = P / volume
      T(z) = 20 + q z (L - z) / (2 k)  ->  T_max = 20 + q L^2 / (8 k) = 201.25 C
      elongation = alpha x integral (T - T_ref) dz = alpha (2/3) (T_max - 20) L = 0.20542 mm
    Tolerance 0.5 % vs exact; the integrated heat source must equal V I within 0.5 %; solvers within 2 %."""
    ok = True
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0},
                          "mesh2", 4.0, 0.5, os.path.join(OUT, "bar"))
    f = m.find_face
    z0, z1 = f([0, 0, 0]), f([0, 0, 100])
    Rr = 0.1 / (5.8e7 * 1e-4)
    I, Pw = 0.1 / Rr, 0.1 ** 2 / Rr
    Tmax = 20.0 + (Pw / 1e-5) * 0.1 ** 2 / (8 * 400.0)
    dl = 1.7e-5 * (2.0 / 3.0) * (Tmax - 20.0) * 100.0
    st = model.StructStudy(type="thermal_stress", material=MAT, alpha=1.7e-5, t_ref=20.0, sigma=5.8e7, conductivity=400.0,
                           fixtures=[model.Fixture("fix_z", [z0]), model.Fixture("fix_x", [f([-5, 0, 50])]),
                                     model.Fixture("fix_y", [f([0, -5, 50])])],
                           loads=[model.Load("voltage", [z0], 0.0), model.Load("voltage", [z1], 0.1),
                                  model.Load("temperature", [z0], 20.0), model.Load("temperature", [z1], 20.0)])
    res = []
    for name in solvers.available_for(st):
        r = solvers.run(name, st, m, os.path.join(OUT, f"J1_{name}"))
        uz = r.disp[m.face_nodes([z1]), 2].mean()
        e = [abs(r.current_a - I) / I, abs(r.joule_w - Pw) / Pw, abs(float(np.max(r.temp)) - Tmax) / (Tmax - 20), abs(uz - dl) / dl]
        good = max(e) < 0.005
        ok &= good
        res.append(r)
        print(f"J1 {name:10s} I {r.current_a:.1f} A (exact {I:.1f})  heat {r.joule_w:.2f} W (V I = {Pw:.2f})  "
              f"T_max {np.max(r.temp):.2f} C ({Tmax:.2f})  elongation {uz:.5f} mm ({dl:.5f})  {'PASS' if good else 'FAIL'}")
    v = solvers.verdict(st, res)[0] if len(res) >= 2 else "single"
    ok &= v == "verified"
    print(f"J1 verdict {v} ({len(res)} solvers)")
    return ok


def flow_structure():
    """F1 pressure field on a cantilever (steel 10 x 10 x 100 mm, fixed at z = 0): triangular pressure on the y = +5 face,
       p(z) = 1 MPa x (1 - z / L). Beam theory: tip deflection q0 L^4 / (30 E I) = 0.2000 mm (q0 = p0 b = 10 N/mm),
       support reaction q0 L / 2 = 500 N. Tolerance 2 % (3-D shear / root effects), reaction 0.5 %.
    F2 the same pressure read from a Flow result: a synthetic OpenFOAM-style VTK volume (metres, kinematic pressure
       p / rho) is written to <folder>/VTK and sampled at the nodes -> must reproduce F1 within 0.5 %."""
    import pyvista as pv
    ok = True
    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0},
                          "mesh2", 4.0, 0.5, os.path.join(OUT, "bar"))
    root, top, tip = m.find_face([0, 0, 0]), m.find_face([0, 5, 50]), m.find_face([0, 0, 100])
    wex, Rex = 10.0 * 100.0 ** 4 / (30 * 200000.0 * 10 ** 4 / 12), 500.0
    fdir = os.path.join(OUT, "flow_result")
    os.makedirs(os.path.join(fdir, "VTK"), exist_ok=True)
    g = pv.ImageData(dimensions=(9, 9, 41), spacing=(0.0025, 0.0025, 0.003), origin=(-0.01, -0.01, -0.01))
    g["p"] = (1.0e6 * (1.0 - g.points[:, 2] / 0.1)) / 998.0                 # kinematic pressure for rho = 998
    g.save(os.path.join(fdir, "VTK", "case_250.vtk"))
    srcs = {"F1 linear field": {"kind": "linear", "p0": 1.0, "grad": [0, 0, -0.01], "origin": [0, 0, 0]},
            "F2 from a Flow result": {"kind": "flow", "dir": fdir, "rho": 998.0}}
    tips = {}
    for tag, src in srcs.items():
        st = model.StructStudy(type="static", material=MAT, fixtures=[model.Fixture("fixed", [root])],
                               loads=[model.Load("pressure_field", [top], 1.0)], pfield_src=src)
        res = []
        for name in solvers.available_for(st):
            r = solvers.run(name, st, m, os.path.join(OUT, f"{tag[:2]}_{name}"))
            w = -r.disp[m.face_nodes([tip]), 1].mean()
            Rr = abs(r.reaction[1])
            tips[(tag, name)] = w
            # CalculiX: the share of the pressure that lands on the held root nodes is not in its RF (its convention,
            # ~0.9 % here) and its face pressure is constant per element face -> 1.5 % on the reaction for CalculiX
            good = abs(w - wex) / wex < 0.02 and abs(Rr - Rex) / Rex < (0.015 if name == "CalculiX" else 0.005)
            ok &= good
            res.append(r)
            print(f"{tag:22s} {name:10s} tip {w:.5f} mm (beam theory {wex:.5f}, {(w / wex - 1) * 100:+.2f} %)  reaction {Rr:.2f} N "
                  f"({Rex:.0f})  {'PASS' if good else 'FAIL'}")
        v = solvers.verdict(st, res)[0] if len(res) >= 2 else "single"
        ok &= v == "verified"
        print(f"{tag:22s} verdict {v} ({len(res)} solvers)")
    for (tag, name), w in tips.items():
        if tag.startswith("F2"):
            w1 = tips[("F1 linear field", name)]
            good = abs(w - w1) / w1 < 0.005
            ok &= good
            print(f"F2 vs F1 {name:10s} {(w / w1 - 1) * 100:+.3f} %  {'PASS' if good else 'FAIL'}")
    return ok


if __name__ == "__main__":
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    ok = True
    if which in ("all", "thermal"):
        ok &= thermal_stress()
    if which in ("all", "prestress"):
        ok &= prestressed_frequency()
    if which in ("all", "joule"):
        ok &= joule_heating()
    if which in ("all", "flow"):
        ok &= flow_structure()
    print("ALL PASS" if ok else "SOME FAIL")
    sys.exit(0 if ok else 1)
