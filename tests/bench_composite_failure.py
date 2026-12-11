"""Composite first-failure check (Tsai-Wu and maximum stress): closed-form cases.

Test strengths (made-up round numbers for the arithmetic, NOT material data): Xt 1500, Xc 1200, Yt 50, Yc 200,
S12 70, S23 40 MPa. Elastic constants: the CFRP UD preset.

CF1-CF4  no solver: a uniform strain field is put on a tetrahedral mesh as nodal displacements, the stress is
         recovered with the orthotropic stiffness and rotated to material axes - the same path the app uses.
   CF1   off-axis ply, uniaxial stress sx = 100 MPa at theta = 30 deg to the fibre (plane stress in 1-2):
         s1 = sx cos^2, s2 = sx sin^2, t12 = -sx sin cos; Tsai-Wu strength ratio = positive root of
         a R^2 + b R - 1 = 0 written out by hand below; maximum stress: min(Xt/s1, Yt/s2, S12/|t12|).
   CF2   the same at theta = 0, 15, 45, 60, 90 deg, tension and compression (10 states), both criteria.
   CF3   pure transverse shear t23 = 25 MPa: R = S23 / 25 = 1.6 for both criteria.
   CF4   scaling: the stress scaled by the Tsai-Wu strength ratio must give the polynomial value exactly 1.
CF5      with solvers: bar 10 x 10 x 100 mm in uniform tension (rollers), fibres along the bar (300 MPa) and
         across it (30 MPa); every static solver that supports orthotropic parts; strength ratio vs the closed form
         (along: Tsai-Wu root with s1 only; across: with s2 only), tolerance 0.5 %, and the solvers agree.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, ortho, composite_failure as cf  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "composite_failure")
STR = dict(Xt=1500.0, Xc=1200.0, Yt=50.0, Yc=200.0, S12=70.0, S23=40.0)
MAT = materials.Material("carrier", 1600, 135.0, 0.3, 0, 0, 0).to_dict()


def tw_hand(s1, s2, t12, t23=0.0):
    """Tsai-Wu strength ratio written out independently of the module (plane 1-2 plus t23)."""
    Xt, Xc, Yt, Yc, S, S23 = STR["Xt"], STR["Xc"], STR["Yt"], STR["Yc"], STR["S12"], STR["S23"]
    a = s1 ** 2 / (Xt * Xc) + s2 ** 2 / (Yt * Yc) + t12 ** 2 / S ** 2 + t23 ** 2 / S23 ** 2 \
        - s1 * s2 / math.sqrt(Xt * Xc * Yt * Yc)
    b = s1 * (1 / Xt - 1 / Xc) + s2 * (1 / Yt - 1 / Yc)
    return (-b + math.sqrt(b * b + 4 * a)) / (2 * a)


def ms_hand(s1, s2, t12, t23=0.0):
    idx = max(s1 / STR["Xt"] if s1 >= 0 else -s1 / STR["Xc"], s2 / STR["Yt"] if s2 >= 0 else -s2 / STR["Yc"],
              abs(t12) / STR["S12"], abs(t23) / STR["S23"])
    return 1 / idx


def recovered_ratio(m, o, sig_global):
    """Displacements of the uniform stress state sig_global (3x3, MPa) -> the app's failure index -> ratio."""
    C = ortho.C_tensor(o)
    C6 = np.array([[C[i, j, k, l] for (k, l) in ortho._V] for (i, j) in ortho._V])
    sv = np.array([sig_global[i, j] for (i, j) in ortho._V])
    ev = np.linalg.solve(C6 * np.array([1, 1, 1, 2, 2, 2]), sv)          # tensor strains (shear columns x 2)
    eps = np.zeros((3, 3))
    for a, (i, j) in enumerate(ortho._V):
        eps[i, j] = eps[j, i] = ev[a]
    u = m.nodes @ eps.T
    fi = cf.failure_index(m.nodes, m.tets, u, o)
    return 1 / float(fi.max()), float(fi.max() - fi.min())


def main(which=None):
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}")

    m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0},
                          "mesh2", 2.5, 0.5, os.path.join(OUT, "bar"))
    base = dict(ortho.PRESETS["CFRP UD (T300/epoxy-like)"], **STR)
    worst = {"tsai_wu": 0.0, "max_stress": 0.0}
    for theta in (30, 0, 15, 45, 60, 90):
        for sx in ((100.0,) if theta == 30 else (100.0, -100.0)):
            th = math.radians(theta)
            # fibre in the z-x plane at theta to the load axis z
            o = dict(base, dir1=[math.sin(th), 0, math.cos(th)], dir2=[math.cos(th), 0, -math.sin(th)])
            sig = np.zeros((3, 3))
            sig[2, 2] = sx
            s1, s2, t12 = sx * math.cos(th) ** 2, sx * math.sin(th) ** 2, -sx * math.sin(th) * math.cos(th)
            for crit, hand in (("tsai_wu", tw_hand), ("max_stress", ms_hand)):
                R, spread = recovered_ratio(m, dict(o, criterion=crit), sig)
                Rh = hand(s1, s2, t12)
                e = abs(R - Rh) / Rh
                worst[crit] = max(worst[crit], e, spread)
                if theta == 30:
                    check("CF1", e < 1e-9 and spread < 1e-9, f"30 deg off-axis, {cf.CRITERIA[crit]:14s} strength ratio "
                          f"{R:.6f} (hand {Rh:.6f})")
    check("CF2", max(worst.values()) < 1e-9, f"0-90 deg, tension and compression: largest relative difference "
          f"Tsai-Wu {worst['tsai_wu']:.1e}, maximum stress {worst['max_stress']:.1e}")
    o = dict(base, dir1=[0, 0, 1], dir2=[1, 0, 0])
    sig = np.zeros((3, 3))
    sig[0, 1] = sig[1, 0] = 25.0                     # global xy = material 2-3
    r = [recovered_ratio(m, dict(o, criterion=c), sig)[0] for c in cf.CRITERIA]
    check("CF3", all(abs(x - 1.6) < 1e-9 for x in r), f"transverse shear 25 MPa: strength ratios {r[0]:.6f}, {r[1]:.6f} (1.6)")
    sm = np.zeros((1, 3, 3))
    sm[0] = [[400.0, 30.0, -12.0], [30.0, -60.0, 9.0], [-12.0, 9.0, 20.0]]
    R = float(cf.strength_ratio(sm, dict(base, criterion="tsai_wu"))[0])
    s = sm[0] * R
    Xt, Xc, Yt, Yc, S, S23 = (STR[k] for k in ("Xt", "Xc", "Yt", "Yc", "S12", "S23"))
    poly = (s[0, 0] * (1 / Xt - 1 / Xc) + (s[1, 1] + s[2, 2]) * (1 / Yt - 1 / Yc) + s[0, 0] ** 2 / (Xt * Xc)
            + (s[1, 1] ** 2 + s[2, 2] ** 2) / (Yt * Yc) + (s[0, 1] ** 2 + s[0, 2] ** 2) / S ** 2 + s[1, 2] ** 2 / S23 ** 2
            - s[0, 0] * (s[1, 1] + s[2, 2]) / math.sqrt(Xt * Xc * Yt * Yc) - s[1, 1] * s[2, 2] / (Yt * Yc))
    check("CF4", abs(poly - 1) < 1e-12, f"general 3-D state scaled by its strength ratio {R:.5f}: Tsai-Wu polynomial = {poly:.12f}")

    root, tip = m.find_face([0, 0, 0]), m.find_face([0, 0, 100])
    sx, sy = m.find_face([-5, 0, 50]), m.find_face([0, -5, 50])
    for tag, d1, d2, sgm, hand_args in (("along", [0, 0, 1], [1, 0, 0], 300.0, (300.0, 0.0, 0.0)),
                                        ("across", [1, 0, 0], [0, 0, 1], 30.0, (0.0, 30.0, 0.0))):
        o = dict(base, dir1=d1, dir2=d2, criterion="tsai_wu")
        st = model.StructStudy(type="static", material=MAT, ortho=o,
                               fixtures=[model.Fixture("fix_z", [root]), model.Fixture("fix_x", [sx]),
                                         model.Fixture("fix_y", [sy])],
                               loads=[model.Load("force", [tip], sgm * 100.0, [0, 0, 1])])
        Rh = tw_hand(*hand_args)
        got = {}
        names = [n for n in solvers.available_for(st) if not which or n in which]
        if len(names) < 2 and not which:
            check("CF5", False, f"{tag}: only {names} available - two solvers are required")
        for name in names:
            r = solvers.run(name, st, m, os.path.join(OUT, f"{tag}_{name}"))
            R = 1 / float(cf.failure_index(m.nodes, m.tets, r.disp, o).max())
            got[name] = R
            check("CF5", abs(R - Rh) / Rh < 0.005, f"fibres {tag:6s} {name:10s} strength ratio {R:.5f} (hand {Rh:.5f}, "
                  f"{(R - Rh) / Rh * 100:+.3f} %)")
        if len(got) >= 2:
            v = list(got.values())
            check("CF5", (max(v) - min(v)) / max(v) < 0.005, f"fibres {tag}: solvers agree within {(max(v) - min(v)) / max(v) * 100:.3f} %")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
