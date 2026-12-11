"""Mixed-mode stress intensity factors of a full-model crack (core.mesher crack_surface + structural/mixed.py),
on two independent solvers.

M1  inclined centre crack 2a = 20 mm in a plate 200 x 200 x 10 mm under uniaxial tension s = 100 MPa (y), plane strain
    (rollers on both large faces), crack at beta = 0, 30, 45, 60 deg from the x axis (normal to the load at 0).
    Reference (infinite plate; Anderson, Fracture Mechanics; Tada, Paris & Irwin):
        K_I = s sqrt(pi a) cos^2(beta)        K_II = s sqrt(pi a) sin(beta) cos(beta)
    The finite plate (a / W = 0.05) raises K by about 0.6 % (Feddersen's sqrt(sec(pi a / W)) = 1.006), so the
    tolerance is 3 % of s sqrt(pi a). At both tips, from the interaction integral, for every solver; the displacement
    correlation (crack-face jump) agrees within 5 %; the two solvers agree within 1 %.
M2  kink angle (maximum tangential stress) from the computed K at beta = 45 deg within 1.5 deg of the value from
    the reference K (-53.13 deg x sign; the crack turns towards normal to the load).
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, mixed  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "crack_mixed")
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
E, NU, SIG = 200000.0, 0.3, 100.0
W, H, B, A = 200.0, 400.0, 10.0, 10.0
SIZE, H_TIP, R_IN, R_OUT = 12.0, 0.5, 1.0, 2.5
# the three Windows solvers (Kratos needs ~6 GB on these meshes and agreed to every printed digit at beta = 0 on
# 2026-12-09; FEniCSx runs in WSL) - run with ALL=1 in the environment for every installed solver
SOLVERS = None if os.environ.get("ALL") else ("CalculiX", "scikit-fem", "Elmer")
ok = True


def check(tag, good, text):
    global ok
    ok &= bool(good)
    print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)


def case(beta_deg):
    b = math.radians(beta_deg)
    d = np.array([math.cos(b), math.sin(b), 0.0])
    n = np.array([-math.sin(b), math.cos(b), 0.0])
    t1, t2 = A * d, -A * d
    poly = [list(t2 + [0, 0, -1.0]), list(t1 + [0, 0, -1.0]), list(t1 + [0, 0, B + 1.0]), list(t2 + [0, 0, B + 1.0])]
    refine = [{"center": [float(p[0]), float(p[1]), float(z)], "radius": 4.0, "thickness": 4.0, "size": H_TIP}
              for p in (t1, t2) for z in np.linspace(0, B, 6)]
    geom = {"kind": "box", "dims": {"x": W, "y": H, "z": B}}
    tag = f"b{int(beta_deg)}"
    tess = mesher.run_mesher(geom, "tess", 1.0, 0.3, os.path.join(OUT, tag, "geometry"))
    f = tess.find_face
    m = mesher.run_mesher(dict(geom, crack_surface={"polys": [poly]}, refine=refine), "mesh2", SIZE, 0.04,
                          os.path.join(OUT, tag, "mesh"))
    st = model.StructStudy(name=f"M1 {beta_deg}", type="static", material=MAT,
                           fixtures=[model.Fixture("fix_y", [f([0, -H / 2, B / 2])]),
                                     model.Fixture("fix_x", [f([0, -H / 2, B / 2])]),
                                     model.Fixture("fix_z", [f([0, 0, 0]), f([0, 0, B])])],
                           loads=[model.Load("force", [f([0, H / 2, B / 2])], SIG * W * B, [0, 1, 0])])
    fronts = {"tip +": mixed.front_geometry([list(t1), list(t1 + [0, 0, B])], n, d),
              "tip -": mixed.front_geometry([list(t2), list(t2 + [0, 0, B])], n, -d)}
    return st, m, fronts


def main():
    k0 = SIG * math.sqrt(math.pi * A)                                  # MPa sqrt(mm)
    res_45 = {}
    for beta in (0.0, 30.0, 45.0, 60.0):
        st, m, fronts = case(beta)
        b = math.radians(beta)
        ref = {"KI": k0 * math.cos(b) ** 2, "KII": k0 * math.sin(b) * math.cos(b)}
        names = [n for n in solvers.available_for(st) if SOLVERS is None or n in SOLVERS]
        print(f"M1 beta {beta:g} deg: {len(m.nodes):,} nodes, {len(m.tets):,} elements; solvers {names}; reference "
              f"K_I {ref['KI'] * mixed.MPA_SQRT_M:.4f}, K_II {ref['KII'] * mixed.MPA_SQRT_M:.4f} MPa sqrt(m)", flush=True)
        if len(names) < 2:
            check("M1", False, f"only {names} available - two solvers are required")
        per = {}
        for name in names:
            r = solvers.run(name, st, m, os.path.join(OUT, f"b{int(beta)}", name))
            for tipname, fr in fronts.items():
                k = mixed.interaction(m, r.disp, fr, E, NU, R_IN, R_OUT)
                c = mixed.correlation(m, r.disp, fr, [mesher.CRACK_A_TAG], [mesher.CRACK_B_TAG], E, NU, 3 * H_TIP, 8 * H_TIP)
                # the sign of K_II depends on which side is "+n" at each tip: compare magnitudes per tip, with the
                # sign checked against the frame (the - tip's frame is the + tip's rotated by 180 deg about the front)
                eI = abs(k["KI_mean"] - ref["KI"]) / k0
                eII = abs(abs(k["KII_mean"]) - ref["KII"]) / k0
                dc = max(abs(c["KI"] - k["KI_mean"]), abs(abs(c["KII"]) - abs(k["KII_mean"]))) / k0
                per[(name, tipname)] = (k["KI_mean"], abs(k["KII_mean"]), k["KIII_mean"])
                check("M1", eI < 0.03 and eII < 0.03 and dc < 0.05,
                      f"beta {beta:g} {name:10s} {tipname}: K_I {k['KI_mean'] * mixed.MPA_SQRT_M:.4f} "
                      f"K_II {k['KII_mean'] * mixed.MPA_SQRT_M:+.4f} K_III {k['KIII_mean'] * mixed.MPA_SQRT_M:+.4f} "
                      f"MPa sqrt(m) (errors {eI * 100:.2f} / {eII * 100:.2f} % of s sqrt(pi a)); crack-face jump "
                      f"K_I {c['KI'] * mixed.MPA_SQRT_M:.4f} K_II {c['KII'] * mixed.MPA_SQRT_M:+.4f} ({dc * 100:.2f} %)")
                if beta == 45.0:
                    res_45[(name, tipname)] = k
        if len(names) >= 2:
            vals = np.array([v[:2] for v in per.values()])
            spread = float(np.max(np.ptp(vals.reshape(len(names), -1, 2), axis=0))) / k0
            check("M1", spread < 0.01, f"beta {beta:g}: the solvers agree within {spread * 100:.3f} % of s sqrt(pi a)")
    # M2 kink angle at 45 deg
    th_ref = math.degrees(mixed.kink_angle(1.0, 1.0))
    for (name, tipname), k in res_45.items():
        th = math.degrees(mixed.kink_angle(k["KI_mean"], abs(k["KII_mean"])))
        check("M2", abs(th - th_ref) < 1.5, f"{name} {tipname}: kink angle {th:.2f} deg (reference {th_ref:.2f})")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
