"""Crack growth that changes direction (structural/crack_path.py), on two independent solvers.

M3  inclined centre crack 2a = 20 mm at 45 deg in a plate 200 x 400 x 10 mm under uniaxial tension (y), plane strain;
    three growth steps of 2 mm. The maximum-tangential-stress criterion turns both tips by about -53 deg at the first
    step (Erdogan & Sih 1963: K_I = K_II), so they then run almost normal to the load, and the crack straightens
    into mode I. Checked, for each solver:
      - first kink angle within 2 deg of the value from the reference K (-53.13 deg)
      - after the first kink, |K_II| / K_I below 0.1 at both tips (the crack runs in mode I)
      - the last segment of each tip within 10 deg of normal to the load (the x axis)
      - the two tips stay point-symmetric about the centre (positions within 0.1 mm)
    and the two solvers' tip positions agree within 0.1 mm.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, crack_path  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "crack_path")
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
SIG, W, H, B, A, BETA = 100.0, 200.0, 400.0, 10.0, 10.0, 45.0
SIZE, H_TIP, DA, STEPS = 12.0, 0.5, 2.0, 3
SOLVERS = ("CalculiX", "scikit-fem")
ok = True


def check(tag, good, text):
    global ok
    ok &= bool(good)
    print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)


def main():
    geom = {"kind": "box", "dims": {"x": W, "y": H, "z": B}}
    tess = mesher.run_mesher(geom, "tess", 1.0, 0.3, os.path.join(OUT, "geometry"))
    f = tess.find_face
    st = model.StructStudy(name="M3", type="static", material=MAT,
                           fixtures=[model.Fixture("fix_y", [f([0, -H / 2, B / 2])]),
                                     model.Fixture("fix_x", [f([0, -H / 2, B / 2])]),
                                     model.Fixture("fix_z", [f([0, 0, 0]), f([0, 0, B])])],
                           loads=[model.Load("force", [f([0, H / 2, B / 2])], SIG * W * B, [0, 1, 0])])
    b = math.radians(BETA)
    paths0 = crack_path.initial_paths("centre", [0, 0, B / 2], [math.cos(b), math.sin(b), 0], 2 * A, [0, 0, 1])
    th_ref = math.degrees(crack_path.mixed.kink_angle(1.0, 1.0))
    tips = {}
    for name in SOLVERS:
        if name not in solvers.available_for(st):
            check("M3", False, f"{name} is not available")
            continue
        res = crack_path.grow(st, geom, [list(map(list, p)) for p in paths0], [0, 0, 1], "centre", name, SIZE, H_TIP,
                              STEPS, DA, os.path.join(OUT, name), log=lambda s: print("   ", s, flush=True))
        h = res["steps"]
        th0 = [math.degrees(k["theta"]) for k in h[0]["K"]]
        check("M3", all(abs(abs(t) - abs(th_ref)) < 2.0 for t in th0),
              f"{name}: first kink angles {th0[0]:+.2f} / {th0[1]:+.2f} deg (reference {th_ref:.2f} from K_I = K_II)")
        ratios = [abs(k["KII"]) / max(k["KI"], 1e-30) for s in h[1:] for k in s["K"]]
        check("M3", max(ratios) < 0.1, f"{name}: after the first kink |K_II| / K_I at most {max(ratios):.3f}")
        P = [np.asarray(p, float) for p in res["paths"]]
        ang = [abs(math.degrees(math.atan2(*(p[-1] - p[-2])[[1, 0]]))) for p in P]
        ang = [min(a_, 180 - a_) for a_ in ang]
        check("M3", max(ang) < 10.0, f"{name}: last segments {ang[0]:.2f} / {ang[1]:.2f} deg from normal to the load")
        sym = float(np.linalg.norm(P[0][-1] + P[1][-1] - 2 * np.array([0, 0, B / 2])))
        check("M3", sym < 0.1, f"{name}: tips {np.round(P[0][-1][:2], 3)} / {np.round(P[1][-1][:2], 3)} mm, point "
                               f"symmetry off by {sym:.4f} mm")
        tips[name] = P
    if len(tips) == 2:
        a_, b_ = tips.values()
        d = max(float(np.linalg.norm(a_[i][-1] - b_[i][-1])) for i in range(2))
        check("M3", d < 0.1, f"the two solvers' crack tips agree within {d:.4f} mm")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
