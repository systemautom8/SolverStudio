"""Fatigue crack growth along a CURVED front: penny-shaped crack, eighth model (quarter of the half space above the
crack plane z = 0), body R = 40 mm wide and high, uniform tension 100 MPa. Start radius a0 = 4 mm, three steps of
1.5 mm -> 8.5 mm (a / R = 0.21 at the end).
Reference: K_I = (2 / pi) s sqrt(pi a) (infinite body; the finite body raises it by about 1-2 % at the end, so the
tolerance is 3.5 %). K is uniform along the front, so the front must stay a quarter circle and grow by exactly the
step everywhere. Paris constants made up for the arithmetic (NOT material data): C = 1e-8, m = 3, R = 0.1.
    CC1  the cut follows the new curved front: the grown part of the ligament is free, the rest is held (checked
         on the mesh: free strip radii 4..5.5 mm, held ligament from 5.5 mm).
    CC2  at every step, each solver: K_I largest along the front within 3.5 % of the formula at the radius reached;
         K uniform along the front (smallest / largest > 0.95); the front radius from a circle fit through the
         mesh front = a0 + growth within 1 %, and the front a circle within 1.5 %.
    CC3  cycles a0 -> 8.5 mm within 7 % of the direct integration of the formula (cycles ~ K^-3).
    CC4  the two solvers agree within 1 % on the cycles.
"""
import math
import os
import sys

import numpy as np
from scipy.integrate import quad

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, fracture  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "crack_growth_curved")
MAT = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
A0, RB, SIG, STEPS, DA, SIZE = 4.0, 40.0, 100.0, 3, 1.5, 4.0
C, M, R = 1e-8, 3.0, 0.1


def k_ref(a):
    return 2 / math.pi * SIG * math.sqrt(math.pi * a) * fracture.MPA_SQRT_M


def main(which=None):
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)

    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True,
           "dims": {"parts": [{"kind": "cylinder", "p0": [0, 0, 0], "axis": [0, 0, RB], "r": A0},
                              {"kind": "box", "p0": [-RB, -RB, 0], "size": [2 * RB, 2 * RB, RB]}],
                    "clip": {"p0": [0, 0, 0], "size": [RB, RB, RB]}}}
    tess = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "geometry"))
    f = tess.find_face
    c45 = math.cos(math.pi / 4)
    lig = f([0.6 * RB, 0.6 * RB, 0])
    crack = {"faces": [f([0.5 * A0 * c45, 0.5 * A0 * c45, 0])], "ligament": [lig], "radius": 0.0,
             "state": "plane_strain", "growth": {"steps": STEPS, "da": DA, "C": C, "m": M, "R": R, "Kc": 0.0}}
    on = lambda ax, val: [int(q) for q in tess.faces if np.allclose(tess.nodes[tess.face_nodes([q])][:, ax], val, atol=1e-6)]  # noqa: E731
    st = model.StructStudy(name="CC", type="static", material=MAT, crack=crack,
                           fixtures=[model.Fixture("fix_z", [lig]), model.Fixture("fix_x", on(0, 0.0)),
                                     model.Fixture("fix_y", on(1, 0.0))],
                           loads=[model.Load("force", on(2, RB), SIG * RB * RB, [0, 0, 1])])
    fracture.check(st, tess)
    check("CC0", not fracture.is_straight(tess, crack), "the front is recognised as curved")

    # CC1: one curved cut, looked at on the mesh
    g0 = fracture.geometry(tess, crack)
    Q = fracture._resample(g0["pts"], False)
    L = fracture._normals(Q, False, g0["normal"], g0)
    rad0, _sp, cen0 = fracture.circle_fit(g0["pts"], g0["normal"])
    extra, c2 = fracture.curved_advance(tess, crack, Q + DA * L, False, 1.2, circle=(cen0, rad0 + DA))
    m = mesher.run_mesher(dict(geo, refine=extra["refine"], crack_cut=extra["crack_cut"]), "mesh2", SIZE, 0.4,
                          os.path.join(OUT, "cutcheck"))
    rs = np.hypot(*m.nodes[m.face_nodes([lig + mesher.GROW_OFFSET])][:, :2].T)
    rl = np.hypot(*m.nodes[m.face_nodes([lig])][:, :2].T)
    check("CC1", abs(rs.min() - A0) < 1e-3 and abs(rs.max() - (A0 + DA)) < 1e-3 and abs(rl.min() - (A0 + DA)) < 1e-3,
          f"curved cut 1.5 mm: free strip r = {rs.min():.4f}..{rs.max():.4f} mm, held ligament from r = {rl.min():.4f} mm")

    a_end = A0 + STEPS * DA
    Nq = quad(lambda a: 1.0 / (C * ((1 - R) * k_ref(a)) ** M), A0, a_end)[0]
    names = [n for n in solvers.available_for(st) if (not which and n in ("scikit-fem", "CalculiX")) or (which and n in which)]
    if len(names) < 2 and not which:
        check("CC4", False, f"only {names} available - two solvers are required")
    got = {}
    for name in names:
        g = fracture.grow(st, geo, tess, os.path.join(OUT, name), name, SIZE, log=lambda s: print(s, flush=True))
        got[name] = g
        good, txt = True, []
        for i, (a, K, kr) in enumerate(zip(g["depth"], g["K"], g["K_ratio"])):
            P = np.asarray(g["fronts"][i])
            rad, spread, cen = fracture.circle_fit(P, np.array([0.0, 0.0, 1.0]))
            e = (K - k_ref(a)) / k_ref(a) * 100
            gi = abs(e) < 3.5 and kr > 0.95 and abs(rad - (A0 + i * DA)) / (A0 + i * DA) < 0.01 and spread < 0.015
            good &= gi
            txt.append(f"a {a:.3f}: K_max {K:.4f} ({e:+.2f} %), min/max {kr:.3f}, front radius {rad:.4f} "
                       f"(round within {spread * 100:.2f} %)")
        check("CC2", good and np.allclose(g["depth"], A0 + DA * np.arange(STEPS + 1)), f"{name:10s} " + "; ".join(txt))
        en = (g["cycles"][-1] - Nq) / Nq * 100
        check("CC3", abs(en) < 7, f"{name:10s} {g['cycles'][-1]:,.0f} cycles {A0:g} -> {a_end:g} mm (direct "
                                  f"integration of the formula {Nq:,.0f}, {en:+.2f} %)")
    if len(got) >= 2:
        v = [g["cycles"][-1] for g in got.values()]
        check("CC4", (max(v) - min(v)) / max(v) < 0.01, f"solvers agree within {(max(v) - min(v)) / max(v) * 100:.3f} % on the cycles")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
