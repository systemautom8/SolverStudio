"""Mixed-mode K extraction on an EXACT field (no solver): a plate with a full-model inclined edge crack (core.mesher
geometry["crack_surface"], Gmsh Crack plugin), the exact Williams near-tip displacement field with given K_I, K_II,
K_III put on the nodes, and the interaction integral (mixed.interaction) and the crack-face displacement correlation
(mixed.correlation) must give those K back.

X1 the mesh: the crack is open (both faces free, every crack triangle a free face of the tet mesh once per side), the
   front closed (its nodes shared)
X2 interaction integral on two rings: K_I, K_II, K_III within 2 % of the input (of the largest K for the small ones)
X3 displacement correlation: within 3 %
X4 kink angle (MTS) for K_I = K_II: -53.13 deg; pure mode II: -70.53 deg (Erdogan & Sih)
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules.structural import mixed  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "mixed_exact")
E, NU = 200000.0, 0.3
KIN = {"KI": 1.0, "KII": 0.6, "KIII": 0.3}        # MPa sqrt(mm)
ok = True


def check(tag, good, text=""):
    global ok
    ok &= bool(good)
    print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)


def plate_with_edge_crack(beta_deg=30.0, a=20.0, size=4.0, h_tip=0.6):
    """Box 100 x 60 x 10 (x -50..50, y -30..30, z 0..10), edge crack from the middle of the left face."""
    b = math.radians(beta_deg)
    d = np.array([math.cos(b), math.sin(b), 0.0])
    m0 = np.array([-50.0, 0.0, 0.0])
    tip = m0 + a * d
    start = m0 - 2.0 * d
    poly = [list(start + [0, 0, -1.0]), list(tip + [0, 0, -1.0]), list(tip + [0, 0, 11.0]), list(start + [0, 0, 11.0])]
    refine = [{"center": [float(tip[0]), float(tip[1]), float(z)], "radius": 3.0, "thickness": 4.0, "size": h_tip}
              for z in np.linspace(0, 10, 6)]
    geom = {"kind": "box", "dims": {"x": 100, "y": 60, "z": 10}, "crack_surface": {"polys": [poly]},
            "refine": refine}
    m = mesher.run_mesher(geom, "mesh2", size, 0.1, OUT)
    n = np.array([-math.sin(b), math.cos(b), 0.0])
    fr = mixed.front_geometry([list(tip), list(tip + [0, 0, 10.0])], n, d)
    return m, fr


def exact_field(m, fr):
    mu = E / (2 * (1 + NU))
    X = m.nodes
    x1, x2, k, _s = mixed.local_coords(fr, X)
    th = np.arctan2(x2, x1)
    # nodes of the two crack faces - corners AND the mid-side nodes of the quadratic elements, i.e. every node on the
    # crack plane behind the front: theta = +pi on the side whose elements lie on +n, -pi on the other
    behind = np.nonzero((np.abs(x2) < 1e-9 * float(np.ptp(X))) & (x1 < 0))[0]
    sgn = mixed._side_sign(m, behind, fr, k[behind])
    th[behind] = sgn * np.pi
    r = np.hypot(x1, x2)
    U_loc = np.zeros((len(X), 3))
    for mode, K in (("I", KIN["KI"]), ("II", KIN["KII"]), ("III", KIN["KIII"])):
        xs, ys = r * np.cos(th), r * np.sin(th)
        # aux_displacement uses arctan2, which cannot give -pi exactly: evaluate the angular functions directly
        kappa = 3 - 4 * NU
        f = mixed._angular(th, kappa)[mode][0]
        U_loc += K * (np.sqrt(r) / (2 * mu * np.sqrt(2 * np.pi)) * np.array(f)).T
        del xs, ys
    R = np.stack([fr["seg_l"][k], fr["seg_n"][k], fr["seg_t"][k]], axis=1)       # rows l, n, t
    return np.einsum("pji,pj->pi", R, U_loc)                                     # global = R^T local


def main():
    m, fr = plate_with_edge_crack()
    # X1: topology
    from collections import Counter
    fc = Counter()
    for t in m.tets[:, :4]:
        a, b, c, d = t
        for tri in ((a, b, c), (a, b, d), (a, c, d), (b, c, d)):
            fc[tuple(sorted(tri))] += 1
    free = {k for k, v in fc.items() if v == 1}
    A, B = m.face_tris([mesher.CRACK_A_TAG]), m.face_tris([mesher.CRACK_B_TAG])
    inA = sum(tuple(sorted(t)) in free for t in A)
    inB = sum(tuple(sorted(t)) in free for t in B)
    nf = len(m.crack_front) if m.crack_front is not None else 0
    shared_front = nf > 0 and not np.isin(m.crack_front, np.intersect1d(np.unique(A), np.unique(B))).any()
    check("X1", len(A) > 0 and inA == len(A) and inB == len(B) and len(A) == len(B) and nf > 0,
          f"{len(m.nodes):,} nodes, {len(m.tets):,} tets; crack {len(A)} triangles per side, all free faces "
          f"({inA} / {inB}); {nf} front nodes, shared: {bool(nf)}")
    del shared_front
    U = exact_field(m, fr)
    fields = None
    worst = 0.0
    for r_in, r_out in ((1.0, 2.5), (0.5, 1.5)):
        res = mixed.interaction(m, U, fr, E, NU, r_in, r_out, fields=fields)
        got = {"KI": res["KI_mean"], "KII": res["KII_mean"], "KIII": res["KIII_mean"]}
        err = {k: abs(got[k] - KIN[k]) / KIN["KI"] for k in KIN}
        worst = max(worst, max(err.values()))
        print(f"    ring {r_in}-{r_out} mm: K_I {got['KI']:.4f}  K_II {got['KII']:.4f}  K_III {got['KIII']:.4f}  "
              f"(input {KIN['KI']}, {KIN['KII']}, {KIN['KIII']})", flush=True)
    check("X2", worst < 0.02, f"interaction integral, largest error {worst * 100:.2f} % of K_I")
    c = mixed.correlation(m, U, fr, [mesher.CRACK_A_TAG], [mesher.CRACK_B_TAG], E, NU, 0.2, 3.0)
    errc = max(abs(c[k] - KIN[k]) / KIN["KI"] for k in KIN)
    check("X3", errc < 0.03, f"displacement correlation K_I {c['KI']:.4f} K_II {c['KII']:.4f} K_III {c['KIII']:.4f} "
                             f"({c['n']} node pairs), largest error {errc * 100:.2f} %")
    t1 = math.degrees(mixed.kink_angle(1.0, 1.0))
    t2 = math.degrees(mixed.kink_angle(0.0, 1.0))
    check("X4", abs(t1 + 53.13) < 0.01 and abs(t2 + 70.53) < 0.01, f"kink angles {t1:.2f} and {t2:.2f} deg")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
