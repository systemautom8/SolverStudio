"""Fixture symbols: arrows square to the held face, tips on it, from outside the part - as SOLIDWORKS draws them.
A block with a through hole (its real preview tessellation): every flat side and the hole's wall."""
import os, sys
import numpy as np
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
OUT = os.path.join(ROOT, "tests", "_out", "fixture_arrows"); os.makedirs(OUT, exist_ok=True)
import gmsh
from solverstudio.core import mesher

L, W, H, R = 60.0, 40.0, 30.0, 8.0
CX, CY = 42.0, 20.0                       # the hole is off centre: a guess from the part's centre fails there


def block():
    p = os.path.join(OUT, "block.step")
    gmsh.initialize(interruptible=False); gmsh.option.setNumber("General.Terminal", 0)
    b = gmsh.model.occ.addBox(0, 0, 0, L, W, H); c = gmsh.model.occ.addCylinder(CX, CY, -1, 0, 0, H + 2, R)
    gmsh.model.occ.cut([(3, b)], [(3, c)]); gmsh.model.occ.synchronize(); gmsh.write(p); gmsh.finalize()
    return p


def exact(P):
    """Outward normal of the exact block at points on its surface, and the distance to that surface."""
    r = np.hypot(P[:, 0] - CX, P[:, 1] - CY)
    d = np.c_[P[:, 0], L - P[:, 0], P[:, 1], W - P[:, 1], P[:, 2], H - P[:, 2], np.abs(r - R)]
    # all points are of one CAD face: the surface nearest on average (a tip on the hole's rim also lies on the end face)
    k = np.full(len(P), np.abs(d).mean(0).argmin())
    N = np.zeros((len(P), 3))
    for i, n in enumerate([(-1, 0, 0), (1, 0, 0), (0, -1, 0), (0, 1, 0), (0, 0, -1), (0, 0, 1)]):
        N[k == i] = n
    h = k == 6
    N[h] = np.c_[(CX - P[h, 0]) / r[h], (CY - P[h, 1]) / r[h], np.zeros(h.sum())]    # out of the metal: to the axis
    return N, np.abs(d[:, k[0]])


def main():
    from impactstudio.gui import symbols
    t = mesher.run_mesher({"kind": "file", "path": block()}, "tess", 1.0, 0.3, OUT)
    ok = True
    for f in sorted(set(int(x) for x in t.tri_face)):
        tips, n = symbols.face_arrows(t.nodes, t.tris, t.tri_face, [f], getattr(t, "face_body", None))
        N, dist = exact(tips)
        cos = (n * N).sum(1)
        good = len(tips) >= 3 and cos.min() > 0.98 and dist.max() < 0.3
        ok &= bool(good)
        print(f"face {f}: {len(tips)} arrows, worst angle to the outward normal "
              f"{np.degrees(np.arccos(np.clip(cos.min(), -1, 1))):.2f} deg, tip off the face {dist.max():.3f} mm  "
              f"{'PASS' if good else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
