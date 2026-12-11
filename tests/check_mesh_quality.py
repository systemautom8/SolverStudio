"""Mesher quality guards (found 2026-12-10 on NAFEMS LE10: HXT left one flat tet of volume 1.7e-9 mm3 on a 20 mm band
face; CalculiX stopped with 'nonpositive jacobian', Elmer with 'degenerate 3D element', Kratos in its element check).

  Q1 the LE10 plate (three bonded slabs, a thin 20 mm band) meshed with quadratic tets at 100 mm: no flat element
     (shape quality 6 sqrt(2) V / l_max^3 above 1e-3) and the mesher reports what it removed
  Q2 every quadratic element has a positive Jacobian determinant at its 10 nodes and 4 integration points
  Q3 the same plate meshed with linear tets for the explicit solver: no flat element either
"""
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "mesh_quality")


def quality(m):
    X = m.nodes[m.tets[:, :4]]
    V = np.abs(np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))) / 6
    E = np.stack([np.linalg.norm(X[:, a] - X[:, b], axis=1) for a, b in ((0, 1), (1, 2), (2, 0), (0, 3), (1, 3),
                                                                        (2, 3))], 1)
    return 6 * np.sqrt(2) * V / E.max(1) ** 3


def main():
    from solverstudio.core import mesher
    from solverstudio.modules.structural.stress import _dN10
    import bench_commercial as bc
    bc.OUT = OUT
    os.makedirs(OUT, exist_ok=True)
    step = bc.step("le10")
    ok = True
    log = []
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0, "fragment": True}
    m = mesher.run_mesher(geo, "mesh2", 100.0, 0.3, os.path.join(OUT, "le10_quad"), log=log.append)
    q = quality(m)
    said = [l for l in "\n".join(log).splitlines() if "flat" in l]
    good = q.min() > 1e-3
    ok &= good
    print(f"Q1 quadratic mesh: {len(m.tets):,} tets, worst shape quality {q.min():.4f}; mesher: {said}  "
          f"{'PASS' if good else 'FAIL'}", flush=True)
    g1, g2 = 0.1381966011250105, 0.5854101966249685
    pts = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1), (.5, 0, 0), (.5, .5, 0), (0, .5, 0), (0, 0, .5), (.5, 0, .5),
           (0, .5, .5), (g1, g1, g1), (g2, g1, g1), (g1, g2, g1), (g1, g1, g2)]
    X = m.nodes[m.tets]
    lin = np.einsum("mi,mi->m", X[:, 1] - X[:, 0], np.cross(X[:, 2] - X[:, 0], X[:, 3] - X[:, 0]))
    r = np.full(len(lin), np.inf)
    for p in pts:
        r = np.minimum(r, np.linalg.det(np.einsum("mia,ib->mab", X, _dN10(*p))) / np.abs(lin))
    good = r.min() > 0 and (lin > 0).all()
    ok &= good
    print(f"Q2 quadratic Jacobian: smallest det J / straight value {r.min():.3f}, right-handed {(lin > 0).all()}  "
          f"{'PASS' if good else 'FAIL'}", flush=True)
    # explicit (impact) mesher: linear tets
    from impactstudio import mesher as imesh
    mi = imesh.run_mesher({"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}, "mesh", 100.0, 0.3,
                          os.path.join(OUT, "le10_lin"))
    qi = quality(mi)
    good = qi.min() > 1e-3
    ok &= good
    print(f"Q3 linear (explicit) mesh: {len(mi.tets):,} tets, worst shape quality {qi.min():.4f}  "
          f"{'PASS' if good else 'FAIL'}", flush=True)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    sys.exit(main())
