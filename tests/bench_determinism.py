"""Reproducibility: the same model must always get the same mesh (and therefore the same result).
Each case is meshed three times in separate processes; all node and element arrays must be byte-identical.
(Gmsh's parallel meshers are not deterministic - the meshers run single-threaded for this reason.)"""
import hashlib
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from solverstudio.core import mesher, hexmesh  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "determinism")


def digest(m):
    keys = ("nodes", "hexes", "quads") if getattr(m, "is_hex", False) else ("nodes", "tets", "tris", "tri_face")
    return hashlib.sha1(b"".join(np.ascontiguousarray(getattr(m, k)).tobytes() for k in keys)).hexdigest()[:12]


def main():
    box = {"kind": "box", "path": "", "dims": {"x": 60, "y": 60, "z": 60}, "scale_to_mm": 1.0}
    cyl = {"kind": "cylinder", "path": "", "dims": {"r": 10, "h": 40}, "scale_to_mm": 1.0}
    two = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "split_faces": [], "dims": {"parts": [
        {"kind": "box", "p0": [-5, -5, 0], "size": [10, 10, 10]}, {"kind": "box", "p0": [-5, -5, 10], "size": [10, 10, 10]}]}}
    cases = [("DEM walls, box", lambda d: mesher.run_mesher(box, "walls", 1.0, 0.3, d)),
             ("picking tessellation, cylinder", lambda d: mesher.run_mesher(cyl, "tess", 1.0, 0.3, d)),
             ("tet10, cylinder", lambda d: mesher.run_mesher(cyl, "mesh2", 2.0, 0.4, d)),
             ("tet4, imprinted assembly", lambda d: mesher.run_mesher(two, "mesh", 1.5, 0.4, d)),
             ("hex subdivided, cylinder", lambda d: hexmesh.run_hexmesher(cyl, 3.0, 0.4, d)),
             ("hex structured, box", lambda d: hexmesh.run_hexmesher(box, 10.0, 0.4, d))]
    ok = True
    for i, (tag, fn) in enumerate(cases):
        hs = [digest(fn(os.path.join(OUT, f"c{i}_{k}"))) for k in range(3)]
        good = len(set(hs)) == 1
        ok &= good
        print(f"{tag:32s} 3 runs -> {len(set(hs))} distinct mesh(es)  {'PASS' if good else 'FAIL ' + str(hs)}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
