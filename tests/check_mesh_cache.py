"""Check (close-out C2): the mesh cache of core/mesher.run_mesher.

K1 the same geometry and settings reuse the mesh (identical nodes and elements, a fraction of the time)
K2 a changed setting (size) meshes again
K3 a CAD file changed on disk under the same name meshes again (the key holds the file's bytes, not its name)
K4 SOLVERSTUDIO_NO_MESH_CACHE=1 always meshes
"""
import os
import shutil
import subprocess
import sys
import tempfile
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from solverstudio.core import mesher  # noqa: E402

fails = []


def check(name, good, info=""):
    print(f"{'PASS' if good else 'FAIL'}  {name}" + (f"  ({info})" if info else ""), flush=True)
    if not good:
        fails.append(name)


def timed(*a):
    t = time.time()
    m = mesher.run_mesher(*a)
    return m, time.time() - t


d = tempfile.mkdtemp(prefix="ss_meshcache_")
try:
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    m1, t1 = timed(geo, "mesh", 4.0, 0.4, os.path.join(d, "a"))
    m2, t2 = timed(geo, "mesh", 4.0, 0.4, os.path.join(d, "a"))
    check("K1 same geometry and settings: mesh reused, identical", np.array_equal(m1.nodes, m2.nodes) and
          np.array_equal(m1.tets, m2.tets) and t2 < 0.5 * t1, f"{t1:.2f} s then {t2:.3f} s")
    m3, _ = timed(geo, "mesh", 3.0, 0.4, os.path.join(d, "a"))
    check("K2 a new size meshes again", len(m3.nodes) != len(m1.nodes), f"{len(m1.nodes)} -> {len(m3.nodes)} nodes")
    step = os.path.join(d, "part.step")

    def write_box(z):
        code = ("import gmsh, sys\ngmsh.initialize()\ngmsh.option.setNumber('General.Terminal', 0)\n"
                f"gmsh.model.occ.addBox(0, 0, 0, 10, 10, {z})\ngmsh.model.occ.synchronize()\n"
                "gmsh.write(sys.argv[1])\ngmsh.finalize()\n")
        subprocess.run([sys.executable, "-c", code, step], check=True, capture_output=True)
    write_box(20)
    gf = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
    f1, _ = timed(gf, "mesh", 3.0, 0.4, os.path.join(d, "f"))
    write_box(40)                                   # same file name, other part
    f2, _ = timed(gf, "mesh", 3.0, 0.4, os.path.join(d, "f"))
    check("K3 a CAD file changed under the same name meshes again",
          float(f2.nodes[:, 2].max()) > 39 and float(f1.nodes[:, 2].max()) < 21,
          f"z max {float(f1.nodes[:, 2].max()):.1f} -> {float(f2.nodes[:, 2].max()):.1f} mm")
    os.environ["SOLVERSTUDIO_NO_MESH_CACHE"] = "1"
    m4, t4 = timed(geo, "mesh", 3.0, 0.4, os.path.join(d, "a"))
    del os.environ["SOLVERSTUDIO_NO_MESH_CACHE"]
    check("K4 SOLVERSTUDIO_NO_MESH_CACHE=1 meshes again", t4 > 0.2, f"{t4:.2f} s")
finally:
    shutil.rmtree(d, ignore_errors=True)

print("ALL PASS" if not fails else "SOME FAIL: " + ", ".join(fails))
sys.exit(0 if not fails else 1)
