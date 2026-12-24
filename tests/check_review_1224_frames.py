"""Frames (beams from solid members) - checks for the code review of 2026-12-24.

R1 three members meeting at a corner share ONE joint node (pairwise joints left the third member unconnected);
R2 a uniform pressure on a round bar's whole side face has zero net force (one normal gave 314 N);
R3 a uniform pressure on a side face is shared by tributary length: end nodes half a share, the total exact;
R4 a tube mitred at both ends (SOLIDWORKS' default corner treatment) is accepted, its beam length = V / A;
R5 a face covering part of a member loads only the nodes along that part.
"""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.modules.shells import members  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "review_frames")
os.makedirs(OUT, exist_ok=True)
fails = []


def check(name, ok, msg):
    print(f"{name}: {'PASS' if ok else 'FAIL'}  {msg}")
    if not ok:
        fails.append(name)


def step(name, build):
    import gmsh
    path = os.path.join(OUT, name + ".step")
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add(name)
    build(gmsh.model.occ)
    gmsh.model.occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()
    return {"kind": "file", "path": path, "dims": {}, "scale_to_mm": 1.0, "fragment": True}


def faces_of(geo):
    """{face tag: centre} as the members child will see them."""
    import gmsh
    from solverstudio.core.mesher import _build
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
    _build(gmsh, geo)
    gmsh.model.occ.synchronize()
    c = {tg: np.array(gmsh.model.occ.getCenterOfMass(2, tg)) for _d, tg in gmsh.model.getEntities(2)}
    gmsh.finalize()
    return c


def near(c, p):
    return min(c, key=lambda t: np.linalg.norm(c[t] - np.asarray(p, float)))


def total(d):
    return np.sum([f["F"][:3] for f in d["forces"]], axis=0) if d["forces"] else np.zeros(3)


# R1 corner: rail along X on top, rail along Y butting against it, leg below the corner
def corner(occ):
    a = occ.addBox(0, 0, 480, 500, 20, 20)
    b = occ.addBox(0, 20, 480, 20, 480, 20)
    c = occ.addBox(0, 0, 0, 20, 20, 480)
    occ.fragment([(3, a)], [(3, b), (3, c)])


g = step("corner", corner)
d = members.build(g, [], 50.0, [], [], os.path.join(OUT, "w_corner"))
nodesets = [set(np.asarray(c).ravel().tolist()) for c in d["conns"]]
shared = set.intersection(*nodesets)
check("R1", len(shared) == 1 and d["joints"] == 1,
      f"{len(d['conns'])} members, joints {d['joints']}, node(s) shared by all three: {sorted(shared)}")

# R2 round bar, pressure on its whole side face
g = step("bar", lambda occ: occ.addCylinder(0, 0, 0, 500, 0, 0, 10))
c = faces_of(g)
side = max(c, key=lambda t: abs(c[t][0] - 250) < 1 and 1 or 0)
d = members.build(g, [], 50.0, [], [{"kind": "pressure", "faces": [side], "value": 0.01, "direction": [0, 0, -1],
                                      "name": "p"}], os.path.join(OUT, "w_bar"))
F = total(d)
check("R2", np.linalg.norm(F) < 1e-6 * 0.01 * 2 * np.pi * 10 * 500, f"net force {np.round(F, 6)} N (want 0)")

# R3 square bar 20 x 20 x 1000, pressure 0.01 MPa on its top face: 200 N down, 10 elements
g = step("sq", lambda occ: occ.addBox(0, 0, 0, 1000, 20, 20))
c = faces_of(g)
top = near(c, [500, 10, 20])
d = members.build(g, [], 100.0, [], [{"kind": "pressure", "faces": [top], "value": 0.01, "direction": [0, 0, -1],
                                      "name": "p"}], os.path.join(OUT, "w_sq"))
fz = {f["nodes"][0]: f["F"][2] for f in d["forces"]}
x = {n: d["nodes"][n][0] for n in fz}
ends = [fz[n] for n in fz if min(x[n], 1000 - x[n]) < 1e-6]
mid = [fz[n] for n in fz if min(x[n], 1000 - x[n]) > 1e-6]
check("R3", abs(sum(fz.values()) + 200) < 1e-6 and np.allclose(ends, -10) and np.allclose(mid, -20),
      f"total {sum(fz.values()):.6f} N (want -200), end nodes {np.round(ends, 6)} (want -10), "
      f"interior {np.round(sorted(set(np.round(mid, 9))), 6)} (want -20)")


# R4 40 x 40 x 3 tube, 500 long on its axis, mitred 45 deg at both ends
def mitred(occ):
    o = occ.addBox(-20, -20, -20, 540, 40, 40)
    i = occ.addBox(-30, -17, -17, 560, 34, 34)
    t, _ = occ.cut([(3, o)], [(3, i)])
    # half-spaces: keep x - (z + 20) >= -20 at the left end ... planes through the corners of the 500 mm centreline
    big = 2000
    left = occ.addBox(-big, -big, -big, big, 2 * big, 2 * big)          # x < 0
    occ.rotate([(3, left)], 0, 0, 0, 0, 1, 0, -np.pi / 4)
    right = occ.addBox(500, -big, -big, big, 2 * big, 2 * big)          # x > 500
    occ.rotate([(3, right)], 500, 0, 0, 0, 1, 0, np.pi / 4)
    occ.cut(t, [(3, left), (3, right)])


g = step("mitred", mitred)
try:
    d = members.build(g, [], 50.0, [], [], os.path.join(OUT, "w_mitred"))
    L = d["members"][0]["L"]
    check("R4", abs(L - 500) < 2.0, f"accepted, beam length {L:.2f} mm (centreline 500)")
except Exception as e:  # noqa: BLE001
    check("R4", False, f"refused: {e}")

# R5 a pad face over the middle 200 mm of a bar: only nodes there are loaded
def padded(occ):
    a = occ.addBox(0, 0, 0, 1000, 20, 20)
    occ.fragment([(3, a)], [(2, occ.addRectangle(400, 0, 20, 200, 20))])


g = step("pad", padded)
c = faces_of(g)
pad = near(c, [500, 10, 20])
d = members.build(g, [], 50.0, [], [{"kind": "force", "faces": [pad], "value": 100.0, "direction": [0, 0, -1],
                                      "name": "f"}], os.path.join(OUT, "w_pad"))
xs = [d["nodes"][f["nodes"][0]][0] for f in d["forces"]]
check("R5", min(xs) >= 400 - 1e-6 and max(xs) <= 600 + 1e-6 and abs(total(d)[2] + 100) < 1e-9,
      f"loaded nodes x {min(xs):.1f} .. {max(xs):.1f} (want 400 .. 600), total {total(d)[2]:.6f} N")

print("ALL PASS" if not fails else "FAILED: " + ", ".join(fails))
sys.exit(1 if fails else 0)
