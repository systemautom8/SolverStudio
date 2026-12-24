"""Keeping face picks when the CAD file changes (P3), no window.

M1 the same file read again: every face maps to itself ('same'), nothing reported as lost
M2 the plate made longer (200 -> 240 mm) and a hole added (the faces are renumbered by the CAD export): the fixed end
   face, the loaded end face (moved 40 mm) and the top face (resized) are found; the end face is reported 'changed'
M3 a face that is gone (the load face cut away by a chamfer that replaces it): reported NOT FOUND, removed from the
   load, preflight issue names the load
M4 two bodies swapped in the file order: the per-body material follows its body

    python tests/check_cadmap.py
"""
import os
import sys

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from solverstudio.core import mesher  # noqa: E402
from solverstudio.modules import cadmap  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "cadmap")
os.makedirs(OUT, exist_ok=True)
fails = []


def ok(name, cond, msg=""):
    print(f"  {'PASS' if cond else 'FAIL'} {name} {msg}", flush=True)
    if not cond:
        fails.append(name)


def step(name, build):
    import gmsh
    p = os.path.join(OUT, name + ".step")
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add(name)
    build(gmsh.model.occ)
    gmsh.model.occ.synchronize()
    gmsh.write(p)
    gmsh.finalize()
    return p


def tess(path, tag):
    return mesher.run_mesher({"kind": "file", "path": path}, "tess", 1.0, 0.3, os.path.join(OUT, tag))


def face_at(t, p):
    return min(t.faces, key=lambda f: np.linalg.norm(t.nodes[t.face_tris([f])].reshape(-1, 3).mean(0) - p))


def centre(t, f):
    return t.nodes[t.face_tris([f])].reshape(-1, 3).mean(0)


v1 = step("v1", lambda o: o.addBox(0, 0, 0, 200, 30, 3))


def v2b(o):
    a = o.addBox(0, 0, 0, 240, 30, 3)
    c = o.addCylinder(120, 15, -1, 0, 0, 5, 5)
    o.cut([(3, a)], [(3, c)])
v2 = step("v2", v2b)


def v3b(o):
    a = o.addBox(0, 0, 0, 200, 30, 3)
    w = o.addBox(190, -1, -1, 20, 32, 5)          # cuts the end away: the end face at x = 200 is gone (now x = 190)
    o.cut([(3, a)], [(3, w)])
    o.rotate([(3, a)], 0, 0, 0, 0, 0, 1, 0.6)    # and the part is turned, so x = 190 is not where x = 200 was
v3 = step("v3", v3b)
t1, t2, t3 = tess(v1, "t1"), tess(v2, "t2"), tess(v3, "t3")
fx, ld, top = face_at(t1, [0, 15, 1.5]), face_at(t1, [200, 15, 1.5]), face_at(t1, [100, 15, 3])


def study():
    return sm.StructStudy(name="S", type="shell", material={"E": 200, "nu": 0.3},
                          shell={"kind": "shell", "faces": [top], "t": 3.0},
                          fixtures=[sm.Fixture("fixed", [fx], "Base")], loads=[sm.Load("force", [ld], 1.0, [0, 0, -1], "Tip")])


s1 = cadmap.signatures(t1)
st = study()
rep, lost = cadmap.remap(st, s1, cadmap.signatures(tess(v1, "t1b")))
ok("M1 same file: same faces, nothing lost", lost == 0 and st.fixtures[0].faces == [fx] and st.loads[0].faces == [ld]
   and st.shell["faces"] == [top], str(rep))
st = study()
rep, lost = cadmap.remap(st, s1, cadmap.signatures(t2))
cf, cl, ct = centre(t2, st.fixtures[0].faces[0]), centre(t2, st.loads[0].faces[0]), centre(t2, st.shell["faces"][0])
ok("M2 longer plate with a hole: end faces and top found", lost == 0 and abs(cf[0]) < 1e-6 and abs(cl[0] - 240) < 1e-6
   and abs(ct[2] - 3) < 1e-6 and any("Tip" in r and "changed" in r or "moved" in r for r in rep), "\n     " +
   "\n     ".join(rep))
st = study()
rep, lost = cadmap.remap(st, s1, cadmap.signatures(t3))
iss = cadmap.lost_issues(st)
ok("M3 a face cut away: NOT FOUND, refused with the load named", lost >= 1 and not st.loads[0].faces and
   any("Tip" in i for i in iss), "\n     " + "\n     ".join(rep + iss))
two1 = step("two1", lambda o: (o.addBox(0, 0, 0, 10, 10, 10), o.addBox(50, 0, 0, 20, 10, 10)))
two2 = step("two2", lambda o: (o.addBox(50, 0, 0, 20, 10, 10), o.addBox(0, 0, 0, 10, 10, 10)))
ta, tb = tess(two1, "ta"), tess(two2, "tb")
sa, sb = cadmap.signatures(ta), cadmap.signatures(tb)
ext = lambda sg, b: sg["bodies"][int(b)]["hi"][0] - sg["bodies"][int(b)]["lo"][0]   # noqa: E731
big_a = max(ta.bodies, key=lambda b: ext(sa, b))
st = sm.StructStudy(name="B", type="static", body_materials={str(big_a): {"name": "Aluminium"}})
rep, lost = cadmap.remap(st, sa, sb)
nb = int(next(iter(st.body_materials)))
ok("M4 per-body material follows its body", ext(sb, nb) > 15 and nb != int(big_a), f"{big_a} -> {st.body_materials} {rep}")
print("ALL PASS" if not fails else "FAILED: " + " ".join(fails))
sys.exit(1 if fails else 0)
