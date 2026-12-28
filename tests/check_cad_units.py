"""A CAD file arrives at its true size, whatever unit it was saved in (2026-12-25).

Read in the wrong unit a part is 25.4 or 1000 times too small or too large; at the same force its stress is off by 645 or a
million times. STEP and IGES state their unit, STL and BREP do not: New Study read those as millimetres without a word.

  U1  a block of 2 x 3 x 5 units as STEP, declared in millimetres, centimetres, metres, inches and feet (ISO 10303-41
      length units, inch and foot as conversion based units, the way CAD systems write them): the size in mm after import
  U2  the same as IGES (unit flags 2, 10, 6, 1, 4 of the global section, IGES 5.3, section 2.2.4.3)
  U3  the same block as STL (binary, text) and BREP with each unit of the New Study box: the size in mm
  U4  the size shown before loading (core/cadfile.py): binary with a header that begins with "solid", text, 25 MB sampled,
      a damaged file; which sizes are doubted
  U5  the Impact and Flow windows read the same files at the same size (they have mesh programs of their own)
  U6  six parts written by commercial CAD programs, three in inches and three in millimetres (tests/data/nist_step_parts.zip:
      NIST MBE PMI Validation and Conformance Testing Project, https://www.nist.gov/document/nist-pmi-step-files; "The test
      cases, CAD models, and STEP files can be used without any restrictions"). Each file states the volume and the surface
      area its CAD program calculated (geometric validation properties of ISO 10303): the volume and area after import

  U7  files that hold no solid, in all three windows: loose faces as IGES (two blocks, a hollow ball with a ball inside,
      cylinder, torus, a NIST part, faces 0.005 mm apart) and STL files with several closed surfaces become the bodies that
      were drawn (volume, limit 1e-6; 1e-3 with the gap and for the NIST part) with a remark for the user; a missing face, a
      gap of 0.05 mm, bodies that touch along a whole face, damaged files and files without faces are refused in words that
      name the reason and, where there is one, the place; a surface next to a solid is left out and said

The limit is 1e-6 of the size (STL: 1e-5): a change of unit is a multiplication, and the smallest wrong unit, millimetres for
centimetres, is off by a factor of 10. STL coordinates have 24 bits (6e-8), the rest is rounding. U6: 0.1 % of volume and
area. The CAD programs store free-form faces and their edges to 0.01 mm or so, and NIST says the files are "NOT reference
STEP files without any errors"; an inch read as a millimetre is off by a factor of 645 in area and 16387 in volume.

    python tests/check_cad_units.py [u1 u2 u3 u4 u5 u6 u7]"""
import json
import os
import re
import struct
import subprocess
import sys
import zipfile

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
OUT = os.path.join(ROOT, "tests", "_out", "cad_units")
SIZE = np.array([2.0, 3.0, 5.0])
MM = {"mm": 1.0, "cm": 10.0, "m": 1000.0, "inch": 25.4, "foot": 304.8}
fails = []


def ok(name, good, text):
    print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)
    if not good:
        fails.append(name)


# ------------------------------------------------------------------------------------------------- the files
MAKE = """
import gmsh, sys
gmsh.initialize(["-noenv"], interruptible=False)
gmsh.option.setNumber("General.Terminal", 0)
gmsh.model.add("b")
gmsh.model.occ.addBox(10, 20, 30, 2, 3, 5)                 # away from the origin: a wrong unit moves it as well
gmsh.model.occ.synchronize()
for p in sys.argv[1:]:
    gmsh.write(p)
gmsh.finalize()
"""


def base():
    """The block as gmsh writes it: STEP, BREP and IGES in millimetres."""
    os.makedirs(OUT, exist_ok=True)
    f = {e: os.path.join(OUT, f"block.{e}") for e in ("step", "brep", "igs")}
    subprocess.run([sys.executable, "-c", MAKE, f["step"], f["brep"]], check=True, timeout=300)
    return f


def step_in(src, unit):
    """The same numbers with another length unit in the STEP file."""
    s = open(src, encoding="latin-1").read()
    pat = r"#(\d+)\s*=\s*\(\s*LENGTH_UNIT\(\)\s*NAMED_UNIT\(\*\)\s*SI_UNIT\(\.MILLI\.,\.METRE\.\)\s*\);"
    found = re.findall(pat, s)
    assert found, "no length unit in the STEP file"
    if unit in ("cm", "m"):
        s = re.sub(pat, lambda m: m.group(0).replace(".MILLI.", ".CENTI." if unit == "cm" else "$"), s)
    elif unit != "mm":
        name = {"inch": "INCH", "foot": "FOOT"}[unit]
        s = re.sub(pat, lambda m: f"#{m.group(1)} = ( CONVERSION_BASED_UNIT('{name}',#900001) LENGTH_UNIT() NAMED_UNIT(#900003) );", s)
        extra = (f"#900001 = LENGTH_MEASURE_WITH_UNIT(LENGTH_MEASURE({MM[unit]}),#900002);\n"
                 "#900002 = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );\n"
                 "#900003 = DIMENSIONAL_EXPONENTS(1.,0.,0.,0.,0.,0.,0.);\n")
        k = s.rindex("ENDSEC;")
        s = s[:k] + extra + s[k:]
    p = os.path.join(OUT, f"block_{unit}.step")
    with open(p, "w", encoding="latin-1", newline="\n") as fh:
        fh.write(s)
    return p


def iges_in(unit):
    """The block as six ruled surfaces (entity 118), each between two straight lines (110): loose faces without a solid,
    as many IGES files arrive."""
    flag, name = {"mm": (2, "2HMM"), "cm": (10, "2HCM"), "m": (6, "1HM"), "inch": (1, "2HIN"), "foot": (4, "2HFT")}[unit]
    x0 = np.array([10.0, 20.0, 30.0])
    c = np.array([x0 + SIZE * [i, j, k] for k in (0, 1) for j in (0, 1) for i in (0, 1)])
    quads = [(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 4, 5), (2, 3, 6, 7), (0, 2, 4, 6), (1, 3, 5, 7)]
    ents = []                                               # (type, parameters)
    for a, b, d, e in quads:
        i1 = 2 * len(ents) + 1
        ents.append((110, [*c[a], *c[b]]))
        ents.append((110, [*c[d], *c[e]]))
        ents.append((118, [i1, i1 + 2, 0, 1]))

    def num(v):
        return str(v) if isinstance(v, int) else f"{v:.6f}"
    glob = (f"1H,,1H;,5Hblock,9Hblock.igs,4Htest,4Htest,32,38,6,308,15,5Hblock,1.0,{flag},{name},1,0.01,"
            "15H20261225.120000,1.0E-6,100.0,4Htest,4Htest,11,0,15H20261225.120000;")
    G = [glob[i:i + 72] for i in range(0, len(glob), 72)]
    P, D = [], []
    for n, (typ, par) in enumerate(ents):
        text = ",".join([str(typ)] + [num(v) for v in par]) + ";"
        rows, line = [], ""
        for tok in re.findall(r"[^,;]+[,;]", text):
            if len(line) + len(tok) > 64:
                rows.append(line)
                line = ""
            line += tok
        rows.append(line)
        start = len(P) + 1
        P += [f"{r:<64s}{2 * n + 1:8d}P" for r in rows]
        D.append(f"{typ:8d}{start:8d}{0:8d}{0:8d}{0:8d}{0:8d}{0:8d}{0:8d}{'00000000':>8s}D")
        D.append(f"{typ:8d}{0:8d}{0:8d}{len(rows):8d}{0:8d}{'':8s}{'':8s}{'':8s}{0:8d}D")
    out = [f"{'A block for a unit test':<72s}S{1:7d}"]
    out += [f"{g:<72s}G{i + 1:7d}" for i, g in enumerate(G)]
    out += [f"{d}{i + 1:7d}" for i, d in enumerate(D)] + [f"{p}{i + 1:7d}" for i, p in enumerate(P)]
    out.append(f"S{1:7d}G{len(G):7d}D{len(D):7d}P{len(P):7d}{'':40s}T{1:7d}")
    p = os.path.join(OUT, f"block_{unit}.igs")
    with open(p, "w", encoding="ascii", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")
    return p


CORNERS = np.array([[i, j, k] for k in (0, 1) for j in (0, 1) for i in (0, 1)], float)
TRIS = np.array([[0, 2, 1], [1, 2, 3], [4, 5, 6], [5, 7, 6], [0, 1, 4], [1, 5, 4], [2, 6, 3], [3, 6, 7], [0, 4, 2], [2, 4, 6],
                 [1, 3, 5], [3, 7, 5]])


def stl(path, size, binary=True):
    P = CORNERS * size + np.array([10.0, 20.0, 30.0]) * size[0] / SIZE[0]
    if binary:                                              # (many programs begin the header of a binary file with "solid")
        r = np.zeros((len(TRIS), 50), np.uint8)
        r[:, 12:48] = P[TRIS].astype("<f4").reshape(len(TRIS), 9).view(np.uint8).reshape(len(TRIS), 36)
        with open(path, "wb") as fh:
            fh.write(b"solid block, but binary".ljust(80, b" ") + struct.pack("<I", len(TRIS)) + r.tobytes())
    else:
        with open(path, "w", encoding="ascii") as fh:
            fh.write("solid block\n" + "".join(
                "facet normal 0 0 0\n outer loop\n" + "".join(f"  vertex {x:.8e} {y:.8e} {z:.8e}\n" for x, y, z in P[t])
                + " endloop\nendfacet\n" for t in TRIS) + "endsolid block\n")
    return path


# ------------------------------------------------------------------------------------------------- the checks
def loaded(path, scale=1.0, who="solverstudio"):
    """Edge lengths (mm) of the model as this window loads it."""
    geo = {"kind": "file", "path": path, "dims": {}, "scale_to_mm": scale}
    if who == "solverstudio":
        from solverstudio.core import mesher
        t = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "tess"))
    elif who == "impact":
        from impactstudio import mesher
        t = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "tess_impact"))
    else:
        from flowstudio import geometry
        t = geometry.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(OUT, "tess_flow"))
    return np.ptp(np.asarray(t.nodes, float), axis=0)


def compare(name, what, got, want, tol=1e-6):
    err = float(np.abs(np.asarray(got) / want - 1.0).max())
    ok(name, err <= tol, f"{what}: {got[0]:.6g} x {got[1]:.6g} x {got[2]:.6g} mm, off by {err:.1e} (limit {tol:g})")


def u1(f):
    for unit in MM:
        compare("U1", f"STEP in {unit}", loaded(step_in(f["step"], unit)), SIZE * MM[unit])


def u2(_f):
    for unit in MM:
        try:
            got = loaded(iges_in(unit))
        except Exception as e:  # noqa: BLE001 - reported as the failure it is
            ok("U2", False, f"IGES in {unit}: {type(e).__name__}: {str(e)[:200]}")
            continue
        compare("U2", f"IGES in {unit}", got, SIZE * MM[unit])


def u3(f):
    from solverstudio.core import cadfile
    b, t = stl(os.path.join(OUT, "block_b.stl"), SIZE), stl(os.path.join(OUT, "block_t.stl"), SIZE, binary=False)
    for label, mm in cadfile.UNITS:
        compare("U3", f"STL (binary) in {label}", loaded(b, mm), SIZE * mm, 1e-5)
    compare("U3", "STL (text) in inches", loaded(t, 25.4), SIZE * 25.4, 1e-5)
    compare("U3", "BREP in inches", loaded(f["brep"], 25.4), SIZE * 25.4)


def u4(_f):
    from solverstudio.core import cadfile
    tiny = SIZE / 100.0                                     # 0.02 x 0.03 x 0.05
    a = cadfile.stl_size(stl(os.path.join(OUT, "tiny_b.stl"), tiny))
    b = cadfile.stl_size(stl(os.path.join(OUT, "tiny_t.stl"), tiny, binary=False))
    ok("U4", np.allclose(a, tiny, rtol=1e-5) and np.allclose(b, tiny, rtol=1e-6), f"size before loading: binary {a}, text {b}")
    big = os.path.join(OUT, "big.stl")
    P = np.random.default_rng(1).random((1_800_000, 3)) * [100.0, 50.0, 20.0]
    r = np.zeros((600_000, 50), np.uint8)
    r[:, 12:48] = P.astype("<f4").reshape(-1, 9).view(np.uint8).reshape(-1, 36)
    with open(big, "wb") as fh:
        fh.write(b" " * 80 + struct.pack("<I", len(r)) + r.tobytes())
    c = cadfile.stl_size(big)
    os.remove(big)
    ok("U4", c is not None and np.allclose(c, [100, 50, 20], rtol=1e-3), f"30 MB, sampled: {c}")
    bad = os.path.join(OUT, "bad.stl")
    with open(bad, "wb") as fh:
        fh.write(b"this is no STL file" * 40)
    ok("U4", cadfile.stl_size(bad) is None and cadfile.stl_size(os.path.join(OUT, "gone.stl")) is None,
       "a damaged and a missing file give no size")
    d = [cadfile.doubtful(tiny, 1.0), cadfile.doubtful(tiny, 1000.0), cadfile.doubtful(SIZE, 1.0), cadfile.doubtful(SIZE, 25400.0)]
    ok("U4", d == [True, False, False, True], f"doubted: 0.05 mm {d[0]}, 50 mm {d[1]}, 5 mm {d[2]}, 127 m {d[3]}")
    s = [cadfile.states_unit(p) for p in ("a.STEP", "a.igs", "C:/x/a.stl", "a.BREP ", "a.brp")]
    ok("U4", s == [True, True, False, False, False], f"states its unit: STEP {s[0]}, IGES {s[1]}, STL {s[2]}, BREP {s[3]}, BRP {s[4]}")


def u5(f):
    inch, b = step_in(f["step"], "inch"), stl(os.path.join(OUT, "block_b.stl"), SIZE)
    for who in ("impact", "flow"):
        compare("U5", f"{who} window, STEP in inches", loaded(inch, 1.0, who), SIZE * 25.4)
        compare("U5", f"{who} window, STL in inches", loaded(b, 25.4, who), SIZE * 25.4, 1e-5)
        compare("U5", f"{who} window, IGES in inches", loaded(iges_in("inch"), 1.0, who), SIZE * 25.4)


IMPORTED = """
import gmsh, json, sys
sys.path.insert(0, sys.argv[1])
from solverstudio.core import mesher
gmsh.initialize(["-noenv"], interruptible=False)
gmsh.option.setNumber("General.Terminal", 0)
for p in sys.argv[2:]:
    gmsh.clear()
    gmsh.model.add("m")
    mesher._build(gmsh, {"kind": "file", "path": p, "dims": {}, "scale_to_mm": 1.0})
    v = [gmsh.model.occ.getMass(3, t) for _d, t in gmsh.model.getEntities(3)]
    a = [gmsh.model.occ.getMass(2, t) for _d, t in gmsh.model.getEntities(2)]
    print("RESULT", json.dumps([p, len(v), sum(v), len(a), sum(a)]))
gmsh.finalize()
"""


# the files of U7, drawn with the CAD kernel and written without their solids
LOOSE = """
import gmsh, os, sys
out, nist = sys.argv[1:3]
gmsh.initialize(["-noenv"], interruptible=False)
gmsh.option.setNumber("General.Terminal", 0)
occ = gmsh.model.occ

def save(name, draw, drop=(), keep=False):
    gmsh.clear()
    gmsh.model.add("a")
    draw()
    occ.synchronize()
    if not keep:
        occ.remove(gmsh.model.getEntities(3))
        occ.synchronize()
    if drop:
        occ.remove([(2, f) for f in drop], recursive=True)
        occ.synchronize()
    gmsh.write(os.path.join(out, name))

def hollow():
    occ.cut([(3, occ.addSphere(0, 0, 0, 10))], [(3, occ.addSphere(1, 0, 0, 6))])

def nested():
    hollow()
    occ.addSphere(1, 0, 0, 3)

def lid(gap):
    occ.addBox(0, 0, 0, 10, 10, 10)
    occ.synchronize()
    top = [f for _d, f in gmsh.model.getEntities(2) if abs(occ.getCenterOfMass(2, f)[2] - 10) < 1e-6]
    occ.remove(gmsh.model.getEntities(3))
    occ.translate(occ.copy([(2, top[0])]), 0, 0, gap)
    occ.remove([(2, top[0])])

def pair(x, a, b, c, y=0.0, z=0.0):
    occ.addBox(0, 0, 0, 10, 10, 10)
    occ.addBox(x, y, z, a, b, c)

save("two.igs", lambda: pair(20, 5, 5, 5))
save("two.brep", lambda: pair(20, 5, 5, 5))
save("hollow.igs", hollow)
save("nested.igs", nested)
save("cylinder.igs", lambda: occ.addCylinder(0, 0, 0, 0, 0, 30, 7))
save("torus.igs", lambda: occ.addTorus(0, 0, 0, 20, 5))
save("gap.igs", lambda: lid(0.005), keep=True)
save("wide_gap.igs", lambda: lid(0.05), keep=True)
save("open.igs", lambda: occ.addBox(0, 0, 0, 10, 10, 10), drop=[1])
save("touch.igs", lambda: pair(10, 5, 10, 10))
save("touch_inside.igs", lambda: pair(10, 4, 4, 4, 3, 3))
save("with_surface.step", lambda: (occ.addBox(0, 0, 0, 10, 10, 10), occ.addRectangle(30, 0, 0, 8, 8)), keep=True)
save("lines.igs", lambda: occ.addLine(occ.addPoint(0, 0, 0), occ.addPoint(9, 9, 9)), keep=True)
gmsh.option.setString("Geometry.OCCTargetUnit", "MM")
save("nist.igs", lambda: occ.importShapes(nist))
gmsh.finalize()
"""

BUILT = """
import gmsh, importlib, json, sys
import numpy as np
sys.path.insert(0, sys.argv[1])
m = importlib.import_module(sys.argv[2])
gmsh.initialize(["-noenv"], interruptible=False)
gmsh.option.setNumber("General.Terminal", 0)
for a in sys.argv[3:]:
    path, scale = a.rsplit("|", 1)
    gmsh.clear()
    gmsh.model.add("m")
    try:
        if "flow" in sys.argv[2]:
            notes = []
            m._build(gmsh, {"kind": "file", "path": path, "dims": {}, "scale_to_mm": float(scale)}, notes=notes)
        else:
            notes = m._build(gmsh, {"kind": "file", "path": path, "dims": {}, "scale_to_mm": float(scale)})
        v = []
        if path.endswith(".stl"):
            gmsh.model.mesh.generate(3)
        for _d, t in gmsh.model.getEntities(3):
            if path.endswith(".stl"):
                kinds, _e, nodes = gmsh.model.mesh.getElements(3, t)
                tags, xyz, _u = gmsh.model.mesh.getNodes()
                at = {int(k): i for i, k in enumerate(tags)}
                p = np.asarray(xyz).reshape(-1, 3)[[at[int(k)] for k in nodes[0]]].reshape(-1, 4, 3)
                v.append(float(np.abs(np.linalg.det(p[:, 1:] - p[:, :1])).sum() / 6))
            else:
                v.append(gmsh.model.occ.getMass(3, t))
        print("RESULT", json.dumps([path, v, " ".join(notes)]))
    except RuntimeError as e:
        print("RESULT", json.dumps([path, None, str(e)]))
gmsh.finalize()
"""


def cube(at, a, inward=False):
    t = (CORNERS * a + at)[TRIS]
    return t[:, ::-1] if inward else t


def shells(name, *parts):
    t = np.concatenate(parts)
    r = np.zeros((len(t), 50), np.uint8)
    r[:, 12:48] = t.astype("<f4").reshape(-1, 9).view(np.uint8).reshape(-1, 36)
    with open(os.path.join(OUT, name), "wb") as fh:
        fh.write(b" " * 80 + struct.pack("<I", len(t)) + r.tobytes())


def u7(_f):
    from concurrent.futures import ThreadPoolExecutor
    with zipfile.ZipFile(os.path.join(ROOT, "tests", "data", "nist_step_parts.zip")) as z:
        nist = os.path.join(OUT, "nist_ftc_09_asme1_rd.stp")
        with open(nist, "wb") as fh:
            fh.write(z.read("nist_ftc_09_asme1_rd.stp"))
    subprocess.run([sys.executable, "-c", LOOSE, OUT, nist], check=True, timeout=600, stdout=subprocess.DEVNULL)
    shells("s_two.stl", cube(0, 10), cube([20, 0, 0], 5))
    shells("s_hollow.stl", cube(0, 10), cube(3, 4, True))
    shells("s_nested.stl", cube(0, 10), cube(2, 6, True), cube(4, 2))
    shells("s_inward.stl", cube(0, 10, True))
    shells("s_open.stl", cube(0, 10)[:-1])
    shells("s_touch.stl", cube(0, 10), cube([10, 0, 0], 10))
    shells("s_none.stl", np.zeros((0, 3, 3)))
    for n in ("damaged.step", "damaged.igs", "damaged.stl"):
        with open(os.path.join(OUT, n), "w") as fh:
            fh.write("this is no CAD file\n" * 40)
    ball, core, inch = 4 / 3 * np.pi * (1000 - 216), 4 / 3 * np.pi * 27, 25.4 ** 3
    # file, mm per unit, volumes of the bodies in mm3 (None: refused), limit, words of the remark or the refusal
    cases = [("two.igs", 1, [1000, 125], 1e-6, "12 loose faces and no solid. They were joined into 2 solid bodies. Volume 1125 mm³"),
             ("two.brep", 25.4, [1000 * inch, 125 * inch], 1e-6, "joined into 2 solid bodies"),
             ("hollow.igs", 1, [ball], 1e-6, "one solid body with 1 closed cavity"),
             ("nested.igs", 1, [ball, core], 1e-6, "2 solid bodies with 1 closed cavity"),
             ("cylinder.igs", 1, [np.pi * 49 * 30], 1e-6, "3 loose faces and no solid. They were joined into one solid body"),
             ("torus.igs", 1, [2 * np.pi ** 2 * 20 * 25], 1e-6, "1 loose face and no solid. It was made into one solid body"),
             ("gap.igs", 1, [1000], 1e-3, "gaps of up to 0.01 mm between them were closed"),
             ("wide_gap.igs", 1, None, 0, "8 edges belong to one face only"),
             ("open.igs", 1, None, 0, "4 edges belong to one face only, for example at (0, "),
             ("touch.igs", 1, None, 0, "bodies that touch"),
             ("touch_inside.igs", 1, [1000, 64], 1e-6, "joined into 2 solid bodies"),
             ("with_surface.step", 1, [1000], 1e-6, "also holds 1 loose face that belongs to no solid. It was left out"),
             ("lines.igs", 1, None, 0, "holds no faces"),
             ("nist.igs", 1, [136445.105], 1e-3, "158 loose faces and no solid. They were joined into one solid body"),
             ("damaged.step", 1, None, 0, "damaged.step could not be read"),
             ("damaged.igs", 1, None, 0, "damaged.igs could not be read")]
    solid = [("s_two.stl", 1, [1000, 125], 1e-6, "2 closed surfaces: 2 bodies"),
             ("s_hollow.stl", 1, [936], 1e-6, "2 closed surfaces: one body with 1 closed cavity"),
             ("s_nested.stl", 25.4, [784 * inch, 8 * inch], 1e-5, "3 closed surfaces: 2 bodies with 1 closed cavity"),
             ("s_inward.stl", 1, [1000], 1e-6, ""),
             ("s_open.stl", 1, None, 0, "3 edges belong to one triangle only"),
             ("s_touch.stl", 1, None, 0, "bodies that touch"),
             ("s_none.stl", 1, None, 0, "holds no triangles"),
             ("damaged.stl", 1, None, 0, "damaged.stl")]
    # (the flow window has rules of its own for several surfaces in an STL: check_flow_setup)
    lists = {"solverstudio.core.mesher": cases + solid, "impactstudio.mesher": cases + solid, "flowstudio.geometry": cases}

    def window(name):
        args = [f"{os.path.join(OUT, c[0])}|{c[1]}" for c in lists[name]]
        r = subprocess.run([sys.executable, "-c", BUILT, ROOT, name, *args], capture_output=True, text=True, timeout=1200, encoding="utf-8",
                           env=dict(os.environ, PYTHONIOENCODING="utf-8"))
        got = {}
        for line in r.stdout.splitlines():
            if line.startswith("RESULT"):
                p, v, said = json.loads(line[7:])
                got[os.path.basename(p)] = (v, said)
        return got, (r.stderr or r.stdout)[-500:]
    with ThreadPoolExecutor(3) as ex:
        done = dict(zip(lists, ex.map(window, lists)))
    for name, (got, tail) in done.items():
        who = name.split(".")[0]
        for n, _s, want, tol, words in lists[name]:
            if n not in got:
                ok("U7", False, f"{who}, {n}: no answer: {tail}")
                continue
            v, said = got[n]
            if want is None:
                ok("U7", v is None and words in said, f"{who}, {n}: " + (f"refused: {said}" if v is None else f"accepted, {v} mm3"))
                continue
            err = max(abs(a / b - 1) for a, b in zip(sorted(v), sorted(want))) if v and len(v) == len(want) else np.inf
            ok("U7", err <= tol and words in said, f"{who}, {n}: {len(v or [])} bodies, volume off by {err:.1e} (limit {tol:g}); {said or 'no remark'}")


def u6(_f):
    files, stated = [], {}
    with zipfile.ZipFile(os.path.join(ROOT, "tests", "data", "nist_step_parts.zip")) as z:
        for n in sorted(z.namelist()):
            assert re.fullmatch(r"[a-z0-9_\-]+\.stp", n)
            text = z.read(n).decode("latin-1")
            p = os.path.join(OUT, n)
            with open(p, "w", encoding="latin-1", newline="") as fh:
                fh.write(text)
            inch = bool(re.search(r"CONVERSION_BASED_UNIT\s*\(\s*'INCH'", text))
            num = r"\s*\(\s*([-+0-9.Ee]+)"
            files.append(p)
            stated[os.path.normcase(p)] = (n, 25.4 if inch else 1.0,
                                           float(re.search("'volume measure'\\s*,\\s*VOLUME_MEASURE" + num, text)[1]),
                                           float(re.search("'surface area measure'\\s*,\\s*AREA_MEASURE" + num, text)[1]))
    r = subprocess.run([sys.executable, "-c", IMPORTED, ROOT, *files], capture_output=True, text=True, timeout=1200)
    seen = 0
    for line in r.stdout.splitlines():
        if line.startswith("RESULT"):
            p, bodies, v, faces, a = json.loads(line[7:])
            n, mm, v0, a0 = stated[os.path.normcase(p)]
            ev, ea = v / (v0 * mm ** 3) - 1.0, a / (a0 * mm ** 2) - 1.0
            seen += 1
            ok("U6", bodies == 1 and abs(ev) <= 1e-3 and abs(ea) <= 1e-3,
               f"{n} ({'inch' if mm > 1 else 'mm'}): {bodies} body, {faces} faces, volume {v:.7g} mm3, off by {ev:+.1e}, "
               f"area {a:.7g} mm2, off by {ea:+.1e} (limit 1e-3)")
    if seen != len(files):
        ok("U6", False, f"{seen} of {len(files)} files were read: {(r.stderr or r.stdout)[-600:]}")


if __name__ == "__main__":
    run = {"u1": u1, "u2": u2, "u3": u3, "u4": u4, "u5": u5, "u6": u6, "u7": u7}
    files = base()
    for k in [a.lower() for a in sys.argv[1:]] or list(run):
        run[k](files)
    print("ALL PASS" if not fails else f"FAILED: {', '.join(fails)}")
    sys.exit(1 if fails else 0)
