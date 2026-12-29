"""Setting up a liquid-flow study: what the program changes, refuses and says before it solves (no solver, about a minute).

The parts are written as STEP files by Gmsh/OpenCASCADE here and loaded the way the window loads them.
  S1 hair-thin faces: a chamfer of 0.005 mm is removed and the study says so in words (it was only printed); the riser of a
     0.005 mm step cannot be removed, and the study says that (the program said "Removed 1" and left it)
  S2 a channel 5 um deep keeps its inlet and outlet: at an absolute width of 0.01 mm its own ends were 'hair-thin' and removed
  S3 a fluid volume in two touching halves is one volume: the face between them was a wall in the middle of the pipe
  S4 two fluid volumes that do not touch are refused by name (before the run)
  S5 SU2's mesher sees the same faces under the same numbers as OpenFOAM's (S1, S3 and a plain part)
  S6 viscosity limits of a power-law fluid are the ones in the window: K = 1000 typed over the library's example stays 1000,
     and a study saved before the limits were shown loses them
  S7 refused before the run, with what to do instead: a turbulence model for a fluid of changing viscosity; such a fluid too
     fast to be laminar; a goal tolerance that stops the run early; OpenFOAM 13 without v2412
  S8 said before the run: 'Laminar only' in a turbulent flow, a flow between laminar and turbulent, a turbulence model in a
     laminar one, viscosity limits that are reached at the wall
  S9 the distance between walls: slot of 0.5 mm between two chambers of 10 mm, a tapered pipe, two plates outside
  S10 the slot gets cells of its own: as many across as the level promises, but at most 8 times smaller than elsewhere (a
     thinner slot would need half a million cells at level 3). What is missing to 10 across is reported; so it is with a typed
     cell size, which is never changed
  S11 the viscosity cap of a thinning fluid refers to the widest place of the part, not to its inlet
  S12 what a finished run says about itself: y+, missing wall layers, fluid missing from the mesh (from its log files)
  S13 a part that is long across the flow (bar 10 x 10 x 100, wing 100 x 12 x 500): its narrow side gets 12 cells at level 4 (it
     had 2.4 and 0.6), the cell count stays bearable, and fewer than 12 are reported
  S14 the same pipe as STEP, BREP, IGES and as STL in inches; an STL with a hole and one with two pipes are refused
  S15 a fluid that cannot exist is refused in the dialog and before a run (Carreau with its two viscosities swapped or 0 at
     rest, a negative yield stress); a paste's viscosity cap is automatic, and one typed too low is reported with what it costs
  S16 'Inside the part' of a housing in two halves (tube r 5 / 7 x 20, split along its axis): the bore, pi 5^2 20 = 1570.8 mm3, with
     two lids of 78.54 mm2; with a gap of 0.2 mm between the halves it is refused, and the message names the gap
  S17 OpenFOAM's gradients: a laminar flow takes the shear rate of its viscosity model from the plain one (the limited one is too
     small beside the walls: pastes lost 11 to 26 % too much pressure, 2026-12-28), a turbulent flow keeps the limited one its
     wall functions are checked with (Spalart-Allmaras: +2.5 % with it, +12.3 % without); convection is limited in both
  S18 an STL pipe whose ends the import cuts in two: one half as the inlet is reported (half of the flow would come in, and both
     solvers would agree on it, 2026-12-29); the whole end, and the whole ends of a STEP pipe, are not
Exit code 0 = every check passed. Arguments: names of single checks (S3 S7).
"""
import json
import math
import os
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import numpy as np  # noqa: E402
from flowstudio import case, fluids, foam, geometry, model, pipeline  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "flow_setup")

MAKE = r'''
import sys, gmsh
out = sys.argv[1]
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
gmsh.option.setNumber("Geometry.OCCUnionUnify", 1)
occ = gmsh.model.occ
def save(name):
    occ.synchronize(); gmsh.write(f"{out}/{name}.step"); gmsh.clear()
# S1 a duct 10 x 10 x 40 whose top has a step of 0.005 mm across the middle (what a sloppy export leaves)
a = occ.addBox(0, 0, 0, 10, 10, 20); b = occ.addBox(0, 0, 20, 10, 10.005, 20)
occ.fuse([(3, a)], [(3, b)]); save("strip")
# S1 the same duct with one edge broken by 0.005 mm: the prism that is cut off, 5 um along both sides
import math
a = occ.addBox(0, 0, 0, 10, 10, 40)
p = [occ.addPoint(x, y, -1) for x, y in ((0.005, -1), (-1, -1), (-1, 0.005), (0, 0.005), (0.005, 0))]
s = occ.addPlaneSurface([occ.addCurveLoop([occ.addLine(p[i], p[(i + 1) % 5]) for i in range(5)])])
occ.cut([(3, a)], [e for e in occ.extrude([(2, s)], 0, 0, 42) if e[0] == 3]); save("edge")
# S14 one pipe in four formats
occ.addCylinder(0, 0, 0, 0, 0, 40, 5); occ.synchronize(); gmsh.write(f"{out}/tube.brep"); gmsh.write(f"{out}/tube.iges")
save("tube")
# S2 a channel 1 mm wide, 0.005 mm deep, 10 mm long
occ.addBox(0, 0, 0, 1, 0.005, 10); save("micro")
# S3 a pipe in two halves that touch
occ.addCylinder(0, 0, 0, 0, 0, 20, 5); occ.addCylinder(0, 0, 20, 0, 0, 20, 5); save("halves")
# S4 two pipes side by side
occ.addCylinder(0, 0, 0, 0, 0, 40, 5); occ.addCylinder(20, 0, 0, 0, 0, 40, 5); save("apart")
# S9/S10 chamber 10 x 10 x 10, slot 0.5 high and 5 long, chamber (width 10 throughout)
a = occ.addBox(0, 0, 0, 10, 10, 10); b = occ.addBox(10, 4.75, 0, 5, 0.5, 10); c = occ.addBox(15, 0, 0, 10, 10, 10)
occ.fuse([(3, a)], [(3, b), (3, c)]); save("slot")
occ.addCone(0, 0, 0, 0, 0, 40, 5, 1); save("taper")
occ.addBox(0, 0, 0, 20, 1, 20); occ.addBox(0, 4, 0, 20, 1, 20); save("plates")
# S11 a pipe of 4 mm into a chamber of 40 mm
a = occ.addCylinder(0, 0, 0, 0, 0, 20, 2); b = occ.addCylinder(0, 0, 20, 0, 0, 40, 20); c = occ.addCylinder(0, 0, 60, 0, 0, 20, 2)
occ.fuse([(3, a)], [(3, b), (3, c)]); save("chamber")
# S16 a tube split along its axis, the halves touching and 0.2 mm apart
for name, gap in (("housing", 0.0), ("housing_gap", 0.1)):
    tube, _ = occ.cut([(3, occ.addCylinder(0, 0, 0, 0, 0, 20, 7))], [(3, occ.addCylinder(0, 0, 0, 0, 0, 20, 5))])
    up = occ.addBox(-8, gap, -1, 16, 8, 22); down = occ.addBox(-8, -8 - gap, -1, 16, 8, 22)
    occ.intersect(occ.copy(tube), [(3, up)]); occ.intersect(tube, [(3, down)]); save(name)
gmsh.finalize()
'''
bad = []


def check(name, ok, text=""):
    print(f"  {'pass' if ok else 'FAIL'}  {name}  {text}", flush=True)
    if not ok:
        bad.append(name)
    return ok


def steps():
    if not all(os.path.isfile(os.path.join(OUT, f)) for f in ("chamber.step", "edge.step", "tube.iges", "housing_gap.step")):
        shutil.rmtree(OUT, ignore_errors=True)
        os.makedirs(OUT)
        p = subprocess.run([sys.executable, "-c", MAKE, OUT.replace("\\", "/")], capture_output=True, text=True, timeout=300)
        assert p.returncode == 0, p.stderr[-1500:]


def study(name, kind="internal", **mesh):
    st = model.Study(name=name, type=kind)
    st.geometry = model.Geometry(kind="file", path=os.path.join(OUT, name + ".step"))
    st.fluid = fluids.Fluid("test", 1000.0, 0.01).to_dict()
    for k, v in mesh.items():
        setattr(st.mesh, k, v)
    return st


def tess(st):
    return pipeline.tessellate(st, os.path.join(OUT, st.name))


def pipe(re=10.0, fluid=None, d=10.0, length=40.0, level=3):
    """A round pipe, water-like liquid, at a Reynolds number: (study, picking surface)."""
    st = model.Study(name="pipe", type="internal")
    st.geometry = model.Geometry(kind="cylinder", dims={"r": d / 2, "h": length})
    f = fluid or fluids.Fluid("test", 1000.0, 0.001)
    st.fluid = f.to_dict()
    st.mesh.level = level
    t = tess(st)
    st.boundaries = [model.Boundary("inlet_velocity", [t.find_face([0, 0, 0])], re * f.viscosity / f.density / (d * 1e-3), "Inlet"),
                     model.Boundary("outlet_pressure", [t.find_face([0, 0, length])], 0.0, "Outlet")]
    return st, t


def notes(t):
    return " ".join(getattr(t, "notes", None) or [])


def raised(fn):
    try:
        fn()
    except Exception as e:  # noqa: BLE001
        return f"{type(e).__name__}: {e}"
    return ""


def write_case(st, t):
    d = os.path.join(OUT, "case")
    pl = case.write_case(st, t, d, 1)
    return pl, d


# ------------------------------------------------------------------------------------------------ geometry
def S1():
    t = tess(study("edge"))
    check("S1 the broken edge is gone", len(t.faces) == 6, f"{len(t.faces)} faces")
    check("S1 and the study says so", "removed and the gap closed" in notes(t), notes(t) or "(not a word)")
    t = tess(study("strip"))
    check("S1 a riser between two parallel faces stays, and the study says that", len(t.faces) == 8
          and "could not be removed" in notes(t) and "gap closed" not in notes(t), f"{len(t.faces)} faces; {notes(t) or '(not a word)'}")


def S2():
    t = tess(study("micro"))
    ends = [t.face_area([t.find_face(p)]) for p in ([0.5, 0.0025, 0], [0.5, 0.0025, 10])]
    check("S2 all 6 faces of the channel are there", len(t.faces) == 6, f"{len(t.faces)} faces")
    check("S2 its ends are 1 x 0.005 mm", all(abs(a / 0.005 - 1) < 1e-6 for a in ends), f"areas {ends} mm2")


def S3():
    t = tess(study("halves"))
    z = np.array([t.face_centroid(f)[2] for f in t.faces])
    vol, _a = case.closed_volume_area(t)
    check("S3 no face across the pipe between the halves", len(t.faces) == 3 and not ((z > 19.9) & (z < 20.1) & (
        np.array([np.ptp(t.nodes[np.unique(t.face_tris([f]))][:, 2]) for f in t.faces]) < 0.1)).any(), f"faces at z = {z.round(2)}")
    check("S3 the whole pipe is there", abs(vol / (math.pi * 25 * 40) - 1) < 0.02, f"{vol:.1f} mm3 of {math.pi * 25 * 40:.1f}")
    check("S3 and the study says that they were joined", "joined into one fluid volume" in notes(t), notes(t) or "(not a word)")


def S4():
    msg = raised(lambda: tess(study("apart")))
    check("S4 two separate fluid volumes are refused", "do not touch" in msg and "separate files" in msg, msg[:300] or "(accepted)")
    st = study("plates", "external")
    t = tess(st)
    check("S4 a flow around two separate bodies is allowed", len(t.faces) == 12, f"{len(t.faces)} faces")


def S5():
    from solverstudio.modules.cfd import su2
    for name, h in (("strip", 3.0), ("halves", 2.5), ("slot", 2.0)):
        st = study(name, cell_size_mm=h)
        t = tess(st)
        ends = {"strip": ([5, 5, 0], [5, 5, 40]), "halves": ([0, 0, 0], [0, 0, 40]), "slot": ([0, 5, 5], [25, 5, 5])}[name]
        st.boundaries = [model.Boundary("inlet_velocity", [t.find_face(ends[0])], 0.01, "Inlet"),
                         model.Boundary("outlet_pressure", [t.find_face(ends[1])], 0.0, "Outlet")]
        pl = case.plan(st, t)
        wd = os.path.join(OUT, name + "_su2")
        shutil.rmtree(wd, ignore_errors=True)
        msg = raised(lambda: su2.make_mesh(st, pl, wd, h_surf=h))
        area = {}
        if not msg:
            area = marker_areas(os.path.join(wd, "mesh.su2"))
        want = {f"bc{i}": t.face_area([b.faces[0]]) for i, b in enumerate(st.boundaries)}
        ok = not msg and all(abs(area.get(k, 0) / v - 1) < 0.02 for k, v in want.items())
        check(f"S5 {name}: inlet and outlet are the same faces in SU2's mesh", ok,
              msg[-200:] or ", ".join(f"{k} {area.get(k, 0):.3f} of {v:.3f} mm2" for k, v in want.items()))


def marker_areas(path):
    """Area (mm2) of every marker of an SU2 mesh file (3-D, triangles)."""
    pts, out, mode, name = [], {}, None, None
    tri = {}
    with open(path) as fh:
        for line in fh:
            s = line.split()
            if not s or s[0].startswith("%"):
                continue
            if "=" in line:
                k, v = (x.strip() for x in line.split("=", 1))
                mode = {"NPOIN": "p", "MARKER_ELEMS": "m"}.get(k)
                if k == "MARKER_TAG":
                    name = v
                    tri[name] = []
                continue
            if mode == "p":
                pts.append([float(c) for c in s[:3]])
            elif mode == "m" and s[0] == "5":
                tri[name].append([int(c) for c in s[1:4]])
    P = np.array(pts) * 1000.0
    for k, v in tri.items():
        T = np.array(v, int)
        if len(T):
            out[k] = float(0.5 * np.linalg.norm(np.cross(P[T[:, 1]] - P[T[:, 0]], P[T[:, 2]] - P[T[:, 0]]), axis=1).sum())
    return out


# ------------------------------------------------------------------------------------------------ fluid
def S6():
    os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
    from PySide6.QtWidgets import QApplication
    from flowstudio.gui.panels import FluidDialog
    app = QApplication.instance() or QApplication(sys.argv[:1])
    st = model.Study(name="paste")
    st.fluid = fluids.get("Shear-thinning example (power law n = 0.5)").to_dict()
    d = FluidDialog(None, st)
    d.K.setValue(1000.0)
    f = d.fluid()
    check("S6 K = 1000 over the library's example", abs(f.apparent_viscosity(1.0) / 1000 - 1) < 1e-9,
          f"{f.apparent_viscosity(1.0):g} Pa s at 1/s")
    seen = [w for k, (_l, w) in d.rows.items() if k in ("mumin", "mumax") and not w.isHidden()]
    check("S6 the limits are fields of the window", len(seen) == 2)
    if len(seen) == 2:
        d.mumax.setValue(50.0)
        check("S6 a limit that is typed is used and kept", fluids.Fluid.from_dict(d.fluid().to_dict()).mu_max == 50.0)
    old = {k: v for k, v in f.to_dict().items() if k != "limits_shown"}
    old.update(mu_min=1e-4, mu_max=100.0)
    check("S6 a limit nobody has seen is dropped from an older study",
          abs(fluids.Fluid.from_dict(old).apparent_viscosity(1.0) / 1000 - 1) < 1e-9)
    d.deleteLater()
    del app


def S7():
    paste = fluids.Fluid("paste", 1000.0, 1.0, "powerLaw", K=1.0, n=0.5)
    st, t = pipe(10.0, paste)
    st.boundaries[0].value = 0.1
    st.solve.turbulence = "turbulent"
    msg = raised(lambda: write_case(st, t))
    check("S7 a turbulence model for a fluid of changing viscosity", "constant viscosity" in msg and "Choose" in msg,
          msg[:300] or "(accepted)")
    st.solve.turbulence = "auto"
    msg = raised(lambda: write_case(st, t))
    check("S7 the same fluid, slow and 'Automatic', runs", not msg, msg[:200])
    st.boundaries[0].value = 20.0
    re = 1000.0 * 20.0 ** 1.5 * 0.01 ** 0.5 / (1.0 * (2.5 / 2) ** 0.5 * 8 ** -0.5)       # Metzner & Reed
    msg = raised(lambda: write_case(st, t))
    check(f"S7 the same fluid at Metzner-Reed Reynolds number {re:.0f}", "turbulent" in msg and "Lower the speed" in msg,
          msg[:300] or "(accepted, solved as laminar)")
    st, t = pipe(10.0)
    st.solve.goal_tolerance = 0.05
    msg = raised(lambda: write_case(st, t))
    check("S7 goals 'converged' at 5 % change", "Calculation Control" in msg, msg[:200] or "(accepted)")
    st.solve.goal_tolerance = 0.001
    os.environ["SOLVERSTUDIO_WSL_DISTRO"] = "none"          # (so that this PC's own v2412 is not remembered from its settings)
    foam._NO_ESI["none"] = True
    try:
        msg = raised(lambda: pipeline.prepare(st, os.path.join(OUT, "of13"), {"distro": "none", "bashrc": "none", "version": "13",
                                                                              "cores": 1}, tess=t))
    finally:
        del os.environ["SOLVERSTUDIO_WSL_DISTRO"]
    check("S7 OpenFOAM 13 without v2412", "v2412" in msg and "Help > Solvers" in msg, msg[:300] or "(accepted)")


def said(st, t):
    return " ".join(case.plan(st, t).get("cautions") or [])


def S8():
    st, t = pipe(20000.0)
    st.solve.turbulence = "laminar"
    s = said(st, t)
    # smooth pipe (Colebrook): Darcy f = 0.0259 against 64 / Re = 0.0032, a factor of 8.1
    check("S8 'Laminar only' at Re 20,000", "turbulent there" in s and "8.1 times" in s, s[:300] or "(not a word)")
    st, t = pipe(3000.0)
    s = said(st, t)
    check("S8 Re 3000: laminar or turbulent", "either" in s, s[:300] or "(not a word)")
    st, t = pipe(500.0)
    check("S8 Re 500, 'Automatic': nothing to say", not said(st, t), said(st, t)[:300])
    st.solve.turbulence = "turbulent"
    s = said(st, t)
    check("S8 a turbulence model at Re 500", "too much friction" in s, s[:300] or "(not a word)")
    thin = fluids.Fluid("thin", 1000.0, 1.0, "powerLaw", K=1.0, n=0.5, mu_min=0.5)
    st, t = pipe(1.0, thin)
    st.boundaries[0].value = 0.1                        # 8U/D = 80 1/s: power law 0.11 Pa s, limit 0.5
    s = said(st, t)
    check("S8 a lower viscosity limit that is reached at the wall", "viscosity limit" in s and "too high" in s,
          s[:300] or "(not a word)")


# ------------------------------------------------------------------------------------------------ narrow passages
def S9():
    from flowstudio import checks
    st = study("slot")
    t = tess(st)
    ends = [t.find_face([0, 5, 5]), t.find_face([25, 5, 5])]
    g = checks.wall_gaps(t, ends)
    slot = [t.find_face([12.5, y, 5]) for y in (4.75, 5.25)]
    check("S9 slot of 0.5 mm", all(abs(g[f][0] / 0.5 - 1) < 0.01 for f in slot), f"{[g.get(f, (0,))[0] for f in slot]}")
    side = t.find_face([5, 0, 5])
    check("S9 chamber of 10 mm", abs(g[side][0] / 10 - 1) < 0.01, f"{g[side][0]:.3f} mm")
    st = study("taper")
    t = tess(st)
    ends = [t.find_face([0, 0, 0]), t.find_face([0, 0, 40])]
    g = checks.wall_gaps(t, ends, per_face=64)
    wall = next(f for f in t.faces if f not in ends)
    # diameter 10 -> 2; a tenth of the wall's area lies beyond diameter sqrt(2^2 + 0.1 (10^2 - 2^2)) = 3.69 mm
    check("S9 tapered pipe: judged near its narrow end", 2.0 < g[wall][0] < 4.5, f"{g[wall][0]:.2f} mm (3.7 expected)")
    st = study("plates", "external")
    t = tess(st)
    g = checks.wall_gaps(t, inside=False)
    face = [t.find_face([10, y, 10]) for y in (1, 4)]
    check("S9 3 mm between two plates (flow around them)", all(abs(g[f][0] / 3 - 1) < 0.01 for f in face),
          f"{[g.get(f, (0,))[0] for f in face]}")


def slot_study(**mesh):
    st = study("slot", **mesh)
    t = tess(st)
    st.boundaries = [model.Boundary("inlet_velocity", [t.find_face([0, 5, 5])], 0.001, "Inlet"),
                     model.Boundary("outlet_pressure", [t.find_face([25, 5, 5])], 0.0, "Outlet")]
    return st, t


def S10():
    st, t = slot_study(level=3)
    pl, d = write_case(st, t)
    n = pl.get("gap_cells", 0.5 / pl["cell_mm"])
    # (first run 2026-12-25: this check asked for 10 across at level 3 and got 6.4 - 8 times smaller cells are all there are)
    have = 0.5 / pl["cell_mm"]
    s = said(st, t)
    check("S10 level 3: cells 8 times smaller in the slot, and the missing ones are reported", n > 7.9 * have
          and ("narrowest passage" in s) == (n < 9.5), f"{n:.1f} across instead of {have:.1f}; {s[:230] or '(not a word)'}")
    st5, t5 = slot_study(level=5)
    n5 = case.plan(st5, t5).get("gap_cells", 0)
    check("S10 level 5 puts 10 across, nothing to report", n5 >= 9.5 and "narrowest passage" not in said(st5, t5), f"{n5:.1f} across")
    txt = open(os.path.join(d, "esi_case", "system", "snappyHexMeshDict"), encoding="ascii").read()
    check("S10 the mesher is told", "narrow" in txt and "mode distance" in txt)
    st, t = slot_study(cell_size_mm=0.5)
    s = said(st, t)
    check("S10 a cell size of 0.5 mm: one cell across, and it is said", "narrowest passage" in s and "0.05 mm" in s,
          s[:300] or "(not a word)")


def S11():
    st = study("chamber", level=2)
    st.fluid = fluids.Fluid("thin", 1000.0, 1.0, "powerLaw", K=1.0, n=0.5).to_dict()
    t = tess(st)
    st.boundaries = [model.Boundary("inlet_velocity", [t.find_face([0, 0, 0])], 0.1, "Inlet"),
                     model.Boundary("outlet_pressure", [t.find_face([0, 0, 80])], 0.0, "Outlet")]
    pl, d = write_case(st, t)
    txt = open(os.path.join(d, "esi_case", "constant", "transportProperties"), encoding="ascii").read()
    cap = float(txt.split("nuMax")[1].split(";")[0]) * 1000.0
    # the chamber's wall sees 8U/D = 8 x 0.001 / 0.04 = 0.2 1/s: the fluid has 1.0 x 0.2^-0.5 = 2.2 Pa s there. The cap
    # must lie well above that (the inlet's 1 % rate, 0.25 1/s, gave 2 Pa s: every part of the chamber was cut)
    check("S11 the cap lies above the viscosity at the chamber's wall", cap > 5 * 2.24, f"cap {cap:.1f} Pa s, wall 2.24 Pa s")


# ------------------------------------------------------------------------------------------------ after the run
def S12():
    from flowstudio import checks
    d = os.path.join(OUT, "logs")
    shutil.rmtree(d, ignore_errors=True)
    os.makedirs(d)
    st, t = pipe(50000.0)
    st.mesh.boundary_layers = 5
    pl = case.plan(st, t)
    pl["wall_patches"] = ["walls"]

    def log(name, text):
        with open(os.path.join(d, name), "w") as fh:
            fh.write(text)
    log("log.yplus", "yPlus yPlus write:\n    writing field yPlus\n    patch walls y+ : min = 3.1, max = 9.8, average = 6.4\n")
    log("log.check", "    Min volume = 1e-12. Max volume = 2e-10.  Total volume = 2.6e-06.  Cell volumes OK.\n")
    # word for word what v2412 writes: first what was asked for, at the end what was made
    log("log.snappy", "patch faces    layers avg thickness[m]\n                      near-wall overall\n----- -----    ------ --------- -------\n"
                      "walls 5120     5      0.000223  0.00081 \n\nMesh with layers : cells:11132  faces:34972  points:12844\n\n"
                      "patch faces        layers        overall thickness\n               target   mesh     [m]       [%]\n"
                      "----- -----    -----    ----     ---       ---\nwalls 5120     5        1.2      0.000211  24.3    \n\n"
                      "Layer mesh : cells:11132  faces:34972  points:12844\n")
    checks.save_plan(pl, d)
    n = " ".join(checks.write_notes(st, d))
    check("S12 a first cell too thin for the wall law", "y+ 6" in n and "too thin" in n, n[:200])
    # (measured against the triangles the mesher is given, 3124.5 mm3, not the round cylinder's 3141.6)
    check("S12 fluid missing from the mesh", f"holds {2600 / pl['volume_mm3'] * 100:.1f} %" in n, f"(2600 of {pl['volume_mm3']:.0f} mm3)")
    check("S12 wall layers that were not made", "5 were asked for, the mesher made 1.2" in n)
    log("log.snappy", "patch faces    layers   overall thickness\n                       [m]       [%]\n----- -----    ------   ---       ---\n"
                      "walls 5120     1.3      0.000211  24.3    \n")
    check("S12 the same in OpenFOAM 13's table", checks.layers_made(d) == {"walls": (1.3, 24.3)}, str(checks.layers_made(d)))
    check("S12 the same words when the study is opened again", " ".join(checks.read_notes(d)) == n)


# ------------------------------------------------------------------------------------------------ parts in a flow, file formats
def S13():
    for name, dims, old in (("bar", {"x": 10, "y": 10, "z": 100}, 2.4), ("wing", {"x": 100, "y": 12, "z": 500}, 0.6)):
        st = model.Study(name=name, type="external")
        st.geometry = model.Geometry(kind="box", dims=dims)
        st.fluid = fluids.Fluid("test", 1000.0, 0.001).to_dict()
        st.external.speed = 0.01
        t = tess(st)
        for lv in (3, 4):
            st.mesh.level = lv
            pl = case.plan(st, t)
            n, s = min(dims["x"], dims["y"], dims["z"]) / pl["cell_mm"], " ".join(pl.get("cautions") or [])
            if lv == 4:
                check(f"S13 {name}: 12 cells across its narrow side at level 4", n >= 11.9 and pl["est_cells"] < 1.5e6,
                      f"{n:.1f} (it had {old}), about {pl['est_cells']:,.0f} cells")
            else:
                check(f"S13 {name}: fewer than 12 are reported", "cells wide" in s, s[:200] or "(not a word)")


def stl(path, solids, scale=1.0, leave_out=0):
    with open(path, "w", encoding="ascii") as fh:
        fh.write("solid s\n")
        for nodes, tris in solids:
            for t in tris[leave_out:]:
                a, b, c = (np.asarray(nodes[i], float) * scale for i in t)
                n = np.cross(b - a, c - a)
                n = n / max(np.linalg.norm(n), 1e-300)
                fh.write("facet normal %.6e %.6e %.6e\n outer loop\n" % tuple(n)
                         + "".join("  vertex %.9e %.9e %.9e\n" % tuple(p) for p in (a, b, c)) + " endloop\nendfacet\n")
        fh.write("endsolid s\n")


def S14():
    base = tess(study("tube"))
    exact = math.pi * 25 * 40
    stl(os.path.join(OUT, "inch.stl"), [(base.nodes, base.tris)], 1 / 25.4)
    stl(os.path.join(OUT, "hole.stl"), [(base.nodes, base.tris)], leave_out=1)
    stl(os.path.join(OUT, "two.stl"), [(base.nodes, base.tris), (base.nodes + [30.0, 0, 0], base.tris)])
    for f, unit in (("tube.step", 1.0), ("tube.brep", 1.0), ("tube.iges", 1.0), ("inch.stl", 25.4)):
        st = study("tube")
        st.geometry = model.Geometry(kind="file", path=os.path.join(OUT, f), scale_to_mm=unit)
        t = pipeline.tessellate(st, os.path.join(OUT, "as_" + f.replace(".", "_")))
        v = case.closed_volume_area(t)[0]
        a = [t.face_area([t.find_face([0, 0, z])]) for z in (0, 40)]
        # (an STL has no faces: they are found by their edges, and a closed tube is cut open along a seam - two faces on its side)
        check(f"S14 {f}: the same volume, and each end is one face", len(t.faces) in ((3, 4) if f.endswith("stl") else (3,))
              and abs(v / exact - 1) < 0.02 and all(abs(x / (math.pi * 25) - 1) < 0.02 for x in a),
              f"{len(t.faces)} faces, {v:.1f} mm3 of {exact:.1f}, ends {a[0]:.2f} and {a[1]:.2f} mm2; {notes(t)}")
    for f, word in (("hole.stl", "not closed"), ("two.stl", "one connected space")):
        st = study("tube")
        st.geometry = model.Geometry(kind="file", path=os.path.join(OUT, f))
        msg = raised(lambda: pipeline.tessellate(st, os.path.join(OUT, "as_" + f.replace(".", "_"))))
        check(f"S14 {f} is refused", word in msg, msg[:300] or "(accepted)")


def S15():
    F = fluids.Fluid
    carreau, paste = dict(model="BirdCarreau", n=0.4, lam=3.0), dict(model="HerschelBulkley", K=2.0, n=0.5)
    wrong = {"Carreau, viscosity at rest 0": F("a", 1000, 0.0, mu_inf=0.003, **carreau),
             "Carreau, the two viscosities swapped": F("a", 1000, 0.003, mu_inf=0.05, **carreau),
             "Herschel-Bulkley, negative yield stress": F("a", 1000, 1000.0, tau0=-10.0, **paste),
             "power law, K 0": F("a", 1000, 1.0, "powerLaw", K=0.0, n=0.5),
             "power law, limits swapped": F("a", 1000, 1.0, "powerLaw", K=1.0, n=0.5, mu_min=2.0, mu_max=1.0),
             "Newtonian, viscosity 0": F("a", 1000, 0.0), "density 0": F("a", 0.0, 1e-3), "not a number": F("a", 1000, float("nan"))}
    st, t = pipe()
    for name, f in wrong.items():
        st.fluid = f.to_dict()
        msg = raised(lambda: write_case(st, t))
        check(f"S15 refused: {name}", bool(msg) and "fluid" in msg.lower(), msg[:220] or "(accepted)")
    st.fluid = F("a", 1060, 0.056, mu_inf=0.00345, model="BirdCarreau", n=0.3568, lam=3.313).to_dict()
    check("S15 blood is accepted", not raised(lambda: write_case(st, t)), "")
    # a paste with a yield stress of 10 Pa in a pipe of 10 mm at 2 mm/s: with the cap at 10 Pa s it creeps where it should stand still
    free = F("paste", 1000, 0.0, tau0=10.0, **paste)
    tw = fluids.wall_shear_stress(free, 8 * 0.002 / 0.01)
    # closed form for a yield-stress fluid (Rabinowitsch-Mooney integral of g = ((t - t0) / K)^(1 / n)), here with n = 1/2
    s = np.linspace(10.0, tw, 200001)
    q = 4.0 / tw ** 3 * float((((s[1:] ** 2 * ((s[1:] - 10) / 2) ** 2 + s[:-1] ** 2 * ((s[:-1] - 10) / 2) ** 2)) * np.diff(s)).sum() / 2)
    check("S15 cap 0 = automatic: the paste's own friction", abs(q / 1.6 - 1) < 2e-3 and free.apparent_viscosity(1e-6) > 1e6,
          f"wall stress {tw:.4f} Pa gives back 8U/D = {q:.4f} 1/s (set: 1.6)")
    for cap, want in ((0.0, False), (1e4, False), (10.0, True)):
        st.fluid, st.boundaries[0].value = F("paste", 1000, cap, tau0=10.0, **paste).to_dict(), 0.002
        text = [n for n in case.plan(st, t).get("cautions") or [] if "viscosity cap" in n]
        check(f"S15 cap {cap:g} Pa s: {'reported' if want else 'nothing to say'}", bool(text) == want, " ".join(text) or "-")


def S16():
    st = study("housing")
    st.geometry.fluid_inside = True
    t = tess(st)
    info, want = t.fluid_info or {}, (math.pi * 25 * 20, math.pi * 25)
    check("S16 the bore of the two halves", abs(info.get("volume_mm3", 0) / want[0] - 1) < 1e-6 and len(t.faces) == 3,
          f"{info.get('volume_mm3', 0):.4f} mm3 of {want[0]:.4f}, {len(t.faces)} faces")
    lids = sorted((l[3], l[0]) for l in info.get("lids", []))
    check("S16 its two lids", len(lids) == 2 and all(abs(a / want[1] - 1) < 1e-6 for _z, a in lids) and abs(lids[0][0]) < 1e-6
          and abs(lids[1][0] - 20) < 1e-6, f"(z, area) {[(round(z, 3), round(a, 4)) for z, a in lids]}")
    check("S16 and the study says that the halves were joined", "joined into one" in notes(t), notes(t) or "(not a word)")
    st = study("housing_gap")
    st.geometry.fluid_inside = True
    msg = raised(lambda: tess(st))
    check("S16 a gap between the halves is refused and named", "do not touch" in msg and "gap" in msg, msg[:400] or "(accepted)")


def S17():
    for turb in (False, True):
        gradients(turb)


def gradients(turb):
    import re
    st, t = pipe(5e4 if turb else 10.0)
    pl, d = write_case(st, t)
    kind, want = ("turbulent", "cellLimited Gauss linear 1") if turb else ("laminar", "Gauss linear")
    check(f"S17 the pipe is {kind}", pl["regime"] == kind, pl["regime"])
    found = 0
    for root, _dirs, files in os.walk(d):
        if "fvSchemes" not in files:
            continue
        found += 1
        with open(os.path.join(root, "fvSchemes"), encoding="utf-8") as fh:
            s = fh.read()
        grads = dict(re.findall(r"([\w()]+)\s+([^;{}]+);", re.search(r"gradSchemes\s*\{(.*?)\}", s, re.S).group(1)))
        conv = re.search(r"div\(phi,U\)\s+([^;]+);", s).group(1).split()[-1]
        check(f"S17 {kind}: the models get '{want}'", grads.get("grad(U)", grads["default"]) == want, str(grads))
        check(f"S17 {kind}: convection gets a limited one", "cellLimited" in grads.get(conv, ""), f"{conv}: {grads.get(conv)}")
    check(f"S17 {kind}: a case was written", found > 0, f"{found} fvSchemes")


def S18():
    import bench_flow_mesh as B
    path = os.path.join(OUT, "cut_ends.stl")
    subprocess.run([sys.executable, "-c", B.INCH, path], check=True, timeout=300)
    st = study("tube")
    st.geometry = model.Geometry(kind="file", path=path, scale_to_mm=25.4)
    t = pipeline.tessellate(st, os.path.join(OUT, "cut_ends"))
    ends = [B.flat(t, 2, z) for z in (0.0, 20.0)]
    for n, want in ((1, True), (99, False)):
        st.boundaries = [model.Boundary("inlet_velocity", ends[0][:n], 0.001, "Inlet"),
                         model.Boundary("outlet_pressure", ends[1], 0.0, "Outlet")]
        text = [x for x in case.plan(st, t).get("cautions") or [] if "flat end" in x]
        check(f"S18 {'half' if want else 'all'} of the end is the inlet: {'reported' if want else 'nothing to say'}",
              len(ends[0]) > 1 and len(text) == want, f"{[len(e) for e in ends]} faces at the ends; " + (" ".join(text) or "-"))
    st, t = pipe()
    text = [x for x in case.plan(st, t).get("cautions") or [] if "flat end" in x]
    check("S18 a pipe with whole ends: nothing to say", not text, " ".join(text) or "-")


def main(args):
    steps()
    names = args or [f"S{i}" for i in range(1, 19)]
    for n in names:
        try:
            globals()[n]()
        except Exception as e:  # noqa: BLE001 - counted, and the next check still runs
            check(f"{n} ran", False, f"{type(e).__name__}: {e}")
    print("ALL PASS" if not bad else f"{len(bad)} FAILED: " + "; ".join(bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
