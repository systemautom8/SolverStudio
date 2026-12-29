"""The checks before a run, and the warnings beside a result that cannot be true (structural studies, through the window).

1 messages   every message the window's check before a run can give: a set-up that triggers it; it names the cause and says
             what to do. The messages are read from the window's source: one without a set-up here fails the test.
2 mistakes   set-ups an engineer makes by mistake: each is refused by name, or runs with a warning that names it.
3 right      set-ups that are right: neither refused nor warned about (no false alarms), in every study type.
4 results    made-up results that cannot be true, or that the study does not cover: a sentence says so in the results
             window, and no green banner stands over them. Ordinary results stay quiet.

No solver and no mesher runs: the meshes are made with numpy (tests/boxes_kit.py) and the results are typed in, so the test
knows what each one must be called. Until 2026-12-25 one fixture of any kind was enough, a load without direction was
divided by its length 0, a pressure typed in Pa was solved as MPa, and a part far beyond its yield strength stood under a green
VERIFIED: parts 2 and 4 fail on that program.
usage: check_before_run.py [1 2 3 4]"""
import ast
import copy
import os
import re
import sys
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("SOLVERSTUDIO_SETTINGS", "SolverStudioTest")
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
sys.path.insert(0, HERE)
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QLabel, QMessageBox  # noqa: E402

from boxes_kit import boxes, side  # noqa: E402
from solverstudio.core import materials, mesher  # noqa: E402
from solverstudio.gui import structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402

OUT = os.path.join(HERE, "_out", "check_before_run")
STEEL = materials.get(materials.DEFAULT).to_dict()            # E 200 GPa, yield 210 MPa, tears at a strain of 0.45
# two materials with gaps, written out: the program finds them only on a PC with SOLIDWORKS (values as read there)
IRON = materials.Material("Gray Cast Iron", 7200.0, 66.178, 0.27, 0.0, 151.7, 0.0, 0.0, "Iron", "", 45.0, 1.2e-5, 510.0).to_dict()
PLASTIC = materials.Material("Epoxy, Unfilled", 1100.0, 2.415, 0.35, 0.0, 28.0, 0.0, 0.0, "Plastics", "", 0.188).to_dict()
BAR = [((0, 0, 0), (10, 10, 60))]
GEO = {                                                       # name: (boxes, share their joint face)
    "bar": (BAR, True),
    "stack": ([((0, 0, 0), (10, 10, 30)), ((0, 0, 30), (10, 10, 30))], True),            # one face for both
    "rest": ([((0, 0, 0), (10, 10, 30)), ((0, 0, 30), (10, 10, 30))], False),            # touching, a face each
    "gap": ([((0, 0, 0), (10, 10, 30)), ((0, 0, 30.5), (10, 10, 30))], False),
    "far": ([((0, 0, 0), (10, 10, 30)), ((0, 0, 45), (10, 10, 30))], False),
    "thin": ([((0, 0, 0), (2, 40, 60))], True),
    "ply": ([((0, 0, 0), (60, 20, 2))], True)}
JOINT = 6                                                     # the stack's shared face (the first box's +Z side)
PLY = dict(E1=140.0, E2=10.0, E3=10.0, nu12=0.3, nu13=0.3, nu23=0.4, G12=5.0, G13=5.0, G23=3.5, dir1=[1, 0, 0],
           dir2=[0, 1, 0])


# ------------------------------------------------------------------------------------------------ set-ups in short form
def faces(where):
    """"-z" = that side of the first part, "2+z" = of the second, 7 = that face number, "" = none."""
    out = []
    for w in (where if isinstance(where, (list, tuple)) else [where]):
        if isinstance(w, int):
            out.append(w)
        elif w:
            out.append(side(int(w[0]), w[1:]) if w[0].isdigit() else side(1, w))
    return out


def study(type_="static", fix=(("fixed", "-z"),), load=(("force", "+z", 100.0),), mat=None, **k):
    """A study as its panels leave it. load: (kind, faces, value[, direction or temperature around the part])."""
    fx = [sm.Fixture(kind, faces(w), sm.FIXTURES[kind]) for kind, w in fix]
    names = {**sm.LOADS, **sm.THERMAL, **sm.ELECTRIC, **sm.ACOUSTIC_LOADS}
    ld = [sm.Load(q[0], faces(q[1]), float(q[2]), list(q[3]) if len(q) > 3 and np.ndim(q[3]) else [0.0, 0.0, -1.0],
                  names.get(q[0], q[0]), float(q[3]) if len(q) > 3 and not np.ndim(q[3]) else 0.0) for q in load]
    mat = dict(mat or STEEL)
    k.setdefault("conductivity", mat.get("k_wmk") or 50.0)
    return sm.StructStudy(name="t", type=type_, material=mat, fixtures=fx, loads=ld, **k)


def link(kind, face=JOINT):
    return [{"face": face, "a": 1, "b": 2, "type": kind}]


R3 = (("roller", "-x"), ("roller", "-y"), ("roller", "-z"))
SIDE2 = (("fixed", "-z"), ("fix_x", "2-x"), ("fix_y", "2-y"))
PAIR = [{"slave": faces("2-z"), "master": faces("+z")}]
TWO = {"2": dict(IRON)}                                       # the second part in another material
T20 = (("temperature", "-z", 20.0),)
WET = (("pressure_field", "+x", 1.0),)


# ------------------------------------------------------------------------------------------------ 1 every message
def messages():
    """(geometry, study, words the message must hold[, change of the window])"""
    A, S, D = "acoustic_harm", "static", "dynamic"
    lay = dict(PLY, layup=[[1.0, 0], [1.0, 90]], stack_dir=[0, 0, 1])
    return [
        ("stack", study("nonlinear", body_materials=TWO), "different materials per body"),
        ("stack", study(S, body_materials=TWO, element="hex"), "tetrahedral elements"),
        ("stack", study(S, body_materials=TWO, ortho=PLY), "composite (orthotropic) material"),
        ("stack", study("thermal", (), T20, body_materials={"2": dict(IRON, name="X", k_wmk=0)}), "thermal conductivity",
         "body 2"),
        ("stack", study("thermal_stress", body_materials={"2": PLASTIC}, t_uniform=80), "thermal expansion", "epoxy"),
        ("stack", study("thermal_stress", load=(("voltage", "-z", 1.0), ("voltage", "2+z", 0.0)) + T20,
                        body_materials=TWO), "joule heating", "one material"),
        ("stack", study(S, ortho=PLY, connections=link("contact")), "contact connections", "bonded or free"),
        ("stack", study(S, body_materials=TWO, adaptive=True), "adaptive refinement", "one material"),
        ("bar", study("thermal", (), T20, transient=True, phase_change=True, element="hex"), "melting", "tetrahedra"),
        ("bar", study(S, (("roller", ["-x", "+y"]),)), "roller", "flat"),
        ("bar", study("thermal", (), T20, phase_change=True), "melting", "over time"),
        ("bar", study("thermal", (), T20, dict(STEEL, name="Unobtainium"), transient=True, phase_change=True),
         "no melting data", "unobtainium"),
        ("bar", study("electric", (), (("current", "+z", 1.0), ("current", "-z", -1.0))), "apply a voltage"),
        ("bar", study("electric", (), (("voltage", "+z", 1.0),)), "two terminals"),
        ("bar", study(A, (("absorbing", "+z"),), ()), "sound source"),
        ("bar", study(A, (("absorbing", "+z"),), (("velocity", "-z", 1.0),), probe=[0, 0, 99]), "probe point"),
        ("bar", study(A, (("absorbing", "+z"),), (("velocity", "-z", 1.0),), probe=[5, 5, 9], f_start=900, f_end=100),
         "end frequency"),
        ("bar", study(S, ()), "add at least one fixture"),
        ("rest", study("contact", SIDE2), "add a contact pair"),
        ("rest", study("contact", contact_pairs=PAIR), "is not held", "part 2"),
        ("bar", study(D, t_end=0.0), "duration", "2 time steps"),
        ("bar", study("harmonic", dyn_probe=[0, 0, 99]), "response point"),
        ("bar", study(S, load=()), "add at least one external load"),
        ("bar", study("buckling", element="hex"), "hexahedral elements are available"),
        ("bar", study(S, ortho=PLY, element="hex"), "with hexahedral elements"),
        ("bar", study("frequency", load=(), fsi={"flow_project": "x.flow"}), "two-way coupling needs a static study"),
        ("bar", study(S, load=(("pressure_field", "+x", 2.0),), fsi={"flow_project": "x.flow"}), "two-way coupling",
         "scale"),
        ("bar", study(S, load=WET, fsi={"flow_project": "x.flow"}, adaptive=True), "plain tetrahedral mesh"),
        ("bar", study(S, load=WET, fsi={"flow_project": "x.flow"}), "openfoam", "no foam"),
        ("bar", study(S, load=WET, pfield_src={"kind": "flow", "dir": os.path.join(OUT, "nothing")}), "flow"),
        ("thin", study("shell", mesh_size=0.01, shell={"faces": faces("+x"), "t": 2.0}), "shell elements", "mm or larger"),
        ("bar", study(S, mesh_size=0.05), "element size of 0.05 mm", "or larger"),
        ("stack", study(S, crack={"model": "full", "kind": "edge", "length": 2.0}), "full-model crack", "one solid part"),
        ("bar", study(S, crack={"faces": faces("+x")}), "crack: pick"),
        ("bar", study(S, crack={"model": "full", "kind": "edge", "length": 2.0}, ortho=PLY), "crack: isotropic"),
        ("ply", study("buckling", (("fixed", "-x"),), (("force", "+x", 1.0, (-1, 0, 0)),), ortho=lay), "a layup",
         "static and frequency"),
        ("ply", study(S, (("fixed", "-x"),), (("force", "+x", 1.0),), ortho=lay, adaptive=True), "plain tetrahedra"),
        ("stack", study(S, ortho=lay), "one solid body"),
        ("bar", study(S, ortho=lay), "ply"),
        ("bar", study("frequency", load=(), prestress=True), "pre-stress is on"),
        ("bar", study("piezo", load=()), "electrode"),
        ("bar", study("thermal_stress", load=(("heat_flux", "+z", 5.0),)), "temperature or convection condition"),
        ("bar", study("thermal_stress", load=(("current", "+z", 5.0),) + T20), "voltage to at least one face"),
        ("bar", study("thermal_stress", load=(("voltage", "+z", 1.0), ("voltage", "-z", 0.0))), "carries the heat away"),
        ("bar", study("thermal_stress", load=(), t_uniform=20.0), "nothing to solve"),
        ("bar", study("thermal", (), (("heat_flux", "+z", 5.0),)), "a thermal study needs"),
        ("stack", study("buckling", connections=link("contact")), "contact connections are solved in static"),
        ("stack", study(S, connections=link("resistance")), "contact resistance"),
        ("bar", study(S), "no solver installed", None, "no solvers"),
        ("bar", study(S, (("fixed", ""), ("fixed", "-z"))), "has no faces", "pick them again"),
        ("bar", study(S, load=(("force", "", 5.0), ("force", "+z", 5.0))), "has no faces", "pick them again"),
        # ---- the checks of the study types themselves, asked through the window
        ("bar", study("harmonic", f_start=9, f_end=1), "sweep must"),
        ("bar", study("harmonic", n_freq=1), "sweep points"),
        ("bar", study("harmonic", harm_zeta=0.0), "damping ratio"),
        ("bar", study("harmonic", harm_modes=-1), "number of modes"),
        ("bar", study("harmonic", load=()), "add a force or pressure"),
        ("bar", study("harmonic", load=(("force", "+z", 1.0), ("gravity", "", 9.81))), "only force and pressure"),
        ("bar", study("harmonic", harm_psd=[[5, 1]]), "psd points"),
        ("bar", study("shock", load=()), "spectrum points"),
        ("bar", study("shock", load=(), rs_table=[[1, 1], [9, 1]], rs_zeta=0), "damping ratio"),
        ("bar", study("shock", load=(), rs_table=[[1, 1], [9, 1]], rs_modes=-1), "number of modes"),
        ("bar", study("shock", load=(), rs_table=[[1, 1], [9, 1]], rs_dir=[0, 0, 0]), "direction"),
        ("bar", study("shock", (), (), rs_table=[[1, 1], [9, 1]]), "add fixtures"),
        ("bar", study("shock", rs_table=[[1, 1], [9, 1]]), "remove the external loads"),
        ("bar", study("creep"), "enter the creep law"),
        ("bar", study("creep", R3[2:], creep_A=1e-20), "is not held"),
        ("bar", study("fatigue", load=()), "add the load"),
        ("bar", study("fatigue", quadratic=False), "draft elements"),
        ("bar", study("fatigue", ortho=PLY), "composite"),
        ("bar", study("shell", shell={"t": 2.0}), "pick the faces"),
        ("bar", study("manufacturing", (), (), mfg={"process": "welding"}), "weld path"),
        ("bar", study("vibroacoustic", (), ()), "fluid"),
        ("ply", study("composite_damage"), "composite damage needs a layered laminate"),
        ("bar", study("thermal_stress", coupling={"on": True}, t_uniform=80, adaptive=True), "two-way coupling runs on")]


DO = ("add", "apply", "set ", "enter", "use ", "check", "pick", "give", "choose", "turn", "tick", "switch", "close",
      "delete", "correct", "move", "remove", "select", "say ", "make ", "mark ", "needs", "press", "take ", "put ", "test",
      "must", "are solved in")
JARGON = ("rigid-body", "rigid body", "singular", "dof", "null space", "eigen", "jacobian")


def source_messages():
    """The fixed words of every message in the window's own check: [(line, longest fixed piece)]."""
    src = open(sw.__file__, encoding="utf-8").read()
    fn = next(n for c in ast.parse(src).body if isinstance(c, ast.ClassDef) and c.name == "StructuralWorkspace"
              for n in c.body if isinstance(n, ast.FunctionDef) and n.name == "preflight")
    out = []
    for n in ast.walk(fn):
        a = None
        if isinstance(n, ast.Call) and getattr(n.func, "attr", "") == "append" and \
                getattr(getattr(n.func, "value", None), "id", "") == "issues":
            a = n.args[0]
        elif isinstance(n, ast.Call) and getattr(n.func, "id", "") == "ValueError" and n.args:
            a = n.args[0]
        if a is not None:
            said = [c.value for c in ast.walk(a) if isinstance(c, ast.Constant) and isinstance(c.value, str)]
            best = max(said, key=len, default="")
            if len(best) >= 12:
                out.append((n.lineno, best))
    return out


# ------------------------------------------------------------------------------------------------ 2 mistakes
def mistakes():
    """(what the engineer did, geometry, study, "refuse" or "warn", words that must be said together)"""
    F, S, C, D = "force", "static", "contact", "dynamic"
    up = (("force", "2+z", 100.0),)
    roll = (("roller", "-z"),)
    x = [
        ("held at one face by a roller only", "bar", study(S, roll), "refuse", ("not held", "slide along x", "turn about z")),
        ("held by Fixed X only", "bar", study(S, (("fix_x", "-z"),)), "refuse", ("not held", "slide along y")),
        ("two rollers on opposite sides", "bar", study(S, (("roller", "-x"), ("roller", "+x"), ("roller", "-z"))), "refuse",
         ("not held", "slide along y")),
        ("a part of an assembly without fixture", "gap", study(S), "refuse", ("part 2", "not held", "0.5 mm")),
        ("a connection left on Free", "stack", study(S, connections=link("free")), "refuse", ("part 2", "bonded")),
        ("a Contact connection, the upper part free to slide", "stack", study(S, connections=link("contact")), "refuse",
         ("part 2", "slide along x")),
        ("contact: the upper part held in X only", "rest", study(C, SIDE2[:2], up, contact_pairs=PAIR), "refuse",
         ("part 2", "slide along y")),
        ("contact: the load lifts the part off", "rest", study(C, SIDE2, (("force", "2+z", 100.0, (0, 0, 1)),),
                                                               contact_pairs=PAIR), "refuse", ("part 2", "pushed off")),
        ("contact between parts that do not touch", "far", study(C, SIDE2, up, contact_pairs=PAIR), "refuse",
         ("part 2", "15 mm")),
        ("contact pair with one face on both sides", "rest", study(C, SIDE2, up, contact_pairs=[
            {"slave": faces("+z"), "master": faces("+z")}]), "refuse", ("contact pair 1", "same")),
        ("a force without direction", "bar", study(load=((F, "+z", 100.0, (0, 0, 0)),)), "refuse", ("force", "direction")),
        ("gravity without direction", "bar", study(load=(("gravity", "", 9.81, (0, 0, 0)),)), "refuse",
         ("gravity", "direction")),
        ("every load 0", "bar", study(load=((F, "+z", 0.0),)), "refuse", ("every load is 0",)),
        ("a nonlinear study without a load", "bar", study("nonlinear", load=()), "refuse", ("external load",)),
        ("a force on the held face", "bar", study(load=((F, "-z", 100.0),)), "refuse", ("held", "support")),
        ("half of the force on the held face", "bar", study(load=((F, ["-z", "+z"], 100.0),)), "warn", ("50 %", "support")),
        ("the same force twice", "bar", study(load=((F, "+z", 100.0), (F, "+z", 100.0))), "warn", ("twice",)),
        ("one face with two fixtures", "bar", study(fix=(("fixed", "-z"), ("roller", "-z"))), "warn", ("two fixtures",)),
        ("contact across a gap, both parts held", "gap", study("contact", (("fixed", "-z"), ("fixed", "2+x")), (
            ("force", "2-x", 50.0, (1, 0, 0)),), contact_pairs=PAIR, quadratic=False), "warn", ("0.5 mm apart",)),
        ("a face the part does not have", "bar", study(fix=(("fixed", "-z"), ("fixed", 99))), "refuse", ("99", "pick")),
        ("pressure on the joint between two parts", "stack", study(load=(("pressure", JOINT, 1.0),)), "refuse",
         ("between two parts",)),
        # ---- units and sizes
        ("10 bar typed in Pa", "bar", study(load=(("pressure", "+x", 1e6),)), "refuse", ("mpa", "1,000,000 pa")),
        ("a pressure of 1000 times the yield strength", "bar", study("nonlinear", load=(("pressure", "+x", 2.1e5),)),
         "refuse", ("mpa", "stiffness")),
        ("a pressure of 5 times the yield strength", "bar", study(load=(("pressure", "+x", 1050.0),)), "warn",
         ("5 times the yield strength", "210 mpa")),
        ("a force of 1000 kN on 1 cm2", "bar", study(load=((F, "+z", 1e6),)), "warn", ("times the yield strength", "in n")),
        ("gravity in mm/s2", "bar", study(load=(("gravity", "", 9810.0),)), "warn", ("mm/s²", "9.81")),
        ("gravity in in/s2", "bar", study(load=(("gravity", "", 386.0),)), "warn", ("in/s²", "9.81")),
        ("gravity as 1 g", "bar", study(load=(("gravity", "", 1.0),)), "warn", ("m/s²", "9.81")),
        ("Young's modulus in MPa", "bar", study(mat=dict(STEEL, E=2e5)), "warn", ("km/s", "units")),
        ("density in g/cm3", "bar", study("frequency", load=(), mat=dict(STEEL, density=7.87)), "warn", ("km/s", "units")),
        ("elements larger than the part", "bar", study(mesh_size=80.0), "refuse", ("80 mm", "larger than", "60 mm")),
        ("elements much larger than the wall", "thin", study(mesh_size=25.0), "warn", ("25 mm", "2 mm")),
        # ---- material
        ("Poisson's ratio 0.5", "bar", study(mat=dict(STEEL, nu=0.5)), "refuse", ("poisson", "below 0.5")),
        ("Poisson's ratio 0.4999 with draft elements", "bar", study(mat=dict(STEEL, nu=0.4999), quadratic=False), "refuse",
         ("poisson", "high quality")),
        ("Poisson's ratio 0.4999", "bar", study(mat=dict(STEEL, nu=0.4999)), "warn", ("poisson", "rubber")),
        ("a material without stiffness", "bar", study(mat=dict(STEEL, E=0.0)), "refuse", ("young",)),
        ("plastic without a yield strength", "bar", study("nonlinear", mat=IRON), "refuse", ("yield strength", "gray")),
        ("weight without density", "bar", study(load=(("gravity", "", 9.81),), mat=dict(STEEL, density=0.0)), "refuse",
         ("density", "weight")),
        ("vibration without density", "bar", study("frequency", load=(), mat=dict(STEEL, density=0.0)), "refuse",
         ("density", "vibration")),
        ("the yield strength of the material before", "bar", study("nonlinear", mat=IRON, yield_mpa=210.0), "warn",
         ("yield strength", "gray")),
        # ---- time and vibration
        ("a time step longer than the load's swing", "bar", study(D, t_end=0.1, n_steps=100, dyn_func="harmonic",
                                                                 dyn_freq=1500.0), "refuse", ("time step", "swing")),
        ("eight time steps for each swing", "bar", study(D, t_end=0.1, n_steps=100, dyn_func="harmonic", dyn_freq=125.0),
         "warn", ("8 time steps", "swing")),
        ("a pulse shorter than the time step", "bar", study(D, t_end=0.1, n_steps=100, dyn_func="pulse", dyn_t1=1e-4),
         "refuse", ("pulse", "time step")),
        ("the run ends before the load is up", "bar", study(D, t_end=0.1, n_steps=100, dyn_func="ramp", dyn_t1=0.2),
         "warn", ("run ends", "ramp")),
        ("loads in a frequency study without pre-stress", "bar", study("frequency"), "warn", ("loads do not count",)),
        ("a loose part in a dynamic study", "bar", study(D, roll, t_end=0.1, n_steps=100), "warn",
         ("not held", "slide along x")),
        # ---- heat
        ("colder than absolute zero", "bar", study("thermal", (), (("temperature", "-z", -300.0),) + (
            ("temperature", "+z", 20.0),)), "refuse", ("absolute zero", "-300")),
        ("surroundings colder than absolute zero", "bar", study("thermal", (), (("convection", "-z", 5.0, -500.0),)),
         "refuse", ("absolute zero", "-500")),
        ("a start temperature below absolute zero", "bar", study("thermal", (), T20, transient=True, t_init=-280.0),
         "refuse", ("absolute zero", "-280")),
        ("a part temperature below absolute zero", "bar", study("thermal_stress", load=(), t_uniform=-300.0), "refuse",
         ("absolute zero", "-300")),
        ("convection of 0", "bar", study("thermal", (), T20 + (("convection", "+z", 0.0, 20.0),)), "refuse",
         ("convection", "above 0")),
        ("two temperatures on one face", "bar", study("thermal", (), T20 + (("temperature", "-z", 90.0),)), "refuse",
         ("two temperatures", "90")),
        ("two voltages on one face", "bar", study("electric", (), (("voltage", "-z", 1.0), ("voltage", "-z", 0.0))),
         "refuse", ("two voltages",)),
        ("convection on a face with a given temperature", "bar", study("thermal", (), T20 + (
            ("convection", "-z", 9.0, 20.0), ("temperature", "+z", 90.0))), "warn", ("changes nothing",)),
        ("a part that no temperature reaches", "gap", study("thermal", (), T20), "refuse", ("part 2", "temperature")),
        ("a part that no voltage reaches", "gap", study("electric", (), (("voltage", "-z", 1.0), ("voltage", "+z", 0.0))),
         "refuse", ("part 2", "voltage")),
        ("no conductivity", "bar", study("thermal", (), T20, conductivity=0.0), "refuse", ("conductivity", "not known")),
        ("the expansion of the material before", "bar", study("thermal_stress", mat=PLASTIC, load=(), t_uniform=60.0),
         "warn", ("expansion", "epoxy")),
        ("a temperature above the melting point", "bar", study("thermal", (), T20 + (("temperature", "+z", 1700.0),)),
         "warn", ("melt", "1,480"))]
    for t, k in (("frequency", dict(load=())), ("buckling", {}), ("nonlinear", {}), ("fatigue", {}),
                 ("harmonic", {}), ("shock", dict(load=(), rs_table=[[1, 1], [9999, 1]])),
                 ("thermal_stress", dict(load=(), t_uniform=60.0)), ("piezo", dict(load=(("voltage", "+z", 1.0),)))):
        x.append((f"{t}: held by a roller only", "bar", study(t, roll, **k), "refuse", ("not held", "slide along x")))
    return x


# ------------------------------------------------------------------------------------------------ 3 right set-ups
def right():
    up = (("force", "2+z", 100.0),)
    lay = dict(PLY, layup=[[1.0, 0], [1.0, 90]], stack_dir=[0, 0, 1])
    push = (("force", "2+z", 100.0),)
    return [
        ("a held bar", "bar", study()),
        ("three symmetry planes and a pressure", "bar", study(fix=R3, load=(("pressure", "+x", 50.0),))),
        ("weight and a force", "bar", study(load=(("gravity", "", 9.81), ("force", "+z", 100.0, (1, 0, 0))))),
        ("a pressure up to the yield strength", "bar", study(load=(("pressure", "+x", 200.0),))),
        ("a sideways force on a face beside the held one", "bar", study(load=(("force", "+x", 100.0, (1, 0, 0)),))),
        ("a sideways force on a roller", "bar", study(fix=R3, load=(("force", "-z", 100.0, (1, 0, 0)),))),
        ("both ends held", "bar", study(fix=(("fixed", "-z"), ("fixed", "+z")), load=(("force", "+x", 50.0, (1, 0, 0)),))),
        ("two bonded parts, one held", "stack", study(load=up)),
        ("two bonded parts, two materials", "stack", study(load=up, body_materials={"2": dict(STEEL, name="S2")})),
        ("two parts apart, both held", "gap", study(fix=(("fixed", "-z"), ("fixed", "2+z")), load=(
            ("force", "+z", 9.0), ("force", "2-z", 9.0)))),
        ("a Contact connection, pressed", "stack", study(fix=(("fixed", "-z"), ("fix_x", "2-x"), ("fix_y", "2-y")),
                                                         load=push, connections=link("contact"))),
        ("contact, pressed", "rest", study("contact", SIDE2, push, contact_pairs=PAIR, quadratic=False)),
        ("contact with friction, pressed", "rest", study("contact", SIDE2, push, contact_pairs=PAIR, friction=0.2,
                                                         quadratic=False)),
        ("contact, pressed by weight", "rest", study("contact", SIDE2, (("gravity", "", 9.81),), contact_pairs=PAIR,
                                                     quadratic=False)),
        ("frequency", "bar", study("frequency", load=())),
        ("frequency, pre-stressed", "bar", study("frequency", prestress=True)),
        ("buckling", "bar", study("buckling")),
        ("nonlinear", "bar", study("nonlinear", load=(("force", "+z", 5000.0, (0, 0, 1)),))),
        ("nonlinear, elastic, no yield strength", "bar", study("nonlinear", mat=IRON, plastic=False, nlgeom=True)),
        ("fatigue", "bar", study("fatigue")),
        ("harmonic", "bar", study("harmonic")),
        ("shock", "bar", study("shock", load=(), rs_table=[[1, 1], [9999, 1]])),
        ("dynamic, a step load", "bar", study("dynamic", t_end=1e-3, n_steps=200)),
        ("dynamic, a swinging load", "bar", study("dynamic", t_end=0.1, n_steps=400, dyn_func="harmonic", dyn_freq=100.0)),
        ("dynamic, a pulse", "bar", study("dynamic", t_end=0.01, n_steps=100, dyn_func="pulse", dyn_t1=1e-3)),
        ("thermal", "bar", study("thermal", (), T20 + (("convection", "+z", 9.0, 80.0),))),
        ("thermal over time", "bar", study("thermal", (), T20, transient=True, t_init=90.0)),
        ("heat between two parts", "stack", study("thermal", (), T20 + (("heat_flux", "2+z", 5.0),))),
        ("thermal stress, one temperature", "bar", study("thermal_stress", R3, (), t_uniform=80.0, alpha=1.11e-5)),
        ("thermal stress, a heat path", "bar", study("thermal_stress", load=T20 + (("temperature", "+z", 90.0),),
                                                     alpha=1.11e-5)),
        ("electric", "bar", study("electric", (), (("voltage", "-z", 1.0), ("voltage", "+z", 0.0)))),
        ("piezo", "bar", study("piezo", load=(("voltage", "-z", 1.0), ("voltage", "+z", 0.0)))),
        ("acoustic", "bar", study("acoustic", (), ())),
        ("acoustic response", "bar", study("acoustic_harm", (("absorbing", "+z"),), (("velocity", "-z", 1.0),),
                                           probe=[5, 5, 30])),
        ("RF cavity", "bar", study("em_cavity", (), ())),
        ("shell", "thin", study("shell", load=(("pressure", "+x", 0.1),), shell={"faces": faces("+x"), "t": 2.0})),
        ("creep", "bar", study("creep", R3, creep_A=1e-20, creep_hours=10.0, creep_T=400.0)),
        ("a composite plate", "ply", study(fix=(("fixed", "-x"),), load=(("force", "+x", 10.0),), ortho=lay)),
        ("rubber-like", "bar", study("nonlinear", mat=dict(STEEL, name="Rubber", E=0.003, nu=0.4999, yield_mpa=0),
                                     hyper={"model": "neo_hookean", "C10": 0.5, "D1": 0.1}, plastic=False,
                                     load=(("pressure", "+x", 0.05),)))]


# ------------------------------------------------------------------------------------------------ 4 results
def results():
    """(what is wrong, study, made-up result, "stop" | "warn" | "note" | "quiet", words, words of a red banner or None)
    A made-up result: a function of the node positions (mm) giving the StructResult's fields."""
    E, nu, sy = 2e5, STEEL["nu"], 210.0

    def pull(s, more=None):                                    # a bar under the tension s (MPa): exactly uniform stress
        def f(x):
            u = np.stack([-nu * s / E * (x[:, 0] - 5), -nu * s / E * (x[:, 1] - 5), s / E * x[:, 2]], 1)
            return dict(disp=u, reaction=np.array([0.0, 0.0, -s * 100.0]), **(more or {}))
        return f

    def spot(top):                                             # the stress dies out within a few mm of the held end
        return lambda x: dict(disp=np.stack([0 * x[:, 0], 0 * x[:, 0], top / E * 3 * (1 - np.exp(-x[:, 2] / 3))], 1),
                              reaction=np.array([0.0, 0.0, -1000.0]))

    def tip(d):                                                # a bent bar: the tip moves by d (with its turn by 1.014 d)
        return lambda x: dict(disp=np.stack([d * (x[:, 2] / 60) ** 2, 0 * x[:, 2], -d * 2 * (x[:, 0] - 5) * x[:, 2] / 3600],
                                            1))

    def temp(a, b, **k):
        return lambda x: dict(temp=a + (b - a) * x[:, 2] / 60, heat=1.0, **k)

    def swing(period, n, dt, grow=0.0):
        def f(x):
            t = np.arange(n + 1) * dt
            h = 1e-3 * (1 - np.cos(2 * np.pi * t / period)) * (1 + grow * t / t[-1])
            fr = np.zeros((3, len(x), 3))
            fr[:, :, 2] = np.array([0, 1e-3, 2e-3])[:, None] * x[None, :, 2] / 60
            return dict(disp=fr[-1], frames=fr, times=[0, t[-1] / 2, t[-1]], hist_t=list(t), hist_u=np.stack(
                [0 * h, 0 * h, h], 1), reaction=np.array([0.0, 0.0, 0.0]))
        return f
    draw = (("force", "+z", 10000.0, (0, 0, 1)),)              # 100 MPa on the 10 x 10 mm end
    one = (("force", "+z", 1000.0, (0, 0, 1)),)
    ends = T20 + (("temperature", "+z", 90.0),)
    keep = dict(stop=True)
    R = "not use these numbers"
    dyn = dict(t_end=0.1, n_steps=200)
    return [
        ("an ordinary result", study(load=draw), pull(100.0), "note", ("factor of safety", "2.1"), None),
        ("a movement larger than the part", study(load=one), tip(400.0), "stop", ("406 mm", "own size"), R),
        ("a movement of 14 % of the part", study(load=one, mat=dict(STEEL, yield_mpa=1e4)), tip(8.0), "warn",
         ("14 %", "large deflection"), None),
        ("the same with Large deflection on", study("nonlinear", load=one, plastic=False, nlgeom=True), tip(8.0), "quiet",
         (), None),
        ("stress of 1000 times the yield strength", study(load=(("force", "+z", 2.1e7, (0, 0, 1)),)), pull(1000 * sy),
         "stop", ("yields at 210 mpa",), R),
        ("the whole bar above the yield strength", study(load=(("force", "+z", 3e4, (0, 0, 1)),)), pull(300.0), "stop",
         ("300 mpa", "210 mpa"), R),
        ("a small spot above the yield strength", study(load=one), spot(400.0), "warn", ("above the yield strength",
                                                                                         "210 mpa"), None),
        ("a material without yield strength", study(load=draw, mat=IRON), pull(100.0, {}), "note",
         ("yield strength", "not known", "gray"), None),
        ("the supports carry half of the load", study(load=draw), lambda x: dict(pull(100.0)(x), reaction=np.array(
            [0.0, 0.0, -5000.0])), "stop", ("supports", "5,000 n", "10,000 n"), R),
        ("nothing moved", study(load=one), lambda x: dict(disp=0 * x, reaction=np.array([0, 0, -1000.0])), "stop",
         ("nothing moved",), R),
        ("not a number", study(load=one), lambda x: dict(disp=x * np.nan, reaction=np.array([0, 0, np.nan])), "stop",
         ("not numbers",), R),
        ("a natural frequency of 0", study("frequency", load=()), lambda x: dict(freqs=[1e-4, 2300.0], modes=[x * 0 + 1] * 2),
         "stop", ("0 hz", "not fully held"), R),
        ("natural frequencies", study("frequency", load=()), lambda x: dict(freqs=[2300.0, 2300.0], modes=[x * 0 + 1] * 2),
         "quiet", (), None),
        ("buckles below the load", study("buckling"), lambda x: dict(factors=[0.4], modes=[x * 0 + 1]), "stop",
         ("0.4 times", "does not carry"), R),
        ("buckles above the load", study("buckling"), lambda x: dict(factors=[5.0], modes=[x * 0 + 1]), "note",
         ("5 times", "earlier"), None),
        ("colder than absolute zero", study("thermal", (), T20 + (("heat_flux", "+z", -900.0),)), temp(20, -400), "stop",
         ("absolute zero", "-400"), R),
        ("hotter than anything around", study("thermal", (), ends), temp(20, 120), "warn", ("hotter", "90 °c"), None),
        ("above the melting point", study("thermal", (), T20 + (("heat_flux", "+z", 900.0),)), temp(20, 1700), "warn",
         ("melt", "1,480"), None),
        ("ordinary temperatures", study("thermal", (), ends), temp(20, 90), "quiet", (), None),
        ("stretched until it tears", study("nonlinear", load=draw), pull(300.0, dict(peeq=0.6)), "stop",
         ("60 %", "tears at about 45 %"), R),
        ("stretched beyond necking", study("nonlinear", load=draw), lambda x: dict(pull(100.0)(x), peeq=0 * x[:, 0] + 0.2),
         "warn", ("20 %", "neck"), None),
        ("draft elements", study(load=draw, quadratic=False), pull(100.0), "warn", ("4-node", "too stiff"), None),
        ("time steps too long for the part's swing", study("dynamic", **dyn), swing(3e-3, 200, 5e-4), "warn",
         ("time step", "swings once"), None),
        ("still growing when the run ends", study("dynamic", **dyn), swing(0.02, 200, 5e-4, 1.0), "warn",
         ("still growing",), None),
        ("an ordinary swing", study("dynamic", **dyn), swing(0.02, 200, 5e-4), "quiet", (), None)]


# ------------------------------------------------------------------------------------------------ the window
def workspace(app, name):
    parts, shared = GEO[name]
    ws = sw.StructuralWorkspace(study(), {"kind": "made-up", "path": name, "scale_to_mm": 1.0}, os.path.join(OUT, name))
    ws._quiet = True
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 120:
        app.processEvents()
        time.sleep(0.01)
    if ws.tess is None:
        raise SystemExit(f"the made-up geometry {name} was not taken: {getattr(ws, 'geo_error', '?')}")
    return ws


def fake_mesher(geometry, mode, size, *_a, **_k):
    parts, shared = GEO[geometry["path"]]
    return boxes(os.path.join(OUT, "mesh"), parts, tess=mode == "tess", quadratic=mode != "mesh", shared=shared)


def said(ws, st, change=None):
    """(what stops the run, what is only remarked) as the window says it."""
    ws.study, ws.disabled = copy.deepcopy(st), set()
    if ws.tess is not None and not ws.study.connections:       # as the window does when the geometry is loaded
        sm.sync_connections(ws.study, ws.tess.interfaces)
    keep = sw.solvers.available_for, None
    try:
        if change == "no solvers":
            sw.solvers.available_for = lambda _st: []
        issues, _names = ws.preflight()
    finally:
        sw.solvers.available_for = keep[0]
    more = getattr(ws, "cautions", None)
    return issues, (more() if callable(more) else [])


def has(texts, words):
    return next((t for t in texts if all(w.lower() in t.lower() for w in words)), None)


def main():
    parts = [a for a in sys.argv[1:] if a in "1234"] or list("1234")
    app = QApplication.instance() or QApplication(sys.argv)
    QApplication.setAttribute(Qt.AA_DontUseNativeDialogs)
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: QMessageBox.Ok))
    mesher.run_mesher = fake_mesher
    from flowstudio import foam
    foam.find_install = lambda *a, **k: None                   # (its message must come on a PC with OpenFOAM too)
    os.makedirs(OUT, exist_ok=True)
    spaces, bad, count = {}, [], 0

    def ws_of(name):
        if name not in spaces:
            spaces[name] = workspace(app, name)
        return spaces[name]

    def check(ok, what, detail=""):
        nonlocal count
        count += 1
        if not ok:
            bad.append(what)
        print(f"  {'ok  ' if ok else 'FAIL'} {what}{'  ' + detail if detail else ''}", flush=True)

    if "1" in parts:
        print("1  every message of the check before a run")
        heard = []
        for row in messages():
            geo, st, words = row[0], row[1], [w for w in row[2:4] if w]
            issues, _w = said(ws_of(geo), st, row[4] if len(row) > 4 else None)
            words = [w for w in words if w != "no foam"]
            m = has(issues, words)
            heard += issues
            odd = [j for j in JARGON if m and re.search(rf"\b{j}", m.lower())]
            what = " + ".join(words)
            check(m and any(d in m.lower() for d in DO) and not odd, f"{st.type}: {what}",
                  "" if m and not odd else f"(not said; said instead: {issues})" if not m else f"(jargon: {odd})")
        lack = [(ln, t) for ln, t in source_messages() if not any(t.strip() in h for h in heard)]
        check(not lack, "every message in the window's check has a set-up here", "" if not lack else str(lack))

    if "2" in parts:
        print("2  mistakes that must be refused, or must carry a warning")
        for what, geo, st, level, words in mistakes():
            issues, warned = said(ws_of(geo), st)
            if level == "refuse":
                m = has(issues, words)
                check(m, f"refused: {what}", "" if m else f"(refused for: {issues}; warned: {warned})")
            else:
                m = has(warned, words)
                check(m and not issues, f"warned: {what}", "" if m and not issues else
                      f"(refused for: {issues}; warned: {warned})")

    if "3" in parts:
        print("3  right set-ups: nothing said")
        for what, geo, st in right():
            issues, warned = said(ws_of(geo), st)
            check(not issues and not warned, f"quiet: {what}", "" if not issues and not warned else
                  f"(refused for: {issues}; warned: {warned})")

    if "4" in parts:
        print("4  made-up results")
        ws = ws_of("bar")
        for what, st, field, level, words, red in results():
            ws.close_results()
            ws.study = copy.deepcopy(st)
            ws._st_run = copy.deepcopy(st)
            m = fake_mesher(ws.geometry, "mesh2" if st.quadratic else "mesh", 5.0)
            res = []
            for name in ("CalculiX (made up)", "scikit-fem (made up)"):
                f = field(np.asarray(m.nodes, float))
                if np.ndim(f.get("peeq", [])) == 0:
                    f["peeq"] = np.full(len(m.nodes), f["peeq"])
                res.append(sm.StructResult(solver=name, nodes=m.nodes, **f))
            if st.type == "nonlinear":                         # (these solvers hand over their own stress)
                from solverstudio.modules.structural import stress
                for r in res:
                    r.vm = np.zeros(len(m.nodes)) + 100.0
            ws.run_status = "done"
            ws._run_done((m, res, {}), "")
            app.processEvents()
            p = ws.results_panel
            labs = [q.text() for q in p.findChildren(QLabel)] if p is not None else []
            text = [re.sub(r"<[^>]+>", " ", t).replace("&nbsp;", " ") for t in labs]
            green = [q for q in (p.findChildren(QLabel) if p else []) if "VERIFIED" in q.text() and
                     "#1e7d32" in q.styleSheet()]
            head = {"stop": R_STOP, "warn": R_WARN}
            alarm = [t for t in text if any(h in t for h in head.values())]
            if level == "quiet":
                check(p is not None and not alarm, f"quiet: {what}", "" if not alarm else str(alarm))
                continue
            hit = has([t for t in text if level == "note" or head[level] in t], words)
            check(bool(hit) and (level != "note" or not alarm), f"{level}: {what}",
                  "" if hit else f"(the window says: {[t[:160] for t in text if t.strip()][:4]})")
            if red:
                check(p is not None and not green, "      no green banner over it")

    print(f"\n{count - len(bad)} of {count} checks passed" + (f"; failed: {len(bad)}" if bad else ""))
    print("RESULT:", "PASS" if not bad else "FAIL", flush=True)
    os._exit(0 if not bad else 1)                              # (Qt and VTK are not torn down: they can hang)


R_STOP, R_WARN = "Do not use these numbers", "Read this first"

if __name__ == "__main__":
    main()
