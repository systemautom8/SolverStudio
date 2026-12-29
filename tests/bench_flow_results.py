"""Flow study: boundary conditions, forces, results, balances and verdict against answers that are known.

    bench_flow_results.py checks                      no solver, seconds: the results table, the balances, the notes
                                                      and the verdict
    bench_flow_results.py pipe | elbow | tee          flows through a part, OpenFOAM and SU2 judged one by one
    bench_flow_results.py sphere | bubble | spheroid  flows around a part, OpenFOAM and SU2 judged one by one
    bench_flow_results.py domain | blunt | turbulent  size of the box around a part; turbulent flow around parts
                                                      and in a pipe
Exit code 0 = every check passed. Parts are written as STEP files by Gmsh/OpenCASCADE and loaded the way the window
loads them; meshes, set-up, solvers, results table and comparison are the program's own.

THE LIMIT of the solver cases, fixed before the first run: 5 % for each solver on its finer mesh, and an error that
does not grow when the mesh is refined (by more than 1 %). Reason: the program calls a study VERIFIED when its two
solvers are within 5 % of each other (crosscheck.TOL); a solver that is itself farther than that from the truth would
make the word worthless. Where a case needs another limit it says so with its reason.

pipe      A round pipe, a quarter of it between two Ideal walls, flow driven once by a speed, once by a volume flow
          (outlet at 1000 Pa), once by a mass flow (another density). Reference: Hagen and Poiseuille,
          dp/dz = 8 mu U / r^2, axis speed 2 U: W. Moebs, S. J. Ling, J. Sanny, University Physics Volume 1,
          OpenStax, section 14.7, equations 14.18 and 14.19,
          https://openstax.org/books/university-physics-volume-1/pages/14-7-viscosity-and-turbulence
          Force on the wall: momentum theorem, dp A + rho U^2 A - 4/3 rho U^2 A (the momentum of a parabolic profile
          is 4/3 of that of an even one: integral of (2 U (1 - s))^2 over s = (r/R)^2 from 0 to 1).
elbow     A 90 degree bend with a smooth contraction (area 2 : 1), all walls Ideal, water: no friction, so
          Bernoulli's equation gives the pressure drop rho/2 (U2^2 - U1^2), the total pressure is lost nowhere, and
          the momentum theorem gives the force on the walls: p1 A1 + rho Q U1 along the inflow, rho Q U2 against the
          outflow (p2 = 0). Ed Maurer, Hydraulics and Water Resources: Examples Using R, chapter 6, equations 6.2 to
          6.4, https://edm44.github.io/hydr-watres-book/momentum-in-water-flow.html
tee       Plane T-junction, both outlets at the same pressure, Re 300 (highest inlet speed, width): 0.887 of the
          flow goes straight on: R. E. Hayes, K. Nandakumar, H. Nasr-El-Din, Computers & Fluids 17, 537-553 (1989),
          in Ansys Fluid Dynamics Verification Manual, VMFL010 (Fluent 0.884, CFX 0.8837):
          https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/fbu_vm/Hlp_VMFL010.html
          (Not run with Ansys: the published page is cited.) Then the outflow of the branch is SET to what it was:
          its pressure must come out as that of the other outlet.
sphere    Drag at Re 20, 100 and 200, flow along -Z, -X and +Y at 0.02, 0.05 and 0.1 m/s: R. Clift, J. R. Grace,
          M. E. Weber, Bubbles, Drops and Particles (1978), Cd = 24/Re (1 + 0.1935 Re^0.6305) for 20 <= Re <= 260,
          read in T. Bhowmick et al., Population Distribution in the Wake of a Sphere, arXiv:2008.03074, equation 5,
          https://arxiv.org/pdf/2008.03074
bubble    A ball with an Ideal surface at Re 100: Cd = 16/Re (1 + 1/(8/Re + (1 + 3.315/sqrt(Re))/2)) = 0.3745:
          R. Mei, J. F. Klausner, C. J. Lawrence (1994), equation 13 in Q. Sun, E. Klaseboer, A universal model for
          drag on a spherical bubble, arXiv:2204.03349, https://arxiv.org/pdf/2204.03349
          Both solvers FAIL it (first run, 2026-12-25: OpenFOAM -29.2 %, SU2 -63.7 %), so the program refuses Ideal
          walls on a part in a liquid; the case goes round that refusal to keep the numbers in sight, and passes as
          long as the solvers are within the limit or the set-up is refused.
spheroid  A prolate ellipsoid (5 : 2) turned 45 degrees to the flow, Re 100: drag and LIFT, with the lift direction
          once up and once down, and a typed reference area: S. K. P. Sanjeevi, J. A. M. Kuipers, J. T. Padding,
          Int. J. Multiphase Flow 106 (2018) 325-337, equations 24 to 26 and table 3,
          https://pure.tudelft.nl/ws/files/46131105/Sanjeevi.pdf
          Limit for the lift 7 %: their fit is 3.7 % off their own runs on average, their grid error is below 3 %.
domain    The sphere with the window's default box and a larger one, Re 1 to 100: what the walls of the box cost. Both
          solvers use the same box, so their comparison cannot show it.
blunt     A flat disc and a ball in fast water (Re 100,000, turbulence model): 1.12 and 0.45: Moebs, Ling, Sanny,
          University Physics Volume 1, OpenStax, section 6.4, table 6.2,
          https://openstax.org/books/university-physics-volume-1/pages/6-4-drag-force-and-terminal-speed
          Limit 10 %: rounded handbook values, printed without an uncertainty or a Reynolds number.
turbulent A smooth pipe at Re 20,000 (a quarter of it): what SU2, which has no wall functions here, says about the
          friction beside OpenFOAM's k-omega SST with wall functions. Friction factor
          f = (1.82 log10 Re - 1.64)^-2 (Filonenko): J. H. Lienhard IV, J. H. Lienhard V, A Heat Transfer Textbook,
          6th edition (2024), equation 7.42, p. 369, for 2300 <= Re <= 5,000,000,
          https://ahtt.mit.edu/wp-content/uploads/2024/04/AHTTv600.pdf
          Limit for OpenFOAM 10 %, the one of tests/verify_flow_turbpipe.py, for which no source was found (its
          four models are judged in tests/bench_flow_turbulent.py); what this case decides is SU2, limit 5 %.
checks    The numbers of the folders are made up so that the right answer is plain; every check but those marked
          (new) failed on the program as it was before 2026-12-25.
"""
import json
import math
import os
import shutil
import subprocess
import sys
import time
import types

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from flowstudio import case, fluids, geometry, model, pipeline, results  # noqa: E402
from solverstudio.modules.cfd import crosscheck, su2  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "flow_results")
LIMIT = 0.05
BAD = []
TABLE = []


def say(*a):
    print("  ", *a, flush=True)


def check(tag, ok, text):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)


# ============================================================================================ checks without a solver
def dat(folder, name, rows, file="surfaceFieldValue.dat"):
    d = os.path.join(folder, "postProcessing", name, "0")
    os.makedirs(d, exist_ok=True)
    with open(os.path.join(d, file), "w", encoding="utf-8") as fh:
        fh.write("# Time value\n")
        for r in np.atleast_2d(rows):
            fh.write(" ".join(f"{x:.10e}" for x in r) + "\n")


def study(kinds, density=1000.0, viscosity=0.001, **ext):
    st = model.Study(name="made", type="external" if ext else "internal")
    st.fluid = fluids.Fluid("test", density, viscosity).to_dict()
    st.boundaries = [model.Boundary(k, [i + 1], v, n) for i, (k, v, n) in enumerate(kinds)]
    if ext:
        st.external = model.ExternalFlow(**ext)
    return st


def folder(name, st, flows=(), pressures=(), back=(), mom=(), walls=None, ideal=None, opens=None, patches=None):
    """A finished run's folder: flow (m3/s, out positive), pressure (Pa), momentum (N) of each opening, forces (N)."""
    import flow_folder as ff
    wd = os.path.join(OUT, "checks", name)
    rho = st.fluid_obj().density
    ff.write(wd, ff.box((0, 0, 0), (10, 10, 10), 5), lambda X: 0.0, density=rho, kind=st.type, record=False,
             case=False, forces=((0, 0, 0), (0, 0, 0)) if walls is None else (walls, (0, 0, 0)))
    if walls is None:
        shutil.rmtree(os.path.join(wd, "postProcessing", "forces_walls"))
    ext = st.type == "external"
    names = ["inlet", "outlet"] if ext else [f"bc{i}" for i, b in enumerate(st.boundaries) if b.kind != "slip_wall"]
    for i, q in enumerate(flows):
        dat(wd, ("balance_flow_" if ext else "flow_") + names[i], [50, q])
        dat(wd, "balance_abs_" + names[i], [50, abs(q) + 2 * (back[i] if back else 0.0)])
        dat(wd, "balance_mom_" + names[i], [50, *(np.asarray(mom[i], float) / rho if mom else (0, 0, 0))])
    for i, p in enumerate(pressures):
        dat(wd, "avg_" + names[i], [50, p / rho])
    for key, f in (("forces_ideal", ideal), ("balance_open", opens)):
        if f is not None:
            dat(wd, key, [50, *f, *f, 0, 0, 0], "force.dat")
    for pn, pm in (patches or {}).items():
        os.makedirs(os.path.join(wd, "VTK", pn))
        pm.save(os.path.join(wd, "VTK", pn, f"{pn}_52.vtk"))
    return wd, results.Results(wd, st)


def su2_folder(name, values, openings=None):
    wd = os.path.join(OUT, "checks", name, "su2")
    os.makedirs(wd, exist_ok=True)
    with open(os.path.join(wd, "history.csv"), "w", encoding="utf-8") as fh:
        fh.write(",".join(f'"{k}"' for k in values) + "\n" + ",".join(f"{v:.10g}" for v in values.values()) + "\n")
    with open(os.path.join(wd, "su2.cfg"), "w", encoding="utf-8") as fh:
        fh.write("ITER= 3000\nCONV_RESIDUAL_MINVAL= -11\n")
    if openings:
        with open(os.path.join(wd, "openings.json"), "w", encoding="utf-8") as fh:
            json.dump(openings, fh)
    return wd


def ball(c, r, n=64):
    """Triangles of a ball, facets n around."""
    th, ph = np.linspace(0, np.pi, n // 2 + 1), np.arange(n) * 2 * np.pi / n
    P = np.array([[np.sin(a) * np.cos(b), np.sin(a) * np.sin(b), np.cos(a)] for a in th for b in ph])
    T = []
    for i in range(n // 2):
        for j in range(n):
            a, b, d, e = i * n + j, i * n + (j + 1) % n, (i + 1) * n + j, (i + 1) * n + (j + 1) % n
            T += [[a, d, e], [a, e, b]]
    return P * r + np.asarray(c, float), np.array(T)


def brick(lo, hi):
    lo, hi = np.asarray(lo, float), np.asarray(hi, float)
    P = np.array([[(lo, hi)[i][0], (lo, hi)[j][1], (lo, hi)[k][2]] for i in (0, 1) for j in (0, 1) for k in (0, 1)])
    quads = [(0, 1, 3, 2), (4, 6, 7, 5), (0, 4, 5, 1), (2, 3, 7, 6), (0, 2, 6, 4), (1, 5, 7, 3)]
    return P, np.array([t for a, b, c, d in quads for t in ((a, b, c), (a, c, d))])


def surface(name, *parts, faces=None):
    """The parts' triangles as the program's own surface object; every part one face (faces=6: a brick's six)."""
    P, T, F, o = [], [], [], 0
    for k, (p, t) in enumerate(parts):
        P.append(p)
        T.append(t + o)
        F.append(np.repeat(np.arange(6), 2) + 1 if faces == 6 else np.full(len(t), k + 1))
        o += len(p)
    F = np.concatenate(F)
    os.makedirs(os.path.join(OUT, "checks"), exist_ok=True)
    path = os.path.join(OUT, "checks", name + ".npz")
    np.savez(path, nodes=np.vstack(P), tets=np.zeros((0, 4), int), tet_body=np.zeros(0, int), tris=np.vstack(T),
             tri_face=F, face_body=np.array([[f, 1] for f in np.unique(F)]), bodies=np.array([1]),
             body_names=np.array(["part"]))
    return geometry.MeshData(path)


def u_duct():
    """A square duct bent to a U, legs 4 and 10 long, both open towards +Y: face 1 the short leg's end, 2 the long
    leg's, 3 the walls."""
    cells = {(0, y) for y in range(4)} | {(2, y) for y in range(10)} | {(1, 0)}
    P, T, F, at = [], [], [], {}

    def node(p):
        if p not in at:
            at[p] = len(P)
            P.append(p)
        return at[p]
    sides = (((0, 3, 2, 1), None), ((4, 5, 6, 7), None), ((0, 1, 5, 4), (0, -1)), ((2, 3, 7, 6), (0, 1)),
             ((0, 4, 7, 3), (-1, 0)), ((1, 2, 6, 5), (1, 0)))
    for x, y in sorted(cells):
        c = [(x + i, y + j, k) for k in (0, 1) for i, j in ((0, 0), (1, 0), (1, 1), (0, 1))]
        for q, step_ in sides:
            nb = None if step_ is None else (x + step_[0], y + step_[1])
            if nb in cells:
                continue
            a, b, d, e = (node(c[i]) for i in q)
            T += [[a, b, d], [a, d, e]]
            F += [1 if nb == (0, 4) else 2 if nb == (2, 10) else 3] * 2
    s = surface("u", (np.array(P, float), np.array(T)))
    s.tri_face = np.array(F)
    return s


def notes(st, plan, wd):
    """What the program tells the user after this run ([] before 2026-12-25: nothing)."""
    try:
        from flowstudio import checks as ck
        return ck.run_notes(st, plan, wd)
    except (ImportError, AttributeError):
        return []


def table(r, plan=None):
    return {n: (v, u) for n, v, u in r.goal_table(plan)}


def refused(st, surf):
    """The sentence with which the program refuses to write this case; '' when it writes it."""
    try:
        case.write_case(st, surf, os.path.join(OUT, "checks", "refused"), 1)
        return ""
    except Exception as e:  # noqa: BLE001 - whatever it says is judged
        return f"{type(e).__name__}: {e}"


def checks():
    shutil.rmtree(os.path.join(OUT, "checks"), ignore_errors=True)
    q1 = 1e-5
    # ---------------------------------------------------------------- which way the fluid goes
    st = study([("inlet_velocity", 0.1, "In"), ("outlet_pressure", 0.0, "Main"), ("outlet_pressure", 500.0, "Side")])
    wd, r = folder("way", st, [-q1, 1.5 * q1, -0.5 * q1], [20.0, 0.0, 500.0], walls=(0, 0, 0))
    g = table(r)
    side, main_ = g["Side: volume flow"], g["Main: volume flow"]
    check("C1", "in" in side[1].split() and "out" in main_[1].split(),
          f"an outlet that sucks fluid in shows it: Side {side}, Main {main_}")
    said = [t for t in notes(st, {}, wd) if "Side" in t and "IN" in t]
    check("C2", bool(said), f"and the user is told: {said[:1]}")
    # ---------------------------------------------------------------- the verdict
    st = study([("inlet_velocity", 0.1, "In"), ("outlet_pressure", 0.0, "Main"), ("outlet_pressure", 0.0, "Side")])
    wd, r = folder("split", st, [-q1, 0.6 * q1, 0.4 * q1], [20.0, 0.0, 0.0], walls=(0, 0, 0))
    m = 1000.0 * q1
    sd = su2_folder("split", {"Inner_Iter": 400, "Avg_Press(bc0)": 20.1, "Avg_Press(bc1)": 0.0, "Avg_Press(bc2)": 0.0,
                              "Avg_Massflow(bc0)": m, "Avg_Massflow(bc1)": -0.8 * m, "Avg_Massflow(bc2)": -0.2 * m})
    s, rows, worst = crosscheck.compare(st, r, sd, None)
    check("C3", s == "disagree" and abs(worst - 0.2) < 1e-6, "the solvers send 60 and 80 % of the flow through the "
          f"main outlet at the same pressure drop: {s}, {worst * 100:.1f} % apart (20 % of the flow)")
    st = study([("inlet_velocity", 0.1, "In"), ("outlet_pressure", 0.0, "Out")])
    A = q1 / 0.1
    f1 = 20.0 * A + 1000.0 * 0.01 * A                   # what the bend feels along the inflow: p A + rho U^2 A
    f2 = -1000 * q1 * 0.1
    wd, r = folder("force", st, [-q1, q1], [20.0, 0.0], mom=[(f2, 0, 0), (0, -f2, 0)], walls=(f1, f2, 0),
                   opens=(-20.0 * A, 0, 0))
    op = {"bc0": {"area_m2": A, "normal": [-1, 0, 0]}, "bc1": {"area_m2": A, "normal": [0, 1, 0]}}

    def second(u_out):
        return {"Inner_Iter": 400, "Avg_Press(bc0)": 20.0, "Avg_Press(bc1)": 0.0, "Avg_Massflow(bc0)": m,
                "Avg_Massflow(bc1)": -m, "Uniformity(bc0)": 0.1, "Uniformity(bc1)": u_out}
    s0 = crosscheck.compare(st, r, su2_folder("force", second(0.1), op), None)
    s, rows, worst = crosscheck.compare(st, r, su2_folder("force", second(0.2), op), None)
    k = [x[3] for x in rows if "Force on the walls" in x[0]]
    # by hand: OpenFOAM (f1, -rho U^2 A), SU2 (f1, -4 rho U^2 A): apart by 3 rho U^2 A, part of the larger one
    want = 3 * 10.0 / math.hypot(30.0, 40.0)
    check("C4", s0[0] == "verified" and s == "disagree" and k and abs(k[0] - want) < 1e-3, "same pressure drop, "
          f"another force on the walls: {s}, {k} apart (by hand {want:.3f}); equal forces: {s0[0]}")
    sd = su2_folder("given", {"Inner_Iter": 400, "Avg_Massflow(bc0)": m})
    s = crosscheck.compare(st, r, sd, None)[0]
    check("C5", s == "unsupported", f"only the inflow in common, which the user typed: '{s}' (nothing was compared)")
    with open(os.path.join(wd, "mesh_check.json"), "w", encoding="utf-8") as fh:
        json.dump({"status": "coarse", "worst": 0.11, "rows": [["Pressure drop", "Pa", 20.0, 22.2, 0.11]]}, fh)
    sd = su2_folder("force", second(0.1), op)
    s = crosscheck.compare(st, r, sd, None)[0]
    why = crosscheck.unfinished(r, sd)
    check("C6", s == "unconverged" and "mesh" in why,
          f"the solvers agree on a mesh the mesh check calls too coarse: '{s}': {why}")
    os.remove(os.path.join(wd, "mesh_check.json"))
    up = dict(direction=[1, 0, 0], speed=0.05, lift_direction=[0, 0, 1])
    st = study([], **up)
    wd, r = folder("lift", st, walls=(1.0, 0.0, 0.3))
    rf = 0.5 * 1000 * 0.05 ** 2 * 1e-4
    sd = su2_folder("lift", {"Inner_Iter": 400, "RefForce": rf, "CD": 1 / rf, "CL": 0.2 / rf, "CFx": 1 / rf, "CFy": 0.0,
                             "CFz": 0.2 / rf})
    s, rows, worst = crosscheck.compare(st, r, sd, {"Aref_mm2": 100.0})
    check("C7", s == "disagree" and abs(worst - 0.1) < 1e-6,
          f"same drag, lift 0.3 and 0.2 N at 1 N of drag: {s}, {worst * 100:.1f} % apart")
    # ---------------------------------------------------------------- forces and coefficients
    # SU2's own history of a ball in a flow along -X (this file, sphere:100): its CD has the sign of X, not of the flow
    st = study([], **dict(up, direction=[-1, 0, 0]))
    h = {"Inner_Iter": 131, "RefForce": 0.0003921604013, "CD": -1.082595572, "CL": 0.0001871273292,
         "CFx": -1.082595572, "CFy": -0.00222293849, "CFz": 0.0001871273292}
    d = crosscheck.su2_goals(st, su2_folder("minus", h), {"Aref_mm2": 313.7})["Drag force (N)"]
    check("C8", abs(d / (1.082595572 * 0.0003921604013) - 1) < 1e-9,
          f"SU2's drag for a flow along -X: {d:+.4e} N (must be positive)")
    st = study([("slip_wall", 0.0, "Top")], **up)
    wd, r = folder("ideal", st, walls=(0.8, 0.0, 0.0), ideal=(0.2, 0.0, 0.5))
    g = table(r, {"Aref_mm2": 100.0})
    drag, lift = (g.get(f"{k} force", (float("nan"),))[0] for k in ("Drag", "Lift"))
    check("C9", abs(drag - 1.0) < 1e-9 and abs(lift - 0.5) < 1e-9, "drag 0.8 N on the walls and 0.2 N on an Ideal "
          f"face, lift 0.5 N on the Ideal face only: drag {drag:.3g}, lift {lift:.3g} N")
    wd, r = folder("noideal", st, walls=(0.8, 0.0, 0.0))
    g = table(r)
    check("C10", "Drag force" not in g and any("without the Ideal faces" in k for k in g),
          f"a run of an older version, which did not write that force, says so: {[k for k in g if 'Drag' in k]}")
    st = study([("inlet_velocity", 0.1, "In"), ("outlet_pressure", 0.0, "Out"), ("slip_wall", 0.0, "Plane")])
    wd, r = folder("plane", st, [-q1, q1], [20.0, 0.0], ideal=(0.0, 0.7, 0.0))
    g = table(r)
    check("C11", abs(g.get("Force on Ideal walls Y", (0,))[0] - 0.7) < 1e-9, "a duct whose walls are all Ideal shows "
          f"their force: {[(k, round(v[0], 3)) for k, v in g.items() if 'Force' in k]}")
    st = study([], **dict(up, ref_area_mm2=400.0))
    wd, r = folder("area", st, walls=(1.0, 0.0, 0.0))
    k = [n for n in table(r, {"Aref_mm2": 400.0}) if "Cd" in n]
    check("C12", k and "frontal" not in k[0], f"a drag coefficient on a typed area is not called 'frontal area': {k}")
    st = study([], **up)
    two = surface("two", ball((0, 0, 0), 10), ball((50, 0, 0), 10))
    a = case.plan(st, two)["Aref_mm2"] / (math.pi * 100)
    check("C13", abs(a - 1) < 0.01,
          f"frontal area of two balls one behind the other / that of one ball: {a:.4f} (1 % for the facets)")
    bar = surface("bar", brick((0, 0, 0), (10, 10, 100)), faces=6)

    def planned(re):
        st.fluid = fluids.Fluid("test", 1000.0, 1000 * 0.05 * 0.010 / re).to_dict()
        p = case.plan(st, bar)
        return p, [t for t in p.get("cautions", []) if "swing" in t]
    p, said = planned(150)
    check("C14", abs(p["Re"] / 150 - 1) < 1e-6 and p["regime"] == "laminar",
          f"a bar 10 x 100 mm across the flow at Re 150 by its width: Re {p['Re']:.0f}, {p['regime']}")
    quiet = planned(40)[1]
    check("C15", bool(said) and not quiet,
          f"its wake swings, the study is steady; said at Re 150: {said[:1]}, at Re 40: {quiet}")
    # ---------------------------------------------------------------- total pressure
    import pyvista as pv
    st = study([("inlet_velocity", 2.0, "In"), ("outlet_pressure", 0.0, "Out")])
    patches = {}
    for n, x, U in (("bc0", 0.0, ((1, 0, 0), (3, 0, 0))), ("bc1", 0.01, ((2, 0, 0), (2, 0, 0)))):
        P = np.array([[x, y, z] for z in (0.0, 0.01) for y in (0.0, 0.005, 0.01)])
        pm = pv.PolyData(P, np.array([4, 0, 1, 4, 3, 4, 1, 2, 5, 4]))
        pm.cell_data["U"], pm.cell_data["p"] = np.array(U, float), np.zeros(2)
        patches[n] = pm
    q = 2.0 * 1e-4
    wd, r = folder("total", st, [-q, q], [0.0, 0.0], walls=(0, 0, 0), patches=patches)
    g = table(r).get("Total pressure loss (inlets - outlets)", (float("nan"),))[0]
    # in: halves at 1 and 3 m/s, carried by the flow: 500 (1 * 1 + 3 * 9) / 4 = 3500 Pa; out: 500 * 4 = 2000 Pa
    check("C16", abs(g / 1500.0 - 1) < 1e-6,
          f"total pressure loss of an uneven inflow (1 and 3 m/s) that leaves evenly: {g:.1f} Pa (by hand 1500)")
    # ---------------------------------------------------------------- probe
    f = os.path.join(wd, "VTK", "esi_52.vtk")
    m = pv.read(f)
    for data, P in ((m.cell_data, m.cell_centers().points), (m.point_data, m.points)):
        y = np.asarray(P, float)[:, 1]                  # shear: 100 m/s and 3000 Pa per metre
        data["U"], data["p"] = np.column_stack([100 * y, 0 * y, 0 * y]), 3.0 * y
    m.save(f)
    r = results.Results(wd, st)
    v, pr = r.probe("U", (1.0, 1.0, 1.0)), r.probe("p", (1.0, 1.0, 1.0))
    check("C27", abs(v[0] - 0.1) < 1e-6 and abs(pr - 3.0) < 1e-4, "the probe reads the point that is clicked, not the "
          f"whole cell of 5 mm around it: {v[0]:.3g} m/s, {pr:.3g} Pa (by hand 0.1 and 3)")
    # ---------------------------------------------------------------- balances
    st = study([("inlet_velocity", 0.1, "In"), ("outlet_pressure", 0.0, "Out")])
    good = dict(mom=[(f2, 0, 0), (0, -f2, 0)], opens=(-20.0 * A, 0, 0))

    def told(name, words, flows=(-q1, q1), walls=(f1, f2, 0), **kw):
        wd, _r = folder(name, st, flows, [20.0, 0.0], walls=walls, **good, **kw)
        return [t for t in notes(st, {}, wd) if any(w in t for w in words)]
    a = told("closed", ("balance", "flow out", "runs back"))
    b = told("mass", ("does not flow out",), flows=(-q1, 0.97 * q1))
    check("C17", not a and b, f"3 % of the inflow missing at the outlet is said: {b}; a run that balances: {a}")
    b = told("moment", ("does not balance",), walls=(0.9 * f1, f2, 0))
    check("C18", bool(b), f"a wall force 10 % off what enters and leaves is said: {b}")
    b = told("eddy", ("back through the opening",), back=[0.0, 0.05 * q1])
    check("C19", bool(b), f"an eddy across the outlet is said: {b}")
    # ---------------------------------------------------------------- the way through an opening
    s, wound = u_duct(), []
    for turned in ((), (1,), (1, 2, 3)):                # the mesher winds the faces of fluid taken from a part any way
        v = types.SimpleNamespace(nodes=s.nodes, tris=s.tris.copy(), tri_face=s.tri_face)
        t = np.isin(v.tri_face, turned)
        v.tris[t] = v.tris[t][:, ::-1]
        wound += [case.face_normal(v, [f], np.array([2.5, 7.0, 0.5])) for f in (1, 2)]
    check("C23", np.allclose(wound, [[0, 1, 0]] * 6), "both openings of a U-bend point out of the fluid (+Y), for a "
          f"point inside the long leg and any winding: {[np.round(w, 2).tolist() for w in wound]}")
    # ---------------------------------------------------------------- refused before the run
    part = surface("part", brick((0, 0, 0), (10, 10, 10)), faces=6)
    for tag, gas in (("C20", False), ("C21", True)):
        st = study([("inlet_velocity", 0.2, "Jet"), ("slip_wall", 0.0, "Top")], **up)
        if gas:
            st.gas.enabled, st.external.speed = True, 700.0
            st.boundaries[0].kind, st.boundaries[0].value = "outlet_supersonic", 0.0
        said = refused(st, part)
        check(tag, "Jet" in said and "part" in said, f"{'gas' if gas else 'liquid'}: an opening on a face of a part in "
              f"the flow is refused by name: {said[:170] or 'accepted'}")
    st.boundaries = st.boundaries[1:]
    gas = refused(st, part)
    st.gas.enabled, st.external.speed = False, 0.05
    said = refused(st, part)
    check("C22", "Top" in said and "too low" in said,
          f"an Ideal face on it in a liquid is refused with the reason (see bubble): {said[:260] or 'accepted'}")
    st.boundaries = []
    said = refused(st, part)
    check("C25 (new)", not said and not gas, f"accepted: the part without conditions in a liquid ({said or 'yes'}), "
          f"with an Ideal face in a gas ({gas or 'yes'})")

    def curved(speed, surf, walls):
        s1 = study([("inlet_velocity", speed, "In"), ("outlet_pressure", 0.0, "Out"), ("slip_wall", 0.0, "Side")])
        s1.boundaries[2].faces = walls
        return [t for t in case.plan(s1, surf).get("cautions", []) if "curved" in t]
    said, quiet = curved(0.05, s, [3]), curved(0.9, s, [3]) + curved(0.05, part, [3, 4, 5, 6])
    check("C26", bool(said) and not quiet, "Ideal walls along which the flow turns at a low Reynolds number (57) are "
          f"named: {said[:1]}; at 1000, or flat ones: {quiet}")
    st.solve.steady = False
    said = refused(st, part)
    check("C24", "changes with time" in said,
          f"a study file that asks for a time-dependent flow is refused: {said[:170] or 'solved as steady'}")


# ========================================================================================================== the parts
MAKE = r'''
import math, os, sys, gmsh
out, names = sys.argv[1], sys.argv[2].split(",")
os.makedirs(out, exist_ok=True)
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0)
gmsh.option.setNumber("Geometry.OCCUnionUnify", 1)
occ = gmsh.model.occ
def qpipe(L=40):                                # a quarter of a pipe, radius 5, length 40
    occ.addCylinder(0, 0, 0, 0, 0, L, 5, angle=math.pi / 2)
def qpipe160():
    qpipe(160)
def elbow():                                    # half (y >= 0) of a bend: in along +z, out along +x, bore 10 -> 7.0711
    r1, r2, R = 5.0, 5.0 / math.sqrt(2.0), 15.0
    def half(x, y, z, r):                       # half disc in the plane z, centre (x, y), y >= 0
        a, b, c = occ.addPoint(x - r, y, z), occ.addPoint(x, y + r, z), occ.addPoint(x + r, y, z)
        o = occ.addPoint(x, y, z)
        edge = [occ.addCircleArc(a, o, b), occ.addCircleArc(b, o, c), occ.addLine(c, a)]
        return occ.addPlaneSurface([occ.addCurveLoop(edge)])
    leg = occ.extrude([(2, half(0, 0, -15, r1))], 0, 0, 15)
    bend = occ.revolve([(2, half(0, 0, 0, r1))], R, 0, 0, 0, 1, 0, math.pi / 2)
    # contraction (cosine) and outlet: a profile turned half round the axis z = 15 of the outflow
    n, L, x0, z0 = 24, 15.0, R, R
    rad = lambda i: r2 + (r1 - r2) * 0.5 * (1 + math.cos(math.pi * i / n))
    pts = [occ.addPoint(x0 + L * i / n, 0, z0 + rad(i)) for i in range(n + 1)]
    e = occ.addPoint(x0 + L + 8, 0, z0 + r2); f = occ.addPoint(x0 + L + 8, 0, z0); s = occ.addPoint(x0, 0, z0)
    edge = [occ.addSpline(pts), occ.addLine(pts[-1], e), occ.addLine(e, f), occ.addLine(f, s), occ.addLine(s, pts[0])]
    noz = occ.revolve([(2, occ.addPlaneSurface([occ.addCurveLoop(edge)]))], x0, 0, z0, 1, 0, 0, -math.pi)
    v = [t for t in leg + bend + noz if t[0] == 3]
    occ.fuse(v[:1], v[1:])
def tee():                                      # main channel along x, 10 wide, branch down; 2 thick
    a = occ.addBox(-110, 0, 0, 150, 10, 2); b = occ.addBox(0, -30, 0, 10, 30, 2)
    occ.fuse([(3, a)], [(3, b)])
def spheroid():                                 # 5 : 2, volume of a ball of 20, long axis 45 degrees between x and z
    b = 10.0 / 2.5 ** (1.0 / 3.0)
    s = occ.addSphere(0, 0, 0, 1.0)
    occ.dilate([(3, s)], 0, 0, 0, 2.5 * b, b, b)
    occ.rotate([(3, s)], 0, 0, 0, 0, 1, 0, -math.pi / 4)
def disc():                                     # flat disc across x, diameter 100, thickness 5
    occ.addCylinder(0, 0, 0, 5, 0, 0, 50)
for n in names:
    globals()[n](); occ.synchronize(); gmsh.write(f"{out}/{n}.step"); gmsh.clear()
gmsh.finalize()
'''


def step(name):
    d = os.path.join(OUT, "geo")
    p = subprocess.run([sys.executable, "-c", MAKE, d, name], capture_output=True, text=True)
    if p.returncode:
        raise RuntimeError(p.stderr[-1500:])
    return model.Geometry(kind="file", path=os.path.join(d, name + ".step"))


def faces_at(tess, test):
    """Faces all of whose points satisfy test(points)."""
    return [f for f in tess.faces if np.all(test(tess.nodes[tess.face_nodes([f])]))]


# =========================================================================================================== the runs
def foam_run(st, wd):
    """The study through the program's own path; (plan, results, values of its table, "3 mm")."""
    t0 = time.time()
    shutil.rmtree(wd, ignore_errors=True)
    pl, res, _job = pipeline.run_blocking(st, wd, log=lambda s: None)
    if not res.get("ok"):
        raise RuntimeError(f"OpenFOAM did not finish: {res.get('msg')}")
    r = results.Results(wd, st)
    say(f"OpenFOAM {os.path.basename(wd)}: {r.n_cells:,} cells of {pl['cell_mm']:.3g} mm, {r.iterations} iterations, "
        f"{pl['regime']}, Re {pl['Re']:.4g}, {time.time() - t0:.0f} s")
    if r.unsettled:
        say("NOT SETTLED:", r.unsettled[:150])
    b = r.balance() if hasattr(r, "balance") else None
    if b:
        from flowstudio import balance
        gap = "" if b["force_gap"] is None else f" (force gap {b['force_gap']:.2e})"
        say(" ".join(balance.lines(b)) + gap)
    return pl, r, {n: v for n, v, _u in r.goal_table(pl)}, f"{pl['cell_mm']:.3g} mm"


def su2_run(st, pl, wd, h):
    """SU2 on its own mesh of size h (mm); (values of the last iteration, goals of the comparison)."""
    t0 = time.time()
    shutil.rmtree(wd, ignore_errors=True)
    os.makedirs(wd)
    surf = pipeline.surface(st, wd)
    line = su2.make_mesh(st, pl, wd, h_surf=h)
    if st.type == "internal":
        su2.run_calibrated(st, pl, wd, surf, threads=4, on_line=lambda s: say(s) if "calibration" in s else None)
    else:
        su2.write_cfg(st, pl, wd, surf=surf)
        su2.run(wd, threads=4)
    v, it = su2.history(wd)
    lim = ", STOPPED AT ITS LIMIT" if crosscheck.su2_at_limit(wd) else ""
    say(f"SU2 {os.path.basename(wd)}: {line}; {it} iterations{lim}, {time.time() - t0:.0f} s")
    return v, crosscheck.su2_goals(st, wd, pl)


def verdict(st, r, wd, pl):
    s, rows, worst = crosscheck.compare(st, r, wd, pl)
    say(f"verdict {s}, largest difference {worst * 100:.2f} %: "
        + "; ".join(f"{k} {a if a is None else round(a, 9)} / {b if b is None else round(b, 9)}"
                    + ("" if d is None else f" ({d * 100:.2f} %)") for k, a, b, d in rows))
    if s == "unconverged":
        say("because:", crosscheck.unfinished(r, wd))
    return s, worst


def su2_field(wd):
    """SU2's solution as a volume in mm with its own fields."""
    import pyvista as pv
    return pv.read(os.path.join(wd, "flow.vtu")).scale(1000.0)


def across(mesh, name, point, normal):
    """Area average of a field over a section, for cell values (OpenFOAM) and point values (SU2) alike."""
    s = mesh.slice(normal=normal, origin=point).triangulate().compute_cell_sizes(length=False, volume=False)
    if name not in s.cell_data:
        s = s.point_data_to_cell_data(pass_point_data=True)
    a, v = np.asarray(s.cell_data["Area"]), np.asarray(s.cell_data[name])
    return float((v * a).sum() / a.sum())


def judge(tag, what, solver, meshes, values, exact, unit="", limit=LIMIT, scale=None, refused=False):
    """The finest mesh within the limit, and no growth of the error by refinement beyond 1 %. refused: the program does
    not run such a study, so numbers outside the limit reach nobody."""
    ref = abs(exact) if scale is None else scale
    e = [(v - exact) / ref for v in values]
    ok = abs(e[-1]) <= limit and (len(e) < 2 or abs(e[-1]) <= abs(e[0]) + 0.01)
    TABLE.append((what, solver, values[-1], exact, e[-1]))
    seen = ", ".join(f"{v:.5g} ({x * 100:+.2f} %) at {m}" for m, v, x in zip(meshes, values, e))
    check(tag, ok or refused, f"{solver}, {what}: {seen}; reference {exact:.5g} {unit}, limit {limit * 100:g} %"
          + (" - NOT WITHIN THE LIMIT; the program refuses this set-up" if refused and not ok else ""))


def pipe():
    """Quarter pipe; p1 speed, p2 volume flow and 1000 Pa at the outlet, p3 mass flow and half the density."""
    import pyvista as pv
    R, L, U, mu = 5.0, 40.0, 0.04, 0.02
    A4 = math.pi * R ** 2 / 4 * 1e-6
    Q, M = U * A4 * 60000, 1000 * U * A4                # L/min, kg/s
    geo = step("qpipe")
    wd0 = os.path.join(OUT, "pipe")
    z1, z2 = 22.0, 34.0

    def make(kind, value, rho, pout, level):
        fluid = fluids.Fluid("test", rho, mu).to_dict()
        st = model.Study(name="qpipe", type="internal", geometry=geo, fluid=fluid)
        t = pipeline.tessellate(st, wd0)
        planes = [f for i in (0, 1) for f in faces_at(t, lambda P: np.abs(P[:, i]) < 1e-3)]
        st.boundaries = [model.Boundary(kind, faces_at(t, lambda P: P[:, 2] < 1e-3), value, "Inlet"),
                         model.Boundary("outlet_pressure", faces_at(t, lambda P: P[:, 2] > L - 1e-3), pout, "Outlet"),
                         model.Boundary("slip_wall", planes, 0.0, "Planes")]
        st.mesh.level = level
        assert [len(b.faces) for b in st.boundaries] == [1, 1, 2], "faces of the pipe not found"
        return st

    def read(mesh, p, speed, zw, pw):
        """Gradient between two sections (Pa/m), speed at the axis and at half the area's radius, pressure drop along
        the wall (Pa/m), mean pressure of the second section (Pa)."""
        a, b = (across(mesh, p, (1, 1, z), (0, 0, 1)) for z in (z1, z2))
        band = [np.average(pw[np.abs(zw - z) < 1.5]) for z in (z1, z2)]
        mid, z = 0.5 * R * math.sqrt(0.5), 0.5 * (z1 + z2)
        per_m = 1e3 / (z2 - z1)
        return (a - b) * per_m, speed((0.15, 0.15, z)), speed((mid, mid, z)), (band[0] - band[1]) * per_m, b

    def of(st, name):
        pl, r, g, size = foam_run(st, os.path.join(wd0, name))
        pm = r.patches["walls"]
        z = np.asarray(pm.cell_centers().points)[:, 2]
        v = read(r.mesh, "p", lambda P: float(np.linalg.norm(r.probe("U", P))), z, np.asarray(pm.cell_data["p"]))
        return pl, r, g, size, v

    def second(st, pl, name, h):
        wd = os.path.join(wd0, name)
        _v, g = su2_run(st, pl, wd, h)
        m = su2_field(wd)
        s = m.extract_surface(algorithm="dataset_surface")
        P = np.asarray(s.points)
        w = np.abs(np.hypot(P[:, 0], P[:, 1]) - R) < 0.05 * h

        def speed(x):
            q = pv.PolyData(np.array([x], float)).sample(m)
            return float(np.linalg.norm(np.asarray(q.point_data["Velocity"])[0]))
        return g, read(m, "Pressure", speed, P[w, 2], np.asarray(s.point_data["Pressure"])[w])
    G = 8 * mu * U / (R * 1e-3) ** 2
    axis, half = 2 * U * (1 - 2 * 0.15 ** 2 / R ** 2), 2 * U * (1 - 0.25)
    what = ("pressure gradient, inlet velocity", "speed on the axis", "speed at half the radius",
            "pressure drop along the wall")
    refs = ((G, "Pa/m"), (axis, "m/s"), (half, "m/s"), (G, "Pa/m"))

    def wall_force(dp):
        return dp * A4 - 1000 * U ** 2 * A4 / 3
    runs = []
    for k in (2, 3, 4):
        st = make("inlet_velocity", U, 1000.0, 0.0, k)
        runs.append(of(st, f"p1_level{k}"))
    pl, r, g, size, _v = runs[-1]
    for i, (w, (ref, unit)) in enumerate(zip(what, refs)):
        judge(f"P{i + 1}", w, "OpenFOAM", [x[3] for x in runs], [x[4][i] for x in runs], ref, unit)
    dp = g["Pressure drop (inlets - outlets, static)"]
    judge("P5", "force on the wall along the pipe", "OpenFOAM", [size], [g["Force on walls Z"]], wall_force(dp), "N")
    qi, qo = g["Inlet: volume flow"], g["Outlet: volume flow"]
    check("P6", abs(qi / Q - 1) < 0.01 and abs(qo / Q - 1) < 0.01, f"OpenFOAM, volume flow {qi:.5g} in, {qo:.5g} out, "
          f"speed x area = {Q:.5g} L/min (1 %: facets of the round wall)")
    hs = (0.6, 0.42)
    two = [second(st, pl, f"p1_su2_{h}", h) for h in hs]
    names = [f"{h:g} mm" for h in hs]
    for i, (w, (ref, unit)) in enumerate(zip(what, refs)):
        judge(f"P{i + 7}", w, "SU2", names, [x[1][i] for x in two], ref, unit)
    g2 = two[-1][0]
    F2 = g2.get("Force on the walls (N)")
    if F2 is not None:                                  # (the program did not compare it before 2026-12-25)
        judge("P11", "force on the wall along the pipe", "SU2", names[-1:], [F2.vec[2]],
              wall_force(g2["Pressure drop (Pa)"]), "N")
    verdict(st, r, os.path.join(wd0, f"p1_su2_{hs[-1]}"), pl)
    say(f"(that comparison is no part of this case: the pressure drop includes the inlet, where SU2 needs the cells of "
        f"the window's own rule, {su2.crosscheck_size(st, pl):.2g} mm; tests/verify_flow_pipe_example.py runs those)")
    # the same flow driven by a volume flow, the outlet at 1000 Pa
    st = make("inlet_volume_flow", Q, 1000.0, 1000.0, 3)
    pl, r, g, size, v = of(st, "p2")
    lev = 1000.0 + G * (L - z2) * 1e-3
    what = ("pressure gradient, inlet volume flow", "static pressure with 1000 Pa at the outlet")
    judge("P12", what[0], "OpenFOAM", [size], v[:1], G, "Pa/m")
    judge("P13", what[1], "OpenFOAM", [size], v[4:], lev, "Pa", limit=0.002)
    po, qi = g["Outlet: average static pressure"], g["Inlet: volume flow"]
    check("P14", abs(po - 1000) < 1 and abs(qi / Q - 1) < 1e-3, f"OpenFOAM, outlet pressure {po:.2f} Pa (typed 1000), "
          f"inflow {qi:.6g} L/min (typed {Q:.6g})")
    _g, v = second(st, pl, "p2_su2", hs[-1])
    judge("P15", what[0], "SU2", names[-1:], v[:1], G, "Pa/m")
    judge("P16", what[1], "SU2", names[-1:], v[4:], lev, "Pa", limit=0.002)
    # mass flow, half the density: twice the speed
    st = make("inlet_mass_flow", M, 500.0, 0.0, 3)
    pl, r, g, size, v = of(st, "p3")
    judge("P17", "pressure gradient, inlet mass flow at 500 kg/m3", "OpenFOAM", [size], v[:1], 2 * G, "Pa/m")
    mi, mo = g["Inlet: mass flow"], g["Outlet: mass flow"]
    check("P18", abs(mi / M - 1) < 1e-3 and abs(mo / M - 1) < 5e-3,
          f"OpenFOAM, mass flow {mi:.6g} in, {mo:.6g} out (typed {M:.6g} kg/s)")
    _g, v = second(st, pl, "p3_su2", hs[-1])
    judge("P19", "pressure gradient, inlet mass flow at 500 kg/m3", "SU2", names[-1:], v[:1], 2 * G, "Pa/m")


def elbow():
    """No friction anywhere: Bernoulli and the momentum theorem."""
    rho, U1 = 998.2, 0.1
    A1, A2, U2 = math.pi * 25e-6, math.pi * 12.5e-6, 2 * U1
    drop = 0.5 * rho * (U2 ** 2 - U1 ** 2)
    along_out, along_in = -rho * U2 ** 2 * A2, drop * A1 + rho * U1 ** 2 * A1
    nan = float("nan")
    wd0 = os.path.join(OUT, "elbow")
    fluid = fluids.Fluid("water", rho, 1.002e-3).to_dict()
    st = model.Study(name="elbow", type="internal", geometry=step("elbow"), fluid=fluid)
    t = pipeline.tessellate(st, wd0)
    inn, out = faces_at(t, lambda P: P[:, 2] < -15 + 1e-3), faces_at(t, lambda P: P[:, 0] > 38 - 1e-3)
    st.boundaries = [model.Boundary("inlet_velocity", inn, U1, "Inlet"),
                     model.Boundary("outlet_pressure", out, 0.0, "Outlet"),
                     model.Boundary("slip_wall", [f for f in t.faces if f not in inn + out], 0.0, "Walls")]
    assert len(inn) == 1 and len(out) == 1
    q2, tot = 0.5 * rho * U2 ** 2, drop + 0.5 * rho * U1 ** 2

    def all_of(tag, who, runs):
        """runs: (mesh, pressure drop, total pressure loss, force along the outflow and the inflow, total pressure on
        the wall)"""
        m = [x[0] for x in runs]
        for i, (w, ref, unit, scale) in enumerate((
                ("pressure drop of a frictionless contraction (Bernoulli)", drop, "Pa", None),
                ("total pressure loss (none), part of rho U2^2 / 2", 0.0, "Pa", q2),
                ("force on the bend along the outflow", along_out, "N", None),
                ("force on the bend along the inflow", along_in, "N", None),
                ("total pressure on the wall", tot, "Pa", None))):
            judge(f"{tag}{i + 1}", w, who, m, [x[i + 1] for x in runs], ref, unit, scale=scale)
    runs = []
    for k in (3, 4):
        st.mesh.level = k
        pl, r, g, size = foam_run(st, os.path.join(wd0, f"level{k}"))
        f = [2 * g.get(f"Force on Ideal walls {a}", nan) for a in "XZ"]          # half model
        pm = r.patches["bc2"]
        w = np.asarray(pm.cell_data["p_total"])[np.asarray(pm.cell_centers().points)[:, 1] > 0.5]      # (not y = 0)
        runs.append((size, g["Pressure drop (inlets - outlets, static)"],
                     g.get("Total pressure loss (inlets - outlets)", nan), *f, float(w.mean())))
        say(f"total pressure on the wall: {w.mean():.4g} Pa, spread {w.std():.2g} Pa")
    all_of("E", "OpenFOAM", runs)
    two = []
    for h in (0.7, 0.5):
        wd = os.path.join(wd0, f"su2_{h}")
        hv, g2 = su2_run(st, pl, wd, h)
        F = g2.get("Force on the walls (N)")
        F = np.full(3, nan) if F is None else 2 * np.asarray(F.vec)
        s = su2_field(wd).extract_surface(algorithm="dataset_surface")
        P, p, u = (np.asarray(x) for x in (s.points, s.point_data["Pressure"], s.point_data["Velocity"]))
        w = (p + 0.5 * rho * (u ** 2).sum(1))[(P[:, 1] > 0.5) & (P[:, 2] > -14) & (P[:, 0] < 37)]
        loss = hv.get("Avg_TotalPress(bc0)", nan) - hv.get("Avg_TotalPress(bc1)", nan)
        two.append((f"{h:g} mm", g2["Pressure drop (Pa)"], loss, F[0], F[2], float(w.mean())))
        say(f"total pressure on the wall: {w.mean():.4g} Pa, spread {w.std():.2g} Pa")
    all_of("F", "SU2", two)
    verdict(st, r, wd, pl)


def tee():
    """Division of the flow over two outlets; then the branch's outflow is set and its pressure comes out."""
    W, um = 10.0, 0.1 / 1.5                          # width, mean speed: highest speed of the developed inflow 0.1 m/s
    rho, mu = 1000.0, 1000.0 * 0.1 * 0.010 / 300
    wd0 = os.path.join(OUT, "tee")
    fluid = fluids.Fluid("test", rho, mu).to_dict()
    st = model.Study(name="tee", type="internal", geometry=step("tee"), fluid=fluid)
    t = pipeline.tessellate(st, wd0)
    pick = {"in": faces_at(t, lambda P: P[:, 0] < -110 + 1e-3), "main": faces_at(t, lambda P: P[:, 0] > 40 - 1e-3),
            "branch": faces_at(t, lambda P: P[:, 1] < -30 + 1e-3),
            "planes": faces_at(t, lambda P: P[:, 2] < 1e-3) + faces_at(t, lambda P: P[:, 2] > 2 - 1e-3)}
    assert [len(v) for v in pick.values()][:3] == [1, 1, 1] and len(pick["planes"]) >= 2, pick
    st.boundaries = [model.Boundary("inlet_velocity", pick["in"], um, "Inlet"),
                     model.Boundary("outlet_pressure", pick["main"], 0.0, "Main"),
                     model.Boundary("outlet_pressure", pick["branch"], 0.0, "Branch"),
                     model.Boundary("slip_wall", pick["planes"], 0.0, "Planes")]
    st.solve.max_iterations = 3000
    Q = um * W * 2e-6                                                     # m3/s
    share, names = [], []
    for h in (1.0, 0.7):                                                  # (0.5 mm on 2026-12-25: 0.88147, -0.62 %)
        st.mesh.cell_size_mm = h
        pl, r, g, size = foam_run(st, os.path.join(wd0, f"h{h}"))
        q = [r.flow_rate(f"bc{i}") for i in range(3)]
        share.append(q[1] / (q[1] + q[2]))
        names.append(size)
    judge("T1", "part of the flow that goes straight on", "OpenFOAM", names, share, 0.887)
    gap = abs(q[1] + q[2] + q[0]) / abs(q[0])
    qi, qm, qb = (g[f"{n}: volume flow"] for n in ("Inlet", "Main", "Branch"))
    check("T2", gap < 0.01 and abs(qm + qb - qi) < 0.01 * qi, "OpenFOAM, what flows in flows out: "
          f"{gap:.2e} of the inflow apart (table: in {qi:.5g}, out {qm:.5g} and {qb:.5g} L/min)")
    two, hs = [], (1.0, 0.7)
    for h in hs:
        hv, _g = su2_run(st, pl, os.path.join(wd0, f"su2_{h}"), h)
        q = [-hv[f"Avg_Massflow(bc{i})"] for i in range(3)]
        two.append(q[1] / (q[1] + q[2]))
        say(f"SU2: in {-q[0]:.5g}, main {q[1]:.5g}, branch {q[2]:.5g} kg/s")
    judge("T3", "part of the flow that goes straight on", "SU2", [f"{h:g} mm" for h in hs], two, 0.887)
    verdict(st, r, os.path.join(wd0, f"su2_{hs[-1]}"), pl)
    # the branch's outflow set to what it was: its pressure must be that of the main outlet, 0 Pa. Limit: 5 % of the
    # dynamic pressure of the inflow, rho u^2 / 2 with the highest speed (5 Pa) = 0.25 Pa
    lim = 0.05 * 0.5 * rho * 0.1 ** 2
    want = (1 - share[-1]) * Q * 6e4
    st.boundaries[2] = model.Boundary("outlet_volume_flow", pick["branch"], want, "Branch")
    pl, r, g, size = foam_run(st, os.path.join(wd0, "set"))
    p, q, qm = g["Branch: average static pressure"], r.flow_rate("bc2") * 6e4, r.flow_rate("bc1") * 6e4
    check("T4", abs(p) < lim and abs(q / want - 1) < 1e-3, f"OpenFOAM, outflow of the branch set to {want:.5g} L/min: "
          f"{q:.5g} leaves, its pressure {p:+.4f} Pa (0, limit {lim:.2f}), main outlet {qm:.5g} L/min")
    want = (1 - two[-1]) * Q * 6e4
    st.boundaries[2].value = want
    try:
        wd = os.path.join(wd0, "su2_set")
        hv, _g = su2_run(st, pl, wd, hs[-1])
        p, q = hv["Avg_Press(bc2)"], -hv["Avg_Massflow(bc2)"] / rho * 6e4
        check("T5", abs(p) < lim and abs(q / want - 1) < 0.01 and not crosscheck.su2_at_limit(wd), "SU2, outflow of "
              f"the branch set to {want:.5g} L/min: {q:.5g} leaves, its pressure {p:+.4f} Pa (0, limit {lim:.2f})")
    except (RuntimeError, ValueError) as e:
        check("T5", False, f"SU2, outflow of the branch set: {str(e)[:300]}")


def cd_ball(re):
    return 24 / re * (1 + 0.1935 * re ** 0.6305)


def ball_study(re, direction, level, u=0.05, sides=5.0, up=3.0, down=8.0, ideal=False):
    st = model.Study(name="ball", type="external", geometry=model.Geometry(kind="sphere", dims={"r": 10}),
                     fluid=fluids.Fluid("test", 1000.0, 1000.0 * u * 0.02 / re).to_dict())
    ax = int(np.argmax(np.abs(direction)))
    st.external = model.ExternalFlow(direction=list(direction), speed=u, upstream=up, downstream=down, sides=sides,
                                     lift_direction=[float(i == (ax + 1) % 3) for i in range(3)])
    st.mesh.level = level
    st.solve.max_iterations = 3000
    if ideal:
        t = pipeline.tessellate(st, os.path.join(OUT, "geo"))
        st.boundaries = [model.Boundary("slip_wall", [int(f) for f in t.faces], 0.0, "Surface")]
    return st


def q_ball(u=0.05):
    """Dynamic pressure x frontal area, N."""
    return 0.5 * 1000 * u ** 2 * math.pi * 0.01 ** 2


def sphere(which=("20", "100", "200")):
    """Each Reynolds number along another axis of the program and at another speed."""
    for re, d, u, axis in ((20.0, (0, 0, -1.0), 0.02, "-Z"), (100.0, (-1.0, 0, 0), 0.05, "-X"),
                           (200.0, (0, 1.0, 0), 0.1, "+Y")):
        tag = f"S{re:g}"
        if tag[1:] not in which:
            continue
        what = f"drag coefficient at Re {re:g} along {axis}"
        cd, names = [], []
        for k in (4, 5):
            st = ball_study(re, d, k, u=u)
            pl, r, g, size = foam_run(st, os.path.join(OUT, "sphere", f"{tag}_{k}"))
            cd.append(g["Drag force"] / q_ball(u))
            names.append(size)
            say(f"shown {g['Drag coefficient Cd (frontal area)']:.4f}, "
                f"lift/drag {g['Lift force'] / g['Drag force']:+.4f}")
        judge(f"{tag}a", what, "OpenFOAM", names, cd, cd_ball(re))
        two, hs = [], (1.0, 0.7)
        for h in hs:
            wd = os.path.join(OUT, "sphere", f"{tag}_su2_{h}")
            hv, g2 = su2_run(st, pl, wd, h)
            two.append(g2["Drag force (N)"] / q_ball(u))
            say("SU2's own " + ", ".join(f"{k} {hv[k]:+.6f}" for k in ("CD", "CFx", "CFy", "CFz")))
        judge(f"{tag}b", what, "SU2", [f"{h:g} mm" for h in hs], two, cd_ball(re))
        s, worst = verdict(st, r, wd, pl)
        check(f"{tag}c", (s in ("verified", "unconverged")) == (worst <= LIMIT),
              f"verdict '{s}' at {worst * 100:.2f} %")


def bubble():
    re = 100.0
    cd0 = 16 / re * (1 + 1 / (8 / re + 0.5 * (1 + 3.315 / math.sqrt(re))))
    what = "drag coefficient of a ball with an Ideal surface"
    st = ball_study(re, (1.0, 0, 0), 4, ideal=True)
    try:
        from flowstudio import checks as ck
        said, ck.refusals = ck.refusals(st), lambda *a, **k: []
    except ImportError:                                 # (before 2026-12-25 nothing was refused)
        said = []
    no = any("Surface" in t for t in said)
    say("refused before the run:", said or "no")
    cd, names = [], []
    for k in (4, 5):
        st = ball_study(re, (1.0, 0, 0), k, ideal=True)
        pl, r, g, size = foam_run(st, os.path.join(OUT, "bubble", f"level{k}"))
        cd.append(g.get("Drag force", float("nan")) / q_ball())
        names.append(size)
        f = r.forces("forces_ideal")
        say(f"pressure part {f['pressure'][0] / q_ball():.4f}, friction part {f['viscous'][0] / q_ball():.4f}")
    judge("B1", what, "OpenFOAM", names, cd, cd0, refused=no)
    two, hs = [], (1.0, 0.7)
    for h in hs:
        wd = os.path.join(OUT, "bubble", f"su2_{h}")
        _v, g2 = su2_run(st, pl, wd, h)
        two.append(g2["Drag force (N)"] / q_ball())
    judge("B2", what, "SU2", [f"{h:g} mm" for h in hs], two, cd0, refused=no)
    verdict(st, r, wd, pl)


def spheroid():
    re, phi = 100.0, math.pi / 4
    a0, a90 = (23.10, 3.397, 0.364, 0.0008, 0.169), (27.93, 4.286, 0.234, 0.0018, 0.815)
    b = (4.484, 1.326, 0.122, 0.0, 0.0, 0.016, 0.286, -0.010, 0.332)

    def along(a):                                       # equation 25
        e = math.exp(-a[3] * re)
        return (a[0] / re + a[1] / re ** a[2]) * e + a[4] * (1 - e)
    CD = along(a0) + (along(a90) - along(a0)) * math.sin(phi) ** 2                       # equation 24
    CL = ((b[0] / re + b[1] / re ** b[2] + b[3] / re ** b[4]) * math.sin(phi) ** (1 + b[5] * re ** b[6])
          * math.cos(phi) ** (1 + b[7] * re ** b[8]))                                    # equation 26
    rho, u, d = 1000.0, 0.05, 0.02
    q = 0.5 * rho * u ** 2 * math.pi * d ** 2 / 4
    geo = step("spheroid")
    res = []
    for k, up in ((4, 1.0), (5, -1.0)):
        st = model.Study(name="spheroid", type="external", geometry=geo,
                         fluid=fluids.Fluid("test", rho, rho * u * d / re).to_dict())
        # long axis from -x-z to +x+z, flow along +X: the force across the flow points to +Z (nose up)
        st.external = model.ExternalFlow(direction=[1, 0, 0], speed=u, upstream=4, downstream=8, sides=4,
                                         lift_direction=[0, 0, up], ref_area_mm2=math.pi * 100)
        st.mesh.cell_size_mm = d * 1000 / case.NCROSS_EXTERNAL[k]
        st.solve.max_iterations = 3000
        pl, r, g, size = foam_run(st, os.path.join(OUT, "spheroid", f"level{k}"))
        cd = next((v for n, v in g.items() if n.startswith("Drag coefficient")), float("nan"))
        res.append((size, cd, up * g["Lift force"] / q))
        say(f"lift direction {up:+g} Z: lift {g['Lift force']:+.4e} N")
    m = [v[0] for v in res]
    what = "drag coefficient of a slanted ellipsoid (typed area)"
    judge("L1", what, "OpenFOAM", m, [v[1] for v in res], CD)
    judge("L2", "lift coefficient, lift direction +Z and -Z", "OpenFOAM", m, [v[2] for v in res], CL, limit=0.07)
    two, hs = [], (1.0, 0.7)
    for h in hs:
        wd = os.path.join(OUT, "spheroid", f"su2_{h}")
        _v, g2 = su2_run(st, pl, wd, h)
        two.append((g2["Drag coefficient"], -g2["Lift force (N)"] / q))
    m = [f"{h:g} mm" for h in hs]
    judge("L3", what, "SU2", m, [v[0] for v in two], CD)
    judge("L4", "lift coefficient, lift direction -Z", "SU2", m, [v[1] for v in two], CL, limit=0.07)
    verdict(st, r, wd, pl)


def domain():
    """What the box costs: drag with the window's default box against one of 12 lengths upstream and to the sides and
    16 behind."""
    e = model.ExternalFlow()
    say(f"default box: {e.upstream:g} part lengths upstream, {e.downstream:g} downstream, {e.sides:g} to the sides")
    for re in (1.0, 5.0, 20.0, 100.0):
        F = {}
        for name, sides, up, down in (("default", e.sides, e.upstream, e.downstream), ("large", 12.0, 12.0, 16.0)):
            st = ball_study(re, (1.0, 0, 0), 3, sides=sides, up=up, down=down)
            pl, _r, g, _s = foam_run(st, os.path.join(OUT, "domain", f"re{re:g}_{name}"))
            F[name] = g["Drag force"]
            if name == "default":
                said = [t for t in pl.get("cautions", []) if "box" in t]
        more = F["default"] / F["large"] - 1
        check(f"D{re:g}", more < LIMIT or bool(said),
              f"Re {re:g}: the default box makes the drag {more * 100:+.1f} % larger; said before the run: {said}")


def blunt():
    """Turbulent flow around a sharp-edged and a round part: what the wall functions and the steady model give."""
    u, d, re, rho = 1.0, 0.1, 1e5, 998.2
    for tag, name, ref in (("U1", "disc", 1.12), ("U2", "ball", 0.45)):
        cd, names = [], []
        geo = step("disc") if name == "disc" else model.Geometry(kind="sphere", dims={"r": 50.0})
        for k in (3, 4):
            st = model.Study(name=name, type="external", geometry=geo,
                             fluid=fluids.Fluid("water", rho, rho * u * d / re).to_dict())
            st.external = model.ExternalFlow(direction=[1, 0, 0], speed=u, upstream=4, downstream=8, sides=4)
            st.mesh.level = k
            st.solve.max_iterations = 2000
            pl, r, g, size = foam_run(st, os.path.join(OUT, "blunt", f"{name}{k}"))
            cd.append(g["Drag force"] / (0.5 * rho * u ** 2 * math.pi * d ** 2 / 4))
            names.append(size)
            say("told:", notes(st, pl, r.workdir))
        judge(tag, f"drag coefficient of a {name} at Re 100,000", "OpenFOAM", names, cd, ref, limit=0.10)


def turbulent():
    """Friction of a smooth pipe: OpenFOAM and SU2, each on two meshes, the coarser of SU2's by the window's rule."""
    R, L, U, rho, mu = 5.0, 160.0, 2.0, 1000.0, 0.001
    re = rho * U * 2 * R * 1e-3 / mu
    f = (1.82 * math.log10(re) - 1.64) ** -2
    G = f / (2 * R * 1e-3) * 0.5 * rho * U ** 2
    what = "friction of a smooth pipe at Re 20,000"
    st = model.Study(name="qpipe", type="internal", geometry=step("qpipe160"),
                     fluid=fluids.Fluid("test", rho, mu).to_dict())
    wd0 = os.path.join(OUT, "turbulent")
    t = pipeline.tessellate(st, wd0)
    planes = [f_ for i in (0, 1) for f_ in faces_at(t, lambda P: np.abs(P[:, i]) < 1e-3)]
    st.boundaries = [model.Boundary("inlet_velocity", faces_at(t, lambda P: P[:, 2] < 1e-3), U, "Inlet"),
                     model.Boundary("outlet_pressure", faces_at(t, lambda P: P[:, 2] > L - 1e-3), 0.0, "Outlet"),
                     model.Boundary("slip_wall", planes, 0.0, "Planes")]
    st.solve.max_iterations = 3000

    def slope(m, p):                                    # between 10 and 15 diameters behind the inlet
        a, b = (across(m, p, (1, 1, z), (0, 0, 1)) for z in (100.0, 150.0))
        return (a - b) / 0.050
    val, names = [], []
    for h in (1.2, 0.8):
        st.mesh.cell_size_mm = h
        pl, r, _g, size = foam_run(st, os.path.join(wd0, f"h{h}"))
        val.append(slope(r.mesh, "p"))
        names.append(size)
        say(f"middle of the first cell at y+ {0.5 * h * 1e-3 * math.sqrt(f / 8) * U * rho / mu:.0f}")
    judge("V1", what, "OpenFOAM", names, val, G, "Pa/m", limit=0.10)
    two, hs = [], (0.48, 0.36)
    for h in hs:
        wd = os.path.join(wd0, f"su2_{h}")
        su2_run(st, pl, wd, h)
        two.append(slope(su2_field(wd), "Pressure"))
    e = [v / G - 1 for v in two]
    TABLE.append((what, "SU2", two[-1], G, e[-1]))
    with_plan = "plan" in crosscheck.supported.__code__.co_varnames
    ok, why = crosscheck.supported(st, pl) if with_plan else crosscheck.supported(st)
    seen = ", ".join(f"{v:.5g} Pa/m ({x * 100:+.1f} %) at {h:g} mm" for v, x, h in zip(two, e, hs))
    check("V2", abs(e[-1]) <= LIMIT or not ok,
          f"SU2: {seen}; used as the second solver of turbulent liquids: {ok} {why}")


CASES = {"checks": checks, "pipe": pipe, "elbow": elbow, "tee": tee, "sphere": sphere, "bubble": bubble,
         "spheroid": spheroid, "domain": domain, "blunt": blunt, "turbulent": turbulent}


def main():
    os.makedirs(OUT, exist_ok=True)
    args = sys.argv[1:] or ["checks"]
    for a in args:
        n, _s, sub = a.partition(":")                       # sphere:100
        t0 = time.time()
        print(f"--- {a}", flush=True)
        CASES[n](*([sub.split("+")] if sub else []))
        print(f"--- {a}: {time.time() - t0:.0f} s", flush=True)
    if TABLE:
        print("what | solver | value | reference | error")
        for w, s, v, x, e in TABLE:
            print(f"{w} | {s} | {v:.5g} | {x:.5g} | {e * 100:+.2f} %")
    print("ALL PASS" if not BAD else f"FAILED: {', '.join(BAD)}")
    return 1 if BAD else 0


if __name__ == "__main__":
    sys.exit(main())
