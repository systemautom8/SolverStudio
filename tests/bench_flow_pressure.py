"""Pressure of a flow on a part ("Flow Pressure" of a structural study) against closed-form solutions.

    python tests/bench_flow_pressure.py [ball duct crack laminate beam pipe sphere ramp]     default: the first five
    ("all": all eight; pipe, sphere and ramp solve a flow first, a few minutes each)

Every case goes the program's own way: mesher, study with a "pressure_field" load whose source is the folder of a Flow
study, solvers.run (it reads the density, gas or liquid and the pressure level from the folder and puts the pressure on
this mesh), solvers.verdict. Every solver that takes the load (scikit-fem, CalculiX, FEniCSx) is judged by itself.
The first five read an exactly known pressure from a folder written by tests/flow_folder.py, the last three a flow
that OpenFOAM has just solved. Limits and their reasons were written before the first run (2026-12-25).

ball      Front half (x < 0) of a hollow ball, radius 10 mm, bore radius 6 mm, held in the bore, wetted on its round
          face. Two pressures on flow cells of 2 and 1 mm, structure 4 and 2.5 mm:
          a) water at rest, p = rho g (H - z), H = 50 mm: the support carries rho g H pi R^2 horizontally (pressure at
             the centre times the projected area) and rho g (2/3) pi R^3 vertically, the weight of the water displaced
             (Archimedes: Joel Feldman, "Buoyancy", University of British Columbia, 13 March 2013, pp. 1-2, Eq. (1)
             and the text before it, https://personal.math.ubc.ca/~feldman/m227/buoyancy.pdf);
          b) water streaming past the ball at V = 1 m/s without friction, p = 1/2 rho V^2 (1 - 9/4 sin^2 theta) above
             the free stream (Richard Fitzpatrick, "Fluid Mechanics", University of Texas at Austin, "Flow Past a
             Spherical Obstacle", Eq. (7.54), https://farside.ph.utexas.edu/teaching/336L/Fluid/node102.html):
             integrated over the front half, the small remainder -(1/16) rho V^2 pi R^2 of a push in the middle and a
             pull around it.
          Limit 1 % on the fine pair: of each force in a), of 1/2 rho V^2 pi R^2 in b). Reason: averaging and
          interpolating between cells of size h takes about l (l + 1) (h/R)^2 / 5 off a pressure that varies over the
          ball like its l-th harmonic: 0.4 % in a) (l = 1), 1.2 % of the harmonic or 0.5 % of the reference in b) (l =
          2). The coarse pair (four times that) must lie within 4 %.
          First run, 2026-12-25: scikit-fem's push was 1.0 % and its lift 1.6 % low on the fine pair, for it added the
          pressure up on the flat faces of its straight-edged elements; it now does on the curved faces, as the other
          two. And the program itself answered "disagree" on both pairs (4 to 7 % in the largest movement of the wall:
          those straight edges are too coarse for a ball). A third part, 1.25 mm, was added: there it must say
          "verified".
duct      Gas at 301,325 Pa absolute in a steel tube (radii 5 / 6 mm, 20 mm long, a quarter of it modelled), air at
          101,325 Pa outside: 200,000 Pa across the wall. Lame's thick cylinder (Pawel Jasion, "Thick-walled
          cylinders", Poznan University of Technology, 2024, Eqs. (4), (6), (7), p. 3-4,
          https://pawel.jasion.pracownik.put.poznan.pl/wp-content/uploads/2025/05/thick_walled_cylinder.pdf): hoop
          stress at the bore p (b^2 + a^2) / (b^2 - a^2), widening of the bore ((1 - nu) A a + (1 + nu) B / a) / E
          with A = p a^2 / (b^2 - a^2), B = A b^2; each plane of symmetry carries p a L.
          Limits on the fine mesh: widening and support 0.5 % (they converge fastest: energy and sum of forces), hoop
          stress and largest von Mises stress 2 %. Reason: the hoop stress falls by 18 % across a wall that is one to
          two elements thick, a stress that varies linearly in each of them misses the curve of 1/r^2 by about 1 %.
pipe      The pressure of a SOLVED flow: oil (870 kg/m3, 0.1 Pa s) at a mean 0.1 m/s through a pipe of radius 5 mm,
          100 mm long, Reynolds number 8.7. Far from the inlet (0.06 Re D = 5 mm: Carl Wassgren, "Pipe Flows", Purdue
          University, ME 30900, 2016, Eq. (1)) the pressure falls by 32 mu U / D^2 = 3200 Pa/m (Eq. (19) there,
          https://engineering.purdue.edu/~wassgren/teaching/ME30900/NotesAndReading/PipeFlows_Losses_Reading.pdf). A
          soft tube (E 1 MPa, nu 0.4) around z = 60 .. 80 mm: 128 to 64 Pa. Lame's solution with a pressure that is
          linear along the tube is exact in three dimensions too (the axial stress is zero, the cross-sections dish a
          little), except within 2-3 mm of the end that is held. The density typed in the study stays at 998 kg/m3:
          the program has to take the 870 of the flow. Flow levels 3 and 4, structure 1.5 and 0.75 mm.
          Limit 2 % on the fine pair (widening and hoop stress in four slices along the tube, support, largest von
          Mises stress 3 %). Reason: 1 % for the pressure of the flow (tests/verify_flow_pipe.py measured -0.5 % at
          level 4), 1 % for the stress as in "duct"; the largest stress sits on the edge of the free end, where fewer
          elements are averaged.
          On the same mesh: scale factor 2 doubles everything (1e-4: linear equations, printed with 5 or more digits);
          heat and stress at the same time (60 degrees warmer, 1e-5 / K) = Lame + alpha dT r, with an unchanged
          stress.
sphere    Drag of a ball (radius 10 mm) in a solved flow, Reynolds number 100, level 4 and 5: the support of the
          structure must carry the PRESSURE force the Flow study itself reports, 1 % (two ways of adding up the same
          pressure on slightly different surfaces). The friction along the wall is not in the load: its size is
          printed and must be in the sentence the user reads.
ramp      Air at Mach 2 on a 10 degree ramp, solved as a gas on 4 and 2 mm cells. The oblique shock multiplies the
          pressure by 1.70658 (Ames Research Staff, NACA Report 1135, 1953, Eqs. (128) and (139a), p. 621,
          https://www.nasa.gov/wp-content/uploads/2023/03/equations-tables-charts-compressibleflow-report-1135.pdf):
          71,594 Pa above the air on the other side of the plate, 58.16 N on 81.23 x 10 mm, at right angles to it.
          Limit 1 % (pressure behind the shock, as in tests/verify_flow_wedge.py) plus one cell of the ramp's 81 mm
          (the foot of the shock is smeared over about two cells, half of the jump is missing there): 5.9 % on 4 mm,
          3.5 % on 2 mm.
crack     Edge crack in a strip under tension (tests/bench_fracture.py FR2: a/b = 0.3; K_I = s sqrt(pi a) (1.122 -
          0.231 (a/b) + 10.55 (a/b)^2 - 21.71 (a/b)^3 + 30.382 (a/b)^4), Wikipedia, "Stress intensity factor", edge
          crack in a plate under uniaxial stress, https://en.wikipedia.org/wiki/Stress_intensity_factor, which names
          M. Liu et al., Eng. Fract. Mech. 149 (2015) 134-143: not opened), the tension being the suction of a gas
          50,000 Pa below the air outside. Limit 2 % as in FR2; within 1e-3 of the same pressure typed by hand.
laminate  0/90/0 strip of tests/bench_laminate.py LM1 (exact elasticity solution of Pagano's problem, limit 2 %) under
          the uniform pressure of a flow.
beam      First natural frequency of a steel cantilever 10 x 10 x 200 mm pressed on or pulled at its end by a flow
          pressure (pre-stress), ratio to the unloaded beam within 1 % of the exact beam equation
          (tests/bench_coupled.py S1; unloaded: (1.8751)^2 / (2 pi L^2) sqrt(EI / rho A), L. P. Tosi, B. Dorschner, T.
          Colonius, "Flutter instability in an internal flow energy harvester", 2020, Eqs. (D 1), (D 4) and Table 11,
          https://arxiv.org/abs/2010.04037).
"""
import math
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))
import flow_folder as ff  # noqa: E402
from solverstudio.core import materials, mesher  # noqa: E402
from solverstudio.modules.structural import model, solvers, stress  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "flow_pressure")
STEEL = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
E, NU = 200000.0, 0.3
G = 9.80665
BAD = []


def check(tag, good, text):
    print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)
    if not good:
        BAD.append(tag)


def solve(tag, st, m, sub, want="verified"):
    """Every solver of the program on one study: {name: result}. Its verdict must be `want` (None: only shown)."""
    out = {n: solvers.run(n, st, m, os.path.join(OUT, sub, n.replace(" ", ""))) for n in solvers.available_for(st)}
    if len(out) < 2:
        check(tag, False, f"only {list(out)} ran: two solvers are required")
        return out
    v, _names, rows, worst = solvers.verdict(st, list(out.values()))
    text = f"verdict of the program: {v}, {len(out)} solvers within {worst * 100:.3g} % of each other"
    if v != want:
        num = lambda q: ", ".join("-" if x is None else f"{x:.5g}" for x in q)                       # noqa: E731
        text += " (" + "; ".join(f"{k} {num(q)}" for k, q, _s in rows) + ")"
    if want is None:
        print(f"{tag} {text}", flush=True)
    else:
        check(tag, v == want, text)
    for r in out.values():
        if r.vm is None and r.disp is not None and not st.ortho:                # as the window draws it
            r.vm = stress.study_stress(st, m, r.disp, temp=r.temp if st.type == "thermal_stress" else None)[0]
    return out


def flow_source(folder):
    return {"kind": "flow", "dir": folder, "rho": 998.0}


# ------------------------------------------------------------------------------------------------ exact pressures
def ball():
    import pyvista as pv
    R, H, rho, V = 10.0, 50.0, 1000.0, 1.0

    def half(ri, ro, mode, size, tag):
        geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0,
               "dims": {"parts": [{"kind": "shell_sphere", "c": [0, 0, 0], "r_in": ri, "r_out": ro}],
                        "clip": {"p0": [-20, -20, -20], "size": [20, 40, 40]}}}
        return mesher.run_mesher(geo, mode, size, 0.5, os.path.join(OUT, "ball", tag))

    def still(X):                       # the wall's pressure, carried straight out through the cells next to it
        n = X / np.linalg.norm(X, axis=1)[:, None]
        return rho * G * (H - R * n[:, 2]) * 1e-3

    def stream(X):
        c2 = (X[:, 0] / np.linalg.norm(X, axis=1)) ** 2
        return 0.5 * rho * V ** 2 * (1 - 2.25 * (1 - c2))
    Fx, Fz = rho * G * H * 1e-3 * math.pi * (R * 1e-3) ** 2, rho * G * (2 / 3) * math.pi * (R * 1e-3) ** 3
    F0 = 0.5 * rho * V ** 2 * math.pi * (R * 1e-3) ** 2
    for h, size, limit, want in ((2.0, 4.0, 0.04, None), (1.0, 2.5, 0.01, None), (1.0, 1.25, 0.01, "verified")):
        w = half(R, 14.0, "mesh", h, f"water{h:g}")
        grid = pv.UnstructuredGrid(np.column_stack([np.full(len(w.tets), 4), w.tets[:, :4]]).ravel(),
                                   np.full(len(w.tets), pv.CellType.TETRA, np.uint8), w.nodes / 1000.0)
        m = half(6.0, R, "mesh2", size, f"part{size:g}")
        outer, bore = m.find_face([-5, 0, 0]), m.find_face([-3, 0, 0])
        for tag, p in (("ball a", still), ("ball b", stream)):
            d = ff.write(os.path.join(OUT, "ball", f"flow_{tag[-1]}{h:g}"), grid, p, density=rho, kind="external")
            st = model.StructStudy(name=tag, type="static", material=STEEL, fixtures=[model.Fixture("fixed", [bore])],
                                   loads=[model.Load("pressure_field", [outer], 1.0)], pfield_src=flow_source(d))
            for n, r in solve(tag, st, m, f"ball/{tag[-1]}{size:g}", want=want).items():
                f = -np.asarray(r.reaction, float)                       # force of the fluid on the part
                if tag == "ball a":
                    e = [(f[0] - Fx) / Fx, (f[2] - Fz) / Fz, f[1] / Fz]
                    t = (f"push {f[0]:.5f} N (exact {Fx:.5f}, {e[0] * 100:+.2f} %), lift {f[2]:.6f} N (exact "
                         f"{Fz:.6f}, {e[1] * 100:+.2f} %)")
                else:
                    e = [(f[0] + F0 / 8) / F0, f[1] / F0, f[2] / F0]
                    t = (f"force along the stream {f[0]:+.6f} N (exact {-F0 / 8:+.6f}, {e[0] * 100:+.2f} % of 1/2 rho "
                         "V2 pi R2)")
                check(tag, max(abs(x) for x in e) < limit,
                      f"flow cells {h:g} mm, part {size:g} mm, {n:10s} {t}, limit {limit * 100:g} %")


def quarter(tag, a, b, z0, z1, size):
    """A quarter of a tube (x > 0, y > 0) from a STEP file, meshed with 10-node elements: mesh and its faces."""
    import gmsh
    d = os.path.join(OUT, tag)
    os.makedirs(d, exist_ok=True)
    step = os.path.join(d, "quarter.step")
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    o = occ.addCylinder(0, 0, z0, 0, 0, z1 - z0, b, -1, math.pi / 2)
    i = occ.addCylinder(0, 0, z0, 0, 0, z1 - z0, a, -1, math.pi / 2)
    occ.cut([(3, o)], [(3, i)])
    occ.synchronize()
    gmsh.write(step)
    gmsh.finalize()
    m = mesher.run_mesher({"kind": "file", "path": step, "scale_to_mm": 1.0}, "mesh2", size, 0.5,
                          os.path.join(d, f"mesh{size:g}"))
    zm, c = 0.5 * (z0 + z1), 2 / math.pi
    return m, dict(bore=m.find_face([a * c, a * c, zm]), x0=m.find_face([0, 0.5 * (a + b), zm]),
                   y0=m.find_face([0.5 * (a + b), 0, zm]), z1=m.find_face([0.6 * b, 0.6 * b, z1]))


def tube_study(f, mat, src, value=1.0, **k):
    return model.StructStudy(name="tube", type=k.pop("type", "static"), material=mat,
                             fixtures=[model.Fixture("fix_x", [f["x0"]]), model.Fixture("fix_y", [f["y0"]]),
                                       model.Fixture("fix_z", [f["z1"]])],
                             loads=[model.Load("pressure_field", [f["bore"]], value)], pfield_src=src, **k)


def lame(p, a, b, Em, nu):
    """Pressure p on the bore a of a tube b: hoop stress and widening at the bore, von Mises stress there."""
    A = p * a * a / (b * b - a * a)
    B = A * b * b
    hoop = A + B / a ** 2
    return hoop, ((1 - nu) * A * a + (1 + nu) * B / a) / Em, np.sqrt(hoop ** 2 + hoop * p + p ** 2)


def bore_values(m, f, r, Em, nu, dT=None, alpha=0.0):
    """Radial displacement and hoop stress at the nodes of the bore, with their z."""
    ids = m.face_nodes([f["bore"]])
    X = m.nodes[ids]
    c, s = X[:, 0] / np.hypot(X[:, 0], X[:, 1]), X[:, 1] / np.hypot(X[:, 0], X[:, 1])
    S = stress.nodal_stress(m.nodes, m.tets, r.disp, Em, nu, dT=dT, alpha=alpha)[0][ids]
    hoop = s * s * S[:, 0, 0] + c * c * S[:, 1, 1] - 2 * s * c * S[:, 0, 1]
    return X[:, 2], c * r.disp[ids, 0] + s * r.disp[ids, 1], hoop


def duct():
    a, b, L, p = 5.0, 6.0, 20.0, 0.2
    d = ff.write(os.path.join(OUT, "duct", "flow"), ff.tube(a, L, 4, 48, 10), lambda X: np.full(len(X), 301325.0),
                 gas=101325.0)
    hoop, u, vm = lame(p, a, b, E, NU)
    for size, lim, lim_s in ((1.5, 0.02, 0.06), (0.75, 0.005, 0.02)):
        m, f = quarter("duct", a, b, 0.0, L, size)
        st = tube_study(f, STEEL, flow_source(d))
        for n, r in solve("duct", st, m, f"duct/{size:g}").items():
            _z, ur, sh = bore_values(m, f, r, E, NU)
            R = np.abs(np.asarray(r.reaction, float)[:2])
            e = [ur.mean() / u - 1, R[0] / (p * a * L) - 1, R[1] / (p * a * L) - 1]
            es = [sh.mean() / hoop - 1, float(r.vm.max()) / vm - 1]
            check("duct", max(map(abs, e)) < lim and max(map(abs, es)) < lim_s,
                  f"part {size:g} mm, {n:10s} bore wider by {ur.mean() * 1e6:.3f} nm (exact {u * 1e6:.3f}, "
                  f"{e[0] * 100:+.2f} %), support {R[0]:.4f} / {R[1]:.4f} N ({p * a * L:g}), limit {lim * 100:g} %; "
                  f"hoop stress {sh.mean():.4f} MPa ({hoop:.4f}, {es[0] * 100:+.2f} %), largest von Mises "
                  f"{r.vm.max():.4f} MPa ({vm:.4f}, {es[1] * 100:+.2f} %), limit {lim_s * 100:g} %")


def crack():
    import bench_fracture as bf
    from solverstudio.modules.structural import fracture
    a, b, h, B, s = 6.0, 20.0, 40.0, 2.0, 0.05
    d = ff.write(os.path.join(OUT, "crack", "flow"), ff.box([0, h, 0], [b, h + 4, B], 1.0),
                 lambda X: np.full(len(X), 51325.0), gas=101325.0)
    x = a / b
    K = s * math.sqrt(math.pi * a) * (1.122 - 0.231 * x + 10.55 * x ** 2 - 21.71 * x ** 3 + 30.382 * x ** 4) \
        * fracture.MPA_SQRT_M
    geo, tess, cr, top, zf, _f = bf.strip("flow_pressure", a, b, h, B, 2.0)
    for size in (3.0, 2.0):
        m = bf.mesh_with_front(geo, tess, cr, size, f"flow_pressure_{size:g}")
        kw = dict(name="crack", type="static", material=STEEL, crack=cr,
                  fixtures=[model.Fixture("fix_y", cr["ligament"]), model.Fixture("fix_x", top),
                            model.Fixture("fix_z", zf)])
        st = model.StructStudy(loads=[model.Load("pressure_field", top, 1.0)], pfield_src=flow_source(d), **kw)
        typed = model.StructStudy(loads=[model.Load("pressure", top, -s)], **kw)
        for n, r in solve("crack", st, m, f"crack/{size:g}").items():
            k = fracture.evaluate(m, r.disp, st)["K_mean"]
            e = k / K - 1
            t = f"part {size:g} mm, {n:10s} K_I {k:.6f} MPa sqrt(m) (handbook {K:.6f}, {e * 100:+.2f} %, limit 2 %)"
            if size == 2.0:
                k2 = fracture.evaluate(m, solvers.run(n, typed, m, os.path.join(OUT, "crack", "typed_" + n[:3])).disp,
                                       typed)["K_mean"]
                check("crack", abs(k / k2 - 1) < 1e-3,
                      f"{t}; typed pressure {k2:.6f} ({(k / k2 - 1) * 100:+.4f} %)")
            check("crack", abs(e) < 0.02, t)


def laminate():
    import bench_laminate as bl
    lay = [(1.0, 0), (1.0, 90), (1.0, 0)]
    for size in (0.45, 0.30):
        st, m, L, h, a = bl.strip(lay, 4, size, f"flow_pressure_{size:g}")
        d = ff.write(os.path.join(OUT, "laminate", "flow"), ff.box([-a / 2, -1, h], [a / 2, 1, h + 2], 0.5),
                     lambda X: np.full(len(X), bl.Q * 1e6), density=870.0)
        st.loads = [model.Load("pressure_field", st.loads[0].faces, 1.0)]
        st.pfield_src = flow_source(d)
        pts = [(L / 2 - 0.4, h / 2), (L / 2 - 0.4, 0.5), (L / 2 - 0.4, h - 0.5), (L / 4, h / 2)]
        x = bl.exact_strip(lay, L, bl.Q, pts)
        ref = [x[0]["w"], x[1]["sx"], x[2]["sx"], x[3]["txz"]]
        for n, r in solve("laminate", st, m, f"laminate/{size:g}").items():
            F = bl.Field(m, r.disp, st.ortho)
            q = [F.at([xp - a / 2, 0.0, z]) for xp, z in pts]
            got = [q[0][0][2], q[1][1][0, 0], q[2][1][0, 0], q[3][1][0, 2]]
            e = [g / w - 1 for g, w in zip(got, ref)]
            check("laminate", max(map(abs, e)) < 0.02,
                  f"part {size:g} mm, {n:10s} deflection {got[0]:.6g} mm ({e[0] * 100:+.2f} %), stress along the "
                  f"fibres {got[1]:.5g} / {got[2]:.5g} MPa ({e[1] * 100:+.2f} / {e[2] * 100:+.2f} %), shear "
                  f"{got[3]:.5g} MPa ({e[3] * 100:+.2f} %), limit 2 %")


def beam():
    import bench_coupled as bc
    L, b = 200.0, 10.0
    I, rhoA = b ** 4 / 12, 7850e-12 * b * b
    Pcr = math.pi ** 2 * E * I / (4 * L * L)
    f0 = bc.beam_axial_f1(E, I, rhoA, L, 0.0)
    table = 1.8751 ** 2 / (2 * math.pi * L * L) * math.sqrt(E * I / rhoA)
    check("beam", abs(table / f0 - 1) < 1e-4,
          f"unloaded beam: characteristic equation {f0:.3f} Hz, table {table:.3f} Hz")
    for size in (8.0, 5.0):
        m = mesher.run_mesher({"kind": "box", "path": "", "dims": {"x": b, "y": b, "z": L}, "scale_to_mm": 1.0},
                              "mesh2", size, 0.5, os.path.join(OUT, "beam", f"mesh{size:g}"))
        kw = dict(type="frequency", material=STEEL, n_modes=2,
                  fixtures=[model.Fixture("fixed", [m.find_face([0, 0, 0])])])
        own = {n: solvers.run(n, model.StructStudy(**kw), m, os.path.join(OUT, "beam", f"0_{n[:3]}")).freqs[0]
               for n in solvers.available_for(model.StructStudy(prestress=True, **kw))}
        for N, text in ((-Pcr / 2, "pressed with half the buckling force"), (Pcr, "pulled with the buckling force")):
            p = 200e6 - N / (b * b) * 1e6                             # Pa absolute, 200 MPa on the other side
            d = ff.write(os.path.join(OUT, "beam", "flow"), ff.box([-5, -5, L], [5, 5, L + 5], 2.5),
                         lambda X, p=p: np.full(len(X), p), gas=101325.0)
            st = model.StructStudy(prestress=True, pfield_src=dict(flow_source(d), p_ref=200e6),
                                   loads=[model.Load("pressure_field", [m.find_face([0, 0, L])], 1.0)], **kw)
            want = bc.beam_axial_f1(E, I, rhoA, L, N) / f0
            for n, r in solve("beam", st, m, f"beam/{size:g}{'p' if N < 0 else 't'}").items():
                got = r.freqs[0] / own[n]
                check("beam", abs(got / want - 1) < 0.01,
                      f"part {size:g} mm, {n:10s} {text}: {r.freqs[0]:.2f} Hz, unloaded {own[n]:.2f} Hz, ratio "
                      f"{got:.4f} (exact {want:.4f}, {(got / want - 1) * 100:+.2f} %, limit 1 %)")


# ------------------------------------------------------------------------------------------------ solved flows
def pipe():
    from flowstudio import fluids, model as fm, pipeline
    a, b, z0, z1, L, U, mu = 5.0, 6.0, 60.0, 80.0, 100.0, 0.1, 0.1
    Eg, nu = 1.0, 0.4                                                  # MPa
    gel = materials.Material("gel", 1000.0, Eg / 1000.0, nu, 0, 0, 0).to_dict()
    slope = 32 * mu * U / (2 * a * 1e-3) ** 2                          # Pa per metre
    p_of = lambda z: slope * (L - z) * 1e-3 * 1e-6                     # MPa  # noqa: E731
    F = 0.5 * (p_of(z0) + p_of(z1)) * a * (z1 - z0)

    def judge(tag, m, f, r, lim, factor=1.0, dT=0.0, alpha=0.0):
        """Errors of one result: four slices of the bore, support, largest von Mises stress."""
        z, ur, sh = bore_values(m, f, r, Eg, nu, dT=np.full(len(m.nodes), dT) if dT else None, alpha=alpha)
        eu, es = [], []
        for k in range(4):                                             # (the held end z1 keeps 4 mm away)
            q = (z >= z0 + 4 * k) & (z <= z0 + 4 * (k + 1))
            h, u, _v = lame(factor * p_of(z[q]), a, b, Eg, nu)
            eu.append(ur[q].mean() / (u.mean() + alpha * dT * a) - 1)
            es.append(sh[q].mean() / h.mean() - 1)
        R = np.abs(np.asarray(r.reaction, float)[:2]) / (factor * F) - 1
        v = float(r.vm.max()) / float(lame(factor * p_of(z0), a, b, Eg, nu)[2]) - 1
        good = max(map(abs, eu + es + list(R))) < lim and abs(v) < 1.5 * lim
        say = lambda q: " ".join(f"{x * 100:+.2f}" for x in q)                                       # noqa: E731
        check(tag, good, f"{r.solver:10s} widening {say(eu)} %, hoop stress {say(es)} %, support {say(R)} % (limit "
              f"{lim * 100:g} %), largest von Mises stress {v * 100:+.2f} % (limit {150 * lim:g} %)")

    for level, size, lim in ((3, 1.5, 0.06), (4, 0.75, 0.02)):
        st = fm.Study(name="oil pipe", type="internal")
        st.geometry = fm.Geometry(kind="cylinder", dims={"r": a, "h": L})
        st.fluid = fluids.Fluid("oil", 870.0, mu).to_dict()
        st.mesh.level, st.solve.max_iterations, st.solve.convergence = level, 2000, 1e-5
        wd = os.path.join(OUT, "pipe", f"flow{level}")
        tess = pipeline.tessellate(st, wd)
        st.boundaries = [fm.Boundary("inlet_velocity", [tess.find_face([0, 0, 0])], U, "Inlet"),
                         fm.Boundary("outlet_pressure", [tess.find_face([0, 0, L])], 0.0, "Outlet")]
        res = pipeline.run_blocking(st, wd, tess=tess, log=lambda s: print("   ", s, flush=True))[1]
        if not res.get("ok"):
            check("pipe", False, f"the flow at level {level} did not finish: {res}")
            continue
        m, f = quarter("pipe", a, b, z0, z1, size)
        print(f"pipe: flow level {level}, part {size:g} mm; exact pressure {p_of(z0) * 1e6:g} to {p_of(z1) * 1e6:g} "
              f"Pa, support {F * 1e3:.4g} mN; errors in four slices along the tube:", flush=True)
        one = solve("pipe", tube_study(f, gel, flow_source(wd)), m, f"pipe/{level}", want="flow")
        for r in one.values():
            judge("pipe", m, f, r, lim)
    if not res.get("ok"):
        return
    lines = " ".join((next(iter(one.values())).flow or {}).get("lines") or [])
    check("pipe", "870" in lines and "998" in lines, f"what the user reads under the result: {lines}")
    two = solve("pipe x2", tube_study(f, gel, flow_source(wd), value=2.0), m, "pipe/x2", want="flow")
    for n, r in two.items():
        q = one[n]
        k = [np.abs(r.disp).max() / np.abs(q.disp).max(), r.vm.max() / q.vm.max(),
             np.linalg.norm(r.reaction) / np.linalg.norm(q.reaction)]
        check("pipe x2", max(abs(x / 2 - 1) for x in k) < 1e-4,
              f"{n:10s} scale factor 2: displacement, stress and support x " + " ".join(f"{x:.6f}" for x in k))
    warm = tube_study(f, gel, flow_source(wd), type="thermal_stress", alpha=1e-5, t_ref=20.0, t_uniform=80.0)
    for n, r in solve("pipe warm", warm, m, "pipe/warm", want="flow").items():
        judge("pipe warm", m, f, r, 0.02, dT=60.0, alpha=1e-5)
        d = float(r.vm.max()) / float(one[n].vm.max()) - 1
        check("pipe warm", abs(d) < 0.005, f"{n:10s} warmed evenly by 60 degrees: largest stress changes by "
              f"{d * 100:+.3f} % (a free tube: none; limit 0.5 %)")


def sphere():
    from flowstudio import fluids, model as fm, pipeline
    from solverstudio.modules.structural import pfield
    for level, size in ((4, 4.0), (5, 2.5)):
        st = fm.Study(name="ball", type="external")
        st.geometry = fm.Geometry(kind="sphere", dims={"r": 10})
        st.fluid = fluids.Fluid("test", 1000.0, 0.01).to_dict()
        st.external = fm.ExternalFlow(direction=[1, 0, 0], speed=0.05, upstream=3, downstream=5, sides=3)
        st.mesh.level, st.solve.max_iterations = level, 3000
        wd = os.path.join(OUT, "sphere", f"flow{level}")
        res = pipeline.run_blocking(st, wd, log=lambda s: print("   ", s, flush=True))[1]
        if not res.get("ok"):
            check("sphere", False, f"the flow at level {level} did not finish: {res}")
            continue
        rec = pfield.flow_record(wd)
        Fp, Ff = np.array(rec["pressure"]), np.array(rec["friction"])
        m = mesher.run_mesher({"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
            {"kind": "shell_sphere", "c": [0, 0, 10], "r_in": 6, "r_out": 10}]}}, "mesh2", size, 0.5,
            os.path.join(OUT, "sphere", f"mesh{size:g}"))
        rad = {q: np.linalg.norm(m.nodes[m.face_nodes([q])] - [0, 0, 10], axis=1).mean() for q in m.faces}
        s = model.StructStudy(name="ball", type="static", material=STEEL,
                              fixtures=[model.Fixture("fixed", [q for q in m.faces if rad[q] < 8])],
                              loads=[model.Load("pressure_field", [q for q in m.faces if rad[q] > 8], 1.0)],
                              pfield_src=flow_source(wd))
        for n, r in solve("sphere", s, m, f"sphere/{level}", want="flow").items():
            f = -np.asarray(r.reaction, float)
            e = np.linalg.norm(f - Fp) / np.linalg.norm(Fp)
            check("sphere", e < 0.01, f"flow level {level}, part {size:g} mm, {n:10s} support carries {f[0] * 1e6:.3f} "
                  f"uN along the flow, pressure force of the Flow study {Fp[0] * 1e6:.3f} uN ({e * 100:.2f} % apart, "
                  "limit 1 %)")
        said = " ".join(r.flow["lines"])
        amount = f"{np.linalg.norm(Ff):.3g} N"
        share = Ff[0] / (Fp[0] + Ff[0]) * 100
        check("sphere", amount in said, f"friction {Ff[0] * 1e6:.3f} uN is not in the load ({share:.0f} % of the drag "
              f"here); the user reads: {said}")


def ramp():
    import gmsh
    import verify_flow_wedge as vw
    from flowstudio import gas, pipeline
    vw.WORK = os.path.join(OUT, "ramp")
    st, tess = vw.study()
    ratio = gas.oblique_shock(vw.MACH, vw.THETA)[2]
    th, len_ = math.radians(vw.THETA), (vw.LX - vw.X0) / math.cos(math.radians(vw.THETA))
    p, area = (ratio - 1) * 101325.0, len_ * vw.LZ * 1e-6
    step = os.path.join(vw.WORK, "plate.step")
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    occ = gmsh.model.occ
    box = occ.addBox(0, -5, 0, len_, 5, vw.LZ)
    occ.rotate([(3, box)], 0, 0, 0, 0, 0, 1, th)
    occ.translate([(3, box)], vw.X0, 0, 0)
    occ.synchronize()
    gmsh.write(step)
    gmsh.finalize()
    m = mesher.run_mesher({"kind": "file", "path": step, "scale_to_mm": 1.0}, "mesh2", 4.0, 0.5,
                          os.path.join(vw.WORK, "mesh"))
    mid = np.array([vw.X0 + 0.5 * (vw.LX - vw.X0), 0.5 * (vw.LX - vw.X0) * math.tan(th), 0.5 * vw.LZ])
    down = np.array([math.sin(th), -math.cos(th), 0.0])                     # into the plate
    top, root = m.find_face(mid), m.find_face(mid + 5 * down)
    for cell in (4.0, 2.0):
        st.mesh.cell_size_mm = cell
        wd = os.path.join(vw.WORK, f"flow{cell:g}")
        res = pipeline.run_blocking(st, wd, tess=tess, log=lambda s: print("   ", s, flush=True))[1]
        if not res.get("ok"):
            check("ramp", False, f"the flow on {cell:g} mm cells did not finish: {res}")
            continue
        limit = 0.01 + cell / len_
        s = model.StructStudy(name="plate", type="static", material=STEEL, fixtures=[model.Fixture("fixed", [root])],
                              loads=[model.Load("pressure_field", [top], 1.0)], pfield_src=flow_source(wd))
        for n, r in solve("ramp", s, m, f"ramp/{cell:g}", want="flow").items():
            f = -np.asarray(r.reaction, float)
            e = np.linalg.norm(f - p * area * down) / (p * area)
            size = np.linalg.norm(f)
            check("ramp", e < limit, f"cells {cell:g} mm, {n:10s} force on the plate {size:.3f} N, exact "
                  f"{p * area:.3f} N ({p:,.0f} Pa x {area * 1e6:.1f} mm2), {(size / (p * area) - 1) * 100:+.2f} % "
                  f"({e * 100:.2f} % with the direction, limit {limit * 100:.1f} %)")
        print("    " + " ".join(r.flow["lines"]), flush=True)


CASES = {f.__name__: f for f in (ball, duct, crack, laminate, beam, pipe, sphere, ramp)}


def main(which=None):
    names = list(CASES) if which == ["all"] else which or list(CASES)[:5]
    for n in names:
        t = time.time()
        try:
            CASES[n]()
        except Exception as e:  # noqa: BLE001 - a case that breaks is a failure, the others still run
            check(n, False, f"{type(e).__name__}: {str(e)[-600:]}")
        print(f"-- {n}: {time.time() - t:.0f} s", flush=True)
    print("ALL PASS" if not BAD else f"SOME FAIL: {sorted(set(BAD))}")
    return 0 if not BAD else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
