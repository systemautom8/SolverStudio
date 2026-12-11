"""Two-way fluid-structure coupling (structural/fsi.py): slow viscous flow through a soft elastic tube.

Fluid: oil-like, 870 kg/m3, 0.1 Pa s, mean velocity 0.1 m/s through a tube of radius R0 = 5 mm, 100 mm long
(Reynolds number 8.7), outlet at pressure 0. Wall: 0.5 mm thick, E = 37.6 kPa, nu = 0.4 (a soft gel, chosen so that
the inlet pressure widens the tube by about 7 %), both end faces fixed.
Analytic reference (classical result for Poiseuille flow in a compliant tube): the radius follows the local
pressure, R(p) = R0 (1 + a p), with a from Lame's thick-wall solution in plane strain,
    a = (1 + nu) ((1 - 2 nu) ri^2 + ro^2) / (E (ro^2 - ri^2)),
and dp/dz = -8 mu Q / (pi R^4) integrates to
    (1 + a dp)^5 - 1 = 5 a dp_rigid,       dp_rigid = 8 mu Q L / (pi R0^4)   (the rigid tube).
With a dp_rigid = 0.08:  dp / dp_rigid = 0.8696 (the widened tube needs 13 % less pressure), and the wall moves out
by R0 a p(z).
Checked: FS1 the coupling converges; FS2 pressure drop of the coupled run / pressure drop of the rigid run (same
solver, same mesh settings - so the entrance loss largely cancels) within 2 % of the analytic ratio; FS3 radial wall
displacement at 25, 50 and 75 % of the length within 7 % of membrane theory for the coupled flow's own wall
pressure (hoop strain (p(z) - nu^2 mean p) / (1 - nu^2) x the plane-strain value: the wall is held axially at its
ends only - found with this benchmark, the local plane-strain value was off by +6 / -13 %); FS4 the final structural solution on
a second structural solver under the same wall pressure agrees within 1 %; FS5 flow rate in = out within 0.5 % on
the deformed mesh.
FS7 coupling over time: a history faster than the flow / the wall can follow is refused (quasi-steady check);
FS8 a slow history (inlet x 0.5, then x 1.0): every instant within 2 % of the analytic ratio for its flow rate.
FS6 the flow on the deformed wall is solved again by SU2 (its own mesh moved onto the same wall by su2.morph) and the
application's cross-check of the two flow solvers says 'verified' (5 %).
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import model as fmodel, fluids, pipeline, results as fresults  # noqa: E402
from solverstudio.core import mesher, materials  # noqa: E402
from solverstudio.modules.structural import model, solvers, fsi  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "fsi")
R0, T, L = 5.0, 0.5, 100.0
RHO, MU, U = 870.0, 0.1, 0.1
NU = 0.4
X0 = 0.08                                    # a x dp_rigid


def flow_project():
    """The tube's Flow study saved as a project file (the coupling reads it): written here, and by
    gui_smoke_fsi.py when it runs before this benchmark (a split test pass runs them in different copies)."""
    os.makedirs(OUT, exist_ok=True)
    fst = fmodel.Study(name="tube flow", type="internal")
    fst.geometry = fmodel.Geometry(kind="cylinder", dims={"r": R0, "h": L})
    fst.fluid = fluids.Fluid("test oil", RHO, MU).to_dict()
    fst.mesh.level = 4
    fst.solve.max_iterations = 2000
    fst.solve.convergence = 1e-5
    tess = pipeline.tessellate(fst, os.path.join(OUT, "flow_tess"))
    fst.boundaries = [fmodel.Boundary("inlet_velocity", [tess.find_face([0, 0, 0])], U, "Inlet"),
                      fmodel.Boundary("outlet_pressure", [tess.find_face([0, 0, L])], 0.0, "Outlet")]
    proj = os.path.join(OUT, "tube.flow")
    fst.save(proj)
    return proj


def main(which=None):
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)

    os.makedirs(OUT, exist_ok=True)
    ri, ro = R0, R0 + T
    dp_rigid = 32 * MU * U * (L * 1e-3) / (2 * R0 * 1e-3) ** 2               # Pa
    lame = (1 + NU) * ((1 - 2 * NU) * ri ** 2 + ro ** 2) / (ro ** 2 - ri ** 2)
    E = lame * dp_rigid / X0                                                 # Pa
    a = lame / E                                                             # 1 / Pa
    x = (1 + 5 * X0) ** 0.2 - 1
    ratio_ref = x / X0
    print(f"rigid tube {dp_rigid:.1f} Pa (Hagen-Poiseuille), wall E = {E / 1e3:.2f} kPa, analytic coupled / rigid "
          f"pressure drop {ratio_ref:.4f}, wall moves out {R0 * x:.4f} mm at the inlet")

    # ---- the Flow study (saved as a project file, as the coupling reads it)
    proj = flow_project()

    # ---- the structure: the tube wall
    geo = {"kind": "tube", "path": "", "dims": {"ro": ro, "ri": ri, "h": L}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", 1.2, 0.4, os.path.join(OUT, "mesh"))
    f = m.find_face
    bore = min(m.faces, key=lambda q: abs(np.linalg.norm(m.nodes[m.face_nodes([q])][:, :2], axis=1).mean() - ri)
               + 10 * np.ptp(np.linalg.norm(m.nodes[m.face_nodes([q])][:, :2], axis=1)))
    ends = [q for q in m.faces if np.ptp(m.nodes[m.face_nodes([q])][:, 2]) < 1e-6]
    mat = materials.Material("gel", 1000.0, E * 1e-9, NU, 0, 0, 0).to_dict()
    st = model.StructStudy(name="tube wall", type="static", material=mat,
                           fixtures=[model.Fixture("fixed", ends)],
                           loads=[model.Load("pressure_field", [bore], 1.0, [0, 0, -1], "Pressure from Flow study")],
                           fsi={"flow_project": proj, "iterations": 10, "relax": 0.8, "tol": 0.01})
    print(f"structure: {m.summary()}; bore face {bore}, end faces {ends}", flush=True)
    names = [n for n in solvers.available_for(st) if not which or n in which]
    first = "CalculiX" if "CalculiX" in names else names[0]
    c = fsi.couple(st, m, os.path.join(OUT, "coupled"), first, log=lambda s: print("   ", s, flush=True))
    h = c["history"]
    check("FS1", c["converged"] and len(h) >= 3, f"{len(h)} iterations, last change {h[-1]['change'] / h[-1]['max_disp'] * 100:.2f} % "
          f"of the wall displacement {h[-1]['max_disp']:.4f} mm")
    key = next(k for k in h[0]["goals"] if "ressure drop" in k)
    dp0, dp1 = h[0]["goals"][key], h[-1]["goals"][key]
    e = (dp1 / dp0 - ratio_ref) / ratio_ref * 100
    check("FS2", abs(e) < 2.0, f"pressure drop rigid {dp0:.2f} Pa (Hagen-Poiseuille {dp_rigid:.1f} + entrance loss), coupled "
          f"{dp1:.2f} Pa: ratio {dp1 / dp0:.4f} (analytic {ratio_ref:.4f}, {e:+.2f} %)")
    # analytic pressure along the tube: (1 + a p)^5 = 1 + 5 a dp_rigid (1 - z / L)
    r = c["result"]
    ids = m.face_nodes([bore])
    p_mean = float(np.mean(c["pfield"][ids])) * 1e6
    worst = 0.0
    txt = []
    for frac in (0.25, 0.5, 0.75):
        z = frac * L
        sel = ids[np.abs(m.nodes[ids, 2] - z) < 1.5]
        ur = float(np.mean(np.einsum("ni,ni->n", r.disp[sel, :2], m.nodes[sel, :2]) / np.linalg.norm(m.nodes[sel, :2], axis=1)))
        p_loc = float(np.mean(c["pfield"][sel])) * 1e6                    # Pa, the coupled flow's wall pressure there
        # The wall is held axially at its two ends only, so the axial force is the same all along it and the
        # axial strain is zero on average, not locally: hoop strain = (s_t(z) - nu^2 mean(s_t)) / E instead of the
        # plane-strain s_t(z) (1 - nu^2) / E. With s_t proportional to the local pressure (membrane):
        ref = R0 * a * (p_loc - NU ** 2 * p_mean) / (1 - NU ** 2)
        worst = max(worst, abs(ur - ref) / ref)
        txt.append(f"z = {z:g} mm: {ur:.4f} (membrane theory with the wall pressure {p_loc:.1f} Pa there: {ref:.4f}, "
                   f"{(ur - ref) / ref * 100:+.1f} %)")
    check("FS3", worst < 0.07, f"radial wall displacement, mm (mean wall pressure {p_mean:.1f} Pa) - " + "; ".join(txt))
    # a second structural solver under the same wall pressure
    import copy
    s2 = copy.deepcopy(st)
    s2.pfield_src, s2.fsi, s2.pfield = {}, {}, [float(v) for v in c["pfield"]]
    others = [n for n in names if n != first][:1]
    if others:
        r2 = solvers.run(others[0], s2, m, os.path.join(OUT, "second"))
        dmax1, dmax2 = float(np.linalg.norm(r.disp, axis=1).max()), float(np.linalg.norm(r2.disp, axis=1).max())
        check("FS4", abs(dmax1 - dmax2) / dmax1 < 0.01, f"largest wall displacement {first} {dmax1:.5f} mm, {others[0]} "
              f"{dmax2:.5f} mm under the same wall pressure ({abs(dmax1 - dmax2) / dmax1 * 100:.3f} % apart)")
    elif not which:
        check("FS4", False, "a second structural solver is required")
    fr = fresults.Results(c["flow_dir"], fmodel.Study.load(proj))
    qi, qo = abs(fr.flow_rate("bc0")), abs(fr.flow_rate("bc1"))
    q_ref = U * math.pi * (R0 * 1e-3) ** 2
    check("FS5", abs(qo - qi) / qi < 0.005 and abs(qi - q_ref) / q_ref < 0.02,
          f"flow on the deformed mesh: in {qi * 6e4:.4f}, out {qo * 6e4:.4f} L/min (set {q_ref * 6e4:.4f}); {fr.n_cells:,} cells")
    # FS6: the flow on the deformed wall, cross-checked by SU2 on its own mesh moved onto the same wall
    try:
        status, rows, worst, msg = fsi.cross_check(c, os.path.join(OUT, "coupled"), log=lambda s: print("   ", s, flush=True))
    except Exception as e:  # noqa: BLE001 - a failed SU2 run is a FAIL of FS6, the later checks still run
        status, rows, worst, msg = "failed", [], 0.0, f"{type(e).__name__}: {str(e)[-300:]}"
    for row in rows:
        print("    cross-check row:", row[0], row[1], row[2], None if row[3] is None else f"{row[3] * 100:.2f} %")
    check("FS6", status == "verified", f"OpenFOAM vs SU2 on the deformed wall: {status}, largest difference "
          f"{worst * 100:.2f} % ({msg})")
    print("    " + c["text"])
    # FS7 coupling over time (quasi-steady): a history that changes faster than the flow and the wall can follow
    # must be refused; FS8 a slow one (inlet x 0.5 at 0 s, x 1.0 at 30 s) gives at every instant the analytic
    # compliant-tube pressure drop for that flow rate
    st_fast = copy.deepcopy(st)
    st_fast.fsi = dict(st.fsi, history=[[0.0, 0.5], [0.5, 1.0]])
    try:
        fsi.couple_series(st_fast, m, os.path.join(OUT, "series_fast"), first, log=lambda s: print("   ", s, flush=True))
        check("FS7", False, "a history with 0.5 s steps was accepted")
    except ValueError as e:
        check("FS7", "quasi-steady" in str(e), f"refused: {str(e)[:260]}")
    st_t = copy.deepcopy(st)
    st_t.fsi = dict(st.fsi, history=[[0.0, 0.5], [30.0, 1.0]])
    sr = fsi.couple_series(st_t, m, os.path.join(OUT, "series"), first, log=lambda s: print("   ", s, flush=True))
    txt, worst8 = [], 0.0
    for q in sr["points"]:
        xq = (1 + 5 * X0 * q["factor"]) ** 0.2 - 1
        ref_q = xq / (X0 * q["factor"])                       # coupled / rigid pressure drop at this flow rate
        dpq = q["goals"][key]
        e8 = (dpq / (dp0 * q["factor"]) - ref_q) / ref_q * 100   # rigid drop scales with the flow (Re 4-9)
        worst8 = max(worst8, abs(e8))
        txt.append(f"t {q['t']:g} s, inlet x {q['factor']:g}: {dpq:.2f} Pa, ratio to the rigid tube "
                   f"{dpq / (dp0 * q['factor']):.4f} (analytic {ref_q:.4f}, {e8:+.2f} %), {q['iterations']} iterations"
                   f"{'' if q['converged'] else ' NOT CONVERGED'}")
    check("FS8", worst8 < 2.0 and all(q["converged"] for q in sr["points"]), "; ".join(txt))
    print("    " + sr["text"])
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:] or None))
