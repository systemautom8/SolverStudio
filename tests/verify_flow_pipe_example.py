"""Plan item B3: the Flow "pipe" example (File > Examples > Pipe flow) VERIFIED at its default mesh (level 3).

The example as the GUI builds it (flowstudio/gui/main.py load_example("pipe")): pipe r 5 mm, 150 mm long, water
(20 C), uniform inlet 0.1 m/s (Re 1000, the flow develops along the whole pipe), outlet at 0 Pa, mesh level 3.
OpenFOAM v2412 (the application's run) and SU2 through the application's own cross-check path (su2.crosscheck_mesh,
su2.run_calibrated, crosscheck.compare - what the Flow tab does after a run).

Before (2026-12-07 / -13): pressure drop OpenFOAM 9.81 Pa, SU2 10.49 Pa (6.5 % apart, WSL), 7.8 % apart without WSL ->
UNVERIFIED (Shah's developing-flow correlation: 9.78 Pa). First guess (fine cells along the inlet rim, the rim nodes
being wall nodes without velocity): measured worse, 14.26 against 9.67 Pa - dropped. Second guess (average the inlet
pressure by mass flux): refuted by SU2's own result - the rim nodes carry NEGATIVE pressure and the whole inlet plane
sits ~5 Pa high - dropped. Cause found 2026-12-14: SU2's flow develops too fast (near-parabolic by mid-pipe, centreline
2.05 x the mean) and its developed pressure gradient is 1.8 x Hagen-Poiseuille - the no-flow layer of half a cell
along every wall of a vertex-based mesh; neither weighted-least-squares gradients nor JST change it, a smaller cell
does. Fix: SU2's cross-check cell 0.40 x OpenFOAM's (su2.crosscheck_size; was 0.55 x): 62,737 -> 151,104 nodes,
pressure drop 9.646 against OpenFOAM 9.669 Pa, 0.24 % apart.

Checks (B3, fixed before the run): the application's cross-check says 'verified' - pressure drop and inlet mass flow
within its 5 %; SU2's mesh at most 3 x the nodes of the old one (the run time is printed; B3 asks for no 10 x run time).
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from flowstudio import model as fm, fluids, pipeline, results  # noqa: E402
from solverstudio.modules.cfd import su2, crosscheck  # noqa: E402

WORK = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "flow_pipe_example")
OLD_NODES = 62737          # SU2's mesh of this example without the rim refinement (su2.RIM_REFINE = 0)


def study():
    st = fm.Study(name="Pipe flow", type="internal")
    st.geometry = fm.Geometry(kind="cylinder", dims={"r": 5, "h": 150})
    st.fluid = fluids.get("Water (20 °C)").to_dict()
    st.mesh.level = 3
    tess = pipeline.tessellate(st, WORK)
    st.boundaries = [fm.Boundary("inlet_velocity", [tess.find_face([0, 0, 0])], 0.1, "Inlet"),
                     fm.Boundary("outlet_pressure", [tess.find_face([0, 0, 150])], 0.0, "Outlet")]
    return st, tess


def main():
    os.makedirs(WORK, exist_ok=True)
    st, tess = study()
    t0 = time.time()
    pl, res, job = pipeline.run_blocking(st, WORK, tess=tess)
    t_of = time.time() - t0
    if not res.get("ok"):
        print("FAIL: OpenFOAM did not finish:", res.get("msg"))
        return 1
    r = results.Results(WORK, st)
    wd = os.path.join(WORK, "su2")
    surf = pipeline.surface(st, WORK, tess)
    t0 = time.time()
    line = su2.crosscheck_mesh(st, pl, wd, os.path.join(WORK, "VTK"))
    print(line, flush=True)
    nodes = int(line.split("SU2 mesh:")[1].split("nodes")[0])
    t = su2.run_calibrated(st, pl, wd, surf, threads=max(4, (os.cpu_count() or 8) // 2))
    t_su2 = time.time() - t0
    ratio = su2.inlet_area_ratio(os.path.join(wd, "mesh.su2"), "bc0", ["walls"])
    status, rows, worst = crosscheck.compare(st, r, wd, pl)
    for row in rows:
        print(f"    {row[0]}: OpenFOAM {row[1]}, SU2 {row[2]}, "
              f"{'-' if row[3] is None else f'{row[3] * 100:.2f} % apart'}")
    ok1 = status == "verified"
    ok2 = nodes <= 3 * OLD_NODES
    print(f"cross-check '{status}' (largest difference {worst * 100:.2f} %, tolerance {crosscheck.TOL * 100:g} %)  "
          f"{'PASS' if ok1 else 'FAIL'}")
    print(f"SU2 mesh {nodes:,} nodes ({nodes / OLD_NODES:.2f} x the old {OLD_NODES:,}), inlet dead-area ratio "
          f"{ratio:.4f}; times: OpenFOAM {t_of:.0f} s (meshing + solve, {job.cells} cells), SU2 {t_su2:.0f} s "
          f"(meshing + runs, solver {t:.0f} s)  {'PASS' if ok2 else 'FAIL'}")
    ok = ok1 and ok2
    print("PASS" if ok else "FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
