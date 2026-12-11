"""Performance (close-out B20): ElmerSolver with 1 .. 16 OpenMP threads on the same static model - time and answer.
A thread count is only worth using if it is faster AND gives the same answer (to 1e-9 relative)."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "perf_elmer")


def main(size=2.2):
    from solverstudio.core import mesher, materials
    from solverstudio.modules.structural import model, solvers
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 20, "z": 200}, "scale_to_mm": 1.0}
    m = mesher.run_mesher(geo, "mesh2", size, 0.4, os.path.join(OUT, "mesh"))
    steel = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    st = model.StructStudy(name="perf", type="static", material=steel,
                           fixtures=[model.Fixture("fixed", [m.find_face([0, 0, 0])])],
                           loads=[model.Load("force", [m.find_face([0, 0, 200])], 1000.0, [0, -1, 0])])
    print(f"model: {m.summary()} ({3 * len(m.nodes):,} unknowns)", flush=True)
    ref, rows = None, []
    for th in (1, 2, 4, 8, 16):
        os.environ["SOLVERSTUDIO_ELMER_THREADS"] = str(th)
        t0 = time.time()
        r = solvers.run("Elmer", st, m, os.path.join(OUT, f"t{th}"))
        dt = time.time() - t0
        tip = float(np.abs(r.disp[:, 1]).max())
        ref = tip if ref is None else ref
        rows.append((th, dt, tip))
        print(f"  {th:2d} threads: {dt:6.1f} s, tip {tip:.12f} mm (vs 1 thread {abs(tip / ref - 1):.1e})", flush=True)
    best = min(rows, key=lambda x: x[1])
    same = all(abs(t / ref - 1) < 1e-9 for _th, _dt, t in rows)
    print(f"fastest: {best[0]} threads, {rows[0][1] / best[1]:.2f}x the 1-thread time; answers identical: {same}")


if __name__ == "__main__":
    main(float(sys.argv[1]) if len(sys.argv) > 1 else 2.2)
