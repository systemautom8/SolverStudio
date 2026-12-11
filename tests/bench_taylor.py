"""Taylor bar: a cylinder hits a rigid anvil (request 2026-12-10, item 22: "Taylor bar (experiment) ... benchmarks").

OpenRadioss with the published Johnson-Cook strength sets (impactstudio/jc.py: rate term, adiabatic heating and
thermal softening), frictionless rigid wall, 80 us (as Ansys VM-LSDYNA-SOLVE-027). Sources: docs/research_failure_
creep_corrosion.md rows 1.16-1.24 (Zerilli & Armstrong 1987 Tables III and IV - Johnson's test data and their own
Johnson-Cook simulation; Johnson & Cook 1983 Fig. 9 - EPIC-2).
  T1 OFHC copper, L0 25.4 mm, R0 3.81 mm, 190 m/s - final length:  experiment 0.638 L0; Johnson-Cook simulations
     0.682 (Zerilli & Armstrong), 0.678 (EPIC-2)
  T2 the same bar - footprint radius: experiment 1.78 R0; Johnson-Cook simulation 1.92
  T3 Armco iron, 197 m/s - final length: experiment 0.802; Johnson-Cook simulation 0.795
  T4 the same bar - footprint radius: experiment 1.59; Johnson-Cook simulation 1.65
Pass bands, set before the run: length within 3 % of the Johnson-Cook simulations (the same material model on
another code) and within 10 % of the experiment (the research notes: the model itself runs +5 to +7 % long and copper
lots differ by about ten percent); footprint radius (a mesh-sensitive corner) within 8 % / 15 %.
The app's own explicit solver has no rate or heat terms and refuses these materials - reported, not scored.
"""
import os
import sys
import threading

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "bench_taylor")
L0, R0 = 25.4, 3.81


def run(tag, material, v, size):
    from impactstudio import materials as im, model as imod, mesher as imesh, deck, solver, results
    from solverstudio.modules.impact import explicit
    work = os.path.join(OUT, tag)
    mesh = imesh.run_mesher({"kind": "cylinder", "path": "", "dims": {"r": R0, "h": L0}, "scale_to_mm": 1.0},
                            "mesh", size, 0.5, os.path.join(work, "mesh"))
    mat = im.get(material)
    assert mat.fail_strain == 0.0                       # the benchmark is strength only (no erosion)
    st = imod.Study(name=tag, type="impact")
    st.geometry = imod.Geometry(kind="cylinder", dims={"r": R0, "h": L0})
    st.bodies = [imod.BodySetup(tag=t, name=nm, material=mat.to_dict(), initial_velocity=[0, 0, -v])
                 for t, nm in zip(mesh.bodies, mesh.body_names)]
    st.floor = imod.Floor(enabled=True, point=[0, 0, float(mesh.nodes[:, 2].min()) - 1e-4], normal=[0, 0, 1],
                          friction=0.0)
    st.run = imod.RunSettings(end_time_ms=0.08, frames=16, self_contact=False)
    rw = os.path.join(work, "radioss")
    _s, _e, t_end = deck.write(st, mesh, rw)
    done, res = threading.Event(), {}
    job = solver.Job(solver.find_install(), rw, "model", t_end,
                     on_done=lambda ok, msg: (res.update(ok=ok, msg=msg), done.set()))
    job.start()
    if not done.wait(3600):
        job.cancel()
        raise RuntimeError("OpenRadioss did not finish in 60 min")
    if not res["ok"]:
        raise RuntimeError(res["msg"][:400])
    fr = results.Frames(rw)
    P = np.asarray(fr.mesh(len(fr) - 1).points)
    zmin = P[:, 2].min()
    foot = P[P[:, 2] < zmin + 0.3]
    L = float(P[:, 2].max() - zmin)
    R = float(np.hypot(foot[:, 0], foot[:, 1]).max())
    try:
        explicit.run(st, mesh)
        own = "ran (unexpected)"
    except explicit.Unsupported as e:
        own = f"refuses: {e}"
    return L / L0, R / R0, fr.times[-1], len(mesh.tets), own


def main():
    ok = True
    for name, tag, v, exp_l, sims_l, exp_r, sim_r in (
            ("OFHC copper (Johnson-Cook 1983/85)", "copper_190", 190.0, 0.638, (0.682, 0.678), 1.78, 1.92),
            ("Armco iron (Johnson-Cook 1983/85)", "iron_197", 197.0, 0.802, (0.795,), 1.59, 1.65)):
        try:
            lr, rr, t, ne, own = run(tag, name, v, 0.6)
        except Exception as e:  # noqa: BLE001
            print(f"{tag}: ERROR {e}  FAIL", flush=True)
            ok = False
            continue
        d_sim = [lr / s - 1 for s in sims_l]
        g1 = all(abs(d) < 0.03 for d in d_sim) and abs(lr / exp_l - 1) < 0.10
        g2 = abs(rr / sim_r - 1) < 0.08 and abs(rr / exp_r - 1) < 0.15
        ok &= g1 and g2
        print(f"{'T1' if 'copper' in tag else 'T3'} {name} at {v:g} m/s, final length: {lr:.3f} L0 (t {t:.3g} ms, "
              f"{ne} tets) - JC simulations {sims_l}: {', '.join(f'{d * 100:+.1f} %' for d in d_sim)}; experiment "
              f"{exp_l}: {(lr / exp_l - 1) * 100:+.1f} %  {'PASS' if g1 else 'FAIL'}", flush=True)
        print(f"{'T2' if 'copper' in tag else 'T4'} footprint radius: {rr:.3f} R0 - JC simulation {sim_r}: "
              f"{(rr / sim_r - 1) * 100:+.1f} %; experiment {exp_r}: {(rr / exp_r - 1) * 100:+.1f} %  "
              f"{'PASS' if g2 else 'FAIL'}", flush=True)
        print(f"   own explicit solver: {own}", flush=True)
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
