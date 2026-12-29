"""Taylor bar: a cylinder hits a rigid anvil (request 2026-12-10, item 22: "Taylor bar (experiment) ... benchmarks").

OpenRadioss and the program's own explicit solver (2026-12-25: it has the rate and heat terms now and is judged alone,
too), each with the published Johnson-Cook strength sets (impactstudio/jc.py: rate term, adiabatic heating and thermal
softening), frictionless rigid wall, 80 us (as Ansys VM-LSDYNA-SOLVE-027). Three speeds for each of two metals.
References:
  F. J. Zerilli, R. W. Armstrong, "Dislocation-mechanics-based constitutive relations for material dynamics
     calculations", J. Appl. Phys. 61(5), 1816-1825 (1987), Tables III and IV (p. 1821): Johnson's measured final length
     L / L0 and radius of the struck end R / R0, and their own simulation with the Johnson-Cook law;
     https://zenodo.org/records/1232906/files/article.pdf
  G. R. Johnson, W. H. Cook, 7th Int. Symp. Ballistics (The Hague, 1983) 541-547, Fig. 9 (p. 546): the lengths they
     computed for the same shots (EPIC-2)
     https://ia800406.us.archive.org/4/items/AConstitutiveModelAndDataForMetals/A%20constitutive%20model%20and%20data%20for%20metals_text.pdf
  T1 OFHC copper  130, 146, 190 m/s, bar 25.4 mm long, radius 3.81 mm
  T2 Armco iron   197, 221 m/s, the same bar; 279 m/s, 12.6 mm long
Pass bands (set on 2026-12-10 before the first run for 190 and 197 m/s, the same for the speeds added on 2026-12-25):
length within 3 % of the Johnson-Cook simulations (the same material law in another code) and within 10 % of the
experiment (the research notes: the law itself runs +5 to +7 % long and copper lots differ by about ten percent -
Zerilli & Armstrong, p. 1817); radius of the struck end (a corner that depends on the mesh) within 8 % / 15 %.
Elements of 0.9 and 0.6 mm; judged on the finer ones.

Usage: bench_taylor.py [copper] [iron] [quick]      (quick: 190 and 197 m/s, 0.6 mm only; no argument: all)
"""
import os
import sys
import threading
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "bench_taylor")
L0, R0 = 25.4, 3.81


JC_SETS = {"copper": "OFHC copper (Johnson-Cook 1983/85)", "iron": "Armco iron (Johnson-Cook 1983/85)"}
# speed m/s, L0 mm; length: measured, simulated (Zerilli & Armstrong), simulated (Johnson & Cook); radius: measured,
# simulated (Zerilli & Armstrong)
SHOTS = {"copper": ((130, 25.4, 0.770, 0.812, 0.811, 1.30, 1.48), (146, 25.4, 0.736, 0.778, 0.776, 1.40, 1.58),
                    (190, 25.4, 0.638, 0.682, 0.678, 1.78, 1.92)),
         "iron": ((197, 25.4, 0.802, 0.795, 0.793, 1.59, 1.65), (221, 25.4, 0.780, 0.755, 0.754, 1.80, 1.80),
                  (279, 12.6, 0.707, 0.664, 0.662, 1.97, 1.92))}


def shape(P, l0):
    """(length, radius of the struck end) of the deformed bar, over the starting ones."""
    zmin = P[:, 2].min()
    foot = P[P[:, 2] < zmin + 0.3]
    return float(P[:, 2].max() - zmin) / l0, float(np.hypot(foot[:, 0], foot[:, 1]).max()) / R0


def run(tag, material, v, size, l0=L0):
    """{solver: (length ratio, radius ratio, seconds)}, elements"""
    from impactstudio import materials as im, model as imod, mesher as imesh, deck, solver, results
    from solverstudio.modules.impact import explicit
    work = os.path.join(OUT, tag)
    mesh = imesh.run_mesher({"kind": "cylinder", "path": "", "dims": {"r": R0, "h": l0}, "scale_to_mm": 1.0},
                            "mesh", size, 0.5, os.path.join(work, "mesh"))
    mat = im.get(material)
    assert mat.fail_strain == 0.0                       # the benchmark is strength only (no erosion)
    st = imod.Study(name=tag, type="impact")
    st.geometry = imod.Geometry(kind="cylinder", dims={"r": R0, "h": l0})
    st.bodies = [imod.BodySetup(tag=t, name=nm, material=mat.to_dict(), initial_velocity=[0, 0, -v])
                 for t, nm in zip(mesh.bodies, mesh.body_names)]
    st.floor = imod.Floor(enabled=True, point=[0, 0, float(mesh.nodes[:, 2].min()) - 1e-4], normal=[0, 0, 1],
                          friction=0.0)
    st.run = imod.RunSettings(end_time_ms=0.08, frames=16, self_contact=False)
    rw = os.path.join(work, "radioss")
    t0 = time.time()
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
    out = {"OpenRadioss": (*shape(np.asarray(fr.mesh(len(fr) - 1).points), l0), time.time() - t0)}
    t0 = time.time()
    try:
        r = explicit.run(st, mesh)
        out["own solver"] = (*shape(r["nodes"] + r["frames"][-1][1], l0), time.time() - t0)
    except explicit.Unsupported as e:
        out["own solver"] = str(e)
    return out, len(mesh.tets)


def main(args=()):
    ok = True
    quick = "quick" in args
    for tag, shots in SHOTS.items():
        if [a for a in args if a in SHOTS] and tag not in args:
            continue
        for v, l0, exp_l, za_l, jc_l, exp_r, za_r in shots:
            if quick and v not in (190, 197):
                continue
            for size in (0.6,) if quick else (0.9, 0.6):
                try:
                    got, ne = run(f"{tag}_{v}_{size:g}", JC_SETS[tag], float(v), size, l0)
                except Exception as e:  # noqa: BLE001
                    print(f"{tag} {v} m/s: ERROR {e}  FAIL", flush=True)
                    ok = False
                    continue
                for who, g in got.items():
                    head = f"{'T1' if tag == 'copper' else 'T2'} {tag} {v} m/s, {who}, {ne} elements of {size:g} mm"
                    if isinstance(g, str):
                        print(f"{head}: refused: {g}  FAIL", flush=True)
                        ok = False
                        continue
                    lr, rr, secs = g
                    good = (abs(lr / za_l - 1) < 0.03 and abs(lr / jc_l - 1) < 0.03 and abs(lr / exp_l - 1) < 0.10
                            and abs(rr / za_r - 1) < 0.08 and abs(rr / exp_r - 1) < 0.15)
                    judged = size == 0.6
                    ok &= good or not judged
                    print(f"{head}: length {lr:.3f} L0 (Johnson-Cook simulations {za_l}, {jc_l}: "
                          f"{(lr / za_l - 1) * 100:+.1f}, {(lr / jc_l - 1) * 100:+.1f} %; measured {exp_l}: "
                          f"{(lr / exp_l - 1) * 100:+.1f} %), struck end {rr:.3f} R0 (simulation {za_r}: "
                          f"{(rr / za_r - 1) * 100:+.1f} %; measured {exp_r}: {(rr / exp_r - 1) * 100:+.1f} %), "
                          f"{secs:.0f} s  {('PASS' if good else 'FAIL') if judged else '(coarse, shown)'}", flush=True)
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main(sys.argv[1:]) else 1)
