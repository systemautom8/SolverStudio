"""Prescribed velocity drives ONLY the chosen direction (user decision 2026-12-10: "ImpactStudio 'prescribed velocity'
holds a face in X, Y and Z. Should it hold only the direction you choose? yes"). Checked on the OpenRadioss binary.

  P1 along a model axis: an elastic 10 mm cube on three symmetry rollers, top face pulled at 2 m/s along +Z for 0.1 ms.
     The deck has ONE /IMPVEL card (Z); the top face moves 0.2 mm in Z exactly and contracts sideways (Poisson) -
     a face held in X and Y would keep its 10 mm width.
  P2 along an oblique direction d = (1, 0, 1) / sqrt 2: the same cube with its bottom face fixed. The deck writes a
     /SKEW/FIX frame whose X' axis is d (the card gives the Y' and Z' axes, X' = Y' x Z' - this pins that reading
     of the card) and ONE /IMPVEL card along X'. The top face's mean displacement along d is v t exactly; across d it
     is free, so it moves sideways too (a cube is stiffer in tension than in shear, so the face leans towards the
     shear direction) - a face held in all three directions would move only along d.
"""
import os
import sys
import threading

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "bench_impvel_dir")
L0, V, T = 10.0, 2.0, 0.1          # mm, m/s = mm/ms, ms


def run(tag, direction, fix_bottom):
    from impactstudio import model as imod, mesher as imesh, deck, solver, results, materials as im
    work = os.path.join(OUT, tag)
    mesh = imesh.run_mesher({"kind": "box", "path": "", "dims": {"x": L0, "y": L0, "z": L0}, "scale_to_mm": 1.0},
                            "mesh", 2.5, 0.5, os.path.join(work, "mesh"))
    P = mesh.nodes
    lo, hi = P.min(0), P.max(0)
    faces = {}
    for f in mesh.faces:
        c = P[np.unique(mesh.face_nodes([f]))].mean(0)
        for ax in range(3):
            if abs(c[ax] - lo[ax]) < 1e-6:
                faces[("lo", ax)] = f
            if abs(c[ax] - hi[ax]) < 1e-6:
                faces[("hi", ax)] = f
    st = imod.Study(name=tag, type="dynamic")
    st.geometry = imod.Geometry(kind="box", dims={"x": L0, "y": L0, "z": L0})
    steel = im.Material("elastic steel", 7850, 200.0, 0.3, 1e6, 0.0, 1.0, 1.0)     # never yields
    st.bodies = [imod.BodySetup(tag=t, name=nm, material=steel.to_dict()) for t, nm in zip(mesh.bodies, mesh.body_names)]
    if fix_bottom:
        st.fixtures = [imod.Fixture(kind="fixed", faces=[faces[("lo", 2)]], name="bottom")]
    else:
        st.fixtures = [imod.Fixture(kind="roller", faces=[faces[("lo", a)]], name=f"roller {a}") for a in range(3)]
    st.loads = [imod.Load(kind="velocity", faces=[faces[("hi", 2)]], value=V, direction=list(direction),
                          curve="constant", name="pull")]
    st.run = imod.RunSettings(end_time_ms=T, frames=20, self_contact=False, auto_mass_scaling=False)
    rw = os.path.join(work, "radioss")
    _s, _e, t_run = deck.write(st, mesh, rw)
    txt = open(os.path.join(rw, "model_0000.rad")).read()
    done, res = threading.Event(), {}
    job = solver.Job(solver.find_install(), rw, "model", t_run,
                     on_done=lambda ok, msg: (res.update(ok=ok, msg=msg), done.set()))
    job.start()
    if not done.wait(1800):
        job.cancel()
        raise RuntimeError("OpenRadioss did not finish in 30 min")
    if not res["ok"]:
        raise RuntimeError(res["msg"][:400])
    fr = results.Frames(rw)
    g0, g1 = fr.mesh(0), fr.mesh(len(fr) - 1)
    top = np.abs(np.asarray(g0.points)[:, 2] - hi[2]) < 1e-6
    u = (np.asarray(g1.points) - np.asarray(g0.points))[top]
    width0 = np.ptp(np.asarray(g0.points)[top, 0])
    width1 = np.ptp(np.asarray(g1.points)[top, 0])
    return txt, u, fr.times[-1], width0, width1


def main():
    ok = True
    txt, u, t, w0, w1 = run("P1_axis", (0.0, 0.0, 1.0), fix_bottom=False)
    n_cards = txt.count("/IMPVEL/")
    uz = float(u[:, 2].mean())
    good = n_cards == 1 and "/SKEW/FIX/" not in txt and abs(uz - V * t) < 1e-3 * V * t and w1 < w0 - 1e-3
    ok &= good
    print(f"P1 axis: {n_cards} /IMPVEL card, top face moved {uz:.5f} mm in Z (v t = {V * t:.5f}), width "
          f"{w0:.4f} -> {w1:.4f} mm (free to contract)  {'PASS' if good else 'FAIL'}", flush=True)
    d = np.array([1.0, 0.0, 1.0]) / np.sqrt(2.0)
    txt, u, t, _w0, _w1 = run("P2_oblique", d, fix_bottom=True)
    um = u.mean(axis=0)
    along = float(um @ d)
    across = float(np.linalg.norm(um - along * d))
    good = (txt.count("/IMPVEL/") == 1 and txt.count("/SKEW/FIX/") == 1 and abs(along - V * t) < 2e-3 * V * t
            and across > 0.05 * along)
    ok &= good
    print(f"P2 oblique d = (1, 0, 1)/sqrt 2: 1 skew frame + {txt.count('/IMPVEL/')} /IMPVEL card; mean top-face motion "
          f"along d {along:.5f} mm (v t = {V * t:.5f}), across d {across:.5f} mm (free)  {'PASS' if good else 'FAIL'}",
          flush=True)
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
