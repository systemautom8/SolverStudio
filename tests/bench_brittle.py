"""Brittle fracture on OpenRadioss (request 2026-12-10, item 24 "brittle shattering"; data: docs/research_rf_brittle.md
B1, B2). An element of a brittle material breaks off when its largest principal stress reaches the tensile strength
(/FAIL/GENE1 SigP1_max).
  B1 a glass cube (E 70 GPa, nu 0.22, strength 45 MPa = EN 572-1 characteristic bending strength via AGC) pulled
     slowly on symmetry rollers: it breaks when the stress reaches 45 MPa (bracket between frames, +-3 %)
  B2 the same cube pushed to -90 MPa: nothing breaks (the criterion is tensile only)
  B3 Kalthoff-Winkler: half of the 100 x 200 x 9 mm maraging-steel plate (E 190 GPa, nu 0.3, 8000 kg/m3, strength
     1.733 GPa as Geelen et al.), a 50 mm notch 25 mm from the symmetry line, 16.5 m/s on the edge between notch and
     symmetry line ramped over 1 us, 90 us: the crack leaves the notch tip at about 70 deg to the notch (experiment;
     published simulations 56-76 deg) - within 10 deg of 70
"""
import math
import os
import subprocess
import sys
import threading

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "bench_brittle")
KALTHOFF = r'''
import sys, gmsh
out = sys.argv[1]
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add("kalthoff")
occ = gmsh.model.occ
plate = occ.addBox(0, 0, 0, 100, 100, 9)
slot = occ.addBox(-1, 24.5, -1, 51, 1.0, 11)          # the notch: x 0..50, 1 mm wide, centred on y = 25
occ.cut([(3, plate)], [(3, slot)])
occ.synchronize(); gmsh.write(out); gmsh.finalize()
'''


def _job(rw, t_run):
    from impactstudio import solver
    done, res = threading.Event(), {}
    job = solver.Job(solver.find_install(), rw, "model", t_run,
                     on_done=lambda ok, msg: (res.update(ok=ok, msg=msg), done.set()))
    job.start()
    if not done.wait(3600):
        job.cancel()
        raise RuntimeError("OpenRadioss did not finish in 60 min")
    if not res["ok"]:
        raise RuntimeError(res["msg"][:400])


def faces_by_plane(mesh):
    P = mesh.nodes
    lo, hi = P.min(0), P.max(0)
    out = {}
    for f in mesh.faces:
        c = P[np.unique(mesh.face_nodes([f]))]
        for ax in range(3):
            if np.all(np.abs(c[:, ax] - lo[ax]) < 1e-6):
                out.setdefault(("lo", ax), []).append(f)
            if np.all(np.abs(c[:, ax] - hi[ax]) < 1e-6):
                out.setdefault(("hi", ax), []).append(f)
    return out


def cube(tag, sign, v, t_end):
    from impactstudio import materials as im, model as imod, mesher as imesh, deck, results
    work = os.path.join(OUT, tag)
    mesh = imesh.run_mesher({"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 10}, "scale_to_mm": 1.0},
                            "mesh", 2.5, 0.5, os.path.join(work, "mesh"))
    fb = faces_by_plane(mesh)
    glass = im.get("Glass (soda-lime), elastic").to_dict()
    st = imod.Study(name=tag, type="dynamic")
    st.geometry = imod.Geometry(kind="box", dims={"x": 10, "y": 10, "z": 10})
    st.bodies = [imod.BodySetup(tag=t, name=nm, material=dict(glass)) for t, nm in zip(mesh.bodies, mesh.body_names)]
    st.fixtures = [imod.Fixture(kind="roller", faces=fb[("lo", ax)], name=f"roller {ax}") for ax in range(3)]
    st.loads = [imod.Load(kind="velocity", faces=fb[("hi", 2)], value=v, direction=[0.0, 0.0, float(sign)],
                          curve="constant", name="pull")]
    st.run = imod.RunSettings(end_time_ms=t_end, frames=200, self_contact=False, auto_mass_scaling=False, debris=False)
    rw = os.path.join(work, "radioss")
    _s, _e, t_run = deck.write(st, mesh, rw)
    sp = os.path.join(rw, "model_0000.rad")
    txt = open(sp).read()
    assert "/FAIL/GENE1/" in txt, "no brittle card written"
    # the app's prescribed velocity drives only Z here: the pulled face is free sideways (one card)
    assert txt.count("/IMPVEL/") == 1, txt.count("/IMPVEL/")
    _job(rw, t_run)
    fr = results.Frames(rw)
    first = next((i for i in range(len(fr)) if fr.broken(i)[0] > 0), None)
    smax = [float(np.max(fr.values(i, "vm")[0])) for i in range(len(fr) if first is None else first)]
    return fr, first, smax


def kalthoff():
    from impactstudio import materials as im, model as imod, mesher as imesh, deck, results, jc
    os.makedirs(OUT, exist_ok=True)
    path = os.path.join(OUT, "kalthoff.step")
    p = subprocess.run([sys.executable, "-c", KALTHOFF, path], capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(p.stderr[-600:])
    mesh = imesh.run_mesher({"kind": "file", "path": path, "dims": {}, "scale_to_mm": 1.0}, "mesh", 1.5, 0.5,
                            os.path.join(OUT, "kalthoff_mesh"))
    name = "Maraging steel (Kalthoff test: E 190 GPa, strength 1.733 GPa)"
    jc.BRITTLE[name] = (1733.0, "Geelen et al. (cohesive strength), E, nu, rho as Geelen/Zhou")
    mat = im.Material(name, 8000.0, 190.0, 0.3, 0.0, 0.0, 0.0, 0.0)
    P = mesh.nodes
    impact, sym = [], []
    for f in mesh.faces:
        c = P[np.unique(mesh.face_nodes([f]))]
        if np.all(np.abs(c[:, 0]) < 1e-6) and np.all(c[:, 1] <= 24.5 + 1e-6):
            impact.append(f)
        if np.all(np.abs(c[:, 1]) < 1e-6):
            sym.append(f)
    if not impact or not sym:
        raise RuntimeError(f"faces not found: impact {impact}, symmetry {sym}")
    st = imod.Study(name="kalthoff", type="dynamic")
    st.geometry = imod.Geometry(kind="file", path=path)
    st.bodies = [imod.BodySetup(tag=t, name=nm, material=mat.to_dict()) for t, nm in zip(mesh.bodies, mesh.body_names)]
    st.fixtures = [imod.Fixture(kind="roller", faces=sym, name="symmetry")]
    st.loads = [imod.Load(kind="velocity", faces=impact, value=16.5, direction=[1.0, 0.0, 0.0], curve="ramp_hold",
                          rise_ms=0.001, name="impact")]
    st.run = imod.RunSettings(end_time_ms=0.09, frames=30, self_contact=False, debris=False)
    rw = os.path.join(OUT, "kalthoff_radioss")
    _s, _e, t_run = deck.write(st, mesh, rw)
    _job(rw, t_run)
    fr = results.Frames(rw)
    import pyvista as pv
    g = pv.read(fr.files[-1])
    ct = np.asarray(g.celltypes)
    gone = np.nonzero((ct == 10) & (np.asarray(g.cell_data["EROSION_STATUS"]) == 0))[0]
    if not len(gone):
        return None, 0, fr.times[-1]
    cen = np.array([np.asarray(g.get_cell(int(c)).points).mean(axis=0) for c in gone])
    tip = np.array([50.0, 25.0])
    # only the crack that grows from the notch tip: the broken elements connected (within 3 mm) to the one nearest
    # the tip - other damage (the impact corner, reflected waves at the far edges) is a separate cluster
    from scipy.sparse.csgraph import connected_components
    from scipy.spatial import cKDTree
    pairs = cKDTree(cen).query_pairs(3.0, output_type="ndarray")
    from scipy.sparse import coo_matrix
    adj = coo_matrix((np.ones(len(pairs)), (pairs[:, 0], pairs[:, 1])), shape=(len(cen), len(cen))) \
        if len(pairs) else coo_matrix((len(cen), len(cen)))
    _n, lab = connected_components(adj, directed=False)
    k0 = int(np.argmin(np.linalg.norm(cen[:, :2] - tip, axis=1)))
    d = cen[lab == lab[k0], :2] - tip
    near = d[np.linalg.norm(d, axis=1) < 30.0]               # the first 30 mm: the propagation angle
    if len(near) < 5:
        return None, len(gone), fr.times[-1]
    w_, v_ = np.linalg.eigh(near.T @ near)                    # the line through the tip that fits the broken elements
    dirv = v_[:, np.argmax(w_)]
    if dirv @ near.mean(axis=0) < 0:
        dirv = -dirv
    ang = math.degrees(math.atan2(dirv[1], dirv[0]))
    return ang, len(gone), fr.times[-1]


def main():
    ok = True
    try:
        fr, first, smax = cube("b1_tension", +1, 0.02, 0.6)
        good = first is not None and len(smax) >= 2 and smax[-1] * 0.97 <= 45.0 <= (2 * smax[-1] - smax[-2]) * 1.03
        print(f"B1 glass cube pulled: broke at frame {first} after {smax[-1] if smax else 0:.2f} MPa "
              f"(next frame would be {2 * smax[-1] - smax[-2] if len(smax) > 1 else 0:.2f}); strength 45 MPa  "
              f"{'PASS' if good else 'FAIL'}", flush=True)
        ok &= good
    except Exception as e:  # noqa: BLE001
        print(f"B1 ERROR {e}  FAIL", flush=True)
        ok = False
    try:
        fr, first, smax = cube("b2_compression", -1, 0.02, 0.9)
        good = first is None and max(smax) > 80.0
        print(f"B2 glass cube pushed to {max(smax):.1f} MPa: {'nothing broke' if first is None else 'broke'}  "
              f"{'PASS' if good else 'FAIL'}", flush=True)
        ok &= good
    except Exception as e:  # noqa: BLE001
        print(f"B2 ERROR {e}  FAIL", flush=True)
        ok = False
    try:
        ang, n, t = kalthoff()
        good = ang is not None and abs(ang - 70.0) <= 10.0
        print(f"B3 Kalthoff-Winkler: {n} elements broke by {t * 1e3:.0f} us; crack at "
              f"{ang if ang is None else round(ang, 1)} deg to the notch (experiment about 70; published simulations "
              f"56-76)  {'PASS' if good else 'FAIL'}", flush=True)
        ok &= good
    except Exception as e:  # noqa: BLE001
        print(f"B3 ERROR {e}  FAIL", flush=True)
        ok = False
    print("ALL PASS" if ok else "SOME FAIL")
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
