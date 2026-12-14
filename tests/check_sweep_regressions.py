"""Regression checks for defects found in the 2026-12-13 bug sweep (fast, no solver runs).

S1 ImpactStudio results are scanned in worker threads (results reading, the impact cross-check). A VTK object made
   there deadlocked the program for good (worker: holds Python's lock, waits for VTK's garbage-collector lock; window:
   holds that lock, a VTK observer waits for Python's). Frames.scan / peak must not touch pyvista / VTK: run them in
   a thread with pyvista.read made to fail outside the main thread, and compare the numbers with the VTK reader
   (run in the main thread) on every frame of a stored result.
S2 Roller fixtures: a curved face whose summed normal lies on an axis (a half-cylinder) is not a roller on that axis
   (structural.common.roller_axis); a flat face is.
S3 an STL in metres (scale_to_mm 1000) is meshed at mm size by all three meshers (core, ImpactStudio, FlowStudio).
S4 ImpactStudio's "ramp" reaches full value at the end of the run (it ended 0.67 ms late).
S5 a flow / impact cross-check with no value from both solvers is "unsupported", not "verified".
S6 published Johnson-Cook sets apply only to unchanged library materials (edits are used as entered).
S7 a project on a network share is refused with a plain message (no IndexError) for OpenFOAM in WSL.
S8 IES lamp data over 0..345 deg wraps back to the 0 plane at 345..360 (it was extrapolated, 213-219 cd).
S9 lead photoelectric cross section at 50 keV leaves out the K shell (edge 88 keV) - it was clamped in (4479 b).
S10 domain verdicts: two Cantera solvers alone are "same_package"; a lone value with no exact answer among two
    solvers makes it "partial"; two solvers that agree but miss the exact answer "disagree".
S11 the coil's exact field uses |NI| as the solvers do (a negative NI gave the opposite sign).
S12 a free-surface comparison with nothing to compare is "single", not "verified".
S13 the hex mesher falls back to subdivided bricks when a six-faced body is not a mappable block (a trapezoid
    prism crashed the run).
S14 an assembly of three blocks with a split (contact / free) interface: the bonded neighbour is not torn along the
    shared edge and every interface triangle lies on its own body's tetrahedra.
S15 a battery that starts at or below its cut-off voltage gets a plain reason (not a PyBaMM TypeError).
"""
import glob
import os
import sys
import threading
import types

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HERE = os.path.dirname(os.path.abspath(__file__))
ok = True


def check(name, good, detail=""):
    global ok
    ok &= bool(good)
    print(f"{'PASS' if good else 'FAIL'}  {name}  {detail}")


def s1():
    import pyvista as pv
    from impactstudio import results as R
    folders = sorted({os.path.dirname(f) for f in glob.glob(os.path.join(HERE, "_out", "**", "modelA001.vtk"),
                                                           recursive=True)})
    if not folders:
        # a tiny hand-written frame so the check runs on a clean checkout too
        d = os.path.join(HERE, "_out", "sweep_frames")
        os.makedirs(d, exist_ok=True)
        with open(os.path.join(d, "modelA001.vtk"), "w") as fh:
            fh.write("# vtk DataFile Version 3.0\nvtk output\nASCII\nDATASET UNSTRUCTURED_GRID\n"
                     "FIELD FieldData 1\nTIME 1 1 double\n0\nPOINTS 4 float\n0 0 0\n1 0 0\n0 1 0\n0 0 1\n"
                     "CELLS 1 5\n4 0 1 2 3\nCELL_TYPES 1\n10\nPOINT_DATA 4\nVECTORS Displacement float\n"
                     "0 0 0\n0.1 0 0\n0 0.2 0\n0 0 0.3\nCELL_DATA 1\nSCALARS PART_ID int 1\nLOOKUP_TABLE default\n1\n"
                     "SCALARS 3DELEM_Von_Mises float 1\nLOOKUP_TABLE default\n0.25\n")
        folders = [d]
    d = folders[0]
    real_read = pv.read
    off_main = []

    def guarded(*a, **k):
        if threading.current_thread() is not threading.main_thread():
            off_main.append(threading.current_thread().name)
            raise RuntimeError("VTK used outside the main thread")
        return real_read(*a, **k)
    pv.read = guarded
    try:
        fr = R.Frames(d)
        box = {}
        t = threading.Thread(target=lambda: box.update(st=fr.scan(), pk=fr.peak("vm")), name="scan test")
        t.start()
        t.join(600)
        check("S1 scan + peak in a worker thread make no VTK object", "st" in box and not off_main,
              f"{len(fr)} frames, VTK calls off the main thread: {off_main[:3]}")
        worst, n = 0.0, 0
        for i in range(len(fr)):
            g = fr._mesh(i)                       # VTK reader, main thread
            for k in R.PLOTS:
                v, src = fr._values_of(g, k)
                s = box.get("st", {}).get(k, [None] * len(fr))[i]
                if v is None or not len(v):
                    worst = max(worst, 0.0 if s is None else 1.0)
                    continue
                scale = max(abs(float(v.max())), abs(float(v.min())), 1e-12)
                worst = max(worst, abs(s[0] - v.min()) / scale, abs(s[1] - v.max()) / scale)
                n += 1
        check("S1 the numpy reader gives the VTK reader's ranges on every frame and plot", worst < 1e-5,
              f"{n} (frame, plot) pairs, worst relative difference {worst:.2e}")
    finally:
        pv.read = real_read


def s2():
    from solverstudio.modules.structural.common import roller_axis
    P, T = [(0, 0, 0), (1, 0, 0), (1, 1, 0), (0, 1, 0)], [(0, 1, 2), (0, 2, 3)]
    n, base = 24, 4
    for i in range(n + 1):
        a = np.pi * i / n
        P += [(np.cos(a), np.sin(a), 0), (np.cos(a), np.sin(a), 1)]
    for i in range(n):
        k = base + 2 * i
        T += [(k, k + 1, k + 3), (k, k + 3, k + 2)]
    P, T = np.array(P, float), np.array(T)
    face = np.array([1, 1] + [2] * (2 * n))
    m = types.SimpleNamespace(nodes=P, is_hex=False, face_tris=lambda f: T[np.isin(face, list(f))])
    check("S2 flat face: roller along z", roller_axis(m, [1]) == 2)
    try:
        roller_axis(m, [2])
        raised = False
    except SystemExit:
        raised = True
    check("S2 half-cylinder (summed normal exactly on -y): refused, not a y roller", raised)
    check("S2 Elmer's lenient form returns None (normal-tangential roller)", roller_axis(m, [2], strict=False) is None)
    Pb = np.array([[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, 1], [1, 0, 1], [1, 1, 1], [0, 1, 1.0]])
    Tb = np.array([[0, 2, 1], [0, 3, 2], [4, 5, 6], [4, 6, 7]])
    fb = np.array([1, 1, 2, 2])
    mb = types.SimpleNamespace(nodes=Pb, is_hex=False, face_tris=lambda f: Tb[np.isin(fb, list(f))])
    check("S2 two opposite parallel faces (a slab held on both sides): roller along z", roller_axis(mb, [1, 2]) == 2)


def s3():
    import tempfile
    import pyvista as pv
    d = tempfile.mkdtemp(prefix="ss_stl_")
    f = os.path.join(d, "cube_m.stl")
    pv.Cube(center=(0.005, 0.005, 0.005), x_length=0.01, y_length=0.01, z_length=0.01).triangulate().save(f)
    geo = {"kind": "file", "path": f, "dims": {}, "scale_to_mm": 1000.0}
    from solverstudio.core import mesher
    from impactstudio import mesher as im
    from flowstudio import geometry as fg
    for nm, fn in (("core", mesher.run_mesher), ("ImpactStudio", im.run_mesher), ("FlowStudio", fg.run_mesher)):
        m = fn(geo, "tess", 1.0, 0.3, os.path.join(d, nm))
        ext = np.ptp(np.asarray(m.nodes), axis=0)
        check(f"S3 STL in m -> 10 mm cube ({nm})", np.allclose(ext, 10.0, rtol=1e-4), str(np.round(ext, 4)))
    import shutil
    shutil.rmtree(d, ignore_errors=True)


def s4():
    from impactstudio import deck
    pts = deck._curve_points("ramp", 0.1, 2.0)
    full = next(t for t, v in pts if v >= 1.0)
    check("S4 ramp reaches full value at the end time (2 ms)", abs(full - 2.0) < 1e-12, str(pts))


def s5():
    import types
    from solverstudio.modules.cfd import crosscheck as cc
    from solverstudio.modules.impact import crosscheck as ic
    st = types.SimpleNamespace(type="external", gas=None, boundaries=[])
    res = types.SimpleNamespace(goal_table=lambda plan: [("Drag force", 1.0, "N")], forces=lambda: None)
    orig = cc.su2_goals
    cc.su2_goals = lambda study, wd, plan=None: {}
    try:
        status = cc.compare(st, res, "", {})[0]
    finally:
        cc.su2_goals = orig
    check("S5 flow cross-check with nothing in common: unsupported", status == "unsupported", status)
    check("S5 impact cross-check with nothing in common: unsupported", ic.compare({}, {})[0] == "unsupported")


def s6():
    from impactstudio import deck, materials as M
    cu = M.get("OFHC copper (Johnson-Cook 1983/85)")
    edited = M.Material.from_dict(dict(cu.to_dict(), yield_mpa=cu.yield_mpa + 10))
    al = M.get("Aluminum 6061-T6")
    al_f = M.Material.from_dict(dict(al.to_dict(), fail_strain=0.5))
    check("S6 published copper used as is", deck.published_sets(cu)[0] is not None)
    check("S6 edited copper strength: own hardening", deck.published_sets(edited)[0] is None)
    check("S6 edited 6061 failure strain: used as entered", deck.published_sets(al_f)[1] is None)
    check("S6 library 6061: published failure set", deck.published_sets(al)[1] is not None)


def s7():
    from flowstudio.foam import wsl_path
    try:
        wsl_path("\\\\server\\share\\project")
        good = False
    except RuntimeError as e:
        good = "network share" in str(e)
    check("S7 network-share project refused in plain words", good)


def s8():
    from solverstudio.modules.optics.illum_ies import Photometry
    P = Photometry(np.array([0.0, 90.0]), np.array([0, 90, 180, 270, 345.0]),
                   np.array([[100, 100], [100, 100], [100, 100], [100, 100], [200, 200]], float), 1000, 1, 1)
    v = P.intensity(np.array([45.0, 45.0]), np.array([355.0, 359.5]))
    check("S8 IES 0..345: 355 / 359.5 deg between 200 and 100 cd",
          np.allclose(v, [200 - 100 * 10 / 15, 200 - 100 * 14.5 / 15]), str(np.round(v, 2)))


def s9():
    from solverstudio.modules.radiation import endf_data as E
    path = E.default_library()
    if not path:
        print("SKIP  S9 (no ENDF/B-VIII.0 data on this PC)")
        return
    L = E.Library(path)
    a = L.photon_parts("Pb", 50e3)["photoelectric"]
    lo, hi = L.photon_parts("Pb", 87e3)["photoelectric"], L.photon_parts("Pb", 89e3)["photoelectric"]
    check("S9 Pb photoelectric at 50 keV without the K shell, jump at the K edge", 2000 < a < 3000 and hi > 4 * lo,
          f"50 keV {a:.1f} b, 87 keV {lo:.1f} b, 89 keV {hi:.1f} b")


def s10():
    from solverstudio.modules.systems import domains as D
    dom = D.DOMAINS["combustion"]
    saved = dom["solvers"], dom["exact"]

    def comb_gibbs(p):
        return {"name": "gibbs", "Tad": 2225.0}

    def comb_vcs(p):
        return {"name": "vcs", "Tad": 2225.5}

    def comb_cea(p):
        return {"name": "cea", "Tad": 2226.0}
    try:
        dom["exact"] = lambda p: None
        dom["solvers"] = [comb_gibbs, comb_vcs]
        st = D.run("combustion", D.defaults("combustion"))[0]
        check("S10 two Cantera solvers alone: same_package", st == "same_package", st)
        dom["solvers"] = [comb_gibbs, comb_vcs, comb_cea]
        st = D.run("combustion", D.defaults("combustion"))[0]
        check("S10 Cantera + NASA CEA agreeing: verified", st == "verified", st)
        dom["exact"] = lambda p: {"Tad": 2400.0}
        st = D.run("combustion", D.defaults("combustion"))[0]
        check("S10 solvers agree, a limit-only reference (combustion) missed: not failed against it", st == "verified", st)
        D._LIMIT_REFERENCE.discard("combustion")       # as a domain whose exact answer is exact for every input
        try:
            st = D.run("combustion", D.defaults("combustion"))[0]
        finally:
            D._LIMIT_REFERENCE.add("combustion")
        check("S10 solvers agree but miss a true exact answer: disagree", st == "disagree", st)
    finally:
        dom["solvers"], dom["exact"] = saved
    rot = D.DOMAINS["rotor"]
    saved = rot["solvers"], rot["exact"]

    def a(p):
        return {"name": "a", "f1": 39.64, "f2": 158.57, "Nc1": 2400.0}

    def b(p):
        return {"name": "b", "f1": 39.64, "f2": 158.57}
    try:
        rot["solvers"], rot["exact"] = [a, b], (lambda p: None)
        st = D.run("rotor", D.defaults("rotor"))[0]
        check("S10 a critical speed from one of two solvers: partial", st == "partial", st)
    finally:
        rot["solvers"], rot["exact"] = saved


def s11():
    from solverstudio.modules.systems import domains as D
    p = dict(D.defaults("magnetics"), NI=-1000.0)
    q = dict(D.defaults("magnetics"), NI=1000.0)
    check("S11 coil exact field with NI < 0 = that of |NI|", D.mag_exact(p)["B0"] == D.mag_exact(q)["B0"] > 0,
          f"{D.mag_exact(p)['B0']:.4f} mT")


def s12():
    from solverstudio.modules.sph import core as sc
    st = sc.SphStudy(tf=0.04)
    r = [{"solver": n, "t": np.array([0.0, 0.02, 0.04])} for n in ("A", "B")]
    orig = sc.front_history
    sc.front_history = lambda res, st_, relative=True: np.array([1.0, 1.01, 1.02])
    try:
        status = sc.compare(r, st)[0]
    finally:
        sc.front_history = orig
    check("S12 free surface, nothing to compare: single", status == "single", status)


def s13():
    import subprocess
    import tempfile
    from solverstudio.core import hexmesh
    d = tempfile.mkdtemp(prefix="ss_hex_")
    step = os.path.join(d, "trap.step")
    code = ("import gmsh, sys\ngmsh.initialize()\ngmsh.option.setNumber('General.Terminal', 0)\n"
            "o = gmsh.model.occ\np = [o.addPoint(*xy, 0) for xy in ((0, 0), (20, 0), (15, 10), (5, 10))]\n"
            "l = [o.addLine(p[i], p[(i + 1) % 4]) for i in range(4)]\ns = o.addPlaneSurface([o.addCurveLoop(l)])\n"
            "o.extrude([(2, s)], 0, 0, 10)\no.synchronize()\ngmsh.write(sys.argv[1])\ngmsh.finalize()\n")
    subprocess.run([sys.executable, "-c", code, step], check=True, capture_output=True)
    m = hexmesh.run_hexmesher({"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}, 2.0, 0.3,
                              os.path.join(d, "out"))
    check("S13 a six-faced block that is not mappable (trapezoid prism) is meshed subdivided, not refused",
          len(m.hexes) > 0 and not bool(m.structured), m.summary())
    import shutil
    shutil.rmtree(d, ignore_errors=True)


def s14():
    import tempfile
    import shutil
    from solverstudio.core import mesher
    d = tempfile.mkdtemp(prefix="ss_split_")
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "dims": {"parts": [
        {"kind": "box", "p0": [0, 0, 0], "size": [10, 10, 10]},
        {"kind": "box", "p0": [0, 0, 10], "size": [10, 10, 10]},
        {"kind": "box", "p0": [10, 0, 10], "size": [10, 10, 10]}]}}
    t = mesher.run_mesher(geo, "tess", 1.0, 0.3, os.path.join(d, "tess"))
    A, B, C = t.bodies
    fAB = [int(f) for f, a, b in t.interfaces if {a, b} == {A, B}][0]
    fBC = [int(f) for f, a, b in t.interfaces if {a, b} == {B, C}][0]

    def misplaced(m, tag, body):
        T = m.tets[m.tet_body == body][:, :4]
        faces = {tuple(r) for a, b, c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3))
                 for r in np.sort(T[:, [a, b, c]], axis=1)}
        return sum(tuple(x) not in faces for x in np.sort(m.tris[m.tri_face == tag], axis=1))
    for split, label in (([fAB], "A-B split, B-C bonded"), ([fAB, fBC], "both split")):
        m = mesher.run_mesher(dict(geo, split_faces=split), "mesh2", 2.5, 0.4, os.path.join(d, str(len(split))))
        bad = sum(misplaced(m, int(f), int(b)) for f, b in m.face_body if int(f) in
                  (fAB, fBC, fAB + mesher.SPLIT_OFFSET, fBC + mesher.SPLIT_OFFSET))
        nb, nc = (set(np.unique(m.tets[m.tet_body == x]).tolist()) for x in (B, C))
        fn = set(np.unique(m.tris[m.tri_face == fBC]).tolist())
        torn = len(fn - nb) + len(fn - nc) if len(split) == 1 else 0
        check(f"S14 three blocks, {label}: every interface triangle on its own body's tets, bonded face not torn",
              bad == 0 and torn == 0, f"misplaced {bad}, torn nodes {torn}")
    # three bodies around one edge (A|B split, B-C and C-A bonded): the split must stay split along that edge -
    # A and B share no node (one bond gives way along the edge line instead)
    geo3 = dict(geo, dims={"parts": [{"kind": "box", "p0": [0, 0, 0], "size": [10, 10, 10]},
                                     {"kind": "box", "p0": [10, 0, 0], "size": [10, 10, 10]},
                                     {"kind": "box", "p0": [0, 0, 10], "size": [20, 10, 10]}]})
    t3 = mesher.run_mesher(geo3, "tess", 1.0, 0.3, os.path.join(d, "tess3"))
    A3, B3, C3 = t3.bodies
    fab = [int(f) for f, a, b in t3.interfaces if {a, b} == {A3, B3}][0]
    m3 = mesher.run_mesher(dict(geo3, split_faces=[fab]), "mesh2", 2.5, 0.4, os.path.join(d, "edge"))
    na, nb3, nc3 = (set(np.unique(m3.tets[m3.tet_body == x]).tolist()) for x in (A3, B3, C3))
    check("S14 three bodies round one edge, A|B split: A and B share no node (the split is not re-glued there)",
          not (na & nb3) and len(na & nc3) > 0 and len(nb3 & nc3) > 0,
          f"shared A-B {len(na & nb3)}, A-C {len(na & nc3)}, B-C {len(nb3 & nc3)}")
    shutil.rmtree(d, ignore_errors=True)


def s15():
    from solverstudio.modules.systems import domains as D
    p = dict(D.defaults("battery"), SOC0=2.0, V_cut=3.6)
    st, res, _rows = D.run("battery", p)
    # every solver that ran gives the plain reason (BattMo too, 2026-12-14); a BattMo that is not installed says so
    errs = [r.get("error", "") for r in res if "not installed" not in r.get("error", "")]
    check("S15 a cell that starts below its cut-off: a plain reason from every solver, the run 'error'",
          st == "error" and errs and all("cut-off voltage" in e for e in errs), f"{st}: {errs}"[:400])


if __name__ == "__main__":
    s1()
    s2()
    s3()
    s4()
    s5()
    s6()
    s7()
    s8()
    s9()
    s10()
    s11()
    s12()
    s13()
    s14()
    s15()
    print("ALL PASS" if ok else "SOME FAIL")
    sys.exit(0 if ok else 1)
