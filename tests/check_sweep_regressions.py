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


if __name__ == "__main__":
    s1()
    s2()
    s3()
    s4()
    s5()
    s6()
    s7()
    print("ALL PASS" if ok else "SOME FAIL")
    sys.exit(0 if ok else 1)
