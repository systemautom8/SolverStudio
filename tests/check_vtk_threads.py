"""VTK only in the window's thread (bug sweep 2026-12-13; solverstudio.core.vtk_safe).

A VTK object made or freed in a worker thread while the window renders deadlocked the program for good (ImpactStudio
after a run). `python tests/check_vtk_threads.py --repro` shows it: worker threads read and filter VTK files while the
window re-renders a labelled view - it hangs within seconds (main thread in VTK's garbage collector waiting for
Python's lock inside a VTK -> Python callback; worker holding Python's lock waiting for the collector).

V1 off_thread from a worker thread: the function runs in a child process, its result (numpy) and log lines come back,
   no VTK object is made in the worker (guard_threads), and a function that returns a VTK object is refused.
V2 the same render loop as --repro for 30 s while two worker threads do their VTK work through off_thread: the window
   keeps answering (no stall over 20 s) and the guard saw no VTK object outside the window's thread.
"""
import os
import sys
import threading
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HERE = os.path.dirname(os.path.abspath(__file__))
ok = True


def check(name, good, detail=""):
    global ok
    ok &= bool(good)
    print(f"{'PASS' if good else 'FAIL'}  {name}  {detail}", flush=True)


def sphere_stats(path, log=None):
    """VTK work as a worker would do it: read, filter, return numpy only."""
    import numpy as np
    import pyvista as pv
    g = pv.read(path).clean().triangulate().compute_normals()
    if log:
        log(f"read {g.n_points} points")
    return np.asarray(g.points).mean(axis=0), int(g.n_cells)


def sphere_mesh(path):
    import pyvista as pv
    return pv.read(path)                          # a VTK object: must be refused by off_thread


def main():
    repro = "--repro" in sys.argv
    from PySide6.QtWidgets import QApplication
    from PySide6.QtCore import QTimer
    app = QApplication.instance() or QApplication(sys.argv)
    import numpy as np
    import pyvista as pv
    import vtk
    from solverstudio.core import vtk_safe
    if not repro:
        vtk_safe.guard_threads(raise_=False)
    d = os.path.join(HERE, "_out", "vtk_threads")
    os.makedirs(d, exist_ok=True)
    f = os.path.join(d, "s.vtk")
    pv.Sphere(theta_resolution=40, phi_resolution=40).save(f)
    if not repro:
        box, lines = {}, []

        def w1():
            try:
                box["r"] = vtk_safe.off_thread(sphere_stats, f, log=lines.append)
            except Exception as e:  # noqa: BLE001
                box["e"] = e
            try:                                  # a function of an importable module (the program's own case)
                from flowstudio import case
                P = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1.0]])
                T = np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]])
                box["mod"] = vtk_safe.off_thread(case._volume_area_vtk, P, T)
            except Exception as e:  # noqa: BLE001
                box["mod"] = repr(e)
            try:
                vtk_safe.off_thread(sphere_mesh, f)
                box["refused"] = False
            except Exception as e:  # noqa: BLE001
                box["refused"] = "VTK object" in str(e)
        t = threading.Thread(target=w1, name="worker V1")
        t.start()
        while t.is_alive():
            app.processEvents()
            time.sleep(0.01)
        here = sphere_stats(f)
        good = "r" in box and np.allclose(box["r"][0], here[0]) and box["r"][1] == here[1]
        check("V1 off_thread: the child's result equals the result here", good, str(box.get("r", box.get("e")))[:120])
        check("V1 off_thread: the child's log lines arrive", any("read" in l for l in lines), str(lines[:2]))
        check("V1 off_thread: a VTK object as result is refused", box.get("refused") is True)
        m = box.get("mod")
        check("V1 off_thread: a module function (flowstudio.case) runs in the child",
              isinstance(m, tuple) and abs(m[0] - 1 / 6) < 1e-12, str(m)[:120])
        check("V1 no VTK object was made in the worker thread", not vtk_safe.violations(), str(vtk_safe.violations()))
    from pyvistaqt import QtInteractor
    plotter = QtInteractor()
    plotter.resize(500, 400)
    plotter.show()
    stop = threading.Event()
    jobs = [0]

    def worker():
        while not stop.is_set():
            if repro:
                g = pv.read(f).clean().triangulate().compute_normals()
                g.extract_cells(list(range(0, g.n_cells, 2)))
                del g
            else:
                vtk_safe.off_thread(sphere_stats, f)
            jobs[0] += 1
    tick, renders = [time.time()], [0]

    def frame():
        plotter.clear()
        s = pv.Sphere(center=(renders[0] % 3, 0, 0))
        plotter.add_mesh(s)
        plotter.add_point_labels(s.points[:30], [str(i) for i in range(30)])
        vtk.vtkPolyDataMapper().Update()           # (no input: a VTK error message)
        plotter.render()
        renders[0] += 1
        tick[0] = time.time()
    ths = [threading.Thread(target=worker, daemon=True, name=f"worker {i}") for i in range(2)]
    for t in ths:
        t.start()
    stalled = [0.0]

    def watch():
        # (in a deadlock this thread cannot run either: the outer timeout of the caller then ends the test)
        while not stop.is_set():
            stalled[0] = max(stalled[0], time.time() - tick[0])
            if time.time() - tick[0] > 20:
                print("FAIL  V2 the window stopped answering (deadlock)", flush=True)
                os._exit(1)
            time.sleep(0.5)
    threading.Thread(target=watch, daemon=True).start()
    timer = QTimer()
    timer.timeout.connect(frame)
    timer.start(10)
    t0 = time.time()
    while time.time() - t0 < 30:
        app.processEvents()
        time.sleep(0.002)
    stop.set()
    timer.stop()
    for t in ths:
        t.join(60)
    check("V2 30 s of rendering with two VTK worker threads: no deadlock", stalled[0] < 20,
          f"{renders[0]} renders, {jobs[0]} worker jobs, longest stall {stalled[0]:.2f} s")
    if not repro:
        check("V2 no VTK object outside the window's thread", not vtk_safe.violations(), str(vtk_safe.violations()[:3]))
    plotter.close()
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
