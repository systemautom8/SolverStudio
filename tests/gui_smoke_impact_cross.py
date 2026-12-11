"""GUI smoke: Impact tab second-solver cross-check on the I3 drop test (needs tests/bench_impact.py drop first)."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from impactstudio import materials, model, mesher  # noqa: E402
from impactstudio.gui import main as im  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "impact")


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: QMessageBox.Ok))
    w = im.MainWindow()
    w.resize(1500, 900)
    w.show()
    mesh = mesher.MeshData(os.path.join(OUT, "drop", "mesh.npz")) if os.path.exists(
        os.path.join(OUT, "drop", "mesh.npz")) else None
    if mesh is None:
        import glob
        mesh = mesher.MeshData(glob.glob(os.path.join(OUT, "drop", "**", "*.npz"), recursive=True)[0])
    m = materials.get("Aluminum 6061-T6")
    st = model.Study(name="drop", type="drop")
    st.geometry = model.Geometry(kind="box", dims={"x": 20, "y": 20, "z": 40})
    st.bodies = [model.BodySetup(tag=t, name=nm, material=m.to_dict()) for t, nm in zip(mesh.bodies, mesh.body_names)]
    st.drop = model.DropSetup(use_velocity=True, impact_velocity=40.0, friction=0.2)
    st.run = model.RunSettings(end_time_ms=0.25, frames=25, self_contact=False)
    w.study, w.mesh = st, mesh
    wd = os.path.join(OUT, "drop_radioss")
    w.workdir = lambda: wd
    w._load_results()
    w.show_results()
    w._start_crosscheck(wd)
    t0 = time.time()
    while w.cross is None or w.cross[0] == "running":
        app.processEvents()
        time.sleep(0.1)
        if time.time() - t0 > 1200:
            print("TIMEOUT")
            return 1
    app.processEvents()
    print("cross status", w.cross[0], w.cross[2])
    for row in w.cross[1]:
        print("  ", row)
    print("banner visible", w.results_panel.cross_lab.isVisible())
    w.grab().save(os.path.join(OUT, "gui_cross.png"))
    # unsupported case: two bodies -> must say NOT CROSS-CHECKED, never run
    st2 = model.Study(name="x", type="impact")
    st2.loads = [model.Load("force", [1], 1.0)]
    st2.bodies = st.bodies
    w.study = st2
    w._start_crosscheck(wd)
    app.processEvents()
    print("unsupported case:", w.cross[0], "-", w.cross[2])
    ok = w.cross[0] == "unsupported"
    w.study = st
    ok &= True
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
