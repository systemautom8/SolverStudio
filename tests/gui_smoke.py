"""SolverStudio GUI smoke test: new static study (box cantilever) through the real window -
fixture and load by mouse-free face selection, run on all solvers, verdict, results plots; then a
frequency study; then open the Impact and Flow tabs."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QDialog  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui")
os.makedirs(OUT, exist_ok=True)


def wait(app, cond, timeout=900):
    t0 = time.time()
    while not cond():
        app.processEvents()
        time.sleep(0.05)
        if time.time() - t0 > timeout:
            raise TimeoutError


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, a[2] if len(a) > 2 else a)),
                                                                          QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.resize(1600, 960)
    w.show()
    w.grab().save(os.path.join(OUT, "00_start.png"))
    for stype in ("static", "frequency"):
        st = sm.StructStudy(name=f"Beam {stype}", type=stype, material=materials.get("AISI 1020 Steel, hot rolled").to_dict())
        geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
        ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, stype))
        ws.setWindowFlags(Qt.Widget)
        w._add(ws, st.name, "load")
        wait(app, lambda: ws.tess is not None, 300)
        root, tip = ws.tess.find_face([0, 0, 0]), ws.tess.find_face([0, 0, 100])
        st.fixtures.append(sm.Fixture("fixed", [root], "Fixed"))
        if stype == "static":
            st.loads.append(sm.Load("force", [tip], 100.0, [0, -1, 0], "Force"))
        ws._changed()
        w.grab().save(os.path.join(OUT, f"01_{stype}_setup.png"))
        ws.run()
        wait(app, lambda: ws.results_panel is not None or any(m[0] == "warning" for m in msgs), 900)
        if ws.results_panel is None:
            print("RUN FAILED", msgs)
            return 1
        status, names, rows, worst = ws.verdict
        print(stype, "verdict:", status, names, f"worst {worst * 100:.3g} %")
        for k, vals, spread in rows[:4]:
            print("   ", k, [f"{v:.6g}" for v in vals])
        QApplication.processEvents()
        w.grab().save(os.path.join(OUT, f"02_{stype}_results.png"))
        rp = ws.results_panel
        if rp.field.count() > 1:
            rp.field.setCurrentIndex(1)
            QApplication.processEvents()
            w.grab().save(os.path.join(OUT, f"03_{stype}_results_b.png"))
        if status != "verified":
            print("NOT VERIFIED")
            return 1
    print("messages:", msgs)
    print("GUI SMOKE OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
