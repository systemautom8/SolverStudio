"""GUI smoke test for the DEM workspace: box hopper with an outlet face, both engines, verdict, animation."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, dem_ws as dw  # noqa: E402
from solverstudio.modules.dem import model as dm  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_dem")


def wait(app, cond, timeout=1800):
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
    rho, E, nu, e, mu = dm.MATERIALS["Glass beads"]
    st = dm.DemStudy(name="Box settle", geometry={"kind": "box", "path": "", "dims": {"x": 30, "y": 30, "z": 60},
                                                  "scale_to_mm": 1.0},
                     count=400, diameter_mm=3.0, density=rho, young=E, poisson=nu, restitution=0.6, friction=0.5,
                     end_time=0.5, frames=30)
    ws = dw.DemWorkspace(st, OUT)
    ws.setWindowFlags(Qt.Widget)
    w._add(ws, st.name, "body")
    wait(app, lambda: ws.tess is not None, 300)
    ws.run()
    wait(app, lambda: ws.results_panel is not None or any(m[0] == "warning" for m in msgs), 1800)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        return 1
    status, names, rows = ws.verdict
    print("verdict", status, names)
    for k, vals, spread, tol in rows:
        print("  ", k, [f"{v:.5g}" for v in vals], f"spread {spread * 100:.2g} %" if spread is not None else "")
    rp = ws.results_panel
    for k in (0, rp.slider.maximum() // 2, rp.slider.maximum()):
        rp.slider.setValue(k)
        app.processEvents()
        w.grab().save(os.path.join(OUT, f"frame_{k:03d}.png"))
    print("GUI DEM SMOKE", "OK" if status == "verified" else "NOT VERIFIED")
    return 0 if status == "verified" else 1


if __name__ == "__main__":
    sys.exit(main())
