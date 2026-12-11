"""GUI smoke: electric (DC resistance) study and the thermal-conductivity panel through the real window."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_electric")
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
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, a[2] if len(a) > 2 else a)),
                                                                          QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.resize(1600, 960)
    w.show()
    ok = True
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    # --- electric
    st = sm.StructStudy(name="Bus bar", type="electric", material=materials.get("AISI 1020 Steel, hot rolled").to_dict())
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "el"))
    w._add(ws, st.name, "settings")
    wait(app, lambda: ws.tess is not None, 300)
    p = sw.ConductionPanel(ws)
    p.sig.setValue(5.8e7)
    p.apply()
    a, b = ws.tess.find_face([0, 0, 0]), ws.tess.find_face([0, 0, 100])
    st.loads += [sm.Load("voltage", [a], 0.0), sm.Load("voltage", [b], 1.0)]
    ws._changed()
    issues, names = ws.preflight()
    print("electric preflight", issues, names)
    ws.run()
    wait(app, lambda: ws.results_panel is not None or any(m[0] == "warning" for m in msgs), 900)
    status, names, rows, worst = ws.verdict
    R = [r for r in rows if r[0] == "resistance (ohm)"][0]
    good = status == "verified" and all(abs(v - 1.72414e-5) / 1.72414e-5 < 0.005 for v in R[1])
    ok &= good
    print("electric verdict", status, "R", R[1], "PASS" if good else "FAIL")
    fields = [ws.results_panel.field.itemText(i) for i in range(ws.results_panel.field.count())]
    print("result fields", fields)
    ok &= fields == ["Electric potential [V]"]
    w.grab().save(os.path.join(OUT, "electric_results.png"))
    # --- thermal: conductivity panel + material k
    st2 = sm.StructStudy(name="Fin", type="thermal", material=materials.get("AISI 1020 Steel, hot rolled").to_dict())
    ws2 = sw.StructuralWorkspace(st2, geo, os.path.join(OUT, "th"))
    w._add(ws2, st2.name, "settings")
    wait(app, lambda: ws2.tess is not None, 300)
    p2 = sw.ConductionPanel(ws2)
    p2.k.setValue(200.0)
    p2.apply()
    a, b = ws2.tess.find_face([0, 0, 0]), ws2.tess.find_face([0, 0, 100])
    st2.loads += [sm.Load("temperature", [a], 100.0), sm.Load("temperature", [b], 0.0)]
    ws2._changed()
    ws2.run()
    wait(app, lambda: ws2.results_panel is not None or any(m[0] == "warning" for m in msgs), 900)
    status, names, rows, worst = ws2.verdict
    Q = [r for r in rows if r[0] == "heat flow (W)"][0]
    exact = 200.0 * 1e-4 * 100 / 0.1          # k A dT / L = 20 W
    good = status == "verified" and all(abs(v - exact) / exact < 0.005 for v in Q[1])
    ok &= good
    print("thermal k=200 heat flow", Q[1], "exact", exact, "PASS" if good else "FAIL")
    print("messages", msgs)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
