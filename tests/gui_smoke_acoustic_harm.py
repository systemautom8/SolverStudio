"""GUI smoke: driven acoustic study through the real window (duct, piston, anechoic end, sweep)."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_acoustic_harm")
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
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 20, "z": 500}, "scale_to_mm": 1.0}
    st = sm.StructStudy(name="Duct", type="acoustic_harm", material=materials.get("AISI 1020 Steel, hot rolled").to_dict())
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "duct"))
    w._add(ws, st.name, "velocity")
    wait(app, lambda: ws.tess is not None, 300)
    p = sw.AcousticPanel(ws)
    p.f0.setValue(100)
    p.f1.setValue(1100)
    p.n.setValue(3)
    for wdg, v in zip(p.pr, (0, 0, 250)):
        wdg.setValue(v)
    p.apply()
    fp = sw.FixturePanel(ws)
    kinds = [fp.kind.itemData(i) for i in range(fp.kind.count())]
    print("fixture kinds offered", kinds)
    a, b = ws.tess.find_face([0, 0, 0]), ws.tess.find_face([0, 0, 500])
    st.fixtures.append(sm.Fixture("absorbing", [b]))
    st.loads.append(sm.Load("velocity", [a], 0.001))
    ws._changed()
    print("preflight", ws.preflight())
    ws.run()
    wait(app, lambda: ws.results_panel is not None or any(m[0] == "warning" for m in msgs), 900)
    status, names, rows, worst = ws.verdict
    vals = [v for r in rows for v in r[1]]
    good = status == "verified" and all(abs(v - 0.41297) / 0.41297 < 0.01 for v in vals) and len(vals) == 6
    fields = [ws.results_panel.field.itemText(i) for i in range(ws.results_panel.field.count())]
    print("verdict", status, "values", [round(v, 5) for v in vals])
    print("fields", fields)
    ws.results_panel.field.setCurrentIndex(1)
    app.processEvents()
    w.grab().save(os.path.join(OUT, "results.png"))
    good &= kinds == ["open", "absorbing"] and len(fields) == 3
    print("messages", msgs)
    print("ALL PASS" if good else "SOME FAIL")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
