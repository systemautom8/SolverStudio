"""GUI smoke: contact study (two stacked blocks, different Poisson ratios) through the real window."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_contact")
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
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "dims": {"parts": [
        {"kind": "box", "p0": [-5, -5, 0], "size": [10, 10, 10]}, {"kind": "box", "p0": [-5, -5, 10], "size": [10, 10, 10]}]}}
    mat = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    st = sm.StructStudy(name="Stack", type="contact", material=mat, mesh_size=1.5)
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "stack"))
    w._add(ws, st.name, "contact")
    wait(app, lambda: ws.tess is not None, 300)
    t = ws.tess
    b1, b2 = sorted({int(b) for b in t.face_body[:, 1]})
    f = lambda p, b: t.find_face(p, body=b)
    issues0, _ = ws.preflight()
    print("preflight before setup:", issues0)
    # contact panel: same-part sets must be refused
    cp = sw.ContactPanel(ws)
    cp.faces.set_faces([f([0, 0, 10], b2)])
    cp._count()
    cp.which.setCurrentIndex(1)
    cp.faces.set_faces([f([0, 0, 20], b2)])
    try:
        cp.apply()
        refused = False
    except ValueError as e:
        refused = "different parts" in str(e)
    cp.faces.set_faces([f([0, 0, 10], b1)])
    cp.apply()
    print("same-part pair refused:", refused, "pairs:", st.contact_pairs)
    st.body_materials = {str(b2): dict(mat, nu=0.0)}
    st.fixtures += [sm.Fixture("fix_z", [f([0, 0, 0], b1)]), sm.Fixture("fix_x", [f([-5, 0, 5], b1), f([-5, 0, 15], b2)]),
                    sm.Fixture("fix_y", [f([0, -5, 5], b1), f([0, -5, 15], b2)])]
    st.loads.append(sm.Load("pressure", [f([0, 0, 20], b2)], 10.0))
    ws._changed()
    print("preflight:", ws.preflight())
    ws.run()
    wait(app, lambda: ws.results_panel is not None or any(m[0] == "warning" for m in msgs), 900)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        return 1
    status, names, rows, worst = ws.verdict
    print("verdict", status, names)
    for r in rows:
        print("  ", r[0], [f"{v:.6g}" for v in r[1]])
    fields = [ws.results_panel.field.itemText(i) for i in range(ws.results_panel.field.count())]
    print("fields", fields, "mesh quadratic:", ws.mesh.quadratic)
    w.grab().save(os.path.join(OUT, "results.png"))
    ok = status == "verified" and refused and not ws.mesh.quadratic and bool(issues0)
    print("messages", msgs)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
