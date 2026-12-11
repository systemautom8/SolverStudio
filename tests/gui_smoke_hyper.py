"""GUI smoke: rubber-like (hyperelastic) material through the real workspace.
Nonlinear panel: model list, constants, small-strain read-out, the metal controls switch off, bad constants are
refused; neo-Hookean bar stretched by a 1.0 MPa nominal stress (bench_hyper H1: end displacement 18.8915 mm) on
CalculiX and FEniCSx, verdict, stress plot, report; switching the model off restores the metal settings."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_hyper")
os.makedirs(OUT, exist_ok=True)


def main():
    import numpy as np
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    st = sm.StructStudy(name="Rubber bar", type="nonlinear",
                        material=materials.Material("bench rubber", 1100, 0.003, 0.49, 0, 0, 0).to_dict())
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 40}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "bar"))
    w._add(ws, st.name, "contact")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}")

    p = sw.NonlinearPanel(ws)
    check("off by default", p.hmodel.currentData() == "" and p.plastic.isEnabled() and not p.c10.isEnabled())
    # defaults reproduce the material: E 3 MPa, nu 0.49 -> mu 1.00671, C10 0.503356
    check("defaults from the material", abs(p.c10.value() - 3.0 / (4 * 1.49)) < 1e-5 and abs(p.d1.value() - 6 * 0.02 / 3.0) < 1e-6,
          f"C10 {p.c10.value():.5f}, D1 {p.d1.value():.5f}")
    p.hmodel.setCurrentIndex(p.hmodel.findData("neo_hookean"))
    app.processEvents()
    check("metal controls off", not p.plastic.isEnabled() and not p.nlgeom.isEnabled() and p.c10.isEnabled()
          and not p.c01.isEnabled())
    p.c10.setValue(0.0)
    refused = False
    try:
        p.apply()
    except ValueError:
        refused = True
    check("bad constants refused", refused and "positive" in p.hinfo.text())
    p.c10.setValue(0.5)
    p.d1.setValue(0.04)
    app.processEvents()
    check("small-strain read-out", "shear modulus 1 MPa" in p.hinfo.text() and "bulk modulus 50 MPa" in p.hinfo.text(),
          p.hinfo.text()[26:140])
    p.d1.setValue(0.0001)
    app.processEvents()
    check("incompressibility warning", "Nearly incompressible" in p.hinfo.text())
    p.d1.setValue(0.04)
    p.inc.setValue(20)
    p.apply()
    check("study set", st.hyper == {"model": "neo_hookean", "C10": 0.5, "C01": 0.0, "D1": 0.04} and st.nlgeom
          and not st.plastic)
    f = ws.tess.find_face
    st.fixtures += [sm.Fixture("fix_z", [f([0, 0, 0])]), sm.Fixture("fix_x", [f([-5, 0, 20])]),
                    sm.Fixture("fix_y", [f([0, -5, 20])])]
    st.loads += [sm.Load("force", [f([0, 0, 40])], 100.0, [0, 0, 1])]
    ws._changed()
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and not any(m[0] == "warning" for m in msgs) and time.time() - t0 < 1500:
        app.processEvents()
        time.sleep(0.05)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    check("verdict", status == "verified" and len(names) == 2 and not any("Kratos" in n for n in names),
          f"{status} on {names}, largest difference {worst * 100:.3f} %")
    d = [v for k, vals, sp in rows if k == "max displacement (mm)" for v in vals]
    ref = float(np.sqrt(18.8915 ** 2 + 2 * 1.7186 ** 2))          # far corner: axial + both lateral contractions
    check("displacement", all(abs(v - ref) / ref < 0.01 for v in d), f"{[round(v, 4) for v in d]} mm (reference {ref:.4f})")
    rp = ws.results_panel
    for i in range(rp.field.count()):
        rp.field.setCurrentIndex(i)
        app.processEvents()
    vm = [float(np.median(r.vm)) for r in ws.results if r.vm is not None]
    check("true stress", len(vm) == 2 and all(abs(v - 1.45811) / 1.45811 < 0.01 for v in vm), f"{[round(v, 4) for v in vm]} MPa")
    rep = rp.export_report(os.path.join(OUT, "rubber_report.pdf"))
    htm = os.path.join(OUT, "rubber_report.html")
    txt = open(htm, encoding="utf-8", errors="replace").read() if os.path.exists(htm) else ""
    check("report", bool(rep) and "Neo-Hookean" in txt and "C10 0.5 MPa" in txt)
    ws.close_results()
    p = sw.NonlinearPanel(ws)
    check("panel reopens with the model", p.hmodel.currentData() == "neo_hookean" and abs(p.c10.value() - 0.5) < 1e-9)
    p.hmodel.setCurrentIndex(0)
    app.processEvents()
    p.plastic.setChecked(False)
    p.apply()
    check("switching off", st.hyper == {} and not st.plastic)
    check("no warnings", not [m for m in msgs if m[0] != "information"], str(msgs)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
