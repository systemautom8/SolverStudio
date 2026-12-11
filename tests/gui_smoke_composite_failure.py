"""GUI smoke: composite first-failure check through the real workspace.
Composite panel: strengths group (incomplete strengths refused, all-zero = check off), criterion; static bar with
the fibres along a 300 MPa tension (bench_composite_failure CF5: strength ratio 5.0); verdict with the strength-ratio
row, failure-index plot, report. Test strengths are made-up round numbers, not material data."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_composite_failure")
os.makedirs(OUT, exist_ok=True)
STR = dict(Xt=1500.0, Xc=1200.0, Yt=50.0, Yc=200.0, S12=70.0, S23=40.0)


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
    st = sm.StructStudy(name="CFRP bar", type="static",
                        material=materials.Material("carrier", 1600, 135.0, 0.3, 0, 0, 0).to_dict())
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "bar"))
    w._add(ws, st.name, "material")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}")

    p = sw.CompositePanel(ws)
    p.on.setChecked(True)
    check("strengths start empty", all(wd.value() == 0 for wd in p.sw.values()))
    p.apply()
    check("no strengths = check off", st.ortho and "Xt" not in st.ortho and st.ortho["dir1"] == [0, 0, 1])
    p = sw.CompositePanel(ws)
    p.sw["Xt"].setValue(1500.0)
    refused = False
    try:
        p.apply()
    except ValueError as e:
        refused = "enter all" in str(e)
    check("incomplete strengths refused", refused)
    for k, v in STR.items():
        p.sw[k].setValue(v)
    p.crit.setCurrentIndex(p.crit.findData("tsai_wu"))
    p.apply()
    check("strengths stored", all(st.ortho.get(k) == v for k, v in STR.items()) and st.ortho["criterion"] == "tsai_wu")
    f = ws.tess.find_face
    st.fixtures += [sm.Fixture("fix_z", [f([0, 0, 0])]), sm.Fixture("fix_x", [f([-5, 0, 50])]),
                    sm.Fixture("fix_y", [f([0, -5, 50])])]
    st.loads += [sm.Load("force", [f([0, 0, 100])], 30000.0, [0, 0, 1])]
    ws._changed()
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and not any(m[0] == "warning" for m in msgs) and time.time() - t0 < 900:
        app.processEvents()
        time.sleep(0.05)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    check("verdict", status == "verified" and len(names) >= 2, f"{status} on {len(names)} solvers")
    sr = [v for k, vals, sp in rows if "strength ratio" in k for v in vals if v is not None]
    check("strength ratio row", len(sr) == len(names) and all(abs(v - 5.0) < 0.01 for v in sr), f"{[round(v, 4) for v in sr]} (5.0)")
    rp = ws.results_panel
    labels = [rp.field.itemText(i) for i in range(rp.field.count())]
    check("failure index plot offered", any("Composite failure index (Tsai-Wu)" in s for s in labels), str(labels))
    for i in range(rp.field.count()):
        rp.field.setCurrentIndex(i)
        app.processEvents()
    fi = ws.results[0].fidx
    check("failure index field", fi is not None and abs(float(np.max(fi)) - 0.2) < 1e-3, f"max {float(np.max(fi)):.5f} (0.2)")
    rep = rp.export_report(os.path.join(OUT, "cfrp_report.pdf"))
    htm = os.path.join(OUT, "cfrp_report.html")
    txt = open(htm, encoding="utf-8", errors="replace").read() if os.path.exists(htm) else ""
    check("report", bool(rep) and "strength ratio" in txt and "Tsai-Wu" in txt)
    # maximum-stress criterion on the same result: 1500 / 300 = 5 as well; switching it must not need a new run
    from solverstudio.modules.structural import composite_failure as cf
    o2 = dict(st.ortho, criterion="max_stress")
    R2 = 1 / float(cf.failure_index(ws.mesh.nodes, ws.mesh.tets, ws.results[0].disp, o2).max())
    check("maximum stress criterion", abs(R2 - 5.0) < 0.01, f"{R2:.4f}")
    check("no warnings", not [m for m in msgs if m[0] != "information"], str(msgs)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
