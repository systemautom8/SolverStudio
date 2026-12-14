"""GUI smoke (plan item B4): plasticity together with large deflection through the real workspace.
Nonlinear panel: elastic-plastic + large deflection set and applied, the solver list for the combination is CalculiX and
FEniCSx (Kratos excluded), the panel note names both; run the bar stretched past yield (bench_nl_plastic_large P1
material, 10 x 10 x 40 mm, dead force F) to its verdict on both solvers; the end displacement and the true stress are
checked against the exact logarithmic-strain answer; plastic strain field, report."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm, solvers  # noqa: E402
from solverstudio.core import materials  # noqa: E402
from bench_nl_plastic_large import p1_exact, FORCE_GUI, INC_GUI  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_nl_plastic_large")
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
    st = sm.StructStudy(name="Plastic bar, large stretch", type="nonlinear",
                        material=materials.Material("bench steel", 7850, 200.0, 0.3, 250, 400, 0.1).to_dict())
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
    note = " ".join(lb.text() for lb in p.findChildren(sw.QLabel))
    check("panel note names both solvers", "deflection - CalculiX, FEniCSx" in note and "logarithmic" in note)
    p.plastic.setChecked(True)
    p.nlgeom.setChecked(True)
    p.sy.setValue(250.0)
    p.et.setValue(2000.0)
    p.inc.setValue(INC_GUI)
    p.apply()
    check("study set", st.plastic and st.nlgeom and not st.hyper and st.yield_mpa == 250.0 and st.tangent_mpa == 2000.0
          and st.increments == INC_GUI)
    f = ws.tess.find_face
    st.fixtures += [sm.Fixture("fix_z", [f([0, 0, 0])]), sm.Fixture("fix_x", [f([-5, 0, 20])]),
                    sm.Fixture("fix_y", [f([0, -5, 20])])]
    st.loads += [sm.Load("force", [f([0, 0, 40])], FORCE_GUI, [0, 0, 1])]
    avail = solvers.available_for(st)
    check("solvers for the combination", "CalculiX" in avail and "FEniCSx" in avail and "Kratos" not in avail, str(avail))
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
    check("verdict", status == "verified" and {n.split()[0] for n in names} == {"CalculiX", "FEniCSx"},
          f"{status} on {names}, largest difference {worst * 100:.3f} %")
    tau, lam, a, sig = p1_exact(FORCE_GUI, 100.0, 200000.0, 0.3, 250.0, 200000.0 * 2000.0 / 198000.0)
    tip = ws.mesh.face_nodes([f([0, 0, 40])])
    d = {r.solver: float(r.disp[tip, 2].mean()) for r in ws.results}
    ref = 40 * (lam - 1)
    check("end displacement", all(abs(v - ref) / ref < 0.01 for v in d.values()),
          f"{ {k: round(v, 4) for k, v in d.items()} } mm (exact {ref:.4f})")
    vm = {r.solver: float(np.median(r.vm)) for r in ws.results}
    check("true stress", all(abs(v - sig) / sig < 0.01 for v in vm.values()),
          f"{ {k: round(v, 2) for k, v in vm.items()} } MPa (exact {sig:.2f})")
    rp = ws.results_panel
    fields = [rp.field.itemData(i) for i in range(rp.field.count())]
    check("plastic strain field", "nl_peeq" in fields, str(fields))
    for i in range(rp.field.count()):
        rp.field.setCurrentIndex(i)
        app.processEvents()
    pe = {r.solver: float(np.median(r.peeq)) for r in ws.results}
    check("plastic strain", all(abs(v - a) / a < 0.01 for v in pe.values()),
          f"{ {k: round(v, 5) for k, v in pe.items()} } (exact {a:.5f})")
    rep = rp.export_report(os.path.join(OUT, "report.pdf"))
    check("report", bool(rep))
    ws.close_results()
    p = sw.NonlinearPanel(ws)
    check("panel reopens", p.plastic.isChecked() and p.nlgeom.isChecked())
    check("no warnings", not [m for m in msgs if m[0] != "information"], str(msgs)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
