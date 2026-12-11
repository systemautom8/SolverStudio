"""GUI smoke: mesh convergence check from the Results panel - cantilever 10 x 10 x 100 mm, 100 N tip load, static.
Run, press the check (worker-thread path, dialog captured), table contents, verdict text, and the report section."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm, convergence as cv  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_convergence")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    shown = []
    sw.ConvergenceDialog.exec = lambda self: shown.append(self)
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    st = sm.StructStudy(name="Convergence", type="static", mesh_size=5.0,
                        material=materials.Material("steel", 7850, 200.0, 0.3, 250.0, 400.0, 0.2).to_dict())
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "beam"))
    w._add(ws, st.name, "load")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    f = ws.tess.find_face
    st.fixtures.append(sm.Fixture("fixed", [f([5, 5, 0])]))
    st.loads.append(sm.Load("force", [f([5, 5, 100])], 100.0, [1, 0, 0]))
    ws._changed()
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and not any(m[0] == "warning" for m in msgs) and time.time() - t0 < 900:
        app.processEvents()
        time.sleep(0.05)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        os._exit(1)
    rp = ws.results_panel
    size_ok = abs(rp.base_size() - 5.0) < 1e-12 and ws.convergence is None
    rp.convergence_check()                               # the real button path: worker thread + dialog
    t0 = time.time()
    while not shown and not any(m[0] == "warning" for m in msgs) and time.time() - t0 < 900:
        app.processEvents()
        time.sleep(0.05)
    if not shown:
        print("CHECK FAILED", msgs)
        os._exit(1)
    res, dlg = ws.convergence, shown[0]
    tbl = dlg.table
    disp = next(i for i in range(tbl.rowCount()) if tbl.item(i, 0).text() == "max displacement (mm)")
    vm = next(i for i in range(tbl.rowCount()) if "von Mises" in tbl.item(i, 0).text())
    cells = [tbl.item(disp, c).text() for c in range(tbl.columnCount())]
    status, text = cv.summary(res)
    d_row = next(x for x in res["rows"] if x[0] == "max displacement (mm)")
    v_row = next(x for x in res["rows"] if "von Mises" in x[0])
    rep = rp.export_report(os.path.join(OUT, "convergence_report.pdf"))
    html = open(os.path.splitext(rep)[0] + ".html", encoding="utf-8").read() if rep else ""
    ok = (size_ok and len(res["sizes"]) == 3 and abs(res["sizes"][1] - 5 / 1.5) < 1e-9 and res["cells"][0] < res["cells"][1] < res["cells"][2]
          and abs(d_row[1][-1] - 0.2005) < 0.002 and d_row[2]["gci"] < 0.02            # displacement converged
          and v_row[2]["gci"] > 0.02 and status == "check" and "von Mises" in text     # peak stress at the clamp is not
          and tbl.columnCount() == 7 and cells[6] != "" and tbl.item(vm, 5).text().startswith("±")
          and "Mesh convergence check" in html and "Est. error, finest mesh" in html
          and not any(m[0] in ("warning", "critical") for m in msgs))
    print(f"sizes {[round(s, 3) for s in res['sizes']]} cells {res['cells']} solver {res['solver']} ({res['seconds']:.0f} s)")
    print(f"table row: {cells}")
    print(f"displacement band {d_row[2]['gci'] * 100:.2f} %, peak stress band {v_row[2]['gci'] * 100:.0f} % ({v_row[2]['kind']}) -> "
          f"'{status}': {text[:150]}...")
    print(f"report section {'present' if 'Mesh convergence check' in html else 'MISSING'}; messages "
          f"{[m for m in msgs if m[0] != 'information']}  {'PASS' if ok else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
