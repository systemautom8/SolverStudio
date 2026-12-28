"""GUI smoke: Design Study (P2) through the real window.

D1 Study menu has 'Design Study'; the study's right-click menu too; the dialog lists the study's parameters
D2 sweep the end force 100, 200 N of a box cantilever: two rows, both VERIFIED, displacement doubles, a curve per
   solver on the chart, CSV saved
D3 find mode on a shell strip: the thickness for a 1 mm tip deflection under 1 N, within 0.5 % of the exact value,
   'Found' in the summary
D4 the dialog refuses to run a study with issues (no fixture), naming the issue
review 2026-12-24: while it runs the study counts as running, the dialog's set-up is locked, Design Study shows the same
dialog, and closing it asks (No keeps it running); the table and chart keep the run's parameter name; a CSV that
cannot be written says so; an empty value list says so
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QFileDialog  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_sweep")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    from solverstudio.gui import main as gm, structural_ws as sw, sweep_gui
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    csv_path = os.path.join(OUT, "d2.csv")
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (csv_path, "CSV"))
    import traceback

    def hook(t, v, tb):
        crashes.append(f"{t.__name__}: {v}")
        traceback.print_exception(t, v, tb)
    sys.excepthook = hook
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(sec=0.2):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.02)

    def wait_tess(ws):
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 300:
            pump(0.1)

    def faces(ws):
        T = ws.tess
        fc = {f: T.nodes[T.face_tris([f])].reshape(-1, 3).mean(0) for f in T.faces}
        return lambda p: min(fc, key=lambda f: np.linalg.norm(fc[f] - np.asarray(p, float)))

    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    mat = materials.Material("Steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    st = sm.StructStudy(name="Cantilever", type="static", material=mat, mesh_size=3.0)
    ws = sw.StructuralWorkspace(st, {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100},
                                     "scale_to_mm": 1.0}, os.path.join(OUT, "box"))
    w._add(ws, st.name, "load")
    wait_tess(ws)
    near = faces(ws)
    st.fixtures = [sm.Fixture("fixed", [near([0, 0, 0])])]
    st.loads = [sm.Load("force", [near([0, 0, 100])], 100.0, [1, 0, 0], "Force")]
    ws._changed()
    menu_texts = [a.text() for m in w.menuBar().findChildren(type(w.menuBar().actions()[0].menu()))
                  for a in m.actions()]
    root = ws.tree.topLevelItem(0)
    tm = ws.tree_menu_for(root)
    ctx = [a.text() for a in tm.actions()] if tm else []
    w.design_study()
    pump(0.5)
    d = getattr(ws, "_design", None)
    keys = [d.param.itemData(i) for i in range(d.param.count())] if d else []
    check("D1 menus and parameter list", any("Design Study" in t for t in menu_texts) and "Design Study..." in ctx
          and d is not None and "load:0" in keys and "geometry:dims:z" in keys, f"{keys}")
    d.param.setCurrentIndex(d.param.findData("load:0"))
    d.list.setText("100, 200")
    d.run()
    running_seen = ws.is_running() and w._running(ws)
    locked = not d.param.isEnabled() and not d.list.isEnabled() and not d.run_b.isEnabled()
    same = ws.design_study() is d
    d.close()                                   # asks; the test answers "not Yes": it stays open and running
    pump(0.2)
    kept = d.isVisible() and d.guard is not None and d.guard.running
    t0 = time.time()
    while d.guard is not None and d.guard.running and time.time() - t0 < 900:
        pump(0.3)
    check("review: running counts as the study running; set-up locked; one dialog; close asks first",
          running_seen and locked and same and kept and d.param.isEnabled() and not ws.is_running(),
          f"running {running_seen}, locked {locked}, same {same}, kept {kept}")
    rows = d.rows
    u = [sum(r["outputs"]["max displacement (mm)"].values()) / len(r["outputs"]["max displacement (mm)"])
         for r in rows] if len(rows) == 2 and all(not r["error"] for r in rows) else []
    lines = len(d.fig.axes[0].lines) if d.fig.axes else 0
    d.save_csv()
    check("D2 force sweep: 2 rows VERIFIED, doubles, curves, CSV",
          len(u) == 2 and all(r["verdict"] == "verified" for r in rows) and abs(u[1] / u[0] - 2) < 1e-6
          and lines >= 2 and os.path.exists(csv_path) and d.table.rowCount() == 2,
          f"{u}, {[r['verdict'] for r in rows]}, {lines} curves; '{d.summary.text()[:120]}'")
    head0 = d.table.horizontalHeaderItem(0).text()
    d.param.setCurrentIndex(d.param.findData("geometry:dims:z"))
    d.fill()
    keeps = d.table.horizontalHeaderItem(0).text() == head0 and "Force" in head0
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (OUT, "CSV"))        # a folder: cannot be written
    n0 = len(msgs)
    bad_csv = d.save_csv()
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (csv_path, "CSV"))
    said_csv = " ".join(m[1] for m in msgs[n0:])
    d.list.setText(",")
    n1 = len(msgs)
    d.run()
    said_empty = " ".join(m[1] for m in msgs[n1:])
    check("review: the run's parameter name stays; a CSV that cannot be written says so; an empty list says so",
          keeps and bad_csv is None and "could not be written" in said_csv and "Give the values" in said_empty
          and not d.guard.running and sweep_gui.VERDICT.get("unconverged") == "NOT CONVERGED",
          f"header '{head0}', csv '{said_csv[:80]}', empty '{said_empty[:60]}'")
    d.close()
    mat0 = materials.Material("Steel nu 0", 7850, 210.0, 0.0, 0, 0, 0).to_dict()
    sts = sm.StructStudy(name="Strip", type="shell", material=mat0, mesh_size=2.0)
    ws2 = sw.StructuralWorkspace(sts, {"kind": "box", "path": "", "dims": {"x": 200, "y": 20, "z": 2},
                                       "scale_to_mm": 1.0}, os.path.join(OUT, "strip"))
    w._add(ws2, sts.name, "material")
    wait_tess(ws2)
    near2 = faces(ws2)
    sts.shell = {"kind": "shell", "faces": [near2([0, 0, 2])], "t": 2.0, "ref": "surface", "analysis": "static"}
    sts.fixtures = [sm.Fixture("fixed", [near2([-100, 0, 1])])]
    sts.loads = [sm.Load("force", [near2([100, 0, 1])], 1.0, [0, 0, -1], "F")]
    ws2._changed()
    ws2.design_study()
    pump(0.5)
    d2 = ws2._design
    d2.param.setCurrentIndex(d2.param.findData("shell:t"))
    d2.mode_find.setChecked(True)
    d2.lo.setValue(1.0)
    d2.hi.setValue(4.0)
    d2.output.setCurrentText("max displacement (mm)")
    d2.target.setValue(1.0)
    d2.run()
    t0 = time.time()
    while d2.guard is not None and d2.guard.running and time.time() - t0 < 1800:
        pump(0.3)
    tstar = (200.0 ** 3 / (3 * 210000.0 * 20 / 12 * 1.0)) ** (1 / 3)
    import re
    m = re.search(r"= ([0-9.]+) for", d2.summary.text())
    found = float(m.group(1)) if m else float("nan")
    check("D3 find the thickness for 1 mm", d2.summary.text().startswith("Found") and abs(found / tstar - 1) < 0.005,
          f"{found} vs {tstar:.5f}: '{d2.summary.text()[:160]}'")
    d2.close()
    st.fixtures = []
    ws._changed()
    n0 = len(msgs)
    ws.design_study()
    pump(0.3)
    ws._design.run()
    pump(0.3)
    said = " ".join(x[1] for x in msgs[n0:])
    check("D4 refused with the issue named", "fix" in said.lower() and (ws._design.guard is None), said[:150])
    ws._design.close()
    check("no crashes", not crashes, "; ".join(crashes)[:300])
    for x in (ws, ws2):
        x.dirty = False
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
