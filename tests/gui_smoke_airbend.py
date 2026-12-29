"""GUI smoke: air bending in a V-die (P4a) through the real window.

A1 Manufacturing study, Process panel: Air bending is offered; applying it makes the part the sheet (box 2L x width x
   t) and the tree says Fixtures / Loads are not used
A2 a 0.8 mm stroke (DC04-like hardening, friction 0.1): CalculiX and OpenRadioss both run, the verdict is VERIFIED,
   the results text gives both angles and the force, the punch force graph has a curve per solver, the bent sheet
   draws (released shape); OpenRadioss's result carries its static check (how much the sheet still vibrates)
A3 a die opening too small for the radii is refused by the panel with the reason
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_airbend")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    from solverstudio.gui import main as gm, structural_ws as sw, mfg_gui
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a))),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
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

    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    mat = materials.Material("DC04-like steel", 7850, 210.0, 0.3, 153, 300, 0).to_dict()
    st = sm.StructStudy(name="Air bend", type="manufacturing", material=mat)
    ws = sw.StructuralWorkspace(st, {"kind": "box", "path": "", "dims": {"x": 60, "y": 35, "z": 0.8},
                                     "scale_to_mm": 1.0}, os.path.join(OUT, "ws"))
    w._add(ws, st.name, "graph")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        pump(0.1)
    p = mfg_gui.ProcessPanel(ws)
    ws.show_panel(p)
    offered = p.proc.findData("airbend") >= 0
    p.proc.setCurrentIndex(p.proc.findData("airbend"))
    pump(0.2)
    p.ab["stroke"].setValue(0.8)
    p.apply()
    ws._panel_done(True)
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        pump(0.1)
    tree_txt = []
    it = ws.tree.topLevelItem(0)
    for i in range(it.childCount()):
        tree_txt.append(it.child(i).text(0))
    check("A1 Air bending offered, the part becomes the sheet", offered and ws.geometry["dims"] == {"x": 60.0, "y": 35.0,
                                                                                                   "z": 0.8}
          and (st.mfg or {}).get("process") == "airbend", f"{ws.geometry['dims']}; tree {tree_txt[:4]}")
    n0 = len(msgs)
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and time.time() - t0 < 3600 and not any(m[0] in ("warning", "critical")
                                                                          for m in msgs[n0:]):
        pump(0.5)
    rp = ws.results_panel
    if rp is None:
        check("A2 run", False, f"no results: {msgs[-3:]}")
    else:
        status, names, rows, worst = ws.verdict
        txt = mfg_gui.text(ws)
        cv = mfg_gui.curves(ws)
        rp.field.setCurrentIndex(rp.field.findData("ab_u"))
        rp.redraw()
        pump(0.5)
        check("A2 both solvers VERIFIED, text, force graph, the bent sheet", status == "verified" and len(names) == 2
              and "after release" in txt and cv and len(cv[0][2]) == 2 and rp.field.findData("ab_u") >= 0,
              f"{status} {names}; rows {[(k, [round(v, 2) for v in vals if v is not None]) for k, vals, _s in rows]}")
        said = [n for r in ws.results if r.solver.startswith("OpenRadioss") for n in (r.notes or [])]
        check("A2 OpenRadioss's static check is in the results", any("static check" in n for n in said),
              "; ".join(said))
    ws.close_results()
    p = mfg_gui.ProcessPanel(ws)
    ws.show_panel(p)
    p.proc.setCurrentIndex(p.proc.findData("airbend"))
    p.ab["W"].setValue(6.0)
    try:
        p.apply()
        refused = ""
    except ValueError as e:
        refused = str(e)
    ws.close_panel()
    check("A3 a too small die opening refused", "die opening is too small" in refused, refused[:120])
    check("no crashes", not crashes, "; ".join(crashes)[:300])
    ws.dirty = False
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
