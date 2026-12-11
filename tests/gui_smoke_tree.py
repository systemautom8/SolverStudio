"""GUI smoke: the study tree works by clicks, as SOLIDWORKS Simulation's (request 2026-12-09: "the menu on the side
needs to have parameters that are adjustable through clicks just like solidworks's feature tree").
  T1 right-click Fixtures: the fixture types of the study type; picking one opens its panel with that type; OK adds it
  T2 one click on a fixture shows its faces in the 3-D view
  T3 right-click a load folder: its load types; a force added shows its value, unit and faces in the tree
  T4 right-click a fixture / load: Edit Definition opens it, Delete removes it from the study and the tree
  T5 Mesh and Solvers items open their panels (double-click and right-click)
  T6 right-click the study: Rename renames the study and its tab; Run is offered
  T7 a parametric study (magnetics): right-click an item: Edit / Reset to defaults; Rename renames its tab
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QMenu, QTreeWidgetItemIterator  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "_out", "gui_tree")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    import traceback

    def hook(t, v, tb):
        crashes.append(f"{t.__name__}: {v}")
        traceback.print_exception(t, v, tb)
    sys.excepthook = hook
    from solverstudio.gui import main as gm, structural_ws as sw
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(sec):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.02)

    def items(tree):
        out = []
        it = QTreeWidgetItemIterator(tree)
        while it.value():
            out.append(it.value())
            it += 1
        return out

    def find(tree, key):
        return next((i for i in items(tree) if (i.data(0, Qt.UserRole) or (None,))[0] == key), None)

    def right_click(ws, item):
        """The item's right-click menu, as {text: action} (the same menu the popup shows)."""
        m = ws.tree_menu_for(item)
        return {x.text(): x for x in m.actions() if x.text()} if m is not None else {}

    w = gm.MainWindow()
    w.resize(1400, 900)
    w.show()
    steel = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    st = sm.StructStudy(name="Bracket", type="static", material=steel)
    ws = sw.StructuralWorkspace(st, {"kind": "box", "dims": {"x": 50, "y": 20, "z": 10}}, os.path.join(OUT, "bracket"))
    ws.setWindowFlags(Qt.Widget)
    w._add(ws, "Bracket", "load")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 120:
        pump(0.2)
    f_end = ws.tess.find_face([-25, 0, 5])
    f_top = ws.tess.find_face([0, 0, 10])
    # ---- T1
    acts = right_click(ws, find(ws.tree, "fixtures"))
    want = {sm.FIXTURES[k] for k in ("fixed", "roller", "fix_x", "fix_y", "fix_z")}
    good = want <= set(acts)
    if good:
        acts[sm.FIXTURES["roller"]].trigger()
        pump(0.2)
        p = ws.panel
        good = isinstance(p, sw.FixturePanel) and p.kind.currentData() == "roller"
        p.faces.toggle(f_end)
        p._ok()
        pump(0.3)
    check("T1 Fixtures: right-click lists the types; the chosen one opens; OK adds it",
          good and len(st.fixtures) == 1 and st.fixtures[0].kind == "roller" and find(ws.tree, "fixture") is not None,
          f"menu {sorted(acts)}")
    # ---- T2
    ws._tree_click(find(ws.tree, "fixture"))
    pump(0.2)
    check("T2 a click on the fixture shows its faces", ws.viewer.selected == {f_end}, str(ws.viewer.selected))
    # ---- T3
    acts = right_click(ws, find(ws.tree, "loads"))
    good = set(sm.LOADS.values()) <= set(acts)
    if good:
        acts[sm.LOADS["force"]].trigger()
        pump(0.2)
        p = ws.panel
        p.faces.toggle(f_top)
        p._ok()
        pump(0.3)
    li = find(ws.tree, "load")
    check("T3 Loads: right-click lists the load types; the force shows value, unit and faces",
          good and len(st.loads) == 1 and li is not None and li.text(0).startswith("Force (100 N, 1 faces)"), li.text(0) if li else "")
    # ---- T4
    acts = right_click(ws, find(ws.tree, "load"))
    acts["Edit Definition..."].trigger()
    pump(0.2)
    opened = isinstance(ws.panel, sw.LoadPanel)
    ws.panel.done.emit(False)
    pump(0.2)
    acts = right_click(ws, find(ws.tree, "fixture"))
    acts["Delete"].trigger()
    pump(0.3)
    check("T4 Edit Definition opens the load; Delete removes the fixture from the study and the tree",
          opened and not st.fixtures and find(ws.tree, "fixture") is None)
    # ---- T5
    ws._edit_item(find(ws.tree, "mesh"))
    pump(0.2)
    mesh_ok = isinstance(ws.panel, sw.MeshPanel)
    ws.panel.done.emit(False)
    acts = right_click(ws, find(ws.tree, "solvers"))
    acts["Choose Solvers..."].trigger()
    pump(0.2)
    solv_ok = isinstance(ws.panel, sw.SolverPanel)
    ws.panel.done.emit(False)
    pump(0.2)
    check("T5 Mesh (double-click) and Solvers (right-click) open their panels", mesh_ok and solv_ok)
    # ---- T6
    acts = right_click(ws, find(ws.tree, "study"))
    run_offered = "Run" in acts
    ws.rename("Bracket rev B")
    pump(0.2)
    check("T6 the study's menu offers Run; Rename renames the study and its tab",
          run_offered and st.name == "Bracket rev B" and w.tabs.tabText(w.tabs.indexOf(ws)) == "Bracket rev B"
          and find(ws.tree, "study").text(0).startswith("Bracket rev B"), w.tabs.tabText(w.tabs.indexOf(ws)))
    w.grab().save(os.path.join(OUT, "t6_tree.png"))
    # ---- T7 parametric study
    pws = w._new_param("magnetics")
    pump(0.5)
    coil = next(i for i in items(pws.tree) if i.data(0, Qt.UserRole) == ("group", "coil"))
    acts = right_click(pws, coil)
    pws.p["r2_mm"] = 40.0
    pws._changed()
    acts = right_click(pws, next(i for i in items(pws.tree) if i.data(0, Qt.UserRole) == ("group", "coil")))
    acts["Reset to defaults"].trigger()
    pump(0.2)
    reset_ok = pws.p["r2_mm"] == pws.spec.defaults()["r2_mm"]
    acts2 = right_click(pws, next(i for i in items(pws.tree) if i.data(0, Qt.UserRole) == ("root", None)))
    pws.rename("Lifting magnet")
    pump(0.2)
    check("T7 parametric study: Edit / Reset to defaults on an item; Rename renames the tab",
          "Edit..." in acts and reset_ok and "Rename..." in acts2 and
          w.tabs.tabText(w.tabs.indexOf(pws)) == "Lifting magnet", f"{sorted(acts)} / {sorted(acts2)}")
    check("no warnings", not [m for m in msgs if m[0] in ("warning", "critical")], str(msgs)[:300])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
