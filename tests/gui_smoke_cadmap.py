"""GUI smoke: keeping loads and fixtures when the CAD file changes (P3), real windows.

K1 a static study on a STEP plate (fixed end, force on the other end): Replace CAD File with a longer plate with a hole
   -> a message lists the matched faces, the fixture and the force are on the new end faces, the run is VERIFIED
K2 Replace CAD File with a version whose loaded end face is cut away (and the part turned) -> NOT FOUND in the
   message; Run is refused naming the load
K3 the file changed on disk while the study was closed: opening the study (its saved fingerprint) remaps the faces
   by itself, with the message
K4 the menus: Study > Replace CAD File and the study's right-click entry
"""
import os
import shutil
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_cadmap")
os.makedirs(OUT, exist_ok=True)


def step(name, build):
    import gmsh
    p = os.path.join(OUT, name + ".step")
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add(name)
    build(gmsh.model.occ)
    gmsh.model.occ.synchronize()
    gmsh.write(p)
    gmsh.finalize()
    return p


def main():
    v1 = step("v1", lambda o: o.addBox(0, 0, 0, 200, 30, 10))

    def v2b(o):
        a = o.addBox(0, 0, 0, 240, 30, 10)
        c = o.addCylinder(120, 15, -1, 0, 0, 12, 5)
        o.cut([(3, a)], [(3, c)])
    v2 = step("v2", v2b)

    def v3b(o):
        a = o.addBox(0, 0, 0, 200, 30, 10)
        w = o.addBox(190, -1, -1, 20, 32, 12)
        o.cut([(3, a)], [(3, w)])
        o.rotate([(3, a)], 0, 0, 0, 0, 0, 1, 0.6)
    v3 = step("v3", v3b)
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    from solverstudio.gui import main as gm, structural_ws as sw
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

    def wait_tess(ws):
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 300:
            pump(0.1)

    def centre(ws, f):
        T = ws.tess
        return T.nodes[T.face_tris([f])].reshape(-1, 3).mean(0)

    def face_at(ws, p):
        T = ws.tess
        return min(T.faces, key=lambda f: np.linalg.norm(centre(ws, f) - np.asarray(p, float)))

    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    mat = materials.Material("Steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    path = os.path.join(OUT, "part.step")
    shutil.copy(v1, path)
    st = sm.StructStudy(name="Plate", type="static", material=mat, mesh_size=4.0)
    ws = sw.StructuralWorkspace(st, {"kind": "file", "path": path, "scale_to_mm": 1.0}, os.path.join(OUT, "ws"))
    w._add(ws, st.name, "load")
    wait_tess(ws)
    st.fixtures = [sm.Fixture("fixed", [face_at(ws, [0, 15, 5])], "Base")]
    st.loads = [sm.Load("force", [face_at(ws, [200, 15, 5])], 100.0, [0, 0, -1], "Tip")]
    ws._changed()
    root = ws.tree.topLevelItem(0)
    ctx = [a.text() for a in ws.tree_menu_for(root).actions()]
    menus = [a.text() for m in w.menuBar().findChildren(type(w.menuBar().actions()[0].menu())) for a in m.actions()]
    check("K4 menus", any("Replace CAD File" in t for t in ctx) and any("Replace CAD File" in t for t in menus))
    n0 = len(msgs)
    ws.replace_cad(v2)
    wait_tess(ws)
    pump(0.5)
    said = " ".join(m[1] for m in msgs[n0:])
    cf, cl = centre(ws, st.fixtures[0].faces[0]), centre(ws, st.loads[0].faces[0])
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and time.time() - t0 < 900 and not any(m[0] == "warning" for m in msgs[n0:]):
        pump(0.3)
    status = ws.verdict[0] if ws.verdict else None
    check("K1 longer plate with a hole: faces carried over, told, VERIFIED", "matched" in said and abs(cf[0]) < 1e-6
          and abs(cl[0] - 240) < 1e-6 and status == "verified", f"fixture at x {cf[0]:.1f}, load at x {cl[0]:.1f}, "
          f"{status}; '{said[:200]}'")
    ws.close_results()
    n0 = len(msgs)
    ws.replace_cad(v3)
    wait_tess(ws)
    pump(0.5)
    said = " ".join(m[1] for m in msgs[n0:])
    n1 = len(msgs)
    ws.run()
    pump(0.5)
    refused = " ".join(m[1] for m in msgs[n1:])
    check("K2 load face gone: NOT FOUND, Run refused naming the load", "NOT FOUND" in said and "Tip" in refused
          and ws.results_panel is None, f"'{refused[:160]}'")
    # K3: the study as saved with the v1 fingerprint, the file on disk is now v2
    import copy
    st3 = sm.StructStudy(name="Plate 2", type="static", material=mat, mesh_size=4.0)
    shutil.copy(v1, path)
    ws3 = sw.StructuralWorkspace(st3, {"kind": "file", "path": path, "scale_to_mm": 1.0}, os.path.join(OUT, "ws3"))
    w._add(ws3, st3.name, "load")
    wait_tess(ws3)
    st3.fixtures = [sm.Fixture("fixed", [face_at(ws3, [0, 15, 5])], "Base")]
    st3.loads = [sm.Load("force", [face_at(ws3, [200, 15, 5])], 100.0, [0, 0, -1], "Tip")]
    saved = copy.deepcopy(st3)
    ws3.dirty = False
    w.tabs.removeTab(w.tabs.indexOf(ws3))
    shutil.copy(v2, path)
    n0 = len(msgs)
    ws4 = sw.StructuralWorkspace(saved, {"kind": "file", "path": path, "scale_to_mm": 1.0}, os.path.join(OUT, "ws4"))
    w._add(ws4, saved.name, "load")
    wait_tess(ws4)
    pump(0.5)
    said = " ".join(m[1] for m in msgs[n0:])
    cl4 = centre(ws4, saved.loads[0].faces[0])
    check("K3 file changed while closed: remapped on opening, with the message", "changed" in said
          and abs(cl4[0] - 240) < 1e-6, f"load at x {cl4[0]:.1f}")
    check("no crashes", not crashes, "; ".join(crashes)[:300])
    for x in (ws, ws4):
        x.dirty = False
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
