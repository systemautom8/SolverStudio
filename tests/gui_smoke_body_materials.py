"""GUI smoke: different materials for different solid bodies of one assembly (request 2026-12-10). Two bonded blocks,
A x 0..50 and B x 50..100 (10 x 10 mm section), fixed at x = 0, own weight along -Z:
  M1 the tree lists both bodies under Parts, each with its material
  M2 Apply / Edit Material on body B (aluminium): only B changes; the tree says so; Mass Properties weighs B as
     aluminium (V 5000 mm3 x 2700 kg/m3 = 13.5 g) and A as the study's steel
  M3 run (scikit-fem + CalculiX): both solvers carry each body's weight - reaction = 9.81 (rho_A + rho_B) V; VERIFIED
  M4 the von Mises plot draws with each body's material
  M5 Apply Material to All Bodies: one material again (no per-body entries)
  M6 a study type that cannot take per-body materials (nonlinear) refuses to run, saying why
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QDialog, QTreeWidgetItemIterator  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "_out", "gui_body_materials")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])),
                                                                          QMessageBox.Ok)[1]))
    import traceback

    def hook(t, v, tb):
        crashes.append(f"{t.__name__}: {v}")
        traceback.print_exception(t, v, tb)
    sys.excepthook = hook
    from solverstudio.gui import main as gm, structural_ws as sw
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
    from impactstudio.gui import panels as ip
    from impactstudio import materials as imat
    pick = {"name": "Aluminum 6061-T6"}

    def fake_exec(self):
        self._load(imat.get(pick["name"]))
        self._apply()
        return QDialog.Accepted if getattr(self, "applied", False) else QDialog.Rejected
    ip.MaterialDialog.exec = fake_exec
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

    w = gm.MainWindow()
    w.resize(1400, 900)
    w.show()
    steel = materials.get("AISI 1020 Steel, hot rolled").to_dict()
    geo = {"kind": "parts", "fragment": True,          # as a CAD assembly loads: touching bodies are imprinted
           "dims": {"parts": [{"kind": "box", "p0": [0, -5, -5], "size": [50, 10, 10]},
                              {"kind": "box", "p0": [50, -5, -5], "size": [50, 10, 10]}]}}
    st = sm.StructStudy(name="Two blocks", type="static", material=dict(steel))
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "blocks"))
    ws.setWindowFlags(Qt.Widget)
    w._add(ws, "Two blocks", "load")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 120:
        pump(0.2)
    pump(0.3)
    t = ws.tess
    cen = {b: t.nodes[np.unique(t.tris[np.isin(t.tri_face, [f for f, bb in t.face_body if bb == b])])].mean(0)
           for b in t.bodies}
    tagA = min(cen, key=lambda b: cen[b][0])
    tagB = max(cen, key=lambda b: cen[b][0])
    bodies = [i for i in items(ws.tree) if (i.data(0, Qt.UserRole) or (None,))[0] == "body"]
    check("M1 the tree lists both bodies under Parts with their material",
          len(bodies) == 2 and all(steel["name"] in i.text(0) for i in bodies), " | ".join(i.text(0) for i in bodies))
    # ---- M2
    ws.edit_material(tagB)
    pump(0.3)
    txt = {i.data(0, Qt.UserRole)[1]: i.text(0) for i in items(ws.tree) if (i.data(0, Qt.UserRole) or (None,))[0] == "body"}
    mb = sm.body_material(st, tagB)
    d = w.mass_properties()
    rows = {r[0]: r for r in d.rows}
    nameB = t.body_names[t.bodies.index(tagB)]
    nameA = t.body_names[t.bodies.index(tagA)]
    al_rho = imat.get("Aluminum 6061-T6").density
    check("M2 body B alone gets aluminium; the tree shows it; Mass Properties weighs B as aluminium",
          "Aluminum" in txt[tagB] and steel["name"] in txt[tagA] and mb["name"] == "Aluminum 6061-T6"
          and abs(rows[nameB][5] - 5000 * al_rho * 1e-6) < 1e-6 and abs(rows[nameA][5] - 5000 * steel["density"] * 1e-6) < 1e-6
          and abs(mb.get("k_wmk", 0) - 167.0) < 1e-9 and abs(mb.get("alpha", 0) - 23.6e-6) < 1e-12,
          f"{txt[tagA]} / {txt[tagB]}; masses {rows[nameA][5]:.5g} / {rows[nameB][5]:.5g} g; B's k {mb.get('k_wmk')}, "
          f"alpha {mb.get('alpha')}")
    d.close()
    # ---- M3 run
    f0 = t.find_face([0, 0, 0])
    st.fixtures.append(sm.Fixture("fixed", [f0]))
    st.loads.append(sm.Load("gravity", [], 9.81, [0, 0, -1]))
    ws.disabled = {"Kratos", "FEniCSx", "Elmer"}
    ws._changed()
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and time.time() - t0 < 900:
        pump(0.3)
    want = 9.81 * (steel["density"] + al_rho) * 5e-6
    reac = [np.linalg.norm(r.reaction) for r in ws.results]
    check("M3 run: each body's weight in both solvers; VERIFIED",
          len(reac) == 2 and all(abs(x - want) / want < 1e-3 for x in reac) and ws.verdict and ws.verdict[0] == "verified",
          f"reactions {[f'{x:.6g}' for x in reac]} N (exact {want:.6g}), verdict {ws.verdict[0] if ws.verdict else None}")
    # ---- M4 the von Mises plot
    rp = ws.results_panel
    good = False
    if rp is not None:
        rp.field.setCurrentIndex(rp.field.findData("vm"))
        pump(0.5)
        vals = np.asarray(rp._plot["vals"])
        good = len(vals) == len(ws.mesh.nodes) and np.all(np.isfinite(vals)) and vals.max() > 0
        w.grab().save(os.path.join(OUT, "m4_vm.png"))
        ws.close_results()
    check("M4 the von Mises plot draws with each body's material", good)
    # ---- M5 one material for all
    pick["name"] = "AISI 4140 Steel, Q&T"
    ws.edit_material()
    pump(0.3)
    check("M5 Apply Material to All Bodies: one material, no per-body entries",
          st.body_materials == {} and st.material["name"] == pick["name"], f"{st.material['name']}, {st.body_materials}")
    # ---- M6
    st2 = sm.StructStudy(name="NL", type="nonlinear", material=dict(steel), body_materials={str(tagB): dict(mb)})
    ws2 = sw.StructuralWorkspace(st2, geo, os.path.join(OUT, "nl"))
    t0 = time.time()
    while ws2.tess is None and time.time() - t0 < 120:
        pump(0.2)
    iss = ws2.preflight()
    if isinstance(iss, tuple):                          # (issues, warnings)
        iss = iss[0]
    check("M6 a nonlinear study with per-body materials refuses to run, saying why",
          any("Different materials per body" in i for i in iss), " / ".join(iss)[:200])
    check("no warnings", not [m for m in msgs if m[0] in ("warning", "critical")], str(msgs)[:400])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
