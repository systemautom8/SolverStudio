"""GUI smoke: coupled (multiphysics) studies. (1) the New Study chooser: ticking Thermal + Stress offers and
creates a thermal -> stress study; an unsupported combination is refused; (2) a thermal -> stress run through the
real workspace (bar held at both ends, uniform 120 C): verdict, exact lateral growth, result fields."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_coupled")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    ok = True
    d = gm.NewStudyDialog(w)
    d.show()
    app.processEvents()
    d._phys["thermal"].setChecked(True)
    a = d._coupled_btn.isEnabled()                       # thermal alone: not a chain
    d._phys["stress"].setChecked(True)
    b = d._coupled_btn.isEnabled()
    d._phys["flow"].setChecked(True)
    c = d._coupled_btn.isEnabled()                       # thermal + stress + flow: not a chain
    d._phys["flow"].setChecked(False)
    d._pick_coupled()
    good = (not a) and b and (not c) and d.choice == "thermal_stress"
    ok &= good
    print(f"chooser: thermal only enabled={a}, thermal+stress enabled={b}, +flow enabled={c}, choice={d.choice}  "
          f"{'PASS' if good else 'FAIL'}")
    d2 = gm.NewStudyDialog(w)
    d2._phys["stress"].setChecked(True)
    d2._phys["frequency"].setChecked(True)
    d2._pick_coupled()
    good = d2.choice == "prestress_frequency"
    ok &= good
    print(f"chooser: stress + frequency -> {d2.choice}  {'PASS' if good else 'FAIL'}")
    # pre-stress panel and preflight in a frequency study
    geo_b = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    stf = sm.StructStudy(name="Loaded modes", type="frequency", material=materials.get(materials.DEFAULT).to_dict())
    wsf = sw.StructuralWorkspace(stf, geo_b, os.path.join(OUT, "freq"))
    w._add(wsf, stf.name, "graph")
    t0 = time.time()
    while wsf.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    pp = sw.PrestressPanel(wsf)
    pp.on.setChecked(True)
    pp.apply()
    stf.fixtures.append(sm.Fixture("fixed", [wsf.tess.find_face([0, 0, 0])]))
    issues, names = wsf.preflight()
    need_loads = any("Pre-stress is on" in i for i in issues)
    stf.loads.append(sm.Load("force", [wsf.tess.find_face([0, 0, 100])], 2000.0, [0, 0, 1], "Tension"))
    issues2, names2 = wsf.preflight()
    good = stf.prestress and need_loads and not issues2 and sorted(names2) == ["FEniCSx", "scikit-fem"]
    ok &= good
    print(f"pre-stress: without loads refused={need_loads}, with loads solvers={names2}  {'PASS' if good else 'FAIL'}")
    mat = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    st = sm.StructStudy(name="Hot bar", type="thermal_stress", material=mat, alpha=1.2e-5, t_ref=20.0, t_uniform=120.0)
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "bar"))
    w._add(ws, st.name, "load")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    p = sw.ExpansionPanel(ws)
    p.a.setValue(12.0)
    p.apply()
    f = ws.tess.find_face
    st.fixtures += [sm.Fixture("fix_z", [f([0, 0, 0]), f([0, 0, 100])]), sm.Fixture("fix_x", [f([-5, 0, 50])]),
                    sm.Fixture("fix_y", [f([0, -5, 50])])]
    ws._changed()
    print("preflight:", ws.preflight())
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and not any(m[0] == "warning" for m in msgs) and time.time() - t0 < 900:
        app.processEvents()
        time.sleep(0.05)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        return 1
    status, names, rows, worst = ws.verdict
    r = ws.results[0]
    ux = r.disp[ws.mesh.face_nodes([ws.mesh.find_face([5, 0, 50])]), 0].mean()
    fields = [ws.results_panel.field.itemText(i) for i in range(ws.results_panel.field.count())]
    for i in range(len(fields)):
        ws.results_panel.field.setCurrentIndex(i)
        app.processEvents()
    good = status == "verified" and abs(ux - 0.0156) / 0.0156 < 0.005 and len(fields) == 3 and len(names) >= 2
    ok &= good
    print(f"run: verdict {status} on {len(names)} solvers, lateral growth {ux:.6f} mm (exact 0.015600), fields {fields}  "
          f"{'PASS' if good else 'FAIL'}")
    w.grab().save(os.path.join(OUT, "results.png"))
    # ---- flow -> structure: chooser, Flow Pressure panel (bad folder refused), run from a synthetic Flow result
    import pyvista as pv
    d3 = gm.NewStudyDialog(w)
    d3._phys["flow"].setChecked(True)
    d3._phys["stress"].setChecked(True)
    d3._pick_coupled()
    fdir = os.path.join(OUT, "flow_result")
    os.makedirs(os.path.join(fdir, "VTK"), exist_ok=True)
    g = pv.ImageData(dimensions=(9, 9, 41), spacing=(0.0025, 0.0025, 0.003), origin=(-0.01, -0.01, -0.01))
    g["p"] = (1.0e6 * (1.0 - g.points[:, 2] / 0.1)) / 998.0
    g.save(os.path.join(fdir, "VTK", "case_250.vtk"))
    stp = sm.StructStudy(name="Wetted beam", type="static", material=mat)
    wsp = sw.StructuralWorkspace(stp, geo, os.path.join(OUT, "wet"))
    w._add(wsp, stp.name, "load")
    t0 = time.time()
    while wsp.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    stp.fixtures.append(sm.Fixture("fixed", [wsp.tess.find_face([0, 0, 0])]))
    fp = sw.FlowPressurePanel(wsp)
    fp.faces.set_faces([wsp.tess.find_face([0, 5, 50])])
    fp.dir.setText(os.path.join(OUT, "no_such_folder"))
    try:
        fp.apply()
        refused = False
    except ValueError:
        refused = True
    fp.dir.setText(fdir)
    fp.apply()
    wsp._changed()
    n0 = len(msgs)
    wsp.run()
    t0 = time.time()
    while wsp.results_panel is None and not any(m[0] == "warning" for m in msgs[n0:]) and time.time() - t0 < 900:
        app.processEvents()
        time.sleep(0.05)
    good = wsp.results_panel is not None
    if good:
        status, names, rows, worst = wsp.verdict
        tipw = -wsp.results[0].disp[wsp.mesh.face_nodes([wsp.mesh.find_face([0, 0, 100])]), 1].mean()
        good = status == "verified" and len(names) == 3 and abs(tipw - 0.2) / 0.2 < 0.02 and refused and d3.choice == "flow_structure"
        print(f"flow -> structure: chooser {d3.choice}, bad folder refused={refused}, verdict {status} on {len(names)} solvers, "
              f"tip {tipw:.5f} mm (beam theory 0.20000)  {'PASS' if good else 'FAIL'}")
    else:
        print("flow -> structure RUN FAILED", msgs[n0:])
    ok &= bool(good)
    print("messages", msgs)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
