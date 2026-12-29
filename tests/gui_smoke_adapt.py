"""GUI smoke: adaptive mesh refinement through the real workspace.
Mesh panel (adaptive group, enabled only for tetrahedra in static / fatigue studies), quarter plate with a hole
(bench_adapt AD2) with target 1.5 %: run dialog log, all solvers on the final mesh, verdict, the adaptive banner in the
results, peak stress near the uniform-mesh value 329.5 MPa, report with the pass table. A frequency study must not
offer it."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm, stress  # noqa: E402
from solverstudio.core import materials  # noqa: E402
import bench_adapt as ba  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_adapt")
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
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}")

    def wait_tess(ws):
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 300:
            app.processEvents()
            time.sleep(0.05)

    steel = materials.Material("bench steel", 7850, 200.0, 0.3, 250, 400, 0.1).to_dict()
    # a frequency study does not offer it
    stf = sm.StructStudy(name="freq", type="frequency", material=steel)
    wsf = sw.StructuralWorkspace(stf, {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 40}, "scale_to_mm": 1.0},
                                 os.path.join(OUT, "freq"))
    w._add(wsf, stf.name, "mesh")
    wait_tess(wsf)
    p = sw.MeshPanel(wsf)
    p.adapt.setChecked(True)
    p.apply()
    check("not offered for a frequency study", not p.adapt.isEnabled() and not stf.adaptive)

    step = os.path.join(OUT, "plate.step")
    ba.plate_step(step)
    st = sm.StructStudy(name="Plate with hole", type="static", material=steel)
    ws = sw.StructuralWorkspace(st, {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}, os.path.join(OUT, "plate"))
    w._add(ws, st.name, "mesh")
    wait_tess(ws)
    p = sw.MeshPanel(ws)
    check("off by default", p.adapt.isEnabled() and not p.adapt.isChecked() and not p.ad_target.isEnabled())
    p.adapt.setChecked(True)
    app.processEvents()
    check("target enabled when on", p.ad_target.isEnabled() and p.ad_passes.isEnabled())
    p.etype.setCurrentIndex(p.etype.findData("hex"))
    app.processEvents()
    check("disabled for hexahedra", not p.adapt.isEnabled() and not p.ad_target.isEnabled())
    p.etype.setCurrentIndex(p.etype.findData("tet"))
    p.mc.size.setValue(5.0)
    p.ad_target.setValue(1.5)          # (3 % is met by the first mesh since mesher.limit_growth, 2026-12-28)
    p.ad_passes.setValue(5)
    p.apply()
    check("study set", st.adaptive and st.adapt_target == 1.5 and st.adapt_passes == 5 and st.mesh_size == 5.0)
    f = ws.tess.find_face
    W2, T2, L2, RH = ba.W2, ba.T2, ba.L2, ba.RH
    st.fixtures += [sm.Fixture("fix_x", [f([0, T2 / 2, (RH + L2) / 2])]), sm.Fixture("fix_z", [f([(RH + W2) / 2, T2 / 2, 0])]),
                    sm.Fixture("fix_y", [f([W2 / 2, 0, L2 / 2])])]
    st.loads += [sm.Load("force", [f([W2 / 2, T2 / 2, L2])], 100.0 * W2 * T2, [0, 0, 1])]
    ws._changed()
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and not any(m[0] == "warning" for m in msgs) and time.time() - t0 < 1500:
        app.processEvents()
        time.sleep(0.05)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        os._exit(1)
    a = ws.adapt_info
    check("adaptive history", a is not None and a["status"] == "reached" and len(a["history"]) >= 2
          and a["history"][-1]["error"] <= 0.015 < a["history"][0]["error"],
          "" if a is None else f"{[round(h['error'] * 100, 2) for h in a['history']]} % in {[h['cells'] for h in a['history']]} elements")
    status, names, rows, worst = ws.verdict
    check("verdict on the final mesh", status == "verified" and len(names) >= 2 and len(ws.mesh.tets) == a["history"][-1]["cells"],
          f"{status} on {len(names)} solvers, {len(ws.mesh.tets)} elements")
    peaks = [float(stress.nodal_stress(ws.mesh.nodes, ws.mesh.tets, r.disp, 200000.0, 0.3)[1].max()) for r in ws.results]
    check("peak stress", all(abs(v - 329.54) / 329.54 < 0.02 for v in peaks), f"{[round(v, 2) for v in peaks]} MPa (uniform mesh 329.54)")
    rp = ws.results_panel
    check("banner in the results", rp.adapt_lab is not None and "estimated error" in rp.adapt_lab.text(), rp.adapt_lab.text()[:90])
    for i in range(rp.field.count()):
        rp.field.setCurrentIndex(i)
        app.processEvents()
    rep = rp.export_report(os.path.join(OUT, "plate_report.pdf"))
    htm = os.path.join(OUT, "plate_report.html")
    txt = open(htm, encoding="utf-8", errors="replace").read() if os.path.exists(htm) else ""
    check("report", bool(rep) and "Adaptive mesh refinement" in txt and txt.count("<tr><td align='right'>") >= len(a["history"]))
    # a second, non-adaptive run must drop the banner
    st.adaptive = False
    ws.close_results()
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and time.time() - t0 < 900:
        app.processEvents()
        time.sleep(0.05)
    check("banner gone after a plain run", ws.results_panel is not None and ws.adapt_info is None
          and ws.results_panel.adapt_lab is None)
    check("no warnings", not [m for m in msgs if m[0] != "information"], str(msgs)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
