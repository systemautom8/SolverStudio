"""GUI smoke: piezoelectric study through the real workspace - PZT-5H plate, 100 V actuator (stroke = d33 V), then
the same plate as a pyroelectric sensor (+10 K, shorted): charge = |p| dT A = 380 nC. Panel, verdict, plots."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_piezo")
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
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 2}, "scale_to_mm": 1.0}
    for tag, volts, dT in (("actuator", 100.0, 0.0), ("pyro sensor", 0.0, 10.0)):
        st = sm.StructStudy(name=f"Piezo {tag}", type="piezo", material=materials.get(materials.DEFAULT).to_dict(),
                            mesh_size=1.0)
        ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, tag.replace(" ", "_")))
        w._add(ws, st.name, "settings")
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 300:
            app.processEvents()
            time.sleep(0.05)
        issues0, _ = ws.preflight()
        p = sw.PiezoPanel(ws)
        p.preset.setCurrentText("PZT-5H (soft, typical)")
        p.dT.setValue(dT)
        d33 = float(p.info.text().split("d33 = ")[1].split(" ")[0])
        p.apply()
        f = ws.tess.find_face
        bot, top = f([0, 0, 0]), f([0, 0, 2])
        st.fixtures += [sm.Fixture("fix_z", [bot]), sm.Fixture("fix_x", [f([-5, 0, 1])]), sm.Fixture("fix_y", [f([0, -5, 1])])]
        st.loads += [sm.Load("voltage", [bot], 0.0), sm.Load("voltage", [top], volts)]
        ws._changed()
        n0 = len(msgs)
        ws.run()
        t0 = time.time()
        while ws.results_panel is None and not any(m[0] == "warning" for m in msgs[n0:]) and time.time() - t0 < 900:
            app.processEvents()
            time.sleep(0.05)
        if ws.results_panel is None:
            print(tag, "RUN FAILED", msgs[n0:])
            ok = False
            continue
        status, names, rows, worst = ws.verdict
        r = ws.results[0]
        uz = abs(r.disp[ws.mesh.face_nodes([ws.mesh.find_face([0, 0, 2])]), 2].mean())
        fields = [ws.results_panel.field.itemText(i) for i in range(ws.results_panel.field.count())]
        for i in range(len(fields)):
            ws.results_panel.field.setCurrentIndex(i)
            app.processEvents()
        if tag == "actuator":
            exact = d33 * 1e-12 * 100 * 1e3
            good = abs(uz - exact) / exact < 0.005
            detail = f"stroke {uz:.4e} mm (d33 V = {exact:.4e})"
        else:
            q = abs(r.charges[0]) * 1e9
            good = abs(q - 380.0) / 380.0 < 0.005
            detail = f"charge {q:.2f} nC (exact 380.00)"
        good = good and status == "verified" and len(names) == 2 and len(fields) == 2 and bool(issues0)
        ok &= good
        print(f"{tag}: verdict {status} on {len(names)} solvers, {detail}, fields {len(fields)}  {'PASS' if good else 'FAIL'}")
        w.grab().save(os.path.join(OUT, f"{tag.replace(' ', '_')}.png"))
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
