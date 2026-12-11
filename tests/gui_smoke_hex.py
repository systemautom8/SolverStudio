"""GUI smoke: hexahedral elements chosen in the Mesh panel - static cantilever (structured bricks) and a cylinder
(subdivided bricks) through the real workspace: verdict on CalculiX + FEniCSx, plots, video and report export;
the hex choice is disabled for a study type that does not support it."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_hex")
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
    mat = materials.Material("steel", 7850, 200.0, 0.3, 250, 400, 0.1).to_dict()
    cases = [("beam", {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}, 2.5,
              lambda t: ([sm.Fixture("fixed", [t.find_face([0, 0, 0])])], [sm.Load("force", [t.find_face([0, 0, 100])], 100.0, [0, -1, 0], "Force")]),
              "structured", 0.19996),
             ("cylinder", {"kind": "cylinder", "path": "", "dims": {"r": 10, "h": 40}, "scale_to_mm": 1.0}, 3.0,
              lambda t: ([sm.Fixture("fixed", [t.find_face([0, 0, 0])])], [sm.Load("pressure", [t.find_face([0, 0, 40])], 10.0, [0, 0, -1], "Pressure")]),
              "subdivided", None)]
    for tag, geo, size, setup, kind, ref in cases:
        st = sm.StructStudy(name=f"Hex {tag}", type="static", material=mat)
        ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, tag))
        w._add(ws, st.name, "load")
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 300:
            app.processEvents()
            time.sleep(0.05)
        p = sw.MeshPanel(ws)
        p.mc.size.setValue(size)
        p.etype.setCurrentIndex(p.etype.findData("hex"))
        p.apply()
        st.fixtures, st.loads = setup(ws.tess)
        ws._changed()
        issues, names = ws.preflight()
        n0 = len(msgs)
        ws.run()
        t0 = time.time()
        while ws.results_panel is None and not any(m[0] == "warning" for m in msgs[n0:]) and time.time() - t0 < 900:
            app.processEvents()
            time.sleep(0.05)
        if ws.results_panel is None:
            print(tag, "RUN FAILED", issues, msgs[n0:])
            ok = False
            continue
        status, vnames, rows, worst = ws.verdict
        rp = ws.results_panel
        for i in range(rp.field.count()):
            rp.field.setCurrentIndex(i)
            app.processEvents()
        w.grab().save(os.path.join(OUT, f"{tag}.png"))
        vid = rp.export_video(os.path.join(OUT, f"{tag}.mp4"))
        rep = rp.export_report(os.path.join(OUT, f"{tag}_report.pdf"))
        dmax = [r[1] for r in rows if r[0].startswith("max displacement")][0]
        good = (status == "verified" and sorted(names) == ["CalculiX", "FEniCSx"] and ws.mesh.is_hex and kind in ws.mesh.summary()
                and bool(vid) and bool(rep) and os.path.getsize(rep) > 20000)
        if ref:
            good = good and all(abs(v - ref) / ref < 0.01 for v in dmax)
        ok &= good
        print(f"{tag}: {ws.mesh.summary()}; verdict {status} on {vnames}; max displacement {[round(float(v), 5) for v in dmax]}"
              + (f" (tet reference {ref})" if ref else "") + f"; video+report {'ok' if vid and rep else 'FAILED'}  {'PASS' if good else 'FAIL'}")
    # hex is not offered where it is not supported
    stb = sm.StructStudy(name="Hex buckling", type="buckling", material=mat)
    wsb = sw.StructuralWorkspace(stb, cases[0][1], os.path.join(OUT, "buck"))
    w._add(wsb, stb.name, "load")
    pb = sw.MeshPanel(wsb)
    disabled = not pb.etype.model().item(1).isEnabled()
    ok &= disabled
    print(f"hex choice disabled in a buckling study: {disabled}")
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
