"""GUI smoke: Tools > Measure and Tools > Mass Properties (request 2026-12-10: "a measure feature ... to quickly measure
the distances between points and surfaces, just like the solidworks measure tool", "a small mass properties function
tucked away in one of the drop down menus to see what something weighs with a certain material applied").
Hand-calculated targets:
  steel box 50 x 20 x 10 mm, 7850 kg/m3: V 10000 mm3, m 78.5 g, area 3400 mm2, centre (0, 0, 5),
     Lxx = m (20^2 + 10^2) / 12 = 3270.833, Lyy = m (50^2 + 10^2) / 12 = 17008.33, Lzz = m (50^2 + 20^2) / 12 = 18970.83 g mm2
  two blocks A [0,10]^2 x [0,10], B [20,30] x [0,10] x [0,30]: tops are parallel 20 mm apart; their nearest edges
     are 10 mm apart in x -> minimum distance sqrt(10^2 + 20^2) = 22.3607 mm, centre distance sqrt(20^2 + 20^2) = 28.2843
     whole model (one density): V 4000 mm3, centre (20, 5, 12.5)
  K1 Mass Properties of the box (main window Tools menu) - every number above, from the CAD kernel
  K2 an STL-like body without stored values: integrated from its surface, the same box values
  K3 Measure, points: clicks near two top corners snap to them -> distance 50, dX 50; a free click is used as is
  K4 Measure, faces: the two tops -> normal distance 20, minimum 22.3607, centre 28.2843; faces highlighted
  K5 assembly Mass Properties: whole model volume and centre; closing Measure ends its mode
  K6 the Impact window's Tools menu: Mass Properties with each body's own material
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QDialog  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "_out", "gui_measure_mass")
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
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    import traceback

    def hook(t, v, tb):
        crashes.append(f"{t.__name__}: {v}")
        traceback.print_exception(t, v, tb)
    sys.excepthook = hook
    from solverstudio.gui import main as gm, structural_ws as sw, tools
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

    def click(v, xyz):
        ren = v.renderer
        ren.SetWorldPoint(float(xyz[0]), float(xyz[1]), float(xyz[2]), 1.0)
        ren.WorldToDisplay()
        x, y, _ = ren.GetDisplayPoint()
        iren = v.iren.interactor
        for ev in ("LeftButtonPressEvent", "LeftButtonReleaseEvent"):
            iren.SetEventInformation(int(round(x)), int(round(y)), 0, 0)
            iren.InvokeEvent(ev)
        app.processEvents()

    def close(a, b, tol):
        return abs(a - b) <= tol * max(abs(b), 1.0)

    steel = materials.Material("AISI 1020", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    w = gm.MainWindow()
    w.resize(1400, 900)
    w.show()

    def struct(name, geo):
        st = sm.StructStudy(name=name, type="static", material=dict(steel))
        ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, name))
        ws.setWindowFlags(Qt.Widget)
        w._add(ws, name, "load")
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 120:
            pump(0.2)
        pump(0.5)
        return ws

    # ---- K1
    ws = struct("box", {"kind": "box", "dims": {"x": 50, "y": 20, "z": 10}})
    d = w.mass_properties()
    pump(0.3)
    name, mat, rho, V, A, m, c, I = d.rows[0]
    want = dict(V=10000.0, m=78.5, A=3400.0, Lxx=78.5 * 500 / 12, Lyy=78.5 * 2600 / 12, Lzz=78.5 * 2900 / 12)
    check("K1 box mass properties (CAD kernel): V, m, area, centre, Lxx Lyy Lzz",
          close(V, want["V"], 1e-9) and close(m, want["m"], 1e-9) and close(A, want["A"], 1e-9)
          and np.allclose(c, [0, 0, 5], atol=1e-9) and close(I[0, 0], want["Lxx"], 1e-9)
          and close(I[1, 1], want["Lyy"], 1e-9) and close(I[2, 2], want["Lzz"], 1e-9) and abs(I[0, 1]) < 1e-6
          and ws.tess.mass_props is not None,
          f"V {V:.6g}, m {m:.6g} g, A {A:.6g}, c {np.round(c, 6).tolist()}, L {I[0, 0]:.6g} {I[1, 1]:.6g} {I[2, 2]:.6g}")
    d.close()
    # ---- K2 the surface integration (STL models)
    T = ws.tess.nodes[ws.tess.tris]
    V2, c2, I2, A2 = tools.surface_props(T)
    g = 7850e-6
    check("K2 surface integration (as for STL): the same box values", close(V2, 10000, 1e-9) and close(A2, 3400, 1e-9)
          and np.allclose(c2, [0, 0, 5], atol=1e-9) and close(I2[0, 0] * g, want["Lxx"], 1e-9)
          and close(I2[2, 2] * g, want["Lzz"], 1e-9), f"V {V2:.6g}, Lxx {I2[0, 0] * g:.6g}, Lzz {I2[2, 2] * g:.6g}")
    # ---- K3 points
    v = ws.viewer
    v.view_isometric()
    v.reset_camera()
    pump(0.3)
    md = w.measure()
    pump(0.2)
    click(v, [-24.8, 9.8, 10.0])                       # near two top corners: snapped to them
    click(v, [24.8, 9.8, 10.0])
    pump(0.3)
    txt = md.out.toPlainText()
    line_drawn = "probes_measure_line" in v.renderer.actors
    click(v, [-10.0, 0.0, 10.0])                       # a free point on the face: the clicked point itself
    pump(0.2)
    free = md.out.toPlainText()
    check("K3 Measure points: corners snapped -> distance 50 mm, dX 50, dY 0, the line drawn; a free point is used "
          "as clicked",
          "Distance 50 mm" in txt and "dX 50, dY 0, dZ 0" in txt and txt.count("(vertex)") == 2 and line_drawn
          and "Point 1:" in free and "(vertex)" not in free, txt.replace("\n", " | "))
    md.close()
    pump(0.2)
    check("    closing Measure ends its mode and removes its marks", not v.measure_mode and
          "probes_measure_line" not in v.renderer.actors)
    # ---- K4 faces
    geo = {"kind": "parts", "dims": {"parts": [{"kind": "box", "p0": [0, 0, 0], "size": [10, 10, 10]},
                                              {"kind": "box", "p0": [20, 0, 0], "size": [10, 10, 30]}]}}
    wa = struct("blocks", geo)
    va = wa.viewer
    va.view_isometric()
    va.reset_camera()
    pump(0.3)
    md = w.measure()
    md.r_faces.setChecked(True)
    pump(0.1)
    click(va, [5.0, 5.0, 10.0])
    click(va, [25.0, 5.0, 30.0])
    pump(0.3)
    txt = md.out.toPlainText()
    sel = sorted(va.selected)
    check("K4 Measure faces: normal distance 20, minimum 22.3607, centre 28.2843; both faces highlighted",
          "Normal distance (parallel faces) 20 mm" in txt and "Minimum distance 22.3607 mm" in txt
          and "Centre distance 28.2843 mm" in txt and len(sel) == 2, txt.replace("\n", " | "))
    w.grab().save(os.path.join(OUT, "k4_faces.png"))
    md.close()
    # ---- K5 assembly mass properties
    d = w.mass_properties()
    tot = d.rows[-1]
    check("K5 assembly: whole model V 4000 mm3, centre (20, 5, 12.5)",
          tot[0] == "Whole model" and close(tot[3], 4000, 1e-9) and np.allclose(tot[6], [20, 5, 12.5], atol=1e-9),
          f"{tot[0]}: V {tot[3]:.6g}, centre {np.round(tot[6], 6).tolist()}")
    d.close()
    # ---- K6 the Impact window (each body its own material)
    from impactstudio.gui import main as im, panels as ip
    from impactstudio import materials as imat
    wi = im.MainWindow()
    wi.resize(1300, 850)
    wi.show()

    def accept_box(self):
        self.src.setCurrentIndex(self.src.findData("box"))
        return QDialog.Accepted
    ip.NewStudyDialog.exec = accept_box
    wi.new_study()
    t0 = time.time()
    while wi.tess is None and time.time() - t0 < 120:
        pump(0.2)
    al = imat.get("Aluminum 6061-T6").to_dict()
    wi.study.bodies[0].material = al
    di = wi.mass_properties()
    rowi = di.rows[0]
    dims = np.ptp(wi.tess.nodes, axis=0)
    Vb = float(np.prod(dims))
    check("K6 Impact: Mass Properties with the body's own material (aluminium)",
          rowi[1] == al["name"] and close(rowi[2], al["density"], 1e-12) and close(rowi[3], Vb, 1e-6)
          and close(rowi[5], Vb * al["density"] * 1e-6, 1e-6), f"{rowi[1]}: {rowi[2]} kg/m3, m {rowi[5]:.6g} g")
    di.close()
    wi.dirty = False
    check("no warnings", not [m_ for m_ in msgs if m_[0] in ("warning", "critical")], str(msgs)[:300])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
