"""GUI smoke: a penny-shaped / elliptical crack given by its size (Crack panel > "Half model - penny-shaped or
elliptical crack given by its size"), through the real workspace. An eighth of a block 160 x 80 x 80 mm (symmetry
planes x = 0, y = 0, crack plane z = 0), 100 MPa tension on the top face, steel, plane strain.
Exact (infinite body; docs/research_closeout_flow_fracture_battery.md section 4): ellipse a/c = 0.5 (a = 5, c = 10 mm)
K_I = s sqrt(pi a) / E(k) [(a/c)^2 cos^2 phi + sin^2 phi]^(1/4) - 7.318 MPa sqrt(m) at the major-axis end, 10.349 at the
minor-axis end; penny a K_I = (2 / pi) s sqrt(pi a).
Checks: the panel (model switch shows the size inputs and the face list, hides the crack / ligament picker; the
read-out and the front drawn in red follow the inputs; refused: no face, a centre off the plane, a crack beside the
face, faces not in one plane, too large a J-integral radius, growth beyond the ligament), the study tree label,
preflight (the plane without a Roller refused), the run on two solvers (VERIFIED; K_I at every station within 3 % of
Irwin's curve; the K_I graph with one line per solver and the exact curve; the Results text; the report with the
graph), the switch to a penny with 2 growth steps (VERIFIED; K_I at the grown radius within 3.5 % of the formula),
and switching back to the face-picked half model with no faces removes the crack."""
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

import numpy as np  # noqa: E402
from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm, fracture  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_crack_embedded")
os.makedirs(OUT, exist_ok=True)
X, Y, Z, SIG, A, C = 80.0, 40.0, 40.0, 100.0, 5.0, 10.0


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])),
                                                                          QMessageBox.Ok)[1]))
    crashes = []
    sys.excepthook = lambda t, v, tb: crashes.append(f"{t.__name__}: {v}")
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    st = sm.StructStudy(name="Elliptical crack", type="static", mesh_size=6.0,
                        material=materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict())
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0,
           "dims": {"parts": [{"kind": "box", "p0": [0, 0, 0], "size": [X, Y, Z]}]}}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "block"))
    w._add(ws, st.name, "contact")
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(cond, timeout):
        t0 = time.time()
        while not cond() and time.time() - t0 < timeout:
            app.processEvents()
            time.sleep(0.05)
        return cond()

    pump(lambda: ws.tess is not None, 300)
    f = ws.tess.find_face
    plane, x0, y0, top = f([X / 2, Y / 2, 0]), f([0, Y / 2, Z / 2]), f([X / 2, 0, Z / 2]), f([X / 2, Y / 2, Z])

    def panel(shape="ellipse", faces=(plane,), center=(0, 0, 0), d=(1, 0, 0), c=C, a=A, radius=0.0, steps=0):
        p = sw.CrackPanel(ws)
        ws.show_panel(p)
        p.cmodel.setCurrentIndex(p.cmodel.findData("embedded"))
        p.e_shape.setCurrentIndex(p.e_shape.findData(shape))
        p.faces.set_faces(list(faces))
        for wdg, v in zip(p.e_center, center):
            wdg.setValue(v)
        for wdg, v in zip(p.e_dir, d):
            wdg.setValue(v)
        p.e_c.setValue(c)
        p.e_a.setValue(a)
        p.radius.setValue(radius)
        p.g_steps.setValue(steps)
        app.processEvents()
        return p

    def refused(p_, needle):
        try:
            p_.apply()
        except ValueError as e:
            return needle in str(e)
        return False

    p = panel()
    check("size inputs shown, crack / ligament picker hidden", p._emb_box.isVisibleTo(p) and p.faces.isVisibleTo(p)
          and not p._half_widgets[0].isVisibleTo(p) and not p._full_box.isVisibleTo(p))
    check("read-out: a quarter of the crack, front and area", "a quarter of the crack" in p.count.text()
          and "1e7d32" in p.count.text() and "12.11 mm long" in p.count.text(), p.count.text()[:200])
    check("the front is drawn while the inputs change", "preview_line" in ws.viewer.renderer.actors)
    p.e_shape.setCurrentIndex(p.e_shape.findData("penny"))
    app.processEvents()
    lab_r = p._emb_form.labelForField(p.e_c).text()
    check("penny: one radius, no direction", lab_r == "Radius" and not p.e_a.isVisibleTo(p), lab_r)
    p.e_shape.setCurrentIndex(p.e_shape.findData("ellipse"))
    p.faces.set_faces([])
    check("no crack-plane face is refused", refused(p, "Pick the face(s)"))
    ws.close_panel()
    p = panel(center=(0, 0, 5.0))
    check("a centre off the crack plane is refused", refused(p, "off the plane") and "c62828" in p.count.text())
    ws.close_panel()
    p = panel(center=(500.0, 500.0, 0.0))
    check("a crack beside the face is refused", refused(p, "does not cross"))
    ws.close_panel()
    p = panel(faces=(plane, top))
    check("faces not in one plane are refused", refused(p, "not one flat plane"))
    ws.close_panel()
    p = panel(radius=50.0)
    check("too large a J-integral radius is refused", refused(p, "too large"))
    ws.close_panel()
    p = panel(steps=30)
    p.g_da.setValue(2.0)
    check("growth beyond the ligament is refused", refused(p, "at most"))
    ws.close_panel()
    p = panel()
    p.apply()
    ws.close_panel()
    ws._changed()
    c = st.crack
    check("crack stored", c.get("model") == "embedded" and c.get("plane") == [plane] and abs(c["c"] - C) < 1e-12
          and abs(c["a"] - A) < 1e-12 and c.get("closed") is False and "angles" in c and "normal" in c, str(c)[:240])
    labels = [ws.tree.topLevelItem(0).child(i).text(0) for i in range(ws.tree.topLevelItem(0).childCount())]
    check("listed in the study tree", any("Crack (elliptical, semi-axes 10 x 5 mm" in t for t in labels), str(labels)[:300])
    p = sw.CrackPanel(ws)                                  # reopened: the stored crack comes back
    ws.show_panel(p)
    check("the panel reopens with the stored crack", p.cmodel.currentData() == "embedded" and p.faces.faces == [plane]
          and abs(p.e_c.value() - C) < 1e-9 and p.e_shape.currentData() == "ellipse")
    ws.close_panel()
    st.loads.append(sm.Load("force", [top], SIG * X * Y, [0, 0, 1]))
    st.fixtures += [sm.Fixture("fix_x", [x0]), sm.Fixture("fix_y", [y0])]
    issues, _n = ws.preflight()
    check("the crack plane without a roller is refused", any("symmetry plane" in s and "Roller" in s for s in issues),
          str(issues)[:200])
    st.fixtures.append(sm.Fixture("fix_z", [plane]))
    ws.disabled = {"Kratos", "FEniCSx", "Elmer"}         # two solvers here; bench_crack_curved_front runs all of them
    ws._changed()
    issues, names = ws.preflight()
    check("ready", not issues and len(names) >= 2, f"{issues} {names}")
    ws.run()
    pump(lambda: ws.results_panel is not None or any(m[0] == "warning" for m in msgs), 2400)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    check("verdict", status == "verified" and len(names) >= 2, f"{status} on {names}, largest difference {worst * 100:.2g} %")
    for r in ws.results:
        fr = r.fracture
        Kx = np.asarray(fr["K_exact"])
        err = np.abs(np.asarray(fr["K"]) - Kx) / Kx
        ph = np.degrees(fr["phi"])
        check("K_I along the front against Irwin", err.max() < 0.03 and ph.min() < 0.5 and ph.max() > 89.5
              and abs(fr["sigma_nom"] - SIG) < 1e-6,
              f"{r.solver}: {len(err)} stations, phi {ph.min():.1f}..{ph.max():.1f} deg, largest difference "
              f"{err.max() * 100:.2f} %; K_I {fr['K'].min():.4f}..{fr['K'].max():.4f} (exact {Kx.min():.4f}..{Kx.max():.4f})")
    kk = [v for k, vals, sp in rows if "smallest along the front" in k for v in vals if v is not None]
    check("K_I smallest along the front compared between the solvers", len(kk) == len(names), str(kk))
    rp = ws.results_panel
    kp = rp.kplot
    check("K_I graph: one line per solver and the exact curve", kp is not None and len(kp.curves) == len(names)
          and kp.exact is not None and "angle round the crack" in kp.xlabel
          and abs(float(kp.exact[1].min()) - 7.318) < 0.01 and abs(float(kp.exact[1].max()) - 10.349) < 0.01,
          f"{len(kp.curves) if kp else 0} curves, exact {float(kp.exact[1].min()):.4f}..{float(kp.exact[1].max()):.4f}"
          if kp is not None and kp.exact is not None else "no graph")
    txt = rp.crack_lab.text() if rp.crack_lab is not None else ""
    check("crack block in Results", "Crack given by its size" in txt and "elliptical crack, semi-axes 10 x 5 mm" in txt
          and "Irwin's exact solution" in txt and "c62828" not in txt, txt[-300:])
    w.grab().save(os.path.join(OUT, "crack_embedded.png"))
    kp.save_png(os.path.join(OUT, "k_along_front.png"))
    rep = rp.export_report(os.path.join(OUT, "crack_embedded_report.pdf"))
    htm = os.path.join(OUT, "crack_embedded_report.html")
    html = open(htm, encoding="utf-8", errors="replace").read() if os.path.exists(htm) else ""
    check("report with the K_I graph", bool(rep) and "Crack given by its size" in html and "K_I along the crack front" in html
          and "graph_" in html)
    # ---- a penny with growth: two steps of 1 mm, made-up Paris constants (arithmetic only, not material data)
    ws.close_results()
    p = panel(shape="penny", c=A, a=A, steps=2)
    p.g_da.setValue(1.0)
    p.g_C.setText("1e-8")
    p.g_m.setValue(3.0)
    p.apply()
    ws.close_panel()
    ws._changed()
    labels = [ws.tree.topLevelItem(0).child(i).text(0) for i in range(ws.tree.topLevelItem(0).childCount())]
    check("penny with growth stored and listed", st.crack.get("a") == st.crack.get("c") == A
          and st.crack.get("growth", {}).get("steps") == 2 and any("penny-shaped, radius 5 mm, 2 growth steps" in t
                                                                     for t in labels), str(labels)[:300])
    ws.run()
    pump(lambda: ws.results_panel is not None or any(m_[0] == "warning" for m_ in msgs), 4800)
    if ws.results_panel is None:
        print("GROWTH RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    klast = [v for k, vals, sp in rows if "last computed crack length" in k for v in vals if v is not None]
    k6 = 2 / math.pi * SIG * math.sqrt(math.pi * (A + 2.0)) * fracture.MPA_SQRT_M
    check("growth verdict", status == "verified" and len(klast) == len(names) >= 2, f"{status} on {names}")
    check("K_I at the grown radius against the formula", all(abs(v - k6) / k6 < 0.035 for v in klast),
          f"K_I at a = {A + 2:g} mm: {[round(v, 4) for v in klast]} (formula {k6:.4f})")
    txt = ws.results_panel.crack_lab.text()
    check("growth table in Results", "Crack growth" in txt and "2 steps of 1 mm" in txt, txt[-200:])
    # switching back to the face-picked half model with no faces removes the crack
    ws.close_results()
    p = sw.CrackPanel(ws)
    ws.show_panel(p)
    p.cmodel.setCurrentIndex(p.cmodel.findData("half"))
    check("half model: the face list holds the crack / ligament sets again", p.faces.faces == [])
    p.apply()
    ws.close_panel()
    ws._changed()
    check("clearing removes the crack", st.crack == {}, str(st.crack)[:100])
    check("no warnings", not [m_ for m_ in msgs if m_[0] != "information"], str(msgs)[:300])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    try:
        main()
    except BaseException:  # noqa: BLE001 - the test's own excepthook would swallow the traceback
        import traceback
        traceback.print_exc(file=sys.stdout)
        sys.stdout.flush()
        os._exit(1)
