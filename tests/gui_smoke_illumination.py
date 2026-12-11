"""GUI smoke test for the illumination study (request 2026-12-10: "optical simulation, lumens provided by user and
mirrors, lenses, and reflective surfaces can be applied").

  G1 the New Study catalog offers the study and its dialog makes the example
  G2 the example loads and is set up: LED 800 lm, reflector (mirror), N-BK7 lens, matte wall, target
  G3 every panel opens, edits and closes: light source (face <-> point), mirror, matte surface, lens (one face picks
     the whole body), target, settings; a point source is added and deleted again
  G4 set-up errors are caught before a run: no target; a lens face used as a target
  G5 run on both light tracers -> VERIFIED; the three views draw (screenshots), graph, where-the-light-goes,
     CSV and glTF export
  G6 Run All runs the study and lists it as VERIFIED
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_illum")


def wait(app, cond, timeout=1800):
    t0 = time.time()
    while not cond():
        app.processEvents()
        time.sleep(0.05)
        if time.time() - t0 > timeout:
            raise TimeoutError


def main():
    os.makedirs(OUT, exist_ok=True)
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    from solverstudio.gui import main as gm, illum_ws as iw
    from solverstudio.modules.optics import illum_model as M
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, a[2] if len(a) > 2 else a)),
                                                                          QMessageBox.Ok)[1]))
    ok = True
    w = gm.MainWindow()
    w.resize(1600, 960)
    w.show()

    # G1
    keys = [c[1] for c in gm.CATALOG if c[4] is None]
    d = iw.NewIllumDialog(w)
    d.name.setText("Spotlight")
    d._ok()
    g = "illumination" in keys and d.study is not None and d.study.geometry.get("source") == "example"
    ok &= g
    print(f"G1 catalog entry + New Study dialog makes the example  {'PASS' if g else 'FAIL'}", flush=True)

    # G2
    ws = iw.IllumWorkspace(d.study, OUT)
    ws.setWindowFlags(Qt.Widget)
    w._add(ws, d.study.name, "light")
    wait(app, lambda: ws.tess is not None, 600)
    st = ws.study
    g = (len(st.sources) == 1 and st.sources[0].lumens == 800 and len(st.mirrors) == 1 and len(st.lenses) == 1
         and len(st.diffuse) == 1 and len(st.targets) == 1)
    # the set-up view shows what was applied: the target face in the target colour, the mirror in the mirror colour,
    # on the pickable surface actor
    import numpy as np
    sf = ws.viewer.surface
    rgb = np.asarray(sf.cell_data["role_rgb"]) if "role_rgb" in sf.cell_data else None
    tf = np.asarray(sf.cell_data["face"])
    col_ok = (rgb is not None and
              (rgb[tf == st.targets[0].faces[0]] == iw.ROLE_RGB["target"]).all() and
              (rgb[tf == st.mirrors[0].faces[0]] == iw.ROLE_RGB["mirror"]).all() and
              ws.viewer.surface_actor.GetPickable())
    g &= bool(col_ok)
    ok &= g
    print(f"G2 example set up: {[x.describe() for x in st.sources + st.mirrors + st.lenses + st.diffuse + st.targets]}"
          f"; faces coloured by what was applied {bool(col_ok)}  {'PASS' if g else 'FAIL'}", flush=True)
    w.grab().save(os.path.join(OUT, "g2_setup.png"))

    # G3
    errs = []
    try:
        p = iw.SourcePanel(ws, st.sources[0])
        ws.show_panel(p)
        p.kind.setCurrentIndex(p.kind.findData("point"))
        app.processEvents()
        assert not p.faces.isVisible() and p.pos_box.isVisible()
        p.kind.setCurrentIndex(p.kind.findData("lambert"))
        p._ok()
        app.processEvents()
        assert st.sources[0].kind == "lambert" and st.sources[0].faces
        p = iw.SourcePanel(ws)                       # a new point source
        ws.show_panel(p)
        p.kind.setCurrentIndex(p.kind.findData("point"))
        p.lm.setValue(500.0)
        for s, v in zip(p.pos, (0.0, 0.0, 1000.0)):
            s.setValue(v)
        p._ok()
        app.processEvents()
        assert len(st.sources) == 2 and st.sources[1].kind == "point" and st.sources[1].position[2] == 1000.0
        w.grab().save(os.path.join(OUT, "g3_point_source.png"))
        ws.delete("source", 1)
        assert len(st.sources) == 1
        for kind, item in (("mirror", st.mirrors[0]), ("diffuse", st.diffuse[0])):
            p = iw.SurfacePanel(ws, kind, item)
            ws.show_panel(p)
            p.mat.setCurrentText(M.CUSTOM)
            p.refl.setValue(90.0)
            p.mat.setCurrentText(item.preset)
            p._ok()
            app.processEvents()
        assert abs(st.mirrors[0].reflectance - M.MIRRORS[st.mirrors[0].preset][0]) < 1e-12
        p = iw.LensPanel(ws, st.lenses[0])
        ws.show_panel(p)
        f0 = p.faces.faces[0]
        p.on_face(f0, False)                          # a click on a picked body drops the whole body ...
        assert p.faces.faces == [], p.faces.faces
        p.on_face(f0, False)                          # ... and a click on one face picks the whole body
        assert len(p.faces.faces) == 3, p.faces.faces
        p._ok()
        app.processEvents()
        p = iw.TargetPanel(ws, st.targets[0])
        ws.show_panel(p)
        p._ok()
        p = iw.SettingsPanel(ws)
        ws.show_panel(p)
        p.rays.setValue(3_000_000)
        p.cells.setValue(50)
        p._ok()
        app.processEvents()
        assert st.rays == 3_000_000 and st.cells == 50
    except Exception as e:  # noqa: BLE001
        import traceback
        errs.append(f"{e} {traceback.format_exc()[-600:]}")
    g = not errs and not msgs
    ok &= g
    print(f"G3 panels open, edit and close; point source added and deleted  {'PASS' if g else 'FAIL'} {errs} {msgs}",
          flush=True)
    msgs.clear()

    # G4
    saved = list(st.targets)
    st.targets = []
    i1 = ws.issues()
    lens_face = [int(f) for f, b in ws.tess.face_body if int(b) in st.lenses[0].bodies][0]
    st.targets = [M.Target("Bad", [lens_face])]
    i2 = ws.issues()
    st.targets = saved
    i3 = ws.issues()
    g = bool(i1) and "target" in i1[0].lower() and bool(i2) and "lens" in i2[0].lower() and not i3
    ok &= g
    print(f"G4 set-up errors caught: {i1} | {i2}  {'PASS' if g else 'FAIL'}", flush=True)

    # G5
    t0 = time.time()
    ws.run()
    wait(app, lambda: ws.results_panel is not None or ws.outcome is not None and ws.outcome[0] == "failed", 1800)
    if ws.results_panel is None:
        print("G5 RUN FAILED", ws.outcome, msgs)
        print("SOME FAIL")
        return False
    status, names, rows = ws.verdict
    print(f"   run {time.time() - t0:.0f} s, verdict {status}, solvers {names}")
    for k, vals, spread, tol, noise in rows:
        print("     ", k, [f"{v:.5g}" for v in vals],
              f"diff {spread * 100:.2g} %" if spread is not None else "", f"tol {tol}" if tol else "",
              f"noise {noise * 100:.2g} %" if noise is not None else "")
    rp = ws.results_panel
    shots = []
    for v in range(len(iw.VIEWS)):
        for s in range(rp.solver.count()):
            rp.view.setCurrentIndex(v)
            rp.solver.setCurrentIndex(s)
            app.processEvents()
            pth = os.path.join(OUT, f"g5_view{v}_solver{s}.png")
            w.grab().save(pth)
            shots.append(os.path.exists(pth) and bool(rp.caption.text()))
    rp.view.setCurrentIndex(0)
    rp.solver.setCurrentIndex(0)
    for i in range(rp.scale.count()):
        rp.scale.setCurrentIndex(i)
        app.processEvents()
        pth = os.path.join(OUT, f"g5_map_scale{i}.png")
        w.grab().save(pth)
        cap = rp.caption.text()
        want = {0: ("linear", "logarithmic"), 1: ("linear",), 2: ("logarithmic",)}[i]   # Automatic / Linear / Log
        shots.append(os.path.exists(pth) and any(f"Colour scale: {x}" in cap for x in want))
    gd = rp.graph()
    bd = rp.balance()
    rows_b = rp.balance_rows()
    tot = sum(x for _w, x in rows_b) - sum(x for w_, x in rows_b if w_.startswith("Lands on"))
    csvp = rp.export_csv(os.path.join(OUT, "g5_map.csv"))
    glp = rp.export_gltf(os.path.join(OUT, "g5_view.gltf"))
    gd.close()
    bd.close()
    bal = abs(tot - ws.scene.lumens_total) < 0.02 * ws.scene.lumens_total
    g = (status == "verified" and all(shots) and os.path.getsize(csvp) > 1000 and os.path.getsize(glp) > 1000
         and bal and not msgs)
    ok &= g
    print(f"G5 run VERIFIED, 3 views x {rp.solver.count()} solvers drawn, graph, balance (absorbed + escaped "
          f"{tot:.4g} of {ws.scene.lumens_total:g} lm), CSV, glTF  {'PASS' if g else 'FAIL'} {msgs}", flush=True)

    # G6
    ws.close_results()
    w.tabs.setCurrentWidget(ws)
    w.run_all(show_summary=False)
    wait(app, lambda: w._queue is None, 1800)
    rows_q = getattr(w, "queue_rows", [])
    g = any(r[0] == st.name and r[1] == "VERIFIED" for r in rows_q)
    ok &= g
    print(f"G6 Run All: {[(r[0], r[1], r[2]) for r in rows_q]}  {'PASS' if g else 'FAIL'}", flush=True)
    print("ALL PASS" if ok else "SOME FAIL")
    w.close()
    return ok


if __name__ == "__main__":
    sys.exit(0 if main() else 1)
