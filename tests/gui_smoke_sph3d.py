"""GUI check of the 3-D free-surface study on CAD (solverstudio/gui/sph3d_ws.py), real windows, a short run.

S1 New Study > Free surface 3-D: the floating-box example opens, every body has a role from its name
S2 Bodies panel: roles and a floating body's density are kept; a solid thinner than 4 particle spacings is refused
S3 Run on every installed engine (DualSPHysics on the graphics card, SPlisHSPlasH): a verdict and a results panel; the
   box still bobs after this short run, so the study must not be VERIFIED, and the panel says why
S4 results: the time slider moves the water and the box, Play shows Pause while it plays, a video is written
S5 the study is saved for the next start and comes back with its roles
S7 "Save Image..." writes a picture of the view (not an empty one)
S8 a CAD file (STEP, bodies without names): every body comes in as a wall, the study asks for the water before it
   runs, and is ready once the roles are set in the Bodies panel
S6 every verdict has its banner (verified, partly checked, not verified, one engine); a value that misses its known
   answer is red in the table; the panel and the new-study window say that there are no pressures and forces, the
   settings panel and the results that waves come out too low with few particles (pictures panel_*.png: look at them)
"""
import os
import sys
import time

import numpy as np

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from PySide6.QtWidgets import QApplication, QLabel, QMessageBox  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "gui_sph3d")
BAD, SAID = [], []


def check(tag, ok, text=""):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)


def banners(app, ws, S):
    """S6: the results panel under every verdict, on made-up rows."""
    from solverstudio.modules.sph3d.compare import Row
    names = [r["engine"] for r in ws.results][:2]
    two = len(names) == 2
    good = [Row("Box: depth of its lowest point below the water (mm)", [39.1, 38.6][:len(names)], 1.4, 5.0, 40.0),
            Row("water at the start (litres)", [30.7, 30.9][:len(names)], 0.28, 1.549, 30.976),
            Row("Box: centre z, mean of the last 20 % (mm)", [220.3, 219.1][:len(names)], 1.2, 15.0),
            Row("water: highest point reached by 3 particles together (mm, information)", [231.0, 229.0][:len(names)],
                2.0, None)]
    bad = [Row(good[0][0], [23.9, 21.2][:len(names)], 18.8, 5.0, 40.0)] + good[1:]
    why = ("Box floats 16.1 mm too high. Its weight takes it 40 mm deep, the engine has it 23.9 mm deep. Use a "
           "smaller particle spacing (Settings).")
    wrong, seen = [], {}
    for status, rows, reasons, word in (
            ("verified", good, [], "VERIFIED: "),
            ("partial", good[1:], ["Box still moves up and down."], "PARTLY CHECKED"),
            ("disagree", bad, [why], "NOT VERIFIED: a result misses an answer"),
            ("single", good, [], "NOT CROSS-CHECKED")):
        ws.close_results()
        ws.verdict, ws.reasons = (status, names, rows), reasons
        ws.show_results()
        for _ in range(20):
            app.processEvents()
        rp = ws.results_panel
        rp.grab().save(os.path.join(OUT, f"panel_{status}.png"))
        t, about = rp.ban.text(), rp.about.text()
        red = [rp.table.item(i, 0).foreground().color().name() == "#c62828" for i in range(rp.table.rowCount())]
        seen[status] = t[3:60]
        if word not in t or any(x not in t for x in reasons) or "no pressures" not in about or "too low" not in about:
            wrong.append(f"{status}: words")
        if red != [status == "disagree" and i == 0 for i in range(len(rows))]:
            wrong.append(f"{status}: red rows {red}")
        if rp.table.item(1, 1 + len(names)).text() != ("30.98" if status != "partial" else ""):
            wrong.append(f"{status}: known answer {rp.table.item(1, 1 + len(names)).text()!r}")
    ws.close_results()
    p = S.SettingsPanel(ws)
    ws.show_panel(p)
    app.processEvents()
    p.grab().save(os.path.join(OUT, "panel_settings.png"))
    if "too low" not in p.est.text() or "two spacings" not in p.est.text():
        wrong.append("settings panel: nothing on waves and spacing")
    ws._panel_done(False)
    d = S.NewSph3dDialog(ws.window())
    said = " ".join(x.text() for x in d.findChildren(QLabel))
    d.show()
    app.processEvents()
    d.grab().save(os.path.join(OUT, "panel_new.png"))
    d.close()
    if "no pressures" not in said.replace("<b>", ""):
        wrong.append("new study: nothing on pressures")
    check("S6", two and not wrong, f"banners {seen}; wrong: {wrong}".replace("NOT VERIFIED", "not verified"))   # (run_all.py takes the capitals for a failure)


def cad_file(app, pump, w, S):
    """S8: a model from a STEP file."""
    import gmsh
    from solverstudio.modules.sph3d.model import Sph3dStudy
    path = os.path.join(OUT, "tank.step")
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    for p, s in (((-50, -50, -50), (300, 300, 50)), ((-50, -50, 0), (50, 300, 200)), ((200, -50, 0), (50, 300, 200)),
                 ((0, -50, 0), (200, 50, 200)), ((0, 200, 0), (200, 50, 200)), ((0, 0, 0), (200, 200, 80)),
                 ((60, 60, 60), (80, 80, 40))):
        gmsh.model.occ.addBox(*p, *s)
    gmsh.model.occ.synchronize()
    gmsh.write(path)
    gmsh.finalize()
    st = Sph3dStudy(name="From STEP", dp=10.0)
    ws = S.Sph3dWorkspace(st, {"kind": "file", "path": path, "dims": {}, "scale_to_mm": 1.0, "source": path},
                          os.path.join(OUT, "step"))
    w._add(ws, st.name, "velocity")
    pump(lambda: ws.tess is not None or ws.geo_error, 120)
    n = len(ws.tess.bodies) if ws.tess is not None else 0
    first = ws.issues()
    if n == 7:
        p = S.BodiesPanel(ws)
        ws.show_panel(p)
        app.processEvents()
        w.grab().save(os.path.join(OUT, "panel_step.png"))
        ws._panel_done(False)
        top = {}
        for b in ws.tess.bodies:
            top[b] = S.geom.body_tris(ws.tess, b).reshape(-1, 3).max(0)
        for b, m in top.items():
            if np.allclose(m, (200, 200, 80)):
                st.bodies[str(b)] = {"role": "fluid", "density": 1000.0}
            elif np.allclose(m, (140, 140, 100)):
                st.bodies[str(b)] = {"role": "floating", "density": 500.0}
    check("S8", n == 7 and any("water" in i for i in first) and ws.issues() == [],
          f"{n} bodies from the STEP file; before the roles: {first}; after: {ws.issues()}; {ws.geo_error or ''}")


def main():
    os.makedirs(OUT, exist_ok=True)
    app = QApplication.instance() or QApplication([])
    for f in ("information", "warning", "critical"):
        setattr(QMessageBox, f, staticmethod(lambda *a, **k: SAID.append(str(a[2]))))
    from solverstudio.gui.main import MainWindow
    from solverstudio.gui import sph3d_ws as S, recovery
    from solverstudio.modules.sph3d.model import Sph3dStudy

    def pump(cond, t=60):
        t0 = time.time()
        while time.time() - t0 < t and not cond():
            app.processEvents()
            time.sleep(0.02)
        return cond()
    w = MainWindow()
    w.resize(1400, 900)
    w.show()
    geo, st = S.example("floating", Sph3dStudy(name="Float test"))
    st.dp, st.t_end, st.out_dt = 12.0, 0.3, 0.05                    # coarse and short (50 mm walls >= 4 x 12)
    ws = S.Sph3dWorkspace(st, geo, os.path.join(OUT, "float"))
    w._add(ws, st.name, "velocity")
    pump(lambda: ws.tess is not None, 120)
    roles = {n: st.role(b).role for b, n in zip(ws.tess.bodies, ws.tess.body_names)}
    check("S1", roles.get("Water") == "fluid" and roles.get("Box") == "floating" and roles.get("Floor") == "wall",
          f"roles from the names {roles}")
    p = S.BodiesPanel(ws)
    ws.show_panel(p)
    box = next(r for r, b in enumerate(p.tags) if ws.tess.body_names[ws.tess.bodies.index(b)] == "Box")
    p.table.selectRow(box)
    p._select(box)
    p.density.setValue(600.0)
    p.apply()
    ws._panel_done(True)
    b_tag = p.tags[box]
    check("S2a", st.role(b_tag).density == 600.0, f"floating density kept: {st.role(b_tag).density}")
    st.bodies[str(b_tag)]["density"] = 500.0
    st.dp = 30.0                                                   # 50 mm walls < 4 x 30 mm: refused
    thin = [i for i in ws.issues() if "thick" in i]
    st.dp = 12.0
    check("S2b", bool(thin), f"a solid thinner than 4 spacings is refused: {thin[:1]}")
    eng = S.engines_available()
    ws.run()
    pump(lambda: not ws.is_running() and ws.run_status in ("done", "failed", "stopped"), 3600)
    check("S3", ws.run_status == "done" and ws.results_panel is not None and ws.verdict is not None
          and ws.verdict[0] in ("partial", "disagree") and bool(ws.reasons)
          and ws.reasons[0] in ws.results_panel.ban.text(),
          f"{ws.run_status}; verdict {ws.verdict[0] if ws.verdict else None} on {[r['engine'] for r in ws.results]} "
          f"(installed {len(eng)}); reasons {getattr(ws, 'reasons', [])}; said {SAID[-1:]}")
    rp = ws.results_panel
    if rp is not None:
        rp.slider.setValue(0)
        app.processEvents()
        a = rp.tlab.text()
        rp.slider.setValue(rp.slider.maximum())
        app.processEvents()
        b = rp.tlab.text()
        rp.play.setChecked(True)                                   # (from the last frame: starts again at 0)
        rewound = rp.slider.value() == 0
        pause = rp.play.toolTip() == "Pause"
        rp.play.setChecked(False)
        vid = rp.export_video(os.path.join(OUT, "float.mp4"))
        check("S4", a != b and rewound and pause and rp.play.toolTip() == "Play" and vid is not None
              and os.path.getsize(vid) > 2000,
              f"slider {a!r} -> {b!r}; Play at the end starts again: {rewound}; pause {pause}; video {vid}")
        import imageio
        png = rp.save_image(os.path.join(OUT, "view.png"))
        img = np.asarray(imageio.v2.imread(png))
        check("S7", img.shape[0] > 200 and img.shape[1] > 200 and img[:, :, :3].std() > 5,
              f"image {img.shape[1]} x {img.shape[0]}, spread of its colours {img[:, :, :3].std():.0f}")
        banners(app, ws, S)
    rec = recovery.to_record(ws, st.name)
    ok = rec is not None and rec["kind"] == "sph3d"
    if ok:
        ws2 = recovery.restore(w, dict(rec, workdir=os.path.join(OUT, "restored")))
        pump(lambda: ws2.tess is not None, 120)
        ok = ws2.study.role(b_tag).role == "floating" and ws2.study.dp == st.dp
    check("S5", ok, "saved for the next start and restored with its roles")
    cad_file(app, pump, w, S)
    print("ALL PASS" if not BAD else f"SOME FAIL: {BAD}", flush=True)
    os._exit(1 if BAD else 0)


if __name__ == "__main__":
    main()
