"""GUI smoke test for the DEM workspace. The engines are the program's own pair (run_dem.engines(): LAMMPS + Kratos DEM
from the Windows solver pack, else LIGGGHTS + Yade in WSL); the tree and the banner must name that pair and say where it
runs.

    python tests/gui_smoke_dem.py [views]        views: only the part without an engine

Without an engine (views, 2026-12-25), a box with an open floor and made-up results: what the Particles and Outlets
panels say (stiffness used, time a run takes, where a preset comes from), that a chosen gravity direction and preset
arrive in the study; that the results say how many particles are inside (not how many are still drawn), the discharge
rate, that no forces are given, and that the graph shows what the table counts. Then the beads of a closed box on both
engines: verdict, video, menus."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, dem_ws as dw  # noqa: E402
from solverstudio.modules.dem import model as dm, run_dem  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_dem")


def wait(app, cond, timeout=1800):
    t0 = time.time()
    while not cond():
        app.processEvents()
        time.sleep(0.05)
        if time.time() - t0 > timeout:
            raise TimeoutError


def views(app, w):
    """-> number of failures. Pictures in _out/gui_dem: panel_particles, panel_outlets, outflow and graph (.png)."""
    import numpy as np
    from PySide6.QtWidgets import QDialog
    bad = []

    def check(what, ok, text=""):
        print(f"{what}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
        if not ok:
            bad.append(what)
    rho, E, nu, e, mu = dm.MATERIALS["Glass beads"]
    st = dm.DemStudy(name="Box with an open floor", count=300, diameter_mm=4.0, density=rho, young=E, poisson=nu,
                     restitution=e, friction=mu,
                     geometry={"kind": "box", "path": "", "dims": {"x": 40, "y": 40, "z": 80}, "scale_to_mm": 1.0})
    ws = dw.DemWorkspace(st, os.path.join(OUT, "views"))
    ws.setWindowFlags(Qt.Widget)
    w._add(ws, st.name, "body")
    wait(app, lambda: ws.tess is not None, 300)
    ws.show_panel(dw.ParticlesPanel(ws))
    p = ws.panel
    app.processEvents()
    w.grab().save(os.path.join(OUT, "panel_particles.png"))
    t = p.used.text()
    check("stiffness and time of a run", "uses 50 MPa, not the material's 63000 MPa" in t and "time steps: about" in t
          and all(x in t for x in run_dem.engines()), t.replace("<span style='color:#555'>", "").replace("</span>", ""))
    p.soft.setValue(0)
    p.count.setValue(5000)                                       # (35 times as many steps: hours)
    t = p.used.text()
    check("the real modulus says how long it takes",
          "material's own Young's modulus" in t and ("h for" in t or "days for" in t),
          t.replace("<span style='color:#555'>", "").replace("</span>", ""))
    p.soft.setValue(50)
    p.count.setValue(300)
    seen = []
    for name in dm.MATERIALS:
        p.mat.setCurrentText(name)
        seen.append(p.about.text().startswith(dm.ABOUT[name]) and p.about.isVisibleTo(p) and
                    abs(p.mu.value() - dm.MATERIALS[name][4]) < 1e-9
                    and abs(p.ew.value() - dm.MATERIALS[name][3]) < 1e-9)
    p.mat.setCurrentText("Custom")
    check("every preset sets its values and says where they come from", all(seen) and not p.about.isVisibleTo(p),
          str(seen))
    p.mat.setCurrentText("Steel shot")
    p.gdir.set([0, -1, 0])
    p.apply()
    p.done.emit(True)
    app.processEvents()
    tree = [ws.tree.topLevelItem(0).child(i).text(0) for i in range(ws.tree.topLevelItem(0).childCount())]
    check("gravity along -Y and the preset arrive in the study", np.allclose(st.gravity, [0, -9.81, 0])
          and st.friction == 0.10 and st.wall_friction == 0.10 and any("along -Y" in x for x in tree),
          f"{st.gravity}, friction {st.friction}; {tree[1]}")
    st.gravity = [0.0, 0.0, -9.81]
    st.outlets = [ws.tess.find_face([0, 0, 0])]
    ws.show_panel(dw.OutletPanel(ws))
    app.processEvents()
    w.grab().save(os.path.join(OUT, "panel_outlets.png"))
    says = " ".join(x.text() for x in ws.panel.findChildren(dw.QLabel))
    check("the outlet panel says that openings are open from the start and how wide they must be",
          "open from the start" in says and "6 particle diameters" in says)
    ws.panel.done.emit(False)
    # 300 balls falling out one after the other; each is still drawn for three frames once it is below the floor
    n, T = st.count, np.linspace(0.0, 1.0, 41)
    rng = np.random.default_rng(2)
    P = np.repeat(np.c_[(rng.random((n, 2)) - 0.5) * 0.034, 0.002 + 0.07 * rng.random(n)][None], len(T), 0)
    out = T[:, None] >= 0.05 + 0.8 * (np.arange(n) + 1)[None, :] / n
    out[:, :20] = False                                          # 20 stay
    since = np.cumsum(out, axis=0)
    P[out, 2] = -0.004 * since[out]
    P[since > 3] = np.nan
    ws.results = [dm.DemResult(x, T, P, np.where(out[..., None], [0.0, 0.0, -0.3], 0.0), np.full(n, 0.002),
                               floor=0.0, inside=~out,
                               opening=0.040) for x in ("LAMMPS 30Sep2026", "Kratos DEM 10.4.4")]
    ws.failed = []
    ws.verdict = dw.verdict(st, ws.results)
    ws.show_results()
    rp = ws.results_panel
    rows = {rp.findChild(dw.QTableWidget).item(i, 0).text(): rp.findChild(dw.QTableWidget).item(i, 1).text()
            for i in range(rp.findChild(dw.QTableWidget).rowCount())}
    k = 20
    rp.slider.setValue(k)
    app.processEvents()
    w.grab().save(os.path.join(OUT, "outflow.png"))
    truth, drawn = int((~out[k]).sum()), int((~np.isnan(P[k, :, 0])).sum())
    check("particles inside", rp.tlab.text().endswith(f"inside: {truth}") and drawn > truth,
          f"'{rp.tlab.text()}' (in the box {truth}, drawn {drawn})")
    want = 300 / 0.8 * st.density * np.pi / 6 * 0.004 ** 3 * 1000
    got = float(rows.get("discharge rate (g/s)", "nan"))
    check("discharge rate in the table", abs(got / want - 1) < 0.03, f"{got:.4g} g/s (300 balls in 0.8 s: {want:.4g})")
    check("the results say what they are not",
          "no wall pressure" in rp.remarks.text() and "rolling resistance" in rp.remarks.text(),
          rp.remarks.text().replace("<br>", " / "))
    shown = []
    real = QDialog.exec
    QDialog.exec = lambda self: shown.append(self)
    try:
        rp.graph()
    finally:
        QDialog.exec = real
    from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
    cv = shown[0].findChild(FigureCanvasQTAgg)
    cv.figure.savefig(os.path.join(OUT, "graph.png"))
    lines = cv.figure.axes[0].get_lines()
    check("graph", len(lines) == 2 and all(np.array_equal(x.get_ydata(), (~out).sum(1)) and np.allclose(x.get_xdata(), T)
                                           for x in lines),
          f"{len(lines)} curves, last point {lines[0].get_ydata()[-1]:.0f} (20 stay)")
    ws.close_results()
    app.processEvents()
    # a file with two solids that touch (hopper on its outlet pipe), through the New study dialog: one container
    import gmsh
    step = os.path.join(OUT, "two_solids.step")
    gmsh.initialize(interruptible=False)
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.occ.addBox(-20, -20, 40, 40, 40, 40)
    gmsh.model.occ.addBox(-10, -10, 0, 20, 20, 40)
    gmsh.model.occ.synchronize()
    gmsh.write(step)
    gmsh.finalize()
    dlg = dw.NewDemDialog(w)
    dlg.path.setText(step)
    dlg._ok()
    st2 = dlg.study
    ws2 = dw.DemWorkspace(st2, os.path.join(OUT, "two"))
    wait(app, lambda: ws2.tess is not None or getattr(ws2, "geo_error", None), 300)
    check("two touching solids of a file are one container", ws2.tess is not None and len(ws2.tess.bodies) == 1
          and not run_dem.walls_between(run_dem.wall_mesh(st2, os.path.join(OUT, "two"))),
          f"solids {None if ws2.tess is None else len(ws2.tess.bodies)}, {getattr(ws2, 'geo_error', None) or 'loaded'}")
    ws2.deleteLater()
    print(f"VIEWS {'OK' if not bad else 'FAILED: ' + '; '.join(bad)}", flush=True)
    return len(bad)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, a[2] if len(a) > 2 else a)),
                                                                          QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.resize(1600, 960)
    w.show()
    os.makedirs(OUT, exist_ok=True)
    wrong = views(app, w)
    if "views" in sys.argv[1:]:
        return 1 if wrong or msgs else 0
    rho, E, nu, e, mu = dm.MATERIALS["Glass beads"]
    st = dm.DemStudy(name="Box settle", geometry={"kind": "box", "path": "", "dims": {"x": 30, "y": 30, "z": 60},
                                                  "scale_to_mm": 1.0},
                     count=400, diameter_mm=3.0, density=rho, young=E, poisson=nu, restitution=0.6, friction=0.5,
                     end_time=0.5, frames=30)
    ws = dw.DemWorkspace(st, OUT)
    ws.setWindowFlags(Qt.Widget)
    w._add(ws, st.name, "body")
    wait(app, lambda: ws.tess is not None, 300)
    ws.run()
    wait(app, lambda: ws.results_panel is not None or any(m[0] == "warning" for m in msgs), 1800)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        return 1
    status, names, rows = ws.verdict
    print("verdict", status, names)
    for k, vals, spread, tol in rows:
        print("  ", k, [f"{v:.5g}" for v in vals], f"spread {spread * 100:.2g} %" if spread is not None else "")
    rp = ws.results_panel
    for k in (0, rp.slider.maximum() // 2, rp.slider.maximum()):
        rp.slider.setValue(k)
        app.processEvents()
        w.grab().save(os.path.join(OUT, f"frame_{k:03d}.png"))
    vid = rp.export_video(os.path.join(OUT, "dem.mp4"))
    rp.play.setChecked(True)
    pause = rp.play.toolTip() == "Pause"
    rp.play.setChecked(False)
    good = vid is not None and os.path.getsize(vid) > 2000 and pause and rp.play.toolTip() == "Play"
    print(f"video {vid} ({os.path.getsize(vid) if vid else 0} bytes); Play shows Pause while it plays: {pause}  "
          f"{'PASS' if good else 'FAIL'}")
    pair = run_dem.engines_text()
    tree = [ws.tree.topLevelItem(0).child(i).text(0) for i in range(ws.tree.topLevelItem(0).childCount())]
    named = (all(any(n.startswith(e) for n in names) for e in run_dem.engines()) and pair in rp.ban.text()
             and any(t == f"Engines: {pair}" for t in tree))
    print(f"engines {pair}: run {names}; tree {[t for t in tree if t.startswith('Engines')]}; banner names the pair: "
          f"{pair in rp.ban.text()}  {'PASS' if named else 'FAIL'}")
    # the tree's right-click menus (user 2026-12-13: the tree could not be used by right-click)
    ws.close_results()
    app.processEvents()
    root = ws.tree.topLevelItem(0)
    items = [root] + [root.child(i) for i in range(root.childCount())]
    menus = {it.text(0)[:24]: [a.text() for a in ws.tree_menu_for(it).actions()] for it in items}
    every = all(menus.values())
    out_item = [it for it in items if it.data(0, Qt.UserRole) == 'outlets'][0]
    [a for a in ws.tree_menu_for(out_item).actions() if a.text() == 'Edit Definition...'][0].trigger()
    app.processEvents()
    opened = type(ws.panel).__name__ == 'OutletPanel'
    ws.panel.done.emit(False)
    app.processEvents()
    ws.study.outlets = [1]
    ws.clear_outlets()
    cleared = ws.study.outlets == [] and not ws.results
    tmenu = every and opened and cleared
    print(f"tree menus: {menus}; Edit opens the panel {opened}; Delete All Outlets clears {cleared}  "
          f"{'PASS' if tmenu else 'FAIL'}")
    good = status == "verified" and named and tmenu and not wrong
    print("GUI DEM SMOKE", "OK" if good else "NOT VERIFIED" if status != "verified" else "FAILED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
