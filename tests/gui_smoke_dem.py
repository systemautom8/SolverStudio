"""GUI smoke test for the DEM workspace: box hopper with an outlet face, both engines, verdict, animation. The engines
are the program's own pair (run_dem.engines(): LAMMPS + Kratos DEM from the Windows solver pack, else LIGGGHTS + Yade
in WSL); the tree and the banner must name that pair and say where it runs."""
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
    good = status == "verified" and named and tmenu
    print("GUI DEM SMOKE", "OK" if good else "NOT VERIFIED" if status != "verified" else "ENGINES NOT NAMED")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
