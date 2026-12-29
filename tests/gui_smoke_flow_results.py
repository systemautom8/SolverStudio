"""Window test of the Flow study: what is said beside the results, and what happens to them when the set-up changes.

    gui_smoke_flow_results.py      no solver: the result folders are made up (tests/flow_folder.py); about a minute

W1   results opened from disk show the verdict, the balances and the notes of the run
W2   two solvers that agree on a mesh the mesh check calls too coarse: the banner says so and says what to do
W3   the report repeats all of it and types no accuracy of its own
W4   the speed of the inlet is changed: table, banner and results go, on the screen and for the project opened again
W5   OK on a panel in which nothing was changed keeps them
W6   flow around a part: nothing is offered for its faces in a liquid, only an Ideal wall in a gas
W7   a project that still has an inlet on a face of the part: refused before the run, by name, for liquid and gas
W8   its graph follows the force along the flow, not always along X
W9   on a small screen (1366 x 768) the panel scrolls: nothing in it is squeezed flat
Pictures: tests/_out/gui_flow_results. Exit code 0 = all pass. The 3-D view has no graphics off screen, so the pictures
IN the report are stand-ins there (tests/gui_smoke_flow.py writes the real ones on a screen).
"""
import dataclasses
import json
import os
import re
import shutil
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
# (without it every letter in the pictures is a box)
os.environ.setdefault("QT_QPA_FONTDIR", os.path.join(os.environ.get("WINDIR", "C:/Windows"), "Fonts"))
os.environ.setdefault("SOLVERSTUDIO_SETTINGS", "SolverStudioTest")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QLabel, QMessageBox, QScrollArea, QWidget  # noqa: E402

import flow_folder as ff  # noqa: E402
from bench_flow_results import dat  # noqa: E402
from flowstudio import fluids, model  # noqa: E402
from flowstudio.gui import main as gm  # noqa: E402
from flowstudio.gui import results_ui  # noqa: E402
from gui_smoke_flow import wait  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_flow_results")
BAD = []


def check(tag, ok, text):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)


def shot(app, w, name):
    for _ in range(5):
        app.processEvents()
    w.grab().save(os.path.join(OUT, f"{name}.png"))


def visible(w):
    """All words a user can read in this widget now."""
    return " | ".join(re.sub("<[^>]+>", " ", x.text()) for x in w.findChildren(QLabel) if x.isVisibleTo(w))


def setup(st):
    """The set-up as the window records it beside the results (MainWindow._setup_key)."""
    d = dataclasses.asdict(st)
    d.pop("geo_sig", None)
    d.get("mesh", {}).pop("check", None)
    return json.dumps(d, sort_keys=True, default=str)


def finished(st, wd, cross, mesh, back=0.0):
    """A finished run of the pipe study: 10 mm bore, 40 mm long, 0.05 m/s, 2 Pa."""
    rho, A, U = st.fluid_obj().density, 78.54e-6, 0.05
    q = U * A
    ff.write(wd, ff.tube(5, 40, 3, 24, 8), lambda X: 2.0 * (1 - X[:, 2] / 40.0), density=rho, record=False,
             forces=((0, 0, 0), (0, 0, 2.0 * A - rho * U * U * A / 3)))
    dat(wd, "flow_bc0", [52, -q])
    dat(wd, "flow_bc1", [52, q])
    dat(wd, "avg_bc0", [52, 2.0 / rho])
    dat(wd, "avg_bc1", [52, 0.0])
    dat(wd, "balance_abs_bc0", [52, q])
    dat(wd, "balance_abs_bc1", [52, q * (1 + 2 * back)])
    dat(wd, "balance_mom_bc0", [52, 0, 0, -q * U])
    dat(wd, "balance_mom_bc1", [52, 0, 0, q * U * 4 / 3])
    dat(wd, "balance_open", [52, 0, 0, -2.0 * A, 0, 0, -2.0 * A, 0, 0, 0], "force.dat")
    with open(os.path.join(wd, "mesh_check.json"), "w", encoding="utf-8") as fh:
        json.dump(mesh, fh)
    with open(os.path.join(wd, "results_setup.json"), "w", encoding="utf-8") as fh:
        json.dump({"setup": setup(st), "cross": cross,
                   "plan": {"Re": 500.0, "regime": "laminar", "cell_mm": 1.0, "U": U}}, fh)


def pipe_study(name):
    st = model.Study(name=name, type="internal", geometry=model.Geometry(kind="cylinder", dims={"r": 5, "h": 40}),
                     fluid=fluids.Fluid("Water", 998.0, 0.001).to_dict())
    st.boundaries = [model.Boundary("inlet_velocity", [3], 0.05, "Inlet"),
                     model.Boundary("outlet_pressure", [2], 0.0, "Outlet")]
    return st


def main():
    shutil.rmtree(OUT, ignore_errors=True)
    os.makedirs(OUT)
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication.instance() or QApplication(sys.argv)
    gm.apply_light_theme(app)
    said, reports = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: (said.append(str(a[2:3])), QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    gm.os.startfile = reports.append
    w = gm.MainWindow()
    w.resize(1500, 1100)
    w.show()
    if QApplication.platformName() == "offscreen":
        w.viewer.screenshot = lambda p, *a, **k: w.grab().save(p)

    def opened(path):
        w.dirty = False
        w.open_project(path)
        wait(app, lambda: w.tess is not None, 300)
        for _ in range(5):
            app.processEvents()

    rows = [["Force on the walls (N)", 1.561e-4, 1.558e-4, 0.0019],
            ["Inlet mass flow (kg/s)", 3.919e-3, 3.919e-3, None], ["Pressure drop (Pa)", 2.0, 2.01, 0.005]]
    # ---------------------------------------------------------------- W1
    st = pipe_study("Good")
    p1 = os.path.join(OUT, "good.flow")
    st.save(p1)
    finished(st, st.work_dir(p1), ["verified", rows, 0.005, ""],
             {"status": "ok", "worst": 0.01, "rows": [["Pressure drop", "Pa", 2.0, 2.02, 0.01]]})
    opened(p1)
    if w.res is None:
        check("W1", False, f"the results on disk are not shown: {said}")
        return 1
    w.show_results()
    shot(app, w, "W1_good")
    t = visible(w.results_panel)
    check("W1", all(x in t for x in ("VERIFIED", "Flow in", "Force on the walls", "covers the results in this list",
                                     "a value you set yourself")),
          f"verdict and balances beside the results: ...{t[t.find('Flow in'):][:230]}")
    # ---------------------------------------------------------------- W2
    st = pipe_study("Coarse")
    p2 = os.path.join(OUT, "coarse.flow")
    st.save(p2)
    finished(st, st.work_dir(p2), None,
             {"status": "coarse", "worst": 0.12, "rows": [["Pressure drop", "Pa", 2.0, 2.24, 0.12]]}, back=0.05)
    opened(p2)
    w.show_results()
    from solverstudio.modules.cfd import crosscheck
    su2 = os.path.join(st.work_dir(p2), "su2")
    os.makedirs(su2)
    with open(os.path.join(su2, "su2.cfg"), "w") as fh:
        fh.write("ITER= 3000\nCONV_RESIDUAL_MINVAL= -11\n")
    with open(os.path.join(su2, "history.csv"), "w") as fh:
        fh.write('"Inner_Iter","Avg_Press(bc0)","Avg_Press(bc1)","Avg_Massflow(bc0)"\n400,2.01,0.0,0.003919\n')
    status, rows2, worst = crosscheck.compare(w.study, w.res, su2, w.plan)
    msg = crosscheck.unfinished(w.res, su2)
    w.cross = (status, rows2, worst, msg)
    w._cross_ready()
    shot(app, w, "W2_coarse_mesh")
    t = re.sub("<[^>]+>", " ", w.results_panel.cross_lab.text())
    check("W2", status == "unconverged" and "NOT CONFIRMED" in t and "Raise the mesh level" in t
          and "still changing" not in t, f"the banner for {status}: {t[:300]}")
    # ---------------------------------------------------------------- W9
    w.resize(1366, 728)                                 # (768 without the task bar)
    shot(app, w, "W9_small_screen")
    low = [type(x).__name__ for x in w.results_panel.findChildren(QWidget) if x.isVisibleTo(w)
           and type(x).__name__ in ("QComboBox", "QDoubleSpinBox", "QSpinBox", "QPushButton", "QSlider", "QTableWidget")
           and x.height() < 0.9 * x.minimumSizeHint().height()]
    bar = [a.horizontalScrollBar().maximum() for a in w.results_panel.findChildren(QScrollArea) if a.widget()]
    check("W9", not low and w.height() <= 728 and bar == [0],
          f"window {w.width()} x {w.height()}; squeezed: {low or 'nothing'}; hidden at the right: {bar} pixels")
    w.resize(1500, 1100)
    # ---------------------------------------------------------------- W3
    w.make_report()
    if not reports:
        check("W3", False, "no report was written")
        rep = ""
    else:
        with open(reports[-1], encoding="utf-8") as fh:
            rep = fh.read()
    lim = rep[rep.find("<h2>Limits</h2>"):]
    lim = lim[:lim.find("</p>")]
    typed = re.findall(r"\d[\d.,-]* ?%", lim)
    check("W3", rep and "NOT CONFIRMED" in rep and "Raise the mesh level" in rep and "Flow in" in rep and not typed
          and "incompressible" in lim,
          f"the report carries the verdict, the reason and the balances; accuracy numbers typed into it: {typed}")
    # ---------------------------------------------------------------- W5, W4
    opened(p1)
    w.show_results()
    w.edit_boundary(0)
    w.panel._ok()
    app.processEvents()
    check("W5", w.res is not None, "OK on a condition in which nothing was changed keeps the results")
    w.show_results()
    w.edit_boundary(0)
    w.panel.value.setValue(0.06)
    w.panel._ok()
    shot(app, w, "W4_speed_changed")
    gone = w.res is None and w.results_panel is None and w.cross is None
    bar = w.statusBar().currentMessage()
    w.save_project()
    opened(p1)
    later = w.statusBar().currentMessage()
    check("W4", gone and "cleared" in bar and w.res is None and "different set-up" in later,
          f"another inlet speed: results gone {gone}, said: '{bar}'; opened again: results {w.res}, said: '{later}'")
    # ---------------------------------------------------------------- W6, W7
    st = model.Study(name="Around", type="external", fluid=fluids.Fluid("Water", 998.0, 0.001).to_dict(),
                     geometry=model.Geometry(kind="box", dims={"x": 10, "y": 10, "z": 10}))
    p3 = os.path.join(OUT, "around.flow")
    st.save(p3)
    opened(p3)
    menu = w.bc_button.menu()

    def offered():
        menu.aboutToShow.emit()
        return [(a.text(), a.isEnabled()) for a in menu.actions() if a.isVisible()]
    liquid = offered()
    w.edit_boundary()
    none = w.panel is None and "friction" in w.statusBar().currentMessage()
    w.study.gas.enabled = True
    gas = offered()
    w.edit_boundary()
    kinds = [w.panel.kind.itemData(i) for i in range(w.panel.kind.count())]
    shot(app, w, "W6_gas_condition_on_a_part")
    check("W6", len(liquid) == 1 and not liquid[0][1] and none and len(gas) == 1 and gas[0][1]
          and kinds == ["slip_wall"],
          f"offered on the faces of a part. Liquid: {liquid}, no panel: {none}; gas: {gas}, panel {kinds}")
    w.close_panel()
    w.study.gas.enabled = False
    w.study.boundaries = [model.Boundary("inlet_velocity", [int(w.tess.faces[0])], 0.1, "Jet")]
    w._mark()
    w.edit_boundary(0)                                  # an older project can still hold one: it can be read, not kept
    shot(app, w, "W6_old_condition_on_a_part")
    w.close_panel()
    liquid = " ".join(w._preflight())
    w.study.gas.enabled, w.study.external.speed = True, 700.0
    w.study.boundaries[0].kind = "outlet_supersonic"
    gas = " ".join(w._preflight())
    check("W7", "Jet" in liquid and "Jet" in gas,
          f"an opening on the part is refused before the run. Liquid: {liquid[:200]} | gas: {gas[:200]}")
    # ---------------------------------------------------------------- W8
    st = model.Study(name="Along Z", type="external", geometry=model.Geometry(kind="sphere", dims={"r": 5}))
    st.external = model.ExternalFlow(direction=[0, 0, 1], speed=0.05, lift_direction=[1, 0, 0])
    wd = os.path.join(OUT, "along_z")
    ff.write(wd, ff.box((0, 0, 0), (10, 10, 10), 5), lambda X: 0.0, kind="external", record=False)
    dat(wd, "forces_walls", [[i, 1e-9 * (-1) ** i, 0, 1.0 + 1.0 / i, 0, 0, 0.6, 0, 0, 0.4] for i in range(1, 9)],
        "force.dat")
    from flowstudio import results
    s = results_ui.goal_series(results.Results(wd, st))
    check("W8", len(s) == 1 and "Z" in s[0][0] and abs(s[0][1][1][-2] - (1 + 1 / 7) / 1.125) < 1e-9,
          f"the force shown over the iterations of a flow along Z: {[(n, v[1][-3:].round(3).tolist()) for n, v in s]}")
    w.dirty = False
    w.close()
    print("ALL PASS" if not BAD else f"FAILED: {', '.join(BAD)}")
    return 1 if BAD else 0


if __name__ == "__main__":
    sys.exit(main())
