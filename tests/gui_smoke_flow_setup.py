"""The flow window says what the program does to a study and how far its results can be trusted (from 2026-12-25).

Drives the real FlowStudio window with a small part: a chamber of 10 mm with a bore of 2 mm (tests/bench_flow_mesh.py), its
edges broken by hair-thin faces, water-like liquid. Pictures go to tests/_out/gui_flow_setup.
  G1 the study tree names what the import changed (hair-thin faces removed)
  G2 the Mesh panel: narrowest passage and the cells across it; with a typed cell size of 1.5 mm a warning; the switch of the check
  G3 Calculation Control: Reynolds number and regime in words; 'Laminar only' at Re 20,000 is called out; goals at most 1 %
  G4 the Fluid dialog shows the viscosity limits of a power law; an upper limit below the lower one is refused
  G5 a turbulence model with that fluid is refused before the run, with what to do instead
  G6 the run: solution, then the mesh check by itself; both notes under the verdict; the report carries them
  G7 the project opened again shows the mesh check of these results; a changed set-up does not
  G8 only OpenFOAM 13 on the PC: refused in the window, with what to install
  G9 the check switched off: the results say MESH NOT CHECKED
Exit code 0 = every check passed.      python tests/gui_smoke_flow_setup.py [norun]
"""
import os
import re
import shutil
import sys
import tempfile
import time

os.environ.setdefault("SOLVERSTUDIO_SETTINGS", "SolverStudioTest")
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("QT_QPA_FONTDIR", os.path.join(os.environ.get("WINDIR", "C:/Windows"), "Fonts"))   # (else boxes for letters)
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QDialog, QMessageBox  # noqa: E402

from flowstudio import foam, model  # noqa: E402
from flowstudio.gui import main as gm, panels  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "gui_flow_setup")
MAKE = r'''
import sys, math, gmsh
gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); occ = gmsh.model.occ
# a square chamber 10 x 10 x 8 with one edge broken by 0.005 mm, a bore of 2 mm behind it
a = occ.addBox(-5, -5, 0, 10, 10, 8)
p = [occ.addPoint(x, y, -1) for x, y in ((-4.995, -6), (-6, -6), (-6, -4.995), (-5, -4.995), (-4.995, -5))]
s = occ.addPlaneSurface([occ.addCurveLoop([occ.addLine(p[i], p[(i + 1) % 5]) for i in range(5)])])
occ.cut([(3, a)], [e for e in occ.extrude([(2, s)], 0, 0, 10) if e[0] == 3])
b = occ.addCylinder(0, 0, 7.9, 0, 0, 4.1, 1); occ.synchronize()
v = [e for e in gmsh.model.getEntities(3) if e[1] != b]
occ.fuse(v, [(3, b)]); occ.synchronize(); gmsh.write(sys.argv[1]); gmsh.finalize()
'''
bad, msgs = [], []


def check(name, ok, text=""):
    print(f"  {'pass' if ok else 'FAIL'}  {name}  {text}", flush=True)
    if not ok:
        bad.append(name)
    return ok


def wait(app, cond, timeout=1500):
    t0 = time.time()
    while not cond():
        app.processEvents()
        time.sleep(0.05)
        if time.time() - t0 > timeout:
            raise TimeoutError("timed out")


def shot(w, name):
    QApplication.processEvents()
    w.grab().save(os.path.join(OUT, name + ".png"))


def tree_text(w):
    out = []

    def walk(it):
        out.append(it.text(0))
        for i in range(it.childCount()):
            walk(it.child(i))
    for i in range(w.tree.topLevelItemCount()):
        walk(w.tree.topLevelItem(i))
    return "\n".join(out)


def last(*words):
    """The newest message box, when it holds all the words."""
    t = str(msgs[-1][1]) if msgs else ""
    return all(x in t for x in words), t


def main():
    import subprocess
    shutil.rmtree(OUT, ignore_errors=True)
    os.makedirs(OUT)
    step = os.path.join(OUT, "bore.step")
    p = subprocess.run([sys.executable, "-c", MAKE, step], capture_output=True, text=True, timeout=600)
    assert os.path.isfile(step), p.stderr[-800:]
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    gm.apply_light_theme(app)
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, a[2] if len(a) > 2 else a)),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    gm.os.startfile = lambda p: None
    w = gm.MainWindow()
    w.resize(1500, 1000)
    w.show()
    if QApplication.platformName() == "offscreen":      # no 3-D window there: the report gets a picture of the window
        w.viewer.screenshot = lambda p, *a, **k: w.grab().save(p)
    box = tempfile.mkdtemp(prefix="flow_setup_", dir=OUT)
    st = model.Study(name="Bore", type="internal")
    st.geometry = model.Geometry(kind="file", path=step)
    st.fluid = gm.fluids.Fluid("Test liquid", 1000.0, 0.001).to_dict()
    st.mesh.level = 2
    w.study, w.res, w.plan = st, None, None
    w.project_path = os.path.join(box, "Bore.flow")
    w.load_geometry()
    wait(app, lambda: w.tess is not None and not getattr(w, "_loading", False), 600)
    ends = [w.tess.find_face([0, 0, 0]), w.tess.find_face([0, 0, 12])]
    st.boundaries = [model.Boundary("inlet_velocity", [ends[0]], 0.0004, "Inlet"),           # Re 4 in the chamber
                     model.Boundary("outlet_pressure", [ends[1]], 0.0, "Outlet")]
    w._rebuild_tree()
    w.redraw(reset=True)
    shot(w, "1_tree")
    t = tree_text(w)
    check("G1 the tree says what the import changed", "hair-thin" in t, next((x for x in t.splitlines() if "hair-thin" in x), t[:300]))

    # ---- G2
    w.edit_mesh()
    pan = w.panel
    n = re.search(r"about ([\d.]+) cells across", pan.est.text())
    # (this level promises fewer cells than the 10 of the warning: the window says so, below 9.5)
    check("G2 narrowest passage and cells across it", "Narrowest passage" in pan.est.text() and "times smaller there" in pan.est.text()
          and n and float(n[1]) >= 8 and bool(pan.warn.text()) == (float(n[1]) < 9.5), pan.est.text() + pan.warn.text())
    shot(w, "2_mesh_level")
    pan.size.setValue(1.5)
    QApplication.processEvents()
    check("G2 a cell size of 1.5 mm is called out", "narrowest passage" in pan.warn.text().lower() and "0.2 mm" in pan.warn.text(),
          pan.warn.text()[:300])
    shot(w, "2_mesh_typed")
    check("G2 the check of the mesh is on by default", pan.check.isChecked() and pan.check.isEnabled())
    w.close_panel()

    # ---- G3
    w.edit_solve()
    pan = w.panel
    check("G3 the regime in words", "Reynolds number about" in pan.warn.text() and "laminar flow" in pan.warn.text(), pan.warn.text()[:200])
    shot(w, "3_solve")
    w.close_panel()
    st.boundaries[0].value = 2.0
    w.edit_solve()
    pan = w.panel
    pan.turb.setCurrentIndex(pan.turb.findData("laminar"))
    QApplication.processEvents()
    check("G3 'Laminar only' at Re 20,000", "turbulent there" in pan.warn.text(), pan.warn.text()[:300])
    pan.goal.setValue(5.0)
    check("G3 goals converged at 1 % at most", pan.goal.value() <= 1.0, f"{pan.goal.value()} %")
    shot(w, "3_solve_laminar")
    w.close_panel()
    st.boundaries[0].value = 0.0004
    st.solve.turbulence = "auto"

    # ---- G4, G5
    d = panels.FluidDialog(w, st)
    d.model.setCurrentIndex(d.model.findData("powerLaw"))
    d.show()
    QApplication.processEvents()
    check("G4 the limits of the power law are fields", d.mumin.isVisible() and d.mumax.isVisible() and d.mumax.text() == "None")
    d.K.setValue(1.0)
    d.n.setValue(0.5)
    d.mumin.setValue(2.0)
    d.mumax.setValue(1.0)
    d.grab().save(os.path.join(OUT, "4_fluid.png"))
    n = len(msgs)
    d._ok()
    check("G4 an upper limit below the lower one is refused", len(msgs) > n and d.result() != QDialog.Accepted, last("limit")[1][:200])
    d.mumin.setValue(0)
    d.mumax.setValue(0)
    water = dict(st.fluid)
    d._ok()
    st.solve.turbulence = "turbulent"
    w.run_study()
    ok, t = last("constant viscosity", "Choose")
    check("G5 a turbulence model with a power-law fluid is refused", ok and not w.is_running(), t[:300])
    st.fluid, st.solve.turbulence = water, "auto"

    # ---- G8
    real, esi = foam.find_install, foam.esi_env
    try:
        foam.find_install = lambda *a, **k: {"distro": "none", "bashrc": "none", "version": "13", "cores": 1}
        foam.esi_env = lambda *a, **k: None
        w.run_study()
        ok, t = last("Only OpenFOAM 13", "v2412")
        check("G8 only OpenFOAM 13: refused in the window", ok and not w.is_running(), t[:300])
    finally:
        foam.find_install, foam.esi_env = real, esi
    if "norun" in sys.argv:
        return end(w)

    # ---- G6
    from solverstudio.modules.cfd import su2
    find = su2.find_su2
    su2.find_su2 = lambda *a, **k: None                 # (SU2's part has its own tests)
    try:
        w.run_study()
        wait(app, lambda: not w.is_running() and (w.mesh_check or {}).get("status") not in (None, "running")
             or (w.res is None and w._job is None and not w.is_running()))
        rp = w.results_panel
        if not check("G6 the study was solved", w.res is not None and rp is not None, str(msgs[-1:])[:400]):
            return end(w)
        head = rp.mesh_lab.text()
        check("G6 the mesh check followed by itself", "MESH" in head and "cells twice as large" in head, head)
        check("G6 the notes stand under the verdict", not rp.notes_lab.isHidden() and "hair-thin" in rp.notes_lab.text(),
              rp.notes_lab.text()[:300])
        shot(w, "6_results")
        rp.grab().save(os.path.join(OUT, "6_results_panel.png"))
        w.make_report()
        html = open(os.path.join(w.workdir(), "report", "report.html"), encoding="utf-8").read()
        check("G6 the report has the check and the notes", "cells twice as large" in html and "hair-thin" in html
              and "Cells twice as large</th>" in html)
        w.close_results()

        # ---- G7
        w.save_project()
        path = w.project_path
        w.dirty = False
        w.open_project(path)
        wait(app, lambda: w.tess is not None and w.res is not None, 600)
        w.show_results()
        check("G7 opened again: the same check", w.results_panel.mesh_lab.text() == head, w.results_panel.mesh_lab.text()[:200])
        w.close_results()
        w.study.boundaries[0].value = 0.0005
        w._mark()
        check("G7 a changed set-up drops the results and their check", w.res is None)
        w.study.boundaries[0].value = 0.0004

        # ---- G9
        w.edit_mesh()
        w.panel.level.setValue(1)
        w.panel.check.setChecked(False)
        w.panel._ok()                                   # (the OK button: it writes the values into the study)
        w.run_study()
        wait(app, lambda: not w.is_running() and w.results_panel is not None or (w._job is None and not w.is_running()))
        head = w.results_panel.mesh_lab.text() if w.results_panel else ""
        check("G9 switched off: it is said", "MESH NOT CHECKED" in head and "switched off" in head, head)
    finally:
        su2.find_su2 = find
    return end(w)


def end(w):
    w.dirty = False
    w.close()
    print("ALL PASS" if not bad else f"{len(bad)} FAILED: " + "; ".join(bad))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
