"""GUI smoke: the section view (bug report 2026-12-09: "the section view function is not working" - in the set-up,
drop / impact results, flow results and structural results).

One section tool now lives in the shared 3-D view: Section View in every toolbar (and the Tools checkbox of the
structural results), a bar above the view (plane, position, flip), the model cut on the GPU and its cut face filled -
with the solid's cross-section in the set-up and with the result field in the results. What reaches the screen is
checked, not only the cutting function:

  S1 structural set-up, tube R25/R22 x 100: cut face area across X = 2 x 3 x 100 = 600 mm2, across Z = pi (25^2 - 22^2)
     = 443 mm2; the model and its fixture symbols are clipped; flip changes the kept side
  S2 two-body assembly (two 10 mm cubes side by side): cut face 200 mm2, one closed face per body; a click on the cut
     face selects no face, a click on a visible face selects that face, a click where the removed half was does not
     select the removed face
  S3 structural results (static cantilever): the result surface is clipped, the cut face carries the plotted field
     (values inside the result range, lying on the plane), the Tools checkbox, the toolbar button and the bar stay in
     step; the section survives a field change and closing the results; probing the cut face reads a value inside
  S4 drop-test results (stored OpenRadioss frames): the section cuts every frame
  S5 flow: set-up section of the pipe, and results (stored pipe-flow run): the part is cut, the cut plot is not
  S6 granular (DEM) set-up
"""
import os
import shutil
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "_out", "gui_section")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)                       # as the program starts
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    sys.excepthook = lambda t, v, tb: crashes.append(f"{t.__name__}: {v}")
    from solverstudio.gui import structural_ws as sw
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
    import vtk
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

    def wait(cond, timeout):
        t0 = time.time()
        while not cond():
            pump(0.1)
            if time.time() - t0 > timeout:
                return False
        return True

    def actor(v, name):
        return v.renderer.actors.get(name)

    def clipped(a):
        return a is not None and a.GetMapper().GetClippingPlanes() is not None and \
            a.GetMapper().GetClippingPlanes().GetNumberOfItems() > 0

    def cap_mesh(v):
        a = actor(v, "sec_cap")
        if a is None:
            return None
        import pyvista as pv
        return pv.wrap(a.GetMapper().GetInput())

    def outline_area(v):
        """Area enclosed by the cut outline (the section lines, joined into loops; shoelace formula in the plane;
        holes count negative) - an independent check that the filled cut face covers exactly what the outline encloses."""
        a = actor(v, "sec_cap_edges")
        if a is None:
            return None
        import pyvista as pv
        lines = pv.wrap(a.GetMapper().GetInput()).strip(join=True)
        ax = int(v.section["axis"])
        i, j = [k for k in range(3) if k != ax]
        P = np.asarray(lines.points)
        tot, k, cl = 0.0, 0, np.asarray(lines.lines)
        while k < len(cl):
            n = cl[k]
            ids = cl[k + 1:k + 1 + n]
            k += n + 1
            x, y = P[ids, i], P[ids, j]
            tot += 0.5 * (np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
        return abs(tot)

    def click(v, xyz):
        """A real left click (press + release through VTK) at the screen position of a world point."""
        ren = v.renderer
        ren.SetWorldPoint(float(xyz[0]), float(xyz[1]), float(xyz[2]), 1.0)
        ren.WorldToDisplay()
        x, y, _ = ren.GetDisplayPoint()
        iren = v.iren.interactor
        for ev in ("LeftButtonPressEvent", "LeftButtonReleaseEvent"):
            iren.SetEventInformation(int(round(x)), int(round(y)), 0, 0)
            iren.InvokeEvent(ev)
        app.processEvents()

    def shot(w, name):
        app.processEvents()
        w.grab().save(os.path.join(OUT, name + ".png"))

    steel = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()

    def struct_ws(name, geom, st=None):
        st = st or sm.StructStudy(name=name, type="static", material=dict(steel), mesh_size=4.0)
        ws = sw.StructuralWorkspace(st, geom, os.path.join(OUT, name))
        ws.resize(1400, 860)
        ws.show()
        wait(lambda: ws.tess is not None, 180)
        pump(0.5)
        return ws

    # ---------------------------------------------------------------- S1 tube set-up
    ws = struct_ws("tube", {"kind": "tube", "dims": {"ro": 25, "ri": 22, "h": 100}})
    v = ws.viewer
    v.view_isometric()
    v.reset_camera()
    ws.study.fixtures.append(sm.Fixture("fixed", [ws.tess.find_face([0, 23.5, 0])]))
    ws._changed()
    from PySide6.QtGui import QAction
    act = next(a for a in ws.findChildren(QAction) if a.text() == "Section View")
    act.trigger()                                   # the toolbar button, as a user clicks it
    pump(0.5)
    bar = v.section_bar
    c = cap_mesh(v)
    pl = v.section_plane()
    glyphs = [a for n, a in v.renderer.actors.items() if str(n).startswith("glyph")]
    check("S1a toolbar button turns the section on: bar shown, model and its symbols clipped",
          v.section is not None and bar.isVisible() and clipped(actor(v, "surface")) and
          clipped(actor(v, "feature_edges")) and glyphs and all(clipped(a) for a in glyphs) and act.isChecked(),
          f"section {v.section}, plane {np.round(pl[0], 2).tolist() if pl else None}")
    oa = outline_area(v)
    check("S1b cut face across X (Right plane) = 2 x 3 x 100 = 600 mm2 and fills its outline",
          c is not None and abs(c.area - 600) < 6 and oa is not None and abs(c.area - oa) / oa < 1e-3,
          f"{c.area if c is not None else None:.4g} mm2" if c is not None else "no cut face " + v.cap_error)
    if c is not None:
        check("S1c the cut face lies on the plane", np.abs(np.asarray(c.points)[:, 0] - pl[0][0]).max() < 1e-6)
    shot(ws, "s1_tube_x")
    bar.plane.setCurrentIndex(bar.plane.findData(2))        # Front plane (XY): normal Z
    pump(0.5)
    c = cap_mesh(v)
    area = np.pi * (25 ** 2 - 22 ** 2)
    oa = outline_area(v)
    check("S1d cut face across Z (Front plane) = pi (25^2 - 22^2) = 443.0 mm2 (a ring: the hole stays open)",
          c is not None and abs(c.area - area) / area < 0.02 and oa is not None and abs(c.area - oa) / oa < 1e-3, f"{c.area:.4g} mm2" if c is not None else v.cap_error)
    z0 = v.section_plane()[0][2]
    bar.pos.setValue(250)
    pump(0.3)
    check("S1e the slider moves the plane", abs(v.section_plane()[0][2] - 25.0) < 1e-6 and abs(z0 - 50.0) < 1e-6,
          f"z {z0:.4g} -> {v.section_plane()[0][2]:.4g} mm (expected 50 -> 25)")
    bar.mm.setValue(70.0)
    pump(0.3)
    check("S1f typing a position moves the plane", abs(v.section_plane()[0][2] - 70.0) < 1e-6 and bar.pos.value() == 700,
          f"z {v.section_plane()[0][2]:.4g} mm, slider {bar.pos.value()}")
    n0 = v.section_plane()[1].copy()
    bar.flip.setChecked(not bar.flip.isChecked())
    pump(0.3)
    check("S1g flip shows the other side", np.allclose(v.section_plane()[1], -n0), f"{n0} -> {v.section_plane()[1]}")
    shot(ws, "s1_tube_z_flip")
    bar.flip.setChecked(not bar.flip.isChecked())
    # auto side: looking from below (-Z), the half kept is the upper one, so its cut face faces the camera
    v.camera_position = [(0, 0, -400), (0, 0, 50), (0, 1, 0)]
    bar.plane.setCurrentIndex(bar.plane.findData(1))
    bar.plane.setCurrentIndex(bar.plane.findData(2))
    pump(0.3)
    check("S1h the side shown is the one facing the camera", v.section_plane()[1][2] > 0, f"normal {v.section_plane()[1]}")
    v.view_isometric()
    from PySide6.QtWidgets import QToolButton
    bar.findChildren(QToolButton)[-1].click()              # the bar's close button
    pump(0.3)
    check("S1i the bar's close button ends the section: nothing clipped, no cut face, button unchecked",
          v.section is None and not bar.isVisible() and not clipped(actor(v, "surface")) and actor(v, "sec_cap") is None
          and not act.isChecked())
    ws.close()

    # ---------------------------------------------------------------- S2 assembly + picking
    geo = {"kind": "parts", "dims": {"parts": [{"kind": "box", "p0": [0, 0, 0], "size": [10, 10, 10]},
                                              {"kind": "box", "p0": [10, 0, 0], "size": [10, 10, 10]}]}}
    ws = struct_ws("asm", geo)
    v = ws.viewer
    v.view_isometric()
    v.reset_camera()
    v.set_section(on=True, axis=2, frac=0.5, auto_side=True)
    pump(0.3)
    c = cap_mesh(v)
    nb = len(v._body_surfaces())
    check("S2a assembly cut face across Z = 2 x 100 mm2, built body by body", c is not None and abs(c.area - 200) < 1
          and nb == 2, f"{c.area if c is not None else 0:.4g} mm2 from {nb} bodies")
    v.set_section(axis=0, frac=0.25)
    pump(0.3)
    c = cap_mesh(v)
    check("S2b across X through the first body only = 100 mm2", c is not None and abs(c.area - 100) < 1,
          f"{c.area if c is not None else 0:.4g} mm2")
    got = []
    v.sig.face_clicked.connect(lambda f, ctrl: got.append(f))
    v.selectable = True
    t = ws.tess
    f_top1 = t.find_face([2.5, 5, 10])                      # top of body 1 (kept part: x <= 5)
    f_right = t.find_face([20, 5, 5])                       # end face of body 2 (removed)
    click(v, [5.0, 5.0, 5.0])                               # middle of the cut face
    on_cap = list(got)
    click(v, [2.5, 5.0, 10.0])
    on_top = list(got[len(on_cap):])
    got.clear()
    click(v, [20.0, 5.0, 5.0])                              # where the removed body's end face was
    check("S2c clicks: the cut face selects nothing, a visible face selects itself, a removed face cannot be picked",
          on_cap == [] and on_top == [f_top1] and f_right not in got,
          f"cut face -> {on_cap}, top -> {on_top} (expected [{f_top1}]), removed end face -> {got}")
    v.selectable = False
    shot(ws, "s2_assembly")
    v.set_section(on=False)
    ws.close()

    # ---------------------------------------------------------------- S3 structural results
    st = sm.StructStudy(name="cant", type="static", material=dict(steel), mesh_size=4.0)
    ws = struct_ws("cant", {"kind": "box", "dims": {"x": 20, "y": 10, "z": 100}}, st)
    v = ws.viewer
    f = ws.tess.find_face
    st.fixtures.append(sm.Fixture("fixed", [f([0, 0, 0])]))
    st.loads.append(sm.Load("force", [f([0, 0, 100])], 1000.0, [0, 1, 0]))
    ws.disabled = {"Kratos", "FEniCSx", "Elmer", "CalculiX"}
    ws._changed()
    ws.run()
    wait(lambda: ws.results_panel is not None, 600)
    rp = ws.results_panel
    if rp is None:
        check("S3 static run", False, str(msgs)[-300:])
    else:
        pump(0.5)
        rp.field.setCurrentIndex(0)
        rp.section.setChecked(True)                           # the Tools checkbox
        pump(0.5)
        c = cap_mesh(v)
        vals = np.asarray(rp._plot["vals"])
        cv = np.asarray(c.point_data["_vals"]) if c is not None and "_vals" in c.point_data else None
        pl = v.section_plane()
        good = cv is not None and len(cv) and cv.min() >= vals.min() - 1e-6 and cv.max() <= vals.max() + 1e-6
        check("S3a results: Tools checkbox -> result clipped, cut face coloured by the field (values inside the range)",
              v.section is not None and clipped(actor(v, "result")) and good and act_checked(ws),
              f"cut face {c.n_cells if c is not None else 0} cells, values {cv.min() if cv is not None else '-'}.."
              f"{cv.max() if cv is not None else '-'} of {vals.min():.4g}..{vals.max():.4g} MPa")
        ax = int(v.section["axis"])
        check("S3b the cut face lies on the plane", c is not None and np.abs(np.asarray(c.points)[:, ax] - pl[0][ax]).max() < 1e-6)
        shot(ws, "s3_results_vm")
        # the deformed shape: plane in the deformed bounds, field follows a field change
        rp.field.setCurrentIndex(1)
        pump(0.5)
        c2 = cap_mesh(v)
        check("S3c the section stays on after a field change, the cut face shows the new field",
              v.section is not None and c2 is not None and clipped(actor(v, "result")) and
              "Displacement" in rp.field.currentText() and float(np.asarray(c2.point_data["_vals"]).max()) <=
              float(np.asarray(rp._plot["vals"]).max()) + 1e-9)
        # probe on the cut face
        n0 = len(rp.probes)
        rp.probe_btn.setChecked(True)
        cc = np.asarray(c2.center)
        click(v, cc)
        pump(0.3)
        check("S3d probe on the cut face reads a node inside the part", len(rp.probes) == n0 + 1,
              rp.probe_text.toPlainText()[:120])
        rp.probe_btn.setChecked(False)
        v.set_section(on=False)
        pump(0.3)
        check("S3e turning it off elsewhere unticks the Tools checkbox", not rp.section.isChecked() and
              not clipped(actor(v, "result")) and actor(v, "sec_cap") is None)
        rp.section.setChecked(True)
        pump(0.3)
        ws.close_results()
        pump(0.5)
        check("S3f the section stays on in the set-up after closing the results (cut face = solid cross-section)",
              v.section is not None and clipped(actor(v, "surface")) and cap_mesh(v) is not None and
              "_vals" not in cap_mesh(v).point_data)
        v.set_section(on=False)
    ws.close()

    # ---------------------------------------------------------------- S4 drop-test results (stored frames)
    from impactstudio import materials as imat, model as imodel, mesher as imesher
    from impactstudio.gui import main as im
    src = os.path.join(HERE, "_out", "impact")
    if os.path.isdir(os.path.join(src, "drop_radioss")):
        w = im.MainWindow()
        w.resize(1400, 860)
        w.show()
        mesh = imesher.MeshData(os.path.join(src, "drop", "mesh.npz"))
        m = imat.get("Aluminum 6061-T6")
        st = imodel.Study(name="drop", type="drop")
        st.geometry = imodel.Geometry(kind="box", dims={"x": 20, "y": 20, "z": 40})
        st.bodies = [imodel.BodySetup(tag=t_, name=nm, material=m.to_dict()) for t_, nm in zip(mesh.bodies, mesh.body_names)]
        st.drop = imodel.DropSetup(use_velocity=True, impact_velocity=40.0, friction=0.2)
        st.run = imodel.RunSettings(end_time_ms=0.25, frames=25, self_contact=False)
        w.study, w.mesh = st, mesh
        wd = os.path.join(src, "drop_radioss")
        w.workdir = lambda: wd
        w._load_results()
        w.show_results()
        # the frames are read in a worker first ("Reading the results..."), then the panel opens
        t_ = time.time()
        while w.results_panel is None and time.time() - t_ < 120:
            pump(0.2)
        pump(1.0)
        v = w.viewer
        w.a_section.trigger()
        pump(0.5)
        rpi = w.results_panel
        frames_ok = []
        nfr = rpi.slider.maximum() + 1 if hasattr(rpi, "slider") else 1
        for k in sorted({0, nfr // 2, nfr - 1}):
            if hasattr(rpi, "slider"):
                rpi.slider.setValue(k)
            pump(0.3)
            c = cap_mesh(v)
            frames_ok.append(bool(clipped(actor(v, "result")) and c is not None and c.n_cells > 0))
        check("S4 drop-test results: the section cuts every frame and shows the field inside",
              v.section is not None and all(frames_ok), f"frames checked {frames_ok}")
        shot(w, "s4_drop_results")
        v.set_section(on=False)
        w.dirty = False
        w.close()
    else:
        check("S4 drop-test results", False, "no stored drop result (run tests/bench_impact.py)")

    # ---------------------------------------------------------------- S5 flow set-up + results (stored pipe run)
    from flowstudio.gui import main as fm
    proj_src = os.path.join(os.path.expanduser("~"), "Documents", "FlowStudio Projects", "Examples")
    fdir = os.path.join(OUT, "flow")
    if os.path.exists(os.path.join(proj_src, "Pipe_flow.flow")):
        if os.path.isdir(fdir):
            shutil.rmtree(fdir, ignore_errors=True)
        os.makedirs(fdir, exist_ok=True)
        shutil.copy2(os.path.join(proj_src, "Pipe_flow.flow"), fdir)
        shutil.copytree(os.path.join(proj_src, "Pipe_flow_results"), os.path.join(fdir, "Pipe_flow_results"))
        w = fm.MainWindow()
        w.resize(1400, 860)
        w.show()
        w.open_project(os.path.join(fdir, "Pipe_flow.flow"))
        wait(lambda: w.tess is not None, 180)
        pump(1.0)
        v = w.viewer
        w.a_section.trigger()
        pump(0.5)
        c = cap_mesh(v)
        # the pipe (r 5, 150 long) cut along its axis: the drawn cylinder is an unstructured triangle mesh, so the cut
        # outline zig-zags (9.7 - 10 mm wide); the filled cut face must cover exactly what that outline encloses
        oa = outline_area(v)
        check("S5a flow set-up: the pipe is cut along its axis, the cut face fills its outline (about 10 x 150 mm)",
              clipped(actor(v, "surface")) and c is not None and oa is not None and abs(c.area - oa) / oa < 1e-3
              and 0.95 * 1500 < c.area <= 1500.5,
              f"cut face {c.area if c is not None else 0:.5g} mm2, outline encloses {oa if oa else 0:.5g} mm2")
        shot(w, "s5_flow_setup")
        wait(lambda: w.res is not None, 20)
        if w.res is None:
            # the stored results belong to another set-up (another test ran this example with its own settings, and
            # results are shown only with the set-up they were computed for): run the example here
            w.run_study()
            wait(lambda: w.results_panel is not None, 1500)
            pump(1.0)
        if w.results_panel is None:
            w.show_results()
        pump(1.0)
        rpf = w.results_panel
        ghost_cut = clipped(actor(v, "ghost"))
        cut_plot = actor(v, "cut")
        check("S5b flow results: the part (ghost) is cut, the cut plot is not",
              rpf is not None and ghost_cut and cut_plot is not None and not clipped(cut_plot),
              f"ghost clipped {ghost_cut}, cut plot {'clipped' if clipped(cut_plot) else 'whole'}")
        for b in rpf.mode.buttons():
            if b.property("key") == "surface":
                b.setChecked(True)
        rpf.redraw()
        pump(0.5)
        walls = [a for n, a in v.renderer.actors.items() if str(n).startswith("surf_")]
        check("S5c flow surface plot: the walls are cut", walls and all(clipped(a) for a in walls), f"{len(walls)} wall plots")
        shot(w, "s5_flow_results")
        v.set_section(on=False)
        w.dirty = False
        w.close()
    else:
        check("S5 flow", False, "no stored pipe-flow example (run tests/gui_smoke_flow.py)")

    # ---------------------------------------------------------------- S6 DEM set-up
    from solverstudio.gui import dem_ws
    from solverstudio.modules.dem import model as dm
    wsd = dem_ws.DemWorkspace(dm.DemStudy(), os.path.join(OUT, "dem"))
    wsd.resize(1400, 860)
    wsd.show()
    wait(lambda: wsd.tess is not None, 180)
    pump(0.5)
    v = wsd.viewer
    a_dem = next(a for a in wsd.findChildren(QAction) if a.text() == "Section View")
    a_dem.trigger()
    pump(0.5)
    c = cap_mesh(v)
    check("S6 granular set-up: cut, with a cut face", clipped(actor(v, "surface")) and c is not None and c.n_cells > 0,
          f"{c.n_cells if c is not None else 0} cut-face triangles {v.cap_error}")
    shot(wsd, "s6_dem")
    v.set_section(on=False)
    wsd.close()

    check("no warnings", not [m for m in msgs if m[0] in ("warning", "critical")], str(msgs)[:300])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


def act_checked(ws):
    from PySide6.QtGui import QAction
    return any(a.isChecked() for a in ws.findChildren(QAction) if a.text() == "Section View")


if __name__ == "__main__":
    main()
