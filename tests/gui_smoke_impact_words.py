"""GUI smoke: what the impact window says where the user looks (faults found 2026-12-25), on one small study that is
meshed, solved and cross-checked through the window: a 10 mm steel cube at 5 m/s on a steel block that lies on the rigid
floor, a third body lower down that is left out of the study, and a manual time step that adds 2 % mass.

  W1 a load: a displacement with the curve "Constant" is called what it is (a steady motion that reaches the distance at
     the end of the run), a velocity's stays "Constant"; "Normal to selected faces" on two faces at a right angle is
     refused
  W2 "Place under lowest point": under the bodies in the study, not under one that is left out
  W3 the manual time step: how much mass it adds is asked before the run, with the step that adds no more than 1 %; the
     contact and solution settings say what they do not do
  W4 the results: the banner names what was not compared and the added mass; the run's own checks; a sentence under the
     plots "Acceleration at single points" and "Contact force"; the peak table has the whole body's acceleration,
     unfiltered and CFC 1000, and says that the filter cuts this short impact; tree and plot list say "unfiltered"
  W5 the report: verdict, checks, the same numbers as the table, the enlarged shape, the curve's name; without a
     cross-check it says so
  W6 the graphs: floor force as a mean over a stated time, whole-body acceleration unfiltered beside the filtered one
  W7 the probe on the falling cube: v t while it still flies (exact, 0.1 %), the last value as in the solver's own frame
     file; "Export CSV" of the floor force and the acceleration: read again, the same numbers, the peak's mean value and
     the unfiltered acceleration among them
Pictures: tests/_out/gui_impact_words.   Usage: gui_smoke_impact_words.py
"""
import os
import re
import shutil
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
os.environ.setdefault("QT_QPA_FONTDIR", os.path.join(os.environ.get("WINDIR", "C:/Windows"), "Fonts"))   # (else boxes)
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QLabel, QMessageBox  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "_out", "gui_impact_words")


def main():
    shutil.rmtree(OUT, ignore_errors=True)
    os.makedirs(OUT, exist_ok=True)
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    asked = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: (asked.append(str(a[2] if len(a) > 2 else a)),
                                                               QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: (asked.append(str(a[2])), QMessageBox.Yes)[1])
    crashes, opened = [], []
    import traceback

    def hook(t, v, tb):
        crashes.append(f"{t.__name__}: {v}")
        traceback.print_exception(t, v, tb)
    sys.excepthook = hook
    os.startfile = lambda p, *a: opened.append(p)
    from impactstudio.gui import main as im, panels as ip, results_ui
    from impactstudio import deck, materials, mesher, model, results
    from solverstudio.core.runctl import run as _run
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def part(name, fn):
        try:
            fn()
        except Exception as e:  # noqa: BLE001 - an older window without the words: that part fails, the rest is asked
            traceback.print_exc()
            check(name, False, f"{type(e).__name__}: {str(e)[:200]}")

    def pump(sec=0.2):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.02)

    def words(widget):
        return " ".join(re.sub("<[^>]+>", "", q.text()) for q in widget.findChildren(QLabel) if q.isVisibleTo(widget))

    # ---- the study
    step = os.path.join(OUT, "three.step")
    code = ("import gmsh,sys\ngmsh.initialize()\ngmsh.option.setNumber('General.Terminal',0)\no=gmsh.model.occ\n"
            "o.addBox(0,0,0,20,20,8)\no.addBox(5,5,8.1,10,10,10)\no.addBox(30,0,-30,10,10,10)\no.synchronize()\n"
            "gmsh.write(sys.argv[1])\ngmsh.finalize()\n")
    _run([sys.executable, "-c", code, step], capture_output=True, text=True, timeout=120)
    geo = {"kind": "file", "path": step, "dims": {}, "scale_to_mm": 1.0}
    tess, mesh = (mesher.run_mesher(geo, md, 3.0, 0.5, OUT) for md in ("tess", "mesh"))
    w = im.MainWindow()
    w.resize(1500, 1000)
    w.show()
    st = model.Study(name="words", type="impact")
    st.geometry = model.Geometry(kind="file", path=step)
    steel = materials.get("Rigid-ish steel (elastic)").to_dict()
    low = {b: float(tess.nodes[np.unique(tess.face_tris([f for f, q in tess.face_body if q == b]))][:, 2].min())
           for b in tess.bodies}
    order = sorted(tess.bodies, key=low.get)
    names = dict(zip(order, ("Left out", "Block", "Cube")))
    st.bodies = [model.BodySetup(tag=b, name=names[b], material=dict(steel), include=names[b] != "Left out")
                 for b in tess.bodies]
    next(b for b in st.bodies if b.name == "Cube").initial_velocity = [0.0, 0.0, -5.0]
    st.mesh.size_mm = 3.0
    st.run = model.RunSettings(end_time_ms=0.05, frames=12)
    w.study, w.tess, w.mesh, w.workdir = st, tess, None, lambda: OUT
    w._rebuild_tree()
    w.redraw(reset=True)
    pump()
    cube = next(b.tag for b in st.bodies if b.name == "Cube")

    def side(ax, sgn):
        for f in [f for f, q in tess.face_body if q == cube]:
            c = tess.nodes[tess.face_nodes([f])]
            every = tess.nodes[tess.face_nodes([g for g, q in tess.face_body if q == cube])]
            if np.ptp(c[:, ax]) < 1e-6 and abs(c[0, ax] - (every[:, ax].max() if sgn > 0 else
                                                           every[:, ax].min())) < 1e-6:
                return int(f)

    # ---- W1 loads
    def w1():
        w.edit_load(None, "displacement")
        p = w.panel
        p.curve.setCurrentIndex(p.curve.findData("constant"))
        pump()
        disp, note = p.curve.currentText(), words(p)
        w.grab().save(os.path.join(OUT, "w1_displacement.png"))
        p.kind.setCurrentIndex(p.kind.findData("velocity"))
        vel = p.curve.currentText()
        check("W1 a constant displacement is a steady motion", "end of the run" in disp and vel == "Constant" and
              "steady speed" in note, f"{disp!r}; velocity: {vel!r}")
        said = {}
        for nm, faces in (("one face", [side(2, 1)]), ("two at a right angle", [side(2, 1), side(0, 1)])):
            w.edit_load(None, "force")
            p = w.panel
            for f in faces:
                p.on_face(f, True)
            p.dir.set((0, 0, 0), normal=True)
            try:
                p.apply()
                said[nm] = str(np.round(st.loads.pop().direction, 6).tolist())
            except ValueError as e:
                said[nm] = str(e)
        w.close_panel(False)
        check("W1 'normal' of two faces at a right angle is refused", said["one face"].replace("-0.0", "0.0") ==
              "[0.0, 0.0, -1.0]" and "different directions" in said["two at a right angle"], str(said))
    part("W1 loads", w1)

    # ---- W2 floor
    def w2():
        w.edit_impact()
        p = w.panel
        p.en.setChecked(True)
        p._auto()
        z = p.pt[2].value()
        pump()
        w.grab().save(os.path.join(OUT, "w2_floor.png"))
        p.apply()
        w.close_panel(True)
        check("W2 the floor goes under the bodies in the study", abs(z + 0.01) < 2e-3,
              f"z = {z:g} mm (the block starts at 0, "
              f"the body left out at {low[order[0]]:g})")
    part("W2 floor", w2)
    st.floor.enabled, st.floor.point, st.floor.normal = True, [0.0, 0.0, -0.01], [0.0, 0.0, 1.0]
    st.floor.friction = 0.0

    # ---- W3 settings
    w.mesh = mesh
    try:
        st.run.mass_scaling_dt_ms = round(deck.step_for_mass(st, mesh, 0.02), 9)
    except AttributeError:                                   # (an older deck writer)
        st.run.mass_scaling_dt_ms = 1.25e-4

    def w3():
        w.edit_run_settings()
        pump()
        a = words(w.panel)
        w.grab().save(os.path.join(OUT, "w3_settings.png"))
        w.close_panel(False)
        w.edit_contact()
        pump()
        b = words(w.panel)
        w.grab().save(os.path.join(OUT, "w3_contact.png"))
        w.close_panel(False)
        warn = " ".join(w._setup_warnings(deck.timestep_plan(st, mesh)))
        check("W3 the manual time step's added mass is asked about before the run",
              "2 % mass" in warn and "or less" in warn,
              warn)
        check("W3 the settings say what they do not do", "more than 1 % added mass" in a and
              "nothing after the first failure is cross-checked" in a and "never bonded" in b and "pass through" in b,
              a[-330:])
    part("W3 settings", w3)

    # ---- W4 run through the window (as Run All does it: no questions)
    done = []
    w._queue_cb = lambda *a: done.append(a)
    w.run_study()
    t0 = time.time()
    while not done and time.time() - t0 < 600:
        pump(0.1)
    w._queue_cb = None
    pump(0.5)
    print("  run:", done, f"{time.time() - t0:.0f} s", w.mesh.summary(), flush=True)

    def w4():
        rp = w.results_panel
        rp.plot.setCurrentIndex(rp.plot.findData("vm"))
        pump(0.4)
        w.grab().save(os.path.join(OUT, "w4_stress.png"))
        ban, chk = (re.sub("<[^>]+>", " ", q.text()) for q in (rp.cross_lab, rp.checks_lab))
        check("W4 banner", w.cross[0] == "verified" and "Not compared:" in ban and "added mass" in ban and
              "Peak von Mises" in ban and "Peak acceleration of Cube" in ban, ban[-420:])
        check("W4 checks of the run", rp.checks_lab.isVisible() and "Added mass" in chk and "2" in chk, chk)
        notes = {}
        for k in ("acc", "cont"):
            i = rp.plot.findData(k)
            rp.plot.setCurrentIndex(i)
            pump(0.3)
            notes[k] = (rp.plot.itemText(i), rp.plot_note.text() if rp.plot_note.isVisible() else "")
            w.grab().save(os.path.join(OUT, f"w4_{k}.png"))
        rp.plot.setCurrentIndex(rp.plot.findData("disp"))
        pump(0.2)
        check("W4 a sentence under the plots at single points", "unfiltered" in notes["acc"][0] and "whole body" in
              notes["acc"][1] and "single points" in notes["cont"][0] and "depends on the mesh" in notes["cont"][1] and
              not rp.plot_note.isVisible(), str(notes))
        rows = {rp.table.item(r, 0).text(): rp.table.item(r, 1).text() for r in range(rp.table.rowCount())}
        raw = [k for k in rows if k.startswith("Cube: acceleration, unfiltered")]
        cfc = [k for k in rows if k.startswith("Cube: acceleration") and "CFC 1000" in k]
        check("W4 the whole body's acceleration, unfiltered and filtered, and the filter's cut",
              raw and cfc and float(rows[raw[0]].split()[0]) > 1.2 * float(rows[cfc[0]].split()[0]) and
              rp.peak_note.isVisible() and "too quickly" in rp.peak_note.text(), "; ".join(f"{k} {v}" for k, v in
                                                                                       rows.items()))
        from PySide6.QtWidgets import QTreeWidgetItemIterator
        it, tx = QTreeWidgetItemIterator(w.tree), []
        while it.value():
            tx.append(it.value().text(0))
            it += 1
        check("W4 the tree", any("Acceleration" in t and "unfiltered" in t for t in tx), " | ".join(tx[-7:]))
        return rows
    rows = {}
    part("W4 results", lambda: rows.update(w4()))

    # ---- W5 report
    def w5():
        rp = w.results_panel
        w.viewer.screenshot = lambda p, *a, **k: w.grab().save(p)      # (offscreen there is no render window to save)
        rp.deform.setCurrentIndex(rp.deform.findData(10.0))
        w.make_report()
        t0 = time.time()
        while not opened and time.time() - t0 < 60:
            pump(0.1)
        with open(opened[-1], encoding="utf-8") as fh:
            html = fh.read()
        text = re.sub(r"\s+", " ", re.sub("<[^>]+>", " ", html))
        lost = [k for k, v in rows.items() if v.split()[0] not in text]
        check("W5 the report: verdict, checks, every number of the table, the enlarged shape", "VERIFIED" in text and
              "Not compared" in text and "Checks of this run" in text and not lost and "10 times enlarged" in text,
              f"numbers of the table that are missing: {lost}")
        cross, w.cross = w.cross, None
        n = len(opened)
        st.loads = [model.Load(kind="displacement", faces=[side(2, 1)], value=1.0, curve="constant", name="push")]
        w.make_report()
        t0 = time.time()
        while len(opened) == n and time.time() - t0 < 60:
            pump(0.1)
        with open(opened[-1], encoding="utf-8") as fh:
            html = fh.read()
        st.loads, w.cross = [], cross
        check("W5 without a cross-check the report says so; the curve has its name", "NOT CROSS-CHECKED" in html and
              "end of the run" in html, "")
    part("W5 report", w5)

    # ---- W6 graphs
    def w6():
        from PySide6.QtWidgets import QTabWidget
        g = results_ui.GraphDialog(w, w.th, w.frames)
        g.show()
        tabs = g.findChild(QTabWidget)
        titles = {}
        for i in range(tabs.count()):
            tabs.setCurrentIndex(i)
            pump(0.3)
            g.grab().save(os.path.join(OUT, f"w6_{i}.png"))
            from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
            ax = tabs.widget(i).findChild(FigureCanvasQTAgg).figure.axes[0]
            titles[tabs.tabText(i)] = ax.get_title() + " / " + ", ".join(ax.get_legend_handles_labels()[1])
        g.close()
        check("W6 graphs say what they show",
              "mean over" in titles["Floor force"] and "raw" in titles["Body acceleration"]
              and "too short for the filter" in titles["Body acceleration"], str(titles))
    part("W6 graphs", w6)

    # ---- W7 probe and CSV
    def w7():
        import csv
        from PySide6.QtWidgets import QFileDialog, QPushButton, QTabWidget
        rp = w.results_panel
        rp.plot.setCurrentIndex(rp.plot.findData("disp"))
        rp.deform.setCurrentIndex(rp.deform.findData(1.0))
        rp.slider.setValue(rp.slider.maximum())
        pump(0.3)
        i = rp.slider.value()
        pts = np.asarray(w.frames.mesh(i).points)
        top = pts[np.lexsort((pts[:, 0], pts[:, 1], np.round(pts[:, 2], 3)))[-1]]          # a corner of the cube's top
        w._probe_clicked(top + [0.01, 0.01, 0.01])
        pump(0.3)
        g = [d for d in app.topLevelWidgets() if isinstance(d, results_ui.GraphDialog) and d.isVisible()][-1]
        tabs = g.findChild(QTabWidget)
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        ts, vs = (np.asarray(q, float) for q in
                  tabs.currentWidget().findChild(FigureCanvasQTAgg).figure.axes[0].lines[0].get_data())
        raw = results.read_legacy_vtk(w.frames.files[i])
        u = np.asarray(raw["point_data"]["Displacement"], float)
        own = np.linalg.norm(u[np.argmin(np.linalg.norm(np.asarray(raw["points"], float) - top, axis=1))])
        fly = (ts > 0) & (ts < 0.018)                                                  # 0.1 mm of air at 5 m/s: 0.02 ms
        off = float(np.abs(vs[fly] / (5.0 * ts[fly]) - 1).max())
        said = re.sub("<[^>]+>", "", rp.probe_lab.text())
        check("W7 the probe: v t in the air, the solver's own value at the end", fly.sum() >= 2 and off < 1e-3 and
              abs(vs[-1] / own - 1) < 1e-4 and f"{own:.4g} mm" in said,
              f"largest error in the air {off * 100:.3f} %; {said}; file {own:.5g}")
        files = {}
        for name in ("Floor force", "Body acceleration"):
            i = [tabs.tabText(k) for k in range(tabs.count())].index(name)
            path = os.path.join(OUT, name.replace(" ", "_") + ".csv")
            QFileDialog.getSaveFileName = staticmethod(lambda *a, _p=path, **k: (_p, ""))
            next(b for b in tabs.widget(i).findChildren(QPushButton) if "CSV" in b.text()).click()
            with open(path, encoding="utf-8", newline="") as fh:
                q = list(csv.reader(fh))
            files[name] = q[0], np.array(q[1:], float)
        g.close()
        (h1, d1), (h2, d2) = files.values()
        t, f, imp = w.th.floor_force()
        same = (np.allclose(d1[:, 0], t, rtol=1e-6) and
                np.allclose(d1[:, h1.index("Floor impulse [N s]")], imp, rtol=1e-6))
        k = next((j for j, q in enumerate(h1) if "mean over" in q), None)
        peak = None if k is None else d1[:, k].max() / results.window_force(t, imp)[1].max() - 1
        un = [j for j, q in enumerate(h2) if "unfiltered" in q and q.startswith("Cube")]
        a0 = w.th.body_acceleration(0)["Cube"][1].max()
        check("W7 the exported numbers", same and peak is not None and abs(peak) < 5e-3 and un and
              abs(d2[:, un[0]].max() / a0 - 1) < 1e-3, f"{h1}; {h2}; {len(d1)} lines, peak {peak}")
    part("W7 probe and CSV", w7)
    check("no crash message", not crashes, "; ".join(crashes))
    print("  asked:", asked, flush=True)
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    sys.stdout.flush()
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
