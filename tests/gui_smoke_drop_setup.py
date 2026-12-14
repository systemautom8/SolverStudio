"""GUI smoke: the drop test set-up follows SOLIDWORKS Simulation (bug reports 2026-12-09: "why is there fixtures in a
drop test", "why is the floor visible, it should simply be selecting a direction for gravity, no floor needed in the
setup, only in the simulation video").

SOLIDWORKS help (docs/research_ui_conventions.md): a drop test has no Fixtures or External Loads ("No other loads or
restraints are allowed"); its tree has Setup (height from the centroid or the lowest point, or the velocity at
impact; gravity; target; friction) and Result Options (solution time after impact).
  D1 drop study: the toolbar and Simulation menu offer no Fixtures, External Loads or Initial Velocity / Floor
  D2 the tree: no Fixtures, External Loads or floor item; Drop Test Setup says how the drop is defined; Result Options
  D3 the set-up view: no floor or target, one gravity arrow
  D4 Drop Test Setup panel: height / velocity, measured from, gravity, target friction - no solution time there
  D5 Result Options panel: the solution time after impact, stored in the drop set-up
  D6 a fixture or load left in a drop study (an old file) is refused before the run
  D7 the result animation does draw the target (stored OpenRadioss result)
  D8 an impact study still offers fixtures, loads and initial velocity / floor, and no drop set-up
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QDialog, QTreeWidgetItemIterator  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "_out", "gui_drop_setup")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    crashes = []
    import traceback

    def hook(t, v, tb):
        crashes.append(f"{t.__name__}: {v}")
        traceback.print_exception(t, v, tb)
    sys.excepthook = hook
    from impactstudio.gui import main as im, panels as ip
    from impactstudio import model, mesher, materials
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

    def tree_texts(w):
        out = []
        it = QTreeWidgetItemIterator(w.tree)
        while it.value():
            out.append(it.value().text(0))
            it += 1
        return out

    def glyphs(w):
        return {n: a for n, a in w.viewer.renderer.actors.items() if str(n).startswith("glyph")}

    w = im.MainWindow()
    w.resize(1400, 900)
    w.show()

    def accept_box(self):
        self.src.setCurrentIndex(self.src.findData("box"))
        return QDialog.Accepted
    ip.NewStudyDialog.exec = accept_box
    w.new_study()                                     # the dialog's default type is a drop test
    t0 = time.time()
    while w.tess is None and time.time() - t0 < 120:
        pump(0.2)
    pump(0.5)
    st = w.study
    check("D0 a drop study with the built-in box", st is not None and st.type == "drop" and w.tess is not None)
    vis = {n: a.isVisible() for n, a in (("Fixtures", w.b_fix.tb_action), ("External Loads", w.b_loads.tb_action),
                                         ("Initial Velocity / Floor", w.a_impact), ("Force", w.a_force),
                                         ("Fixture", w.a_fix), ("Drop Test Setup", w.a_drop))}
    check("D1 toolbar and menu: no fixtures, loads or initial velocity / floor; drop set-up offered",
          not any(v for k, v in vis.items() if k != "Drop Test Setup") and vis["Drop Test Setup"], str(vis))
    tx = tree_texts(w)
    check("D2 tree: no Fixtures / External Loads / floor; Drop Test Setup and Result Options",
          not any(t.startswith(("Fixtures", "External Loads", "Rigid floor")) for t in tx) and
          any(t.startswith("Drop Test Setup (1000 mm from the lowest point") for t in tx) and
          any(t.startswith("Result Options (") for t in tx), " | ".join(tx))
    g = glyphs(w)
    planes = [n for n, a in g.items() if a.GetMapper() is not None and a.GetMapper().GetInput().GetNumberOfCells() <= 128
              and np.ptp(np.asarray(a.GetBounds()).reshape(3, 2), axis=1).min() < 1e-6]
    check("D3 set-up view: no floor, one gravity arrow", len(g) == 1 and not planes, f"{len(g)} symbols, flat: {planes}")
    w.grab().save(os.path.join(OUT, "d3_setup.png"))
    w.edit_drop()
    pump(0.3)
    pan = w.panel
    labels = [lab.text() for lab in pan.findChildren(type(pan.header).__mro__[0].__mro__[0])] if False else []
    has_time = hasattr(pan, "t")
    pan.h.setValue(1500.0)
    pan.h_from.setCurrentIndex(pan.h_from.findData("centroid"))
    pan.fric.setValue(0.3)
    pan._ok()
    pump(0.3)
    d = st.drop
    check("D4 Drop Test Setup: height, measured from, gravity, target friction; no solution time there",
          not has_time and d.height_mm == 1500.0 and d.height_from == "centroid" and abs(d.friction - 0.3) < 1e-12
          and w.panel is None, f"height {d.height_mm}, from {d.height_from}, friction {d.friction}")
    w.edit_run_settings()
    pump(0.3)
    rs = w.panel
    title_ok = rs.header.findChildren(type(rs.header).__mro__[0])  # noqa: F841
    rs.t.setValue(0.75)
    rs._ok()
    pump(0.3)
    tx = tree_texts(w)
    check("D5 Result Options: the solution time after impact, kept in the drop set-up",
          isinstance(rs, ip.RunSettingsPanel) and abs(st.drop.time_after_impact_ms - 0.75) < 1e-12 and
          any(t.startswith("Result Options (0.75 ms after impact") for t in tx), " | ".join(t for t in tx if "Result" in t))
    st.fixtures.append(model.Fixture(name="left over", kind="fixed", faces=[w.tess.faces[0]]))
    iss = w._preflight()
    check("D6 a fixture left in a drop study is refused before the run",
          any("no fixtures or external loads" in i for i in iss), " / ".join(iss)[:200])
    st.fixtures.clear()
    w._rebuild_tree()
    # ---- D7 the result animation draws the target
    src = os.path.join(HERE, "_out", "impact")
    if os.path.isdir(os.path.join(src, "drop_radioss")):
        mesh = mesher.MeshData(os.path.join(src, "drop", "mesh.npz"))
        m = materials.get("Aluminum 6061-T6")
        st2 = model.Study(name="drop", type="drop")
        st2.geometry = model.Geometry(kind="box", dims={"x": 20, "y": 20, "z": 40})
        st2.bodies = [model.BodySetup(tag=t_, name=nm, material=m.to_dict()) for t_, nm in zip(mesh.bodies, mesh.body_names)]
        st2.drop = model.DropSetup(use_velocity=True, impact_velocity=40.0, friction=0.2)
        st2.run = model.RunSettings(end_time_ms=0.25, frames=25, self_contact=False)
        w.study, w.mesh = st2, mesh
        wd = os.path.join(src, "drop_radioss")
        w.workdir = lambda: wd
        w._load_results()
        w.show_results()
        t_res = time.time()                       # the frames are read in a worker first (close-out C3: the window
        while w.results_panel is None and time.time() - t_res < 120:      # keeps answering), then the results open
            pump(0.1)
        pump(1.0)
        g = glyphs(w)
        flat = [n for n, a in g.items() if np.ptp(np.asarray(a.GetBounds()).reshape(3, 2), axis=1).min() < 1e-6]
        check("D7 the result animation draws the target", len(flat) >= 1, f"{len(g)} symbols, flat: {flat}")
        w.grab().save(os.path.join(OUT, "d7_results.png"))
        w.close_results()
        del w.workdir
    else:
        check("D7 the result animation draws the target", False, "no stored drop result (tests/bench_impact.py)")
    # ---- D8 an impact study
    w.dirty = False
    w.load_example("ball")
    t0 = time.time()
    while w.tess is None and time.time() - t0 < 180:
        pump(0.2)
    pump(0.5)
    vis = {n: a.isVisible() for n, a in (("Fixtures", w.b_fix.tb_action), ("External Loads", w.b_loads.tb_action),
                                         ("Initial Velocity / Floor", w.a_impact), ("Drop Test Setup", w.a_drop))}
    check("D8 an impact study offers fixtures, loads, initial velocity / floor - and no drop set-up",
          w.study.type == "impact" and vis["Fixtures"] and vis["External Loads"] and vis["Initial Velocity / Floor"]
          and not vis["Drop Test Setup"], str(vis))
    # ---- D9 (B5, 2026-12-14) such a study with a fixture and a load is cross-checked: the window's check starter
    # accepts it (it used to say "fixtures and loads are not modelled by the cross-check solver")
    from dataclasses import asdict
    from solverstudio.modules.impact import explicit
    st9 = w.study
    f0 = w.tess.faces[0]
    st9.fixtures.append(model.Fixture(kind="fixed", faces=[f0], name="D9 fixed"))
    st9.loads.append(model.Load(kind="pressure", faces=[w.tess.faces[-1]], value=1.0, curve="ramp_hold",
                                rise_ms=0.1, name="D9 pressure"))
    ext = float(np.ptp(w.tess.nodes, axis=0).max())
    m9 = mesher.run_mesher(asdict(st9.geometry), "mesh", ext / 6.0, 0.5, os.path.join(OUT, "d9_mesh"))
    w.mesh = m9
    try:
        md = explicit._setup(st9, m9)
        why = f"{int(md.fix.any(axis=1).sum())} fixed nodes, {len(md.pressures)} pressure load(s)"
        good = md.fix.any() and len(md.pressures) == 1
    except explicit.Unsupported as e:
        why, good = f"refused: {e}", False
    w._start_crosscheck(os.path.join(OUT, "d9_none"))       # no OpenRadioss result: the check must not say unsupported
    pump(0.3)
    started = w.cross is not None and w.cross[0] in ("running", "failed")
    check("D9 an impact study with a fixture and a load goes to the cross-check (not refused)", good and started,
          f"{why}; banner {w.cross[0] if w.cross else None}")
    if w._run is None and w.cross and w.cross[0] == "running":
        t0 = time.time()
        while w.cross[0] == "running" and time.time() - t0 < 300:      # let the check's thread end (no result to read)
            pump(0.5)
    st9.fixtures.pop()
    st9.loads.pop()
    w.dirty = False
    check("no warnings", not [m_ for m_ in msgs if m_[0] in ("warning", "critical")], str(msgs)[:300])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
