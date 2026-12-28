"""GUI smoke: Impact tab second-solver cross-check, run from the window on stored OpenRadioss results.

  X1 the I3 drop test (needs tests/bench_impact.py drop first; skipped with a note when its result is absent)
  X2 B5 loads and fixtures: L1 bar (fixed end, rollers, step force)       -> verified, rows shown in the banner
  X3 B5 contact between two bodies: C1 two-bar impact                    -> verified, a momentum row per body
  X4 B5 erosion: E1 cube (published-style failure set, debris off)       -> verified, first-deletion row scored,
                                                                            eroded share shown as "not scored"
  X5 still refused before any run: a study where nothing acts (no floor, load, gravity, contact) -> NOT CROSS-CHECKED
  X6 a brittle body, the glass cube of tests/bench_brittle.py B1        -> verified, first break scored (refused until
                                                                            2026-12-25)
X2-X4 need tests/bench_impact_b5.py (loads contact erosion) first, X6 tests/bench_brittle.py cube.
"""
import os
import subprocess
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from impactstudio import materials, model, mesher, jc  # noqa: E402
from impactstudio.gui import main as im  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "_out", "impact")
sys.path.insert(0, HERE)
import bench_impact_b5 as b5  # noqa: E402


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: QMessageBox.Ok))
    w = im.MainWindow()
    w.resize(1500, 900)
    w.show()
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def cross(st, mesh, wd, png):
        w.study, w.mesh = st, mesh
        w.workdir = lambda: wd
        w.cross = None
        w._load_results()
        w.show_results()
        w._start_crosscheck(wd)
        t0 = time.time()
        while w.cross is None or w.cross[0] == "running":
            app.processEvents()
            time.sleep(0.1)
            if time.time() - t0 > 1200:
                return ("timeout", [], "")
        app.processEvents()
        for row in w.cross[1]:
            print("     ", row, flush=True)
        w.grab().save(os.path.join(b5.OUT, png))
        return w.cross

    # ---- X1 the I3 drop
    if os.path.isdir(os.path.join(OUT, "drop_radioss")):
        mesh = mesher.MeshData(os.path.join(OUT, "drop", "mesh.npz"))
        m = materials.get("Aluminum 6061-T6")
        st = model.Study(name="drop", type="drop")
        st.geometry = model.Geometry(kind="box", dims={"x": 20, "y": 20, "z": 40})
        st.bodies = [model.BodySetup(tag=t, name=nm, material=m.to_dict())
                     for t, nm in zip(mesh.bodies, mesh.body_names)]
        st.drop = model.DropSetup(use_velocity=True, impact_velocity=40.0, friction=0.2)
        st.run = model.RunSettings(end_time_ms=0.25, frames=25, self_contact=False)
        c = cross(st, mesh, os.path.join(OUT, "drop_radioss"), "gui_x1.png")
        rp = w.results_panel
        vid = rp.export_video(os.path.join(b5.OUT, "drop.mp4"))
        rp.play.setChecked(True)
        pause = rp.play.toolTip() == "Pause"
        rp.play.setChecked(False)
        check("X1v video of the drop over time; Play shows Pause while it plays", vid is not None and
              os.path.getsize(vid) > 2000 and pause and rp.play.toolTip() == "Play", f"{vid}, pause {pause}")
        check("X1 I3 drop test: a verdict with the floor rows", c[0] in ("verified", "disagree", "unsupported")
              and w.results_panel.cross_lab.isVisible(), f"{c[0]} - {c[2]}")
    else:
        print("X1 skipped: tests/_out/impact/drop_radioss absent (run tests/bench_impact.py drop)", flush=True)

    # ---- X2 loads and fixtures (L1)
    need = [os.path.join(b5.OUT, d, "radioss", "model_0001.out") for d in ("l1", "c1", "e1")]
    if not all(os.path.isfile(p) for p in need):        # X2 to X4 check runs of that benchmark: made here when absent
        print("running tests/bench_impact_b5.py first (its results are not on this machine)", flush=True)
        subprocess.run([sys.executable, os.path.join(HERE, "bench_impact_b5.py")], cwd=os.path.dirname(HERE), stdout=subprocess.DEVNULL)
    mesh = mesher.MeshData(os.path.join(b5.OUT, "bar_mesh", "mesh.npz"))
    fc = b5.box_faces(mesh)
    bb = mesh.bodies[0]
    st = model.Study(name="L1", type="dynamic")
    st.geometry = model.Geometry(kind="box", dims={"x": 10, "y": 10, "z": b5.L_BAR})
    st.bodies = [model.BodySetup(tag=bb, name=mesh.body_names[0], material=materials.get(b5.STEEL).to_dict())]
    st.fixtures = [model.Fixture(kind="fixed", faces=[fc[(bb, "lo", 2)]], name="fixed end")]
    st.fixtures += [model.Fixture(kind="roller", faces=[fc[(bb, s, ax)]], name=f"roller {s}{'xy'[ax]}")
                    for s in ("lo", "hi") for ax in (0, 1)]
    st.loads = [model.Load(kind="force", faces=[fc[(bb, "hi", 2)]], value=10000.0, direction=[0.0, 0.0, -1.0],
                           curve="constant", rise_ms=0.5, name="force constant")]
    st.run = model.RunSettings(end_time_ms=0.08, frames=200, self_contact=False, auto_mass_scaling=False, debris=False)
    c = cross(st, mesh, os.path.join(b5.OUT, "l1", "radioss"), "gui_x2_loads.png")
    labs = [r_[0] for r_ in c[1]]
    html = w.results_panel.cross_lab.text()
    check("X2 loads and fixtures: verified, energy and displacement rows in the banner",
          c[0] == "verified" and "Peak displacement (mm)" in labs and "VERIFIED" in html, f"{c[0]} - {c[2]}")

    # ---- X3 contact between bodies (C1)
    mesh = mesher.MeshData(os.path.join(b5.OUT, "two_bars_mesh", "mesh.npz"))
    st, striker, struck, names = b5.contact_study(mesh)
    c = cross(st, mesh, os.path.join(b5.OUT, "c1", "radioss"), "gui_x3_contact.png")
    labs = [r_[0] for r_ in c[1]]
    check("X3 contact between two bodies: verified, a momentum row per body",
          c[0] == "verified" and sum(lab.startswith("Momentum of") for lab in labs) == 2, f"{c[0]} - {c[2]}")

    # ---- X4 erosion (E1)
    mesh = mesher.MeshData(os.path.join(b5.OUT, "cube_mesh", "mesh.npz"))
    name = "B5 test metal (E1)"
    jc.FAIL[name] = dict(D=b5.D_TEST, eps0=1.0, src="B5 benchmark constants")
    mat = materials.Material(name, 7850, 200.0, 0.3, 300.0, 450.0, 0.9, 1.0)
    st = b5.cube_study("E1", mesh, False, 0.9, mat)
    c = cross(st, mesh, os.path.join(b5.OUT, "e1", "radioss"), "gui_x4_erosion.png")
    rows = {r_[0]: r_ for r_ in c[1]}
    html = w.results_panel.cross_lab.text()
    check("X4 erosion: verified, first deletion scored, eroded share shown (not scored)",
          c[0] == "verified" and "First element deleted at (ms)" in rows and
          any(k.startswith("Eroded elements") and v[4] is None for k, v in rows.items()) and "shown" in html,
          f"{c[0]} - {c[2]}")

    # ---- X5 refused up front
    idle = model.Study(name="idle", type="impact")
    idle.bodies = [model.BodySetup(tag=bb_.tag, name=bb_.name, material=materials.get(b5.STEEL).to_dict())
                   for bb_ in st.bodies]
    w.study = idle
    w._start_crosscheck(os.path.join(b5.OUT, "e1", "radioss"))
    app.processEvents()
    check("X5 nothing acting: NOT CROSS-CHECKED, never run",
          w.cross[0] == "unsupported" and "nothing acts" in w.cross[2], f"{w.cross[2]}")

    # ---- X6 a brittle body
    import bench_brittle as br
    wd = os.path.join(br.OUT, "b1_tension")
    if os.path.isfile(os.path.join(wd, "radioss", "model_0001.out")):
        mesh = mesher.MeshData(os.path.join(wd, "mesh", "mesh.npz"))
        st = br.cube_study("b1_tension", mesh, +1, 0.02, 0.45, materials.get("Glass (soda-lime), elastic").to_dict())
        c = cross(st, mesh, os.path.join(wd, "radioss"), "gui_x6_brittle.png")
        rows = {r_[0]: r_ for r_ in c[1]}
        check("X6 brittle body: verified, the first break scored", c[0] == "verified" and
              rows.get("First element deleted at (ms)", [None] * 5)[4] is not None and
              "breaks only where it is pulled" in w.results_panel.checks_lab.text(), f"{c[0]} - {c[2]}")
    else:
        print("X6 skipped: run tests/bench_brittle.py cube first", flush=True)
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
