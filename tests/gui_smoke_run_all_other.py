"""GUI smoke: Study > Run All Studies over the tabs that are not structural, through the real main window.
Tabs, in order: Flow (pipe example - OpenFOAM, then SU2), Flow with its boundary conditions removed (must be listed
as 'not run'), Impact (drop example - OpenRadioss, then the independent explicit solver), Granular (box settle, two
engines), Granular whose solve is made to fail (must be listed as 'failed', queue goes on), Free surface (coarse dam
break, two engines), Free surface with a water block larger than the tank ('not run'), and one structural cantilever
last (so the mixed queue is covered). No pop-up may appear while the queue runs and no question may be asked."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw, dem_ws as dw  # noqa: E402
from solverstudio.gui.sph_ws import SphWorkspace  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.modules.dem import model as dm, run_dem  # noqa: E402
from solverstudio.core import materials  # noqa: E402
from flowstudio.gui import main as fm  # noqa: E402
from impactstudio.gui import main as im  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_run_all_other")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs, asked = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: (asked.append(str(a[2] if len(a) > 2 else a)[:200]),
                                                         QMessageBox.Discard)[1])
    crashes = []
    sys.excepthook = lambda t, v, tb: crashes.append(f"{t.__name__}: {v}")
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(cond, timeout):
        t0 = time.time()
        while not cond() and time.time() - t0 < timeout:
            app.processEvents()
            time.sleep(0.05)
        return cond()

    # ---- Flow: pipe example, and a second one without boundary conditions
    flows = []
    for k in range(2):
        f = fm.MainWindow()
        f.setWindowFlags(Qt.Widget)
        w._add(gm.Banner(f, "Flow (test)", "#2e7d32"), "Flow", "velocity")
        f.dirty = False
        f.load_example("pipe")
        check(f"flow {k + 1} example loaded", pump(lambda f=f: f.tess is not None and len(f.study.boundaries) == 2, 300))
        f.project_path = os.path.join(OUT, f"flow{k + 1}", "pipe.flow")
        os.makedirs(os.path.dirname(f.project_path), exist_ok=True)
        f.study.name = "Q pipe" if k == 0 else "Q pipe no BC"
        flows.append(f)
    flows[1].study.boundaries = []
    # ---- Impact: drop example (shortened)
    imp = im.MainWindow()
    imp.setWindowFlags(Qt.Widget)
    w._add(gm.Banner(imp, "Impact (test)", "#b26a00"), "Impact", "drop")
    imp.dirty = False
    imp.load_example("drop")
    check("impact example loaded", pump(lambda: imp.tess is not None and bool(imp.study.bodies), 300))
    imp.project_path = os.path.join(OUT, "impact", "drop.impact")
    os.makedirs(os.path.dirname(imp.project_path), exist_ok=True)
    imp.study.name = "Q drop"
    imp.study.drop.gravity_dir = [0.0, 0.0, -1.0]
    imp.study.drop.time_after_impact_ms = 0.2
    imp.study.mesh.size_mm = 5.0
    imp.study.run.frames = 20
    # ---- Granular: one that runs, one that fails
    rho, E, nu, _e, _mu = dm.MATERIALS["Glass beads"]
    dems = []
    for name in ("Q beads", "Q beads broken"):
        st = dm.DemStudy(name=name, geometry={"kind": "box", "path": "", "dims": {"x": 30, "y": 30, "z": 60},
                                              "scale_to_mm": 1.0},
                         count=300, diameter_mm=3.0, density=rho, young=E, poisson=nu, restitution=0.6, friction=0.5,
                         end_time=0.4, frames=20)
        d = dw.DemWorkspace(st, os.path.join(OUT, name.replace(" ", "_")))
        d.setWindowFlags(Qt.Widget)
        w._add(d, name, "body")
        dems.append(d)
    check("granular geometry loaded", pump(lambda: all(d.tess is not None for d in dems), 300))
    real_dem = run_dem.run

    def dem_or_break(engine, study, workdir, *a, **k):
        if study.name == "Q beads broken":
            raise RuntimeError("deliberate failure for the queue test")
        return real_dem(engine, study, workdir, *a, **k)
    run_dem.run = dem_or_break
    # ---- Free surface: one that runs, one that cannot
    sphs = []
    for k, title in enumerate(("Tank 1", "Tank 2")):
        s = SphWorkspace(os.path.join(OUT, f"tank{k + 1}"), name=title)
        w._add(s, title, "velocity")
        s.p.update(dx=0.05, tf=0.8, out_dt=0.02)
        sphs.append(s)
    sphs[1].p["block_w"] = 5.0                          # does not fit in the tank: listed, not run
    # ---- one structural study at the end
    steel = materials.get(materials.DEFAULT).to_dict()
    sst = sm.StructStudy(name="Q static", type="static", material=steel)
    sws = sw.StructuralWorkspace(sst, {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 60}, "scale_to_mm": 1.0},
                                 os.path.join(OUT, "Q_static"))
    w._add(sws, "Q static", "load")
    check("structural geometry loaded", pump(lambda: sws.tess is not None, 300))
    sst.fixtures.append(sm.Fixture("fixed", [sws.tess.find_face([0, 0, 0])]))
    sst.loads.append(sm.Load("force", [sws.tess.find_face([0, 0, 60])], 100.0, [0, -1, 0]))
    sws._changed()

    msgs.clear()
    asked.clear()
    t0 = time.time()
    w.run_all(show_summary=True)
    check("queue started", w._queue is not None)
    pump(lambda: w._queue is None, 7000)        # (two flow examples with SU2: 46 min on an idle PC, over 50 when busy)
    run_dem.run = real_dem
    print(f"queue took {time.time() - t0:.0f} s")
    for r in w.queue_rows:
        print(f"    {r[0]:16s} {r[1]:42s} {r[2][:110]}  [{r[3]:.0f} s]")
    rows = {r[0]: r for r in w.queue_rows}
    want = ["Q pipe", "Q pipe no BC", "Q drop", "Q beads", "Q beads broken", "Tank 1", "Tank 2", "Q static"]
    check("queue finished, all tabs listed in order", w._queue is None and [r[0] for r in w.queue_rows] == want,
          str([r[0] for r in w.queue_rows]))
    if set(want) <= set(rows):
        # the queue must wait for SU2 and report the Flow tab's own verdict, whichever it is (the verdict itself is
        # the subject of the flow benchmarks, not of this test)
        check("flow ran, SU2 compared, the queue reports what the Flow tab shows",
              flows[0].cross[0] in ("verified", "disagree") and rows["Q pipe"][1] == gm.MainWindow.WORDS[flows[0].cross[0]]
              and "largest difference" in rows["Q pipe"][2] and flows[0].results_panel is not None,
              f"{rows['Q pipe'][1]}, {rows['Q pipe'][2]}")
        check("flow without boundary conditions listed, not run",
              rows["Q pipe no BC"][1] == "not run" and "inlet" in rows["Q pipe no BC"][2].lower(), rows["Q pipe no BC"][2][:90])
        check("impact ran and its second solver was compared",
              rows["Q drop"][1] in ("VERIFIED", "UNVERIFIED - solvers disagree") and imp.frames is not None
              and imp.cross[0] in ("verified", "disagree"), f"{rows['Q drop'][1]} / {imp.cross[0] if imp.cross else None}")
        check("the queue reports exactly what the Impact tab shows",
              rows["Q drop"][1] == gm.MainWindow.WORDS[imp.cross[0]])
        check("granular verified", rows["Q beads"][1] == "VERIFIED" and dems[0].verdict[0] == "verified"
              and "2 engine(s)" in rows["Q beads"][2], rows["Q beads"][2])
        check("granular failure listed, queue went on", rows["Q beads broken"][1] == "failed"
              and "deliberate failure" in rows["Q beads broken"][2] and not getattr(dems[1], "_quiet", False))
        # the banner lives on the results panel of a parametric tab
        rp_ = getattr(sphs[0], "results_panel", None)
        ban = rp_.ban.text() if rp_ is not None else str(getattr(sphs[0], "outcome", ""))
        check("free surface verified", rows["Tank 1"][1] == "VERIFIED" and "VERIFIED" in ban
              and "UNVERIFIED" not in ban, rows["Tank 1"][2])
        check("oversize water block listed, not run", rows["Tank 2"][1] == "not run" and "fit inside" in rows["Tank 2"][2])
        check("structural study still runs in the mixed queue", rows["Q static"][1] == "VERIFIED")
    check("no pop-ups and no questions during the queue", not msgs and not asked, str(msgs)[:300] + str(asked)[:200])
    check("hooks are cleared", all(getattr(x, "_queue_cb", None) is None for x in flows + [imp]))
    d = getattr(w, "_queue_dialog", None)
    check("summary dialog", d is not None and d.isVisible())
    if d is not None:
        w.grab().save(os.path.join(OUT, "main.png"))
        d.grab().save(os.path.join(OUT, "summary.png"))
        d.close()
    # by hand, a failed granular run shows its pop-up again
    run_dem.run = dem_or_break
    dems[1].run()
    check("pop-up is back outside the queue", pump(lambda: any(m[0] == "warning" for m in msgs), 300))
    run_dem.run = real_dem
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
