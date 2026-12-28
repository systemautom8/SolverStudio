"""Window check: Flow Pressure in the real workspace, on Flow folders with a known pressure (tests/flow_folder.py). A
steel bar 10 x 10 x 40 mm, held at one end, a duct with p = 1000 + 50 z Pa along its upper face: 0.8 N in all.

W1 the panel shows the fluid, the density and the verdict of the chosen Flow study, and hands over that density
W2 a folder without a record asks for the density; a gas folder asks for the pressure outside the wall (101,325 Pa at
   first); what was typed is forgotten when another folder is chosen
W3 a part in the wrong place and an empty folder are refused when the panel is closed with OK
W4 run on an air flow: VERIFIED, reaction 0.8 N within 0.5 % (the exact sum of a linear pressure; it was 829 times
   that), under the banner what the load is made of, the same in the report
W5 the Flow study run again: the kept results are no longer taken for current, and the page says so
W6 a Flow study that is UNVERIFIED: the banner and the tree say so (the banner was green)
W7 adaptive mesh refinement with a flow pressure is refused before the run (the run failed after meshing)
W8-W10 two-way, the coupling itself replaced by fixed answers: not at rest -> NOT CONVERGED; the two flow solvers
   disagree -> UNVERIFIED (both were green); at rest and confirmed -> VERIFIED
Pictures: tests/_out/gui_flow_pressure/*.png
"""
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("QT_QPA_FONTDIR", os.path.join(os.environ.get("WINDIR", "C:/Windows"), "Fonts"))  # (else boxes)
import flow_folder as ff  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "gui_flow_pressure")


def _coupled(study, converged, cross):
    """What fsi.run_coupling hands back, without solving a flow: 2000 Pa everywhere."""
    from solverstudio.core.mesher import MeshData
    n = len(MeshData(_coupled.mesh).nodes)
    h = [dict(iteration=1, max_disp=0.01, change=0.01, goals={}),
         dict(iteration=2, max_disp=0.01, change=1e-6 if converged else 0.004, goals={})]
    word = "converged" if converged else "NOT converged"
    return dict(info=dict(history=h, converged=converged, unsettled="", flow_dir="", solver="scikit-fem",
                          text=f"Two-way coupling: {word} after 2 flow + structure iterations",
                          settings=dict(study.fsi, tol=0.01),
                          flow_cross=(cross, [], 0.11 if cross == "disagree" else 0.01, "SU2 on its mesh")),
                pfield=[0.002] * n)


# (functions of this file by name: a worker thread hands them to a process of its own)
def swinging(study, mesh_path, workdir, solver, log=None):
    _coupled.mesh = mesh_path
    return _coupled(study, False, "verified")


def disputed(study, mesh_path, workdir, solver, log=None):
    _coupled.mesh = mesh_path
    return _coupled(study, True, "disagree")


def settled(study, mesh_path, workdir, solver, log=None):
    _coupled.mesh = mesh_path
    return _coupled(study, True, "verified")


def main():
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QApplication, QLabel, QMessageBox

    from solverstudio.core import materials
    from solverstudio.gui import export, main as gm, structural_ws as sw
    from solverstudio.modules.structural import fsi, model as sm
    os.makedirs(OUT, exist_ok=True)
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs, bad = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (
            msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])), QMessageBox.Ok)[1]))

    def check(tag, ok, text=""):
        print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
        if not ok:
            bad.append(tag)

    def pump(cond, timeout):
        t0 = time.time()
        while not cond() and time.time() - t0 < timeout:
            app.processEvents()
            time.sleep(0.03)
        return cond()

    fold = lambda n: os.path.join(OUT, n)                                                        # noqa: E731
    duct, line = ff.box([-5, 5, 0], [5, 15, 40], 2.0), lambda X: 1000.0 + 50.0 * X[:, 2]
    air = ff.write(fold("air"), duct, line, density=1.204, fluid="Air", worst=0.018,
                   forces=((0, -0.8, 0), (0, 0, 0.013)))
    mute = ff.write(fold("mute"), duct, line, density=870.0, record=False, case=False)
    gas = ff.write(fold("gas"), duct, lambda X: 101325.0 + line(X), gas=101325.0)
    far = ff.write(fold("far"), ff.box([-5, 17, 0], [5, 27, 40], 2.0), line)
    poor = ff.write(fold("poor"), duct, line, cross="disagree", worst=0.12)
    os.makedirs(fold("empty"), exist_ok=True)

    w = gm.MainWindow()
    w.resize(1500, 950)
    w.show()
    st = sm.StructStudy(name="Wetted bar", type="static", mesh_size=3.0,
                        material=materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict())
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 40}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, fold("bar"))
    w._add(ws, st.name, "load")
    pump(lambda: ws.tess is not None, 300)
    top, root = ws.tess.find_face([0, 5, 20]), ws.tess.find_face([0, 0, 0])
    st.fixtures.append(sm.Fixture("fixed", [root]))

    def panel(folder, name):
        p = sw.FlowPressurePanel(ws)
        ws.show_panel(p)
        p.faces.set_faces([top])
        p.dir.setText(folder)
        app.processEvents()
        p.grab().save(fold(f"panel_{name}.png"))
        return p

    def said(p):
        return getattr(p, "info", QLabel("")).text()

    def ok_or_why(p):
        try:
            p.apply()
            return ""
        except ValueError as e:
            return str(e)

    p = panel(air, "air")
    check("W1a", "Air, 1.204" in said(p) and "VERIFIED" in said(p) and "0.013 N" in said(p),
          f"panel on an air flow: {said(p)[:330]}")
    why = ok_or_why(p)
    check("W1b", not why and abs(float(st.pfield_src.get("rho") or 0) - 1.204) < 1e-9, f"density handed over: "
          f"{st.pfield_src.get('rho')} kg/m3 {why}")
    p = panel(mute, "no_record")
    why = ok_or_why(p)
    check("W2a", p.rho.isVisibleTo(p) and "density" in why,
          f"no record: density field shown, OK says: {why or 'accepted'}")
    p.rho.setValue(870.0)
    p.dir.setText(gas)
    out = getattr(p, "p_out", None)
    if out is not None:
        out.setValue(120000.0)
    p.dir.setText(mute)
    p.dir.setText(gas)
    check("W2c", p.rho.value() == 0 and out is not None and out.value() == 101325.0,
          f"another folder chosen: density back to {p.rho.value():g}, outside pressure to "
          f"{'NO SUCH FIELD' if out is None else format(out.value(), 'g')}")
    p = panel(gas, "gas")
    out = getattr(p, "p_out", None)
    check("W2b", out is not None and out.isVisibleTo(p) and out.value() == 101325.0 and not p.rho.isVisibleTo(p),
          "gas: the pressure outside the wall is asked for" +
          (f", {out.value():,.0f} Pa" if out is not None else ": NO SUCH FIELD"))
    why = ok_or_why(panel(far, "far"))
    check("W3a", "12 mm" in why, f"part 12 mm away: {why or 'accepted'}")
    why = ok_or_why(panel(fold("empty"), "empty"))
    check("W3b", bool(why), f"empty folder: {why or 'accepted'}")

    def run(src, tag, two=None, timeout=600):
        ws.close_panel()
        st.pfield_src, st.fsi = {"kind": "flow", "dir": src, "rho": 998.0}, dict(two or {})
        st.loads = [sm.Load("pressure_field", [top], 1.0, [0, 0, -1], "Pressure from Flow study")]
        ws._changed()
        n = len(msgs)
        ws.run()
        pump(lambda: ws.results_panel is not None or len(msgs) > n, timeout)
        if ws.results_panel is None:
            check(tag, False, f"the run gave no result: {msgs[n:]}")
            return None
        app.processEvents()
        w.grab().save(fold(f"{tag}.png"))
        ws.results_panel.grab().save(fold(f"{tag}_page.png"))
        return " | ".join(lab.text() for lab in ws.results_panel.findChildren(QLabel))

    page = run(air, "W4")
    if page is not None:
        got = [float(np_.sum()) for np_ in (abs(r.reaction) for r in ws.results)]
        rows = {k: v for k, v, _s in ws.verdict[2]}
        R = rows.get("reaction force (N)") or [0.0]
        check("W4a", ws.verdict[0] == "verified" and all(abs(v / 0.8 - 1) < 0.005 for v in R),
              f"air flow: {ws.verdict[0]}, reactions " + ", ".join(f"{v:.5g}" for v in R) +
              f" N (exact 0.8; {len(got)} solvers)")
        check("W4b", all(t in page for t in ("Air, 1.204", "The Flow study is VERIFIED", "not the drag")),
              "page: the fluid, the Flow study's verdict and what is left out")
        html = export.report_html(ws.results_panel, [])
        check("W4c", "Pressure from the Flow study" in html and "Air, 1.204" in html, "the report says the same")
        key = ws._results_key()
        time.sleep(0.05)
        ff.write(fold("air"), duct, lambda X: 2 * line(X), density=1.204, fluid="Air")
        ws.hide()                                                    # to the tab of the Flow study and back again
        app.processEvents()
        ws.show()
        app.processEvents()
        w.grab().save(fold("W5.png"))
        page = " | ".join(lab.text() for lab in ws.results_panel.findChildren(QLabel))
        check("W5", ws._results_key() != key and "run again since" in page, "Flow study run again: kept results "
              f"{'dropped' if ws._results_key() != key else 'STILL TAKEN'}, the page says so: "
              f"{'run again since' in page}")
    page = run(poor, "W6")
    if page is not None:
        tree = ws.tree.topLevelItem(0)
        last = tree.child(tree.childCount() - 1).text(0)
        check("W6", ws.verdict[0] != "verified" and "differ by 12 %" in page and "VERIFIED by" not in page and
              "not verified" in last, f"Flow study UNVERIFIED: {ws.verdict[0]}, tree '{last}'")
    st.adaptive = True
    issues = ws.preflight()[0]
    st.adaptive = False
    check("W7", any("daptive" in i for i in issues), f"adaptive refinement: {issues or 'no word before the run'}")

    from flowstudio import model as fmodel
    fst = fmodel.Study(name="duct", type="internal")
    fst.save(fold("duct.flow"))
    two = {"flow_project": fold("duct.flow"), "iterations": 2, "relax": 0.7, "tol": 0.01}
    for tag, fake, want, word, text in (("W8", swinging, "unconverged", "NOT CONVERGED", "wall not at rest"),
                                        ("W9", disputed, "flow", "UNVERIFIED", "flow solvers 11 % apart"),
                                        ("W10", settled, "verified", "VERIFIED by", "at rest, flow confirmed")):
        fsi.run_coupling = fake
        page = run(air, tag, two)
        if page is not None:
            check(tag, ws.verdict[0] == want and word in page, f"two-way, {text}: {ws.verdict[0]}")
    check("no pop-ups", not msgs, str(msgs)[:400])
    print("ALL PASS" if not bad else f"FAIL: {bad}", flush=True)
    os._exit(1 if bad else 0)


if __name__ == "__main__":
    try:
        main()
    except BaseException:  # noqa: BLE001 - a window test ends with its own word, not in Qt's teardown
        import traceback
        traceback.print_exc(file=sys.stdout)
        sys.stdout.flush()
        os._exit(1)
