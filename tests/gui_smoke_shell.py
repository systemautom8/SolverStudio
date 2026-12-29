"""GUI smoke: the shell study (P1) through the real workspace, real windows.

A steel strip 200 x 20 x 2 mm (box), nu 0 so beam theory is exact.
  G1 New Study lists 'Shells'; the Shell Faces panel picks the top face, Measure gives t = V / A = 2 mm
  G2 static run: end face Fixed, a 1 N force on the free end face: CalculiX, Kratos and Elmer, VERIFIED; tip
     deflection within 1.5 % of F L^3 / 3 E I; the results show the solver's own face stress and the displacement
  G3 frequency run: modes as results fields, VERIFIED, mode 1 within 2 % of beam theory
  G4 buckling run (end force pushing): Elmer not used, CalculiX + Kratos VERIFIED, within 2 % of Euler
  G5 issues: a shell study without faces is refused before it runs, with the reason
  G6 frame (an L of two 20 x 20 bars, a STEP): Model as Frame, static: Kratos + Elmer VERIFIED (CalculiX left out
     for rectangles, said in the log), free end within 1 % of Euler-Bernoulli, beam stress shown
  G7 a frame that no installed solver can run (the others switched off) says so
  review 2026-12-24: the toolbar has Shell Faces; the Solvers panel lists the shell solvers; before set-up the tree
     lists the installed ones; the Mesh panel's automatic size is the shell's; a fine shell size is not refused by the
     solid's estimate (an absurd one is, as shell elements); a solver without stress shows none (field, min / max,
     CSV empty); no mesh convergence check; the report names shell elements; the mode video swings (cycle); a
     free-free frequency study is not refused for having no fixture; Frame keeps the shell picks
"""
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_shell")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    from solverstudio.gui import main as gm, structural_ws as sw, shell_gui
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    import traceback

    def hook(t, v, tb):
        crashes.append(f"{t.__name__}: {v}")
        traceback.print_exception(t, v, tb)
    sys.excepthook = hook
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(sec=0.2):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.02)

    def run_and_wait(ws, limit=900):
        n0 = len(msgs)
        ws.results_panel = None
        ws.run()
        t0 = time.time()
        while ws.results_panel is None and not any(m[0] in ("warning", "critical") for m in msgs[n0:]) \
                and time.time() - t0 < limit:
            pump(0.2)
        return ws.results_panel

    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    cat = [k for _g, k, *_r in gm.CATALOG]
    mat = materials.Material("Steel, nu 0 (beam theory exact)", 7850, 210.0, 0.0, 0, 0, 0).to_dict()
    st = sm.StructStudy(name="Shell strip", type="shell", material=mat)
    geo = {"kind": "box", "path": "", "dims": {"x": 200, "y": 20, "z": 2}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "strip"))
    w._add(ws, st.name, "material")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        pump(0.1)
    T = ws.tess
    fc = {f: T.nodes[T.face_tris([f])].reshape(-1, 3).mean(0) for f in T.faces}
    near = lambda p: min(fc, key=lambda f: np.linalg.norm(fc[f] - np.asarray(p, float)))   # noqa: E731
    top, x0, x1 = near([0, 0, 2]), near([-100, 0, 1]), near([100, 0, 1])
    p = shell_gui.ShellPanel(ws)
    ws.show_panel(p)
    for f in (top,):
        p.faces.toggle(f)
    p._measure()
    tm = p.t.value()
    p.apply()
    ws._panel_done(True)
    check("G1 New Study lists Shells; panel picks the top face; Measure gives 2 mm",
          "shell" in cat and st.shell.get("faces") == [top] and abs(tm - 2.0) < 1e-3,
          f"faces {st.shell.get('faces')}, t {tm:g} mm")
    st.fixtures = [sm.Fixture("fixed", [x0], "Fixed")]
    st.loads = [sm.Load("force", [x1], 1.0, [0, 0, -1], "Force")]
    st.mesh_size = 0.0                   # the automatic shell size (study.auto_size)
    ws._changed()
    from PySide6.QtWidgets import QToolBar
    from solverstudio.modules.shells import study as shs, run as shr
    tb = [a.text() for t_ in ws.findChildren(QToolBar) for a in t_.actions()]
    spn = sw.SolverPanel(ws)
    listed = set(spn.checks)
    enabled = {n for n, c in spn.checks.items() if c.isEnabled()}
    spn.deleteLater()
    auto_ok = abs(ws.auto_mesh_size() - shs.auto_size(ws.tess, st.shell["faces"], st.shell["t"])) < 1e-12
    st.mesh_size = 0.3                   # 44 k shells: fine (the solid estimate said 2.5 M tetrahedra)
    fine = [i for i in ws.preflight()[0] if i.startswith("Mesh:")]
    st.mesh_size = 0.001
    absurd = [i for i in ws.preflight()[0] if i.startswith("Mesh:")]
    st.mesh_size = 0.0
    check("review: Shell Faces button, shell solvers listed, shell automatic size, shell element limit",
          "Shell Faces" in tb and listed == set(shr.ADAPTERS) and enabled == set(shs.available(st)) and auto_ok
          and not fine and len(absurd) == 1 and "shell elements" in absurd[0],
          f"toolbar {tb}, listed {sorted(listed)}, enabled {sorted(enabled)}, auto {auto_ok}, fine {fine}, "
          f"absurd {absurd[:1]}")
    rp = run_and_wait(ws)
    E, L, b, t = 210000.0, 200.0, 20.0, 2.0
    I = b * t ** 3 / 12
    if rp is None:
        check("G2 static run", False, f"no results: {msgs[-3:]}")
    else:
        status, names, rows, worst = ws.verdict
        tip = np.flatnonzero(np.abs(ws.mesh.nodes[:, 0] - 100) < 1e-6)
        w_ = [-float(r.disp[tip, 2].mean()) for r in ws.results]
        ex = L ** 3 / (3 * E * I)
        fields = [rp.field.itemData(i) for i in range(rp.field.count())]
        rp.field.setCurrentIndex(rp.field.findData("vm"))
        rp.redraw()
        pump(0.5)
        vm_ok = all(r.vm is not None and np.allclose(rp.__dict__.get("_vm_cache", {}).get(
            next(iter(rp.__dict__.get("_vm_cache", {})), None), r.vm), r.vm) for r in ws.results[:1])
        check("G2 static: three solvers VERIFIED, tip within 1.5 % of beam theory, face stress and displacement shown",
              status == "verified" and len(names) == 3 and all(abs(x / ex - 1) < 0.015 for x in w_)
              and "vm" in fields and "disp" in fields and vm_ok,
              f"{status} {names}, tip {[round(x, 5) for x in w_]} vs {ex:.5f}, fields {fields}")
        from PySide6.QtWidgets import QPushButton
        from solverstudio.gui import export
        nov = [i for i, r in enumerate(ws.results) if r.vm is None]
        txt = "every solver gave stress"
        good = True
        if nov:
            rp.solver.setCurrentIndex(nov[0])
            rp.field.setCurrentIndex(rp.field.findData("vm"))
            rp.redraw()
            rp.minmax.setChecked(True)
            pl = rp._plot
            csv = rp.export_csv(os.path.join(OUT, "nostress.csv"))
            vals = [ln.rstrip("\n").split(",")[-1] for ln in open(csv, encoding="utf-8").readlines()[2:]] if csv else ["x"]
            good = bool(pl.get("novals")) and "no stress" in pl["label"] and all(v == "" for v in vals)
            txt = f"{ws.results[nov[0]].solver}: '{pl['label']}', CSV values empty {all(v == '' for v in vals)}"
            rp.minmax.setChecked(False)
        conv = [b for b in rp.findChildren(QPushButton) if "Convergence" in b.text()]
        html = export.report_html(rp, [])
        check("review: a solver without stress shows none; no convergence check; report names shell elements",
              good and conv and all(b.isHidden() for b in conv) and "shell elements" in html
              and "tetrahedra" not in html, txt)
    st.shell["analysis"], st.shell["n_modes"] = "frequency", 3
    st.loads = []
    ws._changed()
    rp = run_and_wait(ws)
    if rp is None:
        check("G3 frequency run", False, f"no results: {msgs[-3:]}")
    else:
        status, names, rows, worst = ws.verdict
        f1 = [r.freqs[0] for r in ws.results]
        fex = 1.875104 ** 2 / (2 * math.pi) * math.sqrt(E * I / (7.85e-9 * b * t * L ** 4))
        nmode = sum(1 for i in range(rp.field.count()) if isinstance(rp.field.itemData(i), tuple))
        rp.field.setCurrentIndex(1)
        rp.redraw()
        pump(0.5)
        check("G3 frequency: modes as fields, VERIFIED, mode 1 within 2 %",
              status == "verified" and nmode == 3 and all(abs(f / fex - 1) < 0.02 for f in f1),
              f"{status} {names}, f1 {[round(f, 3) for f in f1]} vs {fex:.3f}, {nmode} mode fields")
        from solverstudio.gui import export
        seen, orig = [], export._frames_factors
        export._frames_factors = lambda t_, n_: (seen.append(t_), orig(t_, n_))[1]
        try:
            vid = export.export_video(rp, os.path.join(OUT, "modes.gif"), frames=4)
        finally:
            export._frames_factors = orig
        fx_was = list(st.fixtures)
        st.fixtures = []
        free = ws.preflight()[0]
        st.fixtures = fx_was
        check("review: the mode video swings through a cycle; a free-free frequency study is not refused",
              seen == ["frequency"] and bool(vid) and not any("fixture" in i.lower() for i in free), f"{seen}, {free}")
    st.shell["analysis"], st.shell["n_modes"] = "buckling", 2
    st.loads = [sm.Load("force", [x1], 1.0, [-1, 0, 0], "Push")]
    ws._changed()
    rp = run_and_wait(ws)
    if rp is None:
        check("G4 buckling run", False, f"no results: {msgs[-3:]}")
    else:
        status, names, rows, worst = ws.verdict
        pex = math.pi ** 2 * E * I / (4 * L ** 2)
        fa = [r.factors[0] for r in ws.results]
        check("G4 buckling: no Elmer, VERIFIED, within 2 % of Euler",
              status == "verified" and not any("Elmer" in n for n in names) and all(abs(x / pex - 1) < 0.02 for x in fa),
              f"{status} {names}, {[round(x, 2) for x in fa]} vs {pex:.2f} N")
    st2 = sm.StructStudy(name="Shell no faces", type="shell", material=mat,
                         fixtures=[sm.Fixture("fixed", [x0])], loads=[sm.Load("force", [x1], 1.0, [0, 0, -1])])
    ws2 = sw.StructuralWorkspace(st2, geo, os.path.join(OUT, "nofaces"))
    w._add(ws2, st2.name, "material")
    t0 = time.time()
    while ws2.tess is None and time.time() - t0 < 300:
        pump(0.1)
    n0 = len(msgs)
    ws2.run()
    pump(0.5)
    said = " ".join(m[1] for m in msgs[n0:])
    check("G5 no shell faces: refused before running, with the reason", "pick the faces" in said.lower()
          and ws2.results_panel is None, said[:160])
    root2 = ws2.tree.topLevelItem(0)
    sol2 = [root2.child(i).text(0) for i in range(root2.childCount()) if root2.child(i).text(0).startswith("Solvers")]
    inst = shs.available(st2)
    check("review: before set-up the tree lists the installed shell solvers", bool(sol2) and (
        ("once the study is set up" in sol2[0] and all(n in sol2[0] for n in inst)) if inst else "none installed" in sol2[0]),
          f"{sol2}")
    from tests.bench_frames import write_step
    os.makedirs(os.path.join(os.path.dirname(OUT), "frames"), exist_ok=True)
    path, _F = write_step("lframe", boxes=[(0, 0, 0, 20, 20, 500), (20, 0, 480, 400, 20, 20)])
    st3 = sm.StructStudy(name="Frame L", type="shell", material=materials.Material(
        "Steel", 7850, 210.0, 0.3, 0, 0, 0).to_dict())
    geo3 = {"kind": "file", "path": path, "scale_to_mm": 1.0}
    ws3 = sw.StructuralWorkspace(st3, geo3, os.path.join(OUT, "frame"))
    w._add(ws3, st3.name, "material")
    t0 = time.time()
    while ws3.tess is None and time.time() - t0 < 300:
        pump(0.1)
    T3 = ws3.tess
    fc3 = {f: T3.nodes[T3.face_tris([f])].reshape(-1, 3).mean(0) for f in T3.faces}
    near3 = lambda p: min(fc3, key=lambda f: np.linalg.norm(fc3[f] - np.asarray(p, float)))   # noqa: E731
    p3 = shell_gui.ShellPanel(ws3)
    ws3.show_panel(p3)
    p3.kind.setCurrentIndex(p3.kind.findData("frame"))
    pump(0.2)
    hidden = not p3.thick_group.isVisible() and p3.fnote.isVisible()
    p3.apply()
    ws3._panel_done(True)
    st3.fixtures = [sm.Fixture("fixed", [near3([10, 10, 0])], "Fixed")]
    st3.loads = [sm.Load("force", [near3([420, 10, 490])], 10.0, [0, 0, -1], "Force")]
    ws3._changed()
    logs = []
    rp3 = run_and_wait(ws3)
    if rp3 is None:
        check("G6 frame run", False, f"no results: {msgs[-3:]}")
    else:
        status, names, rows, worst = ws3.verdict
        Ib, A_, Pf, Lb, hc = 20 ** 4 / 12, 400.0, 10.0, 410.0, 490.0
        exf = Pf * Lb ** 3 / (3 * E * Ib) + Pf * Lb ** 2 * hc / (E * Ib) + Pf * hc / (E * A_)
        tipn = np.flatnonzero(np.linalg.norm(ws3.mesh.nodes - [420, 10, 490], axis=1) < 15)
        wf = [-float(r.disp[tipn, 2].mean()) for r in ws3.results]
        rp3.field.setCurrentIndex(rp3.field.findData("vm"))
        rp3.redraw()
        pump(0.5)
        check("G6 frame: Kratos + Elmer VERIFIED, CalculiX left out, free end within 1 %, stress shown; panel hides "
              "the thickness", status == "verified" and len(names) == 2 and not any("CalculiX" in n for n in names)
              and all(abs(x / exf - 1) < 0.01 for x in wf) and all(r.vm is not None for r in ws3.results) and hidden,
              f"{status} {names}, free end {[round(x, 5) for x in wf]} vs {exf:.5f}")
    # G7 a frame that no installed solver can run (Kratos and Elmer switched off, rectangles in a frequency study)
    st3.shell = dict(st3.shell, analysis="frequency", n_modes=2)
    ws3.disabled = {"Kratos", "Elmer"}
    ws3._changed()
    n0 = len(msgs)
    ws3.run()
    t0 = time.time()
    while not any(m[0] in ("warning", "critical") for m in msgs[n0:]) and time.time() - t0 < 600:
        pump(0.2)
    said = " ".join(m[1] for m in msgs[n0:])
    check("G7 a frame no installed solver can run: the run says why", "No installed solver can run this frame" in said
          and "CalculiX" in said and ws3.results_panel is None, said[:200])
    ws3.disabled = set()
    # Frame keeps the shell picks and thickness of the strip
    p4 = shell_gui.ShellPanel(ws)
    ws.show_panel(p4)
    p4.kind.setCurrentIndex(p4.kind.findData("frame"))
    p4.apply()
    ws.close_panel()
    check("review: OK with Frame keeps the shell faces and thickness", st.shell.get("kind") == "frame"
          and st.shell.get("faces") == [top] and abs(float(st.shell.get("t", 0)) - 2.0) < 1e-9, f"{st.shell}")
    ws3.dirty = False
    check("no crashes", not crashes, "; ".join(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    for x in (ws, ws2):
        x.dirty = False
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
