"""GUI smoke: the shell study (P1) through the real workspace, real windows.

A steel strip 200 x 20 x 2 mm (box), nu 0 so beam theory is exact.
  G1 New Study lists 'Shells'; the Shell Faces panel picks the top face, Measure gives t = V / A = 2 mm
  G2 static run: end face Fixed, a 1 N force on the free end face: CalculiX, Kratos and Elmer, VERIFIED; tip
     deflection within 1.5 % of F L^3 / 3 E I; the results show the solver's own face stress and the displacement
  G3 frequency run: modes as results fields, VERIFIED, mode 1 within 2 % of beam theory
  G4 buckling run (end force pushing): Elmer not used, CalculiX + Kratos VERIFIED, within 2 % of Euler
  G5 issues: a shell study without faces is refused before it runs, with the reason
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
    check("no crashes", not crashes, "; ".join(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    for x in (ws, ws2):
        x.dirty = False
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
