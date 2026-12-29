"""GUI smoke: two-way fluid-structure coupling through the real workspace (Flow Pressure panel > Two-way coupling).
The elastic tube of bench_fsi (its tube.flow project; written here when bench_fsi.py has not run yet).
Checks: the panel's two-way group (missing project file refused, values stored), the pre-run check, the run (coupling
iterations, then every structural solver under the converged wall pressure), the coupling banner in Results with
its iteration table and the "not cross-checked" statement for the flow, the verdict, the pressure-drop ratio."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402
import bench_fsi as bf  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_fsi")
os.makedirs(OUT, exist_ok=True)


def main():
    import numpy as np
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])),
                                                                          QMessageBox.Ok)[1]))
    crashes = []
    sys.excepthook = lambda t, v, tb: crashes.append(f"{t.__name__}: {v}")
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

    proj = os.path.join(bf.OUT, "tube.flow")
    if not os.path.isfile(proj):                      # bench_fsi.py has not run in this copy yet: write the project
        proj = bf.flow_project()
    ri, ro = bf.R0, bf.R0 + bf.T
    dp_rigid = 32 * bf.MU * bf.U * (bf.L * 1e-3) / (2 * bf.R0 * 1e-3) ** 2
    lame = (1 + bf.NU) * ((1 - 2 * bf.NU) * ri ** 2 + ro ** 2) / (ro ** 2 - ri ** 2)
    E = lame * dp_rigid / bf.X0
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    st = sm.StructStudy(name="Tube wall", type="static", mesh_size=1.2,
                        material=materials.Material("gel", 1000.0, E * 1e-9, bf.NU, 0, 0, 0).to_dict())
    geo = {"kind": "tube", "path": "", "dims": {"ro": ro, "ri": ri, "h": bf.L}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "tube"))
    w._add(ws, st.name, "velocity")
    pump(lambda: ws.tess is not None, 300)
    t = ws.tess
    rad = {q: np.linalg.norm(t.nodes[t.face_nodes([q])][:, :2], axis=1) for q in t.faces}
    bore = min(t.faces, key=lambda q: abs(rad[q].mean() - ri) + 10 * np.ptp(rad[q]))
    ends = [q for q in t.faces if np.ptp(t.nodes[t.face_nodes([q])][:, 2]) < 1e-6]
    st.fixtures.append(sm.Fixture("fixed", ends))
    p = sw.FlowPressurePanel(ws)
    ws.show_panel(p)
    p.faces.set_faces([bore])
    p.two.setChecked(True)                      # (no density typed: it is that of the Flow study's file, 870 kg/m3)
    refused = False
    try:
        p.apply()
    except ValueError as e:
        refused = "Flow study file" in str(e)
    check("two-way without a Flow study file is refused", refused)
    p.proj.setText(os.path.join(OUT, "nothing.flow"))
    missing = False
    try:
        p.apply()
    except ValueError as e:
        missing = "not found" in str(e)
    check("a Flow study file that does not exist is refused", missing)
    p.proj.setText(proj)
    p.it.setValue(10)
    p.relax.setValue(0.8)
    p.ctol.setValue(1.0)
    p.apply()
    said = p.info.text()
    check("the panel shows the fluid of the Flow study's file", f"{bf.RHO:g} kg/m" in said and not p.rho.isVisibleTo(p), said[:160])
    ws.close_panel()
    ws._changed()
    check("coupling stored", st.fsi.get("flow_project") == proj and st.fsi["iterations"] == 10 and abs(st.fsi["tol"] - 0.01) < 1e-12
          and any(l.kind == "pressure_field" and l.faces == [bore] for l in st.loads), str(st.fsi)[:120])
    p2 = sw.FlowPressurePanel(ws)
    check("panel shows the stored coupling again", p2.two.isChecked() and p2.proj.text() == proj and p2.relax.value() == 0.8)
    issues, names = ws.preflight()
    check("ready", not issues and len(names) >= 2, f"{issues} {names}")
    ws.run()
    pump(lambda: ws.results_panel is not None or any(m[0] == "warning" for m in msgs), 16000)   # coupling + SU2, which may diverge and be retried with a limiter
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        os._exit(1)
    fi = ws.fsi_info
    status, names, rows, worst = ws.verdict
    check("coupling converged", fi is not None and fi["converged"] and len(fi["history"]) >= 3, fi["text"][:110] if fi else "")
    key = next(k for k in fi["history"][0]["goals"] if "ressure drop" in k)
    ratio = fi["history"][-1]["goals"][key] / fi["history"][0]["goals"][key]
    ref = ((1 + 5 * bf.X0) ** 0.2 - 1) / bf.X0
    check("pressure drop coupled / rigid against the analytic value", abs(ratio - ref) / ref < 0.02, f"{ratio:.4f} (analytic {ref:.4f})")
    # the structural solvers agree on any pressure: the banner is green only when the flow is confirmed too (2026-12-25)
    want = "verified" if (fi.get("flow_cross") or ("",))[0] == "verified" else "flow"
    check("structure cross-checked under the converged wall pressure", status == want and len(names) >= 2,
          f"{status} on {len(names)} solvers, largest difference {worst * 100:.2g} %, flow {fi.get('flow_cross', ('?',))[0]}")
    txt = ws.results_panel.fsi_lab.text() if ws.results_panel.fsi_lab is not None else ""
    # since 2026-12-09 the flow on the deformed wall is cross-checked by SU2 (its own mesh moved onto the same wall);
    # the tube agrees within 1.34 % in tests/bench_fsi.py FS6, so the banner must say VERIFIED with the goal table
    # SU2 on the moved mesh does not always converge (2026-12-09: it diverged in one GUI run, was retried with a
    # limiter and stalled) - then the banner must say so, never VERIFIED.
    fc = fi.get("flow_cross") or ("not run",)
    if fc[0] == "verified":
        honest = "Flow on the deformed wall: VERIFIED" in txt
    else:
        honest = fc[0] in ("unconverged", "failed") and "Flow on the deformed wall: not cross-checked" in txt \
            and "VERIFIED" not in txt.split("Flow on the deformed wall")[1]
    check("coupling banner in Results", "Two-way coupling: converged" in txt and "<table" in txt and honest,
          f"flow cross-check: {fc[0]} - {str(fc[3])[:160] if len(fc) > 3 else ''}")
    rp = ws.results_panel
    for i in range(rp.field.count()):
        rp.field.setCurrentIndex(i)
        app.processEvents()
    w.grab().save(os.path.join(OUT, "fsi.png"))
    check("no warnings", not [m for m in msgs if m[0] != "information"], str(msgs)[:300])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    try:
        main()
    except BaseException:  # noqa: BLE001 - the test's own excepthook would swallow the traceback
        import traceback
        traceback.print_exc(file=sys.stdout)
        sys.stdout.flush()
        os._exit(1)
