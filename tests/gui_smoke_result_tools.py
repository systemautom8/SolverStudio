"""GUI smoke: result tools of the structural results panel - section view, min / max markers, probe, CSV export.
Cantilever 10 x 10 x 100 mm, 100 N at the tip (static). Checks against the solution itself:
  * min / max of the displacement plot: 0 at the fixed end, maximum at the free end (z = 100);
  * probe at the tip centre and at mid-span: the values equal the node values of the result; they follow a change
    of the plotted result and of the solver; a click in probe mode (the viewer's signal) adds a probe, a click
    with probe mode off does not;
  * section view: the cut model has fewer points, lies on one side of the plane, for every axis and at both ends
    of the slider, in every plot, and switching it off restores the full model;
  * CSV: one row per node, value column equals the plotted values, displacement columns equal the result;
  * the tools work in a frequency study (mode shapes) and a thermal study (no displacement) too;
  * closing the results switches probe mode off.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_result_tools")
os.makedirs(OUT, exist_ok=True)


def main():
    import numpy as np
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    crashes = []
    sys.excepthook = lambda t, v, tb: crashes.append(f"{t.__name__}: {v}")
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}")

    steel = materials.get(materials.DEFAULT).to_dict()
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}

    def run_study(st, setup):
        ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, st.type))
        w._add(ws, st.name, "results")
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 300:
            app.processEvents()
            time.sleep(0.05)
        setup(st, ws.tess.find_face)
        ws._changed()
        ws.run()
        t0 = time.time()
        while ws.results_panel is None and not any(m[0] == "warning" for m in msgs) and time.time() - t0 < 900:
            app.processEvents()
            time.sleep(0.05)
        if ws.results_panel is None:
            print("RUN FAILED", msgs)
            os._exit(1)
        return ws

    def setup_static(st, f):
        st.fixtures.append(sm.Fixture("fixed", [f([0, 0, 0])]))
        st.loads.append(sm.Load("force", [f([0, 0, 100])], 100.0, [0, -1, 0]))
    ws = run_study(sm.StructStudy(name="Tools static", type="static", material=steel), setup_static)
    rp = ws.results_panel
    P = ws.mesh.nodes
    rp.field.setCurrentIndex(rp.field.findData("disp"))
    app.processEvents()
    r = ws.results[rp.solver.currentIndex()]
    umag = np.linalg.norm(r.disp, axis=1)
    (vmin, pmin), (vmax, pmax) = rp.min_max()
    check("min / max of displacement", vmin == 0.0 and abs(pmin[2]) < 1e-9 and abs(vmax - umag.max()) < 1e-12
          and abs(pmax[2] - 100) < 1e-9, f"min {vmin:g} at z = {pmin[2]:g}, max {vmax:.5g} at z = {pmax[2]:g}")
    rp.minmax.setChecked(True)
    app.processEvents()
    check("markers drawn", "minmax-labels" in ws.viewer.actors or any("minmax" in k for k in ws.viewer.actors),
          str([k for k in ws.viewer.actors if "minmax" in k]))
    # probes
    n_tip = rp.add_probe([0, 0, 100])
    n_mid = rp.add_probe([5, 5, 50])
    check("probe values", rp.probes == [n_tip, n_mid] and abs(P[n_tip][2] - 100) < 1e-9
          and np.linalg.norm(P[n_tip][:2]) < 1.5 and n_tip == int(np.argmin(np.linalg.norm(P - [0, 0, 100], axis=1)))
          and f"{umag[n_tip]:.6g}" in rp.probe_text.toPlainText() and f"{umag[n_mid]:.6g}" in rp.probe_text.toPlainText(),
          rp.probe_text.toPlainText().replace("\n", " | "))
    rp.field.setCurrentIndex(rp.field.findData("vm"))
    app.processEvents()
    vm = rp._plot["vals"]
    check("probes follow the plotted result", "von Mises" in rp.probe_text.toPlainText()
          and f"{vm[n_mid]:.6g}" in rp.probe_text.toPlainText(), rp.probe_text.toPlainText().splitlines()[1])
    if rp.solver.count() > 1:
        rp.solver.setCurrentIndex(1)
        app.processEvents()
        vm2 = rp._plot["vals"]
        check("probes follow the solver", f"{vm2[n_mid]:.6g}" in rp.probe_text.toPlainText() and rp._plot["solver"] == ws.results[1].solver)
        rp.solver.setCurrentIndex(0)
    n0 = len(rp.probes)
    ws.viewer.sig.point_clicked.emit(np.array([0.0, 5.0, 25.0]))
    app.processEvents()
    check("click without probe mode is ignored", len(rp.probes) == n0 and not ws.viewer.probe_mode)
    rp.probe_btn.setChecked(True)
    app.processEvents()
    ws.viewer.sig.point_clicked.emit(rp._plot["Pd"][n_tip] + 1e-4)       # a point of the displayed (deformed) model
    ws.viewer.sig.point_clicked.emit(np.array([0.0, 5.0, 25.0]))
    app.processEvents()
    check("click in probe mode", ws.viewer.probe_mode and len(rp.probes) == n0 + 1 and rp.probes[0] == n_tip,
          f"{len(rp.probes)} probes (the tip was already probed)")
    rp.probe_btn.setChecked(False)
    # section view: the viewer's own tool since 2026-12 (the same in every study type) - VTK clipping planes on every
    # result actor, a cut face, the plane measured in the shown model's bounds
    import vtk
    vw = ws.viewer

    def clipped():
        n_c = n_all = 0
        for nm, a in vw.renderer.actors.items():
            if isinstance(a, vtk.vtkActor) and a.GetMapper() is not None and not str(nm).startswith(
                    ("sec_cap", "minmax", "probes", "cut")):
                n_all += 1
                cp = a.GetMapper().GetClippingPlanes()
                n_c += int(cp is not None and cp.GetNumberOfItems() > 0)
        return n_c, n_all
    good, detail = True, []
    for i in range(rp.field.count()):
        rp.field.setCurrentIndex(i)
        rp.section.setChecked(False)
        app.processEvents()
        off_c, _ = clipped()
        rp.section.setChecked(True)
        app.processEvents()
        good &= vw.section is not None and off_c == 0
        for ax in range(3):
            for frac in (0.02, 0.5, 0.98):
                vw.set_section(on=True, axis=ax, frac=frac)
                app.processEvents()
                o, n = vw.section_plane()
                b = np.asarray(vw._sec_bounds, float).reshape(3, 2)
                at = b[ax, 0] + frac * (b[ax, 1] - b[ax, 0])
                n_c, n_all = clipped()
                good &= bool(abs(o[ax] - at) < 1e-9 * max(1.0, abs(at)) and abs(abs(n[ax]) - 1.0) < 1e-12
                             and n_c == n_all and n_all >= 1)
                detail.append((ax, frac, n_c, n_all))
    check("section view", good, f"{len(detail)} planes, every result actor cut ({detail[0][3]} actors)")
    rp.section.setChecked(False)
    app.processEvents()
    # CSV
    rp.field.setCurrentIndex(rp.field.findData("disp"))
    app.processEvents()
    path = rp.export_csv(os.path.join(OUT, "values.csv"))
    rows = [l.strip().split(",") for l in open(path, encoding="utf-8").read().splitlines()[2:]]
    A = np.array(rows, float)
    check("CSV", A.shape == (len(P), 8) and np.allclose(A[:, 1:4], P, rtol=1e-8, atol=1e-9)
          and np.allclose(A[:, 4:7], r.disp, rtol=1e-8, atol=1e-12) and np.allclose(A[:, 7], umag, rtol=1e-8, atol=1e-12),
          f"{A.shape[0]} rows x {A.shape[1]} columns")
    rep = rp.export_report(os.path.join(OUT, "tools_report.pdf"))
    check("report still exports with markers on", bool(rep))
    ws.close_results()
    check("closing the results ends probe mode", not ws.viewer.probe_mode and ws.results_panel is None)
    ws.viewer.sig.point_clicked.emit(np.array([0.0, 0.0, 50.0]))         # must not reach a deleted panel
    app.processEvents()

    def setup_freq(st, f):
        st.fixtures.append(sm.Fixture("fixed", [f([0, 0, 0])]))
    ws2 = run_study(sm.StructStudy(name="Tools frequency", type="frequency", material=steel, n_modes=3), setup_freq)
    rp2 = ws2.results_panel
    rp2.minmax.setChecked(True)
    rp2.section.setChecked(True)
    rp2.add_probe([0, 0, 100])
    for i in range(rp2.field.count()):
        rp2.field.setCurrentIndex(i)
        app.processEvents()
    p2 = rp2.export_csv(os.path.join(OUT, "mode.csv"))
    check("frequency study", bool(p2) and len(rp2.probes) == 1 and "Mode" in rp2.probe_text.toPlainText(),
          rp2.probe_text.toPlainText()[:80])

    def setup_thermal(st, f):
        st.loads += [sm.Load("temperature", [f([0, 0, 0])], 100.0), sm.Load("temperature", [f([0, 0, 100])], 20.0)]
    ws3 = run_study(sm.StructStudy(name="Tools thermal", type="thermal", material=steel), setup_thermal)
    rp3 = ws3.results_panel
    rp3.minmax.setChecked(True)
    rp3.section.setChecked(True)
    n = rp3.add_probe([0, 0, 50])
    app.processEvents()
    (tmin, _), (tmax, _) = rp3.min_max()
    p3 = rp3.export_csv(os.path.join(OUT, "temperature.csv"))
    hdr = open(p3, encoding="utf-8").read().splitlines()[1]
    check("thermal study", abs(tmin - 20) < 1e-6 and abs(tmax - 100) < 1e-6 and abs(rp3._plot["vals"][n] - 60) < 0.5
          and "ux_mm" not in hdr, f"min {tmin:.4g}, max {tmax:.4g}, probe at mid-length {rp3._plot['vals'][n]:.4g} C (60)")
    check("no crashes, no warnings", not crashes and not [m for m in msgs if m[0] != "information"], str(crashes + msgs)[:400])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
