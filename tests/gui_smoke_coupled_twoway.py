"""GUI smoke: two-way coupled current + heat + structure (close-out C4) through the real structural workspace.

G1 Thermal Properties panel: entering a resistivity coefficient switches 'Two-way coupling' on by itself; tables,
   iterations, tolerance applied to the study; a bad tolerance / table row is refused; switching it off while a
   property depends on T is refused by the preflight; the tree shows the coupling line; solvers = scikit-fem + Elmer.
G2 run: copper-like bar 2 x 2 x 100 mm, current-driven, m L = 2 -> VERIFIED, T max within 0.1 % of the closed form,
   coupling summary (green) + residual graph, every result field drawn (von Mises from the solvers' own E(T) stress).
G3 thermal runaway (m L = 1.05 pi): red 'NOT CONVERGED' banner, tree says so, no verified verdict.
G4 over time (adiabatic, current-driven): 'Over time' in the panel, run VERIFIED, time slider, T(t_end) within 1e-5 of
   the backward-Euler exact value.
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_coupled_twoway")
os.makedirs(OUT, exist_ok=True)
K, RHO0, BETA, L, T0 = 400.0, 1 / 5.8e7, 0.0039, 0.1, 20.0


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])),
                                                                          QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    ok = True

    def report(tag, good, txt):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag}: {txt}  {'PASS' if good else 'FAIL'}", flush=True)

    cu = materials.Material("copper-like", 8960, 120.0, 0.34, 0, 0, 0).to_dict()
    st = sm.StructStudy(name="Hot wire", type="thermal_stress", material=cu, alpha=1.7e-5, t_ref=T0,
                        sigma=1 / RHO0, conductivity=K)
    geo = {"kind": "box", "path": "", "dims": {"x": 2, "y": 2, "z": 100}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "wire"))
    ws._quiet = True
    w._add(ws, st.name, "load")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    st.mesh_size = 2.0
    f = ws.tess.find_face
    z0, z1 = f([0, 0, 0]), f([0, 0, 100])
    mL = 2.0
    I = (mL / L) / np.sqrt(RHO0 * BETA / K) * 4e-6
    st.fixtures += [sm.Fixture("fix_z", [z0]), sm.Fixture("fix_x", [f([-1, 0, 50])]), sm.Fixture("fix_y", [f([0, -1, 50])])]
    st.loads += [sm.Load("voltage", [z0], 0.0, name="Ground"), sm.Load("current", [z1], I, name="Current"),
                 sm.Load("temperature", [z0], T0), sm.Load("temperature", [z1], T0)]
    # ---- G1 panel
    p = sw.ExpansionPanel(ws)
    ws.show_panel(p)
    app.processEvents()
    off_before = not p.two.isChecked()
    p.rb.setText("0.0039")
    auto_on = p.two.isChecked()
    p.tol.setText("abc")
    try:
        p.apply()
        bad_tol = False
    except ValueError:
        bad_tol = True
    p.tol.setText("1e-7")
    p.etab.setPlainText("20 120\nhot 100")
    try:
        p.apply()
        bad_row = False
    except ValueError:
        bad_row = True
    p.etab.setPlainText("")
    p.iters.setValue(150)
    p.apply()
    c = st.coupling
    issues, names = ws.preflight()
    ws._tree()
    tree_txt = []
    it = ws.tree.topLevelItem(0)
    for i in range(it.childCount()):
        tree_txt.append(it.child(i).text(0))
    has_line = any(t.startswith("Two-way coupling") for t in tree_txt)
    report("G1 panel", off_before and auto_on and bad_tol and bad_row and c.get("rho_beta") == 0.0039 and
           c.get("iterations") == 150 and abs(c.get("tol") - 1e-7) < 1e-20 and not issues and
           sorted(names) == ["Elmer", "scikit-fem"] and has_line,
           f"off before {off_before}, auto on {auto_on}, bad tolerance refused {bad_tol}, bad row refused {bad_row}, "
           f"coupling {c}, issues {issues}, solvers {names}, tree line {has_line}")
    # switched off by hand while beta is set: refused before the run
    p2 = sw.ExpansionPanel(ws)
    ws.show_panel(p2)
    p2.two.click()                                    # user unticks
    p2.apply()
    issues_off, _n = ws.preflight()
    p3 = sw.ExpansionPanel(ws)
    ws.show_panel(p3)
    p3.two.click()                                    # and on again
    p3.apply()
    issues_on, _n = ws.preflight()
    report("G1 switched off with rho(T)", any("two-way" in i.lower() for i in issues_off) and not issues_on,
           f"off: {issues_off[:1]}, on again: {issues_on}")
    ws.close_panel()

    def run_wait(tag):
        n0 = len(msgs)
        ws.run()
        t1 = time.time()
        while (ws.is_running() or ws.results_panel is None) and time.time() - t1 < 1500:
            app.processEvents()
            time.sleep(0.05)
            if not ws.is_running() and ws.run_status in ("failed", "stopped"):
                break
        print(f"  {tag}: {time.time() - t1:.1f} s, status {ws.run_status}, messages {msgs[n0:]}", flush=True)
        return ws.results_panel is not None
    # ---- G2 run
    good = run_wait("G2")
    if good:
        status, names, rows, worst = ws.verdict
        rp = ws.results_panel
        th = (1 / BETA) * (1 / np.cos(mL / 2) - 1)
        tmax = [float(r.temp.max()) for r in ws.results]
        fields = [rp.field.itemText(i) for i in range(rp.field.count())]
        for i in range(len(fields)):
            rp.field.setCurrentIndex(i)
            app.processEvents()
        for i in range(rp.solver.count()):
            rp.solver.setCurrentIndex(i)
            app.processEvents()
        good = (status == "verified" and len(names) == 2 and all(abs(t - T0 - th) / th < 1e-3 for t in tmax)
                and rp.cpl_lab is not None and rp.cpl_plot is not None and "converged" in rp.cpl_lab.text()
                and len(fields) == 4)
        report("G2 run", good, f"verdict {status} on {names}, worst {worst * 100:.4f} %, T max {tmax} (exact "
                               f"{T0 + th:.5f}), fields {fields}")
        # the report's peak stress is the solver's own, with E(T) and alpha(T), as the results panel shows it (review
        # 2026-12-24: it was recomputed with constant E and alpha)
        import re
        from solverstudio.gui import export
        html = export.report_html(rp, [])
        row = re.search(r"<tr><td>max von Mises stress \(MPa\)</td>(.*?)</tr>", html)
        got = re.findall(r"<td align='right'>([^<]*)</td>", row.group(1)) if row else []
        want = [f"{float(np.max(r.vm)):.5g}" for r in ws.results if r.coupling and r.vm is not None]
        report("G2 report stress", bool(want) and got[:len(want)] == want, f"report {got}, solvers {want}")
        w.grab().save(os.path.join(OUT, "g2_results.png"))
    else:
        report("G2 run", False, "no results")
    # ---- G3 runaway
    st.loads[1].value = (1.05 * np.pi / L) / np.sqrt(RHO0 * BETA / K) * 4e-6
    ws._changed()
    good = run_wait("G3")
    if good:
        status = ws.verdict[0]
        ban = ws.results_panel.findChildren(sw.QLabel)[0].text()
        ws._tree()
        it = ws.tree.topLevelItem(0)
        last = it.child(it.childCount() - 1).text(0)
        report("G3 runaway", status == "unconverged" and "NOT CONVERGED" in ban and "NOT CONVERGED" in
               ws.results_panel.cpl_lab.text(), f"verdict {status}; banner '{ban[:160]}'; tree '{last}'")
        w.grab().save(os.path.join(OUT, "g3_runaway.png"))
    else:
        report("G3 runaway", False, "no results panel")
    # ---- G4 over time (adiabatic: no thermal loads)
    st.loads = [l for l in st.loads if l.kind in ("voltage", "current")]
    st.loads[1].value = 1e9 * 4e-6
    st.material = materials.Material("copper G&D", 8920, 120.0, 0.34, 0, 0, 0).to_dict()
    st.sigma = 1 / 1.724e-8
    p4 = sw.ExpansionPanel(ws)
    ws.show_panel(p4)
    p4.rb.setText("0.00393")
    p4.trans.setChecked(True)
    p4.tend.setValue(0.025)
    p4.nst.setValue(50)
    p4.tini.setValue(T0)
    p4.cpv.setValue(393.0)
    p4.apply()
    ws.close_panel()
    good = run_wait("G4")
    if good:
        status = ws.verdict[0]
        rp = ws.results_panel
        k_ = 0.00393 * 1.724e-8 * 1e18 / (8920 * 393)
        th, dt = 0.0, 0.025 / 50
        for _ in range(50):
            th = (th + k_ * dt / 0.00393) / (1 - k_ * dt)
        tm = [float(np.mean(r.temp)) for r in ws.results]
        rp.field.setCurrentIndex([rp.field.itemData(i) for i in range(rp.field.count())].index("temp"))
        rp.time.setValue(rp.time.maximum() // 2)
        app.processEvents()
        report("G4 over time", status == "verified" and rp.has_time and all(abs(t - T0 - th) / th < 1e-5 for t in tm),
               f"verdict {status}, time slider {rp.has_time}, T(25 ms) {tm} (backward Euler exact {T0 + th:.6f})")
        w.grab().save(os.path.join(OUT, "g4_transient.png"))
    else:
        report("G4 over time", False, "no results panel")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
