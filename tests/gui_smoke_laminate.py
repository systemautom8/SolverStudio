"""GUI smoke: layered laminate through the real workspace (Composite panel > Layup).
The strip of bench_laminate LM1: [0/90/0], three 1 mm plies, half span 6 mm, uniform pressure - exact 3-D elasticity
reference from bench_laminate.exact_strip. Checks: the layup text box (read-out, a line that is not two numbers is
refused, plies that do not fill the part are refused), the run (mesh cut into plies, three solvers, VERIFIED),
deflection and bending stress against the exact solution, the ply-by-ply von Mises plot, the failure index with
strengths (made-up round numbers, not material data), the report, the mesh convergence check on the sliced part,
the same part as a frequency study (exact frequency), and the refusal of study types a layup is not available in."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm, laminate  # noqa: E402
from solverstudio.core import materials  # noqa: E402
import bench_laminate as bl  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_laminate")
os.makedirs(OUT, exist_ok=True)
STR = dict(Xt=1500.0, Xc=1200.0, Yt=50.0, Yc=200.0, S12=70.0, S23=40.0)
LAY = [(1.0, 0), (1.0, 90), (1.0, 0)]
L, H, A = 12.0, 3.0, 6.0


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
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    st = sm.StructStudy(name="Laminate strip", type="static", mesh_size=0.3,
                        material=materials.Material("carrier", bl.RHO, 135.0, 0.3, 0, 0, 0).to_dict())
    geo = {"kind": "box", "path": "", "dims": {"x": A, "y": 2.0, "z": H}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "strip"))
    w._add(ws, st.name, "material")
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

    pump(lambda: ws.tess is not None, 300)
    p = sw.CompositePanel(ws)
    p.on.setChecked(True)
    for wd, v in zip(p.d1, (1, 0, 0)):
        wd.setValue(v)
    for wd, v in zip(p.d2, (0, 1, 0)):
        wd.setValue(v)
    check("no layup read-out", "No layup" in p.layup_info.text())
    p.layup.setPlainText("1 0\n1 ninety\n1 0")
    bad = False
    try:
        p.apply()
    except ValueError as e:
        bad = "line 2" in str(e)
    check("a line that is not two numbers is refused", bad and "line 2" in p.layup_info.text())
    p.layup.setPlainText("1 0\n1 90")
    short = False
    try:
        p.apply()
    except ValueError as e:
        short = "add up to 2 mm" in str(e) and "3 mm thick" in str(e)
    check("plies that do not fill the part are refused", short and "c62828" in p.layup_info.text(), p.layup_info.text()[:160])
    p.layup.setPlainText("1  0\n1, 90\n1 0")
    check("read-out", "[0 / 90 / 0], 3 plies, 3 mm" in p.layup_info.text() and "(0, 0, 1)" in p.layup_info.text()
          and "1e7d32" in p.layup_info.text(), p.layup_info.text()[:200])
    for k, v in STR.items():
        p.sw[k].setValue(v)
    p.apply()
    check("layup stored", st.ortho.get("layup") == [[1.0, 0.0], [1.0, 90.0], [1.0, 0.0]] and st.ortho["dir1"] == [1, 0, 0])
    p2 = sw.CompositePanel(ws)
    check("panel shows the stored layup again", p2.layup.toPlainText().split() == ["1", "0", "1", "90", "1", "0"])
    f = ws.tess.find_face
    st.fixtures += [sm.Fixture("fix_z", [f([-A / 2, 0, H / 2])]), sm.Fixture("fix_x", [f([A / 2, 0, H / 2])]),
                    sm.Fixture("fix_y", [f([0, -1, H / 2]), f([0, 1, H / 2])])]
    st.loads += [sm.Load("pressure", [f([0, 0, H])], bl.Q)]
    ws._changed()
    # study types without layup support are refused before anything runs
    st.type = "nonlinear"
    issues, _n = ws.preflight()
    check("nonlinear study with a layup is refused", any("Static and Frequency" in s for s in issues), str(issues)[:160])
    st.type = "static"
    st.adaptive = True
    issues, _n = ws.preflight()
    check("adaptive refinement with a layup is refused", any("adaptive" in s for s in issues))
    st.adaptive = False
    issues, names = ws.preflight()
    check("ready", not issues and len(names) >= 2, f"{issues} {names}")

    ws.run()
    pump(lambda: ws.results_panel is not None or any(m[0] == "warning" for m in msgs), 900)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    check("verdict", status == "verified" and len(names) == 3, f"{status} on {names}, largest difference {worst * 100:.2g} %")
    for k, vals, sp in rows:
        print(f"    {k}: {[None if v is None else round(v, 6) for v in vals]}  spread {None if sp is None else round(sp * 100, 4)} %")
    m = ws.mesh
    check("mesh is cut into the plies", m.tet_ply is not None and sorted(set(m.tet_ply.tolist())) == [0, 1, 2]
          and sorted(m.faces) == sorted(ws.tess.faces), f"elements per ply {np.bincount(m.tet_ply).tolist()}")
    pts = [(L / 2 - 0.4, H / 2), (L / 2 - 0.4, 0.5), (L / 2 - 0.4, H - 0.5)]
    ex = bl.exact_strip(LAY, L, bl.Q, pts)
    for r in ws.results:
        F = bl.Field(m, r.disp, st.ortho)
        got = [F.at([x - A / 2, 0.0, z]) for x, z in pts]
        e = [(got[0][0][2] - ex[0]["w"]) / ex[0]["w"], (got[1][1][0, 0] - ex[1]["sx"]) / ex[1]["sx"],
             (got[2][1][0, 0] - ex[2]["sx"]) / ex[2]["sx"]]
        check(f"exact solution, {r.solver[:12]}", max(abs(x) for x in e) < 0.02,
              f"deflection {e[0] * 100:+.2f} %, bending stress {e[1] * 100:+.2f} % / {e[2] * 100:+.2f} %")
    sr = [v for k, vals, sp in rows if "strength ratio" in k for v in vals if v is not None]
    check("strength ratio row", len(sr) == 3 and max(sr) - min(sr) < 1e-3 * max(sr), f"{[round(v, 3) for v in sr]}")
    # the 90 deg ply is the weak one (transverse tension across its fibres): the governing point must be in ply 2
    fi = ws.results[0].fidx
    node = int(np.argmax(fi))
    in_ply = sorted({int(k) for k in m.tet_ply[np.any(m.tets == node, axis=1)]})
    check("failure index is judged ply by ply", fi is not None and 1 in in_ply, f"largest index {fi.max():.4f} at a node of plies {[k + 1 for k in in_ply]}")
    rp = ws.results_panel
    for i in range(rp.field.count()):
        rp.field.setCurrentIndex(i)
        app.processEvents()
    i_vm = next(i for i in range(rp.field.count()) if rp.field.itemData(i) == "vm")
    rp.field.setCurrentIndex(i_vm)
    app.processEvents()
    vm_ref = laminate.nodal_von_mises(m, ws.results[rp.solver.currentIndex()].disp, st.ortho)
    check("von Mises plot is the ply-by-ply value", rp._plot is not None and np.allclose(rp._plot["vals"], vm_ref),
          f"max {vm_ref.max():.4g} MPa")
    w.grab().save(os.path.join(OUT, "laminate_vm.png"))
    rep = rp.export_report(os.path.join(OUT, "laminate_report.pdf"))
    htm = os.path.join(OUT, "laminate_report.html")
    txt = open(htm, encoding="utf-8", errors="replace").read() if os.path.exists(htm) else ""
    check("report", bool(rep) and "layup [0 / 90 / 0], 3 plies" in txt and "ply by ply" in txt)
    # mesh convergence check on the sliced part
    from solverstudio.modules.structural import convergence
    cv = convergence.check(st, geo, os.path.join(OUT, "convergence"), 0.6, levels=3)
    row = next(r for r in cv["rows"] if "displacement" in r[0])
    check("mesh convergence check runs on the sliced part", len(row[1]) == 3 and abs(row[1][2] - row[1][1]) / row[1][2] < 0.01,
          f"max displacement {', '.join(f'{v:.6g}' for v in row[1])} mm on {cv['cells']} elements")
    # frequency study on the same part
    ws.close_results()
    st.type, st.loads, st.n_modes = "frequency", [], 3
    ws._changed()
    issues, names = ws.preflight()
    check("frequency study is ready", not issues and len(names) >= 2, f"{issues} {names}")
    ws.run()
    pump(lambda: ws.results_panel is not None or any(m_[0] == "warning" for m_ in msgs), 900)
    if ws.results_panel is None:
        print("FREQUENCY RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    fex = bl.exact_frequency(LAY, L, bl.RHO * 1e-12)
    f1 = [float(r.freqs[0]) for r in ws.results]
    check("frequency verdict and exact value", status == "verified" and len(names) == 3 and all(abs(x - fex) / fex < 0.01 for x in f1),
          f"{status}, mode 1 {', '.join(f'{x:.1f}' for x in f1)} Hz (exact {fex:.1f} Hz)")
    check("no warnings", not [m_ for m_ in msgs if m_[0] != "information"], str(msgs)[:300])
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
