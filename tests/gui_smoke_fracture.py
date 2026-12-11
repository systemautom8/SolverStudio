"""GUI smoke: fracture mechanics through the real workspace (Crack panel).
The centre-cracked strip of bench_fracture FR1 (quarter model, a/b = 0.3, plane strain, 100 MPa):
K_I = 14.43 MPa sqrt(m) (Rooke & Cartwright formula). Checks: the Crack toolbar entry, the panel (both face sets,
front read-out, faces that do not share an edge refused, too large a radius refused, clearing removes the crack),
preflight (ligament without a roller refused, load on the crack face refused), the run (mesh refined along the
front, VERIFIED on at least two solvers, J and K rows), K_I against the formula, the Results text, the report."""
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm, fracture  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_fracture")
os.makedirs(OUT, exist_ok=True)
A, B_, H, T, SIG = 6.0, 20.0, 40.0, 2.0, 100.0


def main():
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
    st = sm.StructStudy(name="Cracked strip", type="static", mesh_size=2.0,
                        material=materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict())
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True,
           "dims": {"parts": [{"kind": "box", "p0": [0, 0, 0], "size": [A, H, T]},
                              {"kind": "box", "p0": [A, 0, 0], "size": [B_ - A, H, T]}]}}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "strip"))
    w._add(ws, st.name, "contact")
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
    f = ws.tess.find_face
    crack_f, lig_f = f([A / 2, 0, T / 2]), f([(A + B_) / 2, 0, T / 2])
    top = [f([A / 2, H, T / 2]), f([(A + B_) / 2, H, T / 2])]
    zf = [f([A / 2, H / 2, 0]), f([(A + B_) / 2, H / 2, 0]), f([A / 2, H / 2, T]), f([(A + B_) / 2, H / 2, T])]
    acts = [a.text() for tb in ws.findChildren(sw.QToolBar) for a in tb.actions()]
    check("Crack in the toolbar", "Crack" in acts)

    def panel(crack_faces, lig_faces, radius=0.0):
        p = sw.CrackPanel(ws)
        ws.show_panel(p)
        p.faces.set_faces(crack_faces)
        p._count()
        p.which.setCurrentIndex(1)
        p.faces.set_faces(lig_faces)
        p._count()
        p.radius.setValue(radius)
        return p

    p = panel([crack_f], [top[1]])
    refused = False
    try:
        p.apply()
    except ValueError as e:
        refused = "do not share an edge" in str(e) or "not in one plane" in str(e)
    check("faces that do not form a front are refused", refused and "c62828" in p.count.text(), p.count.text()[:120])
    ws.close_panel()
    p = panel([crack_f], [lig_f], radius=50.0)
    big = False
    try:
        p.apply()
    except ValueError as e:
        big = "too large" in str(e)
    check("too large a J-integral radius is refused", big)
    p.radius.setValue(0.0)
    check("front read-out", "Crack front 2 mm long" in p.count.text() and "depth about 6 mm" in p.count.text(), p.count.text()[:160])
    p.apply()
    ws.close_panel()
    ws._changed()
    check("crack stored and listed in the tree", st.crack.get("faces") == [crack_f] and st.crack.get("ligament") == [lig_f]
          and any("Crack (1 crack + 1 ligament" in ws.tree.topLevelItem(0).child(i).text(0)
                  for i in range(ws.tree.topLevelItem(0).childCount())))
    st.fixtures += [sm.Fixture("fix_x", [f([0, H / 2, T / 2])]), sm.Fixture("fix_z", zf)]
    st.loads += [sm.Load("force", top, SIG * B_ * T, [0, 1, 0])]
    issues, _n = ws.preflight()
    check("ligament without a roller is refused", any("ligament" in s.lower() and "Roller" in s for s in issues), str(issues)[:160])
    st.fixtures.append(sm.Fixture("fix_y", [lig_f]))
    st.loads.append(sm.Load("pressure", [crack_f], 1.0))
    issues, _n = ws.preflight()
    check("load on the crack face is refused", any("must be free" in s for s in issues), str(issues)[:160])
    st.loads.pop()
    ws._changed()
    issues, names = ws.preflight()
    check("ready", not issues and len(names) >= 2, f"{issues} {names}")

    ws.run()
    pump(lambda: ws.results_panel is not None or any(m[0] == "warning" for m in msgs), 1500)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    check("verdict", status == "verified" and len(names) >= 2, f"{status} on {names}, largest difference {worst * 100:.2g} %")
    al = A / B_
    Kref = SIG * math.sqrt(math.pi * A) * (1 - al / 2 + 0.326 * al ** 2) / math.sqrt(1 - al) * fracture.MPA_SQRT_M
    kk = [v for k, vals, sp in rows if "K_I" in k for v in vals if v is not None]
    jj = [v for k, vals, sp in rows if "J-integral" in k for v in vals if v is not None]
    check("K_I and J rows, K_I against the handbook formula", len(kk) == len(names) == len(jj)
          and all(abs(v - Kref) / Kref < 0.02 for v in kk), f"{[round(v, 3) for v in kk]} MPa sqrt(m) (formula {Kref:.3f})")
    g = fracture.geometry(ws.mesh, st.crack)
    r_front = fracture._closest(g, ws.mesh.nodes)[0]
    check("mesh is refined along the front", int((r_front < 1.8).sum()) > 400, f"{int((r_front < 1.8).sum())} nodes within 1.8 mm of the front, {len(ws.mesh.nodes):,} in all")
    rp = ws.results_panel
    txt = rp.crack_lab.text() if rp.crack_lab is not None else ""
    check("crack block in Results", "K_I mean" in txt and "front 2 mm" in txt and "plane strain" in txt and "c62828" not in txt, txt[:90])
    for i in range(rp.field.count()):
        rp.field.setCurrentIndex(i)
        app.processEvents()
    w.grab().save(os.path.join(OUT, "fracture.png"))
    rep = rp.export_report(os.path.join(OUT, "fracture_report.pdf"))
    htm = os.path.join(OUT, "fracture_report.html")
    html = open(htm, encoding="utf-8", errors="replace").read() if os.path.exists(htm) else ""
    check("report", bool(rep) and "Fracture mechanics" in html and "K_I mean" in html and "J-integral" in html)
    # ---- crack growth through the panel: 2 steps of 1.5 mm with made-up Paris constants (not material data)
    ws.close_results()
    p = panel([crack_f], [lig_f])
    p.g_steps.setValue(30)
    p.g_da.setValue(1.0)
    too_far = False
    try:
        p.apply()
    except ValueError as e:
        too_far = "at most" in str(e)
    check("growth beyond the ligament is refused", too_far)
    p.g_steps.setValue(2)
    p.g_da.setValue(1.5)
    p.g_C.setText("abc")
    bad_c = False
    try:
        p.apply()
    except ValueError as e:
        bad_c = "Paris C" in str(e)
    check("a Paris C that is not a number is refused", bad_c)
    p.g_C.setText("1e-8")
    one = False
    try:
        p.apply()
    except ValueError as e:
        one = "both Paris constants" in str(e)
    check("C without m is refused", one)
    p.g_m.setValue(3.0)
    p.g_R.setValue(0.1)
    p.apply()
    ws.close_panel()
    ws._changed()
    check("growth stored", st.crack.get("growth") == {"steps": 2, "da": 1.5, "C": 1e-8, "m": 3.0, "R": 0.1, "Kc": 0.0}
          and not ws.preflight()[0], str(st.crack.get("growth")))
    ws.run()
    pump(lambda: ws.results_panel is not None or any(m_[0] == "warning" for m_ in msgs), 2400)
    if ws.results_panel is None:
        print("GROWTH RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    from scipy.integrate import quad

    def k_formula(a):
        al_ = a / B_
        return SIG * math.sqrt(math.pi * a) * (1 - al_ / 2 + 0.326 * al_ ** 2) / math.sqrt(1 - al_) * fracture.MPA_SQRT_M
    n_ref = quad(lambda a: 1.0 / (1e-8 * (0.9 * k_formula(a)) ** 3), A, A + 3.0)[0]
    ncyc = [v for k, vals, sp in rows if "crack growth cycles" in k for v in vals if v is not None]
    klast = [v for k, vals, sp in rows if "last computed crack length" in k for v in vals if v is not None]
    check("growth verdict", status == "verified" and len(ncyc) == len(names) >= 2, f"{status} on {len(names)} solvers")
    check("cycles and final K_I against the handbook formula", all(abs(v - n_ref) / n_ref < 0.05 for v in ncyc)
          and all(abs(v - k_formula(A + 3.0)) / k_formula(A + 3.0) < 0.015 for v in klast),
          f"cycles {[round(v) for v in ncyc]} (formula {n_ref:,.0f}), K_I at {A + 3:g} mm {[round(v, 3) for v in klast]} "
          f"(formula {k_formula(A + 3.0):.3f})")
    txt = ws.results_panel.crack_lab.text()
    check("growth table in Results", "Crack growth" in txt and "2 steps of 1.5 mm" in txt and "cycles to grow the crack from 6 to 9 mm" in txt, txt[-160:])
    rep = ws.results_panel.export_report(os.path.join(OUT, "growth_report.pdf"))
    html = open(os.path.join(OUT, "growth_report.html"), encoding="utf-8", errors="replace").read()
    check("growth in the report", bool(rep) and "Crack growth" in html and "Paris law C = 1e-08" in html)
    # clearing both sets removes the crack; the study then runs as a plain static study again
    ws.close_results()
    p = panel([], [])
    p.apply()
    ws.close_panel()
    ws._changed()
    check("clearing both sets removes the crack", st.crack == {} and not ws.preflight()[0])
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
