"""GUI smoke: composite damage (close-out C6) and laminates on domes (B16) through the real workspace.

G1  New study type "composite_damage" on a 4 x 4 x 1 mm block, Composite panel (layup [0/90]s, WWFE T300/BSL914C
    constants and strengths), Damage panel (ply discount, Hashin, laminate coupon Nx): preflight, run, verdict
    VERIFIED on scikit-fem + FEniCSx, first-ply and ultimate resultants equal to classical lamination theory (0.1 %),
    the results panel (text, load-displacement graph, every damage field), the report.
G2  The same block under displacement control through its own fixtures and Force face, ply discount with Puck:
    runs to its verdict (both solvers agree).
G3  Continuum damage, one 0 deg ply, strain-controlled coupon past the peak, IM7-8552 energies preset: the peak
    stress equals Xt (0.5 %).
G4  Composite panel: the ellipsoidal / torispherical dome options (read-out, impossible dimensions refused, the dome
    stored with the layup); the Damage panel refuses Puck with continuum damage (it switches to Hashin) and a
    strain-controlled coupon with two resultants.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw, damage_gui  # noqa: E402
from solverstudio.modules.structural import model as sm, clt, composite_damage as cdm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_composite_damage")
os.makedirs(OUT, exist_ok=True)
T300 = dict(E1=138, E2=11, E3=11, nu12=0.28, nu13=0.28, nu23=0.4, G12=5.5, G13=5.5, G23=11 / 2.8)
T300_S = dict(Xt=1500.0, Xc=900.0, Yt=27.0, Yc=200.0, S12=80.0, S23=0.0)
IM7 = dict(E1=171.42, E2=9.08, E3=9.08, nu12=0.32, nu13=0.32, nu23=0.45, G12=5.29, G13=5.29, G23=9.08 / 2.9)
IM7_S = dict(Xt=2326.2, Xc=1200.1, Yt=160.2, Yc=199.8, S12=130.2, S23=0.0)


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

    def workspace(name, dims, sub):
        st = sm.StructStudy(name=name, type="composite_damage", quadratic=False,
                            material=materials.Material("carrier", 1600.0, 100.0, 0.3, 0, 0, 0).to_dict())
        geo = {"kind": "box", "path": "", "dims": dims, "scale_to_mm": 1.0}
        ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, sub))
        w._add(ws, st.name, "material")
        pump(lambda: ws.tess is not None, 300)
        return st, ws

    def composite(ws, consts, strengths, layup):
        p = sw.CompositePanel(ws)
        p.on.setChecked(True)
        for k, v in consts.items():
            p.w[k].setValue(v)
        for wd, v in zip(p.d1, (1, 0, 0)):
            wd.setValue(v)
        for wd, v in zip(p.d2, (0, 1, 0)):
            wd.setValue(v)
        p.layup.setPlainText(layup)
        for k, v in strengths.items():
            p.sw[k].setValue(v)
        p.apply()
        return p

    def run(ws, timeout=900):
        ws.run()
        pump(lambda: ws.results_panel is not None or any(m[0] in ("warning", "critical") for m in msgs)
             or ws.run_status == "failed", timeout)
        return ws.results_panel is not None

    # ---------------------------------------------------------------- G1
    st, ws = workspace("Coupon", {"x": 4.0, "y": 4.0, "z": 1.0}, "g1")
    check("G1 toolbar has Composite and Damage",
          {"Composite", "Damage"} <= {a.text() for tb in ws.findChildren(sw.QToolBar) for a in tb.actions()})
    composite(ws, T300, T300_S, "0.25 0\n0.25 90\n0.25 90\n0.25 0")
    d = damage_gui.DamagePanel(ws)
    d.method.setCurrentIndex(d.method.findData("discount"))
    d.crit.setCurrentIndex(d.crit.findData("hashin"))
    d.ctl.setCurrentIndex(d.ctl.findData("coupon"))
    for wd, v in zip(d.N, (1.0, 0.0, 0.0)):
        wd.setValue(v)
    d.apply()
    check("G1 damage settings stored", st.damage["method"] == "discount" and st.damage["control"] == "coupon"
          and st.damage["N"] == [1.0, 0.0, 0.0], str(st.damage)[:200])
    ws._changed()
    issues, names = ws.preflight()
    check("G1 ready", not issues and sorted(names) == ["FEniCSx", "scikit-fem"], f"{issues} {names}")
    if not run(ws):
        print("G1 RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    check("G1 verdict", status == "verified" and len(names) == 2, f"{status} on {names}, worst {worst * 100:.3g} %")
    for k, vals, sp in rows:
        print(f"    {k}: {[None if v is None else round(v, 6) for v in vals]}")
    p = clt.ply_props(dict(T300, **T300_S), {})
    _ev, fpf, lpf, _d = clt.Laminate(p, [(0.25, 0), (0.25, 90), (0.25, 90), (0.25, 0)]).discount_path([1.0, 0, 0])
    got = {k: vals for k, vals, _sp in rows}
    f_ = got["first-ply failure: resultant (N/mm)"]
    u_ = got["ultimate (last-ply) failure: resultant (N/mm)"]
    check("G1 values = CLT", all(abs(x - fpf) / fpf < 1e-3 for x in f_) and all(abs(x - lpf) / lpf < 1e-3 for x in u_),
          f"first ply {f_} (CLT {fpf:.6g}), ultimate {u_} (CLT {lpf:.6g}) N/mm")
    rp = ws.results_panel
    check("G1 results text and graph", rp.cd_lab is not None and "first-ply failure" in rp.cd_lab.text()
          and len(rp.cd_plots) == 1, rp.cd_lab.text()[:200] if rp.cd_lab else "")
    seen = []
    for i in range(rp.field.count()):
        rp.field.setCurrentIndex(i)
        app.processEvents()
        seen.append(rp.field.itemData(i))
    for j in range(rp.solver.count()):
        rp.solver.setCurrentIndex(j)
        app.processEvents()
    check("G1 every result field draws", {"disp", "cd_fp", "cd_mp", "cd_fe", "cd_me"} <= set(seen) and rp._plot is not None,
          str(seen))
    fm = np.asarray(ws.results[0].cdamage["matrix_end"])
    check("G1 matrix damage reaches 1 at the end (every 90 deg ply cracked)", float(fm.max()) > 0.99)
    w.grab().save(os.path.join(OUT, "g1_results.png"))
    rep = rp.export_report(os.path.join(OUT, "g1_report.pdf"))
    check("G1 report", bool(rep))
    # ---------------------------------------------------------------- G2
    ws.close_results()
    f = ws.tess.find_face
    st.fixtures += [sm.Fixture("fix_x", [f([-2.0, 0, 0.5])]), sm.Fixture("fix_y", [f([0, -2.0, 0.5])]),
                    sm.Fixture("fix_z", [f([0, 0, 0.0])])]
    st.loads += [sm.Load("force", [f([2.0, 0, 0.5])], 1000.0, [1.0, 0.0, 0.0])]
    d = damage_gui.DamagePanel(ws)
    d.ctl.setCurrentIndex(d.ctl.findData("disp"))
    d.crit.setCurrentIndex(d.crit.findData("puck"))
    d.xmax.setValue(0.05)
    d.apply()
    ws._changed()
    issues, names = ws.preflight()
    check("G2 ready", not issues and len(names) == 2, f"{issues} {names}")
    if not run(ws):
        print("G2 RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    check("G2 verdict", status == "verified", f"{status}, worst {worst * 100:.3g} %")
    for k, vals, sp in rows:
        print(f"    {k}: {[None if v is None else round(v, 6) for v in vals]}")
    # ---------------------------------------------------------------- G3
    st3, ws3 = workspace("UD ply", {"x": 2.0, "y": 2.0, "z": 0.5}, "g3")
    composite(ws3, IM7, IM7_S, "0.5 0")
    d = damage_gui.DamagePanel(ws3)
    d.method.setCurrentIndex(d.method.findData("cdm"))
    d.epre.setCurrentIndex(d.epre.findData(next(k for k in damage_gui.ENERGY_PRESETS if k.startswith("IM7"))))
    d.ctl.setCurrentIndex(d.ctl.findData("coupon"))
    for wd, v in zip(d.N, (1.0, 0.0, 0.0)):
        wd.setValue(v)
    d.strain_ctl.setChecked(True)
    d.lc.setValue(0.5)
    d.xmax.setValue(0.03)                       # past the peak (strain 0.0136) and well into the softening
    d.steps.setValue(120)
    d.apply()
    check("G3 energies preset", abs(st3.damage["Gft"] - 81.5) < 1e-9 and st3.damage["coupon_ctrl"] == 0)
    ws3._changed()
    issues, names = ws3.preflight()
    check("G3 ready", not issues and len(names) == 2, f"{issues} {names}")
    if not run(ws3):
        print("G3 RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws3.verdict
    pk = [cdm.numbers(r)["P_ult"] / 0.5 for r in ws3.results]
    check("G3 peak stress = Xt", status == "verified" and all(abs(x - 2326.2) / 2326.2 < 5e-3 for x in pk),
          f"{status}; peak {', '.join(f'{x:.1f}' for x in pk)} MPa (Xt 2326.2)")
    # ---------------------------------------------------------------- G4
    p = sw.CompositePanel(ws3)
    p.lkind.setCurrentIndex(p.lkind.findData("ellipsoid"))
    p.dome_w["a"].setValue(20.0)
    p.dome_w["b"].setValue(10.0)
    p.layup.setPlainText("0.2 0\n0.2 90\n0.2 0")
    # the block is no dome: the read-out names the layup or says the part is off the dome's inner surface
    check("G4 dome read-out", "ellipsoidal dome" in p.layup_info.text() or "Dome layup" in p.layup_info.text(),
          p.layup_info.text()[:200])
    check("G4 only the dome's own dimensions are editable", p.dome_w["b"].isEnabled() and not p.dome_w["R"].isEnabled())
    p.lkind.setCurrentIndex(p.lkind.findData("torisphere"))
    p.dome_w["R"].setValue(10.0)
    p.dome_w["r"].setValue(30.0)
    refused = False
    try:
        p.apply()
    except ValueError as e:
        refused = "r < a < R" in str(e)
    check("G4 impossible torisphere refused", refused)
    d = damage_gui.DamagePanel(ws3)
    d.method.setCurrentIndex(d.method.findData("cdm"))
    check("G4 continuum damage forces Hashin", d.crit.currentData() == "hashin" and not d.crit.isEnabled())
    d.ctl.setCurrentIndex(d.ctl.findData("coupon"))
    d.strain_ctl.setChecked(True)
    for wd, v in zip(d.N, (1.0, 1.0, 0.0)):
        wd.setValue(v)
    two = False
    try:
        d.apply()
    except ValueError as e:
        two = "one non-zero" in str(e)
    check("G4 strain-controlled coupon with two resultants refused", two)
    check("no warnings", not [m_ for m_ in msgs if m_[0] != "information"], str(msgs)[:300])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    try:
        main()
    except BaseException:  # noqa: BLE001
        import traceback
        traceback.print_exc(file=sys.stdout)
        sys.stdout.flush()
        os._exit(1)
