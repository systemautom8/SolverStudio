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
G5  (C6 follow-up) Damage panel: exponential softening, the crack band choice, the viscous regularisation and the
    residual thermal stress preset (IM7-8552: -5.5 / 25.8 x 1e-6 / degC, dT -155 degC); a cured [0/90]s IM7-8552
    coupon (unidirectional strengths) under Nx, continuum damage: VERIFIED, the first-ply resultant = CLT on the
    thermal + load path (0.1 %) and the ultimate = the laminate's limit load (first maximum of the strain-controlled
    CLT path, 0.5 %), the results text names the temperature change; the viscosity is stored; a temperature change
    without expansion coefficients is refused; the softening, crack band and viscosity are off for ply discount.
G6  (2026-12-25) What the user is told: under the results what they do not say (delamination, mesh, a coupon without its
    holes and loads; 4-node elements for a part), why there is no ultimate load; the Run button's list refuses a coupon
    that bends, a Force on a cut edge under load control and a layup on a dome in a coupon, each with the way out; the
    panel shows the automatic values (S_T, Puck's slopes by the fibre: carbon 0.35 / 0.3, glass 0.3 / 0.25), takes no
    viscosity above 0.005 and names the end of the load by the loading chosen.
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
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")   # the summaries print ΔT, α (Run All reads a pipe)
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

    def run(ws, timeout=3000):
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
    t_ = rp.cd_lab.text()
    check("G6 a coupon's results say what they leave out", "delamination" in t_ and "plain flat laminate" in t_,
          t_[t_.find("Keep in mind"):][:300])
    rp.cd_lab.grab().save(os.path.join(OUT, "g6_coupon_text.png"))
    rep = rp.export_report(os.path.join(OUT, "g1_report.pdf"))
    check("G1 report", bool(rep))
    from solverstudio.gui import export
    page = export.report_html(rp, [])
    vs = [cdm.numbers(r) for r in ws.results]
    check("G6 the report has the loads and what they leave out",
          all(f"first-ply failure {v['P_fpf']:.5g}" in page and f"ultimate {v['P_ult']:.5g}" in page for v in vs)
          and "delamination" in page, page[page.find("Progressive damage"):][:300])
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
    issues, _n = ws.preflight()
    check("G6 a part with 4-node elements: refused", any("10-node" in x for x in issues), str(issues)[:200])
    st.quadratic = True
    st.mesh_size = 0.8              # (at the automatic size, 8,000 elements, 10 nodes each took longer than 50 minutes)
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
    t_ = damage_gui.text(ws)
    check("G6 a part's results say what they leave out", all(x in t_ for x in ("delamination", "Mesh Convergence Check")),
          t_[t_.find("Keep in mind"):][:400])
    ws.results_panel.cd_lab.grab().save(os.path.join(OUT, "g6_part_text.png"))
    c0 = dict(ws.results[0].cdamage)
    for why, part in (("events", "limit of failure steps"), ("end", "raise 'End of the load'")):
        ws.results[0].cdamage = dict(c0, reached=False, stopped="events" if why == "events" else "")
        t_ = damage_gui.text(ws)
        check(f"G6 no ultimate load ({why})", "ultimate load not reached" in t_ and part in t_
              and not any("ultimate" in k for k in cdm.key_outputs(st, ws.results[0])), t_[:260])
    cv = np.asarray(c0["curve"], float)
    ws.results[0].cdamage = dict(c0, curve=np.vstack([cv[:int(np.argmax(cv[:, 1])) + 1], cv[int(np.argmax(cv[:, 1]))] * [1.1, 0.8, 1.1, 0]]),
                                 plies_end=c0["plies_peak"])
    check("G6 no ultimate load (still holding)", "may still rise" in damage_gui.text(ws), damage_gui.text(ws)[:260])
    ws.results[0].cdamage = dict(c0, fpf_clamp=True)
    t_ = damage_gui.text(ws)
    check("G6 a first failure at a clamp is named", "clamped face" in t_ and "no fixed value" in t_, t_[t_.find("Keep in mind"):][:300])
    ws.results[0].cdamage = c0
    # the Run list: a Force on the cut edge under load control
    ws.close_results()
    st.damage = dict(st.damage, control="load", x_max=0.0)
    ws._changed()
    issues, _n = ws.preflight()
    check("G6 Force on a cut edge, load control: refused", any("cut edge" in x and "displacement control" in x for x in issues),
          str(issues)[:200])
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
    # ---------------------------------------------------------------- G6
    check("G6 automatic values of a carbon ply", d.ppt.text() == "automatic (0.35)" and d.ppc.text() == "automatic (0.3)"
          and d.st_.text() == "automatic (Yc / 2)", f"{d.ppt.text()}, {d.ppc.text()}, {d.st_.text()}")
    d.visc.setValue(0.03)
    check("G6 viscosity ends at 0.005", d.visc.value() == cdm.VISC_MAX == 0.005, str(d.visc.value()))
    d.resize(430, 1500)
    d.grab().save(os.path.join(OUT, "g6_panel_cdm.png"))
    lab = {}
    for k in ("load", "disp", "coupon"):
        d.ctl.setCurrentIndex(d.ctl.findData(k))
        for m_ in ("discount", "cdm"):
            d.method.setCurrentIndex(d.method.findData(m_))
            lab[k, m_] = d.end_lab.text()
    check("G6 the end of the load by the loading", "mm; 0 = until" in lab["disp", "discount"] and "past the failure" in lab["disp", "cdm"]
          and "your loads" in lab["load", "cdm"] and "strain" in lab["coupon", "cdm"], str(lab))
    keep = dict(st3.ortho)
    st3.ortho = dict(keep, E1=45.0, E2=12.0, G12=5.0, S23=50.0)
    dg = damage_gui.DamagePanel(ws3)
    dg.method.setCurrentIndex(dg.method.findData("discount"))
    dg.crit.setCurrentIndex(dg.crit.findData("puck"))
    check("G6 automatic values of a glass ply", dg.ppt.text() == "automatic (0.3)" and dg.ppc.text() == "automatic (0.25)"
          and dg.st_.text() == "automatic (S23 of Composite)" and dg.ppt.isEnabled() and not dg.st_.isEnabled(),
          f"{dg.ppt.text()}, {dg.ppc.text()}, {dg.st_.text()}")
    dg.resize(430, 1500)
    dg.grab().save(os.path.join(OUT, "g6_panel_puck.png"))
    st3.damage = {"method": "discount", "control": "coupon", "N": [1.0, 0.0, 0.0]}
    for what, layup, word in (("bends", dict(layup=[[0.25, 0], [0.25, 90]]), "mirror"),
                              ("lies on a dome", dict(layup_kind="ellipsoid", dome={"a": 20.0, "b": 10.0}), "flat layup")):
        st3.ortho = dict(keep, **layup)
        ws3._changed()
        issues, _n = ws3.preflight()
        check(f"G6 a coupon that {what}: refused", any(word in x for x in issues), str(issues)[:200])
    st3.ortho = keep
    # ---------------------------------------------------------------- G5
    st5, ws5 = workspace("Cured coupon", {"x": 4.0, "y": 4.0, "z": 1.0}, "g5")
    ud = dict(IM7_S, Yt=62.3, S12=92.3)                 # unidirectional strengths: the residual stress matters
    composite(ws5, IM7, ud, "0.25 0\n0.25 90\n0.25 90\n0.25 0")
    d = damage_gui.DamagePanel(ws5)
    d.method.setCurrentIndex(d.method.findData("discount"))
    check("G5 softening, crack band, viscosity off for ply discount", not d.soft.isEnabled() and not d.cband.isEnabled()
          and not d.visc.isEnabled())
    d.method.setCurrentIndex(d.method.findData("cdm"))
    check("G5 softening, crack band, viscosity on for continuum damage", d.soft.isEnabled() and d.cband.isEnabled()
          and d.visc.isEnabled())
    d.visc.setValue(0.0)
    d.epre.setCurrentIndex(d.epre.findData(next(k for k in damage_gui.ENERGY_PRESETS if k.startswith("IM7"))))
    d.soft.setCurrentIndex(d.soft.findData("exponential"))
    d.cband.setCurrentIndex(d.cband.findData("lower"))
    d.tpre.setCurrentIndex(d.tpre.findData(next(k for k in damage_gui.THERMAL_PRESETS if k.startswith("IM7"))))
    check("G5 thermal preset", d.dT.value() == -155.0 and d.cte["cte1"].value() == -5.5
          and d.cte["cte2"].value() == 25.8, f"{d.dT.value()} {d.cte['cte1'].value()} {d.cte['cte2'].value()}")
    d.ctl.setCurrentIndex(d.ctl.findData("coupon"))
    for wd, v in zip(d.N, (1.0, 0.0, 0.0)):
        wd.setValue(v)
    d.strain_ctl.setChecked(False)
    d.lc.setValue(0.1)
    d.steps.setValue(50)
    d.apply()
    check("G5 settings stored", st5.damage["softening"] == "exponential" and st5.damage["crack_band"] == "lower"
          and st5.damage["dT"] == -155.0 and st5.damage["cte1"] == -5.5 and st5.damage["cte2"] == 25.8,
          str({k: st5.damage.get(k) for k in ("softening", "crack_band", "dT", "cte1", "cte2")}))
    check("G5 summary", "exponential softening" in cdm.summary(st5) and "-155" in cdm.summary(st5), cdm.summary(st5))
    ws5._changed()
    issues, names = ws5.preflight()
    check("G5 ready", not issues and len(names) == 2, f"{issues} {names}")
    if not run(ws5):
        print("G5 RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws5.verdict
    for k, vals, sp in rows:
        print(f"    {k}: {[None if v is None else round(v, 6) for v in vals]}")
    G = dict(damage_gui.ENERGY_PRESETS[next(k for k in damage_gui.ENERGY_PRESETS if k.startswith("IM7"))])
    p = clt.ply_props(dict(IM7, **ud), dict(G, cte1=-5.5, cte2=25.8))
    lay = [(0.25, 0), (0.25, 90), (0.25, 90), (0.25, 0)]
    L = clt.Laminate(p, lay, dT=-155.0)
    eT = np.linalg.solve(L.A(), L.Nth())
    e1 = np.linalg.solve(L.A(), [1.0, 0, 0])
    x0 = float(np.min(clt.affine_events(L.ply_strains(eT) @ L.Q.T, L.ply_strains(e1, False) @ L.Q.T, p, "hashin")))
    x0_free = float(np.min(clt.hashin_factor(L.ply_strains(e1, False) @ L.Q.T, p)))
    path, _st = L.cdm_path([1.0, 0, 0], 0.1, ctrl=0, x_max=0.04, steps=4000, law="exponential")
    Nx = np.array([r_[1][0] for r_ in path])
    kk = np.nonzero(Nx[1:] < Nx[:-1] * (1 - 1e-9))[0]
    ult = float(Nx[kk[0]] if len(kk) else Nx.max())
    got = {k: vals for k, vals, _sp in rows}
    f_ = got["first-ply failure: resultant (N/mm)"]
    u_ = got["ultimate (last-ply) failure: resultant (N/mm)"]
    check("G5 verdict and values = CLT", status == "verified" and all(abs(x - x0) / x0 < 1e-3 for x in f_)
          and all(abs(x - ult) / ult < 5e-3 for x in u_),
          f"{status}; first ply {f_} (CLT on the thermal + load path {x0:.6g}; without the cure {x0_free:.6g}), "
          f"ultimate {u_} (CLT limit {ult:.6g}) N/mm")
    rp = ws5.results_panel
    check("G5 results text names the cure", rp.cd_lab is not None and "ΔT -155" in rp.cd_lab.text(),
          rp.cd_lab.text()[-300:] if rp.cd_lab else "")
    ws5.close_results()
    d = damage_gui.DamagePanel(ws5)
    d.visc.setValue(0.001)
    d.apply()
    check("G5 viscous regularisation stored", st5.damage["visc"] == 0.001 and "viscosity 0.001" in cdm.summary(st5),
          cdm.summary(st5))
    d = damage_gui.DamagePanel(ws5)
    d.tpre.setCurrentIndex(0)
    d.dT.setValue(-100.0)
    for wd in d.cte.values():
        wd.setValue(0.0)
    refused = False
    try:
        d.apply()
    except ValueError as e:
        refused = "thermal expansion" in str(e)
    check("G5 temperature change without expansion refused", refused)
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
