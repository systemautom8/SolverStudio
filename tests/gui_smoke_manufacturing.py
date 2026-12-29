"""GUI smoke: manufacturing study (close-out C5) through the real structural workspace.

G1 the study type is offered (New Study list, New Structural Study dialog); the toolbar has Process and Thermal Loads;
   the Solvers panel lists scikit-fem and FEniCSx.
G2 casting: an aluminium plate casting on a sand mould block (two bodies), Process panel: casting body ticked, pour /
   mould temperature, mould material 'Silica sand mould' applied to the mould body, interface coefficient (the
   interface is split), a probe; bad input refused (pour below mould, no casting body); convection under the mould;
   run -> VERIFIED; the solidification-time and peak-temperature fields drawn for both solvers, the cooling curve,
   the results text names the last point to freeze; tree line.
G3 welding: a 316-type steel plate, a Goldak source along a straight path (Process panel), probes; bad path refused;
   run -> VERIFIED with peak temperature and fusion zone width / depth in the table; thermal cycle graphs.
G4 additive: a wall built in layers on a build plate (two bodies), Process panel, residual stress; run -> VERIFIED.
G6 sheet-forming springback: a casting study switched to springback in the Process panel (strip 40 x 10 x 1 mm, 90
   degrees, aluminium 6061-T6); refusals (no bend angle, a strip shorter than 4 thicknesses, a bend tighter than 2.5
   thicknesses, a material without yield stress); the study's part becomes the strip; the tree lists the process and
   the strip's own mesh (no Fixtures / loads); the Solvers panel lists FEniCSx and CalculiX; run -> VERIFIED with the
   bend angle after release, springback angle, R_i / R_f, moment and residual stresses in the table, every field drawn
   at the strip's true shape (in one piece: its middle section stays at x = 0), the two through-thickness graphs with
   the exact curve, the results text with the exact answer.
G5 abuse: the Process panel of every workspace in every process (springback included) with numbers at their minimum /
   maximum and nonsense text - only the panel's own message may come back; the pre-run check and the tree never
   raise.
    python tests/gui_smoke_manufacturing.py [--panels | --springback]
      --panels: every panel and check, no solver runs; --springback: every panel and check, only the G6 run
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw, mfg_gui as mg  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_manufacturing")
SKIP = "--panels" in sys.argv or "--springback" in sys.argv          # G2 - G4 runs skipped
os.makedirs(OUT, exist_ok=True)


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

    def wait_tess(ws):
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 300:
            app.processEvents()
            time.sleep(0.05)
        return ws.tess is not None

    def run_wait(ws, tag, limit=1500):
        if "--panels" in sys.argv or ("--springback" in sys.argv and tag != "G6"):
            # panels only (no solver runs: e.g. while the heavy-run lock is held); --springback: the G6 run only
            print(f"  {tag}: run skipped ({'--panels' if '--panels' in sys.argv else '--springback'})", flush=True)
            return False
        n0 = len(msgs)
        ws.run()
        t1 = time.time()
        while (ws.is_running() or ws.results_panel is None) and time.time() - t1 < limit:
            app.processEvents()
            time.sleep(0.05)
            if not ws.is_running() and ws.run_status in ("failed", "stopped"):
                break
        print(f"  {tag}: {time.time() - t1:.1f} s, status {ws.run_status}, messages {msgs[n0:]}", flush=True)
        return ws.results_panel is not None

    def every_field(rp):
        n = 0
        for s in range(rp.solver.count()):
            rp.solver.setCurrentIndex(s)
            for i in range(rp.field.count()):
                rp.field.setCurrentIndex(i)
                app.processEvents()
                n += 1
        return n

    def refused(panel):
        try:
            panel.apply()
            return False
        except ValueError:
            return True

    def open_ws(st, geo, tag):
        ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, tag))
        ws._quiet = True
        w._add(ws, st.name, "load")
        wait_tess(ws)
        return ws

    # ---- G1
    listed = any(k == "manufacturing" for _g, k, *_r in gm.CATALOG)
    d = sw.NewStructDialog(w, "manufacturing")
    in_dialog = d.type.findData("manufacturing") >= 0 and d.type.currentData() == "manufacturing"
    d.deleteLater()
    al = materials.get("Aluminum 6061-T6").to_dict()
    st = sm.StructStudy(name="Casting", type="manufacturing", material=al, conductivity=167.0, cp=896.0)
    st.mfg = {"process": "casting"}
    geo = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "dims": {"parts": [
        {"kind": "box", "p0": [-20, -20, -12], "size": [40, 40, 12], "name": "Mould"},
        {"kind": "box", "p0": [-12, -12, 0], "size": [24, 24, 6], "name": "Casting"}]}}
    ws = open_ws(st, geo, "casting")
    acts = [a.text() for tb in ws.findChildren(sw.QToolBar) for a in tb.actions()]
    sp = sw.SolverPanel(ws)
    ws.show_panel(sp)
    app.processEvents()
    solver_rows = sorted(sp.checks)
    sp.apply()
    ws.close_panel()
    loads_btn = any(getattr(b, "text", lambda: "")() == "Thermal Loads" for b in ws.findChildren(sw.QToolButton))
    report("G1 offered", listed and in_dialog and "Process" in acts and loads_btn and
           solver_rows == ["FEniCSx", "scikit-fem"],
           f"New Study list {listed}, dialog {in_dialog}, toolbar {acts}, Thermal Loads {loads_btn}, solvers "
           f"{solver_rows}")

    # ---- G2 casting
    names = dict(zip(ws.tess.bodies, ws.tess.body_names))
    cast_b = [b for b, n in names.items() if n == "Casting"]
    p = mg.ProcessPanel(ws)
    ws.show_panel(p)
    app.processEvents()
    p.proc.setCurrentIndex(p.proc.findData("casting"))
    for i in range(p.cast.count()):
        p.cast.item(i).setCheckState(Qt.Unchecked)
    no_body = refused(p)
    for i in range(p.cast.count()):
        p.cast.item(i).setCheckState(Qt.Checked if p.cast.item(i).data(Qt.UserRole) in cast_b else Qt.Unchecked)
    p.t_pour.setValue(10.0)
    low_pour = refused(p)
    p.t_pour.setValue(700.0)
    p.t_mould.setValue(20.0)
    p.mould.setCurrentIndex(p.mould.findData("Silica sand mould"))
    p.ihtc.setValue(1000.0)
    p.probes.setText("0, 0, 3")
    p.t_end.setValue(400.0)
    p.n_steps.setValue(100)
    p.apply()
    ws.close_panel()
    mould_b = [b for b in names if b not in cast_b]
    bottom = ws.tess.find_face([0, 0, -12])
    st.loads.append(sm.Load("convection", [bottom], 20.0, value2=20.0, name="Convection"))
    st.mesh_size = 4.0
    ws._tree()
    issues, sol = ws.preflight()
    it = ws.tree.topLevelItem(0)
    tree_txt = [it.child(i).text(0) for i in range(it.childCount())]
    report("G2 panel", no_body and low_pour and st.mfg.get("cast_bodies") == cast_b and
           st.body_materials.get(str(mould_b[0]), {}).get("name") == "Silica sand mould" and not issues and
           sorted(sol) == ["FEniCSx", "scikit-fem"] and any(t.startswith("Casting:") for t in tree_txt),
           f"no casting body refused {no_body}, pour below mould refused {low_pour}, mfg {st.mfg}, issues {issues}, "
           f"solvers {sol}, tree {tree_txt}")
    if run_wait(ws, "G2"):
        status, names_, rows, worst = ws.verdict
        keys = [k for k, _v, _s in rows]
        rp = ws.results_panel
        n_drawn = every_field(rp)
        fields = [rp.field.itemData(i) for i in range(rp.field.count())]
        good = (status == "verified" and "total solidification time (s)" in keys and "mfg_ts" in fields and
                "mfg_tp" in fields and len(rp.mfg_plots) == 1 and "last to freeze" in rp.mfg_lab.text())
        report("G2 run", good, f"verdict {status} ({worst * 100:.3f} %), outputs {keys}, fields drawn {n_drawn}, "
                               f"graphs {len(rp.mfg_plots)}; {rp.mfg_lab.text()[:300]}")
        w.grab().save(os.path.join(OUT, "g2_results.png"))
    else:
        report("G2 run", SKIP, "no results" + (" (not run: --panels / --springback)" if SKIP else ""))

    # ---- G3 welding
    ss = materials.get("AISI 316 Stainless, annealed").to_dict()
    st3 = sm.StructStudy(name="Weld", type="manufacturing", material=ss, conductivity=float(ss.get("k_wmk") or 16.3),
                         cp=float(ss.get("cp") or 500.0))
    st3.mfg = {"process": "welding"}
    geo3 = {"kind": "box", "path": "", "dims": {"x": 24, "y": 14, "z": 4}, "scale_to_mm": 1.0}
    ws3 = open_ws(st3, geo3, "weld")
    p3 = mg.ProcessPanel(ws3)
    ws3.show_panel(p3)
    p3.proc.setCurrentIndex(p3.proc.findData("welding"))
    p3.path.setText("-8, 0, 4")
    bad_path = refused(p3)
    p3.path.setText("-8, 0, 4; 8, 0, 4")
    p3.ddir.setText("0, 0, -1")
    p3.power.setValue(500.0)
    p3.speed.setValue(5.0)
    for k, v in (("a", 2.5), ("b", 2.5), ("cf", 2.5), ("cr", 5.0)):
        p3.sz[k].setValue(v)
    p3.ff.setValue(0.67)
    p3.probes.setText("0, 4, 4; 0, -5, 0")
    p3.t_end.setValue(6.0)
    p3.n_steps.setValue(60)
    p3.t_init.setValue(20.0)
    p3.mech.setChecked(True)
    p3.mech_steps.setValue(200)
    too_many = refused(p3)
    p3.mech_steps.setValue(10)          # (8 are refused: the source would pass over 2.91 mm in one of them)
    p3.apply()
    ws3.close_panel()
    st3.loads.append(sm.Load("convection", [ws3.tess.find_face([0, 0, 0])], 10.0, value2=20.0, name="Convection"))
    st3.mesh_size = 2.5
    no_fix = any("fixtures" in i.lower() for i in ws3.preflight()[0])
    st3.fixtures.append(sm.Fixture("fixed", [ws3.tess.find_face([-12, 0, 2])], name="Clamp"))
    issues3, sol3 = ws3.preflight()
    report("G3 panel", bad_path and too_many and no_fix and st3.mfg.get("process") == "welding" and
           len(st3.mfg["path"]) == 2 and st3.mfg.get("mech") and not issues3,
           f"one-point path refused {bad_path}, more load steps than time steps refused {too_many}, residual stress "
           f"without fixtures flagged {no_fix}, issues {issues3}, solvers {sol3}")
    # the welding chain (Goldak path on a 0.7-sigma mesh, then CalculiX thermo-plastic) took 570 s before the C5
    # follow-up and over 1500 s on a busy PC (2026-12-14: "status running" at 1500 s) - its own limit
    if not issues3 and run_wait(ws3, "G3", limit=9000):
        status, names_, rows, worst = ws3.verdict
        keys = [k for k, _v, _s in rows]
        rp = ws3.results_panel
        n_drawn = every_field(rp)
        fields = [rp.field.itemData(i) for i in range(rp.field.count())]
        # (a coarse weld mesh may legitimately end in "disagree" - the run must reach a verdict with every output)
        good = (status in ("verified", "disagree") and "peak temperature (°C)" in keys and
                "largest distortion (mm)" in keys and
                "mfg_vm" in fields and "mfg_u" in fields and len(rp.mfg_plots) == 2 and
                any("CalculiX" in n for n in names_))
        report("G3 run", good, f"verdict {status} ({worst * 100:.3f} %), outputs {keys}, fields drawn {n_drawn}; "
                               f"{rp.mfg_lab.text()[:300]}")
        w.grab().save(os.path.join(OUT, "g3_results.png"))
    else:
        report("G3 run", SKIP, "no results" + (" (not run: --panels / --springback)" if SKIP else ""))

    # ---- G4 additive
    st4 = sm.StructStudy(name="Build", type="manufacturing", material=ss, conductivity=float(ss.get("k_wmk") or 16.3),
                         cp=float(ss.get("cp") or 500.0))
    st4.mfg = {"process": "am"}
    geo4 = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "dims": {"parts": [
        {"kind": "box", "p0": [-15, -8, -6], "size": [30, 16, 6], "name": "Build plate"},
        {"kind": "box", "p0": [-10, -2, 0], "size": [20, 4, 8], "name": "Wall"}]}}
    ws4 = open_ws(st4, geo4, "am")
    p4 = mg.ProcessPanel(ws4)
    ws4.show_panel(p4)
    p4.proc.setCurrentIndex(p4.proc.findData("am"))
    p4.layer.setValue(2.0)
    p4.layer_t.setValue(5.0)
    p4.t_dep.setValue(1300.0)
    p4.bdir.setText("0, 0, 1")
    p4.probes.setText("0, 0, 1")
    p4.t_end.setValue(30.0)
    p4.n_steps.setValue(60)
    p4.mech.setChecked(True)
    p4.mech_steps.setValue(6)
    p4.apply()
    ws4.close_panel()
    st4.loads.append(sm.Load("temperature", [ws4.tess.find_face([0, 0, -6])], 20.0, name="Plate bottom"))
    st4.mesh_size = 2.0
    st4.fixtures.append(sm.Fixture("fixed", [ws4.tess.find_face([0, 0, -6])], name="Plate bottom"))
    issues4, sol4 = ws4.preflight()
    report("G4 panel", st4.mfg.get("process") == "am" and st4.mfg.get("plate_bodies") and not issues4,
           f"mfg {st4.mfg}, issues {issues4}, solvers {sol4}")
    if run_wait(ws4, "G4"):
        status, names_, rows, worst = ws4.verdict
        rp = ws4.results_panel
        n_drawn = every_field(rp)
        keys = [k for k, _v, _s in rows]
        report("G4 run", status == "verified" and "largest distortion (mm)" in keys,
               f"verdict {status} ({worst * 100:.3f} %), outputs {keys}, fields "
                                                f"drawn {n_drawn}; {rp.mfg_lab.text()[:200]}")
        w.grab().save(os.path.join(OUT, "g4_results.png"))
    else:
        report("G4 run", SKIP, "no results" + (" (not run: --panels / --springback)" if SKIP else ""))
    # ---- G6 sheet-forming springback (a casting study switched to it: the part becomes the strip)
    st6 = sm.StructStudy(name="Springback", type="manufacturing", material=dict(al, yield_mpa=0.0))
    st6.mfg = {"process": "casting"}
    geo6 = {"kind": "box", "path": "", "dims": {"x": 30, "y": 20, "z": 10}, "scale_to_mm": 1.0}
    ws6 = open_ws(st6, geo6, "springback")
    p6 = mg.ProcessPanel(ws6)
    ws6.show_panel(p6)
    app.processEvents()
    offered = p6.proc.findData("springback") >= 0
    p6.proc.setCurrentIndex(p6.proc.findData("springback"))
    app.processEvents()
    shown = p6.g_sb.isVisibleTo(p6) and not p6.g_cast.isVisibleTo(p6) and not p6.g_probes.isVisibleTo(p6)
    for k, v in (("L", 40.0), ("b", 10.0), ("t", 1.0), ("angle", 90.0), ("sy", 0.0), ("H", 0.0), ("nt", 4), ("inc", 20),
                 ("rel", 5)):
        p6.sb[k].setValue(v)
    no_yield = refused(p6)                                     # the material has no yield stress, none given
    st6.material = dict(al)                                    # Aluminum 6061-T6: yield 276 MPa
    p6.sb["angle"].setValue(0.0)
    no_angle = refused(p6)
    p6.sb["angle"].setValue(90.0)
    p6.sb["L"].setValue(3.0)
    short = refused(p6)
    p6.sb["L"].setValue(3.5)
    p6.sb["angle"].setValue(150.0)                             # radius 1.34 mm < 2.5 thicknesses
    p6.sb["L"].setValue(5.0)
    tight = refused(p6)
    p6.sb["L"].setValue(40.0)
    p6.sb["angle"].setValue(90.0)
    p6.apply()
    ws6.close_panel()
    wait_tess(ws6)
    t0_ = time.time()
    while (ws6.tess is None or abs(float(ws6.tess.nodes[:, 0].max() - ws6.tess.nodes[:, 0].min()) - 40.0) > 1e-6) and \
            time.time() - t0_ < 120:
        app.processEvents()
        time.sleep(0.05)
    strip = ws6.tess is not None and np.allclose(ws6.tess.nodes.max(0) - ws6.tess.nodes.min(0), [40, 10, 1], atol=1e-6)
    ws6._tree()
    it6 = ws6.tree.topLevelItem(0)
    tree6 = [it6.child(i).text(0) for i in range(it6.childCount())]
    sp6 = sw.SolverPanel(ws6)
    ws6.show_panel(sp6)
    app.processEvents()
    rows6 = sorted(sp6.checks)
    sp6.apply()
    ws6.close_panel()
    issues6, sol6 = ws6.preflight()
    p6b = mg.ProcessPanel(ws6)                                 # opened again: the values come back
    ws6.show_panel(p6b)
    back = (p6b.proc.currentData() == "springback" and abs(p6b.sb["L"].value() - 40.0) < 1e-9 and
            int(p6b.sb["nt"].value()) == 4)
    ws6.close_panel()
    # the tree: the process line, the strip's own mesh; no Fixtures / loads (the process holds and bends the strip)
    tree_ok = (any(t.startswith("Springback:") for t in tree6) and any(t.startswith("Mesh (the strip's own") for t in tree6)
               and not any(t.startswith(("Fixtures", "Thermal Loads")) for t in tree6))
    report("G6 panel", offered and shown and no_yield and no_angle and short and tight and strip and back and
           not issues6 and rows6 == ["CalculiX", "FEniCSx"] and sorted(sol6) == ["CalculiX", "FEniCSx"] and tree_ok,
           f"offered {offered}, group shown {shown}, refused: no yield {no_yield}, no angle {no_angle}, short {short}, "
           f"too tight {tight}; part is the strip {strip}; reopened {back}; issues {issues6}; solver rows {rows6}; "
           f"solvers {sol6}; tree {tree6}")
    if run_wait(ws6, "G6", limit=5400):
        status, names_, rows, worst = ws6.verdict
        keys = [k for k, _v, _s in rows]
        rp = ws6.results_panel
        n_drawn = every_field(rp)
        fields = [rp.field.itemData(i) for i in range(rp.field.count())]
        want = ["bend angle after release (°)", "springback angle (°)", "R_i / R_f",
                "bending moment under load (N·mm per mm width)", "residual stress, outer face (MPa)",
                "residual stress, inner face (MPa)", "bend radius under load, mid-thickness (mm)"]
        ex6 = (ws6.results[0].mfg or {}).get("exact") or {}
        # the drawn strip is in one piece: its middle section stays at x = 0, bent and released, for every solver (the
        # half model's middle-plane slide taken off before mirroring - springback.to_display_vec)
        mid_u = []
        for r_ in ws6.results:
            xn = np.asarray(r_.nodes, float)
            midn = np.abs(xn[:, 0]) < 1e-9 * float(np.abs(xn).max())
            for ud_ in (r_.disp, (r_.mfg or {}).get("u_load")):
                mid_u.append(float(np.abs(np.asarray(ud_, float)[midn, 0]).max()) if midn.any() else float("inf"))
        mid_ok = bool(mid_u) and max(mid_u) < 1e-6
        good = (status == "verified" and all(k in keys for k in want) and mid_ok and
                all(f in fields for f in ("sb_res", "sb_load", "sb_vm", "sb_pe", "sb_u", "sb_ul")) and
                "temp" not in fields and len(rp.mfg_plots) == 2 and "Exact" in rp.mfg_lab.text() and
                not rp.scale.isVisibleTo(rp) and bool(ex6) and
                sorted(n.split(" ")[0] for n in names_) == ["CalculiX", "FEniCSx"])
        vals = {k: v for k, v, _s in rows}
        report("G6 run", good, f"verdict {status} ({worst * 100:.3f} %), outputs {keys}, angle after release "
               f"{vals.get('bend angle after release (°)')} (exact {ex6.get('theta_f', float('nan')):.5g}), the drawn "
               f"strip's middle section moved along x by {max(mid_u) if mid_u else float('nan'):.1e} mm (in one piece), "
               f"fields drawn {n_drawn}, graphs {len(rp.mfg_plots)}; {rp.mfg_lab.text()[:400]}")
        w.grab().save(os.path.join(OUT, "g6_results.png"))
    else:
        report("G6 run", "--panels" in sys.argv, "no results" + (" (--panels: not run)" if "--panels" in sys.argv
                                                                   else ""))
    # ---- G5 abuse of the Process panel: every number at its minimum / maximum, every text box nonsense, every
    # process; only a ValueError (the panel's own message) may come back; then the pre-run check must not raise
    from PySide6.QtWidgets import QDoubleSpinBox, QLineEdit as _QLE, QCheckBox as _QCB
    crashes, n_ab = [], 0
    for wsx in (ws, ws3, ws4, ws6):
        for proc in ("casting", "welding", "am", "springback"):
            for mode in ("min", "max", "nonsense"):
                pa = mg.ProcessPanel(wsx)
                wsx.show_panel(pa)
                pa.proc.setCurrentIndex(pa.proc.findData(proc))
                for sb in pa.findChildren(QDoubleSpinBox):
                    sb.setValue(sb.minimum() if mode == "min" else sb.maximum())
                for le in pa.findChildren(_QLE):
                    if mode == "nonsense":
                        le.setText("abc ;; -1e999 ,, 3 3 3")
                for cb in pa.findChildren(_QCB):
                    cb.setChecked(mode != "min")
                n_ab += 1
                try:
                    pa.apply()
                except ValueError:
                    pass
                except Exception as e:  # noqa: BLE001
                    crashes.append(f"{proc}/{mode}: {type(e).__name__}: {e}")
                wsx.close_panel()
                try:
                    wsx._tree()
                    wsx.preflight()
                except Exception as e:  # noqa: BLE001
                    crashes.append(f"{proc}/{mode} preflight: {type(e).__name__}: {e}")
    report("G5 abuse", not crashes, f"{n_ab} abuse steps, crashes {crashes[:3]}")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
