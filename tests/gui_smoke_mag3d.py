"""GUI smoke: the 3-D magnetostatic study (close-out B10) through the real window.

G1 a magnet sphere above a soft-iron block: every panel opened and applied - Materials (each body kind chosen in turn
   in the table: air, linear, nonlinear with a preset and with a custom table, magnet, coil; then magnet + linear
   iron), Applied Field, Probes / Forces (two probes, force on both bodies), Mesh, Solvers; bad inputs refused (a
   probe line with two numbers, a B-H table that does not increase); tree lists the bodies; preflight clean.
G2 run: VERIFIED by FEniCSx + Elmer; every field entry (|B|, |H|, Bx, By, Bz, with and without air) drawn for both
   solvers; the energy / forces / probes text; the iron is pulled towards the magnet (force on the block towards it).
G3 a coil (tube, ampere-turns) in an applied field option: run VERIFIED, B at the centre within 2 % of the exact
   thick-solenoid value (with the outer-sphere image).
G4 Run All kind, autosave record and restore give the magnetostatic workspace again with its settings; the New Study
   catalogue lists it.
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, mag3d_ws as mws, recovery  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.modules.mag3d import exact as ex  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_mag3d")
os.makedirs(OUT, exist_ok=True)
REPORTED = [True]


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

    def report(tag, good, txt):
        REPORTED[0] &= bool(good)
        print(f"{tag}: {txt}  {'PASS' if good else 'FAIL'}", flush=True)

    def make(name, geo):
        st = sm.StructStudy(name=name, type="mag3d")
        ws = mws.Mag3dWorkspace(st, geo, os.path.join(OUT, name.replace(" ", "_")))
        ws._quiet = True
        w._add(ws, st.name, "magnet")
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 300:
            app.processEvents()
            time.sleep(0.05)
        return ws, st

    def panel(ws, p, fill=None):
        ws.show_panel(p)
        app.processEvents()
        if fill:
            fill(p)
        try:
            ok_ = p.apply() is not False
            err = ""
        except ValueError as e:
            ok_, err = False, str(e)
        ws.close_panel()
        ws._changed()
        return ok_, err

    def run_wait(ws, tag):
        n0 = len(msgs)
        ws.run()
        t1 = time.time()
        while (ws.is_running() or ws.results_panel is None) and time.time() - t1 < 1800:
            app.processEvents()
            time.sleep(0.05)
            if not ws.is_running() and ws.run_status in ("failed", "stopped"):
                break
        print(f"  {tag}: {time.time() - t1:.1f} s, status {ws.run_status}, messages {msgs[n0:]}", flush=True)
        return ws.results_panel is not None

    # ---------------------------------------------------------------- G1 panels
    parts = [{"kind": "sphere", "c": [0, 0, 15.0], "r": 5.0, "name": "Magnet"},
             {"kind": "box", "p0": [-10, -10, -4.0], "size": [20, 20, 8], "name": "Block"}]
    ws, st = make("Magnet over block", {"kind": "parts", "path": "", "scale_to_mm": 1.0,
                                        "dims": {"parts": parts}})
    tags = [int(b) for b in ws.tess.bodies]
    names = dict(zip(tags, ws.tess.body_names))
    mag_tag = next(t for t in tags if names[t] == "Magnet")
    blk_tag = next(t for t in tags if names[t] == "Block")
    row = {t: i for i, t in enumerate(tags)}
    kinds_seen = []

    def every_kind(p):
        cb = p.table.cellWidget(row[blk_tag], 1)
        for k in ("air", "linear", "nonlinear", "magnet", "coil"):
            cb.setCurrentIndex(cb.findData(k))
            app.processEvents()
            kinds_seen.append(p.stack.currentIndex() == p.pages[k])
    r_all = panel(ws, mws.M3MaterialsPanel(ws), every_kind)

    def bad_curve(p):
        cb = p.table.cellWidget(row[blk_tag], 1)
        cb.setCurrentIndex(cb.findData("nonlinear"))
        p.curve.setCurrentIndex(p.curve.findData("custom"))
        p.table_txt.setPlainText("0 0\n100 1.0\n50 1.2")
    r_badc = panel(ws, mws.M3MaterialsPanel(ws), bad_curve)

    def good_curve(p):
        cb = p.table.cellWidget(row[blk_tag], 1)
        cb.setCurrentIndex(cb.findData("nonlinear"))
        p.curve.setCurrentIndex(p.curve.findData("custom"))
        p.table_txt.setPlainText("0 0\n200 0.5\n400 1.0\n1000 1.4\n10000 1.8")
    r_goodc = panel(ws, mws.M3MaterialsPanel(ws), good_curve)
    custom_ok = isinstance(st.mag3d["bodies"][str(blk_tag)].get("bh"), list)

    def final(p):
        cm = p.table.cellWidget(row[mag_tag], 1)
        cm.setCurrentIndex(cm.findData("magnet"))
        p.table.selectRow(row[mag_tag])
        p._select(row[mag_tag])
        p.br.setValue(1.2)
        p.mdir.set([0, 0, 1])
        p.mu_m.setValue(1.05)
        cb = p.table.cellWidget(row[blk_tag], 1)
        cb.setCurrentIndex(cb.findData("linear"))
        p.table.selectRow(row[blk_tag])
        p._select(row[blk_tag])
        p.mu.setValue(1000.0)
    r_mat = panel(ws, mws.M3MaterialsPanel(ws), final)
    bodies = st.mag3d.get("bodies", {})
    mat_ok = bodies.get(str(mag_tag), {}).get("kind") == "magnet" and \
        bodies.get(str(blk_tag), {}).get("kind") == "linear" and abs(bodies[str(blk_tag)]["mu_r"] - 1000) < 1e-9
    r_fld = panel(ws, mws.M3FieldPanel(ws), lambda p: p.mag.setValue(0.0))
    r_badp = panel(ws, mws.M3ProbePanel(ws), lambda p: p.txt.setPlainText("0 0"))

    def probes(p):
        p.txt.setPlainText("0 0 15\n0 0 7")
        for c in p.checks.values():
            c.setChecked(True)
    r_prb = panel(ws, mws.M3ProbePanel(ws), probes)

    def mesh(p):
        p.h.setValue(1.5)
        p.circle.setValue(24)
        p.air.setValue(4.0)
    r_msh = panel(ws, mws.M3MeshPanel(ws), mesh)
    r_slv = panel(ws, mws.M3SolverPanel(ws))
    issues, solvers = ws.preflight()
    ws._tree()
    texts = []

    def walk(it):
        texts.append(it.text(0))
        for i in range(it.childCount()):
            walk(it.child(i))
    walk(ws.tree.topLevelItem(0))
    tree_ok = any("magnet, Br 1.2" in t for t in texts) and any("mu_r 1000" in t for t in texts)
    report("G1 panels", r_all[0] and all(kinds_seen) and not r_badc[0] and r_goodc[0] and custom_ok and r_mat[0]
           and mat_ok and r_fld[0] and not r_badp[0] and r_prb[0] and len(st.mag3d["probes"]) == 2 and r_msh[0]
           and r_slv[0] and not issues and sorted(solvers) == ["Elmer", "FEniCSx"] and tree_ok,
           f"every kind page {kinds_seen}, bad curve refused '{r_badc[1][:60]}', custom curve kept {custom_ok}, "
           f"materials {r_mat} {mat_ok}, field {r_fld[0]}, bad probe refused '{r_badp[1][:40]}', probes {r_prb[0]}, "
           f"mesh {r_msh[0]}, solvers {r_slv[0]} -> {solvers}, issues {issues}, tree {tree_ok}")
    # ---------------------------------------------------------------- G2 run
    if run_wait(ws, "G2"):
        status = ws.verdict[0]
        rp = ws.results_panel
        drawn = 0
        for si in range(rp.solver.count()):
            rp.solver.setCurrentIndex(si)
            for wi in range(rp.what.count()):
                rp.what.setCurrentIndex(wi)
                for air in (False, True):
                    rp.air.setChecked(air)
                    app.processEvents()
                    drawn += 1
        w.grab().save(os.path.join(OUT, "g2_magnet_block.png"))
        info = rp.info.text()
        for k, vals, sp in ws.verdict[2]:
            print(f"    {k}: {vals} spread {sp}", flush=True)
        fz = [r.mag["forces"][blk_tag][0][2] for r in ws.results]
        report("G2 run", status == "verified" and drawn == 2 * 5 * 2 and "Stored energy" in info
               and "Force on Block" in info and all(f > 0 for f in fz),
               f"verdict {status}, {drawn} views drawn, force on the block towards the magnet {[round(f, 4) for f in fz]} N, "
               f"info '{info[:90]}'")
    else:
        report("G2 run", False, "no results")
    # ---------------------------------------------------------------- G3 coil
    a1, a2, L = 20.0, 30.0, 40.0
    ws3, st3 = make("Coil", {"kind": "tube", "path": "", "dims": {"ro": a2, "ri": a1, "h": L}, "scale_to_mm": 1.0})
    t3 = int(ws3.tess.bodies[0])

    def coil(p):
        cb = p.table.cellWidget(0, 1)
        cb.setCurrentIndex(cb.findData("coil"))
        p._select(0)
        p.cmode.setCurrentIndex(p.cmode.findData("NI"))
        p.ni.setValue(1000.0)
        p.axis.set([0, 0, 1])
    r3m = panel(ws3, mws.M3MaterialsPanel(ws3), coil)
    r3p = panel(ws3, mws.M3ProbePanel(ws3), lambda p: p.txt.setPlainText(f"0 0 {L / 2}"))

    def mesh3(p):
        p.h.setValue(6.0)
        p.circle.setValue(32)
        p.grow.setValue(0.15)
    r3h = panel(ws3, mws.M3MeshPanel(ws3), mesh3)
    if r3m[0] and r3p[0] and r3h[0] and run_wait(ws3, "G3"):
        J = 1000.0 / ((a2 - a1) * L * 1e-6)
        Bex = ex.thick_coil_center(J, a1 * 1e-3, a2 * 1e-3, L * 1e-3, ws3.mesh.radius * 1e-3)
        errs = [float(np.linalg.norm(r.mag["probe_B"][0])) / Bex - 1 for r in ws3.results]
        report("G3 coil", ws3.verdict[0] == "verified" and max(abs(e) for e in errs) < 0.02
               and st3.mag3d["bodies"][str(t3)]["kind"] == "coil",
               f"verdict {ws3.verdict[0]}, B at the centre vs exact {Bex * 1e3:.4f} mT: "
               f"{[round(e * 100, 2) for e in errs]} %")
    else:
        report("G3 coil", False, f"panels {r3m} {r3p} {r3h}, no results")
    # ---------------------------------------------------------------- G4 restore
    kind = w._queue_kind(ws)
    rec = recovery.to_record(ws, "Magnet over block")
    ws_r = recovery.restore(w, rec)
    app.processEvents()
    cat = [k for _g, k, *_r in gm.CATALOG]
    report("G4 Run All / restore / catalogue", kind == "struct" and isinstance(ws_r, mws.Mag3dWorkspace)
           and ws_r.study.mag3d.get("bodies") == st.mag3d.get("bodies") and "mag3d" in cat,
           f"Run All kind '{kind}', restored {type(ws_r).__name__}, settings kept "
           f"{ws_r.study.mag3d.get('bodies') == st.mag3d.get('bodies')}, catalogue has it {'mag3d' in cat}")
    print("ALL PASS" if REPORTED[0] else "SOME FAIL")
    return 0 if REPORTED[0] else 1


if __name__ == "__main__":
    sys.exit(main())
