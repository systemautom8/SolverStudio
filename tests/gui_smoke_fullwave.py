"""GUI smoke: the full-wave electromagnetics study (close-out C7) through the real window.

G1 a WR-90 guide (interior): every panel opened and applied - Materials, two Ports (the TE10 mode shown from the
   face's shape; a curved face refused), Boundary, Frequency, Solvers; a plane wave refused in an interior study;
   the tree lists the ports with their modes; preflight clean, solvers FEniCSx + Elmer.
G2 run: VERIFIED, |S21| within 0.01 of 1; the S-parameter graph, every field entry drawn for both solvers, the
   Touchstone export written and read back.
G3 resonances with copper walls (the C1 cavity): VERIFIED, TE101 9.273 GHz and Q 7770 within 0.5 % / 3 %; the Q graph;
   the Elmer mode-field note shown.
G4 open study: PEC sphere (ka = 1) with a plane wave: VERIFIED, monostatic RCS within 5 % of Mie, the RCS graphs.
G5 Run All kind, autosave record and restore give the full-wave workspace again; the New Study catalogue lists it.
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, fullwave_ws as fws, recovery  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.modules.fullwave import exact as ex  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_fullwave")
os.makedirs(OUT, exist_ok=True)
INCH = 25.4
WANT = [a.upper() for a in sys.argv[1:]]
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
    ok = True

    def report(tag, good, txt):
        nonlocal ok
        ok &= bool(good)
        REPORTED[0] &= bool(good)
        print(f"{tag}: {txt}  {'PASS' if good else 'FAIL'}", flush=True)

    def make(name, geo):
        st = sm.StructStudy(name=name, type="fullwave")
        ws = fws.FullwaveWorkspace(st, geo, os.path.join(OUT, name.replace(" ", "_")))
        ws._quiet = True
        w._add(ws, st.name, "settings")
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
    a, b, L = 22.86, 10.16, 40.0
    ws, st = make("Guide", {"kind": "box", "path": "", "dims": {"x": a, "y": b, "z": L}, "scale_to_mm": 1.0})
    f = ws.tess.find_face
    z0, z1, side = f([0, 0, 0]), f([0, 0, L]), f([a / 2, 0, L / 2])
    r_mat = panel(ws, fws.FwMaterialsPanel(ws))

    def port(faces, name):
        def fill(p):
            p.faces.set_faces(faces)
            p.name.setText(name)
            fill.info = p.info.text()
        fill.info = ""
        return fill
    fp1 = port([z0], "In")
    r_p1 = panel(ws, fws.FwPortPanel(ws), fp1)
    fp2 = port([z1], "Out")
    r_p2 = panel(ws, fws.FwPortPanel(ws), fp2)
    n_ports = len(st.fw.get("ports", []))
    r_bad = panel(ws, fws.FwPortPanel(ws), port([side], "bad"))       # a wall face is a rectangle: accepted ...
    st.fw["ports"] = st.fw["ports"][:2]                               # (removed again: three ports not wanted)
    r_bnd = panel(ws, fws.FwBoundaryPanel(ws), lambda p: p.faces.set_faces([side]))
    r_pw = panel(ws, fws.FwPlaneWavePanel(ws))

    def freq(p):
        p.f0.setValue(8.0)
        p.f1.setValue(12.0)
        p.n.setValue(3)
        p.epw.setValue(6)
    r_fq = panel(ws, fws.FwFrequencyPanel(ws), freq)
    r_sv = panel(ws, fws.FwSolverPanel(ws))
    issues, names = ws.preflight()
    ws._tree()
    root = ws.tree.topLevelItem(0)
    texts = []

    def walk(it):
        texts.append(it.text(0))
        for i in range(it.childCount()):
            walk(it.child(i))
    walk(root)
    has_ports = sum(1 for t in texts if "TE10" in t) == 2
    report("G1 panels", r_mat[0] and r_p1[0] and r_p2[0] and n_ports == 2 and "TE10" in fp1.info and r_bnd[0]
           and not r_pw[0] and "open study" in r_pw[1] and r_fq[0] and r_sv[0] and not issues
           and sorted(names) == ["Elmer", "FEniCSx"] and has_ports,
           f"materials {r_mat}, ports {r_p1[0]}/{r_p2[0]} ({n_ports}; '{fp1.info[:70]}'), boundary {r_bnd[0]}, plane wave "
           f"refused '{r_pw[1][:60]}', frequency {r_fq[0]}, solvers {r_sv[0]} -> {names}, issues {issues}, tree ports "
           f"{has_ports}")
    # ---------------------------------------------------------------- G2 run
    if run_wait(ws, "G2"):
        status, names, rows, worst = ws.verdict
        rp = ws.results_panel
        S = [r.fw["S"] for r in ws.results]
        s21 = [float(np.max(np.abs(np.abs(s[:, 1, 0]) - 1))) for s in S]
        kinds = [rp.graph_kind.itemData(i) for i in range(rp.graph_kind.count())]
        for i in range(rp.graph_kind.count()):
            rp.graph_kind.setCurrentIndex(i)
            app.processEvents()
        nfield = rp.what.count()
        for si in range(rp.solver.count()):
            rp.solver.setCurrentIndex(si)
            for i in range(nfield):
                rp.what.setCurrentIndex(i)
                app.processEvents()
        path = rp.export_touchstone(os.path.join(OUT, "guide.s2p"))
        lines = [l for l in open(path, encoding="utf-8").read().splitlines() if l and l[0] not in "!#"]
        tsv = np.array([[float(x) for x in l.split()] for l in lines])
        s_sel = S[rp.solver.currentIndex()]               # the file holds the solver chosen in the panel
        ts_ok = tsv.shape == (3, 9) and abs(np.hypot(tsv[0, 3], tsv[0, 4]) - abs(s_sel[0, 1, 0])) < 1e-6
        w.grab().save(os.path.join(OUT, "g2_guide.png"))
        report("G2 run", status == "verified" and max(s21) < 0.01 and "S" in kinds and nfield == 4 and ts_ok,
               f"verdict {status} on {names}, ||S21| - 1| {s21}, graphs {kinds}, fields {nfield}, Touchstone {tsv.shape}")
    else:
        report("G2 run", False, "no results")
    # ---------------------------------------------------------------- G3 resonances
    ac, bc, dc = 0.9 * INCH, 0.4 * INCH, 0.9 * INCH
    ws3, st3 = make("Cavity", {"kind": "box", "path": "", "dims": {"x": ac, "y": bc, "z": dc}, "scale_to_mm": 1.0})

    def mat3(p):
        p.walls.setCurrentIndex(p.walls.findData("metal"))
        p.wall_sigma.setValue(57.0)
    r3m = panel(ws3, fws.FwMaterialsPanel(ws3), mat3)

    def fq3(p):
        p.f0.setValue(9.0)
        p.f1.setValue(9.5)
        p.n.setValue(1)
        p.eig.setChecked(True)
        p.nm.setValue(1)
        p.epw.setValue(6)
    r3f = panel(ws3, fws.FwFrequencyPanel(ws3), fq3)
    if r3m[0] and r3f[0] and run_wait(ws3, "G3"):
        status = ws3.verdict[0]
        rp = ws3.results_panel
        fr = [float(r.fw["eig_f"][0]) for r in ws3.results]
        q = [float(r.fw["eig_Q"][0]) for r in ws3.results]
        kinds = [rp.graph_kind.itemData(i) for i in range(rp.graph_kind.count())]
        notes = []
        for si in range(rp.solver.count()):
            rp.solver.setCurrentIndex(si)
            rp.what.setCurrentIndex(0)
            rp.redraw()
            app.processEvents()
            notes.append(rp.note.text())
        el_note = any("Elmer" in n for n in notes)
        good = (status == "verified" and all(abs(x - 9.273e9) / 9.273e9 < 0.005 for x in fr)
                and all(abs(x - 7770) / 7770 < 0.03 for x in q) and "Q" in kinds and el_note)
        w.grab().save(os.path.join(OUT, "g3_cavity.png"))
        report("G3 resonances", good, f"verdict {status}, f {[round(x / 1e9, 5) for x in fr]} GHz (9.273), Q "
                                      f"{[round(x) for x in q]} (7770), graphs {kinds}, Elmer field note {el_note}")
    else:
        report("G3 resonances", False, f"panels {r3m} {r3f}, no results")
    # ---------------------------------------------------------------- G4 open, plane wave
    if WANT and "G4" not in WANT:
        print("G4 skipped (not asked for)")
        return finish(w, ws, st, report, ok_ref=lambda: ok)
    R = 10.0
    ws4, st4 = make("Sphere", {"kind": "sphere", "path": "", "dims": {"r": R}, "scale_to_mm": 1.0})
    tag = int(ws4.tess.bodies[0])

    def mat4(p):
        p.mode.setCurrentIndex(p.mode.findData("open"))
        for t_, cb, *_r in p.rows:
            if t_ == tag:
                cb.setCurrentIndex(cb.findData("pec"))
    r4m = panel(ws4, fws.FwMaterialsPanel(ws4), mat4)
    r4p = panel(ws4, fws.FwPlaneWavePanel(ws4))
    fka = 0.1 * 299792458e3 / (2 * np.pi) / 1e9

    def fq4(p):
        p.f0.setValue(fka)
        p.f1.setValue(fka)
        p.n.setValue(1)
        p.epw.setValue(5)
        p.margin.setValue(0.4)
    r4f = panel(ws4, fws.FwFrequencyPanel(ws4), fq4)
    if r4m[0] and r4p[0] and r4f[0] and run_wait(ws4, "G4"):
        status = ws4.verdict[0]
        rp = ws4.results_panel
        mono = ex.mie_monostatic(R, fka * 1e9, None)
        errs = [abs(float(r.fw["rcs_mono"][0]) - mono) / mono for r in ws4.results]
        kinds = [rp.graph_kind.itemData(i) for i in range(rp.graph_kind.count())]
        for i in range(rp.graph_kind.count()):
            rp.graph_kind.setCurrentIndex(i)
            app.processEvents()
        w.grab().save(os.path.join(OUT, "g4_sphere.png"))
        report("G4 scattering", status == "verified" and max(errs) < 0.05 and "rcsE" in kinds and "rcsH" in kinds,
               f"verdict {status}, monostatic errors {[round(e * 100, 2) for e in errs]} %, graphs {kinds}")
    else:
        report("G4 scattering", False, f"panels {r4m} {r4p} {r4f}, no results")
    return finish(w, ws, st, report, ok_ref=lambda: ok)


def finish(w, ws, st, report, ok_ref):
    """G5 Run All kind, autosave / restore, catalogue - then the overall result."""
    app = QApplication.instance()
    kind = w._queue_kind(ws)
    rec = recovery.to_record(ws, "Guide")
    ws_r = recovery.restore(w, rec)
    app.processEvents()
    cat = [k for _g, k, *_r in gm.CATALOG]
    report("G5 Run All / restore / catalogue", kind == "struct" and isinstance(ws_r, fws.FullwaveWorkspace)
           and ws_r.study.fw.get("ports") == st.fw.get("ports") and "fullwave" in cat,
           f"Run All kind '{kind}', restored {type(ws_r).__name__}, ports kept "
           f"{ws_r.study.fw.get('ports') == st.fw.get('ports')}, catalogue has it {'fullwave' in cat}")
    good = ok_ref() and REPORTED[0]
    print("ALL PASS" if good else "SOME FAIL")
    return 0 if good else 1


if __name__ == "__main__":
    sys.exit(main())
