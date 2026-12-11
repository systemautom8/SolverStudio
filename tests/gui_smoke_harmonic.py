"""GUI smoke: Harmonic / random vibration through the real workspace - steel cantilever 10 x 6 x 100 mm, 1 N force
amplitude on the tip. New Study catalog entry, load menu (force / pressure amplitudes), Harmonic panel (apply / reopen
round trip of the flat PSD and of a PSD table, refusal of zero damping and of a bad table line), study tree item
(double-click opens the panel), run on every solver to VERIFIED, every result field drawn for every solver (amplitude,
stress and displacement at the peak), the response curve and the PSD graph drawn, the peak at the first natural
frequency (resonance), a video of one cycle, the report with both graphs."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.core import materials  # noqa: E402
from solverstudio.modules.structural import model as sm, harmonic as hm  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_harmonic")
os.makedirs(OUT, exist_ok=True)
STEEL = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()


def main():
    import imageio
    import numpy as np
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    w = gm.MainWindow()
    w.resize(1500, 950)
    w.show()
    in_catalog = any(c[0] == "Structural" and c[1] == "harmonic" and c[4] is None for c in gm.CATALOG)
    st = sm.StructStudy(name="Tip vibration", type="harmonic", material=STEEL, mesh_size=5.0)
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 6, "z": 100}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "beam"))
    w._add(ws, st.name, "graph")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    issues0, _ = ws.preflight()
    acts = [a.text() for tb in ws.findChildren(sw.QToolBar) for a in tb.actions()]
    check("G1 New Study catalog (Structural) and toolbar", in_catalog and "Harmonic" in acts and "Fixtures" in acts,
          f"catalog {in_catalog}; toolbar {[a for a in acts if a]}")
    check("G2 load menu: force and pressure amplitudes only", list(sw._load_types(st)) == ["force", "pressure"],
          str(list(sw._load_types(st))))
    # ---- Harmonic panel: flat PSD round trip
    p = sw.HarmonicPanel(ws)
    p.f0.setValue(100.0)
    p.f1.setValue(1500.0)
    p.n.setValue(40)
    p.zeta.setValue(2.0)
    p.modes.setValue(0)
    p.rnd.setChecked(True)
    p.kind.setCurrentIndex(p.kind.findData("flat"))
    p.level.setValue(1.0)
    p.pa.setValue(50.0)
    p.pb.setValue(2000.0)
    p.apply()
    p2 = sw.HarmonicPanel(ws)
    flat_rt = (abs(p2.zeta.value() - 2.0) < 1e-9 and p2.kind.currentData() == "flat" and abs(p2.pa.value() - 50) < 1e-9
               and abs(p2.pb.value() - 2000) < 1e-9 and abs(p2.level.value() - 1.0) < 1e-9 and p2.auto.isChecked()
               and st.harm_psd == [[50.0, 1.0], [2000.0, 1.0]] and abs(st.harm_zeta - 0.02) < 1e-12)
    # table round trip, then the refusals (zero damping, a bad table line) leave the study unchanged
    p2.kind.setCurrentIndex(p2.kind.findData("table"))
    p2.table.setPlainText("20, 0.01\n80; 0.04\n350\t0.04\n2000 0.007")
    p2.apply()
    p3 = sw.HarmonicPanel(ws)
    table_rt = p3.kind.currentData() == "table" and st.harm_psd == [[20, 0.01], [80, 0.04], [350, 0.04], [2000, 0.007]]
    refused = []
    for setup in ("zeta", "table"):
        p4 = sw.HarmonicPanel(ws)
        if setup == "zeta":
            p4.zeta.setValue(0.0)
        else:
            p4.table.setPlainText("20, 0.01\nabc\n2000, 0.007")
        try:
            p4.apply()
            refused.append(False)
        except ValueError:
            refused.append(True)
    unchanged = st.harm_psd == [[20, 0.01], [80, 0.04], [350, 0.04], [2000, 0.007]] and abs(st.harm_zeta - 0.02) < 1e-12
    p5 = sw.HarmonicPanel(ws)                         # back to the flat PSD for the run
    p5.kind.setCurrentIndex(p5.kind.findData("flat"))
    p5.level.setValue(1.0)
    p5.pa.setValue(50.0)
    p5.pb.setValue(2000.0)
    p5.apply()
    check("G3 Harmonic panel: flat PSD and table round trips, zero damping and a bad PSD line refused",
          flat_rt and table_rt and all(refused) and unchanged and st.harm_psd == [[50.0, 1.0], [2000.0, 1.0]],
          f"flat {flat_rt}, table {table_rt}, refused {refused}, unchanged {unchanged}")
    # ---- fixture and load (the real Load panel, force amplitude in +Y)
    f = ws.tess.find_face
    st.fixtures.append(sm.Fixture("fixed", [f([0, 0, 0])]))
    lp = sw.LoadPanel(ws, None, "force")
    lp.faces.set_faces([f([0, 0, 100])])
    lp.value.setValue(1.0)
    lp.dir.set((0, 1, 0))
    lp.apply()
    ws._changed()
    issues1, names = ws.preflight()
    items = []
    from PySide6.QtWidgets import QTreeWidgetItemIterator
    it = QTreeWidgetItemIterator(ws.tree)
    hitem = None
    while it.value():
        items.append(it.value().text(0))
        if (it.value().data(0, Qt.UserRole) or (None,))[0] == "harmonic":
            hitem = it.value()
        it += 1
    opened = False
    if hitem is not None:
        ws.tree.itemDoubleClicked.emit(hitem, 0)
        app.processEvents()
        opened = isinstance(ws.panel, sw.HarmonicPanel)
        ws.close_panel()
    check("G4 pre-run check and study tree", len(issues0) >= 2 and not issues1 and len(names) >= 2 and hitem is not None
          and opened and "Force amplitude" in " ".join(items),
          f"issues before set-up {len(issues0)}, after {issues1}; solvers {names}; tree item "
          f"'{hitem.text(0) if hitem else '-'}' opens the panel: {opened}")
    # ---- run
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and not any(m[0] == "warning" for m in msgs) and time.time() - t0 < 1800:
        app.processEvents()
        time.sleep(0.05)
    if ws.results_panel is None:
        print("RUN FAILED", msgs, flush=True)
        os._exit(1)
    status, vnames, rows, worst = ws.verdict
    rp = ws.results_panel
    good_run = status == "verified" and len(vnames) == len(names) >= 2
    check("G5 run on every solver, verdict", good_run, f"{status} on {vnames} (largest difference {worst * 100:.2g} %)")
    # ---- physics: the peak is the first resonance; amplification over the quasi-static start of the sweep
    phys = []
    for r in ws.results:
        h = r.harm
        fpk, apk = (float(x) for x in h["h_peak"])
        a0 = float(hm.amplitude(h["h_u"][0]))
        phys.append((r.solver.split(" ")[0], fpk, r.freqs[0], apk / a0, float(h["psd_rms"][0])))
    good_phys = all(abs(fpk / f1 - np.sqrt(1 - 2 * 0.02 ** 2)) < 2e-3 and amp > 10 for _n, fpk, f1, amp, _r in phys)
    check("G6 the peak is the first resonance (f1 sqrt(1 - 2 zeta^2)), amplified over the sweep start", good_phys,
          "; ".join(f"{n}: peak {fpk:.2f} Hz, f1 {f1:.2f} Hz, x{amp:.1f}, RMS {rms:.4g} mm" for n, fpk, f1, amp, rms in phys))
    # ---- every view for every solver
    drawn, errors = 0, []
    keys = [rp.field.itemData(i) for i in range(rp.field.count())]
    for si in range(rp.solver.count()):
        rp.solver.setCurrentIndex(si)
        for i in range(rp.field.count()):
            rp.field.setCurrentIndex(i)
            app.processEvents()
            pl = rp._plot
            if pl is None or not np.all(np.isfinite(pl["vals"])) or float(np.max(pl["vals"])) <= 0:
                errors.append((si, keys[i]))
            drawn += 1
    rp.minmax.setChecked(True)
    app.processEvents()
    mm = rp.min_max()
    rp.field.setCurrentIndex(rp.field.findData("h_amp"))
    app.processEvents()
    amp_max = float(np.max(rp._plot["vals"]))
    pk = float(ws.results[rp.solver.currentIndex()].harm["h_peak"][1])
    check("G7 every result view of every solver drawn (amplitude, stress and displacement at the peak), min / max",
          keys == ["h_amp", "vm", "disp"] and drawn == 3 * len(ws.results) and not errors and mm[1][0] > 0
          and amp_max >= pk * (1 - 1e-9),
          f"{drawn} views {keys}, problems {errors}; largest amplitude {amp_max:.5g} mm >= probe peak {pk:.5g} mm")
    shots = []
    for name_, wdg in (("response", rp.resp), ("psd", rp.psd_plot)):
        if wdg is None:
            shots.append(False)
            continue
        wdg.repaint()
        app.processEvents()
        img = wdg.grab()
        img.save(os.path.join(OUT, f"{name_}.png"))
        shots.append(not img.isNull() and img.width() > 100 and len(wdg.curves) == len(ws.results))
    check("G8 response curve and PSD graph (one line per solver, natural frequencies marked)",
          all(shots) and rp.resp is not None and len(rp.resp.marks) >= 1 and rp.harm_lab is not None
          and "RMS" in rp.harm_lab.text(), f"graphs drawn {shots}; marks {[round(x, 1) for x in rp.resp.marks[:3]]}")
    # ---- one cycle drawn as the video draws it (phase 0 .. 1), then the video and the report
    rp.field.setCurrentIndex(rp.field.findData("disp"))
    app.processEvents()
    cyc = []
    for fa in (0.0, 0.25, 0.5):
        rp._anim = fa
        rp.redraw()
        app.processEvents()
        cyc.append(float(np.max(rp._plot["vals"])))
    rp._anim = None
    rp.redraw()
    check("G9 one cycle drawn (displacement at 0, 1/4 and 1/2 of the period from the worst instant)",
          abs(cyc[2] - cyc[0]) <= 1e-9 * cyc[0] and cyc[1] < 0.5 * cyc[0],
          f"largest |u| {cyc[0]:.5g} / {cyc[1]:.3g} / {cyc[2]:.5g} mm (same at half a period, ~0 a quarter later)")
    if QApplication.platformName() == "offscreen":
        # the 3-D view has no OpenGL context on the offscreen platform: video frames and report plots cannot be grabbed
        print("G10 video and report: not on the offscreen platform (the 3-D view cannot be captured); run without "
              "QT_QPA_PLATFORM=offscreen for this step", flush=True)
    else:
        rp.field.setCurrentIndex(rp.field.findData("disp"))
        vid = rp.export_video(os.path.join(OUT, "harmonic.mp4"))
        nfr = 0
        if vid:
            rd = imageio.get_reader(vid)
            nfr = sum(1 for _ in rd)
            rd.close()
        rep = rp.export_report(os.path.join(OUT, "harmonic_report.pdf"))
        html = open(os.path.splitext(rep)[0] + ".html", encoding="utf-8").read() if rep else ""
        check("G10 video of one cycle and report (set-up, verdict, harmonic section, both graphs)",
              nfr == 48 and bool(rep) and "Harmonic response" in html and "VERIFIED" in html and "Response curve" in html
              and "response PSD" in html and os.path.exists(rep),
              f"video {nfr} frames; report {'ok' if rep else 'FAILED'}")
    bad = [m for m in msgs if m[0] in ("warning", "critical")]
    check("G11 no warning or error message", not bad, str(bad))
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
