"""GUI smoke: the Flutter study (close-out B14) - 2-D transient fluid-structure interaction, FEniCSx + Elmer.
  G1 New Study lists "Flutter" under Fluid Flow; the tab opens with its tree (Channel, Cylinder, Flap, Fluid, Flap
     material, Analysis, Mesh, Solvers, Results) and the model drawn
  G2 File > Examples loads Turek-Hron FSI1 / FSI2 / FSI3: every value equals the authors' parameter tables, typed in
     here (docs/research_flutter.md section 1: geometry, fluid, flap; E = 2 mu (1 + nu))
  G3 every property panel opens and applies (a changed flap length reaches the values and the tree); a flap thicker
     than the cylinder and a flow that would be turbulent are refused with a message and not applied
  G4 the Solvers panel lists FEniCSx and Elmer, each described
  G5 FSI1 (steady) on a coarse mesh runs on both solvers to its verdict: VERIFIED, the value table holds both solvers
     and the published values, the banner says VERIFIED and the page that such a run cannot show flutter; the values
     read back from the CSV are those of the table
  G6 a short run over time (flap starting from rest, 0.3 s) on both solvers: NOT FINISHED, with how each solver's
     flap moved and what to change; the history graphs draw both solvers; the flap animation has frames and plays
  G7 one solver switched off: the run is NOT shown as verified (one solver), though it matches the published values
  G8 Stop during a run: the run ends as stopped, its solver processes are gone
  G9 Run All with the tab (quiet): a row, no pop-ups
  G10 the results report (HTML) and the CSV export are written
    python tests/gui_smoke_flutter.py            (--panels: G1-G4 only, no solver runs)
"""
import csv
import os
import sys
import time

if os.environ.get("QT_QPA_PLATFORM") == "offscreen":                                  # (boxes instead of letters else)
    os.environ.setdefault("QT_QPA_FONTDIR", os.path.join(os.environ.get("WINDIR", "C:/Windows"), "Fonts"))
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_flutter")


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.No)
    sys.excepthook = lambda t, v, tb: crashes.append(f"{t.__name__}: {v}")
    from solverstudio.gui import main as gm
    from solverstudio.gui.param_ws import SolversPanel, ParamPanel
    from solverstudio.gui.flutter_ws import FlutterWorkspace
    from solverstudio.modules.structural import flutter as FL
    os.makedirs(OUT, exist_ok=True)
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(cond, tmax):
        t0 = time.time()
        while time.time() - t0 < tmax:
            app.processEvents()
            if cond():
                return True
            time.sleep(0.05)
        return cond()

    def tree_texts(ws):
        root = ws.tree.topLevelItem(0)
        return [root.child(i).text(0) for i in range(root.childCount())]

    def run(ws, tmax=3600):
        ws.out = None
        ws.outcome = None
        ws.run()
        return pump(lambda: ws._job is None and (ws.out is not None or ws.outcome is not None), tmax)

    w = gm.MainWindow()
    w.resize(1400, 900)
    w.show()
    app.processEvents()
    # ---- G1
    cat = [c for c in gm.CATALOG if c[1] == "flutter"]
    ws = w._new_param("flutter")
    app.processEvents()
    texts = tree_texts(ws)
    want = ["Channel", "Cylinder", "Flap", "Fluid", "Flap material", "Analysis", "Mesh", "Solvers", "Results"]
    check("G1 New Study > Fluid Flow > Flutter opens the study with its tree",
          cat and cat[0][0] == "Fluid Flow" and isinstance(ws, FlutterWorkspace) and
          [t.split(":")[0].split(" (")[0] for t in texts] == want, " | ".join(texts))
    ws.workdir = os.path.join(OUT, "study")
    # ---- G2
    good = True
    seen = []
    same = dict(L=2.5, H=0.41, cx=0.2, cy=0.2, r=0.05, flap_l=0.35, flap_h=0.02, rho_f=1e3, nu_f=1e-3, nu_s=0.4,
                ramp=2.0)
    table = {"FSI1": dict(same, U=0.2, rho_s=1e3, E_s=1.4e6), "FSI2": dict(same, U=1.0, rho_s=1e4, E_s=1.4e6),
             "FSI3": dict(same, U=2.0, rho_s=1e3, E_s=5.6e6)}
    for case, want in table.items():
        ws.example_actions[case].trigger()
        app.processEvents()
        off = [k for k, v in want.items() if abs(ws.p[k] / v - 1) > 1e-9]
        good &= not off and ws.p["kind"] == ("steady" if case == "FSI1" else "transient")
        seen.append(f"{case} ({ws.p['kind']}): {len(want)} values, " + (f"WRONG {off}" if off else "all as published"))
    check("G2 File > Examples loads FSI1 / FSI2 / FSI3", good, "; ".join(seen))
    # ---- G3
    good, notes = True, []
    for g in ws.spec.groups:
        ws.edit_group(g)
        app.processEvents()
        pan = ws.panel
        good &= isinstance(pan, ParamPanel)
        if g.key == "flap":
            pan.w["flap_l"].setValue(0.30)
        try:
            pan.apply()
            ws._panel_done(True)
        except ValueError as e:
            good = False
            notes.append(f"{g.key}: {e}")
        app.processEvents()
    good &= abs(ws.p["flap_l"] - 0.30) < 1e-12 and any("0.3 x" in t for t in tree_texts(ws))
    ws.edit_group(ws.spec.group("flap"))
    app.processEvents()
    ws.panel.w["flap_h"].setValue(0.2)
    refused = False
    try:
        ws.panel.apply()
    except ValueError as e:
        refused = "thinner" in str(e)
        notes.append(str(e)[:80])
    ws.close_panel()
    good &= refused and abs(ws.p["flap_h"] - 0.02) < 1e-12
    ws.edit_group(ws.spec.group("fluid"))
    app.processEvents()
    ws.panel.w["U"].setValue(12.5)
    try:
        ws.panel.apply()
        good = False
    except ValueError as e:
        good &= "too fast" in str(e) and "Reynolds number" in str(e)
        notes.append(str(e))
        app.processEvents()
        ws.panel.msg.setText(str(e))
        ws.panel.grab().save(os.path.join(OUT, "g3_fluid_refused.png"))
    ws.close_panel()
    good &= ws.p["U"] < 12
    check("G3 every panel opens and applies; a thick flap and a turbulent flow are refused", good, "; ".join(notes))
    for g in ("channel", "analysis"):                                          # (what they say about the study's limits)
        ws.edit_group(ws.spec.group(g))
        app.processEvents()
        ws.panel.grab().save(os.path.join(OUT, f"g3_{g}.png"))
        ws.close_panel()
    # ---- G4
    ws.show_panel(SolversPanel(ws))
    app.processEvents()
    names = list(ws.panel.boxes)
    descr = dict(ws.spec.solver_list())
    check("G4 the Solvers panel lists FEniCSx and Elmer", names == ["FEniCSx", "Elmer"] and
          "monolithic" in descr["FEniCSx"] and "partitioned" in descr["Elmer"], " | ".join(names))
    ws.panel.done.emit(False)
    app.processEvents()
    if "--panels" in sys.argv:
        print("\nALL PASS" if ok and not crashes else f"\nSOME FAILED {crashes}")
        return 0 if ok and not crashes else 1
    # ---- G5 FSI1 steady, coarse
    ws.example_actions["FSI1"].trigger()
    ws.p["level"] = 1
    ws._changed()
    t0 = time.time()
    done = run(ws, 3600)
    out = ws.out or {}
    rows = out.get("rows") or []
    check("G5 FSI1 on a coarse mesh: both solvers, VERIFIED", done and out.get("status") == "verified" and
          out.get("names") == ["FEniCSx", "Elmer"] and len(rows) >= 4 and all(r[4] is not None for r in rows[:4]),
          f"{out.get('status')}, {out.get('names')}, {time.time() - t0:.0f} s; " +
          "; ".join(f"{r[0]}: {r[1]} ref {r[4]}" for r in rows[:4]))
    ws.show_results()
    app.processEvents()
    rp = ws.results_panel
    ban = rp.ban.text() if rp is not None else ""
    check("G5 the banner says VERIFIED and the table has a column per solver", "VERIFIED" in ban and
          "UNVERIFIED" not in ban and rp is not None and rp.tbl.columnCount() >= 4, ban[:140])
    if rp is not None:
        w.grab().save(os.path.join(OUT, "g5_fsi1.png"))
        with open(rp.export_csv(os.path.join(OUT, "fsi1.csv")), encoding="utf-8-sig", newline="") as fh:
            got = {r[0]: r[1:3] for r in csv.reader(fh) if len(r) == 6}
        back = [abs(float(a) / b - 1) for lab, vals, *_x in rows[:4] for a, b in zip(got.get(lab, ()), vals)]
        check("G5 the CSV holds the values of the table", len(back) == 8 and max(back) < 1e-6,
              f"{len(back)} values read back, largest difference {max(back or [1]) * 100:.1e} %")
    said = " | ".join(out.get("notes", []))
    check("G5 the page says that a steady run cannot show flutter", "cannot show flutter" in said, said)
    ws.close_results()
    # ---- G6 a short run over time
    ws.example_actions["FSI2"].trigger()
    ws.p.update(level=1, t_end=0.3, dt=0.01)
    ws._changed()
    t0 = time.time()
    done = run(ws, 3600)
    out = ws.out or {}
    rp = None
    if done and ws.out is not None:
        ws.show_results()
        app.processEvents()
        rp = ws.results_panel
    nframes = 0
    played = False
    graphs_ok = False
    if rp is not None:
        views = rp.views
        if views:
            rp.view.setCurrentIndex(0)
            nframes = views[0].frames
            k0 = rp.frame.value()
            rp.play.setChecked(True)
            pump(lambda: rp.frame.value() != k0, 5)
            played = rp.frame.value() != k0
            rp.play.setChecked(False)
        try:
            for i in range(rp.graph.count()):
                rp.graph.setCurrentIndex(i)
                app.processEvents()
            ax = rp.fig.axes[0] if rp.fig.axes else None
            graphs_ok = rp.graph.count() >= 4 and ax is not None and len(ax.lines) >= 2
        except Exception as e:  # noqa: BLE001
            notes.append(str(e))
        w.grab().save(os.path.join(OUT, "g6_short.png"))
    said = " ".join(out.get("notes", []))
    check("G6 a short run over time: NOT FINISHED and why, both histories, the flap animates",
          done and out.get("status") == "unfinished" and "NOT FINISHED" in (out.get("headline") or "") and
          "full swing" in said and "End time" in said and graphs_ok and nframes > 1 and played,
          f"{out.get('status')}, frames {nframes}, played {played}, graphs {graphs_ok}, {time.time() - t0:.0f} s; "
          f"{said}")
    report_ok = csv_ok = False
    if rp is not None:
        rpath = rp.export_report(os.path.join(OUT, "report.html"))
        cpath = rp.export_csv(os.path.join(OUT, "values.csv"))
        report_ok = bool(rpath) and os.path.getsize(rpath) > 1000
        csv_ok = bool(cpath) and os.path.getsize(cpath) > 200
        ws.close_results()
    # ---- G7 one solver
    ws.disabled = {"Elmer"}
    ws._tree()
    ws.example_actions["FSI1"].trigger()
    ws.p["level"] = 1
    ws._changed()
    done = run(ws, 3600)
    out = ws.out or {}
    check("G7 one solver alone: never shown as verified, though it matches the published values",
          done and out.get("names") == ["FEniCSx"] and out.get("status") == "single" and
          any("matches the published" in n for n in out.get("notes", [])), f"{out.get('status')}: {out.get('notes')}")
    ws.disabled = set()
    ws._tree()
    # ---- G8 stop
    ws.example_actions["FSI2"].trigger()
    ws.p.update(level=1, t_end=5.0, dt=0.01)
    ws._changed()
    ws.out = None
    ws.outcome = None
    ws.run()
    pump(lambda: False, 25)
    import psutil
    me = psutil.Process()
    kids_before = [c.pid for c in me.children(recursive=True)]
    ws.stop_run()
    stopped = pump(lambda: ws._job is None, 120)
    time.sleep(2)
    alive = [pid for pid in kids_before if psutil.pid_exists(pid)]
    check("G8 Stop ends the run and its solver processes", stopped and (ws.outcome or ("",))[0] == "stopped"
          and not alive, f"outcome {ws.outcome}, children before {len(kids_before)}, alive after {alive}")
    # ---- G9 Run All (quiet)
    ws.example_actions["FSI1"].trigger()
    ws.p["level"] = 1
    ws._changed()
    msgs.clear()
    w.run_all(show_summary=False)
    pump(lambda: w._queue is None, 3600)
    row = next((r for r in w.queue_rows if r[0] == w.tabs.tabText(w.tabs.indexOf(ws))), None)
    check("G9 Run All: a row for the tab, no pop-ups", row is not None and row[1] in ("VERIFIED",) and not msgs,
          f"{row[1] if row else None}; pop-ups {msgs[:2]}")
    check("G10 the report (HTML) and the values (CSV) are written", report_ok and csv_ok, f"{report_ok}, {csv_ok}")
    check("no unhandled exception", not crashes, "; ".join(crashes[:3]))
    print("\nALL PASS" if ok else "\nSOME FAILED", flush=True)
    w.close()
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
