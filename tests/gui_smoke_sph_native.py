"""GUI smoke: the Free-surface study on a PC without WSL (SOLVERSTUDIO_NO_WSL=1 is set here, so WSL is hidden even on
a PC that has it). Needs the Windows solver pack (SPlisHSPlasH).
  N1 a new Free-surface tab uses the Windows-native pair: SPlisHSPlasH + SolverStudio SPH switched on, DualSPHysics
     and PySPH switched off; the tree says so
  N2 the Solvers panel lists all four engines and says plainly which run without WSL
  N3 the study is ready to run (no missing engine)
  N4 Run: both native engines run, VERIFIED, two engines in the results, surge front within 5 % of each other; the
     amount of water stands in the table with its known answer; under the verdict stands what it does not cover (the
     splash after the wall, the height) and that there are no pressures and forces (2026-12-25)
  N5 only SolverStudio SPH switched on: runs alone and is NOT shown as verified (one solver)
  N6 only DualSPHysics switched on (WSL hidden): the pre-run check names what to install, Run does not start
  N7 Run All with the tab (quiet): VERIFIED row, no pop-ups
  N8 refused by name before the run: a column from wall to wall, and a spacing too coarse for the column
    python tests/gui_smoke_sph_native.py
"""
import os
import sys
import time

os.environ["SOLVERSTUDIO_NO_WSL"] = "1"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_sph_native")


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
    from solverstudio.gui.param_ws import ParamPanel, SolversPanel
    from solverstudio.modules.sph import core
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
        out = []
        root = ws.tree.topLevelItem(0)
        for i in range(root.childCount()):
            out.append(root.child(i).text(0))
        return out

    def run(ws, tmax=1800):
        ws.out = None
        ws.run()
        return pump(lambda: ws._job is None and ws.out is not None, tmax)

    w = gm.MainWindow()
    w.resize(1400, 900)
    w.show()
    app.processEvents()
    ws = w._new_param("sph")
    ws.workdir = os.path.join(OUT, "tank")
    ws.p.update(dx=0.05, tf=0.8, out_dt=0.02)
    app.processEvents()
    # ---- N1
    sol = next((t for t in tree_texts(ws) if t.startswith("Solvers:")), "")
    check("N1 a new tab uses the Windows-native pair", ws.disabled == set(core.WSL_ENGINES)
          and sol == f"Solvers: {core.SPLISH}, {core.OWN}", f"{sol}; off: {sorted(ws.disabled)}")
    # ---- N2
    ws.show_panel(SolversPanel(ws))
    app.processEvents()
    pan = ws.panel
    names = list(pan.boxes)
    descr = dict(ws.spec.solver_list())
    good = (names == list(core.ENGINES) and all(pan.boxes[n].isChecked() for n in core.NATIVE_ENGINES)
            and not any(pan.boxes[n].isChecked() for n in core.WSL_ENGINES)
            and all("Windows-native" in descr[n] and "no WSL" in descr[n] for n in core.NATIVE_ENGINES)
            and all("through WSL" in descr[n] for n in core.WSL_ENGINES))
    check("N2 the Solvers panel: four engines, which run without WSL said plainly", good,
          " | ".join(f"{n}: {'on' if pan.boxes[n].isChecked() else 'off'}" for n in names))
    pan.done.emit(False)
    app.processEvents()
    # ---- N3
    check("N3 ready to run without WSL", ws.issues() == [], str(ws.issues()))
    # ---- N8
    keep = dict(ws.p)
    said = []
    for change in ({"block_x0": 0.0, "block_w": ws.p["tank_l"]}, {"dx": ws.p["block_w"] / 3}):
        ws.p.update(change)
        said.append(" ".join(ws.issues()))
        ws.p.update(keep)
    check("N8 a column from wall to wall and too coarse a spacing are refused by name",
          "from wall to wall" in said[0] and "particle spacing" in said[1] and ws.issues() == [], " | ".join(said))
    for key in ("water", "particles", "time"):
        ws.show_panel(ParamPanel(ws, next(g for g in ws.spec.groups if g.key == key)))
        app.processEvents()
        w.grab().save(os.path.join(OUT, f"panel_{key}.png"))
        ws.panel.done.emit(False)
        app.processEvents()
    # ---- N4
    t0 = time.time()
    done = run(ws)
    out = ws.out or {}
    rows = out.get("rows") or []
    front = [r for r in rows if r[0].startswith("Surge front")]
    wall = [r for r in rows if r[0].startswith("Front reaches")]
    check("N4 both native engines ran and agree: VERIFIED", done and out.get("status") == "verified"
          and len(out.get("names") or []) == 2 and front and front[0][2] <= 0.05,
          f"{out.get('status')}, {out.get('names')}, front diff {front[0][2] * 100:.2f} %, wall arrival "
          f"{wall[0][1][0]:.4f} / {wall[0][1][1]:.4f} s, {time.time() - t0:.0f} s" if front and wall else str(out)[:300])
    ws.show_results()
    app.processEvents()
    rp = ws.results_panel
    ban = rp.ban.text() if rp is not None else ""
    check("N4 the banner shows VERIFIED", "VERIFIED" in ban and "UNVERIFIED" not in ban, ban[:120])
    known = {r[0]: r for r in rows}
    check("N4 the water in the table, with its known answer", all(
        k in known and known[k][4] is not None and known[k][2] <= known[k][3] for k in (core.WATER, core.LOST)),
        "; ".join(f"{k}: {known[k][1]}, known {known[k][4]}" for k in (core.WATER, core.LOST) if k in known))
    check("N4 what the verdict does not cover stands under it", "is shown but not checked" in ban
          and "no pressures and no forces" in ban, ban[120:700])
    w.grab().save(os.path.join(OUT, "n4_results.png")) if os.path.isdir(OUT) else None
    ws.close_results()
    # ---- N5
    ws.disabled = {core.SPLISH} | set(core.WSL_ENGINES)
    ws._tree()
    done = run(ws)
    out = ws.out or {}
    check("N5 one engine alone is not shown as verified", done and out.get("status") == "single"
          and out.get("names") == [core.plan(ws.disabled)[0] and "SolverStudio SPH (WCSPH)"],
          f"{out.get('status')}, {out.get('names')}")
    # ---- N6
    ws.disabled = set(core.ENGINES) - {"DualSPHysics"}
    ws._tree()
    iss = ws.issues()
    ws._quiet = True
    ws.out = None
    ws.run()
    app.processEvents()
    ws._quiet = False
    check("N6 only a WSL engine switched on: the check says what to install, no run",
          iss and "SPlisHSPlasH" in iss[0] and "WSL" in iss[0] and ws._job is None and ws.out is None, iss[0][:160] if iss else "")
    # ---- N7
    ws.disabled = set(core.WSL_ENGINES)
    ws._tree()
    msgs.clear()
    w.run_all(show_summary=False)
    pump(lambda: w._queue is None, 1800)
    row = next((r for r in w.queue_rows if r[0] == w.tabs.tabText(w.tabs.indexOf(ws))), None)
    check("N7 Run All: VERIFIED row, no pop-ups", row is not None and row[1] == "VERIFIED" and not msgs,
          f"{row[1] if row else None}: {row[2][:100] if row else ''}; pop-ups {msgs[:2]}")
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    main()
