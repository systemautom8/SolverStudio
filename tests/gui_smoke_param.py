"""GUI smoke: every parametric study type has a CAD window (bug report 2026-12-10: "some simulation study options do
not even have a cad window such as magnetics, combustion, and optics").

For each type (rotor, combustion, battery, mechanism, optimisation, optics, magnetics, antenna, radiation, free
surface), through the real main window:
  P1 the New Study path opens a tab whose 3-D view shows the model (solids with real extent)
  P2 the feature tree lists the model's items; double-clicking one opens its property panel; changing a value
     redraws the model live (its size changes); OK keeps the value and the tree shows it; Cancel restores
  P3 the Section View cuts the model and fills the cut faces
  P4 Run (in the background - the window keeps responding) gives the verdict expected for the default values, a
     results table, every 3-D plot draws (animated ones at several frames), every graph draws, CSV and report export
  P5 closing the tab works
Battery (B7, 2026-12-14), after P4:
  P6 the value table has a column per solver - PyBaMM DFN, BattMo, PyBaMM SPMe (reference only) - with values in each,
     the voltage-curve row (largest difference from PyBaMM DFN, within 10 mV), the banner VERIFIED and naming SPMe as
     reference only, the voltage-difference graph draws both curves' difference with the tolerance band
  P7 with BattMo hidden (SOLVERSTUDIO_NO_NATIVE=1: as on a PC without the solver pack) the study still runs: verdict
     NOT CROSS-CHECKED (single), the banner says BattMo is not installed, the ready text said so before the run
    python tests/gui_smoke_param.py [key ...]        (default: all; ALL=0 skips the WSL-heavy ones)
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QTreeWidgetItemIterator  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "_out", "gui_param")
os.makedirs(OUT, exist_ok=True)
# key -> (group to edit, value key, new value, verdicts accepted for the defaults, run timeout s,
#         an invalid entry (group, key, value) that OK must refuse, values set before the run)
CASES = {
    "rotor": ("shaft", "d_mm", 30.0, ("verified",), 300, ("disk", "disk_kg", 5.0), {}),
    "combustion": ("mixture", "phi", 0.9, ("verified",), 600, None, {}),      # Cantera + NASA CEA since 2026-12-10
    # PyBaMM DFN + BattMo.jl since 2026-12-14 (B7); without BattMo in the solver pack: PyBaMM alone, not cross-checked
    "battery": ("discharge", "C_rate", 0.5, ("verified",), 900, None, {}),
    "multibody": ("release", "theta0_deg", 30.0, ("verified",), 600, None, {}),
    "optimise": ("space", "hmax", 100.0, ("verified",), 600, ("space", "bmin", 80.0), {}),
    "optics": ("system", "epd", 8.0, ("verified",), 300, None, {}),
    "magnetics": ("coil", "r2_mm", 35.0, ("verified",), 1800, ("coil", "r2_mm", 10.0), {}),
    "radiation": ("shield", "thickness_cm", 4.0, ("verified",), 3600, None, {"particles": 200000}),
    "rf_wall": ("wall", "thickness_cm", 10.0, ("verified",), 1800, None, {}),
    "corrosion": ("metal", "thickness_mm", 8.0, ("standard",), 120, None, {}),
    "antenna": ("antenna", "radius_mm", 8.0, ("verified",), 7200, ("sweep", "f_end_MHz", 100.0), {}),
    "sph": ("water", "block_h", 1.5, ("verified",), 7200, ("water", "block_w", 5.0),
            {"dx": 0.05, "tf": 0.8, "out_dt": 0.02}),
    "magnet": ("magnet", "d_mm", 12.0, ("verified",), 900, None, {}),
}
HEAVY = {"magnetics", "radiation", "antenna", "sph", "rf_wall"}


def main(keys):
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    sys.excepthook = lambda t, v, tb: crashes.append(f"{t.__name__}: {v}")
    from solverstudio.gui import main as gm
    from solverstudio.gui.param_ws import ParamPanel
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(sec):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.02)

    def solids(v):
        """Actors of the model (mesh actors with real extent)."""
        out = {}
        for n, a in v.renderer.actors.items():
            if str(n).startswith(("sec_cap", "probes")) or not hasattr(a, "GetMapper") or a.GetMapper() is None:
                continue
            b = np.asarray(a.GetBounds(), float).reshape(3, 2)
            if np.all(np.isfinite(b)) and np.ptp(b, axis=1).max() > 0:
                out[n] = b
        return out

    def extent(v):
        bs = list(solids(v).values())
        if not bs:
            return 0.0
        b = np.stack(bs)
        return float(np.linalg.norm(b[:, :, 1].max(0) - b[:, :, 0].min(0)))

    w = gm.MainWindow()
    w.resize(1500, 950)
    w.show()
    pump(0.5)
    from solverstudio.modules.systems import battmo_jl
    battmo = battmo_jl.available()
    for key in keys:
        grp, vk, newv, verdicts, tmax, bad, before_run = CASES[key]
        if key == "battery" and not battmo:
            print("[battery] BattMo is not installed: PyBaMM alone, the verdict must be 'not cross-checked'")
            verdicts = ("single",)
        msgs.clear()
        n0 = w.tabs.count()
        ws = w._new_param(key)
        pump(0.8)
        v = ws.viewer
        e0 = extent(v)
        check(f"[{key}] P1 tab with a 3-D model", w.tabs.count() >= 1 and w.tabs.currentWidget() is ws and e0 > 0
              and len(solids(v)) >= 1, f"{len(solids(v))} shapes, model size {e0:.4g} mm")
        w.grab().save(os.path.join(OUT, f"{key}_1_model.png"))
        # ---- P2 the tree and a property panel
        items = []
        it = QTreeWidgetItemIterator(ws.tree)
        while it.value():
            items.append(it.value())
            it += 1
        gitem = next((i for i in items if i.data(0, Qt.UserRole) == ("group", grp)), None)
        check(f"[{key}] P2a tree: one item per part of the model, plus solvers and results",
              gitem is not None and len(items) >= len(ws.spec.groups) + 3, f"{len(items)} items")
        ws._edit_item(gitem)
        pump(0.3)
        pan = ws.panel
        good = isinstance(pan, ParamPanel) and vk in pan.w
        if good:
            old = ws.p[vk]
            b0 = solids(v)
            pan.w[vk].setValue(newv)
            pump(0.4)
            e1 = extent(v)
            b1 = solids(v)
            moved = any(n in b0 and np.abs(b1[n] - b0[n]).max() > 1e-6 for n in b1)
            pan._ok()
            pump(0.4)
            kept = abs(ws.p[vk] - newv) < 1e-9 and ws.panel is None
            txt = gitem = next((i for i in _items(ws.tree) if i.data(0, Qt.UserRole) == ("group", grp)), None)
            shown = txt is not None and ws.spec.group(grp).summary(ws.p) in txt.text(0)
            ws._edit_item(txt)
            pump(0.2)
            ws.panel.w[vk].setValue(old)
            pump(0.2)
            ws.panel.done.emit(False)                       # Cancel
            pump(0.3)
            restored = abs(ws.p[vk] - newv) < 1e-9
            ws.p[vk] = old
            ws._changed()
            pump(0.3)
            # the edited value redraws the model at once (combustion: equivalence ratio, battery: C-rate - no shape)
            check(f"[{key}] P2b panel: live preview, OK keeps, tree shows it, Cancel restores",
                  kept and shown and restored and (moved or key in ("combustion", "battery")),
                  f"model size {e0:.4g} -> {e1:.4g} during the edit, a shape moved: {moved}; kept {kept}, "
                  f"tree {shown}, cancel {restored}")
        else:
            check(f"[{key}] P2b panel", False, f"panel {type(pan).__name__}")
            if pan is not None:
                pan.done.emit(False)
        # ---- P2c a value the model cannot have is refused by OK, and the old value stays
        if bad is not None:
            bg, bk, bv = bad
            if bk == "disk_kg":                         # a disk smaller than the shaft
                ws.p["disk_d_mm"] = 10.0
            ws._edit_item(next(i for i in _items(ws.tree) if i.data(0, Qt.UserRole) == ("group", bg)))
            pump(0.2)
            keep = ws.p[bk]
            n_warn = sum(1 for m in msgs if m[0] == "warning")
            ws.panel.w[bk].setValue(bv)
            pump(0.2)
            ws.panel._ok()
            pump(0.2)
            refused = ws.panel is not None and ws.p[bk] == keep and sum(1 for m in msgs if m[0] == "warning") == n_warn + 1
            if ws.panel is not None:
                ws.panel.done.emit(False)
            pump(0.2)
            ws.p = ws.spec.defaults()
            ws._changed()
            msgs[:] = [m for m in msgs if m[0] != "warning"]
            check(f"[{key}] P2c an impossible value is refused by OK, the old value stays", refused,
                  f"{bk} = {bv}")
        # ---- P3 section
        v.set_section(on=True, axis=0, frac=0.5, auto_side=True)
        pump(0.4)
        caps = [n for n in v.renderer.actors if str(n).startswith("sec_cap") and not str(n).startswith("sec_cap_e")]
        clipped = [n for n, a in v.renderer.actors.items() if hasattr(a, "GetMapper") and a.GetMapper() is not None
                   and a.GetMapper().GetClippingPlanes() is not None and a.GetMapper().GetClippingPlanes().GetNumberOfItems()]
        check(f"[{key}] P3 section view cuts the model and fills its cut faces", caps and clipped,
              f"{len(clipped)} shapes cut, {len(caps)} cut faces {v.cap_error}")
        w.grab().save(os.path.join(OUT, f"{key}_2_section.png"))
        v.set_section(on=False)
        # ---- P4 run
        if key in HEAVY and os.environ.get("ALL", "1") == "0":
            print(f"[{key}] run skipped (ALL=0)")
        else:
            ws.p.update(before_run)
            ws._changed()
            iss = ws.issues()
            if iss:
                check(f"[{key}] P4 ready to run", False, "; ".join(iss))
            else:
                t0 = time.time()
                ws.run()
                responsive = []
                while ws._job is not None and time.time() - t0 < tmax:
                    t1 = time.time()
                    pump(0.25)
                    responsive.append(time.time() - t1)
                st = ws.out.get("status") if ws.out else ("error: " + str(ws.outcome))
                check(f"[{key}] P4a run in the background: verdict for the defaults", st in verdicts and
                      ws.results_panel is not None and max(responsive or [0]) < 2.0,
                      f"{st}, {time.time() - t0:.0f} s, longest UI pause {max(responsive or [0]):.2f} s; "
                      f"{ws.outcome}")
                rp = ws.results_panel
                if rp is not None:
                    rows = rp.tbl.rowCount()
                    bad = []
                    for i in range(rp.view.count()):
                        rp.view.setCurrentIndex(i)
                        pump(0.2)
                        vw = rp.current_view()
                        fr = [0, vw.frames // 2, vw.frames - 1] if vw.frames > 1 else [None]
                        for f in fr:
                            if f is not None:
                                rp.frame.setValue(f)
                                pump(0.15)
                            if extent(v) <= 0:
                                bad.append((rp.view.itemText(i), f))
                        w.grab().save(os.path.join(OUT, f"{key}_3_view{i + 1}.png"))
                    gbad = []
                    for i in range(rp.graph.count()):
                        rp.graph.setCurrentIndex(i)
                        pump(0.2)
                        axs = rp.fig.axes
                        if not axs or not (axs[0].lines or axs[0].patches or axs[0].collections):
                            gbad.append(rp.graph.itemText(i))
                    csvp = rp.export_csv(os.path.join(OUT, f"{key}.csv"))
                    rep = rp.export_report(os.path.join(OUT, f"{key}_report.html"))
                    check(f"[{key}] P4b results: table, every 3-D plot and graph draws, CSV and report",
                          rows >= 1 and not bad and not gbad and os.path.getsize(csvp) > 50 and
                          os.path.getsize(rep) > 500,
                          f"{rows} rows, {rp.view.count()} 3-D plots, {rp.graph.count()} graphs; empty: {bad} {gbad}")
                    # video of every view that has frames (2026-12-21: no video export outside structural)
                    vids = []
                    for i in range(rp.view.count()):
                        rp.view.setCurrentIndex(i)
                        vw = rp.current_view()
                        if vw is not None and vw.frames > 1:
                            out = rp.export_video(os.path.join(OUT, f"{key}_{i}.mp4"))
                            vids.append(out is not None and os.path.getsize(out) > 2000)
                    play_ok = True
                    if rp.frame_w.isVisible():
                        rp.play.setChecked(True)
                        play_ok = rp.play.toolTip() == "Pause"
                        rp.play.setChecked(False)
                        play_ok &= rp.play.toolTip() == "Play"
                    check(f"[{key}] P4c video of every animated view; Play shows Pause while it plays", all(vids) and play_ok,
                          f"{len(vids)} video(s) {vids}, play button {play_ok}")
                    if key == "battery" and battmo:
                        battery_results(ws, rp, check, pump, w)
                    ws.close_results()
            if key == "battery":
                battery_without_battmo(ws, check, pump, w, tmax)
        # ---- P5 close
        w.close_tab(w.tabs.indexOf(ws))
        pump(0.5)
        check(f"[{key}] P5 tab closes", w.tabs.indexOf(ws) < 0)
        warn = [m for m in msgs if m[0] in ("warning", "critical")]
        check(f"[{key}] no warnings", not warn, str(warn)[:400])
    check("no crashes", not crashes, str(crashes)[:600])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


def battery_results(ws, rp, check, pump, w):
    """P6: the battery's results with BattMo - a column per solver, the voltage-curve row, the banner, the graph."""
    heads = [rp.tbl.horizontalHeaderItem(j).text() for j in range(rp.tbl.columnCount())]
    labels = [rp.tbl.item(i, 0).text() for i in range(rp.tbl.rowCount())]
    cap = labels.index(next(l for l in labels if l.startswith("Delivered capacity")))
    cols = {h: j for j, h in enumerate(heads)}
    need = ("PyBaMM DFN", "BattMo")
    vals = {h: rp.tbl.item(cap, cols[h]).text() if h in cols and rp.tbl.item(cap, cols[h]) else "" for h in need}
    spme = next((h for h in heads if h.startswith("PyBaMM SPMe")), "")
    curve = next((i for i, l in enumerate(labels) if l.startswith("Largest voltage difference")), None)
    dcol = heads.index("Diff. / tol.")
    ctext = rp.tbl.item(curve, dcol).text() if curve is not None and rp.tbl.item(curve, dcol) else ""
    check("[battery] P6a value table: a column per solver (PyBaMM DFN, BattMo, SPMe for reference) with values, "
          "the voltage-curve row against its 10 mV tolerance",
          all(vals[h] not in ("", "-") for h in need) and "reference" in spme and curve is not None
          and ctext.endswith("/ 10"), f"columns {heads}; capacity {vals}; curve row '{ctext}'")
    ban = rp.ban.text()
    check("[battery] P6b banner VERIFIED, SPMe named reference only", "VERIFIED" in ban and "reference" in ban,
          ban[:300])
    gi = next((i for i in range(rp.graph.count()) if rp.graph.itemText(i).startswith("Voltage difference")), None)
    good = False
    txt = "no voltage-difference graph"
    if gi is not None:
        rp.graph.setCurrentIndex(gi)
        pump(0.3)
        ax = rp.fig.axes[0] if rp.fig.axes else None
        lines = [ln for ln in (ax.lines if ax else []) if ln.get_label().endswith("PyBaMM DFN")]
        good = ax is not None and len(lines) >= 1 and len(ax.patches) + len(ax.collections) >= 1
        txt = f"{len(lines)} difference curves, title '{ax.get_title() if ax else ''}'"
        w.grab().save(os.path.join(OUT, "battery_4_difference.png"))
    check("[battery] P6c graph: the voltage difference between the solvers, with the tolerance band", good, txt)


def battery_without_battmo(ws, check, pump, w, tmax):
    """P7: BattMo hidden (as on a PC without the solver pack) - the study runs on PyBaMM alone, not cross-checked, and
    says why."""
    from solverstudio.core import native
    from solverstudio.modules.systems import battmo_jl
    old = os.environ.get("SOLVERSTUDIO_NO_NATIVE")
    os.environ["SOLVERSTUDIO_NO_NATIVE"] = "1"
    native.refresh()
    try:
        ready = ws.spec.ready_text()
        check("[battery] P7a without BattMo the ready text says so before the run",
              not battmo_jl.available() and "not installed" in ready and "not cross-checked" in ready, ready[-160:])
        t0 = time.time()
        ws.run()
        while ws._job is not None and time.time() - t0 < tmax:
            pump(0.25)
        st = ws.out.get("status") if ws.out else ("error: " + str(ws.outcome))
        rp = ws.results_panel
        ban = rp.ban.text() if rp is not None else ""
        check("[battery] P7b without BattMo: the study runs on PyBaMM, NOT CROSS-CHECKED, the banner says BattMo is "
              "not installed", st == "single" and "NOT CROSS-CHECKED" in ban and "BattMo" in ban and "not installed"
              in ban, f"{st}, {time.time() - t0:.0f} s: {ban[:260]}")
        w.grab().save(os.path.join(OUT, "battery_5_without_battmo.png"))
        ws.close_results()
    finally:
        if old is None:
            os.environ.pop("SOLVERSTUDIO_NO_NATIVE", None)
        else:
            os.environ["SOLVERSTUDIO_NO_NATIVE"] = old
        native.refresh()


def _items(tree):
    out = []
    it = QTreeWidgetItemIterator(tree)
    while it.value():
        out.append(it.value())
        it += 1
    return out


if __name__ == "__main__":
    ks = [a for a in sys.argv[1:] if a in CASES] or list(CASES)
    main(ks)
