"""GUI smoke: the antenna study's types (close-out B8, user 2026-12-10: "antennas dipoles only"), through the real
main window.
  T1 the Antenna item's panel: choosing each type shows only that type's values (dipole: length + wire radius;
     monopole: height + wire radius; small loop: diameter + wire radius; Yagi-Uda: the published design), the note
     follows the type, OK keeps it, the tree shows it and the 3-D model is redrawn (a different set of shapes)
  T2 the Frequency item shows the sweep, or for a Yagi the design frequency only
  T3 a small loop, a monopole and a Yagi run in the background with the verdict VERIFIED; every 3-D plot and
     graph draws; CSV and report export
    python tests/gui_smoke_antenna_types.py [loop monopole yagi]     (default: all three runs)
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QTreeWidgetItemIterator  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "_out", "gui_antenna_types")
os.makedirs(OUT, exist_ok=True)
SHOWN = {"dipole": {"kind", "L_m", "radius_mm"}, "monopole": {"kind", "h_m", "radius_mm"},
         "loop": {"kind", "loop_d_mm", "loop_wire_mm"}, "yagi": {"kind", "design"}}


def items(tree):
    out = []
    it = QTreeWidgetItemIterator(tree)
    while it.value():
        out.append(it.value())
        it += 1
    return out


def main(runs):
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

    def shape_names(v):
        return sorted(str(n) for n, a in v.renderer.actors.items() if hasattr(a, "GetMapper") and a.GetMapper() is not None
                      and not str(n).startswith(("sec_cap", "probes")))

    def group_item(ws, key):
        return next(i for i in items(ws.tree) if i.data(0, Qt.UserRole) == ("group", key))

    w = gm.MainWindow()
    w.resize(1500, 950)
    w.show()
    pump(0.5)
    ws = w._new_param("antenna")
    pump(0.8)
    v = ws.viewer
    before = shape_names(v)
    # ---- T1 / T2 each type in the panels
    for kind in ("monopole", "loop", "yagi", "dipole"):
        ws._edit_item(group_item(ws, "antenna"))
        pump(0.3)
        pan = ws.panel
        combo = pan.w["kind"]
        note0 = pan._note.text() if pan._note is not None else ""
        combo.setCurrentIndex(combo.findData(kind))
        pump(0.4)
        shown = {k for k, wd in pan.w.items() if not wd.isHidden()}
        note1 = pan._note.text() if pan._note is not None else ""
        pan._ok()
        pump(0.5)
        after = shape_names(v)
        txt = group_item(ws, "antenna").text(0)
        check(f"[{kind}] T1 panel shows only this type's values; note follows; OK keeps; tree; model redrawn",
              shown == SHOWN[kind] and ws.p["kind"] == kind and ws.panel is None and
              ws.spec.group("antenna").summary(ws.p) in txt and after != before and (note1 != note0 or kind == "dipole"),
              f"shown {sorted(shown)}; tree '{txt}'; shapes {len(before)} -> {len(after)}")
        before = after
        ws._edit_item(group_item(ws, "sweep"))
        pump(0.3)
        shown = {k for k, wd in ws.panel.w.items() if not wd.isHidden()}
        want = {"f0_MHz"} if kind == "yagi" else {"f_start_MHz", "f_end_MHz"}
        ws.panel.done.emit(False)
        pump(0.2)
        check(f"[{kind}] T2 frequency item", shown == want, f"shown {sorted(shown)}")
        w.grab().save(os.path.join(OUT, f"{kind}_model.png"))
    # ---- T3 runs
    for kind in runs:
        ws.p = ws.spec.defaults()
        ws.p["kind"] = kind
        ws._changed()
        pump(0.5)
        iss = ws.issues()
        if iss:
            check(f"[{kind}] T3 ready to run", False, "; ".join(iss))
            continue
        t0 = time.time()
        ws.run()
        responsive = []
        while ws._job is not None and time.time() - t0 < 7200:
            t1 = time.time()
            pump(0.25)
            responsive.append(time.time() - t1)
        st = ws.out.get("status") if ws.out else ("error: " + str(ws.outcome))
        check(f"[{kind}] T3a run in the background: verdict", st == "verified" and ws.results_panel is not None and
              max(responsive or [0]) < 2.0, f"{st}, {time.time() - t0:.0f} s, longest UI pause "
                                            f"{max(responsive or [0]):.2f} s; {ws.outcome}")
        rp = ws.results_panel
        if rp is None:
            continue
        bad, gbad = [], []
        for i in range(rp.view.count()):
            rp.view.setCurrentIndex(i)
            pump(0.3)
            if not shape_names(v):
                bad.append(rp.view.itemText(i))
            w.grab().save(os.path.join(OUT, f"{kind}_view{i + 1}.png"))
        for i in range(rp.graph.count()):
            rp.graph.setCurrentIndex(i)
            pump(0.3)
            axs = rp.fig.axes
            if not axs or not (axs[0].lines or axs[0].patches or axs[0].collections):
                gbad.append(rp.graph.itemText(i))
            rp.fig.savefig(os.path.join(OUT, f"{kind}_graph{i + 1}.png"))
        csvp = rp.export_csv(os.path.join(OUT, f"{kind}.csv"))
        rep = rp.export_report(os.path.join(OUT, f"{kind}_report.html"))
        check(f"[{kind}] T3b results: table, every 3-D plot and graph draws, CSV and report",
              rp.tbl.rowCount() >= 1 and not bad and not gbad and os.path.getsize(csvp) > 50 and
              os.path.getsize(rep) > 500,
              f"{rp.tbl.rowCount()} rows, {rp.view.count()} 3-D plots, {rp.graph.count()} graphs; empty: {bad} {gbad}")
        ws.close_results()
        pump(0.3)
    w.close_tab(w.tabs.indexOf(ws))
    pump(0.5)
    warn = [m for m in msgs if m[0] in ("warning", "critical")]
    check("no warnings", not warn, str(warn)[:400])
    check("no crashes", not crashes, str(crashes)[:600])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main([a for a in sys.argv[1:] if a in ("loop", "monopole", "yagi")] or ["loop", "monopole", "yagi"])
