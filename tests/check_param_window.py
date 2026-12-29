"""The window of the battery and design-optimisation studies: what it tells the user, what it refuses, what it saves.
The real main window and panels, off screen. The battery's solvers are replaced by quick stand-ins with the same output
(the window is tested here, the numbers in tests/bench_battery_ref.py); the optimisation runs for real.

B1 Discharge panel: it says that the cell is held at 25 degC and what real cells reached - with the temperatures of the
   measured data
B2 3C is refused with the reason and with what to enter: while it is typed, by OK, and by Run when it is in the study
B3 the result at 2C: VERIFIED, and under it what that covers, what real cells gave, the missing heat, the maker's
   current limit; the result of two solvers that differ says nothing about agreement
B4 the picture of the charge ends at the charge that is left; the line under the table says that there is no Mesh
   Convergence Check
B5 every line of the verdict and its warnings is readable in the column as it opens, without scrolling sideways (until
   2026-12-25 the end of every line was out of sight)
F1 the CSV holds the verdict, every note, the table's numbers and the graphs' curves, all as the study has them
F2 the report holds the same verdict, notes and numbers
F3 a study saved with a value this version refuses opens with that value and says so (until 2026-12-25 it came back
   with the program's own default values, without a word); Run refuses it
F4 a CSV or a report that cannot be written (open in Excel) is said in words (it ended in the crash report)
S1 Stop ends the run and the solver process it started, shows no result, and the next run works
O1 the optimisation panel refuses limits that no section keeps (naming the limit) and a section too thick for its
   length
O2 the default optimisation, for real: VERIFIED; what decides the size, what was not checked, what the Reference is,
   and that the picture is a formula
O3 the design-space graph draws every limit where the study's own formulas have it

    python tests/check_param_window.py [B F S O]      (default: all; pictures in tests/_out/param_window)
"""
import csv
import html
import os
import re
import sys
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ["SOLVERSTUDIO_SETTINGS"] = "SolverStudioTest"            # not the user's recent list
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "param_window")
fails, tests = [], 0


def check(name, good, text=""):
    global tests
    tests += 1
    if not good:
        fails.append(name.split()[0])
    print(f"{'PASS' if good else 'FAIL'}  {name}: {text}", flush=True)
    return bool(good)


# ------------------------------------------------------------------ stand-ins for the battery's solvers
STATE = {"q": (5.0, 5.001, 4.99), "dv": 0.0, "sleep": 0.0, "child": None}


def curve(p, q_end, dv):
    c = 5.0 * float(p["C_rate"])
    q = np.linspace(0.0, q_end, 400)
    v = 4.1 - 0.2 * p["C_rate"] / 2.0 - 1.0 * q / q_end - 0.4 * (q / q_end) ** 12 + dv
    v[-1] = p["V_cut"]
    e = float(np.sum(0.5 * (v[1:] + v[:-1]) * np.diff(q)))
    return {"capacity_Ah": q_end, "time_h": q_end / c, "energy_Wh": e, "V_avg": e / q_end,
            "_series": {"t_h": q / c, "V": v, "Q_Ah": q, "nominal_Ah": 5.0, "cell_Ah": 5.0995}}


def batt_dfn(p):
    if STATE["sleep"]:
        import subprocess
        from solverstudio.core import runctl
        code = f"import time; time.sleep({STATE['sleep']})"
        STATE["child"] = time.time()
        runctl.run([sys.executable, "-c", code], stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    return dict(curve(p, STATE["q"][0], 0.0), name="PyBaMM DFN")


def batt_battmo(p):
    return dict(curve(p, STATE["q"][1], STATE["dv"]), name="BattMo")


def batt_spme(p):
    return dict(curve(p, STATE["q"][2], 0.004), name="PyBaMM SPMe")


batt_spme.advisory = "a reduced model, shown for reference"


def letters(app):
    """Qt's offscreen platform finds no fonts on Windows: without this every letter in the pictures is a box, and the
    widths of the panels are not those the user sees."""
    from PySide6.QtGui import QFont, QFontDatabase
    for f in ("segoeui.ttf", "segoeuib.ttf", "seguisym.ttf"):
        QFontDatabase.addApplicationFont(os.path.join(os.environ.get("WINDIR", "C:/Windows"), "Fonts", f))
    app.setFont(QFont("Segoe UI", 9))


class Window:
    def __init__(self):
        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QApplication, QMessageBox
        QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
        self.app = QApplication(sys.argv[:1])
        self.no_3d = self.app.platformName() == "offscreen"         # (no OpenGL there: the 3-D view stays empty)
        if self.no_3d:
            letters(self.app)
        from impactstudio.gui.main import apply_light_theme
        apply_light_theme(self.app)
        self.msgs = []
        for fn in ("information", "warning", "critical"):
            setattr(QMessageBox, fn, staticmethod(
                lambda *a, _fn=fn, **k: (self.msgs.append(str(a[2] if len(a) > 2 else a)), QMessageBox.Ok)[1]))
        QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
        self.crashes = []
        sys.excepthook = lambda t, v, tb: self.crashes.append(f"{t.__name__}: {v}")
        from solverstudio.gui import main as gm
        self.w = gm.MainWindow()
        self.w.resize(1500, 950)
        self.w.show()
        self.pump(0.3)

    def pump(self, sec):
        t0 = time.time()
        while time.time() - t0 < sec:
            self.app.processEvents()
            time.sleep(0.01)

    def panel(self, ws, group):
        from PySide6.QtCore import Qt
        from PySide6.QtWidgets import QTreeWidgetItemIterator
        it = QTreeWidgetItemIterator(ws.tree)
        while it.value():
            if it.value().data(0, Qt.UserRole) == ("group", group):
                ws._edit_item(it.value())
                self.pump(0.3)
                return ws.panel
            it += 1
        raise LookupError(f"no item {group} in the tree")

    def run(self, ws, limit=300.0):
        ws.run()
        t0 = time.time()
        while ws._job is not None and time.time() - t0 < limit:
            self.pump(0.1)
        self.pump(0.2)
        return ws.results_panel

    def picture(self, name):
        self.pump(0.2)
        self.w.grab().save(os.path.join(OUT, name + ".png"))

    def close(self, ws):
        if ws.panel is not None:
            ws.panel.done.emit(False)
            self.pump(0.1)
        self.w.close_tab(self.w.tabs.indexOf(ws))
        self.pump(0.2)


def hidden_right(panel):
    """How many pixels of the panel lie outside its column, to the right."""
    from PySide6.QtWidgets import QScrollArea
    return max(a.horizontalScrollBar().maximum() for a in panel.findChildren(QScrollArea)
               if a.parentWidget() is panel)


def label_texts(widget):
    from PySide6.QtWidgets import QLabel
    return [x.text() for x in widget.findChildren(QLabel)]


# ------------------------------------------------------------------ B: the battery
def part_b(win):
    from solverstudio.modules.systems import domains as D
    ws = win.w._new_param("battery")
    win.pump(0.3)
    pan = win.panel(ws, "discharge")
    note = " ".join(label_texts(pan))
    # the temperatures of the note against the measured data
    import bench_battery_ref as R
    hot = {c: [R.sums(a)[2] for a in cells.values()] for c, cells in R.measured().items()}
    span = {c: (np.nanmin(t), np.nanmax(t)) for c, t in hot.items()}
    span["1.5C to 2C"] = (min(span[1.5][0], span[2.0][0]), max(span[1.5][1], span[2.0][1]))
    want = [(span[0.5], r"(\d+) to (\d+) °C at 0\.5C"), (span[1.0], r"(\d+) to (\d+) °C at 1C"),
            (span["1.5C to 2C"], r"(\d+) to (\d+) °C at 1\.5C to 2C")]
    got = [re.search(pat, note) for _s, pat in want]
    ok = all(m and abs(float(m[1]) - s[0]) <= 0.5 and abs(float(m[2]) - s[1]) <= 0.5 for m, (s, _p) in zip(got, want))
    check("B1 the Discharge panel says that heating is missing and what real cells reached",
          ok and "holds the cell at 25 °C" in note and "60 °C" in note,
          f"measured {[tuple(round(float(x), 1) for x in s) for s, _p in want]}, "
          f"panel {[m and m.groups() for m in got]}")
    pan.w["C_rate"].setValue(3.0)
    win.pump(0.3)
    live = pan.msg.text()
    win.picture("battery_3C_refused")
    win.msgs.clear()
    pan._ok()
    win.pump(0.2)
    kept = ws.p["C_rate"]
    by_ok = " ".join(win.msgs)
    if ws.panel is not None:
        ws.panel.done.emit(False)
        win.pump(0.2)
    ws.p["C_rate"] = 3.0
    win.msgs.clear()
    ws.run()
    started = ws._job is not None
    if started:
        ws.stop_run()
    win.pump(0.3)
    by_run = " ".join(win.msgs)
    good = [("3C is too fast" in t and "Enter 2C (10 A) or less" in t) for t in (live, by_ok, by_run)]
    check("B2 3C is refused while typed, by OK and by Run, with the reason", all(good) and kept == 1.0 and not started,
          f"{good}, value kept {kept:g}C, run started {started}; {live or by_run}")
    # ---- results at 2C with stand-ins
    old = D.DOMAINS["battery"]["solvers"]
    D.DOMAINS["battery"]["solvers"] = [batt_dfn, batt_battmo, batt_spme]
    try:
        ws.p["C_rate"] = 2.0
        ws._changed()
        rp = win.run(ws)
        ban = rp.ban.text() if rp is not None else ""
        need = ("VERIFIED", "not another cell or an aged one", "Real cells at this rate gave 4.83 to 4.87 Ah",
                "3 % more charge", "Heating is not calculated", "up to 58 °C", "10 A is more than the 7.3 A")
        miss = [t for t in need if t not in ban]
        check("B3 the result at 2C says what VERIFIED covers and what is missing", not miss, f"missing: {miss}")
        win.picture("battery_2C_result")
        off = hidden_right(rp)
        check("B5 the verdict and its warnings are readable without scrolling sideways", off == 0,
              f"{off} px of the panel outside its column of {rp.width()} px")
        i = next((i for i in range(rp.view.count()) if "charge" in rp.view.itemText(i)), None)
        rp.view.setCurrentIndex(i)
        win.pump(0.2)
        v = rp.current_view()
        text = v.frame_text(v.frames - 1)
        rp.frame.setValue(v.frames - 1)
        win.picture("battery_2C_charge")
        soc = [float(np.asarray(a.GetMapper().GetInput().GetPointData().GetArray("SOC").GetValue(0)))
               for a in ws.viewer.renderer.actors.values()
               if hasattr(a, "GetMapper") and a.GetMapper() is not None and a.GetMapper().GetInput() is not None
               and a.GetMapper().GetInput().GetPointData().GetArray("SOC") is not None]
        left = 100.0 * (1.0 - 5.0 / 5.0995)
        check("B4 the picture of the charge ends at the charge that is left",
              "2 % charge left" in text and bool(soc) and abs(soc[0] - left) < 0.01,
              f"{text}; colour value {soc[:1]}, exact {left:.2f} %")
        about = getattr(getattr(rp, "about", None), "text", lambda: "")()
        check("B4 the line under the table", "no Mesh Convergence Check" in about, about)
        # two solvers that differ: nothing about agreement
        STATE["q"] = (5.0, 4.8, 4.99)
        rp = win.run(ws)
        ban = rp.ban.text()
        check("B3 two solvers that differ", "UNVERIFIED" in ban and "confirm the calculation" not in ban
              and "Heating is not calculated" in ban, ban[:160])
        STATE["q"] = (5.0, 5.001, 4.99)
        ws.p["SOC0"] = 50.0
        ws._changed()
        rp = win.run(ws)
        check("B3 from 50 % charge: how far real cells may fall short",
              "Real cells gave up to 6 % less" in rp.ban.text(), rp.ban.text()[:400])
    finally:
        D.DOMAINS["battery"]["solvers"] = old
        STATE["q"] = (5.0, 5.001, 4.99)
    win.close(ws)


# ------------------------------------------------------------------ F: files
def part_f(win):
    from solverstudio.gui import projects
    from solverstudio.modules.systems import domains as D
    old = D.DOMAINS["battery"]["solvers"]
    D.DOMAINS["battery"]["solvers"] = [batt_dfn, batt_battmo, batt_spme]
    ws = win.w._new_param("battery")
    try:
        ws.p["C_rate"] = 2.0
        rp = win.run(ws)
        out = ws.out
        path = rp.export_csv(os.path.join(OUT, "battery.csv"))
        with open(path, newline="", encoding="utf-8-sig") as fh:
            rows = list(csv.reader(fh))
        verdict = next((r[1] for r in rows if r and r[0] == "Verdict"), "")
        notes = [r[1] for r in rows if r and r[0] == "Note"]
        head = next(i for i, r in enumerate(rows) if r and r[0] == "Result")
        bad = []
        for k, (lab, vals, sp, tol, ex) in enumerate(out["rows"]):
            r = rows[head + 1 + k]
            want = [None if v is None else float(v) for v in vals]
            got = [None if t == "" else float(t) for t in r[1:1 + len(vals)]]
            shown = [rp.tbl.item(k, 1 + j).text() for j in range(len(vals))]
            if r[0] != lab or any((a is None) != (b is None) or (a is not None and abs(a - b) > 1e-7 * abs(a))
                                  for a, b in zip(want, got)):
                bad.append((lab, want, got))
            if any(a is not None and abs(float(t) - a) > 5e-6 * abs(a) for a, t in zip(got, shown)):
                bad.append((lab, "table", shown, got))
        s = out["res"][0]["_series"]
        i = next((i for i, r in enumerate(rows) if r and r[0] == "Voltage vs discharged capacity: PyBaMM DFN"), None)
        curve_ok = False
        if i is not None:
            a = np.array([[float(x) for x in r] for r in rows[i + 2:i + 2 + len(s["Q_Ah"])]])
            curve_ok = a.shape == (len(s["Q_Ah"]), 2) and np.allclose(a[:, 0], s["Q_Ah"], rtol=1e-7, atol=1e-9) \
                and np.allclose(a[:, 1], s["V"], rtol=1e-7)
        said = out.get("notes", [])
        check("F1 the CSV holds the study's own numbers, its verdict and its notes",
              not bad and curve_ok and "VERIFIED" in verdict and len(said) >= 3 and all(n in notes for n in said),
              f"{len(out['rows'])} rows of {len(out['res'])} solvers, wrong: {bad}; curve {curve_ok}; verdict "
              f"'{verdict}'; {len(notes)} notes for {len(said)}")
        if win.no_3d:
            ws.viewer.screenshot = lambda f, *a, **k: win.w.grab().save(f)      # (the report wants a picture)
        rep = rp.export_report(os.path.join(OUT, "battery_report.html"))
        doc = open(rep, encoding="utf-8").read()
        cells = [f"<td align=right>{v:.6g}</td>" for _l, vals, _s, _t, _e in out["rows"] for v in vals if v is not None]
        miss = [t for t in cells + [html.escape(n) for n in said] + ["VERIFIED", "no Mesh Convergence Check"]
                if t not in doc]
        check("F2 the report holds the same", not miss,
              f"{len(cells)} numbers and {len(said)} notes looked for, missing: {miss}")
        # ---- a file that cannot be written (here: the name is a folder's; the same as a CSV that Excel holds open)
        win.msgs.clear()
        got = [rp.export_csv(OUT), rp.export_report(OUT)]
        check("F4 a file that cannot be written is said in words", got == [None, None] and len(win.msgs) == 2
              and all("could not be written" in t for t in win.msgs) and not win.crashes, f"{got}; {win.msgs}")
        # ---- a value this version refuses
        ws.p["C_rate"], ws.p["SOC0"] = 3.0, 80.0
        file = projects.write(ws, os.path.join(OUT, "old_3C.ssproj"), "Old 3C")
        win.close(ws)
        ws = projects.open_into(win.w, file)
        win.pump(0.3)
        p = dict(ws.p)
        bar = ws.statusBar().currentMessage()
        win.picture("battery_old_file")
        win.msgs.clear()
        ws.run()
        started = ws._job is not None
        if started:
            ws.stop_run()
            win.pump(0.3)
        check("F3 a saved study with a refused value keeps it, says so, and Run refuses it",
              p["C_rate"] == 3.0 and p["SOC0"] == 80.0 and "3C is too fast" in bar and not started
              and "3C is too fast" in " ".join(win.msgs),
              f"opened with {p}; status bar '{bar[:120]}'; run started {started}")
    finally:
        D.DOMAINS["battery"]["solvers"] = old
    win.close(ws)


# ------------------------------------------------------------------ S: stop
def part_s(win):
    import psutil
    from solverstudio.modules.systems import domains as D
    old = D.DOMAINS["battery"]["solvers"]
    D.DOMAINS["battery"]["solvers"] = [batt_dfn, batt_battmo, batt_spme]
    ws = win.w._new_param("battery")
    me = psutil.Process()

    def sleepers():
        out = []
        for c in me.children(recursive=True):
            try:
                if "time.sleep(120" in " ".join(c.cmdline()):
                    out.append(c.pid)
            except psutil.Error:
                pass
        return out
    try:
        STATE.update(sleep=120.0, child=None)
        ws.run()
        t0 = time.time()
        while not sleepers() and time.time() - t0 < 30:
            win.pump(0.1)
        n = len(sleepers())
        t0 = time.time()
        ws.stop_run()
        while (ws._job is not None or sleepers()) and time.time() - t0 < 30:
            win.pump(0.05)
        dt = time.time() - t0
        STATE["sleep"] = 0.0
        shown = ws.outcome[0] if ws.outcome else None
        first = ws.results_panel is None and ws.out is None
        rp = win.run(ws)
        check("S1 Stop ends the run and its solver process; the next run works",
              n >= 1 and dt < 5.0 and shown == "stopped" and first and rp is not None
              and ws.out["status"] == "verified",
              f"{n} process(es) running, gone {dt:.2f} s after Stop, state '{shown}', no result shown {first}, "
              f"next run {ws.out and ws.out['status']}")
    finally:
        STATE["sleep"] = 0.0
        D.DOMAINS["battery"]["solvers"] = old
    win.close(ws)


# ------------------------------------------------------------------ O: the optimisation
def part_o(win):
    from solverstudio.modules.systems import domains as D
    ws = win.w._new_param("optimise")
    win.pump(0.3)
    pan = win.panel(ws, "limits")
    pan.w["dmax_mm"].setValue(0.05)
    win.pump(0.3)
    text = pan.msg.text()
    win.picture("optimise_nothing_fits")
    ws.panel.done.emit(False)
    win.pump(0.2)
    pan = win.panel(ws, "space")
    pan.w["hmax"].setValue(400.0)
    win.pump(0.3)
    text2 = pan.msg.text()
    ws.panel.done.emit(False)
    win.pump(0.2)
    check("O1 limits no section keeps, and a section too thick for the formulas, are refused with the reason",
          "No section fits" in text and "the tip moves" in text and "0.05 mm" in text
          and "more than half the length" in text2 and "250 mm or less" in text2, f"{text} | {text2}")
    rp = win.run(ws)
    out = ws.out or {}
    ban, about = rp.ban.text(), getattr(getattr(rp, "about", None), "text", lambda: "")()
    need = ("VERIFIED", "What decides the size: the bending stress at the wall and the smallest width", "Not checked:",
            "Buckling study")
    miss = [t for t in need if t not in ban]
    refs = [i for i in range(rp.tbl.columnCount()) if rp.tbl.horizontalHeaderItem(i).text() == "Reference"]
    tip = rp.tbl.horizontalHeaderItem(refs[0]).toolTip() if refs else ""
    i = next((i for i in range(rp.view.count()) if "bending stress" in rp.view.itemText(i)), 0)
    rp.view.setCurrentIndex(i)
    win.pump(0.3)
    cap = rp.caption.text()
    win.picture("optimise_result")
    check("O2 the default study says what decides the size, what was not checked and what its reference is",
          out.get("status") == "verified" and not miss and "worked out directly" in tip
          and "worked out directly" in about and "not from a finite-element solver" in cap,
          f"{out.get('status')}; missing {miss}; Reference: '{tip}'; under the table '{about}'; picture: '{cap}'")
    # ---- the graph's limits against the study's formulas
    g = rp.graphs[0]
    off, n = 0.0, 0
    for (name, (b, y), _u), k in zip(g.series(), ("stress", "defl", "side")):
        b, y = np.asarray(b, float), np.asarray(y, float)
        use = np.isfinite(y) & (y > ws.p["hmin"] * 1.001) & (y < ws.p["hmax"] * 0.999)
        if use.any():
            v = D.cant_values(ws.p, b[use], y[use])[k]
            lim = {"stress": ws.p["S_MPa"], "defl": ws.p["dmax_mm"], "side": ws.p["SF_side"]}[k]
            off, n = max(off, float(np.max(np.abs(np.asarray(v) / lim - 1.0)))), n + int(use.sum())
    check("O3 the lines of the design-space graph lie on the limits", len(g.series()) == 3 and n > 20 and off < 1e-3,
          f"{len(g.series())} lines, {n} points, largest distance from the limit {100 * off:.4f} %")
    rp.graph.setCurrentIndex(0)
    from PySide6.QtWidgets import QScrollArea
    for a in rp.findChildren(QScrollArea):
        a.ensureWidgetVisible(rp.canvas)
    win.picture("optimise_graph")
    win.close(ws)


def end(code):
    """End now. (os._exit lets every loaded library clean up first: with Qt, VTK and the optimisers in one process that
    never came to an end on 2026-12-25, and the finished test sat there until its time limit.)"""
    import ctypes
    if os.name == "nt":
        k = ctypes.WinDLL("kernel32")
        k.TerminateProcess(ctypes.c_void_p(k.GetCurrentProcess()), code)
    os._exit(code)


def main():
    parts = [a.upper() for a in sys.argv[1:]] or ["B", "F", "S", "O"]
    os.makedirs(OUT, exist_ok=True)
    os.environ["SOLVERSTUDIO_RECOVERY"] = os.path.join(OUT, "recovery")
    win = Window()
    import traceback
    for k, f in (("B", part_b), ("F", part_f), ("S", part_s), ("O", part_o)):
        if k in parts:
            t0 = time.time()
            try:
                f(win)
            except Exception as e:  # noqa: BLE001 - a part that cannot run is a failed part, the next ones still run
                traceback.print_exc()
                check(f"{k}  part {k} ran to its end", False, f"{type(e).__name__}: {e}")
            print(f"      ({time.time() - t0:.0f} s)", flush=True)
    check("X  no crash in the window", not win.crashes, str(win.crashes)[:600])
    print(f"\n{tests - len(fails)} of {tests} passed" + (f"; FAILED: {fails}" if fails else " - ALL PASS"), flush=True)
    end(1 if fails else 0)


if __name__ == "__main__":
    main()
