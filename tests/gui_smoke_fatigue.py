"""GUI smoke: the fatigue study in the real workspace.
Before the run (no solver): what the study must refuse, each by name and with what to do instead - no load, an S-N line
entered for another material, a composite, a plastic without points, draft elements, weight beside another load, a
load that never changes; the load history from typed text and from files (heading line, time column, decimal comma,
several columns); the estimate follows the material; the Solvers panel lists the solvers; Fatigue stands in the tree.
Then a bar in uniform tension (440 MPa at the applied load), own S-N points 450 MPa at 1e3 and 250 MPa at 1e6 cycles
with an endurance limit, block 0 1 0 1 0 0.8 0 0.8 0 0.8: two cycles 0..440 MPa and three cycles 0..352 MPa, Goodman,
Miner's sum 1 -> 2419.12 blocks by hand (bench_fatigue F9). Verdict, table, plots, report; then constant amplitude at
R = 0.5, 0, -0.5 and -3 with every mean-stress method: life, damage and factor of safety as plotted against the hand
formulas (Basquin line; Goodman, Gerber, Soderberg, Smith-Watson-Topper), and unlimited life in words."""
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QFileDialog, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm, fatigue, solvers  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_fatigue")
os.makedirs(OUT, exist_ok=True)
HIST = "0 1 0 1 0 0.8, 0 0.8; 0\n0.8"
ASTM = [-2, 1, -3, 5, -1, 3, -4, 4, -2]     # ASTM E1049's example; as a repeating block one cycle each of 3, 4, 7 and 9
B = math.log10(250 / 450) / 3
A = 450 / 1e3 ** B


def hand_blocks():
    def n_of(smax):
        sar = (smax / 2) / (1 - (smax / 2) / 500)
        return (sar / A) ** (1 / B)
    return 1 / (2 / n_of(440.0) + 3 / n_of(352.0))


def hand_sar(method, s, R):
    """Equivalent amplitude of the cycle s .. R s by hand; the pulling side of a load that turns round counts."""
    if R < -1:
        s, R = -R * s, 1 / R                            # the larger half is the pull
    a, m = s * (1 - R) / 2, s * (1 + R) / 2
    return {"goodman": a / (1 - m / 500), "gerber": a / (1 - (m / 500) ** 2), "soderberg": a / (1 - m / 300),
            "swt": math.sqrt((a + m) * a), "none": a}[method]


def main():
    import numpy as np
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.resize(1500, 1000)
    w.show()
    steel = materials.Material("bench steel", 7850, 200.0, 0.3, 300, 500, 0.1, 0.3, "Steel").to_dict()
    st = sm.StructStudy(name="Spectrum bar", type="fatigue", material=dict(steel))
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "bar"))
    w._add(ws, st.name, "graph")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    ok = True

    def check(name, good, text=""):
        """good: a value, or a function (on an older program it may raise: that is a FAIL with its reason)."""
        nonlocal ok
        if callable(good):
            try:
                good = good()
            except Exception as e:  # noqa: BLE001
                good, text = False, f"{type(e).__name__}: {e}"
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def refusal(*words):
        """The pre-run message with all the words, "" when there is none."""
        return next((m for m in ws.preflight()[0] if all(x.lower() in m.lower() for x in words)), "")

    def apply_text(p):
        try:
            p.apply()
        except ValueError as e:
            return str(e)
        return ""

    def own(p, points=(1e3, 450.0, 1e6, 250.0), endurance=True, dsum=1.0):
        if hasattr(p, "src"):
            p.src.setCurrentIndex(p.src.findData("own"))
        for box, v in zip((p.N1, p.S1, p.N2, p.S2), points):
            box.setValue(v)
        p.endu.setChecked(endurance)
        if hasattr(p, "dsum"):
            p.dsum.setValue(dsum)

    def picture(widget, name):
        app.processEvents()
        widget.grab().save(os.path.join(OUT, name + ".png"))

    f = ws.tess.find_face
    st.fixtures += [sm.Fixture("fix_z", [f([0, 0, 0])]), sm.Fixture("fix_x", [f([-5, 0, 50])]),
                    sm.Fixture("fix_y", [f([0, -5, 50])])]
    ws._changed()

    # ---- before the run: what the study must refuse
    text = refusal("load")
    check("no load refused", bool(text), text or "nothing said: the study would run and show unlimited life")
    load = sm.Load("force", [f([0, 0, 100])], 44000.0, [0, 0, 1])
    st.loads += [load]
    left = ws.preflight()[0]
    check("a complete study is accepted", not left, str(left))
    ws.show_panel(sw.FatiguePanel(ws))
    picture(w, "panel_estimate")
    ws._panel_done(False)

    p = sw.FatiguePanel(ws)                             # OK without a change, then another material
    p.apply()
    before = fatigue.study_curve(st)["S1"]
    st.material = dict(steel, name="Aluminium 6061-T6", uts_mpa=310.0, yield_mpa=276.0, E=68.9, category="Aluminium")
    after = fatigue.study_curve(st)
    check("the estimate follows the material", abs(after["S1"] - before) > 50 and after["S1"] < 310,
          f"S1 {before:g} MPa for the steel, {after['S1']:g} MPa for the aluminium (tensile strength 310)")
    st.material = dict(steel)
    p = sw.FatiguePanel(ws)
    own(p)
    p.apply()
    st.material = dict(steel, name="Aluminium 6061-T6", uts_mpa=310.0, yield_mpa=276.0, E=68.9, category="Aluminium")
    text = refusal("bench steel", "S-N")
    check("points of another material refused", bool(text), text or "nothing said: the points of the steel are used")
    ws.show_panel(sw.FatiguePanel(ws))
    check("... and the panel then offers the estimate", lambda: ws.panel.src.currentData() == "est" and
          "bench steel" in ws.panel.sinfo.text(), "")
    ws._panel_done(False)
    st.sn_custom = {"N1": 1e3, "S1": 450.0, "N2": 1e6, "S2": 250.0, "endurance": True}
    st.material = dict(steel)
    text = refusal("older version")
    check("points without a material refused", bool(text), text)
    st.sn_custom = {}
    st.material = dict(steel, name="Nylon 6/10", uts_mpa=143.0, yield_mpa=139.0, E=8.3, category="Plastics")
    text = refusal("Nylon", "not a metal")
    check("a plastic without points refused", bool(text), text or "nothing said: it gets the S-N line of a metal")
    ws.show_panel(sw.FatiguePanel(ws))
    picture(w, "panel_plastic")
    ws._panel_done(False)
    st.material = dict(steel, name="Gray Cast Iron", uts_mpa=151.7, yield_mpa=0.0, E=66.2, nu=0.27, category="Iron")
    c = fatigue.study_curve(st)
    check("grey cast iron gets its own line without an endurance limit", not c["endurance"] and c["S2"] < 0.3 * 151.7,
          f"{c['S2']:.4g} MPa at {c['N2']:g} cycles, endurance limit {c['endurance']}")
    st.material = dict(steel)
    st.ortho = {"E1": 135.0, "E2": 10.0, "E3": 10.0, "nu12": 0.3, "nu13": 0.3, "nu23": 0.45, "G12": 5.0, "G13": 5.0,
                "G23": 3.4, "dir1": [0, 0, 1], "dir2": [1, 0, 0]}
    text = refusal("composite", "metals")
    check("a composite refused", bool(text), text)
    st.ortho = {}
    st.quadratic = False
    text = refusal("4-node")
    check("draft elements refused", bool(text), text)
    p = sw.MeshPanel(ws)
    p.apply()
    check("... and the Mesh panel switches them off", st.quadratic and not p.quad.isEnabled())
    st.quadratic = True
    st.loads.append(sm.Load("gravity", [], 9.81, [0, 0, -1]))
    text = refusal("gravity")
    check("weight beside another load refused", bool(text), text)
    del st.loads[-1]
    st.load_ratio = 1.0
    text = refusal("never changes")
    check("a load that never changes refused", bool(text), text or "nothing said: unlimited life")
    st.load_ratio = -1.0

    # ---- the panel: histories, typed and from files
    p = sw.FatiguePanel(ws)
    p.hist.setPlainText("0 1 abc")
    app.processEvents()
    check("bad history refused", "abc" in apply_text(p) and "not a number" in p.hinfo.text(), p.hinfo.text()[-60:])
    p.hist.setPlainText("1 1 1")
    app.processEvents()
    check("history without a cycle refused", bool(apply_text(p)))
    p.hist.setPlainText("0 1 0 0,8")
    app.processEvents()
    check("a comma that can mean two things refused", "0,8" in apply_text(p), apply_text(p) or "read as 0 and 8")
    files = {"load.csv": ("time (s),load\n0.0,0\n0.1,1\n0.2,-0.5\n0.3,0.8\n", [0, 1, -0.5, 0.8]),
             "comma.csv": ("0,0;0\n0,1;1\n0,2;-0,5\n", [0, 1, -0.5]),
             "column.txt": ("# one block\n0\n1\n-0.5\n", [0, 1, -0.5]),
             "wide.csv": ("t,a,b\n0.0,1,2\n0.1,2,3\n0.2,3,3\n", None),
             "astm.csv": ("time,load\n" + "".join(f"{i},{v}\n" for i, v in enumerate(ASTM)), ASTM)}
    for name, (body, want) in files.items():
        path = os.path.join(OUT, name)
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(body)
        p.hist.setPlainText("")
        n0 = len(msgs)
        QFileDialog.getOpenFileName = staticmethod(lambda *a, _p=path, **k: (_p, ""))
        p._load_history()
        app.processEvents()
        try:
            got = fatigue.parse_history(p.hist.toPlainText())
        except ValueError as e:
            got = str(e)
        said = msgs[n0:]
        del msgs[n0:]
        check(f"file {name}", got == want if want else (not got and said and "columns" in said[0][1]),
              f"{got} {said or ''}")
    p.hist.setPlainText("  ".join(str(v) for v in ASTM))
    app.processEvents()
    cyc = sorted((c[0], c[2]) for c in fatigue.block_cycles(history=fatigue.parse_history(p.hist.toPlainText())))
    check("the counting example of ASTM E1049, typed", cyc == [(3, 1), (4, 1), (7, 1), (9, 1)] and
          "9 points, 4 cycles per block, largest range 9 x" in p.hinfo.text(), p.hinfo.text()[-95:])
    p.hist.setPlainText("0 5000 -5000")
    app.processEvents()
    check("newtons instead of multiples: said", "newtons" in p.hinfo.text(), p.hinfo.text()[-110:])
    p.hist.setPlainText(HIST)
    app.processEvents()
    check("cycle read-out", "5 cycles per block" in p.hinfo.text() and not p.R.isEnabled(), p.hinfo.text()[-70:])
    p.n.setValue(1000)
    p.method.setCurrentIndex(p.method.findData("gerber"))
    check("Gerber: said that it can promise too much", lambda: "too much" in p.minfo.text(), "")
    p.method.setCurrentIndex(p.method.findData("goodman"))
    own(p)
    p.apply()
    check("history stored", st.fat_history == [0, 1, 0, 1, 0, 0.8, 0, 0.8, 0, 0.8] and st.fat_method == "goodman")
    ws._changed()

    # ---- the tree, the toolbar, the Solvers panel
    def items(it):
        return [it] + [x for i in range(it.childCount()) for x in items(it.child(i))]
    tree = items(ws.tree.topLevelItem(0))
    fat = next((i for i in tree if i.text(0).startswith("Fatigue: ")), None)
    check("Fatigue in the study tree", fat is not None, fat.text(0) if fat else "no such item")
    if fat is not None:
        ws._edit_item(fat)
        check("... opens the panel", isinstance(ws.panel, sw.FatiguePanel))
        picture(w, "panel_history")
        ws._panel_done(False)
    names = [a.text() for bar in ws.findChildren(sw.QToolBar) for a in bar.actions()] if hasattr(sw, "QToolBar") else []
    check("no Composite button", "Fatigue" in names and "Composite" not in names, str(names)[:160])
    sp = sw.SolverPanel(ws)
    check("the Solvers panel lists the solvers", set(solvers.available_for(st)) <= set(sp.checks), str(list(sp.checks)))

    # ---- the run
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and not any(m[0] == "warning" for m in msgs) and time.time() - t0 < 900:
        app.processEvents()
        time.sleep(0.05)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    hb = hand_blocks()
    lives = [v for k, vals, sp in rows if k.startswith("minimum life") for v in vals if v is not None]
    key = [k for k, vals, sp in rows if k.startswith("minimum life")]
    check("verdict", status == "verified" and len(names) >= 2, f"{status} on {len(names)} solvers ({', '.join(names)})")
    check("life in blocks", key == ["minimum life (blocks)"] and all(abs(v - hb) / hb < 0.02 for v in lives),
          f"{[round(v, 1) for v in lives]} blocks (hand {hb:.2f})")
    rp = ws.results_panel
    labels = [x.text() for x in rp.findChildren(sw.QLabel)]
    ban = next((t for t in labels if "VERIFIED" in t), "")
    check("the banner says what was compared and names the life", "2,420 blocks" in ban and "S-N line is not part" in ban, ban)
    say = next((t for t in labels if "Weakest spot" in t), "")
    check("under it: the weakest spot and what the S-N line is", "MPa at full load" in say and "S-N line is your own" in say, say[:400])
    picture(w, "results")
    fields = [rp.field.itemText(i) for i in range(rp.field.count())]
    check("life plot is in blocks", "Life [log10 blocks]" in fields, str(fields))
    for i in range(rp.field.count()):
        rp.field.setCurrentIndex(i)
        app.processEvents()
    r = ws.results[0]
    fos = float(np.min(fatigue.study_safety(r.vm, st)))
    N_at = float(np.min(fatigue.study_life(r.vm * fos, st)[0]))
    check("factor of safety", 1.0 < fos < 1.2 and N_at <= 1000 * (1 + 1e-6) and N_at > 990,
          f"{fos:.4f} for 1000 blocks; life at that load {N_at:.1f} blocks")
    rep = rp.export_report(os.path.join(OUT, "fatigue_report.pdf"))
    htm = os.path.join(OUT, "fatigue_report.html")
    txt = open(htm, encoding="utf-8", errors="replace").read() if os.path.exists(htm) else ""
    check("report", bool(rep) and "rainflow-counted: 5 cycles" in txt and "Goodman" in txt and "blocks" in txt,
          "set-up row names the history, the method and the unit")
    check("report: the weakest spot, the S-N line and Miner's sum", "Weakest spot" in txt and "own points" in txt and
          "damage sum" in txt)

    # ---- constant amplitude, the plotted values against the hand formulas (stress of this solver as plotted)
    st.fat_history = []
    s = float(np.max(r.vm))

    def plotted(key_):
        rp.field.setCurrentIndex(rp.field.findData(key_))
        rp.redraw()
        return np.asarray(rp._plot["vals"], float)
    st.cycles = 2e4
    rp.solver.setCurrentIndex(0)
    for R in (0.5, 0.0, -0.5, -3.0):
        bad, out = [], []
        for method in ("goodman", "gerber", "soderberg", "swt", "none"):
            st.load_ratio, st.fat_method = R, method
            if R > 0 and method == "soderberg":
                continue                                # (its mean alone, 330 MPa, passes the yield strength)
            scale = 1.0 if R > -1 else 0.25             # (440 MPa x -3 would pass the tensile strength)
            keep, r.vm = r.vm, r.vm * scale
            sar = hand_sar(method, s * scale, R)
            N = (sar / A) ** (1 / B) if sar > 250 else math.inf
            if 0 < sar < math.inf:
                life = float(np.min(plotted("f_life")))
                want = min(math.log10(N), 12.0) if math.isfinite(N) else 12.0
                dmg, fo = float(np.max(plotted("f_dmg"))), float(np.min(plotted("f_fos")))
                # factor of safety: the load at which the equivalent amplitude reaches the line at the design life
                lo, hi = 1e-3, 1e3
                for _ in range(200):
                    x = math.sqrt(lo * hi)
                    q = hand_sar(method, s * scale * x, R) if (s * scale * x * max(1, -R) * (1 + (R if R > -1 else 1 / R)) / 2 <
                                                              (300 if method == "soderberg" else 500)) else math.inf
                    lo, hi = (x, hi) if q < A * st.cycles ** B else (lo, x)
                good = abs(life - want) < 1e-6 and abs(dmg - (st.cycles / N if math.isfinite(N) else 2e-8)) < 1e-6 * max(dmg, 1) \
                    and abs(fo - min(lo, 100.0)) < 1e-5 * fo
                out.append(f"{method} {10 ** life:.5g} cycles, damage {dmg:.4g}, factor {fo:.4f}")
                if not good:
                    bad.append(f"{method}: hand life {N:.5g}, factor {lo:.4f}")
            r.vm = keep
        check(f"R = {R:g}: life, damage, factor of safety by hand", out and not bad, "; ".join(out) + (f" | WRONG {bad}" if bad else ""))
    # Gerber is less conservative than Goodman for tensile mean stress: the life must rise
    st.load_ratio = 0.0
    Ng, Nm = (float(np.min(fatigue.study_life(r.vm, _s(st, m))[0])) for m in ("gerber", "goodman"))
    check("Gerber life above Goodman", Ng > Nm, f"{Ng:.4g} against {Nm:.4g} cycles")
    # unlimited: in words, not as 1e+12
    st.load_ratio, st.fat_method = -1.0, "goodman"
    for q in ws.results:
        q.vm = q.vm * 0.5
    ws.verdict = solvers.verdict(st, ws.results)
    ws.close_results()
    ws.show_results()
    rp = ws.results_panel
    tbl = rp.findChildren(sw.QTableWidget)[0]
    cells = [tbl.item(i, j).text() for i in range(tbl.rowCount()) for j in range(tbl.columnCount())]
    labels = [x.text() for x in rp.findChildren(sw.QLabel)]
    check("unlimited life in words", "unlimited" in cells and "1e+12" not in cells and
          any("VERIFIED" in t and "unlimited" in t for t in labels), str([c for c in cells if "e+12" in c or "limit" in c]))
    picture(w, "results_unlimited")
    check("no warnings", not [m for m in msgs if m[0] != "information"], str(msgs)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


def _s(st, method):
    import copy
    q = copy.copy(st)
    q.fat_method = method
    return q


if __name__ == "__main__":
    main()
