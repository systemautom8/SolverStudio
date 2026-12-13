"""GUI smoke: Response spectrum (shock) through the real workspace - steel cantilever 10 x 6 x 120 mm fixed at one end,
flat 10 g spectrum. New Study catalog entry, toolbar (Response Spectrum, Fixtures, no External Loads), Response
Spectrum panel (apply / reopen round trip of the table, unit, direction, damping, modes, combination, missing mass;
refusal of zero damping, of a bad line and of falling frequencies, the study left unchanged), pre-run check (no
spectrum / a load present are reported), study tree item (double-click opens the panel), run on every solver to
VERIFIED (Y, SRSS), every result view of every solver drawn, the mode table (effective-mass shares summing to the
captured share), the mass-captured text; a second run along X, Y and Z with CQC and the missing mass to VERIFIED with a
three-direction mode table; the tip displacement against the exact Euler-Bernoulli SRSS value; the report with the
response-spectrum section and the mode tables."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.core import materials  # noqa: E402
from solverstudio.modules.structural import model as sm, spectrum as rs  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_shock")
os.makedirs(OUT, exist_ok=True)
STEEL = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
L, B, H = 120.0, 10.0, 6.0


def main():
    import numpy as np
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")      # the table headers carry Greek letters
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
    in_catalog = any(c[0] == "Structural" and c[1] == "shock" and c[4] is None for c in gm.CATALOG)
    st = sm.StructStudy(name="Shock", type="shock", material=STEEL, mesh_size=3.0)
    geo = {"kind": "box", "path": "", "dims": {"x": B, "y": H, "z": L}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "beam"))
    ws._quiet = True
    w._add(ws, st.name, "graph")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    issues0, _ = ws.preflight()
    acts = [a.text() for tb in ws.findChildren(sw.QToolBar) for a in tb.actions()]
    lbs = [b for b in ws.findChildren(sw.QToolButton) if b.text() == sw._load_title(st)]
    check("G1 New Study catalog (Structural), toolbar: Response Spectrum and Fixtures, no External Loads",
          in_catalog and "Response Spectrum" in acts and "Fixtures" in acts and not any(b.isVisible() for b in lbs),
          f"catalog {in_catalog}; toolbar {[a for a in acts if a]}")
    # ---- panel round trip
    p = sw.ShockPanel(ws)
    p.table.setPlainText("1, 10\n5000; 10")
    p.unit.setCurrentIndex(p.unit.findData("g"))
    p.dir.set((0, 1, 0))
    p.three.setChecked(False)
    p.zeta.setValue(5.0)
    p.modes.setValue(0)
    p.comb.setCurrentIndex(p.comb.findData("srss"))
    p.missing.setChecked(False)
    p.apply()
    p2 = sw.ShockPanel(ws)
    rt1 = (st.rs_table == [[1.0, 10.0], [5000.0, 10.0]] and st.rs_unit == "g" and st.rs_dir == [0.0, 1.0, 0.0]
           and not st.rs_three and abs(st.rs_zeta - 0.05) < 1e-12 and st.rs_modes == 0 and st.rs_comb == "srss"
           and not st.rs_missing and p2.table.toPlainText().splitlines() == ["1, 10", "5000, 10"]
           and p2.comb.currentData() == "srss" and abs(p2.zeta.value() - 5.0) < 1e-9 and p2.dir.get() == [0, 1, 0])
    p2.unit.setCurrentIndex(p2.unit.findData("ms2"))
    p2.three.setChecked(True)
    p2.comb.setCurrentIndex(p2.comb.findData("cqc"))
    p2.missing.setChecked(True)
    p2.modes.setValue(12)
    p2.apply()
    p3 = sw.ShockPanel(ws)
    rt2 = (st.rs_unit == "ms2" and st.rs_three and st.rs_comb == "cqc" and st.rs_missing and st.rs_modes == 12
           and p3.three.isChecked() and not p3.dir.isEnabled() and p3.missing.isChecked() and p3.modes.value() == 12)
    snap = (list(map(list, st.rs_table)), st.rs_unit, st.rs_zeta, st.rs_comb)
    refused = []
    for setup in ("zeta", "line", "falling"):
        p4 = sw.ShockPanel(ws)
        if setup == "zeta":
            p4.zeta.setValue(0.0)
        elif setup == "line":
            p4.table.setPlainText("1, 10\nabc\n5000, 10")
        else:
            p4.table.setPlainText("100, 10\n50, 10")
        try:
            p4.apply()
            refused.append(False)
        except ValueError:
            refused.append(True)
    unchanged = (list(map(list, st.rs_table)), st.rs_unit, st.rs_zeta, st.rs_comb) == snap
    p5 = sw.ShockPanel(ws)                                    # back to Y, g, SRSS for the first run
    p5.unit.setCurrentIndex(p5.unit.findData("g"))
    p5.three.setChecked(False)
    p5.dir.set((0, 1, 0))
    p5.comb.setCurrentIndex(p5.comb.findData("srss"))
    p5.missing.setChecked(False)
    p5.modes.setValue(0)
    p5.apply()
    check("G2 Response Spectrum panel: round trips (table, unit, direction, three directions, damping, modes, "
          "combination, missing mass), zero damping / bad line / falling frequencies refused, study unchanged",
          rt1 and rt2 and all(refused) and unchanged and st.rs_unit == "g" and not st.rs_three,
          f"round trips {rt1} / {rt2}; refused {refused}; unchanged {unchanged}")
    # ---- fixture, pre-run check, tree
    f = ws.tess.find_face
    st.fixtures.append(sm.Fixture("fixed", [f([0, 0, 0])]))
    st.loads.append(sm.Load("force", [f([0, 0, L])], 1.0, [0, 1, 0]))
    issues_load, _ = ws.preflight()
    st.loads.clear()
    ws._changed()
    issues1, names = ws.preflight()
    from PySide6.QtWidgets import QTreeWidgetItemIterator
    it = QTreeWidgetItemIterator(ws.tree)
    sitem, items = None, []
    while it.value():
        items.append(it.value().text(0))
        if (it.value().data(0, Qt.UserRole) or (None,))[0] == "shock":
            sitem = it.value()
        it += 1
    opened = False
    if sitem is not None:
        ws.tree.itemDoubleClicked.emit(sitem, 0)
        app.processEvents()
        opened = isinstance(ws.panel, sw.ShockPanel)
        ws.close_panel()
    check("G3 pre-run check (fixtures missing, a load refused) and study tree",
          any("fixtures" in x for x in issues0) and any("External Loads" in x for x in issues_load) and not issues1
          and len(names) >= 2 and sitem is not None and opened and "base along Y" in sitem.text(0),
          f"before {issues0}; with a load {[x for x in issues_load if 'Loads' in x]}; after {issues1}; solvers {names}; "
          f"tree '{sitem.text(0) if sitem else '-'}' opens the panel: {opened}")

    def run():
        ws.run()
        t1 = time.time()
        while ws.results_panel is None and not any(m[0] == "warning" for m in msgs) and time.time() - t1 < 1800:
            app.processEvents()
            time.sleep(0.05)
        if ws.results_panel is None:
            print("RUN FAILED", msgs, flush=True)
            os._exit(1)
        return ws.verdict
    status, vnames, rows, worst = run()
    rp = ws.results_panel
    check("G4 run on every solver (Y, SRSS), verdict", status == "verified" and len(vnames) == len(names) >= 2,
          f"{status} on {vnames} (largest difference {worst * 100:.2g} %); rows {[r_[0] for r_ in rows]}")
    # ---- exact: Euler-Bernoulli SRSS tip displacement over the Y-bending modes below 5000 Hz (bench_response_spectrum)
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from bench_response_spectrum import eb_cantilever
    ex = eb_cantilever(STEEL["E"] * 1000.0, STEEL["density"] * 1e-12, B, H, L, 10 * rs.G_MM, 0.05, 5000.0)
    tips = np.nonzero(np.abs(ws.mesh.nodes[:, 2] - L) < 1e-6)[0]
    tipu = [float(np.max(np.linalg.norm(r.disp[tips], axis=1))) for r in ws.results]
    check("G5 tip displacement vs exact Euler-Bernoulli SRSS (3 %: L/h = 20, coarse GUI mesh)",
          all(abs(u / ex["srss_u"] - 1) < 0.03 for u in tipu),
          f"{[round(u, 5) for u in tipu]} mm vs {ex['srss_u']:.5f}")
    # ---- every view of every solver, mode table
    drawn, errors = 0, []
    keys = [rp.field.itemData(i) for i in range(rp.field.count())]
    shares = []
    for si in range(rp.solver.count()):
        rp.solver.setCurrentIndex(si)
        app.processEvents()
        t = rp.rs_table
        last = t.rowCount() - 1
        shares.append((float(t.item(last, t.columnCount() - 2).text()),
                       100 * float(ws.results[si].shock["rs_frac"][0]), t.rowCount() - 1,
                       len(ws.results[si].shock["rs_f"])))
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
    check("G6 every result view of every solver drawn, min / max; mode table (shares sum to the captured mass)",
          keys == ["rs_u", "rs_vm"] and drawn == 2 * len(ws.results) and not errors and mm[1][0] > 0
          and all(abs(a - b) < 0.02 and n == k for a, b, n, k in shares) and rp.rs_lab is not None
          and "effective mass captured" in rp.rs_lab.text(),
          f"{drawn} views {keys}, problems {errors}; table sum / captured / rows / modes {shares}")
    # ---- second run: X, Y and Z, CQC, missing mass
    p6 = sw.ShockPanel(ws)
    p6.three.setChecked(True)
    p6.comb.setCurrentIndex(p6.comb.findData("cqc"))
    p6.missing.setChecked(True)
    p6.apply()
    status2, vnames2, rows2, worst2 = run()
    rp = ws.results_panel
    t = rp.rs_table
    heads = [t.horizontalHeaderItem(j).text() for j in range(t.columnCount())]
    fr3 = [len(np.ravel(r.shock["rs_frac"])) for r in ws.results]
    mmx = [float(np.max(np.ravel(r.shock["rs_mm"]))) for r in ws.results]
    check("G7 second run: X, Y and Z (SRSS of the directions), CQC, missing mass - verdict and three-direction table",
          status2 == "verified" and fr3 == [3] * len(ws.results) and "Γ X" in heads and "share Z (%)" in heads
          and all(x > 0 for x in mmx) and "missing" in rp.rs_lab.text(),
          f"{status2} ({worst2 * 100:.2g} %; rows {[(k, [None if v is None else round(v, 6) for v in vs]) for k, vs, sp in rows2]}); directions per solver {fr3}; table {heads}; missing-mass terms {mmx}")
    if QApplication.platformName() == "offscreen":
        print("G8 report: not on the offscreen platform (the 3-D view cannot be captured)", flush=True)
    else:
        rep = rp.export_report(os.path.join(OUT, "shock_report.pdf"))
        html = open(os.path.splitext(rep)[0] + ".html", encoding="utf-8").read() if rep else ""
        check("G8 report (set-up row, verdict, response-spectrum section, mode tables)",
              bool(rep) and "Response spectrum" in html and "VERIFIED" in html and "m_eff X" in html
              and os.path.exists(rep), f"report {'ok' if rep else 'FAILED'}")
    bad = [m for m in msgs if m[0] in ("warning", "critical")]
    check("G9 no warning or error message", not bad, str(bad))
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
