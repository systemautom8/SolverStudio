"""GUI smoke: Electronics cooling (close-out C8) - every panel of the new study opened, changed and applied in the real
window, refusals, and runs to their verdict.

  G1 New Study > Structural > Electronics cooling opens a tab: tree (Board, Components, Heat Sink, Cooling, Mesh,
     Solvers, Results), the model drawn (board, two packages, heat-sink base and fins)
  G2 Board panel: a new study starts with every layer meshed; the layer table (add a copper layer, remove it), the
     effective conductivity note follows the table; 'one body' says what it does to the rise under every component, and
     is refused where it makes one too cool (bare outer layers); OK keeps; the tree shows the stack
  G3 Components panel: pick U2, change its power; add U3 (block) and give it a place and power; switch U3 to the
     two-resistor model (Rjc / Rjb enabled, the package conductivity disabled); OK keeps; the tree shows 3 components
  G4 Heat Sink panel: 'Sits on' lists the components; fins 5; the fins drawn while editing, along the board's width
     and length; OK keeps
  G5 Cooling panel: only the values that apply are shown (air speed for forced, h for a given film coefficient, the
     edge temperature when the edges are held); OK keeps
  G6 Mesh panel: OK keeps
  G7 refusals: a component off the board, a heat sink hitting another component, fins across the forced air - OK
     refuses with a message, the old values stay
  G8 run the default study: VERIFIED on scikit-fem, CalculiX and Elmer; the table has every component's junction,
     case and board temperature, the highest temperature and the heat-flow split; every view (model + one
     temperature view per solver) and graph drawn; CSV and report written; under the verdict and in the report what
     the agreement of the solvers does not cover
  G9 run the changed study (3 components, every layer meshed, forced air): VERIFIED
  G10 Reset every value: the default model again
  G11 Cooling 'conjugate' (the air solved by OpenFOAM and Elmer): its note (closed box, no radiation); refused with a
      plain message while a package uses the two-resistor model (the conjugate runs: bench_electronics_thermal E7, E8)
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QTreeWidgetItemIterator  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_electronics")
os.makedirs(OUT, exist_ok=True)


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    import traceback

    def hook(t, v, tb):
        crashes.append(f"{t.__name__}: {v}")
        traceback.print_exception(t, v, tb)
    sys.excepthook = hook
    from solverstudio.gui import main as gm
    from solverstudio.gui.param_ws import ParamPanel
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(sec=0.2):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.02)

    def items(ws):
        out, it = [], QTreeWidgetItemIterator(ws.tree)
        while it.value():
            out.append(it.value())
            it += 1
        return out

    def open_group(ws, key):
        ws._edit_item(next(i for i in items(ws) if i.data(0, Qt.UserRole) == ("group", key)))
        pump(0.3)
        return ws.panel

    def tree_text(ws, key):
        return next(i.text(0) for i in items(ws) if i.data(0, Qt.UserRole) == ("group", key))

    def choose(pan, k, v):
        wdg = pan.w[k]
        wdg.setCurrentIndex(wdg.findData(v))
        pump(0.15)

    def shown(pan, k):
        return not pan.w[k].isHidden()

    def actors(v, prefix):
        return sorted(str(n) for n in v.renderer.actors if str(n).startswith(prefix))

    def run_and_check(ws, tag, tmax=3600):
        t0 = time.time()
        worst = [0.0]
        ws.run()
        last = time.time()
        while ws._job is not None and time.time() - t0 < tmax:
            app.processEvents()
            now = time.time()
            worst[0] = max(worst[0], now - last)
            last = now
            time.sleep(0.02)
        pump(0.5)
        rp = ws.results_panel
        st = ws.out.get("status") if ws.out else str(ws.outcome)
        if rp is None:
            return st, None, [], [], f"no results ({st}) {msgs[-1:]}"
        bad, gbad = [], []
        views = [rp.view.itemText(i) for i in range(rp.view.count())]
        for i in range(rp.view.count()):
            rp.view.setCurrentIndex(i)
            pump(0.4)
            acts = [a for n, a in ws.viewer.renderer.actors.items() if hasattr(a, "GetBounds")]
            if not acts:
                bad.append(views[i])
            w.grab().save(os.path.join(OUT, f"{tag}_view{i + 1}.png"))
        graphs = [rp.graph.itemText(i) for i in range(rp.graph.count())]
        for i in range(rp.graph.count()):
            rp.graph.setCurrentIndex(i)
            pump(0.3)
            axs = rp.fig.axes
            if not axs or not (axs[0].lines or axs[0].patches or axs[0].collections):
                gbad.append(graphs[i])
        csvp = rp.export_csv(os.path.join(OUT, f"{tag}.csv"))
        rep = rp.export_report(os.path.join(OUT, f"{tag}_report.html"))
        exp_ok = os.path.getsize(csvp) > 50 and os.path.getsize(rep) > 500
        msg = (f"{time.time() - t0:.0f} s, longest pause of the window {worst[0]:.2f} s; empty views {bad}, empty "
               f"graphs {gbad}, exports {'ok' if exp_ok else 'MISSING'}")
        return st, rp, views, graphs, msg, (not bad and not gbad and exp_ok and worst[0] < 2.0)

    w = gm.MainWindow()
    w.resize(1500, 950)
    w.show()
    pump(0.5)
    # ---------------------------------------------------------------- G1 the new tab
    ws = w._new_param("electronics")
    pump(1.0)
    v = ws.viewer
    keys = [i.data(0, Qt.UserRole) for i in items(ws)]
    want = [("group", k) for k in ("board", "comps", "sink", "cooling", "mesh")] + [("solvers", None), ("results", None)]
    drawn = actors(v, "board") + actors(v, "2R:") + actors(v, "components:") + actors(v, "sink:")
    n_fins0 = len([a for a in actors(v, "sink:") if "fin" in a])
    check("G1 new Electronics cooling tab: tree items, model drawn",
          all(k in keys for k in want) and n_fins0 == 7 and any(a.startswith("2R:") for a in drawn)
          and any(a.startswith("components:") for a in drawn),
          f"tree {len(keys)} items; drawn {len(drawn)} shapes, fins {n_fins0}")
    # ---------------------------------------------------------------- G2 Board panel
    pan = open_group(ws, "board")
    tbl = pan.custom
    n0 = tbl.tbl.rowCount()
    note0 = pan._note.text()
    tbl._row({"kind": "copper", "t_um": 70.0, "coverage": 100.0})
    pump(0.3)
    note1 = pan._note.text()
    n1 = tbl.tbl.rowCount()
    tbl._remove()
    pump(0.3)
    note2 = pan._note.text()
    first = ws.p["board_model"]
    w.grab().save(os.path.join(OUT, "g2_board.png"))
    choose(pan, "board_model", "orthotropic")
    one = pan._note.text()
    w.grab().save(os.path.join(OUT, "g2_board_one_body.png"))
    for r in (0, n0 - 1):                                # nothing but separate tracks on the outer layers
        tbl.tbl.item(r, 2).setText("0")
    pump(0.3)
    nw = sum(1 for m in msgs if m[0] == "warning")
    pan._ok()
    pump(0.3)
    no = ws.panel is not None and ws.p["board_model"] == "layers" and "one body" in msgs[-1][1] and \
        sum(1 for m in msgs if m[0] == "warning") == nw + 1
    why = msgs[-1][1][:160] if msgs else ""
    for r in (0, n0 - 1):
        tbl.tbl.item(r, 2).setText("30")
    choose(pan, "board_model", "layers")
    pan._ok()
    pump(0.4)
    kept = ws.panel is None and ws.p["board_model"] == "layers" and len(ws.p["layers"]) == n0
    tt = tree_text(ws, "board")
    check("G2 Board panel: starts with every layer meshed, layer table add / remove, the effective-k note follows, OK "
          "keeps", isinstance(pan, ParamPanel) and first == "layers" and n1 == n0 + 1 and note1 != note0 and
          note2 == note0 and kept and f"{n0} layers" in tt,
          f"starts with {first}; rows {n0} -> {n1} -> {n0}; note changed {note1 != note0}; kept {kept}; tree '{tt}'")
    check("G2 the board as one body: its error under every component, refused where it is too cool",
          "% under U1" in one and "% under U2" in one and no, f"note '...{one[-90:]}'; refused {no}: {why}")
    # ---------------------------------------------------------------- G3 Components panel
    pan = open_group(ws, "comps")
    ce = pan.custom
    ce.pick.setCurrentIndex(1)
    pump(0.2)
    ce.w["P"].setValue(0.8)
    pump(0.2)
    ce._add()
    pump(0.2)
    ce.w["x"].setValue(15.0)
    ce.w["y"].setValue(65.0)
    ce.w["P"].setValue(0.4)
    pump(0.2)
    block_state = (ce.w["k"].isEnabled(), ce.w["Rjc"].isEnabled())
    ce.w["model"].setCurrentIndex(ce.w["model"].findData("2R"))
    ce.w["Rjc"].setValue(3.0)
    ce.w["Rjb"].setValue(12.0)
    pump(0.2)
    two_state = (ce.w["k"].isEnabled(), ce.w["Rjc"].isEnabled())
    pan._ok()
    pump(0.4)
    cs = ws.p["comps"]
    kept = (ws.panel is None and len(cs) == 3 and abs(cs[1]["P"] - 0.8) < 1e-12 and cs[2]["model"] == "2R"
            and abs(cs[2]["x"] - 15.0) < 1e-12 and abs(cs[2]["Rjb"] - 12.0) < 1e-12)
    tt = tree_text(ws, "comps")
    check("G3 Components panel: edit U2, add U3, switch it to the two-resistor model (fields follow), OK keeps",
          kept and block_state == (True, False) and two_state == (False, True) and "3," in tt,
          f"block: k / Rjc enabled {block_state}; 2R: {two_state}; kept {kept}; tree '{tt}'")
    # ---------------------------------------------------------------- G4 Heat Sink panel
    pan = open_group(ws, "sink")
    opts = [pan.custom.cb.itemData(i) for i in range(pan.custom.cb.count())]
    pan.w["fins"].setValue(5)
    pump(0.5)
    n_fins = len([a for a in actors(v, "sink:") if "fin" in a])
    run_x = {}
    for d in ("y", "x"):
        choose(pan, "fin_dir", d)
        pump(0.4)
        b = v.renderer.actors[next(a for a in actors(v, "sink:") if "fin" in a)].GetBounds()
        run_x[d] = b[1] - b[0] > b[3] - b[2]
        w.grab().save(os.path.join(OUT, f"g4_fins_{d}.png"))
    gap = "Clear gap between two fins" in pan._note.text()
    pan._ok()
    pump(0.4)
    tt = tree_text(ws, "sink")
    check("G4 Heat Sink panel: sits-on lists the components, 5 fins drawn while editing, along x and y, OK keeps",
          opts == ["none", "U1", "U2", "U3"] and n_fins == 5 and run_x == {"y": False, "x": True} and gap
          and ws.p["fins"] == 5 and ws.p["fin_dir"] == "x" and "5 fins" in tt,
          f"options {opts}; fins drawn {n_fins}; along x {run_x}; gap told {gap}; tree '{tt}'")
    # ---------------------------------------------------------------- G5 Cooling panel
    pan = open_group(ws, "cooling")
    nat = (not shown(pan, "U")) and (not shown(pan, "h_fixed")) and (not shown(pan, "edge_T"))
    choose(pan, "cooling", "forced")
    forced = shown(pan, "U") and not shown(pan, "h_fixed")
    choose(pan, "cooling", "fixed")
    fixed = shown(pan, "h_fixed") and not shown(pan, "U")
    choose(pan, "edge_hold", 1)
    held = shown(pan, "edge_T")
    choose(pan, "edge_hold", 0)
    choose(pan, "cooling", "forced")
    pan.w["U"].setValue(1.5)
    pan._ok()
    pump(0.3)
    tt = tree_text(ws, "cooling")
    check("G5 Cooling panel: only what applies is shown, OK keeps",
          nat and forced and fixed and held and ws.p["cooling"] == "forced" and abs(ws.p["U"] - 1.5) < 1e-12
          and "forced, 1.5 m/s" in tt, f"natural {nat}, forced {forced}, fixed {fixed}, held edges {held}; tree '{tt}'")
    # ---------------------------------------------------------------- G6 Mesh panel
    pan = open_group(ws, "mesh")
    pan.w["mesh_h"].setValue(4.0)
    pan._ok()
    pump(0.3)
    check("G6 Mesh panel: OK keeps", ws.panel is None and abs(ws.p["mesh_h"] - 4.0) < 1e-12, tree_text(ws, "mesh"))
    # ---------------------------------------------------------------- G7 refusals
    refused = []
    pan = open_group(ws, "comps")
    pan.custom.pick.setCurrentIndex(1)
    pump(0.2)
    pan.custom.w["x"].setValue(99.0)                     # U2 (6 mm long) off the board's edge
    pump(0.2)
    nw = sum(1 for m in msgs if m[0] == "warning")
    pan._ok()
    pump(0.3)
    refused.append(("component off the board", ws.panel is not None and abs(ws.p["comps"][1]["x"] - 82.0) < 1e-9
                    and sum(1 for m in msgs if m[0] == "warning") == nw + 1))
    if ws.panel is not None:
        ws.panel.done.emit(False)
    pump(0.2)
    pan = open_group(ws, "sink")
    pan.custom.cb.setCurrentIndex(pan.custom.cb.findData("U2"))   # on U2 (1.1 mm up with its pad), reaching over
    pan.w["sink_L"].setValue(90.0)                                   # U1, which is 1.2 mm high
    pan.w["sink_W"].setValue(70.0)
    pump(0.2)
    nw = sum(1 for m in msgs if m[0] == "warning")
    pan._ok()
    pump(0.3)
    refused.append(("heat sink hits another component", ws.panel is not None and abs(ws.p["sink_L"] - 30.0) < 1e-9
                    and ws.p["sink_on"] == "U1"
                    and sum(1 for m in msgs if m[0] == "warning") == nw + 1))
    if ws.panel is not None:
        ws.panel.done.emit(False)
    pump(0.2)
    pan = open_group(ws, "sink")
    choose(pan, "fin_dir", "y")                          # the air goes along x (G5)
    nw = sum(1 for m in msgs if m[0] == "warning")
    pan._ok()
    pump(0.3)
    refused.append(("fins across the forced air", ws.panel is not None and ws.p["fin_dir"] == "x"
                    and sum(1 for m in msgs if m[0] == "warning") == nw + 1 and "fins" in msgs[-1][1]))
    if ws.panel is not None:
        ws.panel.done.emit(False)
    pump(0.2)
    check("G7 refusals", all(r for _, r in refused), f"{refused}; last message {msgs[-1:]}")
    # ---------------------------------------------------------------- G8 the default study
    ws2 = w._new_param("electronics")
    pump(1.0)
    st, rp, views, graphs, msg, good = run_and_check(ws2, "g8_default")
    labels = [r[0] for r in ws2.out.get("rows", [])] if ws2.out else []
    want_rows = ["U1 junction", "U1 case", "U1 board under it", "U2 junction", "Highest temperature",
                 "Heat to the air from the board", "Heat to the air from the heat sink"]
    rows_ok = all(any(lab.startswith(x) for lab in labels) for x in want_rows)
    check("G8 default study: VERIFIED on three solvers, the table, views, graphs, CSV, report",
          st == "verified" and good and rows_ok and len(views) == 4 and len(graphs) == 2 and
          len(ws2.out.get("names", [])) == 3,
          f"{st}; solvers {ws2.out.get('names') if ws2.out else None}; views {views}; graphs {graphs}; {msg}")
    for lab, vals, sp, tol, _ in (ws2.out or {}).get("rows", []):
        print(f"    {lab}: " + ", ".join("-" if x is None else f"{x:.6g}" for x in vals) +
              ("" if sp is None else f"  (spread {sp:.2g} / {tol:g})"))
    say = " ".join((ws2.out or {}).get("notes", []))
    rep = os.path.join(OUT, "g8_default_report.html")
    rep = open(rep, encoding="utf-8").read() if os.path.exists(rep) else ""
    want_say = ["share the grid", "still air is an estimate", "10 to 30 %"]
    check("G8 what the agreement does not cover, under the verdict and in the report",
          all(x in say for x in want_say) and all(x in rep for x in want_say), say[:300])
    # ---------------------------------------------------------------- G9 the changed study
    st, rp, views, graphs, msg, good = run_and_check(ws, "g9_changed")
    check("G9 changed study (3 components, every layer meshed, forced air): VERIFIED",
          st == "verified" and good, f"{st}; {msg}")
    # ---------------------------------------------------------------- G10 reset
    ws.reset_all()
    pump(0.4)
    check("G10 Reset every value: the defaults again", len(ws.p["comps"]) == 2 and ws.p["board_model"] == "layers"
          and ws.p["cooling"] == "natural" and ws.p["fins"] == 7, tree_text(ws, "comps"))
    # ---------------------------------------------------------------- G11 conjugate refused for 2R packages
    pan = open_group(ws2, "cooling")
    choose(pan, "cooling", "conjugate")
    note = pan._note.text() if pan._note is not None else ""
    w.grab().save(os.path.join(OUT, "g11_conjugate.png"))
    nw = sum(1 for m in msgs if m[0] == "warning")
    pan._ok()
    pump(0.3)
    refused = ws2.panel is not None and ws2.p["cooling"] == "natural" and \
        sum(1 for m in msgs if m[0] == "warning") == nw + 1 and "two-resistor" in msgs[-1][1]
    if ws2.panel is not None:
        ws2.panel.done.emit(False)
    pump(0.2)
    check("G11 Cooling: conjugate (the air solved) explained, refused while a package is a two-resistor model",
          refused and "OpenFOAM" in note and "closed in a box" in note and "Radiation is not included" in note,
          f"refused {refused}; message {msgs[-1:]}")
    check("no unhandled exception", not crashes, f"{crashes}")
    print("\nALL PASS" if ok else "\nSOME FAILED")
    w._quiet_close = True
    for wsx in (ws, ws2):
        wsx.close()
    app.quit()
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
