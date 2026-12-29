"""Window test: what the program says about a composite part, and that the solved study is what it says (2026-12-25).

A block 10 x 8 x 6 mm of five plies [0/45/-45/90/30] (bench_laminate_ref.py, stack S: AS4/3501-6, NASA TM-107331 table III),
typed into the Composite panel line by line, is sheared through its thickness by 10 MPa. The exact displacement depends on
the order of the lines and on the sign of the angles, and the exact first-failure ratio on the automatic S23. Then:
the source of every preset, the composite's density, the study tree, the refusals (4-node elements, too many plies, a fabric
without its strengths through the thickness, no fibre direction, one strength alone), the sentences under the result for a
part that holds, a
part that fails and a part without strengths, the report, the mass, the mesh convergence check, a change of the study while
the result comes in, and a frequency study. Pictures in tests/_out/gui_composite_words.
Limits: displacement and ratio 0.1 % (the exact field lies in the element space); everything else is yes or no.
"""
import copy
import os
import sys
import time

os.environ.setdefault("SOLVERSTUDIO_SETTINGS", "SolverStudioTest")
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QLabel, QMessageBox  # noqa: E402

import bench_laminate_ref as ref  # noqa: E402
from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm, ortho  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "gui_composite_words")
os.makedirs(OUT, exist_ok=True)
TAU = 10.0
CASES = []


def case(name):
    def keep(f):
        CASES.append((name, f))
        return f
    return keep


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (
            msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])), QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.resize(1500, 950)
    w.show()
    st = sm.StructStudy(name="Stack", type="static", mesh_size=2.5, material=dict(ref.STEEL))
    geo = {"kind": "box", "path": "", "dims": {"x": 10.0, "y": 8.0, "z": 6.0}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "stack"))
    w._add(ws, st.name, "material")
    ok = [True]

    def check(name, good, text=""):
        ok[0] &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(cond, timeout):
        t0 = time.time()
        while not cond() and time.time() - t0 < timeout:
            app.processEvents()
            time.sleep(0.05)
        return cond()

    def words(widget):
        import html
        import re
        return html.unescape(" ".join(re.sub("<[^>]+>", " ", x.text()) for x in widget.findChildren(QLabel) if x.text()))

    def shot(widget, name, h=None):
        app.processEvents()
        if h:
            widget.resize(max(widget.width(), 430), h)
            app.processEvents()
        widget.grab().save(os.path.join(OUT, name + ".png"))

    def tree():
        ws._tree()
        out, todo = [], [ws.tree.topLevelItem(i) for i in range(ws.tree.topLevelItemCount())]
        while todo:
            it = todo.pop(0)
            out.append(it)
            todo += [it.child(i) for i in range(it.childCount())]
        return out

    def run():
        ws.close_results()
        msgs.clear()
        ws.run()
        pump(lambda: ws.results_panel is not None or any(m[0] == "warning" for m in msgs), 900)
        if ws.results_panel is None:
            raise RuntimeError(f"run failed: {msgs}")
        return ws.results_panel

    pump(lambda: ws.tess is not None, 300)

    # ------------------------------------------------------------------------------------------------- the panel
    @case("presets")
    def _():
        p = sw.CompositePanel(ws)
        ws.show_panel(p)
        p.on.setChecked(True)
        bad = []
        for i in range(1, p.preset.count()):
            p.preset.setCurrentIndex(i)
            app.processEvents()
            name, t = p.preset.currentText(), words(p)
            if not ("Typical values" in t and ("NASA" in t or "performance-composites" in t or "Handbook" in t)
                    and "density" in p.w and p.w["density"].value() > 100):
                bad.append(name)
            if "quasi-iso" in name:
                bad.append(name + " (a plain weave is not quasi-isotropic)")
        check("every preset names its source and brings its density", not bad and p.preset.count() >= 5, f"missing: {bad}")
        p.preset.setCurrentIndex(1)
        p.w["E1"].setValue(140.0)
        check("changed values are no longer called a preset's", "Your own values" in words(p))
        shot(p, "panel", 1500)

    @case("typed layup")
    def _():
        p = sw.CompositePanel(ws)
        ws.show_panel(p)
        p.on.setChecked(True)
        for k in p.w:
            p.w[k].setValue(ref.AS4[k])
        for wd, v in zip(p.d1 + p.d2, (1, 0, 0, 0, 1, 0)):
            wd.setValue(v)
        p.layup.setPlainText("1 0\n1.5 45\n1 -45\n1.5 90\n1 30")
        for k in ("Xt", "Xc", "Yt", "Yc", "S12"):
            p.sw[k].setValue(ref.AS4_S[k])
        app.processEvents()
        check("the panel shows the strength it fills in", "S23 56.57" in words(p) or "S23 56.6" in words(p), words(p)[-700:-420])
        shot(p, "panel_strengths", 1500)
        ws.apply_open_panel()
        check("layup stored in the order typed", st.ortho.get("layup") == ref.STACK and st.ortho.get("density") == 1600.0,
              str({k: st.ortho.get(k) for k in ("layup", "density")}))
        t = [it.text(0) for it in tree()]
        check("the study tree shows the composite", any("Composite: [0 / 45 / -45 / 90 / 30]" in x for x in t)
              and not any("Part (steel" in x for x in t), str(t[:4]))

    @case("strengths in part")
    def _():
        p = sw.CompositePanel(ws)
        ws.show_panel(p)
        for x in p.sw.values():
            x.setValue(0.0)
        p.sw["S23"].setValue(40.0)
        app.processEvents()
        live, said = words(p), ""
        try:
            p.apply()
        except ValueError as e:
            said = str(e)
        check("S23 typed alone is not dropped without a word", "enter all of Xt" in said and "Still needed for the check: Xt, Xc, "
              "Yt, Yc, S12" in live, f"on Apply: {said or 'nothing'}")
        check("and the study keeps what it had", st.ortho.get("Xt") == ref.AS4_S["Xt"], str(st.ortho.get("Xt")))
        p.done.emit(False)                           # Cancel: an open panel is applied by Run, which would refuse this one
        app.processEvents()

    # -------------------------------------------------------------------------------------------- the solved study
    f = ws.tess.find_face
    st.fixtures += [sm.Fixture("fixed", [f([0, 0, 0])]), sm.Fixture("fix_z", [f([0, 0, 6])] + [
        f(x) for x in ([-5, 0, 3], [5, 0, 3], [0, -4, 3], [0, 4, 3])])]
    st.loads += [sm.Load("force", [f([0, 0, 6])], TAU * 80.0, [1, 0, 0])]
    G13, G23 = ref.AS4["G13"] * 1e3, ref.AS4["G23"] * 1e3
    top = np.zeros(2)
    for h, a in ref.STACK:
        c, s = np.cos(np.radians(a)), np.sin(np.radians(a))
        top += h * TAU * np.array([c * c / G13 + s * s / G23, c * s * (1 / G13 - 1 / G23)])
    exact = min(ref.own_ratio(ref.to33([0, 0, 0, -np.sin(np.radians(a)) * TAU, np.cos(np.radians(a)) * TAU, 0]), ref.AS4_S)
                for _h, a in ref.STACK)

    @case("run")
    def _():
        ws._changed()
        rp = run()
        status, names, rows, worst = ws.verdict
        m, e = ws.mesh, {}
        on_top = m.nodes[:, 2] > 6 - 1e-6
        for r in ws.results:
            e[r.solver] = (np.abs(r.disp[on_top][:, :2] - top).max() / np.abs(top).max(), 1 / float(np.max(r.fidx)) / exact - 1)
        check("the typed plies, in their order, give the exact displacement and first-failure ratio", len(e) >= 2
              and status == "verified" and all(a < 1e-3 and abs(b) < 1e-3 for a, b in e.values()), f"exact {top.round(6)} mm, "
              f"{exact:.4f}: " + "; ".join(f"{s} {a * 100:.4f} %, {b * 100:+.4f} %" for s, (a, b) in e.items()) + f"; {status}")
        t = words(rp)
        check("the result says at what load the part fails", f"First failure is predicted at {exact:.3g} times these loads" in t
              and "delamination" in t, t[:600])
        shot(w, "result_holds")
        i = next(i for i in range(rp.field.count()) if rp.field.itemData(i) == "cf_idx")
        rp.field.setCurrentIndex(i)
        shot(w, "result_index")
        rep = rp.export_report(os.path.join(OUT, "stack.pdf"))
        h = os.path.join(OUT, "stack.html")
        t = open(h, encoding="utf-8", errors="replace").read() if rep and os.path.exists(h) else ""
        check("the report names the strengths used, the density and the first failure", "S23 56.57" in t and "1600 kg/m" in t
              and f"{exact:.3g} times these loads" in t)

    @case("changed while the result comes in")
    def _():
        payload = (ws.mesh, copy.deepcopy(ws.results), {})
        keep, before = copy.deepcopy(st.ortho), np.max(ws.results[0].fidx)
        st.ortho["layup"] = [list(x) for x in reversed(st.ortho["layup"])]
        st.ortho["S12"] = 20.0
        for r in payload[1]:
            r.fidx = None
        ws._run_done(payload, "")
        after = np.max(ws.results[0].fidx)
        st.ortho = keep
        check("the index belongs to the solved plies and strengths", abs(after / before - 1) < 1e-9, f"{before:.6g} -> {after:.6g}")

    @case("mesh convergence")
    def _():
        rp = ws.results_panel or run()
        rp.convergence_check(blocking=True)
        rows = {k: v for k, v, _r in ws.convergence["rows"]}
        k = next((k for k in rows if "strength ratio" in k), None)
        check("the mesh check follows the first failure too", k is not None and max(abs(x / exact - 1) for x in rows[k]) < 1e-3,
              f"{ {q: [round(x, 5) for x in v] for q, v in rows.items()} }")

    @case("a part that fails")
    def _():
        st.loads[0].value *= 10
        ws._changed()
        rp = run()
        t = words(rp)
        check("a part that fails is said to fail", "fails before the full load" in t and f"{exact / 10:.3g} times" in t, t[:500])
        shot(w, "result_fails")
        st.loads[0].value /= 10

    @case("no strengths")
    def _():
        keep = copy.deepcopy(st.ortho)
        for k in ("Xt", "Xc", "Yt", "Yc", "S12", "S23", "Zt", "Zc", "S13"):
            st.ortho.pop(k, None)
        ws._changed()
        rp = run()
        t = words(rp)
        check("without strengths the result says that it does not show whether the part holds",
              "No strengths are entered" in t, t[:500])
        rp.convergence_check(blocking=True)
        from solverstudio.modules.structural import convergence
        check("and the mesh check says that it followed the displacement only", "Only the displacement was followed" in
              convergence.summary(ws.convergence)[1], convergence.summary(ws.convergence)[1])
        st.ortho = keep

    @case("mass")
    def _():
        d = [x[2] for x in ws.mass_bodies()]
        check("the mass uses the composite's density", d == [1600.0], str(d))

    # ------------------------------------------------------------------------------------------------- refusals
    @case("refusals")
    def _():
        def said(what, **change):
            s = ws.study
            keep = {k: copy.deepcopy(getattr(s, k)) for k in ("ortho", "quadratic", "mesh_size", "type")}
            for k, v in change.items():
                setattr(s, k, v)
            issues, _names = ws.preflight()
            for k, v in keep.items():
                setattr(s, k, v)
            check(f"refused before the run: {what[0]}", any(what[1] in x for x in issues), str(issues)[:420])
        said(("4-node elements", "10-node elements"), quadratic=False)
        o = dict(copy.deepcopy(st.ortho), dir1=[0, 0, 0])
        said(("no fibre direction", "no direction"), ortho=o)
        o = {k: v for k, v in dict(st.ortho, **dict(list(ortho.PRESETS.items())[2][1])).items() if k != "layup"}
        said(("a fabric without strengths through its thickness", "Zt, Zc, S13"), ortho=o)
        # 16 plies of 0.125 mm in a plate 100 x 100 x 2 mm with the automatic element size
        g2 = {"kind": "box", "path": "", "dims": {"x": 100.0, "y": 100.0, "z": 2.0}, "scale_to_mm": 1.0}
        s2 = sm.StructStudy(name="Thin plies", type="static", material=dict(ref.STEEL), ortho=dict(
            ref.AS4, dir1=[1, 0, 0], dir2=[0, 1, 0], layup=[[0.125, a] for a in (0, 90) * 8]))
        ws2 = sw.StructuralWorkspace(s2, g2, os.path.join(OUT, "thin"))
        w._add(ws2, s2.name, "material")
        pump(lambda: ws2.tess is not None, 300)
        from solverstudio.core import mesher
        from solverstudio.modules.structural import laminate
        size = ws2.auto_mesh_size()
        n = laminate.estimate_tets(s2.ortho, ws2.tess, size) if hasattr(laminate, "estimate_tets") else 7 * 16e4 / size ** 2
        issues, _names = ws2.preflight()
        told = any("elements" in x for x in issues)
        check("16 thin plies: the automatic mesh fits, or the run is refused with a size that does", (n <= mesher.MAX_TETS)
              != told, f"automatic size {size:.3g} mm, about {n:,.0f} elements: {[x for x in issues if 'elements' in x]}")

    @case("frequency")
    def _():
        st.type, st.loads, st.n_modes = "frequency", [], 2
        ws._changed()
        rp = run()
        check("a frequency study says which density it used", "composite's density, 1600 kg/m" in words(rp), words(rp)[:500])
        shot(w, "result_frequency")
        st.ortho.pop("density", None)
        ws._changed()
        t = [it.toolTip(0) for it in tree()]
        check("without its own density the study material's is named", any("steel, 7850 kg/m" in x for x in t),
              str([x for x in t if "ensity" in x])[:300])

    @case("several parts")
    def _():
        p0 = sw.CompositePanel(ws)
        check("one part: no word about several", "parts get this material" not in words(p0))
        import types
        two = types.SimpleNamespace(**{k: getattr(ws.tess, k) for k in ("nodes",)}, bodies=[1, 2])
        keep, ws.tess = ws.tess, two
        try:
            t = words(sw.CompositePanel(ws))
        finally:
            ws.tess = keep
        check("several parts: one fibre direction for all is said", "All 2 parts get this material" in t)

    for name, f_ in CASES:
        try:
            f_()
        except Exception as e:  # noqa: BLE001 - one broken step must not hide the others
            import traceback
            traceback.print_exc()
            check(name, False, f"stopped: {type(e).__name__}: {e}")
    print("ALL PASS" if ok[0] else "SOME FAIL", flush=True)
    os._exit(0 if ok[0] else 1)


if __name__ == "__main__":
    main()
