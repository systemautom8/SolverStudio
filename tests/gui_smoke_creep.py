"""GUI smoke: creep through the real workspace (request 2026-12-10, item 25 "ageing: creep ... with sourced rates").

A 10 x 10 x 50 mm bar on symmetry rollers under 200 MPa for 5 h, NAFEMS R0027 constants (A 3.125e-14 per hour, n 5,
E 200 GPa): exact stretch 50 (0.001 + 0.01 t) = 2.55 mm, creep strain 0.05.
  C1 Creep panel: 'Use the material's published creep law' fills 316 stainless at 550 degC (A 1.6e-34, n 11.8, the
     stiffness 140 GPa, its source and the stresses it was measured at)
  C1b at 600 degC nothing is filled in, the panel says that the law was measured at 550 degC only and the study does not
     start (until 2026-12-25 it ran with a warning in the panel); the law of 6061 follows the temperature; A = nan and a
     study without a law are refused
  C2 run: scikit-fem and CalculiX, VERIFIED; stretch and creep strain within 0.1 % of the closed form (the exact strain
     is uniform, so the mesh plays no part; until 2026-12-25 the limit was 2 % without a reason)
  C3 results: 'Displacement over time' with an hour slider; creep strain field
  C4 Actual view: the part at true scale with its shape before loading as an outline; caption names the solver, the
     law and what is not modelled
  C5 under the verdict: what the numbers do not say (the bar gets thinner, room-temperature stiffness, typed-in
     constants, nothing about breaking); with n = 12 the same strain would tear the bar, and the red box appears
  C6 the report says the law, its source, the time, the temperature, the stiffness and the same sentences
"""
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_creep")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    from solverstudio.gui import main as gm, structural_ws as sw
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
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

    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    # C1 the panel's library button, on a 316 study
    st316 = sm.StructStudy(name="Creep 316", type="creep", material=materials.get("AISI 316 Stainless, annealed").to_dict())
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 50}, "scale_to_mm": 1.0}
    ws1 = sw.StructuralWorkspace(st316, geo, os.path.join(OUT, "c316"))
    w._add(ws1, st316.name, "settings")
    pump(0.5)
    p = sw.CreepPanel(ws1)
    p.temp.setValue(550.0)
    p._library()
    filled = abs(float(p.A.text()) - 1.6e-34) < 1e-40 and abs(p.n.value() - 11.8) < 1e-9
    say = re.sub("<[^>]+>", " ", p.src.text())
    src_ok = "Mehmanparast" in say and "Measured at 256 to 336 MPa" in say and p.E.value() == 140.0
    p.resize(430, 640)
    p.show()
    pump(0.3)
    p.grab().save(os.path.join(OUT, "c1_panel_550.png"))
    p.apply()
    fine = st316.creep_A == 1.6e-34 and "Mehmanparast" in st316.creep_src and st316.creep_E == 140.0
    check("C1 Creep panel: the published 316 law at 550 C with its stiffness, source and stresses",
          filled and src_ok and fine,
          f"A {p.A.text()}, n {p.n.value():g}, E {p.E.value():g}; '{say[:200]}'")
    p.temp.setValue(600.0)                               # the law goes with the temperature by itself
    say = re.sub("<[^>]+>", " ", p.src.text())
    p.grab().save(os.path.join(OUT, "c1_panel_600.png"))
    p.apply()
    t0 = time.time()
    while ws1.tess is None and time.time() - t0 < 300:
        pump(0.1)
    msgs.clear()
    ws1.run()
    pump(0.3)
    told = " ".join(t for _k, t in msgs)
    check("C1b at 600 C: not filled in, said in the panel, and the study does not start",
          "550 °C only, not at 600 °C" in say and float(p.A.text()) == 1.6e-34 and "550 °C only, not at 600 °C" in told
          and ws1.results_panel is None, f"panel '{say[:150]}'; run '{told[:300]}'")
    msgs.clear()
    st6 = sm.StructStudy(name="Creep 6061", type="creep", material=materials.get("Aluminum 6061-T6").to_dict())
    ws1.study = st6
    p6 = sw.CreepPanel(ws1)
    p6.temp.setValue(250.0)
    p6._library()
    at = {}
    for T in (250.0, 300.0):
        p6.temp.setValue(T)
        c = materials.creep_law("Aluminum 6061-T6", T)
        at[T] = (abs(float(p6.A.text()) / c["A"] - 1) < 1e-5 and abs(p6.n.value() - c["n"]) < 1e-3,
                 abs(p6.E.value() - c["E"]) < 5e-3, float(p6.A.text()), p6.E.value())
    p6.A.setText("nan")
    try:
        p6.apply()
        nan = "taken"
    except ValueError as e:
        nan = str(e)
    a250, a300 = at[250.0][2:], at[300.0][2:]
    check("C1b the law of 6061 follows the temperature; A = nan is refused", all(a and b for a, b, *_r in at.values())
          and a300[0] > 5 * a250[0] and "positive number" in nan,
          f"A {a250[0]:.3g} and E {a250[1]:g} GPa at 250 C, {a300[0]:.3g} and {a300[1]:g} GPa at 300 C; nan: '{nan}'")
    ws1.study = st316
    st316.creep_T = 550.0                                # held in one direction only: said before the run
    face = next(f for f in ws1.tess.faces if np.ptp(ws1.tess.nodes[ws1.tess.face_tris([f])][..., 2]) < 1e-6)
    st316.fixtures, st316.loads = [sm.Fixture("roller", [face])], [sm.Load("force", [face], 100.0, [0, 0, 1])]
    issues, _names = ws1.preflight()
    check("C1c a part that the fixtures do not hold is not run",
          any("not held" in t and "slide along X" in t for t in issues), f"{issues}")
    st316.fixtures, st316.loads = [], []
    p.hide()
    ws1.dirty = False
    # C2 the NAFEMS bar run through the workspace
    mat = materials.Material("NAFEMS creep steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()
    st = sm.StructStudy(name="Creep bar", type="creep", material=mat, mesh_size=10.0)  # any mesh holds the exact field
    st.creep_A, st.creep_n, st.creep_m, st.creep_hours, st.creep_T = 3.125e-14, 5.0, 0.0, 5.0, 550.0
    st.creep_src = "NAFEMS R0027 test constants"
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "bar"))
    w._add(ws, st.name, "settings")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        pump(0.1)
    T = ws.tess
    lo, hi = T.nodes.min(0), T.nodes.max(0)
    faces = {}
    for f in T.faces:
        c = T.nodes[T.face_tris([f])].reshape(-1, 3)
        for ax in range(3):
            if np.all(np.abs(c[:, ax] - lo[ax]) < 1e-6):
                faces[("lo", ax)] = f
        if np.all(np.abs(c[:, 2] - hi[2]) < 1e-6):
            faces["top"] = f
    ztop = float(hi[2])
    st.fixtures = [sm.Fixture("roller", [faces[("lo", ax)]]) for ax in range(3)]
    st.loads = [sm.Load("force", [faces["top"]], 200.0 * 100.0, [0, 0, 1])]
    ws._changed()
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and not any(m[0] in ("warning", "critical") for m in msgs) and time.time() - t0 < 2400:
        pump(0.2)
    rp = ws.results_panel
    if rp is None:
        print("RUN FAILED", msgs)
        print("SOME FAIL")
        os._exit(1)
    status, names, rows, _worst = ws.verdict
    m = ws.mesh
    top = np.nonzero(np.abs(m.nodes[:, 2] - ztop) < 1e-6)[0]
    stretch = [float(np.mean(r.disp[top, 2])) for r in ws.results]
    ce = [float(np.max(r.ceeq)) for r in ws.results]
    check("C2 run: scikit-fem and CalculiX, VERIFIED; stretch and creep strain within 0.1 % of the closed form",
          status == "verified" and sorted(n.split()[0] for n in names) == ["CalculiX", "scikit-fem"]
          and all(abs(s / 2.55 - 1) < 0.001 for s in stretch) and all(abs(c / 0.05 - 1) < 0.001 for c in ce),
          f"{status} on {names}; stretch {[round(s, 5) for s in stretch]} (2.55); creep strain "
          f"{[round(c, 6) for c in ce]}")
    # C3 results
    rp.field.setCurrentIndex(rp.field.findData("creep_u"))
    rp.time.setValue(rp.time.maximum() // 2)
    pump(0.4)
    lab_mid = rp.time_lab.text()
    rp.field.setCurrentIndex(rp.field.findData("creep_e"))
    pump(0.4)
    check("C3 displacement over time with an hour slider; creep strain field", " h of " in lab_mid
          and rp.field.findData("creep_e") >= 0 and ws.viewer.scalar_bars, f"'{lab_mid}'")
    # C4 actual view
    rp.view.setCurrentIndex(rp.view.findData("actual"))
    rp.time.setValue(rp.time.maximum())
    pump(0.6)
    acts = [str(n) for n in ws.viewer.renderer.actors]
    cap = re.sub("<[^>]+>", "", rp.actual_lab.text())
    check("C4 Actual view: true scale with the outline before loading; caption names the solver and the law",
          "part" in acts and "before" in acts and "Computed by" in cap and "Not modelled" in cap and "NAFEMS" in cap,
          f"'{cap[:160]}'")
    w.grab().save(os.path.join(OUT, "c4_actual.png"))
    # C5 what the numbers do not say
    import copy
    note = re.sub("<[^>]+>", " ", rp.creep_labs[1].text()) if rp.creep_labs[1] else ""
    # n x strain = 0.25: -ln(0.75) / 0.25 = 1.151, 15 % more
    check("C5 the notes under the verdict", rp.creep_labs[0] is None and all(k in note for k in (
        "Keep in mind", "15 % more", "does not say when the part breaks", "typed in", "room temperature")),
          f"'{note[:400]}'")
    ran = ws._st_run
    ws._st_run = copy.deepcopy(ran)
    ws._st_run.creep_n = 12.0
    rp2 = sw.StructResultsPanel(ws)
    rp2.resize(430, 900)
    rp2.show()
    pump(0.4)
    rp2.grab().save(os.path.join(OUT, "c5_red_box.png"))
    red = re.sub("<[^>]+>", " ", rp2.creep_labs[0].text()) if rp2.creep_labs[0] else ""
    from PySide6.QtWidgets import QLabel
    ban = [next((q.text() for q in p_.findChildren(QLabel) if "olvers" in q.text() and ("largest difference" in q.text()
                 or "Closest to its limit" in q.text())),
                "") for p_ in (rp, rp2)]
    check("C5 the red box when the bar would tear, and no green VERIFIED over it", "Do not use these numbers" in red
          and "tears" in red and "VERIFIED" in ban[0] and "DO NOT USE YET" in ban[1] and "VERIFIED" not in ban[1],
          f"'{red[:300]}'; banners '{ban[0][:200]}' / '{ban[1][:200]}'")
    rp2.hide()
    ws._st_run = ran
    from solverstudio.gui import export
    doc = export.report_html(rp, [])
    with open(os.path.join(OUT, "c6_report.html"), "w", encoding="utf-8") as fh:
        fh.write(doc)
    txt = re.sub(r"\s+", " ", re.sub("<[^>]+>", " ", doc))
    check("C6 the report", all(k in txt for k in (
        "Creep law", "3.125e-14 q^5", "NAFEMS R0027 test constants", "Held for", "5 h at 550",
        "200 GPa (the value at room temperature)", "Keep in mind", "does not say when")),
          f"'{txt[txt.find('Creep law'):][:300]}'")
    ws.dirty = False
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
