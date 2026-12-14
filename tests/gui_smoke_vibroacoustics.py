"""GUI smoke: vibro-acoustics (close-out C9) through the real structural workspace.

G1 the study type is offered (New Study list, New Structural Study dialog); the workspace has Fluid and Plate in the
   toolbar; the Solvers panel lists scikit-fem and FEniCSx.
G2 interior: a 290 x 350 x 140 mm box ticked as the fluid (air) with a 1.5 mm aluminium plate on its top face
   (Fluid panel: preset, body tick, modes, sweep, probes; Plate panel: faces, thickness, edges, material, refinement);
   bad input refused (end < start, plate without faces, plate on a face that is not the fluid's); a pressure on the
   plate; run -> VERIFIED; every result field drawn for both solvers; the coupled modes within 1 % of the air-loaded
   plate computed by the bench (scikit-fem vs FEniCSx agree); the sweep graphs present; tree items (Fluid line, plate).
G3 exterior: an aluminium block in a fluid sphere made by the program ('Make a fluid sphere around the model'), the
   sphere's outer face hidden in the model view and radiating automatically, a force on the block, a directivity ring;
   run -> VERIFIED with radiated power and directivity in the table; graphs present.
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw, vibro_gui as vg  # noqa: E402
from solverstudio.modules.structural import model as sm, vibroacoustic as va  # noqa: E402
from solverstudio.core import materials, mesher  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_vibroacoustics")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])),
                                                                          QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    ok = True

    def report(tag, good, txt):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag}: {txt}  {'PASS' if good else 'FAIL'}", flush=True)

    def wait_tess(ws):
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 300:
            app.processEvents()
            time.sleep(0.05)
        return ws.tess is not None

    def run_wait(ws, tag):
        n0 = len(msgs)
        ws.run()
        t1 = time.time()
        while (ws.is_running() or ws.results_panel is None) and time.time() - t1 < 1500:
            app.processEvents()
            time.sleep(0.05)
            if not ws.is_running() and ws.run_status in ("failed", "stopped"):
                break
        print(f"  {tag}: {time.time() - t1:.1f} s, status {ws.run_status}, messages {msgs[n0:]}", flush=True)
        return ws.results_panel is not None

    def every_field(rp):
        n = 0
        for s in range(rp.solver.count()):
            rp.solver.setCurrentIndex(s)
            for i in range(rp.field.count()):
                rp.field.setCurrentIndex(i)
                app.processEvents()
                n += 1
        return n

    # ---- G1
    listed = any(k == "vibroacoustic" for _g, k, *_r in gm.CATALOG)
    d = sw.NewStructDialog(w, "vibroacoustic")
    in_dialog = d.type.findData("vibroacoustic") >= 0 and d.type.currentData() == "vibroacoustic"
    d.deleteLater()
    al = materials.Material("aluminium", 2700.0, 72.0, 0.3, 0, 0, 0).to_dict()
    st = sm.StructStudy(name="Plate cavity", type="vibroacoustic", material=al, n_modes=4)
    geo = {"kind": "box", "path": "", "dims": {"x": 290, "y": 350, "z": 140}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "cavity"))
    ws._quiet = True
    w._add(ws, st.name, "load")
    wait_tess(ws)
    acts = [a.text() for tb in ws.findChildren(sw.QToolBar) for a in tb.actions()]
    sp = sw.SolverPanel(ws)
    ws.show_panel(sp)
    app.processEvents()
    solver_rows = sorted(sp.checks)
    sp.apply()
    ws.close_panel()
    report("G1 offered", listed and in_dialog and "Fluid" in acts and "Plate" in acts and
           solver_rows == ["FEniCSx", "scikit-fem"],
           f"New Study list {listed}, dialog {in_dialog}, toolbar {acts}, solvers panel {solver_rows}")

    # ---- G2 interior
    st.mesh_size = 25.0
    top = ws.tess.find_face([0, 0, 140])
    side = ws.tess.find_face([145, 0, 70])
    p = vg.VibroPanel(ws)
    ws.show_panel(p)
    app.processEvents()
    p.preset.setCurrentIndex(p.preset.findData("air"))
    for i in range(p.bodies.count()):
        p.bodies.item(i).setCheckState(Qt.Checked)
    p.modes_on.setChecked(True)
    p.n.setValue(4)
    p.f0.setValue(130.0)
    p.f1.setValue(40.0)
    try:
        p.apply()
        refused_sweep = False
    except ValueError:
        refused_sweep = True
    p.f0.setValue(40.0)
    p.f1.setValue(160.0)
    p.nf.setValue(3)
    for wdg, x in zip(p.pr, (-50.0, 60.0, 70.0)):
        wdg.setValue(x)
    p.apply()
    ws.close_panel()
    pp = vg.PlatePanel(ws)
    ws.show_panel(pp)
    try:
        pp.apply()
        refused_nofaces = False
    except ValueError:
        refused_nofaces = True
    pp.faces.set_faces([top])
    pp.t.setValue(1.5)
    pp.edge.setCurrentIndex(pp.edge.findData("simply"))
    pp.refine.setValue(2)
    pp.apply()
    ws.close_panel()
    st.loads.append(sm.Load("pressure", [top], 1e-6, name="Pressure"))
    ws._tree()
    issues, names = ws.preflight()
    it = ws.tree.topLevelItem(0)
    tree_txt = [it.child(i).text(0) for i in range(it.childCount())]
    plates = va.settings(st)["plates"]
    report("G2 panels", refused_sweep and refused_nofaces and abs(st.sound_speed - 343.0) < 1e-9 and
           st.vibro.get("modes") and len(plates) == 1 and abs(plates[0]["thickness"] - 1.5) < 1e-12 and not issues
           and sorted(names) == ["FEniCSx", "scikit-fem"] and any(t.startswith("Fluid and sound") for t in tree_txt)
           and any(t.startswith("Plates") for t in tree_txt),
           f"end < start refused {refused_sweep}, plate without faces refused {refused_nofaces}, vibro {st.vibro}, "
           f"issues {issues}, solvers {names}, tree {tree_txt}")
    # a plate on a structure face is refused: make a study where the box is structure (nothing ticked)
    st_b = sm.StructStudy(name="x", type="vibroacoustic", material=al)
    st_b.vibro = {"fluid_bodies": [-1]}
    ws.study, keep = st_b, ws.study
    pb = vg.PlatePanel(ws)
    pb.faces.set_faces([side])
    try:
        pb.apply()
        refused_solidface = False
    except ValueError:
        refused_solidface = True
    pb.deleteLater()
    ws.study = keep
    report("G2 plate on a non-fluid face refused", refused_solidface, f"{refused_solidface}")
    good = run_wait(ws, "G2")
    if good:
        status, names_, rows, worst = ws.verdict
        rp = ws.results_panel
        n_drawn = every_field(rp)
        fr = [r.freqs for r in ws.results]
        good = (status == "verified" and len(names_) == 2 and n_drawn >= 2 * (2 * 4 + 2 * 3)
                and len(rp.va_plots) >= 3 and rp.va_lab is not None and len(fr[0]) == 4)
        report("G2 run", good, f"verdict {status} ({worst * 100:.3f} %), coupled modes {fr}, fields drawn {n_drawn}, "
                               f"graphs {len(rp.va_plots)}")
        w.grab().save(os.path.join(OUT, "g2_results.png"))
    else:
        report("G2 run", False, "no results")

    # ---- G3 exterior: block in a fluid sphere made by the program
    st3 = sm.StructStudy(name="Radiating block", type="vibroacoustic", material=al, n_modes=0, harm_zeta=0.02)
    geo3 = {"kind": "box", "path": "", "dims": {"x": 40, "y": 40, "z": 20}, "scale_to_mm": 1.0}
    ws3 = sw.StructuralWorkspace(st3, geo3, os.path.join(OUT, "block"))
    ws3._quiet = True
    w._add(ws3, st3.name, "load")
    wait_tess(ws3)
    p3 = vg.VibroPanel(ws3)
    ws3.show_panel(p3)
    p3.preset.setCurrentIndex(p3.preset.findData("air"))
    p3.enclose.setChecked(True)
    p3.enc_r.setValue(150.0)
    p3.f0.setValue(800.0)
    p3.f1.setValue(1600.0)
    p3.nf.setValue(2)
    for wdg, x in zip(p3.pr, (0.0, 0.0, 100.0)):
        wdg.setValue(x)
    p3.dr.setValue(110.0)
    for wdg, x in zip(p3.dax, (0.0, 0.0, 1.0)):
        wdg.setValue(x)
    for wdg, x in zip(p3.dref, (1.0, 0.0, 0.0)):
        wdg.setValue(x)
    p3.span.setValue(180.0)
    p3.step.setValue(45.0)
    p3.apply()
    ws3.close_panel()
    wait_tess(ws3)
    names3 = list(ws3.tess.body_names)
    hidden = va.enclose_faces(st3, ws3.tess)
    drawn = set(np.unique(ws3.viewer.surface.cell_data["face"]).tolist()) if ws3.viewer.surface is not None else set()
    st3.mesh_size = 40.0
    blk = [b for b, n in zip(ws3.tess.bodies, ws3.tess.body_names) if n != mesher.ENCLOSE_NAME][0]
    top3 = ws3.tess.find_face([0, 0, 20], body=blk)
    st3.loads.append(sm.Load("force", [top3], 10.0, direction=[0.0, 0.0, 1.0], name="Force"))
    issues3, n3 = ws3.preflight()
    report("G3 fluid sphere", mesher.ENCLOSE_NAME in names3 and len(hidden) == 1 and not (set(hidden) & drawn) and
           st3.vibro.get("enclose") and not issues3 and sorted(n3) == ["FEniCSx", "scikit-fem"],
           f"bodies {names3}, outer face {hidden} hidden {not (set(hidden) & drawn)}, issues {issues3}, solvers {n3}")
    good = run_wait(ws3, "G3")
    if good:
        status, names_, rows, worst = ws3.verdict
        keys = [k for k, _v, _s in rows]
        rp = ws3.results_panel
        n_drawn = every_field(rp)
        good = (status == "verified" and any(k.startswith("radiated power") for k in keys)
                and any(k.startswith("directivity") for k in keys) and len(rp.va_plots) >= 4)
        report("G3 run", good, f"verdict {status} ({worst * 100:.3f} %), {len(keys)} outputs, fields drawn {n_drawn}, "
                               f"graphs {len(rp.va_plots)}")
        w.grab().save(os.path.join(OUT, "g3_results.png"))
    else:
        report("G3 run", False, "no results")
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
