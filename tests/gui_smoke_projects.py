"""GUI smoke: study files - File > Open / Save / Save As / Recent (gui/projects.py), real windows.

J1 a static study (box) with a fixture and a force: Save Study writes a .ssproj (SolverStudio record, the fixture and
   the force in it); the window title names the file; Recent lists it
J2 closing the saved, unchanged study asks nothing; Open Study brings it back with the same material, fixture, force
J3 changed after saving: closing asks Save / Discard / Cancel - Cancel keeps the tab, Discard closes it
J4 a CAD study saved next to its STEP file, the folder copied elsewhere and the original CAD deleted: it opens from the
   copy (the CAD found next to the study file)
J5 the CAD file missing everywhere: the user is asked to locate it; the study opens with the located file
J6 a shell study (shell faces, thickness, analysis) and a parametric study (rotor) round-trip
J7 a file that is not a study, and one from a newer version: refused with a plain message, no crash
J8 the Start page offers Open Study and lists the recent studies; an unsaved study's close offers Save
J9 (review 2026-12-24) a study file naming another user's work folder, or a network folder, opens at once with a fresh
   work folder of this user's; a CAD study with ten faces is untouched after its geometry loads (nothing to save), and
   saved, closed and opened again it closes without asking
"""
import json
import os
import shutil
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QFileDialog, QPushButton  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_projects")


def main():
    shutil.rmtree(OUT, ignore_errors=True)
    os.makedirs(OUT, exist_ok=True)
    os.environ["SOLVERSTUDIO_RECOVERY"] = os.path.join(OUT, "recovery")
    os.environ["SOLVERSTUDIO_SETTINGS"] = "SolverStudioTest"                # not the user's recent list
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from PySide6.QtCore import QSettings
    QSettings("SolverStudioTest", "SolverStudio").remove("recent_studies")  # a clean recent list for the test
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    from solverstudio.gui import main as gm, structural_ws as sw, projects
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
    msgs, crashes = [], []
    answer = {"q": QMessageBox.Save}
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a))),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: (msgs.append(("question", str(a[2] if len(a) > 2 else a))),
                                                         answer["q"])[1])
    save_to = {"p": ""}
    open_from = {"p": ""}
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (save_to["p"], "study"))
    QFileDialog.getOpenFileName = staticmethod(lambda *a, **k: (open_from["p"], "study"))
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

    def wait_tess(ws):
        t0 = time.time()
        while getattr(ws, "tess", 1) is None and time.time() - t0 < 300:
            pump(0.1)

    def faces(ws):
        import numpy as np
        T = ws.tess
        fc = {f: T.nodes[T.face_tris([f])].reshape(-1, 3).mean(0) for f in T.faces}
        return lambda p: min(fc, key=lambda f: np.linalg.norm(fc[f] - np.asarray(p, float)))

    def tab_of(ws):
        for i in range(w.tabs.count()):
            if w.tabs.widget(i) is ws or getattr(w.tabs.widget(i), "inner", None) is ws:
                return i
        return -1

    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    # a study file whose work folder lies outside the projects folder opens with a fresh one inside it (review
    # 2026-12-24): those this test makes are removed at the end - only folders that were not there before
    had = set(os.listdir(projects.DEFAULT_DIR)) if os.path.isdir(projects.DEFAULT_DIR) else set()
    fresh = []
    real_open = w.open_study

    def open_study(p=None):
        t_ = real_open(p)
        inner_ = getattr(t_, "inner", t_)
        if isinstance(getattr(inner_, "workdir", None), str):
            fresh.append(inner_.workdir)
        return t_
    w.open_study = open_study
    mat = materials.get("AISI 316 Stainless, annealed").to_dict()
    st = sm.StructStudy(name="Bracket static", type="static", material=mat)
    ws = sw.StructuralWorkspace(st, {"kind": "box", "path": "", "dims": {"x": 100, "y": 20, "z": 10},
                                     "scale_to_mm": 1.0}, os.path.join(OUT, "ws1"))
    w._add(ws, st.name, "load")
    wait_tess(ws)
    near = faces(ws)
    st.fixtures = [sm.Fixture("fixed", [near([-50, 0, 5])], "Wall")]
    st.loads = [sm.Load("force", [near([50, 0, 5])], 250.0, [0, 0, -1], "Tip")]
    ws._changed()
    p1 = os.path.join(OUT, "studies", "bracket.ssproj")
    save_to["p"] = p1
    got = w.save_study()
    doc = json.load(open(p1, encoding="utf-8")) if os.path.exists(p1) else {}
    rec = doc.get("record", {})
    check("J1 Save writes the study; title names the file; Recent lists it",
          got == p1 and doc.get("app") == "SolverStudio" and rec.get("kind") == "struct"
          and rec["study"]["loads"][0]["value"] == 250.0 and rec["study"]["fixtures"][0]["name"] == "Wall"
          and "bracket.ssproj" in w.windowTitle() and projects.recent()[:1] == [p1],
          f"title '{w.windowTitle()}', recent {projects.recent()[:1]}")
    n0 = len(msgs)
    w.user_close_tab(tab_of(ws))
    pump(0.5)
    asked = [m for m in msgs[n0:] if m[0] == "question"]
    ws2 = w.open_study(p1)
    pump(0.5)
    wait_tess(ws2)
    st2 = ws2.study
    check("J2 closing unchanged asks nothing; Open restores it", not asked and st2.loads[0].value == 250.0
          and st2.fixtures[0].name == "Wall" and st2.material.get("name") == mat.get("name")
          and ws2._project_file == os.path.abspath(p1), f"asked {asked}")
    st2.loads[0].value = 300.0
    ws2._changed()
    answer["q"] = QMessageBox.Cancel
    w.user_close_tab(tab_of(ws2))
    pump(0.3)
    still = tab_of(ws2) >= 0
    answer["q"] = QMessageBox.Discard
    w.user_close_tab(tab_of(ws2))
    pump(0.5)
    gone = tab_of(ws2) < 0
    saved_val = json.load(open(p1, encoding="utf-8"))["record"]["study"]["loads"][0]["value"]
    check("J3 changed: Cancel keeps the tab, Discard closes without saving", still and gone and saved_val == 250.0,
          f"still {still}, gone {gone}, file value {saved_val}")
    # J4: a CAD study saved next to its STEP, the folder copied and the original CAD deleted
    import gmsh
    d1 = os.path.join(OUT, "proj_a")
    os.makedirs(d1, exist_ok=True)
    cad = os.path.join(d1, "plate.step")
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("p")
    gmsh.model.occ.addBox(0, 0, 0, 80, 30, 5)
    gmsh.model.occ.synchronize()
    gmsh.write(cad)
    gmsh.finalize()
    st3 = sm.StructStudy(name="Plate", type="static", material=mat)
    ws3 = sw.StructuralWorkspace(st3, {"kind": "file", "path": cad, "scale_to_mm": 1.0}, os.path.join(OUT, "ws3"))
    w._add(ws3, st3.name, "load")
    wait_tess(ws3)
    near3 = faces(ws3)
    st3.fixtures = [sm.Fixture("fixed", [near3([0, 15, 2.5])], "End")]
    st3.loads = [sm.Load("force", [near3([80, 15, 2.5])], 10.0, [0, 0, -1], "F")]
    ws3._changed()
    save_to["p"] = os.path.join(d1, "plate.ssproj")
    w.save_study()
    answer["q"] = QMessageBox.Discard
    w.user_close_tab(tab_of(ws3))
    pump(0.3)
    d2 = os.path.join(OUT, "proj_b")
    shutil.copytree(d1, d2)
    os.remove(cad)
    ws4 = w.open_study(os.path.join(d2, "plate.ssproj"))
    wait_tess(ws4)
    check("J4 the moved folder opens with its own CAD", ws4 is not None and os.path.normcase(ws4.geometry["path"]) ==
          os.path.normcase(os.path.join(d2, "plate.step")) and ws4.tess is not None,
          f"{ws4.geometry.get('path') if ws4 is not None else None}")
    answer["q"] = QMessageBox.Discard
    w.user_close_tab(tab_of(ws4))
    pump(0.3)
    # J5: the CAD gone everywhere -> asked to locate it
    d3 = os.path.join(OUT, "proj_c")
    shutil.copytree(d2, d3)
    os.remove(os.path.join(d2, "plate.step"))
    located = os.path.join(OUT, "elsewhere", "plate_v1.step")
    os.makedirs(os.path.dirname(located), exist_ok=True)
    shutil.move(os.path.join(d3, "plate.step"), located)
    open_from["p"] = located
    answer["q"] = QMessageBox.Yes
    ws5 = w.open_study(os.path.join(d3, "plate.ssproj"))
    wait_tess(ws5)
    check("J5 a missing CAD is located by the user", ws5 is not None and os.path.normcase(ws5.geometry["path"]) ==
          os.path.normcase(located) and len(ws5.study.loads) == 1)
    answer["q"] = QMessageBox.Discard
    if ws5 is not None:
        w.user_close_tab(tab_of(ws5))
    pump(0.3)
    # J6: a shell study and a parametric study
    st6 = sm.StructStudy(name="Shell strip", type="shell", material=mat,
                         shell={"kind": "shell", "faces": [6], "t": 2.0, "ref": "mid", "analysis": "frequency",
                                "n_modes": 4})
    ws6 = sw.StructuralWorkspace(st6, {"kind": "box", "path": "", "dims": {"x": 200, "y": 20, "z": 2},
                                       "scale_to_mm": 1.0}, os.path.join(OUT, "ws6"))
    w._add(ws6, st6.name, "material")
    wait_tess(ws6)
    save_to["p"] = os.path.join(OUT, "studies", "shell.ssproj")
    w.save_study()
    w.user_close_tab(tab_of(ws6))
    pump(0.3)
    ws6b = w.open_study(save_to["p"])
    from solverstudio.gui.systems_ws import SystemsWorkspace
    ws7 = SystemsWorkspace("rotor", workdir=os.path.join(OUT, "ws7"), name="Rotor 1")
    w._add(ws7, "Rotor 1", "settings")
    pump(0.5)
    k7 = next(iter(ws7.p))
    save_to["p"] = os.path.join(OUT, "studies", "rotor.ssproj")
    p7 = w.save_study()
    w.user_close_tab(tab_of(ws7))
    pump(0.3)
    ws7b = w.open_study(p7) if p7 else None
    check("J6 shell and parametric studies round-trip", ws6b is not None and ws6b.study.shell.get("t") == 2.0
          and ws6b.study.shell.get("analysis") == "frequency" and ws7b is not None and k7 in ws7b.p,
          f"shell {getattr(getattr(ws6b, 'study', None), 'shell', None)}; rotor file {p7}")
    # J7: not a study / newer version
    bad = os.path.join(OUT, "studies", "notes.ssproj")
    open(bad, "w").write("hello")
    newer = os.path.join(OUT, "studies", "future.ssproj")
    json.dump({"app": "SolverStudio", "format": 99, "version": "2030.1.1", "record": {"kind": "struct"}},
              open(newer, "w"))
    n0 = len(msgs)
    r1 = w.open_study(bad)
    r2 = w.open_study(newer)
    said = " | ".join(m[1] for m in msgs[n0:])
    check("J7 bad and newer files refused politely", r1 is None and r2 is None and "could not be read" in said
          and "newer SolverStudio" in said and not crashes, said[:200])
    # J8: Start page and the unsaved close
    for i in range(w.tabs.count() - 1, -1, -1):
        answer["q"] = QMessageBox.Discard
        w.user_close_tab(i)
        pump(0.2)
    pump(0.5)
    start = w.tabs.widget(0)
    btns = [b.text() for b in start.findChildren(QPushButton)] if start is not None else []
    st9 = sm.StructStudy(name="Unsaved", type="static", material=mat)
    ws9 = sw.StructuralWorkspace(st9, {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 10},
                                       "scale_to_mm": 1.0}, os.path.join(OUT, "ws9"))
    w._add(ws9, st9.name, "load")
    wait_tess(ws9)
    st9.loads = [sm.Load("gravity", [], 9.81, [0, 0, -1], "g")]
    ws9._changed()
    n0 = len(msgs)
    answer["q"] = QMessageBox.Cancel
    w.user_close_tab(tab_of(ws9))
    pump(0.3)
    q = [m[1] for m in msgs[n0:] if m[0] == "question"]
    check("J8 Start page: Open Study and recent studies; an unsaved study's close offers Save",
          any("Open Study" in b for b in btns) and any("bracket" in b for b in btns) and q and "Save" in q[0]
          and tab_of(ws9) >= 0, f"buttons {btns[:6]}; asked '{q[0][:80] if q else ''}'")
    # J9 foreign work folders; an untouched CAD study (ten faces: the face numbers sort differently as text)
    doc9 = json.load(open(p1, encoding="utf-8"))
    fresh_wd, t_open = [], []
    for k9, wd9 in (("alice", r"C:\Users\alice\Documents\SolverStudio Projects\Bracket_static"),
                    ("share", r"\\nowhere.invalid\share\study")):
        doc9["record"]["workdir"] = wd9
        p9 = os.path.join(OUT, "studies", f"from_{k9}.ssproj")
        with open(p9, "w", encoding="utf-8") as fh:
            json.dump(doc9, fh)
        t9 = time.time()
        ws9b = w.open_study(p9)
        t_open.append(time.time() - t9)
        wait_tess(ws9b)
        fresh_wd.append(ws9b is not None and os.path.normcase(ws9b.workdir).startswith(
            os.path.normcase(projects.DEFAULT_DIR)) and ws9b.tess is not None)
        answer["q"] = QMessageBox.Discard
        if ws9b is not None:
            w.user_close_tab(tab_of(ws9b))
        pump(0.3)
    import gmsh
    d4 = os.path.join(OUT, "proj_d")
    os.makedirs(d4, exist_ok=True)
    cad10 = os.path.join(d4, "holes.step")
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add("h")
    b10 = gmsh.model.occ.addBox(0, 0, 0, 80, 30, 5)
    holes = [gmsh.model.occ.addCylinder(x, 15, -1, 0, 0, 7, 3) for x in (12, 30, 50, 68)]
    gmsh.model.occ.cut([(3, b10)], [(3, h) for h in holes])
    gmsh.model.occ.synchronize()
    gmsh.write(cad10)
    gmsh.finalize()
    st10 = sm.StructStudy(name="Holes", type="static", material=mat)
    ws10 = sw.StructuralWorkspace(st10, {"kind": "file", "path": cad10, "scale_to_mm": 1.0}, os.path.join(OUT, "ws10"))
    w._add(ws10, st10.name, "load")
    wait_tess(ws10)
    pump(0.3)
    nf10 = len(ws10.tess.faces)
    untouched = not w._has_work(ws10)
    save_to["p"] = os.path.join(d4, "holes.ssproj")
    w.save_study(ws10)
    n0 = len(msgs)
    w.user_close_tab(tab_of(ws10))
    pump(0.3)
    ws11 = w.open_study(save_to["p"])
    wait_tess(ws11)
    pump(0.5)
    w.user_close_tab(tab_of(ws11))
    pump(0.3)
    asked = [m for m in msgs[n0:] if m[0] == "question"]
    check("J9 foreign work folders: fresh ones, at once; an untouched CAD study has nothing to save, reopened it closes "
          "without asking", all(fresh_wd) and max(t_open) < 20 and nf10 >= 10 and untouched and not asked
          and ws11 is not None and tab_of(ws11) < 0, f"fresh {fresh_wd}, open {[round(x, 1) for x in t_open]} s, "
          f"{nf10} faces, untouched {untouched}, asked {[m[1][:50] for m in asked]}")
    check("no crashes", not crashes, "; ".join(crashes)[:300])
    for i in range(w.tabs.count()):
        inner = getattr(w.tabs.widget(i), "inner", w.tabs.widget(i))
        inner.dirty = False
    base_ = os.path.normcase(os.path.abspath(projects.DEFAULT_DIR))
    for d_ in set(fresh):
        if os.path.normcase(os.path.dirname(os.path.abspath(d_))) == base_ and os.path.basename(d_) not in had:
            shutil.rmtree(d_, ignore_errors=True)
    print("ALL PASS" if ok else "SOME FAIL", flush=True)
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
