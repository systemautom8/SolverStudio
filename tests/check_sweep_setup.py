"""A Design Study must solve what Run solves, offer only results the study has, and refuse what it cannot repeat.

U1 a study it cannot repeat (an unknown type, a crack, a two-way flow coupling) is refused by name, before any mesh
U2 every result offered as a target before a run is one the solvers return: static, frequency, buckling, thermal,
   thermal stress, fatigue and the three shell analyses, each solved once on a coarse mesh (until 2026-12-25 a study
   that had not been run offered "max von Mises stress (MPa)", which no static study returned; now the design study
   works it out itself)
U3 a target the study does not have is refused after one solve, naming the results there are (before: after two solves,
   without them)
G1 the same mesh and the same numbers as Run in the real window: a cylinder with the curvature mesher and a smallest
   element, a box of hexahedra, adaptive refinement. Limits: every node the same (1e-9 mm), the largest displacement and
   the reaction force to 1e-9 of themselves (the same solver on the same mesh; until 2026-12-25 the design study
   made another mesh in all three cases)
G2 the dialog: the target list before a run, what to know about a stress on it, and the refusal of a study with a crack in words

    python tests/check_sweep_setup.py [U G]      (default: both; one solver is enough here: scikit-fem, CalculiX for
                                                  the hexahedra)
"""
import copy
import os
import shutil
import sys
import time

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ["SOLVERSTUDIO_SETTINGS"] = "SolverStudioTest"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import numpy as np  # noqa: E402

from solverstudio.modules import sweep as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "sweep_setup")
ONE = "scikit-fem"
STEEL = {"E": 200.0, "nu": 0.3, "density": 7850.0, "yield_mpa": 250.0, "name": "Steel"}
fails, tests = [], 0


def check(name, good, text=""):
    global tests
    tests += 1
    if not good:
        fails.append(name.split()[0])
    print(f"{'PASS' if good else 'FAIL'}  {name}: {text}", flush=True)
    return bool(good)


def part_u():
    from tests.bench_shells_cad import face_centres, near
    geo = {"kind": "box", "dims": {"x": 60, "y": 10, "z": 10}}
    F = face_centres(geo)
    x0, x1 = near(F, [-30, 0, 5]), near(F, [30, 0, 5])
    fix, pull = [sm.Fixture("fixed", [x0])], [sm.Load("force", [x1], 100.0, [0, 0, -1], "Force")]

    def study(kind, **kw):
        kw = dict(dict(material=STEEL, mesh_size=6.0, fixtures=fix, loads=pull), **kw)
        return sm.StructStudy(name=kind, type=kind, **kw)
    # ---- U1
    asked = {"a type it does not know": (study("contact"), "contact"),
             "a crack": (study("static", crack={"model": "embedded", "c": 1.0, "a": 1.0}), "crack"),
             "a flow in both directions": (study("static", fsi={"flow_project": "x.flow"}), "flow")}
    for name, (st, word) in asked.items():
        said = sw.refusal(st) if hasattr(sw, "refusal") else ""
        d = os.path.join(OUT, "refused")
        shutil.rmtree(d, ignore_errors=True)
        row = sw.sweep(st, geo, "mesh_size", [6.0], d)[0] if said else {"error": None}
        meshed = os.path.isdir(d) and any(f.endswith((".npz", ".msh")) for _r, _d, fs in os.walk(d) for f in fs)
        check(f"U1 {name} is refused before any mesh", word in said and bool(row["error"]) and not meshed,
              f"'{said}'; meshed {meshed}")
    check("U1 an ordinary static study is not refused", hasattr(sw, "refusal") and sw.refusal(study("static")) == "")
    # ---- U2
    ends = [sm.Load("temperature", [x0], 20.0, name="Cold"), sm.Load("temperature", [x1], 120.0, name="Hot")]
    down = [sm.Load("force", [x1], 100.0, [-1, 0, 0], "Push")]
    gs = {"kind": "box", "dims": {"x": 100, "y": 20, "z": 2}}
    Fs = face_centres(gs)
    top, s0, s1 = near(Fs, [0, 0, 2]), near(Fs, [-50, 0, 1]), near(Fs, [50, 0, 1])

    def shell(analysis, d):
        return sm.StructStudy(name="shell " + analysis, type="shell", material=STEEL, mesh_size=5.0,
                              shell={"kind": "shell", "faces": [top], "t": 2.0, "ref": "surface", "analysis": analysis,
                                     "n_modes": 3},
                              fixtures=[sm.Fixture("fixed", [s0])], loads=[sm.Load("force", [s1], 1.0, d, "F")])
    cases = [(study("static"), geo), (study("frequency", loads=[], n_modes=3), geo),
             (study("buckling", loads=down, n_modes=3), geo), (study("thermal", fixtures=[], loads=ends), geo),
             (study("thermal_stress", loads=ends), geo), (study("fatigue", material=dict(STEEL, uts_mpa=400.0)), geo), (shell("static", [0, 0, -1]), gs),
             (shell("frequency", [0, 0, -1]), gs), (shell("buckling", [-1, 0, 0]), gs)]
    for st, g in cases:
        offered = sw.output_names(st) if hasattr(sw, "output_names") else ["max von Mises stress (MPa)"]
        from solverstudio.modules.structural import solvers
        name = ONE if ONE in solvers.available_for(st) else solvers.available_for(st)[0]
        _m, res, _v = sw.run_once(st, g, os.path.join(OUT, "u2_" + st.name.replace(" ", "_")), names=[name])
        got = list(sm.key_outputs(st, res[0])) + (
            list(sw._stresses(st, _m, res)[0]) if st.type in ("static", "thermal_stress") else [])
        check(f"U2 {st.name}: every target offered is a result", bool(offered) and set(offered) <= set(got),
              f"offered {offered}; {name} gives {list(got)}")
    # ---- U3
    said, n = "", []
    disabled = [x for x in solvers.available_for(study("static")) if x != ONE]
    try:
        sw.search(study("static"), geo, "load:0", 50.0, 200.0, "largest strain (%)", 10.0,
                  os.path.join(OUT, "u3"), log=lambda s: n.append(s) if s.startswith("Value") else None,
                  disabled=disabled)
    except RuntimeError as e:
        said = str(e)
    check("U3 a target the study does not have is refused after one solve at most", len(n) <= 1 and "is not a result" in said
          and "max displacement (mm)" in said, f"{len(n)} solve(s); '{said}'")


def part_g():
    from PySide6.QtCore import Qt
    from PySide6.QtWidgets import QApplication, QMessageBox
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv[:1])
    if app.platformName() == "offscreen":       # (Qt finds no fonts there on Windows: every letter would be a box)
        from PySide6.QtGui import QFont, QFontDatabase
        for f in ("segoeui.ttf", "segoeuib.ttf", "seguisym.ttf"):
            QFontDatabase.addApplicationFont(os.path.join(os.environ.get("WINDIR", "C:/Windows"), "Fonts", f))
        app.setFont(QFont("Segoe UI", 9))
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    from solverstudio.gui import main as gm, structural_ws as ws_mod
    from solverstudio.modules.structural import solvers
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(
            lambda *a, **k: (msgs.append(str(a[2] if len(a) > 2 else a)), QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    sys.excepthook = lambda t, v, tb: crashes.append(f"{t.__name__}: {v}")

    def pump(sec=0.1):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.01)
    w = gm.MainWindow()
    w.resize(1400, 900)
    w.show()
    cyl = {"kind": "cylinder", "path": "", "dims": {"r": 10, "h": 40}, "scale_to_mm": 1.0}
    box = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 40}, "scale_to_mm": 1.0}
    cases = [("curvature mesher, smallest element 1 mm", cyl,
              dict(mesh_size=8.0, mesher="curvature", mesh_min=1.0, mesh_circle=24)),
             ("hexahedra", box, dict(mesh_size=5.0, element="hex")),
             ("adaptive refinement", box, dict(mesh_size=8.0, adaptive=True, adapt_target=3.0, adapt_passes=1))]
    ws = None
    for name, geo, kw in cases:
        one = "CalculiX" if "element" in kw else ONE        # (scikit-fem takes tetrahedra only)
        st = sm.StructStudy(name=name[:20], type="static", material=dict(STEEL), **kw)
        wd = os.path.join(OUT, "g_" + name.split()[0])
        shutil.rmtree(wd, ignore_errors=True)
        ws = ws_mod.StructuralWorkspace(st, copy.deepcopy(geo), os.path.join(wd, "run"))
        w._add(ws, st.name, "load")
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 120:
            pump()
        T = ws.tess
        fc = {f: T.nodes[T.face_tris([f])].reshape(-1, 3).mean(0) for f in T.faces}
        ends = sorted(fc, key=lambda f: fc[f][2])
        st.fixtures = [sm.Fixture("fixed", [ends[0]])]
        st.loads = [sm.Load("force", [ends[-1]], 100.0, [1, 0, 0], "Force")]
        ws.disabled = {n for n in solvers.available_for(st) if n != one}
        ws._changed()
        ws.run()
        t0 = time.time()
        while ws.is_running() and time.time() - t0 < 300:
            pump()
        pump(0.3)
        if not ws.results or ws.mesh is None:
            check(f"G1 {name}", False, f"Run gave no result: {getattr(ws, 'not_run', None)} {msgs[-1:]}")
            continue
        a, mesh = sm.key_outputs(st, ws.results[0]), np.asarray(ws.mesh.nodes)
        m, res, _v = sw.run_once(st, geo, os.path.join(wd, "design"), names=[one])
        b, mine = sm.key_outputs(st, res[0]), np.asarray(m.nodes)
        same = mesh.shape == mine.shape and float(np.abs(mesh - mine).max()) <= 1e-9
        keys = ("max displacement (mm)", "reaction force (N)")
        off = max(abs(a[k] - b[k]) / abs(a[k]) for k in keys)
        check(f"G1 {name}: the design study solves Run's mesh", same and off <= 1e-9,
              f"nodes {len(mesh)} and {len(mine)}, largest displacement {a[keys[0]]:.8g} and {b[keys[0]]:.8g} mm, "
              f"largest difference {off:.1e}")
    # ---- G2 the dialog of a study that has not been run
    st = ws.study
    ws.results = []
    from solverstudio.gui import sweep_gui
    d = sweep_gui.DesignStudyDialog(ws)
    d.mode_find.setChecked(True)
    d.show()
    pump(0.2)
    names = [d.output.itemText(i) for i in range(d.output.count())]
    d.output.setCurrentIndex(max(d.output.findText(sw.STRESS), 0))
    note = d.out_note.text() if hasattr(d, "out_note") else ""
    d.grab().save(os.path.join(OUT, "dialog.png"))
    check("G2 the targets of a static study, and what to know about a stress",
          names == ["max displacement (mm)", sw.STRESS, sw.STRESS_FAR, "reaction force (N)"] and not d.output.isEditable()
          and "Take care" in note, f"{names}; '{note}'")
    st.crack = {"model": "embedded", "plane": "xy", "center": [0, 0, 20], "dir": [1, 0, 0], "c": 2.0, "a": 2.0}
    ws.preflight = lambda: ([], [])             # (this check is about the design study's own refusal)
    msgs.clear()
    d.run()
    started = d.guard is not None
    if started:
        d.guard.stop()
        pump(0.5)
    check("G2 a study with a crack is refused in words", not started and any("has a crack" in t for t in msgs),
          f"started {started}; {msgs}")
    st.crack = {}
    d.close()
    check("G no crash in the window", not crashes, str(crashes)[:500])


def end(code):
    """End now. (os._exit lets every loaded library clean up first: with Qt, VTK and the optimisers in one process that
    never came to an end on 2026-12-25, and the finished test sat there until its time limit.)"""
    import ctypes
    if os.name == "nt":
        k = ctypes.WinDLL("kernel32")
        k.TerminateProcess(ctypes.c_void_p(k.GetCurrentProcess()), code)
    os._exit(code)


def main():
    parts = [a.upper() for a in sys.argv[1:]] or ["U", "G"]
    os.makedirs(OUT, exist_ok=True)
    os.environ["SOLVERSTUDIO_RECOVERY"] = os.path.join(OUT, "recovery")
    import traceback
    for k, f in (("U", part_u), ("G", part_g)):
        if k in parts:
            t0 = time.time()
            try:
                f()
            except Exception as e:  # noqa: BLE001 - a part that cannot run is a failed part, the next one still runs
                traceback.print_exc()
                check(f"{k}  part {k} ran to its end", False, f"{type(e).__name__}: {e}")
            print(f"      ({time.time() - t0:.0f} s)", flush=True)
    print(f"\n{tests - len(fails)} of {tests} passed" + (f"; FAILED: {fails}" if fails else " - ALL PASS"), flush=True)
    end(1 if fails else 0)


if __name__ == "__main__":
    main()
