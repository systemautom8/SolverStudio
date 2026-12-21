"""GUI checks of the defects found by the review of 2026-12-21 (docs/ISSUES_2026-12-21.md): real windows, no solver runs.

V1 Run applies the values typed into an open panel (structural, full-wave, 3-D magnetostatics share the code)
V2 a refused value stops the run and keeps the panel
V3 a solver that is not installed is not 'switched off'; switching every solver off is refused
V4 a geometry that cannot be loaded: panels and Run say why; a fluid sphere too small is taken back
V5 closing a tab with work in it asks first; an untouched one closes at once
V6 a changed set-up shows no old mesh in the tree
V7 a results file whose mesh was written again is not shown
"""
import os
import sys
import tempfile
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

BAD, SAID = [], []


def check(tag, ok, text):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)


def main():
    app = QApplication.instance() or QApplication([])
    answer = [QMessageBox.Cancel]
    for f in ("information", "warning", "critical"):
        setattr(QMessageBox, f, staticmethod(lambda *a, **k: SAID.append(str(a[2]))))
    QMessageBox.question = staticmethod(lambda *a, **k: (SAID.append(str(a[2])), answer[0])[1])
    from solverstudio.gui.main import MainWindow
    from solverstudio.gui import structural_ws as S, vibro_gui
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
    w = MainWindow()
    tmp = tempfile.mkdtemp(prefix="rev_gui_")

    def pump(cond, t=90):
        t0 = time.time()
        while time.time() - t0 < t and not cond():
            app.processEvents()
            time.sleep(0.02)
        return cond()

    def study(kind, name):
        st = sm.StructStudy(name=name, type=kind, material=materials.get("Aluminum 6061-T6").to_dict())
        ws = S.StructuralWorkspace(st, {"kind": "box", "path": "", "dims": {"x": 40, "y": 20, "z": 10}, "scale_to_mm": 1.0},
                                   os.path.join(tmp, name))
        w._add(ws, name, "load")
        assert pump(lambda: ws.tess is not None), "geometry not loaded"
        return ws
    ws = study("static", "V")

    class P(S.Panel):
        def __init__(self, main, value):
            super().__init__("Test", "load", main)
            self.main, self.value = main, value

        def apply(self):
            if self.value is None:
                raise ValueError("this value is refused")
            self.main.study.name = self.value
    ws.mesh = object()
    ws.show_panel(P(ws, "typed"))
    ok = ws.apply_open_panel()
    check("V1", ok and ws.study.name == "typed" and ws.panel is None, "values typed into an open panel are applied before a run")
    check("V6", ws.mesh is None, "a changed set-up drops the last run's mesh from the tree")
    ws.show_panel(P(ws, None))
    SAID.clear()
    ws.run()
    check("V2", ws.panel is not None and any("refused" in s for s in SAID) and not ws.is_running(), "a refused value stops the run, the panel stays")
    ws.close_panel()

    class C:
        def __init__(self, en, on):
            self.en, self.on = en, on

        def isEnabled(self):
            return self.en

        def isChecked(self):
            return self.on
    off = S.switched_off({"A": C(True, True), "B": C(False, False), "D": C(True, False)})
    try:
        S.switched_off({"A": C(True, False), "B": C(False, False)})
        none = False
    except ValueError:
        none = True
    check("V3", off == {"D"} and none, "not installed is not switched off; no solver at all is refused")

    va = study("vibroacoustic", "VA")
    SAID.clear()
    p = vibro_gui.VibroPanel(va)
    va.show_panel(p)
    p.enclose.setChecked(True)
    p.enc_r.setValue(1.0)
    p.apply()
    va.close_panel()
    pump(lambda: va.tess is not None and SAID)
    check("V4a", va.tess is not None and not va.geometry.get("enclose") and any("not made" in s for s in SAID),
          f"a fluid sphere smaller than the model is taken back ({SAID[-1:]})")
    va.tess, va.geo_error = None, "file not found"
    SAID.clear()
    va.show_panel(P(va, "x"))
    va.run()
    check("V4b", len(SAID) == 2 and all("file not found" in s for s in SAID), "no geometry: panels and Run say why")

    n = w.tabs.count()
    fresh = study("static", "Fresh")
    SAID.clear()
    w.user_close_tab(w.tabs.indexOf(fresh))
    check("V5a", w.tabs.count() == n and not SAID, "an untouched study closes at once")
    SAID.clear()
    w.user_close_tab(w.tabs.indexOf(ws))
    check("V5b", w.tabs.count() == n and any("no project file" in s for s in SAID), "a changed study asks first; Cancel keeps it")
    answer[0] = QMessageBox.Close
    w.user_close_tab(w.tabs.indexOf(ws))
    check("V5c", w.tabs.count() == n - 1, "Close closes it")

    a = os.path.join(tmp, "m.bin")
    open(a, "wb").write(b"1")
    i1 = S.file_id(a)
    open(a, "wb").write(b"2")
    check("V7", i1 != S.file_id(a), "a mesh file written again is told apart")
    print("ALL PASS" if not BAD else f"SOME FAIL: {BAD}", flush=True)
    os._exit(1 if BAD else 0)


if __name__ == "__main__":
    main()
