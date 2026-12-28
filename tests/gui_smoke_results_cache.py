"""GUI smoke (close-out C2): a study opened again (restored after a restart) with nothing changed shows the results of
its last run at once - the same values and verdict - instead of solving again; any change solves again.

R1 run a static study (scikit-fem), then open the same study in the same folder again: results shown without a run,
   identical values and verdict, within a few seconds
R2 the same study with a changed load: nothing restored (the old results do not belong to it)
R3 the restored results panel draws (plot, slider)
R4 Save with a panel opened only to look keeps the results (review 2026-12-24: they were thrown away)
R5 Apply Material with the Results panel open closes the panel with the results (no IndexError afterwards)
R6 a cache this user's program did not write - a planted pickle, an old unsigned one, a signed one altered - is never
   unpickled: nothing runs, nothing is restored (review 2026-12-24: a study file can name any work folder)"""
import copy
import os
import shutil
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_results_cache")


def main():
    os.environ.setdefault("SOLVERSTUDIO_SETTINGS", "SolverStudioTest")      # (R4 saves: not the user's recent list)
    shutil.rmtree(OUT, ignore_errors=True)
    os.makedirs(OUT, exist_ok=True)
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append(_fn), QMessageBox.Ok)[1]))
    from solverstudio.gui import main as gm, structural_ws as sw
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(sec):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.01)

    def wait(cond, tmax):
        t0 = time.time()
        while not cond() and time.time() - t0 < tmax:
            pump(0.05)

    w = gm.MainWindow()
    w.resize(1400, 860)
    w.show()
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    wd = os.path.join(OUT, "study")
    st = sm.StructStudy(name="cache", type="static", material=materials.get(materials.DEFAULT).to_dict())
    ws = sw.StructuralWorkspace(st, geo, wd)
    ws.disabled = {"Kratos", "CalculiX", "FEniCSx", "Elmer"}
    w._add(ws, st.name, "load")
    wait(lambda: ws.tess is not None, 300)
    st.fixtures.append(sm.Fixture("fixed", [ws.tess.find_face([0, 0, 0])]))
    st.loads.append(sm.Load("force", [ws.tess.find_face([0, 0, 100])], 100.0, [0, -1, 0], "Force"))
    ws._changed()
    ws.run()
    wait(lambda: ws.results_panel is not None, 600)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        print("SOME FAIL")
        return 1
    v0, d0 = ws.verdict, np.asarray(ws.results[0].disp)
    # R1 the same study opened again in the same folder (as a restore after a restart does)
    st2 = copy.deepcopy(ws.study)
    t0 = time.time()
    ws2 = sw.StructuralWorkspace(st2, geo, wd)
    ws2.disabled = set(ws.disabled)
    w._add(ws2, st2.name + " (2)", "load")
    wait(lambda: ws2.results_panel is not None, 120)
    dt = time.time() - t0
    same = (ws2.results and np.array_equal(np.asarray(ws2.results[0].disp), d0) and ws2.verdict[0] == v0[0]
            and ws2.verdict[2] == v0[2])
    check("R1 opened again, nothing changed: the last results at once, identical", same and dt < 60 and
          ws2._guard is None, f"{dt:.1f} s, verdict {ws2.verdict[0] if ws2.verdict else None}")
    # R3
    rp = ws2.results_panel
    pump(0.5)
    img = np.asarray(ws2.viewer.screenshot(return_img=True)).astype(int)
    check("R3 the restored results draw", rp is not None and float(img.std()) > 5, f"image spread {float(img.std()):.1f}")
    # R2 a changed load: nothing restored
    st3 = copy.deepcopy(ws.study)
    st3.loads[0].value = 200.0
    ws3 = sw.StructuralWorkspace(st3, geo, wd)
    ws3.disabled = set(ws.disabled)
    w._add(ws3, st3.name + " (3)", "load")
    wait(lambda: ws3.tess is not None, 120)
    pump(1.0)
    check("R2 a changed load: the old results are not shown", not ws3.results and ws3.results_panel is None,
          f"results {len(ws3.results)}")
    # R4 Save with the Mesh panel open (looked at, nothing changed): the results stay
    from PySide6.QtWidgets import QFileDialog
    proj = os.path.join(OUT, "cache.ssproj")
    QFileDialog.getSaveFileName = staticmethod(lambda *a, **k: (proj, "study"))
    v_was, n_was = ws.verdict, len(ws.results)
    ws.show_panel(sw.MeshPanel(ws))
    saved = w.save_study(ws)
    check("R4 Save with a panel only looked at keeps the results", saved == proj and os.path.exists(proj)
          and n_was > 0 and len(ws.results) == n_was and ws.verdict == v_was and ws.panel is None,
          f"saved {saved}, results {len(ws.results)}, verdict {ws.verdict[0] if ws.verdict else None}")
    # R5 Apply Material while the Results panel is open
    ws.show_results()
    sw.MaterialDialog.exec = lambda self: sw.QDialog.Accepted
    ws.edit_material()
    pump(0.3)
    check("R5 Apply Material with Results open: the panel goes with the results", ws.results_panel is None
          and not ws.results, f"panel {ws.results_panel}, results {len(ws.results)}")
    # R6 caches this program did not write
    import pickle
    os.environ.pop("SS_CACHE_PLANTED", None)

    class Planted:
        def __reduce__(self):
            return (exec, ("import os; os.environ['SS_CACHE_PLANTED'] = 'ran'",))
    signed = open(os.path.join(wd, sw.StructuralWorkspace._RESULTS_CACHE), "rb").read()
    altered = bytearray(signed)
    altered[len(sw._CACHE_MAGIC) + 100] ^= 0x55
    kinds = {"planted": sw._CACHE_MAGIC + pickle.dumps({"key": "x", "results": [Planted()]}) + b"\0" * 32,
             "unsigned": pickle.dumps({"key": "x", "results": [Planted()]}), "altered": bytes(altered),
             "intact": signed}
    got = {}
    for k, blob in kinds.items():
        d6 = os.path.join(OUT, "cache_" + k)
        os.makedirs(d6, exist_ok=True)
        with open(os.path.join(d6, sw.StructuralWorkspace._RESULTS_CACHE), "wb") as fh:
            fh.write(blob)
        ws6 = sw.StructuralWorkspace(copy.deepcopy(ws2.study), geo, d6)
        ws6.disabled = set(ws.disabled)
        w._add(ws6, f"cache {k}", "load")
        wait(lambda: ws6.tess is not None, 120)
        pump(0.5)
        got[k] = (len(ws6.results), os.environ.get("SS_CACHE_PLANTED"))
    check("R6 a planted, an unsigned and an altered cache are never unpickled (the intact copy is restored)",
          all(got[k] == (0, None) for k in ("planted", "unsigned", "altered")) and got["intact"][0] > 0
          and got["intact"][1] is None, f"{got}")
    check("no warnings", not msgs, str(msgs))
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    code = main()
    sys.stdout.flush()
    os._exit(code)
