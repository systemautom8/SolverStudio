"""Turnaround (close-out C2): the time from Run to the verified answer on screen, solvers one after another
(SOLVERSTUDIO_SERIAL=1, as before C2) and side by side, through the real main window. The answers must be the same to
the last digit; the times are written to tests/_out/perf_turnaround.json and printed as a table.

    python tests/perf_turnaround.py [static frequency thermal ...]
"""
import json
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "perf_turnaround")
os.makedirs(OUT, exist_ok=True)
CASES = ("static", "frequency", "thermal")


def main(types):
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append(_fn), QMessageBox.Ok)[1]))
    from solverstudio.gui import main as gm, structural_ws as sw
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials

    def _same(a, b, rtol=1e-9):
        """Same verdict, solvers and outputs, and every value equal to round-off: a solver's threads add in another
        order when several solvers share the cores (Kratos: 6e-12 relative, 2026-12-14), so not to the last digit. Rows
        that are a difference between solvers already (in %) are that round-off: equal to a millionth of the result."""
        if a[0] != b[0] or a[1] != b[1] or len(a[2]) != len(b[2]):
            return False
        for (na, va), (nb, vb) in zip(a[2], b[2]):
            if na != nb or len(va) != len(vb):
                return False
            floor = 1e-4 if "difference" in na and na.endswith("(%)") else 0.0
            for x, y in zip(va, vb):
                if (x is None) != (y is None) or (x is not None and abs(x - y) > max(rtol * max(abs(x), abs(y), 1e-300), floor)):
                    print(f"  not the same: {na}: {va} / {vb}", flush=True)
                    return False
        return True

    def pump(sec):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.01)

    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    table, ok = [], True
    for stype in types:
        got = {}
        for mode in ("serial", "side by side"):
            if mode == "serial":
                os.environ["SOLVERSTUDIO_SERIAL"] = "1"
            else:
                os.environ.pop("SOLVERSTUDIO_SERIAL", None)
            st = sm.StructStudy(name=f"{stype} {mode}", type=stype, material=materials.get(materials.DEFAULT).to_dict())
            ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, f"{stype}_{mode.replace(' ', '_')}"))
            w._add(ws, st.name, "load")
            t0 = time.time()
            while ws.tess is None and time.time() - t0 < 300:
                pump(0.05)
            st.fixtures.append(sm.Fixture("fixed", [ws.tess.find_face([0, 0, 0])]))
            if stype in ("static",):
                st.loads.append(sm.Load("force", [ws.tess.find_face([0, 0, 100])], 100.0, [0, -1, 0], "Force"))
            if stype == "thermal":
                st.fixtures = []
                st.loads.append(sm.Load("temperature", [ws.tess.find_face([0, 0, 0])], 100.0, [0, 0, 0], "Hot"))
                st.loads.append(sm.Load("temperature", [ws.tess.find_face([0, 0, 100])], 20.0, [0, 0, 0], "Cold"))
            ws._changed()
            t0 = time.time()
            ws.run()
            while ws.results_panel is None and time.time() - t0 < 3600:
                if getattr(ws, "run_status", None) in ("failed", "stopped"):
                    break
                pump(0.05)
            dt = time.time() - t0
            if ws.verdict is None:
                print(f"{stype} {mode}: no result ({getattr(ws, 'run_status', None)})")
                ok = False
                break
            status, names, rows, _w = ws.verdict
            got[mode] = (dt, status, names, [(r[0], [float(v) if v is not None else None for v in r[1]]) for r in rows])
            print(f"{stype:10s} {mode:13s} {dt:7.1f} s  {status}  {names}", flush=True)
            w.tabs.removeTab(w.tabs.indexOf(ws)) if hasattr(w, "tabs") else None
            pump(0.5)
        if len(got) == 2:
            same = _same(got["serial"][1:], got["side by side"][1:])
            sp = got["serial"][0] / max(got["side by side"][0], 1e-9)
            ok &= same
            table.append(dict(study=stype, serial_s=round(got["serial"][0], 1), side_by_side_s=round(got["side by side"][0], 1),
                              speedup=round(sp, 2), same_answers=same, verdict=got["serial"][1], solvers=got["serial"][2]))
            print(f"{stype}: serial {got['serial'][0]:.1f} s, side by side {got['side by side'][0]:.1f} s, x{sp:.2f}, "
                  f"same answers {same}  {'PASS' if same else 'FAIL'}", flush=True)
    json.dump(table, open(os.path.join(os.path.dirname(OUT), "perf_turnaround.json"), "w"), indent=1)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    code = main([a for a in sys.argv[1:]] or list(CASES))
    sys.stdout.flush()
    os._exit(code)
