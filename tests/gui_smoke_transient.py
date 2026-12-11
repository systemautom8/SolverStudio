"""GUI smoke: transient thermal through the real workspace - bar heated at both ends; Transient panel, run on three
solvers, verdict, time slider (centre temperature at 60 s vs the exact series), video of the real time history."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_transient")
os.makedirs(OUT, exist_ok=True)


def main():
    import imageio
    import numpy as np
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    st = sm.StructStudy(name="Heating bar", type="thermal", conductivity=50.0,
                        material=materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict())
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "bar"))
    w._add(ws, st.name, "settings")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    p = sw.TransientPanel(ws)
    p.on.setChecked(True)
    p.tend.setValue(60.0)
    p.nst.setValue(120)
    p.t0.setValue(20.0)
    p.cp.setValue(460.0)
    info = p.info.text()
    p.apply()
    f = ws.tess.find_face
    st.loads += [sm.Load("temperature", [f([0, 0, 0])], 120.0), sm.Load("temperature", [f([0, 0, 100])], 120.0)]
    ws._changed()
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and not any(m[0] == "warning" for m in msgs) and time.time() - t0 < 900:
        app.processEvents()
        time.sleep(0.05)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        return 1
    status, names, rows, worst = ws.verdict
    rp = ws.results_panel
    r = ws.results[0]
    exact = 120 - 100 * 4 / np.pi * sum((-1) ** n / (2 * n + 1) * np.exp(-(2 * n + 1) ** 2 * np.pi ** 2 * (50 / (7850 * 460.0)) * 60 / 0.01) for n in range(40))
    tc = float(np.min(r.frames[-1]))
    rp.time.setValue(rp.time.maximum() // 2)
    app.processEvents()
    lab_mid = rp.time_lab.text()
    vid = rp.export_video(os.path.join(OUT, "heating.mp4"))
    nfr = 0
    if vid:
        rd = imageio.get_reader(vid)
        nfr = sum(1 for _ in rd)
        rd.close()
    rep = rp.export_report(os.path.join(OUT, "heating_report.pdf"))
    ok = (status == "verified" and len(names) == 3 and rp.has_time and abs(tc - exact) < 1.0 and nfr == len(r.frames)
          and bool(rep) and "Diffusivity" in info)
    print(f"verdict {status} on {len(names)} solvers; centre T(60 s) {tc:.2f} C (exact {exact:.2f}); {len(r.frames)} frames, "
          f"slider '{lab_mid}', video {nfr} frames, report {'ok' if rep else 'FAILED'}  {'PASS' if ok else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
