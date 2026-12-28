"""GUI smoke: Dynamics over time through the real workspace - steel cantilever 10 x 10 x 200 mm, 10 N step load on the
tip. Dynamics panel (apply / reopen round trip incl. damping), run on three solvers, verdict, peak against the beam
series of bench_dynamic (dynamic load factor ~2), time slider on both plots, history plot, video of the real
history, report with the peak stress."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
import bench_dynamic as bd  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_dynamic")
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
    in_catalog = any(c[1] == "dynamic" and c[4] is None for c in gm.CATALOG)
    st = sm.StructStudy(name="Tip step load", type="dynamic", material=bd.MAT, mesh_size=5.0)
    geo = {"kind": "box", "path": "", "dims": {"x": bd.B, "y": bd.H, "z": bd.LEN}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "beam"))
    w._add(ws, st.name, "graph")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    issues0, _ = ws.preflight()                        # nothing set yet: must ask for a fixture and a load
    p = sw.DynamicsPanel(ws)
    p.func.setCurrentIndex(p.func.findData("step"))
    p.tend.setValue(1.5 * bd.T1 * 1e3)
    p.nst.setValue(600)
    p.zeta.setValue(2.0)
    p.zf.setValue(bd.W[0] / 2 / np.pi)
    p.apply()
    p2 = sw.DynamicsPanel(ws)                          # reopen: the damping ratio and frequency come back
    round_trip = abs(p2.zeta.value() - 2.0) < 1e-3 and abs(p2.zf.value() - bd.W[0] / 2 / np.pi) < 0.01 and \
        abs(p2.tend.value() - 1.5 * bd.T1 * 1e3) < 1e-3
    p2.zeta.setValue(0.0)
    p2.apply()
    undamped = st.damp_alpha == 0 and st.damp_beta == 0
    f = ws.tess.find_face
    st.fixtures.append(sm.Fixture("fixed", [f([5, 5, 0])]))
    st.loads.append(sm.Load("force", [f([5, 5, bd.LEN])], bd.F, [1, 0, 0]))
    ws._changed()
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and not any(m[0] == "warning" for m in msgs) and time.time() - t0 < 1200:
        app.processEvents()
        time.sleep(0.05)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    rp = ws.results_panel
    r = ws.results[0]
    ref = bd.reference(st, sm.dyn_times(st))
    peak = float(np.abs(np.asarray(r.hist_u)[:, 0]).max())
    e = (peak - np.abs(ref).max()) / np.abs(ref).max() * 100
    labels = []
    for key in ("dyn_u", "dyn_vm"):
        rp.field.setCurrentIndex(rp.field.findData(key))
        for i in (0, rp.time.maximum() // 3, rp.time.maximum()):
            rp.time.setValue(i)
            app.processEvents()
        labels.append(rp.time_lab.text())
    rp.hist.repaint()
    shot = rp.hist.grab()
    shot.save(os.path.join(OUT, "history.png"))
    rp.field.setCurrentIndex(rp.field.findData("dyn_u"))
    vid = rp.export_video(os.path.join(OUT, "dynamic.mp4"))
    nfr = 0
    if vid:
        rd = imageio.get_reader(vid)
        nfr = sum(1 for _ in rd)
        rd.close()
    rep = rp.export_report(os.path.join(OUT, "dynamic_report.pdf"))
    html = open(os.path.splitext(rep)[0] + ".html", encoding="utf-8").read() if rep else ""
    ok = (in_catalog and len(issues0) >= 2 and round_trip and undamped and status == "verified" and len(names) == 3
          and abs(e) < 1.5 and rp.has_time and rp.hist is not None and not shot.isNull() and nfr == len(r.frames)
          and bool(rep) and "largest deflection" in html and not any(m[0] in ("warning", "critical") for m in msgs))
    print(f"catalog {in_catalog}; preflight issues before set-up {len(issues0)}; panel round trip {round_trip}; "
          f"verdict {status} on {len(names)} solvers (spread {worst * 100:.3f} %); peak {peak:.5f} mm (series "
          f"{np.abs(ref).max():.5f}, {e:+.2f} %); slider '{labels[0]}'; video {nfr} frames of {len(r.frames)}; "
          f"report {'ok' if rep else 'FAILED'}; messages {[m for m in msgs if m[0] != 'information']}; catalog {in_catalog}, undamped {undamped}, history "
          f"{rp.has_time and rp.hist is not None}, picture {not shot.isNull()}, 'largest deflection' in the report "
          f"{'largest deflection' in html}  "
          f"{'PASS' if ok else 'FAIL'}")
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
