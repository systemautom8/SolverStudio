"""GUI check of the 3-D free-surface study on CAD (solverstudio/gui/sph3d_ws.py), real windows, a short run.

S1 New Study > Free surface 3-D: the floating-box example opens, every body has a role from its name
S2 Bodies panel: roles and a floating body's density are kept; a solid thinner than 4 particle spacings is refused
S3 Run on every installed engine (DualSPHysics on the graphics card, SPlisHSPlasH): a verdict and a results panel
S4 results: the time slider moves the water and the box, Play shows Pause while it plays, a video is written
S5 the study is saved for the next start and comes back with its roles
"""
import os
import sys
import time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(ROOT, "tests", "_out", "gui_sph3d")
BAD, SAID = [], []


def check(tag, ok, text=""):
    print(f"{tag}: {text}  {'PASS' if ok else 'FAIL'}", flush=True)
    if not ok:
        BAD.append(tag)


def main():
    os.makedirs(OUT, exist_ok=True)
    app = QApplication.instance() or QApplication([])
    for f in ("information", "warning", "critical"):
        setattr(QMessageBox, f, staticmethod(lambda *a, **k: SAID.append(str(a[2]))))
    from solverstudio.gui.main import MainWindow
    from solverstudio.gui import sph3d_ws as S, recovery
    from solverstudio.modules.sph3d.model import Sph3dStudy

    def pump(cond, t=60):
        t0 = time.time()
        while time.time() - t0 < t and not cond():
            app.processEvents()
            time.sleep(0.02)
        return cond()
    w = MainWindow()
    w.resize(1400, 900)
    w.show()
    geo, st = S.example("floating", Sph3dStudy(name="Float test"))
    st.dp, st.t_end, st.out_dt = 12.0, 0.3, 0.05                    # coarse and short (50 mm walls >= 4 x 12)
    ws = S.Sph3dWorkspace(st, geo, os.path.join(OUT, "float"))
    w._add(ws, st.name, "velocity")
    pump(lambda: ws.tess is not None, 120)
    roles = {n: st.role(b).role for b, n in zip(ws.tess.bodies, ws.tess.body_names)}
    check("S1", roles.get("Water") == "fluid" and roles.get("Box") == "floating" and roles.get("Floor") == "wall",
          f"roles from the names {roles}")
    p = S.BodiesPanel(ws)
    ws.show_panel(p)
    box = next(r for r, b in enumerate(p.tags) if ws.tess.body_names[ws.tess.bodies.index(b)] == "Box")
    p.table.selectRow(box)
    p._select(box)
    p.density.setValue(600.0)
    p.apply()
    ws._panel_done(True)
    b_tag = p.tags[box]
    check("S2a", st.role(b_tag).density == 600.0, f"floating density kept: {st.role(b_tag).density}")
    st.bodies[str(b_tag)]["density"] = 500.0
    st.dp = 30.0                                                   # 50 mm walls < 4 x 30 mm: refused
    thin = [i for i in ws.issues() if "thick" in i]
    st.dp = 12.0
    check("S2b", bool(thin), f"a solid thinner than 4 spacings is refused: {thin[:1]}")
    eng = S.engines_available()
    ws.run()
    pump(lambda: not ws.is_running() and ws.run_status in ("done", "failed", "stopped"), 3600)
    check("S3", ws.run_status == "done" and ws.results_panel is not None and ws.verdict is not None,
          f"{ws.run_status}; verdict {ws.verdict[0] if ws.verdict else None} on {[r['engine'] for r in ws.results]} "
          f"(installed {len(eng)}); notes {getattr(ws, 'notes', [])}; said {SAID[-1:]}")
    rp = ws.results_panel
    if rp is not None:
        rp.slider.setValue(0)
        app.processEvents()
        a = rp.tlab.text()
        rp.slider.setValue(rp.slider.maximum())
        app.processEvents()
        b = rp.tlab.text()
        rp.play.setChecked(True)                                   # (from the last frame: starts again at 0)
        rewound = rp.slider.value() == 0
        pause = rp.play.toolTip() == "Pause"
        rp.play.setChecked(False)
        vid = rp.export_video(os.path.join(OUT, "float.mp4"))
        check("S4", a != b and rewound and pause and rp.play.toolTip() == "Play" and vid is not None
              and os.path.getsize(vid) > 2000, f"slider {a!r} -> {b!r}; Play at the end starts again: {rewound}; pause {pause}; video {vid}")
    rec = recovery.to_record(ws, st.name)
    ok = rec is not None and rec["kind"] == "sph3d"
    if ok:
        ws2 = recovery.restore(w, dict(rec, workdir=os.path.join(OUT, "restored")))
        pump(lambda: ws2.tess is not None, 120)
        ok = ws2.study.role(b_tag).role == "floating" and ws2.study.dp == st.dp
    check("S5", ok, "saved for the next start and restored with its roles")
    print("ALL PASS" if not BAD else f"SOME FAIL: {BAD}", flush=True)
    os._exit(1 if BAD else 0)


if __name__ == "__main__":
    main()
