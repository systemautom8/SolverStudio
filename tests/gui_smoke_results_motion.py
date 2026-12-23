"""GUI smoke (user 2026-12-13: "the slider is not smooth, the video cannot be seen in the software"):
M1 the deformation slider, dragged, moves the drawn shape in place - fast, and exactly (pixel for pixel) the shape a
   full redraw draws at that scale;
M2 Play Animation plays the result in the window (no file): it starts at once, runs at ~16 frames a second, the
   frames change, and a frame at full load and one at half load are pixel for pixel what a full redraw draws there;
M3 Stop returns to the plot; the section view cuts the plot.
Static study, a 20 x 10 x 100 mm bar, quadratic tetrahedra (subdivided faces), scikit-fem."""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_results_motion")
os.makedirs(OUT, exist_ok=True)


def main():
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

    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    geo = {"kind": "box", "path": "", "dims": {"x": 20, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    st = sm.StructStudy(name="motion", type="static", material=materials.get(materials.DEFAULT).to_dict())
    ws = sw.StructuralWorkspace(st, geo, OUT)
    w._add(ws, st.name, "load")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        pump(0.05)
    st.fixtures.append(sm.Fixture("fixed", [ws.tess.find_face([0, 0, 0])]))
    st.loads.append(sm.Load("force", [ws.tess.find_face([0, 0, 100])], 100.0, [0, -1, 0], "Force"))
    ws.disabled = {"Kratos", "CalculiX", "FEniCSx", "Elmer"}
    ws._changed()
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and time.time() - t0 < 600:
        pump(0.05)
    rp = ws.results_panel
    if rp is None:
        print("RUN FAILED", msgs)
        print("SOME FAIL")
        return 1
    pump(0.5)
    shot = lambda: np.asarray(ws.viewer.screenshot(return_img=True)).astype(int)      # noqa: E731
    # M1
    rp.scale.setSliderDown(True)
    steps = []
    for _ in range(6):
        t = time.time()
        rp.scale.setValue(rp.scale.value() - 4)
        app.processEvents()
        steps.append((time.time() - t) * 1000)
    pump(0.3)                       # (the viewer renders on the next event-loop turn)
    a = shot()
    from PIL import Image
    Image.fromarray(a.astype("uint8")).save(os.path.join(OUT, "m1_drag.png"))
    rp.scale.setSliderDown(False)
    rp.redraw()
    pump(0.3)
    b = shot()
    Image.fromarray(b.astype("uint8")).save(os.path.join(OUT, "m1_full.png"))
    Image.fromarray((np.abs(a - b).sum(2) > 30).astype("uint8") * 255).save(os.path.join(OUT, "m1_diff.png"))
    check("M1 slider drag: in place, as a full redraw", max(steps[1:]) < 150 and float(np.abs(a - b).mean()) < 0.01,      # (rounding: a few edge pixels)
          f"steps {[round(x) for x in steps]} ms, pixel difference {float(np.abs(a - b).mean()):.3f}")
    # M2
    ref = shot()
    t = time.time()
    rp.play_btn.setChecked(True)
    playing_shows_pause = rp.play_btn.text().strip() == "Pause" and rp.play_btn.toolTip() == "Pause"
    app.processEvents()
    t_start = (time.time() - t) * 1000
    pics = []
    for _ in range(3):
        pump(0.6)
        pics.append(shot())
    n0, t1 = rp._frame_i, time.time()
    pump(2.0)
    fps = (rp._frame_i - n0) / (time.time() - t1)
    moving = [float(np.abs(pics[0] - x).mean()) for x in pics[1:]]
    fac = rp._frames[3] if rp._frames and rp._frames[0] == "lazy" else None
    exact = []
    if fac is not None:
        rp._play_timer.stop()
        for target in (1.0, 0.5):
            k = min(range(len(fac)), key=lambda i: abs(fac[i] - target))
            rp._frame_i = k
            rp._play_step()
            app.processEvents()
            p_img = shot()
            rp._anim = fac[k]
            rp._capture = False
            rp.redraw()
            app.processEvents()
            r_img = shot()
            rp._anim = None
            rp._frames = None
            rp.play_btn.setChecked(False)
            app.processEvents()
            rp.play_btn.setChecked(True)
            app.processEvents()
            rp._play_timer.stop()
            exact.append(float(np.abs(p_img - r_img).mean()))
    check("M2 Play Animation in the window (the button shows Pause while it plays)", playing_shows_pause and t_start < 500 and fps > 10 and min(moving) > 0.1 and fac is not None
          and exact and max(exact) == 0.0,
          f"start {t_start:.0f} ms, {fps:.1f} frames/s, frames change {[round(x, 2) for x in moving]}, "
          f"frames at full / half load vs a full redraw {exact}")
    # M3
    rp.play_btn.setChecked(False)
    app.processEvents()
    paused_ok = rp.play_btn.text().strip() == "Play" and rp.play_btn.toolTip() == "Play"
    rp.stop_btn.click()
    app.processEvents()
    back = shot()
    ws.viewer.set_section(on=True, axis=2, frac=0.5)
    pump(0.3)
    cut = shot()
    hh = min(cut.shape[0], back.shape[0])            # (the section bar takes some height from the view)
    cut, back_c = cut[-hh:], back[-hh:]
    ws.viewer.set_section(on=False)
    app.processEvents()
    check("M3 Pause shows Play again, Stop returns to the plot; the section cuts it", paused_ok and
          float(np.abs(back - ref).mean()) == 0.0 and float(np.abs(cut - back_c).mean()) > 0.5,
          f"after stop {float(np.abs(back - ref).mean()):.3f}, section changes the view {float(np.abs(cut - back_c).mean()):.2f}")
    w.grab().save(os.path.join(OUT, "panel.png"))
    check("no warnings", not msgs, str(msgs))
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    code = main()
    sys.stdout.flush()
    os._exit(code)
