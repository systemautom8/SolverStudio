"""GUI smoke: thermal Actual view (request 2026-12-10: thermal 'actual view' that shows melting).

Aluminium 6061-T6 bar 10 x 10 x 100 mm, one end held at 900 degC, the other at 20 degC: the steady temperature is
linear along the bar whatever the conductivity, so the parts of the volume are exact:
  molten (above the 652 degC liquidus)       (900 - 652) / 880 = 28.18 %
  partly molten (582 - 652 degC)             (652 - 582) / 880 =  7.95 %
  glowing (above 525 degC, the Draper point)  (900 - 525) / 880 = 42.61 %
  T1 the Actual view draws the bar in zones (solid / partly molten / molten) with the liquidus and solidus lines,
     no colour bar; its note gives the three numbers within 1.5 % (the element-centre classification on the mesh)
  T2 the hot end glows (orange: red 255, blue 0) and the cold end keeps the aluminium colour
  T3 the probe still reads the temperature in the Actual view (hot end 900 degC)
  T4 the section view cuts it and the cut faces show the colours inside
  T5 the same temperatures on ABS (Vicat 96 degC): softened (900 - 96) / 880 = 91.36 %, the softening line drawn
  T6 back to the Simulation view: colour plot with its colour bar
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_thermal_actual")
os.makedirs(OUT, exist_ok=True)


def main():
    import re
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)                      # as the app does at start-up
    from solverstudio.gui import main as gm, structural_ws as sw
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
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

    def pump(sec=0.3):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.02)

    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    al = materials.get("Aluminum 6061-T6").to_dict()
    st = sm.StructStudy(name="Hot bar", type="thermal", conductivity=al["k_wmk"], material=al)
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "bar"))
    w._add(ws, st.name, "settings")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        pump(0.1)
    f = ws.tess.find_face
    st.loads += [sm.Load("temperature", [f([0, 0, 100])], 900.0), sm.Load("temperature", [f([0, 0, 0])], 20.0)]
    ws._changed()
    ws.run()
    t0 = time.time()
    while ws.results_panel is None and not any(m[0] in ("warning", "critical") for m in msgs) and time.time() - t0 < 900:
        pump(0.1)
    rp = ws.results_panel
    if rp is None:
        print("RUN FAILED", msgs)
        print("SOME FAIL")
        os._exit(1)
    v = ws.viewer
    check("T0 the View choice is offered for a thermal study", rp.view is not None and rp.view.count() == 2)
    rp.view.setCurrentIndex(rp.view.findData("actual"))
    pump(0.8)
    names = [str(n) for n in v.renderer.actors]
    zones = sorted({n.split("_")[-1] for n in names if n.startswith("actual_")})
    isos = sorted({n.split("_")[-1] for n in names if n.startswith("iso_")})
    txt = re.sub("<[^>]+>", "", rp.actual_lab.text())

    def pct(word):
        m = re.search(rf"{word} ([0-9.]+) % of its volume", txt) or re.search(rf"{word} ([0-9.]+) %", txt)
        return float(m.group(1)) if m else float("nan")
    mol, par, glo = pct("Now: molten"), pct("partly molten"), pct("glowing")
    good = (zones == ["molten", "partial", "solid"] and isos == ["liquidus", "solidus"] and not v.scalar_bars
            and abs(mol - 28.18) < 1.5 and abs(par - 7.95) < 1.5 and abs(glo - 42.61) < 1.5
            and "molten above 652" in txt and not rp.field.isEnabled())
    check("T1 zones, lines, no colour bar; molten / partly molten / glowing vs exact 28.18 / 7.95 / 42.61 %", good,
          f"zones {zones}, lines {isos}; molten {mol} %, partly molten {par} %, glowing {glo} %; note: '{txt[:200]}'")
    w.grab().save(os.path.join(OUT, "t1_actual.png"))

    # T2 colours at the hot and cold ends
    import pyvista as pv

    def actor_rgb(name):
        a = v.renderer.actors.get(name)
        if a is None:
            return np.zeros((1, 3)), np.zeros((1, 3))
        d = pv.wrap(a.GetMapper().GetInput())
        return np.asarray(d.point_data["RGB"]), np.asarray(d.points)
    hot = v.renderer.actors.get("actual_1_molten")
    rgb_hot, p_hot = actor_rgb("actual_1_molten")
    rgb_cold, p_cold = actor_rgb("actual_1_solid")
    top = rgb_hot[np.argmax(p_hot[:, 2])]
    bottom = rgb_cold[np.argmin(p_cold[:, 2])]
    # the zone edges follow the isotherms: every point of the molten surface is at or above the liquidus
    tmin_molten = float(np.min(pv.wrap(hot.GetMapper().GetInput()).point_data["T"])) if hot is not None else 0.0
    check("T1b the molten zone's edge is the 652 degC isotherm itself (smooth, not element by element)",
          abs(tmin_molten - 652.0) < 0.5, f"lowest temperature on the molten surface {tmin_molten:.2f} degC")
    # 900 degC: glow weight 0.885 of the black-body hue (1, 0.25, 0) over the aluminium colour -> (248, 79, 24)
    check("T2 the hot end glows orange-red, the cold end keeps the aluminium colour (#c4c9ce)",
          hot is not None and top[0] >= 240 and top[2] < 40 and 50 < top[1] < 120 and tuple(bottom) == (196, 201, 206),
          f"hot end RGB {tuple(int(x) for x in top)}, cold end RGB {tuple(int(x) for x in bottom)}")

    # T3 probe in the Actual view
    rp.add_probe([0, 0, 100], deformed=True)
    pump(0.3)
    ptxt = rp.probe_text.toPlainText()
    check("T3 the probe reads the temperature in the Actual view", "Temperature = 900" in ptxt, ptxt.strip()[:120])
    rp.clear_probes()

    # T4 section
    v.set_section(on=True, axis=0, frac=0.5, auto_side=True)
    pump(0.5)
    caps = [n for n in v.renderer.actors if str(n).startswith("sec_cap_") and not str(n).startswith("sec_cap_iso")]
    cap_isos = [n for n in v.renderer.actors if str(n).startswith("sec_cap_iso")]
    cap_rgb = any(v.renderer.actors[n].GetMapper().GetInput().GetPointData().GetArray("RGB") is not None
                  for n in caps)
    check("T4 the section fills the cut with the colours inside and draws the solidus / liquidus on it",
          len(caps) >= 1 and cap_rgb and len(cap_isos) == 2,
          f"cut faces {sorted(caps)}, colours {cap_rgb}, lines on the cut {sorted(cap_isos)} {v.cap_error}")
    w.grab().save(os.path.join(OUT, "t4_section.png"))
    v.set_section(on=False)
    pump(0.3)

    # T5 the same temperatures on ABS (steady, fixed end temperatures: the field does not depend on the material)
    st.material = materials.get("ABS").to_dict()
    rp.redraw()
    pump(0.5)
    txt = re.sub("<[^>]+>", "", rp.actual_lab.text())
    names = [str(n) for n in v.renderer.actors]
    soft = pct("Now: softened")
    rgb_abs, _p = actor_rgb("actual_1_soft")
    check("T5 ABS (Vicat 96 degC): softened (900 - 96) / 880 = 91.36 %, softening line drawn; a plastic does not glow",
          abs(soft - 91.36) < 1.5 and any(n.endswith("_soften") and n.startswith("iso_") for n in names)
          and "softens at 96" in txt and not re.search(r"glowing [0-9]", txt) and "decomposes" in txt
          and (rgb_abs == np.array([233, 228, 212])).all(),
          f"softened {soft} %; ABS colour everywhere {bool((rgb_abs == np.array([233, 228, 212])).all())}; "
          f"'{txt[:200]}'")
    st.material = al

    # T6 back to the colour plot
    rp.view.setCurrentIndex(rp.view.findData("sim"))
    pump(0.5)
    check("T6 the Simulation view is back: colour plot with its colour bar", "result" in v.renderer.actors
          and v.scalar_bars and rp.field.isEnabled() and not rp.actual_lab.isVisible())
    ws.dirty = False
    check("no warnings", not [m for m in msgs if m[0] in ("warning", "critical")], str(msgs)[:300])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
