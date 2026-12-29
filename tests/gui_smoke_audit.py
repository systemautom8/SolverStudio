"""GUI smoke: every structural / thermal study type is set up the way the commercial tools set it up
(docs/research_ui_conventions.md - SOLIDWORKS Simulation applicability matrix, COMSOL / Ansys for the rest).

  U1 Fixtures are offered in Static, Frequency, Buckling, Dynamics, Nonlinear, Fatigue, Contact, Thermal stress and
     Piezo; never in Thermal, Electric, the acoustic studies or the RF cavity (no structure to fix)
  U2 time and damping only where they belong: Transient only in Thermal, Dynamics (damping) only in Dynamics
  U3 interactions: Static and Contact: Bonded / Contact / Free; Frequency, Buckling, Dynamics, Nonlinear, Fatigue,
     Thermal stress: Bonded / Free (contact is solved in Static only); Thermal: Bonded / Contact resistance /
     Insulated - and a study
     that is not Static is never turned into a static contact study
  U4 electric: only the property of the chosen analysis (conductivity for current flow, permittivity for
     electrostatics, permeability for a magnetic circuit)
  U5 acoustics: the automatic mesh of a driven study keeps 6 elements per wavelength at its highest frequency;
     the sound pressure level is re 20 uPa in air and re 1 uPa in water
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QToolBar  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_audit")
os.makedirs(OUT, exist_ok=True)


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    from solverstudio.gui import main as gm, structural_ws as sw
    from solverstudio.modules.structural import model as sm
    from solverstudio.core import materials
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    w = gm.MainWindow()
    w.resize(1400, 900)
    w.show()
    mat = materials.get(materials.DEFAULT).to_dict()
    geo = {"kind": "box", "path": "", "dims": {"x": 100, "y": 100, "z": 100}, "scale_to_mm": 1.0}
    actions, wss = {}, {}
    for t in sm.STUDY_TYPES:
        st = sm.StructStudy(name=t, type=t, material=mat)
        ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, t))
        w._add(ws, t, "settings")
        bars = ws.findChildren(QToolBar)
        actions[t] = [a.text() for b in bars for a in b.actions() if a.text()] + \
            [b.text() for b in ws.findChildren(sw.QToolButton) if b.text()]
        wss[t] = ws
    app.processEvents()
    fix_yes = ("static", "frequency", "buckling", "dynamic", "nonlinear", "fatigue", "contact", "thermal_stress", "piezo")
    fix_no = ("thermal", "electric", "acoustic", "acoustic_harm", "em_cavity")
    wrong = [t for t in fix_yes if "Fixtures" not in actions[t]] + [t for t in fix_no if "Fixtures" in actions[t]]
    check("U1 Fixtures where a structure is fixed, never in thermal / electric / acoustic / RF studies", not wrong,
          f"wrong: {wrong}")
    tr = [t for t, a in actions.items() if "Transient" in a]
    dy = [t for t, a in actions.items() if "Dynamics" in a]
    check("U2 Transient only in Thermal, Dynamics (damping) only in Dynamics", tr == ["thermal"] and dy == ["dynamic"],
          f"Transient in {tr}, Dynamics in {dy}")
    expect = {"static": ["bonded", "contact", "free"], "contact": ["bonded", "contact", "free"],
              # B17 (2026-12-10): a thermal study also takes a contact resistance between parts (SOLIDWORKS'
              # thermal resistance interaction)
              "thermal": ["bonded", "resistance", "free"],
              # 2026-12-25: a manufacturing study joins its parts wherever they touch; Free was offered and not solved
              "manufacturing": ["bonded"]}
    got = {t: list(sm.connection_types(t)) for t in sm.STUDY_TYPES}
    wrong = [t for t in sm.STUDY_TYPES if got[t] != expect.get(t, ["bonded", "free"])]
    thermal_lab = sm.connection_types("thermal")["free"].split(" (")[0]
    st_f = sm.StructStudy(name="f", type="frequency", material=mat)
    st_f.connections = [{"face": 7, "a": 1, "b": 2, "type": "contact"}]
    try:
        sm.effective_study(st_f, geo)
        turned = True
    except ValueError:
        turned = False
    check("U3 interactions by study type (contact only in Static); a frequency study is never turned into a static "
          "contact study", not wrong and thermal_lab == "Insulated" and not turned,
          f"wrong {wrong}; thermal 'free' is '{thermal_lab}'; frequency with contact solved as contact: {turned}")
    ws = wss["electric"]
    p = sw.ConductionPanel(ws)
    shown = {}
    for mode in ("dc", "electrostatic", "magnetic"):
        p.mode.setCurrentIndex(p.mode.findData(mode))
        app.processEvents()
        shown[mode] = [n for n, wdg in (("sigma", p.sig), ("eps_r", p.eps), ("mu_r", p.mu)) if not wdg.isHidden()]
    check("U4 electric: only the property of the chosen analysis",
          shown == {"dc": ["sigma"], "electrostatic": ["eps_r"], "magnetic": ["mu_r"]}, str(shown))
    ws = wss["acoustic_harm"]
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    st = ws.study
    st.sound_speed, st.f_end = 343.0, 5000.0
    h = ws.auto_mesh_size()
    lam6 = 343.0 / 5000.0 * 1000.0 / 6.0
    st.fluid_density = 998.0
    ref_w = sm.spl_ref(st)
    st.fluid_density = 1.204
    ref_a = sm.spl_ref(st)
    check("U5 acoustics: automatic mesh 6 per wavelength at the highest frequency; SPL re 20 uPa air, 1 uPa water",
          abs(h - lam6) < 1e-9 and ref_a == 20e-6 and ref_w == 1e-6 and abs(sm.spl_db([2 ** 0.5 * 20e-6])[0]) < 1e-9,
          f"auto size {h:.3f} mm (lambda/6 = {lam6:.3f} mm); references {ref_a * 1e6:g} / {ref_w * 1e6:g} uPa")
    for ws in wss.values():
        ws.dirty = False
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
