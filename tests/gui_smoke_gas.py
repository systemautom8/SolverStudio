"""GUI smoke test: compressible gas flow through the real FlowStudio window.

Loads the 'Supersonic ramp' example (Mach 2, 10 degree ramp), opens the fluid dialog (gas group), the boundary
panel and the mesh panel, checks the pre-flight messages for wrong set-ups, runs the study on OpenFOAM v2412, shows
Mach number / pressure / temperature plots, reads the goals, waits for the SU2 cross-check and writes the report.
Checks: ramp pressure ratio from the result within 1.5 % of the exact oblique-shock value; cross-check 'verified'.
Since 2026-12-25 also what the window says about a gas: no flow type and no turbulence model to choose (they do not apply), no
wall layers without friction, the mesh check runs, the results name the gas and not the liquid of the fluid list, every number of
the table has a second value, a point picked in the plot gives Mach number, temperature and absolute pressure, and the report
types no accuracy of its own.
Exit code 0 = every step worked.
"""
import math
import os
import re
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QLabel, QMessageBox  # noqa: E402

from flowstudio import gas, model  # noqa: E402
from flowstudio.gui import main as gm  # noqa: E402
from flowstudio.gui.panels import FluidDialog, BoundaryPanel, ExternalPanel  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_gas")
os.makedirs(OUT, exist_ok=True)


def wait(app, cond, timeout=1800):
    t0 = time.time()
    while not cond():
        app.processEvents()
        time.sleep(0.05)
        if time.time() - t0 > timeout:
            raise TimeoutError("timed out")


def shot(w, name):
    QApplication.processEvents()
    w.viewer.render()
    w.grab().save(os.path.join(OUT, f"{name}.png"))
    print("shot", name, flush=True)


def words(w):
    """All words a user can read in this widget now."""
    return " | ".join(re.sub("<[^>]+>", " ", x.text()) for x in w.findChildren(QLabel) if x.isVisibleTo(w))


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    gm.apply_light_theme(app)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, a[2] if len(a) > 2 else a)),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    gm.os.startfile = lambda p: print("would open", p)
    w = gm.MainWindow()
    w.resize(1500, 920)
    w.show()
    ok = True

    w.dirty = False
    w.load_example("ramp")
    wait(app, lambda: w.tess is not None and len(w.study.boundaries) == 2, 300)
    st = w.study
    shot(w, "01_ramp_setup")

    # fluid dialog with the gas group: values round-trip, switching off and on again works
    d = FluidDialog(w, st)
    d.show()
    QApplication.processEvents()
    d.grab().save(os.path.join(OUT, "02_fluid_dialog.png"))
    good = d.gas_box.isChecked() and abs(d.g_gamma.value() - 1.4) < 1e-9 and abs(d.g_p.value() - 101325) < 1e-6
    d.g_T.setValue(300.0)
    d._ok()
    good &= st.gas.enabled and abs(st.gas.temperature - 300.0) < 1e-9 and st.solve.max_iterations >= 8000
    st.gas.temperature = 288.15
    print("fluid dialog:", "ok" if good else "FAILED")
    ok &= good

    # pre-flight: a subsonic 'inlet velocity' and a gauge-style zero pressure must be refused with a clear message
    v0 = st.boundaries[0].value
    st.boundaries[0].value = 100.0
    i1 = w._preflight()
    st.boundaries[0].value = v0
    st.boundaries.append(model.Boundary("outlet_pressure", [9999], 0.0, "bad"))
    i2 = w._preflight()
    st.boundaries.pop()
    st.gas.enabled = False
    i3 = w._preflight()
    st.gas.enabled = True
    good = bool(i1) and "supersonic" in i1[0] and bool(i2) and "absolute" in i2[0] and bool(i3) and not w._preflight()
    print("pre-flight messages:", "ok" if good else f"FAILED {i1} {i2} {i3}")
    ok &= good

    # boundary panel lists the gas conditions; a gas-only condition is refused when the gas option is off
    w.edit_boundary(0)
    QApplication.processEvents()
    kinds = [w.panel.kind.itemData(i) for i in range(w.panel.kind.count())]
    shot(w, "03_boundary_panel")
    good = isinstance(w.panel, BoundaryPanel) and "inlet_total" in kinds and "outlet_supersonic" in kinds
    w.close_panel()
    print("boundary panel:", "ok" if good else "FAILED")
    ok &= good

    # external panel in gas mode shows the Mach number and refuses subsonic speeds
    st.type = "external"
    p = ExternalPanel(w)
    p.speed.setValue(680.0)
    txt = p.mach.text()
    p.speed.setValue(200.0)
    try:
        p.apply()
        refused = False
    except ValueError:
        refused = True
    st.type = "internal"
    st.external = model.ExternalFlow()
    good = txt.startswith("1.99") or txt.startswith("2.00")
    good &= refused
    print("external panel Mach read-out:", txt, "| subsonic refused:", refused, "ok" if good else "FAILED")
    ok &= good

    # what does not apply to a gas is not offered
    w.edit_solve()
    shot(w, "04_calculation_control")
    p = w.panel
    good = not p.turb.isVisibleTo(p) and not p.tmodel.isVisibleTo(p) and "8,000 iterations" in words(p)
    w.close_panel()
    w.edit_mesh()
    shot(w, "05_mesh_panel")
    p = w.panel
    good &= not p.layers.isEnabled() and p.check.isEnabled() and p.check.isChecked()
    w.close_panel()
    print("panels for a gas:", "ok" if good else "FAILED")
    ok &= good

    w.run_study()
    wait(app, lambda: w.results_panel is not None or (w._job is None and any(m[0] == "warning" for m in msgs)
                                                       and w.res is None), 2400)
    if w.results_panel is None:
        print("RUN FAILED", msgs)
        return 1
    rp = w.results_panel
    fields = [rp.field.itemData(i) for i in range(rp.field.count())]
    labels = [rp.field.itemText(i) for i in range(rp.field.count())]
    print("fields:", labels)
    good = all(k in fields for k in ("p", "U", "Ma", "T", "rho", "p_total")) and any("absolute" in s for s in labels)
    ok &= good
    for mode, field in (("cut", "Ma"), ("cut", "p"), ("surface", "p"), ("traj", "U"), ("cut", "T")):
        for b in rp.mode.buttons():
            if b.property("key") == mode:
                b.setChecked(True)
        rp.field.setCurrentIndex(rp.field.findData(field))
        if mode == "cut":
            rp.axis.setCurrentIndex(2)
        rp.redraw()
        shot(w, f"10_ramp_{mode}_{field}")
    goals = {rp.table.item(r, 0).text(): float(rp.table.item(r, 1).text()) for r in range(rp.table.rowCount())}
    print("goals:", goals)
    # ramp pressure from the result field
    r = gas.RAMP
    c = np.asarray(w.res.mesh.cell_centers().points)
    ry = (c[:, 0] - r["x0"]) * math.tan(math.radians(r["theta"]))
    sel = (c[:, 0] > 45) & (c[:, 0] < 90) & (c[:, 1] > ry + 1.5) & (c[:, 1] < ry + 6)
    pr = float(np.mean(np.asarray(w.res.mesh.cell_data["p"])[sel])) / 101325.0
    exact = gas.oblique_shock(2.0, 10.0)[2]
    e = (pr - exact) / exact * 100
    good = abs(e) < 1.5 and abs(goals["Inlet: mass flow"] - goals["Outlet: mass flow"]) / goals["Inlet: mass flow"] < 0.005
    print(f"ramp pressure ratio {pr:.4f} (exact {exact:.4f}, {e:+.2f} %)  {'ok' if good else 'FAILED'}")
    ok &= good
    from flowstudio.gui.results_ui import ConvergenceDialog
    cd = ConvergenceDialog(rp, w.res)
    cd.show()
    QApplication.processEvents()
    cd.grab().save(os.path.join(OUT, "12_ramp_convergence.png"))
    cd.close()
    wait(app, lambda: getattr(w, "cross", None) is not None and w.cross[0] != "running", 2400)
    print("cross-check:", w.cross[0], [(k, None if a is None else round(a, 5), None if b is None else round(b, 5),
                                        None if s is None else round(s * 100, 3)) for k, a, b, s in w.cross[1]], w.cross[3])
    good = w.cross[0] == "verified"
    ok &= good
    shot(w, "13_ramp_crosscheck")
    # beside the results: the gas by its name, the mesh check, a second value for every number of the verdict's table
    t = words(w.results_panel)
    names = [k for k, a, b, _s in w.cross[1] if a is not None and b is not None]
    good = "Gas: γ 1.4" in t and "Fluid:" not in t and "MESH CHECKED" in t and all(
        any(k.startswith(n) for k in names) for n in ("Pressure drop", "Outlet Mach", "Outlet pressure", "Outlet temperature",
                                                      "Outlet total pressure", "Force on the walls"))
    print("results panel:", "ok" if good else "FAILED", "|", t[:900])
    ok &= good
    rp = w.results_panel
    rp.probe_btn.setChecked(True)
    rp._probe((10.0, 40.0, r["lz"] / 2))                 # ahead of the shock: the inlet's own state
    t = re.sub("<[^>]+>", " ", rp.probe_lab.text())
    good = "absolute" in t and re.search(r"Mach number (1\.9[89]|2(\.0)?\b)", t) is not None and re.search(r"temperature 28[78]", t) is not None
    print("probe:", t, "ok" if good else "FAILED")
    ok &= good
    w.make_report()
    with open(os.path.join(w.workdir(), "report", "report.html"), encoding="utf-8") as fh:
        t = fh.read()
    good = "Force on walls X (absolute pressure" in t and "MESH CHECKED" in t and "within about 1 %" not in t
    print("report:", "ok" if good else "FAILED")
    ok &= good
    w.close_results()
    print("messages:", msgs)
    w.dirty = False
    w.close()
    print("GUI SMOKE OK" if ok else "GUI SMOKE FAILED")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
