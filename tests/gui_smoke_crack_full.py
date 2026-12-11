"""GUI smoke: full-model crack that may turn (Crack panel > Full model), through the real workspace.
Plate 200 x 400 x 10 mm, centre crack 2a = 20 mm at 45 deg, 100 MPa tension (y), plane strain (rollers on the large
faces). Reference K_I = K_II = s sqrt(pi a) / 2 = 8.862 MPa sqrt(m) at both tips (Anderson / Tada; the finite plate
adds ~1 %). Checks: the panel (model switch, inputs stored, direction along the thickness axis refused, a tip outside
the part refused, an edge mouth off the surface refused), preflight, the run on two solvers (VERIFIED, K rows against
the formula, kink angle about -53 deg in the Results text), crack growth (2 steps: growth table, cycles, the solvers'
paths agree), the report."""
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_crack_full")
os.makedirs(OUT, exist_ok=True)
W, H, B, A, SIG = 200.0, 400.0, 10.0, 10.0, 100.0


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])),
                                                                          QMessageBox.Ok)[1]))
    crashes = []
    sys.excepthook = lambda t, v, tb: crashes.append(f"{t.__name__}: {v}")
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    st = sm.StructStudy(name="Inclined crack", type="static", mesh_size=12.0,
                        material=materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict())
    geo = {"kind": "box", "dims": {"x": W, "y": H, "z": B}, "path": "", "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "plate"))
    w._add(ws, st.name, "contact")
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(cond, timeout):
        t0 = time.time()
        while not cond() and time.time() - t0 < timeout:
            app.processEvents()
            time.sleep(0.05)
        return cond()

    pump(lambda: ws.tess is not None, 300)
    f = ws.tess.find_face
    c45 = math.cos(math.radians(45))

    def panel(kind="centre", start=(0, 0, B / 2), d=(c45, c45, 0), length=2 * A, axis=2, steps=0):
        p = sw.CrackPanel(ws)
        ws.show_panel(p)
        p.cmodel.setCurrentIndex(1)
        p.f_kind.setCurrentIndex(1 if kind == "centre" else 0)
        for wdg, v in zip(p.f_start, start):
            wdg.setValue(v)
        for wdg, v in zip(p.f_dir, d):
            wdg.setValue(v)
        p.f_len.setValue(length)
        p.f_axis.setCurrentIndex(axis)
        p.g_steps.setValue(steps)
        return p

    p = panel()
    check("full-model inputs shown, half-model ones hidden", p._full_box.isVisibleTo(p) and not p.faces.isVisibleTo(p))

    def refused(p_, needle):
        try:
            p_.apply()
        except ValueError as e:
            return needle in str(e)
        return False
    p.f_dir[0].setValue(0.0)
    p.f_dir[1].setValue(0.0)
    p.f_dir[2].setValue(1.0)
    check("a direction along the thickness axis is refused", refused(p, "must not be along"))
    ws.close_panel()
    p = panel(length=500.0)
    check("a tip outside the part is refused", refused(p, "outside the part"))
    ws.close_panel()
    p = panel(kind="edge", start=(-50.0, 0.0, B / 2), d=(1, 0, 0), length=10.0)
    check("an edge crack whose mouth is not on the surface is refused", refused(p, "from the part's surface"))
    ws.close_panel()
    p = panel()
    p.apply()
    ws.close_panel()
    ws._changed()
    c = st.crack
    check("crack stored", c.get("model") == "full" and c.get("kind") == "centre" and abs(c["length"] - 20) < 1e-9
          and abs(c["dir"][0] - c45) < 1e-6 and c["axis"] == [0.0, 0.0, 1.0], str(c)[:200])
    st.fixtures += [sm.Fixture("fix_y", [f([0, -H / 2, B / 2])]), sm.Fixture("fix_x", [f([0, -H / 2, B / 2])]),
                    sm.Fixture("fix_z", [f([0, 0, 0]), f([0, 0, B])])]
    st.loads += [sm.Load("force", [f([0, H / 2, B / 2])], SIG * W * B, [0, 1, 0])]
    ws.disabled = {"Kratos", "FEniCSx", "Elmer"}         # two solvers are enough here (bench_crack_mixed runs all)
    ws._changed()
    issues, names = ws.preflight()
    check("ready", not issues and len(names) >= 2, f"{issues} {names}")
    ws.run()
    pump(lambda: ws.results_panel is not None or any(m[0] == "warning" for m in msgs), 2400)
    if ws.results_panel is None:
        print("RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    check("verdict", status == "verified" and len(names) >= 2, f"{status} on {names}, largest difference {worst * 100:.2g} %")
    kref = SIG * math.sqrt(math.pi * A) / 2 / math.sqrt(1000.0)
    ki = [v for k, vals, sp in rows if k.startswith("K_I at crack tip") for v in vals if v is not None]
    kii = [v for k, vals, sp in rows if k.startswith("|K_II| at crack tip") for v in vals if v is not None]
    check("K_I and K_II at both tips against the formula", len(ki) == len(kii) == 2 * len(names)
          and all(abs(v - kref) / kref < 0.03 for v in ki + kii),
          f"K_I {[round(v, 3) for v in ki]}, |K_II| {[round(v, 3) for v in kii]} MPa sqrt(m) (formula {kref:.3f})")
    txt = ws.results_panel.crack_lab.text() if ws.results_panel.crack_lab is not None else ""
    check("crack block in Results", "Crack (full model" in txt and "VERIFIED" in txt and ("-53." in txt or "+53." in txt),
          txt[:160])
    w.grab().save(os.path.join(OUT, "crack_full.png"))
    rep = ws.results_panel.export_report(os.path.join(OUT, "crack_full_report.pdf"))
    htm = os.path.join(OUT, "crack_full_report.html")
    html = open(htm, encoding="utf-8", errors="replace").read() if os.path.exists(htm) else ""
    check("report", bool(rep) and "Crack (full model" in html)
    # ---- growth: 2 steps of 2 mm with made-up Paris constants (arithmetic only, not material data)
    ws.close_results()
    p = panel(steps=2)
    p.g_da.setValue(2.0)
    p.g_C.setText("x")
    check("a Paris C that is not a number is refused", refused(p, "Paris C"))
    p.g_C.setText("1e-8")
    p.g_m.setValue(3.0)
    p.apply()
    ws.close_panel()
    ws._changed()
    check("growth stored", st.crack.get("growth", {}).get("steps") == 2 and not ws.preflight()[0], str(st.crack.get("growth")))
    ws.run()
    pump(lambda: ws.results_panel is not None or any(m_[0] == "warning" for m_ in msgs), 4800)
    if ws.results_panel is None:
        print("GROWTH RUN FAILED", msgs)
        os._exit(1)
    status, names, rows, worst = ws.verdict
    keq = [v for k, vals, sp in rows if "equivalent K of the leading tip" in k for v in vals if v is not None]
    cyc = [v for k, vals, sp in rows if "crack growth cycles" in k for v in vals if v is not None]
    check("growth verdict", status == "verified" and len(keq) == len(cyc) == len(names) >= 2,
          f"{status}; K_eq {[round(v, 3) for v in keq]}, cycles {[round(v) for v in cyc]}")
    txt = ws.results_panel.crack_lab.text()
    check("growth table in Results", "Crack growth" in txt and "End of the path" in txt and "tips end within" in txt,
          txt[-200:])
    check("no warnings", not [m for m in msgs if m[0] != "information"], str(msgs)[:300])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
