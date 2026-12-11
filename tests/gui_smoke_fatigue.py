"""GUI smoke: fatigue with a variable-amplitude load history through the real workspace.
Bar in uniform tension (440 MPa at the applied load), block 0 1 0 1 0 0.8 0 0.8 0 0.8: two cycles 0..440 MPa and
three cycles 0..352 MPa, Goodman, default steel curve -> 2419.12 blocks by hand (bench_fatigue F9).
Fatigue panel (history text, cycle count read-out, mean-stress method, bad input refused), run on every static
solver, verdict, life / damage / factor-of-safety plots, switch to Gerber (life must rise), report."""
import math
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm, fatigue  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_fatigue")
os.makedirs(OUT, exist_ok=True)
HIST = "0 1 0 1 0 0.8, 0 0.8; 0\n0.8"


def hand_blocks():
    b = math.log10(250 / 450) / 3
    A = 450 / 1e3 ** b

    def n_of(smax):
        sar = (smax / 2) / (1 - (smax / 2) / 500)
        return (sar / A) ** (1 / b)
    return 1 / (2 / n_of(440.0) + 3 / n_of(352.0))


def main():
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
    st = sm.StructStudy(name="Spectrum bar", type="fatigue",
                        material=materials.Material("bench steel", 7850, 200.0, 0.3, 300, 500, 0.1, 0.3, "Steel").to_dict())
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 100}, "scale_to_mm": 1.0}
    ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, "bar"))
    w._add(ws, st.name, "graph")
    t0 = time.time()
    while ws.tess is None and time.time() - t0 < 300:
        app.processEvents()
        time.sleep(0.05)
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}")

    # panel: bad history is refused with a message, a good one shows the cycle count
    p = sw.FatiguePanel(ws)
    p.hist.setPlainText("0 1 abc")
    app.processEvents()
    refused = False
    try:
        p.apply()
    except ValueError as e:
        refused = "abc" in str(e)
    check("bad history refused", refused and "not a number" in p.hinfo.text(), p.hinfo.text()[-60:])
    p.hist.setPlainText("1 1 1")
    app.processEvents()
    refused = False
    try:
        p.apply()
    except ValueError:
        refused = True
    check("history without a cycle refused", refused)
    p.hist.setPlainText(HIST)
    app.processEvents()
    check("cycle read-out", "5 cycles per block" in p.hinfo.text() and not p.R.isEnabled(), p.hinfo.text()[-70:])
    p.n.setValue(1000)
    p.method.setCurrentIndex(p.method.findData("goodman"))
    p.apply()
    check("history stored", st.fat_history == [0, 1, 0, 1, 0, 0.8, 0, 0.8, 0, 0.8] and st.fat_method == "goodman")
    f = ws.tess.find_face
    st.fixtures += [sm.Fixture("fix_z", [f([0, 0, 0])]), sm.Fixture("fix_x", [f([-5, 0, 50])]),
                    sm.Fixture("fix_y", [f([0, -5, 50])])]
    st.loads += [sm.Load("force", [f([0, 0, 100])], 44000.0, [0, 0, 1])]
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
    hb = hand_blocks()
    lives = [v for k, vals, sp in rows if "life" in k for v in vals if v is not None]
    key = [k for k, vals, sp in rows if "life" in k]
    check("verdict", status == "verified" and len(names) >= 2, f"{status} on {len(names)} solvers ({', '.join(names)})")
    check("life in blocks", key == ["minimum life (blocks)"] and all(abs(v - hb) / hb < 0.02 for v in lives),
          f"{[round(v, 1) for v in lives]} blocks (hand {hb:.2f})")
    rp = ws.results_panel
    labels = [rp.field.itemText(i) for i in range(rp.field.count())]
    check("life plot is in blocks", "Life [log10 blocks]" in labels, str(labels))
    for i in range(rp.field.count()):
        rp.field.setCurrentIndex(i)
        app.processEvents()
    r = ws.results[0]
    fos = float(np.min(fatigue.study_safety(r.vm, st)))
    N_at = float(np.min(fatigue.study_life(r.vm * fos, st)[0]))
    check("factor of safety", 1.0 < fos < 1.2 and N_at <= 1000 * (1 + 1e-6) and N_at > 990,
          f"{fos:.4f} for 1000 blocks; life at that load {N_at:.1f} blocks")
    rep = rp.export_report(os.path.join(OUT, "fatigue_report.pdf"))
    htm = os.path.join(OUT, "fatigue_report.html")
    txt = open(htm, encoding="utf-8", errors="replace").read() if os.path.exists(htm) else ""
    check("report", bool(rep) and "rainflow-counted: 5 cycles" in txt and "Goodman" in txt and "blocks" in txt,
          "set-up row names the history, the method and the unit")
    # Gerber is less conservative than Goodman for tensile mean stress: the life must rise
    st.fat_method = "gerber"
    Ng = float(np.min(fatigue.study_life(r.vm, st)[0]))
    check("Gerber life above Goodman", Ng > lives[0], f"{Ng:.4g} blocks")
    check("no warnings", not [m for m in msgs if m[0] != "information"], str(msgs)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
