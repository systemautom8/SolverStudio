"""GUI smoke (close-out C1, no WSL dependency): Help > Solvers and verification status lists every solver and where it
runs. With WSL hidden (SOLVERSTUDIO_NO_WSL=1, set here) and the Windows solver pack installed:

  S0 the menu item itself (Help > Solvers and verification status, triggered as a click does) opens the dialog
     (found 2026-12-12 with the real program: the item was wired so that Qt's 'checked' flag arrived as show=False -
     nothing appeared)
  S1 the dialog builds and shows (no exception, no message box), the header names the pack folder and says WSL is
     switched off
  S2 the solvers with a Windows build read "Windows (solver pack)" (CalculiX, FEniCSx, NEC-2, openEMS, Geant4,
     Kratos DEM, SPlisHSPlasH, OpenFOAM - each when the pack has it) and the built-in ones "Windows (built in)"
  S3 the Linux-only codes (Meep, GetDP, OpenMC, LIGGGHTS, Yade, DualSPHysics, PySPH) read "needs WSL"
  S4 the start-up check does not offer the Linux pack when the Windows pack is there (it would nag on a clean PC)
  S5 Flow on the pack's OpenFOAM for Windows says plainly that it runs as one process: the OpenFOAM row of the dialog,
     the banner of a new Flow tab, and the Solve panel (its "Parallel processes" box is switched off, with the reason:
     parallel runs need Microsoft MPI, which an administrator must install)
Skipped (SKIPPED: line) when no Windows solver pack is installed on this PC.
"""
import os
import sys
import time
import traceback

os.environ["SOLVERSTUDIO_NO_WSL"] = "1"
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.core import native  # noqa: E402
from solverstudio.gui import main as gm  # noqa: E402


def main():
    if not native.root():
        print("SKIPPED: no Windows solver pack on this PC")
        return 0
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    errs = []
    sys.excepthook = lambda t, v, tb: errs.append("EXC " + "".join(traceback.format_exception(t, v, tb))[-500:])
    for fn in ("information", "warning", "critical", "question"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: (errs.append("BOX " + str(a[2] if len(a) > 2 else a)[:300]),
                                                                 QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.show()
    app.processEvents()
    ok = True

    def check(tag, good, text):
        nonlocal ok
        ok &= bool(good)
        print(f"{tag} {text}  {'PASS' if good else 'FAIL'}", flush=True)

    from PySide6.QtCore import QTimer
    seen = []

    def close_modal():
        m = QApplication.activeModalWidget()
        if m is not None:
            seen.append(m.windowTitle())
            m.accept()
    QTimer.singleShot(1500, close_modal)
    QTimer.singleShot(6000, close_modal)
    act = next(a for m in w.menuBar().actions() if m.text().replace("&", "") == "Help" for a in m.menu().actions()
               if a.text().startswith("Solvers"))
    act.trigger()                                  # returns when the modal dialog has been closed (or at once: the bug)
    app.processEvents()
    check("S0", seen[:1] == ["Solvers and where they run"], f"Help > '{act.text()}' opened: {seen}")
    t0 = time.time()
    d = w.solver_status(show=False)
    d.show()
    app.processEvents()
    dt = time.time() - t0
    from PySide6.QtWidgets import QLabel, QTableWidget
    t = d.findChild(QTableWidget)
    head = " ".join(l.text() for l in d.findChildren(QLabel))
    rows = {t.item(i, 0).text(): t.item(i, 2).text() for i in range(t.rowCount())} if t else {}
    check("S1", t is not None and t.rowCount() > 20 and native.root() in head and "switched off" in head and not errs,
          f"dialog with {len(rows)} solvers in {dt:.1f} s; pack folder named, WSL switched off; errors {errs[:2]}")
    want_pack = {"CalculiX": "calculix", "FEniCSx (DOLFINx)": "fenicsx", "NEC-2 (PyNEC)": "pynec", "openEMS": "openems",
                 "Geant4 (geant4_pybind)": "geant4", "Kratos DEMApplication": "kratos_dem", "SPlisHSPlasH": "splishsplash",
                 "OpenFOAM": "openfoam", "LAMMPS": "lammps"}
    bad = [n for n, c in want_pack.items() if native.has(c) and not rows.get(n, "").startswith("Windows (solver pack)")]
    built = [n for n in ("Kratos Multiphysics", "scikit-fem", "Elmer", "SU2", "OpenRadioss (OpenCourant)",
                         "Wire method of moments (own)", "1-D FDTD (own)") if rows.get(n) != "Windows (built in)"]
    check("S2", not bad and not built, f"solver pack rows {sum(1 for c in want_pack.values() if native.has(c))} "
                                        f"(wrong: {bad}), built-in rows wrong: {built}")
    lin = ("Meep", "GetDP", "OpenMC", "LIGGGHTS", "Yade", "DualSPHysics", "PySPH")
    wrong = [n for n in lin if "needs WSL" not in rows.get(n, "")]
    check("S3", not wrong, f"Linux-only codes marked 'needs WSL' ({', '.join(lin)}); wrong: {wrong}")
    offered = []
    w.solver_pack = lambda *a, **k: offered.append(k)
    w._pack_check()
    t1 = time.time()
    while w._pack_probe.isRunning() and time.time() - t1 < 60:
        app.processEvents()
        time.sleep(0.05)
    app.processEvents()
    check("S4", not offered, "start-up check with the Windows pack installed: the Linux pack is not offered")
    if native.has("openfoam"):
        from PySide6.QtWidgets import QSpinBox
        from flowstudio.gui import main as fm
        from flowstudio.gui.panels import SolvePanel
        fm.MainWindow.new_study = lambda self: self.load_example("pipe")     # no New Study dialog in the test
        w._new_flow()
        app.processEvents()
        wrap = w.tabs.currentWidget()
        banner = " ".join(l.text() for l in wrap.findChildren(QLabel)[:1])
        fw = wrap.inner
        t1 = time.time()
        while fw.tess is None and time.time() - t1 < 300:
            app.processEvents()
            time.sleep(0.05)
        fw.edit_solve()
        app.processEvents()
        pan = fw.panel
        notes = " ".join(l.text() for l in pan.findChildren(QLabel)) if pan is not None else ""
        spin_off = isinstance(pan, SolvePanel) and isinstance(pan.threads, QSpinBox) and not pan.threads.isEnabled()
        pan.apply() if pan is not None else None
        fw.close_panel()
        fw.dirty = False
        check("S5", "one process" in rows.get("OpenFOAM", "") and "OpenFOAM v2412 for Windows" in banner
              and "one process" in banner and "Microsoft MPI" in banner and spin_off and "Microsoft MPI" in notes
              and "administrator" in notes and not errs,
              f"OpenFOAM row '{rows.get('OpenFOAM', '')}'; Flow banner names the Windows build and one process; Solve "
              f"panel: Parallel processes switched off = {spin_off}, reason shown = {'Microsoft MPI' in notes}; "
              f"errors {errs[:2]}")
    d.close()
    w.close()
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
