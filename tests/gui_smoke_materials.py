"""GUI smoke: Apply Material through the real workspaces (the dialog is shared with the Impact module).

For every structural study type that has a material: open the workspace's Apply Material dialog, pick a
library material in the tree, accept, and check the study took it (and, for a thermal study, that the
conductivity came across from the SOLIDWORKS library value). Regression test for 2026-12-06: the dialog crashed
with "Material.__init__() got an unexpected keyword argument 'k_wmk'".
"""
import os
import sys
import time
import traceback

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt, QTimer  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QTreeWidgetItemIterator  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402
from impactstudio.gui.panels import MaterialDialog  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_materials")
os.makedirs(OUT, exist_ok=True)
TARGET = "1060 Alloy"


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    errs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **k: (errs.append(str(a[2] if len(a) > 2 else a)[:400]),
                                                                 QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    geo = {"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 40}, "scale_to_mm": 1.0}
    ok = True

    def pick_and_accept():
        for d in app.topLevelWidgets():
            if isinstance(d, MaterialDialog) and d.isVisible():
                it = QTreeWidgetItemIterator(d.tree)
                found = False
                while it.value():
                    item = it.value()
                    if item.childCount() == 0 and item.text(0).strip() == TARGET:
                        d.tree.setCurrentItem(item)
                        found = True
                        break
                    it += 1
                app.processEvents()
                if not found:
                    errs.append(f"{TARGET} not in the material tree")
                d._apply()               # the Apply button (a bare accept() discards the choice)

    for stype in ("static", "frequency", "buckling", "thermal", "nonlinear", "fatigue", "contact", "electric"):
        st = sm.StructStudy(name=f"mat {stype}", type=stype,
                            material=materials.get("AISI 1020 Steel, hot rolled").to_dict())
        ws = sw.StructuralWorkspace(st, geo, os.path.join(OUT, stype))
        w._add(ws, st.name, "load")
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 120:
            app.processEvents()
            time.sleep(0.05)
        n0 = len(errs)
        QTimer.singleShot(600, pick_and_accept)
        try:
            ws.edit_material()
        except Exception:  # noqa: BLE001
            errs.append(traceback.format_exc()[-600:])
        app.processEvents()
        good = len(errs) == n0 and st.material.get("name", "").strip() == TARGET
        if stype == "thermal":
            good &= abs(st.conductivity - 200.0) < 1e-6
        ok &= good
        print(f"{stype:10s} material -> {st.material.get('name')!r}, E {st.material.get('E')} GPa"
              + (f", conductivity {st.conductivity:g} W/mK" if stype == "thermal" else "")
              + f"  {'PASS' if good else 'FAIL'}")
        for e in errs[n0:]:
            print("   !", e[:300].replace("\n", " | "))
    # the Impact module's own dialog with a SolverStudio material dict (carries k_wmk)
    try:
        d = MaterialDialog(None, sw._MatStudy(sm.StructStudy(material=materials.get(TARGET).to_dict())))
        d.close()
        print("dialog with a k_wmk material dict: PASS")
    except Exception as e:  # noqa: BLE001
        ok = False
        print("dialog with a k_wmk material dict: FAIL", e)
    print("ALL PASS" if ok else "SOME FAIL")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
