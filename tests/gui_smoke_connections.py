"""Connections between parts (assembly of two stacked 10 mm blocks, imprinted on load), through the real workspace.

N1 Bonded (default): the stack behaves as one 20 mm bar - 10 MPa on top, rollers: settlement sigma L / E = 1.0e-3 mm
   on every static solver (10-node elements, shared nodes on the interface).
N2 Contact, frictionless, upper block nu = 0: solved by the two contact solvers; settlement 1.0e-3 mm and the lower
   block's lateral growth nu sigma L / E = 1.5e-4 mm while the upper block's is 0 (the interface slides).
N3 Contact resistance (thermal, close-out B17): R'' = 1e-4 m^2 K/W between the blocks (k 50 W/(m K)), 0 degC under
   the stack, 100 degC on top: 40 / 60 degC either side of the interface (the 1-D series formula), solved by the
   two solvers that take it (scikit-fem, CalculiX), VERIFIED; the resistance box is live only for that type, the
   tree counts it.
Also: the Connections panel lists exactly one interface, refuses contact in a frequency study, and the study
tree shows the connection counts.
"""
import os
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

from solverstudio.gui import main as gm, structural_ws as sw  # noqa: E402
from solverstudio.modules.structural import model as sm  # noqa: E402
from solverstudio.core import materials  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_connections")
os.makedirs(OUT, exist_ok=True)
GEO = {"kind": "parts", "path": "", "scale_to_mm": 1.0, "fragment": True, "dims": {"parts": [
    {"kind": "box", "p0": [-5, -5, 0], "size": [10, 10, 10]}, {"kind": "box", "p0": [-5, -5, 10], "size": [10, 10, 10]}]}}


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    msgs = []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:300])),
                                                                          QMessageBox.Ok)[1]))
    w = gm.MainWindow()
    w.resize(1500, 900)
    w.show()
    ok = True
    mat = materials.Material("steel", 7850, 200.0, 0.3, 0, 0, 0).to_dict()

    def make(name, stype="static"):
        st = sm.StructStudy(name=name, type=stype, material=mat, mesh_size=1.5)
        ws = sw.StructuralWorkspace(st, GEO, os.path.join(OUT, name))
        w._add(ws, st.name, "load")
        t0 = time.time()
        while ws.tess is None and time.time() - t0 < 300:
            app.processEvents()
            time.sleep(0.05)
        t = ws.tess
        b1, b2 = sorted(int(b) for b in t.bodies)
        f = lambda p, b: t.find_face(p, body=b)
        st.fixtures += [sm.Fixture("fix_z", [f([0, 0, 0], b1)]), sm.Fixture("fix_x", [f([-5, 0, 5], b1), f([-5, 0, 15], b2)]),
                        sm.Fixture("fix_y", [f([0, -5, 5], b1), f([0, -5, 15], b2)])]
        if stype == "static":
            st.loads.append(sm.Load("pressure", [f([0, 0, 20], b2)], 10.0))
        ws._changed()
        return st, ws, b1, b2, f

    def run(ws):
        n0 = len(msgs)
        ws.run()
        t0 = time.time()
        while ws.results_panel is None and not any(m[0] == "warning" for m in msgs[n0:]) and time.time() - t0 < 900:
            app.processEvents()
            time.sleep(0.05)
        return ws.results_panel is not None

    # ---- N1 bonded
    st, ws, b1, b2, f = make("Bonded stack")
    p = sw.ConnectionsPanel(ws)
    one = len(st.connections) == 1 and p.tbl.rowCount() == 1 and st.connections[0]["type"] == "bonded"
    p.apply()
    ws._tree()
    good = one and run(ws)
    if good:
        status, names, rows, worst = ws.verdict
        tops = [r.disp[ws.mesh.face_nodes([f([0, 0, 20], b2)]), 2].mean() for r in ws.results]
        good = status == "verified" and len(names) >= 3 and all(abs(t + 1.0e-3) / 1.0e-3 < 0.005 for t in tops) and ws.mesh.quadratic
        print(f"N1 bonded: {len(names)} solvers, verdict {status}, settlement {[round(float(t) * 1e3, 5) for t in tops]} um/1000 "
              f"(exact -1.0)  {'PASS' if good else 'FAIL'}")
    else:
        print("N1 FAIL", one, msgs)
    ok &= bool(good)
    # ---- N2 contact
    st, ws, b1, b2, f = make("Contact stack")
    st.body_materials = {str(b2): dict(mat, nu=0.0)}
    p = sw.ConnectionsPanel(ws)
    p.combos[0].setCurrentIndex(p.combos[0].findData("contact"))
    p.apply()
    ws._tree()
    good = run(ws)
    if good:
        status, names, rows, worst = ws.verdict
        r = ws.results[0]
        top = r.disp[ws.mesh.face_nodes([f([0, 0, 20], b2)]), 2].mean()
        ux1 = r.disp[ws.mesh.face_nodes([f([5, 0, 5], b1)]), 0].mean()
        ux2 = r.disp[ws.mesh.face_nodes([f([5, 0, 15], b2)]), 0].mean()
        good = (status == "verified" and len(names) == 2 and abs(top + 1.0e-3) / 1.0e-3 < 0.02 and
                abs(ux1 - 1.5e-4) / 1.5e-4 < 0.02 and abs(ux2) < 0.02 * 1.5e-4 and not ws.mesh.quadratic)
        print(f"N2 contact: solvers {[n.split()[0] for n in names]}, verdict {status}, settlement {top:.4e} (exact -1.0e-3), "
              f"lateral lower {ux1:.4e} (1.5e-4), upper {ux2:.1e} (0)  {'PASS' if good else 'FAIL'}")
    else:
        print("N2 FAIL", msgs)
    ok &= bool(good)
    # ---- a frequency study offers Bonded and Free only (as SOLIDWORKS); a contact stored in an old project is
    # refused by the run's check (never solved as a static contact problem)
    st, ws, b1, b2, f = make("Freq stack", "frequency")
    p = sw.ConnectionsPanel(ws)
    offered = [p.combos[0].itemData(i) for i in range(p.combos[0].count())]
    st.connections[0]["type"] = "contact"
    pf = ws.preflight()
    issues = pf[0] if isinstance(pf, tuple) else pf
    refused = offered == ["bonded", "free"] and any("Static studies only" in s for s in issues)
    ok &= refused
    print(f"frequency study: offers {offered}; a stored contact connection refused: {refused}  "
          f"{'PASS' if refused else 'FAIL'}")
    # ---- a thermal study: Bonded, Contact resistance or Insulated
    st, ws, b1, b2, f = make("Thermal stack", "thermal")
    p = sw.ConnectionsPanel(ws)
    labels = [p.combos[0].itemText(i) for i in range(p.combos[0].count())]
    good = labels == ["Bonded", "Contact resistance", "Insulated"]
    ok &= good
    print(f"thermal study: offers {labels}  {'PASS' if good else 'FAIL'}")
    # ---- N3 contact resistance
    st.fixtures = []
    st.conductivity = 50.0
    st.loads = [sm.Load("temperature", [f([0, 0, 0], b1)], 0.0), sm.Load("temperature", [f([0, 0, 20], b2)], 100.0)]
    p = sw.ConnectionsPanel(ws)
    sp = p.rspins[0]
    off_before = not sp.isEnabled()
    p.combos[0].setCurrentIndex(p.combos[0].findData("resistance"))
    on_after = sp.isEnabled()
    sp.setValue(1e-4)
    p.apply()
    ws._changed()
    ws._tree()
    tree_txt = next((it.text(0) for it in ws.tree.findItems("Connections", Qt.MatchStartsWith | Qt.MatchRecursive)), "")
    good = off_before and on_after and st.connections[0]["type"] == "resistance" and         abs(st.connections[0]["resistance"] - 1e-4) < 1e-12 and "1 contact resistance" in tree_txt and run(ws)
    if good:
        status, names, rows, worst = ws.verdict
        P = ws.mesh.nodes
        at = abs(P[:, 2] - 10.0) < 1e-6
        nb = {bb: set(ws.mesh.tets[ws.mesh.tet_body == bb].ravel().tolist()) for bb in (b1, b2)}
        lo = [i for i in range(len(P)) if at[i] and i in nb[b1]]
        hi = [i for i in range(len(P)) if at[i] and i in nb[b2]]
        jumps = [(float(r.temp[lo].mean()), float(r.temp[hi].mean())) for r in ws.results]
        good = status == "verified" and len(names) == 2 and all(abs(a - 40) < 0.05 and abs(c - 60) < 0.05 for a, c in jumps)
        print(f"N3 contact resistance: solvers {[n.split()[0] for n in names]}, verdict {status}, interface "
              f"{[(round(a, 3), round(c, 3)) for a, c in jumps]} degC (exact 40 / 60); tree '{tree_txt}'  "
              f"{'PASS' if good else 'FAIL'}")
    else:
        print("N3 FAIL", off_before, on_after, st.connections, tree_txt, msgs[-3:])
    ok &= bool(good)
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
