"""GUI smoke: the Actual view (request 2026-12-10: "for impact, have an actual view and show the material
breaking/snapping ... both, a simulation view just like what you have now as well as an actual view showing the real
world behavior").
  A1 a PLA block (failure strain 0.05) hits the rigid target at 60 m/s (OpenRadioss): in the Actual view the part is
     drawn in its material's look at true scale, without a colour bar; elements that reached the failure strain are
     gone (fewer elements in the last frame than in the first), and the status line says how many broke off
  A2 the Simulation view (colour plot) still works; the Actual view follows the animation slider
  A3 the section view cuts the parts in the Actual view and fills their cut faces
"""
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "_out", "gui_actual")
os.makedirs(OUT, exist_ok=True)

def gltf_ok(path):
    """A glTF file that viewers can open: JSON with meshes, accessors and its data inside (or beside it)."""
    import json as _json
    try:
        d = _json.load(open(path, encoding="utf-8"))
    except Exception as e:  # noqa: BLE001
        return False, f"not JSON: {e}"
    meshes, acc, bufs = d.get("meshes", []), d.get("accessors", []), d.get("buffers", [])
    inline = all(str(b.get("uri", "")).startswith("data:") or os.path.exists(os.path.join(os.path.dirname(path),
                                                                                           b.get("uri", "")))
                 for b in bufs)
    return bool(meshes) and bool(acc) and bool(bufs) and inline, f"{len(meshes)} meshes, {len(acc)} accessors, " \
        f"{sum(int(b.get('byteLength', 0)) for b in bufs)} bytes, {os.path.getsize(path)} on disk"


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication(sys.argv)
    from impactstudio.gui.main import apply_light_theme
    apply_light_theme(app)
    msgs, crashes = [], []
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, _fn=fn, **k: (msgs.append((_fn, str(a[2] if len(a) > 2 else a)[:400])),
                                                                          QMessageBox.Ok)[1]))
    QMessageBox.question = staticmethod(lambda *a, **k: QMessageBox.Discard)
    import traceback

    def hook(t, v, tb):
        crashes.append(f"{t.__name__}: {v}")
        traceback.print_exception(t, v, tb)
    sys.excepthook = hook
    from impactstudio.gui import main as im
    from impactstudio import model, materials
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(sec):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.02)

    w = im.MainWindow()
    w.resize(1400, 900)
    w.show()
    st = model.Study(name="PLA drop", type="drop")
    st.geometry = model.Geometry(kind="box", dims={"x": 20, "y": 20, "z": 10})
    st.drop = model.DropSetup(use_velocity=True, impact_velocity=60.0, friction=0.2, gravity_dir=[0.3, 0.2, -1.0],
                              time_after_impact_ms=0.25)
    st.run = model.RunSettings(end_time_ms=0.25, frames=20, self_contact=False)
    st.mesh.size_mm = 2.0
    w.study = st
    w.project_path = os.path.join(OUT, "pla_drop.impact")
    w.dirty = False
    w.load_geometry(new=True)
    t0 = time.time()
    while w.tess is None and time.time() - t0 < 120:
        pump(0.2)
    pla = materials.get("PLA (3D print, 100 % infill)").to_dict()
    for b in st.bodies:
        b.material = dict(pla)
    w.cross = None
    w._start_crosscheck = lambda *a, **k: None          # the second solver is not part of this test
    w.run_study()
    t0 = time.time()
    while (w.results_panel is None or w.frames is None) and time.time() - t0 < 1800:
        pump(0.5)
    rp = w.results_panel
    if rp is None:
        check("A1 run", False, str(msgs)[-400:])
        print("SOME FAIL")
        os._exit(1)
    pump(1.0)
    n_frames = len(w.frames)
    rp.slider.setValue(n_frames - 1)
    rp.view.setCurrentIndex(rp.view.findData("actual"))
    pump(1.0)
    v = w.viewer
    parts = [n for n in v.renderer.actors if str(n).startswith("part")]
    gone, total = w.frames.broken(n_frames - 1)
    n0, n1 = w.frames.mesh(0).n_cells, w.frames.mesh(n_frames - 1).n_cells
    msg = w.statusBar().currentMessage()
    look_ok = all(v.renderer.actors[n].GetProperty().GetColor() != (1.0, 1.0, 1.0) for n in parts)
    check("A1 Actual view: the part in its material's look, no colour bar; failed elements gone; the status says so",
          parts and look_ok and not v.scalar_bars and gone > 0 and n1 < n0 and n1 == total - gone
          and "broke off" in msg, f"{len(parts)} part(s); {gone} of {total} elements broke off; {n0} -> {n1} shown; "
          f"'{msg[:120]}'")
    w.grab().save(os.path.join(OUT, "a1_actual_last.png"))
    rp.slider.setValue(0)
    pump(0.5)
    first = [n for n in v.renderer.actors if str(n).startswith("part")]
    rp.view.setCurrentIndex(rp.view.findData("sim"))
    pump(0.8)
    check("A2 the Actual view follows the slider; the Simulation view (colour plot) is back with its colour bar",
          first and "result" in v.renderer.actors and v.scalar_bars, f"{len(first)} part(s) at frame 1")
    rp.view.setCurrentIndex(rp.view.findData("actual"))
    rp.slider.setValue(n_frames - 1)
    pump(0.5)
    v.set_section(on=True, axis=0, frac=0.5, auto_side=True)
    pump(0.5)
    caps = [n for n in v.renderer.actors if str(n).startswith("sec_cap") and not str(n).startswith("sec_cap_e")]
    check("A3 the section view cuts the parts in the Actual view and fills them", caps, f"{len(caps)} cut face(s) "
          f"{v.cap_error}")
    w.grab().save(os.path.join(OUT, "a3_actual_section.png"))
    v.set_section(on=False)
    # A4 pieces: face-connected pieces (a shared corner does not hold a piece on), coloured; caption names the solver
    import pyvista as pv
    from impactstudio import results as ires
    pts = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [1, 1, 1], [2, 2, 2], [2, 1, 2], [1, 2, 2]], float)
    cells = np.array([[4, 0, 1, 2, 3], [4, 1, 2, 3, 4], [4, 4, 5, 6, 7]]).ravel()  # 2 share a face, 1 only a corner
    syn = pv.UnstructuredGrid(cells, np.full(3, 10, np.uint8), pts)
    syn.cell_data["PART_ID"] = np.array([1, 1, 1])
    pc, _sh, shares = ires.fragments(syn)
    syn_ok = list(pc) == [0, 0, 1] and len(shares[1]) == 2
    piece_g, _s2, sh_last = ires.fragments(w.frames.mesh(n_frames - 1))
    off = sum(len(x) - 1 for x in sh_last.values())
    piece_actors = [n for n in v.renderer.actors if "_piece" in str(n)]
    cap = rp.actual_lab.text()
    check("A4 pieces: face-connected labelling, broken-off pieces coloured, caption names the solver and the rule",
          syn_ok and len(piece_actors) == off and "Computed by OpenRadioss" in cap and "one failure strain" in cap
          and rp.actual_lab.isVisible(),
          f"synthetic {list(pc)}; last frame: {off} piece(s) broke off, {len(piece_actors)} coloured; "
          f"'{re.sub('<[^>]+>', '', cap)[:160]}'")
    # A6 debris: each failed element carries on as one particle (Sol2SPH); none falls through the floor
    dpts, ddia, _dp = w.frames.debris(n_frames - 1)
    fl = w.floor_plane()
    below = 0
    if fl is not None and len(dpts):
        fp, fn = np.asarray(fl[0], float), np.asarray(fl[1], float)
        fn = fn / np.linalg.norm(fn)
        below = int(((dpts - fp) @ fn < -0.5 * ddia - 0.05).sum())
    deb_actors = [n for n in v.renderer.actors if str(n).startswith("debris_")]
    check("A6 debris: one particle per failed element, drawn at its size, none below the floor; caption says so",
          len(dpts) >= 0.95 * gone and len(dpts) <= gone and deb_actors and below == 0
          and "debris particles" in rp.actual_lab.text(),
          f"{len(dpts)} particles for {gone} failed elements, diameters {ddia.min() if len(ddia) else 0:.3g}-"
          f"{ddia.max() if len(ddia) else 0:.3g} mm, {below} below the floor, {len(deb_actors)} actor(s)")
    w.grab().save(os.path.join(OUT, "a6_debris.png"))
    # A5 a material with published Johnson-Cook constants: the caption gives its failure strain per stress state
    al = materials.get("Aluminum 6061-T6").to_dict()
    txt = rp._failure_text([model.BodySetup(tag=1, name="b", material=al)])
    check("A5 published Johnson-Cook constants: failure strain per stress state and the source", "Johnson-Cook" in txt
          and "0.47 in plain tension" in txt and "LLNL" in txt, txt[:220])
    w.dirty = False
    rp.view.setCurrentIndex(rp.view.findData("actual"))
    rp.slider.setValue(n_frames - 1)
    pump(0.5)
    gp = rp.export_gltf(os.path.join(OUT, "a7_actual.gltf"))
    good7, txt7 = gltf_ok(gp)
    check("A7 the Actual view (parts, pieces, debris) exports as glTF", good7, txt7)
    check("no warnings", not [m for m in msgs if m[0] in ("warning", "critical")], str(msgs)[:400])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL")
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
