"""Window test of the unit of a CAD file (2026-12-25): the six New Study dialogs, Replace CAD File, and a study whose CAD
file is missing. Before, an STL file in inches or metres was read as millimetres without a word.

  W1  each dialog: a STEP file asks nothing; an STL of 2 x 3 x 5 shows the box, "millimetres" and its size; "inches" gives
      a scale of 25.4 and the size 50.8 x 76.2 x 127 mm; the study gets that scale
  W2  each dialog: an STL that would be 0.05 mm (or 12 m) across in millimetres cannot be accepted before a unit is chosen
  W3  each dialog: a path in quotation marks (Windows "Copy as path") is taken; a SOLIDWORKS part, an empty file, a file
      of another kind and a missing file are refused with a sentence that says what to do
  W4  Replace CAD File: a STEP file after an STL in inches has its own size (the old scale would enlarge it 25.4 times);
      an STL after a STEP file asks; Cancel leaves the study as it was
  W5  a study file whose STL is missing: a STEP file located instead has its own size
  W6  what the import changed (a loose face left out, loose faces joined into bodies) stands in the tree of all six
      windows, in the status bar of the structural, impact and flow windows, and in the report; a file whose faces do not
      close is refused in all six with the reason and the place

    python tests/gui_smoke_cad_units.py [--pictures] [structural] [granular] [illumination] ["free surface"] [impact] [flow]"""
import json
import os
import re
import sys
import time
import traceback

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, "tests"))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt, QTimer  # noqa: E402
from PySide6.QtWidgets import QApplication, QDialog, QMessageBox, QTreeWidget, QTreeWidgetItemIterator  # noqa: E402

import check_cad_units as cu  # noqa: E402  (the block of 2 x 3 x 5 in any unit)

OUT = os.path.join(ROOT, "tests", "_out", "cad_units")
PICTURES = "--pictures" in sys.argv
ONLY = [a for a in sys.argv[1:] if not a.startswith("-")]
fails, boxes = [], []


def want(window):
    return not ONLY or window in ONLY


def ok(name, good, text):
    print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)
    if not good:
        fails.append(name)


def dialogs():
    """(name, dialog, its unit box, its path line, function that chooses "file", function that returns the geometry)."""
    from flowstudio.gui import panels as fp
    from impactstudio.gui import panels as ip
    from solverstudio.gui import dem_ws, illum_ws, sph3d_ws, structural_ws

    def pick(combo):
        return lambda: combo.setCurrentIndex(combo.findData("file"))
    d = structural_ws.NewStructDialog(None, "static")
    yield "structural", d, d.unit, d.path, pick(d.src), d._ok, lambda d=d: d.geometry["scale_to_mm"]
    d = dem_ws.NewDemDialog(None)
    yield "granular", d, d.unit, d.path, pick(d.src), d._ok, lambda d=d: d.study.geometry["scale_to_mm"]
    d = illum_ws.NewIllumDialog(None)
    yield "illumination", d, d.unit, d.path, pick(d.src), d._ok, lambda d=d: d.study.geometry["scale_to_mm"]
    d = sph3d_ws.NewSph3dDialog(None)
    yield "free surface", d, d.unit, d.path, pick(d.src), d._ok, lambda d=d: d.geometry["scale_to_mm"]
    d = ip.NewStudyDialog(None)
    yield "impact", d, d.scale, d.path, pick(d.src), d._accept, lambda d=d: d.result_study().geometry.scale_to_mm
    d = fp.NewStudyDialog(None)
    yield "flow", d, d.units, d.path, pick(d.shape), d._ok, lambda d=d: d.study.geometry.scale_to_mm


def loose_files():
    """The files with loose faces of check_cad_units U7, made again: a cube and a surface beside it, two cubes without a solid,
    a cube without its lid."""
    import subprocess
    code = cu.LOOSE.split('save("two.igs"')[0] + """
save("two.igs", lambda: pair(20, 5, 5, 5))
save("open.igs", lambda: occ.addBox(0, 0, 0, 10, 10, 10), drop=[1])
save("with_surface.step", lambda: (occ.addBox(0, 0, 0, 10, 10, 10), occ.addRectangle(30, 0, 0, 8, 8)), keep=True)
gmsh.finalize()
"""
    subprocess.run([sys.executable, "-c", code, OUT, ""], check=True, timeout=600, stdout=subprocess.DEVNULL)
    return [os.path.join(OUT, n) for n in ("with_surface.step", "two.igs", "open.igs")]


def rows(widget):
    """Every line of every tree of a window."""
    out = []
    for t in widget.findChildren(QTreeWidget):
        it = QTreeWidgetItemIterator(t)
        while it.value():
            out.append(it.value().text(0))
            it += 1
    return out


def main():
    QApplication.setAttribute(Qt.AA_ShareOpenGLContexts)
    app = QApplication.instance() or QApplication(sys.argv)
    errs = []
    sys.excepthook = lambda t, v, tb: errs.append("".join(traceback.format_exception(t, v, tb))[-900:])
    for fn in ("information", "warning", "critical"):
        setattr(QMessageBox, fn, staticmethod(lambda *a, **_k: (boxes.append(str(a[2]) if len(a) > 2 else ""),
                                                               QMessageBox.Ok)[1]))
    os.makedirs(OUT, exist_ok=True)
    f = cu.base()
    step = cu.step_in(f["step"], "mm")
    part = cu.stl(os.path.join(OUT, "part.stl"), cu.SIZE)
    tiny = cu.stl(os.path.join(OUT, "tiny.stl"), cu.SIZE / 100)
    huge = cu.stl(os.path.join(OUT, "huge.stl"), cu.SIZE * 2400)
    sw, empty, other = (os.path.join(OUT, n) for n in ("part.SLDPRT", "empty.step", "picture.png"))
    for p, b in ((sw, b"x"), (empty, b""), (other, b"x")):
        with open(p, "wb") as fh:
            fh.write(b)

    for name, d, box, path, choose, accept, scale in dialogs():
        if not want(name):
            continue
        choose()
        d.show()
        app.processEvents()
        path.setText(step)
        app.processEvents()
        ok("W1", not box.isVisible() and not box.hint.isVisible(), f"{name}: a STEP file asks for no unit")
        path.setText(part)
        app.processEvents()
        ok("W1", box.isVisible() and box.scale() == 1.0 and "2 x 3 x 5 mm" in box.hint.text(),
           f"{name}: an STL shows the box with millimetres and its size ({box.hint.text()[-60:]!r})")
        box.setCurrentIndex(box.findData(25.4))
        app.processEvents()
        ok("W1", box.scale() == 25.4 and "50.8 x 76.2 x 127 mm" in box.hint.text(), f"{name}: in inches ({box.hint.text()[-60:]!r})")
        if PICTURES:
            d.grab().save(os.path.join(OUT, f"dialog_{name.replace(' ', '_')}.png"))
        for q, kind in ((tiny, "0.05 mm"), (huge, "12 m")):
            path.setText(q)
            app.processEvents()
            boxes.clear()
            accept()
            refused = d.result() != QDialog.Accepted and len(boxes) == 1 and "unit" in boxes[0]
            ok("W2", refused and box.currentData() is None, f"{name}: {kind} as millimetres is refused until a unit is chosen")
            if PICTURES and name == "structural":
                d.grab().save(os.path.join(OUT, f"dialog_{kind.replace(' ', '')}.png"))
        for q, word in ((sw, "STEP AP214"), (empty, "empty"), (other, "STEP, IGES, BREP or STL"),
                        (os.path.join(OUT, "gone.step"), "does not exist"), ("", "Choose a CAD file")):
            path.setText(q)
            choose()
            boxes.clear()
            accept()
            ok("W3", d.result() != QDialog.Accepted and len(boxes) == 1 and word in boxes[0],
               f"{name}: {os.path.basename(q) or 'no file'} is refused ({(boxes or ['nothing was said'])[0][:90]!r})")
        path.setText(f'"{part}"')
        choose()
        app.processEvents()
        box.setCurrentIndex(box.findData(25.4))
        boxes.clear()
        accept()
        good = d.result() == QDialog.Accepted and not boxes
        ok("W3", good and scale() == 25.4 and path.text() == part, f"{name}: a path in quotation marks is taken, the study "
           f"gets the scale {scale() if good else boxes}")
        d.close()

    # ------------------------------------------------------------------------------- Replace CAD File
    from solverstudio.gui import cad_unit, main as gm, projects, structural_ws
    from solverstudio.modules.structural import model as sm
    w = gm.MainWindow()
    w.show()

    def wait(cond, seconds=240):
        t0 = time.time()
        while not cond() and time.time() - t0 < seconds:
            app.processEvents()
            time.sleep(0.05)
        return cond()

    def size(ws):
        return np.ptp(np.asarray(ws.tess.nodes, float), axis=0)
    if want("structural"):
        geo = {"kind": "file", "path": part, "dims": {}, "scale_to_mm": 25.4, "source": part, "fragment": True}
        st = sm.StructStudy(name="Units", type="static")
        ws = structural_ws.StructuralWorkspace(st, geo, w._unique_workdir(st.name))
        ws.setWindowFlags(Qt.Widget)
        w._add(ws, st.name, "load")
        ok("W4", wait(lambda: ws.tess is not None), f"an STL in inches is loaded ({ws.geo_error or 'no error'})")
        ok("W4", np.allclose(size(ws), cu.SIZE * 25.4, rtol=1e-4), f"its size: {np.round(size(ws), 3)} mm")
        asked = []

        def answer(pick):
            """Answers the unit dialog as a user would: `pick` = the unit's mm, or None = Cancel."""
            def go():
                for d in app.topLevelWidgets():
                    if isinstance(d, QDialog) and d.isVisible() and hasattr(d, "box"):
                        asked.append(d.box.currentData())
                        if pick is None:
                            d.reject()
                        else:
                            d.box.setCurrentIndex(d.box.findData(pick))
                            d.accept()
                        return
                QTimer.singleShot(100, go)
            QTimer.singleShot(100, go)
        ws.replace_cad(step)
        ok("W4", wait(lambda: ws.tess is not None) and np.allclose(size(ws), cu.SIZE, rtol=1e-6) and not asked,
           f"replaced by a STEP file: {np.round(size(ws), 3)} mm, no question")
        before = dict(ws.geometry)
        answer(None)
        ws.replace_cad(part)
        ok("W4", len(asked) == 1 and ws.geometry == before and ws.tess is not None, "replaced by an STL, Cancel: the study is as before")
        answer(25.4)
        ws.replace_cad(part)
        ok("W4", wait(lambda: ws.tess is not None) and len(asked) == 2 and np.allclose(size(ws), cu.SIZE * 25.4, rtol=1e-4),
           f"replaced by an STL in inches: {np.round(size(ws), 3)} mm")
        ws.replace_cad(sw)
        ok("W4", ws.geometry["path"] == part and any("STEP AP214" in b for b in boxes), "a SOLIDWORKS part is refused with what to do")

        # ------------------------------------------------------------------------------- a study whose file is gone
        moved = cu.stl(os.path.join(OUT, "moved.stl"), cu.SIZE)
        ws.geometry = dict(ws.geometry, path=moved, scale_to_mm=25.4)
        proj = os.path.join(OUT, "units.ssproj")
        projects.write(ws, proj, "Units")
        os.remove(moved)
        with open(proj, encoding="utf-8") as fh:
            saved = json.load(fh)
        ok("W5", "moved.stl" in json.dumps(saved), "the study file names the STL that is gone")
        ws2 = projects.open_into(w, proj, ask_cad=lambda old: step)
        ws2 = getattr(ws2, "inner", ws2)
        ok("W5", wait(lambda: ws2.tess is not None) and np.allclose(size(ws2), cu.SIZE, rtol=1e-6),
           f"a STEP file located instead: {np.round(size(ws2), 3) if ws2.tess is not None else ws2.geo_error} mm")

    # ------------------------------------------------------------------------------- what the import changed is said
    beside, two, lidless = loose_files()
    from flowstudio.gui import panels as fp
    from impactstudio.gui import panels as ip
    from solverstudio.gui import dem_ws, illum_ws, sph3d_ws

    def opened(cls, new, path, source="src", accept="_ok"):
        """The window's own way to a new study: its dialog, filled in as a user would, then its workspace."""
        def fill(d):
            box = getattr(d, source)
            box.setCurrentIndex(box.findData("file"))
            d.path.setText(path)
            getattr(d, accept)()
            return d.result()
        old, cls.exec = cls.__dict__.get("exec"), fill
        n = w.tabs.count()
        try:
            new()
        finally:
            if old is None:
                del cls.exec
            else:
                cls.exec = old
        app.processEvents()
        assert w.tabs.count() > n or w.tabs.currentIndex() >= 0
        q = w.tabs.currentWidget()
        return getattr(q, "inner", q)

    def structural(path):
        s = sm.StructStudy(name="Import", type="static")
        q = structural_ws.StructuralWorkspace(s, {"kind": "file", "path": path, "dims": {}, "scale_to_mm": 1.0, "source": path,
                                                  "fragment": True}, w._unique_workdir(s.name))
        q.setWindowFlags(Qt.Widget)
        w._add(q, s.name, "load")
        return q
    windows = [("structural", structural),
               ("granular", lambda p: opened(dem_ws.NewDemDialog, w._new_dem, p)),
               ("illumination", lambda p: opened(illum_ws.NewIllumDialog, w._new_illum, p)),
               ("free surface", lambda p: opened(sph3d_ws.NewSph3dDialog, w._new_sph3d, p)),
               ("impact", lambda p: opened(ip.NewStudyDialog, w._new_impact, p, accept="_accept")),
               ("flow", lambda p: opened(fp.NewStudyDialog, w._new_flow, p, source="shape"))]
    for name, new in windows:
        if not want(name):
            continue
        for path, words in ((beside, "also holds 1 loose face that belongs to no solid. It was left out"),
                            (two, "12 loose faces and no solid. They were joined into 2 solid bodies")):
            boxes.clear()
            q = new(path)
            loaded = wait(lambda q=q: q.tess is not None or getattr(q, "geo_error", None), 300)
            for _ in range(20):
                app.processEvents()
            if name == "flow" and path == two:                    # (one connected space only: it says so, with its sign whole)
                said = " ".join(boxes)
                ok("W6", q.tess is None and "2 separate bodies that do not touch each other (volumes 1, 0.125 cm³)" in said,
                   f"flow, two.igs: two bodies that do not touch are refused ({ascii(said[:150])})")
                continue
            hits = [r for r in rows(q) if words in r]
            ok("W6", loaded and q.tess is not None and len(hits) == 1,
               f"{name}, {os.path.basename(path)}: the tree says {hits[0][:110]!r}" if hits else
               f"{name}, {os.path.basename(path)}: the tree says nothing ({getattr(q, 'geo_error', None) or 'no error'}; {rows(q)[:6]})")
            if name in ("structural", "impact", "flow"):
                bar = q.statusBar().currentMessage()
                ok("W6", words in bar, f"{name}: the status bar says {bar[-110:]!r}")
            if PICTURES:
                q.resize(1300, 800)
                app.processEvents()
                q.grab().save(os.path.join(OUT, f"import_{name.replace(' ', '_')}_{os.path.splitext(os.path.basename(path))[0]}.png"))
        boxes.clear()
        q = new(lidless)
        wait(lambda q=q: getattr(q, "geo_error", None) or q.tess is not None or boxes, 300)
        for _ in range(20):
            app.processEvents()
        said = " ".join(boxes) or str(getattr(q, "geo_error", ""))
        ok("W6", q.tess is None and "4 edges belong to one face only, for example at (0, " in said and "STEP" in said,
           f"{name}, open.igs: refused ({said[:230]!r})")

    if want("structural"):
        # the report of a study of the cube with the surface beside it
        from solverstudio.gui import export
        q = structural(beside)
        wait(lambda: q.tess is not None, 300)
        f = q.tess.find_face
        q.study.fixtures.append(sm.Fixture("fixed", [f([0, 5, 5])]))
        q.study.loads.append(sm.Load("force", [f([10, 5, 5])], 100.0, [1, 0, 0]))
        q.study.mesh_size = 3.0
        q.study.material = dict(name="Steel", E=200.0, nu=0.3, density=7850.0, yield_mpa=250.0, uts_mpa=400.0)
        q._changed()
        boxes.clear()
        q.run()
        done = wait(lambda: q.results_panel is not None or boxes, 900) and q.results_panel is not None
        page = export.report_html(q.results_panel, []) if done else ""
        ok("W6", re.search(r"with_surface\.step; size over all .{5,80}? mm\. Import: The file also holds 1 loose face "
                           r"that belongs to no solid\. It was left out\.", page),
           f"the report's Geometry line names it ({'report written' if done else boxes})")
    ok("--", not errs, f"errors in the window: {errs[:2] or 'none'}")
    ok("--", cad_unit.LABEL == "Unit of the file", "the label of the box")
    print("ALL PASS" if not fails else f"FAILED: {', '.join(sorted(set(fails)))}", flush=True)
    os._exit(1 if fails else 0)


if __name__ == "__main__":
    main()
