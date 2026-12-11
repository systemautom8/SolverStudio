"""GUI smoke: radiation actual views (request 2026-12-10: "Radiation tracks and flux map (OpenMC + Geant4)"; an
actual view only draws state the solver computed, with a cross-check and a benchmark).

1 MeV photons on a 5 cm iron slab (the study's defaults), 100,000 photons, two codes: Geant4 and OpenMC (WSL) - or,
with the Windows solver pack (always with SOLVERSTUDIO_NO_WSL=1), Geant4 and SolverStudio's own photon Monte Carlo.
  R1 run VERIFIED on both codes; the table compares the mean path in the slab and the fluence just behind it
  R2 'Photon tracks - actual': 60-frame slow motion of the first code's own histories; few pieces at the start, the
     full tracks at the end, photons in flight in between; caption says who computed it and what is not drawn
  R3 'Photon fluence map - computed': the map is drawn; Geant4 agrees cell by cell (caption: median difference
     below 1 sigma); benchmark: on the beam between the source and the slab both codes give the exact fluence of the
     unscattered beam, 1 / cell cross-section (+ a little backscatter), within 1 %
  R4 graph 'Fluence along the beam': both codes and the exact unscattered beam, exportable
  R5 changing from the 10 cm map to the 2 m model re-fits the camera
"""
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_radiation")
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
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")          # captions print sigma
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
    from solverstudio.gui import main as gm
    ok = True

    def check(name, good, text=""):
        nonlocal ok
        ok &= bool(good)
        print(f"{name}: {text}  {'PASS' if good else 'FAIL'}", flush=True)

    def pump(sec=0.2):
        t0 = time.time()
        while time.time() - t0 < sec:
            app.processEvents()
            time.sleep(0.02)

    w = gm.MainWindow()
    w.resize(1500, 950)
    w.show()
    pump(0.5)
    ws = w._new_param("radiation")
    pump(0.8)
    ws.p["particles"] = 100000
    ws._changed()
    t0 = time.time()
    ws.run()
    while ws._job is not None and time.time() - t0 < 3600:
        pump(0.25)
    rp = ws.results_panel
    st = ws.out.get("status") if ws.out else str(ws.outcome)
    if rp is None:
        print("RUN FAILED", st, msgs)
        print("SOME FAIL")
        os._exit(1)
    rows = [rp.tbl.item(i, 0).text() for i in range(rp.tbl.rowCount())]
    res = [r for r in ws.out.get("res", []) if "error" not in r]
    first = res[0]["name"].split(" (")[0] if res else "?"      # OpenMC (WSL) or SolverStudio MC (Windows solver pack)
    from solverstudio.modules.systems import domains as D
    banner = rp.ban.text()
    # the banner says which pair ran: without WSL, SolverStudio's own photon Monte Carlo and Geant4
    pair_ok = ("without WSL" in banner and first == "SolverStudio MC") if D.rad_own_available() else first == "OpenMC"
    check("R1 run VERIFIED on two codes (Geant4 and OpenMC or SolverStudio MC); path in the slab and fluence behind it "
          "compared; the banner names the pair",
          st == "verified" and len(res) == 2 and any("path inside the slab" in x for x in rows)
          and any("just behind the slab" in x for x in rows) and any(r["name"].startswith("Geant4") for r in res)
          and pair_ok,
          f"{st}; {[r['name'] for r in res]}; path {[round(r.get('path_cm', 0), 4) for r in res]}, behind "
          f"{[round(r.get('behind', 0), 3) for r in res]}, {time.time() - t0:.0f} s")
    labels = [rp.view.itemText(i) for i in range(rp.view.count())]
    # R2 tracks
    it = next((i for i, x in enumerate(labels) if x.startswith("Photon tracks - actual")), -1)
    good2, txt2 = False, f"views {labels}"
    if it >= 0:
        rp.view.setCurrentIndex(it)
        pump(0.5)
        v = rp.current_view()
        cap = rp.caption.text()

        def n_pieces():
            a = ws.viewer.renderer.actors.get("tracks")
            return a.GetMapper().GetInput().GetNumberOfCells() if a is not None and a.GetVisibility() else 0

        def n_heads():
            a = ws.viewer.renderer.actors.get("photons")
            return a.GetMapper().GetInput().GetNumberOfPoints() if a is not None and a.GetVisibility() else 0
        rp.frame.setValue(1)
        pump(0.3)
        p_start, h_start = n_pieces(), n_heads()
        rp.frame.setValue(v.frames // 3)
        pump(0.3)
        p_mid, h_mid = n_pieces(), n_heads()
        w.grab().save(os.path.join(OUT, "r2_tracks_mid.png"))
        rp.frame.setValue(v.frames - 1)
        pump(0.3)
        p_end = n_pieces()
        w.grab().save(os.path.join(OUT, "r2_tracks_end.png"))
        good2 = (v.frames == 60 and p_start < p_mid < p_end and h_mid > 0 and f"Computed by {first}" in cap
                 and "Not drawn" in cap and rp.caption.isVisible())
        txt2 = (f"{v.frames} frames; pieces {p_start} -> {p_mid} -> {p_end}, photons in flight {h_start} / {h_mid}; "
                f"'{rp.frame_lab.text()[:60]}'; caption '{cap[:90]}'")
    check("R2 slow-motion tracks of the solver's own photon histories, with caption", good2, txt2)
    # R3 map + agreement + exact
    im = next((i for i, x in enumerate(labels) if x.startswith("Photon fluence map - computed")), -1)
    good3, txt3 = False, ""
    if im >= 0:
        rp.view.setCurrentIndex(im)
        pump(0.5)
        cap = rp.caption.text()
        m = re.search(r"median difference ([0-9.]+) σ", cap)
        spec = ws.spec
        exact_ok, dev = True, []
        for r in res:
            xc, mean, sd = spec._axis(ws.p, r)
            mu, _src = spec._mu(ws.p, ws.out)
            ex = spec._axis_exact(ws.p, r, mu)
            sel = (xc > -0.9) & (xc < -0.1)                # between the source (-1 cm) and the slab (0)
            d = float(np.max(np.abs(mean[sel] / ex[sel] - 1)))
            dev.append(round(d * 100, 3))
            exact_ok &= d < 0.01
        # half-value-layer ruler: tick k at k ln2 / mu (mu from NIST), and the solver's '1 in N gets through'
        mu, _src = spec._mu(ws.p, ws.out)
        hvl = np.log(2.0) / mu
        ticks = sorted((n, a) for n, a in ws.viewer.renderer.actors.items() if str(n).startswith("hvl_"))
        tick_x = [float(np.mean(np.asarray(a.GetBounds())[:2])) for _n, a in ticks]
        want = [k * hvl for k in range(1, int(ws.p["thickness_cm"] * 10.0 / hvl) + 1)]
        ruler_ok = len(tick_x) == len(want) and np.allclose(tick_x, want, atol=1e-6) and "half-value layer" in cap
        _pts, texts = rp.current_view().labels(0)
        tot = res[0]["total"]
        one_in = any(t_.startswith(f"1 in {1 / tot:.3g} photons gets through") for t_ in texts)
        good3 = (ws.viewer.renderer.actors.get("fluence") is not None and m is not None and float(m.group(1)) < 1.0
                 and exact_ok and ruler_ok and one_in)
        txt3 = (f"agreement '{m.group(0) if m else cap[:120]}'; beam before the slab vs exact: max dev {dev} %; "
                f"HVL {hvl / 10:.4g} cm, ticks at {np.round(tick_x, 2).tolist()} mm; labels {texts[2:]}")
        w.grab().save(os.path.join(OUT, "r3_map.png"))
    check("R3 computed fluence map; Geant4 agrees cell by cell; exact beam fluence before the slab", good3, txt3)
    # R4 graph
    gi = next((i for i in range(rp.graph.count()) if rp.graph.itemText(i).startswith("Fluence along the beam")), -1)
    good4, txt4 = False, ""
    if gi >= 0:
        rp.graph.setCurrentIndex(gi)
        pump(0.4)
        ser = rp.graphs[gi].series()
        names = [s[0] for s in ser]
        good4 = sum(1 for n in names if n.endswith("fluence")) == 2 and "exact uncollided" in names
        txt4 = str(names)
    check("R4 graph: both codes and the exact unscattered beam along the axis, exportable", good4, txt4)
    # R5 camera re-fit
    d_map = ws.viewer.camera.distance
    imod = labels.index("Model")
    rp.view.setCurrentIndex(imod)
    pump(0.5)
    d_mod = ws.viewer.camera.distance
    check("R5 changing from the map to the 2 m model re-fits the camera", d_mod > 5 * d_map,
          f"camera distance {d_map:.0f} -> {d_mod:.0f} mm")
    gp = rp.export_gltf(os.path.join(OUT, "r6_view.gltf"))
    good6, txt6 = gltf_ok(gp)
    check("R6 the 3-D view exports as glTF", good6, txt6)
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL", flush=True)          # os._exit below does not flush
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
