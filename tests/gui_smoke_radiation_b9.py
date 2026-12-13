"""GUI smoke: radiation shielding B9 (owner request 2026-12-10, "finish engineering for ... radiation gamma slab only"):
neutrons, slabs of up to three layers and a point source - every changed panel opened and applied in the real window.

  B1 Source panel: Particle (gamma rays / neutrons) and Source (beam / point source) choices; only the energy and the
     history count that apply are shown (photon energy and photons for a gamma beam, neutron energy and neutrons for
     neutrons, no energy for the 1 MeV point source); OK keeps the values and the tree shows them
  B2 Shield panel: 1 - 3 layers, each with its material and thickness - only the layers chosen are shown and the labels
     follow ('Layer 1 material (beam side)'); the model draws one slab per layer while editing; OK keeps; the tree
     lists the layers
  B3 refusals: neutrons through aluminium, a point source of neutrons, a point source in polyethylene - OK refuses
     with a message and the old values stay
  B4 neutron beam through 10 cm polyethylene + 5 cm iron + 5 cm lead, 14.1 MeV, 20,000 neutrons: VERIFIED (OpenMC under
     WSL + Geant4) - or, where OpenMC cannot run (no WSL, SOLVERSTUDIO_NO_WSL=1), Geant4 alone: 'not cross-checked'
     and the banner says plainly that OpenMC needs WSL; the table speaks of neutrons; reference exp(-sum Sigma_i t_i)
     of ENDF/B-VIII.0; the banner names both neutron libraries; neutron tracks in slow motion, neutron fluence map,
     uncollided beam, model; every graph; CSV and report
  B5 gamma beam through 3 cm iron + 1 cm lead: VERIFIED; the halving ticks run across both layers; views and graphs
  B6 1 MeV point source in lead, results at 2 mean free paths, 100,000 photons: VERIFIED; references: the exact
     uncollided flux and the published NUREG/CR-5740 buildup 1.68; 'Flux around the source' (shells as rings, a ring
     at the distance) and 'Model'; flux and buildup graphs; CSV and report
  B7 Reset every value: the one-slab gamma model of the defaults again
"""
import os
import re
import sys
import time

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np  # noqa: E402
from PySide6.QtCore import Qt  # noqa: E402
from PySide6.QtWidgets import QApplication, QMessageBox, QTreeWidgetItemIterator  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "gui_radiation_b9")
os.makedirs(OUT, exist_ok=True)


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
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
    from solverstudio.gui.param_ws import ParamPanel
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

    def items(ws):
        out, it = [], QTreeWidgetItemIterator(ws.tree)
        while it.value():
            out.append(it.value())
            it += 1
        return out

    def open_group(ws, key):
        ws._edit_item(next(i for i in items(ws) if i.data(0, Qt.UserRole) == ("group", key)))
        pump(0.3)
        return ws.panel

    def tree_text(ws, key):
        return next(i.text(0) for i in items(ws) if i.data(0, Qt.UserRole) == ("group", key))

    def choose(pan, k, v):
        w = pan.w[k]
        w.setCurrentIndex(w.findData(v))
        pump(0.15)

    def shown(pan, k):
        return not pan.w[k].isHidden()

    def label(pan, k):
        lab = pan._form.labelForField(pan.w[k])
        return lab.text() if lab is not None else ""

    def slabs(v):
        return sorted(n for n in v.renderer.actors if re.fullmatch(r"slab\d*", str(n)))

    def run_and_check(ws, tag, tmax=3600):
        t0 = time.time()
        ws.run()
        while ws._job is not None and time.time() - t0 < tmax:
            pump(0.25)
        rp = ws.results_panel
        st = ws.out.get("status") if ws.out else str(ws.outcome)
        if rp is None:
            return st, None, [], [], f"no results ({st}) {msgs[-1:]}"
        bad, gbad = [], []
        views = [rp.view.itemText(i) for i in range(rp.view.count())]
        for i in range(rp.view.count()):
            rp.view.setCurrentIndex(i)
            pump(0.3)
            vw = rp.current_view()
            for f in ([0, vw.frames // 2, vw.frames - 1] if vw.frames > 1 else [None]):
                if f is not None:
                    rp.frame.setValue(f)
                    pump(0.15)
                acts = [a for n, a in ws.viewer.renderer.actors.items() if hasattr(a, "GetBounds")]
                if not acts:
                    bad.append((views[i], f))
            w.grab().save(os.path.join(OUT, f"{tag}_view{i + 1}.png"))
        graphs = [rp.graph.itemText(i) for i in range(rp.graph.count())]
        for i in range(rp.graph.count()):
            rp.graph.setCurrentIndex(i)
            pump(0.25)
            axs = rp.fig.axes
            if not axs or not (axs[0].lines or axs[0].patches or axs[0].collections):
                gbad.append(graphs[i])
        csvp = rp.export_csv(os.path.join(OUT, f"{tag}.csv"))
        rep = rp.export_report(os.path.join(OUT, f"{tag}_report.html"))
        exp_ok = os.path.getsize(csvp) > 50 and os.path.getsize(rep) > 500
        return st, rp, views, graphs, (f"{time.time() - t0:.0f} s; empty views {bad}, empty graphs {gbad}, "
                                       f"exports {'ok' if exp_ok else 'MISSING'}") if (not bad and not gbad and exp_ok) \
            else f"empty views {bad}, empty graphs {gbad}, exports {exp_ok}"

    w = gm.MainWindow()
    w.resize(1500, 950)
    w.show()
    pump(0.5)
    ws = w._new_param("radiation")
    pump(0.8)
    v = ws.viewer
    # ---------------------------------------------------------------- B1 Source panel
    pan = open_group(ws, "source")
    good = isinstance(pan, ParamPanel) and {"ptype", "source", "energy_MeV", "n_energy_MeV", "particles",
                                            "n_particles"} <= set(pan.w)
    vis_gamma = (good and shown(pan, "energy_MeV") and not shown(pan, "n_energy_MeV") and shown(pan, "particles")
                 and not shown(pan, "n_particles"))
    choose(pan, "ptype", "neutron")
    vis_neutron = (shown(pan, "n_energy_MeV") and not shown(pan, "energy_MeV") and shown(pan, "n_particles")
                   and not shown(pan, "particles"))
    pan.w["n_energy_MeV"].setValue(14.1)
    pan.w["n_particles"].setValue(20000)
    pump(0.2)
    pan._ok()
    pump(0.3)
    kept = ws.panel is None and ws.p["ptype"] == "neutron" and abs(ws.p["n_energy_MeV"] - 14.1) < 1e-9
    tt = tree_text(ws, "source")
    check("B1 Source panel: particle choice, the energy that applies, OK keeps, tree shows it",
          vis_gamma and vis_neutron and kept and "14.1 MeV neutron pencil beam" in tt,
          f"gamma shows photon energy {vis_gamma}, neutron shows neutron energy {vis_neutron}; kept {kept}; tree '{tt}'")
    # ---------------------------------------------------------------- B2 Shield panel: three layers
    pan = open_group(ws, "shield")
    one = (shown(pan, "material") and shown(pan, "thickness_cm") and not shown(pan, "material2")
           and not shown(pan, "material3") and not shown(pan, "r_mfp") and label(pan, "material") == "Material")
    n0 = len(slabs(v))
    choose(pan, "n_layers", 3)
    three = shown(pan, "material2") and shown(pan, "material3") and label(pan, "material").startswith("Layer 1")
    choose(pan, "material", "polyethylene")
    pan.w["thickness_cm"].setValue(10.0)
    choose(pan, "material2", "iron")
    pan.w["thickness2_cm"].setValue(5.0)
    choose(pan, "material3", "lead")
    pan.w["thickness3_cm"].setValue(5.0)
    pump(0.4)
    n3 = len(slabs(v))
    w.grab().save(os.path.join(OUT, "b2_three_layers.png"))
    pan._ok()
    pump(0.3)
    kept = (ws.panel is None and ws.p["n_layers"] == 3 and ws.p["material"] == "polyethylene"
            and ws.p["material2"] == "iron" and ws.p["material3"] == "lead")
    tt = tree_text(ws, "shield")
    check("B2 Shield panel: three layers, only the chosen ones shown, labels follow, one slab drawn per layer, OK keeps",
          one and three and n0 == 1 and n3 == 3 and kept and "10 cm polyethylene + 5 cm iron + 5 cm lead" in tt,
          f"one layer: {one}; three: {three}; slabs drawn {n0} -> {n3}; kept {kept}; tree '{tt}'")
    # ---------------------------------------------------------------- B3 refusals
    refused = []
    for desc, setup in (("neutrons through aluminium", lambda pn: choose(pn, "material2", "aluminium")),):
        pan = open_group(ws, "shield")
        setup(pan)
        n_warn = sum(1 for m in msgs if m[0] == "warning")
        pan._ok()
        pump(0.2)
        refused.append((desc, ws.panel is not None and ws.p["material2"] == "iron"
                        and sum(1 for m in msgs if m[0] == "warning") == n_warn + 1))
        if ws.panel is not None:
            ws.panel.done.emit(False)
        pump(0.2)
    pan = open_group(ws, "source")
    choose(pan, "source", "point")                     # still neutrons
    n_warn = sum(1 for m in msgs if m[0] == "warning")
    pan._ok()
    pump(0.2)
    refused.append(("a point source of neutrons", ws.panel is not None and ws.p["source"] == "beam"
                    and sum(1 for m in msgs if m[0] == "warning") == n_warn + 1))
    if ws.panel is not None:
        ws.panel.done.emit(False)
    pump(0.2)
    warn_txt = [m[1][:90] for m in msgs if m[0] == "warning"]
    msgs[:] = [m for m in msgs if m[0] != "warning"]
    check("B3 OK refuses neutrons through aluminium and a point source of neutrons; old values stay",
          all(r for _d, r in refused), f"{refused}; messages {warn_txt}")
    # ---------------------------------------------------------------- B4 neutron run, three layers
    st, rp, views, graphs, txt = run_and_check(ws, "b4_neutron")
    rows = [rp.tbl.item(i, 0).text() for i in range(rp.tbl.rowCount())] if rp else []
    ref = [rp.tbl.item(i, rp.tbl.columnCount() - 1).text() for i in range(rp.tbl.rowCount())] if rp else []
    banner = rp.ban.text() if rp else ""
    import math
    from solverstudio.modules.systems import domains as D
    xs = D.rad_xs_cached("neutron", 14.1, ["polyethylene", "iron", "lead"]) or {}
    ex = math.exp(-sum(xs[m]["endf"] * t for m, t in (("polyethylene", 10.0), ("iron", 5.0), ("lead", 5.0)))) \
        if xs else None
    omc = D.rad_openmc_available()
    # with OpenMC (WSL) the two neutron codes agree; without it Geant4 runs alone and the study says so (never VERIFIED)
    st_ok = st == "verified" if omc else (st == "single" and "only under WSL" in banner)
    good = (st_ok and rp is not None and any("per source neutron" in r for r in rows)
            and ex is not None and ref and abs(float(ref[0]) / ex - 1) < 1e-4 and "G4NDL" in banner
            and "JEFF-3.3" in banner and any(x.startswith("Neutron tracks - actual") for x in views)
            and any(x.startswith("Neutron fluence map - computed") for x in views)
            and "Transmission through the layers" in graphs and "exports ok" in txt)
    check("B4 neutron beam through 3 layers: " + ("VERIFIED (OpenMC + Geant4)" if omc else
                                                  "Geant4 alone, 'not cross-checked', OpenMC-needs-WSL note") +
          ", neutron rows, reference exp(-sum Sigma t), libraries named, neutron tracks + map, graphs, exports", good,
          f"{st}; rows {rows[:2]}; ref {ref[:1]} vs {ex}; views {views}; graphs {graphs}; {txt}; banner "
          f"'{banner[:160]}'")
    first_n = next((r["name"].split(" (")[0] for r in (ws.out or {}).get("res", []) if "error" not in r), "?")
    rep = open(os.path.join(OUT, "b4_neutron_report.html"), encoding="utf-8").read() if rp else ""
    check("B4 report lists the values that apply, under their labels (layer 3, neutron energy; no photon energy, no "
          "distance from a point source)",
          "Layer 3 material" in rep and "Neutron energy" in rep and "Photon energy" not in rep
          and "Distance from the source" not in rep and "Layer 1 material (beam side)" in rep, f"{len(rep)} characters")
    if rp is not None:
        it = next((i for i, x in enumerate(views) if x.startswith("Neutron tracks")), -1)
        if it >= 0:
            rp.view.setCurrentIndex(it)
            pump(0.4)
            cap, ft = rp.caption.text(), rp.frame_lab.text()
            check("B4 neutron tracks: caption says who computed them and what is not drawn; time on a log scale",
                  f"Computed by {first_n}" in cap and "Not drawn" in cap and "log scale" in ft,
                  f"'{cap[:110]}'; '{ft[:90]}'")
        ws.close_results()
        pump(0.3)
    # ---------------------------------------------------------------- B5 gamma beam, two layers
    pan = open_group(ws, "source")
    choose(pan, "ptype", "gamma")
    pan.w["energy_MeV"].setValue(1.0)
    pan.w["particles"].setValue(50000)
    pan._ok()
    pump(0.3)
    pan = open_group(ws, "shield")
    choose(pan, "n_layers", 2)
    choose(pan, "material", "iron")
    pan.w["thickness_cm"].setValue(3.0)
    choose(pan, "material2", "lead")
    pan.w["thickness2_cm"].setValue(1.0)
    pan._ok()
    pump(0.3)
    st, rp, views, graphs, txt = run_and_check(ws, "b5_gamma_two_layers")
    tick_ok, ticks = False, []
    if rp is not None:
        im = next((i for i, x in enumerate(views) if x.startswith("Photon fluence map - computed")), -1)
        if im >= 0:
            rp.view.setCurrentIndex(im)
            pump(0.4)
            ticks = sorted(float(np.mean(np.asarray(a.GetBounds())[:2])) for n, a in ws.viewer.renderer.actors.items()
                           if str(n).startswith("hvl_"))
            # exact optical depth: NIST mu of iron 3 cm then lead: the k-th tick where the depth is k ln 2
            mu_fe, mu_pb = D.NIST_MU["iron"][1.0] * 7.874, D.NIST_MU["lead"][1.0] * 11.35
            want = []
            for k in range(1, 20):
                tau = k * math.log(2)
                x = tau / mu_fe if tau <= 3 * mu_fe else 3 + (tau - 3 * mu_fe) / mu_pb
                if x <= 4.0:
                    want.append(x * 10.0)
            tick_ok = len(ticks) == len(want) and np.allclose(ticks, want, atol=0.02)
    check("B5 gamma beam through iron + lead: VERIFIED, halving ticks across both layers, views and graphs, exports",
          st == "verified" and tick_ok and "exports ok" in txt,
          f"{st}; ticks {np.round(ticks, 2).tolist()} mm; {txt}")
    if rp is not None:
        ws.close_results()
        pump(0.3)
    # ---------------------------------------------------------------- B6 point source in lead
    pan = open_group(ws, "source")
    choose(pan, "source", "point")
    point_hides_energy = not shown(pan, "energy_MeV") and not shown(pan, "n_energy_MeV")
    pan.w["particles"].setValue(100000)
    pan._ok()
    pump(0.3)
    pan = open_group(ws, "shield")
    shield_point = (shown(pan, "material") and shown(pan, "r_mfp") and not shown(pan, "n_layers")
                    and not shown(pan, "thickness_cm") and label(pan, "material").startswith("Medium"))
    choose(pan, "material", "polyethylene")
    n_warn = sum(1 for m in msgs if m[0] == "warning")
    pan._ok()
    pump(0.2)
    refused_pe = ws.panel is not None and sum(1 for m in msgs if m[0] == "warning") == n_warn + 1
    choose(pan, "material", "lead")
    pan.w["r_mfp"].setValue(2.0)
    pump(0.3)
    medium = [n for n in v.renderer.actors if str(n) == "medium"]
    pan._ok()
    pump(0.3)
    msgs[:] = [m for m in msgs if m[0] != "warning"]
    check("B6a point source: no energy field (1 MeV), the Shield panel asks for the medium and the distance only, "
          "polyethylene refused, the model is a sphere of the medium",
          point_hides_energy and shield_point and refused_pe and medium and ws.panel is None
          and ws.p["material"] == "lead" and abs(ws.p["r_mfp"] - 2.0) < 1e-9,
          f"energy hidden {point_hides_energy}; shield fields {shield_point}; PE refused {refused_pe}; "
          f"medium drawn {bool(medium)}; tree '{tree_text(ws, 'shield')}'")
    st, rp, views, graphs, txt = run_and_check(ws, "b6_point_lead")
    rows = [rp.tbl.item(i, 0).text() for i in range(rp.tbl.rowCount())] if rp else []
    ref = {rp.tbl.item(i, 0).text(): rp.tbl.item(i, rp.tbl.columnCount() - 1).text()
           for i in range(rp.tbl.rowCount())} if rp else {}
    b_ref = next((x for k, x in ref.items() if k.startswith("Exposure buildup")), "-")
    u_ref = next((x for k, x in ref.items() if k.startswith("Uncollided flux")), "-")
    first_p = next((r["name"].split(" (")[0] for r in (ws.out or {}).get("res", []) if "error" not in r), "?")
    i_disc = next((i for i, x in enumerate(views) if x.startswith(f"Flux around the source - computed ({first_p}")),
                  -1)
    good = (st == "verified" and b_ref.strip() == "1.68" and u_ref not in ("-", "") and i_disc >= 0
            and "Exposure buildup factor vs distance (both codes, published)" in graphs
            and "Flux vs distance (both codes, exact uncollided)" in graphs and "exports ok" in txt)
    rings = []
    if rp is not None and i_disc >= 0:
        rp.view.setCurrentIndex(i_disc)
        pump(0.4)
        rings = [n for n in ws.viewer.renderer.actors if str(n) in ("flux", "distance")]
        cap = rp.caption.text()
        good &= len(rings) == 2 and "buildup" in cap and f"Computed by {first_p}" in cap
        w.grab().save(os.path.join(OUT, "b6_flux_disc.png"))
    check("B6b point source run: VERIFIED, exact uncollided flux and NUREG/CR-5740 buildup 1.68 as references, the "
          "flux disc with the distance ring, both graphs, exports", good,
          f"{st}; rows {rows}; ref buildup {b_ref}, ref uncollided {u_ref}; views {views}; graphs {graphs}; "
          f"actors {rings}; {txt}")
    rep = open(os.path.join(OUT, "b6_point_lead_report.html"), encoding="utf-8").read() if rp else ""
    check("B6c report: the medium and the distance, no layers or slab thickness",
          "Medium (all around the source)" in rep and "Distance from the source" in rep and "Layer 2" not in rep
          and "Slab thickness" not in rep and "Neutron energy" not in rep, f"{len(rep)} characters")
    if rp is not None:
        ws.close_results()
        pump(0.3)
    # ---------------------------------------------------------------- B7 back to the defaults
    ws.reset_all()
    pump(0.5)
    check("B7 Reset every value: the one-slab gamma model again", len(slabs(v)) == 1 and ws.p["source"] == "beam"
          and ws.p["ptype"] == "gamma" and "medium" not in v.renderer.actors, f"slabs {slabs(v)}")
    w.close_tab(w.tabs.indexOf(ws))
    pump(0.5)
    warn = [m for m in msgs if m[0] in ("warning", "critical")]
    check("no unexpected warnings", not warn, str(warn)[:300])
    check("no crashes", not crashes, str(crashes)[:300])
    print("ALL PASS" if ok else "SOME FAIL", flush=True)          # os._exit below does not flush
    os._exit(0 if ok else 1)


if __name__ == "__main__":
    main()
