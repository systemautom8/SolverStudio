"""Export of results: a video of the animated result and a one-page analysis report (PDF + HTML).

Both work from the results panel of a structural-type workspace (static, frequency, buckling, thermal, nonlinear,
fatigue, contact, coupled, acoustic, electric, RF cavity): the panel exposes `redraw()` with an animation factor.
"""
from __future__ import annotations

import datetime
import html
import os

import numpy as np

from ..modules.structural import model as sm


def _frames_factors(study_type, n):
    """Animation factor per frame. Modes swing through a full cycle; everything else is loaded 0 -> 100 % and held."""
    if study_type in ("frequency", "buckling", "acoustic", "em_cavity"):
        return [float(np.sin(2 * np.pi * k / n)) for k in range(n)]
    if study_type == "vibroacoustic":            # mode shapes and in-phase response fields swing through a cycle
        return [float(np.sin(2 * np.pi * k / n)) for k in range(n)]
    if study_type == "harmonic":                # one cycle of the steady response: the fraction of the period
        return [k / n for k in range(n)]
    up = int(n * 0.7)
    return [k / max(up - 1, 1) for k in range(up)] + [1.0] * (n - up)


def export_video(panel, path, frames=48, fps=16, progress=None):
    """Write an .mp4 (H.264) or .gif of the current result plot. Returns the path written."""
    import imageio
    ws = panel.ws
    from PySide6.QtWidgets import QApplication
    fac = _frames_factors(ws.study.type, frames)
    # (every field with a time history: found 2026-12-13 creep and liquid fraction played a ramp of one frame)
    timed = getattr(panel, "has_time", False) and panel.field.currentData() in ("temp", "dyn_u", "dyn_vm", "creep_u",
                                                                                 "liquid")
    if timed:                                   # transient result: play the saved time history itself
        fac = list(range(panel.time.maximum() + 1))
        t_was = panel.time.value()
    imgs = []
    try:
        for k, f in enumerate(fac):
            if timed:
                panel.time.setValue(f)
            else:
                panel._anim = f
            panel.redraw()
            QApplication.processEvents()
            img = np.asarray(ws.viewer.screenshot(return_img=True))
            h, w = img.shape[0] // 2 * 2, img.shape[1] // 2 * 2          # H.264 needs even sizes
            imgs.append(img[:h, :w, :3].copy())
            if progress:
                progress(k + 1, len(fac))
    finally:
        panel._anim = None
        if timed:
            panel.time.setValue(t_was)
        panel.redraw()
    if path.lower().endswith(".gif"):
        imageio.mimsave(path, imgs, duration=1.0 / fps, loop=0)
    else:
        if not path.lower().endswith(".mp4"):
            path += ".mp4"
        with imageio.get_writer(path, fps=fps, codec="libx264", quality=8, macro_block_size=2,
                                pixelformat="yuv420p") as wr:
            for im in imgs:
                wr.append_data(im)
    return path


def _fmt(v):
    if v is None:
        return "-"
    return f"{v:.5g}"


def _unconv(ws):
    from ..modules.structural import multiphysics
    return multiphysics.not_converged(ws.results or [])


def report_html(panel, image_paths):
    ws = panel.ws
    st, mesh = ws.study, ws.mesh
    status, names, rows, worst = ws.verdict if ws.verdict else ("single", [r.solver for r in ws.results], [], 0.0)
    from ..modules.structural import solvers
    tol = solvers.tol_text((getattr(ws, "_st_run", None) or st).type)     # as solved (static + contact -> contact)
    col = {"verified": "#1e7d32", "disagree": "#c62828", "single": "#b26a00",
           "unconverged": "#c62828"}.get(status, "#b26a00")
    head = {"verified": f"VERIFIED - {len(names)} independent solvers agree (largest difference {worst * 100:.2g} %, "
                        f"tolerance {tol})",
            "disagree": f"UNVERIFIED - the solvers differ by {worst * 100:.3g} % (tolerance {tol}). "
                        "Do not use these numbers until the cause is found.",
            "single": "NOT CROSS-CHECKED - only one solver ran this study, or the solvers had no result in common",
            "partial": f"PARTLY CROSS-CHECKED - the solvers agree where both gave a value (largest difference "
                       f"{worst * 100:.2g} %, tolerance {tol}); some results came from one solver only",
            "unconverged": ("NOT CONVERGED - the damage solution was not found at every load increment ("
                            if st.type == "composite_damage" else
                            "NOT CONVERGED - the two-way coupled iteration found no solution (") + "; ".join(
                f"{s}: {msg}" for s, msg in _unconv(ws)) + "). The fields are the last iterate, not a solution."
            }.get(status, status)
    e = html.escape
    m = st.material
    geo = ws.geometry
    gtxt = (os.path.basename(geo.get("path", "")) if geo.get("kind") == "file" else
            f"{geo.get('kind')} " + ", ".join(f"{k} {v:g}" for k, v in (geo.get("dims") or {}).items()
                                               if isinstance(v, (int, float))))
    setup = [("Study", f"{st.name} - {sm.STUDY_TYPES.get(st.type, st.type)}"), ("Geometry", gtxt),
             ("Material", f"{m.get('name', '?')}: E {m.get('E', 0):g} GPa, nu {m.get('nu', 0):g}, "
                          f"density {m.get('density', 0):g} kg/m3" + "".join(
                              f"; body {b}: {bm.get('name', '?')} (E {bm.get('E', 0):g} GPa, nu {bm.get('nu', 0):g}, "
                              f"density {bm.get('density', 0):g} kg/m3)"
                              for b, bm in sorted((getattr(st, "body_materials", None) or {}).items())
                              if bm and bm != m)),
             ("Mesh", mesh.summary() + (", 27-node bricks" if getattr(mesh, "is_hex", False) else
                                        ", 10-node tetrahedra" if mesh.quadratic else ", 4-node tetrahedra"))]
    if st.type in ("thermal", "thermal_stress"):
        setup.append(("Thermal", f"conductivity {st.conductivity:g} W/m.K" + (
            f", expansion {st.alpha * 1e6:g}e-6 /K, reference {st.t_ref:g} C" if st.type == "thermal_stress" else "")))
    if st.fixtures:
        setup.append(("Fixtures", "; ".join(f"{sm.FIXTURES.get(f.kind, f.kind)} on {len(f.faces)} face(s)" for f in st.fixtures)))
    if st.loads:
        setup.append(("Loads", "; ".join(f"{l.name or l.kind}: {l.value:g}" + (f" on {len(l.faces)} face(s)" if l.faces else "")
                                         for l in st.loads)))
    if st.ortho:
        from ..modules.structural import composite_failure as cf
        o = st.ortho
        txt = (f"orthotropic: E1 {o['E1']:g}, E2 {o['E2']:g}, E3 {o['E3']:g} GPa; fibre direction "
               f"({', '.join(f'{x:g}' for x in o.get('dir1', []))})")
        if cf.has_strengths(o):
            txt += (f"; first-failure check: {cf.CRITERIA.get(o.get('criterion', 'tsai_wu'))}, Xt {o['Xt']:g}, Xc {o['Xc']:g}, "
                    f"Yt {o['Yt']:g}, Yc {o['Yc']:g}, S12 {o['S12']:g}, S23 {float(o.get('S23', 0) or 0) or o['S12']:g} MPa "
                    f"(strengths as entered by the user" + ("" if st.type == "composite_damage" else
                                                            "; homogenised part, no progressive damage or delamination") + ")")
        if o.get("layup"):
            from ..modules.structural import laminate, ortho as _or
            n3 = _or.axes(o)[2]
            txt += (f"; layup {laminate.describe(o)}, first ply at the low side of the stacking direction "
                    f"({n3[0]:.3g}, {n3[1]:.3g}, {n3[2]:.3g}), angles about that direction from the fibre direction; "
                    "plies perfectly bonded, mesh cut at the ply interfaces, stresses evaluated ply by ply")
        setup.append(("Composite", txt))
    if st.type == "composite_damage":
        from . import damage_gui
        setup.append(("Damage model", damage_gui.summary(st)))
    if st.type == "manufacturing":
        from . import mfg_gui
        setup.append(("Process", mfg_gui.summary(st)))
    if st.type == "nonlinear" and st.hyper:
        c10, c01, d1 = sm.hyper_params(st)
        setup.append(("Material model", f"rubber-like, {sm.HYPER_MODELS.get(st.hyper.get('model'), '?')}: C10 {c10:g} MPa"
                                        + (f", C01 {c01:g} MPa" if c01 else "") + f", D1 {d1:g} /MPa (shear modulus "
                                        f"{2 * (c10 + c01):.4g} MPa, bulk modulus {2 / d1:.4g} MPa); large deflection; "
                                        f"the elastic constants of the material above are not used"))
    if st.type == "fatigue":
        from ..modules.structural import fatigue as ft
        c = ft.study_curve(st)
        if st.fat_history:
            cyc = ft.block_cycles(history=st.fat_history)
            load = (f"load history of {len(st.fat_history)} points per block, rainflow-counted: "
                    f"{sum(x[2] for x in cyc):g} cycles, largest range {max(x[0] for x in cyc):g} x the applied load; "
                    f"Miner's rule; design life {st.cycles:g} blocks")
        else:
            load = f"constant amplitude, R = {st.load_ratio:g}; design life {st.cycles:g} cycles"
        setup.append(("Fatigue", f"{load}; mean-stress correction: {ft.METHODS.get(st.fat_method, st.fat_method)}; "
                                 f"S-N curve {c['S1']:g} MPa at {c['N1']:g} to {c['S2']:g} MPa at {c['N2']:g} cycles, "
                                 + ("endurance limit below that" if c["endurance"] else "curve continues below that")))
    if st.type == "contact":
        setup.append(("Contact", f"{len(st.contact_pairs)} pair(s), " + ("frictionless" if st.friction <= 0 else f"friction {st.friction:g}")))
    if st.type == "harmonic":
        from .structural_ws import harmonic_summary
        r0 = next((r for r in ws.results if r.harm), None)
        pn = mesh.nodes[int(np.ravel(r0.harm["h_probe"])[0])] if r0 is not None else None
        setup.append(("Harmonic", harmonic_summary(st).split(": ", 1)[1] + "; loads = amplitudes of F sin(2 pi f t); "
                      "modal superposition" + (f"; response point ({pn[0]:.4g}, {pn[1]:.4g}, {pn[2]:.4g}) mm"
                                               if pn is not None else "")))
    if st.type == "vibroacoustic":
        from . import vibro_gui
        setup.append(("Vibro-acoustics", vibro_gui.summary(st).split(": ", 1)[1] + "; monolithic u-p (structure "
                      "displacement and fluid pressure solved together)"))
    if st.type == "shock":
        from .structural_ws import shock_summary
        setup.append(("Response spectrum", shock_summary(st).split(": ", 1)[1] + "; the fixtures are the base"))
    rows_html = ""
    for k, vals, sp in [(r[0], r[1], r[2]) for r in rows]:
        rows_html += ("<tr><td>" + e(str(k)) + "</td>" + "".join(f"<td align='right'>{_fmt(v)}</td>" for v in vals)
                      + f"<td align='right'>{'' if sp is None else f'{sp * 100:.2g} %'}</td></tr>")
    # peak stress and factor of safety per solver (stress recovered from each solver's own displacement field)
    if st.type == "dynamic" and all(r.frames is not None for r in ws.results):
        # peak stress over time: the frame with the largest displacement of each solver's own history
        from ..modules.structural import stress
        vms, dfos = [], []
        for r in ws.results:
            fr = np.asarray(r.frames)
            ip = int(np.argmax(np.linalg.norm(fr, axis=2).max(axis=1)))
            vm_, sy_n = stress.study_stress(st, mesh, fr[ip])
            vms.append(float(np.max(vm_)))
            ok_ = (sy_n > 0) & (vm_ > 0)                 # each body against its own yield (found 2026-12-13)
            dfos.append(float(np.min(sy_n[ok_] / vm_[ok_])) if ok_.any() else None)
        sp = (max(vms) - min(vms)) / (max(vms) or 1.0) if len(vms) > 1 else None
        rows_html += ("<tr><td>max von Mises stress at the largest deflection (MPa)</td>"
                      + "".join(f"<td align='right'>{_fmt(v)}</td>" for v in vms)
                      + f"<td align='right'>{'' if sp is None else f'{sp * 100:.2g} %'}</td></tr>")
        if any(f is not None for f in dfos):
            rows_html += ("<tr><td>factor of safety on yield at that instant</td>"
                          + "".join(f"<td align='right'>{_fmt(f) if f is not None else '-'}</td>" for f in dfos)
                          + "<td></td></tr>")
    if st.type in ("static", "thermal_stress", "contact", "fatigue") and all(r.disp is not None for r in ws.results):
        from ..modules.structural import stress
        vms, foss = [], []
        o_ = st.ortho if st.type in ("static", "fatigue") else {}          # (the solved material: see solvers)
        Ct = None
        if o_ and not o_.get("layup"):
            from ..modules.structural.ortho import C_tensor
            Ct = C_tensor(o_)
        for r in ws.results:
            if o_ and o_.get("layup"):                   # each ply in its own axes, as the results panel
                from ..modules.structural import laminate
                vm = laminate.nodal_von_mises(mesh, r.disp, o_)
                sy_n = np.zeros_like(vm)
            else:
                # the composite tensor when there is one, as the results panel (found 2026-12-13: isotropic here)
                vm, sy_n = stress.study_stress(st, mesh, r.disp, temp=r.temp if st.type == "thermal_stress" else None,
                                               C=Ct)
                if o_:
                    sy_n = np.zeros_like(vm)              # a yield strength means nothing for a composite
            vms.append(float(np.max(vm)))
            ok_ = (sy_n > 0) & (vm > 0)                  # each body against its own yield strength
            foss.append(float(np.min(sy_n[ok_] / vm[ok_])) if ok_.any() else None)
        sp = (max(vms) - min(vms)) / (max(vms) or 1.0) if len(vms) > 1 else None
        rows_html += ("<tr><td>max von Mises stress (MPa)</td>" + "".join(f"<td align='right'>{_fmt(v)}</td>" for v in vms)
                      + f"<td align='right'>{'' if sp is None else f'{sp * 100:.2g} %'}</td></tr>")
        sy = float(m.get("yield_mpa", 0) or 0)
        from ..modules.structural.model import has_body_materials
        if has_body_materials(st) and any(f is not None for f in foss):
            rows_html += ("<tr><td>factor of safety on yield (each body against its own yield strength; a body without "
                          "one - elastic only, brittle - is not included)</td>"
                          + "".join(f"<td align='right'>{_fmt(f) if f is not None else '-'}</td>" for f in foss)
                          + "<td></td></tr>")
        elif sy > 0 and not o_:                          # (a composite: the strength ratio, not a yield factor)
            rows_html += ("<tr><td>factor of safety on yield (" + _fmt(sy) + " MPa)</td>"
                          + "".join(f"<td align='right'>{_fmt(sy / v) if v > 0 else '-'}</td>" for v in vms) + "<td></td></tr>")
    conv_html = ""
    cres = getattr(ws, "convergence", None)
    if cres:
        from ..modules.structural import convergence as cv
        cstat, ctext = cv.summary(cres)
        ccol = "#1e7d32" if cstat == "converged" else "#b26a00"
        chead = "".join(f"<th>{h:.3g} mm<br>{c:,} cells</th>" for h, c in zip(cres["sizes"], cres["cells"]))
        crow = ""
        for k, vals, r in cres["rows"]:
            crow += ("<tr><td>" + e(str(k)) + "</td>" + "".join(f"<td align='right'>{_fmt(v)}</td>" for v in vals)
                     + f"<td align='right'>{'-' if r['extrapolated'] is None else _fmt(r['extrapolated'])}</td>"
                     + f"<td align='right'>&plusmn; {r['gci'] * 100:.2g} %</td><td>{e(cv.describe(r))}</td></tr>")
        conv_html = (f"<h3>Mesh convergence check ({e(cres['solver'])})</h3>"
                     f"<table width='100%' cellpadding='6'><tr><td bgcolor='{ccol}'><font color='white'><b>{e(ctext)}"
                     f"</b></font></td></tr></table>"
                     f"<table border='1' cellspacing='0' cellpadding='4'><tr><th align='left'>Result</th>{chead}"
                     f"<th>Extrapolated</th><th>Est. error, finest mesh</th><th>Behaviour</th></tr>{crow}</table>")
    ad = getattr(ws, "adapt_info", None)
    if ad:
        acol = "#1e7d32" if ad["status"] == "reached" else "#b26a00"
        arow = "".join(f"<tr><td align='right'>{i}</td><td align='right'>{h['cells']:,}</td><td align='right'>{h['nodes']:,}</td>"
                       f"<td align='right'>{h['error'] * 100:.2f} %</td>"
                       f"<td align='right'>{_fmt(h['outputs']['max von Mises stress (MPa)'])}</td>"
                       f"<td align='right'>{_fmt(h['outputs']['max displacement (mm)'])}</td></tr>"
                       for i, h in enumerate(ad["history"]))
        conv_html += (f"<h3>Adaptive mesh refinement ({e(ad['solver'])})</h3>"
                      f"<table width='100%' cellpadding='6'><tr><td bgcolor='{acol}'><font color='white'><b>{e(ad['text'])}"
                      f"</b></font></td></tr></table>"
                      f"<table border='1' cellspacing='0' cellpadding='4'><tr><th>Pass</th><th>Elements</th><th>Nodes</th>"
                      f"<th>Estimated error</th><th>Max von Mises (MPa)</th><th>Max displacement (mm)</th></tr>{arow}</table>"
                      f"<p style='color:#555'>Estimated error: stress error in the energy norm relative to the total "
                      f"(Zienkiewicz-Zhu). All solvers above ran on the mesh of the last pass.</p>")
    if st.type != "composite_damage" and any(getattr(r, "coupling", None) for r in (ws.results or [])):
        from .structural_ws import coupling_text            # two-way coupling: convergence per solver (C4)
        hrows = "".join(f"<tr><td>{e(r.solver)}</td><td>{e(' '.join(f'{h[1]:.2e}' for h in r.coupling['history'][-8:]))}"
                        f"</td></tr>" for r in ws.results if r.coupling and r.coupling.get("history"))
        conv_html += ("<h3>Two-way coupling</h3><p>" + coupling_text(ws) + "</p><table border='1' cellspacing='0' "
                      "cellpadding='4'><tr><th>Solver</th><th>Last residuals</th></tr>" + hrows + "</table>")
    if st.type == "static" and st.crack and st.crack.get("model") == "full":
        from .structural_ws import crack_text
        conv_html += ("<h3>Fracture mechanics</h3>" + crack_text(ws) +
                      "<p style='color:#555'>Full model: the crack is a surface inside the part with two free faces. "
                      "K_I, K_II, K_III: interaction integral (domain form, Williams' auxiliary fields) on a ring "
                      "around each tip; 'inner / outer ring' compares two rings (K does not depend on the ring). K from "
                      "the jump of the displacement across the crack faces is an independent estimate. Kink angle: "
                      "maximum tangential stress (Erdogan &amp; Sih 1963). No fracture toughness is built in.</p>")
    elif st.type == "static" and st.crack:
        from .structural_ws import crack_text
        conv_html += ("<h3>Fracture mechanics</h3>" + crack_text(ws) +
                      "<p style='color:#555'>J: domain integral on a ring around the crack front (the elements at the "
                      "tip are not used); 'inner / outer ring' is the difference between two rings - J does not depend "
                      "on the ring, so a small difference means the mesh is fine enough. K_I from the crack opening is "
                      "an independent estimate (displacement correlation). No fracture toughness is built in.</p>")
    if st.type == "harmonic" and any(r.harm for r in ws.results):
        from .structural_ws import harmonic_text
        conv_html += ("<h3>Harmonic response</h3><p>" + harmonic_text(ws) + "</p><p style='color:#555'>Each solver "
                      "computes its own modes (scaled to unit modal mass) and sums phi_i phi_i^T F / (w_i^2 - w^2 + "
                      "2 i zeta w_i w) over them; the sweep includes every natural frequency in it and the peak is "
                      "refined on that sum. The stress is that of the real displacement at the instant when the "
                      "response point moves most. Random: response PSD = |H|^2 x the PSD of the loads (fully "
                      "correlated), RMS = square root of its integral over the PSD's band.</p>")
    if st.type == "vibroacoustic" and any(r.vibro for r in ws.results):
        from . import vibro_gui
        conv_html += "<h3>Vibro-acoustics</h3><p>" + vibro_gui.text(ws) + "</p>"
    if st.type == "composite_damage" and any(r.cdamage for r in ws.results):
        from . import damage_gui
        conv_html += "<h3>Progressive damage</h3><p>" + damage_gui.text(ws) + "</p>"
    if st.type == "manufacturing" and any(r.mfg for r in ws.results):
        from . import mfg_gui
        conv_html += "<h3>Manufacturing process</h3><p>" + mfg_gui.text(ws) + "</p>"
    if st.type == "shock" and any(r.shock for r in ws.results):
        from .structural_ws import shock_text, shock_mode_rows
        from ..modules.structural import spectrum as _rs
        dl = ["X", "Y", "Z"] if st.rs_three else [_rs.direction_label(st)]
        conv_html += "<h3>Response spectrum</h3><p>" + shock_text(ws) + "</p>"
        for r in ws.results:
            if not r.shock:
                continue
            head = "".join(f"<th>Gamma {d}</th>" for d in dl) + "".join(f"<th>m_eff {d} (t)</th>" for d in dl) + \
                "".join(f"<th>share {d} (%)</th>" for d in dl)
            body = "".join("<tr><td>" + str(m) + f"</td><td align='right'>{fq:.5g}</td>" +
                           "".join(f"<td align='right'>{x:.4g}</td>" for x in g + me) +
                           "".join(f"<td align='right'>{x:.2f}</td>" for x in sh) + f"<td align='right'>{sa:.4g}</td></tr>"
                           for m, fq, g, me, sh, sa in shock_mode_rows(ws, r))
            conv_html += (f"<p><b>{r.solver}</b> - modes</p><table cellspacing='4'><tr><th>mode</th><th>f (Hz)</th>"
                          + head + "<th>Sa</th></tr>" + body + "</table>")
    notes = sorted({n for r in ws.results for n in (r.notes or [])})
    imgs ="".join(f"<p><img src='{e(p)}' width='640'><br><i>{e(cap)}</i></p>" for p, cap in image_paths)
    return f"""<html><body style="font-family:Segoe UI,Arial;font-size:10pt">
<h2 style="margin-bottom:2px">{e(st.name)} - analysis report</h2>
<p style="color:#555;margin-top:0">{e(sm.STUDY_TYPES.get(st.type, st.type))} &nbsp;|&nbsp; SolverStudio &nbsp;|&nbsp;
{datetime.datetime.now():%Y-%m-%d %H:%M}</p>
<table width="100%" cellpadding="6"><tr><td bgcolor="{col}"><font color="white"><b>{e(head)}</b></font></td></tr></table>
<h3>Set-up</h3>
<table cellpadding="3">{''.join(f"<tr><td><b>{e(a)}</b></td><td>{e(b)}</td></tr>" for a, b in setup)}</table>
<h3>Results</h3>
<table border="1" cellspacing="0" cellpadding="4">
<tr><th align="left">Result</th>{''.join(f"<th>{e(n)}</th>" for n in names)}<th>Difference</th></tr>{rows_html}</table>
{conv_html}
{imgs}
<h3>How to read this</h3>
<p>Every number was computed by each listed solver separately on the same mesh; "Difference" is the largest spread
between them. A result is VERIFIED only when all compared numbers agree within the tolerance for this study type.
The plots show the solver named in their caption.</p>
{('<h3>Solver notes</h3><ul>' + ''.join(f'<li>{e(n)}</li>' for n in notes) + '</ul>') if notes else ''}
</body></html>"""


def export_report(panel, path):
    """Write <path>.pdf and <path>.html (same content) with up to three result plots. Returns the PDF path."""
    from PySide6.QtCore import QMarginsF, QUrl
    from PySide6.QtGui import QPageLayout, QPageSize, QPdfWriter, QTextDocument
    from PySide6.QtWidgets import QApplication
    import imageio
    ws = panel.ws
    base = path[:-4] if path.lower().endswith((".pdf", ".htm")) else (path[:-5] if path.lower().endswith(".html") else path)
    img_dir = base + "_images"
    os.makedirs(img_dir, exist_ok=True)
    shots = []
    cur = panel.field.currentIndex()
    vw = getattr(panel, "view", None)
    v_was = vw.currentIndex() if vw is not None else None
    if vw is not None and vw.currentData() == "actual":
        # the Actual view ignores the field: capture the fields in the simulation view (found 2026-12-13: three
        # identical pictures under three captions)
        vw.setCurrentIndex(next((i for i in range(vw.count()) if vw.itemData(i) != "actual"), v_was))
    try:
        for i in range(min(panel.field.count(), 3)):
            panel.field.setCurrentIndex(i)
            panel.redraw()
            QApplication.processEvents()
            p = os.path.join(img_dir, f"plot_{i + 1}.png")
            imageio.imwrite(p, np.asarray(ws.viewer.screenshot(return_img=True))[:, :, :3])
            shots.append((p, f"{panel.field.itemText(i)} - {panel.solver.currentText()}"))
    finally:
        panel.field.setCurrentIndex(cur)
        if vw is not None and v_was is not None:
            vw.setCurrentIndex(v_was)
        panel.redraw()
    for wdg, cap in ((getattr(panel, "resp", None), "Response curve at the response point (amplitude, every solver)"),
                     (getattr(panel, "psd_plot", None), "Random vibration: response PSD at the response point"),
                     (getattr(panel, "kplot", None), "K_I along the crack front, every solver (dots: J-integral "
                                                     "stations; dashed: exact solution, where the crack has one)"),
                     *[(w_, "Load against displacement, every solver") for w_ in getattr(panel, "cd_plots", [])],
                     *[(w_, "Process curve, every solver") for w_ in getattr(panel, "mfg_plots", [])],
                     *[(w_, "Vibro-acoustic response, every solver") for w_ in getattr(panel, "va_plots", [])]):
        if wdg is not None and hasattr(wdg, "save_png"):      # the 2-D graphs of the results panel (harmonic response)
            p = os.path.join(img_dir, f"graph_{len(shots) + 1}.png")
            if wdg.save_png(p):
                shots.append((p, cap))
    with open(base + ".html", "w", encoding="utf-8") as fh:
        fh.write(report_html(panel, [(os.path.relpath(p, os.path.dirname(base)).replace(os.sep, "/"), c) for p, c in shots]))
    doc = QTextDocument()
    doc.setBaseUrl(QUrl.fromLocalFile(os.path.dirname(base) + os.sep))
    doc.setHtml(report_html(panel, [(QUrl.fromLocalFile(p).toString(), c) for p, c in shots]))
    pdf = QPdfWriter(base + ".pdf")
    pdf.setPageLayout(QPageLayout(QPageSize(QPageSize.A4), QPageLayout.Portrait, QMarginsF(14, 14, 14, 14)))
    doc.print_(pdf)
    return base + ".pdf"
