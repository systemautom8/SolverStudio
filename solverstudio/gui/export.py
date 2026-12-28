"""Export of results: a video of the animated result and an analysis report (PDF + HTML).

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
    from .structural_ws import _view_study
    # the study as its results are shown (a shell's modes swing through a cycle, as Play does - review 2026-12-24:
    # they were exported as a ramp)
    fac = _frames_factors(_view_study(ws.study).type, frames)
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
    from impactstudio.gui.media import write
    return write(imgs, path, fps)


def _fmt(v):
    if v is None:
        return "-"
    return f"{v:.5g}"


def _unconv(ws):
    from ..modules.structural import multiphysics
    return multiphysics.not_converged(ws.results or [])


def _mesh_text(st, mesh):
    """The report's mesh line. A shell / frame study is solved on shell / beam elements; its display mesh (the sheet
    thickened, the members' bodies) is only a picture (review 2026-12-24: it was reported as 4-node tetrahedra)."""
    if getattr(st, "type", "") == "shell":
        if getattr(mesh, "frame", False):
            return "beam elements along each body's axis (the plots show the bodies)"
        n = getattr(mesh, "shell_n", None)
        return ("shell elements on the picked faces" + (f", {int(n):,} mid-surface nodes" if n else "") +
                " (the plots show the sheet at its thickness)")
    return mesh.summary().replace(", 1 bodies", ", 1 body") + (
        ", 27-node bricks" if getattr(mesh, "is_hex", False) else ", 10-node tetrahedra" if mesh.quadratic else
        ", 4-node tetrahedra")


def _solved(ws, names) -> str:
    """When the study was solved, with which program and by which solvers, and which ones the user had switched off."""
    from .. import __version__
    when = getattr(ws, "solved_at", None)
    off = sorted(set(getattr(ws, "disabled", None) or ()) - set(names))
    return ((f"on {when} " if when else "") + f"with SolverStudio {__version__} by {', '.join(names) or 'no solver'}"
            + (f"; switched off by the user: {', '.join(off)}" if off else ""))


def _row(label, cells, spread, mark):
    """One row of the results table. mark: SolverStudio worked the number out (setup_text.solvers_own)."""
    return (f"<tr><td>{html.escape(str(label))}{' *' if mark else ''}</td>"
            + "".join(f"<td align='right'>{x}</td>" for x in cells)
            + f"<td align='right'>{'' if spread is None else f'{spread * 100:.2g} %'}</td></tr>")


def _apart(vals):
    """The difference between the solvers, as the verdict measures it (None: only one gave a value)."""
    v = [x for x in vals if x is not None]
    return (max(v) - min(v)) / (max(abs(x) for x in v) or 1.0) if len(v) > 1 else None


def report_html(panel, image_paths):
    from .. import __version__
    from ..modules.structural import setup_text
    ws = panel.ws
    st, mesh = ws.study, ws.mesh
    status, names, rows, worst = ws.verdict if ws.verdict else ("single", [r.solver for r in ws.results], [], 0.0)
    from ..modules.structural import solvers
    from . import evidence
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
    flow = next((r.flow for r in ws.results if getattr(r, "flow", None)), None)        # pressure from a Flow study
    if st.type == "fatigue":
        from ..modules.structural import fatigue as ft
        head = ft.banner(st, status, rows, worst, tol, len(names)) or head
    if st.type == "creep":
        from ..modules.structural import creep
        say = creep.banner(getattr(ws, "_st_run", None) or st, status, ws.results, worst, tol)
        head, col = (say, "#c62828") if say else (head, col)
    if flow:
        from ..modules.structural import pfield
        if status == "flow" or flow["level"] == "unconverged":
            head, col = pfield.banner(flow, worst, tol), "#b26a00" if flow["level"] == "open" else "#c62828"
    e = html.escape
    m = st.material
    ran = getattr(ws, "_st_run", None) or st
    # a shell's display mesh has faces of its own: those of the part are the ones the user picked
    part = (getattr(ws, "tess", None) if st.type == "shell" else None) or mesh
    size = ws.auto_mesh_size() if not st.mesh_size and hasattr(ws, "auto_mesh_size") else None
    setup = [("Study", f"{st.name} - {sm.STUDY_TYPES.get(st.type, st.type)}"), ("Solved", _solved(ws, names)),
             ("Geometry", setup_text.geometry(ws.geometry, part, getattr(ws.tess, "notes", None)))]
    setup += setup_text.materials(st, part)
    if solvers.without_stale_ortho(ran).ortho:             # (one left over from another study type was not used)
        from ..modules.structural import composite_failure as cf, ortho as _or
        o = ran.ortho                                         # the composite as it was solved
        txt = ("replaces the stiffness of the material above: E " + " / ".join(f"{o[k]:g}" for k in ("E1", "E2", "E3"))
               + " GPa (along the fibres, across them, through the thickness), G12 / G13 / G23 " + " / ".join(
                   f"{o[k]:g}" for k in ("G12", "G13", "G23")) + " GPa, nu12 / nu13 / nu23 " + " / ".join(
                   f"{o[k]:g}" for k in ("nu12", "nu13", "nu23")) + "; fibre direction "
               f"({', '.join(f'{x:g}' for x in o.get('dir1', []))}). {_or.density_text(ran)}")
        if cf.has_strengths(o):
            # the strengths the check really used (until 2026-12-25 an S23 left at 0 was printed as S12, also for a damage
            # study, which uses Yc / 2)
            typed = [f"{k} {float(o[k]):g}" for k in cf.STRENGTH_KEYS + cf.MORE_KEYS if float(o.get(k, 0) or 0) > 0]
            auto = [] if ran.type == "composite_damage" else [
                f"{k} {v:.4g}" for k, v in cf.strengths(o).items() if not float(o.get(k, 0) or 0) > 0]
            txt += (f" Strengths entered (MPa): {', '.join(typed)}" + (f"; not entered, so taken from them: {', '.join(auto)}"
                                                                       if auto else "") + ".")
            if ran.type == "static":
                txt += f" First-failure check: {cf.CRITERIA.get(o.get('criterion', 'tsai_wu'))}."
        if ran.type == "static":
            txt += " " + " ".join(cf.under_results(ran, ws.results)[1])
        if o.get("layup"):
            from ..modules.structural import laminate
            n3 = _or.axes(o)[2]
            txt += (f" Plies: layup {laminate.describe(o)}, first ply at the low side of the stacking direction "
                    f"({n3[0]:.3g}, {n3[1]:.3g}, {n3[2]:.3g}), angles about that direction from the fibre direction; "
                    "plies perfectly bonded, mesh cut at the ply interfaces, stresses evaluated ply by ply")
        setup.append(("Composite", txt))
    setup.append(("Mesh", setup_text.mesh_settings(st, _mesh_text(st, mesh), size)))
    setup += setup_text.study_rows(st, part) + setup_text.crack(st, part) + setup_text.connections(st, part)
    setup += setup_text.fixtures(st, part) + setup_text.loads(st, part) + setup_text.flow(st)
    if flow:
        setup.append(("Pressure from the Flow study", " ".join(pfield.under_results(flow, status))))
    coupled = any(r.coupling for r in ws.results)

    def own(label):
        return setup_text.solvers_own(st.type, str(label), coupled)
    rows_html = ""
    for k, vals, sp in [(r[0], r[1], r[2]) for r in rows]:
        words = [(ft.cell(st, k, v) if st.type == "fatigue" else None) or _fmt(v) for v in vals]
        rows_html += _row(k, words, sp, not own(k))
    if st.type == "nonlinear" and any(r.vm is not None for r in ws.results):
        # (until 2026-12-25 the report of a nonlinear study named no stress at all; the solvers return it themselves)
        vms = [None if r.vm is None else float(np.max(r.vm)) for r in ws.results]
        rows_html += _row("max von Mises stress (MPa)", [_fmt(v) for v in vms], _apart(vms), not own("max von Mises stress (MPa)"))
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
        rows_html += _row("max von Mises stress at the largest deflection (MPa)", [_fmt(v) for v in vms], _apart(vms), True)
        if any(f is not None for f in dfos):
            rows_html += _row("factor of safety on yield at that instant", [_fmt(f) for f in dfos], None, True)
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
                if r.coupling and r.vm is not None and np.shape(r.vm) == (len(mesh.nodes),):
                    # two-way coupled: the solver's own stress with E(T) and alpha(T), as the results panel shows
                    # it (review 2026-12-24: the report recomputed it with constant E and alpha)
                    vm = np.asarray(r.vm, float)
                if o_:
                    sy_n = np.zeros_like(vm)              # a yield strength means nothing for a composite
            if st.type == "fatigue":                     # at the largest load of its cycle, not at the applied one
                vm = vm * ft.peak_load(st)               # (R = -3: until 2026-12-25 a yield factor 3 times too good)
            vms.append(float(np.max(vm)))
            ok_ = (sy_n > 0) & (vm > 0)                  # each body against its own yield strength
            foss.append(float(np.min(sy_n[ok_] / vm[ok_])) if ok_.any() else None)
        what = " at the largest load of the cycle" if st.type == "fatigue" else ""
        label = f"max von Mises stress{what} (MPa)"
        rows_html += _row(label, [_fmt(v) for v in vms], _apart(vms), not own(label))
        sy = float(m.get("yield_mpa", 0) or 0)
        from ..modules.structural.model import has_body_materials
        if has_body_materials(st) and any(f is not None for f in foss):
            rows_html += _row("factor of safety on yield (each body against its own yield strength; a body without one - "
                              "elastic only, brittle - is not included)", [_fmt(f) for f in foss], None, True)
        elif sy > 0 and not o_:                          # (a composite: the strength ratio, not a yield factor)
            rows_html += _row(f"factor of safety on yield ({setup_text.num(sy)} MPa)",
                              [_fmt(sy / v) if v > 0 else "-" for v in vms], None, True)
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
    if st.type == "fatigue":
        say = ft.notes(getattr(ws, "_st_run", None) or st, mesh, ws.results)
        conv_html += "<h3>What this life means</h3><ul>" + "".join(
            f"<li>{'<b>' + e(t) + '</b>' if warn else e(t)}</li>" for warn, t in say) + "</ul>"
    if st.type == "creep":
        from ..modules.structural import creep
        say = creep.remarks(getattr(ws, "_st_run", None) or st, ws.results)
        for level, title in (("stop", creep.STOP), ("note", creep.NOTE)):
            if any(lv == level for lv, _t in say):
                conv_html += (f"<h3>{title}</h3><ul>" + "".join(f"<li>{e(t)}</li>" for lv, t in say if lv == level) +
                              "</ul>")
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
            # (named `head` until 2026-12-25: it overwrote the verdict, and the coloured line at the top of the report of
            # a response spectrum read "<th>Gamma X</th>..." instead of VERIFIED or UNVERIFIED)
            cols = "".join(f"<th>Gamma {d}</th>" for d in dl) + "".join(f"<th>m_eff {d} (t)</th>" for d in dl) + \
                "".join(f"<th>share {d} (%)</th>" for d in dl)
            body = "".join("<tr><td>" + str(m) + f"</td><td align='right'>{fq:.5g}</td>" +
                           "".join(f"<td align='right'>{x:.4g}</td>" for x in g + me) +
                           "".join(f"<td align='right'>{x:.2f}</td>" for x in sh) + f"<td align='right'>{sa:.4g}</td></tr>"
                           for m, fq, g, me, sh, sa in shock_mode_rows(ws, r))
            conv_html += (f"<p><b>{r.solver}</b> - modes</p><table cellspacing='4'><tr><th>mode</th><th>f (Hz)</th>"
                          + cols + "<th>Sa</th></tr>" + body + "</table>")
    notes = sorted({n for r in ws.results for n in (r.notes or [])})
    # who worked it out (until 2026-12-25 the page said that every number came from the solver named above it)
    marks = ('<p style="color:#555">* Worked out by SolverStudio, with the same formulas for every solver, from what this '
             'solver returned (movement, temperatures, mode shapes, ...). The other numbers are the solver\'s own.</p>'
             if " *</td>" in rows_html else "")
    same = ("Every solver made its own mesh; all of them had" if (st.mfg or {}).get("process") == "airbend"
            and st.type == "manufacturing" else "All of them used the same mesh and")
    imgs ="".join(f"<p><img src='{e(p)}' width='640'><br><i>{e(cap)}</i></p>" for p, cap in image_paths)
    return f"""<html><body style="font-family:Segoe UI,Arial;font-size:10pt">
<h2 style="margin-bottom:2px">{e(st.name)} - analysis report</h2>
<p style="color:#555;margin-top:0">{e(sm.STUDY_TYPES.get(st.type, st.type))} &nbsp;|&nbsp; SolverStudio {__version__}
&nbsp;|&nbsp; report written on {datetime.datetime.now():%Y-%m-%d %H:%M}</p>
<table width="100%" cellpadding="6"><tr><td bgcolor="{col}"><font color="white"><b>{e(head)}</b></font></td></tr></table>
<h3>Set-up</h3>
<table cellpadding="3">{''.join(f"<tr><td><b>{e(a)}</b></td><td>{e(b)}</td></tr>" for a, b in setup)}</table>
<h3>Results</h3>
<table border="1" cellspacing="0" cellpadding="4">
<tr><th align="left">Result</th>{''.join(f"<th>{e(n)}</th>" for n in names)}<th>Difference</th></tr>{rows_html}</table>
{marks}
{conv_html}
{imgs}
{evidence.report_section((getattr(ws, "_st_run", None) or st).type, st, "h3", ws.mesh)}
<h3>How to read this</h3>
<p>Each column of the results is one solver's own run of this study. {same} the same loads and supports, so a mistake in
the set-up, or a mesh that is too coarse, shows in none of the differences: check the set-up above, and repeat the study
with a finer mesh. "Difference" is the largest spread between the solvers. A result is VERIFIED only when all compared
numbers agree within the tolerance for this study type. The plots show the solver named in their caption.</p>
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
    write_pdf(doc, base + ".pdf", QPdfWriter, QPageLayout(QPageSize(QPageSize.A4), QPageLayout.Portrait,
                                                         QMarginsF(14, 14, 14, 14)), f"{base}.html")
    return base + ".pdf"


def write_pdf(doc, out, writer, layout, html_copy=""):
    """The text document as the PDF file `out`. Qt's writer says nothing when it cannot write the file (review 2026-12-24: a
    PDF open in a viewer, and "Report saved" anyway), so the pages go into a new file beside it, and that one takes the
    place of `out` when it is complete: it ends with %%EOF. An earlier report stays when this one fails. (Until 2026-12-25
    the file's time was compared with this PC's clock: on a network folder whose server is some seconds behind, a report
    that was there counted as not written.)"""
    part = out + ".part"
    cannot = f"The PDF report could not be written to {out}" + (f" (the HTML copy was: {html_copy})" if html_copy else "")
    try:
        pdf = writer(part)
        pdf.setPageLayout(layout)
        doc.print_(pdf)
        del pdf                                  # (the file is finished and closed with its writer)
        try:
            with open(part, "rb") as fh:
                fh.seek(0, os.SEEK_END)
                fh.seek(max(fh.tell() - 64, 0))
                whole = b"%%EOF" in fh.read()
        except OSError as e:
            raise OSError(f"{cannot}. ({e})") from e
        if not whole:
            raise OSError(f"{cannot}: it ends in the middle. Is the disk full?")
        try:
            os.replace(part, out)
        except OSError as e:
            raise OSError(f"{out} cannot be written - is it open in a PDF viewer? Close it and export again. ({e})") from e
    finally:
        if os.path.exists(part):
            try:
                os.remove(part)
            except OSError:
                pass
