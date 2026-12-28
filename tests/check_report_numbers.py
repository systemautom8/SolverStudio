"""The report says what was calculated: every number, unit, load, fixture, material and verdict of a report is read back out
of the page and compared with the study and with the solvers' result arrays, for every study type of the study window.
No solver, no mesher and no window: the mesh is a hand-made box, the results are made up (results_files_kit.py), so the
right answer is known. (The window's own side - CSV, probe, min / max, PDF, video - is tests/gui_smoke_result_files.py.)

    python tests/check_report_numbers.py [part ...]        parts: R V S F W   (default: all)

R  Results: every row of the results table of every study type. The test works each number out from the arrays itself and
   knows every row a type may have; a row it does not know fails. Limit: the printed number is the exact one rounded to
   5 significant digits or more (off by at most half a unit of the fifth; zeros at its end may be left out), 2 for the
   difference between the solvers. Why: a report may round, nothing else.
V  Verdict: the coloured line at the top says VERIFIED / UNVERIFIED / ... as the program's verdict, for every study type
   and every kind of verdict. (Found 2026-12-25: a response spectrum's report had table headings there, and no verdict.)
S  Set-up: every input of every study type is changed, one at a time: the report must change, and show the new value with
   all its digits (to 8) and its unit. FIELDS lists for every field of the study model the types that use it; a field that
   is not listed, or an input without a case, fails, so that a new input cannot be left out of the report. An input that a
   type does not use must not appear as if it did: changing it must leave the report as it was.
F  Fields and numbers that belong together: loads and fixtures name their faces, area and place; the sum of what is
   printed is the sum of what is applied.
W  Who worked it out: each result row that the solvers did not return themselves is marked, and the page explains the mark.

The exact stresses: the displacement u_z = k x z + e z, u_x = -k/2 (z^2 + nu (x^2 - y^2)) - nu e x, u_y = -k nu x y - nu e y
(pure bending plus tension) lies in the 10-node element's space and has the one stress sigma_zz = E (k x + e)
(S. P. Timoshenko, J. N. Goodier, "Theory of Elasticity", 3rd ed. 1970, art. 102: checked here by differentiating it, see
F1), so the von Mises stress and the factor of safety are known without a solver."""
import copy
import dataclasses
import os
import re
import sys
from types import SimpleNamespace as NS

os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("OMP_NUM_THREADS", "1")
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np  # noqa: E402

import results_files_kit as kit  # noqa: E402
from solverstudio.modules.structural import model as sm, solvers  # noqa: E402

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "_out", "check_report_numbers")
F, L = sm.Fixture, sm.Load
bad = []


def check(name, good, text=""):
    print(f"{name}: {text}  {'PASS' if good else 'FAIL'}"[:900], flush=True)
    if not good:
        bad.append(name)
    return bool(good)


# ------------------------------------------------------------------------------------------------- the studies
FORCE = L("force", [6], 1234.5678, [0.6, 0.0, -0.8], "Force (total, N)")
PRESS = L("pressure", [2], 1.23456, name="Pressure (MPa, into the face)")
FIX = F("fixed", [5], "Fixed geometry")
MELT = {"solidus": 1425.0, "liquidus": 1495.0, "src": "made up"}


def studies() -> dict:
    """One study per type, with its own value for every input."""
    def st(t, fx=(FIX,), ld=(FORCE,), **k):
        return sm.StructStudy(name=f"Bracket {t} Ü", type=t, material=kit.steel(), fixtures=copy.deepcopy(list(fx)),
                              loads=copy.deepcopy(list(ld)), **k)
    volts = (L("voltage", [5], 0.0), L("voltage", [6], 12.375))
    heat = (L("temperature", [5], 21.625), L("convection", [6], 25.375, value2=99.875), L("heat_flux", [2], 7.125))
    out = {
        "static": st("static", ld=(FORCE, PRESS, L("gravity", [], 9.80665, [0, 0, -1]))),
        "frequency": st("frequency", n_modes=3), "buckling": st("buckling", n_buckling=3),
        "dynamic": st("dynamic", t_end=0.0213, n_steps=42, damp_alpha=12.125, damp_beta=3.25e-6),
        "nonlinear": st("nonlinear", yield_mpa=301.5, tangent_mpa=1525.5, increments=17),
        "fatigue": st("fatigue", load_ratio=-0.25, cycles=250000.0),
        "contact": st("contact", contact_pairs=[{"slave": [1], "master": [2]}], friction=0.15),
        "creep": st("creep", creep_A=3.125e-14, creep_n=5.125, creep_m=0.25, creep_hours=1250.0, creep_T=551.5,
                    creep_E=151.25, creep_src="a data sheet"),
        "harmonic": st("harmonic", f_start=101.0, f_end=901.0, n_freq=9, harm_zeta=0.0125, dyn_probe=[5.0, 5.0, 40.0],
                       harm_psd=[[110.0, 1.5e-3], [810.0, 2.5e-3]]),
        "shock": st("shock", rs_table=[[1.5, 0.55], [51.0, 2.25], [101.0, 1.125]], rs_zeta=0.0325, rs_missing=True),
        "thermal": st("thermal", (), heat, conductivity=51.125),
        "electric": st("electric", (), volts, sigma=3.525e7),
        "thermal_stress": st("thermal_stress", conductivity=51.125, alpha=1.215e-5, t_ref=21.5, t_uniform=133.25),
        "piezo": st("piezo", ld=volts, pz_dT=11.5),
        "acoustic": st("acoustic", (F("open", [5]),), (), sound_speed=341.5, fluid_density=1.1875, n_modes=3),
        "acoustic_harm": st("acoustic_harm", (F("absorbing", [6]),), (L("velocity", [5], 0.5125),), f_start=110.0, f_end=310.0,
                            n_freq=3, probe=[1.25, 2.25, 33.25], sound_speed=341.5, fluid_density=1.1875),
        "em_cavity": st("em_cavity", (), (), eps_r=2.125, mu_r=1.0625, n_modes=3),
    }
    out["transient"] = st("thermal", (), heat, conductivity=51.125, transient=True, t_end=61.5, n_steps=31, t_init=23.5,
                          cp=477.5, phase_change=True, pc_interval=2.5)
    out["shaken in X, Y, Z"] = st("shock", rs_table=[[1.5, 0.55], [51.0, 2.25]], rs_three=True, rs_comb="srss", rs_modes=2)
    out["electrostatic"] = st("electric", (), volts, elec_mode="electrostatic", eps_r=4.125)
    out["magnetic"] = st("electric", (), volts, elec_mode="magnetic", mu_part=1875.0)
    out["two materials"] = st("static", (F("fixed", [5]),), (L("force", [16], 1500.0, [0, 0, 1]),))
    out["two materials"].body_materials = {"2": kit.steel(name="Test aluminium", E=69.125, density=2712.5, yield_mpa=95.25)}
    return out


def page(st, mesh=None, res=None, **more):
    """The report of a finished run of `st` with these results."""
    from solverstudio.gui import export
    mesh = mesh or MESH["one" if not st.body_materials and not st.connections else "two"]
    ran, _g = sm.effective_study(copy.deepcopy(st), {"kind": "box"})
    res = kit.results(ran, mesh) if res is None else res
    ws = NS(study=st, mesh=mesh, tess=mesh, results=res, verdict=solvers.verdict(ran, res), _st_run=ran, workdir=OUT,
            geometry={"kind": "box", "path": "", "dims": {"x": 10, "y": 10, "z": 40}, "scale_to_mm": 1.0}, disabled=set(),
            convergence=None, adapt_info=None, fsi_info=None, auto_mesh_size=lambda: 2.5)
    for k, v in more.items():
        setattr(ws, k, v)
    return export.report_html(NS(ws=ws), []), ws


def part(html, head):
    """The section of the page under a heading, to the next heading."""
    m = re.search(rf"<h3>{re.escape(head)}</h3>(.*?)(?=<h3>|</body>)", html, re.S)
    return m.group(1) if m else ""


MESH = {}


# ------------------------------------------------------------------------------------------- R: the results table
def norm(u):
    return float(np.sqrt((np.asarray(u, float) ** 2).sum(1)).max())


def expected(st, mesh, res) -> dict:
    """{row label: the exact numbers, one per solver}, worked out here from the arrays (not with the program's functions)."""
    t, P = st.type, mesh.nodes
    E, sy = st.material["E"] * 1000.0, st.material["yield_mpa"]
    each = lambda f: [f(r) for r in res]                                              # noqa: E731
    out = {}
    if t in ("static", "contact", "fatigue", "thermal_stress", "piezo", "nonlinear"):
        out["max displacement (mm)"] = each(lambda r: norm(r.disp))
    if t in ("static", "contact", "nonlinear", "thermal_stress"):
        out["reaction force (N)"] = each(lambda r: float(np.linalg.norm(r.reaction)))
    if t in ("static", "contact", "thermal_stress"):
        # sigma_zz = E du_z/dz = E (du_z / z) of the topmost node, for bending and tension: the largest of the box
        if st.body_materials:                                       # one strain, each body its own E and yield strength
            top = P[:, 2] > 20 - 1e-9
            e2, y2 = st.body_materials["2"]["E"] * 1000.0, st.body_materials["2"]["yield_mpa"]
            strain = each(lambda r: float((r.disp[:, 2] / np.where(P[:, 2] > 0, P[:, 2], np.inf)).max()))
            out["max von Mises stress (MPa)"] = [E * s for s in strain]
            out["factor of safety on yield"] = [min(sy / (E * s), y2 / (e2 * s)) for s in strain]
            assert top.any()
        else:
            vm = each(lambda r: E * float((r.disp[:, 2] / np.where(P[:, 2] > 0, P[:, 2], np.inf)).max()))
            out["max von Mises stress (MPa)"] = vm
            out["factor of safety on yield"] = [sy / v for v in vm]
    if t == "fatigue":
        vm = each(lambda r: E * float((r.disp[:, 2] / np.where(P[:, 2] > 0, P[:, 2], np.inf)).max()))
        out["max von Mises at full load (MPa)"] = vm
        k = max(1.0, abs(st.load_ratio))
        out["max von Mises stress at the largest load of the cycle (MPa)"] = [k * v for v in vm]
        out["factor of safety on yield"] = [sy / (k * v) for v in vm]
        # Goodman on a Basquin line through 0.6 Su at 1e3 and S2 at 1e6 cycles: the life of the peak stress. The line's own
        # two points are the fatigue area's (tests/bench_fatigue.py); here only: life and factor belong to this stress
        from solverstudio.modules.structural import fatigue as ft
        c, Su = ft.study_curve(st), st.material["uts_mpa"]
        b = np.log10(c["S2"] / c["S1"]) / np.log10(c["N2"] / c["N1"])

        def life(v):
            sa, sm_ = v * (1 - st.load_ratio) / 2, v * (1 + st.load_ratio) / 2
            sar = sa / (1 - sm_ / Su)
            return c["N1"] * (sar / c["S1"]) ** (1 / b)
        out["minimum life (cycles)"] = [life(v) for v in vm]
        s_d = c["S1"] * (st.cycles / c["N1"]) ** b
        out[f"smallest factor of safety on the load for {st.cycles:g} cycles"] = [
            1 / (v * (1 - st.load_ratio) / 2 / s_d + v * (1 + st.load_ratio) / 2 / Su) for v in vm]
    if t in ("frequency", "acoustic", "em_cavity"):
        for i in range(len(res[0].freqs)):
            out[f"mode {i + 1} (Hz)"] = each(lambda r, i=i: r.freqs[i])
    if t == "buckling":
        for i in range(len(res[0].factors)):
            out[f"buckling factor {i + 1}"] = each(lambda r, i=i: r.factors[i])
    if t == "dynamic":
        h = each(lambda r: np.sqrt((np.asarray(r.hist_u) ** 2).sum(1)))
        out["peak displacement at the probe (mm)"] = [float(x.max()) for x in h]
        out["RMS displacement at the probe (mm)"] = [float(np.sqrt((x ** 2).mean())) for x in h]
        vm = each(lambda r: E * max(float((fr[:, 2] / np.where(P[:, 2] > 0, P[:, 2], np.inf)).max()) for fr in r.frames))
        out["max von Mises stress at the largest deflection (MPa)"] = vm
        out["factor of safety on yield at that instant"] = [sy / v for v in vm]
    if t == "nonlinear":
        out["max plastic strain"] = each(lambda r: float(np.max(r.peeq)))
        out["max von Mises stress (MPa)"] = each(lambda r: float(np.max(r.vm)))
    if t == "creep":
        out["max displacement at the end (mm)"] = each(lambda r: norm(r.frames[-1]))
        out["max von Mises stress at the end (MPa)"] = each(lambda r: float(np.max(r.vm)))
        out["max von Mises stress at the start (MPa)"] = each(lambda r: float(np.max(r.vm0)))
        out["max creep strain at the end"] = each(lambda r: float(np.max(r.ceeq)))
    if t == "harmonic":
        out["peak displacement amplitude at the probe (mm)"] = each(lambda r: r.harm["h_peak"][1])
        out["frequency of the peak (Hz)"] = each(lambda r: r.harm["h_peak"][0])
        out["max von Mises stress at the peak, worst phase (MPa)"] = each(lambda r: E * float(
            (r.disp[:, 2] / np.where(P[:, 2] > 0, P[:, 2], np.inf)).max()))
        out["RMS displacement at the probe, random (mm)"] = each(lambda r: r.harm["psd_rms"][0])
        out["peak response PSD at the probe (mm²/Hz)"] = each(lambda r: r.harm["psd_peak"][1])
    if t == "shock":
        out["max displacement, combined (mm)"] = each(lambda r: norm(r.disp))
        out["max von Mises stress of the combined components (MPa)"] = each(lambda r: float(np.max(r.vm)))
        out["base reaction, combined (N)"] = each(lambda r: float(np.linalg.norm(r.reaction)))
        out["mode 1 (Hz)"] = each(lambda r: r.freqs[0])
        for i, d in enumerate(("X", "Y", "Z") if st.rs_three else ("",)):
            out["effective mass captured" + (f", {d}" if d else "") + " (%)"] = each(lambda r, i=i: 100 * r.shock["rs_frac"][i])
    if t in ("thermal", "thermal_stress"):
        out["max temperature (°C)"] = each(lambda r: float(np.max(r.temp)))
        out["min temperature (°C)"] = each(lambda r: float(np.min(r.temp)))
    if t == "thermal":
        out["heat flow (W)"] = each(lambda r: r.heat)
        if st.transient:
            tm, te = res[0].times[2], res[0].times[-1]
            out[f"max temperature at t = {tm:g} s (°C)"] = each(lambda r: float(np.max(r.frames[2])))
            out[f"min temperature at t = {tm:g} s (°C)"] = each(lambda r: float(np.min(r.frames[2])))
            out[f"mean nodal temperature at t = {te:g} s (°C)"] = each(lambda r: float(np.mean(r.frames[-1])))
            for i, tt in ((2, tm), (-1, te)):
                out[f"liquid fraction, mean over the nodes, at t = {tt:g} s (%)"] = each(
                    lambda r, i=i: 100 * float(np.mean(r.liquid_frames[i])))
    if t == "piezo":
        out["potential range (V)"] = each(lambda r: float(np.max(r.temp) - np.min(r.temp)))
        for i in range(2):
            out[f"charge on electrode {i + 1} (nC)"] = each(lambda r, i=i: r.charges[i] * 1e9)
    if t == "acoustic_harm":
        for i, f in enumerate(res[0].freqs):
            out[f"|p| at probe, {f:g} Hz (Pa)"] = each(lambda r, i=i: r.pprobe[i])
    if t == "electric":
        out["max potential (V)"] = each(lambda r: float(np.max(r.temp)))
        out["min potential (V)"] = each(lambda r: float(np.min(r.temp)))
        dv = 12.375
        eps0, mu0 = 8.8541878128e-12, 1.25663706212e-6              # CODATA 2018
        if st.elec_mode == "dc":
            out["current (A)"], out["resistance (ohm)"] = each(lambda r: r.heat), each(lambda r: dv / r.heat)
        elif st.elec_mode == "electrostatic":
            out["charge (C)"] = each(lambda r: r.heat * eps0)
            out["capacitance (pF)"] = each(lambda r: r.heat * eps0 / dv * 1e12)
        else:
            out["magnetic flux (Wb)"] = each(lambda r: r.heat * mu0)
            out["reluctance (A/Wb)"] = each(lambda r: dv / (r.heat * mu0))
    return out


def off(value, digits):
    """Half a unit of the value's n-th significant digit: the most a number rounded to n digits can be off."""
    v = abs(float(value))
    return 0.5 * 10.0 ** (np.floor(np.log10(v)) - digits + 1) * (1 + 1e-9) if v > 0 else 0.0


def results_part():
    for name, st in studies().items():
        html, ws = page(st)
        rows = kit.cells(part(html, "Results"))
        heads = rows[0] if rows else []
        want = expected(ws._st_run, ws.mesh, ws.results)
        faults, seen = [], set()
        if heads[1:3] != list(kit.SOLVERS):
            faults.append(f"columns {heads}")
        for row in rows[1:]:
            if len(row) != 4:
                faults.append(f"row {row}")
                continue
            lab = re.sub(r"\s*[*†‡]+$", "", row[0])                  # (a mark: see W)
            if lab == "mode shapes: difference at the worst point (%)" and name in ("frequency", "buckling", "acoustic"):
                # not a number of a solver: how far its shapes are from the other one's (the kit: at most 1e-6 = 1e-4 %)
                if not (0 < float(row[1]) <= 1e-4 and row[1] == row[2] and row[0].endswith("*")):
                    faults.append(f"row {row}")
                continue
            key = lab if lab in want else next((k for k in want if k.startswith("factor of safety on yield") and
                                                lab.startswith(k)), None)
            if key is None:
                faults.append(f"a row nobody expects: {row}")
                continue
            seen.add(key)
            v = want[key]
            for i in (0, 1):
                if not kit.rounds_to(row[1 + i], v[i]) or abs(float(row[1 + i]) - v[i]) > off(v[i], 5) + 1e-12 * abs(v[i]):
                    faults.append(f"{lab}: {kit.SOLVERS[i]} printed {row[1 + i]}, is {v[i]:.8g}")
            top = max(abs(x) for x in v)
            if row[3] and top and not lab.startswith("minimum life") and not lab.startswith("smallest factor"):
                if name in ("thermal", "transient") and "temperature" in lab:
                    # a temperature is judged on the span between the coldest and the hottest one, given or computed (the
                    # page says so): 0.1 degree of 100 is not small when the whole part lies within 1 degree
                    all_t = [{"temperature": l.value, "convection": l.value2}[l.kind] for l in ws._st_run.loads
                             if l.kind in ("temperature", "convection")] + ([ws._st_run.t_init] if name == "transient" else [])
                    for r in ws.results:
                        for t_ in [r.temp] + list(r.frames if r.frames is not None else []):
                            if t_ is not None:
                                all_t += [float(np.min(t_)), float(np.max(t_))]
                    span = max(all_t) - min(all_t)
                    top = min(top, span)
                d = 100 * (max(v) - min(v)) / top
                if name == "transient" and lab.startswith("max temperature at t ="):
                    # (this row stands for the whole history: the largest difference at any corner and any moment)
                    d = 100 * float(np.max(np.abs(np.asarray(ws.results[0].frames) - np.asarray(ws.results[1].frames)))) / span
                if abs(float(row[3].strip(" %")) - d) > off(d, 2):
                    faults.append(f"{lab}: difference printed {row[3]}, is {d:.4g} %")
        faults += [f"no row for {k} ({', '.join(f'{x:.6g}' for x in v)})" for k, v in want.items() if k not in seen]
        check(f"R {name}", not faults, f"{len(seen)} rows read back" + (": " + "; ".join(faults) if faults else ""))


# ----------------------------------------------------------------------------------------------- V: the verdict line
def banner(html):
    m = re.search(r"<table width=\"100%\" cellpadding=\"6\"><tr><td bgcolor=\"(.*?)\">(.*?)</td></tr></table>", html, re.S)
    return (m.group(1), kit.words(m.group(2))) if m else ("", "")


def verdict_part():
    faults = []
    for name, st in studies().items():
        col, text = banner(page(st)[0])
        if not text.startswith("VERIFIED") or col != "#1e7d32":
            faults.append(f"{name}: '{text[:90]}' ({col})")
    check("V1 two solvers agree: every type's report opens with VERIFIED on green", not faults, "; ".join(faults) or
          f"{len(studies())} studies")
    faults = []
    for name, st in studies().items():
        ran = sm.effective_study(copy.deepcopy(st), {"kind": "box"})[0]
        mesh = MESH["two" if st.body_materials else "one"]
        res = kit.results(ran, mesh, scale=0.31)                              # 31 % apart: more than any tolerance
        html, ws = page(st, mesh, res)
        col, text = banner(html)
        if ws.verdict[0] != "disagree" or not text.startswith("UNVERIFIED") or "Do not use" not in text or col != "#c62828":
            faults.append(f"{name}: verdict {ws.verdict[0]}, '{text[:90]}' ({col})")
    check("V2 the solvers are 31 % apart: every type's report opens with UNVERIFIED, 'Do not use', on red", not faults,
          "; ".join(faults) or f"{len(studies())} studies")
    faults = []
    for name, st in studies().items():
        ran = sm.effective_study(copy.deepcopy(st), {"kind": "box"})[0]
        mesh = MESH["two" if st.body_materials else "one"]
        html, ws = page(st, mesh, kit.results(ran, mesh)[:1])
        col, text = banner(html)
        if ws.verdict[0] != "single" or "NOT CROSS-CHECKED" not in text or "VERIFIED by" in text or col == "#1e7d32":
            faults.append(f"{name}: verdict {ws.verdict[0]}, '{text[:90]}' ({col})")
    check("V3 one solver: every type's report opens with NOT CROSS-CHECKED, not on green", not faults,
          "; ".join(faults) or f"{len(studies())} studies")


# --------------------------------------------------------------------------------------------------- S: the set-up
MECH = {"static", "frequency", "dynamic", "buckling", "nonlinear", "fatigue", "contact", "thermal_stress", "creep", "harmonic",
        "shock"}
ALL = MECH | {"thermal", "piezo", "acoustic", "acoustic_harm", "em_cavity", "electric"}
OTHER = "the special studies' own (tests/check_report_special.py)"
INSIDE = "made by the program from other inputs"
# which study types use a field (what the solvers read of it: modules/structural/run_*.py, kratos_run.py, common.py)
FIELDS = {
    "name": ALL, "type": ALL, "material": MECH | {"thermal"}, "conductivity": {"thermal", "thermal_stress"},
    "fixtures": ALL - {"thermal", "electric", "em_cavity"}, "loads": ALL - {"acoustic", "em_cavity", "frequency", "shock"},
    "mesh_size": ALL, "mesher": ALL, "mesh_min": ALL, "mesh_circle": ALL,
    "quadratic": "seen in the mesh", "element": "seen in the mesh", "adaptive": {"static", "fatigue"},
    "adapt_target": {"static", "fatigue"}, "adapt_passes": {"static", "fatigue"},
    "n_modes": {"frequency", "acoustic", "em_cavity"}, "n_buckling": {"buckling"},
    "plastic": {"nonlinear"}, "yield_mpa": {"nonlinear"}, "tangent_mpa": {"nonlinear"}, "nlgeom": {"nonlinear"},
    "increments": {"nonlinear"}, "hyper": {"nonlinear"},
    "load_ratio": {"fatigue"}, "cycles": {"fatigue"}, "sn_custom": {"fatigue"}, "fat_surface": {"fatigue"},
    "fat_small": {"fatigue"}, "fat_dsum": {"fatigue"}, "fat_method": {"fatigue"}, "fat_history": {"fatigue"},
    "sound_speed": {"acoustic", "acoustic_harm"}, "fluid_density": {"acoustic", "acoustic_harm"},
    "f_start": {"acoustic_harm", "harmonic"}, "f_end": {"acoustic_harm", "harmonic"},
    "n_freq": {"acoustic_harm", "harmonic"}, "probe": {"acoustic_harm"},
    "eps_r": {"em_cavity", "electric"}, "mu_r": {"em_cavity"}, "ortho": {"static", "frequency", "fatigue"},
    "crack": {"static"}, "fsi": {"static"}, "elec_mode": {"electric"}, "mu_part": {"electric"}, "shell": OTHER,
    "geo_sig": INSIDE, "contact_pairs": {"contact"}, "friction": {"contact"},
    "body_materials": {"static", "fatigue", "frequency", "buckling", "thermal", "dynamic", "thermal_stress", "contact"},
    "increments_contact": {"contact"}, "connections": {"static", "thermal", "frequency"}, "tcr": INSIDE,
    "transient": {"thermal", "thermal_stress"}, "t_end": {"dynamic", "thermal", "thermal_stress"},
    "n_steps": {"dynamic", "thermal", "thermal_stress"}, "t_init": {"thermal", "thermal_stress"},
    "cp": {"thermal", "thermal_stress"}, "phase_change": {"thermal"}, "pc_interval": {"thermal"},
    "dyn_func": {"dynamic"}, "dyn_t1": {"dynamic"}, "dyn_freq": {"dynamic"}, "damp_alpha": {"dynamic"},
    "damp_beta": {"dynamic"}, "dyn_probe": {"dynamic", "harmonic"}, "harm_zeta": {"harmonic"}, "harm_modes": {"harmonic"},
    "harm_psd": {"harmonic"}, "rs_table": {"shock"}, "rs_unit": {"shock"}, "rs_dir": {"shock"}, "rs_three": {"shock"},
    "rs_zeta": {"shock"}, "rs_comb": {"shock"}, "rs_modes": {"shock"}, "rs_missing": {"shock"},
    "creep_A": {"creep"}, "creep_n": {"creep"}, "creep_m": {"creep"}, "creep_hours": {"creep"}, "creep_T": {"creep"},
    "creep_E": {"creep"}, "creep_src": {"creep"}, "prestress": {"frequency"}, "piezo": {"piezo"}, "pz_dir": {"piezo"},
    "pz_dT": {"piezo"}, "piezo_t": INSIDE, "alpha": {"thermal_stress"}, "t_ref": {"thermal_stress"}, "temp_field": INSIDE,
    "heat_source": INSIDE, "pfield_src": {"static"}, "pfield": INSIDE, "t_uniform": {"thermal_stress"},
    "sigma": {"electric", "thermal_stress"}, "coupling": {"thermal_stress"}, "vibro": OTHER, "fw": OTHER, "damage": OTHER,
    "mfg": OTHER, "mag3d": OTHER,
}
LOADED = sorted(ALL - {"acoustic", "em_cavity", "frequency", "shock", "thermal", "electric", "piezo", "acoustic_harm"})


def cases() -> list:
    """(field, study, how it is changed, the words that must be in the report then)."""
    base = studies()
    C = []

    def put(field, names, words, value=None, first=None, **k):
        """first: other fields set in both reports (what makes the input count)."""
        for n in [names] if isinstance(names, str) else names:
            C.append((field, n, dict(first or {}), (lambda s, v=value, f=field: setattr(s, f, copy.deepcopy(v)))
                      if not k.get("how") else k["how"], [words] if isinstance(words, str) else words))
    every = [n for n in base if n not in ("two materials",)]
    put("name", every, "Halter Nr. 7 'größer' <b>&", "Halter Nr. 7 'größer' <b>&")

    def mat(key, v):
        return lambda s: s.material.update({key: v})
    solid = [n for n in base if base[n].type in MECH and not base[n].body_materials]
    put("material", solid, "211.0987 GPa", how=mat("E", 211.0987))
    put("material", solid, "0.31257", how=mat("nu", 0.31257))
    put("material", solid + ["transient"], "7912.3456 kg/m³", how=mat("density", 7912.3456))
    put("material", solid, "287.6543 MPa", how=mat("yield_mpa", 287.6543))
    put("material", every[:1] + ["thermal"], "Werkstoff 1.4301", how=mat("name", "Werkstoff 1.4301"))
    put("body_materials", "two materials", ["Upper", "71.9876 GPa", "2654.321 kg/m³", "111.2345 MPa", "Test brass"],
        {"2": kit.steel(name="Test brass", E=71.9876, density=2654.321, yield_mpa=111.2345)})
    put("conductivity", ["thermal", "transient", "thermal_stress"], "47.65432 W/m·K", 47.65432)
    # fixtures and loads: kind, faces, value with every digit, direction, second value
    held = [n for n in base if base[n].fixtures and base[n].type in FIELDS["fixtures"] and n != "two materials"]
    put("fixtures", held, ["Fixed X", "Face<1>", "Face<3>"], [F("fix_x", [1, 3])])
    for n in [x for x in base if base[x].type in LOADED and x != "two materials"]:
        put("loads", n, ["7654321.25 N", "(0, 0.6, 0.8)", "Face<4>"], [L("force", [4], 7654321.25, [0, 3, 4], "Pull")])
        put("loads", n, ["-0.0123456 MPa", "Face<1>", "Face<2>"], [L("pressure", [1, 2], -0.0123456)])
        if base[n].type not in ("harmonic",):
            put("loads", n, ["3.721 m/s²", "(-1, 0, 0)"], [L("gravity", [], 3.721, [-2, 0, 0])])
    for n in ("thermal", "transient", "thermal_stress"):
        put("loads", n, ["-40.125 °C", "Face<5>", "12.0625 W/m²·K", "-3.375 °C", "Face<6>", "0.0625 W", "Face<2>"],
            [L("temperature", [5], -40.125), L("convection", [6], 12.0625, value2=-3.375), L("heat_flux", [2], 0.0625)])
    for n in ("electric", "electrostatic", "piezo"):
        put("loads", n, ["-7.03125 V", "Face<5>", "Face<6>"], [L("voltage", [5], -7.03125), L("voltage", [6], 0.0)])
    put("loads", "electric", ["1.40625 A", "Face<6>"], [L("voltage", [5], 0.0), L("current", [6], 1.40625)])
    put("loads", "magnetic", ["250.5 A-turns", "Face<6>"], [L("voltage", [5], 0.0), L("voltage", [6], 250.5)])
    put("loads", "acoustic_harm", ["0.0078125 m/s", "Face<3>"], [L("velocity", [3], 0.0078125)])
    # the mesh asked for
    for n in every:
        put("mesh_size", n, "2.34567 mm", 2.34567)
    put("mesher", every, "Standard", "standard")
    put("mesh_min", every, "0.54321 mm", 0.54321)
    put("mesh_circle", every, "17 elements in a circle", 17)
    for n in ("static", "fatigue"):
        put("adaptive", n, "stress error", True)
        put("adapt_target", n, "3.75 %", 3.75, dict(adaptive=True))
        put("adapt_passes", n, "7 passes", 7, dict(adaptive=True))
    put("n_modes", ["frequency", "acoustic", "em_cavity"], "11 ", 11)
    put("n_buckling", "buckling", "5 load factors", 5)
    # nonlinear
    put("plastic", "nonlinear", "elastic", False)
    put("yield_mpa", "nonlinear", "298.7654 MPa", 298.7654)
    put("tangent_mpa", "nonlinear", "1432.1098 MPa", 1432.1098)
    put("nlgeom", "nonlinear", "Large deflection on", True)
    put("increments", "nonlinear", "Load steps 33", 33)
    put("hyper", "nonlinear", ["Mooney-Rivlin", "C10 0.31415 MPa", "C01 0.0271828 MPa", "D1 0.0123456 /MPa"],
        {"model": "mooney_rivlin", "C10": 0.31415, "C01": 0.0271828, "D1": 0.0123456})
    # fatigue
    put("load_ratio", "fatigue", "R = 0.125", 0.125)
    put("cycles", "fatigue", "123456", 123456.0)
    own = {"N1": 1200.0, "S1": 301.25, "N2": 2.5e6, "S2": 101.75, "endurance": True, "material": "Test steel 1.0037", "uts": 468.3}
    put("sn_custom", "fatigue", ["301.25 MPa at 1200", "101.75 MPa at 2500000 cycles", "endurance limit"], own)
    put("fat_surface", "fatigue", "ground", "ground")
    put("fat_method", "fatigue", "Gerber", "gerber")
    hist = dict(fat_history=[0.0, 1.0, -0.375, 0.8125, 0.0])
    put("fat_history", "fatigue", ["1, -0.375, 0.8125", "blocks"], hist["fat_history"])
    put("fat_dsum", "fatigue", "0.4375", 0.4375, hist)
    put("fat_small", "fatigue", "count them on a flatter line", "haibach", dict(hist, sn_custom=own))
    # sound, waves, electricity
    put("sound_speed", ["acoustic", "acoustic_harm"], "1482.125 m/s", 1482.125)
    put("fluid_density", ["acoustic", "acoustic_harm"], "998.2071 kg/m³", 998.2071)
    put("f_start", ["acoustic_harm", "harmonic"], "87.65432", 87.65432)
    put("f_end", ["acoustic_harm", "harmonic"], "1234.5678 Hz", 1234.5678)
    put("n_freq", ["acoustic_harm", "harmonic"], "23 frequencies", 23)
    put("probe", "acoustic_harm", "(-1.0625, 0.8125, 17.375) mm", [-1.0625, 0.8125, 17.375])
    put("eps_r", ["em_cavity", "electrostatic"], "9.80625", 9.80625)
    put("mu_r", "em_cavity", "1.43125", 1.43125)
    put("sigma", "electric", "34567890 S/m", 3.456789e7)
    put("mu_part", "magnetic", "4321.125", 4321.125)
    put("elec_mode", "electric", "permittivity", "electrostatic")
    # contact, connections
    put("contact_pairs", "contact", ["Face<3>", "Face<4>"], [{"slave": [3], "master": [4]}])
    put("friction", "contact", "0.23456", 0.23456)
    put("increments_contact", "contact", "Load steps 13", 13)
    joint = [{"face": 7, "a": 1, "b": 2, "type": "free"}]
    for n in ("static", "frequency"):
        put("connections", n, ["Lower - Upper", "Face<7>", "Free"], joint, dict(connections=[dict(joint[0], type="bonded")]))
    put("connections", "static", ["Lower - Upper", "Contact", "friction 0.23456"], [dict(joint[0], type="contact")],
        dict(connections=[dict(joint[0], type="bonded")], friction=0.23456))
    put("connections", "thermal", ["Lower - Upper", "0.000123456 m²·K/W"], [dict(joint[0], type="resistance", resistance=1.23456e-4)],
        dict(connections=[dict(joint[0], type="bonded")]))
    # over time
    heated = dict(transient=True, t_end=61.5, n_steps=31, t_init=23.5, cp=477.5)
    put("transient", ["thermal", "thermal_stress"], ["61.5 s", "31 time steps", "23.5 °C"], True, {k: v for k, v in heated.items()
                                                                                              if k != "transient"})
    for n, u in (("dynamic", None), ("thermal", heated), ("thermal_stress", heated)):
        put("t_end", n, "0.98765 s", 0.98765, u)
        put("n_steps", n, "77 time steps", 77, u)
    for n in ("thermal", "thermal_stress"):
        put("t_init", n, "-12.34567 °C", -12.34567, heated)
        put("cp", n, "512.3456 J/kg·K", 512.3456, heated)
    put("phase_change", "thermal", "latent heat", True, heated)
    put("pc_interval", "transient", "3.4567 K", 3.4567)
    put("dyn_func", "dynamic", "Half-sine", "pulse")
    put("dyn_t1", "dynamic", "0.0034567 s", 0.0034567, dict(dyn_func="ramp"))
    put("dyn_t1", "dynamic", "0.0034567 s", 0.0034567, dict(dyn_func="pulse"))
    put("dyn_freq", "dynamic", "123.4567 Hz", 123.4567, dict(dyn_func="harmonic"))
    put("damp_alpha", "dynamic", "23.45678 1/s", 23.45678)
    put("damp_beta", "dynamic", "1.2345e-05 s", 1.2345e-5)
    put("dyn_probe", ["dynamic", "harmonic"], "(-5, 0, 20) mm", [-5.0, 0.0, 20.0])
    # harmonic, shock
    put("harm_zeta", "harmonic", "3.4567 %", 0.034567)
    put("harm_modes", "harmonic", "14 modes", 14)
    put("harm_psd", "harmonic", ["120.5 Hz: 0.00345", "805.5 Hz: 0.00456"], [[120.5, 3.45e-3], [805.5, 4.56e-3]])
    put("rs_table", "shock", ["2.5 Hz: 0.765 g", "61.25 Hz: 3.4375 g"], [[2.5, 0.765], [61.25, 3.4375]])
    put("rs_unit", "shock", "m/s²", "ms2")
    put("rs_dir", "shock", "(0.6, 0, 0.8)", [3.0, 0.0, 4.0])
    put("rs_three", "shock", "X, Y and Z", True)
    put("rs_zeta", "shock", "4.56789 %", 0.0456789)
    put("rs_comb", "shock", "SRSS", "srss")
    put("rs_modes", "shock", "13 modes", 13)
    put("rs_missing", "shaken in X, Y, Z", "missing mass", True)
    # creep
    put("creep_A", "creep", "4.56789e-13", 4.56789e-13)
    put("creep_n", "creep", "q^4.5678", 4.5678)
    put("creep_m", "creep", "t^-0.56789", -0.56789)
    put("creep_hours", "creep", "87654.25 h", 87654.25)
    put("creep_T", "creep", "612.375 °C", 612.375)
    put("creep_E", "creep", "143.21875 GPa", 143.21875)
    put("creep_src", "creep", "EN 10216-2, table A.7", "EN 10216-2, table A.7")
    put("prestress", "frequency", ["Pre-stress on", "1234.5678 N"], True)
    # piezo
    from solverstudio.modules.structural import piezo as pz
    for k, v in pz.PRESETS[pz.DEFAULT].items():
        x = round(v * 1.0123 + 0.00123, 5)
        put("piezo", "piezo", f"{k} {x:.8g}", {k: x})
    put("pz_dir", "piezo", "(0, -0.6, 0.8)", [0.0, -3.0, 4.0])
    put("pz_dT", "piezo", "-17.0625 K", -17.0625)
    # thermal stress
    put("alpha", "thermal_stress", "23.45678e-6 per K", 2.345678e-5)
    put("t_ref", "thermal_stress", "-17.65432 °C", -17.65432)
    put("t_uniform", "thermal_stress", "87.65432 °C", 87.65432)
    warm = dict(loads=[L("voltage", [5], 0.0), L("voltage", [6], 0.0125), L("temperature", [5], 25.0)], fixtures=[FIX])
    put("sigma", "thermal_stress", "34567890 S/m", 3.456789e7, warm)
    for key, v, w in (("iterations", 87, "87 rounds"), ("tol", 2.5e-5, "2.5e-05"), ("relax", 0.6875, "0.6875"),
                      ("rho_beta", 0.00393125, "0.00393125 per K"), ("k_beta", -0.00034375, "-0.00034375 per K"),
                      ("t0", 18.375, "18.375 °C"), ("E_table", [[20.0, 211.5], [410.0, 171.25]], ["20 °C: 211.5 GPa", "410 °C: 171.25 GPa"]),
                      ("alpha_table", [[20.0, 1.15e-5], [410.0, 1.425e-5]], ["20 °C: 11.5e-6 per K", "410 °C: 14.25e-6 per K"]),
                      ("deform", True, "deformed shape")):
        put("coupling", "thermal_stress", w, dict({"on": True, "k_beta": 1e-4}, **{key: v}), dict(warm, coupling={"on": True, "k_beta": 1e-4}))
    # composite, crack, flow
    o = dict(E1=141.25, E2=9.8125, E3=9.6875, G12=5.4375, G13=5.3125, G23=3.1875, nu12=0.3125, nu13=0.296875, nu23=0.40625,
             dir1=[0.0, 0.0, 1.0], dir2=[1.0, 0.0, 0.0])
    for n in ("static", "frequency", "fatigue"):
        for i, (k, v) in enumerate((k, v) for k, v in o.items() if not k.startswith("dir")):
            x = round(v * 1.01, 6)
            put("ortho", n, f"{x:.6g}", dict(o, **{k: x}), dict(ortho=o))
        put("ortho", n, "(0, 1, 0)", dict(o, dir1=[0.0, 1.0, 0.0]), dict(ortho=o))
    strong = dict(o, Xt=1500.0, Xc=1200.0, Yt=50.0, Yc=200.0, S12=70.0)
    for k, v in (("Xt", 1612.5), ("Xc", 1287.5), ("Yt", 51.25), ("Yc", 201.25), ("S12", 71.25)):
        put("ortho", "static", f"{k} {v:g}", dict(strong, **{k: v}), dict(ortho=strong))
    put("ortho", "static", "Maximum stress", dict(strong, criterion="max_stress"), dict(ortho=strong))
    ck = {"faces": [1], "ligament": [3], "radius": 1.25, "state": "plane_strain",
          "growth": {"steps": 4, "da": 0.375, "C": 1.5e-8, "m": 3.125, "R": 0.1, "Kc": 61.5}}
    for k, v, w in (("faces", [2], "Face<2>"), ("ligament", [4], "Face<4>"), ("radius", 1.4375, "1.4375 mm"),
                    ("state", "plane_stress", "plane stress")):
        put("crack", "static", w, dict(ck, **{k: v}), dict(crack=ck))
    for k, v, w in (("steps", 6, "6 steps"), ("da", 0.4375, "0.4375 mm"), ("C", 2.345e-9, "2.345e-09"), ("m", 2.875, "2.875"),
                    ("R", 0.21875, "0.21875"), ("Kc", 47.625, "47.625 MPa")):
        put("crack", "static", w, dict(ck, growth=dict(ck["growth"], **{k: v})), dict(crack=ck))
    ce = {"model": "embedded", "plane": [5], "center": [0.0, 0.0, 0.0], "dir": [1.0, 0.0, 0.0], "c": 2.0, "a": 1.5, "radius": 0.25,
          "state": "plane_strain"}
    for k, v, w in (("plane", [3], "Face<3>"), ("center", [0.25, 0.5, 0.0], "(0.25, 0.5, 0) mm"), ("dir", [0.0, 1.0, 0.0], "(0, 1, 0)"),
                    ("c", 2.1875, "2.1875 mm"), ("a", 1.4375, "1.4375 mm"), ("radius", 0.3125, "0.3125 mm")):
        put("crack", "static", w, dict(ce, **{k: v}), dict(crack=ce))
    cf = {"model": "full", "kind": "edge", "start": [-5.0, 0.0, 20.0], "dir": [1.0, 0.0, 0.0], "length": 3.0, "axis": [0.0, 1.0, 0.0],
          "h_tip": 0.2, "state": "plane_strain"}
    for k, v, w in (("kind", "internal", "inner"), ("start", [-5.0, 0.0, 21.5], "(-5, 0, 21.5)"), ("dir", [0.6, 0.0, 0.8], "(0.6, 0, 0.8)"),
                    ("length", 3.4375, "3.4375 mm"), ("axis", [0.0, 0.0, 1.0], "(0, 0, 1)"), ("h_tip", 0.15625, "0.15625 mm")):
        put("crack", "static", w, dict(cf, **{k: v}), dict(crack=cf))
    wet = dict(loads=[L("pressure_field", [2], 1.0, name="Pressure from Flow study")],
               pfield_src={"kind": "flow", "dir": os.path.join("Flow Projects", "duct 7"), "rho": 1.1875})
    put("pfield_src", "static", "1025.5 kg/m³", dict(wet["pfield_src"], rho=1025.5), wet)
    put("pfield_src", "static", "nozzle 9", dict(wet["pfield_src"], dir=os.path.join("Flow Projects", "nozzle 9")), wet)
    put("pfield_src", "static", "101325.5 Pa", {"kind": "flow", "dir": "duct 7", "p_ref": 101325.5}, wet)
    fs = {"flow_project": os.path.join("Flow Projects", "tube 3.flow"), "iterations": 9, "relax": 0.7, "tol": 0.01}
    for k, v, w in (("flow_project", "elbow 4.flow", "elbow 4.flow"), ("iterations", 13, "13 rounds"), ("relax", 0.5625, "0.5625"),
                    ("tol", 0.00375, "0.375 %"), ("history", [[0.0, 1.0], [2.5, 1.375]], ["0 s: 1 times", "2.5 s: 1.375 times"])):
        put("fsi", "static", w, dict(fs, **{k: v}), dict(wet, fsi=fs))
    return C


def shown(st):
    """The set-up section of the study's report, as text (without the evidence section, which takes most of the time)."""
    from solverstudio.gui import evidence
    was, evidence.report_section = evidence.report_section, lambda *_a, **_k: ""
    try:
        html, _ws = page(st)
    finally:
        evidence.report_section = was
    return kit.words(part(html, "Set-up"))


def setup_part():
    model = {f.name for f in dataclasses.fields(sm.StructStudy)}
    lost = sorted(model - set(FIELDS)) + [f"{x} (no longer in the model)" for x in sorted(set(FIELDS) - model)]
    check("S1 every field of the study model is listed here with the types that use it", not lost, str(lost or f"{len(model)} fields"))
    for cls, known in ((sm.Fixture, {"kind", "faces", "name"}), (sm.Load, {"kind", "faces", "value", "direction", "name", "value2"})):
        new = {f.name for f in dataclasses.fields(cls)} ^ known
        check(f"S1 {cls.__name__}: its fields are the ones tested here", not new, str(sorted(new) or sorted(known)))
    base, C = studies(), cases()
    have = {(f, base[n].type) for f, n, *_r in C}
    todo = sorted(f"{f} in {t}" for f, ts in FIELDS.items() if isinstance(ts, set) and f != "type" for t in ts
                  if (f, t) not in have and f not in ("body_materials",))
    check("S2 every input that a type uses has a case here", not todo, str(todo or f"{len(C)} cases"))
    silent, wrong, before = {}, {}, {}
    n_ok = 0
    for field, name, first, how, want in C:
        a = copy.deepcopy(base[name])
        for k, v in first.items():
            setattr(a, k, copy.deepcopy(v))
        b = copy.deepcopy(a)
        how(b)
        try:
            if (name, repr(first)) not in before:
                before[name, repr(first)] = shown(a)
            ta, tb = before[name, repr(first)], shown(b)
        except Exception as e:  # noqa: BLE001 - said, with the case it happened in
            wrong.setdefault(field, []).append(f"{name}: {type(e).__name__}: {e}")
            continue
        if ta == tb:
            silent.setdefault(field, []).append(name)
        elif not all(w in tb for w in want):
            wrong.setdefault(field, []).append(f"{name}: no '{next(w for w in want if w not in tb)}'")
        else:
            n_ok += 1
    n_s, n_w = sum(map(len, silent.values())), sum(map(len, wrong.values()))
    check("S3 every changed input changes the report", not silent, f"{len(C) - n_s} of {len(C)} do; not: " + "; ".join(
        f"{k} ({', '.join(dict.fromkeys(v))})" for k, v in silent.items()) if silent else f"{len(C)} changes seen")
    check("S4 the new value stands there with its unit and all its digits", not wrong, f"{n_ok} of {len(C)} do; not: " + "; ".join(
        f"{k}: {v[0]}" + (f" (+{len(v) - 1})" if len(v) > 1 else "") for k, v in wrong.items()) if wrong else f"{n_ok} values read")
    print(f"   (changes the report does not show: {n_s}; shown, but not in full: {n_w})")
    # an input that a type does not use must not look as if it counted
    loud = []
    for name, st in base.items():
        t0 = shown(st)
        for f, ts in FIELDS.items():
            if not isinstance(ts, set) or st.type in ts or f in ("type", "contact_pairs", "crack", "fsi", "ortho", "connections",
                                                                 "body_materials", "pfield_src"):
                continue
            b = copy.deepcopy(st)
            v = getattr(b, f)
            setattr(b, f, {"mu_part": 4321.125, "sigma": 3.456789e7, "eps_r": 9.80625}.get(f) or (
                not v if isinstance(v, bool) else v + 7 if isinstance(v, int) else v * 1.375 + 0.0625 if isinstance(v, float) else v))
            if f in ("material", "loads", "fixtures"):
                continue
            if shown(b) != t0:
                loud.append(f"{f} in {name}")
    check("S5 an input the type does not use is not listed as if it counted", not loud, str(loud or "none"))


# -------------------------------------------------------------------------------------- F: what belongs to a number
def belongs_part():
    # F1 the made-up displacement is a solution with the one stress sigma_zz = 20 x + 0 MPa, by differentiating it
    m = MESH["one"]
    mat = kit.steel()
    E, nu = mat["E"] * 1000, mat["nu"]
    h, p = 1e-3, np.array([[1.3, -2.1, 17.0]])
    G = np.array([(kit.bend(p + h * e, mat) - kit.bend(p - h * e, mat))[0] / (2 * h) for e in np.eye(3)]).T
    eps = (G + G.T) / 2
    sig = E / (1 + nu) * (eps + nu / (1 - 2 * nu) * np.trace(eps) * np.eye(3))
    want = np.zeros((3, 3))
    want[2, 2] = 100.0 / 5.0 * 1.3
    check("F1 the test's own displacement has the one stress sigma_zz = 20 x MPa", float(np.abs(sig - want).max()) < 1e-6,
          f"largest error {float(np.abs(sig - want).max()):.2g} MPa")
    # F2 the hand-made mesh: volume, areas and positive elements
    X = m.nodes[m.tets[:, :4]]
    vol = np.linalg.det(X[:, 1:] - X[:, :1]) / 6
    check("F2 the hand-made mesh is the box", vol.min() > 0 and abs(vol.sum() - 4000) < 1e-9 and abs(m.face_area([6]) - 100) < 1e-9
          and abs(m.face_area([2]) - 400) < 1e-9 and len(np.unique(m.tets)) == len(m.nodes),
          f"volume {vol.sum():.6g} mm³, {len(m.nodes)} nodes, {len(m.tets)} elements")
    st = studies()["static"]
    t = shown(st)
    check("F3 a load and a fixture say where they are: the faces' names, area and centre", all(w in t for w in (
        "Face<5> @ Part (100 mm², centre (0, 0, 0) mm)", "Face<6> @ Part (100 mm², centre (0, 0, 40) mm)",
        "Face<2> @ Part (400 mm², centre (5, 0, 20) mm)")), t[t.find("Fixture"):][:300])
    html, ws = page(st)
    from solverstudio import __version__
    top = kit.words(html[:html.find("<h3>")])
    check("F4 the report names the program's version", __version__ in top + shown(st), top[:160])
    html, ws = page(st, disabled={"Kratos", "Elmer"}, solved_at="2026-12-24 21:43")
    t = kit.words(part(html, "Set-up"))
    check("F5 when it was solved, by whom, and which solvers the user had switched off", "2026-12-24 21:43" in t and "scikit-fem" in t
          and "Kratos" in t and "Elmer" in t, t[:300])
    off = copy.deepcopy(st)
    off.loads[0].faces = [6, 2]
    t = shown(off)
    check("F6 two faces: their area together", "500 mm² together" in t, t[t.find("Load"):][:200])


# ------------------------------------------------------------------------------------------ W: who worked it out
def who_part():
    """Rows the solvers did not return: worked out by the program from each solver's displacement or field."""
    own = {"static": ["max von Mises stress", "factor of safety"], "contact": ["max von Mises stress", "factor of safety"],
           "fatigue": ["max von Mises", "minimum life", "factor of safety", "smallest factor"], "dynamic": ["max von Mises", "factor of safety"],
           "thermal_stress": ["max von Mises", "factor of safety"], "harmonic": ["max von Mises", "RMS", "PSD"],
           "shock": ["max displacement", "max von Mises", "base reaction", "effective mass"],
           "electric": ["resistance"], "frequency": ["mode shapes: "], "buckling": ["mode shapes: "]}
    faults = []
    for name in ("static", "contact", "fatigue", "dynamic", "thermal_stress", "harmonic", "shock", "electric", "frequency", "buckling",
                 "nonlinear", "creep", "thermal"):
        st = studies()[name]
        html, _ws = page(st)
        marks = {r[0]: bool(re.search(r"[*†‡]+$", r[0])) for r in kit.cells(part(html, "Results"))[1:]}
        for lab, marked in marks.items():
            want = any(k in lab for k in own.get(name, []))
            if marked != want:
                faults.append(f"{name}: '{lab}' {'is' if marked else 'is not'} marked")
        foot = kit.words(html)
        if own.get(name) and not re.search(r"\*\s*Worked out by SolverStudio", foot):
            faults.append(f"{name}: the mark is not explained")
    check("W1 results that SolverStudio works out from a solver's result are marked, the solvers' own are not", not faults,
          f"{len(faults)}: " + "; ".join(faults[:6]) if faults else "13 types")
    st = studies()["static"]
    text = kit.words(page(st)[0])
    check("W2 the page does not claim that every number came out of a solver", "Every number was computed by each listed solver"
          not in text, text[text.find("How to read"):][:260])


PARTS = {"R": results_part, "V": verdict_part, "S": setup_part, "F": belongs_part, "W": who_part}


def main():
    sys.stdout.reconfigure(encoding="utf-8")
    os.makedirs(OUT, exist_ok=True)
    MESH["one"] = kit.box_mesh(os.path.join(OUT, "one.npz"))
    MESH["two"] = kit.box_mesh(os.path.join(OUT, "two.npz"), split=20.0, names=("Lower", "Upper"))
    for k in sys.argv[1:] or PARTS:
        PARTS[k]()
    print("ALL PASS" if not bad else f"SOME FAIL: {bad}")
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
