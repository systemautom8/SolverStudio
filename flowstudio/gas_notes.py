"""What a compressible-gas set-up cannot give, and what a finished gas run shows about itself - in plain words. checks.py calls
this for a gas study, as it checks a liquid's itself; gas.check refuses what has no solution at all.

refusals(study, plan)            the method does not cover this input: the run is not started (window and scripts)
cautions(study, plan)            the run is possible, but the user must know this before he uses its numbers
run_notes(study, plan, workdir)  read from the finished run's own files: which way and how fast the gas crosses the openings,
                                 a shock standing in an inlet, gas too cold to stay a gas, the drag of the wake
judged(study, workdir)           the results by which the mesh is judged (meshcheck.py)

Added 2026-12-25: until then a total pressure below the outlet pressure ran backwards and was shown as a flow, a "supersonic
outlet" the gas left slower than sound sucked like a vacuum pump, the drag of the wake stood beside that of the front as if it
were worth as much, and friction was offered on meshes many times coarser than the layer it acts in.

Sources (opened 2026-12-25)
[1] Ames Research Staff, "Equations, Tables, and Charts for Compressible Flow", NACA Report 1135, 1953: limits of the
    calorically perfect gas, p. 652 and charts 12 to 15 (pp. 668, 669).
    https://www.nasa.gov/wp-content/uploads/2023/03/equations-tables-charts-compressibleflow-report-1135.pdf
[2] E. L. Morrisette, T. J. Goldberg, "Turbulent-Flow Separation Criteria for Overexpanded Supersonic Nozzles", NASA
    TP-1207, 1978: no separation above p_t/p_a = 1 + 0.39 p_t/p_e, eq. (9) p. 7 and fig. 7; the layer of a nozzle turns
    turbulent at Reynolds numbers of 3e5 to 6e5 on the throat's diameter, fig. 5. https://ntrs.nasa.gov/citations/19780022611
[3] G. M. Low, "Boundary-Layer Transition at Supersonic Speeds", NACA RM E56E10, 1956: insulated plates turn turbulent at
    length Reynolds numbers of 1.1e6 to 4.3e6 between Mach 2 and 5, fig. 1(b) p. 19. https://ntrs.nasa.gov/citations/19930089431
"""
from __future__ import annotations

import math
import os

import numpy as np

from . import gas

T_AIR_LIQUID = 56.0        # K: "at temperatures less than about 100 R, air may condense" [1]
T_AIR_HOT = 800.0          # K total temperature: the specific heats of air have risen by a few per cent
SLOW = 0.15                # Mach number below which the gas hardly changes its density (1 %) and this solver smears the flow
SEPARATION = 0.39          # [2]
RE_NOZZLE, RE_PLATE = 3e5, 1e6      # lowest Reynolds numbers at which the layer was found turbulent [2], [3]


def _is_air(g) -> bool:
    return abs(g.gamma - 1.4) < 0.02 and abs(g.R - 287.05) < 3.0


def total_temperature(study) -> float:
    """Highest total temperature of the gas that comes in, K."""
    s = gas.state(study)
    if study.type == "external":
        speeds = [study.external.speed]
    else:                                          # behind a total-pressure inlet the gas temperature is the total one
        speeds = [abs(b.value) for b in study.boundaries if b.kind == "inlet_velocity"] or [0.0]
    m = max(speeds) / s["a"]
    return s["T"] * (1.0 + 0.5 * (s["gamma"] - 1.0) * m * m)


def _pa(x):
    return f"{x:,.0f} Pa"


# ------------------------------------------------------------------------------------------------- before the run
def refusals(study, plan=None) -> list:
    out = []
    g = study.gas
    if study.type == "external":
        if g.viscous:
            out.append("Friction on a part in a gas flow ('Viscous gas') has never been checked here against a known result, and at "
                       "these speeds the layer it acts in is far thinner than the cells. Switch 'Viscous gas' off (Fluid): the "
                       "pressures, the shock waves and the drag of the faces that meet the flow come without friction.")
        return out
    outs = [b for b in study.boundaries if b.kind.startswith("outlet")]
    held = [b for b in outs if b.kind == "outlet_pressure"]
    if held and len(held) == len(outs):            # (a supersonic outlet draws the gas out in any case)
        low = min(held, key=lambda b: b.value)
        for b in study.boundaries:
            if b.kind == "inlet_total" and b.value <= low.value:
                out.append(f"The total pressure at '{b.name or 'the inlet'}' ({_pa(b.value)}) is not above the pressure at "
                           f"'{low.name or 'the outlet'}' ({_pa(low.value)}): no gas would flow in there. Both are absolute "
                           "pressures (what a gauge shows, plus about 101,325 Pa).")
    return out


def cautions(study, plan) -> list:
    out = []
    g, s = study.gas, gas.state(study)
    t0 = total_temperature(study)
    if t0 > T_AIR_HOT and _is_air(g):
        # charts 12, 14 and 15 of [1]: under 1 % at 556 K, 7 to 9 % at 1111 K, 17 to 24 % at 1667 K
        off = "a few per cent" if t0 < 1000 else "about 10 %" if t0 < 1300 else "20 % or more"
        out.append(f"The gas comes in at {t0:,.0f} K (at rest). Air that hot stores more heat than cold air and its ratio of specific "
                   f"heats drops below {g.gamma:g}: pressures, areas and Mach numbers can be off by {off}. Set the ratio of the hot "
                   "gas (Fluid), or keep to what a comparison of two designs tells.")
    if study.type == "external":
        return out + _box_cautions(study, plan, s["a"])
    held = [b.value for b in study.boundaries if b.kind == "outlet_pressure"]
    tot = [b.value for b in study.boundaries if b.kind == "inlet_total"]
    if held and tot and len(held) == sum(b.kind.startswith("outlet") for b in study.boundaries) and max(tot) > min(held):
        m = gas.mach_isentropic(max(tot) / min(held), s["gamma"])
        if m < SLOW:
            out.append(f"The gas leaves at about Mach {m:.2g}: its density hardly changes, and this method is made for fast gas (it "
                       "smears slow flow). An ordinary flow study with Air as the fluid gives a better pressure drop.")
    gap = plan.get("gap_mm")
    from . import checks
    if gap and plan.get("gap_cells", 99) < checks.CELLS_WANTED * 0.95:
        x, y, z = plan["gap_at"]
        out.append(f"{checks.GAP_TEXT} ({gap:.3g} mm, near x {x:.4g}, y {y:.4g}, z {z:.4g}) is only about {plan['gap_cells']:.2g} cells "
                   "wide. The narrowest place sets the mass flow of a fast gas, so it can be far off: use at least "
                   f"{checks.CELLS_WANTED} cells (Mesh: a higher level, or a cell size of {gap / checks.CELLS_WANTED:.2g} mm).")
    return out


def _box_cautions(study, plan, sound) -> list:
    """The shock wave of the part must leave the box through its sides without coming back to the part."""
    if not plan or "domain" not in plan:
        return []
    m = study.external.speed / sound
    ax = int(plan["axis"])
    (lo, hi), (dlo, dhi) = plan["bbox"], plan["domain"]
    side = min(min(lo[i] - dlo[i], dhi[i] - hi[i]) for i in range(3) if i != ax)
    # a wave runs at least as steeply as the Mach angle (1 / tan = sqrt(M2 - 1)): out to the side and back
    reach = 2.0 * float(side) * math.sqrt(max(m * m - 1.0, 0.0))
    long = float(hi[ax] - lo[ax])
    if reach >= long:
        return []
    want = study.external.sides * long / max(reach, 1e-9)
    return [f"At Mach {m:.3g} the shock wave of the part reaches the sides of the box so early that what is thrown back can hit the "
            f"part again. Set Sides to {math.ceil(want * 10) / 10:g} or more (Flow Around the Part)."]


# ------------------------------------------------------------------------------------------------- after the run
def openings(study, workdir) -> list:
    """[(boundary, name, pressure Pa, temperature K, Mach number)] of a duct's openings, averages over their area."""
    from .balance import _last
    s, out = gas.state(study), []
    for i, b in enumerate(study.boundaries):
        v = None if b.kind == "slip_wall" else _last(workdir, f"avg_bc{i}", 5)
        if v is not None and v[1] > 0:
            m = float(np.linalg.norm(v[2:5])) / math.sqrt(s["gamma"] * s["R"] * v[1])
            out.append((b, b.name or f"BC {i + 1}", float(v[0]), float(v[1]), m))
    return out


def behind_inlets(study, workdir) -> list:
    """[(name of the supersonic inlet or None for the box, Mach number, pressure / given pressure)]: the slowest of a few points
    just behind each supersonic inlet (function objects behind_<patch>, gas._behind)."""
    import glob
    from .results import _last_numbers, by_time
    s, out = gas.state(study), []
    names = {f"bc{i}": b.name or f"BC {i + 1}" for i, b in enumerate(study.boundaries)}
    for d in sorted(glob.glob(os.path.join(workdir, "postProcessing", "behind_*"))):
        rows = {}
        for f in ("p", "T", "U"):
            fs = by_time(glob.glob(os.path.join(d, "*", f)))
            r = _last_numbers(fs[-1]) if fs else []
            if not r:
                break
            rows[f] = np.asarray(r[-1][1:], float)
        else:
            u = rows["U"].reshape(-1, 3)
            good = (rows["T"] > 0) & (rows["T"] < 1e6)              # (a point outside the mesh reads -1e300)
            if len(u) == len(good) and good.any():
                m = np.linalg.norm(u[good], axis=1) / np.sqrt(s["gamma"] * s["R"] * rows["T"][good])
                k = int(np.argmin(m))
                out.append((names.get(os.path.basename(d)[len("behind_"):]), float(m[k]), float(rows["p"][good][k] / s["p"])))
    return out


def coldest(workdir):
    """Lowest temperature anywhere in the run's last state, K (function object "limits"); None without it."""
    import glob
    import re
    from .results import by_time
    fs = by_time(glob.glob(os.path.join(workdir, "postProcessing", "limits", "*", "fieldMinMax.dat")))
    if not fs:
        return None
    with open(fs[-1], encoding="utf-8", errors="replace") as fh:
        rows = [ln.split() for ln in fh if not ln.startswith("#")]
    rows = [r for r in rows if len(r) > 2 and r[1] == "T" and re.match(r"^[0-9.eE+-]+$", r[2])]
    return float(rows[-1][2]) if rows else None


def run_notes(study, plan, workdir) -> list:
    from . import balance
    from .results import averaged
    out = balance.warnings(study, balance.read(study, workdir))
    a = averaged(workdir)
    if a:
        out.insert(0, f"The computed flow does not come to rest: its pressures, flow rates and forces swing by up to {a['swing'] * 100:.2g} % "
                      f"around averages that stand still. All results shown are averages over the last {a['iterations']} iterations. "
                      "More iterations would not change them.")
    t = coldest(workdir)
    if t is not None and t < T_AIR_LIQUID and _is_air(study.gas):
        out.append(f"The gas cools down to {t:.0f} K: below about {T_AIR_LIQUID:.0f} K air begins to turn liquid, which this method does not "
                   "know. Do not use the results where it is that cold.")
    if study.type == "external":
        return out + _box_notes(study, workdir) + _drag_note(study, workdir)
    pt = max([b.value for b in study.boundaries if b.kind == "inlet_total"] or [0.0])
    for b, name, p, _t, m in openings(study, workdir):
        if b.kind == "outlet_supersonic" and m < 1.0:
            out.append(f"The gas leaves '{name}' at Mach {m:.2g}, slower than sound, although it is set as a supersonic outlet. This "
                       "condition then sucks like a vacuum pump, and the whole flow depends on it: set a static pressure there.")
        elif b.kind == "outlet_pressure" and m >= 1.0:
            out.append(f"The gas leaves '{name}' at Mach {m:.3g}, faster than sound: the pressure you set there ({_pa(b.value)}) cannot act on "
                       f"the flow inside, and the pressure in the opening is {_pa(p)}.")
            if pt > 0 and pt / b.value < 1.0 + SEPARATION * pt / p:
                out[-1] += (" That is so far below the outside pressure that a real jet comes off the nozzle's wall before its end: "
                            "wall pressures near the exit, exit speed and thrust are then not those shown here.")
    for name, m, r in behind_inlets(study, workdir):
        if m < 1.0 and name:
            out.append(f"A shock stands right behind the inlet '{name}': the gas is set to enter faster than sound, but it is slowed down to "
                       f"Mach {m:.2g} at once. The duct cannot swallow this flow (too narrow, or too much pressure behind it), so the "
                       "result does not belong to the inlet you set. Widen the duct or lower the outlet pressure.")
    return out


def _box_notes(study, workdir) -> list:
    return [f"The shock wave ahead of the part has reached the upstream face of the box (pressure there {r:.3g} times the free "
            "stream's). Enlarge Upstream (Flow Around the Part) and run again."
            for _n, m, r in behind_inlets(study, workdir) if abs(r - 1.0) > 0.05][:1]


def _drag_note(study, workdir) -> list:
    """What the drag of the faces behind is worth: the pressure there cannot fall below zero, which bounds it."""
    d = split(study, workdir)
    if d is None:
        return []
    front, rear, most = d
    if rear < 0.03 * abs(front):
        return []
    return [f"Drag: {front:.3g} N come from the faces that meet the flow, {rear:.3g} N from the low pressure behind the part. The second "
            "number is not reliable: it depends on the turbulent wake, which this method does not have (on a cone with a flat "
            f"base two solvers gave drags 38 % apart). Certain is only that it cannot exceed {most:.3g} N (vacuum behind the part): "
            f"design for {front + most:.3g} N, or measure it."]


def judged(study, workdir) -> dict:
    """{name: (value, size a change is measured against, unit)}: the results by which the mesh of a gas study is judged
    (meshcheck.py). Around a part the drag of its front only: the wake changes with every mesh (_drag_note)."""
    from . import balance
    if study.type == "external":
        d = split(study, workdir)
        return {} if d is None else {"Drag of the faces that meet the flow": (d[0], abs(d[0]), "N")}
    s, ops = gas.state(study), openings(study, workdir)
    ins, outs = [o for o in ops if o[0].kind.startswith("inlet")], [o for o in ops if not o[0].kind.startswith("inlet")]
    if not ins or not outs:
        return {}
    p = lambda o: o[2]      # noqa: E731
    drop = float(np.mean([p(o) for o in ins]) - np.mean([p(o) for o in outs]))
    # (as in the second solver's comparison, gas_check._openings: a duct without a loss has a drop of rounding errors)
    head = max(0.5 * s["gamma"] * o[2] * o[4] ** 2 for o in ops)
    out = {"Pressure drop": (drop, max(abs(drop), min(head, float(np.mean([p(o) for o in ops])))), "Pa")}
    b = balance.read(study, workdir)
    if any(o[0].kind == "inlet_total" for o in ins) and b:
        out["Mass flow"] = (b["in"], b["in"], "kg/s")
    for o in outs:
        name = "Outlet" if len(outs) == 1 else o[1]
        out[f"{name} Mach number"] = (o[4], max(o[4], 1e-3), "")
    if b and b["walls"] is not None and not b["small"]:
        f = float(np.linalg.norm(b["walls"]))
        out["Force on walls"] = (f, f, "N")
    if study.gas.viscous:
        f = balance.force(workdir, "forces_walls")
        v = 0.0 if f is None else float(np.linalg.norm(f["viscous"]))
        if v > 0:
            out["Friction force on walls"] = (v, v, "N")
    return out


def split(study, workdir):
    """(drag of the faces that meet the flow, drag of the faces behind, its upper limit with a vacuum there) in N, None
    without the part's pressure."""
    import glob
    files = []
    for d in sorted(glob.glob(os.path.join(workdir, "VTK", "*", ""))):
        name = os.path.basename(os.path.dirname(d))
        if name not in ("inlet", "outlet", "farfield"):
            fs = glob.glob(os.path.join(d, f"{name}_*.vtk"))
            files += [max(fs, key=lambda f: float(f[:-4].rsplit("_", 1)[1]))] if fs else []          # ("9000" after "10000")
    if not files:
        return None
    from solverstudio.core.vtk_safe import off_thread       # (VTK reading: not in a worker thread, 2026-12-13)
    return off_thread(_split, files, [float(c) for c in study.external.direction], gas.state(study)["p"])


def _split(files, direction, p_inf):
    import pyvista as pv
    return gas.part_drag([pv.read(f) for f in files], direction, p_inf)
