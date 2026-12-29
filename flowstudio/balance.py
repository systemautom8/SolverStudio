"""The balances of a finished liquid-flow run, read from its own files.

What flows in must flow out. And the force on the walls must equal what enters and leaves through the openings: for a
steady flow in a fixed volume the forces on all its boundaries and the momentum carried out through them add up to nothing
(the momentum equation of a pipe bend, e.g. E. Maurer, Hydraulics and Water Resources: Examples Using R, chapter 6,
equations 6.2 to 6.4, https://edm44.github.io/hydr-watres-book/momentum-in-water-flow.html).

That the balances of mass and momentum are watched beside the residuals is the common advice (Ansys CFX Reference Guide,
Best Practices, 6.3.6.2 Minimizing Iteration Errors,
https://ansyshelp.ansys.com/public/Views/Secured/corp/v271/en/cfx_ref/i1009722.html).

A gap means that the solution has not settled, or that a wall was left out of the force. It says nothing about the mesh:
a coarse mesh balances as well as a fine one (meshcheck.py asks that question).

read(study, workdir)      the balances, None for results of a version that did not write them (before 2026-12-25)
lines(b)                  what the window and the report show under the results
warnings(study, b)        what the user must know before he uses the numbers (checks.run_notes)

The run writes (case.py, _esi_case; gas.py, _gas_functions) in postProcessing: flow_<opening> sum of phi (m3/s, out of
the volume positive), balance_abs_<opening> sum of |phi|, balance_mom_<opening> sum of phi U, balance_open force on all
openings together (N), forces_walls and forces_ideal force on the walls (N). The gas solver's phi is the mass flow
(kg/s) itself.
"""
from __future__ import annotations

import glob
import os

import numpy as np

# The run stops when its results change by less than 0.1 % (SolveSettings.goal_tolerance). A gap ten times as large does
# not come from that any more, and it is still only a fifth of the 5 % within which two solvers count as agreed.
GAP = 0.01
# Part of an opening's flow that runs back through it before the user is told. The study gives an opening ONE pressure;
# an eddy that reaches across it has another one, and the error of the pressure drop grows with the part of the opening it
# takes.
REVERSED = 0.01


def _rows(workdir, name, file="*.dat"):
    from .results import last_rows, by_time
    fs = by_time(glob.glob(os.path.join(workdir, "postProcessing", name, "*", file)))
    return last_rows(workdir, fs[-1]) if fs else []


def _last(workdir, name, n):
    """The last n numbers after the time of an object's last complete row, None without one."""
    rows = [r for r in _rows(workdir, name) if len(r) > n]
    return np.array(rows[-1][1:n + 1]) if rows else None


def force(workdir, name):
    """{"total", "pressure", "viscous"}: a forces object's last row (N), None without one."""
    rows = [r for r in _rows(workdir, name, "force.dat") if len(r) >= 10]
    if not rows:
        return None
    r = rows[-1]
    return {"total": np.array(r[1:4]), "pressure": np.array(r[4:7]), "viscous": np.array(r[7:10])}


def openings(study) -> list:
    """[(patch, name in the window, kind)] of everything the fluid can cross."""
    if study.type == "external":
        return [("inlet", "the upstream end of the domain", "inlet"),
                ("outlet", "the downstream end of the domain", "outlet"),
                ("farfield", "the sides of the domain", "farfield")]
    return [(f"bc{i}", b.name or f"BC {i + 1}", b.kind) for i, b in enumerate(study.boundaries)
            if b.kind != "slip_wall"]


def read(study, workdir):
    """{"in", "out" (m3/s, of a gas kg/s), "gap" (part of the inflow), "each": [(name, kind, flow out positive, part
    that runs back)], "walls", "ideal" (force on no-slip and Ideal walls, N, or None), "force" (both), "passed" (the
    same force from the openings), "force_gap" (part of the force), "small": the force is so small that its gap says
    nothing, "gas"}"""
    gas = getattr(study, "gas", None) is not None and study.gas.enabled
    ops = openings(study)
    ext = study.type == "external"
    rho = 1.0 if gas else float(study.fluid_obj().density)
    each, mom, scale_mom = [], np.zeros(3), 0.0
    for patch, name, kind in ops:
        if kind == "farfield" and not gas:      # frictionless sides: nothing crosses them (a gas's waves do)
            continue
        q = _last(workdir, ("balance_flow_" if ext else "flow_") + patch, 1)
        qa, m = _last(workdir, "balance_abs_" + patch, 1), _last(workdir, "balance_mom_" + patch, 3)
        if q is None or qa is None or m is None:
            return None
        back = 0.5 * (float(qa[0]) - abs(float(q[0]))) / max(float(qa[0]), 1e-300)
        each.append((name, kind, float(q[0]), max(back, 0.0)))
        mom += rho * m
        scale_mom = max(scale_mom, rho * float(np.linalg.norm(m)))
    if not each:
        return None
    inn, out = -sum(q for *_x, q, _b in each if q < 0), sum(q for *_x, q, _b in each if q > 0)
    b = {"in": inn, "out": out, "gap": abs(inn - out) / max(inn, 1e-300), "each": each, "external": ext, "rho": rho,
         "walls": None, "ideal": None, "force": None, "passed": None, "force_gap": None, "small": False, "gas": gas}
    fw, fi, fo = force(workdir, "forces_walls"), force(workdir, "forces_ideal"), force(workdir, "balance_open")
    b["walls"], b["ideal"] = (None if f is None else f["total"] for f in (fw, fi))
    parts = [f for f in (b["walls"], b["ideal"]) if f is not None]
    if parts and fo is not None:
        b["force"] = np.sum(parts, axis=0)
        b["passed"] = -(fo["total"] + mom)
        size = float(np.linalg.norm(b["force"]))
        # a straight duct with Ideal walls feels nothing: a gap of rounding errors is no part of a force then
        b["small"] = size < 1e-3 * scale_mom
        b["force_gap"] = float(np.linalg.norm(b["force"] - b["passed"])) / max(size, 1e-3 * scale_mom, 1e-300)
    return b


def _pc(x):
    return "less than 0.01 %" if x < 1e-4 else f"{x * 100:.2g} %"


def _flow(q, b):
    return f"{q:.4g} kg/s" if b.get("gas") else f"{q * 60000.0:.4g} L/min"


def lines(b) -> list:
    """Plain lines for under the results."""
    if not b:
        return []
    out = [f"Flow in {_flow(b['in'], b)}, flow out {_flow(b['out'], b)}: {_pc(b['gap'])} apart."]
    if b["force_gap"] is not None and not b["small"]:
        what = "the part" if b["external"] else "the walls"
        out.append(f"Force on {what} {np.linalg.norm(b['force']):.4g} N from pressure and friction, "
                   f"{np.linalg.norm(b['passed']):.4g} N from what the fluid brings in and takes out: "
                   f"{_pc(b['force_gap'])} apart.")
    return out


def warnings(study, b) -> list:
    """What does not balance, and openings the fluid uses the other way round."""
    if not b:
        return []
    out = []
    if b["gap"] > GAP:
        out.append(f"What flows in does not flow out: {_flow(b['in'], b)} in, {_flow(b['out'], b)} out. The solution "
                   "has not settled. Raise Maximum iterations (Calculation Control) and run again before you use any "
                   "number of this run.")
    if b["force_gap"] is not None and b["force_gap"] > GAP and not b["small"]:
        what = "the part" if b["external"] else "the walls"
        out.append(f"The force on {what} does not balance: {np.linalg.norm(b['force']):.3g} N from pressure and "
                   f"friction, {np.linalg.norm(b['passed']):.3g} N from what the fluid brings in and takes out "
                   f"({_pc(b['force_gap'])} apart). Do not use the forces of this run. Raise Maximum iterations "
                   "(Calculation Control) and run again.")
    if b["external"]:
        back = next((e[3] for e in b["each"] if e[1] == "outlet"), 0.0)
        if back > REVERSED:
            out.append(f"Fluid runs back into the box at its downstream end ({back * 100:.2g} % of the flow there): the "
                       "wake is longer than the box. Enlarge Downstream (Flow Around the Part) and run again.")
        return out
    for name, kind, q, back in b["each"]:
        if kind.startswith("outlet") and q < 0:
            out.append(f"Fluid flows IN through '{name}' ({_flow(-q, b)}), although it is set as an outlet: the "
                       "pressure given there is higher than the pressure inside. Check that pressure, or make this "
                       "opening an inlet.")
        elif kind.startswith("inlet") and q > 0:
            out.append(f"Fluid flows OUT through '{name}' ({_flow(q, b)}), although it is set as an inlet.")
        elif back > REVERSED:
            out.append(f"At '{name}' {back * 100:.2g} % of the fluid runs back through the opening: an eddy reaches "
                       "across it, so its pressure is not the even one the study assumes, and the pressure drop is not "
                       "reliable. Make the straight pipe before this opening longer (about 10 diameters behind the last "
                       "bend or step) and run again.")
    return out
