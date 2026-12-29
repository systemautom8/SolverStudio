"""The electronics-cooling study as a parametric domain (the same verdict rules as modules.systems.domains.run):
the conduction solvers scikit-fem, CalculiX and Elmer on the same grid with the film coefficients from the published
correlations; with conjugate cooling the air itself is solved by OpenFOAM and Elmer (cht.py).

The three share the grid, the film coefficients and the package data: their agreement says nothing about those. They are
held against exact, published and measured references in tests/bench_electronics_ref.py.

register() adds it to modules.systems.domains.DOMAINS under the key "electronics" (nothing else there changes)."""
from __future__ import annotations

import os
import tempfile

from . import model as M
from . import solve as S

KEY = "electronics"


def _workdir(p, sub):
    base = p.get("_workdir") or os.path.join(tempfile.gettempdir(), "solverstudio_electronics")
    return os.path.join(base, sub)


def _conduction(p, solver):
    if p.get("cooling") == "conjugate":
        return None                                   # the air is solved by the flow solvers (cht.py)
    if solver == "ccx":
        from ..structural.run_calculix import available
        if not available():
            raise RuntimeError("CalculiX is not installed (neither the Windows solver pack nor WSL has it)")
    if solver == "elmer":
        from ..structural.run_elmer import available
        if not available():
            raise RuntimeError("Elmer is not installed")
    prob = M.build(p)
    r = S.run_child(prob, solver, _workdir(p, "conduction"))
    out = M.outputs(p, prob, r)
    out["name"] = S.NAMES[solver]
    g = prob["grid"]
    out["_field"] = {"nodes": g.nodes, "hexes": g.hexes, "body": g.body, "T": r["T"], "u": r["u"],
                     "flows": r["flows"], "iterations": r["iterations"], "h_air": r["h_air"],
                     "gap_flows": r["gap_flows"],
                     "air_names": [a["name"] for a in prob["air"]], "P_total": r["P_total"], "seconds": r["seconds"]}
    return out


def elec_skfem(p):
    return _conduction(p, "skfem")


def elec_ccx(p):
    return _conduction(p, "ccx")


def elec_elmer(p):
    return _conduction(p, "elmer")


def elec_foam(p):
    if p.get("cooling") != "conjugate":
        return None
    from . import cht
    return cht.run_study(p, "openfoam", _workdir(p, "conjugate"))


def elec_elmer_cht(p):
    if p.get("cooling") != "conjugate":
        return None
    from . import cht
    return cht.run_study(p, "elmer", _workdir(p, "conjugate"))


def exact(p):
    return {}


PARAMS = [("board_L", "Board length (x)", 100.0, "mm"), ("board_W", "Board width (y)", 80.0, "mm"),
          ("k_cu", "Copper conductivity", 391.0, "W/(m·K)"),
          ("k_d_xy", "Dielectric conductivity, in-plane", 0.4, "W/(m·K)"),
          ("k_d_z", "Dielectric conductivity, through the board", 0.4, "W/(m·K)"),
          ("board_eps", "Board emissivity", 0.9, ""),
          ("Ta", "Ambient air temperature", 25.0, "°C"), ("U", "Air speed (forced convection)", 1.0, "m/s"),
          ("radiation", "Radiation to the surroundings (1 = on, 0 = off)", 1, ""),
          ("h_fixed", "Film coefficient (given)", 10.0, "W/(m²·K)"),
          ("edge_hold", "Board edges held at a temperature (1 = yes)", 0, ""),
          ("edge_T", "Temperature of the held edges", 40.0, "°C"),
          ("sink_L", "Base length (x)", 30.0, "mm"), ("sink_W", "Base width (y)", 30.0, "mm"),
          ("sink_t", "Base thickness", 2.0, "mm"), ("fins", "Fins", 7, ""), ("fin_t", "Fin thickness", 1.0, "mm"),
          ("fin_h", "Fin height", 15.0, "mm"), ("sink_k", "Heat-sink conductivity", 201.0, "W/(m·K)"),
          ("sink_eps", "Heat-sink emissivity", 0.85, ""),
          ("tim_t", "Interface pad thickness", 100.0, "µm"), ("tim_k", "Interface pad conductivity", 5.2, "W/(m·K)"),
          ("mesh_h", "Largest cell size along the board", 2.0, "mm"),
          ("mesh_hz", "Largest cell size across the board (height)", 1.0, "mm"),
          ("board_cells", "Least cells through the board (board as one body)", 6, ""),
          ("comp_cells", "Least cells across a component", 4, "")]

DOMAIN = {
    "title": "Electronics cooling: board with a layer stack, components (two-resistor model), heat sink, convection "
             "and radiation",
    "params": PARAMS,
    "choices": {"board_model": ["layers", "orthotropic"], "cooling": ["natural", "forced", "fixed", "conjugate"],
                "orientation": ["horizontal", "vertical"], "fin_dir": ["x", "y"]},
    "solvers": [elec_skfem, elec_ccx, elec_elmer, elec_foam, elec_elmer_cht],
    "exact": exact,
    "outputs_for": M.output_list,
    "outputs": {},
    "zero_of": lambda p, unit: float(p.get("Ta", 0.0)) if unit == "°C" else 0.0,      # differences: of the rise
}


def register():
    from ..systems import domains as D
    D.DOMAINS.setdefault(KEY, DOMAIN)
    return D.DOMAINS[KEY]
