You are working on SolverStudio (C:\Users\MMATT\Documents\SolverStudio), a PySide6 SOLIDWORKS-Simulation-style
multi-solver CAE app (Windows 11, Python venv at .venv). Your task is close-out item **C8 "Electronic thermals"**
(docs/plan_closeout_2026-12-10.md, section C). The owner's words: "Implement ... electronic thermals".

## What exists
Thermal studies (steady / transient conduction with convection and radiation boundary conditions, contact resistance
between parts - B17) on scikit-fem, CalculiX, Elmer, FEniCSx (`modules/structural/`, `gui/structural_ws.py`); Flow
studies (OpenFOAM, SU2 - `flowstudio/`); the mesher handles STEP assemblies (one body per part).

## Goal (what an electronics engineer expects, kept simple)
* Printed circuit boards: a board body gets a layer stack (copper layers with thickness and coverage %, dielectric
  FR-4) -> orthotropic conductivity (in-plane parallel, through-plane series rule - exact for layered slabs) or
  explicit layers in the mesh where it matters; vias as an equivalent through-plane conductivity (state the model).
* Components: a body = a package with power (W); optional two-resistor compact model (junction-to-case and
  junction-to-board resistances from the datasheet) giving the junction temperature as an output; heat sinks with
  fins; thermal interface material as a contact resistance (exists).
* Cooling: convection coefficients (natural convection from published correlations, forced from a given air speed -
  say which correlation, with its source), radiation to ambient, and a conjugate option: the air around the board
  solved by a flow solver (natural or forced convection, two-way heat exchange) - OpenFOAM chtMultiRegionFoam and a
  second CHT-capable solver (Elmer's Navier-Stokes + heat, or SU2's CHT) if you can make it work; if the conjugate
  option cannot get two independent solvers, ship it labelled "not cross-checked" and say why.
* Outputs: junction / case / board temperatures per component (table), max temperature, heat flow split (board,
  sink, air), and the usual temperature plots.
* Two independent solvers on every output (conduction: CalculiX + Elmer or scikit-fem).

## Benchmarks (exact / published)
* layered board: effective in-plane and through-plane conductivity, 1-D series / parallel resistances (exact);
* straight fin with convection: efficiency tanh(mL)/mL and the tip temperature (exact);
* spreading resistance of a square source on a plate (a published closed form, e.g. Song-Lee-Au / Yovanovich, with
  its numbers quoted);
* two-resistor package on a board: junction temperature from the network (exact for the network);
* conjugate natural convection: de Vahl Davis square cavity (published Nusselt numbers at Ra 1e3-1e6), and a
  published heated-plate or PCB benchmark if one with numbers is public.
Add `tests/bench_electronics_thermal.py` and a GUI smoke test to `tests/run_all.py`.
