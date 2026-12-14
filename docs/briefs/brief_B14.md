You are working on SolverStudio (%USERPROFILE%\Documents\SolverStudio), a PySide6 SOLIDWORKS-Simulation-style
multi-solver CAE app (Windows 11, Python venv at .venv). Your task is plan item **B14 "Flutter (flow-driven
vibration, transient coupling)"** (docs/plan_closeout_2026-12-10.md, section B: "Turek-Hron FSI benchmark
(published amplitude and frequency)").

## What exists
* Two-way STEADY fluid-structure coupling (solverstudio/modules/structural/fsi.py, tests/bench_fsi.py,
  tests/gui_smoke_fsi.py): a Flow study (OpenFOAM v2412, cross-checked by SU2) and a static structural study share a
  wall; partitioned, staggered, under-relaxed; small-strain linear structure. Its docstring says what it is not:
  "steady state only (no added-mass effects, no flutter, no vibration)".
* FEniCSx (dolfinx; natively from the Windows solver pack or in WSL Ubuntu-24.04), Elmer 26.1 (native, in the
  all-in-one exe: FlowSolve, ElasticSolve / nonlinear elasticity, MeshSolve), scikit-fem, CalculiX, OpenFOAM v2412
  (native, serial). Finite-strain structures exist (B4: solverstudio/modules/structural/fenicsx_nl.py).
Find the code before designing.

## Goal: transient FSI (flutter) on two independent solvers, benchmarked on Turek & Hron
The benchmark: Turek, Hron, "Proposal for numerical benchmarking of fluid-structure interaction between an elastic
object and laminar incompressible flow" (2006) - channel 2.5 x 0.41 m, rigid cylinder r = 0.05 at (0.2, 0.2), elastic
flap 0.35 x 0.02 behind it; FSI1 (steady, Re 20), FSI2 and FSI3 (periodic: tip displacement mean +- amplitude,
frequency, drag and lift). Find the published reference values in an OPEN source (the paper's open copy, a
university page or an open-access paper that tabulates them) and quote them verbatim with URLs in a new
docs/research_flutter.md.
1. Two independent solvers, 2-D: e.g. FEniCSx monolithic ALE (Taylor-Hood fluid, finite-strain St. Venant-Kirchhoff
   solid, harmonic or biharmonic mesh extension, implicit time stepping) and Elmer's partitioned FSI (FlowSolve +
   nonlinear elasticity + MeshSolve), or another pair you justify - say why they are independent.
2. Benchmarks in tests/bench_flutter.py, registered in tests/run_all.py: FSI1 (steady: displacement of point A,
   drag, lift) on both solvers; FSI3 or FSI2 (flutter: amplitude and frequency of point A's displacement, drag and
   lift) on both solvers - tolerances fixed before the first run, never widened. Report the mesh and time step
   studies you need to claim a value.
3. GUI: a "Flutter" (transient FSI) study the user can set up and run for a 2-D channel with an obstacle and an
   elastic flap (the Turek-Hron case as File > Examples, its dimensions editable), with the results panel and
   verdict banner like the other studies (value table per solver, the displacement history plot, an animation of
   the flap). Add a GUI smoke test that opens and applies the panel and runs a short case to its verdict.
4. VERIFIED only when the two solvers agree, or one matches the published value for every scored output.

## Limits
Heavy runs: one at a time; check available memory first (PowerShell:
`(Get-Counter '\Memory\Available MBytes').CounterSamples[0].CookedValue`, start only above 3000 MB); keep every run
below ~2 GB; long runs (hours) go into the main session's test chain - say how long each takes.
