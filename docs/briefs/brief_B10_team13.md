You are working on SolverStudio (%USERPROFILE%\Documents\SolverStudio), a PySide6 SOLIDWORKS-Simulation-style
multi-solver CAE app (Windows 11, Python venv at .venv). Your task is the open part of plan item **B10 "Magnetics on
arbitrary 3-D CAD"**: TEAM Workshop Problem 13 against its measurements (docs/STATUS_2026-12-13.md, B10 row).

## What exists
3-D magnetostatics on CAD with two solvers: FEniCSx (solverstudio/modules/mag3d/fx_mag3d.py: Nedelec edge elements,
A-formulation, Newton on the nonlinear B-H curve with a backtracking line search, scipy CG with a Jacobi
preconditioner, sparse LU fallback guarded by a memory check) and Elmer (run_elmer_m3.py / the WhitneyAVSolver path -
find it). Benchmarks in tests/bench_mag3d.py (S1, S2, magnet, solenoid, force, TEAM 22 VERIFIED). T13 (coil, steel
channels and plate, 1000 AT; measured mean |B| in the steel, T13_MEAS) has never finished:
* 2026-12-14 run (tests/_out/merge/s15_mag_T13.log): 752,326 unknowns, Newton 1-6 each with CG of ~2,400-2,700
  iterations (140-190 s), then at Newton 7 CG diverged ("40000 iterations, residual 7.6e+03"), fell back to sparse LU,
  which took 13.7 GB (0.3 GB left on this 31 GB PC) and was stopped. The B-H curve is a monotone cubic Hermite
  (Fritsch-Carlson), so the Newton tangent should be SPD; CG on the singular curl-curl system can still drift into the
  gradient null space.

## Goal
1. A robust and much cheaper TEAM 13 solve on FEniCSx: e.g. an auxiliary-space (AMS / hypre) or algebraic multigrid
   preconditioner if the FEniCSx install has PETSc with hypre (check), a gauge or a null-space projection that keeps
   CG consistent, a Picard (secant-reluctivity, SPD) step when a Newton step's linear solve fails; and a lighter model
   (first-order edges, the problem's symmetry planes with the correct magnetic conditions, or a coarser air mesh) -
   say what each saves, measured.
2. The same case on Elmer (the independent second solver).
3. T13 scored against the measured mean flux densities (quote the measured table verbatim with its URL in
   docs/research_mag3d.md if not already there); bands fixed before the first run; edge sections reported, not scored,
   as the test already says. VERIFIED only if the two solvers agree, or each matches the measurements.
4. Keep every other case of tests/bench_mag3d.py passing.

## Limits
One heavy run at a time; check available memory first (PowerShell:
`(Get-Counter '\Memory\Available MBytes').CounterSamples[0].CookedValue`); keep every run below ~3 GB (the guard in
fx_mag3d.py must refuse rather than page the PC); runs of more than ~30 min go into the main session's test chain.
