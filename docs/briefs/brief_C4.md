You are working on SolverStudio (C:\Users\MMATT\Documents\SolverStudio), a PySide6 SOLIDWORKS-Simulation-style
multi-solver CAE app (Windows 11, Python venv at .venv). Your task is close-out item **C4 "True coupled multiphysics in
one study"** (docs/plan_closeout_2026-12-10.md, section C). The owner's words: "Implement ... True coupled multiphysics
in one study".

## What exists
README "Added 2026-12-06 (evening)": coupled studies are ONE-WAY chains solved stage after stage on scikit-fem,
CalculiX and FEniCSx: thermal -> stress, electric -> thermal -> stress (Joule heating, constant resistivity), static ->
frequency (pre-stress), flow -> structure (pressure field); a two-way flow-structure loop exists (bench_fsi.py).
Find the code (New Study > Coupled study; `modules/structural/...coupled...`, `gui/structural_ws.py`).

## Goal
A coupled study whose fields are solved TOGETHER, two-way, to convergence in one run, on two independent solvers:
* electric current <-> heat: resistivity rho(T) = rho0 (1 + beta (T - T0)) (and an optional k(T)), the current and the
  Joule heat recomputed from the temperature each iteration (Picard with relaxation, or Newton); steady and transient;
* heat -> structure with temperature-dependent E(T), alpha(T) where the materials give them, and the deformed
  geometry's effect where it matters (state what is and is not fed back);
* the GUI: the existing coupled study gets "Two-way coupling" (on by default when a material property depends on
  temperature) with the iteration count and tolerance in Settings; results show the convergence history (residual per
  iteration) and every field at the converged state; a study that does not converge says so (red banner), never a
  silent last iterate.
* Solvers: at least two independent implementations (e.g. FEniCSx monolithic or staggered + scikit-fem staggered, or
  Elmer's coupled StatCurrentSolver + HeatSolver + StressSolver with its own nonlinear system iteration - Elmer is
  native on this PC). The verdict compares them on every output.

## Benchmarks (exact / published)
* 1-D wire or bar, ends held at T0, current density J, linear rho(T): k T'' + J^2 rho0 (1 + beta (T - T0)) = 0 has the
  closed form T - T0 = (1/beta) [cos(m (x - L/2)) / cos(m L/2) - 1], m^2 = J^2 rho0 beta / k (derive and check it
  yourself, cite a textbook or paper form if you can find one); thermal runaway as m L -> pi: the solvers must report
  no steady solution beyond it. Fixed-voltage drive (current falls as the wire heats) as a second case (integral
  form - compute it to 1e-9 by quadrature).
* Constrained bar with E(T), alpha(T): sigma = - integral of E alpha dT (exact).
* A published electro-thermal(-mechanical) benchmark with numbers (e.g. a MEMS electro-thermal actuator or a fuse /
  busbar case from a paper or a vendor's verification manual with the reference values quoted) - find one, quote it.
Add `tests/bench_coupled_twoway.py` (and a GUI smoke test) to `tests/run_all.py`.
