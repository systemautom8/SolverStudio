You are working on SolverStudio (C:\Users\MMATT\Documents\SolverStudio), a PySide6 SOLIDWORKS-Simulation-style
multi-solver CAE app (Windows 11, Python venv at .venv). Your task is the open part of close-out item **B12: response
spectrum (shock) analysis** (docs/plan_closeout_2026-12-10.md; the owner listed "harmonic, random and shock-spectrum
vibration" as not built - harmonic and random are done, merged in b2f8805).

## What exists (read it first)
`solverstudio/modules/structural/harmonic.py` (shared definitions, mode-count rule, post-processing) and the three
solver paths that each compute their OWN modes: scikit-fem `run_skfem.harmonic_response` (shift-invert Lanczos,
mass-normalised modes, generalised forces), FEniCSx `fenicsx_wsl.harmonic`, CalculiX `run_calculix.harmonic_run`
(*FREQUENCY, STORAGE=YES then *STEADY STATE DYNAMICS); the Harmonic panel in `gui/structural_ws.py`;
`tests/bench_harmonic.py` (NAFEMS 5H / 5R, Ansys VM86) and `tests/gui_smoke_harmonic.py`.

## Goal
A response-spectrum option (as SOLIDWORKS "Response Spectrum Analysis" / Ansys "Response Spectrum"): the fixtures are
the base; an acceleration spectrum Sa(f) (a table, in g or m/s^2, log-log interpolation like the PSD table) in one
direction (or three, combined); damping ratio; mode combination SRSS and CQC (Der Kiureghian's correlation
coefficients), the user picks; every solver computes its own modes and its own participation factors
Gamma_i = phi_i^T M r (r = the rigid-body influence vector of the direction, mass-normalised modes; mind the coupling
of free and fixed dofs in a consistent mass matrix), peak modal responses Gamma_i Sa(f_i) / w_i^2, the combined
displacement, the combined stress components (then von Mises of the combined components - state the convention and
cite where a commercial code documents it), the base reaction and the effective-mass fraction captured (warn below
90 %, offer more modes; a missing-mass correction if you can verify it). CalculiX prints its own participation factors
and effective modal masses for *FREQUENCY - use them as its independent values. Results: verdict across the solvers,
peak displacement / stress / base reaction rows, the combined field plot, a table of modes (f, Gamma, effective mass,
share).

## Benchmarks
* slender uniform cantilever (3-D solid, L/h >= 40) under a flat spectrum: exact Euler-Bernoulli modal values - tip
  participation 4 sigma_i / (beta_i L) (1.566 for mode 1), effective mass fractions 0.6131, 0.1883, 0.0647, 0.0331 ...
  (derive, and quote a public source such as Tom Irvine's "Effective modal mass & modal participation factors"),
  SRSS and CQC tip displacement and base shear from those exact values; the 3-D model within its shear / rotary-
  inertia correction (say how much);
* a published response-spectrum benchmark with reference numbers (e.g. an Ansys / NASTRAN / Code_Aster verification
  case - quote the numbers and the source URL);
* SRSS vs CQC: well-separated modes give the same result; two close modes show the CQC cross term (exact for a two-
  degree-of-freedom case you can solve by hand).
Add `tests/bench_response_spectrum.py` and extend `tests/gui_smoke_harmonic.py` (or a new GUI smoke test); add both
to `tests/run_all.py`.
