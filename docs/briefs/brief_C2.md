You are working on SolverStudio (C:\Users\MMATT\Documents\SolverStudio), a PySide6 SOLIDWORKS-Simulation-style
multi-solver CAE app (Windows 11, Python venv at .venv). Your task is close-out item **C2 "Faster turnaround"**
(docs/plan_closeout_2026-12-10.md, section C). The owner's words: "Implement ... Faster turnaround".

## Goal
The time from pressing Run (or opening a study) to a verified answer on screen goes down, with the same answers to
the last digit:
1. Measure first: the wall time of every example study and every GUI smoke test's run (tests/_out/test_results.json
   holds the per-case times of the last full test pass - use it as the "before"; add a timing harness
   `tests/perf_turnaround.py` that runs each study type's example headless and records the phases: geometry load,
   mesh, each solver, verdict, results drawing).
2. The solvers of a study run side by side (separate processes, as many as memory allows - estimate each solver's
   peak memory from the mesh size and keep the total within the free RAM; one after another when it does not fit),
   instead of one after another. Every workspace's run path (structural, flow, impact, DEM, SPH, parametric,
   illumination...) - share one helper rather than seven copies.
3. Mesh cache: the same geometry + mesh settings reuse the mesh (content hash), across solvers and re-runs.
4. Results cache: re-opening an unchanged study (same study file, geometry hash, solver versions) shows its results
   at once without re-solving; any change invalidates it.
5. Whatever the profile shows next (slow imports at start-up -> lazy imports; drawing big meshes -> decimated display
   meshes; slow result reading...).
Done when: a before / after table per study type in the plan (phase times), identical verdicts and values, and the
median example at least 2x faster. Never trade accuracy for speed (no coarser default meshes, no fewer rays).
Add the timing harness to `tests/run_all.py` (with a pass rule on identical answers).
