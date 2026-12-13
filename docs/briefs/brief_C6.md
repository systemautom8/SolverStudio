You are working on SolverStudio (C:\Users\MMATT\Documents\SolverStudio), a PySide6 SOLIDWORKS-Simulation-style
multi-solver CAE app (Windows 11, Python venv at .venv). Your task is close-out item **C6 "Composite damage"**
(docs/plan_closeout_2026-12-10.md, section C). The owner's words: "Implement ... Composite damage".

## What exists
Layered laminates (README "One ply per line in the Composite panel"; `structural/laminate.py`; plies cut into the
mesh, failure index per ply - Tsai-Wu / max stress? check), laminates on cylinders and domes (B16 is extending that),
OpenRadioss for impact (ImpactStudio, `impactstudio/`), static solvers scikit-fem, CalculiX, FEniCSx, Kratos.

## Goal
Damage in fibre composites, as engineers use it:
* failure initiation per ply: Hashin (fibre / matrix, tension / compression) and Puck (or LaRC) - with the strengths
  Xt, Xc, Yt, Yc, S (and the fracture energies for progression) in the material;
* progressive damage under increasing load: ply discount (instant degradation) and a continuum damage model with
  energy-based softening (Matzenmiller-Lubliner-Taylor / Lapczyk-Hurtado, mesh-regularised by element size) - first-
  ply failure load, last-ply (ultimate) failure load, the load-displacement curve, damage variables per ply;
* impact damage on the explicit side where OpenRadioss supports it (e.g. its composite law with Hashin failure) -
  only if a second solver or exact answer can check it, otherwise labelled not cross-checked;
* two independent solvers on every output (e.g. your own implicit implementation in scikit-fem and in FEniCSx, plus
  OpenRadioss quasi-static where it applies; say which pairs are independent and why).

## Benchmarks (exact / published)
* uniform stress states: first-ply failure loads of [0/90]s, [+-45]s, quasi-isotropic laminates from classical
  lamination theory with Hashin / Puck (exact for uniform stress - write the CLT yourself and check it against a
  textbook worked example with its numbers quoted);
* ply discount last-ply failure (exact for uniform stress);
* published test data: WWFE-I (Soden, Hinton, Kaddour 1998: material data and laminate failure envelopes) - quote the
  numbers you compare against; an open-hole tension case with published strength if one is public.
Add `tests/bench_composite_damage.py` and a GUI smoke test to `tests/run_all.py`.
