# OpenMDAO, Dakota and TACS: take them or not? (research, source-checked)

Compiled 2026-12-25 for the design study (P2) and the optimisation tab, docs/PLAN_2026-12-24.md. Research only:
nothing was installed, built or run.

**Overview**

- **OpenMDAO 3.46.0** (organises optimisation problems): **take later; it adds little today.** May ship inside the
  program. Windows: yes, pure Python. Size: 44 MB installed, plus 19 MB networkx; both are in the program already
  (version 3.45.2), but no program code uses them. The installed copy should stay: OpenAeroStruct, proposed for wings
  in docs/research_tools_aero.md, needs it.
- **Dakota 7.0.0** (sampling, sensitivity, uncertainty, reliability, optimisers): **take later**, as soon as the
  design study can change several parameters at once. Optional download only, run as a separate program. Windows: yes,
  official binary. Size: 184 MB download; unpacked 1,025 MB, of which 182 MB are needed.
- **TACS 3.12.3** (shell finite elements with gradients): **do not take.** The licence would allow an optional
  download, but there is no Windows version. Size: about 100 MB of Linux packages. Instead: Kratos and CalculiX, which
  the program has, give the same kind of gradients (section 6.2).

**Four results that change the plan**

1. **The next useful step needs none of the three.** Optimising a real study with several parameters is possible with
   installed parts: `solverstudio/modules/systems/optim.py`, SciPy, NLopt, pymoo. Section 6.1 describes it.
2. **NPSOL, NLPQL and DOT are not in Dakota's Windows download** (evidence in 4.3). But the download holds four Intel
   runtime files, and Intel's text does not allow them to become part of a GPL program (that this text covers exactly
   these files is NOT CONFIRMED). So the user's PC must fetch the official file itself; it must not go into our
   installer or our own pack.
3. **FORM alone can be far off.** On Dakota's own portal frame example it gives 0.00943, the exact value is 0.01221
   (my calc). A probability from FORM alone must never be called VERIFIED.
4. **Two packages often contain the same optimiser code** (section 2.4). OpenMDAO's SciPy and pymoo drivers run
   exactly the code that the program calls today, so they are not a second opinion.

**Rules used in this file** (same as docs/research_closeout_structural.md)

- Every version, date, size, licence term, formula and reference value was read from the URL next to it, opened on
  2026-12-24 or 2026-12-25. Text in "double quotes" is quoted as the source writes it, or is a text or name proposed
  for the program.
- My own calculations are marked **(my calc)**, with the formula. MB means 1,000,000 bytes.
- What an opened source did not confirm is marked **NOT CONFIRMED**.
- Pass limits are fixed here, before any run, with their reason. A method that misses its limit is switched off or
  reported; the limit stays.
- Sources that could not be read are listed in section 8.

---

## 1. What is there today, and what each tool would add

### 1.1 Today (read in the code on 2026-12-25)

Both modules were still being changed on that day, so functions are named instead of line numbers.

- **Design study:** `solverstudio/modules/sweep.py`, window `solverstudio/gui/sweep_gui.py`.
  - It runs static, frequency, buckling, thermal, shell, fatigue and thermal stress studies (`SWEEP_TYPES`).
  - It changes **one** parameter at a time (`parameters()`): a load, E, Poisson's ratio, density, the shell thickness,
    a dimension of a built-in shape, or the element size. "CAD files have no dimensions to change here".
  - It returns (`output_names()`): static: largest displacement and reaction force, **no stress**; shell: also the
    stress on the faces; the others: frequencies, buckling factors, temperatures, fatigue results. A study with a
    crack or coupled to a flow is refused (`refusal()`).
  - `run_once(..., names=...)` meshes and solves without a window, on all solvers or only on the named ones.
  - `search()` finds the value of one parameter that gives a target output: 0.5 % tolerance, at most 12 solves.
- **Optimisation tab:** study `optimise` in `solverstudio/modules/systems/domains.py`. It sizes one rectangular
  cantilever with **beam formulas, no finite elements**. Limits: stress, deflection, sideways buckling.
- **Its optimisers:** `solverstudio/modules/systems/optim.py` (new on 2026-12-25, general functions):
  - `slsqp()`: SciPy SLSQP from 27 starting points.
  - `genetic()`: pymoo's genetic algorithm, 80 designs x 300 generations, then SciPy COBYLA.
- **Solvers behind the design study** (`structural/solvers.py`): static and frequency: Kratos, scikit-fem, CalculiX,
  FEniCSx, Elmer. Buckling: scikit-fem, FEniCSx. Thermal: scikit-fem, CalculiX, FEniCSx, Elmer. Shell: CalculiX,
  Kratos, Elmer.
- **Missing:** several parameters at once, sampling plans, sensitivity, scatter, probability of failure, and
  optimisation of a real finite element study.
- **Installed, but used by no program code:** OpenMDAO 3.45.2 and NLopt 2.11.0 (requirements.txt), and SciPy's
  `sobol_indices`.

### 1.2 Methods, tool by tool

"Installed" means it is in the program's Python packages today. TACS adds only gradients, so it has no column: it
gives derivatives of mass, stiffness, stress and frequency for very many thicknesses, and takes its optimiser from
elsewhere.

| Need | Today | OpenMDAO adds | Dakota (public Windows file) adds |
|---|---|---|---|
| Sampling plans | none; SciPy has Latin hypercube, Sobol', Halton, Poisson disk | uniform, list, CSV; with the extra package pydoe: full factorial, Plackett-Burman, Box-Behnken, Latin hypercube | random, Latin hypercube, orthogonal arrays, Box-Behnken, central composite, Halton, Hammersley, Voronoi, grids |
| Sensitivity (which input matters) | none; SciPy `sobol_indices` installed | nothing | correlations, regression coefficients, Morris screening, Sobol' indices from samples or from polynomial chaos |
| Optimisers without gradients | SciPy COBYLA, pymoo genetic; installed: COBYQA, differential evolution, DIRECT, SHGO, NLopt, CMA-ES | its own simple genetic and differential evolution drivers; otherwise it calls SciPy or pymoo | pattern search (HOPSPACK, SCOLIB), mesh-adaptive search (NOMAD), genetic with one or several goals (JEGA), DIRECT, EGO (Kriging) |
| Optimisers with gradients | SciPy SLSQP; installed: trust-constr, NLopt MMA and CCSAQ | calls SciPy, pyOptSparse, modOpt; derivatives through a chain of models; Lagrange multipliers | interior point and quasi-Newton (OPT++), feasible directions (CONMIN), trust region (ROL) |
| Stand-in models | none | Kriging, co-Kriging, response surface, nearest neighbour | Kriging (Surfpack); searches that build and refine stand-in models |
| Uncertainty (scatter) | none | nothing | mean, scatter, percentiles with confidence intervals; polynomial chaos, stochastic collocation; intervals |
| Reliability (chance to pass a limit) | none | nothing | FORM, SORM, EGRA, importance sampling; optimisation with a reliability limit |
| Fit a model to a test | none here | nothing | least squares (NL2SOL, OPT++), Bayesian (DREAM) |
| Several coupled models in one optimisation | none | yes, its real strength | no |

Sources:

- OpenMDAO drivers: https://openmdao.github.io/OpenMDAO/latest/features/building_blocks/drivers/index.html ; sampling:
  https://openmdao.github.io/OpenMDAO/latest/features/building_blocks/drivers/doe_driver.html
  ("FullFactorialGenerator, PlackettBurmanGenerator, BoxBehnkenGenerator and LatinHypercubeGenerator are provided via
  the pydoe package"). "Nothing" for sensitivity, uncertainty and reliability: search of the installed package 3.45.2.
- Dakota methods: https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/reference/method.html ; sampling plans:
  https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/studytypes/designofexperiments.html ; optimisers:
  https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/studytypes/optimization.html ; uncertainty and
  reliability: https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/studytypes/uq.html
- What the Windows file really contains: its build switches, file `cmake/DakotaConfig.cmake` in the zip (4.3). The
  manual also lists `npsol_sqp`, `nlssol_sqp`, `nlpql_sqp`, `dot_*`, `nowpac` and `genie_*`; no switch for them is set
  there, so they are not available in this file.

---

## 2. How a wrong optimum is noticed

### 2.1 What the program does already (code of 2026-12-25)

- A result counts only when it keeps every limit to one millionth, "whatever the optimiser reports about itself"
  (`optim.py`).
- Two optimisers of different type are compared: area 0.2 %, width and height 1 %. An exact optimum is worked out
  without an optimiser (`opt_exact`).
- A note names the limits and bounds that decided the size, and what nobody checked (`cant_notes`).
- `tests/bench_optimise_ref.py` runs four published problems and solves three final designs again as 3-D solids.

This is good for a formula. A finite element study needs more, because one solve takes seconds, the results carry mesh
noise, and no exact optimum exists.

### 2.2 How an optimiser can be wrong, and which check sees it

| What goes wrong | Evidence | Seen by rule |
|---|---|---|
| It stops too early | Dakota's own textbook example with CONMIN: "the optimizer stopped at the point" (0.5, 0.5), goal value 0.128; the exact value there is 0.125 (my calc), so the report is 2.4 % too high | c, d, e |
| It does not report its best point | `coliny_cobyla`: "the best function value is not always returned to Dakota for reporting" | h |
| Its best point breaks a limit | Dakota issue #165 (open): limit 0.795576, best point 7.95864e-01 | b |
| It reports a wrong number | Dakota issue #206 (open): three search methods report 0 as the goal value when they work on a stand-in model | a |
| A failed solve counts as a value | OpenMDAO's SciPy driver hands the optimiser the value 0 when a solve fails; Dakota's `recover` puts in dummy values | i |
| A stand-in model has a dent that is not there | every method that uses Kriging | a |
| Gradients are wrong through mesh noise | "inaccurate derivatives will often lead to failures in the search or premature termination of the method" | c, d |
| It finds a local optimum | "They are not intended to find global optima in nonconvex design spaces." | c, g |
| Multipliers are wrong | OpenMDAO issue #3859: errors up to 0.34 with the default setting in badly scaled cases | d |
| All optimisers are right, the model is wrong | the same mesh error or load error for all | a, j |

Sources: textbook example https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/examples/additionalexamples.html ;
`coliny_cobyla` https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/reference/method-coliny_cobyla.html ; issues
https://github.com/snl-dakota/dakota/issues/165 , https://github.com/snl-dakota/dakota/issues/206 and
https://github.com/OpenMDAO/OpenMDAO/issues/3859 ; the two general quotations
https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/studytypes/optimization.html ; SciPy driver: installed file
`openmdao/drivers/scipy_optimizer.py`, functions `_objfunc` and `run`.

### 2.3 Rules for every optimisation with finite elements (fixed now)

- **a. Solve again.** The best design is solved from new by every solver of the study, on the study's mesh and on one
  with half the element size. Only these numbers are shown. Limit: 2 % between solvers and between the two meshes.
  Reason: 2 % is what two solvers may differ in a static study here (tests/bench_optimise_ref.py). If the finer mesh
  is too large for the PC, the text is "not checked on a finer mesh" and the result is not VERIFIED.
- **b. Keep every limit in every solver.** There is no tolerance on the user's limits. To make this possible, the
  search works with limits tightened by 1 %. Reason: half of the 2 % in rule a.
- **c. Ask a second optimiser** of another type and with other source code (2.4), from other starting points. Limits:
  goal within 1 %, each variable within 5 %. Reason: for the beam in O3 (3.9) a random error d in all heights raises
  the goal by 6 d^2, so 1 % in the goal belongs to 4 % in the variables (my calc). If the goal agrees and the
  variables do not, the text is "several designs are equally good". Formula problems keep the tab's sharper limits
  (0.2 % and 1 %).
- **d. Test the slope.** At the best design, the slope of the goal must be balanced by the slopes of the limits and
  bounds that rule there: `residual = |grad ln f + sum(lambda_j grad g_j)| / |grad ln f|`, with all lambda_j >= 0
  (non-negative least squares) and central differences in ln x.
  - Limit: 5 % for solids that are meshed anew each time, 2 % for shells and formulas.
  - Reason: the slope error is about `(10/3) s^2 + e / (3 s)` for a cubic law, step s and noise e (my calc). With the
    best step this gives 3.4 % for e = 0.4 % and 0.3 % for e = 0.01 %.
  - It is sharp: on benchmark D1 a residual of 5 % belongs to a design only about 0.13 % too heavy (my calc).
- **e. Try neighbours.** 2 n + 10 designs within 3 % that keep the limits. None may be better by more than 0.5 %.
  Reason: just above the largest difference seen in the design study (0.4 %).
- **f. Name what ruled:** limits and bounds that are active, as the tab does now.
- **g. List all starting points** and their end points. The text is "best of N starts". The word "global" is not used.
- **h. Keep an own table of all solves.** The answer is the best row that keeps the limits, not the optimiser's last
  word.
- **i. A failed solve is a failed solve.** It never becomes a number. If more than 20 % fail, stop with a message.
- **j. Say what was not a limit:** buckling, fatigue, vibration, large movement. If the best design is thin, run a
  buckling study on it without being asked. Reason: until 2026-12-25 the tab called a 4 x 70.7 mm section VERIFIED
  that tips over sideways at about half its load (comment in `domains.py`).

Measured noise behind these limits (docs/PLAN_2026-12-24.md, tests/check_sweep.py): linear sweeps exact to 6e-8, shell
thickness within 0.01 % of 1/t^3, height of a solid within 0.4 % of 1/h^3. Most of that 0.4 % is not noise: with shear
and the turning of the end face included, the two ratios are 1.94577 and 0.58136; the test gave 1.9460 and 0.5812, so
the noise is about 0.03 % (my calc: Timoshenko beam, shear factor 5/6).

**Sensitivity results:** no index below -0.02, the sum of the first indices at most 1.02, and every total index at
least its first index minus 0.02. A second implementation must agree within both intervals. Reason: with 20,480
formula runs my largest error on the Ishigami function was 0.012 (20 seeds, my calc).

**Reliability results:** the number shown comes from sampling, with its interval. FORM and SORM stand beside it.
VERIFIED needs two implementations and an interval that covers both.

### 2.4 Optimisers that share source code are one opinion

| Method | Same origin | Evidence |
|---|---|---|
| DIRECT | SciPy `direct`, NLopt `GN_ORIG_DIRECT`, Dakota `ncsu_direct` | SciPy: "This code is based on the DIRECT 2.0.4 Fortran code by Gablonsky et al."; NLopt: "based on the original Fortran code by Gablonsky et al."; Dakota: "This version is documented in [Gab01]", which is "J. Gablonsky. Direct version 2.0 userguide technical report" |
| SLSQP | SciPy, NLopt `LD_SLSQP` | SciPy: "originally developed by Dieter Kraft"; NLopt: "based on the implementation by Dieter Kraft" |
| COBYLA | NLopt, Dakota `coliny_cobyla` | NLopt: "a derivative of Powell's implementation". SciPy now has new code for the same method ("replaced by a pure Python version from the PRIMA package") |
| All of OpenMDAO's SciPy and pymoo drivers | SciPy and pymoo themselves | they call the installed packages |

**Really separate codes:** NLopt `GN_DIRECT` ("a from-scratch re-implementation"), NLopt MMA and CCSAQ ("completely
independent of Svanberg's, whose code we have not examined"), Dakota's OPT++, CONMIN, HOPSPACK, NOMAD and JEGA,
pymoo's genetic and differential evolution, and the cma package.

**Pairs to use:** SciPy SLSQP with NLopt CCSAQ (both use gradients); SciPy COBYQA with NLopt COBYLA (both without,
tens of solves). The genetic methods need thousands of solves, so they are for formulas only. Later also Dakota's
OPT++ or NOMAD.

Sources: https://nlopt.readthedocs.io/en/latest/NLopt_Algorithms/ ;
https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/reference/method-ncsu_direct.html ;
https://snl-dakota.github.io/docs/7.0.0/users/misc/bibliography.html ; SciPy 1.18.1, installed files
`scipy/optimize/_direct_py.py`, `_slsqp_py.py`, `_cobyla_py.py`.

---

## 3. OpenMDAO

### 3.1 Verdict

**Take later; it adds little today.** It is not an optimiser. It calls SciPy and pymoo, which the program calls
itself, and the new `optim.py` already does the organising for one study. It becomes useful when two coupled models
are optimised together, or when a solver delivers gradients. Best alternative for the next step: `optim.py` with NLopt
(section 6.1).

**Do not remove the installed copy.** OpenAeroStruct 2.12.2, which docs/research_tools_aero.md proposes for a wing
study, asks for "openmdao!=3.40,>=3.35": https://pypi.org/pypi/openaerostruct/json . There it works under the wing
solver, not as an optimiser.

### 3.2 Version and maintainers

- Last release: 3.46.0, 2026-12-16: https://github.com/OpenMDAO/OpenMDAO/releases/tag/3.46.0
- Last commit on `master`: 2026-12-16:
  https://github.com/OpenMDAO/OpenMDAO/commit/b5aa436ec5eac7590c683f5cb84f221be310a6a3
- Maintainer: NASA. "OpenMDAO is the open source framework developed by NASA":
  https://software.nasa.gov/software/LEW-18550-1
- The program has 3.45.2 of 2026-10-27 (requirements.txt).

### 3.3 Licence

- Apache-2.0: "Licensed under the Apache License, Version 2.0":
  https://raw.githubusercontent.com/OpenMDAO/OpenMDAO/master/LICENSE.txt
- It fits GPL-3.0: "Apache 2 software can therefore be included in GPLv3 projects, because the GPLv3 license accepts
  our software into GPLv3 works.": https://www.apache.org/licenses/GPL-compatibility.html
- Parts in the package: no compiled code at all, so no MKL, MPI, METIS, ParMETIS, SCOTCH, Triangle, TetGen or UMFPACK
  (list of its 1,187 files). It carries JavaScript for its reports: D3 v6, jQuery 3.4.1, Tabulator 5.4.4. Their
  licence texts are not in the package: **NOT CONFIRMED**.
- No limit on commercial use or on publishing benchmarks in the licence text.
- **Result: may ship inside a GPL-3.0 program.**

### 3.4 Windows

- **Ready package (PyPI):** `openmdao-3.46.0-py3-none-any.whl`, 13,973,047 bytes, 2026-12-16, Python 3.10 or newer,
  all systems ("Operating System :: Microsoft :: Windows"): https://pypi.org/pypi/openmdao/json ; file:
  https://files.pythonhosted.org/packages/5c/66/915a3c5c362efc92552f488c4ffd27784edbeac9bb9a7a2231537d80a8e5/openmdao-3.46.0-py3-none-any.whl
- Also conda-forge, `openmdao-3.46.0-pyh5ded981_0.conda`, 12,312,104 bytes:
  https://api.anaconda.org/package/conda-forge/openmdao
- It needs networkx, NumPy, SciPy, packaging and requests (same PyPI page).
- More optimisers come only with pyOptSparse. It is not on PyPI. conda-forge has a Windows build for Python 3.12:
  `pyoptsparse-2.17.3-np2py312h01f6a15_0.conda`, 629,574 bytes, 2026-12-21, LGPL-3.0-only:
  https://api.anaconda.org/package/conda-forge/pyoptsparse . "We do not provide the source code for SNOPT and NLPQLP,
  due to their restrictive license requirements.": https://raw.githubusercontent.com/mdolab/pyoptsparse/main/README.md
- No special processor or graphics card.

### 3.5 Size

- Unpacked 28.8 MB (sum of the file sizes in the package). In the program's environment 44 MB with Python's compiled
  copies, and networkx 19 MB. NumPy and SciPy are needed by the program anyway.
- No package that is installed today asks for OpenMDAO (package metadata), but OpenAeroStruct will (3.1). networkx is
  also asked for by PyMuPDF, which the installer leaves out.

### 3.6 Running without a window

- **Interface:** Python only. The model is a Python class with a `compute()` function; there is no input file. It
  should run in a child process like the other solvers.
- **Meshes:** it reads none. The numbers would come from `sweep.run_once`.
- **Results:** `prob.driver.result` has `success`, `exit_status`, `iter_count` and `model_evals`; all runs can go to
  an SQLite file and be read with `CaseReader` (sampling page in 1.2).
- **Progress and stopping:** from our own evaluation function. The SciPy driver has no stop signal, so the child
  process is ended.
- **Exit code:** a failed optimisation is not an error by itself; `success` must be read.
- **Files:** it writes reports without being asked. "To turn off OpenMDAO's default report generation, the user should
  set the OPENMDAO_REPORTS environment variable to any one of these five case-insensitive values: '0', 'false', 'no',
  'off', or 'none'.": https://openmdao.github.io/OpenMDAO/latest/features/reports/reports_system.html .
  `OPENMDAO_WORKDIR` sets the folder (installed file `openmdao/utils/file_utils.py`).

### 3.7 What it would add here

- **For one study with 1 to 6 parameters: little.** The optimisers are the ones that we have. New would be Lagrange
  multipliers (which limit costs how much), which rule d of 2.3 gives anyway.
- **For coupled studies: a real addition.** Two models that feed each other can be solved and optimised as one
  problem. No row of the plan asks for that yet.
- **As a second solver for an existing study type: nothing.** It solves no physics.

### 3.8 Second solver or exact solution for every output

| Output | Second source |
|---|---|
| Best design and goal | NLopt CCSAQ or COBYLA, called directly, plus the rules in 2.3 |
| Values at the best design | all solvers of the study type, two meshes |
| Derivatives | own central differences with two step sizes |
| Lagrange multipliers | non-negative least squares on own slopes; exact value in O4 |
| Coupled solution | closed form in O2 |

### 3.9 Benchmarks (complete data, limits fixed now)

They test the whole chain, whichever layer organises it. O1 to O3 are formulas, O4 uses finite elements.

**O1. Paraboloid (first smoke test).**
- Minimise `f = (x - 3)^2 + x y + (y + 4)^2 - 3` with x and y from -50 to 50, start (50, 50).
- Exact: x = 20/3, y = -22/3, f = -82/3 (my calc: slope zero). The page says "Optimal solution (minimum): x = 6.6667;
  y = -7.3333", and its run ends at -27.33333333333333:
  https://openmdao.github.io/OpenMDAO/latest/features/building_blocks/drivers/scipy_optimize_driver.html
- Limits: f within 1e-6 (relative), x and y within 1e-4. Reason: the documented COBYLA run is 8e-13 off in f, which
  belongs to 1.3e-6 in x and y (my calc); the limits leave room for an earlier stop.

**O2. Sellar problem: two coupled formulas with two limits.**
- Minimise `x^2 + z2 + y1 + exp(-y2)`, with `y1 = z1^2 + z2 + x - 0.2 y2` and `y2 = sqrt(y1) + z1 + z2`.
- Limits: `3.16 - y1 <= 0` and `y2 - 24 <= 0`. Bounds: x, z1 and z2 from 0 to 10. Start: x = 1, z = (5, 2).
- Documented optimum: 3.183393951732658 at z1 = 1.97763888, z2 = 0, x = 0:
  https://openmdao.github.io/OpenMDAO/latest/basic_user_guide/multidisciplinary_optimization/sellar_opt.html
- Exact (my calc): at the optimum x = z2 = 0 and y1 = 3.16, so
  `z1 = (0.2 + sqrt(0.04 + 4 (3.16 + 0.2 sqrt(3.16)))) / 2` = 1.977638883463, `y2 = sqrt(3.16) + z1` = 3.755277766926
  and the goal is `3.16 + exp(-y2)` = **3.183393951641**.
- Limits: goal within 1e-6 (relative), z1 within 1e-4. Reason: the documented run is within 3e-11; the rest is room
  for finite differences.

**O3. Stiffest cantilever for a given volume, 50 heights.**
- E = 1, length 1, width 0.1, volume 0.01, force 1 at the tip, 50 equal Euler beam elements, one height each. Minimise
  the compliance (force x tip deflection).
- Documented: 23762.153677607803 after 148 steps, heights from 0.14915737 (wall) to 0.01610862 (tip):
  https://openmdao.github.io/OpenMDAO/latest/examples/beam_optimization_example.html
- Exact (my calc): the compliance is the sum of `A_i / h_i^3` with `A_i = 4 ((L - x_i)^3 - (L - x_(i+1))^3) / (E b)`
  for a unit force. The sum of the heights is `H = V / (b L / 50)`. So `h_i` goes with `A_i^(1/4)`, and
  `C = (sum of A_i^(1/4))^4 / H^3` = **23762.153677996**. A beam of constant height has 40000.
- Limits: compliance within 1e-6, each height within 1e-3 (relative). Reason: C rises by 6 d^2 for a random height
  error d, so 1e-6 belongs to 0.04 % (my calc).

**O4. Lightest solid cantilever, solved with finite elements in the loop.**
- Box, length 500 mm, width b from 10 to 60 mm, height h from 10 to 120 mm. E = 70 GPa, Poisson's ratio 0. One end
  face fixed, 1000 N as an even force on the other end face, along the height.
- Minimise b x h. Only limit: largest displacement at most 5 mm. (A stress limit is left out on purpose: the stress at
  a fixed edge grows without end as the mesh gets finer.)
- Mesh: quadratic tetrahedra, 5 mm (two across the width); for the check 2.5 mm.
- Reference (my calc): b = 10 mm (its bound), **h = 52.44 mm, area 524.4 mm^2**. Formula: the tip goes down by
  `4 F L^3 / (E b h^3) + F L / (5/6 G b h)` with `G = E / 2`. The end face turns by `6 F L^2 / (E b h^3)`, so its edge
  also moves `h / 2` times that along the beam. The largest displacement is the root of the sum of squares. Bending
  alone: 522.8 mm^2.
- Second reference: 1 % more allowed deflection saves 0.335 % of the area (Lagrange multiplier, my calc).
- Limits: area, b and h within 1 %, multiplier within 5 %. Reason: 0.4 % mesh difference in the deflection is only
  0.13 % in the area (my calc); shear is 0.2 % of the area; 0.5 % is left for the optimiser.
- The stress of 109 MPa and the sideways buckling factor of 6.3 (formula of the tab) do not rule (my calc).

### 3.10 Smallest useful first version

Only when a coupled optimisation is wanted. (For a single study use 6.1.)

- **Inputs:** two studies; which output of the first feeds which input of the second; 1 to 6 parameters with bounds;
  one goal; up to 5 limits.
- **Outputs:** best design, both studies solved again by all their solvers, how well the two agree at their common
  values, what ruled, multipliers, table of all solves, CSV.
- **Refuse:** missing bounds; whole-number choices (number of ribs); the element size as a parameter; dimensions of a
  CAD file; a coupling that has not settled to 1e-4; more than two studies.
- **Parts of the work:** raise the version to 3.46.0; one component class around `sweep.run_once`; child process with
  progress and stop; a small driver for NLopt (OpenMDAO has none: search of the installed package); rules a to j of
  2.3; tests O1 to O4.
- **Tests:** O1 to O3 are formulas: some seconds expected, NOT MEASURED. O4: at most 60 solves per optimiser. A design
  study row with all five solvers took about 15 s on 2026-12-24 (16 rows in about 4 minutes, folder times), so one
  solver needs about 3 s on that smaller mesh. Memory: that of one static study.

### 3.11 Risks and traps

- **Wrong multipliers in the installed version.** `compute_lagrange_multipliers` is inaccurate with its default
  setting: https://github.com/OpenMDAO/OpenMDAO/issues/3859 (closed, repaired in 3.46.0). In 3.45.2 use
  `use_sparse_solve=False`.
- **One failed solve ends the run.** The SciPy driver catches the error, hands back 0 and raises the error at the end
  (installed file `drivers/scipy_optimizer.py`). The manual warns: "Some optimizers may fail to navigate around the
  bad region and find a solution at all. Other may find an incorrect solution.":
  https://openmdao.github.io/OpenMDAO/latest/advanced_user_guide/analysis_errors/analysis_error.html
- **The genetic drivers use a penalty,** so their best design can break a limit (installed file
  `drivers/genetic_algorithm_driver.py`).
- **Open issues:** the SciPy driver stores gradients next to the wrong design point
  (https://github.com/OpenMDAO/OpenMDAO/issues/3879 ); text tables stop with a UnicodeEncodeError on Windows
  (https://github.com/OpenMDAO/OpenMDAO/issues/3888 ); wrong derivatives in the nearest-neighbour and Akima models
  (https://github.com/OpenMDAO/OpenMDAO/issues/3893 , https://github.com/OpenMDAO/OpenMDAO/issues/3896 ).
- **Changing interface:** "There will be periodic changes to the API. User's are encouraged to pin their version of
  OpenMDAO to a recent release and update periodically.":
  https://raw.githubusercontent.com/OpenMDAO/OpenMDAO/master/README.md
- **NOT CONFIRMED:** licences of the three JavaScript parts; run time and memory here.

---

## 4. Dakota

### 4.1 Verdict

**Take later, as an optional download.** It is the most useful of the three: it brings study types that the program
does not have (which input matters, scatter, probability of failure) and several optimisers with source code of their
own. But the design study must first change several parameters at once (6.1). Then SciPy sampling and a small FORM of
our own lead, and Dakota is the second opinion. If only one package for uncertainty is wanted, OpenTURNS is easier to
drive (6.3).

### 4.2 Version and maintainers

- Last release: 7.0.0, 2026-11-17: https://github.com/snl-dakota/dakota/releases/tag/v7.0.0 . Before it 6.24
  (2026-05-15) and 6.23 (2025-11-17), so two releases a year: https://github.com/snl-dakota/dakota/releases
- Last commit on `devel`: 2026-12-22:
  https://github.com/snl-dakota/dakota/commit/2953f26a0a418c44b15da08462a8cbd06edba3ba
- Maintainer: Sandia National Laboratories: https://raw.githubusercontent.com/snl-dakota/dakota/devel/README

### 4.3 Licence

- **Dakota itself:** LGPL, "either version 2.1 of the License, or (at your option) any later version":
  https://raw.githubusercontent.com/snl-dakota/dakota/devel/README . It fits a GPL-3.0 program, because the licence
  itself allows the change: "You may opt to apply the terms of the ordinary GNU General Public License instead of this
  License to a given copy of the Library.": https://raw.githubusercontent.com/snl-dakota/dakota/devel/LICENSE
- **Are NPSOL, NLPQL and DOT in the download? No.**
  - "The commerically licensed packages are not distributed with public versions of Dakota." [sic]. The same file
    lists the three as "Commercial license (optional add-on)" (README above).
  - The zip has no library file of the three (only example inputs name them), and its build switches do not name them
    (`cmake/DakotaConfig.cmake`: HAVE_ROL, HAVE_CONMIN, HAVE_OPTPP, HAVE_NOMAD, HAVE_JEGA, HAVE_NCSU, HAVE_NL2SOL,
    HAVE_ACRO, DAKOTA_HOPS, HAVE_PSUADE, HAVE_DDACE, HAVE_FSUDACE, HAVE_DREAM, HAVE_SURFPACK and others).
  - The manual: "NPSOL requires a separate software license and therefore may not be available in all versions of
    Dakota. CONMIN or OPT++ methods may be suitable alternatives.":
    https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/reference/method-npsol_sqp.html
- **Free parts inside** (same README): LGPL: DDACE, FSUDace, JEGA, LHS, NOMAD, OPT++, PECOS, PSUADE, Surfpack, DREAM,
  HOPSPACK, APPROXNN; BSD: Acro (with Colin and SCOLIB), Teuchos, ROL, BLAS and LAPACK; MIT: NCSUOpt, COBYLA, JSON,
  PEGTL, AMPL; MPL2: Eigen; public domain: CONMIN, DFFTPACK; Boost's own licence; HDF5 ("BSD-style") and zlib. NL2SOL
  is "Publicly Available". GPL parts (FFTW, CDDLIB, GSL) are "disabled by default".
- **Not inside** (list of the 6,905 zip entries): MKL, MPI, METIS, ParMETIS, SCOTCH, Triangle, TetGen, UMFPACK.
- **Intel runtime files inside:** `svml_dispmd.dll`, `libmmd.dll`, `libifcoremd.dll`, `libifportmd.dll` (24.0 MB
  together). The zip has no licence text for them. Intel's text for its developer tools ("Version August 2024") says:
  - "Any distribution of the Redistributables must only be as part of Your Product";
  - they need "a license agreement that prohibits reverse engineering, decompiling or disassembly of those
    Redistributables";
  - you may not "modify, create a Derivative Work, link, or distribute the Materials so that any part of it becomes
    Reciprocal Open Source Software"; its examples are "the GNU General Public License or the Mozilla Public License".
  - Read in Intel's own licence package `intel-cmplr-lic-rt` 2026.3.0: https://pypi.org/pypi/intel-cmplr-lic-rt/json .
    That exactly this version of the text covers these four files is NOT CONFIRMED.
- **Commercial use, benchmarks:** no limit in the LGPL. The Intel text limits only pre-release material: "disclose to
  any third party any benchmarks, performance results, or other information relating to the Pre-Release Materials".
- **Result: optional download only,** the unchanged official file straight from the project's release page, started as
  a separate program. Not in our installer and not repacked by us.

### 4.4 Windows

- **Official binary:** `dakota-7.0.0-public-windows.Windows.x64-cli.zip`, 184,185,945 bytes, 2026-11-17, SHA256
  c3636bffeb0fbebb967233ff5ce81ce7ae278a7a1ee0c319b33ffdfd54f5d7c9:
  https://github.com/snl-dakota/dakota/releases/download/v7.0.0/dakota-7.0.0-public-windows.Windows.x64-cli.zip
- It brings its own Microsoft and Intel runtime files. No installer and no administrator rights are needed to unpack
  it.
- **No Python interface on Windows:** "(Our Windows binaries currently are not distributed with full Python
  support.)": https://snl-dakota.github.io/docs/7.0.0/users/setupdakota.html . So `dakota.exe` is used, from any
  Python version.
- conda-forge has only 6.16.0 for Linux (2024-04-01): https://api.anaconda.org/package/conda-forge/dakota
- **Trap:** the PyPI package `dakota` 0.0.1 is something else: https://pypi.org/pypi/dakota/json
- **Own build:** needs a C++20 compiler and Boost 1.75 or newer; the release notes of 6.23 name "MSVS 2022 and Intel
  oneAPI 2024": https://snl-dakota.github.io/docs/7.0.0/users/misc/releasenotes/623.html . Only worth it to get rid of
  the Intel files.
- 64-bit processor, no graphics card. Which instruction set it needs is NOT CONFIRMED.

### 4.5 Size

From the list of files in the zip (my sums):

| Folder | Unpacked | Needed |
|---|---|---|
| `lib` (static libraries for developers) | 777.5 MB | no |
| `bin` (programs and DLLs) | 181.8 MB | yes |
| `share` (examples, tests, licence texts) | 35.3 MB | licence texts only, 0.1 MB |
| `include`, `cmake` | 30.0 MB | no |
| **Together** | **1,024.5 MB** | **182 MB** |

`dakota.exe`, `dakota_restart_util.exe`, `dakota_parser.exe` and all DLLs alone are 125.6 MB; that the other programs
in `bin` can be left out is NOT CONFIRMED.

### 4.6 Running without a window

- **Command line:** `dakota.exe -input study.in -output study.out -error study.err`, or `-json study.json`. `-check`
  only checks the input. https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/running/commandline.html
- **Input:** its own text format or JSON; "Both formats are fully supported.":
  https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/inputfile/json.html . JSON is the better choice for us.
- **How it calls our solver:** it writes a parameters file, starts a program and reads a results file:
  https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/introduction/couplingtosimulations.html . For us that is a
  small Python script around `sweep.run_once`.
- **Meshes:** it reads none.
- **Results:** `dakota_tabular.dat`, one line per solve
  (https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/output/tabulardata.html ), the text output, or HDF5:
  "HDF5 is enabled in our publicly available downloads."
  (https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/output/hdf.html ).
- **Progress:** count the lines of `dakota_tabular.dat`.
- **Stopping and going on:** every solve is stored in `dakota.rst`; `-read_restart` continues from there:
  https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/running/restart.html
- **Exit codes:** 0 is good. Errors give 193 to 255, for example 254 wrong input, 252 interface, 249 method (my
  reading of https://raw.githubusercontent.com/snl-dakota/dakota/v7.0.0/src/dakota_global_defs.hpp ). The code after a
  stop on Windows is NOT CONFIRMED.

### 4.7 What it would add here

- **New: "Which input matters?"** Sobol' indices from polynomial chaos need 9, 27 or 81 solves for 2, 3 or 4 inputs (3
  points per input, my calc); from plain samples they need N x (M + 2) solves, that is 5,000 for N = 1,000 and 3
  inputs. Morris screening for many inputs.
- **New: "How likely is it that a limit is passed?"** FORM, SORM, EGRA, importance sampling.
- **New: optimisation with a reliability limit,** later.
- **Second opinion for optimisation:** OPT++, NOMAD, HOPSPACK, JEGA.
- **Little:** plain sampling plans and simple statistics. SciPy, which is installed, does these.
- It works on the numbers of every study type of the design study, and is a second *solver* for none of them.

### 4.8 Second solver or exact solution for every output

| Output | Second source |
|---|---|
| Mean, scatter, percentiles | SciPy sampling with our own statistics; exact values in D4 |
| Correlations | NumPy and SciPy on the same table of solves |
| Sobol' indices | SciPy `sobol_indices`; exact values in D2 and D4 |
| Morris screening | SALib 1.6.0 (MIT) or a short function of our own |
| FORM and SORM | own FORM (Hasofer-Lind steps); OpenTURNS; exact value in D4 |
| Probability of failure | own importance sampling around the FORM point; OpenTURNS; exact value in D3 and D4 |
| Best design | SciPy, NLopt, pymoo and the rules in 2.3; exact value in D1 |

### 4.9 Benchmarks (complete data, limits fixed now)

Sources: problems on https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/examples/additionalexamples.html .
"Baseline" is Dakota's own expected output in the zip, folder `share/dakota/test`.

**D1. Lightest cantilever with two loads (optimum, formula).**
- Minimise w x t (width, thickness from 1 to 4). Length L = 100, strength R = 40000, E = 2.9e7, loads X = 500
  (sideways) and Y = 1000 (vertical), all in inch and pound units.
- Limits: stress `600 Y / (w t^2) + 600 X / (w^2 t) <= R`; displacement
  `4 L^3 / (E w t) sqrt((Y/t^2)^2 + (X/w^2)^2) <= 2.2535`.
- Documented (NPSOL, 33 solves): w = 2.3520341271, t = 3.3262784077, area 7.8235203313.
- Exact (my calc): only the displacement rules. With `r = w / t` the area to the fourth power goes with
  `Y^2 r^2 + X^2 / r^2`, so `r = sqrt(X / Y)` and the area is `sqrt(4 L^3 / (2.2535 E)) (2 X Y)^(1/4)` =
  **7.823520331**, w = 2.352034, t = 3.326278. The stress is at 98.4 % of its limit.
- Limits: gradient methods: area within 1e-4, w and t within 1 %. Methods without gradients: area within 1 %, w and t
  within 10 %. No limit passed by more than 1e-4. Reason: the area rises only by e^2 / 2 for an error e in the ratio
  `w / t`, so 1e-4 belongs to 1.4 % and 1 % to 14 % in that ratio (my calc).

**D2. Ishigami function (sensitivity, formula).**
- `y = sin(x1) + 7 sin(x2)^2 + 0.1 x3^4 sin(x1)`, all three inputs even between -pi and pi.
- Exact (my calc from the closed form, the same as in the zip,
  `examples/official/global_sensitivity/direct_pce/README.md`): first indices 0.313905, 0.442411, 0; total indices
  0.557589, 0.442411, 0.243684.
- Dakota's documented results: polynomial chaos of order 10 (1,000 solves): largest error 0.00022; sampling with
  5,000 solves: largest error 0.092 (same folder and `direct_sampling/README.md`).
- Limits: polynomial chaos within 0.001; sampling with N = 10,000 within 0.05; SciPy with n = 16,384 within 0.01.
  Reasons: about 5 times the documented error; 0.092 falls to 0.029 with 10 times the samples (square root); my
  largest error in 20 seeds was 0.003.

**D3. Portal frame (reliability; the test that FORM alone must fail).**
- `g = x1 + 2 x2 + 2 x3 + x4 - 5 x5 - 5 x6`, failure when `g <= 0`. All inputs independent and log-normal, given as
  (mean, standard deviation): x1 to x4 (120, 12), x5 (50, 15), x6 (40, 12).
- FORM baseline: 9.4330621958e-03, beta 2.3481657370; SORM baseline 1.2640106440e-02 (`dakota_portal_frame.base`). My
  own FORM gives the same beta. The manual's text gives 1.201e-02 for SORM.
- Exact (my calc: numerical convolution of the six densities, steps 0.5, 0.25 and 0.125 agree to 5 digits; 2,000,000
  samples give 0.01231 +- 0.00016): **0.012205**. So FORM is 22.7 % too low and SORM 3.6 % too high.
- Limits: (1) FORM beta within 0.0005 and the SORM value within 1 % of the baselines: the installation works. (2)
  100,000 samples: the 99 % interval (+-0.0009) covers 0.012205. (3) With FORM alone the program must refuse VERIFIED.
  Reason for (3): this is the known case where it is wrong.

**D4. Shell strip with scatter (finite elements, everything exact).**
- The strip of `tests/check_sweep.py` W4: 200 x 20 mm, thickness 2 mm, Poisson's ratio 0, one short edge fixed, force
  at the other. Deflection `u = 4 F L^3 / (E b t^3)`.
- Independent log-normal inputs (mean, coefficient of variation): force 1 N, 10 %; E 210 GPa, 5 %; thickness 2 mm,
  3 %.
- Exact (my calc: ln u is normal; `s_i = a_i^2 ln(1 + cv_i^2)`, exponents a = 1, -1, -3, S = sum of the s_i):
  - mean 0.959929 mm, standard deviation 0.138297 mm;
  - first indices `(exp(s_i) - 1) / (exp(S) - 1)`: force 0.48179, E 0.12045, thickness 0.39166; totals 0.48692,
    0.12264, 0.39656;
  - chance that u exceeds 1.3 mm: beta = 2.18748, **P = 0.014354**. FORM and SORM are exact here.
- Mesh: shell elements of 2 mm, as in W4; the check with 1 mm must change the deflection by less than 0.1 %.
- Limits: beta within 0.01, P within 3 %, indices from polynomial chaos (order 3) within 0.002, mean within 0.1 %,
  scatter within 0.5 %. Reason: the strip is within 0.01 % of the formula, which is 0.0007 in beta; order 3 leaves out
  4e-7 of the variance; 0.01 in beta belongs to 2.5 % in P; the rest is room for finite differences (my calc).

**More checked values, not needed for the first version:**
- Steel section, `g = Fy Z - 1140`, Fy log-normal (38, 3.8), Z normal (54, 2.7): FORM beta 5.150785, FORM 1.29699e-07,
  SORM baseline 1.37837e-07, exact 1.378219e-07 (my calc: one integral over Z).
- D1 with scatter (R 40000 / 2000, E 2.9e7 / 1.45e6, X 500 / 100, Y 1000 / 100, all normal; beta at least 3 for both
  limits): documented (2.45, 3.88) and 9.52; exact w = 2.4521, t = 3.8825, area 9.52027 (my calc).
- **Do not use the "container" example:** the manual prints a wall factor of 1.05, the program that made the
  documented result 98.43 uses 1.04: https://raw.githubusercontent.com/snl-dakota/dakota/devel/test/container.cpp .
  The printed formula gives 99.06 (my calc).

### 4.10 Smallest useful first version

- **Name:** "Scatter and risk" as a mode of the design study.
- **Inputs:** a study that the design study can run; 2 to 6 of its parameters, each with a mean and a scatter (normal,
  log-normal) or two bounds (even); one output and, if wanted, its limit.
- **Outputs:** mean and scatter of the output; which input matters (first and total index); chance to pass the limit,
  from sampling around the FORM point, with its interval, and FORM and SORM beside it; table of all solves; CSV.
- **How:** SciPy and own code first; Dakota with the same inputs as second opinion, if it is installed. One leading
  solver for the many solves; all solvers at the mean values and at the point of most likely failure.
- **Refuse:**
  - inputs that depend on each other (trap in 4.11);
  - a normal distribution with more than 15 % scatter for a quantity that must be positive (at 30 % it is negative in
    4 of 10,000 cases, my calc);
  - the element size as an input; `recover` with dummy values; VERIFIED from FORM alone; `coliny_cobyla`;
  - probabilities below 1e-6: they depend on the assumed distribution more than on the model.
- **Parts of the work:** download item with SHA256 as for openEMS in `core/packbuild.py`; JSON writer; driver script;
  reader for the table and the text output; own FORM and importance sampling; window; tests D1 to D4.
- **Tests:** D1 to D3 are formulas: some seconds expected, NOT MEASURED. D4 about 30 solves for FORM and 64 for
  polynomial chaos (4 points per input), a shell solve each. Memory: Dakota's own need NOT CONFIRMED; otherwise that
  of one shell study.

### 4.11 Risks and traps

- **Correlated inputs mean two different things.** In sampling "the correlation matrix specifies rank correlations";
  in reliability and expansion methods it "specifies correlation coefficients (normalized covariance)":
  https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/reference/variables-uncertain_correlation_matrix.html . On
  Dakota's own baseline (`dakota_logratio_verify.base`, 100,000 samples) this shifts a probability from 0.1035 to
  0.1083 (my calc). So correlated inputs are refused at first.
- **FORM and SORM need `nip`.** The search with the keyword `sqp` uses NPSOL, which is missing:
  https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/reference/method-local_reliability-mpp_search.html
- **Do not use `coliny_cobyla`:** see 2.2; the page adds "Neither bug will be fixed".
- **`efficient_global` (EGO)** "is in prototype form", and before 7.0 it could report a wrong best point with limits:
  https://snl-dakota.github.io/docs/7.0.0/users/misc/releasenotes/70.html . Use 7.0.0 or newer.
- **Old inputs do not run in 7.0.** "Instead of model surrogate global, it's now necessary to specify model
  global_surrogate." (same page).
- **Windows:** with `fork` the driver "must be a valid executable (not script)", so no .bat file
  (https://github.com/snl-dakota/dakota/issues/116 ). Start `python.exe` with our script as its argument. Do not use
  `link_files`: "support on Windows varies"
  (https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/reference/interface-analysis_drivers-fork-work_directory-link_files.html
  ).
- **Failed solves:** the driver must write a results file that begins with "fail". "If the file does not exist when
  the analysis driver exits, a Dakota error results, causing Dakota itself to terminate.":
  https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/reference/interface-failure_capture.html
- **Parallel solves:** with `asynchronous` and no number, the default "is all concurrency that is available". Always
  set `evaluation_concurrency`, first to 1:
  https://snl-dakota.github.io/docs/7.0.0/users/usingdakota/reference/interface-asynchronous.html
- **Usage tracking:** the source can report runs with user and computer name to a server, but this is "disabled" by
  default, the switch is not in the Windows file's build list, and the file has no curl library:
  https://raw.githubusercontent.com/snl-dakota/dakota/v7.0.0/src/CMakeLists.txt . Set `DAKOTA_NO_TRACKING` anyway.
- **NOT CONFIRMED:** Intel terms for exactly these files; instruction set; which files of `bin` can go; exit code
  after a stop; run time and memory; that nothing else in the zip needs an extra runtime.

---

## 5. TACS

### 5.1 Verdict

**Do not take.** "At present, Windows installation is not supported.": https://smdogroup.github.io/tacs/install.html .
It also needs MPI. Its strength, gradients for hundreds of thicknesses at the cost of about one extra solve, is partly
in the program already: Kratos has it for shells and solids, CalculiX for solids (6.2).

### 5.2 Version and maintainers

- Last release: 3.12.3, 2026-08-10: https://github.com/smdogroup/tacs/releases/tag/v3.12.3
- Last commit on `master`: 2026-12-21:
  https://github.com/smdogroup/tacs/commit/7258e314a891a4ed3247642d871a9ac4915e860a
- Maintainers: "the Structural and Multidisciplinary Design Optimization group at Georgia Tech and by the
  Multidisciplinary Design Optimization Lab at the University of Michigan":
  https://smdogroup.github.io/tacs/index.html

### 5.3 Licence

- Apache-2.0, no exceptions found: https://raw.githubusercontent.com/smdogroup/tacs/master/LICENSE.txt
- Its Linux package uses OpenBLAS, LAPACK, METIS 5.1.0, mpi4py and MPICH or Open MPI, NumPy, SciPy, Numba and
  pyNastran: https://api.anaconda.org/package/smdogroup/tacs . No MKL, ParMETIS, SCOTCH, Triangle, TetGen or UMFPACK
  in that list.
- No limit on commercial use or on publishing benchmarks in the licence text.
- **Result: the licence would allow it inside a GPL-3.0 program** (Apache statement in 3.3). By the house rule it
  would be an optional download. There is nothing to ship for Windows.

### 5.4 Windows

- **No binary.** The project's conda channel has Linux and macOS only, for example
  `linux-64/tacs-3.12.3-py312_real_h1f06ec4_100.conda`, 3,606,587 bytes (page in 5.3). It is not on conda-forge.
- **Trap:** the PyPI package `tacs` 0.0.1 is another project: https://pypi.org/pypi/tacs/json
- The project's advice for Windows users is a virtual machine, WSL or Docker (page in 5.1). Issue
  https://github.com/smdogroup/tacs/issues/178 says the same.
- **Own build:** needs an MPI C++ compiler, BLAS, LAPACK, METIS 5.1.0, Cython and mpi4py. The build files know only
  Linux and macOS: `setup.py` asks the command `mpicxx -show`, and the settings to copy are given "For linux systems"
  and "For MAC OS X": https://raw.githubusercontent.com/smdogroup/tacs/master/setup.py ,
  https://raw.githubusercontent.com/smdogroup/tacs/master/Makefile.in.info . I found nobody who did it on Windows;
  that nobody has is NOT CONFIRMED.
- Python 3.11 or newer. It wants one fixed state of pyNastran from a Git address instead of the released package
  (`setup.py`).
- Processors only, no graphics card use found.

### 5.5 Size (Linux)

- Package 3.6 MB (real numbers) or 6.4 MB (complex numbers).
- With what it needs about 100 MB of downloads (my sum of the newest conda-forge files, for example
  https://api.anaconda.org/package/conda-forge/numba : numba and llvmlite 47.0 MB, SciPy 17.9, MPICH 10.1, NumPy 10.0,
  OpenBLAS 6.9, METIS 4.0, mpi4py 0.9 MB). Python, pyNastran and the size after unpacking are not in this sum: NOT
  CONFIRMED.

### 5.6 Running without a window

- **Interface:** Python (pyTACS, or MPhys with OpenMDAO) or C++. No command line program found.
- **Input:** NASTRAN BDF files, read by pyNastran: https://smdogroup.github.io/tacs/pytacs/pytacs_module.html . No
  gmsh, MED, CGNS or Exodus reader is described. Our gmsh meshes would need a BDF writer.
- **Results:** Python values, or `.f5` files that `f5tovtk` converts to VTK.
- **Progress, stopping, exit codes:** those of the Python process; nothing special described.

### 5.7 What it would add here

- A fourth shell solver (today CalculiX, Kratos, Elmer) with adjoint gradients, and buckling and frequency gradients.
- With 1 to 6 parameters gradients can come from extra solves, so **it adds little for the design study.** It would
  pay off for sizing many plate fields, which no plan row asks for.

### 5.8 Second solver or exact solution for every output

| Output | Second source |
|---|---|
| Shell displacement, stress, frequency | CalculiX, Kratos, Elmer |
| Thickness gradients | Kratos adjoint; differences of CalculiX and Elmer solves; exact values in T2 |
| Shape gradients of solids | Kratos adjoint and CalculiX `*SENSITIVITY`; exact value in T3 |
| Thicknesses of a sized beam | closed form in T1 |

### 5.9 Benchmarks (complete data, limits fixed now; for the alternative in 6.2)

**T1. Beam of least mass at a given stress (sizing).**
- Cantilever, length 1 m, width 0.05 m, E = 70 GPa, Poisson's ratio 0, density 2500 kg/m^3, yield stress 350 MPa, 1 kN
  at the tip, 100 equal elements, each thickness from 0.001 to 0.1 m. Minimise the mass with the stress at most the
  yield stress.
- Closed form in the source, typed from its formula: `t(x) = sqrt(6 V (L - x) / (w sigma_y))`, so 18.516 mm at the
  wall. Its own result: 1.5534716448382722 kg:
  https://smdogroup.github.io/tacs/examples/Example-Beam_Optimization.html
- Reference (my calc): 1.54303 kg for a smooth beam; **1.55413 kg** when each element is sized for its end nearer the
  wall.
- Limits: mass within 1 % of 1.55413 kg, thickness within 2 % except in the last 5 elements. Reason: sizing for the
  middle of the element instead of its end changes the mass by 0.7 %.

**T2. Square plate: how results change with the thickness (shell).**
- 1 x 1 m, thickness 10 mm, simply supported, E = 210 GPa, Poisson's ratio 0.3, density 7850 kg/m^3, pressure 1000 Pa.
- Exact for a thin plate (my calc: Navier series): deflection 0.211242 mm, first frequency 49.1715 Hz, compliance
  (pressure x deflection, summed over the plate) 0.0885306 J, buckling load along one direction 759,200 N/m.
- Derivatives (powers -3, 1, -3, 3 of the thickness): **-0.0633727 mm per mm, 4.91715 Hz per mm, -0.0265592 J per mm,
  +227,760 N/m per mm.**
- Mesh: 40 x 40 squares (cut in two for triangles), then 80 x 80; the change must be below 0.5 %.
- Limits: values and derivatives within 1 %. Reason: 0.05 % shear at this thickness, 0.3 % for difference steps with
  shell noise, 0.5 % for the mesh (my calc).

**T3. Solid cantilever: how stiffness changes with the height (shape).**
- 100 x 10 x 10 mm, E = 210 GPa, Poisson's ratio 0, one end fixed, 100 N on the other end face.
- Exact (my calc): compliance (force x deflection) 19.0476 N mm from bending and 0.1143 N mm from shear (factor 5/6).
  For the whole top face moving outwards: `dC/dh = -3 x 19.0476 / 10 - 0.1143 / 10` = **-5.7257 N mm per mm.**
- Mesh: quadratic tetrahedra, 2 mm, then 1 mm. For CalculiX the values of all top nodes are added up.
- Limits: 3 %. Reason: the edges at the fixed end disturb a shape gradient more than a thickness gradient; 3 % is what
  `tests/check_sweep.py` W3 allows for the same power law.

### 5.10 Smallest useful first version

None for TACS. The first version of the alternative is in 6.2.

### 5.11 Risks and traps

- **Open issues about gradients:**
  - buckling with nonlinear elements: "the thickness gradient is off by 0.5% and the node gradient by 9%":
    https://github.com/smdogroup/tacs/issues/519
  - displacement (KSDisplacement) of shells in transient problems: "the thickness gradient is -0.64 when it should be
    -0.0003": https://github.com/smdogroup/tacs/issues/515
  - the quaternion shell's matrix: "the largest relative errors are between 10% and 27%"; the effect on gradients is
    not measured there: https://github.com/smdogroup/tacs/issues/516
- **Open issue about loads:** surface tractions on triangles and tetrahedra (since 2024-10-09):
  https://github.com/smdogroup/tacs/issues/334
- Gradients of a maximum stress are gradients of a smoothed maximum (KS function), not of the peak itself.
- **NOT CONFIRMED:** size after unpacking; that nobody has built it on Windows.

---

## 6. What to do first, and what to use instead

**Order proposed:** (1) 6.1, no new tool. (2) "Scatter and risk" (4.10) with SciPy and own code. (3) Dakota or
OpenTURNS as optional download for the second opinion. (4) Thickness gradients (6.2). OpenMDAO as an optimiser only
when two studies are to be optimised together. TACS not at all.

### 6.1 Do this first: optimise a real study with installed parts

- **What:** a third mode "Find the best design" in the design study window.
- **Inputs:** 1 to 6 parameters of `sweep.parameters()` with bounds; one goal (least mass, or least / largest output);
  up to 5 limits on the outputs that the study returns; the leading solver; the largest number of solves (default 60).
- **Outputs:** best design solved by all solvers on two meshes, what ruled, what was not checked, table and chart of
  all solves, CSV.
- **Optimisers:** `optim.py` cannot be used with its present settings: 80 x 300 = 24,000 solves at about 3 s are
  20 hours (my calc). Needed are methods that manage with tens of solves: SciPy COBYQA or COBYLA from 2 or 3 starts,
  and NLopt CCSAQ with difference steps of 2 to 3 %. The margins, the unit box and the rule "keeps every limit" of
  `optim.py` can stay.
- **Refuse:** dimensions of a CAD file (the program cannot change them); the element size; missing bounds;
  whole-number choices; a problem for which no design keeps the limits, with the message that the tab uses.
- **Stress limits:** not in the first version for solids. The window says today "Stress is not offered as a target",
  because the peak at a fixed edge grows with a finer mesh. A rule for it must come first, for example the straight
  part of the stress carried on to the wall, as in `tests/bench_optimise_ref.py`, part K. For shells: refuse when the
  peak grows by more than 5 % on the finer mesh.
- **Parts of the work:** several parameters in `sweep.py` (`apply()` one after the other); the mass as a goal (no
  study returns it, but `core/mesher.py` already reads the exact volume from the CAD kernel, `occ_mass_props()`);
  store of all solves, so that no design is solved twice; the rules of 2.3; window; tests O1 to O4 and D1; row in
  `core/solver_table.py`.
- **Tests:** formulas in seconds; O4 as in 3.10. NOT MEASURED.
- NLopt: LGPL 2.1 or later as a whole (section 7), installed, 2.11.0.

### 6.2 Instead of TACS: gradients from solvers that the program has

- **Kratos 10.4.4** has an adjoint solver for static studies: gradients for thickness, E, bar and beam values and
  shape; goals: mass, strain energy, displacement, stress, reaction, frequency (installed files
  `StructuralMechanicsApplication/structural_mechanics_adjoint_static_solver.py` and the response functions beside
  it).
  - "there are currently only 3D adjoint elements available".
  - It works with `ShellThinElement3D3N` and the 4-node tetrahedron. The program uses
    `ShellThinElementCorotational3D3N` and the 10-node tetrahedron, which are not in the list. So it needs its own
    element choice.
  - The optimisation packages exist for Windows: `kratosoptimizationapplication-10.4.4-cp312-cp312-win_amd64.whl`,
    1,600,042 bytes (https://pypi.org/pypi/KratosOptimizationApplication/json ), and
    `kratosshapeoptimizationapplication-10.4.4-cp312-cp312-win_amd64.whl`, 761,979 bytes
    (https://pypi.org/pypi/KratosShapeOptimizationApplication/json ).
- **CalculiX 2.24:** `*SENSITIVITY` gives gradients of displacement, stress, mass, strain energy and frequency for the
  position of surface nodes. Not for shells: "a sensitivity analysis in CalculiX only works for true 3D-elements (no
  shells, beams, plane stress, etc...)": http://www.dhondt.de/ccx_2.24.pdf , section 6.9.23. For frequencies it gives
  "the sensitivity of the eigenvalues, not of the eigenfrequencies".
- **First version:** "How much does the thickness matter?" in the shell study. Input: one or more plate fields.
  Output: change of deflection, frequency and mass per mm of thickness, from Kratos (adjoint) and from difference
  steps with CalculiX and Elmer. Test T2. Refuse: peak stress at supports.
  - **Parts of the work:** element choice and adjoint input for Kratos; two extra solves per plate field in CalculiX
    and in Elmer (`sweep.py` can already change the thickness); window; test T2.
  - **Tests:** shell solves on 40 x 40 and 80 x 80 squares; time and memory NOT MEASURED.
  - For solids later: test T3 with Kratos and CalculiX.

### 6.3 OpenTURNS: second opinion for uncertainty

- **OpenTURNS 1.28**, 2026-11-19: `openturns-1.28-cp39-abi3-win_amd64.whl`, 72,094,291 bytes, 219.3 MB unpacked,
  Python 3.9 and newer, needs the small packages dill and psutil: https://pypi.org/pypi/openturns/json . LGPL 3:
  https://raw.githubusercontent.com/openturns/openturns/master/COPYING.LESSER
- It has FORM, SORM, importance and subset sampling, Sobol' indices, polynomial chaos and Kriging:
  https://openturns.github.io/openturns/latest/user_manual/user_manual.html
- **Compared with Dakota:** it runs inside Python, so there are no files to exchange and no second process. It is made
  for uncertainty; for optimisation Dakota offers more. The licences of the libraries packed in its wheel (Ipopt,
  MUMPS, HDF5 and others) are NOT CONFIRMED, because the wheel has no texts for them.
- **SALib 1.6.0** (MIT, 0.8 MB, 2026-09-19) for Morris screening: https://pypi.org/pypi/SALib/json
- With Dakota and OpenTURNS both as optional downloads, uncertainty and reliability would have two separate codes
  besides our own.

---

## 7. Findings for the main session (nothing was changed)

1. **OpenMDAO 3.45.2 and NLopt 2.11.0 are in requirements.txt and in the installer** (`packaging/build_allinone.ps1`
   copies all Python packages), but no program code imports them. Both should stay if these proposals are followed:
   OpenMDAO for OpenAeroStruct (3.1), NLopt for 6.1 and for the check of the topology optimiser
   (docs/research_topology.md). Otherwise taking them out saves 44 MB for OpenMDAO.
2. **THIRD_PARTY_NOTICES.md lists nlopt as "MIT". That is not the whole licence.** The licence file in the installed
   package says: "the compiled NLopt library is governed by the terms of the LGPL" (version 2.1 or later). It still
   fits GPL-3.0. The notice comes from the package's own metadata, so `packaging/third_party_notices.py` would need an
   exception for it.
3. **docs/DESIGN.md names OpenMDAO as the leading tool for optimisation.** The code uses SciPy and pymoo.
4. **`core/solver_table.py` has no row for the optimisation study** (search for "optimis").
5. **Kratos has a licence condition on advertising:** "All advertising materials mentioning features or use of this
   software must display the following acknowledgement: This product includes Kratos Multi-Physics technology.":
   https://raw.githubusercontent.com/KratosMultiphysics/Kratos/master/kratos/license.txt . The old BSD licence has the
   same clause, and two secondary sources call that clause GPL-incompatible: "the advertising clause is incompatible
   with the GPL, which does not allow the addition of restrictions beyond those it already imposes"
   (https://en.wikipedia.org/wiki/BSD_licenses ), and "Free but GPL-incompatible" (Fedora, on a licence that is
   "derived from the Original BSD (with advertising clause)": https://fedoraproject.org/wiki/Licensing:BSD ). The GNU
   project's own page could not be reached, so this is NOT CONFIRMED at the source. Kratos runs here as a process of
   its own; whether that is enough is a legal question. **The owner should settle it once for all Kratos parts,**
   because the program ships them today.

---

## 8. Sources that could not be read

- www.gnu.org: no connection in four tries. The Apache page was used for Apache-2.0, two secondary sources for the
  Kratos clause.
- Intel's licence page on intel.com: refuses automated reading (403). The text was read in Intel's own package on
  PyPI.
- raw.githubusercontent.com: answers "503" now and then. A second or third try helped every time.
- anaconda.org has no conda-forge page for TACS or pyNastran (404).
- Not run and therefore not known: every run time, memory need and result on this program's own meshes.
