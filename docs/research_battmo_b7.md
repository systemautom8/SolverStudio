# Research: battery second solver - BattMo.jl next to PyBaMM (close-out B7, 2026-12-14)

Plan row B7: "BattMo (SINTEF; PyBattMo / BattMo.jl) vs PyBaMM DFN, same parameter set (Chen 2020 LG M50), capacity
and voltage curve". Earlier research (2026-12-10) is in `research_closeout_flow_fracture_battery.md` section 5; this
file has what the implementation relies on. Every quote below was read from the URL given on 2026-12-14 (raw files
from GitHub at the tag named; nothing from archives).

## 1. Route: BattMo.jl directly, in a Julia child process (not PyBattMo / juliacall)

**BattMo.jl** (https://github.com/BattMoTeam/BattMo.jl, README):
> "This package is registered in the General Julia registry. To add it to your Julia environment, open Julia and run
> `using Pkg; Pkg.add("BattMo")`"

Registered versions (https://raw.githubusercontent.com/JuliaRegistries/General/master/B/BattMo/Versions.toml): the
latest is `["0.2.10"] git-tree-sha1 = "0d3d48782fcfc195565f02148b4fa5ec4740f033"`. Its `Project.toml` (tag v0.2.10,
https://codeload.github.com/BattMoTeam/BattMo.jl/tar.gz/refs/tags/v0.2.10): `version = "0.2.10"`, `Jutul = "0.5.9"`,
`julia = "1.9"` (compat; the `main` branch has moved on to `Jutul = "0.5.11"` under the same version number), licence
file "MIT License / Copyright (c) 2023 SINTEF AS". Its CI tests `version: - "1"` (the current Julia release) on
`ubuntu-latest` (`.github/workflows/CI.yml`).

**PyBattMo** (https://github.com/BattMoTeam/PyBattMo): README "PyBattMo is a Python wrapper around the Julia-based
BattMo.jl", installed with `pip install battmo` (PyPI 0.2.3, 2025-11-14, `requires_dist: ['juliacall>=0.9',
'numpy<3.0.0,>=1.13.0', 'juliapkg>=0.1', 'pandas>=2.3']`). Its `battmo/juliapkg.json` (main branch) pins:
> `"julia": "1.11"`, `"BattMo": {... "version": "0.2.4"}`, `"Jutul": {... "version": "0.4.6"}`,
> `"GLMakie": {... "version": "0.11.11"}`

Why not PyBattMo: it pins BattMo 0.2.4 (BattMo.jl's PyBaMM acceptance test, section 5, arrived later) and GLMakie (an
OpenGL plotting stack the study does not need, a long precompile), and juliacall loads Julia into the calling Python
process - here the GUI process (Qt, VTK, CasADi): a Julia crash or hang would take the program with it, the memory
stays until the program ends, and Stop could not end it. Its README itself warns about the first-call compile time:
> "Important tip: run the examples within a notebook ... Julia compiles the functions and objects that you use when
> you first run a code."

Chosen: the official portable Julia + BattMo.jl 0.2.10 from the General registry, every package pinned by a
`Manifest.toml` committed with the program (`solverstudio/modules/systems/battmo/`), run as a child process
(`battmo_run.jl job.json out.json`) - the pattern of the solver pack's other codes (core/native.run_job): Stop and the
watchdog reach it (core/runctl), the program never loads Julia.

## 2. Julia without administrator rights, and where it goes

Julia's own release list, https://julialang-s3.julialang.org/bin/versions.json (read 2026-12-14), latest stable
1.13.5, Windows x86_64 entries:
> `1.13.5 archive zip 294630535 2025399ece080ccf36ed28d0a1efc2a16b1744349d295a278d7baf0583a1cccd
> https://julialang-s3.julialang.org/bin/winnt/x64/1.13/julia-1.13.5-win64.zip`
> (the installer is `julia-1.13.5-win64.exe`, 170799744 bytes)

The archive ("kind": "archive") is a plain zip: unpacked, `julia\bin\julia.exe` runs as is - no installer, no
registry, no administrator. core/packbuild.get_julia downloads it, checks the SHA-256 above, unpacks it into the pack
and deletes the zip. Measured here: 1,096 MB in 5,377 files unpacked.

Package depot inside the pack, never the user's `~\.julia` - Julia 1.13.5 manual,
https://raw.githubusercontent.com/JuliaLang/julia/v1.13.5/doc/src/manual/environment-variables.md:
> "empty entries in JULIA_DEPOT_PATH have special behavior: - At the end, it is expanded to the default value of
> `DEPOT_PATH`, *excluding* the user depot. ... This allows easy overriding of the user depot, while still retaining
> access to resources that are bundled with Julia, like cache files, artifacts, etc."
> "On Windows, path elements are separated by the `;` character"

So `JULIA_DEPOT_PATH=<pack>\battmo\depot;` (battmo_jl.julia_env). Also from that page: `JULIA_PKG_OFFLINE` "If set to
`true`, this will enable offline mode" (set for every study run: no network at run time) and
`JULIA_NUM_PRECOMPILE_TASKS` "The number of parallel tasks to use when precompiling packages" (the builder uses 2 by
default, SOLVERSTUDIO_JULIA_PRECOMPILE_TASKS; 1 here on the shared PC).

Sizes measured on this PC (2026-12-14): Julia archive 294.6 MB download, 1,096 MB unpacked; `Pkg.instantiate` of
BattMo 0.2.10 downloaded 161 packages and artifacts: depot 789 MB (artifacts 659 MB - Jutul's KernelAbstractions
brings a CPU OpenCL stack, pocl 60 MB and SPIR-V tools 53 MB compressed; packages 119 MB; registry 12 MB). Compiled
images: see the B7 status row. All of it lives in the solver pack (`julia\`, `battmo\`), not in the all-in-one exe
(the exe holds only the 73 kB Julia project and driver).

**Found while installing - BattMo 0.2.10 does not load with the newest Jutul, so Jutul is pinned to 0.5.9.** The
first resolution took Jutul 0.5.12 (allowed by BattMo's registered compat) and BattMo failed to precompile:
> `ERROR: LoadError: UndefVarError: `Polyester` not defined in `Jutul`` ... `in expression starting at
> ...\BattMo\vNQYB\src\solver\particle_schur.jl:246`
BattMo v0.2.10 `src/solver/particle_schur.jl` line 257: `Jutul.Polyester.@batch for i in eachindex(remainder)`; its
`Project.toml` at the tag: `Jutul = "0.5.9"`; the registry's compat for it
(https://raw.githubusercontent.com/JuliaRegistries/General/master/B/BattMo/Compat.toml): `["0.2.10 - 0"]` ...
`Jutul = "0.5.9 - 0.5"`. Jutul's registered dependencies
(https://raw.githubusercontent.com/JuliaRegistries/General/master/J/Jutul/Deps.toml): `["0 - 0.5.9"]` `Polyester =
"f517fe37-dbe3-4b94-8317-1923a5111588"` - from 0.5.10 on Jutul uses `ThreadTeams` instead (its Project.toml at v0.5.10:
`ThreadTeams = "100744f9-5cbb-42a9-938e-f15a20f71997"`, no Polyester). So only Jutul 0.5.9 works with BattMo 0.2.10;
SolverStudio's Julia project lists Jutul with `Jutul = "=0.5.9"` (an upstream compat bound that is too wide - worth
reporting to the BattMo team). With it the environment has 197 packages (Polyester 0.7.19 and its helpers added).

## 3. Does BattMo ship the Chen 2020 set? Yes

`src/input/defaults/cell_parameters/chen_2020.json` (BattMo.jl v0.2.10):
> "Title": "Chen2020", "Source": "https://doi.org/10.1149/1945-7111/ab9050", "Description": "Parameter set of a
> cylindrical 21700 commercial cell (LGM50), for an electrochemical pseudo-two-dimensional (P2D) model, after
> calibration. SEI parameters are from Bolay2022 ..."
> "Name": "LG INR 21700 M50", ... "ElectrodeGeometricSurfaceArea": 0.1027, "NominalVoltage": 3.71, "NominalCapacity": 4.8

Default model settings `src/input/defaults/model_settings/p2d.json`:
> "Description": "Default model settings for a P2D simulation including a current ramp up, excluding current
> collectors and SEI effects." "ModelFramework": "P2D", "TransportInSolid": "FullDiffusion", ... "RampUp": "Sinusoidal"

and `src/input/meta_data/model_settings.jl` on the ramp: "Remove "RampUp" from ModelSettings to disable ramping."

## 4. Same parameter set: every value both codes use

PyBaMM's set: `pybamm/input/parameters/lithium_ion/Chen2020.py` of the installed PyBaMM 26.11.0.1
(https://github.com/pybamm-team/PyBaMM/blob/main/packages/pybamm/src/pybamm/input/parameters/lithium_ion/Chen2020.py).
BattMo's: the chen_2020.json above. The model code read to map them (BattMo.jl v0.2.10 source):
* `src/models/full_battery_models/intercalation_battery.jl`, `compute_effective_electronic_conductivity`:
  `kappaeff = (vf^bg) * kappa` with `bg = coinputparams["Coating"]["BruggemanCoefficient"]` - the solid conductivity
  is reduced by (volume fraction)^1.5. PyBaMM's Chen2020 has `"Negative electrode Bruggeman coefficient (electrode)":
  0` and `"Positive electrode Bruggeman coefficient (electrode)": 0` - no reduction.
* `compute_volume_fraction`: `volumeFraction = sumSpecificVolumes * effectiveDensity` (mass fraction / density
  summed); `setup_volume_fractions!`: electrolyte fraction `1 - vf` in the electrodes.
* `src/models/battery_cross_terms.jl`: `j0 = R0 * regularized_sqrt(c_e * (cmax - c_a) * c_a, th) * n * F` and
  `val = j0 * (exp(alpha * n * F * eta / (R * T)) - exp(-(1 - alpha) * n * F * eta / (R * T)))`. PyBaMM:
  `m_ref = 6.48e-7  # (A/m2)(m3/mol)**1.5`, `return m_ref * arrhenius * c_e**0.5 * c_s_surf**0.5 * (c_s_max - c_s_surf)
  ** 0.5` (negative; positive `m_ref = 3.42e-6`) -> BattMo's k = m_ref / F.
* `src/utils/physical_constants.jl`: `96485.3329, 8.31446261815324, 3600` (F, R, hour); PyBaMM
  `pybamm.constants.F` = 96485.33212331001, R = 8.31446261815324 (printed from the installed package) - F differs by
  8e-9 (relative), nothing to correct.
* `src/models/elyte.jl`: conductivity and diffusivity `... * VolumeFraction[i]^b` (Bruggeman on the electrolyte),
  `chemCoef = 1.0 / F * (1.0 - t) * ElectronicConductivity * 2.0 * DmuDc` with `dmudc = R * T / c` (thermodynamic
  factor 1, as PyBaMM's `"Thermodynamic factor": 1.0`), mass flux `diffFlux + t / (z * F) * j`.
* `src/models/activematerial.jl`, `setupSolidDiffusionDiscretization`: `dr = rp / N`, cell centres
  `dr * (i - 1 / 2)` - a uniform radial grid of finite volumes, the surface concentration from a half-cell flux
  `hT[N + 1] * D * (c_N - c_surf)` - the same construction as PyBaMM's default particle finite volumes.
* `current_and_voltage_boundary.jl` / `intercalation_battery.jl`: `prm_control[:ImaxDischarge] = (cap / con.hour) *
  DRate` with `cap = computeCellCapacity(multimodel)` - BattMo's C-rate refers to its own capacity.

| Quantity | PyBaMM Chen2020 | BattMo chen_2020.json | Given to BattMo | Note |
|---|---|---|---|---|
| Electrode area | 0.065 x 1.58 = 0.1027 m^2 | 0.1027 | 0.1027 | same |
| Thickness neg / sep / pos | 85.2 / 12 / 75.6 um | 8.52e-5 / 1.2e-5 / 7.56e-5 | same | same |
| Active volume fraction neg | 0.75 | 1695 / 2260 = 0.75 | EffectiveDensity 1695 | same |
| Active volume fraction pos | 0.665 | 3292 / 4950 = 0.66505 | EffectiveDensity 3291.75 (-0.0076 %) | **differs**, fixed |
| Porosity neg / sep / pos | 0.25 / 0.47 / 0.335 | 1 - vf / 0.47 / 1 - vf | same | same |
| Particle radius neg / pos | 5.86 / 5.22 um | same | same | same |
| Surface area per volume neg | 3 x 0.75 / 5.86e-6 = 383,959 1/m | 383959.0 | 383,959.04 | same |
| Surface area per volume pos | 3 x 0.665 / 5.22e-6 = 382,184 1/m | 383959.0 (the negative's value) | 382,183.9 (-0.46 %) | **differs**, fixed |
| Solid diffusivity neg / pos | 3.3e-14 / 4e-15 m^2/s | same | same | same (constant) |
| Max. concentration neg / pos | 33133 / 63104 mol/m^3 | same | same | same |
| Solid conductivity neg (effective) | 215 S/m (Bruggeman 0) | 215 x 0.75^1.5 = 139.6 | 331.01 (x 0.75^1.5 = 215) | **differs**, fixed |
| Solid conductivity pos (effective) | 0.18 S/m (Bruggeman 0) | 0.18 x 0.665^1.5 = 0.0976 | 0.33193 (x 0.665^1.5 = 0.18) | **differs**, fixed |
| Exchange current neg | m_ref 6.48e-7 | k 6.716e-12 (x F = 6.47997e-7) | 6.716047e-12 (+0.0007 %) | rounding, fixed |
| Exchange current pos | m_ref 3.42e-6 | k 3.545e-11 (x F = 3.42041e-6) | 3.544580e-11 (-0.012 %) | rounding, fixed |
| Charge transfer coefficient | 0.5 / 0.5 | 0.5 / 0.5 | same | same |
| OCP neg (graphite-SiOx) | graphite_LGM50_ocp_Chen2020 | the same expression | file | same (checked by evaluation, benchmark P0) |
| OCP pos (NMC811) | nmc_LGM50_ocp_Chen2020 | the same expression | file | same (P0) |
| Electrolyte conductivity / diffusivity | Nyman 2008 fits | the same expressions | file | same (P0) |
| Transference number | 0.2594 | 0.2594 | same | same |
| Bruggeman (electrolyte) neg / sep / pos | 1.5 / 1.5 / 1.5 | 1.5 | 1.5 | same |
| Initial electrolyte concentration | 1000 mol/m^3 | 1000 | same | same |
| Stoichiometry window x0 / x100 | PyBaMM's `get_min_max_stoichiometries` (2.5-4.2 V OCV): 0.026346 / 0.910618 | 0.0279 / 0.9014 (Chen 2020 table) | PyBaMM's | **differs**, fixed |
| Stoichiometry window y100 / y0 | 0.263845 / 0.853975 | 0.27 / 0.9084 | PyBaMM's | **differs**, fixed |
| Current | C-rate x nominal 5.0 A.h | C-rate x its computed capacity (NominalCapacity 4.8 is a label) | the current in amperes; DRate solved so BattMo applies exactly it | **differs**, fixed |
| Temperature | isothermal 298.15 K (= reference: Arrhenius factors 1) | 298.15 K | same | same |
| Current ramp | step | sinusoidal over 10 s | RampUp removed | **differs**, fixed |
| SEI, current collectors, double layer, contact resistance | none (DFN defaults; contact 0) | none (p2d settings) | same | same |
| Grid (x neg / sep / pos, r neg / pos) | var_pts 20 / 20 / 20 and r as given | default 10 / 3 / 10, 10 / 10 | the same as PyBaMM | first run: Chen 2020's 10 per particle (section 6); final: 40 per particle up to 1C, 80 above, in both (sections 9-10) |

Initial state for a study's initial state of charge s: x = x0 + s (x100 - x0), y = y0 - s (y0 - y100) in both
(PyBaMM `get_initial_stoichiometries(0.5)` -> 0.468482, 0.558910 = the linear formula; BattMo
`c = cmax (theta0 + SOC (theta100 - theta0))`). With the window above BattMo starts from PyBaMM's concentrations.
For the comparison with Chen 2020's measurements (section 6) both start from the set's own 100 % SOC (29866 / 17038
mol/m^3, i.e. 0.9014 / 0.27, BattMo's file values) - the paper's initial condition.

## 5. Published BattMo-vs-PyBaMM comparisons

* BattMo (MATLAB), `Examples/Advanced/runChen2020.m` (https://github.com/BattMoTeam/BattMo, main), 5 A discharge of
  Chen 2020:
  > `% Make sure BattMo and PyBaMM match` / `N = 1000;` / `x = linspace(time1(1), t1(end), N);` /
  > `pb = interp1(t1, u1, x);` / `battmo = interp1(time1, E1, x);` / `assert(norm(pb - battmo) / norm(pb) < 1e-3);`
  (relative L2 of the two voltage curves below 0.1 %).
* BattMo.jl v0.2.10, `test/test_bpx_acceptance.jl` (https://github.com/BattMoTeam/BattMo.jl/blob/v0.2.10/test/test_bpx_acceptance.jl),
  "Schmitt 2026: BattMo reproduces PyBaMM", PyBaMM 26.4.4 reference curves of the same BPX parameter file (20 points
  per electrode and particle):
  > `# exponents 1.86 / 4.53 / 1.68. An earlier importer with the uniform exponent agreed`
  > `# with PyBaMM within 1.3 mV at 0.5 A and 4.8 mV at 2 A.`
  > `("uniform", 0.5, "uniform_0p5A", 5.0e-3), ("uniform", 2.0, "uniform_2A", 10.0e-3), ...`
  > `@test result.time[end] ≈ reference.time[end] rtol = 0.02`
  > `@test voltage_rmse(result, reference; t_start = settings["RampUpTime"]) < tolerance`
  and, on how BattMo ends a discharge: "The output ends one time step before the voltage cut-off". (1.03 Ah cell:
  0.5 A ~ C/2, 2 A ~ 2C.)
* No peer-reviewed numeric BattMo-vs-PyBaMM comparison was found (as in the 2026-12-10 research).

## 6. Published Chen 2020 data and the paper's own model-vs-data agreement

Chen et al., J. Electrochem. Soc. 167 080534 (2020), accepted manuscript (CC BY-NC-ND 4.0),
https://wrap.warwick.ac.uk/id/eprint/136795/2/WRAP-development-experimental-techniques-parameterization-multi-scale-lithium-ion-battery-models-Chen-2020.pdf:
> "three different cells were cycled in a chamber set at 25 °C and the terminal voltage was recorded. The cells were
> cycled at C/3 CC-CV charge and various CC discharge rates (C/2, 1C and 1.5C) between 2.5 V and 4.2 V. The charge
> and discharge processes were followed by resting periods of two hours."
> "This model is isothermal, therefore the temperature of the system T is a constant too which we set to 298.15 K."
> "we used PyBaMM v0.2.0 and solved the P2D model using a finite volume scheme. The discretization had 10 points in
> each particle, 20 points in each electrode and 20 points in the separator."
> "100% stoichiometry as our initial condition."
> "Secondly, the maximum concentrations in each electrode are adjusted to match the discharge time"
> "For C/2 and 1.5C the negative electrode diffusion coefficient has been set to 1.3∙10−14 m2s−1 and 6.3∙10−14 m2s−1
> respectively." (Table IX caption; 1C: 3.3∙10−14, PyBaMM's Chen2020 value)
> "For the error, the average between the three cells is compared with the simulation voltage"
> "Looking at the error plots we notice that the peak error is at the end of discharge, however, the main
> contributions to the RMSE are during relaxation."
> Table VIII "Root-mean-squared error and peak error for the output voltage between the P2D simulations and the
> experimental data at different C-rates": RMSE (mV) C/2 46, 1C 41, 1.5C 36; Peak Error (mV) C/2 302, 1C 271, 1.5C 272.

The measurements: Zenodo record 4032561, https://zenodo.org/api/records/4032561 (licence `cc-by-4.0`, DOI
10.5281/zenodo.4032561, "isSupplementTo" 10.1149/1945-7111/ab9050):
> "This dataset is for the validation data in Chen et al. (2020). It contains data for three different LG M50 cells
> undergoing an experiment in which the cells are charged in a constant-current/constant-voltage fashion and discharge
> at a constant current for different C-rates (C/10, C/2, 1C and 1.5C). Apart from the current and voltage, the
> temperatures of the cell surface and the thermal chamber in which they are cycled is recorded too."
Files `LGM50_cell02.csv` (md5 0bbf959cbfc367296ec69d7a74d2f5c1), `LGM50_cell03.csv` (a09cbd8eff0af55dfe9bc8728fa89908),
`LGM50_cell04.csv` (f17615476283d2e15087165697ff9d7c), Maccor exports (columns "Test Time [s]", "Step Time [s]",
"Capacity [Ah]", "Current [A]", "Voltage [V]", "Md", "Temperature Cell [degC]", "Temperature Chamber [degC]"); the
discharges are cycle 2 step 7 (C/10, 0.5 A), cycle 3 step 12 (C/2, 2.5 A), cycle 4 step 17 (1C, 5 A), cycle 5 step 22
(1.5C, 7.5 A), recorded every 30 s (my reading of the files). Measured capacity to 2.5 V (my reading, column
"Capacity [Ah]" at the end of the step): C/2 4.9240 / 4.9238 / 4.9280 Ah, 1C 4.9297 / 4.9347 / 4.9312 Ah (cells 02 /
03 / 04); the cell surface warms from 26.8 °C to 33-35 °C at C/2 and to 42-46 °C at 1C (chamber 26.7 °C). The C/2 and
1C discharges of the three cells are kept in `tests/data/chen2020_lgm50_discharges.csv` (tests/make_chen2020_data.py
extracts them; CC-BY-4.0, attribution in the file header).

## 7. Tolerances, fixed before the first run (2026-12-14, committed before any BattMo result existed)

Solver vs solver (PyBaMM DFN vs BattMo, the same cell, initial state, current, grid; 0.5C and 1C from 100 % SOC to
2.5 V, the study's own code path):
* **T1 capacity to the cut-off: within 1 %.** BattMo.jl's own PyBaMM test allows 2 % on the discharge time (`rtol =
  0.02`) with 300 time steps and output that stops one step before the cut-off (0.33 % from the step alone); here
  BattMo takes ~600 steps and the cut-off time is interpolated (or extended over the last step), so half of it.
* **T2 voltage curve: largest difference at the same discharged capacity, from the first common point to 95 % of the
  shorter discharge, within 10 mV.** BattMo.jl's test holds the RMSE to 5 mV at ~C/2 and 10 mV at ~2C (achieved 1.3
  and 4.8 mV); a largest difference is at least the RMSE, so the 2C figure is taken for both rates. The last 5 % (the
  knee, where a capacity shift inside T1 is a large voltage difference at the same capacity) is scored by T1. The
  MATLAB test's 0.1 % L2 (~3.5 mV) is a curve norm of another code version; it is reported, not used.
* T3 (the study's value table): delivered energy 1 % (as T1), average voltage 0.3 % (~10.8 mV at 3.6 V, as T2).

Each solver against the measurements (mean of the three cells), the paper's own setup (initial state 0.9014 / 0.27,
negative diffusivity 1.3e-14 at C/2 and 3.3e-14 at 1C, isothermal 298.15 K, the same grid):
* **D1 voltage RMSE over the discharge (common time span) within 46 mV at C/2 and 50 mV at 1C.** Derived from Table
  VIII and "the main contributions to the RMSE are during relaxation": if relaxation (7200 s) holds more than half of
  the squared error, the discharge-only RMSE is below RMSE x sqrt(N_total / (2 N_discharge)) = 46 x sqrt(14290 /
  (2 x 7090)) = 46.2 mV at C/2 and 41 x sqrt(10750 / (2 x 3550)) = 50.4 mV at 1C (my calc).
* **D2 largest voltage difference over the discharge within the published peak error: 302 mV at C/2, 271 mV at 1C.**
* **D3 capacity to 2.5 V within 2 % of the measured mean.** The paper gives no capacity error; it tuned the maximum
  concentrations "to match the discharge time" (1C). 2 % is my choice (the three cells lie within 0.1 % of each
  other, but the isothermal model leaves out the cell's warming by 7-8 K at C/2 and 16-19 K at 1C).

## 8. Not used, and why

* PyBattMo / juliacall in the program's process: section 1.
* juliaup (Julia's version manager) as the installer: it installs per user into `%LOCALAPPDATA%\Programs\Julia` and
  the user's `~\.julia` - the solver pack keeps everything in its own folder instead (portable archive).
* BattMo's MATLAB version: needs MATLAB (licensed).

## 9. First run (2026-12-14, the set-up of section 7 unchanged) and what it showed

`tests/bench_battery_battmo.py` at the pre-registered set-up (Chen 2020's grid: 10 cells per particle):
* P0 parameter identity: 32 of 32 values equal to 1e-9, the four functions equal to 1e-12 at 160 points - PASS.
* T1 capacity: 0.5C PyBaMM 5.06949 / BattMo 5.06834 Ah (-0.023 %), 1C 4.99264 / 4.98976 Ah (-0.058 %) - PASS.
* **T2 voltage curve: FAIL** - largest difference 24.864 mV (0.5C) and 48.052 mV (1C), both at 0.004 Ah, i.e. in the
  first seconds; mean -1.66 / -3.57 mV, RMS 2.21 / 4.76 mV. The study's verdict therefore "disagree".
* D1-D3 against the measurements (the paper's own 10-cell grid): all twelve PASS - C/2 RMSE 43.3 / 41.7 mV, peak
  65.5 / 63.7 mV, capacity +0.38 / +0.32 % (PyBaMM / BattMo); 1C 40.4 / 37.8 mV, 66.5 / 64.1 mV, +0.14 / +0.08 %
  (the final grid's numbers are in section 10).

Diagnosis (tests/_out/b7diag, not committed): BattMo's first voltages do not depend on its time step (6.12, 2 and 1 s
give 3.99405, 3.99367, 3.99360 V at 5 s) - BattMo starts ~51 mV below PyBaMM (t = 0.5 s: 4.00207 vs 4.05303 V) and
the gap decays over 60-120 s to 3-5 mV. That is the time for solid diffusion across one particle cell (positive
particle: (0.522 um)^2 / 4e-15 m^2/s = 68 s). The two codes take the particle surface concentration from the cell
next to the surface differently - BattMo through a half-cell flux (`hT[N + 1] * D * (c_N - c_surf)`, section 4: a
jump at t = 0+), PyBaMM by extrapolation from the cell centres (its finite-volume default, printed from the installed
package: `{'extrapolation': {'order': {'gradient': 'quadratic', 'value': 'linear'}, 'use bcs': False}}`). Both are
first-order in the cell size and err on opposite sides at the start. Particle-grid convergence, 1C from 100 % SOC,
largest difference over 0-95 % of the discharge (PyBaMM with 80 cells as the reference):

| Cells per particle | BattMo - PyBaMM | the same after the first 60 s | PyBaMM vs PyBaMM-80 | BattMo vs PyBaMM-80 |
|---|---|---|---|---|
| 10 | -47.694 mV | -9.092 mV | +21.348 mV | -31.032 mV |
| 20 | -22.089 mV | -1.875 mV | +11.086 mV | -11.221 mV |
| 40 | -6.779 mV | -0.971 mV | +4.220 mV | -2.916 mV |

So the codes agree on the model; the 10-cell particle grid's own error (21-31 mV in the first minute) is larger than
the tolerance. Decision: both solvers use more cells per particle (section 10); the tolerances of section 7 are not
changed. (Chen 2020's 10 cells were fine for its purpose - the paper's RMSE is tens of mV - but not for a 10 mV
code-to-code check.)

## 10. Final set-up and results (2026-12-14)

Changes after section 9 (tolerances of section 7 unchanged):
* **Particle grid** in both solvers: 40 cells per particle up to 1C, 80 above (`domains.batt_grid`; electrodes and
  separator 20 cells as before). 2C needed 80: largest difference from the first point -18.4 mV with 40 cells,
  -4.1 mV with 80 (2C, 100 % SOC; from 30 s on -2.1 / -1.8 mV). Both grids are compiled into the pack by the driver's
  precompile workload (the particle grid size is part of BattMo's model type).
* **PyBaMM output** dense at the start: constant current with the cut-off as the model's voltage event
  (`Lower voltage cut-off [V]` = the study's cut-off; PyBaMM's state-of-charge window uses `Open-circuit voltage at 0%
  / 100% SOC [V]` and is unchanged - checked: 0.910618 / 0.263845 either way) and output every 0.25 s in the first
  minute plus 600 points; PyBaMM returns its own adaptive steps too (first points at 0.01-0.04 s). With the former
  6 s output period the linear interpolation across the steep first seconds added ~4.5 mV at 1C (11.27 mV instead of
  the 6.78 mV of a dense comparison).
* PyBaMM runs in a child process (`pybamm_run.py`): its compiled solver held the interpreter lock for 2.37 s and froze
  the window (GUI smoke P4a); now 0.43 s.

`tests/bench_battery_battmo.py` - **ALL PASS** (final run on the committed code, 2026-12-14):

| Check | PyBaMM DFN | BattMo 0.2.10 | Difference | Tolerance |
|---|---|---|---|---|
| P0 parameter identity | - | - | 32 of 32 values equal (1e-9); OCPs, electrolyte conductivity and diffusivity equal at 160 points (1e-12) | 1e-9 / 1e-12 |
| B1 0.5C capacity to 2.5 V | 5.06906 Ah | 5.06926 Ah | +0.004 % | 1 % |
| B1 0.5C voltage curve, largest difference 0-95 % | - | - | 1.626 mV (mean -0.388, RMS 0.408 mV) | 10 mV |
| B1 0.5C energy / average voltage | 18.26616 Wh / 3.60346 V | 18.26461 Wh / 3.60301 V | -0.009 % / -0.012 % | 1 % / 0.3 % |
| B2 1C capacity to 2.5 V | 4.99175 Ah | 4.99165 Ah | -0.002 % | 1 % |
| B2 1C voltage curve, largest difference 0-95 % | - | - | 6.778 mV at the first point (mean -0.790, RMS 0.810 mV) | 10 mV |
| B2 1C energy / average voltage | 17.50328 Wh / 3.50644 V | 17.49893 Wh / 3.50564 V | -0.025 % / -0.023 % | 1 % / 0.3 % |
| B1, B2 study verdict | | | VERIFIED (SPMe reference: 0.5C curve 3.99 mV, 1C 10.46 mV - not counted) | |

Against Chen 2020's measurements (mean of three cells; the paper's set-up except the particle grid, now 40 cells):

| Check | PyBaMM DFN | BattMo | Measured | Tolerance |
|---|---|---|---|---|
| D1 C/2 voltage RMSE over the discharge | 42.9 mV | 42.5 mV | - | 46 mV |
| D1 C/2 largest difference | 64.6 mV (70.8 min) | 64.2 mV (71.8 min) | - | 302 mV (published peak) |
| D1 C/2 capacity to 2.5 V | 4.9430 Ah (+0.36 %) | 4.9428 Ah (+0.36 %) | 4.9240 / 4.9238 / 4.9280, mean 4.9253 Ah | 2 % |
| D2 1C voltage RMSE | 39.6 mV | 38.9 mV | - | 50 mV |
| D2 1C largest difference | 65.9 mV (35.0 min) | 65.2 mV (35.1 min) | - | 271 mV |
| D2 1C capacity to 2.5 V | 4.9380 Ah (+0.12 %) | 4.9378 Ah (+0.12 %) | 4.9297 / 4.9347 / 4.9312, mean 4.9319 Ah | 2 % |

(The two solvers from the paper's initial state: C/2 -0.006 % capacity, curve 1.49 mV; 1C -0.005 %, 6.22 mV.) For
comparison: Chen 2020's own model reached RMSE 46 / 41 mV with relaxation included and a peak error of 302 / 271 mV
at the end of discharge; over the discharge alone both codes here are at 39-43 mV with peaks of 64-66 mV (in the
middle of the discharge - the knee is matched within the capacity check).

Other rates through the study (2026-12-14, 100 % SOC unless said): C/20 VERIFIED (5.14353 / 5.14376 Ah, curve
1.10 mV); 1C from 50 % VERIFIED (2.41528 / 2.41496 Ah, 5.58 mV); 2C VERIFIED (4.78409 / 4.78311 Ah, 4.1 mV); **3C and
5C: BattMo gives no result** - the cell's electrolyte runs empty within minutes and BattMo's Newton solver stops
(3C at 2.6097 V after 1.84 of PyBaMM's 2.33 Ah; 5C cannot take the first step from rest). Allowing 40 instead of 10
time-step cuts changed nothing; BattMo's own 10 s current ramp got further (3C to 2.578 V, 2.3203 Ah; 5C to 2.627 V,
0.4196 Ah of PyBaMM's 0.4227) but still not to the cut-off, and a ramp is not what PyBaMM computes. The study then
says so (BattMo's reason in the banner) and shows PyBaMM's result alone, not cross-checked.

Install (measured in the pack built here): Julia 1,096 MB (5,377 files); `battmo\` 1,237 MB (8,118 files) - compiled
images 464 MB (BattMo 115 MB with its own workload, the driver 70 MB with the 40- and 80-cell workloads, Jutul 15
MB, ...), artifacts 655 MB, packages 106 MB, registry 12 MB; 2.3 GB in all. Downloads: the Julia archive 294.6 MB, the
packages and artifacts (pocl 60 MB and SPIR-V tools 53 MB the largest) - the archive is deleted after unpacking.
Build time on this (busy) PC with one precompile task: instantiate 38 s, precompile ~25 min (BattMo's own workload
peaked at ~3 GB), self-test 18 s; the builder step re-run on a complete pack: 41 s.
Run time of a study run (1C): PyBaMM DFN ~3 s solve + ~5 s child start, BattMo ~14-18 s per Julia process (load
~8 s, solve 6-7 s at 588 steps), SPMe ~5 s: 23-32 s in all on this PC.
**Relocation**: the pack folder renamed (as the GUI's `<pack>.new` -> `<pack>`): the self-test ran from the new place
in 14.5 s and wrote no new compiled file (370 -> 370) - the driver sits in the depot (`depot\dev`), whose sources
Julia records as `@depot` paths (`base/loading.jl`, `replace_depot_path`: `path = replace(path, depot => "@depot";
count=1)`), and Julia checks sources by size and content hash (`any_includes_stale`).
Path lengths: the longest file inside the pack is 164 characters below the pack folder
(`battmo\depot\packages\DifferentiationInterface\...\DifferentiationInterfaceSparseConnectivityTracerExt.jl`); with
the default pack folder `%LOCALAPPDATA%\SolverStudio\native` (48 characters here) that is 212, under Windows' 260.
`--battmo-from` checked: a fresh folder got Julia and the environment copied from the built pack, the self-test passed
and nothing was recompiled (370 compiled files), 85 s in all.
