# Close-out plan (user 2026-12-10: "close all of these out ... finish engineering for all the following")

Rules for every item (unchanged from the start of the project - see README and docs/DESIGN.md):
* a result is VERIFIED only when two independent solvers agree, or one solver matches an exact answer; never show a
  single-solver result as verified (amber banner, "not cross-checked");
* every new capability has a benchmark test in `tests/` (exact answer or a published reference with its numbers
  quoted) and is added to `tests/run_all.py`; GUI changes have a GUI smoke test that opens and applies every
  changed panel;
* every constant comes with a source (verbatim quote + URL in a `docs/research_*.md` file); no archives, no
  user-agent tricks, no licensed standards downloaded;
* the GUI stays simple and consistent with the existing workspaces (SOLIDWORKS-Simulation style).
"Where": **cloud** = needs only pip-installable tools (can be done in a cloud session from the GitHub repo);
**local** = needs the solvers installed on the owner's PC (WSL: OpenFOAM, CalculiX, FEniCSx, LIGGGHTS, Yade, GetDP,
Meep, openEMS, OpenMC, Geant4, DualSPHysics; Windows: SU2, OpenRadioss, Elmer).

## A. Release (tracker 19)
| ID | Item | Done when | Where |
|---|---|---|---|
| A1 | Full test pass of the release copy (`Documents\SolverStudio_release`, frozen 2026-12-10 20:00) | every case PASS or a written reason | local |
| A2 | Commercial comparison table (tracker 4) | README table filled from `bench_commercial.py` results | local |
| A3 | README: merge the 2026-12-10 draft (items 1-27) | README has the section; status table current | local |
| A4 | Rebuild `SolverStudio-AllInOne.exe` from the release copy; `packaging/selftest_bundle.py` ALL PASS; launch | Desktop exe dated after A1 | local |
| A5 | ImpactStudio prescribed velocity drives only the chosen direction | DONE 2026-12-10: `tests/bench_impvel_dir.py` P1-P2 PASS on OpenRadioss | local |
| A6 | GitHub repository (private) | pushed | local |

## B. Engineering
| ID | Item | Done when (benchmark) | Where |
|---|---|---|---|
| B1 | Turbulent compressible gas (wall-resolved k-omega SST, y+ ~ 1) | Mach 2 adiabatic flat plate: wall friction within 10 % of van Driest II on OpenFOAM and SU2; option switched on | local |
| B2 | Viscous-gas wall friction cross-checked | SU2 and OpenFOAM within the friction tolerance on the laminar flat plate (Blasius / compressible similarity) | local |
| B3 | Flow "pipe" example VERIFIED at its default mesh | OpenFOAM and SU2 within 5 % at mesh level 3, without a 10x run time | local |
| B4 | Plasticity + large deflection on a second solver | FEniCSx (own J2 + finite deformation) agrees with CalculiX on a published elasto-plastic large-deflection benchmark | local |
| B5 | Drop / impact with fixtures, loads, contact between parts, erosion on the own explicit solver | each feature against OpenRadioss on a case with an exact or published answer (1-D wave in two bars, fixed-end bar, eroding tensile bar) | local |
| B6 | Combustion second solver | NASA CEA (pip `cea`) equilibrium flame temperature and composition vs Cantera, CH4/H2/C3H8-air sweeps, published CEA/GRI values | cloud |
| B7 | Batteries second solver | BattMo (SINTEF; PyBattMo / BattMo.jl) vs PyBaMM DFN, same parameter set (Chen 2020 LG M50), capacity and voltage curve | cloud |
| B8 | Antennas beyond dipoles | monopole on a ground plane (exact: half the dipole impedance), small loop (exact radiation resistance), 3-element Yagi (published gain): NEC-2 + openEMS/Meep | local |
| B9 | Radiation beyond the gamma slab | neutrons (OpenMC + Geant4), multi-layer slabs, isotropic point source; exact uncollided flux; published transmission data | local |
| B10 | Magnetics on arbitrary 3-D CAD (with air) | magnetised sphere in a uniform field (exact), TEAM problem with published data: GetDP 3-D + FEniCSx 3-D | local |
| B11 | Illumination: curved targets, lamp photometry files (IES LM-63), colour (spectral, dispersion), polarisation | exact answers per feature on both tracers (own + Mitsuba; polarised: Mitsuba polarised variant); plate at 45 deg = 0.9033 with polarisation | cloud + local GUI |
| B12 | Harmonic, random (PSD) and shock (response spectrum) vibration | SDOF and beam closed forms; published forced-vibration benchmark; skfem + Kratos/CalculiX | cloud (skfem, Kratos) + local (CalculiX) |
| B13 | Rotor: speed sweep, bearings, Campbell diagram, critical speeds | Jeffcott rotor exact; published example (ROSS / Friswell) on ROSS + own beam FE with gyroscopics | cloud |
| B14 | Flutter (flow-driven vibration, transient coupling) | Turek-Hron FSI benchmark (published amplitude and frequency) | local |
| B15 | Cracks with curved / twisted fronts | penny crack and elliptical crack (exact K along the front, Irwin) on the solvers that compute K | local |
| B16 | Laminates on ellipsoidal / torispherical domes | thin-shell membrane closed forms; solvers agree | cloud (skfem) + local |
| B17 | Thermal contact resistance between parts | 1-D series resistance exact on skfem, CalculiX (*GAP CONDUCTANCE) and FEniCSx | cloud (skfem) + local |
| B18 | DEM: separate particle-wall friction and restitution | sphere on an incline: slide / roll threshold and acceleration exact on LIGGGHTS and Yade | local |
| B19 | Run several studies at once | Run All runs N studies side by side within a memory budget; results identical to one at a time | local |
| B20 | Performance: Elmer OpenMP, LIGGGHTS / Yade threads, GPU | measured speed-ups, identical answers; Mitsuba on the GPU when an NVIDIA card is present | local |
| B21 | Studies without WSL | Windows-native builds where they exist (OpenFOAM ESI Windows, CalculiX, DualSPHysics) found and used; clean-PC test of the package | local |

Status is kept in the table below as items finish (date, tests, numbers).

## Status
| ID | Status |
|---|---|
| A5 | DONE 2026-12-10 - bench_impvel_dir P1 (axis: 1 card, width 10.000 -> 9.941 mm), P2 (oblique: along d = v t exactly, 0.139 mm across) |
| A1 | running: part 1/2 started 20:01 on the release copy |
| A3 | README merged 2026-12-10 (table marker waits for A2) |
| B18 | DONE 2026-12-10 - bench_dem_wall_friction ALL PASS: wall e 0.8 apex 19.217 / 19.061 mm (19.200); rolling 3.5033 / 3.5029 (3.5036); sliding 4.4802 / 4.4793 (4.4802) m/s^2. Found: Yade's Hertz-Mindlin damping gives e 0.488 for 0.5 (apex -4.9 %), the same with the old one-material deck - engine characteristic, printed as information. GUI: Particles panel 'Walls (the container)'. |
| B6 | DONE 2026-12-10 - NASA CEA 3.3.4 (pip, only package added) as the third combustion solver; bench_combustion_cea ALL PASS: CEA vs Cantera within 0.069 % over 4 fuels x 5 phi, 10 atm, 600 K; study verdict VERIFIED (was 'same package'); flame speed labelled Cantera only. |
| B13 | DONE 2026-12-10 - modules/systems/rotor.py: bearings (isotropic stiffness, 0 = rigid), disk at mid-span or overhung, speed sweep; own FE (4 DOF/node, disk gyroscopic matrix, state-space whirl, orbit direction) + ROSS 3.0 (whirl value 0 = forward - pinned against the exact solution; the other reading swapped every branch); degenerate (non-tilting) pairs split deterministically. bench_rotor_bearings K1-K4 ALL PASS vs the exact massless-shaft quartic / quadratic. GUI: Disk overhang, Bearings stiffness, Speed group, Campbell diagram graph, new output 'First critical speed'. ROSS runs in a child process: importing it held the interpreter lock 2.33 s and froze the GUI (gui_smoke_param rotor P4a: longest pause 2.04 s -> 0.37 s, ALL PASS); combustion GUI ALL PASS (VERIFIED with CEA). |
| B19 | DONE 2026-12-10 - Study > Run All Studies, Two at a Time (main.run_all(parallel=N): N jobs in flight, rows kept by tab order, tabs not switched when side by side). gui_smoke_run_all_parallel ALL PASS: 5 tabs (structural, mechanism, optimisation, illumination, a not-ready rotor) - 2 running at once, 39 s vs 56 s one at a time, identical outcomes and order. Checked: no solver shares a fixed WSL folder between runs (OpenMC appends its pid, SPH uses the study folder, the rest mktemp). |
| B20 | Elmer OpenMP measured (163 k unknowns): 1 thread 175 s, 2 202 s, 4 214 s - more threads are slower (UMFPack direct solve), answers identical; default stays 1 thread. **GPU: DONE** - Mitsuba variant cuda_ad_rgb (RTX 4070 Laptop, driver 621.47; no CUDA toolkit needed): the target meter rewritten in Dr.Jit array form (OrthoMeterJIT, compiled into the card's kernel); illum_mitsuba.run(device='auto') uses the card when a child-process check runs a kernel on it (gpu_available, cached; SOLVERSTUDIO_NO_GPU=1 switches it off), else the CPU workers as before. bench_illumination --mitsuba=gpu: L1-L9 ALL PASS, every verdict VERIFIED, same exact answers. Speed, 4 M paths: matte room 51.0 s (8 CPU processes) -> 3.3 s (15x); point over floor 4.4 -> 5.1 s (~3 s start-up); 40 M paths 11.0 -> 3.3 s. Noise per path identical (per-cell relative SE 5.21-5.26 % both, 3 seeds each); no bias at 40 M paths: 166.681 +- 0.063 / 166.650 +- 0.054 lm vs exact 166.667. GUI: the Mitsuba check runs as many rays as SolverStudio's own tracer on the card (a quarter on the processor). run_all: new case 'Illumination ... graphics card' (prints SKIPPED: without a card - run_all now shows SKIPPED instead of PASS). **DEM: DONE** - tests/perf_dem_threads.py (bead box settle; bed the same within 0.35 % on any core count): Yade OpenMP 1000 beads 11.9 -> 9.5 s on 4 cores (1.26x), 2000 49.5 -> 20.9 s (2.37x), 8000 1186 -> 744 s on 2 (1.60x) -> 309 s on 4 (3.83x); LIGGGHTS MPI 8000 beads 74 s on 1, 120 on 2, 114 on 4 (slower - stays on one core). run_dem.dem_threads: Yade 4 threads from 1000 beads; the run log shows the cores. Elmer: 1 thread (measured above). B20 DONE. |
| B12 | DONE 2026-12-10 (agent, merged b2f8805) - harmonic (frequency sweep, modal damping) and random vibration (force PSD) on scikit-fem, CalculiX (*STEADY STATE DYNAMICS, its own modal sum re-checked to 1e-4) and FEniCSx: H1 NAFEMS 5H peak 42.679 Hz (42.65), 13.34 mm (13.45, -0.82 %), 243.70 MPa (241.9, +0.74 %); H2 exact SDOF (VM86) to 1e-15; H3 NAFEMS 5R/VM19 peak PSD -1.56 %, stress PSD +1.49 %, RMS vs Miles +0.021 %; verdict spread 0.006 %; GUI smoke ALL PASS. Response spectrum (shock): open - see below. |
| B8 | DONE 2026-12-10 - antenna study: dipole / monopole on a ground plane / small loop / Yagi-Uda (published designs). bench_antennas A1-A5 ALL PASS: A1 NEC-2 manual example 1 82.6967 + j46.3023 (manual 82.6979 + j46.3060); A2 monopole NEC-2 vs Meep 0.37 % (resonance), 1.9 % (R), each = half its dipole (image theory) within 0.6-1.6 %, NEC-2 average gain 2.0025; A3 small loop: NEC-2 with a source on every side vs the exact uniform-current R (Nikolova Eq. 12.28) within 0.005 % at 21 frequencies (one solver + exact - domains.run now accepts that when EVERY scored output has an exact value); one feed gap reads 1 + ~12.5 (C/lambda)^2 higher (shown for reference); A4 5-element S&T: NEC-2 9.308 dBi, 9.028 + j28.918 (published NEC-2 run 9.31 dBi, 9.03 + j28.9), own wire MoM 9.337 dBi (0.30 %), VERIFIED; A5 NBS TN 688 3-element: 6.84 / 6.82 dB over a dipole vs measured 7.1 +- 0.5. Second Yagi solver = own Galerkin MoM (modules/antenna/hallen.py: triangle currents, solid-wire kernel, segments 1.6 radii; energy balance 1.001). Tried and dropped (written in the code): Meep ring-current loop (EMF reading ill-conditioned, 100x off), openEMS Yagi (one-cell thin wires act a cell long: dipole resonance 3.5 % low -> no Yagi pattern), Hallen point matching (converged as N^-0.7). GUI: one Antenna item whose values follow the type, Frequency item, pattern / impedance / gain graphs; gui_smoke_antenna_types ALL PASS (loop, monopole, Yagi runs VERIFIED, UI pause <= 0.59 s). |
| B17 | DONE 2026-12-10 - thermal connection "Contact resistance" (m^2 K/W, SOLIDWORKS' distributed thermal resistance) in the Connections panel: scikit-fem adds int h (Ta - Tb)(va - vb) on the split interface (dofs paired by position), CalculiX a tied surface-to-surface pair with *GAP CONDUCTANCE (manual 7.65; a heat-transfer step honours it - checked by hand first: 22.2222 / 77.7778 exact). bench_thermal_contact R1-R3 ALL PASS on both: 40.0000 / 60.0000 degC and 20.00000 W (exact); aluminium on stainless 6.5217 / 13.0435 (exact); ~bonded and ~insulating limits; VERIFIED. gui_smoke_connections N3 PASS. Elmer / FEniCSx / Kratos are excluded for such studies (LIMITS). |
| fixes | 2026-12-10 - found by the B12 agent's abuse run: optics Lens panel crashed (preview before the panel existed) and the optimisation check divided by zero (E shown with 2 decimals, minimum 0.001); fixed; tests/gui_abuse_param.py (parametric panels only) ALL PASS on all 13 types. |
