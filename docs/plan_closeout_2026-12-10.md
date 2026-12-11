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
| B15 | DONE 2026-12-11 - curved fronts: Crack panel "Half model - penny-shaped or elliptical crack given by its size" (pick the crack-plane faces, centre, semi-axes; the mesher cuts the plane along the exact ellipse, core/mesher.py crack_cut kind "ellipse"); K_I graph along the front with Irwin's exact curve (results panel, report); J-integral: smooth advance direction along curved fronts (end stations on symmetry planes now valid) and a graded front mesh (fracture.refine_balls: K was 1.2 % / 2.8 % low on the penny / ellipse without it). bench_crack_curved_front ALL PASS on scikit-fem + CalculiX: penny K_I at all 10 stations -0.28..-0.37 % of (2/pi) s sqrt(pi a), ellipse a/c 0.5 at all 12 stations +0.02..-0.45 % of Irwin, solvers within 0.006 %, both VERIFIED. FEniCSx (direct LU, ~8 GB on these meshes) on a lighter penny mesh: -0.37..-0.72 % (scikit-fem there -0.39..-0.73 %); Kratos not run on these cases - stopped twice when the shared PC fell below 1 GB free. gui_smoke_crack_embedded ALL PASS: panel (model switch, read-out, front drawn while typing, 6 refusals), tree, preflight, run VERIFIED on scikit-fem + CalculiX (ellipse 10 x 5 mm: K_I within 0.47 % of Irwin at all 12 stations), K_I graph with the exact curve, Results text, report with the graph, a penny with 2 growth steps VERIFIED (K_I at 7 mm 9.4565 vs formula 9.4407). Mixed mode along a curved front (inclined penny crack at 45 deg, full model, mesher crack_surface "disks"): the plain interaction integral is path dependent on a curved front (K_II 6-25 % low, growing with the ring) - mixed.interaction_curved takes two rings to zero size; bench_crack_mixed_curved ALL PASS on scikit-fem + CalculiX: K_I / K_II / K_III at 7 stations (45-135 deg) within 2.13 % of the exact solution, crack-face jump within 6.4 %, solvers within 0.06 % (module + benchmark; no panel input for it). See README "Added 2026-12-11". |
| B20 | Elmer OpenMP measured (163 k unknowns): 1 thread 175 s, 2 202 s, 4 214 s - more threads are slower (UMFPack direct solve), answers identical; default stays 1 thread. **GPU: DONE** - Mitsuba variant cuda_ad_rgb (RTX 4070 Laptop, driver 621.47; no CUDA toolkit needed): the target meter rewritten in Dr.Jit array form (OrthoMeterJIT, compiled into the card's kernel); illum_mitsuba.run(device='auto') uses the card when a child-process check runs a kernel on it (gpu_available, cached; SOLVERSTUDIO_NO_GPU=1 switches it off), else the CPU workers as before. bench_illumination --mitsuba=gpu: L1-L9 ALL PASS, every verdict VERIFIED, same exact answers. Speed, 4 M paths: matte room 51.0 s (8 CPU processes) -> 3.3 s (15x); point over floor 4.4 -> 5.1 s (~3 s start-up); 40 M paths 11.0 -> 3.3 s. Noise per path identical (per-cell relative SE 5.21-5.26 % both, 3 seeds each); no bias at 40 M paths: 166.681 +- 0.063 / 166.650 +- 0.054 lm vs exact 166.667. GUI: the Mitsuba check runs as many rays as SolverStudio's own tracer on the card (a quarter on the processor). run_all: new case 'Illumination ... graphics card' (prints SKIPPED: without a card - run_all now shows SKIPPED instead of PASS). LIGGGHTS / Yade: measuring |
