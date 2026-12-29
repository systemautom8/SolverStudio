"""Full SolverStudio test pass: every benchmark and GUI smoke test, one after the other.

A case passes only if its exit code is 0 AND no output line reports FAIL / NOT VERIFIED / Traceback.
Writes tests/_out/TEST_REPORT.md (verdict, time, the result lines of each case) and prints a summary.
Usage: python tests/run_all.py [name-filter ...] [--from=N] [--part=K/N] [--fresh]
  --part=K/N runs every N-th case starting at the K-th, so N copies can run side by side; each copy merges its cases
  into tests/_out/test_results.json (one writer at a time, see record), and the report lists every case recorded so far.
The long cases run overnight: tests/night.py. It and any other runner of these cases use the same four steps as main:
run_case -> case_entry (the verdict) -> record (test_results.json) -> write_report.
"""
import contextlib
import datetime
import json
import os
import re
import subprocess
import sys
import time

if os.name == "nt":
    import msvcrt
else:
    import fcntl

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
DOCS = os.path.dirname(ROOT)
PY = sys.executable
OUT = os.path.join(HERE, "_out")
STORE = os.path.join(OUT, "test_results.json")          # the last result of every case, whoever ran it
REPORT = os.path.join(OUT, "TEST_REPORT.md")

# (name, script, args, cwd, timeout s)
CASES = [
    ("Source sanity: every file compiles, every module imports", "tests/sanity_sources.py", [], ROOT, 600),
    ("Elmer (Windows) vs theory and the other solvers: loads, supports, frequency, heat (E1-E10)", "tests/bench_elmer.py", [], ROOT, 3600),
    ("Reproducibility: identical meshes on repeated runs", "tests/bench_determinism.py", [], ROOT, 1800),
    ("Structural static/frequency/buckling/thermal", "tests/bench_structural.py", [], ROOT, 3600),
    ("Stress recovery", "tests/bench_stress.py", [], ROOT, 1800),
    ("Nonlinear (plasticity, large deflection)", "tests/bench_nonlinear.py", [], ROOT, 3600),
    ("Plasticity with large deflection (B4): log-strain bar exact, elastic-plastic elastica - CalculiX + FEniCSx",
     "tests/bench_nl_plastic_large.py", [], ROOT, 7200),
    ("GUI: plasticity with large deflection (Nonlinear panel, run to verdict, exact bar, report)",
     "tests/gui_smoke_nl_plastic_large.py", [], ROOT, 3600),
    ("Fatigue", "tests/bench_fatigue.py", [], ROOT, 3600),
    ("Composites (orthotropic)", "tests/bench_composite.py", [], ROOT, 3600),
    ("Electric / electrostatic / magnetic circuit", "tests/bench_electric.py", [], ROOT, 3600),
    ("Acoustic modes", "tests/bench_acoustic.py", [], ROOT, 3600),
    ("Acoustic response", "tests/bench_acoustic_harm.py", [], ROOT, 3600),
    ("RF cavity", "tests/bench_em.py", [], ROOT, 3600),
    ("Optics", "tests/bench_optics.py", [], ROOT, 1800),
    ("Systems (rotor, multibody, optimisation, combustion, battery, magnetics, radiation, antenna)", "tests/bench_systems.py", [], ROOT, 7200),
    ("Contact between parts (stacked blocks, Hertz)", "tests/bench_contact.py", [], ROOT, 7200),
    ("Coupled: thermal->stress, pre-stressed frequency, Joule, flow->structure", "tests/bench_coupled.py", [], ROOT, 3600),
    ("Two-way coupled current + heat + structure (C4): wire rho(T), runaway, Kohlrausch U-shape, E(T)/alpha(T), deformed shape, VM119", "tests/bench_coupled_twoway.py", [], ROOT, 3600),
    ("Vibro-acoustics (C9): bar / piston closing a column, baffled piston (Rayleigh R1 X1, on-axis, power, directivity), pulsating sphere, elastic shell in water, Liao 2021 plate cavity, driven verdict", "tests/bench_vibroacoustics.py", [], ROOT, 3600),
    ("Full-wave electromagnetics on CAD (C7): Mie series, far-field transform, cavities with Q, WR-90 / dielectric / coax S-parameters, Mie scattering", "tests/bench_fullwave.py", [], ROOT, 7200),
    ("Piezoelectric / pyroelectric", "tests/bench_piezo.py", [], ROOT, 3600),
    ("Hexahedral meshes (structured + subdivided), CalculiX vs FEniCSx", "tests/bench_hex.py", [], ROOT, 3600),
    ("Transient thermal (bar heated at both ends vs exact series)", "tests/bench_transient.py", [], ROOT, 3600),
    ("Dynamics over time (step, damped, pulse, harmonic vs beam modal series)", "tests/bench_dynamic.py", [], ROOT,
     3600),
    ("Mesh convergence check (Richardson / GCI formulas, linear and quadratic cantilever)", "tests/bench_convergence.py",
     [], ROOT, 3600),
    ("The verdict: made-up pairs of solvers, honest ones and ones with a wrong place, direction, body or moment",
     "tests/check_verdict.py", [], ROOT, 1800),
    ("Set-ups that cannot be true are refused before a run, results that cannot be true are said", "tests/check_before_run.py",
     [], ROOT, 1800),
    ("The report: every number, input and mark read back", "tests/check_report_numbers.py", [], ROOT, 1800),
    ("Design study: parameters, impossible values, stress, search, rows, mesh requests, window", "tests/check_design_study.py",
     [], ROOT, 1800),
    ("Pressure of a Flow study on a structure: densities, gases, gaps, the flow's own verdict", "tests/check_flow_pressure.py",
     [], ROOT, 1800),
    ("DEM particle contacts", "tests/bench_dem.py", [], ROOT, 3600),
    ("DEM walls, bed, silo", "tests/bench_dem_wall.py", [], ROOT, 7200),
    ("Impact: bar vs theory and OpenRadioss", "tests/bench_impact.py", [], ROOT, 3600),
    ("Impact: plastic drop OpenRadioss vs check", "tests/bench_impact.py", ["drop"], ROOT, 3600),
    ("SPH dam break", "tests/bench_sph.py", [], ROOT, 7200),
    ("3-D free surface on CAD (DualSPHysics GPU + SPlisHSPlasH): F1 floating box vs Archimedes, F2 wave paddle vs "
     "Biesel (two spacings, extrapolated), F3 graphics card vs processor, F4 dam break vs Martin & Moyce",
     "tests/bench_sph3d.py", [], ROOT, 86400),
    ("3-D free surface: study rules, verdict rules, graphics-card fallback", "tests/check_sph3d.py", [], ROOT, 900),
    ("Shells and beams (P1) on CalculiX, Kratos and Elmer vs exact / published answers: plates (deflection, face "
     "stress, frequencies, buckling), Scordelis-Lo roof, pinched hemisphere, tension + bending faces, beams (both "
     "section axes, frequencies, Euler)", "tests/bench_shells.py", [], ROOT, 1800),
    ("Shells from CAD faces: strip vs beam theory (pressure on either side, end force), bent L-bracket vs the solid "
     "model (deflection, two frequencies)", "tests/bench_shells_cad.py", [], ROOT, 3600),
    ("Shell study through the structural framework: issues, solvers, display mesh, VERIFIED static / frequency / "
     "buckling", "tests/check_shells_study.py", [], ROOT, 1800),
    ("Beams from the solid members of a CAD frame: L-frame vs Euler-Bernoulli (rectangle recognised, J exact), pipe "
     "portal vs the exact stiffness solution, open angle (principal I, deflection along a principal axis)",
     "tests/bench_frames.py", [], ROOT, 1800),
    ("Frame study through the framework: static VERIFIED with the beam stress at the root, frequency, Euler buckling",
     "tests/check_frames_study.py", [], ROOT, 1800),
    ("Frames (code review 2026-12-24): one node where three members meet, pressure on a round bar nets zero, loads by "
     "tributary length within the face, mitred members accepted, a pad face loads only its part",
     "tests/check_review_1224_frames.py", [], ROOT, 900),
    ("Design studies (P2): sweeps of force, E, a box dimension and shell thickness against exact scaling laws, the "
     "search for a target deflection, CSV and failed rows", "tests/check_sweep.py", [], ROOT, 3600),
    ("GUI: Design Study - menus, parameter list, force sweep VERIFIED with chart and CSV, find a thickness, refused "
     "with issues", "tests/gui_smoke_sweep.py", [], ROOT, 3600),
    ("CAD file changes (P3): faces matched by fingerprint - same file, longer plate with a hole, a face cut away "
     "(NOT FOUND), per-body materials follow their bodies", "tests/check_cadmap.py", [], ROOT, 900),
    ("GUI: Replace CAD File - picks carried over and VERIFIED, a lost load face refuses the run, a file changed while "
     "closed is remapped on opening", "tests/gui_smoke_cadmap.py", [], ROOT, 1800),
    ("GUI: study files - Save / Open / Save As / Recent, Save-Discard-Cancel on close, a moved folder keeps its CAD, a "
     "missing CAD located, shell and parametric round trips, bad and newer files refused", "tests/gui_smoke_projects.py",
     [], ROOT, 1200),
    ("GUI: shell study - Shell Faces panel and Measure, static / frequency / buckling runs VERIFIED, results fields, "
     "refused without faces; a frame of two bars VERIFIED with its beam stress", "tests/gui_smoke_shell.py", [], ROOT,
     3600),
    ("Flow: SU2 sphere Re 100", "tests/bench_su2.py", [], ROOT, 7200),
    ("Flow: SU2 pipe (0.4 mm)", "tests/bench_su2.py", ["pipe"], ROOT, 7200),
    ("ImpactStudio verification (OpenRadioss)", os.path.join(DOCS, "ImpactStudio", "tests", "verify_all.py"), [],
     os.path.join(DOCS, "ImpactStudio"), 7200),
    # Flow solves with OpenFOAM v2412: the Windows build of the solver pack (meshing too) when it is installed, else
    # v2412 in WSL on a mesh made by OpenFOAM 13; the old stand-alone FlowStudio suite, which
    # solves with OpenFOAM 13 and fails the sphere case by +14 %, is no longer part of this run.
    ("Flow: pipe, Hagen-Poiseuille (OpenFOAM v2412)", "tests/verify_flow_pipe.py", [], ROOT, 3600),
    ("Flow: power-law pipe (OpenFOAM v2412)", "tests/verify_flow_powerlaw.py", [], ROOT, 3600),
    ("Flow: sphere drag Re 100 (OpenFOAM v2412)", "tests/verify_flow_sphere.py", [], ROOT, 3600),
    ("Flow: lid-driven cavity Re 100 vs Ghia (OpenFOAM v2412)", "tests/bench_flow_cavity.py", [], ROOT, 3600),
    ("Flow: turbulent pipe Re 50,000, four turbulence models vs Petukhov", "tests/verify_flow_turbpipe.py", [], ROOT,
     7200),
    ("Gas flow: Mach 2 ramp vs oblique-shock theory (OpenFOAM v2412 + SU2)", "tests/verify_flow_wedge.py", [], ROOT,
     3600),
    # time limits of the gas cases: OpenFOAM for Windows runs as one process (C1) - the cone takes 58 min there
    # (17 min with 12 processes in WSL), the viscous plate 3.7 h for OpenFOAM alone (21 min in WSL)
    ("Gas flow: Mach 2 cone vs Taylor-Maccoll (OpenFOAM v2412 + SU2)", "tests/verify_flow_cone.py", [], ROOT, 7200),
    ("Gas flow: Laval nozzle, fully expanded and with a normal shock (OpenFOAM v2412 + SU2)",
     "tests/verify_flow_nozzle.py", [], ROOT, 7200),
    ("GUI: gas flow (supersonic ramp example, panels, plots, cross-check, report)", "tests/gui_smoke_gas.py", [], ROOT,
     3600),
    ("Rubber-like materials (neo-Hookean, Mooney-Rivlin; tension and compression)", "tests/bench_hyper.py", [], ROOT,
     3600),
    ("GUI: rubber-like material (Nonlinear panel, run, plots, report)", "tests/gui_smoke_hyper.py", [], ROOT, 3600),
    ("Composite first failure (Tsai-Wu, maximum stress) vs closed forms", "tests/bench_composite_failure.py", [], ROOT,
     3600),
    ("GUI: composite first failure (strengths, strength ratio, failure-index plot, report)",
     "tests/gui_smoke_composite_failure.py", [], ROOT, 3600),
    ("Adaptive mesh refinement (uniform bar, plate with a hole, all solvers on the adapted mesh)",
     "tests/bench_adapt.py", [], ROOT, 3600),
    ("GUI: adaptive mesh refinement (Mesh panel, run, banner, report)", "tests/gui_smoke_adapt.py", [], ROOT, 3600),
    ("GUI: result tools (section view, min / max markers, probe, CSV)", "tests/gui_smoke_result_tools.py", [], ROOT,
     3600),
    ("GUI: Run All Studies queue (verified, not ready, failed; no pop-ups)", "tests/gui_smoke_run_all.py", [], ROOT,
     3600),
    ("GUI: Run All Studies over Flow, Impact, Granular and Free-surface tabs", "tests/gui_smoke_run_all_other.py", [],
     ROOT, 9000),
    ("Layered laminates vs exact 3-D elasticity (strip bending, frequency), rotation, angle-ply cross-check",
     "tests/bench_laminate.py", [], ROOT, 5400),
    ("GUI: layered laminate (layup box, plies in the mesh, exact solution, failure index, report)",
     "tests/gui_smoke_laminate.py", [], ROOT, 3600),
    ("Fracture mechanics: J-integral and K_I vs handbook (centre crack, edge crack, penny crack)",
     "tests/bench_fracture.py", [], ROOT, 5400),
    ("GUI: fracture mechanics (Crack panel, refused set-ups, K_I, report)", "tests/gui_smoke_fracture.py", [], ROOT,
     3600),
    ("GUI: fatigue with a load history (panel, rainflow, Miner, plots, report)", "tests/gui_smoke_fatigue.py", [], ROOT,
     3600),
    ("GUI: structural static + frequency", "tests/gui_smoke.py", [], ROOT, 3600),
    ("GUI: electric + thermal conductivity", "tests/gui_smoke_electric.py", [], ROOT, 3600),
    ("GUI: acoustic response", "tests/gui_smoke_acoustic_harm.py", [], ROOT, 3600),
    ("GUI: DEM", "tests/gui_smoke_dem.py", [], ROOT, 3600),
    ("GUI: 3-D free surface on CAD (roles, run on both engines, results, Play / Pause, video, restore)",
     "tests/gui_smoke_sph3d.py", [], ROOT, 3600),
    ("GUI: parametric studies - CAD window, property panels, section, run, results (all 10 types)",
     "tests/gui_smoke_param.py", [], ROOT, 6 * 3600),
    ("GUI: contact", "tests/gui_smoke_contact.py", [], ROOT, 3600),
    ("GUI: Apply Material in every study type", "tests/gui_smoke_materials.py", [], ROOT, 3600),
    ("GUI: every New Study entry opens", "tests/gui_smoke_new_study.py", [], ROOT, 3600),
    ("GUI: coupled study chooser and thermal -> stress run", "tests/gui_smoke_coupled.py", [], ROOT, 3600),
    ("GUI: two-way coupled study (panel, run, runaway banner, over time)", "tests/gui_smoke_coupled_twoway.py", [], ROOT, 3600),
    ("GUI: vibro-acoustics (Fluid / Plate panels, plate cavity run, fluid sphere around a radiating block)", "tests/gui_smoke_vibroacoustics.py", [], ROOT, 3600),
    ("GUI: full-wave study (panels, S-parameters, resonances with Q, scattering, Touchstone, restore)", "tests/gui_smoke_fullwave.py", [], ROOT, 3600),
    ("GUI: Export Video and Export Report", "tests/gui_smoke_export.py", [], ROOT, 3600),
    ("GUI: results slider in place, Play Animation in the window, section", "tests/gui_smoke_results_motion.py", [], ROOT, 1800),
    ("GUI: results cache (C2) - a study opened again unchanged shows its last results at once; a change solves again", "tests/gui_smoke_results_cache.py", [], ROOT, 1800),
    ("GUI: Help > Install the Windows solver pack (dry run through run control; the old packaging command)", "tests/gui_smoke_windows_pack.py", [], ROOT, 600),
    ("All-in-one exe starter: unpacks once; removes older unpacked copies only when nothing runs from them (a running "
     "Python, a program working inside); two starts at once unpack once", "tests/check_allinone_stub.py", [], ROOT, 600),
    ("GUI: Connections (bonded / contact) between parts", "tests/gui_smoke_connections.py", [], ROOT, 3600),
    ("GUI: piezoelectric actuator and pyroelectric sensor", "tests/gui_smoke_piezo.py", [], ROOT, 3600),
    ("GUI: hexahedral elements (Mesh panel, plots, exports)", "tests/gui_smoke_hex.py", [], ROOT, 3600),
    ("GUI: transient thermal (panel, time slider, video, report)", "tests/gui_smoke_transient.py", [], ROOT, 3600),
    ("GUI: dynamics over time (panel, time slider, history plot, video, report)", "tests/gui_smoke_dynamic.py", [],
     ROOT, 3600),
    ("GUI: mesh convergence check (button, dialog, report section)", "tests/gui_smoke_convergence.py", [], ROOT, 3600),
    ("GUI: flow (pipe + blood examples on OpenFOAM v2412, plots, probe, report)", "tests/gui_smoke_flow.py", [], ROOT, 3600),
    ("GUI: flow run ended by its iteration limit is marked NOT SETTLED (panel, report, reopened)",
     "tests/gui_smoke_unsettled.py", [], ROOT, 1800),
    ("Fatigue crack growth (Paris law): K_I at every crack length and cycles vs the handbook K integrated",
     "tests/bench_crack_growth.py", [], ROOT, 3600),
    ("Laminates wound on a cylinder vs the exact layered thick-tube solution; angle-ply and frequency cross-check",
     "tests/bench_laminate_tube.py", [], ROOT, 5400),
    ("Viscous gas: Mach 2 laminar flat plate vs the boundary-layer similarity solution (OpenFOAM v2412 + SU2)",
     "tests/verify_flow_plate.py", [], ROOT, 21600),
    ("Two-way fluid-structure coupling: flow through an elastic tube vs the analytic compliant-tube result",
     "tests/bench_fsi.py", [], ROOT, 10800),
    # (2026-12-14: 4859 s - SU2's cross-check on its 0.40 x mesh took 4267 s of it, 1256 s on the old 0.55 x mesh)
    ("GUI: two-way coupling (Flow Pressure panel, iterations, banner, verdict)", "tests/gui_smoke_fsi.py", [], ROOT,
     18000),
    ("Flutter (B14): Turek-Hron FSI benchmark - the evaluation reproduces the authors' FSI2 / FSI3 tables (P0); CSM1 "
     "(flap alone), CFD1 (rigid flap), FSI1 (steady coupled) on FEniCSx (monolithic ALE) and Elmer (partitioned) "
     "against the published values; FSI2 / FSI3 (flutter, hours) are run by name", "tests/bench_flutter.py", [], ROOT,
     5400),
    ("GUI: flutter - New Study, File > Examples, every panel, FSI1 run VERIFIED, a short run over time with the flap "
     "animated, one solver, Stop, Run All, report", "tests/gui_smoke_flutter.py", [], ROOT, 5400),
    ("Support reactions equal the applied load in every solver (loaded face touching a fixed face)",
     "tests/bench_reaction.py", [], ROOT, 3600),
    ("GUI: every panel in every structural study type", "tests/gui_smoke_panels.py", [], ROOT, 3600),
    ("GUI abuse: minimum / maximum / flipped / nonsense input in every panel of every tab - messages, no crash",
     "tests/gui_abuse_panels.py", [], ROOT, 3600),
    ("GUI: section view in set-up and results (structural, drop test, flow, granular)", "tests/gui_smoke_section.py",
     [], ROOT, 1800),
    ("Laminates laid on a sphere vs the exact spherically anisotropic shell; [0/90/0] three-solver cross-check", "tests/bench_laminate_sphere.py", [], ROOT, 5400),
    ("Crack growth along a curved front (penny crack): K_I at every radius, circular front, cycles", "tests/bench_crack_growth_curved.py", [], ROOT, 7200),
    ("Mixed-mode K on an exact crack-tip field (full-model crack mesh, interaction integral, crack-face jump, kink angle)", "tests/check_mixed_exact.py", [], ROOT, 900),
    ("Crack that may turn: inclined centre crack, K_I / K_II vs Tada at 0-60 deg, kink angle (three solvers)", "tests/bench_crack_mixed.py", [], ROOT, 5400),
    ("Crack that turns: 45 deg crack grows, kinks by the MTS angle and straightens into mode I (two solvers)", "tests/bench_crack_path.py", [], ROOT, 5400),
    ("GUI: full-model crack (panel, checks, K at both tips vs formula, growth, report)", "tests/gui_smoke_crack_full.py", [], ROOT, 7200),
    ("GUI: opening, cancelling, discarding and closing studies (no empty or black tab left behind)", "tests/gui_smoke_study_tabs.py", [], ROOT, 900),
    ("GUI: drop test set-up as SOLIDWORKS (no fixtures / loads / floor in the set-up; Result Options; target in the results)",
     "tests/gui_smoke_drop_setup.py", [], ROOT, 900),
    ("GUI: mesh controls as SOLIDWORKS (density slider 2x - 1/2x, Standard / Curvature-based / Blended mesher)",
     "tests/gui_smoke_mesh_controls.py", [], ROOT, 1200),
    ("GUI: study tree by clicks (right-click add / edit / delete / rename, click shows faces) - structural and parametric",
     "tests/gui_smoke_tree.py", [], ROOT, 600),
    ("GUI: Tools > Measure (points, faces, corner snap) and Mass Properties (exact, per-body materials)",
     "tests/gui_smoke_measure_mass.py", [], ROOT, 900),
    ("Different materials per body: exact 1-D answers on every solver (axial, weight, series conduction, axial mode)",
     "tests/bench_multimaterial.py", [], ROOT, 2400),
    ("GUI: a material per body (tree, Apply Material per body / to all, mass, run, stress, refusal)",
     "tests/gui_smoke_body_materials.py", [], ROOT, 1500),
    ("Permanent magnets: closed forms, Magpylib = exact, 3-D FEM within 1 % (cylinder, block, ring), datasheet Br",
     "tests/bench_magnet.py", [], ROOT, 1800),
    ("Turbulent gas (switched off after failing its benchmark): the study must be refused with the reason", "tests/verify_flow_plate_turb.py", [], ROOT, 600),
    ("Impact Actual view: PLA block at 60 m/s breaks (eroded at its failure strain), true scale, material look, "
     "section view", "tests/gui_smoke_actual_view.py", [], ROOT, 1800),
    ("CFD fluid inside the part (negative): exact volumes and lids for 5 parts + Hagen-Poiseuille on the extracted "
     "fluid", "tests/bench_flow_negative.py", ["cfd"], ROOT, 14400),
    ("GUI: flow 'Fluid region: inside the part' - New Study option, tree, see-through part, clear warning",
     "tests/gui_smoke_flow_negative.py", [], ROOT, 900),
    ("Thermal Actual view: 6061 bar 900/20 degC - molten / partly molten / glowing volume vs exact, isotherm zone "
     "edges, glow colours, probe, section with melting lines; ABS softening, plastics do not glow",
     "tests/gui_smoke_thermal_actual.py", [], ROOT, 1500),
    ("Set-up as the commercial tools: fixtures / time / damping per study type, interactions (contact in Static "
     "only), electric property per analysis, acoustic mesh per wavelength, SPL reference", "tests/gui_smoke_audit.py",
     [], ROOT, 900),
    ("Mesher guards: no flat (zero-volume) tets on the NAFEMS LE10 plate, positive quadratic Jacobians",
     "tests/check_mesh_quality.py", [], ROOT, 900),
    ("Commercial reference problems: NAFEMS LE1, LE10, LE11, FV32, T4, Ansys VM25, Fusion column, rigid room, "
     "Abaqus copper rod - on every installed solver", "tests/bench_commercial.py", [], ROOT, 9000),
    ("Melting with latent heat vs the exact Stefan solution (front, temperature) on scikit-fem and FEniCSx",
     "tests/bench_stefan.py", [], ROOT, 3600),
    ("GUI: melting - Transient panel option, run VERIFIED, liquid fraction plot, Actual view of the computed liquid, "
     "refusals", "tests/gui_smoke_melting.py", [], ROOT, 2400),
    ("Manufacturing (C5): casting (two-phase Neumann, mould three-region, interface coefficient, Chvorinov), welding "
     "(moving Goldak source vs exact kernel / Rosenthal, bead-on-plate residual stress), additive (layer activation "
     "exact, element birth stress), thermo-plastic exact bar - scikit-fem / FEniCSx / CalculiX",
     "tests/bench_manufacturing.py", ["C1", "C2", "C3", "C4", "C5", "W1", "W2", "A1", "M1", "A2", "A4", "W3", "W4",
                                      "A3"], ROOT, 7200),
    ("Manufacturing (C5) sheet-forming springback: exact pure-bending reference (S0), elastic - perfectly plastic and "
     "linearly hardening strips bent to 90 degrees and released (S1, S2), a bend below first yield and the study "
     "verdict (S3) - FEniCSx finite-strain J2 and CalculiX *PLASTIC NLGEOM against the exact answer and each other",
     "tests/bench_manufacturing.py", ["S0", "S1", "S2", "S3"], ROOT, 7200),
    ("GUI: manufacturing - Process panel (casting / welding / additive / springback), refusals, runs VERIFIED with "
     "solidification time, residual stress and distortion fields, cooling curves, springback angle and residual-stress "
     "profiles", "tests/gui_smoke_manufacturing.py", [], ROOT, 14400),
    ("GUI: radiation actual views - OpenMC photon tracks in slow motion, computed fluence map vs Geant4 cell by cell, "
     "exact beam fluence", "tests/gui_smoke_radiation_actual.py", [], ROOT, 3600),
    ("Radiation B9: 14.1 MeV neutrons through water / polyethylene / iron / lead vs exp(-Sigma_t x) (ENDF/B-VIII.0; "
     "Geant4 G4NDL library difference measured), slabs of three layers (gamma + neutron), 1 MeV point source: exact "
     "uncollided flux and NUREG/CR-5740 buildup (Geant4 + OpenMC under WSL, or SolverStudio MC for gamma rays "
     "without WSL)", "tests/bench_radiation_b9.py", [], ROOT, 10800),
    ("GUI: radiation B9 - particle and source choices, up to three layers, neutron / gamma / point-source runs VERIFIED, "
     "refusals, views, graphs, exports", "tests/gui_smoke_radiation_b9.py", [], ROOT, 3600),
    ("Johnson-Cook on OpenRadioss vs its exact formulas: failure strain at three stress states (sign of sigma*), rate "
     "term, strength rate term, adiabatic heating", "tests/bench_jc_failure.py", [], ROOT, 3600),
    ("Taylor bar (OFHC copper 190 m/s, Armco iron 197 m/s) vs experiment and published Johnson-Cook simulations",
     "tests/bench_taylor.py", [], ROOT, 7200),
    ("Radio through a wall: Meep and openEMS vs the exact slab solution, ITU-R P.2040 worked example",
     "tests/bench_rf_wall.py", [], ROOT, 2400),
    ("Creep (Norton) on scikit-fem and CalculiX vs NAFEMS R0027 closed forms (bar, thick cylinder)",
     "tests/bench_creep.py", [], ROOT, 5400),
    ("Corrosion over the years vs ISO 9224 Table 3, its worked example and ISO 9223 Table 2",
     "tests/bench_corrosion.py", [], ROOT, 120),
    ("Brittle fracture on OpenRadioss: glass cube breaks at its strength, not in compression; Kalthoff-Winkler angle",
     "tests/bench_brittle.py", [], ROOT, 5400),
    ("GUI: creep study - Creep panel with published laws, run VERIFIED (scikit-fem + CalculiX), hour slider, Actual view",
     "tests/gui_smoke_creep.py", [], ROOT, 2700),
    ("Illumination: SolverStudio light tracer and Mitsuba 3 vs exact answers (inverse square, Lambertian disc, mirror "
     "image, matte room, Fresnel slab 0/45 deg, plano-convex lens, parabolic reflector), determinism, energy balance",
     "tests/bench_illumination.py", [], ROOT, 3600),
    ("GUI: illumination study - example spotlight, every panel, set-up errors, run VERIFIED, three views, graph, "
     "light balance, CSV + glTF, Run All; lamp file + colour + curved target with the colour view",
     "tests/gui_smoke_illumination.py", [], ROOT, 3600),
    ("Impact prescribed velocity drives only the chosen direction (axis and oblique skew frame) on OpenRadioss",
     "tests/bench_impvel_dir.py", [], ROOT, 1800),
    ("Impact cross-check B5: fixtures and loads (force / pressure on the deck's time curves, fixed bar on rollers vs the "
     "exact 1-D wave), contact between two bars (exact momentum transfer), erosion (Johnson-Cook failure strain, test "
     "and published Ti-6Al-4V sets) - OpenRadioss and the own explicit solver vs exact, cross-check VERIFIED",
     "tests/bench_impact_b5.py", [], ROOT, 1800),
    ("GUI: impact cross-check on the I3 drop, loads + fixtures, contact between bodies, erosion (needs "
     "bench_impact_b5 first); brittle / nothing-acting refused", "tests/gui_smoke_impact_cross.py", [], ROOT, 1800),
    ("DEM particle-wall restitution and friction of their own: rebound, rolling and sliding on an incline, exact, "
     "on the program's DEM pair (LAMMPS + Kratos DEM without WSL, LIGGGHTS + Yade in WSL)",
     "tests/bench_dem_wall_friction.py", [], ROOT, 1800),
    ("Combustion: adiabatic flame temperature on NASA CEA vs Cantera (4 fuels x 5 equivalence ratios, pressure, "
     "preheat); study VERIFIED", "tests/bench_combustion_cea.py", [], ROOT, 600),
    ("Batteries (B7): BattMo.jl (Julia, Windows solver pack) vs PyBaMM DFN on Chen 2020's LG M50 cell - the same "
     "parameter set (P0), 0.5C and 1C capacity and voltage curve, study VERIFIED; each against the measured "
     "discharges of three cells (Zenodo 4032561) (SKIPPED: without BattMo in the pack)",
     "tests/bench_battery_battmo.py", [], ROOT, 1800),
    ("Rotor with bearings and speed: whirl frequencies (forward / backward) and critical speeds on own FE and ROSS "
     "vs the exact massless-shaft solution (Jeffcott, overhung disk, rigid and flexible bearings)",
     "tests/bench_rotor_bearings.py", [], ROOT, 1800),
    ("GUI: Run All Studies, Two at a Time - side by side for real, same outcomes and tab order as one after another",
     "tests/gui_smoke_run_all_parallel.py", [], ROOT, 3600),
    ("Illumination with Mitsuba on the NVIDIA graphics card: the same eight exact cases as on the processor",
     "tests/bench_illumination.py", ["--mitsuba=gpu"], ROOT, 1800),
    ("Harmonic response and random vibration: NAFEMS 5H / 5R deep beam (peak, stress, frequency, peak PSD, RMS) and "
     "the exact single-mode SDOF (Ansys VM86) on scikit-fem, FEniCSx and CalculiX", "tests/bench_harmonic.py", [], ROOT,
     3600),
    ("GUI: harmonic / random vibration - Harmonic panel and PSD, run VERIFIED, response curve, PSD graph, every view, "
     "one-cycle video, report", "tests/gui_smoke_harmonic.py", [], ROOT, 2700),
    ("Response spectrum (shock): CQC coefficients vs Wilson Table 15.1, two close modes by hand, slender cantilever vs "
     "exact Euler-Bernoulli (mass fractions, tip participation, SRSS / CQC, missing mass), Ansys VM70 / Biggs, close "
     "modes in 3-D (CQC = exact) on scikit-fem, FEniCSx and CalculiX", "tests/bench_response_spectrum.py", [], ROOT, 3600),
    ("GUI: response spectrum - panel round trips and refusals, tree, run VERIFIED (Y SRSS; X, Y, Z CQC + missing "
     "mass), every view, mode table, report", "tests/gui_smoke_shock.py", [], ROOT, 2700),
    ("Antennas beyond the dipole: NEC-2 manual example, monopole = half the dipole (NEC-2, Meep), small loop vs the "
     "exact radiation resistance, Yagi-Uda vs the published NEC-2 run and the NBS measured gain (NEC-2 + own MoM)",
     "tests/bench_antennas.py", [], ROOT, 7200),
    ("GUI: antenna types - each type's values only, tree, model, and a loop, monopole and Yagi run VERIFIED with every "
     "view and graph", "tests/gui_smoke_antenna_types.py", [], ROOT, 7200),
    ("GUI abuse, parametric studies: every panel at minimum / maximum / last choice / nonsense, OK, Run - no crash",
     "tests/gui_abuse_param.py", [], ROOT, 1800),
    ("DEM on several cores: the settled bed the same on 1 and 4 cores (Yade OpenMP, LIGGGHTS MPI), 2000 beads - a "
     "measurement of the WSL engines (SKIPPED: when WSL is hidden or missing)",
     "tests/perf_dem_threads.py", ["count=2000", "cores=1,4", "engines=LIGGGHTS,Yade"], ROOT, 3600),    ("Thermal contact resistance between parts: 1-D series resistances exact (equal and different metals, ~bonded, "
     "~insulating) on scikit-fem and CalculiX (*GAP CONDUCTANCE)", "tests/bench_thermal_contact.py", [], ROOT, 1800),
    ("Electronic thermals: layered board series / parallel, straight fin tanh(mL)/mL, spreading resistance (flux-channel "
     "series), two-resistor package network, correlation loop, the study's verdict - scikit-fem, CalculiX, Elmer "
     "(E1-E6)", "tests/bench_electronics_thermal.py", ["E1", "E2", "E3", "E4", "E5", "E6"], ROOT, 3600),
    ("Electronic thermals, conjugate air: de Vahl Davis square cavity Ra 1e3-1e6 on OpenFOAM chtMultiRegionSimpleFoam "
     "and Elmer, and a board in air (E7-E8)", "tests/bench_electronics_thermal.py", ["E7", "E8"], ROOT, 18000),
    # (2026-12-14: E7 + E8 took 12,414 s on a busy PC - Elmer's pseudo time steps at Ra 1e5 / 1e6 most of it)
    ("GUI: Electronics cooling (board, components, heat sink, cooling, mesh panels; refusals; runs VERIFIED)",
     "tests/gui_smoke_electronics.py", [], ROOT, 3600),
    ("Illumination with polarisation: s and p followed through glass (Stokes / Mueller) on the own tracer and the "
     "Mitsuba light loop vs the exact per-polarisation slab transmission (0, 45, 60 deg) and crossed analysers",
     "tests/bench_illum_polarization.py", [], ROOT, 3600),
    ("Illumination in colour: blackbody chromaticity vs CIE illuminant A, single wavelength, N-BK7 slab and 60 deg "
     "prism dispersion (Sellmeier, Snell) on both tracers", "tests/bench_illum_spectral.py", [], ROOT, 3600),
    ("Illumination lamps from IES LM-63 photometric files (axially symmetric, quadrant, no symmetry, turned) vs the "
     "inverse-square law cell by cell on both tracers", "tests/bench_illum_ies.py", [], ROOT, 3600),
    ("Illumination on curved targets: black sphere (triangle solid angles), integrating sphere Phi/(1-rho), dome under "
     "a parallel beam (projected area) on both tracers", "tests/bench_illum_curved.py", [], ROOT, 3600),
    ("Cracks with curved fronts (B15): penny-shaped and elliptical crack given by its size - K_I at every station along "
     "the front vs the exact solutions (Irwin) on every solver, study VERIFIED", "tests/bench_crack_curved_front.py", [],
     ROOT, 7200),
    ("GUI: crack given by its size (penny / elliptical) - panel, refusals, front drawn, run VERIFIED vs Irwin, K_I "
     "graph along the front, report, growth", "tests/gui_smoke_crack_embedded.py", [], ROOT, 7200),
    ("Mixed mode along a curved front (B15): inclined penny crack in full, K_I / K_II / K_III round the front vs the "
     "exact solution (two solvers)", "tests/bench_crack_mixed_curved.py", [], ROOT, 3600),
    ("Run control (C3): Stop ends exactly a run's own processes - the Windows tree (venv launcher, interpreter, "
     "grandchild) and the Linux processes with the run's tag - never another; same results as subprocess.run; the "
     "hang watchdog stops a silent idle solver, not a busy one", "tests/check_runctl.py", [], ROOT, 900),
    ("Solvers side by side (C2): order kept, overlap, errors, Stop while waiting, memory budget / serial, per-solver "
     "watchdog stages", "tests/check_sidebyside.py", [], ROOT, 300),
    ("Mesh cache (C2): same geometry and settings reuse the mesh; a new size, a CAD file changed under the same "
     "name, or SOLVERSTUDIO_NO_MESH_CACHE=1 mesh again", "tests/check_mesh_cache.py", [], ROOT, 300),
    ("Turnaround (C2): static / frequency / thermal through the window, solvers one after another vs side by side - "
     "identical answers, times in tests/_out/perf_turnaround.json", "tests/perf_turnaround.py", [], ROOT, 7200),
    ("GUI: robust GUI (C3) - error report + plain message (slot, thread, failed run), Stop during WSL solvers, a hung "
     "solver marked failed, Run All stopped, a running tab closed, autosave and recovery after a crash",
     "tests/gui_smoke_robust.py", [], ROOT, 3600),
    ("GUI abuse, every study type of New Study (C3): every panel and tree item with empty / zero / negative / huge / "
     "last / nonsense input, every toolbar action while loading, ready, running and with results, the tab closed "
     "while it runs - no unhandled exception, no pause over 2 s", "tests/gui_abuse_all.py", [], ROOT, 6 * 3600),
    ("Free surface without WSL: SPlisHSPlasH + SolverStudio SPH in the study's tab (GUI)", "tests/gui_smoke_sph_native.py",
     [], ROOT, 3600),
    ("Radiation: SolverStudio's own photon Monte Carlo and the native ENDF/B-VIII.0 / G4NDL reading (C1) - data = "
     "OpenMC's API to 1e-15, samplers vs exact distributions, uncollided / buildup vs exact and NUREG/CR-5740",
     "tests/bench_radiation_own_mc.py", [], ROOT, 1800),
    ("No WSL (C1): every study type with WSL hidden on the Windows solver pack - one exact case each, VERIFIED by two "
     "independent solvers (or one solver + the exact answer of every output)", "tests/bench_no_wsl.py", [], ROOT, 14400),
    ("GUI: Help > Solvers - where each solver runs (built in, Windows solver pack, WSL); no Linux-pack prompt when the "
     "Windows pack is there", "tests/gui_smoke_solver_status.py", [], ROOT, 900),
    ("Stop on a flow run of OpenFOAM for Windows (C1 + C3): the running native program (snappyHexMesh / simpleFoam) "
     "is ended, nothing starts after it, the study shows 'stopped', a process outside the run lives on",
     "tests/check_stop_native_flow.py", [], ROOT, 1800),
    ("Bug sweep 2026-12-13 regressions: ImpactStudio results scanned without VTK in worker threads (deadlock), "
     "numpy frame reader = VTK reader; Roller faces must be flat; STL units; ramp end; cross-checks need common values; published J-C sets; network paths", "tests/check_sweep_regressions.py", [], ROOT, 900),
    ("VTK only in the window's thread: off_thread runs worker VTK work in a child process; 30 s of rendering with "
     "two VTK worker threads, no deadlock", "tests/check_vtk_threads.py", [], ROOT, 600),
    ("Composite damage (C6): CLT worked examples, Hashin / Puck first- and last-ply loads exact for uniform stress, WWFE-I "
     "AS4 [0/+-45/90]s tests, continuum damage closed forms (peak, G/Lc, crack band; linear and exponential "
     "softening), limit loads, residual thermal stress (exact CLT), 3-D strip cross-check (scikit-fem + FEniCSx); the "
     "open-hole size-effect runs D6 / D6S are heavy and asked for by name", "tests/bench_composite_damage.py", [], ROOT,
     5400),
    ("GUI: composite damage (Composite + Damage panels, coupon = CLT, displacement control, continuum damage past the "
     "peak, dome layup options, exponential softening + residual thermal stress = CLT)",
     "tests/gui_smoke_composite_damage.py", [], ROOT, 3600),
    ("Laminates on ellipsoidal / torispherical domes (B16): equilibrium, three-solver agreement, shell theory "
     "(light case; the thin case, shell theory with bending scored: bench_laminate_dome.py thin)", "tests/bench_laminate_dome.py",
     [], ROOT, 3600),
    ("3-D magnetostatics on CAD with air (B10): soft / nonlinear / magnet spheres exact, thick solenoid exact, force "
     "between two magnets exact, TEAM 22 stored energy; symmetry planes (quarter solenoid, half magnet pair, quarter "
     "TEAM 22) - FEniCSx N1curl + Elmer WhitneyAV", "tests/bench_mag3d.py", [], ROOT, 3600),
    ("3-D magnetostatics B10, heavy: TEAM 13 (nonlinear steel, 1000 AT, half model) mean flux densities at the search "
     "coils vs the published measurements", "tests/bench_mag3d.py", ["T13"], ROOT, 14400),
    ("3-D magnetostatics B10, heavy: TEAM 13 on the finer mesh (h 2.4 mm in the steel) - the convergence check",
     "tests/bench_mag3d.py", ["T13F"], ROOT, 14400),
    ("3-D magnetostatics B10: the TEAM 13 CG failure of 2026-12-14 reproduced on a small mesh (one projection pass: "
     "CG diverges below the gradient floor) and the shipped solver on the same mesh", "tests/b10_repro_cg.py", [],
     ROOT, 3600),
    ("GUI: 3-D magnetostatics (Materials with every body kind, Applied Field, Probes / Forces, Mesh, Solvers; runs "
     "VERIFIED, fields, restore)", "tests/gui_smoke_mag3d.py", [], ROOT, 3600),
    # B1 / B2 / B3 (2026-12-14): flat plates on ONE structured wall-resolved grid for both solvers (flowstudio/plate2d.py);
    # OpenFOAM for Windows runs them as one process (rhoCentralFoam, explicit: tens of thousands of steps)
    ("Review of 2026-12-21: regression checks of its findings (verdicts, coils, welds, damage, files, solver pack)",
     "tests/check_review_2026_12_21.py", [], ROOT, 900),
    ("GUI: review of 2026-12-21 (open panels applied on Run, closing asks, failed geometry, solvers switched off)",
     "tests/gui_check_review.py", [], ROOT, 900),
    ("B2 viscous gas: laminar Mach 2 plate, Re_L 1e5, structured grid shared by OpenFOAM v2412 and SU2 - local c_f "
     "within 5 % of the similarity solution on each, 5 % apart at most", "tests/bench_gas_plate.py", ["laminar"], ROOT,
     28800),
    ("B1 turbulent gas: k-omega SST, wall-resolved (y+ < 1), Mach 2 adiabatic plate, Re_L 1e7 - local c_f within 10 % "
     "of van Driest II at the solver's own Re_theta, OpenFOAM v2412 and SU2", "tests/bench_gas_plate.py", ["turbulent"],
     ROOT, 28800),
    ("B3 Flow pipe example at its default mesh (level 3): OpenFOAM and SU2 cross-check VERIFIED (SU2's cross-check "
     "cell 0.40 x OpenFOAM's)", "tests/verify_flow_pipe_example.py", [], ROOT, 7200),
    # (2026-12-24: 5624 s next to two other tests - F1 1486 s, F3 1180 s, F4 2956 s)
    ("Air bending in a V-die (P4a): elastic punch stiffness and springback exact (F1, F2), perfectly plastic punch "
     "force vs the plastic-hinge limit load (F3), DC04-like hardening with friction through the Manufacturing study, "
     "VERIFIED (F4) - CalculiX and OpenRadioss", "tests/bench_forming.py", [], ROOT, 10800),
    ("GUI: air bending - Process panel (the part becomes the sheet), run VERIFIED by CalculiX and OpenRadioss, both "
     "angles, force graph, bent sheet; a too small die opening refused", "tests/gui_smoke_airbend.py", [], ROOT, 5400),
    ("Fixture symbols: arrows square to the held face, tips on it, from outside the part (flat sides and the wall of "
     "an off-centre hole)", "tests/check_fixture_arrows.py", [], ROOT, 600),
    ("FEniCSx form compiler: a run ended while it compiles does not block the next one (on Windows and in WSL), a "
     "compile in progress is left alone, two runs needing the same new form at once both finish (SKIPPED: without the "
     "Windows solver pack)", "tests/check_jit_cache.py", [], ROOT, 1800),
    ("Structural solvers (code review 2026-12-24, S1-S12): split interface, a material per body in dynamics, loads on "
     "coarse curved faces, a heat sink as the only held face, nonlinear reactions, pre-stress by a pressure field",
     "tests/check_review_1224_struct.py", [], ROOT, 1800),
    ("Ledger check of 2026-12-25: CalculiX heat on bricks and in transient runs by energy balance, piezo Free interface, "
     "fixture arrows (side and speed), lens at a negative field angle", "tests/check_review_1227.py", [], ROOT, 900),
    ("GUI: ledger check of 2026-12-25: magnet permeability, Design Study list, Replace CAD after a failed load, Exit with "
     "a running Flow study", "tests/gui_check_review_1227.py", [], ROOT, 600),
    ("Composites, piezo, cracks, coupling (code review 2026-12-24, T1-T8): driven end value below zero, crack-band "
     "start of load control, a driven face touching a fixture, electrode charge sign, crack set-ups refused, Joule heat "
     "without a heat path refused, Roller on faces that are not one plane", "tests/check_review_1224_struct2.py", [],
     ROOT, 1800),
    ("Manufacturing and 3-D magnetostatics (code review 2026-12-24, M1-M14): residual stress on 4-node meshes, liquid "
     "fraction of a mould, latent heat and loads of added layers, weld path / probe / casting body checks, forces on "
     "magnets only", "tests/check_review_1224_mfg.py", [], ROOT, 1800),
    ("Validation matrix: a grade follows from the evidence only (source, limit, refinement, two solvers, a pass on record), "
     "what the program says about a study, the guard against rows that cite a missing test, a changed limit or a failed "
     "result, and the shipped rows with their pages", "tests/check_validation.py", [], ROOT, 900),
    ("The unit of CAD files (2026-12-25): STEP and IGES in five units, STL and BREP with the unit chosen, six parts "
     "written by commercial CAD programs against the volume and area they state", "tests/check_cad_units.py", [], ROOT, 1800),
    ("GUI: the unit of an STL file in the six New Study dialogs, in Replace CAD File and when a study's file is located",
     "tests/gui_smoke_cad_units.py", [], ROOT, 2400),
    ("Granular (repair 2026-12-25): height of the centre of mass from the container's floor along gravity (three "
     "directions), round openings and containers within 1 % of the true area, flat walls in few triangles",
     "tests/check_dem.py", [], ROOT, 900),
    ("Night runner (tests/night.py): its rules on made-up nights (clock, memory, disk, processor, mains, keyboard), a "
     "hanging test, a crash in the middle, two copies at once, several writers of test_results.json - no solver runs",
     "tests/check_night.py", [], ROOT, 900),
]
BAD = re.compile(r"\bFAIL\b|NOT VERIFIED|Traceback|SOME FAIL|RUN FAILED|TIMEOUT")
KEEP = re.compile(r"PASS|FAIL|VERIFIED|verdict|agree|exact|theory|Cd |dp/dz|status|OK\b|summary|ERROR|Error")


def kill_tree(pid):
    """Stop a case and every process it started. Killing the case alone leaves its solvers running, and they hold its
    output pipe open: the pass then waits for them however long they take (2026-12-17: an 8 h limit, 50 h waited)."""
    import psutil
    try:
        top = psutil.Process(pid)
        procs = top.children(recursive=True) + [top]
    except psutil.NoSuchProcess:
        return
    for p in procs:
        try:
            p.kill()
        except psutil.Error:
            pass
    psutil.wait_procs(procs, timeout=30)


def run_case(cmd, cwd, env, tmo):
    """(exit code, output) of one case; at the time limit its whole process tree is stopped and TIMEOUT is added."""
    p = subprocess.Popen(cmd, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True, env=env,
                         errors="replace")
    try:
        so, se = p.communicate(timeout=tmo)
        return p.returncode, so + "\n" + se
    except subprocess.TimeoutExpired:
        kill_tree(p.pid)
        try:
            so, se = p.communicate(timeout=60)
        except subprocess.TimeoutExpired:        # a process that left the tree still holds the pipe
            so, se = "", "(output lost: a process outside the case's tree still holds it)"
        return -9, so + "\n" + se + "\nTIMEOUT"


def case_cmd(case, py=PY):
    """The command line of a case."""
    script = case[1]
    return [py, script if os.path.isabs(script) else os.path.join(ROOT, script)] + list(case[2])


def case_env():
    """The environment every case runs in."""
    return dict(os.environ, PYTHONUNBUFFERED="1", QT_QPA_PLATFORM=os.environ.get("QT_QPA_PLATFORM", ""))


def code_state():
    """The code a case ran against: '16f1672', with ' + 12 changed files' when the working tree differs from that
    commit; '' without git. Reads only (no index refresh: git may be busy elsewhere)."""
    def git(*a):
        return subprocess.run(["git", "--no-optional-locks", *a], cwd=ROOT, capture_output=True, text=True, timeout=60,
                              check=True, creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0)).stdout
    try:
        n = len(git("status", "--porcelain").splitlines())
        return git("rev-parse", "--short", "HEAD").strip() + (f" + {n} changed file{'s' * (n > 1)}" if n else "")
    except (OSError, subprocess.SubprocessError):
        return ""


def case_entry(case, rc, txt, dt, **more):
    """What test_results.json keeps of a finished case, from its exit code and output: (entry, its failure lines).
    `more`: further facts of the run - commit (code_state), peak_gb (tests/night.py)."""
    name, _script, args = case[:3]
    lines = [l for l in txt.splitlines() if "Deregister" not in l]
    bad = [l for l in lines if BAD.search(l) and "known open item" not in l]
    ok = rc == 0 and not bad
    verdict = "PASS" if ok else f"FAIL (exit {rc})"
    skipped = next((l.strip() for l in lines if l.startswith("SKIPPED:")), None)
    if ok and skipped:            # the case could not run on this PC (e.g. no graphics card) - shown as such
        verdict = skipped[:160]
    keep = [l for l in lines if KEEP.search(l)][-25:]
    if not ok:
        keep = keep + ["--- last lines ---"] + lines[-25:]
    detail = ["", f"`{os.path.relpath(case_cmd(case)[1], DOCS)} {' '.join(args)}` - {verdict}, {dt:.0f} s", "", "```",
              *[l[:220] for l in keep], "```", ""]
    i = next((k for k, c in enumerate(CASES, 1) if c[0] == name), 0)
    return dict({"i": i, "ok": ok, "verdict": verdict, "dt": dt, "detail": detail,
                 "when": f"{datetime.datetime.now():%Y-%m-%d %H:%M}"}, **more), bad


def last_pass(entry):
    """{when, dt, commit} of the last time a case passed, or None. A SKIPPED case has verified nothing."""
    if entry.get("passed") or not entry.get("ok") or entry["verdict"].startswith("SKIPPED"):
        return entry.get("passed")
    return {k: entry.get(k, "") for k in ("when", "dt", "commit")}


def _lock(fh):
    """Take the lock of an open file or raise OSError at once."""
    fh.seek(0)
    if os.name == "nt":
        msvcrt.locking(fh.fileno(), msvcrt.LK_NBLCK, 1)
    else:
        fcntl.flock(fh, fcntl.LOCK_EX | fcntl.LOCK_NB)


def _unlock(fh):
    fh.seek(0)
    if os.name == "nt":
        msvcrt.locking(fh.fileno(), msvcrt.LK_UNLCK, 1)
    else:
        fcntl.flock(fh, fcntl.LOCK_UN)


@contextlib.contextmanager
def only_one(path, wait=600.0):
    """Hold <path>.lock during the block: one holder at a time over all processes, TimeoutError after `wait` s. The
    system releases it when the holder ends, however it ends, so nothing has to be cleaned up after a crash (the empty
    file stays: removing it would break the lock)."""
    with open(path + ".lock", "a+b") as fh:
        t0 = time.time()
        while True:
            try:
                _lock(fh)
                break
            except OSError:
                if time.time() - t0 >= wait:
                    raise TimeoutError(f"{path}.lock is held by another process") from None
                time.sleep(0.02)
        try:
            yield
        finally:
            _unlock(fh)


def write_whole(path, text, wait=60.0):
    """Write a text file whole or not at all: a reader, or a crash in the middle, never meets half a file."""
    tmp = f"{path}.{os.getpid()}.tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write(text)
        fh.flush()
        os.fsync(fh.fileno())
    t0 = time.time()
    while True:
        try:
            return os.replace(tmp, path)
        except PermissionError:              # Windows: somebody is reading the file right now
            if time.time() - t0 > wait:
                raise
            time.sleep(0.02)


def load_results(path=STORE):
    """{case name: entry} of everything recorded so far ({}: nothing yet). A file that cannot be read is an error, never
    an empty store: the next record would replace every result with its own."""
    t0 = time.time()
    while True:
        try:
            with open(path, encoding="utf-8") as fh:
                return json.load(fh)
        except FileNotFoundError:
            return {}
        except ValueError as e:
            raise ValueError(f"{path} is damaged ({e}); repair it or move it away - nothing was overwritten") from e
        except PermissionError:              # (being replaced at this moment)
            if time.time() - t0 > 60:
                raise
            time.sleep(0.02)


def record(name, entry, path=STORE, wait=600.0):
    """Put one case's entry into the store and return the store. Safe while other copies, tests/night.py or another
    runner record theirs: until 2026-12-24 every copy read the file, changed it and wrote it back without a lock, so of
    two that finished together one result was lost, and a reader could meet a half-written file.
    The last pass survives a later failure ('passed'), a measured peak memory a run that did not measure it."""
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with only_one(path, wait):
        store = load_results(path)
        old = store.get(name) or {}
        entry = dict(entry)
        entry.pop("passed", None)
        now = last_pass(entry) or last_pass(old)
        if now:
            entry["passed"] = now
        peaks = [e["peak_gb"] for e in ((entry,) if entry["ok"] and "peak_gb" in entry else (entry, old))
                 if e.get("peak_gb")]
        if peaks:                            # (a run that failed early has not shown its peak: the larger one counts)
            entry["peak_gb"] = max(peaks)
        store[name] = entry
        write_whole(path, json.dumps(store, indent=1))
    return store


def write_report(started, path=STORE, report=REPORT):
    """TEST_REPORT.md from every case recorded so far (batches merge; a re-run replaces the older entry; other copies
    may have added cases): ([(name, passed, seconds)], [cases not yet run])."""
    store = load_results(path)
    rows = sorted(store.items(), key=lambda kv: kv[1]["i"])
    rep = [f"# SolverStudio full test pass - {started:%Y-%m-%d %H:%M}", "",
           "| # | Case | Verdict | Time |", "|---|---|---|---|"]
    rep += [f"| {v['i']} | {k} | {v['verdict'] if v['ok'] else '**' + v['verdict'] + '**'} | "
            f"{v['dt']:.0f} s ({v['when']}) |" for k, v in rows]
    missing = [c[0] for c in CASES if c[0] not in store]
    summary = [(k, v["ok"], v["dt"]) for k, v in rows]
    rep += ["", f"**{sum(ok for _, ok, _ in summary)} of {len(summary)} passed**, "
                f"total {sum(t for *_, t in summary) / 60:.0f} min"
            + (f"; not yet run: {', '.join(missing)}" if missing else ""), ""]
    rep += [l for _, v in rows for l in v["detail"]]
    write_whole(report, "\n".join(rep))
    return summary, missing


def main():
    flt = [a.lower() for a in sys.argv[1:]]
    os.makedirs(OUT, exist_ok=True)
    started, summary_run = datetime.datetime.now(), []
    # (--fresh is accepted, but has forgotten nothing since the copies merge their results into one file)
    flt = [f for f in flt if f != "--fresh"]
    start = int(next((f.split("=", 1)[1] for f in flt if f.startswith("--from=")), "1"))   # resume after a stop
    part = next((f.split("=", 1)[1] for f in flt if f.startswith("--part=")), "1/1")
    pk, pn = (int(x) for x in part.split("/"))
    flt = [f for f in flt if not f.startswith(("--from=", "--part="))]
    for i, case in enumerate(CASES, 1):
        name, script, _args, cwd, tmo = case
        if i < start or (i - 1) % pn != pk - 1:
            continue
        if flt and not any(f in name.lower() or f in script.lower() for f in flt):
            continue
        print(f"[{i:2d}/{len(CASES)}] {name} ...", flush=True)
        commit, t0 = code_state(), time.time()
        rc, txt = run_case(case_cmd(case), cwd, case_env(), tmo)
        entry, bad = case_entry(case, rc, txt, time.time() - t0, commit=commit)
        print(f"        {entry['verdict']}  {entry['dt']:.0f} s", flush=True)
        for l in bad[:5]:
            print("        !", l[:200], flush=True)
        record(name, entry)
        summary_run.append((name, entry["ok"], entry["dt"]))
    summary, missing = write_report(started)
    print(f"\n{sum(ok for _, ok, _ in summary)} of {len(summary)} recorded cases passed (this run: {sum(ok for _, ok, _ in summary_run)} of {len(summary_run)}; not yet run: {len(missing)}) - report {REPORT}")
    return 0 if all(ok for _, ok, _ in summary_run) else 1


if __name__ == "__main__":
    sys.exit(main())
