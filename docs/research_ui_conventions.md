# Study set-up UI conventions in commercial simulation tools (research for SolverStudio)

Researched 2026-12-10. Purpose: make SolverStudio's SOLIDWORKS-Simulation-style GUI (study tree, PropertyManager panels, 3-D view) ask for the same inputs, hide the same irrelevant inputs, and offer the same result tools as the reference products.

**Reference products and documentation versions read**
- SOLIDWORKS Simulation / Motion / Flow Simulation: help.solidworks.com 2024 English (a few 2025 pages). The web help is a JavaScript app, so pages were read from the JSON embedded in each page. The full Flow Simulation help installs locally and is not online, so Flow Simulation set-up details come partly from official SOLIDWORKS training PDFs.
- Ansys Mechanical, Explicit Dynamics, Fluent, Chemkin, Rocky, Maxwell, Zemax OpticStudio, LS-DYNA/LS-PrePost: the public help at `ansyshelp.ansys.com/public/Views/Secured/...` (2024 R2 = v242 unless a URL says otherwise; no login needed).
- COMSOL Multiphysics: doc.comsol.com 6.3 (6.4 or older where noted).
- Siemens NX / Simcenter 3D: docs.sw.siemens.com needs a login, so NX-specific conventions are **NOT CONFIRMED** throughout.
- Third-party and open tools: ROSS, PyBaMM, Cantera, Geant4, MCNP (LANL manual copy), NIST, Altair EDEM, and magnet makers' datasheets (Arnold, Eclipse).

**Legend**
- Every claim carries a reference-style link. The tag prefix shows who researched it (M = main, A/B/C/D = parallel research slices); the URL is in the definition list at the end of each section.
- **NOT CONFIRMED** = not found in a source that was opened. Treat it as an assumption.
- **(SE)** = read through a search engine's extract of an official PDF that would not download here; re-check against the PDF.
- "derived" = inferred from the listed inputs, not stated outright.
- "—" in a Default column = the cited page gives no default.
- SW = SOLIDWORKS; MA = SOLIDWORKS Motion Analysis.

## 0. Key findings: inputs a typical app gets wrong

1. **Drop test has no Fixtures or External Loads.**
   - SOLIDWORKS says: "The program calculates impact and gravity loads automatically. No other loads or restraints are allowed." [M-sw-drop-studies]
   - The tree has **Setup** and **Result Options** instead [M-sw-drop-howto]. Setup holds:
     - Drop height measured **from centroid** or **from lowest point**, or a **velocity at impact** (reference entity and magnitude);
     - a gravity reference and magnitude, which is required even when velocity is given;
     - target orientation (normal to gravity, or parallel to a reference plane);
     - friction coefficient;
     - target stiffness: rigid, or flexible with normal and tangential stiffness per area, mass density and thickness;
     - contact critical damping ratio. [M-sw-drop-setup]
   - Result Options asks for the solution time after impact, in µs. Its default is 3L/Ve and it excludes the free fall. [M-sw-drop-results]
   - Drop tests are solid-only (no shells) [M-sw-drop-howto].
   - Ansys puts a Fixed Support only on the target it generates and drops the part along −Y [M-ans-dtw].
2. **Thermal studies have no structural fixtures.** SOLIDWORKS fixtures exist only for static, frequency, buckling, dynamic and nonlinear studies [M-sw-fixtures].
   - These inputs are **transient-only**: total time (default 1 s), time increment (0.1 s), initial temperature, thermostat, density and specific heat [M-sw-th-opt] [M-sw-th-types].
   - Results are temperature, gradient and heat flux, never stress [M-sw-th-out].
3. **Phase change is handled differently in each product.**
   - SOLIDWORKS: no latent-heat field was found. Its tutorial uses a temperature-dependent specific heat [M-sw-pc-tut].
   - COMSOL: a Phase Change Material node with T_pc (273.15 K), ΔT (10 K), L (333 kJ/kg) and per-phase materials [M-comsol-pcm].
   - Ansys: enthalpy against temperature [M-ans-phase].
   - Fluent: solidus and liquidus temperatures, melting heat and a mushy-zone constant [M-flu-melt].
4. **Frequency studies need neither loads nor fixtures.** With no restraints the solver returns 6 rigid-body modes at 0 Hz [M-sw-freq-input] [M-sw-rbm].
   - The default number of modes is **5 in SOLIDWORKS** but 6 in Ansys and COMSOL [M-sw-freq-options] [M-ans-modal] [M-comsol-eig].
   - Mode-shape amplitudes are normalised, not physical [M-sw-freq-output].
   - There is no factor-of-safety plot; that is static only [M-sw-fos].
5. **Buckling defaults and limits.**
   - It computes only the lowest mode by default and needs at least one load.
   - Only Bonded and Free contact are allowed [M-sw-buck-howto].
   - The headline result is the buckling factor of safety (load factor), and a negative value means buckling only under reversed loads [M-sw-bfs].
6. **Static studies have no time, damping or initial-velocity fields.** Time curves exist only in nonlinear and transient thermal studies [M-sw-fixloads].
7. **The interaction-type list must be filtered by study type** [A-sw-int-types] [A-sw-int-guide]:
   - Contact: static, nonlinear and drop test only.
   - Shrink fit: static and nonlinear. Virtual wall: static only.
   - Frequency, buckling and linear dynamic: Bonded and Free only.
   - Thermal: Bonded, Thermal Resistance and Insulated.
8. **Nonlinear set-up widgets depend on the control method** [A-sw-nl-adv] [A-sw-nl-sol]:
   - Arc-length control ignores start/end time and time curves.
   - Displacement control needs Intel Direct Sparse.
   - Nonlinear dynamic allows force control only.
   - "Large displacement" and "Large strain" are separate options.
   - Plasticity and hyperelastic materials belong to nonlinear studies only; drop test allows bilinear plasticity only.
9. **Fatigue has no fixtures or loads.**
   - Its events point to results from static, nonlinear-step or modal-time-history studies [A-sw-fat-perf].
   - Constant and variable amplitude events cannot be mixed in one study.
   - Mean-stress correction applies only when every S-N curve is at R = −1 [A-sw-fat-opt].
10. **Linear dynamic is one study with four sub-options**: modal time history, harmonic, random vibration and response spectrum.
    - Each needs Frequency Options and a Damping definition.
    - The load editor changes with the sub-option: time curve, amplitude against frequency, PSD, or base-excitation spectrum. Beams are not supported. [A-sw-mth-perf] [A-sw-dyn-loads]
11. **Composites are a shell definition, not a material or a solid.** They exist in static, frequency and buckling studies only, and their failure criteria are Tsai-Hill, Tsai-Wu and maximum stress [A-sw-shell-def].
12. **CFD has no fixtures, no elastic properties (E, ν, yield) and no FEA mesher settings.**
    - Flow Simulation uses a Cartesian mesh controlled by a result-resolution level plus minimum gap and minimum wall thickness [B-fs-wb] [B-fs-wn24m] [B-fs-wycd].
    - Internal flow needs **solid lids** on every opening. **Check Geometry** must report a fluid volume greater than zero, or the model is not closed [B-fx-ov] [B-fs-wb].
    - External flow uses an auto-sized domain and an "Exclude internal space" option.
    - SpaceClaim Volume Extract needs a **seed face** inside the volume [B-sc-vx].
    - COMSOL Cap Faces closes edge loops [B-cs-cap].
13. **DEM restitution and friction are pair properties**, not single-material ones [B-rk-cfm] [B-ed-int].
    - There is no mesh or fixtures.
    - The time step is derived, for example as a percentage of the Rayleigh time step [B-ed-dt].
14. **SPH uses particle spacing instead of mesh size.**
    - The fluid stiffness is an artificial sound speed of at least 10 × the maximum velocity, not water's real bulk modulus.
    - The fluid material is *MAT_NULL plus an equation of state [B-dy-web] [B-rk-sph].
    - Flow Simulation and Fluent free surfaces are mesh-based VOF, so SPH inputs do not belong there.
15. **Combustion starts from the chemistry.** The mechanism, thermo and transport files must be loaded and pre-processed first [B-ck-pre].
    - 0-D and 1-D reactors have no geometry or mesh.
    - Fluent's turbulence-chemistry options other than finite-rate apply to turbulent flow only [B-fl-fr].
16. **Permanent magnets in COMSOL's "Magnetic Fields, No Currents" have no current, coil or conductivity inputs** [C-mfnc].
    - A linear magnet takes **Br + recoil permeability + direction** [C-mf-amp]. Maxwell instead takes μr + Hc (entered negative) [C-mx-mcs]; Ansys Mechanical takes Hc (entered positive) + Br [C-mech-emag].
    - AlNiCo needs a B-H curve rather than the linear model [C-arnold-hyst].
    - The model needs an air region and a potential reference.
    - Field-along-a-line plots use a cut line against arc length [C-cutline] or a Maxwell polyline field report [C-mx-rect]. 1 T = 10,000 G [C-nist-units].
17. **Electrostatics and current flow are separate studies.**
    - Electrostatics takes permittivity, voltage and charge.
    - Current flow takes conductivity; COMSOL calls it "not suitable for modeling poor conductors like air" [C-ec] [C-es].
18. **Acoustics inputs.**
    - It takes frequencies, fluid density and speed of sound, and an SPL reference (20 µPa in air, 1 µPa in water).
    - Mesh size comes from the wavelength: 5 elements per wavelength by default [C-acpr] [C-acpr-pcm].
    - There are no fixtures and no mean flow.
    - Ansys Harmonic Acoustics is Full method only [C-ans-ha].
19. **Ray optics needs no volume mesh for homogeneous media.**
    - The number of rays and the release pattern replace the mesh.
    - Run length can be an optical path length [C-gop-set] [C-raystudy].
    - Lens design is a surface table: radius, thickness, glass, semi-diameter and conic.
20. **A rotor (Campbell) study needs an ascending list of speeds, not one speed.**
    - Ansys needs Damped on, Coriolis on and Campbell on; it allows no ordinary force loads [D-ans-rdc] [D-ans-modal].
    - ROSS takes `run_campbell(speed_range)` [D-ross-camp].
21. **Battery studies have no fixtures.**
    - A lumped battery has no electrode geometry inputs [D-cs-lb].
    - A cycling protocol such as "Discharge at 1C until 3.3 V" sets the run length [D-pb-t5].
22. **Multibody (SOLIDWORKS Motion) bodies are rigid**, so there is no FE mesh, stress or fixtures [D-sw-dof].
    - Motors prescribe motion; they are not forces [D-sw-elem].
    - Features are tiered by study type: Animation, then Basic Motion, then Motion Analysis [D-sw-types].
23. **Radiation shielding has no mesh or time step.** Run length is the number of histories (`NPS`, `/run/beamOn`) [D-mcnp4b] [D-g4-run].
    - Geant4's `G4Box` takes half-lengths [D-g4-solids].
    - Results should show the relative error and the MCNP statistical checks.
24. **Cross-cutting conventions.**
    - SOLIDWORKS Simulation Mass Properties uses the materials assigned **in the study, per body**, plus shell thickness and remote and distributed masses [M-sw-sim-massprops].
    - Meshing: Blended curvature-based is the default mesher; Jacobian points default to 16; the density slider runs from 2× to ½× the default size [M-sw-mesh].
    - Deformed-shape scale: "Automatic" scales the largest displacement to 10 % of the bounding box; "True scale" = 1.0 [M-sw-stressplot].
    - LS-PrePost hides eroded elements by default [M-lspp-view].

## Applicability matrix (structural/thermal family, SOLIDWORKS conventions)

Y = shown, N = hidden, opt = optional. Each cell is sourced in the section named in brackets; N* = inferred from the input list rather than stated outright.

| Study | Fixtures | Structural loads | Thermal BCs | Time / steps | Damping | Interactions offered | Headline result |
|---|---|---|---|---|---|---|---|
| Linear static (1.2) | Y | Y (≥1 load or prescribed displacement) | temperature as load only | N | N | Bonded, Contact, Free, Shrink fit, Virtual wall | stress, displacement, FOS |
| Frequency (1.3) | opt | opt (affect stiffness only) | imported temperatures only | N | N | Bonded, Free | frequencies, mode shapes, mass participation |
| Buckling (1.4) | Y | Y (≥1) | imported temperatures only | N | N | Bonded, Free | load factor (BFS), mode shapes |
| Thermal (1.5) | N | N | Y | transient only | N | Bonded, Thermal resistance, Insulated | temperature, gradient, flux |
| Drop test (1.1) | N (Setup instead) | N (gravity and impact automatic) | N* | solution time after impact | contact damping ratio | Bonded, Free, Contact | stress/strain/displacement vs time |
| Nonlinear (1.6) | Y (time curves) | Y (time curves) | temperature | Y | dynamic: Rayleigh | Bonded, Contact, Free, Shrink fit | per-step results, response graphs |
| Fatigue (1.7) | N (events) | N (events) | N | N | N | — (from referenced study) | damage, life, load factor |
| Linear dynamic (1.8) | Y (+ base excitation) | Y (time / frequency / PSD by sub-option) | N* | MTH only | Y (modal, Rayleigh, composite) | Bonded, Free | response graphs, RMS/PSD |

## Applicability matrix (other physics)

What replaces the usual "Fixtures, Loads, Mesh" panels. Each cell is sourced in the section named in brackets; N* = inferred.

| Study | FE mesh panel | Fixtures | Inputs that replace them | Run length |
|---|---|---|---|---|
| CFD, Flow Simulation (2.1) | N: Cartesian mesh from result-resolution level, min gap size, min wall thickness | N (derived) | Internal/External, lids, Check Geometry (fluid volume), inlet/outlet/pressure/wall BCs, goals | steady or time-dependent; goals with "Use for Conv" |
| DEM (2.2) | N (search grid does not affect results) | N (walls moved by motion frames) | particle shape and size distribution, material-PAIR friction/restitution, contact models, inlets | simulation duration; Δt = % of Rayleigh step or derived from stiffness |
| SPH (2.3) | N: particle spacing | N* | MAT_NULL + EOS or density/viscosity/sound speed, smoothing length (CSLH 1.2) | Rocky: simulation duration; LS-DYNA: NOT CONFIRMED |
| Combustion 0-D/1-D (2.4) | N (1-D grid adapts within domain width) | N* | mechanism + thermo (+ transport), reactor/flame model, T, P, φ | reactor end time / steady flame |
| Magnetostatics (3.1) | Y | NOT CONFIRMED (none listed) | Br, μrec, magnetisation direction, air region + far-field BC, potential reference | stationary |
| Electrostatics / current (3.2) | Y | NOT CONFIRMED (none listed) | εr or σ, terminals, ground, potentials | stationary |
| Acoustics (3.3) | Y, sized from the wavelength (5 elements/λ default) | N (no structure unless coupled) | frequencies, c, ρ, SPL reference, radiation BC / PML, sources | frequency list |
| Ray optics (3.4) | N for homogeneous media (only release surfaces meshed) | NOT CONFIRMED (none listed) | ray release (grid/hexapolar, count), wavelengths, refractive index, material discontinuities | optical path length or time |
| Rotor dynamics (4.1) | 1-D beam (ROSS) or FE (Ansys) | supports + bearings (K/C tables) | ascending speed list, Coriolis/Damped/Campbell switches | — |
| Batteries (4.2) | geometry mesh + separate particle "extra dimension" | N | model fidelity (lumped/SPM/SPMe/DFN), initial SOC, cycling protocol | protocol steps ("until 3.3 V") |
| Multibody (4.3) | N (rigid bodies; contact tessellation only) | N (mates/joints) | motors, springs, dampers, forces, contact, gravity | frames per second (duration source NOT CONFIRMED) |
| Radiation shielding (4.4) | N (scoring mesh = tally bins only) | N | source, slab materials/thicknesses, physics list, tallies | number of histories |

### Contents
- 1. Structural and thermal studies
  - 1.1 Drop test / impact
  - 1.2 Linear static
  - 1.3 Frequency (modal)
  - 1.4 Buckling (linearised)
  - 1.5 Thermal (steady state / transient, phase change, element death)
  - 1.6 Nonlinear (static + dynamic; plasticity, large displacement/strain)
  - 1.7 Fatigue
  - 1.8 Linear dynamic (modal time history, harmonic, random vibration, response spectrum)
  - 1.9 Contact (interactions)
  - 1.10 Composites (layered shells)
- 2. Fluids, particles and reacting flow
  - 2.1 CFD (internal / external flow, fluid-volume detection)
  - 2.2 Granular DEM
  - 2.3 SPH free surface
  - 2.4 Combustion
- 3. Electromagnetics, acoustics and optics
  - 3.1 Magnetics (magnetostatics, permanent magnets)
  - 3.2 Electrostatics / electric currents
  - 3.3 Acoustics (frequency-domain pressure acoustics)
  - 3.4 Optics (geometrical ray tracing)
- 4. Rotors, batteries, multibody and radiation
  - 4.1 Rotor dynamics (Campbell / critical speeds / unbalance)
  - 4.2 Batteries (electrochemical cell models)
  - 4.3 Multibody (rigid-body motion)
  - 4.4 Radiation shielding (Monte Carlo transport / slab attenuation)
- 5. Cross-cutting tools
  - 5.1 Mesh controls
  - 5.2 Section views / clipping
  - 5.3 Measure tool
  - 5.4 Mass properties
  - 5.5 Feature (study) tree interaction
  - 5.6 "Actual" physical-behaviour views

---

## 1. Structural and thermal studies

### 1.1 Drop test / impact

**References:** SOLIDWORKS Simulation 2024 Drop Test study (primary); Ansys Mechanical 2024 R2 Explicit Dynamics (Drop Height initial condition + Drop Test Wizard); LS-DYNA keyword decks. Siemens NX/Simcenter: NOT CONFIRMED (docs behind login).

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Setup is a single tree item **Setup** (double-click), not Fixtures/External Loads | — | — | SW | [M-sw-drop-setup] |
| **Specify:** Drop height / Velocity at impact | NOT CONFIRMED | — | SW | [M-sw-drop-setup] |
| **Height:** From centroid / From lowest point; then Drop height (body falls from rest, v = (2gh)^½) | — | length (unit selectable) | SW | [M-sw-drop-setup] |
| **Velocity at Impact:** Impact velocity reference (edge, ref. plane or planar face; reverse button) + Velocity magnitude | — | velocity | SW | [M-sw-drop-setup] |
| **Gravity:** Gravity reference (edge/plane/face; reverse) + Gravity magnitude. Required even when velocity is given; stays constant after impact | NOT CONFIRMED | accel. | SW | [M-sw-drop-setup] |
| **Target:** Target orientation = Normal to gravity / Parallel to ref. plane (+ Target orientation reference) | NOT CONFIRMED | — | SW | [M-sw-drop-setup] |
| Friction coefficient (model vs. impact plane) | NOT CONFIRMED | — | SW | [M-sw-drop-setup] |
| **Target Stiffness:** Rigid target / Flexible target → Unit, Normal stiffness (per unit area), Tangential stiffness (per unit area), Mass density, Target thickness | — | stiffness/area, density, length | SW | [M-sw-drop-setup] |
| **Contact Damping:** Critical Damping Ratio (0.05 = 5 %), only for No-penetration contact between bodies | NOT CONFIRMED | ratio | SW | [M-sw-drop-setup], [M-sw-drop-contact] |
| **Result Options:** Solution time after impact (asked in microseconds; excludes free fall) | 3L/Ve, L = largest model box size, Ve = √(E/ρ) of a typical material | µs | SW | [M-sw-drop-results], [M-sw-drop-after] |
| Save results starting from | 0 (= first impact) | µs | SW | [M-sw-drop-results] |
| No. of plots (all nodes, uniform over saving window); Sensor list (vertices/points for refined graphs); No. of graph steps per plot | NOT CONFIRMED | — | SW | [M-sw-drop-results] |
| Study Properties: Large displacement | On (forced on if any von Mises plastic material) | — | SW | [M-sw-drop-options], [M-sw-drop-mat] |
| Materials: linear elastic isotropic or bilinear von Mises plasticity | — | — | SW | [M-sw-drop-mat] |
| Component contact: Bonded / Allow penetration; local sets add No penetration + friction (2021 rename: No Penetration → **Contact**, Allow Penetration → **Free**) | — | — | SW | [M-sw-drop-contact], [M-sw-wn2021-terms] |
| **Drop Height** object (Initial Conditions): Input Type, Define By = Drop Height / Impact Velocity, Drop Height or Impact Velocity, Coordinate System, Direction; scoped to bodies | — | length / velocity | Ansys Explicit | [M-ans-dropheight] |
| **Drop Test Wizard** p.1: Target Rotation (X), Drop Rotation (X/Y/Z) about centre of mass, Define By, Drop Height / Impact Velocity; p.2: Frictional Behavior (Frictional/Frictionless), Friction Coefficient, Dynamic Coefficient | — | deg, length, velocity | Ansys Explicit / LS-DYNA | [M-ans-dtw] |
| Wizard automatics: drop is always −Y; target = 2.5 × longest bbox side, placed touching at first contact point, Fixed Support on target; Standard Earth Gravity; End Time = time to travel 10 % of own length at impact speed | auto | — | Ansys | [M-ans-dtw] |
| LS-DYNA deck: `*RIGIDWALL_PLANAR` (optionally `_FORCES`) + `*INITIAL_VELOCITY` / `*INITIAL_VELOCITY_NODE` | — | model units | LS-DYNA examples | [M-dyna-planar], [M-dyna-forces] |

**(b) Not applicable / do not show**
- Fixtures and user external loads — "The program calculates impact and gravity loads automatically. No other loads or restraints are allowed." — [M-sw-drop-studies]
- Shell bodies — "solid parts and assemblies only. Shells are not supported." — [M-sw-drop-howto]
- Node-to-node contact — not allowed in drop tests — [M-sw-drop-contact]
- Solver choice / time step — explicit integration with automatic critical time step, no user time step field — [M-sw-drop-studies], [M-sw-drop-options]
- Rotation before impact and free-fall phase — not simulated (body translates rigidly until first contact; solution time excludes the fall) — [M-sw-drop-studies], [M-sw-drop-after]
- "Will it break?" — not predicted automatically (no fracture/separation of bonded parts) — [M-sw-drop-studies]
- Air resistance — ignored in Ansys height→velocity conversion (valid to ~5 m) — [M-ans-dtw]
- Ansys note: a Fixed Support does exist, but on the generated TARGET, never on the dropped part — [M-ans-dtw]

**(c) Results / tools**
- Contour plots of stress, strain, displacement, deformation at the saved instants; time-history graphs (stress, displacement, velocity, acceleration) at pre-selected vertices/points; list stresses, strains, displacements, contact/friction forces; probe; report — [M-sw-drop-howto], [M-sw-drop-view]
- Energy balance monitored, run stops on divergence; energy is lost only via friction, damping, plasticity (elastic + μ = 0 bounces forever) — [M-sw-drop-studies], [M-sw-drop-contact]
- Ansys wizard adds Total Deformation, Equivalent Plastic Strain, Total Acceleration (LS-DYNA: only Total Deformation + Total Acceleration) — [M-ans-dtw]

**GUI note:** Drop-test tree = Parts, Connections, **Setup**, **Result Options**, Mesh, Results — no Fixtures/External Loads folders. Offer height (centroid/lowest point) vs impact velocity, gravity vector, target orientation, rigid/flexible target, friction, critical damping ratio, and pre-fill solution time with 3L/Ve.

[M-sw-drop-setup]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_DROP_TEST_SETUP.htm
[M-sw-drop-studies]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Drop_Test_Studies.htm
[M-sw-drop-options]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_DROP_TEST_OPTIONS.htm
[M-sw-drop-results]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_DROP_TEST_OUTPUT.htm
[M-sw-drop-after]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Solution_After_Impact.htm
[M-sw-drop-mat]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Materials.htm
[M-sw-drop-contact]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Contact.htm
[M-sw-wn2021-terms]: https://help.solidworks.com/2021/English/WhatsNew/c_wn2021_simulation_terminology_updates.htm
[M-sw-drop-howto]: https://help.solidworks.com/2024/english/SolidWorks/cworks/t_Performing_Drop_Test_Analysis.htm
[M-sw-drop-view]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Viewing_Results_contour_studies.htm
[M-ans-dropheight]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/mech_obj/ds_drop_height_o_r.html
[M-ans-dtw]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/exd_ag/exd_ag_setting_params_dtw.html
[M-dyna-planar]: https://lsdyna.ansys.com/planar/
[M-dyna-forces]: https://lsdyna.ansys.com/forces/

### 1.2 Linear static

**References:** SOLIDWORKS Simulation 2024 Static study; Ansys Mechanical 2024 R2 Static Structural; COMSOL briefly.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Fixtures (Standard): Fixed Geometry, Roller/Slider, Fixed Hinge | — | — | SW | [M-sw-restraint] |
| Fixtures (Advanced): Symmetry, Cyclic Symmetry, Use Reference Geometry, On Flat Faces, On Cylindrical Faces, On Spherical Faces (prescribed non-zero displacements allowed); Bearing Fixture | — | length / angle | SW | [M-sw-restraint], [M-sw-fixtures] |
| External loads: Pressure, Force/Torque, Gravity, Centrifugal, Remote Loads/Mass, Bearing Load, Shrink Fit, Distributed Mass; Temperature and Flow/Thermal effects (imported) | — | N, N·m, Pa, m/s², rad/s… | SW | [M-sw-structloads], [M-sw-temp] |
| At least one load or prescribed displacement required | — | — | SW | [M-sw-structloads] |
| Solver: Automatic / Manual (FFEPlus, Large Problem Direct Sparse, Intel Direct Sparse) | Automatic | — | SW | [M-sw-static-options] |
| Contact penalty stiffness scale factor (linear static only; 1.0 for precise) | NOT CONFIRMED | — | SW | [M-sw-static-options] |
| Options: Large displacement, Compute free body forces, Use inplane effect, Use soft spring to stabilize model, Use inertial relief, Average stresses at mid-nodes, Results folder | off (NOT CONFIRMED) | — | SW | [M-sw-static-options], [M-sw-inplane] |
| Ansys Solver Controls: Large Deflection (Static/Transient), Inertia Relief (linear static only), Weak Springs | NOT CONFIRMED | — | Ansys | [M-ans-solver] |

**(b) Not applicable / do not show**
- Time, time step, damping, initial velocity — static drops inertia and damping terms (F_E = R) — [M-sw-drop-studies]
- Time curves on fixtures/loads — only nonlinear and transient thermal studies define loads vs time — [M-sw-fixloads]
- Thermal BCs (convection, radiation, heat power) — thermal study only; radiation "is used for thermal studies only" — [M-sw-rad]
- Drop-test Setup / Result Options folders — drop test only — [M-sw-drop-studies]

**(c) Results / tools**
- Stress plot: component list (von Mises, principal, normal/shear…), shell Top/Bottom/Membrane/Bending, beam stresses, envelope, symmetric display; Deformed shape Automatic / True scale / User defined — [M-sw-stressplot]
- Factor of Safety wizard (static only): Step 1 criterion = Max von Mises, Max shear (Tresca), Mohr-Coulomb, Max normal, Automatic (composites: Tsai-Hill, Tsai-Wu, Max stress); Step 2 limit = yield / ultimate / user × multiplication factor; Step 3 FOS distribution or areas below FOS — [M-sw-fos]
- List Result Force (needs "Compute free body forces") — [M-sw-static-options]

**GUI note:** Static = Fixtures + External Loads + Connections + Mesh; no time/damping fields. FOS lives in Results (post-processing), not in setup.

[M-sw-restraint]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_RESTRAINTS.htm
[M-sw-fixtures]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_fixtures.htm
[M-sw-structloads]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Structural_Loads.htm
[M-sw-temp]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_LOAD_TEMPERATURE.htm
[M-sw-static-options]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_PRESTATIC_OPTIONS.htm
[M-sw-inplane]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Use_Inplane_Effect.htm
[M-ans-solver]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_Solver_Controls.html
[M-sw-drop-studies]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Drop_Test_Studies.htm
[M-sw-fixloads]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Fixtures_and_Loads.htm
[M-sw-rad]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_LOAD_RADIATION.htm
[M-sw-stressplot]: https://help.solidworks.com/2024/english/SolidWorks/cworks/HIDD_HELP_STRESSPLOTTYPE.htm
[M-sw-fos]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_DESIGNCHECK.htm

### 1.3 Frequency (modal)

**References:** SOLIDWORKS Frequency study; Ansys Modal; COMSOL Eigenfrequency.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Number of frequencies | 5 (lowest five) | — | SW | [M-sw-freq-options] |
| Upper bound frequency (0 = use number of frequencies; FFEPlus only) | 0 | Hz | SW | [M-sw-freq-options] |
| Calculate frequencies closest to (frequency shift; Intel Direct Sparse only) | off | Hz | SW | [M-sw-freq-options] |
| Decouple the mixed free body modes | off (NOT CONFIRMED) | — | SW | [M-sw-freq-options] |
| Use inplane effect (loads change stiffness); Use soft spring; Solver Automatic/Manual (Intel Direct Sparse, FFEPlus); Export mode shape data | — | — | SW | [M-sw-freq-options] |
| Material density (required) | — | kg/m³ | SW | [M-sw-freq-input] |
| Restraints and loads optional (unrestrained → 6 rigid-body modes at 0 Hz, FFEPlus adds them automatically) | — | — | SW | [M-sw-freq-input], [M-sw-rbm] |
| Max Modes to Find; Limit Search to Range (Min/Max) | 6; No | —, Hz | Ansys | [M-ans-modal] |
| Desired number of eigenfrequencies; Search for eigenfrequencies around shift | 6; 0 | —, Hz | COMSOL 6.3 | [M-comsol-eig] |

**(b) Not applicable / do not show**
- Loads are not required; if present they only matter through stiffening (Intel Direct Sparse) — [M-sw-freq], [M-sw-freq-options]
- Node-to-node and surface contact — "not supported" — [M-sw-freq-input]
- Factor of Safety wizard — static studies only — [M-sw-fos]
- Physical amplitude/stress from mode shapes — mode shapes are mass-normalised profiles only — [M-sw-freq-output]

**(c) Results / tools**
- Mode Shape/Amplitude plots (X, Y, Z or resultant), animation; List Resonant Frequencies; List Mass Participation; Frequency Response Graph (frequency vs mass participation) — [M-sw-freq-output]

**GUI note:** Show "Number of frequencies = 5" (SW convention) and a frequency-shift field; do not demand fixtures; label mode-shape displacement as normalised.

[M-sw-freq-options]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_PREFREQ_OPTIONS.htm
[M-sw-freq]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Frequency_Analysis.htm
[M-sw-freq-input]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Required_Input_for_Frequency_Analysis.htm
[M-sw-freq-output]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Output_of_Frequency_Analysis.htm
[M-sw-rbm]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Rigid_Body_Modes.htm
[M-ans-modal]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_options_modal.html
[M-comsol-eig]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_solver.36.024.html
[M-sw-fos]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_DESIGNCHECK.htm

### 1.4 Buckling (linearised)

**References:** SOLIDWORKS Buckling study; Ansys Eigenvalue Buckling; COMSOL Linear Buckling.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Number of buckling modes | 1 ("calculates only the lowest mode by default") | — | SW | [M-sw-buck-howto] |
| Solver: Automatic / Intel Direct Sparse / FFEPlus; Use soft spring; Results folder; Flow/Thermal Effects tab | Automatic | — | SW | [M-sw-buck-options] |
| Loads: at least one load required; restraints to stabilise; density is a required material property | — | — | SW | [M-sw-buck-howto] |
| Max Modes to Find; Keep Pre-Stress Load-Pattern (nonlinear prestress); Include Negative Load Multiplier | NOT CONFIRMED; Yes; NOT CONFIRMED | — | Ansys | [M-ans-buck], [M-ans-solver] |
| Desired number of buckling modes; Include geometric nonlinearity | NOT CONFIRMED (a COMSOL blog says 1); off | — | COMSOL 6.3 | [M-comsol-buck], [M-comsol-buck-blog] |

**(b) Not applicable / do not show**
- Contact other than Free and Bonded — not allowed — [M-sw-buck-howto]
- Offset/remote (eccentric) loads — not considered in linearised buckling → use nonlinear — [M-sw-buck]
- Plasticity / post-buckling path — nonlinear study only — [M-sw-buck]
- Stress FOS wizard — static only; buckling reports a load factor instead — [M-sw-fos], [M-sw-bfs]

**(c) Results / tools**
- List Buckling Load Factors; mode-shape displacement plots UX/UY/UZ/URES (normalised); Deformation plot with the mode's critical load factor displayed — [M-sw-buck-howto], [M-sw-buck-output]
- BFS interpretation table: >1 no buckling; 0–1 buckling; negative = buckles only if all loads reversed; buckling load = applied loads × BFS — [M-sw-bfs]

**GUI note:** Default 1 mode; require ≥1 load; restrict contact list to Bonded/Free; result headline is the load factor, not stress.

[M-sw-buck-options]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_PREBUCK_OPTIONS.htm
[M-sw-buck]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Linearized_Buckling_Analysis.htm
[M-sw-buck-howto]: https://help.solidworks.com/2024/english/SolidWorks/cworks/t_Performing_Buckling_Analysis.htm
[M-sw-buck-output]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Output_of_Linearized_Buckling_Analysis.htm
[M-sw-bfs]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Buckling_Load_Factor.htm
[M-ans-buck]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_options_buckling.html
[M-comsol-buck]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_solver.36.069.html
[M-comsol-buck-blog]: https://www.comsol.com/blogs/new-functionality-for-buckling-analysis-in-comsol-multiphysics

### 1.5 Thermal (steady state / transient, phase change, element death)

**References:** SOLIDWORKS Thermal study; Ansys Mechanical thermal + MAPDL thermal guide + Fluent; COMSOL Heat Transfer Module.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Solution type: Steady State / Transient | NOT CONFIRMED | — | SW | [M-sw-th-opt] |
| Transient: Total time; Time increment (solution at Δt, 2Δt … T) | 1.0 s; 0.1 s | s | SW | [M-sw-th-opt] |
| Initial temperatures from thermal study (+ time step); otherwise Initial temperature via Temperature PM — required on all parts for transient | — | K/°C/°F | SW | [M-sw-th-opt], [M-sw-temp] |
| Include fluid convection effects from Flow Simulation (.fld) | off | — | SW | [M-sw-th-opt] |
| Solver: Automatic / Intel Direct Sparse / FFEPlus | Automatic | — | SW | [M-sw-th-opt] |
| Advanced: Convergence tolerance; Under-relaxation factor (Automatic / Fixed) | Automatic | — | SW | [M-sw-th-adv] |
| Material: thermal conductivity (steady); + density, specific heat (transient); temperature-dependent allowed | — | W/(m·K), kg/m³, J/(kg·K) | SW | [M-sw-th-howto], [M-sw-th-types] |
| Temperature (vertices/edges/faces/components) | — | temp | SW | [M-sw-th-bc] |
| Convection: film coefficient + bulk temperature (temperature/time curves allowed) | — | W/(m²·K), temp | SW | [M-sw-th-bc], [M-sw-conv] |
| Radiation: surface-to-ambient (surrounding temperature, emissivity, view factor) or surface-to-surface (open/closed system) | — | temp, — | SW | [M-sw-th-bc], [M-sw-rad] |
| Heat flux (power/area); Heat power (value applied to EACH selected entity) | — | W/m², W | SW | [M-sw-th-bc] |
| Thermostat (transient only): sensor vertex + temperature range switching heat power/flux on/off | — | temp | SW | [M-sw-thermostat] |
| Thermal contact resistance between faces | — | m²·K/W | SW | [M-sw-th-howto] |
| Initial Temperature: Uniform (default) / Non-Uniform (from upstream thermal) | 22 °C | °C | Ansys | [M-ans-inittemp] |
| Default nodes: Solid, Thermal Insulation (default BC), Initial Values T | 293.15 K | K | COMSOL 6.3 | [M-comsol-hts], [M-comsol-init] |

**Phase change / melting**

| Product | How it is represented (inputs) | Source |
|---|---|---|
| SOLIDWORKS Simulation | No latent-heat or melting-point field in the thermal options/BC pages reviewed; the official tutorial "Thermal Analysis with Phase Change" is a transient study that models melting through a **temperature-dependent specific heat** curve. (Tutorial body is not machine-readable; seen via search index — treat as NOT CONFIRMED in detail.) | [M-sw-pc-tut], [M-sw-th-opt] |
| COMSOL | **Phase Change Material** subnode (under Solid / Fluid / Porous): Phase transition function Heaviside (default) / Linear / User defined; T_pc,1→2 = 273.15 K; Transition interval ΔT_1→2 = 10 K (>0); Latent heat L_1→2 = 333 kJ/kg; up to 5 transitions; per-phase Material, k_i, Cp_i (4200 J/(kg·K) default). Apparent heat capacity method; α = volume fraction of the next phase. Stefan condition alternative: Phase Change Interface node (boundary). Post-processing variable names: NOT CONFIRMED | [M-comsol-pcm], [M-comsol-ahc] |
| Ansys MAPDL / Mechanical thermal | Nonlinear transient thermal with **Enthalpy vs temperature** material data; small time step + automatic time stepping; line search recommended | [M-ans-phase] |
| Ansys Fluent | Solidification & Melting model: Mushy Zone Parameter (10⁴–10⁷ recommended), Pure Solvent Melting Heat (>0 required), Solidus / Liquidus Temperature; energy equation switched on automatically | [M-flu-melt] |

**Element death ("birth and death")**
- Ansys Mechanical **Element Birth and Death** object (Environment > Conditions): scope bodies or elements; per load step Status = Alive/Dead (default Alive); killed elements stay in the mesh with stiffness/conductivity × severe reduction factor, loads zeroed, strains reset; Large Deflection On recommended; available in Static/Transient Structural, Steady-State/Transient Thermal, Thermal-Electric, Electric, Coupled Field — [M-ans-ebd]

**(b) Not applicable / do not show**
- Fixtures and structural loads — the Fixture PM is for "static, frequency, buckling, dynamic and nonlinear studies" — [M-sw-fixtures]
- Total time, time increment, thermostat, initial temperature, density and specific heat in **steady state** — transient-only inputs — [M-sw-th-types], [M-sw-thermostat]
- Stress/displacement results — thermal output is TEMP, GRADX/Y/Z/N, HFLUXX/Y/Z/N (+ heat power/energy list); thermal stress = import temperatures into a static study (Flow/Thermal Effects) — [M-sw-th-out], [M-sw-temp]

**(c) Results / tools**
- Thermal plots TEMP / GRAD* / HFLUX*; List Thermal; Heat Power/Energy listing (energy for transient only); probe graphs vs time for transient — [M-sw-th-out], [M-sw-th-howto]
- COMSOL PCM example plots temperature profiles that plateau at the melting point (latent heat on vs off) — [M-comsol-pcm-model]

**GUI note:** Hide time fields unless Transient; require initial temperature for transient; no Fixtures folder; phase change = either temperature-dependent Cp (SW style) or COMSOL-style PCM block (T_pc, ΔT, L, phase-1/phase-2 materials).

[M-sw-th-opt]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_PRETHERMAL_OPTIONS.htm
[M-sw-th-adv]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_PRETHERMAL_ADVANCED.htm
[M-sw-th-howto]: https://help.solidworks.com/2024/english/SolidWorks/cworks/t_Performing_Thermal_Analysis.htm
[M-sw-th-types]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Types_of_Heat_Transfer_Analysis.htm
[M-sw-th-out]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Output_of_Thermal_Analysis.htm
[M-sw-th-bc]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Summary_of_Thermal_Boundary_Conditions.htm
[M-sw-thermostat]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Thermostat.htm
[M-sw-temp]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_LOAD_TEMPERATURE.htm
[M-sw-conv]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_LOAD_CONVECTION.htm
[M-sw-rad]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_LOAD_RADIATION.htm
[M-sw-fixtures]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_fixtures.htm
[M-sw-pc-tut]: https://help.solidworks.com/2025/English/simconntutorial/Thermal_Analysis_with_Phase_Change.htm
[M-ans-inittemp]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/mech_obj/ds_initial_temp_o_r.html
[M-ans-phase]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/ans_the/Hlp_G_THE3_9.html
[M-flu-melt]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_ug/flu_ug_sec_melt_inputs_steps.html
[M-ans-ebd]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_element_controls.html
[M-comsol-pcm]: https://doc.comsol.com/6.3/doc/com.comsol.help.heat/heat_ug_ht_features.09.036.html
[M-comsol-ahc]: https://doc.comsol.com/6.3/doc/com.comsol.help.heat/heat_ug_theory.07.024.html
[M-comsol-pcm-model]: https://doc.comsol.com/5.6/doc/com.comsol.help.models.ssf.phase_change/phase_change.html
[M-comsol-hts]: https://doc.comsol.com/6.3/doc/com.comsol.help.heat/heat_ug_interfaces.08.31.html
[M-comsol-init]: https://doc.comsol.com/6.3/doc/com.comsol.help.heat/heat_ug_ht_features.09.019.html

### 1.6 Nonlinear (static + dynamic; plasticity, large displacement/strain)

**References:** SOLIDWORKS Simulation 2024 Nonlinear study (primary); Ansys Mechanical 2024 R2 Static/Transient Structural; COMSOL 6.3 plasticity (brief). "—" = no default stated on the cited page.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Study: Nonlinear → Static / Dynamic (time is pseudo in static, real in dynamic, creep, viscoelastic) | — | — | SW | [A-sw-nl-ovw] |
| Stepping: Start time, End time | — (help examples run 0 → 1 s) | s | SW | [A-sw-nl-sol] |
| Time increment → Automatic (autostepping): Initial time increment, Min, Max, No. of adjustments | Min 1e-8 s; Max = End time (force/disp. control) | s | SW | [A-sw-nl-sol] |
| Time increment → Fixed | 10 steps | s | SW | [A-sw-nl-sol] |
| Save data for restarting the analysis / Restart | — | — | SW | [A-sw-nl-sol] |
| Geometry nonlinearity: Use large displacement formulation; Update load direction with deflection; Large strain option | — | — | SW | [A-sw-nl-sol] |
| Keep bolt pre-stress; Compute free body forces | — | — | SW | [A-sw-nl-sol] |
| Solver: Automatic / Intel Direct Sparse / FFEPlus / Large Problem Direct Sparse | Automatic | — | SW | [A-sw-nl-sol] |
| Method → Control: Force / Displacement / Arc length (dynamic: Force only) | — | — | SW | [A-sw-nl-adv] |
| Method → Iterative: Newton-Raphson (NR) / Modified NR (MNR) | — (NR recommended for von Mises plasticity) | — | SW | [A-sw-nl-adv] [A-sw-vm] |
| Method → Integration (dynamic: implicit Newmark-Beta or Wilson-Theta) | — | — | SW | [A-sw-nl-adv] [A-sw-nl-dyn] |
| Displacement control: vertex/ref. point, component UX/UY/UZ (RX/RY/RZ shells only), displacement-vs-time curve | — | length | SW | [A-sw-nl-adv] |
| Arc length: Max load pattern multiplier; Max displacement; Max number of arc steps; Initial arc length multiplier | 1.0E8; —; 50; 1.0 | — | SW | [A-sw-nl-adv] |
| Step/Tolerance: Do equilibrium iteration every; Max equilibrium iterations; Convergence tolerance; Max increment strain; Singularity elimination factor (0-1) | singularity 1 ("normal"); others — | — | SW | [A-sw-nl-adv] |
| Show intermediate results up to current iteration | — | — | SW | [A-sw-nl-adv] |
| Material models (nonlinear only): Nonlinear Elastic, von Mises / Tresca plasticity (kinematic & isotropic), Drucker-Prager, Mooney-Rivlin / Ogden / Blatz-Ko hyperelastic, Viscoelastic, Nitinol | — | — | SW | [A-sw-nl-ovw] [A-sw-nl-sol] |
| von Mises bilinear: Elastic modulus, Yield strength, Tangent modulus; multilinear: stress-strain curve (1st point = yield; only NUXY then read from table) | — | Pa | SW | [A-sw-vm] |
| Hardening factor RK: 0 = isotropic, 1 = kinematic | — | — | SW | [A-sw-vm] [A-sw-tresca] |
| Loads/fixtures: Variation with time → Curve (time-curve dialog) under force control | — | — | SW | [A-sw-nl-sol] [A-sw-nl-ovw] |
| Result options: For all solution steps / For specified solution steps; locations for graphs | last step only saved by default | — | SW | [A-sw-nl-ovw] [A-sw-nl-res] |
| Damping (nonlinear dynamic): Rayleigh Alpha, Beta | — | — | SW | [A-sw-damp] |
| Large Deflection (On/Off) | — (NOT CONFIRMED) | — | Ansys | [A-ans-solver] |
| Number of Steps, Step End Time, Auto Time Stepping (Program Controlled / On / Off), Define By Time / Substeps, Initial/Min/Max Substeps | Program Controlled; nonlinear static 1 / 1 / 10 substeps | — | Ansys | [A-ans-step] |
| Weak Springs (Program Controlled / On / Off) | — | — | Ansys | [A-ans-solver] |
| Hardening: perfect plasticity; isotropic Linear, Ludwik, Johnson-Cook, Swift, Voce, Hockett-Sherby, Hardening function; kinematic Linear (Prager), Armstrong-Frederick, Chaboche | — | — | COMSOL | [A-comsol-plast] |

**(b) Not applicable / do not show**
- Arc length: Start/End time are not used and no time curves are used; Time increment only seeds the arc-length step — [A-sw-nl-sol] [A-sw-nl-ovw]
- Displacement control: only the controlling DOF's curve is used; with contact it needs Intel Direct Sparse + surface-to-surface contact — [A-sw-nl-ovw] [A-sw-nl-adv]
- Nonlinear dynamic: Force control only; the "Max" time step is ignored (reset to the initial increment) — [A-sw-nl-adv] [A-sw-nl-sol]
- Nonlinear static: inertia and damping are not considered, so damping/initial velocity/mass-participation inputs do not belong there — [A-sw-nl-ovw]
- Linear static: only linear isotropic/orthotropic materials, so plasticity/hyperelastic/viscoelastic must not be offered — [A-sw-nl-ovw]
- Drop test: only bilinear plasticity is used (a multilinear curve is ignored); thermo-plasticity is not available for shells — [A-sw-vm]
- Component-level "Contact" is not available in nonlinear studies (use local contact sets) — [A-sw-comp-int]
- Large strain only for Nonlinear elastic, von Mises plasticity, Nitinol, viscoelastic, hyperelastic — [A-sw-nl-sol]
- Ansys: hyperelastic materials require Large Deflection = On — [A-ans-solver]

**(c) Results / tools**
- Plots at any saved solution step; response graph vs (pseudo-)time at selected locations — [A-sw-nl-ovw]
- Live intermediate result plot while solving — [A-sw-nl-adv]
- List Result Force → Free body force per solution step — [A-sw-nl-sol]
- Convergence Diagnostic Plot (regions with contact-convergence trouble) — [A-sw-local-int]

**GUI note:** Gate the time widgets on Control method (hide Start/End for Arc length, hide Max step for dynamic). Keep "Large displacement" and "Large strain" as separate checkboxes. Offer plasticity models only in Nonlinear (bilinear only in Drop Test).

[A-sw-nl-ovw]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_nonlinear_static_analysis_overview.htm
[A-sw-nl-sol]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_NONLINEAR_SOLUTION.htm
[A-sw-nl-adv]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_NONLINEAR_ADVANCE.htm
[A-sw-nl-dyn]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Nonlinear_Dynamic_Studies.htm
[A-sw-nl-res]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_NONLIN_RES_OPTIONS.htm
[A-sw-vm]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_plasticity_von_mises_model.htm
[A-sw-tresca]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Plasticity_Tresca_Model.htm
[A-sw-damp]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_MODAL_DAMPING.htm
[A-sw-comp-int]: https://help.solidworks.com/2024/english/SolidWorks/cworks/ID_HELP_WELDS_CONTACT.htm
[A-sw-local-int]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_FIND_CONTACT_SETS.htm
[A-ans-step]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_Step_Controls.html
[A-ans-solver]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_Solver_Controls.html
[A-comsol-plast]: https://doc.comsol.com/6.3/doc/com.comsol.help.sme/sme_ug_theory.06.033.html

### 1.7 Fatigue

**References:** SOLIDWORKS Simulation 2024 Fatigue study (primary); Ansys Mechanical 2024 R2 Fatigue Tool. "—" = no default stated on the cited page.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Event kind: Constant amplitude / Variable amplitude (cannot be mixed); also Harmonic and Random Vibration event types | — | — | SW | [A-sw-fat-opt] [A-sw-fat-events] |
| Add Event (Constant): No. of Cycles | — | cycles | SW | [A-sw-fat-ev] |
| Loading Type: Fully reversed (LR=-1) / Zero-based (LR=0) / Loading ratio (R) / Find Cycle Peaks (up to 40 load cases) | — | — | SW | [A-sw-fat-ev] |
| Study Association table: Study, Scale, Step (static study, or a solution step of a nonlinear or modal-time-history study; same mesh) | — | — | SW | [A-sw-fat-ev] |
| Add Event (Variable): Get Curve (load history, SAE samples), Study, Scale, Number of Repeats | — | — | SW | [A-sw-fat-evvar] |
| Constant amplitude event interaction: Random interaction / No interaction | — | — | SW | [A-sw-fat-opt] |
| No. of Bins for rainflow counting (max 200); Filter load cycles below | — | —; % of max range | SW | [A-sw-fat-opt] |
| Computing alternating stress using: Stress intensity (P1-P3) / Equivalent (von Mises) / Max. absolute principal (P1) | — | — | SW | [A-sw-fat-opt] |
| Shell Face: Top / Bottom | — | — | SW | [A-sw-fat-opt] |
| Mean stress correction: None / Goodman / Gerber / Soderberg | — | — | SW | [A-sw-fat-opt] |
| Fatigue strength reduction factor (Kf), 0-1, divides alternating stress | — | — | SW | [A-sw-fat-opt] |
| Infinite life | — | cycles | SW | [A-sw-fat-opt] |
| Material → Fatigue SN Curves tab: Interpolate Log-log / Semi-log / Linear; Source: Define (up to 10 curves, each with Stress Ratio R, units, N-S table, File import) / Derive from material elastic modulus (ASME Austenitic or Carbon Steel curves) / Define fatigue S-N equation (Basquin B, m) | — | — | SW | [A-sw-sn-tab] [A-sw-sn] |
| Result Options: Whole model / Surface only; Matrix chart locations | — | — | SW | [A-sw-fat-res] |
| Fatigue Strength Factor (Kf) | 1 (range 0.01-1) | — | Ansys | [A-ans-fat-opt] |
| Loading Type: Zero-Based / Fully Reversed / Ratio / History Data / Non-Proportional; Scale Factor | — | — | Ansys | [A-ans-fat-opt] |
| Analysis Type: Stress Life / Strain Life; Mean Stress Theory (SL): None / Goodman / Soderberg / Gerber / ASME Elliptical / Mean Stress Curves; (EN): None / Morrow / SWT | None | — | Ansys | [A-ans-fat-opt] |
| Stress Component (components, von Mises, Signed von Mises, ...) | — | — | Ansys | [A-ans-fat-opt] |
| Bin Size; Use Quick Rainflow Counting; Infinite Life (History Data); Exposure Duration (random/harmonic) | Exposure Duration 1 s | — | Ansys | [A-ans-fat-opt] |
| Method Selection (random vibration): Narrow Band / Steinberg / Wirsching | Steinberg | — | Ansys | [A-ans-fat-opt] |

**(b) Not applicable / do not show**
- No fixtures or loads are defined in the fatigue study: events reference stress results of static studies or of nonlinear / modal-time-history solution steps; the reference study is run automatically if it has no results — [A-sw-fat-perf] [A-sw-fat-ev]
- Constant and variable amplitude events cannot be mixed in one study — [A-sw-fat-opt]
- Rainflow bins/filter and Matrix Charts only for variable amplitude events — [A-sw-fat-opt] [A-sw-fat-matrix]
- Mean stress correction is used only if all S-N curves are at R = -1; several R-curves are interpolated with no correction — [A-sw-fat-opt]
- Scale cannot be applied to nonlinear reference studies; variable-amplitude scaling is invalid if the static study has contact or large displacement — [A-sw-fat-ev] [A-sw-fat-evvar]
- Unsupported: events from static studies with composite shells, or beam-only studies; the Fatigue Check Plot is not available for composite shells or beams — [A-sw-fat-perf] [A-sw-fat-check]
- Life, Load Factor and FOS plots only when the study has a single event — [A-sw-fat-plot] [A-sw-fat-plots]
- Basquin S-N equation only for fatigue based on random-vibration results — [A-sw-sn-tab]
- Ansys: Bin Size / Quick Rainflow / Infinite Life only with History Data; Exposure Duration only for random/harmonic — [A-ans-fat-opt]

**(c) Results / tools**
- Damage (% of life consumed; 100 % = failure), Life (cycles; blocks for variable amplitude), Load Factor, Biaxiality Indicator (-1 pure shear ... +1 pure biaxial); Life (time to failure) and Damage over event duration for random vibration — [A-sw-fat-plot]
- Factor of Safety plot (single event) — [A-sw-fat-plots]
- List Fatigue Results; Matrix Charts: Rainflow matrix / Damage matrix at worst-damage or predefined location; 2D/3D rainflow plot of the input history — [A-sw-fat-perf] [A-sw-fat-matrix]
- Fatigue Check Plot on a static study (surface finish / loading / size factors; FS(material) = ½ tensile strength; red/green verdict) — [A-sw-fat-check]
- Ansys contours: Life, Damage, Safety Factor (max 15), Biaxiality Indication, Equivalent Alternating Stress; graphs: Rainflow Matrix, Damage Matrix, Fatigue Sensitivity, Hysteresis — [A-ans-fat-res]

**GUI note:** Treat fatigue as a post-process on other studies. The tree shows Parts (S-N curve on the material) and Loading (an event table); there are no fixture or load editors. R-ratio, Kf and the mean-stress correction belong in study properties or the event.

[A-sw-fat-opt]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_PREFATIGUE_OPTIONS.htm
[A-sw-fat-perf]: https://help.solidworks.com/2024/english/SolidWorks/cworks/t_Performing_Fatigue_Analysis.htm
[A-sw-fat-events]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Fatigue_Events.htm
[A-sw-fat-ev]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_FATIGUE_ADD_EVENT.htm
[A-sw-fat-evvar]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_FATIGUE_ADD_EVENT_VARIABLE.htm
[A-sw-sn]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_SN_Curve.htm
[A-sw-sn-tab]: https://help.solidworks.com/2024/english/SolidWorks/cworks/HIDD_DLG_MATEDITTAB_FATIGUESNCURVES.htm
[A-sw-fat-res]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_FATIGUE_OUTPUT_OPTIONS.htm
[A-sw-fat-matrix]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_FATIGUEDAMAGECHART.htm
[A-sw-fat-plot]: https://help.solidworks.com/2024/english/SolidWorks/cworks/HIDD_HELP_FATIGUEPLOT.htm
[A-sw-fat-plots]: https://help.solidworks.com/2025/english/SolidWorks/cworks/c_Fatigue_Plots.htm
[A-sw-fat-check]: https://help.solidworks.com/2024/english/SolidWorks/cworks/HIDD_FATIGUE_CHECK_PLOT.htm
[A-ans-fat-opt]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_Fatigue_Options.html
[A-ans-fat-res]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_Fatigue_Results.html

### 1.8 Linear dynamic (modal time history, harmonic, random vibration, response spectrum)

**References:** SOLIDWORKS Simulation 2024 Linear Dynamic study (primary); Ansys Mechanical 2024 R2 Harmonic Response / Response Spectrum / damping controls. "—" = no default stated.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Linear Dynamic → Options: Modal Time History / Harmonic / Random Vibration / Response Spectrum | — | — | SW | [A-sw-mth-perf] [A-sw-dyn-loads] |
| Frequency Options tab: Number of Frequencies; Upper Bound Frequency | 5; 0 (= use the count) | —; Hz | SW | [A-sw-freq-opt] [A-sw-harm-opt] |
| Global Damping: Modal (ratio per mode, or Compute from material damping MDAMP) / Rayleigh (Alpha, Beta) / Composite modal | — | ratio | SW | [A-sw-damp] [A-sw-damp-eff] |
| MTH Dynamics Options: Start time, End time, Time increment (max 10000 steps) | — | s | SW | [A-sw-mth-perf] |
| MTH: Dead loads from static study + Multiplication factor | — | — | SW | [A-sw-mth-perf] |
| MTH Advanced: Newmark (α=0.5, β=1/4 constant acceleration or 1/6 linear acceleration) / Wilson-Theta (θ ≥ 1.37 unconditionally stable) | — | — | SW | [A-sw-mth] |
| MTH loads: time-varying force/pressure, remote load/mass, initial conditions (u, v, a at t = 0), uniform/selected base excitation (a, v or u vs time; up to 10000 curve points) | — | — | SW | [A-sw-dyn-loads] [A-sw-mth-perf] |
| Harmonic Options: Units (Hz or rad/s), Lower limit, Upper limit | — | Hz | SW | [A-sw-harm-opt] |
| Harmonic Advanced: No. of points for each frequency; Bandwidth around each frequency; Interpolation Logarithmic / Linear; Include extra frequencies (max 20); Tolerance to merge | merge 1 % | — | SW | [A-sw-harm-adv] |
| Harmonic loads: peak amplitudes vs frequency (force, pressure, base excitation) | — | — | SW | [A-sw-dyn-loads] |
| Random Vibration: Units; Lower limit; Upper limit; Number of frequency points; Correlation Fully correlated / Fully uncorrelated / Partially correlated (Inside radius RMIN, Outside radius RMAX) | 1.0E-11; 1.0E+5 | Hz | SW | [A-sw-rv-opt] |
| Random Advanced: Method Standard / Approximate; Gauss integration order (2 or 3 points); Biasing parameter; Cross-mode cut-off ratio; extra frequencies | Standard recommended | — | SW | [A-sw-rv-adv] |
| Random loads: PSD curves of force, pressure, base excitation | — | — | SW | [A-sw-dyn-loads] |
| Response Spectrum: Mode Combination SRSS / Absolute Sum / CQC / NRL; Cluster Factor; Use material damping ratio; Curve Interpolation Logarithmic / Linear | — | — | SW | [A-sw-rs-opt] |
| Result Options: Displacements and velocities Relative / Absolute; Stress and Reactions → All stress components / Nodal von Mises only (faster); response locations | — | — | SW | [A-sw-res-opt] |
| Harmonic: Step Frequency Spacing Linear / Logarithmic / octave bands / Order Based; Range Minimum / Maximum; Multiple Steps | Linear; Multiple Steps = No | Hz | Ansys | [A-ans-harm-step] |
| Damping Controls: Damping Ratio (DMPRAT), Constant Structural Damping Coefficient (DMPSTR), Rayleigh Alpha/Beta (ALPHAD, BETAD), Eqv. Damping Ratio From Modal | — | — | Ansys | [A-ans-damp] |
| Response Spectrum: Number of Modes To Use (span 1.5 × max spectrum frequency); Spectrum Type Single Point / Multiple Points; Modes Combination Type SRSS / CQC / ROSE | — | — | Ansys | [A-ans-rs] |

**(b) Not applicable / do not show**
- Beams are not supported (solid, shell or mixed mesh only) — [A-sw-mth-perf]
- Only Bonded and Free interactions (no contact, shrink fit, virtual wall) in every linear dynamic study — [A-sw-int-guide]
- Concentrated dampers only for modal time history — [A-sw-damp] [A-sw-damp-eff]
- Response spectrum: base excitation only (no force, pressure, initial conditions) — [A-sw-dyn-loads]
- Time curves only in MTH; harmonic uses amplitude vs frequency; random uses PSD curves — [A-sw-dyn-loads]
- Correlation radii only for Partially correlated, which applies to force/pressure excitation — [A-sw-rv-opt]
- Relative displacement/velocity only with uniform base excitation (selected base excitation is always absolute) — [A-sw-res-opt]
- Material damping ratio is used only for CQC (SW); Ansys: CQC needs non-zero damping and Damping Controls are hidden for SRSS — [A-sw-rs-opt] [A-ans-rs]
- Dead-load superposition is valid only in the linear stress range — [A-sw-mth-perf]

**(c) Results / tools**
- Contours of displacement, velocity, acceleration, stress, strain at a chosen step or extreme values across all steps — [A-sw-mth-perf] [A-sw-dyn-loads]
- Response Graph: vs time (MTH), vs frequency (harmonic), PSD or RMS (random) at nodes or remote-mass CG — [A-sw-harm-perf] [A-sw-rv-perf] [A-sw-dyn-loads]
- List natural frequencies, mass participation factors, stresses, displacements, reaction forces; "Run frequency" only; "Copy to New Dynamic Study" from a frequency study — [A-sw-mth-perf]
- Random vibration stores RMS and PSD stress — [A-sw-res-opt]

**GUI note:** Use one "Linear Dynamic" study with 4 sub-options. Every sub-option needs the Frequency Options tab and a Damping folder. The load editor changes with the sub-option: time curve, amplitude vs frequency, PSD, or spectrum.

[A-sw-mth]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Modal_Time_History_Analysis.htm
[A-sw-mth-perf]: https://help.solidworks.com/2024/english/SolidWorks/cworks/t_Performing_Modal_Time_History_Analysis.htm
[A-sw-harm-perf]: https://help.solidworks.com/2024/english/SolidWorks/cworks/t_Performing_Harmonic_Analysis.htm
[A-sw-rv-perf]: https://help.solidworks.com/2024/english/SolidWorks/cworks/t_Performing_Random_Vibration_Analysis.htm
[A-sw-harm-opt]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_HARMONIC_OPTIONS.htm
[A-sw-harm-adv]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_HARMONIC_ADVANCED_OPTIONS.htm
[A-sw-rv-opt]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_RANDOM_VIBRATION_OPTIONS.htm
[A-sw-rv-adv]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_RANDOM_VIBRATION_ADVANCE_OPTIONS.htm
[A-sw-rs-opt]: https://help.solidworks.com/2024/english/SolidWorks/cworks/HIDD_RESPONSE_SPECTRUM_OPTIONS.htm
[A-sw-damp]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_MODAL_DAMPING.htm
[A-sw-damp-eff]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Damping_Effects.htm
[A-sw-dyn-loads]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Loads_and_Result_Options_for_Dynamic_Analysis.htm
[A-sw-freq-opt]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_PREFREQ_OPTIONS.htm
[A-sw-res-opt]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_NONLIN_RES_OPTIONS.htm
[A-sw-int-guide]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Guidelines_Interaction_Conditions.htm
[A-ans-harm-step]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_step_controls_harmonic.html
[A-ans-damp]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_damping_controls.html
[A-ans-rs]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_response_spectrum_analysis_type.html

### 1.9 Contact (interactions)

**References:** SOLIDWORKS Simulation 2024 interactions (global / component / local) (primary); Ansys Mechanical 2024 R2 contact regions. "—" = no default stated.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Level: Global (top assembly, set in Component Interaction → Global interaction) / Component / Local; precedence local > component > global | — | — | SW | [A-sw-comp-int] [A-sw-int-guide] |
| Local Interactions: Manually select / Automatically find local interactions (Find faces; shell edge-solid/shell face pairs) | — | — | SW | [A-sw-local-int] |
| Type: Contact / Bonded / Free / Shrink Fit / Virtual Wall (thermal: Insulated, Thermal Resistance) | — | — | SW | [A-sw-local-int] [A-sw-int-types] |
| Set 1 (faces, edges, vertices; beam joints/beams for bonded); Set 2 (faces; Target Plane for Virtual Wall); Swap; Self-Contact | — | — | SW | [A-sw-local-int] |
| Gap range for bonding: Automatic / User defined (Maximum Gap) | Component level: 0.01 % of characteristic length | length or % | SW | [A-sw-local-int] [A-sw-comp-int] |
| Gap range to consider contact | 10 % of characteristic length | length or % | SW | [A-sw-local-int] |
| Stabilize the area if the gap is | 1 % of characteristic length | % | SW | [A-sw-local-int] |
| Coefficient of friction (0-1.0; overrides global value in Default Options > Interactions) | — | — | SW | [A-sw-local-int] |
| Contact offset: If gap is less than / Unlimited gap distance | — | length | SW | [A-sw-local-int] |
| Thermal Resistance: Units; Total / Distributed (per unit contact area) (thermal only) | — | unit system selectable | SW | [A-sw-local-int] |
| Virtual Wall: Wall Type Rigid / Flexible; Axial Stiffness, Tangential Stiffness | — | — | SW | [A-sw-local-int] |
| Advanced: Bonding formulation / Contact formulation: Surface to surface / Node to surface | Surface to surface | — | SW | [A-sw-local-int] |
| Component: Enforce common nodes between touching boundaries (bonded; Standard and Curvature-based meshers only) | — | — | SW | [A-sw-comp-int] |
| Static options: Large displacement; Contact penalty stiffness scale factor; Compute free body forces | scale factor 1.0 for a precise solution | — | SW | [A-sw-static-opt] |
| Type: Bonded / No Separation / Frictionless / Rough / Frictional / Forced Frictional Sliding; Friction Coefficient | Bonded | — | Ansys | [A-ans-contact-def] |
| Behavior: Program Controlled / Asymmetric / Symmetric / Auto Asymmetric | Program Controlled | — | Ansys | [A-ans-contact-def] |
| Formulation: Program Controlled / Pure Penalty / Augmented Lagrange / MPC / Normal Lagrange | Program Controlled (MPC for bonded 3D solid/shell; else Augmented Lagrange) | — | Ansys | [A-ans-contact-adv] |
| Normal Stiffness: Program Controlled / Factor / Absolute Value | factor 10 if only Bonded/No Separation; usual range 0.01-10 | — | Ansys | [A-ans-contact-adv] |

**(b) Not applicable / do not show**
- Per study (SW): Contact = static, drop test, nonlinear; Shrink Fit = static, nonlinear; Virtual Wall = static only; Free = static, nonlinear, frequency, buckling, drop test; Insulated/Thermal Resistance = thermal only — [A-sw-int-types]
- Frequency, buckling and all linear dynamic studies: only Bonded and Free; thermal: Bonded, Thermal resistance, Insulated; drop test: Bonded, Free, Contact (node-to-surface only) — [A-sw-int-guide]
- Component-level Contact is not available in nonlinear studies; Self-contact only in static (large displacement) and nonlinear — [A-sw-comp-int] [A-sw-local-int]
- Node-to-node formulation no longer exists (legacy definitions are converted to node-to-surface) — [A-sw-int-guide]
- Contact offset only for Contact/Virtual Wall on solid meshes; automatic bonding gap only for static, frequency, buckling — [A-sw-local-int]
- Nonlinear node-to-surface needs Intel Direct Sparse (otherwise switched to surface-to-surface) — [A-sw-local-int]
- Penalty stiffness scale factor applies to linear static only — [A-sw-static-opt]
- Ansys: Rough is not supported in Explicit Dynamics; Frictional is not supported in Rigid Dynamics (use Forced Frictional Sliding); MPC gives zero contact pressure results — [A-ans-contact-def] [A-ans-contact-adv]

**(c) Results / tools**
- CP: Contact Pressure stress component (derived from nodal stresses) — [A-sw-stress-comp]
- Interaction Viewer before solving: Bonded = red, Contact = purple, Free = green — [A-sw-int-view]
- List Result Force (free body forces from contact, loads, restraints, connectors) — [A-sw-static-opt]
- Convergence Diagnostic Plot — [A-sw-local-int]
- Ansys Contact Tool: Status, Pressure, Penetration, Gap, Frictional Stress, Sliding Distance (pressure only at corner nodes; zero for node-to-surface) — [A-ans-contact-res]

**GUI note:** Filter the interaction-type dropdown by study type (matrix above). Show friction only for Contact, Shrink Fit and Virtual Wall, and thermal resistance only in thermal studies. Ansys auto-detected contacts default to Bonded [A-ans-contact-def]. The SW global default type is NOT CONFIRMED; the help only says to assign the most common type globally [A-sw-int-guide].

[A-sw-local-int]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDH_HELP_FIND_CONTACT_SETS.htm
[A-sw-int-types]: https://help.solidworks.com/2024/english/SolidWorks/cworks/ID_HELP_CONTACT_PAIR.htm
[A-sw-int-guide]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Guidelines_Interaction_Conditions.htm
[A-sw-comp-int]: https://help.solidworks.com/2024/english/SolidWorks/cworks/ID_HELP_WELDS_CONTACT.htm
[A-sw-int-view]: https://help.solidworks.com/2024/english/SolidWorks/cworks/HIDD_Contact_Visualization_Plot.htm
[A-sw-static-opt]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_PRESTATIC_OPTIONS.htm
[A-sw-stress-comp]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Stress_Components.htm
[A-ans-contact-def]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_Contact_Definition.html
[A-ans-contact-adv]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_Contact_Advanced.html
[A-ans-contact-res]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_Contact_Results.html

### 1.10 Composites (layered shells)

**References:** SOLIDWORKS Simulation 2024 composite shells (primary); Ansys Composite PrepPost (ACP) 2024 R2 terminology; COMSOL Layered Material. "—" = no default stated.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Shell Definition → Type: Thin / Thick / Composite (composite = surface geometry only) | — | — | SW | [A-sw-shell-def] |
| Composite Options: Sandwich (forces 3 plies + symmetric); Total Plies (2-50); Symmetric; All Plies Same Material | — | — | SW | [A-sw-shell-def] [A-sw-comp-ovw] [A-sw-comp-def] |
| Composite shell plies table: Thickness, Angle (-90 to 90), Material per ply; Unit; Ply angles relative to ply 1; Ply angle slider | — | length; deg | SW | [A-sw-shell-def] |
| 0° reference: Surface Mapping (U direction = 0°) / Planar mapping; Rotate 0° Reference; per-face Mirror / Rotate Orientation | U = 0° | — | SW | [A-sw-shell-def] [A-sw-comp-idx] |
| Offset: Middle / Top / Bottom surface / Specify Ratio (-0.5 to 0.5) | — | — | SW | [A-sw-shell-def] |
| Save stack to file / Load stack from file (.csv, .txt) | — | — | SW | [A-sw-shell-def] |
| Ply strengths for Tsai-Wu: XT1, XC1, XT2, XC2, XT12 (XC12 taken = XT12) | — | Pa | SW | [A-sw-tsaiwu] |
| Stacking order: ply 1 at bottom face, last ply at top face | — | — | SW | [A-sw-comp-ovw] |
| Fabric (material + thickness), Stackup, Sub-laminate, Oriented Selection Set (reference direction = 0°), Modeling Ply (angle), Element Sets | — | — | Ansys ACP | [A-ans-acp-term] |
| Layered Material table: Layer, Material, Rotation (deg, CCW from laminate axis 1), Thickness (m), Mesh Elements; interface materials ("From layer") | — | deg; m | COMSOL | [A-comsol-layered] |

**(b) Not applicable / do not show**
- Composite shells exist only in static, frequency and buckling studies (no nonlinear, thermal, dynamic or drop test) and never on solid bodies — [A-sw-shell-def]
- Fatigue: events from static studies with composite shells are not supported; the Fatigue Check Plot is not available — [A-sw-fat-perf] [A-sw-fat-check]
- Isotropic FOS criteria (max von Mises, Tresca, Mohr-Coulomb, max normal) do not apply to laminates; use Tsai-Hill / Tsai-Wu / Maximum Stress — [A-sw-comp-ortho]
- The Plane/Axis/Coordinate-system reference for directional stress does not apply to composite shells — [A-sw-stress-plot]
- Sandwich: Total Plies and Symmetric are locked — [A-sw-comp-def]
- Displacement and strain are continuous through the thickness (no per-ply displacement/strain control) — [A-sw-comp-ovw]

**(c) Results / tools**
- Stress per ply (Top/Bottom face of the selected ply), max across all plies (envelope), along ply / cross-ply direction — [A-sw-comp-stress] [A-sw-stress-plot]
- Interlaminar shear ILTXZ, ILTYZ between plies (delamination check) — [A-sw-stress-comp] [A-sw-comp-stress]
- FOS by Tsai-Hill, Tsai-Wu, Maximum Stress (first-ply failure = laminate failure) — [A-sw-comp-fail] [A-sw-tsaiwu]
- Ply-angle stripes preview in the graphics area — [A-sw-comp-ovw]
- Ansys ACP: reserve factor, inverse reserve factor (IRF), margin of safety to first-ply failure; criteria incl. Tsai-Wu, Puck — [A-ans-acp-term]
- COMSOL: failure index (≥ 1 = failure) and safety factor; criteria Tsai-Wu (orthotropic/anisotropic), Hoffman, Tsai-Hill, Azzi-Tsai-Hill, Norris (verification example) — [A-comsol-lshell-fail]

**GUI note:** The layup belongs to the shell definition (per surface body), not to the material. Show a ply table with an angle slider and a stripes preview, and a ply-number selector in stress plots. Hide "Composite" outside static, frequency and buckling.

[A-sw-shell-def]: https://help.solidworks.com/2024/english/SolidWorks/cworks/ID_HELP_DEFINE_SHELL.htm
[A-sw-comp-ovw]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_composite_shells_overview.htm
[A-sw-comp-def]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Defining_Composite_Shells.htm
[A-sw-comp-idx]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Composite_Shells.htm
[A-sw-comp-ortho]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Composite_Laminate_Orthotropic_Material.htm
[A-sw-comp-fail]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Composite_Failure_Criteria.htm
[A-sw-tsaiwu]: https://help.solidworks.com/2024/english/SolidWorks/cworks/r_TsaiWu_Failure_Criterion.htm
[A-sw-comp-stress]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Stress_Analysis_for_Composite_Shells.htm
[A-sw-stress-plot]: https://help.solidworks.com/2024/english/SolidWorks/cworks/HIDD_HELP_STRESSPLOTTYPE.htm
[A-sw-stress-comp]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Stress_Components.htm
[A-sw-fat-perf]: https://help.solidworks.com/2024/english/SolidWorks/cworks/t_Performing_Fatigue_Analysis.htm
[A-sw-fat-check]: https://help.solidworks.com/2024/english/SolidWorks/cworks/HIDD_FATIGUE_CHECK_PLOT.htm
[A-ans-acp-term]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/acp_ug/acp_ug_terminology.html
[A-comsol-layered]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_materials.25.16.html
[A-comsol-lshell-fail]: https://doc.comsol.com/6.4/doc/com.comsol.help.models.sme.failure_prediction_in_a_layered_shell/failure_prediction_in_a_layered_shell.html

---

## 2. Fluids, particles and reacting flow

### 2.1 CFD (internal / external flow, fluid-volume detection)

**References:** SOLIDWORKS Flow Simulation and FloXpress. Note that the full Flow Simulation help installs locally and is NOT on help.solidworks.com; only the FloXpress pages, "What You Can Do" and What's New pages are online. Also Ansys SpaceClaim/Discovery (Volume Extract), Ansys Fluent 2024 R2 (meshing workflows and solver), and COMSOL 6.3 (Cap Faces, Laminar Flow).

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Analysis type (Wizard): **Internal** / **External** | NOT CONFIRMED (third-party tutorials say Internal) | — | SW Flow Sim | [B-fs-wb] (SE) |
| **Exclude cavities without flow conditions** (checkbox): drops enclosed cavities that have no flow conditions, so they are not meshed | — | — | SW Flow Sim | [B-fs-co2] (SE), [B-fs-prod] (SE) |
| **Exclude internal space** (checkbox, External only) | — | — | SW Flow Sim | [B-fs-co2] (SE) |
| Physical features: Heat conduction in solids, Radiation (surface-to-surface), Time-dependent, Gravity, Rotation | — | — | SW Flow Sim | [B-fs-wb] (SE) |
| Heat conduction in solids **only** (flow equations off, energy only) | — | — | SW Flow Sim | [B-fs-th3] (SE) |
| Default fluid from the Engineering Database: liquids, gases/steam, real gases, non-Newtonian, compressible liquids; up to 10 fluids; only same-type fluids may mix; different types need fluid subdomains | — | — | SW Flow Sim | [B-fs-wycd] |
| Wall conditions: **Adiabatic wall**, **Roughness** | Adiabatic, 0 | µm | SW Flow Sim | [B-fs-co2] (SE) |
| Initial conditions: pressure, temperature, velocity, fluid composition (global, or per sub-assembly/part); initial temperature of solids | 101325 Pa, 293.2 K | Pa, K, m/s | SW Flow Sim | [B-fs-wycd]; defaults [B-fs-wb] (SE) |
| Result resolution (mesh level) | 3 (2011 Wizard) | level | SW Flow Sim | [B-fs-wb] (SE) |
| Geometry resolution: **Minimum gap size**, **Minimum wall thickness** (FloXpress: "Smallest Flow Passage", auto from model size and BCs) | auto | length | SW Flow Sim / FloXpress | [B-fs-wb] (SE), [B-fx-chk] |
| Initial mesh parameters: control solid/fluid interface, curvature, narrow channels, small solid features; global or per part | — | — | SW Flow Sim | [B-fs-wycd] |
| Computational domain: axis-aligned rectangular box, auto-sized for External, resizable, symmetry BC on its faces | auto | m | SW Flow Sim | [B-fs-wb] (SE) |
| Geometry handling: **CAD Boolean** / **Preprocessor Boolean** (formerly "Improved Geometry Handling") / **Mesh Boolean** (meshes bodies separately, survives bad CAD) | — | — | SW Flow Sim 2024 | [B-fs-wn24] |
| **Lids**: every opening of an internal model closed by a SOLID feature (surfaces invalid); Tools > **Create Lids** (pick the opening faces); **Leakage Browser** in Create Lids traces internal-to-external leak routes | — | — | SW Flow Sim / FloXpress | [B-fx-ov], [B-fs-wb] (SE), [B-fs-wn13] |
| **Check Geometry**: Check → total fluid volume and solid volume; fluid volume = 0 ⇒ "model not closed"; flags geometry problems (e.g. tangent contact); shows fluid and solid as separate models; 2022+ can create fluid/solid bodies | — | m³ | SW Flow Sim | [B-fs-wb] (SE), [B-fs-wn22], [B-fx-chk] |
| Boundary conditions, inlet or outlet: mass flow, volume flow, velocity, Mach number, static pressure, total pressure, environment pressure, wall pressure. Inlet-only: velocity profile/swirl/vector, temperature, composition, turbulence parameters | — | — | SW Flow Sim | [B-fs-wycd] |
| "Black boxes": Fan (fan curve; inlet/outlet/internal), Heat Sink, Thermoelectric Cooler; heat sources | — | — | SW Flow Sim | [B-fs-wycd] |
| Goals: **Global, Point, Surface, Volume, Equation**; per parameter Min / Av / Max / Bulk Av; **Use for Conv** (checked by default) | Use for Conv on | — | SW Flow Sim | [B-fs-goals] |
| **Volume Extract** (Prepare tab > Analysis): tool guides Select Faces (default) / Select Edges / Select Cap Faces / **Select Seed Face** (face inside the volume, mandatory) / Complete; several seeds give several fluid zones | Select Faces | — | SpaceClaim / Discovery | [B-sc-vx], [B-sc-new], [B-sc-opt] |
| Volume Extract options: Merge created volume, Imprint capping edges, Create share topology, **Preview inside faces** (leak finder slider) | — | — | SpaceClaim | [B-sc-opt] |
| Watertight workflow **Describe Geometry**: only solid regions / only fluid regions with no voids / fluid and solid regions and/or voids; "cover openings and extract fluid region?"; wall-to-internal conversion (No); Share Topology (No) | as stated | — | Fluent Meshing | [B-fl-wtd] |
| **Enclose Fluid Regions (Capping)**: Name; Zone Type (velocity-inlet, pressure-outlet, pressure-inlet, pressure-far-field, mass-flow-inlet, outflow, symmetry, wall); Cap Type single/annular; Select By label/zone | — | — | Fluent Meshing | [B-fl-cap] |
| **Create Regions**: Estimated Number of Fluid Regions. By default all bodies are solid and voids are "dead"; a region turns fluid if named *fluid*/*enclosure*/air* or if it touches an inlet/outlet cap | — | — | Fluent Meshing | [B-fl-reg] |
| **Update Regions**: Region Type fluid / solid / dead (dead regions are not sent to the solver) | — | — | Fluent Meshing | [B-fl-upd] |
| Fault-tolerant **Describe Geometry and Flow**: External / Internal / Both (adds a capping task or an external-boundary task); "Create large caps?", "Close leakages?" (leak threshold) | — | — | Fluent Meshing | [B-fl-ftm] |
| General: Solver Type **Pressure-Based** (default) / Density-Based; Velocity Formulation Absolute (default) / Relative (pressure-based only); Time Steady / Transient; **Gravity** + acceleration vector | as stated | m/s² | Fluent | [B-fl-gen] |
| Solution Methods: P-V coupling SIMPLE / SIMPLEC / PISO / Coupled (pressure-based only); Formulation Implicit/Explicit and Flux Type Roe-FDS/AUSM (density-based only) | — | — | Fluent | [B-fl-met] |
| Zone types: external (velocity/pressure/mass-flow inlet, pressure/mass-flow outlet, outflow, far-field, vents, fans, symmetry, axis, wall), internal (fan, interior, porous jump, radiator), periodic; cell zones fluid / solid | — | — | Fluent | [B-fl-bc] |
| **Cap Faces** (Geometry > Defeaturing and Repair): Bounding edges (loops), Group adjacent edges; one cap face per loop; an enclosed volume becomes a domain; a volume bounded by several objects needs a Union first | — | — | COMSOL | [B-cs-cap] |
| Laminar Flow: Compressibility (incompressible / weakly compressible / compressible Ma<0.3), Reference pressure level, Include gravity; default nodes Fluid Properties, Wall (no slip), Initial Values | — | — | COMSOL | [B-cs-lam] (SE) |

**(b) Not applicable / do not show**
- Structural **fixtures** and structural loads (Fixed Geometry, Force, bearing load). CFD uses inlet, outlet, pressure, wall and fan conditions only. — [B-fs-wycd], [B-fl-bc] (derived)
- **FEA mesh controls** (Standard/Curvature-based mesher, Jacobian points, growth ratio, elements in a circle). Flow Simulation uses a Cartesian ("Smart Cell") mesh set by result-resolution level + min gap size / min wall thickness. — [B-fs-wn24m], [B-fs-wb] (SE)
- **Elastic/strength properties** (E, ν, yield) of solids. Solids in CFD need only thermal properties (conductivity, heat capacity…). — [B-fs-wycd]
- Lids and the "fluid volume = 0" check apply to **Internal** only. External has an auto-sized domain plus "Exclude internal space". — [B-fs-wb] (SE), [B-fs-co2] (SE)
- An inlet/outlet BC on a face that does not bound the fluid region (e.g. an outer lid face). A forum user reports an "outside of the computational domain" error. — NOT CONFIRMED (forum only)
- Mixing fluids of different types in one region. — [B-fs-wycd]
- Fluent fields that depend on the solver type: P-V coupling hidden for Density-Based; Implicit/Explicit and Flux Type hidden for Pressure-Based; Relative velocity formulation is pressure-based only; VOF free surface requires pressure-based. — [B-fl-met], [B-fl-gen], [B-fl-vof] (SE)

**(c) Results / tools**
- Cut Plots (contours / isolines / vectors), Surface Plots, Flow Trajectories (streamlines), XY Plots along a sketch, Goal Plots (Excel), Point / Surface / Volume Parameters (min, max, average, weighted average), Iso surfaces, Particle studies, 3D-profile plots, Animations, Reports — [B-fs-wycd], [B-fs-wb] (SE)
- Later additions: Flux plot (conductive heat between components, 2019), Scene plot, Compare merged/difference plots, Probes (2022), min/max callouts (2018) — [B-fs-wn19], [B-fs-wn22a], [B-fs-wn18]
- FloXpress: trajectories animated as Pipes or Balls, Snap Image, Word report with goals — [B-fx-res]
- Leak finding: SW Leakage Browser [B-fs-wn13]; SpaceClaim Preview-inside-faces animation [B-sc-opt]; Fluent "Draw Regions" + "Print Summary" ("Model consists of 1 Fluid 2 Solid and 0 Dead(void) regions") [B-fl-upd]
- Fluent mesh Check / Report Quality (Minimum Orthogonal Quality, Maximum Aspect Ratio) — [B-fl-gen]

**GUI note:** Ask Internal/External first. For Internal, run a "Check Geometry" step that reports fluid and solid volume and blocks meshing when fluid volume = 0. Offer lids on planar openings, a seed-face pick for the fluid region and a leak preview. Hide fixtures and FEA mesh options, and attach BCs only to lid/opening faces that bound the fluid.

[B-fs-wb]: https://www.solidworks.com/sw/docs/flow_sim_studentwb_2011_eng.pdf
[B-fs-co2]: https://www.solidworks.com/sw/docs/co2_car_design_wb_2011_eng.pdf
[B-fs-prod]: https://www.solidworks.com/sw/docs/FlowSimProductEngineers.pdf
[B-fs-th3]: https://blogs.solidworks.com/tech/2018/12/flow-simulations-thermal-analysis-capabilities-part-3.html
[B-fs-wycd]: https://help.solidworks.com/2019/english/SolidWorks/floxpress/r_what_do_flow_simulation.htm
[B-fs-wn24]: https://help.solidworks.com/2024/english/WhatsNew/c_wn2024_flow_mesh_boolean_operations.htm
[B-fs-wn24m]: https://help.solidworks.com/2024/english/WhatsNew/c_wn2024_flow_mesh_generation.htm
[B-fs-wn22]: https://help.solidworks.com/2022/english/WhatsNew/c_wn2022_flow_check_geometry.htm
[B-fs-wn22a]: https://help.solidworks.com/2022/english/WhatsNew/c_wn_flow.htm
[B-fs-wn19]: https://help.solidworks.com/2019/english/WhatsNew/c_flow_simulation.htm
[B-fs-wn18]: https://help.solidworks.com/2018/english/WhatsNew/c_flow_simulation.htm
[B-fs-wn13]: https://help.solidworks.com/2013/English/WhatsNew/c_flow_improvement_geometry_wn2013.htm
[B-fs-goals]: https://blogs.solidworks.com/solidworksblog/2015/01/goals-in-solidworks-flow-simulation.html
[B-fx-ov]: https://help.solidworks.com/2024/english/SolidWorks/floxpress/c_floxpress_overview.htm
[B-fx-chk]: https://help.solidworks.com/2024/english/SolidWorks/floxpress/t_checking_geometry_floxpress.htm
[B-fx-res]: https://help.solidworks.com/2024/english/SolidWorks/floxpress/r_viewing_results_floxpress.htm
[B-sc-vx]: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/spaceclaim/Discovery/user_manual/volumeextract.html
[B-sc-new]: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/spaceclaim/Discovery/user_manual/prepare/t_creating_volume_body.html
[B-sc-opt]: https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/spaceclaim/Discovery/user_manual/prepare/r_extracting_volume_tool_guides.html
[B-fl-wtd]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_ug/tgd_user_workflow_guided_tasks_describe.html
[B-fl-cap]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_ug/tgd_user_workflow_guided_fault_capping.html
[B-fl-reg]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_ug/tgd_user_workflow_guided_tasks_region_compute.html
[B-fl-upd]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_ug/tgd_user_workflow_guided_tasks_region_update.html
[B-fl-ftm]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_ug/tgd_user_workflow_guided_tasks_desc_geom_flow.html
[B-fl-gen]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_ug/flu_ug_general_task_page.html
[B-fl-met]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_ug/flu_ug_solution_methods_task_page.html
[B-fl-bc]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_ug/flu_ug_bcs_sec_overview.html
[B-fl-vof]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_th/flu_th_sec_vof_limits.html
[B-cs-cap]: https://doc.comsol.com/6.3/doc/com.comsol.help.cad/cad_ug_cad_import_repair_defeaturing.5.20.html
[B-cs-lam]: https://doc.comsol.com/6.3/doc/com.comsol.help.cfd/cfd_ug_fluidflow_single.06.008.html

### 2.2 Granular DEM

**References:** Ansys Rocky 2026 R1 User's Guide and DEM Technical Manual; Altair EDEM.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Gravity X / Y / Z; Gravity Start / Stop Time | (0, −9.81, 0) | m/s², s | Rocky | [B-rk-par] |
| **Normal Force**: Hysteretic Linear Spring / Linear Spring Dashpot / Hertzian Spring Dashpot | — | — | Rocky | [B-rk-par] |
| **Tangential Force**: Linear Spring Coulomb Limit / Coulomb Limit / Mindlin-Deresiewicz (Hertzian only) | — | — | Rocky | [B-rk-par] |
| **Adhesive Force**: None / Constant / Linear / JKR (Hertzian only) | — | — | Rocky | [B-rk-par] |
| **Rolling Resistance Model**: None / Type A Constant Moment / Type C Linear Spring Rolling Limit (recommended; not with Coulomb Limit). The value is set per particle set | — | — | Rocky | [B-rk-par] |
| Numerical Softening Factor (scales contact stiffness, giving a larger time step) | 1 | — | Rocky | [B-rk-par] |
| Material: Density (or Bulk Density + Bulk Solid Fraction), Young's Modulus, Poisson's Ratio (used only by some models), thermal conductivity / specific heat (if Thermal is on) | void fraction 0.4 | kg/m³, Pa | Rocky | [B-rk-par] |
| **Materials Interaction (per material PAIR)**: Static Friction, Dynamic Friction (usually < static), Restitution Coefficient, Tangential Stiffness Ratio (0–1, only with Linear Spring Coulomb Limit), adhesion values | — | — | Rocky | [B-rk-par], [B-rk-cfm] |
| Particle **Shape**: Sphere, Sphero-Cylinder, Sphero-Polygon, Sphero-Polyhedron, Polyhedron, Briquette, Faceted Cylinder, Straight Fiber; imported Custom Polyhedron / Shell / Fiber | — | — | Rocky | [B-rk-par] |
| **Size distribution**: cumulative mass % vs Size (sieve) / Diameter / Scale Factor (3 Size Types), linear by mass on a semi-log scale | — | %, m | Rocky | [B-rk-par] |
| **Inlets**: Particle Inlet (surface or feed conveyor; Mass Flow Rate; start/stop times), Particle Custom Inlet, Volumetric Inlet (fill), Fluid Inlet; one Outlet type | — | kg/s | Rocky | [B-rk-par] |
| Solver: **Simulation Duration**; Output Settings: Simulation (output interval < duration); Solver Curves; Breakage / Wear Start | — | s | Rocky | [B-rk-par] |
| Advanced: Loading N-Steps (sets the time step; 10–30 recommended), Time Step Model | — | — | Rocky | [B-rk-par] |
| Domain Settings (coordinate limits, optional periodic domain); geometry motion through Motion Frames | — | m | Rocky | [B-rk-par] |
| Base contact model **Hertz-Mindlin (no slip)**; one base model + one rolling-friction model per simulation | HM no-slip | — | EDEM | [B-ed-hm], [B-ed-phys] (SE) |
| Hertz-Mindlin inputs: Young's modulus, Poisson's ratio (equivalent shear modulus G*), radius; restitution sets damping; static friction caps tangential force μsFn | — | Pa | EDEM | [B-ed-hm] |
| **Interaction (per pair)**: Coefficient of Restitution, Coefficient of Static Friction, Coefficient of Rolling Friction (constant-torque model) | — | — | EDEM | [B-ed-int], [B-ed-hm24] |
| **Factories**: Dynamic (Total Number / Total Mass / Unlimited; Generation Rate) or Static (Fill Section / Total Number / Total Mass; run paused while filling) | — | 1/s, kg/s | EDEM | [B-ed-dyn] (SE), [B-ed-sta] (SE) |
| **Time Step** = % of Rayleigh time step (normal 10–40 %; Auto Time Step uses 20 % at the smallest current radius); total simulation time | 20 % (Auto) | %, s | EDEM | [B-ed-dt] |
| Grid cell size (contact search; CPU engine) | 3 Rmin (typical 3–6) | × Rmin | EDEM | [B-ed-grid] (SE) |

**(b) Not applicable / do not show**
- **FEA mesh controls**: particles are not meshed. EDEM's grid only speeds contact search, and the grid does not affect results. — [B-ed-grid] (SE)
- **Fixtures / restraints**: walls are geometries whose motion is prescribed by Motion Frames. — [B-rk-par]
- **Restitution or friction as a single-material property**: both products define them per material pair ("a property of the interaction between two materials"). — [B-rk-cfm], [B-ed-int]
- Geometry-to-geometry interactions "have no value to your simulation". — [B-rk-par]
- **Dynamic friction** for EDEM Hertz-Mindlin: EDEM asks only for static + rolling friction. — [B-ed-int]
- Fields that depend on the chosen model: Tangential Stiffness Ratio only with Linear Spring Coulomb Limit; Mindlin-Deresiewicz and JKR only with Hertzian; Type C rolling not with Coulomb Limit. — [B-rk-par]
- Yield / plasticity / fatigue data: not in Rocky's material table. — [B-rk-par]
- Coarse-graining together with breakage or multi-element particles (not compatible). — [B-rk-par]

**(c) Results / tools**
- Rocky: 3-D view coloured by any property with a time toolbar; animations; user processes (cylinder/box filters, particle tagging, time selection); modules for collision statistics and particle/contact energy spectra; live Solver Curves. — [B-rk-par], [B-rk-up], [B-rk-ani]
- EDEM Analyst post-processing — NOT CONFIRMED (not read)

**GUI note:** Put friction and restitution in a pair matrix (particle–particle, particle–wall). Grey out model combinations that the compatibility rules forbid. Show the derived Δt (Rayleigh % or stiffness softening). There is no mesh panel and there are no fixtures.

[B-rk-par]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/dem_ug/set-simulation-parameters.html
[B-rk-cfm]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/dem_tec/cfm.html
[B-rk-up]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/dem_ug/filter-views-and-data-with-user-processes.html
[B-rk-ani]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/dem_ug/create-and-save-an-animation.html
[B-ed-hm]: https://help.altair.com/EDEM/topics/creator_tree_physics/the_hertz_mindlin_no_slip_model_r.htm
[B-ed-hm24]: https://2024.help.altair.com/2024/edem/topics/creator_tree_physics/the_hertz_mindlin_no_slip_model_r.htm
[B-ed-phys]: https://help.altair.com/edem/topics/creator_tree_physics/creator_tree_physics_c.htm
[B-ed-int]: https://help.altair.com/EDEM/topics/creator_tree_equipment_material/defining_interactions_between_materials_t.htm
[B-ed-dyn]: https://help.altair.com/edem/topics/creator_tree_geometries/create_dynamic_factories_t.htm
[B-ed-sta]: https://help.altair.com/edem/topics/creator_tree_geometries/create_static_factories_t.htm
[B-ed-dt]: https://help.altair.com/EDEM/topics/edem_simulator/selecting_a_time_step_t.htm
[B-ed-grid]: https://help.altair.com/EDEM/topics/edem_simulator/using_the_simulator_grid_t.htm

### 2.3 SPH free surface

**References:** LS-DYNA SPH keywords, taken from the Ansys/DYNAmore webinar "SPH splashing & sloshing" hosted on lsdyna.ansys.com (the keyword manual PDF was not opened); Ansys Rocky SPH. For contrast: SOLIDWORKS Flow Simulation Free Surface and Fluent VOF, which are mesh-based, not SPH.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| *CONTROL_SPH NCBS (steps between particle sorts), BOXID (particles leaving the box are deactivated; "should be used"), DT (death time) | 1, 0, 1e20 | —, —, s | LS-DYNA | [B-dy-web] |
| IDIM: 3 = 3D, 2 = plane strain, −2 = axisymmetric; NMNEIGH | —, 150 | — | LS-DYNA | [B-dy-web] |
| **FORM** (particle approximation): 0 = default, 1 = solids, **15/16 recommended for fluids** (16 renormalised, more accurate, costlier) | 0 | — | LS-DYNA | [B-dy-web] |
| MAXV (faster particles are deactivated); ITHK contact thickness 0 = zero, 1 = from particle volume | 1e15, 0 | m/s, — | LS-DYNA | [B-dy-web] |
| *SECTION_SPH **CSLH** (initial smoothing-length constant; "default works for most problems"), **HMIN**, **HMAX** (min/max smoothing-length scale factors), SPHINI, DEATH, START, SPHKERN | 1.2, 0.2, 2.0, 0, 1e20, 0, 0 | — | LS-DYNA | [B-dy-web] |
| *ELEMENT_SPH NID, PID, MASS (>0 = mass; <0 = abs value is volume, density from material) | — | kg / m³ | LS-DYNA | [B-dy-web] |
| Particle generation, LS-PrePost Mesh → **SphGen**: box/sphere/solid/shell-volume (watertight shell); **PitX/PitY/PitZ = particle spacing**; Density −1 lets LSPP compute each particle's volume | — | m | LS-PrePost | [B-dy-web] |
| Fluid = *MAT_NULL (RO, PC pressure cut-off (negative in tension), MU dynamic viscosity, TEROD/CEROD) + EOS | 0 | kg/m³, Pa, Pa·s | LS-DYNA | [B-dy-web] |
| *EOS_MURNAGHAN GAMMA (≈7), K0 chosen so c0 = √(γK0/ρ0) ≥ 10·v_max, V0; *EOS_GRUNEISEN as an alternative (gearbox oil example C = 150 m/s) | — | Pa, m/s | LS-DYNA | [B-dy-web] |
| SPH–structure coupling: *CONTACT_AUTOMATIC_NODES_TO_SURFACE (slave = SPH particles, master = structure) | — | — | LS-DYNA | [B-dy-web] |
| SPH solver: **WCSPH** / **IISPH** / DFSPH (beta) | — | — | Rocky | [B-rk-sph] |
| Fluid material: Density, Viscosity, **Sound Speed** (WCSPH ≈ 10× max expected velocity; IISPH/DFSPH ask for Maximum Expected Velocity), thermal properties | — | kg/m³, Pa·s, m/s | Rocky | [B-rk-sph] |
| Turbulence Type Laminar / LES; Viscosity Type Cleary (fast turbulent) / Morris (slow laminar) | — | — | Rocky | [B-rk-sph] |
| Surface Tension Type None / CSF / CSS / Pairwise Potential (+ coefficient, boundary angle, capillary friction coefficient) | — | N/m, ° | Rocky | [B-rk-sph] |
| Kernel: **Element Size** (≥3× smaller than the smallest DEM particle when coupled), Kernel Type Cubic / Quintic / Wendland, Kernel Distance Factor | — | m | Rocky | [B-rk-sph] |
| Positions Correction None / XSPH / Shift (Shift is WCSPH only); Eulerian Solution (interpolated grid results) | Eulerian on | — | Rocky | [B-rk-sph] |
| Fluid Inlet: Mass Flow Rate or Velocity (+ temperature) | — | kg/s, m/s | Rocky | [B-rk-sph] |

**(b) Not applicable / do not show**
- **Mesh size / FEA mesh controls**: particle spacing (PitX/Y/Z) or Element Size replaces them. — [B-dy-web], [B-rk-sph]
- **Structural strength data** for the fluid: the fluid is *MAT_NULL + EOS, with viscosity only. — [B-dy-web]
- **The real bulk modulus of water** as the stiffness input: WCSPH and LS-DYNA use an artificial sound speed (≥10× v_max) for a usable time step. — [B-dy-web], [B-rk-sph]
- RANS turbulence models (k-ε…): Rocky SPH offers only Laminar or LES. — [B-rk-sph]
- SPH settings in SW Flow Simulation or Fluent: their free surface is a mesh-based two-fluid / VOF model. — [B-fs-wn18s], [B-fl-vofs] (SE); "Fluent has no SPH solver" — NOT CONFIRMED (a claim of absence)

**(c) Results / tools**
- LS-DYNA examples report water distribution and water loads on parts (contact forces); wave–column force was checked against experiment. — [B-dy-web]
- Rocky: Eulerian-interpolated SPH properties (on by default), 3-D view, animations. — [B-rk-sph]
- LS-PrePost SPH particle display / fringe options — NOT CONFIRMED (not read)

**GUI note:** Ask for particle spacing (not a mesh size) and a "max expected velocity" that sets the artificial sound speed. Keep CSLH = 1.2, HMIN/HMAX and FORM (15/16 for fluids) under Advanced. The free surface appears on its own; there is no free-surface BC to define.

[B-dy-web]: https://lsdyna.ansys.com/wp-content/uploads/2025/11/191118_Webinar_SPH_Splashing_Sloshing.pdf
[B-rk-sph]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/dem_ug/set-simulation-parameters.html
[B-fs-wn18s]: https://help.solidworks.com/2018/english/WhatsNew/c_flow_simulation.htm
[B-fl-vofs]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_th/flu_th_sec_vof_limits.html

### 2.4 Combustion

**References:** Ansys Chemkin (2024 R2–2026 R1 help), Ansys Fluent 2024 R2 (species transport / finite-rate), Cantera (stable docs and examples).

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| **Chemistry Set**: Gas-phase Kinetics Input, (Surface Kinetics Input), Species thermodynamic data, (Gas-phase transport data); **Pre-Processing is required before any reactor/inlet panel opens** | — | files | Chemkin | [B-ck-set], [B-ck-pre] |
| Format check (on); **Inspect Mechanism** checkbox (Mechanism Inspector) | format check ON | — | Chemkin | [B-ck-pre] |
| Reactor model: **Closed Homogeneous Reactor** (batch), **PSR** (transient/steady CSTR), **PFR**, PaSR, **Flame Speed Calculator** (freely propagating), Pre-mixed Burner, Opposed-flow, Equilibrium, Incident/Reflected Shock, HCCI/SI engine models | — | — | Chemkin | [B-ck-mod] |
| Closed Homogeneous problem type: Constant Volume / constrain pressure, Solve Energy Equation; Adiabatic (heat loss = 0); End time | batch template: const-V, adiabatic, 1 s | s | Chemkin | [B-ck-bp] |
| Pressure; (Initial) Temperature | — | atm / bar, K | Chemkin | [B-ck-bp] |
| Reactant Species panel: **Equivalence Ratio** option with fuel composition, **Oxidizer Mixture** tab (auto-populate air), **Added Species** tab | — | — | Chemkin | [B-ck-bp] |
| Parameter Study (e.g. φ 0.5–1.5; T 700–1200 K for ignition); Uncertainty Analysis | — | — | Chemkin | [B-ck-bp], [B-ck-set] |
| PSR residence time / volume, PFR length / diameter | NOT CONFIRMED | s, cm³ | Chemkin | NOT CONFIRMED (panels not read) |
| Species Model: **Species Transport**; Reactions **Volumetric**; **Mixture Material** (database or mixture-template); **Import CHEMKIN Mechanism** (Kinetics Input File + thermo) | mixture-template | — | Fluent | [B-fl-fr] |
| **Turbulence-Chemistry Interaction**: Finite-Rate/No TCI (laminar or turbulent), Finite-Rate/Eddy-Dissipation, Eddy-Dissipation, Eddy-Dissipation Concept (the last three for turbulent flow only; EDC: Constant Coefficients (default) or Partially Stirred Reactor) | — | — | Fluent | [B-fl-fr] |
| Chemistry Solver (Stiff Chemistry, CHEMKIN-CFD, Relax to Chemical Equilibrium, None-Direct Source): Flow Iterations per Chemistry Update, Aggressiveness Factor, Temperature Threshold | 1, 0.5, 200 K | —, —, K | Fluent | [B-fl-fr] |
| Other approaches: non-premixed (mixture fraction), premixed (progress variable), partially premixed, composition PDF transport | — | — | Fluent | [B-fl-fr] |
| Mechanism: `ct.Solution('h2o2.yaml')` (YAML mechanism, thermo and transport in one file) | — | — | Cantera | [B-ct-fl] |
| State: `gas.TPX = T, P, X`, or `set_equivalence_ratio(phi, fuel, oxidizer, basis='mole', diluent=, fraction=)` | — | K, Pa, mole fr. | Cantera | [B-ct-th], [B-ct-fl] |
| 0-D: `IdealGasConstPressureReactor` / `IdealGasReactor`, `ReactorNet`, `advance(t)`, end time, advance limit on T | example: dt 1e-5 s, t_end 1 ms | s, K | Cantera | [B-ct-r1] |
| 1-D flame: `FreeFlame(gas, width=0.03)`; `set_refine_criteria(ratio=3, slope=0.06, curve=0.12)`; `solve(loglevel, auto=True)`; transport mixture-averaged / multicomponent (+Soret) | example values | m | Cantera | [B-ct-fl] |

**(b) Not applicable / do not show**
- **CAD geometry / 3-D mesh** for 0-D reactors (closed homogeneous, PSR): only volume/residence-time type inputs. — [B-ck-mod] (derived from "homogeneous", "perfectly stirred")
- **Mesh size** for a 1-D flame: the grid adapts within the domain width under the refinement criteria. — [B-ct-fl]
- TCI options other than Finite-Rate/No TCI for **laminar** flow. — [B-fl-fr]
- Aggressiveness Factor / Temperature Threshold unless the Stiff or CHEMKIN-CFD chemistry solver is selected. — [B-fl-fr]
- Reactor/inlet panels before the chemistry set has been pre-processed (locked). — [B-ck-pre]
- Structural fixtures, loads and elastic material data — none of the combustion models list them. — derived; NOT CONFIRMED as an explicit statement

**(c) Results / tools**
- Chemkin Visualizer / Post-Processor, **Reaction Path Analyzer**, Export to Excel or text; Mechanism Viewer (thermo/transport tables, cp(T), log k vs 1/T plots). — [B-ck-set], [B-ck-pre]
- Ignition-delay studies with the closed homogeneous (batch) template; flame speeds with the Flame Speed Calculator / Table Generator. — [B-ck-bp], [B-ck-mod]
- Cantera: flame speed = `f.velocity[0]`; `f.save()` to CSV / HDF5 / YAML; reactor time histories (T, OH, H, H2) in a `SolutionArray`. The reactor1 example computes no ignition delay; that is user post-processing. — [B-ct-fl], [B-ct-r1]
- Fluent reacting-flow plots (species / temperature contours) — NOT CONFIRMED (not read)

**GUI note:** Step 1 is to load the mechanism (+thermo, +transport) and validate it. Step 2 is to pick a reactor or flame model. Step 3 is to set the T, P and φ (fuel/oxidizer) inputs. Hide geometry, mesh and fixtures for 0-D and 1-D models, and expose TCI only when the flow is turbulent.

[B-ck-set]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/chemkin_gs/section_ind_z3t_kbb.html
[B-ck-pre]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v261/en/chemkin_gs/i91327s.html
[B-ck-mod]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/chemkin_gs/section_h2m_vns_kbb.html
[B-ck-bp]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/chemkin_bp/_Ref394584040.html
[B-fl-fr]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_ug/flu_ug_chp_finrate.html
[B-ct-fl]: https://cantera.org/stable/examples/python/onedim/adiabatic_flame.html
[B-ct-r1]: https://cantera.org/stable/examples/python/reactors/reactor1.html
[B-ct-th]: https://cantera.org/stable/python/thermo.html

---

## 3. Electromagnetics, acoustics and optics

### 3.1 Magnetics (magnetostatics, permanent magnets)

**References:** COMSOL AC/DC Magnetic Fields, No Currents (mfnc) and Magnetic Fields (mf); Ansys Maxwell 2D/3D Magnetostatic; Ansys Mechanical Magnetostatic.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Magnetic Fields, No Currents: solves Gauss's law for B with the magnetic scalar potential Vm; stationary (time domain only when coupled) | - | Vm in A | COMSOL | [C-mfnc] |
| Default nodes added: Free Space (Magnetic Flux Conservation with μr = 1), Magnetic Insulation (default BC, n·B = 0), Initial Values | - | - | COMSOL | [C-mfnc] [C-mfnc-free] [C-mfnc-ins] |
| Initial Values: magnetic scalar potential Vm | 0 A | A | COMSOL | [C-mfnc-init] |
| Background Magnetic Field: Solve for = Full field / Reduced field (+ Hb) | Full field | A/m | COMSOL | [C-mfnc] |
| Discretization (Vm shape order) Linear/Quadratic/Cubic | Quadratic | - | COMSOL | [C-mfnc] |
| Magnetic Flux Conservation (in Solids / in Fluids): Magnetization model = Relative permeability, B-H curve, Remanent flux density, Magnetization, Nonlinear permanent magnet, ... (Magnetic losses and Effective B-H curve are NOT offered in mfnc) | Relative permeability | - | COMSOL | [C-mfnc-mfc] [C-mf-amp] |
| Remanent flux density norm ‖Br‖ (relation B = μ0·μrec·H + Br) | From material | T | COMSOL | [C-mf-amp] |
| Recoil permeability μrec (Isotropic/Diagonal/Symmetric/Full) | From material | 1 | COMSOL | [C-mf-amp] |
| Remanent flux direction e (x, y, z; normalised internally) | user entry | 1 | COMSOL | [C-mf-amp] |
| Magnet node: Direction method = Specify north and south boundaries / Specify by domains / User defined; Pattern type = No pattern / Circular / Linear; Type of periodicity = Repeating / Alternating / User defined; B-H limited to Remanent flux density or Nonlinear permanent magnet | - | - | COMSOL 6.3 | [C-mfnc-magnet] |
| Zero Magnetic Scalar Potential (Vm = 0); if Magnetic Insulation is used everywhere, Vm must be fixed at least at one point | - | - | COMSOL | [C-mfnc-nodes] [C-mfnc-zero] |
| Open space: surrounding air box, optionally Infinite Element Domain | - | - | COMSOL | [C-mfnc-nodes] [C-comsol-ie] |
| Force Calculation: Force name, Torque axis rax, Torque rotation point r0 (Maxwell stress tensor on exterior surfaces of selected domains) | - | N, N·m | COMSOL | [C-es-force] |
| Coils/currents present: use Magnetic Fields (mf); its Ampère's Law node offers the same Remanent flux density relation | - | - | COMSOL | [C-mf-amp] |
| Material: Relative Permeability = Simple, then "Calculate Properties for: Permanent Magnet" dialog: Mu (on), Hc (on), Br/Mp (off by default; Br in T or Mp in A/m) -> writes Relative Permeability + Magnetic Coercivity Magnitude | - | 1; A/m; T | Maxwell | [C-mx-pm] |
| Magnetic Coercivity magnitude "expected to be < 0" (positive value reverses the unit vector); library vectors default to x (1,0,0); Material Coordinate System Type Cartesian/Cylindrical/Spherical; object Orientation property = Global after assignment | tutorial Neo35: Mu 1.05, Hc −947350.85 | A/m | Maxwell | [C-mx-mcs] [C-mx-neo35] [C-mx-orient] |
| Default boundaries: Natural on interfaces, Neumann on outer edges of the problem region; 2D open region -> Balloon | - | - | Maxwell | [C-mx-defbc] [C-mx-balloon] |
| Solve Setup: Maximum Number of Passes, Percent Error, Refinement Per Pass, Minimum Number of Passes, Minimum Converged Passes | Percent Error 1 % (tutorial "default criteria"); other defaults NOT CONFIRMED | % | Maxwell | [C-mx-adapt] [C-mx-conv] [C-mx-crit] |
| Parameters > Assign > Force (3D: Virtual or Lorentz) / Torque | - | N, N·m | Maxwell | [C-mx-force] |
| Engineering Data: Linear "hard" magnet = Coercive Force (enter positive) + Residual Induction; Nonlinear "hard" = Demagnetization B-H Curve (first point B = 0, H = −Hc); polarisation along local CS X-axis = North pole (Cartesian or cylindrical CS) | - | A/m, T | Ansys Mechanical | [C-mech-emag] |
| Magnetostatic system: 3D only; single multibody part that includes modelled air (DesignModeler Enclosure) | - | - | Ansys Mechanical | [C-mech-ms] |

**(b) Not applicable / do not show**
- Coil current, current density, conductivity in a "no currents" study — mfnc is for problems where all fields come from permanent magnets or external sources; coils need mf — [C-mfnc]
- Magnetic losses (complex μ) and Effective B-H curve in mfnc — time-harmonic material models, not available there — [C-mfnc-mfc]
- Time stepping for a pure mfnc study — formulation is stationary — [C-mfnc]
- An Hcj field in a *linear* magnet model — linear models take two quantities (COMSOL Br + μrec; Maxwell Mu + Hc or Br/Mp; Mechanical Hc + Br) — [C-mf-amp] [C-mx-pm] [C-mech-emag]; "Hcj matters only for nonlinear/demagnetisation models" is NOT CONFIRMED (inference)
- Linear Br + μrec model for AlNiCo — Arnold: the normal-curve slope "is also non-linear for alnico, FeCrCo, Vicalloy"; use a demagnetisation B-H curve instead — [C-arnold-hyst]
- 2D/shell geometry or air-less model in Ansys Mechanical magnetostatic — 3D, single multibody part with air required — [C-mech-ms]
- Structural fixtures/loads — NOT CONFIRMED (no source lists them as excluded; none appear in the mfnc node list [C-mfnc-nodes])

**(c) Results / tools**
- COMSOL: B, H, Vm fields; force/torque globals mfnc.Force<x>_<name>, mfnc.Tax_<name> — [C-es-force]
- "Gauss vs distance": Cut Line 3D dataset (Line entry = Two points or Point and direction; Bounded by points on by default; Snapping None default) -> 1D Plot Group -> Line Graph with x-axis Parameter = Arc length (6.4 text) — [C-cutline] [C-linegraph]
- Maxwell: Field Overlays > Fields > H > Mag_H (or B > Mag_B) on selected objects, Solution = LastAdaptive, "Plot on edge only" option — [C-mx-plotH]
- Maxwell line plot: draw a non-model polyline -> Results > Create Fields Report > Rectangular Plot with Geometry = the polyline; value-vs-distance uses 100 equally spaced points by default (Edit Sweeps) — [C-mx-nonmodel] [C-mx-rect]
- Maxwell convergence display: Number of passes, Target Error, Energy Error, Delta Energy — [C-mx-crit]
- Units: 1 G = 10⁻⁴ T (so 1 T = 10 000 G); 1 Oe = 10³/(4π) A/m (1 kOe = 79.577 kA/m) — [C-nist-units] [C-arnold-n52]

**Permanent-magnet grades (manufacturer data, room temperature)**

| Grade | Br (T) | Hcb (kA/m) | Hcj (kA/m) | (BH)max (kJ/m³) | μrec | Max op. temp | Source |
|---|---|---|---|---|---|---|---|
| NdFeB N42 (Arnold) | 1.315 nom (1.28–1.35) | 943 nom (≥ 860) | ≥ 955 | 334 nom (318–350) | 1.02–1.09 * | 80 °C | [C-arnold-n42] [C-arnold-neocat] |
| NdFeB N52 (Arnold) | 1.45 nom (1.42–1.48) | 979 nom (≥ 836) | ≥ 875 | 406 nom (390–422) | 1.02–1.09 * | 60 °C | [C-arnold-n52] [C-arnold-neocat] |
| SmCo5 (1:5) Recoma 20 (Arnold) | 0.90 typ (≥ 0.85) | 700 typ (≥ 640) | 2400 typ (≥ 2000) | 160 typ (≥ 140) | 1.02–1.09 * | 250 °C | [C-arnold-recoma] |
| Sm2Co17 (2:17) Recoma 28 (Arnold) | 1.10 typ (≥ 1.04) | 800 typ (≥ 700) | 2000 typ (≥ 1200) | 225 typ (≥ 195) | 1.02–1.09 * | 350 °C | [C-arnold-recoma] |
| Hard ferrite C5 = Y30 (Eclipse) | 0.380 (Y30: 0.37–0.40) | 191 (175–210) | 199 (180–220) | 27.0 (26–30) | 1.02–1.09 * | 250 °C (some cases 300 °C) | [C-eclipse-ferrite] |
| Hard ferrite C8/C8A = Y30H-1 (Eclipse) | 0.385 | 235 | 242 | 27.8 | 1.02–1.09 * | 250 °C | [C-eclipse-ferrite] |
| Hard ferrite Y35 (Eclipse) | 0.43–0.45 | 215–239 | 217–241 | 33.1–38.2 | 1.02–1.09 * | 250 °C | [C-eclipse-ferrite] |
| Cast AlNiCo 5 (Arnold) | 1.25 | 51 (Hc 640 Oe) | NOT CONFIRMED | 43.8 (5.5 MGOe) | 3.7 (G/Oe) | NOT CONFIRMED | [C-arnold-alnico] |
| Cast AlNiCo 8B (Arnold) | 0.83 | 131 (1650 Oe) | NOT CONFIRMED | 43.8 (5.5 MGOe) | 2.0 | NOT CONFIRMED | [C-arnold-alnico] |
| Cast AlNiCo 8HE (Arnold) | 0.93 | 123 (1550 Oe) | NOT CONFIRMED | 47.7 (6.0 MGOe) | 2.0 | NOT CONFIRMED | [C-arnold-alnico] |

\* Arnold tech note: for ferrite, SmCo and Neo the recoil slope "ranges from 1.02 to 1.09 with the majority of values between 1.035 and 1.06" [C-arnold-hyst]; grade-specific μrec is not printed on these sheets. Basis: Arnold Neo catalog = Br typical, HcB/HcJ minimum, Tw max; Recoma = typ/min; Eclipse = typical; Arnold AlNiCo = typical. Temperature coefficients of Br: NdFeB −0.12 %/°C [C-arnold-n42]; SmCo5 −0.045 %/K, Sm2Co17 −0.035 %/K (20–150 °C) [C-arnold-recoma]; AlNiCo 0.02 %/°C [C-arnold-alnico].

**GUI note:** A PM-only study needs: magnet material (Br + μrec or Hc + μr) + magnetisation direction (vector or N/S faces), an air region with far-field BC, and a potential reference; hide coil/current/fixture inputs. The line probe should offer T and G (×10 000) on a distance axis.

[C-mfnc]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_magnetic_fields.08.002.html
[C-mfnc-nodes]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_magnetic_fields.08.003.html
[C-mfnc-free]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_magnetic_fields.08.004.html
[C-mfnc-mfc]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_magnetic_fields.08.005.html
[C-mfnc-init]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_magnetic_fields.08.006.html
[C-mfnc-ins]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_magnetic_fields.08.007.html
[C-mfnc-magnet]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_magnetic_fields.08.009.html
[C-mfnc-zero]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_magnetic_fields.08.012.html
[C-mf-amp]: https://doc.comsol.com/6.4/doc/com.comsol.help.acdc/acdc_ug_magnetic_fields.08.034.html
[C-comsol-ie]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_definitions.21.128.html
[C-es-force]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.009.html
[C-cutline]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_results.37.047.html
[C-linegraph]: https://doc.comsol.com/6.4/doc/com.comsol.help.comsol/comsol_ref_results.37.149.html
[C-mx-pm]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/CalculatingthePropertiesforaPermanentMagnet.htm
[C-mx-mcs]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/MaterialCoordinateSystems.htm
[C-mx-neo35]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Subsystems/Maxwell%202D%20Magnetostatic%20Solenoid%20Problem/Content/EnterMaterialProperties.htm
[C-mx-orient]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Subsystems/Maxwell%202D%20Magnetostatic%20Solenoid%20Problem/Content/AssignNeo35totheCoreandSpecifyDirectionofMagnetization.htm
[C-mx-defbc]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/DefaultBoundaryConditionsforaMagnetostaticSolver.htm
[C-mx-balloon]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Subsystems/Maxwell%202D%20Magnetostatic%20Solenoid%20Problem/Content/AssignBalloonBoundarytotheBackground.htm
[C-mx-adapt]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/AdaptiveSetupforNonTransientSolutions.htm
[C-mx-conv]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/DefiningSettingsontheConvergenceTabforNonTransientSolutions.htm
[C-mx-crit]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Subsystems/Maxwell%202D%20Magnetostatic%20Solenoid%20Problem/Content/SolutionCriteria.htm
[C-mx-force]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/AssigningaForceParameter.htm
[C-mx-plotH]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Subsystems/Maxwell%202D%20Magnetostatic%20Solenoid%20Problem/Content/PlottheMagneticField.htm
[C-mx-nonmodel]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/DrawingNonModelObjects.htm
[C-mx-rect]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/Creating2DRectangularPlots.htm
[C-mech-emag]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_eda/eda_emag_properties.html
[C-mech-ms]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_static_electromagnetic_analysis_type.html
[C-nist-units]: https://www.nist.gov/document/magneticunitspdf
[C-arnold-n42]: https://www.arnoldmagnetics.com/wp-content/uploads/2017/11/N42-151021.pdf
[C-arnold-n52]: https://www.arnoldmagnetics.com/wp-content/uploads/2017/11/N52-151021.pdf
[C-arnold-neocat]: https://www.arnoldmagnetics.com/wp-content/uploads/2017/10/Catalog-151021.pdf
[C-arnold-recoma]: https://www.arnoldmagnetics.com/wp-content/uploads/2017/10/Recoma-Combined-160301.pdf
[C-arnold-alnico]: https://www.arnoldmagnetics.com/wp-content/uploads/2017/10/Cast-Alnico-Permanent-Magnet-Brochure-101117.pdf
[C-arnold-hyst]: https://www.arnoldmagnetics.com/wp-content/uploads/2017/10/FINAL_Tech-Library_Tech-Notes_Hysteresis-Loop.pdf
[C-eclipse-ferrite]: https://www.eclipsemagnetics.com/site/assets/files/22199/eclipsemagnetics_ferrite_and_ceramic_datasheet.pdf

### 3.2 Electrostatics / electric currents

**References:** COMSOL Electrostatics (es) and Electric Currents (ec); Ansys Mechanical Electric analysis; Ansys Maxwell Electrostatic and DC Conduction solvers.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Electrostatics: Gauss's law with electric potential V; default nodes Free Space, Zero Charge (default BC, n·D = 0), Initial Values | - | V | COMSOL | [C-es] [C-es-zero] |
| Charge Conservation: Dielectric model = Relative permittivity (default), Polarization, ...; εr From material (User defined default 1) | Relative permittivity | 1 | COMSOL | [C-es-cc] |
| Ground (V = 0) / Electric Potential V0 | V0 = 0 V | V | COMSOL | [C-es-gnd] [C-es-pot] |
| Terminal: Terminal type = Charge (default, Q0 = 0 C = floating), Voltage (V0 default 1 V), Circuit, Terminated | Charge | C, V | COMSOL | [C-es-term] |
| Surface Charge Density, Space Charge Density | - | C/m², C/m³ | COMSOL | [C-es-nodes] |
| Capacitance matrix: Stationary Source Sweep over Terminals (include a Ground node) | - | F | COMSOL | [C-sss] [C-lumped] |
| Electric Currents: current conservation (Ohm's law) for V; default nodes Current Conservation, Electric Insulation (default BC), Initial Values | - | V | COMSOL | [C-ec] [C-ec-ins] |
| Current Conservation: Electric conductivity σ From material (User defined default 0 S/m); relative permittivity for displacement current | From material | S/m | COMSOL | [C-ec-cc] |
| Normal Current Density: Type = Inward current density (default, Jn default 0, positive inward) or Current density J0 | 0 | A/m² | COMSOL | [C-ec-ncd] |
| Terminal (Current / Voltage / Circuit ...), Ground, Electric Potential, Floating Potential | - | A, V | COMSOL | [C-ec-term] [C-ec-nodes] |
| Joule heating: Joule Heating interface = Electric Currents + Heat Transfer in Solids + Electromagnetic Heating coupling (added automatically only via the multiphysics entry) | - | - | COMSOL | [C-joule] |
| Electric analysis = Steady-State Electric Conduction; loads Voltage, Current, Coupling Condition (equipotential), Thermal Condition; material Isotropic/Orthotropic Resistivity; Step Controls (end time, multi-step) | - | V, A, Ω·m | Ansys Mechanical | [C-mech-elec] |
| Contacts: only bonded face-face; MPC for perfect conduction; Augmented Lagrange/Pure Penalty + Electric Conductance for contact resistance | - | - | Ansys Mechanical | [C-mech-elec] |
| Electrostatic excitations: Voltage, Charge, Floating, Volume Charge Density (an unassigned conductor becomes Floating with zero charge) | - | V, C, C/m³ | Maxwell | [C-mx-esexc] |
| Electrostatic boundaries: default Natural (interfaces) / Neumann (outer), Symmetry (even/odd), Matching (independent/dependent), Insulating (thin layer εr + thickness) | Natural/Neumann | - | Maxwell | [C-mx-esbnd] [C-mx-esdef] |
| DC Conduction excitations: Voltage, Current (across a 2D surface), Sink; current needs ≥ 1 sink or voltage, not voltage and sink together | - | V, A | Maxwell | [C-mx-dcexc] |
| Matrix parameter (capacitance matrix; entries defined per excitation, not per solid) | - | F | Maxwell | [C-mx-cmat] |

**(b) Not applicable / do not show**
- Air/insulators inside an Electric Currents (ec) domain — "not suitable for modeling poor conductors like air and insulators" — [C-ec]
- Conductivity in a stationary es study — es solves for a prescribed charge distribution; conduction appears only via the time-harmonic Conduction Loss node — [C-es] [C-es-nodes]
- Initial conditions, shell/line bodies, rigid bodies, joints/springs, low-order elements in a Mechanical Electric analysis — "no initial condition specification", shells/lines not supported, rigid bodies not supported, joints/springs ignored, "only higher order elements" — [C-mech-elec]
- Current/Sink excitations in a Maxwell electrostatic design; Charge/Floating in DC conduction — each is listed for one solver only — [C-mx-esexc] [C-mx-dcexc]
- Structural fixtures — NOT CONFIRMED (not in any of the node/load lists above)

**(c) Results / tools**
- COMSOL: V, E, D (es); V, J, E (ec); force/torque via Force Calculation; Stationary Source Sweep gives capacitance (es) or resistance (ec) matrices, output as Maxwell or mutual capacitance via Global Matrix Evaluation; Terminal lumped parameters are impedance/admittance matrices — [C-es-force] [C-sss] [C-lumped]
- Ansys Mechanical: "all electric result types" incl. electric potential, conduction current, electric field, Joule heating; probes and Charts vs step; Joule heat can be passed to Thermal as Imported Load — [C-mech-elec]
- Maxwell: capacitance matrix (F) and DC conductance matrix; Force parameter also for Electrostatic — [C-mx-cmat] [C-mx-force]

**GUI note:** Split "Electrostatics" (εr, charge/voltage, capacitance) from "Electric current" (σ, current/voltage, resistance, Joule heat); never ask for σ in electrostatics or for an air domain in current flow.

[C-es]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.002.html
[C-es-nodes]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.003.html
[C-es-cc]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.005.html
[C-es-force]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.009.html
[C-es-zero]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.010.html
[C-es-gnd]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.011.html
[C-es-pot]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.012.html
[C-es-term]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.020.html
[C-sss]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_modeling.06.31.html
[C-lumped]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_modeling.06.29.html
[C-ec]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.048.html
[C-ec-nodes]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.049.html
[C-ec-cc]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.050.html
[C-ec-ins]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.055.html
[C-ec-ncd]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.058.html
[C-ec-term]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_electric_fields.07.060.html
[C-joule]: https://doc.comsol.com/6.3/doc/com.comsol.help.acdc/acdc_ug_multiphysics.10.03.html
[C-mech-elec]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_static_elec_analysis_type.html
[C-mx-esexc]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/ElectrostaticExcitations.htm
[C-mx-esbnd]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/ElectrostaticBoundaries.htm
[C-mx-esdef]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/DefaultBoundaryConditionsforanElectrostaticSolver.htm
[C-mx-dcexc]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/DCConductionExcitations.htm
[C-mx-cmat]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/CapacitanceMatrixforanElectricFieldSolution.htm
[C-mx-force]: https://ansyshelp.ansys.com/public/Views/Secured/Electronics/v242/en/Subsystems/Maxwell/Content/AssigningaForceParameter.htm

### 3.3 Acoustics (frequency-domain pressure acoustics)

**References:** COMSOL Pressure Acoustics, Frequency Domain (acpr); Ansys Mechanical Harmonic Acoustics.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Interface solves the Helmholtz equation for given frequencies (or eigenfrequency); default nodes Pressure Acoustics, Sound Hard Boundary (Wall), Initial Values | - | Pa | COMSOL | [C-acpr] |
| Pressure Acoustics: Fluid model = Linear elastic (default), User-defined attenuation, Atmosphere/Ocean attenuation, Viscous/Thermally conducting, General dissipation, Ideal gas | Linear elastic | - | COMSOL | [C-acpr-pa] |
| Linear elastic: Specify = Density and speed of sound (default); c and ρ From material | From material | m/s, kg/m³ | COMSOL | [C-acpr-pa] |
| Model Inputs: Temperature T, Absolute pressure pA (when material depends on them) | User defined | K, Pa | COMSOL | [C-acpr-pa] |
| Reference pressure for SPL: air 20 µPa (user-defined default = air) / water 1 µPa | 20 µPa | Pa | COMSOL | [C-acpr] |
| Typical wave speed for PML cref | real(acpr.c_c) | m/s | COMSOL | [C-acpr] |
| BCs: Sound Hard (normal acceleration 0), Sound Soft (pt = 0), Pressure, Impedance, Normal Acceleration/Velocity/Displacement, Port (S-parameters), Plane/Spherical/Cylindrical Wave Radiation, Perfectly Matched Boundary, Symmetry, Periodic | Sound Hard | - | COMSOL | [C-acpr-nodes] [C-acpr-shb] [C-acpr-ssb] [C-acpr-pwr] [C-acpr-port] |
| Background Pressure Field (scattered-field formulation): Plane wave (default), Cylindrical, Spherical, User defined | Plane wave | Pa | COMSOL | [C-acpr-bpf] |
| Exterior Field Calculation (Helmholtz-Kirchhoff; variable pext) | pext | Pa | COMSOL | [C-acpr-efc] |
| Mesh: physics-controlled = 5 elements per wavelength; guidance ≈ 10–12 DOFs per wavelength | 5 el/λ | - | COMSOL | [C-acpr-pcm] [C-acpr-mesh] |
| Physics Region object (auto-inserted, scoped to all bodies; choose Acoustic/Structural) | all bodies | - | Ansys | [C-ans-ha] |
| Acoustic material: Density + Speed of Sound (Air and Water Liquid in Fluid Materials library) | - | kg/m³, m/s | Ansys | [C-ans-ha] |
| Analysis Settings > Options: frequency range + number of solution points; Solution Method = Full only | Full | Hz | Ansys | [C-ans-ha] |
| Scattering Controls (Program Controlled default); Advanced > Far-field Radiation Surface (Program Controlled default); Output Controls (pressure always; velocity/energy optional); Damping Controls only with structural physics | Program Controlled | - | Ansys | [C-ans-ha] |
| Excitations: Mass Source, Surface Velocity, Diffuse Sound Field, Incident Wave Source, Port In Duct, Mass Source Rate, Surface Acceleration; BCs: Pressure, Impedance Boundary, Absorption Surface, Radiation Boundary, Absorption Element, Free Surface, Rigid Wall, Symmetry Plane, Port, Far-field Radiation Surface | - | - | Ansys | [C-ans-aloads] |

**(b) Not applicable / do not show**
- Background flow/convection in acpr — interface is for quiescent fluids, "do not involve fluid flow (convective effects)"; flow needs Aeroacoustics interfaces — [C-acpr] [C-acpr-pa]
- Rigid stiffness behaviour on acoustic bodies; joints, springs, bearings, beams on acoustic bodies — not supported — [C-ans-ha]
- Mode-superposition solution method in Ansys Harmonic Acoustics — only Full — [C-ans-ha]
- Non-bonded contact between acoustic bodies / FSI (must be Bonded, MPC or Pure Penalty) — [C-ans-ha]
- 2D, shell or line bodies with Radiation Boundary — 3D solids only — [C-ans-rad]; whole analysis 3D only — [C-ans-ha]
- Structural supports/damping when no structural Physics Region — Damping Controls visible only when Structural Physics is On — [C-ans-ha]

**(c) Results / tools**
- COMSOL: acoustic pressure, SPL Lp (dB re pref); Radiation Pattern 2D/3D polar "bubble" plots with beamwidth/directivity; Octave Band and Directivity plots; Port S-parameters — [C-aco-plots] [C-acpr-port]
- Ansys contours: Pressure, Total/Directional Velocity, Kinetic/Potential Energy, SPL, A-Weighted SPL, Frequency Band SPL — [C-ans-contour]
- Ansys far-field: Far-field SPL, A-weighted SPL, Maximum Pressure, Phase, Directivity, Target Strength, Sound Power Level (polar plots + microphone results) — [C-ans-far]
- Ansys power loss: Transmission Loss, Absorption Coefficient, Return Loss (needs Ports); plus Frequency Response and Waterfall — [C-ans-power] [C-ans-results]

**GUI note:** Ask for frequencies (list/range), fluid c and ρ, SPL reference (20 µPa air / 1 µPa water), sources and an open-boundary choice (radiation BC/PML); derive mesh size from the highest frequency (≥ 5 elements per wavelength).

[C-acpr]: https://doc.comsol.com/6.3/doc/com.comsol.help.aco/aco_ug_pressure.05.002.html
[C-acpr-nodes]: https://doc.comsol.com/6.3/doc/com.comsol.help.aco/aco_ug_pressure.05.003.html
[C-acpr-pa]: https://doc.comsol.com/6.3/doc/com.comsol.help.aco/aco_ug_pressure.05.004.html
[C-acpr-bpf]: https://doc.comsol.com/6.3/doc/com.comsol.help.aco/aco_ug_pressure.05.009.html
[C-acpr-shb]: https://doc.comsol.com/6.3/doc/com.comsol.help.aco/aco_ug_pressure.05.016.html
[C-acpr-ssb]: https://doc.comsol.com/6.3/doc/com.comsol.help.aco/aco_ug_pressure.05.021.html
[C-acpr-efc]: https://doc.comsol.com/6.3/doc/com.comsol.help.aco/aco_ug_pressure.05.027.html
[C-acpr-port]: https://doc.comsol.com/6.3/doc/com.comsol.help.aco/aco_ug_pressure.05.028.html
[C-acpr-pwr]: https://doc.comsol.com/6.3/doc/com.comsol.help.aco/aco_ug_pressure.05.034.html
[C-acpr-pcm]: https://doc.comsol.com/6.3/doc/com.comsol.help.aco/aco_ug_pressure.05.133.html
[C-acpr-mesh]: https://doc.comsol.com/6.3/doc/com.comsol.help.aco/aco_ug_pressure.05.134.html
[C-aco-plots]: https://doc.comsol.com/6.3/doc/com.comsol.help.aco/aco_ug_pressure.05.142.html
[C-ans-ha]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/mech_acous/mech_acous_harmonic_acoustics.html
[C-ans-aloads]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/mech_acous/mech_acous_loads.html
[C-ans-rad]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/mech_acous/mech_acous_radiation.html
[C-ans-results]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/mech_acous/mech_acous_results.html
[C-ans-contour]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/mech_acous/mech_acous_results_contour.html
[C-ans-far]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/mech_acous/mech_acous_far_field_results.html
[C-ans-power]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/mech_acous/mech_acous_power.html

### 3.4 Optics (geometrical ray tracing)

**References:** COMSOL Ray Optics Module, Geometrical Optics (gop); Ansys Zemax OpticStudio (sequential Lens Data Editor + System Explorer).

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Wavelength distribution of released rays: Monochromatic / Polychromatic, specify vacuum wavelength / ..., specify frequency | Monochromatic | - | COMSOL | [C-gop-set] |
| Ray Properties: Vacuum wavelength λ0 (or Ray frequency) | 660 nm (4.54e14 Hz) | m (Hz) | COMSOL | [C-gop-ray] |
| Maximum number of secondary rays (pre-allocated reflected rays at Material Discontinuity) | user entry | - | COMSOL | [C-gop-set] |
| Intensity computation: None / Compute intensity / power / both / graded-media variants | None | - | COMSOL | [C-gop-set] |
| Exterior and unmeshed domains: Optical dispersion model = Specify refractive index (n_ext = 1) / Absolute vacuum / Air, Edlén (T 293.15 K, 1 atm) | Specify refractive index | 1 | COMSOL | [C-gop-set] |
| Use geometry normals for ray-boundary interactions (else mesh normals) | cleared | - | COMSOL | [C-gop-set] |
| Medium Properties: Refractive index = absolute (real part From material, default 1) / relative to air / relative + Abbe number (n_center 1, V 50, T_ref 293.15 K) / dispersion model list (Cauchy, Schott, Sellmeier, ...) | absolute, 1 | 1 | COMSOL | [C-gop-med] |
| Material Discontinuity: refraction + reflection; Release reflected rays = Always / Never / Logical expression | Always | - | COMSOL | [C-gop-md] |
| Wall condition: Freeze (default), Specular reflection, Stick, Disappear, Pass through, Diffuse/Isotropic scattering, Mixed, General reflection | Freeze | - | COMSOL | [C-gop-wall] |
| Release from Grid: Grid type = All combinations (default) / Specified combinations / Cylindrical (R 1 m, 5 radial positions, 10 angles) / Hexapolar; Initial coordinates qx0, qy0, qz0 | All combinations | m | COMSOL | [C-gop-grid] |
| Release from Boundary: Initial position = Projected plane grid (3D default), Number of rays per release N; Ray direction vector = Expression (default) / Hemispherical (Nw 50) / Conical / Lambertian | Expression | - | COMSOL | [C-gop-rfb] |
| Ray Tracing study: times 0–1 ns, step 0.01 ns; or Time step specification = Specify maximum path length -> Length unit (m), Lengths range(0,0.01,1), Characteristic group velocity c_const; Stop condition (None / No active rays remaining / ...) | Specify time steps | s or m | COMSOL | [C-raystudy] |
| Results (default plots): None / Plot spot diagram / Plot spot diagram and geometric MTF | None (Ray Trajectories only) | - | COMSOL | [C-gop-set] |
| Lens Data Editor columns: Surface Number & Type, Comment, Radius, Thickness, Material, Clear Semi-Diameter (or Semi-Diameter), Chip Zone, Mechanical Semi-Diameter, Conic, TCE, other parameters | - | lens units; Conic dimensionless | OpticStudio | [C-zmx-cols] [C-zmx-radius] [C-zmx-conic] |
| Thickness = distance to next surface; image-surface thickness unused; sign flips after each mirror | - | lens units | OpticStudio | [C-zmx-thick] |
| Material = glass name from a loaded catalog (Schott catalog default); "MIRROR" for mirrors | Schott | - | OpticStudio | [C-zmx-mat] |
| Clear Semi-Diameter: automatic solve = aperture passing all rays from all fields; typed value marked "U" | automatic | lens units | OpticStudio | [C-zmx-csd] |
| System Explorer > Aperture type: Entrance Pupil Diameter, Image Space F/#, Object Space NA, Float By Stop Size, Paraxial Working F/#, Object Cone Angle | - | lens units / - / deg | OpticStudio | [C-zmx-apt] |
| System Explorer > Fields: Type, Normalization; per field X, Y, Weight, VDX, VDY, VCX, VCY, Tangential Angle | - | - | OpticStudio | [C-zmx-fields] |
| System Explorer > Wavelengths: values, weights, primary wavelength; in µm in air at system temperature 20 °C, 1.0 atm | 20 °C, 1 atm | µm | OpticStudio | [C-zmx-wave] |

**(b) Not applicable / do not show**
- Volume mesh controls for homogeneous media — rays cross exterior/unmeshed domains, treated as homogeneous; only release entities must be meshed ("Treat unmeshed releasing entities as errors" on by default) — [C-gop-set]
- Mesh-size-driven accuracy of curved surfaces — reflection/refraction normals come from the boundary mesh unless "Use geometry normals" is on, so boundary-mesh/shape-order settings matter instead — [C-gop-set]
- "Pass through" wall as a lens surface — it does not refract; use Material Discontinuity — [C-gop-wall]
- Wavelength in vacuum in OpticStudio — wavelengths are referenced to air at system T/p — [C-zmx-wave]
- Structural fixtures/loads, contact, material yield — NOT CONFIRMED (not in any ray-tracing input list; deformed-geometry ray tracing needs "Include geometric nonlinearity" with Solid Mechanics [C-raystudy])

**(c) Results / tools**
- COMSOL: Ray Trajectories (default plot); Spot Diagram (2D plot group on Ray or Intersection Point 3D dataset; filters by wavelength (632.8 nm ± 1 nm) / release feature; best-focus search); geometric MTF via spot-diagram option — [C-gop-set] [C-spot]; Optical Aberration plot (6.4 docs) — [C-roptics-results]
- OpticStudio: Standard Spot Diagram (hexapolar/square/dithered; RMS and GEO radius, referenced to chief ray by default), Ray Aberration (ray fan), FFT MTF, Cross Section layout, 3D Viewer — [C-zmx-spot] [C-zmx-rayfan] [C-zmx-mtf] [C-zmx-cross] [C-zmx-3d]

**GUI note:** A lens study is a surface table (radius, thickness, glass, semi-diameter, conic) + aperture/field/wavelength lists; ray count and release pattern (grid/hexapolar) replace mesh controls, and the run length is a path length, not a time.

[C-gop-set]: https://doc.comsol.com/6.3/doc/com.comsol.help.roptics/roptics_ug_optics.6.03.html
[C-gop-ray]: https://doc.comsol.com/6.3/doc/com.comsol.help.roptics/roptics_ug_optics.6.05.html
[C-gop-med]: https://doc.comsol.com/6.3/doc/com.comsol.help.roptics/roptics_ug_optics.6.06.html
[C-gop-md]: https://doc.comsol.com/6.3/doc/com.comsol.help.roptics/roptics_ug_optics.6.07.html
[C-gop-wall]: https://doc.comsol.com/6.3/doc/com.comsol.help.roptics/roptics_ug_optics.6.09.html
[C-gop-rfb]: https://doc.comsol.com/6.3/doc/com.comsol.help.roptics/roptics_ug_optics.6.14.html
[C-gop-grid]: https://doc.comsol.com/6.3/doc/com.comsol.help.roptics/roptics_ug_optics.6.19.html
[C-raystudy]: https://doc.comsol.com/6.3/doc/com.comsol.help.roptics/roptics_ug_modeling.5.29.html
[C-spot]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_results.37.174.html
[C-roptics-results]: https://doc.comsol.com/6.4/doc/com.comsol.help.roptics/roptics_introduction.2.05.html
[C-zmx-cols]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/Data_Columns.html
[C-zmx-radius]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/Radius.html
[C-zmx-thick]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/Thickness.html
[C-zmx-mat]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/Material.html
[C-zmx-csd]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/Clear_Semi_Diameter_or_Semi_Diameter.html
[C-zmx-conic]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/Conic.html
[C-zmx-apt]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/Aperture_Type.html
[C-zmx-fields]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/Fields.html
[C-zmx-wave]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/Wavelengths.html
[C-zmx-spot]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/Standard_Spot_Diagram.html
[C-zmx-rayfan]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/Ray_Aberration_Aberrations.html
[C-zmx-mtf]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/FFT_MTF.html
[C-zmx-cross]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/Cross_Section.html
[C-zmx-3d]: https://ansyshelp.ansys.com/public/Views/Secured/Zemax/v251/en/OpticStudio_User_Guide/OpticStudio_Help/topics/3D_Viewer.html

---

## 4. Rotors, batteries, multibody and radiation

### 4.1 Rotor dynamics (Campbell / critical speeds / unbalance)

**References:** Ansys Mechanical 2024 R2 (Modal + Rotordynamics Controls, Bearing, Rotational Velocity, Campbell Diagram chart); ROSS (stable docs, Petrobras open source).

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Analysis Settings > Solver Controls > **Damped** | No (must be **Yes** for rotordynamics) | - | Ansys | [D-ans-modal], [D-ans-rdc] |
| Rotordynamics Controls > **Coriolis Effect** | Off; set **On, Stationary Reference Frame** (valid only if Damped = Yes) | - | Ansys | [D-ans-rdc] |
| Rotordynamics Controls > **Campbell Diagram** | Off (On only if Coriolis On) | - | Ansys | [D-ans-rdc] |
| **Number of Points** (Campbell solve points; also rows of Rotational Velocity table) | 2 (minimum 2) | - | Ansys | [D-ans-rdc] |
| **Max Modes to Find** | 6 | - | Ansys | [D-ans-modal] |
| **Rotational Velocity**: Define By Vector (default: Magnitude + Axis) or Components; Magnitude Constant / Tabular / Function | values must be **ascending** when Campbell is On | rad/s or RPM (unit system) | Ansys | [D-ans-rotvel], [D-ans-camp] |
| **Bearing** (Connections): Connection Type Body-Ground / Body-Body; **Rotation Plane** None (default) / X-Y / Y-Z / X-Z; **K11 K22 K12 K21**, **C11 C22 C12 C21** constant or Tabular vs rotational velocity; Behavior Rigid (default) / Deformable / Beam; Pinball Region | - | stiffness, damping (project unit system) | Ansys | [D-ans-brg] |
| `ShaftElement(L, idl, odl, idr=idl, odr=odl, material, shear_effects=True, rotary_inertia=True, gyroscopic=True)` | as shown | m | ROSS | [D-ross-shaft] |
| `Material(name, rho, E, G_s, Poisson)` (density + any 2 of E, G_s, Poisson) | - | kg/m³, Pa | ROSS | [D-ross-mat] |
| `DiskElement(n, m, Id, Ip)` or `DiskElement.from_geometry(n, material, width, i_d, o_d)` | - | SI (mass, inertia; units not stated on page) | ROSS | [D-ross-disk] |
| `BearingElement(n, kxx, cxx, kyy=kxx, cyy=cxx, kxy=0, kyx=0, cxy=0, cyx=0, mxx=0, speed=None, frequency=None, interpolation='pchip')` | as shown | N/m, N·s/m, kg; speed/frequency axes in rad/s | ROSS | [D-ross-brg] |
| `run_campbell(speed_range, frequencies=6, frequency_type='wd')` | 6 modes, damped | rad/s | ROSS | [D-ross-camp] |
| `run_modal(speed, num_modes=…)` (one speed per call) | - | rad/s | ROSS | [D-ross-tut-an] |
| `run_critical_speed(speed_range=None, num_modes=12, rtol=0.005)` | as shown | rad/s | ROSS | [D-ross-crit] |
| `run_unbalance_response(node, unbalance_magnitude, unbalance_phase, speed_range=None)` | speed_range 0 to 1.5 x highest damped natural frequency | kg·m, rad, rad/s | ROSS | [D-ross-unb] |

**(b) Not applicable / do not show**
- Forces/pressures in a stand-alone modal/Campbell study — only Rotational Velocity and Thermal Condition loads are supported; supports allowed except non-zero Displacement, Remote Displacement, Velocity — [D-ans-modal]
- Bearing damping in undamped modal, static, eigenvalue buckling, response spectrum — not applied there — [D-ans-brg]
- Rotational Velocity in a modal that is linked to a Static Structural (pre-stressed) analysis — not available — [D-ans-modal]
- Tabular (Step Varying) rotational velocity — Static Structural only — [D-ans-rotvel]
- Unbalance mass/phase — belongs to the unbalance-response run, not to Campbell/modal (`run_campbell` has no unbalance argument) — [D-ross-camp], [D-ross-unb]
- 3-D solid mesh controls for a ROSS model — rotor is 1-D beam elements (12-DOF ShaftElement) plus lumped disks/bearings — [D-ross-shaft]
- Single "speed" field for Campbell — needs a speed list/range (Ansys: ≥2 ascending points; ROSS: array) — [D-ans-rdc], [D-ross-camp]

**(c) Results / tools**
- Campbell Diagram chart (Solution > Insert > Campbell Diagram): each line = whirl mode vs speed, labelled **FW / BW / UNDETERMINED / UNSTABLE**; black **ratio line** (Ratio default 1.0) with red triangles at **critical speeds** (Critical Speed default Yes); Y Axis Data **Frequency (default) / Stability / Logarithmic Decrement / Modal Damping Ratio**; Sorting default Yes; Stable Motion Sign (log dec) default Stable - Negative; X axis in rad/s or RPM — [D-ans-camp]
- Damped modal Tabular Data: Stability (real part; negative = stable), Damped Frequency, Modal Damping Ratio, Logarithmic Decrement — [D-ans-modal]
- ROSS: Campbell returns damped natural frequencies, log dec and whirl values (FW/BW); `campbell.plot(harmonics=[0.5, 1])`; `modal.plot_mode_2d/plot_mode_3d(mode)`; unbalance `.plot_magnitude() / .plot_phase() / .plot_polar_bode() / .plot_deflected_shape()`; `run_critical_speed` gives critical speeds + damping ratios/log dec — [D-ross-tut-an], [D-ross-unb], [D-ross-crit]

**GUI note:** Rotor study = speed list (ascending, show RPM, store rad/s) + bearing K/C tables (optionally speed-dependent); auto-enable damping + gyroscopic/Coriolis; default result = Campbell with 1x line, FW/BW labels and critical-speed markers, plus a stability/log-dec toggle.

[D-ans-rdc]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_rotordyn_controls.html
[D-ans-camp]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_campbell_diagram_results.html
[D-ans-modal]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_modal_analysis_type.html
[D-ans-rotvel]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_Rotational_Velocity.html
[D-ans-brg]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_bearings.html
[D-ross-shaft]: https://ross.readthedocs.io/en/stable/references/generated/elements/ross.ShaftElement.html
[D-ross-disk]: https://ross.readthedocs.io/en/stable/references/generated/elements/ross.DiskElement.html
[D-ross-brg]: https://ross.readthedocs.io/en/stable/references/generated/elements/ross.BearingElement.html
[D-ross-mat]: https://ross.readthedocs.io/en/stable/references/generated/material/ross.Material.html
[D-ross-camp]: https://ross.readthedocs.io/en/stable/references/generated/rotor/ross.Rotor.run_campbell.html
[D-ross-crit]: https://ross.readthedocs.io/en/stable/references/generated/rotor/ross.Rotor.run_critical_speed.html
[D-ross-unb]: https://ross.readthedocs.io/en/stable/references/generated/rotor/ross.Rotor.run_unbalance_response.html
[D-ross-tut-an]: https://ross.readthedocs.io/en/stable/user_guide/tutorial_analyses_part_1.html

### 4.2 Batteries (electrochemical cell models)

**References:** COMSOL 6.4 Battery Design Module (Lithium-Ion Battery `liion`, Battery with Binary Electrolyte, Lumped Battery `lb`); PyBaMM (docs v26.12).

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Model Wizard: Electrochemistry > Batteries > Lithium-Ion Battery; study **Time Dependent with Initialization** | - | - | COMSOL | [D-cs-wiz] |
| Charge Balance Model: **Binary 1:1 liquid electrolyte** / **Single-ion conductor** (solid electrolytes; no salt concentration solved) | - | - | COMSOL liion | [D-cs-liion] |
| Cell Settings: **Define cell state of charge (SOC) and initial charge inventory** -> SOC and Initial Charge Distribution node (initial SOC by cell voltage, cell SOC, electrode potentials or charge inventories) | off | 1, V | COMSOL liion | [D-cs-liion] |
| Domains: Negative/Positive **Porous Electrode** + **Separator** (default nodes Separator, Insulation, Initial Values) | - | - | COMSOL liion | [D-cs-liion] |
| Porous Electrode: **Electrode volume fraction εs**, **Electrolyte volume fraction εl**; Effective Transport Parameter Correction; Film Resistance (SEI) | εs = εl = 0.4 | 1 | COMSOL | [D-cs-pe] |
| Particle Intercalation: **Initial species concentration cs,init** or **Initial electrode potential**; **Maximum species concentration cs,max**; **Intercalation diffusivity Ds**; transport model Fick's law / Baker-Verbrugge / No spatial gradients; **Particle type** Spheres (default) / Cylinders / Flakes + **Particle mean center-surface distance rp**; **Operational potential limits Emax/Emin**; Particle Discretization (distribution, element order) | Spheres | mol/m³, m²/s, m, V | COMSOL | [D-cs-pi] |
| Boundaries: ground on negative tab + **Electrode Current** on positive tab (tutorial: 4 C charge, 20 % -> 90 % SOC) | - | A | COMSOL | [D-cs-tut] |
| Lumped Battery **Operation mode**: Galvanostatic (Applied current, can be multiple of `lb.I_1C_cell`) / Potentiostatic / Power / Charge-discharge cycling (CC, CV, rest) / Circuit voltage source / Load Cycle | - | A, V, W | COMSOL lb | [D-cs-lb] |
| Lumped Battery: Model **Lumped cell** or **Two electrodes** (= single-particle model); **Initial battery cell capacity**; **Initial cell state of charge**; Cell Equilibrium Potential (OCV vs SOC); Battery Volume (heat source) | - | C (A·s), 1, m³ | COMSOL lb | [D-cs-lb], [D-cs-lbnodes] |
| Voltage Losses: **Ohmic overpotential at 1C**; optional activation overpotential (dimensionless charge exchange current), concentration overpotential (Particle diffusion with diffusion time constant, or RC pair) | - | V, s | COMSOL lb | [D-cs-lbvl] |
| Model: `pybamm.lithium_ion.SPM()` / `SPMe()` / `DFN()` (also MPM, Newman-Tobias, MSMR; equivalent-circuit models in a separate section) | DFN in tutorial 1 | - | PyBaMM | [D-pb-t2], [D-pb-models] |
| `pybamm.ParameterValues("Chen2020")` e.g. Nominal cell capacity 5.0 A.h, Current function 5.0 A, Lower/Upper voltage cut-off 2.5/4.2 V, Ambient temperature 298.15 K, particle radii 5.86e-6 / 5.22e-6 m | as listed | SI | PyBaMM | [D-pb-t4] |
| `pybamm.Experiment([...], period="1 minute", temperature=None, termination=None)`; steps "Discharge at 1C until 3.3 V", "Rest for 1 hour", "Charge at 1 A until 4.1 V", "Hold at 4.1 V until 50 mA" | period 1 minute | C-rate, A, W, V, s | PyBaMM | [D-pb-exp], [D-pb-t5] |
| `sim.solve([0, 3600])` (time window, no experiment) / `sim.solve()` (with experiment) | - | s | PyBaMM | [D-pb-t1], [D-pb-t5] |

**(b) Not applicable / do not show**
- Structural fixtures and loads — not part of battery interfaces; particle stress is computed internally from concentration-driven volume change when "Calculate stress and strain" is ticked (needs E, ν only) — [D-cs-pi]
- Electrode geometry, particle radius, volume fractions for a **Lumped Battery** — it uses only lumped cell parameters (capacity, SOC, OCV, overpotentials) — [D-cs-lb], [D-cs-lbvl]
- Electrolyte salt concentration inputs when Single-ion conductor is chosen — disabled — [D-cs-liion]
- A fixed solve time window when an Experiment is used — tutorial 5 calls `sim.solve()` with no window; the steps' "until"/"for" define duration — [D-pb-t5]
- Particle-dimension mesh shown as part of the 3-D geometry mesh — it is a separate "extra dimension" discretization — [D-cs-liion], [D-cs-pi]

**(c) Results / tools**
- Cell voltage vs time; potential in current-collector foils; electrolyte current density in the separator (utilization) — [D-cs-tut]
- Particle concentration via `liion.cs_surface / cs_center / cs_average` and `atxd1/2/3` extra-dimension operators — [D-cs-liion]
- Heat source `lb.Qh` (W/m³) for coupling to Heat Transfer — [D-cs-lb]
- PyBaMM `sim.plot()` / `pybamm.dynamic_plot(sims)` (compare models), `sim.plot(output_variables=["Electrolyte concentration [mol.m-3]", "Voltage [V]"])`, `model.variable_names()`; `sim.solution.cycles[0].plot()` per cycle — [D-pb-t1], [D-pb-t2], [D-pb-t3], [D-pb-t5]

**GUI note:** Ask for model fidelity (lumped / SPM / SPMe / DFN), then a cycling protocol (C-rate steps with cut-offs) and initial SOC; never ask for fixtures. Default plots: V(t), SOC(t), current, surface concentration, heat source.

[D-cs-wiz]: https://doc.comsol.com/6.4/doc/com.comsol.help.battery/battery_introduction.02.05.html
[D-cs-tut]: https://doc.comsol.com/6.4/doc/com.comsol.help.battery/battery_introduction.02.04.html
[D-cs-liion]: https://doc.comsol.com/6.4/doc/com.comsol.help.battery/battery_ug_electrochem_battery.06.02.html
[D-cs-pe]: https://doc.comsol.com/6.4/doc/com.comsol.help.battery/battery_ug_electrochem_battery.06.46.html
[D-cs-pi]: https://doc.comsol.com/6.4/doc/com.comsol.help.battery/battery_ug_electrochem_battery.06.47.html
[D-cs-lb]: https://doc.comsol.com/6.4/doc/com.comsol.help.battery/battery_ug_electrochem_battery.06.20.html
[D-cs-lbnodes]: https://doc.comsol.com/6.4/doc/com.comsol.help.battery/battery_ug_electrochem_battery.06.21.html
[D-cs-lbvl]: https://doc.comsol.com/6.4/doc/com.comsol.help.battery/battery_ug_electrochem_battery.06.25.html
[D-pb-models]: https://docs.pybamm.org/en/stable/source/api/models/lithium_ion/index.html
[D-pb-exp]: https://docs.pybamm.org/en/stable/source/api/experiment/experiment.html
[D-pb-t1]: https://docs.pybamm.org/en/stable/source/examples/notebooks/getting_started/tutorial-1-how-to-run-a-model.html
[D-pb-t2]: https://docs.pybamm.org/en/stable/source/examples/notebooks/getting_started/tutorial-2-compare-models.html
[D-pb-t3]: https://docs.pybamm.org/en/stable/source/examples/notebooks/getting_started/tutorial-3-basic-plotting.html
[D-pb-t4]: https://docs.pybamm.org/en/stable/source/examples/notebooks/getting_started/tutorial-4-setting-parameter-values.html
[D-pb-t5]: https://docs.pybamm.org/en/stable/source/examples/notebooks/getting_started/tutorial-5-run-experiments.html

### 4.3 Multibody (rigid-body motion)

**References:** SOLIDWORKS Motion 2024 (MotionManager: Animation / Basic Motion / Motion Analysis); MSC Adams (official docs not reachable).

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Study type: **Animation** (no mass/gravity), **Basic Motion** (approximate: mass, collisions, gravity), **Motion Analysis** (full physics, SOLIDWORKS Motion add-in, Premium) | - | - | SW | [D-sw-types], [D-sw-ma] |
| Motion Study Properties: **Frames per second** (frames captured; not playback speed); units of all inputs follow Document Units | - | 1/s | SW | [D-sw-props] |
| Basic Motion: **Geometry Accuracy**, **3D Contact Resolution** | slider | - | SW | [D-sw-props] |
| Motion Analysis: Animate during simulation; **Replace redundant mates with bushings** (+ Bushing Parameters); 3D Contact Resolution; **Use Precise Contact**; **Accuracy**; **Cycle settings** (Cycle rate cycles/s or Cycle time s) | - | - | SW | [D-sw-props] |
| Advanced Options: **Integrator Type** GSTIFF (default) / SI2_GSTIFF / WSTIFF; **Maximum Iterations**; Initial / Minimum / **Maximum Integrator Step Size** (set to order of short events, e.g. impacts); Jacobian Re-evaluation | GSTIFF; Max iterations 25 | s | SW | [D-sw-adv], [D-sw-integ] |
| **Motor**: Rotary / Linear (Actuator) / Path Mate Motor (MA only); Motion: **Constant speed**, **Distance** (Displacement, Start time, Duration), **Oscillating** (Displacement, Frequency, Phase Shift), **Servo Motor** (MA only; displacement/velocity/acceleration), **Segments**, **Data Points**, **Expression** (Function Builder), Load Function from File | - | document units | SW | [D-sw-motor] |
| **Gravity**: Direction Reference (face / edge / X, Y, Z) + Numeric gravity value; one per assembly | standard gravity | document units | SW | [D-sw-grav] |
| **Spring**: Linear (Basic + MA) / Torsional (MA only); Spring Constant, Exponent of Spring Force Expression, Free Length / Free Angle; optional Damper section (MA) | free length = current distance | document units | SW | [D-sw-spring] |
| **Damper** (MA only): Linear / Torsional; Damping Constant c, Exponent n (force = -c·v^n, n in ±1..±4) | - | document units | SW | [D-sw-damper] |
| **Force** (MA only): Linear Force / Torsional Force (torque); Action only / Action & reaction; Force Function Constant / ... | - | document units | SW | [D-sw-force] |
| **Contact**: Solid Bodies / Curves (MA only); contact groups; **Material** pair (MA only, overrides part materials) or Elastic Properties: **Impact** (Stiffness k, Exponent e, Max. damping cmax, Penetration dmax; Fn = k·g^e + step(g,0,0,dmax,cmax)·dg/dt) or **Restitution coefficient**; **Friction** (MA): Dynamic/Static Friction Velocity and Coefficient | material-derived | document units | SW | [D-sw-contact] |
| Adams: parts, joints, motions, forces, simulation End Time / Steps | - | - | MSC Adams | NOT CONFIRMED (Hexagon docs require Nexus login); SW can export a Motion Analysis study to an ADAMS dataset (.adm) [D-sw-ma] |

**(b) Not applicable / do not show**
- FE mesh / element size, stress, strain, FOS — bodies are rigid (6 DOF per rigid body); the only "mesh" knobs are contact tessellation (Geometry Accuracy, 3D Contact Resolution) — [D-sw-dof], [D-sw-props]; loads go to SOLIDWORKS Simulation via **Load-bearing Faces/Edges** — [D-sw-motor], [D-sw-spring], [D-sw-ma]
- FE fixtures — supports are mates/joints; Motion Analysis computes DOF and redundant mates (Mates > Degrees of Freedom) — [D-sw-dof]
- Gravity, springs, contact in **Animation**; dampers, forces, torsional springs, curve contact, results/plots in **Basic Motion** — [D-sw-elem], [D-sw-spring], [D-sw-contact], [D-sw-results]
- Motor "force/torque" input — motors prescribe motion regardless of mass; resisting elements raise motor power, not slow it — [D-sw-elem], [D-sw-motor]
- Contact friction/material pairs outside Motion Analysis — MA only — [D-sw-contact]

**(c) Results / tools**
- Results and Plots (Motion Analysis only): categories **Displacement/Velocity/Acceleration** (Trace Path, Center of Mass Position, linear/angular displacement, velocity, acceleration), **Forces** (Motor Force/Torque, Reaction Force/Moment, Friction Force/Moment, Contact Force), **Momentum/Energy/Power** (translational/angular momentum, kinetic energies, Potential Energy Delta, **Power Consumption**), **Other Quantities** (Euler angles, Pitch/Yaw/Roll, Rodriguez, Bryant, Projection angles, Reflected Load Mass/Inertia); plot vs Time / Frame / another result; Reference Part; motion data sensors (Model Max/Min/Average) — [D-sw-results], [D-sw-rescat]
- Degrees of Freedom dialog (DOF + redundant mates); Find Interferences Over Time; export to ADAMS (.adm) — [D-sw-dof], [D-sw-ma]

**GUI note:** Keep the three-tier study type and grey out elements per tier; motors = prescribed motion with power output; contact = material pair or impact/restitution parameters; expose integrator + max step size for impacts; no FE mesh/fixtures panel.

[D-sw-types]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/c_deciding_which_motion_study.htm
[D-sw-ma]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/c_Motion_Analysis.htm
[D-sw-elem]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/c_motion_study_elements_overview.htm
[D-sw-props]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/HIDD_MOTION_STUDY_PROPERTIES.htm
[D-sw-adv]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/HIDD_MOTION_STUDY_CM_ADV_OPTS.htm
[D-sw-integ]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/c_integration_methods_analysis.htm
[D-sw-motor]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/HIDD_DVE_AEMSIM_MOTORS_NEW.htm
[D-sw-grav]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/HIDD_DVE_SIM_GRAVITY.htm
[D-sw-spring]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/HIDD_DVE_SIM_SPRINGS.htm
[D-sw-damper]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/HIDD_DVE_SIM_DAMPERS.htm
[D-sw-force]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/HIDD_DVE_SIM_FORCE.htm
[D-sw-contact]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/HIDD_DVE_SIM_3DCONTACT.htm
[D-sw-results]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/HIDD_DVE_COSMOS_RESULTS.htm
[D-sw-rescat]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/r_cats_subcats_motion_results.htm
[D-sw-dof]: https://help.solidworks.com/2024/english/SolidWorks/motionstudies/c_degrees_freedom_motion.htm

### 4.4 Radiation shielding (Monte Carlo transport / slab attenuation)

**References:** Geant4 11.x Book for Application Developers + Physics List Guide; MCNP (LANL manual LA-12625-M v4B and LANL MCNP6.3 workshop LA-UR-22-29859); NIST XCOM / X-ray mass attenuation tables.

**(a) Inputs**

| Input (UI label) | Default | Units | Product | Source |
|---|---|---|---|---|
| Geometry solid e.g. `G4Box(name, pX, pY, pZ)` — **half-lengths** | - | length | Geant4 | [D-g4-solids] |
| Material via `G4NistManager::Instance()->FindOrBuildMaterial("G4_WATER")` (NIST names e.g. G4_Pb, G4_CONCRETE density 2.3, G4_POLYETHYLENE 0.94, G4_WATER 1.0) | - | g/cm³ | Geant4 | [D-g4-mat], [D-g4-matnames] |
| Physics list: **Shielding** (deep shielding, neutron transport; HP neutron models < 20 MeV, needs G4NDL) / **QBBC** (medical, space) / **FTFP_BERT** (default; collider, cosmic) | FTFP_BERT is the Geant4 default | - | Geant4 | [D-g4-shield], [D-g4-qbbc], [D-g4-ftfp] |
| Production threshold (range cut, SetCut / `/run/setCut`) | value NOT CONFIRMED in official guide (0.7 mm seen only in training slides) | length | Geant4 | [D-g4-cut] |
| Primary: `G4ParticleGun` SetParticleDefinition / SetParticleEnergy / SetParticlePosition / SetParticleMomentumDirection, or GPS `/gps/particle` (default geantino), `/gps/energy` (default 1 MeV; `/gps/ene/mono` recommended), `/gps/direction` (default 1,0,0), `/gps/pos/type` (Point default) | as shown | MeV, cm | Geant4 | [D-g4-gun], [D-g4-gps] |
| Scoring: `/score/create/boxMesh`, `/score/mesh/boxSize`, `/score/mesh/nBin`, `/score/quantity/energyDeposit` (or doseDeposit), `/score/filter/particle`, `/score/close` | - | - | Geant4 | [D-g4-score] |
| Number of events `/run/beamOn N` | - | histories | Geant4 | [D-g4-run] |
| MCNP input: title, **Cell cards** / blank line / **Surface cards** / blank line / **Data cards** | - | cm | MCNP | [D-mcnp4b] p.31 |
| `MODE` N (default) / N P / P / E / P E / N P E | N | - | MCNP | [D-mcnp4b] p.34 |
| `IMP:N` cell importances (0 terminates the history) | - | - | MCNP | [D-mcnp4b] p.34-35 |
| `SDEF POS= CEL= ERG= WGT= TME= PAR=` | POS 0 0 0, ERG 14 MeV, WGT 1, TME 0, isotropic | cm, MeV | MCNP | [D-mcnp4b] p.35 |
| `Mn` material cards (ZAID + fraction), `Fn` tallies, `En` energy bins, `NPS` histories | - | - | MCNP | [D-mcnp4b] p.34 |
| Tallies: F1 surface current, F2 surface flux, **F4 track-length cell flux**, F5 point detector, F6 energy deposition, F7 fission energy, F8 pulse height | - | per source particle | MCNP | [D-mcnp4b] p.36 |
| Dose response (DE/DF): MCNP6.3 removed built-in IC=10-40 fluence-to-dose functions; tables are in the manual's Response Functions appendix | - | - | MCNP6.3 | [D-mcnp63ws] slide 21 |
| XCOM: Element / Compound (formula) / Mixture (weight fractions) + energies | standard grid | MeV (1 keV-100 GeV) | NIST | [D-xcom], [D-xcom-form] |
| Narrow-beam slab: I/I0 = exp[-(μ/ρ)·x], x = ρ·t (mass thickness); e.g. Pb μ/ρ = 7.102E-02 cm²/g at 1 MeV | - | cm²/g, g/cm² | NIST | [D-nist-mu], [D-nist-pb] |

**(b) Not applicable / do not show**
- FE mesh, fixtures, structural/thermal loads — geometry is cells bounded by surfaces (MCNP) / G4 solids; Geant4 scoring mesh is only tally binning — [D-mcnp4b] p.31, [D-g4-score]
- Time step / end time — run length = number of histories (`NPS`, `/run/beamOn`) — [D-mcnp4b] p.34, [D-g4-run]
- "Built-in" MCNP dose conversion (IC 10-40) on MCNP6.3 — removed; supply response tables — [D-mcnp63ws]
- Simple exp(-μx) for thick/broad-beam shields — NIST defines it for a narrow monoenergetic beam; broad-beam buildup: NOT CONFIRMED (not researched) — [D-nist-mu]

**(c) Results / tools**
- MCNP tally mean with relative error R; guidance: R 0.5-1 garbage, 0.2-0.5 factor of a few, 0.1-0.2 questionable, < 0.10 generally reliable (not point detectors), < 0.05 reliable for point detectors — [D-mcnp4b] p.141
- MCNP 10 statistical checks on the tally fluctuation chart bin: mean trend, R magnitude (< 0.05 point / < 0.10 other), R monotonic decrease and 1/√N, VOV < 0.10, VOV decrease and 1/N, constant FOM, FOM behaviour, f(x) SLOPE > 3 — [D-mcnp4b] p.155-156
- Geant4 `/score/drawProjection`, `/score/drawColumn` (mesh colour maps), `/score/dumpQuantityToFile` (CSV) — [D-g4-score]
- XCOM tables/graphs: coherent, incoherent, photoelectric, pair (nuclear + electron field), total with/without coherent — [D-xcom]

**GUI note:** Shielding study = source (particle, energy, direction, position) + slab layers (material, thickness) + histories + tallies; show results with ± relative error and a pass/fail of the statistical checks; no mesh-size/fixture panels. Label G4Box inputs as half-lengths.

[D-g4-solids]: https://geant4-userdoc.web.cern.ch/UsersGuides/ForApplicationDeveloper/html/Detector/Geometry/geomSolids.html
[D-g4-mat]: https://geant4-userdoc.web.cern.ch/UsersGuides/ForApplicationDeveloper/html/Detector/material.html
[D-g4-matnames]: https://geant4-userdoc.web.cern.ch/UsersGuides/ForApplicationDeveloper/html/Appendix/materialNames.html
[D-g4-shield]: https://geant4.web.cern.ch/documentation/dev/plg_html/PhysicsListGuide/reference_PL/Shielding.html
[D-g4-qbbc]: https://geant4.web.cern.ch/documentation/dev/plg_html/PhysicsListGuide/reference_PL/QBBC.html
[D-g4-ftfp]: https://geant4.web.cern.ch/documentation/dev/plg_html/PhysicsListGuide/reference_PL/FTFP_BERT.html
[D-g4-cut]: https://geant4-userdoc.web.cern.ch/UsersGuides/ForApplicationDeveloper/html/TrackingAndPhysics/thresholdVScut.html
[D-g4-gun]: https://geant4-userdoc.web.cern.ch/UsersGuides/ForApplicationDeveloper/html/GettingStarted/eventDef.html
[D-g4-gps]: https://geant4-userdoc.web.cern.ch/UsersGuides/ForApplicationDeveloper/html/GettingStarted/generalParticleSource.html
[D-g4-score]: https://geant4-userdoc.web.cern.ch/UsersGuides/ForApplicationDeveloper/html/Detector/commandScore.html
[D-g4-run]: https://geant4-userdoc.web.cern.ch/UsersGuides/ForApplicationDeveloper/html/GettingStarted/executeProgram.html
[D-mcnp4b]: https://faculty.kfupm.edu.sa/PHYS/aanaqvi/Mcnp4b.pdf
[D-mcnp63ws]: https://www.osti.gov/servlets/purl/1898137
[D-xcom]: https://physics.nist.gov/PhysRefData/Xcom/Text/intro.html
[D-xcom-form]: https://physics.nist.gov/PhysRefData/Xcom/html/xcom1.html
[D-nist-mu]: https://physics.nist.gov/PhysRefData/XrayMassCoef/chap2.html
[D-nist-pb]: https://physics.nist.gov/PhysRefData/XrayMassCoef/ElemTab/z82.html

Source notes: [D-mcnp4b] = LANL manual LA-12625-M (MCNP 4B, 1997) in a university-hosted copy, page numbers = PDF pages (mcnp.lanl.gov refused connections from this machine); card syntax is long-standing, and 6.3 changes such as the DE/DF removal come from [D-mcnp63ws] (LANL MCNP6.3 workshop LA-UR-22-29859, ICRS14 2022). SOLIDWORKS help was read through the page's embedded Next.js JSON (2024 English).

---

## 5. Cross-cutting tools

### 5.1 Mesh controls

**SOLIDWORKS Mesh PropertyManager** (Run ▾ > Create Mesh; right-click Mesh) — [M-sw-mesh]

| Control | Mesher | Meaning / default | Source |
|---|---|---|---|
| Mesh Density slider (Coarse ↔ Fine) + Reset | all | Coarse = 2 × default global size, Fine = ½ × default | [M-sw-mesh] |
| Mesher choice: Standard (Voronoi-Delaunay) / Curvature-based / **Blended curvature-based** | — | Blended curvature-based is the default for new studies | [M-sw-mesh], [M-sw-mesh-options] |
| Unit; **Global Size** | Standard only | default suggested from model volume and surface area | [M-sw-mesh] |
| **Tolerance** | Standard only | default 5 % of global size (min of that, 30 % of smallest mesh-control size, user value); nodes closer than this are merged | [M-sw-mesh] |
| Automatic transition | Standard only | auto-refines small features/holes/fillets | [M-sw-mesh] |
| **Maximum element size / Minimum element size** | curvature-based | max used at lowest curvature, min at highest curvature | [M-sw-mesh] |
| **Min number of elements in a circle** | curvature-based | element size from elements per hypothetical circle (help example uses 8 → 45° per element); Blended clamps to [min, max], Curvature-based enforces it even outside | [M-sw-mesh], [M-sw-mesh-circle] |
| **Element size growth ratio** | curvature-based | global growth ratio from high-curvature regions; default NOT CONFIRMED | [M-sw-mesh] |
| Calculate Minimum Element Size (from min curvature radius and/or mesh-control size) | Blended only | Calculate → Apply | [M-sw-mesh] |
| **Jacobian points**: 4, 16, 29 Gaussian points, or At Nodes | High quality only | 16 for new studies | [M-sw-mesh] |
| Draft Quality Mesh (4-node tet / 3-node tri) vs High (10-node tet / 6-node tri) | all | High is default for final results | [M-sw-mesh], [M-sw-mesh-defaults] |
| Automatic Trials for Solid + Number of trials (size × 0.8 per trial) | Standard | — | [M-sw-mesh] |
| Remesh failed parts independently; Render shell thickness in 3D; Render beam profile; Issue warning for distorted elements; Save settings without meshing; Run (solve) the analysis | — | — | [M-sw-mesh] |
| Mesh quality checks: Aspect ratio (good mesh: < 5 for ≥ 90 % of elements), Jacobian ratio (high-quality elements only) | — | Mesh Quality Plot | [M-sw-mesh-quality] |

**Ansys Meshing (Mechanical Mesh object, Sizing group)** — Use Adaptive Sizing = Yes by default for Mechanical/Electromagnetics/Explicit physics preference → Resolution, Mesh Defeaturing, Transition, Span Angle Center, Initial Size Seed, Bounding Box Diagonal, Average Surface Area, Minimum Edge Length; with No → Growth Rate, Max Size, Capture Curvature, Capture Proximity. Nonlinear Mechanical/CFD set Capture Curvature = Yes — [M-ans-sizing]. Default Element Size = 0.05 × bounding-box diagonal (solid-only, non-adaptive) or 0.125 × average surface area (sheets) — [M-ans-sizing-def].

**COMSOL Size node** — Physics-controlled by default; Calibrate for (General physics, Fluid dynamics, Plasma, Semiconductor, …); Element size Predefined = **Normal** (9 predefined sizes from Extremely fine to Extremely coarse) or Custom: Maximum/Minimum element size, Maximum element growth rate (≥ 1), Curvature factor, Resolution of narrow regions — [M-comsol-size], [M-comsol-size-attr].

### 5.2 Section views / clipping

| Product | Where | Inputs | Output | Source |
|---|---|---|---|---|
| SW Simulation **Section Clipping** (Section PropertyManager) | Result Tools toolbar; Simulation > Result Tools > Section Clipping; right-click active plot | Up to 6 sections: Plane / Cylinder / Sphere; reference entity; Reverse clipping direction; Distance offset; Rotation X, Rotation Y; Radius. Options: Union / Intersection; Show section plane; **Plot on section only**; Show contours on the uncut portion; Explode after clipping; Reset; Clipping on/off | clipped result plot | [M-sw-section] |
| SW CAD **Section View** (Models) | View toolbar; View > Display > Section View | Section Method Planar (1–3 planes/faces) or Zonal; Offset Method (reference/selected plane); **Show section cap** + Edit Color; Keep cap color; Graphics-only section; Section 1/2/3 with distance & rotation, plane about axis, reverse direction | graphics section of geometry | [M-sw-cad-section] |
| Ansys Mechanical **Section Planes** window | Home tab > Insert > Section Plane | New Section Plane (drag a line across the model); edit/delete/rename; up to **6 active** planes; Show Elements (whole elements); Show Capping Faces; Show Capping Faces by Body Color | geometry = hardware clipping (may be uncapped); mesh/results = software cut, always capped | [M-ans-section], [M-ans-section-disp] |
| COMSOL **Clip Plane** (also used in results) | 3D View node or Graphics/View toolbar | Invert clipping; Apply clipping (on); Show frame; Show gizmo; Draw as intersection with grid box; Move to Origin/Center; translate along axis (0.1 m step); Align to x/y/z axis; rotate (30° step) | clips geometry, mesh and results | [M-comsol-clip] |
| COMSOL **Cut Plane** dataset | Results > Datasets | Plane type Quick (default; xy/yz/zx + transverse coordinate) or General (three points, or point + normal vector); additional parallel planes at listed distances | plotted in 2D or 3D plot groups | [M-comsol-cutplane] |

### 5.3 Measure tool

| Product | Where | Inputs / modes | Outputs | Source |
|---|---|---|---|---|
| SW **Measure** | Tools > Evaluate > Measure (Tools toolbar) | Arc/Circle Measurements: Center to Center / Minimum Distance / Maximum Distance / Custom Distance (needs Point-to-Point off); **Point-to-Point** mode; Show XYZ Measurements (dX, dY, dZ); XYZ Relative To (part origin / coordinate system); **Projected On** None / Screen / Select Face/Plane (gives projected and normal distance, projected area); Units/Precision; Measurement History; Create Sensor | distance (minimum by default between two entities), angle, radius, length, area, vertex x,y,z; roll/pitch/yaw between coordinate systems | [M-sw-measure], [M-sw-measure-use] |
| Ansys Mechanical **Selection Information** window | Home tab | selection mode vertex/edge/face/body/node/coordinate | x,y,z; **distance between centroids** of two selections; edge length/radius; face area/radius; body volume, mass, centroid, moments of inertia (chosen CS or principal) | [M-ans-selinfo] |
| COMSOL **Measure** | Measure button (Geometry or Mesh toolbar) or right-click in Graphics → Messages window; right-click Geometry node > Measure → Measure window (entity level Object/Domain/Boundary/Edge/Point) | select domains/boundaries/edges/points | 3D domain: volume + surface area; face: area + perimeter; edge: length; 1 point = coordinates; 2 points = distance; bounding box min/max (Measure window) | [M-comsol-measure] |

SW Measure outputs, as exposed by the API object behind the dialog: Distance (minimum), DeltaX/Y/Z, **CenterDistance** (cylinder axes / circle centres only), SphericalCenterDistance, **NormalDistance** (normal to a selected plane), Projection, Angle, IsParallel, IsPerpendicular, IsIntersect, Area, TotalArea, Perimeter, Length, TotalLength, Radius, Diameter, ArcLength, ChordLength, point X/Y/Z — [M-sw-imeasure]. So "center distance" is for arcs/circles/cylinders, and "normal distance" is measured against a chosen face/plane (Projected On > Select Face/Plane) — [M-sw-measure]. The exact dialog read-out for two parallel planar faces without projection: NOT CONFIRMED.

### 5.4 Mass properties

| Product | Where | Options | Outputs | Source |
|---|---|---|---|---|
| SW CAD **Mass Properties** | Tools > Evaluate > Mass Properties | Selected items + Recalculate; Options (units, tensor sign convention); Override Mass Properties; Include hidden bodies/components; Create Center of Mass feature; Report coordinate values relative to (CS); Print; Copy to Clipboard | Density, Mass, Volume, Surface area, Center of mass, Principal axes of inertia, Moments and products of inertia; triad at principal axes + CoM | [M-sw-massprops] |
| SW **Simulation Mass Properties** | right-click study (top icon) > Mass Properties | select bodies (top icon = all); Decimal places; Scientific notation; Show center of mass (red sphere) | mass, volume, surface area, center of mass (w.r.t. origin), principal moments, inertia matrix at CoM — uses **materials assigned in Simulation per body**, shell thicknesses, composite plies, remote/distributed mass, bolt/pin mass | [M-sw-sim-massprops] |
| Ansys Mechanical | Selection Information (body mode) | coordinate system or principal | volume, mass, centroid, moment of inertia (surface bodies use Surface Body thickness, not Thickness objects) | [M-ans-selinfo] |
| COMSOL | Results > right-click Derived Values (or an Evaluation Group) > Measure > Volume / Surface / Line / Distance Measurement, **Mass Properties** | Contribution (which quantities), units, integration order; Solution or Mesh dataset (Mesh dataset: volume only) | volume, mass, center of mass (moments of inertia not mentioned) | [M-comsol-massprops] |

### 5.5 Feature (study) tree interaction

| Product | What the tree shows | Interaction | Source |
|---|---|---|---|
| SW Simulation study tree | One tab per study (unique icon per study type: Static, Frequency, Buckling, Thermal, Fatigue, Nonlinear Static/Dynamic, Modal Time History, Harmonic, Random Vibration, Drop Test, Design Study, Pressure Vessel); structural studies have a components (Parts) folder, **Connections**, **Fixtures**, **External Loads**, **Mesh**, **Results** (+ Report, Parameters); the folders depend on study type (drop test: Setup + Result Options instead of Fixtures/External Loads; nonlinear and linear dynamic add Result Options/Damping; fatigue: Loading events) | Right-click context menus (Edit Definition, folder-specific "Create New Folder", Define … Plot, List …); click-pause-click rename; drag-and-drop / copy-paste between studies; Duplicate study; tree filter; collapse all | [M-sw-tree], [M-sw-tree-ui], [M-sw-fixloads], [M-sw-drop-howto], [A-sw-nl-res], [A-sw-damp], [A-sw-fat-perf] |
| SW tree conventions | green check on part icon = material defined; green check on Mesh = mesh current; expand symbol = multibody; separate icons for Global Contact, Contact Set, Component Contact, mesh controls; warning icon on Results/Mesh when out of date | — | [M-sw-tree-conv] |
| SW material label next to part name (e.g. "Part1 (-Alloy Steel-)") | — | NOT CONFIRMED in official help (only secondary textbooks) | — |
| SW suppress | Load Case Manager: per load case, modify or **suppress** a load; direct right-click "Suppress" on a load/fixture: NOT CONFIRMED in help text | — | [M-sw-lcm] |
| Ansys Mechanical tree (Outline) | status icon left of each object: Underdefined, Error, Hidden, Meshed, **Suppress**, Solve (yellow bolt = not solved, green bolt = solving, green check = solved, red bolt = failed) | Suppressed = Yes/No in Details pane; duplicate by drag-drop onto parent | [M-ans-outline], [M-ans-suppress] |
| COMSOL Model Builder | nodes per physics/feature | right-click context menu lists all subnodes/actions; **Disable F3 / Enable F4**; Copy Ctrl+C, Paste Ctrl+V, Duplicate Ctrl+Shift+D, Delete Del; F7 build/compute selected, F8 build all + compute | [M-comsol-ctx], [M-comsol-copy], [M-comsol-keys] |

### 5.6 "Actual" physical-behaviour views

| View | Product | Behaviour | Source |
|---|---|---|---|
| Deformed shape scale | SW Simulation plots | **Automatic** = largest deformation scaled to 10 % of the smallest bounding-box's largest dimension; **True scale** = factor 1.0; **User defined** | [M-sw-stressplot] |
| Mode shapes | SW Frequency / Buckling | normalised profiles (mass- or K_G-normalised) — not physical amplitudes | [M-sw-freq-output], [M-sw-buck-output] |
| Element erosion (failure) | LS-DYNA `*MAT_ADD_EROSION` (Workbench writes SIGVM, MXEPS, LCFLD fields) | failed elements are marked "deleted" in d3plot | [M-dyna-matadd], [M-lspp-view] |
| Deleted-element display | LS-PrePost View menu | deleted elements hidden by default; **Show Deleted Elements**, **Show Deleted Elements Only**, Ignore Deleted Elements Flag, Show Deleted Nodes | [M-lspp-view] |
| Erosion controls | Ansys Explicit Dynamics Analysis Settings | On Geometric Strain Limit (limit default **1.5**, recommended 0.75–3.0), On Material Failure (damage = 1 erodes), On Minimum Element Time Step, Retain Inertia of Eroded Material (free nodes keep mass/momentum) | [M-ans-erosion] |
| Element death | Ansys Element Birth and Death | dead elements stay in mesh with near-zero stiffness/conductivity; per-step Alive/Dead | [M-ans-ebd] |
| Melting | COMSOL PCM / Fluent | COMSOL: α = volume fraction of next phase (apparent heat capacity); Fluent: liquid fraction from solidification/melting model; variable names for plotting NOT CONFIRMED | [M-comsol-pcm], [M-flu-melt] |

[M-sw-mesh]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_MESHSOLID.htm
[M-sw-mesh-defaults]: https://help.solidworks.com/2024/english/SolidWorks/cworks/IDC_HELP_PREFERENCE_MESH.htm
[M-sw-mesh-options]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_meshing_options.htm
[M-sw-mesh-circle]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Element_Size_in_Curvature_Based_Mesher.htm
[M-sw-mesh-quality]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_mesh_quality_checks.htm
[M-ans-sizing]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_msh/ds_Sizing_Group.html
[M-ans-sizing-def]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_msh/msh_dynamic_defaults.html
[M-comsol-size]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_mesh.24.86.html
[M-comsol-size-attr]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_mesh.24.19.html
[M-sw-section]: https://help.solidworks.com/2024/english/SolidWorks/cworks/HIDD_HELP_PLOT_SECTION.htm
[M-sw-cad-section]: https://help.solidworks.com/2024/english/SolidWorks/sldworks/HIDD_DVE_DYNAMIC_SECTION.htm
[M-ans-section]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_New_Sec_Plane.html
[M-ans-section-disp]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_section_plane_display.html
[M-comsol-clip]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_visualizationselection.22.53.html
[M-comsol-cutplane]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_results.37.008.html
[M-sw-measure]: https://help.solidworks.com/2024/English/SolidWorks/Sldworks/HIDD_MEASURE.htm
[M-sw-measure-use]: https://help.solidworks.com/2024/English/SolidWorks/sldworks/t_using_the_measure_tool.htm
[M-ans-selinfo]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_Sel_Inf_Window_sel_mod.html
[M-sw-imeasure]: https://help.solidworks.com/2024/english/api/sldworksapi/SolidWorks.Interop.sldworks~SolidWorks.Interop.sldworks.IMeasure_members.html
[M-comsol-measure]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_geometry.23.018.html
[M-sw-massprops]: https://help.solidworks.com/2024/English/SolidWorks/sldworks/HIDD_MASSPROPERTY_TEXT_DLG.htm
[M-sw-sim-massprops]: https://help.solidworks.com/2024/English/SolidWorks/cworks/HIDD_SIM_MASS_PROPERTIES.htm
[M-comsol-massprops]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_results.37.091.html
[M-sw-tree]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Simulation_Study_Tree.htm
[M-sw-tree-ui]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Simulation_Study_Tree_Interface.htm
[M-sw-tree-conv]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Simulation_Study_Tree_Conventions.htm
[M-sw-fixloads]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Fixtures_and_Loads.htm
[M-sw-lcm]: https://help.solidworks.com/2024/English/SolidWorks/Cworks/HIDD_LOAD_CASE_MANAGER.htm
[M-ans-outline]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_Outline_Conventions.html
[M-ans-suppress]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v251/en/wb_sim/ds_Suppress_Unsuppress.html
[M-comsol-ctx]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_modeling.19.012.html
[M-comsol-copy]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_modeling.19.033.html
[M-comsol-keys]: https://doc.comsol.com/6.3/doc/com.comsol.help.comsol/comsol_ref_environment.18.61.html
[M-sw-stressplot]: https://help.solidworks.com/2024/english/SolidWorks/cworks/HIDD_HELP_STRESSPLOTTYPE.htm
[M-sw-freq-output]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Output_of_Frequency_Analysis.htm
[M-sw-buck-output]: https://help.solidworks.com/2024/english/SolidWorks/cworks/c_Output_of_Linearized_Buckling_Analysis.htm
[M-dyna-matadd]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/lsdyna_ug/lsdyna_matmodex_add.html
[M-lspp-view]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v252/en/lsdyna_prepost/lspp_ug_pd-view.html
[M-ans-erosion]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/exd_ag/ds_exd_settings_erosion.html
[M-ans-ebd]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/wb_sim/ds_element_controls.html
[M-comsol-pcm]: https://doc.comsol.com/6.3/doc/com.comsol.help.heat/heat_ug_ht_features.09.036.html
[M-flu-melt]: https://ansyshelp.ansys.com/public/Views/Secured/corp/v242/en/flu_ug/flu_ug_sec_melt_inputs_steps.html
