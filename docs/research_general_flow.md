# General flow: heat on any part, two-phase flow, rotating machinery (research, source-checked)

Compiled 2026-12-25 for the SolverStudio plan item F7 (docs/PLAN_2026-12-24.md): flow with heat on any CAD part, two-phase flow (liquid with a free surface, or liquid and gas), and rotating machinery. It says which solver does which job, which traps the set-up has, what the user enters, what is measured, and which benchmarks with complete data exist. The pass limits are fixed in section 9, before any run.

**Rules used in this file** (same as docs/research_benchmarks.md)
- Every number, formula and claim was read from the source URL next to it, opened on 2026-12-24 or 2026-12-25. Pages and PDFs were downloaded with curl and their text extracted (pdftotext / PyMuPDF). Formulas and tables that came out damaged were read from the page image or recomputed.
- Text in "double quotes" is quoted as the source writes it.
- **(my calc)** = computed for this file, with the formula shown.
- **(my reading)** = what a program's source code does according to its text. It was read, not run.
- Anything that could not be confirmed from an opened source is marked **NOT CONFIRMED**.
- Only public pages and free documents were used: no archives, caches or paywalled papers. What could not be read is in Appendix A.
- No solver, mesh or test was run for this file. **In the pack** means that the program file is in the OpenFOAM v2412 Windows package the application uses (folder listing), not that it was tried for this job.
- **Gate** = a benchmark that must be passed before the feature is offered in the window. **Report** = it is run and shown, without pass or fail.
- Symbols: Ω speed of rotation (rad/s), ω angular frequency of a wave, ρ density, μ viscosity, ν = μ/ρ, σ surface tension, k conductivity, c heat capacity.

**In short**

| Job | First solver | Independent second | Where there is no second solver yet |
|---|---|---|---|
| Heat between flow and solid parts | OpenFOAM chtMultiRegionSimpleFoam / chtMultiRegionFoam | SU2 (heat enters through faces) or Elmer (heat made inside a body, or buoyancy) | turbulent flow, until wall layers with y+ ~ 1 exist (plan P5 / F4) |
| Liquid with a free surface | OpenFOAM interIsoFoam | the two particle solvers in the program (SPH) | surface tension, bubbles, contact angle |
| Rotor, all static walls round about the axis | OpenFOAM simpleFoam with a rotating zone (MRF) | SU2 in one rotating frame; Elmer if laminar | - |
| Rotor with baffles or a volute | OpenFOAM MRF (steady) or sliding mesh (transient) | - | always, until SU2's zone interface has passed R1 and R4 |

---

## 1. What the program has today (repository, read 2026-12-25)

- **Flow**: `flowstudio/` (OpenFOAM) with an SU2 8.6.0 cross-check on its own gmsh tetrahedra (`solverstudio/modules/cfd/`). The agreement band is 5 % (`crosscheck.py`, `TOL = 0.05`). Turbulence models run with wall functions; `flowstudio/checks.py` asks for y+ 30 to 300.
- **SU2 needs finer cells than OpenFOAM**: a comment in `solverstudio/modules/cfd/su2.py` records a pipe pressure drop "+7.3 % at 0.6 mm, +2.5 % at 0.4 mm on a 10 mm pipe". SU2's wall points carry no velocity, so the channel is effectively narrower. The same will hold for heat transfer.
- **Heat between air and solids** exists only for electronics boxes (`solverstudio/modules/electronics/cht.py`): chtMultiRegionSimpleFoam and Elmer on one block-shaped grid. Lessons already paid for there:
  - The multi-region solvers read gravity from `constant/<region>/g`.
  - chtMultiRegionSimpleFoam v2412 does not stop on `residualControl`. The run is judged by the heat balance (both sides within 1e-3) and by the hottest solid temperature settling.
  - Elmer's steady segregated iteration cycles or diverges from Ra ~ 1e5; pseudo time steps cure it.
- **Free surface**: `solverstudio/modules/sph` (2-D) and `sph3d` (3-D). The collapse of a water column is within 3.4 % of Martin & Moyce, and the two engines agree within 1.6 % (`tests/bench_sph.py`).
- **Not there**: no code writes a volume-of-fluid, MRF, SRF or sliding-mesh case (searched for `interFoam`, `MRF`, `cyclicAMI`).
- **Open defect that touches this item**: DualSPHysics turns a positive angle left-handed (docs/REVIEW_2026-12-24.md, P1, open).
- **Cost of one process**: the Windows OpenFOAM build runs serially. A laminar pipe with 49,551 cells took 19.7 s; a viscous gas case with 223,893 cells took 13,316 s (docs/research_no_wsl_flow.md, section 6).

---

## 2. Which solver does which job

### 2.1 OpenFOAM v2412

| Job | Program (all in the pack) | What the source says |
|---|---|---|
| Conjugate heat, steady | chtMultiRegionSimpleFoam | "Steady-state solver for buoyant, turbulent fluid flow and solid heat conduction with conjugate heat transfer between solid and fluid regions." https://api.openfoam.com/2412/chtMultiRegionSimpleFoam_8C_source.html |
| Conjugate heat, transient | chtMultiRegionFoam | "Transient solver for buoyant, turbulent fluid flow and solid heat conduction with conjugate heat transfer between solid and fluid regions." It also "handles secondary fluid or solid circuits which can be coupled thermally with the main fluid region. i.e radiators, etc." https://api.openfoam.com/2412/chtMultiRegionFoam_8C_source.html |
| Two fluids with an interface | interFoam | "Solver for two incompressible, isothermal immiscible fluids using a VOF (volume of fluid) phase-fraction based interface capturing approach, with optional mesh motion and mesh topology changes including adaptive re-meshing." https://api.openfoam.com/2412/interFoam_8C_source.html |
| The same, sharper interface | interIsoFoam | "Solver derived from interFoam for two incompressible, isothermal immiscible fluids using the isoAdvector phase-fraction based interface capturing approach" https://api.openfoam.com/2412/interIsoFoam_8C_source.html |
| Everything in one rotating frame | SRFSimpleFoam | "Steady-state solver for incompressible, turbulent flow of non-Newtonian fluids in a single rotating frame." https://api.openfoam.com/2412/SRFSimpleFoam_8C_source.html |
| Rotor and static parts, steady | simpleFoam + MRF | The package's templates `inflowOutflowRotating` and `closedVolumeRotating` "Can be used for MRF or AMI simulations": "Setup to run the simpleFoam solver for MRF, pimpleFoam for AMI" (files in the pack, `etc/templates`) |
| Rotor and static parts, transient | pimpleFoam + cyclicAMI (sliding mesh) | "Transient solver for incompressible, turbulent flow of Newtonian fluids on a moving mesh.", with "run-time selectable MRF and finite volume options" https://api.openfoam.com/2412/pimpleFoam_8C_source.html |
| Rotation with heat | chtMultiRegion(Simple)Foam + MRF in a fluid region | The fluid set-up creates `PtrList<IOMRFZoneList> MRFfluid(fluidRegions.size());` (applications/solvers/heatTransfer/chtMultiRegionFoam/fluid/createFluidFields.H in https://gitlab.com/openfoam/core/openfoam, tag OpenFOAM-v2412); the tutorial `heatExchanger` uses it |
| Rotation with a free surface | interFoam or interIsoFoam + MRF | Both call `MRF.update();` and include `dynamicFvMesh.H` (the two source pages above; my reading) |

**What works in the serial Windows build**
- "This version does not support compilation of OpenFOAM or dynamic code" (https://www.openfoam.com/download/install-binary-windows-mingw.php, read for docs/research_no_wsl_flow.md). No coded boundary condition can be used, and only the property-model combinations compiled into the package exist (3.1).
- Regions, coupled walls and solid conduction are proven there by the electronics study. MRF, sliding interfaces and the two volume-of-fluid solvers are in the pack but **have not been run** in this build. Their first gates are R1 and T1.
- One process only. Steady MRF and 2-D two-phase cases are the affordable ones. 3-D sliding mesh and 3-D free-surface runs are the expensive ones.
- The pack has **no tutorials**. Settings quoted here come from the v2412 tutorials at https://gitlab.com/openfoam/core/openfoam/-/tree/OpenFOAM-v2412/tutorials.
- The pack also holds the cfMesh programs (cartesianMesh, tetMesh, generateBoundaryLayers), which matters for P5 / F4 (licence in section 12).

### 2.2 SU2 8.6.0

SU2 solves the fluid and each solid in its own zone, each with its own mesh. "The two sides of an interface do not need matching meshes" (https://su2code.github.io/docs_v7/Setup-Guide-Heat-Transfer-CHT/). For rotors, "ROTATING_FRAME: the mesh does not move. SU2 solves the flow in a frame that turns with the rotor. Use it for steady simulations of rotors" (https://su2code.github.io/docs_v7/Setup-Guide-Turbomachinery/). The incompressible solver has the needed term, `CSourceIncRotatingFrame_Flow` (https://raw.githubusercontent.com/su2code/SU2/v8.6.0/SU2_CFD/src/numerics/flow/flow_sources.cpp).

**Limits that decide where SU2 can be the second solver**

| # | Limit | Source |
|---|---|---|
| 1 | **No wall function on a conjugate wall**: `BC_ConjugateHeat_Interface` stops with "Wall function treatment not implemented yet." Turbulent conjugate cases need y+ ~ 1. | https://raw.githubusercontent.com/su2code/SU2/v8.6.0/SU2_CFD/src/solvers/CIncNSSolver.cpp |
| 2 | **Heated walls with a wall function do not stop**: the same check is commented out there ("we do not have a special treatment yet for heated walls"). The program itself must refuse that combination (my reading). | same file, `BC_Wall_Generic` |
| 3 | **No heat source inside a solid zone**: the solid solver's source step holds only the comment "Regular source terms go here." and a source set through the Python wrapper. The option `HEAT_SOURCE` belongs to the flow solver: "At the moment it is necessary to have the RHT equation in order to have a volumetric heat source." A chip or winding that makes heat in its volume cannot be given to SU2 (my reading). | https://raw.githubusercontent.com/su2code/SU2/v8.6.0/SU2_CFD/src/solvers/CHeatSolver.cpp , https://raw.githubusercontent.com/su2code/SU2/v8.6.0/SU2_CFD/src/drivers/CDriver.cpp |
| 4 | Every solid needs density, heat capacity and conductivity: "The defaults are meant for other uses: 0.0257 W/(m K) for air, 7854 kg/m³ for steel, 1004.703 J/(kg K) for air (code). So always set all three." | Heat-Transfer-CHT guide, URL above |
| 5 | "SU2 stops unless the fluid zone has INC_ENERGY_EQUATION= YES (code)." and "With CONDUCTIVITY_MODEL= POLYNOMIAL_CONDUCTIVITY in an incompressible fluid zone, SU2 stops (code)." | same guide |
| 6 | Contact resistance "acts only between two HEAT_EQUATION zones". A coating between fluid and solid has to be modelled as a thin body. | same guide |
| 7 | One extra force per zone: body force, Boussinesq buoyancy, rotating frame, axisymmetry and gravity stand in one if / else-if chain. **Buoyancy and rotation cannot be combined** (my reading). | CDriver.cpp, URL above |
| 8 | "Gravity is fixed at 9.81 m/s², along the negative y axis in 2D and the negative z axis in 3D." Turn the model so that gravity points along -z. | https://su2code.github.io/docs_v7/Setup-Guide-Incompressible/ |
| 9 | "The incompressible solver has no mass flow inlet (code)." Convert to a velocity. | same page |
| 10 | Steady runs accept only `ROTATING_FRAME`, `STEADY_TRANSLATION` or none ("Unsupported kind of grid movement for steady state problems."). | https://raw.githubusercontent.com/su2code/SU2/v8.6.0/Common/src/CConfig.cpp |
| 11 | In a rotating zone every wall turns, unless it is in `MARKER_SHROUD`: "SU2 sets the grid velocity to zero on these markers, so that the shroud does not turn with the rotor". | Turbomachinery guide, URL above |
| 12 | Static baffles need a second zone and `MARKER_FLUID_INTERFACE`: "frozen rotor ... SU2 interpolates the local values, with no averaging (to be reviewed)." In the regression folders opened, the two incompressible sliding-interface cases contain no grid motion, so **no regression test of an incompressible rotating zone with an interface was found**. | same guide; https://github.com/su2code/SU2/tree/v8.6.0/TestCases/sliding_interface |
| 13 | A closed vessel has zero reference velocity. With `INC_NONDIM= INITIAL_VALUES` SU2 divides by it (my reading). The program already writes `INC_NONDIM= DIMENSIONAL`; keep it. | https://raw.githubusercontent.com/su2code/SU2/v8.6.0/SU2_CFD/src/solvers/CIncEulerSolver.cpp |
| 14 | No two-phase solver: the configuration template has no such option (searched). | https://raw.githubusercontent.com/su2code/SU2/v8.6.0/config_template.cfg |

### 2.3 Elmer

- **Laminar conjugate heat with heat sources inside bodies, and buoyancy**: works today in the electronics study (FlowSolve + HeatSolver).
- **Rotation**: "In rotating coordinate system around origin one may define the angular velocity vector ... The rotation introduces additional forces". The axis goes through the origin, and "now also the boundary conditions need to be given in the rotational coordinate system." (section 2.2.6, https://www.nic.funet.fi/pub/sci/physics/elmer/doc/ElmerModelsManual.pdf). Good for laminar rotor checks.
- **Two-phase: rejected for 3-D.** The level-set model's manual page says "Currently there is no reinitialization strategy for 3D problems.", and "The volume in the level-set formulation is not conserved by construction" (same manual).

### 2.4 SPlisHSPlasH, DualSPHysics and the program's own SPH

- All three follow the liquid only. The air is empty space without inertia. That is right for dam breaks, sloshing and filling, and wrong for bubbles, trapped air and drops.
- DualSPHysics keeps its liquid-gas model in a separate "legacy multiphase source tree"; its wiki warns that "In violent flows unphysical voids and phase separation occur ultimately leading to numerical instability", which a shifting algorithm cures (https://github.com/DualSPHysics/DualSPHysics/wiki/3.-SPH-formulation , section 3.16). It is not in the build the program uses.
- SPlisHSPlasH lists "support for multi-phase simulations" and "current surface tension approaches" (https://raw.githubusercontent.com/InteractiveComputerGraphics/SPlisHSPlasH/master/README.md). No accuracy statement was found, so it is not proposed for surface tension.

### 2.5 Kratos two-fluid solver (candidate for liquid and gas with surface tension)

- `KratosFluidDynamicsApplication` 10.4.4 is a finite-element flow solver that "includes a solver for the resolution of biphasic (Newtonian-air) viscous incompressible flows", "uses a levelset based approach" and has "a strategy to revert the mass losses introduced by the levelset approach" (https://raw.githubusercontent.com/KratosMultiphysics/Kratos/v10.4.4/applications/FluidDynamicsApplication/README.md).
- It has the same version as the Kratos packages already installed, needs only two of them, and has Windows wheels for Python 3.12 (4.8 MB) (https://pypi.org/pypi/KratosFluidDynamicsApplication/json).
- Its public examples show pictures only, no numbers. It must pass T1, T2, T5 and T6 here before it may confirm anything.
- In its defaults surface tension and the mass correction are both off (`navier_stokes_two_fluids_solver.py`, same repository). Forgetting to switch them on would be a silent error.

### 2.6 Why these pairs are independent

| Solver | Method | Mesh |
|---|---|---|
| OpenFOAM | finite volumes, values in the cell centres, pressure and velocity solved in turn | own hexahedra-dominant snappy mesh |
| SU2 | finite volumes, values at the mesh points, equations solved together | own gmsh tetrahedra, one mesh per body |
| Elmer, Kratos | finite elements | own gmsh mesh |
| SPH | moving particles, no mesh | own particle filling |

- **interFoam and interIsoFoam are not independent of each other**: they share the momentum and pressure code. Their difference shows the error of the interface step only.
- **A shared mesh hides mesh errors.** In the electronics study Elmer runs on OpenFOAM's grid. For general parts give Elmer its own mesh.
- **A shared input hides input errors.** Property tables, unit conversion and the sense of rotation come from one place for both solvers. They need checks of their own (3.1, 3.3).

---

## 3. Set-up traps

### 3.1 Heat

1. **Bodies to regions.** The v2412 tutorial `chtMultiRegionFoam/snappyMultiRegionHeater` names one inside point per body in `locationsInMesh`, then splits the mesh into regions. Its comment: "This point should never be on a face, always inside a cell, even after refinement." The program can compute such a point for every CAD body and must test it against the final mesh.
2. **Coupled wall.** Both sides need `compressible::turbulentTemperatureRadCoupledMixed` (or `turbulentTemperatureCoupledBaffleMixed`, as today). "The optional specification of thin thermal layer resistances can be made using the entries thicknessLayers and kappaLayers." https://api.openfoam.com/2412/classFoam_1_1compressible_1_1turbulentTemperatureRadCoupledMixedFvPatchScalarField.html
3. **Only compiled property combinations exist** (no dynamic code): fluids in https://api.openfoam.com/2412/rhoThermos_8C_source.html , solids in https://api.openfoam.com/2412/solidThermos_8C_source.html . For temperature tables that means `tabulated` + `hTabulated` + `icoTabulated` or `perfectGas` (fluid) and `tabulated` or `tabulatedAnIso` + `hTabulated` + `icoPolynomial` or `icoTabulated` (solid; the anisotropic one only with `icoPolynomial`).
4. **Property tables fail silently outside their range** (my reading of https://api.openfoam.com/2412/nonUniformTableThermophysicalFunction_8C_source.html and https://api.openfoam.com/2412/nonUniformTableThermophysicalFunctionI_8H_source.html , replayed line by line in Python):
   - Below the first temperature the first interval is continued as a straight line.
   - Exactly at the last temperature a table with more than 3 rows uses the wrong interval (replay: 10 instead of 32).
   - Above the last temperature the lookup reads past the end of the list. There is no warning.
   - **Rule**: refuse a table that does not reach at least one full row beyond the coldest and hottest temperature that can occur, and compare the solved minimum and maximum with the table afterwards.
   - The number lists in the documentation pages of these models are placeholders, not material data.
5. **Thermal wall function for liquids.** `alphatWallFunction` uses only a turbulent Prandtl number (0.85) and "replicates OpenFOAM v1.5 (and earlier) behaviour" (https://api.openfoam.com/2412/classFoam_1_1compressible_1_1alphatWallFunctionFvPatchScalarField.html). `alphatJayatillekeWallFunction` adds the resistance of the thin layer at the wall (https://api.openfoam.com/2412/classFoam_1_1compressible_1_1alphatJayatillekeWallFunctionFvPatchScalarField.html). Heat flux of the first divided by the second (my calc: T+ = y+ / (1/Pr + (y+/u+ - 1)/0.85) against 0.85 (u+ + P), u+ = ln(9.8 y+)/0.41, P from the source code):

   | y+ | Pr 0.71 (air) | Pr 7 (water) | Pr 100 (oil) |
   |---|---|---|---|
   | 30 | 0.97 | 2.53 | 14.6 |
   | 100 | 0.94 | 3.14 | 18.7 |
   | 300 | 0.94 | 3.13 | 18.2 |

   With water the plain function overstates the heat flux about threefold. **Rule**: Jayatilleke or a wall-resolved mesh for everything that is not a gas.
6. **Turbulent Prandtl number**: SU2's default is 0.90 (config template), OpenFOAM's 0.85. Write 0.85 into both, as the gas study already does.
7. **Time step, transient.** The tutorial `snappyMultiRegionHeater` limits the Courant number to 0.3 and the solid diffusion number to 10 (`maxCo 0.3; maxDi 10.0;`). The diffusion number is k / (ρ c) x step / cell size² (applications/solvers/heatTransfer/chtMultiRegionFoam/solid/solidRegionDiffNo.C, same repository). Example (my calc): diffusivity 1e-4 m²/s (assumed) and 0.1 mm cells give a step of 1e-3 s. Thin metal sheets set the step.
8. **Wall conduction along the channel.** A highly conducting wall carries heat upstream and the flow never reaches the developed state. See the trap under H1.
9. **Buoyancy** can dominate at low speed. At Re 20 on a 10 mm cylinder with 10 K, Gr/Re² = 3.6 (my calc: 9.81/300 x 10 x 0.01³ / (1.517e-5)² / 400). The program should compute this number and say whether gravity may be left out.
10. **Radiation** is missing from F7's first version. In the heat-sink experiment H4 it is "approximately 5% or less" for bare aluminium. Coated surfaces radiate more. Show the estimate (emissivity x Stefan-Boltzmann constant x area x (Ts⁴ - Ta⁴)) and warn.

### 3.2 Two-phase

1. **Interface step.** The isoAdvector authors: "an optimum around Co ≈ 0.5 with only small degradation of solution quality when going to Courant numbers closer to 1. This is to be contrasted with the explicit MULES scheme in OpenFOAM®'s interFoam solver, which in our experience is limited to Co ≤ 0.1, if accuracy is important." It was made for "general meshes consisting of arbitrary polyhedral cells" (https://arxiv.org/pdf/1601.05392), so it suits snappy meshes.
2. **Tutorial settings are not accurate settings.** The v2412 `interFoam/laminar/damBreak` uses `maxCo 1; maxAlphaCo 1;`, the `interIsoFoam/damBreak` one `maxCo 10; maxAlphaCo 0.5;`. A study of interFoam waves: "utilizing the standard setup from one of the popular tutorials, will yield quite poor results". At Co 0.15 the crest velocity is "approximately 17% larger than the analytical" after five periods, at Co 0.05 "only 0.1%" (https://arxiv.org/pdf/1804.01158).
   - **Rule**: interIsoFoam, interface Courant number at most 0.5, flow Courant number at most 1, and a repeat with half the step for every benchmark.
3. **Surface tension limits the step** (https://arxiv.org/pdf/2410.17757 , Eqs. 3 and 4): step = sqrt((ρA + ρB) Δx³ / (4π σ)) (Brackbill), or 2π instead of 4π (Denner & van Wachem). Values with 4π (my calc):

   | Case | Cell | Largest step |
   |---|---|---|
   | water and air, 0.0728 N/m | 1 mm | 1.1e-3 s |
   | | 0.5 mm | 3.7e-4 s |
   | | 0.1 mm | 3.3e-5 s |
   | rising bubble T6 | 1/160 | 9.3e-4 s |

   OpenFOAM's `adjustTimeStep` looks only at Courant numbers. The program must set `maxDeltaT` from this formula.
4. **Open top**: velocity `pressureInletOutletVelocity` ("applied to velocity boundaries where the pressure is specified", https://api.openfoam.com/2412/classFoam_1_1pressureInletOutletVelocityFvPatchVectorField.html), pressure `totalPressure`, liquid fraction `inletOutlet` with `inletValue` 0 so that air, not water, flows back in (https://api.openfoam.com/2412/classFoam_1_1inletOutletFvPatchField.html).
5. **Solved pressure is p_rgh**, not p. The boundary condition `prghPressure` "provides static pressure condition for p_rgh" (https://api.openfoam.com/2412/classFoam_1_1prghPressureFvPatchScalarField.html). Report p, never p_rgh, as the pressure.
6. **First filling.** `topoSet` / `setFields` with `surfaceToCell` selects "all cells inside/outside/cut by a surface" of a closed CAD body (https://api.openfoam.com/2412/surfaceToCell_8H_source.html). That fills whole cells. `setAlphaField` cuts cells, but only for "either a cylinder, a sphere or a plane" (https://api.openfoam.com/2412/setAlphaField_8C_source.html). **Rule**: compare the filled volume with the CAD volume and show the difference; use `setAlphaField` for a level.
7. **Contact angle.** With `limit` `none`, `gradient` or `alpha`, "the boundary condition on p_rgh must set to guarantee that the flux is corrected to be zero at the wall" (https://api.openfoam.com/2412/classFoam_1_1alphaContactAngleTwoPhaseFvPatchScalarField.html).
8. **Level output.** `interfaceHeight` "uses an integral approach, so if there are multiple interfaces above or below a location then this method will generate average values" (https://doc.openfoam.com/2312/tools/post-processing/function-objects/field/interfaceHeight/). A breaking wave gives a level where no surface is.
9. **Point pressures at an impact** depend on cell size and sensor area. Average over the real sensor face; never show a one-cell maximum as a result.

### 3.3 Rotation

1. **Units.** `omega` is in rad/s, in OpenFOAM and in SU2 (`ROTATION_RATE`). The v2412 tutorial `heatExchanger` writes `omega 47.7; // 50 rpm`, but 47.7 rad/s is 455.5 rpm and 50 rpm is 5.236 rad/s (my calc). Ask for rpm, convert in one place, and print both.
2. **Sense of rotation**: right-hand rule about the axis. DualSPHysics turns the other way (section 1). Show an arrow, and check that the torque opposes the motion.
3. **Static walls inside a rotating zone turn silently.** In `MRFZone` every wall face whose cell lies in the zone moves with it unless its patch is in `nonRotatingPatches` (my reading, https://api.openfoam.com/2412/MRFZone_8C_source.html). Ask for the static walls and list for every wall whether it turns or stands still before the run. SU2: `MARKER_SHROUD` (2.2, no. 11).
4. **One rotating frame is only right if every static wall is a surface of revolution about the axis.** Otherwise the frame sees a moving geometry. The program can test this on the CAD faces.
5. **MRF is a frozen picture.** Blade and baffle keep their relative position. Run a second rotor position and compare the torque; if it changes by more than 5 %, only a sliding mesh is valid. Repeat with a second size of the rotating zone as well; the torque may move by 3 % at most (own limits). The zone must be a body of revolution about the axis.
6. **SRF is steady only**: "Steady state only - no time derivatives included" (https://api.openfoam.com/2412/classFoam_1_1SRF_1_1SRFModel.html), and its inlet needs `relative` set correctly: "relative = no : SRF velocity is subtracted from the inlet velocity" (https://api.openfoam.com/2412/classFoam_1_1SRFVelocityFvPatchVectorField.html). simpleFoam with one MRF zone over the whole domain does the same job with absolute velocities (my reading). **Use MRF for both; do not build SRF.**
7. **Sliding interface**: "cases that employ cyclic AMI patches are sensitive to the quality of these weights, e.g. zero AMI interpolation weights likely lead to a simulation crash"; the weights "should be 1 for a perfect match" (https://doc.openfoam.com/2312/tools/post-processing/function-objects/field/AMIWeights/). Log them and refuse when the smallest falls below 0.9 (own limit).
8. **Forces**: `forces` "assumes that the case is compressible" by default; incompressible runs need `rho rhoInf` and a density, or the torque is wrong by the factor of the density (https://doc.openfoam.com/2312/tools/post-processing/function-objects/forces/forces/). Set the reference point on the axis.
9. **SU2 gives coefficients**: force / (½ ρ V² A). If the reference dynamic pressure is zero it uses 1 (my reading, CIncEulerSolver.cpp). Multiply back with exactly those reference values.

### 3.4 Turbulence near walls

- Wall functions need the first cell in the log layer; heat and conjugate walls in SU2 need y+ ~ 1. Between the two (y+ 1 to 30) blended functions exist, for example `nutUBlendedWallFunction` (https://doc.openfoam.com/2312/tools/processing/boundary-conditions/rtm/derived/wall/nutUBlendedWallFunction/).
- Today's SU2 cross-check of a turbulent liquid writes no wall-function setting and has no wall layers (section 1). **Before any turbulent F7 gate with two solvers, wall layers must exist for SU2's own mesh** (P5 / F4). How to build them, and why y+ means the first cell centre in OpenFOAM but the first mesh point in SU2, is in docs/research_meshing.md, section 2.
- Blade forces depend on the pressure side as much as on friction. Show y+ on the rotor separately from the casing.

---

## 4. Benchmarks: heat

### 4.1 H1 (gate): flow between conducting walls, exact solution

**Sources**
- Laminar developed flow at constant flux, Nu on the hydraulic diameter: both plates heated 8.235, one plate heated and one insulated 5.385 (Eq. 7.63), round tube 48/11 = 4.364 (Eq. 7.22): Lienhard & Lienhard, A Heat Transfer Textbook, v6.00, https://ahtt.mit.edu/wp-content/uploads/2024/04/AHTTv600.pdf
- The extension to conducting walls is my derivation: with a uniform flux on the outer face every temperature rises linearly along the channel, conduction along the wall adds nothing, and the wall only adds its own temperature drop.

**Definition** (air: density 1.2 kg/m³, viscosity 1.82e-5 Pa s, heat capacity 1005 J/(kg K), conductivity 0.026 W/(m K); wall 0.2 W/(m K); 100 W/m² on the outer faces; Re 100 on the hydraulic diameter; end faces of the walls insulated; no gravity)

| | Plane channel (2-D) | Round tube (3-D CAD part) |
|---|---|---|
| Size | gap b = 2 mm, two walls of t = 1 mm, length 60 mm | inner radius 2 mm, outer 3 mm, length 80 mm |
| Mean speed | 0.37917 m/s | 0.37917 m/s |
| Inlet | parabolic velocity, uniform temperature | the same |
| Read between | x = 20 and 45 mm | x = 40 and 65 mm |

**Targets** (exact, my calc)

| Quantity | Channel | Tube |
|---|---|---|
| Inner wall minus mean fluid temperature | 2 q b / (Nu k) with Nu = 140/17: **1.8681 K** | 2 q ro / (Nu k) with Nu = 48/11: **5.2885 K** |
| Outer minus inner wall temperature | q t / k_wall: **0.5000 K** | q ro ln(ro/ri) / k_wall: **0.6082 K** |
| Rise of the mean fluid temperature | 2 q / (ρ c u b): **218.69 K/m** | 2 q ro / (ρ c u ri²): **328.03 K/m** |

**Checks (my calc)**: a small finite-volume calculation of the finite-length problem reproduces the exact values within 0.02 % (channel, 20 to 45 mm) and 0.1 % (tube, 40 to 65 mm).

**Size**: a quarter of the tube with symmetry planes is enough. At 0.16 mm (1/25 of the diameter, the size at which SU2 was 2.5 % off on the pipe) its fluid holds about 520,000 tetrahedra (my calc).

**Trap**: with a wall of 20 W/(m K) instead of 0.2 the same channel is up to 62 % off the developed values between 20 and 45 mm, because heat runs along the wall to the cold inlet. Do not change the case to a metal wall. If the inlet velocity is uniform, add an unheated run of at least 20 mm = 0.05 Re D (the textbook's rule for tubes at Eq. 7.12, for a deviation of 1.4 %).

### 4.2 H2 (gate): heated cylinder in a stream, Re 20 and 40

**Sources**: Table 8 of https://arxiv.org/pdf/2403.02293 (Pr 0.7, constant wall temperature, far field at 45 radii) and Table 2 of https://arxiv.org/pdf/2303.17562 (Pr 0.71).

| Mean Nusselt number | Re 20 | Re 40 |
|---|---|---|
| Bharti et al. 2007 | **2.4653** | **3.2825** |
| Chen et al. 2020 | 2.4718 | 3.2912 |
| arXiv 2403.02293 | 2.4631 | 3.2778 |
| Soares et al. 2005 | 2.4300 | 3.2000 |
| Lange et al. 1998 | 2.4087 | 3.2805 |
| Dennis et al. 1968 | 2.5216 | 3.4317 |
| arXiv 2303.17562 (Pr 0.71) | 2.4617 | 3.2492 |

Together with the older values quoted in the second paper, 9 (10) results have a mean of 2.456 (3.270) and a standard deviation of 1.3 % (2.0 %) (my calc).

**Definition as a conjugate case** (my design): tube of 10 mm outer and 5 mm inner diameter, conductivity 26 W/(m K) (1000 times the fluid's), heat flux on the bore. Fluid: density 1.2, viscosity 1.82e-5, heat capacity 1000, conductivity 0.026, so Pr = 0.7. Far field at 22.5 diameters or more. **No gravity** (3.1, no. 9). The wall is at one temperature because the Biot number Nu k / (2 k_wall) is 0.0012. Result: Nu = heat per length / (π k (mean wall temperature - stream temperature)).

| (my calc) | Speed | Heat per length for 10 K (π Nu k ΔT) | Flux on the 5 mm bore |
|---|---|---|---|
| Re 20 | 0.03033 m/s | 2.013 W/m | 128.2 W/m² |
| Re 40 | 0.06067 m/s | 2.679 W/m | 170.6 W/m² |

Heat enters through a face, so SU2 can run it.

### 4.3 H3 (gate): turbulent pipe with a conducting wall, correlation

- Gnielinski: Nu = (f/8)(Re - 1000) Pr / (1 + 12.7 sqrt(f/8) (Pr^(2/3) - 1)), f = 1 / (1.82 log10 Re - 1.64)², valid for Re 2300 to 5 million and Pr 0.6 to 100,000. It "reproduces more than 90% of the liquid data examined to within ±20% and is even more accurate for gases" (Eqs. 7.41 and 7.42 of the same textbook; the square root was confirmed with its worked example, 49.82 at Re 19,011).
- Targets (my calc): Re 30,000: f = 0.02361, **Nu 70.7** (Pr 0.71) and **211.3** (Pr 7).
- It catches trap 3.1 no. 5 at once: the plain wall function gives about three times the heat flux with water.
- For a cylinder in cross flow the same book gives Churchill-Bernstein (Eq. 7.65), my calc for Pr 0.7: 2.46, 3.36, 5.16 and 15.9 at Re 20, 40, 100 and 1000. It is "quite good" outside 40,000 to 400,000, with no number given. Information only.

### 4.4 H4 (report): plate-fin heat sink in still air, measured

- **Source**: Thermo 2025, 5(4), 57, https://www.mdpi.com/2673-7264/5/4/57 (CC BY 4.0).
- **Geometry**: bare extruded aluminium, 123 mm wide, 100 mm long, base 6 mm; 11 vertical fins 30 mm high, 3 mm thick, 9 mm apart.
- **Conditions**: base 50 °C, air 29.02 °C. Aluminium 202.4 W/(m K). Air: density 1.13, conductivity 0.0267, heat capacity 1007, viscosity 1.872e-5, expansion 0.0032 1/K.
- **Measured**: 9.22 W (8848.6 J in 960 s, relative standard uncertainty 3.28 %). Fin temperatures 49.8, 49.7, 49.4 and 49.6 °C (±0.2). The paper's own calculation gives 5.48 W/(m² K) against 5.46 measured.
- **Why not a gate**: the heat lost through the insulation of the vessel is not quantified, and radiation ("approximately 5% or less") is neglected.
- **Expected band**: 8.15 to 9.82 W (my calc: 9.22 less 5 % radiation and two standard uncertainties, to 9.22 plus two).

### 4.5 H5 (gate for transient heat): solid and still liquid brought into contact, exact

- **Source**: contact temperature of two semi-infinite regions, Lienhard & Lienhard (same textbook), Eq. 5.60: (Ts - T2) / (T1 - T2) = e1 / (e1 + e2) with e = sqrt(k ρ c). "Ts does not vary with time." Each side then follows the error function (Eq. 5.50).
- **Definition** (my design): a solid layer (15 W/(m K), 8000 kg/m³, 500 J/(kg K)) at 330 K touches a liquid layer at rest (0.6 W/(m K), 1000 kg/m³, 4180 J/(kg K)) at 300 K from t = 0. Each layer is 30 mm thick, outer faces insulated, no flow, no gravity. Run to 5 s; until then neither heat front reaches an outer face.
- **Targets** (my calc)

| Quantity | Exact |
|---|---|
| Interface temperature, constant in time | **324.91 K** |
| Heat that has crossed after 5 s | 2 e1 e2 / (e1 + e2) (T1 - T2) sqrt(t/π) = **99,526 J/m²** |
| Temperature at 5 s: 5 mm inside the solid, 1 mm and 2 mm inside the liquid | 327.89, 310.06, 302.37 K |

- **Check (my calc)**: a one-dimensional implicit calculation with 40 graded cells per layer and 200 steps gives the interface within 0.04 % of the 30 K and the heat within 0.5 %.
- It tests what H1 and H2 cannot: the time step, the heat capacities and the coupling between the regions within a step. The front in the liquid is only 1.7 mm deep after 5 s, so the cells at the interface must be about 0.1 mm.

### 4.6 Looked at and not used

- **Backward-facing step with a conducting slab** (Kanna & Das 2006): Teruel & Fogliatto 2013 found that two codes agree with each other but "completely disagree with the benchmark" (https://amcaonline.org.ar/ojs/index.php/mc/article/download/4551/4480). Do not use Kanna & Das. The authors' own Table 3 is usable as a report only, since the slab thickness is ambiguous.
- **SU2's own tutorials** for conjugate heat (three cylinders: https://su2code.github.io/tutorials/Static_CHT/) give pictures and no reference heat fluxes.
- **Swaged-fin heat sinks**, Zaghlol et al. 2002 (https://www.mhtlab.uwaterloo.ca/pdf_papers/mhtl02-6.pdf): absolute values only in figures.

---

## 5. Benchmarks: two-phase

### 5.1 T1 (gate): two exact free-surface checks

| Check | Definition | Exact value |
|---|---|---|
| **T1a Water in a turning tank** | upright cylinder R = 0.1 m, still level 0.1 m, Ω = 8 rad/s, water already turning with the wall, g = 9.81 | z = Ω²r²/(2g) - Ω²R²/(4g) from the still level (my derivation): centre **-16.31 mm**, wall **+16.31 mm** |
| **T1b Free sloshing** | tank L = 1 m, depth 0.5 m, start shape a cos(π x / L) with a = 10 mm, at rest | ω² = (π g / L) tanh(π H / L): period **1.1818 s** (my calc) |

The formula of T1b is the one behind SPHERIC test 10: it gives 1.9171 s for L = 900 mm, H = 93 mm (published 1.9191 s) and 1.1677 s for the deeper filling (published 1.1676 s) (https://www.spheric-sph.org/tests/test-10; my calc). T1a also tests the sign of the rotation and the volume balance.

### 5.2 T2 (gate): collapse of a water column, Martin & Moyce 1952

- J. C. Martin and W. J. Moyce, Phil. Trans. R. Soc. A 244 (1952) 312-324, Table 2, n² = 2, a = 2 1/4 in, mean column. The values were read from the scanned paper earlier and are recorded in `tests/bench_sph.py`; the paper was not opened again for this file.
- Z = z/a against T = n t sqrt(g/a), with T shifted so that T = 1.19 at Z = 1.44:

| Z | 1.67 | 1.89 | 2.11 | 2.33 | 2.56 | 2.78 | 3.00 | 3.22 | 3.44 | 3.67 |
|---|---|---|---|---|---|---|---|---|---|---|
| T | 1.43 | 1.63 | 1.83 | 1.98 | 2.20 | 2.32 | 2.51 | 2.65 | 2.83 | 2.97 |

- Same geometry as today's test (column 1 m x 2 m, tank 4 m), so the volume-of-fluid run meets the existing SPH results directly.
- Its weakness, in the words of the bubble benchmark's authors: "the limited accuracy in the experimental data and negligible influence of surface tension effects restricts its subsequent use."

### 5.3 T3 (gate): dam break with measured wall pressures and their scatter, Lobovský et al. 2014

**Source**: J. Fluids Struct. 48, 407-434; https://arxiv.org/pdf/1308.0115

**Definition**: tank 1610 x 600 x 150 mm, reservoir 600 mm long behind a gate, water depth H = 300 mm (second series 600 mm). Water 997 kg/m³, 8.9e-7 m²/s, 0.072 N/m. Pressure sensors of 4.2 mm diameter on the end wall at 3, 15, 30 and 80 mm height. 100 runs per depth. Time zero is the start of the gate, which is gone after 0.069 s (median).

**Peak pressures in mbar, H = 300 mm** (Table 2)

| Sensor (height) | Median | 2.5 % | 97.5 % |
|---|---|---|---|
| 1 (3 mm) | 91.44 | 75.06 | 130.98 |
| 2 (15 mm) | **57.49** | 53.26 | 63.31 |
| 3 (30 mm) | **43.76** | 39.79 | 49.62 |
| 4 (80 mm) | 30.15 | 24.18 | 36.32 |

**Arrival at sensor 1**: t sqrt(g/H) = **2.45** (read from Fig. 20, about ±0.01), that is 0.428 s. The 100 runs lie "within a range of about 12 ms"; time zero is known to "the order of 0.01 s".

**H = 600 mm** (medians, sensors 1 to 4): 185.7, 168.4, 138.9 and 90.09 mbar. "the two-dimensionality of the studied flow is lost" there.

**Notes**
- Sensor 1 is a jet impact ("pressure peaks are extremely localized"). Sensor 4 has its maximum later, "when the water falls back after running along the wall". Neither is a gate.
- The paper's mean front speed (1.56 sqrt(gH) for H = 300 mm, "for t* > 1") is **not** a gate: the end of the averaging window is not given, and the experiments in its Table 1 spread from 1.14 to 1.74. The T2 table gives 1.40 for T ≥ 2 (my calc), where that Table 1 lists 1.69 for the same column.
- A 2-D run is allowed for H = 300 mm: from the top views "it may be assumed that the flow is basically two-dimensional". With 2 mm cells: 241,500 cells and about 2,300 steps at interface Courant 0.5 (my calc, 3.5 m/s, 0.65 s).
- The data site named in the paper answers 404. Everything needed is in the paper.

### 5.4 T4 (gate, oil only): sloshing with measured impact pressures, SPHERIC test 10

**Source**: https://www.spheric-sph.org/tests/test-10 (Souto-Iglesias & Botia-Vera), data archive linked there

**Definition**: tank 900 x 508 mm, 62 mm wide, turning about the centre of the bottom line. Lateral case: depth 93 mm, sensor 93 mm high on the left wall. The roll angle (about ±4°) is given as a file. Oil: 990 kg/m³, 0.045 Pa s, 0.033 N/m, roll period 1.5353 s. Water: 998, 8.94e-4, 0.0728, 1.6295 s (0.85 T1).

**First four peaks in mbar, mean ± standard deviation of the 102 repeats** (my calc from the published repeatability files)

| | 1st | 2nd | 3rd | 4th |
|---|---|---|---|---|
| **Oil, lateral** | **6.865 ± 0.159** | **6.489 ± 0.252** | **5.444 ± 0.250** | **5.527 ± 0.240** |
| Water, lateral | 37.1 ± 7.3 | 48.2 ± 15.0 | 46.9 ± 17.1 | 46.4 ± 13.2 |

- Peak times in the representative oil record: 2.431, 4.066, 5.621 and 7.174 s. The small rise at 0.867 s is not one of the four.
- The authors on the lateral oil case: "particularly relevant because no 3D structures seem to onset which makes it a good candidate for a laminar 3D simulation."
- 2-D run with 4 mm cells: 28,600 cells, about 3,800 steps (my calc).
- **The recorded roll angle is needed to run the case.** It is not a clean sine (+3.90° / -4.07°). The page gives no licence, only "When using this test case, please cite these references", so the file must not be shipped. The test fetches it, and is skipped with the reason shown when it is missing. The archive is 242 MB; one file can be read from it by HTTP range requests (done here).
- The test document mentions trapped air in the lateral impacts. The particle solvers have no air. If they miss the peaks for that reason, sloshing impact pressures stay not verified.

### 5.5 T5 (gate for surface tension): pressure in a drop at rest

- Exact: pressure jump = σ/R (2-D), 2σ/R (3-D). With the data of T6 (σ = 24.5, R = 0.25, 2-D, no gravity): **98.0** (my calc). A water drop of 1 mm radius: 145.6 Pa.
- Also record the largest velocity. It should be zero; what is left is the solver's own false current.

### 5.6 T6 (gate for surface tension): rising bubble, Hysing et al. 2009

**Source**: Int. J. Numer. Meth. Fluids 60, 1259-1288 (doi 10.1002/fld.1934), free copy: https://www.karlin.mff.cuni.cz/~hron/NMMO403/1934_ftp.pdf

**Definition, case 1** (2-D): box 1 x 2, bubble of radius 0.25 at (0.5, 0.5), top and bottom no-slip, sides free-slip, until t = 3. Densities 1000 / 100, viscosities 10 / 1, gravity 0.98, surface tension 24.5 (Re 35, Eo 10).

| Quantity | TP2D | FreeLIFE | MooNMD | Paper's conclusion |
|---|---|---|---|---|
| Smallest circularity | 0.9013 | 0.9011 | 0.9013 | "0.9012±0.0001 around t = 1.9" |
| Largest rise speed | 0.2417 | 0.2421 | 0.2417 | "0.2419±0.0002", between t = 0.921 and 0.932 |
| Centre height at t = 3 | 1.0813 | 1.0799 | 1.0817 | "1.081±0.001" |

**Case 2** (density 1, viscosity 0.1, surface tension 1.96, Eo 125): first speed maximum 0.2524 / 0.2514 / 0.2502. For the circularity there is "no real agreement". Information only.

Circularity is the perimeter of a circle of equal area divided by the bubble's perimeter; the rise speed is the mean over the bubble.

---

## 6. Benchmarks: rotating

### 6.1 R1 (gate): flow between two cylinders (Taylor-Couette), exact

**Sources**
- https://doc.openfoam.com/2312/examples/verification-validation/laminar/rotating-cylinders-2d/ : R1 = 1, R2 = 2, viscosity 1, inner cylinder 100 rad/s (Re 100), outer at rest; simpleFoam with MRF; "u_θ = A r + B/r".
- Laminar torque: Dubrulle et al., https://arxiv.org/pdf/1106.1276 , Eq. 34. It equals T/h = 4π μ Ω R1² R2² / (R2² - R1²) (my derivation, compared with the formula on the page).
- Onset of Taylor vortices: Esser & Grossmann, https://arxiv.org/pdf/cond-mat/9509136 , Eq. 7: Re = (1 + η)² / (2 α² η sqrt((1 - η)(3 + η))), α = 0.1556, η = R1/R2, Re = R1 Ω (R2 - R1)/ν.

**Targets** (my calc)

| Quantity | Value for the case above (density 1) |
|---|---|
| Speed at r = 1.25 / 1.5 / 1.75 | **65.00 / 38.89 / 17.86** |
| Torque per height | **1675.5** |
| Pressure difference p(2) - p(1) | **2172.0** |

**Traps**
- The OpenFOAM page prints the last term of the pressure formula with a plus sign. It must be minus (my derivation); with the plus sign the difference would be -11,161.
- The vortices start at Re = 70.2 for R1/R2 = 0.5. **The page's Re 100 is valid in 2-D only.** A 3-D model must stay below: use Re 50 and slip end walls, for which the solution is exact at any height.

**Four versions**

| | What it proves |
|---|---|
| **R1a** 2-D, Re 100, MRF / rotating frame | torque, sign, units, static outer wall inside the zone |
| **R1b** 3-D from CAD, Re 50 (unit case with 50 rad/s: torque per height **837.8**) | the whole chain from CAD faces to torque |
| **R1c** the same with heat (below) | rotation and conjugate heat together |
| **R1d** 2-D, inner part of the mesh turning, interface at r = 1.5 | sliding interface (OpenFOAM), zone interface (SU2) |

**R1c definition** (my design; the flow has no radial part, so heat crosses the gap by conduction only): shaft radius 20 mm at 330 K turning at 7.583 rad/s (72.4 rpm, Re 50, onset 95.9), air gap to 25 mm, static sleeve to 30 mm with 0.2 W/(m K), outside 300 K, air as in H1, no gravity. Exact: heat **19.854 W/m** = 2π (T1 - T3) / (ln(R2/R1)/k + ln(R3/R2)/k_sleeve), sleeve inner face **302.88 K**, torque **1.927e-6 N m/m**.

### 6.2 R2 (gates R2a, R2c; report R2b): disks

**R2a: slow disk facing a wall, exact.** Disk radius 50 mm, gap 2.5 mm, slip wall around the rim, density 1000, viscosity 0.1 Pa s, 8 rad/s. Torque = π μ Ω R⁴ / (2 e) with gap e = **3.1416e-3 N m** (my derivation; with a slip rim it is exact for any gap as long as inertia is small). Inertia adds 0.0043 (Ω e²/ν)² = 0.11 % here (my calc, series and numerical solution of the similarity equations).

**R2b: enclosed disk, measured correlations** (Daily & Nece 1960, quoted in https://arxiv.org/pdf/1305.2882 , Eqs. 38-41). One face, C = M / (½ ρ Ω² R⁵), G = gap/R, Re = Ω R²/ν:

| Regime | C | Example with G = 0.1 (my calc) |
|---|---|---|
| I laminar, merged layers | π / (G Re) | the exact formula of R2a |
| II laminar, separate layers | 1.85 G^0.1 Re^-0.5 | Re 50,000: **6.57e-3** |
| III turbulent, merged | 0.04 G^-0.167 Re^-0.25 | - |
| IV turbulent, separate | 0.051 G^0.1 Re^-0.2 | Re 1,000,000: **2.56e-3** |

The review gives no scatter for these fits.

**R2c: free disk, exact.** The similarity solution gives the wall shear -G'(0) = "0.61592" (Rogers & Lance, quoted in https://arxiv.org/pdf/1403.0886); my numerical solution: 0.615922 (around the axis) and 0.510233 (radial). Shear stress = 0.6159 ρ r sqrt(ν Ω³). Valid below a local Re of about 1.8e5 (review above). Case: disk radius 100 mm in still air (as in H1) at 75.83 rad/s (Re 50,000): **0.0950 Pa** around the axis at r = 50 mm. The layer is thin: sqrt(ν/Ω) = 0.45 mm (my calc).

### 6.3 R3 (gate): propeller PPTC VP1304, open water (torque and thrust)

**Sources** (SVA Potsdam): "The data are free to download and free to use. However, we only kindly request that the SVA is mentioned as source of the data." https://www.sva-potsdam.de/en/potsdam-propeller-test-case-pptc/
- Geometry (STEP, IGES and 3dm; a detailed model and one with the gap between hub and blade closed): https://www.sva-potsdam.de/wp-content/uploads/2016/03/case2-1_open_water_test_geometry.zip
- Case: https://www.sva-potsdam.de/wp-content/uploads/2016/03/case2-1_PPTC_owt.pdf ; test report: https://www.sva-potsdam.de/wp-content/uploads/2016/04/SVA_report_3752.pdf
- Results of 14 viscous calculations: https://www.sva-potsdam.de/wp-content/uploads/2016/03/smp11_case21_eval_OWT.pdf

**Definition**: diameter 0.250 m, 5 blades, right-handed, hub ratio 0.300, n = 15 1/s. Workshop water 998.67 kg/m³, 1.070e-6 m²/s. J = V/(nD), KT = T/(ρ n² D⁴), KQ = Q/(ρ n² D⁵). Forces on the blades only.

| J | KT | 10 KQ | Efficiency | Thrust, torque at 15 1/s (my calc) |
|---|---|---|---|---|
| 0.6 | **0.6288** | **1.3964** | 0.4300 | 551.9 N, 30.64 N m |
| 0.8 | **0.5100** | **1.1780** | 0.5512 | 447.6 N, 25.85 N m |
| 1.0 | **0.3994** | **0.9749** | 0.6520 | 350.5 N, 21.39 N m |
| 1.2 | 0.2949 | 0.7760 | 0.7258 | 258.9 N, 17.03 N m |
| 1.4 | 0.1878 | 0.5588 | 0.7487 | 164.8 N, 12.26 N m |

**How far the workshop's viscous codes were off** (my calc from the evaluation; mean ± standard deviation in %)

| J | KT | 10 KQ |
|---|---|---|
| 0.6 | -1.7 ± 2.2 | +1.7 ± 1.7 |
| 0.8 | -1.7 ± 1.9 | +2.1 ± 2.7 |
| 1.0 | -2.9 ± 2.6 | +1.6 ± 3.8 |
| 1.2 | -5.8 ± 3.5 | +0.3 ± 4.1 |
| 1.4 | -11.7 ± 5.6 | -1.6 ± 4.2 |

**Why this is the main rotating benchmark**: geometry, data and permission are complete; open water has no static wall near the blades, so SU2's single rotating frame applies and **two solvers can be compared with a measurement**.

**Notes**: the real propeller has a 0.3 mm gap between hub and blade near the edges. Use the organisers' model with the gap closed (`case2-1_PPTC_geo_no_gap.stp`) in both solvers. The shaft is downstream in this test ("pull" configuration in the case description).

### 6.4 R4 (gate): stirred tank with baffles (power number), Beshay et al. 2001

**Source**: Acta Polytechnica 41(6), 2001, doi 10.14311/280, https://ojs.cvut.cz/ojs/index.php/ap/article/download/280/112 (CC BY 4.0)

**Definition**: flat-bottom tank T = 0.3 m, filled to H = T, four wall baffles of 0.1 T, water at 20 °C. Impeller D = 0.1 m, blade width 0.2 D, blade angle ±1°. h is the height "from the bottom of the vessel to the lower edge of the impeller". The paper averages the power number Po = P/(ρ n³ D⁵) over Re = n D²/ν from 3e4 to 6e4.

| Impeller | h/T 0.2 | h/T 0.35 | h/T 0.5 |
|---|---|---|---|
| 6 pitched blades, 45° | 1.84 | **1.69** | 1.55 |
| 4 pitched blades, 45° | 1.44 | **1.28** | 1.22 |
| 4 pitched blades, 30° | 0.71 | 0.64 | 0.59 |
| 3 pitched blades, 45° | 1.16 | 1.04 | 0.97 |

- Disk turbine (Rushton, 6 blades, D = 100 mm, disk 1.55 mm thick): 5.41 at h/T 0.33 and 5.44 at 0.5. In a 0.8 m tank 6.51 and 6.32. Major-Godlewska & Karcz 2018 measured 5.75 in a 0.6 m tank (https://pmc.ncbi.nlm.nih.gov/articles/PMC6096688/ , CC BY 4.0).
- Accuracy: "average relative standard deviation ... in the range 2.3-16 %". The paper's fit Po = 0.996 nB^0.682 (h/D)^-0.178 (sin α)^1.995 (nB blades at the angle α) has an average error of 1.49 % and reproduces its table within -3.1 to +3.7 % (my calc).
- Torque at Re 50,000 (n = 5.02 1/s; my calc, density 998.2, viscosity 1.004e-6): 0.0677 N m (6 blades), 0.0513 N m (4 blades), 0.217 N m (disk turbine).
- **Not stated**: shaft diameter, and the blade thickness of the disk turbine. For the pitched blades the paper finds the relative thickness may be neglected. That is why the pitched blades are the gate and the Rushton turbine is not.
- The surface may be a flat slip lid, because the four baffles prevent the central vortex (assumption, to be named in the test).

### 6.5 R5, R6 (report)

- **R5 closed cubic tank without baffles**, Coughlen & Vermeulen 1968, https://escholarship.org/content/qt4cj528w3/qt4cj528w3.pdf : 5 in disk turbine with 6 blades, water at Re 41,460 / 66,210 / 105,900: power number 3.04 / 2.69 / 2.61; oil at Re 185: 4.62 (my calc from the paper's P_w = 4 Po). Impeller height and shaft are only drawn, and the horsepower column contradicts the others.
- **R6 FDA blood pump**: geometry and data in the public domain (https://github.com/OSEL-DAM/CFD-and-Blood-Damage-Benchmarks). 1035 kg/m³, 3.5 cP, 2.5 to 7 L/min at 2500 and 3500 rpm. Of 24 teams 10 were within two standard deviations of the head at all six points, and "there is not a strong correlation of CFD percent error in the predicted pump pressure head with mesh resolution" (https://par.nsf.gov/servlets/purl/10462950). An OpenFOAM study needed 4.7 to 9.4 million cells and got 164.6, 51.1 and 251.4 mmHg at conditions 1, 4 and 5 (https://pmc.ncbi.nlm.nih.gov/articles/PMC7308203/). The measured heads are printed only in figures, and no torque was measured. Too large for one process.

---

## 7. What is measured

| Output | OpenFOAM | Second solver | Check that belongs to it |
|---|---|---|---|
| Heat balance | `wallHeatFlux` per wall and region, enthalpy through the openings | SU2 `TOTAL_HEATFLUX`; Elmer boundary flux | heat in = heat out; both sides of each interface equal |
| Hottest and mean temperature of each wall and body | region fields | zone / body fields | solved range lies inside the property tables |
| Pressure drop, head = total pressure rise / (ρ g) | area averages at the openings | `MARKER_ANALYZE` | mass in = mass out |
| Torque, power = torque x speed | `forces` about the axis, pressure and friction separately | coefficients converted back | sum of all wall torques + angular momentum through the openings = 0 |
| Thrust, KT, KQ, efficiency, power number | from force and torque | the same formula on its own force | efficiency between 0 and 1 |
| Front position, level, arrival time | 0.5 surface of the liquid fraction | particles | liquid volume constant |
| Mean pressure on a sensor face | average over the face | average over the same face | second time step size |
| Wall resolution | `yPlus` per wall | own y+ | inside the range of the chosen treatment |
| Quality of the sliding interface | `AMIWeights` | - | smallest weight |

The torque balance is the rotating counterpart of the heat balance. In a closed stirred tank the impeller torque must appear again on walls, bottom and baffles.

---

## 8. Recommended approach for this program

**Heat on any part**
1. OpenFOAM `chtMultiRegionSimpleFoam` (steady) and `chtMultiRegionFoam` (transient), extending the electronics case writer from block grids to snappy meshes with one region per CAD body.
2. Second solver by case:
   - **SU2** (one flow zone, one heat zone per solid, own gmsh mesh for each) when heat enters through faces and the flow is forced.
   - **Elmer** on its own gmsh mesh when a body makes heat in its volume or buoyancy drives the flow. It is laminar and already proven on the cavity.
3. Laminar first (gates H1 and H2; H5 before any transient result). Turbulent conjugate heat waits for wall layers with y+ ~ 1 on both meshes (P5 / F4), then H3.
4. **Independent because**: cell-centred against point-centred finite volumes or finite elements, separate meshes, separate coupling at the wall.

**Two-phase**
1. OpenFOAM `interIsoFoam`; 2-D for flat cases, 3-D for small ones.
2. Second solver: the two SPH engines, wherever the air and the surface tension do not matter. Gates T1 to T4.
3. **Independent because**: a fixed mesh with two fluids against moving particles without air.
4. For surface tension and bubbles: evaluate Kratos' two-fluid solver as a separate process (gates T1, T2, T5, T6). Until it passes, such studies are refused or shown as one solver's result, not verified.

**Rotation**
1. OpenFOAM `simpleFoam` with MRF for steady results, `pimpleFoam` with a sliding interface for transient ones. No SRF (3.3, no. 6).
2. Second solver: SU2 `ROTATING_FRAME` with `MARKER_SHROUD` when every static wall is a surface of revolution (propellers, fans in round ducts, disks, shafts). Elmer in addition for laminar cases.
3. **Independent because**: OpenFOAM turns a zone inside a standing frame, SU2 solves everything in the turning frame, on another mesh and with another discretisation.
4. Baffles, volutes, guide vanes: OpenFOAM alone, with the measured power number of R4 as the only check. **Label: not verified.** SU2's zone interface may take over when it has passed R1d and R4.

**Order of work**: (a) R1a, R1b, R2a: small, exact, and they prove MRF in the serial build. (b) H1, H2, H5. (c) T1, T2, T3, T4. (d) R1c, R1d, R2c, and R4 with OpenFOAM alone (wall functions). (e) After P5 / F4: H3, R3 and SU2's part of R4. (f) Kratos with T5, T6.

---

## 9. Benchmark list with pass limits, fixed 2026-12-25

**Rules for every gate**
- Each solver named must be inside the limit on its own, and the two must agree within 5 % (the program's existing band). One exception, fixed now: the pressure peaks of T3 and T4. There the two must agree within 20 % (the two ends of a ±10 % limit), because the measured peaks themselves scatter by 5 to 13 % (95 % range). In user studies such peaks stay not verified unless they meet the 5 %.
- At least two meshes, cell size smaller by a factor of 1.5 or more. The finer one counts. If the judged value still moves by more than the limit between them, the gate fails even if the number is right.
- Balances on every run: heat 1 % (H1: 0.5 %), mass 0.1 %, liquid volume 0.5 %, torque 2 % (R1a, R1d, R2a: 0.5 %). Reason: each is at most two thirds of the result limit it could disturb.
- A failed gate switches the feature off with the reason in the window. **No limit is changed after a run.**

| ID | Case (solvers) | Reference | Limit | Reason for the limit |
|---|---|---|---|---|
| **H1** | Conducting channel, 2-D; conducting tube from CAD (OpenFOAM, SU2, Elmer) | 1.8681 / 0.5000 K / 218.69 K/m; 5.2885 / 0.6082 K / 328.03 K/m | 1 % (channel), 3 % (tube) | Exact solution. The cavity test already reaches 0.6 % on a block grid. The tube adds the faceted CAD mesh, where SU2 was 2.5 % off in the pipe study |
| **H2** | Heated cylinder Re 20, 40 (OpenFOAM, SU2) | Nu 2.465, 3.28 | 3 % | Published calculations scatter with 1.3 to 2.0 % standard deviation; 3 % is 1.5 to 2.3 of these |
| **H3** | Turbulent pipe with conducting wall, Pr 0.71 and 7 (OpenFOAM, SU2) | Nu 70.7, 211.3 at Re 30,000 | 20 %, and 5 % between the solvers | The source claims ±20 % for its data. Necessary, not sufficient: the 5 % agreement decides |
| H4 | Plate-fin heat sink (OpenFOAM, Elmer) | 9.22 W | report; expected 8.15 to 9.82 W | Unquantified heat loss and neglected radiation in the test |
| **H5** | Sudden contact, transient (OpenFOAM, Elmer; SU2 if it accepts a fluid at rest) | 324.91 K; 99,526 J/m² after 5 s | 1 % of the 30 K; 2 % on the heat | Exact. A calculation with 40 cells per layer already reaches 0.04 % and 0.5 %. The heat also carries the error of the first steps |
| **T1a** | Turning tank (OpenFOAM, SPH) | -16.31 / +16.31 mm | 5 % of the 32.6 mm difference | Exact. 1.6 mm is less than one 2 mm cell or particle |
| **T1b** | Free sloshing (OpenFOAM, SPH) | 1.1818 s | 2 % | Exact for small waves; the start height adds about (π a/L)² = 0.1 % |
| **T2** | Water column (OpenFOAM, SPH) | T(Z) table | 10 % on T | Unchanged from today's test: single runs in the paper's table spread by up to about 0.2 in T |
| **T3** | Dam break H = 300 mm (OpenFOAM, SPH) | arrival 2.45; peaks 57.49 and 43.76 mbar | arrival 5 %; sensor 2 within 47.5 to 69.1, sensor 3 within 35.4 to 54.0 mbar | Arrival: half the spread (6 ms) + time zero (10 ms) = 3.7 %, rounded up. Peaks: measured 95 % range widened by 10 % of the median, because the gate's motion is not modelled |
| T3 rest | Sensors 1 and 4, H = 600 mm, front speed | section 5.3 | report | Jet impact, late fall-back, 3-D flow, undefined window |
| **T4** | Sloshing, oil, lateral (OpenFOAM, SPH) | 6.865, 6.489, 5.444, 5.527 mbar | 10 % on each peak; peak times 31 ms | Two standard deviations of the 102 repeats are 4.6 to 9.2 %. 31 ms = 2 % of the roll period |
| T4 rest | Water, lateral | section 5.4 | report | Repeats scatter by 20 to 36 % |
| **T5** | Drop at rest (OpenFOAM, Kratos) | 98.0 (2-D) | 5 % | Exact. The program's band; a worse solver may not show surface tension results |
| **T6** | Rising bubble, case 1 (OpenFOAM, Kratos) | speed 0.2419; travelled height 0.581; circularity 0.9012 | 3 %; 3 %; 2 % | Three codes agree within 0.2 %, so the reference is sharp; 3 % leaves room for the finite thickness of the interface and stays below the 5 % band. The height is the integral of the speed and gets the same limit |
| **R1a, R1d** | Taylor-Couette 2-D, Re 100 (R1a: OpenFOAM, SU2, Elmer; R1d: OpenFOAM, SU2) | 1675.5; 65.00 / 38.89 / 17.86 | 1 % | Exact, block grid |
| **R1b, R1c** | The same in 3-D at Re 50, and with heat (OpenFOAM, SU2, Elmer) | 837.8; 19.854 W/m, 302.88 K, 1.927e-6 N m/m | 3 % (temperature: of the 30 K) | Exact, CAD mesh as in H1 |
| **R2a** | Slow disk (OpenFOAM, SU2, Elmer) | 3.1416e-3 N m | 2 % | Exact; inertia adds 0.11 %. Thin gap from CAD, at least 10 cells across |
| R2b | Enclosed disk, regimes II and IV | 6.57e-3; 2.56e-3 | report; 5 % between the solvers | The review states no scatter for the fits |
| **R2c** | Free disk, local shear at 0.3 to 0.7 R (OpenFOAM, SU2) | 0.6159; 0.0950 Pa at r = 50 mm | 3 % | Exact, but the rim disturbs the outer part |
| **R3** | Propeller PPTC, J 0.6, 0.8, 1.0 (OpenFOAM, SU2) | KT and 10 KQ table | 6 % at J 0.6 and 0.8; 8 % at J 1.0 | Mean plus two standard deviations of 14 published viscous calculations: KT 6.0, 5.4 and 8.1 %, 10 KQ 5.0, 7.4 and 9.2 %. The two larger KQ values were not granted |
| R3 rest | J 1.2 and 1.4 | table | report | Published codes miss KT by 6 and 12 % on average |
| **R4** | Stirred tank, 4 and 6 pitched blades, h/T 0.35 (OpenFOAM; SU2 when R1d passes) | Po 1.28 and 1.69 | 10 %, and Po must fall from h/T 0.2 to 0.5 | Between the scatter of single readings (2.3 to 16 %) and the 1.49 % of the paper's fit |
| R4 rest | Rushton turbine | Po 5.41 | report; expected within 15 % | Blade thickness not stated; published values 5.4 to 6.5 |
| R5, R6 | Cubic tank; FDA pump | section 6.5 | report | Incomplete geometry; too large for one process |

Bold = gate.

---

## 10. What the user must give

**Always**: which bodies are fluid, solid or left out; openings (velocity, flow rate or pressure); steady or a duration; the outputs wanted.

**Heat**
- Conductivity of every solid; density and heat capacity too (transient runs and SU2 need them).
- Fluid conductivity, heat capacity, viscosity, density, and the expansion coefficient if gravity acts. Tables with their temperature range where the values change.
- Where heat enters: watts in a body, watts or W/m² on a face, or a fixed temperature. Inlet temperature, outside temperature and film coefficient on outer faces.
- Contact or coating resistance where bodies touch.
- Direction of gravity, or none.

**Two-phase**
- Density and viscosity of both fluids; surface tension; contact angle if it matters.
- First filling: a level or a closed CAD body. Which faces are open to the air.
- Motion of the container (table of angle or position over time).
- Sensor points with their diameter.

**Rotation**
- Axis (point and direction), speed in rpm with the sense shown as an arrow.
- Which faces turn. The body that encloses the turning zone (offer one automatically). Which walls inside it stand still.
- Reference diameter for KT, KQ and power number.

The program computes and shows before the run: Re, Pr, Gr/Re², Ma, y+ estimate, capillary time step, number of steps, and for rotation the tip speed and the onset Re of Taylor vortices in round gaps.

---

## 11. Cases to refuse (with the reason in the window)

| Case | Reason |
|---|---|
| Boiling, condensation, cavitation | No benchmark here, no second solver |
| Heat together with a free surface | interFoam and interIsoFoam are "isothermal" |
| Gas and liquid with compressible gas (trapped air cushions) | Not covered by any gate |
| Surface tension or contact angle deciding the result | Until a second solver has passed T5 and T6 |
| Stirred tank with a moving surface (vortex), marked VERIFIED | Only OpenFOAM combines a rotating zone with a free surface |
| Liquid thinner than about 4 cells | The interface is not resolved (own limit) |
| Turbulent conjugate heat with wall functions, marked VERIFIED | SU2 stops there (2.2, no. 1); one solver only |
| Heated wall with a wall function in SU2 | SU2 does not stop but has no treatment for it (2.2, no. 2) |
| Liquid with `alphatWallFunction` | About threefold heat flux at Pr 7 (3.1, no. 5) |
| Property table shorter than the possible temperature range | Wrong values without a warning (3.1, no. 4) |
| Solid without conductivity, density or heat capacity | SU2 would use steel and air values |
| Rotation with buoyancy, marked VERIFIED | SU2 cannot combine them (2.2, no. 7). Elmer may be possible: open question 5 |
| One rotating frame with a static wall that is not round about the axis | Wrong physics (3.3, no. 4) |
| Steady MRF when the torque changes by more than 5 % with the rotor position | Needs the sliding mesh |
| Rotor touching its casing, or overlapping bodies | No gap to solve |
| Tip speed or flow above Mach 0.3 | Incompressible solvers only: "As a rule of thumb, the Mach number is below about 0.3" (SU2 incompressible guide) |
| Peak pressure at one point as a verified number | Measured peaks scatter too much: T3 sensor 1 by -18 to +43 % (95 % range), T4 water by 20 to 36 % (standard deviation) |

---

## 12. Licences

| Item | Licence | Source |
|---|---|---|
| OpenFOAM v2412 | GPL v3 or later | file headers in the pack |
| cfMesh (in the pack) | "GNU General Public License ... either version 3 of the License, or (at your option) any later version" | header of https://raw.githubusercontent.com/wyldckat/cfMesh/master/meshLibrary/utilities/meshes/polyMeshGen/polyMeshGen.H |
| SU2 8.6.0 | LGPL v2.1 | THIRD_PARTY_NOTICES.md |
| Elmer | GPL v2 / LGPL v2.1 | THIRD_PARTY_NOTICES.md |
| gmsh | GPL v2 or later | THIRD_PARTY_NOTICES.md |
| DualSPHysics | "GNU Lesser General Public License v2.1" | https://raw.githubusercontent.com/DualSPHysics/DualSPHysics/master/README.md |
| SPlisHSPlasH | "The MIT License (MIT)" | https://raw.githubusercontent.com/InteractiveComputerGraphics/SPlisHSPlasH/master/LICENSE |
| Kratos FluidDynamicsApplication (candidate) | BSD with 4 clauses, the last asks for an acknowledgement in advertising: "This product includes Kratos Multi-Physics technology." | https://raw.githubusercontent.com/KratosMultiphysics/Kratos/v10.4.4/kratos/license.txt |

- **Kratos**: whether the 4-clause licence may be combined with GPL code in one program is **NOT CONFIRMED** (the FSF pages did not answer). The installed Kratos packages carry the same licence and run as a separate process; do the same here.
- **Benchmark data**: PPTC free to use, name SVA Potsdam. Beshay 2001, Major-Godlewska 2018 and Thermo 2025: CC BY 4.0, name the authors. FDA pump: public domain. SPHERIC test 10: no licence given, do not ship the files. Papers and the textbook: numbers quoted with the source.
- **Documentation at doc.openfoam.com** is CC BY-NC-ND 4.0: quote, do not copy into the program's help.
- Nothing proposed here costs money or needs an account.

---

## 13. Open questions

1. **MRF, cyclicAMI, interFoam and interIsoFoam in the serial Windows build**: present, not run. First gates R1a, R1d and T1.
2. **SU2 frozen-rotor interface, incompressible**: no regression test found. R1d decides; without it every baffled machine stays not verified.
3. **SU2, a standing conjugate wall in a rotating zone** (R1c): the wall takes its speed from the grid (my reading, `BC_ConjugateHeat_Interface`), and `MARKER_SHROUD` sets that to zero. Whether both may name the same wall is not documented. The same holds for the inflow of R3: whether SU2 expects it in the standing or the turning frame was not found. Both need a small test first.
4. **SU2 heat source in a solid**: only through the Python wrapper (my reading), and the installed Windows package shows no compiled wrapper module (folder listing). A chip therefore goes to Elmer. A turbulent flow over a chip has no second solver.
5. **Elmer with rotation and buoyancy together**: the manual describes both terms; whether they can act together was not tested.
6. **Wall layers for SU2's own mesh** (P5 / F4, docs/research_meshing.md). H3, R3 and R4's second solver wait for them.
7. **Kratos two-fluid solver**: accuracy unknown, licence question above.
8. **CAD bodies that do not quite touch or slightly overlap**: how snappy assigns the thin gap was not found in a source. Needs a test and a clear message.
9. **Radiation** in general conjugate cases: which second solver?
10. **DualSPHysics rotation sign** (REVIEW, P1) must be fixed before T1a and T4 count.
11. **THIRD_PARTY_NOTICES.md** in the repository root has no line for OpenFOAM, DualSPHysics or SPlisHSPlasH, while the notices of release 1223 name DualSPHysics. Worth a look; nothing was changed here.
12. **R4 details**: shaft diameter is missing in the paper. Test the influence of 8 and 12 mm shafts before the gate counts.

---

## Appendix A. Sources tried that could not be read (or were dropped)

At the last check of all links (2026-12-25) three servers did not serve an automatic request: amcaonline.org.ar (no answer), mdpi.com (403) and escholarship.org (202). The three documents had been opened and read before.

- **develop.openfoam.com**: no answer. The mirror at gitlab.com was used; it limits the number of requests (HTTP 429), so the boundary-condition files of the dam-break tutorial were not read and the API pages were used instead.
- **doc.openfoam.com**: 404 for the pages of `propellerInfo` and `omegaWallFunction`.
- **Lobovský data site** (canal.etsin.upm.es): 404. The paper's tables and Fig. 20 were used.
- **gnu.org, directory.fsf.org** (licence list): time-out.
- **raw.githubusercontent.com**: often HTTP 503; the cfMesh README could not be fetched again, one of its source headers was read instead.
- **HTTP 403**: hindawi, wiley, core.ac.uk, sourceforge, doaj, epj-conferences. **HTTP 406**: nitech.repo.nii.ac.jp (power correlations for impellers). **HTTP 503**: Chinese Journal of Mechanical Engineering. **HTTP 404**: fda.gov/media. **HTTP 429**: Wikipedia. **Bot check**: thermopedia.
- **Not opened** (books, paywalled, or only quoted by others): Kanna & Das 2006; Ramšak 2015; Daily & Nece 1960; Rogers & Lance 1960; Bharti et al. 2007 and the other cylinder papers in H2 (values through the two arXiv papers); the conjugate-heat paper with manufactured solutions, J. Comput. Phys. 307 (2016) 308-320.
- **Camps et al. 2019** (https://www.aidic.it/cet/19/74/225.pdf): four ways of measuring the power of a 1 L reactor differ by "less than 30 %". Small laboratory reactors are no gate.
- **Tamburini et al. 2019** (https://www.aidic.it/cet/19/74/173.pdf): values only in a figure.
- **Kratos examples** (two-fluid dam break, cylinder cooling): pictures only.

## Appendix B. Checks I ran (my calc), 2026-12-24 and 25

Small Python calculations only; none is part of the repository.
- H1: finite-volume solution of the finite-length channel (two grids) and tube (two grids) against the exact values: section 4.1. Wall of 20 W/(m K): developed values not reached.
- H2: mean and scatter of the published Nusselt numbers; Gr/Re² 3.55 and 0.89; Biot number 0.0012.
- H3: Gnielinski formula checked with the textbook's worked example (49.82).
- H5: exact values, and a one-dimensional finite-volume run on two grids (interface 0.035 and 0.009 % of 30 K, heat -0.50 and -0.13 %).
- H4: heat 9.217 W from 3.467 kg, 0.61 K and 960 s (heat capacity 4184); fins 11 x 3 + 10 x 9 = 123 mm.
- Property tables: the lookup code replayed in Python (wrong interval at the last row, read past the end above it).
- Thermal wall functions: heat-flux ratios in 3.1.
- T1: volume integral of the paraboloid is zero; sloshing formula against the two published periods.
- T2: slope of the table 1.30 (all), 1.40 (T ≥ 2).
- T3: median peaks divided by ρ g H = 3.12, 1.96, 1.49, 1.03, as in the paper's Fig. 18.
- T4: statistics of the published repeat tables (102 runs each).
- R1: torque formula against Eq. 34 of Dubrulle et al.; pressure sign; onset 70.2 (R1/R2 = 0.5) and 95.9 (0.8).
- R2: similarity equations of the free disk (0.615922 against the published 0.61592) and of the disk facing a wall (series 1 + 0.004286 x², x = Ω e²/ν, against the numerical solution 1.00428 at x = 1).
- R3: the report's polynomials reproduce the measured table; statistics of the 14 viscous calculations.
- R4: the three fits in the paper reproduce its tables; torque values.
- R5: forces and P_w are consistent, the horsepower column is not.
- Units: 47.7 rad/s = 455.5 rpm.
