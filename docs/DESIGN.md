# SolverStudio - design

One application, SOLIDWORKS-Simulation-style interface (study tabs, PropertyManager panels, click
faces, Run, Results), many open-source solvers behind it.

## Rule 1: a wrong result is the worst outcome

1. **Every study type runs on at least two independent solvers** (different code bases, preferably
   different discretisations). The key outputs (max displacement, max stress, frequencies, buckling
   factor, pressure drop, drag, peak force...) are compared.
   * agree within the study's tolerance -> result shown as **Verified by N solvers**;
   * disagree -> result shown as **UNVERIFIED** with every solver's value side by side, and the report
     says so on the first page. The app never picks one silently.
2. **Benchmark gate.** A solver is enabled for a study type only after it passes that type's
   closed-form / published benchmarks (tests/bench_*). A failing pair is hidden or flagged, not shipped.
3. **Mesh check.** Optional automatic second run at a finer mesh; the change is reported
   (Richardson estimate where applicable).
4. **Sanity checks** before and after every run: units, reaction-force balance (sum of reactions =
   applied load), mass / flow balance, energy balance (explicit), positive-definite results.

## Domains and solver pairs

| Domain | Primary | Cross-check(s) | Benchmarks |
|---|---|---|---|
| Static, frequency, buckling, thermal (linear) | CalculiX | Kratos, FEniCSx, Elmer, deal.II | cantilever deflection, plate with hole Kt, cantilever modes, Euler buckling, 1-D conduction |
| Nonlinear (material, large deflection), contact | CalculiX | Code_Aster | elastic-plastic bar, Hertz contact, large-deflection cantilever |
| Fatigue | Code_Aster | own S-N / rainflow on CalculiX stresses | constant-amplitude S-N life, Miner sum |
| Composites (layered shells) | CalculiX | Code_Aster | laminate plate (CLT) deflection |
| Drop / impact / crash (explicit) | OpenRadioss (OpenCourant) | CalculiX explicit, Kratos explicit | bar impact (rho c A v), two-body momentum, energy |
| CFD (incompressible) | OpenFOAM | SU2 (incompressible), Code_Saturne | Poiseuille, power-law pipe, sphere/cylinder drag |
| Granular (DEM) | LIGGGHTS | Yade, Project Chrono, Kratos DEM | Hertz two-sphere impact, angle of repose, hopper discharge (Beverloo) |
| SPH (free surface, sloshing, water impact) | DualSPHysics (GPU) | PySPH | dam break (Martin & Moyce), hydrostatic column |
| Low-frequency magnetics | Elmer | GetDP, FEMM (2-D) | solenoid field, magnetic circuit with gap, eddy-current skin depth |
| High-frequency EM | openEMS | Meep, Palace | rectangular waveguide cut-off, patch antenna resonance |
| Acoustics | Elmer (Helmholtz) | Bempp-cl, Code_Aster | duct modes, pulsating sphere radiation |
| Optics | Optiland | ray-optics | singlet focal length, spot size vs paraxial |
| Combustion / chemistry | OpenFOAM reacting | Cantera (0-D/1-D) | laminar flame speed, adiabatic flame temperature |
| Multibody | Project Chrono | Exudyn, MBDyn | pendulum period, slider-crank |
| Rotor dynamics | ROSS | own FE beam | Jeffcott rotor critical speed |
| Batteries | PyBaMM | - (single physics model; flagged) | published discharge curves |
| Radiation transport | OpenMC | Geant4 | slab attenuation |
| Optimisation | OpenMDAO | pymoo, Dakota | analytic test functions |

## Architecture

* `solverstudio/core`: geometry (Gmsh/OpenCASCADE), materials (curated + SOLIDWORKS libraries on the
  PC), fluids, units, the 3-D viewer, face picking, reports, the WSL/local process runner.
* `solverstudio/modules/<domain>`: study definition, PropertyManager panels, one adapter per solver
  (write input, run, read results into a common result object), benchmarks.
* `solverstudio/verify.py`: runs the adapters, compares the key outputs, produces the verdict.
* Existing verified apps are kept as modules: ImpactStudio (OpenCourant) and FlowStudio (OpenFOAM).

## Installation sources

* Windows pip: Kratos, Cantera, PyBaMM, Optiland, OpenMDAO, pymoo, Exudyn, ROSS, Bempp-cl, k-Wave, Netgen.
* WSL Ubuntu 26.04 apt (needs the user's sudo): calculix-ccx, fenicsx, deal.ii, liggghts, yade, meep,
  getdp, gmsh, paraview, lammps, gromacs, quantum-espresso.
* WSL other: OpenFOAM 13 (installed), Elmer (PPA or source build), Code_Aster, SU2, DualSPHysics
  (binary release), openEMS, Chrono, OpenMC, Geant4.
* Windows: OpenCourant (installed).

## As built (2026-12-06) - differences from the plan above

The table above is the original plan. What actually runs, and every benchmark number, is in the README status
table; the full test pass is `tests/run_all.py` (report in `tests/_out/TEST_REPORT.md`). Departures from the plan,
each forced by a benchmark or by what installs on this PC:

* Linear structural: Kratos, scikit-fem, CalculiX, FEniCSx (Elmer and deal.II adapters not written; four
  independent solvers already agree). CalculiX *BUCKLE failed its benchmark and is not used for buckling.
* Nonlinear: CalculiX + FEniCSx (own J2 return map). Kratos' J2 law failed the uniaxial benchmark -> excluded.
  Code_Aster is not installed. Contact between parts: not enabled (no second contact solver yet).
* Fatigue: S-N/Goodman/Miner on the stress of all four static solvers (not Code_Aster).
* Composites: homogenised orthotropic solids on CalculiX, FEniCSx, scikit-fem (no layered shells).
* Impact: OpenRadioss + an independent explicit solver written for SolverStudio (one body onto the rigid
  floor); CalculiX/Kratos explicit were not used.
* CFD: OpenFOAM 13 + SU2 8.6.0. The installed OpenFOAM 13 build fails convective benchmarks (README).
* SPH: DualSPHysics 5.4 built for CPU (no CUDA toolkit in WSL) + PySPH; 2-D vertical-plane studies.
* Electromagnetics: RF cavity (FEniCSx N1curl-2 + scikit-fem), electrostatics / DC conduction / magnetic
  circuits through the exact conduction analogue on the thermal solvers. 3-D magnetics with air, antennas:
  not enabled.
* Acoustics: modes and driven response on scikit-fem + FEniCSx (not Elmer/Bempp).
* Combustion: Cantera only (two equilibrium algorithms; flame speed single) -> amber "same package" banner.
* Multibody: Exudyn + SciPy (Chrono not installed). Batteries: PyBaMM DFN + SPMe (same package, amber).
* Radiation transport: not enabled (OpenMC/Geant4 and nuclear data not installed).
