# FDS, code_saturne, PyFR, Nek5000 / NekRS: take them or not? (research, source-checked)

Compiled 2026-12-25 for docs/PLAN_2026-12-24.md (its lists "Ready on Windows" and "No ready Windows build found", item
F7 "Flow with heat on any part" and item S4 "third flow solver"). Research only: nothing was installed, built or run.

**Overview**

- **FDS 6.11.2** (fire and smoke): **take now** - optional download, runs as its own program - Windows: yes, official
  installer - 47.9 MB to download, 131.9 MB on disk (smallest useful set)
- **code_saturne 9.2.0** (general flow): **do not take** - its licence would allow it inside the program - Windows: no,
  none since 2019 - size for Windows NOT CONFIRMED (Linux package 10 MB without its libraries)
- **PyFR 3.1** (resolved flow in time, graphics card): **take later** - optional download - Windows: only after moving
  one import, not tried - 1.6 MB to download, 7.3 MB on disk on top of the solver pack; NVIDIA's libraries (433 MB) only
  for CUDA
- **Nek5000 19.0 / NekRS 26.0** (the same task): **do not take** - their licences would allow it inside the program -
  Windows: no, NekRS excludes it - size NOT CONFIRMED (source archive of Nek5000: 97.5 MB)

**Rules used in this file** (same as docs/research_closeout_structural.md)

- Every version, date, size, licence term and reference value was read from the URL next to it, opened on 2026-12-24 or
  2026-12-25. Text in "double quotes" is quoted as the source writes it.
- My own calculations are marked **(my calc)**, with the formula.
- What an opened source did not confirm is marked **NOT CONFIRMED**.
- Pass limits are fixed here, before any run of this program, with their reason. They are never loosened afterwards.
- No caches, archives or browser disguises were used. Sources that could not be read are listed in Appendix A.

---

## 1. FDS (Fire Dynamics Simulator): fire and smoke

### 1.1 Verdict

**Take now**, as an optional download that runs as its own program. It is the only tool here that brings a new study
type (fire and smoke in rooms) with a ready Windows build, and its independent partner is already in the solver pack
(OpenFOAM v2412: `fireFoam`, `buoyantPimpleFoam`). What may be called verified at first is narrow: heat balance,
temperature of the hot layer, door flow away from the neutral plane, and radiation between surfaces (1.8, 1.9).

### 1.2 Version and maintainers

- Last release: FDS 6.11.2 with Smokeview 6.11.3, 2026-11-17: https://github.com/firemodels/fds/releases/tag/FDS-6.11.2
- Before it: 6.11.1 (2026-07-10), 6.11.0 (2026-05-18), 6.10.1 (2025-04-04), 6.10.0 (2025-03-12), 6.9.1 (2024-04-09):
  https://api.github.com/repos/firemodels/fds/releases
- Last commit on `master`: 5a9752c64e, 2026-12-24: https://github.com/firemodels/fds/commits/master
- Maintainer: the US National Institute of Standards and Technology (NIST). Authors on the guides' title page:
  McGrattan, Hostikka, Floyd, McDermott, Vanella, Mueller, Paul:
  https://raw.githubusercontent.com/firemodels/fds/FDS-6.11.2/Manuals/Bibliography/commoncommands.tex
- "The US Nuclear Regulatory Commission has provided financial support for the verification and validation of FDS":
  https://raw.githubusercontent.com/firemodels/fds/FDS-6.11.2/Manuals/FDS_User_Guide/FDS_User_Guide.tex

### 1.3 Licence

**FDS and Smokeview: NIST public-domain statement.** Text (the same file, byte for byte, for both programs):
https://raw.githubusercontent.com/firemodels/fds/master/LICENSE.md and
https://raw.githubusercontent.com/firemodels/smv/master/LICENSE.md

- "You may use, copy and distribute copies of the software in any medium, provided that you keep intact this entire
  notice."
- "Modified works should carry a notice stating that you changed the software and should note the date and nature of any
  such change. Please explicitly acknowledge the National Institute of Standards and Technology as the source of the
  software."
- "The software developed by NIST employees is not subject to copyright protection within the United States." The
  project page adds: "this software is not subject to copyright protection and is in the public domain."
  (https://pages.nist.gov/fds-smv/)
- **Limit on use, word for word:** "This software is not intended to be used in any situation where a failure could
  cause risk of injury or damage to property." The guides add: "Users are warned that FDS is intended for use only by
  those competent in the fields of fluid dynamics, thermodynamics, heat transfer, combustion, and fire science, and is
  intended only to supplement the informed judgment of the qualified user."
  (https://raw.githubusercontent.com/firemodels/fds/FDS-6.11.2/Manuals/Bibliography/disclaimer.tex)
- No limit on commercial use and none on publishing benchmarks stands in this text.

**Parts inside the Windows binary**, from the build files (target `impi_intel_win`):
https://raw.githubusercontent.com/firemodels/fds/master/Build/makefile and
https://raw.githubusercontent.com/firemodels/fds/FDS-6.11.2/CMakeLists.txt

| Part | How it is included | Licence |
|---|---|---|
| Intel MPI runtime | separate files in `FDS6/bin/mpi` | "Intel Simplified Software License (Version October 2022)" (1) |
| Intel MKL (with BLACS) | linked into fds.exe | same licence for Intel's PyPI and conda packages (1); which text covers NIST's toolkit copy: NOT CONFIRMED |
| Intel OpenMP runtime | `libiomp5md.dll` | PyPI names "Intel End User License Agreement for Developer Tools" (2), conda-forge the licence (1) (3) |
| HYPRE 3.0.0 | linked in | "Apache License, Version 2.0" or "MIT license", "at your option" (4) |
| SUNDIALS 7.5.0 | linked in | BSD 3-Clause (5) |
| METIS, ParMETIS, SCOTCH, Triangle, TetGen, UMFPACK | not named in the build files | - |

- (1) https://scancode-licensedb.aboutcode.org/issl-2022.LICENSE : "You may use and redistribute the software, which is
  provided in binary form only, (the “Software”), without modification, provided the following conditions are met:
  Redistributions must reproduce the above copyright notice and these terms of use in the Software and in the
  documentation and/or other materials provided with the distribution." It also says "No reverse engineering,
  decompilation, or disassembly of the Software is permitted" and "THIS SOFTWARE IS NOT INTENDED FOR USE IN SYSTEMS OR
  APPLICATIONS WHERE FAILURE OF THE SOFTWARE MAY CAUSE PERSONAL INJURY OR DEATH". No limit on commercial use or on
  publishing benchmarks. Package names: https://pypi.org/pypi/impi-rt/json , https://pypi.org/pypi/mkl/json
- (2) https://pypi.org/pypi/intel-openmp/json
- (3) https://raw.githubusercontent.com/conda-forge/intel_repack-feedstock/main/README.md
- (4) https://raw.githubusercontent.com/hypre-space/hypre/v3.0.0/COPYRIGHT
- (5) https://raw.githubusercontent.com/LLNL/sundials/v7.5.0/LICENSE

**What follows: optional download only.** FDS's own code could stand inside a GPL-3.0 program. The Windows binary
carries Intel parts that are not free software, and Intel's terms must travel with every copy. In the list of files of
NIST's installer no name contains "licence", "license", "notice" or "third" (read from its zip directory). So this
program should not pass the files on: the user's PC fetches the installer from NIST's release page, and FDS runs as its
own process. The study must show NIST's notice, the acknowledgement and the limit on use.

### 1.4 Windows

- Official installer: `FDS-6.11.2_SMV-6.11.3_win.exe`, 183,939,072 bytes, 2026-11-17, sha256
  42f37820c61492c67a65c3e7938ade17989b00346963e66925e3e5efe7eabdd4:
  https://github.com/firemodels/fds/releases/download/FDS-6.11.2/FDS-6.11.2_SMV-6.11.3_win.exe
- "FDS is compiled for Windows using the Intel oneAPI Fortran compiler and MPI library" (User Guide, URL in 1.2). No own
  build is needed.
- conda-forge has no package (https://api.anaconda.org/package/conda-forge/fds: "could not be found").
- The installer asks for administrator rights ("you do need admin rights to perform the installation":
  https://github.com/firemodels/fds/wiki/Installing-and-Running-FDS-on-a-Windows-PC ). **But it is an ordinary zip
  archive with a small start program**: its zip directory was read with HTTP range requests (1,944 entries, only
  "stored" and "deflate"). A zip reader should therefore take out the needed files without administrator rights. The
  files were not unpacked: NOT CONFIRMED.
- Processor only. The User Guide's hardware section names no graphics card for the calculation.

### 1.5 Size on disk

From the installer's zip directory, sums are (my calc):

| What | Download | On disk |
|---|---|---|
| Whole installer | 183.9 MB | 378.7 MB |
| Program folder `FDS6/bin` | 93.7 MB | 260.8 MB |
| **Smallest useful set**: fds.exe (117.7 MB), start scripts, `libiomp5md.dll`, MPI runtime | **47.9 MB** | **131.9 MB** |

The set leaves out the OpenMP version (124.6 MB), Smokeview, the guides (92.2 MB) and the examples. Results come on top:
the User Guide warns that output "may consume more than 10 GB".

### 1.6 Running it without a window

- **Command** (from `FDS6/bin/fds_local.bat` in the installer): set `I_MPI_ROOT` to `<bin>\mpi`, add both folders to
  `PATH`, then `mpiexec -localonly -n <processes> fds case.fds`.
- "You cannot launch more MPI processes than the number of meshes in your job" and "The non-OpenMP version of fds is 20%
  faster than the OpenMP version of fds when run with one thread." (wiki page in 1.4). So a parallel run needs the room
  cut into several meshes.
- **Input**: one text file of Fortran namelists (`&MESH`, `&OBST`, `&SURF`, `&REAC`, `&DEVC` ...). The meshes are blocks
  of rectangular cells. It reads **no** gmsh, MED, CGNS, Exodus or VTK mesh. Solids are blocks (`OBST`) or triangulated
  surfaces (`GEOM`), and the User Guide heads the second "Creating Unstructured Geometry (Beta)".
- **Results**: comma-separated text (`CHID_devc.csv` for measuring points, `CHID_hrr.csv` for the heat balance) and
  binary slices. The Python package `fdsreader` 1.14.0 (2026-10-15, LGPL-3.0-only, wheel 153,390 bytes) reads the binary
  files: https://pypi.org/pypi/fdsreader/json . A first version needs only the text files.
- **Progress**: simulated time in `CHID.out`, "written out every 100 time-steps after the first 100 time-steps".
- **Stopping**: "To stop a calculation before its scheduled time, create a file in the same directory as the output
  files called CHID.stop." That also writes restart files. The guide calls the restart "a fragile construct".
- **Exit code: do not trust it.** The program ends every run, also a failed one, with a plain Fortran `STOP` without a
  number (https://raw.githubusercontent.com/firemodels/fds/FDS-6.11.2/Source/main.f90 , routine `END_FDS`). Read the
  last line instead: "FDS completed successfully", "Numerical Instability - FDS stopped", "FDS stopped by user", "FDS
  was improperly set-up - FDS stopped" and others. That the exit code is then 0 was not tried: NOT CONFIRMED.

### 1.7 What it would add here

**A new study type, "Fire and smoke in rooms".** Nothing in the program does this today. Flow is steady (OpenFOAM
`simpleFoam` + SU2), gas flow is OpenFOAM `rhoCentralFoam` + SU2, electronics cooling is OpenFOAM
`chtMultiRegionSimpleFoam` + Elmer (solverstudio/modules/electronics/cht.py), and combustion is Cantera + NASA CEA
without any flow. It would also be the first study here with gas radiation, and the first with a turbulent gas flow that
changes in time.

### 1.8 The second solver for every output

The pack's OpenFOAM v2412 already holds `fireFoam.exe`, `buoyantPimpleFoam.exe`, `buoyantSimpleFoam.exe` and the models
they need: `eddyDissipationModel`, `fvDOM`, `greyMeanAbsorptionEmission`, `kEqn`, `WALE`, `thermalBaffle1D`,
`externalWallHeatFluxTemperature` (names searched in the installed libraries). It is a finite-volume code of other
authors, so the two are independent.

| Output | Second source | What may be shown |
|---|---|---|
| Heat balance (heat released = outflow + losses) | exact; both codes | verified, checked in every run |
| Hot-layer temperature | `fireFoam`, or `buoyantPimpleFoam` with the fire as a heat source; measured room (F4) | verified |
| Door velocity, height of the neutral plane | the same | verified, but not within 0.3 m of the neutral plane (F4) |
| Radiation from given hot surfaces | exact view factors; OpenFOAM `fvDOM` (F2) | verified |
| Plume above the flame: velocity | `fireFoam`; McCaffrey (F3) | verified where D*/dx is 5 or more |
| Plume above the flame: temperature | the same | only when OpenFOAM meets the limit; its published run does not (F3) |
| Lower-layer temperature, layer height | - | not verified: NIST's own run is up to 2.0 times off (F4) |
| Heat flux from flames, CO, smoke density, visibility | - | "estimate" only, or refused |

The last line rests on NIST's own scatter against tests (Validation Guide, Table 16.1, column sigma_M:
https://github.com/firemodels/fds/releases/download/FDS-6.11.2/FDS_Validation_Guide.pdf ): target heat flux 0.51,
surface heat flux 0.54, CO 0.66, smoke obscuration 0.70. For comparison: hot-layer temperature with natural ventilation
0.11, velocity 0.25, O2 0.17, CO2 0.15, plume temperature 0.42.

A cheap third check for rooms is NIST's zone model **CFAST** 7.7.7 (2026-05-28, installer 44,584,960 bytes, same licence
file as FDS): https://github.com/firemodels/cfast/releases/tag/CFAST-7.7.7 . It runs as `cfast project -k` ("no
interactive keyboard access") and writes `project_compartments.csv` and `project_vents.csv`
(https://github.com/firemodels/cfast/releases/download/CFAST-7.7.7/CFAST_Users_Guide.pdf , appendix D). It is another
method from the same institute: supporting evidence, not the second solver.

### 1.9 Benchmarks

NIST's own verification cases are a good source: each has an input file, an exact answer and a tolerance in
https://raw.githubusercontent.com/firemodels/fds/FDS-6.11.2/Utilities/Python/FDS_verification_dataplot_inputs.csv

#### F1 Heated tunnel flow (exact; both codes)

Source: Verification Guide, "1-D Flow in a Tunnel", case `tunnel_const_gamma`:
https://raw.githubusercontent.com/firemodels/fds/FDS-6.11.2/Manuals/FDS_Verification_Guide/FDS_Verification_Guide.tex
and https://raw.githubusercontent.com/firemodels/fds/FDS-6.11.2/Verification/Fires/tunnel_const_gamma.fds

- Geometry and mesh: tube 100 mm long, 1 mm wide, 4 mm tall; 100 x 1 x 4 cells of 1 mm.
- Gas: density 1.200 kg/m3, 293.15 K, 101,325 Pa, molar mass 28.85 kg/kmol, ratio of specific heats 1.4, cp 1008.7
  J/kg/K. No friction, gravity, radiation, conduction or viscosity; insulated walls.
- Load: inflow 1 m/s; heat source 2.5133e8 W/m3 in the one column of cells from x = 40 to 41 mm.
- Exact answer behind the source: the velocity rises by (gamma-1)/(gamma p) q dx = **0.7087 m/s**, density **0.7023
  kg/m3**, temperature **500.61 K**. I get 0.7087, 0.7023 and 500.62 (my calc).
- **Limit: 1 % on each value.** Reason: NIST's own tolerance for this case is 0.01, and the given density, pressure,
  temperature and molar mass agree with each other only to 0.05 % (p M/(rho R) = 292.99 K, my calc).
- **Do not judge the pressure drop here.** The guide's 0.7779 Pa belongs to the discrete equations with a one-cell
  source. The exact drop of the same equations is rho u times the velocity rise = 0.8504 Pa (my calc), 9 % more.

#### F2 Radiation in a box (exact; FDS and OpenFOAM `fvDOM`)

Source: Verification Guide, "Radiation inside a Box", case `radiation_box` (guide URL in F1; input
https://raw.githubusercontent.com/firemodels/fds/FDS-6.11.2/Verification/Radiation/radiation_box__20__100.fds ).

- Geometry: cube of 1 m. The wall x = 0 is black and hot, the five other walls are black and at 0 K. Gas transparent.
- Input file: hot wall 91.2717 deg C, so that sigma T^4 = 1.000 kW/m2 (my calc); other walls at -272.15 deg C (1 K).
- Quantity: configuration factor (heat flux divided by sigma T^4) on the diagonal of the opposite wall.

| y = z (m) | 0.025 | 0.075 | 0.125 | 0.175 | 0.225 | 0.275 | 0.325 | 0.375 | 0.425 | 0.475 |
|---|---|---|---|---|---|---|---|---|---|---|
| Exact | 0.1457 | 0.1603 | 0.1748 | 0.1888 | 0.2018 | 0.2135 | 0.2233 | 0.2311 | 0.2364 | 0.2391 |

- I get the same ten values to four digits from the corner formula of a rectangle seen by a parallel element (my calc).
- Mesh: 100 x 100 x 100 cells, and the number of angles raised until the result stands still. With 20 cells per side a
  "residual error of approximately 10%" stays "even when using a large number of radiation angles"; with 100 cells it is
  "less than 1%".
- **Limit: 2 % on the mean of the ten values, 3 % on each.** Reason: NIST's own tolerance for this case is 0.02; the 3 %
  adds the 1 % that the guide names as the mesh error.
- Trap: for its sister case `plate_view_factor` the guide prints 81.8 kW/m2 (square plate) and 74.1 (disk) for a black
  plate at 1000 deg C, 2 m wide, 1 m away. The formulas give 82.55 and 74.49 (my calc; the square was also integrated
  numerically). Use the formulas, not the printed numbers.

#### F3 McCaffrey's fire plume (measured; both codes)

Sources: B. J. McCaffrey, "Purely Buoyant Diffusion Flames: Some Experimental Results", NBSIR 79-1910, 1979:
https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir79-1910.pdf ; input for this case:
https://raw.githubusercontent.com/firemodels/fds/FDS-6.11.2/Validation/McCaffrey_Plume/FDS_Input_Files/McCaffrey_57_kW_5.fds

- Burner: 0.30 x 0.30 m, porous, natural gas, 57.5 kW (639 kW/m2), standing free in still air at 20 deg C.
- Model inputs: fuel C1.2143 H4.4286, heat of combustion 45,000 kJ/kg, radiated part 0.27, burner surface 534 deg C.
- Room of the calculation: 3 x 3 m wide, from 0.3 m below to 3 m above the burner, all six sides open; 27 meshes of
  17 x 17 x 18 = 140,454 cells of 59 mm; 30 s, mean values from 10 s on.
- Measured law on the centre line (page 8 of the report; z in m, Q in kW, V in m/s, C = 0.9):
  V / Q^(1/5) = k x^n and 2 g dT/T0 = (k/C)^2 x^(2n-1), with x = z/Q^(2/5). Above x = 0.2 (plume): k = 1.1, n = -1/3.

| x = z/Q^(2/5) | Height z | Measured law: velocity | Measured law: temperature rise |
|---|---|---|---|
| 0.25 | 1.26 m | 3.93 m/s | 225 K |
| 0.30 | 1.52 m | 3.70 m/s | 166 K |
| 0.40 | 2.02 m | 3.36 m/s | 103 K |

(values: my calc with T0 = 293.15 K)

- **Limits, for each of the three heights: velocity 16 %, temperature rise 25 %.** Reasons:
  - Velocity: two standard deviations of the measurement, 2 x 0.08 (Validation Guide, Table 4.1).
  - Temperature: two standard deviations (2 x 0.07) combined with the spread between authors (constant 9.5 of George
    against 8.0 here, 19 %; the report's Table 2): sqrt(14^2 + 19^2) = 24 %, rounded to 25 % (my calc).
- **What is already published for this case** (ratio to the measured law, mean over the plume zone, my calc):

| Calculation | Cells across D* | Velocity | Temperature rise |
|---|---|---|---|
| FDS 6.11.1, `57_kW_5` (this mesh) | 5 | 1.12 | 1.01 |
| FDS 6.11.1, `57_kW_11` | 11 | 1.14 | 1.05 |
| FDS 6.11.1, `57_kW_21` | 21 | 1.06 | 0.97 |
| FDS 6.11.1, `57_kW_45` | 45 | 1.13 | 1.20 |
| FDS 6.11.1, `14_kW_5` (too coarse) | 3 | **1.37** | **1.29** |
| OpenFOAM FireFOAM (FM Global, 2017) | 25 | 0.98 | **1.33** |

  Data: NIST's results, https://github.com/firemodels/out/tree/master/McCaffrey_Plume (velocity as the measuring probe
  reads it; the files name the development state FDS-6.11.1-165-gf70429e); FM Global's,
  https://github.com/MaCFP/macfp-db (folder Gaseous_Pool_Fires/McCaffrey_Flames).
- **What this means.** At the three heights that are judged, FDS meets both limits on this mesh (velocity 1.15, 1.11,
  1.11; temperature 1.02, 1.00, 1.01) and on `57_kW_21`. `57_kW_11` misses the velocity limit at x = 0.25 by 1 % (1.17),
  and `57_kW_45` fails the temperature limit there (1.28). OpenFOAM meets the velocity limit, but its published run
  fails the temperature limit. So the plume temperature stays "not verified" until somebody finds the reason. Finer
  meshes do not bring FDS steadily closer: demand two meshes and show their difference, never call one of them
  "converged".

#### F4 Steckler's room with a door (measured, four repeats; both codes)

Sources: Steckler, Quintiere, Rinkinen, NBSIR 82-2520, 1982:
https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir82-2520.pdf ; profiles of tests 14, 18, 710 and 810 as files:
https://raw.githubusercontent.com/firemodels/exp/master/Steckler_Compartment/Steckler_Test_14.csv ; input:
https://raw.githubusercontent.com/firemodels/fds/FDS-6.11.2/Validation/Steckler_Compartment/FDS_Input_Files/Steckler_014.fds

- Room: 2.8 x 2.8 m, 2.13 m high (the report prints 2.18; the Validation Guide: "This is a misprint. The compartment was
  2.13 m high."). Door 0.74 x 1.83 m in the middle of one wall, wall 0.10 m thick.
- Fire: methane burner of 0.30 m diameter, flush in the middle of the floor, 62.9 kW, steady; no soot.
- Walls: ceramic fibre board, 13 mm; for the model 200 kg/m3, 0.1 W/m/K, 1 kJ/kg/K. Outside air 28 deg C (test 14).
- Mesh: 50 mm cells, 72 x 56 x 44 = 177,408, with 0.7 m of open space behind the door; 1800 s of real time, shortened
  ten times by the input file; mean values over the last 100 s. D* = 0.32 m, so 6.3 cells across D* (my calc).
- Measured values, mean of the four tests (my calc from the files):

| Height (m) | 0.06 | 0.29 | 0.52 | 0.74 | 0.86 | 0.97 | 1.09 | 1.20 | 1.31 | 1.43 | 1.54 | 1.66 | 1.77 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Door velocity (m/s) | -0.83 | -0.78 | -0.73 | -0.59 | -0.47 | -0.23 | 0.42 | 0.76 | 0.94 | 1.18 | 1.40 | 1.64 | 2.21 |
| Room, rise (K) | 14.8 | 15.2 | 20.4 | 27.6 | 36.6 | 60.0 | 89.4 | 97.9 | 99.5 | 99.9 | 99.9 | 100.1 | 100.4 |

- Report values for the four tests: inflow 0.563, 0.560, 0.624, 0.605 kg/s; neutral plane at 0.562, 0.561, 0.556, 0.557
  of the door height; temperature rise of the hot layer 100, 99, 97, 103 K (Table A-1, page 24).
- **Limits:**
  - Hot layer, rise at 1.43 to 1.77 m: 14 %. Reason: 2 x 0.07 (Validation Guide, Table 4.1); the four tests agree to 3
    %.
  - Door velocity at every height where the measured value is above 0.4 m/s: 16 %. Reason: 2 x 0.08, as in F3; the
    report itself says "the maximum possible error" of the velocity "is 10 percent".
  - Neutral plane: 0.56 +- 0.06 of the door height. Reason: one probe spacing, 0.114 m / 1.83 m.
  - Height of the layer: not judged. The report's own values scatter from 0.91 to 1.03 m, each with +-0.17 to 0.23 m.
- **What NIST's own run gives** (state FDS-6.11.1-77-gc444053,
  https://github.com/firemodels/out/tree/master/Steckler_Compartment , compared after the limits were fixed; mean of the
  four tests, my calc):
  - Hot layer: 1.04 to 1.05 of the measured rise. **Pass.**
  - Neutral plane: 0.535 of the door height (mean) against 0.553 from the same probes. **Pass.**
  - Door velocity: 11 of 15 heights pass (0.89 to 1.14). **Four fail**: 0.86 m (1.18), 1.09 m (1.67), 1.20 m (1.28) and
    1.31 m (1.19). All four lie within 0.30 m of the neutral plane.
  - Lower part of the room, 0.17 to 0.97 m: 1.33 to 1.99 times the measured rise. The study must not call it verified.

#### Heat balance (exact; a standing check in every run, not a fifth benchmark)

NIST's case `energy_budget_adiabatic_walls` (folder Verification/Energy_Budget of
https://github.com/firemodels/fds/tree/FDS-6.11.2 ): room 10 x 10 x 5 m, 40 x 40 x 20 cells of 0.25 m; openings 2 x 2 m
at the foot of the wall x = 10 m and 1 x 1 m in the ceiling; propane fire 2 x 2 m with 300 kW/m2 = 1200 kW; insulated
walls, no radiation. From 250 to 300 s the heat carried out must equal 1200 kW. **Limit: 20 kW (1.7 %) on the mean.**
Reason: NIST's own tolerance for this case (table of F1).

A hand formula for the hot layer exists, but it is only a plausibility check: NBSIR 83-2712, equation 16, dT = 6.85 (Q^2
/ (A0 sqrt(H0) hk A))^(1/3) (https://nvlpubs.nist.gov/nistpubs/Legacy/IR/nbsir83-2712.pdf ). For this room it gives 133
K where 100 K was measured, and 1.17 to 1.48 times the measured value over seven of Steckler's tests (my calc, floor
included, hk = 0.1/0.013 W/m2/K).

### 1.10 The smallest useful first version

- **Inputs**: rooms, doors and windows as boxes; wall material and thickness from the material library; the fire as a
  place, an area and a heat-release curve; fuel (methane or propane first) and radiated part; outside temperature;
  measuring points; two cell sizes.
- **Outputs**: temperature of the hot layer over time, door velocity and flow, neutral plane, heat balance, a slice of
  temperature and velocity. The lower layer only as "not verified".
- **Must be refused**: rooms without an opening, fans and ducts, sprinklers, spreading or burning solids, fires that run
  out of air (the User Guide: the yields "are for well-ventilated, post-flame conditions"), fewer than 5 cells across
  D*, round or sloping parts, any statement on escape or safety of people.
- **D*** = (Q / (rho cp T sqrt(g)))^(2/5) (User Guide). The guide gives no safe minimum for D*/dx: "Taking any of these
  values as an “acceptable” minimum is inappropriate." The 5 above comes from F3: 5 cells pass, 3 cells fail.
- **Parts of the work**: (1) download, take out the files, licence notice; (2) writer of the `.fds` file with the room
  cut into one mesh per process; (3) run, progress, stop file, last-line check; (4) reader of the two csv files; (5) the
  OpenFOAM case on the same boxes; (6) F1 to F4 as tests; (7) window, guide, notices. The box grid and the OpenFOAM mesh
  writer of the electronics study (solverstudio/modules/electronics/grid.py, foam_mesh.py) can be reused for (5).
- **Time of the tests** (my calc, from published costs; other computers, so only the order of size):

| Test | FDS | OpenFOAM, one process |
|---|---|---|
| F1 | seconds | seconds |
| F2 | NOT CONFIRMED (1 million cells, many angles) | NOT CONFIRMED |
| F3, 140,454 cells, 30 s | 1.7 core-hours | 4 to 80 hours |
| F4, 50 mm, 180 s | 15 core-hours | 32 hours or more |
| F4, 100 mm, 180 s | 1 core-hour | 2 to 44 hours |

  FDS: 0.0060 core-seconds per cell and simulated second at 14.3 mm cells (NIST's MaCFP report), scaled with 1/cell
  size. OpenFOAM: lower value from Lund University's one-core runs of a Steckler room (72,000 cells: 52,162 s for 300 s,
  https://lup.lub.lu.se/search/files/109704636/Brandforsk_rapport_309_131_FireFOAM_new.pdf , Table 2), upper value from
  FM Global's cost with radiation (0.1772 to 0.3190).
- **Memory**: "at least 2 to 4 GB RAM per core" (User Guide). The need of F1 to F4 is NOT CONFIRMED.

### 1.11 Risks, traps, not confirmed

- **The second solver is the slow part.** The pack's OpenFOAM runs as one process (docs/research_no_wsl_flow.md). F3 and
  F4 are night runs for it. docs/research_tools_frameworks.md, 4.3, names a package of Microsoft MPI that might allow
  several processes (not tried). A cheaper partner is `buoyantPimpleFoam` with the fire as a heat source and a fixed
  radiated part; it can check the hot layer and the door, not the flame.
- **OpenFOAM's walls.** "There is no wall heat conduction model in fireFoam except the 1D thermal baffle model" (Lund
  report, 2017). F4 is nearly steady, so a steady wall resistance is allowed there. A growing fire needs
  `chtMultiRegionFoam`.
- "FireFOAM has not been validated for a large set of real fires, which is the case for FDS." (Lund report)
- **CAD imports**: 250,000 blocks made from CAD filled 1 TB of memory through needless pressure zones:
  https://github.com/firemodels/fds/issues/14528 . Close all hollow spaces before writing blocks.
- **Pressure solver**: "Case running without a problem with default pressure solver crashes with ULMAT and UGLMAT
  solvers": https://github.com/firemodels/fds/issues/15112 . Keep the default. The PARDISO variant is for "meshes of at
  most 150,000 cells" (User Guide).
- **Paths**: "do not leave blank spaces within any directory or file names" (wiki page in 1.4). Run in a short folder
  without blanks, and not in a synchronised folder.
- **Two Intel MPI versions** would then be on the PC (the pack has its own for FEniCSx). Give FDS its own `PATH` and
  `I_MPI_ROOT`, so that neither loads the other's `impi.dll`.
- **Network**: "we cannot support running FDS across Windows networks because of new network security features."
  (https://github.com/firemodels/fds/issues/16692 ). One PC only; never run the firewall script of the installer.
- NOT CONFIRMED: unpacking without the installer; exit code; which Intel text covers the linked MKL; how `fireFoam`
  v2412 takes a prescribed radiated part (no matching model name was found in its library); run times and memory on
  Windows.

---

## 2. code_saturne

### 2.1 Verdict

**Do not take.** The licence would even allow it inside this program, but its Windows builds ended in 2019 and were
never replaced. It would also add little: steady flow, heat and turbulence are what OpenFOAM and SU2 solve here already.
**Best alternative: keep the pair OpenFOAM v2412 + SU2**, and use the benchmarks of 2.9 for that pair.

### 2.2 Version and maintainers

- Last release: 9.2.0, 2026-07-06. Before it: 9.0.2 (2026-01-30), 9.1.0 (2025-12-30), 8.2.2 and 7.0.7 (2025-06-28):
  https://github.com/code-saturne/code_saturne/releases.atom
- Last commit on `master`: 8367ce34a3, 2026-12-24: https://github.com/code-saturne/code_saturne/commits/master
- Maintainer: the French electricity company EDF. "Developed at EDF R&D since 1997":
  https://raw.githubusercontent.com/code-saturne/code_saturne/master/README.md

### 2.3 Licence

- GNU GPL, version 2 or later: "code_saturne is distributed under the GNU General Public Licence, v2, or (at your
  option) any later version." (README in 2.2; full text:
  https://raw.githubusercontent.com/code-saturne/code_saturne/master/COPYING )
- No limit on commercial use and none on publishing benchmarks: "The act of running the Program is not restricted"
  (section 0 of the text).
- Parts of a Windows binary: none to list, because there is no such binary. An own build could use HDF5, CGNS, MED,
  PT-Scotch, METIS, ParMETIS, MEDCoupling, PETSc, HYPRE and AmgX, all optional:
  https://raw.githubusercontent.com/code-saturne/code_saturne/master/INSTALL.md . The same page warns that "the ParMETIS
  license is quite restrictive, so PT-Scotch may be preferred".
- **What follows:** by its licence it may ship inside a GPL-3.0 program. In practice there is nothing to ship.

### 2.4 Windows

- **No official, conda-forge or PyPI package.** "code_saturne runs on all Linux distributions and UNIX platforms tested
  so far." (README). conda-forge answers "could not be found": https://api.anaconda.org/package/conda-forge/code-saturne
- The project's developer in its own forum:
  - 2022-03-03: "the Windows builds are not provided anymore (since v6.0/2019)"; they used Cygwin / MinGW, "but the HDF5
    library (required for MED en CGNS mesh libraries) became unsupported on that platform". "Building on modern Windows
    WSL works fine." https://code-saturne.org/forum/t/help-needed-for-windows-build/1314
  - 2019-11-05: "To do a full, native Windows build, a full revamp of the build system would probably be necessary, and
    I have no sign of anybody working on that." https://code-saturne.org/forum/t/compiling-version-6-0-for-windows/1804
  - 2021-08-17: "We do not provide up-to-date native builds":
    https://code-saturne.org/forum/t/can-code-saturne-work-on-windows/2080
- An own build needs compilers for C11, C++17 and Fortran 2008 and Unix build tools (INSTALL.md; it contains none of the
  words Windows, WSL, MinGW, Cygwin). I found nobody who has built version 7 or later natively.
- Linux: Ubuntu 22.04 and Debian 12 carry the old 6.0.2; the Arch user repository and FreeBSD carry 9.2.0:
  https://repology.org/api/v1/project/code-saturne
- Processor; "Parts of the computations can also be accelerated on GPUs" (README).

### 2.5 Size on disk

- Ubuntu 22.04, program package 6.0.2: 3.6 MB to download, 10.0 MB on disk, **without** its libraries (MPI, HDF5, CGNS,
  MED, PT-Scotch): https://packages.ubuntu.com/jammy/code-saturne-bin
- For Windows: NOT CONFIRMED, because no build exists.

### 2.6 Running it without a window

Read in the user guide of version 9.2.0
(https://raw.githubusercontent.com/code-saturne/code_saturne/v9.2.0/docs/doxygen/user_guide/running_a_computation.md ):

- **Command**: `code_saturne run` in a case folder with `DATA` (input `setup.xml`), `SRC` (own source files) and
  `RESU/<run-id>` (results).
- **A compiler may be needed on the user's PC**: files in `SRC` are compiled before each run, and formulas typed into
  its window become C++ code
  (https://raw.githubusercontent.com/code-saturne/code_saturne/v9.2.0/python/code_saturne/base/cs_meg_to_c.py ).
- **Meshes**: "CGNS, MED, GMSH, I-Deas, GAMBIT, or Simail formats". **Results**: "EnSight, CGNS and MED formats"
  (README), and `residuals.csv`.
- **Progress**: `run_solver.log` and `residuals.csv`.
- **Stopping**: a file `control_file` in the run folder with a smaller `max_time_step`. Then "code_saturne will stop
  properly at the end of the current time step (the results and checkpoint/restart files will be written correctly)."
- **Exit code**: the command returns the code of the step that failed, and a file `error` then lies in the run folder
  (read in `cs_case.py` and `cs_run.py`, same folder as `cs_meg_to_c.py`; not tried).

### 2.7 What it would add here

**Little.** Its main field is taken twice already: flow by OpenFOAM `simpleFoam` + SU2, heat between air and solids by
OpenFOAM `chtMultiRegionSimpleFoam` + Elmer, gas flow by OpenFOAM `rhoCentralFoam` + SU2. For item F7 of the plan the
second solvers are chosen too (docs/research_general_flow.md, table "In short"). As a third voice it would stand close
to OpenFOAM, because it too is "based on co-located Finite Volume (FV)" (README): an error of the method could stay
hidden (my judgement).

### 2.8 The second solver for every output

| Output | Second source |
|---|---|
| Velocity, pressure drop, forces | OpenFOAM `simpleFoam` and SU2, both here; C1, C2 |
| Temperature, heat flow | OpenFOAM `chtMultiRegionSimpleFoam` and Elmer, both here; C3 |
| Combustion, coal, atmosphere, electric arcs (its special modules) | none here: would have to be refused |

### 2.9 Benchmarks

C1 is worth having for the present pair OpenFOAM + SU2, without code_saturne. C2 and C3 are in the program already; C2
could be extended to SU2.

#### C1 Steady flow round a cylinder, DFG 2D-1, Re 20 (reference computed with a spectral method)

Sources: definition and reference values:
https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html ; the
original comparison (Schäfer and Turek, 1996, Table 3):
https://www2.karlin.mff.cuni.cz/~hron/NMMO403/dfg_benchmark_results.pdf

- The case is listed in docs/research_benchmarks.md, 8.1. No test uses it yet (names searched in tests/).
- Geometry: channel 2.2 m long, 0.41 m high; cylinder of radius 0.05 m with its centre at (0.2, 0.2) m.
- Fluid: density 1 kg/m3, kinematic viscosity 0.001 m2/s.
- Inflow at x = 0: u = 4 U y (0.41 - y) / 0.41^2 with U = 0.3 m/s (mean 0.2 m/s). No slip on both walls and the
  cylinder. Free outflow ("do-nothing").
- Drag and lift coefficient: 2 F / (density x mean velocity^2 x 0.1 m), F per metre of depth.
- Mesh: 60,000 unknowns are enough: the second-order finite-volume code 9a of the 1996 paper then gives 5.5786, 0.0106
  and 0.1173.

| Quantity | Reference | Interval in the 1996 paper | **Limit** |
|---|---|---|---|
| Drag coefficient | 5.57953523384 | 5.5700 to 5.5900 | **1 %** |
| Lift coefficient | 0.010618948146 | 0.0104 to 0.0110 | **3 %** |
| Pressure at (0.15, 0.2) minus (0.25, 0.2) | 0.11752016697 Pa | 0.1172 to 0.1176 | **1 %** |

- **Reason for the limits:** half the width of the paper's intervals is 0.2 %, 2.8 % and 0.2 % (my calc). Drag and
  pressure get some room for the mesh; for the lift the interval itself is the limit. Code 9a met all three with 60,000
  unknowns.

#### C2 Backward-facing step of Driver and Seegmiller, Re 36,000 (measured; turbulent)

**Already in the program for OpenFOAM alone**: tests/bench_flow_turbulent.py, case `step`, with wall laws and a limit of
10 % of the measured length for the SST model. That limit stands; this file does not touch it. New here are the data for
a second solver that resolves the walls.

Source: NASA's Turbulence Modeling Resource, https://tmbwg.github.io/turbmodels/backstep_val.html ; experiment: AIAA
Journal 23 (1985) 163-171. Grids:
https://www.nasa.gov/wp-content/uploads/2026/02/backstep-grids.zip

- Geometry in step heights H (read from the coarsest grid file and the figure): inflow at x = -130, step at x = 0,
  outflow at x = 50; floor at y = 1 before and y = 0 behind the step; upper wall at y = 9. The walls begin at x = -110;
  before that: symmetry.
- Flow: Mach 0.128, Reynolds number 36,000 with H, reference temperature 537 R (298.3 K), insulated walls; the outlet
  pressure is set so that Mach 0.128 is reached at x = -4 H. The boundary layer before the step is about 1.5 H thick.
- Turbulence of the incoming flow in NASA's runs: "freestream turbulence intensity=0.061% and freestream turbulent
  viscosity (relative to laminar)=0.009". The program's own flow studies use 5 % (flowstudio/case.py, line 236;
  solverstudio/modules/cfd/su2.py, line 480), so this run needs its own value.
- Mesh: five nested grids of quadrilaterals with 4,992, 19,968, 79,872, 319,488 and 1,277,952 cells (my calc). NASA's
  values come from the second-finest.
- Measured: the flow meets the floor again (reattachment) at **x/H = 6.26 +- 0.10**. NASA's two codes with the SST
  model: **near 6.50** (https://tmbwg.github.io/turbmodels/backstep_val_sst.html ).
- **Limit for a run with resolved walls on one of the three finest grids: 6.50 +- 5 % (6.18 to 6.83) with the SST
  model.** Reason: the program's own band between two flow solvers is 5 % (solverstudio/modules/cfd/crosscheck.py, line
  21), and NASA calls its values "representative, but not "truth"".
- Trap: on its fine grid NASA's model "does not converge readily to a steady-state result"; run in time it becomes
  "reasonably steady (quasi-steady)". So a steady solver may keep swinging: judge the mean, and show the swing.
- The measured value is 4 % lower than the model's. That is an error of the turbulence model, not of the solver. The
  study must print it, and must not call the result "agrees with the experiment".

#### C3 Heated square cavity (de Vahl Davis)

Already in the program: tests/bench_electronics_thermal.py, case E7 (Rayleigh number 1e3 to 1e6, OpenFOAM and Elmer).
code_saturne has a tutorial for the same shape:
https://github.com/code-saturne/saturne-tutorials/tree/master/07_Heated_Square_Cavity

### 2.10 The smallest useful first version

None is proposed. If a Windows build ever appears: steady laminar and k-omega SST flow on a gmsh mesh; one writer for
`setup.xml`, one reader for EnSight files, `control_file` for stopping. Refuse formulas and own source files (they need
a compiler) and all special modules. Run time and memory of C1 to C3: NOT CONFIRMED.

### 2.11 Risks, traps, not confirmed

- The build system is the obstacle, not the solver (forum quotes in 2.4). Without MED and CGNS the HDF5 problem would go
  away, because the gmsh reader needs neither library. That this is enough for Windows is NOT CONFIRMED.
- Its issue tracker says nothing on the subject: one hit for "windows" (number 49, 2019, about fonts), none for "wsl":
  https://github.com/code-saturne/code_saturne/issues
- WSL would work, but this program wants to run without it (docs/research_no_wsl.md).

---

## 3. PyFR

### 3.1 Verdict

**Take later**, as an optional download, once a study for unsteady laminar flow stands on the solvers that the pack
already holds. It is the only one of these tools that could use a graphics card on Windows for flow that changes in time
and is resolved without a turbulence model. Three things speak against doing it now: version 3.1 cannot start on Windows
as published (one import, 3.4); it has no turbulence model for steady flow, so it cannot check the present flow study;
and in 3-D no second solver would be fast enough here. **Until then:** OpenFOAM `pimpleFoam` with SU2 or FEniCSx for
unsteady 2-D flow.

### 3.2 Version and maintainers

- Last release: 3.1, 2026-03-13: https://pypi.org/pypi/pyfr/json . Before it: 3.0 (2026-02-05), 2.1 (2024-11-01), 2.0.3
  (2024-07-03).
- Last commit on `develop`: e1642fbb23, 2026-12-23: https://github.com/PyFR/PyFR/commits/develop
- Maintainer: "PyFR development team" (https://raw.githubusercontent.com/PyFR/PyFR/develop/pyproject.toml ); the
  copyright is held by Imperial College London (3.3).

### 3.3 Licence

**PyFR: BSD 3-Clause**, "Copyright (c) 2012–2026 Imperial College London":
https://raw.githubusercontent.com/PyFR/PyFR/develop/LICENSE . No limit on commercial use or on publishing benchmarks.
The example cases (https://github.com/PyFR/PyFR-Test-Cases ) carry **no** licence file: write own input files, do not
copy them.

| Part that a Windows installation carries | Licence (field on its PyPI page) |
|---|---|
| GiMMiK 4.0, mpi4py 4.1.2, h5py 3.16.0, MarkupSafe 3.0.4 | BSD-3-Clause |
| Mako 1.4.3, pytools 2026.1.1, platformdirs 4.16.0, rtree 1.4.1 | MIT |
| siphash24 1.9; typing-extensions 4.16.0 | "Apache-2.0 OR LGPL-2.1-or-later"; PSF-2.0 |
| Intel MPI runtime (already in the solver pack) | Intel Simplified Software License (quoted in 1.3) |
| NVIDIA `nvrtc` and `cublasLt`: only for the CUDA backend | "LicenseRef-NVIDIA-Proprietary" |
| METIS, SCOTCH or KaHIP: only for several cards or processes | not needed |

NVIDIA's terms (https://docs.nvidia.com/cuda/eula/index.html ), word for word:

- The libraries may be passed on only "as incorporated in object code format into a software application", and "The
  distributable portions of the SDK shall only be accessed by your application."
- "You may not use the SDK in any manner that would cause it to become subject to an open source software license."
- "Subject to the other terms of this Agreement, you may use the SDK to develop and test applications released under
  Open Source Initiative (OSI) approved open source software licenses."
- I found no clause on publishing benchmarks in it.

**What follows:** PyFR and its Python helpers may ship inside a GPL-3.0 program. The NVIDIA libraries may not: the study
uses the OpenCL backend, which needs neither of them (3.4), or the user fetches them from PyPI under NVIDIA's terms.
Whether the program may start that second download is for the owner to decide. By the house rule PyFR is an **optional
download** in both cases.

### 3.4 Windows

- **Package**: `pyfr-3.1-py3-none-any.whl`, 668,166 bytes, 2026-03-13, Python 3.11 or newer, the same file for every
  system:
  https://files.pythonhosted.org/packages/f5/36/9f444e41572bee7270ceb66a3d2203a59329d3480fecd7b0217a1aed58c3/pyfr-3.1-py3-none-any.whl
  conda-forge has none.
- **The manual describes only macOS and Ubuntu** ("This has been tested on Ubuntu 22.04."); the word Windows does not
  occur in it: https://raw.githubusercontent.com/PyFR/PyFR/v3.1/doc/src/installation.rst
- **It cannot start on Windows as published** (read in the package, not tried): `pyfr/writers/native.py`, line 3, says
  `import fcntl`, and Python has this module for "Unix, not WASI" only (https://docs.python.org/3/library/fcntl.html ).
  The module is used once, in line 130, for the Lustre file system of Linux clusters. `pyfr/__main__.py` imports this
  file at every start. The newest `develop` still has the line. Version 2.1 does not (`pyfr-2.1-py3-none-any.whl`,
  626,931 bytes).
- **The cure is one moved line**, which the licence allows. Better: offer it to the project, which has taken
  "Improvements for Windows Platforms" before (merged 2017-07-17): https://github.com/PyFR/PyFR/pull/128
- A text search of the package found no other Unix-only call on the path of one process with OpenCL or CUDA. The program
  even has a Windows branch for library names (`pyfr/ctypesutil.py`). Only a real start will prove it: NOT CONFIRMED.
- **It has been done**: version 1.6.0 ran on Windows 10 with CUDA 8 and a GTX 1060 (30 June 2017), after one change in
  the source and with a copy of the CUDA library under the name that PyFR looks for:
  https://pyfr.discourse.group/t/how-i-installed-pyfr-1-6-0-with-cuda-backend-and-dependancies-on-windows-10/167

| Backend | What it needs on Windows | Judgement |
|---|---|---|
| **OpenCL** | `OpenCL.dll`, version 2.1 or newer; CLBlast and TinyTC are optional | **start here** |
| CUDA | `cuda.dll`, `nvrtc.dll`, `cublasLt.dll` by exactly these names | possible, 433 MB more |
| OpenMP (processor) | GCC 12 or newer and libxsmm on the user's PC | no |
| HIP; Metal | AMD's ROCm 6.4.1 or newer; Apple | not looked at; no |

- NVIDIA's driver brings OpenCL 3.0: "available on R465 and later drivers. This is supported on x86/x86_64 Linux and
  Windows" (https://developer.nvidia.com/opencl ).
- The CUDA files on PyPI are called `cublasLt64_13.dll` and `nvrtc64_130_0.dll`, so the variables
  `PYFR_CUBLASLT_LIBRARY_PATH` and `PYFR_NVRTC_LIBRARY_PATH` must name them. `PYFR_CUDA_LIBRARY_PATH` does the same for
  the driver's library.
- **MPI**: "an MPI library supporting version 4 of the MPI standard is required" (manual). The pack holds mpi4py 4.1.2
  and Intel MPI 2021.16.0 (packaging/pack_lock_win64.txt, lines 37 and 75), and mpi4py's change list speaks of "MPI-4
  features within Intel MPI 2021.14" (https://raw.githubusercontent.com/mpi4py/mpi4py/4.1.2/CHANGES.rst ). The only
  MPI-4 calls in PyFR 3.1 (`Isendrecv`, `Isendrecv_replace` in `pyfr/regions.py`) run once per neighbouring part of the
  mesh, so one process does not reach them.

**What a laptop card with 8 GB can do** (GeForce RTX 4070 Laptop: 4608 cores, up to 2175 MHz, 8 GB GDDR6, 128 bit:
https://www.nvidia.com/en-us/geforce/laptops/compare/ )

| Question | Answer |
|---|---|
| Double precision | 1/64 of the single-precision rate (1) |
| Memory per solution point | 839 bytes in double precision (2) |
| Points in 7 GiB (1 GiB left for Windows) | 9.0 million double, 17.9 million single (my calc) |
| 128^3 points | 2.1 million: 0.8 GiB in single precision (my calc) |
| 256^3 points | 16.8 million: 6.6 GiB in single precision, just fits; 13.1 GiB in double, does not (my calc) |
| Taylor-Green vortex, 128^3, to t = 20 | 10 to 40 minutes in single precision (3): my estimate, NOT CONFIRMED |
| The same with 256^3 | 16 times as long: 3 to 11 hours (my estimate, NOT CONFIRMED) |

- (1) Compute capability 8.9: 128 single and 2 double results "per Clock Cycle per Multiprocessor":
  https://docs.nvidia.com/cuda/archive/12.6.0/cuda-c-programming-guide/index.html , table "Throughput of Native
  Arithmetic Instructions". So double precision is for the small 2-D tests; large 3-D runs need single precision.
- (2) "over 100 000 curved, unstructured, hexahedral elements at" order 3 "inside of a 5 GiB memory footprint"
  (https://arxiv.org/abs/1312.1638 ): 5 x 2^30 / 6.4 million points (my calc).
- (3) 6.004 GDoF/s on one GH200 with 4 TiB/s of memory speed in double precision (https://arxiv.org/abs/2408.16509 ),
  scaled with 256 GB/s for the laptop card (128 bit x 16 Gbit/s) and doubled for single precision: 0.70 GDoF/s. 10.5
  million unknowns x 4 stages x 10,000 to 40,000 steps. Whether the paper counts each stage, and the 16 Gbit/s, are NOT
  CONFIRMED.

### 3.5 Size on disk

From the wheels themselves (my calc):

| What | Download | On disk |
|---|---|---|
| **Added to the pack's FEniCSx folder, OpenCL**: PyFR, GiMMiK, Mako, MarkupSafe, platformdirs, pytools, siphash24, typing-extensions, rtree | **1.6 MB** | **7.3 MB** |
| The NVIDIA libraries for the CUDA backend | 432.9 MB | 627.6 MB |
| On its own: also h5py, mpi4py, Intel MPI with its helper; Python and numpy come on top | 28.8 MB | 59.6 MB |

That folder already has Python 3.13.18, numpy 2.5.5, h5py 3.16.0 and mpi4py 4.1.2, all inside PyFR's limits. Keep PyFR
in a folder of its own beside it, so that the pinned pack does not change.

### 3.6 Running it without a window

- **Commands**: `pyfr import case.msh case.pyfrm`, `pyfr -p run -b opencl case.pyfrm case.ini`, `pyfr export volume
  case.pyfrm result.pyfrs result.vtu`: https://raw.githubusercontent.com/PyFR/PyFR/v3.1/doc/src/user_guide.rst . `python
  -m pyfr` does the same.
- **Input**: one text file (.ini) and one mesh. It reads gmsh files of version 2.2 and 4.1 with triangles,
  quadrilaterals, hexahedra, tetrahedra, prisms and pyramids, also curved ones (`pyfr/readers/gmsh.py`). It reads no
  MED, CGNS, Exodus or VTK.
- **Results**: `.pyfrs` files (HDF5, readable with h5py) or `.vtu`; forces, probes and integrals over the volume as
  `.csv`.
- **Equations**: compressible and incompressible (by "artificial compressibility") Euler and Navier-Stokes. The settings
  name no turbulence model, sub-grid model or wall model:
  https://raw.githubusercontent.com/PyFR/PyFR/v3.1/doc/src/systems/solver.rst . (The plug-in `turbulence` is no model;
  it "Injects synthetic eddies into a region of the domain.")
- **Progress**: `-p` prints a bar on the error stream; the plug-in `residual` writes a csv file.
- **Stopping**: there is no stop file. A clean way: the writer plug-in can start a small program after each result file
  (`post-action`). If that program returns a number other than 0, PyFR closes its files and ends with that number (read
  in `pyfr/plugins/base.py`; it must be a real program, not a shell word such as `echo`). Otherwise the process must be
  ended; the last written file can be used for `pyfr restart`.
- **Exit codes** (read, not tried): 0 at the end; 1 with "NaNs detected at t = ..." when the plug-in `nancheck` finds
  impossible numbers; 1 after an uncaught error.

### 3.7 What it would add here

- **A new study type: flow that changes in time.** Vortex shedding behind a body, forces and frequencies, jets and wakes
  at moderate Reynolds number, decaying turbulence. The program has no such study. Only the flutter study computes an
  unsteady channel flow, with FEniCSx and Elmer (tests/bench_flutter.py, case CFD3).
- **It is no second solver for the present flow study**: that one is steady with turbulence models (OpenFOAM
  `simpleFoam` + SU2). Only its laminar cases could be compared.
- **The first step does not need PyFR.** OpenFOAM v2412 in the pack has `pimpleFoam` and `icoFoam`; SU2 solves the same
  in time (its own tutorial: `TIME_DOMAIN = YES`, incompressible, vortex shedding behind a cylinder:
  https://su2code.github.io/tutorials/Inc_Von_Karman/ ). PyFR would bring 3-D and the graphics card.
- For item S4 of the plan ("third flow solver") it competes with the lattice-Boltzmann codes: PyFR is much more accurate
  per point, but it has no wall model and no turbulence model (my judgement).

### 3.8 The second solver for every output

| Output | Second source | What may be shown |
|---|---|---|
| Velocity and pressure over time, laminar, 2-D | exact (P1, P2); OpenFOAM `pimpleFoam` | verified |
| Drag, lift, shedding frequency, laminar, 2-D | P3; OpenFOAM `pimpleFoam`; SU2 in time | verified |
| The same in 3-D, laminar | OpenFOAM `pimpleFoam`, one process: hours to days (my estimate) | verified when both have run |
| Decay of resolved turbulence | two published spectral calculations (P4) | verified for the benchmark only |
| Mean forces at high Reynolds number | none: no turbulence model, no mesh study in 8 GB | refuse |

### 3.9 Benchmarks

#### P1 Drifting, decaying eddies (exact; incompressible; every flow solver)

Source: Nek5000's example `eddy_uv`, velocity after O. Walsh (1992), pressure after Merrill, Peet, Fischer and Lottes,
J. Comput. Phys. 307 (2016) 60-93: https://raw.githubusercontent.com/Nek5000/NekExamples/master/eddy_uv/eddy_uv.usr and
https://raw.githubusercontent.com/Nek5000/NekExamples/master/eddy_uv/eddy_uv.rea

- Domain: square, 0 to 2 pi in x and y, periodic both ways. Density 1, kinematic viscosity nu = 0.05, no body force.
- With X = x - t, Y = y - 0.3 t and e = exp(-25 nu t):
  - u = 1 + e (-cos 5Y + sin 3X cos 4Y)
  - v = 0.3 + e (-sin 5X - 0.75 cos 3X sin 4Y)
  - p = (e^2 / 64) [16 cos 6X + 8 cos(8X - 4Y) - 32 cos(2X - 4Y) + 9 cos 8Y - 8 cos(8X + 4Y) + 32 cos(2X + 4Y) - 4
    sin(3X - 9Y) + 32 sin(5X - 5Y) + 36 sin(3X - Y) - 32 sin(5X + 5Y) + 36 sin(3X + Y) - 4 sin(3X + 9Y)], mean value 0
- I put these formulas into the Navier-Stokes equations: the rest is below 3e-7 at t = 0, 0.1 and 1 (my calc).
- Run: start from t = 0, end at t = 0.1 (there e = 0.8825). The eddies' energy, half the mean square of (u - 1, v -
  0.3), must fall from 0.69531 to 0.54151 (my calc). Compare p after its mean value is taken off.
- Meshes: 64 x 64 and 128 x 128 cells for OpenFOAM and SU2 (whether SU2 accepts a domain without any open side is NOT
  CONFIRMED); 16 x 16 and 32 x 32 squares of order 3 for PyFR (the same number of points). Nek5000 itself uses 256
  elements of order 7 and gets 6.0e-7 (u), 6.5e-7 (v), 1.4e-5 (p) as largest errors
  (https://raw.githubusercontent.com/Nek5000/NekExamples/master/NekTests.py ).
- **Limits, on the finer mesh, largest error of u and v:** 0.02 for second-order solvers (1 % of the largest eddy
  velocity, 2.0) with an observed order of at least 1.7; 0.004 (0.2 %) for PyFR with an observed order of at least 3.5.
  Pressure: 0.06 (2 % of its largest value 2.84 at t = 0.1) and 0.014 (0.5 %) for PyFR. Energy: 1 %.
- **Reasons:** a second-order scheme on 128 cells carries the shortest wave of the velocity (k = 5) too slowly by the
  share (k h)^2 / 6. After t = 0.1 that is an error of 0.005; four times that is allowed. The pressure holds waves up to
  k = 9.5, for which that share is 3.6 times as large. Order 3 must converge with order 4; half an order is left for the
  coarse mesh (my calc).

#### P2 Compressible Couette flow (exact; PyFR, OpenFOAM `rhoPimpleFoam`)

Source: Witherden, Farrington, Vincent, section 5.2 and Table 2: https://arxiv.org/abs/1312.1638

- Layer of gas between two walls 1 m apart, both at 300 K; domain 2 m x 1 m, periodic in x. Upper wall moves at 69.445
  m/s (Mach 0.2); pressure 1e5 Pa.
- Gas: ratio of specific heats 1.4, Prandtl number 0.72, viscosity 0.417 Pa s (constant), cp 1005 J/kg/K.
- Exact, with s = y / 1 m: velocity 69.445 s; pressure constant; density = (1.4/0.4) 2 p / (2 cp 300 + 0.72 x 69.445^2 s
  (1 - s)). The middle is 0.432 K warmer than the walls (my calc: Pr v^2 / (8 cp)).
- The paper's error of the energy for order 3 on its four meshes: 5.54e-3, 6.72e-4, 2.54e-4, 1.09e-4 J/m3; observed
  order 3.97 +- 0.05; for order 2: 2.99 +- 0.32. Riemann solver Rusanov, LDG 0.5 and 0.1, double precision.
- **Limits:** PyFR: observed order at least 3.5 at order 3, velocity within 0.1 %, temperature rise within 1 %.
  OpenFOAM: velocity within 0.5 %, temperature rise within 5 %. **Reasons:** the paper's own orders and scatter; the
  temperature rise is only 0.14 % of 300 K, so a second-order code gets more room for it.
- Trap: the paper says Reynolds number 200; its own data give 193 (my calc). Use the data.

#### P3 Vortex shedding behind a cylinder, DFG 2D-2, Re 100 (reference computed; every flow solver)

Sources: https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark2_re100.html
and its newest data
https://wwwold.mathematik.tu-dortmund.de/~featflow/media/dfg_bench2new_2d/20141124_dfg_bench2_official.zip ; the 1996
paper as in C1, Table 4.

- Listed in docs/research_benchmarks.md, 8.2, with the page's older values (3.2200 and 0.9859). The page calls the newer
  ones, used here, "of higher quality". No test uses the case yet.
- Channel, cylinder, fluid and coefficients as in C1, but U = 1.5 m/s (mean 1.0 m/s). Strouhal number = 0.1 m x
  frequency / 1.0 m/s.
- Let the flow develop for about 25 s, then use whole periods (about 0.33 s each).

| Quantity | Reference: finest level (my calc from the data) | Coarsest level there | Interval of 1996 | **Limit** |
|---|---|---|---|---|
| Largest drag coefficient | 3.2274 | 3.2095 | 3.2200 to 3.2400 | **1 %** |
| Largest lift coefficient | 0.9866 | 0.9831 | 0.9900 to 1.0100 | **2 %** |
| Strouhal number | 0.3018 | 0.3020 | 0.2950 to 0.3050 | **1 %** |

- **Reasons:** already the coarsest level (2,080 elements) is within 0.6 %, 0.4 % and 0.1 % of the finest (133,120). The
  second-order finite-volume code 9a of 1996 with 60,000 unknowns gave 3.2232, 0.9830 and 0.3012, all within 0.4 %. The
  lift of the newest data lies just below the interval of 1996; the limit is measured from the newest value.
- PyFR: `ac-navier-stokes`, inflow `ac-in-fv` with the formula for u, outflow `ac-out-fp`, forces from the plug-in
  `fluidforce`. The cylinder needs curved elements (gmsh order 2 or higher), otherwise the straight edges spoil the
  forces (my judgement). A fixed outlet pressure is not exactly "do-nothing"; its effect on the forces is NOT CONFIRMED.

#### P4 Taylor-Green vortex, Re 1600 (two published spectral calculations; PyFR)

Definition: https://how5.cenaero.be/sites/how5.cenaero.be/files/2025-01/BS1_TaylorGreenVortexRe1600_0.pdf . Data 1,
512^3: https://raw.githubusercontent.com/Nek5000/nekRS/master/examples/tgv/ref/data . Data 2, 512^3 (Dairay et al., J.
Comput. Phys. 337 (2017) 252-274):
https://raw.githubusercontent.com/xcompact3d/Incompact3d/master/examples/TGV-Taylor-Green-vortex/TGV_Re1600.dat

- Periodic cube from -pi L to pi L. Start: u = V sin(x/L) cos(y/L) cos(z/L), v = -V cos(x/L) sin(y/L) cos(z/L), w = 0, p
  = p0 + (rho V^2 / 16) (cos 2x/L + cos 2y/L) (cos 2z/L + 2). Reynolds number V L / nu = 1600, Mach 0.1 or lower,
  Prandtl number 0.71.
- Mean kinetic energy E in V^2, time in L/V:

| Time | 4 | 5 | 6 | 8 | 9 | 10 | 12 | 14 | 16 | 18 |
|---|---|---|---|---|---|---|---|---|---|---|
| E | 0.12151 | 0.11844 | 0.11358 | 0.09829 | 0.08640 | 0.07448 | 0.05444 | 0.04131 | 0.03251 | 0.02609 |
| -dE/dt | 0.002066 | 0.004127 | 0.005531 | 0.010373 | 0.012855 | 0.011272 | 0.008361 | 0.005424 | 0.003622 | 0.002749 |

- Largest -dE/dt: 0.012858 at t = 8.97 (data 1), 0.012856 at t = 8.98 (data 2). Over t = 2 to 19.8 the two differ by at
  most 0.16 % in -dE/dt and 0.06 % in E (my calc).
- **Limits, on 128^3 points or more:** largest -dE/dt within 2 %, its time within 0.1; E at the ten times within 1 %.
  The rate computed from the vorticity is judged only from 256^3 points on: 2.5 %.
- **Reasons:** a grid study of NASA with another high-order code: "At t = 9, where the dissipation rate peaks, the"
  128^3, 256^3 and 512^3 "grids are all within two percent of the reference solution"; the vorticity-based rate is
  within 2.5 % at 256^3: https://ntrs.nasa.gov/api/citations/20130011044/downloads/20130011044.pdf . The data themselves
  are ten times better.
- PyFR has done it: at Mach 0.08, on 13.9 million tetrahedra of order 7, its results "are found to be in excellent
  agreement with the reference data" (https://arxiv.org/abs/2408.16509 , section 5.2).
- OpenFOAM in one process is no partner here. The two data sets are the reference, and PyFR alone is judged.

### 3.10 The smallest useful first version

Stage A needs no new download; stage B is PyFR.

- **Stage A, "Unsteady laminar flow, 2-D"**: OpenFOAM `pimpleFoam` + SU2 in time. Inputs: section of the body, fluid,
  velocity or its curve over time, duration, two mesh sizes. Outputs: drag, lift, shedding frequency, probe curves,
  animation. Tests P1 and P3.
- **Stage B, "Resolved flow on the graphics card, 3-D"**: PyFR 3.1 with the moved import, one process, OpenCL. First
  test: P1 and P3 in double precision against stage A. Then P4 in single precision.
- **Must be refused**: steady flow with a turbulence model; a mesh that does not fit the card (points x 839 or 420
  bytes); no NVIDIA or AMD card; Reynolds numbers where the mesh cannot resolve the flow (rule to be fixed from the wall
  distance of the first point: NOT CONFIRMED); any "verified" for a 3-D run without a second solver.
- **Parts of the work for stage B**: (1) download and folder; (2) curved gmsh mesh with named faces; (3) writer of the
  .ini file; (4) run, progress, stop through `post-action`; (5) reader of `.vtu` and `.csv`; (6) P1 to P4 as tests; (7)
  window, notices.
- **Run time and memory of the tests** (my estimates, NOT CONFIRMED): P1 and P2 minutes and below 1 GB; P3 minutes to an
  hour on the card and hours for OpenFOAM in one process; P4 with 128^3 points 10 to 40 minutes and about 1 GB on the
  card.

### 3.11 Risks, traps, not confirmed

- **Names in the mesh**: the volume must be called "fluid", otherwise "ValueError: No fluid elements in mesh":
  https://github.com/PyFR/PyFR/issues/486
- **CUDA versions**: libraries of version 12.0 with a driver of version 12.9 gave `CUBLASLtNotInitialized`; the answer
  was "This is a CUDA configuration issue not a PyFR issue.": https://github.com/PyFR/PyFR/issues/512
- **OpenCL on NVIDIA**: it "may terminate with a segmentation fault after the simulation has finished" (manual), after
  all files are written. So the exit code alone must not decide: check the last file and its time.
- **OpenCL without CLBlast and TinyTC** takes only operators with up to 2048 non-zero numbers (setting
  `gimmik-max-nnz`). Whether tetrahedra of order 3 stay below that is NOT CONFIRMED; the number can be raised.
- **Paths**: `PYFR_LIBRARY_PATH` is cut at every ":", which breaks "C:\..."; use the three separate variables. The
  command in `post-action` is split like a Unix command line, so write its path with "/".
- **Single precision**: a PyFR developer in 2017 on a GeForce card: single precision "comes at the cost of losing double
  precision accuracy, so I don't recommend it for production simulations" (forum link in 3.4). P4 must show that it is
  good enough.
- **Shared memory**: Windows takes part of the 8 GB for the screen, so the study must ask the card how much is free.
- NOT CONFIRMED: any start of version 3.1 on Windows; the speed; whether Intel MPI 2021.16.0 passes PyFR's start without
  `mpiexec`; the unpacked CUDA route.

---

## 4. Nek5000 and NekRS

### 4.1 Verdict

**Do not take either of them.** NekRS excludes this system in its own words: "Microsoft WSL and Windows is not
supported". Nek5000 has no Windows package either, and every case is compiled before it runs, so each user would need C
and Fortran compilers. Both accept only hexahedra. **Best alternative: PyFR** (section 3) for the same task. Their exact
test cases are useful all the same (P1, N2).

### 4.2 Version and maintainers

| | Last release | Before it | Last commit |
|---|---|---|---|
| Nek5000 | 19.0, 2019-12-28 | 17.0, 2017-12-17 | d083ef340f on `master`, 2026-10-04 |
| NekRS | 26.0, 2026-01-27 | 23.0, 2023-05-30 | 96b3cf9e5b on `master`, 2026-01-27; 5e2455cff2 on `next`, 2026-05-24 |

Sources: https://github.com/Nek5000/Nek5000/releases.atom , https://github.com/Nek5000/nekRS/releases.atom and the
commit pages of both. Maintainer: Argonne National Laboratory ("UCHICAGO ARGONNE, LLC" in both licences).

### 4.3 Licence

- Both: the BSD 3-Clause conditions with a notice of the US Department of Energy:
  https://raw.githubusercontent.com/Nek5000/Nek5000/master/LICENSE ("Copyright (c) 2008-2020, UCHICAGO ARGONNE, LLC.")
  and https://raw.githubusercontent.com/Nek5000/nekRS/master/LICENSE . No limit on commercial use or on publishing
  benchmarks.
- Parts that NekRS brings along (LICENSE file in each folder of
  https://github.com/Nek5000/nekRS/tree/master/3rd_party ): OCCA and cpptrace MIT; HYPRE Apache-2.0 or MIT; CVODE BSD
  3-Clause; ADIOS2 Apache-2.0; gslib and parRSB the Argonne text; LAPACK the text of the University of Tennessee.
- METIS, ParMETIS, SCOTCH, MKL, TetGen, Triangle and UMFPACK are not among these folders.
- **What follows:** by their licences both may ship inside a GPL-3.0 program. For Windows there is nothing to ship.

### 4.4 Windows

- **Linux and macOS only.** NekRS's list of requirements: "Linux, Mac OS X (Microsoft WSL and Windows is not
  supported)": https://raw.githubusercontent.com/Nek5000/nekRS/master/README.md . Asked for WSL (2025-05-28), the
  project answered on 2025-07-12: "While this isn't a priority for us at the moment, we would welcome a pull request.":
  https://github.com/Nek5000/nekRS/issues/640
- Nek5000: "compatible C and Fortran compilers, such as gcc and gfortran, and GNU Make"; the manual mentions "Ubuntu on
  the Windows Subsystem for Linux": https://nek5000.github.io/NekDoc/quickstart.html
- An own build of NekRS needs "GNU/oneAPI/NVHPC/ROCm compilers (C++17/C99 compatible)", "MPI-3.1 or later" and "CMake
  version 3.21 or later" (README). I found nobody who has built either of them natively.
- conda-forge has neither. Nek5000 runs on processors; NekRS on NVIDIA, AMD and Intel cards or on processors.

### 4.5 Size on disk

Nek5000 19.0 is a source archive of 97,520,852 bytes (`Nek5000-19.0.tar.gz`). NekRS 26.0 has no release file, only the
source text of the repository. Installed size with compilers and MPI: NOT CONFIRMED.

### 4.6 Running them without a window

| | Nek5000 | NekRS |
|---|---|---|
| Command | `makenek <case>` (compiles), then `nekmpi <case> <ranks>` | `mpirun -np 2 nekrs --setup case.par` |
| Input | `.par` settings, `.re2` mesh, `.usr` (Fortran), `SIZE` | `.par`, `.re2`, `.udf`; built at the start (option `--build-only`) |
| Meshes | hexahedra; converters `gmsh2nek`, `exo2nek`, `cgns2nek` | hexahedra ("conformal Hex spectral elements") |
| Results | field files; `visnek` makes the file for ParaView | field files for VisIt and ParaView |
| Stopping | `stopAt` = `endTime` or `numSteps`; a stop file: NOT CONFIRMED | also a Unix signal after the current step (`NEKRS_SIGNUM_TERM`) |
| Exit code | 0 with "run successful: dying ...", 1 with "an error occured: dying ..." | success or failure code of C |

Sources: https://nek5000.github.io/NekDoc/tools.html , https://nek5000.github.io/NekDoc/problem_setup/case_files.html ,
https://raw.githubusercontent.com/Nek5000/Nek5000/master/core/comm_mpi.f ,
https://raw.githubusercontent.com/Nek5000/nekRS/v26.0/src/bin/driver.cpp (read, not tried).

### 4.7 What they would add here

The same as PyFR (3.7): 3-D flow resolved in time. NekRS could do more, for it also has "LES and RANS turbulence models"
and "Conjugate fluid-solid heat transfer". Without a Windows build that is worth nothing here.

### 4.8 The second solver for every output

The table of 3.8 holds here too. For conjugate heat the partner would be OpenFOAM `chtMultiRegionFoam`.

### 4.9 Benchmarks

- **N1 = P1.** Nek5000's own acceptance values, order 7, 256 elements: largest error of u 6.007702e-7, v 6.489061e-7
  (each +-1e-8), p 1.448024e-5 (+-1e-6). **Limit: these numbers with these tolerances.** Reason: they are the project's
  own.
- **N2 Kovasznay flow behind a grid (exact, steady; useful for the present pair OpenFOAM + SU2).** Source:
  https://raw.githubusercontent.com/Nek5000/NekExamples/master/kovasznay/kov.usr and `kov.rea`, `README.md` beside it.
  - Domain: x from -0.5 to 1, y from -0.5 to 1.5; periodic in y; the exact velocity is given at both ends in x. Density
    1, viscosity 1/40 (Reynolds number 40).
  - With a = 20 - sqrt(400 + 4 pi^2) = -0.963741: u = 1 - e^(a x) cos(2 pi y), v = (a / 2 pi) e^(a x) sin(2 pi y), and p
    = -e^(2 a x) / 2 + constant. I put them into the equations: the rest is below 2e-7 (my calc; the pressure is mine).
  - Nek5000's error (L2 norm of the velocity, table of the README): 1.7e-2 at order 3, 1.8e-4 at order 5, 1.3e-6 at
    order 7.
  - **Limit for a second-order solver: largest error of u and v at most 0.02 on 96 x 128 cells, observed order at least
    1.8 from 48 x 64.** Reason: the solution is smooth and exact, so the order must show; one wave has 64 cells, for
    which (k h)^2 / 6 is 0.0016 (my calc). The limit leaves about ten times that for the cells at the two ends.
- **N3 = P4**, with NekRS's own case `tgv`: https://github.com/Nek5000/nekRS/tree/master/examples/tgv

### 4.10 The smallest useful first version

None is proposed. It would need WSL or a Linux computer, a compiler there, and a mesh of hexahedra only. How good such a
mesh gmsh can make of a general CAD part, run time and memory: NOT CONFIRMED.

### 4.11 Risks, traps, not confirmed

- Nek5000's last release is almost seven years old; work goes on only in the repository.
- Array sizes are fixed when a case is compiled (`SIZE`: "Contains some hardwired runtime parameters to dimension static
  arrays."), so a finer mesh can mean a new compilation.
- NOT CONFIRMED: installed sizes; a stop file for Nek5000; any native Windows build.

---

## 5. Summary and order of work

| | FDS | code_saturne | PyFR | Nek5000 / NekRS |
|---|---|---|---|---|
| Verdict | **take now** | do not take | **take later** | do not take |
| Version, date | 6.11.2, 2026-11-17 | 9.2.0, 2026-07-06 | 3.1, 2026-03-13 | 19.0, 2019-12-28 / 26.0, 2026-01-27 |
| Licence | public domain (NIST); Intel parts in the binary | GPL-2.0 or later | BSD 3-Clause | BSD 3-Clause type |
| May ship | optional download | inside, by its licence | optional download | inside, by their licences |
| Windows | official installer | none since 2019 | one moved import needed; not tried | none; excluded by NekRS |
| Size | 47.9 MB down, 131.9 MB on disk | NOT CONFIRMED | 1.6 MB down, 7.3 MB on disk, on top of the pack | NOT CONFIRMED |
| Adds | fire and smoke in rooms | little | unsteady, resolved flow on the graphics card | the same as PyFR |
| Second solver | OpenFOAM `fireFoam` / `buoyantPimpleFoam` | OpenFOAM, SU2 | OpenFOAM `pimpleFoam`, SU2 (2-D); published data (3-D) | the same |

Proposed order:

1. **FDS**: first F1, F2 and the heat balance, then F4, then F3.
2. **Unsteady laminar flow** with OpenFOAM and SU2 from the pack (stage A in 3.10), tests P1 and P3. C1 and N2 are cheap
   extra checks for the present steady pair.
3. **PyFR**: one start of version 3.1 on Windows with the moved import and OpenCL. Only if that works: stage B.
4. code_saturne, Nek5000, NekRS: nothing. Look again only when a Windows build is announced.

---

## Appendix A. Sources that could not be read

None of these was worked round; another source was used or the point is marked NOT CONFIRMED.

- forms.nrc.gov (ML043290075, ML031990145): refused. NBSIR 83-2712 was used for the hand formula.
- Intel's pages for its licences and for the release notes of its MPI: refused. ScanCode LicenseDB, PyPI and mpi4py's
  change list were used.
- core.ac.uk: refused. Lund University's own repository has the same report.
- packages.debian.org: a page against automated reading. packages.ubuntu.com and Repology were used.
- develop.openfoam.com (error 502) and gitlab.com (error 429): so the tutorial cases of `fireFoam` v2412 were not read.
- Pages of the workshops for high-order methods (as.dlr.de, cfd.ku.edu, grc.nasa.gov): refused or gone. The two data
  sets of P4 come from the repositories of NekRS and Incompact3d.
- turbmodels.larc.nasa.gov: its certificate names another host, so it was not opened. The same pages stand at
  tmbwg.github.io/turbmodels.
- numerik.iwr.uni-heidelberg.de (the report behind the reference values of C1): no connection. The values were read on
  the FeatFlow page.
- The published comparison of PyFR with a commercial program (Vermeire and others): no open copy found, so not used.
- Forum searches: one request went to the search page of code-saturne.org before its robots.txt had been read, which
  excludes that path. It was not repeated; after that only topic pages were read, which are allowed. The search of
  PyFR's forum was not used for the same reason.

## Appendix B. My own checks (small calculations only)

| Check | Result |
|---|---|
| F1: energy and momentum balance of the heated tunnel | 0.7087 m/s, 0.7023 kg/m3, 500.62 K, 0.8504 Pa |
| F2: view factor of a rectangle for a parallel element, ten places | equal to NIST's exact values to four digits |
| F3, F4: NIST's published result files against the limits, fixed before the files were opened | tables in 1.9 |
| P1: velocity and pressure put into the Navier-Stokes equations with Fourier derivatives, 512 x 512 | rest below 3e-7 |
| N2: the same with central differences | rest below 2e-7 |
| P2: density, Mach number, Reynolds number and temperature rise from the paper's data | 1.161 kg/m3, 0.200, 193, 0.432 K |
| P3: largest values and frequency from the published histories, all four levels | table in 3.9 |
| P4: the two spectral data sets against each other | 0.16 % (-dE/dt), 0.06 % (E) |
| C2: extents and cell numbers from NASA's coarsest grid file, doubled four times | 4,992 to 1,277,952 cells |
| Packed and unpacked sizes: FDS installer, PyFR's packages, NVIDIA's libraries | tables in 1.5 and 3.5 |
