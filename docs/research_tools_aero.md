# Aerodynamics and lattice-Boltzmann tools (research, source-checked)

Compiled 2026-12-25 for the build-out plan (docs/PLAN_2026-12-24.md, row S4 and the tool list): OpenLB, Palabos,
AeroSandbox (with NeuralFoil, XFOIL and AVL), OpenVSP (with VSPAERO) and OpenFAST.

## Overview

One line per tool: verdict - how it may ship - Windows - size.

- **OpenLB 1.9.0**: take later - GPL-2.0-or-later, so allowed inside; offer it as an optional download - Windows: own
  build only (the project itself supports Windows through WSL) - source 5.3 MB packed, 30.8 MB unpacked, built size
  unknown.
- **Palabos 2.3.0**: do not take, OpenLB does more - AGPL-3.0-or-later: separate program only - Windows: own build with
  Visual Studio - source 14.0 MB packed, 40.1 MB unpacked.
- **AeroSandbox 4.3.2 with NeuralFoil 0.4.1**: take now, for a new Wing study - MIT: inside the program - Windows: yes,
  pure Python - 22.4 MB unpacked, plus 0.9 MB for the second solver OpenAeroStruct.
- **OpenVSP 3.57.1 (VSPAERO)**: do not take - NASA-1.3 licence and a non-commercial part (Triangle): separate program
  only - Windows: yes - 131 MB zip, 254 MB unpacked.
- **OpenFAST 5.0.0**: take later, for a Wind turbine study - Apache-2.0, so allowed inside; offer it as an optional
  download - Windows: yes (conda-forge and GitHub) - 75 MB download, 244 MB installed, 43 MB of that needed.

Two findings change the plan:

1. **Non-Newtonian fluids are the only fluids of the flow study without a second solver today, and they do not need
   lattice-Boltzmann.** Elmer, already part of the program, has the power law, Carreau(-Yasuda), Cross and Powell-Eyring
   models (section 1, point 7).
2. **OpenAeroStruct 2.12.2 was not on the list and is the best second solver for wings**: 0.24 MB, Apache-2.0 text in
   the package, and everything it requires is already in the program (section 3, point 8).

**Rules used in this file** (same as docs/research_closeout_structural.md)
- Every number was read on 2026-12-24 or 2026-12-25 from the URL next to it: the project's own repository, release page
  or licence file, the PyPI / conda-forge JSON, or the paper. Text in "double quotes" is quoted as the source writes it.
- Values I computed are marked **(my calc)** with the formula, or with a pointer to section 6, which holds the longer
  ones.
- What no opened source confirms is marked **NOT CONFIRMED**.
- Work in days uses the plan's measure ("rough estimates of working time, test runs included"), set by comparison with
  the plan's own entries. Nothing was timed.
- File counts and unpacked sizes marked "(my count)" come from reading the archive's own table of contents.
- **No tool named here was installed, built or run.** Verdicts about Windows builds are readings of source text, not
  tests.

---

## 0. What the program has today (read from the code, 2026-12-25)

| Job | Solvers today | Where |
|---|---|---|
| Flow inside / around parts, **steady only** | OpenFOAM v2412 + SU2, limit 5 %. The boundary type "Outlet volume flow" was still refused for SU2 when this was read; its SU2 input was being written the same day | `flowstudio/case.py` (`ddtSchemes { default steadyState; }`), `solverstudio/modules/cfd/crosscheck.py` (`TOL = 0.05`) |
| Non-Newtonian flow (power law, Herschel-Bulkley, Carreau) | **OpenFOAM only**: "SU2 has no non-Newtonian viscosity models" | `crosscheck.py`, `supported()` |
| The same in a straight round pipe | exact pressure drop (Rabinowitsch-Mooney) | `flowstudio/fluids.py`, `wall_shear_stress()` |
| Free surface in 3-D | DualSPHysics + SPlisHSPlasH | `solverstudio/modules/sph3d/` |
| Flexible flap in a channel (Turek-Hron) | FEniCSx + Elmer | `solverstudio/modules/structural/flutter.py` |
| Airfoil, wing, propeller, wind turbine | **none** | - |

- A study made of parameters and curves (no CAD mesh) fits the pattern of `solverstudio/modules/systems/domains.py`.
- The main Python 3.12 environment already has casadi 3.8.1, numpy 2.5.5, scipy 1.18.1, pandas 3.1.2, matplotlib 3.11.2,
  seaborn 0.13.2, tqdm 4.70.1 and openmdao 3.45.2. It lacks aerosandbox, neuralfoil, dill, sortedcontainers,
  openaerostruct.
- Every study type must also run with WSL hidden (docs/plan_closeout_2026-12-10.md, C1). A tool that needs WSL does not
  fit.

---

## 1. OpenLB

**(1) Verdict: take later.** There is no Windows program and the project's own Windows route is WSL. For the steady flow
study it adds little. Its real value is unsteady flow, which the program does not offer yet. Best alternative now: Elmer
as second solver for non-Newtonian flow. If a lattice-Boltzmann solver with ready Windows files is wanted: XLB (point
4).

**(2) Version and maintainers.** 1.9.0: Zenodo record of 2025-12-18 (https://zenodo.org/records/17899765), GitLab tag of
2025-12-19 (https://gitlab.com/openlb/release/-/tags). Before that 1.8.1 (2025-05-16), 1.8.0 (2025-04-24), 1.7.0
(2024-02-29). Last public commit 2026-12-07 (https://gitlab.com/openlb/release/-/commits/master). Maintained by the
group of Mathias J. Krause and the OpenLB consortium (https://www.openlb.net/).

**(3) Licence: GPL-2.0-or-later.**
- LICENSE (https://gitlab.com/openlb/release/-/raw/master/LICENSE): the GPL version 2 text and "either version 2 of the
  License, or (at your option) any later version." The source headers of release 1.9 say the same, and Zenodo lists
  "gpl-2.0-or-later". The README is shorter: "under the terms of the GNU GPL v2 license"
  (https://gitlab.com/openlb/release/-/raw/master/README.md). The LICENSE and the headers decide.
- Follows: "any later version" includes version 3, so it **may ship inside a GPL-3.0 program**. House rule: optional
  download.
- Bundled in `external/` (read in the 1.9 archive): googletest (BSD-3-Clause), tinyxml2 and zlib 1.2.11 (zlib licence).
  An own processor-only build carries the GCC runtime; MPI is optional and not needed. No METIS, SCOTCH, MKL or
  Triangle.
- A graphics-card build would also carry NVIDIA's CUDA runtime under NVIDIA's own terms, as the DualSPHysics build does.
- No limit on commercial use or on publishing benchmarks.

**(4) Windows: own build only.**
- User guide, section 1.3 "Windows": "wsl --install", then "Now follow the installation guide for Linux Ubuntu/Debian"
  (https://openlb.gitlab.io/release/content/10_building_and_running.html). The release note says "Windows 10, 11 via
  WSL" (https://www.openlb.net/news/openlb-release-1-9-available-for-download/).
- A developer in July 2022: "primarily developed on and targeted at Linux" and "OpenLB is basically a header only
  library"; a user's try with Visual Studio 2022 gave "many errors"
  (https://www.openlb.net/forum/topic/is-there-any-easier-way-to-compile-openlb-in-windows/). Release 1.2 was once
  tested on "Windows Cygwin gcc 4.8" (https://www.openlb.net/download/). No known native build of a current release.
- Needs C++20: "gcc 12 or later", "clang 19 or later" or "icx 2024.0 or later"; "NVIDIA CUDA 12.4+; AMD ROCm" optional
  (`config.mk` and README in the 1.9 archive, https://zenodo.org/records/17899765). The solver pack already has GCC 16
  (MinGW-w64).
- What stands in the way (my reading of the 1.9 source): `sys/mman.h`, `shm_open`, `memfd_create` and `-lrt` are used
  only by the fast vector platform CPU_SIMD, so that platform is Linux only. The plain platform CPU_SISD with OpenMP
  uses only `unistd.h`, `sys/time.h` and `dirent.h`, which MinGW-w64 normally provides. **A MinGW build of CPU_SISD is
  therefore plausible but NOT CONFIRMED. A native Windows CUDA build: NOT CONFIRMED.**

Other lattice-Boltzmann codes, for the choice of S4:

| Code | Licence | Windows files | Remark |
|---|---|---|---|
| XLB 0.3.2 (Autodesk) | "Apache License 2.0" (https://pypi.org/pypi/xlb/json) | `xlb-0.3.2-py3-none-any.whl`, 200,707 bytes, 2026-11-10, Python >= 3.11; needs `warp-lang>=1.19,<1.20`: `warp_lang-1.19.0-py3-none-win_amd64.whl`, 134,934,525 bytes, 343,034,721 unpacked (my count) (https://pypi.org/pypi/warp-lang/json) and `jax>=0.8.2` (jaxlib 0.12.2 for Windows: 69,832,885 bytes, https://pypi.org/pypi/jaxlib/json) | processor or NVIDIA card; no non-Newtonian model in its feature list (https://raw.githubusercontent.com/Autodesk/XLB/main/README.md); open issue #148 "After new update the mesh will disappear in many cases" (https://github.com/Autodesk/XLB/issues/148); the Warp file also carries NVIDIA's CUDA and NVRTC licences |
| lbmpy 2.2 | GPL-3.0-or-later | pure Python, 293,778 bytes, 2026-12-23, Python >= 3.12 (https://pypi.org/pypi/lbmpy/json) | writes "compute kernels in C or CUDA" that are compiled on the user's PC |
| waLBerla | "GPLv3" (https://raw.githubusercontent.com/lssfau/walberla/master/README.md) | the README does not mention Windows | - |
| FluidX3D | own licence: "Commercial use is not allowed." (https://raw.githubusercontent.com/ProjectPhysX/FluidX3D/master/LICENSE.md) | - | **not allowed here** |

**(5) Size.** `olb-1.9r0.tgz` 5,271,202 bytes; 2,071 files, 30,806,209 bytes unpacked (my count). The compiler is in the
pack. Size of a compiled case: NOT CONFIRMED.

**(6) How it runs.** Every case is a C++ program that is compiled once; since 1.9 a "Consistent CLI interface for
changing parameters without re-compilation" (release note above). Geometry: "reading an STL file" or primitives, turned
into a regular grid of cells (https://openlb.gitlab.io/release/content/03_geometry.html). It reads **no** gmsh, MED,
CGNS or Exodus mesh, so the program would hand over an STL file. Results: VTK (`.pvd` / `.vtm` / `.vti`, compressed),
CSV and images (https://openlb.gitlab.io/release/content/07_input_output.html), readable with the VTK library the
program has. Progress comes as console text; stopping means ending the process; exit codes are those of our own `main`.
The release list names a "parallel backup of simulation states" since 1.0 (https://www.openlb.net/download/), so a run
can be continued.

**(7) What it would add here.**
- Steady flow inside / around parts: **adds little**. OpenFOAM and SU2 already check each other there.
- Unsteady flow (vortex shedding, large-eddy simulation): **a new study type**. It would be an independent method
  (kinetic, regular grid) next to OpenFOAM's finite volumes.
- Non-Newtonian flow: a second solver for power law, Herschel-Bulkley and Casson. But the pipe example says of its
  models: "The first three models are validated" (Newtonian, power law, Casson), while Carreau-Yasuda "still remains
  untested yet." (examples, `nonNewtonianPoiseuille3d.cpp`). The program's blood example is a Carreau fluid.
- **Cheaper for the same gap: Elmer 26.1, already part of the program**; its flow solver serves the board-cooling and
  flap studies today (`solverstudio/modules/electronics/cht.py`, `structural/flutter_elmer.py`). Its source has
  `CASE('power law')`, `CASE('carreau')` with an optional 'Yasuda Exponent', `CASE('cross')` and `CASE('powell eyring')`
  (https://raw.githubusercontent.com/ElmerCSC/elmerfem/devel/fem/src/MaterialModels.F90). Herschel-Bulkley is not among
  them; it needs Elmer's 'user function' or an own FEniCSx form. That version 26.1 has the same list: NOT CONFIRMED (the
  development branch was read).

**(8) Second solver or exact answer for every output.**

| Output | Check |
|---|---|
| Pressure drop, velocity profile, laminar | exact pipe solutions (point 9, L3); OpenFOAM; Elmer |
| Drag, lift, steady | OpenFOAM + SU2; published cylinder values (L1, L4) |
| Shedding frequency, peak drag / lift | OpenFOAM with time steps (not in the program yet); published values (L2) |

**(9) Benchmarks and limits, fixed now.** Fluid for L1, L2, L4: density 1 kg/m³, kinematic viscosity 0.001 m²/s.

*L1. Cylinder in a channel, Re 20, steady (Schäfer-Turek 2D-1).*
Channel 2.2 m x 0.41 m; cylinder of radius 0.05 m at (0.2, 0.2). Inflow u = 4 U y (0.41 - y) / 0.41² with U = 0.3 m/s
(mean 0.2), no slip on walls and cylinder, free outflow. Reference: C_D = 5.57953523384, C_L = 0.010618948146, pressure
difference between (0.15, 0.2) and (0.25, 0.2) = 0.11752016697
(https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark1_re20.html). Grid:
20, 40 and 80 cells across the cylinder, curved-wall treatment, lattice speed <= 0.02.
**Limit: C_D and pressure difference within 2 % on the finest grid, and the error falling from grid to grid; C_L shown
only.** Reason: the reference is given to ten digits, so the error is all the solver's; three established codes on the
3-D twin (L4) are 0.7 to 1.9 % off in drag on the coarsest grid and 0.01 to 0.06 % on the finest. The lift is 0.2 % of
the drag, below what a cell-wise circle resolves. OpenLB's own example claims values inside the published intervals only
"For high resolution, low latticeU, and enough time to converge".

*L2. The same channel at Re 100, periodic (2D-2).*
U = 1.5 m/s (mean 1.0). Published intervals: maximum C_D 3.2200 to 3.2400, maximum C_L 0.9900 to 1.0100, Strouhal number
0.2950 to 0.3050 (Table 4 of https://www2.karlin.mff.cuni.cz/~hron/NMMO403/dfg_benchmark_results.pdf). FeatFlow's finest
listed run: 3.2200, 0.9859, 0.30188
(https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_benchmark2_re100.html).
**Limit: Strouhal number 0.300 within 3 %, maximum C_D 3.23 within 3 %, maximum C_L 1.00 within 6 %.** Reason: the
intervals are 1.7 %, 0.3 % and 1 % wide on each side, and the reference run itself lies 0.4 % below the published lower
limit of C_L.

*L3. Shear-dependent fluid in a round pipe (exact).*
- Power law: K 0.5 Pa·sⁿ, n 0.5, density 1000 kg/m³, D 10 mm. Mean speed 0.05 m/s (the program's own case,
  `tests/verify_flow_powerlaw.py`): pressure gradient **1414.2 Pa/m**; mean speed 0.5 m/s: **4472.1 Pa/m**. Centre speed
  / mean speed **1.6667** in both (my calc: 4 K / D · ((3n + 1)/(4n) · 8 U / D)ⁿ and (3n + 1)/(n + 1), from the profile
  in https://en.wikipedia.org/wiki/Power-law_fluid). Metzner-Reed Reynolds number at 0.5 m/s: 179, laminar. The same
  test's thickening case, n 1.5 at 0.05 m/s: **44,406 Pa/m** and **2.2** (my calc, same formulas; the test has them
  too).
- Herschel-Bulkley: yield stress 14 Pa, K 5 Pa·sⁿ, n 0.4, density 1100 kg/m³, D 20 mm, mean speed 0.1 m/s: **8309.6
  Pa/m**, unsheared core of radius 0.337 R (my calc, by integrating the profile; the Chilton-Stainsby formula in
  https://en.wikipedia.org/wiki/Herschel%E2%80%93Bulkley_fluid gives the same 8309.6).
- Pipe at least 10 diameters long, pressure read over the developed half, or a periodic pipe driven by a body force.
**Limit: pressure gradient within 2 % for the power law and 3 % for Herschel-Bulkley; centre speed within 3 %.** Reason:
the reference is exact. The program's README gives -0.4 % (pressure gradient) and -2.9 % (centre speed) for its Windows
OpenFOAM on the first case, so the limits can be met and leave little room; the existing test allows 5 % for both. The
extra 1 % allows for the cap on the viscosity below the yield stress.

*L4. Cylinder in a square duct, Re 20, steady (3D-1Z).*
Duct 0.41 m x 0.41 m x 2.5 m; cylinder of diameter 0.1 m across the full width, axis at x = 0.50, y = 0.20. Inflow u =
16 U y z (H - y)(H - z) / H⁴ with U = 0.45 m/s (geometry: Fig. 3 of the paper above). Reference: "cD = 6.18533 and cL =
0.009401"
(https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/flow/dfg_flow3d/dfg_flow3d_results.html).
**Limit: C_D within 2 %.** Reason: same page, OpenFOAM is 0.83 % off with 6,144 cells and 0.06 % with 3.1 million.

**(10) Smallest useful first version.** First, without OpenLB: *Elmer as second solver for power-law and Carreau flow in
CAD parts* - judged by L3 and by OpenFOAM on a bend; refuses turbulent flow; about 2 days. Then, if S4 stays in the
plan:
- Step 1 (half a day, decides everything): compile the `cylinder2d` and `powerLaw2d` examples with the pack's GCC.
- Step 2: one own program that takes an STL file, openings, fluid and resolution; outputs pressure drop, drag, lift,
  shedding frequency and the velocity field.
- Refuse: turbulent flow near walls, gas, heat, fewer than 20 cells across the narrowest passage, lattice speed above
  0.1.
- Work: 4 to 6 days, as the plan says, and only after OpenFOAM can run with time steps (its partner for L2).
- Cost (my calc): L1 at 40 cells per diameter has 144,320 cells, about 10 MB, 96,000 steps for 16 s of flow = 1.4e10
  cell updates; L4 at 20 cells per diameter has 3.4 million cells, about 256 MB in single precision. At an **assumed**
  20 million updates per second and core, L1 takes about 12 minutes on one core. Real speed: NOT CONFIRMED.

**(11) Risks and open points** (https://gitlab.com/openlb/release/-/work_items, 13 issues, none about Windows).
- Open: #14 "Finite difference velocity gradient depends on the block decomposition" (2026-10-27); #7 `aorta3d`
  "produces NaN with 40 MPI ranks but not with 80"; #6 a crash when the simulated time is shortened; #13 release 1.9
  reports itself as 1.8r1.
- Closed: #12, free-surface examples wrong on graphics cards in 1.8.
- NOT CONFIRMED: any native Windows build, speed, built size.

---

## 2. Palabos

**(1) Verdict: do not take.** The last release is from 2021, it has one non-Newtonian model against OpenLB's several,
and open issues touch its STL reader and its parallel results. Its one advantage, a documented Visual Studio build, does
not outweigh that. Best alternative: OpenLB, or XLB for ready Windows files.

**(2) Version and maintainers.** v2.3.0 of 2021-06-05 (https://gitlab.com/unigespc/palabos/-/tags); last commit
2026-04-03 (https://gitlab.com/unigespc/palabos/-/commits/master); the changelog has a long "[unreleased]" part. "Since
October 2019, the Palabos project is maintained by the University of Geneva" (header of `src/palabos3D.h`); contact
there: Jonas Latt.

**(3) Licence: AGPL-3.0-or-later.** COPYING is the GNU Affero GPL version 3
(https://gitlab.com/unigespc/palabos/-/raw/master/COPYING); the headers say "either version 3 of the License, or (at
your option) any later version". Section 13 of the GPL-3.0 allows "to link or combine any covered work with a work
licensed under version 3 of the GNU Affero General Public License", but then the AGPL's network clause applies "to the
combination as such" (LICENSE of this repository). To keep the program purely GPL-3.0: **separate program only**, as
OpenCourant is today. Bundled: Eigen, nanoflann, sitmo, tinyxml (their licence files were not opened: NOT CONFIRMED). No
limit on commercial use or benchmarks was found.

**(4) Windows: own build.** No binaries. The README describes Visual Studio 2019 with CMake, MS-MPI and HDF5 optional
(https://gitlab.com/unigespc/palabos/-/raw/master/README.md); the project's test file builds with "Visual Studio 2019"
but has `test: off`. Issue #91 about Visual Studio 2022 was closed in 2022. Graphics card: merged in December 2025
(#124); the examples need "the Nvidia HPC SDK" and `nvc++`, whose use on Windows is NOT CONFIRMED.

**(5) Size.** Source of v2.3.0: 13,985,849 bytes packed, 1,945 files, 40,051,112 bytes unpacked (my count). Built:
unknown.

**(6) How it runs.** Like OpenLB: a compiled C++ program per case, XML parameter files, STL geometry, VTK output,
console progress. No gmsh, MED, CGNS or Exodus reader found.

**(7) What it would add here.** Nothing beyond OpenLB. Its only shear-dependent model is Carreau
(`src/complexDynamics/carreauDynamics.h`), which Elmer has too.

**(8) Second solver.** As section 1, point 8.

**(9) Benchmarks.** If it were ever taken: L1 and L4 of section 1 with the same data and the same limits, for the same
reasons.

**(10) Smallest version.** None recommended.

**(11) Risks and open points** (https://gitlab.com/unigespc/palabos/-/work_items).
- Open: #113 "Voxelizing a simple cuboid gives strange result (STL)"; #87 "Parallelism bug in
  examples/showCases/cylinder3d" (parallel and serial results differ); #122 memory leaks; #105 "No installable targets".
- NOT CONFIRMED: that the current main branch builds with Visual Studio 2022.

---

## 3. AeroSandbox (with NeuralFoil, XFOIL and AVL)

**(1) Verdict: take now, pinned to 4.3.2, and only together with a second solver.** It gives the program its first wing
study under the MIT licence, as pure Python. With its second solver OpenAeroStruct (point 8) it adds five small
packages, 23.3 MB.

**(2) Version and maintainers.** AeroSandbox 4.3.2 of 2026-12-25, last commit the same day, Peter Sharpe
(https://pypi.org/pypi/AeroSandbox/json, https://github.com/peterdsharpe/AeroSandbox/commits/master). Five releases came
out from 2026-12-23 to 2026-12-25. NeuralFoil 0.4.1 of 2026-12-24, same author (https://pypi.org/pypi/NeuralFoil/json).

**(3) Licence.**

| Part | Licence | Read at |
|---|---|---|
| AeroSandbox | MIT, "Copyright (c) 2019-2023 Peter Sharpe" | https://raw.githubusercontent.com/peterdsharpe/AeroSandbox/master/LICENSE.txt |
| NeuralFoil | MIT | https://raw.githubusercontent.com/peterdsharpe/NeuralFoil/master/LICENSE.txt |
| XFOIL | GPL-2.0-or-later | page: "released under the GNU General Public License"; source headers "either version 2 of the License, or (at your option) any later version" (https://web.mit.edu/drela/Public/web/xfoil/) |
| AVL | GPL-2.0-or-later | same wording in the page and in `src/aero.f` (https://web.mit.edu/drela/Public/web/avl/) |
| OpenAeroStruct | **Apache-2.0** by its licence file; the PyPI field says "BSD-3" (both fit GPL-3.0) | https://raw.githubusercontent.com/mdolab/OpenAeroStruct/main/LICENSE.md, https://pypi.org/pypi/openaerostruct/json |
| dill 0.4.1 / sortedcontainers 2.4.0 | BSD-3-Clause / Apache 2.0 | https://pypi.org/pypi/dill/json, https://pypi.org/pypi/sortedcontainers/json |

- **AeroSandbox contains neither XFOIL nor AVL.** It has only wrappers that start a copy the user has ("Requires AVL to
  be on your computer"). NeuralFoil is a neural network of its own, not XFOIL code, but it learned from XFOIL (point 8).
- Follows: AeroSandbox, NeuralFoil and OpenAeroStruct **may ship inside** a GPL-3.0 program; Apache's own page says
  Apache 2 software "can therefore be included in GPLv3 projects"
  (https://www.apache.org/licenses/GPL-compatibility.html). If wings count as a specialist tool under the house rule,
  the same files work as an optional download. AVL and XFOIL may ship too, best as separate programs. No binaries with
  MKL, METIS or similar are involved: the wheels are pure Python.
- **The owner must decide one thing:** the wheel holds 2,176 airfoil coordinate files from the UIUC database, whose
  pages state no licence (https://m-selig.ae.illinois.edu/ads.html). Fetching the wheel from PyPI on demand, or leaving
  those files out and drawing NACA sections by formula, avoids the question.
- No limit on commercial use or on publishing benchmarks.

**(4) Windows: yes.**

| File | Bytes | Date | Python |
|---|---|---|---|
| `aerosandbox-4.3.2-py3-none-any.whl` | 7,584,153 | 2026-12-25 | >= 3.11 |
| `neuralfoil-0.4.1-py3-none-any.whl` | 6,745,853 | 2026-12-24 | >= 3.11 |
| `openaerostruct-2.12.2-py3-none-any.whl` | 236,092 | 2026-12-02 | none stated |
| `dill-0.4.1-py3-none-any.whl` | 120,019 | 2026-01-19 | >= 3.9 |
| `sortedcontainers-2.4.0-py2.py3-none-any.whl` | 29,575 | 2021-05-16 | none stated |
| `avl352.exe` (optional third solver) | 1,793,164 | 2025-09-03 | - (https://web.mit.edu/drela/Public/web/avl/avl352.exe) |
| `XFOIL6.99.zip` (for comparison only) | 3,813,300 | 2013-12-23 | - (https://web.mit.edu/drela/Public/web/xfoil/) |

Addresses are in the JSON pages of points 2 and 3. SHA-256 of the five wheels, for pinning (read there):

    6b18aa7876e9cbd40594ab5209df1256955b7a2dbcd37bbe1d7cc40dcb72d482  aerosandbox-4.3.2-py3-none-any.whl
    594e225397468e339c0ecd2e5097deada170a0dbf15963fe6daa0239266c388e  neuralfoil-0.4.1-py3-none-any.whl
    0ca77ba702ec362b9caeb2a4acc9a83c5941279abf33fe25d05edd16152dd1e7  openaerostruct-2.12.2-py3-none-any.whl
    1e1ce33e978ae97fcfcff5638477032b801c46c7c65cf717f95fbc2248f79a9d  dill-0.4.1-py3-none-any.whl
    a163dcaede0f1c021485e957a39245190e74249897e2ae4b2aa38595db237ee0  sortedcontainers-2.4.0-py2.py3-none-any.whl

The project tests itself on Linux only (`runs-on: ubuntu-latest`, Python 3.11 and 3.14,
https://raw.githubusercontent.com/peterdsharpe/AeroSandbox/master/.github/workflows/run-pytest.yml), so our own tests
must cover Windows. Processor only; no graphics card.

**(5) Size.** 22,440,532 bytes unpacked (my calc: AeroSandbox 14,607,695 + NeuralFoil 7,327,963 + dill 371,745 +
sortedcontainers 133,129); with OpenAeroStruct (861,047) 23.3 MB. AeroSandbox's other requirements (casadi, numpy,
scipy, pandas, matplotlib, seaborn, tqdm) and OpenAeroStruct's (openmdao, numpy, scipy, matplotlib) are installed
already.

**(6) How it runs.** Python calls, no window and no mesh: a wing is a list of sections (position, chord, twist,
airfoil). `VortexLatticeMethod(...).run()`, `.run_with_stability_derivatives()` and `.get_spanwise_loads(wing)` return
numbers and arrays (lift, shear, bending moment, torque along the span). It reads AVL and XFLR5 files (since 4.3), not
gmsh or CAD. My own lattice needs 0.1 s for 32 x 8 panels per half wing and less than 1 s for 40 x 10; the packages' own
run time is NOT MEASURED. Run them in a child process to be able to stop them; an error is a Python exception.

**(7) What it would add here.** New study types; none of them has a solver today: **Wing** (lift, induced drag, moment,
neutral point, span loading, stability derivatives), then **Propeller** (blade element momentum), then **Airfoil** (lift
and drag curves). For parts of any shape the present external flow study stays the right tool.

**(8) Second solver or exact answer for every output.**

| Output | First | Check |
|---|---|---|
| Lift, lift slope, moment, neutral point, span loading | AeroSandbox lattice | OpenAeroStruct (own code, other formulation); AVL 3.52 optional; measured wing A3 |
| Induced drag | AeroSandbox, from the far wake | OpenAeroStruct, see the two traps below; exact elliptic wing A2 |
| Root shear and bending moment | AeroSandbox | integral of OpenAeroStruct's section forces |
| Stability derivatives | AeroSandbox | finite differences of OpenAeroStruct; AVL |
| Propeller thrust and power | AeroSandbox | an own blade element momentum code (0.6 s, section 6); measured propeller A4 |
| Airfoil lift and drag curves | NeuralFoil | flow solver (SU2 or OpenFOAM) and measured data. **Never XFOIL** |

- **NeuralFoil and XFOIL are not independent**: "Its learned core is trained on a broad synthetic XFoil dataset"
  (https://raw.githubusercontent.com/peterdsharpe/NeuralFoil/master/README.md). Their agreement proves nothing about the
  airfoil.
- OpenAeroStruct 2.12.2 of 2026-12-02, MDO Lab, University of Michigan (https://github.com/mdolab/OpenAeroStruct/tags):
  "It couples a vortex-lattice method (VLM) and a 6 degrees of freedom 3-dimensional spatial beam model". It could later
  also give the bending of the wing.
- **Both are lattice methods without friction or thickness.** Their agreement checks the programs, not the theory. The
  report must say so, and A3 shows the size of the theory's error: about 6 % in lift slope.
- **Two traps in comparing them (my calc, section 6).**
  *Grid.* OpenAeroStruct puts its control points in the middle of each strip (`aerodynamics/collocation_points.py`).
  With that rule "the error of a lifting line or a vortex lattice only falls with 1/N", says AeroSandbox, which places
  them as AVL does
  (https://raw.githubusercontent.com/peterdsharpe/AeroSandbox/master/aerosandbox/aerodynamics/aero_3D/spanwise_loads.py).
  My own lattice confirms it: on the wing of A1 the middle rule is still 1.5 % too high with 20 strips per half wing and
  0.8 % with 40; AeroSandbox's rule is within 0.2 % with 20. So run OpenAeroStruct with 20 and 40 strips and use
  **2·f(40) - f(20)**.
  *Drag of swept wings.* OpenAeroStruct sums the drag from the forces on the panels (`aerodynamics/lift_drag.py`),
  AeroSandbox takes it from the wake "far downstream". The two agree within 0.5 % on straight wings, but at 45° sweep
  the panel sum is 2 to 4 % lower on even grids and 6 to 12 % lower on grids refined towards the tip. So compute the
  far-wake drag from OpenAeroStruct's circulation with a few own lines, and compare that.

**(9) Benchmarks and limits, fixed now.**

*A1. Warren-12 wing (standard check of lattice codes).*
Flat wing, root chord 1.50, tip chord 0.50, half span 1.41421, leading edge swept 53.54°, area 2·√2, aspect ratio 2·√2;
moment about the root's leading edge, reference chord 1 (the average chord), Mach 0. Reference: "CL = 2.743 / rad", "CM
= -3.10 / rad" (slopes; W. H. Mason, Applied Computational Aerodynamics, chapter 6, p. 6-46,
https://archive.aoe.vt.edu/mason/Mason_f/CAtxtChap6.pdf). Grid per half wing: AeroSandbox 20 strips x 10 panels, its
cosine spacing; OpenAeroStruct 20 x 10 and 40 x 10, even spacing, extrapolated as in point 8.
**Limit: each solver within 1 % of both slopes, and within 1 % of each other.** Reason: my own lattice on these layouts
gives 2.7430 / -3.0919 and, extrapolated, 2.7477 / -3.1007: at most 0.3 % from the reference (my calc). **Judged without
the extrapolation, a correct OpenAeroStruct run with 20 strips would fail this limit** (+1.5 % and +2.1 %).

*A2. Elliptic wing (exact).*
Flat elliptic planform, aspect ratio 10, root chord 1 m, half span 3.927 m (my calc: AR·π/8), straight quarter-chord
line, 2° angle of attack. Grids as in A1, one wing section at every strip edge; the last section gets a very small
chord, not zero. Reference: "The efficiency factor e is equal to 1.0 for an elliptic distribution" with "Cdi = (Cl^2) /
(pi * AR * e)" (https://www.grc.nasa.gov/www/k-12/VirtualAero/BottleRocket/airplane/induced.html).
**Limit: e = 1.00 within 1 %, from the far wake. The lift slope is compared between the solvers only, within 2 %.**
Reason: my lattice gives e = 0.998 on AeroSandbox's layout and 1.000 extrapolated on OpenAeroStruct's, where 20 strips
alone give 1.016 (my calc). The lifting-line slope 2π/(1 + 2/AR) = 5.236 per radian is not a fair target for a lattice:
it is 3.4 % above my converged lattice (5.06) because lifting-line theory ignores the chord.

*A3. Measured swept wing, NACA Report 1208.*
Root chord 21.941 in, tip chord 9.873 in, half span 63.630 in, quarter-chord line swept 45°, no twist, NACA 63₁A012
sections, aspect ratio 8.02; Reynolds number 4.0e6 on the mean chord of 16.672 in, Mach 0.19. Measured: "The
experimental lift-curve slope determined from both force and pressure measurements is 0.069 per degree through zero
lift", up to about 5° (https://ntrs.nasa.gov/api/citations/19930092218/downloads/19930092218.pdf, p. 1182). Measured
load shape c_l·c/(C_L·mean chord) at 4.7°, stations 0 / 3 / 10 / 30 / 55 / 75 / 90 / 96 % of the half span: 1.06 / 1.08
/ 1.15 / 1.15 / 1.08 / 0.92 / 0.78 / 0.59 (my reading of its Fig. 3, about ±0.01).
**Limit, on the grids of A1: lift slope 3 to 10 % below the measured 0.069; load shape within 0.05 up to station 75 %
and within 0.10 outside; the two solvers within 2 % of each other in lift slope.** Reason: the report finds that
thin-wing methods with a good load shape "underestimate the slope by about 8 percent" and blames the airfoil's
thickness. Its values run from 0.0573 to 0.0686, most between 0.062 and 0.066. My lattice gives 0.0650 (-5.8 %) without
compressibility, which adds 0.8 % at Mach 0.19 (section 6), and misses the load shape by at most 0.03 up to 75 % and
0.07 outside (my calc). A result *at* 0.069 would be as suspicious as one at 0.060.

*A4. Measured propeller DA4002 9x4.76 (for the second step, propellers).*
Two blades, diameter 9 in, airfoil SDA1075 along the blade (coordinates: Table 4 of
https://m-selig.ae.illinois.edu/pubs/DetersAnandaSelig-2014-AIAA-2014-2151.pdf), about 5,000 rpm, sea-level air. Radius
/ R, chord / R, twist in degrees (https://m-selig.ae.illinois.edu/props/volume-2/data/da4002_9x4.76_geom.txt), 60
strips:

    0.15 0.1253 44.221 | 0.20 0.1158 41.639 | 0.25 0.1478 36.819 | 0.30 0.1731 33.254 | 0.35 0.1803 30.176 | 0.40 0.1801 26.971
    0.45 0.1799 24.301 | 0.50 0.1808 22.390 | 0.55 0.1815 20.638 | 0.60 0.1812 19.079 | 0.65 0.1812 17.795 | 0.70 0.1811 16.653
    0.75 0.1808 15.719 | 0.80 0.1813 14.945 | 0.85 0.1815 14.224 | 0.90 0.1812 13.675 | 0.95 0.1493 11.870 | 1.00 0.0045  8.130

Measured, advance ratio J / C_T / C_P: 0 / 0.1123 / 0.0506 (static, 4,937 rpm); 0.248 / 0.0856 / 0.0474; 0.376 / 0.0665
/ 0.0426 (same folder: `da4002_9x4.76_static_1120ga.txt`, `da4002_9x4.76_1112ga_5038.txt`).
**Limit: C_T and C_P within 15 % at these three points; AeroSandbox and the own code within 3 % of each other with the
same airfoil curves.** Reason: the paper finds the made blades' twist "about 1 to 2 deg larger than the designed twist",
and AeroSandbox's own test allows 13 % here. Its documentation gives, over 77 propellers of the same database, a "median
error of thrust and power is 8%, and 1 point in 10 is off by more than 21%". Points beyond J = 0.45 are not judged,
because thrust falls towards zero there.

*Data kept for the later airfoil step: NACA 0012 at Reynolds number 6e6, Mach 0.15, boundary layer tripped at 5 %
chord.* Measured (Ladson, NASA TM 4074; three grit sizes): lift 1.0707 / 1.0775 / 1.0809 at 10.12 / 10.10 / 10.18°, drag
0.01201 / 0.01175 / 0.01165; drag near 0° 0.0080 to 0.0081
(https://tmbwg.github.io/turbmodels/NACA0012_validation/CLCD_Ladson_expdata.dat). Three NASA-listed flow codes with the
SST model: lift 1.0765 to 1.0840 and drag 0.01236 to 0.01253 at 10°
(https://tmbwg.github.io/turbmodels/naca0012_val_sst.html). Limits for that step: lift 1.07 within 4 %, drag within
10 %, because the codes and tests differ by about 2 % and 7 % among themselves.

**(10) Smallest useful first version: "Wing".**
- Inputs: table of sections (position, chord, twist, dihedral, NACA number or coordinate file), speed, air, angle of
  attack or wanted lift, reference point.
- Outputs: lift, induced drag, pitching moment, neutral point, span loading, root shear and bending moment, lift slope,
  static derivatives; a 3-D view of the wing with the loading. Friction drag only as an estimate marked "not
  cross-checked".
- Cross-check in the study, for every wing the user enters: lift within 2 %, neutral point within 2 % of the mean chord,
  root bending moment within 3 %, induced drag at equal lift within 3 %. Reason: on the wings of A1 to A3 my lattice on
  the two layouts differs by at most 0.4 % in lift, 0.5 % of the mean chord in the neutral point, 0.3 % in the arm of
  the bending moment and 0.5 % in induced drag at equal lift (my calc); the rest is room for tails and winglets.
- Refuse: Mach above 0.6; section lift above the estimated stall limit; aspect ratio below 2 (my choice: strong edge
  vortices are not in the method); wings that overlap in one plane; fuselages; supersonic flow.
- Work: 2.5 to 3.5 days: packages and licence notices 0.5, both solvers and A1 to A3 1, window and 3-D view 1, guide and
  window test 0.5. Propellers about 1.5 days more.
- Tests: my own lattice needs less than 1 s per wing; I expect both packages to stay below a minute for A1 to A3. Run
  time and memory of the packages: NOT MEASURED.

**(11) Risks, traps and open points.**
- **Results move between versions.** 4.3.0 says "**many results change**", 4.3.1 changes the build-up method again
  (https://raw.githubusercontent.com/peterdsharpe/AeroSandbox/master/CHANGELOG.md). Pin the version; run A1 to A4 at
  each update.
- 4.3.2 repaired a case in which "A NACA 4412 with 19 points had a CL of 800". Check the section input ourselves.
- Accuracy stated there for the lattice: "`CL` is within 0.3% and `CD` within 1.1% of AVL on a fine mesh" for ten wings
  without a tail. It warns when two wings overlap in one plane or leave a small gap. Its two lifting-line methods "give
  about 7% more lift than AVL": do not use them as the second solver.
- NeuralFoil outside its range "still returns an answer, but it can be wrong by orders of magnitude"; four thick wings
  came out "8% to 29% above the measurements" in maximum lift. No stall speed from it without a second source.
- Old `.asb` files "can run code" when loaded with `allow_pickle` (issue #199, closed). Never open foreign `.asb` files.
- The wheel holds instruction texts for AI agents (`aerosandbox/.agents/skills`). Leave them out of a shipped copy.
- OpenAeroStruct: right-half wings fail in the coupled bending mode (#399, open); its "D" is induced drag only (#416).
  It is "provided as is without any guaranteed support" (its README).
- NOT CONFIRMED: OpenAeroStruct with numpy 2.5 and openmdao 3.45.2 (it requires numpy >= 1.21 and openmdao >= 3.35, not
  3.40; numpy 2 support came in 2.10, #448); any published comparison of it with AVL or tests (one search found none);
  licence of the UIUC coordinates; memory use.

---

## 4. OpenVSP (with VSPAERO)

**(1) Verdict: do not take.** VSPAERO would be a third lattice / panel code for wings, at 254 MB, with a licence the FSF
does not count as free or GPL-compatible and a mesh library that forbids commercial products without a licence.
OpenAeroStruct and AVL do the same check with 0.9 and 1.8 MB. Best alternative: section 3. If a user has OpenVSP,
reading its result files later is harmless.

**(2) Version and maintainers.** 3.57.1 of 2026-11-24 (https://github.com/OpenVSP/OpenVSP/tags); six releases since the
end of September 2026. Led by Rob McDonald; started at NASA.

**(3) Licence: NASA Open Source Agreement 1.3** (https://raw.githubusercontent.com/OpenVSP/OpenVSP/main/LICENSE).
- Use, copying, changing and passing on are free of charge, with no limit on commercial use or on benchmarks.
- Who passes it on: "must be made under this Agreement" (3.A), with a copy of it, and "must also make the source code
  freely available" and say how to get it (3.A.2); a list of copyright notices must stay (3.B); no hint of endorsement
  (3.E).
- Every recipient "SHALL INDEMNIFY AND HOLD HARMLESS THE UNITED STATES GOVERNMENT, ITS CONTRACTORS AND SUBCONTRACTORS,
  AS WELL AS ANY PRIOR RECIPIENT" (4.B). Only US federal law applies (5.C). Recipients are "requested", not obliged, to
  send name and address to the agency (3.F).
- Separate program: "A Recipient may create a Larger Work by combining Subject Software with separate software not
  governed by the terms of this agreement and distribute the Larger Work as a single product" if the NASA part stays
  under this agreement (3.I); including it is not a modification (1.F). So starting `vspaero.exe` as its own program is
  allowed.
- Inside our program (its Python module loaded into ours): no. The OSI lists the licence
  (https://opensource.org/license/NASA-1.3), but the FSF calls it not free and not GPL-compatible because of clause 3.G
  ("original creation"), as quoted in https://en.wikipedia.org/wiki/NASA_Open_Source_Agreement. The FSF's own page could
  not be reached.
- **Bundled Triangle (J. Shewchuk)**: it is "copyrighted by the author and may not be sold or included in commercial
  products without a license" (https://www.cs.cmu.edu/~quake/triangle.html). The README names it
  (https://raw.githubusercontent.com/OpenVSP/OpenVSP/main/README.md); the Windows zip's `licenses` folder does not.
- Other bundled parts by the README: AngelScript, Clipper2, CMinpack, Code-Eli, delabella, Eigen3, FLTK, libIGES,
  Libxml2, OpenABF, STEPcode and more; their licences were not opened one by one (NOT CONFIRMED). The zip carries
  Microsoft's C++ and OpenMP runtime files; no MKL, MPI, METIS, SCOTCH, TetGen or UMFPACK is named in the README or in
  the file list.
- Follows: **separate program only**, and better installed by the user than shipped by us, because our users may sell
  copies of a GPL program.

**(4) Windows: yes** (https://openvsp.org/download.php), 2026-11-24: `OpenVSP-3.57.1-win64-Python3.13.zip` 131,018,653
bytes and `OpenVSP-3.57.1-win64-Python3.11.zip` 131,013,773 bytes (both under
https://openvsp.org/zips/current/windows/). None for Python 3.12, so the program could use only the executables.
Processor only.

**(5) Size.** 253,555,287 bytes unpacked, 1,116 files (my count). For wings alone: `vspscript.exe` 21,099,520 +
`vspaero.exe` 811,008 + 1.6 MB of Microsoft runtime files.

**(6) How it runs.** `vsp -script file.vspscript` or `vspscript.exe` for geometry, then `vspaero.exe` on the files it
wrote; the README names "a batch mode with no user interaction". No gmsh or CGNS input. Results are text files
(`.history`, `.lod`, `.polar`). Exit codes: NOT CONFIRMED.

**(7) What it would add here.** Adds little: a third solver for the Wing study. Panel mode with thickness and bodies
would be new, but the external flow study covers bodies with two solvers.

**(8) Second solver.** AeroSandbox and OpenAeroStruct (section 3).

**(9) Benchmarks.** A1 (Warren-12) with a limit of 2 % and A3 (NACA 1208 wing) with the limits of section 3, on grids
refined until the slope changes by less than 0.5 %. Reason for 2 %: it iterates the shape of the wake (3 "Wake
Iterations" in its own report), while the reference assumes a flat one.
**Do not use its Bertin-Smith case as a reference.** OpenVSP's report (`scripts/python/VnV/report.md` in the zip)
compares with a "theoretical approximation" of 3.433 per radian (aspect ratio 5, 45° sweep). That is a coarse lattice's
number: 4 x 1 panels per half wing give 3.444, but the converged value is 3.186, 7 % lower (my calc).

**(10) Smallest version.** None recommended. At most, later: import a `.vsp3` wing through a copy the user installed.

**(11) Risks and open points.**
- Issue #389 (open, https://github.com/OpenVSP/OpenVSP/issues/389): damping derivatives "depend on the time step"; the
  unsteady mode of 3.55.0 was found faulty and `-pstab` "still returns NaN". #398 (open): "CoreSizeFactor from the
  case file never reaches the wake vortex cores". #65 (closed): "VSPAERO solution dependent on model scale".
- The verification README in the zip admits "Panel sometimes just fails or gives 0 values for the charts" and
  "Supersonic delta wing turns out values, but they don't match with the original results."
- Its tutorial for the NACA 1208 wing (`vspaero_ex/Swept_Wing_API/README.md`) prints the mean chord 16.672 as root chord
  in the listing; the script file beside it has the right 21.941 in. Copy from the script, not from the text.
- NOT CONFIRMED: whether 3.57.1 already contains the fixes to #389.

---

## 5. OpenFAST

**(1) Verdict: take later.** Free, current, ready on Windows, with reference turbines and published results, but it
serves a special field and only part of its output can be checked by a second solver. After the Wing study, whose blade
element code is the natural partner.

**(2) Version and maintainers.** v5.0.0 of 2026-03-12 (https://github.com/OpenFAST/openfast/releases/tag/v5.0.0);
development branch last changed 2026-12-23; 5.0.1 is in preparation. Before: 4.2.1 (2026-03-10). Team at the National
Laboratory of the Rockies (formerly NREL).

**(3) Licence: Apache-2.0** (https://raw.githubusercontent.com/OpenFAST/openfast/main/LICENSE); the model files in
r-test and the IEA 15 MW repository too. **May ship inside** a GPL-3.0 program (Apache page quoted in section 3). House
rule: optional download.
- conda-forge build: MinGW-w64 with the pack's own OpenBLAS / LAPACK (BSD); no MKL.
- GitHub build: made with "Intel Fortran Essentials 2025.3.0.333" and "Microsoft Visual Studio 2022", static libraries.
  Whether MKL is inside: NOT CONFIRMED. Prefer conda-forge.
- No limit on commercial use or on publishing benchmarks.

**(4) Windows: yes.**

| File | Bytes | Date | Source |
|---|---|---|---|
| `openfast-5.0.0-h4c50d37_2.conda` (win-64) | 74,919,924 | 2026-09-19 | https://api.anaconda.org/package/conda-forge/openfast |
| `OpenFAST.exe` | 43,699,200 | 2026-03-13 | https://github.com/OpenFAST/openfast/releases/tag/v5.0.0 |
| `OpenFAST_Double_Release.exe` | 43,955,200 | 2026-05-01 | same page |
| `AeroDyn_Driver.exe` / `TurbSim.exe` | 28,586,496 / 21,796,864 | 2026-03-13 | same page |
| `DISCON.dll` (controller of the 5 MW turbine) | 515,072 | 2026-03-13 | same page |

SHA-256 of the `.conda` file: `5d833a29a88142535b234797060975e0b314ed00ba754651fe20460341c9dd44`; the release page shows
those of the `.exe` files. No Python needed. It fits the present solver pack (same conda-forge environment,
`solverstudio/core/packbuild.py`). Processor only. **The conda-forge build is single precision**
(`-DDOUBLE_PRECISION=OFF` in its recipe), and its package test only prints the help.

**(5) Size.** 243,851,870 bytes installed, 318 files (my count). Needed: `openfast.exe` 29,887,031 +
`aerodyn_driver.exe` 9,728,227 + `inflowwind_driver.exe` 1,919,044 + `turbsim.exe` 1,562,059 = 43.1 MB (my calc). Its
libraries are in the pack.

**(6) How it runs.** `openfast Input.fst`; text input files that name each other. No CAD and no mesh: blades and towers
are tables of beam properties, chord, twist and airfoil curves. Output `.out` (text) or `.outb` (binary), `.sum`,
`.lin`, optional VTK (https://openfast.readthedocs.io/en/main/source/working.html). Progress: a console line at a set
interval. Exit code 0 on success, an error level or 1 on abort (`modules/nwtc-library/src/NWTC_IO.f90`, v5.0.0).
`STEADYSTATE` runs a table of steady operating points.

**(7) What it would add here.** A new study type, **Wind turbine**: power and thrust over tip-speed ratio, steady
operating points, natural frequencies of tower and blades, later loads over time in wind.

**(8) Second solver or exact answer for every output.**

| Output | Check |
|---|---|
| Power and thrust coefficient, rigid rotor | own blade element code (section 6) or CCBlade (inside the `wisdem` 4.3.0 package, Apache-2.0, Windows build on conda-forge); measured rotor F3 |
| Natural frequencies of tower and blades | Kratos or Elmer beams (frame study of 2026-12-24; its notes say that CalculiX's beams cannot take a general section); published F2 |
| Loads and deflections over time | **no second free solver found.** QBlade-CE 2.0.9.7 runs on Windows, but "Commercial usage of QBlade requires a separate commercial license" (https://docs.qblade.org/src/license/license_ce.html): not allowed here. So these outputs would stay "not cross-checked" |

**(9) Benchmarks and limits, fixed now.**

*F1. NREL 5 MW: best power coefficient.*
Three blades, rotor diameter 126 m, hub 3 m, tilt 5°, cone 2.5°, wind 8 m/s, pitch 0°. Reference: "peak power
coefficient of 0.482 occurred at a tip-speed ratio of 7.55 and a rotor-collective blade-pitch angle of 0.0°"
(NREL/TP-500-38060, https://docs.nlr.gov/docs/fy09osti/38060.pdf). Blade and airfoil tables:
`glue-codes/openfast/5MW_Baseline` (https://github.com/OpenFAST/r-test/tree/v5.0.0). 60 blade strips in the own code.
**Limit: 0.482 within 3 %, peak at a tip-speed ratio of 7.55 within 0.5; OpenFAST and the own code within 3 % with the
same inputs.** Reason: my rigid blade element calculation without tilt and cone gives 0.4905 at 7.55 (+1.8 %); the tilt
alone lowers it to 0.485 (factor cos³ 5°), +0.6 %. The curve is flat, so its peak is a soft number: mine lies at 7.7,
and from 7.2 to 8.2 the value stays within 0.6 % of the maximum (my calc).

*F2. NREL 5 MW: natural frequencies at standstill, brake on, pitch 0°, no aerodynamic damping.*
Data: tower and blade tables `NRELOffshrBsline5MW_Onshore_ElastoDyn_Tower.dat` and `NRELOffshrBsline5MW_Blade.dat` in
the folder of F1; ready input in r-test, `5MW_Land_ModeShapes`; rotor 110,000 kg, nacelle 240,000 kg, tower 347,460 kg,
hub height 90 m, overhang 5 m (same report). Reference: Table 9-1 of the report, in Hz, FAST / ADAMS (checked on the
page image): tower fore-aft 0.3240 / 0.3195; tower side 0.3120 / 0.3164; drive-train torsion 0.6205 / 0.6094; blade
flap, asymmetric pitch 0.6675 / 0.6686; collective flap 0.6993 / 0.7019; edge pitch 1.0793 / 1.0740; edge yaw 1.0898 /
1.0877; second tower fore-aft 2.9003 / 2.8590; second tower side 2.9361 / 2.9408.
**Limit: these nine within 3 % of the FAST column.** Reason: the two published programs differ by at most 1.8 % on them
(my calc). Not judged: flap yaw (0.6664 / 0.6296) and the second flap modes (1.9337 / 1.6507, 1.9223 / 1.8558, 2.0205 /
1.9601), where they differ by 3 to 15 %. The report's reason: "the offsets of the blade section CM from the pitch axis,
higher-order modes, and tower-torsion DOFs", which ADAMS has and FAST lacks.

*F3. NREL Phase VI rotor: measured torque.*
Two blades, radius 5.029 m, S809 airfoil, 72 rpm (71.9 in the r-test case), tip pitch 3°, air 1.246 kg/m³, no yaw. Chord
and twist: Table A-1 of https://docs.nlr.gov/docs/fy02osti/29955.pdf; ready input: r-test case
`UAE_Upwind_Rigid_WRamp_PwrCurve`. Measured mean and one standard deviation: 7 m/s 800.7 N·m (655.1 to 946.4); 15 m/s
1163.8 N·m (998.7 to 1329.0)
(https://raw.githubusercontent.com/Exawind/exawind-benchmarks/main/kynema-driver/NREL_Phase_VI_Turbine/reference_data/exp_torque.dat).
**Limit: torque inside those bands (±18 % and ±14 %). Thrust is shown, not judged.** Reason: the band is the test's own
scatter. My calculation gives 824.6 (+3.0 %) and 1033.4 N·m (-11.2 %). For thrust at 7 m/s it is 13 % above the measured
1149 N, whose band is only 1.5 % (my calc). The test report calls its thrust, integrated from pressure taps from 25 % of
the span outwards, "a rough estimate"; that the 1149 N is this channel is likely but NOT CONFIRMED. In NREL's blind
comparison even unstalled power predictions ran "from 25% to 175% of measured"
(https://docs.nlr.gov/docs/fy01osti/29494.pdf).

*F4. IEA 15 MW: comparison only, no pass mark.*
Table "Rotor Performance"
(https://raw.githubusercontent.com/IEAWindSystems/IEA-15-240-RWT/master/Documentation/IEA-15-240-RWT_tabular.xlsx): at
8.7059 m/s, 6.2002 rpm, pitch 0°: aerodynamic power coefficient 0.4616, thrust 1.653 MN; at 20.03 m/s, 7.5176 rpm, pitch
17.77°: thrust 0.930 MN. It is "auto-generated from WISDEM, which uses idealized steady-state conditions". Why no limit:
my rigid blade element calculation with the project's own blade files, but without cone and prebend, gives 0.497 (0.489
with tilt) and 1.718 MN, 6 to 8 % and 3 to 4 % higher (my calc). The project says that OpenFAST users "will arrive at
different values for pitch, torque, power, thrust, etc." and "we do not recommend using the original report data"
(https://github.com/IEAWindSystems/IEA-15-240-RWT/wiki/Frequently-Asked-Questions-(FAQ)). The report's 0.489 is
therefore no target either.

**(10) Smallest useful first version.** Reference turbines NREL 5 MW, Phase VI and IEA 15 MW, or an own rotor from
tables; inputs wind speed range, speed, pitch; outputs power and thrust curves, best tip-speed ratio, natural
frequencies. Refuse: rotors without airfoil curves; yaw; floating or wave-loaded turbines; time histories and fatigue
loads as verified results. Work: 4 to 6 days (pack 0.5, writer and reader 1.5, own blade element code 0.5, beams for F2
1, window 1, guide and tests 0.5). Tests: own code 0.6 s for 21 operating points (my calc); OpenFAST run time and memory
NOT MEASURED.

**(11) Risks, traps and open points.**
- "90% of the time, errors are due to a mismatch between the OpenFAST version and the input files" (page of point 6).
  Pin program and r-test to the same tag; 5.0 changed the inputs
  (https://openfast.readthedocs.io/en/main/source/user/api_change.html).
- Linearization (needed for F2): use the double-precision program. Its reference tests support "only double precision
  builds" (https://openfast.readthedocs.io/en/main/source/testing/regression_test.html). A fault in one linearization
  term is fixed only in 5.0.1 (#3463). The project's own ideal beam gives 0.5707 / 3.5461 / 9.7639 Hz against 0.5842 /
  3.6607 / 10.2512 exact, 2 to 5 % low (r-test, `Ideal_Beam_Fixed_Free_Linear/frequencies.txt`).
- Open issues (https://github.com/OpenFAST/openfast/issues): #3427 (5.0.0 "~2.7× slower than v4.2.1" in one coupled
  case), #3456 (odd results of the IEA 15 MW with BeamDyn), #3521 (wrong first input to sub-stepped modules), #3401
  (vortex wake differs with OpenMP).
- docs.nrel.gov no longer answers; use docs.nlr.gov.
- NOT CONFIRMED: MKL in the GitHub files; run times and memory; whether the program's beam solvers can take stiffness
  that varies along a blade without new work.

---

## 6. My own calculations, for repeating

All with numpy / scipy, a few seconds at most. They are consistency checks, not test results of any tool above.

**Vortex lattice** (flat wing, horseshoe vortices at a quarter of each panel's depth, control points at three quarters,
straight wake). Three rules for the control point across a strip: *middle* (OpenAeroStruct); *AVL* (AeroSandbox, formula
in `_compute_strip_centers()` of its `spanwise_loads.py`); *inset* (middle, with a quarter strip left out at the tip).
Grids are strips x panels per half wing; "extrapolated" = 2·f(40) - f(20). Slopes per radian; e from the far wake.

| Wing | Rule and grids | Lift slope | Second value |
|---|---|---|---|
| Warren-12 | middle, even: 20 x 10 / 40 x 10 / extrapolated | 2.7841 / 2.7659 / 2.7477 | moment slope -3.1639 / -3.1323 / -3.1007 |
| Warren-12 | AVL, cosine: 10 x 10 / 20 x 10 / 40 x 10 | 2.7357 / 2.7430 / 2.7447 | moment slope -3.0811 / -3.0919 / -3.0946 |
| Warren-12 | inset, even: 12 x 4 / 24 x 8 / 32 x 10 | 2.7415 / 2.7457 / 2.7466 | moment slope -3.0780 / -3.0938 / -3.0969 |
| Elliptic, aspect ratio 10 | middle, even: 20 x 10 / 40 x 10 / extrapolated | 5.0593 / 5.0611 / 5.0628 | e 1.0162 / 1.0079 / 0.9995 |
| Elliptic, aspect ratio 10 | AVL, cosine: 10 x 10 / 20 x 10 / 40 x 10 | 5.0189 / 5.0465 / 5.0536 | e 0.9969 / 0.9983 / 0.9987 |
| NACA 1208 wing | middle, even: 20 x 10 / 40 x 10 / extrapolated | 3.7633 / 3.7435 / 3.7236 | e 0.9797 / 0.9642 / 0.9486 |
| NACA 1208 wing | AVL, cosine: 10 x 10 / 20 x 10 / 40 x 10 | 3.7049 / 3.7133 / 3.7190 | e 0.9585 / 0.9529 / 0.9510; measured slope 0.069 per degree = 3.953 |
| Aspect ratio 5, sweep 45°, constant chord | middle: 4 x 1 | 3.4442 | the book value is 3.433 |
| the same | inset, even: 4 x 1 / 16 x 4 / 32 x 8 | 3.191 / 3.188 / 3.186 | converged |

**Compressibility of the NACA 1208 wing:** ratio of the slope formula of Lowry and Polhamus, as printed in OpenVSP's
report (section 4, point 9), C_Lα = 2π AR / (2 + √(AR² (B² + tan²Λ) + 4)) with K = 1, B² = 1 - Mach² and tan Λ = 0.953
at half chord: 3.831 at Mach 0.19 against 3.801 at Mach 0 = +0.8 %.

**Load shape of the NACA 1208 wing** at 0 / 3 / 10 / 30 / 55 / 75 / 90 / 96 % of the half span: AVL rule 20 x 10: 1.08 /
1.10 / 1.13 / 1.15 / 1.06 / 0.93 / 0.73 / 0.52; middle rule 20 x 10: 1.09 / 1.09 / 1.12 / 1.14 / 1.05 / 0.92 / 0.74 /
0.56.

**Induced drag, forces on the panels / far wake** (middle rule): elliptic wing 0.998 (even), 0.995 (refined towards the
tip). NACA 1208 wing: even 0.960 (20 x 4), 0.984 (20 x 10), 0.983 (40 x 10); refined towards the tip 0.876 (20 x 4),
0.919 (20 x 10), 0.937 (40 x 10).

**Blade element momentum** (one-unknown form with Prandtl's tip and hub loss and Buhl's correction, 60 to 80 strips,
rigid, no tilt, no cone, airfoil tables of r-test and of the IEA repository):

| Rotor | Point | Result |
|---|---|---|
| NREL 5 MW, 8 m/s | tip-speed ratio 6.5 / 7 / 7.2 / 7.55 / 7.7 / 8 / 8.2 / 8.5 | power coefficient 0.4686 / 0.4848 / 0.4880 / 0.4905 / 0.4907 / 0.4895 / 0.4878 / 0.4840 |
| Phase VI | 7 m/s | torque 824.6 N·m, thrust 1301.4 N; with 20, 40, 120 strips torque 827.6, 825.3, 824.4 N·m |
| Phase VI | 15 m/s | torque 1033.4 N·m, thrust 2247.6 N |
| IEA 15 MW | 8.7059 m/s, 6.2002 rpm | power coefficient 0.4966, thrust 1.718 MN (airfoil table 02, at the root, replaced by its neighbour because the server did not deliver it) |

## 7. Suggested order and decisions

1. **Now:** Wing study with AeroSandbox and OpenAeroStruct (A1 to A3), 2.5 to 3.5 days.
2. **Now, instead of the first half of S4:** Elmer as second solver for power-law and Carreau flow (L3), about 2 days.
3. **Later:** Propeller (A4), then Wind turbine with OpenFAST (F1 to F3).
4. **Later, only if unsteady flow is wanted:** time steps in OpenFOAM first, then a lattice-Boltzmann solver: try the
   OpenLB build with the pack's GCC for half a day; if it fails, XLB with its ready Windows files.

For the owner to decide: whether S4 stays in the plan after step 2, and whether the UIUC airfoil files may be shipped
without a stated licence (otherwise they are left out).

## Appendix: what could not be read or was not done

- gnu.org and directory.fsf.org did not answer; the FSF's view of the NASA licence is taken from the Wikipedia article.
- docs.nrel.gov does not resolve; the same reports were read at docs.nlr.gov.
- The paper behind the Warren-12 values in OpenVSP's report (2016) was not opened; Mason's chapter gives the same
  values.
- NACA 1208's load shape was read from the scanned figure by eye (±0.01).
- Of QBlade only the licence and download pages were read; HAWC2's terms were not found.
- Not checked: any installation, build or run of the five tools; the licence files of Palabos' bundled libraries; the
  paywalled originals of the pipe formulas.
