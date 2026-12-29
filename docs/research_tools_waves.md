# Palace, Bempp-cl, k-Wave and gprMax: take them or not? (research, source-checked)

Compiled 2026-12-25 for the plan item S5 (Palace) and for possible new wave studies (docs/PLAN_2026-12-24.md).
Research only: nothing was installed, built or run.

**Overview**

- **gprMax 4.0.2** (radar into the ground): **take now**. Licence: may ship inside the program. Windows: yes, ready
  file. Size: 66 MB more on disk in the program's own Python, 280 MB in a Python environment of its own.
- **Bempp-cl 0.4.2** (sound around a body in open space): **take now, after a short go/no-go check**. Licence: may ship
  inside the program. Windows: yes, a plain Python file, but its makers do not test on Windows. Size: 37 MB more.
- **k-Wave, Python version 0.6.2** (ultrasound): **take later**, when version 0.7.0 is published. Licence: optional
  download; for the NVIDIA part the owner must decide. Windows: yes, ready files. Size: 355 MB, with NVIDIA 640 MB.
- **Palace 0.20.0** (radio waves, any shape): **take later**. Licence: may ship inside the program, but only our own
  build without ParMETIS and MKL. Windows: own build only. Size: about 660 MB for the one known Windows build (my calc).

These lines say what the licence allows. By the house rule all four would be optional downloads in any case.

**Results that change the plan**

1. **For S5 there is a nearer tool than Palace: EMerge 3.0.10.** It has a ready Windows file and offers most of what
   Palace would add (section 1.12). It needs the same go/no-go check as any other tool.
2. The plan lists Bempp under "No ready Windows build found" (PLAN line 79). That is not right: it is plain Python on
   PyPI, and everything it needs is already in the program's Python.
3. **The published k-Wave 0.6.2 gives wrong pressures when it uses its fast programs** (section 3.11). The repair is
   merged but not published.
4. An ultrasound study through flat layers can be verified today **without any new tool** (section 3.10, version A).
5. gmsh 5.0.0 on PyPI is marked AGPLv3+; the program's 4.15.2 is GPLv2+. Do not update before a licence decision
   (Appendix B).

**Rules used in this file** (same as docs/research_closeout_structural.md)

- Every version, date, size, licence term and reference value was read from the URL next to it, opened on 2026-12-24 or
  2026-12-25. Text in "double quotes" is quoted as the source writes it (line breaks and formatting removed).
- My own calculations are marked **(my calc)**, with the formula. Sums of file sizes are my sums.
- What an opened source did not confirm is marked **NOT CONFIRMED**.
- Pass limits are fixed here, before any run, with their reason.
- Sources that could not be read are listed in Appendix A.

**What the program uses for waves today** (read in the code)

| Study | Solvers | Code |
|---|---|---|
| Full-wave EM on any CAD shape | FEniCSx, Elmer | `modules/fullwave/fullwave.py:35` |
| RF cavity resonances | scikit-fem, FEniCSx | `modules/structural/solvers.py:16, 29` |
| Antennas (wires) | NEC-2, own wire method; openEMS as a reference | `core/solver_table.py:147-150` |
| Radio through a wall | openEMS, own 1-D FDTD, exact slab | `core/solver_table.py:150-151` |
| Acoustic modes; acoustic response | scikit-fem, FEniCSx | `modules/structural/solvers.py:16, 29` |
| Vibro-acoustics | scikit-fem, FEniCSx | `modules/structural/vibroacoustic.py:41` |

The task for this file names Elmer for vibro-acoustics. The code does not use Elmer for any sound study. There is no
study for ultrasound, for radar into the ground, or for sound scattered by a body in open space.

---

## 1. Palace

### 1.1 Verdict

**Take later.** The solver is strong and its licence fits, but there is no ready Windows program and its makers do not
support Windows. An own build needs about ten libraries. Best alternative: EMerge (section 1.12).

### 1.2 Version and maintainers

- Last release: v0.20.0, 2026-11-23; before it v0.19.0, 2026-11-03: https://github.com/awslabs/palace/releases . The
  releases carry no program files.
- Last commit on `main`: 2026-12-24: https://github.com/awslabs/palace/commits/main
- Maintainers: "developed by the Design and Simulation group in the AWS Center for Quantum Computing (CQC)":
  https://raw.githubusercontent.com/awslabs/palace/main/README.md
- Input files change between versions: "Palace versions are not fully cross-compatible, which means configuration files
  and examples from one version may not work correctly with another version.":
  https://raw.githubusercontent.com/awslabs/palace/main/docs/src/faq.md

### 1.3 Licence

- Palace: Apache-2.0: https://raw.githubusercontent.com/awslabs/palace/main/LICENSE . The Apache foundation writes:
  "Apache 2 software can therefore be included in GPLv3 projects":
  https://www.apache.org/licenses/GPL-compatibility.html
- Parts it is built with:

| Part | Licence | Read at |
|---|---|---|
| MFEM | BSD-3-Clause | https://raw.githubusercontent.com/mfem/mfem/master/LICENSE |
| hypre | Apache-2.0 or MIT | https://raw.githubusercontent.com/hypre-space/hypre/master/COPYRIGHT |
| SuperLU_DIST | BSD type | https://raw.githubusercontent.com/xiaoyeli/superlu_dist/master/License.txt |
| METIS | Apache-2.0 | https://raw.githubusercontent.com/KarypisLab/METIS/master/LICENSE |
| PETSc | BSD-2-Clause | https://gitlab.com/petsc/petsc/-/raw/main/LICENSE |
| SLEPc | BSD-2-Clause | https://gitlab.com/slepc/slepc/-/raw/main/LICENSE.md |
| ARPACK-NG | BSD | https://raw.githubusercontent.com/opencollab/arpack-ng/master/COPYING |
| libCEED | BSD-2-Clause | https://raw.githubusercontent.com/CEED/libCEED/main/LICENSE |
| GSLIB | BSD type | https://raw.githubusercontent.com/gslib/gslib/master/LICENSE |
| MUMPS (off by default) | CeCILL-C | https://api.anaconda.org/package/conda-forge/mumps-seq |
| Microsoft MPI | MIT | https://raw.githubusercontent.com/microsoft/Microsoft-MPI/master/LICENSE.txt |
| Intel MKL (only if chosen) | Intel Simplified Software License | https://pypi.org/pypi/mkl/json |
| **ParMETIS (off by default)** | **not free** | https://raw.githubusercontent.com/KarypisLab/ParMETIS/main/LICENSE |

- **ParMETIS must stay out.** Its licence says: "Other organizations are allowed to use ParMETIS only for evaluation
  purposes, and any further uses will require prior approval. The software may not be sold or redistributed without
  prior approval."
- Palace's own licence has no limit on commercial use or on publishing benchmarks.
- **Result: may ship inside a GPL-3.0 program, but only as an own build without ParMETIS and MKL.** By the house rule it
  would be an optional download, started as a separate program.

### 1.4 Windows

- **Official: no.** "We do not officially support or routinely test Palace on Windows and do not provide precompiled
  binaries for this platform." WSL is supported "on a best-effort basis" (FAQ above).
- **conda-forge: no.** There is no Palace package, and for Windows MFEM, SLEPc, SuperLU_DIST and the parallel MUMPS are
  missing: https://api.anaconda.org/package/conda-forge/mfem (same address with `slepc`, `superlu_dist`, `mumps-mpi`).
- **MSYS2: most of the libraries are ready** for native Windows programs (compiler GCC): hypre 2.33.0, SuperLU_DIST
  9.2.1, PETSc 3.26.1, SLEPc 3.26.1, MUMPS 5.9.2, ARPACK 3.9.1, LIBXSMM 2.1.0, SUNDIALS 7.5.0, Microsoft MPI 10.1.1:
  https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-petsc (same address with the other names). PETSc and SLEPc
  exist there in the form Palace needs, "MPI parallel double precision complex":
  https://raw.githubusercontent.com/msys2/MINGW-packages/master/mingw-w64-petsc/PKGBUILD
- **Trap 1:** the MSYS2 files of PETSc, SuperLU_DIST and MUMPS depend on ParMETIS (same pages). Whatever we give out
  must be built again without it.
- **Trap 2:** GCC 15.1 and 15.2 compile complex numbers wrongly on x86 processors. Palace's own Linux containers gave
  wrong results because of this. Use "GCC 14, or 15.3 and later":
  https://raw.githubusercontent.com/awslabs/palace/main/CHANGELOG.md . MSYS2 has 16.2.0 today, but a library that was
  compiled earlier with a bad version keeps the error: https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-gcc
- **Still to build:** Palace itself, plus its own copies of three libraries. It "always configures and builds its own
  installation of MFEM", and "will always build its own installation of" libCEED and GSLIB:
  https://raw.githubusercontent.com/awslabs/palace/main/docs/src/install.md . The makefiles of libCEED and GSLIB do not
  mention Windows: https://raw.githubusercontent.com/CEED/libCEED/main/Makefile and
  https://raw.githubusercontent.com/gslib/gslib/master/Makefile
- **Has somebody done it?** With Visual Studio, yes: the company WelSim built Palace 0.15 on Windows 11 with Intel
  Fortran, Intel MKL and ARPACK in place of SLEPc. "Compiling libCEED is the most challenging part of the entire task
  because libCEED does not provide CMake configuration files", and Visual Studio's C dialect made "extensive manual
  modifications to the source files" necessary:
  https://getwelsim.blogspot.com/2025/12/compile-open-source-electromagnetic.html . Their `palace.exe` (17.3 MB,
  2026-12-03): https://github.com/WelSimLLC/palace/releases . It changes 82 files of Palace and shows no test results,
  so it is not usable here. With MSYS2 (GCC and make, so without both obstacles named above) nobody was found who has
  done it: **NOT CONFIRMED**.
- Tools needed: CMake 3.27, a C++20 compiler, C, MPI, BLAS/LAPACK (install page above).
- Processor: 64-bit, several processes through MPI. A graphics card is optional.

### 1.5 Size

- No official figure. The one known Windows build needs about **660 MB (my calc)**: WelSim's program 17.3 MB + MKL 584.8
  MB + Intel OpenMP 55.4 MB + TBB 1.0 MB on disk (PyPI files `mkl` 2026.3.0, `intel-openmp` 2026.3.0, `tbb` 2023.3.0).
- Our own build with OpenBLAS instead of MKL should be much smaller: **NOT CONFIRMED**.

### 1.6 Running without a window

- Command: `palace -np <processes> config.json`; one JSON file holds all settings; `--dry-run` only checks it. The
  `palace` command is a shell script, so on Windows the program file behind it must be started directly:
  https://raw.githubusercontent.com/awslabs/palace/main/docs/src/run.md
- Meshes: Gmsh 2.2 and 4.1, VTK, CUBIT ("Genesis"), NETGEN: https://mfem.org/mesh-formats/ ; also Nastran and COMSOL:
  https://raw.githubusercontent.com/awslabs/palace/main/docs/src/guide/model.md . MED and CGNS are not named there.
- Results: text tables (CSV) for frequencies, S-parameters, capacitances, far field and radar cross-section; fields as
  ParaView files. Progress: log on the screen. Stopping: end the processes we started.
- Exit code: 0 on success, 1 for a wrong call: https://raw.githubusercontent.com/awslabs/palace/main/palace/main.cpp .
  Other errors stop through MFEM's abort; the exact number is **NOT CONFIRMED**.

### 1.7 What it would add here

- **No new study.** A third solver for "Full-wave EM on any CAD shape" (today FEniCSx and Elmer). All three are finite
  element programs, so Palace is an independent program but not an independent method.
- New abilities: ports of any cross-section (microstrip lines), lumped ports, absorbing layers (PML), thin metal sheets,
  automatic mesh refinement, larger models. Today the study has rectangular and coaxial ports only, a first-order
  absorbing boundary, and refuses thin sheets inside the air (docs/research_fullwave.md).
- For "RF cavity resonances" it **adds little**: this study and the full-wave study already cover closed resonators.

### 1.8 Second solver or exact answer for every output

| Output | Checked by |
|---|---|
| Resonance frequency, Q | exact cylinder and box; FEniCSx, Elmer |
| S-parameters, rectangular or coaxial port | FEniCSx, Elmer |
| S-parameters, microstrip port | openEMS; measured patch antenna (PA3) |
| Radar cross-section | exact Mie series; FEniCSx, Elmer |
| Far field, gain | NEC-2 for wires; openEMS |

### 1.9 Benchmarks

**PA1. Filled cylinder resonator with lossy walls**

- Source: Palace example "cylinder", formulas from Pozar:
  https://raw.githubusercontent.com/awslabs/palace/main/docs/src/examples/cylinder.md
- Data: radius 27.4 mm, height 54.8 mm; filling with relative permittivity 2.08 and loss tangent 0.0004; wall
  resistance 0.0184 ohm per square.
- Mesh: curved (second-order) elements. Flat ones make the radius too small and the frequency too high.
- Reference (my calc with the formulas quoted there): TM010 **2.903636 GHz**; TE111 **2.922197 GHz**, Q **2072.3**;
  TM011 **3.468175 GHz**; TE011 **5.000146 GHz**, Q **2304.1**. The page prints the same frequencies to 0.0011 %, which
  is the uncertainty.
- Palace printed 2.903862, 2.922328 and 5.000483 GHz, Q 2072.25 and 2304.04.
- **Pass limit: frequency 0.5 %, Q 2 %.** Reason: Palace's published errors are below 0.01 % in both; the limits leave
  room for a coarser mesh and are tighter than the study's own limits between solvers (1 % and 5 %, `fullwave.py:43`).

**PA2. Metal sphere with a lossy coating, radar cross-section**

- Source: Palace example: https://raw.githubusercontent.com/awslabs/palace/main/docs/src/examples/rcs_coated_sphere.md
- Data: perfectly conducting core, radius 50 mm; coating to 75 mm with relative permittivity 4, relative permeability 2
  and conductivity 0.5 S/m; plane wave, 600 MHz.
- Mesh: elements of a tenth of the wavelength in air, 12.5 mm in the coating, third-order; cubes of half-side 0.1 m
  (source), 0.18 m (far field) and 0.3 m (outer boundary). "The simulation takes less than a minute on a few processes."
- Reference: exact Mie series, seen from the source **-15.336 dBsm** (my calc); the page prints -15.34 dBsm for the
  series and -15.46 dBsm for Palace. Same sphere, bare metal, radius 75 mm: **-12.093 dBsm** (my calc).
- **Pass limit: 0.25 dB.** Reason: the limit already fixed for this output (`fullwave.py:44`); twice the 0.12 dB that
  Palace's small example box misses.

**PA3. Patch antenna fed by a line, measured (Sheen 1990)**

- Source: https://raw.githubusercontent.com/awslabs/palace/main/docs/src/examples/patch_antenna.md ; measured curve as
  numbers: https://raw.githubusercontent.com/awslabs/palace/main/examples/patch_antenna/sheen1990_s11.csv
- Data: metal patch 12.45 mm x 16 mm on a sheet 0.794 mm thick, relative permittivity 2.2, metal plane below; feed line
  2.46 mm wide, 20 mm long, on the 12.45 mm edge, 2.09 mm from the patch corner.
- Mesh: 16,318 tetrahedra, 111,318 unknowns, 11 s on 16 processes; 6 mm of air around the metal.
- Reference: first dip of the reflection, measured at **7.45 GHz** (read from the printed curve to 0.03 GHz). Computed:
  7.49 GHz (Sheen), 7.50 GHz (Palace), 7.57 GHz (Palace, mesh converged).
- **Pass limit: 3 % on the first dip.** Reason: 0.4 % reading error + 1.7 % by which the converged model lies above the
  measurement (it has no connector, no losses and an endless sheet) = 2.1 %, rounded up. The depth is shown, not judged:
  measured -15.0 dB, computed -17.8 to -25.9 dB.

### 1.10 Smallest useful first version

- First the Windows build, as a job of its own: MSYS2 compiler, Microsoft MPI, OpenBLAS, SuperLU_DIST and ARPACK built
  without ParMETIS. Go on only if PA1 and PA2 pass.
- Then an adapter for the existing study: same gmsh mesh with numbered groups, JSON written by us, CSV read back.
- Inputs: as today, plus microstrip ports. Outputs: S-parameters, resonances with Q, far field, radar cross-section.
- Refuse: models whose memory need cannot be met. Palace gives no forecast: "we don't have a good way to estimate memory
  required to complete a run, we can only measure it": https://github.com/awslabs/palace/issues/964
- Tests: PA1 and PA2 take seconds to a minute by the figures above. The dipole antenna example needs "approximately 6
  GBs of RAM": https://raw.githubusercontent.com/awslabs/palace/main/docs/src/examples/antenna.md . Memory of PA1 to PA3
  is **NOT CONFIRMED**.

### 1.11 Risks and open points

- Windows "is not one of our key targets": https://github.com/awslabs/palace/issues/572 . Every new version may break an
  own build.
- Memory can surprise: one user saw a peak of 220 GB (issue 964).
- An own build can be wrong without any message (trap 2 in section 1.4), so PA1 to PA3 are the entry test of every
  build.
- NOT CONFIRMED: build with MSYS2; size with OpenBLAS; exit codes of failed runs; memory of the benchmarks.

### 1.12 The alternative: EMerge 3.0.10

Read only far enough to compare it. It is the better first try for S5.

- **What:** a finite element program for radio waves in Python with compiled Rust parts: wave ports of any
  cross-section, lumped ports, absorbing layers, automatic mesh refinement, scattering, far field, STEP import:
  https://pypi.org/project/emerge/ and https://raw.githubusercontent.com/FennisRobert/EMerge/main/CHANGELOG.md
- **Windows: yes.** `emerge-3.0.10-cp310-abi3-win_amd64.whl`, 1,960,110 bytes, 2026-11-19, Python 3.10 to 3.13:
  https://pypi.org/pypi/emerge/json
- **Licence:** "either version 2 of the License, or (at your option) any later version" of the GPL:
  https://raw.githubusercontent.com/FennisRobert/EMerge/main/src/emerge/__init__.py . Its equation solvers SPARTA and
  CORVID are AGPL-3.0-or-later (https://pypi.org/pypi/sparta-solver/json , https://pypi.org/pypi/corvid-solver/json ).
  GPL version 3, section 13, allows this mix: "you have permission to link or combine any covered work with a work
  licensed under version 3 of the GNU Affero General Public License into a single combined work":
  https://raw.githubusercontent.com/gprMax/gprMax/master/LICENSE . EMerge also asks for Intel MKL, which is closed: the
  user must fetch it himself from PyPI, or it is left out. That EMerge runs without it is **NOT CONFIRMED**.
- **Size (my sum of the PyPI files):** 423 MB download, 1,349 MB on disk; MKL is 585 MB of that, VTK 307 MB, gmsh 154
  MB. It needs its own Python environment: it asks for numpy below 2.5 and its helper `emsutil` for numpy below 2.3; the
  program has 2.5.5.
- **Evidence:** its tests compare waveguides with the exact answer, but they select an equation solver (AASDS) that is
  installed only on macOS: https://raw.githubusercontent.com/FennisRobert/EMerge/main/tests/test_reference.py . The
  only workflow found builds the releases; it runs no tests. One maintainer; 131 releases since 2025-07-30, with large
  changes of the interface in version 3.
- **Same method** as FEniCSx, Elmer and Palace (second-order edge elements), so it is one more program, not one more
  method.
- **Go/no-go:** PA1, PA2 and PA3 with the limits above, on Windows, fixed version.

---

## 2. Bempp-cl

### 2.1 Verdict

**Take now, after a short go/no-go check.** It brings sound in open space with a method that is truly different from the
program's finite elements, under a free licence, for 37 MB. The check comes first because nobody tests it on Windows:
its own unit tests (`python -m pytest test/unit`) and benchmark BE1 must pass with the program's numpy 2.5.5 and numba
0.68.1. If they do not, the best alternative is NumCalc (section 2.11).

### 2.2 Version and maintainers

- Last release: 0.4.2, 2025-04-01: https://pypi.org/pypi/bempp-cl/json
- Last commit: 2025-11-17, so **no change for 13 months**: https://github.com/bempp/bempp-cl/commits/main
- Maintainers: Timo Betcke and Matthew Scroggs: https://github.com/bempp/bempp-cl
- A successor in Rust, `bempp-rs`, was last changed on 2024-12-29 and is not a replacement yet:
  https://github.com/bempp/bempp-rs
- Because it is plain Python under a free licence, we could carry small repairs ourselves.

### 2.3 Licence

- MIT: https://raw.githubusercontent.com/bempp/bempp-cl/main/LICENSE . No limit on commercial use or on publishing
  benchmarks.
- The file on PyPI holds Python code, OpenCL source text and one data table. No MKL, MPI, METIS, Triangle, TetGen or
  UMFPACK. numpy, scipy, numba, llvmlite and meshio are already in the program (`requirements.txt`).
- **Result: may ship inside a GPL-3.0 program.** Leave out Intel's OpenCL runtime, which has a closed licence.

### 2.4 Windows

- **Ready file:** `bempp_cl-0.4.2-py3-none-any.whl`, 33,926,800 bytes, 2025-04-01, Python 3.8 or newer, same file for
  every system: https://pypi.org/pypi/bempp-cl/json . conda-forge has Linux and macOS only:
  https://api.anaconda.org/package/conda-forge/bempp-cl
- **What works on Windows today: the Numba part**, on the processor. The code chooses it by itself when no OpenCL
  processor driver is found: https://raw.githubusercontent.com/bempp/bempp-cl/main/bempp_cl/api/__init__.py . The
  project says: "Bempp can be installed on any Windows, Mac or Linux system with Python 3.7+.", but also "Please note
  that this installs only a slow base environment.": https://bempp.com/installation.html
- **Reports from Windows users:** `pip install` worked on Windows 11 in 2024 with one warning about gmsh, and the
  answer was to "just ignore the Gmsh warning": https://bempp.discourse.group/t/288 . We hand over the mesh ourselves,
  so the gmsh part is not needed. A Windows program that uses Bempp-cl appears in
  https://github.com/bempp/bempp-cl/issues/231
- **OpenCL is not needed.** With Intel's OpenCL driver a Windows user called it "extremely faster than Numba"
  (2023): https://bempp.discourse.group/t/165 . The project itself warns of crashes with the conda version of the free
  driver pocl (installation page above).
- **Speed:** "Numba is five times slower for single precision and still around three times slower for double precision
  than PoCL.": https://www.mscroggs.co.uk/papers/2021-cise.pdf
- **Tests of the project** run on Linux only:
  https://raw.githubusercontent.com/bempp/bempp-cl/main/.github/workflows/run-tests.yml
- With the program's numba 0.68.1 and numpy 2.5.5: **NOT CONFIRMED**, but the signs are good. A user's tests failed with
  numpy 2.4.0 and passed after an update of numba "from 0.61 to 0.63" (January 2026):
  https://github.com/bempp/bempp-cl/issues/235 . I searched all 75 Python files for names that numpy has removed. One
  hit: `_np.int` in `remote_operator.py`, line 272, a part we would not use. It asks for no fixed versions.
- No graphics card needed. "The Numba implementation only supports CPU computations." (topic 288 above).

### 2.5 Size

- In the program's Python: 36.8 MB on disk, 35.6 MB of it one table of ready-made spheres. In a Python environment of
  its own: 130 MB download, 327 MB on disk, without Python itself (my sums of the PyPI files).

### 2.6 Running without a window

- A Python library, no program. We would start our own small script as a separate process, as for the other solvers.
- Mesh: triangles of the closed surface, handed over as arrays or read through meshio (gmsh, VTK and others). "Bempp-cl
  currently only supports flat triangle based surface meshes.":
  https://raw.githubusercontent.com/bempp/bempp-cl/main/joss/paper.md
- Results: arrays (pressure on the surface, at any points outside, far field). Progress: our script reports matrix by
  matrix and each solver step. Stopping and exit code: our own process.

### 2.7 What it would add here

- **New study: sound around a rigid or vibrating body in open space.** Sound radiated by a part with known surface
  motion, and sound scattered by a part. Results: level at points, direction pattern, radiated power, target strength.
- Today only the vibro-acoustic study has sound radiating outwards. It needs an elastic part, fills the air around it
  with elements, and ends the air with a first-order radiation condition. Bempp needs only the surface.
- **An independent second method** for the radiated sound of the vibro-acoustic study (today two finite element
  programs with the same boundary condition).
- Radar cross-section as a third solver later: possible, but the memory need is high
  (https://github.com/bempp/bempp-cl/issues/190 ).

### 2.8 Second solver or exact answer for every output

| Output | Checked by |
|---|---|
| Pressure on the surface and in the air | exact sphere series; FEM with a radiation boundary (scikit-fem, FEniCSx) |
| Direction pattern | exact sphere series; FEM |
| Radiated power | exact pulsating sphere; FEM |
| Target strength | exact sphere series; FEM |

### 2.9 Benchmarks

**BE1. Plane wave on a rigid sphere**

- Source with the formula and the data: COMSOL model "Spherical Scatterer: BEM Benchmark" (read as a published document;
  that program was not used):
  https://doc.comsol.com/6.4/doc/com.comsol.help.models.aco.spherical_scatterer_bem_benchmark/models.aco.spherical_scatterer_bem_benchmark.pdf
- Data: radius 1 m; sound speed 343 m/s; density 1.225 kg/m3; wave of amplitude 1 along +x.
- Exact series (sphere at the origin, angle from +x, h_n = spherical Hankel function of the first kind):
  `p_s = - sum over n of i^n (2n+1) [j_n'(kR) / h_n'(kR)] P_n(cos angle) h_n(kr)`
- Reference values **(my calc from this series)**; in the first five rows the full pressure, then the scattered part:

| Place | 171.5 Hz (kR = pi) | 200 Hz | 500 Hz |
|---|---|---|---|
| x = -1 m (front, on the surface) | 1.7998 | 1.8057 | 1.9474 |
| x = +1 m (back, on the surface) | 1.1525 | 1.1543 | 1.0643 |
| x = -2 m | 1.2710 | 1.2502 | 1.2746 |
| x = +2 m | 1.1889 | 1.2074 | 1.3024 |
| y = 2 m | 1.0236 | 0.9343 | 1.2267 |
| scattered, 10 m back | 0.04334 | 0.05454 | 0.05046 |
| scattered, 10 m to the side | 0.03230 | 0.04501 | 0.04365 |
| scattered, 10 m forward | 0.11397 | 0.13866 | 0.41568 |
| target strength, dB re 1 m | -8.068 | -5.448 | -6.664 |

- 171.5 Hz is chosen on purpose: there the inside of the sphere resonates and a simple boundary element equation fails.
  A combined equation (Burton-Miller) must pass.
- Check of the series (my calc): at kR = 0.1 it gives 0.008291, the long-wave formula 5/6 (kR)^2 gives 0.008333.
- Mesh: 8,192 triangles (edge about 0.060 R, 11 per wavelength at 500 Hz); 2,048 are enough at 171.5 and 200 Hz.
- **Pass limit: 1 % at every place, 0.1 dB in target strength.** Reason: the published mean error of Bempp with Numba on
  a rigid sphere is 0.043, 0.0093, 0.0021 and 0.0005 with 128, 512, 2,048 and 8,192 triangles (figure 1 of
  https://arxiv.org/pdf/2604.21431 , read from its drawing data; I take the incoming wave as 1, the paper does not say).
  1 % is five times the value at 2,048, because single points are worse than the mean.

**BE2. Pulsating sphere**

- Data: same sphere and air; the whole surface moves in and out with 1 mm/s (amplitude). Levels: effective values, re
  20 uPa and 1 pW.
- Exact: `|p| = rho c v kR / sqrt(1 + (kR)^2)` on the surface; `W = 2 pi R^2 rho c v^2 (kR)^2 / (1 + (kR)^2)`

| Frequency | Pressure on the surface | Radiated power |
|---|---|---|
| 50 Hz | 0.28380 Pa (80.03 dB) | 1.2044 mW (90.81 dB) |
| 171.5 Hz | 0.40038 Pa (83.02 dB) | 2.3972 mW (93.80 dB) |
| 500 Hz | 0.41769 Pa (83.39 dB) | 2.6089 mW (94.17 dB) |

- **Pass limit: 1 % in pressure and in power.** Reason: as BE1. The power goes with the pressure here, because the
  velocity is given.

**BE3. Two published shapes with edges (agreement of two solvers)**

- "Cat's eye": sphere of radius 1.0 m with one eighth cut out; the round part moves with 1 m/s, the three flat faces are
  rigid; air 1.3 kg/m3, 340 m/s: https://doi.org/10.5281/zenodo.8419871 (CC BY 4.0). Points: -2R/sqrt(3) (1,1,1),
  -10R/sqrt(3) (1,1,1), R/20 (10,10,1).
- "Radiatterer": block 2.5 m x 2.0 m x 1.7 m with 21 cut-outs, all faces moving with 1 mm/s, same air; table of the
  cut-outs and six points: https://doi.org/10.5281/zenodo.8419879 (CC BY 4.0).
- The published results are curves without a table, so they are only a check by eye.
- **Pass limit: 2 % between Bempp and finite elements at 100, 200 and 300 Hz.** Reason: the program's limit for driven
  sound (`structural/solvers.py:413`). No exact answer exists, so this is supporting evidence, not proof.

### 2.10 Smallest useful first version

- Inputs: one closed CAD body; air or water (sound speed, density); up to 20 frequencies; either normal velocity on
  chosen faces, or a plane wave with its direction.
- Outputs: level on the surface and on a plane, direction pattern, radiated power, target strength.
- Refuse: open or very thin shells; fewer than 6 triangles per wavelength; models above 10,000 unknowns; several bodies;
  sound absorption in the medium; flexible parts (these belong to the vibro-acoustic study).
- Parts of the work: worker script with the Burton-Miller equation; closed surface mesh from gmsh; second solver as
  finite elements in an air ball with the radiation boundary that the vibro-acoustic study already has; benchmarks;
  page and window test; guide.
- Memory (my calc, unknowns squared x 16 bytes for one matrix; two matrices are needed): 2,048 triangles 17 MB; 8,192
  triangles 269 MB; 20,000 triangles 1.6 GB. With 8 triangles per wavelength this reaches kR of about 7, 13 and 21.
- Run time: published for one frequency with Numba on a fast processor (AMD Ryzen AI Max+ 395), with the pressure at 2
  million points: 3.6 s with 512, 12 s with 2,048 and 55 s with 8,192 triangles (figure 3 of the same paper, read from
  its drawing data). On Windows: **NOT CONFIRMED**.

### 2.11 Risks and open points

- Upkeep has stopped for now (section 2.2). A report of very slow runs with 20,000 triangles (radio waves, fast method)
  has had no answer since April 2026: https://github.com/bempp/bempp-cl/issues/236
- New numpy versions have broken it before (issue 235 in section 2.4). Fix the versions of numpy and numba.
- The error grows with the frequency. Published mean errors: 0.002 at k = 10, 0.007 at 20 and 0.14 at 40 1/m (figure 2
  of the paper in BE1; mesh and radius not stated). Hence the limit of 6 triangles per wavelength.
- The first run compiles the kernels and is slow. Numba uses all processor cores unless limited (`NUMBA_NUM_THREADS`).
- The authors "recommend using Numba for operator assembly only as a fallback if no OpenCL runtime is available" (paper
  in section 2.4). That is about speed, not accuracy.
- **Alternative NumCalc** (part of Mesh2HRTF 1.3.0, 2026-03-20): boundary elements for sound with the Burton-Miller
  equation and a fast method for large meshes; licence EUPL-1.2, whose list of compatible licences names the GPL v. 3:
  https://github.com/Any2HRTF/Mesh2HRTF . Source only, no Windows program, so an own build. Published accuracy: within
  0.34 dB for a sphere with 5,120 elements: https://arxiv.org/pdf/2312.00005
- NOT CONFIRMED: working with numpy 2.5.5 and numba 0.68.1 on Windows; run times.

---

## 3. k-Wave (Python version and programs)

### 3.1 Verdict

**Take later: when k-wave-python 0.7.0 is on PyPI.** It is free, very active, has ready Windows files, and in a large
published comparison it was among the closest to the exact solution (section 3.9). But the published version 0.6.2
returns wrong pressures from its fast programs. Best alternative until then: the two own methods in section 3.10,
version A.

### 3.2 Version and maintainers

- Python package: last stable release 0.6.2, 2026-05-18; pre-release 0.6.3rc1, 2026-06-21:
  https://pypi.org/pypi/k-wave-python/json . Checked again on 2026-12-25.
- Version 0.7.0 was merged on 2026-12-23, but: "This PR does not tag or publish the release.":
  https://github.com/waltsims/k-wave-python/pull/835
- Last commit: 2026-12-24: https://github.com/waltsims/k-wave-python/commits/master . Very active.
- Fast programs (C++): v1.4.2, 2026-06-21: https://github.com/waltsims/kspacefirstorder-unified/releases/tag/v1.4.2
- Maintainers: Walter Simson, Farid Yagubbayli, David Sinden: https://github.com/waltsims/k-wave-python . The original
  MATLAB version comes from University College London and Brno: http://www.k-wave.org

### 3.3 Licence

- Python package: the licence file is the LGPL-3.0 text
  (https://raw.githubusercontent.com/waltsims/k-wave-python/master/LICENSE ), while its citation entry says "GPL-3.0"
  (https://raw.githubusercontent.com/waltsims/k-wave-python/master/docs/README.md ). Both fit a GPL-3.0 program.
- C++ programs: LGPL, version 3 or later. "Essentially, anyone can use the software for any purpose (commercial or
  non-commercial)": https://raw.githubusercontent.com/waltsims/kspacefirstorder-unified/main/LICENSE.md
- Files that come with the Windows programs:

| Part | Licence | Read at |
|---|---|---|
| FFTW | GPL | https://www.fftw.org/faq/section1.html |
| HDF5 | BSD-3-Clause | https://raw.githubusercontent.com/HDFGroup/hdf5/develop/LICENSE |
| libaec (`aec`, `szip`) | BSD type | https://raw.githubusercontent.com/MathisRosenhauer/libaec/master/LICENSE.txt |
| zlib | zlib licence | https://raw.githubusercontent.com/madler/zlib/develop/LICENSE |
| Microsoft runtime files | "you may copy and distribute with your program" | https://learn.microsoft.com/en-us/visualstudio/releases/2022/redistribution |
| **NVIDIA `cufft64_12.dll`, `cudart64_13.dll`** | **NVIDIA CUDA licence, closed** | https://docs.nvidia.com/cuda/eula/index.html |

- NVIDIA lists both files among those that "may be distributed with applications developed by you", but also writes:
  "You may not use the SDK in any manner that would cause it to become subject to an open source software license." No
  limit on publishing benchmarks was found there.
- **Result: optional download as a whole.** The processor part alone may ship inside a GPL-3.0 program. **For the NVIDIA
  part the owner must decide**; simplest is that the user fetches it himself from the k-Wave release page.

### 3.4 Windows

- **Ready files, official.** `k_wave_python-0.6.2-py3-none-any.whl`, 224,594 bytes, 2026-05-18, Python 3.10 or newer.
  From the v1.4.2 page above: `kspaceFirstOrder-OMP-windows.exe` 1.49 MB (processor),
  `kspaceFirstOrder-CUDA-windows.exe` 14.2 MB, `cufft64_12.dll` 271 MB, `cudart64_13.dll` 460 KB, and 19 smaller
  library files.
- The Python package is tested automatically on Windows with Python 3.10 to 3.13:
  https://raw.githubusercontent.com/waltsims/k-wave-python/master/.github/workflows/pytest.yml
- The Windows programs did run: the project publishes their run times on a Windows cloud machine with 8 virtual cores
  and an NVIDIA T4 (docs/README above). Automatically they are only started with `--help` after each build:
  https://raw.githubusercontent.com/waltsims/kspacefirstorder-unified/main/.github/workflows/ci-multi-platform.yml . A
  published check of their results on Windows was not found; the request for one shows none:
  https://github.com/waltsims/k-wave-python/issues/759
- Graphics card: optional; NVIDIA "compute capability 7.5 (Turing) and newer" (docs/README above).
- `import kwave` downloads the programs from GitHub by itself. For a fixed, checked set they must be placed by us.

### 3.5 Size

- Python environment for 0.6.2: 118 MB download, 345 MB on disk, 114 MB of it OpenCV, which 0.7.0 drops. It must be
  separate: 0.6.2 asks for numpy below 2.3 and exactly scipy 1.15.3; the program has 2.5.5 and 1.18.1.
- Programs: 9.8 MB for the processor, 295 MB with the NVIDIA files. Together **355 MB or 640 MB** (my sums).
- The programs alone, called without the Python package, would need only the 9.8 MB (section 3.10, version B).

### 3.6 Running without a window

- Command: `kspaceFirstOrder-OMP.exe -i in.h5 -o out.h5 -t <threads> -r <percent>`; input and output are HDF5 files;
  the format is described in Appendix B of the manual: http://www.k-wave.org/manual/k-wave_user_manual_1.1.pdf . From
  Python: `kspaceFirstOrder(grid, medium, source, sensor, backend="cpp", device="cpu")`.
- **Meshes: none.** Everything lies on a regular grid of points; a CAD part must be turned into cells first.
- Progress: percent on the screen (`-r`). Stopping: end the process; the program can also save its state and go on later
  (`--checkpoint_interval`). Exit code: not 0 on an error; the Python part checks it:
  https://raw.githubusercontent.com/waltsims/k-wave-python/master/kwave/executor.py

### 3.7 What it would add here

- **New study: ultrasound field** of a flat or focused transducer in water, tissue, bone and other layers: pressure map,
  place and size of the focus, peak pressure; later strong (nonlinear) waves.
- The present sound studies cannot do this: they have no absorption, no time signal, and at 0.5 MHz the wavelength in
  water is 3 mm, so a 3-D finite element model would be far too large.
- Fluids only in the fast programs used here. Metal parts (ultrasonic testing) need shear waves: not in a first version.

### 3.8 Second solver or exact answer for every output

| Output | Checked by |
|---|---|
| Pressure in water | exact formulas for a bowl (O'Neil) and a flat disc |
| Pressure behind flat layers | exact layer solution (own, below) |
| Pressure behind curved layers | own finite elements, round symmetry (scikit-fem, FEniCSx) |
| Place and size of the focus | same three |
| Harmonics of a strong plane wave | exact series (Mendousse) |

### 3.9 Benchmarks

Cases KW1 to KW3 are from the comparison of eleven programs by Aubry et al. 2022: https://arxiv.org/pdf/2202.04552
(J. Acoust. Soc. Am. 152, 1003, DOI 10.1121/10.0013426). Results of all programs: https://zenodo.org/records/6020543
(CC BY 4.0, one archive of 25.3 GB; single results of 0.1 to 0.5 MB can be read out of it). Common data:

- Frequency 500 kHz, surface velocity 0.04 m/s. Transducer 1: bowl, radius of curvature 64 mm, opening 64 mm.
  Transducer 2: flat disc, diameter 20 mm. Distances are measured from the back of the bowl or from the disc.
- The source is "a distribution of free-field monopole radiators with a source pressure of 60 kPa": waves that come back
  from the bone pass through it. A transducer modelled as a hard wall gives other values.
- Materials (sound speed m/s, density kg/m3, absorption dB/cm): water 1500, 1000, 0; skin 1610, 1090, 0.2; brain 1560,
  1040, 0.3; dense bone 2800, 1850, 4; spongy bone 2300, 1700, 8. Pressure waves only.
- Mesh: 6 points per wavelength in water (0.5 mm). Every layer must be a whole number of grid steps.

**KW1. Water only**

- Exact, on the axis of the bowl: `p = rho c v |2 / (1 - z/R) sin(k (B - z) / 2)|` with `B = sqrt((z - h)^2 + a^2)`,
  `h = R - sqrt(R^2 - a^2)`, a = 32 mm; of the disc: `p = rho c v |2 sin(k (sqrt(z^2 + a^2) - z) / 2)|`, a = 10 mm. The
  bowl formula is the one in https://raw.githubusercontent.com/waltsims/k-wave-python/master/kwave/utils/mapgen.py
- Reference (my calc): bowl **1094.4 kPa at 61.9 mm**, half-pressure length 26.25 mm; disc **120.0 kPa at 32.6 mm**. The
  published reference file gives 1094.39 kPa and 120.00 kPa, k-Wave 1094.35 and 119.99 kPa.
- **Pass limit: peak pressure 1 %, place 1 mm, half-pressure length 1 mm and width 0.5 mm.** Reason: in the paper "seven
  models" stay below 1 % for the bowl; 1 mm is two grid steps, and the paper's median differences in place are below it.

**KW2. One flat layer of dense bone, 6.5 mm thick, 30 mm in front of the source, water behind it**

**KW3. Skin and skull: 26 mm water, skin 4 mm, dense bone 1.5 mm, spongy bone 4 mm, dense bone 1 mm, then brain**

- Reference: exact solution as a sum of plane waves through the layers **(my calc)**. Pressure on the axis:
  `p(z) = rho w v x integral of S(kr) T(kr) exp(i kz z) kr / kz dkr`, S = transform of the source surface, T = passage
  through the layers, `(w/c + i absorption)` in every layer. It meets the KW1 formulas to 4e-13, the closed formula for
  one layer to 5e-16, and conserves energy without absorption to 9e-16.

| Case | 40 mm | 50 mm | 60 mm | 80 mm | 100 mm | Highest pressure behind the layers |
|---|---|---|---|---|---|---|
| KW2 bowl, kPa | 186.7 | 382.5 | 398.4 | 102.3 | 45.3 | **420.5 kPa at 55.5 mm**, zone 31.5 mm x 4.65 mm |
| KW2 disc, kPa | 53.6 | 47.6 | 42.2 | 33.8 | 27.9 | falls steadily |
| KW3 bowl, kPa | 37.9 | 249.7 | 304.9 | 81.7 | 24.8 | **313.8 kPa at 57 mm**, zone 27.4 mm x 4.37 mm |
| KW3 disc, kPa | 41.8 | 36.5 | 31.4 | 23.6 | 18.3 | falls steadily |

- Published results against this exact solution (peak pressure, bowl / disc, my calc from the Zenodo files):

| Program | KW2 | KW3 |
|---|---|---|
| k-Wave | -0.33 % / +0.36 % | +0.83 % / -0.04 % |
| Stride | -0.34 % / +0.35 % | +0.94 % / +0.02 % |
| OptimUS (boundary elements, built on Bempp) | -0.95 % / +0.33 % | -1.75 % / -0.29 % |
| j-Wave | -4.41 % / -5.23 % | -4.54 % / -6.50 % |

- **Pass limit KW2: 2 %, place 1 mm.** Reason: half a grid step (0.25 mm) in the thickness of the bone alone changes the
  peak by +1.5 / -2.0 % (my calc).
- **Pass limit KW3: 3 %, place 1 mm.** Reason: a tenth of a grid step (0.05 mm) in one layer changes the peak by 0.8 to
  1.5 %; four layers together 2.2 % (root of the sum of squares, my calc). Half a step changes it by 3 to 8 % for each
  layer, so a grid that does not fit the layer faces must fail.

**KW4. Strong plane wave (only for a later, nonlinear version)**

- Source: k-Wave example with Mendousse's series:
  http://www.k-wave.org/documentation/example_na_modelling_nonlinearity.php
- Data: 1 MHz, 10 MPa, 1500 m/s, 1000 kg/m3, absorption 0.25 dB/(MHz^2 cm), nonlinearity B/A = 7.549, receiver after 15
  wavelengths (22.5 mm).
- Reference (my calc of the series; a separate numerical solution of the same equation gives the same five digits):
  harmonics 1 to 5 = **6.387, 3.031, 1.967, 1.443, 1.128 MPa**.
- **Pass limit: 3 % for harmonics 1 to 3.** Reason: the series neglects terms of the size (1 + B/2A) p / (rho c^2) =
  2.1 % (my calc).

### 3.10 Smallest useful first version

**Version A, possible now, without k-Wave.** Two own methods: the exact layer solution above, and finite elements with
round symmetry in scikit-fem and FEniCSx (the driven-sound equation they already solve, with absorption added). The
region of KW1 to KW3 needs about 52,000 unknowns at 6 elements per wavelength (my calc: 36 mm x 90 mm, 0.5 mm,
second-order triangles), so it is a small model.

- Inputs: bowl or disc (diameter, focal length), frequency, surface velocity; up to 6 flat layers with thickness and
  material. Outputs: pressure map, place, size and pressure of the focus, intensity.
- Refuse: more than about 200 wavelengths in the region; layers thinner than a sixth of a wavelength; solids with shear
  waves; peak pressures where the wave becomes nonlinear.
- Tests: KW1, KW2, KW3 with both methods. The exact solution of all cases took 11 s in a plain Python calculation.

**Version B, with k-Wave 0.7.0:** the same study in 3-D, then curved layers and CAD parts turned into cells.

- Two ways to call it: the Python package in its own environment (345 MB), or the program file alone with an input file
  that we write (9.8 MB, h5py is already in the program). The second is smaller, but then we must do correctly what
  0.6.2 did wrong.
- Memory by the manual's formula 4.1: 66 to 106 bytes per grid point (my calc). KW2 at 0.5 mm: 5.4 million points, 0.36
  to 0.57 GB, 2,241 steps.
- Time (my calc, scaled from the project's table for Windows: 157 s on 8 virtual cores and 8 s on an NVIDIA T4 for 128^3
  points and 1,000 steps): about 15 minutes on the processor, 46 s on the card. So a night test, not a quick one.

### 3.11 Risks and open points

- **Wrong pressures in 0.6.2 with `backend="cpp"`.** Signals that vary in time are not scaled: "the cpp output is the
  python output times exactly" 1 / (2 dt / (N c0 dx)), in the example a factor of 11 million:
  https://github.com/waltsims/k-wave-python/issues/785
- Sensor results come back turned and in another order (https://github.com/waltsims/k-wave-python/issues/806 ), the
  choice of results is ignored (https://github.com/waltsims/k-wave-python/issues/809 ), and final fields are cut wrongly
  (https://github.com/waltsims/k-wave-python/issues/826 ). All are named as repaired in 0.7.0 (pull request 835).
- The pure Python way of 0.6.2 is right but slow: 341 s for 64^3 points and 1,000 steps on Windows, against 18 s
  (docs/README above).
- Round symmetry is only in the older interface of the package, not in the new one.
- NOT CONFIRMED: right results of the v1.4.2 programs on Windows (only run times are published); when 0.7.0 will be
  published.

---

## 4. gprMax

### 4.1 Verdict

**Take now.** A ready Windows file for the program's Python version, the same licence family, very active, well tested,
and it brings a study that the program does not have, with exact answers to check it.

### 4.2 Version and maintainers

- Last release: 4.0.2, 2026-11-24; before it 4.0.1 (2026-10-03) and 4.0.0 (2026-09-14):
  https://pypi.org/pypi/gprMax/json and https://github.com/gprMax/gprMax/releases
- Last commit: 2026-12-23: https://github.com/gprMax/gprMax/commits/master
- Maintainers: Craig Warren, Antonis Giannopoulos, Iraklis Giannakis, Nathan Mannall, Qifeng Shen, John Hartley:
  https://raw.githubusercontent.com/gprMax/gprMax/master/AUTHORS.rst
- Version 4 is young: it "is not a bit-for-bit replacement for v3" (release notes of 4.0.x, page above).

### 4.3 Licence

- GPL, "either version 3 of the License, or (at your option) any later version" (file headers); text:
  https://raw.githubusercontent.com/gprMax/gprMax/master/LICENSE . No limit on commercial use or on publishing
  benchmarks.
- The Windows file holds gprMax's own compiled parts and Microsoft's `vcomp140.dll`, which may be passed on (Microsoft
  page in section 3.3). No MKL, MPI, METIS or CUDA.
- Extra collections have other licences. Antenna and landmine models and the STL converter: CC BY-SA 4.0, which may go
  into GPLv3 work, because "compatibility with the GPLv3 is one-way only":
  https://creativecommons.org/share-your-work/licensing-considerations/compatible-licenses/ . The human body models
  AustinMan and AustinWoman forbid passing on and are not in the file. We need none of these collections.
- **Result: may ship inside a GPL-3.0 program.**

### 4.4 Windows

- **Ready file, official:** `gprmax-4.0.2-cp312-cp312-win_amd64.whl`, 24,240,468 bytes, 2026-11-24; also for Python 3.11
  (24,220,872 bytes) and 3.13 (24,231,349 bytes): https://pypi.org/pypi/gprMax/json . conda-forge has none.
- "you do not need a C compiler, OpenMP development headers, Git or Conda to install it":
  https://raw.githubusercontent.com/gprMax/gprMax/master/README.rst
- Processor: all cores through OpenMP. Graphics card optional: CUDA needs NVIDIA's toolkit and Visual Studio's build
  tools; OpenCL needs the card's driver and one more Python package. Not for a first version.

### 4.5 Size

- In the program's Python: 27.7 MB download, **66 MB** on disk (gprMax and seven small packages; the rest is there). It
  asks for no fixed versions, so nothing conflicts with the program's packages.
- In a Python environment of its own: 101 MB download, 280 MB on disk, without Python itself (my sums).

### 4.6 Running without a window

- Command: `python -m gprMax model.in -o out.h5 -n <traces>`; or from Python `gprMax.run(...)`. The input is a text file
  of commands such as `#domain`, `#material`, `#cylinder`, `#rx`:
  https://raw.githubusercontent.com/gprMax/gprMax/master/docs/source/input_hash_cmds.rst
- **Meshes: none.** Boxes, cylinders, spheres and similar shapes, or cells from an HDF5 file. CAD parts must be turned
  into cells; gprMax has a converter for STL.
- Results: HDF5 file with the field at every receiver over time. Progress: bars on the screen, can be switched off
  (`--hide-progress-bars`). Stopping: end the process.
- Exit code: an error ends as a Python exception, so not 0. Read in the code
  (https://raw.githubusercontent.com/gprMax/gprMax/master/gprMax/gprMax.py ), not tried: **NOT CONFIRMED** by a run.
- Input files may contain Python code (`#python:` blocks). We write our own files and refuse foreign ones.

### 4.7 What it would add here

- **New study: ground radar.** Echoes of pipes, reinforcement bars, gaps and layers in soil or concrete, along a scan
  line: the picture a radar survey gives, arrival times and depths.
- Independent second or third solver for "Radio through a wall" (today openEMS and an own 1-D program) and for antennas
  close to a surface. There it **adds little** while those studies stay as they are.
- openEMS could also compute echoes, but gprMax has what the task needs ready: soil and concrete materials, rough
  ground, scan lines and a radar output.

### 4.8 Second solver or exact answer for every output

| Output | Checked by |
|---|---|
| Echo over time, rod in uniform ground | exact series (GP3) |
| Echo over time, rod below a ground surface | own 2-D finite elements, frequency by frequency (scikit-fem, FEniCSx) |
| Arrival time, depth | same; travel time by hand |
| Reflection of a layer | exact Fresnel formula (GP2) |
| 3-D cases | openEMS; exact dipole (GP1) |

The 2-D equation for this case is the one of the driven-sound study with a complex wave number, so most of the second
solver exists.

### 4.9 Benchmarks

**GP1. Small dipole in free space, 3-D**

- Source: https://raw.githubusercontent.com/gprMax/gprMax/master/docs/source/comparisons_analytical.rst ; exact formula:
  https://raw.githubusercontent.com/gprMax/gprMax/master/testing/analytical_solutions.py
- Data: box 100 mm x 100 mm x 100 mm, 1 mm cells, 3 ns; dipole along z at (50, 50, 50) mm, length 1 mm; receiver at (70,
  70, 70) mm; current = `gaussianprime` pulse, amplitude 1, 1 GHz (its peak is 3.8109e9 A, because the pulse is not
  scaled to 1).
- Reference (my calc from the formula; the grid holds each component at a slightly shifted place, given in mm):
  Ez at (70, 70, 70) **7.598e10 V/m at 1.116 ns**; Ex at (70.5, 70, 69.5) **2.397e11 V/m at 1.006 ns**; Hx at (70, 70.5,
  70) and Hy at (70.5, 70, 70) **2.253e8 A/m at 1.181 ns**.
- **Pass limit: 2 % of the peak at every time step.** Reason: gprMax publishes for this model "approximately one percent
  in the electric component parallel to the source" and less for the others; twice that.

**GP2. Reflection at a flat surface**

- Source:
  https://raw.githubusercontent.com/gprMax/gprMax/master/testing/validation/validate_plane_wave_dispersive_halfspace.py
- Data: plane wave straight onto the surface, pulse of 3 GHz, 0.5 mm cells, 40 ns; the run without the ground is
  subtracted.
- Reference: Fresnel formula (my calc). Relative permittivity 4: 0.3333 at every frequency. Concrete (6, 0.01 S/m):
  0.4208 at 0.5 GHz, 0.4204 at 1 GHz, 0.4202 at 3 and 8 GHz. Debye soil `2.5 + 4.5 / (1 + i w 80 ps)`: 0.4478, 0.4377,
  0.3746, 0.2798 at 0.5, 1, 3 and 8 GHz.
- **Pass limit: 0.01.** Reason: the limit of gprMax's own test for the largest error; its published mean errors are
  0.0003 to 0.0012. The phase is shown, not judged: half a cell in the position of the surface shifts it by 4.8 degrees
  at 8 GHz (my calc).

**GP3. Metal rod in uniform lossy ground, 2-D (the main proof for the new study)**

- Geometry of gprMax's rod example, but without the air above, because then an exact answer exists:
  https://raw.githubusercontent.com/gprMax/gprMax/master/examples/gpr/basic/cylinder_Ascan_2D.in
- Data: relative permittivity 6, conductivity 0.01 S/m everywhere; line source at (100, 170) mm, receiver at (140, 170)
  mm, metal rod of radius 10 mm at (120, 80) mm; current pulse `ricker`, 1 A, 1.5 GHz.
- Exact (my calc; addition theorem of the Hankel functions, https://dlmf.nist.gov/10.23 ):
  `E_direct = -(w mu0 I / 4) H0(k |r - rs|)`,
  `E_echo = +(w mu0 I / 4) sum over n of e_n J_n(ka) / H_n(ka) H_n(k rs) H_n(k r) cos(n angle)`, H = Hankel function of
  the second kind, `k^2 = w^2 mu0 eps0 6 - i w mu0 0.01`. The field on the rod's surface vanishes to 1e-15.
- Reference: direct pulse **-1279.3 V/m at 1.208 ns**; echo **224.3 V/m at 2.244 ns**, then -139.0 V/m at 2.486 ns. Both
  antennas moved 30 mm to the side: 212.3 V/m at 2.318 ns; 60 mm: 183.6 V/m at 2.524 ns.
- Mesh: box 240 mm x 210 mm, 1 mm cells (27 per wavelength at 4.5 GHz). Rod and antennas, also the shifted ones, are
  then at least 30 cells away from the absorbing layer (10 cells thick); the guide asks for 15.
- **Pass limit: echo height 3 %, arrival 10 ps.** Reason: half a cell in the radius of the rod changes the height by
  2.1 % and the arrival by 8.5 ps (my calc).

**GP4. The same rod below a ground surface (agreement of two solvers)**

- Data: as GP3, with air above y = 170 mm, so that the antennas lie on the ground. Mesh: 1 mm cells. (The example file
  has 2 mm cells, which leaves only 10 cells between the antennas and the absorbing layer.)
- No exact answer. **Pass limit between gprMax and the finite elements: 3 % and 10 ps**, reason as GP3.

### 4.10 Smallest useful first version

- Inputs: 2-D cut through the ground: up to 5 layers (material, thickness), up to 10 round bars or pipes (metal,
  plastic, water, air) with place and diameter; antenna frequency 0.4 to 3 GHz; distance of the two antennas; scan line
  and step.
- Outputs: radar picture, single echo curves, arrival time and depth of every object.
- Refuse: cells coarser than a tenth of the shortest wavelength (gprMax's rule: "at least ten times smaller than the
  shortest wavelength", https://raw.githubusercontent.com/gprMax/gprMax/master/docs/source/gprmodelling.rst ); objects
  smaller than 5 cells; antennas closer than 15 cells to the edge; real antenna shapes; statements on absolute strength,
  since a line source is not a real antenna.
- Parts of the work: writing the input and reading the HDF5 file; second solver (54 frequencies, about 50,000 unknowns
  each, for a ground of 1.0 m x 0.6 m and 12 ns, my calc) and its way back to a time curve; benchmarks; page and window
  test; guide.
- Memory: 70 bytes per cell in single and 118 in double precision (my calc from
  https://raw.githubusercontent.com/gprMax/gprMax/master/gprMax/grid/fdtd_grid.py ). GP1: 70 MB; GP3: 4 MB; the whole
  ground cut with 2 mm cells: 11 MB; plus the program itself.
- Run time: **NOT CONFIRMED**; gprMax publishes its speed only as pictures. Work per run (my calc): GP1 1.6e9 cell
  steps, GP3 6.4e7, one trace of the ground cut 3.8e8.

### 4.11 Risks and open points

- Version 4 is three months old, and "Some corrections change results or accepted inputs" (release notes above). Fix the
  version and run the benchmarks again before every update.
- A run whose numbers blow up does not stop by itself: https://github.com/gprMax/gprMax/issues/1148 . We must check the
  result for invalid numbers.
- Many receivers make runs slow: https://github.com/gprMax/gprMax/issues/1058
- Single precision is the default; use `-cpu_precision double` for the benchmarks.
- Measured benchmarks with usable numbers were not found. The concrete test block of COST Action TU1208 gives only
  pictures, and says that the measured amplitudes are "highly different" from the computed ones:
  https://doi.org/10.26376/GPR2018009
- NOT CONFIRMED: run times on Windows; exit code of a failed run.

---

## Appendix A. Sources that could not be read

They were not forced; another source was used instead.

- https://www.gnu.org : no connection. Licence texts were read in the repositories instead.
- PubMed Central copy of Aubry et al. 2022 (PMC9553291): page checks for robots. The arXiv version was used.
- HAL hal-05047258 and the journal copy of Frezza et al. 2012 (DOI 10.1155/2012/261818, buried cylinders): refused.
- https://bempp.com/handbook : empty page. The code and the installation page were used.
- The MSYS2 package files themselves were not opened, only their pages.

## Appendix B. Notes for other documents

- docs/PLAN_2026-12-24.md line 79: take Bempp out of the list "No ready Windows build found". Palace belongs there. Line
  82 (gprMax ready on Windows) is right.
- docs/PLAN_2026-12-24.md line 20 (S5): consider EMerge before Palace (section 1.12).
- docs/DESIGN.md line 55 (Bempp-cl and k-Wave through Windows pip) is right; line 81 (sound without Elmer and Bempp)
  agrees with the code.
- **gmsh:** the package 5.0.0 on PyPI (2026-12-18) is marked "AGPLv3+", version 4.15.2 "GPLv2+":
  https://pypi.org/pypi/gmsh/5.0.0/json and https://pypi.org/pypi/gmsh/4.15.2/json . The project's own page still says
  GPL version 2 or later: https://gmsh.info/LICENSE.txt . Keep 4.15.2 until this is cleared up.
