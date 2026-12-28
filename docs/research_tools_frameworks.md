# MFEM, MOOSE and preCICE: take them or not? (research, source-checked)

Compiled 2026-12-25 for the plan items S6 (general two-way coupling), F3 (large models), F2 (topology optimization) and
S5 (Palace) of docs/PLAN_2026-12-24.md. Research only: nothing was installed, built or run.

**Overview** (tool: verdict | may ship how | Windows | size)

- **preCICE 3.5.0** (links separate solvers over time): take later, after Kratos' own coupling packages | its licence
  allows it inside the program; by house rule an optional download | Windows: yes (MSYS2), but this program needs a
  small own build | own build at most about 134 MB on disk, ready set 1,270 MB
- **MFEM 4.10** (C++ finite element library): take later, only if F3 shows a need; adds little today | its licence
  allows it inside the program; by house rule an optional download | Windows: serial library yes (MSYS2), the useful
  parallel one is an own build | ready set 942 MB on disk
- **MOOSE** (rolling, package of 2026-12-15): do not take | separate program only, installed by the user himself |
  Windows: no | at least 11.7 GB on disk (Linux)

**Findings that change the plan**

1. **Kratos' coupling, mapping, mesh-moving, flow and FSI packages are ready Windows wheels**, in the same version
   10.4.4 that the program already ships: 8.2 MB together. They bring the quasi-Newton coupling that is the main reason
   to want preCICE. Do this first (section 4.1).
2. The plan lists MFEM, MOOSE and preCICE under "No ready Windows build found". That is **right for MOOSE only**. MSYS2
   has native Windows packages of preCICE 3.5.0 and MFEM 4.10.
3. **F3 (large models) does not need MFEM first.** docs/research_large_models.md finds two multigrid routes that are
   already in the program: pyamg, and AMGCL inside Kratos. If a third one is wanted, PETSc for Windows (on conda-forge
   since 2026-12-20) is a smaller step than MFEM (section 4.2).

**Rules used in this file** (same as docs/research_closeout_structural.md)

- Every version, date, size, licence term and reference value was read from the URL next to it, opened on 2026-12-24 or
  2026-12-25. Text in "double quotes" is quoted as the source writes it.
- My own calculations are marked **(my calc)**, with the formula. Sums of package sizes are my sums.
- What an opened source did not confirm is marked **NOT CONFIRMED**.
- Pass limits are fixed here, before any run, with their reason.
- Sources that could not be read are listed in section 5.

---

## 1. preCICE

### 1.1 Verdict

**Take later.** The licence fits and a Windows library exists. But preCICE only links solvers, and of the official
adapters only the one for FEniCSx fits the versions in this program. The pair that would be worth most, OpenFOAM with a
structure solver, needs an own OpenFOAM build (1.11). Best alternative, available now: Kratos' own coupling packages
(section 4.1). preCICE is then worth adding as the second, independent path.

### 1.2 Version and maintainers

- Last release: 3.5.0, 2026-11-11 (before it 3.4.1 on 2026-04-21): https://github.com/precice/precice/releases
- Last commit on `develop`: 2026-12-09: https://github.com/precice/precice/commits/develop.atom
- Maintainers: listed with the University of Stuttgart and the Technical University of Munich:
  https://precice.org/community/contributors/

### 1.3 Licence

- Library: LGPL-3.0. "The coupling library itself is distributed under the GNU LGPLv3 license." and "The same holds for
  all language bindings.": https://precice.org/docs/fundamentals/license/ ; text:
  https://raw.githubusercontent.com/precice/precice/develop/LICENSE
- That text "incorporates the terms and conditions of version 3 of the GNU General Public License, supplemented by the
  additional permissions listed below". It fits a GPL-3.0 program.
- Adapters: FEniCSx LGPL-3.0; OpenFOAM and CalculiX GPL-3.0, because "In principle, our adapters inherit the license of
  the code we are writing the adapters for." (licence page above).
- Parts in the MSYS2 package set (licence fields of https://packages.msys2.org ): Boost BSL-1.0, libxml2 MIT, METIS
  5.1.0 Apache-2.0, Ginkgo BSD-3-Clause, Trilinos "BSD-3-Clause AND LGPL-2.1-or-later", OpenBLAS BSD-3-Clause, Python
  PSF-2.0, GCC runtime "GPL-3.0-or-later WITH GCC-exception-3.1". No MKL, ParMETIS, SCOTCH, Triangle, TetGen or UMFPACK.
- Microsoft MPI: MIT in the conda-forge build:
  https://raw.githubusercontent.com/conda-forge/msmpi-feedstock/main/recipe/meta.yaml
- No limit on commercial use or on publishing benchmarks was found in the licence.
- **Result: may ship inside a GPL-3.0 program.** By the house rule it would still be an optional download.

### 1.4 Windows

- **Ready binary (MSYS2, community package):**
  https://mirror.msys2.org/mingw/ucrt64/mingw-w64-ucrt-x86_64-precice-3.5.0-1-any.pkg.tar.zst , 1.65 MB (5.90 MB
  installed), built 2026-11-11, SHA256 c314f5292d81748ec2b697ca48b35a93ff4f4c230f103d141d2a823d583e1b8b. It holds
  `libprecice.dll`, the header `preciceC.h`, `precice-tools.exe` and `precice-config-validate.exe`:
  https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-precice (all facts from that page; the mirror refuses
  automated reading, so the file itself was not opened).
- **Microsoft MPI is not in the package:** "To use Microsoft MPI, first make sure to install the latest release of MSMPI
  (the msmpisetup.exe).": https://precice.org/docs/installation/packages/
- **Tested by the project:** its CI builds and tests "windows MinGW UCRT" with Microsoft MPI 10.1.1, each test up to
  three times "to iron out sporadic MPI failures":
  https://raw.githubusercontent.com/precice/precice/develop/.github/workflows/build-and-test.yml . The v3.3 announcement
  (2025-10-09) speaks of "solid Windows support":
  https://precice.discourse.group/t/highlights-of-the-new-precice-release-v3-3/2636
- **Visual Studio (MSVC): not supported.** A user built it in January 2026 with small changes; the developers call MSVC
  "a long term todo on our list": https://github.com/precice/precice/issues/2423
- **conda-forge:** Linux and macOS only: https://api.anaconda.org/package/conda-forge/precice
- **Python bindings (`pyprecice` 3.5.0, Python 3.10 or newer):** source only, no wheel for any system in 38 releases:
  https://pypi.org/pypi/pyprecice/json . Their CI runs on Ubuntu only:
  https://raw.githubusercontent.com/precice/python-bindings/develop/.github/workflows/build-and-test.yml
- **Way round the bindings:** the plain C interface is on by default (`PRECICE_BINDINGS_C ... ON`):
  https://raw.githubusercontent.com/precice/precice/develop/CMakeLists.txt . MSYS2 does not switch it off. Python can
  call such functions through `ctypes` without compiling. That it works in the pack's Python is **NOT CONFIRMED**.
- **Do not use the ready DLL inside FEniCSx.** It uses Microsoft MPI; the pack's FEniCSx uses Intel MPI (`mpi-1.0-impi`,
  `impi_rt-2021.16.0` in packaging/pack_lock_win64.txt). On this very mix the developers wrote "This would have lead to
  symbol conflicts, yes." (issue 2423). The documented way out is a build with
  `-DPRECICE_FEATURE_MPI_COMMUNICATION=OFF`; "you can still use TCP/IP sockets":
  https://precice.org/docs/installation/building-from-source/dependencies/
- **The own small build needs:** MSYS2 UCRT64 with its GCC, CMake 3.28.3, Boost 1.83 (shared libraries), Eigen 3.4 and
  libxml2, or newer (`CMakeLists.txt` above). Switch off MPI communication, PETSc mapping, Ginkgo and Python actions.
  The project's CI and MSYS2 build it with this compiler, but with MPI; a Windows build without MPI is **NOT
  CONFIRMED**.
- Processor: ordinary 64-bit; no graphics card needed.

### 1.5 Size

- Ready package with everything it needs: 42 packages, 173.2 MB download, 1,269.6 MB on disk (sum of the sizes on each
  MSYS2 page; the "kokkos" requirement is met by Trilinos).
- Own small build (no MPI, Ginkgo, PETSc, Python actions): preCICE 5.9 MB + Boost, libxml2 and what they need 128.1 MB =
  134 MB. 94 MB of that is the ICU text library; whether it can be left out is **NOT CONFIRMED**.

### 1.6 Running without a window

- No program of its own: each solver is a separate process that calls the library. One XML file describes the coupling.
- Meshes: preCICE reads no mesh file. Each solver hands over the points (and, if wanted, triangles) of its wall.
- Connection: "TCP/IP sockets" on the loopback network by default, found through a shared `exchange-directory`:
  https://precice.org/docs/configuration/basics/communication/
- Progress: `precice-PARTICIPANT-iterations.log` (iterations per time window, converged 1 or 0) and
  `precice-PARTICIPANT-convergence.log` (residuals); point histories in `precice-PARTICIPANT-watchpoint-NAME.log`:
  https://precice.org/docs/running/output-files/
- Stopping: end the solver processes we started. A leftover `precice-run` folder with files must be deleted before the
  next run: https://precice.org/docs/running/simple/
- Exit code: that of each solver. The C++ interface throws `precice::Error` instead of aborting (changelog, pull request
  2065). What the C interface does on an error is **NOT CONFIRMED**.

### 1.7 What it would add here

**New: two-way coupling over time on real CAD parts** (walls moved by unsteady flow, heat exchange over time).

What the present code does, read in the code:

- `structural/fsi.py`: steady state only ("no added-mass effects, no flutter, no vibration"), one constant relaxation
  factor, nearest-point mapping. Its time history is a chain of steady states and refuses fast changes.
- `structural/flutter*.py`: over time, but only the 2-D channel with cylinder and flap.
- `structural/mp_*.py`: current + heat + structure inside one solver. `electronics/cht.py`: box-shaped grids only.

What preCICE has and they do not:

- Aitken and two quasi-Newton methods (IQN-ILS, IQN-IMVJ). preCICE says constant relaxation is weak for strong coupling:
  "For most cases, however, it is beneficial to change to a quasi-Newton scheme.":
  https://precice.org/docs/configuration/basics/acceleration/
- Mapping that keeps the total force ("conservative") or the value ("consistent"):
  https://precice.org/docs/configuration/basics/mapping/
- Different time steps in each solver, with interpolation in time:
  https://precice.org/docs/couple-your-code/advanced/waveform/

State of the adapters against the pack (https://precice.org/docs/adapters/overview/ and its sub-pages):

| Solver in the pack | Official adapter | Usable as it is? |
|---|---|---|
| FEniCSx 0.11 | 1.0.2, needs dolfinx >= 0.10 | by version yes; needs Python bindings |
| CalculiX 2.24 | 2.20.2, "made for a specific version of CalculiX" (2.20) | no, must be ported |
| OpenFOAM v2412 | 1.4.0, for v1812-v2606, built with `wmake` | no, see 1.11 |
| SU2 8.6.0 | "currently works for SU2 version 7.5.1", "Maintainer needed" | no |
| Elmer 26.1 | third party, "looking for maintainers!" | no |
| Kratos 10.4.4 | none in the official list | own Python loop needed |

### 1.8 Second solver or exact solution for every output

| Output | Checked by |
|---|---|
| Coupling method itself | exact oscillator (P-1), exact heat case (P-2) |
| Wall movement, frequency, drag, lift over time | Kratos FSI (section 4.1); for the 2-D flap also `flutter_fenicsx.py` and `flutter_elmer.py`, and published values (P-3) |
| Interface temperature and heat flow | OpenFOAM `chtMultiRegionSimpleFoam` and Elmer (`electronics/cht.py`), exact case P-2 |
| Force transfer | sum of forces on both sides must be equal (own check at every step) |

**Independent means that flow solver, structure solver and coupling all differ.** With Kratos as the flow solver in both
paths, nobody would check the flow. A preCICE path next to Kratos FSI therefore needs OpenFOAM for the flow (1.10, step
B).

### 1.9 Benchmarks (complete data, limits fixed now)

**P-1 Two masses, three springs (exact).** Source:
https://raw.githubusercontent.com/precice/tutorials/develop/oscillator/README.md and the files next to it.

- Data: masses 1 and 1; springs left and right 4 pi^2, middle 16 pi^2; start u = (1, 0), at rest; time 0 to 1. Each mass
  is one participant. Implicit coupling, relative convergence 1e-10, time window 0.01.
- Exact (my calc, from the two equations of motion; residual 6e-14): u_left = (cos 2 pi t + cos 6 pi t) / 2, u_right =
  (cos 2 pi t - cos 6 pi t) / 2. At t = 0.1: 0.2500000 and 0.5590170.
- Mesh: none. Time steps 0.01, 0.005, 0.0025 with the trapezoidal rule (Newmark, beta 1/4).
- **Pass:** largest error of u_left at most 2.0e-3 at step 0.0025, and falling at least 3.5 times per halving.
- Reason: the trapezoidal rule alone gives 2.60e-2, 6.51e-3 and 1.63e-3 at these steps (my calc), a factor of 4. The
  coupling may not add more than about a quarter to that.

**P-2 Heat conduction cut into two halves (exact).** Source:
https://raw.githubusercontent.com/precice/tutorials/develop/partitioned-heat-conduction/README.md and the files there.

- Data: area 2 x 1, cut at x = 1; du/dt - div grad u = f with u = 1 + x^2 + 3 y^2 + 1.2 t, so f = -6.8 (my calc: 1.2
  minus 2 minus 6). u is given on the outer edges and at the start. Time 0 to 1, window 0.1, step 0.01. The left half
  receives temperature, the right half heat flow. Relaxation 0.5, relative convergence 1e-10.
- Mesh: 11 x 11 squares per half, each split into two triangles, quadratic elements.
- Participants: two small FEniCSx programs of our own. The tutorial's program uses `dolfinx.fem.petsc`, and the pack's
  DOLFINx has no PETSc. The adapter itself does not import PETSc (its source files, read).
- **Pass:** relative L2 error at most 1e-8 on both halves at the end of every time window.
- Reason: the exact solution lies inside the quadratic elements and is linear in time, so only the coupling error stays.
  The coupling tolerance is 1e-10. The tutorial's own programs stop with an error above 1e-9 (FEniCSx) and 1e-8 (old
  FEniCS); the wider of the two is taken because our wrapper computes the heat flow itself.

**P-3 Turek-Hron FSI3, flapping plate in a channel (published).** Reference table:
https://wwwold.mathematik.tu-dortmund.de/~featflow/en/benchmarks/cfdbenchmarking/fsi_benchmark/fsi_tests/fsi_fsi_tests.html

- Data (already in `flutter.py`; sources in docs/research_flutter.md): channel 2.5 x 0.41 m; cylinder centre (0.2, 0.2),
  radius 0.05; plate 0.35 x 0.02 m behind it. Fluid: density 1000 kg/m^3, viscosity 1e-3 m^2/s. Plate: density 1000
  kg/m^3, shear modulus 2.0e6 Pa, Poisson 0.4, St. Venant-Kirchhoff, plane strain. Inflow: parabola with mean 2 m/s and
  peak 3 m/s, smooth start (1 - cos(pi t / 2)) / 2 over the first 2 s. Walls: no slip. Outflow: free. Measured: movement
  of the middle of the plate's free end; drag and lift on cylinder and plate per metre of depth.
- Reference (finest mesh, step 0.00025), mean +- amplitude [Hz]: ux -2.88e-3 +- 2.72e-3 [10.93]; uy 1.47e-3 +- 3.499e-2
  [5.46]; drag 460.5 +- 27.74 [10.93]; lift 2.50 +- 153.91 [5.46].
- Uncertainty: the last mesh step changed the uy amplitude by 1.6 %, ux amplitude 4.0 %, drag amplitude 4.5 %, lift
  amplitude 2.6 %, mean drag 0.3 % (my calc).
- Mesh: preCICE's tutorial uses about 21k flow cells, refined 38k and 46k:
  https://raw.githubusercontent.com/precice/tutorials/develop/turek-hron-fsi3/README.md
- **Pass:** the limits already fixed in `SCORED["FSI3"]` of `flutter.py`, unchanged: uy amplitude 5 %, frequency 3 %,
  mean drag 5 %, lift amplitude 10 %, ux mean and amplitude 15 %, drag amplitude 20 %.
- Reason: they were set before this work and are at least 3 times wider than the change in the reference's own last mesh
  step.

### 1.10 Smallest useful first version

- **Step A (coupling only):** own `libprecice.dll` without MPI; a thin `ctypes` layer for about 15 C functions; two
  small FEniCSx participants. Must pass P-1 and P-2. No new study type is shown to the user.
- **Step B (first study):** laminar flow in OpenFOAM and a structure in FEniCSx or CalculiX over time, checked by
  Kratos' own FSI, which shares no part with it. Must pass P-3. This is the expensive step: it needs an own OpenFOAM
  build with the adapter, or a file exchange that has to be proved first (1.11).
- Inputs: a flow study and a structure study that share walls, time step, end time, coupling tolerance.
- Outputs: movement, force and temperature at chosen points over time, final fields, iterations per step.
- Refuse: walls that do not match, steps that did not converge, turbulent flow (until it has its own benchmark),
  contact, plasticity, compressible flow. A result where the two paths disagree is shown as not verified.
- Work parts: Windows builds (library, for step B also OpenFOAM with the adapter) and their licence files; `ctypes`
  layer; writer for the XML file; process control and stop; force balance check; P-1 to P-3 as tests; the study window.
- Test cost (my estimate, not measured): P-1 seconds, P-2 a few minutes, both below 1 GB. P-3 is a long test: the
  tutorial says it "might take a few hours", with 25 parallel processes as its default.

### 1.11 Risks and traps

- **OpenFOAM cannot take the adapter as packed.** The pack's v2412 files were built with "GCC: (SUSE Linux) 9.2.0" and
  use the old `msvcrt.dll` (read from the import tables of `libOpenFOAM.dll` and `pimpleFoam.exe`). The pack holds no
  OpenFOAM sources and no `wmake`. The adapter would need an own OpenFOAM build.
- Possible way round: file exchange. The class names `externalCoupledMixed` and `externalCoupledTemperature` are in the
  pack's `libfieldFunctionObjects.dll`. Whether they suit moving walls is **NOT CONFIRMED**.
- Microsoft MPI on Windows: a debug-build issue is still open, "communication is super slow":
  https://github.com/precice/precice/issues/2396 . Another reason for the socket build.
- FEniCSx adapter: crashes with some function spaces, open: https://github.com/precice/fenicsx-adapter/issues/58
- Native Windows is no priority for the developers ("This is now low on our priorities", 2025-03-19):
  https://precice.discourse.group/t/about-precice-on-windows-and-couple-fluent-and-abaqus/2017
- Firewall: the installation page expects "a warning from the Windows firewall" (written for WSL):
  https://precice.org/docs/installation/overview/ . Whether a loopback-only run triggers it is **NOT CONFIRMED**.
- **NOT CONFIRMED:** that the small build passes its own tests; that its GCC runtime files live beside the pack's GCC
  16.2 runtime in one process.

---

## 2. MFEM

### 2.1 Verdict

**Take later, and only if F3 (large models) shows that the present solvers cannot do it.** MFEM is a library, not a
program: every study needs our own C++ program around it. For today's study types it adds little, because static and
frequency studies already have five solvers. Best alternative: for F3 the two multigrid routes already in the program
(docs/research_large_models.md), after them PETSc (section 4.2); for topology optimization an own optimizer
(docs/research_topology.md).

### 2.2 Version and maintainers

- Last release: 4.10, 2026-09-01 (before it 4.9 on 2025-12-11): https://github.com/mfem/mfem/releases
- Last commit on `master`: 2026-12-24: https://github.com/mfem/mfem/commits/master.atom
- Maintained at Lawrence Livermore National Laboratory (copyright "Lawrence Livermore National Security, LLC").
- Python interface PyMFEM: `mfem` 4.10.0.3, 2026-12-03, Princeton Plasma Physics Laboratory:
  https://pypi.org/pypi/mfem/json

### 2.3 Licence

- MFEM and PyMFEM: BSD-3-Clause: https://raw.githubusercontent.com/mfem/mfem/master/LICENSE . Bundled small parts (MIT,
  Boost, BSD-3, zlib and similar): https://raw.githubusercontent.com/mfem/mfem/master/NOTICE
- hypre (the parallel solver it needs): Apache-2.0 "or the MIT license ... at your option":
  https://raw.githubusercontent.com/hypre-space/hypre/master/COPYRIGHT
- METIS: use 5.1.0, Apache-2.0 by MSYS2's licence field. MFEM's `INSTALL` also offers the older 4.0.3; its licence is
  **NOT CONFIRMED**, so leave it out.
- Apache-2.0 parts are allowed here: "Apache 2 software can therefore be included in GPLv3 projects":
  https://www.apache.org/licenses/GPL-compatibility.html
- The ready MSYS2 package set also carries SuiteSparse (UMFPACK and others: LGPL and GPL-2.0-or-later / GPL-3.0-or-later
  parts), GMP and MPFR (LGPL-3.0-or-later), OpenBLAS and Ginkgo (BSD-3-Clause). No MKL, MPI, ParMETIS, SCOTCH, Triangle
  or TetGen.
- No limit on commercial use or on publishing benchmarks was found.
- **Result: may ship inside a GPL-3.0 program.** By the house rule it would be an optional download.

### 2.4 Windows

- **Ready binary (MSYS2):** https://mirror.msys2.org/mingw/ucrt64/mingw-w64-ucrt-x86_64-mfem-4.10-2-any.pkg.tar.zst ,
  16.60 MB (69.34 MB installed), built 2026-12-11, SHA256
  ffa9c8317fc9a6d9a8f2791096446bfaae67fdaa3337fc779a6b84f5899032eb. Library and headers only, nothing to start. MPI,
  hypre, MUMPS, PETSc and SUNDIALS are switched **off**:
  https://raw.githubusercontent.com/msys2/MINGW-packages/master/mingw-w64-mfem/PKGBUILD . Package page (the file itself
  was not opened, as above): https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-mfem
- **Python wheel: none for Windows**, in none of the 45 releases on PyPI. "Binary package install is supported for Linux
  (x86) and MacOSX (Apple Silicon)". A question about a Windows build has been open since 2022 without an answer:
  https://github.com/mfem/PyMFEM/issues/156
- **conda-forge:** 4.8, Linux and macOS only: https://api.anaconda.org/package/conda-forge/mfem
- **Own build with Visual Studio: known to work.** MFEM's own CI builds and tests it on Windows, serial and parallel
  (Microsoft MPI, hypre, METIS 5.1.0 through vcpkg), but publishes no files:
  https://raw.githubusercontent.com/mfem/mfem/master/.github/workflows/builds-and-tests.yml . Command in
  https://raw.githubusercontent.com/mfem/mfem/master/INSTALL : `cmake <mfem-source-dir> -G "Visual Studio 17 2022"`.
- Processor: ordinary 64-bit. Graphics cards are optional; CUDA on Windows still has an open fix:
  https://github.com/mfem/mfem/pull/5204

### 2.5 Size

- Ready serial package with everything it needs: 68 packages, 128.7 MB download, 942.3 MB on disk (my sum; Ginkgo 383
  MB, OpenBLAS 109 MB, MFEM 69 MB are the largest).
- Own parallel program: **NOT CONFIRMED**. Known parts on conda-forge: `hypre-3.2.1-hb06a24e_0.conda`, 2,152,542 bytes
  (https://api.anaconda.org/package/conda-forge/hypre/files ), and Microsoft MPI, 5,287,503 bytes, 54.5 MB unpacked
  (section 4.3).

### 2.6 Running without a window

- Through our own command-line program. MFEM's examples show the style: `ex37 -r 6 -o 1 -alpha 25.0 -epsilon 0.02`:
  https://raw.githubusercontent.com/mfem/mfem/master/examples/ex37.cpp
- Meshes read: Gmsh "versions 4.1 and 2.2" (text and binary), VTK and VTU, CUBIT (Genesis), NETGEN, TrueGrid and its own
  format. No MED or CGNS is listed. Gmsh physical tags become attribute numbers:
  https://raw.githubusercontent.com/mfem/web/master/src/mesh-formats.md
- Results: ParaView files (option `--paraview` in ex37) and the text that our program prints.
- Progress, stopping and exit codes are whatever our own program does.

### 2.7 What it would add here

- **Static, frequency, thermal: adds little.** Static and frequency studies have five solvers (CalculiX, Kratos,
  scikit-fem, FEniCSx, Elmer), thermal studies four (the same without Kratos).
- **F3 large models:** hypre's multigrid with "the special AMG elasticity solver" (option `-elast` of
  https://raw.githubusercontent.com/mfem/mfem/master/examples/ex2p.cpp ) and high-order elements without a stored
  matrix. It would be a third route next to pyamg and AMGCL, for sizes where the direct solvers run out of memory.
- **F2 topology optimization:** a second optimizer. The paper in M-2 says: "An open-source implementation of the SiMPL
  method is available in the finite element library MFEM [26, 27] (Example 37)."
- **S5 Palace** already uses MFEM inside: https://raw.githubusercontent.com/awslabs/palace/main/README.md . Taking
  Palace brings MFEM without work of ours.

### 2.8 Second solver or exact solution for every output

| Output | Checked by |
|---|---|
| Displacement, stress, strain energy | exact sphere (M-1); CalculiX and Kratos on the same mesh, up to the size they can solve |
| Time and memory at 1, 2 and 5 million elements | measured only; no verification claim |
| Compliance of an optimized shape | published values (M-2); the final shape solved again by scikit-fem or CalculiX |

### 2.9 Benchmarks (complete data, limits fixed now)

**M-1 Hollow sphere under inner pressure (exact), also as the size test.** The problem class is section 4.1.4 of
http://solidmechanics.org/text/Chapter4_1/Chapter4_1.htm ; its formulas are images, so the solution below is **my calc**
from u = A R + B/R^2 (checked: equilibrium residual 1e-10, Hooke's law 3e-14).

- Data: inner radius 50 mm, outer 100 mm, pressure 100 MPa inside, E = 200 GPa, Poisson 0.3. One eighth of the sphere
  with three symmetry planes.
- With f = p a^3 / (b^3 - a^3): u(R) = f/E [(1 - 2 nu) R + (1 + nu) b^3 / (2 R^2)], hoop stress = f (1 + b^3 / (2 R^3)),
  radial stress = f (1 - b^3 / R^3).
- Exact: u(50) = 0.0200000 mm, u(100) = 0.0075000 mm, hoop stress 71.4286 MPa inside and 21.4286 MPa outside, radial
  stress -100 MPa inside, strain energy of the eighth 3926.99 N mm.
- Mesh: curved quadratic tetrahedra, 8 through the wall; then finer until 1, 2 and 5 million elements.
- **Pass:** u(50) and strain energy within 0.1 %, hoop stress at R = 50 within 3 %; same mesh, other solver: u within
  0.1 %. At 1 million elements and more: hoop stress within 1 %.
- Reason: a sound 1-D solution with 8 quadratic elements is off by 0.0025 % in u and 1.5 % in hoop stress; with 16
  elements by 0.4 % (my calc). The first limits leave a factor of two in stress for the less regular 3-D mesh. 1 million
  elements are about 32 through the wall (my calc from the volume), where the same trend gives about 0.1 %; 1 % leaves
  room for how stresses are averaged at the nodes.

**M-2 MBB beam, topology optimization (published by four methods).** Paper: arXiv:2411.19421,
https://arxiv.org/pdf/2411.19421 ; constants the paper leaves out, from its published program:
https://raw.githubusercontent.com/dohyun-cse/mfem/simpl2/miniapps/simpl/topopt_problems.cpp

- Data: area 3 x 1, 768 x 256 squares; E = 1, Poisson 0.3, plane strain; volume 30 %; penalty exponent 3, lowest
  stiffness 1e-6; Helmholtz filter radius 0.02 (length 0.02 / (2 sqrt 3)). Load: body force (0, -1) inside the quarter
  circle of radius 0.05 around (0, 1). Left edge: ux = 0. Bottom edge at x > 3 - 1/32: uy = 0.
- Published final compliance (table 1): SiMPL-A 1.2078e-3, SiMPL-B 1.2079e-3, OC 1.2234e-3, MMA 1.2129e-3.
- Uncertainty: the four methods differ by 1.3 % (my calc).
- **Pass:** compliance within 3 % of 1.2078e-3 and volume at most 30 %; the final shape solved again by a second solver
  within 1 %. Reason: 1.3 % between methods, the rest for mesh and element differences.
- **Trap:** table 2 of the paper gives 1.0566e-3 for the same method and mesh after 30 iterations, 12.5 % *lower* than
  the final value, although the method only ever lowers the compliance. The two tables cannot describe the same setting.
  Until that is cleared up (**NOT CONFIRMED**), this case may be run but not used to call anything VERIFIED.

**M-3 NAFEMS LE10, thick plate (published).** Read at
https://doc.comsol.com/6.4/doc/com.comsol.help.models.sme.thick_plate/thick_plate.html ; more sources in
docs/research_benchmarks.md, section 1.2.

- Data: a quarter of an elliptical plate, 0.6 m thick, outer half axes 3.25 and 2.75 m, hole 2 and 1 m. E = 210 GPa,
  Poisson 0.3. Pressure 1 MPa on the top face. Both cut faces: symmetry. Outer curved face: no movement in x and y, and
  none in z along its mid-height line.
- Reference: stress sigma_yy = -5.38 MPa at the point (2, 0, 0.6). Uncertainty: COMSOL itself gets -5.72 MPa on a coarse
  mesh, 6.3 % beyond the reference (my calc).
- Mesh: quadratic tetrahedra of about 100 mm, as in `tests/bench_commercial.py`, case C2.
- **Pass:** within 8 %, the limit that test already uses, unchanged. Reason: the commercial results listed there (-5.64
  to -5.77 MPa) lie 5 to 7 % beyond the reference (my calc).

### 2.10 Smallest useful first version

- One small program for linear static studies: reads a Gmsh mesh, materials and loads by tag, solves with hypre, writes
  a VTU file and a short JSON summary.
- Outputs: displacement, stress, reactions, strain energy, iterations, time and peak memory.
- Refuse: contact, plasticity, large deflection, shells, beams, laminates, loads the reader does not know.
- Work parts: Visual Studio build of MFEM, hypre and METIS; the program; the reader; M-1 and M-3 as tests; an optional
  download with its licence files.
- Test cost (my estimate, not measured): M-1 with 8 elements through the wall below a minute and 1 GB. The large runs
  are what F3 has to measure; memory **NOT CONFIRMED**.

### 2.11 Risks and traps

- The ready Windows package is serial and without hypre, so it does not help F3.
- Parallel runs need Microsoft MPI, while the pack's FEniCSx uses Intel MPI. As a separate program this is no conflict.
- Windows build questions are frequent in the tracker (2025-12 to 2026-04: issues 5162, 5169, 5170, all closed):
  https://github.com/mfem/mfem/issues
- A "Fix for Windows CI failures" was needed in October 2026: https://github.com/mfem/mfem/pull/5550
- **NOT CONFIRMED:** speed and memory against CalculiX and Kratos; size of an own build; licence of METIS 4.0.3.

---

## 3. MOOSE

### 3.1 Verdict

**Do not take.** There is no Windows version, the attempt to make one stopped, the Linux installation takes 11.7 GB, and
its packages contain a library that others may not pass on. Best alternative on Windows for the one thing it would add
(water-filled soils and porous solids): **OpenGeoSys 6.5.9 + Kratos GeoMechanics 10.4.4**.

- OpenGeoSys: `ogs-6.5.9-cp313-cp313-win_amd64.whl`, 77,792,889 bytes, BSD with three clauses:
  https://pypi.org/pypi/ogs/json . Terms, size and traps are in docs/research_tools_ground.md, section 3.
- Kratos GeoMechanics: `kratosgeomechanicsapplication-10.4.4-cp313-cp313-win_amd64.whl`, 4,126,479 bytes, BSD-4-Clause
  (see 4.1): https://pypi.org/pypi/KratosGeoMechanicsApplication/json . It has water-filled solids in 2-D and 3-D:
  https://raw.githubusercontent.com/KratosMultiphysics/Kratos/master/applications/GeoMechanicsApplication/README.md
- docs/research_tools_ground.md does not offer settlement in two and three dimensions, because OpenGeoSys has no partner
  for it there. Kratos GeoMechanics would be that partner.

### 3.2 Version and maintainers

- No numbered releases (the release list is empty); packages carry a date. Newest `moose` package: 2026.12.14, uploaded
  2026-12-15: https://conda.software.inl.gov/public/linux-64/repodata.json
- Last commit: 2026-12-24: https://github.com/idaholab/moose/commits/master.atom
- Maintained by Idaho National Laboratory.

### 3.3 Licence

- MOOSE: LGPL-2.1: https://raw.githubusercontent.com/idaholab/moose/next/LICENSE . Its section 3 allows use under the
  ordinary GPL: "You may opt to apply the terms of the ordinary GNU General Public License instead of this License",
  also in "a newer version than version 2". So the source fits GPL-3.0.
- Extra notice: "If software is modified to produce derivative works, such modified software should be clearly marked":
  https://raw.githubusercontent.com/idaholab/moose/next/COPYRIGHT
- **ParMETIS is the obstacle.** `libparmetis.so` is inside the package `moose-petsc-3.26.2-mpich_0.conda`. Its licence:
  "It can be freely used for educational and research purposes by non-profit institutions and US government agencies
  only. Other organizations are allowed to use ParMETIS only for evaluation purposes, and any further uses will require
  prior approval. The software may not be sold or redistributed without prior approval.":
  https://raw.githubusercontent.com/KarypisLab/ParMETIS/master/LICENSE
- The same package holds MUMPS, PT-Scotch, METIS, SuperLU_DIST, STRUMPACK, hypre and OpenBLAS. Triangle and TetGen are
  not built by default, and MOOSE's script does not ask for them: "By default libmesh is built only with LGPL-compatible
  contrib libraries": https://raw.githubusercontent.com/libMesh/libmesh/devel/m4/libmesh_optional_packages.m4
- No ban on publishing results was found, but: "Our Conda packages are designed to 'just work', making them unsuitable
  for things like benchmark case studies.":
  https://raw.githubusercontent.com/idaholab/moose/next/modules/doc/content/getting_started/installation/conda.md
- **Result: separate program only.** We may not ship its packages. A user would install it from the laboratory's own
  channel, and a company would first have to settle the ParMETIS terms.

### 3.4 Windows

- **No Windows package:** https://conda.software.inl.gov/public/win-64/repodata.json does not exist, and the libMesh
  recipe says `skip: true # [win]`: https://raw.githubusercontent.com/idaholab/moose/next/conda/libmesh/meta.yaml . None
  on conda-forge or MSYS2 either.
- **WSL is the official way:** "Using MOOSE on Windows 10 and 11 is experimental and not fully supported.":
  https://raw.githubusercontent.com/idaholab/moose/next/modules/doc/content/getting_started/installation/windows.md
- **Native build: developers got it running in 2020, not kept up.** The instructions (`msys2.md` in the same folder)
  need a libMesh patch and "Unfortunately the final moose executable also needs to be linked by hand." They use MSYS2's
  MINGW64 environment, which MSYS2 is phasing out: https://www.msys2.org/news/
- The project for a ready Windows program (started 2020) is still open; its last comment, December 2023, is "Should we
  close this issue?": https://github.com/idaholab/moose/issues/14591
- Processor: 64-bit Linux or macOS. No graphics card needed.

### 3.5 Size

- The `moose` package alone: 410.5 MB download, 1,304 MB unpacked (28,343 files). Source: the package list named in 3.2
  and the file lists inside the packages.
- With everything it pins: **at least 1,505.7 MB download and 11,692 MB unpacked** (my sum over the file lists of 322 of
  332 packages; the other 10 could not be read). libMesh alone is 5,047.5 MB.
- WSL with a Linux system comes on top.

### 3.6 Running without a window

- `moose-opt -i case.i`; `--check-input` tests the file, `--mesh-only` writes only the mesh, `--n-threads=<n>` sets the
  threads, `--recover` continues a stopped run:
  https://raw.githubusercontent.com/idaholab/moose/next/modules/doc/content/application_usage/command_line_usage.md
- Input: its own text format. Meshes read: Exodus, Gmsh (text), Abaqus `.inp`, UNV, VTK, TetGen and others; MED, CGNS
  and Nastran must be converted first:
  https://raw.githubusercontent.com/idaholab/moose/next/framework/doc/content/source/meshgenerators/FileMeshGenerator.md
- Results: Exodus for fields, CSV for values. Progress: text output.
- The program keeps an exit code (`exitCode()` in `MooseApp.h`); the list of codes is **NOT CONFIRMED**.

### 3.7 What it would add here

- **New: consolidation**, soil or porous solid that settles while water drains. No study type here does it. OpenGeoSys
  and Kratos can, on Windows.
- Phase-field fracture, crack growth through elements, two-phase flow in rock: also new, but as specialist fields
  without a present request.
- Contact, heat, plasticity, flow: adds little, solvers are there.

### 3.8 Second solver or exact solution for every output

| Output | Checked by |
|---|---|
| Water pressure, settlement | exact Terzaghi solution (O-1); OpenGeoSys against Kratos GeoMechanics |
| Pressure in a rock layer | exact solution (O-2); OpenGeoSys against Kratos GeoMechanics |

### 3.9 Benchmarks (complete data, limits fixed now; for OpenGeoSys and Kratos)

**O-1 Terzaghi consolidation (exact).** Data and formulas:
https://raw.githubusercontent.com/idaholab/moose/next/modules/porous_flow/test/tests/poro_elasticity/terzaghi.i

- Data (no units, as in the source): column height 10; Lame constants 2 and 3 (Young's modulus 7.2, Poisson 0.2; my
  calc); fluid bulk modulus 8; mobility (permeability / viscosity) 1.5; porosity 0.1; Biot coefficient 0.6 (grain bulk
  modulus 10; my calc); load 1 on top, kept constant. Sides and bottom: no movement across the face, no flow. Top: water
  pressure 0.
- Derived there: c = 13.95349, p0 = 0.6976744, settlement at once 0.7267442, at the end 1.25.
- Exact values (my calc from the source's series, 4000 terms):

| Time | Pressure at the bottom | Pressure at mid-height | Settlement |
|---|---|---|---|
| 1 | 0.616239 | 0.454592 | 0.947276 |
| 2 | 0.445585 | 0.315929 | 1.036865 |
| 5 | 0.158836 | 0.112314 | 1.174161 |

- Mesh: 20 elements over the height, step 0.02 or smaller.
- **Pass:** pressure within 1 %, settlement within 0.5 %, at all three times.
- Reason: a sound 1-D solution on this mesh is off by at most 0.45 % and 0.03 % (my calc).
- Trap: the exact solution assumes a constant Biot modulus. The source warns that a varying one gives "a little
  different" results.
- Trap: two programs with the same first-order time stepping can agree and both be wrong (docs/research_tools_ground.md,
  section 1.4). The exact values decide. My 1-D check used backward Euler as well, so that error is already inside the
  limits.

**O-2 Pressure step in a long layer (exact).** Data and formula:
https://raw.githubusercontent.com/idaholab/moose/next/modules/porous_flow/doc/content/modules/porous_flow/tests/pressure_pulse/pressure_pulse_tests.md

- Data: length 100 m; fluid bulk modulus 2 GPa, viscosity 0.001 Pa s; permeability 1e-15 m^2; porosity 0.1; start 2 MPa;
  3 MPa applied at x = 0; time 10,000 s.
- Exact: density = rho_inf + (rho_0 - rho_inf) erf(x / sqrt(4 alpha t)), alpha = 0.02 m^2/s. Pressure (my calc): 2.61713
  MPa at 10 m, 2.31736 at 20 m, 2.13364 at 30 m, 2.01242 at 50 m.
- Mesh: 50 elements, 100 time steps (the source's 10 and 10 are too coarse for a tight limit).
- **Pass:** within 0.5 % of the 1 MPa step (0.005 MPa) at all four points.
- Reason: a sound 1-D solution is off by 0.05 % of the step on this mesh and by 0.8 % on the source's mesh (my calc).

Kratos has its own Terzaghi test with complete data in SI units:
https://raw.githubusercontent.com/KratosMultiphysics/Kratos/master/applications/GeoMechanicsApplication/tests/one_dimensional_consolidation/README.md
Trap: its table of c t / h^2 is rounded. 86,400 s gives 0.1019, not 0.1 (my calc), so compute the reference from the
data.

Mandel's problem (`mandel.i` beside O-1) has complete data too, but the source does not print the solution ("I will not
write it here"). The paper was not opened: **NOT CONFIRMED**, not used.

### 3.10 Smallest useful first version

- **For MOOSE: none on Windows.** If the owner wants it, the place is plan item P6 (runs on another computer): write the
  input file, start `moose-opt` there, read CSV and Exodus back.
- **For the study it would bring (consolidation):** OpenGeoSys + Kratos GeoMechanics, linear soil, fully saturated,
  small strain. Inputs: solid part, stiffness, permeability, porosity, loads, drained faces, times. Outputs: settlement
  and water pressure over time. Refuse: partly saturated soil, plastic soil, large strain, undrained faces everywhere.
  Tests: O-1 and O-2, seconds and below 1 GB (my estimate, not measured).

### 3.11 Risks and traps

- Input files are not stable by version number, because there are no numbered releases.
- Under WSL its own test run once failed with "JOB OVER CPU" (closed): https://github.com/idaholab/moose/issues/32464
- The tracker shows 2,761 open issues and 205 open pull requests (2026-12-25): https://github.com/idaholab/moose/issues
- **NOT CONFIRMED:** the 10 packages missing from the size; exit codes; behaviour when stopped from outside.

---

## 4. Do this first, and two side findings

### 4.1 Kratos' own coupling and FSI packages

- **What:** five wheels of version 10.4.4, 2026-09-28, for Python 3.8 to 3.14 on Windows. The file names follow the
  pattern `kratosfsiapplication-10.4.4-cp312-cp312-win_amd64.whl`. Source:
  https://pypi.org/pypi/KratosFSIApplication/json and the same address with the other names. Sizes in bytes:

| Package | Python 3.12 (the program) | Python 3.13 (the solver pack) |
|---|---|---|
| KratosFluidDynamicsApplication | 4,849,721 | 4,849,506 |
| KratosCoSimulationApplication | 1,010,979 | 1,011,018 |
| KratosMeshMovingApplication | 933,349 | 933,261 |
| KratosMappingApplication | 918,252 | 918,313 |
| KratosFSIApplication | 453,108 | 453,424 |
| **Together** | **8,165,409** | **8,165,522** |

- **What else they need:** the Kratos core, structure and linear solver packages. The program's own Python has them
  (requirements.txt). The pack has only the core and the particle package; there it takes two more wheels (3,794,480 and
  928,527 bytes), 12.9 MB in all.
- **Licence:** BSD-4-Clause, like the Kratos parts the program ships today. One condition: "All advertising materials
  mentioning features or use of this software must display the following acknowledgement: This product includes Kratos
  Multi-Physics technology.": https://raw.githubusercontent.com/KratosMultiphysics/Kratos/master/kratos/license.txt .
  Whether this clause fits GPL-3.0 is **NOT CONFIRMED** (gnu.org could not be reached). The question is not new: it
  already concerns the Kratos parts in the program (also noted in docs/research_tools_design.md). **The owner should
  settle it once for all Kratos parts.**
- **What it can do:** "Partitioned relaxation and Quasi-Newton coupling schemes", "Non-matching meshes support":
  https://raw.githubusercontent.com/KratosMultiphysics/Kratos/master/applications/FSIApplication/README.md . The
  coupling package holds `aitken`, `iqnils`, `mvqn`, `anderson` and others:
  https://github.com/KratosMultiphysics/Kratos/tree/master/applications/CoSimulationApplication/python_scripts/convergence_accelerators
- **Published check by its authors:** Turek-Hron FSI2, about 30k flow triangles and 3.3k plate elements, step 0.002 s:
  https://raw.githubusercontent.com/KratosMultiphysics/Examples/master/fluid_structure_interaction/validation/fsi_turek_FSI2/README.md
  . Trap: that page prints a viscosity of 1.0 m^2/s; the benchmark has 1e-3. Take the data from the benchmark (P-3 and
  `flutter.py`).
- **Tests here:** FSI2 and FSI3 with the limits already in `flutter.py`, next to the two present 2-D solvers.
- **3-D parts have no second path yet.** Candidates: Elmer's own flow and structure loop, used here in 2-D (3-D **NOT
  CONFIRMED**: its tests `fsi_box`, `fsi_box2` and `fsi_beam` are 2-D,
  https://github.com/ElmerCSC/elmerfem/tree/devel/fem/tests ), or preCICE with OpenFOAM (1.10, step B). Until one of
  them works, a 3-D result may not be called verified.
- **NOT CONFIRMED:** that the FSI packages run on Windows as they are (only the file lists were checked); time and
  memory.

**Order proposed:** (1) the Kratos wheels with the FSI2 and FSI3 tests in 2-D; (2) Elmer's loop on one 3-D part; (3)
preCICE steps A and B, if Elmer fails or more solvers have to be linked. MFEM only when F3 has numbers. MOOSE not at
all.

### 4.2 PETSc for Windows (for F3, large models)

- On conda-forge since 2026-12-20: `petsc-3.26.2-real_hbc28f46_4.conda`, 8,173,604 bytes, BSD-2-Clause:
  https://api.anaconda.org/package/conda-forge/petsc/files
- Its Python part: `petsc4py-3.26.2-np2py311hd079872_2.conda`, 1,620,042 bytes, 2026-12-21, for Python 3.11 and newer:
  https://api.anaconda.org/package/conda-forge/petsc4py/files
- It has its own algebraic multigrid, also for elasticity (`PCGAMG`): https://petsc.org/release/manualpages/PC/PCGAMG/ .
  Its list of required packages names no MUMPS, METIS or hypre.
- **Trap:** it needs Intel MPI 2021.19, the pack's FEniCSx needs 2021.16. The two version limits exclude each other, so
  today PETSc needs an environment of its own.
- For F3 this is a smaller step than a C++ program around MFEM, but not the first one: docs/research_large_models.md
  puts pyamg and AMGCL before it, because both are already in the program. Speed, memory and a run on Windows are **NOT
  CONFIRMED**.

### 4.3 Microsoft MPI without an installer (for parallel OpenFOAM)

- packbuild.py says that Microsoft MPI "needs an administrator to install". conda-forge has it as an ordinary package
  with `msmpi.dll` and `mpiexec.exe`: `msmpi-10.1.1-h10f94be_9.conda`, 5,287,503 bytes, 2026-10-23, 54.5 MB unpacked:
  https://api.anaconda.org/package/conda-forge/msmpi/files . The pack's BattMo folder already holds both files.
- Whether the packed OpenFOAM runs in parallel with them is **NOT CONFIRMED**, but worth one test.

---

## 5. Sources that could not be read

- OpenFOAM wiki (gitlab.com): refused with "Too Many Requests", one hour; the older address did not answer. The
  statement that the Windows package cannot compile code therefore rests on the pack's own files (1.11), not on a
  quotation.
- mooseframework.inl.gov: refuses automated reading. The same pages were read as Markdown in the public repository.
- MSYS2 mirror (package files and database): refuses automated reading. The package pages were used.
- gnu.org: no connection. The licence texts were read in the projects' own repositories.
- abaqus.uclouvain.be (LE10): its certificate is revoked; not opened. COMSOL's page was used instead.
- M. Vynnycky et al. 1998 (heated plate, a preCICE tutorial): the tutorial gives no reference numbers, so it is not
  used.
