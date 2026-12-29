# Large models: 1 to 5 million elements on a 32 GB PC (research, source-checked)

Compiled 2026-12-25 for item F3 of docs/PLAN_2026-12-24.md: stronger equation solvers behind the existing solvers, a
memory check before the start, the same answer as today's solvers, time and memory at 1, 2 and 5 million elements.
Research only: none of the program's meshers, solvers or tests was run for it.

**Rules used in this file** (same as docs/research_closeout_structural.md)
- Every number, formula and claim about an outside tool was read from the source URL given next to it, opened on
  2026-12-24 or 2026-12-25 (curl with a generic user agent, pdftotext for PDFs).
- Text in "double quotes" is quoted as the source writes it.
- Values I computed myself are marked **(my calc)**; the formulas are in Appendix B.
- What no opened source confirms is marked **NOT CONFIRMED**. What follows from the sources but was never tried in this
  program is marked **NOT TESTED**.
- Statements about this program come from its own files, named in brackets.
- Only public pages and free documents were used, and nothing here rests on a web archive. Sources that could not be read
  are listed in Appendix A.
- GB = 10^9 bytes, GiB = 2^30 bytes, M = million. T10 / T4 = tetrahedron with 10 / 4 nodes. "Unknowns" = equations: three
  per node in stress analysis, one per node in heat conduction.

**Result in short**
1. **Size.** 1 / 2 / 5 M T10 give about 4.1 / 8.2 / 20.5 M unknowns in stress analysis (my calc).
2. **Direct solvers end near 1 to 1.5 M unknowns on a 32 GB PC**, that is 0.26 to 0.37 M T10 (my calc from published
   measurements). The CalculiX manual says the same in words. At 1 M T10 they need 92 to 142 GB. Out-of-core and low-rank
   options do not close that gap.
3. **Multigrid is the way up.** Its memory grows in proportion to the size (2.9 GB at 0.68 M unknowns, published). On
   elasticity it needs the six rigid body motions, and on T10 a first coarsening from 10 to 4 nodes.
4. **Two independent routes are already in the program**: pyamg next to the program's own scikit-fem matrix, and AMGCL
   with a p-multigrid builder inside Kratos. The first release needs no new library. One is worth adding: CHOLMOD as the
   direct reference. Its licence fits GPL-3.0 and it reports its size before it allocates the factors.
5. **What fits on 32 GB** (estimate, NOT TESTED): 1 M T10 with two routes; 2 M T10 with the own route, the second one is
   doubtful; 5 M T10 in stress analysis must be refused; 5 M T10 in heat conduction fits.
6. **Traps found**: Kratos goes on after a linear solve that failed. CalculiX's iterative solver has a fixed, loose
   stop. CalculiX with PaStiX works in single precision unless told otherwise and has given wrong answers. The Windows
   package of MUMPS on conda-forge is built without nested dissection.
7. **A small residual is not a small error, and sometimes it cannot be small.** On a slender bar the present limit of
   1e-10 is out of reach for rounding reasons, although the answer is right (my calc). Section 7 fixes an error measure in
   the energy norm instead: aim 1e-7, accept up to 1e-5, refuse above.
8. **Graphics card: later.** 8 GB hold about 1 M T10, no more than the processor route, and the gain is time only. OpenCL
   (AMGCL) is the way without licence questions; CUDA libraries must stay out of GPL code (my reading).
9. **For the plan**: ready Windows packages of MFEM (4.10) and preCICE (3.5.0) exist at MSYS2. The plan lists both under
   "No ready Windows build found".

---

## 0. What the program does today (read from the code)

| Area | Today | Where |
|---|---|---|
| scikit-fem | SuperLU (SciPy) up to 60,000 unknowns. Above that CG with a 3x3 block-Jacobi preconditioner, relative residual 1e-10, at most 50,000 iterations; the true residual is checked afterwards. If CG fails above 240,000 unknowns the run ends | modules/structural/run_skfem.py |
| FEniCSx | SuperLU through SciPy, or CG with Jacobi (1e-12) | modules/structural/fenicsx_la.py |
| CalculiX 2.24 | SPOOLES on one thread, because 8 threads gave wrong displacements in 2 of 10 identical runs (CalculiX 2.21) | modules/structural/run_calculix.py |
| Kratos 10.4.4 | Eigen `sparse_lu` | modules/structural/run_kratos.py |
| Elmer 26.1 | UMFPACK up to 60,000 unknowns; above that BiCGStabl(4) with ILU1, 1e-10, 20,000 iterations, stops if not converged | modules/structural/run_elmer.py |
| Memory check | for runs side by side: 0.4 GB + 60 kB per node against 70 % of the free memory. It is linear, so it cannot describe a direct solver | core/sidebyside.py |
| Refusal before the start | exists for the iterative full-wave solve of Elmer: 6.2 kB per unknown measured, twice that plus 100 MB asked for | modules/fullwave/run_elmer_fw.py |
| Hard memory cap | the Windows job object exists; its memory limits are not set | core/runctl.py |
| Adaptive meshes | at most 300,000 elements | modules/structural/adapt.py |
| Verdict limits | static 2 %, frequency 1 %, thermal 1 %, buckling 2 %, contact, harmonic, shock 3 %; reactions 2e-5 in the reaction benchmark | modules/structural/solvers.py, tests/bench_reaction.py |

Measured by the project (comments in run_skfem.py): at 57,000 unknowns CG took 3 s and 0.06 GB, SuperLU 74 s and 2 GB; at
240,000 unknowns SuperLU needed more than 17 GB.

---

## 1. How big is a model of 1 to 5 million elements

A T10 mesh with V corner nodes, E edges, F faces and T tetrahedra has (my calc, checked by direct counting on five meshes)
- nodes n = V + E, unknowns N = 3 n in stress analysis;
- node pairs that share an element, each node with itself included: P = V + 7 E + 12 F + 6 T;
- matrix entries 9 P in stress analysis, P in heat conduction.

These counts are exact and need only the mesh, so the matrix size is known before anything is assembled. For large meshes
E = V + T and F = 2 T (Euler's formula), which gives per T10 (my calc):

| Tetrahedra per corner node | nodes | unknowns | entries per row |
|---|---|---|---|
| 5.0 | 1.400 | 4.20 | 82.7 |
| 5.5 (used below) | 1.364 | 4.09 | 84.6 |
| 6.0 | 1.333 | 4.00 | 86.2 |

| T10 | nodes | unknowns | matrix entries | one value + 32-bit index (12 bytes) | one value + 64-bit index (16 bytes) | 3x3 blocks (8.4 bytes) |
|---|---|---|---|---|---|---|
| 1 M | 1.36 M | 4.09 M | 346 M | 4.2 GB | 5.5 GB | 2.9 GB |
| 2 M | 2.73 M | 8.18 M | 692 M | 8.3 GB | 11.1 GB | 5.8 GB |
| 5 M | 6.82 M | 20.5 M | 1,730 M | 20.8 GB | 27.7 GB | 14.6 GB |

(all my calc; bytes per entry as in "each nonzero requires 12 bytes (or 16 if using 8-byte integers) to store double
precision real values and their indices", https://arxiv.org/pdf/2204.01722)

- Elements with 4 nodes would be far smaller: 5 M T4 give 2.7 M unknowns and 115 M entries (my calc). The program uses T10
  by default (modules/structural/model.py), so all sizes in this file are for T10.
- Heat conduction with 5 M T10: 6.8 M unknowns, 193 M entries, 2.3 GB with 32-bit indices (my calc).
- The T4 mesh on the corner nodes alone has 7.5 to 8 times fewer unknowns and 42 to 45 entries per row (my calc). That is
  the coarse level of the p-multigrid in section 6.
- Published checks: a user with T10 models of about 100,000 to 400,000 elements reports 1,666,587 equations for one of the
  large ones (https://calculix.discourse.group/t/1958); 4.09 per element would make that 407,000 elements (my calc). The
  structural matrices of section 4.2 have 76 to 84 entries per row (my calc), as T10 meshes do.

**Assembly can need more than the solution.** An assembler that first lists all entries of all elements stores 900 numbers
with two 32-bit indices per T10: 14.4 kB, or 14.4 GB per million elements (my calc). The list has to be built and summed
in batches of elements. A user reports the same effect in CalculiX: 26 GB while "Determining matrix structure", about
7 GB in the solve (https://calculix.discourse.group/t/895).

---

## 2. Libraries on Windows: versions, sizes, licences

### 2.1 conda-forge (win-64) and PyPI

Read from https://api.anaconda.org/package/conda-forge/NAME and https://pypi.org/pypi/NAME/json. Sizes are downloads.

| Library | Version | Size | Licence as listed | Remarks |
|---|---|---|---|---|
| CHOLMOD (`libcholmod`, of `suitesparse` 7.10.1) | 5.3.1 | 0.92 MB | LGPL-2.1+ AND GPL-2.0+ AND Apache-2.0 | sparse Cholesky |
| `scikit-sparse` | 0.5.1 | 0.70 MB | BSD-2-Clause | Python interface to CHOLMOD; PyPI has source only |
| UMFPACK (`libumfpack`) | 6.3.5 | 0.36 MB | GPL-2.0+ | LU; interface `scikit-umfpack` 0.4.2 (BSD-3-Clause) |
| `mumps-seq` | 5.8.2 | 3.30 / 6.24 MB | CeCILL-C | smaller build needs Intel MKL; `mumps-mpi` has no Windows build; interface `python-mumps` 0.0.6 (BSD-2-Clause) |
| `petsc` / `petsc4py` | 3.26.2 | 8.17 / 1.62 MB | BSD-2-Clause | needs Intel MPI. No Windows build of `slepc` |
| `hypre` | 3.2.1 | 2.15 MB | Apache-2.0 | needs Microsoft MPI |
| `pyamg` | 5.4.1 | 1.77 MB | MIT | already in the program; wheel on PyPI |
| `metis` / `scotch` | 5.2.1 / 7.0.18 | 3.90 / 0.40 MB | Apache-2.0 / CeCILL-C | orderings |
| Intel MKL with PARDISO (`mkl`) | 2026.3.0 | 116 MB (PyPI wheel 183 MB) | LicenseRef-IntelSimplifiedSoftwareOct2022 | closed; interface `pypardiso` 0.4.7 (BSD-3-Clause) |
| `libcudss` | 1.0.0.35 | 144 to 158 MB (PyPI wheel 218 MB) | NVIDIA licence | closed; named only |
| `cupy` | 14.3.0 | 50 to 131 MB (PyPI wheels) | MIT | needs the CUDA libraries |
| `pastix` | 6.4.0 | - | LGPL-3.0+ | the library `libpastix` exists for Linux and macOS only |

Not on conda-forge: amgcl, pyamgcl, amgx, pyamgx, ginkgo, strumpack. No Windows build there: superlu, superlu_dist.

### 2.2 MSYS2 (ucrt64)

Read from https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-NAME; build scripts from
https://raw.githubusercontent.com/msys2/MINGW-packages/master/mingw-w64-NAME/PKGBUILD.

| Package | Version | Download / installed | Licence | Remarks |
|---|---|---|---|---|
| `mumps` | 5.9.2 | 6.21 / 103 MB | CeCILL-C | with METIS, SCOTCH, OpenBLAS; sequential, threaded and MPI variants |
| `calculix-ccx` | 2.23 | 3.74 / 13.7 MB | GPL-2.0+ | `ccx.exe` with SPOOLES and PaStiX, 32-bit integers; `ccx_i8.exe` with 64-bit integers, SPOOLES only. See the warning in 3.1 |
| `pastix` | 6.5.0 | 1.73 / 7.84 MB | LGPL | 32-bit integers (`PASTIX_INT64=OFF`) |
| `elmerfem` | 26.2.1 | 32.3 / 70.3 MB | GPL-2.0+ | `WITH_Mumps=ON`; no hypre |
| `suitesparse` | 7.14.1 | 5.54 / 33.9 MB | as in 2.1 | |
| `hypre` | 2.33.0 | 2.46 / 17.2 MB | Apache-2.0 OR MIT | |
| `petsc` | 3.26.1 | 217 MB / 1.06 GB | BSD-2-Clause | without MUMPS and hypre |
| `amgcl` | 1.5.1 | headers | MIT | |
| `frontistr` | 5.9 | 2.03 / 7.72 MB | MIT | another open structural code |
| `mfem`, `precice` | 4.10, 3.5.0 | 16.6, 1.65 MB | BSD-3-Clause, LGPL-3.0+ | for the plan, see "Result in short" 9 |

### 2.3 Traps in the ready-made packages

- **PETSc on Windows is plain PETSc.** "the Windows variant is CPU-only, real scalar, double precision, with 32-bit
  indices. Fortran bindings and the optional solver, HDF5, and FFTW integrations enabled on Unix are not included on
  Windows." (https://raw.githubusercontent.com/conda-forge/petsc-feedstock/main/recipe/README.md). So it brings neither
  MUMPS nor hypre, only its own solvers, GAMG multigrid among them.
- **It cannot share DOLFINx's environment.** The Windows package `fenics-libdolfinx` 0.11 asks for `impi_rt`
  >=2021.16.0,<2021.16.1, PETSc for >=2021.19.0,<2021.19.1, and hypre for Microsoft MPI (dependency lists of the packages,
  2.1). A matrix would have to go to a second environment through a file. The licence fields on conda-forge: `impi_rt`
  LicenseRef-IntelSimplifiedSoftwareOct2022, `msmpi` MIT.
- **MUMPS of conda-forge has no nested dissection on Windows** (my reading). Its build file never switches METIS, SCOTCH
  or PORD on. The source then falls back with "WARNING: METIS not available. Ordering set to default."
  (`src/ana_set_ordering.F` in https://mumps-solver.org/MUMPS_5.8.2.tar.gz). The users' guide: "It is strongly advised
  to interface MUMPS with external ordering packages" (https://mumps-solver.org/doc/userguide_5.9.2.pdf). For 3-D parts
  this costs memory. The MSYS2 package has METIS and SCOTCH.
- **CHOLMOD brings its nested dissection along**: "a modified version of METIS, embedded into the CHOLMOD library."
  (https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/dev/README.md). Whether the conda-forge build for
  Windows has it switched on is NOT CONFIRMED; one symbolic run with `order="metis"` shows it. The order has to be named:
  scikit-sparse's "default" is "Use the default method, which first tries AMD, then METIS."
  (https://scikit-sparse-dev.readthedocs.io/en/latest/reference/generated/sksparse.cholmod.CholeskyFactor.html).

### 2.4 NVIDIA

- **AMGX**: source files are marked "SPDX-License-Identifier: BSD-3-Clause" and the description says "Linux and Windows
  support" (https://github.com/NVIDIA/AMGX). Release notes of v2.3.0 and v2.4.0: "while AMGX has support for building in
  Windows, testing on Windows is very limited" (https://github.com/NVIDIA/AMGX/releases). The releases v2.4.0 (2023-10-25)
  and v2.5.0 (2025-12-21) contain source archives only, no Windows program. v2.5.0: "Minimum CUDA version raised from 10.0
  to 12.0, tested up to 13.0". Its own licence would fit. Against it: an own build, hardly tested on Windows, tied to the
  CUDA libraries (section 8).
- **cuDSS**, the direct solver for NVIDIA cards, is closed (https://docs.nvidia.com/cuda/cudss). It is named here only.

---

## 3. What each solver of the program can use

| Solver | In the program today | Could be added | Not possible or not fitting |
|---|---|---|---|
| CalculiX 2.24 | SPOOLES, ITERATIVE SCALING, ITERATIVE CHOLESKY (the shipped program contains the messages "PASTIX library is not linked" and "PARDISO library is not linked") | PaStiX, in an own build and in double precision only | PARDISO (licence). MUMPS, PETSc, hypre, CHOLMOD, AMGCL, AMGX: none of these names occurs in the manual or the source of 2.24 |
| Kratos 10.4.4 | Eigen `sparse_lu`; AMGCL on the processor; p-multigrid builder | CHOLMOD or UMFPACK, or AMGCL on the graphics card: both need an own build | PARDISO through MKL (licence) |
| Elmer 26.1 | UMFPACK (32-bit indices), Krylov solvers with ILU, internal multigrid | MUMPS, in an own build | hypre: the manual describes it for parallel runs only |
| FEniCSx 0.11 without PETSc | SuperLU, Jacobi-CG on SciPy matrices | CHOLMOD, pyamg or AMGCL on the same SciPy matrix | PETSc in the same environment (2.3) |
| scikit-fem | SuperLU, block-Jacobi CG | everything that takes a SciPy matrix: CHOLMOD, pyamg, petsc4py, python-mumps | - |

OpenRadioss, OpenFOAM, SU2, DualSPHysics and SPlisHSPlasH were not part of this study.

### 3.1 CalculiX

**Sources**: manual https://www.dhondt.de/ccx_2.24.pdf, source http://www.dhondt.de/ccx_2.24.src.tar.bz2, project
https://github.com/Dhondtguido/CalculiX, forum https://calculix.discourse.group.

- **SPOOLES**: "SPOOLES is very fast, but has no out-of-core capability: the size of systems you can solve is limited by
  your RAM memory. With 32GB of RAM you can solve up to 1,000,000 equations."
- **Iterative solvers**: "calculations for a hemisphere were about nine times faster with the ITERATIVE SCALING solver,
  and three times faster with the ITERATIVE CHOLESKY solver than with SPOOLES. For two-dimensional structures such as
  plates or shells, the performance might break down drastically and convergence often requires the use of Cholesky
  pre-conditioning." Their stop is fixed in the source and cannot be tightened from the input (`src/pcgsolver.c`:
  `c1=0.005`; `src/preiter.c`: `niter=5000000`): the run ends when the largest residual falls below 0.5 % of the mean
  load entry of the scaled system. The mean is taken over the loaded equations with CHOLESKY and over all equations with
  SCALING. Section 7 shows what that means.
- **PaStiX, the default when it is compiled in**, factorises in single precision unless `PASTIX_MIXED_PRECISION=0`
  (`src/pastix.c`). The author about wrong slender beams: "the way PastiX is adressed in CalculiX it solves directly in
  single precision and iterates in double precision. Solving directly in double precision should solve the issue."
  (https://github.com/Dhondtguido/CalculiX/issues/51). The error of that run went only from 3.4318 to 3.3721 in 50
  iterations and the run still ended as successful. A pending change says the same: "PaStiX reports success after
  IPARM_ITERMAX refinement iterations even if a mixed-precision solve did not reach double-precision accuracy"
  (https://github.com/Dhondtguido/CalculiX/pull/352). Forum: shells "completely wrong" with PaStiX, cured by the same
  setting (https://calculix.discourse.group/t/1169). A user of PrePoMax found that even `0` does "not always work for
  extremely large thickness to spans/length ratio (about 1:1000 and higher)" (https://prepomax.discourse.group/t/2016).
- **The MSYS2 build must not be used in single precision** (my reading, NOT TESTED): its patch
  `ccx_adapt_main_pastix.patch` passes `x` to the solver instead of `buffer`, but still copies `buffer` back into `x`
  afterwards. The solution would be overwritten by the load vector.
- **Threads**: conda-forge repaired SPOOLES in build 1006. The note to the first patch: "This is the defect that
  corrupts the factorization." and "the same reproducer still fails 8 runs in 2000 on x86_64."
  (https://raw.githubusercontent.com/conda-forge/spooles-feedstock/main/recipe/patches/0001-MT-add-acquire-release-primitives-and-order-the-work.patch).
  The CalculiX recipe demands that build, because older ones "returned silently wrong results", and records one more,
  unexplained case that lands "356x the block maximum away from its reference"
  (https://raw.githubusercontent.com/conda-forge/calculix-feedstock/main/recipe/Makefile_MT). Forum: first buckling
  factor 48.2, but 1.75 and 1.88 in 2 of 10 runs on 4 processors (https://calculix.discourse.group/t/2051). The rule
  "one thread" stays right.
- **Large factorisations**: another SPOOLES patch repairs an overflow, "any factorization with more than ~46k fronts is
  exposed", by widening a product to `long int`
  (https://raw.githubusercontent.com/conda-forge/spooles-feedstock/main/recipe/patches/0006-I2Ohash-fix-int-overflow-in-the-bucket-index.patch).
  On Windows `long` has 32 bits (https://learn.microsoft.com/en-us/cpp/cpp/data-type-ranges), so the repair may not work
  there (my reading, NOT CONFIRMED).
- **PaStiX on Windows at large size**: T10 models with contact above 250,000 elements ended without a message (exit code
  3221225725, stack overflow), 1,666,587 equations among them (https://calculix.discourse.group/t/1958).
- **What the solver left over can be read out** (my reading, NOT TESTED): `RF` is the force that the stresses exert on a
  node (`src/resultsmech.f`, "calculation of the nodal forces"), and `*NODE PRINT` writes it with seven digits for any
  node (`src/printoutnode.f`). At a node that is not held, the load minus `RF` is the residual.

### 3.2 Kratos

**Sources**: https://github.com/KratosMultiphysics/Kratos (branch master; the names were also found in the installed
10.4.4).

- The program's Kratos is a processor-only build: it reports "compiled without VexCL support". The graphics card needs a
  build with `AMGCL_GPGPU=ON`, which the project's Windows script does not set.
- AMGCL's defaults there are not made for elasticity
  (https://raw.githubusercontent.com/KratosMultiphysics/Kratos/master/kratos/linear_solvers/amgcl_solver.h): `ilu0`,
  `gmres`, `aggregation`, at most 100 iterations, tolerance 1e-6, `provide_coordinates` false. With
  `provide_coordinates: true` it builds the rigid body motions.
- **A failed linear solve does not stop the run.** The standard builder calls `mpLinearSystemSolver->Solve(rA, rDx, rb);`
  and drops the returned value
  (https://raw.githubusercontent.com/KratosMultiphysics/Kratos/master/kratos/solving_strategies/builder_and_solvers/residualbased_block_builder_and_solver.h).
- **Its residual can be read out all the same** (my reading, NOT TESTED). After the solve both builders assemble the
  right-hand side again with the new displacements and store its negative as the reaction of every unknown, held or not
  (`rDof.GetSolutionStepReactionValue() = -b[i];`, same file). At a node that is not held this is the force out of
  balance. The strategy does it when `compute_reactions` is on
  (https://raw.githubusercontent.com/KratosMultiphysics/Kratos/master/kratos/solving_strategies/strategies/residualbased_linear_strategy.h).
  The program has it on already, but reads the held nodes only (run_kratos.py).
- **p-multigrid**: `builder_and_solver_settings.type = "p_multigrid"` in the structural solver. Default tolerance 1e-8,
  at most 100 iterations, coarse level in double or single precision; it knows lines, triangles with 3 / 6 and
  tetrahedra with 4 / 10 nodes only (`p_multigrid_builder_and_solver.cpp`, `p_multigrid_utilities.hpp`). A failure is
  one line on the error stream, "failed to solve the assembled system", and the run goes on; with `verbosity` 0 there
  are "No messages, not even in case of failure".
- AMGCL's rigid body motions and 3x3 blocks can be used together there: "Can only combine block matrices with
  coordinates in 3D" (`amgcl_solver_impl.hpp`).
- Its matrix is a uBLAS compressed matrix with 64-bit indices, 16 bytes per entry (my calc from `ublas_interface.h` and
  https://raw.githubusercontent.com/boostorg/ublas/develop/include/boost/numeric/ublas/fwd.hpp).

### 3.3 Elmer

Manual https://mirrors.nic.funet.fi/index/elmer/doc/ElmerSolverManual.pdf: "Elmer may be also compiled with Mumps,
SuperLU, and Pardiso. The licensing scheme of these software do not allow the distribution of precompiled binaries but
everybody may themselves compile a version that includes these solvers." The stop is the relative residual
||Ax-b||/||b||. A solve that does not converge stops the run by default, which is the safe behaviour that Kratos lacks.
BoomerAMG is described for parallel runs only; the program has the serial build. With `Calculate Loads`, which the
program sets, Elmer can "evaluate the nodal loads after the solution has been computed", f = A0 x - b with the matrix
before the supports were put in (12.2 of the manual). At a node that is not held this is the residual.

### 3.4 FEniCSx and scikit-fem

Both hand their matrix to SciPy already. Everything in section 11 for the own route therefore also works on a DOLFINx
matrix. That is the reserve if Kratos fails: other element code, same multigrid.

---

## 4. Direct solvers: memory and time against size

### 4.1 Same T10 mesh, five equation solvers, three programs (NAFEMS LE10)

**Source**: https://www.seamplex.com/feenox/tests/nafems/le10/ with its three PDF files (description and reports for
tetrahedra and hexahedra, 2023-09-29). One thread on a Xeon Platinum 8259CL at 2.5 GHz with 16 GB; CalculiX 2.21, PETSc
3.19.5. "In all cases, default tolerances have been used."

Finest mesh (659,302 unknowns in CalculiX, 678,393 in the others) and power laws fitted to the six meshes above 90,000
unknowns (my calc; the laws miss the published memory by at most 1 % for direct and 9 % for multigrid solvers):

| Program and solver | Stress at D (MPa) | Memory (GB) | Wall time (s) | Memory law (GB) | Time law (s) |
|---|---|---|---|---|---|
| CalculiX, SPOOLES | -5.374 | 7.97 | 815 | 1.257e-7 N^1.341 | 4.19e-9 N^1.938 |
| FeenoX, MUMPS | -5.374 | 11.28 | 162 | 3.071e-7 N^1.297 | 9.63e-8 N^1.581 |
| Reflex, MUMPS | -5.374 | 11.59 | 201 | 4.923e-7 N^1.263 | 3.46e-7 N^1.501 |
| FeenoX, PETSc GAMG | -5.374 | 2.85 | 96 | 1.886e-6 N^1.055 | 1.17e-5 N^1.186 |
| Reflex, PETSc GAMG | -5.374 | 2.92 | 120 | 3.795e-6 N^1.006 | 1.27e-5 N^1.196 |
| Reflex, hypre | -5.374 | 3.35 | 146 | 6.646e-6 N^0.977 | 1.05e-5 N^1.225 |
| CalculiX, ITERATIVE CHOLESKY | -5.374 | 0.78 | 125 | 1.048e-6 N^1.009 | 1.82e-6 N^1.345 |
| CalculiX, ITERATIVE SCALING | -5.374 | 0.78 | 185 | 1.048e-6 N^1.009 | 9.50e-7 N^1.423 |

- **Same mesh, same answer.** On all 16 T10 meshes the direct and the multigrid solvers of the three programs print the
  same stress to all four digits. ITERATIVE SCALING differs by at most 0.02 %, ITERATIVE CHOLESKY by at most 0.11 %; on
  the 20-node hexahedra the programs differ by at most 0.04 % (my calc).
- Doubling the size costs a direct solver 2.5 times the memory, a multigrid solver 2.0 times (my calc).
- 20-node hexahedra need more: at 1 M unknowns the laws give 24.6 GB with SPOOLES against 13.9 GB on T10 (my calc).

### 4.2 Bulky industrial parts

**Source**: T. Mary, thesis 2017, https://mumps-solver.org/doc/Thesis_TheoMary.pdf, Tables 1.3 and 1.4 (factors in full
rank, double precision). Theory there: "for a three-dimensional problem, the total amount of computations and the memory
consumption are proportional to O(n2) and O(n4/3), respectively (George, 1973). This limits the scope of direct methods on
very large problems".

| Matrix | Unknowns | Factors | Factors / SPOOLES law of 4.1 (my calc) |
|---|---|---|---|
| perf008d (EDF, Code_Aster) | 1.9 M | 52.6 GB | 1.6 |
| perf008ar | 3.9 M | 129.8 GB | 1.5 |
| perf008cr | 7.9 M | 341.1 GB | 1.5 |
| perf008ar2 | 31.1 M | 2.1 TB | 1.5 |
| perf009ar | 5.4 M | 40.5 GB | 0.3 |
| Serena | 1.4 M | 23.1 GB | 1.1 |
| Queen_4147 | 4.1 M | 114.5 GB | 1.2 |
| Hook_1498 | 1.5 M | 12.2 GB | 0.5 |
| audikw_1 | 0.9 M | 10.5 GB | 0.8 |

- The first three points give 22.0 GB x (N / 1e6)^1.324; theory says 4/3. The law then predicts 2.08 TB for perf008ar2,
  which the source gives as 2.1 TB (my calc). The growth law holds over a factor of 16 in size.
- **The number of unknowns alone does not predict a direct solver**: at equal size the shape of the part changes the
  factors by a factor of 5 (0.3 to 1.6). A forecast has to look at the matrix (section 9).
- The element type is not stated (NOT CONFIRMED); 76 to 84 entries per row fit T10.

### 4.3 CalculiX: other published figures

- Windows PC with 64 GB, committed memory (https://calculix.discourse.group/t/130/46):

| Nodes | Unknowns (3 per node) | PaStiX | PARDISO | Time PaStiX / PARDISO |
|---|---|---|---|---|
| 489,035 | 1.47 M | 39 to 45 GB | 29 to 31 GB | 0:08 / 0:11 to 0:13 h |
| 822,105 | 2.47 M | 46 GB | 34 GB | 0:09 / 0:11 h |
| 1,051,596 | 3.15 M | 71 GB | 57 GB | 0:25 / 0:39 h |
| 1,248,281 | 3.74 M | 115 to 119 GB | 72 GB | 1:23 to 1:34 / 0:46 h |
| 1,871,515 | 5.61 M | 161 GB | 103 to 108 GB | 7:30 / 2:16 to 2:21 h |

  The author's remark: "Problem time started to increase rapidly for Committed Memory exceeding about 166% of core size."
  Windows moves the rest to the page file, so a model that is too large does not fail; it crawls. These figures are 0.7 to
  1.9 times the SPOOLES law of 4.1 (my calc).
- https://github.com/Dhondtguido/CalculiX/pull/356 (Apple M5 Pro, 18 threads, PaStiX): 1.25 M equations 41.3 s and 17.1
  GiB with LU, 31.3 s and 11.2 GiB with LDL^T; "displacements and stresses within a relative 2e-6". The PaStiX interface
  of 2.24 uses LU for every matrix; this pending change would save a third of the memory (my calc).

### 4.4 What that means for 1, 2 and 5 million T10 (my calc)

| T10 | Unknowns | SPOOLES law | MUMPS law | Bulky parts, factors only | GAMG law | hypre law | CalculiX iterative law |
|---|---|---|---|---|---|---|---|
| 0.25 M | 1.0 M | 14 GB | 19 GB | 23 GB | 4.1 GB | 4.9 GB | 1.2 GB |
| 0.5 M | 2.0 M | 37 GB | 47 GB | 57 GB | 8.6 GB | 9.7 GB | 2.4 GB |
| 1 M | 4.1 M | 92 GB | 116 GB | 142 GB | 18 GB | 19 GB | 4.9 GB |
| 2 M | 8.2 M | 234 GB | 284 GB | 356 GB | 37 GB | 38 GB | 9.9 GB |
| 5 M | 20.5 M | 800 GB | 932 GB | 1,196 GB | 97 GB | 92 GB | 25 GB |

With 24 GB for the solver a 32 GB PC reaches 1.07 M unknowns (bulky), 1.22 M (MUMPS law) or 1.50 M (SPOOLES law), which
is 0.26 to 0.37 M T10. One-thread times at 1 M T10 on the machine of 4.1: SPOOLES 7.6 h, MUMPS 0.8 h, GAMG 0.2 h, hypre
0.4 h, CalculiX iterative 0.4 to 0.7 h. All of these are extrapolations by up to a factor of 30 in size; the memory laws
of the multigrid solvers are straight lines, the direct ones were checked in 4.2.

### 4.5 Integer limits

On Windows "only pointers expand to 64 bits; all other basic data types (integer and long) remain 32 bits in length"
(https://learn.microsoft.com/en-us/windows/win32/winprog64/abstract-data-models). A solver with 32-bit indices ends at
2^31 = 2.15e9 entries (my calc):
- factors: 17.2 GB, reached near 0.8 M (bulky) to 1.2 M unknowns (SPOOLES law). The present Elmer build ("umf4num: -1" at
  150,000 unknowns, run_elmer.py) and the 32-bit builds of PaStiX end earlier than the memory does;
- matrix with one value per entry: 25 M unknowns, so 5 M T10 still fit; in 3x3 blocks nine times later.

---

## 5. Out-of-core and low rank

**Out-of-core.**
- MUMPS `ICNTL(22)=1`: "In this version only the factors are written to disk during the factorization phase and will be
  read each time a solution phase is requested." Low-rank factors are not written to disk
  (https://mumps-solver.org/doc/userguide_5.9.2.pdf). The working part stays in memory. For perf008ar2 the thesis gives
  3,187 GB in total and 2.1 TB of factors, so about a third of the total stays (my calc). The same share at 1 M T10
  would be roughly 40 GB (MUMPS law) to 70 GB (bulky), and up to 142 GB would go to the disk and back (my calc).
- CalculiX can go out-of-core with PARDISO only (MSYS2 patch `ccx_ooc.patch`), and PARDISO is excluded by its licence.

**Block low rank (BLR).**
- Theory: factors grow like n log n instead of n^(4/3) if the rank stays bounded, like n^1.17 if it grows with the mesh
  (thesis, Tables 1.1 and 4.6).
- perf008ar2 with threshold 1e-9: 1,156 GB in total instead of 3,187 GB, 975 GB when the contribution blocks are
  compressed too (Table 9.6), that is 31 to 36 % (my calc).
- Mixed precision plus low rank: "memory consumption by up to 3.5×"
  (https://eprints.maths.manchester.ac.uk/2841/1/paper.pdf).
- A plasma code, factors as preconditioner (https://arxiv.org/pdf/1907.13442, largest case): MUMPS 101.0 GB without
  compression, 81.3 / 75.5 / 67.5 / 53.7 GB at 1e-16 / 1e-12 / 1e-8 / 1e-4. PaStiX 6: 65.1 GB without, 47.6 / 40.7 /
  32.0 / 17.4 GB, with the remark that these numbers "may not all be accurate to the last digit". All PaStiX runs at
  1e-4 and almost all at 1e-8 failed to converge.
- Even the best published factor of 3.5 leaves 26 to 41 GB at 1 M T10 (my calc). It would move the limit on 32 GB from 1.1
  to 1.2 M unknowns up to 2.8 to 3.2 M, not to 4 M (my calc).

**Error control of low rank.** The threshold is `CNTL(7)`: "This parameter can be used to control the backward error of
the final solution". 1e-9 "leads to an accurate enough solution for this class of problems" (thesis, on the EDF
matrices); there the scaled residual rises from about 1e-15 to between 4.5e-13 and 5.0e-08 (Table 5.11). MUMPS reports
the backward error (`ICNTL(11)=2`) and, at extra cost, a bound of the forward error (`ICNTL(11)=1`, RINFOG(9)).

**Why it is not proposed for the first release**: the memory "cannot be predicted at the analysis due to low-rank
compression" (thesis, Table 9.6). That contradicts the demand for a forecast before the start.

---

## 6. Multigrid for elasticity

### 6.1 The six rigid body motions

- PETSc: "Smoothed aggregation requires an explicit representation of the (near) null space of the operator for optimal
  performance." and "For elasticity, where rotational rigid body modes are required to complete the near null-space you
  can use MatNullSpaceCreateRigidBody()" (https://petsc.org/release/manual/ksp/).
- hypre: `HYPRE_BoomerAMGSetInterpVectors` takes "rigid body modes for linear elasticity problems. This can only be used
  in context with nodal coarsening and still requires the user to choose an interpolation."; "For elasticity problems, a
  large strength threshold, such as 0.9, is often better." (https://hypre.readthedocs.io/en/latest/api-sol-parcsr.html).
- pyamg: the argument `B` of `smoothed_aggregation_solver` holds "Right near-nullspace candidates stored in the columns of
  an NxK array." Left out, it is one constant vector
  (https://pyamg.readthedocs.io/en/latest/generated/pyamg.aggregation.html).
- What they are worth, published by AMGCL for a connecting rod with 81,657 unknowns
  (https://amgcl.readthedocs.io/en/latest/tutorial/Nullspace.html, tolerance 1e-8):

| Setting | Iterations | Solve (s) | Preconditioner memory |
|---|---|---|---|
| no information | 698 | 9.47 | 70 M |
| 3x3 blocks | 197 | 3.18 | 92 M |
| six rigid body motions | 63 | 1.20 | 132 M |
| the same, blocks and single precision inside | not printed | 0.71 | 41 M |

- Same picture on a slender bar (length : height = 60, 3,240 unknowns, pyamg): 764 iterations without the rotations, 14
  with them, 3,314 with block-Jacobi alone (relative residual 1e-6; my calc, 7.3).

### 6.2 Quadratic tetrahedra: coarsen the element order first

H. Yang, https://arxiv.org/pdf/1503.01287, unit cube, T10, residual reduced by 1e11, at 2,187 / 14,739 / 107,811 / 823,875
unknowns:
- a black-box multigrid as CG preconditioner on the vector Laplacian needs 22 / 25 / 36 / 64 iterations, it grows with the
  mesh. Separating corner and mid-side unknowns first: 26 / 29 / 29 / 29;
- linear elasticity (Poisson's ratio 0.300 from the given constants, my calc), CG with one Gauss-Seidel step before and
  after: **40 / 43 / 43 / 42** iterations; two steps: 28 / 27 / 27 / 27;
- "the damped Jacobi smoother does not work for this test problem".

p-multigrid "is observed to be robust for finite element discretizations on unstructured meshes"
(https://arxiv.org/pdf/2204.01722).

### 6.3 Nearly incompressible material

Farrell and others, https://arxiv.org/pdf/2002.02051, Table 2 (3-D, cubic elements, residual reduced by 1e8, at most 200
iterations), hypre BoomerAMG at 23,871 / 185,115 / 1,458,867 unknowns:

| Poisson's ratio (my calc from their parameter) | Iterations |
|---|---|
| 0.333 | 45 / 52 / 56 |
| 0.476 | 80 / 90 / 97 |
| 0.4975 | more than 200 on every mesh |

"standard geometric and algebraic multigrid methods fail for this problem"; also "locking may occur". PETSc lists "highly
incompressible elasticity" among the sources of trouble. The program allows up to 0.4995 (model.py), so large models need
their own, lower limit.

### 6.4 Thin and stretched parts

- PETSc names "highly stretched grids or highly anisotropic problems" and "large jumps in material coefficients with
  complex geometry (AMG is particularly well suited to jumps in coefficients, but it is not a perfect solution)" (same
  page).
- The CalculiX manual warns of a drastic breakdown on plates and shells (3.1).
- LE10 itself is a flat thick plate and is unproblematic for all multigrid solvers of 4.1.
- No published T10 study of thin plates at millions of unknowns was found (NOT CONFIRMED). LM6 and LM12 test it.

### 6.5 Contact and constraints

- Wiesner and others, https://arxiv.org/pdf/1912.09056: "the resulting linear systems after condensation suffer from some
  challenging matrix properties which cause severe convergence problems for standard preconditioning techniques. In
  particular, the matrices tend to be non-diagonally dominant". Their own special multigrid reached 23.9 M unknowns on
  480 processes.
- Smoothed aggregation "is recommended for symmetric positive definite systems" (PETSc). Lagrange multipliers make the
  matrix indefinite, friction makes it unsymmetric.
- Consequence: contact, friction, ties by multipliers and MPC constraints stay on direct solvers and end where these end.

### 6.6 Memory

| Published case | Matrix entries | Memory of the preconditioner | the same in bytes per matrix entry (my calc) |
|---|---|---|---|
| Serena, 1.39 M unknowns, AMGCL one value per entry | 64.5 M | 1.82 G | 30.3 |
| Serena, 3x3 blocks, double | 64.5 M | 1.04 G | 17.3 |
| Serena, 3x3 blocks, single inside | 64.5 M | 585 M | 9.5 |
| Rod, six rigid body motions, double | 3.17 M | 132 M | 43.7 |
| Rod, the same, blocks and single inside | 3.17 M | 41 M | 13.6 |

Sources: https://amgcl.readthedocs.io/en/latest/tutorial/Serena.html and the rod page of 6.1 (M and G are powers of
1024). The numbers include the preconditioner's own copy of the matrix (its finest level alone is printed with 1.50 G
for Serena, 25 bytes per entry, my calc). Kratos keeps its matrix besides. PETSc's rule of thumb: "Grid complexity
should be well under 2.0 and preferably around 1.3 or lower."

With the p-multigrid only the T4 level needs the algebraic hierarchy, and it has 8 times fewer unknowns. Estimates per
million unknowns (my calc, NOT TESTED):
- own route: matrix in 3x3 blocks 0.72 GB, with T4 level, hierarchy and vectors 1.10 to 1.15 GB;
- Kratos: matrix 1.36 GB, plus 0.35 GB with p-multigrid, or 1.5 GB with AMGCL in blocks, or 3.7 GB with AMGCL and rigid
  body motions without blocks (about 1.2 GB if blocks, motions and single precision work together as in AMGCL's tutorial);
  its model data come on top (no published figure: NOT CONFIRMED).

---

## 7. When to stop, and what error of the answer it means

### 7.1 The residual is not the error

- PETSc on its tolerances: they "do not directly use the error of the equation"
  (https://petsc.org/release/manualpages/KSP/KSPSetTolerances/).
- Arioli and Manzini: "the stopping criteria based on the Euclidean norm of the residual b - Au may be totally
  unsatisfactory and frequently misleading" (https://epubs.stfc.ac.uk/manifestation/2463/armaRAL2005004.pdf). They stop
  on the energy norm of the error, relative to the energy of the solution, with h or h^2 as reasonable limits.
- The other direction, too strict: "a fixed residual relative convergence tolerance can result in significant
  over-iteration" (https://arxiv.org/pdf/2305.10965). Example in https://arxiv.org/pdf/1611.08967, Table 1: 1e-7 on the
  residual takes 15 multigrid cycles for a total error of 0.0741, two cycles already give 0.0821.
- Total error squared = iteration error squared + mesh error squared, in the energy norm (same paper). An iteration
  error of 1e-5 next to a mesh error of 1e-2 is invisible (my calc).

### 7.2 How to measure it

- **Inside CG** (Hestenes and Stiefel, in the report of Arioli and Manzini): with step length alpha_j, residual r_j and
  preconditioned residual z_j, the squared energy error at step k is at least the sum of alpha_j r_j^T z_j over the next d
  steps. "d = 5 or d = 10 are successful compromises when the convergence is reasonably fast, i.e. the preconditioner is
  effective".
- **From outside, for any solver**: residual r = load minus nodal force of the elements, at every unknown that is not
  held. Each solver gives it from its own elements: scikit-fem and DOLFINx as b - A x, Kratos from its reactions (3.2),
  CalculiX from `RF` (3.1), Elmer from its nodal loads (3.3). Then sqrt(r^T M r) / sqrt(b^T x) with one multigrid cycle
  M of route A in place of the inverse of the matrix (my formula). For an exact inverse this is the relative energy
  error itself.
- **Not with the program's matrix for another solver**, unless all elements have straight edges: two programs may
  integrate curved elements differently, and that difference is no solver error.
- **What this check does not see**: displacements that were damaged on their way into the program. The comparison of A
  and B at every node sees them (LM7).
- **Reactions**: load plus reactions equal the residual summed over the unknowns that are not held, direction by direction
  (Appendix B). On slender parts the energy error does not bound this sum tightly, so it has its own stop in 7.4.
- **Rounding floor**: in double precision ||b - A x|| cannot be pushed much below 2.2e-16 x ||A|| x ||x|| (my rule of
  thumb, largest-entry norms).

### 7.3 Small experiment (my calc)

Cantilever of T4 elements, end load, E 210,000 MPa, Poisson's ratio 0.3, known exact solution of the equations. Iterations
until the relative residual, computed from the solution itself, falls below 1e-4 / 1e-6 / 1e-8:

| Length : height, unknowns | CG with block-Jacobi | CG with multigrid, no rotations | CG with multigrid and rigid body motions | Rounding floor of the relative residual (rule of 7.2) |
|---|---|---|---|---|
| 1.3, 1,176 | 122 / 138 / 154 | 26 / 31 / 34 | 6 / 9 / 11 | 3.6e-13 |
| 10, 3,000 | 495 / 509 / 571 | 109 / 112 / 118 | 9 / 12 / 15 | 7.1e-11 |
| 60, 3,240 | 2,953 / 3,314 / not reached | 665 / 764 / not reached | 11 / 14 / 17 | 7.0e-9 |

- **The present limit is out of reach for slender parts.** run_skfem.py asks CG for 1e-10 and then allows a true relative
  residual of 1e-9 at most. On the 60 : 1 bar the best run stays at 5.9e-9, and finer meshes have a higher floor. Such a
  model falls back to the direct solver; above 240,000 unknowns the run ends with "the iterative solve did not converge"
  although the answer may be good (from the code and this experiment; NOT TESTED at that size). This needs a change in
  run_skfem.py, whatever else is built.
- In these runs the relative energy error was below a tenth of the relative residual, and the error of the tip
  displacement was the square of the energy error.
- **The estimate with d = 10 is good only with a good preconditioner**: 0.62 to 1.00 of the true error with rigid body
  motions, down to nearly 0 with slow convergence.
- **CalculiX's fixed stop**, rebuilt on these bars: relative residual 0.01 to 0.04 and energy error 1e-4 to 2.3e-3. That
  is far looser than the other programs, and it explains the 0.11 % of 4.1.

### 7.4 Limits for this program (fixed here)

| Step | Limit | Reason |
|---|---|---|
| CG stops | estimated relative energy error 1e-7 (d = 10) and residual sum in each direction 1e-6 of the summed absolute nodal loads; or the rounding floor is reached | 100 times better than what is accepted, so an estimate that is 10 times too small does no harm; the residual sum is exactly what the reactions miss |
| Result is accepted | relative energy error at most 1e-5, measured from outside in double precision | one thousandth of the tightest verdict limit (1 %). If all of it sat in one of a million equal elements, the stress there would be off by 1 %, no more than that limit (my calc) |
| Otherwise | refused, with the reached error in the message | a large model must not be judged on an unfinished solve |

---

## 8. Single precision and the graphics card

- **Single precision only inside.** Refinement in double precision converges when condition number times rounding error
  of the inner solver stays well below 1, for single precision a condition number below about 1.7e7 (condition from
  https://eprints.maths.manchester.ac.uk/2841/1/paper.pdf, number my calc). Slender and thin parts exceed it. That is
  what went wrong in CalculiX (3.1). The gain where it works: "a factor 2 in both execution time and memory consumption"
  with MUMPS (same paper). MUMPS has it as `ICNTL(47)=1`, only if built with `-DSINGLEINDOUBLE` and not out-of-core.
- **Single-precision multigrid inside double-precision CG is published practice** (same paper). "low precision
  preconditioners can only be used to accelerate an iterative method that can handle non-constant preconditioners", for
  example "flexible Krylov solvers" (https://arxiv.org/pdf/2007.06674).
- **What a graphics card brings** (AMGCL on Serena, link in 6.6): processor 29.4 s, single precision inside 26.4 s, GTX
  1050 Ti 6.4 s, "about 4 times faster". "The CUDA backend does not support block value types", therefore the tutorial
  goes through VexCL, which "may use either OpenCL, CUDA, or OpenMP". The published run used CUDA there; no time with
  OpenCL is given.
- **What fits on 8 GB**: with 7 GB usable and eight vectors, 18.0 bytes per matrix entry (double matrix in blocks,
  single-precision hierarchy) allow 4.4 M unknowns, 22.0 bytes with rigid body motions 3.6 M (my calc). That is about 1 M
  T10. The card does not extend the size range of a 32 GB PC; it only saves time.
- **Licence**: "You may not use the SDK in any manner that would cause it to become subject to an open source software
  license." (https://docs.nvidia.com/cuda/eula/index.html). My reading: no CUDA library may be linked with GPL code. A
  separate program may bring the files that the terms name as distributable; the program does that for DualSPHysics
  already (packaging/third_party_notices.py). AMGCL (MIT) with OpenCL has no such term.
- **Not needed first**: 1 M T10 is a matter of minutes on the processor by the GAMG law of 4.1 (about 14 min on one
  thread, my calc).

---

## 9. Memory forecast before the start

### 9.1 What to compare with

- Windows refuses memory at the commit limit, not when the physical memory is full: CommitLimit is "The current maximum
  number of pages that can be committed by the system without extending the paging file(s)."
  (https://learn.microsoft.com/en-us/windows/win32/api/psapi/ns-psapi-performance_information).
- `ullAvailPageFile`: "The maximum amount of memory the current process can commit, in bytes."; `ullAvailPhys` is the free
  physical memory (https://learn.microsoft.com/en-us/windows/win32/api/sysinfoapi/ns-sysinfoapi-memorystatusex).
- **Available = min(ullAvailPhys, ullAvailPageFile) - reserve**, reserve 4 GB (my choice) unless the user sets another
  value. The page file does not count, because a solver that uses it crawls (4.3).

### 9.2 Formulas

| Route | Forecast | Known before the start |
|---|---|---|
| Matrix | 9 P x 12 bytes (scikit-fem, FEniCSx), 9 P x 16 bytes (Kratos), P x 76 bytes in 3x3 blocks | exactly, from the mesh (section 1) |
| Assembly | 14.4 kB x elements in one batch + the finished matrix | exactly, if done in batches |
| CHOLMOD | matrix + 8 bytes x nnz(L) x k1 | nnz(L) from the symbolic step. The numeric step comes only with `factorize()` |
| SPOOLES in CalculiX | nnz(L) of the same mesh from CHOLMOD x k2; without CHOLMOD the larger of the laws of 4.1 and 4.2 | nearly; the orderings differ |
| UMFPACK, SuperLU | not used above 60,000 unknowns | - |
| Own multigrid route | a0 + a1 x unknowns, first guess 0.4 GB + 1.15 GB per million | after calibration |
| Kratos | b0 + 16 bytes x 9 P + b1 x unknowns + b2 x elements | b1 first guess 0.35 GB per million; b2 unknown, to be measured |
| CalculiX iterative | c0 + c1 x unknowns, first guess 1.2 GB per million | after calibration |
| MUMPS, if ever used | INFOG(16) / (17) after the analysis, in millions of bytes | "As a first general approach, we advise the user to rely on the estimations provided during the analysis phase." |

- CHOLMOD keeps "nnz(L) from last analysis", "flop count from last analysis" and "peak memory usage in bytes"
  (https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/dev/CHOLMOD/Include/cholmod.h). In scikit-sparse
  "The constructor computes the symbolic analysis of the matrix" and "The numeric factorization is not computed until
  factorize() is called" (address in 2.3); it offers `nnz` and `colcount`. That both are filled before `factorize()`,
  and the memory of the ordering step itself: NOT CONFIRMED.
- k1 covers the padding and the indices of CHOLMOD's blocks, k2 the difference between CHOLMOD and SPOOLES. Both come from
  the calibration.
- **Calibration**: the constants are measured once on three sizes up to 0.25 M unknowns, multiplied by 1.3 and then
  frozen. The published GAMG figures scatter by a factor of 1.27 between neighbouring meshes (3.46 to 4.39 GB per
  million unknowns, my calc), hence 1.3. The test LM14 uses other sizes and other parts.

### 9.3 Published checks of the laws (my calc)

| Case | Published | SPOOLES law | MUMPS law |
|---|---|---|---|
| CalculiX, LU, 1.25 M equations (4.3) | 18.4 GB (17.1 GiB) | 18.8 GB | 24.8 GB |
| Forum, PARDISO, 1.47 / 3.15 / 5.61 M | 29 to 31 / 57 / 103 to 108 GB | 23 / 65 / 141 GB | 31 / 82 / 174 GB |
| Forum, PaStiX, 1.47 / 3.74 / 5.61 M | 39 to 45 / 115 to 119 / 161 GB | 23 / 82 / 141 GB | 31 / 103 / 174 GB |
| perf008ar, 3.9 M | 130 GB | 87 GB | 109 GB |
| perf009ar, 5.4 M | 41 GB | 134 GB | 166 GB |

A law in N alone is wrong by factors between 0.3 and 1.9. It serves to refuse the hopeless, not to admit the doubtful.

### 9.4 A cap for the case that the forecast is wrong

`ProcessMemoryLimit` of a job object "specifies the limit for the virtual memory that can be committed by a process", and
`PeakProcessMemoryUsed` returns the peak
(https://learn.microsoft.com/en-us/windows/win32/api/winnt/ns-winnt-jobobject_extended_limit_information). The program
already creates such a job (core/runctl.py) without these limits. Set the limit to "available" of 9.1: the solver that
outgrows its forecast ends, the rest of the PC does not suffer. Write forecast and peak into the run record.

---

## 10. What exists as benchmarks, and how to show that big equals small

### 10.1 Exact solutions that can be scaled up

- **A field that the elements contain exactly.** The finite element solution is "the best approximation to the
  full-space solution u in respect to the energy norm" (https://en.wikipedia.org/wiki/C%C3%A9a%27s_lemma), so a field
  inside the element space is reproduced exactly at every size. What is left is the error of the equation solver and
  rounding, exactly what a large-model test wants to see. PyLith uses the same idea: "If you use a polynomial of order 2
  for a subfield of the solution, then you should use a basis order of at least 2"
  (https://pylith.readthedocs.io/en/latest/developer/testing/mmstests.html). The total error as a sum of mesh, iteration
  and rounding error: https://arxiv.org/pdf/1902.07608, eq. 30.
  - Pure bending (my calc): u = k (x z, -nu y z, -x^2/2 - nu (z^2 - y^2)/2), stress sigma_xx = E k z, all others zero. It
    satisfies equilibrium without body force and is quadratic, so straight-sided T10 contain it.
  - Heat (my calc): T = T0 + c (x^2 + y^2 - 2 z^2) satisfies the equation without heat source.
- **Hollow sphere under inside pressure** (derivation: https://solidmechanics.org/text/Chapter4_1/Chapter4_1.htm, 4.1.4;
  its formulas are pictures, the solution below is my calc and satisfies equilibrium and both boundary conditions):
  - u = A R + B / R^2 with A = p a^3 (1 - 2 nu) / (E (b^3 - a^3)) and B = p a^3 b^3 (1 + nu) / (2 E (b^3 - a^3));
  - hoop stress p (2 a^3 + b^3) / (2 (b^3 - a^3)) inside and 3 p a^3 / (2 (b^3 - a^3)) outside;
  - for a = 50 mm, b = 100 mm, p = 100 MPa, E = 210,000 MPa: hoop 71.4286 and 21.4286 MPa, radial -100 MPa inside;
    u(a) = 0.01904762 mm at nu = 0.3, 0.02006803 mm at 0.45, 0.02024490 mm at 0.476.
- **NAFEMS LE10**: -5.38 MPa at D (docs/research_benchmarks.md 1.2), with published results of eight solver settings on 16
  meshes (4.1). A run with 616,323 unknowns in the same source gives -5.3773 MPa.

### 10.2 Matrices: SuiteSparse collection

https://sparse.tamu.edu; "The matrices themselves are under the CC-BY 4.0 License." (https://sparse.tamu.edu/about). All
are symmetric positive definite. Whether right-hand sides come with them was not checked; the test chooses x and
sets b = A x, which also makes the error known.

| Matrix | Unknowns | Entries | What |
|---|---|---|---|
| Janna/Serena | 1,391,349 | 64,131,971 | gas reservoir, tetrahedra |
| Janna/Hook_1498 | 1,498,023 | 59,374,451 | steel hook, tetrahedra |
| Janna/Flan_1565 | 1,564,794 | 114,165,372 | steel flange, hexahedra |
| Janna/Fault_639 | 638,802 | 27,245,944 | contact by penalty |
| Janna/Bump_2911 | 2,911,419 | 127,729,899 | |
| Janna/Queen_4147 | 4,147,110 | 316,548,962 | hexahedra, ill-conditioned |
| Janna/Emilia_923, Geo_1438 | 923,136; 1,437,960 | 40,373,538; 60,236,322 | |
| GHS_psdef/audikw_1, ldoor | 943,695; 952,203 | 77,651,847; 42,493,817 | |
| Oberwolfach/bone010 | 986,703 | 47,851,783 | |
| quick: Williams/cant, Boeing/ct20stif | 62,451; 52,329 | 4,007,383; 2,600,295 | |

The largest solved direct on 32 GB would be Hook_1498 (12.2 GB of factors) and audikw_1 (10.5 GB); Serena (23.1 GB) is
at the edge.

### 10.3 NAFEMS and other studies of large models

- NAFEMS World Congress 2023, "Large-Scale Benchmark for Parallel FEM Structural Analysis"
  (https://www.nafems.org/publications/resource_center/nwc23/0381-extendedabstract/): a cast part "mold" with "1
  million, 11 million, 50 million, and 200 million nodes", "The element type is the second-order tetrahedral.", solved
  with FrontISTR. It is a study of speed; the public abstract gives no reference answer. The paper is for members, a
  public download of the model was not found (NOT CONFIRMED).
- A NAFEMS accuracy benchmark at millions of unknowns was not found (NOT CONFIRMED). LE10 with exact convergence data and
  the exact fields of 10.1 take its place.

### 10.4 Big equals small

Four meshes of the same part with about 62,000 / 250,000 / 1 M / 4 M unknowns (15,000 / 61,000 / 245,000 / 978,000 T10;
the edge length falls by 1.59 each time, my calc). The three smaller ones predict the largest: Richardson value and band
with the safety factor 1.25 that modules/structural/convergence.py uses. The large result has to fall into that band.
The small meshes also run on today's direct solvers, so the chain from "today" to "large" has no gap.

---

## 11. Recommended approach for this program

| Role | Route | Size on 32 GB (estimate, NOT TESTED) |
|---|---|---|
| **A** own route | scikit-fem matrix, assembled in batches into 3x3 blocks; CG in double precision; preconditioner: one Gauss-Seidel step before and after, first coarsening from T10 to T4, below that pyamg smoothed aggregation with six rigid body motions; stop of 7.4 | 1 M T10 4.7 GB, 2 M 9.4 GB, 5 M 23.5 GB |
| **B** second code | Kratos in its own process, `p_multigrid` or AMGCL with `provide_coordinates`; its residual is read from its reactions (3.2) | 1 M T10 about 7 GB plus model data, 2 M 14 GB plus model data, 5 M 35 GB: no |
| **C** supporting | CalculiX ITERATIVE SCALING, one thread, for bulky parts | 1 M 4.9 GB, 2 M 9.9 GB, 5 M 25 GB |
| **D** direct reference | CHOLMOD on the matrix of A, and SPOOLES on one thread as today | up to 1 to 1.5 M unknowns |
| **Outside check** | residual and energy estimate of 7.2, reaction sum, energy balance, mesh series | every large result |

**Why A and B are independent**: other element code, assembly and treatment of supports, other multigrid library (pyamg,
AMGCL), other language. **What they share**: the mesh, the element type and the loads. Two codes on one mesh give the
same mesh error, so agreement alone proves nothing about the mesh. That part comes from the mesh series (LM8) and from
the exact cases.

**C is no replacement for B**: its stop cannot be tightened (3.1), so it cannot meet 7.4. A loose stop makes a false
disagreement likely and a false agreement unlikely, so its agreement is worth reporting. Whether it meets the present
reaction limit of 2e-5 is open. A result with A and C but without B is not called VERIFIED.

**If B fails or does not fit**: matrix from DOLFINx, solved with the same multigrid. Then the element code is
independent and the multigrid is not; the outside check and LM1 cover the multigrid.

**Never**: PaStiX in single precision, a result that exists only in single precision, more than one thread with SPOOLES
without LM11.

**First release**: linear static stress and steady heat conduction. Everything that needs a direct solver keeps its
present limits, but gets the forecast.

Order of work:
1. forecast, job limit and outside check for today's solvers. It helps at once and needs no new solver;
2. CHOLMOD as reference in the solver pack;
3. route A with the batch assembler, tests LM1 to LM6 up to 1 M unknowns;
4. route B, LM7; measure its model data;
5. LM8 to LM15 at 1 M T10, then 2 M;
6. heat conduction with 5 M T10 (LM16);
7. later: routes for frequency and buckling; the graphics card through OpenCL.

---

## 12. Benchmarks, limits and reasons (fixed 2026-12-25, before any run)

A limit is not loosened later. A miss is reported and the size or feature stays off. Today's verdict limits (section 0)
stay as they are; none of the limits below is wider. Runs are made one at a time, with the memory cap of 9.4.

| Id | Case and reference | Limit | Reason |
|---|---|---|---|
| LM1 | Pure bending of 10.1, block 1:1:1 and 10:1:1, displacement prescribed on both end faces, 0.1 / 0.5 / 1 / 2 M T10, A and B. Reference: exact field | displacement 1e-6 of the largest, stress 1e-4 of the largest; the energy estimate is at least a tenth of the true error | no mesh error at any size. The stop is 1e-7 and may be 10 times too small; for stress, all of 1e-7 in one of a million equal elements gives 1e-4 (my calc) |
| LM2 | Hollow sphere, one eighth, 0.25 / 1 / 4 M unknowns. Reference: exact, 10.1 | at the largest size displacement 0.1 %, stress 1 %; no size worse than the one before unless below a tenth of the limit | half of today's 2 % for stress; the published fine LE10 run lies within 0.05 % |
| LM3 | NAFEMS LE10, 0.25 / 0.66 / 4 M unknowns. Reference: -5.38 MPa and the published -5.374 MPa | 1 % of -5.38 at every size; at 0.6 to 0.7 M unknowns 0.2 % of -5.374 | eight published solver settings print -5.374 there; neighbouring published meshes scatter by 0.26 % in all |
| LM4 | Serena and Hook_1498 (Flan_1565, Queen_4147 if time allows; quick: cant, ct20stif), b = A x with a chosen x | backward error 1e-12 direct, 1e-10 iterative; Serena and Hook must converge; a wrong x that is accepted is a failure, a refusal of the others is not | 1e-12 is the limit in CalculiX PR 352 below which PaStiX counts as solved; 1e-10 is the program's present CG tolerance; Serena converges in 162 iterations in AMGCL's tutorial |
| LM5 | Connecting rod of 6.1 or an own part of that kind, with and without rigid body motions | with them at most 100 iterations at 1e-8 and less than half of the count without | published 63, 197 and 698 with another library |
| LM6 | Direct against multigrid on the same matrix: block, bar 60:1, plate 100:1, and the parts of today's static benchmarks (tests/bench_commercial.py, tests/bench_stress.py), up to 1 M unknowns. Reference: CHOLMOD with one refinement step | energy norm 1e-6, displacement 1e-6, stress 1e-4 | same equations, so only the solver differs; same argument as LM1. It is the plan's "same answer as today's solvers" |
| LM7 | A against B on the same mesh, all sizes of LM2, LM3 and one CAD part with fillets | displacement 0.1 %, stress 0.5 % away from sharp corners; the verdict stays at 2 % | same discrete problem: published programs differ by at most 0.04 % between direct and multigrid solvers; the rest is for curved elements and stress averaging |
| LM8 | Four sizes of 10.4 on sphere, LE10 and the CAD part: displacement, strain energy, reaction, stress at a smooth point | the largest result lies inside the band predicted by the three smaller ones; the band is at most 2 % | it is the program's own convergence rule and today's static limit |
| LM9 | Balance of every large run | reaction sum against load 1e-6; b^T x against x^T A x 1e-6 | the residual sum is part of the stop (7.4); the energy balance cannot be off by more than the energy error (Appendix B), that is 1e-7 with a factor 10 for the estimate; tighter than the present 2e-5 |
| LM10 | Falsified results: one node moved by 1 % of the largest displacement; CG stopped at 1e-2; Kratos cut off after 5 iterations; single-precision factor without refinement on the 60:1 bar; result file of another mesh | every one refused, with the reason | the outside check is worth nothing if it lets one of them pass; Kratos does not stop by itself (3.2) |
| LM11 | Repeated runs with the thread count that is offered: at least 14 of each route at 0.25 M unknowns | spread 1e-9 direct, 1e-6 iterative; every single run passes the outside check | 14 runs show a fault of 1 in 5 with 95 % certainty; the known faults were 2 in 10. Rare ones (8 in 2000) need 748 runs, therefore the check of every run |
| LM12 | Iterations of A from 62,000 to 4 M unknowns on block, sphere and plate 100:1 | largest / smallest at most 1.5; never more than 200 | published 40 / 43 / 43 / 42 and 45 / 52 / 56; without a coarse level the count grows with 1/h, here 4 times (my calc); 200 is the cap of the published study |
| LM13 | Sphere with Poisson's ratio 0.3, 0.45, 0.476 and 0.4975 | the first three converge within 200 iterations and lie within 2 % of the exact values; 0.4975 is refused before the start | 0.476 is the highest value with published convergence, 0.4975 failed on every published mesh |
| LM14 | Forecast against the measured peak of committed memory, every route, sizes and parts not used for the calibration | never below the peak, at most twice the peak | too low is dangerous, too high refuses what would fit; 2 is the margin the program already uses for full-wave runs |
| LM15 | Refusals on a 32 GB PC: 1 M T10 direct; 5 M T10 in stress analysis; a part that is not held; contact above the direct limit; Poisson's ratio 0.4975. And a solver that is made to outgrow its forecast | all refused before a solver starts, with needed and free memory and the largest size that fits; the outgrown solver is ended by the cap, free memory never falls below the reserve | the plan asks for the check before the start; the cap covers the rest |
| LM16 | Five million elements that fit: steady heat conduction, field of 10.1 prescribed on the whole surface, 5 M T10, route A and Elmer or CalculiX | temperature 1e-6 of its range, heat flux 1e-4 of the largest; both routes | exact at every size as LM1; shows the size of the plan on a 32 GB PC |

Recorded but not judged: time, memory, iterations and threads at 0.25 / 0.5 / 1 / 2 M T10 for A and B, and at 5 M for
heat.

---

## 13. What the user must give

- The element size or the wanted number of elements. The window shows nodes, unknowns and the forecast of every route
  before the start.
- Memory to leave free (default 4 GB) and the number of threads.
- Whether the three smaller comparison meshes may run. Without them the result is not VERIFIED.
- Nothing new about the physics: material, supports and loads as today.

---

## 14. Cases to refuse, with the reason in the window

| Case | Reason to show |
|---|---|
| Forecast above the available memory of 9.1 | needed and free memory, the largest number of elements that fits |
| 5 M T10 in stress analysis on 32 GB | the second solver needs about 35 GB, so the result could not be verified. With more memory the same check decides |
| Contact, friction, multiplier ties, MPC above the direct limit | multigrid is not reliable on these equations (6.5) |
| Frequency and buckling above the direct limit | the eigenvalue solvers of the program need a factorisation; no other way was tested |
| Plasticity, creep, large displacement above the direct limit | not in the first release |
| Poisson's ratio above 0.476 above the direct limit | no published convergence of standard multigrid there (6.3) |
| Strongly anisotropic laminates, very stretched elements | iteration count above 200 in the trial cycle, or no convergence |
| A connected body that is not held | CG gives no error message on a singular matrix. Test before the start: the energy of the six rigid body motions of each connected body with the supports in place must not be zero |
| Factor or matrix above 2^31 entries in a solver with 32-bit indices; more than 46,341 fronts in SPOOLES | the numbers no longer fit into the solver's integers |
| No convergence within 200 iterations, or energy error above 1e-5 | reached error and allowed error |
| PaStiX in single precision | not offered |

---

## 15. Licences of everything proposed

| Part | Licence | Source | Use |
|---|---|---|---|
| pyamg | MIT | 2.1 | in the program already |
| AMGCL inside Kratos | MIT | https://raw.githubusercontent.com/ddemidov/amgcl/master/LICENSE.md | in the program already |
| Kratos | BSD with four clauses: "All advertising materials mentioning features or use of this software must display the following acknowledgement" | `kratos/license.txt` in its repository | separate process, as today; never linked with GPL code |
| CHOLMOD | each module separately: Check, Cholesky, Utility LGPL-2.1+; MatrixOps, Modify GPL-2.0+ | https://raw.githubusercontent.com/DrTimothyAldenDavis/SuiteSparse/dev/LICENSE.txt | fits GPL-3.0 ("(at your option) any later version") |
| scikit-sparse | BSD-2-Clause | 2.1 | fits |
| METIS | Apache-2.0 | 2.1 | inside CHOLMOD |
| CalculiX, Elmer | GPL-2.0+ | 2.1, 2.2 | separate programs, as today |
| SuiteSparse matrices | CC-BY 4.0 | 10.2 | downloaded by the test, not shipped, authors named |

GPL-3.0 allows separate programs side by side: "Inclusion of a covered work in an aggregate does not cause this License to
apply to the other parts of the aggregate." (section 5, https://spdx.org/licenses/GPL-3.0-only.html).

**Not proposed, with the reason and the alternative**

| Tool | Reason | Instead |
|---|---|---|
| PARDISO / MKL | closed: "provided in binary form only", "No reverse engineering, decompilation, or disassembly" (text at https://scancode-licensedb.aboutcode.org/issl-2022.html) | CHOLMOD |
| cuDSS | closed | CHOLMOD |
| AMGX | licence fits, but no ready Windows program, "very limited" testing there, CUDA libraries needed (2.4, 8) | AMGCL with OpenCL, later |
| MUMPS, SCOTCH | CeCILL-C. Its text allows other licences for derived software with a notice (5.3.3, https://cecill.info/licences/Licence_CeCILL-C_V1-en.html). The CeCILL FAQ states GPL compatibility for CeCILL, for the C variant only towards CeCILL (https://cecill.info/faq.en.html). A direct statement for CeCILL-C and GPL: NOT CONFIRMED | CHOLMOD. If ever needed, MUMPS as a separate program |
| Elmer and CalculiX packages of MSYS2 | they combine GPL programs with MUMPS or SCOTCH; same question | the present builds |
| PaStiX | LGPL would fit; precision trouble and 32-bit integers (3.1) | SPOOLES up to 1 M unknowns, multigrid above |
| PETSc, hypre | licences fit; need another MPI than DOLFINx (2.3) | pyamg, AMGCL |

This is my reading of the licences, not legal advice.

---

## 16. Open questions and risks

1. Memory of Kratos per T10 beside its matrix. It decides whether B reaches 2 M T10. First measurement of step 4.
2. Kratos p-multigrid on thin parts: no figures were found. The bar and the plate of LM6 are to be run with B too.
   Reading its residual from the reactions (3.2) is the first thing to try.
3. Peak memory of pyamg while it builds the hierarchy. Only the finished hierarchy was estimated.
4. Do both codes integrate curved T10 the same way? Straight-sided ones are exact in both (my reasoning). LM7 shows it.
5. CHOLMOD on conda-forge: METIS switched on in the Windows build? 64-bit integers in scikit-sparse exist, but were not
   tried. PyPI has no wheel, so it comes through the solver pack.
6. Speed: SciPy's matrix products and pyamg's smoothers may use one core only (NOT CONFIRMED). By the GAMG law that is
   acceptable at 1 M T10.
7. SPOOLES patch 0006 with Windows' 32-bit `long` (3.1). Report it to the package maintainers only after a reproduction.
8. CalculiX 2.24 at 4 M unknowns on Windows: stack size (3.1) and result files of several hundred MB.
9. CalculiX's result files carry 6 to 7 digits. Differences of neighbouring nodes lose digits on fine meshes, so a
   residual computed from its displacements would have its own floor (my reasoning, NOT TESTED). `RF` avoids that (3.1).
10. Frequency and buckling above the direct limit need an eigenvalue solver with multigrid. Not researched here.
11. Beyond 32 GB: a p-multigrid that never stores the T10 matrix (https://arxiv.org/pdf/2204.01722) would bring route A to
    5 M T10 with a fraction of the 23.5 GB. Route B would remain the obstacle.
12. Licence of the connecting-rod data (doi:10.5281/zenodo.4299865): NOT CONFIRMED. Use an own part if it does not fit.
13. All estimates in section 11 are sums of published or counted parts, none is a measurement of this program.
14. Seen while reading, outside this topic: the Windows solver pack (packaging/pack_lock_win64.txt) contains the Intel MPI
    runtime `impi_rt` and SCOTCH. THIRD_PARTY_NOTICES.md, which covers the all-in-one program, names neither. Whether the
    pack carries its own notices was not checked.

---

## Appendix A. Sources that could not be read

- **gnu.org** (licence list and FAQ of the FSF): connection timed out with curl and WebFetch. No statement in this file
  uses them.
- **PaStiX low-rank paper** (HAL, hal-01824275) and the files of its GitLab: the hosts answered with a bot check; not
  read. Its published figures are therefore missing. The public handbook
  https://solverstack.gitlabpages.inria.fr/pastix/ was read.
- **Intel**: licence page and PARDISO reference refused; the licence text was read in the collection that
  section 15 names. The out-of-core settings of PARDISO are NOT CONFIRMED.
- **zenodo.org**: HTTP 403 (data of the connecting rod).
- **NAFEMS**: full paper of 10.3, members only.
- **anaconda.org and raw.githubusercontent.com** answered with 503 at times; everything cited was read on a later try.
- Not opened: George 1973, Hestenes and Stiefel 1952, Weisbecker 2013, all known here only through the sources that cite
  them.

## Appendix B. Own calculations

Plain Python, NumPy, SciPy and pyamg on meshes of at most 3,240 unknowns; nothing of the program was run.

- **Counts**: node pairs P = V + 7 E + 12 F + 6 T from the pairs inside one T10: 1 per corner, 7 per edge (mid-side node
  with itself, corner-corner twice, corner-midside four times), 12 per face, 6 per tetrahedron. For one element 4 + 42 +
  48 + 6 = 100 = 10 x 10. Direct count on five divided cubes: equal.
- **Power laws**: least squares in log-log form over the published meshes above 90,000 unknowns; for the EDF matrices over
  perf008d, ar and cr.
- **Largest sizes**: N = (24 GB / c)^(1/e) for a law c N^e; T10 = N / 4.09.
- **Bytes per entry**: 8 + 4 = 12; 8 + 8 = 16; 3x3 blocks (72 + 4) / 9 = 8.44.
- **Repeats**: ln(0.05) / ln(1 - p) = 13.4 for p = 0.2 and 747.5 for p = 0.004.
- **Slender bar** (7.3): P1 elasticity from pyamg's gallery on a bar divided into tetrahedra; exact solution by SuperLU
  with one refinement step; CG with block-Jacobi and with pyamg's smoothed aggregation, B = three translations or six
  rigid body motions; errors in the energy norm against the exact solution; CalculiX's stop rebuilt on the diagonally
  scaled system.
- **Reactions and energy balance** (7.2, LM9). Moving all nodes by the same amount costs no energy, so in each direction
  the rows of the full matrix add up to zero; therefore load + reactions = sum of r over the unknowns that are not held.
  This sum is at most the energy error times the energy norm of a unit shift of those unknowns. For a clamped bar of
  length L, height H and element size h that gives sqrt(4 (G / E) L^3 / (H^2 h)) times the relative energy error, about
  2,600 times at 60 : 1 with 20 elements over the height (worst case, not the expected value).
  Energy balance: b^T x - x^T A x = x^T r, relative size at most the relative energy error (Cauchy-Schwarz).
- **Sphere**: formulas of 10.1 inserted into the equilibrium equation (remainder 1.2e-9) and both boundary conditions.
- **Pure bending**: strains from the field: eps_xx = k z, eps_yy = eps_zz = -nu k z, no shear; Hooke's law gives
  sigma_xx = E k z, all others zero; equilibrium satisfied.
