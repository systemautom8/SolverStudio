# Shells and frames, earthquakes, material laws: MYSTRAN, OpenSees, MFront (research, source-checked)

Compiled 2026-12-25 for docs/PLAN_2026-12-24.md. Research only: nothing was installed, built or run, and no solver,
mesh or test was started. My own numbers come from small Python calculations of a few seconds.

**Overview** (tool: verdict | may ship how | Windows | size)

- **MYSTRAN 19.0.0**: take now, as a further independent solver of the shell and frame study | optional download (MIT;
  the licence would also allow it inside the program) | Windows: yes, one ready program file | 24.5 MB
- **OpenSees 3.8.0 with OpenSeesPy 3.8.0.0**: do not take; earthquake records go into our own dynamics study, yielding
  frames later to suanPan 4.4 (GPL) and Code_Aster | separate program only, installed by the user himself | Windows:
  yes | OpenSeesPy 6.8 MB packed, official Windows file NOT CONFIRMED (suanPan: 226.9 MB)
- **MFront 5.2.0 (TFEL) with MGIS 3.2**: take later, after Code_Aster, which brings it along | optional download (the
  licence would also allow it inside the program) | Windows: yes; a new law needs Visual Studio 2022 | 44.9 MB

**In short.** MYSTRAN is small, free and ready, and it gives a second solver to frames that only Kratos can solve
today. OpenSees cannot be passed on by us, and an elastic earthquake analysis does not need it: three of our solvers
can already do it once a measured record can be loaded. MFront is a tool for writing material laws, not a solver. It
opens cyclic plasticity, and it comes for free with Code_Aster.

**Seven findings that matter**

1. **MYSTRAN 19.0.0 gives wrong buckling loads for beams that carry bending moments**: 76 to 97 % too low in my
   calculation from its source text, and worse with a finer mesh. Repaired only in the development version. A first
   version must refuse these cases (section 1.11).
2. **The three solvers of our dynamics study share one time-stepping method and one step.** With a step that is too
   large they agree with each other on the same wrong value. In my earthquake example the value is 8.3 % too low, and
   the verdict would still be VERIFIED. This concerns the study as it is today. CalculiX can already integrate exactly
   in time, so the gap closes without a new tool (section 2.7).
3. **The plan's sentence on OpenSees is not exact.** Its licence does let firms and private persons use it, "for
   internal purposes only". What they may not do is pass it on. The conclusion stays the same (section 2.3).
4. **A published reference value does not belong to the law it is printed for.** Code_Aster's test SSNV101 prints
   0.1922; the documented law gives 0.19015. The test's own tolerance of 1.1 % hides it (section 3.9, M1).
5. **Kratos should not be the partner for cyclic hardening before it is checked.** By my reading of its source, shear
   is counted up to twice (section 3.8). Our program does not use that law today.
6. **Code_Aster's Windows package needs MFront 5.1.0 and MGIS 3.1**, not the newest versions (section 3.4).
7. **A printed table of the OpenSees tests ends with a misprint** (1.415 instead of 1.1415), which its own script
   never compares (section 2.9, Q3).

**Rules used in this file** (same as docs/research_closeout_structural.md)

- Every version, date, size, licence term and reference value was read from the source whose URL stands next to it,
  opened on 2026-12-24 or 2026-12-25. Contents and unpacked sizes of archives were read from the archive's own table
  of contents over the network; the archives themselves were not downloaded.
- Text in double quotation marks is quoted as the source writes it, without its line breaks.
- My own calculations are marked **(my calc)**, with the formula or the method.
- What could not be confirmed from an opened source is marked **NOT CONFIRMED** and collected in Appendix A. Sources
  that could not be read are in Appendix B.
- Pass limits are fixed here, before any run, each with its reason.
- Statements about licences are my reading of the texts, not legal advice.
- Short forms of four addresses: **MY/** = https://github.com/MystranSolver/MYSTRANSolver/blob/19.0.0/ , **OS/** =
  https://github.com/OpenSees/OpenSees/blob/master/ , **TF/** = https://github.com/thelfer/tfel/blob/master/ , **MG/**
  = https://github.com/thelfer/MFrontGenericInterfaceSupport/blob/master/

---

## 1. MYSTRAN

A finite element program for linear structures that reads input files of the Nastran kind.

### 1.1 Verdict

**Take now**, as an optional download and as a fourth solver of the shell and frame study. It is free, small and ready
for Windows, and its element code is its own. Use exactly version 19.0.0, or a later one only after the tests in
section 1.9 have been repeated. Allow beam buckling only for members without bending moments until the next release.

### 1.2 Version and upkeep

- Latest release **19.0.0, 2026-06-29T05:28:24Z**. Before it: 18.0.0 (2026-04-21), 17.0.0 (2025-10-14), 16.0.0
  (2025-05-06). https://github.com/MystranSolver/MYSTRANSolver/releases
- Last commit of the release branch `main`: 2026-06-28 (3a5913a, the source of 19.0.0). Last commit of the development
  branch `dev`: **2026-12-24** (ed6a5bb), 275 commits after the release.
  https://github.com/MystranSolver/MYSTRANSolver/commits/dev
- Kept by a group on GitHub; Bruno Paschoalinoto publishes the releases, and Victor Kemp, Brian Esp, Zach Lerner and
  Steve Doyle contribute. The manual says of the original author, Dr. Bill Case: "Bill passed away in 2021".
- Date of the next release: NOT CONFIRMED. The repairs named in section 1.11 are all waiting for it.

### 1.3 Licence

- **MIT**: "MIT License", "Copyright (c) 2020 drbillcase". MY/LICENSE.txt . No limit on commercial use, on passing it
  on or on publishing comparisons.
- Parts built into the Windows file (from MY/CMakeLists.txt and the texts in MY/dependencies_licenses):

| Part | Licence | Text read at |
|---|---|---|
| SuperLU (equation solver), commit 83a3c82b | BSD, three conditions | https://raw.githubusercontent.com/xiaoyeli/superlu/83a3c82b9e44c966ca2bc26991ffdb2bf63e1e2b/License.txt |
| METIS and GKlib (numbering) | Apache-2.0; one GKlib file, `gkregex.c`, LGPL 2.1 "or (at your option) any later version" | https://github.com/KarypisLab/METIS (commit dfded64f), https://github.com/KarypisLab/GKlib (e2856c2f) |
| ARPACK (eigenvalues) | BSD, Rice University | MY/dependencies_licenses |
| Reference LAPACK and BLAS | modified BSD | https://raw.githubusercontent.com/Reference-LAPACK/lapack/20044bbd951fe895b2030c35fe9e4fc658f22576/LICENSE |
| run-time parts of gfortran and gcc | GPL-3.0 with GCC Runtime Library Exception 3.1 | MY/dependencies_licenses |
| libwinpthread | MIT type | MY/dependencies_licenses |

- No MKL: "Our official Windows binary will be built with the reference BLAS/LAPACK, for consistency." (release
  notes). MPI, ParMETIS, SCOTCH, Triangle, TetGen and UMFPACK are not in the list of parts either.
- One reservation. SuperLU's licence text also covers MC64: "The user shall not pass this code directly to a third
  party without the express prior consent of the authors." MC64 belongs to SuperLU's incomplete factorisation; MYSTRAN
  calls only the complete one (`get_perm_c`, `sp_preorder`, `dgstrf`, `dgstrs`). So it is probably not in the file:
  NOT CONFIRMED on the file itself.
- **What follows:** it may ship inside a GPL-3.0 program. By our house rule it becomes an optional download. MYSTRAN's
  own licence folder has no texts for SuperLU, METIS and GKlib, so our notices must add them.

### 1.4 Windows

- **Official file, recommended:** `mystran-19.0.0-windows-x86_64.exe`, **24,497,050 bytes**, 2026-06-29, "a
  stand-alone executable, with no external dependencies". SHA-256 as shown by GitHub:
  `0180714701e387a735682cdcc7c90c2d9c76a199769440f36052672fd8722e68`.
  https://github.com/MystranSolver/MYSTRANSolver/releases/download/19.0.0/mystran-19.0.0-windows-x86_64.exe
- PyPI has an older one from another packager: `mystran-18.0.0.1-py3-none-win_amd64.whl`, 3,271,420 bytes, 2026-05-22,
  Python 3.12 or newer. https://pypi.org/pypi/mystran/json
- conda-forge is three releases behind: `mystran-16.0.0-hd1dbdfa_0.conda`, 2,793,492 bytes, 2025-05-07.
  https://api.anaconda.org/package/conda-forge/mystran
- An own build is described for MSYS2 with gfortran, CMake and Ninja (MY/BUILD.md). Trap: without a setting it builds
  the slow "Debug" type.
- Processor: CMakeLists.txt sets no processor options such as AVX. The program sets its BLAS to one thread at the
  start (`SET_BLAS_THREADS ( 1_LONG )`, MY/Source/MAIN/MYSTRAN.f90). No graphics card is used.

### 1.5 Size on disk

**24.5 MB**: the one file above (24,497,050 bytes). Nothing else is needed; our adapter is a few text files.

### 1.6 How it runs without a window

- **Start:** `mystran model.bdf`. "The output files will be in the same directory as the input file." (Quick Setup
  Guide, https://github.com/MystranSolver/MYSTRAN_Documentation)
- **Input:** Nastran text cards only. It reads no gmsh, MED, CGNS, Exodus or VTK mesh. That does not matter here: our
  shell study holds nodes and elements as arrays, and the adapter writes them as cards.
- **Elements it reads:** bars (CBAR), rods, springs (CELAS, CBUSH), three- and four-node shells (CTRIA3, CQUAD4), an
  eight-node shell (CQUAD8, "limited to statics with isotropic material and no body loads"), shear panels, solids with
  4 to 20 nodes (TETRA, PENTA, HEXA), rigid and averaging links (RBE2, RBE3, RSPLINE), mass points (CONM2). **Loads:**
  FORCE, MOMENT, GRAV, PLOAD2, PLOAD4, RFORCE. A Nastran deck that uses other cards does not run (section 1.11).
- **Results:** `.f06` (text) and `.op2` (binary, "fully supported" except "Corner stresses/strains for quad
  elements"). Read the text file with a small reader of our own. pyNastran 1.4.1 wants numpy below version 2, and our
  solver pack has numpy 2.5.5, so it cannot be used there (https://pypi.org/pypi/pyNastran/json).
- **Progress:** the names of the program parts appear on the screen; there is no percentage.
- **Stopping:** end the process, then delete the run folder: a stopped run leaves its scratch files behind.
- **Exit code trap:** a good run and a run with a fatal error both end with a plain `STOP` (MY/Source/MAIN/MYSTRAN.f90
  and MY/Source/UTIL/OUTA_HERE.f90). So the exit code says nothing. A run counts as finished only when the `.f06` file
  has "* * * END OF JOB * * *" and no "*ERROR" line.
- **Settings trap:** it reads a file MYSTRAN.INI if it finds one, also through the environment variable
  `MYSTRAN_directory`. Start it in an empty folder without that variable.

### 1.7 What it would add here

The program's shell and frame study (`solverstudio/modules/shells/`, rules in `supports()` of `run.py`) uses CalculiX,
Kratos and Elmer. MYSTRAN would be the fourth.

| Case | Solvers today | What MYSTRAN adds |
|---|---|---|
| frames of rectangles, boxes or open sections **under self weight or with nodal moments** | **Kratos alone** | the missing second solver |
| shells **joined with** rectangular, box or open beams | **Kratos alone** | the missing second solver |
| buckling of frames with open or other measured sections | **Kratos alone** | a second solver, only for members without bending moments (section 1.11) |
| shell buckling; shells under self weight | CalculiX, Kratos | a third |
| buckling of round, pipe, rectangular and box members | CalculiX, Kratos | a third, with the same restriction |
| thin doubly curved shells | CalculiX is 7.8 % off, Kratos and Elmer agree | a third that agrees |
| plates, simple shells, frames of round bars and pipes | CalculiX, Kratos, Elmer | adds little |
| solid parts | up to five solvers | adds little; not planned |

- **Is it independent?** Yes for the elements: "MYSTRAN, however, is not NASTRAN. All of the finite element processing
  to obtain the global stiffness matrix [...] are written in independent, modern, Fortran 90/95 code." (User Manual
  2026-10-25,
  https://raw.githubusercontent.com/MystranSolver/MYSTRAN_Documentation/main/2_User_Manual/MYSTRAN_User_Manual_2026_10_25.pdf).
  Its shell (MITC4+) differs from the Kratos and Elmer shells and from CalculiX's expanded solids.
- **Shared parts:** the eigenvalue library ARPACK is also in CalculiX ("For the iterative eigenvalue procedure ARPACK
  [51] is used.", CalculiX 2.24 manual, http://www.dhondt.de/ccx_2.24.pdf). Kratos stays the check on that point.
- **What it cannot do:** the manual lists static, natural frequency, differential stiffness, linear buckling and
  Craig-Bampton runs. There is no time history, no frequency response and nothing nonlinear.

### 1.8 Second solver or exact solution for every output

| Output | Checked against |
|---|---|
| displacements and rotations | Kratos; Elmer and CalculiX where allowed; T1, T4 |
| von Mises stress on both shell surfaces | Kratos, Elmer, CalculiX; the plate stress benchmark S7 of `tests/bench_shells.py` |
| natural frequencies and shapes | the same solvers, compared by shape; T3 |
| buckling factors of shells | CalculiX and Kratos; T2, T5 |
| buckling factors of straight members | Kratos; CalculiX except for open sections; exact column (benchmark B3) |
| reaction force | the sum of the loads (exact); T4 |

### 1.9 Benchmarks, fixed before any run

The existing benchmarks S1-S8, B1-B3 (`tests/bench_shells.py`) and F1-F3 (`tests/bench_frames.py`) run too, with their
present limits. New or decisive for MYSTRAN:

**T1. Pinched hemisphere with a hole**
- Radius 10, thickness 0.04, hole of 18 degrees at the top, E = 6.825e7, nu = 0.3. Quarter model, symmetry on both cut
  edges. Force 1.0 outward at (10, 0, 0) and 1.0 inward at (0, 10, 0). One point of the hole's rim held along the
  axis. Mesh 24 x 24 four-node shells.
- **Reference 0.094** (deflection at the load). MacNeal and Harder 1985: "We have used the value of 0.0940 for
  normalization of our results." https://x2go-cdm.ing.unimo.it/_shared/Irons_patch_test/macneal1985proposed.pdf . It
  is a value for scaling, not an exact one: another paper gives the "0.093-0.094 range"
  (https://arxiv.org/abs/2608.30195).
- MYSTRAN's own test set has for this shell 0.0805, 0.0905, 0.0926, 0.0933 and 0.0935 with 4, 8, 16, 32 and 64
  elements a side (https://github.com/MystranSolver/MYSTRAN_Validation/blob/8d3f556/cases_vic.txt , lines 1652-1656).
  At 24 I therefore expect about 1 % below 0.094.
- **Limit 3 %.** Reason: 1 % for the mesh plus 1 % spread of the reference, rounded up; the same limit as today's S6.

**T2. Buckling of a square plate, all edges simply supported**
- 100 x 100 x 1 mm, E = 210,000 MPa, nu = 0.3, even pressure along x. Mesh 24 x 24.
- **Reference 75.920 N/mm** = 4 pi^2 D / b^2 with D = E t^3 / 12 (1 - nu^2) = 19,230.77 N mm **(my calc)**; the factor
  4.0 is in NACA TN 3781, table 7. https://ntrs.nasa.gov/api/citations/19930084505/downloads/19930084505.pdf
- **Limit 2 %.** Reason: the same as today's S4; thin plate theory leaves out shear, which counts about 0.1 % here (my
  calc).

**T3. Natural frequencies of the Bathe and Wilson frame** (bars, no shells)
- Plane frame, 10 bays of 20 ft, 9 storeys of 10 ft, all feet fixed. Every member: area 3 ft^2, second moment 1 ft^4,
  E = 432,000 kip/ft^2, mass 3 kip s^2/ft per ft of length, put half on each end. One element per member. Out-of-plane
  motion held. OS/EXAMPLES/verification/EigenFrame.tcl
- **Reference:** eigenvalues 0.589541, 5.52695 and 16.5878, that is 0.122202, 0.374165 and 0.648208 Hz. Three
  published programs agree within 0.01 %. A small frame program of mine gives 0.589541, 5.526956 and 16.58787 **(my
  calc)**.
- **Limit 0.5 %.** Reason: MYSTRAN also puts the bar's mass on its ends, so the two models are the same.
- Between solvers use four elements per member: all mass models then approach 0.12223, 0.37493 and 0.65175 Hz **(my
  calc)**. Limit 1 %: a mesh this coarse still shows the difference between the mass models.

**T4. Portal frame of a box section under its own weight** (the case Kratos solves alone today)
- Box 40 wide, 60 high, wall 3 mm. Beam 2000 mm, columns 1500 mm, feet fixed, joints rigid. E = 210,000 MPa, density
  7.85e-9 t/mm^3, g = 9810 mm/s^2. Area 564 mm^2, second moment 273,852 mm^4, weight 0.0434328 N/mm.
- **Reference (my calc:** stiffness method with exact line loads): moment at the foot **5255.91 N mm**, sag at midspan
  **0.066792 mm**, vertical reaction **108.582 N** at each foot. Check by the closed form without axial shortening:
  w L^2 / (12 (K + 2)) with K = h / L gives 5264.58 N mm and 0.065797 mm.
- At least 20 elements per member. MYSTRAN puts the weight on the element ends, which costs 0.25 % in the moment with
  20 elements, 1.0 % with 10 and 6.3 % with 4 **(my calc)**.
- **Limit 1 %.** Reason: 0.25 % for the lumped weight, the rest for beam theories with and without shear.

**T5. Sideways buckling of a narrow cantilever, made of shells**
- Length 100, height 5, thickness 0.2, E = 1.0e4, G = 0.5e4 (nu = 0), force at the middle of the free end, downwards.
  Mesh 40 x 2, repeated with 80 x 4.
- **Reference 0.0189175** = 4.013 sqrt(E I_y G J) / L^2 with J = H t^3 / 3 **(my calc)**. The formula stands in
  https://par.nsf.gov/servlets/purl/10410704 ("assuming the end load F is applied at the centroid"). The data are
  those of the published Ansys case VMR029-T4, whose shells give 0.01899 and 0.01888.
  https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_vm/vmr029t4.html
- **Limit 2 %.** Reason: the narrow-strip value of J is 1.3 % above that of the true rectangle; the published shells
  are within 0.4 %.
- **The same strip made of beams must be refused** with version 19.0.0. After a repaired release it must pass
  within 1 % with 16 elements.

**MYSTRAN's own test problems** (https://github.com/MystranSolver/MYSTRAN_Validation, MIT, last commit 2026-12-11)
- They are run with `py test.py path/to/mystran.exe`; "0/#### failed -> PASS." The state of the release day is commit
  8d3f556 with some 3,300 lines of cases, each with its reference value and tolerance.
- Shell buckling is among them (`cases_vic.txt`, lines 755-825, four-node shell of type MITC4+): sideways buckling of
  a strip 4.362 (within 1 %), a column 27.05 (2 %), uneven stress 63,770 (3 %). For bars there is only the axial
  column, pi^2 200e9 0.00005625 / (2 x 25)^2 / 30 (1 %).
- 27 problems with hand calculations are in the documentation repository, folder 4_Other_Documents (scanned pages).
- Running this set once is a cheap check of the downloaded file. It does not replace T1-T5, because MYSTRAN's authors
  chose its tolerances.

### 1.10 Smallest useful first version

- **Inputs:** the shell model the study already has: nodes, three- and four-node shells with thickness, bars with
  area, second moments and torsion constant, one material, supports, forces, moments, even pressure, self weight.
- **Outputs:** displacements, surface stress, reactions, frequencies with shapes, buckling factors.
- **Refuse, each with a plain sentence to the user:** shells or bars with an offset; released bar ends in buckling;
  beam buckling when members carry bending moments, or when an open section could fail by twisting; uneven pressure;
  laminates; strongly warped four-node shells; frame frequency studies in which twisting of a member matters.
- **Rules for the written file**, each because of a known fault:
  1. Always write `PARAM,QUAD4TYP,MITC4+` and `PARAM,K6ROT,100.` The defaults of 19.0.0 are MIN4 and 0.0
     (MY/Source/Modules/PARAMS.f90) and differ from those of the development version. The manual calls 100.0 "usually
     a reasonable value".
  2. Use only wide fields (16 columns). They "MUST come in pairs".
  3. Write no THRU ranges and no corner thicknesses (issues 315 and 327).
  4. Always say how many modes are wanted (issue 391). The solver "cannot find the highest 3 possible modes".
  5. The bar's direction vector points along the width of our section. Then their I1 is our Iz, their I2 is our Iy,
     I12 is zero, and K1 and K2 stay empty, which means no shear flexibility, as in our Kratos adapter.
  6. Count the freedoms that the program holds by itself (AUTOSPC is on by default) and show the number.
  7. Work in millimetres: 19.0.0 takes very small second moments as zero.
- **Parts of the work:** writer of the cards; reader of the `.f06` text; new lines in `supports()`; row in the solver
  table; optional download with checksum; licence texts; tests T1-T5 and the existing ones; guide entry.
- **Size of the tests:** 24 x 24 shells have 3,750 unknowns (25^2 x 6, my calc), the portal below 400. Run time and
  memory: NOT CONFIRMED, because nothing was run.

### 1.11 Risks, traps, not confirmed

**The beam buckling error of 19.0.0.** The terms that describe how a bar's bending moments feed twisting are attached
to the wrong ends and with wrong signs, and the twisting term uses the torsion constant where the polar second moment
belongs:

| Term | 19.0.0 (MY/Source/EMG/EMG3/BAR1.f90) | repaired in `dev` (Source/EMG/EMG3/LINE_ELEMENTS.f03) |
|---|---|---|
| KED(2,4) | `M2b/L` | `M2a/L` |
| KED(2,10) | `M2a/L` | `-M2b/L` |
| KED(4,4) | `JTOR*Fx/(L*L*AREA)` | `(I1 + I2)*Fx/(AREA*L)` |

The repair is commit a739674 of 2026-11-24, "Fix CBAR differential stiffness bug". I put both sets into a small
program:

| Case **(my calc)** | 19.0.0 | repaired |
|---|---|---|
| cantilever with an end force, 4 / 8 / 16 / 32 elements | -76 / -88 / -94 / -97 % | +1.5 / +0.4 / +0.1 / +0.01 % |
| the strip of T5 as beams, 8 elements | 0.002298 instead of 0.018918 (-88 %) | 0.018989 (+0.4 %) |
| column with a pure axial force, 4 elements | within 0.003 % | within 0.003 % |

MYSTRAN's own test set of the release day does not show the error, because its bar cases are pure columns.

**Other faults of 19.0.0 that are repaired only in `dev`** (commits at
https://github.com/MystranSolver/MYSTRANSolver/commits/dev):

| Fault | Commit |
|---|---|
| shells with an offset: wrong buckling and stress | a51c4fd, 4e090e8 |
| released bar ends not used in buckling and mass | d6c46c9 |
| uneven pressure treated as even; continuation lines | 9243d29, 7ea4f25 |
| mass of laminates | dcd141a |
| very small second moments taken as zero | e587c4a |
| wrong stress direction in the buckling of solids | fbc1459 |
| warped MITC4+ shells held by K6ROT | 061852a |

**Limits by design in 19.0.0**
- The mass of bars and shells sits on the nodes and only resists shifting, not turning (MY/Source/EMG/EMG3/BREL1.f90,
  MY/Source/EMG/EMG4/QDEL1.f90). Twisting modes of bars do not exist. Compare modes by shape, never by number.
- "Shell buckling is partially implemented (See Section 6.2)" (User Manual). MYSTRAN's own set does test it, and T2
  and T5 test it again.
- The eigenvalue solver "may not report all negative eigenvalues [...]. This can be an issue for buckling problems".
  Report positive factors only and say that the reversed load was not checked.

**Open issues that can bite** (https://github.com/MystranSolver/MYSTRANSolver/issues, 86 open)
- 315: "IDs after a THRU range are silently dropped". 317: a continuation line in another format is dropped "without a
  message". 327: empty corner thicknesses are read as 0. 391: frequency runs without a number of modes are slow. 313:
  mass points with an offset give a wrong mass. 321: warped shells do not move as rigid bodies.
- Cards it does not read: CBEAM, CTUBE, PLOAD1, RBAR, MOMENT1 and others (MY/dev_docs/bdf_card_compatibility.md).

---

## 2. OpenSees and OpenSeesPy

A program from Berkeley for structures in earthquakes, with a very large set of yielding elements and materials.
OpenSeesPy is the same program as a Python module.

### 2.1 Verdict

**Do not take.** The licence gives us no right to pass it on, and it cannot be combined with GPL-3.0. For elastic
parts we do not need it. **Best alternative:** load measured earthquake records in our own dynamics study now (section
2.10). For frames that yield, use **suanPan** (GPL-3.0 or later, Windows file ready) with **Code_Aster** as its
partner, after step S1.

### 2.2 Version and upkeep

- OpenSees **3.8.0**, 2026-02-18; before it 3.7.1, 2025-01-20. Last commit 2026-12-18 (7c26b36), by Frank McKenna.
  https://github.com/OpenSees/OpenSees/releases
- OpenSeesPy **3.8.0.0**, 2026-03-18, by Minjie Zhu. Last commit 2026-12-09 (44fd185).
  https://pypi.org/pypi/openseespy/json
- Kept at the University of California, Berkeley, with many outside contributors.

### 2.3 Licence, word for word

OS/COPYRIGHT (there is no other licence file):

> "Copyright @ 1999-2026 The Regents of the University of California (The Regents). All Rights Reserved. The Regents
> grants permission, without fee and without a written license agreement, for (a) use, reproduction, modification, and
> distribution of this software and its documentation by educational, research, and non-profit entities for
> noncommercial purposes only; and (b) use, reproduction and modification of this software by other entities for
> internal purposes only."

> "Permission to incorporate this software into products for commercial distribution may be obtained by contacting the
> University of California Office of Technology Licensing [...]"

> "The end-user understands that the program was developed for research purposes and is advised not to rely
> exclusively on the program for any reason."

The project's own summary says the same more plainly, and adds "The license itself, which governs, is: ...":

> "Free to use: anyone may use and modify OpenSees for their own internal purposes, including personal exploration,
> education, academic research, and commercial engineering or research activities. Educational, research, and
> nonprofit organizations may also redistribute OpenSees for noncommercial purposes. Not free to sell: you may not use
> the OpenSees source code, or applications built from it, in a product that you sell, whether as a downloadable
> application or as a web service that people pay to use."
> https://opensees.github.io/OpenSeesDocumentation/developer/license.html

The headers of the source files are sharper than the licence they point to: "Commercial use of this program without
express permission of the University of California, Berkeley, is strictly prohibited. See file 'COPYRIGHT' in main
directory for information on usage and redistribution". My reading: the licence file decides, and clause (b) covers
internal use by firms.

| Who | Use and change | Pass on |
|---|---|---|
| universities, research and non-profit bodies | yes, non-commercial | yes, non-commercial |
| everybody else, firms and private persons | yes, "for internal purposes only" | not granted |

- **OpenSeesPy:** "OpenSeesPy is free for research, education, and internal use. Commercial redistribution of
  OpenSeesPy, such as, but not limited to, an application or cloud-based service that uses ``import openseespy``,
  requires a license similar to that required for commercial redistribution of OpenSees.exe."
  https://raw.githubusercontent.com/zhuminjie/OpenSeesPy/openseespy/pip/openseespy/LICENSE.md
- **Publishing comparisons:** I found no clause that limits it.
- **The plan says** "its licence limits use to educational and non-commercial purposes". That is only half of clause
  (a); clause (b) allows internal use by anyone. See section 4 for a corrected sentence.
- **Parts in its source tree** (https://github.com/OpenSees/OpenSees/tree/master/OTHER): AMD, AMGCL, ARPACK, CSPARSE,
  ITPACK, METIS, MUMPS, SuperLU, SuperLU_DIST, TetGen, Triangle, UMFPACK. TetGen is AGPL or paid and UMFPACK is GPL;
  both contradict the Regents' terms (my reading). The Windows build of the project's own test server uses MKL and
  MUMPS and carries `libiomp5md.dll`. Which parts are in the official file: NOT CONFIRMED.
- **Wrong labels:** conda-forge calls its package "BSD-4-Clause-UC", while its recipe names the file COPYRIGHT as the
  licence. https://api.anaconda.org/package/conda-forge/opensees . The project's own licence page also appends a
  BSD-type text below the governing one. Neither changes the governing text.
- **What follows:** separate program only, and only the user's own copy. We may not bundle it, mirror it or put it
  into an optional pack of ours.

### 2.4 Windows

- Official: "OpenSees3.8.0-x64.exe", on https://opensees.berkeley.edu/OpenSees/user/download.php ; size and date there
  NOT CONFIRMED.
- PyPI: `openseespywin-3.8.0.0-py3-none-win_amd64.whl`, 6,787,016 bytes, 2026-03-18, Python 3.12 or newer.
  https://pypi.org/pypi/openseespywin/json
- conda-forge: `opensees-3.8.0-py312h6340166_7.conda`, 15,868,449 bytes, 2026-12-12.
- Processor or graphics card: no special need stated.

### 2.5 Size on disk

OpenSeesPy 6.8 MB packed, conda-forge 15.9 MB packed. Unpacked size: NOT CONFIRMED, and not followed up because of the
verdict. suanPan, the alternative: 44.7 MB packed, **226.9 MB** unpacked (section 2.12).

### 2.6 How it runs without a window

OpenSees reads a Tcl script (`OpenSees.exe model.tcl`); OpenSeesPy is a Python module. Nodes and elements are commands
in the script, so no mesh format is read, and results are written by "recorder" commands into text files. Progress,
stopping and exit codes were not looked into because of the verdict: NOT CONFIRMED.

### 2.7 What it would add here, and what the program already has

It would add earthquake analysis of structures that yield. No study does that today. An **elastic** earthquake
analysis is nearly there:

- The study **Response spectrum** ("shock / seismic base excitation", `structural/spectrum.py`) already gives the
  largest values for a design spectrum, with scikit-fem, CalculiX and FEniCSx.
- The study **Dynamics over time** (type `dynamic`) uses the same three solvers. Its loads follow a step, a ramp, a
  half-sine pulse or a harmonic function (`DYN_FUNCS` in `structural/model.py`). A table of measured values is
  missing.
- In axes that move with the ground the equation is M u" + C u' + K u = -M r a(t). The right side is self weight times
  a time function. All three solvers already multiply the Gravity load by the time function: `run_skfem.py` (branch
  `dynamic`), `run_calculix.py` (`GRAV` with `*AMPLITUDE, NAME=A1`), `fenicsx_wsl.py` (`_dyn_g`). So a record is a new
  time function, not a new solver.

**The shared weak point.** All three use the average-acceleration method with the same step. `run_calculix.py` says
so: "the same scheme as the other two solvers". The verdict compares them with each other, so an error of the step is
invisible. For the cantilever of benchmark Q2 **(my calc:** six modes, each stepped with that method, against the
exact solution in time):

| Time step | Tip displacement | Error |
|---|---|---|
| 0.02 s (the spacing of the record) | 29.300 mm | **-8.3 %** |
| 0.01 s | 31.331 mm | -1.9 % |
| 0.005 s | 31.800 mm | -0.5 % |
| 0.0025 s | 31.906 mm | -0.1 % |

All three solvers would give 29.30 mm and be called VERIFIED. This is not special to earthquakes: it holds for the
study as it is today. Its dialog advises 100 steps per period, but nothing checks it. I did not run the program to
show this; it follows from the code and the calculation.

**The remedy needs no new tool.** CalculiX's `*MODAL DYNAMIC` step adds up natural modes, and with Rayleigh damping
"The results are exact for piecewise linear loading, apart from the inaccuracy due to the finite number of
eigenmodes." (manual, section 6.9.5, http://www.dhondt.de/ccx_2.24.pdf). The harmonic study already uses the same
preparation (`*FREQUENCY, STORAGE=YES`). With CalculiX run that way, a step that is too large shows up as a
disagreement. Two details matter:

- Take enough modes. For Q2 three modes give a base force of 31.14 N, six give 31.11 N **(my calc)**.
- The largest value is read only at the steps, by the exact solver too. With 13.5 steps per period it can be missed by
  up to 2.7 %, with 50 steps by 0.2 % **(my calc:** 1 - cos(pi / n)). So the step must be small there as well.

### 2.8 Second solver or exact solution for every output

For the recommended extension of our own study:

| Output | Checked against |
|---|---|
| displacement relative to the ground | scikit-fem and FEniCSx (stepping) against CalculiX (exact in time); Q2 |
| absolute acceleration (relative plus ground) | the same; Q1 for a single mass |
| base force and base moment | the same; Q2 |
| stress at the largest deflection | the same; Q2: base moment divided by the section modulus |
| yielding frames (later) | suanPan against Code_Aster; Q3 |

### 2.9 Benchmarks, fixed before any run

The record is El Centro 1940, north-south, 1559 values at 0.02 s, largest value 0.31882 g at 2.02 s:
OS/EXAMPLES/verification/elCentro.dat . Our repository should not copy that file, because of its licence. The US
government's strong-motion data (https://www.ncei.noaa.gov/node/2323, doi 10.25921/4ac6-8z18) are free to use with a
citation; the values must then be compared with this record first.

**Q1. Single mass under El Centro** (tests the exact routine for records)
- u" + 2 z w u' + w^2 u = -a(t), g = 386.4 in/s^2. Published peaks: OS/EXAMPLES/verification/sdofTransient.tcl, after
  Chopra. My values **(my calc)** are exact for a record that is linear between its points.

| Period, damping | Published | My calc | Largest absolute acceleration (my calc) |
|---|---|---|---|
| 0.5 s, 2 % | 2.67 in | 2.6902 in = 68.331 mm | 1.1004 g |
| 1.0 s, 2 % | 5.97 in | 5.9738 in = 151.736 mm | 0.6110 g |
| 2.0 s, 2 % | 7.47 in | 7.4745 in = 189.853 mm | 0.1910 g |
| 2.0 s, 0 % | 9.91 in | 9.9234 in = 252.053 mm | 0.2534 g |
| 2.0 s, 5 % | 5.37 in | 5.3796 in = 136.643 mm | 0.1382 g |

- **Limit 0.03 in** against the published values. Reason: it is the limit of the published test itself. My values
  differ by 0.020 in or less.

**Q2. Steel cantilever under El Centro** (tests the three solvers)
- Bar 1500 mm long, 40 mm wide, 10 mm thick; ground motion along the 10 mm direction; fixed at one end. E = 210,000
  MPa, nu = 0, density 7.85e-9 t/mm^3, record times 9810 mm/s^2. Rayleigh damping alpha = 0.804852 1/s, beta =
  2.359168e-4 s, that is 2 % in the first two modes (3.7134 and 23.2715 Hz).
- Second-order elements of about 10 mm. The first frequency must be within 0.5 % of 3.7134 Hz before the run is
  judged. 3 s of the record are enough: the peaks over all 31 s are the same.
- **Reference (my calc:** beam theory, six modes, exact in time): largest tip displacement **31.945 mm at 2.529 s**,
  base force **31.11 N**, base moment **34,614 N mm** (51.92 MPa).
- Step 0.005 s or smaller for the two stepping solvers.
- **Limit 2 %**, the limit the study has today. Reason: 0.5 % for the step, 0.7 % for a frequency that is 0.5 % off,
  the rest for solid against beam. A second run at 0.02 s must be reported as a **disagreement**; if it is not, the
  remedy of section 2.7 does not work.

**Q3. Yielding single mass** (for suanPan and Code_Aster, later)
- m = 0.2533 kip s^2/in, k = 10 kip/in, 5 % damping, yield at 0.75 in without hardening. Force 10 sin(pi t / 0.6) kip
  for 0.6 s, then none.
- Published for the average-acceleration method at 0.1 s: 0.0437, 0.2326, 0.6121, 1.1143, 1.6214, 1.9891, 2.0951,
  1.9240, 1.5602 in at 0.1 to 0.9 s. OS/EXAMPLES/verification/NewmarkIntegrator.tcl, after Chopra.
- **Do not use the tenth printed value, 1.415.** The table's own velocities give 1.5602 + 0.05 (-4.3075 - 4.0668) =
  1.1415, and my calculation gives 1.1416. The script stops after nine values, so its authors never saw it.
- **Reference without step error (my calc,** steps of 0.0002 s): largest displacement **2.2338 in at 0.690 s**;
  at 1.0 s 1.2671 in.
- **Limits:** 0.001 in for the nine printed values at a step of 0.1 s, the limit of the published test; 1 % for the
  step-free peak at 0.01 s, where the method itself is 0.1 % off.

### 2.10 Smallest useful first version (of the alternative)

- **Inputs:** a record from a text file (one or two columns, or the header of a PEER `.AT2` file), its unit, its time
  spacing, a scale factor, the direction, the damping at two frequencies, the time step.
- **Outputs:** history and largest value of relative displacement and absolute acceleration at a point, base force and
  base moment over time, stress at the largest deflection, the record itself as a plot.
- **Refuse:** different motions at different supports; yielding, contact and large deflection; records without a unit
  or a spacing; steps larger than the record's own spacing; other loads in the same study, because today every load
  follows the same time function.
- **Say clearly:** the result holds for this one record. It is no proof of earthquake safety under a building code.
- **Parts of the work:** the table as a new time function (one place, `dyn_amplitude` in `model.py`); reader for
  records; base acceleration as a load; `*MODAL DYNAMIC` in the CalculiX adapter; three new outputs; tests Q1 and Q2;
  guide entry.
- **Size of the tests:** Q2 with 150 x 4 x 1 second-order bricks has about 15,000 unknowns and 600 steps **(my
  calc)**. Run time and memory: NOT CONFIRMED. The CalculiX manual warns that gravity loads "slow down execution" of
  modal runs.

### 2.11 Risks, traps, not confirmed

- A user who already has OpenSees could compare by hand. A connection to his copy would be allowed (my reading), but
  it gives nothing that the GPL tools cannot give.
- The usual El Centro file of the web page https://vibrationdata.com/elcentro.htm has no licence statement.
- suanPan's example record is scaled to a largest value of 1.0 (my calc from its 2,689 values). Used as if it were in
  g, it is three times too strong.
- OpenSees' message board is only open "daily from 8:00 AM to 8:00 PM Pacific Time"; it was closed when I looked.

### 2.12 The alternatives, one by one

| Candidate | Licence | Windows | Use for us |
|---|---|---|---|
| **Own study plus record** (scikit-fem, CalculiX, FEniCSx) | already in the program | yes | **now**, elastic parts |
| **suanPan 4.4**, 2026-12-10 | GPL-3.0 or later | yes, 44.7 MB packed | **later**, yielding frames |
| **Code_Aster 18.2.1** | GPL-3.0 with CeCILL-C, Apache-2.0 and LGPL-3.0 parts (conda-forge label) | yes, conda-forge (section 3.4) | **later**, partner of suanPan; it is step S1 of the plan |
| Kratos 10.4.4 | already in the program | yes | possible fourth solver: its implicit solver "currently supports Newmark, Bossak and dynamic relaxation schemes" |
| xara 0.2.0, 2026-12-23 | new parts BSD; core "licensed by The Regents" | yes, 13.6 MB | no: the old terms still hold for the core |
| XC | GPL-3.0 "Except for the restrictions that may arise from the copyright of the original program" | WSL or Docker only | no |
| FEDEASLab | NOT CONFIRMED (site unreachable) | needs Matlab, by a search result only | no |
| STKO (ASDEA) | a program for preparing and viewing OpenSees models; terms NOT CONFIRMED | not looked into | no: every OpenSees build keeps the Regents' terms, and no public OpenSees source of its own was found |

- **Kratos:**
  https://github.com/KratosMultiphysics/Kratos/blob/v10.4.4/applications/StructuralMechanicsApplication/python_scripts/structural_mechanics_implicit_dynamic_solver.py
- **xara:** https://xara.dev/about/license.html : "The core OpenSees source code is licensed by The Regents of the
  University of California (The Regents). It is free for anybody to use, with the exception being that if you sell
  software that includes OpenSees source code you must obtain a license to do so from UC Berkeley." Its repository
  shows a BSD file, while the core files keep the Regents' header. https://github.com/OpenSees/xara
- **XC:** https://github.com/xcfem/xc ; its core files keep the line "Commercial use of this program without express
  permission of the University of California, Berkeley, is strictly prohibited."
- **suanPan:** "Distributed under the **GNU General Public License v3.0 or later**". By Theodore Chang; last
  commit 2026-12-25 (1a26121). https://github.com/TLCFEM/suanPan
  - File to take: `suanPan-win-gcc-openblas-vtk.zip`, 44,712,172 bytes, 14 files, 226,934,966 bytes unpacked, not the
    MKL one. It needs AVX2; a `no-avx` file exists. https://github.com/TLCFEM/suanPan/releases/tag/suanPan-v4.4
  - Run: `suanPan.exe -nu -nc -f model.sp -o log.txt`. Without `-nu` it asks the network for a newer version. An input
    file that does not end with `exit` waits for typing. It returns 0 even after a failure (read in its source).
  - The archive has no licence texts for the parts it carries (OpenBLAS, ARPACK, Armadillo, FEAST, SPIKE, HDF5,
    SuperLU, TBB, VTK). The licence of SPIKE is NOT CONFIRMED. Both must be settled before we offer it.
- **Code_Aster:** the command CALC_CHAR_SEISME serves to "Établir le chargement sismique pour un calcul de réponse en
  mouvement relatif par rapport aux appuis". https://ericca.uqtr.ca/fr14.4/man_u/u4/u4.63.01.pdf
- **CalculiX, base motion:** the manual warns: "Acceleration boundary conditions can only be used for harmonic steady
  state dynamics calculations". So use the body load of section 2.7, not `*BASE MOTION`.

---

## 3. MFront (TFEL) with MGIS

MFront turns a short text that describes a material law into a small library that a finite element program can call.
TFEL is the project around it. MGIS is the part that lets other programs, also from Python, call such a library.
MFront solves no part by itself; its small test program MTest follows one material point.

### 3.1 Verdict

**Take later**, right after Code_Aster (step S1), because Code_Aster's Windows package already contains it. It opens a
field the program does not have: metals under repeated load, creep with memory, later concrete, soil and single
crystals. **For the most common cyclic law alone it is not needed**: our own code in FEniCSx plus Code_Aster's
built-in law would do. Its value is the large collection of laws.

### 3.2 Version and upkeep

- TFEL/MFront **5.2.0, 2026-12-18**; older lines were renewed on 2026-12-17 (5.1.1, 5.0.3, 4.2.6, 4.1.7). Last commit
  2026-12-24 (d240c3c). https://github.com/thelfer/tfel/releases
- MGIS **3.2, 2026-12-18**; last commit 2026-12-22 (718cf7d). "Version `3.2` is meant to be built against `TFEL`
  5.2.0". https://github.com/thelfer/MFrontGenericInterfaceSupport/releases
- "`TFEL` is a collaborative development of CEA and EDF." Written and kept by Thomas Helfer.

### 3.3 Licence

- **TFEL:** "publicly released under either the GNU GPL Licence with linking exception or the CECILL-A licence"
  (header of its source files, for example TF/mfront/src/MFront.cxx). The licence file ends: "However, since 2023, the
  linking exception clause was added to the GPL licence, allowing proprietary applications to link with TFEL libraries
  and MFront generated libraries." TF/LICENCE-GNU-GPL , TF/README.md
- **MGIS:** "distributed under either the `LGPL` v3 licence or the `CeCILL-C` licence". MG/README.md
- **Parts:** TFEL has "no dependencies on third-party libraries" apart from pybind11 for Python. So there is no MKL,
  MPI, METIS or the like in it.
- No limit on commercial use or on publishing comparisons was found.
- **What follows:** both may ship inside a GPL-3.0 program. By house rule an optional download. The MGIS package on
  PyPI has no licence text inside; we must add it.

### 3.4 Windows

| Source | File | Bytes | Date |
|---|---|---|---|
| PyPI, https://pypi.org/pypi/tfel-mfront/json | `tfel_mfront-5.2.0-cp313-cp313-win_amd64.whl` | 14,162,271 | 2026-12-18 |
| PyPI, https://pypi.org/pypi/mgis/json | `mgis-3.2.0-cp313-cp313-win_amd64.whl` | 1,100,182 | 2026-12-18 |
| conda-forge, https://api.anaconda.org/package/conda-forge/mfront | `mfront-5.2.0-np2py313h6f09b5f_0.conda` | 6,132,770 | 2026-12-22 |
| conda-forge, https://api.anaconda.org/package/conda-forge/mgis | `mgis-3.2-np2py313h4589c0b_0.conda` | 1,109,625 | 2026-12-23 |
| MSYS2, https://packages.msys2.org/packages/mingw-w64-ucrt-x86_64-tfel | `mingw-w64-ucrt-x86_64-tfel-5.2.0-2-any.pkg.tar.zst` | 6.30 MB | 2026-12-18 |

- PyPI covers Python 3.9 to 3.15, conda-forge 3.11 to 3.15. Our solver pack has Python 3.13 and numpy 2.5.5, which
  fits both. No processor or graphics card needs are stated.
- **Using** a finished law needs nothing more. **Making** one needs a C++20 compiler, "`Visual Studio` `2022` or
  later" (TF/docs/web/install-windows-VisualStudio.md), and the same kind of compiler as MFront itself.
- The Python package says of itself: "On Windows, building behaviours requires Visual Studio and is not tested."
  (TF/bindings/python/pip/test_wheel.py)
- The compiler in our solver pack (GCC 16.2, MinGW) does not match the PyPI and conda-forge files, which are built
  with Visual Studio or clang. Only the MSYS2 package belongs to its family. Mixing them: NOT CONFIRMED, and I expect
  it to fail.
- **So the user never compiles.** We compile a small law library on a Windows build server with Visual Studio and ship
  the finished DLL.
- That this works is shown by **Code_Aster on conda-forge**: version 18.2.1 has Windows builds
  (`code-aster-18.2.1-py313_nompi_h5c2dae1_0.conda`, 24,122,249 bytes, 2026-12-22,
  https://api.anaconda.org/package/conda-forge/code-aster) and contains `AsterMFrOfficial.dll`, a library of MFront
  laws built with Visual Studio (patch in https://github.com/conda-forge/code-aster-feedstock).
- **Version trap:** that package requires `mfront >=5.1.0,<5.1.1` and `mgis >=3.1,<3.1.1`. In one environment with
  Code_Aster we get MFront 5.1.0 and MGIS 3.1, not the newest ones. Build the law library with 5.1.0 then.

### 3.5 Size on disk

**44.9 MB** unpacked: tfel-mfront 41,071,804 bytes plus mgis 3,794,973 bytes, added up from the tables of contents of
the two PyPI files. numpy and the Visual C++ run-time files are already in our solver pack. Inside the Code_Aster
package it adds 6.7 MB packed (5,619,690 + 1,096,869 bytes for versions 5.1.0 and 3.1).

### 3.6 How it runs without a window

- **Compile a law** (our build server only): `mfront --obuild --interface=generic Law.mfront`
- **Test one point:** `mtest Law.mtest`, a text file with the load history. It writes a table.
- **From Python** (MG/docs/web/bindings-python-small_strain.md): `mgis.behaviour.load(library, name, hypothesis)`,
  then `MaterialDataManager(behaviour, n)` for n points, then `integrate(...)`. The stress is in
  `data.s1.thermodynamic_forces`, the tangent in `data.K`; `update(data)` accepts the step.
- **Meshes:** none. It works on lists of points that the finite element program hands over.
- **Progress and stopping** belong to the calling program. `integrate` returns a status for every call; it must be
  checked.
- **Two traps that hang a program without a window**, both named in the Code_Aster patch: without the variable
  `TFELHOME` the tool `tfel-config` "reports it in a blocking message box"; and a build without
  `CMAKE_BUILD_TYPE=Release` uses "MSVC Debug flags" that do not fit.

**With the solvers we have**

| Solver | Way in | State |
|---|---|---|
| FEniCSx 0.11 | call MGIS from our own point routine (`structural/fenicsx_nl.py`) | open, recommended |
| FEniCSx, package `dolfinx_materials` 0.3.0 | https://github.com/bleyerj/dolfinx_materials | "supports FEniCSx version `0.10.0`", ours is 0.11; Windows NOT CONFIRMED; licence CC BY-SA 4.0, usable in GPLv3 one way only |
| Code_Aster 18.2.1 | built in | works on Windows by its package; whether its MFront tests run there is NOT CONFIRMED |
| CalculiX 2.24 of our pack | material names beginning with "@" | **not possible**: the conda-forge build lacks the switch `CALCULIX_EXTERNAL_BEHAVIOURS_SUPPORT` |
| CalculiX 2.24 of the official Windows archive | the same | NOT CONFIRMED; a forum post of 2022 says yes for 2.19 (https://calculix.discourse.group/t/calculix-mfront/205) |

### 3.7 What it would add here

- **A new family of materials in the study `nonlinear`.** Today plasticity means one law: a bilinear curve with
  isotropic hardening, solved by CalculiX and FEniCSx. (Kratos is left out for plasticity since it failed benchmark
  N1; see `LIMITS` in `structural/solvers.py`.) Under repeated load that law stops yielding after the first cycle,
  which real steel does not.
- **New results:** the closed stress-strain loop, plastic strain per cycle, creeping growth of strain under uneven
  cycles (ratcheting), better residual stress after reversed bending.
- **Later:** creep together with plasticity, concrete, soil, single crystals. For crystals see
  docs/research_tools_materials.md, section 3.1.
- **Little law text to write:** MFront has ready blocks for hardening, among them "Prager", "Armstrong-Frederick",
  "Burlet-Cailletaud" and "Chaboche 2012" (TF/docs/web/StandardElastoViscoPlasticityBrick.md).
- It adds nothing to linear studies.

### 3.8 Second solver or exact solution for every output

**One law in two programs is one witness, not two.** If FEniCSx and Code_Aster both call the same MFront library, an
error in the law is in both. The partner needs its own version of the law:

| Output | Solver 1 | Solver 2 | Exact |
|---|---|---|---|
| stress-strain loop | FEniCSx with MFront | Code_Aster with its **built-in** law (VMIS_CIN1_CHAB, VMIS_CIN2_CHAB) | M2 |
| accumulated plastic strain | same | same | M1, M2 |
| growth of strain per cycle | same | same | M2 |
| loops with shear | same | same | M1, M3 |
| residual stress | same | same | difference of two exact states in M3 |

- **Kratos 10.4.4** has the same type of law (Armstrong-Frederick). Its update multiplies the back stress rate with a
  plastic strain whose shear terms are already doubled (`rSecondVector[i] *= 2.0` in
  `custom_utilities/advanced_constitutive_law_utilities.cpp`, used in `generic_cl_integrator_kinematic_plasticity.h`,
  both in its ConstitutiveLawsApplication). I calculated the consequence: right for pure tension; 1.4 to 2.0 times too
  large in shear; in M3 a torque 22 to 24 % too high **(my calc)**. Not shown by a run: NOT CONFIRMED. Do not use it
  before M3 has passed.
- **CalculiX** offers `*PLASTIC, HARDENING=KINEMATIC` and `COMBINED`. By its manual (section 6.8) the kinematic part
  follows the plastic strain and has no fading memory. So it can only check the special case without that memory.

### 3.9 Benchmarks, fixed before any run

The law: the yield surface has the size R(p) = R_inf + (R_0 - R_inf) exp(-b p) and moves by X = X_1 + X_2 + ...; each
part follows X_i = 2/3 C_i a_i with da_i = de_p - g_i a_i dp. p is the accumulated plastic strain.

**M1. Tension and shear together** (Code_Aster test SSNV101)
- One cube element. Tension sigma and shear tau rise together, sigma = tau, from 0 to 143.5 MPa. E = 145,200 MPa, nu =
  0.3, R_0 = 87, R_inf = 151 MPa, b = 2.3, C_1 = 63,767 and C_2 = 498,336 MPa, g_1 = 341, g_2 = 17,184. Here C also
  changes with p: C_i (1 + (k - 1) exp(-w p)), k = 0.43, w = 6.09.
  https://ericca.uqtr.ca/fr11.7/man_v/v6/v6.04.101.pdf ; law: https://ericca.uqtr.ca/fr13.6/man_r/r5/r5.03.04.pdf
- Printed reference at the end: p = 0.1922, strain 0.09709, shear strain 0.1454, tolerance 1.1 %.
- **These values belong to a slightly different law.** The test's equations leave out the term from the change of C;
  solved that way I get p = 0.191988. The documented law gives **p = 0.190153**. Code_Aster itself calculates 0.190150
  and 0.190153 (`VALE_CALC` in https://gitlab.com/codeaster/src/-/raw/main/astest/ssnv101a.comm and
  https://gitlab.com/codeaster/src/-/raw/main/astest/mfron01a.comm ), which confirms it. The second test runs the
  built-in law and an MFront law side by side on this case.
- **Reference (my calc:** closed form for X, one equation solved for p):

| sigma = tau | p | strain | shear strain (tensor) |
|---|---|---|---|
| 100.0 MPa | 0.023959 | 0.012668 | 0.018865 |
| 109.0 MPa | 0.048323 | 0.024912 | 0.037218 |
| 125.0 MPa | 0.101558 | 0.051640 | 0.077288 |
| 143.5 MPa | 0.190153 | 0.096065 | 0.143900 |

- At least 200 equal load steps: a simple implicit method is then within 0.2 % from 100 MPa on. Compare at all four
  points, because the last one does not depend on the number of steps and so hides step errors.
- **Limit 0.5 %.** Reason: 0.2 % for the steps, and the two versions of the law differ by 0.97 %, so a wider limit
  could not tell them apart. Against the printed values only the test's own 1.1 % applies.

**M2. Repeated tension and compression, closed forms**
- One element. E = 210,000 MPa, yield stress 200 MPa constant, C = 60,000 MPa, g = 300.
- **Reference**, stable loop: stress amplitude = 200 + (C/g) tanh(g e_p), e_p = plastic strain amplitude. It follows
  from the branch formula in R5.03.04, section 4 **(my calc,** checked by stepping through repeated cycles):

| Total strain amplitude | Plastic strain amplitude | Stress amplitude |
|---|---|---|
| 0.004 | 0.002451 | 325.26 MPa |
| 0.006 | 0.004234 | 370.78 MPa |
| 0.010 | 0.008110 | 396.94 MPa |

- **Reference**, uneven cycles between +350 and -300 MPa: growth per cycle (1/g) ln{[(C/g)^2 - (-300 + 200)^2] /
  [(C/g)^2 - (350 - 200)^2]} = **0.00179666** **(my calc)**.
- **Limits:** 0.5 % for the loop (exact law, one element; only steps count). 2 % for the growth with at least 400
  steps per half cycle: a simple implicit method is then 1.4 % too high, with 50 steps 12 %, with 20 steps 33 % **(my
  calc)**.

**M3. Repeated twisting of a round bar** (finds errors in shear)
- Solid bar, radius 10 mm, any length; one end fixed, the other turned back and forth so that the shear strain at the
  surface is +0.02 and -0.02. Material as M2, nu = 0.3.
- **Reference (my calc:** exact law at each radius, one integral over the radius): torque **447.56 N m** at the first
  turning point, then -468.53, 467.21 and stable at **467.405 N m**. Without the moving part of the law it would be
  241.84.
- At least 50 steps per half cycle (error 0.3 %) and 64 straight edges around the bar (0.3 %), or curved elements.
- **Limit 2 %.** Reason: 0.6 % from steps and roundness, the rest for the mesh along the radius. An error of the
  Kratos kind would show as 22 %.

**M4. Measured steel** (tests the law, not the solver)
- Data of Bari and Hassan 2000 as given by Ansys: E = 26,300 ksi (181.3 GPa), nu = 0.302, yield 18.8 ksi (129.6 MPa),
  C = 5,174,000 / 17,155 / 895.18 ksi, g = 4,607,500 / 1,040 / 9, strain amplitude 0.01.
  https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_tec/teccurvefitchabmodel.html ,
  https://ansyshelp.ansys.com/public/views/secured/corp/v261/en/ans_tec/teccurvefitchabresults.html
- **Reference:** the closed form of M2 with three parts gives **43.86 ksi = 302.4 MPa** **(my calc)**. The page prints
  "43.6" calculated and "41.1" (283.4 MPa) measured.
- **Limits:** 0.5 % against 43.86 ksi (the same reason as M2); 10 % against the measurement, because the published fit
  itself is 6 % above it.

**Other published tests that come with a reference**
- MFrontGallery (https://github.com/thelfer/MFrontGallery, LGPL-3.0 or CeCILL-C, last commit 2026-11-20) has laws with
  reference files, among them concrete creep (EDF 2021, five tests), thermal strain of concrete under load (Torelli
  2018, one- and two-axial), and soil in the triaxial test (modified Cam clay).
- Code_Aster test SSNV118 for a later version with creep: law VISCOCHAB with 25 constants, checked by the program
  SIDOLO: strain 1.49455e-2, p = 1.69335e-2 (https://ericca.uqtr.ca/fr13.6/man_v/v6/v6.04.118.pdf).

### 3.10 Smallest useful first version

- **Inputs:** E, nu, R_0, R_inf, b, up to three pairs C and g; the load as a table over time (the same table as for
  the earthquake record in section 2.10); number of cycles.
- **Outputs:** loop at a chosen point, accumulated plastic strain, plastic strain and strain growth per cycle,
  residual stress.
- **Refuse:** large strain; constants that change with temperature (issue 1362 below); shells and plane stress; any
  law that has no second, separately written version.
- **Parts of the work:** the law file and its DLL from the build server; the call in `fenicsx_nl.py`, whose point
  routine is the natural place; the command file for Code_Aster; load table and loop plot; tests M1-M4; licence texts;
  guide entry.
- **Cheaper first step:** write this one law directly in `fenicsx_nl.py` and check it against Code_Aster. MFront then
  follows when a second or third law is wanted.
- **Size of the tests:** M1, M2 and M4 have one element; M3 a few thousand nodes. Run time and memory: NOT CONFIRMED.

### 3.11 Risks, traps, not confirmed

- **Issue 1362, open:** "Final stress derived from @ComputeStress: elastic properties at t + theta dt". The reported
  example gives 1.51442e8 instead of 1.00962e8 when E changes within a step. That is why temperature is refused above.
  https://github.com/thelfer/tfel/issues/1362
- **Issue 1476, open:** a link failure with MinGW for outside programs. https://github.com/thelfer/tfel/issues/1476
- **Issue 1502, closed 2026-11-22:** "Parallel compilation fails randomly on Windows". So build the laws one
  at a time, unless the release in use is known to have the repair. In which release it is: NOT CONFIRMED.
  https://github.com/thelfer/tfel/issues/1502
- Laws written for expansion with temperature are refused by the CalculiX interface.
- MFront's comparison with Code_Aster's built-in laws ("the results obtained with both implementations are
  indistinguishable", TF/docs/web/benchmark.md) dates from 2014.
- MFront's own test `chaboche.mtest` (TF/mfront/tests/behaviours/generic/chaboche.mtest) is the case M1 with
  Code_Aster's 12-step curve as its reference. That curve is up to 30 % too high in the middle (at 91.75 MPa, my
  calc). It proves that the two programs agree, not that the curve is right.

---

## 4. What this changes in the plan

1. **Sentence on OpenSees.** Suggested text: "OpenSees: anyone may use it internally, but only educational, research
   and non-profit bodies may pass it on, and only non-commercially. Not bundled. Elastic earthquake analysis goes into
   our own dynamics study; yielding frames later to suanPan (GPL) and Code_Aster."
2. **MYSTRAN is no replacement for OpenSees**, as the present sentence suggests. It has no time history and nothing
   nonlinear. It belongs to the shell and frame study.
3. **New small item, independent of all three tools:** let the dynamics study notice a time step that is too large, by
   running CalculiX with `*MODAL DYNAMIC` (section 2.7). It repairs a weak point of today's verdict.
4. **Suggested order:** the time step check first, because it concerns results the program gives today. MYSTRAN does not
   depend on step S1 (Code_Aster), so it can come before or beside it. Then the earthquake record; cyclic plasticity
   after S1; suanPan last.
5. **After step S1 use MFront 5.1.0**, not 5.2.0, as long as Code_Aster's package demands it.

---

## Appendix A. NOT CONFIRMED

**MYSTRAN**
- Whether MC64 is really absent from the Windows file. How to check: search the file for its names.
- Date of the next release with the repaired beam buckling.
- The buckling error by a run. It rests on the two source texts and my calculation.
- Run time and memory of the tests.

**OpenSees and the alternatives**
- Size and date of the official Windows file; which libraries it contains; exit codes.
- Licences of FEDEASLab, STKO and of SPIKE inside suanPan.
- That FEDEASLab needs Matlab: seen only in a search result.
- The time step weakness of our dynamics study by a run. It rests on the code and my calculation.
- Run time and memory of the tests.

**MFront**
- Compiling laws on Windows with the PyPI or conda-forge files (its authors say "not tested").
- Mixing laws built with MinGW and an MGIS built with Visual Studio.
- The MFront switch in the official Windows archive of CalculiX 2.24 (http://www.dhondt.de/calculix_2.24_4win.zip).
- MFront tests of Code_Aster on Windows; `dolfinx_materials` on Windows.
- In which release issue 1502 was repaired.
- The Kratos shear error by a run. Nothing about it was found in its issue tracker.
- Run time and memory of the tests.

## Appendix B. Sources that could not be read

- FEDEASLab, https://filippou.ce.berkeley.edu/fedeaslab : no secure connection possible; two other addresses answered
  403 and 404.
- OpenSees message board: closed at the time.
- Two papers on core.ac.uk: 403. A thesis at repository.lib.ncsu.edu: a web page instead of the file. dlib.si: no
  answer.
- CalculiX source file `calculix_external_behaviours.c`: 503 and 404. So how the official Windows build treats MFront
  laws could not be read there either.
- Bari and Hassan 2000 itself (International Journal of Plasticity 16, 381-409): not opened. The data come from the
  Ansys pages named in M4.
