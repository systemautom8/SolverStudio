# Research: no WSL dependency (close-out C1, 2026-12-11)

Every version, download address and constant the Windows solver pack and the Windows-native solver paths rely on,
with the page it was read from (read 2026-12-11 unless noted). Package metadata was read from the official package
indexes' JSON interfaces (anaconda.org API, PyPI JSON API) - the same data their web pages show.

## 1. The tool that builds the pack: micromamba

* https://mamba.readthedocs.io/en/latest/installation/micromamba-installation.html - "micromamba is a fully
  statically-linked, self-contained, executable." / "all environments and cache will be created by default under the
  MAMBA_ROOT_PREFIX environment variable." Releases: https://github.com/mamba-org/micromamba-releases/releases
* Downloaded from https://github.com/mamba-org/micromamba-releases/releases/latest/download/micromamba-win-64
  (HTTP 200, 11,723,264 bytes); `micromamba.exe --version` printed `2.10.0`. No administrator prompt: it is a plain
  program; the environment and its package cache live inside the pack (MAMBA_ROOT_PREFIX = <pack>\mamba, emptied by
  `micromamba clean -a` after the install).

## 2. conda-forge win-64 packages (FEniCSx, CalculiX, the form compiler)

Platforms per package, read from https://api.anaconda.org/package/conda-forge/<name> (2026-12-11):

| package | win-64? | newest on win-64 | other platforms | used |
|---|---|---|---|---|
| fenics-dolfinx | yes | 0.11.0 (3 builds) | linux-64 / aarch64 / osx 0.11.0 | yes |
| calculix | yes | 2.24 | linux, osx 2.24 | yes |
| gcc (MinGW-w64 UCRT) | yes | 16.2.0 | - | yes (FEniCSx form compiler) |
| petsc, petsc4py, slepc, slepc4py | **no** (linux-64, aarch64, ppc64le, osx only) | - | 3.26 | - |
| openfoam | **no** (linux-64 2412 only) | - | - | - |
| pymeep (Meep) | **no** (linux, osx 1.36.0) | - | - | - |
| openmc | **no** (linux, osx 0.16.0) | - | - | - |
| geant4 | **no** (linux, osx 11.5.0) | - | - | - (the PyPI wheel is used) |
| lammps | **no** (linux, osx 2025.07.22) | - | - | - |
| getdp, necpp, pynec, yade, liggghts, pysph | not on conda-forge ("could not be found") | - | - | - |
| msmpi | yes 10.1.2 | | | not needed |
| micromamba | yes 2.10.0 | | | the GitHub binary instead |

Builds installed (file names and dependencies as the API lists them):

* `win-64/fenics-dolfinx-0.11.0-py312h7f46016_101.conda` (uploaded 2026-06-23) - depends: "vs2022_win-64, pkg-config,
  fenics-libdolfinx ==0.11.0 py312h638a12d_101, cffi, mpi4py, numpy >=2, fenics-basix 0.11.*, fenics-ffcx 0.11.*,
  fenics-ufl 2026.1.*, ... impi_rt >=2021.16.0,<2021.16.1.0a0, hdf5 >=1.14.6,<1.14.7.0a0 mpi_impi_*, ...
  _python_abi3_support 1.*, cpython >=3.12" - **no petsc4py / slepc4py** in the list: on Windows DOLFINx assembles
  into its own CSR matrices and SciPy solves (solverstudio/modules/structural/fenicsx_la.py). The abi3 build installs
  on Python 3.13 (the pack's Python: conda-forge python 3.13.18).
* `win-64/calculix-2.24-pl5321h7abefab_0.conda` (2026-11-23) - depends: "arpack, libgfortran5 >=15.3.0, libgfortran,
  libgcc >=15, ucrt >=10.0.20348.0, libwinpthread ..., libblas >=3.9.0,<4.0a0, arpack >=3.9.1,<3.10.0a0 nompi_*,
  liblapack ...". `ccx.exe -v` prints "This is Version 2.24"; its log of a static run reads "Factoring the system of
  equations using the symmetric spooles solver" / "Using up to 1 cpu(s) for spooles." - the same solver (SPOOLES) as
  the Ubuntu package 2.21 in WSL.
* `win-64/gcc-16.2.0-h871753f_4.conda` (2026-08-25) - "depends: gcc_impl_win-64 16.2.0 h6b76af2_4" (MinGW-w64 UCRT
  toolchain, with m2w64-sysroot_win-64 12.0.0).
* The whole environment: `micromamba create -p <pack>\env -c conda-forge --override-channels python=3.13
  fenics-dolfinx=0.11.0 calculix=2.24 scipy numpy h5py setuptools pip "libblas=*=*openblas" gcc` - 94 packages,
  246 MB downloaded, 1.4 GB installed (1.6 GB with the pip wheels below); `libblas=*=*openblas` keeps the 600 MB MKL out.

### FEniCSx on Windows: what had to be found out

* **Form compiler.** FFCx builds every form with CFFI at run time. ffcx/codegeneration/jit.py (0.11.0, installed copy):
  "if sys.platform.startswith("win32"): cffi_base_compile_args = ["-std:c17"]" (a Microsoft compiler flag) and
  "raise NotImplementedError("win32 platform does not support C99 _Complex numbers")". The conda package depends on
  `vs2022_win-64` (Visual Studio's activation script) - a clean PC has no Visual Studio. On this PC setuptools found
  Visual Studio 2019 Build Tools (14.29) and cl.exe failed on the generated code ("returned non-zero exit status 2").
  So the pack carries GCC and solverstudio/modules/structural/ss_jit.py makes CFFI compile with it (same C source,
  `gcc -shared -O2 -std=c17 -D__STDC_NO_COMPLEX__ -static-libgcc ... -lpython313`).
* **Struct layout.** ffcx/codegeneration/ufcx.h (0.11.0): `typedef struct ufcx_integral { const bool*
  enabled_coefficients; ufcx_tabulate_tensor_float32* ...; ufcx_tabulate_tensor_float64* ...; #ifndef
  __STDC_NO_COMPLEX__ ufcx_tabulate_tensor_complex64* ...; ufcx_tabulate_tensor_complex128* ...; #endif bool
  needs_facet_permutations; uint64_t coordinate_element_hash; uint8_t domain; }`. Microsoft's compiler defines
  `__STDC_NO_COMPLEX__` (DOLFINx's C++ library was built with it), GCC does not: without `-D__STDC_NO_COMPLEX__` the
  first form failed with "Generated integral geometry element does not match mesh geometry: 0, 15741610497873493039"
  (the hash read from the wrong place). With it: P2 Poisson on a unit cube exact to 1.1e-14.
* **MPI.** DOLFINx for Windows uses Intel MPI (impi_rt 2021.16). Started without mpiexec, MPI_Init failed ("Fatal error
  in internal_Init_thread: Other MPI error ... MPIDI_OFI_mpi_init_hook"); `I_MPI_FABRICS=shm` fixes it (measured: then
  "size 1 Intel(R) MPI Library 2021.16 for Windows* OS"). Intel MPI Library Developer Reference for Windows 2021.16,
  https://www.intel.com/content/www/us/en/docs/mpi-library/developer-reference-windows/2021-16/communication-fabrics-control.html:
  "I_MPI_FABRICS=ofi | shm" ... "shm: Shared memory transport (used for intra-node communication only)."
* **API 0.10 -> 0.11.** dolfinx 0.11.0 signatures read from the installed package: `create_mesh(comm, cells, e, x,
  partitioner=None, max_facet_to_cell_links=2)` (the scripts' call order still fits), `assemble_matrix(a, bcs=None,
  diag=1.0, ...) -> la.MatrixCSR` ("The returned matrix is not finalised, i.e. ghost values are not accumulated" - so
  scatter_reverse() before to_scipy()), `apply_lifting(b: NDArray, a, bcs, x0=None, alpha=1)`, `DirichletBC.set(x,
  x0=None, alpha=1)`, `DirichletBC.dof_indices()` "Sorted array of dof indices (unrolled)". `Form.function_spaces`
  holds C++ objects in 0.11 (a Function cannot be made from them): the trial space is taken from the UFL form's
  arguments instead.
* **Eigenproblems.** SLEPc's Krylov-Schur at a target is replaced by ARPACK through scipy.sparse.linalg.eigsh on the
  free dofs; linear buckling (K x = lambda K_G x, K_G indefinite) as the symmetric problem K_G x = mu K x with K
  positive definite, mu = 1/lambda, largest mu first. ARPACK tol 1e-10 (relative Ritz-value accuracy): with tol 1e-14 the
  Maxwell cavity (a huge null space of gradient fields next to the shift) ran 7 minutes without finishing; with 1e-10
  and more pairs requested until 5 physical modes are among them the cavity's five modes come within 0.014 % of exact.

## 3. PyPI wheels for win_amd64 (installed into the pack's environment with `pip install --no-deps`)

From https://pypi.org/pypi/<name>/json (file names and upload dates as listed):

| project | version | file | uploaded |
|---|---|---|---|
| PyNEC (NEC-2, the nec2++ engine) | 2.4.1 | pynec-2.4.1-cp311-abi3-win_amd64.whl | 2026-11-23 |
| geant4-pybind (Geant4 11.4) | 0.1.3 | geant4_pybind-0.1.3-cp313-cp313-win_amd64.whl | 2026-05-08 |
| KratosMultiphysics | 10.4.4 | kratosmultiphysics-10.4.4-cp313-cp313-win_amd64.whl | 2026-09-28 |
| KratosDEMApplication | 10.4.4 | kratosdemapplication-10.4.4-cp313-cp313-win_amd64.whl | 2026-09-28 |
| pySPlisHSPlasH | 3.0.0 | pysplishsplash-3.0.0-cp313-cp313-win_amd64.whl | 2026-12-01 |

* Each declares only numpy as a dependency (PyNEC: "Requires-Dist: numpy"; KratosDEMApplication:
  "kratosmultiphysics==10.4.4"; pySPlisHSPlasH: "numpy"; geant4_pybind: none) - pip report of the dry run.
* Checked and **not** usable: PySPH 1.0b2 (sdist only - it compiles code at run time), Meep on PyPI ("meep 1.0.6",
  an unrelated pure-Python package), OpenMC (no PyPI package), openEMS on PyPI (0.0.0 placeholder; the official
  wheels come with the openEMS package below), DualSPHysics, LIGGGHTS, Yade (none).
* The same PyNEC reproduces the NEC-2 manual's Example 1 to the WSL value: 82.6967 + j46.3023 ohm (manual 82.6979 +
  j46.3060) - tests/bench_antennas.py A1 with WSL hidden. geant4_pybind 0.1.3 is also the version in WSL's 'rad'
  environment (pip list there: "geant4_pybind 0.1.3"); natively `import geant4_pybind` reports
  "geant4-11-04-patch-01 [MT]".

## 4. openEMS (official Windows package)

* https://api.github.com/repos/thliebig/openEMS-Project/releases: "v0.37.0 2026-10-09 openEMS v0.37.0", asset
  "openEMS_x64_v0.37.0_msvc.zip 65207912 https://github.com/thliebig/openEMS-Project/releases/download/v0.37.0/openEMS_x64_v0.37.0_msvc.zip".
* Its README.txt: "openEMS runs directly from this folder, there is nothing to install." Its python\README.txt: "Each
  wheel is built for one 64-bit Python version, e.g. "cp313" in the file name means Python 3.13" and "setx
  CSXCAD_INSTALL_PATH C:\openEMS - This has to be the folder containing CSXCAD.dll". The pack's Python is 3.13 for this
  reason (wheels csxcad-0.7.0-cp313 and openems-0.37.0-cp313); core/native.env() sets CSXCAD_INSTALL_PATH for its
  child processes instead of setx (nothing changed in the user's settings). The copy used here was already on this PC
  (%USERPROFILE%\SolverStudioTools\openems\openEMS, README: "Package: openEMS_x64_v0.37.0_msvc").

## 5. Geant4 data sets

* geant4_pybind 0.1.3 (the wheel's own start-up code): `DATASET_URL = "https://cern.ch/geant4-data/datasets"`; when
  a data set is missing it asks "Would you like to download the missing ones? [Y/n]" (an input() call - a child
  process without a console then fails with "EOFError: EOF when reading a line" -> "ImportError: initialization
  failed"); `if "GEANT4_DATA_DIR" in os.environ: # Use installed datasets return`, and a data set whose environment
  variable is set is not looked for. The pack sets GEANT4_DATA_DIR and every variable (core/native.env()).
* The twelve data sets and the MD5 of their .tar.gz, from the same list: G4NEUTRONHPDATA G4NDL4.7.1
  54f0ed3995856f02433d42ec96d70bc6; G4LEDATA G4EMLOW8.8 328330009df633f7e9b3a9f445745298; G4LEVELGAMMADATA
  PhotonEvaporation6.1.2 d80ba9bdefcf9e23487a26adfa273304; G4RADIOACTIVEDATA RadioactiveDecay6.1.2
  20d494f73d4bddabd7fab5c06a58895c; G4PARTICLEXSDATA G4PARTICLEXS4.2 b63341cc97a472b04ff607b094493174; G4PIIDATA
  G4PII1.3 05f2471dbcdf1a2b17cbff84e8e83b37; G4REALSURFACEDATA RealSurface2.2 ea8f1cfa8d8aafd64b71fb30b3e8a6d9;
  G4SAIDXSDATA G4SAIDDATA2.0 d5d4e9541120c274aeed038c621d39da; G4ABLADATA G4ABLA3.3 b25d093339e1e4532e31038653580ca6;
  G4INCLDATA G4INCL1.3 72c3ff5f7f1e6f727f2ebf3b11ce784f; G4ENSDFSTATEDATA G4ENSDFSTATE3.0
  c500728534ce3e9fb2fefa0112eb3a74; G4CHANNELINGDATA G4CHANNELING2.0 e853fbcba1e8640f7c3a437253955482.
* On this PC the ten data sets the studies need were copied from WSL's ~/.geant4_pybind (identical files, nothing
  downloaded; 1.97 GB); RealSurface (optical surfaces) and G4CHANNELING (crystal channeling) are left out - no study
  uses them. packaging/build_windows_pack.py downloads them from the address above with the MD5 check when no local
  copy is given.

## 6. Codes with no Windows build that could be obtained

* **GetDP**: the Windows binaries are published on getdp.info only (https://getdp.info/bin/Windows/); 2026-12-11
  every request was refused ("connect ECONNREFUSED 139.165.194.34:443"; curl: no response). Dropped (the rule: a site
  that refuses automated reading is dropped). Without WSL the magnetics study runs on FEniCSx (pack) + scikit-fem.
* **DualSPHysics**: https://dual.sphysics.org/downloads/ - "Please, fill this form in order to receive the download
  links." (name, organization, e-mail, captcha); the GitHub repository's bin/windows holds GenCase, PartVTK,
  IsoSurface, MeasureTool and PartVTKOut but no DualSPHysics executable (its README.txt: "The GitHub repository
  includes only the main tools ... The rest of the tools and examples can be found in the full DualSPHysics package
  available at https://dual.sphysics.org/downloads/"). Not filled in (personal details) - the owner can.
* **Meep, OpenMC, Yade, LIGGGHTS, PySPH**: no Windows build on conda-forge or PyPI (section 2, 3).

## 7. Own second solvers written for the Windows-native pairs

### 7a. 1-D FDTD for the wall (solverstudio/modules/antenna/fdtd1d.py)

J. B. Schneider, "Understanding the Finite-Difference Time-Domain Method", Chapter 3 (https://eecs.wsu.edu/~schneidj/ufdtd/chap3.pdf):
* Sec. 3.12 "Lossy Material": "a suitable discretization of Ampere's law when loss is present is
  sigma (E^{q+1}[m] + E^q[m]) / 2 + eps (E^{q+1}[m] - E^q[m]) / dt = (H^{q+1/2}[m+1/2] - H^{q+1/2}[m-1/2]) / dx (3.51)
  ... The result is E^{q+1}[m] = (1 - sigma dt/(2 eps)) / (1 + sigma dt/(2 eps)) E^q[m] + (dt/(eps dx)) /
  (1 + sigma dt/(2 eps)) (H^{q+1/2}[m+1/2] - H^{q+1/2}[m-1/2]). (3.52)"
* The simple absorbing boundary (Courant number one): "the next time step the value that was at ez[1] should now appear
  at ez[0] ... Thus, a simple ABC can be realized by adding the following line ... ez[0] = ez[1];" and "This
  discussion further supposes the Courant number is unity."
* Checked (tests/bench_rf_wall.py, WSL hidden): concrete 20 cm at 2.4 GHz 14.580 dB (exact 14.571), brick 10 cm at
  1 GHz 3.304 (3.304), plasterboard 1.25 cm at 5.8 GHz 0.915 (0.916), glass 6 mm at 28 GHz 2.534 (2.542).

### 7b. Wire method of moments for the dipole and monopole (solverstudio/modules/antenna/hallen.py)

* The monopole is half its image dipole: Nikolova, Lecture 9 Eq. 9.66 (quoted in research_closeout_em_radiation.md,
  Topic 1).
* Feed of a fat wire. NEC-2's dipole source in nec_antenna.py is an applied-field voltage source on one segment
  (EX type 0 on the centre segment; 21 segments on the 0.5 m dipole -> 23.8 mm), Meep's a two-cell (5 mm) gap. The
  app's MoM with a zero-width (delta) gap and the exact thin-wire kernel puts the default dipole's resonance (radius 10
  mm, L 0.5 m) at 278.6 MHz against NEC-2's 272.6 and Meep's 272.6 (+2.2 %); with the voltage spread as a uniform field
  over a gap g (measured 2026-12-11, exact kernel, 32 / 40 / 64 segments): g 5 mm 278.0-278.3 MHz, g 20 mm (one wire
  diameter) 275.1-276.4, g 23.8 mm 274.7-276.0; resistance at resonance 74.0-74.8 ohm with g 20-24 mm (NEC-2 73.9). The
  app uses g = one wire diameter (a physical gap of a fat dipole, independent of NEC-2's segment length):
  bench_antennas A2 (monopole, WSL hidden) NEC-2 270.93 MHz / own 276.40 (1.98 % apart, tolerance 3 %), R at
  resonance 36.35 / 37.40 ohm (2.81 %, tolerance 10 %).

### 7c. Axisymmetric magnetostatics on scikit-fem (solverstudio/modules/magnetics/skfem_axi.py)

The same weak form as the FEniCSx script (its docstring), written for scikit-fem 12.0.2 (in SolverStudio's own Python);
no new constants. Default coil (WSL hidden): B0 19.67178 mT both, exact 19.69085; probe 8.15249 both, exact 8.15458.

## 8. What the pack is and how the program finds it

* Built by packaging/build_windows_pack.py; manifest.json lists each component (version, main file, source).
* core/native.py looks in: SOLVERSTUDIO_NATIVE_PACK; <folder of the all-in-one exe>\SolverStudio-WindowsPack
  (SOLVERSTUDIO_EXE_DIR, set by packaging/allinone.cs); <package>\solvers\SolverStudio-WindowsPack; the repository
  folder; %LOCALAPPDATA%\SolverStudio\native. SOLVERSTUDIO_NO_NATIVE=1 ignores it (the WSL path only).
* Size on this PC: env 1.6 GB, openEMS 150 MB, Geant4 data 1.97 GB (+ OpenFOAM and the other tracks' parts, see the
  sections below).


## 9. Free surface (SPH)

(written by the 9. free surface work of C1, merged from research_no_wsl_sph.md)

Every version, download, equation and constant the Windows-native free-surface engines rely on, with the page it was
read from. Read 2026-12-11.

### Why the WSL engines are not used without WSL

* **DualSPHysics, Windows executable: not downloadable without a form.** https://dual.sphysics.org/downloads/ :
  "Please, fill this form in order to receive the download links." (the form asks for name, organisation, e-mail and a
  Captcha - not filled in). The GitHub repository's Windows folder has the tools but no DualSPHysics executable:
  https://raw.githubusercontent.com/DualSPHysics/DualSPHysics/master/bin/windows/README.txt : "The GitHub repository
  includes only the main tools to minimize the space required by binary files. The rest of the tools and examples can
  be found in the full DualSPHysics package available at https://dual.sphysics.org/downloads/" (listing of
  https://api.github.com/repos/DualSPHysics/DualSPHysics/contents/bin/windows : GenCase_win64.exe, IsoSurface_win64.exe,
  MeasureTool_win64.exe, PartVTKOut_win64.exe, PartVTK_win64.exe, dlls - no DualSPHysics5.4*_win64.exe).
* **PySPH: no Windows wheel.** https://pypi.org/pypi/pysph/json : version "1.0b2", summary "A general purpose
  Smoothed Particle Hydrodynamics framework", files: "pysph-1.0b2.tar.gz" (2025-05-23) only - a source package, which
  needs a C compiler at install and at run time (PySPH compiles every case).

### Engine 1: SPlisHSPlasH (pySPlisHSPlasH 3.0.0, Windows solver pack)

* Package: https://pypi.org/pypi/pysplishsplash/json : name "pySPlisHSPlasH", version "3.0.0", summary "SPlisHSPlasH
  Project Python Bindings", license "MIT", home page "https://github.com/InteractiveComputerGraphics/SPlisHSPlasH";
  file "pysplishsplash-3.0.0-cp313-cp313-win_amd64.whl" (uploaded 2026-12-01). Installed by
  packaging/build_windows_pack.py into the pack's Python 3.13 environment (`pip install --no-deps pysplishsplash==3.0.0`;
  its only requirement is numpy: METADATA "Requires-Dist: numpy").
* Scene-file parameters used (https://splishsplash.readthedocs.io/en/latest/file_format.html):
  * sim2D: "If this parameter is set to true, a 2D simulation is performend instead of a 3D simulation (default: false)."
  * particleRadius: "The radius of the particles in the simulation (all have the same radius) (default: 0.025)."
    -> r = dx / 2.
  * simulationMethod: "The pressure solver method used in the simulation (default: 4, DFSPH):" ...
    "4: Divergence-free smoothed particle hydrodynamics (DFSPH)"
  * boundaryHandlingMethod: "The boundary handling method that is used in the simulation (default: 2, Volume Maps):"
    ... "2: volume maps (Bender et al. 2019)"
  * gravitation: "Vector to define the gravitational acceleration (default: [0,-9.81,0])."
  * cflMethod "CFL method used for adaptive time stepping."; cflFactor "Factor to scale the CFL time step size." (0.5
    used); cflMaxTimeStepSize "Max. allowed time step size." (0.001 s used).
  * DFSPH maxError: "Maximal density error in percent which the pressure solver tolerates (default: 0.01)." (0.05 used;
    SPlisHSPlasH's own 2-D dam break uses 0.1); maxErrorV: "Maximal divergence error in percent which the pressure
    solver tolerates." (0.1); maxIterations: "Maximal number of iterations of the pressure solver (default: 100)." (200);
    enableDivergenceSolver: "Turn divergence solver on/off." (on).
  * stopAt: "Stop simulation at the given time and exit. When the value is negative, the simulation is not stopped."
  * viscosityMethod "1: Standard"; viscosity (Standard): "Coefficient of the kinematic viscosity" -> water's value
    below; viscosityBoundary (Standard): "Coefficient for the viscosity force computation at the boundary." (0: the
    walls do not drag the water, as in the dam-break comparisons).
  * FluidBlocks denseMode "0: regular sampling"; start "Minimum coordinate of the box which defines the fluid block.";
    end "Maximum coordinate of the box which defines the fluid block."; translation "Translation vector of the block."
  * RigidBodies geometryFile "Path to a OBJ/PLY file which contains the geometry of the body."; isWall "Defines if this
    is a wall. ..."; mapInvert "Invert the map when using density or volume maps, flips inside/outside (default:
    false)"; mapThickness "Additional thickness of a volume or density map (default: 0.0)"; mapResolution "Resolution
    of a volume or density map (defaut: [20,20,20])."
* SPlisHSPlasH's own 2-D dam break (data/Scenes/DamBreakModel_2D.json, shipped in the wheel; also
  https://github.com/InteractiveComputerGraphics/SPlisHSPlasH/blob/master/data/Scenes/DamBreakModel_2D.json):
  `"sim2D": true, "particleRadius": 0.025, ... "simulationMethod": 4, ... "boundaryHandlingMethod": 2`, the tank
  `"geometryFile": "../models/UnitBox.obj", "translation": [0,2.0,0], ... "scale": [4, 4, 1], ... "mapInvert": true,
  "mapThickness": 0.0, "mapResolution": [30,30,20]`, the water `"start": [-2.0, 0.0, -1], "end": [-0.5, 1.5, 1],
  "translation": [0.025, 0.025, 0.0]`. Run here (2026-12-11) its first particles sit at x -1.925 and y 0.075, i.e. 3
  particle radii from the walls (the block is filled from start + 2r, every 2r, with round(size / 2r) - 1 particles per
  axis: 841 = 29 x 29 particles for 1.5 m at r = 0.025).
* Found while setting it up (2026-12-11, spacing 0.05 m): with the fluid 1 or 2 radii from the volume-map walls the
  column blows apart in the first steps (front at the far wall after 0.08 s); 3 radii, as SPlisHSPlasH's own scenes,
  is stable (Martin & Moyce within 2 %). splish_case.py therefore moves a block that stands on the floor or against a
  side wall one spacing away from it (same number of particles, (w/dx) x (h/dx)). Placed so, the column hangs about a
  radius off the floor and drops onto it as it is released (its lowest particles: 3r at the start, 1.7-2r a few steps
  later), which delays the start of the surge: against SolverStudio SPH at 0.05 m the fronts differed by 4.2-4.9 %
  at 0.07-0.11 s (and 4.9 % at most, at the tolerance). So the column first comes to rest in a closed box 3 radii
  around it (the gate of the experiment; this program's choice), and the dam break starts from those positions at
  rest (velocities zero). Rest phase 0.4 s with viscosity 0.02 m^2/s: mean speed left 0.06 m/s (99 % below 0.25),
  fronts within 3.7 % at 0.05 m; 1.2 s with 0.05 m^2/s (used): mean 0.009 m/s (99 % below 0.034), fronts within
  2.3 %, wall arrival 0.6531 / 0.6590 s.
* Water's kinematic viscosity at 20 degC, https://www.engineeringtoolbox.com/water-dynamic-kinematic-viscosity-d_596.html
  (first SI table, columns temperature degC, pressure MPa, dynamic viscosity Pa s, cP, lbf s/ft2 x 1e-5, kinematic
  viscosity m2/s x 1e-6): "20 | 0.0023 | 0.0010016 | 1.00160 | 2.0919 | 1.0035" -> nu = 1.0035e-6 m^2/s.

### Engine 2: SolverStudio SPH (own weakly compressible SPH, solverstudio/modules/sph/own_sph.py)

Written for this program from the published equations below (no code of another SPH program used). Settings follow
the DualSPHysics case the WSL engine ran (sph/core.py _XML: coefsound 20, coefh 1.0, gamma 7, CFL 0.2, artificial
viscosity 0.02, density diffusion 0.1 (Fourtakas), density limits 700 / 1300), so both weakly compressible engines of
this program are set up alike - except the walls (mirrored images, below); its partner without WSL is SPlisHSPlasH's
incompressible DFSPH.

* Kernel, Wendland C2 (PySPH reference, https://pysph.readthedocs.io/en/main/reference/kernels.html,
  pysph.base.kernels.WendlandQuintic): "W(q) = α_d (1-q/2)^4(2q +1))), for 0≤q≤2, = 0, for q>2" ... "α_d = 7/(4πh²),
  for dim=2". The same normalisation in DualSPHysics' formulation page
  (https://github.com/DualSPHysics/DualSPHysics/wiki/3.-SPH-formulation, 3.1): "Quintic [Wendland, 1995]" ... "where αD
  is equal to 7/4πh2 in 2-D and 21/16πh3 in 3-D." ... "In the text that follows, only kernels with an influence domain
  of 2 h are considered." Its derivative: dW/dr = -5 α_d q (1 - q/2)^3 / h (differentiated here).
* Smoothing length, DualSPHysics' dam-break case
  (https://raw.githubusercontent.com/DualSPHysics/DualSPHysics/master/examples/main/01_DamBreak/CaseDambreak_Def.xml):
  `<coefh value="1.0" comment="Coefficient to calculate the smoothing length (h=coefh*sqrt(3*dp^2) in 3D)" />` - in
  2-D the same rule with the 2 coordinates: h = sqrt(2) dp.
* Equation of state (PySPH reference, https://pysph.readthedocs.io/en/main/reference/equations.html, TaitEOS):
  "p_a = \frac{c_{0}^2\rho_0}{\gamma}\left( \left(\frac{\rho_a}{\rho_0}\right)^{\gamma} -1\right)" (references there:
  Cole 1948, Batchelor, Monaghan). DualSPHysics case: `<gamma value="7" comment="Polytropic constant for water used in
  the state equation" />`; `<rhop0 value="1000" comment="Reference density of the fluid" units_comment="kg/m^3" />`.
* Speed of sound, same XML: `<speedsystem value="0" auto="true" comment="Maximum system speed (by default the dam-break
  propagation is used)" />`, `<coefsound value="20" comment="Coefficient to multiply speedsystem" />`,
  `<speedsound value="0" auto="true" comment="Speed of sound to use in the simulation (by default
  speedofsound=coefsound*speedsystem)" />`, `<hswl value="0" auto="true" comment="Maximum still water level to calculate
  speedofsound using coefsound" units_comment="metres (m)" />` -> c0 = 20 sqrt(g H), H = the column's height (88.6 m/s
  for 2 m). The formulation page, 3.4: "Such adjustment however, restricts the sound speed to be at least ten times
  faster than the maximum fluid velocity".
* Momentum with artificial viscosity (PySPH reference, MomentumEquation, after Monaghan 1992, Annu. Rev. Astron.
  Astrophys. 30, 543-574): "\frac{d\mathbf{v}_{a}}{dt}=-\sum_{b}m_{b}\left(\frac{p_{b}} {\rho_{b}^{2}}+\frac{p_{a}}
  {\rho_{a}^{2}}+\Pi_{ab}\right)\nabla_{a}W_{ab}", "\Pi_{ab} = \frac{-\alpha\bar{c}_{ab}\mu_{ab}+\beta\mu_{ab}^{2}}
  {\bar{\rho}_{ab}}" when "\mathbf{v}_{ab}\cdot\mathbf{r}_{ab}<0", 0 otherwise, "\mu_{ab}=\frac{h\mathbf{v}_{ab}\cdot
  \mathbf{r}_{ab}} {\mathbf{r}_{ab}^{2}+\eta^{2}}", "\bar{\rho}_{ab} = \frac{\rho_a + \rho_b}{2}". Used with beta = 0,
  c_ab = c0 and eta^2 = 0.01 h^2 (the usual value; the PySPH page does not give it - this program's choice).
  alpha = 0.02: the WSL DualSPHysics case of this study (`Visco 0.02`, ViscoTreatment 1 "Artificial"); DualSPHysics'
  page 3.2.1: "The artificial viscosity scheme, proposed by [Monaghan, 1992], is a common method within fluid
  simulation using SPH" ... "and α is a coefficient that needs to be tuned in order to introduce the proper
  dissipation."
* Continuity (PySPH reference, ContinuityEquation): "\frac{d\rho_a}{dt} = \sum_b m_b \boldsymbol{v}_{ab}\cdot
  \nabla_a W_{ab}".
* Density diffusion (DualSPHysics formulation page, 3.5): "DualSPHysics uses a diffusive term in the continuity
  equation, now written as" ... "This represents the density diffusion formulation by [Molteni and Colagrossi, 2009]"
  ... "The work of [Fourtakas et al., 2020] introduces a correction in Eq. (15.2)." ... "Since ρD=ρT-ρH (where
  superscript T and H denote the total and hydrostatic component, respectively)" ... "A (δΦ) coefficient of 0.1 is
  recommended for most applications." The DualSPHysics case: `DensityDT value="2" comment="Density Diffusion Term
  0:None, 1:Molteni, 2:Fourtakas, 3:Fourtakas(full) (default=0)"`, `DensityDTvalue value="0.1"`. Written here as
  delta h c0 times the SPH Laplacian of the dynamic density 2 sum_b V_b (rho_a - rho_b - (rho_a^H - rho_b^H))
  r_ab . grad_a W_ab / r_ab^2 (the Laplacian form of the Molteni-Colagrossi term; rho^H from the equation of state of
  a still column: rho_b^H - rho_a^H = rho0 ((1 + rho0 g (z_a - z_b) / B)^(1/7) - 1)), fluid pairs only.
* Walls - mirrored ghost particles (used). https://en.wikipedia.org/wiki/Smoothed-particle_hydrodynamics ("Fluid
  Extension"): "Such technique is based on populating the compact support across the boundary with so-called ghost
  particles[50]" ... "The 2 most popular approaches to populate the empty domain with ghost particles are
  Mirrored-Particles[53] and Fixed-Particles.[50]". Here: every fluid particle within the kernel support (2h) of the
  floor or a side wall gets its mirror image across that wall (two images and a corner image near a corner), rebuilt
  at every force evaluation; the image's normal velocity is reversed and its tangential velocity kept (a free-slip
  wall - this program's choice, matching SPlisHSPlasH run with viscosityBoundary 0); under the floor the image's
  pressure is its particle's plus 2 rho0 g z (the still-water pressure continued linearly through the wall - this
  program's choice), its density from the equation of state. Images enter pressure, viscosity and continuity, not the
  density diffusion. The study's tank is a rectangle, so the mirror images are exact.
* Walls - dynamic boundary particles (kept as an option, WALLS = "dbc"; formulation page, 3.8.1): "The Dynamic
  Boundary Condition (DBC) is the default method provided by DualSPHysics [Crespo et al., 2007]." ... "they do not
  move according to the forces exerted on them." Three layers dp apart; density not allowed below rho0 (this
  program's choice). Measured 2026-12-11 on the dam break: dp 0.05 m - surge front 3.6 % behind SPlisHSPlasH at
  t = 0.6 s, wall arrival 0.683 s; dp 0.02 m - 1.7 % behind, 0.670 s (DualSPHysics 0.6687, PySPH 0.6694 at 0.02 m);
  first-order convergence towards SPlisHSPlasH's converged front (extrapolated within 0.6 %). With mirrored walls:
  dp 0.05 m - wall arrival 0.659 s (SPlisHSPlasH 0.660), Martin & Moyce within 2.1 %. The mirror walls are the
  default for that reason (at the coarse spacing of quick runs the dynamic walls alone made the two native engines
  disagree by 6 %).
* Time stepping (formulation page, 3.7.2): "The symplectic position Verlet time integrator scheme [Leimkuhler and
  Matthews, 2016] is second order accurate in time." Done here as drift (half step) - kick (forces at the half step) -
  drift, one force evaluation per step; the half-step velocity and density take the last computed rates; density by
  rho^{n+1} = rho^n (2 - eps) / (2 + eps), eps = -(drho/dt / rho)^{n+1/2} dt (DualSPHysics' symplectic density update).
  Variable step (3.7.3): "A variable time step Δt is calculated according to [Monaghan et al., 1999] using" ...
  "where Δtf is based on the force per unit mass (|fa|), and Δtcv combines the Courant and the viscous time step
  controls." -> dt = 0.2 min(sqrt(h / |f_a|), h / (c0 + max |mu_ab|)); the DualSPHysics case:
  `<cflnumber value="0.2" comment="Coefficient to multiply dt" />`.
* Particles leaving the domain (1.5 x the tank's height, as the DualSPHysics case's `posmax z="default + 50%"`) or
  whose density leaves `RhopOutMin value="700" comment="Minimum rhop valid (default=700)"` /
  `RhopOutMax value="1300" comment="Maximum rhop valid (default=1300)"` are taken out, as DualSPHysics does.

### Reference data

Martin, J. C. & Moyce, W. J. (1952), "Part IV. An experimental study of the collapse of liquid columns on a rigid
horizontal plane", Phil. Trans. R. Soc. Lond. A 244, 312-324, Table 2 (n^2 = 2): the values in tests/bench_sph.py
(unchanged from the 2026-12-06 benchmark).


## 10. Radiation shielding

(written by the 10. radiation shielding work of C1, merged from research_no_wsl_radiation.md)

Track: the radiation shielding study (`solverstudio/modules/systems/domains.py` rad_*, `solverstudio/modules/radiation/`)
on a Windows PC without WSL. Every version, URL, constant and data source the Windows path relies on, with the page it
was read from (2026-12-11). Status markers as in `docs/research_closeout_em_radiation.md`.

### R1. What runs where

| Code | Linux (WSL) | Windows (no WSL) | Source |
|---|---|---|---|
| Geant4 11.4.p01 via geant4_pybind 0.1.3 | 'rad' conda env | Windows solver pack env (pip wheel `geant4_pybind-0.1.3-cp313-cp313-win_amd64.whl`) | R2 |
| OpenMC 0.15.3 | 'rad' conda env | **none** - Linux / macOS only | R3 |
| SolverStudio MC (own photon Monte Carlo) | - | main program (numba), data from the pack | R5, R6 |
| ENDF/B-VIII.0 total cross sections (exact answers) | `xs_lib.py`, OpenMC's Python API | `endf_data.py` + `xs_native.py`, h5py alone | R4 |

### R2. Geant4 on Windows

| Item | Verbatim quote | URL | Status |
|---|---|---|---|
| geant4_pybind | summary: "Alternative python bindings for Geant4 via pybind11"; "It's available on PyPI for all major platforms as a fully self-contained (i.e. statically linked) wheel." | https://pypi.org/project/geant4-pybind/0.1.3/ (PyPI JSON https://pypi.org/pypi/geant4-pybind/json read 2026-12-11) | CONFIRMED |
| Windows wheels of 0.1.3 | release files include `geant4_pybind-0.1.3-cp312-cp312-win_amd64.whl`, `geant4_pybind-0.1.3-cp313-cp313-win_amd64.whl` | same JSON | CONFIRMED |
| Geant4 version inside | `G4Version` of the installed wheel: "Name: geant4-11-04-patch-01 [MT]   (13-March-2026)" (printed by the pack's Python) | (the wheel itself) | CONFIRMED |
| Data sets | "You can let geant4_pybind manage and download the datasets, if the necessary environment variables haven't been set yet." | https://pypi.org/project/geant4-pybind/0.1.3/ | CONFIRMED |
| Data set list and download location (inside the wheel, `geant4_pybind` module code) | `DATASET_URL = "https://cern.ch/geant4-data/datasets"`; entries e.g. `{"name": "G4NDL", "version": "4.7.1", "filename": "G4NDL", "envvar": "G4NEUTRONHPDATA", "md5sum": "54f0ed3995856f02433d42ec96d70bc6"}`, `{"name": "G4EMLOW", "version": "8.8", ... "envvar": "G4LEDATA", "md5sum": "328330009df633f7e9b3a9f445745298"}` (twelve sets, copied into `packaging/build_windows_pack.py` G4_DATASETS); `if "GEANT4_DATA_DIR" in os.environ: # Use installed datasets` | read from `geant4_pybind.cp313-win_amd64.pyd` (embedded Python) | CONFIRMED |
| Geant4 11.4 data sets | "G4NDL" ("G4NDL-4.7.1"), "G4EMLOW" ("G4EMLOW-8.8") | https://geant4.web.cern.ch/download/11.4.0.html (already quoted in research_closeout_em_radiation.md B9-1) | CONFIRMED |

The pack's data sets were copied from the WSL install (`~/.geant4_pybind`, the same versions geant4_pybind 0.1.3
downloads); a clean build downloads them from `https://cern.ch/geant4-data/datasets/<file>.<version>.tar.gz` and
checks the md5 above (`build_windows_pack.py`). RealSurface 2.2 and G4CHANNELING 2.0 (optical surfaces, crystal
channeling) are not used by any study and are left out (their variables are still set).

Check (2026-12-11): the default study (1 MeV, 5 cm iron, 20,000 photons, seed 1) gave the same uncollided / scattered
counts natively and in WSL (0.0961 / 0.1963) and the same mean path to 3e-15 relative (5.026146981372504 vs
5.026146981372519) - the native Geant4 is the WSL one. Speed: 3.0 ms per history natively, 1.9 ms in WSL (Python
stepping action); after scoring the map once per history instead of every step (`geant4_slab.py _score_event`, the
same map to the last bit) 1.5 ms natively on 4,000 histories, 0.85 ms on the 400,000 of G1 (R7); Geant4 itself
(empty actions) 0.5 ms. SolverStudio MC: 400,000 histories of G1 in about 10 s on 4 threads.

### R3. OpenMC has no Windows build

| Item | Verbatim quote / fact | URL | Status |
|---|---|---|---|
| OpenMC install guide on Windows | "Recent versions of Windows include a subsystem for Linux that allows one to run Bash within Ubuntu running in Windows." / "First, follow the installation guide here to get Bash on Ubuntu on Windows set up." | https://docs.openmc.org/en/stable/usersguide/install.html | CONFIRMED |
| conda-forge | package `openmc` files for subdirs linux-64, linux-aarch64, osx-64, osx-arm64 (latest 0.16.0) - no win-64 | https://api.anaconda.org/package/conda-forge/openmc (read 2026-12-11) | CONFIRMED |
| PyPI | `https://pypi.org/pypi/openmc/json` answers "Not Found" (no project) | https://pypi.org/pypi/openmc/json | CONFIRMED |

So on a PC without WSL the radiation study's second code for gamma rays is SolverStudio's own photon Monte Carlo
(R5); for neutrons there is no second code (an own neutron transport code reaching the 3 % tolerances on 14 MeV
inelastic / (n,2n) transport was not built): neutron studies run on Geant4 alone, the uncollided transmission is checked
against the exact answer, and the study says plainly that OpenMC needs WSL ('not cross-checked').

### R4. The ENDF/B-VIII.0 data, read without OpenMC

| Item | Verbatim quote | URL | Status |
|---|---|---|---|
| Library | "This library includes incident neutron, photoatomic, atomic relaxation, and thermal scattering data from ENDF/B-VIII.0." | https://openmc.org/data/ | CONFIRMED (B9-1) |
| HDF5 photon format | `energy`: "Energies in [eV] at which cross sections are tabulated"; coherent `xs`: "Coherent scattering cross section in [b]"; `integrated_scattering_factor`: "Integrated coherent scattering form factor"; `anomalous_real`: "Real part of the anomalous scattering factor"; incoherent `xs`: "Incoherent scattering cross section in [b]"; `pair_production_electron` xs: "Pair production (electron field) cross section in [b]"; `pair_production_nuclear` xs: "Pair production (nuclear field) cross section in [b]"; `photoelectric` xs: "Total photoionization cross section in [b]"; subshells `designators`: "Designator for each shell, e.g. 'M2'"; per subshell `binding_energy`: "Binding energy of the subshell in [eV]", `xs`: "Photoionization cross section for subshell in [b] tabulated against the main energy grid", `threshold_idx`: "Index on the energy grid of the reaction threshold", `transitions`: "Atomic relaxation data" | https://docs.openmc.org/en/latest/io_formats/nuclear_data.html | CONFIRMED |
| HDF5 neutron format | `atomic_weight_ratio`: "Mass in units of neutron masses"; reaction `mt`: "ENDF MT reaction number"; `redundant`: "Whether reaction is redundant"; `<TTT>K/xs`: "Cross section values tabulated against the nuclide energy grid for temperature TTT (in Kelvin)"; `threshold_idx`: "Index on the energy grid that the reaction threshold corresponds to for temperature TTT (in Kelvin)" | same page | CONFIRMED |
| Interpolation OpenMC uses (Python API, OpenMC 0.15.3 `openmc/data/photon.py`) | "# Replace zero elements to small non-zero to enable log-log" `xs[xs == 0.0] = np.exp(-500.0)` ... `rx.xs = Tabulated1D(energy[threshold_idx:], xs, [len(xs)], [5])` | read from the installed package in WSL (`openmc/data/photon.py` lines 1140-1150) | CONFIRMED (code) |
| Tabulated1D scalar call | `if x <= self._x[0]: return self._y[0]` / `elif x >= self._x[-1]: return self._y[-1]`; log-log `return yi*exp(log(x/xi)/log(xi1/xi)*log(yi1/yi))` | `openmc/data/function.py` (same install) | CONFIRMED (code) |
| Natural abundances | "# Isotopic abundances from Meija J, Coplen T B, et al, "Isotopic compositions # of the elements 2013 (IUPAC Technical Report)", Pure. Appl. Chem. 88 (3)," ; `'H1': 0.99984426, 'H2': 0.00015574`, `'C12': 0.988922, 'C13': 0.011078`, `'O18': 0.0020004`, `'Fe54': 0.05845, 'Fe56': 0.91754, 'Fe57': 0.02119`, `'Pb206': 0.241, 'Pb207': 0.221, 'Pb208': 0.524` (and O16 0.9976206, O17 0.000379, Fe58 0.00282, Pb204 0.014, Al27 1.0 read from the same dict in WSL) | https://raw.githubusercontent.com/openmc-dev/openmc/v0.15.3/openmc/data/data.py | CONFIRMED |
| Constants | "(CODATA) 2018 recommendation" ... `constexpr double MASS_NEUTRON {1.00866491595}; // mass of a neutron in amu` ... `constexpr double N_AVOGADRO {0.602214076};     // Avogadro's number in 10^24/mol` | https://raw.githubusercontent.com/openmc-dev/openmc/v0.15.3/include/openmc/constants.h | CONFIRMED |

**Correction made (2026-12-11):** `xs_lib.py` (WSL) used N_A = 0.6022140857 (an older OpenMC value); OpenMC 0.15.3 uses
0.602214076. Both readers now use 0.602214076 - a change of 1.6e-8 in the atom densities, invisible in every result.

**Subset in the pack** (`radiation/endf_subset.py`, run on OpenMC's library in WSL; 35 MB in all): the photon files of
H, C, O, Al, Fe, Pb copied whole (5.7 MB); the neutron files of H1 H2 C12 C13 O16 O17 O18 Al27 Fe54 Fe56 Fe57 Fe58 Pb204
Pb206 Pb207 Pb208 with only the 294 K energy grid, every reaction's 294 K cross section and their attributes (29 MB;
the full files are 250 MB with six temperatures and the secondary distributions); a cross_sections.xml listing them.

**Check (X1, X2 in `tests/bench_radiation_own_mc.py`):** the native readers reproduce OpenMC's Python API (WSL) to
3e-16 relative: Sigma_t at 14.1 and 2 MeV (water, polyethylene, iron, lead), mu with / without coherent scattering at
0.1, 0.5, 1, 2 MeV (five materials); G4NDL Sigma_t at 14.1 MeV through the pack's Geant4 identical (0.0).

### R5. SolverStudio's own photon Monte Carlo - physics (`radiation/own_mc.py`)

Written for this app; the methods follow OpenMC's published photon physics (so the two codes' physics are the same
model), the code shares nothing with OpenMC or Geant4.

| Item | Verbatim quote | URL | Status |
|---|---|---|---|
| Coherent | "Anomalous scattering is ignored" ... dσ/dμ = π r_e² (1 + μ²) F(x,Z)²; A(x²,Z) = ∫₀^{x²} F(x,Z)² dx²; "Compute μ = 1 − 2x²/x̄²"; "Accept μ if ξ₂ < (1 + μ²)/2" | https://docs.openmc.org/en/stable/methods/photon_physics.html | CONFIRMED (read via a summarising fetch: equations as given there) |
| Incoherent | dσ_KN/dμ = π r_e² (k'/k)² [k'/k + k/k' + μ² − 1], k' = k/(1 + k(1 − μ)); "Sample μ from Klein-Nishina using Kahn's method if k < 3, otherwise Koblinger's direct method"; "Accept μ if ξ < S(x,Z)/S(x̄,Z)" | same page | CONFIRMED (same) |
| Momentum transfer | x = a k √(1 − μ), a = m_e c² / (√2 hc); x̄ = a k √2 | same page | CONFIRMED (same) - in the files x is in 1/Å (EPDL: x = sin(θ/2)/λ), checked by S2 / S3 below |
| Photoelectric, relaxation | subshell probability σ_pe,i / σ_pe; "If the vacancy has no transitions, emit a fluorescence photon from a captured free electron"; "Sample a transition using the transition probabilities"; "If non-radiative, repeat for the Auger electron's vacancy"; "If radiative, repeat for the vacancy left by the transition electron" | same page | CONFIRMED (same) |
| Pair | "Triplet is treated as pair production." "It eventually annihilates with an electron, producing two additional photons." | same page | CONFIRMED (same) |
| Subshell designators (transitions' secondary / tertiary columns) | `_SUBSHELLS = (None, 'K', 'L1', 'L2', 'L3', 'M1', 'M2', 'M3', 'M4', 'M5',` ... | https://raw.githubusercontent.com/openmc-dev/openmc/v0.15.3/openmc/data/photon.py (line 31) | CONFIRMED; checked on the data: lead K transition (secondary 3 = L2) energy 72805 eV = 88011 - 15206 (K - L2 binding) |

Choices of this code (stated): no Doppler broadening of Compton scattering (OpenMC and Geant4 Livermore have it -
it changes only the shape of the spectrum below ~100 keV); the coherent angle from F² alone (as OpenMC); electrons and
positrons are not followed (local deposition; the positron becomes two 0.511 MeV photons where it is born, as the
OpenMC 'led' runs and this study's Geant4 runs); a vacancy bound by less than the 10 keV cut is not followed (it cannot
give a photon above the cut).

| Constant | Verbatim quote | URL | Status |
|---|---|---|---|
| m_e c² | "0.510 998 950 69 MeV" ("2022 CODATA") | https://physics.nist.gov/cgi-bin/cuu/Value?mec2mev | CONFIRMED |
| h (for hc) | "4.135 667 696... x 10-15 eV Hz-1" "(exact)" ("2022 CODATA"); with c = 299 792 458 m/s exact: hc = 12398.419843320026 eV Å | https://physics.nist.gov/cgi-bin/cuu/Value?hev | CONFIRMED (hc my calc) |
| r_e (test S2, S3) | "2.817 940 3205 x 10-15 m" ("2022 CODATA") | https://physics.nist.gov/cgi-bin/cuu/Value?re | CONFIRMED |
| Random numbers | "xoshiro256+ ... are generators with statistical properties analogous to those of xoshiro256++, but with a cheaper scrambler."; "(by extracting the upper 53 bits and dividing by 2⁵³)"; "We suggest to use SplitMix to initialize the state of a generator starting from a 64-bit seed." | https://prng.di.unimi.it/ | CONFIRMED |

### R6. Checks of the own code (`tests/bench_radiation_own_mc.py`, 2026-12-11, SOLVERSTUDIO_NO_WSL=1) - ALL PASS

- S1 Klein-Nishina (Kahn) vs the exact distribution, k = 0.02 / 0.2 / 2 / 20: chi-square per bin 1.11 / 1.14 / 1.23 / 0.75.
- S2 ∫ KN S(x) dμ = the file's incoherent cross section: H +0.05 / +0.05 %, O +0.07 / -0.01 %, Fe +0.04 / +0.02 %, Pb
  +0.04 / +0.06 % (0.1 / 1 MeV) - the x convention (1/Å) is the file's.
- S3 ∫ (1 + μ²) |F + f' + i f''|² dμ = the file's coherent cross section within 0.75 % at 1 and 2 MeV (Pb 1 MeV -0.08 %);
  with F² alone (what is sampled, as OpenMC) Pb is -4.9 % (1 MeV) / -2.6 % (2 MeV) in angle shape weight - the total
  coherent cross section is always the file's.
- S4 sampled coherent / incoherent angles vs their distributions (Pb 0.1 / 1 MeV, O 1 MeV): chi-square per bin 0.55 - 1.42.
- S5 lead K vacancy: 0.96125 K x-rays per vacancy vs 0.96131 (sum of the file's K radiative probabilities).
- M1 1 MeV, 5 cm iron, 10^6 histories: uncollided 0.094152 ± 0.000292 vs exp(-mu t) = 0.094695 (-1.9 sigma; three more
  seeds of 2·10^6: -0.6, +1.5, +1.7 sigma - no bias); mu in the kernel = the exact mu to the last digit.
- M2 1 MeV point source in water, 10^6 histories (19 s): uncollided flux at 1 / 2 / 4 mfp -0.04 / -0.38 / -0.05 %;
  exposure buildup 2.085 / 3.639 / 7.724 vs NUREG/CR-5740 2.08 / 3.62 / 7.68.
- M3 identical results on 1 and 4 threads.

**High-statistics comparison with OpenMC** (OpenMC 0.15.3 in WSL, same ENDF/B-VIII.0 data, same job; 2-8·10^6
histories, 2026-12-11) - the two codes' physics are the same model, so they should agree beyond the study tolerances:

| Case | Quantity | OpenMC | SolverStudio MC | Difference |
|---|---|---|---|---|
| G1 1 MeV, 5 cm iron (4·10^6 each) | photons > 10 keV out | 0.292698 | 0.292714 ± 0.000247 | +0.005 % |
| | path in slab (cm) | 5.03796 | 5.03880 | +0.017 % |
| L3 2 MeV, 5 cm lead (4·10^6 / 8·10^6) | photons > 10 keV out (with annihilation photons) | 0.162844 ± 0.000193 | 0.16298 ± 0.00014 | +0.08 % (0.6 σ) |
| | path in slab (cm) | 2.94703 | 2.94690 / 2.94723 | 0.00 % |
| 1 MeV point source, water (2·10^6 each) | exposure buildup at 1 / 2 / 4 / 7 mfp | 2.0856 / 3.6402 / 7.7589 / 15.998 | 2.0834 / 3.6393 / 7.7382 / 15.953 | -0.11 / -0.02 / -0.27 / -0.28 % |
| | flux of all photons at 1 / 2 / 4 mfp | 7.91998e-4 / 1.81747e-4 / 1.64101e-5 | 7.92513e-4 / 1.81710e-4 / 1.64085e-5 | +0.07 / -0.02 / -0.01 % |
| 1 MeV point source, lead (2·10^6 / 6·10^6) | exposure buildup at 1 / 2 / 4 / 7 mfp | 1.3706 / 1.6694 / 2.1870 ± 0.006 / 2.879 | 1.3686 / 1.6636 / 2.1785 ± 0.004 / 2.832 | -0.15 / -0.35 / -0.39 / -1.6 % (≤ 2.5 σ) |
| | flux of all photons at 4 mfp | 1.45346e-4 | 1.44818e-4 ± 2.8e-7 | -0.36 % |

Lead comes out 0.2-0.4 % low against OpenMC at 1-4 mfp (water and iron agree within 0.3 %; the lead difference reaches
2.6 σ at 2 mfp). Not resolved: the physics this code leaves out against OpenMC is Compton scattering on bound electrons
(Doppler broadening, the binding energy, and the atomic relaxation of the Compton vacancy, which OpenMC also models);
binding alone would lower OpenMC's flux, the relaxation x-rays raise it by well under 0.1 % (estimated), so neither
explains the sign and size with certainty. It is far inside the study's 3 % and the 5 % against NUREG/CR-5740, and it
is stated here as a known difference.

### R7. The study with WSL hidden (SOLVERSTUDIO_NO_WSL=1, 2026-12-11)

**bench_systems radiation part (G1, G2; the same checks run alone), 400,000 photons, SolverStudio MC + Geant4 (pack):**

| Case | Output | SolverStudio MC | Geant4 | Reference | Spread / tol |
|---|---|---|---|---|---|
| G1 1 MeV, 5 cm iron (351 s) | uncollided | 0.094365 | 0.094995 | 0.094398 (NIST mu) | 0.66 % / 2.07 % |
| | photons > 10 keV out | 0.292233 | 0.294072 | - | 0.63 % / 3 % |
| | path in slab (cm) | 5.04398 | 5.02903 | - | 0.30 % / 3 % |
| | fluence behind (1/cm²) | 3.69234 | 3.70962 | - | 0.47 % / 3 % |
| G2 1 MeV, 20 cm water (433 s) | uncollided | 0.24360 | 0.24325 | 0.243071 (NIST mu) | 0.14 % / 2 % |
| | photons > 10 keV out | 0.635208 | 0.633837 | - | 0.22 % / 3 % |
| | path in slab (cm) | 32.2466 | 32.2658 | - | 0.06 % / 3 % |
| | fluence behind (1/cm²) | 0.587788 | 0.586371 | - | 0.24 % / 3 % |

Both VERIFIED, every code within 3 % of the exact uncollided transmission: PASS. (For comparison, the WSL pair OpenMC +
Geant4 gave G1 totals 0.2931 / 0.2928 - README status table.)

**`tests/bench_radiation_b9.py l1 l3 p1 p2 p3` (WSL hidden): ALL PASS, 2040 s.** Geant4's numbers are the WSL run's of
B9-7 to the last printed digit (same seeds), the second code is SolverStudio MC:

| Case | Check | SolverStudio MC | Geant4 | Reference |
|---|---|---|---|---|
| L1 1 MeV, 2 cm Fe + 1 cm Pb + 5 cm water, 400,000 (317 s) | uncollided vs ENDF exp(-Σμt) = 0.122564 | 0.122570 ± 0.000519 (+0.005 %) | 0.122980 ± 0.000519 (+0.34 %) | 3σ + 0.1 % |
| | vs NIST 0.121996 | +0.47 % | +0.81 % | 3 % |
| | totals / path / behind | 0.278722 / 5.22109 / 1.83361 | 0.279025 / 5.22214 / 1.83968 | VERIFIED (spreads 0.11 / 0.02 / 0.33 %) |
| L3 2 MeV, 5 cm Pb, 300,000 (277 s) | totals (with annihilation photons) | 0.16316 | 0.16223 | -0.57 %, σ 0.61 % (3σ + 0.5 %) |
| | uncollided vs NIST 0.073248 | 0.073817 (+0.78 %) | 0.073347 (+0.13 %) | 3 % + 3σ; VERIFIED |
| P1 water point source, 10^6 | uncollided at 1 / 2 / 4 mfp vs exact | -0.04 / -0.38 / -0.05 % | -0.07 / -0.28 / -0.43 % | 3σ + 0.5 % |
| | exposure buildup 1 / 2 / 4 / 7 / 10 mfp | 2.085 / 3.639 / 7.724 / 15.85 / 27.15 | 2.084 / 3.636 / 7.746 / 16.20 / 24.99 | NUREG 2.08 / 3.62 / 7.68 / 15.8 / 26.1; VERIFIED at 4 mfp |
| P2 iron point source, 10^6 | uncollided at 1 / 2 / 4 mfp | -0.07 / -0.38 / -0.01 % | -0.04 / +0.10 / +1.37 % | |
| | exposure buildup | 1.854 / 2.854 / 5.302 / 9.998 / 15.63 | 1.853 / 2.861 / 5.362 / 10.17 / 16.66 | NUREG 1.85 / 2.85 / 5.30 / 10.0 / 15.8; VERIFIED |
| P3 lead point source, 10^6 (234 s) | uncollided at 1 / 2 / 4 mfp | -0.07 / -0.42 / -0.38 % | +0.28 / +0.50 / +0.09 % | |
| | exposure buildup | 1.368 / 1.660 / 2.166 / 2.795 / 3.681 | 1.371 / 1.671 / 2.198 / 2.805 / 3.728 | NUREG 1.38 / 1.68 / 2.19 / 2.89 / 3.51; VERIFIED (flux spread 1.74 % of 3 %) |

**`tests/bench_radiation_b9.py n1 n2 n3 n4 l2` (WSL hidden): ALL PASS, 2151 s.** OpenMC's own checks (N1a-N4a, L2a)
are skipped and said so ("OpenMC exists for Linux only and WSL is not available"); every exact answer is read natively
(ENDF/B-VIII.0 by endf_data.py, G4NDL by xs_native.py with the pack's Geant4 - identical to the WSL reading):

| Case | Geant4 uncollided, 10^6 histories (stopped at the first collision) | exact, G4NDL | exact, ENDF/B-VIII.0 (library difference) | the study (Geant4 alone, 50,000) |
|---|---|---|---|---|
| N1 20 cm water | 0.138077 ± 0.000345 (-0.18 %, 184 s) | 0.138331 | 0.138367 (0.026 %): -0.21 % | 'not cross-checked', total > 1 eV 0.4416 |
| N2 20 cm polyethylene | 0.116780 ± 0.000321 (-0.03 %, 195 s) | 0.116816 | 0.116863 (0.040 %): -0.07 % | 'not cross-checked', 0.4072 |
| N3 10 cm iron | 0.110781 ± 0.000314 (-0.43 %, 449 s) | 0.111260 | 0.112323 (0.946 %): -1.37 % | 'not cross-checked', 0.65126 |
| N4 10 cm lead | 0.172499 ± 0.000378 (-0.02 %, 424 s) | 0.172535 | 0.171610 (0.539 %): +0.52 % | 'not cross-checked', 0.92548 |
| L2 10 cm PE + 5 cm Fe + 5 cm Pb | 0.047601 ± 0.000213 (+0.52 %, 317 s) | 0.047354 | 0.047462 | 'not cross-checked' |

All PASS (3σ + 0.1 % against the code's own library; within the library difference against ENDF/B-VIII.0); the
Geant4 values equal the WSL ones of B9-7 to the last digit, and each neutron study is honestly 'not cross-checked'
without WSL, with the plain note that OpenMC needs WSL (single_ok: status 'single' and the note).

**GUI, actual views (`tests/gui_smoke_radiation_actual.py`, WSL hidden), ALL PASS (108 s):** R1 VERIFIED on
SolverStudio MC + Geant4, the banner names the pair (path 5.0558 / 5.0276 cm, behind 3.684 / 3.731 /cm²); R2 the
slow-motion tracks are SolverStudio MC's own histories (150 source photons, 150 -> 588 -> 836 pieces, caption
"Computed by SolverStudio MC"); R3 Geant4's map agrees cell by cell, median difference 0.71 σ (noise alone 0.67 σ), the
beam between source and slab within 0.27 % of the exact fluence for both codes, half-value ticks at 14.68 / 29.37 /
44.05 mm; R4 graph with both codes and the exact beam; R5 camera re-fit; R6 glTF export.

**GUI, B9 panels and runs (`tests/gui_smoke_radiation_b9.py`, WSL hidden), every check PASS:** B1-B3 panels and
refusals as before; B4 neutrons through 10 cm polyethylene + 5 cm iron + 5 cm lead, 20,000 neutrons (117 s): Geant4
alone, banner "NOT CROSS-CHECKED: only one solver gave a result." with "Neutrons: OpenMC, the second neutron code, runs
only under WSL ...", reference exp(-Σ Σ_i t_i) = 0.047462 (ENDF/B-VIII.0, read natively), tracks caption "Computed by
Geant4", every view, graph and export; B5 gamma rays through 3 cm iron + 1 cm lead (57 s) VERIFIED on SolverStudio MC +
Geant4, halving ticks at 14.68 / 29.37 / 38.23 mm; B6 1 MeV point source in lead at 2 mfp (33 s) VERIFIED, references
exact uncollided 0.00160306 /cm² and NUREG/CR-5740 1.68, view "Flux around the source - computed (SolverStudio MC)";
B7 reset; no warnings, no crashes.

**The WSL path still works** (SOLVERSTUDIO_NO_NATIVE=1, i.e. the Windows solver pack ignored): 1 MeV / 5 cm iron,
20,000 photons - OpenMC + Geant4 (WSL) VERIFIED (70 s); 14.1 MeV neutrons / 10 cm iron, 2,000 neutrons - OpenMC +
Geant4 (WSL) VERIFIED (88 s); the exact answers then come from xs_lib.py in WSL as before.


## 11. Granular (DEM)

(written by the 11. granular work of C1, merged from research_no_wsl_dem.md)

Without WSL the Granular study runs on **LAMMPS** (official Windows build) and **Kratos DEMApplication** (pip wheel in
the Windows solver pack). They replace LIGGGHTS and Yade slot by slot (modules/dem/run_dem.engines()). Every version,
URL and constant the code relies on, with the page it was read from (read 2026-12-11).

### 1. LAMMPS, official Windows build (engine 1)

* Download folder <https://download.lammps.org/packages/windows/> - listing (2026-12-11):
  `LAMMPS-Win10-x64-stable.exe` and `2026-09-30_update1/LAMMPS-Win10-x64-30Sep2026_update1.exe` (also `...-latest.exe`
  = 13Nov2026). Used: the stable serial build
  <https://download.lammps.org/packages/windows/2026-09-30_update1/LAMMPS-Win10-x64-30Sep2026_update1.exe>
  (240,593,939 bytes).
* Checksum, <https://download.lammps.org/packages/windows/2026-09-30_update1/SHA256SUMS>:
  "730cb1abe8b397572ef0e3dc3cc3514523ad1aa34f8d858d20998a8bf0897c2b  LAMMPS-Win10-x64-30Sep2026_update1.exe" - the
  downloaded file has exactly this SHA-256.
* <https://www.lammps.org/download/windows/>: "pre-compiled Windows installers built with the MinGW64 cross-compiler
  toolchain on Fedora Linux using the standard LAMMPS sources. The LAMMPS binaries contain most optional packages
  included in the source distribution. Currently not included are: ADIOS (requires an external library) H5MD ... INTEL
  ... FENIX ... KIM ... MBX ... ML-PACE ..." (GRANULAR and GRANSURF are not on that list); "All packages are 64-bit, are
  expected to support only Windows 10 and later, and install at user level."; "packages labeled latest or stable always
  contain the most recent feature or stable release, respectively."; "The serial (non-MPI) executable additionally does
  not contain the LATBOLTZ package".
* No administrator rights: the installer's embedded manifest reads
  `requestedExecutionLevel level="asInvoker" uiAccess="false"` (read from the .exe). It was not run at all: it is an
  NSIS archive ("Type = Nsis", 7-Zip 24.09), and only `bin\*`, `LICENSE.txt` and `README.txt` were unpacked with
  `7z x` into `<pack>\lammps` (the installer deleted afterwards; `ffmpeg.exe` deleted - not needed).
* `lmp.exe -h` of that build: "Large-scale Atomic/Molecular Massively Parallel Simulator - 30 Sep 2026 - Update 1",
  "Git info (stable / stable_30Sep2026_update1)", "Compiler: MinGW-w64 64bit 13.0 / GNU C++ 16.2.1 20260819 (Fedora
  MinGW 16.2.1-1.fc44) with OpenMP 5.2", "MPI v1.0: LAMMPS MPI STUBS for LAMMPS version 30 Sep 2026" (no MPI: one
  process), "Installed packages:" includes "GRANSURF" and "GRANULAR"; styles listed include `granular` (pair) and
  `surface/global`, `surface/local`, `wall/gran`, `wall/gran/region` (fix).

#### Contact law used (modules/dem/run_dem.py `LAMMPS`)
`pair_style granular`, `pair_coeff * * hertz/material E e nu tangential mindlin NULL 1.0 mu damping coeff_restitution`
and the same for the walls with the wall's e and mu.

* <https://docs.lammps.org/granular_normal_models.html>: "For the hertz/material model, the normal force is given by:
  F_ne,Hertz/material = 4/3 E_eff R_eff^1/2 delta_ij^3/2 n. Here, E_eff = E = ((1-nu_i^2)/E_i + (1-nu_j^2)/E_j)^-1 is
  the effective Young's modulus"; "R_eff = R_i R_j/(R_i+R_j) is the effective radius for particles i and j, or set to
  the radius of the particle in a wall-particle contact." Example syntax there: "pair_coeff * * hertz/material 1.0e8
  50.0 0.3 tangential mindlin NULL 1.0 0.4 damping viscoelastic" ("Parameters: E, eta_n0 (or e), nu").
* <https://docs.lammps.org/granular_damping_models.html> (coeff_restitution): "For any other normal model, e.g. the
  hertz and hertz/material models, the damping coefficient is: eta_n = -2 sqrt(5/6) log(e) / sqrt(pi^2 + (log(e))^2)
  sqrt(3/2 k_nd m_eff)", with "k_nd = 4/3Ea for a Hertz contact model based on material parameters with a being the
  contact radius of sqrt(delta R)"; "it accurately reproduces the specified coefficient of restitution for both
  monodisperse and polydisperse particle pairs." (3/2 k_nd = 2 E_eff sqrt(R delta), so this is the same damping as
  LIGGGHTS' hertz model.)
* <https://docs.lammps.org/granular_tangential_models.html>: "F_t = min(mu_t F_n0, ||F_te + F_t,damp||) t"; "eta_t =
  x_gamma,t eta_n"; for mindlin "F_t = min(mu_t F_n0, ||-k_t a xi + F_t,damp||) t ... To match the Mindlin solution,
  one should set k_t = 8G_eff, where G_eff is the effective shear modulus given by: G_eff = ((2-nu_i)/G_i +
  (2-nu_j)/G_j)^-1 ... This can also be achieved by specifying NULL for k_t"; "Several works in the literature use
  x_gamma,t = 1 (Marshall, Tsuji et al, Silbert et al)" (x_gamma,t = 1 is used here).
* <https://docs.lammps.org/pair_granular.html>: "If the rolling keyword is not specified, the model defaults to none";
  "Default: For the pair_coeff settings: damping viscoelastic, rolling none, twisting none" (damping is set explicitly
  here); "This pair style requires that atoms store per-particle radius, torque, and angular velocity (omega) as defined
  by the atom_style sphere. This pair style requires you to use the comm_modify vel yes command so that velocities are
  stored by ghost atoms."

#### Walls (fix surface/global, GRANSURF)
<https://docs.lammps.org/fix_surface_global.html>:
* "Added in version 4Jul2026." Syntax: "fix ID group-ID surface/global input args input args ... model args model args
  ... keyword value ..."; "stl args = stype smol stlfile"; "model args = ptype stype fstyle fstyle-args"; "fstyle =
  hooke or hooke/history or hertz/history or granular"; "granular args = same syntax for args as pair_coeff command of
  pair_style granular".
* "flat value = maxangle ... maximum angle (degrees) between a pair of connected triangles/lines for a flat connection";
  default "flat = one degree" - two coplanar floor triangles act as one surface (a ball on their shared diagonal is not
  damped twice, the Yade fault noted in README).
* "This fix is part of the GRANSURF package. It is only enabled if LAMMPS was built with that package."
* "The equation for the force between a triangle/line and a particle touching it is the same as the corresponding
  equation on the pair_style gran/* and pair_style granular doc pages, in the limit of one of the two particles going to
  infinite radius and mass (flat surface). Specifically, delta = radius - r = overlap of particle with triangle/line,
  m_eff = mass of particle, and the effective radius of contact = RiRj/Ri+Rj is set to the radius of the particle."

### 2. Kratos DEMApplication 10.4.4 (engine 2)

* PyPI wheels (installed in the Windows solver pack env, Python 3.13): `kratosdemapplication-10.4.4-cp313-cp313-win_amd64.whl`,
  "Requires-Dist: kratosmultiphysics==10.4.4" (<https://pypi.org/project/KratosDEMApplication/10.4.4/>);
  `kratosmultiphysics-10.4.4-cp313-cp313-win_amd64.whl`. Kernel banner: "Multi-Physics 10.4."4"--0-Release-x86_64,
  Compiled for Windows and Python3.13 with MSVC-1929".
* Contact law DEM_D_Hertz_viscous_Coulomb,
  <https://raw.githubusercontent.com/KratosMultiphysics/Kratos/v10.4.4/applications/DEMApplication/custom_constitutive/DEM_D_Hertz_viscous_Coulomb_CL.cpp>:
  "mKn = 2.0 * equiv_young * sqrt_equiv_radius_and_indentation;", "mKt = 4.0 * equiv_shear * mKn / equiv_young;",
  "return 0.666666666666666666667 * mKn * indentation;" (= 4/3 E* sqrt(R*) d^1.5),
  "equiv_young = my_young * other_young / (other_young * (1.0 - my_poisson * my_poisson) + my_young * (1.0 -
  other_poisson * other_poisson))", "equiv_shear = 1.0 / ((2.0 - my_poisson)/my_shear_modulus + (2.0 -
  other_poisson)/other_shear_modulus)", "equiv_visco_damp_coeff_normal = 2.0 * damping_gamma * sqrt(equiv_mass *
  mKn);", "MaximumAdmisibleShearForce = normal_contact_force * equiv_friction;"; walls (FEM): "const double
  effective_radius = my_radius - ini_delta;" and the wall's own YOUNG_MODULUS / POISSON_RATIO.
* Damping from the restitution, `KratosMultiphysics/DEMApplication/sphere_strategy.py` of the installed 10.4.4 wheel:
  "elif (type_of_law == 'Hertz'): gamma = self.GammaForHertzThornton(coefficient_of_restitution)"; GammaForHertzThornton:
  "alpha = e*(h1+e*(h2+...))" with h1 = -6.918798 ... h10 = -1489.915, "return math.sqrt(1.0/(1.0 - (1.0+e)*(1.0+e) *
  math.exp(alpha)) - 1.0)", and "if e > 0.999: return 0.0" (elastic).
* Friction: "equiv_friction = equiv_tg_of_dynamic_fri_ang + (equiv_tg_of_static_fri_ang - equiv_tg_of_dynamic_fri_ang)
  * exp(-equiv_friction_decay_coefficient * ShearRelVel)" - static = dynamic = the study's mu, so a plain Coulomb limit.
* Input layout (materials, relations per material pair, particles and rigid faces made in code) follows Kratos' own
  test <https://raw.githubusercontent.com/KratosMultiphysics/Kratos/v10.4.4/applications/DEMApplication/tests/test_DEM_3D_restitution.py>
  ("translational_scheme.SetTranslationalIntegrationSchemeInProperties(properties, True)", "condition_name =
  "RigidFace3D3N"") and its materials file
  <https://raw.githubusercontent.com/KratosMultiphysics/Kratos/v10.4.4/applications/DEMApplication/tests/DEM3D_restitution_tests_files/MaterialsDEM2.json>
  ("COEFFICIENT_OF_RESTITUTION", "STATIC_FRICTION", "DYNAMIC_FRICTION", "DEM_DISCONTINUUM_CONSTITUTIVE_LAW_NAME":
  "DEM_D_Hertz_viscous_Coulomb", "material_assignation_table": [["SpheresPart", "mat1"], ["RigidFacePart","mat2"]]).
  Without the schemes in the properties CreateSphericParticle crashes (access violation) - found 2026-12-11.

### 3. Results with WSL hidden (SOLVERSTUDIO_NO_WSL=1, 2026-12-11)

| Benchmark | LAMMPS 30Sep2026 | Kratos DEM 10.4.4 | Reference |
|---|---|---|---|
| D1 Hertz impact e = 1 (tests/bench_dem.py) | contact 1.01439 ms (-0.50 %), Fmax 2.36169 N (-0.00 %), exit 1.00000 / 0.00000 m/s | identical to all digits | Hertz 1.01949 ms, 2.36171 N; exits 1 / 0 |
| D1 e = 0.5 | exit 0.74997 / 0.25003 m/s | 0.74997 / 0.25003 | 0.75 / 0.25 |
| D2 ball on the floor, e 0.8 (bench_dem_wall.py) | apex 19.217 mm (+0.09 %) | 19.198 mm (-0.01 %) | e^2 h = 19.200 |
| D3 1000 beads settle | retained 1000, COM 14.641 mm, 0.01 mm/s, packing 0.577 [84 s] | 1000, 14.623 mm, 0.00 mm/s, 0.567 [860 s] | COM agree 0.12 % (5 %), packing 0.55-0.66 |
| W1 wall e 0.8, particle e 0.4 (bench_dem_wall_friction.py) | apex 19.217 mm | 19.198 mm | 19.200 |
| W1 info, wall e 0.5 | 7.434 mm (-0.9 %, e 0.4978) | 7.354 mm (-1.9 %, e 0.4951) | 7.500 (Yade was -4.9 %) |
| W2 rolls on 30 deg (wall mu 0.5) | a = 3.5036 m/s^2 | 3.5030 | 5/7 g sin 30 = 3.5036 |
| W3 slides (wall mu 0.05) | 4.4802 | 4.4802 | g (sin 30 - 0.05 cos 30) = 4.4802 |
| GUI (tests/gui_smoke_dem.py) 400 beads, 0.5 s | COM 5.8782 mm, 400 retained | 6.0346 mm, 400 | VERIFIED (2.6 % / 5 %) |
| D4 silo, 2500 beads, 2 s (`bench_dem_wall.py d4`) | 1115 out, 573.7 /s, half in 1.060 s [534 s] | 1144 out, 570.2 /s, half in 1.020 s [6349 s] | rates agree 0.6 % (10 %); Beverloo for the hole as meshed 638.0 /s: -10.1 / -10.6 % (25 %) |

D4, corrected 2026-12-25: the finding below had it the wrong way round. A 12 mm hole that reaches the engines as a
heptagon is a fault of the program, not a reason to change the reference. Round walls now get 36 sides (the hole: 0.5 %
less area). LAMMPS, three starts each: 586 beads/s with the old walls, 758 with the new ones, 766 with 72 sides. For the
drawn hole Beverloo's law gives 824, the newer law of Sharma et al. 791 (tests/bench_dem_wall.py D4). The bed of D4 is
shallower than both laws ask for; tests/bench_dem_ref.py R6 keeps to their conditions.

D4 finding (2026-12-11): the wall triangulation (run_dem.wall_mesh, few triangles on purpose) makes the 12 mm orifice a
heptagon of 98.51 mm^2 (area-equivalent diameter 11.199 mm), so the Beverloo reference of the simulated hole is 638.0 /s,
not the 823.6 /s of the nominal circle the benchmark used before - against which every engine reads far low (LAMMPS
-30.3 %, Kratos -30.8 %; the old WSL runs of 2026-12-05 re-read from their outputs: LIGGGHTS 651.3, Yade 629.4 /s =
+2.1 / -1.4 % of the meshed-hole value). The benchmark now uses the meshed hole (written in its docstring). The two
native engines agree with each other within 0.6 %, the two WSL engines within 3.4 %; between the pairs the rate differs
by ~12 % (LAMMPS with LIGGGHTS-like tangential damping x_gamma,t = 0.936 instead of 1: 553 /s, the same within the
run-to-run scatter of +-4 %). One difference in the laws (quoted above): LAMMPS and Kratos cap elastic + viscous tangential
force at mu Fn, LIGGGHTS caps only the elastic part (tangential_model_history.h:
<https://raw.githubusercontent.com/CFDEMproject/LIGGGHTS-PUBLIC/master/src/tangential_model_history.h> "const double
Ft_shear = kt * shrmag; ... if (Ft_shear > Ft_friction) {" with the damping "Ft1 -= (gammat*sidata.vtr1)" only in the
else branch).

The WSL pair on the same day (SOLVERSTUDIO_NO_NATIVE=1, tests/bench_dem.py): LIGGGHTS and Yade give exactly the numbers
above for LAMMPS and Kratos (contact time / force / exit velocities), i.e. the WSL path still works.

Speed (one core each): LAMMPS ~0.6 us per particle and step, Kratos ~6 us (D3: 84 s vs 860 s). Kratos' OpenMP threads
made it slower here (400 beads settling, 26,291 steps: 71 s on 1 thread, 78 s on 2; free fall 13 s on 1, 51 s on 4) and
LAMMPS' Windows build has no MPI, so both run on one core.

### 4. Independence
LAMMPS (Sandia; GRANULAR rewritten as the granular model framework, walls by GRANSURF) and Kratos (CIMNE; own DEM
strategy, own FEM-wall contact) share no code. Their damping laws differ (LAMMPS: the LIGGGHTS-type 2 sqrt(5/6) law,
Kratos: Thornton's fit), which is why only the exit velocities - not the contact time - are compared for a damped
impact (tests/bench_dem.py, as for LIGGGHTS and Yade before).
