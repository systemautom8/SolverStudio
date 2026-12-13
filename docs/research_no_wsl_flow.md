# No WSL: Flow on Windows-native OpenFOAM (close-out C1, flow track, 2026-12-11)

Every version, URL and constant the Windows-native flow path relies on, with the page or file it was read from.

## 1. The official Windows build of OpenFOAM v2412 (ESI / OpenCFD)

Source page: https://www.openfoam.com/download/install-binary-windows-mingw.php (read 2026-12-11)

* "The latest Windows MinGW download is available here: https://dl.openfoam.com/source/latest/OpenFOAM-windows-mingw.exe"
  (that link redirects to v2606; this app uses v2412, the version it already solves with in WSL - see below)
* "The installer can be run directly under user mode or by right-clicking over it and selecting "run as administrator"."
* "Running in administrator mode allows users to install MSMPI 10.0 which is required to run OpenFOAM binaries in
  parallel."
* "This version does not support compilation of OpenFOAM or dynamic code"
* "Applications are directly executable and accessible from a Windows terminal (cmd)" ... "preferably, via the MSYS2
  terminal (part of the OpenFOAM installation)" ... "a bat file "OpenFOAM-MS-DOS Prompt.bat" is provided to set the
  OpenFOAM working environment."
* "The package has been built in the OpenSUSE environment using the MinGW cross-compiler"

The v2412 file: directory listing https://dl.openfoam.com/source/v2412/ (read 2026-12-11):
`OpenFOAM-v2412-windows-mingw.exe   2025-01-19 11:25  Windows executable file`
URL used: https://dl.openfoam.com/source/v2412/OpenFOAM-v2412-windows-mingw.exe (HTTP 302 to
https://sourceforge.net/projects/openfoam/files/v2412/OpenFOAM-v2412-windows-mingw.exe, then a SourceForge mirror);
downloaded 2026-12-11, 328,718,568 bytes. Deleted after unpacking.

The installer's own manifest (checked in its bytes before anything was run): `requestedExecutionLevel
level="asInvoker" uiAccess="false"` - no administrator prompt. It is an NSIS installer ("Nullsoft", 7-Zip:
"SubType = NSIS-3 Unicode") holding README.txt, licenses\License.txt, the user guides, thirdParty\msmpisetup.exe,
setEnvVariables-v2412.bat, OpenFOAM-MS-DOSPrompt.bat, OpenFOAM-MSYS2.bat and msys64.7z (319,389,692 bytes; 41,377
files, 1,579,901,717 bytes unpacked). The installer was NOT run: its files were taken out with 7-Zip
(`7z x <installer> msys64.7z`, then from msys64.7z only `msys64\home\ofuser\OpenFOAM\OpenFOAM-v2412\{platforms,etc,bin,
COPYING,README.md,doc}`), so no installer logic, no registry entries, no shortcuts and no MS-MPI set-up. The MSYS2
terminal itself (about 700 MB) is not needed: SolverStudio starts the programs directly.
Unpacked into the Windows solver pack: `<pack>\openfoam\OpenFOAM-v2412` (634 MB) plus the package's README.txt,
licenses\License.txt and setEnvVariables-v2412.bat.

README.txt of the package (verbatim):
* "The OpenFOAM-v2412 windows version has been cross-compiled in OpenSUSE environment using mingw cross-compiler ."
* "Note: The present MSYS2 terminal does not support the compilation of OpenFOAM or dymanic code compilation"
* "1.MSMPI can be installed while running the OpenFOAM windows installer in admin mode."
* "Please note , MPI installation   will require admin right MSMPI"

setEnvVariables-v2412.bat of the package (the environment SolverStudio reproduces, flowstudio/foam.native_env):
```
set TYPE=win64MingwDPInt32Opt
set WM_PROJECT=OpenFOAM
set WM_PROJECT_VERSION=v2412
set "WM_PROJECT_DIR=%HOME%\%WM_PROJECT%-%WM_PROJECT_VERSION%"
set FOAM_SIGFPE=1
set PATH=%WM_PROJECT_DIR%\platforms\%TYPE%\bin\;%WM_PROJECT_DIR%\platforms\%TYPE%\lib\mpi\;...;%PATH%
```
What the programs print (simpleFoam -help, 2026-12-11): "Using: OpenFOAM-v2412 (2412) - visit www.openfoam.com",
"Build: 34e226dfe3-20211220", "Arch:  LSB;label=32;scalar=64".

### Serial runs: the package's two Pstream libraries
`platforms\win64MingwDPInt32Opt\bin` holds `libPstream.dll` (222,720 bytes, byte-identical to `libPstream.dll-msmpi`:
the MS-MPI build, which needs msmpi.dll) and `libPstream.dll-dummy` (36,352 bytes, the serial stand-in). This PC has
no MS-MPI (no C:\Windows\System32\msmpi.dll, no mpiexec) and installing it needs an administrator, so the pack's
`libPstream.dll` is the package's own `libPstream.dll-dummy`: every OpenFOAM program then runs as one process. The
MS-MPI build stays in the folder as `libPstream.dll-msmpi`. (Windows loads DLLs from the program's own folder first, so
the choice cannot be made per run.)

## 2. Where v2412 differs from what FlowStudio writes for OpenFOAM 13 (meshing)
In WSL, OpenFOAM 13 meshes and v2412 solves; natively v2412 does both, so flowstudio/case.py also writes v2412's
meshing dictionaries into case/esi_case (`_esi_mesh`):
* feature edges: v2412's program is `surfaceFeatureExtract` with `system/surfaceFeatureExtractDict`, one entry per
  surface (`extractionMethod extractFromSurface; includedAngle ...; subsetFeatures {...}`) - from v2412's annotated
  dictionary `etc/caseDicts/annotated/surfaceFeatureExtractDict` (entries `surface1.stl { extractionMethod
  extractFromSurface; includedAngle 120; ... writeObj yes; }`). OpenFOAM 13: `surfaceFeatures` / surfaceFeaturesDict.
* surfaces: read from `constant/triSurface` (v2412) instead of `constant/geometry` (OpenFOAM 13).
* snappyHexMeshDict: geometry `type triSurfaceMesh;` and `type searchableBox;` (13: `triSurface`, `box`),
  `locationInMesh` (13: `insidePoint`), and the layer setting from v2412's `etc/caseDicts/mesh/generation/
  snappyHexMeshDict.cfg`: "minMedialAxisAngle        90;" (13: `minMedianAxisAngle`).
* mesh quality: v2412's `etc/caseDicts/meshQualityDict` ("maxNonOrtho 65; maxBoundarySkewness 20;
  maxInternalSkewness 4; maxConcave 80; minVol 1e-13; minTetQuality 1e-15; minArea -1; minTwist 0.02; minDeterminant
  0.001; minFaceWeight 0.05; minVolRatio 0.01; minTriangleTwist -1; minEdgeLength -1") against OpenFOAM 13's
  `caseDicts/mesh/generation/meshQualityDict` ("minVol -1e30; ... nSmoothScale 4; errorReduction 0.75"): the native
  dictionary includes v2412's set and sets `minVol -1e30; nSmoothScale 4; errorReduction 0.75;` as OpenFOAM 13 has
  them (without the last two snappyHexMesh stopped: "Entry 'errorReduction' not found in dictionary
  .../snappyHexMeshDict/meshQualityControls", 2026-12-11).
* refinement boxes (external flow): v2412's annotated snappyHexMeshDict (`etc/caseDicts/annotated/
  snappyHexMeshDict`): "- inside. 'levels' is only one entry and only the level is used. All cells inside the surface
  get refined up to the level." with the example "mode inside;  levels ((1.0 4));" - so a box is written
  `mode inside; levels ((1e15 <level>));` where OpenFOAM 13 has `mode inside; level <level>;` (v2412 stopped on the
  latter: "Entry 'levels' not found in dictionary ".../refinementRegions/wake"", 2026-12-11). The same file shows
  `type box;` as well as `type triSurfaceMesh;` for the geometry entries.
* blockMesh: `scale 1;` (v2412 warns "Found [v1012] 'convertToMeters' entry instead of 'scale'").
* spaces in folder names: v2412's `etc/controlDict`: "// Allow space character in fileName (use with caution)
  // Ignored (always 1) for Windows.  allowSpaceInFileName    0;" - on Windows a study folder such as
  "Documents\FlowStudio Projects\..." is allowed (checked with a run, section 5).
The solver dictionaries (fvSchemes, fvSolution, fields, transport/turbulence/thermophysical properties, function
objects) are the esi_case ones the WSL v2412 solve already used - unchanged, with one exception the Windows build
forces: scoped field names. Windows file names cannot contain ':', and this build joins a scope and a name with '_'
- the compressible solver stopped on the Mach 2 cone with "--> FOAM FATAL ERROR: (openfoam-2412) failed lookup of
thermo:psi (objectRegistry region0) available objects of type volScalarField: ... thermo_psi ..." (2026-12-11). The
gas cases name the compressibility in their boundary conditions (`psi thermo:psi;` in totalPressure,
totalTemperature and waveTransmissive), so the native runner renames `thermo:<name>` to `thermo_<name>` in its own
copy of the case (flowstudio/foam.Job._native_scoped_names; C++ scopes such as `compressible::alphatWallFunction` are
left alone). The case FlowStudio writes, and the WSL run, keep the Linux name.

## 3. Results conversion (foamToVTK of v2412)
`foamToVTK -help-full` (v2412, 2026-12-11): "-legacy  Write legacy format instead of xml", "-ascii  Write in ASCII
format instead of binary", "-poly-decomp  Decompose polyhedral cells into tets/pyramids".
* `-legacy` gives the layout flowstudio/results.py and pfield.py read: `VTK/<case>_<time>.vtk` and
  `VTK/<patch>/<patch>_<time>.vtk` (checked on a test case: "Boundary : "VTK/walls/walls_0.vtk"").
* `-ascii` is needed: this MinGW build's binary legacy VTK went through a text-mode stream (28 CR LF pairs in a 5 kB
  file) and VTK 9.7's legacy reader crashed on it (segmentation fault, 2026-12-11); the ASCII file reads correctly.
* `-poly-decomp` is not used: in this build it stops with an access violation (exit code 0xC0000005, 2026-12-11)
  whenever the volume mesh is written (XML or legacy, binary or ASCII; only `-no-internal` runs). Polyhedral cells
  then come out as VTK polyhedra (type 42; 533 of 49,551 cells on the pipe, 4,767 of 54,429 on the coupled tube).
  VTK reads and slices them, but its probe gave wrong values inside snappyHexMesh's non-convex polyhedra: sampling
  the coupled tube's wall pressure the way the two-way coupling does returned 718.1 Pa (the inlet value) at points
  near the outlet, where the pressure is 5-40 Pa, and the coupling diverged (wall displacement 0.46, 0.71, 2.3, 2.5,
  8.7 mm, 2026-12-11). So the native runner splits every polyhedron after the conversion (flowstudio/foam.
  split_polyhedra: each face fanned into triangles joined to the cell's centre - OpenFOAM's own tet decomposition;
  the cell's values copied to its tetrahedra), as OpenFOAM 13's foamToVTK does; the same sampling then gives a smooth
  profile (z = 2 ... 98 mm: 718.3, 697.5, ..., 39.0, 7.6 Pa, scatter around the circumference within a few Pa).
  OpenFOAM 13 split them into tetrahedra and pyramids (56,652 VTK cells for its mesh of the same pipe); FlowStudio
  counts cells from checkMesh in both cases.

## 4. OpenFOAM on conda-forge for Windows - none
https://api.anaconda.org/package/conda-forge/openfoam (2026-12-11): the only build is "linux-64: 2412" (no win-64).

## 5. Checks of the native path (2026-12-11, SOLVERSTUDIO_NO_WSL=1, OpenFOAM v2412 serial + SU2 8.6.0)
* Pipe (Hagen-Poiseuille) in a study folder whose path has spaces ("...\space test\Pipe flow_results"): identical
  result to the plain folder (dp/dz -0.5 %); the sphere in such a folder stopped on its settled goals through the
  stop file ("USER REQUESTED ABORT (timeIndex=77): stop and write data", path "...\native\esi/../stop").
* Stop button: cancel() during the solve killed the simpleFoam process the job had started (and nothing else);
  the run ended "Stopped by user".
* WSL fallback (SOLVERSTUDIO_NO_NATIVE=1): the pipe ran in WSL as before (OpenFOAM 13 mesh 49,413 cells, v2412 solve
  on 2 ranks): dp/dz -0.2 %.
* The case FlowStudio writes for OpenFOAM 13 and the v2412 solver files of esi_case are byte-identical to those of
  the previous case writer (pipe and sphere compared file by file); the native meshing files are additions.
The benchmark numbers are in docs/plan_closeout_2026-12-10.md (status row C1) and README "no WSL dependency".

## 6. What one process costs (measured; parallel runs need Microsoft MPI, which needs an administrator)
The solve step's own clock ("ExecutionTime" in log.solve) for the same studies, same solver version (v2412), same
settings: the Windows build as one process (runs of 2026-12-11, other jobs running on the PC at the same time) against
the WSL run with the number of processes FlowStudio chose there (logs of the full test pass of 2026-12-09 / -10 in the
main tree, tests/_out/flow_*/log.solve, "nProcs").

| Study | Cells (Windows / WSL mesh) | Windows, 1 process | WSL | Ratio |
|---|---|---|---|---|
| Pipe, laminar (verify_flow_pipe) | 49,551 / 49,413 | 19.7 s | 4.0 s on 2 | 4.9 |
| Sphere Re 100 (verify_flow_sphere) | 57,837 / 57,837 | 33.2 s | 3.3 s on 12 | 10.0 |
| Mach 2 ramp (verify_flow_wedge) | 89,131 / 87,951 | 1049 s | 122 s on 12 | 8.6 |
| Mach 2 cone (verify_flow_cone) | 114,384 / 114,426 | 2271 s | 223 s on 12 | 10.2 |
| Laval nozzle N1 / N2 (verify_flow_nozzle) | 60,806 / 60,184 | 1255 / 1834 s | 167 / 264 s on 10 | 7.5 / 6.9 |
| Viscous Mach 2 plate (verify_flow_plate) | 223,893 / 222,462 | 13,316 s (3.7 h) | 1253 s on 12 | 10.6 |

So a small incompressible study loses seconds, and the whole run is not slower in practice (the WSL run also copies
the case to the Linux disk, splits it for the processes and joins it again); a gas study or anything from about
100,000 cells takes 7 to 11 times as long. The GUI says so where the number of processes is chosen (Flow > Calculation
Control), in the Flow tab's banner and in Help > Solvers (flowstudio/foam.SERIAL_NOTE). With an administrator's
Microsoft MPI the package's own `libPstream.dll-msmpi` could be put back (section 1); that was not tried (no
administrator rights on this PC).
The test suite's time limits for the two longest gas cases were raised for this (tests/run_all.py: cone 1 h -> 2 h,
viscous plate 2 h -> 6 h) - time limits only; no benchmark tolerance was changed.

## 7. Reference value of the flow case in tests/bench_no_wsl.py (sphere, Re 100)
Drag coefficient of a sphere, Schiller & Naumann: C_D = 24 / Re (1 + 0.15 Re^0.687), = 1.0917 at Re = 100 (own
arithmetic: 100^0.687 = 23.659; 0.24 x 4.5488 = 1.0917).
* https://math.libretexts.org/Bookshelves/Differential_Equations/A_First_Course_in_Differential_Equations_for_Scientists_and_Engineers_(Herman)/03%3A_Numerical_Solutions/3.05%3A_Numerical_Applications/3.5.07%3A_The_Coefficient_of_Drag
  (read 2026-12-12): "Models that are useful for \(Re<10^{3}:\)" ...
  "\[C_{3}=\dfrac{24}{R e}\left(1+0.15 R e^{0.687}\right), \tag{Schiller-Naumann (1933)} \]"
* OpenFOAM's own source, https://cpp.openfoam.org/dev/SchillerNaumannDrag_8C_source.html (read 2026-12-12), file
  SchillerNaumannDrag.C: "neg(Re - 1000)*24*(1 + 0.15*pow(Re, 0.687))" "+ pos0(Re - 1000)*0.44*Re;" (this is C_D Re).
The same value is the reference of tests/verify_flow_sphere.py (5 %) and, as "1.085-1.09", of tests/bench_su2.py (2 %).

## 8. The pack builder's OpenFOAM step, run end to end (2026-12-12)
`packaging/build_windows_pack.py` `get_openfoam()` (download, 7-Zip unpack of the two archives, serial Pstream library)
was run into an empty scratch folder: 113 s; the folder it made is identical to the one in use on this PC
(`%LOCALAPPDATA%\SolverStudio\native\openfoam`): 987 files, 661,518,237 bytes in both, and the same SHA-256 for
simpleFoam.exe, snappyHexMesh.exe and libPstream.dll (= libPstream.dll-dummy). `simpleFoam -help` started from the new
copy through flowstudio/foam.native_run ("Using: OpenFOAM-v2412 (2412) - visit www.openfoam.com"). The scratch copy and
the installer were deleted. OpenFOAM is now part of the pack by default (`--no-openfoam` leaves it out).
