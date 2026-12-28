# Motion and system tools: Project Chrono, MBDyn, OpenModelica (research, source-checked)

**Overview**
- **Project Chrono 10.0.0** - take later (after 11.0.0) - optional download (BSD-3-Clause) - Windows: yes, conda-forge -
  539 MB download, 1,278 MB installed; the files a study needs are 41 MB
- **MBDyn 1.7.3 / develop** - do not take - separate program only (GPL version 2 only) - Windows: own build, no current
  binary - size NOT CONFIRMED (a third-party .exe of 2020 is 131 MB)
- **OpenModelica 1.28.0** - take later (after the change to the Rust compiler) - optional download, run as a separate
  program (AGPL-3.0) - Windows: yes, official - 1,563 MB installer, about 9.3 GB installed; small build without a C
  compiler: 148 MB download, 485 MB unpacked

Compiled 2026-12-25 for docs/PLAN_2026-12-24.md: item S3 (OpenModelica 1-D systems) and the open question about the
licence and the Windows files of MBDyn and OpenModelica. Project Chrono is on that plan's "Ready on Windows" list.

**Rules used in this file** (same as docs/research_closeout_structural.md)
- Every version, date, licence term, size, formula and reference value was read from the URL next to it, opened on
  2026-12-25. Sizes are the byte counts that the server or the package index states; 1 MB = 1,000,000 bytes.
- Text in "double quotes" is quoted as the source writes it.
- Values I computed myself are marked **(my calc)** with the formula or the method. They check the references; they are
  never the target unless the section says that the case is exact.
- What could not be confirmed from an opened source is marked **NOT CONFIRMED**.
- Nothing was installed, built or run. The contents of packages were read from their file lists. The own calculations
  are small SciPy scripts that use none of the three tools.
- Pass limits are fixed here, before any run, each with its reason.

---

## 1. What the program uses today (read in the code)

- **Multibody tab** (solverstudio/modules/systems/domains.py:333-405 and :1365, window
  solverstudio/gui/param_domains.py:740): one mechanism only, a point mass on a rod (length, release angle), with one
  output, the period. Engines: **Exudyn 1.14.6** (`mb_exudyn`, a mass point on a distance constraint) and **SciPy**
  (`mb_scipy`, the angle equation), both against the exact period 4 sqrt(L/g) K(sin^2(theta0/2)); tolerance 0.1 %. There
  are no parts from CAD, joints, springs, motors, contact or flexible bodies.
- **Particles** (solverstudio/modules/dem/): spheres in a container with STL walls. Engines: **LAMMPS** (LIGGGHTS when
  LAMMPS is missing) and **Kratos DEMApplication** (Yade when Kratos is missing); solver_table.py:125-129. Compared:
  particles retained 5 %, centre of mass height 5 %, particles discharged 10 %, time to discharge half 15 %, discharge
  rate 10 % (model.py:261-263).
- **1-D systems:** nothing. No Modelica, FMU or network code exists in solverstudio/.
- **Already there and useful:** gmsh gives volume, centre of mass and inertia matrix of each CAD solid
  (solverstudio/core/mesher.py:1100-1102), which is what a rigid mechanism study needs from CAD.

**The point that matters most:** the installed Exudyn can do far more than the pendulum. Its pages describe contact of
spheres and of triangle surfaces with friction
(https://exudyn.readthedocs.io/en/latest/docs/generated/cInterface/GeneralContact.html), modally reduced flexible bodies
"using the FFRF and the CMS" (https://exudyn.readthedocs.io/en/latest/docs/generated/items/ObjectFFRFreducedOrder.html)
and mesh import from "Abaqus, Ansys, gmsh, NGsolve or Matrix Market files"
(https://exudyn.readthedocs.io/en/latest/docs/manual/FEM.html). These pages describe the newest version (1.15.2,
https://pypi.org/pypi/exudyn/json). The installed 1.14.6 has the same classes by name (`GeneralContact`,
`ObjectContactSphereTriangle`, `ComputeHurtyCraigBamptonModes`, `ImportFromAbaqusInputFile`); its gmsh import is **NOT
CONFIRMED**. So the first step to real mechanisms needs no new tool: Exudyn, an own SciPy solver for rigid bodies with
joints, and the published references of section 2 (9). A new engine is needed only where an own solver is not realistic:
contact between CAD shapes and flexible bodies.

---

## 2. Project Chrono

### (1) Verdict: take later
Take it as the independent second engine for mechanisms with contact and flexible bodies as soon as **11.0.0 is released
and on conda-forge**. The present stable 10.0.0 has errors in exactly the parts we would use (damping, restitution,
loads on elements, 20-node bricks). They are corrected only in the 11.0.0 pre-releases; four of them I found in the
10.0.0 source myself, see (11). Without contact and with another integrator than the default one, 10.0.0 might do, but
there it would only repeat what Exudyn and an own SciPy solver give. Until 11.0.0 those two plus the published
references are the best alternative.

### (2) Version, dates, maintainers
- Stable: **10.0.0**. The change log says "Release 10.0.0 (2026-03-27)"
  (https://raw.githubusercontent.com/projectchrono/chrono/main/CHANGELOG.md); the GitHub release is dated 2026-04-07.
  Before that 9.0.1 (2024-07-03) and 9.0.0 (2024-05-20).
- Pre-release: **11.0.0-beta.3, 2026-12-22** (https://github.com/projectchrono/chrono/releases.atom): "Chrono 10.0.0
  remains the latest stable release", "The API may still change before the 11.0.0 release". A date for 11.0.0 is **NOT
  CONFIRMED**.
- Last commit on main: 2026-12-23 (https://github.com/projectchrono/chrono/commits/main.atom).
- "A community project led by the University of Wisconsin-Madison and University of Parma-Italy."
  (https://github.com/projectchrono/chrono)

### (3) Licence
- **BSD-3-Clause**, https://raw.githubusercontent.com/projectchrono/chrono/main/LICENSE: "Redistribution and use in
  source and binary forms, with or without modification, are permitted provided that the following conditions are met".
  It has no limit on commercial use and none on publishing benchmarks.
- Code of others inside the core library of 10.0.0 (folder
  https://github.com/projectchrono/chrono/tree/10.0.0/src/chrono_thirdparty and
  https://github.com/projectchrono/chrono/tree/10.0.0/src/chrono/collision): Bullet (zlib), GIMPACT (a choice of LGPL,
  BSD or zlib), HACD (BSD), HACDv2 (MIT / zlib type), Easy_BMP (BSD), stb and tinyobjloader (MIT), yaml-cpp, rapidjson,
  cxxopts and libstl (MIT), rapidxml (Boost or MIT), fast_matrix_market (BSD-2), Eigen (MPL-2.0,
  https://gitlab.com/libeigen/eigen/-/raw/master/COPYING.README). I found **no** METIS, SCOTCH, Triangle, TetGen or
  UMFPACK.
- The **conda-forge** build has no MKL, MUMPS, CUDA or MPI (its recipe switches those modules off,
  https://github.com/conda-forge/pychrono-feedstock). The **projectchrono channel** build depends on `mkl`,
  `cuda-runtime`, `libcublas`, `libcusparse`, `libnpp` and `openmpi`
  (https://api.anaconda.org/package/projectchrono/pychrono/files); do not ship that one.
- **What follows:** the licence allows the conda-forge build inside a GPL-3.0 program. By the house rule for specialist
  tools it is an **optional download**.

### (4) Windows
- **conda-forge** (win-64, https://api.anaconda.org/package/conda-forge/pychrono/files and
  https://api.anaconda.org/package/conda-forge/chrono/files), all of 2026-04-02:

  | File | Bytes | Python |
  |---|---|---|
  | pychrono-10.0.0-py312h9187723_0.conda | 4,458,195 | 3.12 |
  | chrono-10.0.0-py312hf4e254d_0.conda (needed by it) | 534,199,605 | 3.12 |
  | pychrono-10.0.0-py313hc68300a_0.conda | 4,451,350 | 3.13 |
  | chrono-10.0.0-py313h3db9a1b_0.conda (needed by it) | 534,191,449 | 3.13 |

  Builds for Python 3.10, 3.11 and 3.14 exist too. Address: https://conda.anaconda.org/conda-forge/win-64/ + file name.
  The program's Windows solver pack is a conda-forge environment with Python 3.13, so the package fits there. The
  recipe's only test is `import pychrono`: nobody checks results of this build.
- **projectchrono channel:** pychrono-10.0.0-py312h418371c_1198.conda, 530,317,195 bytes, 2026-10-13, and
  pychrono-11.0.0beta3-py312h418371c_0.conda, 526,752,185 bytes, 2026-12-22 (label "prerelease").
- **PyPI: never `pip install pychrono`.** It gives an unrelated timing library (https://pypi.org/pypi/pychrono/json).
  The only Project Chrono wheels there are the pre-release 10.0.0rc1 of 2026-11-10
  (pychrono-10.0.0rc1-cp312-cp312-win_amd64.whl, 35,538,773 bytes), and they have no `fea` module.
- **Processor / graphics card:** any x86-64 processor (the recipe sets `CH_USE_SIMD=OFF`; OpenMP is on). Only the
  modules for granular material and fluid need an NVIDIA card; conda-forge does not build them.

### (5) Size
- Download 538,657,800 bytes = 534,199,605 + 4,458,195 (my calc). Installed 1,277,691,865 bytes = 1,246,714,551 (chrono,
  3123 files) + 30,977,314 (pychrono), summed from the packages' own file lists (my calc).
- Nearly all of that is demonstration data. The code is Chrono_core.dll (9,285,632), ChronoModels_robot.dll (715,264)
  and the Python part (30,977,314): **40,978,210 bytes** (my calc). A pack that leaves the data out is possible; that
  Chrono starts without its data folder is **NOT CONFIRMED**. The Microsoft run-time libraries are in the pack already;
  Eigen is needed only for building.

### (6) Running without a window
- **Interface:** Python. The own script builds a `ChSystemNSC` or `ChSystemSMC` and calls `DoStepDynamics(step)` in its
  own loop (example
  https://raw.githubusercontent.com/projectchrono/chrono/10.0.0/src/demos/python/core/demo_CH_buildsystem.py). There is
  no input file. Progress, stopping, result files and exit codes are therefore ours: one process per run, progress from
  the simulated time, stop between steps.
- **Meshes** (https://raw.githubusercontent.com/projectchrono/chrono/10.0.0/src/chrono/fea/ChMeshFileLoader.h):
  `FromTetGenFile` (.node / .ele) and `FromAbaqusFile` (.inp, tetrahedra), plus two shell readers. No gmsh, MED, CGNS,
  Exodus or VTK. gmsh can write .inp, or the script creates nodes and elements directly.
- **Contact** (https://api.projectchrono.org/10.0.0/collisions.html). Two ways:
  - NSC, hard contact: "specific VI solvers are required; only the more recent ChSolverADMM can handle non-smooth
    contacts and finite elements together".
  - SMC, penalty contact: "the contact stiffness is an artificial term, usually empirically related to the material
    stiffness; shorter timsteps are required".
  - Shapes: "handling of concave shapes falls back on a decomposition of the geometry in a union of convex shapes". A
    CAD part with a bore is therefore an approximation, and the outward envelope rounds edges.
- **Flexible bodies** (https://api.projectchrono.org/10.0.0/manual_fea.html): "Large displacements are supported for the
  majority of the finite elements." The source folder
  (https://github.com/projectchrono/chrono/tree/10.0.0/src/chrono/fea) has beams (Euler, tapered Timoshenko, IGA, ANCF),
  cables, shells (BST, Reissner, ANCF) and solids (tetrahedra with 4 and 10 nodes, bricks with 8 and 20 nodes,
  corotational). Reduced (Craig-Bampton) bodies, `ChFfrfBody` / `ChFfrfReduction`, are new in the development branch,
  that is in 11.0.0 (CHANGELOG, "Unreleased (development branch)").
- **Time integration** (https://api.projectchrono.org/10.0.0/simulation_system.html): the default
  EULER_IMPLICIT_LINEARIZED has "First order accuracy"; HHT has "Second order accuracy, with adjustable numerical
  damping" but "Currently can't be used for systems that handle contacts in a DVI approach; i.e., for hard contacts".

### (7) What it would add here
- **A real new study:** mechanisms made of CAD parts. For rigid parts with joints, Chrono would be the third solver
  beside Exudyn and an own SciPy code (still to be written). For **contact and flexible parts** it would be the
  independent second solver beside Exudyn. The installed finite-element programs (OpenRadioss, Kratos, CalculiX) can
  also turn bodies far and let them touch, but the mesh sets their time step, so they suit short impacts, not seconds of
  a mechanism's motion (my judgement, not tested).
- **Particles: adds little.** LAMMPS and Kratos already give two solvers. Chrono's DEM module handles "spherical
  elements" only and "you must have CUDA installed" and "an NVIDIA GPU"
  (https://api.projectchrono.org/10.0.0/module_dem_installation.html). Particles that are not spheres would be possible
  with the core contact code; a second solver for them is **NOT CONFIRMED**.

### (8) Second solver or exact solution for every output

| Output | Solver 1 | Solver 2 | Reference |
|---|---|---|---|
| Position, angle, speed over time (rigid) | Exudyn | own SciPy; later Chrono | B1, B2 |
| Joint force, spring force, motor torque | Exudyn | own SciPy; later Chrono | Newton-Euler sum on each part, from the motion |
| Energy balance | each solver for itself | - | must stay constant apart from the work put in |
| Bounce height, slip, rolling | Exudyn | Chrono (11 or later) | B4, exact |
| Bending and motion of a flexible part | Exudyn (reduced body) | Chrono (elements or reduced body) | B3 |
| Natural frequencies of a flexible part | Exudyn (reduced body) | CalculiX or Kratos | existing frequency study |

### (9) Benchmarks and pass limits, fixed now
The IFToMM library's terms (https://www.iftomm-multibody.org/benchmark/terms/): the contents "may be used freely for
research purposes, but remain the property of their respective owners". So: quote the numbers with the source, **do not
copy its result files** into the repository. The library is to be cited as Masoudi, Uchida, Vilela, Luaces, Cuadrado,
McPhee, ECCOMAS Multibody Dynamics 2013.

**B1 - Andrews' squeezer mechanism** (seven rigid links, closed loops, planar)
- Sources: https://www.iftomm-multibody.org/benchmark/problem/Andrews'_squeezer_mechanism/ (its PDF) and
  https://archimede.uniba.it/~testset/report/andrews.pdf (Mazzia and Magherini, Test Set for IVP Solvers 2.4, 2008).
- Fixed points in m: O (0, 0), A (-0.06934, -0.00227), B (-0.03635, 0.03273), C (0.01400, 0.07200).
- Links. The local origin is the first point in the name; the local x axis runs along the rod; in E-B-D the local y axis
  runs from E to B. Iz is about the centre of mass.

  | Link | Mass kg | Centre of mass m | Iz kg m^2 | Other points m |
  |---|---|---|---|---|
  | O-F | 0.04325 | (0.00092, 0) | 2.194e-6 | F (0.007, 0) |
  | E-F | 0.00365 | (0.0165, 0) | 4.410e-7 | F (0.028, 0) |
  | H-E | 0.00706 | (0.00579, 0) | 5.667e-7 | E (0.02, 0) |
  | G-E | 0.00706 | (0.00579, 0) | 5.667e-7 | E (0.02, 0) |
  | A-G | 0.07050 | (0.02308, 0.00916) | 1.169e-5 | G (0.04, 0) |
  | A-H | 0.05498 | (0.01228, -0.00449) | 1.912e-5 | H (0.04, 0) |
  | E-B-D | 0.02373 | (0.01043, 0.01626) | 5.255e-6 | B (0, 0.035), D (0.02, 0.017) |

- Loads: spring C-D with k = 4530 N/m and natural length 0.07785 m; constant torque 0.033 N m on O-F; no gravity; at
  rest at the start.
- Reference 1 (test set): start with crank angle beta = -0.0617138900142764 rad; at 0.03 s beta = 15.81077119629904 rad
  (computed there with tolerance 1e-14). Point E is then at (-0.03492162, -0.00224084) m and F at (-0.00696304,
  -0.00071839) m (my calc from the published angles; the loop closes at B to 1e-16 m).
- Reference 2 (IFToMM): start with beta = -0.0620 rad; at 0.05 s point F is at (-0.00515659, 0.00473387) m in one
  published solution and at (-0.00515677, 0.00473368) m in another.
- Check (my calc, own equations, index-1 form, SciPy DOP853): 1.4e-9 rad from reference 1 in the worst angle; point F
  never more than 7.9e-6 m from either solution of reference 2.
- **Limits:** beta at 0.03 s within 1e-4 relative, because four of the five solvers in the test set's table reach 4.4
  digits or more at tolerance 1e-7. Point F within 2e-5 m at every output time, because the two published solutions
  differ by up to 8.6e-6 m (my calc); twice that, rounded up. Energy balance within 1e-5 J: the benchmark authors' own
  limit ("below 10-5 J").

**B2 - Stiff flyball governor** (three-dimensional, spinning, stiff springs)
- Source: https://www.iftomm-multibody.org/benchmark/problem/Stiff_flyball_governor/ (its PDF and result file).
- Shaft and two rods 1 m x 0.01 m x 0.01 m, slider a cube of 0.1 m, all 3000 kg/m^3; "Two 5 kg point masses are placed
  on points C and D" (the rod ends). The rods hang on hinges 0.05 m left and right of the axis at the top of the shaft
  (z = 1 m). A spring-damper runs from the middle of each rod to the slider, 0.05 m from the axis: k = 8e5 N/m, natural
  length 0.5 m, c = 4e4 N s/m. The offsets of 0.05 m were read from the drawing; the springs then start without force,
  as they should.
- Gravity 9.81 m/s^2 downwards. Start: rods 30 degrees below the horizontal, slider at s = 0.5 m, no relative motion,
  shaft at 2 pi rad/s and free afterwards; 10 s.
- Reference: ADAMS, refined "until convergence was achieved", "verified with a custom code written in Fortran", 101
  values, for example s(1 s) = 0.50142, s(5 s) = 0.535563, s(10 s) = 0.619624 m.
- **Limit:** root mean square of the relative error of s over the 101 values at most 1e-5, the authors' own limit ("The
  maximum admissible error to consider the simulation correct is e = 10-5").
- Check (my calc, Lagrange equations with three coordinates, SciPy Radau): 1.24e-6, so the data are complete and the
  limit can be met. A first-order integrator will need very small steps; the limit stays.

**B3 - Flexible five-bar mechanism** (for the flexible step)
- Source: https://www.iftomm-multibody.org/benchmark/problem/Dynamics_of_a_flexible_five-bar_mechanism/ (PDF of July 20,
  2026) and the solution https://www.iftomm-multibody.org/benchmark/solution/155/.
- Points in m: A (0, 0), 1 (-1, -1), 2 (0.5, -2), 3 (2, -1), B (1, 0); A and B are on the ground. Rigid uniform bars:
  A-1 1 kg, 2-3 1.5 kg, 3-B 1 kg. Bar 1-2 is flexible: E = 2.0694e11 Pa, Poisson's ratio 0.288, 7829 kg/m^3, length 0.5
  sqrt(13) m, section 7.29e-3 m x 14.58e-3 m with the larger side along the joint axes; the end faces are rigid;
  Rayleigh damping alpha = 0, beta = 5e-5.
- Springs of 100 N/m from B to 1 (natural length sqrt(5) m) and from B to 2 (sqrt(17)/2 m); gravity 9.81 m/s^2
  downwards; from rest; 5 s.
- Mesh guidance: the reference uses elements of at most 2e-3 m, 50 modes, steps of 5e-5 s and two different
  formulations.
- **Limits:** the six of the authors, integrals over 5 s of the distance to the reference: bending of the bar's middle
  d12 2e-3, its speed 6e-3, its acceleration 1; position of point 2 2e-3, its speed 5e-3, its acceleration 1. A
  published run (step 2e-3 s) reaches 1.13e-4, 5.50e-3, 0.551, 2.66e-4, 3.02e-3 and 0.360, so they can be met but are
  not generous.
- Spot values read from the reference files: largest |d12| 0.0100883 m at 0.36 s; point 2 at (0.8869741, -2.304874) m at
  5 s.

**B4 - Sphere on a floor** (exact; for the contact step)
- Bounce: a frictionless sphere falls from h0 and rises again to h_k = (h0 - r) e^(2k) + r after bounce k. Formula and
  data h0 = 0.5 m, diameter 0.2 m, 2600 kg/m^3: https://mfix.netl.doe.gov/doc/vvuq-manual/main/html/dem/dem-02.html (eq.
  4.11). With g = 9.81 m/s^2 the first impact is at 0.28557 s. For e = 0.5: h1 = 0.2000 m, h2 = 0.1250 m; for e = 0.9:
  h1 = 0.4240 m, h2 = 0.36244 m (my calc).
- Slip to rolling: a sphere starts with speed u0 without spin on a rough floor. du/dt = -mu g, and slipping ends at t_s
  = 2 u0 / (7 mu g): https://mfix.netl.doe.gov/doc/vvuq-manual/main/html/dem/dem-04.html (eq. 4.14 to 4.16). With r =
  0.1 m, u0 = 1 m/s, mu = 0.2, g = 9.81: t_s = 0.145624 s, then 5 u0 / 7 = 0.714286 m/s and 7.14286 rad/s; slip distance
  12 u0^2 / (49 mu g) = 0.124821 m (my calc).
- **Limits,** with a step of 1e-4 s: heights within 1 %, because one step of error in the impact changes the speed by g
  dt / v = 0.035 % and the height by 0.07 % (my calc), which leaves room for the contact envelope. t_s within 1 % and
  the speeds within 0.1 %: the source states "less than 1%" and "less than 0.1%" for its own soft-contact code. The
  restitution error of 10.0.0 (ratio 0.39 instead of 0.5) makes the first rise 39 % too small (my calc: 1 -
  (0.39/0.5)^2) and would fail clearly.

**Not usable as a limit:** the IFToMM library's three-dimensional rigid slider-crank
(https://www.iftomm-multibody.org/benchmark/problem/Spatial_rigid_slider-crank_mechanism/). Two published solutions
disagree: crank angle at 5 s 51.507 rad and 54.114 rad.

### (10) Smallest useful first version
1. **Without Chrono:** "Mechanism from CAD parts", rigid. Inputs: the CAD solids with a density each (mass, centre and
   inertia from gmsh), one fixed part, joints picked on cylinder faces or planes (fixed, hinge, slider, ball), springs
   and dampers between points, one motor (speed or torque over time), gravity, duration. Outputs: path, speed and angle
   of chosen points, joint forces, motor torque, energy balance, an animation. Solvers: Exudyn and an own SciPy solver
   with joint equations. Gate: B1 and B2.
2. **With Chrono 11:** contact (B4), then flexible parts (B3).
- **Must be refused:** parts without volume or density; mechanisms that cannot move or fall apart; joint forces when the
  joints are redundant (then only the motion is unique); contact and flexible parts before step 2; times after which the
  two solvers separate because the motion is chaotic (show the time of separation, never a mean value).
- **Parts of the work:** a common model description, picking of joints, two solver back ends, comparison over time,
  tests B1 to B4, a Chrono start-up check (version at least 11, `fea` present, not the PyPI timing library).
- **Run time and memory of the tests:** Chrono was not run, so this is **NOT CONFIRMED**. Indications: my SciPy checks
  calculated for about 5 s (B1, 80 MB) and 11 s (B2); the published run of B3 took 2.64 s of processor time on an Intel
  i7-14700.

### (11) Risks, traps, NOT CONFIRMED
- **Errors in the stable 10.0.0 that are corrected only in the development branch** (CHANGELOG, "Unreleased (development
  branch)"). The beta's notes say "Expect simulation results to change, also for models that use the default settings."
  - The default integrator counted damping twice: "a damper acted as if its coefficient were doubled (a stiff
    `ChLinkTSDA` with damping ratio 0.1 decayed as with 0.2)".
  - Hard contact: "a sphere dropped with a coefficient of 0.5 rebounded with a ratio of 0.39 with a step of 1e-3";
    "bodies fell through compliant contacts".
  - Loads on elements with a fixed node: "every node after a fixed one received the force computed for the node before
    it, and the force computed for the last node was lost".
  - `ChElementHexaCorot_20` had "a wrong stiffness matrix"; the reaction at a rotation limit was "too large by a factor
    of 1/cos(θ/2)".
  - Python functions handed over inline were deleted too early "and the next call from Chrono crashed the program".
- **Seen in the 10.0.0 source itself** (my reading, folder
  https://github.com/projectchrono/chrono/tree/10.0.0/src/chrono):
  - timestepper/ChTimestepperImplicit.cpp:494-503, the default integrator: the damping matrix is in the system matrix,
    but its counterpart on the right-hand side is missing; main adds it (`LoadResidual_Rv`). For a linear damper one
    step then gives v_new = v_old (1 - h c/m) / (1 + h c/m), twice the damping (my calc).
  - physics/ChContactNSC.cpp:133 and :230: the test for a bounce uses the rebound speed; main uses the approach speed.
  - physics/ChLoad.cpp:143-149: the row counter advances only for nodes that are not fixed, so later nodes get wrong
    forces.
  - fea/ChElementTetraCorot_10.cpp:609: the mass part of the Rayleigh damping is multiplied by beta, not alpha.
- **Open in 10.0.0 and in main:**
  - https://github.com/projectchrono/chrono/issues/919 - the 10-node tetrahedron is wrong when mid-edge nodes are not at
    the middle of a straight edge, which is what gmsh makes on curved faces: "the summed volume is 2.9% below the
    cylinder's; with `Mesh.SecondOrderLinear = 1` it is consistent". Our meshes would need that switch.
  - https://github.com/projectchrono/chrono/issues/912 - `DoStaticNonlinear` "returns `true` even when the Newton
    iteration stops without converging": -26.018 mm with the default limit of 10 iterations, -24.633 mm when converged.
    Never use its return value as proof.
- **Settings:** collisions slower than the "Min. bounce speed" get no restitution; set it below the speeds of B4.
- **README.md:1022** says that the real module exists only on the projectchrono channel. That is out of date:
  conda-forge has had Windows builds since 2026-03-22. Not changed here.
- **NOT CONFIRMED:** the date of 11.0.0 and of its conda-forge build; that Chrono starts without its data folder; run
  time and memory.

---

## 3. MBDyn

### (1) Verdict: do not take
There is no current Windows binary, the last release is from 2017 and by a user's report no longer compiles, and the
licence (GPL version 2 only) keeps its code out of our GPL-3.0 program. What it does well - flexible multibody systems -
Exudyn offers already, and Chrono 11 will offer it with a ready Windows package. **Best alternative: Exudyn now, Chrono
11 as the second engine.**

### (2) Version, dates, maintainers
- Last release: **1.7.3, 2017-10-15** (https://www.mbdyn.org/Download.html), which also says "since the software became
  available through a public git repository, releases have become less and less frequent".
- Last commit on the branch develop: **2026-12-24** (https://public.gitlab.polimi.it/DAER/mbdyn), so work goes on,
  without releases or tags. The older address https://gitlab.polimi.it/Pub/mbdyn, still named on the installation page,
  ends on 2019-03-07.
- Maintainers: Politecnico di Milano (Pierangelo Masarati, Paolo Mantegazza, Marco Morandini) and Reinhard Resch
  (https://www.mbdyn.org/Team.html).

### (3) Licence
- **GNU GPL, version 2 only.** The source headers say "GNU General Public License as published by the Free Software
  Foundation (version 2 of the License)" without "or any later version" (for example
  https://public.gitlab.polimi.it/DAER/mbdyn/-/raw/develop/mbdyn/struct/planej.cc); COPYING is the text of version 2.
  The website writes "Version 2.1" and "GPL 2.1" in other places; the texts in the source code count.
- The download page adds: "Any static/dynamic object that comes with MBDyn must be considered part of the code and NOT a
  library" and "MBDyn may link third-party code that is licensed under stricter terms, whose license doesn't allow the
  distribution of binaries and sources". The parts of a binary (UMFPACK, KLU, Y12, METIS and others can be linked)
  depend on who built it.
- No limit on commercial use or on publishing benchmarks was found.
- **What follows:** section 2 b of version 2 wants a work that contains the code "to be licensed as a whole at no charge
  to all third parties under the terms of this License", that is under version 2. Our program is under version 3, so the
  two cannot become one program. **Separate program only:** the user installs it, and we would exchange files with it.

### (4) Windows
- "MBDyn is distributed as source code." For Windows the project recommends WSL; the Cygwin and MSYS way carries the
  words "warning: obsolete" (https://www.mbdyn.org/Installation.html). Its "unofficial (i.e. unsupported!) binaries" of
  1.7.3 (win32) are on a server whose name does not resolve any more (home.aero.polimi.it, asked at three name servers).
- Not on conda-forge (https://api.anaconda.org/package/conda-forge/mbdyn/files answers 404) and not in MSYS2; packages
  exist for FreeBSD, MacPorts and Spack (https://repology.org/project/mbdyn/versions).
- Somebody has built it for 64-bit Windows: `RenewNet_2.3.0.zip` (151,110,566 bytes, 2020-03-15,
  https://sourceforge.net/projects/rnfoundry/files/Release%202.3.0/) contains `x86_64-w64-mingw32/bin/mbdyn.exe`
  (130,543,062 bytes). Its MBDyn version is not stated.
- An own build needs make, gcc and g++ (MinGW-w64), autotools, libltdl, LAPACK, SuiteSparse and optionally netCDF. The
  FAQ says: "no one of the developers ever tried to build it using Windows-specific compilers, like Visual Studio" and
  "currently the MSYS/MinGW build does not support networking" (https://www.mbdyn.org/Documentation/FAQ.html). The
  project's automatic tests run on Linux only. No special processor or graphics card is needed.

### (5) Size
**NOT CONFIRMED** for a present build. The only number is the third-party .exe of 2020: 131 MB by itself.

### (6) Running without a window
"MBDyn is a command-line tool" (manual
https://github.com/mmorandi/MBDyn-manuals/raw/main/userfiles/documents/mbdyn-input.pdf, version of 2026-12-24): `mbdyn
-f input -o output`. The input is its own text format; no gmsh, MED, CGNS or Exodus mesh is read; flexible bodies come
as modes from NASTRAN or Code_Aster (appendix A). Results are text files with one row per step, or netCDF. Progress: one
line per step in the .out file. Exit code: success or failure. For contact the manual describes only "1D continuous
contact models", bearings and tyres; I found no contact between CAD bodies.

### (7) What it would add here
**Adds little:** a third solver for mechanisms, with good beams and controls, but without contact between parts.

### (8) Second solver or exact solution
The table of section 2 (8) would apply, with Exudyn as the partner.

### (9) Benchmarks
B1, B2 and B3 of section 2 with the same limits. All three are complete there. The project's own examples include the
Princeton beam and IFToMM problems (https://www.mbdyn.org/Documentation/Examples.html).

### (10) Smallest useful first version
None is proposed. If it is ever reconsidered: rigid mechanisms only, started inside WSL, text files in and out.

### (11) Risks, traps, NOT CONFIRMED
Issue list https://public.gitlab.polimi.it/DAER/mbdyn/-/issues:
- 431 (2025-11-18): "1.7.3 is very old and it fails to compile"; 436 (2026-03-21): SuiteSparse newer than 7.4.0 breaks
  the build; 443 (2026-06-05): the build fails with gcc 16.1. All three are missing from the list of open issues, so
  they are closed; which commit solved them was not read.
- 429 (closed): segmentation fault while reading a closed loop with three or more moving bodies, which is the most
  ordinary mechanism. The solution was not read.
- Open: 433 (many tests fail when floating-point traps are on), 371 (the distance joint "needs work"), 266 ("New
  integrators do not work with variable time steps").
- **NOT CONFIRMED:** whether today's develop branch builds with MinGW-w64; size and memory of such a build; contents of
  the lost win32 files.

---

## 4. OpenModelica

### (1) Verdict: take later
The licence fits and Windows is officially supported. But the official installer brings a whole compiler environment
(1.56 GB, about 9.3 GB installed), and the small build without it uses the new Rust compiler, "which is not yet used in
the official releases". The project plans the change for 2027-02-05 and version 2.0.0 for "summer 2027". Item S3 of the
plan does not have to wait: **start with an own SciPy network solver and the references O1 to O4**, and add OpenModelica
as the second solver when the small build is an official release. For circuits alone, ngspice (item S2) is the better
partner.

### (2) Version, dates, maintainers
- **1.28.0, 2026-12-24** (https://github.com/OpenModelica/OpenModelica/releases.atom): "With 1900 merged pull requests
  and over 600 closed issues, 1.28.0 is the largest release since OpenModelica moved to GitHub." Before: 1.27.2
  (2026-11-16), 1.27.1 (2026-09-08). The Windows download page still named 1.27.1 as the "latest official release" when
  it was read.
- Last commit: 2026-12-24. Maintainer: Open Source Modelica Consortium (OSMC), Linköping, Sweden.
- "The next release will most likely be OpenModelica 2.0.0, a major release planned for summer 2027. ... the compiler
  moves from MetaModelica to Rust." Issue https://github.com/OpenModelica/OpenModelica/issues/18480 names "2027-02-05
  (preliminary)" for the change in the source code.

### (3) Licence
- Text: https://raw.githubusercontent.com/OpenModelica/OpenModelica/v1.28.0/OSMC-License.txt. It is called **OSMC Public
  License (OSMC-PL) version 1.8**; the name "OSMF-PL" does not appear in it. "THIS PROGRAM IS PROVIDED UNDER THE TERMS
  OF AGPL VERSION 3 LICENSE OR THIS OSMC PUBLIC LICENSE (OSMC-PL) VERSION 1.8." It has "three modes/alternatives (AGPL,
  OSMC-Internal-EPL, OSMC-External-EPL)":
  - **AGPL mode:** "Any party (member or non-member of OSMC) may use and redistribute OpenModelica under GNU AGPL
    version 3." This is the mode for us.
  - **Internal-EPL and External-EPL:** only for paying members of the consortium. Not for us.
  - The former **GPL mode** belongs to version 1.2 of the licence (still at the tag v1.20.0) and was replaced on
    2023-02-01.
- Duty: "A recipient must clearly indicate its chosen usage mode of OSMC-PL, in accompanying documentation and in a text
  file OSMC-USAGE-MODE.txt, provided with the distribution." Neither package lists such a file, so a pack of ours that
  carries OpenModelica would have to add it (AGPL mode) and offer the source.
- **Run-time code** that goes into compiled models: "UNDER THE TERMS OF THE BSD NEW LICENSE OR THE AGPL VERSION 3
  LICENSE OR THE OSMC PUBLIC LICENSE (OSMC-PL) VERSION 1.8"
  (https://raw.githubusercontent.com/OpenModelica/OpenModelica/v1.28.0/OSMC-Runtime-License.txt).
- **Parts of others** (https://github.com/OpenModelica/OMCompiler-3rdParty): SuiteSparse without UMFPACK - "Removed the
  UMFPACK linear solver ..., because its license changed to GPL, which is not compatible with OSMC-PL"; SUNDIALS 7.8.0;
  METIS 5.1.0 (Apache-2.0); lis (BSD type); open62541 (MPL-2.0); MOO (LGPL-3.0, https://github.com/AMIT-HSBI/MOO) with
  Ipopt (EPL-2.0, https://github.com/coin-or/Ipopt/blob/stable/3.14/LICENSE) and MUMPS (CeCILL-C,
  https://mumps-solver.org/index.php?page=dwnld); libzmq, which comes with the LGPL text; ColPack (GitHub shows
  BSD-3-Clause; the text itself was not read).
  - The **big** package carries MOO, Ipopt and MUMPS (file list of 1.27.1: libmoo.dll, libipopt.a, libdmumps.a) and also
    MSYS2 compilers, Qt 6, OpenSceneGraph, gnuplot and OpenSSL. The EPL-2.0 allows the GPL only where the author adds a
    notice that names it as a "Secondary License" (its Exhibit A); for Ipopt that is **NOT CONFIRMED**.
  - The **small** build lists no file of MOO, Ipopt, MUMPS or open62541. That is a second reason to wait for it.
- No limit on commercial use or on publishing benchmarks was found.
- **What follows:** section 13 of the GPL-3.0 allows the combination: "you have permission to link or combine any
  covered work with a work licensed under version 3 of the GNU Affero General Public License into a single combined
  work" (https://raw.githubusercontent.com/spdx/license-list-data/main/text/GPL-3.0-only.txt). Simplest and cleanest:
  **optional download, started as a separate program**, fetched from the project's own server, so that we do not pass it
  on ourselves.
- The Modelica Standard Library is BSD-3-Clause
  (https://raw.githubusercontent.com/modelica/ModelicaStandardLibrary/master/LICENSE).

### (4) Windows

| What | File | Bytes | Date |
|---|---|---|---|
| Official installer | OpenModelica-v1.28.0-64bit.exe | 1,563,070,152 | 2026-12-24 |
| Small build, command line only | OpenModelica-CLI-v1.28.0-x86_64-windows.zip | 126,745,409 | 2026-12-25 |
| Modelica Standard Library 4.1.0 | ModelicaStandardLibrary_v4.1.0.zip | 21,107,530 | 2025-05-24 |

- Addresses: https://build.openmodelica.org/omc/builds/windows/releases/1.28/0/64bit/ ;
  https://build.openmodelica.org/omc/builds/windows/openmodelicaup/rust-1.28/ ;
  https://github.com/modelica/ModelicaStandardLibrary/releases/tag/v4.1.0
- The small build is the Rust compiler for the 1.28 branch. The download page
  (https://openmodelica.org/download/download-windows/) calls such builds "built with the new Rust version of the
  OpenModelica compiler, which is not yet used in the official releases" and says it "does not include a C compiler".
- The updater openmodelicaup (BSD-3-Clause, https://github.com/OpenModelica/openmodelicaup) installs "without the
  installer and without administrator rights".
- conda-forge has openmodelica for Linux and macOS only; the recipe skips Windows
  (https://raw.githubusercontent.com/conda-forge/openmodelica-feedstock/main/recipe/recipe.yaml). PyPI: OMPython 4.1.0
  (65,590 bytes, 2026-09-01) is only the connection to an installed OpenModelica (https://pypi.org/pypi/ompython/json).
- Needs a 64-bit x86 processor; no graphics card.

### (5) Size
- **Official:** the package of 1.27.1 unpacks to 9,283,571,299 bytes in 118,119 files, 6,977,279,667 of them the MSYS2
  compiler environment (summed from its published manifest, my calc). For 1.28.0 the installed size is **NOT
  CONFIRMED**.
- **Small:** 431,350,122 bytes in 1,676 files (manifest, my calc) plus the standard library, which that zip does not
  contain (53,597,075 bytes): **484,947,197 bytes**; download 147,852,939 bytes (my calc).

### (6) Running without a window
- Command line `omc script.mos`; the script calls `loadModel`, `loadFile`, `simulate(...)`
  (https://openmodelica.org/doc/OpenModelicaUsersGuide/1.28/scripting_api.html). Input: Modelica text. There are no
  meshes. Results: .mat (default), .csv, .plt or .arrow; .csv is enough for us.
- Progress: the simulation flag `-port` "specifies the port for simulation status"; the source sends lines with a number
  from 0 to 10000 and the phase
  (https://raw.githubusercontent.com/OpenModelica/OpenModelica/v1.28.0/OMCompiler/SimulationRuntime/c/simulation/simulation_runtime.cpp).
  Time limit: `-alarm` "Aborts after the given number of seconds". Stopping: end the process we started.
- Success must be read from the result record, whose messages contain "The simulation finished successfully.", and from
  `getErrorString()`. A script can set the exit code with `exit(...)`: "Forces omc to quit with the given exit status."
- **Which way of solving:** the default code generator writes C and needs a compiler. Without one the 1.28 small build
  has `--simCodeTarget=wasm-jit`, which "has only 1 dense linear solver, a Newton non-linear solver (numerical
  Jacobian), Euler, and dassl"
  (https://raw.githubusercontent.com/OpenModelica/OpenModelica/master/OMCompiler/Compiler/OpenModelica.rs/README.md, the
  README of the main branch). That should be enough for small networks (my judgement, not tested).
- **A third way without shipping OpenModelica:** compile fixed models once into FMUs and run them with FMPy (2-clause
  BSD, https://raw.githubusercontent.com/CATIA-Systems/FMPy/main/LICENSE.txt). The numbers can then be changed, the
  network cannot. Whether every part of such a file is covered by the run-time code's BSD choice is **NOT CONFIRMED**.

### (7) What it would add here
- **A new study type:** 1-D systems (plan item S3) - pipes and tanks, heat paths, spring-mass-damper chains, electrical
  networks, and mixtures of them. Nothing in the program does this today.
- For mechanisms it is a possible extra solver (Modelica.Mechanics.MultiBody) without contact. For circuits ngspice is
  the more direct second solver.

### (8) Second solver or exact solution for every output

| Output | Solver 1 | Solver 2 | Reference |
|---|---|---|---|
| Flows and pressures in a pipe network | own SciPy network | OpenModelica | O1 |
| Voltages and currents | own SciPy network | OpenModelica or ngspice | O2 |
| Temperatures, heat flows | own SciPy network | OpenModelica | O3, exact |
| Position and speed of masses | own SciPy network | OpenModelica | O4, exact |

ModelingToolkit.jl would be another second tool, because Julia is already in the solver pack for BattMo. It is MIT, but
the StateSelection.jl it needs is under "the GNU Affero General Public License v3.0 only" since 2025-12-01
(https://raw.githubusercontent.com/JuliaComputing/StateSelection.jl/main/README.md).

### (9) Benchmarks and pass limits, fixed now

**O1 - Pipe network with 13 nodes and 18 pipes** ("Water tube system")
- Sources: https://archimede.uniba.it/~testset/report/water.pdf and
  https://archimede.uniba.it/~testset/src/problems/water.f
- Pipes: 1-2, 2-3, 2-6, 3-4, 3-5, 4-5, 5-10, 6-5, 7-4, 7-8, 8-5, 8-10, 9-8, 11-9, 11-12, 12-7, 12-8, 13-11. Each 1000 m
  long, 1 m inside diameter, roughness 2e-4 m.
- Water: 1000 kg/m^3, kinematic viscosity 1.31e-6 m^2/s, g = 9.8 m/s^2.
- Pipe from i to j: (rho L / A) dq/dt = p_i - p_j - F with F = 32 mu L q / (A d^2) for Re <= 2300 and F = lambda rho L
  q^2 / (A^2 d) above, where 1/sqrt(lambda) = 1.74 - 2 log10(2 k/d + 18.7 / (Re sqrt(lambda))).
- Nodes: inflow = outflow, except the tanks at nodes 5 and 8, where (B / (rho g)) dp/dt = net inflow with B = 200 m^2.
- Boundary flows in m^3/s with h in hours: into node 1 (1 - cos(e^(-h) - 1)) / 200, into node 13 (1 - cos(e^(-h) - 1)) /
  80, out of node 10 h^2 (3 h^2 - 92 h + 720) / 1e6.
- Start: all flows 0, tank pressures 109800 Pa. End: 17 h.
- Reference at 17 h, flows in 1e-3 m^3/s in the order of the pipes above: 2.298488, 1.188985, 1.109504, 0.1589620,
  1.030023, 0.8710606, 3.243571, 1.109504, 0.7120986, 0.6414614, 0.9416979, 3.403429, 2.397639, 2.397639, 3.348581,
  1.353560, 1.995021, 5.746221. Tank pressures 111126.8591 Pa (node 5) and 111127.0046 Pa (node 8).
- **Limits:** every flow within 1e-3 relative, because the solvers in the report reach 3.1 to 3.5 correct digits at
  tolerance 1e-7; the rise of the tank pressures within 1e-3 of 1326.86 Pa.
- Check (my calc, own index-1 equations, fixed steps of 20 s): worst flow 1.8e-4 relative, tank pressures within 0.002
  Pa.
- Caution: the turbulent term has no factor 1/2 (Darcy's law has it) and no sign of the flow. It is a test of the
  solvers, not a model for real pipes; our own pipe component must use the usual law.

**O2 - Transistor amplifier** (electrical, eight nodes)
- Sources: https://archimede.uniba.it/~testset/report/transamp.pdf and
  https://archimede.uniba.it/~testset/src/problems/transamp.f
- Ub = 6 V, R0 = 1000 ohm, R1 to R9 = 9000 ohm, C1 to C5 = 1, 2, 3, 4, 5 microfarad, Ue(t) = 0.1 sin(200 pi t) V,
  transistor g(x) = 1e-6 (e^(x/0.026) - 1) A, a = 0.99.
- C1 (y1' - y2') = (Ue - y1)/R0; C1 (y1' - y2') = y2/R1 + (y2 - Ub)/R2 + (1 - a) g(y2 - y3); C2 y3' = g(y2 - y3) -
  y3/R3; C3 (y4' - y5') = (Ub - y4)/R4 - a g(y2 - y3); C3 (y4' - y5') = y5/R5 + (y5 - Ub)/R6 + (1 - a) g(y5 - y6); C4
  y6' = g(y5 - y6) - y6/R7; C5 (y7' - y8') = (Ub - y7)/R8 - a g(y5 - y6); C5 (y7' - y8') = y8/R9.
- Start (0, 3, 3, 6, 3, 3, 6, 0) V. Reference at 0.2 s in V: -0.005562145012262709, 3.006522471903042,
  2.849958788608128, 2.926422536206241, 2.704617865010554, 2.761837778393145, 4.770927631616772, 1.236995868091548.
- **Limit:** every voltage within 1e-4 relative; all solvers of the report reach at least 5.49 digits at tolerance 1e-7,
  so this leaves about 1.5 digits.
- Check (my calc, five capacitor voltages as unknowns, SciPy LSODA): every voltage within 2e-9 V.

**O3 - Two heat capacities and a conductor** (exact)
- C1 = 1000 J/K at 100 degC, C2 = 4000 J/K at 20 degC, G = 10 W/K, no losses. T1 - T2 = 80 e^(-t/tau) K with tau = C1 C2
  / (G (C1 + C2)) = 80 s; both go to 36 degC. At 80 s: T1 = 59.54428 degC, T2 = 30.11393 degC (my calc, exact solution
  of the two linear equations).
- **Limit:** 0.001 K at every output time. The default tolerance of `simulate` is 1e-6; on about 373 K that is 4e-4 K.

**O4 - Pendulum in x and y with a rigid rod** (exact; tests the treatment of the constraint)
- m = 1 kg, L = 1 m, released at 60 degrees, g = 9.81 m/s^2, written with x, y and x^2 + y^2 = L^2, not with the angle.
  Period 4 sqrt(L/g) K(sin^2(30 degrees)) = 2.152875 s (my calc).
- **Limit:** 0.1 %, the tolerance that the multibody study already uses for this value.

### (10) Smallest useful first version
- **Inputs:** a list of components with numbers and connections, for example mass, spring, damper; heat capacity,
  conductor, convection, heat source; resistor, capacitor, inductor, source; pipe, tank, pump. One kind of network per
  study at first.
- **Outputs:** curves over time at each node, end values, balance of mass, heat or charge.
- **Solvers:** the own SciPy network first, against O1 to O4. When OpenModelica is present: write the same network as
  Modelica text, run it, read the .csv.
- **Must be refused:** a network without a reference node; more or fewer equations than unknowns; components that the
  second solver does not have; two solvers that end in different valid states; and **Modelica files of others**, because
  Modelica scripts can start programs: `system` "Executes the given command in the system shell."
- **Parts of the work:** component list and checks, own solver, Modelica writer, run and reading of messages, comparison
  over time, window, tests O1 to O4.
- **Run time and memory of the tests:** OpenModelica was not run, so this is **NOT CONFIRMED**. My SciPy checks
  calculated for about 6 s (O1) and 1 s (O2), each with about 80 MB.

### (11) Risks, traps, NOT CONFIRMED
- **Results change between versions:** 1.28.0 uses CVODE instead of DASSL by default: "results can differ a little from
  earlier versions". Always set method and tolerance ourselves.
- **Wrong start values reported as success:** https://github.com/OpenModelica/OpenModelica/issues/18176, open:
  "Steady-state initialization reports success with wrong values". So "finished successfully" alone is no proof.
- **Size and time of installation:** https://github.com/OpenModelica/OpenModelica/issues/7776, open: 18 minutes 30
  seconds for 1.26.3, "7.8GB and 126.103 files".
- **Windows:** https://github.com/OpenModelica/OpenModelica/issues/16212 (OMEdit does not start: "Bad Image", a conflict
  of OpenSSL files) and issue 6004 ("Cpp runtime on Windows can't handle spaces in install path") are open; only their
  titles were read.
- **Two compilers:** the same version number exists as the official build and as the Rust build. Record which one ran.
- **NOT CONFIRMED:** the installed size of 1.28.0; whether the small 1.28 build solves O1 to O4 with `wasm-jit`; the
  licence text of ColPack; the licence of a complete FMU; run time and memory.

---

## 5. What follows for the plan
1. **Mechanisms:** build the rigid study with Exudyn and an own SciPy solver; gate B1 and B2. No download.
2. **1-D systems (S3):** build the own network solver; gate O1 to O4. OpenModelica joins when the Rust build is an
   official release.
3. **Chrono:** look again when 11.0.0 is on conda-forge; run B1 to B4 first, contact before flexible parts.
4. **MBDyn:** close the question with "no".

## 6. What was not checked
- None of the three tools was run. All statements on their behaviour come from their documents, source code and issue
  lists.
- Sources that could not be read: home.aero.polimi.it (name does not exist), gnu.org (no answer; the SPDX copy of the
  GPL-3.0 was used), the licence text of ColPack (the server answered with error 503). The MBDyn server
  public.gitlab.polimi.it is slow and often gives no answer at the first try.
- The result files of B3 were read only in parts (largest bending and positions of point 2); B3 was not recomputed.
