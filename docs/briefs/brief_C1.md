You are working on SolverStudio (C:\Users\MMATT\Documents\SolverStudio), a PySide6 SOLIDWORKS-Simulation-style
multi-solver CAE app (Windows 11, no admin rights, Python venv at .venv). Your task is close-out item **C1 "No WSL
dependency"** from docs/plan_closeout_2026-12-10.md (read section C and the rules at the top first, and the README
chapters on the solver pack and the all-in-one exe). The owner's words: "Implement No WSL dependency".

## Goal
Every study type must run on a Windows PC that has no WSL, with the same cross-checking the app has today: a result is
VERIFIED only when two independent solvers agree or one solver matches an exact answer. Today these go through WSL
(`solverstudio/core/wsl.py`, `core/solverpack.py` - a WSL distro imported from a tarball):
* CalculiX (`modules/structural/run_calculix.py`, `calculix_hex.py`, `harmonic.py`)
* FEniCSx (`run_fenicsx.py`, `fenicsx_wsl.py`, `fenicsx_nl.py`, `piezo_wsl.py`)
* DEM: LIGGGHTS + Yade (`modules/dem/run_dem.py`)
* SPH / free surface (`modules/sph/core.py` - DualSPHysics and the other engine there)
* OpenFOAM (`flowstudio/foam.py`; OpenFOAM v2412 in a conda env inside WSL)
* EM / radiation in `modules/systems/domains.py` via `_wsl_job`: PyNEC (NEC-2), Meep, openEMS, OpenMC, Geant4
* anything else `grep -rn wsl` finds (GetDP for magnetics?) - make the full list first and put it in the plan.
Native today (keep): Elmer, SU2, OpenRadioss, Kratos (pip), scikit-fem, Mitsuba, Cantera, PyBaMM, ROSS, own codes.
Found on this PC: `C:\Users\MMATT\SolverStudioTools\elmer` and `...\openems` (a native Windows openEMS is already
there - the app still runs openEMS through WSL's `oems` conda env; check why and switch if the native one works);
no Windows conda / Miniforge is installed (micromamba is a single exe that needs no admin rights, if conda-forge
win-64 packages are the way for some solver).

## What to do
1. For every WSL-only solver, find a Windows-native way to run it, in this order of preference: an official Windows
   binary / installer that unpacks without admin rights; a pip wheel for win_amd64; a conda-forge win-64 package (a
   separate conda env is fine; check whether a Miniforge / conda is already on the PC before installing one). Examples
   to check (verify each yourself, do not trust this list): ESI OpenFOAM for Windows (MinGW build, dl.openfoam.com);
   CalculiX Windows builds (e.g. the one PrePoMax ships, or conda-forge `calculix` win-64); DOLFINx on conda-forge
   win-64; DualSPHysics release zip (has Windows executables); openEMS Windows zip; GetDP / Gmsh Windows binaries;
   geant4_pybind wheels for Windows; PyNEC / necpp on Windows; Kratos DEMApplication wheel (pip) as a Windows DEM
   engine. Where no native build exists (Yade, LIGGGHTS, Meep, OpenMC are likely Linux-only), give that study a
   second Windows-native solver instead (an existing native one, or Kratos DEM for granular, etc.) so it still has two
   independent solvers - or one solver plus exact answers where the study's outputs have them - and say plainly in
   the GUI which pair runs without WSL.
2. One switch: `SOLVERSTUDIO_NO_WSL=1` makes the app behave as if wsl.exe did not exist (core/wsl.py and
   core/solverpack.py), so the "clean PC" path can be tested on this PC. The app picks the native solver when WSL is
   missing (or the switch is on), and the WSL one otherwise only if the native one is not installed.
3. Packaging: the native solvers must be findable by the frozen all-in-one exe (see `packaging/`): a "Windows solver
   pack" folder next to the exe (or a documented location) with a manifest; Help > About / the existing solver-status
   dialog lists what was found. Do NOT rebuild the AllInOne exe yourself (the coordinator does that at the end); do
   make `packaging/selftest_bundle.py` able to test the native pack.
4. Verify: every existing benchmark of an affected study must pass with WSL hidden (`SOLVERSTUDIO_NO_WSL=1`): run the
   relevant `tests/bench_*.py` and GUI smoke tests that way and record numbers. Add `tests/bench_no_wsl.py` that, with
   the switch on, runs one small exact case per study type through the native solvers and checks the verdict, and add
   it (and any new benchmark) to `tests/run_all.py`.
5. Write the results into docs/plan_closeout_2026-12-10.md (Status table, row C1: date, what runs natively, numbers,
   what still needs WSL and why) and a README section. Every version number / download URL you rely on goes into
   `docs/research_no_wsl.md` with the page you read it from.

## Rules (the owner's, binding)
* Work in your git worktree/branch; commit with
  `git -c user.name="SolverStudio (pending author)" -c user.email="pending@localhost" commit` and end every message with
  the two lines:
  Co-Authored-By: Claude Opus 5.5 <noreply@anthropic.com>
  Claude-Session: https://claude.ai/code/session_01BciBz4v63rHt9fUFeUMiXR
* Never kill or touch processes you did not start (the owner may have SOLIDWORKS, Altium etc. open); never touch
  `Documents\SolverStudio_release` or its test processes.
* No admin rights: nothing that needs an elevation prompt; no system-wide installs; no changes to WSL distros you did
  not create. Never `pip install` the PyPI package "pychrono". Do not build Elmer from source (the owner refused).
* The C: SSD is failing (SMART warning): keep downloads and installs to what the task needs, delete installers and
  archives after unpacking, no large scratch files. Check free RAM / commit before heavy runs (the PC has 31 GB RAM;
  other jobs run at the same time) and run at most one heavy solver job at a time yourself.
* Source-check: no archives (web.archive.org), no user-agent tricks, no licensed downloads; if a site refuses
  automated reading, drop it.
* After GUI edits: py_compile, import every GUI module, run the GUI smoke tests you touched, and launch the real app
  (`SolverStudio.bat` / `python -m solverstudio`) and open every changed dialog. Keep the GUI simple and consistent.
* Report back: what runs natively (solver, version, where it lives, how found), the benchmark numbers with WSL hidden,
  what still needs WSL and why, and anything the owner must decide.
