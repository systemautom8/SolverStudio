# Getting started with SolverStudio

SolverStudio sets up engineering simulations on a 3-D model, runs them on open-source solvers and shows the
results. Its main difference from other programs: **every result is computed by at least two independent solvers
(or checked against an exact answer)**, and the results panel says whether they agree.

## The window

- **Tabs at the bottom**: one tab per open study.
- **Study tree (left)**: everything the study is made of - part and material, fixtures, loads, mesh, solvers,
  results. Double-click an item to edit it; right-click for more (add, delete, rename, run).
- **Toolbar (top)**: the same set-up steps as buttons, then **Run** and **Results**.
- **3-D view (right)**: rotate with the left mouse button, pan with the middle button, zoom with the wheel. While a
  property panel is open, click faces to pick them (click again to un-pick).
- **Property panels**: open on the left; **✓** applies, **✗** cancels.

## Your first study

1. **File > New Study** (Ctrl+N) and pick a study type, for example **Static**.
2. Choose the geometry: a **CAD file** (STEP, IGES, BREP or STL; from SOLIDWORKS use *Save As > STEP*) or a
   built-in box, cylinder or tube. STEP and IGES files say which unit they are in. STL and BREP files do not: choose the
   **Unit of the file** and check the size shown below it. Read in the wrong unit, a part in inches would be 25.4 times
   too small and its stress 645 times too high. Export STEP when you can choose. An IGES file often holds loose faces
   instead of a solid: the program joins them into bodies and says so in the study tree, with the volume to compare. It
   refuses a file whose faces leave a gap or whose bodies touch along a whole face, and names the place. An STL file may
   hold several closed surfaces: each becomes a body, one inside another becomes a cavity.
3. **Apply Material**: pick one from the library (metals, plastics, composites... with their sources).
4. **Fixtures**: pick the faces that are held (Fixed, Roller, Fixed X / Y / Z ...).
5. **External Loads**: a force, a pressure or gravity on the faces it acts on.
6. **Mesh** is automatic; open it to make the elements finer or coarser.
7. **Run** (F5). Every installed solver for the study type solves it, side by side when memory allows.
8. **Results** opens by itself: pick the solver and the result (stress, displacement, modes...), drag the
   deformation slider, play the animation, cut a section, probe values, export a report, CSV or video.

## Reading the verdict

The banner at the top of the results says how far the solvers agree:

- **VERIFIED** - independent solvers agree within the study's tolerance (shown in the banner), or one solver
  matches the exact answer for every output.
- **UNVERIFIED / disagree** - the solvers differ by more than the tolerance. Do not use the numbers until the cause
  is found (often a mesh that is too coarse, or a set-up at the limit of one solver).
- **NOT CROSS-CHECKED** - only one solver could solve this study (the others are not installed or do not support
  it). *Help > Install the Windows solver pack* adds the missing solvers.
- **NOT SETTLED** (flow) - the run ended before the flow settled: run longer.

VERIFIED means the solvers agree on the same model. It does not check that the model is right (supports, loads,
material data); use the **Mesh Convergence Check** button in the results and your own judgement for that.

## Saving and opening

- **File > Save Study** (Ctrl+S) writes the study to a file (*.ssproj*). Keep the study file next to its CAD file:
  the folder can then be moved or sent to someone else.
- **File > Open Study** (Ctrl+O), **File > Recent Studies**, the start page, or drop a study file on the window.
- Results are not part of the study file: they stay in the study's work folder and are shown again when the same
  study is opened unchanged on the same PC; otherwise press Run.
- The open studies are also saved automatically every few minutes; after a crash or power cut the program offers
  them back at the next start.

## Useful tools

- **Study > Design Study**: run the study for a range of values of a load, material property, thickness,
  dimension or element size - or let it find the value that gives a target result (for example the thickness for
  1 mm deflection). Every run is cross-checked; the table shows each row's verdict.
- **Study > Replace CAD File**: use a new version of the part (an STL or BREP file asks for its unit). Loads, fixtures
  and other face picks are carried over
  by matching the faces; you are told what moved and what could not be found (those must be picked again).
- **Shells and frames** (New Study > Structural): thin parts as shells (pick the faces of one side of the sheet and
  the thickness - *Measure* finds it), weldments as beams (every straight member becomes a beam with its cross-section
  measured from the CAD).
- **Coupled studies** (New Study, bottom): tick the physics to combine (thermal + stress, electric + thermal + stress,
  flow + structure, static + frequency).
- **Tools > Measure** and **Mass Properties**; **Section View** on the toolbar.
- **Study > Run All Studies**: runs every open study unattended and lists the outcome of each.

## Keyboard shortcuts

| Keys | Action |
|---|---|
| Ctrl+N | New study |
| Ctrl+O | Open study |
| Ctrl+S / Ctrl+Shift+S | Save / Save as |
| Ctrl+W | Close the study shown |
| F5 | Run the study shown |
| Shift+F5 | Stop its run |
| Ctrl+Shift+R | Run all open studies |
| F1 | This guide |

## When something goes wrong

- **A message about the set-up** (before a run): it names what is missing or wrong - fix it and run again.
- **A run fails**: the run window shows the solver's own message. A solver that fails does not stop the others.
- **Stop** ends exactly the processes this study started - nothing else on the PC.
- **An unexpected error**: the program keeps running and writes a report to
  `%LOCALAPPDATA%\SolverStudio\reports` - please send it with a short description.
- **Help > Solvers and verification status** shows which solvers are installed and where they run.

## Where things are stored

- Study work folders (meshes, solver files, results): `Documents\SolverStudio Projects`.
- Study files: wherever you save them (default `Documents\SolverStudio Projects`).
- The program itself unpacks to `%LOCALAPPDATA%\SolverStudio\pkg` on its first start.

SolverStudio is free software (GPL-3.0-or-later) and comes with no warranty: check important results against
tests or established methods before relying on them.
