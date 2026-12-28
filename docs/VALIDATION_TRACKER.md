# Validation tracker

What is being checked, what was found wrong, and what is still open. The grades themselves are in
[docs/validation](validation/README.md); they are worked out from the evidence, nobody types them.
SolverStudio has no certification, and nothing here claims one.

Rules, fixed on 2026-12-24 before anything was graded:

- Unproven things that affect safety come first.
- Evidence counts in this order: exact or manufactured solutions with convergence, published benchmarks, measured data, two
  or more independent solvers. Solvers that share a mesh and its loads support a result; they do not prove it.
- The pass limit and its reason are written before the first run. A limit is never loosened and an input never tuned to pass.
- What fails is repaired at its cause, or switched off, and is listed here either way.

## Progress

| Step | State |
|---|---|
| List everything a user can choose, with the evidence for it | running since 2026-12-24: about 1,500 entries in six groups, then a second reader tries to knock the evidence down |
| Repair the faults the list found, add source-checked benchmarks | first 16 areas running since 2026-12-25 |
| Compare every built-in material value with a published source | running since 2026-12-24 |
| Ship the graded list with the program and as pages | the checks and the page builder are written; waits for the final list |
| Try to break it: bad CAD, wrong units, missing inputs, stopped runs, little memory, a full disk | open |
| Clean Windows PC | open: on GitHub's Windows machines, once the workflow files may be uploaded |

## Faults found by the inventory

State: *repaired* = a test failed before the repair and passes after it; *in work*; *open*.

| Area | Fault | State |
|---|---|---|
| Manufacturing | A Roller/Slider fixture was offered, then left out of the residual stress calculation without a word | in work (code changed 2026-12-25, test M15) |
| Sheet forming | Air bending was called VERIFIED with a springback of 1.97 against 2.66 degrees: the difference was divided by the bend | in work |
| Sheet forming | Air bending was called VERIFIED in spite of a 16.6 % error on the exact case | in work |
| Sheet forming | The default anisotropic yield value does not follow the chosen material, without a warning | open |
| Granular | The height of the centre of mass was measured from the lowest start particle: a settled bed read -52.9 mm | in work (tests/check_dem.py K1) |
| Granular | Round outlets became seven-sided holes: 13 % less area, about 23 % less flow. The silo benchmark had been compared with the smaller hole, which hid it. Measured with LAMMPS, three seeds each: 586 particles/s through the old hole (area -12.9 %), 758 with 36 sides (area -0.5 %), 766 with 72 sides; Beverloo's formula for the true hole gives 824 | in work (tests/check_dem.py K2, bench_dem_wall.py D4; the second solver is still to be run) |
| Granular | Gravity could only act along -Z and the window did not say so; the stiffness entered had no effect without a word | in work |
| Granular | README said the engines are compared on wall loads; the study gives no forces | open |
| 3-D free surface | A floating body was called VERIFIED with a draft of 34 and 31 mm instead of 50 mm: both engines err the same way | in work |
| Impact | Von Mises stress, velocity, acceleration and contact force are never compared, but the banner says VERIFIED | in work |
| Impact | A constant displacement became a ramp without a word; the check solver mishandles rollers on several faces and has no self-contact, without saying so | in work |
| Fatigue | With a load ratio below -1 the sign of the stress is lost: infinite life shown where the compressed side fails after 240,000 cycles | in work |
| Fatigue | A study without any load is solved and shows infinite life; the curve of the old material stays after a change of material; composites are accepted | in work |
| Fatigue | Cast iron, plastics and ceramics get the default curve of steel or metals without a word | in work |
| Cracks | After a CAD change the face numbers of the crack plane are not carried over | in work |
| Flow | Small bodies are removed without a word; limits of a fluid stay from the entry picked before | in work |
| Flow | Walls set to Ideal are left out of the drag without a word | in work |
| Electronics | One effective conductivity is offered for a board although its source limits it to cases without spreading; radiation between hot parts is not modelled, without a word | in work |
| Battery | Above 2C only one solver gives a result; the README claims VERIFIED up to 2C, which no test covers | in work |
| Materials | Density, stiffness and strength of the 24 curated materials name no source | in work |
| All studies | An STL or BREP file, which states no unit, was read as millimetres without a word: a part saved in inches came out 25.4 times too small, its stress 645 times too high | in work (tests/check_cad_units.py, gui_smoke_cad_units.py) |
| All studies | Replace CAD File kept the scale of the old file: a STEP file that replaced an STL in inches would have become 25.4 times too large | in work (the same tests) |
| All studies | No IGES file could be opened in the structural, impact and flow windows: the mesh program reported an error of its own ("Could not set OpenCASCADE target unit"), and the user saw program text instead of a reason. The README promised IGES | repaired: core/cadfile.py `load`; check_cad_units U2, U5 |
| All studies | IGES files with loose faces (the usual kind) hold no solid: refused; the flow window's repair joined nothing. Two bodies that touch along a whole face would have become one body with a slit in it | repaired: faces are joined into the drawn bodies with a remark, or refused with the reason and the place; U7 |
| All studies | Of an STL file with two parts the second got no mesh, without a word; a hole in the surface came out as a failure of the mesh program; a box saved with a blank header was refused | repaired: U7 |
| All studies | Surfaces that lie next to a solid in a file, and hair-thin faces that were removed, were not mentioned (only the flow window told the second) | repaired: remarks in the study tree, the status bar and the report; U7 |
| All studies | Solvers start at low priority: while other programs keep the processor busy, one solver (LAMMPS) took 50 times longer than at normal priority | in work |

## Reports by study type

Written when an area is finished: what is proven, what is not, what was repaired.
