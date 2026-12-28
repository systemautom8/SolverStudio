# Python interface and live SOLIDWORKS link (research, source-checked)

Compiled 2026-12-25 for plan item F9 (docs/PLAN_2026-12-24.md, "Scripting and a live SOLIDWORKS link"): "documented Python interface; link reads the open part, faces kept through cadmap", done when "every example in the guide runs as a test; dimension change keeps loads". Part A (sections 1-3) is the interface, Part B (sections 4-7) the link, sections 8-13 are the close.

**Rules used in this file** (same as docs/research_closeout_structural.md)
- Every outside fact was read from the address next to it, opened on 2026-12-24 or 2026-12-25 (curl with a generic user agent, text extracted and searched). Text in "double quotes" is the source's own wording, or a text that Windows or the program itself shows; "..." inside a quote marks what is left out. Window texts proposed here are in *italics*.
- My own values and trials are marked **(my calc)** and say how they were made. They ran in scratch scripts of a few seconds, not part of the repository. No solver, mesh, test or window was run for this file.
- What could not be confirmed is marked **NOT CONFIRMED** and collected in Appendix A, with the sources that could not be read.
- Facts about the program were read in its code on 2026-12-25 while it was being worked on: function names are the reference, not line numbers.
- Only public pages. No web archives, caches or ways round a bot check. One public document has a confidentiality note in its page header; it is linked and paraphrased, not quoted (4.1).
- *The vendor* is the maker of SOLIDWORKS (Dassault Systèmes). What is said about its terms is a reading by a non-lawyer, not legal advice.
- Three short forms for addresses of the SOLIDWORKS help (all opened):
  - **API:X~Y** = `https://help.solidworks.com/2026/English/api/sldworksapi/SolidWorks.Interop.sldworks~SolidWorks.Interop.sldworks.X~Y.html`
  - **ENUM:x** = `https://help.solidworks.com/2026/English/api/swconst/SolidWorks.Interop.swconst~SolidWorks.Interop.swconst.x.html`
  - **GUIDE:p** = `https://help.solidworks.com/2026/English/api/sldworksapiprogguide/p`

## 0. The answer in short

1. **Interface:** a package `solverstudio.api` that needs no window. Geometry, face fingerprints, solvers, verdict and Stop already work without one. The refusals, the complete run, the report and writing a study file do not (1.1). They move first, so that a script and the window are one program with one answer.
2. **Faces are picked by rule** (flat and facing up, cylinder of radius 4 mm, nearest to a point), and every pick says how many faces it expects. Face numbers are not part of the interface.
3. **Every example is a test:** the code blocks of the guide are taken out of the guide itself and run, each in its own process. A block that is not run counts as failed (3.8).
4. **SOLIDWORKS: the vendor's terms set the order (4).** Its programs may not be used "to develop software code for (i) general distribution by any means" without membership of its partner programme or an agreement. So first the **file link** (Stage 1: the STEP file the user saves, from any CAD program, nothing of the vendor involved). The **live link** (Stage 2) starts only after a written answer from the vendor. Asking is the owner's decision.
5. **Before any link, the face matching has to get stricter.** In 25 hand-made picks today's rule chose 8 wrong faces and called 4 of them unchanged. With three more rules no pick was wrong, and the user is asked in 11 (5.3, my calc).
6. **In Stage 2 a face is kept only when two witnesses agree:** SOLIDWORKS's persistent reference (the history of the model, no shape) and the program's fingerprint (the shape, no history).
7. **Four gaps in the program were found on the way (1.2).** The first one can put loads on wrong faces today and should be fixed before F9 starts.

---

# Part A - Python interface

## 1. What the program has today

### 1.1 What works without the window

| Step | Where | Without the window |
|---|---|---|
| Study data | modules/structural/model.py: `StructStudy`, `Fixture`, `Load` (mm, N, MPa; E in GPa, density in kg/m³) | yes |
| CAD file to faces and mesh | core/mesher.py: `run_mesher` (own child process; a mesh with the same content key is reused) | yes |
| Fingerprints of faces and their matching | modules/cadmap.py: `signatures`, `match_faces`, `remap` | yes |
| Connections and crack plane after a CAD change | gui/structural_ws.py: `_remap_links` | **no** |
| Refusals before a run | gui/structural_ws.py: `preflight` | **no** |
| Which solvers can run it | modules/structural/solvers.py: `available_for` | yes |
| The run | gui/structural_ws.py: `run` and its inner `work` (hexahedra, adaptive, cracks, layups, shells, process studies). modules/sweep.py: `run_once` repeats most of it for the seven study types of the Design Study | **no** (`run_once`: no window, but it loads PySide6 through impactstudio/gui/panels.py) |
| Verdict | solvers.py: `verdict`, `TOL`, `KEY_TOL` | yes |
| Study file | gui/projects.py: `read`; `write` takes a window object | read yes, write **no** |
| Report | gui/export.py: `report_html` takes the results panel | **no** |
| Stop, hang watchdog, one active run per thread | core/runctl.py: `Run`, `active` | yes |
| A console | the release holds `python\python.exe` (packaging/selftest_bundle.py runs with it); the window starts with `pythonw.exe` (packaging/allinone.cs) | present, but no command line exists |

### 1.2 Found on the way (not fixed by this work)

1. **A CAD file overwritten while its study is open is solved with the old face numbers.** Only `_cad_check` compares the file with the study's fingerprint, and it runs only after a geometry was loaded (study opened, Replace CAD File).
   - Neither `preflight` nor `run` looks at the file, while `mesher.mesh_key` sees the new content and the new file is meshed. Saving a part again under the same name and pressing Run is the usual way of working, so loads can land on other faces without a word.
   - Read in the code, not run. tests/gui_smoke_cadmap.py K3 covers only the closed study.
   - Fix: compare `file_id` in `run` and load the geometry again when it differs.
2. **A feature that lost some of its faces still runs.** (my calc, `cadmap.remap` on hand-made fingerprints) A force of 300 N on faces 3, 4 and 5, face 5 gone: the report names it, the load keeps 300 N in total on faces 3 and 4, and `lost_issues` returns an empty list. The head of cadmap.py promises that "the study is refused (preflight) until it is picked again"; that holds only when no face is left.
3. **Wrong faces are accepted**, some as unchanged: 5.3.
4. **Some studies keep old face or body numbers after a CAD change, without a word.** (my calc, hand-made fingerprints with two bodies that changed places)
   - Full-wave studies (ports, boundaries, bodies) and 3-D magnetics (bodies): `used_faces` returns an empty list for a port on face 7 and an absorbing boundary on faces 3 and 4, `remap` reports nothing, and the magnet stays on the old body number. Both windows inherit Replace CAD File from the structural one (gui/fullwave_ws.py, gui/mag3d_ws.py).
   - Chosen bodies of other studies: the fluid bodies of a vibro-acoustic study (`vibro["fluid_bodies"]`), the casting bodies and the build plate of a manufacturing study (`mfg["cast_bodies"]`, `mfg["plate_bodies"]`) keep their old numbers, while faces and materials per body are renumbered.

The run also exists twice: `work` in the window and `sweep.run_once` hold the same branches (shells, hexahedra, adaptive, layups). They had drifted apart: until 2026-12-25 "a design study solved another mesh than Run" (docstring of `run_once`, where it is fixed). One shared function would keep them together (3.9).

### 1.3 The earlier SOLIDWORKS import

README.md (Structural table) says of .sldprt / .sldasm: "not opened directly (removed 2026-12-10: the live export through a running SOLIDWORKS was not reliable)". What made it unreliable is not recorded: NOT CONFIRMED. One candidate could be measured without SOLIDWORKS: with late binding, a session that is busy looks as if the method did not exist (6.8).

## 2. How other packages document their interfaces

**Sources**
- PyAnsys developer's guide (open Python packages around commercial solvers; https://dev.docs.pyansys.com/packaging/structure.html : "Some of the older PyAnsys projects still use the MIT License. Newer projects should use the Apache License 2.0."):
  - https://dev.docs.pyansys.com/abstractions/app-interface.html : "scripts should be written for an API that is structured around data represented as classes and methods."
  - https://dev.docs.pyansys.com/doc-style/docstrings.html : "Code supplied in an “Examples” section must be compliant with the doctest format. This allows the code to be used through pytest to perform regression testing to verify that the code is executing as expected."
  - https://dev.docs.pyansys.com/how-to/testing.html : "Consider implementing functional tests as examples within your project’s documentation examples."
  - https://dev.docs.pyansys.com/how-to/releasing.html : "0.MINOR.PATCH packages are expected to have fluid APIs and should be solidified at the 1.MINOR.PATCH release." and "PyAnsys library versions should not match product versions."
  - https://dev.docs.pyansys.com/coding-style/deprecation.html : "Use the PEP 702 @deprecated decorator when an entire method, class, property or function is deprecated." and "For earlier Python versions, use typing_extensions.deprecated"
- FEniCSx / DOLFINx (LGPL-3.0-or-later):
  - https://raw.githubusercontent.com/FEniCS/dolfinx/main/python/demo/test.py runs every demo file as its own process, `timeout=DEMO_TIMEOUT_S` with `DEMO_TIMEOUT_S = 300`, and demands `ret.returncode == 0`.
  - https://docs.fenicsproject.org/dolfinx/main/python/generated/dolfinx.mesh.html : `locate_entities_boundary` finds boundary parts by a geometric condition given as a function, not by number.
- SimScale SDK (MIT, but "API access is currently part of our paid Enterprise plan", https://raw.githubusercontent.com/SimScaleGmbH/simscale-python-sdk/master/README.md ; an example only):
  - https://simscalegmbh.github.io/simscale-python-sdk/simscale_sdk.api.html : "Assignment of topological entities (faces, bodies) in the simulation setup is a non-trivial task." and "during geometry import the model’s topology can be modified (e.g. facet split and other import options) which means that there is no 1:1 mapping between the internal and original names."
  - https://simscalegmbh.github.io/simscale-sdk-tutorial/tutorial/simulation_setup.html : every value carries its unit, `sim.DimensionalPressure(value=0, unit="Pa")`, and a study set up in the browser can be turned into code: "use the automatic code generator provided by the SDK".
- FreeCAD FEM (the wiki itself sits behind a bot check; its public source was read):
  - https://raw.githubusercontent.com/FreeCAD/FreeCAD-documentation/main/wiki/FEM_Tutorial_Python.md : faces by number, `fixed_constraint.References = [(doc.Box, "Face1")]`; values as text with a unit, `mat['YoungsModulus'] = "210000 MPa"`.
  - https://raw.githubusercontent.com/FreeCAD/FreeCAD-documentation/main/wiki/Topological_naming_problem.md : "the issue of a shape changing its internal name after a modelling operation"
- Rules of the Python world: https://semver.org/ "Software using Semantic Versioning MUST declare a public API." ; https://peps.python.org/pep-0387/ "Wait for the warning to appear in at least two minor Python versions of the same major version" ; https://docs.pytest.org/en/stable/how-to/doctest.html (option NUMBER) "floating-point numbers only need to match as far as the precision you have written in the expected doctest output."

| Question | What the others do | Taken over |
|---|---|---|
| Examples | doctest (PyAnsys), every demo is a process with a time limit (DOLFINx) | the second form: whole examples, one process each, printed numbers compared to the printed digits |
| Faces | number (FreeCAD), internal name after import (SimScale), geometric condition (DOLFINx) | geometric condition plus the expected number of faces |
| Units | in the value (SimScale, FreeCAD) | in the argument's name; Pint quantities optional |
| Stability | own version number, 0.x may change (PyAnsys, SemVer) | own number, separate from the program's date versions |
| Learning | code generated from a study (SimScale) | later: Study > Copy as Python; its output is also a test (P2) |

## 3. Proposal

Nothing in this section exists yet.

### 3.1 The shape of a script

```python
from solverstudio import api as ss

part = ss.open_part("bracket.step")                       # STL / BREP: unit="mm" is required
holes = part.faces.cylinders(radius_mm=4.0, expect=2)     # SelectionError unless exactly 2 are found
top = part.faces.flat(facing=(0, 0, 1)).furthest(expect=1)

study = ss.Study("static", part, name="Bracket")
study.material("AISI 304 Stainless, annealed")            # or material(E_gpa=200, nu=0.3, density_kg_m3=7850)
study.fix(holes)
study.force(top, newtons=1000, direction=(0, 0, -1))      # the total, as in the window
study.mesh(size_mm=2.0)                                   # left out: the window's automatic size

for issue in study.check():                               # the refusals the window shows
    print(issue)
result = study.run(folder="runs/bracket")                 # StudyRefused, SolverFailed or RunStopped, or a result
print(result.verdict.status, result.verdict.solvers)      # verified | partial | single | flow | disagree | unconverged
print(result.verdict.table())                             # every compared output, solver by solver, with its limit
u = result.solver("CalculiX").displacement_mm             # NumPy, (nodes, 3)
result.report("bracket.html")
study.save("bracket.ssproj")                              # opens in the window
```

- Few classes: `Part`, `Faces`, `Study`, `Result`, `Verdict`. They hold data and call what the window calls; no second implementation of anything.
- **No argument changes a verdict limit.** The limits are `solvers.TOL` / `KEY_TOL`, for scripts too.
- A result without a verdict cannot be read by accident: `result.value(name)` returns the numbers of all solvers and their spread, and raises `NotVerified` unless the status is `verified` or the caller says `allow="disagree"` (or `"single"`, `"partial"`).
- The names of the compared outputs are display texts today ("max displacement (mm)", `model.key_outputs`). Once scripts use them they are part of the interface: give each a fixed short name (`max_displacement_mm`) in a table beside `key_outputs`; a test demands one for every output.
- Files from others are data: study files stay JSON, arrays are read with `allow_pickle=False`, and no script is stored in a study file.

### 3.2 Picking faces

| Rule | Meaning | Exact data for it |
|---|---|---|
| `flat(facing=...)` | plane, outward normal within 1° | surface type and normal |
| `cylinders(radius_mm=..., axis=...)` | cylinder, radius within 1e-6 relative | type, curvature; the axis from two normals |
| `at(point_mm)` | the one face through a point; two faces (an edge) are refused | distance to the surface |
| `largest()`, `furthest()`, `between(...)`, `of_body(name)` | order and place | exact area, centre, box |

- The pinned Gmsh 4.15.2 gives these after a STEP import without a mesh (my calc, own plate 100 x 60 x 10 mm with two holes of radius 4 mm, 0.24 s): type "Plane" or "Cylinder", area 251.3274 mm² for each hole (2π·4·10) and 5899.4690 mm² for the top (6000 - 2·16π), centre, normal, radius 4. The mesher's child process should store them with the picking faces; today it stores their triangles only.
- Every rule takes `expect=`. Another number of faces is a `SelectionError` that lists what was found. An empty pick is always an error.
- **A rule is stored with the study** beside the fingerprint. After a CAD change the rule is evaluated again: rule and fingerprint are then two independent statements about the same face, and a difference is asked (8).

### 3.3 Units

Numbers are plain, and the unit is in the argument's name: `newtons=`, `mpa=`, `E_gpa=`, `size_mm=`, `ambient_c=`. A wrong unit is then visible in the script, and there is no unit argument to forget. All arguments that carry a unit are keyword-only. A Pint quantity is accepted for each and converted (Pint 0.26.2 is already in requirements.txt). Results carry the unit in the name too. Inside, nothing changes (mm, N, MPa, t/mm³, s).

### 3.4 Errors

| Class (all derive from `SolverStudioError`) | When |
|---|---|
| `InputError` (also a `ValueError`) | an impossible value, an unknown material or output name, a missing unit |
| `SelectionError` | a pick finds another number of faces than expected |
| `StudyRefused` | `run()` on a study with issues; `.issues` holds the window's texts |
| `CadChanged` | the CAD file differs from the one the study was set up on; `.report`, `.lost`, `.ambiguous` |
| `SolverFailed` | no solver gave a result. If one of several fails, the run goes on and the verdict says `single` or `partial`, as in the window |
| `RunStopped` | stopped, or ended by the watchdog (`runctl.Stopped` is a `BaseException` and must not leave the interface) |
| `NotVerified` | a value is read from a result that is not verified, without saying so |

Disagreement is a result, not an error: `run()` returns it.

### 3.5 Threads, processes, stop

- Nothing is imported from PySide6, and a test looks at `sys.modules` after a run. Gmsh and the solvers run in child processes already ("Gmsh is not thread safe", head of core/mesher.py), so a script needs no `if __name__ == "__main__"` guard.
- `run()` blocks. `start()` returns a handle with `.wait(timeout)`, `.stop()`, `.log`. Both use one `runctl.Run`, whose active run is kept per thread, so two threads can each run a study.
- One folder per run, locked with a file while it runs; a second run in the same folder is refused. No global settings are changed: no change of folder, no environment variables, no NumPy options.
- Default: one study at a time. Side by side only on request, as in the window (Run All offers two).

### 3.6 Command line

`python -m solverstudio.cli check | run | export <study.ssproj> [--folder F] [--json out.json] [--report out.html]`, and `solverstudio.cmd` in the release, which sets what packaging/allinone.cs sets (`PYTHONPATH`, `SOLVERSTUDIO_BUNDLE`, `SOLVERSTUDIO_EXE_DIR`, `PYTHONNOUSERSITE`; `PYTHONHOME` removed) and starts `python\python.exe`.

| Exit code | Meaning |
|---|---|
| 0 | VERIFIED, nothing else |
| 1 | an error in the program |
| 2 | wrong command line |
| 3 | study refused (the issues are printed) |
| 4 | the solvers disagree |
| 5 | not or only partly cross-checked: status `single`, `partial`, or `flow` (they agree, but on a pressure from a flow study that is not verified) |
| 6 | a solver did not converge, or no solver gave a result |
| 7 | stopped |

1 and 2 follow the Python documentation: "Unix programs generally use 2 for command line syntax errors and 1 for all other kind of errors" (https://docs.python.org/3/library/sys.html , sys.exit). Results go to stdout, everything else to stderr.

### 3.7 Stability rules

1. Public is what the guide shows and `solverstudio.api.__all__` lists. Everything else may change at any time.
2. The interface has its own number, `api.API_VERSION`, by Semantic Versioning, separate from the program's date version. It starts at 0.1: "Major version zero (0.y.z) is for initial development. Anything MAY change at any time." (semver.org). 1.0 comes when P1-P8 have passed in two releases.
3. From 1.0 on, a name that goes is first marked with `typing_extensions.deprecated` (4.16.0 is in requirements.txt), works for at least two more minor versions, and is listed in the guide with its replacement.
4. A file in tests/ lists every public name with its signature. A change of that list without a change of `API_VERSION` fails.
5. A study written by the interface has the study file format of the window (`projects.FORMAT`), with its rule that a newer format is refused with a plain message.

### 3.8 The guide, and how each example becomes a test

- The guide is docs/PYTHON_GUIDE.md: ten to fifteen short examples that each solve something with a known answer. The reference comes from docstrings (numpydoc sections, https://numpydoc.readthedocs.io/en/latest/format.html ) and is written by a small script with `inspect`; no documentation tool is added.
- Every ` ```python ` block has a name in its first line (`# example: bar`), and the block ` ```text ` after it is the expected output.
- `tests/check_api_guide.py` (one line in `CASES` of tests/run_all.py per example, so that each is timed and placed on GitHub or at home by tests/ci/split.py):
  1. reads the guide, takes the block, writes it unchanged to its own folder;
  2. runs it as a child process with a time limit, as DOLFINx does with its demos;
  3. compares the text; numbers have to agree to the digits printed in the guide;
  4. fails when a block has no name, no expected output, or no line in `CASES`.
- The docstring examples of the picking rules run with the standard library's `doctest`. (pytest is not in requirements.txt and is not needed.)
- An example that needs SOLIDWORKS runs against the stand-in on GitHub and is marked so. On a PC without SOLIDWORKS the real one is SKIPPED with its reason, never passed.

### 3.9 What has to move out of the window first

| From | To | Then |
|---|---|---|
| `StructuralWorkspace.preflight` | modules/structural/checks.py: `issues(study, geometry, tess, disabled)` | window, Design Study, Run All and script share one list |
| `work` inside `StructuralWorkspace.run` | modules/structural/runner.py: `solve(study, geometry, tess, folder, log)` | `sweep.run_once` calls it too: the run exists once |
| `MeshControls.gmsh_args` (impactstudio/gui/panels.py), `auto_mesh_size` | core/meshsize.py | one rule for the element size, without PySide6 |
| `_remap_links`, `file_id` | modules/cadmap.py | one matching for all picks (gap 4), and the file check of gap 1 |
| `recovery.to_record`, `projects.write` | core/studyfile.py: takes a study, not a window | scripts can save |
| the head and tables of `export.report_html` | modules/report.py | the window adds its pictures; a script gets tables without pictures at first |

Each move is a pure move: the window's tests have to pass unchanged before the interface is built on it.

---

# Part B - Link to SOLIDWORKS

## 4. What the terms say

### 4.1 Sources

- **Offering Specific Terms, SOLIDWORKS Desktop 2027** (November 2026), section 3.1: https://www.3ds.com/assets/Terms/OfferingSpecificTerms/SOLIDWORKS_Desktop_2027_.pdf . "In any event, Customer may not (1) use the Licensed Programs to develop software code for (i) general distribution by any means, and whether alone or bundled or delivered with any product, data, information, software, or other element" ... "For the usage described above in (1) (i), Customer must be a member in good standing of the SOLIDWORKS Partner Program or have entered into an agreement with 3DS for such usage/distribution."
- The editions 2026, 2024 and 2022 hold the same prohibition: https://www.3ds.com/assets/Terms/OfferingSpecificTerms/SOLIDWORKS_Desktop_2026_.pdf , https://www.3ds.com/assets/Terms/OfferingSpecificTerms/SOLIDWORKS_Desktop_2024.pdf , https://www.3ds.com/assets/Terms/OfferingSpecificTerms/SOLIDWORKS_Desktop_2022.pdf .
- **Licence, Online and Subscription Services Agreement**, as published at https://www.edrawingsviewer.com/license-agreement , section 3: "You may not use the Offering or the Documentation to develop application(s) for distribution to third parties unless you are a member in good standing of the SOLIDWORKS Partner Program or have entered into an agreement with DS SolidWorks for such usage/distribution."
- **Main customer agreement** (USA, V13.2.1), section 2.2: https://agreements.3ds.com/AV00000010097/CLOSAIndirect-USA-V13.2.1.pdf . The address is public, the page header says confidential; paraphrase only: the customer agrees not to use an offering, *or anything produced with it*, to develop software for third parties or software that competes with the vendor's, and not to publish certain test results of its offerings.
- **Partner programme**: https://www.solidworks.com/partners/solution-partner-product-program-levels . "Your organization is a commercial entity with a principal place of business." and "Your solution, domain, and business model are fully complementary with the Dassault Systèmes and SOLIDWORKS portfolios." An agreement, a questionnaire and a review are needed: "execution of the Agreement does not guarantee acceptance into the SOLIDWORKS Solution Partner Program". The fee is not stated there: NOT CONFIRMED.
- The interface itself is open to outside programs. GUIDE:GettingStarted/SOLIDWORKS_API_Standalone_and_Add-in_Applications_Overview.htm : "You can use any programming language that supports COM to create SOLIDWORKS standalone API (.exe files) and add-in (.dll files) applications."

### 4.2 Reading (not legal advice)

- What a licensed user does with the interface on their own PC is not the question. The question is the **development of a program that is given to others**, and SolverStudio is public.
- One of the agreements names the documentation too, another one everything produced with the software. Read carefully, that covers writing the live link from the help pages, testing it on a licensed SOLIDWORKS, and **test files saved from SOLIDWORKS**.
- A free GPL program is neither clearly "a commercial entity" nor clearly "fully complementary": the vendor sells its own simulation product. Whether such a project can join is NOT CONFIRMED.

What follows:

1. **Stage 1 uses nothing of the vendor**: no interface, no documentation, no files made with it. All its test files are made with OpenCASCADE (Gmsh).
2. **Stage 2 waits**, also against a stand-in, until the owner has a written answer.
3. Until then this file is a collection of public facts; nothing in it is taken from an installed SOLIDWORKS.

### 4.3 What may be shipped

| Item | What the source says | Consequence |
|---|---|---|
| Interop assemblies | GUIDE:Welcome.htm : "Find the SOLIDWORKS redistributable interop assemblies in: install_dir\api\redist." | may be passed on by those allowed to develop; not needed with late binding from Python: ship none |
| Type libraries (*.tlb) and wrappers generated from them (makepy, comtypes.gen) | the redistributable folder names only the assemblies; nothing found for *.tlb | ship none, generate none (6.8) |
| Example code of the help | GUIDE:Welcome.htm : "Intellectual property rights of the samples remain with SOLIDWORKS." | copy none |
| Document Manager library (reads files without SOLIDWORKS) | https://help.solidworks.com/2026/English/api/swdocmgrapi/GettingStarted-swdocmgrapi.html : "Do not share this license key with anyone outside your company or distribute it with any software that you ship." | not usable in a public program: refused |
| Undocumented calls | GUIDE:Welcome.htm : "undocumented SOLIDWORKS API interfaces and functions are not supported and should not be used" | none |

### 4.4 What to ask the vendor (for the owner to send, or not)

1. May a free, public GPL-3.0 program contain a helper that attaches to the user's running SOLIDWORKS over COM and reads and exports the open part? Is membership needed, and is it open to a project without a company? What does it cost?
2. May its author test it with a normal licence, and publish that the tests passed?
3. May STEP files saved from SOLIDWORKS be used as test files of such a program?
4. May such a program read the material library of the user's installed SOLIDWORKS in place, copying nothing?
5. Do the terms of the partner programme fit a program whose source is public?

## 5. Stage 1: the file link (any CAD program)

### 5.1 What the user sees

The user saves the part as STEP over the same file. The study says "The CAD file has changed", shows which faces were kept, moved, cut or lost, with the old and the new face in colour, asks where it is not sure, and keeps every load, value and unit. Then Run. This works with SOLIDWORKS, FreeCAD, Fusion, Inventor or any other program that writes STEP. Half of it exists (Replace CAD File, `_cad_check`). Missing: noticing the change while the study is open, waiting for a complete file, strict matching, and the refusal of partly lost features.

### 5.2 Reading a file that another program is writing

**Sources**
- https://doc.qt.io/qt-6/qfilesystemwatcher.html : "As a safety measure, many applications save an open file by writing a new file and then deleting the old one. In your slot function, you can check watcher.files().contains(path). If it returns false, check whether the file still exists and then call addPath() to continue watching it."
- https://www.loc.gov/preservation/digital/formats/fdd/fdd000448.shtml (Library of Congress on STEP files): "the first characters in the first record are "ISO-10303-21;"" and, for the 2002 version of the format, "the last record contains "END-ISO-10303-21;" as a terminator". The 2016 version may have signatures after it.

**Rules**
1. A signal is only a hint. The file is taken when its size and time have not changed for 2 s, it opens for reading, it begins with `ISO-10303-21;`, and `END-ISO-10303-21;` stands in its last part.
2. It is then copied into the study's folder under its SHA-256, and picking faces, mesh and report all use this copy. A second save during a run cannot mix two versions.
3. After each signal the path is watched again. As a second way, the file's identity is compared when the window becomes active and at every Run (this closes gap 1 of section 1.2 and needs no watcher; scripts use only this).
4. Nothing runs by itself: a change is shown, the user starts the run.

### 5.3 Keeping the faces: what today's matching does, and three more rules

`cadmap.match_faces` scores the move of the centre, the turn of the normal, the change of area and of the box, takes the best pairs first, accepts below 0.35 and says "same" below 0.02. It does not notice when two candidates are equally good, and only the picked faces take part.

Trial **(my calc)**: hand-made fingerprints of a plate 240 x 40 x 10 mm with five equal holes, so the right answer is known by construction. Each pick alone, as in a study with one load. Not tried on a real CAD file.

| Change | Picks | Today: right / wrong / not found | With R1-R3: right / wrong / asked |
|---|---|---|---|
| the same file again | 4 | 4 / 0 / 0 | 4 / 0 / 0 |
| plate longer, 240 to 280 mm | 4 | 4 / 0 / 0 | 4 / 0 / 0 |
| a sixth hole added | 3 | 3 / 0 / 0 | 3 / 0 / 0 |
| pitch 20 to 40 mm | 5 | 1 / **4** / 0 | 0 / 0 / 5 |
| all holes moved by one pitch | 3 | 1 / **2** / 0 | 0 / 0 / 3 |
| all holes moved by 3 mm | 2 | 2 / 0 / 0 | 0 / 0 / 2 |
| top face cut by a groove | 2 | 1 / **1** / 0 | 1 / 0 / 1 |
| fifth hole removed | 2 | 1 / **1** / 0 | 2 / 0 / 0 (the fifth is reported lost) |
| **sum** | 25 | **17 / 8 / 0** | **14 / 0 / 11** |

- Four of the eight wrong faces are reported as "same", so the message does not even ask to check them: with the pitch doubled, the third hole is matched to the second one with score 0, because the second hole now stands exactly there. No score can see that; only the look at the whole group can.
- A load on the fifth hole, which was deleted, moves to the fourth ("changed", score 0.10).

**R1.** All faces of the part take part in the matching, not only the picked ones.
**R2.** Equal faces (same area, box size and direction, same body) are judged as a group: when old and new members are both left over after the exact matches, every pick in the group is asked.
**R3.** When another new face without an exact old partner lies in the same plane inside the old face's box, the face was cut: ask, and offer both pieces. (For cylinders: the same axis and radius, 3.2.)

Also: any lost face refuses the run until the user has looked at that feature (gap 2). "Moved or resized" faces need one confirmation. The answers are stored with the study.

## 6. Stage 2: the live link (only after 4.4 is answered)

### 6.1 Attaching

**Sources**
- API:ISldWorks~ExitApp : "the CreateObject ("SldWorks.Application") statement used to start up the SOLIDWORKS Design software either creates a new SOLIDWORKS Design session or it attaches to an existing SOLIDWORKS Design session." and "Performing this method ends that session."
- API:ISldWorks~UserControl : "If the SOLIDWORKS Design application is started by your program, then the SOLIDWORKS Design application closes when your program ends."
- https://learn.microsoft.com/en-us/windows/win32/api/oleauto/nf-oleauto-getactiveobject : "Retrieves a pointer to a running object that has been registered with OLE."
- https://mhammond.github.io/pywin32/pythoncom__GetActiveObject_meth.html (pywin32's form of it, by program name or class number).
- https://learn.microsoft.com/en-us/windows/win32/com/the-com-elevation-moniker : "If an elevated COM server registers a class in the running object table (ROT), the class will not be available to non-elevated clients."
- https://www.codestack.net/solidworks-api/getting-started/stand-alone/ (third party): each session also registers as `SolidWorks_PID_<number>`, so "it is possible to connect to any session of SOLIDWORKS from its process id".
- API:ISldWorks~StartupProcessCompleted : "Use this property in out-of-process add-in applications to ensure that SOLIDWORKS, including loading all startup add-ins, is ready to receive additional API calls."

**Rules**
1. Only `GetActiveObject` or the table entry of a session the user has chosen. Never `Dispatch`, `DispatchEx` or `CreateObject`: they may start a session. Never `ExitApp`, `CloseDoc`, `UserControl`, `Visible`.
2. All COM work in **one helper process** that belongs to the program (like the mesher). A call that hangs then hangs the helper, not the window; Stop ends the helper; the session is not touched (measured in 6.8).
3. Late binding through pywin32, which is already in the program (312, PSF). comtypes 1.5.1 (MIT) would work as well, but builds a wrapper from the type library.
4. `CommandInProgress` (API:ISldWorks~CommandInProgress) speeds up calls from outside but has to be set back: "then set to false after calling the sequence of API calls". A helper that is ended in between could not. Not used in the first version.

### 6.2 Reading the open part

Lengths are metres and angles radians: "all SOLIDWORKS API functions use metric units" (GUIDE:OVERVIEW/Units.htm).

| Wanted | Call | Remark of the source |
|---|---|---|
| Open document, type, path | API:ISldWorks~ActiveDoc, API:IModelDoc2~GetType, API:IModelDoc2~GetPathName | path: "if the document has not yet been saved, then the string is empty" |
| Bodies, faces | API:IPartDoc~GetBodies2, API:IBody2~GetFaces | "May vary the order in which bodies are returned." So never by place in the list |
| Surface of a face | API:IFace2~GetSurface, API:ISurface~Identity, API:ISurface~PlaneParams, API:ISurface~CylinderParams | plane: normal and point; cylinder: origin, axis, radius (m) |
| Point on a face | API:IFace2~GetClosestPointOn | "This method returns only one point, regardless of how many points achieve the minimum distance." |
| Area, box | API:IFace2~GetArea, API:IBody2~GetBodyBox | area is "an approximate value"; the box "should not be used for comparison or calculation purposes". Not used for checks |
| Volume, area, centre | API:IModelDocExtension~CreateMassProperty2, API:IMassProperty2~Volume, ~SurfaceArea, ~CenterOfMass | "system units (meters, radians, and kilograms) are used by default" (API:IMassProperty2~UseSystemUnits) |
| Material | API:IPartDoc~GetMaterialPropertyName2, per body API:IBody2~GetMaterialPropertyName | gives the names of database and material; the values are in the database file. No material: "Database name and return value are blank" |
| Configurations | API:IModelDoc2~GetConfigurationNames, API:IConfigurationManager~ActiveConfiguration | switching with API:IModelDoc2~ShowConfiguration2 changes what the user sees: not used |
| A dimension | API:IModelDoc2~Parameter ("D1@Base-Extrude"), API:IDimension~GetSystemValue3, ~DrivenState, ~ReadOnly | m, or rad |
| State of the model | API:IModelDocExtension~NeedsRebuild2, API:IModelDocExtension~GetWhatsWrongCount, API:IModelDoc2~GetUpdateStamp, API:IModelDoc2~IsOpenedViewOnly, API:IFeature~IsRolledBack, API:ISketchManager~ActiveSketch, API:ISldWorks~GetRunningCommandInfo | view-only: "many API queries return NULL or empty data" |

API:ISldWorks~GetErrorMessages is not used: "The stack is cleared after calling this method."

### 6.3 Exporting

- **The call:** API:IModelDocExtension~SaveAs3 (since SOLIDWORKS 2020 SP02). "To save as an IGES, STL, or STEP file, the document to convert must be the active document." It "Exports the entire model, unless faces or bodies are selected, in which case, it exports only those." It "Overwrites existing files unless they are read only." Every program that listens gets a FileSaveNotify event, so an add-in of the user may react. Errors and warnings come back as numbers (ENUM:swFileSaveError_e, ENUM:swFileSaveWarning_e).
- So: remember the selection, clear it (API:IModelDoc2~ClearSelection2), export into the study's folder, select again what was selected.
- **No promise that it stays silent:** ENUM:swSaveAsOptions_e has a "Silent" flag, but "These options only apply to saving to native SOLIDWORKS file formats." A dialog has to be expected (6.7).
- **STEP settings are the user's own, for the whole program** (https://help.solidworks.com/2026/English/api/swconst/filesaveasstepoptions.htm , https://help.solidworks.com/2026/English/SolidWorks/sldworks/HIDD_EXPORT_OPTIONS_STEP.htm ). The first version only reads them and refuses what does not fit, instead of changing and restoring them:

| Setting | Needed | Why |
|---|---|---|
| Output as | Solid/Surface geometry | Wireframe "Exports the edges and vertices only to the STEP file." |
| Export assembly components as separate STEP files | off | the study reads one file |
| Output coordinate system | "-- default --" | then "no transformation matrix is applied"; any other would move the part away from the faces the session reports |
| Split periodic faces | either | "Splits periodic faces, such as cylindrical faces, into two."; the face map (6.5) takes both |
| Export face/edge properties | either | names do not arrive in Gmsh, see 6.4 |

- An export can end with errors inside: "The STEP export action completes even if the translation encounters serious errors." (an .err file beside it). Hence the check of volume, area, centre and counts (S4).
- **STEP or Parasolid?** STEP. The pinned Gmsh reads STEP through OpenCASCADE; its manual (https://gmsh.info/doc/texinfo/gmsh.html ) does not mention Parasolid.
- **Licence level:** the table of file formats (https://help.solidworks.com/2026/English/SolidWorks/sldworks/c_import_export_file_information.htm ) names a level only for CATIA V5 and says for STEP "You can import from or export to STEP Application" Protocols, and Parasolid likewise. A page that names the lowest level for STEP export was not found: NOT CONFIRMED. API:ISldWorks~GetCurrentLicenseType tells the level (ENUM:swLicenseType_e), for messages only.

### 6.4 How a face keeps its identity

| Way | What the source says | Verdict |
|---|---|---|
| **Persistent reference**, API:IModelDocExtension~GetPersistReference3 and ~GetObjectByPersistReference3 | "It is portable and can be saved within the model or in other places." The bytes may change "possibly from rebuild to rebuild", "but their usage in finding the correct entity will be consistent across rebuilds and SOLIDWORKS releases." States: found, invalid, suppressed, deleted (ENUM:swPersistReferencedObjectStates_e) | **witness 1.** Kept in the study file. Never compared as bytes: API:IModelDocExtension~IsSamePersistentID |
| Tracking ID | "both faces inherit the tracking ID of the original face" after a split, but "The lifetime of a tracking ID is from the time of its creation until a rebuild of the model." (GUIDE:OVERVIEW/Tracking_IDs.htm) | no: gone after the rebuild. The same page on splits: "while attributes, persistent IDs, and safe entities do not". So a cut face needs R3 |
| Safe entity, API:IEntity~GetSafeEntity | it "continues to be valid after rebuilds", but the property "does not persist from session to session" | no |
| Face ID, API:IFace2~GetFaceId | "face IDs are removed whenever the document is rebuilt" | no |
| Entity name, API:IPartDoc~SetEntityName, ~DeleteEntityName | the name is set in the user's part, and "Deleting an entity name can cause references to fail." | no: it would change the user's model |
| Face names in STEP | written or not: NOT CONFIRMED. In any case they do not arrive: Gmsh 4.15.2 returned an empty name for all faces of a STEP file whose text carries `ADVANCED_FACE('FACE_n',...)`; only the names of solids came through (my calc, 0.3 s) | no with the pinned Gmsh |
| **Fingerprint**, modules/cadmap.py with R1-R3 | geometry only | **witness 2** |

### 6.5 From a SOLIDWORKS face to the face in the STEP file

Five or more points inside each STEP face (from the mesher's picking triangles) are given to `GetClosestPointOn` of the candidate faces (same surface type). A STEP face belongs to the SOLIDWORKS face on which **all** its points lie, within 0.001 mm (S5). Each STEP face must find exactly one partner and each SOLIDWORKS face at least one (two when periodic faces were split). Anything else: the export is refused. This needs no names and does not depend on any order.

### 6.6 A changed dimension comes back with the loads kept

1. The user changes a dimension and rebuilds. The helper sees a new update stamp: it "is incremented for model state changes (i.e., suppress or unsuppress, configuration changes, feature changes, etc.) and for geometric changes (i.e., anything that requires a rebuild)" and not for colours (API:IModelDoc2~GetUpdateStamp).
2. The state is checked (6.7), the part is exported and compared (S4), the file goes through Stage 1.
3. Every picked face is looked up twice: persistent reference, then 6.5, against the fingerprint with R1-R3. Same answer: kept. Different, cut, or not found by one of them: asked.
4. Values, units and directions stay. The user is told what a changed area means: a force keeps its total, a pressure keeps its value (*Force 1000 N: area 100 -> 120 mm², 10 -> 8.33 MPa*).
5. Old results are marked as belonging to the old geometry.

**Design studies over a CAD dimension** would change the user's model: API:IDimension~SetSystemValue3 and API:IModelDoc2~EditRebuild3 (it "only works in-context of the active document"). SetSystemValue3 even warns: "This method allows you to change the value of a read-only dimension." Only after an explicit yes for this one study, on the user's saved part, with the old value written to a file first and put back at the end, also after a failure. Driven or read-only dimensions and read-only documents are refused. Later version.

### 6.7 Noticing changes, and what can go wrong

**Events or looking?**
- There are events for rebuilt, saved, configuration changed and closed: API:DPartDocEvents_RegenPostNotify2EventHandler, API:DPartDocEvents_FileSavePostNotifyEventHandler, API:DPartDocEvents_ActiveConfigChangePostNotifyEventHandler, API:DPartDocEvents_DestroyNotify2EventHandler.
- The dimension event is only "Fired when a dimension is changed through the Dimension dialog." (API:DPartDocEvents_DimensionChangeNotifyEventHandler), so not for equations or other programs.
- Events in pywin32 need the wrapper made from the type library: "no makepy support - try and build it" (`DispatchWithEvents`, https://raw.githubusercontent.com/mhammond/pywin32/main/com/win32com/client/__init__.py ).
- **Recommended: look every 2 s** at document path, configuration and update stamp while a linked study is in front and no run is going. It is one mechanism and needs no wrapper. A change that is made and undone between two looks does not matter: what counts is the state that is exported.

| Case | How it is noticed | What the program does |
|---|---|---|
| SOLIDWORKS not running | `GetActiveObject` fails, 0x800401E3 (my calc) | says so; does not start it |
| SOLIDWORKS runs as administrator, the program does not (or the other way round) | the same error, but a process of that name exists | names the cause: start both the same way |
| Two or more sessions | table entries by process number | the user chooses; the choice is kept by process number |
| Session busy, or a dialog is open | 0x80010001 "Call was rejected by callee." or 0x8001010A (https://learn.microsoft.com/en-us/windows/win32/com/com-error-codes-3 ); a program may answer so "when it is in a user-controlled modal state" (https://learn.microsoft.com/en-us/windows/win32/api/objidl/nf-objidl-imessagefilter-handleincomingcall ) | tries again for 10 s, then: *SOLIDWORKS is busy or shows a dialog - finish it there* |
| A call never returns | the helper gives no sign for 60 s, or the user presses Stop | the helper is ended; the study stays as it was; nothing is done to SOLIDWORKS. (`CoCancelCall` only "Requests cancellation", https://learn.microsoft.com/en-us/windows/win32/api/combaseapi/nf-combaseapi-cocancelcall ) |
| Session closed or crashed | 0x800706BA (my calc), 0x80010108 | the link is off; the last exported file stays usable |
| Not a part, never saved, view-only | type, empty path, IsOpenedViewOnly | refused with the reason |
| Rebuild needed, rebuild errors, rolled back, sketch or command open | NeedsRebuild2, GetWhatsWrongCount, IsRolledBack, ActiveSketch, GetRunningCommandInfo | refused: *finish or rebuild in SOLIDWORKS first*. The program does not rebuild by itself |
| Read-only document | IsOpenedReadOnly | reading and exporting: yes; changing a dimension: refused |
| Assembly with lightweight or suppressed parts | API:IAssemblyDoc~GetLightWeightComponentCount, API:IComponent2~GetSuppression2 : "lightweight and suppressed components contain only a small subset of data compared to a fully resolved component" | first version: parts only; assemblies through the file link |
| Session connected to 3DEXPERIENCE | API:ISldWorks~ApplicationType ; "some SOLIDWORKS APIs have been added, changed, or discontinued" (GUIDE:Overview/SOLIDWORKS_Connected.htm) | refused until tested |
| Older version | API:ISldWorks~RevisionNumber , "13.0.0" = 2005, one more per year, so 28 = 2020, 34 = 2026 (my calc) | below 29 (SOLIDWORKS 2021): refused. The youngest calls used are of 2020 (SP02 and SP3.1) |

### 6.8 Trial with a stand-in instead of SOLIDWORKS (my calc)

Two Python processes with pywin32 312: one registered an object under a throw-away class number in the running object table (nothing in the registry), the other attached to it. Two runs, 11 s and 6 s. This shows how pywin32 and COM behave, not how SOLIDWORKS does.

| Tried | Result |
|---|---|
| attach to the running object | 0.16 s |
| nothing registered | 0x800401E3 "Operation unavailable" |
| a result that is an array of numbers | arrives as a tuple |
| a byte array (as a persistent reference) | arrives as `memoryview`; `bytes(x)` is stored; given back as `bytes` it was found |
| an out parameter (the state of a persistent reference) | works with `VARIANT(pythoncom.VT_BYREF \| pythoncom.VT_I4, 0)` |
| the session refuses calls through its message filter (retry later, or rejected) | 0x80010001 in both cases; asked again every 0.05 s, accepted as soon as the session was free |
| **the same through pywin32's late-bound object, first use of a name** | **`AttributeError`**, as if the method did not exist: `dynamic.py` ignores every COM error while it looks a name up ("No prop by that name", https://raw.githubusercontent.com/mhammond/pywin32/main/com/win32com/client/dynamic.py ) |
| a helper stuck in a call of 4 s | ended in 13 ms; the session's process went on, and answered the next caller when it was free |
| session ended | 0x800706BA "The RPC server is unavailable." |

Rules from it:
- The helper calls through the raw interface (`GetIDsOfNames`, `Invoke`) in one small function that keeps the error code and tries again while busy. pywin32 has no message filter of its own (none in PythonCOM.cpp or its function list), so the retry has to be written.
- Even late-bound use makes an empty `gen_py` folder in the user's temp folder (two files, 186 bytes). Harmless.

### 6.9 Selecting and showing

- The user's selection in SOLIDWORKS as input: API:ISelectionMgr~GetSelectedObjectCount2, ~GetSelectedObjectType3 (faces = 2, ENUM:swSelectType_e), ~GetSelectedObject6. Good: the user picks where the part is drawn best.
- Showing which faces carry a load: API:IFace2~Highlight, "Highlighting remains in effect until the model is rebuilt or redrawn." It "is not supported for faces obtained from reference surface bodies". The page does not say whether it touches the selection; S8 checks that.
- Not API:IModelDocExtension~SelectByID2 with a point. Its page: "If your application already has an object handle (for example, IFace2), use the appropriate Select method to select the item directly using its handle." That is API:IEntity~Select4.

## 7. Testing

| Where | What |
|---|---|
| GitHub (.github/workflows/short-tests.yml, Windows runners: 4 processors, 16 GB, https://docs.github.com/en/actions/reference/runners/github-hosted-runners ) | P1-P8, S1-S3, and S7 against the stand-in: a second Python process with the few calls of 6.2-6.6, answering from a real part built with OpenCASCADE. It can be busy, hang, vanish, show a dialog, or give a wrong volume on request |
| A PC with SOLIDWORKS, by hand or at night | S4-S8. The tester opens the part; the test attaches, and never starts or closes a session. Without SOLIDWORKS: SKIPPED with the reason, as tests/ci/split.py already does for two tests |

- The stand-in must not be more generous than the real thing: its calls are listed once, with their number of parameters, and the helper's code and the stand-in are both checked against that list (the idea of `create_autospec`, https://docs.python.org/3/library/unittest.mock.html : "This ensures that your mocks will fail in the same way as your production code if they are used incorrectly"). The night test compares the list with the real session.
- What GitHub cannot show: the mix of an elevated and a normal process. Its machines "are configured to run as administrators with User Account Control (UAC) disabled."

---

# Close

## 8. Recommended approach, and why the two checks are independent

Order: gaps 1-4 of section 1.2, then the moves of 3.9, the interface (P1-P8), the file link (S1-S3), the question to the vendor, and only with a yes the live link (S4-S8).

| Output | First check | Second check | Why independent |
|---|---|---|---|
| Displacements, stresses, frequencies, temperatures of a scripted study | CalculiX | scikit-fem or FEniCSx (and Elmer, Kratos where they can) | separate codes with their own elements and equation solvers, as in the window; in the tests also a closed form |
| The interface itself | the closed form (P1) | the same study run by the window (P2) | a formula knows nothing of the program; the window is the way that users have checked |
| A face kept after a file change (Stage 1) | fingerprint with R1-R3 | the picking rule stored with the study, or the user's answer | measured shape against stated intention. In the tests: the right answer is known by construction |
| A face kept in the live link (Stage 2) | persistent reference | fingerprint with R1-R3 | history of the model without shape, against shape without history. They fail in different ways: a persistent reference does not pass to the pieces of a cut face; a doubled pitch deceives the fingerprint |
| The exported shape (Stage 2) | SOLIDWORKS mass properties | OpenCASCADE's integrals of the STEP file (`mass_props_array` in core/mesher.py) | two geometry kernels. OpenCASCADE met the closed forms of six bodies to 3e-16 (my calc, below) |

Reference bodies for S4, closed form and what OpenCASCADE (Gmsh 4.15.2, no mesh, 0.11 s) gave, equal in all digits shown (my calc):

| Body (mm) | Volume mm³ | Surface mm² |
|---|---|---|
| box 60 x 40 x 20 | 48000 | 8800 |
| plate 100 x 60 x 10, hole Ø 12 through | 60000 - 360π = 58869.026645 | 15350.796447 |
| cylinder r 10, h 40 | 4000π = 12566.370614 | 1000π = 3141.592654 |
| cone frustum r 20 / 10, h 30 | 7000π = 21991.148575 | 4551.172807 |
| sphere r 15 | 4500π = 14137.166941 | 900π = 2827.433388 |
| torus R 30, r 8 | 3840π² = 37899.280900 | 960π² = 9474.820225 |

## 9. Benchmarks, with limits fixed on 2026-12-25

A limit that is missed is a finding. It is not widened.

**Python interface**

| | Benchmark | Reference | Limit | Reason |
|---|---|---|---|---|
| P1 | Bar 100 x 10 x 10 mm in tension, built, solved and read by a script: E 200 GPa, ν 0.3, 1000 N on one end, rollers on the opposite end and on two sides; all solvers | σ = F/A = 10 MPa; u = FL/(EA) = 0.005 mm; sides νσb/E = 0.00015 mm; largest displacement 0.00500449798 mm; reaction 1000 N (my calc) | 1e-5 relative on displacement and reaction, 1e-3 on von Mises at every node; verdict `verified` | note 1 |
| P2 | Three studies (static with force and pressure, frequency, thermal) once by script, once by the window | each other | mesh arrays byte-identical; every key output of every solver within 2e-6; same status, same list of issues | same code, same input. tests/bench_determinism.py already demands byte-identical meshes. One unit in CalculiX's seventh digit is at most 1e-6 of the value; two are allowed |
| P3 | Study by script, saved, read by the program, saved again; also window to script | the record itself | 0 differences | JSON keeps a double exactly: 200 000 random ones came back unchanged (my calc) |
| P4 | Every example of the guide runs | its printed output and closed forms | blocks in the guide = blocks run = blocks passed; numbers to the printed digits | the acceptance rule of F9; a digit that is printed is a promise |
| P5 | Picking rules on six own parts, among them a hole pattern, a stepped shaft, an assembly of three blocks | the faces known by construction | the exact set every time; every empty, ambiguous or wrongly counted pick raises | a pick is right or wrong, nothing in between |
| P6 | Refusals: every case the window refuses | the window's texts | the same texts; no solver process started | otherwise a script could run what the window forbids |
| P7 | Command line: one study for each exit code 0-7, from `python.exe` and from the release | table 3.6 | exact code; the JSON verdict equals the object's | others build on the code |
| P8 | Two studies in two threads; one stopped; the same folder twice | the same studies run alone | outputs as P2; the other one finishes `verified`; the second use of a folder is refused; no child process left | a run must not see another run |

Note 1, the limits of P1. The displacement is linear in x, y and z, so every mesh of quadratic elements holds it exactly; what is left is rounding.
- Displacement and reaction: five solvers on one mesh differ by 2.5e-7 (a saved run of tests/check_sweep.py W1); CalculiX prints 7 digits. 1e-5 is 40 times that and 2000 times below the study's own 2 %.
- Stress: the program derives it from the printed displacements (`stress.nodal_stress`). With 7 digits it moves by at most 2.7e-5 in regular tetrahedra of 2.5 mm and by 2.3e-4 in ones pressed to a tenth of their height (3000 random positions each, my calc). 1e-3 is four times the worse one.

**File link (Stage 1)**

| | Benchmark | Reference | Limit | Reason |
|---|---|---|---|---|
| S1 | Faces and bodies kept: the eight changes of 5.3 plus a moved face, a mirrored part, two bodies in another order, a cut cylinder; real STEP files written with OpenCASCADE; one study of every kind that holds face or body numbers | known by construction | **0 wrong faces or bodies**; questions only in the cases marked beforehand as undecidable; loads, values and units unchanged; every lost face refuses the run | a wrong face is a wrong result with a green verdict: both solvers would agree on it |
| S2 | Dimension change to the result: bar of P1 saved again with 120 mm instead of 100 | u = 0.006 mm, largest displacement 0.00600374883 mm, σ = 10 MPa, reaction 1000 N (my calc) | as P1 | "dimension change keeps loads", with a number behind it |
| S3 | Files: written slowly in 200 pieces, replaced by delete and rename, locked, cut off, overwritten during a run, another unit | the complete file | 0 incomplete files read; the run uses one version throughout; 0 runs on a file that differs from the one shown | this is gap 1 of section 1.2 |

**Live link (Stage 2)**

| | Benchmark | Reference | Limit | Reason |
|---|---|---|---|---|
| S4 | Exported shape: the six bodies above and a two-body part | closed form, and SOLIDWORKS against OpenCASCADE | volume and surface 1e-4 relative; centre 1e-4 of the diagonal; number of bodies exact; faces exact apart from split periodic ones | one hundredth of the program's tightest verdict limit (1 %, `solvers.TOL`): the export must not eat into it |
| S5 | Face map and identity: the changes of S1 made in SOLIDWORKS | known by construction | every STEP face has exactly one partner, all its sample points within 0.001 mm; **0 wrong faces**; a difference between the two witnesses is always asked | 0.001 mm is a tenth of the narrowest strip that the mesher keeps (`SLIVER_WIDTH_MM` = 0.01): so near to one face, a point cannot belong to a parallel neighbour |
| S6 | Link against hand work: the same state saved as STEP by hand, same study | the study on the hand-made file | P2's limits when the mesh arrays are equal; otherwise 0.5 % on every key output, both `verified` | two exports may list faces in another order, which changes the mesh, not the shape; 0.5 % is a quarter of the static limit |
| S7 | Every row of the table in 6.7, against the stand-in (GitHub) and, where it can be brought about, for real | the row | the message of that row; the study's record unchanged; the window never pauses for 2 s; helper gone within 2 s of Stop | 2 s is what the program's own window tests demand (tests/ci/split.py: gui_smoke_robust, gui_smoke_electronics); Windows calls a window hung after 5 s (https://learn.microsoft.com/en-us/windows/win32/api/winuser/nf-winuser-ishungappwindow ) |
| S8 | The user's session before and after ten exports, each with highlighted faces: active document, configuration, open documents, selection, STEP settings, update stamp, process number, unsaved flag | itself | 0 differences | the session belongs to the user. Whether an export alone sets the unsaved flag is NOT CONFIRMED; if it does, S8 fails and the finding is reported, not hidden |

## 10. Inputs the user must give

- **Script:** CAD file (with the unit for STL and BREP), study type, a library material or E, ν and density with units in the names, fixtures, loads with direction, every pick with its expected number of faces. Optional: element size, folder, solvers to leave out.
- **File link:** the file; an answer for each face that is asked about; one confirmation for moved or resized faces.
- **Live link:** which session when there are several; consent to link this study to this document; a rebuilt model without errors, in the configuration that is meant; the STEP settings of 6.3; for a design study over a dimension, an explicit yes each time.

## 11. Cases to refuse, with a reason in the window (and as an exception)

1. A pick with another number of faces than expected; a point on an edge.
2. Any study with issues, by script as in the window. A wish for a looser limit: there is no such argument.
3. STL or BREP without a unit; a study file of a newer format; a folder in use by another run.
4. A changed CAD file until its faces are settled: lost, cut, one of several equal ones, or the two witnesses differ.
5. An incomplete or locked CAD file; a file that changed since it was shown.
6. Live link: everything in 6.7 marked as refused; wireframe or split-file export settings; an export whose volume, area, centre or counts do not fit; versions before SOLIDWORKS 2021.
7. .sldprt / .sldasm files without SOLIDWORKS: no free reader may be shipped (4.3). As today: save as STEP.
8. Starting or closing SOLIDWORKS, saving or rebuilding the user's model, writing names or attributes into it: never.

## 12. Licences of everything proposed

| Part | Licence | Fits a public GPL-3.0 program? |
|---|---|---|
| Python standard library (doctest, unittest.mock, inspect, argparse) | part of Python, already shipped | yes, nothing new |
| pywin32 312 | PSF (https://pypi.org/pypi/pywin32/json ); in THIRD_PARTY_NOTICES.md | yes, already there |
| typing_extensions 4.16.0, Pint 0.26.2 | PSF-2.0, BSD-3-Clause; in THIRD_PARTY_NOTICES.md | yes, already there |
| Gmsh 4.15.2 with OpenCASCADE | GPL-2.0-or-later; in THIRD_PARTY_NOTICES.md | yes, already there |
| comtypes 1.5.1 | MIT (https://pypi.org/pypi/comtypes/json ) | would fit; not needed |
| SOLIDWORKS interop assemblies, type libraries, examples | the vendor's | not shipped, not needed (4.3) |
| SOLIDWORKS Document Manager | personal key that may not be passed on | **no**; alternative: STEP |
| SimScale SDK, PyAnsys | MIT; MIT or Apache-2.0; both serve paid products | ideas only, no code |
| FreeCAD (possible first partner of a live link, 13.5) | LGPL-2.1 (https://raw.githubusercontent.com/FreeCAD/FreeCAD/main/LICENSE ) | yes; it would run as the user's own program |

SolverStudio would talk to SOLIDWORKS as to a separate program, in another process, and would ship none of it. The LICENSE file (GPL-3.0, sections 1 and 5) speaks of "separate and independent works"; the FSF's own explanations could not be opened (Appendix A).

## 13. Open questions

1. **For the owner:** send 4.4 to the vendor? Without an answer Stage 2 stays closed, and F9's second half is delivered as the file link.
2. **For the owner:** should the letter also cover the reader of an installed material library (4.4, item 4)? Recommended: yes.
3. Scope of interface 0.1: static, frequency and thermal first (P1-P8), then one study type at a time with its own example? Recommended: yes.
4. R2 asks also when a whole pattern has moved a little and nothing else is possible (3 mm in 5.3). Should such a move be offered as one question for the whole group? Recommended: one question, both patterns drawn.
5. A live link to FreeCAD first: free, scriptable, and testable on GitHub from the changed dimension to the verdict. It would prove 6.5 and 6.6 without the licence question. Worth a trial before Stage 2?
6. May a design study change a dimension in the user's model at all, or only in a copy that the user opens? Recommended: only in a copy.

---

## Appendix A. Not confirmed, and sources that could not be read

**NOT CONFIRMED**
- Whether the partner programme takes a free GPL project without a company, and its fee.
- The lowest SOLIDWORKS licence level that exports STEP or Parasolid; limits of the Maker and student versions.
- Whether SOLIDWORKS writes face names into STEP. One unanswered forum question of January 2018 (https://3dswym.3dexperience.3ds.com/question/solidworks-user-forum/do-the-change-of-the-name-of-a-face-by-entity-property-generate-a-shell-instead-of-a-solid-once-it-is-exported-as-step-file_7YUgPCm8TIqC8Spg2SpKNg ) reports that parts arrived as shells after faces had been named; one more reason not to write names.
- What a persistent reference returns after its face was cut in two: one piece, or "deleted".
- How a real SOLIDWORKS behaves with pywin32 for persistent references, out parameters and refused calls. 6.8 was a stand-in.
- Whether an export changes the unsaved flag or the undo list; whether a STEP export opens a dialog in some version.
- Why the live export of the program was unreliable before 2026-12-10.
- Whether the running object table works for two processes of a GitHub job in the same way as in a normal Windows session.
- How R1-R3 do on real CAD files: tried on hand-made fingerprints only.
- Gap 1 of section 1.2: read in the code, not run.

**Could not be read**
- gnu.org (GPL questions and answers): time-outs with curl and WebFetch.
- wiki.freecad.org and gitlab.onelab.info (Gmsh change list): bot checks, not circumvented. FreeCAD's public documentation source on GitHub was read instead.
- solidworks.com: partner questionnaire, questions page and Research Associate page (connection failures); the levels page was read.
- simscale.com forum: empty answer.
- help.solidworks.com: the pages on lightweight components, large design review and exporting multibody parts came without text; the API pages were read instead.
- comtypes: the page on threading is only a heading.

## Appendix B. Trials made for this file (my calc), 2026-12-25

All in scratch scripts with the program's Python environment; none in the repository.
- `cadmap.match_faces`, `remap`, `used_faces`, `lost_issues` on hand-made fingerprints: 1.2 (gaps 2 and 4), 5.3.
- Gmsh 4.15.2 without a mesh: face names in STEP (0.3 s), exact face data after a STEP import (0.24 s), volumes and surfaces of six bodies (0.11 s).
- Stand-in for a CAD session in the running object table: 6.8 (11 s and 6 s).
- JSON round trip of 200 000 random doubles: none changed.
- `stress.nodal_stress` on single 10-node tetrahedra with the bar's displacements rounded to 7 digits: note 1 of section 9.
- Read from a result saved on 2026-12-24 by tests/check_sweep.py (W1, cantilever, 100 N, five solvers): largest displacement 0.2005218166 (CalculiX), 0.2005218662 (Elmer), 0.2005218619 (FEniCSx), 0.2005218617 (Kratos), 0.2005218619 mm (scikit-fem): spread 2.5e-7; reactions 100 N: spread 2.1e-7.
