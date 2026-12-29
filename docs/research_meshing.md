# Better meshing: automatic hexahedra, wall layers, CAD repair, adaptive remeshing (research, source-checked)

Compiled 2026-12-25 for the SolverStudio items F4 and P5 of docs/PLAN_2026-12-24.md: more automatic hexahedra on CAD
parts, wall layers for flow on any part, repair of bad CAD, adaptive remeshing. Research only: none of the program's
meshers, solvers or tests was run for it.
Read again against its sources on 2026-12-25 by somebody else than the author. What was wrong is corrected in the text
and listed at the end ("Corrected on check").

**Rules used in this file** (same as docs/research_closeout_structural.md)
- Every number, formula and claim about an outside tool was read from the source URL given next to it, opened on
  2026-12-24 or 2026-12-25 (curl with a generic user agent, pdftotext for PDFs). Tables or curves that a source prints
  only as a picture were opened and read; they are marked "(image)" or "(read by eye)".
- Text in "double quotes" is quoted as the source writes it.
- Values I computed myself are marked **(my calc)**; the formulas are in Appendix B.
- What no opened source confirms is marked **NOT CONFIRMED**. What follows from the sources but was never tried in this
  program is marked **NOT TESTED**.
- Statements about this program come from its own files, named next to them. Paths that start with core/ or modules/ are
  inside solverstudio/.
- Only public pages and free documents were used. Sources that could not be read are listed in Appendix A.

**Result in short**
1. **Hexahedra.** gmsh 5.0.0 (December 18, 2026) recognises swept bodies by their geometry. That fills the hole between
   the program's two routes (mapped blocks; split tetrahedra). Its binaries are AGPL-3.0-or-later and one week old, so
   it should first run only in the separate hexahedra process, next to gmsh 4.15.2, from a folder of its own: both
   versions are the same Python package.
2. **No free tool makes good hexahedra of any part**, and published tests find 10-node tetrahedra as good on general
   parts. Hexahedra stay an option for swept and layered parts and serve as a second, different discretisation.
3. **cfMesh is already here**: its programs are inside the program's own OpenFOAM v2412 Windows pack. The plan listed it
   as unconfirmed. It is a second layer mesher that shares no layer code with snappyHexMesh.
4. **Two settings decide about thin layers**, and the program sets neither. Without `nRelaxedIter` the relaxed quality
   limits are never used: a candidate for the poor coverage (41 %) on the plate, not a proven cause. And the standard
   limit `minDeterminant` 0.001 takes away the layers of every wall cell flatter than about 1 : 160 (2.1). A
   wall-resolved mesh of a larger part is made of such cells.
5. **SU2 cannot read the polyhedra** of snappyHexMesh or cfMesh. Its layer mesh has to be gmsh prisms and tetrahedra.
   That makes the flow check independent in the mesh as well as in the solver.
6. **CAD repair**: gmsh's `healShapes` sews and cleans, but reports only counts and area. Volume, distance moved and
   self-intersections must be measured by the program. OpenCASCADE's ordinary validity check is not enough. **The
   version in use (4.15.2) does not do what the new manual says**: its default call turns a healthy file with two
   bodies, a ball or a cone into loose faces (3.1).
7. **Mmg has Windows builds** (the plan said none): the `mmgpy` wheel and conda-forge `mmgsuite`. ParMmg has none.
8. **Exact energies** for the corner benchmarks were computed twice and agree. One published reference value (plate with
   a hole) does not fit its own data by a factor of ten and must not be used as printed.
9. **The error that the adaptive loop shows is about 1.7 times the true one** on the elastic corner (4.2). Benchmark A6
   cannot pass before the estimate itself is changed. Three of the exact cases need loads that vary over a face, which
   the program does not have (4.4).

---

## 0. What the program does today (read from the code)

| Area | Today | Where |
|---|---|---|
| Hexahedra | 27-node bricks, two routes: "structured" only if every body has six faces with four edges each; otherwise each tetrahedron is split into four bricks. No recognition of swept bodies. Any folded curved brick stops the run | core/hexmesh.py |
| Solvers for them | CalculiX (as 20-node C3D20 / DC3D20) and FEniCSx (Q2) | modules/structural/calculix_hex.py, README |
| Wedges, pyramids | no solid-mesh writer takes them | search of the code |
| Tetrahedra | gmsh 4.15.2, HXT, one thread (so meshes repeat exactly) | core/mesher.py |
| CAD repair (new on 2026-12-25) | loose faces are sewn by `healShapes` at 0.0001, then 0.001, then 0.01 mm and made into bodies and cavities; open shells, edges of more than two faces and an area change above 0.1 % are refused with the place. Faces narrower than 0.01 mm are removed by OpenCASCADE defeaturing, with the change of volume; faces the kernel had to leave are named. An STL must be closed and manifold. **Not looked for: self-intersections, distance moved** | core/cadfile.py |
| Adaptive refinement | static and fatigue studies on tetrahedra only, no temperature or pressure field; Zienkiewicz-Zhu type estimate from node-averaged stress, taken at the element corners as ds : ds / E (isotropic parts); at most 4 x finer per pass and 32 x in all; at most 300,000 elements; size field given to gmsh | modules/structural/adapt.py, README |
| Loads a test could use | force, pressure and heat flux are uniform over a face; none varies with position | modules/structural/model.py |
| Wall layers | snappyHexMesh only, 0 layers by default; y+ window 30 to 300; the run notes read y+ and the mesher's own layer table | flowstudio/case.py, checks.py |
| Turbulent gas | switched off: layers "on only 41 % of the plate" and "54 inverted cells (skewness ~1100)" | README, flowstudio/gas.py |
| Wall-resolved plate | one structured grid for OpenFOAM and SU2 | flowstudio/plate2d.py |

---

## 1. Automatic hexahedra on CAD parts

### 1.1 What gmsh can do

Sources: manual of gmsh 5.0.0 https://gmsh.info/doc/texinfo/gmsh.html ; changelog https://gmsh.info/CHANGELOG.txt ;
source code https://gmsh.info/src/gmsh-5.0.0-source.tgz (read, not built).

| Function | What it gives | State |
|---|---|---|
| `setTransfiniteAutomatic` | mapped meshes on quadrangular surfaces and six-sided volumes | in 4.15.2; the program has its own test for the same shapes |
| `setExtrudedAutomatic`, command line `-autoextrude` | recognises volumes "that are sweeps of one of their surfaces to another one" and meshes them in layers | **new in 5.0.0** |
| `Mesh.SubdivisionAlgorithm` | "All meshes can be subdivided to generate fully quadrangular or fully hexahedral meshes" | in use (split route) |
| `Mesh.Algorithm3D = 9` (R-tree) with `-hybrid` | "a hex-dominant mesh with prisms, pyramids and trihedra"; the options are marked "(experimental)" | not usable: no solver writer here takes these cells |
| quasi-structured quadrangles | surfaces only (source faces of a sweep) | algorithm 11 since 4.9.0; replaced by a "new quadrangle optimizer" in 5.0.0 |
| HXT, Parallel Delaunay | tetrahedra only | HXT in use; Parallel Delaunay is the default in 5.0.0 |

The sweep rule in the manual: "volumes whose other surfaces all have 4 sides, joining a part of the boundary of the
first surface (the source) to a part of the boundary of the second (the target), whatever the motion between them
(translation, rotation, twist, scaling or any deformation)." Side surfaces "can also be cut along the sweep by
sections". "If recombine is set, the layers are made of prisms or hexahedra", and the function returns the tags of the
volumes it meshed, so the program can tell the user which bodies were swept.

Five traps:
- Bricks come only from quadrilaterals. If the source face keeps one triangle, that column becomes wedges, which no
  writer here accepts. The source face needs a full-quad recombination (`Mesh.RecombinationAlgorithm` 2 or 3).
- A sweep between a long and a very short side is still used if there is no better one, although "the elements fold on
  the thin side" (source GModelAutoExtrude.cpp; short means less than a tenth). H2 has to catch it.
- 4.15.2 and 5.0.0 cannot be installed side by side: same package, same module name `gmsh`. 5.0.0 needs a folder of its
  own that only the hexahedra child process has on its path. NOT TESTED.
- A recombined volume next to one that is not recombined "leads to a non-conforming mesh on their common surfaces,
  without any warning". The program must count unmatched faces itself (benchmark H5).
- The function's example script (extrude_automatic.py) says a sphere "is not a sweep". "Volumes that are not sweeps are
  left to the 3D mesh algorithm", so a mixed result is possible and must be refused or split as a whole.

### 1.2 Hex-dominant and body-fitted cartesian meshers

| Mesher | Cells | Licence | Windows | For stress? |
|---|---|---|---|---|
| cfMesh `cartesianMesh` | "predominantly hexahedral cells with polyhedra in the transition regions between the cells of different size" (guide v1.1) | "licensed under GPL" (guide) | yes: in the program's OpenFOAM v2412 pack | **no**: polyhedra |
| snappyHexMesh | "hexahedra (hex) and split-hexahedra (split-hex)" (user guide 4.4) | "OpenFOAM is distributed under the GPL v3 licence" | yes: same pack | **no**: hanging faces |
| classy_blocks 1.12.2 | blocks written by hand in Python | MIT | pure Python | only where a user builds the blocks; not automatic |
| Feature-Preserving-Octree-Hex-Meshing | all-hex research code | **none stated**, last change 2021 | own build | cannot be used without a licence |
| robust_hex_dominant_meshing | hex-dominant research code | MIT | own build (Visual Studio 2015 project) | mixed cells; not proposed |
| MeshGems, Cubit / Coreform | professional products (named so in the two papers of 1.3) | commercial; prices not looked up | - | excluded by the house rule on paid tools |

URLs:
- cfMesh guide v1.1: https://cfmesh.com/wp-content/uploads/2015/09/User_Guide-cfMesh_v1.1.pdf
- snappyHexMesh:
  https://www.openfoam.com/documentation/user-guide/4-mesh-generation-and-conversion/4.4-mesh-generation-with-the-snappyhexmesh-utility
- OpenFOAM licence: https://www.openfoam.com/documentation/licencing
- classy_blocks: https://pypi.org/pypi/classy-blocks/json
- https://github.com/gaoxifeng/Feature-Preserving-Octree-Hex-Meshing
- https://github.com/gaoxifeng/robust_hex_dominant_meshing

### 1.3 Are hexahedra worth it?

- Schneider et al., ACM TOG 2022, https://arxiv.org/pdf/1903.09332 : "while linear tetrahedral elements perform poorly,
  quadratic tetrahedral elements perform equally well or outperform hexahedral elements for our set of problems and
  currently available mesh generation algorithms". For the five elliptic problems they tested, tetrahedral meshes with
  quadratic elements "are a good choice for a "black-box" analysis pipeline".
- The same paper counted broken hexahedra: a commercial mesher gave "577 (18.0%) meshes with at least one invalid
  element" on its Thingi10K set, and "8 (3.4%)" of 237 HexaLab research meshes held an inverted element.
- Survey, Pietroni et al., https://arxiv.org/pdf/2202.12670 : "Automatic methods for all-hex meshing are only applicable
  to a subset of all the possible inputs." Industry relies "on manual block decomposition and automatic sweeping as a
  workhorse for hex mesh generation in commercial software".
- CalculiX manual (2.7), 10-node tetrahedron: "a good general purpose element, although the C3D20R element yields still
  better results for the same number of degrees of freedom"
  (https://web.mit.edu/calculix_v2.7/CalculiX/ccx_2.7/doc/ccx/node33.html).
- Quality scale: the Verdict manual gives an acceptable scaled Jacobian of [0.5, 1] for hexahedra and [0.3, 1] for
  quadrilaterals (https://coreform.com/papers/verdict_quality_library.pdf).

So the honest message in the window is: "Bricks are offered for parts that can be swept. For other parts the 10-node
tetrahedra are the better choice."

### 1.4 Honest list: which parts can be meshed with bricks

| Part | Route | What to expect |
|---|---|---|
| Boxes, bars with a four-sided section, stacked blocks | mapped (today) | undistorted bricks |
| Plates and flanges with holes in one direction, sheet-metal blanks, profiles, straight or bent pipes, revolved rings, solid cylinders, lofts between two similar sections | sweep (gmsh 5) | all bricks if the source face is all quadrilaterals |
| Layers glued face to face | sweep or map per layer | conforming only if checked (H5) |
| Stepped shaft or hub with flange as one solid | not one sweep: the ring-shaped shoulder does not have four sides (my reading of the rule) | refused as a sweep; works if the user splits the solid in CAD |
| Holes in two directions, crossing pipes, rounded corners, ribs in two directions, castings | none | today's split route (valid, distorted) or, better, tetrahedra |
| STL parts | none: no CAD faces (gmsh 5 can recognise some, 3.3) | tetrahedra |
| Any part with snappyHexMesh or cfMesh | flow only | polyhedra or split cells |

### 1.5 If wedges are wanted later

CalculiX has a 15-node wedge: "The element behaves very well and is a good general purpose element"
(https://web.mit.edu/calculix_v2.7/CalculiX/ccx_2.7/doc/ccx/node35.html). DOLFINx lists `prism` and `pyramid` cell types
(https://docs.fenicsproject.org/dolfinx/v0.10.0/python/generated/dolfinx.mesh.html). Whether the DOLFINx 0.11.0 in the
Windows pack solves elasticity on meshes that mix bricks and wedges is **NOT CONFIRMED**. No pyramid element was found
in the CalculiX element list of version 2.7. Until both solvers take wedges, a swept body with one wedge is refused.

---

## 2. Wall layers for flow on any part

### 2.1 snappyHexMesh: controls that matter

Sources: https://doc.openfoam.com/2606/tools/pre-processing/mesh/generation/snappyhexmesh/layers/ (and the 2312 page);
OpenFOAM 13 guide https://doc.cfd.direct/openfoam/user-guide-v13/snappyhexmesh ; ESI code v2412
https://api.openfoam.com/2412/layerParameters_8C_source.html ; annotated dictionary and quality set in the pack
(`etc/caseDicts`). The proposals in the last column are **NOT TESTED**.

| Entry | Program today | What the source says | Proposal |
|---|---|---|---|
| `nRelaxedIter` and `relaxed {}` | **missing** | v2412 code: `nRelaxedIter_(labelMax)`, read only if present; OpenFOAM 13: "max number of iterations after which the controls in the relaxed sub dictionary of meshQuality are used (typically 20)" | 20, **together with** a block `relaxed { maxNonOrtho 75; minDeterminant 1e-6; }`. The set that the program includes for v2412 (`caseDicts/meshQualityDict`) has no `relaxed` block (only `meshQualityDict.cfg` has one), and the code reads it with `subDict`, which stops the run if it is missing |
| `minDeterminant` | the standard set's 0.001 | code of `checkCellDeterminant` (https://api.openfoam.com/2412/polyMeshGeometry_8C_source.html): 1 for a cube. A flat brick a x a x h has 27 (h/a)^2 / (1 + 2 h/a)^3, so every layer cell flatter than **1 : 161** counts as an error (my calc), and its layers are taken away (`checkAndUnmark`) | relaxed to 1e-6 (about 1 : 5,200), or wall cells kept below 160 h_1 |
| `minVol` | -1e30, set by the program for v2412 | v2412's set has 1e-13 m3, an absolute volume: a first cell of 0.00115 mm on 0.08 mm squares has 7e-15 m3 (my calc) | keep the program's value; do not take v2412's set as it is |
| Layer sizes | gas: absolute first layer, ratio 1.2; liquids: relative, last layer 0.5 of the wall cell | exactly 2 of 4 sizes may be given (OpenFOAM 13); last layer "0.3 - 0.5 leads to a smooth transition to volume mesh" | absolute first layer whenever the wall is resolved |
| `nRelaxIter` | 3 | "typcially 5" [sic] | 5 |
| `featureAngle` | 120 | "angle above which surface is not extruded"; ESI example 130 | 130 |
| `mergePatchFacesAngle` | not set, so it equals `featureAngle` (120) | "Merging multiple faces into one big face generally helps with layer addition"; "The default value is featureAngle"; example 45 | 45 |
| `maxThicknessToMedialRatio` | 0.3 | "reduce layer growth where ratio thickness to medial distance is large (typically 0.3)" | keep, and plan the total thickness below it (2.4) |
| `meshShrinker` | default (medial axis) | the default "is not very successful in adding layers at the corners when the mesh is coarser"; `displacementMotionSolver` "is capable to add layers even on coarser mesh" | second attempt, v2412 only |
| `minTetQuality` | the standard set's 1e-15 | comment in v2412's set: "-1e+30 (large negative) for best layer insertion" | third attempt; only if checkMesh then finds no negative volume |
| `nLayerIter` | 50 | "The mesher will exit if it reaches this number of iterations; possibly with an illegal mesh" | keep; always run checkMesh afterwards |

- The OpenFOAM 13 guide does not mention a choice of mesh shrinker; whether version 13 has one is **NOT CONFIRMED**.
- v2412 can also add "buffer layers" before snapping (`castellatedBufferLayer`), but they "do not (yet) take feature
  edges into account" (https://www.openfoam.com/news/main-news/openfoam-v2412/pre-processing).
- The layer table that snappyHexMesh prints gives the average number of layers per face and the reached thickness in
  percent. Both are plain averages over faces, not over area
  (https://api.openfoam.com/2412/snappyLayerDriver_8C_source.html). With the write flag `layerFields` it writes
  the fields `nSurfaceLayers` and `thicknessFraction` (same source), which is what an area-weighted measure needs.
- **Why 41 % on the plate is not established.** The gas route already uses an absolute first layer and a small minimum
  thickness, so relative sizing is not the reason there. The missing `nRelaxedIter`, the shrinker and the thin snapped
  slab are candidates. Try them one at a time. `minDeterminant` is not the reason: that plate's cells were 1 : 70.
- **What `minDeterminant` means for the benchmarks** (my calc, h1+ = 1): on NASA's plate (W4) the wall cells may be at
  most 0.00088 long, which is 2,280 cells along the plate; in the 20 mm pipe (W5) at most 1.6 mm at Re 37,700 and 0.8 mm
  at Re 83,000. Without the relaxed value W4 cannot be reached with a mesh of sensible size.

### 2.2 cfMesh

Source: user guide v1.1 (URL in 1.2). In the pack: `cartesianMesh`, `cartesian2DMesh`, `tetMesh`, `pMesh`,
`generateBoundaryLayers`, `refineWallLayer`, `improveMeshQuality`, `checkSurfaceMesh`, `surfaceFeatureEdges`.
- Needs only `surfaceFile` and `maxCellSize`. The input may be poor: "designed to be tolerant to poor quality input
  data, which does not need to be watertight". But "The user must define all sharp features transferred by the cfMesh
  prior to the meshing process", so the program must pass CAD edges on, as it does for snappyHexMesh.
- "By default, it generates one boundary layer, which can be further refined". Layers are extruded "from the boundary
  faces of the volume mesh towards the interior", then split: `nLayers`, `thicknessRatio`, `maxFirstLayerThickness`
  ("ensures that the thickness of the first boundary layer never exceeds the specified value"), `optimiseLayer`.
- Warning in the guide: "The above procedure does not guarantee inexistence of any negative volume cells in the boundary
  layer". By default it smooths until the volumes are positive (`untangleLayers`). checkMesh must confirm it.
- Expected strength (NOT TESTED): one layer everywhere, then divided, so coverage should be close to complete. Expected
  weakness: the thickness of that one layer follows the wall cell size, so many divisions are needed for y+ about 1.

### 2.3 gmsh prisms and tetrahedra (the mesh for SU2)

- SU2 reads "line, triangle, quadrilateral, tetrahedral, pyramid, prism, and hexahedral elements", no polyhedra
  (https://su2code.github.io/docs_v7/Mesh-File/). The pack also holds `gmshToFoam`, so one gmsh mesh can serve both.
- gmsh 4.15.2: `extrudeBoundaryLayer`. Limits in the manual: "a "simple" extrusion: no fans, no special treatments of
  reentrant corners"; "Topological boundary layers are only available with the built-in kernel" (an example applies them
  to the surfaces of a CAD pipe, another to a wing with a round tip). The `BoundaryLayer` size field "only works in 2D".
  Fit for pipes, ducts, plates and smooth bodies; not for sharp inside corners.
- gmsh 5.0.0: Plugin(BoundaryLayer), marked experimental, AGPL. It makes the mesh first, "then moves the elements next
  to the walls to make room" for prisms. "the thickness is reduced where the layers do not fit: between two walls closer
  than about three times the thickness". It works on meshes of order 1. Smooth bodies and corners: **NOT TESTED**.
- gmsh 5.0.0 can also offset CAD faces in layers (`occ.offset` with `numElements`, `heights`, `recombine`; example
  pipe_offset_layers.py in its source). NOT TESTED.
- **Gap:** no opened source shows a gmsh route for a body with sharp inside corners. Such a part has no mesh for SU2, so
  its wall-resolved result has no second solver. By the house rule it is then refused or shown as not verified (8).

### 2.4 Sizing the first layer

- y+ = y u_tau / nu, u_tau = sqrt(tau_w / rho)
  (https://doc.openfoam.com/2606/tools/processing/models/turbulence/ras/wall-functions/).
- Outside flow: u_tau = U sqrt(c_f / 2) with c_f = 0.0576 Re_x^(-1/5) ("a reasonable approximation" for low Reynolds
  numbers, https://en.wikipedia.org/wiki/Skin_friction_drag); the program uses 0.0592. At Re_x = 4.85e6 they give
  2.650e-3 and 2.724e-3, against 2.691e-3 from NASA's SST solution: -1.5 % and +1.2 % (my calc). Both are good enough
  for sizing.
- Inside flow: u_tau = U_b sqrt(lambda / 8) with Prandtl's law from section 2.7.
- Layers: n = 1 + ln(h_core / h_1) / ln(r); total thickness h_1 (r^n - 1) / (r - 1).
- Example (my calc): pipe of 20 mm bore at Re 37,700, first cell y+ = 1: h_1 = 0.0100 mm. With r = 1.2 and core cells of
  0.5 mm: 22 layers, 0.27 of the radius. With core cells of 1 mm: 26 layers, 0.57 of the radius, which the ratio limit
  of 0.3 would cut. **The core cell must be chosen together with the layers.**
- **Trap: two meanings of y+.** NASA counts to the first grid point: its 5e-7 spacing gives 0.092 (my calc), quoted as
  "0.1". SU2 is also node-based. OpenFOAM reports y+ at the first **cell centre**, half of that height. In this file
  **h1+** is the full height of the first cell. A wall-resolved h1+ of 1 is 0.5 in OpenFOAM's log.
- The estimate only starts the run. The y+ that counts is the one measured in the solution. If its area mean is above
  the limit, remesh with h_1 divided by it, at most twice, then refuse.

### 2.5 Published guidance

| Source | Wall-resolved | Wall functions |
|---|---|---|
| NASA TMR, https://tmbwg.github.io/turbmodels/flatplate_val_ypluseffect.html | "the average minimum y+ is less than 1"; omega models: y+ 0.8 gave "a drag coefficient between 2-3% low compared to" y+ 0.1 | - |
| NPARC plate study, https://www.grc.nasa.gov/WWW/wind/valid/fpturb/fpturb01/fpturb01.html | SST "shows grid independence using the y+=2 grid"; "model predictions begin to break down severely as the mesh spacing exceeds y+=5" | - |
| SPICES-2020 grid guidelines, https://iitk.ac.in/spices/gridguidelines.pdf | y+ about 1.0 coarse, 2/3 medium, 4/9 fine; "at least 2 cell layers of constant spacing"; growth "< 1.25" | - |
| CRM-NLF guidelines, https://transitionmodeling.larc.nasa.gov/wp-content/uploads/sites/109/2020/02/CRM-NLF_GridGuidelines.pdf | medium y+ 2/3; "< 1.15X normal to viscous walls" | - |
| OpenFOAM, wall-function page (2.4) | "y+ ≲ 1, typically 10–20 wall-normal layers" | "30 ≲ y+ ≲ 300 on the first cell centre" |
| OpenFOAM, https://doc.openfoam.com/2606/tools/processing/models/turbulence/ | "10-20 layers" | "30 < y+ < 200", upper limit "depends on the Reynolds number" |
| Wind-US, https://www.grc.nasa.gov/www/winddocs/user/keywords/wallfct.html | - | "roughly 15 < y+ < 100", best about 50; not for "accurate predictions of wall heat transfer" or "strong shock waves" |
| SU2, https://su2code.github.io/docs_v7/Wall-Treatment/ and https://su2code.github.io/docs_v7/Setup-Guide-RANS-External-Aero/ | first point below y+ 5, "about 1 is the usual target" (set-up guide) | act only at y+ 5 and above; below it "sets no wall condition at all at that node ... (to be reviewed)" |

NASA's data for the effect (file FlatPlate_validation/Effect_of_yplus/effect_yplus.dat on that site), CFL3D, change
against the finest spacing (my calc):

| h1+ (SST) | 0.19 | 0.37 | 0.74 | 1.46 | 2.89 | 5.80 |
|---|---|---|---|---|---|---|
| SST drag of the plate | -0.4 % | -1.1 % | -2.3 % | -4.0 % | -5.7 % | -4.9 % |
| SST c_f at x = 1.5 | -0.4 % | -1.0 % | -2.1 % | -3.7 % | -5.3 % | -5.5 % |
| Spalart-Allmaras drag (y+ 0.75, 1.50, 3.01, 6.13) | - | - | +0.2 % | +0.6 % | +1.7 % | +5.4 % |

OpenFOAM's own study of the same plate (https://doc.openfoam.com/2306/examples/verification-validation/turbulent/flat-plate-zpg/ ,
k-omega SST, `nutUSpaldingWallFunction`, `omegaWallFunction`), c_f at Re_x = 4.85e6 against the mesh with y+ 0.05, read
from its two pictures (good to about 1 %; the page does not say where its y+ is taken, the `yPlus` tool uses the cell
centre):

| y+ | 1 | 2 | 5 | 10 | 30 | 50 | 100 |
|---|---|---|---|---|---|---|---|
| c_f | -4 % | -7 % | +1 % | +4 % | 0 % | -2 % | -1 % |

Consequences:
- SU2 is to be run wall-resolved only, never with its wall functions.
- In OpenFOAM's own numbers a y+ of 1 already costs 4 %. The first cell must therefore be sized by h1+ = 1, which is 0.5
  in OpenFOAM's log. The right friction at y+ 5 is luck: the error changes its sign there.
- A first cell between y+ 5 and 30 fits neither method, although the friction of this plate looks fair there. AeroZoo
  (below) shows what can go wrong with a transition model (`kOmegaSSTLM`): its plate, with the first cell aimed at
  y+ 15, stayed laminar over its front part, and moving the cell to y+ about 1 raised the friction "2.25×". That number
  says nothing about the fully turbulent SST that this program uses.

### 2.6 Measuring coverage and quality

- Definition from AeroZoo (snappyHexMesh, OpenFOAM 14; https://arxiv.org/pdf/2611.17152): coverage is "the share of the
  intended layers that the mesh holds". Medians: 99 % on its released bodies, 86 % on new shapes with thin parts; at
  Re >= 1e7 only 93 % and 35 %. One of its later checks kept only cases with "at least 71.2% layer coverage, the 5th
  percentile of the released open boxes"; that is not a rule for accepting a mesh.
- Proposed measure: C = sum(A_f n_f) / (N sum(A_f)) over the no-slip wall faces, with A_f the face area, n_f the layers
  built there and N the number asked for. Also shown: the area share with no layer at all, a picture coloured by n_f,
  and h1+ as area mean, 95 % value and share above 5.
- Cell checks: no negative volume; non-orthogonality at most 65 degrees (75 relaxed), internal skewness at most 4
  (v2412's standard set `meshQualityDict.cfg`); growth between neighbouring layers at most 1.25.
- Why coverage limits friction: if the friction on the uncovered area were completely wrong (by 100 %), the total would
  shift by up to 1 - C, assuming average friction there: 1 % at C = 99 %, 5 % at 95 %, 59 % at 41 % (my calc).

### 2.7 Reference data

**Flat plate, NASA TMR 2DZP** (details already in docs/research_closeout_flow_fracture_battery.md, section 1): Mach 0.2,
Re 5e6 per unit length, plate length 2. SST-Vm friction at x = 0.97008: 2.69085e-3 (CFL3D) and 2.69055e-3 (FUN3D),
extrapolated about 2.697e-3 (https://tmbwg.github.io/turbmodels/flatplate_sst.html). The validation page uses "error
bars of 5%" (https://tmbwg.github.io/turbmodels/flatplate_val.html).

**Smooth pipe.** Friction factor lambda = 8 tau_w / (rho U_b^2). Direct simulations of Yao et al., J. Fluid Mech. 2023,
CC BY 4.0, https://www.cambridge.org/core/product/FEC0468DEA81E466517EAE9FE43F6CEA/core-reader (tables 1 and 3, image;
the table gives "values and standard deviations"):

| Re_b | 5,300 | 19,000 | 37,700 | 83,000 | 240,000 |
|---|---|---|---|---|---|
| Re_tau | 181 | 549 | 998 | 2,001 | 5,197 |
| 100 lambda (standard deviation) | 3.730 (0.20 %) | 2.672 (0.10 %) | 2.244 (0.14 %) | 1.859 (0.22 %) | 1.498 (0.24 %) |
| against Prandtl's law (my calc) | +1.4 % | +1.9 % | +0.7 % | -0.7 % | -0.8 % |
| h_1 / D for h1+ = 1 (my calc) | 2.76e-3 | 9.11e-4 | 5.01e-4 | 2.50e-4 | 9.62e-5 |

Prandtl's law as printed there: 1/sqrt(lambda) = 2.0 log10(Re_b sqrt(lambda)) - 0.8. The paper reports other experiments
2.5 to 3 % away from it, and other simulations further from its own than the standard deviations allow: at the highest
Re_b one lies 2 % below Prandtl's law, its own about 0.6 %. So the reference is good to about 1.5 %, not to 0.2 %. The
two papers opened quote different constants for McKeon's fit (1.920 and 0.475 in Yao; 1.930 and 0.537 in
https://www.cambridge.org/core/product/A59852BAAA0710065FB3AECCB82A914B/core-reader), so that fit is not used as a
reference here.

**NACA 0012, NASA TMR** (Mach 0.15, Re 6e6, https://tmbwg.github.io/turbmodels/naca0012_val_sst.html, 897 x 257 grid):

| | CL 10 deg | CL 15 deg | CD 0 deg | CD 10 deg | CD 15 deg |
|---|---|---|---|---|---|
| CFL3D | 1.0778 | 1.5068 | 0.00809 | 0.01236 | 0.02219 |
| FUN3D | 1.0840 | 1.5109 | 0.00808 | 0.01253 | 0.02275 |
| NTS | 1.0765 | 1.5100 | 0.00809 | 0.01251 | 0.02187 |

Spread as the page states it: "max less than 1% difference in lift, 5% difference in drag". It also says that these
results "should be considered representative, but not "truth"". The outer boundary matters:
500 chords gives "only a minimal influence", 30 chords "greater (especially for drag)"
(https://tmbwg.github.io/turbmodels/naca0012_val_ffeffect.html). Measured (Ladson, tripped,
https://tmbwg.github.io/turbmodels/NACA0012_validation/CLCD_Ladson_expdata.dat): cl 1.0707 to 1.0809 and cd 0.01165 to
0.01201 at angles of 10.10 to 10.18 degrees; brought to 10.00 degrees by linear interpolation cl 1.059 to 1.067 and cd
0.01150 to 0.01191 (my calc). cd 0.00803 to 0.00811 near 0.

**ERCOFTAC Classic Collection**: 90 cases, "open to all fluid dynamicists worldwide"
(http://cfd.mace.manchester.ac.uk/ercoftac/doku.php?id=all_cases ,
https://www.ercoftac.org/products_and_services/classic_collection_database/). Case 031 is a backward-facing step, 081
periodic hills, 060 a swirling layer in a conical diffuser. They are **not** used to fix mesh limits: in separated flow
the turbulence model's own error hides the mesh error. Good later as extra validation. Terms for copying the data: NOT
CONFIRMED.

---

## 3. Repair of bad CAD

### 3.1 OpenCASCADE healing that the program can reach

gmsh call (5.0.0 signature): `healShapes(dimTags, tolerance=1e-8, fixDegenerated, fixSmallEdges, fixSmallFaces,
sewFaces, makeSolids, fixTolerances)`. "the entities keep their tag unless they are removed or merged".

**4.15.2, the version in use, has the same call without `fixTolerances` but another procedure behind it** (read in
GModelIO_OCC.cpp of https://gmsh.info/src/gmsh-4.15.2-source.tgz and of the 5.0.0 archive):

| | 4.15.2 | 5.0.0 |
|---|---|---|
| `sewFaces` | the sewn faces replace the whole model; the solids are gone | faces are replaced inside their solids |
| `makeSolids` | all shells into **one** solid; if that is not valid, none | one solid for each closed shell whose faces are in no solid |
| Edges without length (pole of a ball, tip of a cone) | always removed | kept |
| Numbers of faces and bodies | given anew | kept |

Tried here with the installed 4.15.2 on healthy shapes (geometry only, no mesh, two seconds), default call: two separate
boxes, 2 solids before and 0 after; a ball 1 and 0; a cone 1 and 0; a single cylinder 1 and 1. With `sewFaces` and
`makeSolids` off the solids stay, but the numbers change: on a box with a cylinder beside it every one of the 9 face
numbers then meant another face. Loads and fixtures would move without a word. So with 4.15.2:
- never call it on a file that holds solids; use it only to sew loose faces, and make the bodies in the program's own
  code. core/cadfile.py does exactly that, and it gave the right volume for the loose faces of a ball and of a cone;
- after any call find the loaded faces again by their shape, never by number.

OCP means the wheel `cadquery-ocp-novtk` 8.0.1.1.0 (Windows, Python 3.11 to 3.14, no VTK needed; it also installs
`cadquery-ocp-proxy`). The plain `cadquery-ocp` wheel requires vtk 9.6.2 and clashes with the program's 9.7.2. Guides:
https://dev.opencascade.org/doc/overview/html/occt_user_guides__shape_healing.html (healing),
https://dev.opencascade.org/doc/overview/html/occt_user_guides__modeling_algos.html (defeaturing).

| Problem | Tool | Limits stated by the source |
|---|---|---|
| Tolerances too large or too small | `fixTolerances` (gmsh 5); read them with ShapeAnalysis_ShapeTolerance (OCP) | the maximum allowed tolerance is not applied in two of the fixing methods |
| Small edges | `fixSmallEdges` | "Small edges are not removed with the default mode" of the class; gmsh 5.0.0 skips part of it if edges without length exist, because it "crashes on them" (source comment); 4.15.2 removes those edges first |
| Slivers | `fixSmallFaces`; `defeature` | spot face: smaller than the precision; strip face: "the size of the face in one dimension is less then the given precision" [sic]. `defeature` leaves the riser of a tiny step between two parallel faces where it is and reports no error (comment in core/cadfile.py) |
| Gaps between faces | `sewFaces` | only within the tolerance given |
| Open shell | `makeSolids` (5.0.0) | solids only from closed shells; `CreateOpenShellMode` is "False by default"; a missing face is not invented |
| Crossing edges of a face | ShapeFix_Wire, called by gmsh | "If the intersection takes place due to nonadjacent edges, it is not detected." |
| Faces split on one surface | ShapeUpgrade_UnifySameDomain (OCP) | changes face numbers; its changes are recorded |
| Small features | `defeature` | "Feature detection is not performed"; a feature that cannot be removed is kept with a warning |
| Solid that cuts through itself | **detection only**: BOPAlgo_ArgumentAnalyzer (OCP) | no repair |

### 3.2 What the ordinary checks miss

- gmsh prints counts of each kind of entity and "Total surface area", before and after (source file GModelIO_OCC.cpp).
  It prints no volume, no distance and no self-intersection result.
- "In spite of the fact that face F is valid (in terms of BRepCheck_Analyzer) it is a self-interfered shape"; arguments
  should be valid for both BRepCheck_Analyzer and BOPAlgo_ArgumentAnalyzer
  (https://dev.opencascade.org/doc/overview/html/specification__boolean_operations.html).
- The volume of an open shape is meaningless and no error appears: conditions "are not checked by this algorithm, and
  results will be false if they are not respected"
  (https://dev.opencascade.org/doc/refman/html/class_b_rep_g_prop.html).

### 3.3 Repair of triangle surfaces (STL)

| Tool | What it does | Licence | Windows wheel | Verdict |
|---|---|---|---|---|
| MeshFix 2.1, `pymeshfix` 0.18.1 | closes holes, removes self-intersections; "regions of the surface without defects are left unmodified"; by default "only the largest component is kept"; "might fail or produce coarse results" on "tessellated CAD models" | MeshFix GPL-3.0-or-later; the wheel says AGPL-3.0 in its data and carries the GPL-3.0 text | 1.5 MB | **first choice**, one closed body at a time |
| fTetWild, `pytetwild` 0.4.2 | tetrahedra straight from bad triangles within an envelope; default "b/1000" of the bounding-box diagonal b; faces over filled holes "could be bumpy"; one model needed ">32GB memory" | MPL-2.0 | 2.2 MB | **second route**, in a child process with a memory limit |
| CGAL 6.2.1 `cgal` | checks: self-intersection, volume, orientation; repair: stitching, hole filling; Alpha wrap makes a closed surface that "strictly encloses the input data" | GPL-3.0-or-later | 9.9 MB | **independent checker**; wrap only for flow around a body, since it always adds volume |
| `manifold3d` 4.0.0 | "you'll get an error status if the imported mesh isn't manifold" | Apache-2.0 | 1.2 MB | checker, not a repair tool |
| OpenVDB | wrapping by voxels | Apache-2.0 | none on PyPI for current Python; conda-forge 14.0.0 has win-64 | not needed: Alpha wrap does it |
| `pymeshlab` 2025.7 | many filters | GPL-3.0 | 55 MB | not needed |
| MeshLib | - | "solely for non-commercial, evaluation or educational purposes" | yes | **excluded**; use CGAL |
| gmsh 5.0.0, module `discrete` | "Heal together the raw surfaces": removes degenerate and double triangles, closes cracks within a tolerance, turns triangles the same way; `recognize` makes exact planes, spheres, cylinders, cones and tori out of an STL. It does not look for self-intersections. The change list calls it "experimental" | AGPL-3.0-or-later (its folder in the source) | the gmsh 5.0.0 wheel | **candidate**, NOT TESTED: the only tool here that gives an STL part faces a user can pick |

The MeshFix read-me says two things about its licence: GPL-3.0-or-later as one of two options, and "MeshFix cannot be
used for commercial purposes without a proper licensing contract." The first is enough for this program; the notices
should name it.

URLs: https://raw.githubusercontent.com/MarcoAttene/MeshFix-V2.1/master/README.txt ;
https://raw.githubusercontent.com/wildmeshing/fTetWild/master/README.md ;
https://doc.cgal.org/latest/Alpha_wrap_3/index.html ;
https://raw.githubusercontent.com/elalish/manifold/master/README.md ;
https://api.anaconda.org/package/conda-forge/openvdb ;
https://raw.githubusercontent.com/MeshInspector/MeshLib/master/LICENSE ; https://pypi.org/pypi/pymeshfix/json (same
address form for the other wheels).

### 3.4 Report of a repair

Shown before the user accepts, and stored with the study:
1. Volume and surface area before and after, in units and percent. For a file that was open or crossed itself, "volume
   before" is written as "not defined", never as a number.
2. The largest distance between old and new surface, both ways, and where it is. VTK is already in the program:
   vtkHausdorffDistancePointSetFilter can measure from points to the cells of the other surface
   (https://vtk.org/doc/nightly/html/classvtkHausdorffDistancePointSetFilter.html). The source side uses its points
   only, so both surfaces must be sampled finely.
3. Counts: faces, edges, bodies, open edges, self-intersections; largest tolerance before and after.
4. A list of every face removed, merged or added, with its area, marked in the 3-D view.
5. Loads and fixtures: old faces are matched to new ones by the existing face matching (modules/cadmap.py); a lost face
   refuses the run, as after a changed CAD file.

Distance alone is not enough. Moving the whole surface of a cube by b/1000 changes its volume by about 1.0 %, and that
of a 1 x 1 x 0.1 plate by about 3.4 % (my calc). So volume has its own limit.

### 3.5 Files for the tests

- **Self-made broken STEP and BREP files** are the main set. No public set of broken STEP files with a clear licence was
  found. OpenCASCADE published a dataset of "more than 2500 shapes"
  (https://dev.opencascade.org/content/open-cascade-technology-testing-dataset-published); its licence is NOT CONFIRMED.
- **Thingi10K** (https://huggingface.co/datasets/Thingi10K/Thingi10K, paper https://arxiv.org/pdf/1605.04797):
  "Individual objects may fall under a variety of licenses". Of its files, 197 are CC0, public domain or BSD (my count
  from its metadata: 99, 88 and 10). Proposed, all small. Each file is at
  https://huggingface.co/datasets/Thingi10K/Thingi10K/resolve/main/raw_meshes/<number>.stl ; the 15 together are 1.9 MB.
  Defects as the metadata lists them (metadata/geometry_data.csv; triangles and open edges counted again in the files,
  all agree):

| File | Triangles | Defects | Licence |
|---|---|---|---|
| 97169 | 1,248 | 6 open edges | CC0 |
| 97162 | 550 | 118 open edges | CC0 |
| 217026 | 1,008 | 8 open edges | CC0 |
| 37746 | 790 | 4 self-intersections | public domain |
| 46526 | 604 | 8 self-intersections, 2 flat triangles | public domain |
| 43993 | 514 | 357 self-intersections, non-manifold points | public domain |
| 53091 | 636 | 212 double faces, non-manifold, 636 self-intersections | public domain |
| 46541 | 628 | 4 open edges, 49 self-intersections, non-manifold, 3 flat triangles, not oriented | public domain |
| 225354 | 2,088 | 88 flat triangles, 407 self-intersections | CC0 |
| 37366 | 1,232 | 53 self-intersections, non-manifold, 1 double face, 4 triangles with two equal corners, not oriented, 4 separate parts | public domain |
| 97187 | 1,928 | 304 open edges, 540 self-intersections, non-manifold points | CC0 |
| 50740 | 1,832 | 8 open edges, 10 self-intersections | public domain |
| 97172, 43995, 41466 | 132, 524, 896 | none: healthy controls (43995 has three bodies, all must stay) | CC0, public domain, public domain |

- **NIST PMI models** (STEP AP203 / AP242), healthy controls: "can be used without any restrictions"
  (https://www.nist.gov/ctl/smart-connected-systems-division/smart-connected-manufacturing-systems-group/mbe-pmi-0).
- Not to be used: ABC dataset ("copyright of the CAD models is owned by their creators",
  https://deep-geometry.github.io/abc-dataset/) and Fusion 360 Gallery ("only for non-commercial research purposes",
  https://raw.githubusercontent.com/AutodeskAILab/Fusion360GalleryDataset/master/LICENSE.md).

---

## 4. Adaptive remeshing

### 4.1 Mmg and ParMmg on Windows (looked up again)

| Source | State |
|---|---|
| `mmgpy` 0.18.0 on PyPI, 2026-11-02, https://pypi.org/pypi/mmgpy/json | win_amd64 wheels for Python 3.11 to 3.14, 4.9 MB. The wheel was listed, never run: it holds mmg3d.dll, mmg2d / mmg3d / mmgs programs and the Python module |
| conda-forge `mmgsuite` 5.8.0 win-64, https://api.anaconda.org/package/conda-forge/mmgsuite | 0.76 MB, build of 2026-11-26, LGPL-3.0-only as conda-forge labels it |
| Mmg's own releases, https://api.github.com/repos/MmgTools/mmg/releases | 5.8.0 (2024-10-31) without programs; the last Windows archive is 5.6.0 (2021) |
| MMG3D inside gmsh | reachable as `Mesh.Algorithm3D = 7`, but "general mesh size fields ... are currently only supported by the "Delaunay", "HXT" and "Parallel Delaunay" algorithms": **no use for a size field from an error estimate** |
| ParMmg 1.5.0, https://raw.githubusercontent.com/MmgTools/ParMmg/master/README.md | "For now we do not provide Windows portability."; not on conda-forge. **Not available** |

`mmgpy` offers `MmgMesh3D`, `mesh["metric"]`, `remesh(hmin, hmax, hausd)`, `required_triangles` and
`create_metric_from_hessian` (https://raw.githubusercontent.com/kmarchais/mmgpy/main/README.md). In mmg3d, "-hausd" is
"the Hausdorff distance between the surface mesh and the underlying surface geometry". Return code 1 means "the process
fail but can save a conform mesh", so code 1 must count as a failure (https://www.mankier.com/1/mmg3d).

What Mmg cannot do here: it works on meshes with straight edges and knows only the starting mesh, not the CAD. New
points on a curved wall lie on its reconstruction of the surface. For CAD parts the gmsh route stays first; for STL
parts, where no CAD exists, Mmg is at no disadvantage.

### 4.2 Size from an error estimate

- The program: h_new = h clip(xi^(-1/p), 0.25, 1), xi = estimated error over allowed error of an element
  (modules/structural/adapt.py).
- Second derivatives: "the size should scale as h ∝ 1 / √|H|", with advice to set "target_error to a few percent of the
  field's range" (https://kmarchais.github.io/mmgpy/latest/tutorials/hessian-adaptation/). This allows stretched
  elements, but is written for linear elements. Not proposed for stress with 10-node tetrahedra.
- gmsh takes sizes as a post-processing view "through an error estimation procedure". Then the three other size sources
  should be off: `MeshSizeFromPoints`, `MeshSizeFromCurvature`, `MeshSizeExtendFromBoundary` = 0 (manual).
- CalculiX has its own Zienkiewicz-Zhu output (`ZZS`), "available for tetrahedral and hexahedral elements"
  (https://web.mit.edu/calculix_v2.7/CalculiX/ccx_2.7/doc/ccx/node157.html): a second opinion on the program's estimate.
- Quality of such estimates on the L-shaped corner: estimated-to-true ratios of recovery methods lie between about 0.93
  and 1.15 from 700 unknowns on, and between 0.80 and 1.44 on the first coarse mesh (Rodenas et al., figure 17, read by
  eye, https://arxiv.org/pdf/1203.1278). These are ratios of the **energy norm** (the square root of the energy) for
  flat "smoothed" finite elements with a recovery that respects equilibrium. They do not hold for plain averaging at the
  nodes.
- **The program's own estimate is about 1.7 times the true error on this problem** (my calc): `adapt.element_errors` on
  a small 3-D copy of benchmark A2 (slab 0.5 thick, 10-node tetrahedra, own solution with scikit-fem) gave 1.71, 1.70
  and 1.69 with 72, 576 and 4,608 tetrahedra. The shown error was 12.0 % where the true one was 9.0 %. A flat copy with
  quadratic triangles gave 1.58 to 1.63 on even meshes and up to 2.1 on adapted ones. Causes:
  - the difference is taken at the element corners, where the stress error of a quadratic element is largest. Integrated
    over the element, with the elastic energy, the flat copy gives 1.16 to 1.32;
  - for isotropic parts it uses ds : ds / E instead of ds : S : ds. At nu = 0.3 this alone shows a pure shear error 0.88
    times too small and an all-round pressure error 1.58 times too large.
  The error is on the safe side here, but it makes the loop refine more than asked, and the number in the window is not
  the error.

### 4.3 Moving results between meshes

- "When pointwise interpolation is used to transfer a solution, quantities with physical meaning (e.g. mass,
  concentration, energy) may not be conserved." (https://arxiv.org/pdf/1810.06806). Conserving methods build a mesh of
  all intersections, a "supermesh"; on even meshes its size is "linear in the sum of the number of cells of the parent
  meshes" (https://arxiv.org/pdf/1911.11589).
- DOLFINx has `create_interpolation_data` and `Function.interpolate_nonmatching`
  (https://docs.fenicsproject.org/dolfinx/v0.10.0/python/generated/dolfinx.fem.html): pointwise, so not conserving.
- **Decision proposed:** transfer only the size field. Every mesh is solved again from zero. That is exact for linear
  statics, steady heat, frequencies and other history-free studies. Plasticity, creep, contact with friction, transient
  and fracture runs need their history moved and stay without remeshing during the run.

### 4.4 Exact references

All are plane problems; the 3-D test is a slab of thickness t with insulated (heat) or frictionless, fixed-in-z (plane
strain) end faces, so the exact 3-D energy is t times the plane value.

**What a test needs that the program does not have:** the heat flux or the traction on the outer edges varies from point
to point in the first four cases below, and the loop does not take heat studies at all (section 0). Either the test
builds the nodal loads itself from the exact formulas and calls the mesher, the solvers and the estimate one by one, or
position-dependent loads come first. The thick cylinder needs neither: a uniform pressure is enough.

**Heat, L-shape.** Square (-1, 1)^2 without one quarter; corner angle 270 degrees; u = r^(2/3) sin(2 theta / 3); u = 0
on the two edges at the corner, exact flux on the others. Source of the family (u = r^alpha sin(alpha theta), alpha = pi
/ omega): Mitchell, NIST, https://math.nist.gov/~WMitchell/papers/test_problems_paper.pdf . Energy: integral of |grad
u|^2 = **1.836226662** (my calc).

**Elastic, L-shape, mode 1.** Same shape, corner edges free, exact stresses as loads on the outer edges. From Rodenas et
al. (URL in 4.2), phi measured from the line that halves the corner:
sigma = K lambda r^(lambda-1) Phi, lambda = 0.544483736782464, Q = 0.543075578836737,
Phi_xx = (2 - Q(lambda+1)) cos((lambda-1) phi) - (lambda-1) cos((lambda-3) phi),
Phi_yy = (2 + Q(lambda+1)) cos((lambda-1) phi) + (lambda-1) cos((lambda-3) phi),
Phi_xy = Q(lambda+1) sin((lambda-1) phi) + (lambda-1) sin((lambda-3) phi).
Mitchell prints the same lambda (0.5444837367825). Strain energy for K = 1, nu = 0.3, half side 1:
U E = **4.154544227** (plane strain), 4.884754673 (plane stress) (my calc).

**Slit panel, mode I.** Square 2 x 2, slit from an edge to the centre, E = 10, nu = 0.3, plane strain; "exact strain
energy" **0.04741292416** (Wege et al., https://arxiv.org/pdf/2605.05234). My own value is 0.04741293752, 3e-7 away in
relative terms: confirmed.

**Plate with a hole (smooth control).** Quarter 4 x 4, hole radius 1, tension 10, plane stress, nu = 0.3. The same paper
prints 0.008444912711942 for E = 1e6. My integration gives **0.000844491271** for E = 1e6; the printed number fits
E = 1e5. **Do not use the printed pair.** Use the energy with the E it belongs to.

**Thick cylinder.** sigma_t = P / (c^2 - 1) (1 + b^2 / r^2), u_r = P (1 + nu) / (E (c^2 - 1)) (r (1 - 2 nu) + b^2 / r),
c = b / a, plane strain (Rodenas et al., equations 34 and 35). Strain energy per unit length of the full ring
U = pi a P u_r(a): for the case of H3 **0.4329115 N mm per mm** (my calc; integrating the exact stresses gives the
same).

The stress at a sharp inside corner itself is infinite. It is never a benchmark and never a result.

### 4.5 What can be expected (my calc)

- Theory: with even refinement in 3-D the energy error falls with N^(-2 lambda / 3): exponent 0.363 (elastic), 0.444
  (heat). With elements of equal sides refined along the edge, at best N^(-2 min(p/3, lambda)).
- A small 2-D estimate (quadratic triangles, at most 6,402 unknowns, a few seconds in a scratch script with the
  scikit-fem library, not a run of this program). "Tets" is the estimated number of tetrahedra of a slab of thickness
  0.5 with the same sizes:

| Problem | Mesh | Tets (estimated) | Energy error |
|---|---|---|---|
| Heat | even | 4,608 / 36,864 | 0.156 % / 0.062 % |
| Heat | adapted | 906 / 22,744 | 0.078 % / 0.0055 % |
| Elastic | even | 4,608 / 36,864 | 0.848 % / 0.401 % |
| Elastic | adapted | 999 / 24,416 | 0.570 % / 0.059 % |
| Slit panel | even | 6,144 / 49,152 | 2.108 % / 1.069 % |
| Slit panel | adapted | 7,313 / 69,662 | 0.532 % / 0.114 % |

- The slopes of the even meshes were 0.36 (elastic), 0.44 (heat) and 0.33 (slit), as the theory says. All energies came
  from below towards the exact values of 4.4, which confirms these values a second time.
- Carried on with these slopes, an even mesh would need about 1.7 million tetrahedra for 0.1 % (elastic), 0.47 million
  for 0.02 % (heat) and 2.2 million for 0.3 % (slit).
- The smallest element of the adapted heat and elastic meshes was 1/32 of a start size of 1/8, the finest the program
  allows. The slit value of 0.114 % needed half of that; at the program's limit about 0.19 % is to be expected.

---

## 5. Recommended approach for this program

| Feature | First route | Second, independent route or check | Why independent |
|---|---|---|---|
| Hexahedra | gmsh 5.0.0 `setExtrudedAutomatic` in the hexahedra child process only; blocks stay mapped; solved by CalculiX (C3D20) and FEniCSx (Q2) | the same part with 10-node tetrahedra from gmsh 4.15.2 on the usual solvers, plus closed-form cases | other element, other mesh, other mesher version; the closed form shares nothing |
| Wall layers | OpenFOAM v2412 on the first mesher that passes W2 and W3: snappyHexMesh with the settings of 2.1, else cfMesh | SU2, wall-resolved, on gmsh prisms and tetrahedra; **no second route for bodies with sharp inside corners** (2.3) | other mesher, other cells, other solver. The turbulence model (SST) is common: only the NASA and pipe data test that |
| Coverage, y+ | own area-weighted measure from the mesh and the wall shear | the mesher's table and OpenFOAM's `yPlus` | computed from geometry, not from the mesher's log |
| CAD repair | faces without a solid: `healShapes` as core/cadfile.py uses it, with a tolerance limit; never on files with solids (3.1). MeshFix for STL | self-intersections: BOPAlgo_ArgumentAnalyzer on the CAD and CGAL on the triangles; volume: OpenCASCADE and the divergence theorem on triangles | only the CGAL and triangle checks are independent: BOPAlgo and gmsh's healing are both OpenCASCADE |
| Adaptive | present loop: gmsh size field on the CAD | Mmg from the same size field; CalculiX and FEniCSx on each mesh; exact energies | gmsh builds a new mesh from the CAD, Mmg changes an existing one. But the size field, and with it any fault of the estimate, is common: only the exact energies test that |

Agreement of two solvers on one mesh is only supporting evidence (rule in docs/PLAN_2026-12-24.md). Coverage and y+
errors are the same for both solvers if they share the mesh. That is why the second flow mesh must come from another
mesher.

Order of work: (1) coverage and y+ measure; (2) layer settings one at a time on plate and pipe, then cfMesh; (3) gmsh
prisms for SU2; (4) turbulent gas gate W7; (5) sweep recognition; (6) repair with report; (7) the error estimate (4.2),
then Mmg as the second mesher.

---

## 6. Benchmarks, limits and reasons (fixed 2026-12-25, before any run)

A limit is not loosened later. A miss is reported and the feature stays off or refused for that case.

### 6.1 Hexahedra

| Id | Case and reference | Limit | Reason |
|---|---|---|---|
| H1 | Decision "sweep or not". Must sweep: plate with a through hole, flange with bolt holes along its axis, L-profile revolved 120 deg, pipe along a line and an arc, solid cylinder, square loft turned 45 deg, three stacked blocks. Must refuse: sphere, block with holes on two axes, crossed cylinders, box with all edges rounded, stepped shaft in one solid, STL part. Reference: gmsh's rule and the shapes themselves | 0 wrong decisions | a yes/no rule on known shapes; one wrong yes is a wrong mesh |
| H2 | Volume of each swept mesh against the CAD volume; element shape | volume within 0.1 %; scaled Jacobian > 0 in every curved brick (gmsh's `minSJ`, sampled inside the element, as core/hexmesh.py does today); at least 95 % of the bricks at 0.5 or more | 8 quadratic edges on a circle already give -0.078 % (my calc); 0.5 is Verdict's lower limit, which looks at the eight corners only; 5 % left for the centre of round sections (own choice) |
| H3 | Thick cylinder, r 10 / 15 mm, 10 MPa inside, E 200 GPa, nu 0.3, plane strain: hoop stress at the bore 26.00 MPa, radial displacement there 1.378e-3 mm (closed form, 4.4) | displacement 0.5 %, stress 2 %, the two solvers within 1 % | exact answer; stress at a surface is extrapolated, so it gets more room; 1 % is the present limit of bench_hex.py |
| H4 | NAFEMS LE10 on bricks: sigma_yy at D = -5.38 MPa (docs/research_benchmarks.md 1.2), on a fine mesh whose size is written down before the run | 8 %, the limit already used for it | same benchmark, same limit; published 20-node bricks lie +2.8 to +4.8 % on fine meshes, but +25 and +47 % on the coarse ones of the same source |
| H5 | Bodies with common faces: faces inside the model that belong to one element only | 0 | gmsh gives no warning; one unmatched face breaks the load path |
| H6 | Same part, bricks against 10-node tetrahedra (H3 part and the plate with a hole) | displacement and strain energy 1 %, peak stress 3 % | both converge to one solution; published tests find them equal in accuracy (1.3) |

### 6.2 Wall layers

| Id | Case and reference | Limit | Reason |
|---|---|---|---|
| W1 | Own coverage measure on a structured plate where layers are taken off a known part of the area; then against snappyHexMesh's table on equal faces | known area within 0.1 points; table within 1 point | first is exact by construction; the table averages over faces, equal to the area only if faces are equal |
| W2 | Coverage C (2.6) on the plate and in the pipe; on user parts | plate and pipe at least 99 %; user parts at least 95 %, below that friction, heat and drag are refused | nothing hinders layers on a plate or pipe, and 99 % is AeroZoo's median; at 95 % the possible friction shift is 5 %, as large as the limit of W4 |
| W3 | First cell, wall-resolved: h1+. With wall functions: y+ at the cell centre | resolved: area mean at most 1, 95 % of the area at most 2, at most 1 % above 5, growth at most 1.25. Wall functions: 30 to 200 on at least 90 % of the area | NASA (CFL3D): SST friction about -2.7 % at 1 and -4.3 % at 2 (interpolated, my calc); OpenFOAM's own study -4 % at y+ 1 (2.5); NPARC calls y+ 2 independent, from a plot; breakdown above 5; OpenFOAM's narrower window; the last 10 % is for stagnation and separation, where the shear goes to zero |
| W4 | NASA flat plate, SST, layers made by the mesher: c_f(0.97) = 2.697e-3. Inflow as in docs/research_closeout_flow_fracture_battery.md 1.3. Needs the relaxed `minDeterminant` (2.1). Also run at h1+ = 0.5 and 2, to show each solver's own trend | each solver 5 % at h1+ = 1, solvers within 3 % | 2.7 % from h1+ = 1 plus about 2 % between codes and SST versions; NASA's own bars are 5 %. The 2.7 % is CFL3D's: how omega is set at the wall differs from code to code, hence the trend runs |
| W5 | Smooth pipe, fully developed: lambda = 0.02244 at Re 37,700 and 0.01859 at Re 83,000. Either periodic (`meanVelocityForce`, in the pack; SU2's streamwise periodicity, which takes INC_RANS) or 100 diameters long, judged over the last 20, with the pressure gradients of its two halves within 0.5 % (own choice) | each solver 5 %, solvers within 3 % | each simulation is good to 0.2 % by its own statistics, but simulations differ from each other by about 1.5 %, correlations and experiments by 2 to 3 % (2.7); the rest is the model |
| W6 | NACA 0012 at 0 and 10 deg (optional, 2-D, heavy): CL 1.0778, CD 0.00809 and 0.01236, outer boundary 500 chords away | CL 3 %, CD 8 % | codes differ by up to 1 % and 5 %; 3 % more for h1+ = 1. NASA calls the numbers "representative", so a miss here is a question, not a verdict |
| W7 | Mach 2 plate from CAD with the layer mesh: van Driest II as in bench_gas_plate.py | unchanged: c_f 10 %, wall temperature 3 % | gate that keeps turbulent gas off until it passes (P5) |

If W4 is also run with wall functions, only x = 0.97 is judged: OpenFOAM's own plate study shows a false dip near the
leading edge on such meshes (read by eye,
https://doc.openfoam.com/2306/examples/verification-validation/turbulent/flat-plate-zpg/).

### 6.3 CAD repair

| Id | Case and reference | Limit | Reason |
|---|---|---|---|
| R1 | Self-made files from two parts of exact volume. To repair: gap 0.0001 mm, edge 0.001 mm long, strip 0.005 mm wide, one face reversed, one face double. To refuse: gap 0.5 mm, missing curved face, face pushed through the opposite one. To ask: missing flat face. To leave with a warning: riser of a 0.005 mm step between two parallel faces (3.1) | right decision on every file; after repair volume and area within 0.01 % of exact, distance at most 0.01 mm, and the same list of faces apart from the ones named in the report | a strip of 0.01 mm on a 50 mm cube changes the volume by 2e-8 (my calc), so 0.01 % leaves room for a repair and none for a moved face (0.005 mm: 0.01 %). It does **not** catch a lost small hole: a 0.5 mm bore through that cube is 0.008 % (my calc). The list of faces has to; 0.01 mm is the program's present strip limit |
| R2 | The 12 Thingi10K files of 3.5 | no wrong acceptance: an accepted file is closed, oriented, manifold and free of self-intersections by a second tool, distance at most b/1000. Otherwise refused with the reason. How many pass is reported, not judged | b/1000 is fTetWild's default envelope; refusing is allowed, a bad file let through is not |
| R3 | Healthy controls: 3 Thingi10K files, NIST STEP models, and self-made: two separate boxes, a ball, a cone, a box and a cylinder whose bodies have the numbers 7 and 3 | nothing changed: same faces, edges and bodies, the same numbers on the same faces, volume and area within 1e-6 | repair must not touch good parts; gmsh 4.15.2's default healing fails on each of the self-made ones (3.1) |
| R4 | Volume by OpenCASCADE and by triangles | 0.1 % with at least 100 edges per circle | straight edges lose 6.58 / n^2: 0.066 % at n = 100 (my calc) |
| R5 | The report itself: one cube face moved by 0.005 mm | reported distance 0.005 mm within 5 %, right face named | the report is an output, so it needs a known answer too |

### 6.4 Adaptive remeshing

| Id | Case and reference | Limit | Reason |
|---|---|---|---|
| A1 | Heat L-shape slab, energy 1.836226662 t, start size 1/8 of the half side (only after the loop takes heat studies) | error at most 0.02 % with at most 100,000 tetrahedra | the estimate of 4.5 reached 0.0055 % with 23,000; an even mesh needs about 470,000 |
| A2 | Elastic L-shape slab, U E = 4.154544227 t, start size 1/8 of the half side | error at most 0.1 % with at most 100,000 tetrahedra | estimate 0.059 % with 24,000; even mesh about 1.7 million |
| A3 | Slit panel slab, U = 0.04741293 t (E = 10), same start size | error at most 0.3 % with at most 150,000 tetrahedra | estimate about 0.19 % at the finest size the program allows; even mesh about 2.2 million |
| A4 | Plate with a hole (smooth), U = 8.44491271e-4 t (E = 1e6) | error at most 0.05 % | no corner: a miss means the loop itself harms the mesh |
| A4b | Thick cylinder of H3, U = 0.4329115 N mm per mm of the full ring | error at most 0.05 % | the only one of these cases with loads the program has today (4.4): run it first |
| A5 | Bound: every computed energy of A1 to A4 | never above the exact value by more than 1e-4 of it | with given loads and zero held values a conforming solution cannot be above it; 1e-4 for the integration of the loads |
| A6 | Estimated over true error on the last mesh, both in the energy norm: true = sqrt(2 (U_exact - U_h)), estimated = root of the sum of the squares of all elements | 0.8 to 1.2 | published recovery estimates lie at about 0.93 to 1.15 (4.2); outside, the number is shown as an indicator, not as an error. **The present estimate gives about 1.7 on A2 (4.2): it has to be changed first** |
| A7 | Mmg mesh from the same size field, on A2 and on the cylinder of A4b | limits of these cases again; volume within 0.1 % of the CAD; no inverted element; every CAD face kept | second mesher; it may not lose faces that carry loads. A2 has flat faces only, the cylinder tests the curved wall that Mmg does not know (4.1) |
| A8 | CalculiX and FEniCSx on each mesh | energies within 0.05 % | same mesh and same element type: any larger gap is an error in load or set-up |

---

## 7. What the user must give

- **Hexahedra:** element size, or number of layers along the sweep. Nothing else.
- **Wall layers:** which walls; "resolve the wall" or "wall functions"; speed and fluid (already there); a reference
  length for outside flow (offered: length of the part along the flow); the largest number of cells allowed.
- **Repair:** the largest change allowed (offered: 0.01 mm). A yes or no for closing a missing flat face and for
  dropping loose bodies. Acceptance of the report. For STL also the unit of length.
- **Adaptive:** target error, largest number of elements, and whether sharp inside corners may be left out of the
  target.

## 8. Cases to refuse, with the reason in the window

- Bricks: bodies that are not sweeps (offer tetrahedra); a sweep that contains wedges; unmatched faces between bodies;
  STL parts; any brick folded or of zero volume.
- Wall layers: coverage below 95 % for friction, heat transfer or drag; first cell between y+ 5 and 30 on more than 10 %
  of the area; wall functions for heat transfer or shocks (Wind-US advice); any negative cell volume; still above the y+
  limit after two remeshes; more layers than fit into 0.3 of the passage half width.
- A wall-resolved result on a part for which gmsh cannot make the prism mesh for SU2: only one solver is left (2.3).
- SU2 with wall functions; SU2 on snappyHexMesh or cfMesh meshes.
- Turbulent gas until W7 passes.
- Repair: change larger than allowed; missing curved faces; solids that cut through themselves; a shape that passes only
  BRepCheck; loads or fixtures on a face that no longer exists. STL with several bodies where MeshFix would silently
  keep only the largest: ask first.
- Adaptive: stress at a sharp inside corner, crack tip or edge of a rigid fixture (infinite); remeshing during
  plasticity, creep, friction contact, transient or fracture runs (history transfer not conserving, 4.3).

## 9. Licences

GPL-3.0 section 13 allows combining with AGPL-3.0 code; the AGPL's network clause then applies to the combination
(https://opensource.org/license/gpl-3-0). The program runs locally and already ships AGPL parts
(THIRD_PARTY_NOTICES.md). Apache-2.0 code can be included in GPL-3.0 projects
(https://www.apache.org/licenses/GPL-compatibility.html), MPL-2.0 code as well unless marked otherwise
(https://www.mozilla.org/en-US/MPL/2.0/FAQ/).

| Component | Licence | Fits GPL-3.0 | To do |
|---|---|---|---|
| gmsh 5.0.0 binaries | AGPL-3.0-or-later: a build with these parts "is as a whole covered by the AGPL" (manual) | yes | notice, licence text, address of the source |
| gmsh 4.15.2 (in use) | GPL-2.0-or-later | yes | none |
| OpenFOAM v2412 with cfMesh (in the pack) | GPL-3.0; cfMesh "licensed under GPL" | yes | COPYING is in the pack; name cfMesh in the notices |
| cadquery-ocp-novtk 8.0.1.1.0 | wrapper Apache-2.0; OpenCASCADE LGPL-2.1 "with additional exception" | yes | the wheel carries no licence text: add both |
| mmgpy 0.18.0 with Mmg | MIT; Mmg LGPL-3.0-or-later, linked as a DLL | yes | its licence file names Mmg but holds no LGPL text: add it and the source address |
| pymeshfix 0.18.1 | wheel data AGPL-3.0, file GPL-3.0 | yes under either | list it as AGPL-3.0 (the stricter) |
| pytetwild 0.4.2 | MPL-2.0; carries an MPIR library | yes | licence of that library to be added; NOT CONFIRMED in the wheel |
| cgal 6.2.1 | GPL-3.0-or-later (or commercial) | yes | notice |
| manifold3d, OpenVDB | Apache-2.0 | yes | only if used |
| Thingi10K files of 3.5, NIST models | CC0 / public domain; "without any restrictions" | yes | keep the list with sources; no NIST logo |
| MeshLib | non-commercial only | **no** | use CGAL |
| MeshGems, Cubit | commercial | **no** | gmsh sweep |
| Feature-Preserving-Octree-Hex-Meshing | none stated | **no** | gmsh sweep |
| ABC, Fusion 360 Gallery files | owners' copyright; non-commercial | **no** | self-made files, Thingi10K, NIST |

OpenCASCADE licence: https://dev.opencascade.org/doc/overview/html/occt_public_license.html ; Mmg licence:
https://raw.githubusercontent.com/MmgTools/mmg/master/LICENSE .

## 10. Open questions and risks

**NOT CONFIRMED or NOT TESTED**
1. Everything in section 6: no case has been run.
2. Second-order bricks from `setExtrudedAutomatic` with curved side faces; its behaviour on real STEP files.
3. Which setting caused the 41 % coverage; what coverage cfMesh reaches at h1+ about 1; whether 20 to 30 divisions of
   one cfMesh layer stay valid.
4. Prism layers of gmsh on parts with sharp inside corners (4.15.2 and 5.0.0).
5. Whether OpenFOAM 13 has the second mesh shrinker.
6. Exchange of repaired shapes between OCP (OpenCASCADE 8.0.1) and gmsh 4.15.2 (7.8.1): whether a file keeps its
   tolerances and is readable by the older version.
7. A right upper y+ limit for low Reynolds numbers; the sources only say that it depends on it.
8. Keeping CAD face numbers through Mmg; use of a common size field without stretching.
9. Licence of the OpenCASCADE test shapes; terms for ERCOFTAC data.
10. An Elmer Windows build with Mmg inside: none was found in the Elmer pack.
11. gmsh 5.0.0 in a folder of its own next to 4.15.2; what its `discrete` module makes of real STL files (3.3).
12. A mesh for SU2 on parts with sharp inside corners (2.3).

**Risks**
- gmsh 5.0.0 is a week old and changes defaults (3-D algorithm, quadrangles). Replacing 4.15.2 for all meshes would
  change every tetrahedral mesh in the test suite. Keep it in the hexahedra process until H1 to H6 pass.
- Wall-resolved meshes are heavy. AeroZoo measured "3.2 times the solver time" against wall functions. Memory limits and
  a cell count shown before the run are part of the feature.
- A layer mesher can stop with a broken mesh and no error. The program must read checkMesh, not the exit code.
- fTetWild can use very much memory (3.3). It needs a limit, or it can harm other running work.
- Repair can hide a wrong model. The report must be accepted by the user, never skipped.

---

## Appendix A. Sources that could not be read

- gitlab.onelab.info (raw files of gmsh): bot check. The released source archive was read instead.
- turbmodels.larc.nasa.gov: certificate does not match; the site moved to tmbwg.github.io.
- cfd-online.com y+ page (403), geolab.larc.nasa.gov y+ calculator and aiaa-dpw.larc.nasa.gov (host not found),
  pointwise y+ page (403), high-lift workshop grid guidelines (sent to an overview page).
- McKeon et al. 2005 (503) and the pipe data archive dataverse.tdl.org (403).
- OECD-NEA guidelines CSNI/R(2007)5 and R(2014)11, and the NRC copy (403).
- mmgtools.org tutorials (404), www.gnu.org (time-out), math.nist.gov/amr-benchmark single problem pages (404).
- cfmesh.com product page (406); the user guide was read. OpenCASCADE test scripts and the CGAL binding file for Alpha
  wrap on GitHub (503).
- Farrell and Maddison 2011 on conserving transfer (404); two later open papers were used (4.3).
- raw.githubusercontent.com answers with 503 at times. The README and licence files quoted from it were read earlier and
  their quotes checked against the saved text; the addresses did not answer in the final check on 2026-12-25.

## Appendix B. Own calculations

- Energies (4.4): Gauss integration of the exact stresses or gradients over the box in polar strips. The heat value also
  came from the boundary integral of u du/dn (difference 1e-15). The roots satisfy sin(lambda w) + lambda sin(w) = 0
  with w = 3 pi / 2; the tractions on the free corner edges vanish to 5e-16. The estimate of 4.5 approached the two
  L-shape energies and the slit energy from below.
- Area of a circle from n quadratic edges, each through the ends and middle of its arc: n = 4: -1.18 %, 6: -0.24 %, 8:
  -0.078 %, 12: -0.016 %. With straight edges: (n / (2 pi)) sin(2 pi / n) - 1, about -6.58 / n^2.
- Plate: h1+ = h_1 Re_unit sqrt(c_f / 2), Re_unit = 5e6 per unit length: 5e-7 gives 0.092.
- Change with y+ (2.5): value / value at the smallest spacing - 1. SST c_f at h1+ = 1 by linear interpolation: -2.7 %.
- Pipe: h_1 / D = h1+ / (2 Re_tau). Prandtl's law solved by iteration.
- Slab estimate (4.5): tetrahedra = sum over triangles of 3 max(1, 0.5 / h), h = sqrt(2 area). Refinement by the exact
  local error, half of the total error per pass. Even meshes carried on with N^(-0.363), N^(-0.444) and
  N^(-1/3). The slit was solved as an upper half with symmetry.
- Volume change when the whole surface moves by b/1000 (b the bounding-box diagonal): area x b / 1000 / volume.
- Thick cylinder: c = 1.5, P / (c^2 - 1) = 8 MPa, times 3.25 = 26.0 MPa. Energy: half the pressure times u_r(a) times
  the bore's circumference.
- Flat brick a x a x h in `checkCellDeterminant` (2.1): sum of S S / |S| over the faces = diag(2ah, 2ah, 2a^2), divided
  by the sum of the areas 2a^2 + 4ah; the determinant over 1/27 is 27 (h/a)^2 / (1 + 2h/a)^3; it equals 0.001 at
  h/a = 0.0062.
- Estimate check (4.2): even meshes with cells of 1/2, 1/4 and 1/8 of the half side; exact tractions integrated on the
  outer faces; true error from 4.154544227 t minus the computed energy. The energy errors were 3.3, 1.67 and 0.81 %,
  which fits the 0.848 % that 4.5 estimates for 4,608 tetrahedra.
- Friction in OpenFOAM's pictures (2.5): colour of each curve found in the picture, averaged over three columns.

## Corrected on check

Second reading on 2026-12-25. Every source of a benchmark was opened again. The energies, roots, tables and sizes above
were computed again and agree unless listed here.

| Where | Was | Is |
|---|---|---|
| 0, CAD repair | `healShapes` is not called | the program sews loose faces and checks STL files since 2026-12-25 (core/cadfile.py) |
| 3.1, 5 | one description for both gmsh versions | 4.15.2 loses solids, gives new numbers and drops pole edges; read in both sources and tried |
| 2.1 | quality limits not mentioned beyond `nRelaxedIter` | `minDeterminant` 0.001 stops layer cells flatter than 1 : 161; `relaxed` block missing in the set the program includes; v2412's `minVol` is absolute |
| 2.5 | AeroZoo's 2.25 x as a measure of y+ 5 to 30 | an effect of its transition model; OpenFOAM's own SST study added |
| 2.6 | 71.2 % coverage as AeroZoo's rule for new shapes | one later check, 5th percentile of the released open boxes |
| 2.7, W5 | simulation data good to 0.2 % | that is each run's own scatter; different simulations are about 1.5 % apart |
| 4.2, A6 | published ratios 0.93 to 1.15 as what to expect | they belong to another element and recovery; the program's own estimate gives about 1.7 |
| 4.4, A1 to A4 | cases ready to run | their loads vary over a face, and heat studies are not in the loop; A4b added, which needs neither |
| R1 | 0.01 % of volume "catches every repair that alters the shape" | a lost 0.5 mm bore is below it; the list of faces is judged too |
| H4 | mesh not stated | fine mesh; coarse published bricks are 25 to 47 % off |
| 3.3 | MeshFix, fTetWild, CGAL only | gmsh 5's `discrete` module added as a candidate |
| 3.5 | no address of the files | address added; all 15 files opened, triangles and open edges agree; 37366 also has 4 triangles with two equal corners |

Not checked again: whether the wheels run, how cfMesh behaves, and the DNS archive and the papers of Appendix A, which
still cannot be read.
