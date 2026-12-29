# Ground studies: MODFLOW 6 and OpenGeoSys 6 (research, source-checked)

Compiled 2026-12-25 for the later tiers of docs/PLAN_2026-12-24.md. Research only: nothing was installed, built or
run.

**Overview** (tool: verdict | may ship how | Windows | size)
- **MODFLOW 6 (6.8.2) with FloPy (3.12.0)**: take later, as a pair with OpenGeoSys | optional download (its terms
  would also allow it inside the GPL-3.0 program) | Windows: yes, conda-forge or the USGS zip | 58 MB on disk, 161 MB
  with pandas and matplotlib
- **OpenGeoSys 6 (6.5.9)**: take later, as MODFLOW's partner | optional download, fetched from PyPI by the user's own
  pack builder | Windows: yes, official wheel on PyPI | 652 MB on disk, 723 MB with pandas

**In short.** The pair opens a field the program does not have: wells, substances and heat carried by groundwater,
slow settlement of clay. It strengthens no study that exists today, so it belongs behind steps 1 to 6 of the plan.
Nothing technical stands in the way: both have ready Windows files, terms that fit the program, and short tests. One
finding matters more than any other: **both programs step in time with the same first-order method, so they can agree
with each other and both be wrong by several per cent** (section 1.4). The exact solutions in section 1.5 are
therefore the judges.

**Rules used in this file** (same as docs/research_closeout_structural.md)
- Every number was read from the source whose URL stands next to it, opened on 2026-12-25. Sizes inside large archives
  were read from the archive's own table of contents over the network; the archives themselves were not downloaded.
- Text in double quotation marks is quoted as the source writes it.
- Values I computed myself are marked **(my calc)** with the formula. My error estimates come from small own programs
  (control volumes and linear finite elements, backward Euler) that copy the two methods; they are not runs of the
  tools.
- What could not be confirmed from an opened source is marked **NOT CONFIRMED** and collected in Appendix A.
- Statements about licences are my reading of the texts, not legal advice.
- Short forms of three addresses: **MF/** = https://raw.githubusercontent.com/MODFLOW-ORG/modflow6/6.8.2/ , **OGS/** =
  https://raw.githubusercontent.com/ufz/ogs/6.5.9/ , **EX/** =
  https://modflow6-examples.readthedocs.io/en/latest/_examples/

---

## 1. What the pair would do together

### 1.1 What the program already has

- There is no ground study. A search of `solverstudio/` for porous, darcy, seepage, groundwater, consolidation,
  modflow and opengeosys gives only unrelated hits; `solverstudio/core/solver_table.py` has no such row.
- Heat conduction exists: scikit-fem, CalculiX and FEniCSx for steady and time-dependent cases, Elmer for steady ones
  only (`ADAPTERS` and `LIMITS` in `solverstudio/modules/structural/solvers.py`). Its pass limit is 1 % (`TOL`,
  "thermal").
- Confined seepage is the same equation as heat conduction: S_s dh/dt = div(K grad h) against rho c dT/dt = div(k grad
  T), so K stands for k, S_s for rho c, head for temperature. The program already uses such a translation for electric
  conduction (`thermal_analogue()`, same file). **For plain confined seepage through a solid the two new tools add
  little**; even a well could be treated as a hole with a given heat flow.
- Elmer 26.1, already in the program, documents more than the program uses today: a heat equation with a given
  "Convection Velocity", a species equation whose diffusivity "may also be a tensor", and time stepping by "BDF" of
  order "1,...,5" or "Crank-Nicolson". Its seepage module for unsaturated soil is weaker: "This version should not yet
  be considered a production version." Sources:
  https://www.nic.funet.fi/pub/sci/physics/elmer/doc/ElmerModelsManual.pdf (chapters 1, 3 and 73) and
  https://www.nic.funet.fi/pub/sci/physics/elmer/doc/ElmerSolverManual.pdf (chapter 6).

What would be new: a dissolved substance carried and spread by the water; heat carried by groundwater, with spreading;
settlement of clay layers over years; and ground as a ready-made study (layers, wells, heads and drawdown in ground
units), whose flow part the heat solvers could do only through the translation above.

### 1.2 The equations and the conversions between the two

- **Flow.** MODFLOW works with head h (m), hydraulic conductivity K (m/s) and specific storage S_s (1/m). OpenGeoSys
  works with pressure (Pa), permeability k (m2) and storage S_p (1/Pa). k = K mu / (rho g), S_p = S_s / (rho g) (my
  calc). With water at 1000 kg/m3, 1e-3 Pa s and g = 9.80665 m/s2, K = 1e-5 m/s is k = 1.01972e-12 m2.
- **Dissolved substance.** Spreading along the flow is alpha_L |q| + n D_m in both, q being the specific discharge, n
  the porosity, D_m the molecular part. MODFLOW: `this%d11(n) = al * q + dstar` with `dstar = this%diffc(n) *
  this%thetam(n)` (MF/src/Model/GroundWaterTransport/gwt-dsp.f90, line 704). OpenGeoSys: `longitudinal_dispersivity`,
  `transversal_dispersivity`, `pore_diffusion`.
- **Heat.** The ground stores n rho_w c_w + (1-n) rho_s c_s. Spreading along the flow is k_b + alpha_L |q| rho_w c_w.
  **The one difference:** MODFLOW builds k_b itself as n k_w + (1-n) k_s, times the saturation for the water part
  (`ktbulk` in MF/src/Model/GroundWaterEnergy/gwe-cnd.f90, lines 699 to 702), OpenGeoSys' HT process wants the
  finished k_b as the medium's `thermal_conductivity`. Our writer must compute it, or the two solve different
  problems.
- **Settlement in one direction.** MODFLOW's delay interbed takes the bed's specific storage S'_s and vertical
  conductivity K'_v; OpenGeoSys takes stiffness, permeability and viscosity. The same bed has the oedometer stiffness
  E_oed = rho g / S'_s when the Biot coefficient is 1 and no water storage is added (my calc).

### 1.3 How a CAD part or a layered block becomes a model

**OpenGeoSys** takes the program's own gmsh mesh.
1. Cut the part along its layers so that the mesh is conforming, one physical volume per layer.
2. Write it for `GMSH2OGS`: "Currently, the only supported Gmsh format is 2.1, which can be specified for example with
   the command line flag `-format msh2`" (OGS/web/content/docs/tools/fileio/GMSH2OGS/index.md), or write the VTU file
   with meshio. The layer number goes into the cell array `MaterialIDs`.
3. Write one more VTU file for each loaded face and run `identifySubdomains`, which adds `bulk_node_ids` and
   `bulk_element_ids`. Run `checkMesh` after that; it finds wrong node orders (section 3, point 11).
4. Settlement needs a quadratic mesh (displacement of order 2, pressure of order 1): `createQuadraticMesh`.

Cells read: triangle, quadrangle, tetrahedron with 4 or 10 nodes, hexahedron with 8, 20 or 27, prism with 6, 15 or 18,
pyramid with 5 or 13 (OGS/MeshLib/MeshEnums.h). Z is up; an axisymmetric model turns about Y.

**MODFLOW 6** reads no mesh file at all (no gmsh, MED, CGNS, Exodus or VTK). Its grid is text we write: `DIS` (boxes),
`DISV` (any polygon in plan, repeated in layers) or `DISU` (a list of prisms). Two limits decide what is possible.
- The shape rule: "a line drawn between the centers of any two connected cells should intersect the shared face at a
  right angle" (https://pubs.usgs.gov/tm/06/a55/tm6a55.pdf). The second half of the rule: "the intersection point
  should coincide with an appropriate mean position on the shared face". Boxes and equilateral triangles obey both
  halves. Voronoi cells obey the first, and come close to the second where the points are evenly spread. Ordinary gmsh
  triangles in general obey neither.
- The solid rule: "DISU describes each cell through TOP/BOT and an area, so cells are prisms."
  (https://github.com/MODFLOW-ORG/modflow6/issues/3207, open). A general CAD solid is possible only as a staircase of
  boxes, whose volume and surface are wrong by an amount that depends on the cell size.

**What follows.** The study should accept (a) a rectangular block with horizontal layers, typed in, and (b) a CAD part
whose bodies are upright prisms between horizontal planes. For (b) MODFLOW gets Voronoi cells made from gmsh points
with SciPy and an own clipping step. FloPy's own `VoronoiGrid` is no way out: "The tri argument must be of type
flopy.utils.Triangle", and that program's terms do not suit us (section 2, point 3). Every other solid is refused with
the name of the face that is neither horizontal nor upright.

### 1.4 Do they check each other? The shared blind spot

**Independent:** method (control volumes against finite elements), source code (Fortran of the USGS against C++ of the
OpenGeoSys community), unknown (head against pressure), mesh and input format.

**Not independent: time.** MODFLOW 6: "the backward-difference approach is preferred even though is only a first-order
approximation" [sic] (https://pubs.usgs.gov/tm/06/a55/tm6a55.pdf). OpenGeoSys accepts `BackwardEuler` and stops with
an error on every other type (OGS/NumLib/ODESolver/TimeDiscretizationBuilder.cpp). With the 30 time steps of
OpenGeoSys' own Theis file (OGS/Tests/Data/Parabolic/LiquidFlow/AxiSymTheis/axisym_theis.prj) and 80 rings, my copies
of both methods give at 1728 s (my calc):

| distance from the well | exact drawdown | control volumes | finite elements | apart |
|---|---|---|---|---|
| 3 m | 7.2698 m | -1.79 % | -1.98 % | 0.20 % |
| 9.7536 m | 4.4262 m | -2.92 % | -3.13 % | 0.20 % |
| 30 m | 1.8473 m | -5.39 % | -5.61 % | 0.22 % |

A comparison of the two alone would have called this VERIFIED. Rules for every ground study:
1. The two programs never run on the same sequence of time steps.
2. Each program runs a second time with halved steps. The second result is shown, and the change between the two runs
   must stay below half of the study's pass limit. Reason: for a first-order method the change equals the error that
   is left, error(dt) - error(dt/2) = error(dt/2) (my calc).
3. Where an exact solution exists, it is the judge; agreement between the two is supporting evidence only.
4. Worth testing as a third opinion: Elmer 26.1, already in the program, with BDF of order 2 on the same equation
   (flow, and transport in a uniform flow). NOT CONFIRMED by any run.

**The program's own transient heat study has the same property** (read in the code, not tested): scikit-fem, CalculiX
and FEniCSx all use backward Euler on the same equal steps `t_end / n_steps` (`run_skfem.py`, `run_calculix.py` and
`fenicsx_wsl.py` in `solverstudio/modules/structural/`), the dialog accepts a step count as low as 1, and `verdict()`
compares only the solvers with each other. For a slab with one face suddenly heated and 10 time steps, both of my
copies are off by 1.1 to 1.4 % of the temperature rise and differ from each other by less than 0.01 % of it; with the
default 100 time steps they are off by 0.10 to 0.14 % (my calc, Fourier numbers 0.05 and 0.2). Rule 2 would serve that
study too.

### 1.5 Problems with exact solutions that both can solve

| | Problem | MODFLOW 6 | OpenGeoSys 6 | exact solution |
|---|---|---|---|---|
| G1 | well in a confined layer (Theis) | GWF on DISU rings | LIQUID_FLOW, axisymmetric | exponential integral |
| G2 | front moving along a column (Ogata-Banks) | GWF + GWT on DIS | ComponentTransport | closed form |
| G3 | clay layer draining (Terzaghi) | GWF with CSUB delay interbed | HYDRO_MECHANICS | series |
| G4 | strip source, spreading along and across the flow; the same for heat | GWF + GWT, or GWE | ComponentTransport, or HT | integral |
| G5 | spare: yearly temperature wave with downward flow | GWF + GWE on DIS | HT | closed form |

All limits below were fixed on 2026-12-25, before any run. They apply to both programs.

**G1. Theis**
- Data: OGS/web/content/docs/benchmarks/liquid-flow/liquid-flow-theis-problem/index.md. Pumping rate Q = 1223.3 m3/d =
  0.0141586 m3/s, transmissivity T = 9.2903e-4 m2/s, storage coefficient S = 1e-3, layer 1 m thick, well radius 0.3048
  m, outer radius 304.8 m with constant head, 1728 s.
- Formula: s = Q/(4 pi T) W(u), u = r^2 S/(4 T t), W the exponential integral E1; Q/(4 pi T) = 1.21277 m (my calc).
  Check of W: the USGS prints 7.0242 for u = 5.0e-4 (https://pubs.usgs.gov/wsp/wsp1536-E/pdf/wsp_1536-E.pdf, p. 93 to
  96); mine is 7.0242. The outer edge does not disturb the result: W(14.47) = 3.4e-8 (my calc).

| exact drawdown (my calc) | r = 3 m | 9.7536 m | 30 m | 60 m |
|---|---|---|---|---|
| after 864 s | 6.4309 m | 3.6034 m | 1.1600 m | 0.2179 m |
| after 1728 s | 7.2698 m | 4.4262 m | 1.8473 m | 0.5972 m |

- Mesh: 80 rings between the two radii, each 1.0902 times wider than the last. MODFLOW: `DISU` rings as in
  EX/ex-gwf-rad-disu.html, rate in the innermost ring. OpenGeoSys: one row of quadrangles, axisymmetric; the flux on
  the well face is Q/(2 pi r_w x 1 m) = 0.00739306 m/s (my calc). Permeability 9.47347e-11 m2 and storage 1.01972e-7
  1/Pa (my calc, section 1.2).
- Steps: MODFLOW 200, each 1.04 times the last (first 0.0271 s); OpenGeoSys 250, each 1.03 times (first 0.0320 s).
  Compare with the exact value at the program's own output time nearest to 864 s.
- **Limit: 1 % of the exact drawdown at 3, 9.7536 and 30 m; 0.01 m at 60 m.** Reason: 1 % is what the program demands
  of the same equation for heat; my estimates for these steps are at most 0.38 % (MODFLOW-like) and 0.51 % (OGS-like),
  0.0018 and 0.0027 m at 60 m. There the drawdown is still small and steep in time, so the limit is a fixed length:
  0.01 m is 0.14 % of the largest value in the table. The coarse 30 steps of section 1.4 fail this limit, as they
  should.
- Uncertainty of the reference: none beyond rounding (formula evaluated to 1e-4 m).
- **Trap:** the page and the project file of OpenGeoSys do not describe the same well. The file's flux 0.0083545902
  m/s is 0.016000 m3/s, 13 % more than the page's rate (my calc: flux x 2 pi x 0.3048 m x 1 m). Its own check script
  accepts 7 %. Do not copy the file; build the case from the data above.

**G2. Ogata-Banks**
- Data: sample problem 3a in Wexler, USGS TWRI 3-B7, https://pubs.usgs.gov/twri/twri3-b7/pdf/TWRI_3-B7.pdf (p. 166 and
  equation 61, which "was derived by Ogata and Banks (1961)"; original: https://pubs.usgs.gov/pp/0411a/report.pdf).
  Water velocity V = 0.6 in/h = 4.233333e-6 m/s, dispersion D = 0.6 in2/h = 1.075267e-7 m2/s (conversions my calc),
  concentration 1 held at x = 0 from t = 0, zero elsewhere.
- For the programs (my calc): any porosity n with q = n V; n = 0.25 gives q = 1.058333e-6 m/s. alpha_L = D/V = 0.0254
  m, D_m = 0. Column 36 in = 0.9144 m long.
- Formula: C = 0.5 [erfc((x - V t)/(2 sqrt(D t))) + exp(V x/D) erfc((x + V t)/(2 sqrt(D t)))].

| C at x = | 1 in | 3 in | 6 in | 9 in | 12 in |
|---|---|---|---|---|---|
| 2.5 h | 0.81598 | 0.28739 | 0.00769 | 0.00001 | 0.00000 |
| 5 h | 0.93216 | 0.64367 | 0.15846 | 0.01106 | 0.00019 |
| 10 h | 0.98440 | 0.90091 | 0.60731 | 0.25362 | 0.05819 |
| 15 h | 0.99537 | 0.96833 | 0.84234 | 0.58950 | 0.30022 |
| 20 h | 0.99845 | 0.98899 | 0.93779 | 0.80336 | 0.57840 |

- The table is my calc; it reproduces the printed one to 2.1e-5, apart from four entries where the scanned text shows
  a 6 for an 8.
- Mesh and steps: 0.1 in (2.54 mm) per cell or element. MODFLOW: 361 cells, the first centre on x = 0 and held as
  `CNC` cell, steps of 0.02 h. OpenGeoSys: 360 elements, steps of 0.025 h.
- **MODFLOW must be told `SCHEME CENTRAL`:** "If not specified, upstream weighting is the default weighting scheme."
  (https://modflow6.readthedocs.io/en/latest/_mf6io/gwt-adv.html). Upstream weighting would add V dx/2 = 0.03 in2/h, 5
  % of D (my calc).
- **Limit: 0.01 of the inlet value at all 25 points.** Reason: 1 % of the full step, as for heat. My estimate is
  0.0016 for both programs. An error of 0.01 is a front shifted by about 0.12 in after 12 in of travel (my calc: 0.01
  x 2 sqrt(pi D t)).

**G3. Terzaghi, a clay bed that drains to both sides**
- Data: EX/ex-gwf-csub-p02.html. Bed 1 m thick, K'_v = 2.5e-6 m/d, S'_s = 0.01 1/m, head in the bed 1 m above the head
  outside at t = 0, 1000 d. The time constant (b/2)^2 S'_s/K'_v is 1000 d, the time in which "about 93 percent of the
  ultimate compaction" occurs. Final settlement S'_s x 1 m x 1 m = 0.0100 m.
- The same bed for OpenGeoSys (my calc): half of it, 0.5 m high, closed below and at the sides, held against sideways
  movement, drained on top. Load 9806.65 Pa on top, E = 980665 Pa with Poisson's ratio 0, Biot coefficient 1, storage
  0, permeability 2.950568e-18 m2, 1e-3 Pa s. This gives the same c_v = 2.5e-4 m2/d and a final settlement of 0.0050 m
  for the half.
- Formula: Verruijt, Poroelasticity, section 2.2, https://geo.verruijt.net/software/PoroElasticity2016b.pdf . With T =
  c_v t/h^2 and h = 0.5 m: p/p0 = (4/pi) sum over k = 1, 2, ... of (-1)^(k-1)/(2k-1) cos[(2k-1)(pi/2) z/h]
  exp[-(2k-1)^2 (pi^2/4) T]; degree of settlement U = 1 - (8/pi^2) sum exp[-(2k-1)^2 (pi^2/4) T]/(2k-1)^2.

| time | T | p/p0 in the middle | p/p0 a quarter bed from the middle | U | settlement of the whole bed |
|---|---|---|---|---|---|
| 50 d | 0.05 | 0.99687 | 0.88615 | 0.25231 | 0.0025231 m |
| 100 d | 0.1 | 0.94931 | 0.73565 | 0.35682 | 0.0035682 m |
| 200 d | 0.2 | 0.77231 | 0.55318 | 0.50409 | 0.0050409 m |
| 500 d | 0.5 | 0.37078 | 0.26219 | 0.76395 | 0.0076395 m |
| 1000 d | 1.0 | 0.10798 | 0.07635 | 0.93126 | 0.0093126 m |

- Mesh and steps: MODFLOW `NDELAYCELLS` 79 (cell 40 is the middle; interpolate between two cells for the quarter
  point), 200 steps, each 1.025 times the last (first 0.180 d); OpenGeoSys 40 elements over the half bed, 250 steps x
  1.02 (first 0.143 d).
- **Steps can also be too small** for finite elements: "the time steps must not be taken too small either, to avoid
  inaccuracies (Vermeer & Verruijt, 1981)"; the smallest allowed is (element size)^2/(6 c) (Verruijt, equation 9.138).
  For 40 elements that is 0.104 d (my calc). The second OpenGeoSys run with halved steps (first 0.070 d) therefore
  needs 60 elements (smallest allowed 0.046 d).
- **Limit: 0.01 of p0 for the pressure and 0.01 of the final settlement.** Reason: my estimates are 0.0041 and 0.0026
  (MODFLOW-like), 0.0032 and 0.0020 (OGS-like). The published example's own 100 steps x 1.05 with 19 cells would reach
  0.0113 and fail; 20 equal steps would be wrong by 0.13.
- Uncertainty of the reference: none beyond rounding.
- Trap: the page says the outside head "briefly rises to about 2 percent of the starting head". With the page's own
  conductivity and thickness the rise would be about 1e-11 m (my calc), so text and table do not fit. Record the
  outside head and demand that it stays below 0.001 m.

**G4. Strip source: spreading along and across the flow, for a substance and for heat**
- Data: sample problem 7 in Wexler (same report, p. 38, printed results p. 176 and 177). V = 1.42 ft/d, D_L = 100
  ft2/d, D_T = 20 ft2/d. On the line x = 0 the concentration is 40 mg/L for y between 635 and 865 ft and 0 elsewhere;
  1826 d.
- Formula (Wexler, equation 91), Y1 and Y2 the ends of the strip: C = C0 x/(4 sqrt(pi D_L)) times the integral from 0
  to t of tau^-1.5 exp[-(x - V tau)^2/(4 D_L tau)] {erfc[(Y1 - y)/(2 sqrt(D_T tau))] - erfc[(Y2 - y)/(2 sqrt(D_T
  tau))]} dtau.

| C in mg/L at x = | 500 ft | 1000 ft | 2000 ft | 3000 ft |
|---|---|---|---|---|
| y = 750 ft (axis) | 27.84477 | 20.95685 | 13.57297 | 3.99173 |
| y = 900 ft | 14.28926 | 14.27763 | 11.01679 | 3.38235 |
| y = 1000 ft | 4.53098 | 7.38120 | 7.63251 | 2.52114 |

- The table is the printed one and equals my own integration to all digits (one digit of the scan, 20.95885 for
  20.95685, is misread).
- For the programs (my calc): V = 0.432816 m/d, D_L = 9.290304 m2/d, D_T = 1.8580608 m2/d. Substance: n = 0.25, q =
  0.108204 m/d, alpha_L = 21.46479 m, alpha_T = 4.29296 m, D_m = 0.
- **The same numbers for heat (thermal dispersion, my calc):** n = 0.25; water 1000 kg/m3, 4180 J/(kg K), 0.56 W/(m
  K); solid 2650 kg/m3, 900 J/(kg K), 2.5 W/(m K). Then (rho c)_b = 2.833750e6 J/(m3 K), k_b = 2.0150 W/(m K). With q
  = 0.293419 m/d, alpha_L = 21.32284 m and alpha_T = 4.15101 m the heat moves and spreads as the substance above
  (within one part in a million). Ground at 10 degC, strip at 50 degC: the temperature in degC is 10 + the number in
  the table.
- Mesh: half model from the axis y = 750 ft, 6000 x 1150 ft, 50 x 23 ft per cell. MODFLOW: 121 x 50 cells, first cell
  centre on x = 0, the strip is the first 5 rows (`CNC` cells, for heat `CTP` cells), the other rows on x = 0 are held
  at the ground's value. OpenGeoSys: 121 x 51 nodes; the node at the end of the strip gets half the source value.
- Steps: MODFLOW 183 equal steps, OpenGeoSys 250. `SCHEME CENTRAL` again (for GWE as well).
- **Limit: 0.4 mg/L, or 0.4 K (1 % of the source) at all 12 points.** Reason: as G2; my estimates are 0.163 mg/L
  (MODFLOW-like) and 0.119 mg/L (OGS-like), 0.081 and 0.065 with halved steps.
- Uncertainty of the reference: 5e-6 mg/L (last printed digit).

**G5. Spare: yearly temperature wave going down with the water (Stallman)**
- Data: MF/autotest/test_gwe_stallman.py; original: Stallman 1965, https://doi.org/10.1029/JZ070i012p02821 (not read;
  address from EX/ex-gwt-stallman.html). n = 0.35, water 1000 kg/m3, 4174 J/(kg K), 0.58 W/(m K); solid 2630 kg/m3,
  800 J/(kg K), 2 W/(m K); q = 5e-7 m/s downwards; surface 10 + 5 sin(2 pi t/tau) degC with tau = 365 d; column 60 m.
- Formula: T = 10 + 5 exp(-a z) sin(2 pi t/tau - b z), a = 0.044878 1/m, b = 0.253632 1/m (my calc from the test's own
  expressions). Exact after 9.25 years of 365 d at z = 1, 3, 5, 8 and 12 m: 14.6276, 13.1650, 11.1907, 8.4553, 7.0960
  degC (my calc).
- **Limit: 0.1 K at these five depths** (2 % of the 5 K wave). Reason: the project's own test uses 0.1 K; my estimate
  with cells of 0.25 m and steps of 0.5 d is 0.039 K. Below 12 m the outflow end of the 60 m column disturbs the
  result.
- Trap: the project's test holds the surface temperature for 6.08 d at a time and compares with the exact value one
  period earlier. At equal times that lag alone is 0.52 K (my calc).

### 1.6 Published collections of both projects

- MODFLOW 6: 76 worked examples with descriptions, tables and scripts (flow 37, substances 27, heat 8, particle paths
  4), https://modflow6-examples.readthedocs.io/en/latest/examples.html ; and 454 test files in the source, many with
  exact solutions, https://github.com/MODFLOW-ORG/modflow6/tree/6.8.2/autotest .
- OpenGeoSys 6: 93 benchmark pages in 19 groups, https://github.com/ufz/ogs/tree/6.5.9/web/content/docs/benchmarks
  (shown at https://www.opengeosys.org/stable/docs/benchmarks/ ), and 844 project files in
  https://github.com/ufz/ogs/tree/6.5.9/Tests/Data , among them Theis, Ogata-Banks, Mandel, Mandel-Cryer and
  one-dimensional consolidation.
- A published comparison of the two programs with each other was not found in one search (NOT CONFIRMED that none
  exists).

---

## 2. MODFLOW 6 with FloPy

**(1) Verdict.** Take later, together with OpenGeoSys 6: a small, well kept program with clear terms, but for a field
the program does not have yet. If the pair is not wanted, the best substitute is what is already aboard: the heat
solvers for confined flow through the translation of section 1.1, Elmer and own FEniCSx forms for transport in a
uniform flow. Settlement over time and transport in a flow that changes from place to place would then still have to
be written and proved.

**(2) Version and care.**
- Release 6.8.2 of 2026-10-30, "This is the approved USGS MODFLOW 6.8.2 release."
  (https://github.com/MODFLOW-ORG/modflow6/releases/tag/6.8.2 ). Before it: 6.8.1 on 2026-09-23, 6.8.0 on 2026-09-02,
  6.7.0 on 2026-02-06. DOI https://doi.org/10.5066/P1PGE9XW .
- Last commit 621d7c0b3f on 2026-12-25 (https://github.com/MODFLOW-ORG/modflow6/commits/develop ). Kept by the U.S.
  Geological Survey with co-authors.
- FloPy 3.12.0 of 2026-11-01 (https://pypi.org/pypi/flopy/json ); last commit e1a6b5fd10 on 2026-12-22
  (https://github.com/modflowpy/flopy ).

**(3) Licence: two layers.**
- The USGS code (MF/LICENSE.md): "Unless otherwise noted, This project is in the public domain in the United States";
  "Additionally, we waive copyright and related rights in the work worldwide through the CC0 1.0 Universal public
  domain dedication."; "You can copy, modify, distribute and perform the work, even for commercial purposes, all
  without asking permission." One request: "When using or citing the work, you should not imply endorsement by the
  author or the affirmer." MF/DISCLAIMER.md excludes liability.
- Code of others compiled into every MODFLOW 6 program (MF/src/Utilities/Libraries/):
  - `sparskit2/ilut.f90`: "Copyright (C) 2005, the Regents of the University of Minnesota", LGPL "version 2.1 of the
    License, or any later version", full text beside it in `sparskit2/LGPL`.
  - `rcm/rcm.f90` and `blas/blas1_d.f90`: "This code is distributed under the GNU LGPL license.", no version named.
  - `daglib/`: BSD with three clauses. `sparsekit/sparsekit.f90`: no licence line in the file (NOT CONFIRMED).
- So the label "CC0-1.0" that conda-forge gives the package is incomplete.
- FloPy: CC0-1.0 (https://pypi.org/pypi/flopy/json ). Its grid helper calls the separate program Triangle, which "is
  copyrighted by the author and may not be sold or included in commercial products without a license"
  (https://www.cs.cmu.edu/~quake/triangle.html ). Not needed, not to be shipped.
- No MKL, MPI, METIS, SCOTCH or UMFPACK in the standard files. The USGS "extended" zip does carry Intel MKL, Intel
  MPI, PETSc, HDF5 and NetCDF: not to be used.
- **What follows: may ship inside a GPL-3.0 program; as a specialist tool it becomes an optional download.** LGPL 2.1
  clause 3: "You may opt to apply the terms of the ordinary GNU General Public License instead of this License to a
  given copy of the Library.", with any newer version allowed; and "CC0 is compatible with many software licenses,
  including the GPL" (https://wiki.creativecommons.org/wiki/CC0_FAQ ). If the project hands out the file itself, it
  must add the LGPL text, a notice and the source of 6.8.2 ("You must supply a copy of this License."). If the user's
  pack builder fetches it from conda-forge, the project hands out nothing; the notice still belongs in the program.
- No limit on commercial use and none on publishing benchmarks in any of these texts.

**(4) Windows: ready files.**
- **Recommended: conda-forge** `modflow6-6.8.2-h57928b3_0.conda`, 4,737,887 bytes, 2026-11-30, SHA-256
  bbfe3f56e1fce4a07905a6d35b1a8574eb3b54783e901086e765999459fdd53f,
  https://conda.anaconda.org/conda-forge/win-64/modflow6-6.8.2-h57928b3_0.conda . Needs only `libgfortran`, which
  `packaging/pack_lock_win64.txt` already lists. Built with gfortran; the build runs one example on Windows
  (https://github.com/conda-forge/modflow6-feedstock ).
- USGS: `mf6.8.2_win64.zip`, 133,465,651 bytes, 2026-10-30, SHA-256
  a51ea32c0494cf9ea3bde92992bf566d2f47c7a1741e2ac2111615eb6b874692,
  https://github.com/MODFLOW-ORG/modflow6/releases/download/6.8.2/mf6.8.2_win64.zip . Inside: `mf6.exe` 50,681,856
  bytes, `libmf6.dll` 50,723,328, `zbud6.exe`, `mf5to6.exe`, the manual and the examples. Built with Intel's Fortran
  compiler (MF/.github/workflows/release.yml, 'intel-classic'). LGPL 2.1 clause 6 warns of parts that go into one
  program with "other proprietary libraries"; the gfortran build avoids that question.
- FloPy: `flopy-3.12.0-py3-none-any.whl`, 1,528,814 bytes, 2026-11-01, Python 3.12 or newer, SHA-256
  e3642d60ab9e94de8531200611c5c76e4d39e85416e0d81024d4b4d373ba0269,
  https://files.pythonhosted.org/packages/a5/5e/4da445589c8fd9a155ad873e46cb16da6ea65dd79c85d42ac63631f97350/flopy-3.12.0-py3-none-any.whl
- PyPI has no package named mf6 or modflow6. Graphics card: not used. Processor: no special demand found.

**(5) Size.** `mf6.exe` 50,681,856 + FloPy 6,881,296 bytes unpacked = 57.6 MB (my calc: sum). FloPy also requires
numpy, pandas and matplotlib. The program's own Python has them; the pack's Python has only numpy. Run there, pandas
adds 71.7 MB and matplotlib 31.9 MB (measured in the program's environment), 161.2 MB in all (my calc). Download 6.3
MB. The unpacked size of the conda-forge file is NOT CONFIRMED; the USGS file is taken as the upper estimate.

**(6) Without a window.**
- Start: `mf6` in the folder that holds `mfsim.nam`. `-m validate` "Check model input for errors but do not assemble
  or solve matrix equations or write solution output." (MF/src/Utilities/comarg.f90).
- Input: about ten small text files per model, written by FloPy or by us
  (https://modflow6.readthedocs.io/en/latest/mf6io.html ). Meshes: none are read (section 1.3).
- Results: binary files for heads, concentrations and flows, a binary grid file, and CSV tables for named points
  ("observations"), among them `interbed-compaction` and `delay-head` for settlement. FloPy reads all of them.
- Progress: one console line per step, "Solving: Stress period:" ... "Time step:" (MF/src/Timing/tdis.f90).
- Stopping: end the child process that we started. Finer control through `libmf6.dll` and `modflowapi` 1.0.2 is
  possible and not needed.
- Exit codes (MF/src/Utilities/Sim.f90): 0 good, 1 not converged, 2 errors reported (for example in the input).
  **Trap:** with the option CONTINUE the program ends with 0 "even if the the simulation did not converge" [sic].
  Never set it, and demand the text "Normal termination of simulation." as well.

**(7) What it adds here.** A new study type, "Ground". As a further solver for heat conduction or confined seepage it
adds little: four solvers do that already for steady cases and three for time-dependent ones.

**(8) Second solver or exact solution for every output.**

| output | second solver | exact solution |
|---|---|---|
| head, drawdown | OpenGeoSys LIQUID_FLOW | G1 |
| flow through a side, water balance | OpenGeoSys, integrated over the side | the pumping rate itself (sum = 0) |
| concentration | OpenGeoSys ComponentTransport | G2, G4 |
| ground temperature | OpenGeoSys HT | G4 for heat, G5 |
| settlement and pore pressure of one bed | OpenGeoSys HYDRO_MECHANICS | G3 |
| drawdown inside the well | none | not offered |
| unsaturated soil | none: MODFLOW 6 uses "kinematic waves", OpenGeoSys the Richards equation | not offered |

**(9) Benchmarks.** G1, G2, G3 and G4 with the data, meshes, steps and limits of section 1.5. MODFLOW settings:
`SCALING_METHOD NONE` (also the default), no `XT3D` for flow, `XT3D_OFF` for spreading in G2 and G4 (the flow follows
the grid), central weighting, storage 0 in STO when CSUB is used ("If the CSUB Package is included in the GWF model,
specific storage must be zero for every cell.", https://modflow6.readthedocs.io/en/latest/_mf6io/gwf-sto.html ).

**(10) Smallest useful first version** (both tools together).
- Inputs: a rectangular block or upright prisms with 1 to 10 horizontal layers; per layer thickness, conductivity
  across and down, specific storage, porosity, dispersivities, heat values; sides closed or at a fixed head; wells
  with place, rate and layers; duration. Optional: one patch with a fixed concentration or temperature; one clay bed
  for settlement.
- Outputs: head map, drawdown curves at named points, flow through every side, concentration or temperature map and
  curves, settlement over time.
- Refused with a plain sentence: a water table that falls into a layer, dry cells, unsaturated soil, water whose
  density or viscosity changes, freezing and any temperature at or below 0 degC, solids that are not upright prisms,
  conductivity axes that are not the block's axes, cells longer than twice alpha_L when a substance or heat is
  carried, points closer than three cells to a well, chemistry, settlement in two or three directions (MODFLOW does
  one direction only).
- Parts of the work: (a) a pack component `ground` in `solverstudio/core/packbuild.py`, built like `--only battmo`:
  conda `modflow6=6.8.2`, wheels `flopy==3.12.0`, `ogs==6.5.9` and pandas, all in the lock file; (b)
  `solverstudio/modules/ground/` with the model, two writers, two runners in child processes and two readers; (c)
  `tests/bench_ground.py` with G1 to G4; (d) window test, guide entry, licence notice
  (`packaging/third_party_notices.py`).
- Run time: published for 6.8.2 (https://modflow6.readthedocs.io/en/latest/_mf6run/run-time-comparison.html ): radial
  well 0.055 s, delay interbed 0.036 to 0.515 s, one-dimensional transport about 0.04 s, a three-dimensional plume of
  14,400 cells 10.187 s. G1 to G4 should need seconds each; NOT CONFIRMED for our step counts. Memory: no published
  figure; the largest case has 6,050 cells. NOT CONFIRMED until measured.

**(11) Risks and traps** (issues at https://github.com/MODFLOW-ORG/modflow6/issues/ , state of 2026-12-25).
- **3104, open:** with `XT3D` the flow is wrong where coarse and fine cells meet, by up to "+107.32%" on Windows with
  6.8.2, while "All models converge and close their water budgets." Use grids without such contacts and leave XT3D
  off.
- **3340, open:** temperatures below 0 degC count as invalid in the heat model. Refuse them, or shift the scale.
- 3333, 3332 and 3252, open: crashes or wrong results of XT3D in transport and heat, mostly with thin or dry cells.
- 3335, open: a cell that falls dry loses its water without a trace in the balance. Dry cells are refused.
- 3141 and 3142, closed on 2026-11-16, and 3186, closed on 2026-11-22: after 6.8.2, so 6.8.2 still has them. 3141 is
  why `SCALING_METHOD NONE` is set; 3186 concerns only the programming interface.
- The head of the cell that holds a well is not the water level in the well.
- One example page contradicts itself (EX/ex-gwt-moc3d-p01.html: specific discharge 0.1 cm/s in the table, 0.01 from
  the text, my calc). Recompute every reference from its formula before it is used.
- NOT CONFIRMED: Intel runtime inside the USGS file; terms of `sparsekit.f90`; terms of the example collection (GitHub
  shows none); memory use; whether FloPy starts without matplotlib.

---

## 3. OpenGeoSys 6

**(1) Verdict.** Take later, as the second solver without which MODFLOW results could be checked only in the few cases
with an exact solution. It is large for what we need. If its size is the obstacle, own FEniCSx forms could take its
place for flow and transport; they would have to be written and proved first.

**(2) Version and care.**
- Release 6.5.9 of 2026-09-17 (https://github.com/ufz/ogs/releases/tag/6.5.9 ,
  https://www.opengeosys.org/stable/releases/6.5.9/ ). Before it: 6.5.8 on 2026-05-18, 6.5.7 on 2026-02-03, 6.5.6 on
  2025-09-19.
- Last commit 1a78a37c62 on 2026-12-24 (https://github.com/ufz/ogs , the project's mirror on GitHub). Kept by the
  OpenGeoSys community, led from the Helmholtz Centre for Environmental Research (UFZ) in Leipzig.
- The project's own GitLab server stops automated readers; it was not read (Appendix A).

**(3) Licence.**
- BSD with three clauses (OGS/LICENSE.txt), "Copyright (c) 2012-2026, OpenGeoSys Community
  (http://www.opengeosys.org)": "Redistribution and use in source and binary forms, with or without modification, are
  permitted provided that the following conditions are met". The conditions: keep the notice, and do not use the name
  for advertising. GPL-3.0 section 7 allows both kinds of added terms (points b and d in this repository's LICENSE).
- Parts inside the Windows wheel, from its own `third_party_licenses.txt`: Eigen (MPL-2.0), VTK, HDF5, Boost, libxml2,
  METIS 5.2.1 and GKlib (Apache-2.0), xmlpatch (LGPL-2.1), spdlog, pybind11, nlohmann json, exprtk, range-v3, XDMF,
  IPhreeqc ("This software is freely distributed."). Apache's own page calls its licence "compatible with version 3 of
  the GPL" (https://www.apache.org/licenses/GPL-compatibility.html ).
- **No MKL, no MPI, no PETSc, no ParMETIS, SCOTCH, UMFPACK, Triangle or TetGen in the wheel** (build settings in the
  wheel's `CMakeCache.txt` and its list of 98 DLL files).
- Two loose ends: the storm water interface in `SWMMConverter.exe` comes from https://github.com/ufz/SwmmInterface ,
  which has no licence file and is missing from the wheel's list (NOT CONFIRMED); the terms of the Microsoft runtime
  files in the wheel were not read (NOT CONFIRMED).
- **What follows: optional download, fetched from PyPI by the user's own pack builder.** The main terms would allow it
  inside a GPL-3.0 program, but the two loose ends make it wiser not to hand out copies.
- No limit on commercial use and none on publishing benchmarks in the licence.
- **Do not take the second official Windows file**, `ogs-6.5.9-Windows-10.0.26200-python-3.14.6-utils.zip`
  (128,991,489 bytes,
  https://vip.s3.ufz.de/ogs/public/binaries/ogs6/6.5.9/ogs-6.5.9-Windows-10.0.26200-python-3.14.6-utils.zip ): it
  contains Intel MKL (`mkl_core.2.dll` and others) and needs Python 3.14.

**(4) Windows: official wheels on PyPI** (https://pypi.org/pypi/ogs/json , all of 2026-09-18, Python 3.10 to 3.14).
- For the pack (Python 3.13): `ogs-6.5.9-cp313-cp313-win_amd64.whl`, 77,792,889 bytes, SHA-256
  aa99dab96e7fb996e069dfd91855f0f7cf6cebeb99e779fc107f87fe0ca7cfc7,
  https://files.pythonhosted.org/packages/6a/88/147ebc8bb980a7fcca5e72ac8e5281f0d369433772069cca11ba4c7ea605/ogs-6.5.9-cp313-cp313-win_amd64.whl
- For Python 3.12: `ogs-6.5.9-cp312-cp312-win_amd64.whl`, 77,821,437 bytes, SHA-256
  74c30850205e53681205928df92d44c29bfe3b04a255dbd725eb14b0024b0b39,
  https://files.pythonhosted.org/packages/b5/2e/6be602fa513e75e22934788bd9fb853304379a1592fa15efa787463e8299/ogs-6.5.9-cp312-cp312-win_amd64.whl
- conda-forge has Linux and macOS only (https://github.com/conda-forge/ogs-feedstock , "skip: true # [win]").
- Built with Microsoft's compiler without special processor commands; no graphics card.
- An own build is not needed (it would take Visual Studio 2022, CMake, Boost, Eigen, VTK and HDF5).

**(5) Size.** Unpacked 651,556,309 bytes = 652 MB, read from the table of contents of the Python 3.12 wheel (programs
and DLLs 480.8 MB, link files 169.2 MB, Python part 1.3 MB). Without the five link files, which a run does not need,
482 MB. pandas, its only requirement, adds 71.7 MB if the pack lacks it: 723 MB in all (my calc). Download 78 MB.

**(6) Without a window.**
- Start: the wheel holds no `ogs.exe`. The command `ogs` is a Python entry point that loads the solver into the Python
  process, so it must run in a child process of its own: `ogs -o <output> -m <meshes> project.prj`, or in Python
  `cli.ogs(...)`, or step by step with `OGSSimulation` (`execute_time_step`, `current_time`, `end_time`, `mesh`,
  `close`).
- Input: an XML project file plus VTU meshes, one for the body and one for each loaded face (section 1.3). SI units
  throughout.
- Results: VTU files with a PVD index, or XDMF; the program's present readers (meshio, pyvista) open them.
- Progress: "Time step #{:d} started. Time: {}. Step size: {}." (OGS/ProcessLib/TimeLoop.cpp, the braces are filled
  in). End: "[time] Simulation completed. It took" ... or "[time] Simulation failed. It took" ....
- Stopping: end the child process that we started, or do not call the next `execute_time_step`.
- Exit codes: 0 good, 1 failed; an error while the project is read is a Python exception.
- Threads: `OMP_NUM_THREADS` and `OGS_ASM_THREADS`. Set both.

**(7) What it adds here.** The second solver of the new study type "Ground", and the only one of the two that can
later do settlement in two and three directions coupled with flow and heat (then without a second solver: not
offered). For heat conduction and linear stress it adds little.

**(8) Second solver or exact solution for every output.** The same table as in section 2, point 8, read the other way
round: MODFLOW 6 is the second solver for head, side flow, concentration, temperature and one-dimensional settlement,
with G1 to G5 as exact solutions. Outputs only OpenGeoSys can give (settlement in two and three directions,
unsaturated soil by the Richards equation) stay hidden until a second solver exists.

**(9) Benchmarks.** G1, G2, G3 and G4 with the data, meshes, steps and limits of section 1.5. OpenGeoSys settings:
linear elements for flow and transport, quadratic displacement with linear pressure for G3; no stabilisation (cells
are 0.1 and 0.7 of alpha_L long in G2 and G4, my calc); constant density and viscosity; storage 0 in G3.

**(10) Smallest useful first version.** The one in section 2, point 10. Registered run times of the project's own
small tests (OGS/ProcessLib/LiquidFlow/Tests.cmake and the same file of the other processes): Theis 1 s, consolidation
1 to 2 s, Mandel-Cryer 16 s, three-dimensional Theis 45 s. Those of G1 to G4 with our finer steps are NOT CONFIRMED;
memory likewise (largest case 6,171 nodes with two unknowns each).

**(11) Risks and traps.**
- **Input changes with every release.** From the notes of 6.5.9 (https://github.com/ufz/ogs/releases/tag/6.5.9 ): a
  new tag for the HT balance, a renamed parameter type, and stricter checks that now stop runs which "were silently
  wrong before". Pin the version; read the notes before every change.
- HT works with a volume balance unless told otherwise. With a mass balance the unit of a given flow changes from m/s
  to kg/(m2 s). We keep constant density and the volume balance.
- A Biot coefficient of 1 together with a storage other than 0 is rejected since 6.5.9. G3 uses storage 0.
- The project's checks are looser than ours: 7 % for Theis, and 0.25 % of the absolute temperature for heat transport,
  which is about 0.8 K or 2.7 % of the 30 K step (my calc). Always judge the step, never the kelvin value.
- One user could not load the wheel in an Anaconda environment ("DLL load failed",
  https://discourse.opengeosys.org/t/importerror-dll-load-failed-while-importing-simulator/1674 ). Our pack is a conda
  environment: loading the wheel there is the first thing to test. If it fails, a plain Python 3.13 folder of its own
  is the way out.
- A converted gmsh mesh had "75 elements found with wrong node order". Run `checkMesh` on every mesh and refuse on an
  error. Source:
  https://discourse.opengeosys.org/t/75-elments-found-with-wrong-node-order-in-the-vtu-file-converted-by-the-msh-file-using-gmsh2ogs/1849
- Windows paths are limited to 260 characters (OGS/web/content/docs/userguide/troubleshooting/faq.md): keep run
  folders short.
- "it can lead to spatial oscillation when Péclet number is large" (the project's page on the Ogata-Banks example,
  OGS/web/content/docs/benchmarks/hydro-thermal/ClassicalTransportExample_isotropic_diffusion_stb/index.md ): the
  reason for the cell length limit in section 2, point 10.
- NOT CONFIRMED: the wheel in our pack; memory; run times with our steps; the two loose ends of point 3.

---

## Appendix A. Not read, not confirmed

- https://gitlab.opengeosys.org/ogs/ogs (issue list and code of OpenGeoSys): the server checks for automated readers,
  so it was left alone. Used instead: the GitHub mirror, PyPI, the release page, the project's file store and a few
  forum topics. Its issue tracker is therefore **not** covered; the traps above come from release notes, benchmark
  files and the forum.
- https://www.gnu.org did not answer; statements on licence compatibility rest on the licence texts, the Creative
  Commons FAQ and the Apache page.
- Table 2 of USGS WSP 1536-E is a scan without readable digits; only the value quoted in the text was compared.
- Stallman 1965 (Journal of Geophysical Research 70, 2821 to 2827): the publisher's page refuses automated reading.
  Formula and data were taken from MODFLOW's own test.
- Own theory report of MODFLOW's heat model: not looked for; the formulas were read in the source.
- Unpacked size of the conda-forge package; Intel runtime inside the USGS file; terms of `sparsekit.f90`, of the
  example collection, of the storm water interface and of the Microsoft runtime files.
- Any run of either program on this program's cases, its time and its memory.
